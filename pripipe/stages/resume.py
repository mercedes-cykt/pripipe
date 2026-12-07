"""Stage fingerprints and safe recovery of interrupted or obsolete outputs."""

from __future__ import annotations

import ast
from contextlib import contextmanager
from hashlib import sha256
import json
from pathlib import Path
import sys
from uuid import uuid4

from .. import __version__
from ..config import RunConfig


OPTIONS = {
    "iso": ("iso_type", "iso_min_rq", "iso_collapse_c", "iso_collapse_i",
            "collapse_strategy", "iso_singletons"),
    "rna": ("strandedness", "fastp_clean"),
    "assemble": (),
    "catalog": ("sqanti3_pin", "sqanti3_report", "catalog_sources", "min_transcript_length",
                "max_transcript_length", "max_mono_exon_span", "drop_classes", "dedup",
                "flag_transcript_length", "dedup_tss_tolerance", "dedup_pas_tolerance",
                "cdhit_identity"),
    "anchor": ("allow_partial", "extend_hairpin", "min_flank", "multi_hairpin"),
    "quant": ("quant_backend", "strandedness"),
    "report": ("quant",),
}


def digest(value) -> str:
    return sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def file_identity(path: Path) -> dict:
    try:
        stat = path.stat()
    except FileNotFoundError:
        return {"path": str(path.resolve()), "missing": True}
    record = {"path": str(path.resolve()), "size": stat.st_size,
              "mtime_ns": stat.st_mtime_ns}
    if path.is_file() and stat.st_size <= 1024 * 1024:
        record["sha256"] = sha256(path.read_bytes()).hexdigest()
    return record


def files(paths) -> list[dict]:
    return [file_identity(Path(p)) for p in paths if p is not None]


def dependencies(name: str, cfg: RunConfig) -> tuple[str, ...]:
    if name == "catalog":
        if cfg.existing_catalog:
            return ()
        return (("iso",) if cfg.iso else ()) + (("assemble",) if cfg.rna else ())
    if name == "report" and cfg.quant and cfg.rna:
        return ("anchor", "quant")
    if name == "quant":
        from .quant import load_samples, needs_rna_stage

        return ("anchor", "rna") if needs_rna_stage(cfg, load_samples(cfg)) else ("anchor",)
    return {"assemble": ("rna",), "anchor": ("catalog",),
            "report": ("anchor",)}.get(name, ())


def stage_inputs(name: str, cfg: RunConfig) -> list[dict]:
    if name == "iso":
        return files([cfg.genome, *cfg.iso, cfg.iso_primers, cfg.iso_barcode_set,
                      cfg.cupcake_dir / "collapse_isoforms_by_sam.py", cfg.cupcake_dir / "python"])
    if name in ("rna", "quant"):
        from .quant import load_samples

        inputs = [cfg.rna]
        for sample in load_samples(cfg):
            inputs.extend(sample[key] for key in ("r1", "r2", "bam") if sample[key])
        if name == "rna":
            inputs.append(cfg.genome)
            if cfg.hisat2_index:
                prefix = cfg.hisat2_index
                inputs.extend(sorted(prefix.parent.glob(prefix.name + ".*.ht2*")))
        return files(inputs)
    if name == "catalog":
        external = []
        if cfg.existing_catalog:
            from .catalog import classification_files

            external = sorted({p for p in cfg.existing_catalog.iterdir() if p.is_file()}
                              | set(classification_files(cfg.existing_catalog)))
            external.extend(sorted(p for p in cfg.existing_catalog.parent.iterdir()
                                   if p.is_file() and (p.name.endswith(".abundance.txt")
                                                       or "_fl_count" in p.name)))
        return files([cfg.genome, cfg.gtf, cfg.mirna_bed,
                      cfg.sqanti3_dir / "sqanti3_qc.py", *external])
    if name == "anchor":
        return files([cfg.mirna_bed])
    return files([cfg.gtf, cfg.rna])


def stage_paths(name: str, cfg: RunConfig) -> list[Path]:
    paths = [cfg.stage_dir(name)]
    if name == "report":
        paths += [cfg.out / "pri", cfg.out / "qc", cfg.out / "manifest.json"]
    return paths


def output_identity(name: str, cfg: RunConfig) -> list[dict]:
    paths = []
    for path in stage_paths(name, cfg):
        if path.is_file():
            paths.append(path)
        elif path.is_dir():
            paths.extend(f for f in path.rglob("*")
                         if f.is_file() and f != path / f"{name}.done"
                         and f != path / f"{name}.done.tmp")
    return files(sorted(paths))


@contextmanager
def lock_output(cfg: RunConfig):
    """Hold an OS lock so an interrupted process cannot leave a stale lock."""
    with (cfg.out / ".pripipe.lock").open("a+b") as handle:
        if sys.platform == "win32":
            import msvcrt

            handle.seek(0)
            try:
                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            except OSError:
                raise SystemExit(f"pripipe: another run is writing {cfg.out}") from None
        else:
            import fcntl

            try:
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError:
                raise SystemExit(f"pripipe: another run is writing {cfg.out}") from None
        yield


# Track the implementation of each stage and the shared helpers it imports.
# Its upstream stages are fingerprinted separately through dependencies().
GTF_HELPERS = ("parse_gtf", "TX_ID_RE", "SRC_RE", "REP_SRC_RE")
RNA_HELPERS = ("requested_strand", "resolved_strands")
HELPERS = {
    "rna": {"stages/quant.py": ("load_samples",)},
    "assemble": {"stages/quant.py": ("load_samples",), "stages/rna.py": RNA_HELPERS},
    "catalog": {"stages/anchor.py": (*GTF_HELPERS, "classify_hairpin", "load_hairpins_bed",
                                     "merge_catalogs")},
    "quant": {"stages/rna.py": (*RNA_HELPERS, "detect_strandness")},
    "report": {"stages/anchor.py": (*GTF_HELPERS, "HAIRPIN_COUNTS"),
               "stages/quant.py": ("load_samples", "QUANT_MATRICES")},
}


def semantic_source(path: Path, definitions: tuple[str, ...] = ()) -> str:
    """Use Python syntax rather than raw bytes so source comments do not invalidate results."""
    tree = ast.parse(path.read_bytes(), filename=str(path))
    if not definitions:
        return ast.dump(tree)
    selected = {}
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.ClassDef)):
            selected[node.name] = node
        elif isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name):
                    selected[target.id] = node
    imports = [node for node in tree.body if isinstance(node, (ast.Import, ast.ImportFrom))]
    return ast.dump(ast.Module(body=[*imports, *(selected[name] for name in definitions)],
                               type_ignores=[]))


def stage_code(name: str, package: Path) -> str:
    sources = {f"stages/{name}.py": (), "config.py": (), "utils.py": ()}
    if name in ("catalog", "anchor", "report"):
        sources["models.py"] = ()
    sources.update(HELPERS.get(name, {}))
    return digest({file: semantic_source(package / file, definitions)
                   for file, definitions in sources.items()})


class StageCache:
    def __init__(self, cfg: RunConfig):
        self.cfg = cfg
        self.valid: dict[str, str] = {}
        self.package = Path(__file__).resolve().parents[1]

    def marker(self, name: str) -> Path:
        return self.cfg.stage_dir(name) / f"{name}.done"

    def read(self, name: str) -> dict:
        marker = self.marker(name)
        if not marker.is_file():
            return {}
        try:
            value = json.loads(marker.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            raise SystemExit(f"pripipe: legacy or unreadable checkpoint {marker}; use a new --out") from None
        if not isinstance(value, dict) or "signature" not in value or "outputs" not in value:
            raise SystemExit(f"pripipe: unsupported checkpoint {marker}; use a new --out")
        return value

    def signature(self, name: str) -> str:
        cfg = self.cfg
        deps = {}
        for dep in dependencies(name, cfg):
            if dep not in self.valid:
                expected = self.signature(dep)
                if not self.can_reuse(dep, expected):
                    raise SystemExit(f"pripipe: {name} needs current {dep} outputs; "
                                     f"rerun from {dep} or use a new --out")
            deps[dep] = self.valid[dep]
        return digest({"stage": name, "version": __version__, "code": stage_code(name, self.package),
                       "python": sys.executable, "threads": cfg.threads,
                       "options": {key: getattr(cfg, key) for key in OPTIONS[name]},
                       "inputs": stage_inputs(name, cfg), "depends": deps})

    def can_reuse(self, name: str, signature: str) -> bool:
        cached = self.read(name)
        if not cached or cached["signature"] != signature:
            return False
        actual = output_identity(name, self.cfg)
        if cached["outputs"] != actual:
            return False
        self.valid[name] = digest(cached)
        return True

    def reset(self, name: str) -> None:
        cfg = self.cfg
        keep = cfg.out / ".pripipe-stale" / f"{name}-{uuid4().hex}"
        for path in stage_paths(name, cfg):
            if path.is_file() or (path.is_dir() and any(path.iterdir())):
                keep.mkdir(parents=True, exist_ok=True)
                path.rename(keep / path.name)
        cfg.stage_dir(name).mkdir(parents=True, exist_ok=True)
        if keep.exists():
            sys.stderr.write(f"[pripipe] previous {name} outputs moved to {keep}\n")

    def commit(self, name: str, signature: str) -> None:
        record = {"signature": signature, "outputs": output_identity(name, self.cfg)}
        marker = self.marker(name)
        tmp = marker.with_suffix(".done.tmp")
        tmp.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8")
        tmp.replace(marker)
        self.valid[name] = digest(record)
