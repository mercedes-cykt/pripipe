#!/usr/bin/env python3
"""RNA-Seq stage: FASTQ -> filtered -> spliced BAM (or accept existing BAMs).

Outputs ``<out>/rna/bams/<sample>.bam`` which both `assemble` and `quant` read,
plus a library strandedness call in ``strandness.txt``.
"""

from __future__ import annotations

import csv
import json
import shutil
import subprocess
import sys
from pathlib import Path

from ..config import RunConfig
from ..utils import env_with_env_bin, missing_tool_message


def _status(msg: str) -> None:
    sys.stderr.write(f"[rna] {msg}\n")


def _run(cmd: list[str], log: Path) -> None:
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a", encoding="utf-8") as fh:
        fh.write("\n$ " + " ".join(cmd) + "\n")
        fh.flush()
        try:
            proc = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT,
                                  env=env_with_env_bin())
        except FileNotFoundError:
            raise RuntimeError(missing_tool_message(cmd[0])) from None
    if proc.returncode != 0:
        raise RuntimeError(f"command failed ({proc.returncode}): {' '.join(cmd)} (see {log})")


def ensure_index(cfg: RunConfig, logs: Path) -> Path:
    """Return the hisat2 index prefix, building it only when unavoidable."""
    if cfg.hisat2_index:
        prefix = cfg.hisat2_index
        if not any(Path(str(prefix) + ext).exists() for ext in (".1.ht2", ".1.ht2l")):
            raise SystemExit(f"rna: hisat2 index not found at {prefix}")
        return Path(prefix)
    prefix = cfg.stage_dir("rna") / "index" / "hisat2" / "genome"
    if any(Path(str(prefix) + ext).exists() for ext in (".1.ht2", ".1.ht2l")):
        return prefix
    prefix.parent.mkdir(parents=True, exist_ok=True)
    _status(f"building hisat2 index (this can take 20-40 min): {prefix}")
    _run(["hisat2-build", "-p", str(cfg.threads), str(cfg.genome), str(prefix)],
         logs / "hisat2_build.log")
    return prefix


def read_fastp_json(path: Path) -> dict | None:
    """Pull the numbers worth reporting out of a fastp JSON report."""
    if not path.exists():
        return None
    try:
        d = json.loads(path.read_text(encoding="utf-8"))
    except (json.JSONDecodeError, OSError):
        return None
    before = d.get("summary", {}).get("before_filtering", {})
    after = d.get("summary", {}).get("after_filtering", {})
    dup = d.get("duplication", {}).get("rate", float("nan"))
    return {
        "sample": path.stem,
        "reads_before": before.get("total_reads", "NA"),
        "reads_after": after.get("total_reads", "NA"),
        "q30_before": round(before.get("q30_rate", float("nan")), 4),
        "q30_after": round(after.get("q30_rate", float("nan")), 4),
        "duplication_rate": round(dup, 4),
    }


def detect_strandness(bams: list[tuple[str, Path]], out: Path) -> str:
    """Read1 vs XS-tag concordance on the first available BAM."""
    try:
        import pysam
    except ImportError:
        return "unknown"
    for _, bam in bams:
        concordant = total = 0
        try:
            with pysam.AlignmentFile(str(bam), "rb") as af:
                for rec in af.fetch(until_eof=True):
                    if (rec.is_unmapped or rec.is_read2 or rec.is_secondary
                            or rec.is_supplementary or rec.mapping_quality < 20):
                        continue
                    xs = rec.get_tag("XS") if rec.has_tag("XS") else None
                    if xs not in ("+", "-"):
                        continue
                    total += 1
                    if (rec.is_reverse and xs == "-") or (not rec.is_reverse and xs == "+"):
                        concordant += 1
                    if total >= 200_000:
                        break
        except (OSError, ValueError):
            continue
        if total >= 1000:
            ratio = concordant / total
            call = "rf" if ratio < 0.35 else ("fr" if ratio > 0.65 else "unstranded")
            out.write_text(f"{call}\t{ratio:.3f}\t{total}\n", encoding="utf-8")
            return call
    return "unknown"


AUTO_PILOT_READS = 150_000


def requested_strand(cfg: RunConfig, sample: dict) -> str:
    return sample.get("strandedness") or cfg.strandedness


def resolved_strands(cfg: RunConfig) -> dict[str, str]:
    path = cfg.stage_dir("rna") / "strandedness.tsv"
    if not path.exists():
        return {}
    with path.open(encoding="utf-8") as fh:
        return {r["sample_id"]: r["applied"]
                for r in csv.DictReader(fh, delimiter="\t")}


def align(cfg: RunConfig, fq1: Path, fq2: Path | None, index: Path, dst: Path,
          strand: str, splices: Path, log: Path, *, max_reads: int | None = None) -> None:
    hisat = ["hisat2", "-p", str(cfg.threads), "-x", str(index), "--dta",
             "--novel-splicesite-outfile", str(splices)]
    if strand in ("rf", "fr"):
        hisat += ["--rna-strandness", strand.upper() if fq2 else strand[0].upper()]
    if max_reads is not None:
        hisat += ["--upto", str(max_reads)]
    hisat += ["-1", str(fq1), "-2", str(fq2)] if fq2 else ["-U", str(fq1)]
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a", encoding="utf-8") as fh:
        fh.write("\n$ " + " ".join(hisat) + " | samtools sort\n")
        fh.flush()
        with subprocess.Popen(hisat, stdout=subprocess.PIPE, stderr=fh,
                              env=env_with_env_bin()) as process:
            try:
                sort = subprocess.run(["samtools", "sort", "-@", str(cfg.threads), "-o", str(dst)],
                                      stdin=process.stdout, stderr=fh, env=env_with_env_bin())
            finally:
                process.stdout.close()
            if process.wait() or sort.returncode:
                raise RuntimeError(f"alignment failed for {dst.stem} (see {log})")


def stage_rna(cfg: RunConfig, rep) -> None:
    from .quant import load_samples

    out_dir = cfg.stage_dir("rna")
    bam_dir = out_dir / "bams"
    logs = out_dir / "logs"
    bam_dir.mkdir(parents=True, exist_ok=True)
    samples = load_samples(cfg)
    if not samples:
        raise SystemExit("rna: empty --rna sample sheet")
    index = ensure_index(cfg, logs) if any(not s["bam"] for s in samples) else None
    records = []
    fastp_rows = []
    for sample in samples:
        sid = sample["sample_id"]
        dst = bam_dir / f"{sid}.bam"
        requested = requested_strand(cfg, sample)
        called = requested
        input_bam = sample["bam"]
        if input_bam:
            shutil.copy2(input_bam, dst)
            if requested == "auto":
                called = detect_strandness([(sid, dst)], logs / f"{sid}_strand.txt")
        else:
            fq1 = Path(sample["r1"])
            fq2 = Path(sample["r2"]) if sample["r2"] else None
            if cfg.fastp_clean:
                clean1 = out_dir / "fastq" / f"{sid}_1.fq.gz"
                clean2 = out_dir / "fastq" / f"{sid}_2.fq.gz"
                clean1.parent.mkdir(parents=True, exist_ok=True)
                summary = clean1.parent / f"{sid}.json"
                cmd = ["fastp", "-i", str(fq1), "-o", str(clean1),
                       "-w", str(min(8, cfg.threads)), "-j", str(summary),
                       "-h", str(clean1.parent / f"{sid}.html")]
                if fq2:
                    cmd += ["-I", str(fq2), "-O", str(clean2)]
                _run(cmd, logs / f"{sid}_fastp.log")
                fq1, fq2 = clean1, clean2 if fq2 else None
                qc = read_fastp_json(summary)
                if qc:
                    fastp_rows.append(qc)

            splices = out_dir / f"{sid}.splicesites"
            log = logs / f"{sid}_hisat2.log"
            if requested == "auto":
                pilot = out_dir / f"{sid}.pilot.bam"
                align(cfg, fq1, fq2, index, pilot, "unstranded", splices, log,
                      max_reads=AUTO_PILOT_READS)
                called = detect_strandness([(sid, pilot)], logs / f"{sid}_strand.txt")
                pilot.unlink()
                align(cfg, fq1, fq2, index, dst, called, splices, log)
            else:
                align(cfg, fq1, fq2, index, dst, called, splices, log)
        applied = called if called != "unknown" else "unstranded"
        _status(f"{sid}: requested={requested}, call={called}, applied={applied}")
        _run(["samtools", "index", str(dst)], logs / f"{sid}_index.log")
        records.append({"sample_id": sid, "requested": requested, "call": called,
                        "applied": applied, "bam_source": "provided" if input_bam else "hisat2"})

    def write_rows(path, rows):
        with path.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, list(rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)

    write_rows(out_dir / "strandedness.tsv", records)
    modes = sorted({r["applied"] for r in records})
    (out_dir / "strandness.txt").write_text(
        (modes[0] if len(modes) == 1 else "mixed") + "\tna\tna\n", encoding="utf-8")
    if fastp_rows:
        write_rows(out_dir / "fastp_summary.tsv", fastp_rows)
    rep.facts["rna"] = {"samples": len(records),
                        "strandedness": modes[0] if len(modes) == 1 else "mixed",
                        "strandedness_by_sample": records}
