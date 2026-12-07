"""Regression cases for the v1.0.4 pipeline changes."""

import math
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import MagicMock, patch

from pripipe.config import RunConfig
from pripipe.models import Hairpin, Transcript
from pripipe.stages import _DISPATCH, run_stages
from pripipe.stages.anchor import find_pairs, write_outputs
from pripipe.stages.catalog import collect_classes, copy_classifications, dedup_structural
from pripipe.stages.quant import aggregate, kallisto_sample, load_locus_map, stringtie_sample, write_matrix
from pripipe.stages.report import stage_report
from pripipe.stages.resume import OPTIONS, dependencies, file_identity, semantic_source, stage_code
from pripipe.stages.rna import align
from pripipe.tests.test_core import ScratchTest


class HairpinAndDedupTest(ScratchTest):
    def test_preserve_different_junctions_and_source(self):
        hp = Hairpin("chr1", 200, 260, "MIR")
        models = {
            "splice_out": Transcript("splice_out", "chr1", "+", [(100, 165), (350, 600)], "Iso-Seq"),
            "intact": Transcript("intact", "chr1", "+", [(100, 290), (400, 600)]),
            "near": Transcript("near", "chr1", "+", [(103, 290), (400, 600)]),
            "retained_part": Transcript("retained_part", "chr1", "+", [(100, 230), (245, 600)]),
        }
        kept, collapsed = dedup_structural(models, 100, 100, [hp])
        self.assertEqual(collapsed, [("near", "intact")])
        self.assertEqual(kept["intact"].source, "RNA-Seq")
        observed = {p.tx.tid: (p.anchor_type, p.hairpin_state, p.hp_exonic_bp)
                    for p in find_pairs([hp], kept, 0, False)}
        self.assertEqual(observed, {
            "splice_out": ("intronic", "fully_intronic", 0),
            "intact": ("spliced", "intact", 60),
            "retained_part": ("intronic", "junction_spanning", 45),
        })

    def test_same_chain_preserves_state_at_tss(self):
        hp = Hairpin("chr1", 200, 260, "MIR")
        models = {
            "intact": Transcript("intact", "chr1", "+", [(160, 290), (400, 600)]),
            "partial": Transcript("partial", "chr1", "+", [(225, 290), (400, 600)], "Iso-Seq"),
        }
        kept, collapsed = dedup_structural(models, 100, 100, [hp])
        self.assertEqual(set(kept), set(models))
        self.assertFalse(collapsed)
        self.assertEqual(find_pairs([hp], kept, 0, True)[1].hairpin_state, "partial")

    def test_intact_tpm_separates_absent_from_zero(self):
        models = {
            "host": Transcript("host", "chr1", "+", [(100, 165), (350, 600)]),
            "intact": Transcript("intact", "chr1", "+", [(100, 290)]),
        }
        pins = [Hairpin("chr1", 200, 260, "both"), Hairpin("chr1", 300, 325, "host_only")]
        pairs = find_pairs(pins, models, 0, False)
        write_outputs(self.tmp, pairs, [], [], {})
        path = self.tmp / "anchor_pairs.tsv"
        abundance = {
            "s1": {"host": (20.0, 20.0, 0), "intact": (2.0, 2.0, 0)},
            "s2": {"host": (12.0, 12.0, 0), "intact": (0.0, 0.0, 0)},
            "s3": {"host": (12.0, 12.0, 0)},
        }
        all_models = aggregate(load_locus_map(path), abundance)
        intact = aggregate(load_locus_map(path, intact_only=True), abundance)
        self.assertEqual(all_models["both"]["s1"], 22.0)
        self.assertEqual(intact["both"]["s1"], 2.0)
        self.assertEqual(intact["both"]["s2"], 0.0)
        self.assertTrue(math.isnan(intact["both"]["s3"]))
        matrix = self.tmp / "intact.tsv"
        write_matrix(matrix, intact, [{"sample_id": sid, "group": "g"} for sid in ("s1", "s2")], "sum")
        self.assertEqual(matrix.read_text().splitlines()[-1], "host_only\tNA\tNA\tNA\tNA\tNA")


class ResumeTest(ScratchTest):
    def test_reuse_then_recompute_and_recover_missing_output(self):
        bed = self.tmp / "pins.bed"
        bed.write_text("before")
        external = self.tmp / "external"
        external.mkdir()
        cfg = RunConfig(genome=self.tmp / "genome.fa", mirna_bed=bed, out=self.tmp / "out",
                        tmp_dir=self.tmp / "tmp", existing_catalog=external)
        cfg.prepare_dirs()
        calls = []

        def stage(name):
            def write(config, _):
                calls.append(name)
                (config.stage_dir(name) / "result.tsv").write_text(bed.read_text())
            return write

        with patch.dict(_DISPATCH, {"catalog": stage("catalog"), "anchor": stage("anchor")}):
            stages = ["catalog", "anchor"]
            run_stages(cfg, None, stages)
            run_stages(cfg, None, stages)
            self.assertEqual(calls, ["catalog", "anchor"])
            bed.write_text("change")
            with self.assertRaisesRegex(SystemExit, "needs current catalog outputs"):
                run_stages(cfg, None, ["anchor"])
            run_stages(cfg, None, stages)
            self.assertEqual(calls[-2:], ["catalog", "anchor"])
            (cfg.stage_dir("anchor") / "result.tsv").unlink()
            run_stages(cfg, None, stages)
            self.assertEqual(calls, ["catalog", "anchor", "catalog", "anchor", "anchor"])
            self.assertEqual((cfg.stage_dir("anchor") / "result.tsv").read_text(), "change")

    def test_v103_marker_requires_new_output(self):
        cfg = RunConfig(genome=self.tmp / "genome.fa", mirna_bed=self.tmp / "pins.bed",
                        out=self.tmp / "out", tmp_dir=self.tmp / "tmp")
        cfg.prepare_dirs()
        marker = cfg.stage_dir("anchor") / "anchor.done"
        marker.write_text("2026-12-04T09:00:00")
        with self.assertRaisesRegex(SystemExit, "use a new --out"):
            run_stages(cfg, None, ["anchor"])
        self.assertEqual(marker.read_text(), "2026-12-04T09:00:00")


class StrandedCommandsTest(ScratchTest):
    def test_hisat_uses_rf_for_paired_and_f_for_single(self):
        cfg = RunConfig(genome=self.tmp / "genome.fa", mirna_bed=self.tmp / "pins.bed")
        with patch("pripipe.stages.rna.subprocess.Popen") as popen, \
             patch("pripipe.stages.rna.subprocess.run", return_value=SimpleNamespace(returncode=0)):
            child = popen.return_value.__enter__.return_value
            child.wait.return_value = 0
            child.stdout = MagicMock()
            for fq2, strand, flag in (("mates.fq", "rf", "RF"), (None, "fr", "F")):
                limit = 100 if fq2 else None
                align(cfg, Path("reads.fq"), Path(fq2) if fq2 else None, Path("index"),
                      self.tmp / "reads.bam", strand, self.tmp / "splices", self.tmp / "align.log",
                      max_reads=limit)
                cmd = popen.call_args.args[0]
                self.assertEqual(cmd[cmd.index("--rna-strandness") + 1], flag)
                self.assertIn("-2" if fq2 else "-U", cmd)
                if limit:
                    self.assertEqual(cmd[cmd.index("--upto") + 1], str(limit))
                else:
                    self.assertNotIn("--upto", cmd)

    def test_rna_quantifiers_use_per_library_direction(self):
        ka = self.tmp / "kallisto"
        st = self.tmp / "stringtie"
        ka.mkdir()
        st.mkdir()
        sample = {"r1": "one.fq", "r2": "two.fq", "bam": "input.bam", "resolved_strand": "rf"}

        def make_result(cmd, log):
            if cmd[0] == "kallisto":
                (ka / "abundance.tsv").write_text("target_id\tlength\teff_length\test_counts\ttpm\n")
            else:
                (st / "t_data.ctab").write_text("t_name\tFPKM\tcov\n")

        with patch("pripipe.stages.quant._run", side_effect=make_result) as run:
            kallisto_sample(sample, self.tmp / "idx", ka, self.tmp / "k.log", 1)
            self.assertIn("--rf-stranded", run.call_args.args[0])
            sample["resolved_strand"] = "fr"
            stringtie_sample(sample, self.tmp / "genes.gtf", st, self.tmp / "s.log", 1)
            self.assertIn("--fr", run.call_args.args[0])


class FollowupRegressionTest(ScratchTest):
    def make_config(self):
        return RunConfig(genome=self.tmp / "genome.fa", mirna_bed=self.tmp / "pins.bed",
                         rna=self.tmp / "samples.tsv", out=self.tmp / "out",
                         tmp_dir=self.tmp / "tmp")

    def test_metadata_only_change_does_not_invalidate_input(self):
        source = self.tmp / "input"
        source.write_text("same")
        identity = file_identity(source)
        self.assertNotIn("ctime_ns", identity)
        mode = source.stat().st_mode
        source.chmod(mode ^ 0o200)
        try:
            self.assertEqual(identity, file_identity(source))
        finally:
            source.chmod(mode)

    def test_comment_only_change_has_same_fingerprint(self):
        src = self.tmp / "stage.py"
        src.write_text("def process():\n    return True\n")
        before = semantic_source(src)
        src.write_text("# comment\n\ndef process():\n    return True  # trailing\n")
        self.assertEqual(semantic_source(src), before)
        src.write_text("def process():\n    return False\n")
        self.assertNotEqual(semantic_source(src), before)

    def test_all_repository_stage_sources_are_fingerprintable(self):
        package = Path(__file__).resolve().parents[1]
        self.assertTrue(all(len(stage_code(name, package)) == 64 for name in OPTIONS))

    def test_external_bams_do_not_require_rna_outputs(self):
        cfg = self.make_config()
        cfg.rna.write_text("sample_id\tr1\tbam\nsample\t-\tx.bam\n")
        self.assertEqual(dependencies("quant", cfg), ("anchor",))
        cfg.rna.write_text("sample_id\tr1\tbam\nsample\tx.fq\t-\n")
        self.assertEqual(dependencies("quant", cfg), ("anchor", "rna"))
        cfg.strandedness = "fr"
        self.assertEqual(dependencies("quant", cfg), ("anchor",))

    def test_report_has_actionable_missing_quant_error(self):
        cfg = self.make_config()
        with self.assertRaisesRegex(SystemExit, "quant_stats.json.*rerun from quant"):
            stage_report(cfg, SimpleNamespace(facts={}))

    def test_copies_all_external_classification_tables(self):
        cfg = self.make_config()
        external = self.tmp / "sqanti"
        (external / "rna").mkdir(parents=True)
        (external / "iso_classification.txt").write_text(
            "isoform\tstructural_category\niso0\tfull-splice_match\n")
        (external / "rna/rna_classification.txt").write_text(
            "isoform\tstructural_category\nrna0\tfusion\n")
        copied = copy_classifications(external, cfg.stage_dir("catalog"))
        self.assertEqual(copied, ["iso_classification.txt", "rna/rna_classification.txt"])
        self.assertEqual(collect_classes(cfg)["rna0"], "fusion")
