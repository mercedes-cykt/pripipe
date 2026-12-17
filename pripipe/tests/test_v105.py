"""Regression cases for the v1.0.5 collapse-threshold options."""
from __future__ import annotations

import unittest
from pathlib import Path

from pripipe.cli import _config, build_parser
from pripipe.config import RunConfig


class CollapseThresholdTest(unittest.TestCase):
    def test_config_defaults(self) -> None:
        cfg = RunConfig(genome=Path("genome.fa"), mirna_bed=Path("mirna.bed"))
        self.assertEqual(cfg.iso_collapse_c, 0.95)
        self.assertEqual(cfg.iso_collapse_i, 0.95)

    def test_cli_defaults(self) -> None:
        args = build_parser().parse_args(["validate", "--genome", "g", "--mirna-bed", "m"])
        cfg = _config(args)
        self.assertEqual(cfg.iso_collapse_c, 0.95)
        self.assertEqual(cfg.iso_collapse_i, 0.95)

    def test_cli_explicit_values(self) -> None:
        args = build_parser().parse_args([
            "validate", "--genome", "g", "--mirna-bed", "m",
            "--iso-collapse-c", "0.90", "--iso-collapse-i", "0.85",
        ])
        self.assertEqual(args.iso_collapse_c, 0.90)
        self.assertEqual(args.iso_collapse_i, 0.85)
        cfg = _config(args)
        self.assertEqual(cfg.iso_collapse_c, 0.90)
        self.assertEqual(cfg.iso_collapse_i, 0.85)


if __name__ == "__main__":
    unittest.main()
