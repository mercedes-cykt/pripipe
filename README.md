# pripipe

[![CI](https://github.com/mercedes-cykt/pripipe/actions/workflows/ci.yml/badge.svg)](https://github.com/mercedes-cykt/pripipe/actions/workflows/ci.yml)

**pripipe** annotates plant **pri-miRNA** transcripts from Iso-Seq and/or RNA-Seq data.
For every pre-miRNA in a supplied BED file it reports which assembled transcripts
contain the hairpin, how those transcripts are structured, and — when RNA-Seq is
available — how strongly each locus is expressed.

```
Iso-Seq (subreads / CCS / FLNC / hq) ─┐
                                      ├─→ transcript catalog ─→ anchoring ─→ pri-miRNA loci
RNA-Seq (FASTQ or BAM) ───────────────┘            ↑
                                          pre-miRNA BED6
```

## Contents

- [Requirements](#requirements)
- [Installation](#installation)
- [Quick start](#quick-start)
- [Inputs](#inputs)
- [Common options](#common-options)
- [Outputs](#outputs)
- [Resuming and reusing runs](#resuming-and-reusing-runs)
- [Reproducibility](#reproducibility)
- [Runtime](#runtime)
- [License](#license)

## Requirements

Python ≥ 3.10 with `pysam`. The heavy lifting is done by external tools, which must
be on `PATH`:

| Stage | Tools |
|---|---|
| Iso-Seq | `ccs`, `lima`, `isoseq3`, `minimap2`, `samtools` |
| RNA-Seq | `fastp`, `hisat2`, `samtools` |
| Assembly | `stringtie` ≥ 3.0 |
| Catalog | `SQANTI3`, `gffread`, `gffcompare` |
| Collapse | `isoseq3 collapse` or Cupcake (`collapse_isoforms_by_sam.py`) |
| Quantification | `kallisto` (FASTQ) or `stringtie -e -B` (BAM) |
| Intervals | `bedtools` |

`SQANTI3` is a mandatory dependency; it is called from its source directory
(`--sqanti3-dir`) rather than from `PATH`.

A tested environment specification is provided in `env/`:

```
env/environment.yml      # rebuild by name
env/spec-explicit.txt    # exact pins, recommended for reproducibility
env/verify_env.sh        # self-check, prints ALL PASS when everything is wired up
```

## Installation

```bash
git clone https://github.com/mercedes-cykt/pripipe.git
cd pripipe

conda env create -f env/environment.yml
conda activate pri-miRNA-pipe
bash env/verify_env.sh

pip install -e .          # provides the `pripipe` command
pripipe --version
```

Activate the environment before running. External tools invoked through
`/bin/sh` (for example `gffread` inside SQANTI3) are only visible once the
environment is active.

## Quick start

A small end-to-end dataset ships in `testdata/` (a 2.4 Mb genome slice):

```bash
bash ci/run_ci.sh
```

A typical run on real data:

```bash
pripipe run \
  --genome  Sta_v4.fasta \
  --mirna-bed mirna_pre.bed \
  --gtf     Sta.gtf \
  --iso     flnc.bam --iso-type flnc \
  --rna     samples.tsv \
  --out     results/ \
  --threads 32
```

Inputs are validated first; the run stops with a non-zero exit code if a gate
fails. Use `pripipe validate` to check inputs without running anything.

## Inputs

### Required

| Input | Description |
|---|---|
| `--genome` | Reference genome FASTA. A `.fai` index is created automatically when missing. |
| `--mirna-bed` | pre-miRNA loci in BED6: `chrom start end name score strand`. Coordinates are 0-based half-open; `name` must be unique (it is the downstream key) and `strand` must be `+` or `-`. |
| `--iso` and/or `--rna` | At least one sequencing input. |

### Optional

| Input | Effect when omitted |
|---|---|
| `--gtf` | No `class_code`, no `genic`/`intergenic` annotation, weaker strand inheritance for unstranded libraries. A warning is emitted. |

### Iso-Seq

`--iso-type` selects the entry point:

| `--iso-type` | Steps performed | Extra requirement |
|---|---|---|
| `subreads` (default) | ccs → lima → refine → cluster2 | `--iso-primers` |
| `ccs` | lima → refine → cluster2 | `--iso-primers` |
| `flnc` | cluster2 | — |
| `hq` | alignment only (already clustered) | — |

All paths continue with `minimap2 -ax splice:hq`, redundancy removal and
`gffread -T`. Multiple `--iso` files are concatenated, so multi-cell libraries
can be passed directly.

For the `cupcake` collapse strategy, `--iso-collapse-c` (minimum alignment
coverage, `-c`) and `--iso-collapse-i` (minimum identity, `-i`) both default to
`0.95` in v1.0.5. **Lower values are more permissive: they produce more
collapsed models (higher recall), but also more false or partial models
(lower precision).** `--iso-collapse-c` was lowered from `0.99` to `0.95`
relative to v1.0.4. The `isoseq3` collapse strategy does not use these two
thresholds.

### RNA-Seq

`--rna` takes a TSV sample sheet with a header:

```
sample_id   r1          r2          bam         group
flowerAA    f1.fq.gz    f2.fq.gz    -           flower
rootAA      -           -           rootAA.bam  root
mix01       m1.fq.gz    m2.fq.gz    mix01.bam   mix
```

- at least one of `r1` and `bam` is required per row;
- supplying both means the BAM is used for assembly and the FASTQ for quantification;
- single-end runs put `-` in `r2`;
- `group` is optional and enables per-group means.
- `strandedness` is optional and overrides `--strandedness` for that row.
  Values are `rf`, `fr`, `unstranded` and `auto`.

Raw FASTQ is cleaned with `fastp` (adapter and quality trimming) before
alignment; pass `--no-fastp-clean` to align the reads exactly as supplied.
Per-sample read counts and duplication rates are written to
`rna/fastp_summary.tsv`. The applied direction for every sample is recorded
in `rna/strandedness.tsv` and used for alignment, assembly and quantification.
Auto mode runs a HISAT2 pilot of up to 150,000 read pairs (or single-end
reads), then performs one full alignment. When there is insufficient evidence,
the table records `unknown` with `unstranded` applied. An existing BAM is used
as supplied. Quantification can use sample-sheet BAMs directly with a reused
catalog; auto direction can be inferred from those BAMs. The manifest records
a string summary in `stages.rna.strandedness` and the individual calls in
`stages.rna.strandedness_by_sample` when the RNA stage was used.

## Common options

| Option | Default | Description |
|---|---|---|
| `--iso-type` | `subreads` | Iso-Seq entry point (see above) |
| `--collapse-strategy` | `cupcake` | Redundancy removal: `cupcake` or `isoseq3` |
| `--iso-collapse-c` | `0.95` | Cupcake collapse minimum alignment coverage (`-c`). Lower is more permissive: more models, but also more false/partial models |
| `--iso-collapse-i` | `0.95` | Cupcake collapse minimum identity (`-i`). Lower is more permissive: more models, but also more false/partial models |
| `--iso-singletons` / `--no-iso-singletons` | on | Keep FLNC reads that cannot be clustered. Higher recall with singletons on; stricter consensus with them off. |
| `--quant-backend` | `auto` | `auto` selects `kallisto` when every sample has FASTQ and `stringtie -e -B` otherwise |
| `--no-quant` | — | Annotation only, skip quantification |
| `--extend-hairpin` | 0 | Search for nearby candidate RNA ends within N bp (0 uses the default 50 bp window) |
| `--min-flank` | 50 | Flag transcripts with less than N bp flanking the hairpin (flagged, never dropped) |
| `--allow-partial` | off | Also report transcripts that cover the hairpin only partially |
| `--dedup` | `structural` | Redundancy removal: collapse transcripts with the same complete junction chain and hairpin retention, with TSS/PAS within tolerance, `cdhit` for cd-hit-est, or `none` |
| `--dedup-tss-tolerance` / `--dedup-pas-tolerance` | 100 | Endpoint tolerance (bp) for structural dedup |
| `--min-transcript-length` / `--max-transcript-length` | 200 / 100000 | Transcripts outside this span are dropped and logged |
| `--max-mono-exon-span` | 10000 | Single-exon models longer than this are flagged, not dropped |
| `--flag-transcript-length` | 50000 | Models spanning more than this are flagged, not dropped |
| `--drop-classes` | `fusion` | Comma-separated SQANTI3 structural categories to remove |
| `--fastp-clean` / `--no-fastp-clean` | on | Clean raw FASTQ with fastp before alignment; disable it when the provider already delivered cleaned reads |
| `--threads` | 8 | Threads passed to the external tools |
| `--from` / `--to` | — | Restrict the run to a range of stages |
| `--existing-catalog` | — | Reuse a finished SQANTI3 output directory |

`pripipe run --help` lists every option with its default.

The `catalog` stage also filters the assembly and removes redundancy. Defaults:
drop transcripts shorter than 200 bp or longer than 100 kb, drop SQANTI3 `fusion`
models, flag (but keep) single-exon models spanning more than 10 kb, then collapse
transcripts that share every splice junction and retain the same parts of the
input hairpins. TSS/PAS may differ by at most 100 bp. The longest model represents
the group. Single-exon models must also overlap. `catalog/collapsed.tsv` records
which models were collapsed and their sources, and `catalog/merged_identical.tsv`
records exact matches from the source catalogs. `catalog/dropped.tsv` holds filter
exclusions and `catalog/filter_stats.json` holds counts. An imported SQANTI3
directory contributes every classification table. The copied files are listed
in `catalog/meta.json`.

Stages, in order: `iso → rna → assemble → catalog → anchor → quant → report`.
Stages that do not apply to the given inputs are skipped automatically.

## Outputs

```
results/
├── catalog/     transcripts.gtf (filtered, non-redundant), transcripts.raw.gtf,
│                meta.json, filter_stats.json, dropped.tsv, flags.tsv, collapsed.tsv
├── anchor/      anchor_pairs.tsv, anchor_loci.tsv, intermediates.tsv, anchor_stats.json
├── quant/       per-sample quantification and matrices
├── pri/
│   ├── pri_mirna.tsv              one row per pri-miRNA locus
│   ├── pri_pairs.tsv              one row per hairpin x transcript pair
│   ├── pri_expression_tpm.tsv, pri_expression_counts.tsv
│   └── pri_expression_intact_tpm.tsv, pri_expression_intact_counts.tsv
├── qc/          validation.json, flagstat_summary.tsv
└── manifest.json
```

`pri_mirna.tsv` key columns:

| Column | Meaning |
|---|---|
| `locus_id` | pre-miRNA name from the BED file |
| `n_transcripts` | supporting transcripts |
| `n_structures` | distinct exon chains among them (redundancy is visible) |
| `n_spliced`, `n_intronic` | structure of the supporting transcripts |
| `anchor_type` | dominant structure of the locus |
| `evidence_level` | `L1_iso`, `L2_rnaseq` or `L3_annotation` |
| `genomic_env` | `genic-exonic`, `genic-intronic`, `intergenic` or `unknown` |
| `locus_class` | `dedicated` (miRNA-only) or `shared` (overlaps a gene, or shares its pri with another miRNA) |
| `locus_partners` | partners of a shared locus, `gene:<id>` / `miRNA:<id>`, `;`-separated; `-` when dedicated |
| `class_code` | SQANTI3 structural category |
| `n_intermediates` | processing intermediates observed at the locus |
| `pri_sum_tpm`, `pri_sum_tpm_max`, `tpm_<group>` | Expression summed across all anchor candidates |
| `n_intact`, `n_fully_intronic`, `n_junction_spanning` | Number of candidate models in each state |
| `intact_sources` | Catalog sources supporting intact models |
| `intact_sum_tpm`, `intact_tpm_<group>` | Expression summed across intact candidates |

Pair-level tables add `hairpin_state` (`intact`, `fully_intronic`,
`junction_spanning`, or `partial`), `hp_exonic_bp`, `representative_source`
and `state_sources`. Intact means the full hairpin is present within a single
exon of a model. In schema 1.3 the explicit `fully_intronic` state is distinct
from the legacy `anchor_type=intronic` category, which includes junction-spanning
models. Expression matrices use `NA` if no eligible model has a finite value
for a sample. A quantified zero is recorded as `0`. Counts from the StringTie
backend are `NA`.

`intermediates.tsv` lists transcripts whose end stops at a hairpin boundary,
i.e. 5' or 3' remnants of processing.

## Resuming and reusing runs

Each stage writes `<stage>/<stage>.done` with an input/dependency fingerprint
and output metadata after success. Files are checked by path, size and mtime,
with content hashes for files up to 1 MiB. Code fingerprints use the syntax of
the stage and its shared helpers, so a comment edit leaves checkpoints valid.
An unchanged run can skip verified stages. If inputs, parameters or outputs change, rerun from
the earliest affected stage. Stale or interrupted stage files are moved to
`<out>/.pripipe-stale/` before a rebuild. A v1.0.3 output directory requires
a separate `--out` for v1.0.4.
v1.0.5 changes the default `--iso-collapse-c` from 0.99 to 0.95; the stage
fingerprint records parameters, so pass the old value explicitly or use a
new `--out` when reproducing a v1.0.4 run.

```bash
# resume from catalog after changing the hairpin BED
pripipe run ... --from catalog --to report

# reuse an existing SQANTI3 run
pripipe run ... --existing-catalog sqanti3_out --catalog-sources iso
```

## Reproducibility

`manifest.json` records the input paths and sizes, every parameter, the stage
statistics, the validation warnings and the tool versions (including
`git describe` of the SQANTI3 checkout). Together with the versioned environment
in `env/` it is sufficient to reproduce a run.

`pri_mirna.tsv` carries a `schema_version` column so that tables from different
releases can be told apart.

## Runtime

| Dataset | Resources | Wall time |
|---|---|---|
| `testdata/` (2.4 Mb slice, 115 transcripts, 1,208 read pairs) | 8 threads | ~20 s |
| Iso-Seq FLNC library, 46k FLNC reads, with Cupcake collapse | 24 threads | ~13 min |

Iso-Seq runs that start from raw subreads are dominated by `ccs`.

## License

GNU General Public License v3.0. See [LICENSE](LICENSE).

Copyright (C) 2026 mercedes-cykt &lt;mrcdes@163.com&gt;
