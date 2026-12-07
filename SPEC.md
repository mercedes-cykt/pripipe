# pripipe 设计规格（v0.1，冻结中）

植物 pri-miRNA 获取工具：**输入转录本 + pre-miRNA 坐标 → 输出哪些转录本是 pri-miRNA**。
不做 miRNA 鉴定、不做 PEI/isomiR 等下游分析；有 RNA-Seq 时输出 pri 表达。

## 1. 输入契约

| 参数 | 必需性 | 默认 | 说明 |
|---|---|---|---|
| `--genome` | 必需 | — | FASTA；`.fai` 缺失自动 `samtools faidx` |
| `--mirna-bed` | 必需 | — | 前体 BED6；`name` 唯一、`strand` ∈ `+/-` |
| `--iso` | 与 `--rna` 至少一个 | — | 可多值（多 SMRT Cell） |
| `--iso-type` | 否 | `subreads` | `subreads\|ccs\|flnc\|hq` |
| `--iso-primers` | `subreads`/`ccs` 时必需 | — | lima 用；缺失在 validate 阶段直接失败 |
| `--iso-barcode-set` | 否 | — | refine 用（多重混样） |
| `--iso-min-rq` | 否 | 0.9 | ccs |
| `--rna` | 与 `--iso` 至少一个 | — | 样本清单 TSV |
| `--gtf` | 否 | — | GTF/GFF3；缺失降级 + 警告 |
| `--strandedness` | 否 | `auto` | `auto\|rf\|fr\|unstranded` |
| `--quant` / `--no-quant` | 否 | on | |
| `--quant-backend` | 否 | `auto` | `auto\|kallisto\|stringtie` |
| `--extend-hairpin` | 否 | 0 | bp |
| `--min-flank` | 否 | 50 | bp |
| `--allow-partial` | 否 | false | |
| `--multi-hairpin` | 否 | `per-hairpin` | `per-hairpin\|merge` |
| `--threads` / `--tmp-dir` / `--out` | 否 | 8 / `./tmp` / `./pripipe_out` | 禁止 `/tmp` |

模式由输入自动推断：仅 `--iso` → `iso`；仅 `--rna` → `rna`；都给 → `both`。

### 样本清单（`--rna`）

必须有表头；列名固定：

```
sample_id   r1          r2          bam         group
flowerAA    f1.fq.gz    f2.fq.gz    -           flower
rootAA      -           -           rootAA.bam  root
```

- `r1` 与 `bam` 至少给一个；两者都给 = BAM 用于组装、FASTQ 用于 kallisto 定量；
- SE 时 `r2` 写 `-`；
- `group` 缺失 → 告警继续（只出 per-sample）。

## 2. 阶段流水

| 阶段 | 说明 |
|---|---|
| `iso` | 按 `--iso-type`：ccs → lima → refine → cluster2 → minimap2 → isoseq3 collapse → gffread -T |
| `rna` | FASTQ → hisat2（或直接用 BAM） |
| `assemble` | StringTie 逐样本 + merge（有 GTF 则 `-G`） |
| `catalog` | **SQANTI3 必选**（源码 v5.5.4）→ 归一化 catalog + 并集去冗余 |
| `anchor` | hairpin × 转录本双路挂靠 + 中间体 + 证据分级 |
| `quant` | `auto`：所有样本都有 FASTQ 时使用 kallisto，其他情况使用 `stringtie -e -B` |
| `report` | `pri_mirna.tsv` + 表达矩阵 + manifest |

每阶段完成后写入 `<stage>.done`，记录输入、参数、上游阶段及输出文件。续跑时校验这些信息，失效产物移至 `.pripipe-stale/`。v1.0.3 的结果目录请另设 `--out`。

## 3. 输出（schema 1.3）

```
out/
├── catalog/transcripts.gtf        # 过滤 + 去冗余后的 catalog
├── catalog/transcripts.raw.gtf    # 过滤前的原始 catalog（留档）
├── catalog/meta.json              # provenance + 过滤/去重统计
├── catalog/filter_stats.json      # 同上，独立文件
├── catalog/dropped.tsv            # 被删转录本 + 原因
├── catalog/flags.tsv              # 保留但标记（超长单外显子 / >50 kb）
├── catalog/collapsed.tsv          # 去重成员、代表、来源及合并判据
├── catalog/merged_identical.tsv   # 跨来源完全相同的模型
├── pri/pri_mirna.tsv              # 主表：一行一个 pri-miRNA 位点
├── pri/pri_pairs.tsv              # 证据表：一行一个 hairpin×transcript 对
├── pri/pri_expression_tpm.tsv     # 位点 × 样本 TPM（+ group 均值）
├── pri/pri_expression_counts.tsv  # 同上（StringTie 时为 NA）
├── pri/pri_expression_intact_tpm.tsv     # 仅汇总完整保留发夹的模型
├── pri/pri_expression_intact_counts.tsv  # 对应计数，StringTie 时为 NA
├── rna/strandedness.tsv           # 每个样本请求、检测和实际使用的方向
├── qc/validation.json, flagstat_summary.tsv, rna/fastp_summary.tsv
└── manifest.json                  # 输入 md5/参数/工具版本/阶段统计
```

`pri_mirna.tsv` 字段（包含存在的组织或实验分组）：

```
schema_version, locus_id, chrom, hp_start, hp_end, strand, hp_length,
n_transcripts, n_structures, n_spliced, n_intronic, n_partial, anchor_type, transcripts,
sources, evidence_level, flank_5p_max, flank_3p_max, genomic_env,
locus_class, locus_partners, class_code,
n_intermediates, n_fl, expr_backend, pri_sum_tpm, pri_sum_tpm_max,
pri_sum_tpm_max_sample, n_samples_detected, tpm_<group>..., pri_sum_counts,
n_intact, n_fully_intronic, n_junction_spanning, intact_sources, intact_sum_tpm, intact_tpm_<group>...
```

- `anchor_type`：保留旧版主导类型。逐对明细使用 `hairpin_state`（intact / fully_intronic / junction_spanning / partial）、`hp_exonic_bp`、`representative_source` 和 `state_sources`。
- 完整发夹丰度按保留整个发夹的模型求和。缺少完整模型或样本没有任何可用定量值时填 `NA`，定量估计为零时填 `0`。旧 `anchor_type=intronic` 仍合并完全内含子型与跨接头型。
- `genomic_env`：相对参考注释同链判定（genic-exonic / genic-intronic / intergenic）
- `locus_class`：`dedicated`（只产 miRNA）或 `shared`（发夹与同链基因 body 重叠 ≥1 bp，或支持转录本里还含另一个位点的完整发夹）
- `locus_partners`：共享伙伴，`gene:<gene_id>` / `miRNA:<locus_id>`，`;` 分隔；dedicated 写 `-`。miRNA 共用是转录本级判据，因此只代表“可检出的共用”
- `evidence_level`：`L1_iso`（有 Iso-Seq 支持）/ `L2_rnaseq` / `L3_annotation`
- `n_samples_detected`：`pri_sum_tpm ≥ 1` 的样本数
- `class_code`：SQANTI3 `*classification.txt` 的 structural_category，多位点用 `/` 连接

## 4. 校验闸门（`pripipe validate`）

| 编号 | 检查 | 判定 |
|---|---|---|
| G0 | 基因组 + `.fai` | 自动生成；失败 = error |
| G1 | 染色体命名（BED/GTF/BAM vs fai） | 全不匹配 = error；部分缺失 = warning |
| G2 | BED6 合法（0-based、边界、strand、ID 唯一、长度 50–1500） | 非法 = error；长度越界 = warning |
| G3 | BAM 剪接性（CIGAR 含 `N`） | 抽样 20k reads 中 0 条 = error |
| G4 | BAM 完整性（保留 unmapped、MAPQ 过滤痕迹） | warning |
| G5 | hairpin 相互重叠 | warning（多顺聚族合法） |
| G6 | `subreads`/`ccs` 必须有 primers | error |
| G7 | SQANTI3 存在 + 版本记录 | error / warning |

## 5. 依赖契约

- **SQANTI3 必选**：源码 `v5.5.4`（git `v5.5.4-19-g4f2bf55`），路径 `/nfs/users/zhaojw/software/SQANTI3`；manifest 记录 `git describe`；
- 统一环境 `pri-miRNA-pipe`（`env/environment.yml` + `env/spec-explicit.txt`）；
- 定量后端：`kallisto 0.51.1`、`stringtie 3.0.3`（`-e -B`）。

## 6. 判据默认值（2026-11-04 定稿）

| 判据 | 取值 | 语义 |
|---|---|---|
| hairpin 长度合理区间 | `[50, 500]` nt | 越界只 warning，不阻断 |
| hairpin `name` 重复 | **error** | 名字是主键，不自动加后缀（否则与原注释对不上） |
| BAM 剪接性抽样 | 前 20,000 条 mapped reads | 0 条含 `N` 时：**≥5000 条 sampled → error**；**<5000 → warning**（样本量不足以区分"没做剪接比对"与"数据本身无跨剪接 reads"，如合成/测试数据） |
| MAPQ 过滤启发式 | 仅当 sampled ≥ 5000 时启用 | 全 0 或全非 0 各一条 warning |
| 染色体命名不全匹配 | warning | 支持近缘物种映射 |
| unmapped reads = 0 | warning | 定量分母截断 |

### 6.1 catalog 过滤与去重（2026-11-05 用花+叶 6 库校准）

| 判据 | 取值 | 语义 |
|---|---|---|
| `--min/max-transcript-length` | 200 / 100,000 bp | 超出即丢弃并记入 `dropped.tsv` |
| `--max-mono-exon-span` | 10,000 bp | 单外显子超长只标记 |
| `--flag-transcript-length` | 50,000 bp | 超长只标记（实测 270 条） |
| `--drop-classes` | `fusion` | SQANTI3 类别黑名单（实测仅 0.2%） |
| `--dedup` | `structural` | 同外显子链 + TSS/PAS 容差聚类，保留最长 |
| `--dedup-tss/pas-tolerance` | 100 bp | 由折叠曲线拐点定（1.8%→5.6%→7.3%） |
| `--fastp-clean` | 开 | 原始 FASTQ 先清洗；`--no-fastp-clean` 用于已清洗数据 |
