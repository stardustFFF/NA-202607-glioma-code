# `newAnno/shared/` — 跨 stage 共享的静态资源

V3(`newAnno/`) 此前没有 `shared/`，导致多处脚本用**绝对路径**读项目外的参考资源
（`<upstream analysis tree>\...`、`<upstream analysis tree>\...`）。本目录把 V2(`the earlier V2 analysis tree/shared/`)
中**确有消费方**的资源移植进来，并逐文件记录来源哈希。

## 内容

| 文件 | 大小 | sha256 | 来源 |
|---|---|---|---|
| `references/mh.all.v2026.1.Mm.symbols.gmt` | 48,007 B | `3a21be72…b789f7` | V2 `the earlier V2 analysis tree/shared/references/`；与 `<upstream analysis tree>\resource\mh.all.v2026.1.Mm.symbols.gmt` **逐字节相同** |
| `references/geneset.csv` | 4,761 B | `5edc8280…7bc912` | V2 `the earlier V2 analysis tree/shared/references/` |
| `references/senescence genesets.v2024.1.Hs.tsv` | 18,374 B | `4f56b81f…c0299ce` | V2 `the earlier V2 analysis tree/shared/references/` |
| `metadata/sample_metadata.csv` | 515 B | `cc8d02ea…84d42c` | V2 `the earlier V2 analysis tree/shared/metadata/`；样本 → 分组/时间点映射 |

## 未移植的 V2 资源（有意为之）

- `the earlier V2 analysis tree/shared/utils/*.R`（4 个配色/点图/热图辅助函数）：在 V2 中**没有任何脚本
  `source()` 它们**（对整个 `the earlier V2 analysis tree/` 检索 `shared` 仅命中 `stage01/README.md` 一行），
  属遗留模板。移植进来只会复现 V2 的"已声明未接线"问题。V3 的绘图统一样式改由 `figure-style`
  skill 提供。

## 项目外依赖现状（2026-10-01 复核后）

**已消除**：原先按外部绝对路径读参考资源的 **9 个** stage06 脚本已改为读项目内副本。改动只替换路径、
输入字节未变（哈希逐字节相同），故既有产物无需重跑：

| 脚本 | 原外部路径 | 现指向（哈希相同） |
|---|---|---|
| `check_msigdb_v2026.py` | `<upstream analysis tree>\resource\mh.all.v2026.1.Mm.symbols.gmt` | `shared/references/mh.all.v2026.1.Mm.symbols.gmt`（`3a21be72…`） |
| `inspect_new_senescence_gmt.py`、`parse_msigdb_senescence.py`、`parse_msigdb_senescence_full.py` | `<upstream analysis tree>\resource\geneset\senescence genesets.v2024.1.Hs.tsv` | `shared/references/senescence genesets.v2024.1.Hs.tsv`（`4f56b81f…`） |
| `run_gsea_c3_markers_v1.py`、`run_gsea_c49_markers_v1.py`、`run_ora_c4_multidb_v1.py`、`figure_c4_gsea_dotplot.py`、`figure_c49_gsea_dotplot.py` | `<upstream analysis tree>\outputs\res0.6\All2510.6Marker.csv` | 项目根 `results/tables/All2510.6Marker.csv`（`fb0a6e38…`） |

> 修正：本文件早期版本称 senescence 外部目录"现已不存在"——2026-10-01 实测该外部文件**仍存在且与
> 项目内副本逐字节相同**；当初的问题只是脚本未指向副本，不是资源缺失。

**仍有意的项目外依赖**（非数据资源，保持原样）：

| 依赖 | 出现位置 | 说明 |
|---|---|---|
| `the figure-style runtime (see REPRODUCE.md §5)` | 68 个绘图脚本 | 统一图样式由宿主 skill 提供，不属本项目文件 |
| `python`、`Rscript` | `run_all.py`、`stage08_grn/scripts/03_run_cistarget_shards.ps1` | 本地解释器配置 |
| `<sequencing data root>\…\16例小鼠All_BAM` | `stage07_rna_velocity/scripts/{batch_split,split_bam}.py` | 原始 BAM 位置（315 GB 外部数据源，不入库） |

> 备注：`results/tables/All2510.6Marker_1.csv` 曾是本表的重复副本，已于 2026-10-01 经用户批准删除；
> 保留的 `All2510.6Marker.csv` 与原外部文件逐字节相同（sha256 `fb0a6e38…`）。
