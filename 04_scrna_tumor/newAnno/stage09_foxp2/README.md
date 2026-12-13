# `newAnno/stage09_foxp2/` — fig5b: FOXP2 交集基因 → FOXP2 功能；fig6b: 4 集合交集复现与统计

fig5b 的落点（用户 2026-10-01 口径）：**只取 FOXP2 的交集基因，再去分析 FOXP2 的功能**。
本轮不做新图。fig6b 的 4 集合 Venn 已**逐位复现**（见下），并补上统计检验。

## 输入

| 路径 | 用途 |
|---|---|
| `R:/BulkSeq/outputs/senescence/251_4stage_gene_trace_v3_WT0/tables/07_WT_based_retained_trace_strict_genes.csv` | 集合 A：U251 retained-trace (WT-based, strict)，**n = 68** |
| `R:/BulkSeq/outputs/senescence/251_4stage_gene_trace_v3_WT0_tissue_priority_final/tables/08_tissue_deg_standardized.csv` | 集合 B 的重建源（59,368 行，`tissue_pvalue` 排序取前 836）= "IDHwt-GB-Sene DEGs" |
| `newAnno/results/tables/foxp2_human_pathways/raw/*.gmt` | 5 个本地 Enrichr 人类库（GO_BP_2023 / KEGG_2021_Human / MSigDB_Hallmark_2020 / Reactome_Pathways_2024 / WikiPathways_2024_Human）；用来定义 ORA universe = 17,660 基因 |
| `R:/NTRKs.txt` | NTRK family，n = 134 |
| `F:/华为云盘/汇报/组图/20260915/figure5 F2  0930-01.jpg` | 参考图（只读），fig5b 读数来源 |
| `D:/ALL Data/SMZY/20240410生命知源cell/CIN induce/0429/6.Differential/DiffGenes/WT251AZ_vs_WT251.diffGenes.xlsx` | fig6b 集合 A = CIN vs WT；上调用 `log2FC>1 & p<0.05`（全部 biotype），**n = 647** |
| `D:/ALL Data/SMZY/20240410生命知源cell/20250213-F2OE/results/6.Differential/DiffGenes/U251_FOXP2_vs_U251_NC.diffGenes.xlsx` | fig6b 集合 B = FOXP2 OE vs NC；上调 **且限 protein_coding**，n = 671 |
| `D:/ALL Data/SMZY/20240410生命知源cell/CIN induce/0429/6.Differential/DiffGenes/CR251_2_vs_WT251.diffGenes.xlsx` | fig6b 集合 C = Relapse vs WT；上调用 `log2FC>1 & p<0.05`，**n = 1461** |
| `R:/NERVOUS_SYSTEM_DEVELOPMENT.v2026.1.Hs.txt` | 384 基因；**fig5b 集合 C 的候选来源文件（尺寸吻合，分区 5/7 命中）** |

**外部输入缺口**：deck 里集合 B 的原始文件 `R:/TissueBulk/DiffGenes/WT_High_vs_WT_Low.diffGenes.xlsx`
在 `R:` 上已不存在，故 B 由上述标准化衍生文件重建。

## 脚本与产物

| 脚本 | 作用 | 产物 |
|---|---|---|
| `scripts/01_foxp2_intersection_genes.py` | A ∩ B 交集基因；3 条 B 重建路线；`top836_by_tissue_pvalue` 路线给出 **A ∩ B = 4**：`ANK3, FOXP2, HEY1, MCAM` | `results/tables/foxp2_intersection_v1/foxp2_intersection_genes_v1.csv`、`foxp2_intersection_summary_v1.csv`、`fig5b_setB_reconstruction_sweep_v1.csv` |
| `scripts/02_foxp2_function_ora.py` | FOXP2 功能：5 个 ChIP/OE 靶集合 → ORA（超几何 + BH）＋ 集合对集合检验 | `results/tables/foxp2_function_v1/` 6 表，含 `foxp2_target_ora_v1.csv`（14,008 行） |
| `scripts/03_figure_foxp2_function.py` | FOXP2 功能汇总图 | `figures/fig_foxp2_function_ora_v1.png` + 同名 PDF |
| `scripts/04_fig5b_venn_3set_reading.R` | **三集合读数订正**：固定参考图 fig5b 的 3 集合分区；用 55,158 个候选集合（MSigDB 26.1 人类全集 + 本地 Enrichr）检验第三集合 | `results/tables/foxp2_intersection_v1/fig5b_venn_3set_deck_reading_v1.csv`、`fig5b_candidateC_named_v1.csv`、`fig5b_candidateC_signature_matches_v1.csv` |
| `scripts/05_fig6b_venn_4set_provenance_and_stats.py` | **fig6b 4 集合溯源 + 复现 + 统计**：锁定 4 集合的源文件/阈值；复现 4 个专属区计数、中心区与百分比分母；超几何/BH/基因标签置换检验 | `results/tables/fig6b_venn_v1/`（5 表 + 1 JSON） |

## 关键结果

### fig5b 是 3 个集合（订正 `01_` 的 2 集合表述）

参考图读数：A = Retained genes n=68，B = IDHwt-GB-Sene DEGs n=836，
C = **Nervous System Development n=384**；分母 |A∪B∪C| = 1,251。

| 分区 | 图上标注 |
|---|---|
| 仅 A | 61 (4.9%) |
| A ∩ B | 3 (0.2%) |
| 仅 B | 803 (64.2%) |
| A ∩ C | 3 (0.2%) |
| B ∩ C | 29 (2.3%) |
| 仅 C | 351 (28.1%) |
| **A ∩ B ∩ C** | **FOXP2**（红色，未标数） |

三集合各自的 `n=` 只有在中心区计数 = 1 时才闭合（61+3+3+1=68；3+803+29+1=836；
3+29+351+1=384），故中心区确实是 FOXP2 单基因 → 即用户口径
「IDHwt-GB DEG ∩ U251 retained gene ∩ neuron development = FOXP2」。

- A 侧可复现：B 取 `top836_by_tissue_pvalue` 时 A ∩ B = `ANK3, FOXP2, HEY1, MCAM`
  （= 图上 pairwise 3 + 中心 1）。
- C 侧不可完全复现：MSigDB 26.1 与本地 Enrichr 中**没有任何**名为 nervous system
  development 的集合是 384 基因（同名集合 n = 20/45/140/278/445/562/433/447 等）；
  55,158 个候选集合中**没有一个**满足图上签名（|A∩C|=4、|B∩C|=30、|A∩B∩C|=1）。
- 最接近的可复现代替：`GOBP_CENTRAL_NERVOUS_SYSTEM_DEVELOPMENT`（n=1,067）给出
  |A∩C| = 4、|A∩B∩C| = 1，且 **FOXP2 是 A∩B 四个基因中唯一属于该集合者**——
  A 侧与中心区结论一致；差异仅在集合规模（1,067 vs 384）与 |B∩C|（49 vs 30）。

### fig6b 是 4 个集合，且已**逐位复现**

参考图读数（`Figure6 0930_画板 1.jpg` panel b）：专属区 `419 (16.6%)` / `447 (17.7%)` /
`1209 (47.9%)` / `120 (4.8%)`，中心区 `2 (0.1%)` = **NTRK2 + PCSK5**，分母 = 1,251
（= |A∪B∪C∪D| = **2,523**，图上百分比即"占并集"）。

`scripts/05_` 用下列 4 个源与阈值**逐位复现全部 5 个数字**（含分母 2,523）：

| 集合 | 源文件 | 阈值 | n | 专属区（实测） |
|---|---|---|---|---|
| A CIN vs WT | `WT251AZ_vs_WT251.diffGenes.xlsx` | `log2FC>1 & p<0.05`（全 biotype） | 647 | **419** |
| B FOXP2 OE vs NC | `U251_FOXP2_vs_U251_NC.diffGenes.xlsx` | 同上 **＋只留 protein_coding** | 671 | **447** |
| C Relapse vs WT | `CR251_2_vs_WT251.diffGenes.xlsx` | `log2FC>1 & p<0.05` | 1,461 | **1209** |
| D Signaling_by_NTRKs | `R:/NTRKs.txt` | 名单本身（140 行 / 134 唯一） | 134 | **120** |
| A∩B∩C∩D | — | — | — | **2 = NTRK2, PCSK5** |

- **B 必须限 protein_coding** 才能得到 447；**D 必须用 `R:/NTRKs.txt` 的 134 唯一基因**
  才能得到 120。这两条是最关键的复现条件（去掉任一条即偏离）。
- 三集合核心区（A∩B∩C，不含 NTRK）= 57 基因，**`FOXP2` 本身就在其中**；`NTRK2`/`PCSK5`
  是其中唯二落入 NTRK 模块者。
- NTRK 模块的分布：`NTRK2` 三对比全上调；`NTRK1` 仅复发上调；`NTRK3` 仅 OE 上调；
  `NGF` 仅 CIN 上调；**`BDNF` 只在模块内、三对比均不上调**（与 panel f「FOXP2-OE 降低
  BDNF 蛋白」方向一致）。

### fig6b 的统计口径（关键订正）

- **图上百分比的分母（并集 2,523）不能当零假设背景**：并集是 4 个集合自身的产物，
  用它做背景会自我抵消。用 N = 2,523 时中心区期望 3.13 > 实测 2，p = 0.83（"不富集"）
  —— 这个数**不是**阴性结果，而是背景选错的产物。
- **有效零假设**（N = 三个对比共同检验到的基因数）：

| 检验 | 实测 | 期望 | p（N=59,368） | p（N=30,957 表达基因） | BH q |
|---|---|---|---|---|---|
| NTRK 模块 ∩ CIN-up | 6 | 1.46 | 0.0036 | 0.063 | 0.073 |
| NTRK 模块 ∩ FOXP2OE-up | 7 | 1.52 | **0.00087** | **0.027** | 0.047 |
| NTRK 模块 ∩ Relapse-up | 6 | 3.30 | 0.114 | 0.610 | 0.61 |
| **NTRK 模块 ∩ A∩B∩C（中心区）** | **2** | **0.13** | **0.0080** | **0.027** | 0.047 |

  基因标签置换（N=30,957，2×10⁴ 次）交叉验证中心区 p = **0.0267**（与超几何 0.0271 一致）。
- **诚实标注**：复发这一腿最弱（p = 0.114）。中心区由 `NTRK2` 主导——单基因水平
  `NTRK2` 落进 59 基因核心的概率 p = 0.0019（未经 134 基因校正），`PCSK5` 同值；
  三对比里只有 `NTRK2` 在复发对比中通过 FDR（`padj = 1.1e-5`, `log2FC = 2.68`），
  在 CIN 对比中 `padj = 0.104`（**不过 FDR**），在 OE 对比中 `padj ≈ 0`。
- 三个对比共享 WT251 对照，彼此**不独立**，故三路交叠的显著性不宜再乘性夸大。

### FOXP2 功能

- 靶集合：5 个 ChIP/OE 集 → union **1,855**；≥2/5 共识 **199**；NEURO2A(mouse) 映射 **770**。
- union ORA 首位为信号/生长因子类，而非神经发育类：Reactome *Signal Transduction*
  (351/2,613, FDR 2.8e-8)、Hallmark *TNFα Signaling via NF-κB* (47/200, 3.8e-7)、
  *Hypoxia* (44/200, 4.3e-6)、TGFβ、VEGFA-VEGFR2、Myc targets、
  GO *Positive Regulation Of DNA-templated Transcription* (176/1,243, 5.3e-4)。
- 与集合的交叉：`U251_retained68 ∩ union = 12`（期望 5.64，p=0.0089，FDR 0.075）；
  **`NTRK_family ∩ union = 22`，其中含 NTRK2**（期望 13.02，p=0.0099，FDR 0.075），
  `NTRK_family ∩ NEURO2A = 11`（含 NTRK2，p=0.020）。
- `HEY1`、`PCSK5` 不在任何 FOXP2 靶集合中；`NTRK2` 不在 199 基因共识集内（union 级别成立）。

## 未闭环

1. 参考图集合 C（Nervous System Development n=384）的**来源文件仍未逐位坐实**。
   **2026-10-01 用户裁决：fig5b 不再出图**，故无需复现参考图分区数；FOXP2 由
   *IDHwt-GB DEG* ∩ *U251 retained gene* ∩ *neuron development* 三集交集得到已由用户口述确认。
   - **本轮新进展（候选文件已定位）**：`R:/NERVOUS_SYSTEM_DEVELOPMENT.v2026.1.Hs.txt`
     （2,716 B，sha256 `6f063d247fe29490…`）恰为 **384 基因**，与图上 n=384 完全一致。
     但用 A=68 / B=top836 复算得 only_A=62、only_B=818、only_C=366、A∩B=2、A∩C=2、
     B∩C=14、A∩B∩C=**2（FOXP2, HEY1）**、并集 1,266 —— 与图上 61/803/351/3/3/29/**1**/1,251
     **仅 5/7 个分区吻合**，且中心区多出 HEY1。故该文件是"尺寸吻合、成员略有差异"的
     最强候选，仍未构成文件级证明（疑为 MSigDB 版本差异或手工筛过）。
   - 本项目已重建的等价证据：`foxp2_intersection_summary_v1.csv`（A∩B∩C = FOXP2 单基因）、
     `foxp2_intersection_genes_v1.csv`（A∩B = 4：ANK3, FOXP2, HEY1, MCAM）。
2. deck 里集合 B 的原始 xlsx（`R:/TissueBulk/DiffGenes/`）在 `R:` 上已缺失，B 仍为重建结果。

## 版本（实测）

Python 3.11.15；pandas 2.3.3；numpy 2.4.6；scipy 1.17.1；matplotlib 3.11.0。
R 4.5.2（`S:/R-4.5.2/bin/x64/Rscript`）；msigdbr 26.1.0（`db_version = 2026.1.Hs`）。

脚本哈希（sha256 前 16 位）：`01_` `a70d3db6c412ff7f`；`02_` `5661f423981af2a8`；
`03_` `ca149f545f56c39e`；`04_` `3283959e4da58346`；`05_` `e8dd9128a61082c6`。

fig6b 输入哈希（sha256 前 16 位）：`WT251AZ_vs_WT251` `a328e47b82334764`；
`U251_FOXP2_vs_U251_NC` `4fbb62c1e674aeb6`；`CR251_2_vs_WT251` `356d65460b970cb4`；
`R:/NTRKs.txt` `e3ebd723d98bc166`（= `REACTOME_SIGNALING_BY_NTRKS.v2026.1.Hs.tsv`，同哈希）。
