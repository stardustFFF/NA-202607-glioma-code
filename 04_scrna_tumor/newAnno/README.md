# newAnno — 基于更新注释的全流程分析 (V3)

> C13 重新注释为 **Astrocyte**（非恶性）。恶性集合 = **C0 + C6 + C7**（53,265 cells, 16 个 subcluster SC0–SC15）。

## 数据与注释

| 文件 | 说明 |
|------|------|
| `stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad` | 全数据 151,363 cells × 18 clusters，`cell_type_refined` 已更新（C13=Astrocyte） |
| `stage01_qc_integration/outputs/rds/malignant_subset_v3.h5ad` | 恶性子集 53,265 cells（C0+C6+C7），含 monocle3/slingshot/DPT 轨迹 + 衰老分数 |

**C13 注释依据**：表达画像 = 反应性星形胶质特征（Gfap/Serpina3n/Vim 高）+ 少突谱系亚群（Mbp/Plp1 高），Pdgfra/Cspg4 低（非 OPC），CNV 阴性（14.7%），经用户确认注释为 Astrocyte。

## 图输出规范
- **PNG 预览** → `figures/`（newAnno 根；富集图 → `figures/enrichment/`）
- **stage 目录** → `stage0X/outputs/figures/`（PNG + PDF 双格式）

## 配色（unified_palette.py，全项目唯一来源）
- 阶段：WT=#4DBBD5, CIN=#E64B35, Treat=#F39B7F, Relapse=#00A087
- 细胞类型：Malignant=#E41A1C, Macrophage=#377EB8, Microglia=#FF7F00, T_cell=#4DAF4A, Endothelial=#984EA3, Pericyte=#A65628, Astrocyte=#F781BF, B_cell=#525252, Neutrophil=#E69F00, Dendritic=#00CED1
- 衰老 hub：**SC12=红（分泌型衰老 hub）**, **SC8=粉（静止/休眠）**, **SC1=黄（增殖-衰老转换）**
- 富集图：p.adjust 红 `#E25F60`（显著）→ 紫 `#9B7595` → 蓝 `#407CB4`（不显著）；NES 蓝 `#4B8BC0`（负）→ 灰 `#F2F2F2`（0）→ 红 `#C65F64`（正）

## 各阶段产出

### stage02 注释与 marker 图
- `01_umap_by_cluster.png/pdf` + `01_umap_by_cluster_celltype`（cluster×celltype 标注版）
- `01b_marker_dotplot_by_cluster`, `01c_cluster_marker_heatmap`, `01_marker_dotplot_celltype`
- `02_group_cluster_stacked(pct)`, `02_celltype_by_group_cnv`, `umap_cell_type`
- 表：`cluster_annotation.csv`, `annotations.csv`, `cell_type_counts.csv`, `cluster_celltype_cross.csv`
- markers：`all_cluster_markers.csv`（18 clusters × 200 genes）, `top10_markers_per_cluster.csv`

### stage03 富集（ORA）
- `outputs/tables/cluster_{0-17}/`：GOBP/GOCC/GOMF/HALLMARK/KEGG/Reactome 6 库
- `outputs/figures/`：dotplot 等
- GSEA 见下方「GSEA 富集（两套实现）」章节（由 stage06 产出）

### stage04 CellChat
- ctcl（per-cluster 18 组）与 sc（per-SC 16 组）双版本
- `outputs/cellchat/`：结果 rds + interactions CSV + 各阶段分群 rds
- `outputs/figures/cellchat/`：50-55 (celltype), 60-64 (ctcl), 70-75 (sc) 系列

### stage05 inferCNV
- `outputs/infercnv_validation.h5ad` + 热图 + CNV score 分布
- **关键修复**：染色体名需 `chr` 前缀（infercnvpy 要求）
- C0 (0.032) > C6 (0.029) > C7 (0.023) > Ref (0.021)

### stage06 恶性亚聚类 + 轨迹 + 衰老
- **亚聚类**：SC0-SC15（Leiden r=1.0，加 SC 前缀）
- **衰老 hub 鉴定**：SC12 为真正的分泌型衰老 hub（严格衰老 54.2%，p21↑+SASP↑）；SC8 为静止型（Mki67 极低）；SC1 为增殖-衰老转换
- **SC8 时序作用**：Treat 期占 50% 恶性细胞（40/80）→ 治疗抵抗静止池；CIN 期 p21 诱导 → Relapse 期 p21↓ Gadd45b↑ 再活化
- **图**：12/13/14/15/16/17/19/19b/21a-e/22a-k/23a-d/24-29/31/32/33/50-75 全套

### stage07 RNA velocity（BAM → velocyto loom → scVelo；2026-09-05 定稿）

**性质：外部生产管线**。loom 必需 `velocyto run10x`，而 pysam **无 Windows 轮子**（本机亦无 C 编译器），故 loom 生产在 `the analysis server` 服务器上执行、产物回传后本地做 scVelo。`run_all.py` 中登记为 `kind="external"`（`s07_velocity`，无 script），**不作为本机可执行步骤**。

- **输入**：BAM 16 例（315 GB，项目外路径，仅 manifest 指向）→ 按用户决定排除 GLIR-1/GLIR-2 → **14 例**；映射表 `results/tables/sample_mapping_bam_to_h5ad.csv`
- **服务器环境**：conda env `velocyto`（velocyto 0.17.17）+ bypy 1.8.9；315 GB 经**百度网盘中转**（Tailscale 直连因对称 NAT + 入站全封放弃），工作目录 `/home/user/rna_velocity/`
- **参考与 barcode（已入库）**：`ref/gencode.vM25.annotation.gtf.gz`（27.2 MB，GRCm38 + `chr` 前缀）；`barcodes/<sample>_barcodes.tsv`（14 个，141,363 cells）
- **执行痕迹（本目录 `scripts/`）**：`pipeline_worker_v3.py`（list 一次 → 按字节匹配分卷 → 6 并发下载 → 合并 → 删分卷 → `velocyto run10x` → loom QA → 归档；断点续跑，规避 v1/v2 的网盘 API 限流）；`manifest_parts.json`；`split_bam.py` / `batch_split.py`（本机分卷，拆-合 MD5 字节级一致）。`pyproject.toml` + `.pixi/`（win-64 / py3.12）为本地辅助环境
- **产物**：`data/looms/` 14 例（2.45 GB，barcode 匹配 1.00；服务器 `~/rna_velocity/looms/` 2.5 GB 为异地备份）→ `data/processed/velo_malignant_prep.h5ad`（53,265 × 17,291，spliced/unspliced layers）
- **下游脚本（位于项目级 `analysis/scripts/`，不在本 stage 目录）**：`velo_analysis/`（01 挂载 layers → 02a scVelo deterministic → 02b velocity_graph/转移矩阵 → 02c velocity_pseudotime → 03 交叉验证（会话内执行，未单文件化）→ 05 流图/相图 → 06 驱动基因筛查；07/08 为 FOXP2–NTRK2 与星形对照裁决）；`ntrk2_axis/`（09–16，第 9 轮三问：CNV 裁决 / NTRK 串扰 / 跨物种投影）
- **结果与图**：表 `results/tables/rna_velocity/`（口径以该目录 `README.md` 为准）；图 `figures/rna_velocity/` `fig_RV1`–`fig_RV10`（PNG+PDF）
- **引用口径提醒**：方向结论一律用**非自转移条件化出流 %**（`velo_outflux_conditional_pct.csv`），**勿**引用 raw 权重 `velo_cluster_transition_matrix.csv`；`velocity_pseudotime` 根在静息 C0 区、monocle3 根在 SC12，两者根不同，跨方法相关须注明
- **loom ↔ h5ad 映射规则**：loom `CellID = "<bam_dir>:<16nt barcode>x"`（velocyto 把 Cell Ranger `-1` 写作尾缀 `x`）；h5ad `obs_names = "<h5ad_sample>_<16nt barcode>"`

### GSEA 富集（两套实现，均基于 V3 数据）

**什么是 GSEA（Gene Set Enrichment Analysis，基因集富集分析）**：
不设定阈值挑"显著差异基因"，而是把**全部基因按表达差异排序**（如 log2FC 降序），
检测某个基因集（通路/功能注释）的成员在排序列表的**顶部或底部是否整体富集**，
从而判断该通路整体被激活或抑制。输出 **ES（富集分数）→ NES（归一化富集分数）**，
NES>0 表示激活，NES<0 表示抑制。

**什么是 prerank**：GSEA 的一种输入模式，直接接受**已排序的基因列表**
（ranked list，例如按 log2FC 排序），而不需要原始表达矩阵。gseapy 的 `prerank`
即是标准的 prerank 实现（Subramanian 2005 算法）。

**什么是 standard（标准 GSEA）**：指用官方/标准工具链（gseapy.prerank）跑出的结果，
对比本项目的"自定义 GSEA"（`run_gsea_manual.py` 自写 ES/NES 算法）。

| 项目 | GSEA_manual（自定义） | **GSEA_GOBP/HALLMARK/KEGG/Reactome（standard 标准）** |
|------|----------------------|------------------------------------------------------|
| 算法 | 自写经典 GSEA（加权 KS 游走） | **gseapy.prerank（官方标准实现）** |
| 置换数 | 200 | **1000** |
| FDR 校正 | 宽松（SC13 神经通路显著） | **保守（全库多重检验校正）** |
| 输出 | `GSEA_manual/all_GSEA_manual_results.csv`（**已于 2026-10-12 清理删除**） | 4 目录 × 19 组 = **76 个 CSV**（`enrichment/GSEA_{DB}/cluster_{label}_GSEA_{DB}.csv`） |
| 图 | 39/40a/41 + `*_gsea` 单图 | **42/43 + `*_std_gsea` 单图（不覆盖旧图）** |

**两套结果 NES 方向一致，但标准 prerank 的 FDR 更保守**（全库校正）。
标准 GSEA 的神经样特征：SC13 神经通路 NES 仍为正（Chemical synaptic transmission +1.43、
Neuron differentiation +1.32），但 FDR 多 >0.25；SC3 有 Neuron projection morphogenesis
NES+2.60 FDR=0.000 等显著项——这是标准算法的真实结果，图中已标注来源。

### GSEA_Senescence_Custom（定制衰老基因集 GSEA，2026-08-26 补齐）

对 **19 组**（SC0–SC15 + C0/C6/C7，与标准版完全一致的分组与 Wilcoxon DEG 方法）
× **5 个定制衰老基因集** 运行 `gseapy.prerank`（加权 KS，1000 置换，seed=42）：

| 基因集 | n 基因 | 来源 |
|--------|-------|------|
| SenMayo | 81 | 已有（`custom_gmt/SenMayo.gmt`） |
| SASP | 22 | 24 基因定义（与 `01_rebuild_subset_v3.py` Step5 一致），去除小鼠无直系的 Il8/Cxcl8 |
| SenClassic | 8 | Cdkn1a/Cdkn2a/Cdkn2b/Trp53/Rb1/Lmnb1/H2afx/Glb1（同 Step5） |
| SenCombined | 86 | 自旧管线 V2 工件原样迁移（SASP∪SenClassic∪分泌/ECM 相关基因） |
| CellAge_Up | 153 | CellAge 过表达诱导衰老基因（已有） |

- **排名列表用全基因**（~17.4k 有限 logFC，不截断 top-N）：小基因集 SASP/SenClassic
  在 top-3000 截断下会在多数组落入 min_size 以下被过滤；旧管线 V2 同样用全排名。
- 脚本：`stage06_malignant_subcluster/scripts/build_senescence_gmt_v3.py`（GMT 构建）、
  `run_gsea_senescence_custom_v3.py`（GSEA 主脚本）、
  `figure_44a_gsea_senescence_custom_v3.py`（汇总图）。
- 结果：`enrichment/GSEA_Senescence_Custom/cluster_{label}_GSEA_SenescenceCustom.csv`
  （19 个 CSV，95 行）、汇总图 `figures/44a_gsea_senescence_custom_nes_v3.png/.pdf`。

**核心结论（V3 全排名版）**：
1. **C7 = 分泌型衰老克隆**：SASP NES=+2.84、SenMayo +2.59、SenCombined +2.43（三者 FDR<0.001）——C7 整簇水平上是项目中最强的衰老信号来源；
2. **SC12 确认为亚簇级衰老 hub**：4 个基因集显著（CellAge_Up +1.59、SASP +1.57、SenCombined +1.46、SenMayo +1.45，FDR≤0.013）；
3. **SC8 全部基因集 NES<0**（SASP −1.43 等）：其衰老特征是**绝对表达层面**的（SenMayo/SASP 模块评分高于多数亚簇但低于 SC12），在恶性细胞间相对排序中不富集——与其"静止/静默"表型一致，与 SC12 的"活跃分泌"形成机制对比；
4. C0 显著负富集（SASP −1.80 等）+ SenClassic 正富集（+1.68）；SC1 SenClassic +1.64（增殖-衰老转换）。

> 与旧管线 V2 数值不可直接比较：V2 恶性区含 C13（54,403 cells），V3 将 C13=Astrocyte
> 移除后 rest 背景改变；方向性结论（C7/SC8 富集）保持可追溯。


- **多数据库 ORA**：`figures/enrichment/{SC}_{DB}_enrichment.png`（4 SC × 6 库 = 24 张）+ `summary_outflow_multidb_v3`
- **GSEA 单图**：`{SC}_{DB}_std_gsea.png`（标准 prerank）16 张。原 `{SC}_{DB}_gsea.png`（GSEA_manual 手工引擎）16 张已于 2026-10 清理，改用 `figures/enrichment_v2/` 同名修正版
- **汇总**：42/43（标准 prerank）；37/38（ORA）。原 39/41（GSEA_manual）已删除，改用 v2 的 `41_outflow_gsea_all_dbs_v3`
- **神经样特征专题**：40a（v2 `40a_neural_gsea_heatmap_v4` 替代）/40b（SC13 ORA）/40c（v2 `40c_neural_strength_v4` 替代）——复发 terminal SC13 激活 19 个神经 GOBP 通路（Nervous system dev NES+5.44 等），WT 样 SC3 抑制

> ⚠️ **2026-10 清理**：v1 手工 GSEA 引擎（`run_gsea_manual.py`）及其 11.8 MB 结果 CSV 已删除；
> `figures/enrichment/` 中 20 张手工引擎图件已删除（v2 有同名修正版），44 张待重做图件隔离于
> `figures/_deprecated_v1_manual/`。详见 `results/reports/v1_cleanup_and_rework_plan_v1.md`。
>
> ✅ **已完成第一批重做**：`gsea_curve_senescence_*` 10 张衰老曲线（SC8/SC12 × 4 条通路 + combo）
> 已按 v2 口径重绘并放回 `figures/enrichment/`（Wilcoxon logFC 排名 + 1000 次置换 + 鼠源 GMT；
> 脚本 `analysis/scripts/gsea_senescence_curves_v2_{compute,render}.py`，数值表
> `results/tables/gsea_curve_senescence_terms_v2.csv`）。`figures/enrichment/` 现有 94 张。
> **修正结论**：SC8 的 Cellular senescence 为负且不显著（ES −0.350 / NES −0.74 / FDR q=1.00），
> v1 报告的 +0.409/+1.98 是排名指标（组均值差 vs Wilcoxon logFC）与 NES 归一化双重缺陷所致。
>
> 🔎 **v1 关联文件排查（已完成清理）**：见 `results/reports/v1_enrichment_related_files_v4.md`
> （表 `results/tables/v1_enrichment_related_files_v4.csv`；v3 为上一版快照）。§6 的`状态`列由脚本
> 自动判定，随清理进度自我更新。
> **2026-10-12 干净清理已执行**：硬删 30 个 v1 受污染脚本 + 2 份偏倚 CSV 产物（见
> `results/tables/cleanup_v1_tainted_manifest_*.csv`）。现存 `figures/enrichment` 与 `enrichment_v2`
> 中**没有**承载 v1 偏倚 GSEA 数值的存活图件。
> **剩余待处理**（均为「拥有存活图件、不可删」）：3 个 `BROKEN_V1_READER` + 1 个 `GUARDED_V1_READER`
> 需把数据源改指标准结果（影响 16 张存活 ORA 图件的可持续重跑）；44 张隔离图件待重做。
>
> ⚠️ **删除必须逐文件**：`outputs/enrichment/custom_gmt/` 是混放目录，含 31 个仍被保留脚本
> （47 系列、45e、46a/b、`run_gsea_senescence_custom_v3.py`）消费的 `.gmt`，与偏倚产物
> `GSEA_custom_senescence.csv`（已于清理中删除）。该目录**不可整目录删除**，全部 `.gmt` 保留。

### GSEA 全量重跑（enrichment_v2，2026-08 修正版）⭐ 当前有效结果

**重跑动机（审计结论）**：旧 v1 体系存在三处方法学缺陷，需要在新保存位置全量重跑：

| 缺陷 | v1（旧） | v2（修正） |
|------|---------|-----------|
| GMT 物种 | Enrichr 人类库 + 大写强制 | **鼠源 GMT**（`enrichment_v2/_mouse_gmt/`：mouse_GO_Biological_Process_2023 / mouse_MSigDB_Hallmark_2020 / mouse_KEGG_2019_Mouse / mouse_Reactome_2022） |
| 排名截断 | 部分流程 top-3000 | **全基因组排名**（wilcoxon `n_genes=None`，~17.4k 基因） |
| 二次变换 | 部分脚本对已 log1p 的 X 再 `normalize_total+log1p` | **直接用存储的 log1p 表达**，无二次归一化（实证：`malignant_subset_v3.h5ad` X 已 log1p，max≈8.3） |
| 置换数 | 200（部分） | **1000 置换，seed=42，threads=8** |

**输出位置（新，不覆盖 v1）**：
- 标准引擎（gseapy.prerank，**有效**）：`outputs/enrichment_v2/GSEA_{GOBP,HALLMARK,KEGG,Reactome}/cluster_{label}_GSEA_{DB}.csv`（19 组 × 4 库 = 76 个 CSV）+ `Summary/GSEA_standard_run_summary_v2.csv`
- 自定义引擎（`run_gsea_manual_v2.py`，**统计失效，仅供审计**）：~~`outputs/enrichment_v2/GSEA_manual/all_GSEA_manual_results.csv`~~ —— **已于 2026-10-12 干净清理中硬删**（引擎脚本 `run_gsea_manual_v2.py` 同批删除，见 `results/tables/cleanup_v1_tainted_manifest_*.csv`）
- stage03（scVI 主聚类 0–17，18 簇 × 3 库，gseapy.prerank）：`stage03_enrichment/outputs/gsea_v2/GSEA_cluster{cluster}_{lib}.csv`

**⚠️ GSEA_manual v2 为何不可用（已定位，勿再引用）**：
`run_gsea_manual_v2.py` 的置换 null 构建有偏——它对**权重向量**洗牌（`pv_safe[rng.permutation(N)]`）而**保持基因集成员固定**；
gseapy prerank 则置换**基因集成员**（`rs.shuffle(tag_indicator[i])`）而保持排名权重固定。前者在 |log2FC| 高度右偏的排名上
产生系统性**负偏 null** → NOM_p 被低估（14.1% 行 = 0）→ BH cummin 后 **FDR_q 100% 坍缩为 0**（86,754 行全部"显著"），完全无判别力。
对照验证（86,754 行与 v4 全匹配）：ES 完全一致（max diff 4e-13，证明排名与 ES 引擎正确）；NES 中位比值 1.42（null 均值被低估）；
manual FDR=0 与 v4 FDR<0.05 判定 0% 一致。**因此所有 v2 图件均改用标准引擎（v4）结果**；manual CSV 已于 2026-10-12 干净清理中连同引擎脚本一并硬删。

**v4 标准引擎 SC13 Reactome 显著性（与旧 48 图的差异已解释）**：
旧 48 图（v1）显示 SC13 Reactome 0 个 FDR<0.05（2 个趋势：Potassium Channels 0.170、Immunoregulatory 0.241）；
v4 重跑显示 **2 个 FDR<0.05**（Potassium Channels 0.031、Immunoregulatory 0.032，均为抑制，NES≈−1.77/−1.74）。
原因有二：(1) 旧 48 脚本对已 log1p 的 X 二次 `normalize_total+log1p`，改变排名 → 该通路 NES −1.69 vs v4 −1.77；(2) gseapy 的 FDR q-val 是 Subramanian(2005) 合并 null 的 **NES 比值 FDR**（尾部敏感，非 BH），旧 0.170/0.241 → v4 0.031/0.032。两版同为 gseapy prerank、同为全基因排名（`n_genes=None`，无 top-3000 截断），差异纯由 ① 的排名改变经 ② 的尾部敏感 FDR 放大。
**v2 的 48a/48b/49 图件均基于 v4 标准输入，自洽；47d（Cellular Senescence，NES≈+0.93，FDR≈0.60）仍如实标注 n.s.。**

**v2 图件（`figures/enrichment_v2/` + stage06 副本，64 个文件）**：
- 42/43 汇总 + 16 `{SC}_{DB}_std_gsea`（标准 prerank，v4 输入）
- 41 汇总 + 16 `{SC}_{DB}_gsea`（**已从 v4 76 CSV 合并生成，非 manual CSV**）+ 24 `{SC}_{DB}_enrichment`（ORA，未变）
- 47d/48a/48b/49（SC13 Reactome 专题，v4 输入）；48a y 轴标签宽度 70→95 已修复（长通路名 "Immunoregulatory Interactions…" 不再裁剪，2026-08-28 重新生成）
- 脚本：`stage06_malignant_subcluster/scripts/`（`run_gsea_standard_v4.py`、`run_gsea_manual_v2.py`、`figure_outflow_gsea_v2.py`、`figure_48_sc13_reactome_full_gsea_v2.py`、`figure_49_sc13_reactome_std_gsea_v2.py`、`figure_47d_sc13_reactome_gsea_v2.py`）
- 数据：`stage06_malignant_subcluster/outputs/enrichment_v2/`
- **v4 显著性概览**（FDR<0.05 通路数，顺序 GOBP/HALLMARK/KEGG/Reactome）：C0 179/24/51/311、C6 44/13/15/156、C7 140/11/30/183（恶性簇最高，C7=分泌型衰老克隆）；SC12 358/14/77/56（衰老 hub，一致性最高）；**SC10 四库全 0（无任何显著通路）**；SC13 0/0/3/2（仅 KEGG 3 条 + Reactome 2 条，Reactome 2 条均为抑制：Potassium Channels / Immunoregulatory）。完整 19×4 矩阵可由 76 个 CSV 复算。

> 备注：旧 v1 结果（`outputs/enrichment/`、`figures/enrichment/`，含 37/38/39 与旧 16 张 `{SC}_{DB}_gsea` manual 图）全部保留未动，可追溯对比；v1 manual 引擎的置换 null 是否与 v2 manual 同类有偏**未逐一核验**，v1 manual 图件一律视作历史存档，不作为当前结论依据。

### 神经样特征全 SC 审计（v4 规范，2026-08-28）⭐ 回答"神经特征是否在复发阶段富集"

**动机**：旧 v1 叙述称"复发终末 SC13 激活神经程序（Nervous System Development NES=+5.44, FDR=0.000；40a 热图）"。该结果来自失效的 manual 引擎 + 人类 GMT + 二次 `normalize_total+log1p`。本审计用 **v4 规范结果**（鼠源 GMT + 全基因组 wilcoxon 排名 + 1000 置换, seed 42）对**全部 16 个恶性亚簇**重新表征。

**方法**：① 神经类 GOBP 术语 258 条（正则 + 排除法，修正 40a 时代误报：剔除 dendritic cell/immunological synapse/recognition 等免疫术语）；② 精选 19 术语神经程序（继承 40a 定义，剔除不存在的 4 条）；③ 每 SC 神经 NES 分布 vs 非神经（Wilcoxon 单尾）；④ 复发样本比例 / Monocle3 pseudotime 关联（Spearman）；⑤ 表达层：Neftel 2019 四程序（NPC/OPC/AC/MES）按阶段与按 SC。

**关键结果（v4 规范）**：
- **SC13 神经程序为抑制而非激活**：精选 19 术语 mean NES = −0.875（19 条中仅 2 条为正）；Nervous System Development NES=−1.13 (FDR=1.0)、Generation Of Neurons −1.56、Chemical Synaptic Transmission −1.53、Axon Guidance −1.03——v1 声称的 +3.7~+5.4 (FDR=0.000) 为 manual 引擎伪影（同一术语 v2 manual 亦翻转为 −3.46 或仅 +1.20）。
- **SC0 的"正富集"不构成复发证据**：SC0（59.0% 复发, 最大亚簇 6,681 细胞）258 条神经术语 mean NES=+0.481（Wilcoxon p<0.0001）、精选 19 术语 mean NES=+0.665 确为 16 个 SC 中最高——**但 SC0 不属于 SC8 outflow 谱系**（PAGA 权重 SC8→SC0 仅 0.068，最低档；所有 outflow 图件均未纳入 SC0），是独立发展的大簇，不能作为"复发 outflow 神经富集"的证据。
- **SC8 outflow 谱系内无明确神经 GSEA 激活**（v4，40a/40c 图）：SC8 root（quiescent, 16.4%R, pt 0.34）精选 19 术语 mean NES=−1.10（0/19 正，全面抑制）→ L1（SC15 −0.83、SC3 −0.75、SC14 −0.91）→ L2/terminal（SC10 −0.99、SC11 −1.04、SC7 −1.11、SC13 −0.88）全部为负。唯一例外：**SC15 有 5 条神经 GOBP 术语 FDR<0.05 且全部 up**（cur19 仍负）；**SC10 是唯一的分布级正偏移**（神经 vs 非神经 NES Wilcoxon p=0.0056，但 0 条 FDR<0.05）。
- **SC 级关联仅在"全 16 SC"视角显著，且由 SC0 驱动**：all16 mean NES(258) vs 复发比例 ρ=+0.515 (p=0.041)；**排除 SC0 后 outflow 谱系内全部消失**——outflow+root(n=8) ρ=+0.405 (p=0.320)、outflow-only(n=7) ρ=+0.357 (p=0.432, cur19 变负 ρ=−0.179)；vs 中位 pseudotime 均不显著（all16 ρ=+0.304 p=0.271；outflow ρ=+0.179/−0.086）。
- **ORA 与 GSEA 两个维度分裂**（40b 图）：复发 outflow terminal 的 ORA 神经通路显著富集（SC13 KEGG 4 条 + Reactome 4 条 best 8.3e-9；SC7 Reactome 4 条 best 2.6e-10；SC11 Reactome 2 条 best 3.1e-12；SC14 2+3 条），但这是**差异 marker 的超几何富集**（少数高表达基因驱动），与 GSEA 负 NES 并存，不代表神经程序激活。
- **复发阶段的表达特征不是神经前体样，而是间质样**：Neftel MES 均值 WT 0.210 → Relapse 0.382（p≈0），NPC 0.015 → −0.028（p=3.2e-134）、OPC 0.098 → −0.004（p≈0）；细胞级 Spearman(程序, pseudotime)：MES +0.112、AC +0.054、OPC −0.119、NPC −0.036。

**结论（诚实口径）**：在 v4 规范数据下，"神经相关特征在复发阶段富集"**不成立**，尤其在 **SC8 outflow 谱系内（SC8→SC3→SC11→SC13 主链及 SC14/SC15/SC10/SC7 分支）没有任何一个 SC 显示明确的神经程序 GSEA 激活**；全 16 SC 视角的弱正相关（ρ=+0.515）由非 outflow 的独立大簇 SC0 单独驱动，不具谱系因果意义。复发阶段由**间质样（MES-like）程序上升 + NPC/OPC 神经前体样程序下降**刻画。ORA 层面的"神经基因富集"（SC13/SC7/SC11）仅反映 DEG marker 组成，与"程序激活"是两回事。旧 40a/40c 及"SC13 神经样复发终末"叙述为 v1 伪影；40b（ORA）本身有效但须按上述口径解读。

**输出**：
- 表格：`results/tables/neural_fullsc_v3_summary.csv`（16 SC：细胞数/阶段比例/中位 pt/258 术语 NES 统计/Wilcoxon p/精选 19 均值/Neftel 四分数）、`neural_fullsc_v3_nes_matrix.csv`（258 术语 × 16 SC NES）、`neural_fullsc_v3_neftel_stage.csv`
- 图件（`figures/50{a,b,c,d}_*.png` + stage06 副本 png/pdf，碰撞扫描全 clean）：
  - 50a 全 16 SC × 神经 GOBP NES 热图（列按复发比例升序=右侧最复发，* = FDR<0.05，顶部复发比例条）
  - 50b 神经分数 vs pseudotime / 复发比例散点（Spearman 标注）
  - 50c Neftel 四程序按阶段条形 + 每 SC NPC vs MES 散点（颜色=复发比例）
  - 50d 精选 19 术语程序 mean NES 全 SC lollipop（SC0/SC12 正，SC13 负高亮）
- 脚本：`stage06_malignant_subcluster/scripts/analyze_neural_fullsc_v3.py`

### 恶性亚群 DGE + GO/KEGG/Reactome GSEA 重核查（2026-08-28）⭐ 端到端复现性验证 + 神经发育特征验证

**动机**：应要求对恶性细胞亚群分析做端到端重核查：① 补齐此前从未落盘的**全基因差异表达（DGE）表**（v4 管线此前只把 wilcoxon 排名用于 GSEA，未存 DEG 表，`outputs/markers/` 为空）；② 对 GO/KEGG/Reactome GSEA 做独立复现性抽查；③ 以"神经发育"为口径独立验证神经特征（与 50 系列 258 术语、40 系列精选 19 术语口径互补）。

**方法**：
- **DGE**：scanpy `rank_genes_groups`（Wilcoxon，group vs rest，`n_genes=None` 全 17,434 基因，`pts=True`），16 个恶性亚簇（53,265 细胞）→ `results/tables/dge_malig_subcluster_wilcoxon_allgenes_v1.csv`（278,944 行全基因长表：lfc/pvals/pvals_adj/scores/pct_nz）+ `dge_malig_subcluster_summary_v1.csv`（per-SC DEG 统计与 top markers）。
- **GSEA 复现性抽查**（表 `gsea_repro_check_v1.csv`）：与 v4 完全相同参数（鼠源 GMT + 全基因 wilcoxon 排名 + 加权 KS + 1000 置换 seed 42, min 5/max 500, threads 8）重跑 (SC8,GOBP)/(SC13,KEGG)/(SC7,Reactome)：**Spearman=Pearson=1.000、max|ΔNES|=0.0、FDR<0.05 显著集完全一致**（SC8-GOBP 6 条 / SC13-KEGG 3 条 / SC7-Reactome 324 条）→ 存档 76 个 v4 CSV **可复现、无引擎偏差**（gseapy 1.3.1 / scanpy 1.11.5 / python 3.11.15）。
- **神经发育验证**：策展"神经发育"术语 **GOBP 191 / KEGG 15 / Reactome 31** 条（清单 `neural_dev_gsea_v1_curated_terms.csv`；Reactome 剔除 Nephrin 家族、ZAP-70 免疫突触、减数分裂 Presynaptic 配对 3 个伪阳性；GO 排除 dendritic cell/免疫突触/炎症等免疫伪阳性）；每 SC×DB 统计 mean NES、FDR<0.05 up/down 计数、神经 vs 非神经 Wilcoxon p。

**关键结果（v4 规范，表 `neural_dev_gsea_v1_summary.csv`，图 `figures/51{a,b}_neural_dev_gsea_v1.png`）**：
- **神经发育术语三库 mean NES 几乎全为负**：GOBP 仅非-outflow 的 SC0（+0.59）与 SC12（+0.30）为正；SC8 outflow 谱系 SC8 −0.73 / SC15 −0.22 / SC3 −0.50 / SC14 −0.08 / SC10 −0.25 / SC11 −0.75 / SC7 −0.71 / SC13 +0.04；KEGG 全部 16 SC 为负（SC13 −1.11、SC7 −1.18）；Reactome 仅 SC0/SC12 为正（SC13 −0.51、SC7 −0.88）。
- **FDR<0.05 的神经发育术语极少且分散，outflow 内无一致性激活**：outflow 内仅 SC15（GOBP 4 up：Blood-Brain Barrier +2.87 / 负调控 LTP / 负调控神经前体增殖 / Synapse Pruning；Reactome 1 up：Other Semaphorin Interactions +2.21）、SC3（GOBP 1 up：Dendrite Self-Avoidance +2.28）、**SC13（KEGG 1 down：Neuroactive ligand-receptor interaction NES=−1.72, FDR=0.017，唯一显著者且为抑制）**；SC8/SC14/SC11/SC7 三库全 0。outflow 外：SC0 GOBP Modulation Of Chemical Synaptic Transmission +2.36、SC12 GOBP 4 up + KEGG Cholinergic Synapse +1.53、SC5 GOBP 2 up、SC1 GOBP 1 up。
- **分布级正偏移（Wilcoxon p<0.05）仅 SC0（GOBP p=3.9e-22，非 outflow）与 SC10（GOBP p=2.0e-5，outflow 内唯一但 mean NES 仍为负且 0 条 FDR<0.05）**；其余 SC 三库均 ≥0.45。
- **DGE 方向模式佐证"复发=上调程序而非神经"**：复发终末 SC13/SC14 以显著上调为主（6,784/5,946 up vs 971/1,023 down），静息/WT 样 SC3/SC15 以下调为主（12,041/9,212 down vs 28/175 up）；marker 抽查与已知生物学一致（SC1/SC6=cycling、SC8=Rgcc/Serpina3n/Enpp2 静息、SC12=Apoe/Ctss/C1qa 衰老 hub）；SC13 top marker 含少量神经相关基因（Cdh18/Hbegf）但不足以驱动通路级激活（GSEA 负 NES）。
- **结论**：GO、KEGG、Reactome 三个独立口径一致——**恶性亚群中不存在随复发进程激活的"神经发育程序"**；与 50 系列（258 术语全 SC 审计）、40 系列（SC8 outflow 精选 19）及表达层（Neftel MES↑/NPC↓/OPC↓）结论完全一致。

**输出**：
- 表格（`results/tables/`）：`dge_malig_subcluster_wilcoxon_allgenes_v1.csv`、`dge_malig_subcluster_summary_v1.csv`、`gsea_repro_check_v1.csv`、`neural_dev_gsea_v1_summary.csv`、`neural_dev_gsea_v1_terms.csv`、`neural_dev_gsea_v1_curated_terms.csv`、`neural_dev_gsea_v1_verdict.json`
- 图件（`figures/51{a,b}_neural_dev_gsea_v1.png` + stage06 副本 png/pdf，碰撞扫描 clean）：
  - 51a 三库神经发育术语 NES 热图 × 16 SC（各库展示 top |NES| 行：GOBP 30 / KEGG 15 / Reactome 20；策展全集 191/15/31 条见 `neural_dev_gsea_v1_curated_terms.csv`；* = FDR<0.05，列按复发比例升序）
  - 51b 每库 per-SC mean NES lollipop + FDR<0.05 up/down 计数标注
- 脚本：`stage06_malignant_subcluster/scripts/verify_dge_gsea_neural_dev_v1.py`（DGE+复现+统计）、`figure_neural_dev_gsea_v1.py`（图）

### 独立分析：恶性亚群 DGE + fgsea GSEA + 神经发育特征验证（2026-08-28）⭐ 不复现 v4，独立实现管线

**动机**：应要求"不复现之前结果，独立进行分析"。本节的每一个统计量都由独立实现重新计算，不从 v4 管线（gseapy 1.3.1 / wilcoxon 排名）继承任何中间结果；与上方 turn-3 章节（v4 规范端到端复现性验证）口径互补、方法独立，结论互相印证。

**方法**：
- **DGE（`dge_independent_v1.py`）**：自实现向量化 Mann-Whitney U（MWU，`rankdata` average 处理并列）、signed-z 排序统计量、BH FDR、AUC/d_mean 效应量；16 恶性亚簇 × rest（53,265 细胞、17,434 基因全基因组无过滤）→ `results/tables/dge_independent_v1_allgenes.csv`（278,944 行）+ `dge_independent_v1_summary.csv` + `dge_independent_v1_versions.csv`（python 3.12.7 / scanpy 1.12.3）。
- **GSEA（`gsea_independent_v2_fgsea.R`）**：R fgsea 1.36.2，`fgsea()` 传入 nperm 时实际执行 **fgseaSimple 普通置换引擎**（非 fgseaMultilevel 自适应切分）；minSize=5、maxSize=500、nperm=10000、set.seed(2026)、SerialParam；排序统计量 = **van der Waerden 正态得分** `qnorm(rank(z, ties="average")/(n+1))`（单调保序、压缩极端尾部，|ns|≤~4.2）；Enrichr mouse GMT（GOBP 4,461 / KEGG 300 / Reactome 1,619，与 v4 归档同源输入文件，但结果完全独立计算）。
- **v1→v2 引擎修正（失败记录，诚实留存）**：v1 直接用 raw z 排序 → fgsea 内部预处理为 `|z|^gseaParam` 的 V 形权重（两端极大、中间小）→ 置换零分布在多个 (cluster,size) 组合完全单侧化（fgsea 发 "unbalanced gene-level statistic values" 警告并置 NA），v1 的 95 行 NA 与 999 行 p=1/(nperm+1) 下限均源于该退化零分布，统计上不可用（`results/tables/gsea_independent_v1/` 保留作失败记录）；v2 正态得分修复后所有组合置换零分布恢复对称，**101,584 行 pval/padj/NES 零 NA**。
- **curated 术语**：250 条（development 136 / signaling 111 / neurodegeneration 3），`neural_dev_independent_v1_curated_terms.csv`（db/pathway/group/matched_pattern 规则与 turn-3 版本同源但独立维护）。

**关键结果（v2 数据，表 `neural_dev_independent_v1_summary.csv`，图 `figures/52{a,b,c}_neural_dev_independent_v1.png`，判定 `neural_dev_independent_v1_verdict.json`）**：
- **DGE 方向模式独立复现**：复发终末 SC13/SC14 up-dominated、WT 样 SC3/SC15 down-dominated（SC13 7,375 up / SC3 12,135 down 等，与 turn-3 scanpy wilcoxon 版同向但数值独立）；SC1/SC6=cycling、SC8=静息、SC12=衰老 hub 的 marker 方向均自洽。
- **development 组 GSEA 计数**：FDR<0.05 全 16 SC 共 **up=111 / down=117**（79 个唯一术语：GOBP 57 / KEGG 2 / Reactome 20）；**SC8 outflow 8 SC 共 up=46 / down=81（明显 down 偏斜）**。
- **方向沿 lineage 系统性转变（verdict 核心证据）**：
  - **SC8 根（16% 复发）：10 up / 1 down** —— 轴突导向（Axon Guidance R-HSA-422475 +1.87）、突触可塑性（+2.03/+1.86）、PNS 发育（+1.96）、NCAM 轴突生长（+1.84）、轴突运输（+1.85）、NTRK 神经营养信号（+1.55~+1.70）全面上调；唯一 down：Commissural Neuron Axon Guidance −1.82。
  - **SC3（WT 样，50%）：6 up / 17 down**；**SC7（77%）：3 up / 35 down** —— 轴突导向（KEGG −2.10、GOBP −1.81）、髓鞘化（EGR2/SOX10 −2.10、Myelination −1.85）、树突发育（−2.11）、神经元分化（−1.92）、L1CAM（−2.14）、Nephrin（−2.13）大范围下调；SC7 仅 3 个 up 全为 Reactome（Axon Guidance R-HSA +1.75 等，与 GOBP/KEGG 方向相反）。
  - **SC13（86%）：11 up / 2 down（混合模式）** —— 神经营养信号上调（NTRK1 +2.20、NTRKs +2.14、L1CAM +2.03、Neurotrophin KEGG +2.03、Netrin-1 +1.57），但核心 Reactome 轴突通路下调（NS Dev R-HSA −2.16、Axon Guidance R-HSA −2.25）。
- **Spearman（v2 数据）**：relapse 占比 vs dev 组平均 NES —— all16 ρ=−0.229 (p=0.39, n=16)、outflow8 ρ=−0.286 (p=0.49, n=8)，均不显著。
- **结论（诚实口径）**：「神经发育特征在复发阶段富集」**不成立**（独立管线复核）。更细的发现：神经发育程序沿 SC8 outflow 发生**方向转变**——根部 SC8 促神经发生/轴突生长程序上调，向复发方向推移时核心发育程序（轴突导向、髓鞘化、神经元分化）系统性下调/耗竭，终末 SC13 仅部分神经营养信号（NTRK/L1CAM/Netrin）保留上调；复发亚群为「部分保留 + 核心耗竭」混合状态，而非整体富集。与 50 系列（v4 全 SC 审计）、51 系列（turn-3 复现性验证）三个独立口径一致。

**输出**：
- 表格（`results/tables/`）：`dge_independent_v1_{allgenes,summary,versions}.csv`、`gsea_independent_v2/gsea_independent_v2_all_results.csv`（+ per-DB per-SC CSV + `versions_independent_v2.csv`）、`gsea_independent_v1/`（失败记录）、`neural_dev_independent_v1_{summary,terms,curated_terms}.csv`、`neural_dev_independent_v1_verdict.json`
- 图件（`figures/52{a,b,c}_neural_dev_independent_v1.png` + stage06 副本 png/pdf，碰撞扫描 clean）：
  - 52a 独立 DGE up/down 基因数条图 × 16 SC（蓝色 up / 红色 down，FDR<0.05）
  - 52b development 组神经发育通路 NES 热图 × 16 SC（79 显著术语行，自适应行高；* = FDR<0.05；列按复发比例升序，右端最复发；SC8 outflow 谱系加粗）
  - 52c development 组 per-SC FDR<0.05 up/down 计数条图（数据驱动 suptitle：top up SC0=25/SC15=12/SC13=11，top down SC7=35/SC3=17/SC6=16，outflow root SC8=10/1）
- **展示图（`figures/56_neural_dev_lineage_shift_independent_v1.png` + stage06 副本 png/pdf，双面板，碰撞扫描 clean ×3）**：「神经发育程序沿 SC8 outflow 方向转变」——面板 a = development 组 FDR<0.05 up/down 计数条图沿谱系顺序（root|L1|L2 层级灰带，SC8 根 10↑/1↓ → SC7 3↑/35↓ 方向翻转）；面板 b = 16 个精选神经发育代表术语（root programs / core development depleted / neurotrophin retained 三组）NES 热图（**配色与 52b 完全一致：matplotlib 内置 RdBu_r，正 NES 红 / 负 NES 蓝**，* = FDR<0.05），直观呈现「根部促神经发生程序上调 → 复发方向核心发育程序耗竭 → 终末 SC13 仅神经营养信号保留」的转变。
- **单面板热图重做版（`figures/57_neural_dev_heatmap_single_v1.png` + stage06 副本 png/pdf，碰撞扫描 clean）**：52b 的单面板版（仅热图，无 52a/52c）——SC 列标签字体颜色表示复发阶段（绿<20% / 紫20-60% / 红≥60%，底部图例），显著单元格白色粗边框 + 白色粗体星号（FDR<0.05，比 52b 的单元格内细 `*` 更醒目），**不标注 NES 具体数值**（颜色 + colorbar 已表达幅度），79 显著术语行 / 16 SC、RdBu_r、relapse 升序、outflow 加粗。
- **56 的单热图版 v3（`figures/59_neural_dev_lineage_heatmap_single_v1.png` + stage06 副本 png/pdf，碰撞扫描 clean ×2）**：仅取 56 面板 b 的 16 个精选神经发育代表术语 NES 热图，单面板——列仅 SC8 outflow 8 SC（PAGA 顺序 SC8→SC15→SC3→SC14→SC10→SC11→SC7→SC13），**SC 列标签字体颜色 = 45e_sc8_inflow_outflow_tree_v3 的 ring 颜色**（该 SC 在 4 stage 恶性细胞中占比最高的 stage：SC8/SC15/SC10 的 Treat 粉 #F39B7F，SC3/SC14/SC11/SC7/SC13 的 Relapse 绿 #00A087；unified_palette GROUP_COLORS，底部 ring 图例）；**v3 改动（用户要求；v2 的 NaN 间隔列与星号已移除）**：① 显著性**仅用白色粗边框**表示（FDR<0.05 单元格，**无星号**，NES 数值保留）；② root / L1 / L2 列组**连续排列、不加间隔列**（v2 曾插入 NaN 间隔列，用户要求移除）；③ 横向灰色线（2 条术语组边界，16 行分 3 组）图内解释：底部图例条目 "grey line = term-group boundary" + 标题；④ 画布**精确 100 mm × 100 mm**（PNG = canvas buffer @300dpi 导出 1181×1181 px = 99.99 mm；PDF = **matplotlib 矢量直出**，`pdf.fonttype=42` TrueType + ToUnicode → **文本可选中/编辑**，MediaBox 实测 283.5 pt = 100.00 mm；因 figure-style kernel 设 `savefig.bbox='tight'` 会裁剪页面，用 `rc_context({"savefig.bbox": None})` 恢复精确 figure bbox）；⑤ 字体 Arial。
- **59 加 SC12 双面板版（`figures/59_neural_dev_lineage_heatmap_sc12_v1.png` + stage06 副本 png/pdf 矢量，碰撞扫描 clean ×2；表 `results/tables/neural_dev_lineage_sc12_nes_matrix_v1.csv` = 两面板 9 列 NES/padj 长表 144 行，已独立复核 0 处与源不一致）**：「这张图再增加一个包含 SC12 的热图，横轴顺序 SC12 在 SC8 之前」（用户要求）——面板 a = 原 59 的 SC8 outflow 8 列（术语顺序/三组分组/配色/vmax 全部不变），面板 b = 同一 16 术语、列 = **SC12 + outflow 8 = 9 列，SC12 位于第 0 列（SC8 之前）**。**SC12 排在 SC8 之前的依据（非推测）**：PAGA SC12→SC8 连通度 0.590（SC8 唯一 inflow 来源，`figure_sc8_inflow_outflow_tree_v3.py` L9-11 `INFLOW=[('SC12','SC8',0.590)]`）；SC12 中位拟时序 0.336 早于 SC8（≈0.34），是轨迹根；且 SC12 另直连 Relapse 簇（↔SC13 0.868 / ↔SC3 0.749 / ↔SC1 0.722），故它是**独立的上游根而非 outflow 成员**——这正是原 8 列热图刻意排除 SC12 的原因。面板 b 的层级注记因此为 **inflow | root | L1 | L2/terminal**。**SC12 列标签色 = ring CIN 红 #E64B35**（ring 规则 = 该 SC 在 4 stage 恶性细胞中占比最高的 stage；用 `cluster_stage_v4_independent_v1.csv` 复算，**8 个已发布 ring 值全部复现**，含 SC15 的 Treat 2.500% vs CIN 2.494% 极窄情形；SC12 复算 = CIN 5.68%）；SC12 复发比例 33%。**如实结果**：SC12 的精选神经发育程序**弱且混合**（3/16 FDR<0.05，mean NES +0.02，范围 −1.83~+1.88），与上游根 SC8 的强促神经发生表型（8/16 显著，mean +1.18）**截然不同**——SC12 虽在拓扑上先于 SC8，却并不携带该神经发育程序（不把「上游→下游继承」写成结论）。**与 59 single v1 的差异仅 3 处**：① 新增面板 b，画布 100×100 → **180×100 mm**（17 个数据列）；② 两面板层级注记改用**组内列号均值**居中（原 0.0/2.5/6.0 一律偏右 0.5 列），两面板共用一条色标（**含 SC12 后 vmax 仍 = 2.252，不变**）；③ **单元格文字颜色改为按 WCAG 对比度逐格取黑/白**（原规则 |NES|>0.45·vmax→白，在 |NES|≈1.0–1.5 区间会选到低对比色：+1.2 白字仅 3.05:1、−1.5 白字 4.09:1，均低于 4.5:1 硬性下限；新版断言每格 ≥4.5:1）。另修正一处导致「样式从未生效」的缺陷：style 载入源由 `kernel.py`（**该文件不存在**，原 try/except 静默吞掉）改为真实 `runtime.py`，且载入失败即报错、不再静默降级。
- **FOXP2 靶基因集 GSEA（`results/tables/gsea_independent_v2/foxp2_targets/foxp2_targets_all_results.csv`，8 集 × 16 SC = 128 行，pval/padj/NES 零 NA；展示图 `figures/58_foxp2_targets_outflow_v1.png` + stage06 副本 png/pdf）**：「继续通过靶基因找 FOXP2」——不查 FOXP2 自身表达，改用 FOXP2 作为转录因子的靶基因集做 fgsea（引擎同 v2：van der Waerden 得分、nperm 10000、seed 2026、minSize 5；唯一差异 **maxSize=2000**，因 ChIP 靶集天然 >500 基因）。8 集：ChEA2016 FOXP2-NEURO2A-MOUSE ChIP 1164（mouse 符号直接可用）+ human 集（ENCODE 178 / PFSK-1 163 / SK-N-MC 423 / PFSK-1+SK-N-MC 863 / SHSY5Y OE UP 360 / DOWN 240 / Oswald-80 神经元蛋白 80）经 **MGI HomoloGene 报告 `HOM_MouseHumanSequence.rpt`** 映射为 mouse 同源符号（映射后 170/137/357/774/365/238/81）。TRRUST 集（7 基因）因与全基因组交集 < minSize 被 fgsea 过滤。**方向模式：SC8 根 FOXP2 靶程序激活（ChIP/UP 集正 NES）→ 复发过渡段 SC15/SC3/SC0 系统性抑制（负 NES，且 FOXP2 抑制靶 SHSY5Y-DOWN 镜像上调 +2.6）→ 终末复发 SC13/SC14 再度激活（ChIP 集与 Oswald-80 人特异性神经元靶 +2.0）**；mouse NEURO2A ChIP 集方向较弱（细胞系背景差异，如实呈现）。
- **SC13 多数据库富集 dotplot（`figures/60_sc13_multidb_ora_dotplot_v1.png` + stage06 副本 png/pdf 矢量，碰撞扫描 clean；表格 `results/tables/ora_sc13_multidb/{ora_sc13_all_results,ora_sc13_selected}.csv`）**：「独立做一个 SC13 的多数据库富集 dotplot，类似示意图」——样式仿用户提供的 clusterProfiler 示意图（GO-BP / Reactome / KEGG 三库）。方法（诚实口径）：SC13 FDR<0.05 基因 8,463（up 7,385 / down 1,078），背景 = v2 管线同款 mouse GMT（GO_Biological_Process_2023 / Reactome_2022 / KEGG_2019_Mouse，无描述列），**超几何检验**（scipy.stats.hypergeom，N=17,434 全基因组，m=集合基因数，k=命中数），BH 校正**按数据库分别进行**（与 v2 GSEA 一致的分组口径），过滤 k≥3、m≥5、padj<0.05（共 1,713 个显著术语：GOBP 797 / Reactome 760 / KEGG 156）。**选点**：每库 padj 最小 2 个神经术语（判定 = curated terms 的 matched_pattern 词汇正则）+ 2 个一般术语 = 12 行，按 GOBP→Reactome→KEGG 分组。**样式同示意图**：x=GeneRatio、点大小=Count（图例 3 档）、颜色=**-log10(p.adjust)（红→紫→蓝，红=最显著；示意图用原始 p.adjust，语义一致）**、**神经相关术语文字标红 #D32F2F**、Count 尺寸图例 + 颜色条、DB 虚线分隔 + 右侧竖排 DB 标签。SC13 选中 12 项中 6 个神经术语：Neuron Projection Development（GOBP, −log10padj=3.3）、Regulation Of Axon Extension（3.1）、Nervous System Development R-HSA（20.0）、Axon Guidance R-HSA（20.0）、Huntington disease（KEGG 10.8）、Parkinson disease（9.6）——复发终末 SC13 的神经富集以轴突导向/神经元投射发育程序为主，但强度弱于核糖体/转录/RNA 代谢等一般程序（如实呈现，不夸大神经结论）。
- **60 分库 top10 版（`figures/60_sc13_ora_dotplot_{gobp,reactome,kegg}_v1.png` + stage06 副本 png/pdf 矢量，碰撞扫描 clean；表格 `results/tables/ora_sc13_multidb/ora_sc13_top10_{gobp,reactome,kegg}.csv`）**：「60 分开每个数据库做一张图，显示 top10」——按 GOBP / Reactome / KEGG 拆成 3 张独立 dotplot，每张 = 该库 **p.adjust 最小 top 10** 术语；y 轴反转使 **GeneRatio 最大者在最上**（同 clusterProfiler/用户示意图排序），样式同 60：x=GeneRatio、点大小=Count（3 档图例）、颜色=-log10(p.adjust)（红→紫→蓝，per-DB 各自归一化）、神经术语文字标红、Count 图例 + 颜色条。**如实结果**：三个库的 top10 均被核心程序占据（转录调控/翻译/蛋白代谢/RNA 加工/剪接/核糖体等），**无神经术语进入任一 top10**——Reactome 的神经发育/轴突导向（−log10padj≈20）排名 20+，KEGG 的 Huntington/Parkinson（10.8/9.6）恰在 top10 线（11.6）之下；神经富集在 SC13 存在但强度不及核心管家程序（与 60 结论一致，如实呈现）。
- **smzy_202404 h 图（外部数据；v2 火山图为正式版：`figures/smzy_202404/h_cluster4_gsea_volcano_v1.png` + 矢量 pdf，碰撞 scan clean、PDF 0 栅格；v1 聚合 barplot `h_reactome_agg_top22_v1.png/pdf` 被用户否决废弃，仅存档）。外部来源：`<upstream analysis tree>\outputs\res0.6\cluster_enrichment\kegg+reactome\cluster 4reactome.csv`（ORA，复制到 `data/raw/smzy_202404/cluster4_reactome.csv`）+ 同项目 GSEA 结果 `cluster_enrichment\GSEA\cluster_4_GSEA_Reactome.csv`（复制到 `data/raw/smzy_202404/gsea/`，另存 `results/tables/smzy_202404/gsea_cluster4_reactome.csv`）。**画像**：ORA 1,389 行、426 显著（top20 术语 Jaccard 0.88 为翻译机器高冗余块，全量仅 0.10）；GSEA 413 条 Reactome 通路**全部 FDR<0.05**（383 下调 / 30 上调，NES −6.03~+2.22）。**方向核查（关键）**：GSEA 排名 `rank_score` 与 res0.6 `All2510.6Marker.csv` 的 cluster4 avg_log2FC 完全一致（RPL3 −0.605636 等），故 **NES<0 = cluster4 中下调**——修正了 ORA 的表面「翻译富集」：ORA 的富集来自混合上下调 DEG 列表、无方向；GSEA 显示翻译机器在 cluster4 真实方向为**下调**（顶部 NES −6.0 块：Viral mRNA Translation / Translation / Euk. Elongation / NMD 等 15 条），上调侧为 Netrin-1 signaling / PKMTs / Collagen degradation / MET-PTK2 / ECM proteoglycans / Notch-HLH / Cardiac conduction（小通路，setSize 12–30）。**图** = 火山图：x = NES、y = −log10(p.adjust)，蓝 = 下调、红 = 上调，虚线 = FDR 0.05、实线 = NES 0，顶部灰色斜体组注释 = 翻译/NMD 块（n=15 · NES −5.8…−6.0），**全部 13 个标签（下调 6 + 上调 7）adjustText 自动防重叠、细箭头连回数据点**（碰撞扫描 clean）；画布 **110×140 mm**（MediaBox 实测 110.0×140.0 mm）、Arial、PNG buffer @300dpi、PDF 矢量 0 栅格。脚本 `stage06_malignant_subcluster/scripts/figure_h_cluster4_gsea_volcano.py`（v2，替代 v1 barplot 脚本 `figure_h_reactome_agg.py`）。e 图已完成（见下一条）；g 图（Jaccard 去重）按用户指示暂缓。
- **smzy_202404 e 图（外部数据；通路聚类网络图为正式版：`figures/smzy_202404/e_reactome_network_v1.png` + 矢量 pdf，碰撞 scan clean、PDF 0 栅格；v1 dotplot `e_reactome_dotplot_v1.png/pdf` 被用户"做成 d 图一样的通路聚类图"指示取代，存档保留；表格 `results/tables/smzy_202404/reactome_e_28sig_themes.csv` + `reactome_e_28sig_jaccard.csv`）**。外部来源：`<sequencing data root>\202404TIssue-Seq\7.Enrichment\Reactome\WT_High_vs_WT_Low\WT_High_vs_WT_Low.reactomeEnrich.xlsx`（复制到 `data/raw/smzy_202404/`，clusterProfiler ORA 输出，998 行测试 / **28 条 padj<0.05 显著**，GeneRatio 分母统一 572 DEG，geneNAME 列含每条术语基因列表）。**画像**：28 条显著术语按 curated 主题归属分 5 组——**神经突触传导 9 条（首位主题，全表最显著 = Neuronal System，padj 1e-7 / n=55）**、GPCR 信号 5、ERBB 家族 6、ECM 重塑 3、离子通道与肌肉兴奋 5；top20 术语 Jaccard 0.06（多主题、低冗余，与 h 的翻译块 0.88 形成对比）。**图** = emapplot 风格**通路聚类网络**（对照用户参考图 panel d）：节点 = 通路（大小 = Count、颜色 = -log10(p.adjust) 蓝→紫→红，红 = 最显著）、**边 = 基因重叠 Jaccard ≥ 0.15（49 条边，线宽/透明度 ∝ Jaccard）**、**簇束式布局**（组内 spring 紧凑 + 组质心环形摆放，神经组正上方，保证 5 个主题虚线椭圆互不重叠）、组椭圆 FancyBboxPatch 虚线 + 组名（神经主题红框红字加粗）、全部 28 个节点短名 + 组标签一起 adjustText 防重叠（节点标签白底、碰撞扫描 clean）、3 行标题用 figure 坐标（第二行注明 node/size/color/edge 图例语义、第三行注明红色虚线组 = Neuronal & synaptic 9/28）；画布 **170×170 mm**（MediaBox 实测 170.0×170.0 mm）、Arial、PNG buffer @300dpi、PDF 矢量 0 栅格（色条手绘 64 细矩形，规避 matplotlib ≥3.6 colorbar 在 PDF 被栅格化）。**诚实口径**：ORA 输入为混合上下调 DEG 列表、无方向语义（不同于 h 的 GSEA，故节点颜色只用显著性不做红/蓝方向分色）；"神经主导"指 28 条显著术语内的主题构成（9/28），非全量 998 行的占比。脚本 `stage06_malignant_subcluster/scripts/figure_e_reactome_network.py`（v2 正式；v1 dotplot 脚本 `figure_e_reactome_dotplot.py` 存档）。
- **smzy_202404 c4/c9 多数据库 GSEA dotplot（外部数据；`figures/smzy_202404/c49_gsea_multidb_dotplot_v1.png` + 矢量 pdf，碰撞 scan clean、PDF 0 栅格；表格 `results/tables/smzy_202404/gsea_c49_multidb/`：`gsea_c49_all_results.csv` 合并表 + 每簇每库 CSV + 选点存档 `gsea_c49_selected.csv`）**。外部来源：`<upstream analysis tree>\outputs\res0.6\All2510.6Marker.csv`（res0.6 每簇 marker 表，21,495 行 / 10 簇；c4=3,688、c9=4,844 DEG）。方法（对齐外部项目自身 GSEA 口径）：每簇 markers 按 `avg_log2FC` 降序排名 → gseapy 1.3.1 prerank（min 5 / max 500、1000 置换、seed 42、threads 8），**人源 GMT**（marker 符号与人类 GOBP 重叠 77.8% 而鼠源 ≈0.1%，判定为人类符号：GO_Biological_Process_2023 / Reactome_2022 / KEGG_2021_Human）。显著数（FDR<0.05，共 1,243）：c4 GOBP 172 / Reactome 368 / KEGG 47；c9 GOBP 176 / Reactome 431 / KEGG 49；其中神经术语 47 条（curated matched_pattern 词汇判定，含 Parkinson/Huntington 等神经退行疾病通路）。**交叉验证（与外部 `cluster_4_GSEA_Reactome.csv`）**：350 个共享 Reactome 通路 NES Pearson r=0.96、方向一致率 98.6%（ΔNES 中位数 0.089）；Netrin-1 signaling +2.2214 vs 外部 +2.2177（Δ=0.004）；7 对方向翻转全为小 NES 细胞连接/黏附类术语、无一在图内选点。**图** = e v1 dotplot 同款双面板（上 c4 / 下 c9，共享 x = NES，0 处虚线；150×250 mm，MediaBox 实测 150.0×250.0 mm）：每簇 3 库分块 GOBP→Reactome→KEGG（块间虚线 + 右侧竖排库标签），**选点 = 每库 FDR 升序 top 5（FDR=0 时按置换 NOM p-val 次级）→ 30 行，不筛选神经通路、真实富集排序如实呈现**（神经术语仅红字标注 #D32F2F，不影响选点）；点大小 = 基因集大小（图例 3 档 115/226/306）、颜色 = −log10(FDR q-val)（**蓝→紫→红，红 = 最显著**，上限 50 = 1000 置换 FDR=0 地板，四行标题注明）、手绘 64 细矩形矢量色条（标题 `−log10(FDR q-val)`，6 刻度 0/10/20/30/40/50）。**真实排序结果（诚实口径）**：GOBP 与 Reactome 的 top5 被翻译/核糖体机器占据（Cytoplasmic Translation、Translation、Peptide/Macromolecule Biosynthetic、Euk. Translation Termination 等，NES −4.4~−6.1）；KEGG top5 含神经退行通路（Parkinson disease、Huntington disease，红字标注，NES −3.9~−4.7）——即神经术语在 KEGG 进入 top5、在 GOBP/Reactome 未进 top5（其后 FDR=0 并列者众多），如实呈现不挑选；排名仅含该簇 DEG → 显著性整体偏强（与外部项目自身 GSEA 口径一致），解读以 NES 方向/主题为主。脚本 `stage06_malignant_subcluster/scripts/run_gsea_c49_markers_v1.py`（GSEA 运行）+ `figure_c49_gsea_dotplot.py`（绘图）。
- **smzy_202404 cluster4 多数据库 ORA dotplot（外部数据；`figures/smzy_202404/c4_ora_multidb_dotplot_v1.png` + 矢量 pdf，碰撞 scan clean、PDF 0 栅格；表格 `results/tables/smzy_202404/ora_c4_multidb/`：`ora_c4_all_results.csv` 合并表 + 每库 CSV + 选点存档 `ora_c4_selected.csv`）**。输入：同一 marker 表 c4 的 3,688 DEG（人源符号）。方法：本地超几何 ORA（scipy.stats.hypergeom.sf + 手写 BH 校正），背景 = 各库人源 GMT 基因并集（GOBP 14,698 / Reactome 10,489 / KEGG 8,078 基因，对应 gseapy.enrich 默认背景口径、近似人类全基因组），min 5 / max 500，GeneRatio 分母 = 3,688 DEG（对齐外部 clusterProfiler 惯例）。显著数（FDR<0.05）：GOBP 188 / Reactome 454 / KEGG 99；其中神经术语 12 条（GOBP 1 / Reactome 3 / KEGG 8）。**真实排序结果（诚实口径）**：GOBP top = 翻译/核糖体机器（Cytoplasmic Translation q=3.2e-48、Translation、Macromolecule Biosynthetic…）；Reactome top 前两名是 **SLIT/ROBO 轴突导向信号**（Signaling By ROBO Receptors q=1.2e-49、Regulation Of Expression Of SLITs And ROBOs）；KEGG top = Ribosome + **神经退行疾病簇**（Parkinson q=3.6e-29、Prion、Huntington、Alzheimer、ALS、Pathways of neurodegeneration）——ORA 无方向（DEG 混合上下调），只表富集程度。**图** = e v1 dotplot 同款单面板（x = GeneRatio、点大小 = 命中基因数、颜色 = −log10(FDR q-val) 蓝→紫→红红 = 最显著、动态 vmax=49；150×250 mm，MediaBox 实测 150.0×250.0 mm）：3 库分块 GOBP→Reactome→KEGG、每库 FDR 升序 top 10 → 30 行、不筛选神经（红字标注 #D32F2F，选点内 3 条均在 KEGG：Alzheimer/Huntington/Parkinson）、块间虚线 + 竖排库标签、Gene count 图例。脚本 `run_ora_c4_multidb_v1.py`（ORA 计算）+ `figure_c4_ora_dotplot.py`（绘图）。
- **smzy_202404 cluster4 单独 GSEA dotplot（外部数据；`figures/smzy_202404/c4_gsea_dotplot_v1.png` + 矢量 pdf，碰撞 scan clean、PDF 0 栅格；选点存档 `results/tables/smzy_202404/gsea_c49_multidb/c4_gsea_selected.csv`）**。复用 run_gsea_c49_markers_v1.py 的 c4 结果（Cluster==4，同人源 GMT/参数/交叉验证），仅画单簇版。显著数：c4 GOBP 172 / Reactome 368 / KEGG 49（FDR<0.05），神经术语 24 条（GOBP 16 / Reactome 3 / KEGG 5）。**图** = c49 上半面板同款单面板（x = NES、0 处虚线、点大小 = 基因集大小、颜色 = −log10(FDR q-val) 蓝→紫→红上限 50；150×200 mm，MediaBox 实测 150.0×200.0 mm）：3 库分块、每库 FDR 升序 top 5 → 15 行、不筛选神经（红字标注，选点内 2 条均在 KEGG：Parkinson NES −4.65 / Huntington NES −4.27；GOBP/Reactome top5 全为翻译机器 NES −5.0~−6.1，与 c49 一致）、Gene set size 图例。脚本 `figure_c4_gsea_dotplot.py`（绘图）。
- **smzy_202404 cluster3/4/9 GSEA NES 热图（59 样式；外部数据；`figures/smzy_202404/c349_gsea_heatmap_v1.png` + 矢量 pdf，碰撞 scan clean；表格 `results/tables/smzy_202404/gsea_c349_multidb/`：`gsea_c349_all_results.csv` 合并表 + `gsea_c3_{GOBP,Reactome,KEGG}.csv` + 选点存档 `c349_gsea_heatmap_selected.csv`）**。「对细胞系的 cluster3、4、9 差异基因做类似 59 的富集热图」——c3 补跑同口径 GSEA（`run_gsea_c3_markers_v1.py`：人源 GMT 三库、DEG-only 按 avg_log2FC 降序、gseapy prerank min5/max500/1000 置换/seed42，与 c4/c9 完全一致），c4/c9 复用既有结果。显著数（FDR<0.05）：c3 GOBP 171 / Reactome 178 / KEGG 25（c4 172/368/47、c9 176/431/49 不变）。**图** = 59 单面板热图样式：行 = 每簇×每库 FDR 升序 top 5 通路合并去重共 **40 行**（C3 组 15 / C4 组 15 / C9 组 10，组间灰色横线 = 簇组边界，同 59 的术语组灰线），列 = **C3 / C4 / C9**（副标签 = 该簇 DEG 数 1,632/3,688/4,844），格值 = 该通路在三簇 GSEA 中的 NES（RdBu_r 正红负蓝、对称 vmax=6.06、格内 `+x.x` 数值、深格白字/浅格黑字），**白色粗框 = FDR<0.05（94/120 格）**、空格 = 该簇无该通路记录（1 格）；右侧色条 GSEA NES 手绘 64 细矩形矢量（PDF 仅热图本体 1 栅格，同 59；色条 0 栅格）、底部灰线图例；画布 **130×240 mm**（MediaBox 实测 130.0×240.0 mm）、Arial、PNG buffer @300dpi。**真实排序结果（诚实口径）**：C3 top = 细胞周期/剪接/RNA 代谢（下调，NES −2.2~−3.4）+ ECM 组织/低氧响应（上调 +2.6~+3.0）；C4 top = 翻译机器（下调 −3.7~−6.1）+ KEGG 神经退行（Parkinson/Huntington −4.3~−4.7）；C9 top = 翻译/呼吸电子传递/应激（下调）+ 轴突导向（−3.6）；神经术语在 C4/C9 组可见（Parkinson/Huntington/Prion/Axon Guidance），C3 top5 无神经通路（如实呈现）。脚本 `run_gsea_c3_markers_v1.py`（c3 GSEA 补跑 + c349 合并）+ `figure_c349_gsea_heatmap.py`（绘图）。
- **smzy_202404 cluster3/4/9 神经相关 GSEA NES 热图（59 样式精选版；外部数据；`figures/smzy_202404/c349_neural_heatmap_v1.png` + 矢量 pdf，碰撞 scan clean；表格 `results/tables/smzy_202404/gsea_c349_multidb/c349_neural_heatmap_selected.csv`）**。用户「和 59 一样做神经相关热图」→ 同 59 的「精选术语 + 主题分组」结构：**18 行 curated 神经术语**（词汇 = `neural_dev_independent_v1_curated_terms.csv` matched_pattern 判定；全部三簇均有 GSEA 记录、无空格），**3 组灰线**：① 神经发育程序 8 行（GOBP Nervous System Dev/CNS Dev/Neuron Differentiation/Neuron Development/Axonogenesis/Axon Guidance + Reactome Axon Guidance/Nervous System Dev）② 突触传递 & 轴突导向信号 6 行（Neuron Projection Guidance/Reg. Axonogenesis/Modulation of Chem. Syn. Transmission/Synapse Organization/Netrin-1/EPH-Ephrin）③ 神经退行疾病 KEGG 4 行（Parkinson/Huntington/Alzheimer/Prion）。列 = **C3/C4/C9**（副标签 DEG 1,632/3,688/4,844）；格值 = NES（RdBu_r 正红负蓝、对称 vmax=4.65、`+x.x` 数值）；白色粗框 = FDR<0.05（35/54）；右侧手绘矢量色条 GSEA NES、底部灰线图例；画布 **120×170 mm**（MediaBox 实测）、PNG @300dpi。**真实结果（诚实口径）**：神经发育程序在三簇全部上调（GOBP 版 +1.9~+2.6，C3 最显著）；Reactome 版轴突导向/神经系统发育在 C4/C9 下调（−3.5~−3.8，与 GOBP 方向相反的基因集构成差异如实呈现）；KEGG 神经退行疾病在 C3 均不显著（FDR 0.06~0.41，无白框=如实），C4/C9 强烈下调（Parkinson C4 −4.65/C9 −4.10 等，FDR=0）。脚本 `figure_c349_neural_heatmap.py`（绘图，术语 curated 硬编码 + 存档 CSV）。
- 脚本（`stage06_malignant_subcluster/scripts/`）：`dge_independent_v1.py`、`gsea_independent_v2_fgsea.R`（v1 失败版 `gsea_independent_v1_fgsea.R` 保留）、`gsea_foxp2_targets_fgsea.R`、`neural_dev_independent_v1_summary.py`、`figure_neural_dev_independent_v1.py`、`figure_56_neural_dev_lineage_shift.py`、`figure_57_neural_dev_heatmap_single.py`、`figure_58_foxp2_targets_outflow.py`、`figure_59_neural_dev_lineage_heatmap_single.py`、`figure_59_neural_dev_lineage_heatmap_sc12_v1.py`（59 加 SC12 双面板版）、`figure_60_sc13_multidb_ora_dotplot.py`、`figure_60_sc13_perdb_ora_dotplot.py`、`figure_h_reactome_agg.py`（h v1，已废弃）、`figure_h_cluster4_gsea_volcano.py`（h v2 正式）、`figure_e_reactome_network.py`（e 图 v2 网络图正式）、`figure_e_reactome_dotplot.py`（e v1 dotplot，存档）、`run_gsea_c49_markers_v1.py`（c4/c9 GSEA 运行）、`figure_c49_gsea_dotplot.py`（c4/c9 dotplot）、`run_ora_c4_multidb_v1.py`（c4 ORA 运行）、`figure_c4_ora_dotplot.py`（c4 ORA dotplot）、`figure_c4_gsea_dotplot.py`（c4 单簇 GSEA dotplot）、`run_gsea_c3_markers_v1.py`（c3 GSEA 补跑 + c349 合并）、`figure_c349_gsea_heatmap.py`（c349 热图）、`figure_c349_neural_heatmap.py`（c349 神经热图）

## 已知缺口 / 待办
1. ~~**GSEA_Senescence_Custom**（C7/SC8 × SenMayo/SASP/SenClassic 8 组）缺失~~ **已补齐（2026-08-26）**：扩展为 19 组 × 5 基因集全排名版，见上方章节
2. ~~**NTRK 过滤**（旧版 `04a_filter_ntrk.R`）未移植到 CellChat 流程~~ **已补齐（2026-09-16）**：`stage04_cell_communication/scripts/extract_cellchat_v3_ntrk.R`（CellChatDB 子集 + 对象内 LR 概率/机制 + `subsetCommunication` 等价导出）→ `outputs/cellchat/cellchat_v3_ntrk_extract/`（4 表）；结论与 V2 一致：NTRK 家族未被 CellChat 富集
3. ~~stage01 的 QC 图（doublet_rate/violins/umap_by_sample）为复用整合，未重新生成~~ **已补齐（2026-09-17）**：`stage01_qc_integration/scripts/01_qc_figures_v3.py` → `outputs/figures/` 7 图（png+pdf）+ `outputs/tables/` 3 表
4. ~~`run_all.py` 主流程编排未建~~ **已补齐（2026-09-16，2026-10-01 扩充）**：`newAnno/run_all.py`（V3 步骤表 28 步 / 26 done，支持 R 与 PowerShell 编排、`--list` 幂等判定；stage08 GRN 七步全声明）+ `newAnno/shared/`（参考资源目录，2026-10-01 起已被 9 个 stage06 脚本消费，说明见 `shared/README.md`）
5. ~~**GRN / TF 调控网络**（两代共同缺口）~~ **已补齐（2026-10-01）**：`stage08_grn/` 全流程（GRNBoost2 → cisTarget/SCENIC → AUCell → 下游表 → `fig_GRN1`）；方法、参数、性能校正与结论见 `stage08_grn/README.md`；V2/V3 均未落盘的「AP-1 hub」说法未被证据支持（已撤回，见该 README §8.4/§10）

6. ~~**CellChat 图只有 PDF、无 PNG**~~ **已补齐（2026-09-16）**：`stage04_cell_communication/scripts/export_cellchat_figures_png.py` → `outputs/figures/cellchat/` 17 张（celltype 50–55 / ctcl 60–64 / sc 70–75，各 png+pdf）

## 旧版归档
- 项目根 `figures/` 已清空，旧 v2 图归档至 `remote/legacy_figures_v2/`（106 个，8/4-8/9，无本地脚本，来自旧远程分析）