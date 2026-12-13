# `cellline_user_cds_pseudotime_by_time_v1.csv` 溯源（只读核查）

生成时间：表文件 mtime **2026-10-01 20:00:27**；导出脚本 mtime 20:00:08（同一次运行，脚本先写、表后落）。
运行时环境（与 `progress` 记录一致）：R 4.5.2 / monocle3 1.4.26。

## 1. 生成脚本

| 项目 | 值 |
|---|---|
| 脚本 | `newAnno/stage10_cellline_pseudotime/scripts/01c_export_user_cds_pseudotime.R` |
| 表写入行 | L71–81（按 time 聚合 L72–79，`write.csv` L80–81） |
| 每细胞底表 | 同脚本 L57–69 → `cellline_user_cds_percell_v1.csv`（48,159 行） |
| 输出目录 | `OUT <- "D:/wisp-sci/ScMice/newAnno/results/tables/cellline_pseudotime_user_cds_v1"`（L40） |
| 负号排除 | 该脚本**不含任何** `learn_graph` / `order_cells` 调用（全 stage10 仅 L12 注释提及），只读 `pseudotime(cds)` |

同目录 `01_export_cellline_pseudotime.R` **不**生成此表，它导出的是另一套 `results/tables/cellline_pseudotime_v1/`（脚本自述 L11–15 明确两者是不同轨迹推断）。`00_probe_cds.R`、`01b_verify_depth_gradient.R` 分别对应两份 CDS 的结构/深度核查，也不生成此表。

## 2. 所用 CDS

| 项目 | 值 |
|---|---|
| 对象 | `R:/smzy_cell_scRNA/resource/All251_CDS0.6/cds_object.rds` |
| 大小 / mtime | 527,754,238 B / **2026-04-17 23:19:51** |
| 维度 | 36,601 基因 × 48,159 细胞；assay `counts` |
| colData | `orig.ident, nCount_RNA, nFeature_RNA, percent.mt, group, time, RNA_snn_res.0.6, seurat_clusters, Size_Factor` |
| pseudotime 来源 | **对象自带**（存于 trajectory slot，由 `pseudotime()` 访问），本次**没有**重新 order_cells |
| 关键特征 | 11,811 个细胞（24.5%）为 `Inf`（与 root 不同 partition / 不在图中），`NA` 0 个 |

据此该对象与用户 R 脚本 `analysis/scripts/res0.6_monocle3.R`（`_1/_2/_3` 为逐字节相同的副本）的**第一套 `cds`** 同源：`resource/All251_harmony0.6.rds` → `new_cell_data_set` → `preprocess_cds(num_dim = 100)` → `align_cds(alignment_group = "group")` → `reduce_dimension` → `cluster_cells` → `learn_graph(cds)`（默认 `use_partition = TRUE`）→ `order_cells(root_pr_nodes = ...)`。
`learn_graph` 默认分区解释了 24.5% 的 `Inf`。该脚本 L145 的 `save_monocle_objects(..., "resource/All251_CDS0.6")` 已被注释，说明对象来自同一段代码的较早一次保存。

## 3. root 指定（原文）

`analysis/scripts/res0.6_monocle3.R`（镜像的用户脚本，与 `_3.R` 行号相同）：

```r
get_earliest_principal_node <- function(cds, my_select="WT"){ 
  cell_ids <- which(colData(cds)[, "time"] == my_select) 
  closest_vertex <-  cds@principal_graph_aux[["UMAP"]]$pr_graph_cell_proj_closest_vertex 
  closest_vertex <- as.matrix(closest_vertex[colnames(cds), ]) 
  root_pr_nodes <-  igraph::V(principal_graph(cds)[["UMAP"]])$name[as.numeric(names  (which.max(table(closest_vertex[cell_ids,]))))]   
  root_pr_nodes}

cds <- order_cells(cds, root_pr_nodes=get_earliest_principal_node(cds))
```

随后用同一逻辑的 `myselect(cds, select.classify = 'time', my_select = "WT")`（L53–61）**再调用一次** `order_cells`，两次得到同一 root。

- 方式：`root_pr_nodes`（不是 `root_cells` / `root_state`，也没有交互式 `order_cells`）。
- 规则：取“WT 细胞数最多的 principal-graph 节点”作为根；WT = 样本 **U251**（原发/亲本）。
- 具体节点名（如 `Y_xx`）在项目产物中**未记录**，只存在于对象内部；要取出需重新加载 527 MB 对象（本次按要求未做）。
- 第二套 `seurat2cds`（L255–292）用完全相同的 root 函数，并在 L291 再次 `order_cells`。

## 4. learn_graph / order_cells 其余参数

| 步骤 | 原文 | 实际取值 |
|---|---|---|
| 预处理 | `preprocess_cds(cds, num_dim = 100)` | num_dim 100，其余 monocle3 默认（log 归一化、500 高变基因） |
| 批次 | `align_cds(cds, alignment_group = "group")` | 按 `group`（6 个样本）对齐 |
| 降维 | `reduce_dimension(cds, cores=8)` 然后 `reduce_dimension(cds, reduction_method='UMAP', cores=1, umap.fast_sgd=FALSE)` | 最终 UMAP 来自第二次调用（`umap.fast_sgd = FALSE` 保可重复） |
| 聚类 | `cluster_cells(cds, reduction_method = 'UMAP')` | 默认 k=20 / partition_qval=0.05 |
| 图 | `learn_graph(cds)` | **全部默认**：`use_partition = TRUE`、`close_loop = TRUE`、`learn_graph_control = NULL`（无 `use_partition=FALSE`、无自定义 close_loop） |
| 排序 | `order_cells(cds, root_pr_nodes = get_earliest_principal_node(cds))` | 见上 |

对照：`outputs/res0.6/monocle3_wisp/04_data/monocle3_cds`（wisp 重跑，pseudotime 0–39.714、无 Inf）按 `01_export_cellline_pseudotime.R` L9–10 的注释是 `preprocess_cds(50)` + `learn_graph(use_partition=FALSE)` + seed 42，root 规则同为“WT 最多的节点”。**两套参数不同，不是同一条轨迹**（有限值 Spearman 仅 0.484）。

## 5. time 四分组来源

- 表内 `time` 直接来自 `colData$time`（L60），**四个水平是 WT / CIN / Treat / Relapse，没有 "Parent"**；`group` 来自 `colData$group`（L61）。
- 两者关系可由 `cellline_user_cds_percell_v1.csv` 交叉表证明（ScMice 内**只可观测、无实现**）：

| group | n | time |
|---|---|---|
| U251 | 5,635 | WT |
| A251 | 7,434 | CIN |
| A251T | 8,623 | Treat |
| A251R | 7,405 | Treat |
| A251Tr | 9,126 | Relapse |
| A251Rr | 9,936 | Relapse |

即 U251→WT、A251→CIN、A251T+A251R→Treat、A251Tr+A251Rr→Relapse，与 `res0.6/filter_Res0.2.R` 的合并规则**一致**，唯一差别是标签用 `WT` 而非 `Parent`（`Parent` 只是图/PPT 侧的措辞）。
该映射脚本本身**不在 ScMice 内**（全库检索 `Res0.2` / `filter_Res` 无命中），它属于外部细胞系工程 `R:/smzy_cell_scRNA`。
注意：项目里的 `res0.6/` 是**另一个**目录（小鼠 Leiden r=0.6 探索，`scvi_gpu_final.h5ad`），与细胞系的 `R:/…/outputs/res0.6` 无关，勿混用。

## 6. 三套 pseudotime 对比（同一批 48,159 细胞，细胞顺序完全相同）

| | A. `All251_CDS0.6`（**本表来源**） | B. `resource/CDS+SeuratUMAP` | C. `outputs/res0.6/monocle3_wisp` |
|---|---|---|---|
| 定义 | monocle UMAP，num_dim 100，`learn_graph()` 默认 | 把 Seurat `umap` 写入 `reducedDims$UMAP` 后 `learn_graph()` 默认 | num_dim 50，`use_partition=FALSE`，seed 42 |
| 保存位置 | `res0.6_monocle3.R` L145（注释态）| L323 `save_monocle_objects` | 外部 `res0.6_monocle3_wisp.R` |
| 范围 | 0 – 18.345（`Inf` 11,811） | 用户侧 0 – 23.91（ScMice 内**无**导出产物，未复核） | 0 – 39.714（无 `Inf`） |
| WT | n=5,635；median 8.768（有限值 8.675） | 未导出 | n=5,635；median 6.657 |
| CIN | n=7,434；median 10.507（有限值 9.019） | 未导出 | n=7,434；median 13.125 |
| Treat | n=16,028；median **16.083**（有限值 **9.228**） | 未导出 | n=16,028；median 23.116 |
| Relapse | n=19,062；median **9.246**（有限值 **8.957**） | 未导出 | n=19,062；median 11.772 |
| median nCount | 21,073 / 8,862.5 / 3,391 / 12,848.5 | 同 A（同一 counts） | 同 A |
| Spearman pt vs nCount | −0.6915 | — | −0.787 |

⚠ 读数要点：表里的 `mean_pseudotime` 全为 `inf`；`median_pseudotime` 是 `median()` 把 `Inf` 排在末尾后的结果，Treat 的 16.083 因此是“有限值第 ~94 百分位”，并非该组典型值。**只用有限值重算时四组中位数几乎相同（8.68 / 9.02 / 9.23 / 8.96）**，组间差异主要来自未排序细胞比例（Treat 47.8% Inf，Relapse 9.7% Inf），不能直接当作“Treat 期细胞更成熟”的证据。

## 7. 一句话结论

该表 = 用户自带 `All251_CDS0.6` 对象里**已有的** monocle3 pseudotime（`learn_graph` 默认分区、root=WT 细胞最多的主图节点、num_dim 100）经 `01c_export_user_cds_pseudotime.R` 逐细胞导出后按 `colData$time`（WT/CIN/Treat/Relapse）聚合的结果；ScMice 内没有重算轨迹，也没有 `Parent` 这一水平，`Parent→WT` 与样本合并规则均来自外部 `R:/smzy_cell_scRNA` 工程的 `filter_Res0.2.R`。
