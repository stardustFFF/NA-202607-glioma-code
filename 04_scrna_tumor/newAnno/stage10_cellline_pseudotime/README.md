# `newAnno/stage10_cellline_pseudotime/` — fig6c: 细胞系单细胞 monocle3 拟时序

fig6c = **细胞系单细胞（U251, All251 4 时间点）monocle3 拟时序**里的 NTRK2 面板。
面板直接取自**用户自己的 monocle3 轨迹对象**（deck 里 panel c 的同一对象），不是本项目重算的轨迹。

## 输入

| 路径 | 说明 |
|---|---|
| `R:/smzy_cell_scRNA/resource/All251_CDS0.6/cds_object.rds` | 用户的 `cell_data_set`：**36,601 基因 × 48,159 细胞**；527,754,238 B；mtime 2026-04-17 23:19:51 |
| `R:/smzy_cell_scRNA/outputs/res0.6/monocle3/N2_pseudotime.pdf` | deck 里 panel c 的原图（只读比对） |
| `results/tables/cellline_pseudotime_user_cds_v1/cellline_user_cds_percell_v1.csv` | 由 CDS 导出的每细胞表（pseudotime / nCount / size factor / group / time） |

`colData`：`orig.ident, nCount_RNA, nFeature_RNA, percent.mt, group, time, RNA_snn_res.0.6, seurat_clusters, Size_Factor`。
y 轴严格等于 `monocle3::plot_genes_in_pseudotime` 所绘值：`round(counts / size_factor)`，下限 `min_expr = 0.1`。

## 脚本

| 脚本 | 作用 |
|---|---|
| `scripts/00_probe_cds.R` | 读 CDS、结构核对（维度 / pseudotime 分布 / 细胞数 / 基因检出率） |
| `scripts/01_export_cellline_pseudotime.R` | 自跑 pseudotime 导出（用于比对，非本图数据源） |
| `scripts/01b_verify_depth_gradient.R` | 深度梯度核查 |
| `scripts/01c_export_user_cds_pseudotime.R` | **导出用户 CDS** 的每细胞 / 分箱 / 基因×时间表 + monocle3 trend 参考层 |
| `scripts/02_figures_fig6c_pseudotime.py` | 出图：主面板 + 4 联诊断面板 |

产物：
`figures/fig6c_ntrk2_pseudotime_v1.png|pdf`、`figures/fig6c_ntrk2_pseudotime_diagnostics_v1.png|pdf`、
`results/tables/cellline_pseudotime_user_cds_v1/cellline_user_cds_ntrk2_by_cluster_time_v1.csv`、
`outputs/figure_outline_fig6c_v1.json`、`outputs/reference_probe/*`（与原图的比对探针）。
旧 wisp-prerun 变体已移到 `figures/_variant_monocle3_wisprerun/`。

## 读数（`outputs/figure_outline_fig6c_v1.json`）

- 细胞 48,159；**ordered 36,348 / 48,159**，unordered 11,811（24.5%）。
- NTRK2 阳性：全库 1,554（3.23%）；ordered 内 **1,508（4.15%）**。
- monocle3 trend 区间 **0.0187 → 0.1138** UMI/cell（即 0.019 → 0.114），全程弱上升。
- pseudotime vs 深度（ordered 内）Spearman **rho = −0.311**；NTRK2+ 细胞里 plot 值 vs UMI **rho = −0.798**
  （`counts / size_factor` 的构造性影响，读图时需注意）。
- 深度梯度存在：pseudotime 与 nCount 全库 Spearman **−0.6915**，末段四分位中位 nCount 由 16,526→8,492。
- 分箱 NTRK2 检出率 1.00–6.13%（20 箱，中位 4.0%，峰值箱 6.1%）；FOXP2 检出率 7.2–25.3% 沿拟时序上升。
- 亚群对比（7 个 cluster，WT vs Relapse）：**7/7 个 cluster 复发期 NTRK2 检出率更高**，
  绝对差 +2.27 ~ +7.86 pp；同时复发期中位 UMI 更低（15,106–26,116 → 9,171–24,931）。
- 主结论：**NTRK2 检出率不随拟时序下降**，复发期的上升在 7/7 亚群中一致。

## 出图史（可读性修复 3 处后定稿）

3 处修复：① 未绘细胞注释从坐标轴左下角移到右上（`0.985, 0.897→0.895`）并缩短为
`not drawn: N cells (X%)`；② 诊断面板 a 改为中位虚线 + `median X%` + `tip bins X%` 单条引线；
③ 第二行注释下移避免与上一行重叠。
渲染 run：`d4028058-…`（首渲）→ `a14f1161-…`（标注修复）→ `61ffd960-…`（注释错行修复）
→ `c1a45e11-…`（色标与 `pseudotime` 标签上移，消除与红色副标题的相邻拥挤）。
末轮 `status: succeeded / exit_code: 0`，主图与诊断图均已逐面板可视复核通过。

## 未闭环

- CDS 的 pseudotime 由**外部** `res0.6` 流程产生（`R:/smzy_cell_scRNA`），本项目未重算轨迹；
  若要在正文里主张轨迹本身，需要该流程的脚本与参数。
- 11,811 个 unordered 细胞（24.5%）不进入主面板；诊断面板 d 显示其在 Treat 期最多（48%）。

## 版本（实测）

R 4.5.2（`S:/R-4.5.2/bin/x64/Rscript`）；monocle3 1.4.26。
Python 3.11.15；pandas 2.3.3；numpy 2.4.6；matplotlib 3.11.0。
