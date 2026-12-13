# stage02_cell_annotation — 注释与 marker 图模块（V3, C13=Astrocyte）

> 数据源: `stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad`
> (151,363 cells × 17,434 genes, 18 Leiden clusters, scVI 整合)

## 输入

| 输入 | 路径 |
|---|---|
| 全数据 h5ad | `stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad` |
| 每 cluster marker 表 | `outputs/markers/all_cluster_markers.csv` |
| Top10 marker 表 | `outputs/markers/top10_markers_per_cluster.csv` |
| 统一配色 | `analysis/scripts/unified_palette.py`（CELLTYPE_COLORS / GROUP_COLORS） |

## 脚本与产物

| 脚本 | 说明 | 关键输出 |
|---|---|---|
| `stage02_compute_markers_v3.py` | 基于 h5ad 重算 per-cluster marker（rank_genes_groups） | `outputs/markers/*.csv` |
| `figure_stage02_markers_v3.py` | 7 张经典 marker/构成图（dotplot、heatmap、stacked、UMAP） | `01b_marker_dotplot_by_cluster`、`01c_cluster_marker_heatmap`、`01_marker_dotplot_celltype`、`02_group_cluster_stacked(_pct)`、`02_celltype_by_group_cnv`、`umap_cell_type` |
| `plot_umap_cluster_celltype_v3.py` | **01_umap_by_cluster_celltype（AI 兼容版）**：Arial 7pt、PDF 文本对象可编辑、页面高度 76.2mm（60-80mm 内） | `01_umap_by_cluster_celltype`（PNG+PDF） |
| `figure_marker_dotplot_type_cluster_v3.py` | **按 FigureYa/用户库模板 `type_cluster_markerDot` 绘制的 marker 点图（celltype × cluster 双标注）** | `01b_marker_dotplot_type_cluster_v3`（PNG+PDF） |

## 模板契约（type_cluster_markerDot）

参考图: 用户库模板 `user-type-cluster-markerdot-scrna-seq-marker--cc49ecc4df`
（Scientific Figure Library 入库，别名 `type_cluster_markerDot`）。

- **行** = 每个 cluster（C#），按 CellType 大组分组相邻（组序 = CELLTYPE_ORDER）；
  CellType 名仅在组块左侧出现一次（旋转 90° 大字标签）
- **最左窄色条** = 每个 cluster 独立颜色（同 CellType 内用基色明度微调区分）
- **点颜色** = Average Expression（**per-gene 跨 cluster z-score**，对齐 Seurat DotPlot 语义），蓝-白-红发散色阶 RdBu_r，限幅 [-2, 2]，中点 0
- **点大小** = Percent Expressed（0–100），`s = 18 + pct * 0.70`（醒目易读）
- **图例**：Pct. Exp 大小图例（0/25/50/75/100）在上 + Avg Exp **竖色条**在下，统一放右侧；色条宽度动态测量 = Pct.Exp 图例实际渲染宽度（右缘对齐）
- **对齐**：主图与左侧 cluster 色条共享同一 y 范围（无底部图例预留），色块与纵轴逐行精确对齐；C# 文字在色条右侧空白区，与色块不重叠
- **样式**：白底、浅灰 x 网格、X 轴基因名旋转 90°、基因连续排列（无组间隔）、无衬线字体、标题居中
- **AI 兼容规格**：整图 **140 × 64 mm**（PDF 页面 = figsize，不裁剪）；文字 **Arial 7pt**，`pdf.fonttype=42` → PDF 文本为可编辑文本框（AI 可编辑，非轮廓）；**Pct.Exp 图例与 Avg Exp 色条宽度均限定 20mm**
- **点大小** = `s = 5 + 0.15·pct`（最大直径 ≤1.8mm，140mm 宽下与列宽匹配，不重叠）
- marker 选择：每个 celltype 取 4 个 canonical 标志基因（精简版，全图共 40 个唯一基因，对齐模板参考图量级）
  - Malignant: Sox2/Olig2/Nes/Mki67 · Macrophage: Adgre1/C1qa/Lyz2/Cd68 · Microglia: Tmem119/Cx3cr1/P2ry12/Hexb
  - T cell: Cd3d/Cd3e/Trbc2/Nkg7 · Endothelial: Pecam1/Cdh5/Vwf/Cldn5 · Pericyte: Pdgfrb/Rgs5/Acta2/Notch3
  - Astrocyte: Gfap/S100b/Aldh1l1/Slc1a3 · B cell: Cd79a/Cd79b/Bank1/Igkc
  - Neutrophil: S100a8/Ltf/Cxcl2/Ly6c2 · Dendritic: Flt3/Itgax/Ccr7/Batf3
  - 注: Aqp4/Ms4a1/S100a9/Retnlg/Ngp 不在 var_names，已替换为 Slc1a3/Igkc/Cxcl2/Ly6c2

## 方法参数

- 归一化: `normalize_total(target_sum=1e4)` + `log1p`（与 stage02 旧图一致）
- 表达矩阵: 每 cluster × 每基因的 mean（Avg Exp）与 `(>0).mean()*100`（Pct. Exp）
- 版本: scanpy 1.12.3 / pandas 2.3.3 / matplotlib 3.11.1 / Python 3.12.7

## 输出位置

- `figures/`（模块级）: `outputs/figures/*.png|pdf`
- 项目级预览: `newAnno/figures/*.png`

## 注释（18 clusters → 12 类型，C13 = Astrocyte）

| cluster | 类型 | n | cluster | 类型 | n |
|---|---|---|---|---|---|
| C0 | Malignant | 38,168 | C9 | T_cell | 2,946 |
| C1 | Macrophage | 24,710 | C10 | Pericyte | 2,727 |
| C2 | T_cell | 16,954 | C11 | Macrophage | 2,253 |
| C3 | Microglia | 14,517 | C12 | Endothelial | 1,986 |
| C4 | Endothelial | 12,577 | C13 | **Astrocyte** | 1,138 |
| C5 | Microglia | 8,619 | C14 | Astrocyte | 962 |
| C6 | Malignant | 7,775 | C15 | B_cell | 931 |
| C7 | Malignant | 7,322 | C16 | Neutrophil | 781 |
| C8 | Macrophage | 6,710 | C17 | Dendritic | 287 |
