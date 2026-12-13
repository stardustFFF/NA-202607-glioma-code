"""
figure_marker_dotplot_type_cluster_v3.py
=========================================
按 Scientific Figure Library 模板 `type_cluster_markerDot` 绘制
单细胞分群注释 marker 点图 —— 行同时包含 CellType 大组标签 与 cluster ID。

模板契约（入库 user-type-cluster-markerdot-scrna-seq-marker--cc49ecc4df）:
  - 行: 每个 cluster (C#) 一行, 按 CellType 分组相邻; CellType 名只在组块左侧出现一次
  - 左侧区(从左到右): celltype 标签 | cluster 色条 | C# 文字 (与色块分离不重叠)
  - 点颜色 = Average Expression (per-gene 跨 cluster z-score), 蓝-白-红发散色阶, 限幅 [-2, 2], 中点 0
  - 点大小 = Percent Expressed (0-100), 图例断点 0/25/50/75/100, s = 5 + pct*0.15 (140mm 宽下不重叠)
  - 图例: Pct.Exp 大小图例在上, Avg Exp 竖色条在下, 两者宽度均限定 20mm, 统一放右侧
  - X 轴: marker 基因名旋转 90°, 基因连续排列, 无组间隔
  - 白底浅灰网格, 无衬线字体, 标题居中

AI 兼容规格:
  - 整图 140 × 64 mm (figsize 固定, PDF 页面 = figsize, 不裁剪)
  - 文字 Arial 7 pt, pdf.fonttype=42 → PDF 文本为可编辑文本框 (非轮廓)

数据: newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad
      stage02_cell_annotation/outputs/markers/top10_markers_per_cluster.csv
配色: analysis/scripts/unified_palette.py (CELLTYPE_COLORS + GROUP_COLORS)
输出: PNG+PDF -> stage02_cell_annotation/outputs/figures/
      PNG      -> newAnno/figures/
"""
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
import os
import warnings
warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

H5AD = os.path.join(PROJECT, "stage01_qc_integration", "outputs", "rds", "scvi_gpu_final.h5ad")
TOP10 = os.path.join(PROJECT, "stage02_cell_annotation", "outputs", "markers",
                     "top10_markers_per_cluster.csv")
FIG = os.path.join(PROJECT, "stage02_cell_annotation", "outputs", "figures")
FIG_TOP = os.path.join(PROJECT, "figures")
os.makedirs(FIG, exist_ok=True); os.makedirs(FIG_TOP, exist_ok=True)

# 尝试加载 figure-style 内核（可选）
try:
    # --- figure style (portable) ---
    # The published style module is resolved at run time instead of being
    # pinned to one machine: $FIGURE_STYLE_RUNTIME, then a runtime.py or
    # kernel.py shipped inside this repository, then the Wisp skills
    # toolchain if installed. When none is found the script still runs,
    # with a warning and matplotlib defaults, exactly as the original
    # try/except fallback did.
    def _load_figure_style():
        import os
        from pathlib import Path

        cands = []
        env = os.environ.get("FIGURE_STYLE_RUNTIME")
        if env:
            cands.append(Path(env))
        here = Path(__file__).resolve()
        for up in here.parents:
            cands.append(up / "figure-style" / "runtime.py")
            cands.append(up / "figure-style" / "kernel.py")
            if up.name == "NA202607_code":
                break
        cands.append(Path.home() / "wisp-science" / "skills"
                     / "figure-style" / "runtime.py")
        for c in cands:
            if c.is_file():
                g = {"__name__": "_figure_style"}
                exec(compile(c.read_text(encoding="utf-8"), str(c), "exec"), g)
                if "apply_figure_style" in g:
                    return g["apply_figure_style"]
        return None


    _style = _load_figure_style()
    if _style is None:
        import sys as _sys
        print("[figure-style] style module not found; matplotlib defaults. "
              "Set FIGURE_STYLE_RUNTIME to reproduce the published look.",
              file=_sys.stderr)

        def apply_figure_style(*a, **k):
            return None
    else:
        apply_figure_style = _style
    apply_figure_style()
except Exception:
    pass

# ── AI 兼容排版设置 ──────────────────────────────────────────
plt.rcParams["font.family"] = "Arial"          # 文字样式 Arial
plt.rcParams["font.sans-serif"] = ["Arial"]    # 强制 sans-serif 走 Arial
plt.rcParams["font.size"] = 7                  # 全局字号 7 pt
plt.rcParams["pdf.fonttype"] = 42              # TrueType 嵌入 → AI 可编辑文本框
plt.rcParams["pdf.use14corefonts"] = False
plt.rcParams["savefig.bbox"] = None            # 覆盖 figure-style 的全局 tight → PDF 页面 = figsize

CT_DISPLAY = {
    'Malignant': 'Malignant', 'Macrophage': 'Macrophage', 'Microglia': 'Microglia',
    'T_cell': 'T cell', 'Endothelial': 'Endothelial', 'Pericyte': 'Pericyte',
    'Astrocyte': 'Astrocyte', 'B_cell': 'B cell', 'Neutrophil': 'Neutrophil',
    'Dendritic': 'Dendritic', 'Plasma_cell': 'Plasma cell', 'Mast_cell': 'Mast cell',
}

def save_fig(fig, name):
    # PDF: 不裁剪 (rcParams savefig.bbox 已重置为 None) → 页面 = figsize = 120×64 mm
    fig.savefig(os.path.join(FIG, f"{name}.pdf"), dpi=300,
                facecolor="white", edgecolor="none")
    # PNG: 预览用 tight
    fig.savefig(os.path.join(FIG, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")

print("Loading h5ad ...")
adata = sc.read_h5ad(H5AD)
print(f"  {adata.shape[0]} cells")
obs = adata.obs

# 规范化 + log1p（与旧版一致）
adata_l = adata.copy()
sc.pp.normalize_total(adata_l, target_sum=1e4)
sc.pp.log1p(adata_l)

top10 = pd.read_csv(TOP10)

# cluster -> dominant celltype（键统一为字符串）
ct_of = obs.groupby('leiden', observed=True)['cell_type_refined'].agg(
    lambda x: x.mode().iloc[0]).to_dict()
ct_of = {str(k): v for k, v in ct_of.items()}

# 排序: 按 CELLTYPE_ORDER 分组, 组内 cluster 数值序
celltypes_present = [ct for ct in CELLTYPE_ORDER if ct in set(ct_of.values())]
cluster_order = []
for ct in celltypes_present:
    cl_list = sorted([int(cl) for cl, c in ct_of.items() if c == ct])
    cluster_order.extend([str(c) for c in cl_list])

# ============ marker 基因选择 (每 celltype 4 个 canonical, 精简) ============
# 已校验全部存在于 adata.var_names（Aqp4/Ms4a1/S100a9/Retnlg/Ngp 缺失, 已替换）
CANONICAL = {
    'Malignant': ['Sox2', 'Olig2', 'Nes', 'Mki67'],
    'Macrophage': ['Adgre1', 'C1qa', 'Lyz2', 'Cd68'],
    'Microglia': ['Tmem119', 'Cx3cr1', 'P2ry12', 'Hexb'],
    'T_cell': ['Cd3d', 'Cd3e', 'Trbc2', 'Nkg7'],
    'Endothelial': ['Pecam1', 'Cdh5', 'Vwf', 'Cldn5'],
    'Pericyte': ['Pdgfrb', 'Rgs5', 'Acta2', 'Notch3'],
    'Astrocyte': ['Gfap', 'S100b', 'Aldh1l1', 'Slc1a3'],
    'B_cell': ['Cd79a', 'Cd79b', 'Bank1', 'Igkc'],
    'Neutrophil': ['S100a8', 'Ltf', 'Cxcl2', 'Ly6c2'],
    'Dendritic': ['Flt3', 'Itgax', 'Ccr7', 'Batf3'],
}

plot_pairs = []
for cl in cluster_order:
    ct = ct_of[cl]
    canon = [g for g in CANONICAL.get(ct, []) if g in adata.var_names][:4]
    sel = canon  # 精简: 每 celltype 仅 4 个 canonical 标志基因（对齐模板 ~34 基因量级）
    for g in sel:
        plot_pairs.append((cl, g))

valid = pd.DataFrame(plot_pairs, columns=['cluster', 'gene']).drop_duplicates()
uniq_genes = list(dict.fromkeys(valid['gene'].tolist()))

X = adata_l[:, uniq_genes].X
if hasattr(X, 'toarray'):
    X = X.toarray()
expr_df = pd.DataFrame(X, index=adata.obs_names, columns=uniq_genes)
expr_df['cluster'] = obs['leiden'].astype(str).values

# mean & pct per cluster per gene
mean_df = expr_df.groupby('cluster')[uniq_genes].mean().reindex(cluster_order)
pct_df = expr_df.groupby('cluster')[uniq_genes].apply(
    lambda d: (d > 0).mean() * 100).reindex(cluster_order)

# Avg Exp → per-gene 跨 cluster z-score (对齐模板/Seurat DotPlot 语义, 限幅 [-2,2])
mean_z = (mean_df - mean_df.mean(axis=0)) / (mean_df.std(axis=0) + 1e-9)

# ============ 绘图: type_cluster_markerDot 样式 ============
print("Drawing type_cluster_markerDot ...")

# 每 cluster 独立颜色: 按 celltype 基色做明度微调以区分同型内 cluster
def shade(hexcol, factor):
    """factor>1 变亮, <1 变暗"""
    r, g, b = int(hexcol[1:3], 16), int(hexcol[3:5], 16), int(hexcol[5:7], 16)
    def ch(c):
        return min(255, max(0, int(c * factor)))
    return "#{:02x}{:02x}{:02x}".format(ch(r), ch(g), ch(b))

CLUSTER_COLORS = {}
for ct in celltypes_present:
    cl_list = [cl for cl in cluster_order if ct_of[cl] == ct]
    n = len(cl_list)
    base = CELLTYPE_COLORS.get(ct, '#888888')
    if n == 1:
        CLUSTER_COLORS[cl_list[0]] = base
    else:
        for i, cl in enumerate(cl_list):
            if n == 2:
                f = 1.15 if i == 0 else 0.75
            else:
                f = 1.0 + 0.45 * (i / (n - 1) - 0.5)
            CLUSTER_COLORS[cl] = shade(base, f)

n_cl = len(cluster_order)
n_genes = len(uniq_genes)

# 行 y 坐标: 顶部 = 第一个 cluster, 底部 = 最后一个 cluster（不 invert, 直接映射）
def y_of(idx):
    return n_cl - 1 - idx

# 整图 140 × 64 mm (AI 期刊规格)
FIG_W_IN, FIG_H_IN = 140 / 25.4, 64 / 25.4   # 5.512 × 2.520 in
fig = plt.figure(figsize=(FIG_W_IN, FIG_H_IN), dpi=300)
# [celltype 标签 | cluster 色条 | C# 文字 | 主图]  左侧标注区加宽以适配 7pt
gs = fig.add_gridspec(1, 2, width_ratios=[0.26, 1], wspace=0.10)
ax_left = fig.add_subplot(gs[0])
ax = fig.add_subplot(gs[1])
ax_left.axis('off')
ax_left.set_xlim(0, 14)
ax_left.set_ylim(-0.5, n_cl - 0.5)
# 右侧为图例留 22% 宽, 顶部留标题, 底部留基因标签
fig.subplots_adjust(left=0.005, right=0.78, top=0.90, bottom=0.10)

# 行分组 (celltype 块)
group_starts = []
i = 0
while i < n_cl:
    ct = ct_of[cluster_order[i]]
    j = i
    while j < n_cl and ct_of[cluster_order[j]] == ct:
        j += 1
    group_starts.append((i, j - 1, ct))
    i = j

# 左轴布局(从左到右): celltype 竖排标签(0-10.5) | cluster 色条(10.5-13)
# C# 由主图 y 刻度渲染, 落在 wspace 间隙, 与色块天然分离
for idx, cl in enumerate(cluster_order):
    y = y_of(idx)
    ax_left.add_patch(plt.Rectangle((10.5, y - 0.5), 2.5, 1,
                                    color=CLUSTER_COLORS[cl], clip_on=False))
# celltype 标签: 统一竖排, 居中于左列前半 (完整容纳最长名 "Endothelial")
for (i0, i1, ct) in group_starts:
    ymid = y_of((i0 + i1) / 2.0)
    label = CT_DISPLAY.get(ct, ct)
    ax_left.text(5.0, ymid, label, rotation=90,
                 ha='center', va='center', fontsize=7, fontweight='bold',
                 color='#222222')

# 主图点 —— X 轴基因连续排列, 无组间隔
cmap = plt.cm.RdBu_r  # 蓝(低=-2) -> 白(0) -> 红(高=+2)
x_pos = list(range(n_genes))

for gi, g in enumerate(uniq_genes):
    means = mean_z[g].values   # z-score 后的 Avg Exp
    pcts = pct_df[g].values
    sizes = 5 + pcts * 0.15  # 140mm 宽下最大直径≤1.8mm, 不重叠 (5 → 20)
    colors = [cmap(np.clip(m / 2.0, -1, 1) * 0.5 + 0.5) for m in means]  # z ∈ [-2,2] -> 蓝白红
    ax.scatter([x_pos[gi]] * n_cl, [y_of(idx) for idx in range(n_cl)], s=sizes,
               c=colors, edgecolors='white', linewidths=0.3, zorder=3)

# 主图与左轴色条共享同一 y 范围 → 色块与纵轴逐行对齐
ax.set_ylim(-0.5, n_cl - 0.5)
ax.set_xlim(-0.5, n_genes - 0.5)
# C# 由主图 y 刻度渲染 (落在 wspace 间隙, 与色块分离)
ax.set_yticks([y_of(idx) for idx in range(n_cl)])
ax.set_yticklabels([f'C{cl}' for cl in cluster_order], fontsize=7)
ax.tick_params(axis='y', length=0, pad=2)
ax.set_xticks(x_pos)
ax.set_xticklabels(uniq_genes, rotation=90, fontsize=7)
ax.set_xlabel('Marker genes', fontsize=7)
ax.set_title('Marker dotplot by cluster & cell type (V3, C13 = Astrocyte)',
             fontsize=7, fontweight='bold')
ax.spines[['top', 'right']].set_visible(False)
ax.grid(axis='x', color='#e0e0e0', linestyle='-', linewidth=0.4, zorder=0)

# 图例: 统一放右侧; Pct.Exp 与 Avg Exp 宽度均限定 20mm
LEG_W_MM = 20.0

# 先 draw 一次, 测主图实际像素宽度 → 换算 20mm 的 axes 相对宽度
fig.canvas.draw()
_rend = fig.canvas.get_renderer()
_ax_w_px = ax.get_window_extent(_rend).width
_ax_w_mm = _ax_w_px / fig.dpi * 25.4
leg_rel = LEG_W_MM / _ax_w_mm
print(f"  主图宽 {_ax_w_mm:.1f} mm, 图例 20mm → rel {leg_rel:.4f}")

size_breaks = [0, 25, 50, 75, 100]
size_handles = [plt.scatter([], [], s=5 + p * 0.15, c='#888888', edgecolors='none',
                            label=str(p)) for p in size_breaks]
ax_leg = inset_axes(ax, width="100%", height="100%", loc='upper left',
                    bbox_to_anchor=(1.02, 0.55, leg_rel, 0.42),
                    bbox_transform=ax.transAxes, borderpad=0)
ax_leg.axis('off')
leg1 = ax_leg.legend(handles=size_handles, title='Pct. Exp', loc='upper left',
                     frameon=True, facecolor='white', edgecolor='#d0d0d0',
                     fontsize=7, title_fontsize=7,
                     borderaxespad=0.4, handletextpad=1.0, labelspacing=1.1)

sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(-2, 2))
sm.set_array([])
cax = inset_axes(ax, width="100%", height="100%", loc='upper left',
                 bbox_to_anchor=(1.02, 0.05, leg_rel, 0.45),
                 bbox_transform=ax.transAxes, borderpad=0)
cbar = fig.colorbar(sm, cax=cax, orientation='vertical')
cbar.set_label('Avg Exp', fontsize=7)
cbar.ax.tick_params(labelsize=7)
# 给色条轴加浅边框, 与右上 Pct.Exp 图例框视觉等宽
cax.set_frame_on(True)
cax.spines[:].set_color('#d0d0d0')
cax.spines[:].set_linewidth(0.6)

save_fig(fig, '01b_marker_dotplot_type_cluster_v3')
print("DONE")
