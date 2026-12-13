# -*- coding: utf-8 -*-
"""
figure_e_reactome_network.py  (2026-08-28, v1 — e 图正式版 v2: dotplot → 网络图)
=================================================================================
smzy_202404 e 图：WT_High_vs_WT_Low 的 Reactome ORA 通路聚类网络图（emapplot 风格，
对照用户参考图 panel d）。数据 = clusterProfiler ORA 输出（998 测试、28 条 padj<0.05）。

设计（对照参考图 panel d）：
  节点 = 通路（大小 = Count 基因数；颜色 = -log10(p.adjust)，蓝→紫→红，红 = 最显著）
  边   = 基因重叠 Jaccard ≥ 0.15（线宽/透明度 ∝ Jaccard）
  布局 = spring_layout(seed=42)，相似通路天然聚类（ERBB 块 / 突触传导块 / ECM 块 /
        离子通道块 / GPCR 块）
  组标注 = 5 主题虚线椭圆（FancyBboxPatch）+ 角落标签，神经主题红字红框
  标签 = 全部 28 个缩短名，adjustText 防重叠

诚实口径：
  - ORA 输入为混合上下调 DEG 列表、无方向语义 → 节点颜色只用显著性，不做
    红/蓝方向分色（参考图 d 用 NES 分方向，此处无 NES，如实呈现）。
  - Jaccard 阈值 0.15 与 SC13 分析同款；28 节点 / 49 边（≥0.15），无孤立节点。
  - "神经主导"指 28 条显著术语内的主题构成（9/28），非全量 998 行的占比。

输出: figures/smzy_202404/e_reactome_network_v1.png（buffer @300dpi, 170×170 mm）
      figures/smzy_202404/e_reactome_network_v1.pdf（矢量可编辑, 0 栅格,
      savefig.bbox=None 覆盖 figure-style kernel 的 tight bbox）
      results/tables/smzy_202404/reactome_e_28sig_jaccard.csv（Jaccard 重叠矩阵存档）
输入: data/raw/smzy_202404/WT_High_vs_WT_Low.reactomeEnrich.xlsx（源项目 ORA 副本）
"""
import sys
sys.stdout.reconfigure(encoding="utf-8")
from pathlib import Path

import numpy as np
import pandas as pd
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyBboxPatch
from PIL import Image

ROOT = Path(r"D:\wisp-sci\ScMice\newAnno")
TBL = ROOT / "results" / "tables" / "smzy_202404"
FIG = ROOT / "figures" / "smzy_202404"
RAW = ROOT / "data" / "raw" / "smzy_202404"
TBL.mkdir(parents=True, exist_ok=True)
FIG.mkdir(parents=True, exist_ok=True)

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
    apply_figure_style(sizes=(9, 8, 7))
    print("figure-style kernel applied", flush=True)
except Exception as e:
    print("figure-style kernel unavailable:", e, flush=True)

plt.rcParams["font.family"] = "Arial"
plt.rcParams["font.sans-serif"] = ["Arial"]
plt.rcParams["pdf.fonttype"] = 42
plt.rcParams["ps.fonttype"] = 42

NEURAL_RED = "#D32F2F"
CMAP_REF = LinearSegmentedColormap.from_list(
    "ref", ["#4575B4", "#7A3B8E", "#D73027"])   # 蓝 → 紫 → 红（红 = 最显著）

JACCARD_MIN = 0.15   # 边阈值（与 SC13 分析同款）
SEED = 42

THEMES = [
    ("Neuronal & synaptic transmission",
     ["Neuronal System",
      "Transmission across Chemical Synapses",
      "Neurotransmitter receptors and postsynaptic signal transmission",
      "Protein-protein interactions at synapses",
      "GABA receptor activation",
      "Long-term potentiation",
      "Sensory processing of sound",
      "Sensory processing of sound by inner hair cells of the cochlea",
      "Neurotoxicity of clostridium toxins"]),
    ("GPCR & receptor signaling",
     ["GPCR ligand binding",
      "Class A/1 (Rhodopsin-like receptors)",
      "Amine ligand-binding receptors",
      "Class B/2 (Secretin family receptors)",
      "G alpha (q) signalling events"]),
    ("ERBB family signaling",
     ["ERBB2 Activates PTK6 Signaling",
      "ERBB2 Regulates Cell Motility",
      "Signaling by ERBB4",
      "GRB2 events in ERBB2 signaling",
      "PI3K events in ERBB2 signaling",
      "PI3K events in ERBB4 signaling"]),
    ("ECM & matrix remodeling",
     ["Extracellular matrix organization",
      "ECM proteoglycans",
      "Degradation of the extracellular matrix"]),
    ("Ion channels & excitability",
     ["Cardiac conduction",
      "Stimuli-sensing channels",
      "Muscle contraction",
      "Phase 4 - resting membrane potential",
      "Potassium Channels"]),
]

# 图上主题短标签（放在椭圆上方，参与 adjustText 防重叠）
THEME_SHORT = {
    "Neuronal & synaptic transmission": "Neuronal & synaptic",
    "GPCR & receptor signaling": "GPCR signaling",
    "ERBB family signaling": "ERBB signaling",
    "ECM & matrix remodeling": "ECM remodeling",
    "Ion channels & excitability": "Ion channels & muscle",
}

# 网络节点显示名（缩短，减少标签重叠）
DISP = {
    "Sensory processing of sound by inner hair cells of the cochlea":
        "Sound processing (IHC)",
    "Neurotransmitter receptors and postsynaptic signal transmission":
        "Neurotransmitter receptors",
    "Transmission across Chemical Synapses": "Chemical synapse transmission",
    "Phase 4 - resting membrane potential": "Phase 4 resting potential",
    "Degradation of the extracellular matrix": "ECM degradation",
    "ERBB2 Activates PTK6 Signaling": "ERBB2–PTK6 signaling",
    "ERBB2 Regulates Cell Motility": "ERBB2 cell motility",
    "Protein-protein interactions at synapses": "PPI at synapses",
    "Long-term potentiation": "Long-term potentiation",
    "Neurotoxicity of clostridium toxins": "Clostridium toxin neurotoxicity",
    "Class A/1 (Rhodopsin-like receptors)": "Rhodopsin-like receptors",
    "Class B/2 (Secretin family receptors)": "Secretin family receptors",
    "G alpha (q) signalling events": "G alpha(q) signaling",
    "Stimuli-sensing channels": "Stimuli-sensing channels",
    "Potassium Channels": "Potassium channels",
}

# ── 读数据 ─────────────────────────────────────────────────────────────────
e = pd.read_excel(RAW / "WT_High_vs_WT_Low.reactomeEnrich.xlsx")
e["nl"] = -np.log10(e["p.adjust"])
sig = e[e["p.adjust"] < 0.05].copy()
sig["genes"] = sig["geneNAME"].str.split("/")
print(f"tested {len(e)}, sig {len(sig)} (padj<0.05)", flush=True)
assert len(sig) == 28

# ── Jaccard 重叠矩阵 ───────────────────────────────────────────────────────
desc = sig["Description"].tolist()
genesets = sig["genes"].tolist()
n = len(desc)
jmat = np.zeros((n, n))
for i in range(n):
    si = set(genesets[i])
    for j in range(i + 1, n):
        sj = set(genesets[j])
        v = len(si & sj) / len(si | sj)
        jmat[i, j] = jmat[j, i] = v
np.fill_diagonal(jmat, 1.0)
Jdf = pd.DataFrame(jmat, index=desc, columns=desc)
Jdf.to_csv(TBL / "reactome_e_28sig_jaccard.csv")
print(f"Jaccard ≥{JACCARD_MIN} edges: "
      f"{int(((jmat>=JACCARD_MIN).sum()-n)/2)}", flush=True)

# ── 建图 ───────────────────────────────────────────────────────────────────
theme_of = {t: name for name, ts in THEMES for t in ts}
G = nx.Graph()
G.add_nodes_from(desc)
for i in range(n):
    for j in range(i + 1, n):
        if jmat[i, j] >= JACCARD_MIN:
            G.add_edge(desc[i], desc[j], weight=jmat[i, j])

# 簇束式布局：组内 spring 紧凑 + 组质心环形摆放（保证主题椭圆互不重叠）
theme_names = [t for t, _ in THEMES]
grp = {name: [d for d in desc if theme_of[d] == name] for name in theme_names}
R_outer = 0.92                       # 组质心所在大圆半径（加大：保证板块椭圆互不重叠）
n_grp = len(theme_names)
centers = {}
for idx, name in enumerate(theme_names):
    ang = np.pi / 2 - idx * (2 * np.pi / n_grp)   # 神经组在正上方，顺时针
    centers[name] = (R_outer * np.cos(ang), R_outer * np.sin(ang))
pos = {}
for name, members in grp.items():
    if len(members) == 1:
        pos[members[0]] = np.array(centers[name])
        continue
    sub = nx.Graph()
    sub.add_nodes_from(members)
    for i in range(n):
        for j in range(i + 1, n):
            if desc[i] in members and desc[j] in members and jmat[i, j] >= JACCARD_MIN:
                sub.add_edge(desc[i], desc[j], weight=jmat[i, j])
    sp = nx.spring_layout(sub, seed=SEED, k=0.35, iterations=300, weight="weight")
    rel = np.array([sp[d] for d in members])
    # 归一化到组内半径（按成员数）
    r_grp = 0.11 + 0.026 * len(members)   # 组内半径（压缩：配合加大 R_outer 消除板块重叠）
    span = max(np.abs(rel).max(axis=0).max(), 1e-9)
    cx, cy = centers[name]
    for d, p in zip(members, rel):
        pos[d] = np.array([cx, cy]) + p / span * r_grp

counts = np.array([int(sig[sig["Description"] == d]["Count"].iloc[0]) for d in desc])
nls = np.array([sig[sig["Description"] == d]["nl"].iloc[0] for d in desc])
scale = 2400.0 / max(counts)          # 面积标尺
vmax_log = max(nls.max(), 1.0)

theme_of = {t: name for name, ts in THEMES for t in ts}
theme_colors = ["#E15759", "#F28E2B", "#4E79A7", "#59A14F", "#B07AA1"]
theme_cmap = {name: c for name, c in zip([t for t, _ in THEMES], theme_colors)}
theme_label_pos = {}

fig, ax = plt.subplots(figsize=(170 / 25.4, 170 / 25.4))
ax.set_aspect("equal")
ax.axis("off")

# 主题椭圆（先画，垫底；神经主题红框）
for name, c in zip([t for t, _ in THEMES], theme_colors):
    ids = [d for d in desc if theme_of[d] == name]
    if not ids:
        continue
    xs = [pos[d][0] for d in ids]
    ys = [pos[d][1] for d in ids]
    cx, cy = np.mean(xs), np.mean(ys)
    rx = (max(xs) - min(xs)) / 2 + 0.20
    ry = (max(ys) - min(ys)) / 2 + 0.20
    is_neural = (name == THEMES[0][0])
    ec = NEURAL_RED if is_neural else c
    fc = "#FFE9E6" if is_neural else "#F5F5F5"
    ell = FancyBboxPatch((cx - rx, cy - ry), 2 * rx, 2 * ry,
                         boxstyle="round,pad=0.02,rounding_size=0.12",
                         linewidth=1.3 if is_neural else 0.9,
                         linestyle=(0, (4, 3)) if is_neural else (0, (2, 2)),
                         edgecolor=ec, facecolor=fc, alpha=0.30, zorder=1)
    ax.add_patch(ell)
    theme_label_pos[name] = (cx, cy + ry * 0.62)   # 组标签放椭圆内部偏上

# 边（宽/透明度 ∝ Jaccard）
for u, v, w in G.edges(data="weight"):
    lw = 0.5 + 3.0 * w
    alpha = 0.25 + 0.65 * w
    ax.plot([pos[u][0], pos[v][0]], [pos[u][1], pos[v][1]],
            color="#999999", lw=lw, alpha=alpha, zorder=2)

# 节点（颜色 = -log10 padj，红 = 最显著）
for i, d in enumerate(desc):
    ax.scatter(pos[d][0], pos[d][1], s=counts[i] * scale,
               c=[CMAP_REF(nls[i] / vmax_log)], edgecolors="#333333",
               linewidths=0.6, alpha=0.92, zorder=3)

# 标签：节点 + 组标签一起 adjustText（组标签低 force，尽量留在椭圆内）
import warnings
from adjustText import adjust_text
texts = []
for d in desc:
    texts.append(ax.text(pos[d][0], pos[d][1], DISP.get(d, d), fontsize=6.3,
                         ha="center", va="center", zorder=5,
                         color=NEURAL_RED if theme_of[d] == THEMES[0][0] else "#222222",
                         bbox=dict(facecolor="white", edgecolor="none",
                                   alpha=0.65, pad=0.6)))
for name, (cx, cy) in theme_label_pos.items():
    is_neural = (name == THEMES[0][0])
    col = NEURAL_RED if is_neural else theme_cmap[name]
    texts.append(ax.text(cx, cy, THEME_SHORT[name], fontsize=7.5,
                         ha="center", va="center", fontweight="bold", color=col, zorder=6))
warnings.filterwarnings("ignore",
                        message=".*doesn't support FancyArrowPatch.*")
adjust_text(texts, ax=ax,
            expand=(1.25, 1.35), force_text=(0.45, 0.55),
            force_points=(0.4, 0.4),
            only_move={"text": "xy"},
            arrowprops=dict(arrowstyle="-", color="#BBBBBB", lw=0.5),
            max_iterations=90)

# ── 图例（右下，参考图 panel d 同款三组）────────────────────────────────────
x0, y0 = 1.10, -1.02     # 图例锚点（数据坐标，节点已归一化到 ±1 内）
# 1) 节点大小 = Count
leg_items = []
for lv in [10, 20, 57]:
    lv = float(lv)
    leg_items.append(plt.scatter([], [], s=lv * scale, c="#9E9E9E",
                                 edgecolors="#333333", linewidths=0.6,
                                 label=f"{lv:g}"))
leg1 = ax.legend(handles=leg_items, title="Genes per term (Count)",
                 loc="upper left", bbox_to_anchor=(0.0, 1.0),
                 frameon=False, fontsize=6.3, title_fontsize=6.8,
                 labelspacing=1.0, borderaxespad=0.2)
ax.add_artist(leg1)

# 2) 边宽 = Jaccard
lw_items = []
for jv in [0.15, 0.5, 0.9]:
    lw_items.append(plt.Line2D([], [], color="#999999", lw=0.5 + 3.0 * jv,
                               alpha=0.25 + 0.65 * jv, label=f"{jv:.2f}"))
leg2 = ax.legend(handles=lw_items, title="Jaccard overlap",
                 loc="upper right", bbox_to_anchor=(1.0, 1.0),
                 frameon=False, fontsize=6.3, title_fontsize=6.8,
                 labelspacing=0.8, borderaxespad=0.2)
ax.add_artist(leg2)

# 3) 颜色条（手绘矢量，规避 matplotlib colorbar PDF 栅格化）
cbx = fig.add_axes([0.90, 0.16, 0.012, 0.55])
cbx.set_xlim(0, 1); cbx.set_ylim(0, 1)
N_BAR = 64
for i in range(N_BAR):
    cbx.add_patch(plt.Rectangle((0, i / N_BAR), 1, 1 / N_BAR,
                                color=CMAP_REF(i / (N_BAR - 1)), lw=0))
cbx.set_xticks([])
cbt = np.linspace(0, vmax_log, 5)
cbx.set_yticks(np.linspace(0, 1, 5))
cbx.set_yticklabels([f"{t:.0f}" for t in cbt], fontsize=6)
cbx.tick_params(length=2)
cbx.set_title("-log10(p.adjust)", fontsize=6.5, pad=3)

# 标题（figure 坐标，避免超页宽）
fig.text(0.03, 0.955,
         "Reactome ORA in WT_High vs WT_Low — pathway overlap network "
         "(28 significant terms)\n"
         "node = pathway · size = genes per term · color = -log10(p.adjust) · "
         "edge = gene overlap Jaccard ≥ 0.15\n"
         "red dashed group = Neuronal & synaptic transmission (9/28)",
         ha="left", va="top", fontsize=8.2, linespacing=1.5, color="#111111")

ax.set_xlim(-1.60, 1.60)
ax.set_ylim(-1.25, 1.60)
plt.subplots_adjust(left=0.02, right=0.88, top=0.92, bottom=0.02)

# ── 碰撞扫描 ───────────────────────────────────────────────────────────────
fig.canvas.draw()
rend = fig.canvas.get_renderer()
seen = set()
labels = []
for t in fig.findobj(matplotlib.text.Text):
    if id(t) in seen:
        continue
    seen.add(id(t))
    if t.get_text().strip() and t.get_visible():
        labels.append((t, t.get_window_extent(rend)))
hits = [(a, b) for i, (a, ba) in enumerate(labels)
        for b, bb in labels[i + 1:] if ba.overlaps(bb)]
if hits:
    for a, b in hits:
        print(f"  COLLIDE: {a.get_text()[:30]} vs {b.get_text()[:30]}")
assert not hits, f"collision scan FAILED ({len(hits)} pairs)"
print("collision scan clean", flush=True)

# ── 保存 ───────────────────────────────────────────────────────────────────
fig.set_dpi(300)
fig.canvas.draw()
buf = np.asarray(fig.canvas.buffer_rgba())
png = Image.fromarray(buf).convert("RGB")
png.save(FIG / "e_reactome_network_v1.png", dpi=(300, 300))
with plt.rc_context({"savefig.bbox": None}):
    fig.savefig(FIG / "e_reactome_network_v1.pdf", format="pdf")
plt.close(fig)
print("saved:", FIG / "e_reactome_network_v1.png", flush=True)

print("\nnodes:", n, "| edges(≥0.15):", G.number_of_edges(),
      "| isolates:", [d for d in desc if G.degree(d) == 0], flush=True)
