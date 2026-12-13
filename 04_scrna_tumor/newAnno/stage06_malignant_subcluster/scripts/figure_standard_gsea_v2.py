"""
figure_standard_gsea_v2.py
============================
标准 GSEA 全套作图 v2 (gseapy prerank 结果, 全量重跑后的新版)

数据: enrichment_v2/GSEA_{GOBP,HALLMARK,KEGG,Reactome}/cluster_{label}_GSEA_{DB}.csv
      (v2 方法: 全基因组 wilcoxon 排名 + 鼠源规范化 gmt + 1000 置换, 见 run_gsea_standard_v4.py)

图 (与 v1 同名同布局, 存入 enrichment_v2 目录, 不覆盖旧图):
  42_std_gsea_all_dbs_v3        — 4 数据库 NES 热图 (SC3/SC14/SC11/SC13)
  43_std_gsea_neural_v3         — 标准 GSEA 神经样特征 NES 热图 (对应 40a, 用标准数据)
  每 SC × 每库 NES 条形图 (16 张, _std_gsea 后缀)

配色: NES 红#C65F64/灰#F2F2F2/蓝#4B8BC0 (TwoSlopeNorm), SC 身份色
输出: PNG -> newAnno/figures/enrichment_v2; PNG+PDF -> stage06 figures/enrichment_v2
"""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
from matplotlib.lines import Line2D as _L2
import os
import warnings
warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

ENR = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "enrichment_v2")
FIG_TOP = os.path.join(PROJECT, "figures", "enrichment_v2")
FIG_STAGE = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures", "enrichment_v2")
os.makedirs(FIG_TOP, exist_ok=True); os.makedirs(FIG_STAGE, exist_ok=True)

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

OUTFLOW = ['SC3', 'SC14', 'SC11', 'SC13']
DBS = ['GOBP', 'HALLMARK', 'KEGG', 'Reactome']
SC_FILL = {s: SUB_CLUSTER_COLORS[s] for s in SUB_CLUSTER_ORDER}
nes_cmap = LinearSegmentedColormap.from_list('nes', ['#4B8BC0', '#F2F2F2', '#C65F64'])

def save_both(fig, name):
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG_STAGE, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")

def load_std_gsea(sc, db):
    f = os.path.join(ENR, f'GSEA_{db}', f'cluster_{sc}_GSEA_{db}.csv')
    df = pd.read_csv(f)
    df['NES'] = df['NES'].astype(float)
    df['FDR'] = df['FDR q-val'].astype(float)
    return df

def shorten(term, maxlen=48):
    t = term.split(' (GO:')[0] if ' (GO:' in term else term
    t = t.split(' R-HSA-')[0] if ' R-HSA-' in t else t
    return t if len(t) <= maxlen else t[:maxlen-1] + '…'

# ═══════════════════════════════════════════════════════════
# 42: 4-DB NES heatmap for outflow SCs (standard GSEA)
# ═══════════════════════════════════════════════════════════
print("42 std GSEA all-DB NES heatmap ...")
fig, axes = plt.subplots(2, 2, figsize=(21, 17))
for di, db in enumerate(DBS):
    ax = axes[di // 2, di % 2]
    sub_all = []
    for sc in OUTFLOW:
        d = load_std_gsea(sc, db)
        sub_all.append(d)
    sub = pd.concat(sub_all)
    # top terms by max |NES| among FDR<0.25
    sub_sig = sub[sub['FDR'] < 0.25]
    term_scores = {}
    for t in sub_sig['Term'].unique():
        rows = sub_sig[sub_sig['Term'] == t]
        if (rows['NES'] > 0).any():
            mx = rows['NES'].max()
        else:
            mx = rows['NES'].min()
        term_scores[t] = (abs(mx), mx)
    top_terms = [t for t, _ in sorted(term_scores.items(), key=lambda x: -x[1][0])[:12]]
    mat = np.full((len(top_terms), 4), np.nan)
    for ti, t in enumerate(top_terms):
        for si, sc in enumerate(OUTFLOW):
            row = sub[(sub['Term'] == t) & (sub['Cluster'] == sc)]
            if len(row):
                mat[ti, si] = row.iloc[0]['NES']
    vabs = np.nanmax(np.abs(mat)) if np.isfinite(mat).any() else 1.0
    norm = TwoSlopeNorm(vmin=-vabs, vcenter=0, vmax=vabs)
    im = ax.imshow(mat, cmap=nes_cmap, norm=norm, aspect='auto')
    ax.set_xticks(range(4))
    ax.set_xticklabels(OUTFLOW, fontsize=10)
    for i, sc in enumerate(OUTFLOW):
        ax.get_xticklabels()[i].set_color(SC_FILL[sc])
    ax.set_yticks(range(len(top_terms)))
    ax.set_yticklabels([shorten(t) for t in top_terms], fontsize=7)
    ax.set_title(f'{db} GSEA NES (standard, FDR<0.25)', fontsize=11, fontweight='bold')
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
    cb.set_label('NES', fontsize=8)
    cb.ax.tick_params(length=2)
    ax.grid(False)
fig.suptitle('Standard GSEA (gseapy prerank, 1000 perm) — relapse-outflow subclusters · v2 rerun\n'
             'mouse GMT · full-genome ranking · red = activated · blue = suppressed · SC13 = relapse terminal',
             fontsize=14, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.95])
save_both(fig, '42_std_gsea_all_dbs_v3')

# ═══════════════════════════════════════════════════════════
# 43: neural-feature NES heatmap (standard GSEA GOBP)
# ═══════════════════════════════════════════════════════════
print("43 std GSEA neural NES heatmap ...")
NEURAL_GO = [
    'Nervous System Development (GO:0007399)',
    'Central Nervous System Development (GO:0007417)',
    'Generation Of Neurons (GO:0048699)',
    'Neuron Differentiation (GO:0030182)',
    'Axon Guidance (GO:0007411)',
    'Axonogenesis (GO:0007409)',
    'Neuron Projection Guidance (GO:0097485)',
    'Synapse Organization (GO:0050808)',
    'Modulation Of Chemical Synaptic Transmission (GO:0050804)',
    'Chemical Synaptic Transmission (GO:0007268)',
    'Neuron Projection Development (GO:0031175)',
    'Axon Development (GO:0061564)',
    'Neurogenesis (GO:0022008)',
    'Regulation Of Neuron Projection Development (GO:0010975)',
    'Neuron Projection Morphogenesis (GO:0048812)',
    'Positive Regulation Of Synaptic Transmission (GO:0050806)',
    'Neuron Development (GO:0048666)',
    'Neuron Projection Extension (GO:1990138)',
]
gobp_all = pd.concat([load_std_gsea(sc, 'GOBP') for sc in OUTFLOW])
neural_terms = [t for t in NEURAL_GO if t in gobp_all['Term'].values]
# order by SC13 NES
sc13_nes = {t: gobp_all[(gobp_all['Term'] == t) & (gobp_all['Cluster'] == 'SC13')]['NES'].iloc[0]
            for t in neural_terms
            if len(gobp_all[(gobp_all['Term'] == t) & (gobp_all['Cluster'] == 'SC13')])}
neural_terms.sort(key=lambda t: -sc13_nes.get(t, -99))

mat = np.full((len(neural_terms), 4), np.nan)
for ti, t in enumerate(neural_terms):
    for si, sc in enumerate(OUTFLOW):
        row = gobp_all[(gobp_all['Term'] == t) & (gobp_all['Cluster'] == sc)]
        if len(row):
            mat[ti, si] = row.iloc[0]['NES']
vabs = np.nanmax(np.abs(mat)) if np.isfinite(mat).any() else 1.0
norm = TwoSlopeNorm(vmin=-vabs, vcenter=0, vmax=vabs)

fig, ax = plt.subplots(figsize=(11, max(8, len(neural_terms) * 0.45)))
im = ax.imshow(mat, cmap=nes_cmap, norm=norm, aspect='auto')
ax.set_xticks(range(4))
ax.set_xticklabels(OUTFLOW, fontsize=10)
for i, sc in enumerate(OUTFLOW):
    ax.get_xticklabels()[i].set_color(SC_FILL[sc])
ax.text(3, -0.9, 'relapse terminal', ha='center', fontsize=8, color=SC_FILL['SC13'],
        fontweight='bold', transform=ax.transData)
ax.text(0, -0.9, 'WT-like', ha='center', fontsize=8, color=SC_FILL['SC3'],
        fontweight='bold', transform=ax.transData)
ax.set_yticks(range(len(neural_terms)))
ax.set_yticklabels([t.split(' (GO:')[0].replace('_', ' ') for t in neural_terms], fontsize=8)
ax.set_title('Neural-like features — standard GSEA GOBP NES · v2 rerun\n'
             'gseapy prerank 1000 perm · mouse GMT · red = activated · blue = suppressed',
             fontsize=12, fontweight='bold')
cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02)
cb.set_label('NES', fontsize=9)
cb.ax.tick_params(length=2)
ax.grid(False)
fig.tight_layout()
save_both(fig, '43_std_gsea_neural_v3')

# ═══════════════════════════════════════════════════════════
# per-SC × per-DB NES bar plots (16, _std_gsea suffix — no overwrite)
# ═══════════════════════════════════════════════════════════
print("per-SC per-DB std GSEA bar plots ...")
UP_COLOR = '#C65F64'
DN_COLOR = '#4B8BC0'
for sc in OUTFLOW:
    for db in DBS:
        df = load_std_gsea(sc, db)
        sig = df[df['FDR'] < 0.25].copy()
        up = sig[sig['NES'] > 0].nlargest(10, 'NES')
        dn = sig[sig['NES'] < 0].nsmallest(10, 'NES')
        sel = pd.concat([up, dn]).sort_values('NES', ascending=False)
        if len(sel) == 0:
            sel = df.nlargest(10, 'NES')
        fig, ax = plt.subplots(figsize=(11, max(7, len(sel) * 0.33)))
        y = np.arange(len(sel))
        colors = [UP_COLOR if n > 0 else DN_COLOR for n in sel['NES'].values]
        ax.barh(y, sel['NES'].values, color=colors, alpha=0.85,
                edgecolor='white', linewidth=0.3, height=0.7)
        ax.invert_yaxis()
        ax.set_yticks(y)
        ax.set_yticklabels([shorten(t) for t in sel['Term'].values], fontsize=7)
        ax.set_xlabel('NES', fontsize=9)
        ax.set_title(f'{sc} · {db} GSEA (standard, FDR<0.25)', fontsize=11, fontweight='bold')
        ax.axvline(0, color='#666666', lw=0.8, ls='--')
        ax.spines[['top', 'right']].set_visible(False)
        ax.text(0.98, 0.97, 'activated →', transform=ax.transAxes, fontsize=7,
                color=UP_COLOR, va='top', ha='right', fontweight='bold')
        ax.text(0.02, 0.03, '← suppressed', transform=ax.transAxes, fontsize=7,
                color=DN_COLOR, va='bottom', fontweight='bold')
        for i, (_, r) in enumerate(sel.iterrows()):
            if abs(r['NES']) > np.percentile(np.abs(sel['NES'].values), 70):
                fdr_txt = '<0.001' if r['FDR'] < 0.001 else f'{r["FDR"]:.2g}'
                ax.text(r['NES'] + np.sign(r['NES']) * 0.05, i,
                        f'FDR={fdr_txt}', va='center', fontsize=6, color='#555555')
        fig.tight_layout()
        save_both(fig, f'{sc}_{db}_std_gsea')

print("\nDONE")
