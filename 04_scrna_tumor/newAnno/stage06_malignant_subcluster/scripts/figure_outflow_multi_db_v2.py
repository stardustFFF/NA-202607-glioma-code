"""
figure_outflow_multi_db_v2.py
================================
SC8 复发 outflow 群 (SC3/SC14/SC11/SC13) 多数据库 enrichment 单独呈现 — v2 图集版

数据: outputs/enrichment/{DB}/cluster_SC{sc}_{DB}.csv — ORA (Enrichr 服务器端 mouse
      转换, 经 audit 判定正确, 无需重跑; 此处仅将图输出迁移到 enrichment_v2 目录)

规范 (用户指定):
  1. Y 轴排序: 显著性从上到下 = 显著 → 不显著 (最显著在顶部)
  2. 色条: 红 = 显著 (小 p) → 蓝 = 不显著 (大 p), 方向与 Y 轴一致
  3. 标题 = 实际信息 (不含数据库名限定, 如 "SC3 pathway enrichment")
  4. 每 SC × 每数据库单独一张图 (4 SC × 6 DB = 24 张)
  5. p.adjust 渐变: 红 #E25F60 → 紫 #9B7595 → 蓝 #407CB4
  6. 输出: PNG -> newAnno/figures/enrichment_v2/; PNG+PDF -> stage06/outputs/figures/enrichment_v2/

数据库: GOBP, GOCC, GOMF, HALLMARK, KEGG, Reactome
"""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D as _L2
import os
import warnings
warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

ENR = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "enrichment")
FIG_TOP = os.path.join(PROJECT, "figures", "enrichment_v2")
FIG_STAGE = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures", "enrichment_v2")
os.makedirs(FIG_TOP, exist_ok=True)
os.makedirs(FIG_STAGE, exist_ok=True)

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

OUTFLOW_SCS = ['SC3', 'SC14', 'SC11', 'SC13']
DATABASES = ['GOBP', 'GOCC', 'GOMF', 'HALLMARK', 'KEGG', 'Reactome']
SC_FILL = {s: SUB_CLUSTER_COLORS[s] for s in SUB_CLUSTER_ORDER}

# p.adjust gradient: red = significant -> purple -> blue = not significant
p_cmap = LinearSegmentedColormap.from_list('padj', ['#E25F60', '#9B7595', '#407CB4'])

def load_ora(sc, db):
    f = os.path.join(ENR, db, f'cluster_SC{sc}_{db}.csv')
    df = pd.read_csv(f)
    df['Count'] = df['Overlap'].apply(lambda x: int(x.split('/')[0]))
    df['GeneRatio'] = df['Overlap'].apply(lambda x: int(x.split('/')[0]) / int(x.split('/')[1]))
    df['p.adjust'] = df['Adjusted P-value']
    return df

def draw_single(ax, df, title, top_n=12):
    """Single-database ORA dotplot: y sorted significant(top)->non-significant(bottom)."""
    sel = df.nsmallest(top_n, 'p.adjust').copy()
    # sort: most significant at TOP. matplotlib y=0 is at BOTTOM, so we sort
    # ascending p.adjust (row 0 = most significant) then invert the y axis.
    sel = sel.sort_values('p.adjust', ascending=True)
    y = np.arange(len(sel))
    pvals = sel['p.adjust'].values
    p_hi = pvals.max() if len(pvals) else 1e-6
    if p_hi <= 0:
        p_hi = 1e-6
    norm = plt.Normalize(0, p_hi)
    colors = [p_cmap(norm(p)) for p in pvals]
    cnt = sel['Count'].values
    cmin, cmax = cnt.min(), cnt.max()
    if cmax <= cmin:
        cmax = cmin + 1
    sizes = 40 + (cnt - cmin) / (cmax - cmin) * 160
    ax.scatter(sel['GeneRatio'].values, y, s=sizes, c=colors, alpha=0.85,
               edgecolors='#666666', linewidths=0.4, zorder=3)
    ax.invert_yaxis()  # row 0 (most significant) moves to TOP
    ax.set_yticks(y)
    ax.set_yticklabels(sel['Term'].values, fontsize=8)
    ax.set_xlabel('GeneRatio', fontsize=10)
    ax.set_title(title, fontsize=12, fontweight='bold')
    ax.grid(True, axis='both', color='#E5E5E5', lw=0.5, zorder=0)
    ax.spines[['top', 'right']].set_visible(False)
    # note: y already top=significant (row 0 = smallest p.adjust)
    ax.text(0.02, 0.97, 'significant →', transform=ax.transAxes, fontsize=7,
            color='#E25F60', va='top', fontweight='bold')
    ax.text(0.02, 0.03, '→ not significant', transform=ax.transAxes, fontsize=7,
            color='#407CB4', va='bottom', fontweight='bold')
    return sel

def save_both(fig, name):
    """PNG -> figures/enrichment/; PNG+PDF -> stage06 figures/enrichment/"""
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG_STAGE, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")

# ═══════════════════════════════════════════════════════════
# Per-SC × per-database individual dotplots (24 figures)
# ═══════════════════════════════════════════════════════════
print("Generating per-SC per-database enrichment dotplots ...")
for sc in OUTFLOW_SCS:
    for db in DATABASES:
        df = load_ora(sc, db)
        # title: actual info without database-name restriction
        title = f'{sc} · {db} pathway enrichment'
        fig, ax = plt.subplots(figsize=(11, max(6, 12 * 0.55)))
        sel = draw_single(ax, df, title, top_n=12)
        # right-side legend: Count + Adj. P
        all_c = sel['Count'].values
        c_lo, c_mid, c_hi = int(all_c.min()), int(round(all_c.mean())), int(all_c.max())
        count_handles = []
        for cval in [c_lo, c_mid, c_hi]:
            if cval == c_lo and c_hi == c_lo:
                csz = 40
            else:
                csz = 40 + (cval - c_lo) / max(c_hi - c_lo, 1) * 160
            count_handles.append(_L2([0], [0], marker='o', ls='', ms=np.sqrt(csz / np.pi) * 1.6,
                                     mfc='#888888', mec='#666666', label=str(cval)))
        fig.legend(handles=count_handles, loc='upper right', bbox_to_anchor=(0.995, 0.92),
                   fontsize=7.5, ncol=1, frameon=False, title='Count', title_fontsize=8)
        p_hi = sel['p.adjust'].max()
        sm = plt.cm.ScalarMappable(cmap=p_cmap, norm=plt.Normalize(0, p_hi))
        sm.set_array([])
        cax = fig.add_axes([0.905, 0.12, 0.012, 0.30])
        cb = fig.colorbar(sm, cax=cax)
        cb.set_label('Adj. P', fontsize=8, loc='center')
        br = np.linspace(0, p_hi, 5)
        if p_hi < 0.01:
            fmt = '%.4f'
        elif p_hi < 0.1:
            fmt = '%.3f'
        else:
            fmt = '%.2f'
        cb.set_ticks(br)
        cb.set_ticklabels([fmt % b for b in br], fontsize=6.5)
        cb.ax.tick_params(length=2)
        fig.tight_layout(rect=[0, 0, 0.88, 1])
        name = f'{sc}_{db}_enrichment'
        save_both(fig, name)

# ═══════════════════════════════════════════════════════════
# Summary panel: 4 SCs × 6 DBs (grid overview)
# ═══════════════════════════════════════════════════════════
print("Generating summary grid ...")
fig, axes = plt.subplots(4, 6, figsize=(30, 18))
for si, sc in enumerate(OUTFLOW_SCS):
    for di, db in enumerate(DATABASES):
        ax = axes[si, di]
        df = load_ora(sc, db)
        draw_single(ax, df, '', top_n=8)
        if si == 0:
            ax.set_title(db, fontsize=10, fontweight='bold')
        if di == 0:
            ax.set_ylabel(f'{sc}', fontsize=11, fontweight='bold', color=SC_FILL[sc])
        ax.tick_params(labelsize=5.5)
        ax.set_xlabel('')
        if si < 3:
            ax.set_xlabel('')
# row labels
for si, sc in enumerate(OUTFLOW_SCS):
    axes[si, 0].set_ylabel(f'{sc}', fontsize=12, fontweight='bold', color=SC_FILL[sc])
fig.suptitle('SC8 relapse-outflow subclusters — multi-database enrichment overview (ORA, v2 figure set)', fontsize=14, fontweight='bold')
fig.tight_layout(rect=[0, 0, 1, 0.96])
save_both(fig, 'summary_outflow_multidb_v3')

print("\nDONE")
