"""
figure_sc8_network_ridge_v3.py
================================
45f: SC8 网络拟时序 ridge (对应 45e 网络结构)

按 45e 网络层次 + 伪时间中位数排序的 monocle3 ridge plot:
  顶部: inflow SC12 (衰老hub, pt 0.34)
  →    SC8 (中心, pt 0.34)
  →    outflow L1 (SC3/SC14/SC15, pt 0.63-1.79)
  →    outflow L2 (SC11/SC7/SC10, pt 0.80-5.22)
  底部: terminal SC13 (复发终端, pt 9.78)

每个 ridge 用 SC 身份色填充, 行标签标注网络角色
配色: SUB_CLUSTER_COLORS + 角色标注色 (inflow蓝/中心粉/L1红/L2灰/terminal绿)
输出: PNG -> figures/ + stage06; PDF -> stage06
"""
import scanpy as sc
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.lines import Line2D as _L2
from scipy.stats import gaussian_kde
import os
import warnings
warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

H5AD = os.path.join(PROJECT, "stage01_qc_integration", "outputs", "rds", "malignant_subset_v3.h5ad")
FIG = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures")
FIG_TOP = os.path.join(PROJECT, "figures")
os.makedirs(FIG, exist_ok=True); os.makedirs(FIG_TOP, exist_ok=True)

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

SC_FILL = {s: SUB_CLUSTER_COLORS[s] for s in SUB_CLUSTER_ORDER}

# ── network order (45e structure, by role then pt) ──
# rows: top -> bottom (early -> late)
ROWS = [
    ('SC12', 'inflow · senescence hub'),
    ('SC8', 'center · quiescent'),
    ('SC15', 'outflow L1 · early branch'),
    ('SC10', 'outflow L2'),
    ('SC3', 'outflow L1 · main axis'),
    ('SC14', 'outflow L1 · relapse'),
    ('SC11', 'outflow L2'),
    ('SC7', 'outflow L2 · terminal'),
    ('SC13', 'terminal · relapse'),
]
ROLE_COLOR = {
    'inflow': '#4DBBD5', 'center': '#F39B7F', 'L1': '#C0392B',
    'L2': '#5D6D7E', 'terminal': '#27AE60',
}
def role_color(role_str):
    if 'inflow' in role_str:
        return '#4DBBD5'
    if 'center' in role_str:
        return '#F39B7F'
    if 'terminal' in role_str:
        return '#27AE60'
    if 'L1' in role_str:
        return '#C0392B'
    return '#5D6D7E'

def save_fig(fig, name):
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")

print("Loading ...")
malig = sc.read_h5ad(H5AD)
obs = malig.obs

fig, ax = plt.subplots(figsize=(12, 10))

# x limit from all SC8-network pt
all_pt = obs.loc[obs['malig_subcluster'].isin([s for s, _ in ROWS]), 'monocle3_pseudotime'].dropna()
xmax = all_pt.quantile(0.995)

for i, (s, role) in enumerate(ROWS):
    vals = obs.loc[obs['malig_subcluster'] == s, 'monocle3_pseudotime'].dropna().values
    if len(vals) < 10:
        continue
    try:
        kde = gaussian_kde(vals, bw_method=0.12)
        xs = np.linspace(min(0, vals.min() - 0.1), xmax, 200)
        ys = kde(xs)
        ys = ys / ys.max() * 0.85  # normalize to 0.85 row height
        base_y = len(ROWS) - 1 - i  # row 0 at top -> large y
        color = SC_FILL[s]
        # luminance for optional outline
        ax.fill_between(xs, base_y, base_y + ys, color=color, alpha=0.75, zorder=3)
        ax.plot(xs, base_y + ys, color=to_rgba(color, 0.95), lw=0.8, zorder=4)
        # median marker
        med = np.median(vals)
        ax.plot([med, med], [base_y, base_y + ys[np.argmin(np.abs(xs - med))]],
                color='#333333', lw=1.2, ls='--', zorder=5)
        # label on left: SC + role
        rc = role_color(role)
        label_txt = f'{s}  {role}'
        ax.text(-0.02, base_y + 0.42, label_txt, ha='right', va='center',
                fontsize=8, color='#333333', fontweight='bold', transform=ax.transData)
        # median pt value at right
        ax.text(xmax + 0.05, base_y + 0.42, f'med={med:.2f}', ha='left', va='center',
                fontsize=7, color=rc, fontweight='bold')
    except Exception:
        continue

ax.set_ylim(-0.5, len(ROWS) + 0.2)
ax.set_xlim(-0.5, xmax + 2.0)
ax.set_xlabel('Monocle3 pseudotime', fontsize=11)
ax.set_title('SC8 network pseudotime ridges — inflow → quiescent → outflow branches → relapse terminal (V3)\n'
             'rows ordered by network role & pseudotime · dashed = median · colour = SC identity',
             fontsize=12, fontweight='bold')
ax.set_yticks([])
ax.spines[['top', 'right', 'left']].set_visible(False)

# legend (role colours)
role_handles = [
    _L2([0], [0], color='#4DBBD5', lw=3, label='inflow (SC12 senescence)'),
    _L2([0], [0], color='#F39B7F', lw=3, label='center (SC8 quiescent)'),
    _L2([0], [0], color='#C0392B', lw=3, label='outflow L1'),
    _L2([0], [0], color='#5D6D7E', lw=3, label='outflow L2'),
    _L2([0], [0], color='#27AE60', lw=3, label='terminal (relapse)'),
]
ax.legend(handles=role_handles, loc='upper right', fontsize=8, frameon=False,
          title='Network role (med value colour)', title_fontsize=8.5)
save_fig(fig, '45f_sc8_network_pseudotime_ridge_v3')

print("\nDONE")
