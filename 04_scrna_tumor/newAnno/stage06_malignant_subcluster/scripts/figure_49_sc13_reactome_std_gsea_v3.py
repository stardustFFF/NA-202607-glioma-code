"""
figure_49_sc13_reactome_std_gsea_v3.py
======================================
49: SC13 × Reactome 全库 GSEA 条形图（美化版，沿用旧版 std_gsea 条形样式）

数据: 48 生成的鼠源 Reactome 库 (mouse_Reactome_2022.gmt, 1597 通路)
      SC13 vs rest · gseapy prerank · 1000 置换 · seed 42
样式: 与 figure_standard_gsea_v3.py 的 {sc}_{db}_std_gsea 完全一致 —
      NES 横向条形图, 正红 #C65F64 / 负蓝 #4B8BC0, top-10 up + top-10 down,
      Y 倒置 (最强激活在顶部), 零线虚线, 'activated →'/'← suppressed' 方向标注
差异: ① 完整 1597 通路背景 (非旧版人源库 100 置换)
      ② SC13 无 FDR<0.05 通路 → 按 |NES| 取 top, 每根 bar 标注 FDR,
         FDR<0.25 用 † 标红, 标题如实注明统计结论

输出: PNG -> newAnno/figures/enrichment; PNG+PDF -> stage06 figures/enrichment
"""
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import os
import warnings
warnings.filterwarnings("ignore")

PROJECT = r"D:\wisp-sci\ScMice\newAnno"
exec(open(os.path.join(PROJECT, "analysis", "scripts", "unified_palette.py"),
          encoding="utf-8").read())

ENR = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "enrichment")
FIG_TOP = os.path.join(PROJECT, "figures", "enrichment")
FIG_STAGE = os.path.join(PROJECT, "stage06_malignant_subcluster", "outputs", "figures", "enrichment")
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

UP_COLOR = '#C65F64'    # activated (positive NES) — 与旧版一致
DN_COLOR = '#4B8BC0'    # suppressed (negative NES) — 与旧版一致
TREND_COLOR = '#C0392B'  # † FDR<0.25

def save_both(fig, name):
    fig.savefig(os.path.join(FIG_TOP, f"{name}.png"), dpi=300,
                bbox_inches="tight", facecolor="white", edgecolor="none")
    for ext in ["png", "pdf"]:
        fig.savefig(os.path.join(FIG_STAGE, f"{name}.{ext}"), dpi=300,
                    bbox_inches="tight", facecolor="white", edgecolor="none")
    plt.close(fig)
    print(f"  saved {name}")

def shorten(term, maxlen=85):
    t = term.split(' (GO:')[0] if ' (GO:' in term else term
    t = t.split(' R-HSA-')[0] if ' R-HSA-' in t else t
    return t if len(t) <= maxlen else t[:maxlen-1] + '…'

# ── 数据: 48 的鼠源库 1000 置换全 Reactome 结果 ──
CSV = os.path.join(ENR, 'GSEA_Reactome', 'SC13_full_GSEA_Reactome_mouse.csv')
df = pd.read_csv(CSV)
df['NES'] = df['NES'].astype(float)
df['FDR'] = df['FDR q-val'].astype(float)
print(f'  loaded {len(df)} Reactome pathways (mouse_Reactome_2022, 1000 perm)')
print(f'  FDR<0.05: {(df["FDR"]<0.05).sum()}  FDR<0.25: {(df["FDR"]<0.25).sum()}')

# ── top-5 up + top-5 down by |NES|（SC13 无 FDR<0.05 通路，按 |NES| 取） ──
up = df[df['NES'] > 0].nlargest(5, 'NES')
dn = df[df['NES'] < 0].nsmallest(5, 'NES')
sel = pd.concat([up, dn]).sort_values('NES', ascending=False)
print('  selected: %d up + %d down' % (len(up), len(dn)))

fig, ax = plt.subplots(figsize=(12.5, max(7.5, len(sel) * 0.34)))
y = np.arange(len(sel))
colors = [UP_COLOR if n > 0 else DN_COLOR for n in sel['NES'].values]
ax.barh(y, sel['NES'].values, color=colors, alpha=0.85,
        edgecolor='white', linewidth=0.3, height=0.7)
ax.invert_yaxis()  # 最强激活在顶部（与旧版一致）
ax.set_yticks(y)
ax.set_yticklabels([shorten(t) for t in sel['Term'].values], fontsize=7.5)
ax.set_xlabel('NES', fontsize=10)
ax.set_title('SC13 · Reactome GSEA (standard, mouse Reactome 2022 · 1000 permutations)\n'
             'top 5 up / down by |NES| · no pathway reached FDR < 0.05 · TREND FDR < 0.25',
             fontsize=11.5, fontweight='bold', loc='left')
ax.axvline(0, color='#666666', lw=0.8, ls='--')
ax.spines[['top', 'right']].set_visible(False)
ax.text(0.98, 0.97, 'activated →', transform=ax.transAxes, fontsize=7.5,
        color=UP_COLOR, va='top', ha='right', fontweight='bold')
ax.text(0.02, 0.03, '← suppressed', transform=ax.transAxes, fontsize=7.5,
        color=DN_COLOR, va='bottom', fontweight='bold')

# ── bar 上标注 FDR：<0.25 红 † 加粗；≥0.25 灰色缩写 ──
for i, (_, r) in enumerate(sel.iterrows()):
    fdr = r['FDR']
    sign = np.sign(r['NES'])
    off = 0.06
    if fdr < 0.25:
        ax.text(r['NES'] + sign * off, i, 'TREND FDR=%.3f' % fdr, va='center',
                fontsize=7, color=TREND_COLOR, fontweight='bold')
    else:
        ax.text(r['NES'] + sign * off, i, f'FDR={fdr:.2f}', va='center',
                fontsize=6, color='#777777')

# 衰老相关通路名后缀标记（识别 SENESCEN）
sen_mask = sel['Term'].str.upper().str.contains('SENESCEN', na=False)
if sen_mask.any():
    for i, (_, r) in enumerate(sel[sen_mask].iterrows()):
        pass  # 保持旧版简洁样式，不在名称上加标记

fig.tight_layout()
save_both(fig, 'SC13_Reactome_std_gsea_v3')
print('\nDONE — SC13_Reactome_std_gsea_v3 (bar style, mouse library, 1000 perm)')
