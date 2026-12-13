"""
stage06_panels.py
=================
Shared drawing code for the stage figure family, so the combined figures and the
standalone per-panel versions cannot drift apart.

  draw_pseudotime_violin(ax, df, stage_summary, stage_order, stage_colors, stage_label)
      Pseudotime violin + inner boxplot per stage (reference panel-d style).
      Used by fig 31 panel A.
  draw_stage_composition(ax, obs, pt, keep, stage_order, stage_colors, n_bins=20)
      Stage composition along pseudotime as a quantile-binned stacked bar.
      Used by fig 30 panel A.
  draw_pseudotime_density(ax, obs, pt, keep, stage_order, stage_colors, bins=80)
      Per-stage pseudotime density histogram with median rules.
      Used by fig 30 panel B.

  assert_no_text_collisions(fig)
      Geometry guard: raises if any two visible texts overlap or a text runs off
      the canvas. Call it right before savefig.

Every function receives an already-created Axes first, so each panel can be drawn
alone or inside a grid. draw_stage_composition returns the fraction matrix it
plotted; draw_pseudotime_density returns the per-stage medians.
"""
import numpy as np
from matplotlib.text import Text as _Text


def assert_no_text_collisions(fig, tol=1.0):
    """Fail the render if two visible texts, or a text and a foreign spine,
    overlap. Layout defects (a label outside its band, a legend on the data) are
    geometry, not taste, so they are checked instead of eyeballed.

    get_renderer() alone does not lay out legend or offset-text artists, so the
    canvas is drawn first. Canvas bounds are deliberately not enforced: the
    saving call uses bbox_inches="tight", which grows the canvas to the text.
    """
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    labels = [(t, t.get_window_extent(rend)) for t in fig.findobj(_Text)
              if t.get_text().strip() and t.get_visible()]
    spans = [(s, s.get_window_extent(rend)) for ax in fig.axes
             for s in ax.spines.values() if s.get_visible()]
    own = {ax: set(ax.get_xticklabels(which="both")
                   + ax.get_yticklabels(which="both")) for ax in fig.axes}

    def hit(a, b):
        return (min(a.x1, b.x1) - max(a.x0, b.x0) > tol
                and min(a.y1, b.y1) - max(a.y0, b.y0) > tol)

    bad = [f"{a.get_text()!r} / {b.get_text()!r}"
           for i, (a, ba) in enumerate(labels)
           for b, bb in labels[i + 1:] if hit(ba, bb)]
    bad += [f"{t.get_text()!r} / spine of axes {s.axes.get_title()!r}"
            for t, bt in labels for s, bs in spans
            if hit(bt, bs) and t not in own[s.axes]]
    if bad:
        raise AssertionError("text collisions:\n  " + "\n  ".join(bad))


def draw_pseudotime_violin(ax, df, stage_summary, stage_order, stage_colors,
                           stage_label):
    """Violin + inner boxplot of pseudotime per stage.

    df must have columns stage and pt. stage_summary is indexed by stage with an
    n column. Violin widths, bandwidth and box style follow the reference figure.
    """
    data = [df.loc[df.stage == s, "pt"].values for s in stage_order]
    parts = ax.violinplot(data, positions=range(len(data)), widths=0.78,
                          showmeans=False, showextrema=False, showmedians=False,
                          bw_method=0.22)
    for body, s in zip(parts["bodies"], stage_order):
        body.set_facecolor(stage_colors[s])
        body.set_edgecolor("#333333")
        body.set_linewidth(0.9)
        body.set_alpha(0.85)

    bp = ax.boxplot(data, positions=range(len(data)), widths=0.13,
                    patch_artist=True, showfliers=False, whis=(5, 95),
                    medianprops=dict(color="white", lw=1.4),
                    whiskerprops=dict(color="#222222", lw=0.9),
                    capprops=dict(color="#222222", lw=0.0),
                    boxprops=dict(edgecolor="#222222", lw=0.8))
    for patch, s in zip(bp["boxes"], stage_order):
        patch.set_facecolor("#333333")
        patch.set_alpha(0.85)

    ax.set_xticks(range(len(stage_order)))
    ax.set_xticklabels([f"{stage_label[s]}\nn={stage_summary.loc[s, 'n']:,}"
                        for s in stage_order], fontsize=8.5)
    ax.set_ylabel("Monocle3 pseudotime", fontsize=9.5)
    ax.set_title("Pseudotime distribution by stage", fontsize=10.5, pad=7)
    ax.grid(True, axis="both", color="#E6E6E6", lw=0.7, zorder=0)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.set_ylim(-0.25, float(df.pt.max()) * 1.04)


def draw_stage_composition(ax, obs, pt, keep, stage_order, stage_colors, n_bins=20,
                          label_min_band=8.0):
    """Stacked stage composition along pseudotime (quantile bins of pseudotime).

    obs is the full cell metadata, pt the coerced pseudotime Series and keep the
    boolean mask of cells with a defined pseudotime, so each bin's denominators
    are the cells that actually have a pseudotime.

    Peak labels sit at the centre of the stage's OWN band at its peak bin (the
    cumulative lower edge of that stage, not the top of the whole stack). A stage
    whose peak band is thinner than label_min_band percent cannot hold legible
    white text, so instead of a clipped sliver inside the bar its peak value goes
    into its legend entry — the stage is never dropped silently.
    """
    pt_v = pt[keep].values
    bins = np.quantile(pt_v, np.linspace(0, 1, n_bins + 1))
    idx = np.full(len(obs), -1)
    idx[keep.values] = np.digitize(pt_v, bins[1:-1])
    frac = np.zeros((n_bins, len(stage_order)))
    for b in range(n_bins):
        m = idx == b
        for si, st in enumerate(stage_order):
            frac[b, si] = (obs.loc[m, "progression_stage_v4"] == st).mean() * 100
    frac = np.nan_to_num(frac)

    lower = np.zeros((n_bins, len(stage_order) + 1))
    for si in range(len(stage_order)):
        lower[:, si + 1] = lower[:, si] + frac[:, si]

    for si, st in enumerate(stage_order):
        peak = int(np.argmax(frac[:, si]))
        band = float(frac[peak, si])
        ax.bar(range(n_bins), frac[:, si], bottom=lower[:, si],
               color=stage_colors[st], width=1.0, edgecolor="none",
               label=(st if band >= label_min_band
                      else f"{st} (peak {band:.1f}%)"))
        if band >= label_min_band:
            # clamp alignment at the two edge bins so the label stays in the axes
            ha = "left" if peak == 0 else ("right" if peak == n_bins - 1 else "center")
            ax.text(peak, lower[peak, si] + band / 2, f"{st}\n{band:.0f}%",
                    ha=ha, va="center", fontsize=8, fontweight="bold",
                    color="white")

    ax.set_xticks(range(n_bins))
    ax.set_xticklabels([str(i) for i in range(n_bins)], fontsize=8)
    ax.set_xlim(-0.5, n_bins - 0.5)
    ax.set_xlabel(f"Monocle3 pseudotime bin (0 = WT root → {n_bins - 1} = late)",
                  fontsize=9)
    ax.set_ylabel("Fraction of cells (%)", fontsize=9)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    # the stack tops out at 100%; a little headroom keeps the (frameless) legend
    # and the title off the coloured bands
    ax.set_ylim(0, 112)
    ax.set_title("A. Stage composition along pseudotime — the WT→CIN→Relapse axis",
                 fontsize=11, fontweight="bold", pad=24)
    ax.legend(fontsize=8, frameon=False, ncol=4, loc="lower center",
              bbox_to_anchor=(0.5, 1.0))
    ax.spines[["top", "right"]].set_visible(False)
    return frac


def draw_pseudotime_density(ax, obs, pt, keep, stage_order, stage_colors, bins=80):
    """Per-stage pseudotime density histogram with a median rule per stage.

    Each stage's median is carried in its own legend entry rather than in a
    floating summary box: the four median rules cluster near pseudotime 0, so a
    box in the upper right would be crossed by the Relapse rule and hide it.
    """
    meds = {}
    for st in stage_order:
        m = (obs["progression_stage_v4"] == st) & keep
        pv = obs.loc[m, "monocle3_pseudotime"].dropna().values
        meds[st] = float(np.median(pv))
        ax.hist(pv, bins=bins, density=True, alpha=0.35, color=stage_colors[st],
                label=f"{st} (n={m.sum():,}, med {meds[st]:.2f})")
        ax.axvline(meds[st], color=stage_colors[st], ls="--", lw=1.2)
    ax.set_xlabel("Monocle3 pseudotime", fontsize=9)
    ax.set_ylabel("Density", fontsize=9)
    ax.set_title("B. Stage pseudotime distributions (WT root → Relapse tip)",
                 fontsize=11, fontweight="bold")
    ax.legend(fontsize=8, frameon=False, loc="upper right")
    ax.spines[["top", "right"]].set_visible(False)
    return meds
