# -*- coding: utf-8 -*-
"""Probe the true page geometry of every .ai master (and its PDF-compat page)."""
import os
import fitz
import numpy as np

SRCDIR = r"F:\华为云盘\汇报\组图\20261130改"
FIGS = [
    ("ExtFig2", "Extended figure2-OS in 1130"),
    ("ExtFig6", "Extended figure6 -1130"),
    ("ExtFig3", "Extended figure3-1130"),
    ("ExtFig1", "Extended figure1-1130"),
    ("ExtFig7", "Extended figure7 -1130"),
    ("ExtFig5", "Extended figure5 -1130"),
    ("ExtFig4", "Extended figure4-1130"),
    ("Fig4", "figure4TimeBioinfor 1130"),
    ("Fig6", "Figure6 1130"),
    ("Fig5", "Figure5 -1130"),
    ("Fig2", "figure2-1130"),
    ("Fig1", "figure1-1130"),
    ("Fig3", "figure3 sene 1130"),
]

print("%-8s %10s %10s %8s %10s %10s %8s" %
      ("tag", "pageW_mm", "pageH_mm", "A4?", "inkW_mm", "inkH_mm", "ink%W"))
for tag, stem in FIGS:
    ai = os.path.join(SRCDIR, stem + ".ai")
    try:
        d = fitz.open(ai)
        p = d[0]
        pw, ph = p.rect.width / 72 * 25.4, p.rect.height / 72 * 25.4
        k = 100.0 / 72.0
        pix = p.get_pixmap(matrix=fitz.Matrix(k, k), alpha=False,
                           colorspace=fitz.csRGB)
        a = np.frombuffer(pix.samples, dtype=np.uint8).reshape(
            pix.height, pix.width, pix.n)[:, :, :3]
        ys, xs = np.where(a.min(axis=2) < 250)
        if len(xs):
            iw = (xs.max() + 1 - xs.min()) / k / 72 * 25.4
            ih = (ys.max() + 1 - ys.min()) / k / 72 * 25.4
        else:
            iw = ih = 0.0
        a4 = "Y" if (abs(pw - 210) < 1.5 and abs(ph - 297) < 1.5) else \
             ("Y-land" if (abs(pw - 297) < 1.5 and abs(ph - 210) < 1.5) else "-")
        print("%-8s %10.2f %10.2f %8s %10.2f %10.2f %8.1f"
              % (tag, pw, ph, a4, iw, ih, 100.0 * iw / pw))
        d.close()
    except Exception as e:
        print("%-8s ERROR %s" % (tag, e))
