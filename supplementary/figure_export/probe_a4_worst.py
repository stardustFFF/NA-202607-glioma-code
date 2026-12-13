# -*- coding: utf-8 -*-
"""Locate the worst block-diff cells of the A4 export and crop both sides."""
import json
import os

import fitz
import numpy as np
from PIL import Image

LOG = r"D:\wisp-sci\Workspace\NA-1130-build\_figs_pdf_a4\_log"
OUT = r"D:\wisp-sci\Workspace\NA-1130-build\_figs_pdf_a4\_stage"
SRCDIR = r"F:\华为云盘\汇报\组图\20261130改"
STEM = {"ExtFig3": "Extended figure3-1130", "Fig4": "figure4TimeBioinfor 1130"}
SHIP = {"ExtFig3": "ExtendedDataFigure_3", "Fig4": "Figure_4"}
DPI = 100.0
SS = 4
MM = 2.0


def render(page, clip, z):
    pix = page.get_pixmap(matrix=fitz.Matrix(z, z), clip=clip, alpha=False,
                          colorspace=fitz.csRGB)
    return np.frombuffer(pix.samples, dtype=np.uint8).reshape(
        pix.height, pix.width, pix.n)[:, :, :3]


def downbox(A, f):
    h, w = (A.shape[0] // f) * f, (A.shape[1] // f) * f
    a = A[:h, :w].astype(np.float32)
    return a.reshape(h // f, f, w // f, f, 3).mean(axis=(1, 3))


for tag in ("ExtFig3", "Fig4"):
    r = json.load(open(os.path.join(LOG, tag + ".json"), encoding="utf-8"))
    src = fitz.open(os.path.join(SRCDIR, STEM[tag] + ".ai"))
    dst = fitz.open(os.path.join(OUT, SHIP[tag] + "_1210_a4.pdf"))
    z = DPI / 72.0 * SS
    ref = downbox(render(src[0], src[0].rect, z), SS)
    got = downbox(render(dst[0], dst[0].rect, z), SS)
    h = min(ref.shape[0], got.shape[0])
    w = min(ref.shape[1], got.shape[1])
    ref, got = ref[:h, :w], got[:h, :w]
    n = max(6, int(round(MM / 25.4 * DPI)))
    hh, ww = h // n * n, w // n * n
    a = ref[:hh, :ww].reshape(hh // n, n, ww // n, n, 3).mean(axis=(1, 3))
    b = got[:hh, :ww].reshape(hh // n, n, ww // n, n, 3).mean(axis=(1, 3))
    d = np.abs(a - b).mean(axis=2)
    order = np.dstack(np.unravel_index(np.argsort(d.ravel())[::-1][:6],
                                       d.shape))[0]
    print("==", tag, "grid", d.shape, "mean %.3f" % d.mean())
    for (by, bx) in order:
        mmx = bx * MM
        mmy = by * MM
        print("   block (%d,%d) at %.0f,%.0f mm  diff %.2f"
              % (bx, by, mmx, mmy, d[by, bx]))
    # crop the worst cell, +-6 mm, at 300 dpi, both sides side by side
    by, bx = order[0]
    cx, cy = (bx + 0.5) * MM / 25.4 * 72, (by + 0.5) * MM / 25.4 * 72
    half = 9.0 / 25.4 * 72
    clip = fitz.Rect(cx - half, cy - half, cx + half, cy + half)
    zz = 300.0 / 72.0
    A = Image.fromarray(render(src[0], clip, zz))
    B = Image.fromarray(render(dst[0], clip, zz))
    can = Image.new("RGB", (A.width * 2 + 12, A.height), (255, 255, 255))
    can.paste(A, (0, 0))
    can.paste(B, (A.width + 12, 0))
    p = os.path.join(OUT, "worstcell_%s.png" % tag)
    can.save(p)
    print("   wrote", p, can.size)
    src.close()
    dst.close()
