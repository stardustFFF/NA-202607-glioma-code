# -*- coding: utf-8 -*-
"""Audit every raster placement in the A4 outputs against 300 dpi at print size.

Uses the pixel-area method, sqrt(px_area / placed_area): get_image_info()'s
transform bbox is unreliable for rotated placements, which is what produced the
withdrawn "6 photos under 300 ppi" list earlier in this project.
"""
import math
import os

import fitz

STAGE = r"D:\wisp-sci\Workspace\NA-1130-build\_figs_pdf_a4\_stage"
SHIP = ["ExtendedDataFigure_1", "ExtendedDataFigure_2", "ExtendedDataFigure_3",
        "ExtendedDataFigure_4", "ExtendedDataFigure_5", "ExtendedDataFigure_6",
        "ExtendedDataFigure_7", "Figure_1", "Figure_2", "Figure_3",
        "Figure_4", "Figure_5", "Figure_6"]

print("Raster placements in the A4 deliverables, measured by pixel area")
print("(a raster is a photo only if it is not a thin strip)\n")

grand = []
for ship in SHIP:
    p = os.path.join(STAGE, ship + "_1210_a4.pdf")
    d = fitz.open(p)
    pg = d[0]
    rows = []
    for info in pg.get_image_info(xrefs=True):
        t = info.get("transform")
        if not t:
            continue
        wpt = math.hypot(t[0], t[1])
        hpt = math.hypot(t[2], t[3])
        if wpt <= 1 or hpt <= 1:
            continue
        iw, ih = info["width"], info["height"]
        ppi = math.sqrt((iw * ih) / ((wpt / 72.0) * (hpt / 72.0)))
        rows.append(dict(xref=info.get("xref"), px=(iw, ih),
                         mm=(wpt / 72 * 25.4, hpt / 72 * 25.4),
                         ppi=ppi, area_mm2=wpt / 72 * 25.4 * (hpt / 72 * 25.4),
                         aspect=max(iw, ih) / max(1, min(iw, ih))))
    rows.sort(key=lambda r: r["ppi"])
    low = [r for r in rows if r["ppi"] < 299.5]
    # a photo occupies real area; hairlines and thin strips do not
    photo = [r for r in low if r["aspect"] <= 3.0 and min(r["px"]) >= 24
             and r["area_mm2"] >= 4.0]
    print("%-22s placements %3d | under300 %3d | photo under300 %2d | min %s"
          % (ship, len(rows), len(low), len(photo),
             ("%.1f" % min(r["ppi"] for r in rows)) if rows else "-"))
    for r in photo:
        print("      xref %-5s %4dx%-4d px @ %6.2f x %6.2f mm  %6.1f ppi"
              % (r["xref"], r["px"][0], r["px"][1], r["mm"][0], r["mm"][1], r["ppi"]))
        grand.append((ship, r))
    d.close()

print("\n--- photo placements under 300 ppi: %d ---" % len(grand))
for ship, r in grand:
    print("%-22s %6.1f ppi   %4dx%-4d px @ %6.2f x %6.2f mm"
          % (ship, r["ppi"], r["px"][0], r["px"][1], r["mm"][0], r["mm"][1]))
