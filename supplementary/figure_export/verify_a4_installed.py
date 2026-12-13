# -*- coding: utf-8 -*-
"""Integrity check of the A4 PDFs now installed in the submission package."""
import hashlib
import os

import fitz

FIG = r"<submission package>\02_Figures"
SHIP = ["ExtendedDataFigure_1", "ExtendedDataFigure_2", "ExtendedDataFigure_3",
        "ExtendedDataFigure_4", "ExtendedDataFigure_5", "ExtendedDataFigure_6",
        "ExtendedDataFigure_7", "Figure_1", "Figure_2", "Figure_3", "Figure_4",
        "Figure_5", "Figure_6"]

fail = 0
total = 0
print("%-34s %9s %6s %12s %7s %7s %6s %s" %
      ("file", "bytes", "pages", "page mm", "words", "paths", "imgs", "eof"))
for s in SHIP:
    p = os.path.join(FIG, s + "_1210.pdf")
    if not os.path.exists(p):
        print("%-34s MISSING" % (s + "_1210.pdf"))
        fail += 1
        continue
    raw = open(p, "rb").read()
    total += len(raw)
    eof = raw.rstrip().endswith(b"%%EOF")
    try:
        d = fitz.open(p)
    except Exception as e:
        print("%-34s OPEN FAILED %s" % (s, e))
        fail += 1
        continue
    pg = d[0]
    mm = "%.1fx%.1f" % (pg.rect.width / 72 * 25.4, pg.rect.height / 72 * 25.4)
    words = len(pg.get_text("words"))
    paths = len(pg.get_drawings()) if s not in ("Figure_3", "ExtendedDataFigure_5") \
        else "skip"
    imgs = len(pg.get_images(full=True))
    bad = []
    if not eof:
        bad.append("no EOF")
    if d.page_count != 1:
        bad.append("%d pages" % d.page_count)
    if words == 0:
        bad.append("no live text")
    if abs(pg.rect.width / 72 * 25.4 - 210) > 0.5 or \
       abs(pg.rect.height / 72 * 25.4 - 297) > 0.5:
        bad.append("not A4")
    print("%-34s %9d %6d %12s %7d %7s %6d %-5s %s"
          % (s + "_1210.pdf", len(raw), d.page_count, mm, words, paths, imgs,
             eof, "OK" if not bad else "FAIL " + ", ".join(bad)))
    if bad:
        fail += 1
    d.close()
print("\n%d file(s), %.1f MiB, %d failure(s)" % (len(SHIP), total / 1048576.0, fail))
