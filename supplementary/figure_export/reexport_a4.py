# -*- coding: utf-8 -*-
"""Export the 13 figure masters as PDF at their own A4 canvas, uncropped.

Policy
  page = the master's own page box, unchanged (210.00 x 297.00 mm)
  no crop, no rescale: nothing is added or removed at the page edges
  rasters: downsampled only if a placement sits above 320 ppi, never upsampled

The two defects fixed in the 180 mm build are kept:
  * hidden Illustrator OCG layers are stripped before embedding, because
    show_pdf_page() drops /OCProperties and hidden guides would show up;
  * placements carrying an /SMask are re-embedded as PNG so alpha survives
    (replace_image() with a JPEG silently discards the mask).

Usage:  python reexport_a4.py ALL
        python reexport_a4.py Fig3 ExtFig4
"""
import io
import json
import math
import os
import sys
import time

import fitz
import numpy as np
from PIL import Image

SRCDIR = r"F:\华为云盘\汇报\组图\20261130改"
OUTDIR = r"D:\wisp-sci\Workspace\NA-1130-build\_figs_pdf_a4"
LOGDIR = os.path.join(OUTDIR, "_log")
STAGE = os.path.join(OUTDIR, "_stage")
for d in (LOGDIR, STAGE):
    os.makedirs(d, exist_ok=True)

FIGS = [
    ("ExtFig2", "Extended figure2-OS in 1130", "ExtendedDataFigure_2"),
    ("ExtFig6", "Extended figure6 -1130", "ExtendedDataFigure_6"),
    ("ExtFig3", "Extended figure3-1130", "ExtendedDataFigure_3"),
    ("ExtFig1", "Extended figure1-1130", "ExtendedDataFigure_1"),
    ("ExtFig7", "Extended figure7 -1130", "ExtendedDataFigure_7"),
    ("ExtFig5", "Extended figure5 -1130", "ExtendedDataFigure_5"),
    ("ExtFig4", "Extended figure4-1130", "ExtendedDataFigure_4"),
    ("Fig4", "figure4TimeBioinfor 1130", "Figure_4"),
    ("Fig6", "Figure6 1130", "Figure_6"),
    ("Fig5", "Figure5 -1130", "Figure_5"),
    ("Fig2", "figure2-1130", "Figure_2"),
    ("Fig1", "figure1-1130", "Figure_1"),
    ("Fig3", "figure3 sene 1130", "Figure_3"),
]

TARGET_PPI = 320.0
SLIVER_ASPECT = 3.0
JPEG_Q = 95
BLOCK_MM = 2.0
PRINT_DPI = 100.0
SS = 4
BLOCK_MEAN_MAX = 6.0
BLOCK_MAX_MAX = 60.0
A4_MM = (210.0, 297.0)
A4_TOL_MM = 0.6


def render(page, clip, z):
    pix = page.get_pixmap(matrix=fitz.Matrix(z, z), clip=clip, alpha=False,
                          colorspace=fitz.csRGB)
    return np.frombuffer(pix.samples, dtype=np.uint8).reshape(
        pix.height, pix.width, pix.n)[:, :, :3]


def downbox(A, f):
    h, w = (A.shape[0] // f) * f, (A.shape[1] // f) * f
    a = A[:h, :w].astype(np.float32)
    return a.reshape(h // f, f, w // f, f, 3).mean(axis=(1, 3))


def block_metric(ref, got, mm, dpi):
    n = max(6, int(round(mm / 25.4 * dpi)))
    h = min(ref.shape[0], got.shape[0]) // n * n
    w = min(ref.shape[1], got.shape[1]) // n * n
    a = ref[:h, :w].reshape(h // n, n, w // n, n, 3).mean(axis=(1, 3))
    b = got[:h, :w].reshape(h // n, n, w // n, n, 3).mean(axis=(1, 3))
    d = np.abs(a - b).mean(axis=2)
    return float(d.mean()), float(d.max()), [int(v) for v in
                                             np.unravel_index(d.argmax(), d.shape)]


def _as_rgba(doc, xref, pix):
    """Colour bytes + separate SMask -> a single RGBA PIL image."""
    im = Image.open(io.BytesIO(doc.extract_image(xref)["image"])).convert("RGB")
    sm = doc.xref_get_key(xref, "SMask")
    if sm[0] == "xref":
        mx = int(sm[1].split()[0])
        m = doc.extract_image(mx)
        mask = Image.open(io.BytesIO(m["image"])).convert("L")
        if mask.size != im.size:
            mask = mask.resize(im.size, Image.LANCZOS)
        im = im.convert("RGBA")
        im.putalpha(mask)
    elif pix.alpha:
        im = Image.frombytes("RGBA", (pix.width, pix.height),
                             pix.samples).convert("RGBA")
    return im


def rasters(page):
    """One record per placed raster, ranked by the rotation-invariant area ppi."""
    out = []
    for info in page.get_image_info(xrefs=True):
        t = info.get("transform")
        if not t:
            continue
        wpt, hpt = math.hypot(t[0], t[1]), math.hypot(t[2], t[3])
        if wpt <= 1 or hpt <= 1:
            continue
        iw, ih = info["width"], info["height"]
        area = abs(t[0] * t[3] - t[1] * t[2])
        out.append(dict(
            xref=info.get("xref"), px=[iw, ih],
            mm=[round(wpt / 72 * 25.4, 2), round(hpt / 72 * 25.4, 2)],
            aspect=round(max(iw, ih) / max(1, min(iw, ih)), 1),
            ppi=round(min(iw * 72.0 / wpt, ih * 72.0 / hpt), 1),
            ppi_area=round(math.sqrt(iw * ih / area) * 72.0, 1) if area else None,
            photo=max(iw, ih) / max(1, min(iw, ih)) <= SLIVER_ASPECT))
    out.sort(key=lambda r: (r["ppi_area"] is None, r["ppi_area"]))
    return out


def min_span(page):
    sz = []
    for b in page.get_text("dict")["blocks"]:
        for l in b.get("lines", []):
            for s in l.get("spans", []):
                if s["text"].strip():
                    sz.append(round(s["size"], 3))
    sz.sort()
    return sz


def do_fig(tag, stem, ship):
    t0 = time.time()

    def L(m):
        print("[%s %6.1fs] %s" % (tag, time.time() - t0, m), flush=True)

    ai = os.path.join(SRCDIR, stem + ".ai")
    row = dict(tag=tag, ship=ship, ai=os.path.basename(ai), ok=False,
               policy="A4 canvas, no crop, no rescale")
    L("open %.1f MiB" % (os.path.getsize(ai) / 1048576.0))

    # ---- hidden Illustrator layers --------------------------------------
    ai_src = ai
    try:
        from strip_hidden import make_visible_only
        stripped = os.path.join(STAGE, "_visible_" + stem.replace(" ", "_")
                                + ".pdf")
        n_rm, hid = make_visible_only(ai, stripped)
        if n_rm:
            ai_src = stripped
            row.update(hidden_layers=hid, blocks_removed=n_rm)
            L("stripped %d block(s) of hidden layer(s) %s" % (n_rm, hid))
        else:
            row.update(hidden_layers=[], blocks_removed=0)
    except Exception as e:
        row.update(layer_strip_error=str(e))
        L("WARNING layer strip failed: %s" % e)

    doc = fitz.open(ai_src)
    pg = doc[0]
    page_rect = fitz.Rect(pg.rect)
    pg_mm = (round(page_rect.width / 72 * 25.4, 2),
             round(page_rect.height / 72 * 25.4, 2))
    row["page_mm"] = list(pg_mm)
    L("page %.2f x %.2f mm (no crop, no rescale)" % pg_mm)
    if (abs(pg_mm[0] - A4_MM[0]) > A4_TOL_MM
            or abs(pg_mm[1] - A4_MM[1]) > A4_TOL_MM):
        L("NOTE page is not A4: %.2f x %.2f mm -- kept as drawn" % pg_mm)

    # ---- copy + downsample ---------------------------------------------
    work = fitz.open()
    work.insert_pdf(doc, from_page=0, to_page=0)
    w = work[0]
    aim = TARGET_PPI
    src_r = rasters(w)
    row["raster_in"] = src_r
    row["placed_in"] = len(src_r)
    L("placed rasters %d ; native min-area ppi %s ; aim %.0f"
      % (len(src_r), src_r[0]["ppi_area"] if src_r else "n/a", aim))

    shrunk = kept = failed = flat = alpha_kept = 0
    groups = {}
    for info in w.get_image_info(xrefs=True):
        t = info.get("transform")
        xref = info.get("xref", 0)
        if not t or not xref:
            continue
        wpt, hpt = math.hypot(t[0], t[1]), math.hypot(t[2], t[3])
        if wpt <= 1 or hpt <= 1 or info["width"] < 4 or info["height"] < 4:
            continue
        area = abs(t[0] * t[3] - t[1] * t[2])
        if not area:
            continue
        ppi = math.sqrt(info["width"] * info["height"] / area) * 72.0
        g = groups.setdefault(xref, {"ppi": ppi, "n": 0})
        g["n"] += 1
        g["ppi"] = min(g["ppi"], ppi)

    for xref, g in groups.items():
        ppi = g["ppi"]
        if ppi <= aim * 1.02:
            kept += 1
            continue
        try:
            src = work.extract_image(xref)
            pix = fitz.Pixmap(src["image"])
            masked = work.xref_get_key(xref, "SMask")[0] == "xref" or pix.alpha
            f = aim / ppi
            if masked:
                rgba = _as_rgba(work, xref, pix)
                nw = max(2, int(round(rgba.width * f)))
                nh = max(2, int(round(rgba.height * f)))
                if nw >= rgba.width and nh >= rgba.height:
                    kept += 1
                    continue
                small = rgba.resize((nw, nh), Image.LANCZOS)
                arr = np.asarray(small.getchannel("A"))
                if (arr >= 254).mean() > 0.99:
                    small = small.convert("RGB")
                    b = io.BytesIO()
                    small.save(b, "JPEG", quality=JPEG_Q, optimize=True)
                    flat += 1
                else:
                    b = io.BytesIO()
                    small.save(b, "PNG", optimize=False)
                    alpha_kept += 1
                buf = b.getvalue()
            else:
                if pix.colorspace not in (fitz.csRGB, fitz.csGRAY):
                    pix = fitz.Pixmap(fitz.csRGB, pix)
                nw = max(2, int(round(pix.width * f)))
                nh = max(2, int(round(pix.height * f)))
                if nw >= pix.width and nh >= pix.height:
                    kept += 1
                    continue
                new = fitz.Pixmap(pix, nw, nh, None)
                buf = new.tobytes("jpeg", jpg_quality=JPEG_Q)
            w.replace_image(xref, stream=buf)
            shrunk += 1
        except Exception as e:
            L("   xref %d downsample failed: %s" % (xref, e))
            failed += 1
    L("rasters: %d distinct xrefs, downsampled %d (%d kept alpha, %d flattened "
      "opaque, %d JPEG), kept %d, failed %d"
      % (len(groups), shrunk, alpha_kept, flat, shrunk - alpha_kept - flat,
         kept, failed))
    row.update(shrunk=shrunk, kept=kept, rsmp_failed=failed,
               alpha_kept=alpha_kept, alpha_flat=flat)

    # ---- deliverable: same page box, same clip --------------------------
    out = fitz.open()
    page = out.new_page(width=page_rect.width, height=page_rect.height)
    page.show_pdf_page(fitz.Rect(0, 0, page_rect.width, page_rect.height),
                       work, 0, clip=page_rect)
    out.set_metadata({"title": ship.replace("_", " "),
                      "producer": "wisp-science"})
    tmp = os.path.join(STAGE, ship + "_1210_a4.pdf")
    out.save(tmp, garbage=4, deflate=True)
    out.close()
    work.close()
    L("saved %.2f MiB" % (os.path.getsize(tmp) / 1e6))

    # ---- verify ---------------------------------------------------------
    chk = fitz.open(tmp)
    p = chk[0]
    out_r = rasters(p)
    row["raster_out"] = out_r
    row["placed_out"] = len(out_r)
    row["ppi_out_min"] = out_r[0]["ppi_area"] if out_r else None
    row["ppi_out_med"] = out_r[len(out_r) // 2]["ppi_area"] if out_r else None
    low = [r for r in out_r if r["ppi_area"] < 299.5]
    row["below300"] = len(low)
    row["below300_photo"] = [r for r in low if r["photo"]]
    row["below300_sliver"] = [r for r in low if not r["photo"]]
    row["page_out_mm"] = [round(p.rect.width / 72 * 25.4, 2),
                          round(p.rect.height / 72 * 25.4, 2)]
    row["bytes"] = os.path.getsize(tmp)
    row["md5"] = __import__("hashlib").md5(
        open(tmp, "rb").read()).hexdigest().upper()

    wa, wd = len(pg.get_text("words")), len(p.get_text("words"))
    da, dd = len(pg.get_drawings()), len(p.get_drawings())
    sz = min_span(p)
    row.update(words_ai=wa, words_out=wd, draws_ai=da, draws_out=dd,
               min_span_pt=sz[0] if sz else None,
               spans_lt5=sum(1 for v in sz if v < 4.999), spans=len(sz))
    L("words %d -> %d ; paths %d -> %d ; min type %.2f pt ; %d/%d spans < 5 pt"
      % (wa, wd, da, dd, sz[0] if sz else 0, row["spans_lt5"], len(sz)))
    if low:
        L("rasters below 300 ppi: %d (photographic %d, hairline %d)"
          % (len(low), len(row["below300_photo"]), len(row["below300_sliver"])))

    # Same physical size on both sides, so this is a straight comparison.
    z = PRINT_DPI / 72.0 * SS
    ref = downbox(render(pg, page_rect, z), SS)
    got = downbox(render(p, p.rect, z), SS)
    bm, bx, bpos = block_metric(ref, got, BLOCK_MM, PRINT_DPI)
    row.update(block_mean=round(bm, 2), block_max=round(bx, 2), block_at=bpos,
               grid=[int(ref.shape[1]), int(ref.shape[0])])
    L("print-size block diff (%.0f mm cells): mean %.2f  max %.2f at %s"
      % (BLOCK_MM, bm, bx, bpos))

    chk.close()
    doc.close()

    page_ok = (abs(row["page_out_mm"][0] - pg_mm[0]) < 0.05
               and abs(row["page_out_mm"][1] - pg_mm[1]) < 0.05)
    row["ok"] = bool(page_ok and wd == wa and dd == da
                     and row["placed_out"] == row["placed_in"]
                     and row["rsmp_failed"] == 0 and bm < BLOCK_MEAN_MAX
                     and bx < BLOCK_MAX_MAX and not row["below300_photo"])
    L("VERDICT %s" % ("PASS" if row["ok"] else "CHECK"))
    with open(os.path.join(LOGDIR, tag + ".json"), "w", encoding="utf-8") as f:
        json.dump(row, f, ensure_ascii=False, indent=1)
    return row


def main():
    want = [a for a in sys.argv[1:]]
    sel = FIGS if (not want or want[0].upper() == "ALL") else [
        f for f in FIGS if f[0] in want]
    rows = []
    for tag, stem, ship in sel:
        try:
            rows.append(do_fig(tag, stem, ship))
        except Exception as e:
            import traceback
            traceback.print_exc()
            rows.append(dict(tag=tag, ship=ship, ok=False, error=str(e)))
    print("")
    hdr = ("%-8s %-22s %-13s %6s %5s %6s %6s %5s %7s"
           % ("tag", "figure", "page mm", "ppiMin", "<300", "blkMea", "blkMax",
              "<5pt", "MB"))
    print(hdr)
    print("-" * len(hdr))
    for r in rows:
        pmm = "x".join(str(v) for v in r.get("page_out_mm", [])) or "-"
        print("%-8s %-22s %-13s %6s %5s %6s %6s %5s %7s  %s"
              % (r["tag"], r.get("ship", "?"), pmm, r.get("ppi_out_min", "-"),
                 r.get("below300", "-"), r.get("block_mean", "-"),
                 r.get("block_max", "-"), r.get("spans_lt5", "-"),
                 round(r.get("bytes", 0) / 1e6, 2),
                 "PASS" if r["ok"] else "CHECK"))
    with open(os.path.join(LOGDIR, "_summary.json"), "w", encoding="utf-8") as f:
        json.dump(rows, f, ensure_ascii=False, indent=1)
    print("\nlog dir %s" % LOGDIR)


if __name__ == "__main__":
    main()
