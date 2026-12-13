#!/usr/bin/env python
"""Export every CellChat figure PDF to PNG (Gap #2).

stage04 `outputs/figures/cellchat/` shipped 17 PDFs and zero PNGs.  This script
renders each PDF at a fixed DPI and writes the PNG beside it, so the stage has
both formats like every other stage in the project.

Rendering uses PyMuPDF (`fitz`), which carries its own PDF engine — no
Ghostscript / poppler dependency.  Existing PNGs are regenerated only when
older than their PDF.

Usage:
    S:\\python\\python.exe newAnno/stage04_cell_communication/scripts/export_cellchat_figures_png.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import fitz  # PyMuPDF

DPI = 300
ALPHA = False

PROJECT_ROOT = Path(__file__).resolve().parents[3]
FIG_DIR = PROJECT_ROOT / "newAnno" / "stage04_cell_communication" / "outputs" / "figures" / "cellchat"


def render(pdf: Path) -> Path:
    png = pdf.with_suffix(".png")
    with fitz.open(pdf) as doc:
        page = doc[0]
        pix = page.get_pixmap(dpi=DPI, alpha=ALPHA)
        pix.save(png)
    return png


def main() -> int:
    if not FIG_DIR.is_dir():
        print(f"missing directory: {FIG_DIR}", file=sys.stderr)
        return 1

    pdfs = sorted(FIG_DIR.glob("*.pdf"))
    if not pdfs:
        print(f"no PDFs in {FIG_DIR}", file=sys.stderr)
        return 1

    print(f"{FIG_DIR.relative_to(PROJECT_ROOT)}  ({len(pdfs)} PDFs, {DPI} dpi)")
    failed = 0
    for pdf in pdfs:
        png = pdf.with_suffix(".png")
        if png.exists() and png.stat().st_mtime >= pdf.stat().st_mtime:
            print(f"  [skip] {png.name}")
            continue
        try:
            out = render(pdf)
        except Exception as exc:  # noqa: BLE001 - report and continue
            print(f"  FAIL  {pdf.name}: {exc}", file=sys.stderr)
            failed += 1
            continue
        print(f"  ok    {out.name}  {out.stat().st_size/1024:.0f} KB")

    n_png = len(list(FIG_DIR.glob("*.png")))
    print(f"\nPNG present: {n_png}/{len(pdfs)}; failures: {failed}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
