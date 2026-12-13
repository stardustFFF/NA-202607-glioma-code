# Final figure export and verification (.ai -> A4 PDF)

## What this module does

Export/verification step that turns the 13 Illustrator masters into the
submitted A4 PDFs. The masters themselves are hand-assembled and are not part
of this package, so panel layout is not reproducible from code.

Entry point is `reexport_a4.py`:

```
python reexport_a4.py ALL      # all 13 figures: strip, downsample, verify
python reexport_a4.py Fig3     # a single figure

python verify_a4_installed.py  # package-side integrity check
python audit_a4_raster.py      # per-placement ppi table
python probe_a4_worst.py       # worst-block raster fidelity at 2 mm grid
```

`strip_hidden.py` removes hidden Illustrator guide layers that
`show_pdf_page()` would otherwise reveal; `probe_pagesize.py` and
`probe_a4_summary.py` are the page-geometry and text/vector-invariance probes.

## Files (7)

Paths are relative to this module; `MANIFEST.csv` lists each shipped
file with its size and MD5.

| file | bytes |
|---|---|
| `audit_a4_raster.py` | 2,532 |
| `probe_a4_summary.py` | 1,082 |
| `probe_a4_worst.py` | 2,741 |
| `probe_pagesize.py` | 1,866 |
| `reexport_a4.py` | 14,210 |
| `strip_hidden.py` | 3,875 |
| `verify_a4_installed.py` | 1,931 |
