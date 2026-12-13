import json
import os

LOG = r"D:\wisp-sci\Workspace\NA-1130-build\_figs_pdf_a4\_log"
rows = json.load(open(os.path.join(LOG, "_summary.json"), encoding="utf-8"))
print("%-22s %-9s %-6s %-7s %-6s %-6s %-5s %-5s" %
      ("figure", "page_mm", "hidden", "blocks", "alpha", "flat", "words", "paths"))
for r in rows:
    hid = r.get("hidden_layers", [])
    print("%-22s %-9s %-6s %-7s %-6s %-6s %-5s %-5s %s" %
          (r.get("ship", "?"),
           "x".join(str(v) for v in r.get("page_out_mm", [])),
           len(hid) if hid else 0, r.get("blocks_removed", 0),
           r.get("alpha_kept", 0), r.get("alpha_flat", 0),
           "%d/%d" % (r.get("words_out", 0), r.get("words_ai", 0)),
           "%d/%d" % (r.get("draws_out", 0), r.get("draws_ai", 0)),
           "OK" if r["ok"] else "CHECK"))
print()
print("hidden layers found:", {r.get("tag"): r.get("hidden_layers") for r in rows
                               if r.get("hidden_layers")})
print("strip errors:", [r.get("layer_strip_error") for r in rows
                        if r.get("layer_strip_error")] or "none")
