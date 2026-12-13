# -*- coding: utf-8 -*-
"""Strip Illustrator's HIDDEN layers from a master BEFORE embedding.

Why this exists
---------------
The masters carry one marked-content block per Illustrator layer
(`/OC /MCn BDC ... EMC`) and declare layer visibility in the catalog
`/OCProperties /D /OFF [...]`.  Renders of the .ai honour that, but
`Page.show_pdf_page()` copies the page content and drops `/OCProperties`, so
every hidden layer becomes VISIBLE in the exported PDF.  In ExtFig4 that put the
author's hidden 对齐 (alignment guide) layer into the deliverable as a crimson
dashed rule across the page.

This writes a temporary copy of the master with the OFF layers' blocks removed,
which is then embedded normally.
"""
import re

import fitz


def _off_ocgs(doc):
    kind, val = doc.xref_get_key(doc.pdf_catalog(), "OCProperties")
    if kind != "dict":
        return set()
    m = re.search(r"/OFF\s*\[([^\]]*)\]", val)
    return {int(t) for t in re.findall(r"(\d+)\s+0\s+R", m.group(1))} if m else set()


def _props_map(doc, page):
    """MCn -> OCG xref, from the page's Resources /Properties dictionary."""
    k, v = doc.xref_get_key(page.xref, "Resources")
    if k == "xref":
        res = int(re.search(r"(\d+)\s+0\s+R", v).group(1))
        v = doc.xref_object(res, compressed=True) or ""
    v = v if isinstance(v, str) else str(v)
    p = re.search(r"/Properties\s*<<(.*?)>>", v, re.S)
    body = p.group(1) if p else None
    if body is None:
        p2 = re.search(r"/Properties\s+(\d+)\s+0\s+R", v)
        if not p2:
            return {}
        ob = doc.xref_object(int(p2.group(1)), compressed=True) or ""
        p3 = re.search(r"<<(.*)>>", ob, re.S)
        body = p3.group(1) if p3 else ""
    return {nm: int(xr) for nm, xr in re.findall(r"/(\w+)\s+(\d+)\s+0\s+R", body)}


def _content_xrefs(doc, page):
    kind, val = doc.xref_get_key(page.xref, "Contents")
    if kind == "array":
        return [int(t) for t in re.findall(r"(\d+)\s+0\s+R", val)], True
    if kind == "xref":
        return [int(re.search(r"(\d+)\s+0\s+R", val).group(1))], False
    return [], False


def strip_blocks(text, names):
    """Remove every `/OC /<name> BDC ... EMC` block for names in `names`."""
    removed = 0
    for name in sorted(names):
        pat = re.compile(r"/OC\s*/%s\s+BDC" % re.escape(name))
        while True:
            m = pat.search(text)
            if not m:
                break
            depth, end = 0, None
            for tok in re.finditer(r"/\w+\s+(?:BDC|BMC)|EMC", text[m.start():]):
                if tok.group(0) == "EMC":
                    depth -= 1
                    if depth == 0:
                        end = m.start() + tok.end()
                        break
                else:
                    depth += 1
            if end is None:
                break
            text = text[:m.start()] + " " + text[end:]
            removed += 1
    return text, removed


def make_visible_only(src, dst):
    """Copy `src` to `dst` with hidden-layer content blocks deleted.

    Keeps the document intact (resources, images, fonts, xrefs) so the output
    embeds exactly like the original, minus the hidden layers.
    Returns (blocks_removed, hidden_layer_names).
    """
    doc = fitz.open(src)
    page = doc[0]
    off = _off_ocgs(doc)
    props = _props_map(doc, page)
    hidden = {nm for nm, xr in props.items() if xr in off}
    if not hidden:
        doc.save(dst, garbage=0, deflate=True)
        doc.close()
        return 0, []

    ids, is_array = _content_xrefs(doc, page)
    text = "\n".join((doc.xref_stream(x) or b"").decode("latin-1") for x in ids)
    text, removed = strip_blocks(text, hidden)
    doc.update_stream(ids[0], text.encode("latin-1"))
    for x in ids[1:]:
        doc.update_stream(x, b" ")
    doc.save(dst, garbage=0, deflate=True)
    doc.close()
    return removed, sorted(hidden)
