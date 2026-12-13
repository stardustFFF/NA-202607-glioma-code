#!/usr/bin/env python
"""00 — Download the cisTarget reference databases required by SCENIC step 2.

Scope: mm10 / refseq_r80.  Two families are fetched because the two SCENIC
implementations disagree about file orientation:

  R / RcisTarget  (the path used here, scripts 03-04)
    * `mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather`
      ranking database, genes as rows - what `importRankings(colType="gene")` expects
    * `motifs-v9-nr.mgi-m0.001-o0.0.tbl`   motif -> TF annotation (v9 collections)

  pySCENIC / ctx  (fetched for completeness, NOT used by the R scripts)
    * `mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.{rankings,scores}.feather`
      same content transposed (motifs as rows, gene names as columns)
    * `motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl`

  shared
    * `allTFs_mm.txt`   the mm TF panel fed to GRNBoost2 (step 1)

ctxcore/pySCENIC is not installed in this environment, so the R files are the
ones the pipeline consumes; the v10 pair is kept so the ctx route stays possible
without a second download.

Why this script downloads in parallel
-------------------------------------
resources.aertslab.org throttles hard *per connection*: measured from this host,
one sequential connection to the ranking feather sustained ~0.02 MB/s, while 32
concurrent ranged connections sustained ~1.34 MB/s (8 -> 0.54, 16 -> 0.72,
32 -> 1.34, 64 -> timeouts).  Each file is therefore fetched as N ranged chunks
by a thread pool, written straight into a preallocated `<name>.part` file, and
the part file is atomically renamed into place only after its size matches the
server's Content-Length.

Two safety properties matter here.  (1) An earlier version of this script was
launched twice concurrently; both instances opened the same destination in
append mode, interleaved their writes, and produced a 275,114,756-byte ranking
file where 237,172,098 bytes were expected - a valid-looking feather with the
wrong length that only the size check caught.  A lock file now makes a second
concurrent instance fail fast.  (2) Partial data never lands on a final path,
so a crashed run cannot leave a plausible-looking reference behind.

Output, all under newAnno/stage08_grn/ref/cistarget/:
    mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.rankings.feather
    mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.scores.feather
    motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl
    allTFs_mm.txt
    SOURCES.txt

Usage:
    S:\\python\\python.exe newAnno/stage08_grn/scripts/00_download_cistarget_dbs.py [--connections 32]
"""

from __future__ import annotations

import argparse
import http.client
import os
import sys
import threading
import time
import urllib.error
import urllib.request
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[3]
OUT_DIR = PROJECT_ROOT / "newAnno" / "stage08_grn" / "ref" / "cistarget"

BASE = "https://resources.aertslab.org/cistarget"
DB_REL = "databases/mus_musculus/mm10/refseq_r80/mc_v10_clust/gene_based"
DB_STEM = "mm10_10kbp_up_10kbp_down_full_tx_v10_clust"
# The R/RcisTarget path needs the *gene-based mc9nr* DB: RcisTarget's
# importRankings(colType="gene") requires genes as rows, which is the orientation of
# the mc9nr TSS file, not of the v10 genes_vs_motifs file (motifs as rows, gene names
# as columns) that pySCENIC's ctx step consumes.
R_DB_REL = "databases/mus_musculus/mm10/refseq_r80/mc9nr/gene_based"
R_DB_STEM = "mm10__refseq-r80__10kb_up_and_down_tss.mc9nr"

FILES = [
    (f"{BASE}/{R_DB_REL}/{R_DB_STEM}.genes_vs_motifs.rankings.feather",
     f"{R_DB_STEM}.genes_vs_motifs.rankings.feather"),
    (f"{BASE}/motif2tf/motifs-v9-nr.mgi-m0.001-o0.0.tbl",
     "motifs-v9-nr.mgi-m0.001-o0.0.tbl"),
    (f"{BASE}/{DB_REL}/{DB_STEM}.genes_vs_motifs.rankings.feather",
     f"{DB_STEM}.genes_vs_motifs.rankings.feather"),
    (f"{BASE}/{DB_REL}/{DB_STEM}.genes_vs_motifs.scores.feather",
     f"{DB_STEM}.genes_vs_motifs.scores.feather"),
    (f"{BASE}/motif2tf/motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl",
     "motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl"),
    (f"{BASE}/tf_lists/allTFs_mm.txt", "allTFs_mm.txt"),
]

TIMEOUT = 180
CHUNK = 8 << 20          # ranged chunk size
RETRIES = 8
LOCK_MAX_AGE = 6 * 3600


def remote_size(url: str) -> int:
    req = urllib.request.Request(url, method="HEAD")
    with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
        length = resp.headers.get("Content-Length")
    if not length:
        raise RuntimeError(f"no Content-Length for {url}")
    return int(length)


def fetch_range(url: str, start: int, end: int) -> bytes:
    """GET bytes[start..end] inclusive, with retries and repeated partial reads."""
    last_exc: Exception | None = None
    for attempt in range(RETRIES):
        try:
            req = urllib.request.Request(url, headers={"Range": f"bytes={start}-{end}"})
            with urllib.request.urlopen(req, timeout=TIMEOUT) as resp:
                if resp.status != 206:
                    raise RuntimeError(f"server ignored Range (status {resp.status})")
                want = end - start + 1
                data = resp.read(want)
                if len(data) != want:
                    raise RuntimeError(f"short read {len(data)} != {want}")
                return data
        except (urllib.error.URLError, http.client.HTTPException, TimeoutError,
                OSError, RuntimeError) as exc:
            last_exc = exc
            time.sleep(min(2 ** attempt, 30))
    raise RuntimeError(f"range {start}-{end} failed after {RETRIES} attempts: {last_exc}")


def download(url: str, dest: Path, connections: int) -> tuple[int, float]:
    """Fetch url into dest atomically.  Returns (bytes, seconds)."""
    total = remote_size(url)
    if dest.exists() and dest.stat().st_size == total:
        print(f"  [skip] already complete ({total/1e6:.1f} MB)")
        return total, 0.0

    part = dest.with_suffix(dest.suffix + ".part")
    part.unlink(missing_ok=True)
    bounds = [(s, min(s + CHUNK - 1, total - 1)) for s in range(0, total, CHUNK)]
    done_lock = threading.Lock()
    done = 0
    errors: list[BaseException] = []
    t0 = time.time()

    def worker(bounds_slice: list[tuple[int, int]]) -> None:
        nonlocal done
        with open(part, "r+b") as fh:
            for start, end in bounds_slice:
                data = fetch_range(url, start, end)
                fh.seek(start)
                fh.write(data)
                with done_lock:
                    done += len(data)

    with open(part, "wb") as fh:            # preallocate
        fh.truncate(total)

    # round-robin slices so no worker owns a disproportionate share of the tail
    slices = [bounds[i::connections] for i in range(connections) if bounds[i::connections]]
    print(f"  {total/1e6:.1f} MB in {len(bounds)} chunks over {len(slices)} connections", flush=True)

    def guard(s: list[tuple[int, int]]) -> None:
        try:
            worker(s)
        except BaseException as exc:      # reported after join
            errors.append(exc)

    threads = [threading.Thread(target=guard, args=(s,), daemon=True) for s in slices]
    for th in threads:
        th.start()
    last = 0.0
    while any(th.is_alive() for th in threads):
        time.sleep(1.0)
        now = time.time()
        if now - last > 15:
            last = now
            rate = done / max(now - t0, 1e-6) / 1e6
            print(f"  {100*done/total:5.1f}% {done/1e6:7.1f}/{total/1e6:.1f} MB  "
                  f"{rate:5.2f} MB/s avg", flush=True)
    for th in threads:
        th.join()
    if errors:
        raise RuntimeError(f"{len(errors)} chunk(s) failed: {errors[0]}")

    final = part.stat().st_size
    if final != total:
        raise RuntimeError(f"size mismatch for {dest.name}: {final} != {total}")
    os.replace(part, dest)                 # atomic: partial data never reaches a final path
    return total, time.time() - t0


def acquire_lock() -> Path:
    lock = OUT_DIR / ".download.lock"
    if lock.exists():
        age = time.time() - lock.stat().st_mtime
        if age < LOCK_MAX_AGE:
            raise RuntimeError(
                f"{lock.name} exists ({age/60:.0f} min old) - another download may be running. "
                f"Delete {lock} if you are sure it is not.")
        print(f"  [warn] overriding stale lock ({age/3600:.1f} h old)")
    fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    os.write(fd, f"pid {os.getpid()}\n{time.strftime('%Y-%m-%d %H:%M:%S')}\n".encode())
    os.close(fd)
    return lock


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--connections", type=int, default=32,
                    help="parallel connections per file (server throttles ~0.02 MB/s each)")
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    print(f"output dir: {OUT_DIR.relative_to(PROJECT_ROOT)}")
    lock = acquire_lock()
    started = time.time()
    try:
        for url, name in FILES:
            dest = OUT_DIR / name
            print(f"\n{name}")
            try:
                size, secs = download(url, dest, args.connections)
            except (urllib.error.URLError, RuntimeError) as exc:
                print(f"  FAILED: {exc}", file=sys.stderr)
                return 1
            print(f"  ok {size/1e6:.1f} MB" + (f" in {secs:.0f}s" if secs else ""))

        total = sum((OUT_DIR / n).stat().st_size for _, n in FILES)
        sources = OUT_DIR / "SOURCES.txt"
        with open(sources, "w", encoding="utf-8") as fh:
            fh.write("cisTarget databases used by newAnno/stage08_grn (SCENIC step 2)\n")
            fh.write(f"downloaded: {time.strftime('%Y-%m-%d %H:%M:%S')}\n")
            fh.write(f"total bytes: {total}\n\n")
            for url, name in FILES:
                p = OUT_DIR / name
                fh.write(f"{name}\t{p.stat().st_size} bytes\n  {url}\n")
            fh.write(
                "\nNotes\n"
                "- R / RcisTarget path (used by 03_regulons_rcistarget.R):\n"
                "    mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather\n"
                "    + motifs-v9-nr.mgi-m0.001-o0.0.tbl (motif2TF, mgi, m0.001, o0.0)\n"
                "  importRankings() needs genes as rows; that is the mc9nr TSS orientation.\n"
                "- pySCENIC / ctx path (retained, not used by the R scripts):\n"
                "    mm10_10kbp_up_10kbp_down_full_tx_v10_clust.genes_vs_motifs.{rankings,scores}.feather\n"
                "    + motifs-v10nr_clust-nr.mgi-m0.001-o0.0.tbl\n"
                "  these have motifs as rows and gene names as columns, which RcisTarget's\n"
                "  colType='gene' cannot consume; ctxcore/pySCENIC is not installed here.\n"
                "- allTFs_mm.txt is the TF panel for GRNBoost2 (step 1)\n"
                "- sizes are verified against Content-Length; parts are renamed atomically\n"
            )
        print(f"\ntotal {total/1e6:.1f} MB in {time.time()-started:.0f}s -> {sources.name}")
        return 0
    finally:
        lock.unlink(missing_ok=True)


if __name__ == "__main__":
    raise SystemExit(main())
