#!/usr/bin/env python
"""02 - GRNBoost2 adjacency inference (SCENIC step 1), chunked + resumable.

Infers TF -> target importances with arboreto's GRNBoost2, the gradient-boosting
implementation pySCENIC uses as step 1.  Cost scales with the number of
*regressions*, i.e. one per target gene, so the work is parallelised twice:

  * across targets, via a local dask cluster (`--workers`);
  * across chunks, by running the target set in separate passes, each with a
    fresh cluster.  A finished chunk is written to its own part file and skipped
    on re-run, so an interrupted multi-hour inference resumes instead of
    restarting.

Chunk 0 infers TF -> TF edges; chunks 1..N split the non-TF targets.  Targets are
disjoint across chunks, and only chunk 0 emits TF->TF edges, so merging the parts
cannot duplicate a pair.

Input : newAnno/stage08_grn/outputs/grn_input/{expr_subsample.parquet,tf_list.txt,gene_panel.txt}
Output: newAnno/stage08_grn/outputs/grn/adjacencies_part<NN>.tsv   one per chunk
        newAnno/stage08_grn/outputs/grn/adjacencies.tsv            merged
        newAnno/stage08_grn/outputs/grn/grn_run_meta.json

Usage:
    S:\\python\\python.exe newAnno/stage08_grn/scripts/02_grn_grnboost2.py --workers 20
    S:\\python\\python.exe newAnno/stage08_grn/scripts/02_grn_grnboost2.py --only-chunk 3
    S:\\python\\python.exe newAnno/stage08_grn/scripts/02_grn_grnboost2.py --merge-only
    S:\\python\\python.exe newAnno/stage08_grn/scripts/02_grn_grnboost2.py --max-targets 40 --only-chunk 1
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[3]
IN_DIR = PROJECT_ROOT / "newAnno" / "stage08_grn" / "outputs" / "grn_input"
OUT_DIR = PROJECT_ROOT / "newAnno" / "stage08_grn" / "outputs" / "grn"
PART = "adjacencies_part{:02d}.tsv"


def _patch_arboreto_from_delayed() -> None:
    """Make arboreto 0.1.6 work with dask >= 2024 (dask-expr).

    arboreto.core.create_graph() always calls
    ``from_delayed(delayed_meta_dfs, meta=_META_SCHEMA)`` (core.py L450), but
    ``delayed_meta_dfs`` is only filled when ``include_meta=True`` — and
    ``grnboost2()``/``diy()`` never passes that flag.  dask-expr raises
    ``TypeError: Must supply at least one delayed object`` for an empty list,
    so every run died during graph construction, before any fitting.
    The meta frame is discarded on that path, so returning an empty frame with
    arboreto's own schema restores the intended behaviour.
    """
    import arboreto.core as _core
    from dask import dataframe as _dd

    if getattr(_core, "_wisp_empty_meta_shim", False):
        return
    _orig = _core.from_delayed

    def _from_delayed_tolerant(delayed_objs, meta=None, **kwargs):
        if not delayed_objs:
            return _dd.from_pandas(meta.head(0) if meta is not None else pd.DataFrame(),
                                   npartitions=1)
        return _orig(delayed_objs, meta=meta, **kwargs)

    _core.from_delayed = _from_delayed_tolerant
    _core._wisp_empty_meta_shim = True


def plan_chunks(panel: list[str], tfs: list[str], n_chunks: int,
                stride: int = 1) -> list[list[str]]:
    """Target lists per chunk: [0] = TFs, [1..n] = non-TF genes, disjoint.

    `stride` subsamples the non-TF targets evenly across the panel (which is in
    expression order), i.e. across the whole cost range; used for smoke tests.
    """
    tf_set = set(tfs)
    genes = [g for g in panel if g not in tf_set]          # non-TF targets, panel order
    if stride > 1:
        genes = genes[::stride]
    # contiguous slices keep each chunk's column set compact (not needed for cost,
    # but it makes a part file reproducible from (panel, n_chunks) alone)
    step = -(-len(genes) // n_chunks)                       # ceil
    non_tf = [genes[i:i + step] for i in range(0, len(genes), step)]
    return [list(tfs)] + non_tf


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input-dir", type=Path, default=IN_DIR)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    ap.add_argument("--workers", type=int, default=20,
                    help="dask workers; each holds one float32 copy of the matrix")
    ap.add_argument("--chunks", type=int, default=12,
                    help="number of non-TF target chunks (plus the TF->TF chunk 0)")
    ap.add_argument("--stride", type=int, default=1,
                    help="keep every Nth non-TF target (smoke tests)")
    ap.add_argument("--only-chunk", type=int, default=-1,
                    help="run a single chunk index (debug / manual fan-out)")
    ap.add_argument("--max-targets", type=int, default=0,
                    help="cap targets per chunk (smoke tests)")
    ap.add_argument("--merge-only", action="store_true")
    ap.add_argument("--seed", type=int, default=777)
    ap.add_argument("--limit-cells", type=int, default=0,
                    help="use only the first N cells (benchmark runs)")
    ap.add_argument("--mem-per-worker", type=str, default="8GB")
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    tf_all = [l.strip() for l in open(args.input_dir / "tf_list.txt") if l.strip()]
    panel = [l.strip() for l in open(args.input_dir / "gene_panel.txt") if l.strip()]
    # tf_list is the full mouse TF catalogue; only TFs expressed in this dataset
    # (i.e. present in the panel) can serve as predictors or targets.
    panel_set = set(panel)
    tf_list = [t for t in tf_all if t in panel_set]
    n_tf_dropped = len(tf_all) - len(tf_list)
    chunks = plan_chunks(panel, tf_list, args.chunks, args.stride)
    if args.max_targets:
        chunks = [c[: args.max_targets] for c in chunks]

    if not args.merge_only:
        from arboreto.algo import grnboost2
        from dask.distributed import Client, LocalCluster

        _patch_arboreto_from_delayed()
        expr_all = pd.read_parquet(args.input_dir / "expr_subsample.parquet")
        expr_all.pop("cell_id")
        if args.limit_cells:
            expr_all = expr_all.iloc[: args.limit_cells]
        expr_all = expr_all[panel]
        n_cells = int(expr_all.shape[0])
        print(f"matrix: {expr_all.shape[0]:,} cells x {expr_all.shape[1]:,} genes "
              f"({expr_all.values.nbytes / 1e9:.2f} GB float32), "
              f"{len(tf_list)} TFs in panel ({n_tf_dropped} not expressed, dropped), "
              f"{len(chunks)} chunks "
              f"({sum(len(c) for c in chunks):,} targets)", flush=True)

        todo = range(len(chunks)) if args.only_chunk < 0 else [args.only_chunk]
        for i in todo:
            part = args.out_dir / PART.format(i)
            if part.exists():
                print(f"[chunk {i:02d}] skip (exists: {part.name})", flush=True)
                continue
            targets = chunks[i]
            # predictors must be the full TF set in every chunk; chunk 0 also
            # carries the TFs as targets.
            cols = list(dict.fromkeys(tf_list + targets))
            sub = expr_all[cols]
            print(f"[chunk {i:02d}] {len(targets):,} targets, {sub.shape[1]:,} columns",
                  flush=True)
            t0 = time.time()
            cluster = LocalCluster(n_workers=args.workers, threads_per_worker=1,
                                   memory_limit=args.mem_per_worker,
                                   dashboard_address=None)
            client = Client(cluster)
            try:
                net = grnboost2(sub, tf_names=tf_list, client_or_address=client,
                                seed=args.seed, verbose=(i == 0))
            finally:
                client.close()
                cluster.close()
            net = net.sort_values("importance", ascending=False).reset_index(drop=True)
            net.to_csv(part, sep="\t", index=False)
            n_regressed = int(sub.shape[1])   # arboreto regresses every column, not just `targets`
            wall = time.time() - t0
            print(f"[chunk {i:02d}] {net.shape[0]:,} edges in {wall / 60:.1f} min "
                  f"({wall / max(n_regressed, 1):.2f} s/regressed-target, "
                  f"{n_regressed:,} regressed)", flush=True)
            del sub, net
        del expr_all

    parts = sorted(args.out_dir.glob("adjacencies_part*.tsv"))
    if not parts:
        print("no part files to merge", flush=True)
        return 1
    if not args.merge_only:
        n_cells_recorded = n_cells
    else:
        # merge-only: recover the true cell count from the input matrix
        n_cells_recorded = int(pd.read_parquet(
            args.input_dir / "expr_subsample.parquet", columns=["cell_id"]).shape[0])
    net = pd.concat([pd.read_csv(p, sep="\t") for p in parts], ignore_index=True)
    before = net.shape[0]
    net = (net.drop_duplicates(subset=["TF", "target"], keep="first")
              .sort_values("importance", ascending=False).reset_index(drop=True))
    net.to_csv(args.out_dir / "adjacencies.tsv", sep="\t", index=False)
    n_tf = net.groupby("TF").size()
    meta = {
        "step": "GRNBoost2 (arboreto 0.1.6)",
        "n_cells": n_cells_recorded,
        "n_targets_requested": int(sum(len(c) for c in chunks)),
        "n_regressions": int(sum(len(set(tf_list) | set(c)) for c in chunks)),
        "note_tf_duplication": "arboreto regresses every column of the chunk matrix, "
                               "so TF->TF pairs are recomputed in every chunk; the merge "
                               "keeps chunk 0's TF->TF values (drop_duplicates keep='first')",
        "n_tfs": len(tf_list), "n_tfs_catalogue": len(tf_all),
        "n_tfs_not_expressed": n_tf_dropped,
        "chunks": len(chunks), "workers": args.workers,
        "seed": args.seed, "limit_cells": args.limit_cells,
        "n_edges_raw": int(before), "n_edges": int(net.shape[0]),
        "edges_per_TF_median": float(n_tf.median()),
        "targets_covered": int(net["target"].nunique()),
        "wall_seconds_total": round(time.time() - t_start, 1),
        "parts": [p.name for p in parts],
        "input": "newAnno/stage08_grn/outputs/grn_input/expr_subsample.parquet",
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    (args.out_dir / "grn_run_meta.json").write_text(json.dumps(meta, indent=2),
                                                    encoding="utf-8")
    print(f"merged {len(parts)} parts -> {net.shape[0]:,} edges "
          f"({net['target'].nunique():,} targets, {net['TF'].nunique():,} TFs)",
          flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
