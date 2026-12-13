#!/usr/bin/env python
"""01 - Build the GRNBoost2 input matrix for stage08 GRN/SCENIC (V3).

Reads the annotated V3 object and produces everything step 1 of SCENIC needs:

    outputs/grn_input/expr_subsample.parquet   cells x genes, log1p(CP10K), float32
    outputs/grn_input/subsample_meta.csv      cell_id, cell_type_refined, group, sample, leiden, is_malignant
    outputs/grn_input/gene_panel.txt          genes kept as GRN targets
    outputs/grn_input/tf_list.txt             TFs (allTFs_mm.txt ^ expressed genes)
    outputs/grn_input/run_meta.json           parameters + counts for the README

Why a subsample
---------------
GRNBoost2 cost grows with the number of cells, and the resulting regulons are a
network *prior*: they are inferred once and then scored per cell with AUCell on
the full object (04_aucell_regulon_activity.R).  The subsample is therefore
drawn to cover every (cell type x stage) stratum rather than to be a uniform
random sample: allocation follows a sqrt-proportional rule, which keeps the
large Malignant/Astrocyte strata from crowding out rare TME types while still
representing them.

Input : newAnno/stage01_qc_integration/outputs/rds/scvi_gpu_final.h5ad
          obs.cell_type_refined, obs.group, obs.sample, obs.leiden, obs.is_malignant
          layers/counts (CSR, raw counts)
        newAnno/stage08_grn/ref/cistarget/allTFs_mm.txt

Usage:
    S:\\python\\python.exe newAnno/stage08_grn/scripts/01_build_grn_input.py --n-cells 25000
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import scipy.sparse as sp

PROJECT_ROOT = Path(__file__).resolve().parents[3]
H5AD = PROJECT_ROOT / "newAnno" / "stage01_qc_integration" / "outputs" / "rds" / "scvi_gpu_final.h5ad"
TF_FILE = PROJECT_ROOT / "newAnno" / "stage08_grn" / "ref" / "cistarget" / "allTFs_mm.txt"
OUT_DIR = PROJECT_ROOT / "newAnno" / "stage08_grn" / "outputs" / "grn_input"

OBS_COLS = ["cell_type_refined", "group", "sample", "leiden", "is_malignant"]


def read_obs(f: h5py.File) -> pd.DataFrame:
    """Decode the categorical/string obs columns of an AnnData h5ad."""
    out = {}
    for col in OBS_COLS:
        g = f["obs"][col]
        if isinstance(g, h5py.Group):                      # categorical
            cats = np.array([c.decode() if isinstance(c, bytes) else str(c)
                             for c in g["categories"][:]], dtype=object)
            out[col] = cats[g["codes"][:]]
        else:
            v = g[:]
            out[col] = np.array([c.decode() if isinstance(c, bytes) else c for c in v], dtype=object)
    idx = f["obs"]["_index"][:]
    idx = np.array([c.decode() if isinstance(c, bytes) else c for c in idx], dtype=object)
    return pd.DataFrame(out, index=idx)


def strata_allocation(counts: pd.Series, n_target: int, min_per_stratum: int) -> dict:
    """sqrt-proportional allocation, capped at the stratum size and floored at min_per_stratum."""
    if counts.sum() <= n_target:
        return counts.to_dict()
    w = np.sqrt(counts.astype(float))
    share = (w / w.sum() * n_target).round().astype(int)
    share = share.clip(lower=0)
    for k in counts.index:
        if counts[k] < min_per_stratum:
            share[k] = counts[k]
        else:
            share[k] = int(min(max(share[k], min_per_stratum), counts[k]))
    # trim / top up to hit n_target exactly by walking the strata with headroom
    keys = list(counts.index)
    while share.sum() > n_target:
        room = [k for k in keys if share[k] > min(counts[k], min_per_stratum)]
        if not room:
            break
        k = max(room, key=lambda x: share[x])
        share[k] -= 1
    while share.sum() < n_target:
        room = [k for k in keys if share[k] < counts[k]]
        if not room:
            break
        k = max(room, key=lambda x: counts[x] - share[x])
        share[k] += 1
    return share.to_dict()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--h5ad", type=Path, default=H5AD)
    ap.add_argument("--n-cells", type=int, default=25000, help="cells drawn for GRN inference")
    ap.add_argument("--min-per-stratum", type=int, default=25)
    ap.add_argument("--min-pct-targets", type=float, default=1.0,
                    help="keep genes detected in >= this %% of subsample cells as GRN targets")
    ap.add_argument("--seed", type=int, default=777)
    ap.add_argument("--out-dir", type=Path, default=OUT_DIR)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    print(f"input : {args.h5ad.relative_to(PROJECT_ROOT)}")
    with h5py.File(args.h5ad, "r") as f:
        obs = read_obs(f)
        genes = np.array([g.decode() if isinstance(g, bytes) else g for g in f["var"]["_index"][:]],
                         dtype=object)
        c = f["layers"]["counts"]
        shape = tuple(c.attrs["shape"])
        nnz = c["data"].shape[0]
        print(f"object: {shape[0]:,} cells x {shape[1]:,} genes, {nnz:,} nonzeros")

    # ---- stratified cell selection -------------------------------------------------
    obs["_stratum"] = obs["cell_type_refined"].astype(str) + " | " + obs["group"].astype(str)
    counts = obs["_stratum"].value_counts()
    alloc = strata_allocation(counts, args.n_cells, args.min_per_stratum)
    rng = np.random.default_rng(args.seed)
    picked: list[int] = []
    pos = {s: np.flatnonzero(obs["_stratum"].to_numpy() == s) for s in counts.index}
    for s, n in alloc.items():
        idx = pos[s]
        picked.append(rng.choice(idx, size=min(n, idx.size), replace=False))
    picked = np.sort(np.concatenate(picked))
    print(f"strata: {len(counts)}  allocated {sum(alloc.values()):,}  drawn {picked.size:,} cells")

    # ---- read the CSR block for those rows ----------------------------------------
    with h5py.File(args.h5ad, "r") as f:
        c = f["layers"]["counts"]
        indptr = c["indptr"][:]
        starts, ends = indptr[:-1][picked], indptr[1:][picked]
        lengths = ends - starts
        sel = np.concatenate([np.arange(s, e) for s, e in zip(starts, ends)])
        sub_indptr = np.concatenate([[0], np.cumsum(lengths)])
        data, indices = c["data"][:][sel].astype(np.float32), c["indices"][:][sel]
    mat = sp.csr_matrix((data, indices, sub_indptr), shape=(picked.size, shape[1]))
    mat.sum_duplicates()
    print(f"counts matrix: {mat.shape}, nnz={mat.nnz:,}  ({time.time()-t0:.0f}s)")

    # ---- CP10K + log1p ------------------------------------------------------------
    tot = np.asarray(mat.sum(axis=1)).ravel()
    tot[tot == 0] = 1.0
    mat = sp.diags(1e4 / tot) @ mat
    mat.data = np.log1p(mat.data)
    mat = mat.astype(np.float32)

    # ---- gene panel + TF list -----------------------------------------------------
    det = np.asarray((mat > 0).mean(axis=0)).ravel() * 100
    gene_panel = genes[det >= args.min_pct_targets]
    tfs_all = {l.strip() for l in open(TF_FILE) if l.strip() and not l.startswith("#")}
    tf_list = [g for g in genes if g in tfs_all]
    print(f"targets: {gene_panel.size:,} genes at >= {args.min_pct_targets}% detection "
          f"(of {genes.size:,}); TFs present in object: {len(tf_list):,}")

    # ---- write ------------------------------------------------------------------
    nnz_sub = int(mat.nnz)
    dense = np.asarray(mat.todense(), dtype=np.float32)
    del mat
    gene_names = list(genes)
    ambiguous = len(set(gene_names)) != len(gene_names)
    col_names = ["cell_id"] + ([f"g{j}" for j in range(genes.size)] if ambiguous else gene_names)
    tbl = pa.table({n: dense[:, j] for j, n in enumerate(col_names[1:])})
    tbl = tbl.append_column("cell_id", pa.array(obs.index.to_numpy()[picked]))
    pq.write_table(tbl, args.out_dir / "expr_subsample.parquet", compression="zstd")
    # gene_order.txt is authoritative: parquet column order == var order
    (args.out_dir / "gene_order.txt").write_text("\n".join(gene_names) + "\n", encoding="utf-8")
    print(f"parquet columns: {'gN (duplicate symbols in var_names)' if ambiguous else 'gene symbols'}")

    meta = obs.iloc[picked][["cell_type_refined", "group", "sample", "leiden", "is_malignant"]].copy()
    meta.insert(0, "cell_id", meta.index)
    meta.to_csv(args.out_dir / "subsample_meta.csv", index=False)
    (args.out_dir / "gene_panel.txt").write_text("\n".join(gene_panel) + "\n", encoding="utf-8")
    (args.out_dir / "tf_list.txt").write_text("\n".join(tf_list) + "\n", encoding="utf-8")

    run_meta = {
        "h5ad": str(args.h5ad.relative_to(PROJECT_ROOT)),
        "n_cells_total": int(shape[0]), "n_genes_total": int(shape[1]),
        "n_cells_subsample": int(picked.size), "nnz_subsample": nnz_sub,
        "n_targets": int(gene_panel.size), "n_tfs": len(tf_list),
        "min_pct_targets": args.min_pct_targets, "min_per_stratum": args.min_per_stratum,
        "allocation": {k: int(v) for k, v in alloc.items()},
        "seed": args.seed,
        "normalisation": "normalize_total(1e4) + log1p on raw layers['counts']",
        "stratum_definition": "obs.cell_type_refined x obs.group",
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    (args.out_dir / "run_meta.json").write_text(json.dumps(run_meta, indent=2), encoding="utf-8")
    print(f"written -> {args.out_dir.relative_to(PROJECT_ROOT)}  ({time.time()-t0:.0f}s total)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
