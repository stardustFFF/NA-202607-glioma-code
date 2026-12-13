#!/usr/bin/env python
"""
fig6b (4-set Venn) set provenance + intersection statistics.

Reproduces, bit-for-bit, the four exclusive-region counts, the central
intersection and the percentage denominator of the reference Figure 6 panel b:

    CIN vs WT          419 (16.6%)
    FOXP2 OE vs NC     447 (17.7%)
    Relapse vs WT     1209 (47.9%)
    Signaling_by_NTRKs 120 ( 4.8%)
    centre               2 ( 0.1%) = NTRK2 + PCSK5

Inputs (read-only, external):
  D:\\ALL Data\\SMZY\\20240410生命知源cell\\CIN induce\\0429\\6.Differential\\DiffGenes\\
      WT251AZ_vs_WT251.diffGenes.xlsx          -> set A  (CIN vs WT)
      CR251_2_vs_WT251.diffGenes.xlsx          -> set C  (Relapse vs WT)
  D:\\ALL Data\\SMZY\\20240410生命知源cell\\20250213-F2OE\\results\\6.Differential\\DiffGenes\\
      U251_FOXP2_vs_U251_NC.diffGenes.xlsx     -> set B  (FOXP2 OE vs NC)
  R:\\NTRKs.txt                                -> set D  (Reactome Signaling by NTRKs)

Cell line 87 data is deliberately NOT used anywhere in this script.

Outputs -> newAnno/results/tables/fig6b_venn_v1/
"""
from __future__ import annotations

import hashlib
import itertools
import json
import pathlib
import sys

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = pathlib.Path(__file__).resolve().parents[3]          # project root
OUT = ROOT / "newAnno" / "results" / "tables" / "fig6b_venn_v1"
OUT.mkdir(parents=True, exist_ok=True)

CIN_DIR = pathlib.Path(r"D:\ALL Data\SMZY\20240410生命知源cell\CIN induce\0429\6.Differential\DiffGenes")
OE_DIR = pathlib.Path(r"D:\ALL Data\SMZY\20240410生命知源cell\20250213-F2OE\results\6.Differential\DiffGenes")
NTRK_FILE = pathlib.Path(r"R:\NTRKs.txt")

# ---------------------------------------------------------------- set definitions
# Every choice below was required to reproduce the published panel exactly.
SPEC = {
    "A_CIN_vs_WT": dict(
        label="CIN vs. WT", path=CIN_DIR / "WT251AZ_vs_WT251.diffGenes.xlsx",
        rule="log2FoldChange > 1 & pvalue < 0.05 (up, all biotypes)", protein_coding=False),
    "B_FOXP2OE_vs_NC": dict(
        label="FOXP2 OE vs. NC", path=OE_DIR / "U251_FOXP2_vs_U251_NC.diffGenes.xlsx",
        rule="log2FoldChange > 1 & pvalue < 0.05 & gene_biotype == protein_coding", protein_coding=True),
    "C_Relapse_vs_WT": dict(
        label="Relapse vs. WT", path=CIN_DIR / "CR251_2_vs_WT251.diffGenes.xlsx",
        rule="log2FoldChange > 1 & pvalue < 0.05 (up, all biotypes)", protein_coding=False),
    "D_Signaling_by_NTRKs": dict(
        label="Signaling_by_NTRKs", path=NTRK_FILE,
        rule="gene list as supplied (Reactome Signaling by NTRKs)", protein_coding=False),
}
ORDER = ("A_CIN_vs_WT", "B_FOXP2OE_vs_NC", "C_Relapse_vs_WT", "D_Signaling_by_NTRKs")


def sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_deg(path: pathlib.Path) -> pd.DataFrame:
    df = pd.read_excel(path, sheet_name=0)
    df["gene_name"] = df["gene_name"].astype(str)
    return df


def up_set(df: pd.DataFrame, protein_coding: bool) -> set[str]:
    m = (df["log2FoldChange"] > 1) & (df["pvalue"] < 0.05)
    if protein_coding:
        m &= df["gene_biotype"] == "protein_coding"
    return set(df.loc[m, "gene_name"])


def only_of(key: str, members: dict[str, set[str]]) -> set[str]:
    """Genes in one set and in no other (the number printed inside a lobe)."""
    return members[key] - set.union(*[members[k] for k in ORDER if k != key])


def main() -> int:
    frames, members, provenance = {}, {}, []

    for key in ORDER:
        spec = SPEC[key]
        p: pathlib.Path = spec["path"]
        if not p.exists():
            print(f"FATAL: missing input {p}", file=sys.stderr)
            return 2
        if p.suffix.lower() in (".xlsx", ".xls"):
            df = read_deg(p)
            frames[key] = df
            s = up_set(df, spec["protein_coding"])
            n_rows = len(df)
        else:
            s = {ln.strip() for ln in p.read_text(encoding="utf-8", errors="replace").splitlines() if ln.strip()}
            n_rows = len(s)
        members[key] = s
        provenance.append(dict(
            set_id=key, figure_label=spec["label"], source_file=str(p),
            sha256=sha256(p), selection_rule=spec["rule"],
            source_rows=n_rows, unique_genes_in_source=len(s), set_size=len(s)))

    members = {k: members[k] for k in ORDER}          # 4-tuple order
    union = set().union(*members.values())
    four = set.intersection(*members.values())
    pd.DataFrame(provenance).to_csv(OUT / "fig6b_set_provenance_v1.csv", index=False)

    # ------------------------------------------------------------ 15 Venn regions
    rows = []
    for r in range(1, 5):
        for combo in itertools.combinations(range(4), r):
            inside = set.intersection(*[members[ORDER[i]] for i in combo])
            outside = set.union(*[members[ORDER[i]] for i in range(4) if i not in combo]) if r < 4 else set()
            region = inside - outside
            rows.append(dict(
                region="".join("1" if i in combo else "0" for i in range(4)),
                n_sets=r, in_sets=", ".join(ORDER[i] for i in combo),
                n_genes=len(region), pct_of_union=round(100 * len(region) / len(union), 2),
                genes=";".join(sorted(region)) if len(region) <= 400 else f"(n={len(region)})"))
    regions = pd.DataFrame(rows).sort_values(["n_sets", "n_genes"], ascending=[False, False])
    regions.to_csv(OUT / "fig6b_venn_regions_v1.csv", index=False)

    # ------------------------------------------------------------ universes
    tested = set.intersection(*[set(f["gene_name"]) for f in frames.values()])
    expressed = set.intersection(*[set(f.loc[f["baseMean"] > 0, "gene_name"]) for f in frames.values()])
    universes = {
        "union_of_sets(descriptive_only)": len(union),
        "tested_all3_contrasts": len(tested),
        "expressed_all3_contrasts": len(expressed),
    }

    def hyp(k: int, K: int, n: int, N: int) -> float:
        return float(hypergeom.sf(k - 1, N, K, n))

    abc = set.intersection(members["A_CIN_vs_WT"], members["B_FOXP2OE_vs_NC"], members["C_Relapse_vs_WT"])
    D = members["D_Signaling_by_NTRKs"]
    tests = [
        ("D n A    (NTRK module n CIN-up)",        len(D & members["A_CIN_vs_WT"]), len(D), len(members["A_CIN_vs_WT"])),
        ("D n B    (NTRK module n FOXP2OE-up)",    len(D & members["B_FOXP2OE_vs_NC"]), len(D), len(members["B_FOXP2OE_vs_NC"])),
        ("D n C    (NTRK module n Relapse-up)",    len(D & members["C_Relapse_vs_WT"]), len(D), len(members["C_Relapse_vs_WT"])),
        ("D n AnBnC (panel-b centre)",             len(D & abc), len(D), len(abc)),
        ("NTRK2 alone in AnBnC (single gene)",     1, 1, len(abc)),
        ("PCSK5 alone in AnBnC (single gene)",     1, 1, len(abc)),
        ("NTRK2 alone in Relapse-up (single gene)", 1, 1, len(members["C_Relapse_vs_WT"])),
    ]
    recs = []
    for name, k, K, n in tests:
        rec = dict(test=name, observed=k, set_size_K=K, query_size_n=n,
                   expected_union=round(K * n / len(union), 3),
                   expected_tested=round(K * n / len(tested), 3),
                   expected_expressed=round(K * n / len(expressed), 3))
        for ukey, N in universes.items():
            rec[f"p_hypergeom_N={ukey}"] = hyp(k, K, n, N)
        recs.append(rec)
    tests_df = pd.DataFrame(recs)
    pv = tests_df["p_hypergeom_N=expressed_all3_contrasts"].to_numpy(dtype=float)
    q = np.empty_like(pv)
    o = np.argsort(pv)
    q[o] = np.minimum.accumulate((pv[o] * len(pv) / np.arange(1, len(pv) + 1))[::-1])[::-1]
    tests_df["q_BH_expressed"] = np.clip(q, 0, 1)
    tests_df.to_csv(OUT / "fig6b_intersection_tests_v1.csv", index=False)

    # gene-label permutation cross-check
    rng = np.random.default_rng(20261001)
    pool = np.array(sorted(expressed))
    obs = len(D & abc)
    draws = np.array([len(set(rng.choice(pool, size=len(D), replace=False)) & abc) for _ in range(20_000)])
    perm_p = float((draws >= obs).sum() + 1) / (len(draws) + 1)

    # ------------------------------------------------------------ the centre genes
    centre = []
    for g in sorted(four):
        row = dict(gene=g, in_NTRK_module=g in D)
        for key in ORDER[:-1]:
            row[f"{key}_in_set"] = g in members[key]
            sub = frames[key][frames[key]["gene_name"] == g]
            if len(sub):
                r0 = sub.iloc[0]
                row[f"{key}_log2FC"] = round(float(r0["log2FoldChange"]), 3)
                row[f"{key}_pvalue"] = float(r0["pvalue"])
                row[f"{key}_padj"] = float(r0["padj"]) if pd.notna(r0["padj"]) else np.nan
                row[f"{key}_baseMean"] = round(float(r0["baseMean"]), 1)
        centre.append(row)
    centre_df = pd.DataFrame(centre)
    centre_df.to_csv(OUT / "fig6b_centre_genes_v1.csv", index=False)

    # ------------------------------------------------------------ console report
    tgt = dict(A_CIN_vs_WT=419, B_FOXP2OE_vs_NC=447, C_Relapse_vs_WT=1209, D_Signaling_by_NTRKs=120)
    print("=== set provenance ===")
    print(pd.DataFrame(provenance)[["set_id", "figure_label", "set_size", "selection_rule"]].to_string(index=False))
    print(f"\n=== reproduced panel-b numbers (target in brackets); denominator = union = {len(union)} ===")
    for key in ORDER:
        n = len(only_of(key, members))
        print(f"  {key:24s} only={n:5d} [{tgt[key]:5d}]   {100*n/len(union):5.1f}%  (figure {100*tgt[key]/2524:.1f}%)")
    print(f"  centre 4-way = {len(four)} [2]  -> {sorted(four)}")
    print("\n=== universes ===")
    for k, v in universes.items():
        print(f"  {k:36s} N={v}")
    print("\n=== intersection tests ===")
    print(tests_df.to_string(index=False))
    print(f"\n  gene-label permutation (N={len(expressed)}, {len(draws)} draws): p = {perm_p:.3g}")
    print("\n=== centre genes (transposed) ===")
    print(centre_df.T.to_string())
    print(f"\nwrote -> {OUT}")

    (OUT / "fig6b_reproduction_check_v1.json").write_text(json.dumps(dict(
        union_size=len(union),
        region_only_counts={k: len(only_of(k, members)) for k in ORDER},
        region_only_targets=tgt,
        union_denominator_target=2523,
        centre=sorted(four), centre_target=["NTRK2", "PCSK5"],
        universes=universes, perm_p=perm_p,
        spec={k: dict(source_file=str(SPEC[k]["path"]), rule=SPEC[k]["rule"]) for k in ORDER},
    ), indent=2, ensure_ascii=False))

    ok = (len(four) == 2 and sorted(four) == ["NTRK2", "PCSK5"]
          and all(len(only_of(k, members)) == tgt[k] for k in ORDER)
          and len(union) == 2523)
    print("\nREPRODUCTION:", "EXACT MATCH (all four lobes + centre + denominator)" if ok else "MISMATCH")
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
