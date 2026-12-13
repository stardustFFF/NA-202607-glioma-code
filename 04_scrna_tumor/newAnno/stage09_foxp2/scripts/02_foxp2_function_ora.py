"""FOXP2 function analysis built on the fig5b intersection genes.

Pipeline:
  1. assemble every curated FOXP2 target/perturbation set available locally and map mouse
     symbols to human with the NCBI HomoloGene mouse-human table;
  2. over-representation analysis (hypergeometric + BH FDR) of the FOXP2 target sets against
     five human pathway libraries (Enrichr GMT, local copies);
  3. focused gene-set-vs-gene-set tests linking FOXP2 targets to the retained-trace program,
     the patient-tissue DEG set and the NTRK family;
  4. tidy evidence table for FOXP2 itself (U251 trajectory, tissue statistics, correlation with
     senescence/retained signatures).

Outputs: newAnno/results/tables/foxp2_function_v1/
"""
from __future__ import annotations

import platform
import sys
from collections import Counter
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

BASE = Path("newAnno/results/tables")
FOXDIR = BASE / "foxp2_targets"
DBDIR = BASE / "foxp2_human_pathways/raw"
INTER = BASE / "foxp2_intersection_v1/foxp2_intersection_genes_v1.csv"
EXT = Path(r"R:/BulkSeq/outputs/senescence")
RET_FILE = EXT / "251_4stage_gene_trace_v3_WT0/tables/07_WT_based_retained_trace_strict_genes.csv"
TIS_FILE = (EXT / "251_4stage_gene_trace_v3_WT0_tissue_priority_final/tables"
            / "08_tissue_deg_standardized.csv")
SIG_FILE = (EXT / "251_4stage_transition_summary/tables"
            / "08_FOXP2_vs_all_signatures_correlation.csv")
EXPR_FILE = EXT / "251_4stage_transition_summary/tables/08_FOXP2_expression.csv"
NTRK_FILE = Path(r"R:/NTRKs.txt")

OUT = BASE / "foxp2_function_v1"
OUT.mkdir(parents=True, exist_ok=True)

DBS = ["GO_Biological_Process_2023", "KEGG_2021_Human", "Reactome_Pathways_2024",
       "WikiPathways_2024_Human", "MSigDB_Hallmark_2020"]
P_CUT, LFC_CUT, FIG_B_N = 0.012, 0.92, 836


def parse_gmt(path):
    sets = {}
    with open(path, encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            genes = {g.upper() for g in parts[2:] if g.strip()}
            if genes:
                sets.setdefault(parts[0], set()).update(genes)
    return sets


def mouse_to_human_map():
    hom = pd.read_csv(FOXDIR / "HOM_MouseHumanSequence.rpt", sep="\t", dtype=str)
    key = hom.columns[0]
    org, sym = "Common Organism Name", "Symbol"
    m = {}
    for _, grp in hom.groupby(key, sort=False):
        hu = grp.loc[grp[org].str.startswith("human", na=False), sym]
        mo = grp.loc[grp[org].str.startswith("mouse", na=False), sym]
        if len(hu) and len(mo):
            for g in mo:
                m[str(g).upper()] = str(hu.iloc[0]).upper()
    return m


def to_human(genes, m2h, human_symbols):
    out = set()
    for g in genes:
        g = g.upper()
        if g in human_symbols:
            out.add(g)
        elif g in m2h:
            out.add(m2h[g])
    return out


def bh(p):
    p = np.asarray(p, float)
    n = p.size
    order = np.argsort(p)
    q = np.empty(n)
    prev = 1.0
    for rank, idx in enumerate(order[::-1]):
        i = n - rank
        prev = min(prev, p[idx] * n / i)
        q[idx] = prev
    return q


def ora(query, lib, universe):
    q = query & universe
    rows = []
    for term, genes in lib.items():
        G = genes & universe
        if len(G) < 5:
            continue
        ov = q & G
        if len(ov) == 0:
            continue
        p = hypergeom.sf(len(ov) - 1, len(universe), len(G), len(q))
        rows.append(dict(term=term, n_db_genes=len(G), n_overlap=len(ov),
                         gene_ratio=len(ov) / max(len(q), 1), p_value=p,
                         overlap_genes=";".join(sorted(ov))))
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df["fdr_bh"] = bh(df["p_value"].values)
    return df.sort_values(["fdr_bh", "p_value"]).reset_index(drop=True)


def gs_test(name, query, ref, universe):
    Q, Rf, U = set(query) & universe, set(ref) & universe, universe
    ov = Q & Rf
    p = hypergeom.sf(len(ov) - 1, len(U), len(Rf), len(Q))
    return dict(comparison=name, n_query=len(Q), n_reference=len(Rf), n_universe=len(U),
                n_overlap=len(ov), expected=len(Q) * len(Rf) / len(U), p_value=p,
                overlap_genes=";".join(sorted(ov)))


def main():
    m2h = mouse_to_human_map()
    libs = {d: parse_gmt(DBDIR / f"{d}.gmt") for d in DBS}
    library_symbols = set().union(*[set().union(*lib.values()) for lib in libs.values()])

    # ---------- FOXP2 target sets ----------------------------------------
    custom = parse_gmt(FOXDIR / "FOXP2_targets_mouse.gmt")
    chimp = [k for k in custom if "_ChIP_" in k]                     # 5 ChIP-seq/ChIP-ChIP sets
    raw = {n: parse_gmt(FOXDIR / "raw" / n) for n in
           ["ChEA_2016.gmt", "TRRUST_Transcription_Factors_2019.gmt",
            "TF_Perturbations_Followed_by_Expression.gmt"]}
    raw_fox = {}
    for src, sets in raw.items():
        for term, genes in sets.items():
            if "FOXP2" in term.upper():
                raw_fox[f"{src}:{term}"] = genes

    human_symbols = {s for s in m2h.values()} | library_symbols
    sets = {}
    for k, v in custom.items():
        sets[k] = to_human(v, m2h, human_symbols)
    for k, v in raw_fox.items():
        mapped = to_human(v, m2h, human_symbols)
        if mapped:
            sets[k] = mapped
    chip = [sets[k] for k in chimp]
    counts = Counter(g for s in chip for g in s)
    consensus = {g for g, c in counts.items() if c >= 2}
    union_all = set().union(*chip)
    # mouse NEURO2A ChIP set, mapped (the only set that contains Ntrk2 in mouse)
    neuro2a_h = sets[[k for k in chimp if "NEURO2A" in k][0]]

    sets["FOXP2_ChIP_consensus_ge2of5"] = consensus
    sets["FOXP2_ChIP_union_5sets"] = union_all

    set_tab = pd.DataFrame([
        dict(set_name=k, n_genes=len(v), in_chip_collection=k in chimp,
             source="FOXP2_targets_mouse.gmt" if k in custom else "raw Enrichr GMT")
        for k, v in sorted(sets.items(), key=lambda kv: -len(kv[1]))])
    set_tab.to_csv(OUT / "foxp2_target_sets_v1.csv", index=False)

    # ---------- ORA -------------------------------------------------------
    universe = set(library_symbols)
    ora_rows = []
    for db, lib in libs.items():
        for qname in ["FOXP2_ChIP_consensus_ge2of5", "FOXP2_ChIP_union_5sets",
                      "FOXP2_OE_SHSY5Y_UP_HUMAN"]:
            if qname not in sets:
                continue
            r = ora(sets[qname], lib, universe)
            if r.empty:
                continue
            r.insert(0, "query_set", qname)
            r.insert(0, "database", db)
            ora_rows.append(r)
    ora_all = pd.concat(ora_rows, ignore_index=True)
    ora_all.to_csv(OUT / "foxp2_target_ora_v1.csv", index=False)

    # ---------- focused tests --------------------------------------------
    ret = pd.read_csv(RET_FILE)
    retained = set(ret["gene_symbol"].astype(str).str.upper())
    tis = pd.read_csv(TIS_FILE, low_memory=False)
    sc = "gene_symbol_std" if "gene_symbol_std" in tis.columns else "gene_symbol"
    tis["sym"] = tis[sc].astype(str).str.upper()
    tis = tis[~tis["sym"].isin(["NAN", "NONE", ""])].drop_duplicates("sym")
    p = tis["tissue_pvalue"].astype(float)
    l = tis["tissue_log2FC"].astype(float)
    tissue_recon = set(tis.loc[(p < P_CUT) & (l.abs() >= LFC_CUT), "sym"])
    ntrk_family = {ln.strip().upper() for ln in NTRK_FILE.read_text().splitlines() if ln.strip()}
    inter = pd.read_csv(INTER)
    inter_primary = set(inter.loc[inter["intersection_tier"].str.contains("fig5b"),
                                  "gene_symbol"].astype(str).str.upper())
    fig6b_inter = {"NTRK2", "PCSK5"}

    queries = {"U251_retained68": retained,
               "tissue_DEG_reconstruction": tissue_recon,
               "fig5b_intersection_3genes": inter_primary,
               "fig6b_intersection_2genes": fig6b_inter,
               "NTRK_family": ntrk_family}
    references = {"FOXP2_ChIP_consensus_ge2of5": consensus,
                  "FOXP2_ChIP_union_5sets": union_all,
                  "FOXP2_NEURO2A_ChIP_mouse_mapped": neuro2a_h}
    tests = [gs_test(f"{q} vs {r}", qs, rs, universe)
             for q, qs in queries.items() for r, rs in references.items()]
    tests = pd.DataFrame(tests)
    tests["fdr_bh"] = bh(tests["p_value"].values)
    tests = tests.sort_values("p_value")
    tests.to_csv(OUT / "foxp2_enrichment_tests_v1.csv", index=False)

    key_genes = sorted(inter_primary | fig6b_inter | {"FOXP2"})
    membership = pd.DataFrame({g: {k: int(g in v) for k, v in sets.items()} for g in key_genes}).T
    membership.index.name = "gene"
    membership = membership.reset_index()
    membership.to_csv(OUT / "foxp2_target_membership_key_genes_v1.csv", index=False)

    # ---------- FOXP2 own role evidence ----------------------------------
    sig = pd.read_csv(SIG_FILE)
    expr = pd.read_csv(EXPR_FILE)
    role = []
    if {"signature", "r"} <= set(sig.columns):
        for _, row in sig.iterrows():
            role.append(dict(evidence="correlation_with_signature",
                             name=row.get("signature"), value=row.get("r"),
                             stat2=row.get("p"), source=SIG_FILE.name))
    role.append(dict(evidence="fig5b_intersection_member", name="FOXP2",
                     value=("FOXP2" in inter_primary), stat2=np.nan, source=INTER.name))
    for k, v in [("n_retained68_intersect_FOXP2_consensus", len(retained & consensus)),
                 ("n_tissue_recon_intersect_FOXP2_consensus", len(tissue_recon & consensus)),
                 ("n_ntrk_family_intersect_FOXP2_consensus", len(ntrk_family & consensus))]:
        role.append(dict(evidence="gene_set_overlap", name=k, value=v, stat2=np.nan,
                         source="this script"))
    pd.DataFrame(role).to_csv(OUT / "foxp2_role_evidence_v1.csv", index=False)
    if {"sample", "FOXP2"} <= set(expr.columns):
        expr.to_csv(OUT / "foxp2_expression_by_stage_v1.csv", index=False)

    meta = pd.DataFrame([
        dict(item="universe_definition",
             value=f"union of genes annotated in {len(DBS)} local Enrichr human libraries; n={len(universe)}"),
        dict(item="ora_method", value="one-sided hypergeometric (greater), BH FDR within each database x query"),
        dict(item="foxp2_chip_sets_used", value=";".join(chimp)),
        dict(item="n_foxp2_chip_consensus_ge2", value=len(consensus)),
        dict(item="n_foxp2_chip_union", value=len(union_all)),
        dict(item="n_neuro2a_chip_mapped", value=len(neuro2a_h)),
        dict(item="ntrk2_in_neuro2a_chip", value="NTRK2" in neuro2a_h),
        dict(item="ntrk2_in_foxp2_consensus", value="NTRK2" in consensus),
        dict(item="pcsk5_in_foxp2_union", value="PCSK5" in union_all),
        dict(item="mouse_human_map_entries", value=len(m2h)),
        dict(item="python", value=sys.version.split()[0]),
        dict(item="platform", value=platform.platform()),
        *[dict(item=f"pkg_{m}", value=version(m)) for m in ("pandas", "numpy", "scipy")],
    ])
    meta.to_csv(OUT / "foxp2_function_metadata_v1.csv", index=False)

    print(set_tab.to_string(index=False))
    print("\nkey membership:")
    print(membership.to_string(index=False))
    print("\nfocused tests (top 8):")
    print(tests.head(8)[["comparison", "n_query", "n_reference", "n_overlap", "expected",
                         "p_value", "fdr_bh", "overlap_genes"]].round(4).to_string(index=False))
    print("\nORA top per database (consensus query):")
    top = ora_all[ora_all.query_set == "FOXP2_ChIP_consensus_ge2of5"].groupby("database").head(5)
    print(top[["database", "term", "n_overlap", "n_db_genes", "p_value", "fdr_bh"]]
          .round(4).to_string(index=False))
    print("\nmeta:")
    print(meta.to_string(index=False))


if __name__ == "__main__":
    main()
