#!/usr/bin/env python
"""
fig6 support (human arm, step 1): one-pass extraction of the gene panel and the
per-sample QC metrics from the two bulk human glioma cohorts that exist locally.

Cohorts
  GLASS      R:\\GLASS\\resource\\gene_tpm_matrix_all_samples.tsv  (longitudinal,
             primary -> recurrence, per-patient pairs; clinic_infor.csv carries
             IDH status, grade, RT/TMZ, surgical interval)
  CGGA 693   D:\\wisp-sci\\ScMice\\data\\external\\CGGA\\...\\CGGA.mRNAseq_693.RSEM-genes
             + clinical (PRS_type Primary/Recurrent, Grade, IDH, RT/TMZ)

This script deliberately does NOT define a program score. It only fixes the
gene panel and dumps per-sample values, so any score definition can be applied
afterwards without re-reading the 122 MB matrix.

Panel (written out as an auditable membership table)
  NTRK_signalling_reactome   R:\\REACTOME_SIGNALING_BY_NTRKS.v2026.1.Hs.tsv
  nervous_system_development R:\\NERVOUS_SYSTEM_DEVELOPMENT.v2026.1.Hs.txt
  ntrk_receptors             NTRK1 / NTRK2 / NTRK3
  neurotrophin_ligands       NGF / BDNF / NTF3 / NTF4
  foxp2_axis                 FOXP2
  neural_content_control     neuronal + astro + oligo + myeloid markers
                             (bulk NTRK abundance is contaminated by normal brain)
  rtk_negative_control       other RTKs, for a specificity check
  random_null_pool           expression-stratified sample of the source matrices'
                             own genes (10 mean-expression deciles x 200 genes per
                             cohort), with the expression values kept, so the
                             analysis step can build an expression-matched null

No cell-line "87" data is read or produced anywhere in this module.

Outputs -> newAnno/results/tables/ntrk2_focus_v1/human_layer_v1/
  human_panel_genes_v1.csv                  panel membership table
  glass_panel_samples_v1.csv                samples x panel genes (TPM)
  glass_sample_qc_v1.csv                    per-sample column sum + n genes TPM>1
  glass_sample_metadata_v1.csv              mapped clinic fields
  glass_receptor_pairs_v1.csv               TP -> R* pairs usable for the panel
  cgga693_panel_samples_v1.csv              samples x panel genes (RSEM)
  cgga693_sample_qc_v1.csv
  cgga693_sample_metadata_v1.csv
  human_layer_extract_meta_v1.json          provenance (sha256 of every input)
"""

from __future__ import annotations

import hashlib
import json
import pathlib
import random

import numpy as np
import pandas as pd

OUT = pathlib.Path(r"D:\wisp-sci\ScMice\newAnno\results\tables\ntrk2_focus_v1\human_layer_v1")
OUT.mkdir(parents=True, exist_ok=True)

GLASS_DIR = pathlib.Path(r"R:\GLASS\resource")
GLASS_TPM = GLASS_DIR / "gene_tpm_matrix_all_samples.tsv"
GLASS_CLIN = GLASS_DIR / "clinic_infor.csv"
GLASS_PAIRS = GLASS_DIR / "tumor_pairs.tsv"

CGGA_DIR = pathlib.Path(r"D:\wisp-sci\ScMice\data\external\CGGA\CGGA")
CGGA_EXPR = CGGA_DIR / "mRNAseq_693_expr" / "CGGA.mRNAseq_693.RSEM-genes.20200506.txt"
CGGA_CLIN = CGGA_DIR / "mRNAseq_693" / "CGGA.mRNAseq_693_clinical.20200506.txt"

REACTOME = pathlib.Path(r"R:\REACTOME_SIGNALING_BY_NTRKS.v2026.1.Hs.tsv")
NSD = pathlib.Path(r"R:\NERVOUS_SYSTEM_DEVELOPMENT.v2026.1.Hs.txt")

NULL_POOL_SIZE = 2000   # expression-stratified random pool, per cohort
NULL_SEED = 20261001
CHUNK = 4000            # matrix rows per chunk; the file is read twice
RECEPTORS = ["NTRK1", "NTRK2", "NTRK3"]
LIGANDS = ["NGF", "BDNF", "NTF3", "NTF4"]
NEURAL_CONTROL = ["RBFOX3", "SYT1", "SNAP25", "MAP2", "NEFL", "NEFM", "GRIN1",
                  "GFAP", "ALDH1L1", "AQP4", "SLC1A2", "SLC1A3",
                  "MBP", "PLP1", "MOBP", "CLDN11", "MAG",
                  "P2RY12", "CX3CR1", "TMEM119", "PTPRC", "AIF1", "CD68",
                  "CD14", "C1QA", "CSF1R"]
RTK_CONTROL = ["EGFR", "PDGFRA", "MET", "FGFR1", "FGFR3", "IGF1R", "ALK", "ROS1",
               "ERBB2", "KIT", "RET", "AXL", "MERTK", "CSF1R", "FLT1", "KDR",
               "TEK", "EPHA2", "EPHB2", "DDR1", "LTK", "MUSK"]


def sha16(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()[:16]


def read_symbol_list(path: pathlib.Path) -> list[str]:
    """One symbol per line; tolerate a possible trailing set name column."""
    out = []
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        tok = line.strip().split("\t")[0].strip().strip('"')
        if tok and tok.upper() != "GENE_NAME":
            out.append(tok.upper())
    return sorted(set(out))


def build_panel() -> pd.DataFrame:
    sets: dict[str, list[str]] = {
        "NTRK_signalling_reactome": read_symbol_list(REACTOME),
        "nervous_system_development": read_symbol_list(NSD),
        "ntrk_receptors": RECEPTORS,
        "neurotrophin_ligands": LIGANDS,
        "foxp2_axis": ["FOXP2"],
        "neural_content_control": NEURAL_CONTROL,
        "rtk_negative_control": RTK_CONTROL,
    }
    rows = []
    for name, genes in sets.items():
        for g in genes:
            rows.append(dict(set_name=name, gene=g))
    df = pd.DataFrame(rows)
    # a gene can sit in several sets; keep one row per (set, gene)
    return df.drop_duplicates()


def scan(path: pathlib.Path, annotated: set[str], sep: str = "\t",
         symbol_col: str | None = None):
    """Pass 1: per-gene mean expression for every symbol, the annotated panel rows,
    and the per-sample QC metrics."""
    header = path.open("r", encoding="utf-8", errors="replace").readline().rstrip("\n")
    cols = header.split(sep)
    if symbol_col is None:
        symbol_col = cols[0]
    samples = [c.strip().strip('"') for c in cols[1:]]

    keep: dict[str, np.ndarray] = {}
    means: dict[str, tuple[float, int]] = {}
    col_sum = np.zeros(len(samples), dtype=np.float64)
    n_det = np.zeros(len(samples), dtype=np.int64)
    n_genes = 0
    dup_symbols: list[str] = []

    reader = pd.read_csv(path, sep=sep, chunksize=CHUNK, dtype=str,
                         keep_default_na=False, na_values=["", "NA"])
    for chunk in reader:
        sym = chunk.iloc[:, 0].astype(str).str.strip().str.strip('"').str.upper()
        mat = chunk.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float32)
        col_sum += np.nansum(mat, axis=0, dtype=np.float64)
        n_det += np.nansum(mat > 1, axis=0)
        row_mean = np.nanmean(mat, axis=1)
        for i_, s in enumerate(sym.values):
            n_genes += 1
            acc, cnt = means.get(s, (0.0, 0))
            v = float(row_mean[i_])
            if np.isfinite(v):
                means[s] = (acc + v, cnt + 1)
            else:
                means.setdefault(s, (0.0, 0))
        for i_, s in enumerate(sym.values):
            if s in annotated:
                if s in keep:
                    dup_symbols.append(s)
                keep[s] = mat[i_]
    return samples, keep, means, col_sum, n_det, n_genes, sorted(set(dup_symbols))


def draw_pool(means: dict[str, tuple[float, int]], annotated: set[str],
              n_bins: int = 10, per_bin: int = int(NULL_POOL_SIZE / 10)) -> list[str]:
    """Pass-1b: expression-stratified null pool. Genes are sampled from the same
    mean-expression deciles that the annotated panel occupies, so the analysis step
    can build an expression-matched null without having to reach outside the matrix."""
    mean_of = {g: a / c for g, (a, c) in means.items() if c}
    ann_means = np.array([mean_of[g] for g in sorted(annotated) if g in mean_of])
    if len(ann_means) < 10:
        return []
    edges = np.quantile(ann_means, np.linspace(0, 1, n_bins + 1))
    edges[0], edges[-1] = -np.inf, np.inf
    rng = random.Random(NULL_SEED)
    pool: list[str] = []
    for b in range(n_bins):
        lo, hi = edges[b], edges[b + 1]
        cand = [g for g, m in mean_of.items()
                if g not in annotated and lo <= m < hi and m > 0]
        if not cand:
            continue
        rng.shuffle(cand)
        pool.extend(cand[:per_bin])
    return pool


def collect(path: pathlib.Path, wanted: set[str], sep: str = "\t") -> dict[str, np.ndarray]:
    """Pass 2: pull the expression row of every pool gene."""
    out: dict[str, np.ndarray] = {}
    reader = pd.read_csv(path, sep=sep, chunksize=CHUNK, dtype=str,
                         keep_default_na=False, na_values=["", "NA"])
    for chunk in reader:
        sym = chunk.iloc[:, 0].astype(str).str.strip().str.strip('"').str.upper()
        hit = np.isin(sym.values, list(wanted))
        if not hit.any():
            continue
        mat = chunk.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float32)
        for i_ in np.flatnonzero(hit):
            out[sym.values[i_]] = mat[i_]
    return out


def extract(path: pathlib.Path, annotated: set[str], sep: str = "\t",
            symbol_col: str | None = None):
    """Panel rows + expression-matched null pool + per-sample QC, with the pool
    expression values actually kept (the earlier version sampled pool symbols but
    dropped their rows, so the analysis step had nothing to draw from)."""
    samples, keep, means, col_sum, n_det, n_genes, dups = scan(
        path, annotated, sep, symbol_col)
    pool = draw_pool(means, set(keep))
    pool_rows = collect(path, set(pool))
    print("  pool: %d genes sampled, %d rows recovered" % (len(pool), len(pool_rows)))
    keep.update(pool_rows)
    panel_df = pd.DataFrame({g: keep[g] for g in sorted(keep)}, index=samples)
    panel_df.index.name = "sample"
    qc = pd.DataFrame(dict(sample=samples, matrix_col_sum=col_sum,
                           n_genes_tpm_gt1=n_det))
    info = dict(n_samples=len(samples), n_genes_in_matrix=n_genes,
                n_panel_genes_found=len(set(keep) - set(pool_rows)),
                n_pool_genes_found=len(pool_rows),
                duplicate_symbols=dups)
    return panel_df, qc, sorted(pool_rows), info



def glass_metadata() -> tuple[pd.DataFrame, pd.DataFrame]:
    clin = pd.read_csv(GLASS_CLIN, dtype=str)
    pairs = pd.read_csv(GLASS_PAIRS, sep="\t", dtype=str)
    clin["sample_barcode"] = clin["sample_barcode"].fillna("").str.strip()
    clin = clin[clin.sample_barcode.ne("") & clin.sample_barcode.ne("NA")]
    keep = ["case_barcode", "sample_barcode", "surgery_number", "surgical_interval_mo",
            "histology", "grade", "idh_status", "codel_status", "who_classification",
            "mgmt_methylation", "treatment_tmz", "treatment_radiotherapy",
            "treatment_concurrent_tmz", "treatment_radiation_dose_gy",
            "treatment_alkylating_agent", "surgery_indication"]
    clin = clin[keep].drop_duplicates("sample_barcode")
    return clin, pairs


def glass_barcode(colname: str) -> str | None:
    v = colname.split(".")
    return "-".join(v[:4]) if len(v) >= 4 else None


def main() -> int:
    panel = build_panel()
    # the expression-stratified null pool is drawn from the source matrices
    # themselves (see draw_pool), so it is not part of the annotated panel
    base_genes = set(panel.gene)

    # ---------------- GLASS ------------------------------------------------
    print("GLASS: reading", GLASS_TPM)
    g_panel, g_qc, g_pool, g_info = extract(GLASS_TPM, base_genes)
    print("  ->", g_info)
    g_panel.index = [glass_barcode(c) or c for c in g_panel.index]
    # several matrix columns can collapse to one barcode (repeat aliquots of the
    # same sample type) -> average them instead of silently dropping
    n_before = len(g_panel)
    g_panel = g_panel.groupby(level=0).mean()
    g_info["collapsed_columns"] = int(n_before - len(g_panel))

    clin, pairs = glass_metadata()
    meta_cols = [c for c in clin.columns if c != "sample_barcode"]
    g_meta = (pd.DataFrame({"sample_barcode": g_panel.index})
              .merge(clin, on="sample_barcode", how="left"))
    g_meta.insert(0, "in_clinic", g_meta[meta_cols[0]].notna())

    pairs_use = pairs[(pairs.sample_type_a == "TP") &
                      (pairs.sample_type_b.str.startswith("R", na=False))].copy()
    pairs_use["primary_sample_barcode"] = pairs_use.case_barcode + "-" + pairs_use.sample_type_a
    pairs_use["recurrent_sample_barcode"] = pairs_use.case_barcode + "-" + pairs_use.sample_type_b
    have = set(g_panel.index)
    pairs_use["primary_in_panel"] = pairs_use.primary_sample_barcode.isin(have)
    pairs_use["recurrent_in_panel"] = pairs_use.recurrent_sample_barcode.isin(have)
    pairs_use = pairs_use[pairs_use.primary_in_panel & pairs_use.recurrent_in_panel]
    idh = clin.set_index("sample_barcode").idh_status
    pairs_use["primary_idh_status"] = pairs_use.primary_sample_barcode.map(idh)
    pairs_use["recurrent_idh_status"] = pairs_use.recurrent_sample_barcode.map(idh)
    pairs_use["recurrent_in_clinic"] = pairs_use.recurrent_sample_barcode.isin(idh.index)
    g_pairs = pairs_use[["case_barcode", "tumor_pair_barcode", "primary_sample_barcode",
                         "recurrent_sample_barcode", "sample_type_b", "surgical_interval_mo",
                         "primary_idh_status", "recurrent_idh_status", "recurrent_in_clinic"]] \
        .rename(columns={"sample_type_b": "recurrence_type"}).reset_index(drop=True)

    # ---------------- CGGA 693 --------------------------------------------
    print("CGGA693: reading", CGGA_EXPR)
    c_panel, c_qc, c_pool, c_info = extract(CGGA_EXPR, base_genes,
                                            symbol_col="Gene_Name")
    print("  ->", c_info)
    c_clin = pd.read_csv(CGGA_CLIN, sep="\t", dtype=str)
    c_clin = c_clin.rename(columns={"Censor (alive=0; dead=1)": "Censor",
                                    "Radio_status (treated=1;un-treated=0)": "Radio_status",
                                    "Chemo_status (TMZ treated=1;un-treated=0)": "Chemo_status"})
    c_meta = pd.DataFrame({"sample": c_panel.index}).merge(
        c_clin, left_on="sample", right_on="CGGA_ID", how="left").drop(columns=["CGGA_ID"])

    # ---------------- panel membership -----------------------------------
    found_glass = set(g_panel.columns)
    found_cgga = set(c_panel.columns)
    all_found = found_glass | found_cgga
    panel = panel[panel.gene.isin(all_found)].copy()
    panel["in_glass"] = panel.gene.isin(found_glass)
    panel["in_cgga693"] = panel.gene.isin(found_cgga)
    panel["in_both"] = panel.in_glass & panel.in_cgga693
    pool_all = sorted(set(g_pool) | set(c_pool))
    null_rows = pd.DataFrame(dict(set_name="random_null_pool", gene=pool_all,
                                  in_glass=[g in found_glass for g in pool_all],
                                  in_cgga693=[g in found_cgga for g in pool_all],
                                  in_both=[g in found_glass and g in found_cgga
                                           for g in pool_all]))
    panel = pd.concat([panel, null_rows], ignore_index=True)
    panel = panel[~panel.duplicated(["set_name", "gene"])]
    panel["is_receptor_or_ligand"] = panel.gene.isin(RECEPTORS + LIGANDS + ["FOXP2"])
    panel.to_csv(OUT / "human_panel_genes_v1.csv", index=False, encoding="utf-8-sig")

    # ---------------- write -------------------------------------------------
    g_panel.to_csv(OUT / "glass_panel_samples_v1.csv", encoding="utf-8-sig")
    g_qc.to_csv(OUT / "glass_sample_qc_v1.csv", index=False, encoding="utf-8-sig")
    g_meta.to_csv(OUT / "glass_sample_metadata_v1.csv", index=False, encoding="utf-8-sig")
    g_pairs.to_csv(OUT / "glass_receptor_pairs_v1.csv", index=False, encoding="utf-8-sig")
    c_panel.to_csv(OUT / "cgga693_panel_samples_v1.csv", encoding="utf-8-sig")
    c_qc.to_csv(OUT / "cgga693_sample_qc_v1.csv", index=False, encoding="utf-8-sig")
    c_meta.to_csv(OUT / "cgga693_sample_metadata_v1.csv", index=False, encoding="utf-8-sig")

    meta = dict(
        module="stage11_ntrk2_focus/human arm, step 1 (extraction only)",
        cohorts=dict(
            glass=dict(samples=g_info["n_samples"], genes=g_info["n_genes_in_matrix"],
                       panel_genes_found=g_info["n_panel_genes_found"],
                       duplicate_symbols=g_info["duplicate_symbols"],
                       collapsed_columns=g_info["collapsed_columns"],
                       unit="TPM", source=str(GLASS_TPM), sha256_16=sha16(GLASS_TPM)),
            cgga693=dict(samples=c_info["n_samples"], genes=c_info["n_genes_in_matrix"],
                         panel_genes_found=c_info["n_panel_genes_found"],
                         duplicate_symbols=c_info["duplicate_symbols"],
                         unit="RSEM expected_count/TMP-like",
                         source=str(CGGA_EXPR), sha256_16=sha16(CGGA_EXPR)),
        ),
        panel_inputs={str(p): sha16(p) for p in (REACTOME, NSD)},
        clinic_inputs={str(GG): sha16(GG) for GG in (GLASS_CLIN, GLASS_PAIRS, CGGA_CLIN)},
        glass_pairs=dict(
            total_pairs_in_file=int(len(pairs)),
            tp_vs_r_pairs=int(((pairs.sample_type_a == "TP") &
                               pairs.sample_type_b.str.startswith("R", na=False)).sum()),
            pairs_with_panel_on_both_sides=int(len(g_pairs)),
            by_recurrence=g_pairs.recurrence_type.value_counts().to_dict(),
            by_idh=g_pairs.primary_idh_status.value_counts(dropna=False).to_dict()),
        notes=[
            "program score is NOT defined here; this step is definition-independent",
            "bulk NTRK abundance is confounded by normal brain content -> neural_content_control set",
            "random_null_pool is an expression-stratified sample of the source matrices' own "
            "the expression-matched null set is drawn from it in the analysis step",
            "hGBMscRNA (GSE131928 counts, GSE305549 2-sample tar) is not usable locally: "
            "GSE131928 ships annotation only",
            "glass_sample_qc_v1.csv is per matrix column (pre-collapse); "
            "glass_panel_samples_v1.csv is per collapsed sample_barcode",
            "cell-line 87 data is not read or produced anywhere in this module",
        ],
    )
    (OUT / "human_layer_extract_meta_v1.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")

    # ---------------- console preview -------------------------------------
    print("=" * 96)
    print("PANEL: %d rows | genes in both cohorts: %d"
          % (len(panel), int(panel.loc[panel.set_name != "random_null_pool", "in_both"].sum())))
    print(panel[panel.set_name != "random_null_pool"]
          .groupby("set_name")[["in_glass", "in_cgga693", "in_both"]].sum().to_string())
    miss = panel[(panel.set_name == "ntrk_receptors") & (~panel.in_glass)]
    print("\nreceptor/ligand availability:")
    for g in RECEPTORS + LIGANDS + ["FOXP2"]:
        print("  %-6s glass=%s cgga693=%s" % (g, g in found_glass, g in found_cgga))

    prev = g_panel[RECEPTORS].astype(float)
    prev["sample_barcode"] = prev.index
    prev = prev.merge(clin[["sample_barcode", "idh_status", "grade"]],
                      on="sample_barcode", how="left")
    print("\nGLASS receptors, median TPM by IDH x grade (all samples):")
    print(prev.groupby(["idh_status", "grade"])[RECEPTORS].median().round(2).to_string())

    cprev = c_panel[RECEPTORS].astype(float).reset_index()
    cprev = cprev.merge(c_meta[["sample", "PRS_type", "Grade", "IDH_mutation_status"]],
                        on="sample", how="left")
    w = cprev[(cprev.IDH_mutation_status == "Wildtype") & (cprev.Grade == "WHO IV")]
    print("\nCGGA693 IDHwt WHO IV receptors, median RSEM by PRS_type (n=%d):" % len(w))
    print(w.groupby("PRS_type")[RECEPTORS].median().round(2).to_string())

    print("\nGLASS pairs usable on the panel: %d" % len(g_pairs))
    print(g_pairs.groupby(["primary_idh_status", "recurrence_type"]).size().to_string())
    print("\nDONE ->", OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
