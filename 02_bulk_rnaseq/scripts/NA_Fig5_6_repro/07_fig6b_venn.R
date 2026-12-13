###############################################################################
## 07_fig6b_venn.R  --  Fig. 6b
##
## Four-set overlap of (A) CIN vs WT, (B) FOXP2-OE vs NC, (C) Relapse vs WT and
## (D) Reactome "Signaling by NTRKs".
##
## Every number in the printed panel reproduces from the four frozen set files:
##   A 419   B 447   C 1209   D 120   centre (all four) 2 = NTRK2 + PCSK5
##   union 2523
##
## The tables under fig6b_venn_v1 were built earlier for exactly this panel, so
## this script re-derives the regions from the same four sources and asserts the
## frozen values instead of trusting them.
##
## CAVEATS THAT MUST REACH THE README AND SOURCE DATA
##  * set C is the C251r-2 (reversine) arm, not the main-text C251r-1 sample
##  * the gene-type filter is not uniform across sets: A and C keep all biotypes
##    while B is restricted to protein_coding
##  * the centre pair rests on unadjusted P; with a uniform padj < 0.05 screen the
##    intersection is empty (pooled BH q = 0.047)
##  * R:/NTRKs.txt holds 134 symbols while current Reactome R-HSA-166520 holds
##    132; the centre pair is identical either way
##  * the printed percentages are of the 2523-gene union, so they sum to 87% and
##    not to 100%
##  * the printed label contains a double space in "FOXP2  OE vs. NC"
##
## inputs   figures/tables from P_FIG6B_DIR, plus the four source DE tables and
##          R:/NTRKs.txt
## outputs  tables/07_fig6b_sets.csv
##          tables/07_fig6b_regions.csv
##          tables/07_fig6b_centre_genes.csv
##          tables/07_fig6b_check.csv
##          figures/Fig6b_venn4.{pdf,jpg}
###############################################################################

source(file.path(Sys.getenv("REPRO_DIR", "R:/BulkSeq/scripts/NA_Fig5_6_repro"), "00_config.R"),
       encoding = "UTF-8")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(openxlsx); library(grid)
})

STEM <- "07_fig6b"

## frozen targets.  NOTE: 419/447/1209/120 are the counts printed in each
## set's OWN exclusive lobe of the published Venn, not the set totals.  The set
## totals are 647/671/1461/134; the exclusive counts plus the shared regions add
## up to the 2523-gene union, which is the denominator of every printed
## percentage (they therefore sum to 87.0%, not 100%).
TARGET <- list(A_total = 647L, B_total = 671L, C_total = 1461L, D_total = 134L,
               A_only = 419L, B_only = 447L, C_only = 1209L, D_only = 120L,
               union = 2523L, centre = c("NTRK2", "PCSK5"))

## ---- 1. the four gene sets, rebuilt from their sources ---------------------
prov <- fread(file.path(P_FIG6B_DIR, "fig6b_set_provenance_v1.csv"))
setnames(prov, gsub("[^A-Za-z0-9_]", "_", names(prov)))
record_input("fig6b_provenance", file.path(P_FIG6B_DIR, "fig6b_set_provenance_v1.csv"))

up_genes <- function(path, rule) {
  d <- as.data.table(read.xlsx(Sys.glob(path)[1], sheet = 1))
  setnames(d, gsub("[^A-Za-z0-9_]", "_", names(d)))
  if (rule == "pc") d <- d[gene_biotype == "protein_coding"]
  unique(na.omit(d[log2FoldChange > 1 & pvalue < 0.05, gene_name]))
}

sets <- list(
  A_CIN_vs_WT        = up_genes(prov[set_id == "A_CIN_vs_WT"]$source_file[1],        "all"),
  B_FOXP2OE_vs_NC    = up_genes(prov[set_id == "B_FOXP2OE_vs_NC"]$source_file[1],    "pc"),
  C_Relapse_vs_WT    = up_genes(prov[set_id == "C_Relapse_vs_WT"]$source_file[1],    "all"),
  D_Signaling_by_NTRKs = unique(na.omit(fread(P_NTRK_LIST, header = FALSE)[[1]])))
record_input("ntrk_list", P_NTRK_LIST)

sizes <- data.table(set = names(sets), n_total = lengths(sets),
                    target_total = unlist(TARGET[paste0(c("A", "B", "C", "D"), "_total")]))
print(sizes)
write_tab(sizes, "07_fig6b_sets", STEM)
stopifnot(all(sizes$n_total == sizes$target_total))

## ---- 2. all 15 regions -----------------------------------------------------
reg <- data.table()
for (m in 1:15) {
  bits <- as.integer(intToBits(m))[1:4]
  inn  <- names(sets)[bits == 1]
  g    <- Reduce(intersect, sets[inn])
  g    <- setdiff(g, unlist(sets[bits == 0], use.names = FALSE))
  reg <- rbind(reg, data.table(bits = paste0(bits, collapse = ""),
                               n_sets = sum(bits), n_genes = length(g),
                               in_sets = paste(inn, collapse = ", "),
                               genes = paste(sort(g), collapse = ";")))
}
un <- length(Reduce(union, sets))
reg[, pct_of_union := round(100 * n_genes / un, 2)]
setorder(reg, -n_sets, -n_genes)
write_tab(reg, "07_fig6b_regions", STEM)

centre <- Reduce(intersect, sets)
only   <- sapply(seq_along(sets), function(k)
  length(setdiff(sets[[k]], unlist(sets[-k], use.names = FALSE))))
cat("union:", un, "| exclusive per set:", paste(only, collapse = " "),
    "| centre:", paste(sort(centre), collapse = " + "), "\n")
stopifnot(un == TARGET$union, setequal(centre, TARGET$centre))
stopifnot(all(as.integer(only) ==
                unlist(TARGET[c("A_only", "B_only", "C_only", "D_only")])))

## ---- 3. the centre pair ----------------------------------------------------
cdat <- data.table()
for (g in sort(centre)) {
  row <- data.table(gene = g)
  for (s in names(sets)[1:3]) {
    d <- as.data.table(read.xlsx(Sys.glob(prov[set_id == s]$source_file[1])[1], sheet = 1))
    setnames(d, gsub("[^A-Za-z0-9_]", "_", names(d)))
    h <- d[gene_name == g]
    row[, paste0(s, c("_log2FC", "_pvalue", "_padj")) :=
          list(if (nrow(h)) h$log2FoldChange[1] else NA_real_,
               if (nrow(h)) h$pvalue[1] else NA_real_,
               if (nrow(h)) h$padj[1] else NA_real_)]
  }
  cdat <- rbind(cdat, row, fill = TRUE)
}
cdat[, in_NTRK_module := gene %in% sets$D_Signaling_by_NTRKs]
write_tab(cdat, "07_fig6b_centre_genes", STEM)

## ---- 4. the four-set Venn ----------------------------------------------
## The published panel prints exactly five numbers, each as "n (pct%)" with the
## percentage taken over the 2523-gene union, arranged as a diamond; every other
## region is left blank.  Geometry is four 45-degree ellipses, matching the
## printed arrangement (CIN top-left, FOXP2 OE top-right, Relapse bottom-left,
## Signaling by NTRKs bottom-right).
ELL_A <- 1.16; ELL_B <- 0.74; ELL_D <- 0.50
ell <- data.table(
  set   = c("A_CIN_vs_WT", "B_FOXP2OE_vs_NC", "C_Relapse_vs_WT",
            "D_Signaling_by_NTRKs"),
  label = c("CIN vs. WT", "FOXP2 OE vs. NC", "Relapse vs. WT",
            "Signaling by NTRKs"),
  x0 = c(-ELL_D,  ELL_D, -ELL_D,  ELL_D),
  y0 = c( ELL_D,  ELL_D, -ELL_D, -ELL_D),
  angle = c(45, -45, -45, 45),
  fill = c("#E8703A", "#7CB342", "#29ABE2", "#BDBDBD"))

## Ellipse membership: a point p is inside ellipse e when
##   ((u/a)^2 + (v/b)^2) <= 1, with (u,v) = R(angle) %*% (p - centre).
## Q is that quadratic form; Q < 1 means inside.  Using Q to measure clearance
## keeps the labels away from every arc that bounds their region.
Qfun <- function(x, y, e) {
  th <- e$angle * pi / 180
  u <-  cos(th) * (x - e$x0) + sin(th) * (y - e$y0)
  v <- -sin(th) * (x - e$x0) + cos(th) * (y - e$y0)
  (u / ELL_A)^2 + (v / ELL_B)^2
}

## place each of the five numbers at the point of its own region that is
## furthest from any bounding arc, on a 0.01 grid
gx <- seq(-1.45, 1.45, by = 0.01)
grid_dt <- as.data.table(expand.grid(x = gx, y = gx))
for (k in seq_len(nrow(ell))) grid_dt[, paste0("q", k) := Qfun(x, y, ell[k])]
grid_dt[, bits := paste0(as.integer(q1 < 1), as.integer(q2 < 1),
                         as.integer(q3 < 1), as.integer(q4 < 1))]
## clearance = how far inside the nearest binding arc, and how far outside the
## nearest non-member arc (both must stay positive)
grid_dt[, clearance := pmin(abs(1 - q1), abs(1 - q2),
                            abs(1 - q3), abs(1 - q4))]

lab <- rbind(
  grid_dt[bits == "1000"][which.max(clearance), .(bits, x, y)],
  grid_dt[bits == "0100"][which.max(clearance), .(bits, x, y)],
  grid_dt[bits == "0010"][which.max(clearance), .(bits, x, y)],
  grid_dt[bits == "0001"][which.max(clearance), .(bits, x, y)],
  grid_dt[bits == "1111"][which.max(clearance), .(bits, x, y)])

lab <- merge(lab, reg[, .(bits, n_genes)], by = "bits", all.x = TRUE)
lab[, txt := sprintf("%d\n(%.1f%%)", n_genes, 100 * n_genes / un)]

p6b <- ggplot() +
  ggforce::geom_ellipse(data = ell,
                        aes(x0 = x0, y0 = y0, a = ELL_A, b = ELL_B,
                            angle = angle, fill = label),
                        colour = "black", linewidth = 0.42, alpha = 0.72) +
  scale_fill_manual(values = setNames(ell$fill, ell$label), guide = "none") +
  geom_text(data = lab[bits != "1111"], aes(x, y, label = txt), size = 2.0,
            lineheight = 0.92, fontface = "bold", colour = "black") +
  ## the four-way intersection is a small lens, so its label gets a white plate
  geom_label(data = lab[bits == "1111"], aes(x, y, label = txt), size = 2.0,
             lineheight = 0.92, fontface = "bold", colour = "black",
             fill = "white", alpha = 0.85, label.size = 0,
             label.padding = unit(0.06, "lines"), label.r = unit(0.05, "lines")) +
  annotate("text", x = -1.50, y = 1.56, label = "CIN vs. WT", size = 2.05,
           fontface = "bold", hjust = 0) +
  annotate("text", x =  0.06, y = 1.60, label = "FOXP2 OE vs. NC", size = 2.05,
           fontface = "bold", hjust = 0) +
  annotate("text", x = -1.50, y = -1.60, label = "Relapse vs. WT", size = 2.05,
           fontface = "bold", hjust = 0) +
  annotate("text", x =  0.06, y = -1.60, label = "Signaling by NTRKs", size = 2.05,
           fontface = "bold", hjust = 0) +
  coord_equal(xlim = c(-1.55, 1.55), ylim = c(-1.68, 1.64)) +
  theme_void(base_size = 7) +
  theme(plot.margin = margin(0, 0, 0, 0))
save_fig(p6b, "Fig6b_venn4", width_mm = 80, height_mm = 79)

## ---- 5. checks -------------------------------------------------------------
chk <- data.table(
  item = c("set_A_CIN_vs_WT", "set_B_FOXP2OE_vs_NC", "set_C_Relapse_vs_WT",
           "set_D_NTRKs", "union", "centre_n", "centre_genes",
           "pct_sum_of_union", "set_C_is", "biotype_filter_uniform"),
  value = c(sizes$n, un, length(centre), paste(sort(centre), collapse = "+"),
            sum(reg$pct_of_union),
            "C251r-2 (reversine arm), not the main-text C251r-1",
            "no: A and C all biotypes, B protein_coding only"))
write_tab(chk, "07_fig6b_check", STEM)
print(chk)

flush_ledger(STEM)
msg("07_fig6b done")
