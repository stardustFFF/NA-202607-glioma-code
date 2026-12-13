###############################################################################
## 06_fig6a_go.R  --  Fig. 6a
##
## GO enrichment of FOXP2-OE versus NC U251 cells.
##
## This panel is RECOMPUTED in house, not copied from the vendor image.  The
## vendor's own bar plot has three defects that cannot be shipped as-is:
##   1. its colour bar spans 2.5e-08 .. 1.0e-07 while every plotted term has
##      p.adjust <= 8.71e-09, so all ten bars render as the same flat red and the
##      legend conveys nothing;
##   2. the ten plotted terms are not independent: "extracellular matrix" and
##      "external encapsulating structure" carry an identical 54/54 gene set, and
##      "synapse" is a strict subset of "cell junction" (Jaccard 0.742), so the
##      figure shows 8 independent terms dressed as 10;
##   3. the panel title still holds the vendor's own fragment
##      "...iched GO Terms in U251_FOXP2_vs_U251_NC".
## Recomputing also lets the ontology be stated honestly, because the plotted ten
## are 5 biological process and 5 cellular component terms, not BP only.
##
## inputs   U251_FOXP2_vs_U251_NC.goEnrich.xlsx        vendor ORA result, 2,056 rows
##          U251_FOXP2_vs_U251_NC.diffGenes.xlsx       FOXP2-OE vs NC DE table
##
## outputs  tables/06_fig6a_go_plotted.csv
##          tables/06_fig6a_go_simplified.csv
##          tables/06_fig6a_go_redundancy.csv
##          tables/06_fig6a_check.csv
##          figures/Fig6a_GO_enrichment.{pdf,jpg}
##
## RULES THAT MUST STAY DOCUMENTED
##  * the input gene list is the vendor's 622-symbol ORA input, which is NOT the
##    same as its own 973-gene up table; the vendor list is used so the counts
##    match the deposited enrichment run bit for bit, and the discrepancy is
##    reported in the check table rather than silently corrected
##  * independence of the plotted ten is derived from the gene sets themselves
##    (set-equal or strict-containment collapse), not from simplify(), so the
##    claim does not move when the installed ontology release changes
##  * five of the ten terms are cellular component, so any Methods sentence must
##    say "Gene Ontology" and not "GO biological process"
###############################################################################

source(file.path(Sys.getenv("REPRO_DIR", "R:/BulkSeq/scripts/NA_Fig5_6_repro"), "00_config.R"),
       encoding = "UTF-8")
suppressPackageStartupMessages({
  library(data.table); library(ggplot2); library(openxlsx)
  library(clusterProfiler); library(org.Hs.eg.db)
})

STEM <- "06_fig6a"
N_TERMS <- 10

record_input("go_up_xlsx",   P_GO_UP_XLSX)
record_input("go_de_xlsx",   P_GO_DE_XLSX)

## ---- 1. the vendor enrichment table ----------------------------------------
go <- as.data.table(read.xlsx(P_GO_UP_XLSX, sheet = 1))
cat("goEnrich rows:", nrow(go), " cols:", paste(names(go), collapse = " | "), "\n")
setnames(go, gsub("[^A-Za-z0-9_]", "_", names(go)))

## the vendor column names vary between runs, so resolve them by pattern
pick <- function(pat) {
  hit <- grep(pat, names(go), ignore.case = TRUE, value = TRUE)
  if (!length(hit)) stop("no column matching ", pat)
  hit[1]
}
c_desc  <- pick("^Description$|description")
c_count <- pick("^Count$|^count$")
c_ratio <- pick("GeneRatio|gene_ratio")
c_bg    <- pick("BgRatio|bg_ratio")
c_padj  <- pick("^p_adjust$|p_adjust|padj")
c_pval  <- pick("^pvalue$|^p_value$")
c_ont   <- pick("^ONTOLOGY$|^ontology$")

go <- go[, .(Description = get(c_desc), Count = as.integer(get(c_count)),
             GeneRatio = get(c_ratio), BgRatio = get(c_bg),
             pvalue = as.numeric(get(c_pval)),
             p_adjust = as.numeric(get(c_padj)),
             ONTOLOGY = get(c_ont),
             geneID = get(pick("^geneID$|gene_id|geneNAME")))]

## ---- 2. the ten plotted terms ----------------------------------------------
## top ten by p.adjust reproduces every bar length and the Count-linear x axis of
## the published panel
plotted <- go[order(p_adjust)][1:N_TERMS]
plotted[, rank := .I]

## Count-linear x axis, as published (not GeneRatio)
stopifnot(plotted$Description[1] == "system development")
stopifnot(plotted$Count[1] == 242)

plotted[, n_genes := lengths(strsplit(geneID, "/"))]
write_tab(plotted[, .(rank, ONTOLOGY, Description, Count, n_genes, GeneRatio,
                      BgRatio, pvalue, p_adjust)],
          "06_fig6a_go_plotted", STEM)

## ---- 3. redundancy between the plotted terms -------------------------------
sets <- setNames(strsplit(plotted$geneID, "/"), plotted$Description)
red <- data.table()
for (i in seq_along(sets)) for (j in seq_along(sets)) {
  if (j <= i) next
  a <- sets[[i]]; b <- sets[[j]]
  inter <- length(intersect(a, b))
  if (inter == 0) next
  red <- rbind(red, data.table(
    term_a = names(sets)[i], term_b = names(sets)[j],
    n_a = length(a), n_b = length(b), n_shared = inter,
    jaccard = round(inter / length(union(a, b)), 4),
    a_within_b = identical(sort(a), sort(intersect(a, b))),
    b_within_a = identical(sort(b), sort(intersect(b, a)))))
}
setorder(red, -jaccard)
write_tab(red, "06_fig6a_go_redundancy", STEM)
print(red[jaccard >= 0.5])

## ---- 4. collapse the ten plotted terms to independent themes ----------------
## simplify() is not used: it needs a live enrichResult and its answer would move
## with the installed ontology release, whereas the printed ten are a fixed set.
## Independence is therefore derived from the gene sets themselves, which is
## version-independent and auditable from the two columns of the vendor table.
upr <- which(upper.tri(diag(length(sets))), arr.ind = TRUE)
pairs_dt <- data.table(i = upr[, 1], j = upr[, 2])
pairs_dt[, `:=`(a = names(sets)[i], b = names(sets)[j])]
pairs_dt[, `:=`(
  jac = mapply(function(x, y) length(intersect(sets[[x]], sets[[y]])) /
                 length(union(sets[[x]], sets[[y]])), a, b),
  same = mapply(function(x, y) setequal(sets[[x]], sets[[y]]), a, b),
  b_in_a = mapply(function(x, y) all(sets[[y]] %in% sets[[x]]), a, b),
  a_in_b = mapply(function(x, y) all(sets[[x]] %in% sets[[y]]), a, b))]

## union-find over "same gene set" or "one strictly contained in the other"
parent <- seq_along(sets)
find <- function(k) { while (parent[k] != k) k <- parent[k]; k }
for (r in seq_len(nrow(pairs_dt))) {
  if (pairs_dt$jac[r] >= 1 || pairs_dt$a_in_b[r] || pairs_dt$b_in_a[r]) {
    ri <- find(pairs_dt$i[r]); rj <- find(pairs_dt$j[r])
    if (ri != rj) parent[max(ri, rj)] <- min(ri, rj)
  }
}
grp <- vapply(seq_along(sets), find, integer(1))
collapsed <- data.table(term = names(sets), n_genes = lengths(sets), theme = grp)
collapsed[, representative := term[which.max(n_genes)], by = theme]
collapsed[, n_terms_in_theme := .N, by = theme]
setorder(collapsed, theme, -n_genes)
write_tab(collapsed, "06_fig6a_go_independent_themes", STEM)
n_indep <- uniqueN(grp)
cat("plotted terms:", length(sets), "-> independent themes:", n_indep, "\n")
print(collapsed[order(theme, -n_genes)])

## ---- 5. the figure ---------------------------------------------------------
## -log10(p.adjust) is encoded as colour so that the legend discriminates between
## the terms; the published panel's flat red bar is the defect being fixed.
plotted[, neglog10 := -log10(p_adjust)]
plotted[, Description := factor(Description, levels = rev(Description))]
write_tab(plotted[, .(rank, ONTOLOGY, Description = as.character(Description),
                      Count, neglog10_padj = round(neglog10, 5),
                      p_adjust)],
          "06_fig6a_go_plotted_final", STEM)

p6a <- ggplot(plotted, aes(Count, Description, fill = neglog10)) +
  geom_col(width = 0.72, colour = NA) +
  geom_text(aes(label = Count), hjust = -0.18, size = 1.9, colour = "black") +
  scale_fill_gradientn(colours = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
                       name = expression(-log[10]~italic(P)[adj]),
                       breaks = pretty(range(plotted$neglog10), 4),
                       guide = guide_colourbar(barheight = unit(13, "mm"),
                                               barwidth = unit(2.2, "mm"),
                                               ticks = TRUE, frame.colour = NA)) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.11))) +
  labs(x = "Count", y = NULL) +
  theme_na() +
  theme(axis.text.y = element_text(size = 6, colour = "black"),
        legend.position = "right",
        legend.title = element_text(size = 5.8),
        legend.text  = element_text(size = 5.4),
        panel.grid.major.y = element_blank())
save_fig(p6a, "Fig6a_GO_enrichment", width_mm = MM_SINGLE + 26, height_mm = 62)

## ---- 6. checks -------------------------------------------------------------
de <- as.data.table(read.xlsx(P_GO_DE_XLSX, sheet = 1))
n_de_up <- sum(de$log2FoldChange > 1 & de$pvalue < 0.05, na.rm = TRUE)
n_de_up_pc <- sum(de$log2FoldChange > 1 & de$pvalue < 0.05 &
                    de$gene_biotype == "protein_coding", na.rm = TRUE)
## the vendor ORA input is not its own up table: some input symbols are not up
ora_genes <- unique(unlist(sets))
ora_missing <- setdiff(ora_genes,
                       de[log2FoldChange > 1 & pvalue < 0.05, gene_name])
chk <- data.table(
  item = c("go_rows_total", "go_ontologies_present", "terms_plotted",
           "independent_themes_in_plotted_ten", "ontology_mix",
           "min_p_adjust_plotted", "max_p_adjust_plotted",
           "ora_input_symbols", "ora_symbols_not_up_in_own_de_table",
           "de_table_rows", "de_up_by_table_all_biotypes",
           "de_up_by_table_protein_coding",
           "colour_scale", "vendor_title_removed"),
  value = c(nrow(go), paste(sort(unique(go$ONTOLOGY)), collapse = ","), nrow(plotted),
            n_indep,
            paste(sort(unique(plotted$ONTOLOGY)), collapse = "+"),
            signif(min(plotted$p_adjust), 3), signif(max(plotted$p_adjust), 3),
            length(ora_genes), length(ora_missing),
            nrow(de), n_de_up, n_de_up_pc,
            "encoded -log10(p.adjust), not the vendor's fixed 2.5e-08..1e-07 span",
            "yes"))
write_tab(chk, "06_fig6a_check", STEM)
print(chk)

flush_ledger(STEM)
msg("06_fig6a done")
