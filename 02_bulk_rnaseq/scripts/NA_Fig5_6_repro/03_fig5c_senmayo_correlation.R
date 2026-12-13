###############################################################################
## 03_fig5c_senmayo_correlation.R
## Fig. 5c  |  FOXP2 expression versus the SenMayo senescence score across the
##             12 U251-stage samples (WT / CIN / Treat / Relapse).
## input   : vst_matrix_251_4groups.csv          (expression)
##           sample_metadata_251_4groups.csv     (stage labels)
##           resource/geneset/geneset.csv        (SAUL_SEN_MAYO membership)
## rule    : score(sample) = mean VST expression over the SenMayo genes detected
##           in the matrix (n = 95 of 125 member genes); x = FOXP2 VST;
##           PRIMARY statistic = Spearman rho. The printed panel labels it "R",
##           but 0.671 / 0.02044 is exactly the Spearman statistic and its
##           t-approximation P at n = 12; Pearson gives 0.714 / 0.0091 and
##           does NOT reproduce the panel, so it is kept only as a labelled
##           sensitivity row.
## output  : tables/03_fig5c_senmayo_scores.csv   per-sample x, y, stage
##           tables/03_fig5c_correlation.csv      rho / R, P, n, method
##           figures/Fig5c_senmayo_correlation.{pdf,jpg}
###############################################################################
source(file.path("R:/BulkSeq/scripts/NA_Fig5_6_repro", "00_config.R"))
STEM <- "03_fig5c"

record_input("vst_matrix_251",      P_VST)
record_input("sample_metadata_251", P_META)
record_input("geneset_library",     P_GENESET)

vst  <- data.table::fread(P_VST)
meta <- data.table::fread(P_META)
gs   <- data.table::fread(P_GENESET)

samples <- meta$sample
stopifnot(all(samples %in% names(vst)))

mat <- as.matrix(vst[, ..samples]); rownames(mat) <- vst$gene_name
mat <- mat[!duplicated(rownames(mat)), , drop = FALSE]
if (!"FOXP2" %in% rownames(mat)) stop("FOXP2 absent from the VST matrix")

## ---- 1. SenMayo membership --------------------------------------------------
stopifnot(SENMAYO_COL %in% names(gs))
senmayo <- unique(toupper(trimws(gs[[SENMAYO_COL]])))
senmayo <- senmayo[!is.na(senmayo) & senmayo != "" & senmayo != "NA"]
present <- intersect(senmayo, rownames(mat))
msg("SenMayo: ", length(senmayo), " member genes, ", length(present), " present in the matrix")

## ---- 2. scores --------------------------------------------------------------
score <- colMeans(mat[present, , drop = FALSE])
fox   <- mat["FOXP2", ]

d <- data.frame(sample = samples,
                stage  = factor(meta$sample_type, levels = STAGE_LEVELS),
                FOXP2_vst = as.numeric(fox),
                SenMayo_score = as.numeric(score),
                stringsAsFactors = FALSE)
stopifnot(nrow(d) == 12)

## ---- 3. statistics ----------------------------------------------------------
ct <- stats::cor.test(d$FOXP2_vst, d$SenMayo_score, method = "pearson")
sp <- stats::cor.test(d$FOXP2_vst, d$SenMayo_score, method = "spearman")

## sensitivity: z-score each gene across samples before averaging, so highly
## expressed SenMayo genes do not dominate the score
zs <- t(scale(t(mat[present, , drop = FALSE])))
zscore <- colMeans(zs, na.rm = TRUE)
ct_z <- stats::cor.test(d$FOXP2_vst, as.numeric(zscore), method = "pearson")

msg("Spearman rho = ", round(unname(sp$estimate), 3), ", P = ", signif(sp$p.value, 4),
    " (n = ", nrow(d), ") | Pearson r = ", round(unname(ct$estimate), 3),
    ", P = ", signif(ct$p.value, 4))

corr <- data.frame(
  analysis = c("primary: mean VST SenMayo score, Spearman",
               "sensitivity: mean VST SenMayo score, Pearson",
               "sensitivity: gene-wise z-scored SenMayo score, Pearson"),
  method = c("Spearman", "Pearson", "Pearson"),
  estimate = c(unname(sp$estimate), unname(ct$estimate), unname(ct_z$estimate)),
  p_value  = c(sp$p.value, ct$p.value, ct_z$p.value),
  ci_low   = c(NA, ct$conf.int[1], ct_z$conf.int[1]),
  ci_high  = c(NA, ct$conf.int[2], ct_z$conf.int[2]),
  n = nrow(d),
  senmayo_genes_used = length(present),
  stringsAsFactors = FALSE)
corr$estimate <- round(corr$estimate, 4); corr$p_value <- signif(corr$p_value, 4)

## reported check: the published panel prints R = 0.671, P = 0.0204, which is
## the Spearman rho and its t-approximation P, not a Pearson correlation
check <- data.frame(
  quantity = c("R (Spearman rho)", "P"),
  published = c(0.671, 0.0204),
  reproduced = c(round(unname(sp$estimate), 3), signif(sp$p.value, 4)),
  verdict = c(ifelse(abs(unname(sp$estimate) - 0.671) < 0.005, "match", "MISMATCH"),
              ifelse(abs(sp$p.value - 0.0204) / 0.0204 < 0.05, "match", "MISMATCH")),
  stringsAsFactors = FALSE)

## the Pearson statistic for the same data, reported for transparency
check <- rbind(check, data.frame(
  quantity = "R (Pearson r)", published = 0.671,
  reproduced = round(unname(ct$estimate), 3),
  verdict = "n/a (different statistic)", stringsAsFactors = FALSE))

write_tab(d, "03_fig5c_senmayo_scores", STEM)
write_tab(corr, "03_fig5c_correlation", STEM)
write_tab(check, "03_fig5c_reported_check", STEM)

## ---- 4. figure --------------------------------------------------------------
fit <- stats::lm(SenMayo_score ~ FOXP2_vst, data = d)  ## drawn, rho is reported
lab_r <- sprintf("rho = %.3f\nP = %.3f", unname(sp$estimate), sp$p.value)

p <- ggplot(d, aes(x = FOXP2_vst, y = SenMayo_score)) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              colour = "black", linewidth = 0.5) +
  geom_point(aes(fill = stage), shape = 21, size = 1.9, stroke = 0.35, colour = "black") +
  scale_fill_manual(values = STAGE_COL, name = NULL, drop = FALSE) +
  annotate("text", x = min(d$FOXP2_vst), y = max(d$SenMayo_score) + 0.02,
           label = lab_r, hjust = 0, vjust = 1, size = 2.4, lineheight = 0.95) +
  scale_x_continuous(expand = expansion(mult = c(0.10, 0.08))) +
  scale_y_continuous(expand = expansion(mult = c(0.14, 0.14))) +
  labs(x = expression(italic("FOXP2") ~ "expression (VST)"),
       y = "SAUL_SEN_MAYO score",
       title = expression(italic("FOXP2") ~ "versus SenMayo senescence score")) +
  theme_na(base_size = 7) +
  theme(legend.position = "right",
        legend.spacing.y = ggplot2::unit(1, "pt"),
        legend.key.height = ggplot2::unit(7, "pt"),
        plot.title = element_text(size = 7))

save_fig(p, "Fig5c_senmayo_correlation", width_mm = 89, height_mm = 62)

flush_ledger(STEM)
msg("03_fig5c done")
