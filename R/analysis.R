# =============================================================================
# miRNA biomarkers of breast carcinoma: TCGA-BRCA miRNA-seq, tumor vs normal
#
# Marawan Tawheed, B.Sc. thesis, German University in Cairo (2025)
# Supervisor: Dr. Mohamed Hamed. The data-loading and DESeq2 steps follow the
# Multi-Omics course material by Dr. Mohamed Hamed; the rest is the author's.
#
# Run from the repository root:
#   Rscript R/analysis.R
# Inputs (see data/README.md):
#   data/raw/*.mirbase21.mirnas.quantification.txt   one file per sample, from GDC
#   data/gdc_sample_sheet.tsv                        GDC sample sheet for those files
# Outputs go to results/ (tables) and results/figures/ (plots).
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2)
  library(ComplexHeatmap)
  library(circlize)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(scatterplot3d)
  library(randomForest)
  library(e1071)
  library(glmnet)
  library(pROC)
})

data_dir   <- Sys.getenv("MIRNA_DATA_DIR", "data/raw")
sheet_path <- Sys.getenv("MIRNA_SAMPLE_SHEET", "data/gdc_sample_sheet.tsv")
out_dir    <- "results"
fig_dir    <- file.path(out_dir, "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Thresholds used throughout (README and figures quote these)
PADJ_CUT <- 0.05   # Benjamini-Hochberg adjusted p-value
LFC_CUT  <- 1      # |log2 fold change| >= 1, i.e. at least a two-fold change
SEED     <- 42

log_line <- function(...) cat(sprintf(...), "\n", sep = "")

# -----------------------------------------------------------------------------
# 1. Load counts and match every file to its sample by FILE NAME
# -----------------------------------------------------------------------------
sheet <- read.delim(sheet_path, check.names = FALSE, stringsAsFactors = FALSE)
names(sheet) <- gsub(" ", "_", names(sheet))

files <- list.files(data_dir, pattern = "mirbase21\\.mirnas\\.quantification\\.txt$",
                    recursive = TRUE, full.names = TRUE)
stopifnot(length(files) > 0)

# A GDC download stores each file as <File ID>/<File Name>; a flattened copy may
# instead be named <File ID>.mirbase21... Accept either, and match by that key.
key <- sub("\\.mirbase21\\.mirnas\\.quantification\\.txt$", "", basename(files))
parent <- basename(dirname(files))
idx <- match(basename(files), sheet$File_Name)
idx[is.na(idx)] <- match(key[is.na(idx)], sheet$File_ID)
idx[is.na(idx)] <- match(parent[is.na(idx)], sheet$File_ID)
if (anyNA(idx)) stop(sum(is.na(idx)), " count files are not in the sample sheet")
sheet <- sheet[idx, ]                       # sheet rows now follow the file order

counts <- sapply(files, function(f) read.delim(f)$read_count)
rownames(counts) <- read.delim(files[1])$miRNA_ID
colnames(counts) <- sheet$Sample_ID
log_line("Loaded %d miRNAs x %d files", nrow(counts), ncol(counts))
print(table(sheet$Sample_Type))

# Some samples were sequenced twice: keep one file per sample
dup <- duplicated(sheet$Sample_ID)
log_line("Dropping %d duplicate files of the same sample", sum(dup))
counts <- counts[, !dup]
sheet  <- sheet[!dup, ]

# Tumor vs normal only: the 7 metastatic samples are too few for their own group
keep_s <- sheet$Sample_Type %in% c("Primary Tumor", "Solid Tissue Normal")
counts <- counts[, keep_s]
sheet  <- sheet[keep_s, ]
coldata <- data.frame(
  row.names = sheet$Sample_ID,
  condition = factor(ifelse(sheet$Sample_Type == "Primary Tumor", "Tumor", "Normal"),
                     levels = c("Normal", "Tumor"))          # Normal is the reference
)
stopifnot(identical(colnames(counts), rownames(coldata)))  # the bug this fixes
log_line("Samples analysed: %d tumor, %d normal",
         sum(coldata$condition == "Tumor"), sum(coldata$condition == "Normal"))

# -----------------------------------------------------------------------------
# 2. Filter low counts: at least 10 reads in at least as many samples as the
#    smallest group (104 normals), so a miRNA expressed only in normals stays
# -----------------------------------------------------------------------------
min_n <- min(table(coldata$condition))
keep_g <- rowSums(counts >= 10) >= min_n
counts <- counts[keep_g, ]
log_line("miRNAs kept after low-count filter: %d of %d", sum(keep_g), length(keep_g))

# -----------------------------------------------------------------------------
# 3. Differential expression, tumor vs normal (positive LFC = higher in tumor)
# -----------------------------------------------------------------------------
dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ condition)
dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("condition", "Tumor", "Normal"), alpha = PADJ_CUT)
res_shr <- lfcShrink(dds, coef = "condition_Tumor_vs_Normal", type = "normal", quiet = TRUE)

de <- data.frame(
  miRNA          = rownames(res),
  baseMean       = res$baseMean,
  log2FC         = res$log2FoldChange,
  log2FC_shrunk  = res_shr$log2FoldChange,
  lfcSE          = res$lfcSE,
  pvalue         = res$pvalue,
  padj           = res$padj
)
de$status <- with(de, ifelse(!is.na(padj) & padj < PADJ_CUT & log2FC >=  LFC_CUT, "Up in tumor",
                      ifelse(!is.na(padj) & padj < PADJ_CUT & log2FC <= -LFC_CUT, "Down in tumor",
                             "Not significant")))
de <- de[order(de$padj), ]
write.csv(de, file.path(out_dir, "deseq2_all_mirnas.csv"), row.names = FALSE)

dems <- de[de$status != "Not significant", ]
write.csv(dems, file.path(out_dir, "dems.csv"), row.names = FALSE)
writeLines(dems$miRNA, file.path(out_dir, "dems_for_tam.txt"))   # input list for TAM 2.0
log_line("DEMs (padj < %.2f and |log2FC| >= %g): %d  (%d up, %d down in tumor)",
         PADJ_CUT, LFC_CUT, nrow(dems),
         sum(dems$status == "Up in tumor"), sum(dems$status == "Down in tumor"))

# -----------------------------------------------------------------------------
# 4. Variance stabilising transform (used for PCA, heatmap and ML features)
#    blind = TRUE: the transform does not look at the labels
# -----------------------------------------------------------------------------
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
vst_mat <- assay(vsd)

group_cols <- c(Tumor = "#C0392B", Normal = "#2E6DB4")

# -----------------------------------------------------------------------------
# 5. PCA: all filtered miRNAs (quality check) and DEMs only
# -----------------------------------------------------------------------------
pca_plot <- function(mat, title) {
  p <- prcomp(t(mat), scale. = TRUE)
  ve <- round(100 * p$sdev^2 / sum(p$sdev^2), 1)
  df <- data.frame(p$x[, 1:3], condition = coldata$condition)
  g <- ggplot(df, aes(PC1, PC2, colour = condition)) +
    geom_point(size = 1.6, alpha = 0.7) +
    scale_colour_manual(values = group_cols, name = NULL) +
    labs(title = title, x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2])) +
    theme_minimal(base_size = 12) + theme(legend.position = "top")
  list(plot = g, scores = df, ve = ve)
}
pca_all  <- pca_plot(vst_mat, sprintf("All %d filtered miRNAs", nrow(vst_mat)))
pca_dems <- pca_plot(vst_mat[dems$miRNA, ], sprintf("%d DEMs", nrow(dems)))
ggsave(file.path(fig_dir, "pca_2d.png"), pca_all$plot + pca_dems$plot, width = 11, height = 5, dpi = 200)

png(file.path(fig_dir, "pca_3d_dems.png"), width = 1600, height = 1400, res = 200)
s <- pca_dems$scores
scatterplot3d(s$PC1, s$PC2, s$PC3, color = group_cols[as.character(s$condition)], pch = 16,
              cex.symbols = 0.6, angle = 55, main = "3D PCA of the DEMs",
              xlab = sprintf("PC1 (%.1f%%)", pca_dems$ve[1]),
              ylab = sprintf("PC2 (%.1f%%)", pca_dems$ve[2]),
              zlab = sprintf("PC3 (%.1f%%)", pca_dems$ve[3]))
legend("topright", legend = names(group_cols), col = group_cols, pch = 16, bty = "n")
dev.off()

# -----------------------------------------------------------------------------
# 6. Volcano plot (unshrunk LFC, same values the thresholds use)
# -----------------------------------------------------------------------------
vdf <- de[!is.na(de$padj), ]
vdf$neglog10 <- -log10(pmax(vdf$padj, 1e-300))
top_lab <- head(dems$miRNA, 12)
volcano <- ggplot(vdf, aes(log2FC, neglog10, colour = status)) +
  geom_point(size = 1.4, alpha = 0.8) +
  scale_colour_manual(values = c("Up in tumor" = "#C0392B", "Down in tumor" = "#2E6DB4",
                                 "Not significant" = "grey75"), name = NULL) +
  geom_vline(xintercept = c(-LFC_CUT, LFC_CUT), linetype = "dashed") +
  geom_hline(yintercept = -log10(PADJ_CUT), linetype = "dashed") +
  geom_text_repel(data = vdf[vdf$miRNA %in% top_lab, ], aes(label = miRNA),
                  size = 3, colour = "black", max.overlaps = 30) +
  labs(title = "Tumor vs normal breast tissue",
       x = expression(log[2]~"fold change (tumor / normal)"),
       y = expression(-log[10]~"adjusted p-value")) +
  theme_minimal(base_size = 12) + theme(legend.position = "top")
ggsave(file.path(fig_dir, "volcano.png"), volcano, width = 8, height = 6.5, dpi = 200)

# -----------------------------------------------------------------------------
# 7. Heatmap of the 50 most significant DEMs (z-score per miRNA)
# -----------------------------------------------------------------------------
top50 <- head(dems$miRNA, 50)
z <- t(scale(t(vst_mat[top50, ])))
z[z > 3] <- 3; z[z < -3] <- -3
ha <- HeatmapAnnotation(Tissue = coldata$condition, col = list(Tissue = group_cols))
ra <- rowAnnotation(log2FC = dems$log2FC[match(top50, dems$miRNA)],
                    col = list(log2FC = colorRamp2(c(-4, 0, 4), c("#2E6DB4", "white", "#C0392B"))))
png(file.path(fig_dir, "heatmap_top50_dems.png"), width = 2400, height = 2400, res = 220)
draw(Heatmap(z, name = "Z-score", top_annotation = ha, right_annotation = ra,
             col = colorRamp2(c(-2, 0, 2), c("#2E6DB4", "white", "#C0392B")),
             column_split = coldata$condition, show_column_names = FALSE,
             row_names_gp = gpar(fontsize = 7), cluster_column_slices = FALSE,
             column_title = "Top 50 DEMs by adjusted p-value"))
dev.off()

# -----------------------------------------------------------------------------
# 8. Machine learning: tumor vs normal from miRNA expression
#    - samples are split by PATIENT: 103 normals come from patients whose tumor
#      is also in the data, and 13 patients have two tumor samples, so a split by
#      sample would put one patient on both sides
#    - everything is learned from the training patients only: the DEM features,
#      the normalisation (size factors and VST) and the feature scaling
#    - class weights, because 91% of samples are tumors
#    - every probability is P(Tumor); ROC direction is fixed, not guessed
#    - one held-out test set for the figures, plus repeated 5-fold
#      cross-validation (also by patient) to show how much the scores vary
# -----------------------------------------------------------------------------
y_all   <- coldata$condition
case_id <- sheet$Case_ID
stopifnot(length(case_id) == length(y_all), !anyNA(case_id))

# Assign patients (not samples) to groups. Patients with a normal sample are
# shuffled separately from the rest, so every group gets its share of normals.
patient_groups <- function(k) {
  pts <- unique(case_id)
  has_normal <- pts %in% case_id[y_all == "Normal"]
  g <- integer(length(pts))
  for (s in c(TRUE, FALSE)) {
    i <- which(has_normal == s)
    g[i] <- sample(rep_len(seq_len(k), length(i)))
  }
  g[match(case_id, pts)]                       # group of every sample
}

# Fit the whole pipeline on the training samples and score the test samples.
fit_pipeline <- function(tr, te, ntree = 1000) {
  cnt_tr <- counts[, tr]
  cd_tr  <- coldata[tr, , drop = FALSE]

  # Features: DEMs found by DESeq2 on the training samples only
  dds_tr <- DESeq(DESeqDataSetFromMatrix(cnt_tr, cd_tr, ~ condition), quiet = TRUE)
  r_tr <- results(dds_tr, contrast = c("condition", "Tumor", "Normal"))
  feat <- rownames(r_tr)[which(r_tr$padj < PADJ_CUT & abs(r_tr$log2FoldChange) >= LFC_CUT)]

  # VST learned on the training samples (blind to labels), then applied to the
  # test samples with the training reference and dispersion trend
  geo <- exp(rowMeans(log(cnt_tr)))
  dds_b <- DESeqDataSetFromMatrix(cnt_tr, cd_tr, ~ 1)
  dds_b <- estimateDispersions(estimateSizeFactors(dds_b, geoMeans = geo), quiet = TRUE)
  v_tr <- assay(varianceStabilizingTransformation(dds_b, blind = FALSE))
  dds_t <- DESeqDataSetFromMatrix(counts[, te], coldata[te, , drop = FALSE], ~ 1)
  dds_t <- estimateSizeFactors(dds_t, geoMeans = geo)
  dispersionFunction(dds_t) <- dispersionFunction(dds_b)
  v_te <- assay(varianceStabilizingTransformation(dds_t, blind = FALSE))

  X_tr <- t(v_tr[feat, ]); X_te <- t(v_te[feat, ])
  mu <- colMeans(X_tr); sdv <- apply(X_tr, 2, sd)
  X_tr <- scale(X_tr, center = mu, scale = sdv)          # training statistics only
  X_te <- scale(X_te, center = mu, scale = sdv)
  y_tr <- y_all[tr]
  w <- as.numeric(length(y_tr) / (2 * table(y_tr)))      # balanced class weights
  names(w) <- levels(y_tr)

  # Random forest, balanced by drawing equal numbers of each class per tree
  n_min <- min(table(y_tr))
  rf <- randomForest(X_tr, y_tr, ntree = ntree, strata = y_tr, sampsize = c(n_min, n_min),
                     importance = TRUE)
  # Linear SVM with class weights
  svm_m <- svm(X_tr, y_tr, kernel = "linear", probability = TRUE, class.weights = w, scale = FALSE)
  # LASSO logistic regression; glmnet models P(second level) = P(Tumor).
  # Its inner cross-validation folds are also split by patient.
  foldid <- as.integer(factor(case_id[tr], levels = unique(case_id[tr])))
  foldid <- (sample(max(foldid))[foldid] %% 10) + 1
  lasso <- cv.glmnet(X_tr, y_tr, family = "binomial", alpha = 1, type.measure = "auc",
                     weights = w[as.character(y_tr)], foldid = foldid)

  list(feat = feat, rf = rf, svm = svm_m, lasso = lasso, X_tr = X_tr,
       p = list(
         "Random Forest"             = predict(rf, X_te, type = "prob")[, "Tumor"],
         "SVM (linear)"              = attr(predict(svm_m, X_te, probability = TRUE),
                                            "probabilities")[, "Tumor"],
         "LASSO logistic regression" = as.numeric(predict(lasso, X_te, s = "lambda.min",
                                                          type = "response"))))
}

# Wilson 95% interval for a proportion x/n
wilson <- function(x, n, z = 1.96) {
  p <- x / n; d <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / d
  h <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  c(ctr - h, ctr + h)
}

evaluate <- function(p, y, name) {
  pred <- factor(ifelse(p >= 0.5, "Tumor", "Normal"), levels = levels(y))
  tp <- sum(pred == "Tumor" & y == "Tumor");   tn <- sum(pred == "Normal" & y == "Normal")
  fp <- sum(pred == "Tumor" & y == "Normal");  fn <- sum(pred == "Normal" & y == "Tumor")
  roc_o <- roc(y, p, levels = c("Normal", "Tumor"), direction = "<", quiet = TRUE)
  sens <- tp / (tp + fn); spec <- tn / (tn + fp); prec <- tp / (tp + fp)
  sens_ci <- wilson(tp, tp + fn); spec_ci <- wilson(tn, tn + fp)
  list(roc = roc_o, row = data.frame(
    Model = name, Accuracy = (tp + tn) / length(y),
    Balanced_accuracy = (sens + spec) / 2,
    Sensitivity_tumor = sens, Sens_95CI_low = sens_ci[1], Sens_95CI_high = sens_ci[2],
    Specificity_normal = spec, Spec_95CI_low = spec_ci[1], Spec_95CI_high = spec_ci[2],
    Precision_tumor = prec, F1_tumor = 2 * prec * sens / (prec + sens),
    ROC_AUC = as.numeric(auc(roc_o))))
}

# ---- 8a. Held-out test set: 30% of the patients ------------------------------
set.seed(SEED)
test_idx  <- which(patient_groups(10) <= 3)
train_idx <- setdiff(seq_along(y_all), test_idx)
stopifnot(length(intersect(case_id[train_idx], case_id[test_idx])) == 0)
y_te <- y_all[test_idx]

fit <- fit_pipeline(train_idx, test_idx)
feat <- fit$feat; rf <- fit$rf; svm_m <- fit$svm; lasso <- fit$lasso; X_tr <- fit$X_tr
log_line("Train: %d samples (%d patients); test: %d samples (%d patients), no patient in both",
         length(train_idx), length(unique(case_id[train_idx])),
         length(test_idx), length(unique(case_id[test_idx])))
log_line("ML features (DEMs from the training samples only): %d", length(feat))

ev <- Map(evaluate, fit$p, list(y_te), names(fit$p))
metrics <- do.call(rbind, lapply(ev, `[[`, "row"))
metrics[, -1] <- round(metrics[, -1], 3)
write.csv(metrics, file.path(out_dir, "ml_test_metrics.csv"), row.names = FALSE)
log_line("Test set: %d tumor, %d normal", sum(y_te == "Tumor"), sum(y_te == "Normal"))
print(metrics, row.names = FALSE)

png(file.path(fig_dir, "roc_curves.png"), width = 1500, height = 1400, res = 220)
cols <- c("#C0392B", "#2E6DB4", "#1E8449")
plot(ev[[1]]$roc, col = cols[1], lwd = 2, main = "ROC on the held-out test patients", legacy.axes = TRUE)
plot(ev[[2]]$roc, col = cols[2], lwd = 2, add = TRUE)
plot(ev[[3]]$roc, col = cols[3], lwd = 2, add = TRUE)
legend("bottomright", lwd = 2, col = cols, bty = "n",
       legend = sprintf("%s (AUC %.3f)", metrics$Model, metrics$ROC_AUC))
dev.off()

# ---- 8b. Repeated cross-validation: 5 folds x 5 repeats, split by patient -----
CV_FOLDS <- 5; CV_REPEATS <- 5
cv_rows <- list(); lasso_sel <- list()
set.seed(SEED + 1)
for (rep_i in seq_len(CV_REPEATS)) {
  grp <- patient_groups(CV_FOLDS)
  for (k in seq_len(CV_FOLDS)) {
    te <- which(grp == k); tr <- which(grp != k)
    f <- fit_pipeline(tr, te, ntree = 500)
    rows <- do.call(rbind, lapply(names(f$p), function(m) evaluate(f$p[[m]], y_all[te], m)$row))
    cv_rows[[length(cv_rows) + 1]] <- cbind(Repeat = rep_i, Fold = k, N_features = length(f$feat), rows)
    cf_k <- as.matrix(coef(f$lasso, s = "lambda.min"))[-1, 1]
    lasso_sel[[length(lasso_sel) + 1]] <- names(cf_k)[cf_k != 0]
    log_line("CV repeat %d fold %d done", rep_i, k)
  }
}
cv <- do.call(rbind, cv_rows)
write.csv(cv, file.path(out_dir, "ml_cv_folds.csv"), row.names = FALSE)

summ <- function(v) c(mean = mean(v), sd = sd(v), min = min(v), max = max(v))
cv_summary <- do.call(rbind, lapply(split(cv, cv$Model), function(d) {
  s <- sapply(d[, c("ROC_AUC", "Balanced_accuracy", "Sensitivity_tumor", "Specificity_normal")], summ)
  data.frame(Model = d$Model[1], Fits = nrow(d),
             t(setNames(as.vector(s), paste(rep(colnames(s), each = 4), rownames(s), sep = "_"))))
}))
cv_summary[, -(1:2)] <- round(cv_summary[, -(1:2)], 3)
cv_summary <- cv_summary[match(names(fit$p), cv_summary$Model), ]
write.csv(cv_summary, file.path(out_dir, "ml_cv_summary.csv"), row.names = FALSE)
print(cv_summary, row.names = FALSE)

# How often LASSO keeps each miRNA across the 25 cross-validation fits
sel <- table(unlist(lasso_sel))
stab <- data.frame(miRNA = names(sel), LASSO_selected_in = as.integer(sel),
                   of_fits = length(lasso_sel))
stab <- stab[order(-stab$LASSO_selected_in, stab$miRNA), ]
write.csv(stab, file.path(out_dir, "ml_lasso_stability.csv"), row.names = FALSE)
log_line("miRNAs kept by LASSO in every CV fit: %d", sum(stab$LASSO_selected_in == length(lasso_sel)))


# Feature importance of the held-out models: all three are on standardised features
imp_rf    <- importance(rf, type = 2)[, 1]                          # mean decrease in Gini
imp_svm   <- abs(drop(t(svm_m$coefs) %*% svm_m$SV))                 # |weight| of the linear SVM
names(imp_svm) <- colnames(X_tr)
cf <- as.matrix(coef(lasso, s = "lambda.min"))[-1, 1]
imp_lasso <- abs(cf[cf != 0])                                        # non-zero |coefficients|
log_line("LASSO kept %d of %d features", length(imp_lasso), ncol(X_tr))

top_bar <- function(v, title, col) {
  v <- head(sort(v, decreasing = TRUE), 10)
  ggplot(data.frame(miRNA = factor(names(v), levels = rev(names(v))), value = v),
         aes(value, miRNA)) + geom_col(fill = col) +
    labs(title = title, x = NULL, y = NULL) + theme_minimal(base_size = 11)
}
imp_plot <- top_bar(imp_rf, "Random forest (mean decrease in Gini)", cols[1]) /
  top_bar(imp_svm, "Linear SVM (|weight|)", cols[2]) /
  top_bar(imp_lasso, "LASSO (|coefficient|)", cols[3])
ggsave(file.path(fig_dir, "feature_importance_top10.png"), imp_plot, width = 7, height = 10, dpi = 200)

imp <- data.frame(miRNA = feat, RF_gini = imp_rf[feat], SVM_abs_weight = imp_svm[feat],
                  LASSO_abs_coef = ifelse(feat %in% names(imp_lasso), imp_lasso[feat], 0))
imp <- imp[order(-imp$RF_gini), ]
write.csv(imp, file.path(out_dir, "ml_feature_importance.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
log_line("Done. Results in %s/", out_dir)
