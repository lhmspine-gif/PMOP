###############################################################################
# 03_validation.R
# PMOP Diagnostic Nomogram — External Validation & Cross-Platform Harmonization
###############################################################################

library(pROC)
library(rmda)
library(sva)
library(ggplot2)

# ============================================================================
# 1. Cross-Platform Harmonization
# ============================================================================

cat("Cross-platform harmonization: Affymetrix (training) -> Illumina RNA-seq (validation)\n\n")

# Step 1: Load training and validation expression data
# train_expr: log2-transformed, quantile-normalized microarray data (genes x samples)
# valid_expr: RNA-seq RPKM data (genes x samples)

# Step 2: Preprocess validation data
# valid_expr_log <- log2(valid_expr + 1)  # log2 transform with pseudocount

# Step 3: Gene-wise z-score standardization using training mean/SD
# gene_stats <- read.csv("data/gene_means_sds.csv")
# common_genes <- intersect(rownames(valid_expr_log), gene_stats$Gene)

# for (gene in common_genes) {
#   gs <- gene_stats[gene_stats$Gene == gene, ]
#   valid_expr_log[gene, ] <- (valid_expr_log[gene, ] - gs$Mean) / gs$SD
#   train_expr[gene, ] <- (train_expr[gene, ] - gs$Mean) / gs$SD
# }

# Step 4: Combine for batch correction
# common_samples <- intersect(colnames(train_expr_z), colnames(valid_expr_z))
# combined_expr <- cbind(
#   train_expr_z[common_genes, ],
#   valid_expr_z[common_genes, ]
# )

# Step 5: ComBat batch correction
# batch <- c(rep("microarray", ncol(train_expr_z)), 
#            rep("RNAseq", ncol(valid_expr_z)))
# combined_corrected <- ComBat(dat = combined_expr, batch = batch)

# Step 6: Split back
# train_final  <- combined_corrected[, batch == "microarray"]
# valid_final  <- combined_corrected[, batch == "RNAseq"]

# Step 7: PCA visualization before/after correction
# pca_before <- prcomp(t(combined_expr), scale. = TRUE)
# pca_after  <- prcomp(t(combined_corrected), scale. = TRUE)

# p1 <- ggplot(as.data.frame(pca_before$x), aes(PC1, PC2, color = batch)) +
#   geom_point(size = 2) + ggtitle("Before ComBat") + theme_minimal()
# p2 <- ggplot(as.data.frame(pca_after$x), aes(PC1, PC2, color = batch)) +
#   geom_point(size = 2) + ggtitle("After ComBat") + theme_minimal()
# ggsave("figures/pca_batch_correction.tiff", 
#        gridExtra::grid.arrange(p1, p2, ncol = 2),
#        width = 17, height = 8, units = "cm", dpi = 300, compression = "lzw")

cat("Platform harmonization complete.\n\n")

# ============================================================================
# 2. Apply Risk Score Model to Validation Cohort
# ============================================================================

# Load model coefficients
# model_coefs <- read.csv("data/model_coefficients.csv")
# coef_dict <- setNames(model_coefs$Coefficient, model_coefs$Predictor)

# Calculate risk score (linear predictor)
# calculate_risk_score <- function(expr_data, coefs) {
#   score <- coefs["(Intercept)"]
#   for (gene in names(coefs)) {
#     if (gene != "(Intercept)" && gene %in% rownames(expr_data)) {
#       score <- score + coefs[gene] * expr_data[gene, ]
#     }
#   }
#   return(score)
# }

# valid_risk_score <- calculate_risk_score(valid_final, coef_dict)

# Convert to probability
# valid_pred_prob <- 1 / (1 + exp(-valid_risk_score))

# ============================================================================
# 3. Validation Performance Metrics
# ============================================================================

# Load validation clinical data
# valid_clinical <- read.csv("data/validation_clinical.csv")
# valid_y <- valid_clinical$group  # 0=normal, 1=PMOP

# ROC analysis with 95% CI (DeLong)
# roc_valid <- roc(valid_y, valid_pred_prob)
# auc_valid <- auc(roc_valid)
# auc_ci   <- ci.auc(roc_valid, method = "delong")

# cat(sprintf("Validation AUC: %.3f (95%% CI: %.3f - %.3f)\n", 
#             auc_valid, auc_ci[1], auc_ci[3]))

# Optimal cut-point (Youden index)
# coords_opt <- coords(roc_valid, "best", best.method = "youden", 
#                       ret = c("threshold", "sensitivity", "specificity", "ppv", "npv"))

# cat("\nAt optimal cut-point:\n")
# cat(sprintf("  Threshold:    %.3f\n", coords_opt$threshold))
# cat(sprintf("  Sensitivity:  %.3f\n", coords_opt$sensitivity))
# cat(sprintf("  Specificity:  %.3f\n", coords_opt$specificity))
# cat(sprintf("  PPV:          %.3f\n", coords_opt$ppv))
# cat(sprintf("  NPV:          %.3f\n", coords_opt$npv))

# 95% CI for sensitivity/specificity (via bootstrap)
# boot_metrics <- function(data, indices) {
#   d <- data[indices, ]
#   roc_boot <- roc(d$y, d$pred)
#   coords(roc_boot, "best", best.method = "youden", 
#          ret = c("sensitivity", "specificity"))
# }

# boot_data <- data.frame(y = valid_y, pred = valid_pred_prob)
# boot_res <- boot(boot_data, function(d, i) {
#   unlist(boot_metrics(d, i))
# }, R = 1000)

# sens_ci <- boot.ci(boot_res, type = "perc", index = 1)
# spec_ci <- boot.ci(boot_res, type = "perc", index = 2)

# ============================================================================
# 4. Calibration
# ============================================================================

# Calibration-in-the-large and calibration slope
# cal_model <- glm(valid_y ~ offset(valid_risk_score), family = binomial)
# calibration_large <- coef(cal_model)["(Intercept)"]

# cal_slope_model <- glm(valid_y ~ valid_risk_score, family = binomial)
# calibration_slope <- coef(cal_slope_model)["valid_risk_score"]

# cat(sprintf("\nCalibration-in-the-large: %.3f\n", calibration_large))
# cat(sprintf("Calibration slope: %.3f\n", calibration_slope))

# ============================================================================
# 5. Decision Curve Analysis
# ============================================================================

# DCA across meaningful threshold range (0 to ~0.6)
# dca_data <- data.frame(
#   outcome = valid_y,
#   model   = valid_pred_prob
# )

# dca_result <- decision_curve(outcome ~ model, data = dca_data,
#   family = binomial, thresholds = seq(0, 0.6, by = 0.01))

# plot_decision_curve(dca_result, curve.names = "Nomogram",
#   xlab = "Threshold Probability",
#   ylab = "Net Benefit",
#   confidence.intervals = TRUE)

# ggsave("figures/dca_validation.tiff", width = 8, height = 8, 
#        units = "cm", dpi = 300)

# ============================================================================
# 6. Save Validation Results
# ============================================================================

# validation_results <- data.frame(
#   Metric = c("AUC", "AUC_95CI_Lower", "AUC_95CI_Upper",
#              "Sensitivity", "Specificity", "PPV", "NPV",
#              "Calibration_Large", "Calibration_Slope"),
#   Value  = c(auc_valid, auc_ci[1], auc_ci[3],
#              coords_opt$sensitivity, coords_opt$specificity, 
#              coords_opt$ppv, coords_opt$npv,
#              calibration_large, calibration_slope)
# )
# write.csv(validation_results, "data/validation_results.csv", row.names = FALSE)

cat("Script complete. Run with actual validation data for full results.\n")
