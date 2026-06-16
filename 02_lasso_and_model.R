###############################################################################
# 02_lasso_and_model.R
# PMOP Diagnostic Nomogram — LASSO Regression & Model Building
###############################################################################

library(glmnet)
library(pROC)
library(rms)
library(dplyr)

# ============================================================================
# 1. Load data
# ============================================================================

# Load expression matrix and clinical data for training cohort (GSE152073)
# Replace with actual data loading
# expr_matrix <- read.csv("data/training_expression.csv", row.names = 1)
# clinical   <- read.csv("data/training_clinical.csv")

# For demonstration, using placeholder data structure
# expr_matrix: rows = genes (13 candidate genes), cols = samples (90)
# clinical: data.frame with columns: age, bmi, smoking, group (0=normal, 1=PMOP)

cat("Loading training data from GSE152073...\n")
cat("Expected input: expression matrix (13 genes x 90 samples) + clinical data\n\n")

# ============================================================================
# 2. LASSO Regression for Gene Selection
# ============================================================================

# Candidate genes from PPI network + GSEA (estrogen response pathway)
candidate_genes <- c("CD44", "FDFT1", "SLC29A1", "P2RY2", "RHOBTB3",
                     "TNNC1", "RPS6KA2", "TSKU", "CYP26B1", "SEMA3B",
                     "SYT12", "IL17RB", "ELF3")

set.seed(2024)  # For reproducibility

# Prepare predictor matrix X and outcome y
# X <- t(expr_matrix[candidate_genes, ])  # n_samples x n_genes
# y <- clinical$group

# LASSO with 10-fold cross-validation
# cv_fit <- cv.glmnet(X, y, family = "binomial", alpha = 1, 
#                      nfolds = 10, type.measure = "deviance")

# Optimal lambda: lambda.1se (parsimonious model)
# lambda_opt <- cv_fit$lambda.1se
# cat(sprintf("Optimal lambda (1se): %.4f\n", lambda_opt))

# Final LASSO model
# lasso_fit <- glmnet(X, y, family = "binomial", alpha = 1, lambda = lambda_opt)

# Selected coefficients
# lasso_coefs <- as.matrix(coef(lasso_fit))
# selected_genes <- rownames(lasso_coefs)[lasso_coefs[,1] != 0][-1]  # exclude intercept
# cat(sprintf("Genes selected by LASSO: %d out of %d\n", 
#             length(selected_genes), length(candidate_genes)))

# ============================================================================
# 3. Multivariable Logistic Regression
# ============================================================================

# Build logistic regression model with selected genes + clinical variables
# model_data <- data.frame(
#   y = y,
#   # expression values for selected genes (log2-transformed, quantile normalized)
#   as.data.frame(X[, selected_genes, drop = FALSE]),
#   age    = clinical$age,
#   bmi    = clinical$bmi,
#   smoke  = clinical$smoking
# )

# Fit full model and apply stepwise selection for clinical variables
# full_model <- glm(y ~ ., data = model_data, family = binomial)
# final_model <- step(full_model, direction = "both", trace = FALSE)

# Check VIF for collinearity
# library(car)
# vif_values <- vif(final_model)
# cat("\nVariance Inflation Factors:\n")
# print(vif_values)

# Summarize final model
# summary(final_model)
# final_coefs <- coef(final_model)
# cat("\nFinal model coefficients:\n")
# print(final_coefs)

# ============================================================================
# 4. Internal Validation (Bootstrap)
# ============================================================================

# Bootstrap optimism correction
# n_boot <- 1000
# set.seed(2024)

# Function to compute AUC from a bootstrap sample
# boot_auc <- function(data, indices) {
#   d <- data[indices, ]
#   fit <- glm(y ~ ., data = d, family = binomial)
#   pred <- predict(fit, newdata = data, type = "response")
#   roc_obj <- roc(data$y, pred, quiet = TRUE)
#   return(auc(roc_obj))
# }

# Bootstrap AUC
# library(boot)
# boot_results <- boot(model_data, boot_auc, R = n_boot)
# apparent_auc <- boot_auc(model_data, 1:nrow(model_data))
# optimism <- mean(boot_results$t) - apparent_auc
# optimism_corrected_auc <- apparent_auc - optimism

# cat(sprintf("\nApparent AUC: %.3f\n", apparent_auc))
# cat(sprintf("Bootstrap optimism: %.3f\n", optimism))
# cat(sprintf("Optimism-corrected AUC: %.3f\n", optimism_corrected_auc))

# Bootstrap 95% CI for AUC
# auc_ci <- quantile(boot_results$t, c(0.025, 0.975))
# cat(sprintf("AUC 95%% CI: [%.3f, %.3f]\n", auc_ci[1], auc_ci[2]))

# Uniform shrinkage factor
# lr_chi2 <- final_model$null.deviance - final_model$deviance
# df <- final_model$df.null - final_model$df.residual
# shrinkage_factor <- (lr_chi2 - df) / lr_chi2
# cat(sprintf("\nUniform shrinkage factor: %.4f\n", shrinkage_factor))

# Apply shrinkage to coefficients
# shrunken_coefs <- final_coefs * shrinkage_factor
# # But keep intercept un-shrunk, recalibrate instead
# shrunken_coefs["(Intercept)"] <- final_coefs["(Intercept)"]

# ============================================================================
# 5. Model Stability Assessment
# ============================================================================

# Gene selection frequency across bootstrap samples
# selection_freq <- sapply(selected_genes, function(gene) {
#   sum(sapply(1:n_boot, function(i) {
#     b_idx <- sample(nrow(model_data), replace = TRUE)
#     b_fit <- glm(y ~ ., data = model_data[b_idx, ], family = binomial)
#     gene %in% names(coef(b_fit))
#   })) / n_boot
# })

# cat("\nGene selection frequency across 1000 bootstrap iterations:\n")
# for (g in names(sort(selection_freq, decreasing = TRUE))) {
#   cat(sprintf("  %-12s : %.1f%%\n", g, selection_freq[g] * 100))
# }

# genes_stable <- names(selection_freq)[selection_freq > 0.70]
# cat(sprintf("\nGenes stable (>70%% selection): %d\n", length(genes_stable)))

# ============================================================================
# 6. Save Model Artifacts
# ============================================================================

# Final shrunken model coefficients
# model_coefficients <- data.frame(
#   Predictor = names(shrunken_coefs),
#   Coefficient = round(shrunken_coefs, 6),
#   `Odds Ratio` = round(exp(shrunken_coefs), 4),
#   check.names = FALSE
# )
# write.csv(model_coefficients, "data/model_coefficients.csv", row.names = FALSE)

# Save gene-wise means and SDs from training data (for z-score standardization)
# gene_stats <- data.frame(
#   Gene = candidate_genes,
#   Mean  = rowMeans(expr_matrix[candidate_genes, ]),
#   SD    = apply(expr_matrix[candidate_genes, ], 1, sd),
#   row.names = NULL
# )
# write.csv(gene_stats, "data/gene_means_sds.csv", row.names = FALSE)

cat("\nScript complete. Run with actual data to generate model artifacts.\n")
