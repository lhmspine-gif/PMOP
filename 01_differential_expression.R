###############################################################################
# 01_differential_expression.R
# PMOP Diagnostic Nomogram — Differential Expression Analysis
###############################################################################

# Load required libraries
library(GEOquery)
library(limma)
library(ggplot2)
library(ggrepel)
library(pheatmap)

# ============================================================================
# 1. Download and preprocess GEO dataset
# ============================================================================

# Download GSE152073
gse <- getGEO("GSE152073", GSEMatrix = TRUE)
exprs_data <- exprs(gse[[1]])
pheno_data <- pData(gse[[1]])

# Log2 transform (if not already done)
if (max(exprs_data, na.rm = TRUE) > 50) {
  exprs_data <- log2(exprs_data + 1)
}

# Quantile normalization
exprs_norm <- normalizeBetweenArrays(exprs_data, method = "quantile")

# ============================================================================
# 2. Differential Expression Analysis
# ============================================================================

# Create design matrix
group <- factor(pheno_data$`disease state:ch1`, levels = c("normal", "osteoporosis"))
design <- model.matrix(~ group)
colnames(design) <- c("Intercept", "OP_vs_Normal")

# Fit linear model
fit <- lmFit(exprs_norm, design)
fit <- eBayes(fit, trend = TRUE)

# Extract results with FDR correction
deg_results <- topTable(fit, coef = "OP_vs_Normal", number = Inf, 
                        adjust.method = "BH", sort.by = "p")

# Selection criteria: |log2FC| > 1 and adjusted p-value (FDR) < 0.05
deg_results$significant <- with(deg_results, 
  abs(logFC) > 1 & adj.P.Val < 0.05)

# Count DEGs
n_up   <- sum(deg_results$significant & deg_results$logFC > 0)
n_down <- sum(deg_results$significant & deg_results$logFC < 0)
cat(sprintf("DEGs: %d upregulated, %d downregulated (FDR < 0.05, |log2FC| > 1)\n", 
            n_up, n_down))

# Save DEG results
write.csv(deg_results, "data/deg_results.csv", row.names = TRUE)

# ============================================================================
# 3. Volcano Plot
# ============================================================================

deg_results$neg_log10_p <- -log10(deg_results$adj.P.Val)

# Top 10 up/down for labeling
top_up   <- head(deg_results[deg_results$logFC > 0 & deg_results$significant, ], 10)
top_down <- head(deg_results[deg_results$logFC < 0 & deg_results$significant, ], 10)
top_genes <- rbind(top_up, top_down)

volcano <- ggplot(deg_results, aes(x = logFC, y = neg_log10_p)) +
  geom_point(aes(color = significant), size = 0.8, alpha = 0.6) +
  scale_color_manual(values = c("FALSE" = "grey50", "TRUE" = "red")) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  geom_text_repel(data = top_genes, aes(label = rownames(top_genes)), 
                  size = 3, max.overlaps = 15) +
  labs(x = expression(log[2]~"(Fold Change)"), 
       y = expression(-log[10]~"(FDR-adjusted p-value)"),
       title = "Volcano Plot: Normal vs. Osteoporosis") +
  theme_classic(base_size = 12) +
  theme(legend.position = "none")

ggsave("figures/volcano_plot.tiff", volcano, width = 8, height = 10, 
       units = "cm", dpi = 300, compression = "lzw")

# ============================================================================
# 4. Export DEG lists for downstream analysis
# ============================================================================

deg_up   <- rownames(deg_results)[deg_results$significant & deg_results$logFC > 0]
deg_down <- rownames(deg_results)[deg_results$significant & deg_results$logFC < 0]

writeLines(deg_up,   "data/deg_up_genes.txt")
writeLines(deg_down, "data/deg_down_genes.txt")

cat(sprintf("Analysis complete. Output saved to data/ and figures/\n"))
