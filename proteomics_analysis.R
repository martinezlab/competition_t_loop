# Load libraries
library(tidyverse)
library(limma)
library(ggrepel)

# ===== 1. LOAD DATA =====
data_raw <- read.delim("report.pg_matrix.tsv", row.names = 1)

cat("\n=== Raw Data Structure ===\n")
head(data_raw)
cat("\nDimensions:", dim(data_raw), "\n")
cat("Column names:", colnames(data_raw), "\n")

# ===== 2. EXTRACT INTENSITY COLUMNS =====
intensity_cols <- grep("rawdata", colnames(data_raw), value = TRUE)
intensities <- data_raw[, intensity_cols]

cat("\n=== Intensity Columns Selected ===\n")
cat("Number of samples:", length(intensity_cols), "\n")

# Rename columns to meaningful names
colnames(intensities) <- c("WT_rep1", "WT_rep2", "WT_rep3", 
                           "TRMT2A_KO_rep1", "TRMT2A_KO_rep2", "TRMT2A_KO_rep3")

cat("\n=== Renamed Columns ===\n")
print(colnames(intensities))

# ===== 3. DATA CLEANING =====
intensities <- apply(intensities, 2, as.numeric)
rownames(intensities) <- rownames(data_raw)[1:nrow(intensities)]

# Replace zeros with NA (common in proteomics)
intensities[intensities == 0] <- NA

# Filter proteins: require at least 2 valid values in at least one group
wt_cols <- c("WT_rep1", "WT_rep2", "WT_rep3")
ko_cols <- c("TRMT2A_KO_rep1", "TRMT2A_KO_rep2", "TRMT2A_KO_rep3")

valid_wt <- rowSums(!is.na(intensities[, wt_cols])) >= 2
valid_ko <- rowSums(!is.na(intensities[, ko_cols])) >= 2
keep <- valid_wt | valid_ko

intensities_filtered <- intensities[keep, ]
cat("\nProteins after filtering (>=2 valid values per group):", sum(keep), "\n")

# Store protein annotations for later
protein_info <- data_raw[rownames(intensities_filtered), 
                         c("Protein.Ids", "Protein.Names", "Genes", "First.Protein.Description")]

# ===== 4. LOG2 TRANSFORMATION =====
intensities_log2 <- log2(intensities_filtered)

# ===== 5. IMPUTATION =====
# Simple imputation: replace NA with minimum value per sample minus 1.8
intensities_imputed <- intensities_log2
for(i in 1:ncol(intensities_imputed)) {
  col_min <- min(intensities_imputed[, i], na.rm = TRUE)
  intensities_imputed[is.na(intensities_imputed[, i]), i] <- col_min - 1.8
}

cat("\n=== After imputation ===\n")
cat("Remaining NA values:", sum(is.na(intensities_imputed)), "\n")

# ===== 6. CREATE METADATA =====
sample_info <- data.frame(
  sample = colnames(intensities_imputed),
  condition = factor(c("WT", "WT", "WT", "TRMT2A_KO", "TRMT2A_KO", "TRMT2A_KO"),
                     levels = c("WT", "TRMT2A_KO"))
)
rownames(sample_info) <- sample_info$sample

cat("\n=== Sample Information ===\n")
print(sample_info)

# ===== 7. DIFFERENTIAL EXPRESSION ANALYSIS WITH LIMMA =====
cat("\n=== Running Limma Analysis ===\n")

# Create design matrix
design <- model.matrix(~0 + condition, data = sample_info)
colnames(design) <- levels(sample_info$condition)

# Fit linear model
fit <- lmFit(intensities_imputed, design)

# Create contrast matrix
contrast_matrix <- makeContrasts(
  TRMT2A_KO_vs_WT = TRMT2A_KO - WT,
  levels = design
)

# Fit contrasts
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# Extract results
results <- topTable(fit2, coef = "TRMT2A_KO_vs_WT", number = Inf, sort.by = "P")

cat("\n=== Limma Results Summary ===\n")
summary(decideTests(fit2))

# ===== 8. ADD PROTEIN ANNOTATIONS =====
results_df <- results %>%
  rownames_to_column("protein_id") %>%
  left_join(protein_info %>% rownames_to_column("protein_id"), by = "protein_id") %>%
  select(protein_id, Protein.Ids, Protein.Names, Genes, First.Protein.Description, 
         logFC, AveExpr, t, P.Value, adj.P.Val, B) %>%
  rename(log2FoldChange = logFC,
         baseMean = AveExpr,
         pvalue = P.Value,
         padj = adj.P.Val)

# ===== 9. SUMMARY STATISTICS =====
cat("\n=== Summary Statistics ===\n")
cat("Total proteins analyzed:", nrow(results_df), "\n")
cat("Significant proteins (padj < 0.05):", sum(results_df$padj < 0.05, na.rm = TRUE), "\n")
cat("Upregulated in TRMT2A KO (log2FC > 1, padj < 0.05):", 
    sum(results_df$log2FoldChange > 1 & results_df$padj < 0.05, na.rm = TRUE), "\n")
cat("Downregulated in TRMT2A KO (log2FC < -1, padj < 0.05):", 
    sum(results_df$log2FoldChange < -1 & results_df$padj < 0.05, na.rm = TRUE), "\n")

# ===== 10. SAVE RESULTS =====
write.csv(results_df, "Proteomics_results_all_proteins.csv", row.names = FALSE)

results_sig <- results_df %>%
  filter(padj < 0.05, abs(log2FoldChange) > 1)
write.csv(results_sig, "Proteomics_results_significant.csv", row.names = FALSE)

# ===== 11. VOLCANO PLOT =====
plot_data <- results_df %>%
  mutate(
    significance = case_when(
      padj < 0.05 & log2FoldChange > 1 ~ "Upregulated",
      padj < 0.05 & log2FoldChange < -1 ~ "Downregulated",
      TRUE ~ "Not Significant"
    ),
    label = case_when(
      Genes == "TRMT2A" ~ Genes,
      TRUE ~ ""
    )
  )

# Count proteins in each category
cat("\n=== Protein Categories ===\n")
category_counts <- plot_data %>%
  group_by(significance) %>%
  summarise(n = n()) %>%
  arrange(desc(n))
print(category_counts)

# Calculate symmetric x-axis limits
max_abs_lfc <- max(abs(plot_data$log2FoldChange), na.rm = TRUE)
x_limit <- ceiling(max_abs_lfc)

# Create volcano plot
volcano <- ggplot(plot_data, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(color = significance), alpha = 0.6, size = 5) +
  scale_color_manual(values = c(
    "Upregulated" = "#1a80bb",
    "Downregulated" = "#a00000",
    "Not Significant" = "grey70"
  )) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "black", alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "blue") +
  geom_text_repel(aes(label = label), size = 10, max.overlaps = Inf,
                  min.segment.length = 0, box.padding = 0.5,
                  fontface = "bold") +
  scale_x_continuous(limits = c(-x_limit, x_limit)) +
  labs(
    title = "Proteomics",
    x = expression(log[2]*FC~"(TRMT2A KO vs WT)"),
    y = expression(-log[10](adjusted~p*"-"*value)),
    color = "Regulation"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 40, face = "bold"),
    axis.title.x = element_text(size = 30, face = "bold"),
    axis.title.y = element_text(size = 30, face = "bold"),
    axis.text.x = element_text(size = 24),
    axis.text.y = element_text(size = 24),
    legend.title = element_text(size = 25, face = "bold"),
    legend.text = element_text(size = 20),
    legend.position = "none"
  )

ggsave("volcano_plot.pdf", volcano, width = 14, height = 10)
ggsave("volcano_plot.png", volcano, width = 14, height = 10, dpi = 300)

cat("\n✓ Volcano plot saved\n")
cat("\n✓ Limma analysis complete!\n")
