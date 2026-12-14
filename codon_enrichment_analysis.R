# ===== RELATIVE CODON USAGE ANALYSIS =====
# Following the approach from: "Modifications in the T arm of tRNA..."
# Calculates relative codon usage at gene-specific and group-level

library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(ggrepel)

cat("========================================\n")
cat("RELATIVE CODON USAGE ANALYSIS\n")
cat("Following E. coli tRNA T-arm Paper\n")
cat("========================================\n\n")

# ===== 1. LOAD DATA =====
cat("Loading data...\n")

# Load proteomics results
proteomics <- read.csv("Proteomics_Results/Proteomics_results_all_proteins.csv")

# Load codon frequency matrix
if(!file.exists("Codon_Analysis/Codon_frequency_data.csv")) {
  stop("Codon frequency data not found. Please run the main codon analysis first.")
}

codon_data <- read.csv("Codon_Analysis/Codon_frequency_data.csv")

# Extract codon matrix
all_codons <- c("AAA", "AAC", "AAG", "AAT", "ACA", "ACC", "ACG", "ACT",
                "AGA", "AGC", "AGG", "AGT", "ATA", "ATC", "ATG", "ATT",
                "CAA", "CAC", "CAG", "CAT", "CCA", "CCC", "CCG", "CCT",
                "CGA", "CGC", "CGG", "CGT", "CTA", "CTC", "CTG", "CTT",
                "GAA", "GAC", "GAG", "GAT", "GCA", "GCC", "GCG", "GCT",
                "GGA", "GGC", "GGG", "GGT", "GTA", "GTC", "GTG", "GTT",
                "TAC", "TAT", "TCA", "TCC", "TCG", "TCT", "TGC", "TGG",
                "TGT", "TTA", "TTC", "TTG", "TTT")

codon_matrix <- as.matrix(codon_data[, all_codons])
rownames(codon_matrix) <- codon_data$Genes

# Genetic code
genetic_code <- c(
  TTT="Phe", TTC="Phe", TTA="Leu", TTG="Leu",
  TCT="Ser", TCC="Ser", TCA="Ser", TCG="Ser",
  TAT="Tyr", TAC="Tyr", TAA="Stop", TAG="Stop",
  TGT="Cys", TGC="Cys", TGA="Stop", TGG="Trp",
  CTT="Leu", CTC="Leu", CTA="Leu", CTG="Leu",
  CCT="Pro", CCC="Pro", CCA="Pro", CCG="Pro",
  CAT="His", CAC="His", CAA="Gln", CAG="Gln",
  CGT="Arg", CGC="Arg", CGA="Arg", CGG="Arg",
  ATT="Ile", ATC="Ile", ATA="Ile", ATG="Met",
  ACT="Thr", ACC="Thr", ACA="Thr", ACG="Thr",
  AAT="Asn", AAC="Asn", AAA="Lys", AAG="Lys",
  AGT="Ser", AGC="Ser", AGA="Arg", AGG="Arg",
  GTT="Val", GTC="Val", GTA="Val", GTG="Val",
  GCT="Ala", GCC="Ala", GCA="Ala", GCG="Ala",
  GAT="Asp", GAC="Asp", GAA="Glu", GAG="Glu",
  GGT="Gly", GGC="Gly", GGA="Gly", GGG="Gly"
)

cat("✓ Data loaded\n")
cat("  Genes with codon data:", nrow(codon_matrix), "\n\n")

# ===== 2. DEFINE GENE GROUPS =====
cat("Defining gene groups...\n")

# Upregulated genes
upregulated <- proteomics %>%
  filter(padj < 0.05, log2FoldChange > 1) %>%
  filter(Genes %in% rownames(codon_matrix)) %>%
  pull(Genes)

# Downregulated genes
downregulated <- proteomics %>%
  filter(padj < 0.05, log2FoldChange < -1) %>%
  filter(Genes %in% rownames(codon_matrix)) %>%
  pull(Genes)

# Background genes (background)
background <- proteomics %>%
  filter(padj >= 0.05 | abs(log2FoldChange) < 1) %>%
  filter(Genes %in% rownames(codon_matrix)) %>%
  pull(Genes)

# All genes (genome background)
all_genes <- rownames(codon_matrix)

cat("  Upregulated:", length(upregulated), "genes\n")
cat("  Downregulated:", length(downregulated), "genes\n")
cat("  Background:", length(background), "genes\n")
cat("  Total genome:", length(all_genes), "genes\n\n")

# ===== 3. HELPER FUNCTION: CALCULATE FREQUENCY PER 1000 CODONS =====

# For a set of genes, calculate the frequency per 1000 codons for each codon
calculate_freq_per_1000 <- function(gene_list, codon_matrix) {
  
  # Sum codon counts across all genes in the list
  total_counts <- colSums(codon_matrix[gene_list, , drop = FALSE])
  
  # Total number of codons
  total_codons <- sum(total_counts)
  
  # Frequency per 1000
  freq_per_1000 <- (total_counts / total_codons) * 1000
  
  return(freq_per_1000)
}

# ===== 4. CALCULATE GENOME AND BACKGROUND FREQUENCIES =====
cat("Calculating reference frequencies...\n")

# Genome-wide frequency (all genes)
genome_freq <- calculate_freq_per_1000(all_genes, codon_matrix)

# Background proteins frequency (experimental background)
if(length(background) > 0) {
  background_freq <- calculate_freq_per_1000(background, codon_matrix)
} else {
  cat("! No background proteins found, using genome as background\n")
  background_freq <- genome_freq
}

cat("✓ Reference frequencies calculated\n\n")

# ===== 5. ANALYSIS 1: GENE-SPECIFIC RELATIVE CODON USAGE =====
cat("========================================\n")
cat("ANALYSIS 1: GENE-SPECIFIC RELATIVE USAGE\n")
cat("========================================\n\n")

# Function to calculate relative usage for individual genes
calculate_gene_relative_usage <- function(gene_name, codon_matrix, reference_freq) {
  
  gene_counts <- codon_matrix[gene_name, ]
  total_codons <- sum(gene_counts)
  
  if(total_codons == 0) return(rep(NA, length(gene_counts)))
  
  # Frequency per 1000 for this gene
  gene_freq <- (gene_counts / total_codons) * 1000
  
  # Relative usage
  relative_usage <- gene_freq / reference_freq
  
  return(relative_usage)
}

# Calculate for upregulated genes (vs genome)
cat("Calculating gene-specific relative usage (vs genome)...\n")

gene_specific_up_vs_genome <- matrix(NA, nrow = length(upregulated), ncol = length(all_codons))
rownames(gene_specific_up_vs_genome) <- upregulated
colnames(gene_specific_up_vs_genome) <- all_codons

for(i in 1:length(upregulated)) {
  gene_specific_up_vs_genome[i, ] <- calculate_gene_relative_usage(upregulated[i], codon_matrix, genome_freq)
}

# Calculate for downregulated genes (vs genome)
if(length(downregulated) > 0) {
  gene_specific_down_vs_genome <- matrix(NA, nrow = length(downregulated), ncol = length(all_codons))
  rownames(gene_specific_down_vs_genome) <- downregulated
  colnames(gene_specific_down_vs_genome) <- all_codons
  
  for(i in 1:length(downregulated)) {
    gene_specific_down_vs_genome[i, ] <- calculate_gene_relative_usage(downregulated[i], codon_matrix, genome_freq)
  }
}

cat("✓ Gene-specific relative usage (vs genome) calculated\n")

# Calculate for upregulated genes (vs background)
cat("Calculating gene-specific relative usage (vs background)...\n")

gene_specific_up_vs_background <- matrix(NA, nrow = length(upregulated), ncol = length(all_codons))
rownames(gene_specific_up_vs_background) <- upregulated
colnames(gene_specific_up_vs_background) <- all_codons

for(i in 1:length(upregulated)) {
  gene_specific_up_vs_background[i, ] <- calculate_gene_relative_usage(upregulated[i], codon_matrix, background_freq)
}

# Calculate for downregulated genes (vs background)
if(length(downregulated) > 0) {
  gene_specific_down_vs_background <- matrix(NA, nrow = length(downregulated), ncol = length(all_codons))
  rownames(gene_specific_down_vs_background) <- downregulated
  colnames(gene_specific_down_vs_background) <- all_codons
  
  for(i in 1:length(downregulated)) {
    gene_specific_down_vs_background[i, ] <- calculate_gene_relative_usage(downregulated[i], codon_matrix, background_freq)
  }
}

cat("✓ Gene-specific relative usage (vs background) calculated\n\n")

# Save results - vs genome
write.csv(as.data.frame(gene_specific_up_vs_genome) %>% rownames_to_column("Gene"), 
          "GeneSpecific_RelativeUsage_Upregulated_vs_Genome.csv", row.names = FALSE)

if(length(downregulated) > 0) {
  write.csv(as.data.frame(gene_specific_down_vs_genome) %>% rownames_to_column("Gene"), 
            "GeneSpecific_RelativeUsage_Downregulated_vs_Genome.csv", row.names = FALSE)
}

# Save results - vs background
write.csv(as.data.frame(gene_specific_up_vs_background) %>% rownames_to_column("Gene"), 
          "GeneSpecific_RelativeUsage_Upregulated_vs_Background.csv", row.names = FALSE)

if(length(downregulated) > 0) {
  write.csv(as.data.frame(gene_specific_down_vs_background) %>% rownames_to_column("Gene"), 
            "GeneSpecific_RelativeUsage_Downregulated_vs_Background.csv", row.names = FALSE)
}

cat("✓ All gene-specific relative usage files saved\n\n")

# ===== 6. ANALYSIS 2: GROUP-LEVEL RELATIVE USAGE (VS GENOME) =====
cat("========================================\n")
cat("ANALYSIS 2: GROUP-LEVEL USAGE VS GENOME\n")
cat("========================================\n\n")

# Calculate group frequencies
upregulated_freq <- calculate_freq_per_1000(upregulated, codon_matrix)

if(length(downregulated) > 0) {
  downregulated_freq <- calculate_freq_per_1000(downregulated, codon_matrix)
}

# Calculate relative usage
group_relative_up_vs_genome <- upregulated_freq / genome_freq

if(length(downregulated) > 0) {
  group_relative_down_vs_genome <- downregulated_freq / genome_freq
}

# Create summary table
group_vs_genome_summary <- data.frame(
  Codon = all_codons,
  AminoAcid = genetic_code[all_codons],
  Genome_Freq = genome_freq,
  Upregulated_Freq = upregulated_freq,
  Upregulated_RelativeUsage = group_relative_up_vs_genome
)

if(length(downregulated) > 0) {
  group_vs_genome_summary$Downregulated_Freq <- downregulated_freq
  group_vs_genome_summary$Downregulated_RelativeUsage <- group_relative_down_vs_genome
}

write.csv(group_vs_genome_summary, "GroupLevel_RelativeUsage_vs_Genome.csv", row.names = FALSE)

cat("✓ Group-level relative usage (vs genome) calculated\n\n")

# Print top enriched/depleted codons
cat("Top 10 enriched codons (Upregulated vs Genome):\n")
print(group_vs_genome_summary %>% 
        arrange(desc(Upregulated_RelativeUsage)) %>% 
        select(Codon, AminoAcid, Upregulated_RelativeUsage) %>%
        head(10))

cat("\nTop 10 depleted codons (Upregulated vs Genome):\n")
print(group_vs_genome_summary %>% 
        arrange(Upregulated_RelativeUsage) %>% 
        select(Codon, AminoAcid, Upregulated_RelativeUsage) %>%
        head(10))

cat("\n")

# ===== 7. ANALYSIS 3: GROUP-LEVEL RELATIVE USAGE (VS UNCHANGED) =====
cat("========================================\n")
cat("ANALYSIS 3: GROUP-LEVEL USAGE VS UNCHANGED\n")
cat("========================================\n\n")

# Calculate relative usage
group_relative_up_vs_background <- upregulated_freq / background_freq

if(length(downregulated) > 0) {
  group_relative_down_vs_background <- downregulated_freq / background_freq
}

# Create summary table
group_vs_background_summary <- data.frame(
  Codon = all_codons,
  AminoAcid = genetic_code[all_codons],
  Background_Freq = background_freq,
  Upregulated_Freq = upregulated_freq,
  Upregulated_RelativeUsage = group_relative_up_vs_background
)

if(length(downregulated) > 0) {
  group_vs_background_summary$Downregulated_Freq <- downregulated_freq
  group_vs_background_summary$Downregulated_RelativeUsage <- group_relative_down_vs_background
}

write.csv(group_vs_background_summary, "GroupLevel_RelativeUsage_vs_Background.csv", row.names = FALSE)

cat("✓ Group-level relative usage (vs background) calculated\n\n")

# Print top enriched/depleted codons
cat("Top 10 enriched codons (Upregulated vs Background):\n")
print(group_vs_background_summary %>% 
        arrange(desc(Upregulated_RelativeUsage)) %>% 
        select(Codon, AminoAcid, Upregulated_RelativeUsage) %>%
        head(10))

cat("\nTop 10 depleted codons (Upregulated vs Background):\n")
print(group_vs_background_summary %>% 
        arrange(Upregulated_RelativeUsage) %>% 
        select(Codon, AminoAcid, Upregulated_RelativeUsage) %>%
        head(10))

cat("\n")

# ===== 7.5. PREPARE CODON ORDERING AND LABELING (FOR ALL VISUALIZATIONS) =====

# Ensure Biostrings is loaded for anticodon calculation
if (!requireNamespace("Biostrings", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
  BiocManager::install("Biostrings")
}
library(Biostrings)

# Helper function to get anticodon
get_anticodon <- function(codon) {
  return(as.character(reverseComplement(DNAString(codon))))
}

# Order codons by amino acid, then alphabetically within each amino acid
codon_order_df <- data.frame(
  Codon = all_codons,
  AminoAcid = genetic_code[all_codons],
  Anticodon = sapply(all_codons, get_anticodon),
  stringsAsFactors = FALSE
) %>%
  arrange(AminoAcid, Codon)

ordered_codons <- codon_order_df$Codon

# Create detailed labels: Codon (AA-Anticodon)
codon_labels <- paste0(codon_order_df$Codon, " (", 
                       codon_order_df$AminoAcid, "-", 
                       codon_order_df$Anticodon, ")")
names(codon_labels) <- codon_order_df$Codon

cat("✓ Codon ordering and labeling prepared\n\n")

# ===== 8. VISUALIZATION: HEATMAP OF GROUP-LEVEL RELATIVE USAGE =====
cat("Creating heatmaps...\n")

# Prepare data for heatmap (vs Genome) - with ordered codons
if(length(downregulated) > 0) {
  heatmap_data_genome <- data.frame(
    Codon = all_codons,
    Upregulated = group_relative_up_vs_genome,
    Downregulated = group_relative_down_vs_genome,
    row.names = NULL
  ) %>%
    mutate(Codon = factor(Codon, levels = ordered_codons)) %>%
    arrange(Codon) %>%
    column_to_rownames("Codon") %>%
    as.matrix()
} else {
  heatmap_data_genome <- data.frame(
    Codon = all_codons,
    Upregulated = group_relative_up_vs_genome,
    row.names = NULL
  ) %>%
    mutate(Codon = factor(Codon, levels = ordered_codons)) %>%
    arrange(Codon) %>%
    column_to_rownames("Codon") %>%
    as.matrix()
}

# Update row labels with detailed format
rownames(heatmap_data_genome) <- codon_labels[rownames(heatmap_data_genome)]

# Annotation (ordered by amino acid)
row_annotation <- data.frame(
  AminoAcid = codon_order_df$AminoAcid,
  row.names = codon_labels
)

# Color scheme
max_val <- max(abs(log2(heatmap_data_genome)), na.rm = TRUE)
color_breaks <- seq(-max_val, max_val, length.out = 101)
colors <- colorRampPalette(c("red", "white", "dark green"))(100)

# Create heatmap (vs Genome)
pdf("Heatmap_RelativeUsage_vs_Genome.pdf", width = 14, height = 18)
par(mar = c(1, 1, 1, 8))
pheatmap(
  log2(heatmap_data_genome),
  color = colors,
  breaks = color_breaks,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  annotation_row = row_annotation,
  annotation_legend = TRUE,
  show_rownames = TRUE,
  fontsize_row = 7,
  fontsize_col = 12,
  main = "Relative Codon Usage vs Genome\nLog2(Relative Usage)\nOrdered by Amino Acid",
  border_color = NA,
  angle_col = 0,
  legend = TRUE
)
dev.off()

png("Heatmap_RelativeUsage_vs_Genome.png", width = 1600, height = 2000, res = 120)
par(mar = c(1, 1, 1, 8))
pheatmap(
  log2(heatmap_data_genome),
  color = colors,
  breaks = color_breaks,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  annotation_row = row_annotation,
  annotation_legend = TRUE,
  show_rownames = TRUE,
  fontsize_row = 7,
  fontsize_col = 12,
  main = "Relative Codon Usage vs Genome\nLog2(Relative Usage)\nOrdered by Amino Acid",
  border_color = NA,
  angle_col = 0,
  legend = TRUE
)
dev.off()

cat("✓ Heatmap (vs Genome) saved\n")

# Prepare data for heatmap (vs Background)
if(length(downregulated) > 0) {
  heatmap_data_background <- data.frame(
    Codon = all_codons,
    Upregulated = group_relative_up_vs_background,
    Downregulated = group_relative_down_vs_background,
    row.names = NULL
  ) %>%
    mutate(Codon = factor(Codon, levels = ordered_codons)) %>%
    arrange(Codon) %>%
    column_to_rownames("Codon") %>%
    as.matrix()
} else {
  heatmap_data_background <- data.frame(
    Codon = all_codons,
    Upregulated = group_relative_up_vs_background,
    row.names = NULL
  ) %>%
    mutate(Codon = factor(Codon, levels = ordered_codons)) %>%
    arrange(Codon) %>%
    column_to_rownames("Codon") %>%
    as.matrix()
}

rownames(heatmap_data_background) <- codon_labels[rownames(heatmap_data_background)]

max_val_unch <- max(abs(log2(heatmap_data_background)), na.rm = TRUE)
color_breaks_unch <- seq(-max_val_unch, max_val_unch, length.out = 101)

pdf("Heatmap_RelativeUsage_vs_Background.pdf", width = 18, height = 18)
par(mar = c(1, 1, 1, 8))  # bottom, left, top, right margins
pheatmap(
  log2(heatmap_data_background),
  color = colors,
  breaks = color_breaks_unch,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  annotation_row = row_annotation,
  annotation_legend = TRUE,
  show_rownames = TRUE,
  fontsize_row = 12,
  fontsize_col = 12,
    cellwidth = 150,  # ADD THIS - makes columns narrower
  main = "Relative Codon Usage vs Background Proteins\nLog2(Relative Usage)",
  border_color = NA,
  angle_col = 0,
  legend = TRUE
)
dev.off()

png("Heatmap_RelativeUsage_vs_Background.png", width = 2000, height = 2000, res = 120)
par(mar = c(1, 1, 1, 8))
pheatmap(
  log2(heatmap_data_background),
  color = colors,
  breaks = color_breaks_unch,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  annotation_row = row_annotation,
  annotation_legend = TRUE,
  show_rownames = TRUE,
  fontsize_row = 12,
  fontsize_col = 12,
    cellwidth = 150,  # ADD THIS - makes columns narrower
  main = "Relative Codon Usage vs Background Proteins\nLog2(Relative Usage)",
  border_color = NA,
  angle_col = 0,
  legend = TRUE
)
dev.off()

cat("✓ Heatmap (vs Background) saved\n\n")

# ===== 9. VISUALIZATION: BAR PLOTS =====
cat("Creating bar plots...\n")

# UPREGULATED vs Genome
top_codons_genome_up <- group_vs_genome_summary %>%
  mutate(
    Anticodon = sapply(Codon, get_anticodon),
    log2_relative = log2(Upregulated_RelativeUsage),
    Codon_label = paste0(Codon, " (", AminoAcid, "-", Anticodon, ")")
  ) %>%
  arrange(desc(abs(log2_relative))) %>%
  head(50) %>%
  mutate(Codon_label = factor(Codon_label, levels = rev(Codon_label)))

bar_genome_up <- ggplot(top_codons_genome_up, aes(x = log2_relative, y = Codon_label, fill = log2_relative > 0)) +
  geom_col() +
  geom_vline(xintercept = 0, linetype = "solid", color = "black") +
  scale_fill_manual(
    values = c("TRUE" = "#E41A1C", "FALSE" = "#377EB8"),
    labels = c("Enriched", "Depleted"),
    name = ""
  ) +
  labs(
    title = "Altered Codon Relative Usage - UPREGULATED",
    subtitle = "Upregulated Proteins vs Genome",
    x = "Log2(Relative Usage)",
    y = "Codon (Amino Acid-Anticodon)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "top"
  )

ggsave("Barplot_RelativeUsage_Upregulated_vs_Genome.pdf", bar_genome_up, width = 10, height = 12)
ggsave("Barplot_RelativeUsage_Upregulated_vs_Genome.png", bar_genome_up, width = 10, height = 12, dpi = 300)

cat("✓ Bar plot (Upregulated vs Genome) saved\n")

# DOWNREGULATED vs Genome (if data exists)
if(length(downregulated) > 0 && "Downregulated_RelativeUsage" %in% colnames(group_vs_genome_summary)) {
  top_codons_genome_down <- group_vs_genome_summary %>%
    mutate(
      Anticodon = sapply(Codon, get_anticodon),
      log2_relative = log2(Downregulated_RelativeUsage),
      Codon_label = paste0(Codon, " (", AminoAcid, "-", Anticodon, ")")
    ) %>%
    arrange(desc(abs(log2_relative))) %>%
    head(50) %>%
    mutate(Codon_label = factor(Codon_label, levels = rev(Codon_label)))
  
  bar_genome_down <- ggplot(top_codons_genome_down, aes(x = log2_relative, y = Codon_label, fill = log2_relative > 0)) +
    geom_col() +
    geom_vline(xintercept = 0, linetype = "solid", color = "black") +
    scale_fill_manual(
      values = c("TRUE" = "#E41A1C", "FALSE" = "#377EB8"),
      labels = c("Enriched", "Depleted"),
      name = ""
    ) +
    labs(
      title = "Altered Codon Relative Usage - DOWNREGULATED",
      subtitle = "Downregulated Proteins vs Genome",
      x = "Log2(Relative Usage)",
      y = "Codon (Amino Acid-Anticodon)"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      legend.position = "top"
    )
  
  ggsave("Barplot_RelativeUsage_Downregulated_vs_Genome.pdf", bar_genome_down, width = 10, height = 12)
  ggsave("Barplot_RelativeUsage_Downregulated_vs_Genome.png", bar_genome_down, width = 10, height = 12, dpi = 300)
  
  cat("✓ Bar plot (Downregulated vs Genome) saved\n")
}

# UPREGULATED vs Background
top_codons_background_up <- group_vs_background_summary %>%
  mutate(
    Anticodon = sapply(Codon, get_anticodon),
    log2_relative = log2(Upregulated_RelativeUsage),
    Codon_label = paste0(Codon, " (", AminoAcid, "-", Anticodon, ")")
  ) %>%
  arrange(desc(abs(log2_relative))) %>%
  head(50) %>%
  mutate(Codon_label = factor(Codon_label, levels = rev(Codon_label)))

bar_background_up <- ggplot(top_codons_background_up, aes(x = log2_relative, y = Codon_label, fill = log2_relative > 0)) +
  geom_col() +
  geom_vline(xintercept = 0, linetype = "solid", color = "black") +
  scale_fill_manual(
    values = c("TRUE" = "#E41A1C", "FALSE" = "#377EB8"),
    labels = c("Enriched", "Depleted"),
    name = ""
  ) +
  labs(
    title = "Altered Codon Relative Usage - UPREGULATED",
    subtitle = "Upregulated Proteins vs Background",
    x = "Log2(Relative Usage)",
    y = "Codon (Amino Acid-Anticodon)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "top"
  )

ggsave("Barplot_RelativeUsage_Upregulated_vs_Background.pdf", bar_background_up, width = 10, height = 12)
ggsave("Barplot_RelativeUsage_Upregulated_vs_Background.png", bar_background_up, width = 10, height = 12, dpi = 300)

cat("✓ Bar plot (Upregulated vs Background) saved\n")

# DOWNREGULATED vs Background (if data exists)
if(length(downregulated) > 0 && "Downregulated_RelativeUsage" %in% colnames(group_vs_background_summary)) {
  top_codons_background_down <- group_vs_background_summary %>%
    mutate(
      Anticodon = sapply(Codon, get_anticodon),
      log2_relative = log2(Downregulated_RelativeUsage),
      Codon_label = paste0(Codon, " (", AminoAcid, "-", Anticodon, ")")
    ) %>%
    arrange(desc(abs(log2_relative))) %>%
    head(50) %>%
    mutate(Codon_label = factor(Codon_label, levels = rev(Codon_label)))
  
  bar_background_down <- ggplot(top_codons_background_down, aes(x = log2_relative, y = Codon_label, fill = log2_relative > 0)) +
    geom_col() +
    geom_vline(xintercept = 0, linetype = "solid", color = "black") +
    scale_fill_manual(
      values = c("TRUE" = "#E41A1C", "FALSE" = "#377EB8"),
      labels = c("Enriched", "Depleted"),
      name = ""
    ) +
    labs(
      title = "Altered Codon Relative Usage - DOWNREGULATED",
      subtitle = "Downregulated Proteins vs Background",
      x = "Log2(Relative Usage)",
      y = "Codon (Amino Acid-Anticodon)"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      legend.position = "top"
    )
  
  ggsave("Barplot_RelativeUsage_Downregulated_vs_Background.pdf", bar_background_down, width = 10, height = 12)
  ggsave("Barplot_RelativeUsage_Downregulated_vs_Background.png", bar_background_down, width = 10, height = 12, dpi = 300)
  
  cat("✓ Bar plot (Downregulated vs Background) saved\n")
}

cat("\n")

# ===== 10. VISUALIZATION: SCATTER PLOT (UP vs DOWN) =====
if(length(downregulated) > 0) {
  cat("Creating scatter plot comparing Up vs Down...\n")
  
  scatter_data <- data.frame(
    Codon = all_codons,
    AminoAcid = genetic_code[all_codons],
    Anticodon = sapply(all_codons, get_anticodon),
    Up_vs_Genome = group_relative_up_vs_genome,
    Down_vs_Genome = group_relative_down_vs_genome,
    Up_vs_Background = group_relative_up_vs_background,
    Down_vs_Background = group_relative_down_vs_background
  ) %>%
    mutate(
      Codon_label = paste0(Codon, " (", AminoAcid, "-", Anticodon, ")")
    )
  
  # Scatter plot (vs Genome)
  scatter_genome <- ggplot(scatter_data, aes(x = Down_vs_Genome, y = Up_vs_Genome)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = 1, linetype = "dotted", color = "black") +
    geom_vline(xintercept = 1, linetype = "dotted", color = "black") +
    geom_point(aes(color = AminoAcid), size = 3, alpha = 0.7) +
    geom_text_repel(
      data = scatter_data %>% filter(abs(log2(Up_vs_Genome)) > 0.3 | abs(log2(Down_vs_Genome)) > 0.3),
      aes(label = Codon_label),
      size = 3,
      max.overlaps = 20
    ) +
    scale_x_continuous(
      trans = "log2",
      breaks = c(0.5, 0.67, 0.8, 1.0, 1.25, 1.5, 2.0),
      labels = c("0.5", "0.67", "0.8", "1.0", "1.25", "1.5", "2.0")
    ) +
    scale_y_continuous(
      trans = "log2",
      breaks = c(0.5, 0.67, 0.8, 1.0, 1.25, 1.5, 2.0),
      labels = c("0.5", "0.67", "0.8", "1.0", "1.25", "1.5", "2.0")
    ) +
    labs(
      title = "Relative Codon Usage: Up vs Down",
      subtitle = "Both compared to genome background",
      x = "Relative Usage (Downregulated / Genome)",
      y = "Relative Usage (Upregulated / Genome)",
      color = "Amino Acid"
    ) +
    coord_fixed() +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      legend.position = "right",
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  ggsave("Scatter_RelativeUsage_Up_vs_Down_Genome.pdf", scatter_genome, width = 12, height = 10)
  ggsave("Scatter_RelativeUsage_Up_vs_Down_Genome.png", scatter_genome, width = 12, height = 10, dpi = 300)
  
# Scatter plot (vs Background) - NOW WITH AXIS BREAKS
  scatter_background <- ggplot(scatter_data, aes(x = Down_vs_Background, y = Up_vs_Background)) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey50") +
    geom_hline(yintercept = 1, linetype = "dotted", color = "black") +
    geom_vline(xintercept = 1, linetype = "dotted", color = "black") +
    geom_point(aes(color = AminoAcid), size = 3, alpha = 0.7) +
    geom_text_repel(
      data = scatter_data %>% filter(abs(log2(Up_vs_Background)) > 0.3 | abs(log2(Down_vs_Background)) > 0.3),
      aes(label = Codon_label),
      size = 3,
      max.overlaps = 20
    ) +
    scale_x_continuous(
      trans = "log2",
      breaks = c(0.5, 0.67, 0.8, 1.0, 1.25, 1.5, 2.0),
      labels = c("0.5", "0.67", "0.8", "1.0", "1.25", "1.5", "2.0")
    ) +
    scale_y_continuous(
      trans = "log2",
      breaks = c(0.5, 0.67, 0.8, 1.0, 1.25, 1.5, 2.0),
      labels = c("0.5", "0.67", "0.8", "1.0", "1.25", "1.5", "2.0")
    ) +
    labs(
      title = "Relative Codon Usage: Up vs Down",
      subtitle = "Both compared to background proteins",
      x = "Relative Usage (Downregulated / Background)",
      y = "Relative Usage (Upregulated / Background)",
      color = "Amino Acid"
    ) +
    coord_fixed() +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      legend.position = "right",
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  ggsave("Scatter_RelativeUsage_Up_vs_Down_Background.pdf", scatter_background, width = 12, height = 10)
  ggsave("Scatter_RelativeUsage_Up_vs_Down_Background.png", scatter_background, width = 12, height = 10, dpi = 300)
  
  cat("✓ Scatter plots saved\n\n")
}

# ===== 11. VISUALIZATION: GENE-SPECIFIC HEATMAPS =====
cat("Creating gene-specific heatmaps...\n")

# Calculate gene-specific relative usage vs UNCHANGED (not genome)
cat("Calculating gene-specific relative usage vs background...\n")

gene_specific_up_vs_background <- matrix(NA, nrow = length(upregulated), ncol = length(all_codons))
rownames(gene_specific_up_vs_background) <- upregulated
colnames(gene_specific_up_vs_background) <- all_codons

for(i in 1:length(upregulated)) {
  gene_specific_up_vs_background[i, ] <- calculate_gene_relative_usage(upregulated[i], codon_matrix, background_freq)
}

if(length(downregulated) > 0) {
  gene_specific_down_vs_background <- matrix(NA, nrow = length(downregulated), ncol = length(all_codons))
  rownames(gene_specific_down_vs_background) <- downregulated
  colnames(gene_specific_down_vs_background) <- all_codons
  
  for(i in 1:length(downregulated)) {
    gene_specific_down_vs_background[i, ] <- calculate_gene_relative_usage(downregulated[i], codon_matrix, background_freq)
  }
}

cat("✓ Gene-specific relative usage vs background calculated\n")

# Heatmap for upregulated genes (top 50 by fold change)
top_up_genes <- proteomics %>%
  filter(Genes %in% upregulated) %>%
  arrange(desc(log2FoldChange)) %>%
  head(100) %>%
  pull(Genes)

if(length(top_up_genes) > 0) {
  gene_heatmap_data <- gene_specific_up_vs_background[top_up_genes, ]
  
  # Remove rows and columns with NA/Inf values
  gene_heatmap_data <- gene_heatmap_data[rowSums(is.na(gene_heatmap_data)) == 0, ]
  gene_heatmap_data <- gene_heatmap_data[, colSums(is.na(gene_heatmap_data)) == 0]
  gene_heatmap_data[is.infinite(gene_heatmap_data)] <- NA
  gene_heatmap_data <- gene_heatmap_data[complete.cases(gene_heatmap_data), ]
  gene_heatmap_data[gene_heatmap_data == 0] <- 0.001
  
  if(nrow(gene_heatmap_data) > 2 && ncol(gene_heatmap_data) > 2) {
    
    gene_heatmap_log <- log2(gene_heatmap_data)
    gene_heatmap_log[is.na(gene_heatmap_log)] <- 0
    gene_heatmap_log[is.infinite(gene_heatmap_log)] <- 0
    
    # Order columns by amino acid
    col_order <- codon_order_df$Codon[codon_order_df$Codon %in% colnames(gene_heatmap_log)]
    gene_heatmap_log <- gene_heatmap_log[, col_order]
    
    # Create detailed column labels
    col_labels <- paste0(col_order, " (", 
                        genetic_code[col_order], "-", 
                        sapply(col_order, get_anticodon), ")")
    colnames(gene_heatmap_log) <- col_labels
    
    # Update annotation
    row_annotation_filtered <- data.frame(
      AminoAcid = genetic_code[col_order],
      row.names = col_labels
    )
    
    pdf("Heatmap_GeneSpecific_Top50_Upregulated.pdf", width = 18, height = 12)
    pheatmap(
      gene_heatmap_log,
      color = colors,
      breaks = seq(-2, 2, length.out = 101),
      cluster_rows = TRUE,
      cluster_cols = FALSE,  # Keep amino acid order
      clustering_distance_rows = "euclidean",
      clustering_method = "average",
      annotation_col = row_annotation_filtered,
      show_rownames = TRUE,
      show_colnames = TRUE,
      fontsize_row = 6,
      fontsize_col = 6,
      main = "Gene-Specific Relative Codon Usage\nUpregulated Genes vs Background Proteins\nLog2(Relative Usage)",
      border_color = NA,
      angle_col = 90
    )
    dev.off()
    
    png("Heatmap_GeneSpecific_Top50_Upregulated.png", width = 2160, height = 1440, res = 120)
    pheatmap(
      gene_heatmap_log,
      color = colors,
      breaks = seq(-2, 2, length.out = 101),
      cluster_rows = TRUE,
      cluster_cols = FALSE,
      clustering_distance_rows = "euclidean",
      clustering_method = "average",
      annotation_col = row_annotation_filtered,
      show_rownames = TRUE,
      show_colnames = TRUE,
      fontsize_row = 6,
      fontsize_col = 6,
      main = "Gene-Specific Relative Codon Usage\nUpregulated Genes vs Background Proteins\nLog2(Relative Usage)",
      border_color = NA,
      angle_col = 90
    )
    dev.off()
    
    cat("✓ Gene-specific heatmap (upregulated) saved\n")
  } else {
    cat("! Not enough valid data for upregulated gene heatmap\n")
  }
}

# Heatmap for downregulated genes (top 50 by fold change)
if(length(downregulated) > 0) {
  top_down_genes <- proteomics %>%
    filter(Genes %in% downregulated) %>%
    arrange(log2FoldChange) %>%
    head(100) %>%
    pull(Genes)
  
  if(length(top_down_genes) > 0) {
    gene_heatmap_data_down <- gene_specific_down_vs_background[top_down_genes, ]
    
    gene_heatmap_data_down <- gene_heatmap_data_down[rowSums(is.na(gene_heatmap_data_down)) == 0, ]
    gene_heatmap_data_down <- gene_heatmap_data_down[, colSums(is.na(gene_heatmap_data_down)) == 0]
    gene_heatmap_data_down[is.infinite(gene_heatmap_data_down)] <- NA
    gene_heatmap_data_down <- gene_heatmap_data_down[complete.cases(gene_heatmap_data_down), ]
    gene_heatmap_data_down[gene_heatmap_data_down == 0] <- 0.001
    
    if(nrow(gene_heatmap_data_down) > 2 && ncol(gene_heatmap_data_down) > 2) {
      
      gene_heatmap_log_down <- log2(gene_heatmap_data_down)
      gene_heatmap_log_down[is.na(gene_heatmap_log_down)] <- 0
      gene_heatmap_log_down[is.infinite(gene_heatmap_log_down)] <- 0
      
      # Order columns by amino acid
      col_order_down <- codon_order_df$Codon[codon_order_df$Codon %in% colnames(gene_heatmap_log_down)]
      gene_heatmap_log_down <- gene_heatmap_log_down[, col_order_down]
      
      # Create detailed column labels
      col_labels_down <- paste0(col_order_down, " (", 
                                genetic_code[col_order_down], "-", 
                                sapply(col_order_down, get_anticodon), ")")
      colnames(gene_heatmap_log_down) <- col_labels_down
      
      # Update annotation
      row_annotation_filtered_down <- data.frame(
        AminoAcid = genetic_code[col_order_down],
        row.names = col_labels_down
      )
      
      pdf("Heatmap_GeneSpecific_Top50_Downregulated.pdf", width = 18, height = 12)
      pheatmap(
        gene_heatmap_log_down,
        color = colors,
        breaks = seq(-2, 2, length.out = 101),
        cluster_rows = TRUE,
        cluster_cols = FALSE,
        clustering_distance_rows = "euclidean",
        clustering_method = "average",
        annotation_col = row_annotation_filtered_down,
        show_rownames = TRUE,
        show_colnames = TRUE,
        fontsize_row = 6,
        fontsize_col = 6,
        main = "Gene-Specific Relative Codon Usage\nDownregulated Genes vs Background Proteins\nLog2(Relative Usage)",
        border_color = NA,
        angle_col = 90
      )
      dev.off()
      
      png("Heatmap_GeneSpecific_Top50_Downregulated.png", width = 2160, height = 1440, res = 120)
      pheatmap(
        gene_heatmap_log_down,
        color = colors,
        breaks = seq(-2, 2, length.out = 101),
        cluster_rows = TRUE,
        cluster_cols = FALSE,
        clustering_distance_rows = "euclidean",
        clustering_method = "average",
        annotation_col = row_annotation_filtered_down,
        show_rownames = TRUE,
        show_colnames = TRUE,
        fontsize_row = 6,
        fontsize_col = 6,
        main = "Gene-Specific Relative Codon Usage\nDownregulated Genes vs Background Proteins\nLog2(Relative Usage)",
        border_color = NA,
        angle_col = 90
      )
      dev.off()
      
      cat("✓ Gene-specific heatmap (downregulated) saved\n")
    } else {
      cat("! Not enough valid data for downregulated gene heatmap\n")
    }
  }
}

cat("\n")

# ===== 12. STATISTICAL COMPARISON: UP vs UNCHANGED =====
cat("Performing statistical tests...\n")

# Wilcoxon test for each codon comparing upregulated vs background
statistical_results <- data.frame()

for(codon in all_codons) {
  # Get relative usage values for upregulated genes
  up_values <- gene_specific_up_vs_background[, codon]
  up_values <- up_values[!is.na(up_values) & is.finite(up_values)]
  
  # Get relative usage values for background genes (sample if too many)
  if(length(background) > 100) {
    background_sample <- sample(background, 100)
  } else {
    background_sample <- background
  }
  
  background_values <- sapply(background_sample, function(g) {
    calculate_gene_relative_usage(g, codon_matrix, genome_freq)[codon]
  })
  background_values <- background_values[!is.na(background_values) & is.finite(background_values)]
  
  # Perform Wilcoxon test
  if(length(up_values) >= 3 && length(background_values) >= 3) {
    test_result <- wilcox.test(up_values, background_values)
    p_val <- test_result$p.value
  } else {
    p_val <- NA
  }
  
  statistical_results <- rbind(statistical_results, data.frame(
    Codon = codon,
    AminoAcid = genetic_code[codon],
    Mean_Up = mean(up_values, na.rm = TRUE),
    Mean_Background = mean(background_values, na.rm = TRUE),
    Median_Up = median(up_values, na.rm = TRUE),
    Median_Background = median(background_values, na.rm = TRUE),
    p_value = p_val
  ))
}

# Multiple testing correction
statistical_results$p_adj <- p.adjust(statistical_results$p_value, method = "BH")
statistical_results$significant <- statistical_results$p_adj < 0.05

# Sort by significance
statistical_results <- statistical_results %>%
  arrange(p_adj)

write.csv(statistical_results, "Statistical_Comparison_Up_vs_Background.csv", row.names = FALSE)

cat("✓ Statistical tests complete\n")
cat("  Significant codons (FDR < 0.05):", sum(statistical_results$significant, na.rm = TRUE), "\n\n")

if(sum(statistical_results$significant, na.rm = TRUE) > 0) {
  cat("Top significant codons:\n")
  print(statistical_results %>% 
          filter(significant) %>% 
          select(Codon, AminoAcid, Mean_Up, Mean_Background, p_adj) %>%
          head(10))
  cat("\n")
}

# ===== 12.5. STATISTICAL COMPARISON: DOWN vs UNCHANGED =====
if(length(downregulated) > 0) {
  cat("Performing statistical tests for downregulated genes...\n")
  
  # Wilcoxon test for each codon comparing downregulated vs background
  statistical_results_down <- data.frame()
  
  for(codon in all_codons) {
    # Get relative usage values for downregulated genes
  down_values <- gene_specific_down_vs_background[, codon]
  down_values <- down_values[!is.na(down_values) & is.finite(down_values)]
    
    # Get relative usage values for background genes (sample if too many)
    if(length(background) > 100) {
      background_sample <- sample(background, 100)
    } else {
      background_sample <- background
    }
    
    background_values <- sapply(background_sample, function(g) {
      calculate_gene_relative_usage(g, codon_matrix, genome_freq)[codon]
    })
    background_values <- background_values[!is.na(background_values) & is.finite(background_values)]
    
    # Perform Wilcoxon test
    if(length(down_values) >= 3 && length(background_values) >= 3) {
      test_result <- wilcox.test(down_values, background_values)
      p_val <- test_result$p.value
    } else {
      p_val <- NA
    }
    
    statistical_results_down <- rbind(statistical_results_down, data.frame(
      Codon = codon,
      AminoAcid = genetic_code[codon],
      Mean_Down = mean(down_values, na.rm = TRUE),
      Mean_Background = mean(background_values, na.rm = TRUE),
      Median_Down = median(down_values, na.rm = TRUE),
      Median_Background = median(background_values, na.rm = TRUE),
      p_value = p_val
    ))
  }
  
  # Multiple testing correction
  statistical_results_down$p_adj <- p.adjust(statistical_results_down$p_value, method = "BH")
  statistical_results_down$significant <- statistical_results_down$p_adj < 0.05
  
  # Sort by significance
  statistical_results_down <- statistical_results_down %>%
    arrange(p_adj)
  
  write.csv(statistical_results_down, "Statistical_Comparison_Down_vs_Background.csv", row.names = FALSE)
  
  cat("✓ Statistical tests complete (Downregulated)\n")
  cat("  Significant codons (FDR < 0.05):", sum(statistical_results_down$significant, na.rm = TRUE), "\n\n")
  
  if(sum(statistical_results_down$significant, na.rm = TRUE) > 0) {
    cat("Top significant codons (Downregulated):\n")
    print(statistical_results_down %>% 
            filter(significant) %>% 
            select(Codon, AminoAcid, Mean_Down, Mean_Background, p_adj) %>%
            head(10))
    cat("\n")
  }
}

# ===== 12.6. VOLCANO PLOTS FOR STATISTICAL RESULTS =====
cat("Creating volcano plots for statistical results...\n")

# ===== VOLCANO PLOT 1: GENE-LEVEL WILCOXON TEST =====
cat("  Creating gene-level Wilcoxon volcano plot...\n")

# Volcano plot for UPREGULATED vs Background (Gene-level Wilcoxon)
volcano_data_up_wilcoxon <- statistical_results %>%
  mutate(
    log2_RelativeUsage = log2(Mean_Up / Mean_Background),  # Use mean from Wilcoxon test
    neg_log10_padj = -log10(p_adj),
    Anticodon = sapply(Codon, get_anticodon),
    Codon_label = paste0(Codon, " (", AminoAcid, "-", Anticodon, ")"),
    Significance = case_when(
      significant & log2_RelativeUsage > 0.3 ~ "Enriched",
      significant & log2_RelativeUsage < -0.3 ~ "Depleted",
      TRUE ~ "Not Significant"
    )
  )

volcano_up_wilcoxon <- ggplot(volcano_data_up_wilcoxon, 
                               aes(x = log2_RelativeUsage, y = neg_log10_padj, color = Significance)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = c(-0.3, 0.3), linetype = "dashed", color = "grey50") +
  geom_text_repel(
    data = volcano_data_up_wilcoxon %>% filter(significant),
    aes(label = Codon_label),
    size = 3,
    max.overlaps = 25,
    box.padding = 0.5
  ) +
  scale_color_manual(
    values = c("Enriched" = "#E41A1C", "Depleted" = "#377EB8", "Not Significant" = "grey70")
  ) +
  labs(
    title = "Codon Usage in Upregulated Proteins",
    subtitle = "Gene-level Wilcoxon test: Distribution comparison",
    x = "Log2(Mean Relative Usage Ratio)\nUpregulated genes / Background genes",
    y = "-Log10(FDR-adjusted p-value)",
    color = ""
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "top",
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank()
  )

ggsave("Volcano_GeneLevel_Wilcoxon_Upregulated.pdf", volcano_up_wilcoxon, width = 12, height = 10)
ggsave("Volcano_GeneLevel_Wilcoxon_Upregulated.png", volcano_up_wilcoxon, width = 12, height = 10, dpi = 300)

cat("  ✓ Gene-level Wilcoxon volcano plot saved (Upregulated)\n")

# Volcano plot for DOWNREGULATED vs Background (Gene-level Wilcoxon)
if(length(downregulated) > 0 && exists("statistical_results_down")) {
  volcano_data_down_wilcoxon <- statistical_results_down %>%
    mutate(
      log2_RelativeUsage = log2(Mean_Down / Mean_Background),  # Use mean from Wilcoxon test
      neg_log10_padj = -log10(p_adj),
      Anticodon = sapply(Codon, get_anticodon),
      Codon_label = paste0(Codon, " (", AminoAcid, "-", Anticodon, ")"),
      Significance = case_when(
        significant & log2_RelativeUsage > 0.3 ~ "Enriched",
        significant & log2_RelativeUsage < -0.3 ~ "Depleted",
        TRUE ~ "Not Significant"
      )
    )
  
  volcano_down_wilcoxon <- ggplot(volcano_data_down_wilcoxon, 
                                   aes(x = log2_RelativeUsage, y = neg_log10_padj, color = Significance)) +
    geom_point(size = 3, alpha = 0.7) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
    geom_vline(xintercept = c(-0.3, 0.3), linetype = "dashed", color = "grey50") +
    geom_text_repel(
      data = volcano_data_down_wilcoxon %>% filter(significant),
      aes(label = Codon_label),
      size = 3,
      max.overlaps = 25,
      box.padding = 0.5
    ) +
    scale_color_manual(
      values = c("Enriched" = "#E41A1C", "Depleted" = "#377EB8", "Not Significant" = "grey70")
    ) +
    labs(
      title = "Codon Usage in Downregulated Proteins",
      subtitle = "Gene-level Wilcoxon test: Distribution comparison",
      x = "Log2(Mean Relative Usage Ratio)\nDownregulated genes / Background genes",
      y = "-Log10(FDR-adjusted p-value)",
      color = ""
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      legend.position = "top",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  ggsave("Volcano_GeneLevel_Wilcoxon_Downregulated.pdf", volcano_down_wilcoxon, width = 12, height = 10)
  ggsave("Volcano_GeneLevel_Wilcoxon_Downregulated.png", volcano_down_wilcoxon, width = 12, height = 10, dpi = 300)
  
  cat("  ✓ Gene-level Wilcoxon volcano plot saved (Downregulated)\n")
}

# ===== VOLCANO PLOT 2: GROUP-LEVEL CHI-SQUARED TEST =====
cat("  Creating group-level Chi-squared volcano plot...\n")

# Perform Chi-squared test for each codon at group level
chisq_results_up <- data.frame()

for(codon in all_codons) {
  # Get counts for this codon
  up_count <- sum(codon_matrix[upregulated, codon])
  background_count <- sum(codon_matrix[background, codon])
  
  # Get total codons (excluding this codon)
  up_total <- sum(codon_matrix[upregulated, ]) - up_count
  background_total <- sum(codon_matrix[background, ]) - background_count
  
  # Create contingency table
  # Rows: Upregulated vs Background
  # Cols: This codon vs All other codons
  contingency_table <- matrix(c(up_count, up_total,
                                background_count, background_total),
                              nrow = 2, byrow = TRUE)
  
  # Perform Chi-squared test
  if(min(contingency_table) >= 5) {  # Check if valid for chi-squared
    chisq_test <- chisq.test(contingency_table)
    p_val <- chisq_test$p.value
  } else {
    # Use Fisher's exact test for small counts
    fisher_test <- fisher.test(contingency_table)
    p_val <- fisher_test$p.value
  }
  
  chisq_results_up <- rbind(chisq_results_up, data.frame(
    Codon = codon,
    AminoAcid = genetic_code[codon],
    Up_count = up_count,
    Background_count = background_count,
    Up_freq = (up_count / sum(codon_matrix[upregulated, ])) * 1000,
    Background_freq = (background_count / sum(codon_matrix[background, ])) * 1000,
    p_value = p_val
  ))
}

# FDR correction
chisq_results_up$p_adj <- p.adjust(chisq_results_up$p_value, method = "BH")
chisq_results_up$significant <- chisq_results_up$p_adj < 0.05

# Calculate relative usage
chisq_results_up$RelativeUsage <- chisq_results_up$Up_freq / chisq_results_up$Background_freq

# Save results
write.csv(chisq_results_up, "Statistical_ChiSq_Up_vs_Background.csv", row.names = FALSE)

cat("  ✓ Chi-squared test complete (Upregulated)\n")
cat("    Significant codons (FDR < 0.05):", sum(chisq_results_up$significant, na.rm = TRUE), "\n")

# Create volcano plot data
volcano_data_up_chisq <- chisq_results_up %>%
  mutate(
    log2_RelativeUsage = log2(RelativeUsage),
    neg_log10_padj = -log10(p_adj),
    Anticodon = sapply(Codon, get_anticodon),
    Codon_label = paste0(Codon, " (", AminoAcid, "-", Anticodon, ")"),
    Significance = case_when(
      significant & log2_RelativeUsage > 0.3 ~ "Enriched",
      significant & log2_RelativeUsage < -0.3 ~ "Depleted",
      TRUE ~ "Not Significant"
    )
  )

volcano_up_chisq <- ggplot(volcano_data_up_chisq, 
                           aes(x = log2_RelativeUsage, y = neg_log10_padj, color = Significance)) +
  geom_point(size = 3, alpha = 0.7) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
  geom_vline(xintercept = c(-0.3, 0.3), linetype = "dashed", color = "grey50") +
  geom_text_repel(
    data = volcano_data_up_chisq %>% filter(significant),
    aes(label = Codon_label),
    size = 3,
    max.overlaps = 25,
    box.padding = 0.5
  ) +
  scale_color_manual(
    values = c("Enriched" = "#E41A1C", "Depleted" = "#377EB8", "Not Significant" = "grey70")
  ) +
  labs(
    title = "Codon Usage in Upregulated Proteins",
    subtitle = "Group-level Chi-squared test: Pooled proteome comparison",
    x = "Log2(Relative Usage)\nUpregulated proteome / Background proteome",
    y = "-Log10(FDR-adjusted p-value)",
    color = ""
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    plot.subtitle = element_text(hjust = 0.5, size = 11),
    legend.position = "top",
    panel.grid.major = element_line(color = "grey90"),
    panel.grid.minor = element_blank()
  )

ggsave("Volcano_GroupLevel_ChiSq_Upregulated.pdf", volcano_up_chisq, width = 12, height = 10)
ggsave("Volcano_GroupLevel_ChiSq_Upregulated.png", volcano_up_chisq, width = 12, height = 10, dpi = 300)

cat("  ✓ Group-level Chi-squared volcano plot saved (Upregulated)\n")

# Chi-squared test for DOWNREGULATED
if(length(downregulated) > 0) {
  cat("  Performing Chi-squared test for downregulated genes...\n")
  
  chisq_results_down <- data.frame()
  
  for(codon in all_codons) {
    # Get counts for this codon
    down_count <- sum(codon_matrix[downregulated, codon])
    background_count <- sum(codon_matrix[background, codon])
    
    # Get total codons (excluding this codon)
    down_total <- sum(codon_matrix[downregulated, ]) - down_count
    background_total <- sum(codon_matrix[background, ]) - background_count
    
    # Create contingency table
    contingency_table <- matrix(c(down_count, down_total,
                                  background_count, background_total),
                                nrow = 2, byrow = TRUE)
    
    # Perform Chi-squared test
    if(min(contingency_table) >= 5) {
      chisq_test <- chisq.test(contingency_table)
      p_val <- chisq_test$p.value
    } else {
      fisher_test <- fisher.test(contingency_table)
      p_val <- fisher_test$p.value
    }
    
    chisq_results_down <- rbind(chisq_results_down, data.frame(
      Codon = codon,
      AminoAcid = genetic_code[codon],
      Down_count = down_count,
      Background_count = background_count,
      Down_freq = (down_count / sum(codon_matrix[downregulated, ])) * 1000,
      Background_freq = (background_count / sum(codon_matrix[background, ])) * 1000,
      p_value = p_val
    ))
  }
  
  # FDR correction
  chisq_results_down$p_adj <- p.adjust(chisq_results_down$p_value, method = "BH")
  chisq_results_down$significant <- chisq_results_down$p_adj < 0.05
  
  # Calculate relative usage
  chisq_results_down$RelativeUsage <- chisq_results_down$Down_freq / chisq_results_down$Background_freq
  
  # Save results
  write.csv(chisq_results_down, "Statistical_ChiSq_Down_vs_Background.csv", row.names = FALSE)
  
  cat("  ✓ Chi-squared test complete (Downregulated)\n")
  cat("    Significant codons (FDR < 0.05):", sum(chisq_results_down$significant, na.rm = TRUE), "\n")
  
  # Create volcano plot data
  volcano_data_down_chisq <- chisq_results_down %>%
    mutate(
      log2_RelativeUsage = log2(RelativeUsage),
      neg_log10_padj = -log10(p_adj),
      Anticodon = sapply(Codon, get_anticodon),
Codon_label = paste0(Codon, " (", AminoAcid, "-", Anticodon, ")"),
      Significance = case_when(
        significant & log2_RelativeUsage > 0.3 ~ "Enriched",
        significant & log2_RelativeUsage < -0.3 ~ "Depleted",
        TRUE ~ "Not Significant"
      )
    )
  
  volcano_down_chisq <- ggplot(volcano_data_down_chisq, 
                               aes(x = log2_RelativeUsage, y = neg_log10_padj, color = Significance)) +
    geom_point(size = 3, alpha = 0.7) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
    geom_vline(xintercept = c(-0.3, 0.3), linetype = "dashed", color = "grey50") +
    geom_text_repel(
      data = volcano_data_down_chisq %>% filter(significant),
      aes(label = Codon_label),
      size = 3,
      max.overlaps = 25,
      box.padding = 0.5
    ) +
    scale_color_manual(
      values = c("Enriched" = "#E41A1C", "Depleted" = "#377EB8", "Not Significant" = "grey70")
    ) +
    labs(
      title = "Codon Usage in Downregulated Proteins",
      subtitle = "Group-level Chi-squared test: Pooled proteome comparison",
      x = "Log2(Relative Usage)\nDownregulated proteome / Background proteome",
      y = "-Log10(FDR-adjusted p-value)",
      color = ""
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 11),
      legend.position = "top",
      panel.grid.major = element_line(color = "grey90"),
      panel.grid.minor = element_blank()
    )
  
  ggsave("Volcano_GroupLevel_ChiSq_Downregulated.pdf", volcano_down_chisq, width = 12, height = 10)
  ggsave("Volcano_GroupLevel_ChiSq_Downregulated.png", volcano_down_chisq, width = 12, height = 10, dpi = 300)
  
  cat("  ✓ Group-level Chi-squared volcano plot saved (Downregulated)\n")
}

cat("\n")

# ===== SUMMARY STATISTICS FOR BOTH VOLCANO PLOT TYPES =====
cat("========================================\n")
cat("VOLCANO PLOT SUMMARY\n")
cat("========================================\n\n")

cat("===== GENE-LEVEL WILCOXON TEST =====\n")
cat("Tests: Do individual genes show different codon usage distributions?\n\n")

cat("UPREGULATED PROTEINS:\n")
cat("  Total codons:", nrow(volcano_data_up_wilcoxon), "\n")
cat("  Significant (FDR < 0.05):", sum(volcano_data_up_wilcoxon$significant, na.rm = TRUE), "\n")
cat("  Enriched (sig + log2RU > 0.3):", sum(volcano_data_up_wilcoxon$Significance == "Enriched", na.rm = TRUE), "\n")
cat("  Depleted (sig + log2RU < -0.3):", sum(volcano_data_up_wilcoxon$Significance == "Depleted", na.rm = TRUE), "\n\n")

if(length(downregulated) > 0 && exists("volcano_data_down_wilcoxon")) {
  cat("DOWNREGULATED PROTEINS:\n")
  cat("  Total codons:", nrow(volcano_data_down_wilcoxon), "\n")
  cat("  Significant (FDR < 0.05):", sum(volcano_data_down_wilcoxon$significant, na.rm = TRUE), "\n")
  cat("  Enriched (sig + log2RU > 0.3):", sum(volcano_data_down_wilcoxon$Significance == "Enriched", na.rm = TRUE), "\n")
  cat("  Depleted (sig + log2RU < -0.3):", sum(volcano_data_down_wilcoxon$Significance == "Depleted", na.rm = TRUE), "\n\n")
}

cat("TOP ENRICHED CODONS (Upregulated, Wilcoxon):\n")
top_enriched_wilcoxon <- volcano_data_up_wilcoxon %>% 
  filter(Significance == "Enriched") %>%
  arrange(desc(log2_RelativeUsage)) %>%
  select(Codon, AminoAcid, log2_RelativeUsage, p_adj) %>%
  head(5)

if(nrow(top_enriched_wilcoxon) > 0) {
  print(top_enriched_wilcoxon)
} else {
  cat("  (None)\n")
}

cat("\nTOP DEPLETED CODONS (Upregulated, Wilcoxon):\n")
top_depleted_wilcoxon <- volcano_data_up_wilcoxon %>% 
  filter(Significance == "Depleted") %>%
  arrange(log2_RelativeUsage) %>%
  select(Codon, AminoAcid, log2_RelativeUsage, p_adj) %>%
  head(5)

if(nrow(top_depleted_wilcoxon) > 0) {
  print(top_depleted_wilcoxon)
} else {
  cat("  (None)\n")
}

cat("\n===== GROUP-LEVEL CHI-SQUARED TEST =====\n")
cat("Tests: Does the pooled proteome show different codon frequencies?\n\n")

cat("UPREGULATED PROTEINS:\n")
cat("  Total codons:", nrow(volcano_data_up_chisq), "\n")
cat("  Significant (FDR < 0.05):", sum(volcano_data_up_chisq$significant, na.rm = TRUE), "\n")
cat("  Enriched (sig + log2RU > 0.3):", sum(volcano_data_up_chisq$Significance == "Enriched", na.rm = TRUE), "\n")
cat("  Depleted (sig + log2RU < -0.3):", sum(volcano_data_up_chisq$Significance == "Depleted", na.rm = TRUE), "\n\n")

if(length(downregulated) > 0 && exists("volcano_data_down_chisq")) {
  cat("DOWNREGULATED PROTEINS:\n")
  cat("  Total codons:", nrow(volcano_data_down_chisq), "\n")
  cat("  Significant (FDR < 0.05):", sum(volcano_data_down_chisq$significant, na.rm = TRUE), "\n")
  cat("  Enriched (sig + log2RU > 0.3):", sum(volcano_data_down_chisq$Significance == "Enriched", na.rm = TRUE), "\n")
  cat("  Depleted (sig + log2RU < -0.3):", sum(volcano_data_down_chisq$Significance == "Depleted", na.rm = TRUE), "\n\n")
}

cat("TOP ENRICHED CODONS (Upregulated, Chi-squared):\n")
top_enriched_chisq <- volcano_data_up_chisq %>% 
  filter(Significance == "Enriched") %>%
  arrange(desc(log2_RelativeUsage)) %>%
  select(Codon, AminoAcid, log2_RelativeUsage, p_adj) %>%
  head(5)

if(nrow(top_enriched_chisq) > 0) {
  print(top_enriched_chisq)
} else {
  cat("  (None)\n")
}

cat("\nTOP DEPLETED CODONS (Upregulated, Chi-squared):\n")
top_depleted_chisq <- volcano_data_up_chisq %>% 
  filter(Significance == "Depleted") %>%
  arrange(log2_RelativeUsage) %>%
  select(Codon, AminoAcid, log2_RelativeUsage, p_adj) %>%
  head(5)

if(nrow(top_depleted_chisq) > 0) {
  print(top_depleted_chisq)
} else {
  cat("  (None)\n")
}

cat("\n===== COMPARISON BETWEEN METHODS =====\n")

# Find codons significant in both methods
if(sum(volcano_data_up_wilcoxon$significant, na.rm = TRUE) > 0 && 
   sum(volcano_data_up_chisq$significant, na.rm = TRUE) > 0) {
  
  wilcoxon_sig <- volcano_data_up_wilcoxon %>% filter(significant) %>% pull(Codon)
  chisq_sig <- volcano_data_up_chisq %>% filter(significant) %>% pull(Codon)
  
  both_sig <- intersect(wilcoxon_sig, chisq_sig)
  
  cat("Codons significant in BOTH tests (Upregulated):\n")
  if(length(both_sig) > 0) {
    cat("  ", paste(both_sig, collapse = ", "), "\n")
    cat("  Count:", length(both_sig), "/", length(union(wilcoxon_sig, chisq_sig)), "\n")
  } else {
    cat("  (None - no overlap)\n")
  }
  
  cat("\nCodens significant in Wilcoxon ONLY:\n")
  wilcoxon_only <- setdiff(wilcoxon_sig, chisq_sig)
  if(length(wilcoxon_only) > 0) {
    cat("  ", paste(wilcoxon_only, collapse = ", "), "\n")
  } else {
    cat("  (None)\n")
  }
  
  cat("\nCodens significant in Chi-squared ONLY:\n")
  chisq_only <- setdiff(chisq_sig, wilcoxon_sig)
  if(length(chisq_only) > 0) {
    cat("  ", paste(chisq_only, collapse = ", "), "\n")
  } else {
    cat("  (None)\n")
  }
}

cat("\n===== INTERPRETATION GUIDE =====\n\n")

cat("WILCOXON TEST (Gene-level):\n")
cat("  • More conservative (accounts for gene-to-gene variability)\n")
cat("  • Asks: Do individual genes systematically differ?\n")
cat("  • Best for: Identifying robust codon biases present across many genes\n")
cat("  • May miss: Patterns driven by a few highly abundant proteins\n\n")

cat("CHI-SQUARED TEST (Group-level):\n")
cat("  • More sensitive to abundant proteins\n")
cat("  • Asks: Does the pooled proteome show codon bias?\n")
cat("  • Best for: Detecting overall proteome-level shifts\n")
cat("  • May miss: Subtle patterns masked by high-abundance proteins\n\n")

cat("STRONG CANDIDATES:\n")
cat("  • Codons significant in BOTH tests = most reliable hits\n")
cat("  • Wilcoxon-only = consistent but subtle effects\n")
cat("  • Chi-squared-only = driven by abundant proteins\n\n")

cat("\n")

# ===== 13. ORGANIZE OUTPUT FILES =====
cat("Organizing output files...\n")

dir.create("Relative_Codon_Usage_Analysis", showWarnings = FALSE)

output_files <- c(
  "GeneSpecific_RelativeUsage_Upregulated_vs_Genome.csv",
  "GeneSpecific_RelativeUsage_Downregulated_vs_Genome.csv",
  "GeneSpecific_RelativeUsage_Upregulated_vs_Background.csv",  # NEW
  "GeneSpecific_RelativeUsage_Downregulated_vs_Background.csv",  # NEW
  "GroupLevel_RelativeUsage_vs_Genome.csv",
  "GroupLevel_RelativeUsage_vs_Background.csv",
  "Statistical_Comparison_Up_vs_Background.csv",
  "Statistical_Comparison_Down_vs_Background.csv",
  "Statistical_ChiSq_Up_vs_Background.csv",  # NEW
  "Statistical_ChiSq_Down_vs_Background.csv",  # NEW
  "Volcano_GeneLevel_Wilcoxon_Upregulated.pdf",  # RENAMED
  "Volcano_GeneLevel_Wilcoxon_Upregulated.png",  # RENAMED
  "Volcano_GeneLevel_Wilcoxon_Downregulated.pdf",  # RENAMED
  "Volcano_GeneLevel_Wilcoxon_Downregulated.png",  # RENAMED
  "Volcano_GroupLevel_ChiSq_Upregulated.pdf",  # NEW
  "Volcano_GroupLevel_ChiSq_Upregulated.png",  # NEW
  "Volcano_GroupLevel_ChiSq_Downregulated.pdf",  # NEW
  "Volcano_GroupLevel_ChiSq_Downregulated.png",  # NEW
  "Heatmap_RelativeUsage_vs_Genome.pdf",
  "Heatmap_RelativeUsage_vs_Genome.png",
  "Heatmap_RelativeUsage_vs_Background.pdf",
  "Heatmap_RelativeUsage_vs_Background.png",
  "Barplot_RelativeUsage_Upregulated_vs_Genome.pdf",
  "Barplot_RelativeUsage_Upregulated_vs_Genome.png",
  "Barplot_RelativeUsage_Downregulated_vs_Genome.pdf",
  "Barplot_RelativeUsage_Downregulated_vs_Genome.png",
  "Barplot_RelativeUsage_Upregulated_vs_Background.pdf",
  "Barplot_RelativeUsage_Upregulated_vs_Background.png",
  "Barplot_RelativeUsage_Downregulated_vs_Background.pdf",
  "Barplot_RelativeUsage_Downregulated_vs_Background.png",
  "Scatter_RelativeUsage_Up_vs_Down_Genome.pdf",
  "Scatter_RelativeUsage_Up_vs_Down_Genome.png",
  "Scatter_RelativeUsage_Up_vs_Down_Background.pdf",
  "Scatter_RelativeUsage_Up_vs_Down_Background.png",
  "Heatmap_GeneSpecific_Top50_Upregulated.pdf",
  "Heatmap_GeneSpecific_Top50_Upregulated.png",
  "Heatmap_GeneSpecific_Top50_Downregulated.pdf",
  "Heatmap_GeneSpecific_Top50_Downregulated.png"
)


files_moved <- 0
for(file in output_files) {
  if(file.exists(file)) {
    file.copy(file, file.path("Relative_Codon_Usage_Analysis", file), overwrite = TRUE)
    file.remove(file)
    files_moved <- files_moved + 1
  }
}

cat("✓ Files organized:", files_moved, "files moved to Relative_Codon_Usage_Analysis/\n\n")

# ===== 14. FINAL SUMMARY =====
cat("╔════════════════════════════════════════════════════════════╗\n")
cat("║                                                            ║\n")
cat("║    ✓ RELATIVE CODON USAGE ANALYSIS COMPLETE!              ║\n")
cat("║                                                            ║\n")
cat("╚════════════════════════════════════════════════════════════╝\n\n")

cat("════════════════════════════════════════════════════════════\n\n")
