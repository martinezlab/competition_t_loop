#!/usr/bin/env Rscript

# Unified data extraction for all NAR comparisons
# Handles cross-library comparisons by reading both mismatchTables
#
# Comparisons:
#   1. WT vs TRMT2A_KO           (Library 1 only)
#   2. WT vs PUS10_KD            (Lib1 WT vs Lib3 PUS10_KD)
#   3. TRMT2A_KO vs TRMT2A_KO_PUS10_KD  (Lib1 vs Lib3)

setwd("/oak/stanford/groups/nicolemm/nrobalin/1.23.26.MimtRNAHeLaWTvsTRMT2AKO/Nicolas_Robalin/9.2.26.BACSmimseq/NAR_comparisons")

# UPDATED PATHS to use CANONICAL_FIXED tables
lib1_path <- "/oak/stanford/groups/nicolemm/nrobalin/1.23.26.MimtRNAHeLaWTvsTRMT2AKO/Nicolas_Robalin/9.2.26.BACSmimseq/Nicolas_Robalin/BACSmimtRNANARLibrary1/mimseq_results/mods/mismatchTable_CANONICAL_FIXED.csv"
lib3_path <- "/oak/stanford/groups/nicolemm/nrobalin/1.23.26.MimtRNAHeLaWTvsTRMT2AKO/Nicolas_Robalin/9.2.26.BACSmimseq/Nicolas_Robalin/BACSmimtRNANARlibrary3/mimseq_results/mods/mismatchTable_CANONICAL_FIXED.csv"

# Read both tables
cat("Loading Library 1 mismatchTable...\n")
lib1_data <- read.table(lib1_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

cat("Loading Library 3 mismatchTable...\n")
lib3_data <- read.table(lib3_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)

# Function to filter and clean data
clean_data <- function(df) {
  df <- df[!grepl("Mito|mitochondrial|MT-", df$isodecoder, ignore.case = TRUE), ]
  df <- df[!grepl("Escherichia_coli|eColiLys", df$isodecoder), ]
  return(df)
}

lib1_data <- clean_data(lib1_data)
lib3_data <- clean_data(lib3_data)

# Extract anticodon
extract_anticodon <- function(isodecoder_name) {
  parts <- strsplit(isodecoder_name, "-")[[1]]
  if (length(parts) >= 3) {
    return(paste(parts[2], parts[3], sep = "-"))
  } else {
    return(NA)
  }
}

lib1_data$anticodon <- sapply(lib1_data$isodecoder, extract_anticodon)
lib3_data$anticodon <- sapply(lib3_data$isodecoder, extract_anticodon)

lib1_data <- lib1_data[!is.na(lib1_data$anticodon), ]
lib3_data <- lib3_data[!is.na(lib3_data$anticodon), ]

# =============================================================================
# APPLY REFERENCE-U FILTER (only keep canonical U/T positions)
# =============================================================================

cat("Applying reference-U filter...\n")
ref_lookup <- readRDS("reference_base_lookup_NAR.rds")

# Keep only reference-U (T) positions
u_positions <- ref_lookup[ref_lookup$is_U & !is.na(ref_lookup$is_U), 
                          c("isodecoder", "canon_pos", "pos")]
u_positions$canon_pos <- as.character(u_positions$canon_pos)

# Filter both libraries
lib1_data$canon_pos <- as.character(lib1_data$canon_pos)
lib3_data$canon_pos <- as.character(lib3_data$canon_pos)

lib1_data <- merge(lib1_data, u_positions, by = c("isodecoder", "canon_pos", "pos"))
lib3_data <- merge(lib3_data, u_positions, by = c("isodecoder", "canon_pos", "pos"))

cat("  After reference-U filter - Lib1:", nrow(lib1_data), "| Lib3:", nrow(lib3_data), "rows\n\n")

cat("\nLibrary 1 conditions:", paste(unique(lib1_data$condition), collapse=", "), "\n")
cat("Library 3 conditions:", paste(unique(lib3_data$condition), collapse=", "), "\n\n")

# Weighted average function
weighted_avg <- function(proportions, coverages) {
  total_weighted <- sum(proportions * coverages, na.rm = TRUE)
  total_coverage <- sum(coverages, na.rm = TRUE)
  if(total_coverage > 0) return(total_weighted / total_coverage)
  else return(NA)
}

# =============================================================================
# ANTICODON-LEVEL EXTRACTION (weighted)
# =============================================================================

extract_anticodon_condition <- function(data, condition_name, canon_position) {
  utoc_data <- data[data$type == "C" & 
                    data$canon_pos == canon_position & 
                    data$condition == condition_name, ]
  utoc_data <- utoc_data[!is.na(utoc_data$cov), ]
  
  if(nrow(utoc_data) == 0) return(data.frame())
  
  agg <- do.call(rbind, lapply(split(utoc_data, utoc_data$anticodon), function(df) {
    if(nrow(df) == 0) return(NULL)
    data.frame(
      anticodon = df$anticodon[1],
      weighted_proportion = weighted_avg(df$proportion, df$cov),
      total_coverage = sum(df$cov, na.rm = TRUE)
    )
  }))
  
  return(agg)
}

# =============================================================================
# ISODECODER-LEVEL EXTRACTION
# =============================================================================

extract_isodecoder_condition <- function(data, condition_name, canon_position) {
  utoc_data <- data[data$type == "C" & 
                    data$canon_pos == canon_position & 
                    data$condition == condition_name, ]
  
  if(nrow(utoc_data) == 0) return(data.frame())
  
  agg <- aggregate(proportion ~ isodecoder, data = utoc_data, FUN = mean)
  
  # Also get coverage
  cov_agg <- aggregate(cov ~ isodecoder, 
                       data = utoc_data[!is.na(utoc_data$cov), ], 
                       FUN = sum)
  
  merged <- merge(agg, cov_agg, by = "isodecoder", all.x = TRUE)
  colnames(merged) <- c("isodecoder", "proportion", "coverage")
  
  return(merged)
}

# =============================================================================
# BUILD COMPARISON DATASETS
# =============================================================================

build_comparison <- function(control_data, control_cond, 
                              treatment_data, treatment_cond,
                              level = "anticodon") {
  
  result_list <- list()
  
  for(pos in c(54, 55)) {
    if(level == "anticodon") {
      ctrl <- extract_anticodon_condition(control_data, control_cond, pos)
      treat <- extract_anticodon_condition(treatment_data, treatment_cond, pos)
      
      if(nrow(ctrl) == 0 || nrow(treat) == 0) next
      
      merged <- merge(ctrl, treat, by = "anticodon", suffixes = c("_ctrl", "_treat"))
      colnames(merged) <- c("anticodon", "WT_percent", "WT_coverage", 
                            "KO_percent", "KO_coverage")
      merged$feature <- merged$anticodon
      
    } else {  # isodecoder
      ctrl <- extract_isodecoder_condition(control_data, control_cond, pos)
      treat <- extract_isodecoder_condition(treatment_data, treatment_cond, pos)
      
      if(nrow(ctrl) == 0 || nrow(treat) == 0) next
      
      merged <- merge(ctrl, treat, by = "isodecoder", suffixes = c("_ctrl", "_treat"))
      colnames(merged) <- c("isodecoder", "WT_percent", "WT_coverage",
                           "KO_percent", "KO_coverage")
      merged$feature <- merged$isodecoder
    }
    
    merged$WT_percent <- merged$WT_percent * 100
    merged$KO_percent <- merged$KO_percent * 100
    merged$position <- pos
    
    result_list[[as.character(pos)]] <- merged
  }
  
  if(length(result_list) == 0) return(data.frame())
  return(do.call(rbind, result_list))
}

# =============================================================================
# COMPARISON 1: WT vs TRMT2A_KO (Library 1)
# =============================================================================

cat("Building Comparison 1: WT vs TRMT2A_KO...\n")

comp1_anti <- build_comparison(lib1_data, "WT", lib1_data, "TRMT2A_KO", "anticodon")
comp1_iso <- build_comparison(lib1_data, "WT", lib1_data, "TRMT2A_KO", "isodecoder")

write.csv(comp1_anti, "comp1_WT_vs_TRMT2AKO_anticodon.csv", row.names = FALSE)
write.csv(comp1_iso, "comp1_WT_vs_TRMT2AKO_isodecoder.csv", row.names = FALSE)
cat("  Anticodon rows:", nrow(comp1_anti), "| Isodecoder rows:", nrow(comp1_iso), "\n\n")

# =============================================================================
# COMPARISON 2: WT vs PUS10_KD (Lib1 vs Lib3)
# =============================================================================

cat("Building Comparison 2: WT vs PUS10_KD (cross-library)...\n")

comp2_anti <- build_comparison(lib1_data, "WT", lib3_data, "PUS10_KD", "anticodon")
comp2_iso <- build_comparison(lib1_data, "WT", lib3_data, "PUS10_KD", "isodecoder")

write.csv(comp2_anti, "comp2_WT_vs_PUS10KD_anticodon.csv", row.names = FALSE)
write.csv(comp2_iso, "comp2_WT_vs_PUS10KD_isodecoder.csv", row.names = FALSE)
cat("  Anticodon rows:", nrow(comp2_anti), "| Isodecoder rows:", nrow(comp2_iso), "\n\n")

# =============================================================================
# COMPARISON 3: TRMT2A_KO vs TRMT2A_KO_PUS10_KD (Lib1 vs Lib3)
# =============================================================================

cat("Building Comparison 3: TRMT2A_KO vs TRMT2A_KO_PUS10_KD (cross-library)...\n")

comp3_anti <- build_comparison(lib1_data, "TRMT2A_KO", lib3_data, "TRMT2A_KO_PUS10_KD", "anticodon")
comp3_iso <- build_comparison(lib1_data, "TRMT2A_KO", lib3_data, "TRMT2A_KO_PUS10_KD", "isodecoder")

write.csv(comp3_anti, "comp3_TRMT2AKO_vs_TRMT2AKO_PUS10KD_anticodon.csv", row.names = FALSE)
write.csv(comp3_iso, "comp3_TRMT2AKO_vs_TRMT2AKO_PUS10KD_isodecoder.csv", row.names = FALSE)
cat("  Anticodon rows:", nrow(comp3_anti), "| Isodecoder rows:", nrow(comp3_iso), "\n\n")

cat("===========================================\n")
cat("All comparison data extracted!\n")
cat("===========================================\n")
