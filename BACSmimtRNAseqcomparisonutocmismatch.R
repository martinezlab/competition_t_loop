#!/usr/bin/env Rscript

# Build corrected comparison datasets (isodecoder + anticodon level)
# From input_corrected_isodecoder_all.csv
# Includes >50 coverage filter

suppressPackageStartupMessages({
  library(dplyr)
})

setwd("/path/to/files")

MIN_COV <- 50

cat("Loading corrected isodecoder data...\n")
corrected <- read.csv("input_corrected_isodecoder_all.csv", stringsAsFactors = FALSE)
corrected$canon_pos <- as.character(corrected$canon_pos)

# Apply coverage filter on BOTH BACS and input coverage.
# Input coverage < MIN_COV (or NA) means the background correction is unreliable
# (e.g. clustered/mislabeled isodecoders with different ref base at pos 54/55).
n_before <- nrow(corrected)
corrected <- corrected[corrected$bacs_total_cov >= MIN_COV &
                       !is.na(corrected$input_total_cov) &
                       corrected$input_total_cov >= MIN_COV, ]
cat("After coverage filter (BACS >=", MIN_COV, "AND input >=", MIN_COV, "):",
    nrow(corrected), "rows (removed", n_before - nrow(corrected), ")\n\n")

# =============================================================================
# BUILD ANTICODON-LEVEL CORRECTED DATA (coverage-weighted)
# =============================================================================

cat("Building anticodon-level corrected data...\n")

# Re-aggregate at anticodon level using coverage weighting
anticodon_corrected <- corrected %>%
  group_by(anticodon, canon_pos, condition) %>%
  summarize(
    corrected_pct = sum(corrected_pct * bacs_total_cov) / sum(bacs_total_cov),
    bacs_pct = sum(bacs_pct * bacs_total_cov) / sum(bacs_total_cov),
    input_pct = sum(input_pct * bacs_total_cov) / sum(bacs_total_cov),
    total_cov = sum(bacs_total_cov),
    n_isodecoders = n(),
    .groups = "drop"
  )

write.csv(anticodon_corrected, "input_corrected_anticodon_all.csv", row.names = FALSE)
cat("  Anticodon corrected saved:", nrow(anticodon_corrected), "rows\n\n")

# =============================================================================
# RESHAPE INTO COMPARISON FORMAT
# =============================================================================

# Comparisons:
#   1. WT vs TRMT2A_KO
#   2. WT vs PUS10_KD
#   3. TRMT2A_KO vs TRMT2A_KO_PUS10_KD

build_comparison <- function(data, ctrl_cond, treat_cond, level = "isodecoder") {
  # Determine the coverage column name based on level
  cov_col <- if(level == "isodecoder") "bacs_total_cov" else "total_cov"
  feature_col <- if(level == "isodecoder") "isodecoder" else "anticodon"
  
  results <- list()
  for(pos in c("54", "55")) {
    pos_data <- data[data$canon_pos == pos, ]
    
    ctrl <- pos_data[pos_data$condition == ctrl_cond, ]
    treat <- pos_data[pos_data$condition == treat_cond, ]
    
    if(nrow(ctrl) == 0 || nrow(treat) == 0) next
    
    # Select feature, corrected_pct, and the appropriate coverage column
    ctrl_sub <- ctrl[, c(feature_col, "corrected_pct", cov_col)]
    treat_sub <- treat[, c(feature_col, "corrected_pct", cov_col)]
    colnames(ctrl_sub) <- c("feature", "WT_percent", "WT_coverage")
    colnames(treat_sub) <- c("feature", "KO_percent", "KO_coverage")
    
    merged <- merge(ctrl_sub, treat_sub, by = "feature")
    merged$position <- pos
    if(level == "isodecoder") merged$isodecoder <- merged$feature
    else merged$anticodon <- merged$feature
    
    results[[pos]] <- merged
  }
  
  if(length(results) == 0) return(data.frame())
  return(do.call(rbind, results))
}

# Build all comparisons at both levels
comparisons <- list(
  list(prefix = "comp1_WT_vs_TRMT2AKO", ctrl = "WT", treat = "TRMT2A_KO"),
  list(prefix = "comp2_WT_vs_PUS10KD", ctrl = "WT", treat = "PUS10_KD"),
  list(prefix = "comp3_TRMT2AKO_vs_TRMT2AKO_PUS10KD", ctrl = "TRMT2A_KO", treat = "TRMT2A_KO_PUS10_KD")
)

cat("Building corrected comparison files...\n")
for(comp in comparisons) {
  # Isodecoder
  iso <- build_comparison(corrected, comp$ctrl, comp$treat, "isodecoder")
  write.csv(iso, paste0(comp$prefix, "_isodecoder_CORRECTED.csv"), row.names = FALSE)
  
  # Anticodon
  anti <- build_comparison(anticodon_corrected, comp$ctrl, comp$treat, "anticodon")
  write.csv(anti, paste0(comp$prefix, "_anticodon_CORRECTED.csv"), row.names = FALSE)
  
  cat("  ", comp$prefix, "- iso:", nrow(iso), "| anti:", nrow(anti), "\n")
}

cat("\nDone! Corrected comparison files created.\n")
