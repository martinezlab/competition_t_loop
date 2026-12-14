#!/usr/bin/env Rscript
# Build comparison files with BOTH corrected U-to-C AND estimated Psi content

suppressPackageStartupMessages({ library(dplyr) })
setwd("/path/to/files/NAR_comparisons")

MIN_COV <- 50

iso <- read.csv("psi_content_isodecoder.csv", stringsAsFactors = FALSE)
anti <- read.csv("psi_content_anticodon.csv", stringsAsFactors = FALSE)
iso$canon_pos <- as.character(iso$canon_pos)
anti$canon_pos <- as.character(anti$canon_pos)

# Coverage filter
iso <- iso[iso$bacs_total_cov >= MIN_COV &
           !is.na(iso$input_total_cov) &
           iso$input_total_cov >= MIN_COV, ]
anti <- anti[anti$total_cov >= MIN_COV, ]

build_comparison <- function(data, ctrl_cond, treat_cond, level, value_col) {
  cov_col <- if(level == "isodecoder") "bacs_total_cov" else "total_cov"
  feature_col <- if(level == "isodecoder") "isodecoder" else "anticodon"
  
  results <- list()
  for(pos in c("54", "55")) {
    pos_data <- data[data$canon_pos == pos, ]
    ctrl <- pos_data[pos_data$condition == ctrl_cond, ]
    treat <- pos_data[pos_data$condition == treat_cond, ]
    if(nrow(ctrl) == 0 || nrow(treat) == 0) next
    
    ctrl_sub <- ctrl[, c(feature_col, value_col, cov_col)]
    treat_sub <- treat[, c(feature_col, value_col, cov_col)]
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

comparisons <- list(
  list(prefix = "comp1_WT_vs_TRMT2AKO", ctrl = "WT", treat = "TRMT2A_KO"),
  list(prefix = "comp2_WT_vs_PUS10KD", ctrl = "WT", treat = "PUS10_KD"),
  list(prefix = "comp3_TRMT2AKO_vs_TRMT2AKO_PUS10KD", ctrl = "TRMT2A_KO", treat = "TRMT2A_KO_PUS10_KD")
)

cat("Building comparison files (U-to-C corrected + Psi content)...\n")
for(comp in comparisons) {
  for(level in c("isodecoder", "anticodon")) {
    data <- if(level == "isodecoder") iso else anti
    
    # U-to-C corrected values
    utoc <- build_comparison(data, comp$ctrl, comp$treat, level, "corrected_pct")
    write.csv(utoc, paste0(comp$prefix, "_", level, "_UtoC.csv"), row.names = FALSE)
    
    # Psi content values
    psi <- build_comparison(data, comp$ctrl, comp$treat, level, "psi_content")
    write.csv(psi, paste0(comp$prefix, "_", level, "_PSI.csv"), row.names = FALSE)
    
    cat("  ", comp$prefix, level, "- UtoC:", nrow(utoc), "| PSI:", nrow(psi), "\n")
  }
}

cat("\nDone!\n")
