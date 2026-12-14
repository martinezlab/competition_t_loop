################################################################################
# T-loop Differential Logo Analysis - STATISTICS-BASED (replicate t-tests)
# BACS data: WT, TRMT2A KO, PUS10 KD, TRMT2A KO + PUS10 KD
# PUS10-dependence defined by replicate t-test (mirrors bar-graph stats)
# RNA (U); U of NGUUC motif (canonical Psi54) at position 0
# Differential logos built with ggseqlogo (JS divergence)
#
# + TRMT2A-ONLY SITES: no Psi (0%) in WT AND TRMT2A KO, AND nanopore mismatch
#   decrease (WT - KO) >= threshold.
#
# Save in: /Users/NicoRobalin/Documents/MartinezLab/
# Run: Rscript tloop_diff_logo_stats.R
################################################################################

if (!require("ggseqlogo", quietly = TRUE)) {
  install.packages("ggseqlogo", repos = "https://cloud.r-project.org")
}
suppressPackageStartupMessages({
  library(Biostrings)
  library(ggseqlogo)
  library(ggplot2)
  library(dplyr)
})

################################################################################
# PATHS & OUTPUT DIRECTORY
################################################################################
fasta_path <- "/path/to/tRNAisoacceptors.fasta"

data_dir <- "/path/to/NAR_comparisons"
combined_rds   <- file.path(data_dir, "combined_mismatch_data.rds")
motif_rds      <- file.path(data_dir, "motif_assignments.rds")
input_bg_csv   <- file.path(data_dir, "input_background_pos54.csv")

# Nanopore mismatch files (for TRMT2A-only classification)
nano_dir       <- "/path/to/Nanopore"
nano_rep1_file <- file.path(nano_dir, "2.14.25.HeLaTRMT2AKOm5Ulocations.csv")
nano_rep2_file <- file.path(nano_dir, "7.15.25.HeLaTRMT2AKOm5Ulocations.csv")

output_dir <- "/path/to/tloop_diff_logo_results"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
setwd(output_dir)

stopifnot(file.exists(fasta_path),
          file.exists(combined_rds),
          file.exists(motif_rds),
          file.exists(input_bg_csv),
          file.exists(nano_rep1_file),
          file.exists(nano_rep2_file))
cat("Output directory:", output_dir, "\n\n")

################################################################################
# ADJUSTABLE PARAMETERS
################################################################################
POSITION       <- "54"    # canonical position analyzed
MIN_COV        <- 50      # per-replicate coverage floor (matches bar graphs)
PVAL_CUTOFF    <- 0.05    # significance cutoff
MIN_DECREASE   <- 5       # min % mean decrease (effect-size floor, matches min_diff)
MIN_INCREASE   <- 5       # min % mean increase (effect-size floor for increase tests)
FULL_THRESHOLD <- 100     # WT replicate-mean %Psi for "fully pseudouridylated"

# ---- TRMT2A-only parameters ----
MISMATCH_DECREASE <- 5    # % nanopore mismatch drop (WT - KO) required
# Treatment of anticodons with NO Psi data in WT/KO:
#   TRUE  = require measured 0% in BOTH (exclude if no data)   [option a]
#   FALSE = treat missing Psi data as 0% (absence = no Psi)    [option b]
REQUIRE_PSI_DATA  <- TRUE
# Restrict nanopore mismatch to a single position?  Set to a numeric pos (e.g. 54)
# to use only that row; NA = average across all matched positions per anticodon.
POS54_ONLY        <- NA

# Position labels: U of NGUUC motif (canonical Psi54) at 0
POSITION_LABELS <- -7:7

# PSI calibration coefficients (from bar-graph script)
calib <- list(
  "GGTTC" = list(slope = 0.250478568974631, intercept = 5.23335852025074),
  "AGTTC" = list(slope = 0.245046781724561, intercept = 5.52102544398267),
  "TGTTC" = list(slope = 0.282595954173703, intercept = 7.02661745084511)
)
################################################################################

################################################################################
# LOAD REPLICATE DATA
################################################################################
combined_data <- readRDS(combined_rds)
motifs        <- readRDS(motif_rds)

# Local input background (isodecoder-level, pos 54, already a percent)
input_bg_raw <- read.csv(input_bg_csv, stringsAsFactors = FALSE)
input_bg <- data.frame(
  isodecoder = input_bg_raw$isodecoder,
  input_pct  = as.numeric(input_bg_raw$mean_input_pct),
  stringsAsFactors = FALSE
)

################################################################################
# PER-REPLICATE CALIBRATED PSI  (adapted from bar-graph get_replicates_corrected)
################################################################################
get_replicates_psi <- function(anticodon, condition_name,
                               position = POSITION, min_cov = MIN_COV) {

  ds <- combined_data[combined_data$anticodon == anticodon &
                      combined_data$canon_pos == position &
                      combined_data$type == "C" &
                      combined_data$condition == condition_name &
                      !is.na(combined_data$cov), ]
  if (nrow(ds) == 0) return(numeric(0))

  ds$cov        <- as.numeric(as.character(ds$cov))
  ds$proportion <- as.numeric(as.character(ds$proportion))
  ds <- ds[!is.na(ds$cov) & !is.na(ds$proportion), ]
  if (nrow(ds) == 0) return(numeric(0))

  rep_vals <- ds %>%
    group_by(bam, isodecoder) %>%
    summarize(bacs_pct = sum(proportion * cov) / sum(cov) * 100,
              rep_cov  = sum(cov), .groups = "drop")

  rep_vals <- merge(rep_vals, input_bg, by = "isodecoder", all.x = TRUE)
  rep_vals$input_pct[is.na(rep_vals$input_pct)] <- 0
  rep_vals$corrected <- rep_vals$bacs_pct - rep_vals$input_pct
  rep_vals$corrected[rep_vals$corrected < 0] <- 0

  rep_vals <- rep_vals %>%
    group_by(bam) %>%
    summarize(corrected = sum(corrected * rep_cov) / sum(rep_cov),
              rep_cov   = sum(rep_cov), .groups = "drop")

  rep_vals <- rep_vals[rep_vals$rep_cov > min_cov, ]
  if (nrow(rep_vals) == 0) return(numeric(0))

  vals <- rep_vals$corrected

  parts <- strsplit(anticodon, "-")[[1]]
  iso_motifs <- motifs$assigned_motif[grepl(paste0("-", parts[1], "-", parts[2]),
                                            motifs$isodecoder)]
  mtf <- if (length(iso_motifs) > 0) names(which.max(table(iso_motifs))) else NA

  if (!is.na(mtf) && mtf %in% names(calib)) {
    s <- calib[[mtf]]$slope
    b <- calib[[mtf]]$intercept
    vals <- (vals - b) / s
    vals[vals < 0]   <- 0
    vals[vals > 100] <- 100
  } else {
    return(numeric(0))
  }

  vals[is.finite(vals)]
}

mean_psi_in_cond <- function(ac, cond) {
  v <- get_replicates_psi(ac, cond)
  if (length(v) >= 1) mean(v) else NA_real_
}

################################################################################
# P-VALUE with zero-variance handling  (verbatim from bar-graph script)
################################################################################
calc_pvalue <- function(ctrl_vals, treat_vals) {
  if (length(ctrl_vals) > 1 && length(treat_vals) > 1) {
    var_ctrl  <- var(ctrl_vals)
    var_treat <- var(treat_vals)

    if (var_ctrl == 0 && var_treat == 0) {
      if (mean(ctrl_vals) != mean(treat_vals)) return(0.0001)
      else return(1.0)
    }
    if (var_ctrl == 0 || var_treat == 0) {
      set.seed(42)
      if (var_ctrl == 0)  ctrl_vals  <- ctrl_vals  + rnorm(length(ctrl_vals),  0, 0.001)
      if (var_treat == 0) treat_vals <- treat_vals + rnorm(length(treat_vals), 0, 0.001)
    }
    return(tryCatch(t.test(ctrl_vals, treat_vals)$p.value, error = function(e) NA))
  }
  return(NA)
}

################################################################################
# STATISTICAL CLASSIFICATION
################################################################################
all_anticodons <- sort(unique(combined_data$anticodon))

test_dependence <- function(anticodon, ctrl_cond, treat_cond) {
  ctrl  <- get_replicates_psi(anticodon, ctrl_cond)
  treat <- get_replicates_psi(anticodon, treat_cond)
  if (length(ctrl) < 2 || length(treat) < 2) {
    return(list(dependent = FALSE, p = NA_real_,
                mean_ctrl = NA_real_, mean_treat = NA_real_, decrease = NA_real_))
  }
  p        <- calc_pvalue(ctrl, treat)
  mc       <- mean(ctrl); mt <- mean(treat)
  decrease <- mc - mt
  dep <- (!is.na(p) && p < PVAL_CUTOFF && decrease >= MIN_DECREASE)
  list(dependent = dep, p = p, mean_ctrl = mc, mean_treat = mt, decrease = decrease)
}

test_increase <- function(anticodon, ctrl_cond, treat_cond) {
  ctrl  <- get_replicates_psi(anticodon, ctrl_cond)
  treat <- get_replicates_psi(anticodon, treat_cond)
  if (length(ctrl) < 2 || length(treat) < 2) {
    return(list(increased = FALSE, p = NA_real_,
                mean_ctrl = NA_real_, mean_treat = NA_real_, increase = NA_real_))
  }
  p        <- calc_pvalue(ctrl, treat)
  mc       <- mean(ctrl); mt <- mean(treat)
  increase <- mt - mc
  inc <- (!is.na(p) && p < PVAL_CUTOFF && increase >= MIN_INCREASE)
  list(increased = inc, p = p, mean_ctrl = mc, mean_treat = mt, increase = increase)
}

cat("Running statistical classification across", length(all_anticodons), "anticodons...\n\n")

class_pus10            <- list()
class_pus10_trmt       <- list()
class_fully            <- list()
class_increase_wt_trmt <- list()

stats_log <- data.frame()

for (ac in all_anticodons) {
  r1 <- test_dependence(ac, "WT", "PUS10_KD")
  r2 <- test_dependence(ac, "TRMT2A_KO", "TRMT2A_KO_PUS10_KD")
  r3 <- test_increase(ac, "WT", "TRMT2A_KO")

  wt_vals   <- get_replicates_psi(ac, "WT")
  wt_mean   <- if (length(wt_vals) >= 1) mean(wt_vals) else NA_real_
  fully_dep <- (!is.na(wt_mean) && wt_mean >= FULL_THRESHOLD)

  class_pus10[[ac]]            <- r1$dependent
  class_pus10_trmt[[ac]]       <- r2$dependent
  class_fully[[ac]]            <- fully_dep
  class_increase_wt_trmt[[ac]] <- r3$increased

  stats_log <- rbind(stats_log, data.frame(
    anticodon = ac,
    WT_mean_psi = round(ifelse(is.na(wt_mean), NA, wt_mean), 2),
    PUS10_p = signif(r1$p, 3), PUS10_decrease = round(r1$decrease, 2),
    PUS10_dependent = r1$dependent,
    TRMTbg_p = signif(r2$p, 3), TRMTbg_decrease = round(r2$decrease, 2),
    TRMTbg_dependent = r2$dependent,
    TRMTup_p = signif(r3$p, 3), TRMTup_increase = round(r3$increase, 2),
    TRMTup_significant = r3$increased,
    Fully_Psi_WT = fully_dep,
    stringsAsFactors = FALSE
  ))
}

write.csv(stats_log, "tloop_statistical_classification.csv", row.names = FALSE)
cat("Classification table saved: tloop_statistical_classification.csv\n")
cat("  PUS10-dependent (WT->PUS10KD):        ",
    sum(unlist(class_pus10)), "anticodons\n")
cat("  PUS10-dependent (TRMT2AKO bg):        ",
    sum(unlist(class_pus10_trmt)), "anticodons\n")
cat("  Psi increased (WT->TRMT2AKO):         ",
    sum(unlist(class_increase_wt_trmt)), "anticodons\n")
cat("  Fully-Psi in WT (>=", FULL_THRESHOLD, "%):          ",
    sum(unlist(class_fully)), "anticodons\n\n")

################################################################################
# TRMT2A-ONLY SITES
#   (1) NO Psi (0%) in BOTH WT and TRMT2A KO (exclude if >0% in either)
#   (2) Nanopore mismatch DECREASE (WT - KO) >= MISMATCH_DECREASE
################################################################################
cat(rep("#", 80), "\n", sep = ""); cat("CLASSIFYING TRMT2A-ONLY SITES\n")
cat(rep("#", 80), "\n\n", sep = "")

## ---- Nanopore mismatch delta (TRMT2A KO vs WT) ----
nano_rep1 <- read.csv(nano_rep1_file)
nano_rep2 <- read.csv(nano_rep2_file)

# anticodon-format name: AA-ANTICODON (matches logo 'anticodon' field)
simplify_tRNA_name <- function(full_name) {
  parts <- strsplit(full_name, "-")[[1]]
  if (length(parts) >= 3) paste0(parts[2], "-", parts[3]) else full_name
}
nano_rep1$anticodon <- sapply(nano_rep1$chr, simplify_tRNA_name)
nano_rep2$anticodon <- sapply(nano_rep2$chr, simplify_tRNA_name)

# Optional: restrict to a single position (e.g., 54)
if (!is.na(POS54_ONLY)) {
  nano_rep1 <- nano_rep1[nano_rep1$pos == POS54_ONLY, ]
  nano_rep2 <- nano_rep2[nano_rep2$pos == POS54_ONLY, ]
  cat("Nanopore restricted to pos ==", POS54_ONLY, "\n")
}

# Mismatch % = (A + C + G) / (A + C + G + T) * 100
nano_mismatch <- function(df, cond = "test") {
  if (cond == "test") {
    A <- df$A.count; C <- df$C.count; G <- df$G.count; T <- df$T.count
  } else {
    A <- df$A.count.ctrl; C <- df$C.count.ctrl; G <- df$G.count.ctrl; T <- df$T.count.ctrl
  }
  (A + C + G) / (A + C + G + T) * 100
}

nano_r1 <- data.frame(
  anticodon = nano_rep1$anticodon,
  KO_r1 = nano_mismatch(nano_rep1, "test"),
  WT_r1 = nano_mismatch(nano_rep1, "ctrl"),
  stringsAsFactors = FALSE
)
nano_r2 <- data.frame(
  anticodon = nano_rep2$anticodon,
  KO_r2 = nano_mismatch(nano_rep2, "test"),
  WT_r2 = nano_mismatch(nano_rep2, "ctrl"),
  stringsAsFactors = FALSE
)

# Average reps per anticodon; compute decrease (WT - KO)
nano_delta <- merge(nano_r1, nano_r2, by = "anticodon", all = TRUE) %>%
  group_by(anticodon) %>%
  summarize(
    KO_mean = mean(c(KO_r1, KO_r2), na.rm = TRUE),
    WT_mean = mean(c(WT_r1, WT_r2), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(mismatch_decrease = WT_mean - KO_mean)   # positive = mismatch dropped in KO

# Diagnostic: confirm anticodon formats match between logo & nanopore
cat("Logo anticodon examples:  ", paste(head(all_anticodons, 3), collapse = ", "), "\n")
cat("Nano anticodon examples:  ", paste(head(nano_delta$anticodon, 3), collapse = ", "), "\n")
cat("Overlap (logo & nano):    ",
    length(intersect(all_anticodons, nano_delta$anticodon)), "anticodons\n\n")

## ---- Classify ----
class_trmt2a_only <- list()
trmt2a_only_log   <- data.frame()

for (ac in all_anticodons) {
  # criterion 1: 0% Psi in BOTH WT and TRMT2A KO
  psi_wt  <- mean_psi_in_cond(ac, "WT")
  psi_koT <- mean_psi_in_cond(ac, "TRMT2A_KO")

  if (REQUIRE_PSI_DATA) {
    has_both_data <- !is.na(psi_wt) && !is.na(psi_koT)
    no_psi <- has_both_data && (psi_wt <= 0) && (psi_koT <= 0)
  } else {
    psi_wt_eff  <- ifelse(is.na(psi_wt),  0, psi_wt)
    psi_koT_eff <- ifelse(is.na(psi_koT), 0, psi_koT)
    no_psi <- (psi_wt_eff <= 0) && (psi_koT_eff <= 0)
  }

  # criterion 2: nanopore mismatch decrease (WT - KO) >= threshold
  nd <- nano_delta$mismatch_decrease[nano_delta$anticodon == ac]
  nd <- if (length(nd) == 1) nd else NA_real_
  mismatch_drop <- (!is.na(nd) && nd >= MISMATCH_DECREASE)

  is_trmt2a_only <- (no_psi && mismatch_drop)
  class_trmt2a_only[[ac]] <- is_trmt2a_only

  trmt2a_only_log <- rbind(trmt2a_only_log, data.frame(
    anticodon = ac,
    psi_WT        = round(psi_wt,  2),
    psi_TRMT2A_KO = round(psi_koT, 2),
    no_psi_WT_and_KO = no_psi,
    nano_WT_mismatch = round(nano_delta$WT_mean[nano_delta$anticodon == ac][1], 2),
    nano_KO_mismatch = round(nano_delta$KO_mean[nano_delta$anticodon == ac][1], 2),
    nano_mismatch_decrease = round(nd, 2),
    mismatch_drop_ge_thresh = mismatch_drop,
    TRMT2A_only = is_trmt2a_only,
    stringsAsFactors = FALSE
  ))
}

n_trmt2a_only <- sum(unlist(class_trmt2a_only))
cat("TRMT2A-only sites (no Psi in WT & KO + nanopore mismatch decrease >=",
    MISMATCH_DECREASE, "%):", n_trmt2a_only, "anticodons\n")

trmt2a_only_acs <- all_anticodons[unlist(class_trmt2a_only)[all_anticodons] %in% TRUE]
cat("  ", paste(trmt2a_only_acs, collapse = ", "), "\n\n")

write.csv(trmt2a_only_log, "tloop_TRMT2A_only_classification.csv", row.names = FALSE)
cat("TRMT2A-only classification table saved: tloop_TRMT2A_only_classification.csv\n\n")

################################################################################
# EXTRACT MOTIF SEQUENCES FROM FASTA
################################################################################
fasta_sequences <- readDNAStringSet(fasta_path)
pattern <- "([AGT])GTTC"  # DNA space: D G T T C

motifs_seqs <- list()
match_count <- 0
for (i in seq_along(fasta_sequences)) {
  seq <- fasta_sequences[[i]]
  gene_name <- names(fasta_sequences)[i]

  if (grepl("tRNA-", gene_name)) {
    parts <- strsplit(gene_name, "tRNA-")[[1]][2]
    subparts <- strsplit(parts, "-")[[1]]
    anticodon <- paste(subparts[1], subparts[2], sep = "-")
  } else next

  if (!(anticodon %in% all_anticodons)) next
  match_count <- match_count + 1

  match_positions <- gregexpr(pattern, as.character(seq), perl = TRUE)[[1]]
  for (pos in match_positions) {
    if (pos > 0) {
      psi_pos <- pos + 2
      start_pos <- max(1, psi_pos - 7)
      end_pos   <- min(psi_pos + 7, length(seq))
      extracted_seq <- as.character(subseq(seq, start = start_pos, end = end_pos))
      extracted_seq <- gsub("T", "U", extracted_seq)
      if (nchar(extracted_seq) == length(POSITION_LABELS)) {
        motifs_seqs[[length(motifs_seqs) + 1]] <-
          list(anticodon = anticodon, seq = extracted_seq)
      }
    }
  }
}
cat("Anticodons matched to FASTA:", match_count, "\n")
cat("Total aligned motifs extracted:", length(motifs_seqs), "\n\n")

################################################################################
# DEDUPE: one motif per anticodon
################################################################################
dedupe_motifs_by_anticodon <- function(motif_list) {
  by_ac <- split(motif_list, vapply(motif_list, function(m) m$anticodon, character(1)))
  deduped <- lapply(names(by_ac), function(ac) {
    seqs <- vapply(by_ac[[ac]], function(m) m$seq, character(1))
    consensus_seq <- names(which.max(table(seqs)))
    list(anticodon = ac, seq = consensus_seq)
  })
  deduped
}

motifs_seqs <- dedupe_motifs_by_anticodon(motifs_seqs)
cat("After dedupe (one per anticodon):", length(motifs_seqs), "motifs\n")

if (length(motifs_seqs) > 0) {
  cat("POSITION_LABELS length:", length(POSITION_LABELS), "\n")
  cat("Example motif length:  ", nchar(motifs_seqs[[1]]$seq), "\n\n")
}

build_group_vectors <- function(class_list) {
  in_seqs <- character(0); out_seqs <- character(0)
  for (m in motifs_seqs) {
    if (isTRUE(class_list[[m$anticodon]])) in_seqs  <- c(in_seqs,  m$seq)
    else                                   out_seqs <- c(out_seqs, m$seq)
  }
  list(inside = in_seqs, outside = out_seqs)
}

################################################################################
# LOGO / FREQUENCY HELPERS  (RNA: A C G U)
################################################################################
cs_rna <- make_col_scheme(chars = c('A', 'C', 'G', 'U'),
                          cols  = c('#00CC00', '#0000CC', '#FFB300', '#CC0000'))

write_fasta <- function(seq_vector, file_label) {
  if (length(seq_vector) == 0) return(invisible(NULL))
  headers <- paste0(">seq", seq_along(seq_vector))
  writeLines(paste(headers, seq_vector, sep = "\n"),
             paste0("tloop_", file_label, ".fasta"))
}

make_bit_logo <- function(seq_vector, title_label) {
  if (length(seq_vector) == 0) return(NULL)
  n_pos <- nchar(seq_vector[1])
  ggseqlogo(seq_vector, method = "bits", col_scheme = cs_rna) +
    ggtitle(paste0(title_label, " (n=", length(seq_vector), ")")) +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, size = 13, face = "bold")) +
    scale_x_continuous(breaks = 1:n_pos, labels = POSITION_LABELS)
}

sequences_to_pwm <- function(sequences) {
  if (is.null(sequences) || length(sequences) == 0) return(NULL)
  seq_length <- nchar(sequences[1])
  seq_matrix <- do.call(rbind, strsplit(sequences, ""))
  pwm <- matrix(0, nrow = 4, ncol = seq_length)
  rownames(pwm) <- c("A", "C", "G", "U")
  for (pos in 1:seq_length) {
    bases <- seq_matrix[, pos]
    pwm["A", pos] <- sum(bases == "A") / length(bases)
    pwm["C", pos] <- sum(bases == "C") / length(bases)
    pwm["G", pos] <- sum(bases == "G") / length(bases)
    pwm["U", pos] <- sum(bases == "U") / length(bases)
  }
  as.matrix(pwm)
}

build_diff_height_matrix <- function(pwm1, pwm2) {
  n_pos <- ncol(pwm1)
  js <- numeric(n_pos)
  for (pos in 1:n_pos) {
    p <- pwm1[, pos]; q <- pwm2[, pos]; m <- (p + q) / 2
    kl <- function(a, b) sum(a[a > 0] * log2(a[a > 0] / b[a > 0]))
    js[pos] <- 0.5 * kl(p, m) + 0.5 * kl(q, m)
  }
  diff_mat <- pwm1 - pwm2
  for (pos in 1:n_pos) diff_mat[, pos] <- diff_mat[, pos] * js[pos]
  list(height = diff_mat, js = js)
}

make_diff_logo <- function(inside_seqs, outside_seqs,
                           group_label, background_label,
                           file_label, plot_title,
                           ylim_val = 0.25,
                           n_dataset = NULL) {
  if (length(inside_seqs) == 0 || length(outside_seqs) == 0) {
    cat("Skipping", file_label, "- empty group (inside:",
        length(inside_seqs), "outside:", length(outside_seqs), ")\n")
    return(invisible(NULL))
  }

  pwm1 <- sequences_to_pwm(inside_seqs)
  pwm2 <- sequences_to_pwm(outside_seqs)

  dm <- build_diff_height_matrix(pwm1, pwm2)
  height_mat <- dm$height
  js <- dm$js
  colnames(height_mat) <- as.character(seq_len(ncol(height_mat)))

  n1 <- length(inside_seqs); n2 <- length(outside_seqs)

  p <- ggseqlogo(height_mat, method = "custom", col_scheme = cs_rna) +
    ggtitle(plot_title) +
    ylab("JS-weighted difference") +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 19.5, face = "bold"),
      axis.title.y = element_text(size = 14)
    ) +
    geom_hline(yintercept = 0, linewidth = 0.6, color = "black") +
    coord_cartesian(ylim = c(-ylim_val, ylim_val)) +
    scale_x_continuous(breaks = 1:length(POSITION_LABELS), labels = POSITION_LABELS)

# n = label in top-left corner (total tRNAs in dataset by default)
  n_label <- if (!is.null(n_dataset)) n_dataset else (n1 + n2)
# n = label in top-left corner: size of the main (inside) group
  p <- p + annotate("text",
                    x = 14, y = ylim_val + 0.015,
                    label = paste0("n=", n1),
                    hjust = 0, vjust = 1,
                    size = 6, fontface = "plain")

  ggsave(paste0("tloop_", file_label, "_diff_logo.pdf"),
         plot = p, width = 6, height = 3)

  pdf(paste0("tloop_", file_label, "_seqlogos.pdf"), width = 6, height = 4)
  print(make_bit_logo(inside_seqs, group_label))
  print(make_bit_logo(outside_seqs, background_label))
  dev.off()

  write_fasta(inside_seqs, paste0(file_label, "_IN"))
  write_fasta(outside_seqs, paste0(file_label, "_OUT"))

  write.csv(data.frame(Position = POSITION_LABELS, JS_Divergence = round(js, 4)),
            paste0("tloop_", file_label, "_JS_by_position.csv"), row.names = FALSE)

  cat(sprintf("Saved %s: n(in)=%d, n(out)=%d, meanJS=%.4f, maxJS=%.4f @pos %d (ylim=%.3f)\n",
              file_label, n1, n2, mean(js), max(js),
              POSITION_LABELS[which.max(js)], ylim_val))
  invisible(p)
}

################################################################################
# BUILD THE DIFFERENTIAL LOGOS
################################################################################
cat(rep("#", 80), "\n", sep = ""); cat("BUILDING DIFFERENTIAL LOGOS\n")
cat(rep("#", 80), "\n\n", sep = "")

# 1. PUS10-dependent (WT vs PUS10 KD)
g1 <- build_group_vectors(class_pus10)
make_diff_logo(g1$inside, g1$outside,
               group_label = "PUS10-dependent",
               background_label = "Others",
               file_label = "PUS10_dependent_stats",
               plot_title = "WT Pseudouridine Sites",
               ylim_val = 0.15,
                              n_dataset = length(motifs_seqs))


# 2. PUS10-dependent in TRMT2A KO background
g2 <- build_group_vectors(class_pus10_trmt)
make_diff_logo(g2$inside, g2$outside,
               group_label = "PUS10-dep (TRMT2AKO bg)",
               background_label = "Others",
               file_label = "PUS10_dependent_TRMT2AKO_bg_stats",
               plot_title = "PUS10-Dependent Sites",
               ylim_val = 0.15,
                              n_dataset = length(motifs_seqs))


# 3. Fully pseudouridylated in WT
g3 <- build_group_vectors(class_fully)
make_diff_logo(g3$inside, g3$outside,
               group_label = "Fully-Psi in WT",
               background_label = "Others",
               file_label = "Fully_Psi_in_WT_stats",
               plot_title = "100% Pseudouridine in WT",
               ylim_val = 0.5,
                              n_dataset = length(motifs_seqs))


################################################################################
# TRMT2A-ONLY SITES logo
################################################################################
cat("\n", rep("#", 80), "\n", sep = "")
cat("BUILDING TRMT2A-ONLY SITES DIFFERENTIAL LOGO\n")
cat(rep("#", 80), "\n\n", sep = "")

g_trmt_only <- build_group_vectors(class_trmt2a_only)
make_diff_logo(g_trmt_only$inside, g_trmt_only$outside,
               group_label = "TRMT2A-only",
               background_label = "Others",
               file_label = "TRMT2A_only_stats",
               plot_title = "TRMT2A-Only Sites",
               ylim_val = 0.15,
                              n_dataset = length(motifs_seqs))


write.csv(data.frame(anticodon = trmt2a_only_acs),
          "tloop_TRMT2A_only_anticodons.csv", row.names = FALSE)
cat("TRMT2A-only anticodon list saved: tloop_TRMT2A_only_anticodons.csv\n")

################################################################################
# COMPARISON: Psi SIGNIFICANTLY INCREASED in TRMT2A KO vs WT
################################################################################
cat("\n", rep("#", 80), "\n", sep = "")
cat("COMPARISON: Psi INCREASED in TRMT2A KO vs WT\n")
cat(rep("#", 80), "\n\n", sep = "")

inc_acs <- all_anticodons[unlist(class_increase_wt_trmt)[all_anticodons] %in% TRUE]
cat("Significantly INCREASED (WT -> TRMT2A KO):", length(inc_acs), "anticodons\n")
cat("  ", paste(inc_acs, collapse = ", "), "\n\n")

g_inc <- build_group_vectors(class_increase_wt_trmt)
make_diff_logo(g_inc$inside, g_inc$outside,
               group_label = "Psi-increased (TRMT2A KO)",
               background_label = "Others",
               file_label = "Psi_increased_TRMT2AKO_stats",
               plot_title = "TRMT2A vs. PUS10 Competition Sites",
               ylim_val = 0.15,
                              n_dataset = length(motifs_seqs))


write.csv(data.frame(anticodon = inc_acs),
          "tloop_Psi_increased_TRMT2AKO_anticodons.csv", row.names = FALSE)
cat("Increased-anticodon list saved: tloop_Psi_increased_TRMT2AKO_anticodons.csv\n")

################################################################################
# NEGATIVE CONTROL: RANDOM GROUP OF 10 tRNAs
################################################################################
cat("\n", rep("#", 80), "\n", sep = "")
cat("NEGATIVE CONTROL: RANDOM 10 tRNAs\n")
cat(rep("#", 80), "\n\n", sep = "")

set.seed(123)
anticodons_with_motifs <- unique(vapply(motifs_seqs, function(m) m$anticodon, character(1)))
n_random <- min(10, length(anticodons_with_motifs))
random_anticodons <- sample(anticodons_with_motifs, n_random)

cat("Randomly selected", n_random, "anticodons:\n")
cat("  ", paste(random_anticodons, collapse = ", "), "\n\n")

class_random <- setNames(
  as.list(all_anticodons %in% random_anticodons),
  all_anticodons
)

g_rand <- build_group_vectors(class_random)
make_diff_logo(g_rand$inside, g_rand$outside,
               group_label = "Random 10 tRNAs",
               background_label = "Others",
               file_label = "Random10_control_stats",
               plot_title = "Random 10 tRNAs (Negative Control)",
               ylim_val = 0.15,
                              n_dataset = length(motifs_seqs))


write.csv(data.frame(anticodon = random_anticodons),
          "tloop_Random10_control_anticodons.csv", row.names = FALSE)
cat("Random control anticodon list saved: tloop_Random10_control_anticodons.csv\n")

################################################################################
# COMPARISON: PUS10-dependent in WT bg  vs  PUS10-dependent in TRMT2A KO bg
################################################################################
cat("\n", rep("#", 80), "\n", sep = "")
cat("COMPARISON: PUS10-dependent (WT bg) vs PUS10-dependent (TRMT2A KO bg)\n")
cat(rep("#", 80), "\n\n", sep = "")

build_two_group_vectors <- function(class_list_A, class_list_B) {
  a_seqs <- character(0); b_seqs <- character(0)
  for (m in motifs_seqs) {
    if (isTRUE(class_list_A[[m$anticodon]])) a_seqs <- c(a_seqs, m$seq)
    if (isTRUE(class_list_B[[m$anticodon]])) b_seqs <- c(b_seqs, m$seq)
  }
  list(inside = a_seqs, outside = b_seqs)
}

wt_dep_acs   <- all_anticodons[unlist(class_pus10)[all_anticodons] %in% TRUE]
trmt_dep_acs <- all_anticodons[unlist(class_pus10_trmt)[all_anticodons] %in% TRUE]
shared_acs   <- intersect(wt_dep_acs, trmt_dep_acs)
wt_only_acs  <- setdiff(wt_dep_acs, trmt_dep_acs)
trmt_only_acs<- setdiff(trmt_dep_acs, wt_dep_acs)

cat("PUS10-dependent in WT bg:        ", length(wt_dep_acs), "anticodons\n")
cat("PUS10-dependent in TRMT2AKO bg:  ", length(trmt_dep_acs), "anticodons\n")
cat("Shared (both):                   ", length(shared_acs), "anticodons\n")
cat("WT-bg only:                      ", length(wt_only_acs), "anticodons\n")
cat("TRMT2AKO-bg only:                ", length(trmt_only_acs), "anticodons\n\n")

g_ab <- build_two_group_vectors(class_pus10, class_pus10_trmt)
make_diff_logo(g_ab$inside, g_ab$outside,
               group_label = "PUS10-dep (WT bg)",
               background_label = "PUS10-dep (TRMT2AKO bg)",
               file_label = "PUS10dep_WTbg_vs_TRMT2AKObg_stats",
               plot_title = "PUS10-Dependent Sites\nWT vs TRMT2A KO",
               ylim_val = 0.125,
                              n_dataset = length(motifs_seqs))


overlap_df <- data.frame(
  anticodon = union(wt_dep_acs, trmt_dep_acs),
  stringsAsFactors = FALSE
)
overlap_df$PUS10_dep_WT_bg   <- overlap_df$anticodon %in% wt_dep_acs
overlap_df$PUS10_dep_TRMT_bg <- overlap_df$anticodon %in% trmt_dep_acs
overlap_df$category <- ifelse(
  overlap_df$anticodon %in% shared_acs, "both",
  ifelse(overlap_df$anticodon %in% wt_only_acs, "WT_bg_only", "TRMT2AKO_bg_only"))
write.csv(overlap_df, "tloop_PUS10dep_WTbg_vs_TRMT2AKObg_overlap.csv", row.names = FALSE)
cat("Overlap membership table saved: tloop_PUS10dep_WTbg_vs_TRMT2AKObg_overlap.csv\n")

################################################################################
# STACKED SUBPANEL: TRMT2A-only / TRMT2A-vs-PUS10 competition / PUS10-dependent
# Three differential logos top-to-bottom; x-axis position labels only on bottom.
################################################################################
cat("\n", rep("#", 80), "\n", sep = "")
cat("BUILDING STACKED 3-PANEL SUBPANEL FIGURE\n")
cat(rep("#", 80), "\n\n", sep = "")

suppressPackageStartupMessages(library(patchwork))

# Build a single differential-logo ggplot (no file output), with optional
# x-axis labels. Mirrors make_diff_logo() internals.
make_diff_logo_panel <- function(inside_seqs, outside_seqs,
                                 plot_title, ylim_val = 0.15,
                                 n_dataset = NULL,
                                 show_x_labels = FALSE) {
  if (length(inside_seqs) == 0 || length(outside_seqs) == 0) {
    cat("Skipping panel", plot_title, "- empty group (inside:",
        length(inside_seqs), "outside:", length(outside_seqs), ")\n")
    return(patchwork::plot_spacer())
  }

  pwm1 <- sequences_to_pwm(inside_seqs)
  pwm2 <- sequences_to_pwm(outside_seqs)

  dm <- build_diff_height_matrix(pwm1, pwm2)
  height_mat <- dm$height
  colnames(height_mat) <- as.character(seq_len(ncol(height_mat)))

  n1 <- length(inside_seqs)

  p <- ggseqlogo(height_mat, method = "custom", col_scheme = cs_rna) +
    ggtitle(plot_title) +
    ylab("JS-weighted difference") +
    theme_minimal() +
theme(
      plot.title   = element_text(hjust = 0.5, size = 15, face = "bold"),
      axis.title.y = element_text(size = 14)
    ) +
    geom_hline(yintercept = 0, linewidth = 0.6, color = "black") +
    coord_cartesian(ylim = c(-ylim_val, ylim_val)) +
    annotate("text", x = 14, y = ylim_val + 0.015,
             label = paste0("n=", n1),
             hjust = 0, vjust = 1, size = 5, fontface = "plain")

if (show_x_labels) {
    p <- p + scale_x_continuous(breaks = 1:length(POSITION_LABELS),
                                labels = POSITION_LABELS) +
      xlab("Position") +
      theme(axis.text.x  = element_text(size = 14),   # position number size
            axis.title.x = element_text(size = 14))   # "Position" label size
  } else {
    # keep spacing identical but blank the tick labels & axis title
    p <- p + scale_x_continuous(breaks = 1:length(POSITION_LABELS),
                                labels = POSITION_LABELS) +
      theme(axis.text.x  = element_blank(),
            axis.ticks.x = element_blank(),
            axis.title.x = element_blank())
  }
  p
}

# Group vectors (reuse existing classifications)
g_top <- build_group_vectors(class_trmt2a_only)        # TRMT2A-only sites
g_mid <- build_group_vectors(class_increase_wt_trmt)   # TRMT2A vs PUS10 competition
g_bot <- build_group_vectors(class_pus10_trmt)         # PUS10-dependent sites

p_top <- make_diff_logo_panel(
  g_top$inside, g_top$outside,
  plot_title = "TRMT2A-Only Sites",
  ylim_val = 0.15, n_dataset = length(motifs_seqs),
  show_x_labels = FALSE
)

p_mid <- make_diff_logo_panel(
  g_mid$inside, g_mid$outside,
  plot_title = "TRMT2A vs. PUS10 Competition Sites",
  ylim_val = 0.15, n_dataset = length(motifs_seqs),
  show_x_labels = FALSE
)

p_bot <- make_diff_logo_panel(
  g_bot$inside, g_bot$outside,
  plot_title = "PUS10-Dependent Sites",
  ylim_val = 0.15, n_dataset = length(motifs_seqs),
  show_x_labels = TRUE   # only bottom panel gets position labels
)

stacked_subpanel <- p_top / p_mid / p_bot

ggsave("tloop_stacked_subpanel_3group.pdf", stacked_subpanel,
       width = 6, height = 10)

cat("Stacked 3-panel subpanel saved: tloop_stacked_subpanel_3group.pdf\n")
cat("  Top:    TRMT2A-Only Sites\n")
cat("  Middle: TRMT2A vs. PUS10 Competition Sites\n")
cat("  Bottom: PUS10-Dependent Sites (x-axis position labels)\n\n")

################################################################################
# SUMMARY
################################################################################
cat("\n", rep("#", 80), "\n", sep = "")
cat("PARAMETERS USED (STATISTICS-BASED)\n")
cat(rep("#", 80), "\n", sep = "")
cat("POSITION:            ", POSITION, "\n", sep = "")
cat("MIN_COV:             > ", MIN_COV, " per replicate\n", sep = "")
cat("PVAL_CUTOFF:         < ", PVAL_CUTOFF, " (Welch t-test on replicates)\n", sep = "")
cat("MIN_DECREASE:        >= ", MIN_DECREASE, "% mean drop (effect-size floor)\n", sep = "")
cat("MIN_INCREASE:        >= ", MIN_INCREASE, "% mean rise (effect-size floor)\n", sep = "")
cat("FULL_THRESHOLD:      >= ", FULL_THRESHOLD, "% WT replicate mean\n", sep = "")
cat("TRMT2A-only:         0% Psi in WT & KO + nanopore mismatch decrease >= ",
    MISMATCH_DECREASE, "%\n", sep = "")
cat("  REQUIRE_PSI_DATA:  ", REQUIRE_PSI_DATA, "\n", sep = "")
cat("  POS54_ONLY:        ", ifelse(is.na(POS54_ONLY), "all positions", POS54_ONLY), "\n", sep = "")
cat("MOTIF WINDOW:        -7 to +7 (position 0 = U of NGUUC)\n")
cat("Background = all other extracted motifs (complement)\n")

cat("\n", rep("#", 80), "\n", sep = "")
cat("ANALYSIS COMPLETE\n")
cat(rep("#", 80), "\n", sep = "")
cat("\nOutput files (in", output_dir, "):\n")
cat("  tloop_statistical_classification.csv\n")
cat("  tloop_PUS10_dependent_stats_*\n")
cat("  tloop_PUS10_dependent_TRMT2AKO_bg_stats_*\n")
cat("  tloop_Fully_Psi_in_WT_stats_*\n")
cat("  tloop_TRMT2A_only_classification.csv\n")
cat("  tloop_TRMT2A_only_stats_*                (NEW: TRMT2A-only sites)\n")
cat("  tloop_TRMT2A_only_anticodons.csv\n")
cat("  tloop_Psi_increased_TRMT2AKO_stats_*\n")
cat("  tloop_Psi_increased_TRMT2AKO_anticodons.csv\n")
cat("  tloop_Random10_control_stats_*\n")
cat("  tloop_Random10_control_anticodons.csv\n")
cat("  tloop_PUS10dep_WTbg_vs_TRMT2AKObg_stats_*\n")
cat("  tloop_PUS10dep_WTbg_vs_TRMT2AKObg_overlap.csv\n")
cat(rep("#", 80), "\n", sep = "")
