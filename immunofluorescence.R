# ================================================================
# Nuclear colocalization quantification (Option A)
# Fraction of FITC signal inside nuclei, per image.
# DAPI -> nuclei segmentation (EBImage); FITC -> signal (raw .tiff)
# ================================================================
# install.packages("BiocManager"); BiocManager::install("EBImage")
# install.packages(c("dplyr","stringr","ggplot2","tidyr"))

library(EBImage)
library(dplyr)
library(stringr)
library(ggplot2)
library(tidyr)

# ---------- SETTINGS ----------
img_dir <- "."                     # folder with the .tiff images
out_dir <- "results_quant"         # fixed results folder (not timestamped)
qc_dir  <- file.path(out_dir, "QC_overlays")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
dir.create(qc_dir,  showWarnings = FALSE, recursive = TRUE)

antibodies <- c("PUS10", "TRMT2A")
cell_types <- c("WT", "PUS10KD", "TRMT2AKO", "TRMT2AKOPUS10KD")
replicates <- c("0004", "0005", "0006")
ext        <- "tiff"               # use raw TIFF for quantification

# ================================================================
# >>> TUNE SEGMENTATION HERE <<<
# To INCLUDE MORE DAPI AREA (if the mask is missing parts of nuclei):
#   - LOWER thresh_offset   (e.g. 0.02 -> 0.01 -> 0.005)  [biggest lever]
#   - RAISE thresh_window   (e.g. 51 -> 101)              [smoother/inclusive]
#   - RAISE dilate_size     (e.g. 0 -> 5 -> 7)            [grows mask outward]
# Check the *_DAPIQC.png files: RED outlines should hug the FULL nuclei.
# ================================================================
seg_settings <- list(

  TRMT2A = list(
    smooth_sigma   = 2,
    thresh_offset  = 0.02,   # <- LOWER to include dimmer nuclear pixels
    thresh_window  = 51,     # <- RAISE for a smoother, more inclusive mask
    min_nucleus_px = 150,
    watershed_tol  = 1,
    fill_holes     = TRUE,
    dilate_size    = 9       # <- RAISE (odd number) to grow mask
  ),

  PUS10 = list(
    smooth_sigma   = 2,
    thresh_offset  = 0.02,
    thresh_window  = 51,
    min_nucleus_px = 150,
    watershed_tol  = 1,
    fill_holes     = TRUE,
    dilate_size    = 5
  )
)

# ================================================================
# >>> TUNE BACKGROUND SUBTRACTION HERE <<<
# Lower quantile = gentler subtraction (keeps more dim signal).
# Applied to RAW linear intensities (NOT display-enhanced images).
# Check the *_BGSUB.png files: GREEN should hug nuclei, background ~dark.
# ================================================================
bg_settings <- list(
  TRMT2A = list(method = "quantile", quantile = 0.99),
  PUS10  = list(method = "quantile", quantile = 0.99)
)

# ================================================================
# >>> QC DISPLAY BRIGHTNESS (visualization only — does NOT affect numbers) <<<
# Multiplies the normalized display image before drawing outlines, so dim
# signal (e.g. PUS10) is easier to judge by eye. Purely cosmetic.
# ================================================================
qc_display_gain <- list(
  TRMT2A = list(dapi = 3, fitc = 10, bgsub = 10),
  PUS10  = list(dapi = 5, fitc = 20, bgsub = 20)   # brighter for dim PUS10
)

# ---- Pretty cell-type labels + colors ----
celltype_labels <- c(WT = "WT",
                     TRMT2AKO = "TRMT2A KO",
                     PUS10KD = "PUS10 KD",
                     TRMT2AKOPUS10KD = "TRMT2A KO\nPUS10 KD")
celltype_order <- c("WT", "TRMT2AKO", "PUS10KD", "TRMT2AKOPUS10KD")
celltype_colors <- c("WT" = "#4C72B0",
                     "TRMT2AKO" = "#55A868",
                     "PUS10KD" = "#C44E52",
                     "TRMT2AKOPUS10KD" = "#8172B3")

# ================================================================
# HELPERS
# ================================================================

# Normalize an image to [0,1] for processing (keeps relative intensities)
norm01 <- function(x) {
  r <- range(x, na.rm = TRUE)
  if (diff(r) == 0) return(x * 0)
  (x - r[1]) / diff(r)
}

# Segment nuclei from a DAPI image; returns an integer label mask.
segment_nuclei <- function(dapi, sp) {
  d <- channel(dapi, "gray")          # ensure single channel
  d <- norm01(as.numeric(d)) |> matrix(nrow = nrow(dapi))
  d <- Image(d)

  d_sm <- gblur(d, sigma = sp$smooth_sigma)

  th <- thresh(d_sm, w = sp$thresh_window, h = sp$thresh_window,
               offset = sp$thresh_offset)

  th <- fillHull(th)
  th <- opening(th, makeBrush(3, shape = "disc"))
  if (sp$fill_holes) th <- fillHull(th)

  dmap <- distmap(th)
  mask <- watershed(dmap, tolerance = sp$watershed_tol)

  mask <- bwlabel(mask > 0) * (mask > 0)
  sizes <- table(mask[mask > 0])
  small <- as.integer(names(sizes[sizes < sp$min_nucleus_px]))
  if (length(small)) mask[mask %in% small] <- 0
  mask <- bwlabel(mask > 0)

  if (!is.null(sp$dilate_size) && sp$dilate_size > 0) {
    mask <- dilate(mask, makeBrush(sp$dilate_size, shape = "disc"))
  }
  mask
}

# QC: nuclei outlines on the FITC image
save_qc_overlay <- function(fitc_disp, mask, path, gain = 1) {
  disp <- pmin(as.numeric(imageData(fitc_disp)) * gain, 1)
  disp <- Image(matrix(disp, nrow = nrow(fitc_disp)))
  rgb <- rgbImage(red = disp, green = disp, blue = disp)
  outlined <- paintObjects(mask, rgb, col = c("yellow", NA), thick = TRUE)
  writeImage(outlined, path, quality = 95)
}

# QC: nuclei mask outlined on the DAPI image (check segmentation coverage)
save_dapi_qc <- function(dapi_disp, mask, path, gain = 1) {
  disp <- pmin(as.numeric(imageData(dapi_disp)) * gain, 1)
  disp <- Image(matrix(disp, nrow = nrow(dapi_disp)))
  rgb <- rgbImage(red = disp, green = disp, blue = disp)
  outlined <- paintObjects(mask, rgb, col = c("red", NA), thick = TRUE)
  writeImage(outlined, path, quality = 95)
}

# QC: which pixels SURVIVE background subtraction (brightened for display).
save_bgsub_qc <- function(fitc_bs_mat, mask, path, gain = 1) {
  disp <- norm01(fitc_bs_mat)
  disp[disp < 0] <- 0
  disp <- pmin(disp * gain, 1)
  rgb <- rgbImage(red   = Image(disp * 0),
                  green = Image(disp),
                  blue  = Image(disp * 0))
  outlined <- paintObjects(mask, rgb, col = c("yellow", NA), thick = TRUE)
  writeImage(outlined, path, quality = 95)
}

# ================================================================
# MAIN: process one image -> one row of results
# ================================================================
process_image <- function(antibody, cell, rep) {
  dapi_f <- file.path(img_dir, sprintf("%s_%s_%s_dapi.%s", antibody, cell, rep, ext))
  fitc_f <- file.path(img_dir, sprintf("%s_%s_%s_fitc.%s", antibody, cell, rep, ext))

  if (!file.exists(dapi_f) || !file.exists(fitc_f)) {
    warning("Missing channel(s) for: ", antibody, " ", cell, " ", rep)
    return(NULL)
  }

  dapi <- readImage(dapi_f)
  fitc <- readImage(fitc_f)

  if (length(dim(dapi)) == 3) dapi <- channel(dapi, "gray")
  if (length(dim(fitc)) == 3) fitc <- channel(fitc, "gray")

  sp <- seg_settings[[antibody]]
  mask <- segment_nuclei(dapi, sp)
  n_nuclei <- max(mask)

  if (n_nuclei == 0) {
    warning("No nuclei detected for: ", antibody, " ", cell, " ", rep)
    return(NULL)
  }

  # ---- Quantify FITC (RAW intensities, background-subtracted) ----
  fitc_vals  <- as.numeric(imageData(fitc))
  nuc_pixels <- as.numeric(imageData(mask)) > 0

  bgs <- bg_settings[[antibody]]
  nonnuc_vals <- fitc_vals[!nuc_pixels]
  bgval <- switch(bgs$method,
                  none     = 0,
                  median   = median(nonnuc_vals, na.rm = TRUE),
                  quantile = as.numeric(quantile(nonnuc_vals,
                                                 probs = bgs$quantile,
                                                 na.rm = TRUE)),
                  0)

  fitc_bs <- pmax(fitc_vals - bgval, 0)

  total_signal   <- sum(fitc_bs)
  nuclear_signal <- sum(fitc_bs[nuc_pixels])

  # ---- DAPI normalizer (raw DAPI total = proxy for cell amount) ----
  dapi_total <- sum(as.numeric(imageData(dapi)))
  signal_per_dapi <- if (dapi_total > 0) total_signal / dapi_total else NA_real_

  fraction_nuclear <- if (total_signal > 0) nuclear_signal / total_signal else NA_real_
  nuclear_area_fraction <- mean(nuc_pixels)

  # Diagnostic (comment out once tuned)
  message(sprintf("  %s_%s_%s: nuc_area=%.3f  mean_nuc=%.5f  mean_nonnuc=%.5f  frac=%.3f",
                  antibody, cell, rep,
                  mean(nuc_pixels),
                  mean(fitc_bs[nuc_pixels]),
                  mean(fitc_bs[!nuc_pixels]),
                  if (total_signal > 0) nuclear_signal/total_signal else NA))

  # ---- QC overlays (display brightening only; quantification unaffected) ----
  g <- qc_display_gain[[antibody]]

  fitc_disp <- Image(matrix(norm01(fitc_vals), nrow = nrow(fitc)))
  save_qc_overlay(fitc_disp, mask,
                  file.path(qc_dir, sprintf("%s_%s_%s_QC.png", antibody, cell, rep)),
                  gain = g$fitc)

  dapi_disp <- Image(matrix(norm01(as.numeric(imageData(dapi))), nrow = nrow(dapi)))
  save_dapi_qc(dapi_disp, mask,
               file.path(qc_dir, sprintf("%s_%s_%s_DAPIQC.png", antibody, cell, rep)),
               gain = g$dapi)

  fitc_bs_mat <- matrix(fitc_bs, nrow = nrow(fitc))
  save_bgsub_qc(fitc_bs_mat, mask,
                file.path(qc_dir, sprintf("%s_%s_%s_BGSUB.png", antibody, cell, rep)),
                gain = g$bgsub)

  data.frame(
    antibody              = antibody,
    cell_type             = cell,
    replicate             = rep,
    image_name            = sprintf("%s_%s_%s", antibody, cell, rep),
    n_nuclei              = n_nuclei,
    background_subtracted = bgval,
    total_signal          = total_signal,
    nuclear_signal        = nuclear_signal,
    fraction_nuclear      = fraction_nuclear,
    nuclear_area_fraction = nuclear_area_fraction,
    dapi_total            = dapi_total,
    signal_per_dapi       = signal_per_dapi,
    stringsAsFactors = FALSE
  )
}

# ================================================================
# RUN: all antibody x cell-type x replicate
# ================================================================
results <- list()
for (ab in antibodies) {
  for (ct in cell_types) {
    for (rp in replicates) {
      message("Processing: ", ab, " ", ct, " ", rp)
      res <- tryCatch(process_image(ab, ct, rp),
                      error = function(e) {
                        warning("ERROR ", ab, " ", ct, " ", rp, ": ",
                                conditionMessage(e)); NULL
                      })
      if (!is.null(res)) results[[length(results) + 1]] <- res
    }
  }
}

all_data <- bind_rows(results)
write.csv(all_data, file.path(out_dir, "fraction_nuclear_all.csv"),
          row.names = FALSE)
message("\nSaved per-image results: ",
        file.path(out_dir, "fraction_nuclear_all.csv"))
print(all_data[, c("image_name", "n_nuclei", "fraction_nuclear",
                   "nuclear_area_fraction")])

# ================================================================
# SUMMARIZE (mean +/- SD across the 3 replicates, per group)
# ================================================================
summary_df <- all_data %>%
  group_by(antibody, cell_type) %>%
  summarize(
    n_images   = n(),
    mean_frac  = mean(fraction_nuclear, na.rm = TRUE),
    sd_frac    = sd(fraction_nuclear, na.rm = TRUE),
    .groups = "drop"
  )
write.csv(summary_df, file.path(out_dir, "fraction_nuclear_summary.csv"),
          row.names = FALSE)

# ================================================================
# PLOTS (per antibody). Error bars = SD (per your preference).
# ================================================================
plot_theme <- theme_minimal(base_size = 13) +
  theme(legend.position = "none",
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1))

make_plots <- function(ab) {
  d <- all_data %>%
    filter(antibody == ab) %>%
    mutate(cell_type = factor(cell_type, levels = celltype_order))
  s <- summary_df %>%
    filter(antibody == ab) %>%
    mutate(cell_type = factor(cell_type, levels = celltype_order))

  bar <- ggplot(s, aes(x = cell_type, y = mean_frac, fill = cell_type)) +
    geom_col(width = 0.65) +
    geom_errorbar(aes(ymin = mean_frac - sd_frac,
                      ymax = mean_frac + sd_frac),
                  width = 0.2, linewidth = 0.4) +
    geom_point(data = d, aes(x = cell_type, y = fraction_nuclear),
               position = position_jitter(width = 0.1, height = 0),
               size = 1.8, color = "black") +
    scale_fill_manual(values = celltype_colors) +
    scale_x_discrete(labels = celltype_labels) +
    labs(x = "Cell type", y = "Fraction of signal nuclear",
         title = sprintf("%s nuclear localization", ab)) +
    plot_theme

  bar_path <- file.path(out_dir, sprintf("%s_fraction_nuclear_bar", ab))
  ggsave(paste0(bar_path, ".png"), bar, width = 4, height = 4, dpi = 300)
  ggsave(paste0(bar_path, ".pdf"), bar, width = 4, height = 4)

  message("Saved plots for ", ab)
  invisible(bar)
}

for (ab in antibodies) make_plots(ab)

# ================================================================
# FIGURE: WT only -- TRMT2A vs PUS10 fraction nuclear (NCB style)
# ================================================================
make_wt_protein_barplot <- function() {

  d <- all_data %>%
    filter(cell_type == "WT", antibody %in% c("TRMT2A", "PUS10")) %>%
    mutate(antibody = factor(antibody, levels = c("TRMT2A", "PUS10")))

  s <- d %>%
    group_by(antibody) %>%
    summarize(mean_frac = mean(fraction_nuclear, na.rm = TRUE),
              sd_frac   = sd(fraction_nuclear, na.rm = TRUE),
              n         = n(),
              .groups = "drop")

  # ---- Statistics: unpaired Welch's t-test (TRMT2A vs PUS10) ----
  trmt <- d$fraction_nuclear[d$antibody == "TRMT2A"]
  pus  <- d$fraction_nuclear[d$antibody == "PUS10"]
  tt <- t.test(trmt, pus, paired = FALSE, var.equal = FALSE)
  p_val <- tt$p.value

  sig_text <- if (p_val < 0.001) "***" else
              if (p_val < 0.01)  "**"  else
              if (p_val < 0.05)  "*"   else "ns"

  cat(sprintf("\nWT TRMT2A vs PUS10 fraction nuclear:\n  p = %s  (%s)\n",
              format(p_val, scientific = TRUE, digits = 4), sig_text))

  max_y <- max(s$mean_frac + s$sd_frac, d$fraction_nuclear, na.rm = TRUE)
  bracket_y <- max_y * 1.12

  prot_fill <- c("TRMT2A" = "#298c8c", "PUS10" = "#800074")

  p <- ggplot() +
    geom_col(data = s, aes(x = antibody, y = mean_frac, fill = antibody),
             alpha = 0.7, width = 0.6) +
    geom_errorbar(data = s,
                  aes(x = antibody,
                      ymin = mean_frac - sd_frac,
                      ymax = mean_frac + sd_frac),
                  width = 0.2, size = 1.2) +
    geom_jitter(data = d, aes(x = antibody, y = fraction_nuclear),
                width = 0.15, size = 4.5, alpha = 0.8, color = "black") +
    geom_segment(aes(x = 1, xend = 2, y = bracket_y, yend = bracket_y),
                 size = 1.2, color = "black") +
    geom_segment(aes(x = 1, xend = 1, y = bracket_y, yend = bracket_y * 0.985),
                 size = 1.2, color = "black") +
    geom_segment(aes(x = 2, xend = 2, y = bracket_y, yend = bracket_y * 0.985),
                 size = 1.2, color = "black") +
    annotate("text", x = 1.5, y = bracket_y + max_y * 0.12,
             label = sig_text, size = 9, fontface = "bold") +
    scale_fill_manual(values = prot_fill) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.20))) +
    labs(title = NULL, x = NULL, y = "Nuclear Fraction") +
    theme_minimal() +
    theme(
      axis.title.y = element_text(size = 24, margin = margin(r = 8), face = "bold"),
      axis.text = element_text(size = 20),
      axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold", size = 24, color = "black"),
      legend.position = "none",
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(color = "black", size = 1),
      axis.ticks = element_line(color = "black"),
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10, unit = "pt")
    )

  out_base <- file.path(out_dir, "WT_TRMT2A_vs_PUS10_fraction_nuclear")
  ggsave(paste0(out_base, ".pdf"), p, width = 5, height = 4, dpi = 300)
  ggsave(paste0(out_base, ".png"), p, width = 5, height = 4, dpi = 300)
  message("Saved: ", out_base, ".pdf / .png")
  invisible(p)
}

make_wt_protein_barplot()

# ================================================================
# FIGURE: Nuclear Signal Fraction -- single protein (WT only), NCB style.
# One narrow bar per protein (no comparison, so no bracket).
# ================================================================
make_single_protein_fraction_plot <- function(ab) {

  d <- all_data %>%
    filter(cell_type == "WT", antibody == ab)

  s <- d %>%
    summarize(mean_frac = mean(fraction_nuclear, na.rm = TRUE),
              sd_frac   = sd(fraction_nuclear, na.rm = TRUE),
              n         = n()) %>%
    mutate(antibody = ab)

  # Per-protein color (match the combined plot)
  prot_fill <- c("TRMT2A" = "#298c8c", "PUS10" = "#800074")
  this_fill <- prot_fill[[ab]]

  max_y <- max(s$mean_frac + s$sd_frac, d$fraction_nuclear, na.rm = TRUE)

  p <- ggplot() +
    geom_col(data = s, aes(x = antibody, y = mean_frac),
             fill = this_fill, alpha = 0.7, width = 0.6) +
    geom_errorbar(data = s,
                  aes(x = antibody,
                      ymin = mean_frac - sd_frac,
                      ymax = mean_frac + sd_frac),
                  width = 0.2, size = 1.2) +
    geom_jitter(data = d, aes(x = antibody, y = fraction_nuclear),
                width = 0.12, size = 4.5, alpha = 0.8, color = "black") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = NULL, x = NULL, y = "Nuclear Signal Fraction") +
    theme_minimal() +
    theme(
      axis.title.y = element_text(size = 28, margin = margin(r = 8), face = "bold"),
      axis.text = element_text(size = 20),
      axis.text.x = element_text(angle = 0, hjust = 0.5, face = "bold", size = 24, color = "black"),
      legend.position = "none",
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(color = "black", size = 1),
      axis.ticks = element_line(color = "black"),
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10, unit = "pt")
    )

  out_base <- file.path(out_dir, sprintf("WT_%s_fraction_nuclear_single", ab))
  ggsave(paste0(out_base, ".pdf"), p, width = 2.5, height = 4.5, dpi = 300)
  ggsave(paste0(out_base, ".png"), p, width = 2.5, height = 4.5, dpi = 300)
  message("Saved: ", out_base, ".pdf / .png")
  invisible(p)
}

for (ab in c("TRMT2A", "PUS10")) make_single_protein_fraction_plot(ab)

# ================================================================
# FIGURE: FITC/DAPI signal by cell type, normalized so WT mean = 1.
# total background-subtracted FITC / total raw DAPI, per image.
# One plot per antibody; SD error bars; significance brackets vs WT.
# ================================================================
make_signal_per_dapi_plot <- function(ab) {

  d <- all_data %>%
    filter(antibody == ab) %>%
    mutate(cell_type = factor(cell_type, levels = celltype_order))

  # ---- Normalize so WT average = 1 (per antibody) ----
  wt_mean <- mean(d$signal_per_dapi[d$cell_type == "WT"], na.rm = TRUE)
  if (is.na(wt_mean) || wt_mean == 0) {
    warning("WT mean is NA/0 for ", ab, "; skipping normalization.")
    wt_mean <- 1
  }
  d <- d %>% mutate(signal_norm = signal_per_dapi / wt_mean)

  s <- d %>%
    group_by(cell_type) %>%
    summarize(mean_ratio = mean(signal_norm, na.rm = TRUE),
              sd_ratio   = sd(signal_norm, na.rm = TRUE),
              n          = n(),
              .groups = "drop")

  # ---- Stats: each cell type vs WT (unpaired Welch's t-test) ----
  wt_vals <- d$signal_norm[d$cell_type == "WT"]
  others  <- setdiff(celltype_order, "WT")

  sig_for <- function(ct) {
    v <- d$signal_norm[d$cell_type == ct]
    if (length(wt_vals) < 2 || length(v) < 2) return(NA_character_)
    p <- tryCatch(t.test(wt_vals, v, var.equal = FALSE)$p.value,
                  error = function(e) NA_real_)
    if (is.na(p)) return("ns")
    if (p < 0.001) "***" else if (p < 0.01) "**" else
      if (p < 0.05) "*" else "ns"
  }
  sig_labels <- sapply(others, sig_for)

  # ---- Bracket geometry ----
  max_y <- max(s$mean_ratio + s$sd_ratio, d$signal_norm, na.rm = TRUE)
  x_pos <- setNames(seq_along(celltype_order), celltype_order)

  bracket_base <- max_y * 1.08
  step <- max_y * 0.12

  bracket_layers <- list()
  for (i in seq_along(others)) {
    ct <- others[i]
    x1 <- x_pos["WT"]; x2 <- x_pos[ct]
    y  <- bracket_base + (i - 1) * step
    bracket_layers <- c(bracket_layers, list(
      annotate("segment", x = x1, xend = x2, y = y, yend = y,
               size = 1.0, color = "black"),
      annotate("segment", x = x1, xend = x1, y = y, yend = y * 0.985,
               size = 1.0, color = "black"),
      annotate("segment", x = x2, xend = x2, y = y, yend = y * 0.985,
               size = 1.0, color = "black"),
      annotate("text", x = (x1 + x2) / 2, y = y + step * 0.25,
               label = sig_labels[i], size = 7, fontface = "bold")
    ))
  }

  p <- ggplot() +
    geom_col(data = s, aes(x = cell_type, y = mean_ratio, fill = cell_type),
             alpha = 0.7, width = 0.6) +
    geom_errorbar(data = s,
                  aes(x = cell_type,
                      ymin = mean_ratio - sd_ratio,
                      ymax = mean_ratio + sd_ratio),
                  width = 0.2, size = 1.0) +
    geom_jitter(data = d, aes(x = cell_type, y = signal_norm),
                width = 0.15, size = 3, alpha = 0.8, color = "black") +
    bracket_layers +
    scale_fill_manual(values = celltype_colors) +
    scale_x_discrete(labels = celltype_labels) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
    labs(title = NULL, x = NULL,
         y = sprintf("%s Normalized", ab)) +
    theme_minimal() +
    theme(
      axis.title.y = element_text(size = 16, margin = margin(r = 8), face = "bold"),
      axis.text = element_text(size = 14),
      axis.text.x = element_text(angle = 45, hjust = 1, face = "bold", size = 13),
      legend.position = "none",
      panel.background = element_rect(fill = "white", color = NA),
      plot.background = element_rect(fill = "white", color = NA),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_blank(),
      axis.line = element_line(color = "black", size = 1),
      axis.ticks = element_line(color = "black"),
      plot.margin = margin(t = 10, r = 10, b = 10, l = 10, unit = "pt")
    )

  out_base <- file.path(out_dir, sprintf("%s_signal_per_DAPI_normalized", ab))
  ggsave(paste0(out_base, ".pdf"), p, width = 5, height = 4, dpi = 300)
  ggsave(paste0(out_base, ".png"), p, width = 5, height = 4, dpi = 300)
  message("Saved: ", out_base, ".pdf / .png")
  invisible(p)
}

for (ab in antibodies) make_signal_per_dapi_plot(ab)

# ================================================================
# STATS: compare each cell type vs WT, within each antibody
# (Wilcoxon + t-test; n = 3 per group, so interpret with caution)
# ================================================================
run_stats <- function(ab) {
  d <- all_data %>% filter(antibody == ab)
  others <- setdiff(celltype_order, "WT")
  res <- lapply(others, function(ct) {
    sub <- d %>% filter(cell_type %in% c("WT", ct))
    sub$cell_type <- factor(sub$cell_type, levels = c("WT", ct))
    if (length(unique(sub$cell_type)) < 2) return(NULL)
    wil <- suppressWarnings(
      wilcox.test(fraction_nuclear ~ cell_type, data = sub, exact = FALSE))
    ttt <- tryCatch(t.test(fraction_nuclear ~ cell_type, data = sub),
                    error = function(e) list(p.value = NA_real_))
    data.frame(
      antibody   = ab,
      comparison = sprintf("%s vs WT", ct),
      wilcox_p   = wil$p.value,
      ttest_p    = ttt$p.value,
      mean_WT    = mean(sub$fraction_nuclear[sub$cell_type == "WT"], na.rm = TRUE),
      mean_other = mean(sub$fraction_nuclear[sub$cell_type == ct], na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })
  bind_rows(res)
}

stats_df <- bind_rows(lapply(antibodies, run_stats)) %>%
  mutate(wilcox_p_adj = p.adjust(wilcox_p, method = "bonferroni"),
         ttest_p_adj  = p.adjust(ttest_p, method = "bonferroni"))

write.csv(stats_df, file.path(out_dir, "fraction_nuclear_stats.csv"),
          row.names = FALSE)
print(stats_df)

message("\nDone. Check '", qc_dir, "':\n",
        "  *_DAPIQC.png  -> red outlines should HUG the full nuclei (segmentation)\n",
        "  *_BGSUB.png   -> green signal should sit inside nuclei (bg subtraction)\n",
        "  *_QC.png      -> nuclei outlines on raw FITC")
