#!/usr/bin/env Rscript
# COMBINED grouped figure: ALL vectors from 9.30.26 + 10.5.26 + 10.8.26 files.
# EMBL style: codon labels drawn ABOVE each group of bars, no x tick labels,
#   y = "NeonGreen/mCherry", Dunnett-vs-WT stars + replicate dots, legend saved
#   separately. Background-corrected (each file subtracts its OWN paired
#   Untreated replicate). Codons ORDERED by normalized-mean TRMT2A KO effect.
#   Companion DELTA plots (KO - WT, normalized mean) for each KO condition.

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(multcomp); library(grid); library(tidyr)
})
select <- dplyr::select; filter <- dplyr::filter; rename_with <- dplyr::rename_with

# Convert T->U only in the anticodon portion (second hyphen-delimited field)
tRNA_T_to_U <- function(name) {
  parts <- strsplit(as.character(name), "-")[[1]]
  if (length(parts) >= 2) parts[2] <- gsub("T", "U", parts[2])
  paste(parts, collapse = "-")
}
tRNA_T_to_U_vec <- function(x) sapply(x, tRNA_T_to_U)

tRNA_T_to_U_vec <- function(x) sapply(x, tRNA_T_to_U)

# Modification change at position 54 for each codon vector
# (⁵ = \u2075, → = \u2192, Ψ = \u03a8)
mod54_map <- c(
  "Ile-TAT" = "m\u2075U54\u2192U54",
  "Arg-CCG" = "m\u2075U54\u2192\u03a854",
  "Arg-CCT" = "m\u2075U54\u2192\u03a854",
  "Gln-CTG" = "m\u2075U54\u2192\u03a854",
  "Gln-TTG" = "m\u2075U54\u2192\u03a854",
  "Pro-CGG" = "\u03a854\u2192\u03a854",
  "Ile-GAT" = "C54",
  "Glu-TTC" = "m\u2075U54\u2192U54",
  "Ile-AAT" = "m\u2075U54\u2192U54",
  "Leu-CAA" = "m\u2075U54\u2192U54"
)
mod54_label <- function(groups) {
  out <- unname(mod54_map[as.character(groups)])
  out[is.na(out)] <- ""
  out
}

## ---- I/O ----
file_930 <- "facs9.30.26.csv"
file_105 <- "facs10.5.26.csv"
file_108 <- "facs10.8.26.csv"
file_1023 <- "facs10.23.26.csv"
file_1026 <- "facs10.26.26.csv"
outdir   <- file.path("results", "combined_allvectors")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

read_auto <- function(path) {
  fl <- readLines(path, n = 1); sep <- if (grepl("\t", fl)) "\t" else ","
  read.csv(path, sep = sep, header = TRUE, check.names = FALSE, stringsAsFactors = FALSE)
}

chan <- c("mCherryMean","NeonGreenMean","mCherryGeoMean","NeonGreenGeoMean",
          "mCherryMedian","NeonGreenMedian")

## =====================================================================
## Parse 9.30 file (letter-code naming: A2_D14.fcs -> letter=cell type)
## =====================================================================
d930 <- read_auto(file_930)
colnames(d930) <- c("File","mCherryGeometricMean","mCherryMean","NeonGreenMean",
                    "mCherryMedian","NeonGreenMedian","NeonGreenGeometricMean")
s930 <- d930 %>% transmute(
  File, mCherryMean, NeonGreenMean,
  mCherryGeoMean   = mCherryGeometricMean,
  NeonGreenGeoMean = NeonGreenGeometricMean,
  mCherryMedian, NeonGreenMedian)
lab <- sub("\\.fcs$","",d930$File); second <- sub("^[^_]+_","",lab)
s930$cell_type <- sub("([A-Z]+)[0-9]+$","\\1",second)
s930$num       <- as.integer(sub("^[A-Z]+([0-9]+)$","\\1",second))
s930$group <- dplyr::case_when(
  s930$num %in% 1:3   ~ "mCherry",
  s930$num %in% 4:6   ~ "Ile-TAT",
  s930$num %in% 7:9   ~ "Arg-CCG",
  s930$num %in% 10:12 ~ "Ile-AAT",
  s930$num %in% 13:15 ~ "Glu-TTC",
  s930$num %in% 16:18 ~ "Scramble",
  s930$num %in% 19:21 ~ "Untreated",
  TRUE ~ NA_character_)
s930$rep_idx <- ((s930$num-1)%%3)+1
map930 <- c("A"="WT","B"="TRMT2A KO","C"="PUS10 KD","D"="TRMT2A KO PUS10 KD")
s930$condition <- map930[s930$cell_type]
s930$batch <- "9/30"

## =====================================================================
## Parse 10.5 file (A1_WT1.fcs -> WT,1). 1-3 is Arg-CCT.
## =====================================================================
d105 <- read_auto(file_105)
colnames(d105) <- c("File","mCherryMean","mCherryGeometricMean",
                    "NeonGreenMean","NeonGreenGeometricMean",
                    "NeonGreenMedian","mCherryMedian")
s105 <- d105 %>% transmute(
  File, mCherryMean, NeonGreenMean,
  mCherryGeoMean   = mCherryGeometricMean,
  NeonGreenGeoMean = NeonGreenGeometricMean,
  mCherryMedian, NeonGreenMedian)
lab2 <- sub("\\.fcs$","",d105$File); lab2 <- sub("^[A-H][0-9]+_","",lab2)
s105$num       <- as.integer(sub("^.*?([0-9]+)$","\\1",lab2))
s105$cell_type <- sub("[0-9]+$","",lab2)
s105$group <- dplyr::case_when(
  s105$num %in% 1:3   ~ "Arg-CCT",
  s105$num %in% 4:6   ~ "Pro-CGG",
  s105$num %in% 7:9   ~ "Leu-CAA",
  s105$num %in% 10:12 ~ "Untreated",
  s105$num %in% 13:15 ~ "mCherry",
  TRUE ~ NA_character_)
s105$rep_idx <- ((s105$num-1)%%3)+1
map105 <- c("WT"="WT","TRMT2AKO"="TRMT2A KO","PUS10KD"="PUS10 KD","TRMT2AKOPUS10KD"="TRMT2A KO PUS10 KD")
s105$condition <- map105[s105$cell_type]
s105$batch <- "10/5"

## =====================================================================
## Parse 10.8 file (A1_WT1.fcs -> WT,1). Mean + Median only (NO GeoMean).
## , 4-6 Ala-AGC, 7-9 Untreated, 10-12 mCherry.
## =====================================================================
d108 <- read_auto(file_108)
colnames(d108) <- c("File","mCherryMean","NeonGreenMean","mCherryMedian","NeonGreenMedian")
s108 <- d108 %>% transmute(
  File, mCherryMean, NeonGreenMean,
  mCherryGeoMean   = NA_real_,
  NeonGreenGeoMean = NA_real_,
  mCherryMedian, NeonGreenMedian)
lab3 <- sub("\\.fcs$","",d108$File); lab3 <- sub("^[A-H][0-9]+_","",lab3)
s108$num       <- as.integer(sub("^.*?([0-9]+)$","\\1",lab3))
s108$cell_type <- sub("[0-9]+$","",lab3)
s108$group <- dplyr::case_when(
  s108$num %in% 4:6   ~ "Ala-AGC",
  s108$num %in% 7:9   ~ "Untreated",
  s108$num %in% 10:12 ~ "mCherry",
  TRUE ~ NA_character_)
s108$rep_idx <- ((s108$num-1)%%3)+1
map108 <- c("WT"="WT","TRMT2AKO"="TRMT2A KO","PUS10KD"="PUS10 KD","TRMT2AKOPUS10KD"="TRMT2A KO PUS10 KD")
s108$condition <- map108[s108$cell_type]
s108$batch <- "10/8"

## =====================================================================
## Parse 10.23 file (A1_WT1.fcs -> WT,1). Mean + Median only (NO GeoMean).
## 1-3 Gln-CTG, 4-6 Glu-TTCtry2, 7-9 Untreated, 10-12 mCherry.
## =====================================================================
d1023 <- read_auto(file_1023)
colnames(d1023) <- c("File","mCherryMean","NeonGreenMean","mCherryMedian","NeonGreenMedian")
s1023 <- d1023 %>% transmute(
  File, mCherryMean, NeonGreenMean,
  mCherryGeoMean   = NA_real_,
  NeonGreenGeoMean = NA_real_,
  mCherryMedian, NeonGreenMedian)
lab4 <- sub("\\.fcs$","",d1023$File); lab4 <- sub("^[A-H][0-9]+_","",lab4)
s1023$num       <- as.integer(sub("^.*?([0-9]+)$","\\1",lab4))
s1023$cell_type <- sub("[0-9]+$","",lab4)
s1023$group <- dplyr::case_when(
  s1023$num %in% 1:3   ~ "Gln-CTG",
  s1023$num %in% 4:6   ~ "Glu-TTCtry2",
  s1023$num %in% 7:9   ~ "Untreated",
  s1023$num %in% 10:12 ~ "mCherry",
  TRUE ~ NA_character_)
s1023$rep_idx <- ((s1023$num-1)%%3)+1
map1023 <- c("WT"="WT","TRMT2AKO"="TRMT2A KO","PUS10KD"="PUS10 KD","TRMT2AKOPUS10KD"="TRMT2A KO PUS10 KD")
s1023$condition <- map1023[s1023$cell_type]
s1023$batch <- "10/23"

## =====================================================================
## Parse 10.26 file (A1_WT1.fcs -> WT,1). Mean + Median only (NO GeoMean).
## 1-3 Ile-GAT, 4-6 Gln-TTG, 7-9 Untreated, 10-12 mCherry.
## =====================================================================
d1026 <- read_auto(file_1026)
colnames(d1026) <- c("File","mCherryMean","NeonGreenMean","mCherryMedian","NeonGreenMedian")
s1026 <- d1026 %>% transmute(
  File, mCherryMean, NeonGreenMean,
  mCherryGeoMean   = NA_real_,
  NeonGreenGeoMean = NA_real_,
  mCherryMedian, NeonGreenMedian)
lab5 <- sub("\\.fcs$","",d1026$File); lab5 <- sub("^[A-H][0-9]+_","",lab5)
s1026$num       <- as.integer(sub("^.*?([0-9]+)$","\\1",lab5))
s1026$cell_type <- sub("[0-9]+$","",lab5)
s1026$group <- dplyr::case_when(
  s1026$num %in% 1:3   ~ "Ile-GAT",
  s1026$num %in% 4:6   ~ "Gln-TTG",
  s1026$num %in% 7:9   ~ "Untreated",
  s1026$num %in% 10:12 ~ "mCherry",
  TRUE ~ NA_character_)
s1026$rep_idx <- ((s1026$num-1)%%3)+1
map1026 <- c("WT"="WT","TRMT2AKO"="TRMT2A KO","PUS10KD"="PUS10 KD","TRMT2AKOPUS10KD"="TRMT2A KO PUS10 KD")
s1026$condition <- map1026[s1026$cell_type]
s1026$batch <- "10/26"

## ---- combine ----
keep <- c("File", chan, "cell_type","num","group","rep_idx","condition","batch")
combined <- bind_rows(s930  %>% select(all_of(keep)),
                      s105  %>% select(all_of(keep)),
                      s108  %>% select(all_of(keep)),
                      s1023 %>% select(all_of(keep)),
                      s1026 %>% select(all_of(keep)))

if (any(is.na(combined$condition))) warning("Unrecognized cell type in one of the files.")
if (any(is.na(combined$group)))     warning("Sample number outside expected range in one of the files.")

cat("\n-- Replicate counts (batch x condition x group) --\n")
print(as.data.frame(combined %>% count(batch, condition, group) %>% arrange(batch, group, condition)))

## ---- Background correction (paired Untreated: batch x cell_type x rep_idx) ----
untr <- combined %>% filter(group=="Untreated") %>%
  select(batch, cell_type, rep_idx, all_of(chan)) %>%
  rename_with(~ paste0(.x,"_bg"), all_of(chan))
comb_bg <- combined %>% filter(group!="Untreated") %>%
  left_join(untr, by=c("batch","cell_type","rep_idx"))
for (cc in chan) comb_bg[[cc]] <- comb_bg[[cc]] - comb_bg[[paste0(cc,"_bg")]]
comb_bg <- comb_bg %>% select(-ends_with("_bg"))

## ---- factor levels ----
cond_levels <- c("WT","TRMT2A KO","PUS10 KD","TRMT2A KO PUS10 KD")
# ALL test vectors (initial order; re-ordered below by normalized TRMT2A KO effect)
panel_groups <- c("Scramble", "Ile-GAT", "Ile-TAT", "Arg-CCG", "Arg-CCT", "Gln-CTG", "Gln-TTG", "Pro-CGG","Ile-AAT","Glu-TTC", "Leu-CAA")
comb_bg$condition <- factor(comb_bg$condition, levels = cond_levels)

## ---- fixed codon order: normalized-mean (TRMT2A KO / WT) effect, large -> small ----
ord_ref <- comb_bg %>% filter(group %in% panel_groups) %>%
  mutate(ratio = NeonGreenMean / mCherryMean) %>%
  filter(is.finite(ratio) & mCherryMean > 0) %>%
  group_by(group) %>%
  mutate(wtm = mean(ratio[condition=="WT"], na.rm=TRUE),
         ratio = ratio / wtm) %>%            # normalize: WT = 1
  group_by(group, condition) %>%
  summarise(m = mean(ratio, na.rm=TRUE), .groups="drop") %>%
  tidyr::pivot_wider(names_from=condition, values_from=m) %>%
  mutate(effect = `TRMT2A KO` - 1) %>%        # deviation from WT
  arrange(desc(effect))


cat("\n-- Codon order by normalized TRMT2A KO effect --\n")
print(ord_ref %>% select(group, WT, `TRMT2A KO`, effect))

## ---- Colors / helpers ----
fill_vals <- c("WT"="blue","TRMT2A KO"="red","PUS10 KD"="#E69F00","TRMT2A KO PUS10 KD"="#009E73")
dodge_w <- 0.8
star <- function(p) dplyr::case_when(is.na(p)~"",p<0.001~"***",p<0.01~"**",p<0.05~"*",TRUE~"ns")

## ---- Standalone legend ----
save_legend <- function() {
  leg_df <- data.frame(condition=factor(cond_levels,levels=cond_levels),
                       x=seq_along(cond_levels), y=1)
  gl <- ggplot(leg_df, aes(x=x,y=y,fill=condition)) + geom_col() +
    scale_fill_manual(values=fill_vals,
      guide = guide_legend(keyheight=unit(1,"lines"),
                           keywidth=unit(1,"lines"), byrow=TRUE)) +
    labs(fill=NULL) +
    theme_classic(base_size=18) +
    theme(legend.text=element_text(size=14),
          legend.key.size=unit(1,"lines"),
          legend.key.height=unit(1,"lines"))
  g <- ggplotGrob(gl); leg <- g$grobs[[which(sapply(g$grobs,function(x)x$name)=="guide-box")]]
  pdf(file.path(outdir,"legend.pdf"),width=3,height=2.2); grid::grid.newpage(); grid::grid.draw(leg); dev.off()
  png(file.path(outdir,"legend.png"),width=3,height=2.2,units="in",res=300); grid::grid.newpage(); grid::grid.draw(leg); dev.off()
}

## =====================================================================
## ONE combined grouped plot with ALL codons on the x-axis.
## Codon labels drawn ABOVE each group of bars (EMBL style).
## =====================================================================
make_combined_grouped <- function(num_col, den_col, metric_tag, normalize) {
  norm_tag <- if (normalize) "norm" else "raw"
  ylab_txt <- "NeonGreen/mCherry"
  tag <- paste0(metric_tag, "_", norm_tag)

  d <- comb_bg %>% filter(group %in% panel_groups) %>%
    mutate(ratio = .data[[num_col]] / .data[[den_col]]) %>%
    filter(!is.na(ratio) & is.finite(ratio) & .data[[den_col]] > 0) %>%
    droplevels()
  if (nrow(d)==0) { warning(sprintf("[%s] no data.", tag)); return(invisible()) }

  # keep only codons still present after filtering, preserve fixed order
  present <- panel_groups[panel_groups %in% unique(d$group)]
  d$group <- factor(d$group, levels = present)

  # normalize each codon to its own WT mean (WT = 1)
  if (normalize) {
    d <- d %>% group_by(group) %>%
      mutate(wtm = mean(ratio[condition=="WT"], na.rm=TRUE), ratio = ratio/wtm) %>%
      ungroup() %>% filter(is.finite(ratio)) %>% droplevels()
    present <- present[present %in% levels(d$group)]
    d$group <- factor(d$group, levels = present)
  }

  d$condition <- factor(d$condition, levels = cond_levels)

  pooled <- d %>% group_by(group, condition) %>%
    summarise(mean_ratio=mean(ratio), se_ratio=sd(ratio)/sqrt(dplyr::n()),
              n=dplyr::n(), .groups="drop")

present_conds <- levels(droplevels(pooled$condition))
  n_cond <- length(present_conds)
  loc_bar_offset <- function(cond)
    (match(cond, present_conds) - (n_cond+1)/2) * (dodge_w/n_cond)

  # Dunnett vs WT within each codon
  stat_list <- list()
  for (g in present) {
    sub <- d %>% filter(group==g) %>% droplevels()
    if (nlevels(sub$condition) < 2 || !("WT" %in% levels(sub$condition))) next
    sub$condition <- relevel(sub$condition, ref="WT")
    dn <- summary(glht(aov(ratio~condition, data=sub), linfct=mcp(condition="Dunnett")))
    stat_list[[g]] <- data.frame(group=g, comparison=names(dn$test$coefficients),
                                 p=as.numeric(dn$test$pvalues), stringsAsFactors=FALSE)
  }
  stats_df <- dplyr::bind_rows(stat_list)
  if (nrow(stats_df)>0) stats_df$sig <- star(stats_df$p)

  # shared y range across all codons
  yhi <- max(c(pooled$mean_ratio+pooled$se_ratio, d$ratio), na.rm=TRUE)
  ylo <- min(c(pooled$mean_ratio-pooled$se_ratio, d$ratio, 0), na.rm=TRUE)
  pad <- (yhi-ylo)*0.20; ymax <- yhi+pad; ymin <- if (ylo<0) ylo-pad*0.25 else 0

  # star spacing scaled to plot range for consistent offsets
  star_pad <- (ymax - ymin) * 0.02
  annot <- data.frame()
  if (nrow(stats_df)>0)
    annot <- stats_df %>% mutate(cond=sub(" - WT$","",comparison)) %>%
      filter(sig!="" & sig!="ns") %>%
      left_join(pooled, by=c("group","cond"="condition")) %>%
      mutate(x = as.numeric(factor(group, levels=present)) + loc_bar_offset(cond),
             y = mean_ratio + se_ratio + star_pad)

p <- ggplot(pooled, aes(x=group, y=mean_ratio, fill=condition)) +
    geom_bar(stat="identity", position=position_dodge(width=dodge_w),
             width=0.7, color="black", linewidth=0.3) +
    geom_errorbar(aes(ymin=mean_ratio-se_ratio, ymax=mean_ratio+se_ratio),
                  position=position_dodge(width=dodge_w), width=0.2, linewidth=0.3) +
    geom_point(data=d, aes(x=group, y=ratio, colour=condition),
               position=position_jitterdodge(jitter.width=0.12, dodge.width=dodge_w, seed=1),
               inherit.aes=FALSE, shape=16, size=1.5, alpha=0.9, show.legend=FALSE) +
    scale_fill_manual(values=fill_vals) +
    scale_colour_manual(values=setNames(rep("black", length(cond_levels)), cond_levels),
                        guide="none") +
scale_y_continuous(expand=expansion(mult=c(0,0.04))) +
    coord_cartesian(ylim=c(0, ymax), clip="off") +
    labs(title=NULL, x=NULL, y=ylab_txt, fill=NULL) +
    theme_classic(base_size=18) +
    theme(axis.text.x=element_blank(),
          axis.ticks.x=element_blank(),
          axis.text.y=element_text(size=18, color="black"),
          axis.title.y=element_text(size=24),
          legend.position="none",
          plot.margin=margin(5.5, 5.5, 34, 5.5),
          panel.grid.major.y=element_line(color="gray20", linewidth=0.1))
  if (ymin < 0) p <- p + geom_hline(yintercept=0, linewidth=0.3)
  if (normalize) p <- p + geom_hline(yintercept=1, linetype="dashed", linewidth=0.3, color="gray40")
  if (nrow(annot) > 0)
    p <- p + geom_text(data=annot, aes(x=x, y=y, label=sig),
                       inherit.aes=FALSE, vjust=0, size=7, fontface="bold")

  # codon labels above each group of bars (T->U in anticodon)
  codon_lab <- data.frame(group=factor(present, levels=present),
                          x=seq_along(present), y=ymax*0.98,
                          label=tRNA_T_to_U_vec(present))
p <- p + geom_text(data=codon_lab, aes(x=x, y=y, label=label),
                     inherit.aes=FALSE, fontface="bold", size=6, vjust=1, angle=0)

  # modification change at 54 under each group of bars (below the axis)
  mod_lab <- data.frame(group=factor(present, levels=present),
                        x=seq_along(present),
                        label=mod54_label(present))
  p <- p + geom_text(data=mod_lab, aes(x=x, y=-ymax*0.04, label=label),
                     inherit.aes=FALSE, size=6, vjust=1, angle=0)

  width_in <- max(8, 1.4 * length(present) + 2)
  ggsave(file.path(outdir, paste0("combined_allvectors_",tag,".pdf")), p, width=width_in, height=6)
  ggsave(file.path(outdir, paste0("combined_allvectors_",tag,".png")), p, width=width_in, height=6, dpi=300)
  if (nrow(stats_df)>0)
    write.csv(stats_df, file.path(outdir, paste0("stats_combined_allvectors_",tag,".csv")), row.names=FALSE)

  cat("\n== combined all-vectors [", tag, "] (codons: ",
      paste(present, collapse=", "), ") ==\n", sep="")
  if (nrow(stats_df)>0) print(stats_df)
  invisible(p)
}

## =====================================================================
## DELTA plot: normalized-mean (effect_cond - WT) per codon.
## WT normalized to 1, so delta = effect_cond_norm - 1 (deviation from WT).
## Bars = mean delta, error bars = SE of normalized effect_cond reps,
## stars = Dunnett effect_cond vs WT. Codons ordered by panel_groups.
## =====================================================================
make_delta_plot <- function(effect_cond) {
  num_col <- "NeonGreenMean"; den_col <- "mCherryMean"; tag <- "mean_norm"
  cond_fn <- gsub("[^A-Za-z0-9]+","_", effect_cond)   # safe filename
  bar_col <- fill_vals[[effect_cond]]

  d <- comb_bg %>% filter(group %in% panel_groups) %>%
    mutate(ratio = .data[[num_col]] / .data[[den_col]]) %>%
    filter(is.finite(ratio) & .data[[den_col]] > 0) %>%
    group_by(group) %>%
    mutate(wtm = mean(ratio[condition=="WT"], na.rm=TRUE),
           ratio = ratio / wtm) %>%          # normalize per codon, WT = 1
    ungroup() %>% filter(is.finite(ratio)) %>% droplevels()
  if (nrow(d)==0) { warning("delta: no data."); return(invisible()) }

  # keep effect_cond reps only for the delta (effect vs WT)
  kk <- d %>% filter(condition==effect_cond)
  if (nrow(kk)==0) { warning(sprintf("delta: no %s data.", effect_cond)); return(invisible()) }
  delta <- kk %>% group_by(group) %>%
    summarise(delta = mean(ratio, na.rm=TRUE) - 1,                 # deviation from WT
              se    = sd(ratio, na.rm=TRUE)/sqrt(dplyr::n()),
              n     = dplyr::n(), .groups="drop")

  # keep only codons present, in the fixed effect order
  present <- panel_groups[panel_groups %in% delta$group]
  delta$group <- factor(delta$group, levels = present)
  kk$group    <- factor(kk$group,    levels = present)

  # Dunnett effect_cond vs WT per codon
  sig_df <- data.frame()
  for (g in present) {
    sub <- d %>% filter(group==g) %>% droplevels()
    if (nlevels(sub$condition) < 2 || !("WT" %in% levels(sub$condition))) next
    if (!(effect_cond %in% levels(sub$condition))) next
    sub$condition <- relevel(sub$condition, ref="WT")
    dn <- summary(glht(aov(ratio~condition, data=sub), linfct=mcp(condition="Dunnett")))
    co <- names(dn$test$coefficients)
    i  <- which(sub("^(.*) - WT$","\\1", co) == effect_cond)
    if (length(i)==1)
      sig_df <- rbind(sig_df, data.frame(group=g, p=as.numeric(dn$test$pvalues)[i]))
  }
  if (nrow(sig_df)>0) {
    sig_df$sig   <- star(sig_df$p)
    sig_df$group <- factor(sig_df$group, levels=present)
  }

  annot <- data.frame()
  if (nrow(sig_df)>0)
    annot <- sig_df %>% filter(sig!="" & sig!="ns") %>%
      left_join(delta, by="group") %>%
      mutate(y = delta + sign(delta)*se + sign(delta)*0.02)

  yhi <- max(c(delta$delta + delta$se, kk$ratio - 1), na.rm=TRUE)
  ylo <- min(c(delta$delta - delta$se, kk$ratio - 1, 0), na.rm=TRUE)
  pad <- (yhi-ylo)*0.20

  p <- ggplot(delta, aes(x=group, y=delta)) +
    geom_bar(stat="identity", width=0.65, fill=bar_col, color="black", linewidth=0.3) +
    geom_errorbar(aes(ymin=delta-se, ymax=delta+se), width=0.2, linewidth=0.3) +
    geom_point(data=kk, aes(x=group, y=ratio-1),
               position=position_jitter(width=0.1, seed=1),
               inherit.aes=FALSE, shape=21, fill="black", color="black",
               size=1.5, stroke=0.3, alpha=0.9) +
    geom_hline(yintercept=0, linewidth=0.3) +
    scale_y_continuous(expand=expansion(mult=c(0.04,0.04))) +
    scale_x_discrete(labels = tRNA_T_to_U_vec) +
    coord_cartesian(ylim=c(ylo-pad*0.25, yhi+pad)) +
    labs(title=NULL, x=NULL,
         y=paste0(effect_cond, " - WT")) +
    theme_classic(base_size=18) +
    theme(axis.text.x=element_text(size=16, color="black", angle=45, hjust=1),
          axis.text.y=element_text(size=18, color="black"),
          axis.title.y=element_text(size=22),
          panel.grid.major.y=element_line(color="gray20", linewidth=0.1))
  if (nrow(annot)>0)
    p <- p + geom_text(data=annot, aes(x=group, y=y, label=sig),
                       inherit.aes=FALSE,
                       vjust=ifelse(annot$delta>=0, -0.1, 1.1),
                       size=7, fontface="bold")

  width_in <- max(7, 1.0 * length(present) + 2)
  ggsave(file.path(outdir, paste0("delta_",cond_fn,"_vs_WT_",tag,".pdf")), p, width=width_in, height=5.5)
  ggsave(file.path(outdir, paste0("delta_",cond_fn,"_vs_WT_",tag,".png")), p, width=width_in, height=5.5, dpi=300)
  write.csv(delta %>% left_join(sig_df, by="group"),
            file.path(outdir, paste0("delta_",cond_fn,"_vs_WT_",tag,".csv")), row.names=FALSE)

  cat("\n== delta ", effect_cond, " - WT (normalized mean), ordered ==\n", sep="")
  print(delta)
  invisible(p)
}

## =====================================================================
## DELTA plot vs a single-KO BASELINE (not WT).
## Normalizes each codon to `baseline_cond` mean (baseline = 1), then
## delta = effect_cond_norm - 1 (additional effect on top of baseline).
## Stats: two-sample t-test (effect_cond vs baseline_cond) per codon.
## =====================================================================
make_delta_vs_baseline <- function(effect_cond, baseline_cond) {
  num_col <- "NeonGreenMean"; den_col <- "mCherryMean"; tag <- "mean_norm"
  eff_fn  <- gsub("[^A-Za-z0-9]+","_", effect_cond)
  base_fn <- gsub("[^A-Za-z0-9]+","_", baseline_cond)
  bar_col <- fill_vals[[effect_cond]]

  d <- comb_bg %>% filter(group %in% panel_groups) %>%
    mutate(ratio = .data[[num_col]] / .data[[den_col]]) %>%
    filter(is.finite(ratio) & .data[[den_col]] > 0) %>%
    filter(condition %in% c(effect_cond, baseline_cond)) %>%
    group_by(group) %>%
    mutate(basem = mean(ratio[condition==baseline_cond], na.rm=TRUE),
           ratio = ratio / basem) %>%          # normalize per codon, baseline = 1
    ungroup() %>% filter(is.finite(ratio)) %>% droplevels()
  if (nrow(d)==0) { warning("delta-vs-baseline: no data."); return(invisible()) }

  kk <- d %>% filter(condition==effect_cond)
  if (nrow(kk)==0) { warning(sprintf("delta-vs-baseline: no %s data.", effect_cond)); return(invisible()) }
  delta <- kk %>% group_by(group) %>%
    summarise(delta = mean(ratio, na.rm=TRUE) - 1,                 # deviation from baseline
              se    = sd(ratio, na.rm=TRUE)/sqrt(dplyr::n()),
              n     = dplyr::n(), .groups="drop")

  # keep only codons present, in the fixed codon order
  present <- panel_groups[panel_groups %in% delta$group]
  delta$group <- factor(delta$group, levels = present)
  kk$group    <- factor(kk$group,    levels = present)

  # two-sample t-test (effect_cond vs baseline_cond) per codon
  sig_df <- data.frame()
  for (g in present) {
    sub <- d %>% filter(group==g)
    xe <- sub$ratio[sub$condition==effect_cond]
    xb <- sub$ratio[sub$condition==baseline_cond]
    if (length(xe) >= 2 && length(xb) >= 2) {
      pv <- tryCatch(t.test(xe, xb)$p.value, error=function(e) NA_real_)
      sig_df <- rbind(sig_df, data.frame(group=g, p=pv))
    }
  }
  if (nrow(sig_df)>0) {
    sig_df$sig   <- star(sig_df$p)
    sig_df$group <- factor(sig_df$group, levels=present)
  }

  annot <- data.frame()
  if (nrow(sig_df)>0)
    annot <- sig_df %>% filter(sig!="" & sig!="ns") %>%
      left_join(delta, by="group") %>%
      mutate(y = delta + sign(delta)*se + sign(delta)*0.02)

  yhi <- max(c(delta$delta + delta$se, kk$ratio - 1), na.rm=TRUE)
  ylo <- min(c(delta$delta - delta$se, kk$ratio - 1, 0), na.rm=TRUE)
  pad <- (yhi-ylo)*0.20

  p <- ggplot(delta, aes(x=group, y=delta)) +
    geom_bar(stat="identity", width=0.65, fill=bar_col, color="black", linewidth=0.3) +
    geom_errorbar(aes(ymin=delta-se, ymax=delta+se), width=0.2, linewidth=0.3) +
    geom_point(data=kk, aes(x=group, y=ratio-1),
               position=position_jitter(width=0.1, seed=1),
               inherit.aes=FALSE, shape=21, fill="black", color="black",
               size=1.5, stroke=0.3, alpha=0.9) +
    geom_hline(yintercept=0, linewidth=0.3) +
    scale_y_continuous(expand=expansion(mult=c(0.04,0.04))) +
    scale_x_discrete(labels = tRNA_T_to_U_vec) +
    coord_cartesian(ylim=c(ylo-pad*0.25, yhi+pad)) +
    labs(title=NULL, x=NULL,
         y=paste0(effect_cond, " - ", baseline_cond,
                  "\n(normalized to ", baseline_cond, ")")) +
    theme_classic(base_size=18) +
    theme(axis.text.x=element_text(size=16, color="black", angle=45, hjust=1),
          axis.text.y=element_text(size=18, color="black"),
          axis.title.y=element_text(size=20),
          panel.grid.major.y=element_line(color="gray20", linewidth=0.1))
  if (nrow(annot)>0)
    p <- p + geom_text(data=annot, aes(x=group, y=y, label=sig),
                       inherit.aes=FALSE,
                       vjust=ifelse(annot$delta>=0, -0.1, 1.1),
                       size=7, fontface="bold")

  width_in <- max(7, 1.0 * length(present) + 2)
  fn <- paste0("delta_",eff_fn,"_vs_",base_fn,"_norm_",base_fn,"_",tag)
  ggsave(file.path(outdir, paste0(fn,".pdf")), p, width=width_in, height=5.5)
  ggsave(file.path(outdir, paste0(fn,".png")), p, width=width_in, height=5.5, dpi=300)
  write.csv(delta %>% left_join(sig_df, by="group"),
            file.path(outdir, paste0(fn,".csv")), row.names=FALSE)

  cat("\n== delta ", effect_cond, " - ", baseline_cond,
      " (normalized to ", baseline_cond, ") ==\n", sep="")
  print(delta)
  invisible(p)
}

## =====================================================================
## SUBSET versions (fixed codon order, same styling as the full plots).
## Written to a "subset/" subfolder so filenames don't collide.
## =====================================================================
subset_groups <- c("Scramble", "Ile-GAT","Ile-TAT","Arg-CCG", "Gln-CTG", "Gln-TTG")

run_subset <- function(expr, groups = subset_groups) {
  old_panels <- panel_groups
  old_outdir <- outdir
  old_comb   <- comb_bg
  panel_groups <<- groups
  outdir <<- file.path(old_outdir, "subset")
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  on.exit({ panel_groups <<- old_panels; outdir <<- old_outdir; comb_bg <<- old_comb }, add = TRUE)
  force(expr)
}

make_single_codon_plot <- function(codon,
                                    conds = c("WT","TRMT2A KO","PUS10 KD"),
                                    num_col = "NeonGreenMean",
                                    den_col = "mCherryMean") {
  cod_fn <- gsub("[^A-Za-z0-9]+","_", codon)

  d <- comb_bg %>% filter(group == codon, condition %in% conds) %>%
    mutate(ratio = .data[[num_col]] / .data[[den_col]]) %>%
    filter(is.finite(ratio) & .data[[den_col]] > 0) %>%
    droplevels()
  if (nrow(d) == 0) { warning(sprintf("single-codon: no data for %s.", codon)); return(invisible()) }

  # normalize to WT mean (WT = 1)
  wtm <- mean(d$ratio[d$condition == "WT"], na.rm = TRUE)
  d$ratio <- d$ratio / wtm
  d <- d %>% filter(is.finite(ratio)) %>% droplevels()

  d$condition <- factor(d$condition, levels = conds[conds %in% unique(d$condition)])
  d$group     <- factor(codon, levels = codon)

  pooled <- d %>% group_by(group, condition) %>%
    summarise(mean_ratio = mean(ratio), se_ratio = sd(ratio)/sqrt(dplyr::n()),
              n = dplyr::n(), .groups = "drop")

  present_conds <- levels(droplevels(pooled$condition))
  n_cond <- length(present_conds)
  loc_bar_offset <- function(cond)
    (match(cond, present_conds) - (n_cond+1)/2) * (dodge_w/n_cond)

  # Dunnett vs WT
  stats_df <- data.frame()
  if (nlevels(d$condition) >= 2 && "WT" %in% levels(d$condition)) {
    sub <- d; sub$condition <- relevel(sub$condition, ref = "WT")
    dn <- summary(glht(aov(ratio ~ condition, data = sub), linfct = mcp(condition = "Dunnett")))
    stats_df <- data.frame(comparison = names(dn$test$coefficients),
                           p = as.numeric(dn$test$pvalues),
                           stringsAsFactors = FALSE)
    stats_df$sig  <- star(stats_df$p)
    stats_df$cond <- sub(" - WT$", "", stats_df$comparison)
  }

  yhi <- max(c(pooled$mean_ratio + pooled$se_ratio, d$ratio), na.rm = TRUE)
  pad <- yhi * 0.20; ymax <- yhi + pad
  star_pad <- ymax * 0.02

  annot <- data.frame()
  if (nrow(stats_df) > 0)
    annot <- stats_df %>% filter(sig != "" & sig != "ns") %>%
      left_join(pooled, by = c("cond" = "condition")) %>%
      mutate(x = 1 + loc_bar_offset(cond),
             y = mean_ratio + se_ratio + star_pad)

  p <- ggplot(pooled, aes(x = group, y = mean_ratio, fill = condition)) +
    geom_bar(stat = "identity", position = position_dodge(width = dodge_w),
             width = 0.7, color = "black", linewidth = 0.3) +
    geom_errorbar(aes(ymin = mean_ratio - se_ratio, ymax = mean_ratio + se_ratio),
                  position = position_dodge(width = dodge_w), width = 0.2, linewidth = 0.3) +
    geom_point(data = d, aes(x = group, y = ratio, colour = condition),
               position = position_jitterdodge(jitter.width = 0.12, dodge.width = dodge_w, seed = 1),
               inherit.aes = FALSE, shape = 16, size = 1.5, alpha = 0.9, show.legend = FALSE) +
    scale_fill_manual(values = fill_vals) +
    scale_colour_manual(values = setNames(rep("black", length(cond_levels)), cond_levels),
                        guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0, 0.04))) +
    coord_cartesian(ylim = c(0, ymax), clip = "off") +
    labs(title = NULL, x = NULL, y = "NeonGreen/mCherry", fill = NULL) +
    theme_classic(base_size = 18) +
    theme(axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          axis.text.y = element_text(size = 18, color = "black"),
          axis.title.y = element_text(size = 24),
          legend.position = "none",
          plot.margin = margin(5.5, 5.5, 34, 5.5),
          panel.grid.major.y = element_line(color = "gray20", linewidth = 0.1)) +
    geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3, color = "gray40")
  if (nrow(annot) > 0)
    p <- p + geom_text(data = annot, aes(x = x, y = y, label = sig),
                       inherit.aes = FALSE, vjust = 0, size = 7, fontface = "bold")

  # codon label above the bars (T->U in anticodon)
  codon_lab <- data.frame(group = factor(codon, levels = codon), x = 1,
                          y = ymax * 0.98, label = tRNA_T_to_U(codon))
  p <- p + geom_text(data = codon_lab, aes(x = x, y = y, label = label),
                     inherit.aes = FALSE, fontface = "bold", size = 6, vjust = 1)

  # modification change at 54 below the bars
  mod_lab <- data.frame(group = factor(codon, levels = codon), x = 1,
                        label = mod54_label(codon))
  p <- p + geom_text(data = mod_lab, aes(x = x, y = -ymax*0.04, label = label),
                     inherit.aes = FALSE, size = 6, vjust = 1)

  ggsave(file.path(outdir, paste0("single_", cod_fn, "_norm.pdf")), p, width = 4.5, height = 6)
  ggsave(file.path(outdir, paste0("single_", cod_fn, "_norm.png")), p, width = 4.5, height = 6, dpi = 300)
  if (nrow(stats_df) > 0)
    write.csv(stats_df, file.path(outdir, paste0("stats_single_", cod_fn, "_norm.csv")), row.names = FALSE)

  cat("\n== single-codon ", tRNA_T_to_U(codon), " (WT/KO/PUS10 KD, normalized) ==\n", sep = "")
  if (nrow(stats_df) > 0) print(stats_df)
  invisible(p)
}

## ---- SUBSET plots (mean only, same style, fixed order) ----
run_subset({
  # grouped bar plot WITHOUT the double KO
local({
    old_comb <- comb_bg
    comb_bg <<- comb_bg %>% filter(condition != "TRMT2A KO PUS10 KD") %>% droplevels()
    comb_bg$condition <<- factor(comb_bg$condition,
                                 levels = setdiff(cond_levels, "TRMT2A KO PUS10 KD"))
    make_combined_grouped("NeonGreenMean", "mCherryMean", "mean", normalize=TRUE)
    comb_bg <<- old_comb
  })

  # delta plots still use all conditions as before
  make_delta_plot("TRMT2A KO")
  make_delta_plot("PUS10 KD")
  make_delta_plot("TRMT2A KO PUS10 KD")
  make_delta_vs_baseline("TRMT2A KO PUS10 KD", "TRMT2A KO")
  make_delta_vs_baseline("TRMT2A KO PUS10 KD", "PUS10 KD")
})

## ---- SECOND SUBSET: Scramble, Ile-GAT, Ile-TAT, Arg-CCG; WT/KO/PUS10 KD only ----
subset2_groups <- c("Scramble", "Ile-GAT", "Ile-TAT", "Arg-CCG")

run_subset({
  local({
    old_comb <- comb_bg
    comb_bg <<- comb_bg %>% filter(condition != "TRMT2A KO PUS10 KD") %>% droplevels()
    comb_bg$condition <<- factor(comb_bg$condition,
                                 levels = setdiff(cond_levels, "TRMT2A KO PUS10 KD"))
    outdir <<- file.path(outdir, "subset2")
    dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

    make_combined_grouped("NeonGreenMean", "mCherryMean", "mean", normalize=TRUE)
    make_delta_plot("TRMT2A KO")
    make_delta_plot("PUS10 KD")

    comb_bg <<- old_comb
  })
}, groups = subset2_groups)
cat("\nSecond subset plots saved.\n")
cat("\nSubset plots saved to:", file.path(outdir, "subset"), "\n")

## ---- Execute ----
save_legend()
# Single-codon focus: Gln-CUG across WT, TRMT2A KO, PUS10 KD
make_single_codon_plot("Gln-CTG", conds = c("WT", "TRMT2A KO", "PUS10 KD"))

# PRIMARY FOCUS: normalized mean combined + delta plots
make_combined_grouped("NeonGreenMean", "mCherryMean", "mean", normalize=TRUE)
make_delta_plot("TRMT2A KO")
make_delta_plot("PUS10 KD")
make_delta_plot("TRMT2A KO PUS10 KD")
# Epistasis deltas: double KO relative to each single-KO baseline
make_delta_vs_baseline("TRMT2A KO PUS10 KD", "TRMT2A KO")   # normalized to TRMT2A KO
make_delta_vs_baseline("TRMT2A KO PUS10 KD", "PUS10 KD")    # normalized to PUS10 KD

# Other metrics (optional, same fixed codon order)
make_combined_grouped("NeonGreenMean",    "mCherryMean",    "mean",    normalize=FALSE)
make_combined_grouped("NeonGreenGeoMean", "mCherryGeoMean", "geomean", normalize=TRUE)
make_combined_grouped("NeonGreenGeoMean", "mCherryGeoMean", "geomean", normalize=FALSE)
make_combined_grouped("NeonGreenMedian",  "mCherryMedian",  "median",  normalize=TRUE)
make_combined_grouped("NeonGreenMedian",  "mCherryMedian",  "median",  normalize=FALSE)

cat("\nAll combined all-vector plots + delta plots + legend saved to:", outdir, "\n")
