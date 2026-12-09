#!/usr/bin/env Rscript
# Cross-organism pooled-effect comparison.
#
# Reads per_study_effects/pooled_effects.tsv for both organisms and plots
# a two-panel figure (facet by organism) of pooled log odds ratios, with
# QC features on the y-axis and taxonomy level encoded by colour.

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(tidyr)
  library(ggplot2); library(forcats); library(scales); library(stringr)
})

PROJECT  <- "/space/grp/rschwartz/rschwartz/model_cell_correctness"
ORG_DIRS <- c(human = "homo_sapiens", mouse = "mus_musculus")
LEVEL_ORDER   <- c("subclass", "class", "family", "global")
FEATURE_ORDER <- c("ribo_outlier", "mito_outlier", "hb_outlier",
                   "counts_outlier", "genes_outlier", "umi_outlier",
                   "predicted_doublet")
LEVEL_COLORS  <- c(subclass = "#1f77b4",
                   class    = "#2ca02c",
                   family   = "#d62728",
                   global   = "#9467bd")

args <- commandArgs(trailingOnly = TRUE)
parse_arg <- function(name, default) {
  hit <- args[startsWith(args, paste0("--", name, "="))]
  if (length(hit)) sub(paste0("--", name, "="), "", hit) else default
}
census    <- parse_arg("census",    "2024-07-01")
method    <- parse_arg("method",    "scvi")
subsample <- parse_arg("subsample", "100")
cutoff    <- parse_arg("cutoff",    "0")
reference <- parse_arg("reference", "whole cortex")
outdir    <- parse_arg("outdir",    file.path(PROJECT, "figures"))
name      <- parse_arg("name",      "pooled_effects_human_vs_mouse")

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

pooled <- bind_rows(lapply(names(ORG_DIRS), function(org) {
  p <- file.path(PROJECT, census, ORG_DIRS[[org]], method,
                 sprintf("results_%s_cutoff_%s_reference_%s",
                         subsample, cutoff, reference),
                 "per_study_effects", "pooled_effects.tsv")
  if (!file.exists(p)) { message("WARNING: missing ", p); return(NULL) }
  read_tsv(p, show_col_types = FALSE) %>% mutate(organism = org)
}))

pooled <- pooled %>%
  mutate(
    feature  = factor(feature, levels = FEATURE_ORDER),
    level    = factor(level,   levels = LEVEL_ORDER),
    organism = factor(organism, levels = c("human", "mouse"))
  )

write_tsv(pooled, file.path(outdir, paste0(name, ".tsv")))

p <- ggplot(pooled,
            aes(x = estimate, y = fct_rev(feature),
                colour = level, group = level)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_errorbarh(aes(xmin = lo, xmax = hi),
                 height = 0,
                 position = position_dodge(width = 0.7),
                 linewidth = 0.7) +
  geom_point(size = 3,
             position = position_dodge(width = 0.7)) +
  facet_wrap(~ organism, nrow = 1) +
  scale_colour_manual(values = LEVEL_COLORS, name = "Level",
                      drop = FALSE) +
  labs(x = "Pooled log odds ratio (95% CI, random-effects)",
       y = NULL,
       title = "Per-study meta-analysis of QC predictors of correctness") +
  theme_bw(base_size = 13) +
  theme(strip.background = element_rect(fill = "grey90", colour = NA),
        strip.text = element_text(face = "bold", size = 14),
        panel.grid.minor = element_blank(),
        panel.grid.major.y = element_line(colour = "grey92"),
        axis.text.y = element_text(size = 12),
        legend.position = "top")

outpath <- file.path(outdir, paste0(name, ".png"))
ggsave(outpath, p, width = 11, height = 9, dpi = 300)
message("Wrote ", outpath)
