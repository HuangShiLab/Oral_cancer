#!/usr/bin/env Rscript
# Richness, Shannon and Simpson indices by group and time point.
# Run independently with Rscript Scripts/Figure_S2.R
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
# RStudio: set the working directory to Scripts and run the file.
# Also support source() and Rscript from outside Scripts.
script_dir <- if (file.exists("common.R") && dir.exists("../Data")) {
  getwd()
} else {
  path <- if (sys.nframe() > 0L && !is.null(sys.frame(1)$ofile)) sys.frame(1)$ofile else
    sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  dirname(normalizePath(path, mustWork = TRUE))
}
root <- dirname(script_dir)
data_dir <- file.path(root, "Data")
source(file.path(script_dir, "common.R"), local = TRUE)
output_dir <- file.path(root, "Results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output <- file.path(output_dir, "Figure_S2.pdf")

COL_TYPE <- c(OPMD = "#0072B2", OSCC = "#D55E00")
theme_fig <- theme_classic(base_size = 7) +
  theme(axis.line = element_line(linewidth = 0.3, colour = "black"), axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        axis.ticks.length = unit(1.1, "mm"), axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 7.5),
        legend.title = element_text(size = 7), legend.text = element_text(size = 6.5), legend.key.size = unit(3.4, "mm"), legend.background = element_blank(),
        plot.title = element_text(size = 7.5, face = "bold", hjust = 0), plot.margin = margin(5.5, 2, 2, 2, "mm"),
        plot.tag = element_text(size = 10, face = "bold"), plot.tag.position = c(0, 1), plot.background = element_blank())

GROUP_LABELS <- c("OPMD-OPMD" = "OPMD\u2013OPMD", "OPMD-OSCC" = "OPMD\u2013OSCC")
meta <- load_metadata()
X <- load_profiles(meta)$X
div <- cbind(meta, diversity_indices(X))
div$biopsy <- rownames(meta)
div$x <- match(paste(div$patient_group, div$timepoint), CATEGORY_LEVELS)
div$patient_group <- factor(div$patient_group, levels = names(GROUP_LABELS), labels = GROUP_LABELS)
div$biopsy_type <- factor(div$biopsy_type, levels = c("OPMD", "OSCC"))
stopifnot(!anyNA(div), !anyDuplicated(div$biopsy), identical(as.integer(table(div$x)), c(30L, 35L, 17L, 29L, 24L)))

# Box plots of one diversity index by patient group and time point. The five categories share one axis with equal spacing:
# a facet is as wide as its axis range, so the margins around the categories (set with geom_blank) are chosen so that both
# groups have the same scale; the margin between the groups is wider so that they are told apart.
boxplot_diversity <- function(d, yvar, ylab, with_n = TRUE) {
  n_cat <- table(factor(d$x, levels = seq_along(CATEGORY_LEVELS)))
  x_labs <- sprintf("%s\n(n = %d)", sub(".* ", "", CATEGORY_LEVELS), as.integer(n_cat))
  pads <- rbind(c(left = 0.5, right = 0.9), c(left = 0.9, right = 0.5)); rownames(pads) <- unname(GROUP_LABELS)
  gk <- as.character(d$patient_group)
  d$xmin <- unname(ave(d$x, gk, FUN = min) - pads[gk, "left"]); d$xmax <- unname(ave(d$x, gk, FUN = max) + pads[gk, "right"])
  stopifnot(!anyNA(d$xmin), !anyNA(d$xmax))
  d$ymax <- 1.04 * max(d[[yvar]])                                                                   # upper limit (lower limit: zero)
  ggplot(d, aes(x = x, y = .data[[yvar]], fill = biopsy_type, colour = biopsy_type)) +
    geom_blank(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = ymax)) +
    geom_boxplot(width = 0.62, linewidth = 0.35, outlier.shape = NA) +
    geom_jitter(shape = 16, size = 0.5, alpha = 0.5, stroke = 0, position = position_jitter(width = 0.17, seed = SEED0)) +
    scale_fill_manual(values = alpha(COL_TYPE, 0.22), guide = "none") + scale_colour_manual(values = COL_TYPE, guide = "none") +
    scale_x_continuous(breaks = seq_along(CATEGORY_LEVELS), labels = if (with_n) x_labs else sub("\n.*$", "", x_labs), expand = expansion(0)) +
    scale_y_continuous(breaks = scales::breaks_pretty(), expand = expansion(0)) +
    facet_grid(. ~ patient_group, scales = "free_x", space = "free_x") +
    labs(x = NULL, y = ylab) +
    theme_fig + theme(axis.ticks.x = element_blank(), strip.background = element_blank(),
                      strip.text = element_text(size = 7.5, face = "bold", hjust = 0, margin = margin(t = 0.6, b = 0.8)), panel.spacing = unit(3, "mm"))
}

figS2 <- (boxplot_diversity(div, "richness", "Species detected per biopsy", with_n = FALSE) |
          boxplot_diversity(div, "shannon", "Shannon index", with_n = FALSE) |
          boxplot_diversity(div, "simpson", "Simpson index", with_n = FALSE)) + plot_annotation(tag_levels = "A")

grDevices::cairo_pdf(output, width = 190 / 25.4, height = 68 / 25.4)
tryCatch(print(figS2), finally = grDevices::dev.off())
message("Saved ", output)
