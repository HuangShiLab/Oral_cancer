#!/usr/bin/env Rscript
# Diagnosis and prediction ROC curves and prediction AUROC across repeats.
# Run independently with Rscript Scripts/Figure_4.R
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
output <- file.path(output_dir, "Figure_4.pdf")

theme_fig <- theme_classic(base_size = 7) +
  theme(axis.line = element_line(linewidth = 0.3, colour = "black"), axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        axis.ticks.length = unit(1.1, "mm"), axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 7.5),
        legend.title = element_text(size = 7), legend.text = element_text(size = 6.5), legend.key.size = unit(3.4, "mm"), legend.background = element_blank(),
        plot.title = element_text(size = 7.5, face = "bold", hjust = 0), plot.margin = margin(5.5, 2, 2, 2, "mm"),
        plot.tag = element_text(size = 10, face = "bold"), plot.tag.position = c(0, 1), plot.background = element_blank())

# The three prediction models must be trained on the same patient folds.
# Refuse to replace the full figure with a partial one.
if (!file.exists(file.path(data_dir, "clinical_variables.tsv"))) {
  stop("Figure 4 requires Data/clinical_variables.tsv for panels B and C. ",
       "This restricted file is not distributed. No PDF was written.", call. = FALSE)
}
meta <- load_metadata()
fit <- model_statistics(load_profiles(meta)$X, meta, load_clinical(meta))
models <- fit$prediction$models
stopifnot(identical(models, c(M_MIC, M_CLIN, M_COM)))
COL_MODEL <- setNames(c("#0072B2", "#E69F00", "#009E73"), models)
roc_points <- function(task, model) {
  curve <- task$roc[[model]]
  data.frame(model = model, specificity = curve$specificities, sensitivity = curve$sensitivities)
}
rocA <- roc_points(fit$diagnosis, M_MIC)
rocB <- do.call(rbind, lapply(models, function(model) roc_points(fit$prediction, model)))
repC <- do.call(rbind, lapply(models, function(model) {
  data.frame(model = model, repeat_id = seq_len(NREP),
             AUROC = fit$prediction$per_repeat[, model, "AUROC"])
}))

# Label representative ROC curves with the mean and SD across all repeats.
auc_label <- function(task, model) {
  auc <- task$per_repeat[, model, "AUROC"]
  sprintf("%s (%.2f \u00b1 %.2f)", model, mean(auc), sd(auc))
}
labA <- setNames(auc_label(fit$diagnosis, M_MIC), M_MIC)
labB <- setNames(vapply(models, function(m) auc_label(fit$prediction, m), character(1)), models)

roc_theme <- list(scale_x_reverse(breaks = seq(1, 0, -0.25), expand = c(0.012, 0)), scale_y_continuous(breaks = seq(0, 1, 0.25), expand = c(0.012, 0)),
                  theme_fig, theme(legend.position = "inside", legend.position.inside = c(0.98, 0.03), legend.justification = c(1, 0), legend.key.width = unit(6, "mm"), legend.spacing.y = unit(0.8, "mm")))
# chance line: specificity runs from 1 (left) to 0 (right), so the line joins (1, 0) and (0, 1)
chance <- annotate("segment", x = 1, y = 0, xend = 0, yend = 1, linetype = "22", colour = "grey55", linewidth = 0.3)
p3A <- ggplot(rocA, aes(specificity, sensitivity, colour = model)) + chance + geom_line(linewidth = 0.6, lineend = "round") + roc_theme +
  scale_colour_manual(values = COL_MODEL, limits = M_MIC, labels = labA, name = NULL) +
  labs(x = "Specificity", y = "Sensitivity", title = "Diagnosis task")
p3B <- ggplot(rocB, aes(specificity, sensitivity, colour = model)) + chance + geom_line(linewidth = 0.6, lineend = "round") + roc_theme +
  scale_colour_manual(values = COL_MODEL, limits = models, labels = labB, name = NULL) +
  labs(x = "Specificity", y = "Sensitivity", title = "Prediction task")

# ---- AUROC of every repeat of the prediction classifiers ----------------------------------------------------
grp_levels <- c(M_CLIN, M_MIC, M_COM)
repC$model <- factor(repC$model, levels = grp_levels)
repC_sum <- aggregate(AUROC ~ model, data = repC, FUN = mean)
names(repC_sum)[2] <- "mean"
x_labs <- unname(setNames(c("Clinical\nvariables", "Microbial\n(GTDB)", "Microbial +\nclinical\n(GTDB)"), c(M_CLIN, M_MIC, M_COM))[grp_levels])
p3C <- ggplot(repC, aes(model, AUROC, colour = model)) +
  geom_hline(yintercept = 0.5, linetype = "22", colour = "grey55", linewidth = 0.3) +
  geom_jitter(shape = 16, size = 0.7, alpha = 0.4, stroke = 0, position = position_jitter(width = 0.15, seed = SEED0)) +
  geom_segment(data = repC_sum, aes(x = as.numeric(model) - 0.26, xend = as.numeric(model) + 0.26, y = mean, yend = mean), inherit.aes = FALSE, colour = "black", linewidth = 0.5) +
  geom_text(data = repC_sum, aes(x = model, y = 1.035, label = sprintf("%.2f", mean)), inherit.aes = FALSE, size = 2.6) +
  scale_colour_manual(values = COL_MODEL[grp_levels], guide = "none") +
  scale_x_discrete(labels = x_labs, drop = FALSE) +
  scale_y_continuous(limits = c(0.45, 1.065), breaks = seq(0.5, 1, 0.1), labels = sprintf("%.2f", seq(0.5, 1, 0.1)), expand = c(0.012, 0)) +
  # R's PDF Latin-1 encoding maps 0xAD to a hyphen and 0x2D to a minus sign.
  labs(x = NULL, y = "AUROC", title = "20 repeats of cross\u00advalidation") + theme_fig
fig4 <- (p3A | p3B | p3C) + plot_annotation(tag_levels = "A")

grDevices::pdf(output, width = 190 / 25.4, height = 80 / 25.4,
               encoding = "ISOLatin1.enc", useDingbats = FALSE)
tryCatch(print(fig4), finally = grDevices::dev.off())
message("Saved ", output)
