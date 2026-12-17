#!/usr/bin/env Rscript
# Diagnosis classifier scores in the 47 baseline biopsies.
# Run independently with Rscript Scripts/Figure_S3.R
suppressPackageStartupMessages({ library(ggplot2) })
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
output <- file.path(output_dir, "Figure_S3.pdf")

theme_fig <- theme_classic(base_size = 7) +
  theme(axis.line = element_line(linewidth = 0.3, colour = "black"), axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        axis.ticks.length = unit(1.1, "mm"), axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 7.5),
        legend.title = element_text(size = 7), legend.text = element_text(size = 6.5), legend.key.size = unit(3.4, "mm"), legend.background = element_blank(),
        plot.title = element_text(size = 7.5, face = "bold", hjust = 0), plot.margin = margin(5.5, 2, 2, 2, "mm"),
        plot.tag = element_text(size = 10, face = "bold"), plot.tag.position = c(0, 1), plot.background = element_blank())

# The diagnosis classifier uses only microbial profiles, including when EHR data exist.
meta <- load_metadata()
diagnosis <- model_statistics(load_profiles(meta)$X, meta)$diagnosis
aucS <- diagnosis$baseline[, 1]
index <- diagnosis$baseline_summary$representative_repeat
scores <- diagnosis$baseline_scores[index, ]
mt <- baseline_meta(meta)
stopifnot(setequal(names(scores), rownames(mt)), !anyDuplicated(mt$patient))
s2 <- data.frame(patient_group = factor(mt[names(scores), "patient_group"], levels = GROUP_LEVELS),
                 score = unname(scores))
stopifnot(identical(as.integer(table(s2$patient_group)), c(30L, 17L)))

figS3 <- ggplot(s2, aes(patient_group, score)) +
  geom_hline(yintercept = 0.5, linetype = "22", colour = "grey55", linewidth = 0.3) +
  geom_boxplot(width = 0.5, linewidth = 0.35, fill = "grey90", colour = "grey25", outlier.shape = NA) +
  geom_jitter(shape = 16, size = 1, alpha = 0.6, stroke = 0, colour = "grey15", position = position_jitter(width = 0.12, seed = SEED0)) +
  scale_x_discrete(labels = pdf_hyphen(c("OPMD-OPMD\n(n = 30)", "OPMD-OSCC\n(n = 17)"))) +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = expansion(0)) +
  labs(x = "Patient group", y = "OSCC probability from the\ndiagnosis classifier",
       subtitle = pdf_hyphen(sprintf("AUROC for later OSCC: %.2f (%.2f-%.2f)", mean(aucS), quantile(aucS, .025), quantile(aucS, .975)))) +
  theme_fig + theme(plot.subtitle = element_text(size = 7, hjust = 0), axis.ticks.x = element_blank())

grDevices::pdf(output, width = 90 / 25.4, height = 75 / 25.4,
               encoding = "WinAnsi.enc", useDingbats = FALSE)
tryCatch(print(figS3), finally = grDevices::dev.off())
message("Saved ", output)
