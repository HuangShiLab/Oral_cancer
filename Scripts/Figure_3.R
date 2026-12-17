#!/usr/bin/env Rscript
# Nine putative oral taxa with nominal P < 0.01 in the pooled comparison.
# Run independently with Rscript Scripts/Figure_3.R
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
output <- file.path(output_dir, "Figure_3.pdf")

COL_TYPE <- c(OPMD = "#0072B2", OSCC = "#D55E00")
theme_fig <- theme_classic(base_size = 7) +
  theme(axis.line = element_line(linewidth = 0.3, colour = "black"), axis.ticks = element_line(linewidth = 0.3, colour = "black"),
        axis.ticks.length = unit(1.1, "mm"), axis.text = element_text(size = 7, colour = "black"), axis.title = element_text(size = 7.5),
        legend.title = element_text(size = 7), legend.text = element_text(size = 6.5), legend.key.size = unit(3.4, "mm"), legend.background = element_blank(),
        plot.title = element_text(size = 7.5, face = "bold", hjust = 0), plot.margin = margin(5.5, 2, 2, 2, "mm"),
        plot.tag = element_text(size = 10, face = "bold"), plot.tag.position = c(0, 1), plot.background = element_blank())

# ---- names: named species in italics; for unnamed genomes the genus in italics and the identifier upright -----
math_name <- function(id) {
  p <- strsplit(id, " ")[[1]]
  genus <- if (grepl("^[A-Z][A-Za-z]*(_[A-Z]{1,2})?$", p[1])) paste0("italic(", p[1], ")") else p[1]
  rest <- paste(p[-1], collapse = "~")
  if (grepl("^sp[0-9]", rest)) paste0(genus, "~", rest) else paste0(genus, "~~italic(", rest, ")") }

pad_rows <- 9L                                                   # number of oral species shown
fc_lim <- 1.5                                                    # fold changes beyond this are drawn with the end colours
fc_col <- function(v) scales::col_numeric(colorRamp(c("#0072B2", "#FFFFFF", "#D55E00")), domain = c(-fc_lim, fc_lim))(pmin(pmax(v, -fc_lim), fc_lim))
fmt_abd <- function(v) ifelse(v < 0.001, "<0.001", sprintf("%.2g", v))

meta <- load_metadata()
X <- load_profiles(meta)$X
tests <- differential_abundance(X, meta$biopsy_type, "OPMD", "OSCC", label = CMP_ALL)
d <- tests[tests$p < 0.01 & genus_group(tests$species) == "oral", ]
d$generalized_logfc <- generalized_log2fc(X, meta$biopsy_type)[d$species]
d <- d[order(d$generalized_logfc), ]
stopifnot(nrow(d) == pad_rows, all(d$BH_q >= 0.05))
d$name <- display_name(d$species)
d$y <- pad_rows - (nrow(d) - seq_len(nrow(d)))                    # aligned to the top; highest fold change on top
d$math <- vapply(d$name, math_name, "")
# Mean relative abundance in percent, at the precision used in the manuscript.
m_opmd <- 100 * signif(d$mean_low, 4)
m_oscc <- 100 * signif(d$mean_high, 4)
x_opmd <- pmax(log10(pmax(m_opmd, 1e-5)), -5); x_oscc <- pmax(log10(pmax(m_oscc, 1e-5)), -5)   # values below 0.00001% are drawn as a stub
bars <- rbind(data.frame(y = d$y - 0.2, x0 = 0, x1 = ifelse(x_opmd <= -5, -4.85, x_opmd), fill = "OPMD"),
              data.frame(y = d$y + 0.2, x0 = 0, x1 = ifelse(x_oscc <= -5, -4.85, x_oscc), fill = "OSCC"))
bars$x0[bars$x1 < 0] <- -5
vals <- data.frame(y = d$y, x = pmax(x_opmd, x_oscc, -4.85), label = paste0(fmt_abd(m_opmd), " / ", fmt_abd(m_oscc)))

fig3 <- ggplot() +
  geom_hline(yintercept = seq(0.5, pad_rows + 0.5, 1), colour = "grey93", linewidth = 0.25) +
  geom_rect(data = bars, aes(xmin = x0, xmax = x1, ymin = y - 0.17, ymax = y + 0.17, fill = fill)) +
  geom_text(data = vals, aes(x = x, y = y, label = label), hjust = 0, nudge_x = 0.1, size = 2.2) +
  geom_tile(data = d, aes(x = 3.85, y = y), fill = fc_col(d$generalized_logfc), width = 1.3, height = 0.66, colour = "white", linewidth = 0.4) +
  geom_text(data = d, aes(x = 3.85, y = y, label = sprintf("%.2f", generalized_logfc)), size = 2.2) +
  annotate("text", x = 3.85, y = pad_rows + 0.85, label = "log2 FC", size = 2.2) +
  scale_fill_manual(values = COL_TYPE, name = NULL) +
  scale_x_continuous(limits = c(-5.4, 4.7), breaks = seq(-5, 0, 1), expand = c(0, 0)) +
  scale_y_continuous(limits = c(-0.35, pad_rows + 1.15), expand = c(0, 0), breaks = d$y, labels = function(x) parse(text = d$math[match(x, d$y)])) +
  labs(x = "log10(mean relative abundance, %)", y = NULL) +
  coord_cartesian(clip = "off") +
  theme_fig + theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "bottom", legend.key.size = unit(3, "mm"),
                    axis.text.x = element_text(margin = margin(t = 4, r = 0, b = 0, l = 0)), plot.margin = margin(5.5, 2, 2, 2, "mm")) +
  annotate("segment", x = -5.4, xend = 1.3, y = 0, yend = 0, linewidth = 0.3, colour = "black") +
  annotate("segment", x = seq(-5, 0, 1), xend = seq(-5, 0, 1), y = 0, yend = -0.22, linewidth = 0.3, colour = "black")

grDevices::cairo_pdf(output, width = 95 / 25.4, height = 72 / 25.4)
tryCatch(print(fig3), finally = grDevices::dev.off())
message("Saved ", output)
