# Input validation, microbiome statistics and patient-level cross-validation.
suppressPackageStartupMessages({
  library(crossRanger); library(ranger); library(vegan); library(pROC); library(ape)
})

# ---- settings --------------------------------------------------------------------------------------
SEED0 <- 20261124          # base random seed; repeat i of the cross-validation uses SEED0 + i
NREP <- 20                 # repeats of five-fold cross-validation
NBOOT <- 1000              # bootstrap resamples per repeat
M_MIC <- "Microbial profiles"; M_CLIN <- "Clinical variables"; M_COM <- "Microbial + clinical"
GROUP_LEVELS <- c("OPMD-OPMD", "OPMD-OSCC")                      # later OSCC at the site of the OPMD: second level
# For text labels only: R's PDF device draws 0x2D as minus and 0xAD as hyphen.
pdf_hyphen <- function(x) chartr("-", "\u00ad", x)
TYPE_LEVELS <- c("OPMD", "OSCC")                                 # histology of the biopsy
CATEGORY_LEVELS <- c("OPMD-OPMD T0", "OPMD-OPMD T1", "OPMD-OSCC T0", "OPMD-OSCC T1", "OPMD-OSCC T2")
# the three comparisons of species between OSCC and OPMD biopsies (labels of the species-level tables)
CMP_ALL <- "OSCC vs OPMD (all samples)"; CMP_BASE <- "baseline T0: OPMD-OSCC vs OPMD-OPMD"
# The matched comparison always pairs each T0 OPMD biopsy with the same patient's T1 OSCC biopsy.
CMP_PAIR <- "paired within patient: T0 OPMD vs T1 OSCC"
# EHR variables that may have been recorded after the index biopsy; they are not used as predictors
POST_VARIABLES <- c("Continuance of risk habits post-diagnosis", "Treatment", "Recurrence", "Number of recurrence",
                    "Grading of epithelial dysplasia (Follow-up)")

# ---- data ------------------------------------------------------------------------------------------
# 135 biopsies, sorted by biopsy identifier, as all analyses of the manuscript use them
load_metadata <- function() {
  m <- read.table(file.path(data_dir, "sample_metadata.tsv"), sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
  m <- m[order(rownames(m)), ]
  stopifnot(all(c("patient", "patient_group", "biopsy_type", "timepoint") %in% names(m)))
  n <- table(paste(m$patient_group, m$timepoint))[CATEGORY_LEVELS]
  stopifnot(nrow(m) == 135, length(unique(m$patient)) == 72, !anyNA(n),
            sum(m$patient_group == "OPMD-OPMD") == 65, length(unique(m$patient[m$patient_group == "OPMD-OPMD"])) == 38,
            sum(m$patient_group == "OPMD-OSCC") == 70, length(unique(m$patient[m$patient_group == "OPMD-OSCC"])) == 34,
            identical(as.integer(n), c(30L, 35L, 17L, 29L, 24L)))
  stopifnot(!anyNA(m[, c("patient", "patient_group", "biopsy_type", "timepoint")]),
            !anyDuplicated(m[c("patient", "timepoint")]),
            all(m$biopsy_type == ifelse(m$patient_group == "OPMD-OSCC" & m$timepoint != "T0", "OSCC", "OPMD")))
  m
}

# These separately processed controls are used only in Figures 1/S1 and Table S6.
load_blanks <- function(meta) {
  b <- read.csv(file.path(data_dir, "blank_negative_controls.csv"), check.names = FALSE)
  stopifnot(nrow(b) == 3L, !anyNA(b), !anyDuplicated(b$control),
            all(nzchar(b$control)), !any(b$control %in% rownames(meta)))
  b
}

# Species-level profiles: the human row is removed and the microbial species are rescaled to sum to one within each biopsy.
# X: biopsies x species (data frame of relative abundances); host_fraction: share of the assigned reads that were human.
load_profiles <- function(meta = load_metadata()) {
  g <- read.table(file.path(data_dir, "GTDB_species_relative_abundance.tsv"), sep = "\t", header = TRUE, comment.char = "", check.names = FALSE)
  stopifnot(!anyDuplicated(names(g)[-(1:7)]), setequal(names(g)[-(1:7)], rownames(meta)))
  M <- as.matrix(g[, 8:ncol(g)]); rownames(M) <- make.unique(g$Species); M <- M[, rownames(meta)]
  host <- as.numeric(M[g[[1]] == "human", ]) / colSums(M); names(host) <- rownames(meta)
  M <- M[g[[1]] != "human", , drop = FALSE]; M <- sweep(M, 2, colSums(M), "/")
  X <- as.data.frame(t(M[rowSums(M) > 0, , drop = FALSE]))
  stopifnot(identical(rownames(X), rownames(meta)), ncol(X) == 2081, all(abs(rowSums(X) - 1) < 1e-6))
  list(X = X, host_fraction = host)
}

# DNA submitted for sequencing (concentration in ng/uL, absorbance ratios, total amount in ng)
load_dna <- function(meta = load_metadata()) {
  d <- read.table(file.path(data_dir, "dna_qc.tsv"), sep = "\t", header = TRUE, row.names = 1, check.names = FALSE)
  stopifnot(setequal(rownames(d), rownames(meta)), ncol(d) == 4)
  d <- d[rownames(meta), ]; names(d) <- c("conc", "a260_280", "a260_230", "total_ng")
  d
}

# Clinical variables of the electronic health record, one row per biopsy. Returns NULL when the file is absent.
load_clinical <- function(meta = load_metadata(), verbose = TRUE) {
  f <- file.path(data_dir, "clinical_variables.tsv")
  if (!file.exists(f)) {
    if (verbose) message("Data/clinical_variables.tsv not found: skipping analyses that require clinical data")
    return(NULL)
  }
  ehr <- read.table(f, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE, na.strings = c("NA", ""))
  stopifnot(setequal(rownames(ehr), rownames(meta)))
  ehr <- ehr[rownames(meta), , drop = FALSE]
  vars <- setdiff(names(ehr), "Year of biopsy")
  predictors <- setdiff(vars, POST_VARIABLES)
  stopifnot(all(POST_VARIABLES %in% vars), length(predictors) == 22L, !anyNA(ehr[, vars]))
  list(all = ehr, predictors = ehr[, predictors, drop = FALSE],
       has_year = "Year of biopsy" %in% names(ehr))
}

# Year of the pathology report of each biopsy: public column "biopsy_year" of the metadata if the authors provide it,
# otherwise the restricted clinical file. Two implausible entries (before 1990) are treated as missing, as in the manuscript.
biopsy_year <- function(meta, clinical = NULL) {
  y <- if ("biopsy_year" %in% names(meta)) as.numeric(as.character(meta$biopsy_year))
       else if (!is.null(clinical) && clinical$has_year) suppressWarnings(as.numeric(as.character(clinical$all[["Year of biopsy"]])))
       else rep(NA_real_, nrow(meta))
  y[y < 1990] <- NA
  y
}

# The two classification tasks of the manuscript
baseline_meta <- function(meta) meta[meta$timepoint == "T0", , drop = FALSE]                   # 47 biopsies, one per patient
cancer_group_meta <- function(meta) meta[meta$patient_group == "OPMD-OSCC", , drop = FALSE]    # 70 biopsies of 34 patients
prediction_label <- function(mt) factor(mt$patient_group, levels = GROUP_LEVELS)                # later OSCC is the positive class
diagnosis_label <- function(m) factor(m$biopsy_type, levels = TYPE_LEVELS)                      # OSCC is the positive class

# ---- cross-validation ------------------------------------------------------------------------------
auc_fast <- function(y, p) { r <- rank(p); n1 <- sum(y); n0 <- sum(!y); (sum(r[y]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
ap_fast  <- function(y, p) { o <- order(p, decreasing = TRUE); yy <- as.numeric(y[o]); sum((cumsum(yy) / seq_along(yy)) * yy) / sum(yy) }   # average precision
brier    <- function(y, p) mean((p - as.numeric(y))^2)

# five folds with about equal numbers of each class
make_folds <- function(y, k = 5) { f <- integer(length(y)); for (cl in levels(y)) { i <- which(y == cl); f[i] <- sample(rep(1:k, length.out = length(i))) }; factor(f) }
# five folds of patients, about equal numbers of patients with both an OPMD and an OSCC biopsy and of patients with an OSCC biopsy only;
# all biopsies of a patient are in the same fold
make_folds_diagnosis <- function(m, k = 5) {
  paired <- tapply(m$biopsy_type == "OPMD", m$patient, sum) > 0
  function(y) { f <- character(length(unique(m$patient))); names(f) <- unique(m$patient)
    for (tp in c(TRUE, FALSE)) { hs <- names(paired)[paired == tp]; f[hs] <- sample(rep(1:k, length.out = length(hs))) }
    factor(unname(f[m$patient])) }
}
# the three feature sets of a task, always in this order (the random generator state depends on it)
feature_sets <- function(X, ids, clinical = NULL) {
  Xm <- X[ids, , drop = FALSE]; fs <- list(Xm); names(fs) <- M_MIC
  if (!is.null(clinical)) { Cl <- clinical$predictors[ids, , drop = FALSE]; fs[[M_CLIN]] <- Cl; fs[[M_COM]] <- cbind(Xm, Cl) }
  fs
}
# The models of one repeat for all feature sets with common folds. The feature sets are always fitted in the same
# order (microbial first) because the state of the random generator depends on it.
cv_once <- function(X_list, y, folds) lapply(X_list, function(X) rf.cross.validation(X, y, nfolds = folds))
# out-of-fold probabilities of the positive class: biopsies x feature set
oof_prob <- function(fits, positive) {
  P <- sapply(fits, function(r) r$probabilities[, positive])
  if (is.null(dim(P))) P <- matrix(P, ncol = length(fits), dimnames = list(names(P), names(fits)))
  P
}
roc_object <- function(y, p, positive) pROC::roc(y, p, levels = c(setdiff(levels(y), positive), positive), direction = "<", quiet = TRUE)
# Permutation importance of the species in a classifier fitted to all baseline biopsies (not cross-validated),
# as a share of the total importance (negative values: permuting the species did not impair out-of-bag classification)
permutation_importance <- function(X, y) {
  set.seed(SEED0)
  rf <- ranger(x = as.matrix(X), y = y, num.trees = 500, importance = "permutation", classification = TRUE, verbose = FALSE)
  sort(rf$variable.importance, decreasing = TRUE) / sum(rf$variable.importance)
}

# Both classification tasks with all available feature sets, and all that Table 2 and Table S3 report. Within a repeat the
# bootstrap resamples are drawn after the models are fitted, as in the analysis of the manuscript, so the state of the
# random generator depends on the whole loop and the loop must not be reordered.
#   prediction: baseline biopsies, one per patient. Resamples of biopsies.
#   diagnosis:  all biopsies of the OPMD-OSCC group. Patients are resampled and their biopsies kept together.
# Each is a list with models, sizes, per_repeat (repeats x feature set x measure) and, with three feature sets, diffs
# (differences between feature sets over all bootstrap resamples of all repeats). diagnosis also has baseline: one row per
# repeat with the AUROC of the diagnosis classifier for later OSCC in the 47 baseline biopsies and the median of its score
# in the baseline biopsies of the OPMD-OPMD patients (never used for training).
CMP_LEVELS <- c("combined - clinical", "combined - microbial", "microbial - clinical")     # first minus second
classification_results <- function(X, meta, clinical = NULL) {
  # Table S3B reports means and percentiles of pooled patient bootstrap differences,
  # conditional on the fixed out-of-fold scores. These are not model-refitting intervals.
  boot_ci <- function(v) { v <- v[is.finite(v)]; c(mean = mean(v), lo = unname(quantile(v, .025)), hi = unname(quantile(v, .975))) }
  three <- function(fs) length(fs) == 3

  # ---- prediction task ---------------------------------------------------------------------------------
  probs <- vector("list", NREP)
  mt <- baseline_meta(meta); yt <- prediction_label(mt); fs <- feature_sets(X, rownames(mt), clinical)
  yy <- yt == "OPMD-OSCC"; n <- length(yy)
  M <- array(NA_real_, dim = c(NREP, length(fs), 3), dimnames = list(NULL, names(fs), c("AUROC", "AP", "Brier")))
  dl <- matrix(NA_real_, NREP, 3, dimnames = list(NULL, CMP_LEVELS))
  bs <- array(NA_real_, dim = c(NREP, NBOOT, 3, 2), dimnames = list(NULL, NULL, CMP_LEVELS, c("dAUROC", "dBrier")))
  for (i in seq_len(NREP)) {
    set.seed(SEED0 + i); folds <- make_folds(yt)
    fits <- cv_once(fs, yt, folds); P <- oof_prob(fits, "OPMD-OSCC")
    stopifnot(identical(rownames(P), rownames(fs[[1]])))
    probs[[i]] <- P
    for (j in seq_along(fs)) M[i, j, ] <- c(auc_fast(yy, P[, j]), ap_fast(yy, P[, j]), brier(yy, P[, j]))
    if (three(fs)) {
      r <- lapply(1:3, function(j) roc_object(yt, P[, j], "OPMD-OSCC"))
      dl[i, ] <- c(pROC::roc.test(r[[3]], r[[2]], method = "delong")$p.value, pROC::roc.test(r[[3]], r[[1]], method = "delong")$p.value, pROC::roc.test(r[[1]], r[[2]], method = "delong")$p.value)
      for (b in seq_len(NBOOT)) { ix <- sample.int(n, replace = TRUE); if (length(unique(yy[ix])) < 2) next      # resamples with one class only
        a <- c(auc_fast(yy[ix], P[ix, 1]), auc_fast(yy[ix], P[ix, 2]), auc_fast(yy[ix], P[ix, 3])); br <- c(brier(yy[ix], P[ix, 1]), brier(yy[ix], P[ix, 2]), brier(yy[ix], P[ix, 3]))
        bs[i, b, , 1] <- c(a[3] - a[2], a[3] - a[1], a[1] - a[2]); bs[i, b, , 2] <- c(br[3] - br[2], br[3] - br[1], br[1] - br[2]) }
    }
  }
  pred <- list(models = names(fs), n = n, n_pos = sum(yy), prevalence = mean(yy), probabilities = probs, per_repeat = M)
  if (three(fs)) pred$diffs <- do.call(rbind, lapply(CMP_LEVELS, function(cc) { A <- boot_ci(bs[, , cc, "dAUROC"]); B <- boot_ci(bs[, , cc, "dBrier"])
    data.frame(comparison = cc, dAUROC = A[["mean"]], dAUROC_lo = A[["lo"]], dAUROC_hi = A[["hi"]], dBrier = B[["mean"]], dBrier_lo = B[["lo"]], dBrier_hi = B[["hi"]],
               delong_p = median(dl[, cc]), delong_share = mean(dl[, cc] < 0.05), stringsAsFactors = FALSE) }))
  out <- list(prediction = pred)

  # ---- diagnosis task ----------------------------------------------------------------------------------
  probs <- vector("list", NREP)
  m <- cancer_group_meta(meta); y <- diagnosis_label(m); fs <- feature_sets(X, rownames(m), clinical)
  folds_fun <- make_folds_diagnosis(m); patients <- unique(as.character(m$patient))
  x0 <- rownames(meta)[meta$timepoint == "T0" & meta$patient_group == "OPMD-OPMD"]      # baseline biopsies never used to train the diagnosis classifier
  xc <- rownames(m)[m$timepoint == "T0"]; Xc <- X[c(x0, xc), , drop = FALSE]
  yb <- c(rep("OPMD-OPMD", length(x0)), rep("OPMD-OSCC", length(xc)))
  baseline_scores <- matrix(NA_real_, NREP, nrow(Xc), dimnames = list(NULL, rownames(Xc)))
  yy <- y == "OSCC"
  M <- array(NA_real_, dim = c(NREP, length(fs), 5), dimnames = list(NULL, names(fs), c("AUROC", "AP", "Brier", "Sensitivity", "Specificity")))
  dl <- numeric(NREP)
  bs <- array(NA_real_, dim = c(NREP, NBOOT, 2), dimnames = list(NULL, NULL, CMP_LEVELS[c(2, 3)]))
  S <- matrix(NA_real_, NREP, 2, dimnames = list(NULL, c("AUROC for later OSCC", "Median score, OPMD-OPMD baseline biopsies")))
  for (i in seq_len(NREP)) {
    set.seed(SEED0 + i); folds <- folds_fun(y)
    stopifnot(all(tapply(folds, m$patient, function(f) length(unique(f))) == 1))
    fits <- cv_once(fs, y, folds); P <- oof_prob(fits, "OSCC")
    stopifnot(identical(rownames(P), rownames(fs[[1]])))
    probs[[i]] <- P
    for (j in seq_along(fs)) { pr <- as.character(fits[[j]]$predicted); M[i, j, ] <- c(auc_fast(yy, P[, j]), ap_fast(yy, P[, j]), brier(yy, P[, j]), mean(pr[yy] == "OSCC"), mean(pr[!yy] == "OPMD")) }
    if (three(fs)) {
      r <- lapply(1:3, function(j) roc_object(y, P[, j], "OSCC"))
      dl[i] <- pROC::roc.test(r[[3]], r[[1]], method = "delong")$p.value
      for (b in seq_len(NBOOT)) { ix <- unlist(lapply(sample(patients, replace = TRUE), function(h) which(m$patient == h))); if (length(unique(yy[ix])) < 2) next
        a <- c(auc_fast(yy[ix], P[ix, 1]), auc_fast(yy[ix], P[ix, 2]), auc_fast(yy[ix], P[ix, 3])); bs[i, b, 1] <- a[3] - a[1]; bs[i, b, 2] <- a[1] - a[2] }
    }
    # the diagnosis classifier applied to the baseline biopsies: out-of-fold for the OPMD-OSCC patients, the mean of the
    # five fold models for the OPMD-OPMD patients
    score <- fits[[1]]$probabilities[xc, "OSCC"]
    s0 <- rowMeans(sapply(fits[[1]]$rf.model, function(mod) get.predict.probability.from.forest(mod, Xc[seq_along(x0), , drop = FALSE])[, "OSCC"]))
    baseline_scores[i, ] <- c(s0, score)
    S[i, ] <- c(auc_fast(yb == "OPMD-OSCC", c(s0, score)), median(s0))
  }
  diag <- list(models = names(fs), n = nrow(m), n_pos = sum(yy), n_neg = sum(!yy), patients = length(patients),
               patients_both = sum(tapply(m$biopsy_type == "OPMD", m$patient, sum) > 0), probabilities = probs, per_repeat = M, baseline = S, baseline_scores = baseline_scores)
  if (three(fs)) { A1 <- boot_ci(bs[, , 1]); A2 <- boot_ci(bs[, , 2])
    diag$diffs <- data.frame(comparison = CMP_LEVELS[c(2, 3)], dAUROC = c(A1[["mean"]], A2[["mean"]]), dAUROC_lo = c(A1[["lo"]], A2[["lo"]]), dAUROC_hi = c(A1[["hi"]], A2[["hi"]]),
                             delong_share = c(mean(dl < 0.05), NA), stringsAsFactors = FALSE) }
  out$diagnosis <- diag
  out
}

performance <- function(task) {
  scores <- task$per_repeat
  auc <- scores[, , "AUROC", drop = FALSE]
  means <- apply(scores, 2:3, mean)
  list(means = means, sd = apply(auc, 2, sd),
       percentiles = apply(auc, 2, quantile, c(.025, .975)))
}

# Cross-validation and representative repeats shared by the analysis and Figures 4 and S3.
model_statistics <- function(X, meta, clinical = NULL) {
  mt <- baseline_meta(meta)
  diag <- cancer_group_meta(meta)
  models <- classification_results(X, meta, clinical)
  # Select representative repeats by the absolute deviation from mean AUROC.
  for (task in names(models)) {
    fit <- models[[task]]
    auc <- fit$per_repeat[, , "AUROC", drop = FALSE]
    dim(auc) <- c(NREP, length(fit$models))
    if (task == "diagnosis") auc <- auc[, 1, drop = FALSE]
    index <- which.min(rowSums(abs(sweep(auc, 2, colMeans(auc), "-"))))
    y <- if (task == "diagnosis") diagnosis_label(diag) else prediction_label(mt)
    models[[task]]$representative_repeat <- index
    models[[task]]$roc <- lapply(fit$models, function(model) {
      roc_object(y, fit$probabilities[[index]][, model], levels(y)[2])
    })
    names(models[[task]]$roc) <- fit$models
  }
  models$prediction$summary <- performance(models$prediction)
  models$diagnosis$summary <- performance(models$diagnosis)
  scores <- models$diagnosis$baseline
  models$diagnosis$baseline_summary <- list(means = colMeans(scores),
      representative_repeat = which.min(abs(scores[, 1] - mean(scores[, 1]))),
      percentiles = quantile(scores[, 1], c(.025, .975)))
  models
}

# ---- community analyses ----------------------------------------------------------------------------
diversity_indices <- function(X) data.frame(richness = colSums(t(X) > 0), shannon = vegan::diversity(X, "shannon"), simpson = vegan::diversity(X, "simpson"))
bray_curtis <- function(X) vegdist(X)                                   # Bray-Curtis dissimilarity of the profiles of all biopsies
# PERMANOVA with 999 permutations; by = "margin" gives marginal effects (adjusted terms). index: row of the adonis2 table
permanova <- function(dm, formula, data, strata = NULL, by = NULL, index = 1) {
  set.seed(SEED0)
  .d <- as.dist(dm); f <- update(formula, .d ~ .); environment(f) <- environment()      # the dissimilarities are the response
  a <- if (is.null(by)) adonis2(f, data = data, permutations = 999, strata = strata) else adonis2(f, data = data, permutations = 999, by = "margin")
  c(R2 = a$R2[index], F = a$F[index], p = a$`Pr(>F)`[index])
}
spearman <- function(x, y) { t <- suppressWarnings(cor.test(x, y, method = "spearman")); c(rho = unname(t$estimate), p = t$p.value) }

# Wilcoxon test of every species between two groups (paired within patient if paired = TRUE) with Benjamini-Hochberg q values.
# log2FC_of_means: log2 of the ratio of the mean relative abundances (0.000001 added to both means).
differential_abundance <- function(X, group, low, high, paired = FALSE, label) {
  group <- factor(group, levels = c(low, high)); Xs <- as.matrix(X)
  ps <- apply(Xs, 2, function(x) { if (stats::var(x) == 0) return(1)
    wilcox.test(x[group == low], x[group == high], paired = paired, exact = FALSE)$p.value })
  q <- p.adjust(ps, "BH")
  gl <- log2((colMeans(Xs[group == high, , drop = FALSE]) + 1e-6) / (colMeans(Xs[group == low, , drop = FALSE]) + 1e-6))
  d <- data.frame(comparison = label, species = colnames(Xs), mean_low = colMeans(Xs[group == low, , drop = FALSE]), prev_low = colMeans(Xs[group == low, , drop = FALSE] > 0),
                  mean_high = colMeans(Xs[group == high, , drop = FALSE]), prev_high = colMeans(Xs[group == high, , drop = FALSE] > 0),
                  log2FC_of_means = gl, p = ps, BH_q = q, stringsAsFactors = FALSE)
  d[order(d$p), ]
}
# The three comparisons of the manuscript: OSCC vs OPMD biopsies (all 135 biopsies), baseline biopsies of the two patient
# groups, and baseline OPMD vs OSCC biopsy within the 17 patients who had both
all_differential_abundance <- function(X, meta) {
  t0 <- meta$timepoint == "T0"; pb <- paired_biopsies(meta)
  rbind(differential_abundance(X, meta$biopsy_type, "OPMD", "OSCC", label = CMP_ALL),
        differential_abundance(X[t0, ], meta$patient_group[t0], "OPMD-OPMD", "OPMD-OSCC", label = CMP_BASE),
        differential_abundance(X[c(pb$opmd_baseline, pb$oscc_biopsy), ], rep(TYPE_LEVELS, each = nrow(pb)), "OPMD", "OSCC", paired = TRUE, label = CMP_PAIR))
}
# the 17 patients of the OPMD-OSCC group who had both a baseline OPMD biopsy and an OSCC biopsy, with the two biopsies in the same row
paired_biopsies <- function(meta) {
  m <- cancer_group_meta(meta)
  p <- unique(m$patient[tapply(m$biopsy_type == "OPMD", m$patient, sum)[m$patient] > 0])
  s0 <- rownames(m)[m$patient %in% p & m$timepoint == "T0"]; s1 <- rownames(m)[m$patient %in% p & m$timepoint == "T1"]
  stopifnot(length(s0) == 17, length(s1) == 17, setequal(m[s0, "patient"], m[s1, "patient"]))
  data.frame(patient = m[s0, "patient"], opmd_baseline = s0, oscc_biopsy = s1[match(m[s0, "patient"], m[s1, "patient"])], row.names = NULL)
}
# generalized log2 fold change of OSCC vs OPMD biopsies, the measure of Figure 3 (function of the crossRanger package)
generalized_log2fc <- function(X, type) {
  r <- crossRanger::BetweenGroup.test(as.matrix(X), factor(type, levels = TYPE_LEVELS), clr_transform = FALSE, positive_class = "OSCC")
  g <- r$generalized_logfc; names(g) <- rownames(r); stopifnot(!anyNA(g[colnames(X)])); g[colnames(X)]
}
# Descriptive genus grouping for nominal P < 0.01. It cannot establish the source of the DNA.
ENVIRONMENTAL_GENERA <- c("Acinetobacter", "Aureimonas", "AWTP1-13", "Bradyrhizobium", "Brevundimonas", "Burkholderia", "Citrobacter", "Comamonas", "Corynebacterium", "Cupriavidus",
                          "Cutibacterium", "Delftia", "Enterobacter", "Escherichia", "Exophiala", "Herbaspirillum", "Hyphomicrobium", "Janibacter", "Kocuria", "Mesorhizobium",
                          "Methylobacterium", "Micrococcus", "Mycobacterium", "Ochrobactrum", "Paenibacillus", "Pseudomonas", "Ralstonia", "Rhizobium", "Rhodococcus", "Serratia",
                          "Sphingobium", "Sphingomonas", "Staphylococcus", "Stenotrophomonas", "Tepidiphilus", "Variovorax", "Williamsia")
# For the genus list only, ignore GTDB letter suffixes.
genus_name <- function(id) sub(" .*", "", display_name(id))
genus_group <- function(id) {
  g <- sub("_[A-Z]{1,2}$", "", genus_name(id))
  ifelse(g %in% ENVIRONMENTAL_GENERA, "environmental or skin", "oral")
}
# "Genus_epithet" -> "Genus epithet"; a placeholder genus such as Kingella_A keeps its underscore
display_name <- function(id) {
  x <- sub("^s__", "", id)
  und <- !grepl(" ", x) & grepl("_", x)
  x[und] <- vapply(strsplit(x[und], "_"), function(t) { gi <- if (length(t) > 2 && grepl("^[A-Z]{1,2}$", t[2])) 2 else 1
    paste0(paste(t[seq_len(gi)], collapse = "_"), " ", paste(t[-seq_len(gi)], collapse = "_")) }, character(1))
  x
}
