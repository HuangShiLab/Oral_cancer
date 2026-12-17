# Microbial profiles of archival oral biopsies: data, code and results

Species-level microbial profiles, analysis code and results of a study that

* profiled 135 archival formalin-fixed paraffin-embedded (FFPE) oral biopsies of 72 patients with oral potentially
  malignant disorders (OPMD) by 2bRAD-M sequencing,
* summarised three separately processed blank negative controls for quality control only (Table S6), and
* trained random forest classifiers to distinguish oral squamous cell carcinoma (OSCC) from OPMD biopsies (diagnosis
  task) and to predict, from baseline OPMD biopsies, which patients would later develop OSCC at the site of the OPMD
  (prediction task).

The tissue analyses use 82 OPMD and 53 OSCC biopsies. The diagnosis task uses 70 biopsies from 34 patients
(17 baseline OPMD, 29 diagnostic OSCC and 24 resections). The prediction task uses one baseline biopsy from
each of 47 patients (17 with and 30 without subsequent OSCC). The two tasks share the 17 baseline biopsies
from patients who developed OSCC. The 35 later OPMD biopsies in the OPMD–OPMD group enter neither classifier.

## Software and repository layout

The analysis uses R 4.3.3 with [crossRanger](https://github.com/shihuang047/crossRanger) 0.2.0,
ranger 0.17.0, vegan 2.7-1, pROC 1.18.5 and ape 5.8-1.

| Location | Contents |
|---|---|
| `Scripts/common.R` | Data checks, profile normalisation, statistical tests and classifier functions |
| `Scripts/Figure_*.R` | Independent entry points for Figures 2, 3, 4, S2 and S3 |
| `Data/` | Species profiles, sample metadata, DNA quality measurements and blank controls |
| `Results/` | Existing manuscript figures in PDF and tables in CSV |

The CSV files use ASCII hyphens for patient groups and ranges. The supplementary workbook and the CSV
files report the same numerical values. The three sections of Table S3 are stored separately.

Each PERMANOVA uses 999 permutations with seed 20261124. Five-fold cross-validation uses seeds
20261124 + 1 through 20261124 + 20. Each patient's biopsies stay in the same fold.

## Running a figure from R or RStudio

Set the working directory to `Oral_cancer/Scripts`. Open the desired script and run it in full,
or run one of the commands below in the R console. Each script loads `common.R` automatically
and writes its PDF directly to `../Results/`, replacing the same-named PDF on a successful run.
Each figure script runs independently.

| R command | PDF in Results | Analysis |
|---|---|---|
| `source("Figure_2.R")` | `Figure_2.pdf` | Species richness and principal coordinates of Bray-Curtis dissimilarities |
| `source("Figure_3.R")` | `Figure_3.pdf` | Wilcoxon tests, genus grouping and generalized log2 fold changes |
| `source("Figure_4.R")` | `Figure_4.pdf` | Diagnosis and prediction classifiers, including the restricted clinical predictors |
| `source("Figure_S2.R")` | `Figure_S2.pdf` | Richness, Shannon and Simpson indices |
| `source("Figure_S3.R")` | `Figure_S3.pdf` | Microbial diagnosis scores applied to baseline biopsies |

All five scripts use `../Data/sample_metadata.tsv` and `../Data/GTDB_species_relative_abundance.tsv`.
Figure 4 also requires `../Data/clinical_variables.tsv` for panels B and C. If this file is absent,
the script stops before opening the PDF. The public data suffice for Figures 2, 3, S2 and S3.
Each script calculates its plotting data directly from the input files. Figures 1 and S1 are
schematics supplied as PDFs only.

The plotting packages are ggplot2 3.5.2, patchwork 1.3.1 and scales 1.4.0, in addition to the
analysis packages above. PDF output uses the default font of R's Cairo PDF device. From a terminal in `Scripts`, use
`Rscript Figure_2.R` or the corresponding filename.

## Data files

### `Data/GTDB_species_relative_abundance.tsv`

Species-level table of the sequencing provider (2bRAD-M pipeline; tag database built from GTDB release r202 and
EnsemblFungi). Tab-separated, one row per species and one for humans: 2,082 rows (2,036 bacteria, 44 fungi, 1
archaeon, 1 human). Columns: `#Kingdom`, `Phylum`, `Class`, `Order`, `Family`, `Genus` and `Species` (the identifier,
`Genus_epithet`; unnamed species carry a genome number, for example `Rothia_sp001683935`, and `F0040_sp000318095` is
the GTDB designation of a genome that belongs to an unnamed genus), then one column per biopsy with its relative
abundance; the values of a biopsy sum to one. Species that were not detected in any biopsy are not in the table, so
the table holds 2,081 microbial species.

The analysis removes the human row and rescales the microbial species to sum to one within each biopsy
(`load_profiles()` in `Scripts/common.R`).

### `Data/sample_metadata.tsv`

One row per biopsy, in the order used by all analyses (sorted by the biopsy identifier).

| Column | Content |
|---|---|
| `biopsy` | Identifier, `h<patient>_T<biopsy>`, coded as in the sequencing order. The number after `_T` counts the biopsies of a patient; it is **not** the time point: `h12_T2` is the second biopsy of patient h12. |
| `patient` | Coded identifier of the patient (72 patients) |
| `patient_group` | `OPMD-OPMD`: no OSCC during follow-up (38 patients, 65 biopsies); `OPMD-OSCC`: OSCC developed at the site of the OPMD (34 patients, 70 biopsies) |
| `biopsy_type` | Histology of the biopsy: `OPMD` (82 biopsies) or `OSCC` (53 biopsies) |
| `timepoint` | `T0`: index OPMD biopsy (baseline); `T1`: later OPMD biopsy (OPMD-OPMD group) or biopsy that established OSCC (OPMD-OSCC group); `T2`: resection specimen. Biopsies: 30, 35, 17, 29 and 24 |

The biopsy identifiers are the column names of the abundance table and the row names of `dna_qc.tsv`.

### Quality control

The two quality control files below are read by `load_dna()` and `load_blanks()` in `Scripts/common.R`.
The figure scripts do not require them.

#### `Data/dna_qc.tsv`

Amount and purity of the DNA submitted for sequencing, per biopsy, from the order sheet of the provider:
`dna_concentration_ng_ul`, `ratio_a260_a280`, `ratio_a260_a230`, `dna_total_ng`.

#### `Data/blank_negative_controls.csv`

The three blanks were processed separately from the 135 biopsies and cannot exclude contamination specific to the tissue batch.
They were excluded from all tissue analyses. The columns are `control`,
`reads_passing_qc`, `reads_passing_qc_percent_of_raw`, `host_percent_of_assigned_reads`, `microbial_species_detected`.
The values come from the provider’s report. The detection criterion in Table S6 (gscore ≥ 5) applies to the
reported blank results. The three controls contribute no observations to tissue profiles or model fitting.

## Clinical variables (not public)

The clinical data contain sensitive patient information and are available from the corresponding author on reasonable
request, subject to approval by the Institutional Review Board. The optional private input
`Data/clinical_variables.tsv` has one row per biopsy with the 27 coded variables in Table S4
and the biopsy year. Only the 22 baseline predictors enter the clinical and combined models.

With the public inputs, `model_statistics()` in `Scripts/common.R` runs both microbial classifiers. Clinical comparisons,
biopsy-year analyses and comparisons between feature sets require the restricted data.

## Notes on the analyses

* **Species-level comparisons (Tables S1 and S2).** Two-sided Wilcoxon rank-sum tests compare 53 OSCC
  with 82 OPMD biopsies and compare the two baseline groups (17 and 30 biopsies). The pooled comparison
  is exploratory because some patients contributed multiple biopsies. Wilcoxon signed-rank tests compare
  the 17 matched T0 OPMD and T1 OSCC pairs. Each Benjamini–Hochberg correction includes all 2,081 species,
  with P = 1 for constant species. No comparison yielded a species with q < 0.05.
* **Figure 3.** Of 29 species with nominal P < 0.01 in the pooled analysis, nine were provisionally
  classified as oral by genus. These labels do not establish the source of the DNA.
* **Table S2.** The paired PERMANOVA restricts permutations within patients. Analyses of the baseline
  subset use 47 biopsies.
* **Model comparisons (Table S3B).** The same patient folds are used across feature sets within each repeat.
  The table reports means and 2.5th and 97.5th percentiles of paired differences pooled across 1,000 patient
  resamples per repeat. The intervals condition on fixed out-of-fold scores. The mean of these resampled
  differences can differ slightly from subtraction of the mean AUROCs in Table 2. DeLong tests are exploratory.
* **Classifier applied to baseline biopsies (Fig. S3, Table S3C).** The score of an OPMD-OPMD baseline biopsy is the
  mean of the five fold models of the diagnosis classifier; these biopsies were never used for training.

## Data availability

The repository starts at the GTDB species-level abundance table. Raw reads and intermediate files from the
[2bRAD-M pipeline](https://github.com/shihuang047/2bRAD-M) are excluded. Access to clinical data is described above.
