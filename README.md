# 2bRAD-M profiling of archival oral biopsies

We used 2bRAD-M sequencing to profile the microbiome of 135 archival formalin-fixed, paraffin-embedded (FFPE) oral biopsies from 72 patients with oral potentially malignant disorders (OPMD).

We assessed whether microbial profiles could distinguish oral squamous cell carcinoma (OSCC) from OPMD and whether baseline profiles could predict subsequent OSCC.

## Repository contents

- [Data](Data/) contains species-level relative abundances, sample metadata and quality control data.
- [Scripts](Scripts/) contains one script per analysis figure and shared functions in [common.R](Scripts/common.R).
- [Results](Results/) contains figures in PDF format and tables in CSV format.

## Reproduce the figures

The analysis used R 4.3.3 with [crossRanger](https://github.com/shihuang047/crossRanger), ranger, vegan, pROC, ape, ggplot2, patchwork and scales.

Set the working directory to `Scripts/` and run any of the following commands in R. Each script writes its PDF to `../Results/`.

```r
source("Figure_2.R")
source("Figure_3.R")
source("Figure_S2.R")
source("Figure_S3.R")
```

[Figure_4.R](Scripts/Figure_4.R) also requires `Data/clinical_variables.tsv`, which is excluded from the public repository. Access can be requested from the corresponding author, subject to ethics approval.

Figures 1 and S1 are schematics supplied as PDFs.
