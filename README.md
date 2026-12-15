# Intestinal carriage and neonatal sepsis due to ESBL- and carbapenemase-producing *Klebsiella pneumoniae* and *Escherichia coli* in Douala, Cameroon

Data and analysis code for the article:

> Mande SM, Founou RC, Koubissak Mbende P, Meli JV, Pepong Yedjou LS, Mbichekue D, Atsafack Zobou A, Noukeu Njinkui D, Balepna JI, Ndom MS, Gnagoumgoumo C, Ngouadjeu E, Founou LL.
> *Intestinal carriage and neonatal sepsis associated with ESBL and carbapenemase-producing Klebsiella pneumoniae and Escherichia coli in Douala, Cameroon.* Submitted to BMC Infectious Diseases (2026).

Cross-sectional study of 107 neonates with suspected sepsis sampled in three hospitals in Douala (blood culture and stool), with phenotypic resistance, PCR resistance genes and ERIC-PCR typing.

## Contents

| Path | What it is |
|---|---|
| `data/neonatal_sepsis_douala_deidentified.xlsx` | De-identified study data (4 sheets: Isolats, Questionnaire, Genes, ERIC) |
| `data/README.md` | Data dictionary and description of what was removed or masked |
| `code/analysis_neonatal_sepsis.R` | Single R script producing the statistics, tables and figures of the article |
| `LICENSE` | MIT licence (code). The data are released under CC BY 4.0, see below |

## Reproducing the analysis

1. Install R (4.3.3 was used). Required packages are installed automatically if missing: `readxl`, `dplyr`, `tidyr`, `stringr`, `purrr`, `ggplot2`, `scales`, `patchwork`, `flextable`, `officer`.
2. Open R in the root folder of this repository and run:

```r
source("code/analysis_neonatal_sepsis.R")
```

Tables (`.csv`, `.docx`) are written to `results/tableaux/` and figures to `results/figures/`. Odds ratios come from Firth's penalised logistic regression, implemented in the function `firth()` of the script.

## Data availability and privacy

The workbook contains only the variables needed to reproduce the article. Participants are identified by study codes only (for example `3N001`; the first digit gives the hospital: 3 = Laquintinie, 4 = Douala General, 7 = Gynaeco-Obstetric and Paediatric Hospital).
Names, contact details, hospital numbers, free text, the parents' socio-demographic details, calendar dates of admission and questionnaire, death dates and laboratory sample numbers were removed. The only calendar dates kept are the specimen dates of the ERIC-PCR typed isolates (needed for Figure S2). See `data/README.md`.

The complete study database is available from the corresponding author on reasonable request, subject to ethical approval.

## Licence

- Code: MIT (see `LICENSE`).
- Data: Creative Commons Attribution 4.0 International (CC BY 4.0), https://creativecommons.org/licenses/by/4.0/. Please cite the article above.

## Contact

Corresponding author: Luria Leslie Founou.
