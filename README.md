# Digital divide in Italy: replication material

R code and results for

> M. Fattore, L. De Capitani, *A lattice-based visual analysis of multidimensional digital divide in Italy* (manuscript submitted to *Socio-Economic Planning Sciences*).

The paper analyzes six online activities of Italian internet users (email, social networks, online information, online banking, information from the Public Administration, e-commerce) as profiles of a Boolean lattice, and visualizes them on a bidimensional map preserving the order relation among the profiles. The code reproduces Figures 2–11, Tables 2–6 and the numbers quoted in the text. Figure 1 (Hasse diagram of the Boolean lattice), Table 1 (description of the variables) and the graphical abstract are not produced by this code.

**The survey microdata are not included**: they must be downloaded from the Istat website (see [Data](#data)).

## Contents

| File | Content |
|---|---|
| `Digital_Divide_Italy.R` | Main script: it reproduces all the results |
| `OBE_plot_v4.R` | Function plotting the maps (sourced by the main script) |
| `POSAC_functions.R` | Functions for the comparison with POSAC (sourced by the main script) |
| `POSAC_comparison.RData` | Saved output of POSAC, which takes about 25 minutes to compute; it contains no microdata |
| `figures/` | Figures 2–11 of the paper (PDF) |
| `tables/` | Tables 2–6 of the paper (CSV) |
| `Digital_Divide_Italy.Rout` | Complete output of the script, including the numbers quoted in the text |
| `Digital_Divide_Italy_results.RData` | Main R objects produced by the script (aggregated results only, no microdata) |
| `sessionInfo.txt` | R version and packages used |

## Data

The data come from the survey *Aspetti della vita quotidiana* (Aspects of daily life) carried out by Istat, the Italian National Institute of Statistics, year 2023. The analysis uses the **public-use microdata file (mIcro.STAT)**.

To obtain the file:

1. go to the Istat page [*Aspetti della vita quotidiana: microdati ad uso pubblico*](https://www.istat.it/microdati/aspetti-della-vita-quotidiana/) and download the files for the year 2023;
2. take the text file containing the microdata (tab-separated, with the names of the variables in the first row);
3. save it in the main folder of this repository, with the name `Multiscopo-2023.txt`.

The file used in the paper has 41,750 records and 708 variables; the script gives a warning if the dimensions are different. The variables used are `INCOMU5`, `INCOMU6`, `INTATT8`, `INTATT11`, `PA_SE`, `INTCOM` (the six activities), `INTTEMPO` (last use of the internet), `ETAMi` (age class), `ISTRMi` (education level), `PA_PRE`, `SALUTE`, `CRONI`, `RISEC` (Table 3) and `COEFIN` (final sampling weight). In the file for research purposes (MFR), which Istat releases on request, some of these variables have different names and categories.

**Conditions of use.** The microdata belong to Istat and are subject to its [conditions of use](https://www.istat.it/note-legali/), not to the licence of the code. Please do not add the data file to copies of this repository. The results in this repository are elaborations of the authors on Istat data.

## Requirements

The results were obtained with R 4.6.2 under Windows 11. The script needs two packages, both on CRAN:

```r
install.packages(c("poseticDataAnalysis", "viridis"))
```

The package [`POSAC`](https://github.com/CambridgeAssessmentResearch/POSAC), which is not on CRAN, is needed only to run POSAC again (see below). The version used in the paper (1.1.0) can be installed with

```r
install.packages("remotes")
remotes::install_github("CambridgeAssessmentResearch/POSAC@6aaeecfc76e643bde973c613bcdef14588e0431a")
```

## How to run the code

1. Download the repository (*Code → Download ZIP*), extract it and add the data file, as explained above.
2. Start R and set the working directory to the main folder of the repository.
3. Run

   ```r
   source("Digital_Divide_Italy.R", echo = TRUE, max.deparse.length = Inf)
   ```

The script takes about two minutes and overwrites the results stored in the repository. The only random step, the starting values of the latent class models, uses a fixed seed.

By default the script loads the output of POSAC from `POSAC_comparison.RData`, after checking that it refers to the same distribution of the profiles. To run POSAC again, set `run_POSAC<-TRUE` in the last part of the script; POSAC is deterministic, so the result does not change.

## Where the results of the paper are

| Paper | File |
|---|---|
| Figure 2, global map | `figures/Figure_2_global_map.pdf` |
| Figure 3, maps by age | `figures/Figure_3_age.pdf` |
| Figure 4, maps by education level | `figures/Figure_4_education.pdf` |
| Figure 5, maps by education level within two age groups | `figures/Figure_5_education_within_age.pdf` |
| Figures 6–8, maps with four variables (Appendix B.1) | `figures/Figure_6_global_map_four_variables.pdf`, `figures/Figure_7_age_four_variables.pdf`, `figures/Figure_8_education_four_variables.pdf` |
| Figure 9, biplot of the multiple correspondence analysis (Appendix D) | `figures/Figure_9_MCA_biplot.pdf` |
| Figure 10, profile plots of the latent class models (Appendix D) | `figures/Figure_10_LCA_profile_plots.pdf` |
| Figure 11, POSAC map (Appendix D) | `figures/Figure_11_POSAC_map.pdf` |
| Table 2, most frequent profiles | `tables/Table_2_profiles.csv` (all the 64 profiles) |
| Table 3, online services and indicators of need | `tables/Table_3_online_services_and_need.csv` |
| Table 4, shares of the quadrants with standard errors (Appendix C) | `tables/Table_4_quadrants_and_standard_errors.csv` |
| Table 5, count of the activities (Appendix D) | `tables/Table_5_count_of_activities.csv` |
| Table 6, comparison with POSAC (Appendix D) | `tables/Table_6_POSAC.csv` |
| Numbers quoted in the text, Ecomm on a twelve-month reference period (Appendix B.2) | `Digital_Divide_Italy.Rout` |

Profiles are coded as strings of six binary digits, in the order Email, Snet, Info, Bank, Padm, Ecomm. The quadrants of the map are TR (online banking and social networks), TL (online banking, no social networks), BR (social networks, no online banking) and BL (neither of them).

## Licence

The code is released under the [MIT License](LICENSE), which does not cover the Istat data.

## References

- Fattore, M., De Capitani, L., Avellone, A. (2026). "Optimal bi-dimensional embedding and visualization of multi-dimensional ordinal binary data", in: De Battisti, F., Leorato, S., Masci, C., Nicolussi, F. (eds.), *Statistical Methods for Data Analysis and Decision Sciences*. Springer, Cham.
- Istat (2025). *Aspetti della vita quotidiana – Anno 2023. Aspetti metodologici dell'indagine*. Istituto Nazionale di Statistica, Rome.
