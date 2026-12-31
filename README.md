# SAVHS: Adverse childhood experiences and lower body microvascular function

Code, data dictionary, and online data supplement for:

**Adverse childhood experiences are associated with attenuated lower body microvascular function in emerging adults: a preliminary secondary analysis.** Culver MN, Stute NL, Jeong S, Sanchez SO, Bunsawat K, Jenkins NDM, Robinson AT. [Journal; add citation and DOI on acceptance.]

Cross-sectional secondary analysis of the habitual-sleep visit of the Sleep and Vascular Health Study (SAVHS; ClinicalTrials.gov NCT05918744; Auburn University IRB 23-172), testing whether adverse childhood experiences (ACEs) are associated with leg blood flow responses to passive leg movement (PLM) in healthy emerging adults aged 18 to 25 years. The analysis plan is registered on the Open Science Framework (https://osf.io/7d6es).

## Repository contents

| Folder / file | Contents |
| --- | --- |
| `R/savhs_aces_plm_analysis.R` | Reproduces every statistic in the manuscript and online supplement. Base R only; no packages needed. |
| `data/` | Data dictionary (`data_dictionary.csv` and a formatted `.docx`). The de-identified data are available on request (see below). |
| `results/R_console_output.txt` | Full output of the R script. |
| `results/R_sessionInfo.txt` | R version and platform used. |
| `results/supplemental_tables/` | CSV output of the R script (group-level and model results; no participant-level data). |
| `SAVHS_Online_Data_Supplement.pdf` | Online data supplement: Supplemental Methods, Results, Tables S1 to S5, Figures S1 and S2. |
| `Supplemental_Table_S1.pdf` to `Supplemental_Table_S5.pdf`, `Supplemental_Figure_S1.pdf`, `Supplemental_Figure_S2.pdf` | Each supplemental table and figure as a separate PDF. |

## Where each result comes from (`results/supplemental_tables/`)

| Manuscript or supplement item | File |
| --- | --- |
| Tables 1 and 2 (characteristics by ACE group, Kruskal-Wallis p, ε², Fisher exact test for sex) | `table1.csv` |
| Figure 1A (leg blood flow time course by ACE group) | `timecourse_summary.csv` |
| Figure 1B to 1E (Spearman ρ, sex-adjusted β) | `continuous.csv`, `supp_table_S3_continuous_models.csv` |
| Figure 1D and 1E regression lines | `figure1_regression_lines.csv` |
| Figure 2 (Kruskal-Wallis, ε², sex-adjusted ANCOVA, 0 vs 4+ Mann-Whitney and Hedges' g) | `groups.csv`, `group_effect_sizes.csv` |
| Supplemental Tables S1 and S2 | `supp_table_S1_ACEs_vs_Table1.csv`, `supp_table_S2_ACEs_vs_Table2.csv` |
| Supplemental Table S3 | `supp_table_S3_continuous_models.csv` |
| Supplemental Table S4 | `supp_table_S4_group_analyses.csv` |
| Supplemental Table S5 and the CVs in its text | `supp_table_S5_sensitivity.csv`, `rule_based_cv_summary.csv`, `diagnostics_robustness.csv` |
| Supplemental Figures S1 and S2 (leg vascular conductance) | `supp_figure_S1_LVC_correlations.csv` |
| Other output kept for the record (not reported) | `exploratory.csv`, `sensitivity.csv`, `sex_stratified.csv`, `age_adjusted.csv`, `ses_adjusted.csv` |

Participant race counts in the Results come from study records that are not part of the de-identified files.

## How to reproduce the analyses

1. Install R (4.3 or later) from https://cran.r-project.org. No packages are required.
2. Request the three de-identified data files from the corresponding author and place them in `data/` (file names are listed in `data/README.md`).
3. From the repository folder, run `Rscript R/savhs_aces_plm_analysis.R`. In RStudio, set the working directory to the repository folder (Session > Set Working Directory) and source the script.
4. The script checks the data (expected sample sizes, group sizes, and that trial-level values match the participant file), prints all results, and writes the tables to `results/supplemental_tables/`. Output should match `results/R_console_output.txt`.

## Analytic sample

35 participants had usable PLM data. One had no ACE questionnaire and one was excluded as an extreme outlier (ΔPeak leg blood flow about 4 SD above the cohort mean), leaving n = 33 (18 female, 15 male; ACE groups 0, 1 to 3, and 4+: n = 10, 18, and 5). Results with the outlier retained are in Supplemental Table S5.

## Methods summary (full details in the manuscript and supplement)

- **ACEs:** Philadelphia ACE survey (Cronholm et al. 2015; instrument and scoring at [SPARQtools](https://www.sparqtools.org/mobility-measure/philadelphia-adverse-childhood-experiences-phl-ace/)). Conventional score, 9 categories (0 to 9), primary exposure; total score adds 5 expanded (community) categories (0 to 14), exploratory. Groups: 0, 1 to 3, 4+.
- **PLM:** 60 s of passive knee flexion-extension at 1 Hz, three trials about 5 min apart. Leg blood flow (LBF) = mean velocity × π × (diameter/2)² × 60, smoothed with a 3 s centered moving average. Outcomes (means of valid trials): baseline LBF, maximal LBF, ΔPeak LBF, and LBF area under the curve above baseline over 60 s.
- **Leg vascular conductance (LVC):** LBF divided by mean arterial pressure from uncalibrated beat-to-beat finger pressure, n = 18 (exploratory).
- **Statistics:** Spearman ρ (95% CIs by Fisher z with the Bonett and Wright standard error); linear regression with sex as the only covariate; Kruskal-Wallis with ε² and sex-adjusted ANCOVA; planned 0 vs 4+ contrast by Mann-Whitney U and Hedges' g. Sensitivity analyses: rule-based trial exclusion, outlier retained, HC3 standard errors, Holm adjustment across the four LBF outcomes, and within-sex correlations. Two-sided alpha = 0.05.
- Analyses were run in Python 3 (pandas, SciPy, statsmodels) with Claude (Anthropic) and independently reproduced with this R script. Figures were drawn in GraphPad Prism 11.

## Data access and privacy

The de-identified participant-level data are available from the corresponding author upon reasonable request. Participant codes (P01 to P35) were randomly assigned; study IDs, dates, race, and study arm are not included.

## License

Code: MIT License. Data dictionary, summary results, and supplement: CC BY 4.0. Please cite the paper when using these materials.

## Contact

Austin T. Robinson, PhD, Department of Kinesiology, School of Public Health, Indiana University Bloomington.
