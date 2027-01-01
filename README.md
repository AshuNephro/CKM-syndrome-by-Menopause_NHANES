# CKM syndrome by menopausal status in US women, NHANES 2011-2023

R code and data for the Research Letter "Prevalence of Cardiovascular-Kidney-Metabolic Syndrome by Menopausal Status in US Women, 2011-2023."

Everything runs in R, from the original CDC files to the published table and figure.

## Reproduce the results

You need R 4.1 or later. RStudio is optional.

1. Download this repository (green **Code** button, then **Download ZIP**) and unzip it.
2. Open `run_all.R` in RStudio and click **Source** (top right of the script). It finds its own folder.

Without RStudio, run `Rscript run_all.R`. Keep all the files together in the unzipped folder.

The first run downloads 85 public files from CDC (about 130 MB), so it needs an internet connection. It took about 1 minute in testing. Later runs reuse the downloaded files.

To skip the download, open `ckm-menopause-nhanes.Rproj`, then open `02_analysis.R` and click **Source**. It uses the data file already here.

## What is here

| File | Contents |
|---|---|
| `run_all.R` | Runs both steps below |
| `01_build_data.R` | Downloads the NHANES files and builds the analysis data file |
| `02_analysis.R` | Assigns CKM stages, then produces the prevalence estimates, models, tables, and figure |
| `ckm_analysis_data.csv` | Analysis data file: 15 899 women, 39 variables |
| `data_dictionary.csv` | Meaning of each variable and number missing |
| `nhanes_source_files.csv` | The 85 CDC files used, with web addresses and checksums |
| `Table_1.html` | Table in the letter |
| `Table_2_all_models.html` | All models and sensitivity analyses |
| `Table_3_age_standardized.html` | Prevalence age-standardized to US women in the 2020 census |
| `Figure_1.pdf`, `.png` | Figure in the letter |
| `results.txt` | All printed results, with R and package versions |
| `ckm_stages.csv` | Stage assigned to each woman |

Running the code overwrites the data file, tables, figure, and results in this folder, and saves the CDC files in a folder called `raw/`. The numbers should match the copies supplied here. The figure files may differ slightly because fonts vary between computers.

`01_build_data.R` warns you if CDC has changed a file since this analysis.

### Columns in `ckm_stages.csv`

| Column | Meaning |
|---|---|
| `seqn` | NHANES participant number |
| `ckm_stage` | Stage 0 to 4; blank if no stage was assigned |
| `lipids_only` | 1 = abnormal lipids but no criterion for stages 1 to 4, so no stage assigned |
| `in_staging` | 1 = in the CKM staging analysis (n = 5467) |
| `in_cvd` | 1 = in the cardiovascular disease analysis (n = 13 374) |

## Methods in brief

- **Sample:** examined, nonpregnant women 20 years or older in 5 NHANES releases, 2011 to August 2023.
- **Staging:** adapted from the 2026 AHA/ACC/ADA/ASN guideline. Each woman gets the highest stage for which she meets any criterion. The steps are labeled in `02_analysis.R`.
- **Weights:** fasting subsample weights for staging, and examination weights for clinical cardiovascular disease. Weights are pooled over 11.2 years.
- **Models:** survey-weighted Poisson regression adjusted for age, race and ethnicity, and survey cycle.

Full methods are in Supplement 1 of the letter.

## Data source and terms

The data come from the [National Health and Nutrition Examination Survey](https://wwwn.cdc.gov/nchs/nhanes/), National Center for Health Statistics. They are public and deidentified. NHANES data may be used only for statistical analysis and reporting, and users must not try to identify any participant.

The code is released under the MIT License (see `LICENSE`).




