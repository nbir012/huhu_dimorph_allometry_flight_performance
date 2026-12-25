# Code for Birrell, Walker & Holwell — *Prionoplus reticularis* flight & allometry

[![DOI](https://zenodo.org/badge/1260013339.svg)](https://doi.org/10.5281/zenodo.20768335)

R code accompanying:

> Birrell, N. W., Walker, L. A., & Holwell, G. I. Sexual dimorphism,
> allometry, and flight performance in the scramble competitor
> *Prionoplus reticularis* White (Coleoptera: Cerambycidae).

## Data availability
The raw flight-mill CSV files, morphological measurements, and metadata required to run this pipeline are available from [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20772119.svg)](https://doi.org/10.5281/zenodo.20772119) (use version 2.0.0 or later), place them in the data/ directory following the layout described below.

## Software

- R (version 4.6.2; R Core Team, 2026)
- Key packages:
  - `broom` (version 1.0.13; Robinson D et al.)
  - `car` (version 3.1-5; Fox J et al.)
  - `data.table` (version 1.18.6.1; Barrett T et al.)
  - `dplyr` (version 1.2.1; Wickham H et al.)
  - `flextable` (version 0.10.5; Gohel D et al.)
  - `forcats` (version 1.0.1; Wickham H)
  - `ggeffects` (version 2.4.0; Lüdecke D)
  - `ggplot2` (version 4.0.5; Wickham H et al.)
  - `here` (version 1.0.2; Müller K)
  - `lubridate` (version 1.9.5; Spinu V et al.)
  - `officer` (version 0.7.9; Gohel D et al.)
  - `patchwork` (version 1.3.2; Pedersen T)
  - `performance` (version 0.20.0; Lüdecke D et al.)
  - `purrr` (version 1.2.2; Wickham H et al.)
  - `readr` (version 2.2.0; Wickham H et al.)
  - `report` (version 0.6.4; Makowski D et al.)
  - `rptR` (version 0.9.24; Stoffel M et al.)
  - `rstatix` (version 1.1.0; Kassambara A)
  - `see` (version 0.15.0; Lüdecke D et al.)
  - `stringr` (version 1.6.0; Wickham H)
  - `tibble` (version 3.3.1; Müller K et al.)
  - `tidyr` (version 1.3.2; Wickham H et al.)
  - `tidyverse` (version 2.0.0; Wickham H)

Installation:

This project uses `renv` for reproducible package management. To restore
the exact package versions used:

```r
renv::restore()
```

## How to run

The scripts are numbered and must be run in order, in the same R session:
later scripts use objects created by earlier ones.

```r
source(here::here("code", "01_clean_flightmill.R"))   # data/df_flightmill_output.RDS
source(here::here("code", "02_allometry.R"))          # Table 1 data, Figure 3
source(here::here("code", "03_flight_models.R"))      # Table 3 models, Figure 4 (uses objects from 02)
source(here::here("code", "04_revision_analyses.R"))  # Table 2 data, Tables S1-S6, Fig. S2 (output/revision/)
source(here::here("code", "05_tables.R"))             # Tables 1-3 as .docx (uses objects from 02, 03 & 04)
source(here::here("code", "06_supplement_tables.R"))  # Tables S1-S6 and Fig. S2 as one .docx (uses 04)
source(here::here("code", "repeatability.R"))         # measurement repeatability (Methods)
```

## What each script does

### `01_clean_flightmill.R`

Combines the raw nightly flight-mill CSVs, joins them to the metadata
sheet that records which beetle was on which mill, and applies the
cleaning steps described in the Methods section "Data Processing":

- drops timestamps outside the experimental window;
- groups by date-time and summarises to revolutions per second;
- filters out `rps > 3` (the observed video maximum was 1.6 rps; values
  above 3 indicate the magnet has come to rest on the Hall-effect sensor);
- computes per-beetle summaries of distance, duration, speed, and rps.

Output: `data/df_flightmill_output.RDS`.

### `02_allometry.R`

Joins the cleaned flight-mill data with the morphological measurements
and produces:

- **Table 1** descriptive stats and Welch t-tests with
  Benjamini-Hochberg-adjusted p-values (kept in memory as
  `dimorph_summary_table` and `dimorph_stats_table`; `05_tables.R`
  formats them).
- **Figure 3**: 2 × 3 panel of log-log allometric plots for tibia,
  antenna, wing aspect ratio, ninth flagellomere, wing area, and wing
  length, with isometry lines through the data centroid
  (`output/plot_dimorph.png`).

### `03_flight_models.R`

Fits three Gamma GLMs with a log link
predicting male flight distance, duration, and speed from pronotum
width, wing aspect ratio, and wing loading. Diagnostics via
`performance::check_model()`.

Produces the three models behind **Table 3** (kept in memory;
`05_tables.R` formats them) and **Figure 4** marginal-effect plots of
wing loading on each flight metric (`output/plot_model_flight_perf.png`).

### `04_revision_analyses.R`

Analyses added for the December 2026 revision: flight sample accounting
(Table S1), filtering diagnostics and threshold × bout-gap sensitivity
(Fig. S2, Tables S2a–b), per-sex OLS allometric slopes with sex × size
contrasts (`table2_revised.csv`, the data for Table 2), body mass and wing area as separate
predictors (Table S3), influence and mill-identity checks (Table S4),
the exploratory sex comparison of flight (Table S5) and antennal
segment means (Table S6). Outputs go to `output/revision/`.

### `05_tables.R`

Formats Tables 1–3 as publication-ready Word documents using `flextable`.
Requires objects created by `02_allometry.R`, `03_flight_models.R` and
`04_revision_analyses.R` to be present in the session. Outputs:

- `output/tables/table1_dimorphism.docx`
- `output/tables/table2_allometry.docx`
- `output/tables/table3_flight_glm.docx`

Each file is deleted before it is written, and the script stops if a new
file does not appear, so an old table cannot be left in place unnoticed.

### `06_supplement_tables.R`

Formats Supplementary Tables S1–S6 and Figure S2 from the files in
`output/revision/` into `output/tables/supplementary_tables.docx`, with the
same check that the file is really replaced.

### `repeatability.R`

Repeatability of the trait measurements (`rptR`), from three repeated measurements of 21 individuals; the values are reported in the Methods.

## Expected directory layout

```
project/
├── .here                                (marks the project root for here())
├── code/
│   ├── 01_clean_flightmill.R
│   ├── 02_allometry.R
│   ├── 03_flight_models.R
│   ├── 04_revision_analyses.R
│   ├── 05_tables.R
│   ├── 06_supplement_tables.R
│   └── repeatability.R
├── data/
│   ├── df_flightmill_output.RDS         (created by 01_clean_flightmill.R)
│   ├── raw/
│   │   ├── csvFiles/                    (nightly flight-mill CSVs)
│   │   ├── corrupted/                   (three unrecoverable logger files, zipped; not in the GitHub repository)
│   │   ├── superseded/                  (20220201_v1.csv, the original of 20220131.csv; not in the GitHub repository)
│   │   ├── huhuFlightMillMetaData.csv
│   │   └── README.txt                   (how the flight-mill files were made, their format, and corrections)
│   └── allometry/
│       ├── measurements.csv
│       ├── repeatabilityLong.csv
│       └── wing_dimensions.csv
└── output/
    ├── plot_dimorph.png                 (Figure 3)
    ├── plot_model_flight_perf.png       (Figure 4)
    ├── diagrams/                        (hand-drawn source files for Figures 1 and 2)
    ├── revision/                        (created by 04_revision_analyses.R)
    │   ├── table2_revised.csv           (Table 2)
    │   ├── tableS1_flight_accounting.csv
    │   ├── figS2_rps_distribution.png
    │   ├── tableS2a_removed_by_individual.csv
    │   ├── tableS2b_threshold_gap_sensitivity.csv
    │   ├── tableS3_mass_area_models.csv
    │   ├── tableS4_influence.csv
    │   ├── tableS4b_mill_identity.csv   (joined into Table S4)
    │   ├── tableS5_sex_flight_exploratory.csv
    │   └── tableS6_antennal_segments.csv
    └── tables/
        ├── table1_dimorphism.docx
        ├── table2_allometry.docx
        ├── table3_flight_glm.docx
        └── supplementary_tables.docx
```

The `here` package is used throughout for path resolution; the empty
`.here` file marks the project root, so paths work wherever the project is
unpacked (including a download without the `.git` folder).
