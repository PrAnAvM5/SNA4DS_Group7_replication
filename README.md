# Female migrant-stock corridors: an ERGM analysis (SNA4DS, Group 7)

Replication package for the SNA4DS group project (JADS, 2026). The study asks whether
female migrant-stock corridors between countries in 2015 are associated with
female vulnerable employment in the origin country (H1) and with directed
transitivity (H2), using an exponential random graph model (ERGM).

Group 7: Renske Bok, Marc Bouwmans, Charlotte Meulendijks, Pranav Murukesh Saritha, Himey Pankaj Sankhe.

## Data

| File | Content | Source |
|---|---|---|
| `build/nodes.csv`, `build/edges.csv` | UN migrant-stock network: 232 countries and areas, migrants by sex, 1990–2015 | UN DESA (2015), via Netzschleuder (`un_migrations`) |
| `build/geodist_PSW24.csv` | Distance (km) and shared border for every country pair | Pellegrino, Spolaore & Wacziarg (2025), geopoliticaldistance.org |
| World Bank indicators | Female vulnerable employment, GDP per capita (PPP), population and others | World Bank, World Development Indicators (downloaded by script 01) |
| `output/un_migration_2015_enriched.rds` | The enriched network of 176 countries used in all analyses | Built by script 01 |
| `output/geodist_PSW24.csv` | Copy of the distance file, used by scripts 03–05 | As above |

Two filters define the countries: UN member states only (232 units → 193) and at
least 150,000 inhabitants in 2015 (→ 176). For modelling, the four countries without
GDP data are removed (→ 172). A directed tie A → B exists when the women born in A who
live in B are at least 0.01% of A's female population and at least 100 women.

## How to run

1. Download or clone this repository and open R (or RStudio) in its folder, or set the
   working directory to it, e.g. `setwd("path/to/SNA4DS_Group7_replication")`.
   All paths in the scripts are relative to this folder.
2. Install the packages (once):

```r
install.packages(c("ergm", "network", "sna", "igraph", "texreg", "ggplot2", "scales",
                   "knitr", "rmarkdown", "WDI", "countrycode", "remotes"))
remotes::install_github("SNAnalyst/snafun")   # snafun is installed from GitHub
```

3. Run the scripts in the order below. Each script can also be run on its own, because
   all the files it needs are already in the repository.

| Script | What it does | Reads | Writes |
|---|---|---|---|
| `01_build_enriched_dataset.R` | Combines the three sources and applies the two country filters | `build/` + World Bank (internet) | `build/` |
| `02_threshold_selection.R` | Sent-home ratio heatmap, distribution and women-needed plot | `output/` | `output_threshold_selection/` |
| `03_Dataset_Descriptives.Rmd` | Tie rule, analysed network and descriptive statistics (knit it; knitted version: `03_Dataset_Descriptives.html`) | `output/` | HTML file |
| `04_model_final.R` | Final ERGM, MCMC diagnostics, goodness of fit, VIF | `output/` | `output/` |
| `05_supporting_models.R` | Nested models and robustness checks | `output/` | `output_supporting/` |

Notes:

- Script 01 downloads the World Bank data, so it needs internet access. It writes to
  `build/` and does not overwrite `output/un_migration_2015_enriched.rds`, the dataset
  used in all analyses. We checked that the rebuilt dataset is identical to it.
- Scripts 02–05 need no internet access.
- Scripts 04 and 05 estimate ERGMs by MCMC and take a long time. All fitted models are
  included as `.rds` files (`output/m_final.rds`, `output_supporting/*.rds`), so the
  results can be inspected without refitting, e.g. `summary(readRDS("output/m_final.rds"))`.
- The models run 6 MCMC chains in parallel (`CORES <- 6` at the top of scripts 04 and 05).
  On a computer with fewer cores they still run, only more slowly.
- Estimates are reproducible with the fixed seed (1011), the same number of cores and the
  same package versions. The final model was estimated with ergm 4.12.0; other versions
  may give slightly different numbers.
- All functions are called as `package::function()`, so no `library()` calls are needed.

## Results

- `output/`: final model (`m_final.rds`), summary with odds ratios, MCMC diagnostics (text and plots), goodness-of-fit output and plots, variance inflation factors
- `output_supporting/`: nested models (M1–M4), robustness checks with alternative tie rules (D1–D3) and specifications (E1–E2), comparison tables, model summaries and MCMC diagnostics
- `output_threshold_selection/`: the three sent-home ratio plots
- `report/`: the final report (PDF)
- `submissions/`: the two data-assessment forms. Submission 1 (18 Oct) used 180 countries, including four units that are not UN member states; the revised Submission 2 (6 Nov) uses the 176 UN member states analysed here

## References

Mayer, T., & Zignago, S. (2011). *Notes on CEPII's distances measures: The GeoDist database* (CEPII Working Paper No. 2011-25). CEPII.

Pellegrino, B., Spolaore, E., & Wacziarg, R. (2025). Barriers to global capital allocation. *The Quarterly Journal of Economics, 140*(4), 3067–3131. https://doi.org/10.1093/qje/qjaf031

Peixoto, T. P. (2020). *The Netzschleuder network catalogue and repository* (Version 1) [Computer software]. Zenodo. https://zenodo.org/records/7839981

United Nations, Department of Economic and Social Affairs, Population Division. (2015). *Trends in international migrant stock: The 2015 revision* (POP/DB/MIG/Stock/Rev.2015) [Data set].

World Bank. (n.d.). *World development indicators* [Data set]. https://databank.worldbank.org/source/world-development-indicators
