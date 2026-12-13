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

## Scripts (run in this order)

Set the working directory to this folder before running a script.

| Script | What it does | Writes |
|---|---|---|
| `01_build_enriched_dataset.R` | Combines the three sources and applies the two country filters | `build/` |
| `02_threshold_selection.R` | Sent-home ratio heatmap, distribution and women-needed plot | `output_threshold_selection/` |
| `03_Dataset_Descriptives.Rmd` | Tie rule, analysed network and descriptive statistics (knitted version: `03_Dataset_Descriptives.html`) | knitted HTML |
| `04_model_final.R` | Final ERGM, MCMC diagnostics, goodness of fit, VIF | `output/` |
| `05_supporting_models.R` | Nested models and robustness checks | `output_supporting/` |

- Script 01 downloads the World Bank data at run time, so values may differ slightly if
  the World Bank has revised them. It writes to `build/` and does not overwrite
  `output/un_migration_2015_enriched.rds`, which is the exact dataset used in the analyses.
- Scripts 02–05 run from the files in `output/` without internet access.
- Script 04 takes a long time (MCMC estimation). The fitted model is included as
  `output/m_final.rds`, so script 05 can be run without refitting the final model.

## R packages

`ergm`, `network`, `snafun`, `igraph`, `sna`, `texreg`, `ggplot2`, `scales`, `knitr` and `rmarkdown`
(scripts 02–05), plus `WDI` and `countrycode` (script 01). Functions are called as
`package::function()`, so no `library()` calls are needed. Tested with R 4.3 and ergm 4.6.

## Results

- `output/`: final model (`m_final.rds`), summary with odds ratios, MCMC diagnostics (text and plots), goodness-of-fit output and plots, variance inflation factors
- `output_supporting/`: nested models (M1–M4), robustness checks with alternative tie rules (D1–D3) and specifications (E1–E2), comparison tables, model summaries and MCMC diagnostics
- `output_threshold_selection/`: the three sent-home ratio plots
- `report/`: the final report
- `submissions/`: the two data-assessment forms. Submission 1 (18 Oct) used 180 countries, including four units that are not UN member states; the revised Submission 2 (6 Nov) uses the 176 UN member states analysed here

## References

Mayer, T., & Zignago, S. (2011). *Notes on CEPII's distances measures: The GeoDist database* (CEPII Working Paper No. 2011-25). CEPII.

Pellegrino, B., Spolaore, E., & Wacziarg, R. (2025). Barriers to global capital allocation. *The Quarterly Journal of Economics, 140*(4), 3067–3131. https://doi.org/10.1093/qje/qjaf031

Peixoto, T. P. (2020). *The Netzschleuder network catalogue and repository* (Version 1) [Computer software]. Zenodo. https://zenodo.org/records/7839981

United Nations, Department of Economic and Social Affairs, Population Division. (2015). *Trends in international migrant stock: The 2015 revision* (POP/DB/MIG/Stock/Rev.2015) [Data set].

World Bank. (n.d.). *World development indicators* [Data set]. https://databank.worldbank.org/source/world-development-indicators
