# trend-clustering-dashboard

Trend-based clustering of regional development: Central Java, 2020-2024. Code, data and Shiny dashboard.

Code and data for the article *A Validation Framework for Trend-Based Clustering of Regional Development: Multi-Algorithm Agreement and Bootstrap Stability* (Thailand Statistician, under review).

The 35 regencies and municipalities of Central Java are clustered by the yearly trend (OLS slope) of nine development indicators in 2020-2024. The partition is validated by several criteria together: Silhouette, Davies-Bouldin, Calinski-Harabasz and the Gap statistic; agreement between seven algorithms (ARI); cluster-wise bootstrap Jaccard stability; a single-population reference; a level-based baseline; and sensitivity to years, estimator, indicators and data decisions.

**Main result.** PAM with k = 2 gives clusters of 22 and 13 regions (mean Jaccard 0.80; average Silhouette 0.162). The Gap statistic favors k = 1 and eight regions are ambiguous, so the partition is read as a descriptive profile of short-term recovery, not as separate development regimes.

## Contents

```
.
├── trend_clustering_shiny_app/app/   Interactive R Shiny dashboard
├── trend_clustering_revision.ipynb   notebook: produces every table and figure of the article
├── trend_clustering_revision.py      the same code as a script (cells marked with # %%)
├── data/                             input panel, corrected panel, corrections and audit (see data/README.md)
├── R/crosscheck.R                    cross-check of the revised results with cluster, fpc and mclust
├── R/original_analysis/              R script of the first submitted version, with the Shiny dashboard
├── results/
│   ├── tables/                       Tables 2-7 and S1-S15 as CSV
│   ├── figures/                      Figures 1-6 (PNG)
│   └── Supplementary_tables.xlsx     all tables, one sheet each, with a Contents sheet
├── requirements.txt
├── CITATION.cff
└── LICENSE
```

## Reproducing the results

Python 3.10 or later. No internet or GPU is needed; the full run takes a few minutes.

```bash
pip install -r requirements.txt
jupyter nbconvert --to notebook --execute trend_clustering_revision.ipynb --output executed.ipynb
# or: python trend_clustering_revision.py
```

The notebook reads `data/panel_data.csv`, applies the documented corrections, and writes to `outputs/`: one CSV per table, `all_tables.xlsx`, the corrected panel, and Figures 1-6 as PNG, EPS and 600-dpi TIFF. The tables in `outputs/` match those in `results/tables/`.

**Kaggle.** Upload `data/panel_data.csv` as a dataset, add it to a notebook made from `trend_clustering_revision.ipynb`, and run all cells. Outputs go to `/kaggle/working/outputs`.

**R cross-check** (R 4.5 with cluster, fpc and mclust), from the repository root after the notebook:

```bash
Rscript R/crosscheck.R
```

All random procedures use seed 123. Bootstrap replicates: 2,000 for the observed data and for each of the 500 simulated single-population data sets.

## Two versions of the analysis

| Version | Code | Data | Main partition |
|---|---|---|---|
| First submission | `R/original_analysis/trend_based_clustering_jateng.R` (R, seed 42) | `data/panel_data.csv` as first compiled | PAM, 21 and 14 regions |
| Revision (current article) | `trend_clustering_revision.ipynb` (Python, seed 123) | `data/panel_data_corrected.csv`, checked against the BPS yearbooks | PAM, 22 and 13 regions |

The revision corrects data-entry errors found by comparison with the BPS yearbooks (see `data/data_corrections.csv`) and adds the validation steps requested by the reviewers. Table 5 of the article reports the partition with the data as first compiled.

To run the original R script from the repository root (R 4.3 or later):

```r
source("R/original_analysis/trend_based_clustering_jateng.R")
jalankan_dashboard()   # opens the Shiny dashboard after the analysis
```

Required packages: tidyverse, cluster, factoextra, fpc, clusterSim, plm, lmtest, car, sandwich, mclust; for the dashboard also shiny, shinydashboard, DT and plotly. Outputs are written to `output_trend_clustering_jateng/`.

## Shiny dashboard

The [interactive Shiny application](trend_clustering_shiny_app/app/README.md) uses the original, first-compiled panel by default. It is an exploratory companion, not a reproduction of the revised article. The revised notebook and archived results use the corrected panel and additional validation procedures. Do not interpret the dashboard's default 14/21 partition as the revised 13/22 partition.

From the repository root, run:

```r
setwd("trend_clustering_shiny_app/app")
source("install_dependencies.R")
shiny::runApp(".", launch.browser = TRUE)
```

For cloud deployment, select `trend_clustering_shiny_app/app` as the application directory. The live URL will be added after deployment and testing. See the [deployment checklist](trend_clustering_shiny_app/app/DEPLOYMENT_CHECKLIST.md).

## Workflow

| Notebook section | Content | Article |
|---|---|---|
| 1 | Data corrections and audit | Section 2.1 |
| 2 | Clustering functions and trend features (OLS slopes, z-scores) | Sections 2.2-2.3 |
| 3 | Bootstrap stability (cluster-wise Jaccard) | Section 2.6 |
| 4 | Choosing k: internal indices, Gap statistic, stability rule | Sections 2.4, 3.1; Table 2; Figure 1 |
| 5 | Single-population reference | Section 3.1; Table S2 |
| 6 | Seven algorithms at k = 2 and their agreement (ARI) | Sections 3.3-3.4; Table 3; Figure 4 |
| 7 | Cluster-wise stability and Silhouette | Sections 3.2, 3.5; Figures 3, 5 |
| 8 | Level-based baseline | Section 3.6; Table 4 |
| 9 | Sensitivity: years, window, estimator, indicators, data decisions | Section 3.7; Table 5 |
| 10 | Cluster profiles | Section 3.8; Table 7; Figure 6 |
| 11 | Figures | Figures 1-6 |

The rule for choosing k (every cluster must reach a bootstrap Jaccard index of 0.75) was formulated during the revision of the article, so the choice of k is exploratory.

## Data

Indicator values come from publications of BPS-Statistics Indonesia, Jawa Tengah Province. See [data/README.md](data/README.md) for columns, sources, corrections and missing values.

## Authors

All authors: Department of Statistics, Faculty of Science and Mathematics, Universitas Diponegoro, Semarang, Indonesia.

| Name | E-mail | ORCID |
|---|---|---|
| Iut Tri Utami (corresponding author) | triutami@live.undip.ac.id | [0000-0002-0162-2667](https://orcid.org/0000-0002-0162-2667) |
| Prajna Pramita Izati | prajnapramitaizati@lecturer.undip.ac.id | [0009-0000-9486-9900](https://orcid.org/0009-0000-9486-9900) |
| Hasbi Yasin | hasbiyasin@live.undip.ac.id | [0000-0002-4887-9646](https://orcid.org/0000-0002-4887-9646) |

## Citation

See [CITATION.cff](CITATION.cff). Please cite the article and BPS-Statistics Indonesia as the source of the data.

## License

Code: MIT (see [LICENSE](LICENSE)). Data: compiled from BPS publications; cite BPS when reusing them.
