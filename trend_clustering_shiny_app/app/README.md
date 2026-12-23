# Trend-Based Clustering Dashboard : Central Java

An interactive R Shiny companion to *A Validation Framework for Trend-Based Clustering of Regional Development: Multi-Algorithm Agreement and Bootstrap Stability*.

## Scope and relationship to the revised article

The bundled dataset is the first-compiled panel, identical to the repository-level `data/panel_data.csv`. This exploratory application does not reproduce all revised article analyses. The revised notebook uses the corrected panel and reports a 22/13 PAM partition, rather than the historical 21/14 partition. See the [repository README](../../README.md) and [data documentation](../../data/README.md).

## Quick start

Install R (4.1 or later) and optionally RStudio. Open this directory as the working directory. In the R console run:

```r
source("install_dependencies.R")
shiny::runApp(".", launch.browser = TRUE)
```

Alternatively open `app.R` in RStudio and select **Run App** after installing dependencies. Internet access is required for initial package installation. The application does not install packages at runtime.

## Deploy online

Upload this directory, including `data/`, to GitHub. In [Posit Connect Cloud](https://connect.posit.cloud/), connect your GitHub account, select the repository and branch, and select the application directory containing `app.R`. If the directory is nested, select that directory rather than the repository root. Review the build log and test all tabs before sharing the generated URL. Hosting availability and limits depend on your account.

Alternatively, configure your hosting account in RStudio using the provider's instructions, install `rsconnect`, and run `rsconnect::deployApp(appDir = ".")` from this directory. Never commit account tokens or secrets. For anonymous review, verify that the public URL and content do not identify the authors.

## User guide

1. **Data & Setup:** use the bundled data or upload a CSV with one row per region-year. The bundled region and year mapping is fixed automatically. For uploaded data, select distinct region and numeric year columns, at least two numeric indicators, policy directions and optional log transformations. Log-transformed observations must be positive.
2. Select the number of clusters (default 2) and bootstrap replications (default 500). Click **Run Analysis**. Rerun after changing settings.
3. **Trend Extraction:** inspect OLS slopes and standardized slopes.
4. **Cluster Number Selection:** compare PAM and Ward.D2 using silhouette, Davies-Bouldin and Calinski-Harabasz; inspect the PAM gap statistic (50 reference simulations).
5. **Algorithm Comparison:** compare PAM, CLARA, K-means, Ward.D2, complete linkage, average linkage and GMM. Unavailable GMM results are marked missing.
6. **Algorithm Agreement:** inspect pairwise adjusted Rand indices (ARI); negative values are retained.
7. **Bootstrap Stability:** inspect clusterwise mean Jaccard similarity for PAM, Ward and K-means, and a percentile interval of bootstrap mean silhouette values (at most 500 resamples).
8. **Cluster Typology & Profiles:** inspect PCA, raw and standardized mean slopes, policy-oriented standardized profiles and cluster membership.
9. **Sensitivity:** compare OLS and Theil-Sen PAM partitions at the same k.

## Dataset and missing values

The bundled CSV contains 175 rows, 35 Central Java regencies/cities, five years (2020-2024), and nine indicators. The original column names and values are preserved. Industrial sector contribution has 70 missing observations (two per region); all other columns have no missing values. Slopes use available finite year-indicator pairs, without imputation. Each region/indicator requires an estimable slope; zero-variance slopes cannot be standardized. Source provenance, units and redistribution permission should be confirmed against the paper before public release.

| CSV key | Display label | Default log | Default direction |
|---|---|---|---|
| PDRB | Gross Regional Domestic Product (GRDP) | Yes | +1 |
| Kemiskinan | Poverty Rate | No | -1 |
| Sanitasi | Access to Adequate Sanitation | No | +1 |
| KontribusiIndustri | Industrial Sector Contribution | No | +1 |
| PertumbuhanIndustri | Industrial Growth | No | +1 |
| JumlahIndustri | Number of Industrial Establishments | Yes | +1 |
| TPAK | Labor Force Participation Rate | No | +1 |
| TPT | Open Unemployment Rate | No | -1 |
| IPM | Human Development Index | No | +1 |

## Methodological notes

OLS slopes are standardized by column before clustering. Theil-Sen uses median pairwise slopes. Policy directions are applied to an additional descriptive profile only; sign reversal does not change Euclidean distances. Positive oriented z-slopes indicate relatively favorable trends, not necessarily absolute improvement. Davies-Bouldin is implemented manually; Calinski-Harabasz and cluster bootstrap use `fpc`. Higher silhouette and Calinski-Harabasz and lower Davies-Bouldin are preferred; ARI measures partition agreement, not accuracy. The gap statistic can select k=1. Cluster labels are arbitrary. The bootstrap silhouette interval describes the resampling procedure, not a formal population confidence guarantee. The random seed is reset to 123 for each analysis; package versions and RNG implementation can still affect results.

The original README reported a 21/14 partition, identical PAM-CLARA partitions, PAM-K-means ARI approximately 0.68, Davies-Bouldin optimum k=7, gap optimum k=1 and Jaccard approximately 0.75-0.80. These are historical comparison targets, not verified results of this revision. Compare with the final manuscript and actual application outputs before publication.

## Files

- `app.R`: Shiny UI and server.
- `data/panel_data.csv`: unchanged original data.
- `install_dependencies.R`: local package installation and version reporting.
- `README.md`: this guide.
- `CHANGELOG.md`: changes and verification limitations.
- `DEPLOYMENT_CHECKLIST.md`: release checks.

## Live dashboard

Add the actual deployment URL here after successful testing. No live deployment has been created by this package.

## Reviewer edition

The Setup tab fixes bundled data mapping to `Kabupaten_Kota` and `Tahun`. The eight tabs are Setup, Trends, Select k, Algorithms, Agreement, Stability, Profiles and Sensitivity. Run status and validation errors appear on Setup. The default analysis is not automatically executed.
