# Cross-check of the main Python results with the R packages cluster, fpc and mclust.
# Run from the repository root after the notebook:  Rscript R/crosscheck.R
suppressMessages({library(cluster); library(fpc); library(mclust)})
df   <- read.csv(if (file.exists("data/panel_data_corrected.csv")) "data/panel_data_corrected.csv" else "panel_data_corrected.csv")
inds <- c("PDRB","Kemiskinan","Sanitasi","KontribusiIndustri","PertumbuhanIndustri","JumlahIndustri","TPAK","TPT","IPM")
regs <- unique(df$Kabupaten_Kota)
ols  <- function(x, y) { ok <- is.finite(y); unname(coef(lm(y[ok] ~ x[ok]))[2]) }
ts   <- function(x, y) { ok <- is.finite(y); x <- x[ok]; y <- y[ok]; p <- combn(length(x), 2)
                         median((y[p[2,]] - y[p[1,]]) / (x[p[2,]] - x[p[1,]])) }
feat <- function(f) scale(t(sapply(regs, function(r) { s <- df[df$Kabupaten_Kota == r, ]
  sapply(inds, function(v) { y <- s[[v]]; if (v %in% c("PDRB","JumlahIndustri")) y <- log(y); f(s$Tahun, y) }) })))
Z <- feat(ols); d <- dist(Z); set.seed(123)
p  <- pam(Z, 2)$clustering; km <- kmeans(Z, 2, nstart = 50)$cluster
w  <- cutree(hclust(d, "ward.D2"), 2); g <- Mclust(Z, G = 2, modelNames = "VII", verbose = FALSE)
gb <- Mclust(Z, G = 2, verbose = FALSE)      # covariance structure chosen by BIC
for (a in list(PAM = p, KMeans = km, Ward = w, GMM = g$classification))
  cat("sizes", table(a), "| silhouette", round(mean(silhouette(a, d)[, 3]), 3), "| CH", round(cluster.stats(d, a)$ch, 2),
      "| ARI with PAM", round(adjustedRandIndex(a, p), 2), "\n")
cat("BIC-selected GMM:", gb$modelName, "sizes", table(gb$classification), "| Theil-Sen ARI:", round(adjustedRandIndex(p, pam(feat(ts), 2)$clustering), 2), "\n")
gap <- clusGap(Z, FUNcluster = function(x, k) list(cluster = pam(x, k)$clustering), K.max = 8, B = 500, d.power = 2, verbose = FALSE)
cat("Gap statistic k =", maxSE(gap$Tab[, "gap"], gap$Tab[, "SE.sim"], "Tibs2001SEmax"), "\n")
for (k in 2:7) cat("k =", k, "mean Jaccard", round(mean(clusterboot(Z, B = 500, clustermethod = pamkCBI, k = k, seed = 123, count = FALSE)$bootmean), 3), "\n")
