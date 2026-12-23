# ==============================================================================
#  TREND-BASED DEVELOPMENT CLUSTERING — Kabupaten/Kota Jawa Tengah 2020-2024
#  Analysis of the FIRST SUBMITTED VERSION of the article (R; also defines the Shiny dashboard).
#  The revised article is produced by trend_clustering_revision.ipynb.
#  Data  : jateng_panel_2020_2024_full.csv  (panel LONG, 35 kab/kota x 5 tahun)
#  Alur  : (1) slope tiap indikator  (2) K-Medoids / Hierarchical pada slope-z
#          (3) validasi k: Silhouette, Davies-Bouldin, Calinski-Harabasz
#          (4) panel regression FE/RE untuk faktor penentu IPM
#              (mengecualikan komponen penyusun IPM)
#          (5) policy matrix per-cluster
# ==============================================================================

## 0. PACKAGES -----------------------------------------------------------------
set.seed(42)
options(timeout = 600)
pkg <- c("tidyverse","cluster","factoextra","fpc","clusterSim",
         "plm","lmtest","car","sandwich")
baru <- pkg[!pkg %in% rownames(installed.packages())]
if (length(baru)) install.packages(baru, type = "binary")   # install yang belum ada
invisible(lapply(pkg, library, character.only = TRUE))
library(dplyr)                                     # pastikan %>% + select/filter dplyr aktif
## 1. BACA DATA ----------------------------------------------------------------
# Sesuaikan path bila perlu.
# Run from the repository root: the script reads data/panel_data.csv (the panel as first compiled).
path_data <- "data/panel_data.csv"
if (!file.exists(path_data)) path_data <- "jateng_panel_2020_2024_full.csv"
# Semua output ditaruh dalam SATU folder khusus (dibuat otomatis) di working directory.
dir_out   <- file.path(ifelse(dirname(path_data) == ".", getwd(), dirname(path_data)),
                        "output_trend_clustering_jateng")
if (!dir.exists(dir_out)) dir.create(dir_out, recursive = TRUE)
cat("Folder output:", dir_out, "\n")

df <- read.csv(path_data, stringsAsFactors = FALSE, check.names = FALSE)
df$Tahun <- as.integer(df$Tahun)
df <- df[order(df$Kabupaten_Kota, df$Tahun), ]
cat("Dimensi panel:", nrow(df), "baris x", ncol(df), "kolom |",
    length(unique(df$Kabupaten_Kota)), "kab/kota,",
    length(unique(df$Tahun)), "tahun\n")

## 2. KONFIGURASI VARIABEL -----------------------------------------------------
# Semua indikator numerik yang tersedia.
indikator <- c("PDRB","Kemiskinan","Sanitasi","KontribusiIndustri",
               "PertumbuhanIndustri","JumlahIndustri","TPAK","TPT","IPM")

# Variabel berskala besar & positif -> slope dihitung pada log (interpretasi:
# laju pertumbuhan tahunan), sehingga setara dg indikator persentase.
log_vars  <- c("PDRB","JumlahIndustri")

# Arah "baik": +1 = makin tinggi makin baik, -1 = makin rendah makin baik.
# Dipakai di policy matrix untuk menilai apakah tren memperbaiki pembangunan.
arah <- c(PDRB = 1, Kemiskinan = -1, Sanitasi = 1, KontribusiIndustri = 1,
          PertumbuhanIndustri = 1, JumlahIndustri = 1, TPAK = 1, TPT = -1, IPM = 1)

# Indikator yang dipakai untuk MEMBENTUK cluster.
# Default: seluruh indikator (tren pembangunan menyeluruh).
# Jika ingin cluster hanya mencerminkan PENGGERAK (bukan outcome), buang "IPM".
vars_cluster <- indikator                      # atau: setdiff(indikator, "IPM")

# ---- KOMPONEN PENYUSUN IPM (untuk dikecualikan di regresi, langkah 4) --------
# IPM-BPS disusun dari: Umur Harapan Hidup (kesehatan); Harapan Lama Sekolah &
# Rata-rata Lama Sekolah (pendidikan); Pengeluaran per Kapita Disesuaikan
# (standar hidup). KETIGA komponen ini TIDAK ADA di dataset, sehingga tidak ada
# prediktor yang secara aritmetik menyusun IPM.
# Catatan: PDRB adalah sisi PRODUKSI, bukan komponen IPM (yg dipakai IPM adalah
# pengeluaran/konsumsi per kapita). PDRB dibiarkan sebagai prediktor. Bila
# reviewer meminta kehati-hatian ekstra, pindahkan "PDRB" ke daftar di bawah.
komponen_ipm <- c()                            # mis. c("PDRB") bila ingin dibuang

## ============================================================================
## LANGKAH 1 — HITUNG SLOPE TIAP INDIKATOR (bukan nilai mentah)
## ============================================================================
# Slope = koefisien tren linier tiap indikator terhadap Tahun, per kab/kota.
hitung_slope <- function(y, x) {
  ok <- is.finite(y) & is.finite(x)
  if (sum(ok) < 2) return(NA_real_)            # perlu >=2 titik
  unname(coef(lm(y[ok] ~ x[ok]))[2])
}

# Terapkan log pada variabel skala besar sebelum menghitung slope.
df_tr <- df
for (v in log_vars) df_tr[[v]] <- log1p(df_tr[[v]])


slope_df <- df_tr %>%
  group_by(Kabupaten_Kota) %>%
  summarise(across(all_of(indikator), ~ hitung_slope(.x, Tahun)),
            .groups = "drop") %>%
  as.data.frame()
rownames(slope_df) <- slope_df$Kabupaten_Kota

# Beri nama informatif pd kolom yg di-log (slope log ~ laju pertumbuhan)
names(slope_df)[names(slope_df) %in% log_vars] <-
  paste0(log_vars, "_growth")
map_kolom <- setNames(names(slope_df)[-1],
                      indikator)               # indikator asli -> nama kolom slope

cat("\n[Langkah 1] Matriks slope:", nrow(slope_df), "wilayah x",
    length(indikator), "indikator (NA:", sum(is.na(slope_df[,-1])), ")\n")

## ============================================================================
## LANGKAH 2 — K-MEDOIDS / HIERARCHICAL PADA SLOPE YANG DISTANDARDISASI
## ============================================================================
kol_cluster <- unname(map_kolom[vars_cluster])          # kolom slope utk cluster
S  <- as.matrix(slope_df[, kol_cluster, drop = FALSE])

# Imputasi median bila ada NA sisa (agar jarak terdefinisi)
for (j in seq_len(ncol(S)))
  if (any(is.na(S[,j]))) S[is.na(S[,j]), j] <- median(S[,j], na.rm = TRUE)

Sz <- scale(S)                                          # STANDARDISASI (z-score)
d  <- dist(Sz, method = "euclidean")

## ============================================================================
## LANGKAH 3 — VALIDASI JUMLAH CLUSTER (Silhouette, Davies-Bouldin, Calinski-H.)
## ============================================================================
# Hitung ketiga indeks utk PAM (K-Medoids) & Ward (Hierarchical), k = 2..8.
metrik_validasi <- function(Xz, cl, dd) {
  cl  <- as.integer(as.factor(cl))
  if (length(unique(cl)) < 2) return(c(Sil = NA, DB = NA, CH = NA))
  cs  <- fpc::cluster.stats(dd, cl)
  db  <- clusterSim::index.DB(Xz, cl)$DB
  c(Sil = round(cs$avg.silwidth, 3),
    DB  = round(db, 3),
    CH  = round(cs$ch, 2))
}

k_range <- 2:8
tab_val <- lapply(k_range, function(k) {
  pam_cl  <- pam(Sz, k = k, metric = "euclidean")$clustering
  ward_cl <- cutree(hclust(d, method = "ward.D2"), k)
  rbind(
    data.frame(Metode = "PAM (K-Medoids)", k = k,
               t(metrik_validasi(Sz, pam_cl,  d))),
    data.frame(Metode = "Ward (Hierarchical)", k = k,
               t(metrik_validasi(Sz, ward_cl, d)))
  )
}) %>% bind_rows()

cat("\n[Langkah 3] Validasi jumlah cluster (Sil^ tinggi baik, DBv rendah baik, CH^ tinggi baik):\n")
print(tab_val, row.names = FALSE)

# Pemilihan k otomatis via konsensus peringkat (per metode):
#   rank Silhouette (desc) + rank CH (desc) + rank DB (asc) -> skor terkecil menang.
pilih_k <- tab_val %>%
  group_by(Metode) %>%
  mutate(skor = rank(-Sil) + rank(-CH) + rank(DB)) %>%
  slice_min(skor, n = 1, with_ties = FALSE) %>%
  ungroup()
cat("\nUsulan k terbaik per metode:\n"); print(as.data.frame(pilih_k), row.names = FALSE)

# Metode & k final = yang skor konsensusnya terbaik (Silhouette sbg pemecah seri).
final <- pilih_k %>% arrange(skor, -Sil) %>% slice(1)
metode_final <- final$Metode
K            <- final$k
cat(sprintf("\n>> Solusi final dipilih: %s dengan k = %d\n", metode_final, K))

## ============================================================================
## LANGKAH 2 (final) — FIT CLUSTERING PADA k TERPILIH
## ============================================================================
pam_fit  <- pam(Sz, k = K, metric = "euclidean")
ward_fit <- hclust(d, method = "ward.D2")
ward_cl  <- cutree(ward_fit, K)

cluster_final <- if (grepl("PAM", metode_final)) pam_fit$clustering else ward_cl
slope_df$Cluster <- factor(cluster_final)

# Simpan kedua solusi utk perbandingan
slope_df$Cluster_PAM  <- factor(pam_fit$clustering)
slope_df$Cluster_Ward <- factor(ward_cl)

# Tabel keanggotaan
anggota <- split(slope_df$Kabupaten_Kota, slope_df$Cluster)
cat("\nAnggota tiap cluster (solusi final):\n"); print(anggota)

## ---- PROFIL CLUSTER ---------------------------------------------------------
# (a) Profil SLOPE rata-rata per cluster (karakter tren pembangunan)
profil_slope <- slope_df %>%
  group_by(Cluster) %>%
  summarise(n = n(),
            across(all_of(kol_cluster), ~ round(mean(.x, na.rm = TRUE), 4)),
            .groups = "drop")
cat("\nProfil rata-rata SLOPE per cluster:\n")
print(as.data.frame(profil_slope), row.names = FALSE)

# (b) Profil LEVEL 2024 per cluster (posisi terkini)
select    <- dplyr::select
filter    <- dplyr::filter
summarise <- dplyr::summarise
mutate    <- dplyr::mutate
level_2024 <- df %>% filter(Tahun == max(Tahun)) %>%
  select(Kabupaten_Kota, all_of(indikator)) %>%
  left_join(slope_df %>% select(Kabupaten_Kota, Cluster), by = "Kabupaten_Kota")
profil_level <- level_2024 %>%
  group_by(Cluster) %>%
  summarise(across(all_of(indikator), ~ round(mean(.x, na.rm = TRUE), 2)),
            .groups = "drop")
cat("\nProfil rata-rata LEVEL 2024 per cluster:\n")
print(as.data.frame(profil_level), row.names = FALSE)

## ---- VISUALISASI ------------------------------------------------------------
p_sil <- fviz_nbclust(Sz, pam, method = "silhouette", k.max = 8) +
  labs(title = "Pemilihan k (Silhouette, PAM)")
ggsave(file.path(dir_out, "01_pemilihan_k.png"), p_sil, width = 6, height = 4, dpi = 150)

p_dend <- fviz_dend(ward_fit, k = K, rect = TRUE, cex = .6,
                    main = "Dendrogram Ward (slope terstandardisasi)")
ggsave(file.path(dir_out, "02_dendrogram.png"), p_dend, width = 8, height = 5, dpi = 150)

p_clus <- fviz_cluster(list(data = Sz, cluster = cluster_final),
                       repel = TRUE, geom = "point",
                       main = paste("Trend-Based Clustering —", metode_final))
ggsave(file.path(dir_out, "03_cluster_map.png"), p_clus, width = 7, height = 5, dpi = 150)

## ============================================================================
## LANGKAH 4 — PANEL REGRESSION (FIXED / RANDOM EFFECTS): FAKTOR PENENTU IPM
##             (mengecualikan seluruh komponen penyusun IPM)
## ============================================================================
# Siapkan data panel. PDRB & JumlahIndustri di-log (interpretasi elastisitas).
pdat <- df %>%
  mutate(log_PDRB = log(PDRB),
         log_JumlahIndustri = log(JumlahIndustri))

# Kandidat prediktor = semua indikator KECUALI IPM & komponen penyusun IPM.
prediktor_semua <- c("log_PDRB","Kemiskinan","Sanitasi","PertumbuhanIndustri",
                     "log_JumlahIndustri","TPAK","TPT","KontribusiIndustri")
# buang prediktor yg ditandai sbg komponen IPM (mis. jika PDRB dimasukkan ke daftar)
buang <- unique(c(komponen_ipm,
                  paste0("log_", intersect(komponen_ipm, log_vars))))
prediktor_semua <- setdiff(prediktor_semua, buang)

# Dua spesifikasi:
#  MODEL A (utama)  : tanpa KontribusiIndustri -> panel SEIMBANG (175 obs)
#  MODEL B (alt)    : dengan KontribusiIndustri -> panel TAK SEIMBANG (2022-2024)
prediktor_A <- setdiff(prediktor_semua, "KontribusiIndustri")
prediktor_B <- prediktor_semua

pd <- pdata.frame(pdat, index = c("Kabupaten_Kota","Tahun"))

fit_panel <- function(pd, prediktor, label) {
  f  <- as.formula(paste("IPM ~", paste(prediktor, collapse = " + ")))
  pool <- plm(f, data = pd, model = "pooling")
  fe   <- plm(f, data = pd, model = "within",  effect = "individual")
  re   <- plm(f, data = pd, model = "random",  effect = "individual")

  # Uji pemilihan model
  haus <- tryCatch(phtest(fe, re),      error = function(e) NULL)  # FE vs RE
  fef  <- tryCatch(pFtest(fe, pool),    error = function(e) NULL)  # ada efek individu?
  bplm <- tryCatch(plmtest(pool, type = "bp"), error = function(e) NULL) # RE vs pooled

  cat(sprintf("\n================ %s ================\n", label))
  cat("Jumlah observasi terpakai:", nobs(fe), "\n")
  cat("\n-- Fixed Effects (within), robust SE (Arellano) --\n")
  print(coeftest(fe, vcov = vcovHC(fe, method = "arellano", type = "HC3")))
  cat("\n-- Random Effects --\n")
  print(coeftest(re, vcov = vcovHC(re, type = "HC3")))
  if (!is.null(haus)) cat(sprintf("\nHausman test (FE vs RE): p = %.4f -> %s\n",
        haus$p.value, ifelse(haus$p.value < .05, "pakai FIXED effects",
                                                 "pakai RANDOM effects")))
  if (!is.null(fef))  cat(sprintf("F test efek individu (FE vs Pooled): p = %.4f\n", fef$p.value))
  if (!is.null(bplm)) cat(sprintf("Breusch-Pagan LM (RE vs Pooled): p = %.4f\n", bplm$p.value))

  model_terpilih <- if (!is.null(haus) && haus$p.value < .05) fe else re
  list(pool = pool, fe = fe, re = re, pilih = model_terpilih,
       hausman = haus, formula = f, prediktor = prediktor)
}

## --- Diagnostik multikolinearitas (VIF) sebelum interpretasi ---
vif_check <- car::vif(lm(as.formula(paste("IPM ~", paste(prediktor_B, collapse = " + "))),
                        data = pdat))
cat("\n[Langkah 4] VIF prediktor (waspada bila > 10):\n"); print(round(vif_check, 2))

resA <- fit_panel(pd, prediktor_A, "MODEL A — panel seimbang (tanpa KontribusiIndustri)")
resB <- fit_panel(pd, prediktor_B, "MODEL B — dengan KontribusiIndustri (2022-2024)")

## --- FAKTOR PALING BERPENGARUH: koefisien BETA (terstandardisasi) ------------
# Skala prediktor & IPM di-standardisasi -> |beta| lebih besar = lebih berpengaruh.
beta_ranking <- function(res, pdat_raw) {
  vars_std <- c("IPM", res$prediktor)
  dd <- pdat_raw
  dd[vars_std] <- scale(dd[vars_std])
  pz <- pdata.frame(dd, index = c("Kabupaten_Kota","Tahun"))
  m  <- plm(res$formula,
            data = pz,
            model = if (!is.null(res$hausman) && res$hausman$p.value < .05) "within" else "random",
            effect = "individual")
  co <- coef(m); co <- co[names(co) != "(Intercept)"]
  data.frame(Faktor = names(co),
             Beta_terstandardisasi = round(as.numeric(co), 4),
             Pengaruh_abs = round(abs(as.numeric(co)), 4)) %>%
    arrange(desc(Pengaruh_abs))
}
rank_A <- beta_ranking(resA, pdat)
cat("\n>> Peringkat faktor penentu IPM (MODEL A, beta terstandardisasi):\n")
print(rank_A, row.names = FALSE)

## ============================================================================
## LANGKAH 5 — POLICY MATRIX PER-CLUSTER
## ============================================================================
# Untuk tiap cluster & indikator: apakah TREN memperbaiki pembangunan?
#   skor_arah = mean(slope) x arah  ->  >0 membaik, <0 memburuk/prioritas.
# Digabung dg posisi LEVEL 2024 (di atas/bawah rata-rata provinsi) => kuadran.
rata_prov_2024 <- df %>% filter(Tahun == max(Tahun)) %>%
  summarise(across(all_of(indikator), ~ mean(.x, na.rm = TRUE)))

status_tren <- profil_slope %>%
  pivot_longer(all_of(kol_cluster), names_to = "kolom", values_to = "slope") %>%
  mutate(Indikator = names(map_kolom)[match(kolom, map_kolom)],
         arah = arah[Indikator],
         skor_arah = slope * arah,
         Tren = case_when(abs(skor_arah) < 1e-6 ~ "Stagnan",
                          skor_arah > 0        ~ "Membaik",
                          TRUE                 ~ "Memburuk"))

status_level <- level_2024 %>%
  pivot_longer(all_of(indikator), names_to = "Indikator", values_to = "level") %>%
  group_by(Cluster, Indikator) %>%
  summarise(level_cluster = mean(level, na.rm = TRUE), .groups = "drop") %>%
  mutate(rata_prov = as.numeric(rata_prov_2024[Indikator][1,]),
         Posisi = ifelse((level_cluster - rata_prov) * arah[Indikator] >= 0,
                         "Di atas rata-rata", "Di bawah rata-rata"))

policy_matrix <- status_tren %>%
  select(Cluster, Indikator, slope, skor_arah, Tren) %>%
  left_join(status_level %>% select(Cluster, Indikator, level_cluster, Posisi),
            by = c("Cluster","Indikator")) %>%
  mutate(Kuadran = case_when(
           Tren == "Membaik"  & Posisi == "Di atas rata-rata" ~ "Pertahankan (unggul & menanjak)",
           Tren == "Membaik"  & Posisi == "Di bawah rata-rata" ~ "Percepat (tertinggal tapi menanjak)",
           Tren != "Membaik"  & Posisi == "Di atas rata-rata" ~ "Jaga (unggul tapi melemah)",
           TRUE                                                ~ "PRIORITAS INTERVENSI (tertinggal & melemah)"),
         Prioritas = ifelse(grepl("PRIORITAS", Kuadran), "TINGGI",
                     ifelse(grepl("Percepat|Jaga", Kuadran), "SEDANG", "RENDAH"))) %>%
  arrange(Cluster, factor(Prioritas, c("TINGGI","SEDANG","RENDAH")), Indikator)

cat("\n[Langkah 5] Policy matrix per-cluster (ringkas):\n")
print(as.data.frame(policy_matrix %>%
        select(Cluster, Indikator, Tren, Posisi, Prioritas, Kuadran)),
      row.names = FALSE)

# Ringkasan fokus kebijakan tiap cluster: daftar indikator prioritas tinggi.
fokus_cluster <- policy_matrix %>%
  filter(Prioritas == "TINGGI") %>%
  group_by(Cluster) %>%
  summarise(Fokus_Prioritas = paste(Indikator, collapse = ", "), .groups = "drop")
cat("\nFokus prioritas kebijakan tiap cluster:\n")
print(as.data.frame(fokus_cluster), row.names = FALSE)

## ============================================================================
## SIMPAN SELURUH OUTPUT
## ============================================================================
write.csv(slope_df,       file.path(dir_out, "hasil_slope_dan_cluster.csv"), row.names = FALSE)
write.csv(tab_val,        file.path(dir_out, "validasi_jumlah_cluster.csv"), row.names = FALSE)
write.csv(profil_slope,   file.path(dir_out, "profil_slope_per_cluster.csv"), row.names = FALSE)
write.csv(profil_level,   file.path(dir_out, "profil_level2024_per_cluster.csv"), row.names = FALSE)
write.csv(rank_A,         file.path(dir_out, "ranking_faktor_IPM.csv"), row.names = FALSE)
write.csv(policy_matrix,  file.path(dir_out, "policy_matrix_per_cluster.csv"), row.names = FALSE)

## ============================================================================
## LANGKAH 6 — PERBANDINGAN ALGORITMA CLUSTERING
## ============================================================================
# Semua algoritma dipaksa menghasilkan K cluster (K = hasil konsensus Langkah 3)
# agar perbandingan adil. Data yang dipakai = slope terstandardisasi (Sz).
if (!requireNamespace("mclust", quietly = TRUE))
  install.packages("mclust", type = "binary")
suppressPackageStartupMessages(library(mclust))

## 6.1 Fungsi metrik validasi internal ----------------------------------------
# Silhouette^ tinggi baik | Dunn^ tinggi baik | Davies-Bouldin v rendah baik |
# Calinski-Harabasz^ tinggi baik.
metrik_internal <- function(Xz, cl, dd) {
  cl <- as.integer(as.factor(cl))
  if (length(unique(cl)) < 2)
    return(c(Silhouette = NA, Dunn = NA, DaviesBouldin = NA, CalinskiHarabasz = NA))
  cs <- fpc::cluster.stats(dd, cl)
  db <- clusterSim::index.DB(Xz, cl)$DB
  c(Silhouette       = round(cs$avg.silwidth, 3),
    Dunn             = round(cs$dunn, 3),
    DaviesBouldin    = round(db, 3),
    CalinskiHarabasz = round(cs$ch, 2))
}

## 6.2 Jalankan tiap algoritma pada K final -----------------------------------
set.seed(42)
algos <- list()
algos[["PAM (K-Medoids)"]]  <- cluster::pam(Sz, k = K, metric = "euclidean")$clustering
algos[["Ward.D2"]]          <- cutree(hclust(d, method = "ward.D2"), K)
algos[["Complete linkage"]] <- cutree(hclust(d, method = "complete"), K)
algos[["Average linkage"]]  <- cutree(hclust(d, method = "average"),  K)
algos[["K-Means"]]          <- kmeans(Sz, centers = K, nstart = 50, iter.max = 100)$cluster
algos[["CLARA"]]            <- cluster::clara(Sz, k = K, metric = "euclidean",
                                              samples = 50, pamLike = TRUE)$clustering
# Model-based (Gaussian Mixture) — jumlah komponen dipaksa = K
gmm <- tryCatch(mclust::Mclust(Sz, G = K, verbose = FALSE), error = function(e) NULL)
if (!is.null(gmm)) algos[["GMM (model-based)"]] <- gmm$classification

## 6.3 Tabel perbandingan metrik ----------------------------------------------
comparison_tab <- do.call(rbind, lapply(names(algos), function(nm) {
  data.frame(Algoritma = nm, k = K,
             t(metrik_internal(Sz, algos[[nm]], d)),
             check.names = FALSE)
}))
rownames(comparison_tab) <- NULL

# Skor konsensus peringkat (kecil = lebih baik) untuk ranking algoritma.
comparison_tab <- comparison_tab %>%
  mutate(Skor_konsensus = rank(-Silhouette, na.last = "keep") +
                          rank(-Dunn,       na.last = "keep") +
                          rank( DaviesBouldin, na.last = "keep") +
                          rank(-CalinskiHarabasz, na.last = "keep")) %>%
  arrange(Skor_konsensus)

cat("\n[Langkah 6] Perbandingan algoritma clustering (k =", K, "):\n")
print(comparison_tab, row.names = FALSE)
cat(sprintf("\n>> Algoritma terbaik menurut konsensus metrik: %s\n",
            comparison_tab$Algoritma[1]))

## 6.4 Kesepakatan antar-algoritma: Adjusted Rand Index (ARI) ------------------
# ARI = 1 identik, ~0 acak. Menunjukkan seberapa mirip partisi antar algoritma.
nm_algo <- names(algos)
ari_mat <- matrix(NA_real_, length(nm_algo), length(nm_algo),
                  dimnames = list(nm_algo, nm_algo))
for (i in seq_along(nm_algo))
  for (j in seq_along(nm_algo))
    ari_mat[i, j] <- round(mclust::adjustedRandIndex(algos[[i]], algos[[j]]), 3)

cat("\n[Langkah 6] Matriks kesepakatan Adjusted Rand Index (ARI):\n")
print(ari_mat)

# Kesepakatan tiap algoritma terhadap SOLUSI FINAL (Langkah 3).
ari_vs_final <- sapply(algos, function(cl)
  round(mclust::adjustedRandIndex(cl, as.integer(cluster_final)), 3))
cat("\nARI tiap algoritma vs solusi final (", metode_final, "):\n", sep = "")
print(sort(ari_vs_final, decreasing = TRUE))

## 6.5 Tabel keanggotaan tiap wilayah menurut semua algoritma ------------------
keanggotaan_algo <- data.frame(
  Kabupaten_Kota = slope_df$Kabupaten_Kota,
  as.data.frame(lapply(algos, as.integer), check.names = FALSE),
  check.names = FALSE
)

## ============================================================================
## LANGKAH 7 — UJI STABILITAS CLUSTER (Bootstrap Jaccard / clusterboot)
## ============================================================================
# Data di-resample (bootstrap) B kali, clustering diulang, lalu diukur kemiripan
# (indeks Jaccard) tiap cluster asli dengan hasil resample.
#   Jaccard >= 0.85  : sangat stabil          0.75-0.85 : stabil
#   0.60-0.75        : cukup (ada pola nyata)  < 0.60   : lemah/terurai
B_boot <- 500

set.seed(42)
stab_pam <- fpc::clusterboot(
  Sz, B = B_boot, bootmethod = "boot",
  clustermethod = fpc::claraCBI, usepam = TRUE, k = K,
  seed = 42, count = FALSE)

set.seed(42)
stab_ward <- fpc::clusterboot(
  d, distances = TRUE, B = B_boot, bootmethod = "boot",
  clustermethod = fpc::disthclustCBI, method = "ward.D2", k = K, cut = "number",
  seed = 42, count = FALSE)

set.seed(42)
stab_km <- fpc::clusterboot(
  Sz, B = B_boot, bootmethod = "boot",
  clustermethod = fpc::kmeansCBI, k = K,
  seed = 42, count = FALSE)

## 7.1 Ringkas hasil stabilitas ------------------------------------------------
interp_jaccard <- function(j)
  cut(j, breaks = c(-Inf, 0.60, 0.75, 0.85, Inf),
      labels = c("Lemah/terurai", "Cukup stabil", "Stabil", "Sangat stabil"),
      right = FALSE)

ringkas_boot <- function(sb, nama) {
  data.frame(Algoritma      = nama,
             Cluster        = seq_along(sb$bootmean),
             Jaccard        = round(sb$bootmean, 3),
             Kali_terurai   = sb$bootbrd,      # berapa kali cluster "hilang"
             Kali_terekover = sb$bootrecover,  # berapa kali ter-recover baik
             Interpretasi   = interp_jaccard(sb$bootmean))
}

stab_summary <- bind_rows(
  ringkas_boot(stab_pam,  "PAM (K-Medoids)"),
  ringkas_boot(stab_ward, "Ward.D2"),
  ringkas_boot(stab_km,   "K-Means")
)
cat("\n[Langkah 7] Stabilitas per cluster (bootstrap Jaccard, B =", B_boot, "):\n")
print(stab_summary, row.names = FALSE)

# Stabilitas rata-rata tiap algoritma (ringkasan tingkat solusi).
stab_algo <- stab_summary %>%
  group_by(Algoritma) %>%
  summarise(Jaccard_rata2  = round(mean(Jaccard), 3),
            Cluster_stabil = sum(Jaccard >= 0.75),
            n_cluster      = n(), .groups = "drop") %>%
  arrange(desc(Jaccard_rata2))
cat("\nStabilitas rata-rata per algoritma (Jaccard >= 0.75 dianggap stabil):\n")
print(as.data.frame(stab_algo), row.names = FALSE)

## Simpan output Langkah 6-7 ---------------------------------------------------
write.csv(comparison_tab,          file.path(dir_out, "perbandingan_algoritma.csv"),    row.names = FALSE)
write.csv(as.data.frame(ari_mat),  file.path(dir_out, "kesepakatan_ARI.csv"),           row.names = TRUE)
write.csv(keanggotaan_algo,        file.path(dir_out, "keanggotaan_per_algoritma.csv"), row.names = FALSE)
write.csv(stab_summary,            file.path(dir_out, "uji_stabilitas_cluster.csv"),    row.names = FALSE)
write.csv(stab_algo,               file.path(dir_out, "uji_stabilitas_ringkas.csv"),    row.names = FALSE)

# Bundle seluruh objek (untuk reproduksi / dashboard).
save(slope_df, Sz, d, K, metode_final, cluster_final, kol_cluster, map_kolom,
     indikator, arah, profil_slope, profil_level, level_2024, policy_matrix,
     fokus_cluster, rank_A, tab_val,
     comparison_tab, ari_mat, ari_vs_final, keanggotaan_algo,
     stab_summary, stab_algo,
     file = file.path(dir_out, "dashboard_bundle.RData"))

## ============================================================================
## LANGKAH 8 — DASHBOARD INTERAKTIF (Shiny)
## ============================================================================
# Didefinisikan sebagai FUNGSI supaya menjalankan script tidak otomatis memblokir
# sesi R. Setelah seluruh analisis selesai, buka dashboard dengan mengetik:
#     jalankan_dashboard()
jalankan_dashboard <- function() {
  pkg_dash <- c("shiny","shinydashboard","DT","plotly","ggplot2","dplyr","tidyr","scales")
  for (p in pkg_dash)
    if (!requireNamespace(p, quietly = TRUE)) install.packages(p, type = "binary")
  suppressPackageStartupMessages(lapply(pkg_dash, library, character.only = TRUE))

  ## Palet & koordinat PCA untuk peta cluster
  warna_cluster <- scales::hue_pal()(length(levels(factor(slope_df$Cluster))))
  names(warna_cluster) <- levels(factor(slope_df$Cluster))
  pca      <- prcomp(Sz)
  var_expl <- round(100 * summary(pca)$importance[2, 1:2], 1)
  peta_df  <- data.frame(Kabupaten_Kota = slope_df$Kabupaten_Kota,
                         PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                         Cluster = factor(slope_df$Cluster))

  ## ---- UI ----
  ui <- shinydashboard::dashboardPage(
    skin = "blue",
    shinydashboard::dashboardHeader(title = "Klaster Tren Pembangunan Jateng", titleWidth = 340),
    shinydashboard::dashboardSidebar(width = 340,
      shinydashboard::sidebarMenu(
        shinydashboard::menuItem("Ringkasan",              tabName = "ringkasan", icon = icon("gauge")),
        shinydashboard::menuItem("Peta Cluster",           tabName = "peta",      icon = icon("map")),
        shinydashboard::menuItem("Profil Cluster",         tabName = "profil",    icon = icon("layer-group")),
        shinydashboard::menuItem("Perbandingan Algoritma", tabName = "banding",   icon = icon("scale-balanced")),
        shinydashboard::menuItem("Uji Stabilitas",         tabName = "stabil",    icon = icon("shield-halved")),
        shinydashboard::menuItem("Faktor Penentu IPM",     tabName = "faktor",    icon = icon("ranking-star")),
        shinydashboard::menuItem("Policy Matrix",          tabName = "policy",    icon = icon("clipboard-check"))
      )
    ),
    shinydashboard::dashboardBody(
      shinydashboard::tabItems(
        shinydashboard::tabItem("ringkasan",
          fluidRow(
            shinydashboard::valueBox(K, "Jumlah Cluster", icon = icon("object-group"), color = "aqua"),
            shinydashboard::valueBox(nrow(slope_df), "Kab/Kota", icon = icon("city"), color = "green"),
            shinydashboard::valueBox(gsub(" .*", "", metode_final), "Metode Final",
                                     icon = icon("microchip"), color = "purple")),
          fluidRow(
            shinydashboard::box(title = "Tentang analisis", width = 12, status = "primary", solidHeader = TRUE,
              HTML(paste0(
                "Klasterisasi berbasis <b>tren (slope)</b> tiap indikator pembangunan 2020-2024, ",
                "bukan nilai mentah. Metode & jumlah cluster dipilih lewat konsensus Silhouette, ",
                "Davies-Bouldin, dan Calinski-Harabasz, lalu diuji lewat perbandingan algoritma dan ",
                "bootstrap stabilitas.<br><br><b>Solusi final:</b> ", metode_final, " dengan k = ", K, ".")))),
          fluidRow(
            shinydashboard::box(title = "Sebaran wilayah per cluster", width = 12, status = "info",
              solidHeader = TRUE, plotly::plotlyOutput("bar_anggota", height = 300)))),
        shinydashboard::tabItem("peta",
          fluidRow(shinydashboard::box(title = "Peta cluster (proyeksi PCA slope terstandardisasi)",
            width = 12, status = "primary", solidHeader = TRUE,
            plotly::plotlyOutput("scatter_pca", height = 520)))),
        shinydashboard::tabItem("profil",
          fluidRow(
            shinydashboard::box(title = "Pilih indikator", width = 4, status = "warning", solidHeader = TRUE,
              selectInput("ind_profil", NULL, choices = indikator, selected = "IPM")),
            shinydashboard::box(title = "Rata-rata slope per cluster (tren)", width = 8, status = "info",
              solidHeader = TRUE, plotly::plotlyOutput("bar_slope", height = 320))),
          fluidRow(
            shinydashboard::box(title = "Profil SLOPE per cluster",  width = 6, DT::DTOutput("tbl_slope")),
            shinydashboard::box(title = "Profil LEVEL 2024 per cluster", width = 6, DT::DTOutput("tbl_level")))),
        shinydashboard::tabItem("banding",
          fluidRow(shinydashboard::box(title = "Metrik validasi internal per algoritma (k dipaksa sama)",
            width = 12, status = "primary", solidHeader = TRUE, DT::DTOutput("tbl_banding"))),
          fluidRow(
            shinydashboard::box(title = "Kesepakatan antar-algoritma (Adjusted Rand Index)",
              width = 7, status = "info", solidHeader = TRUE, plotly::plotlyOutput("heat_ari", height = 420)),
            shinydashboard::box(title = "Kemiripan tiap algoritma vs solusi final",
              width = 5, status = "info", solidHeader = TRUE, plotly::plotlyOutput("bar_arifinal", height = 420)))),
        shinydashboard::tabItem("stabil",
          fluidRow(
            shinydashboard::box(title = "Stabilitas per cluster (bootstrap Jaccard)", width = 8,
              status = "primary", solidHeader = TRUE, plotly::plotlyOutput("bar_stab", height = 420)),
            shinydashboard::box(title = "Ambang tafsir", width = 4, status = "warning", solidHeader = TRUE,
              HTML("<ul><li><b>&ge; 0.85</b> : sangat stabil</li><li><b>0.75-0.85</b> : stabil</li>
                    <li><b>0.60-0.75</b> : cukup (ada pola)</li><li><b>&lt; 0.60</b> : lemah/terurai</li></ul>"))),
          fluidRow(shinydashboard::box(title = "Rincian stabilitas", width = 12, DT::DTOutput("tbl_stab")))),
        shinydashboard::tabItem("faktor",
          fluidRow(shinydashboard::box(title = "Peringkat faktor penentu IPM (beta terstandardisasi, Model A)",
            width = 12, status = "primary", solidHeader = TRUE, plotly::plotlyOutput("bar_beta", height = 420))),
          fluidRow(shinydashboard::box(title = "Tabel beta", width = 12, DT::DTOutput("tbl_beta")))),
        shinydashboard::tabItem("policy",
          fluidRow(
            shinydashboard::box(title = "Filter", width = 4, status = "warning", solidHeader = TRUE,
              selectInput("f_cluster", "Cluster",
                          choices = c("Semua", levels(factor(policy_matrix$Cluster)))),
              selectInput("f_prioritas", "Prioritas", choices = c("Semua","TINGGI","SEDANG","RENDAH"))),
            shinydashboard::box(title = "Fokus prioritas tiap cluster", width = 8, status = "danger",
              solidHeader = TRUE, DT::DTOutput("tbl_fokus"))),
          fluidRow(shinydashboard::box(title = "Policy matrix per-cluster", width = 12, DT::DTOutput("tbl_policy"))))
      )
    )
  )

  ## ---- SERVER ----
  server <- function(input, output, session) {
    output$bar_anggota <- plotly::renderPlotly({
      dfc <- as.data.frame(table(Cluster = slope_df$Cluster))
      plotly::plot_ly(dfc, x = ~Cluster, y = ~Freq, type = "bar",
              color = ~Cluster, colors = warna_cluster,
              text = ~Freq, textposition = "outside") %>%
        plotly::layout(yaxis = list(title = "Jumlah kab/kota"), showlegend = FALSE)
    })
    output$scatter_pca <- plotly::renderPlotly({
      plotly::plot_ly(peta_df, x = ~PC1, y = ~PC2, color = ~Cluster, colors = warna_cluster,
              type = "scatter", mode = "markers",
              text = ~Kabupaten_Kota, marker = list(size = 11, opacity = .85)) %>%
        plotly::layout(xaxis = list(title = paste0("PC1 (", var_expl[1], "%)")),
               yaxis = list(title = paste0("PC2 (", var_expl[2], "%)")),
               legend = list(title = list(text = "Cluster")))
    })
    output$bar_slope <- plotly::renderPlotly({
      kol <- unname(map_kolom[input$ind_profil])
      dfp <- profil_slope %>% select(Cluster, val = all_of(kol))
      plotly::plot_ly(dfp, x = ~factor(Cluster), y = ~val, type = "bar",
              color = ~factor(Cluster), colors = warna_cluster,
              text = ~round(val, 4), textposition = "outside") %>%
        plotly::layout(xaxis = list(title = "Cluster"),
               yaxis = list(title = paste("Slope rata-rata:", input$ind_profil)),
               showlegend = FALSE)
    })
    output$tbl_slope <- DT::renderDT(DT::datatable(profil_slope, rownames = FALSE,
                                     options = list(dom = "tp", scrollX = TRUE)))
    output$tbl_level <- DT::renderDT(DT::datatable(profil_level, rownames = FALSE,
                                     options = list(dom = "tp", scrollX = TRUE)))
    output$tbl_banding <- DT::renderDT(
      DT::datatable(comparison_tab, rownames = FALSE, options = list(dom = "t", scrollX = TRUE)) %>%
        DT::formatStyle("Algoritma", target = "row",
                        fontWeight = DT::styleEqual(comparison_tab$Algoritma[1], "bold")))
    output$heat_ari <- plotly::renderPlotly({
      plotly::plot_ly(x = colnames(ari_mat), y = rownames(ari_mat), z = ari_mat,
              type = "heatmap", colorscale = "Blues", zmin = 0, zmax = 1,
              text = round(ari_mat, 2), texttemplate = "%{text}") %>%
        plotly::layout(xaxis = list(tickangle = -30), yaxis = list(autorange = "reversed"))
    })
    output$bar_arifinal <- plotly::renderPlotly({
      dfa <- data.frame(Algoritma = names(ari_vs_final), ARI = as.numeric(ari_vs_final)) %>% arrange(ARI)
      plotly::plot_ly(dfa, x = ~ARI, y = ~factor(Algoritma, levels = Algoritma),
              type = "bar", orientation = "h", text = ~round(ARI, 2), textposition = "outside") %>%
        plotly::layout(xaxis = list(title = "ARI vs solusi final", range = c(0, 1.05)),
                       yaxis = list(title = ""))
    })
    output$bar_stab <- plotly::renderPlotly({
      plotly::plot_ly(stab_summary, x = ~factor(Cluster), y = ~Jaccard, color = ~Algoritma,
              type = "bar", text = ~round(Jaccard, 2), textposition = "outside") %>%
        plotly::layout(barmode = "group", xaxis = list(title = "Cluster"),
               yaxis = list(title = "Jaccard (bootstrap)", range = c(0, 1.05)),
               shapes = list(list(type = "line", x0 = -0.5,
                    x1 = length(unique(stab_summary$Cluster)) - 0.5,
                    y0 = 0.75, y1 = 0.75, line = list(dash = "dash", color = "red"))))
    })
    output$tbl_stab <- DT::renderDT(DT::datatable(stab_summary, rownames = FALSE,
                                    options = list(dom = "tp", scrollX = TRUE)))
    output$bar_beta <- plotly::renderPlotly({
      dfb <- rank_A %>% arrange(Pengaruh_abs)
      plotly::plot_ly(dfb, x = ~Beta_terstandardisasi, y = ~factor(Faktor, levels = Faktor),
              type = "bar", orientation = "h",
              marker = list(color = ~ifelse(Beta_terstandardisasi >= 0, "#2c7fb8", "#d95f0e")),
              text = ~round(Beta_terstandardisasi, 3), textposition = "outside") %>%
        plotly::layout(xaxis = list(title = "Beta terstandardisasi"), yaxis = list(title = ""))
    })
    output$tbl_beta <- DT::renderDT(DT::datatable(rank_A, rownames = FALSE, options = list(dom = "tp")))
    pm_filtered <- reactive({
      x <- policy_matrix
      if (input$f_cluster   != "Semua") x <- x[x$Cluster   == input$f_cluster, ]
      if (input$f_prioritas != "Semua") x <- x[x$Prioritas == input$f_prioritas, ]
      x
    })
    output$tbl_policy <- DT::renderDT({
      DT::datatable(pm_filtered() %>%
                      select(Cluster, Indikator, Tren, Posisi, Prioritas, Kuadran),
                    rownames = FALSE, options = list(dom = "tp", pageLength = 15, scrollX = TRUE)) %>%
        DT::formatStyle("Prioritas",
          backgroundColor = DT::styleEqual(c("TINGGI","SEDANG","RENDAH"),
                                           c("#f8d7da","#fff3cd","#d4edda")))
    })
    output$tbl_fokus <- DT::renderDT(DT::datatable(fokus_cluster, rownames = FALSE, options = list(dom = "t")))
  }

  shiny::shinyApp(ui, server)
}

## ============================================================================
## RINGKASAN AKHIR
## ============================================================================
cat("\nSelesai. SEMUA output tersimpan dalam satu folder:\n  ", dir_out, "\n", sep = "")
cat("\nBerkas yang dihasilkan:\n")
cat("  [Cluster]\n")
cat("   - hasil_slope_dan_cluster.csv        (slope + label cluster tiap wilayah)\n")
cat("   - validasi_jumlah_cluster.csv        (Silhouette / DB / CH per k & metode)\n")
cat("   - profil_slope_per_cluster.csv       (karakter tren tiap cluster)\n")
cat("   - profil_level2024_per_cluster.csv   (posisi terkini tiap cluster)\n")
cat("   - 01_pemilihan_k.png / 02_dendrogram.png / 03_cluster_map.png\n")
cat("  [Perbandingan algoritma]\n")
cat("   - perbandingan_algoritma.csv         (metrik internal tiap algoritma)\n")
cat("   - kesepakatan_ARI.csv                (matriks ARI antar-algoritma)\n")
cat("   - keanggotaan_per_algoritma.csv      (label cluster tiap wilayah per algoritma)\n")
cat("  [Uji stabilitas]\n")
cat("   - uji_stabilitas_cluster.csv         (Jaccard per cluster per algoritma)\n")
cat("   - uji_stabilitas_ringkas.csv         (stabilitas rata-rata per algoritma)\n")
cat("  [Regresi & kebijakan]\n")
cat("   - ranking_faktor_IPM.csv             (faktor penentu IPM, beta)\n")
cat("   - policy_matrix_per_cluster.csv      (matriks kebijakan)\n")
cat("  [Dashboard]\n")
cat("   - dashboard_bundle.RData             (bundle objek untuk reproduksi)\n")
cat("\n>> Untuk membuka DASHBOARD interaktif, jalankan perintah:\n")
cat("     jalankan_dashboard()\n")
# ==============================================================================
# CATATAN: jangan panggil jalankan_dashboard() secara otomatis di sini —
# fungsi ini menjalankan shiny::shinyApp() yang bersifat BLOCKING (menahan
# konsol R). Panggil manual, mis. dengan menjalankan baris di bawah ini
# (hapus tanda pagar) setelah seluruh analisis di atas selesai:
# jalankan_dashboard()
library(cluster)
############################################################
## Bootstrap CI untuk Average Silhouette
############################################################

set.seed(42)

B <- 500

boot_sil <- numeric(B)

for(i in 1:B){
  
  idx <- sample(1:nrow(Sz),
                replace = TRUE)
  
  Xb <- Sz[idx, ]
  
  pam_b <- pam(Xb,
               k = K,
               metric = "euclidean")
  
  sil <- silhouette(pam_b$clustering,
                    dist(Xb))
  
  boot_sil[i] <- mean(sil[,3])
  
}
hist(boot_sil,
     breaks=20,
     main="Bootstrap mean silhouette",
     xlab="Average silhouette")


mean(boot_sil)

quantile(boot_sil,
         c(.025,.975))
