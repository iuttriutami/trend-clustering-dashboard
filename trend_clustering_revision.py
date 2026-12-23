# %% [markdown]
# # Trend-based clustering of regional development: revision analyses
# Reproduces every number, table and figure in the revised manuscript (Central Java, 35 regions, 2020-2024).
#
# **How to run on Kaggle**: New Notebook > File > Import Notebook > this file. Then *Add Input* > *Upload* and
# upload `panel_data.csv` as a dataset. Internet and GPU are not needed. Run All.
# Outputs go to `/kaggle/working/outputs`.
#
# `panel_data.csv` holds the data as first compiled. Section 1 corrects it from BPS sources and writes
# `panel_data_corrected.csv` and `data_corrections.csv` (every changed cell, old and new value, source).
#
# Columns of `panel_data.csv`: Kabupaten_Kota, Tahun, PDRB, Kemiskinan, Sanitasi, KontribusiIndustri,
# PertumbuhanIndustri, JumlahIndustri, TPAK, TPT, IPM.

# %%
import os, glob, shutil, warnings
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score as ARI
from sklearn.mixture import GaussianMixture
warnings.filterwarnings("ignore")

SEED   = 123
B_BOOT = 2000     # bootstrap replicates
B_GAP  = 500      # Gap-statistic reference sets
B_NULL = 500      # single-population reference sets
K_RANGE = range(2, 9)
K = 2             # solution examined in detail
OUT = "/kaggle/working/outputs" if os.path.isdir("/kaggle/working") else "outputs"
os.makedirs(OUT, exist_ok=True)

IND = ["PDRB", "Kemiskinan", "Sanitasi", "KontribusiIndustri", "PertumbuhanIndustri",
       "JumlahIndustri", "TPAK", "TPT", "IPM"]
EN  = {"PDRB": "GRDP (log)", "Kemiskinan": "Poverty rate", "Sanitasi": "Improved sanitation",
       "KontribusiIndustri": "Industrial contribution", "PertumbuhanIndustri": "Industrial growth rate",
       "JumlahIndustri": "Industrial establishments (log)", "TPAK": "Labor force participation",
       "TPT": "Open unemployment", "IPM": "Human Development Index"}
LOG = ["PDRB", "JumlahIndustri"]

# %%
def load_panel():
    hits = [p for root in ("/kaggle/input", ".") for p in glob.glob(f"{root}/**/panel_data.csv", recursive=True)]
    if hits:
        print("data:", hits[0]); return pd.read_csv(hits[0])
    raise FileNotFoundError("panel_data.csv not found: add it with Add Input > Upload")

df_raw = load_panel(); df = df_raw.copy()
REG = list(dict.fromkeys(df["Kabupaten_Kota"]))
YEARS = sorted(df["Tahun"].unique())
n = len(REG)
TABLES = {}
def save(name, t, index=False):
    TABLES[name] = t.reset_index() if index else t
    t.to_csv(f"{OUT}/{name}.csv", index=index); print(f"\n== {name}"); print(t.to_string(index=index))

# %% [markdown]
# ## 1. Data corrections and audit
# **Number of industrial establishments.** Some values in the compiled file had lost a final zero (for example Klaten 2023:
# 922 instead of 9,220). Six values are replaced by those in Table 7.4.1 of *Provinsi Jawa Tengah Dalam Angka* 2024 (four
# values for 2023) and 2025 (Magelang and Wonogiri for 2024).
#
# **Four disputed values for 2024.** For Banjarnegara, Klaten, Pekalongan and Pemalang the 2025 yearbook itself prints about
# one tenth of the 2023 count, and its provincial total is the sum of these printed values. Employment in the same table
# hardly changes, which suggests a lost digit in the source, but no published figure confirms this. The four cells are
# therefore treated as missing (slope from 2020-2023). Section 9 shows the results with the printed values and with ten times these.
#
# **Industrial contribution 2020.** Share of manufacturing (category C) in GRDP at current prices, taken from BPS
# Jawa Tengah, *Tinjauan PDRB Kabupaten/Kota se-Jawa Tengah Menurut Lapangan Usaha 2020*, Tables 1.c-35.c.
# No published 2021 value by region was found; slopes use 2020, 2022, 2023 and 2024. Section 9 tests an estimate for 2021.

# %%
ESTAB = {("Banjarnegara", 2023): 15580, ("Klaten", 2023): 9220, ("Pekalongan", 2023): 15490, ("Pemalang", 2023): 13210,
         ("Magelang", 2024): 20110, ("Wonogiri", 2024): 5780}
DISPUTED_2024 = {"Banjarnegara": 2443, "Klaten": 1195, "Pekalongan": 1632, "Pemalang": 1539}   # as printed in the 2025 yearbook
SHARE_2020 = {"Cilacap": 58.03, "Banyumas": 25.37, "Purbalingga": 27.59, "Banjarnegara": 15.16, "Kebumen": 21.27,
    "Purworejo": 19.56, "Wonosobo": 18.23, "Magelang": 22.38, "Boyolali": 30.14, "Klaten": 37.39,
    "Sukoharjo": 39.14, "Wonogiri": 17.57, "Karanganyar": 46.71, "Sragen": 37.70, "Grobogan": 13.70,
    "Blora": 10.84, "Rembang": 23.34, "Pati": 26.96, "Kudus": 80.97, "Jepara": 34.86, "Demak": 30.01,
    "Semarang": 39.03, "Temanggung": 27.47, "Kendal": 42.29, "Batang": 34.08, "Pekalongan": 30.74,
    "Pemalang": 21.95, "Tegal": 35.26, "Brebes": 16.82, "Kota Magelang": 16.12, "Kota Surakarta": 8.45,
    "Kota Salatiga": 32.23, "Kota Semarang": 28.64, "Kota Pekalongan": 21.40, "Kota Tegal": 15.53}
# Manufacturing value added 2020 at constant 2010 prices (billion Rp), Tables 1.b-35.b; used in a sensitivity check
MFG_CONST_2020 = {"Cilacap": 58362.56, "Banyumas": 9150.31, "Purbalingga": 4565.70, "Banjarnegara": 2068.49,
    "Kebumen": 3963.95, "Purworejo": 2388.46, "Wonosobo": 2333.90, "Magelang": 4952.26, "Boyolali": 6739.08,
    "Klaten": 9485.05, "Sukoharjo": 10144.77, "Wonogiri": 3431.10, "Karanganyar": 12035.66, "Sragen": 9374.93,
    "Grobogan": 2504.48, "Blora": 1634.46, "Rembang": 3105.52, "Pati": 8093.99, "Kudus": 55598.26,
    "Jepara": 6982.21, "Demak": 5318.42, "Semarang": 13051.31, "Temanggung": 3947.19, "Kendal": 12338.13,
    "Batang": 4947.57, "Pekalongan": 4948.69, "Pemalang": 3785.73, "Tegal": 7949.32, "Brebes": 5153.44,
    "Kota Magelang": 932.91, "Kota Surakarta": 2598.56, "Kota Salatiga": 2825.02, "Kota Semarang": 36143.14,
    "Kota Pekalongan": 1542.95, "Kota Tegal": 1578.80}

# For the 2021 estimate in Section 9. BPS, Provinsi Jawa Tengah Dalam Angka 2024, Table 13.2.1: GRDP at current prices
# in 2020, 2021 and 2022 (billion Rp), and Table 13.1.5: provincial implicit price index of manufacturing
GRDP_CURRENT = {"Cilacap": (104542.66, 109653.60, 121021.80), "Banyumas": (53682.11, 56919.82, 62817.30),
    "Purbalingga": (25093.68, 26393.81, 28823.62), "Banjarnegara": (21694.38, 22827.89, 24996.48),
    "Kebumen": (28014.91, 29563.14, 32614.64), "Purworejo": (18646.49, 19602.72, 21352.54),
    "Wonosobo": (18838.68, 19856.86, 21587.23), "Magelang": (32462.03, 34176.31, 37431.61),
    "Boyolali": (32687.59, 34896.96, 38788.93), "Klaten": (39939.64, 42271.26, 46591.61),
    "Sukoharjo": (36890.53, 38990.46, 42780.63), "Wonogiri": (29166.53, 30581.45, 33692.20),
    "Karanganyar": (37023.45, 39157.91, 43087.76), "Sragen": (37850.99, 40087.78, 44242.88),
    "Grobogan": (27268.74, 28815.02, 31806.89), "Blora": (24004.21, 26928.61, 30959.94),
    "Rembang": (18943.65, 20071.11, 22107.21), "Pati": (43288.57, 45565.94, 50119.32),
    "Kudus": (109538.56, 108726.47, 114564.91), "Jepara": (30175.17, 32045.70, 35011.08),
    "Demak": (26546.07, 27649.98, 30252.47), "Semarang": (49046.72, 51796.32, 56640.12),
    "Temanggung": (21557.08, 22627.79, 24726.44), "Kendal": (42586.19, 45164.80, 49666.32),
    "Batang": (21621.36, 23125.76, 25443.55), "Pekalongan": (22803.19, 24030.30, 25961.79),
    "Pemalang": (25820.81, 27443.89, 29915.41), "Tegal": (35299.98, 37334.99, 40770.33),
    "Brebes": (47058.60, 48966.24, 53708.85), "Kota Magelang": (8713.16, 9178.75, 10073.48),
    "Kota Surakarta": (47621.82, 50371.56, 55848.55), "Kota Salatiga": (13271.84, 14008.91, 15380.56),
    "Kota Semarang": (188731.69, 204871.00, 227374.21), "Kota Pekalongan": (10848.87, 11460.58, 12590.98),
    "Kota Tegal": (15224.68, 16017.04, 17679.91)}
MFG_DEFLATOR = {2020: 142.50, 2021: 146.13, 2022: 152.99}

log_ = []
def set_cell(reg, year, col, new, source):
    m = (df.Kabupaten_Kota == reg) & (df.Tahun == year); log_.append((reg, year, col, df.loc[m, col].iloc[0], new, source)); df.loc[m, col] = new
df["JumlahIndustri"] = df["JumlahIndustri"].astype(float)
for (reg, y), v in ESTAB.items(): set_cell(reg, y, "JumlahIndustri", v, f"BPS, Jawa Tengah Dalam Angka {y + 1}, Table 7.4.1")
for reg in DISPUTED_2024: set_cell(reg, 2024, "JumlahIndustri", np.nan, "set to missing: printed value implausible, not confirmed")
for reg, v in SHARE_2020.items(): set_cell(reg, 2020, "KontribusiIndustri", v, "BPS, Tinjauan PDRB 2020, Table c")
corr = pd.DataFrame(log_, columns=["region", "year", "variable", "compiled", "corrected", "source"])
corr.to_csv(f"{OUT}/data_corrections.csv", index=False); df.to_csv(f"{OUT}/panel_data_corrected.csv", index=False); TABLES["TableS16_data_corrections"] = corr

BPS_TOTAL = {2020: 161587, 2021: 204034, 2022: 236788, 2023: 266033, 2024: 243171}
save("TableS14_establish_totals", pd.DataFrame([dict(year=y, compiled=df_raw[df_raw.Tahun == y].JumlahIndustri.sum(), used=df[df.Tahun == y].JumlahIndustri.sum(),
     missing=int(df[df.Tahun == y].JumlahIndustri.isna().sum()),
     BPS_total=BPS_TOTAL.get(y, np.nan)) for y in YEARS]))
w = df.pivot(index="Kabupaten_Kota", columns="Tahun", values="JumlahIndustri").loc[REG]
r = np.log(w).diff(axis=1).abs(); jump = w[(r > np.log(3)).any(axis=1)].copy()
jump["largest_yearly_ratio"] = np.exp(r.loc[jump.index].max(axis=1)).round(1)
save("TableS15_establish_jumps", jump.reset_index())

# %% [markdown]
# ## 2. Clustering functions
# PAM is the exact BUILD + SWAP algorithm of Kaufman & Rousseeuw (1990), as in R `cluster::pam`.

# %%
def slopes(d, years=None, method="ols", log=LOG, ind=IND):
    """Region x indicator matrix of yearly slopes (missing years are skipped)."""
    d = d if years is None else d[d["Tahun"].isin(years)]
    B = np.full((n, len(ind)), np.nan)
    for i, reg in enumerate(REG):
        s = d[d["Kabupaten_Kota"] == reg]
        for j, v in enumerate(ind):
            y = np.log(s[v].values.astype(float)) if v in log else s[v].values.astype(float)
            t = s["Tahun"].values.astype(float); ok = np.isfinite(y); y, t = y[ok], t[ok]
            if len(y) < 2: continue
            if method == "ols":
                B[i, j] = ((t - t.mean()) * (y - y.mean())).sum() / ((t - t.mean()) ** 2).sum()
            else:
                a, b = np.triu_indices(len(y), 1)
                B[i, j] = np.median((y[b] - y[a]) / (t[b] - t[a]))
    return pd.DataFrame(B, index=REG, columns=ind)

def zscore(B):
    B = np.asarray(B, float); return (B - B.mean(0)) / B.std(0, ddof=1)

def pam(X, k, D=None):
    D = cdist(X, X) if D is None else D
    if k == 1: return np.zeros(len(D), int), [int(D.sum(0).argmin())]
    med = [int(D.sum(0).argmin())]
    while len(med) < k:                                   # BUILD
        dn = D[:, med].min(1)
        gain = np.maximum(dn[:, None] - D, 0).sum(0); gain[med] = -1
        med.append(int(gain.argmax()))
    cost = D[:, med].min(1).sum()
    while True:                                           # SWAP
        best = (cost - 1e-12, None)
        for m in range(k):
            rest = [q for q in med if q != med[m]]
            c = np.minimum(D[:, rest].min(1)[:, None], D).sum(0); c[med] = np.inf
            h = int(c.argmin())
            if c[h] < best[0]: best = (c[h], (m, h))
        if best[1] is None: break
        med[best[1][0]] = best[1][1]; cost = best[0]
    return D[:, med].argmin(1), med

def hier(X, k, method): return fcluster(linkage(X, method), k, "maxclust") - 1   # 'ward' = Ward.D2
def kmeans(X, k, seed=SEED, n_init=2000):
    return KMeans(k, n_init=n_init, random_state=seed).fit_predict(X)
def gmm(X, k):
    """Spherical mixture with cluster-specific volume (mclust model VII). The structure is fixed
    in advance because 35 regions and 9 features cannot support richer covariance models. EM started from the Ward partition (mclust also starts from a hierarchical partition)."""
    if k == 1: return GaussianMixture(1, covariance_type="spherical").fit(X)
    c = hier(X, k, "ward"); p = X.shape[1]
    mu = np.array([X[c == q].mean(0) for q in range(k)])
    var = np.array([((X[c == q] - mu[q]) ** 2).sum() / ((c == q).sum() * p) for q in range(k)])
    return GaussianMixture(k, covariance_type="spherical", weights_init=np.bincount(c) / len(c), means_init=mu,
                           precisions_init=1 / var, max_iter=2000, tol=1e-8, random_state=SEED).fit(X)

def sil_samples(X, cl, D=None):
    D = cdist(X, X) if D is None else D
    ks = np.unique(cl); s = np.zeros(len(cl)); nb = np.zeros(len(cl), int)
    for i in range(len(cl)):
        own = cl == cl[i]
        if own.sum() == 1: continue
        a = D[i, own].sum() / (own.sum() - 1)
        o = {q: D[i, cl == q].mean() for q in ks if q != cl[i]}
        nb[i] = min(o, key=o.get); b = o[nb[i]]
        s[i] = (b - a) / max(a, b) if max(a, b) > 0 else 0
    return s
def sil(X, cl, D=None): return sil_samples(X, cl, D).mean()
def db(X, cl):
    ks = np.unique(cl); C = np.array([X[cl == q].mean(0) for q in ks])
    S = np.array([np.linalg.norm(X[cl == q] - c, axis=1).mean() for q, c in zip(ks, C)])
    R = (S[:, None] + S[None]) / (cdist(C, C) + np.diag([np.inf] * len(ks)))
    return R.max(1).mean()
def ch(X, cl):
    ks = np.unique(cl); g = X.mean(0)
    sb = sum((cl == q).sum() * ((X[cl == q].mean(0) - g) ** 2).sum() for q in ks)
    sw = sum(((X[cl == q] - X[cl == q].mean(0)) ** 2).sum() for q in ks)
    return (sb / (len(ks) - 1)) / (sw / (len(X) - len(ks)))

# %% [markdown]
# ## 3. Bootstrap stability
# Resampling unit: the region. Regions are drawn with replacement (size n); repeated draws are kept once
# and regions not drawn are left out, as in `fpc::clusterboot` (default `multipleboot = FALSE`).
# A cluster with no region in a replicate gets the value 0, as in `fpc`; Section 4 also reports results without these cases.
# k is held fixed. Each original cluster, restricted to the regions drawn, is matched to the resampled
# cluster with the highest Jaccard index (Hennig, 2007). A one-to-one (Hungarian) matching is also reported.

# %%
def boot_jaccard(X, k, fun, B=B_BOOT, seed=SEED, ref=None):
    rng = np.random.default_rng(seed); ref = fun(X, k) if ref is None else ref; m = len(X)
    J, J1, cs = np.full((B, k), np.nan), np.full((B, k), np.nan), np.full(B, np.nan)
    for b in range(B):
        idx = np.unique(rng.integers(0, m, m)); cl = fun(X[idx], k); r0 = ref[idx]
        M = np.array([[((r0 == a) & (cl == c)).sum() / max(((r0 == a) | (cl == c)).sum(), 1)
                       for c in range(k)] for a in range(k)])
        J[b] = M.max(1)
        a, c = linear_sum_assignment(-M); J1[b, a] = M[a, c]
        cs[b] = sil(X[idx], cl)
    return J, J1, cs
fPAM = lambda X, k: pam(X, k)[0]
fWARD = lambda X, k: hier(X, k, "ward")
fKM = lambda X, k: kmeans(X, k, n_init=20)

def boot_jaccard_pam2(X, B=B_BOOT, seed=SEED):
    """Same result as boot_jaccard(X, 2, fPAM)[0], computed for all replicates at once (k = 2 only)."""
    rng = np.random.default_rng(seed); m = len(X); D = cdist(X, X); ref = fPAM(X, 2); r = np.arange(B)
    W = np.zeros((B, m)); W[np.repeat(r, m), np.array([rng.integers(0, m, m) for _ in range(B)]).ravel()] = 1
    out = W == 0                                                         # regions not drawn cannot be medoids
    pair = np.minimum(D[:, :, None], D[:, None, :]).reshape(m, -1)       # distance to the nearer of two medoids
    C = (W @ pair).reshape(B, m, m); C[out] = np.inf; C.transpose(0, 2, 1)[out] = np.inf; C[:, np.arange(m), np.arange(m)] = np.inf
    a = np.where(out, np.inf, W @ D).argmin(1); b = C[r, a].argmin(1); cost = C[r, a, b]     # BUILD
    while True:                                                          # SWAP
        h1, h2 = C[r, b].argmin(1), C[r, a].argmin(1); c1, c2 = C[r, h1, b], C[r, a, h2]
        go = np.minimum(c1, c2) < cost - 1e-12
        if not go.any(): break
        first = go & (c1 <= c2); second = go & ~first
        a, b = np.where(first, h1, a), np.where(second, h2, b); cost = np.where(go, np.minimum(c1, c2), cost)
    near_a = D[a] <= D[b]; J = np.empty((B, 2))
    for q in range(2):
        A = (ref == q) & ~out
        J[:, q] = np.max([(A & S).sum(1) / np.maximum((A | S).sum(1), 1) for S in (near_a & ~out, ~near_a & ~out)], axis=0)
    return J

def order_big_first(cl):
    """Relabel so that cluster 0 is the largest."""
    o = np.argsort(-np.bincount(cl), kind="stable"); m = np.empty_like(o); m[o] = np.arange(len(o)); return m[cl]

B_ = slopes(df); Z = zscore(B_); D = cdist(Z, Z)
cl_pam, med = pam(Z, K); lab = order_big_first(cl_pam)
print("sizes", np.bincount(lab), "medoids", [REG[m] for m in med])
for c in range(K): print(f"Cluster {c+1}:", ", ".join(REG[i] for i in np.where(lab == c)[0]))

# %% [markdown]
# ## 4. Choosing k: every criterion at every k

# %%
def log_W(X, cl, power):
    out = 0
    for q in np.unique(cl):
        d = cdist(X[cl == q], X[cl == q]) ** power; out += d.sum() / (2 * (cl == q).sum())
    return np.log(out)
def gap_stat(X, kmax=8, B=B_GAP, power=2, seed=SEED):
    """Tibshirani et al. (2001), reference = uniform box aligned with the principal components."""
    rng = np.random.default_rng(seed); mu = X.mean(0); Xc = X - mu
    V = np.linalg.svd(Xc, full_matrices=False)[2]; P = Xc @ V.T; lo, hi = P.min(0), P.max(0)
    obs = np.array([log_W(X, fPAM(X, k), power) for k in range(1, kmax + 1)])
    ref = np.empty((B, kmax))
    for b in range(B):
        R = rng.uniform(lo, hi, P.shape) @ V + mu
        ref[b] = [log_W(R, fPAM(R, k), power) for k in range(1, kmax + 1)]
    return ref.mean(0) - obs, ref.std(0) * np.sqrt(1 + 1 / B)
def tibs_k(g, s):
    for k in range(len(g) - 1):
        if g[k] >= g[k + 1] - s[k + 1]: return k + 1
    return len(g)
gap, se = gap_stat(Z); gap1, se1 = gap_stat(Z, power=1)
print("Gap (squared distances) k =", tibs_k(gap, se), "| Gap (unsquared, R clusGap default) k =", tibs_k(gap1, se1))

rows, conv = [dict(k=1, gap=gap[0], gap_se=se[0])], []
for k in K_RANGE:
    c = fPAM(Z, k); h = fWARD(Z, k); J, J1, _ = boot_jaccard(Z, k, fPAM)
    rows.append(dict(k=k, sizes=" / ".join(map(str, sorted(np.bincount(c))[::-1])), PAM_sil=sil(Z, c), PAM_DB=db(Z, c),
        PAM_CH=ch(Z, c), Ward_sil=sil(Z, h), Ward_DB=db(Z, h), Ward_CH=ch(Z, h), gap=gap[k-1], gap_se=se[k-1],
        jaccard_mean=J.mean(), jaccard_min_cluster=J.mean(0).min(), jaccard_1to1=J1.mean()))
    # J is 0 only if no region of the cluster was drawn; "excluded" leaves these replicates out for that cluster
    Jx = np.nanmean(np.where(J == 0, np.nan, J), axis=0); size = np.bincount(c)
    conv.append(dict(k=k, sizes=rows[-1]["sizes"], share_absent=(J == 0).mean(), mean_absent_as_zero=J.mean(), mean_absent_excluded=Jx.mean(),
        lowest_absent_as_zero=J.mean(0).min(), lowest_absent_excluded=Jx.min(), size_weighted_absent_as_zero=(J.mean(0) * size).sum() / n,
        size_weighted_absent_excluded=(Jx * size).sum() / n))
ksel = pd.DataFrame(rows); save("Table2_k_selection", ksel.round(3))
save("TableS1_absent_clusters", pd.DataFrame(conv).round(3))

# %% [markdown]
# ## 5. Is the two-cluster structure stronger than one elongated population would give?
# Reference: one multivariate normal with the observed covariance (no clusters). A high Jaccard or
# Silhouette is evidence of separate groups only if it exceeds what this reference yields.
# The Jaccard index of every simulated data set uses the same number of replicates (2,000) as the observed data.
# An average over fewer replicates has the same expectation but more noise, which widens the reference distribution.

# %%
def null_reference(X, B=B_NULL, B_in=B_BOOT, seed=SEED):
    rng = np.random.default_rng(seed); S = np.cov(X.T); s, j, c = [], [], []
    for b in range(B):
        R = zscore(rng.multivariate_normal(np.zeros(X.shape[1]), S, len(X)))
        cl = fPAM(R, 2); s.append(sil(R, cl)); c.append(ch(R, cl))
        j.append(boot_jaccard_pam2(R, B_in, seed + b).mean())
    return map(np.array, (s, c, j))
ns, nc, nj = null_reference(Z)
Jp, Jp1, sb = boot_jaccard(Z, 2, fPAM)
assert np.allclose(Jp, boot_jaccard_pam2(Z))       # the fast version gives identical values
p = lambda null, obs: (1 + (null >= obs).sum()) / (1 + len(null))
obs = dict(Silhouette=(sil(Z, lab), ns), CH=(ch(Z, lab), nc), Jaccard=(Jp.mean(), nj))
save("TableS2_single_population", pd.DataFrame([dict(statistic=a, observed=o, null_mean=v.mean(), null_q05=np.quantile(v, .05),
     null_q95=np.quantile(v, .95), p_value=p(v, o)) for a, (o, v) in obs.items()]).round(3))

# %% [markdown]
# ## 6. Seven algorithms at k = 2 and their agreement

# %%
ALG = {"PAM": cl_pam, "CLARA": pam(Z, K)[0], "K-Means": kmeans(Z, K), "Ward.D2": hier(Z, K, "ward"),
       "Complete linkage": hier(Z, K, "complete"), "Average linkage": hier(Z, K, "average"), "GMM": gmm(Z, K).predict(Z)}
# CLARA draws sub-samples of min(n, 40 + 2k) objects: here 35 < 44, so every sub-sample is the whole
# data set and CLARA *is* PAM. Their ARI of 1 is therefore not independent evidence.
print("CLARA sub-sample size:", min(n, 40 + 2 * K), "of", n)
print("GMM BIC (lower is better), G = 1..4:", [round(gmm(Z, q).bic(Z), 1) for q in range(1, 5)])
save("Table3_algorithms", pd.DataFrame([dict(algorithm=a, sizes=" / ".join(map(str, sorted(np.bincount(c))[::-1])),
     silhouette=sil(Z, c), DB=db(Z, c), CH=ch(Z, c)) for a, c in ALG.items()]).round(3))
ari = pd.DataFrame([[ARI(a, b) for b in ALG.values()] for a in ALG.values()], index=ALG, columns=ALG)
save("TableS5_ARI", ari.round(2), index=True)
small = hier(Z, K, "complete"); print("Isolated by complete linkage:", [REG[i] for i in np.where(small == np.bincount(small).argmin())[0]])

best_sil = max(ALG, key=lambda a: sil(Z, ALG[a])); kk = ksel[ksel.k >= 2]
kdb = int(kk.loc[kk.PAM_DB.idxmin(), "k"]); kj = int(kk.loc[kk.jaccard_min_cluster.idxmax(), "k"])
save("Table6_single_procedures", pd.DataFrame([
  ("Silhouette across algorithms", f"{best_sil}, k = 2, sizes " + " / ".join(map(str, sorted(np.bincount(ALG[best_sil]))[::-1]))),
  ("Davies-Bouldin across k (PAM)", f"k = {kdb}, sizes " + kk.set_index("k").sizes[kdb]),
  ("Gap statistic", f"k = {tibs_k(gap, se)}"),
  ("Bootstrap Jaccard across k (PAM)", f"k = {kj}, lowest cluster-wise Jaccard {kk.jaccard_min_cluster.max():.2f}")], columns=["procedure used alone", "answer"]))

# %% [markdown]
# ## 7. Cluster-wise stability and Silhouette

# %%
rows = []
for name, f in (("PAM", fPAM), ("Ward.D2", fWARD), ("K-Means", fKM)):
    ref = ALG[name]; J, J1, _ = boot_jaccard(Z, 2, f, ref=ref); sz = np.bincount(ref)
    print(name, "mean Jaccard", round(J.mean(), 4))
    for rank, c in enumerate(np.argsort(-sz)):
        rows.append(dict(algorithm=name, cluster=rank + 1, size=sz[c], jaccard_mean=J[:, c].mean(), jaccard_median=np.median(J[:, c]),
            q025=np.quantile(J[:, c], .025), q975=np.quantile(J[:, c], .975), share_dissolved=(J[:, c] <= .5).mean(),
            share_recovered=(J[:, c] >= .75).mean(), jaccard_1to1=J1[:, c].mean()))
stab = pd.DataFrame(rows); save("TableS6_stability", stab.round(3))

s_i = sil_samples(Z, lab); rng = np.random.default_rng(SEED)
# co-assignment: how often a region falls with the resampled cluster matched to its own original cluster
hit, seen = np.zeros(n), np.zeros(n)
for b in range(B_BOOT):
    idx = np.unique(rng.integers(0, n, n)); c = fPAM(Z[idx], 2); r0 = lab[idx]
    same = max((c == r0), (1 - c == r0), key=lambda v: v.sum()); hit[idx] += same; seen[idx] += 1
reg = pd.DataFrame(dict(region=REG, cluster=lab + 1, silhouette=s_i, assignment_consistency=hit / seen,
     medoid=[i in med for i in range(n)])).sort_values(["cluster", "silhouette"], ascending=[True, False])
reg["ambiguous"] = (reg.silhouette < .05) | (reg.assignment_consistency < .75)
save("TableS3_region_silhouette", reg.round(3))
save("TableS4_cluster_silhouette", reg.groupby("cluster").agg(n=("region", "size"), mean=("silhouette", "mean"), median=("silhouette", "median"),
     min=("silhouette", "min"), max=("silhouette", "max"), negative=("silhouette", lambda v: (v < 0).sum()), ambiguous=("ambiguous", "sum")).reset_index().round(3))

# Average Silhouette under resampling: repeated draws sit at distance 0 from each other and push it up
rng = np.random.default_rng(SEED); dup = []
for b in range(B_BOOT):
    i = rng.integers(0, n, n); dup.append(sil(Z[i], fPAM(Z[i], 2)))
q = lambda v: (np.mean(v), *np.quantile(v, [.025, .975]))
save("TableS7_silhouette_boot", pd.DataFrame([("observed (35 regions)", sil(Z, lab), np.nan, np.nan),
     ("bootstrap, repeated draws kept", *q(dup)), ("bootstrap, repeated draws removed", *q(sb))],
     columns=["version", "mean", "q025", "q975"]).round(3))

# %% [markdown]
# ## 8. Baseline: clustering levels instead of trends
# Missing values: the mean level uses the years available. The 2024 level uses the last available value, which is the
# 2023 count of establishments for Banjarnegara, Klaten, Pekalongan and Pemalang. Table S9 tests other choices.

# %%
lev = df.copy(); lev[LOG] = np.log(lev[LOG])
L = {"Mean level 2020-2024": lev.groupby("Kabupaten_Kota")[IND].mean().loc[REG],
     "Level in 2024": lev.sort_values("Tahun").groupby("Kabupaten_Kota")[IND].last().loc[REG]}   # last available value
city = np.array([x.startswith("Kota ") for x in REG])
rows, LEVCL = [], {}
for name, X in [("Trend (slopes)", None)] + list(L.items()):
    X = Z if X is None else zscore(X); c = order_big_first(fPAM(X, 2)); LEVCL[name] = c; J = boot_jaccard(X, 2, fPAM)[0]
    rows.append(dict(features=name, sizes=" / ".join(map(str, np.bincount(c))), silhouette=sil(X, c), DB=db(X, c), CH=ch(X, c),
        jaccard=J.mean(), ARI_with_trend=ARI(c, lab), cities_in_smaller=int(city[c == 1].sum())))
save("Table4_level_baseline", pd.DataFrame(rows).round(3))
base = L["Level in 2024"]; rows, main24 = [], LEVCL["Level in 2024"]
def with_2024(f):
    t = base.copy()
    for a_, v_ in DISPUTED_2024.items(): t.loc[a_, "JumlahIndustri"] = np.log(f * v_)
    return t
for name, X in [("2023 counts carried forward (article)", base), ("2024 counts as published", with_2024(1)), ("2024 counts times ten", with_2024(10)),
                ("establishments left out", base.drop(columns="JumlahIndustri"))]:
    X = zscore(X); c = fPAM(X, 2)
    rows.append(dict(level_2024_with=name, sizes=" / ".join(map(str, sorted(np.bincount(c))[::-1])), silhouette=sil(X, c), jaccard=boot_jaccard_pam2(X).mean(),
        ARI_with_trend=ARI(c, lab), ARI_with_article_baseline=ARI(c, main24)))
save("TableS9_level_2024_missing", pd.DataFrame(rows).round(3))
x = pd.crosstab(pd.Series(LEVCL["Mean level 2020-2024"] + 1, name="level_cluster"), pd.Series(lab + 1, name="trend_cluster"))
save("TableS8_level_vs_trend", x, index=True)
for a in (1, 2):
    for b in (1, 2): print(f"level {a}, trend {b}:", [REG[i] for i in range(n) if LEVCL['Mean level 2020-2024'][i] + 1 == a and lab[i] + 1 == b])

# %% [markdown]
# ## 9. Sensitivity: years, window, trend specification, indicators, distance

# %%
def compare(name, X, D_=None):
    c = pam(X, 2, D_)[0]; moved = min((c != lab).sum(), (1 - c != lab).sum())
    return dict(setting=name, sizes=" / ".join(map(str, sorted(np.bincount(c))[::-1])), silhouette=sil(X, c, D_), ARI=ARI(c, lab), regions_moved=int(moved))
rows = [compare("Main analysis (OLS, 2020-2024)", Z), compare("Theil-Sen slopes", zscore(slopes(df, method="ts")))]
for y in YEARS: rows.append(compare(f"Leave out {y}" + (" (window 2021-2024)" if y == 2020 else " (window 2020-2023)" if y == 2024 else ""), zscore(slopes(df, [t for t in YEARS if t != y]))))
rows.append(compare("Window 2022-2024", zscore(slopes(df, [2022, 2023, 2024]))))
for v in IND: rows.append(compare(f"Drop {EN[v]}", Z[:, [j for j, u in enumerate(IND) if u != v]]))
two = [j for j, u in enumerate(IND) if u not in ("KontribusiIndustri", "JumlahIndustri")]
rows.append(compare("Drop industrial contribution and establishments", Z[:, two]))
rows.append(compare("Manhattan distance", Z, cdist(Z, Z, "cityblock")))
# Effect of the data corrections and of the missing 2021 share
def with_share(d, values):
    d = d.copy()
    for y, v in values.items(): d.loc[d.Tahun == y, "KontribusiIndustri"] = d.loc[d.Tahun == y, "Kabupaten_Kota"].map(v).values
    return d
share = lambda y: df[df.Tahun == y].set_index("Kabupaten_Kota").KontribusiIndustri
col = lambda c, y: df[df.Tahun == y].set_index("Kabupaten_Kota")[c]
def with_estab(values):
    d = df.copy()
    for (reg, y), v in values.items(): d.loc[(d.Kabupaten_Kota == reg) & (d.Tahun == y), "JumlahIndustri"] = v
    return d
PRINTED = {(a, 2024): v for a, v in DISPUTED_2024.items()}
rows.append(compare("Data as first compiled (uncorrected)", zscore(slopes(df_raw))))
rows.append(compare("Four disputed 2024 counts as published", zscore(slopes(with_estab(PRINTED)))))
rows.append(compare("Four disputed 2024 counts times ten", zscore(slopes(with_estab({a: 10 * v for a, v in PRINTED.items()})))))
rows.append(compare("All six 2024 counts as first compiled", zscore(slopes(with_estab({**PRINTED, ("Magelang", 2024): 2011, ("Wonogiri", 2024): 578})))))
Zp = zscore(slopes(with_estab(PRINTED))); cp = order_big_first(fPAM(Zp, 2))
print("as published: regions that change cluster:", [REG[i] for i in np.where(cp != lab)[0]], "| lowest cluster-wise Jaccard by k:",
      {k: round(boot_jaccard(Zp, k, fPAM)[0].mean(0).min(), 3) for k in (2, 3, 4)})
rows.append(compare("Industrial contribution from 2022-2024 only", zscore(slopes(with_share(df, {2020: {}})))))
# 2021 estimate: real manufacturing value added (2020 value x published growth), revalued with the region's own 2020 or 2022
# price level moved by the provincial manufacturing deflator, divided by GRDP at current prices; mean of both directions
NG = {y: pd.Series({k: v[i] for k, v in GRDP_CURRENT.items()}) for i, y in enumerate((2020, 2021, 2022))}
Q = {2020: pd.Series(MFG_CONST_2020)}
for y in (2021, 2022): Q[y] = Q[y - 1] * (1 + col("PertumbuhanIndustri", y) / 100)
def estimate(target, base):
    price = share(base) * NG[base] / Q[base] * MFG_DEFLATOR[target] / MFG_DEFLATOR[base]
    return Q[target] * price / NG[target]
est21 = (estimate(2021, 2020) + estimate(2021, 2022)) / 2
err = (estimate(2022, 2020) - share(2022)).abs()
print(f"method check, 2022 predicted from 2020: mean absolute error {err.mean():.2f} points, largest {err.max():.2f} ({err.idxmax()})")
save("TableS13_share_2021", est21.round(2).rename("estimated_share_2021").rename_axis("region").reset_index())
rows.append(compare("Industrial contribution, 2021 estimated", zscore(slopes(with_share(df, {2021: est21})))))
val, const = pd.Series(MFG_CONST_2020), {}
for y in YEARS:                       # constant-price share, chained with the published growth rates: complete for 2020-2024
    if y > 2020: val = val * (1 + col("PertumbuhanIndustri", y) / 100)
    const[y] = val / col("PDRB", y) * 100
rows.append(compare("Industrial contribution at constant prices, all years", zscore(slopes(with_share(df, const)))))
sens = pd.DataFrame(rows)
save("Table5_sensitivity", sens.round(4))

# linearity of each regional series: R2 of the line, and gain from a quadratic term (adjusted R2, AICc not usable at T=5)
rows = []
for v in IND:
    r1, better = [], 0
    for rname in REG:
        s = df[df.Kabupaten_Kota == rname]; y = np.log(s[v]) if v in LOG else s[v]; t = s.Tahun - 2022
        ok = y.notna(); y, t = y[ok].values, t[ok].values.astype(float); T = len(y); sst = ((y - y.mean()) ** 2).sum()
        f = lambda d: 1 - ((y - np.polyval(np.polyfit(t, y, d), t)) ** 2).sum() / sst
        a = f(1); r1.append(a)
        if T == 5: better += (1 - (1 - f(2)) * 4 / 2) > (1 - (1 - a) * 4 / 3)
    rows.append(dict(indicator=EN[v], years=T, median_R2=np.median(r1), share_R2_above_0_8=np.mean(np.array(r1) > .8),
                     regions_quadratic_better=better if T == 5 else np.nan))
save("TableS10_linearity", pd.DataFrame(rows).round(3))

# %% [markdown]
# ## 10. Cluster profiles (descriptive: no p-values, because the same slopes formed the clusters)

# %%
unit = {"PDRB": "log points/yr", "JumlahIndustri": "log points/yr", "IPM": "index points/yr"}
rows = []
for j, v in enumerate(IND):
    a, b = B_[v].values[lab == 0], B_[v].values[lab == 1]
    rows.append(dict(indicator=EN[v], unit=unit.get(v, "pct. points/yr"), C1_mean=a.mean(), C1_sd=a.std(ddof=1), C2_mean=b.mean(), C2_sd=b.std(ddof=1),
        C1_z=Z[lab == 0, j].mean(), C2_z=Z[lab == 1, j].mean(), difference_z=Z[lab == 0, j].mean() - Z[lab == 1, j].mean()))
prof = pd.DataFrame(rows); save("Table7_profiles", prof.round(3))
l20 = df[df.Tahun == 2020].set_index("Kabupaten_Kota")[IND].loc[REG]; l24 = df[df.Tahun == 2024].set_index("Kabupaten_Kota")[IND].loc[REG]
save("TableS11_levels_by_cluster", pd.DataFrame([dict(indicator=EN[v], C1_2020=l20[v][lab == 0].mean(), C1_2024=l24[v][lab == 0].mean(),
     C2_2020=l20[v][lab == 1].mean(), C2_2024=l24[v][lab == 1].mean()) for v in IND]).round(2))
slp = B_.copy(); slp.insert(0, "cluster", lab + 1); save("TableS12_slopes", slp.round(4), index=True)

print("k = 3 clusters:", [[REG[i] for i in np.where(order_big_first(fPAM(Z, 3)) == c)[0]] for c in (1, 2)])

# %% [markdown]
# ## 11. Figures

# %%
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 8, "xtick.labelsize": 7,
    "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
    "axes.titlelocation": "left", "savefig.dpi": 600, "savefig.bbox": "tight", "ps.fonttype": 42})
C1, C2, GREY = "#2166AC", "#C4510A", "#6B6B6B"
NAME = [f"Cluster {c + 1} (n = {(lab == c).sum()})" for c in (0, 1)]
def out(fig, name):
    fig.savefig(f"{OUT}/{name}.png"); fig.savefig(f"{OUT}/{name}.tiff", pil_kwargs=dict(compression="tiff_lzw"))   # line art, 600 dpi
    fig.savefig(f"{OUT}/{name}.eps"); plt.show(); plt.close(fig)

# Figure 1: criteria across k
fig, ax = plt.subplots(2, 2, figsize=(6.3, 4.3), sharex=True); ks = list(K_RANGE); t = ksel.set_index("k")
for a, col, yl in ((ax[0, 0], "sil", "Average Silhouette"), (ax[0, 1], "DB", "Davies-Bouldin")):
    a.plot(ks, t.loc[ks, f"PAM_{col}"], "-o", color=C1, ms=4, label="PAM"); a.plot(ks, t.loc[ks, f"Ward_{col}"], "--s", color=GREY, ms=4, label="Ward.D2"); a.set_ylabel(yl)
ax[0, 0].legend(loc="lower left"); ax[0, 0].set_ylim(0.05, 0.2)
ax[1, 0].errorbar(range(1, 9), gap, yerr=se, fmt="-o", color=C1, ms=4, capsize=2); ax[1, 0].set_ylabel("Gap (\u00b1 1 s.e.)")
ax[1, 1].plot(ks, t.loc[ks, "jaccard_mean"], "--s", color=GREY, ms=4, label="mean of clusters"); ax[1, 1].plot(ks, t.loc[ks, "jaccard_min_cluster"], "-o", color=C1, ms=4, label="lowest cluster"); ax[1, 1].axhline(.75, ls=":", color=GREY); ax[1, 1].set_ylim(.3, .9); ax[1, 1].legend(loc="lower left")
ax[1, 1].text(8, .757, "0.75 threshold", ha="right", va="bottom", fontsize=7, color=GREY); ax[1, 1].set_ylabel("Bootstrap Jaccard")
for a, l, ti in zip(ax.flat, "abcd", ("higher is better", "lower is better", "first k: Gap(k) \u2265 Gap(k + 1) \u2212 s.e.", "higher is better")):
    a.set_title(f"({l}) {ti}"); a.margins(x=.05)
for a in ax[1]: a.set_xlabel("Number of clusters k"); a.set_xticks(range(1, 9))
fig.tight_layout(); out(fig, "Figure1_k_selection")

# Figure 2: PCA
U, S, Vt = np.linalg.svd(Z - Z.mean(0), full_matrices=False); P = U * S; ev = S ** 2 / (S ** 2).sum()
if P[lab == 1, 0].mean() < 0: P[:, 0] *= -1
if P[REG.index("Kudus"), 1] < 0: P[:, 1] *= -1
amb = dict(zip(reg.region, reg.ambiguous)); am = np.array([amb[x] for x in REG])
fig, a = plt.subplots(figsize=(5.6, 4.0))
for c, col, mk in ((0, C1, "o"), (1, C2, "s")):
    for f in (False, True):
        m = (lab == c) & (am == f); a.scatter(P[m, 0], P[m, 1], marker=mk, s=30, facecolor="white" if f else col, edgecolor=col, lw=1.2, label=NAME[c] + (", ambiguous" if f else ""))
LAB = {"Cilacap": (6, 0), "Kudus": (6, 0), "Blora": (6, 0), "Kota Semarang": (-6, -8), "Kota Surakarta": (6, 3), "Wonosobo": (6, -3), "Brebes": (6, 5)}
for x, o in LAB.items():
    i = REG.index(x); a.annotate(x, P[i, :2], xytext=o, textcoords="offset points", fontsize=7, ha="left" if o[0] > 0 else "right", va="center")
a.axhline(0, color="#CCCCCC", lw=.6, zorder=0); a.axvline(0, color="#CCCCCC", lw=.6, zorder=0); a.margins(.07); a.set_xlim(-2.75, 3.5)
a.set_xlabel(f"PC1 ({ev[0]:.1%} of variance)"); a.set_ylabel(f"PC2 ({ev[1]:.1%} of variance)"); a.legend(loc="upper left", bbox_to_anchor=(0, 1.0))
out(fig, "Figure2_PCA")

# Figure 3: Silhouette width of every region
fig, a = plt.subplots(figsize=(5.6, 5.2)); o = reg.sort_values(["cluster", "silhouette"], ascending=[False, True]).reset_index(drop=True)
y = np.arange(n) + (o.cluster == 1) * 1.2
for yy, v, c, f in zip(y, o.silhouette, o.cluster, o.ambiguous):
    a.barh(yy, v, color="white" if f else (C1 if c == 1 else C2), edgecolor=C1 if c == 1 else C2, height=.75, hatch="////" if f else None, lw=.8)
a.set_yticks(y); a.set_yticklabels(o.region, fontsize=7); a.axvline(s_i.mean(), ls="--", color=GREY, lw=.9)
a.text(s_i.mean() + .004, n + 1.3, f"average {s_i.mean():.3f}", fontsize=7, color=GREY, va="bottom")
a.set_ylim(-.8, n + 2.8); a.set_xlim(-.05, .39); a.axvline(0, color="black", lw=.7); a.set_xlabel("Silhouette width")
a.text(.385, 26, NAME[0], color=C1, ha="right"); a.text(.385, 5, NAME[1], color=C2, ha="right")
a.barh([-9], [0], color="white", edgecolor=GREY, hatch="////", label="ambiguous"); a.legend(loc="lower right")
out(fig, "Figure3_silhouette")

# Figure 4: ARI
fig, a = plt.subplots(figsize=(5.0, 4.0)); M = ari.values; im = a.imshow(M, cmap="Blues", vmin=0, vmax=1, interpolation="none")
for i in range(len(M)):
    for j in range(len(M)): a.text(j, i, f"{M[i, j]:.2f}".replace("-0.00", "0.00").replace("-", "\u2212"), ha="center", va="center", fontsize=7, color="white" if M[i, j] > .55 else "black")
a.set_xticks(range(len(M))); a.set_xticklabels(ari.columns, rotation=40, ha="right"); a.set_yticks(range(len(M))); a.set_yticklabels(ari.index)
a.spines[:].set_visible(False); a.tick_params(length=0); fig.colorbar(im, label="Adjusted Rand Index", shrink=.85); out(fig, "Figure4_ARI")

# Figure 5: clusterwise stability
fig, a = plt.subplots(figsize=(5.0, 2.7)); yy = 0; tick = []
for name, gdf in stab.groupby("algorithm", sort=False):
    for _, q_ in gdf.iterrows():
        col, mk = (C1, "o") if q_.cluster == 1 else (C2, "s")
        a.plot([q_.q025, q_.q975], [yy, yy], color=col, lw=1.4); a.plot(q_.jaccard_mean, yy, mk, color=col, ms=6)
        tick.append((yy, f"{name}, cluster {int(q_.cluster)} (n = {int(q_['size'])})")); yy += 1
    yy += .5
a.axvline(.75, ls=":", color=GREY); a.text(.745, -.75, "0.75 threshold", fontsize=7, color=GREY, ha="right", va="center"); a.set_ylim(yy - .2, -1.1)
a.set_yticks([p_[0] for p_ in tick]); a.set_yticklabels([p_[1] for p_ in tick]); a.set_xlim(.25, 1.03)
a.set_xlabel("Bootstrap Jaccard index (mean and 2.5th\u201397.5th percentiles)"); out(fig, "Figure5_stability")

# Figure 6: profiles
fig, a = plt.subplots(figsize=(5.4, 3.4)); yy = np.arange(len(IND))
a.hlines(yy, prof.C1_z, prof.C2_z, color="#BBBBBB", lw=1.5, zorder=1); a.scatter(prof.C1_z, yy, color=C1, marker="o", s=34, label=NAME[0], zorder=2); a.scatter(prof.C2_z, yy, color=C2, marker="s", s=32, label=NAME[1], zorder=2)
a.axvline(0, color="black", lw=.7); a.set_yticks(yy); a.set_yticklabels(prof.indicator); a.invert_yaxis(); a.set_xlim(-1.1, 1.1)
a.set_xlabel("Mean standardized slope (z); 0 = provincial average"); a.legend(loc="lower center", bbox_to_anchor=(.5, 1), ncol=2); out(fig, "Figure6_profiles")

# %%
with pd.ExcelWriter(f"{OUT}/all_tables.xlsx", engine="openpyxl") as xl:
    CONTENTS = {'Table2_k_selection': 'Table 2 and Figure 1: criteria for k = 1-8',
        'Table3_algorithms': 'Table 3: seven algorithms at k = 2',
        'Table4_level_baseline': 'Table 4: trend-based partition and level-based baselines',
        'Table5_sensitivity': 'Table 5: sensitivity of the PAM partition',
        'Table6_single_procedures': 'Table 6: conclusion of each procedure when used alone',
        'Table7_profiles': 'Table 7 and Figure 6: mean slope of each cluster',
        'TableS1_absent_clusters': 'Section 3.1: Jaccard index with absent clusters counted as zero or excluded',
        'TableS2_single_population': 'Section 3.1: comparison with a single population (500 data sets, 2,000 replicates each)',
        'TableS3_region_silhouette': 'Figure 3 and Section 3.2: Silhouette width, assignment consistency and ambiguity of each region',
        'TableS4_cluster_silhouette': 'Section 3.2: Silhouette width by cluster',
        'TableS5_ARI': 'Figure 4: Adjusted Rand Index between algorithms',
        'TableS6_stability': 'Figure 5 and Section 3.5: cluster-wise bootstrap Jaccard index',
        'TableS7_silhouette_boot': 'Section 3.5: average Silhouette width under resampling',
        'TableS8_level_vs_trend': 'Section 3.6: cross-tabulation of level-based and trend-based clusters',
        'TableS9_level_2024_missing': 'Section 3.6: 2024 baseline with other choices for the four missing counts',
        'TableS10_linearity': 'Section 2.2: fit of the linear trend',
        'TableS11_levels_by_cluster': 'Section 3.8: mean level by cluster, 2020 and 2024',
        'TableS12_slopes': 'Sections 2.2 and 3.8: slope of each region and indicator',
        'TableS13_share_2021': 'Sections 2.7 and 3.7: accuracy of the 2021 estimate of industrial contribution',
        'TableS14_establish_totals': 'Section 2.1: establishments, provincial totals',
        'TableS15_establish_jumps': 'Section 2.1: regions whose number of establishments changes by more than a factor of three',
        'TableS16_data_corrections': 'Section 2.1: every corrected or removed value with its source'}
    assert set(CONTENTS) == set(TABLES)
    pd.DataFrame(CONTENTS.items(), columns=["sheet", "where it is used in the article"]).to_excel(xl, sheet_name="Contents", index=False)
    for k_ in CONTENTS: TABLES[k_].to_excel(xl, sheet_name=k_, index=False)
    for w_ in xl.book.worksheets:
        for c_ in w_.columns: w_.column_dimensions[c_[0].column_letter].width = min(90, 2 + max(len(str(v_.value)) for v_ in c_ if v_.value is not None))
if os.path.isdir("/kaggle/working"): shutil.make_archive("/kaggle/working/revision_outputs", "zip", OUT)
import sklearn, scipy, sys
print("python", sys.version.split()[0], "| numpy", np.__version__, "| pandas", pd.__version__, "| scipy", scipy.__version__, "| scikit-learn", sklearn.__version__)

