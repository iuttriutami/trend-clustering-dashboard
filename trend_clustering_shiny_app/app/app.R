# =============================================================================
# Trend-Based Clustering of Regional Development : Validation Dashboard
# Companion Shiny app for:
# "A Validation Framework for Trend-Based Clustering of Regional Development:
#  Multi-Algorithm Agreement and Bootstrap Stability"
#
# Implements: OLS trend-slope extraction, z-standardization, k-selection
# (Silhouette / Davies-Bouldin / Calinski-Harabasz / Gap statistic),
# 7-algorithm comparison (PAM, CLARA, K-Means, Ward.D2, Complete, Average, GMM),
# inter-algorithm agreement (Adjusted Rand Index), bootstrap Jaccard stability,
# bootstrap Silhouette CI, cluster profiling/PCA, and a Theil-Sen sensitivity check.
# =============================================================================

required_pkgs <- c("shiny", "DT", "cluster", "fpc", "mclust",
                    "ggplot2", "reshape2")
library(shiny)
library(DT)
library(cluster)
library(fpc)
library(mclust)
library(ggplot2)
library(reshape2)

set.seed(123)

# ----------------------------------------------------------------------------
# Helper functions
# ----------------------------------------------------------------------------

ols_slope <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 2) return(NA_real_)
  unname(coef(lm(y[ok] ~ x[ok]))[2])
}

theilsen_slope <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  n <- length(x)
  if (n < 2) return(NA_real_)
  pairs <- combn(n, 2)
  slopes <- apply(pairs, 2, function(idx) {
    dx <- x[idx[2]] - x[idx[1]]
    if (dx == 0) return(NA_real_)
    (y[idx[2]] - y[idx[1]]) / dx
  })
  median(slopes, na.rm = TRUE)
}

compute_slope_matrix <- function(df, region_col, year_col, indicators,
                                  log_map, method = c("ols", "theilsen")) {
  method <- match.arg(method)
  regions <- unique(as.character(df[[region_col]]))
  B <- matrix(NA_real_, nrow = length(regions), ncol = length(indicators),
              dimnames = list(regions, indicators))
  for (r in regions) {
    sub <- df[df[[region_col]] == r, , drop = FALSE]
    x <- sub[[year_col]]
    for (ind in indicators) {
      y <- sub[[ind]]
      if (isTRUE(log_map[[ind]])) y <- suppressWarnings(log(y))
      B[r, ind] <- if (method == "ols") ols_slope(x, y) else theilsen_slope(x, y)
    }
  }
  B
}

standardize <- function(B) scale(B)

# Davies-Bouldin index, implemented manually (no external dependency beyond base R)
db_index <- function(Z, cl) {
  tryCatch({
    clusters <- sort(unique(cl))
    k <- length(clusters)
    if (k < 2) return(NA_real_)
    centroids <- t(sapply(clusters, function(cc) colMeans(Z[cl == cc, , drop = FALSE])))
    s <- sapply(seq_along(clusters), function(i) {
      pts <- Z[cl == clusters[i], , drop = FALSE]
      ctr <- centroids[i, ]
      mean(sqrt(rowSums(sweep(pts, 2, ctr, "-")^2)))
    })
    R <- matrix(0, k, k)
    for (i in 1:k) for (j in 1:k) if (i != j) {
      d_ij <- sqrt(sum((centroids[i, ] - centroids[j, ])^2))
      R[i, j] <- if (d_ij > 0) (s[i] + s[j]) / d_ij else NA_real_
    }
    mean(apply(R, 1, max, na.rm = TRUE))
  }, error = function(e) NA_real_)
}

# Calinski-Harabasz index via fpc::cluster.stats
ch_index <- function(Z, cl) {
  tryCatch(fpc::cluster.stats(dist(Z), cl)$ch, error = function(e) NA_real_)
}
sil_index <- function(Z, cl) {
  if (length(unique(cl)) < 2) return(NA_real_)
  mean(cluster::silhouette(cl, dist(Z))[, 3])
}

run_algorithms <- function(Z, k) {
  d <- dist(Z)
  res <- list()
  res$PAM      <- cluster::pam(Z, k)$clustering
  res$CLARA    <- cluster::clara(Z, k)$clustering
  res$KMeans   <- kmeans(Z, centers = k, nstart = 50)$cluster
  res$Ward     <- cutree(hclust(d, method = "ward.D2"), k)
  res$Complete <- cutree(hclust(d, method = "complete"), k)
  res$Average  <- cutree(hclust(d, method = "average"), k)
  gmm <- tryCatch(mclust::Mclust(Z, G = k, verbose = FALSE), error = function(e) NULL)
  res$GMM <- if (!is.null(gmm)) gmm$classification else rep(NA_integer_, nrow(Z))
  res
}

k_selection_curve <- function(Z, k_range = 2:8) {
  d <- dist(Z)
  out <- data.frame()
  for (k in k_range) {
    pam_cl  <- cluster::pam(Z, k)$clustering
    ward_cl <- cutree(hclust(d, method = "ward.D2"), k)
    out <- rbind(out,
      data.frame(k = k, method = "PAM",
                 Silhouette = sil_index(Z, pam_cl),
                 DaviesBouldin = db_index(Z, pam_cl),
                 CalinskiHarabasz = ch_index(Z, pam_cl)),
      data.frame(k = k, method = "Ward.D2",
                 Silhouette = sil_index(Z, ward_cl),
                 DaviesBouldin = db_index(Z, ward_cl),
                 CalinskiHarabasz = ch_index(Z, ward_cl))
    )
  }
  out
}

# ----------------------------------------------------------------------------
# Default bundled dataset (35 districts/cities, Central Java, 2020-2024)
# ----------------------------------------------------------------------------
default_path <- file.path("data", "panel_data.csv")
default_df <- if (file.exists(default_path)) read.csv(default_path, stringsAsFactors = FALSE) else NULL

default_indicator_cols <- c("PDRB", "Kemiskinan", "Sanitasi", "KontribusiIndustri",
                             "PertumbuhanIndustri", "JumlahIndustri", "TPAK", "TPT", "IPM")
default_direction <- c(PDRB = 1, Kemiskinan = -1, Sanitasi = 1, KontribusiIndustri = 1,
                        PertumbuhanIndustri = 1, JumlahIndustri = 1, TPAK = 1, TPT = -1, IPM = 1)
default_log <- c(PDRB = TRUE, Kemiskinan = FALSE, Sanitasi = FALSE, KontribusiIndustri = FALSE,
                  PertumbuhanIndustri = FALSE, JumlahIndustri = TRUE, TPAK = FALSE,
                  TPT = FALSE, IPM = FALSE)
indicator_labels <- c(Kabupaten_Kota = "Regency/City", Tahun = "Year", PDRB = "Gross Regional Domestic Product (GRDP)", Kemiskinan = "Poverty Rate",
                       Sanitasi = "Access to Adequate Sanitation", KontribusiIndustri = "Industrial Sector Contribution",
                       PertumbuhanIndustri = "Industrial Growth", JumlahIndustri = "Number of Industrial Establishments",
                       TPAK = "Labor Force Participation Rate", TPT = "Open Unemployment Rate",
                       IPM = "Human Development Index")

# Display labels only: preserve original CSV keys and analytical values.
label_for <- function(x) {
  y <- unname(indicator_labels[x]); y[is.na(y)] <- x[is.na(y)]; y
}
label_choices <- function(x) setNames(x, label_for(x))
label_table <- function(x) { colnames(x) <- label_for(colnames(x)); x }

# =============================================================================
# UI
# =============================================================================
ui <- navbarPage(
  title = "Trend-Based Clustering Dashboard",
  id = "main_tabs",
  theme = NULL,
  header = tagList(tags$head(tags$style(HTML("
    body {background:#f5f7fa;color:#243447;font-size:14px;}
    .navbar-default {background:#17354d;border:0;border-radius:0;}
    .navbar-default .navbar-brand,.navbar-default .navbar-brand:hover,.navbar-default .navbar-nav>li>a {color:#fff;}
    .navbar-default .navbar-nav>.active>a,.navbar-default .navbar-nav>.active>a:hover {background:#e4edf5;color:#17354d;}
    .navbar-default .navbar-nav>li>a:hover {background:#28516d;color:white;}
    .well,.tab-pane {background:white;border:1px solid #dce4eb;border-radius:8px;padding:18px;}
    h4 {color:#17354d;font-weight:600;margin-top:18px;}
    .dataTables_wrapper {margin-bottom:22px;}
    .shiny-output-error {white-space:pre-wrap;color:#9b3030;padding:10px;}
    .btn-primary {background:#245b83;border-color:#245b83;}
    .study-note {padding:12px 16px;margin:0 0 14px;background:#eaf1f7;border-radius:6px;}
  "))), div(class="study-note", strong("Regional development validation framework"),
    " | Central Java case study (2020-2024). Use the bundled data or upload a compatible panel dataset.")),

  tabPanel("1. Setup",
    sidebarLayout(
      sidebarPanel(width = 4,
        h4("Data Source"),
        fileInput("upload", "Upload panel data (.csv)", accept = ".csv"),
        helpText("Leave blank to use the bundled dataset (35 regencies/cities, Central Java, 2020-2024)."),
        hr(),
        uiOutput("column_mapping_ui"),
        hr(),
        uiOutput("indicator_config_ui"),
        hr(),
        numericInput("k_choice", "Number of clusters (k):", value = 2, min = 2, max = 8, step = 1),
        numericInput("boot_B", "Bootstrap replications (B):", value = 500, min = 50, max = 2000, step = 50),
        actionButton("run", "Run Analysis", class = "btn-primary", width = "100%"),
        br(), br(), textOutput("analysis_status"),
        helpText("After changing any setting, click Run Analysis again. Results describe the last completed run.")
      ),
      mainPanel(width = 8,
        h4("Panel Data Preview"),
        p("Default case study: 35 regions, 175 observations, nine indicators. For uploaded data, see the summary below."),
        p("One row per region-year. Missing indicator values are omitted pairwise during slope estimation; no imputation is performed."),
        DTOutput("raw_table"),
        br(),
        verbatimTextOutput("data_summary")
      )
    )
  ),

  tabPanel("2. Trends",
    fluidRow(
      column(12,
        h4("Slope Matrix (OLS): Regions × Indicators"),
        p("Slopes are estimated by OLS regression of each indicator on year within each region; ",
          "selected indicators are log-transformed before slope estimation."),
        DTOutput("slope_table"),
        br(),
        h4("Standardized Matrix (Z-scores)"),
        DTOutput("z_table")
      )
    )
  ),

  tabPanel("3. Select k",
    fluidRow(
      column(6, plotOutput("plot_sil_k")),
      column(6, plotOutput("plot_db_k"))
    ),
    fluidRow(
      column(6, plotOutput("plot_ch_k")),
      column(6, plotOutput("plot_gap_k"))
    ),
    hr(),
    h4("Cluster Number Selection Summary"),
    DTOutput("k_summary_table")
  ),

  tabPanel("4. Algorithms",
    h4(textOutput("algo_header")),
    DTOutput("algo_table"),
    br(),
    plotOutput("cluster_size_plot")
  ),

  tabPanel("5. Agreement",
    h4("Pairwise Adjusted Rand Index"),
    plotOutput("ari_heatmap", height = "500px"),
    br(),
    DTOutput("ari_table")
  ),

  tabPanel("6. Stability",
    h4("Jaccard Bootstrap Stability per Cluster (PAM, Ward, K-Means)"),
    p("The dashed line marks the reference stability threshold of 0.75 (Hennig, 2007)."),
    plotOutput("jaccard_plot", height = "450px"),
    DTOutput("jaccard_table"),
    hr(),
    h4("Bootstrap Interval for Mean Silhouette (selected PAM solution)"),
    verbatimTextOutput("sil_ci_text"),
    plotOutput("sil_boot_hist")
  ),

  tabPanel("7. Profiles",
    fluidRow(
      column(6,
        h4("PCA Projection (PC1 vs PC2)"),
        plotOutput("pca_plot", height = "450px")
      ),
      column(6,
        h4("Cluster Profiles (mean standardized slopes)"),
        plotOutput("profile_plot", height = "450px")
      )
    ),
    hr(),
    h4("Mean Unstandardized Slopes by Cluster"),
    DTOutput("profile_table"),
    h4("Policy-oriented standardized profiles"),
    p("Positive values indicate relatively favorable trends after applying the selected policy directions. These signs do not change Euclidean clustering distances."),
    DTOutput("oriented_profile"),
    hr(),
    fluidRow(
      column(6, h4("Cluster 1 Members"), verbatimTextOutput("cluster1_members")),
      column(6, h4("Other Cluster Members"), verbatimTextOutput("cluster2_members"))
    )
  ),

  tabPanel("8. Sensitivity",
    p("OLS slopes are replaced by Theil-Sen estimates (median pairwise slopes), ",
      "and PAM is rerun at the same k. ",
      "The adjusted Rand index compares the two partitions."),
    verbatimTextOutput("sensitivity_text"),
    DTOutput("sensitivity_table")
  )
)

# =============================================================================
# SERVER
# =============================================================================
server <- function(input, output, session) {

  # ---------------- Data source ----------------
  raw_data <- reactive({
    if (!is.null(input$upload)) {
      df <- tryCatch(read.csv(input$upload$datapath, stringsAsFactors = FALSE), error = function(e) NULL)
    } else {
      df <- default_df
    }
    validate(need(!is.null(df), "No data available. Upload a CSV or restore the bundled dataset."))
    df
  })

  output$raw_table <- renderDT({
    datatable(label_table(raw_data()), options = list(pageLength = 10, lengthMenu = c(10, 25, 50), scrollX = TRUE))
  })

  output$data_summary <- renderPrint({
    df <- raw_data()
    cat("Number of rows:", nrow(df), "\n")
    cat("Columns:", paste(label_for(colnames(df)), collapse = ", "), "\n")
    if (!is.null(region_key()) && region_key() %in% colnames(df)) {
      cat("Unique regions:", length(unique(df[[region_key()]])), "\n")
    }
    na_counts <- colSums(is.na(df))
    if (any(na_counts > 0)) {
      cat("\nMissing values (NA) by column:\n")
      print(setNames(na_counts, label_for(names(na_counts)))[na_counts > 0])
    } else {
      cat("\nNo missing values.\n")
    }
  })

  # ---------------- Column mapping UI ----------------
  # Bundled data mapping is fixed; uploaded data remain configurable.
  region_key <- reactive({ if (is.null(input$upload)) "Kabupaten_Kota" else input$region_col })
  year_key <- reactive({ if (is.null(input$upload)) "Tahun" else input$year_col })
  output$column_mapping_ui <- renderUI({
    df <- raw_data()
    cols <- colnames(df)
    validate(need(length(cols) >= 4, "Provide region, year and at least two indicator columns."))
    if (is.null(input$upload)) return(tagList(h4("Column Mapping"),
      p(strong("Region: "), "Regency/City"), p(strong("Year: "), "Year"),
      helpText("Automatically configured for the bundled dataset.")))
    region_guess <- if ("Kabupaten_Kota" %in% cols) "Kabupaten_Kota" else cols[1]
    year_guess   <- if ("Tahun" %in% cols) "Tahun" else cols[2]
    tagList(
      h4("Column Mapping"),
      selectInput("region_col", "Region column:", choices = label_choices(cols), selected = region_guess),
      selectInput("year_col", "Year column:", choices = label_choices(cols), selected = year_guess)
    )
  })

  numeric_candidates <- reactive({
    df <- raw_data()
    req(region_key(), year_key())
    cols <- setdiff(colnames(df), c(region_key(), year_key()))
    cols[sapply(df[cols], is.numeric)]
  })

  output$indicator_config_ui <- renderUI({
    cands <- numeric_candidates()
    req(length(cands) > 0)
    preselect <- intersect(default_indicator_cols, cands)
    if (length(preselect) == 0) preselect <- cands
    tagList(
      h4("Select Indicators"),
      checkboxGroupInput("indicator_cols", NULL, choices = label_choices(cands), selected = preselect),
      helpText("Set the policy direction and log transformation for each selected indicator. Policy direction is used for the oriented profile only."),
      uiOutput("indicator_direction_ui")
    )
  })

  output$indicator_direction_ui <- renderUI({
    req(input$indicator_cols)
    rows <- lapply(input$indicator_cols, function(ind) {
      dir_default <- if (ind %in% names(default_direction)) default_direction[[ind]] else 1
      log_default <- if (ind %in% names(default_log)) default_log[[ind]] else FALSE
      fluidRow(
        column(6, tags$b(label_for(ind))),
        column(3, selectInput(paste0("dir_", ind), NULL,
                               choices = c("Desirable (+1)" = "1", "Undesirable (-1)" = "-1"),
                               selected = as.character(dir_default))),
        column(3, checkboxInput(paste0("log_", ind), "log-transform", value = log_default))
      )
    })
    do.call(tagList, rows)
  })

  indicator_config <- reactive({
    req(input$indicator_cols)
    inds <- input$indicator_cols
    req(all(vapply(inds, function(ind) !is.null(input[[paste0("dir_", ind)]]) && !is.null(input[[paste0("log_", ind)]]), logical(1))))
    direction <- setNames(sapply(inds, function(ind) as.numeric(input[[paste0("dir_", ind)]])), inds)
    log_map <- setNames(sapply(inds, function(ind) isTRUE(input[[paste0("log_", ind)]])), inds)
    list(indicators = inds, direction = direction, log_map = log_map)
  })

  # ---------------- Main analysis pipeline (on button press) ----------------
  status <- reactiveVal("Ready. Click Run Analysis to begin.")
  output$analysis_status <- renderText(status())
  results <- eventReactive(input$run, {
    status("Running analysis. Please wait.")
    tryCatch({
    df <- raw_data()
    cfg <- indicator_config()
    region_col <- region_key()
    year_col <- year_key()
    inds <- cfg$indicators
    k <- input$k_choice
    B_boot <- input$boot_B

    validate(need(region_col %in% names(df) && year_col %in% names(df), "Select valid region and year columns."),
             need(all(inds %in% setdiff(names(df), c(region_col, year_col))), "Select indicator columns distinct from region and year."),
             need(length(inds) >= 2, "Select at least two numeric indicators."),
             need(is.numeric(df[[year_col]]) && all(is.finite(df[[year_col]])), "Year must contain finite numeric values."),
             need(region_col != year_col, "Region and year columns must differ."),
             need(!anyNA(df[[region_col]]) && all(nzchar(trimws(as.character(df[[region_col]])))), "Region identifiers must not be missing."),
             need(!anyDuplicated(df[c(region_col, year_col)]), "Duplicate region-year rows are not allowed."),
             need(length(unique(df[[region_col]])) > k, "The number of regions must exceed k."),
             need(is.finite(k) && k == as.integer(k) && k >= 2 && k <= 8, "k must be an integer from 2 to 8."),
             need(is.finite(B_boot) && B_boot == as.integer(B_boot) && B_boot >= 50 && B_boot <= 2000, "Bootstrap replications must be an integer from 50 to 2000."))
    for (ind in inds) {
      if (isTRUE(cfg$log_map[[ind]])) validate(need(all(df[[ind]][!is.na(df[[ind]])] > 0), paste("Log transformation requires positive values:", label_for(ind))))
    }
    set.seed(123)
    withProgress(message = "Running analysis...", value = 0, {

      incProgress(0.1, detail = "OLS slope extraction")
      B <- compute_slope_matrix(df, region_col, year_col, inds, cfg$log_map, method = "ols")
      bad <- which(!is.finite(B), arr.ind = TRUE)
      validate(need(nrow(bad) == 0, if (nrow(bad)) paste("Slope unavailable:", paste(head(paste(rownames(B)[bad[,1]], label_for(colnames(B)[bad[,2]]), sep = ": "), 5), collapse = "; ")) else ""))
      zero <- colnames(B)[apply(B, 2, sd) <= 0]
      validate(need(length(zero) == 0, paste("Zero slope variance:", paste(label_for(zero), collapse = ", "))))
      Z <- standardize(B)

      incProgress(0.15, detail = "Cluster Number Selection")
      k_curve <- k_selection_curve(Z, 2:min(8, nrow(Z)-1))
      gap <- tryCatch(
        cluster::clusGap(Z, FUNcluster = function(x, k) list(cluster = cluster::pam(x, k)$clustering),
                          K.max = min(8, nrow(Z)-1), B = 50),
        error = function(e) NULL
      )

      incProgress(0.2, detail = "Running seven algorithms")
      algos <- run_algorithms(Z, k)
      algo_metrics <- do.call(rbind, lapply(names(algos), function(nm) {
        cl <- algos[[nm]]
        if (anyNA(cl)) return(data.frame(Algorithm = nm, Silhouette = NA_real_, DaviesBouldin = NA_real_, ClusterSizes = "Unavailable", MinClusterSize = NA_integer_))
        sizes <- table(cl)
        data.frame(Algorithm = nm,
                   Silhouette = round(sil_index(Z, cl), 3),
                   DaviesBouldin = round(db_index(Z, cl), 3),
                   ClusterSizes = paste(sizes, collapse = " vs "),
                   MinClusterSize = min(sizes))
      }))

      incProgress(0.15, detail = "Computing pairwise ARI")
      algo_names <- names(algos)
      ari_mat <- matrix(NA_real_, length(algo_names), length(algo_names),
                         dimnames = list(algo_names, algo_names))
      for (i in seq_along(algo_names)) {
        for (j in seq_along(algo_names)) {
          if (!anyNA(algos[[algo_names[i]]]) && !anyNA(algos[[algo_names[j]]])) ari_mat[i, j] <- mclust::adjustedRandIndex(algos[[algo_names[i]]], algos[[algo_names[j]]])
        }
      }

      incProgress(0.2, detail = "Bootstrap stability (Jaccard)")
      cb_pam  <- fpc::clusterboot(Z, B = B_boot, clustermethod = fpc::pamkCBI,
                                   krange = k, seed = 123, count = FALSE)
      cb_ward <- fpc::clusterboot(Z, B = B_boot, clustermethod = fpc::hclustCBI,
                                   k = k, method = "ward.D2", seed = 123, count = FALSE)
      cb_km   <- fpc::clusterboot(Z, B = B_boot, clustermethod = fpc::kmeansCBI,
                                   k = k, seed = 123, count = FALSE)
      jaccard_df <- data.frame(
        Cluster = rep(1:k, 3),
        Algorithm = rep(c("PAM", "Ward.D2", "K-Means"), each = k),
        Jaccard = c(cb_pam$bootmean, cb_ward$bootmean, cb_km$bootmean)
      )

      incProgress(0.1, detail = "Bootstrap Silhouette CI")
      sil_boot <- numeric(min(B_boot, 500))
      n_obs <- nrow(Z)
      for (b in seq_along(sil_boot)) {
        idx <- sample(seq_len(n_obs), replace = TRUE)
        Zb <- Z[idx, , drop = FALSE]
        pam_b <- tryCatch(cluster::pam(Zb, k), error = function(e) NULL)
        sil_boot[b] <- if (!is.null(pam_b)) sil_index(Zb, pam_b$clustering) else NA_real_
      }
      sil_ci <- quantile(sil_boot, c(0.025, 0.975), na.rm = TRUE)

      incProgress(0.05, detail = "Theil-Sen sensitivity")
      B_ts <- compute_slope_matrix(df, region_col, year_col, inds, cfg$log_map, method = "theilsen")
      validate(need(all(is.finite(B_ts)) && all(apply(B_ts, 2, sd) > 0), "Theil-Sen slopes cannot be standardized for the selected data."))
      Z_ts <- standardize(B_ts)
      pam_ts <- cluster::pam(Z_ts, k)$clustering
      ari_sensitivity <- mclust::adjustedRandIndex(algos$PAM, pam_ts)

      incProgress(0.05, detail = "Completed")
      status(paste("Analysis completed. Regions:", nrow(Z), "| Indicators:", ncol(Z), "| k:", k, "| B:", B_boot))
      showNotification("Analysis completed. Open the results tabs.", type = "message")

      list(
        B = B, Z = Z, k = k, k_curve = k_curve, gap = gap,
        algos = algos, algo_metrics = algo_metrics, ari_mat = ari_mat,
        jaccard_df = jaccard_df, sil_boot = sil_boot, sil_ci = sil_ci,
        B_ts = B_ts, pam_ts = pam_ts, ari_sensitivity = ari_sensitivity,
        direction = cfg$direction, region_col = region_col
      )
    })
    }, error = function(e) {
      msg <- conditionMessage(e)
      if (!nzchar(msg)) msg <- "Check the selected columns and indicator settings, then run again."
      status(paste("Analysis not completed:", msg))
      showNotification(msg, type = "error", duration = NULL)
      validate(need(FALSE, msg))
    })
  })
  # Evaluate on button press even when all result tabs are hidden.
  observeEvent(input$run, { tryCatch(results(), error = function(e) NULL) }, ignoreInit = TRUE)

  # ---------------- Tab 2: trend extraction ----------------
  output$slope_table <- renderDT({
    req(results())
    datatable(label_table(round(results()$B, 4)), options = list(pageLength = 10, scrollX = TRUE))
  })
  output$z_table <- renderDT({
    req(results())
    datatable(label_table(round(results()$Z, 3)), options = list(pageLength = 10, scrollX = TRUE))
  })

  # ---------------- Tab 3: k selection ----------------
  output$plot_sil_k <- renderPlot({
    req(results())
    kc <- results()$k_curve
    ggplot(kc, aes(k, Silhouette, color = method)) + geom_line() + geom_point() +
      labs(title = "Silhouette vs k (higher is better)", x = "k", y = "Silhouette") +
      theme_minimal()
  })
  output$plot_db_k <- renderPlot({
    req(results())
    kc <- results()$k_curve
    ggplot(kc, aes(k, DaviesBouldin, color = method)) + geom_line() + geom_point() +
      labs(title = "Davies-Bouldin vs k (lower is better)", x = "k", y = "Davies-Bouldin") +
      theme_minimal()
  })
  output$plot_ch_k <- renderPlot({
    req(results())
    kc <- results()$k_curve
    ggplot(kc, aes(k, CalinskiHarabasz, color = method)) + geom_line() + geom_point() +
      labs(title = "Calinski-Harabasz vs k (higher is better)", x = "k", y = "Calinski-Harabasz") +
      theme_minimal()
  })
  output$plot_gap_k <- renderPlot({
    req(results())
    gap <- results()$gap
    if (is.null(gap)) {
      plot.new(); text(0.5, 0.5, "Gap statistic unavailable")
    } else {
      plot(gap, main = "Gap Statistic")
    }
  })
  output$k_summary_table <- renderDT({
    req(results())
    kc <- results()$k_curve
    pam_kc  <- kc[kc$method == "PAM", ]
    ward_kc <- kc[kc$method == "Ward.D2", ]
    gap <- results()$gap
    gap_k <- if (!is.null(gap)) {
      tryCatch(cluster::maxSE(gap$Tab[, "gap"], gap$Tab[, "SE.sim"]), error = function(e) NA)
    } else NA
    summary_df <- data.frame(
      Criterion = c("Silhouette (PAM) optimum", "Davies-Bouldin (PAM) optimum",
                   "Calinski-Harabasz (PAM) optimum", "Silhouette (Ward.D2) optimum",
                   "Davies-Bouldin (Ward.D2) optimum", "Calinski-Harabasz (Ward.D2) optimum",
                   "Gap statistic (maxSE)"),
      Selected_k = c(pam_kc$k[which.max(pam_kc$Silhouette)],
                     pam_kc$k[which.min(pam_kc$DaviesBouldin)],
                     pam_kc$k[which.max(pam_kc$CalinskiHarabasz)],
                     ward_kc$k[which.max(ward_kc$Silhouette)],
                     ward_kc$k[which.min(ward_kc$DaviesBouldin)],
                     ward_kc$k[which.max(ward_kc$CalinskiHarabasz)],
                     gap_k)
    )
    datatable(summary_df, options = list(dom = "t"))
  })

  # ---------------- Tab 4: algorithm comparison ----------------
  output$algo_header <- renderText({
    req(results())
    paste0("Internal metrics for seven algorithms at k = ", results()$k)
  })
  output$algo_table <- renderDT({
    req(results())
    datatable(results()$algo_metrics, options = list(dom = "t"))
  })
  output$cluster_size_plot <- renderPlot({
    req(results())
    algos <- results()$algos
    df_sizes <- do.call(rbind, lapply(names(algos), function(nm) {
      if (anyNA(algos[[nm]])) return(NULL)
      t <- table(algos[[nm]])
      data.frame(Algorithm = nm, Cluster = names(t), Size = as.numeric(t))
    }))
    ggplot(df_sizes, aes(Algorithm, Size, fill = Cluster)) +
      geom_col(position = "stack") +
      labs(title = "Cluster Sizes by Algorithm", y = "Number of Regions") +
      theme_minimal()
  })

  # ---------------- Tab 5: ARI ----------------
  output$ari_heatmap <- renderPlot({
    req(results())
    m <- results()$ari_mat
    dfm <- reshape2::melt(m)
    ggplot(dfm, aes(Var1, Var2, fill = value)) +
      geom_tile() +
      geom_text(aes(label = round(value, 2)), size = 4) +
      scale_fill_gradient2(low = "firebrick", mid = "white", high = "steelblue", midpoint = 0, limits = c(-1, 1)) +
      labs(title = "Pairwise Adjusted Rand Index", x = NULL, y = NULL, fill = "ARI") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  })
  output$ari_table <- renderDT({
    req(results())
    datatable(round(results()$ari_mat, 3))
  })

  # ---------------- Tab 6: bootstrap stability ----------------
  output$jaccard_plot <- renderPlot({
    req(results())
    df <- results()$jaccard_df
    ggplot(df, aes(factor(Cluster), Jaccard, fill = Algorithm)) +
      geom_col(position = position_dodge()) +
      geom_hline(yintercept = 0.75, linetype = "dashed", color = "red") +
      labs(title = "Bootstrap Jaccard Stability per Cluster", x = "Cluster", y = "Mean Jaccard") +
      ylim(0, 1) +
      theme_minimal()
  })
  output$jaccard_table <- renderDT({
    req(results())
    datatable(results()$jaccard_df, options = list(dom = "t"))
  })
  output$sil_ci_text <- renderPrint({
    req(results())
    r <- results()
    cat("Bootstrap mean silhouette:", round(mean(r$sil_boot, na.rm = TRUE), 3), "\n")
    cat("Successful bootstrap replicates:", sum(is.finite(r$sil_boot)), "of", length(r$sil_boot), "\n")
    cat("95% percentile interval:", round(r$sil_ci[1], 3), "-", round(r$sil_ci[2], 3), "\n")
  })
  output$sil_boot_hist <- renderPlot({
    req(results())
    r <- results()
    ggplot(data.frame(sil = r$sil_boot), aes(sil)) +
      geom_histogram(bins = 30, fill = "steelblue", color = "white") +
      geom_vline(xintercept = r$sil_ci, linetype = "dashed", color = "red") +
      labs(title = "Bootstrap Distribution of Mean Silhouette (PAM)",
           x = "Mean Silhouette", y = "Frequency") +
      theme_minimal()
  })

  # ---------------- Tab 7: typology & profiles ----------------
  output$pca_plot <- renderPlot({
    req(results())
    r <- results()
    pca <- prcomp(r$Z)
    var_exp <- round(100 * (pca$sdev^2 / sum(pca$sdev^2))[1:2], 1)
    df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                      Cluster = factor(r$algos$PAM), Region = rownames(r$Z))
    ggplot(df, aes(PC1, PC2, color = Cluster, label = Region)) +
      geom_point(size = 3) +
      ggrepel_or_text(df) +
      labs(title = "PCA Projection (PAM solution)",
           x = paste0("PC1 (", var_exp[1], "%)"), y = paste0("PC2 (", var_exp[2], "%)")) +
      theme_minimal()
  })

  output$profile_plot <- renderPlot({
    req(results())
    r <- results()
    Z <- r$Z; cl <- r$algos$PAM
    prof <- aggregate(Z, by = list(Cluster = cl), FUN = mean)
    prof_long <- reshape2::melt(prof, id.vars = "Cluster")
    prof_long$variable <- label_for(as.character(prof_long$variable))
    ggplot(prof_long, aes(variable, value, fill = factor(Cluster))) +
      geom_col(position = position_dodge()) +
      labs(title = "Mean Standardized Slopes by Cluster",
           x = NULL, y = "Mean z-slope", fill = "Cluster") +
      theme_minimal() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  })

  output$profile_table <- renderDT({
    req(results())
    r <- results()
    B <- r$B; cl <- r$algos$PAM
    prof <- aggregate(B, by = list(Cluster = cl), FUN = mean)
    datatable(label_table(round_df(prof)), options = list(dom = "t"))
  })

  output$oriented_profile <- renderDT({
    r <- results()
    oriented <- sweep(r$Z, 2, r$direction[colnames(r$Z)], "*")
    datatable(label_table(round_df(aggregate(oriented, by = list(Cluster = r$algos$PAM), FUN = mean))), options = list(dom = "t"))
  })
  output$cluster1_members <- renderPrint({
    req(results())
    r <- results()
    cat(rownames(r$Z)[r$algos$PAM == 1], sep = "\n")
  })
  output$cluster2_members <- renderPrint({
    req(results())
    r <- results()
    other <- sort(unique(r$algos$PAM))
    other <- other[other != 1]
    for (cc in other) {
      cat("Cluster", cc, ":\n")
      cat(rownames(r$Z)[r$algos$PAM == cc], sep = "\n")
      cat("\n")
    }
  })

  # ---------------- Tab 8: sensitivity ----------------
  output$sensitivity_text <- renderPrint({
    req(results())
    r <- results()
    cat("ARI (OLS-based PAM vs Theil-Sen-based PAM):", round(r$ari_sensitivity, 3), "\n")
  })
  output$sensitivity_table <- renderDT({
    req(results())
    r <- results()
    df <- data.frame(Region = rownames(r$Z),
                      Cluster_OLS = r$algos$PAM,
                      Cluster_TheilSen = r$pam_ts)
    datatable(df, options = list(pageLength = 10))
  })
}

# ---------------- small utilities used above ----------------
round_df <- function(df) {
  num_cols <- sapply(df, is.numeric)
  df[num_cols] <- round(df[num_cols], 4)
  df
}
ggrepel_or_text <- function(df) {
  if (requireNamespace("ggrepel", quietly = TRUE)) {
    ggrepel::geom_text_repel(size = 3, max.overlaps = 20)
  } else {
    ggplot2::geom_text(size = 2.8, vjust = -0.7, check_overlap = TRUE)
  }
}

shinyApp(ui, server)
