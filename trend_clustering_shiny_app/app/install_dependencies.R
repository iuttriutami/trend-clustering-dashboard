packages <- c("shiny", "DT", "cluster", "fpc", "mclust", "ggplot2", "reshape2", "ggrepel")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
print(sessionInfo())
print(sapply(packages, function(p) if (requireNamespace(p, quietly = TRUE)) as.character(packageVersion(p)) else NA_character_))
