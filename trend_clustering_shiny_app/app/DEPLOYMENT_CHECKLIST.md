# Deployment checklist

- [ ] Install dependencies and record R/package versions.
- [ ] Run `parse(file = "app.R")` in R.
- [ ] Run `shiny::runApp(".")` and test all eight tabs with bundled data.
- [ ] Compare numerical results with the manuscript and original implementation.
- [ ] Repeat the analysis with the same settings; check reproducibility.
- [ ] Test a custom CSV, duplicate rows, invalid years, nonpositive log inputs, and missing data.
- [ ] Check bootstrap and GMM warnings; inspect negative ARI display.
- [ ] Confirm data provenance, units, redistribution rights and anonymous-review requirements.
- [ ] Commit app.R, README.md, data and supporting files to GitHub.
- [ ] Deploy the directory containing app.R and data/; inspect hosting logs.
- [ ] Test public URL in a private browser window and add it to README only after success.
