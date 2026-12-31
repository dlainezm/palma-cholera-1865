# Reproduces the figures, tables and in-text statistics of the article.
# Run from the repository root:  Rscript run_all.R
for (script in c("00_setup.R", "01_data.R", "02_descriptives.R", "03_population_rates.R",
                 "04_spatial.R", "05_gam.R", "06_regression.R")) {
  message("\n>>> ", script)
  source(file.path("R", script), encoding = "UTF-8")
}
writeLines(capture.output(sessionInfo()), file.path("outputs", "session_info.txt"))
