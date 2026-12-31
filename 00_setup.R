# Packages, file paths, constants and shared helpers -----------------------------
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr); library(stringr); library(purrr)
  library(ggplot2); library(ggrepel); library(patchwork); library(viridis); library(scales)
  library(MASS, exclude = "select"); library(mgcv); library(sandwich); library(lmtest)
  library(geosphere); library(sf); library(terra, exclude = "extract"); library(spdep)
  library(openxlsx)
})

# Input files (see README.md)
paths <- list(
  deaths      = "data/deaths.xlsx",
  blocks      = "data/city_blocks.xlsx",
  water       = "data/WaterSources.xlsx",
  census_1860 = "data/census_1860.xlsx",
  census_1877 = "data/census_1877.xlsx",
  cause_codes = "data/cause_codes.xlsx",
  icd10h      = "data/icd10h.xlsx",
  basemap     = "data/basemap.tif",
  dem         = "data/dem.tif"        # downloaded on the first run if missing
)
dir_fig <- "outputs/figures"
dir_tab <- "outputs/tables"
for (d in c(dir_fig, dir_tab)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

FIG_DPI     <- 1200
CRS_UTM     <- 25831       # ETRS89 / UTM zone 31N
PEAK_DAYS   <- 250:280     # 7 September - 7 October 1865 (day of year)
PRUNE_M     <- 200         # minimum separation between water sources (joint GAM)
CENSUS_TOT  <- data.frame(year = c(1857, 1860, 1877, 1887),
                          pop  = c(51871, 52989, 57775, 60514))

age_labels <- c("0", "1-4", "5-9", "10-19", "20-29", "30-39", "40-49", "50-59", "60-69", "70-79", "80+")
# Ages are in completed years: "0" = under 1, "1-4" = 1 to 4, "5-9" = 5 to 9
age_breaks <- c(-1, 0, 4, 9, 19, 29, 39, 49, 59, 69, 79, 120)

place_levels <- c("Home", "Hospital/Institution", "Unspecified")
zone_levels  <- c("Safe zone", "Contaminated zone")     # Canavall / Canamunt
hisclass_levels <- c(
  "Higher managers", "Higher professionals",
  "Lower professionals and managers, clerical and sales personnel",
  "Lower clerical and sales personnel", "Skilled workers", "Farmers and fishermen",
  "Low-skilled and unskilled workers", "Low-skilled and skilled farm workers", "No data")

theme_paper <- function() {
  theme_classic(base_size = 11, base_family = "serif") +
    theme(panel.grid.major = element_line(colour = "grey90", linewidth = 0.35),
          axis.line = element_line(linewidth = 0.5),
          axis.title = element_text(face = "bold"),
          axis.text = element_text(colour = "black"),
          strip.background = element_rect(fill = "grey96", colour = "grey70"),
          strip.text = element_text(face = "bold"),
          legend.title = element_text(face = "bold"))
}
save_fig <- function(plot, name, width, height) {
  ggsave(file.path(dir_fig, name), plot, width = width, height = height,
         dpi = FIG_DPI, bg = "white")
}
save_table <- function(sheets, name) {
  wb <- createWorkbook()
  modifyBaseFont(wb, fontSize = 10, fontName = "Times New Roman")
  for (s in names(sheets)) {
    addWorksheet(wb, s)
    writeData(wb, s, sheets[[s]],
              headerStyle = createStyle(textDecoration = "bold", border = "TopBottom"))
    setColWidths(wb, s, cols = seq_along(sheets[[s]]), widths = "auto")
  }
  saveWorkbook(wb, file.path(dir_tab, name), overwrite = TRUE)
}
# Register ages -> years. Plain numbers are years; units for years, months, weeks,
# days and hours are converted ("6m" = 0.5, "1a 6m" = 1.5). Anything else is NA.
parse_age <- function(x) {
  units <- c(a = 1, y = 1, m = 1 / 12, s = 7 / 365.25, w = 7 / 365.25, d = 1 / 365.25, h = 1 / 8766)
  vapply(x, function(v) {
    v <- gsub(",", ".", trimws(tolower(v)), fixed = TRUE)
    if (is.na(v)) return(NA_real_)
    if (grepl("^[0-9]+(\\.[0-9]+)?$", v)) return(as.numeric(v))
    token <- "[0-9]+(\\.[0-9]+)?\\s*[\\p{L}]+\\.?"
    parts <- regmatches(v, gregexpr(token, v, perl = TRUE))[[1]]
    rest <- gsub("\\by\\b|\\bi\\b|[[:space:]]", "", gsub(token, "", v, perl = TRUE), perl = TRUE)
    if (!length(parts) || nzchar(rest)) return(NA_real_)
    number <- as.numeric(sub("^([0-9.]+).*$", "\\1", sub("\\s*[^0-9. ].*$", "", parts)))
    unit <- substr(sub("^[0-9. ]+", "", parts), 1, 1)
    sum(number * units[unit])
  }, numeric(1), USE.NAMES = FALSE)
}
cohens_d <- function(x, y) {
  (mean(x) - mean(y)) /
    sqrt(((length(x) - 1) * var(x) + (length(y) - 1) * var(y)) / (length(x) + length(y) - 2))
}
