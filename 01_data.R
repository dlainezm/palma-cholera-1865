# Data loading and cleaning ------------------------------------------------------
# Source column names and values are in Spanish/Catalan, as in the archival files.

# Coordinates stored as DDMMSSss integers -> decimal degrees
dms_to_decimal <- function(x) {
  s <- ifelse(is.na(x), NA_character_, sprintf("%08.0f", x))
  s[nchar(s) != 8] <- NA
  deg <- as.numeric(substr(s, 1, 2))
  min <- as.numeric(substr(s, 3, 4))
  sec <- as.numeric(substr(s, 5, 8)) / 100
  ifelse(min > 59 | sec > 59.99, NA, deg + min / 60 + sec / 3600)
}

# Canamunt / Canavall: boundary along La Rambla and El Born (longitude by latitude)
boundary <- data.frame(
  lat = c(39.567274 + 0.000141 * 0:41, 39.573195 + 0.000141 * 0:17),
  lon = c(
    2.645927, 2.646055, 2.646147, 2.646239, 2.646312, 2.646312, 2.646312, 2.646312, 2.646312, 2.646312,
    2.646330, 2.646330, 2.646367, 2.646385, 2.646349, 2.646385, 2.646404, 2.646495, 2.646569, 2.646642,
    2.646716, 2.646789, 2.646881, 2.647028, 2.647193, 2.647394, 2.647596, 2.648000, 2.648165, 2.648385,
    2.649872, 2.651284, 2.651303, 2.651284, 2.651266, 2.651156, 2.651046, 2.650917, 2.650789, 2.650624,
    2.650514, 2.650404, 2.650349, 2.650275, 2.650183, 2.650092, 2.650037, 2.649945, 2.649927, 2.649835,
    2.649761, 2.649670, 2.649596, 2.649523, 2.649358, 2.649119, 2.648881, 2.648569, 2.648220, 2.647872))
assign_zone <- function(lon, lat) {
  limit <- approx(boundary$lat, boundary$lon, xout = lat, rule = 2)$y
  factor(ifelse(lon >= limit, "Contaminated zone", "Safe zone"), levels = zone_levels)
}

classify_place <- function(x) {
  x <- str_squish(tolower(x))
  factor(case_when(
    str_detect(x, "^en su casa$|^casa|domicil|habitacion") ~ "Home",
    str_detect(x, "hospital|lazareto|inclusa|presidio|convento|seminario") ~ "Hospital/Institution",
    TRUE ~ "Unspecified"), levels = place_levels)
}

classify_hisclass <- function(x) {
  x <- str_squish(tolower(x))
  out <- case_when(
    is.na(x) | x %in% c("", "status", "without data", "no data", "h0", "h0: no data") ~ 9L,
    x %in% c("military (officers) and administration", "higher managers", "h1", "h1: higher managers") ~ 1L,
    x %in% c("liberal professionals", "higher professionals", "h2", "h2: higher professionals") ~ 2L,
    x %in% c("merchants and traders", "lower professionals and managers, clerical and sales personnel", "h3") |
      str_detect(x, "^h3:") ~ 3L,
    x %in% c("lower clerical sales", "lower clerical and sales personnel", "h4") | str_detect(x, "^h4:") ~ 4L,
    x %in% c("skilled workers", "h5", "h5: skilled workers") ~ 5L,
    x %in% c("farmers", "farmers and fishermen", "h6", "h6: farmers and fishermen") ~ 6L,
    str_detect(x, "unskilled|^h7:") ~ 7L,
    str_detect(x, "low-skilled.*farm|farm workers|^h8:") ~ 8L,
    TRUE ~ 9L)
  factor(hisclass_levels[out], levels = hisclass_levels)
}

# City blocks (with two transcription errors corrected)
blocks <- read_excel(paths$blocks) %>%
  transmute(block = as.character(manzana),
            lat_raw = as.numeric(latitud), lon_raw = as.numeric(longitud)) %>%
  mutate(lat = dms_to_decimal(if_else(lat_raw == 19341686, 39341686, lat_raw)),
         lon = dms_to_decimal(if_else(lon_raw == 238441, 2384410, lon_raw))) %>%
  filter(!is.na(lat), !is.na(lon)) %>%
  mutate(zone = assign_zone(lon, lat))

# Water sources
# Decimal columns in the file are spreadsheet formulas, so the DMS columns are read
water <- read_excel(paths$water) %>%
  transmute(number = as.integer(`No.`),
            name = str_squish(as.character(Name)),
            lat = dms_to_decimal(as.numeric(`Latitude (DMS)`)),
            lon = dms_to_decimal(as.numeric(`Longitude (DMS)`))) %>%
  filter(!is.na(lat), !is.na(lon)) %>%
  distinct(number, .keep_all = TRUE)

# Death register: one row per death
deaths <- read_excel(paths$deaths) %>%
  rename(age_raw = edad, block = manzana, residence = `vecino de`,
         place_raw = `lugar donde ocurrio`, disease = enfermedad, physician = facultativo,
         hisclass_raw = HISCLASS_8_labels, month = `mes defuncion`, day = `dia defuncion`,
         sex_code = `Sexo_difunt  (1_Hombre 6_Mujer)`) %>%
  mutate(
    across(c(age_raw, block, residence, place_raw, disease, physician, hisclass_raw), as.character),
    across(c(hisclass_raw, disease, physician), ~ na_if(.x, "0")),
    age_exact = parse_age(age_raw),
    age = floor(age_exact),
    age_group = cut(age, age_breaks, age_labels, include.lowest = TRUE),
    block = case_when(
      str_detect(block, regex("miseric", TRUE)) ~ "141",
      block == residence & str_detect(residence, regex("sardina", TRUE)) ~ "son sardina",
      block == "0" & str_detect(place_raw, regex("sardina", TRUE)) ~ "son sardina",
      str_detect(residence, regex("arrabal", TRUE)) ~ "arrabal",
      str_detect(residence, regex("rapiña", TRUE)) ~ "son rapiña",
      str_detect(block, regex("inclusa", TRUE)) ~ "139",
      str_detect(block, regex("tonet", TRUE)) ~ "can tonet",
      str_detect(block, regex("real", TRUE)) ~ "secar del real",
      str_detect(block, regex("den gil", TRUE)) ~ "sinia den gil",
      str_detect(block, regex("cuartel2", TRUE)) ~ "cuartel 2",
      str_detect(block, regex("illegible|muelle|calle de la mision", TRUE)) ~ "0",
      TRUE ~ block),
    disease = str_trim(tolower(disease)),
    disease = case_when(
      str_detect(disease, "hericia") ~ "ictericia",
      str_detect(disease, "benanatismo") ~ "reumatismo",
      str_detect(disease, "mepelitis") ~ "mielitis",
      str_detect(disease, "afeccion canamera") ~ "afeccion cancerosa",
      str_detect(disease, "melna") ~ "melena",
      str_detect(disease, "gastr") ~ "gastritis",
      TRUE ~ disease),
    cholera = coalesce(str_detect(disease, "colera|cholera"), FALSE),
    date = as.Date(sprintf("1865-%s-%s", month, day), optional = TRUE),
    day_of_year = as.integer(format(date, "%j")),
    sex = factor(case_when(sex_code == 1 ~ "Male", sex_code == 6 ~ "Female"),
                 levels = c("Male", "Female")),
    place = classify_place(place_raw),
    hisclass = classify_hisclass(hisclass_raw),
    lat = blocks$lat[match(block, blocks$block)],
    lon = blocks$lon[match(block, blocks$block)])

unread <- unique(deaths$age_raw[is.na(deaths$age_exact) & !is.na(deaths$age_raw)])
if (length(unread)) warning("Ages not understood (set to NA): ", paste(unread, collapse = "; "))

# Causes of death -> ICD10h groups
codes <- read_excel(paths$cause_codes)
icd <- read_excel(paths$icd10h)
deaths$icd10h <- codes[[2]][match(deaths$disease, str_trim(tolower(codes[[1]])))]
deaths <- deaths %>%
  left_join(select(icd, ICD10h_oct2020, infantcat), by = c("icd10h" = "ICD10h_oct2020")) %>%
  mutate(cause_group = recode(infantcat, "teething" = "ill-defined and unknown",
                              "other" = "other non infectious"))

# Analysis sample: cholera deaths with a known date and a georeferenced block
cases <- deaths %>%
  filter(cholera, !is.na(lat), !is.na(lon), !is.na(day_of_year)) %>%
  mutate(zone = assign_zone(lon, lat)) %>%
  arrange(day_of_year)

# Block-level counts (blocks with at least one cholera death)
block_counts <- cases %>%
  group_by(block, lon, lat) %>%
  summarise(n_deaths = n(), mean_day = mean(day_of_year), .groups = "drop")
