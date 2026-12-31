# Population at risk in 1865 and Figure 5 ----------------------------------------
# Age-sex structure interpolated between the 1860 and 1877 censuses and scaled to
# a 1865 total projected from the 1857, 1860, 1877 and 1887 totals.

read_census <- function(path) {
  x <- read_excel(path, sheet = "Hoja1")
  age <- as.character(x[[1]])                              # columns: age, men, women
  number <- as.numeric(str_extract(age, "\\d+"))
  lower <- case_when(
    str_detect(age, regex("Menys", TRUE)) ~ 0,
    str_detect(age, regex("Més de", TRUE)) ~ number + 1,
    str_detect(age, regex("mesos", TRUE)) ~ number / 12,
    TRUE ~ as.numeric(str_extract(age, "^\\d+")))
  data.frame(band = cut(lower, c(-Inf, seq(9, 79, 10), Inf),
                        c("0-9", age_labels[4:11])),
             Men = x[[2]], Women = x[[3]]) %>%
    filter(!is.na(band)) %>%
    pivot_longer(c(Men, Women), names_to = "sex", values_to = "n") %>%
    group_by(band, sex) %>%
    summarise(n = sum(n, na.rm = TRUE), .groups = "drop")
}

census <- inner_join(read_census(paths$census_1860), read_census(paths$census_1877),
                     by = c("band", "sex"), suffix = c("_1860", "_1877"))
w <- (1865 - 1860) / (1877 - 1860)

interpolate_1865 <- function(loglinear = FALSE) {
  raw <- if (loglinear) exp((1 - w) * log(census$n_1860) + w * log(census$n_1877))
         else census$n_1860 + w * (census$n_1877 - census$n_1860)
  total <- if (loglinear) exp(predict(lm(log(pop) ~ year, CENSUS_TOT), data.frame(year = 1865)))
           else predict(lm(pop ~ year, CENSUS_TOT), data.frame(year = 1865))
  ten_year <- census %>% mutate(n = round(raw * total / sum(raw)), band = as.character(band))
  # 0-9 is split in proportion to the years of age in each group (1, 4 and 5)
  children <- ten_year %>%
    filter(band == "0-9") %>%
    crossing(data.frame(age_group = c("0", "1-4", "5-9"), share = c(0.1, 0.4, 0.5))) %>%
    mutate(n = n * share)
  bind_rows(children, ten_year %>% filter(band != "0-9") %>% mutate(age_group = band)) %>%
    transmute(age_group = factor(age_group, age_labels),
              sex = factor(recode(sex, Men = "Male", Women = "Female"), c("Male", "Female")),
              pop = n)
}
population <- interpolate_1865()

rates <- population %>%
  left_join(count(cases, age_group, sex, name = "cholera_deaths"), by = c("age_group", "sex")) %>%
  left_join(rename(interpolate_1865(loglinear = TRUE), pop_loglinear = pop), by = c("age_group", "sex")) %>%
  mutate(cholera_deaths = replace_na(cholera_deaths, 0),
         rate_1000 = 1000 * cholera_deaths / pop,
         rate_loglinear_1000 = 1000 * cholera_deaths / pop_loglinear)

fig5 <- ggplot(rates, aes(age_group, rate_1000, fill = sex)) +
  geom_col(position = "dodge", colour = "black", linewidth = 0.3) +
  scale_fill_viridis_d(begin = 0.2, end = 0.8, name = "Sex", labels = c("Men", "Women")) +
  scale_y_continuous(labels = comma, expand = expansion(c(0, 0.05))) +
  labs(x = "Age Group", y = "Cholera Mortality Rate (per 1,000 Inhabitants)") +
  theme_paper() + theme(legend.position = c(0.22, 0.78))
save_fig(fig5, "fig5_mortality_rates_age_sex.png", 8, 5.5)

# Robustness check: linear vs log-linear interpolation
rate_diff <- rates$rate_loglinear_1000 - rates$rate_1000
interpolation_check <- data.frame(
  total_linear = sum(rates$pop), total_loglinear = sum(rates$pop_loglinear),
  median_abs_rate_diff = median(abs(rate_diff)), min_diff = min(rate_diff), max_diff = max(rate_diff))
save_table(list(Rates = rates, Interpolation_check = interpolation_check), "population_and_rates.xlsx")
