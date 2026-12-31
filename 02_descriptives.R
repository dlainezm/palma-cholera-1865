# Table 1, Figures 1 and 4, and descriptive statistics quoted in the text --------

## Table 1 ----
n_all <- nrow(deaths)
count_rows <- function(x, variable) {
  as.data.frame(table(Category = x, useNA = "ifany"), responseName = "N") %>%
    mutate(Variable = variable, Category = as.character(Category), Percent = round(100 * N / n_all, 2))
}
summary_row <- function(x, variable, fmt = function(v) sprintf("%.1f", v)) {
  v <- as.numeric(x[!is.na(x)])
  data.frame(Variable = variable, N = length(v), Percent = round(100 * length(v) / n_all, 2),
             Mean = fmt(mean(v)), SD = sprintf("%.2f", sd(v)),
             P25 = fmt(quantile(v, 0.25)), P75 = fmt(quantile(v, 0.75)),
             Min = fmt(min(v)), Max = fmt(max(v)))
}
as_day <- function(v) format(as.Date(round(v), origin = "1970-01-01"), "%d %b")
table1 <- bind_rows(
  data.frame(Variable = "Total", N = n_all, Percent = 100),
  summary_row(deaths$date, "Date", as_day),
  summary_row(deaths$age_exact, "Age"),
  count_rows(factor(if_else(deaths$cholera, "Cholera", "Other")), "Cause of death"),
  count_rows(deaths$hisclass, "Occupation (HISCLASS)"),
  count_rows(deaths$sex, "Sex"),
  count_rows(deaths$cause_group, "Death categories"),
  count_rows(deaths$place, "Place of death")) %>%
  relocate(Variable, Category)
save_table(list(Table1 = table1), "table1_descriptives.xlsx")

## Figure 1: daily deaths, all causes ----
month_axis <- scale_x_date(date_breaks = "1 month", expand = c(0, 0),
                           labels = label_date("%b", locale = "en"))
daily <- deaths %>%
  filter(!is.na(day_of_year)) %>%
  count(day_of_year, name = "deaths") %>%
  complete(day_of_year = full_seq(day_of_year, 1), fill = list(deaths = 0)) %>%
  mutate(date = as.Date(day_of_year, origin = "1864-12-31"))
fig1 <- ggplot(daily, aes(date, deaths)) +
  geom_col(fill = viridis(1, begin = 0.48, end = 0.48), colour = "black", linewidth = 0.25, width = 0.9) +
  month_axis + scale_y_continuous(expand = expansion(c(0, 0.05))) +
  labs(x = "Month", y = "Number of Deaths") + theme_paper()
save_fig(fig1, "fig1_daily_deaths.png", 8, 5)

## Figure 4: density over time by cause group and selected causes ----
groups <- deaths %>% filter(!is.na(date), !is.na(cause_group))
causes <- deaths %>%
  filter(!is.na(date), !is.na(disease)) %>%
  mutate(cause = case_when(
    str_detect(disease, "colera|cholera") ~ "Cholera",
    str_detect(disease, "diarr") ~ "Diarrhoea",
    str_detect(disease, "disenter|dysenter") ~ "Dysentery",
    str_detect(disease, "gastr") ~ "Gastric disease",
    str_detect(disease, "digest|enter|colico|bilios|hep") ~ "Other digestive disease")) %>%
  filter(!is.na(cause))

# Cholera shares the bandwidth of the water-food borne group; other causes are smoothed more
bw_water <- bw.nrd0(as.numeric(groups$date[groups$cause_group == "water-food borne"])) * 1.5
span <- range(as.numeric(groups$date))
cause_lines <- causes %>%
  group_by(cause) %>%
  filter(n() >= 3) %>%
  group_modify(~ {
    x <- as.numeric(.x$date)
    k <- density(x, bw = if (.y$cause == "Cholera") bw_water else bw.nrd0(x) * 3.5,
                 from = span[1], to = span[2], n = 512)
    data.frame(date = as.Date(k$x, origin = "1970-01-01"), density = k$y)
  }) %>%
  ungroup()

group_cols <- setNames(viridis(n_distinct(groups$cause_group), begin = 0.05, end = 0.95),
                       sort(unique(groups$cause_group)))
cause_cols <- c("Cholera" = "#1b1b1b", "Diarrhoea" = "#2b5c8f", "Dysentery" = "#008080",
                "Gastric disease" = "#2e8b57", "Other digestive disease" = "#b5a600")
shown <- intersect(names(cause_cols), cause_lines$cause)
fig4 <- ggplot() +
  geom_density(data = groups, aes(date, fill = cause_group, colour = cause_group),
               alpha = 0.30, adjust = 1.5, linewidth = 0.75) +
  geom_line(data = cause_lines, aes(date, density, linetype = cause, colour = cause), linewidth = 0.95) +
  scale_fill_manual(values = group_cols, name = "Cause Group (ICD10h)") +
  scale_colour_manual(values = c(group_cols, cause_cols), guide = "none") +
  scale_linetype_manual(values = setNames(rep("dotted", length(shown)), shown),
                        breaks = shown, name = "Specific Causes") +
  guides(fill = guide_legend(order = 1, override.aes = list(linetype = "blank")),
         linetype = guide_legend(order = 2,
                                 override.aes = list(colour = unname(cause_cols[shown]), linewidth = 1.1))) +
  month_axis + scale_y_continuous(expand = expansion(c(0, 0.05))) +
  labs(x = "Month (1865)", y = "Density") + theme_paper()
save_fig(fig4, "fig4_causes_over_time.png", 9.5, 5.5)

## Statistics quoted in the text ----
monthly <- deaths %>%
  filter(!is.na(date)) %>%
  group_by(month = format(date, "%m")) %>%
  summarise(deaths = n(), cholera_deaths = sum(cholera), cholera_pct = 100 * mean(cholera))

attended <- !str_squish(str_to_lower(deaths$physician)) %in% c(NA, "", "sin medico", "no consta", "no")
no_data <- deaths %>% filter(hisclass == "No data")
text_stats <- data.frame(
  statistic = c("Women among all deaths (%)", "Women among cholera deaths (%)",
                "Cholera deaths with a named physician (%)", "Deaths at home, known place (%)",
                "Women within 'No data' (%)", "Boys under 13 within 'No data' (%)"),
  value = c(100 * mean(deaths$sex == "Female", na.rm = TRUE),
            100 * mean(deaths$sex[deaths$cholera] == "Female", na.rm = TRUE),
            100 * mean(attended[deaths$cholera]),
            100 * sum(deaths$place == "Home") / sum(deaths$place != "Unspecified"),
            100 * mean(coalesce(no_data$sex == "Female", FALSE)),
            100 * mean(coalesce(no_data$sex == "Male" & no_data$age_exact < 13, FALSE))))
save_table(list(Monthly = monthly, Text = text_stats), "descriptive_statistics.xlsx")
