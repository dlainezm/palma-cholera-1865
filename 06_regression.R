# Poisson regressions with robust (HC0) errors: Table 3 and diagnostics ----------
zone_share <- prop.table(table(blocks$zone))

# Models 1, 2, 5: complete grid age x sex x place x zone (empty cells = 0 deaths)
demo_cells <- population %>%
  crossing(place = factor(place_levels, place_levels), zone = factor(zone_levels, zone_levels)) %>%
  left_join(count(cases, age_group, sex, place, zone, name = "deaths"),
            by = c("age_group", "sex", "place", "zone")) %>%
  mutate(deaths = replace_na(deaths, 0),
         pop = pmax(pop * as.numeric(zone_share[as.character(zone)]) / length(place_levels), 1))

# Models 3, 4, 6: complete grid age x class x place x zone (empty cells = 0 deaths);
# the age-zone population is split evenly across classes and places of death
age_pop <- population %>% group_by(age_group) %>% summarise(pop = sum(pop))
occ_classes <- factor(intersect(hisclass_levels, cases$hisclass), hisclass_levels)
occ_cells <- age_pop %>%
  crossing(hisclass = occ_classes, place = factor(place_levels, place_levels),
           zone = factor(zone_levels, zone_levels)) %>%
  left_join(count(cases, age_group, hisclass, place, zone, name = "deaths"),
            by = c("age_group", "hisclass", "place", "zone")) %>%
  mutate(deaths = replace_na(deaths, 0),
         pop = pmax(pop * as.numeric(zone_share[as.character(zone)]) /
                      (length(occ_classes) * length(place_levels)), 1))

set_references <- function(d) {
  d$age_group <- relevel(factor(d$age_group, age_labels), ref = "10-19")
  if ("hisclass" %in% names(d)) d$hisclass <- relevel(droplevels(d$hisclass), ref = "Farmers and fishermen")
  d
}
demo_cells <- set_references(demo_cells)
occ_cells <- set_references(occ_cells)

formulas <- list(
  deaths ~ sex,
  deaths ~ sex + age_group,
  deaths ~ hisclass,
  deaths ~ hisclass + age_group,
  deaths ~ sex + age_group + place + zone,
  deaths ~ hisclass + age_group + place + zone)
data_for <- list(demo_cells, demo_cells, occ_cells, occ_cells, demo_cells, occ_cells)
models <- map2(formulas, data_for, function(f, d) {
  glm(update(f, . ~ . + offset(log(pop))), family = poisson, data = d)
})

robust_irr <- function(m) {
  x <- coeftest(m, vcov. = vcovHC(m, type = "HC0"))
  data.frame(term = rownames(x), irr = exp(x[, 1]), low = exp(x[, 1] - 1.96 * x[, 2]),
             high = exp(x[, 1] + 1.96 * x[, 2]), p = x[, 4], row.names = NULL)
}
estimates <- lapply(models, robust_irr)

## Table 3 ----
stars <- function(p) c("***", "**", "*", "")[findInterval(p, c(0.001, 0.01, 0.05)) + 1]
block_rows <- function(title, variable, levels, reference, labels = levels) {
  cells <- imap(estimates, function(e, i) {
    used <- any(startsWith(e$term, variable))
    hit <- match(paste0(variable, levels), e$term)
    irr <- if_else(is.na(hit), "—", sprintf("%.2f%s", e$irr[hit], stars(e$p[hit])))
    ci <- if_else(is.na(hit), "—", sprintf("%.2f, %.2f", e$low[hit], e$high[hit]))
    if (!used) irr <- ci <- rep("—", length(levels))
    setNames(data.frame(irr, ci), paste0("Model ", i, c(" IRR", " 95% CI")))
  })
  shown <- ifelse(levels == reference, paste(labels, "(ref)"), labels)
  bind_rows(data.frame(Variable = title), bind_cols(data.frame(Variable = shown), bind_cols(cells)))
}
reference_first <- function(x, ref) c(ref, setdiff(x, ref))
table3 <- bind_rows(
  block_rows("Sex", "sex", c("Male", "Female"), "Male", c("Men", "Women")),
  block_rows("Occupational Category (HISCLASS)", "hisclass",
             reference_first(hisclass_levels, "Farmers and fishermen"), "Farmers and fishermen"),
  block_rows("Age Group", "age_group", reference_first(age_labels, "10-19"), "10-19"),
  block_rows("Place of Death", "place", place_levels, "Home"),
  block_rows("Zone", "zone", zone_levels, "Safe zone",
             c("Safe zone (Canavall)", "Contaminated zone (Canamunt)")))

## Diagnostics: Pearson dispersion and Negative Binomial comparison ----
diagnostics <- map_dfr(seq_along(models), function(i) {
  m <- models[[i]]
  out <- data.frame(model = i, pearson_dispersion = sum(residuals(m, "pearson")^2) / df.residual(m))
  nb_fit <- tryCatch(glm.nb(formula(m), data = data_for[[i]]), error = function(e) NULL)
  if (!is.null(nb_fit)) {
    lr <- max(0, 2 * as.numeric(logLik(nb_fit) - logLik(m)))
    out <- mutate(out, theta = nb_fit$theta, theta_se = nb_fit$SE.theta, lr_chi2 = lr,
                  p_value = pchisq(lr, 1, lower.tail = FALSE))
  }
  out
})

## Sensitivity: population reduced by 10-30% (unrecorded departures) ----
sensitivity <- map_dfr(c(0.1, 0.2, 0.3), function(drop) {
  d <- demo_cells %>%
    group_by(age_group, sex, zone) %>%
    summarise(deaths = sum(deaths), pop = sum(pop) * (1 - drop), .groups = "drop")
  m <- glm(deaths ~ sex + age_group + zone + offset(log(pop)), family = poisson, data = d)
  robust_irr(m) %>% filter(term %in% c("sexFemale", "zoneContaminated zone")) %>%
    mutate(population_reduction = drop)
})
save_table(list(Table3 = table3, Diagnostics = diagnostics, Sensitivity = sensitivity),
           "table3_poisson.xlsx")
