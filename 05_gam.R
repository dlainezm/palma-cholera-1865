# Block-level GAMs: Table 2 and Figure 7 -----------------------------------------
norm_name <- function(x) str_squish(tolower(iconv(x, "UTF-8", "ASCII//TRANSLIT")))
study <- norm_name(critical$source_name)

# Keep the four study sources first; add others only if >= PRUNE_M from all retained
water_utm <- st_transform(to_sf(water), CRS_UTM)
is_study <- norm_name(water$name) %in% study
keep <- which(is_study)[!duplicated(norm_name(water$name[is_study]))]
for (i in which(!is_study)) {
  if (all(as.numeric(st_distance(water_utm[i, ], water_utm[keep, ])) >= PRUNE_M)) keep <- c(keep, i)
}
keep <- sort(keep)
sources <- water$name[keep]
focal <- which(norm_name(sources) %in% study)

terms <- paste0("dist_", seq_along(keep))
gam_data <- block_counts
gam_data[terms] <- as.data.frame(unclass(st_distance(st_transform(to_sf(block_counts), CRS_UTM),
                                                     water_utm[keep, ])))
fit_gam <- function(dist_terms, extra = NULL) {
  f <- reformulate(c(sprintf("s(%s)", dist_terms), "s(mean_day)", extra), "n_deaths")
  gam(f, data = gam_data, family = nb(), method = "REML")
}
separate <- setNames(lapply(terms, fit_gam), sources)
joint <- fit_gam(terms)

neighbours <- nb2listw(knn2nb(knearneigh(as.matrix(block_counts[, c("lon", "lat")]), k = 4)), style = "W")
moran <- function(m) moran.test(residuals(m, type = "pearson"), neighbours)

smooth_table <- function(m, rows, labels) {
  s <- summary(m)
  data.frame(Source = labels, edf = s$s.table[rows, "edf"], Ref_df = s$s.table[rows, "Ref.df"],
             Chi_sq = s$s.table[rows, "Chi.sq"], p = s$s.table[rows, "p-value"],
             Dev_expl = s$dev.expl, Adj_R2 = s$r.sq, AIC = AIC(m), row.names = NULL)
}
separate_all <- imap_dfr(separate, function(m, name) {
  test <- moran(m)
  smooth_table(m, 1, name) %>% mutate(Moran_I = unname(test$estimate[1]), Moran_p = test$p.value)
})
joint_all <- smooth_table(joint, seq_len(length(terms) + 1), c(sources, "Time (mean day of death)"))

# Quadratic OLS comparison for the four study sources
ols <- map_dfr(focal, function(i) {
  data <- block_counts
  data$d <- distHaversine(cbind(data$lon, data$lat), cbind(water$lon[keep[i]], water$lat[keep[i]]))
  fit <- lm(n_deaths ~ poly(d, 2, raw = TRUE) + mean_day, data)
  data.frame(Source = sources[i], OLS_quad_adj_R2 = summary(fit)$adj.r.squared)
})

## Table 2 ----
joint_test <- moran(joint)
table2 <- bind_rows(
  separate_all[focal, ] %>% left_join(ols, by = "Source") %>% mutate(Specification = "Separate GAMs"),
  joint_all[c(focal, length(terms) + 1), ] %>%
    mutate(Specification = "Joint GAM", Moran_I = unname(joint_test$estimate[1])),
  # Means are taken over the separate models of ALL retained sources
  data.frame(Specification = "Model comparison",
             Source = sprintf("Separate GAMs (mean of all %d sources)", nrow(separate_all)),
             Dev_expl = mean(separate_all$Dev_expl), Adj_R2 = mean(separate_all$Adj_R2),
             AIC = mean(separate_all$AIC)),
  data.frame(Specification = "Model comparison", Source = "Joint GAM",
             Dev_expl = joint_all$Dev_expl[1], Adj_R2 = joint_all$Adj_R2[1], AIC = joint_all$AIC[1])) %>%
  relocate(Specification)

# Sensitivity: add a two-dimensional smooth of block coordinates
spatial_models <- c(setNames(lapply(terms[focal], fit_gam, extra = "s(lon, lat)"), sources[focal]),
                    list(`Joint GAM` = fit_gam(terms, extra = "s(lon, lat)")))
spatial_check <- imap_dfr(spatial_models, function(m, name) {
  st <- summary(m)$s.table
  data.frame(Model = name, Term = rownames(st), edf = st[, "edf"], p = st[, "p-value"],
             AIC = AIC(m), Moran_I = unname(moran(m)$estimate[1]), row.names = NULL)
})
save_table(list(Table2 = table2, All_separate = separate_all, All_joint = joint_all,
                Retained_sources = data.frame(Source = sources), Spatial_sensitivity = spatial_check),
           "table2_gam.xlsx")

## Figure 7: partial effects, separate vs joint ----
partial_effect <- function(m, term, source, specification) {
  grid <- m$model[rep(1, 100), , drop = FALSE]
  grid[[term]] <- seq(min(m$model[[term]]), max(m$model[[term]]), length.out = 100)
  # "iterms": standard errors include the uncertainty of the model mean
  p <- predict(m, grid, type = "iterms", se.fit = TRUE)
  j <- match(sprintf("s(%s)", term), colnames(p$fit))
  data.frame(source, specification, distance = grid[[term]], effect = p$fit[, j], se = p$se.fit[, j])
}
curves <- map_dfr(focal, function(i) bind_rows(
  partial_effect(separate[[sources[i]]], terms[i], sources[i], "Separate"),
  partial_effect(joint, terms[i], sources[i], "Joint")))
spec_cols <- c(Separate = "#0072B2", Joint = "#D55E00")
fig7 <- ggplot(curves, aes(distance, effect, colour = specification, fill = specification)) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey50") +
  geom_line(linewidth = 0.95) +
  geom_ribbon(aes(ymin = effect - 1.96 * se, ymax = effect + 1.96 * se), alpha = 0.16, colour = NA) +
  facet_wrap(~source, ncol = 2) +
  scale_colour_manual(values = spec_cols, aesthetics = c("colour", "fill"), name = "Specification") +
  labs(x = "Distance to Water Source (m)", y = "Partial Effect on Log-Mortality") +
  theme_paper() + theme(legend.position = "bottom")
save_fig(fig7, "fig7_gam_partial_effects.png", 9.5, 7.5)
