# Distance and elevation contrasts, KDE critical points, Figures 3, 6 and 8 ------

to_sf <- function(df) st_as_sf(df, coords = c("lon", "lat"), crs = 4326)
nearest_water_m <- function(df) {
  d <- st_distance(st_transform(to_sf(df), CRS_UTM), st_transform(to_sf(water), CRS_UTM))
  apply(unclass(d), 1, min)
}

## Elevation model ----
if (!file.exists(paths$dem)) {
  if (!requireNamespace("elevatr", quietly = TRUE)) stop("Install 'elevatr' or provide ", paths$dem)
  dem_download <- elevatr::get_elev_raster(to_sf(blocks), z = 14, src = "aws")
  writeRaster(rast(dem_download), paths$dem)
}
dem <- rast(paths$dem)
elevation <- function(df) {
  z <- terra::extract(dem, vect(to_sf(df)))[[2]]
  z[!is.na(z)]
}

## Figure 6: cholera deaths vs city-block centroids ----
samples <- list(
  "Distance to nearest water source (m)" = list(nearest_water_m(cases), nearest_water_m(blocks)),
  "Elevation (m)" = list(elevation(cases), elevation(blocks)))
distance_elevation <- imap_dfr(samples, function(s, metric) {
  test <- t.test(s[[1]], s[[2]])
  data.frame(metric = metric, mean_deaths = mean(s[[1]]), mean_blocks = mean(s[[2]]),
             t = unname(test$statistic), p_value = test$p.value, cohens_d = cohens_d(s[[1]], s[[2]]))
})
# Women vs men: distance to nearest water source (Welch test)
dist_cases <- samples[[1]][[1]]
sex_test <- t.test(dist_cases[which(cases$sex == "Female")], dist_cases[which(cases$sex == "Male")])
save_table(list(Deaths_vs_blocks = distance_elevation,
                Women_vs_men = data.frame(mean_women = sex_test$estimate[1], mean_men = sex_test$estimate[2],
                                          t = sex_test$statistic, df = sex_test$parameter,
                                          p_value = sex_test$p.value)),
           "distance_elevation_tests.xlsx")

density_panel <- function(s, xlab) {
  cols <- c("Deaths" = "#c0392b", "City Blocks" = "#2980b9")
  d <- data.frame(value = c(s[[1]], s[[2]]), group = rep(names(cols), lengths(s)))
  ggplot(d, aes(value, colour = group)) +
    geom_density(linewidth = 1) +
    geom_vline(xintercept = vapply(s, mean, 0), colour = cols, linetype = "dashed", linewidth = 0.8) +
    scale_colour_manual(values = cols, name = "Distribution") +
    labs(x = xlab, y = "Density") + theme_paper()
}
fig6 <- (density_panel(samples[[1]], "Projected Distance to Nearest Water Source (m)") +
           coord_cartesian(xlim = c(0, quantile(samples[[1]][[2]], 0.99))) |
           density_panel(samples[[2]], "Elevation (m)")) +
  plot_layout(guides = "collect") + plot_annotation(tag_levels = "A") &
  theme(legend.position = "bottom")
save_fig(fig6, "fig6_distance_elevation.png", 10, 4.8)

## KDE critical points and bandwidth sensitivity ----
peak <- cases %>% filter(day_of_year %in% PEAK_DAYS)
safe_blocks <- blocks %>% filter(!block %in% block_counts$block)

densest_point <- function(df, h) {
  k <- kde2d(df$lon, df$lat, h = c(h, h), n = 150)
  i <- which(k$z == max(k$z), arr.ind = TRUE)[1, ]
  data.frame(lon = k$x[i[1]], lat = k$y[i[2]])
}
critical_for_bandwidth <- function(h) {
  primary <- densest_point(peak, h)
  # Secondary focus: densest point among deaths more than 300 m from the primary one
  far <- peak[distHaversine(cbind(primary$lon, primary$lat), cbind(peak$lon, peak$lat)) > 300, ]
  bind_rows(`Primary epicentre` = primary,
            `Secondary epicentre` = densest_point(far, h),
            `Safe-zone epicentre` = densest_point(safe_blocks, h), .id = "point")
}
multipliers <- c(0.75, 1, 1.35)
bandwidths <- bandwidth.nrd(peak$lon) * multipliers
kde_sensitivity <- map_dfr(seq_along(multipliers), function(i) {
  critical_for_bandwidth(bandwidths[i]) %>%
    mutate(multiplier = multipliers[i], bandwidth_deg = bandwidths[i],
           bandwidth_m = bandwidths[i] * 111320 * cos(mean(peak$lat) * pi / 180))
})

critical <- bind_rows(
  data.frame(point = "Index case", lon = cases$lon[1], lat = cases$lat[1]),
  kde_sensitivity %>% filter(multiplier == 1) %>% select(point, lon, lat))
nearest <- map_int(seq_len(nrow(critical)), function(i) {
  which.min(distHaversine(cbind(critical$lon[i], critical$lat[i]), cbind(water$lon, water$lat)))
})
critical <- critical %>%
  mutate(source_name = water$name[nearest], source_lon = water$lon[nearest], source_lat = water$lat[nearest])
save_table(list(Critical_points = critical, Bandwidth_sensitivity = kde_sensitivity), "kde_critical_points.xlsx")

## Base map ----
pad <- function(x) range(x) + c(-0.05, 0.05) * diff(range(x))
map_x <- pad(blocks$lon)
map_y <- pad(blocks$lat)

basemap_layer <- function(path, alpha = 1) {
  r <- rast(path)
  if (crs(r) == "") {                          # no embedded CRS: fit to the map window
    ext(r) <- ext(map_x[1], map_x[2], map_y[1], map_y[2])
    crs(r) <- "EPSG:4326"
  } else r <- project(r, "EPSG:4326")
  r <- crop(r, ext(map_x[1], map_x[2], map_y[1], map_y[2]))
  if (ncell(r) > 600000) r <- aggregate(r, max(1, floor(sqrt(ncell(r) / 400000))), "mean", na.rm = TRUE)
  v <- values(r)
  v <- v[, if (ncol(v) >= 3) 1:3 else c(1, 1, 1)]
  v <- v / if (max(v, na.rm = TRUE) > 255) 65535 else if (max(v, na.rm = TRUE) > 1) 255 else 1
  hex <- rep(NA_character_, nrow(v))
  ok <- complete.cases(v)
  hex[ok] <- rgb(v[ok, 1], v[ok, 2], v[ok, 3])
  if (alpha < 1) hex[ok] <- adjustcolor(hex[ok], alpha.f = alpha)
  annotation_raster(as.raster(matrix(hex, nrow(r), byrow = TRUE)), xmin(r), xmax(r), ymin(r), ymax(r))
}
map_coords <- coord_quickmap(xlim = map_x, ylim = map_y, expand = FALSE)

## Figure 3: critical points and their nearest water sources ----
fig3 <- ggplot(critical) +
  basemap_layer(paths$basemap, alpha = 0.95) +
  geom_segment(aes(lon, lat, xend = source_lon, yend = source_lat), linetype = "dashed", linewidth = 0.85) +
  geom_point(aes(lon, lat, shape = point), colour = "#7f0000", fill = "#e31a1c", size = 4, stroke = 1.1) +
  geom_label_repel(data = distinct(critical, source_name, source_lon, source_lat),
                   aes(source_lon, source_lat, label = source_name),
                   family = "serif", fontface = "bold", size = 3.4, box.padding = 0.75,
                   point.padding = 0.55, force = 2.2, force_pull = 0.4,
                   min.segment.length = 0, max.overlaps = Inf, seed = 1865) +
  scale_shape_manual(values = c("Index case" = 21, "Primary epicentre" = 23,
                                "Secondary epicentre" = 22, "Safe-zone epicentre" = 24),
                     name = "Critical Point") +
  map_coords + labs(x = "Longitude", y = "Latitude") +
  theme_paper() + theme(legend.position = "bottom")
save_fig(fig3, "fig3_critical_points.png", 9.5, 7.5)

## Figure 8: density of deaths and of blocks without deaths ----
kde_surface <- function(df, panel) {
  k <- kde2d(df$lon, df$lat, n = 200, lims = c(range(blocks$lon), range(blocks$lat)))
  expand.grid(lon = k$x, lat = k$y) %>% mutate(density = as.vector(k$z), panel = panel)
}
surfaces <- bind_rows(kde_surface(cases, "Areas WITH mortality"),
                      kde_surface(safe_blocks, "Areas WITHOUT mortality (safe)"))
contours <- as.data.frame(crop(dem, ext(map_x[1], map_x[2], map_y[1], map_y[2])), xy = TRUE)
names(contours)[3] <- "z"

fig8 <- ggplot() +
  basemap_layer(paths$basemap) +
  geom_raster(data = surfaces, aes(lon, lat, fill = density), interpolate = TRUE, alpha = 0.58) +
  geom_contour(data = contours, aes(x, y, z = z), colour = "white", alpha = 0.55, linewidth = 0.35, bins = 8) +
  facet_wrap(~panel) +
  scale_fill_viridis_c(option = "inferno", name = "Density", breaks = breaks_pretty(4),
                       guide = guide_colorbar(barwidth = unit(7.5, "cm"), barheight = unit(0.45, "cm"))) +
  map_coords + labs(x = "Longitude", y = "Latitude") +
  theme_paper() + theme(legend.position = "bottom")
save_fig(fig8, "fig8_kernel_density.png", 10.5, 5.5)
