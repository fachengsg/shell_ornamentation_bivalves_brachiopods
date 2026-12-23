# 01 | Define the study areas
# Run from the project root. Coordinates are WGS84 (longitude, latitude).

output_file <- "outputs/study_areas.rds"
map_file <- "outputs/study_areas_overview.png"
SAVE_OVERVIEW_MAP <- TRUE

packages <- c("sf", if (SAVE_OVERVIEW_MAP) c("ggplot2", "rnaturalearth"))
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) {
  stop("Missing R packages: ", paste(missing, collapse = ", "))
}
if (!sf::sf_use_s2()) {
  stop("Enable spherical geometry with sf::sf_use_s2(TRUE), then rerun 01.")
}

make_region <- function(points, name) {
  stopifnot(is.matrix(points), ncol(points) == 2L, nrow(points) >= 3L)
  ring <- rbind(points, points[1L, , drop = FALSE])
  sf::st_sf(
    Region = name,
    geometry = sf::st_sfc(sf::st_polygon(list(ring)), crs = 4326)
  )
}

# Geographic query boundaries used for the original OBIS downloads.
med_points <- matrix(c(
  -5.6, 35.5, -5.6, 36.2, 3.0, 43.5, 15.0, 46.0,
  36.0, 40.0, 36.0, 30.0, 19.0, 30.0, 3.0, 34.0
), ncol = 2, byrow = TRUE)

atl_n_points <- matrix(c(
  -15.0, 36.0, -5.7, 36.0, -8.5, 42.0, -1.0, 43.0,
  1.5, 46.5, -1.0, 48.5, 5.0, 50.0, 12.0, 58.0,
  12.0, 68.0, -15.0, 68.0
), ncol = 2, byrow = TRUE)

atl_s_points <- matrix(c(
  -30.0, 10.0, -5.7, 10.0, -5.7, 36.0,
  -10.0, 37.0, -30.0, 37.0
), ncol = 2, byrow = TRUE)

med_region <- make_region(med_points, "Mediterranean")
atl_n_original <- make_region(atl_n_points, "Atl-North")
atl_s_region <- make_region(atl_s_points, "Atl-South")

# Exclude the Iceland sector north of 62 N, between 16 W and 10 W.
# Build the notch directly to avoid duplicate vertices from spherical clipping.
iceland_lon <- c(-16, -10)
iceland_min_lat <- 62
iceland_top <- unname(sf::st_bbox(atl_n_original)["ymax"]) + 1
iceland_points <- matrix(c(
  iceland_lon[1], iceland_min_lat,
  iceland_lon[2], iceland_min_lat,
  iceland_lon[2], iceland_top,
  iceland_lon[1], iceland_top
), ncol = 2, byrow = TRUE)
iceland_exclusion <- make_region(iceland_points, "Iceland_exclusion")

# Intersection of 10 W with the original great-circle northern boundary.
top_mid_lon <- mean(atl_n_points[c(9L, 10L), 1L])
top_lat <- atl_n_points[9L, 2L] * pi / 180
top_cut_lat <- atan(
  tan(top_lat) * cos((iceland_lon[2] - top_mid_lon) * pi / 180) /
    cos((atl_n_points[9L, 1L] - top_mid_lon) * pi / 180)
) * 180 / pi

# Use short segments along 62 N to approximate the latitude boundary.
notch_south_edge <- cbind(seq(-10, -15, by = -0.05), iceland_min_lat)
atl_n_revised_points <- rbind(
  atl_n_points[-nrow(atl_n_points), , drop = FALSE],
  c(iceland_lon[2], top_cut_lat),
  notch_south_edge
)
atl_n_region <- make_region(atl_n_revised_points, "Atl-North")

north_area_before <- as.numeric(sf::st_area(atl_n_original))
north_area_after <- as.numeric(sf::st_area(atl_n_region))
removed_km2 <- (north_area_before - north_area_after) / 1e6
if (!is.finite(removed_km2) || removed_km2 <= 0) {
  stop("The Iceland exclusion did not reduce the northern region.")
}

# Check locations inside the excluded sector and on either side of the notch.
probe_points <- sf::st_sfc(
  sf::st_point(c(-12, 65)),
  sf::st_point(c(-14.9, 65)),
  sf::st_point(c(-12, 61.9)),
  sf::st_point(c(-9.9, 65)),
  crs = 4326
)
probe_inside <- lengths(sf::st_intersects(probe_points, atl_n_region)) > 0L
if (!identical(probe_inside, c(FALSE, FALSE, TRUE, TRUE))) {
  stop("Iceland boundary checks failed.")
}

# Give Atl-North priority where the two Atlantic regions overlap.
sf::st_geometry(atl_s_region) <- sf::st_difference(
  sf::st_geometry(atl_s_region), sf::st_geometry(atl_n_region)
)

study_areas <- rbind(med_region, atl_s_region, atl_n_region)
expected_regions <- c("Mediterranean", "Atl-South", "Atl-North")

check_regions <- function(x) {
  if (!inherits(x, "sf") || !"Region" %in% names(x) ||
      !identical(as.character(x$Region), expected_regions) ||
      !isTRUE(sf::st_crs(x) == sf::st_crs(4326))) {
    stop("Unexpected region names, order, or CRS.")
  }
  valid <- sf::st_is_valid(x)
  if (any(sf::st_is_empty(x)) || anyNA(valid) || !all(valid) ||
      !all(as.character(sf::st_geometry_type(x)) %in% c("POLYGON", "MULTIPOLYGON"))) {
    stop("Study regions contain empty, invalid, or non-polygon geometries.")
  }
  areas <- as.numeric(sf::st_area(x))
  if (any(!is.finite(areas) | areas <= 0)) {
    stop("Study regions must have positive finite areas.")
  }

  # Allow up to 1 km2 for small numerical differences at shared edges.
  for (pair in combn(seq_len(nrow(x)), 2L, simplify = FALSE)) {
    shared <- suppressWarnings(sf::st_intersection(
      sf::st_geometry(x[pair[1L], ]), sf::st_geometry(x[pair[2L], ])
    ))
    overlap_m2 <- if (length(shared)) sum(as.numeric(sf::st_area(shared))) else 0
    if (!is.finite(overlap_m2) || overlap_m2 > 1e6) {
      stop("Study regions overlap: ", paste(x$Region[pair], collapse = " / "))
    }
  }
}
check_regions(study_areas)

# Keep the metadata fields used by scripts 02 and 03.
attr(study_areas, "spatial_exclusion") <- list(
  description = "Eastern Iceland sector, north of 62 N, 16 W to 10 W",
  longitude_min = -16,
  longitude_max = -10,
  latitude_min_exclusive = 62,
  removed_from = "Atl-North",
  removed_area_km2 = removed_km2
)

# Scripts 02 and 03 identify the query geometry by its WKT text.
# Keep an existing RDS unchanged if the boundaries still match.
region_wkt <- function(x) {
  x <- sf::st_transform(x, 4326)
  sf::st_as_text(sf::st_geometry(x))
}
if (file.exists(output_file)) {
  existing <- readRDS(output_file)
  check_regions(existing)
  old_exclusion <- attr(existing, "spatial_exclusion")
  new_exclusion <- attr(study_areas, "spatial_exclusion")
  keys <- c("longitude_min", "longitude_max", "latitude_min_exclusive", "removed_from")
  same_exclusion <- is.list(old_exclusion) &&
    identical(old_exclusion[keys], new_exclusion[keys])
  if (!same_exclusion || !identical(region_wkt(existing), region_wkt(study_areas))) {
    stop("Existing study areas differ from the current definitions. ",
         "No file was changed. Check the geometry and OBIS cache before rebuilding.")
  }
  study_areas <- existing
  message("01 | Existing study areas retained: ", output_file)
} else {
  dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)
  saveRDS(study_areas, output_file)
  message("01 | Saved ", output_file)
}

# Optional overview of the query regions, not a map of sampled habitats.
if (SAVE_OVERVIEW_MAP) {
  world <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf")
  region_colors <- c(
    Mediterranean = "#C58B55", `Atl-South` = "#D1BB79", `Atl-North` = "#7895AC"
  )
  p <- ggplot2::ggplot() +
    ggplot2::geom_sf(
      data = study_areas, ggplot2::aes(fill = Region),
      alpha = 0.65, colour = "grey30", linewidth = 0.35
    ) +
    ggplot2::geom_sf(
      data = world, fill = "grey94", colour = "grey75", linewidth = 0.18
    ) +
    ggplot2::geom_sf(
      data = iceland_exclusion, fill = NA, colour = "grey30",
      linetype = "dashed", linewidth = 0.45
    ) +
    ggplot2::coord_sf(xlim = c(-32, 40), ylim = c(8, 72), expand = FALSE) +
    ggplot2::scale_fill_manual(values = region_colors, breaks = expected_regions) +
    ggplot2::labs(
      x = "Longitude", y = "Latitude", fill = NULL,
      caption = "Dashed outline: Iceland exclusion sector (only its overlap with Atl-North is removed)."
    ) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(
      legend.position = "bottom",
      panel.grid.major = ggplot2::element_line(colour = "grey90", linewidth = 0.2),
      plot.caption = ggplot2::element_text(hjust = 0, size = 8)
    )
  dir.create(dirname(map_file), recursive = TRUE, showWarnings = FALSE)
  ggplot2::ggsave(map_file, plot = p, width = 10, height = 7, dpi = 350, bg = "white")
  message("01 | Overview map: ", map_file)
}

message("01 | Regions: ", paste(study_areas$Region, collapse = ", "))
message(sprintf("01 | Iceland exclusion: %.1f km2 removed from Atl-North", removed_km2))
message("01 | Geometry checks passed.")
