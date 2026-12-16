# ==============================================================
# MAGDES | Study area and sampling sites
# Figure for the manuscript: Czech Republic + six city panels
# ==============================================================
# Data: environmental.data(4).xlsx, sheet "Analýza P1"
# Site_type: 0 = informal green space; 1 = reference park.
# All 36 surveyed sites are shown, including Vítkovice Steel.
# This script makes maps, not new ecological/statistical analyses.
#
# Run the whole script in RStudio. Internet access is needed for
# first-time package installation and optional OpenStreetMap roads.
# ==============================================================

# ---- 1. Settings ------------------------------------------------

input_file <- "environmental.data(4).xlsx"
sheet_name <- "Analýza P1"
use_osm <- TRUE          # FALSE = maps without street background
require_all_osm <- TRUE  # TRUE: do not export incomplete road backgrounds
overpass_urls <- c(
  "https://overpass.private.coffee/api/interpreter",
  "https://overpass-api.de/api/interpreter"
)
osm_wait_seconds <- 6    # Pause before each new download
show_site_names <- FALSE # TRUE = label individual site names

# If the workbook is not in the current working directory, select it.
if (!file.exists(input_file)) {
  if (!interactive()) stop("Set input_file to the path of the Excel workbook.")
  input_file <- file.choose()
}
input_file <- normalizePath(input_file, winslash = "/", mustWork = TRUE)
output_dir <- file.path(dirname(input_file), "MAGDES_maps")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
cache_dir <- file.path(output_dir, "osm_cache")
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 2. Packages ------------------------------------------------

required <- c(
  "readxl", "sf", "ggplot2", "dplyr", "patchwork",
  "rnaturalearth", "rnaturalearthdata", "ggrepel", "ggspatial"
)
missing_packages <- setdiff(required, rownames(installed.packages()))
if (length(missing_packages)) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
}
if (use_osm && !requireNamespace("osmdata", quietly = TRUE)) {
  try(install.packages("osmdata", repos = "https://cloud.r-project.org"),
      silent = TRUE)
}
if (use_osm && !requireNamespace("osmdata", quietly = TRUE)) {
  if (require_all_osm) stop("Package osmdata is unavailable. Install it or set use_osm <- FALSE.")
  warning("osmdata is unavailable. Drawing the city panels without roads.")
  use_osm <- FALSE
}

library(sf)
library(ggplot2)
library(dplyr)
library(patchwork)

# ---- 3. Read and verify data -------------------------------------

sheets <- readxl::excel_sheets(input_file)
if (!sheet_name %in% sheets) {
  stop("Sheet not found: ", sheet_name, ". Available: ",
       paste(sheets, collapse = ", "))
}
raw <- readxl::read_excel(input_file, sheet = sheet_name)
needed <- c("City", "Site_name", "Latitude", "Longitude", "Site_type")
if (!all(needed %in% names(raw))) {
  stop("Missing columns: ", paste(setdiff(needed, names(raw)), collapse = ", "))
}

# The Excel workbook may contain coordinates stored as text.
to_number <- function(x) {
  suppressWarnings(as.numeric(sub(",", ".", trimws(as.character(x)), fixed = TRUE)))
}

sites <- raw |>
  select(all_of(needed)) |>
  filter(!is.na(City), !is.na(Site_name)) |>
  mutate(
    City = trimws(gsub("_", " ", as.character(City), fixed = TRUE)),
    Site_name = trimws(gsub("_", " ", as.character(Site_name), fixed = TRUE)),
    Latitude = to_number(Latitude),
    Longitude = to_number(Longitude),
    Site_type = trimws(as.character(Site_type))
  )

if (anyNA(sites$Latitude) || anyNA(sites$Longitude)) {
  stop("One or more sites have missing or invalid coordinates.")
}
if (any(sites$Longitude < 12 | sites$Longitude > 19 |
        sites$Latitude < 48 | sites$Latitude > 52)) {
  stop("Coordinates outside the expected Czech Republic range. Check Excel.")
}
if (!all(sites$Site_type %in% c("0", "1"))) {
  stop("Unexpected Site_type values. Expected 0 = IGS and 1 = reference park.")
}
if (anyDuplicated(sites[c("City", "Site_name")])) {
  stop("Duplicate city/site identifiers found.")
}

city_order <- c("Brno", "Ostrava", "Žďár nad Sázavou",
                "České Budějovice", "Plzeň", "Hodonín")
if (!setequal(unique(sites$City), city_order)) {
  stop("Expected cities not found. City names in Excel: ",
       paste(unique(sites$City), collapse = ", "))
}
if (nrow(sites) != 36L ||
    any(table(factor(sites$City, levels = city_order)) != 6L)) {
  stop("Expected 36 sites and six sites per city.")
}
design_check <- table(factor(sites$City, levels = city_order),
                      factor(sites$Site_type, levels = c("0", "1")))
if (any(design_check[, "0"] != 5L) || any(design_check[, "1"] != 1L)) {
  stop("Expected five IGS and one reference park per city.")
}

site_levels <- c("Overlooked greenery", "Managed park")
sites <- sites |>
  mutate(
    Site_group = factor(if_else(Site_type == "0", site_levels[1], site_levels[2]),
                        levels = site_levels),
    City = factor(City, levels = city_order)
  )
print(design_check)

# WGS84 input; national projected CRS in metres for the maps.
map_crs <- 5514 # S-JTSK / Krovak East North
sites_sf <- st_as_sf(sites, coords = c("Longitude", "Latitude"),
                     crs = 4326, remove = FALSE) |>
  st_transform(map_crs)

# ---- 4. General graphical style ---------------------------------

site_colors <- setNames(c("#2F8065", "#D3953C"), site_levels)
site_shapes <- setNames(c(21, 22), site_levels) # circle / square

map_theme <- theme_void(base_size = 10) +
  theme(
    plot.title = element_text(face = "bold", size = 10, hjust = 0),
    plot.margin = margin(4, 4, 4, 4),
    panel.background = element_rect(fill = "#F5F5F2", colour = NA),
    panel.border = element_rect(fill = NA, colour = "#777777", linewidth = 0.35),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 9),
    plot.caption = element_text(size = 7, hjust = 0)
  )

# ---- 5. Czech Republic overview --------------------------------

# Medium-resolution Natural Earth polygons are sufficient for the
# national overview, not for individual city boundaries.
world <- rnaturalearth::ne_countries(scale = 50, returnclass = "sf")
if (!"adm0_a3" %in% names(world)) {
  stop("Natural Earth country identifier adm0_a3 was not found.")
}
central_europe <- world[world$adm0_a3 %in% c("CZE", "DEU", "POL", "AUT", "SVK"), ]
cz <- central_europe[central_europe$adm0_a3 == "CZE", ]
if (nrow(cz) == 0L) stop("Czech Republic not found in Natural Earth.")
central_europe <- st_transform(central_europe, map_crs)
cz <- st_transform(cz, map_crs)

# City markers show the centre of each city's six surveyed sites.
# They are NOT official administrative/geographic city centroids.
xy <- st_coordinates(sites_sf)
city_markers <- st_drop_geometry(sites_sf) |>
  mutate(x = xy[, 1], y = xy[, 2]) |>
  group_by(City) |>
  summarise(x = mean(x), y = mean(y), .groups = "drop")

cz_box <- st_bbox(cz)
pad_national <- 20000 # 20 km
overview_x <- c(unname(cz_box["xmin"]) - pad_national,
                unname(cz_box["xmax"]) + pad_national)
overview_y <- c(unname(cz_box["ymin"]) - pad_national,
                unname(cz_box["ymax"]) + pad_national)

overview <- ggplot() +
  geom_sf(data = central_europe, fill = "#E7E7E2", colour = "#B7B7B0",
          linewidth = 0.3) +
  geom_sf(data = cz, fill = "#FFFFFF", colour = "#454545", linewidth = 0.5) +
  geom_point(data = city_markers, aes(x, y), size = 2.5, colour = "#252525") +
  ggrepel::geom_text_repel(
    data = city_markers,
    aes(x, y, label = City),
    size = 3.5,
    seed = 25,
    max.overlaps = Inf,
    colour = "#202020",
    box.padding = 0.30,
    point.padding = 0.25,
    min.segment.length = 0,
    segment.colour = "#777777",
    segment.size = 0.3,
    nudge_y = ifelse(city_markers$City == "Hodonín", 25000, 0)
  ) +
  ggspatial::annotation_scale(location = "bl", unit_category = "metric",
                             width_hint = 0.20, text_cex = 0.75) +
  ggspatial::annotation_north_arrow(
    location = "tr", which_north = "true",
    height = grid::unit(0.65, "cm"), width = grid::unit(0.65, "cm"),
    style = ggspatial::north_arrow_minimal()
  ) +
  coord_sf(crs = map_crs, xlim = overview_x, ylim = overview_y,
           datum = NA, expand = FALSE) +
  labs(title = "Czech Republic") +
  map_theme

# ---- 6. Optional local background: OpenStreetMap road lines ------

# Fetch road vectors for each local map once and cache them.
# No map tile service, login or API key is required.
# If Overpass is unavailable, the map still shows the sites and scale.
# Roads are contextual and are not an environmental predictor.

get_roads <- function(city, xlim, ylim) {
  if (!use_osm) return(NULL)
  box <- st_bbox(c(xmin = xlim[1], ymin = ylim[1],
                   xmax = xlim[2], ymax = ylim[2]), crs = st_crs(map_crs))
  wgs84 <- st_bbox(st_transform(st_as_sfc(box), 4326))
  bbox <- unname(wgs84[c("xmin", "ymin", "xmax", "ymax")])
  key <- paste(format(round(bbox, 5), scientific = FALSE), collapse = "_")
  city_key <- match(city, city_order)
  cache_file <- file.path(cache_dir, paste0("city_", city_key, "_", key, ".rds"))
  if (file.exists(cache_file)) {
    cached <- tryCatch(readRDS(cache_file), error = function(e) NULL)
    if (inherits(cached, "sf") && nrow(cached) > 0L) {
      message("Using cached road data for ", city, " (", nrow(cached), " features).")
      return(cached)
    }
  }
  # Try the alternative server first; retry on the second server
  # if the first fails or returns no road lines. Cache only success.
  last_error <- "No road lines returned"
  for (url in overpass_urls) {
    Sys.sleep(osm_wait_seconds)
    message("Downloading road context for ", city, " from ", url, " ...")
    roads <- tryCatch({
      current_url <- sub("/$", "", osmdata::get_overpass_url())
      if (!identical(current_url, sub("/$", "", url))) {
        osmdata::set_overpass_url(url)
      }
      query <- osmdata::opq(bbox = bbox, timeout = 90) |>
        osmdata::add_osm_feature(
          key = "highway",
          value = "^(motorway|trunk|primary|secondary|tertiary|residential|unclassified)$",
          value_exact = FALSE
        )
      result <- osmdata::osmdata_sf(query, quiet = FALSE)$osm_lines
      if (is.null(result) || nrow(result) == 0L) {
        stop("The server returned no road lines.")
      }
      result <- st_transform(result, map_crs)
      result <- result[, intersect(c("highway", "geometry"), names(result)), drop = FALSE]
      result
    }, error = function(e) {
      last_error <<- conditionMessage(e)
      message("  Failed: ", last_error)
      NULL
    })
    if (!is.null(roads) && nrow(roads) > 0L) {
      saveRDS(roads, cache_file)
      message("  Success: ", nrow(roads), " road features cached for ", city)
      return(roads)
    }
  }
  warning("OSM unavailable for ", city, " after both servers: ", last_error,
          immediate. = TRUE)
  NULL
}

# ---- 7. Make one detailed panel per city -------------------------

osm_downloaded <- new.env(parent = emptyenv())

city_panel <- function(city) {
  city_sites <- sites_sf[as.character(sites_sf$City) == city, ]
  bb <- st_bbox(city_sites)

  # Local extent: adaptive padding and a minimum 2.5 km dimension.
  # Each panel has its own scale, so include a scale bar in each.
  dx <- unname(bb["xmax"] - bb["xmin"])
  dy <- unname(bb["ymax"] - bb["ymin"])
  pad <- max(350, 0.16 * max(dx, dy))
  cx <- unname((bb["xmin"] + bb["xmax"]) / 2)
  cy <- unname((bb["ymin"] + bb["ymax"]) / 2)
  half <- max(1250, max(dx, dy) / 2 + pad)
  xlim <- c(cx - half, cx + half)
  ylim <- c(cy - half, cy + half)

  roads <- get_roads(city, xlim, ylim)
  assign(city, !is.null(roads) && nrow(roads) > 0L, envir = osm_downloaded)
  p <- ggplot()
  if (!is.null(roads) && nrow(roads) > 0) {
    p <- p + geom_sf(data = roads, colour = "#C4C9C8", linewidth = 0.23,
                     inherit.aes = FALSE, show.legend = FALSE)
  }

  p <- p +
    geom_sf(data = city_sites, aes(shape = Site_group, fill = Site_group),
            colour = "#252525", size = 3.2, stroke = 0.45) +
    scale_shape_manual(values = site_shapes, drop = FALSE) +
    scale_fill_manual(values = site_colors, drop = FALSE) +
    ggspatial::annotation_scale(location = "bl", unit_category = "metric",
                               width_hint = 0.28, text_cex = 0.66,
                               height = grid::unit(0.10, "cm")) +
    ggspatial::annotation_north_arrow(
      location = "tr", which_north = "true",
      height = grid::unit(0.45, "cm"), width = grid::unit(0.45, "cm"),
      style = ggspatial::north_arrow_minimal()
    ) +
    coord_sf(crs = map_crs, xlim = xlim, ylim = ylim, datum = NA,
             expand = FALSE) +
    labs(title = city) +
    map_theme

  if (show_site_names) {
    xy_local <- st_coordinates(city_sites)
    labels <- st_drop_geometry(city_sites) |>
      mutate(x = xy_local[, 1], y = xy_local[, 2])
    p <- p + ggrepel::geom_text_repel(
      data = labels, aes(x, y, label = Site_name),
      inherit.aes = FALSE, size = 2.4, seed = 25, max.overlaps = Inf,
      box.padding = 0.25, point.padding = 0.25,
      min.segment.length = 0, segment.colour = "#7B7B7B"
    )
  }
  p
}

panels <- setNames(lapply(city_order, city_panel), city_order)
if (use_osm) {
  road_ok <- vapply(city_order, function(city) get(city, envir = osm_downloaded),
                    logical(1))
  print(data.frame(City = city_order, Roads_available = road_ok))
  if (require_all_osm && any(!road_ok)) {
    stop("Some road backgrounds are missing: ",
         paste(city_order[!road_ok], collapse = ", "),
         ". Successful downloads were cached; rerun later. ",
         "No new incomplete map files were exported. ",
         "To intentionally export all six panels WITHOUT roads, set use_osm <- FALSE.")
  }
}
credits <- paste0(
  "Country boundaries: Natural Earth.",
  if (use_osm) " Road data where available: © OpenStreetMap contributors (ODbL), openstreetmap.org/copyright." else ""
)

# ---- 8. Combine the figures --------------------------------------

detail_grid <- wrap_plots(panels, ncol = 3, nrow = 2, guides = "collect") &
  theme(legend.position = "bottom")

# A national overview above the six city panels; one shared legend.
study_area <- (overview / detail_grid) +
  plot_layout(heights = c(1.15, 2), guides = "collect") +
  plot_annotation(
    tag_levels = "A",
    caption = credits,
    theme = theme(plot.tag = element_text(face = "bold", size = 11),
                  plot.caption = element_text(size = 6.5, hjust = 0))
  )
study_area <- study_area & theme(legend.position = "bottom")

# Standalone options, in case the map is split between the article
# and Supplementary Materials.
overview_only <- overview + labs(caption = "Country boundaries: Natural Earth.")
details_only <- detail_grid +
  plot_annotation(tag_levels = "A", caption = credits,
                  theme = theme(plot.caption = element_text(size = 7, hjust = 0)))

# ---- 9. Save publication-ready files ------------------------------

save_map <- function(plot, stem, width_cm, height_cm) {
  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else "pdf"
  ggsave(file.path(output_dir, paste0(stem, ".pdf")), plot,
         width = width_cm, height = height_cm, units = "cm",
         device = pdf_device, bg = "white")
  ggsave(file.path(output_dir, paste0(stem, ".tiff")), plot,
         width = width_cm, height = height_cm, units = "cm",
         dpi = 600, compression = "lzw", bg = "white")
  ggsave(file.path(output_dir, paste0(stem, ".png")), plot,
         width = width_cm, height = height_cm, units = "cm",
         dpi = 300, bg = "white")
}

save_map(overview_only, "01_Czech_Republic_overview", 18, 12)
save_map(details_only, "02_six_city_panels", 18, 14)
save_map(study_area, "03_combined_study_area", 18, 24)

# Also save separately editable/usable city panels.
for (i in seq_along(city_order)) {
  # Attribution must accompany exported standalone city maps.
  panel <- panels[[i]] + labs(caption = credits)
  save_map(panel, paste0("city_", sprintf("%02d", i)), 10, 10)
}

# Recorded map configuration and input validation for reproducibility.
write.csv(as.data.frame.matrix(design_check),
          file.path(output_dir, "site_counts_by_city.csv"),
          row.names = TRUE, fileEncoding = "UTF-8")
writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))

print(study_area)
message("Maps saved to: ", output_dir)

# Suggested caption:
# Geographical distribution of study cities and sampling sites across
# the Czech Republic (A, national overview; B–G, individual cities).
# Circles indicate informal green spaces and squares indicate formally
# managed reference parks. All 36 surveyed sites are shown, including
# Vitkovice Steel, which was excluded from the primary statistical
# analyses. City panels have individual spatial scales. National
# markers denote the centres of surveyed sites in each city.

