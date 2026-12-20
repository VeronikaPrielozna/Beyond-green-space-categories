# ==============================================================
# MAGDES | Study area and sampling sites
# Figure for the manuscript: Czech Republic + six city panels
# ==============================================================
# Data: Beyond_green_space_categories_data.xlsx, sheet "enviro_data"
# Site_type: 0 = overlooked green space; 1 = managed park.
# All 36 surveyed sites are shown, including Vítkovice Steel.
# This script makes maps, not new ecological/statistical analyses.
#
# Run the whole script in RStudio. Internet access is needed for
# first-time package installation and optional OpenStreetMap roads.
# ==============================================================

# ---- 1. Settings ------------------------------------------------

input_file <- "Beyond_green_space_categories_data.xlsx"
sheet_name <- "enviro_data"
use_osm <- TRUE          # FALSE = maps without street background
require_all_osm <- TRUE  # TRUE: do not export incomplete road backgrounds
overpass_urls <- c(
  "https://overpass.private.coffee/api/interpreter",
  "https://overpass-api.de/api/interpreter"
)
osm_wait_seconds <- 6    # Pause before each new download
show_site_ids <- TRUE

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
if (use_osm) required <- c(required, "httr2", "jsonlite")
missing_packages <- setdiff(required, rownames(installed.packages()))
if (length(missing_packages)) {
  install.packages(missing_packages, repos = "https://cloud.r-project.org")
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
needed <- c("City", "Site_ID", "Site_name", "Latitude", "Longitude", "Site_type")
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
    Site_ID = trimws(as.character(Site_ID)),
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
  stop("Unexpected Site_type values. Expected 0 = overlooked green space and 1 = managed park.")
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
  stop("Expected five overlooked green spaces and one managed park per city.")
}

# Site_ID is supplied by enviro_data. Never derive labels from row order.
if (anyNA(sites$Site_ID) || any(!nzchar(sites$Site_ID))) {
  stop("Every site in enviro_data must have a non-empty Site_ID.")
}
if (anyDuplicated(sites$Site_ID)) {
  stop("Duplicate Site_ID: ", paste(unique(sites$Site_ID[duplicated(sites$Site_ID)]), collapse = ", "))
}
prefixes <- c("Brno" = "B", "Ostrava" = "O", "Žďár nad Sázavou" = "Ž",
              "České Budějovice" = "ČB", "Plzeň" = "P", "Hodonín" = "H")
for (city in city_order) {
  expected <- paste0(prefixes[[city]], 1:6)
  actual <- sites$Site_ID[sites$City == city]
  if (!setequal(actual, expected)) {
    stop("Check Site_ID for ", city, ". Expected: ", paste(expected, collapse = ", "),
         ". Found: ", paste(actual, collapse = ", "))
  }
}
bad_park <- endsWith(sites$Site_ID, "6") != (sites$Site_type == "1")
if (any(bad_park)) {
  stop("Only managed parks must have ID number 6. Check: ",
       paste(sites$Site_ID[bad_park], collapse = ", "))
}

site_levels <- c("Overlooked green space", "Managed park")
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

# Keep the Hodonín marker at its surveyed location. Offset only its label
# in panel A, using EPSG:5514 metres and a short leader line.
hodonin_marker <- city_markers[as.character(city_markers$City) == "Hodonín", ]
stopifnot(nrow(hodonin_marker) == 1L)
city_markers$overview_label <- ifelse(as.character(city_markers$City) == "Hodonín",
                                      "", as.character(city_markers$City))
overview <- ggplot() +
  geom_sf(data = central_europe, fill = "#E7E7E2", colour = "#B7B7B0",
          linewidth = 0.3) +
  geom_sf(data = cz, fill = "#FFFFFF", colour = "#454545", linewidth = 0.5) +
  geom_point(data = city_markers, aes(x, y), size = 2.5, colour = "#252525") +
  ggrepel::geom_text_repel(
    data = city_markers, aes(x, y, label = overview_label), size = 3.5,
    seed = 25, max.overlaps = Inf, colour = "#202020",
    box.padding = 0.30, point.padding = 0.25,
    min.segment.length = 0, segment.colour = "#777777",
    segment.size = 0.3
  ) +
  geom_segment(data = hodonin_marker,
               aes(x = x + 2500, y = y + 5000, xend = x + 8500, yend = y + 17000),
               colour = "#777777", linewidth = 0.3, inherit.aes = FALSE) +
  geom_text(data = hodonin_marker,
            aes(x = x + 14000, y = y + 28000, label = City),
            colour = "#202020", size = 3.5, inherit.aes = FALSE) +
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
# Require all road layers by default before exporting the figure.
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
  bundled <- file.path("osm_cache", basename(cache_file))
  if (file.exists(bundled)) cache_file <- bundled
  if (file.exists(cache_file)) {
    cached <- tryCatch(readRDS(cache_file), error = function(e) NULL)
    if (inherits(cached, "sf") && nrow(cached) > 0L) {
      message("Using cached road data for ", city, " (", nrow(cached), " features).")
      return(cached)
    }
  }
  # Request full way geometry directly. A failed response is never cached.
  fetch_ways <- function(bounds, label) {
    coords <- paste(formatC(bounds[c(2, 1, 4, 3)], format = "f",
                            digits = 8, decimal.mark = "."), collapse = ",")
    query <- paste0('[out:json][timeout:90];way["highway"~"',
                    '^(motorway|trunk|primary|secondary|tertiary|residential|unclassified)$',
                    '"](', coords, ');out geom;')
    for (url in overpass_urls) {
      Sys.sleep(osm_wait_seconds)
      message(city, " / ", label, " / ", url)
      ways <- tryCatch({
        response <- httr2::request(url) |>
          httr2::req_user_agent("MAGDES-study-area-maps/1.1") |>
          httr2::req_body_form(data = query) |>
          httr2::req_timeout(120) |>
          httr2::req_perform()
        doc <- httr2::resp_body_json(response, simplifyVector = FALSE)
        if (!is.null(doc$remark)) stop(doc$remark)
        if (!is.list(doc$elements) || is.null(doc$elements)) stop("Invalid OSM response")
        lapply(doc$elements, function(way) {
          if (is.null(way$id) || length(way$geometry) < 2L) stop("Incomplete road geometry")
          xy <- t(vapply(way$geometry, function(pt) c(pt$lon, pt$lat), numeric(2)))
          if (any(!is.finite(xy))) stop("Invalid coordinates")
          list(id = as.character(way$id), highway = way$tags$highway, xy = xy)
        })
      }, error = function(e) {
        message("  Failed: ", conditionMessage(e))
        NULL
      })
      if (!is.null(ways)) return(ways)
    }
    NULL
  }
  
  parts <- paste0(cache_file, ".part", 1:4, ".rds")
  ways <- if (!any(file.exists(parts))) fetch_ways(bbox, "whole city") else NULL
  if (!length(ways)) {
    message("Trying four smaller areas for ", city)
    xs <- seq(bbox[1], bbox[3], length.out = 3)
    ys <- seq(bbox[2], bbox[4], length.out = 3)
    chunks <- vector("list", 4)
    for (i in 1:4) {
      if (file.exists(parts[i])) {
        chunks[i] <- list(tryCatch(readRDS(parts[i]), error = function(e) NULL))
      }
      if (is.null(chunks[[i]])) {
        x <- 1 + (i - 1) %% 2
        y <- 1 + (i - 1) %/% 2
        part <- fetch_ways(c(xs[x], ys[y], xs[x+1], ys[y+1]), paste("part", i))
        if (is.null(part)) {
          warning("Road data incomplete for ", city, " (part ", i, ").")
          return(NULL)
        }
        saveRDS(part, parts[i])
        chunks[[i]] <- part
      }
    }
    ways <- do.call(c, chunks)
  }
  if (!length(ways)) return(NULL)
  # Full ways crossing multiple quadrants must be drawn only once.
  ways <- ways[!duplicated(vapply(ways, function(w) w$id, character(1)))]
  lines <- lapply(ways, function(w) sf::st_linestring(w$xy))
  roads <- sf::st_sf(highway = vapply(ways, function(w) w$highway, character(1)),
                     geometry = sf::st_sfc(lines, crs = 4326)) |>
    sf::st_transform(map_crs)
  saveRDS(roads, cache_file)
  message("Cached ", nrow(roads), " roads for ", city)
  roads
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
            colour = "#252525", size = 2.65, stroke = 0.4) +
    scale_shape_manual(values = site_shapes, drop = FALSE) +
    scale_fill_manual(values = site_colors, drop = FALSE) +
    ggspatial::annotation_scale(location = "bl", unit_category = "metric",
                                width_hint = 0.28, text_cex = 0.66,
                                height = grid::unit(0.10, "cm")) +
    ggspatial::annotation_north_arrow(
      location = "tr", which_north = "true",
      pad_x = grid::unit(0.10, "cm"), pad_y = grid::unit(0.10, "cm"),
      height = grid::unit(0.38, "cm"), width = grid::unit(0.38, "cm"),
      style = ggspatial::north_arrow_minimal()
    ) +
    coord_sf(crs = map_crs, xlim = xlim, ylim = ylim, datum = NA,
             expand = FALSE) +
    labs(title = city) +
    map_theme
  
  if (show_site_ids) {
    xy_local <- st_coordinates(city_sites)
    labels <- st_drop_geometry(city_sites) |>
      mutate(x = xy_local[, 1], y = xy_local[, 2])
    # Fixed offsets as fractions of local panel width. Retain all original
    # marker positions as obstacles for the remaining automatic labels.
    offsets <- data.frame(
      Site_ID = c("P5", "ČB2", "Ž4"),
      dx = c(0, 0.075, 0.015),
      dy = c(0.085, -0.075, 0.090)
    )
    idx <- match(labels$Site_ID, offsets$Site_ID)
    labels$auto_id <- ifelse(is.na(idx), as.character(labels$Site_ID), "")
    p <- p + ggrepel::geom_text_repel(
      data = labels, aes(x, y, label = auto_id),
      inherit.aes = FALSE, size = 2.5, fontface = "bold", colour = "#17282B",
      bg.color = "white", bg.r = 0.10, point.size = 3, seed = 25,
      max.overlaps = Inf, box.padding = 0.25, point.padding = 0.25,
      min.segment.length = 0, segment.colour = "#7B7B7B"
    )
    fixed <- labels[!is.na(idx), , drop = FALSE]
    if (nrow(fixed)) {
      j <- idx[!is.na(idx)]
      dx <- offsets$dx[j] * diff(xlim)
      dy <- offsets$dy[j] * diff(ylim)
      fixed$tx <- fixed$x + dx
      fixed$ty <- fixed$y + dy
      fixed$x0 <- fixed$x + 0.30 * dx
      fixed$y0 <- fixed$y + 0.30 * dy
      p <- p +
        geom_segment(data = fixed, aes(x = x0, y = y0, xend = tx, yend = ty),
                     colour = "#7B7B7B", linewidth = 0.22, inherit.aes = FALSE) +
        geom_label(data = fixed, aes(x = tx, y = ty, label = Site_ID),
                   inherit.aes = FALSE, size = 2.5, fontface = "bold",
                   colour = "#17282B", fill = "white", label.size = 0,
                   label.padding = grid::unit(0.22, "mm"), show.legend = FALSE)
    }
  }
  p
}

panels <- setNames(lapply(city_order, city_panel), city_order)
if (use_osm) {
  road_ok <- vapply(city_order, function(city) get(city, envir = osm_downloaded),
                    logical(1))
  if (require_all_osm && any(!road_ok)) {
    missing_cities <- city_order[!road_ok]
    message("Retrying in 60 seconds: ", paste(missing_cities, collapse = ", "))
    Sys.sleep(60)
    panels[missing_cities] <- lapply(missing_cities, city_panel)
    road_ok <- vapply(city_order, function(city) get(city, envir = osm_downloaded),
                      logical(1))
  }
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
# Circles indicate overlooked green spaces and squares indicate 
# managed parks. All 36 surveyed sites are shown, including
# Vitkovice Steel, which was excluded from the primary statistical
# analyses. City panels have individual spatial scales. National
# markers denote the centres of surveyed sites in each city.
