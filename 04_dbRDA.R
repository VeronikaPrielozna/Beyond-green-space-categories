# 04 – Community composition: PCoA (Figure 3) and dbRDA associations (Figure 4)
# Run after scripts 00 and 01 in the same R session.
# Legacy H3 identifiers refer to the exploratory butterfly-bird association.
library(vegan)
library(permute)
library(ggplot2)
library(patchwork)
library(scales)
library(rsvg)

# Figure style
theme_article_panels <- function() {
  theme_classic(base_size = 13) +
    theme(
      axis.title = element_text(size = 13),
      axis.text = element_text(size = 12),
      legend.position = "right",
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 13),
      plot.title = element_text(size = 16, face = "bold"),
      plot.margin = margin(5, 4, 5, 4, unit = "pt")
    )
}

# City colours and site-type symbols: identical to environmental Figure 2.
# Colours follow the sorted city levels used in 01_environment_ordination.
city_palette <- c(
  "Brno" = "#0072B2",
  "České_Budějovice" = "#E69F00",
  "Hodonín" = "#009E73",
  "Ostrava" = "#CC79A7",
  "Plzeň" = "#D55E00",
  "Žďár_nad_Sázavou" = "#333333"
)
site_shapes <- c(Overlooked_greenery = 16, Managed_park = 17, City_centroid = 4)

plot_groups <- function(d, sc) {
  if (!"Site_type" %in% names(sc)) {
    stop("Missing Site_type in scores; rerun script 01.")
  }
  if (nrow(d) != nrow(sc)) stop("Plot data and scores have different row counts.")
  cities <- as.character(sc$City)
  if (!all(unique(cities) %in% names(city_palette))) {
    stop("City names do not match the fixed Figure 2 palette: ",
         paste(setdiff(unique(cities), names(city_palette)), collapse = ", "))
  }
  d$Plot_city <- factor(cities, levels = names(city_palette))
  d$Point_type <- factor(as.character(sc$Site_type),
                         levels = names(site_shapes))
  if (anyNA(d$Point_type)) {
    stop("Unexpected or missing Site_type values in scores.")
  }
  d
}

plot_point_layer <- function() {
  ggplot2::geom_point(
    ggplot2::aes(colour = Plot_city, shape = Point_type),
    size = 3.3, alpha = 0.95, stroke = 0.9
  )
}

plot_color_scale <- function() {
  ggplot2::scale_colour_manual(
    values = city_palette, breaks = names(city_palette),
    name = "City", labels = function(x) gsub("_", " ", x, fixed = TRUE),
    drop = TRUE
  )
}

plot_shape_scale <- function() {
  ggplot2::scale_shape_manual(
    values = site_shapes, breaks = names(site_shapes),
    name = "Point type", labels = c("Overlooked green space", "Managed park", "City centroid"),
    drop = TRUE
  )
}

# Input checks
required_objects <- c("scores", "plants", "butterflies", "birds")
missing_objects <- required_objects[!vapply(required_objects, exists, logical(1), inherits = TRUE)]
if (length(missing_objects)) stop("Missing objects: ", paste(missing_objects, collapse = ", "))

if (!exists("output_dir", inherits = TRUE) ||
    !is.character(output_dir) || length(output_dir) != 1L ||
    is.na(output_dir) || !nzchar(output_dir)) {
  output_dir <- file.path(getwd(), "results")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

if (!exists("PERMUTATIONS")) PERMUTATIONS <- 9999L
if (!exists("SEED")) SEED <- 1234L
stopifnot(length(PERMUTATIONS) == 1L, PERMUTATIONS >= 999L)
set.seed(SEED)

# Match sites and prepare binary community matrices

site_id <- function(d) {
  if (!all(c("City", "Site_name") %in% names(d))) {
    stop("Missing City or Site_name columns.")
  }
  a <- gsub("[[:space:]]+", "_", trimws(as.character(d$City)))
  b <- gsub("[[:space:]]+", "_", trimws(as.character(d$Site_name)))
  if (anyNA(a) || anyNA(b) || any(!nzchar(a)) || any(!nzchar(b))) {
    stop("Invalid city or site identifier.")
  }
  paste(a, b, sep = "::")
}

sc <- as.data.frame(scores, check.names = FALSE)
required <- c("City", "Site_name", "EnvPC1", "EnvPC2")
if (!all(required %in% names(sc))) stop("Object scores must contain City, Site_name, EnvPC1 and EnvPC2.")
if (nrow(sc) != 35L || anyDuplicated(site_id(sc))) stop("scores: expected 35 unique sites.")
if (any(as.character(sc$City) == "Ostrava" &
        as.character(sc$Site_name) == "Vítkovice_Steel")) {
  stop("Vítkovice Steel must be excluded from the 35-site primary analysis.")
}
city_counts <- table(as.character(sc$City))
if (length(city_counts) != 6L || !"Ostrava" %in% names(city_counts) ||
    city_counts[["Ostrava"]] != 5L ||
    any(city_counts[names(city_counts) != "Ostrava"] != 6L)) {
  stop("Expected five sites in Ostrava and six in each of the other five cities.")
}
for (nm in c("EnvPC1", "EnvPC2")) {
  sc[[nm]] <- suppressWarnings(as.numeric(sc[[nm]]))
  if (any(!is.finite(sc[[nm]]))) stop("Invalid values in ", nm)
}
if (exists("famd", inherits = TRUE)) {
  fm <- get("famd", inherits = TRUE)
  if (!is.null(fm$ind$coord)) {
    if (nrow(fm$ind$coord) != 35L) {
      stop("Current FAMD does not contain 35 sites; rerun script 01.")
    }
    if (!isTRUE(all.equal(unname(as.matrix(sc[c("EnvPC1", "EnvPC2")])),
                          unname(fm$ind$coord[, 1:2, drop = FALSE]),
                          tolerance = 1e-8, check.attributes = FALSE))) {
      stop("scores differs from the current FAMD: rerun script 01 and subsequent scripts.")
    }
  }
}

ref_ids <- site_id(sc)
read_comm <- function(x, label) {
  d <- as.data.frame(x, check.names = FALSE)
  ids <- site_id(d)
  if (nrow(d) != 35L || anyDuplicated(ids) || !setequal(ids, ref_ids)) {
    stop(label, ": sites do not match scores (35 unique sites).")
  }
  d <- d[match(ref_ids, ids), , drop = FALSE]
  taxa <- setdiff(names(d), c("City", "Site_name"))
  if (!length(taxa)) stop(label, ": missing species columns.")
  if (anyDuplicated(taxa)) stop(label, ": duplicate species names.")
  numeric_taxa <- lapply(d[taxa], function(z) {
    if (is.numeric(z)) return(as.numeric(z))
    suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(z)), fixed = TRUE)))
  })
  bad <- vapply(numeric_taxa, function(z) anyNA(z) || any(!z %in% c(0, 1)), logical(1))
  if (any(bad)) stop(label, ": taxa with NA or non-binary values: ",
                     paste(head(taxa[bad], 8), collapse = ", "))
  mat <- as.matrix(as.data.frame(numeric_taxa, check.names = FALSE))
  storage.mode(mat) <- "numeric"
  mat <- mat[, colSums(mat) > 0, drop = FALSE]
  if (ncol(mat) < 2L || any(rowSums(mat) == 0L)) {
    stop(label, ": fewer than two taxa or at least one empty site; ",
         "Jaccard dissimilarities require a methodological decision.")
  }
  rownames(mat) <- ref_ids
  mat
}

comm <- list(
  plants = read_comm(plants, "plants"),
  butterflies = read_comm(butterflies, "butterflies"),
  birds = read_comm(birds, "birds")
)

pcoa <- list()
pcoa_summary <- list()
for (nm in names(comm)) {
  dis <- vegan::vegdist(comm[[nm]], method = "jaccard", binary = TRUE)
  ord <- vegan::wcmdscale(dis, k = 2L, eig = TRUE, add = "lingoes")
  xy <- as.matrix(ord$points)
  if (ncol(xy) < 2L || any(!is.finite(xy))) stop("PCoA failed for ", nm)
  colnames(xy) <- c("PCoA1", "PCoA2")
  pcoa[[nm]] <- xy
  # Share of positive inertia after Lingoes correction.
  positive <- ord$eig[is.finite(ord$eig) & ord$eig > 0]
  if (length(positive) < 2L || sum(positive) <= 0) {
    stop("PCoA has fewer than two positive eigenvalues: ", nm)
  }
  pcoa_summary[[nm]] <- data.frame(
    Group = nm, N_species = ncol(comm[[nm]]),
    PCoA1_pct = 100 * positive[1] / sum(positive),
    PCoA2_pct = 100 * positive[2] / sum(positive)
  )
}
pcoa_variance <- do.call(rbind, pcoa_summary)

meta <- data.frame(City = factor(sc$City), Site_name = sc$Site_name,
                   EnvPC1 = sc$EnvPC1, EnvPC2 = sc$EnvPC2,
                   Plant1 = pcoa$plants[, 1], Plant2 = pcoa$plants[, 2],
                   Butterfly1 = pcoa$butterflies[, 1],
                   Butterfly2 = pcoa$butterflies[, 2],
                   Bird1 = pcoa$birds[, 1], Bird2 = pcoa$birds[, 2])
stopifnot(nrow(meta) == 35L, !anyNA(meta))

# Save the newly calculated 35-site biological ordination coordinates.
write.csv(meta[, c("City", "Site_name", "Plant1", "Plant2",
                   "Butterfly1", "Butterfly2", "Bird1", "Bird2")],
          file.path(output_dir, "04_PCoA_site_scores.csv"), row.names = FALSE)

# Differences among cities: unrestricted PERMANOVA and dispersion tests.
# These are separate from the city-adjusted primary and exploratory dbRDA models below.
city_composition_rows <- list()
for (g in names(comm)) {
  dist_g <- vegan::vegdist(comm[[g]], method = "jaccard", binary = TRUE)
  set.seed(SEED)
  city_fit <- vegan::adonis2(dist_g ~ City, data = meta, add = "lingoes",
                             permutations = PERMUTATIONS, by = "terms")
  if (!"City" %in% rownames(city_fit) ||
      anyNA(as.numeric(city_fit["City", c("R2", "F", "Pr(>F)")]))) {
    stop("City PERMANOVA did not return valid City results for ", g)
  }
  dispersion_fit <- vegan::betadisper(dist_g, group = meta$City, add = "lingoes")
  set.seed(SEED)
  dispersion_test <- permutest(dispersion_fit, permutations = PERMUTATIONS)
  city_composition_rows[[g]] <- data.frame(
    Group = g, N_sites = nrow(meta),
    City_R2 = as.numeric(city_fit["City", "R2"]),
    City_pseudo_F = as.numeric(city_fit["City", "F"]),
    City_P_value = as.numeric(city_fit["City", "Pr(>F)"]),
    Dispersion_F = as.numeric(dispersion_test$tab[1, "F"]),
    Dispersion_P_value = as.numeric(dispersion_test$tab[1, "Pr(>F)"])
  )
}
city_composition_tests <- do.call(rbind, city_composition_rows)
rownames(city_composition_tests) <- NULL
# BH adjustment across the three city PERMANOVA tests, as reported in the manuscript.
city_composition_tests$City_P_BH <- p.adjust(city_composition_tests$City_P_value, method = "BH")
write.csv(city_composition_tests,
          file.path(output_dir, "04_city_PERMANOVA_dispersion.csv"), row.names = FALSE)


# Statistical tests: full response communities (35 sites x species).
# PCoA axes serve as low-dimensional explanatory descriptors in the cross-taxon association tests.
# This is a diagram of conditional associations, NOT a fitted SEM or causality.

# Use a model formula with a local environment containing the response matrix.
# This avoids reliance on lookup of 'y' in a caller's workspace.
fit_partial <- function(y, terms, conditioning = character(), data = meta) {
  stopifnot(nrow(y) == nrow(data), length(terms) > 0L)
  rhs <- c(terms, if (length(conditioning)) {
    paste0("Condition(", paste(conditioning, collapse = " + "), ")")
  })
  f <- stats::as.formula(paste("y ~", paste(rhs, collapse = " + ")),
                         env = environment())
  vegan::dbrda(f, data = data, distance = "jaccard", binary = TRUE,
               add = "lingoes")
}
# City is conditioned on in all environmental and cross-taxon dbRDA models; permutations stay within cities.
city_perm <- permute::how(nperm = PERMUTATIONS, blocks = meta$City,
                          within = permute::Within(type = "free"))

models <- list()
records <- list()
add_result <- function(hyp, response, predictors, conditioned, model, note) {
  set.seed(SEED)
  a <- stats::anova(model, permutations = city_perm)
  r <- vegan::RsquareAdj(model)
  k <- paste(hyp, response, sep = "__")
  models[[k]] <<- model
  records[[length(records) + 1L]] <<- data.frame(
    Hypothesis = hyp, Response = response,
    Predictors = paste(predictors, collapse = " + "),
    Conditioned_on = paste(conditioned, collapse = " + "),
    N_sites = nrow(meta), N_species_response = ncol(comm[[response]]),
    R2 = unname(r$r.squared), Adjusted_R2 = unname(r$adj.r.squared),
    Pseudo_F = unname(a$F[1]), P_value = unname(a$`Pr(>F)`[1]),
    Note = note)
}

# H1: environmental gradients, conditioned on city.
for (g in names(comm)) {
  add_result("H1_joint", g, c("EnvPC1", "EnvPC2"), "City",
             fit_partial(comm[[g]], c("EnvPC1", "EnvPC2"), "City"),
             "Joint environment effect, city-adjusted")
}

# Marginal tests of environmental axes, using the same city-restricted design.
axis_results <- list()
for (g in names(comm)) {
  set.seed(SEED)
  a <- stats::anova(models[[paste0("H1_joint__", g)]], by = "margin",
                    permutations = city_perm)
  for (ax in c("EnvPC1", "EnvPC2")) {
    if (!ax %in% rownames(a)) stop("Missing marginal term ", ax, " for ", g)
    axis_results[[length(axis_results) + 1L]] <- data.frame(
      Response = g, Axis = ax,
      Pseudo_F = as.numeric(a[ax, "F"]),
      P_value = as.numeric(a[ax, "Pr(>F)"]))
  }
}
axis_results <- do.call(rbind, axis_results)
axis_results$FDR_BH <- p.adjust(axis_results$P_value, method = "BH")

# H2: plant composition is associated with butterfly and bird composition, conditional on environment and city.
for (g in c("butterflies", "birds")) {
  add_result("H2", g, c("Plant1", "Plant2"), c("EnvPC1", "EnvPC2", "City"),
             fit_partial(comm[[g]], c("Plant1", "Plant2"),
                         c("EnvPC1", "EnvPC2", "City")),
             "Plant PCoA1+PCoA2, adjusted for environment and city")
}

# Exploratory butterfly-bird association (legacy ID H3), conditioned on plants, environment and city.
add_result("H3", "birds", c("Butterfly1", "Butterfly2"),
           c("EnvPC1", "EnvPC2", "Plant1", "Plant2", "City"),
           fit_partial(comm$birds, c("Butterfly1", "Butterfly2"),
                       c("EnvPC1", "EnvPC2", "Plant1", "Plant2", "City")),
           "Exploratory conditional butterfly-bird association (legacy ID H3); non-causal")
# Reverse model is an exploratory sensitivity test, excluded from BH family.
add_result("H3_reverse", "butterflies", c("Bird1", "Bird2"),
           c("EnvPC1", "EnvPC2", "Plant1", "Plant2", "City"),
           fit_partial(comm$butterflies, c("Bird1", "Bird2"),
                       c("EnvPC1", "EnvPC2", "Plant1", "Plant2", "City")),
           "Sensitivity analysis, reverse response")

results <- do.call(rbind, records)
results$FDR_BH <- NA_real_

# H1: environmental models
idx_h1 <- results$Hypothesis == "H1_joint"

results$FDR_BH[idx_h1] <- p.adjust(
  results$P_value[idx_h1],
  method = "BH"
)

# H2 and exploratory butterfly-bird association: cross-taxon tests
idx_community <- results$Hypothesis %in% c("H2", "H3")

results$FDR_BH[idx_community] <- p.adjust(
  results$P_value[idx_community],
  method = "BH"
)

# The exploratory butterfly-bird association (H3) is included in the three cross-taxon BH tests.
# H3_reverse is a sensitivity analysis and is not part of that FDR family.

# Backward-compatible export: city-adjusted primary tests, not a separate fit.
city_sensitivity <- results[results$Hypothesis %in% c("H1_joint", "H2", "H3"),
                            c("Hypothesis", "Response", "Pseudo_F", "P_value", "FDR_BH")]
city_sensitivity$Hypothesis <- ifelse(city_sensitivity$Hypothesis == "H1_joint",
                                      "H1_city", paste0(city_sensitivity$Hypothesis, "_city"))
rownames(city_sensitivity) <- NULL

# Export numeric results for reproducibility.
write.csv(results, file.path(output_dir, "04_dbRDA_hypothesis_tests.csv"), row.names = FALSE)
write.csv(axis_results, file.path(output_dir, "04_dbRDA_axis_tests.csv"), row.names = FALSE)
write.csv(pcoa_variance, file.path(output_dir, "04_PCoA_variance.csv"), row.names = FALSE)
write.csv(city_sensitivity, file.path(output_dir, "04_dbRDA_city_sensitivity.csv"), row.names = FALSE)


# FIGURE 4: summary of environmental and conditional cross-taxon associations.
# Lines represent associations, not causal relationships.

get_block_p <- function(h, g) {
  p <- results$FDR_BH[
    results$Hypothesis == h & results$Response == g
  ]
  if (length(p) != 1L || is.na(p)) {
    stop("Missing result: ", h, " / ", g)
  }
  as.numeric(p)
}

get_block_r2 <- function(h, g) {
  r2 <- results$Adjusted_R2[
    results$Hypothesis == h & results$Response == g
  ]
  if (length(r2) != 1L || is.na(r2)) {
    stop("Missing adjusted R2: ", h, " / ", g)
  }
  as.numeric(r2)
}

format_p <- function(p) {
  if (p < 0.001) "BH p < 0.001"
  else sprintf("BH p = %.3f", p)
}

xml_esc <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  x <- gsub(">", "&gt;", x, fixed = TRUE)
  x
}

edge_svg <- function(path_d, p, r2, cx, cy) {
  significant <- p < 0.05
  col <- if (significant) "#202020" else "#A5A5A5"
  dash <- if (significant) "" else ' stroke-dasharray="8 8"'
  text_col <- if (significant) "#202020" else "#666666"
  
  label_p <- format_p(p)
  label_r2 <- sprintf("adj. R² = %.3f", r2)
  
  # Position labels in free space instead of covering the connecting paths.
  # Each connection keeps the same width; only line type and colour denote significance.
  paste(c(
    sprintf(
      '<path d="%s" fill="none" stroke="%s" stroke-width="2.8" stroke-linecap="round"%s/>',
      path_d, col, dash
    ),
    sprintf(
      '<text x="%.1f" y="%.1f" text-anchor="middle" fill="%s" font-family="Arial,Helvetica,sans-serif" font-size="23">%s</text>',
      cx, cy - 16, text_col, xml_esc(label_p)
    ),
    sprintf(
      '<text x="%.1f" y="%.1f" text-anchor="middle" fill="%s" font-family="Arial,Helvetica,sans-serif" font-size="22">%s</text>',
      cx, cy + 13, text_col, xml_esc(label_r2)
    )
  ), collapse = "\n")
}

node_svg <- function(x, y, w, h, lines) {
  lines_svg <- vapply(seq_along(lines), function(j) {
    yy <- y + h / 2 +
      (j - (length(lines) + 1) / 2) * 35 + 10
    
    sprintf(
      '<text x="%.1f" y="%.1f" text-anchor="middle" font-family="Arial,Helvetica,sans-serif" font-size="29" fill="#202020">%s</text>',
      x + w / 2, yy, xml_esc(lines[j])
    )
  }, character(1))
  
  paste(c(
    sprintf(
      '<rect x="%s" y="%s" width="%s" height="%s" rx="17" fill="white" stroke="#242424" stroke-width="2.6"/>',
      x, y, w, h
    ),
    lines_svg
  ), collapse = "\n")
}

figure4_svg <- function() {
  parts <- c(
    '<svg xmlns="http://www.w3.org/2000/svg" width="1600" height="800" viewBox="0 0 1600 800">',
    '<rect width="1600" height="800" fill="white"/>',
    
    # H1: environmental gradients, conditioned on City.
    edge_svg(
      'M 315 382 C 400 382, 475 382, 555 382',
      get_block_p('H1_joint', 'plants'),
      get_block_r2('H1_joint', 'plants'),
      435, 445
    ),
    edge_svg(
      'M 285 342 C 440 80, 1000 70, 1135 200',
      get_block_p('H1_joint', 'butterflies'),
      get_block_r2('H1_joint', 'butterflies'),
      750, 69
    ),
    edge_svg(
      'M 285 423 C 445 702, 1010 718, 1135 591',
      get_block_p('H1_joint', 'birds'),
      get_block_r2('H1_joint', 'birds'),
      755, 759
    ),
    
    # H2: plants associated with butterflies and birds.
    edge_svg(
      'M 835 355 C 970 323, 1018 255, 1135 240',
      get_block_p('H2', 'butterflies'),
      get_block_r2('H2', 'butterflies'),
      952, 220
    ),
    edge_svg(
      'M 835 413 C 972 448, 1030 540, 1135 554',
      get_block_p('H2', 'birds'),
      get_block_r2('H2', 'birds'),
      964, 590
    ),
    
    # Exploratory butterfly-bird association (legacy ID H3).
    edge_svg(
      'M 1415 272 C 1545 334, 1545 472, 1415 535',
      get_block_p('H3', 'birds'),
      get_block_r2('H3', 'birds'),
      1315, 405
    ),
    
    node_svg(45, 338, 270, 100,
             c('Environmental', 'gradients')),
    node_svg(555, 338, 280, 100,
             c('Plant', 'composition')),
    node_svg(1135, 180, 280, 100,
             c('Butterfly', 'composition')),
    node_svg(1135, 530, 280, 100,
             c('Bird', 'composition')),
    
    '</svg>'
  )
  
  paste(parts, collapse = "\n")
}

svg_txt <- figure4_svg()

rsvg::rsvg_png(
  charToRaw(svg_txt),
  file = file.path(output_dir, "Figure 4.png"),
  width = 4800,
  height = 2400
)

# Unconstrained PCoA ordinations
pcoa_panels <- list()

for (nm in names(comm)) {
  coords <- data.frame(City = sc$City,
                       PCoA1 = pcoa[[nm]][, 1], PCoA2 = pcoa[[nm]][, 2])
  coords <- plot_groups(coords, sc)
  # City centroids and spider segments are graphical only; models are unchanged.
  city_centroids <- aggregate(
    cbind(PCoA1, PCoA2) ~ Plot_city, data = coords, FUN = mean
  )
  names(city_centroids)[2:3] <- c("Centroid_PCoA1", "Centroid_PCoA2")
  city_centroids$Point_type <- factor("City_centroid", levels = names(site_shapes))
  spider_segments <- merge(coords, city_centroids, by = "Plot_city", sort = FALSE)
  pp <- pcoa_variance[pcoa_variance$Group == nm, ]
  group_name <- switch(nm, plants = "Vascular plants",
                       butterflies = "Butterflies", birds = "Birds")
  pcoa_panels[[nm]] <- ggplot(coords, aes(PCoA1, PCoA2)) +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.4) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.4) +
    geom_segment(
      data = spider_segments,
      aes(x = Centroid_PCoA1, y = Centroid_PCoA2,
          xend = PCoA1, yend = PCoA2, colour = Plot_city),
      inherit.aes = FALSE, linewidth = 0.4, alpha = 0.35,
      show.legend = FALSE
    ) +
    plot_point_layer() +
    geom_point(
      data = city_centroids,
      aes(x = Centroid_PCoA1, y = Centroid_PCoA2,
          colour = Plot_city, shape = Point_type),
      inherit.aes = FALSE, size = 3.3,
      stroke = 1.15, show.legend = c(colour = FALSE, shape = TRUE)
    ) +
    plot_color_scale() +
    plot_shape_scale() +
    guides(colour = guide_legend(order = 1, override.aes = list(shape = 16)),
           shape = guide_legend(order = 2, override.aes = list(colour = "black"))) +
    coord_equal() +
    labs(
      title = group_name,
      x = sprintf("PCoA1 (%.1f%%)", pp$PCoA1_pct),
      y = sprintf("PCoA2 (%.1f%%)", pp$PCoA2_pct)
    ) +
    theme_article_panels() +
    theme(aspect.ratio = 1) +
    scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 3))
  
}

# Figure 3: three PCoA panels and a shared legend on the right
Figure3 <- (
  pcoa_panels$plants +
    pcoa_panels$butterflies +
    pcoa_panels$birds
) +
  patchwork::plot_layout(nrow = 1, guides = "collect") &
  theme(legend.position = "right")

ggsave(
  filename = file.path(output_dir, "Figure 3.png"),
  plot = Figure3, width = 32, height = 14, units = "cm", dpi = 600
)

# Console results (no additional files saved)
cat("\n=== Environmental and cross-taxon dbRDA associations ===\n")
print(results, row.names = FALSE)
cat("\n=== Six marginal environmental tests (BH across six) ===\n")
print(axis_results, row.names = FALSE)
cat("\n=== PCoA axes: explained variation (%) ===\n")
print(pcoa_variance, row.names = FALSE)
cat("\n=== City-adjusted primary models (within-city permutations) ===\n")
print(city_sensitivity, row.names = FALSE)
cat("\n=== City PERMANOVA and multivariate dispersion (unrestricted permutations) ===\n")
print(city_composition_tests, row.names = FALSE)
