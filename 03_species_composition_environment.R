# 03 | Species composition and environment
# Primary 35-site analysis; run after scripts 00 and 01.
library(vegan)
library(ggplot2)
library(patchwork)
library(scales)

# Figure style
theme_article <- function() {
  theme_classic(base_size = 14) +
    theme(
      axis.title = element_text(size = 16),
      axis.text = element_text(size = 14),
      legend.position = "right",
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 13),
      plot.title = element_text(size = 16, face = "bold"),
      strip.text = element_text(size = 14)
    )
}

# Compact typography for the supplementary three-panel diagnostic plot
# Individual ordination plots keep the larger theme_article() settings.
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

# Site-point colors
point_color_mode <- "site_type"  # "city", "site_type", "none"
if (!point_color_mode %in% c("city", "site_type", "none")) {
  stop("Invalid point_color_mode.")
}

plot_groups <- function(d, sc) {
  if (point_color_mode == "none") return(d)
  if (point_color_mode == "city") {
    d$Plot_group <- factor(d$City, levels = sort(unique(sc$City)))
  } else {
    if (!"Site_type" %in% names(sc)) stop("Missing Site_type in scores.")
    type <- as.character(sc$Site_type)
    type[is.na(type) | !nzchar(type)] <- "Unclassified"
    d$Plot_group <- factor(type,
                           levels = c("Overlooked_greenery", "Managed_park", "Unclassified"))
    if (anyNA(d$Plot_group)) stop("Invalid Site_type values in scores.")
  }
  d
}

plot_point_layer <- function() {
  if (point_color_mode == "none") {
    ggplot2::geom_point(colour = "grey25", size = 2.7, alpha = 0.85)
  } else {
    ggplot2::geom_point(ggplot2::aes(colour = Plot_group), size = 2.7, alpha = 0.9)
  }
}

plot_color_scale <- function() {
  if (point_color_mode == "city") {
    ggplot2::scale_colour_brewer(
      palette = "Dark2", name = "City",
      labels = function(x) gsub("_", " ", x)
    )
  } else if (point_color_mode == "site_type") {
    ggplot2::scale_colour_manual(
      values = c(Overlooked_greenery = "#1B9E77",
                 Managed_park = "#D95F02", Unclassified = "#777777"),
      name = "Site type", drop = TRUE,
      labels = function(x) gsub("_", " ", x))
  } else {
    NULL
  }
}

# Data and output ------------------------------------------------------------

required_objects <- c("plants", "butterflies", "birds", "scores")
missing_objects <- required_objects[!vapply(required_objects, exists, logical(1),
                                            inherits = TRUE)]
if (length(missing_objects)) {
  stop("Missing objects: ", paste(missing_objects, collapse = ", "), call. = FALSE)
}

if (!exists("output_dir", inherits = TRUE) ||
    !is.character(output_dir) || length(output_dir) != 1L ||
    is.na(output_dir) || !nzchar(output_dir)) {
  output_dir <- file.path(getwd(), "results")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

site_key <- function(d) {
  if (!all(c("City", "Site_name") %in% names(d))) {
    stop("Missing City or Site_name.", call. = FALSE)
  }
  paste(gsub("[[:space:]]+", "_", trimws(as.character(d$City))),
        gsub("[[:space:]]+", "_", trimws(as.character(d$Site_name))), sep = "::")
}

meta <- as.data.frame(scores)
required_columns <- c("City", "Site_name", "EnvPC1", "EnvPC2")
if (!all(required_columns %in% names(meta))) {
  stop("scores must contain City, Site_name, EnvPC1 and EnvPC2.", call. = FALSE)
}
meta <- meta[, required_columns, drop = FALSE]
meta$City <- factor(meta$City)
if (nrow(meta) != 35L || anyDuplicated(site_key(meta)) ||
    anyNA(meta$City) || anyNA(meta$Site_name) ||
    any(!nzchar(trimws(as.character(meta$City)))) ||
    any(!nzchar(trimws(as.character(meta$Site_name)))) ||
    any(!is.finite(as.matrix(meta[c("EnvPC1", "EnvPC2")])))) {
  stop("Invalid site identifiers or environment scores.", call. = FALSE)
}
if ("Ostrava::Vítkovice_Steel" %in% site_key(meta)) {
  stop("Vítkovice_Steel must be excluded from the primary 35-site analysis.", call. = FALSE)
}
city_counts <- table(meta$City)
if (nlevels(meta$City) != 6L ||
    !"Ostrava" %in% names(city_counts) ||
    city_counts[["Ostrava"]] != 5L ||
    any(city_counts[names(city_counts) != "Ostrava"] != 6L)) {
  stop("Expected five sites in Ostrava and six sites in each of the other five cities.",
       call. = FALSE)
}

make_community <- function(d, group, reference) {
  d <- as.data.frame(d, check.names = FALSE)
  if (nrow(d) != 35L || anyDuplicated(site_key(d)) ||
      !setequal(site_key(d), site_key(reference))) {
    stop("Site mismatch in ", group, ".", call. = FALSE)
  }
  d <- d[match(site_key(reference), site_key(d)), , drop = FALSE]
  taxa <- setdiff(names(d), c("City", "Site_name"))
  if (!length(taxa)) stop("No species columns in ", group, ".", call. = FALSE)
  
  values <- lapply(d[taxa], function(x) {
    if (is.numeric(x)) return(as.numeric(x))
    suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(x)),
                                     fixed = TRUE)))
  })
  if (any(vapply(values, function(x) anyNA(x) || any(!x %in% c(0, 1)),
                 logical(1)))) {
    stop("Species data must contain only 0/1: ", group, ".", call. = FALSE)
  }
  
  community <- as.matrix(as.data.frame(values, check.names = FALSE))
  storage.mode(community) <- "numeric"
  community <- community[, colSums(community) > 0, drop = FALSE]
  if (ncol(community) < 2L || any(rowSums(community) == 0)) {
    stop("Insufficient species or empty sites in ", group, ".", call. = FALSE)
  }
  rownames(community) <- site_key(d)
  community
}

# Community dbRDA ------------------------------------------------------------

bio <- list(plants = plants, butterflies = butterflies, birds = birds)
composition_models <- list()
composition_plots <- list()
summary_rows <- list()
axis_rows <- list()
if (!exists("SEED")) SEED <- 1234L
if (!exists("PERMUTATIONS")) PERMUTATIONS <- 9999L
set.seed(SEED)

# City is conditioned out in the primary models; permutations remain within city.
city_factor <- factor(meta$City)
city_permutations <- permute::how(
  nperm = PERMUTATIONS,
  blocks = city_factor,
  within = permute::Within(type = "free")
)
city_rows <- list()

for (group in names(bio)) {
  community <- make_community(bio[[group]], group, meta)
  model <- vegan::dbrda(community ~ EnvPC1 + EnvPC2 + Condition(City),
                        data = meta, distance = "jaccard",
                        binary = TRUE, add = "lingoes")
  
  set.seed(SEED)
  global_test <- anova(model, permutations = city_permutations)
  set.seed(SEED)
  marginal_tests <- anova(model, by = "margin", permutations = city_permutations)
  
  # Legacy city output retained for compatibility with script 06.
  # It is now identical to the city-adjusted primary analysis.
  city_model <- vegan::dbrda(
    community ~ EnvPC1 + EnvPC2 + Condition(City),
    data = transform(meta, City = city_factor),
    distance = "jaccard", binary = TRUE, add = "lingoes"
  )
  set.seed(SEED)
  city_test <- anova(city_model, permutations = city_permutations)
  city_r2 <- vegan::RsquareAdj(city_model)
  city_rows[[group]] <- data.frame(
    Group = group,
    Partial_adjusted_R2 = unname(city_r2$adj.r.squared),
    Pseudo_F = as.numeric(city_test$F[1]),
    P_value = as.numeric(city_test$`Pr(>F)`[1])
  )
  r2 <- vegan::RsquareAdj(model)
  eigenvalues <- model$CCA$eig
  if (length(eigenvalues) < 2L) {
    stop("Fewer than two constrained axes for ", group, ".", call. = FALSE)
  }
  
  summary_rows[[group]] <- data.frame(
    Group = group,
    Sites = nrow(community),
    Species = ncol(community),
    R2 = unname(r2$r.squared),
    Adjusted_R2 = unname(r2$adj.r.squared),
    Pseudo_F = as.numeric(global_test$F[1]),
    P_value = as.numeric(global_test$`Pr(>F)`[1])
  )
  
  axis_test <- as.data.frame(marginal_tests)
  axis_test$Axis <- rownames(axis_test)
  axis_test <- axis_test[axis_test$Axis %in% c("EnvPC1", "EnvPC2"), , drop = FALSE]
  if (nrow(axis_test) != 2L) {
    stop("Missing marginal axis test for ", group, ".", call. = FALSE)
  }
  axis_rows[[group]] <- data.frame(
    Group = group,
    Axis = axis_test$Axis,
    Pseudo_F = axis_test$F,
    P_value = axis_test$`Pr(>F)`,
    row.names = NULL
  )
  
  # Constrained ordination scores
  lc <- as.matrix(vegan::scores(model, display = "lc", choices = 1:2,
                                scaling = 1))
  plot_data <- data.frame(City = meta$City, dbRDA1 = lc[, 1], dbRDA2 = lc[, 2])
  plot_data <- plot_groups(plot_data, as.data.frame(scores))
  axis_percent <- 100 * eigenvalues[1:2] / model$tot.chi
  group_name <- c(plants = "Vascular plants", butterflies = "Butterflies",
                  birds = "Birds")[[group]]
  
  plot <- ggplot(plot_data, aes(x = dbRDA1, y = dbRDA2)) +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.4) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.4) +
    plot_point_layer() +
    plot_color_scale() +
    coord_equal() +
    labs(
      title = group_name,
      x = sprintf("dbRDA1 (%.1f%% of total inertia)", axis_percent[1]),
      y = sprintf("dbRDA2 (%.1f%% of total inertia)", axis_percent[2])
    ) +
    theme_article() +
    theme(aspect.ratio = 1) +
    guides(colour = guide_legend(ncol = 1))
  
  print(plot)
  ggsave(file.path(output_dir, paste0("Fig03_", group, "_dbRDA.png")),
         plot = plot, width = 16, height = 16, units = "cm", dpi = 600)
  
  composition_models[[group]] <- model
  composition_plots[[group]] <- plot +
    scale_x_continuous(breaks = scales::breaks_pretty(n = 3)) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 3)) +
    labs(
      x = sprintf("dbRDA1 (%.1f%%)", axis_percent[1]),
      y = sprintf("dbRDA2 (%.1f%%)", axis_percent[2])
    ) +
    theme_article_panels() +
    theme(aspect.ratio = 1)
}

# Combined three-panel constrained ordination plot for inspection (not a manuscript figure)
# Shared legend on the right; compact axis labels and three ticks per axis.
Figure_dbRDA <- (
  composition_plots$plants +
    composition_plots$butterflies +
    composition_plots$birds
) +
  patchwork::plot_layout(nrow = 1, guides = "collect") &
  theme(legend.position = "right")

print(Figure_dbRDA)
ggsave(
  filename = file.path(output_dir, "03_composition_dbRDA.png"),
  plot = Figure_dbRDA,
  width = 32,
  height = 14,
  units = "cm",
  dpi = 600
)

# Console summary ------------------------------------------------------------

composition_summary <- do.call(rbind, summary_rows)
composition_axis_tests <- do.call(rbind, axis_rows)
rownames(composition_summary) <- NULL
rownames(composition_axis_tests) <- NULL
composition_axis_tests$P_BH <- p.adjust(composition_axis_tests$P_value,
                                        method = "BH")
composition_summary$P_BH <- p.adjust(composition_summary$P_value, method = "BH")
composition_city_sensitivity <- do.call(rbind, city_rows)
rownames(composition_city_sensitivity) <- NULL
composition_city_sensitivity$P_BH <- p.adjust(
  composition_city_sensitivity$P_value, method = "BH"
)

write.csv(composition_summary,
          file.path(output_dir, "03_composition_global_tests.csv"),
          row.names = FALSE)
write.csv(composition_axis_tests,
          file.path(output_dir, "03_composition_axis_tests.csv"),
          row.names = FALSE)
write.csv(composition_city_sensitivity,
          file.path(output_dir, "03_composition_city_sensitivity.csv"),
          row.names = FALSE)

cat("\nSPECIES COMPOSITION – CITY-ADJUSTED dbRDA (Jaccard)\n")
print(transform(composition_summary,
                R2 = round(R2, 4),
                Adjusted_R2 = round(Adjusted_R2, 4),
                Pseudo_F = round(Pseudo_F, 3)), row.names = FALSE)
cat("\nMARGINAL ENVIRONMENTAL AXIS TESTS\n")
print(transform(composition_axis_tests,
                Pseudo_F = round(Pseudo_F, 3)), row.names = FALSE)

cat("\nCITY-ADJUSTED MODEL CHECK (same specification as primary)\n")
print(composition_city_sensitivity, row.names = FALSE)
cat("\nNote: 03_composition_dbRDA.png is an additional analytical output, not a manuscript figure.\n")
