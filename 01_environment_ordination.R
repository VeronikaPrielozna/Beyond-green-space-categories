# 01 | Environmental ordination: primary 35-site analysis
# Primary: Site_type excluded, ordinal ratings treated as categorical.
# Sensitivity: include Site_type; alternatively treat ordinal ratings as numeric.

library(FactoMineR)
library(ggplot2)
library(readr)
library(patchwork)

# Consistent article figure style
theme_article <- function() {
  theme_classic(base_size = 14) +
    theme(
      axis.title = element_text(size = 16),
      axis.text = element_text(size = 14),
      legend.position = "right",
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 13),
      strip.text = element_text(size = 14)
    )
}

# Compact typography for a four-panel manuscript figure
theme_article_panels <- function() {
  theme_classic(base_size = 13) +
    theme(
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12),
      plot.title = element_text(size = 15, face = "bold"),
      plot.margin = margin(8, 8, 8, 8, unit = "pt")
    )
}

save_article_figure <- function(plot, filename, width, height) {
  ggsave(file.path(output_dir, filename), plot = plot,
         width = width, height = height, units = "cm", dpi = 600)
}

# Figure 2: city colours and site-type shapes (display only)

# Input and output
if (!exists("environment")) stop("Object 'environment' not found.")
env <- as.data.frame(environment, check.names = FALSE)
stopifnot(all(c("City", "Site_name") %in% names(env)))
if (anyDuplicated(paste(env$City, env$Site_name))) stop("Duplicate site identifiers.")
if (nrow(env) != 35L) stop("Expected 35 primary sites; found ", nrow(env), ".")
if (any(env$City == "Ostrava" & env$Site_name == "Vítkovice_Steel")) {
  stop("The excluded Vítkovice_Steel site is still present in the primary analysis.")
}
if (!exists("output_dir") || !is.character(output_dir) ||
    length(output_dir) != 1L || is.na(output_dir) || !nzchar(output_dir)) {
  output_dir <- file.path(getwd(), "results")
}
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

as_number <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(x)), fixed = TRUE)))
}

# Environmental variables
# Development_redevelopment_area is retained in the source data but excluded
# from active FAMD predictors (planning designation, not observed site condition).
binary_vars <- c(
  "Abandoned_gardens", "Railway_greenery", "Roadside_greenery",
  "Difficult_management", "Industrial_context", "Brownfield",
  "Technical_infrastructure",
  "Water_context", "Other_modification", "Prolonged_human_presence", "Waste"
)
cover_vars <- c("Non_vegetated_cover_pct", "Low_vegetation_pct",
                "High_vegetation_pct")
quantitative_vars <- c("Mowed_area_pct")
ordinal_levels <- list(
  Mowing_intensity = 0:3,
  Physical_accessibility = 0:2,
  Formal_accessibility = 0:3,
  Informal_use_intensity = 0:3
)
ordinal_vars <- names(ordinal_levels)
required <- c("Site_type", binary_vars, cover_vars, quantitative_vars, ordinal_vars)
missing_vars <- setdiff(required, names(env))
if (length(missing_vars)) stop("Missing columns: ", paste(missing_vars, collapse = ", "))

# Cover audit: do not assume that three percentages form a closed composition.
cover <- as.matrix(as.data.frame(lapply(env[cover_vars], as_number)))
colnames(cover) <- cover_vars
if (any(!is.finite(cover)) || any(cover < 0 | cover > 100)) {
  stop("Cover values must be numeric and within 0–100%.")
}
cover_sum <- rowSums(cover)
cover_audit <- data.frame(
  City = env$City, Site_name = env$Site_name,
  Non_vegetated_cover_pct = cover[, 1],
  Low_vegetation_pct = cover[, 2],
  High_vegetation_pct = cover[, 3],
  Sum_pct = cover_sum,
  Deviation_pct = cover_sum - 100,
  Zeros = rowSums(cover == 0)
)
write_csv(cover_audit, file.path(output_dir, "01_cover_audit.csv"))

# Primary analysis: treat vegetation cover as compositional data
# using ILR transformation.
# Zero cover components are replaced by 0.5 percentage points.
cover_mode <- "ilr"
if (!cover_mode %in% c("percentages", "ilr")) stop("Invalid cover_mode.")

ilr_vegetation <- rep(NA_real_, nrow(env))
ilr_height <- rep(NA_real_, nrow(env))
if (cover_mode == "ilr") {
  if (any(abs(cover_sum - 100) > 1)) {
    stop("ILR requires exhaustive cover classes summing to 100% (tolerance 1 pp).")
  }
  if (any(cover_sum <= 0)) stop("At least one site has zero total cover.")
  cover_closed <- sweep(cover, 1, cover_sum, "/") * 100
  zero_replacement_pct <- 0.5
  replace_zeros <- function(x, delta = zero_replacement_pct) {
    z <- x == 0
    if (!any(z)) return(x)
    if (all(z)) stop("All cover components are zero.")
    x[z] <- delta
    x[!z] <- x[!z] * (100 - sum(z) * delta) / sum(x[!z])
    x
  }
  cover_positive <- t(apply(cover_closed, 1, replace_zeros))
  colnames(cover_positive) <- cover_vars
  bare <- cover_positive[, "Non_vegetated_cover_pct"]
  low <- cover_positive[, "Low_vegetation_pct"]
  high <- cover_positive[, "High_vegetation_pct"]
  ilr_vegetation <- sqrt(2 / 3) * log(sqrt(low * high) / bare)
  ilr_height <- sqrt(1 / 2) * log(high / low)
}

# Site type is a sampling label, not an active environmental predictor.
site_type <- as_number(env$Site_type)
X <- env[, c(binary_vars, quantitative_vars, ordinal_vars), drop = FALSE]
if (anyNA(site_type) || any(!site_type %in% c(0, 1))) {
  stop("Site_type must contain only 0 or 1; missing values require checking.")
}
for (v in binary_vars) {
  z <- as_number(X[[v]])
  if (anyNA(z) || any(!z %in% c(0, 1))) {
    stop("Missing or invalid binary values: ", v)
  }
  X[[v]] <- factor(ifelse(z == 1, "Yes", "No"))
}
for (v in quantitative_vars) {
  X[[v]] <- as_number(X[[v]])
  if (any(!is.finite(X[[v]]))) stop("Missing or invalid numeric values: ", v)
}
# Ordinal expert ratings: use nominal factors in FAMD, without assuming equal spacing.
# Keep numeric scores separately for the sensitivity analysis below.
ordinal_numeric <- lapply(ordinal_vars, function(v) {
  z <- as_number(X[[v]])
  if (any(!is.finite(z)) || any(!z %in% ordinal_levels[[v]])) {
    stop("Missing or invalid ordinal values in ", v,
         "; expected: ", paste(ordinal_levels[[v]], collapse = ", "))
  }
  z
})
names(ordinal_numeric) <- ordinal_vars
for (v in ordinal_vars) {
  X[[v]] <- factor(ordinal_numeric[[v]], levels = ordinal_levels[[v]])
}
if (cover_mode == "ilr") {
  X$Vegetation_vs_bare_ILR <- ilr_vegetation
  X$High_vs_low_vegetation_ILR <- ilr_height
} else {
  X[cover_vars] <- as.data.frame(cover)
}

# Remove constant variables
is_variable <- vapply(X, function(z) length(unique(as.character(z))) > 1L, logical(1))
excluded_vars <- names(X)[!is_variable]
X <- X[, is_variable, drop = FALSE]
# Drop categorical levels absent from the reduced dataset.
X[] <- lapply(X, function(z) if (is.factor(z)) droplevels(z) else z)
if (ncol(X) < 2L) stop("Too few variable columns for FAMD.")

# Ordination and site scores
set.seed(if (exists("SEED")) SEED else 2026L)
famd <- FAMD(X, ncp = 2, graph = FALSE)

# Supplementary site-type comparison: the primary FAMD excludes Site_type.
# Fit an alternative FAMD with the original selection category included.
if (!requireNamespace("vegan", quietly = TRUE)) {
  stop("Package 'vegan' is required for the Site_type sensitivity check.")
}
X_with_type <- data.frame(
  Site_type = factor(ifelse(site_type == 1, "Managed_park", "Overlooked_greenery")),
  X,
  check.names = FALSE
)
set.seed(if (exists("SEED")) SEED else 2026L)
famd_with_type <- FAMD(X_with_type, ncp = 2, graph = FALSE)
procrustes_fit <- vegan::procrustes(
  famd$ind$coord[, 1:2, drop = FALSE],
  famd_with_type$ind$coord[, 1:2, drop = FALSE],
  symmetric = TRUE
)
site_type_procrustes_correlation <- sqrt(max(0, 1 - procrustes_fit$ss))
# Sensitivity: treat ordinal expert ratings as equally spaced numeric scores.
X_numeric_ordinal <- X
for (v in intersect(ordinal_vars, names(X_numeric_ordinal))) {
  X_numeric_ordinal[[v]] <- ordinal_numeric[[v]]
}
set.seed(if (exists("SEED")) SEED else 2026L)
famd_numeric_ordinal <- FAMD(X_numeric_ordinal, ncp = 2, graph = FALSE)
ordinal_procrustes_fit <- vegan::procrustes(
  famd$ind$coord[, 1:2, drop = FALSE],
  famd_numeric_ordinal$ind$coord[, 1:2, drop = FALSE],
  symmetric = TRUE
)
ordinal_procrustes_correlation <- sqrt(max(0, 1 - ordinal_procrustes_fit$ss))
write_csv(
  data.frame(
    Comparison = "Categorical vs numeric ordinal ratings (both without Site_type)",
    Procrustes_correlation = ordinal_procrustes_correlation,
    Primary_PC1_inertia_pct = famd$eig[1, 2],
    Primary_PC2_inertia_pct = famd$eig[2, 2],
    Numeric_PC1_inertia_pct = famd_numeric_ordinal$eig[1, 2],
    Numeric_PC2_inertia_pct = famd_numeric_ordinal$eig[2, 2]
  ),
  file.path(output_dir, "01_ordinal_coding_sensitivity.csv")
)
write_csv(
  data.frame(
    Comparison = "Primary without vs supplementary with Site_type",
    Procrustes_correlation = site_type_procrustes_correlation
  ),
  file.path(output_dir, "01_site_type_sensitivity.csv")
)
explained <- famd$eig[1:2, 2]
scores <- data.frame(
  City = env$City,
  Site_name = env$Site_name,
  Site_type = as.character(ifelse(site_type == 1, "Managed_park", "Overlooked_greenery")),
  EnvPC1 = famd$ind$coord[, 1],
  EnvPC2 = famd$ind$coord[, 2],
  row.names = NULL
)
if (cover_mode == "ilr") {
  scores$Vegetation_vs_bare_ILR <- ilr_vegetation
  scores$High_vs_low_vegetation_ILR <- ilr_height
}
write_csv(scores, file.path(output_dir, "01_environment_scores.csv"))

# Variable–axis associations
quant_associations <- data.frame()
cat_associations <- data.frame()
category_coordinates <- data.frame()
if (!is.null(famd$quanti.var$coord)) {
  q <- famd$quanti.var$coord[, 1:2, drop = FALSE]
  quant_associations <- data.frame(Variable = rownames(q), EnvPC1 = q[, 1],
                                   EnvPC2 = q[, 2], row.names = NULL)
}
# Calculate eta-squared directly; famd$quali.var$eta2 may be NULL.
eta_squared <- function(group, axis_scores) {
  group <- droplevels(as.factor(group))
  mu <- mean(axis_scores)
  total_ss <- sum((axis_scores - mu)^2)
  if (total_ss <= 0) return(NA_real_)
  group_means <- tapply(axis_scores, group, mean)
  group_counts <- table(group)
  as.numeric(sum(group_counts * (group_means - mu)^2) / total_ss)
}
categorical_names <- names(X)[vapply(X, is.factor, logical(1))]
if (length(categorical_names)) {
  cat_associations <- data.frame(
    Variable = categorical_names,
    EnvPC1 = vapply(X[categorical_names], eta_squared, numeric(1),
                    axis_scores = scores$EnvPC1),
    EnvPC2 = vapply(X[categorical_names], eta_squared, numeric(1),
                    axis_scores = scores$EnvPC2),
    row.names = NULL
  )
}
# Report site type separately: descriptive association with fixed FAMD axes.
site_type_supplementary <- data.frame(
  Variable = "Site_type",
  EnvPC1 = eta_squared(factor(scores$Site_type), scores$EnvPC1),
  EnvPC2 = eta_squared(factor(scores$Site_type), scores$EnvPC2)
)
write_csv(site_type_supplementary,
          file.path(output_dir, "01_site_type_supplementary_association.csv"))

if (!is.null(famd$quali.var$coord)) {
  q <- famd$quali.var$coord[, 1:2, drop = FALSE]
  category_coordinates <- data.frame(Category = rownames(q), EnvPC1 = q[, 1],
                                     EnvPC2 = q[, 2], row.names = NULL)
}

# Export complete numerical evidence for the revised environmental results.
write_csv(
  data.frame(
    Axis = paste0("EnvPC", seq_len(nrow(famd$eig))),
    Eigenvalue = famd$eig[, 1],
    Inertia_pct = famd$eig[, 2],
    Cumulative_inertia_pct = famd$eig[, 3]
  ),
  file.path(output_dir, "01_famd_eigenvalues.csv")
)
write_csv(quant_associations,
          file.path(output_dir, "01_famd_quantitative_correlations.csv"))
write_csv(cat_associations,
          file.path(output_dir, "01_famd_categorical_eta2.csv"))
write_csv(category_coordinates,
          file.path(output_dir, "01_famd_category_coordinates.csv"))
write_csv(data.frame(Variable = c(names(X), excluded_vars),
                     Status = c(rep("Active", ncol(X)),
                                rep("Removed_constant", length(excluded_vars)))),
          file.path(output_dir, "01_famd_active_variables.csv"))

# Variable names for figures only; data and model names remain unchanged
variable_labels <- c(
  Site_type = "Site type",
  Abandoned_gardens = "Abandoned gardens",
  Railway_greenery = "Railway greenery",
  Roadside_greenery = "Roadside greenery",
  Difficult_management = "Difficult management",
  Industrial_context = "Industrial context",
  Brownfield = "Brownfield",
  Technical_infrastructure = "Technical infrastructure",
  Water_context = "Water context",
  Other_modification = "Other modification",
  Prolonged_human_presence = "Prolonged human presence",
  Waste = "Waste",
  Mowed_area_pct = "Mowed area (%)",
  Mowing_intensity = "Mowing intensity",
  Physical_accessibility = "Physical accessibility",
  Formal_accessibility = "Formal accessibility",
  Informal_use_intensity = "Informal use intensity",
  Non_vegetated_cover_pct = "Non-vegetated cover (%)",
  Low_vegetation_pct = "Low vegetation (%)",
  High_vegetation_pct = "High vegetation (%)",
  Vegetation_vs_bare_ILR = "Vegetation vs. non-vegetated (ILR)",
  High_vs_low_vegetation_ILR = "High vs. low vegetation (ILR)"
)
nice_variable <- function(x) {
  y <- unname(variable_labels[x])
  y[is.na(y)] <- gsub("_", " ", x[is.na(y)], fixed = TRUE)
  y
}

# Figure 1: environmental axis interpretation (two rows, two columns)
make_axis_panel <- function(data, axis, metric, title, n_max = 8L) {
  if (!nrow(data)) stop("Missing associations for ", metric, " / ", axis)
  d <- data[is.finite(data[[axis]]), c("Variable", axis), drop = FALSE]
  if (metric == "eta2") {
    d <- d[order(-d[[axis]]), , drop = FALSE]
  } else {
    d <- d[order(-abs(d[[axis]])), , drop = FALSE]
  }
  d <- head(d, n_max)
  d$Label <- nice_variable(d$Variable)
  d$Label <- factor(d$Label, levels = rev(unique(d$Label)))
  names(d)[names(d) == axis] <- "Value"
  
  p <- ggplot(d, aes(x = Label, y = Value)) +
    geom_col(fill = "grey45", width = 0.72) +
    coord_flip() +
    labs(title = title, x = NULL,
         y = if (metric == "eta2") expression(eta^2) else "Correlation (r)") +
    theme_article_panels()
  
  if (metric == "eta2") {
    p <- p + scale_y_continuous(limits = c(0, 1),
                                breaks = seq(0, 1, 0.2),
                                expand = expansion(mult = c(0, 0.02)))
  } else {
    p <- p + geom_hline(yintercept = 0, colour = "grey35", linewidth = 0.35) +
      scale_y_continuous(limits = c(-1, 1), breaks = seq(-1, 1, 0.5))
  }
  p
}

p_quant_pc1 <- make_axis_panel(quant_associations, "EnvPC1", "correlation",
                               "EnvPC1 · Quantitative variables", n_max = 7L)
p_quant_pc2 <- make_axis_panel(quant_associations, "EnvPC2", "correlation",
                               "EnvPC2 · Quantitative variables", n_max = 7L)
p_cat_pc1 <- make_axis_panel(cat_associations, "EnvPC1", "eta2",
                             "EnvPC1 · Categorical variables", n_max = 8L)
p_cat_pc2 <- make_axis_panel(cat_associations, "EnvPC2", "eta2",
                             "EnvPC2 · Categorical variables", n_max = 8L)

Figure1 <- ((p_quant_pc1 | p_quant_pc2) / (p_cat_pc1 | p_cat_pc2)) +
  patchwork::plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 16, face = "bold"))
print(Figure1)
save_article_figure(Figure1, "Figure 1.png", width = 34, height = 23)

# Figure 2: city spider plot, city colours and site-type shapes
scores$Plot_city <- factor(scores$City, levels = sort(unique(scores$City)))
scores$Plot_site_type <- factor(
  scores$Site_type,
  levels = c("Overlooked_greenery", "Managed_park")
)

# City centroids in the fixed two-dimensional FAMD space (display only).
city_centroids <- aggregate(
  cbind(EnvPC1, EnvPC2) ~ Plot_city,
  data = scores, FUN = mean
)
names(city_centroids)[2:3] <- c("Centroid_PC1", "Centroid_PC2")
spider_segments <- merge(scores, city_centroids, by = "Plot_city", sort = FALSE)

# Six high-contrast, colour-vision-friendly colours (Okabe-Ito + dark grey).
# Dark grey replaces light blue to avoid two similar blues.
city_palette <- c("#0072B2", "#E69F00", "#009E73",
                  "#CC79A7", "#D55E00", "#333333")
names(city_palette) <- levels(scores$Plot_city)
if (length(city_palette) != nlevels(scores$Plot_city)) {
  stop("The city palette must contain exactly one colour per city.")
}

p_sites <- ggplot(scores, aes(EnvPC1, EnvPC2)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.4) +
  geom_segment(
    data = spider_segments,
    aes(x = Centroid_PC1, y = Centroid_PC2,
        xend = EnvPC1, yend = EnvPC2, colour = Plot_city),
    inherit.aes = FALSE, linewidth = 0.4, alpha = 0.35,
    show.legend = FALSE
  ) +
  geom_point(
    data = city_centroids,
    aes(x = Centroid_PC1, y = Centroid_PC2,
        colour = Plot_city, shape = "City centroid"),
    inherit.aes = FALSE, size = 3.3,
    stroke = 1.15, show.legend = c(colour = FALSE, shape = TRUE)
  ) +
  geom_point(aes(colour = Plot_city, shape = Plot_site_type),
             size = 3.3, alpha = 0.95, stroke = 0.9) +
  scale_colour_manual(
    values = city_palette, name = "City",
    labels = function(x) gsub("_", " ", x, fixed = TRUE)
  ) +
  scale_shape_manual(
    values = c(Overlooked_greenery = 16, Managed_park = 17,
               "City centroid" = 4),
    breaks = c("Overlooked_greenery", "Managed_park", "City centroid"),
    name = "Point type",
    labels = c("Overlooked green space", "Managed park", "City centroid")
  ) +
  coord_equal() +
  labs(x = sprintf("EnvPC1 (%.1f%% inertia)", explained[1]),
       y = sprintf("EnvPC2 (%.1f%% inertia)", explained[2])) +
  guides(colour = guide_legend(order = 1, override.aes = list(size = 3.3)),
         shape = guide_legend(order = 2, override.aes = list(colour = "black"))) +
  theme_article() +
  theme(aspect.ratio = 1, legend.position = "right")

Figure2_sites <- p_sites
print(Figure2_sites)
save_article_figure(Figure2_sites, "Figure 2.png", width = 22, height = 17)

# Keep individual panels available for inspection (not manuscript figures)
individual_panels <- list(
  EnvPC1_correlation = p_quant_pc1,
  EnvPC2_correlation = p_quant_pc2,
  EnvPC1_eta2 = p_cat_pc1,
  EnvPC2_eta2 = p_cat_pc2
)
for (nm in names(individual_panels)) {
  save_article_figure(individual_panels[[nm]],
                      paste0("Fig01_", nm, ".png"), width = 18, height = 14)
}

# Console summary
cat("\n", strrep("=", 58), "\nENVIRONMENTAL FAMD\n", strrep("=", 58), "\n", sep = "")
cat(sprintf("Sites: %d | Active variables: %d\n", nrow(scores), ncol(X)))
cat(sprintf("EnvPC1: %.2f%% | EnvPC2: %.2f%% | Total: %.2f%%\n",
            explained[1], explained[2], sum(explained)))
cat(sprintf("Cover totals != 100%%: %d | Deviation > 5 pp: %d | Sites with zero cover component: %d\n",
            sum(abs(cover_sum - 100) > 1e-8), sum(abs(cover_sum - 100) > 5),
            sum(rowSums(cover == 0) > 0)))
if (length(excluded_vars)) cat("Excluded constant variables: ", paste(excluded_vars, collapse = ", "), "\n", sep = "")
cat("\nTOP NUMERIC ASSOCIATIONS (signed correlations)\n")
for (ax in c("EnvPC1", "EnvPC2")) {
  cat("\n", ax, "\n", sep = "")
  if (nrow(quant_associations)) {
    d <- quant_associations[order(-abs(quant_associations[[ax]])), c("Variable", ax), drop = FALSE]
    print(head(d, 7), row.names = FALSE, digits = 3)
  }
}
cat("\nTOP CATEGORICAL ASSOCIATIONS (eta-squared; no direction)\n")
for (ax in c("EnvPC1", "EnvPC2")) {
  cat("\n", ax, "\n", sep = "")
  if (nrow(cat_associations)) {
    d <- cat_associations[order(-cat_associations[[ax]]), c("Variable", ax), drop = FALSE]
    print(head(d, 7), row.names = FALSE, digits = 3)
  }
}
cat("\nCATEGORY COORDINATES (largest absolute positions)\n")
for (ax in c("EnvPC1", "EnvPC2")) {
  cat("\n", ax, "\n", sep = "")
  if (nrow(category_coordinates)) {
    d <- category_coordinates[order(-abs(category_coordinates[[ax]])), c("Category", ax), drop = FALSE]
    print(head(d, 5), row.names = FALSE, digits = 3)
  }
}
cat("\nOUTPUT: Figure 1.png (environmental variables), Figure 2.png (sites),\n")
cat("        Fig01_* (individual panels), 01_environment_scores.csv, 01_cover_audit.csv\n")


cat("\nSITE TYPE (supplementary, not active)\n")
print(site_type_supplementary, row.names = FALSE)
cat(sprintf("Procrustes correlation with site type included: %.4f\n",
            site_type_procrustes_correlation))
cat(sprintf("Procrustes correlation, ordinal categorical vs numeric: %.4f\n",
            ordinal_procrustes_correlation))
cat("Ordinal variables treated as categorical: ", paste(ordinal_vars, collapse = ", "), "\n", sep = "")
