# 02a – Species richness and environment

library(ggplot2)
library(MASS)

# Figure style
theme_article <- function() {
  theme_classic(base_size = 14) +
    theme(
      axis.title = element_text(size = 16),
      axis.text = element_text(size = 14),
      legend.position = "right",
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 13),
      strip.text = element_text(size = 14),
      aspect.ratio = 1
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
      labels = c(Overlooked_greenery = "Overlooked green space",
                 Managed_park = "Managed park",
                 Unclassified = "Unclassified"))
  } else {
    NULL
  }
}

# Data checks -------------------------------------------------------------

required <- c("scores", "plants", "butterflies", "birds")
missing <- required[!vapply(required, exists, logical(1), inherits = TRUE)]
if (length(missing)) stop("Missing objects: ", paste(missing, collapse = ", "))

if (!exists("output_dir", inherits = TRUE) ||
    !is.character(output_dir) || length(output_dir) != 1L ||
    is.na(output_dir) || !nzchar(output_dir)) {
  output_dir <- file.path(getwd(), "results")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

site_key <- function(x) paste(x$City, x$Site_name, sep = "::")
sc <- as.data.frame(scores)
stopifnot(all(c("City", "Site_name", "EnvPC1", "EnvPC2") %in% names(sc)))
if (nrow(sc) != 35L || anyDuplicated(site_key(sc))) {
  stop("Expected 35 unique sites in 'scores'.")
}
if (any(sc$City == "Ostrava" & sc$Site_name == "Vítkovice_Steel")) {
  stop("Vítkovice_Steel must be excluded from the primary analysis.")
}
if (!all(is.finite(as.matrix(sc[c("EnvPC1", "EnvPC2")])))) {
  stop("Non-finite environmental scores.")
}

species_richness <- function(x, group) {
  x <- as.data.frame(x, check.names = FALSE)
  if (!all(c("City", "Site_name") %in% names(x))) stop("Missing site IDs: ", group)
  if (nrow(x) != 35L || anyDuplicated(site_key(x))) stop("Invalid sites: ", group)
  taxa <- setdiff(names(x), c("City", "Site_name"))
  if (!length(taxa)) stop("No species columns: ", group)
  convert <- function(z) {
    if (is.numeric(z)) return(z)
    suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(z)), fixed = TRUE)))
  }
  values <- lapply(x[taxa], convert)
  if (any(vapply(values, function(z) anyNA(z) || any(!(z %in% c(0, 1))), logical(1)))) {
    stop("Species data must contain only 0/1 without NA: ", group)
  }
  data.frame(key = site_key(x), richness = rowSums(as.data.frame(values)))
}

# Site-level richness ------------------------------------------------------

richness_environment_data <- sc[c("City", "Site_name", "EnvPC1", "EnvPC2")]
richness_environment_data$City <- factor(richness_environment_data$City)
city_counts <- table(richness_environment_data$City)
if (nlevels(richness_environment_data$City) != 6L ||
    !"Ostrava" %in% names(city_counts) ||
    city_counts[["Ostrava"]] != 5L ||
    any(city_counts[names(city_counts) != "Ostrava"] != 6L)) {
  stop("Expected five sites in Ostrava and six sites in each of the other five cities.")
}
for (group in c("plants", "butterflies", "birds")) {
  x <- species_richness(get(group), group)
  if (!setequal(site_key(sc), x$key)) stop("Site mismatch: ", group)
  richness_environment_data[[paste0(group, "_richness")]] <-
    x$richness[match(site_key(sc), x$key)]
}

# Plot groups
richness_environment_data <- plot_groups(richness_environment_data, sc)

# Marginal axis test, shared with the diagnostics in script 02b.
test_axis <- function(fit, axis, data, family_name = NULL) {
  if (!axis %in% c("EnvPC1", "EnvPC2")) stop("Unknown environmental axis: ", axis)
  if (is.null(family_name)) {
    family_name <- if (inherits(fit, "negbin")) "Negative binomial" else
      if (identical(stats::family(fit)$family, "quasipoisson")) "Quasi-Poisson" else "Poisson"
  }
  other <- setdiff(c("EnvPC1", "EnvPC2"), axis)
  formula_reduced <- reformulate(c(other, "City"), response = all.vars(formula(fit))[1])
  if (family_name == "Negative binomial") {
    reduced <- tryCatch(
      suppressWarnings(MASS::glm.nb(formula_reduced, data = data,
                                    control = glm.control(maxit = 100))),
      error = function(e) NULL
    )
    if (is.null(reduced) || !isTRUE(reduced$converged) ||
        !is.finite(as.numeric(logLik(reduced)))) return(NA_real_)
  } else {
    reduced <- glm(formula_reduced, data = data, family = family(fit))
  }
  if (family_name == "Quasi-Poisson") {
    return(as.numeric(anova(reduced, fit, test = "F")$`Pr(>F)`[2]))
  }
  lr <- max(0, 2 * (as.numeric(logLik(fit)) - as.numeric(logLik(reduced))))
  pchisq(lr, df = 1, lower.tail = FALSE)
}

# Models and figures -------------------------------------------------------

richness_models <- list()
model_rows <- list()
axis_rows <- list()
coefficient_rows <- list()
richness_panels <- list()

for (group in c("plants", "butterflies", "birds")) {
  response <- paste0(group, "_richness")
  formula_full <- reformulate(c("EnvPC1", "EnvPC2", "City"), response = response)
  poisson <- glm(formula_full, data = richness_environment_data, family = poisson())
  dispersion <- sum(residuals(poisson, type = "pearson")^2) / df.residual(poisson)
  if (!is.finite(dispersion)) stop("Invalid dispersion: ", group)
  
  fit <- poisson
  family_name <- "Poisson"
  if (dispersion > 1.5) {
    nb <- tryCatch(
      suppressWarnings(MASS::glm.nb(formula_full, data = richness_environment_data,
                                    control = glm.control(maxit = 100))),
      error = function(e) NULL
    )
    if (!is.null(nb) && isTRUE(nb$converged) && is.finite(as.numeric(logLik(nb)))) {
      fit <- nb
      family_name <- "Negative binomial"
    } else {
      fit <- glm(formula_full, data = richness_environment_data,
                 family = quasipoisson())
      family_name <- "Quasi-Poisson"
    }
  }
  richness_models[[group]] <- fit
  
  model_rows[[group]] <- data.frame(
    Group = group, N = nobs(fit), Model = family_name,
    Mean_richness = mean(richness_environment_data[[response]]),
    Poisson_dispersion = dispersion,
    Deviance_explained_pct = 100 * (1 - fit$deviance / fit$null.deviance)
  )
  
  coef <- as.data.frame(summary(fit)$coefficients)
  coefficient_rows[[group]] <- data.frame(
    Group = group, Predictor = rownames(coef),
    Estimate = coef[, 1], SE = coef[, 2], P_value = coef[, 4],
    Rate_ratio = exp(coef[, 1]), row.names = NULL
  )
  
  for (axis in c("EnvPC1", "EnvPC2")) {
    p_value <- test_axis(fit, axis, richness_environment_data, family_name)
    axis_rows[[paste(group, axis, sep = "_")]] <- data.frame(
      Group = group, Axis = axis, P_value = p_value
    )
    
    # Equal-weight marginal predictions across the six cities; other axis fixed at 0.
    axis_values <- seq(min(richness_environment_data[[axis]]),
                       max(richness_environment_data[[axis]]), length.out = 150)
    grid <- data.frame(EnvPC1 = 0, EnvPC2 = 0,
                       City = factor(levels(richness_environment_data$City),
                                     levels = levels(richness_environment_data$City)))
    grid <- grid[rep(seq_len(nrow(grid)), each = length(axis_values)), , drop = FALSE]
    grid[[axis]] <- rep(axis_values, times = nlevels(richness_environment_data$City))
    # Delta-method CI for the city-averaged expected richness (not city-specific CI).
    design <- model.matrix(delete.response(terms(fit)), data = grid)
    beta <- coef(fit)
    vc <- vcov(fit)
    if (anyNA(beta) || any(!is.finite(vc))) stop("Unestimable model coefficients: ", group)
    mu <- as.numeric(exp(design %*% beta))
    idx <- split(seq_len(nrow(grid)), rep(seq_len(length(axis_values)),
                                          times = nlevels(richness_environment_data$City)))
    pred_mean <- vapply(idx, function(ii) mean(mu[ii]), numeric(1))
    grad <- t(vapply(idx, function(ii) colMeans(design[ii, , drop = FALSE] * mu[ii]),
                     numeric(length(beta))))
    pred_se <- sqrt(pmax(0, rowSums((grad %*% vc) * grad)))
    grid <- data.frame(x = axis_values, fit = pred_mean,
                       lower = pmax(0, pred_mean - 1.96 * pred_se),
                       upper = pred_mean + 1.96 * pred_se)
    names(grid)[1] <- axis
    
    p <- ggplot(richness_environment_data,
                aes(x = .data[[axis]], y = .data[[response]])) +
      geom_ribbon(data = grid,
                  aes(x = .data[[axis]], ymin = lower, ymax = upper),
                  inherit.aes = FALSE, fill = "grey75", alpha = 0.5) +
      geom_line(data = grid, aes(x = .data[[axis]], y = fit),
                inherit.aes = FALSE, linewidth = 0.9, colour = "black") +
      plot_point_layer() +
      plot_color_scale() +
      labs(
        x = axis,
        y = paste("Species richness –", switch(group,
                                               plants = "vascular plants", butterflies = "butterflies", birds = "birds"))
      ) +
      guides(colour = guide_legend(ncol = 1)) +
      theme_article() +
      theme(legend.position = if (point_color_mode == "none") "none" else "right")
    
    richness_panels[[paste(group, axis, sep = "_")]] <- p
    print(p)
    ggsave(
      filename = file.path(output_dir, paste0("Fig02_richness_", group, "_", axis, ".png")),
      plot = p,
      width = 16,
      height = 16,
      units = "cm",
      dpi = 600
    )
  }
}

richness_model_summary <- do.call(rbind, model_rows)
richness_axis_tests <- do.call(rbind, axis_rows)
richness_coefficients <- do.call(rbind, coefficient_rows)
rownames(richness_model_summary) <- NULL
rownames(richness_axis_tests) <- NULL
rownames(richness_coefficients) <- NULL
richness_axis_tests$P_adjusted_BH <- p.adjust(richness_axis_tests$P_value, method = "BH")

# Export complete model results for review (no change to model fitting).
write.csv(richness_model_summary,
          file.path(output_dir, "02_richness_model_summary.csv"), row.names = FALSE)
write.csv(richness_axis_tests,
          file.path(output_dir, "02_richness_axis_tests.csv"), row.names = FALSE)
write.csv(richness_coefficients,
          file.path(output_dir, "02_richness_coefficients.csv"), row.names = FALSE)

# Console results ----------------------------------------------------------

cat("\nSPECIES RICHNESS – ENVIRONMENTAL GRADIENTS (CITY FIXED EFFECT)\n")
cat("\nModel summary:\n")
print(transform(richness_model_summary,
                Mean_richness = round(Mean_richness, 1),
                Poisson_dispersion = round(Poisson_dispersion, 2),
                Deviance_explained_pct = round(Deviance_explained_pct, 1)),
      row.names = FALSE)
cat("\nAxis tests (each axis adjusted for the other):\n")
print(transform(richness_axis_tests, P_value = signif(P_value, 3),
                P_adjusted_BH = signif(P_adjusted_BH, 3)), row.names = FALSE)
cat("\nModel coefficients:\n")
print(transform(richness_coefficients,
                Estimate = round(Estimate, 3), SE = round(SE, 3),
                P_value = signif(P_value, 3), Rate_ratio = round(Rate_ratio, 3)),
      row.names = FALSE)


# Supplementary Material 3 -----------------------------------------------
# Six-panel figure (rows: taxonomic groups; columns: environmental axes).
if (!requireNamespace("patchwork", quietly = TRUE)) {
  stop("Install the 'patchwork' package to create Figure S2: install.packages('patchwork')")
}

panel_keys <- c("plants_EnvPC1", "plants_EnvPC2",
                "butterflies_EnvPC1", "butterflies_EnvPC2",
                "birds_EnvPC1", "birds_EnvPC2")
panel_labels <- LETTERS[1:6]

# One shared legend; keep site-type colours (City remains a model covariate).
# Use the same y-axis limits within each taxonomic group, including prediction CIs.
row_groups <- c("plants", "butterflies", "birds")
row_titles <- c(plants = "Vascular plants", butterflies = "Butterflies", birds = "Birds")
row_limits <- list()
for (group in row_groups) {
  panel_a <- richness_panels[[paste0(group, "_EnvPC1")]]
  panel_b <- richness_panels[[paste0(group, "_EnvPC2")]]
  # ggplot_build() includes points, predicted lines and confidence ribbons.
  ranges <- unlist(lapply(list(panel_a, panel_b), function(p) {
    built <- ggplot2::ggplot_build(p)
    unlist(lapply(built$data, function(layer) {
      unlist(layer[intersect(c("y", "ymin", "ymax"), names(layer))],
             use.names = FALSE)
    }), use.names = FALSE)
  }), use.names = FALSE)
  ranges <- ranges[is.finite(ranges)]
  if (!length(ranges)) stop("Missing y-values for ", group)
  limits <- range(ranges)
  pad <- max(0.05 * diff(limits), 0.5)
  row_limits[[group]] <- c(max(0, limits[1] - pad), limits[2] + pad)
}

figure_panels <- lapply(seq_along(panel_keys), function(i) {
  group <- sub("_EnvPC[12]$", "", panel_keys[i])
  left_column <- i %% 2 == 1
  richness_panels[[panel_keys[i]]] +
    ggplot2::coord_cartesian(ylim = row_limits[[group]]) +
    ggplot2::labs(
      tag = panel_labels[i],
      title = if (left_column) row_titles[[group]] else NULL,
      y = if (left_column) "Species richness" else NULL
    ) +
    ggplot2::theme(
      aspect.ratio = NULL,
      plot.title = ggplot2::element_text(size = 14, face = "bold", hjust = 0),
      plot.tag = ggplot2::element_text(face = "bold", size = 15),
      plot.tag.position = c(0.01, 0.99),
      axis.title.y = if (left_column) ggplot2::element_text(size = 13) else ggplot2::element_blank(),
      axis.text.y = ggplot2::element_text(size = 11),
      axis.text.x = ggplot2::element_text(size = 11),
      axis.title.x = ggplot2::element_text(size = 13),
      legend.position = "bottom",
      plot.margin = ggplot2::margin(5, 5, 5, 5)
    )
})

Figure_S2 <- patchwork::wrap_plots(figure_panels, ncol = 2, guides = "collect") &
  ggplot2::theme(legend.position = "bottom")
print(Figure_S2)
ggplot2::ggsave(file.path(output_dir, "Figure S2.png"),
                plot = Figure_S2, width = 26, height = 29,
                units = "cm", dpi = 600, limitsize = FALSE)

# Table S4: six marginal axis tests, model families and corresponding coefficients.
axis_coefs <- richness_coefficients[
  richness_coefficients$Predictor %in% c("EnvPC1", "EnvPC2"),
  c("Group", "Predictor", "Estimate", "SE")
]
names(axis_coefs) <- c("Group", "Axis", "Beta", "SE")
Table_S4 <- merge(richness_axis_tests, axis_coefs,
                  by = c("Group", "Axis"), all.x = TRUE, sort = FALSE)
Table_S4 <- Table_S4[match(panel_keys,
                           paste(Table_S4$Group, Table_S4$Axis, sep = "_")), ]
Table_S4$Model <- richness_model_summary$Model[match(Table_S4$Group, richness_model_summary$Group)]
if (anyNA(Table_S4$Model)) stop("Missing model family for Table S4.")
Table_S4 <- Table_S4[c("Group", "Model", "Axis", "Beta", "SE", "P_value", "P_adjusted_BH")]
names(Table_S4) <- c("Taxonomic group", "Model family", "Environmental axis", "Beta", "SE",
                     "p-value", "BH-adjusted p")
Table_S4[["Taxonomic group"]] <- c("Vascular plants", "Vascular plants",
                                   "Butterflies", "Butterflies", "Birds", "Birds")
rownames(Table_S4) <- NULL

# An Excel workbook with editable numeric cells (not text-formatted values).
if (!requireNamespace("openxlsx", quietly = TRUE)) {
  stop("Install the 'openxlsx' package to create Table S4: install.packages('openxlsx')")
}
wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "Table S4")
openxlsx::writeData(wb, "Table S4", Table_S4, withFilter = FALSE)
openxlsx::freezePane(wb, "Table S4", firstRow = TRUE)
openxlsx::setColWidths(wb, "Table S4", cols = 1:7,
                       widths = c(22, 22, 21, 15, 15, 17, 19))
header_style <- openxlsx::createStyle(textDecoration = "bold", border = "Bottom")
openxlsx::addStyle(wb, "Table S4", header_style, rows = 1, cols = 1:7,
                   gridExpand = TRUE)
number_style <- openxlsx::createStyle(numFmt = "0.0000")
openxlsx::addStyle(wb, "Table S4", number_style, rows = 2:7, cols = 4:7,
                   gridExpand = TRUE)
openxlsx::saveWorkbook(wb, file.path(output_dir, "Table S4.xlsx"), overwrite = TRUE)

cat("\nSupplementary Material 3 outputs:\n")
cat(file.path(output_dir, "Figure S2.png"), "\n")
cat(file.path(output_dir, "Table S4.xlsx"), "\n")
print(Table_S4, row.names = FALSE)
