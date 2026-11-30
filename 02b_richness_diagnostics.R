# 02b | Diagnostics for richness models (run after 00, 01, 02a)
# Does not change the models, hypothesis tests or figures from script 02a.
required_objects <- c("richness_models", "richness_environment_data", "richness_axis_tests", "test_axis")
missing_objects <- required_objects[!vapply(required_objects, exists, logical(1), inherits = TRUE)]
if (length(missing_objects)) stop("Run scripts 00, 01 and 02a first. Missing: ", paste(missing_objects, collapse = ", "))
if (!exists("output_dir")) output_dir <- file.path(getwd(), "results")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

original_data <- richness_environment_data
if (nrow(original_data) != 35L) stop("Expected 35 sites.")
if (!all(c("City", "Site_name", "EnvPC1", "EnvPC2") %in% names(original_data))) stop("Missing site identifiers or axes.")

# Refits use the same model family selected by script 02a; do not select a new
# family for each omission. For NB, theta is re-estimated on the remaining sites.
refit_same_family <- function(fit, d) {
  fm <- stats::formula(fit)
  if (inherits(fit, "negbin")) {
    suppressWarnings(MASS::glm.nb(fm, data = d, control = stats::glm.control(maxit = 100)))
  } else {
    stats::glm(fm, data = d, family = stats::family(fit))
  }
}
family_label <- function(fit) {
  if (inherits(fit, "negbin")) return("Negative binomial")
  if (identical(stats::family(fit)$family, "quasipoisson")) return("Quasi-Poisson")
  if (identical(stats::family(fit)$family, "poisson")) return("Poisson")
  stop("Unsupported model family: ", stats::family(fit)$family)
}

site_rows <- list()
loo_rows <- list()
summary_rows <- list()
for (group in c("plants", "butterflies", "birds")) {
  fit <- richness_models[[group]]
  if (is.null(fit)) stop("Missing fitted model: ", group)
  response <- paste0(group, "_richness")
  if (!response %in% names(original_data)) stop("Missing richness column: ", response)
  family_name <- family_label(fit)
  n <- nrow(original_data)
  if (stats::nobs(fit) != n) stop("Model and data have different sample sizes: ", group)
  
  pearson <- as.numeric(stats::residuals(fit, type = "pearson"))
  deviance <- as.numeric(stats::residuals(fit, type = "deviance"))
  fitted_values <- as.numeric(stats::fitted(fit))
  leverage <- as.numeric(stats::hatvalues(fit))
  cook <- tryCatch(as.numeric(stats::cooks.distance(fit)), error = function(e) rep(NA_real_, n))
  if (any(!is.finite(pearson)) || any(!is.finite(fitted_values))) stop("Invalid residuals: ", group)
  p <- length(stats::coef(fit))
  cook_threshold <- 4 / n # Screening threshold only, not a formal test.
  leverage_threshold <- 2 * p / n
  site_rows[[group]] <- data.frame(
    Group = group, City = original_data$City, Site_name = original_data$Site_name,
    Observed = original_data[[response]], Fitted = fitted_values,
    Pearson_residual = pearson, Deviance_residual = deviance,
    Absolute_Pearson_residual = abs(pearson), Leverage = leverage,
    Cooks_distance = cook,
    Flag_abs_Pearson_gt_2 = abs(pearson) > 2,
    Flag_leverage_gt_2p_over_n = leverage > leverage_threshold,
    Flag_Cook_gt_4_over_n = cook > cook_threshold,
    row.names = NULL
  )
  
  baseline_coef <- stats::coef(fit)
  baseline_p <- vapply(c("EnvPC1", "EnvPC2"), function(ax) {
    test_axis(fit, ax, original_data, family_name)
  }, numeric(1))
  for (i in seq_len(n)) {
    d <- original_data[-i, , drop = FALSE]
    error_message <- NA_character_
    loo_fit <- tryCatch(refit_same_family(fit, d), error = function(e) {
      error_message <<- conditionMessage(e)
      NULL
    })
    valid <- !is.null(loo_fit) && isTRUE(loo_fit$converged) &&
      all(is.finite(stats::coef(loo_fit)))
    loo_coef <- rep(NA_real_, 2L)
    loo_p <- rep(NA_real_, 2L)
    if (valid) {
      loo_coef <- unname(stats::coef(loo_fit)[c("EnvPC1", "EnvPC2")])
      loo_p <- vapply(c("EnvPC1", "EnvPC2"), function(ax) {
        tryCatch(test_axis(loo_fit, ax, d, family_name), error = function(e) NA_real_)
      }, numeric(1))
    }
    for (j in seq_along(c("EnvPC1", "EnvPC2"))) {
      ax <- c("EnvPC1", "EnvPC2")[j]
      loo_rows[[length(loo_rows) + 1L]] <- data.frame(
        Group = group, City = original_data$City[i], Site_name = original_data$Site_name[i],
        Omitted_row = i, Axis = ax, Model = family_name,
        Full_coefficient = unname(baseline_coef[ax]),
        LOO_coefficient = loo_coef[j],
        Coefficient_change = loo_coef[j] - unname(baseline_coef[ax]),
        Full_P_value = baseline_p[j], LOO_P_value = loo_p[j],
        Full_significant_0_05 = is.finite(baseline_p[j]) && baseline_p[j] < 0.05,
        LOO_significant_0_05 = if (is.finite(loo_p[j])) loo_p[j] < 0.05 else NA,
        Converged = valid, Error = error_message,
        row.names = NULL
      )
    }
  }
  summary_rows[[group]] <- data.frame(
    Group = group, Model = family_name, N = n,
    Pearson_dispersion_selected = sum(pearson^2) / stats::df.residual(fit),
    Max_abs_Pearson = max(abs(pearson)),
    N_abs_Pearson_gt_2 = sum(abs(pearson) > 2),
    Max_Cooks_distance = if (all(is.na(cook))) NA_real_ else max(cook, na.rm = TRUE),
    N_Cook_gt_4_over_n = sum(cook > cook_threshold, na.rm = TRUE),
    Max_leverage = max(leverage),
    N_leverage_gt_2p_over_n = sum(leverage > leverage_threshold),
    row.names = NULL
  )
}
site_diag <- do.call(rbind, site_rows)
loo_diag <- do.call(rbind, loo_rows)
model_diag <- do.call(rbind, summary_rows)
rownames(site_diag) <- rownames(loo_diag) <- rownames(model_diag) <- NULL

# BH adjustment is across the six axis tests for EACH leave-one-site-out
# dataset, matching the six-test family used by script 02a.
loo_diag$LOO_P_adjusted_BH <- NA_real_
for (i in seq_len(nrow(original_data))) {
  idx <- which(loo_diag$Omitted_row == i)
  loo_diag$LOO_P_adjusted_BH[idx] <- stats::p.adjust(loo_diag$LOO_P_value[idx], method = "BH")
}
full_axis <- richness_axis_tests
if (!all(c("Group", "Axis", "P_adjusted_BH") %in% names(full_axis))) stop("Missing BH results from script 02a.")
key_full <- paste(full_axis$Group, full_axis$Axis, sep = "::")
key_loo <- paste(loo_diag$Group, loo_diag$Axis, sep = "::")
loo_diag$Full_P_adjusted_BH <- full_axis$P_adjusted_BH[match(key_loo, key_full)]
loo_diag$BH_significance_changed <- ifelse(
  is.na(loo_diag$LOO_P_adjusted_BH) | is.na(loo_diag$Full_P_adjusted_BH), NA,
  (loo_diag$LOO_P_adjusted_BH < 0.05) != (loo_diag$Full_P_adjusted_BH < 0.05)
)

write.csv(site_diag, file.path(output_dir, "02b_richness_site_diagnostics.csv"), row.names = FALSE)
write.csv(loo_diag, file.path(output_dir, "02b_richness_leave_one_out.csv"), row.names = FALSE)
write.csv(model_diag, file.path(output_dir, "02b_richness_diagnostic_summary.csv"), row.names = FALSE)

# Diagnostic figure: residuals vs fitted, with site labels for flagged observations.
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required for the diagnostic figure.")
site_diag$Site_label <- ifelse(
  site_diag$Flag_abs_Pearson_gt_2 | site_diag$Flag_Cook_gt_4_over_n,
  as.character(site_diag$Site_name), ""
)
p_diag <- ggplot2::ggplot(site_diag, ggplot2::aes(x = Fitted, y = Pearson_residual)) +
  ggplot2::geom_hline(yintercept = 0, linetype = "solid", colour = "grey60") +
  ggplot2::geom_hline(yintercept = c(-2, 2), linetype = "dashed", colour = "grey60") +
  ggplot2::geom_point(size = 2, alpha = 0.85) +
  ggplot2::geom_text(ggplot2::aes(label = Site_label), check_overlap = TRUE, vjust = -0.7, size = 3) +
  ggplot2::facet_wrap(~Group, scales = "free_x") +
  ggplot2::labs(x = "Fitted species richness", y = "Pearson residual", title = "Richness model diagnostics") +
  ggplot2::theme_classic(base_size = 12)
print(p_diag)
ggplot2::ggsave(file.path(output_dir, "02b_richness_residuals.png"), p_diag,
                width = 26, height = 11, units = "cm", dpi = 300)

cat("\n=== RICHNESS DIAGNOSTICS ===\n")
print(model_diag, row.names = FALSE)
cat("\nLeave-one-out models with BH significance changes: ",
    sum(loo_diag$BH_significance_changed, na.rm = TRUE), " of ", nrow(loo_diag), " tests.\n", sep = "")
cat("Failed leave-one-out fits: ", sum(!loo_diag$Converged) / 2, " of ", 3 * nrow(original_data), " fits.\n", sep = "")
cat("Files: 02b_richness_site_diagnostics.csv, 02b_richness_leave_one_out.csv,\n",
    "       02b_richness_diagnostic_summary.csv, 02b_richness_residuals.png\n", sep = "")

