# 08 | Supplementary Material 4: Vítkovice Steel, independent reanalysis
# Reads all 36 sites from the shared analytical workbook.
# Runs in a local environment to preserve the primary analysis objects.
# A: 36 sites, industrial context included
# B: 36 sites, industrial context excluded
# C: 35 sites, industrial context excluded (primary specification)
# Sensitivity analyses use the same statistical framework as the primary models.
# Run independently; no preceding scripts are required.
local({
  
  suppressPackageStartupMessages({
    library(readxl)
    library(FactoMineR)
    library(vegan)
    library(permute)
    library(ggplot2)
  })
  
  SEED <- 1234L
  N_PERM <- 9999L
  TARGET <- "Ostrava::Vítkovice_Steel"
  # Select the complete analytical workbook, not a 35-site export.
  input_file <- file.choose()
  sheets <- c(environment = "enviro_data", plants = "vascular_plants",
              butterflies = "butterflies", birds = "birds")
  available <- readxl::excel_sheets(input_file)
  if (!all(sheets %in% available)) {
    stop("Missing required worksheets: ", paste(setdiff(sheets, available), collapse = ", "),
         ". Available: ", paste(available, collapse = ", "))
  }
  # Keep all sensitivity outputs separate from the primary analysis.
  out_dir <- file.path(dirname(input_file), "Supplementary_4_Vitkovice_new")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  write_out <- function(d, file) write.csv(d, file.path(out_dir, file), row.names = FALSE, na = "")
  
  num <- function(z) {
    if (is.numeric(z)) return(as.numeric(z))
    suppressWarnings(as.numeric(gsub(",", ".", trimws(as.character(z)), fixed = TRUE)))
  }
  normalize <- function(z) gsub("[[:space:]]+", "_", trimws(as.character(z)))
  site_id <- function(d) paste(normalize(d$City), normalize(d$Site_name), sep = "::")
  read_wide <- function(sheet) {
    d <- as.data.frame(readxl::read_excel(input_file, sheet = sheet,
                                          .name_repair = "minimal"), check.names = FALSE)
    empty <- function(z) is.na(z) | trimws(as.character(z)) == ""
    d <- d[, !vapply(d, function(z) all(empty(z)), logical(1)), drop = FALSE]
    d <- d[!apply(d, 1, function(z) all(is.na(z) | trimws(as.character(z)) == "")), , drop = FALSE]
    names(d) <- trimws(names(d))
    if (!identical(names(d)[1:2], c("City", "Site_name")) || anyDuplicated(names(d)))
      stop("Invalid/duplicate headers: ", sheet)
    d$City <- normalize(d$City)
    d$Site_name <- normalize(d$Site_name)
    if (nrow(d) != 36L || anyDuplicated(site_id(d)) || anyNA(d$City) || anyNA(d$Site_name) ||
        any(!nzchar(d$City)) || any(!nzchar(d$Site_name)))
      stop("Expected 36 unique sites in ", sheet)
    d
  }
  original <- lapply(sheets, read_wide)
  env <- original$environment
  ref <- site_id(env)
  if (sum(ref == TARGET) != 1L || length(unique(env$City)) != 6L)
    stop("Expected one Vítkovice_Steel and six cities in environment data")
  if (sum(env$City == "Ostrava") != 6L || any(table(env$City)[names(table(env$City)) != "Ostrava"] != 6L))
    stop("Expected six sites per city in original data")
  for (g in c("plants", "butterflies", "birds")) {
    if (!setequal(site_id(original[[g]]), ref)) stop("Site mismatch: ", g)
  }
  
  binary_vars <- c("Abandoned_gardens", "Railway_greenery", "Roadside_greenery",
                   "Difficult_management", "Industrial_context", "Brownfield",
                   "Technical_infrastructure", "Water_context", "Other_modification",
                   "Prolonged_human_presence", "Waste")
  cover_vars <- c("Non_vegetated_cover_pct", "Low_vegetation_pct", "High_vegetation_pct")
  quantitative_vars <- "Mowed_area_pct"
  ordinal_levels <- list(Mowing_intensity = 0:3, Physical_accessibility = 0:2,
                         Formal_accessibility = 0:3, Informal_use_intensity = 0:3)
  ord_vars <- names(ordinal_levels)
  missing <- setdiff(c(binary_vars, cover_vars, quantitative_vars, ord_vars), names(env))
  if (length(missing)) stop("Missing environmental attributes: ", paste(missing, collapse = ", "))
  
  prepare_env <- function(d, use_industrial) {
    vars <- if (use_industrial) binary_vars else setdiff(binary_vars, "Industrial_context")
    X <- d[, c(vars, quantitative_vars, ord_vars), drop = FALSE]
    for (v in vars) {
      z <- num(X[[v]])
      if (anyNA(z) || any(!z %in% c(0, 1))) stop("Invalid binary variable: ", v)
      X[[v]] <- factor(ifelse(z == 1, "Yes", "No"))
    }
    for (v in quantitative_vars) {
      X[[v]] <- num(X[[v]])
      if (any(!is.finite(X[[v]]))) stop("Invalid quantitative variable: ", v)
    }
    for (v in ord_vars) {
      z <- num(X[[v]])
      if (anyNA(z) || any(!z %in% ordinal_levels[[v]])) stop("Invalid ordinal variable: ", v)
      X[[v]] <- factor(z, levels = ordinal_levels[[v]])
    }
    cover <- as.matrix(as.data.frame(lapply(d[cover_vars], num)))
    colnames(cover) <- cover_vars
    if (any(!is.finite(cover)) || any(cover < 0 | cover > 100)) stop("Invalid vegetation cover")
    total <- rowSums(cover)
    if (any(abs(total - 100) > 1) || any(total <= 0)) stop("Cover totals must be within 1% of 100%")
    cover <- sweep(cover, 1, total, "/") * 100
    replace_zeros <- function(x) {
      zeros <- x == 0
      if (!any(zeros)) return(x)
      if (all(zeros)) stop("All cover components zero")
      x[zeros] <- 0.5
      x[!zeros] <- x[!zeros] * (100 - sum(zeros) * 0.5) / sum(x[!zeros])
      x
    }
    cover <- t(apply(cover, 1, replace_zeros))
    colnames(cover) <- cover_vars
    bare <- cover[, "Non_vegetated_cover_pct"]
    low  <- cover[, "Low_vegetation_pct"]
    high <- cover[, "High_vegetation_pct"]
    X$Vegetation_vs_bare_ILR <- sqrt(2/3) * log(sqrt(low * high) / bare)
    X$High_vs_low_vegetation_ILR <- sqrt(1/2) * log(high / low)
    keep <- vapply(X, function(z) length(unique(as.character(z))) > 1L, logical(1))
    removed <- names(X)[!keep]
    X <- X[, keep, drop = FALSE]
    X[] <- lapply(X, function(z) if (is.factor(z)) droplevels(z) else z)
    if (ncol(X) < 4L) stop("Insufficient FAMD variables")
    list(X = X, removed = removed)
  }
  
  scenario_info <- data.frame(
    Scenario = c("A_36_with_industrial", "B_36_without_industrial", "C_35_without_industrial"),
    N_sites = c(36L, 36L, 35L),
    Industrial_context_active = c(TRUE, FALSE, FALSE), stringsAsFactors = FALSE)
  fits <- list()
  for (s in scenario_info$Scenario) {
    cfg <- scenario_info[scenario_info$Scenario == s, ]
    d <- if (cfg$N_sites == 35L) env[ref != TARGET, , drop = FALSE] else env
    prep <- prepare_env(d, cfg$Industrial_context_active)
    set.seed(SEED)
    fm <- FactoMineR::FAMD(prep$X, ncp = 4, graph = FALSE)
    ids <- site_id(d)
    scores <- as.data.frame(fm$ind$coord[, 1:4, drop = FALSE])
    colnames(scores) <- paste0("EnvPC", 1:4)
    scores$City <- d$City
    scores$Site_name <- d$Site_name
    scores$Site_id <- ids
    scores$Scenario <- s
    fits[[s]] <- list(fm = fm, X = prep$X, scores = scores, removed = prep$removed)
  }
  write_out(do.call(rbind, lapply(fits, `[[`, "scores")), "S4_01_FAMD_site_scores.csv")
  write_out(do.call(rbind, lapply(names(fits), function(s) {
    eigen <- fits[[s]]$fm$eig
    data.frame(Scenario = s, Axis = paste0("EnvPC", 1:4),
               Inertia_pct = eigen[1:4, 2], Cumulative_pct = eigen[1:4, 3])
  })), "S4_02_FAMD_inertia.csv")
  write_out(do.call(rbind, lapply(names(fits), function(s) data.frame(
    Scenario = s, N_sites = nrow(fits[[s]]$scores), Active_variables = ncol(fits[[s]]$X),
    Removed_constant_variables = paste(fits[[s]]$removed, collapse = "; ")))),
    "S4_03_FAMD_active_variables.csv")
  
  # Individual contributions for the original and industrial-free 36-site solutions.
  contribution <- do.call(rbind, lapply(names(fits)[1:2], function(s) {
    fm <- fits[[s]]$fm
    idx <- match(TARGET, fits[[s]]$scores$Site_id)
    data.frame(Scenario = s, Axis = paste0("EnvPC", 1:4),
               Contribution_pct = as.numeric(fm$ind$contrib[idx, 1:4]),
               Cos2 = as.numeric(fm$ind$cos2[idx, 1:4]),
               Expected_if_equal_pct = 100/36)
  }))
  write_out(contribution, "S4_04_Vitkovice_contribution.csv")
  
  eta2 <- function(group, y) {
    group <- droplevels(as.factor(group))
    mu <- mean(y); ss <- sum((y - mu)^2)
    if (ss <= 0) return(NA_real_)
    m <- tapply(y, group, mean)
    n <- table(group)
    as.numeric(sum(n * (m - mu)^2) / ss)
  }
  associations <- do.call(rbind, lapply(names(fits), function(s) {
    fit <- fits[[s]]
    axes <- as.matrix(fit$scores[, paste0("EnvPC", 1:4)])
    do.call(rbind, lapply(names(fit$X), function(v) {
      x <- fit$X[[v]]
      metric <- if (is.factor(x)) "Eta_squared" else "Pearson_r"
      val <- vapply(seq_len(4), function(j)
        if (is.factor(x)) eta2(x, axes[, j]) else cor(x, axes[, j]), numeric(1))
      data.frame(Scenario = s, Variable = v, Metric = metric,
                 Axis = paste0("EnvPC", 1:4), Value = val)
    }))
  }))
  write_out(associations, "S4_05_environment_variable_associations.csv")
  
  # Compare all 3 ordination solutions on 35 SHARED sites.
  common <- ref[ref != TARGET]
  pairs <- list(c("A_36_with_industrial", "B_36_without_industrial"),
                c("B_36_without_industrial", "C_35_without_industrial"),
                c("A_36_with_industrial", "C_35_without_industrial"))
  correlations <- list(); procrustes <- list()
  for (pair in pairs) {
    left <- fits[[pair[1]]]$scores; right <- fits[[pair[2]]]$scores
    x <- as.matrix(left[match(common, left$Site_id), paste0("EnvPC", 1:4)])
    y <- as.matrix(right[match(common, right$Site_id), paste0("EnvPC", 1:4)])
    stopifnot(!anyNA(x), !anyNA(y))
    cr <- cor(x, y)
    correlations[[length(correlations) + 1L]] <- data.frame(
      Scenario_1 = pair[1], Scenario_2 = pair[2],
      Axis_1 = rep(paste0("EnvPC", 1:4), each = 4),
      Axis_2 = rep(paste0("EnvPC", 1:4), times = 4),
      Correlation_r = as.vector(t(cr)))
    for (k in c(2L, 4L)) {
      pr <- vegan::procrustes(x[, 1:k, drop = FALSE], y[, 1:k, drop = FALSE], symmetric = TRUE)
      procrustes[[length(procrustes) + 1L]] <- data.frame(
        Scenario_1 = pair[1], Scenario_2 = pair[2], Axes = k,
        Procrustes_correlation = sqrt(max(0, 1 - pr$ss)), Procrustes_SS = pr$ss)
    }
  }
  write_out(do.call(rbind, correlations), "S4_06_axis_correlations_common35.csv")
  write_out(do.call(rbind, procrustes), "S4_07_Procrustes_common35.csv")
  
  # Read binary community matrices and preserve taxon columns for the site comparison.
  read_community <- function(d) {
    d <- d[match(ref, site_id(d)), , drop = FALSE]
    taxa <- setdiff(names(d), c("City", "Site_name"))
    if (length(taxa) < 2 || anyDuplicated(taxa)) stop("Invalid taxon columns")
    zz <- lapply(d[taxa], num)
    if (any(vapply(zz, function(x) anyNA(x) || any(!x %in% c(0, 1)), logical(1))))
      stop("Community values must be binary in the analytical workbook")
    m <- as.matrix(as.data.frame(zz, check.names = FALSE))
    storage.mode(m) <- "numeric"
    rownames(m) <- ref
    m
  }
  community <- lapply(original[c("plants", "butterflies", "birds")], read_community)
  
  # Refit H1, H2 and the exploratory butterfly–bird association (internal ID H3).
  # Biological axes are recalculated for each site set.
  model_rows <- list(); pcoa_rows <- list(); city_rows <- list()
  for (s in names(fits)) {
    sc <- fits[[s]]$scores
    ids <- sc$Site_id
    meta <- data.frame(City = factor(sc$City), sc[, paste0("EnvPC", 1:4), drop = FALSE])
    cm <- lapply(community, function(m) {
      y <- m[ids, , drop = FALSE]
      y <- y[, colSums(y) > 0, drop = FALSE]
      if (any(rowSums(y) == 0) || ncol(y) < 2L) stop("Empty community")
      y
    })
    pcoa <- list()
    for (g in names(cm)) {
      dis <- vegan::vegdist(cm[[g]], method = "jaccard", binary = TRUE)
      fit <- vegan::wcmdscale(dis, k = 4L, eig = TRUE, add = "lingoes")
      pcoa[[g]] <- fit$points
      ev <- fit$eig[is.finite(fit$eig) & fit$eig > 0]
      pcoa_rows[[length(pcoa_rows) + 1L]] <- data.frame(
        Scenario = s, Group = g, PCoA1_pct = 100*ev[1]/sum(ev),
        PCoA2_pct = 100*ev[2]/sum(ev))
    }
    meta$Plant1 <- pcoa$plants[, 1]; meta$Plant2 <- pcoa$plants[, 2]
    meta$Butterfly1 <- pcoa$butterflies[, 1]; meta$Butterfly2 <- pcoa$butterflies[, 2]
    meta$Bird1 <- pcoa$birds[, 1]; meta$Bird2 <- pcoa$birds[, 2]
    perm <- permute::how(nperm = N_PERM, blocks = meta$City,
                         within = permute::Within(type = "free"))
    fit_test <- function(group, hypothesis, terms, condition, n_axes = 2L) {
      y <- cm[[group]]
      rhs <- c(terms, paste0("Condition(", paste(condition, collapse = " + "), ")"))
      formula <- stats::as.formula(paste("y ~", paste(rhs, collapse = " + ")), env = environment())
      model <- vegan::dbrda(formula, data = meta, distance = "jaccard", binary = TRUE,
                            add = "lingoes")
      set.seed(SEED)
      test <- stats::anova(model, permutations = perm)
      r2 <- vegan::RsquareAdj(model)
      data.frame(Scenario = s, N_sites = nrow(y), N_axes_environment = n_axes,
                 Hypothesis = hypothesis, Response = group,
                 Adjusted_R2 = unname(r2$adj.r.squared),
                 Pseudo_F = as.numeric(test$F[1]), P_value = as.numeric(test$`Pr(>F)`[1]))
    }
    for (k in c(2L, 3L, 4L)) {
      ev <- paste0("EnvPC", seq_len(k))
      for (g in names(cm)) {
        model_rows[[length(model_rows) + 1L]] <- fit_test(g, "H1_joint", ev, "City", k)
      }
      for (g in c("butterflies", "birds")) {
        model_rows[[length(model_rows) + 1L]] <- fit_test(g, "H2", c("Plant1", "Plant2"),
                                                          c(ev, "City"), k)
      }
      model_rows[[length(model_rows) + 1L]] <- fit_test(
        "birds", "H3", c("Butterfly1", "Butterfly2"), c(ev, "Plant1", "Plant2", "City"), k)
    }
    # Separate city PERMANOVA with unrestricted permutations (2-axis primary scenario only).
    for (g in names(cm)) {
      dis <- vegan::vegdist(cm[[g]], method = "jaccard", binary = TRUE)
      set.seed(SEED)
      ad <- vegan::adonis2(dis ~ City, data = meta, add = "lingoes", by = "terms",
                           permutations = N_PERM)
      if (!"City" %in% rownames(ad)) stop("City PERMANOVA row missing")
      city_rows[[length(city_rows) + 1L]] <- data.frame(
        Scenario = s, Group = g, R2 = as.numeric(ad["City", "R2"]),
        Pseudo_F = as.numeric(ad["City", "F"]),
        P_value = as.numeric(ad["City", "Pr(>F)"]))
    }
  }
  models <- do.call(rbind, model_rows)
  models$BH_adjusted_p <- NA_real_
  for (s in unique(models$Scenario)) for (k in unique(models$N_axes_environment)) {
    for (h in c("H1_joint", "cross_taxon")) {
      ix <- (models$Scenario == s) & (models$N_axes_environment == k) &
        (if (h == "H1_joint") models$Hypothesis == "H1_joint" else models$Hypothesis %in% c("H2", "H3"))
      models$BH_adjusted_p[ix] <- p.adjust(models$P_value[ix], method = "BH")
    }
  }
  write_out(models, "S4_08_dbRDA_35_36_three_FAMD_scenarios.csv")
  write_out(do.call(rbind, pcoa_rows), "S4_09_PCoA_inertia.csv")
  city_tests <- do.call(rbind, city_rows)
  city_tests$BH_adjusted_p <- NA_real_
  for (s in unique(city_tests$Scenario)) {
    idx <- city_tests$Scenario == s
    city_tests$BH_adjusted_p[idx] <- p.adjust(city_tests$P_value[idx], method = "BH")
  }
  write_out(city_tests, "S4_10_city_PERMANOVA.csv")
  
  # Figure S3: three scenario panels with Vítkovice Steel highlighted.
  plot_data <- do.call(rbind, lapply(names(fits), function(s) {
    d <- fits[[s]]$scores
    d$Plot_label <- switch(s, A_36_with_industrial = "A: 36 sites + industrial",
                           B_36_without_industrial = "B: 36 sites - industrial",
                           C_35_without_industrial = "C: 35 sites - industrial")
    d$Vítkovice <- ifelse(d$Site_id == TARGET, "Vítkovice Steel", "Other sites")
    d
  }))
  fig <- ggplot(plot_data, aes(EnvPC1, EnvPC2)) +
    geom_hline(yintercept = 0, colour = "grey82", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey82", linewidth = 0.3) +
    geom_point(aes(colour = Vítkovice), size = 2.4, alpha = 0.9) +
    scale_colour_manual(values = c("Other sites" = "#777777", "Vítkovice Steel" = "#C44E36")) +
    facet_wrap(~ Plot_label, nrow = 1) +
    theme_classic(base_size = 13) +
    theme(legend.position = "bottom") +
    labs(x = "FAMD axis 1 (scenario-specific)", y = "FAMD axis 2 (scenario-specific)",
         colour = NULL)
  ggsave(file.path(out_dir, "Figure S3.png"), plot = fig,
         width = 30, height = 12, units = "cm", dpi = 600)
  
  cat("\nS4 completed. Output directory:\n", out_dir, "\n", sep = "")
  cat("\nVítkovice contribution (%):\n")
  print(contribution, row.names = FALSE)
  cat("\nProcrustes comparisons:\n")
  print(do.call(rbind, procrustes), row.names = FALSE)
  cat("\nPrimary (2 environmental axes) dbRDA:\n")
  print(models[models$N_axes_environment == 2,
               c("Scenario", "Hypothesis", "Response", "Adjusted_R2", "P_value", "BH_adjusted_p")],
        row.names = FALSE)
  
})
