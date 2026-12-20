# 05 – Sensitivity of environmental and cross-taxon associations to FAMD / PCoA axis counts
# Run AFTER scripts 00, 01 and 04, in the SAME R session.
# This script does not change the primary models or Figures 1–4.
# H1 and H2 identify the manuscript hypotheses; H3 is the exploratory
# butterfly–bird association. Internal identifiers are retained for compatibility.

library(FactoMineR)
library(vegan)
library(permute)

required <- c("X", "famd", "scores", "comm", "output_dir")
missing <- required[!vapply(required, exists, logical(1), inherits = TRUE)]
if (length(missing)) stop("Missing objects: ", paste(missing, collapse = ", "))
if (!exists("SEED")) SEED <- 1234L
if (!exists("PERMUTATIONS")) PERMUTATIONS <- 9999L
if (!is.numeric(PERMUTATIONS) || length(PERMUTATIONS) != 1L ||
    !is.finite(PERMUTATIONS) || PERMUTATIONS < 999) stop("Invalid PERMUTATIONS")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Compare one block at a time; changing all blocks together confounds interpretation.
axis_counts <- 2:4
n <- nrow(scores)
if (n != 35L || nrow(X) != n) stop("Expected 35 matching sites")
if (!all(c("City", "Site_name", "EnvPC1", "EnvPC2") %in% names(scores)))
  stop("scores lacks required columns")
if (!all(c("plants", "butterflies", "birds") %in% names(comm)))
  stop("comm lacks required taxa")
if (any(vapply(comm, nrow, integer(1)) != n)) stop("Community row count mismatch")
if (anyNA(scores$City) || anyNA(scores$Site_name) ||
    any(!nzchar(trimws(as.character(scores$City)))) ||
    any(!nzchar(trimws(as.character(scores$Site_name))))) stop("Invalid site IDs")

# Recompute FAMD with enough axes, using exactly the active variables of script 01.
set.seed(SEED)
famd_sens <- FactoMineR::FAMD(X, ncp = max(axis_counts), graph = FALSE)
env_coord <- as.matrix(famd_sens$ind$coord[, seq_len(max(axis_counts)), drop = FALSE])
colnames(env_coord) <- paste0("Env", seq_len(ncol(env_coord)))

# Verify that the first two FAMD axes match the original analysis.
old <- as.matrix(scores[, c("EnvPC1", "EnvPC2")])
if (!isTRUE(all.equal(unname(env_coord[, 1:2]), unname(old),
                      tolerance = 1e-5, check.attributes = FALSE))) {
  stop("FAMD axes differ from script 01. Re-run 01 and 04 with unchanged data.")
}

# PCoA axes use binary Jaccard distances and the same Lingoes correction as 04.
pcoa_coord <- list()
pcoa_inertia <- list()
for (g in c("plants", "butterflies", "birds")) {
  y <- as.matrix(comm[[g]])
  if (anyNA(y) || any(!y %in% c(0, 1)) || any(rowSums(y) == 0))
    stop("Invalid binary community matrix: ", g)
  ord <- vegan::wcmdscale(vegan::vegdist(y, method = "jaccard", binary = TRUE),
                          k = max(axis_counts), eig = TRUE, add = "lingoes")
  xy <- as.matrix(ord$points)
  if (ncol(xy) < max(axis_counts)) stop("Insufficient PCoA axes: ", g)
  colnames(xy) <- paste0(g, seq_len(ncol(xy)))
  pcoa_coord[[g]] <- xy
  positive <- ord$eig[is.finite(ord$eig) & ord$eig > 0]
  if (length(positive) < max(axis_counts)) stop("Insufficient positive eigenvalues: ", g)
  pcoa_inertia[[g]] <- data.frame(
    Block = g, Axes = axis_counts,
    Cumulative_inertia_pct = vapply(axis_counts, function(k)
      100 * sum(positive[seq_len(k)]) / sum(positive), numeric(1))
  )
}

inertia <- do.call(rbind, c(list(data.frame(
  Block = "environment", Axes = axis_counts,
  Cumulative_inertia_pct = cumsum(famd_sens$eig[, 2])[axis_counts]
)), pcoa_inertia))
rownames(inertia) <- NULL

model_data <- data.frame(City = factor(scores$City))
model_data <- cbind(model_data, as.data.frame(env_coord))
model_data <- cbind(model_data,
                    as.data.frame(pcoa_coord$plants),
                    as.data.frame(pcoa_coord$butterflies))

axis_names <- function(prefix, k) paste0(prefix, seq_len(k))

# Formula's response matrix is bound in the local function environment.
fit_test <- function(response, predictors, conditioned = character()) {
  if (!length(predictors)) stop("No predictors")
  rhs <- c(predictors, if (length(conditioned))
    paste0("Condition(", paste(conditioned, collapse = " + "), ")"))
  f <- stats::as.formula(paste("response ~", paste(rhs, collapse = " + ")),
                         env = environment())
  m <- vegan::dbrda(f, data = model_data, distance = "jaccard",
                    binary = TRUE, add = "lingoes")
  set.seed(SEED)
  perm <- permute::how(nperm = PERMUTATIONS, blocks = model_data$City,
                       within = permute::Within(type = "free"))
  test <- stats::anova(m, permutations = perm)
  r2 <- vegan::RsquareAdj(m)
  c(P_value = as.numeric(test$`Pr(>F)`[1]),
    Pseudo_F = as.numeric(test$F[1]),
    R2 = unname(r2$r.squared),
    Adjusted_R2 = unname(r2$adj.r.squared))
}

rows <- list()
add <- function(hypothesis, response_group, changed_block, k_env, k_plant, k_butterfly) {
  env <- axis_names("Env", k_env)
  plant <- axis_names("plants", k_plant)
  butterfly <- axis_names("butterflies", k_butterfly)
  if (hypothesis == "H1") {
    predictors <- env
    conditioned <- character()
  } else if (hypothesis == "H2") {
    predictors <- plant
    conditioned <- env
  } else if (hypothesis == "H3") {
    predictors <- butterfly
    conditioned <- c(env, plant)
  } else stop("Invalid hypothesis")
  result <- fit_test(comm[[response_group]], predictors, unique(c(conditioned, "City")))
  rows[[length(rows) + 1L]] <<- data.frame(
    Hypothesis = hypothesis, Response = response_group,
    Changed_block = changed_block,
    Env_axes = k_env, Plant_axes = if (hypothesis == "H1") NA_integer_ else k_plant,
    Butterfly_axes = if (hypothesis != "H3") NA_integer_ else k_butterfly,
    N_model_terms = length(predictors) + length(conditioned),
    P_value = unname(result["P_value"]),
    Pseudo_F = unname(result["Pseudo_F"]),
    R2 = unname(result["R2"]),
    Adjusted_R2 = unname(result["Adjusted_R2"])
  )
}

# Two-axis reference models, then vary one ordination block at a time.
# The other blocks remain fixed at two axes, including conditioning variables.
for (g in c("plants", "butterflies", "birds")) {
  for (k in axis_counts) add("H1", g, "environment", k, 2, 2)
}
for (g in c("butterflies", "birds")) {
  for (k in axis_counts) add("H2", g, "environment", k, 2, 2)
  for (k in axis_counts[axis_counts > 2]) add("H2", g, "plants", 2, k, 2)
}
for (k in axis_counts) add("H3", "birds", "environment", k, 2, 2)
for (k in axis_counts[axis_counts > 2]) add("H3", "birds", "plants", 2, k, 2)
for (k in axis_counts[axis_counts > 2]) add("H3", "birds", "butterflies", 2, 2, k)

sensitivity <- do.call(rbind, rows)
rownames(sensitivity) <- NULL

# Use the primary results from script 04 as the authoritative two-axis baseline.
# The sensitivity script independently refits ordinations/models and permutation
# p-values can differ slightly. Do not report two values for the same baseline.
# Prefer the exact in-memory results created by script 04 in this R session.
# This avoids delimiter, decimal-mark and stale-CSV issues.
needed <- c("Hypothesis", "Response", "P_value", "FDR_BH", "Pseudo_F", "Adjusted_R2", "R2")
if (exists("results", inherits = TRUE) &&
    is.data.frame(results) && all(needed %in% names(results))) {
  main <- as.data.frame(results)
} else {
  main_file <- file.path(output_dir, "04_dbRDA_hypothesis_tests.csv")
  if (!file.exists(main_file)) stop("Run script 04 first: missing ", main_file)
  main <- tryCatch(read.csv(main_file, stringsAsFactors = FALSE),
                   error = function(e) NULL)
  if (is.null(main) || !all(needed %in% names(main))) {
    main <- tryCatch(read.csv2(main_file, stringsAsFactors = FALSE),
                     error = function(e) NULL)
  }
  if (is.null(main) || !all(needed %in% names(main)))
    stop("Cannot read primary script 04 results. Run script 04 in the same R session.")
}
# Validate numeric columns BEFORE overwriting any sensitivity results.
for (nm in c("P_value", "FDR_BH", "Pseudo_F", "R2", "Adjusted_R2")) {
  if (is.factor(main[[nm]])) main[[nm]] <- as.character(main[[nm]])
  if (is.character(main[[nm]])) {
    main[[nm]] <- suppressWarnings(as.numeric(gsub(",", ".", main[[nm]], fixed = TRUE)))
  }
}
main$Hypothesis[main$Hypothesis == "H1_joint"] <- "H1"
primary <- main[main$Hypothesis %in% c("H1", "H2", "H3"), ]
if (nrow(primary) != 6L || anyDuplicated(paste(primary$Hypothesis, primary$Response)))
  stop("Expected exactly six primary models in script 04 output")
for (nm in c("P_value", "FDR_BH", "Pseudo_F", "R2", "Adjusted_R2")) {
  if (any(!is.finite(primary[[nm]]))) {
    bad <- which(!is.finite(primary[[nm]]))
    stop("Invalid script 04 ", nm, " for: ",
         paste(paste(primary$Hypothesis[bad], primary$Response[bad], sep = "/"), collapse = ", "),
         ". Re-run script 04 and check its results object.")
  }
}

base_idx <- which(sensitivity$Changed_block == "environment" & sensitivity$Env_axes == 2L)
if (length(base_idx) != 6L) stop("Expected six baseline rows in script 05")
ref_idx <- match(paste(sensitivity$Hypothesis[base_idx], sensitivity$Response[base_idx]),
                 paste(primary$Hypothesis, primary$Response))
if (anyNA(ref_idx)) stop("Baseline models do not match script 04")
# Record independently computed baseline values for an audit before replacing them.
sensitivity$Independent_baseline_P <- NA_real_
sensitivity$Independent_baseline_P[base_idx] <- sensitivity$P_value[base_idx]
for (nm in c("P_value", "Pseudo_F", "R2", "Adjusted_R2")) {
  sensitivity[[nm]][base_idx] <- as.numeric(primary[[nm]][ref_idx])
}
if (any(abs(sensitivity$Independent_baseline_P[base_idx] - sensitivity$P_value[base_idx]) > 1e-10))
  message("Note: independently refitted baseline permutation p-values differed slightly; primary script 04 values used in Table S2.")

# BH correction within each scenario: three environmental tests and three
# cross-taxon tests (two H2 associations plus the exploratory H3 association).
# When only butterfly axes vary, the two unchanged H2 p-values are included
# in the three-test correction family.
sensitivity$P_BH_within_scenario <- NA_real_
sensitivity$Scenario <- NA_character_
for (block in c("environment", "plants", "butterflies")) {
  idx_block <- which(sensitivity$Changed_block == block)
  axis_col <- switch(block, environment = "Env_axes",
                     plants = "Plant_axes", butterflies = "Butterfly_axes")
  sensitivity$Scenario[idx_block] <- paste0(block, "_", sensitivity[[axis_col]][idx_block])
}
if (anyNA(sensitivity$Scenario)) {
  stop("Scenario assignment failed at rows: ",
       paste(which(is.na(sensitivity$Scenario)), collapse = ", "))
}
if (anyNA(sensitivity$P_value)) {
  bad <- which(is.na(sensitivity$P_value))
  stop("Missing raw permutation p-values for: ",
       paste(paste(sensitivity$Hypothesis[bad], sensitivity$Response[bad],
                   sensitivity$Scenario[bad], sep = "/"), collapse = ", "))
}

for (k in axis_counts) {
  idx <- which(sensitivity$Hypothesis == "H1" &
                 sensitivity$Changed_block == "environment" &
                 sensitivity$Env_axes == k)
  if (length(idx) != 3L) stop("Expected three H1 models for environment axes = ", k)
  sensitivity$P_BH_within_scenario[idx] <- p.adjust(sensitivity$P_value[idx], "BH")
}
base_h2 <- which(sensitivity$Hypothesis == "H2" & sensitivity$Scenario == "environment_2")
if (length(base_h2) != 2L) stop("Expected two baseline H2 tests")
for (scenario in unique(sensitivity$Scenario[sensitivity$Hypothesis %in% c("H2", "H3")])) {
  idx <- which(sensitivity$Hypothesis %in% c("H2", "H3") & sensitivity$Scenario == scenario)
  if (startsWith(scenario, "butterflies_")) {
    if (length(idx) != 1L || sensitivity$Hypothesis[idx] != "H3")
      stop("Expected one H3 test for ", scenario)
    sensitivity$P_BH_within_scenario[idx] <-
      p.adjust(c(sensitivity$P_value[base_h2], sensitivity$P_value[idx]), "BH")[3]
  } else {
    if (length(idx) != 3L || sum(sensitivity$Hypothesis[idx] == "H2") != 2L ||
        sum(sensitivity$Hypothesis[idx] == "H3") != 1L)
      stop("Expected two H2 and one H3 model for ", scenario)
    sensitivity$P_BH_within_scenario[idx] <- p.adjust(sensitivity$P_value[idx], "BH")
  }
}
if (anyNA(sensitivity$P_BH_within_scenario)) {
  bad <- which(is.na(sensitivity$P_BH_within_scenario))
  stop("Missing BH adjustment for: ",
       paste(paste(sensitivity$Hypothesis[bad], sensitivity$Response[bad],
                   sensitivity$Scenario[bad], sep = "/"), collapse = ", "))
}
# Verify the baseline matches script 04, including the BH values.
expected <- as.numeric(primary$FDR_BH[ref_idx])
if (!isTRUE(all.equal(unname(sensitivity$P_BH_within_scenario[base_idx]),
                      unname(expected), tolerance = 1e-10))) {
  stop("Primary BH values in script 04 are inconsistent with the declared test families")
}

# Compare each sensitivity result to the exact two-axis reference model.
# The existing significance-change columns use raw p-values, not BH-adjusted
# p-values. Manuscript interpretation and Table S2 use adjusted p-values.
base <- sensitivity[sensitivity$Env_axes == 2 &
                      (is.na(sensitivity$Plant_axes) | sensitivity$Plant_axes == 2) &
                      (is.na(sensitivity$Butterfly_axes) | sensitivity$Butterfly_axes == 2), ]
base <- base[!duplicated(paste(base$Hypothesis, base$Response)), ]
idx <- match(paste(sensitivity$Hypothesis, sensitivity$Response),
             paste(base$Hypothesis, base$Response))
sensitivity$Baseline_P <- base$P_value[idx]
sensitivity$Baseline_Adjusted_R2 <- base$Adjusted_R2[idx]
sensitivity$Delta_Adjusted_R2 <- sensitivity$Adjusted_R2 - sensitivity$Baseline_Adjusted_R2
sensitivity$Significant_raw_005 <- sensitivity$P_value < 0.05
sensitivity$Baseline_significant_raw_005 <- sensitivity$Baseline_P < 0.05
sensitivity$Significance_changed <- sensitivity$Significant_raw_005 !=
  sensitivity$Baseline_significant_raw_005

write.csv(inertia, file.path(output_dir, "05_axis_inertia.csv"), row.names = FALSE)
write.csv(sensitivity, file.path(output_dir, "05_ordination_sensitivity.csv"), row.names = FALSE)

cat("\n=== CUMULATIVE INERTIA OF 2, 3, 4 AXES (%) ===\n")
print(inertia, row.names = FALSE)
cat("\n=== AXIS-COUNT SENSITIVITY: ENVIRONMENTAL AND CROSS-TAXON ASSOCIATIONS ===\n")
print(sensitivity[, c("Hypothesis", "Response", "Changed_block",
                      "Env_axes", "Plant_axes", "Butterfly_axes",
                      "P_value", "P_BH_within_scenario", "Adjusted_R2", "Delta_Adjusted_R2",
                      "Significance_changed")], row.names = FALSE)
cat("\nOutputs: 05_axis_inertia.csv, 05_ordination_sensitivity.csv\n")
cat("Exploratory sensitivity only; no causal claims and no changes to Figures 1–4.\n")

# Export manuscript Table S2: adjusted R-squared, raw and BH-adjusted p-values.
s2 <- sensitivity
s2$Comparison <- ifelse(s2$Hypothesis == "H1", paste0("Environment–", s2$Response),
                        ifelse(s2$Hypothesis == "H2", paste0("Plants–", s2$Response), "Butterflies–birds"))
s2 <- s2[order(match(s2$Comparison, c("Environment–plants", "Environment–butterflies",
                                      "Environment–birds", "Plants–butterflies", "Plants–birds", "Butterflies–birds"))), ]
tab_s2 <- data.frame(Comparison = s2$Comparison, `Env. axes` = s2$Env_axes,
                     `Plant axes` = s2$Plant_axes, `Butterfly axes` = s2$Butterfly_axes,
                     `Adj. R²` = s2$Adjusted_R2, p = s2$P_value, `p (BH)` = s2$P_BH_within_scenario,
                     check.names = FALSE)
write.csv2(tab_s2, file.path(output_dir, "Table_S2_ordination_sensitivity.csv"),
           row.names = FALSE, na = "")
if (requireNamespace("openxlsx", quietly = TRUE)) {
  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "Table S2")
  openxlsx::writeData(wb, "Table S2", tab_s2)
  openxlsx::setColWidths(wb, "Table S2", cols = 1, widths = 30)
  openxlsx::setColWidths(wb, "Table S2", cols = 2:7, widths = 16)
  openxlsx::addStyle(wb, "Table S2", openxlsx::createStyle(numFmt = "0.0000"),
                     rows = 2:(nrow(tab_s2)+1), cols = 5:7, gridExpand = TRUE)
  openxlsx::saveWorkbook(wb, file.path(output_dir, "Table_S2_ordination_sensitivity.xlsx"),
                         overwrite = TRUE)
}
print(inertia[inertia$Axes == 2, ], row.names = FALSE)




# Legacy city-composition output retained for compatibility with downstream scripts.
# The manuscript's PERMANOVA and dispersion results are exported by script 04
# (04_city_PERMANOVA_dispersion.csv). This additional check uses bias-adjusted
# distances to city medians, unlike the dispersion test in script 04.
# Do not substitute its dispersion values for the manuscript results.
# Unrestricted permutations and Lingoes correction are retained.
city_results <- list()

for (g in names(comm)) {
  dis <- vegan::vegdist(comm[[g]], method = "jaccard", binary = TRUE)
  
  set.seed(SEED)
  perm <- vegan::adonis2(
    dis ~ City,
    data = meta,
    permutations = PERMUTATIONS,
    add = "lingoes"
  )
  
  n <- nrow(meta)
  k <- nlevels(meta$City)
  r2 <- as.numeric(perm$R2[1])
  adj_r2 <- 1 - (1 - r2) * (n - 1) / (n - k)
  
  dispersion <- vegan::betadisper(
    dis,
    group = meta$City,
    type = "median",
    bias.adjust = TRUE,
    add = "lingoes"
  )
  
  set.seed(SEED)
  dispersion_test <- vegan::permutest(
    dispersion, permutations = PERMUTATIONS
  )
  
  city_results[[g]] <- data.frame(
    Group = g,
    N_sites = n,
    N_cities = k,
    R2 = r2,
    Adjusted_R2 = adj_r2,
    Pseudo_F = as.numeric(perm$F[1]),
    P_value = as.numeric(perm$`Pr(>F)`[1]),
    Dispersion_F = as.numeric(dispersion_test$tab$F[1]),
    Dispersion_P = as.numeric(dispersion_test$tab$`Pr(>F)`[1])
  )
}

city_permanova <- do.call(rbind, city_results)
rownames(city_permanova) <- NULL

write.csv(
  city_permanova,
  file.path(output_dir, "04_city_PERMANOVA.csv"),
  row.names = FALSE
)

