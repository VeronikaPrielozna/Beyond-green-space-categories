# 07 – Sensitivity of community composition analyses to vascular plant abundance
# Run after scripts 00 and 01 in the same R session (scores, plants, butterflies, birds).
# Select Beyond_green_space_categories_data.xlsx when prompted.
# Reads the vascular_plants_abundance worksheet (Supplementary Material 5, Table S7).
# Main analyses remain unchanged. Outputs are written to output_dir.

suppressPackageStartupMessages({
  library(readxl)
  library(vegan)
  library(permute)
})

required <- c("scores", "plants", "butterflies", "birds")
missing <- required[!vapply(required, exists, logical(1), inherits = TRUE)]
if (length(missing)) stop("Run scripts 00 and 01 first. Missing: ", paste(missing, collapse = ", "))
if (!exists("output_dir") || !is.character(output_dir) || length(output_dir) != 1L) {
  output_dir <- file.path(getwd(), "results")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!exists("SEED")) SEED <- 1234L
if (!exists("PERMUTATIONS")) PERMUTATIONS <- 9999L

# Select the same analytical workbook used in script 00.
# Set this path directly to skip the file selection dialog.
plant_abundance_file <- NULL
if (is.null(plant_abundance_file)) plant_abundance_file <- file.choose()
abundance_sheet <- "vascular_plants_abundance"
if (!abundance_sheet %in% readxl::excel_sheets(plant_abundance_file)) {
  stop("Worksheet not found: ", abundance_sheet,
       ". Available worksheets: ", paste(readxl::excel_sheets(plant_abundance_file), collapse = ", "))
}
raw <- as.data.frame(readxl::read_excel(plant_abundance_file, sheet = abundance_sheet,
                                        .name_repair = "minimal"), check.names = FALSE)
needed <- c("City", "Site_name", "Species_name", "Abundance")
if (!all(needed %in% names(raw))) stop("Sheet vascular_plants_abundance must contain: ", paste(needed, collapse = ", "))
raw <- raw[, needed, drop = FALSE]

norm_id <- function(x) gsub("[[:space:]]+", "_", trimws(as.character(x)))
site_id <- function(d) paste(norm_id(d$City), norm_id(d$Site_name), sep = "::")
sc <- as.data.frame(scores, check.names = FALSE)
if (!all(c("City", "Site_name", "EnvPC1", "EnvPC2") %in% names(sc))) stop("Invalid scores object")
if (nrow(sc) != 35L || anyDuplicated(site_id(sc))) stop("Expected 35 distinct sites in scores")
ids <- site_id(sc)
if (any(grepl("^Ostrava::Vítkovice_Steel$", ids))) stop("Vítkovice Steel must be excluded")
if (any(!is.finite(as.matrix(sc[, c("EnvPC1", "EnvPC2")])))) stop("Invalid FAMD scores")

raw$City <- norm_id(raw$City)
raw$Site_name <- norm_id(raw$Site_name)
raw$Species_name <- trimws(as.character(raw$Species_name))
raw$Site_id <- site_id(raw)
raw <- raw[raw$Site_id %in% ids, , drop = FALSE]
if (!setequal(unique(raw$Site_id), ids)) {
  stop("The abundance worksheet does not include all 35 study sites: ",
       paste(setdiff(ids, unique(raw$Site_id)), collapse = ", "))
}
if (anyNA(raw$Species_name) || any(!nzchar(raw$Species_name))) stop("Missing species names")
raw$Abundance <- suppressWarnings(as.numeric(gsub(",", ".", as.character(raw$Abundance), fixed = TRUE)))
if (anyNA(raw$Abundance) || any(raw$Abundance <= 0)) stop("Missing or non-positive plant abundance")

# Report, do not silently modify, values outside the documented 1/1.5/2/2.5/3 scale.
expected_scores <- c(1, 1.5, 2, 2.5, 3)
out_of_scale <- raw[!raw$Abundance %in% expected_scores,
                    c("City", "Site_name", "Species_name", "Abundance"), drop = FALSE]
write.csv(out_of_scale, file.path(output_dir, "07_abundance_values_to_verify.csv"), row.names = FALSE)
if (nrow(out_of_scale)) {
  warning(nrow(out_of_scale), " abundance value(s) outside expected classes; retained unchanged. See 07_abundance_values_to_verify.csv")
}

# Duplicate site/species rows cannot be summed because classes are semi-quantitative.
key <- paste(raw$Site_id, raw$Species_name, sep = "###")
if (anyDuplicated(key)) {
  stop("Duplicate site-species combinations in the abundance worksheet: investigate before analysis")
}
species <- sort(unique(raw$Species_name))
plant_abundance <- matrix(0, nrow = length(ids), ncol = length(species),
                          dimnames = list(ids, species))
plant_abundance[cbind(match(raw$Site_id, ids), match(raw$Species_name, species))] <- raw$Abundance
if (any(rowSums(plant_abundance) == 0)) stop("Empty plant site")

# Read binary community matrices and make sure the abundance source reproduces
# the exact same plant occurrences as the manuscript's primary 0/1 input.
read_binary <- function(x, group) {
  d <- as.data.frame(x, check.names = FALSE)
  if (!all(c("City", "Site_name") %in% names(d)) ||
      nrow(d) != length(ids) || anyDuplicated(site_id(d)) ||
      !setequal(site_id(d), ids)) stop("Site mismatch: ", group)
  d <- d[match(ids, site_id(d)), , drop = FALSE]
  taxa <- setdiff(names(d), c("City", "Site_name"))
  mat <- sapply(d[taxa], function(x) suppressWarnings(as.numeric(gsub(",", ".", as.character(x), fixed = TRUE))))
  mat <- as.matrix(mat)
  if (anyNA(mat) || any(!mat %in% c(0, 1))) stop("Invalid 0/1 input: ", group)
  rownames(mat) <- ids
  mat <- mat[, colSums(mat) > 0, drop = FALSE]
  if (any(rowSums(mat) == 0)) stop("Empty community: ", group)
  mat
}
plant_binary <- read_binary(plants, "plants")
butterfly_binary <- read_binary(butterflies, "butterflies")
bird_binary <- read_binary(birds, "birds")
from_abundance <- (plant_abundance > 0) * 1
if (!setequal(colnames(from_abundance), colnames(plant_binary))) {
  stop("Abundance worksheet taxon names differ from the original binary plant matrix. Only in the abundance worksheet: ",
       paste(head(setdiff(colnames(from_abundance), colnames(plant_binary)), 10), collapse = ", "),
       "; only in original: ",
       paste(head(setdiff(colnames(plant_binary), colnames(from_abundance)), 10), collapse = ", "))
}
from_abundance <- from_abundance[, colnames(plant_binary), drop = FALSE]
if (!identical(unname(from_abundance), unname(plant_binary))) {
  mismatch <- which(from_abundance != plant_binary, arr.ind = TRUE)
  diagnostic <- data.frame(Site = rownames(from_abundance)[mismatch[, 1]],
                           Species = colnames(from_abundance)[mismatch[, 2]],
                           Abundance_presence = from_abundance[mismatch],
                           Primary_presence = plant_binary[mismatch])
  write.csv(diagnostic, file.path(output_dir, "07_presence_mismatches.csv"), row.names = FALSE)
  stop("Abundance worksheet and primary plant presence differ; see 07_presence_mismatches.csv")
}

# For both scenarios, butterflies and birds remain binary Jaccard responses.
# Plant presence uses binary Jaccard; semi-quantitative plant scores use Bray-Curtis.
# Each plant dissimilarity is separately Lingoes-corrected for dbRDA/PCoA.
distance_plant <- list(
  Presence_absence = vegan::vegdist(plant_binary, method = "jaccard", binary = TRUE),
  Abundance = vegan::vegdist(plant_abundance, method = "bray")
)
distance_butterflies <- vegan::vegdist(butterfly_binary, method = "jaccard", binary = TRUE)
distance_birds <- vegan::vegdist(bird_binary, method = "jaccard", binary = TRUE)
meta_base <- data.frame(City = factor(sc$City), EnvPC1 = as.numeric(sc$EnvPC1),
                        EnvPC2 = as.numeric(sc$EnvPC2))
city_perm <- permute::how(nperm = PERMUTATIONS, blocks = meta_base$City,
                          within = permute::Within(type = "free"))

# Fit a distance-based RDA using the same conditional terms as script 04.
fit_test <- function(distance_object, terms, conditioning, data) {
  rhs <- c(terms, paste0("Condition(", paste(conditioning, collapse = " + "), ")"))
  f <- as.formula(paste("distance_object ~", paste(rhs, collapse = " + ")),
                  env = environment())
  mod <- vegan::dbrda(f, data = data, add = "lingoes")
  set.seed(SEED)
  a <- anova(mod, permutations = city_perm)
  adj <- vegan::RsquareAdj(mod)$adj.r.squared
  data.frame(Adjusted_R2 = unname(adj), Pseudo_F = as.numeric(a$F[1]),
             P_value = as.numeric(a$`Pr(>F)`[1]))
}

rows <- list()
pcoa_rows <- list()
for (scenario in names(distance_plant)) {
  dp <- distance_plant[[scenario]]
  ord <- vegan::wcmdscale(dp, k = 2L, eig = TRUE, add = "lingoes")
  coords <- as.matrix(ord$points)
  if (ncol(coords) < 2L || anyNA(coords)) stop("Plant PCoA failed: ", scenario)
  eig <- ord$eig[is.finite(ord$eig) & ord$eig > 0]
  pcoa_rows[[scenario]] <- data.frame(Scenario = scenario,
                                      Plant_PCoA1_pct = 100 * eig[1] / sum(eig),
                                      Plant_PCoA2_pct = 100 * eig[2] / sum(eig),
                                      Plant_PCoA1_2_pct = 100 * sum(eig[1:2]) / sum(eig))
  md <- transform(meta_base, Plant1 = coords[, 1], Plant2 = coords[, 2])
  specs <- list(
    list("H1", "Environment–plants", dp, c("EnvPC1", "EnvPC2"), "City"),
    list("H1", "Environment–butterflies", distance_butterflies, c("EnvPC1", "EnvPC2"), "City"),
    list("H1", "Environment–birds", distance_birds, c("EnvPC1", "EnvPC2"), "City"),
    list("H2_H3", "Plants–butterflies", distance_butterflies, c("Plant1", "Plant2"), c("EnvPC1", "EnvPC2", "City")),
    list("H2_H3", "Plants–birds", distance_birds, c("Plant1", "Plant2"), c("EnvPC1", "EnvPC2", "City")),
    list("H2_H3", "Butterflies–birds", distance_birds, c("Butterfly1", "Butterfly2"), c("EnvPC1", "EnvPC2", "Plant1", "Plant2", "City"))
  )
  butterfly_ord <- vegan::wcmdscale(distance_butterflies, k = 2L, eig = TRUE, add = "lingoes")
  md$Butterfly1 <- butterfly_ord$points[, 1]
  md$Butterfly2 <- butterfly_ord$points[, 2]
  for (sp in specs) {
    test <- fit_test(sp[[3]], sp[[4]], sp[[5]], md)
    rows[[length(rows) + 1L]] <- cbind(Scenario = scenario, Family = sp[[1]],
                                       Comparison = sp[[2]], test)
  }
}
# BH correction within each data representation: three environmental tests and
# three cross-taxon tests (two H2 tests and the exploratory butterfly–bird test).
# The legacy H2_H3 identifier is retained for compatibility with earlier exports.
result <- do.call(rbind, rows)
result$P_BH <- NA_real_
for (scenario in unique(result$Scenario)) for (family in unique(result$Family)) {
  sel <- result$Scenario == scenario & result$Family == family
  result$P_BH[sel] <- p.adjust(result$P_value[sel], method = "BH")
}
rownames(result) <- NULL
write.csv(result, file.path(output_dir, "07_plant_abundance_all_tests.csv"), row.names = FALSE)
write.csv(do.call(rbind, pcoa_rows),
          file.path(output_dir, "07_plant_abundance_PCoA_variance.csv"), row.names = FALSE)

# Table S7 (Supplementary Material 5): the four associations that involve
# either the plant community as response or plant PCoA as a conditioning/predictor block.
keep <- result$Comparison %in% c("Environment–plants", "Plants–butterflies",
                                 "Plants–birds", "Butterflies–birds")
comp <- result[keep, c("Scenario", "Comparison", "Adjusted_R2", "Pseudo_F", "P_value", "P_BH")]
write.csv(comp, file.path(output_dir, "07_Table_S7_abundance_sensitivity.csv"), row.names = FALSE)
cat("\nPlant abundance sensitivity – complete tests:\n")
print(result, row.names = FALSE)
cat("\nPlant PCoA explained variation:\n")
print(do.call(rbind, pcoa_rows), row.names = FALSE)
cat("\nOutputs saved in: ", normalizePath(output_dir), "\n", sep = "")
