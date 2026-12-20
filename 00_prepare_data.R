# 00 | Data import and validation
# Primary: 35 sites, 6 cities, 3 taxonomic groups
# Original 36-site data retained for a separate sensitivity analysis.

library(readxl)

# -------------------------------------------------------------------------
# 1. Global settings
# -------------------------------------------------------------------------

SEED <- 1234L
PERMUTATIONS <- 9999L

set.seed(SEED)

# Select the analytical Excel workbook.
input_file <- file.choose()
input_dir <- dirname(input_file)

input_sheets <- c(
  environment = "enviro_data",
  birds = "birds",
  butterflies = "butterflies",
  plants = "vascular_plants"
)

missing_sheets <- setdiff(input_sheets, readxl::excel_sheets(input_file))
if (length(missing_sheets)) {
  stop("Missing sheets: ", paste(missing_sheets, collapse = ", "),
       call. = FALSE)
}

output_dir <- file.path(input_dir, "results_35_sites")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# -------------------------------------------------------------------------
# 2. Helper functions
# -------------------------------------------------------------------------

as_number <- function(x) {
  if (is.numeric(x)) return(as.numeric(x))
  
  suppressWarnings(
    as.numeric(
      gsub(
        ",", ".",
        trimws(as.character(x)),
        fixed = TRUE
      )
    )
  )
}

site_key <- function(x) {
  paste(x$City, x$Site_name, sep = "::")
}

# Restricted permutations for city sensitivity analyses.
# Primary permutation models restrict permutations within city.

make_city_permutations <- function(city) {
  
  if (!requireNamespace("permute", quietly = TRUE)) {
    stop(
      "Package 'permute' is required for city sensitivity analyses.",
      call. = FALSE
    )
  }
  
  city <- factor(city)
  
  if (anyNA(city)) {
    stop("Missing city identifiers.", call. = FALSE)
  }
  
  if (any(table(city) < 2L)) {
    stop(
      "Each city must contain at least two sites.",
      call. = FALSE
    )
  }
  
  permute::how(
    nperm = PERMUTATIONS,
    blocks = city,
    within = permute::Within(type = "free")
  )
}

write_result <- function(x, filename) {
  
  write.csv(
    x,
    file = file.path(output_dir, filename),
    row.names = FALSE,
    na = ""
  )
}

# -------------------------------------------------------------------------
# 3. Read Excel sheets
# -------------------------------------------------------------------------

read_analysis_sheet <- function(sheet_name) {
  path <- input_file
  
  if (!sheet_name %in% readxl::excel_sheets(path)) {
    stop(
      "Missing sheet '", sheet_name,
      "' in ", sheet_name,
      call. = FALSE
    )
  }
  
  preview <- suppressMessages(
    readxl::read_excel(
      path,
      sheet = sheet_name,
      col_names = FALSE,
      n_max = 10,
      na = c("", "NA", "N/A"),
      .name_repair = "minimal"
    )
  )
  
  if (ncol(preview) < 2L) {
    stop("Invalid sheet: ", sheet_name, call. = FALSE)
  }
  
  header <- which(
    vapply(seq_len(nrow(preview)), function(i) {
      
      identical(
        trimws(as.character(preview[[1]][i])),
        "City"
      ) &&
        identical(
          trimws(as.character(preview[[2]][i])),
          "Site_name"
        )
      
    }, logical(1))
  )
  
  if (length(header) != 1L) {
    stop(
      "Cannot identify City / Site_name header in ",
      sheet_name,
      call. = FALSE
    )
  }
  
  # Preserve original column names so duplicates can be detected.
  dat <- suppressMessages(
    readxl::read_excel(
      path,
      sheet = sheet_name,
      skip = header - 1L,
      na = c("", "NA", "N/A"),
      .name_repair = "minimal"
    )
  )
  
  dat <- as.data.frame(
    dat,
    check.names = FALSE
  )
  
  # Remove completely empty rows and columns.
  is_empty <- function(x) {
    is.na(x) | trimws(as.character(x)) == ""
  }
  
  empty_cols <- vapply(
    dat,
    function(x) all(is_empty(x)),
    logical(1)
  )
  
  dat <- dat[, !empty_cols, drop = FALSE]
  
  if (ncol(dat) < 2L) {
    stop("Insufficient columns in ", sheet_name)
  }
  
  # Check column names before any automatic renaming.
  column_names <- trimws(names(dat))
  
  if (anyNA(column_names) ||
      any(!nzchar(column_names))) {
    stop(
      "Missing column names in ",
      sheet_name,
      call. = FALSE
    )
  }
  
  if (anyDuplicated(column_names)) {
    stop(
      "Duplicate column names in ",
      sheet_name, ": ",
      paste(
        unique(column_names[duplicated(column_names)]),
        collapse = ", "
      ),
      call. = FALSE
    )
  }
  
  names(dat) <- column_names
  
  if (!identical(names(dat)[1:2], c("City", "Site_name"))) {
    stop(
      "First two columns must be City and Site_name in ",
      sheet_name,
      call. = FALSE
    )
  }
  
  # Remove only fully empty rows.
  empty_rows <- apply(
    dat,
    1,
    function(x) all(is.na(x) | trimws(as.character(x)) == "")
  )
  
  dat <- dat[!empty_rows, , drop = FALSE]
  
  # Standardize identifiers.
  for (nm in c("City", "Site_name")) {
    
    dat[[nm]] <- gsub(
      "[[:space:]]+",
      "_",
      trimws(as.character(dat[[nm]]))
    )
    
    if (anyNA(dat[[nm]]) ||
        any(!nzchar(dat[[nm]]))) {
      stop(
        "Missing ", nm,
        " in ", sheet_name,
        call. = FALSE
      )
    }
  }
  
  rownames(dat) <- NULL
  
  # Check duplicate sites.
  key <- site_key(dat)
  
  if (anyDuplicated(key)) {
    stop(
      "Duplicate sites in ",
      sheet_name, ": ",
      paste(unique(key[duplicated(key)]), collapse = ", "),
      call. = FALSE
    )
  }
  
  if (nrow(dat) != 36L) {
    stop(
      "Expected 36 sites in ",
      sheet_name,
      "; found ", nrow(dat),
      call. = FALSE
    )
  }
  
  # Check six cities.
  if (length(unique(dat$City)) != 6L) {
    stop(
      "Expected 6 cities in ",
      sheet_name,
      "; found ", length(unique(dat$City)),
      call. = FALSE
    )
  }
  
  dat
}

# -------------------------------------------------------------------------
# 4. Read species presence/absence data
# -------------------------------------------------------------------------

read_species_sheet <- function(sheet_name) {
  
  dat <- read_analysis_sheet(sheet_name)
  
  taxa <- setdiff(
    names(dat),
    c("City", "Site_name")
  )
  
  if (!length(taxa)) {
    stop(
      "No species columns in ",
      sheet_name,
      call. = FALSE
    )
  }
  
  values <- lapply(dat[taxa], as_number)
  
  invalid <- vapply(
    values,
    function(x) {
      anyNA(x) || any(!x %in% c(0, 1))
    },
    logical(1)
  )
  
  if (any(invalid)) {
    stop(
      "Invalid or missing 0/1 values in ",
      sheet_name, ": ",
      paste(names(values)[invalid], collapse = ", "),
      call. = FALSE
    )
  }
  
  dat[taxa] <- values
  
  # Detect species absent from all sites.
  absent_species <- taxa[
    colSums(dat[taxa]) == 0
  ]
  
  if (length(absent_species)) {
    warning(
      "Removing species absent from all sites in ",
      sheet_name, ": ",
      paste(absent_species, collapse = ", "),
      call. = FALSE
    )
    
    dat <- dat[
      ,
      !names(dat) %in% absent_species,
      drop = FALSE
    ]
  }
  
  taxa <- setdiff(
    names(dat),
    c("City", "Site_name")
  )
  
  if (length(taxa) < 2L) {
    stop(
      "Fewer than two recorded species in ",
      sheet_name,
      call. = FALSE
    )
  }
  
  # Empty sites are incompatible with the intended
  # binary Jaccard community analyses.
  empty_sites <- rowSums(dat[taxa]) == 0
  
  if (any(empty_sites)) {
    stop(
      "Sites without recorded species in ",
      sheet_name, ": ",
      paste(site_key(dat)[empty_sites], collapse = ", "),
      call. = FALSE
    )
  }
  
  dat
}

# -------------------------------------------------------------------------
# 5. Import datasets
# -------------------------------------------------------------------------

environment <- read_analysis_sheet(
  input_sheets[["environment"]]
)

birds <- read_species_sheet(
  input_sheets[["birds"]]
)

butterflies <- read_species_sheet(
  input_sheets[["butterflies"]]
)

plants <- read_species_sheet(
  input_sheets[["plants"]]
)

# -------------------------------------------------------------------------
# 5a. Define the primary 35-site dataset
# -------------------------------------------------------------------------

# Preserve the original survey data for a future 36-site sensitivity analysis.
source_data_36 <- list(
  environment = environment,
  birds = birds,
  butterflies = butterflies,
  plants = plants
)

excluded_city <- "Ostrava"
excluded_site <- "Vítkovice_Steel"

for (dataset_name in names(source_data_36)) {
  dat <- source_data_36[[dataset_name]]
  excluded <- dat$City == excluded_city & dat$Site_name == excluded_site
  
  if (sum(excluded) != 1L) {
    stop("The excluded site must occur exactly once in ", dataset_name,
         "; found ", sum(excluded), call. = FALSE)
  }
  
  dat <- dat[!excluded, , drop = FALSE]
  if (nrow(dat) != 35L) {
    stop("Expected 35 primary sites in ", dataset_name, call. = FALSE)
  }
  rownames(dat) <- NULL
  assign(dataset_name, dat, envir = .GlobalEnv)
}

# Species recorded only at the excluded site must not remain as zero-only
# columns in the reduced community matrices. This does not change richness.
remove_zero_only_species <- function(dat, dataset_name) {
  species <- setdiff(names(dat), c("City", "Site_name"))
  absent <- species[colSums(dat[, species, drop = FALSE]) == 0L]
  if (length(absent)) {
    cat("Species absent from the primary 35 sites in ", dataset_name,
        ": ", length(absent), "\n", sep = "")
    dat <- dat[, !names(dat) %in% absent, drop = FALSE]
  }
  dat
}

birds <- remove_zero_only_species(birds, "birds")
butterflies <- remove_zero_only_species(butterflies, "butterflies")
plants <- remove_zero_only_species(plants, "plants")

write_result(
  data.frame(Excluded_city = excluded_city,
             Excluded_site = excluded_site,
             Original_sites = 36L,
             Primary_sites = nrow(environment)),
  "00_primary_site_selection.csv"
)

# -------------------------------------------------------------------------
# 6. Match sites across datasets
# -------------------------------------------------------------------------

env_key <- site_key(environment)

align_sites <- function(dat, dataset_name) {
  
  key <- site_key(dat)
  
  if (!setequal(env_key, key)) {
    stop(
      "Site mismatch in ", dataset_name,
      "; missing: ",
      paste(setdiff(env_key, key), collapse = ", "),
      "; extra: ",
      paste(setdiff(key, env_key), collapse = ", "),
      call. = FALSE
    )
  }
  
  dat <- dat[
    match(env_key, key),
    ,
    drop = FALSE
  ]
  
  rownames(dat) <- NULL
  
  if (!identical(site_key(dat), env_key)) {
    stop(
      "Site ordering failed in ",
      dataset_name,
      call. = FALSE
    )
  }
  
  dat
}

birds <- align_sites(birds, "birds")
butterflies <- align_sites(butterflies, "butterflies")
plants <- align_sites(plants, "plants")

# -------------------------------------------------------------------------
# 7. Create community matrices
# -------------------------------------------------------------------------

make_community_matrix <- function(dat) {
  
  taxa <- setdiff(
    names(dat),
    c("City", "Site_name")
  )
  
  mat <- as.matrix(
    dat[, taxa, drop = FALSE]
  )
  
  storage.mode(mat) <- "numeric"
  
  rownames(mat) <- site_key(dat)
  
  if (anyNA(mat) ||
      any(!mat %in% c(0, 1))) {
    stop(
      "Community matrix contains invalid values.",
      call. = FALSE
    )
  }
  
  if (any(rowSums(mat) == 0)) {
    stop(
      "Community matrix contains empty sites.",
      call. = FALSE
    )
  }
  
  mat
}

comm <- list(
  plants = make_community_matrix(plants),
  butterflies = make_community_matrix(butterflies),
  birds = make_community_matrix(birds)
)

# Final alignment check.
for (group in names(comm)) {
  
  if (!identical(
    rownames(comm[[group]]),
    env_key
  )) {
    stop(
      "Community matrix site mismatch: ",
      group,
      call. = FALSE
    )
  }
}

# -------------------------------------------------------------------------
# 8. Species richness
# -------------------------------------------------------------------------

richness <- environment[
  ,
  c("City", "Site_name"),
  drop = FALSE
]

richness$plants_richness <- rowSums(
  comm$plants
)

richness$butterflies_richness <- rowSums(
  comm$butterflies
)

richness$birds_richness <- rowSums(
  comm$birds
)

# -------------------------------------------------------------------------
# 9. Shared data object
# -------------------------------------------------------------------------

D <- list(
  env = environment,
  bio = list(
    plants = plants,
    butterflies = butterflies,
    birds = birds
  ),
  comm = comm,
  richness = richness
)

# -------------------------------------------------------------------------
# 10. Data overview
# -------------------------------------------------------------------------

summary_table <- data.frame(
  Dataset = c(
    "Environment",
    "Plants",
    "Butterflies",
    "Birds"
  ),
  Sites = c(
    nrow(environment),
    nrow(plants),
    nrow(butterflies),
    nrow(birds)
  ),
  Variables = c(
    ncol(environment) - 2L,
    ncol(comm$plants),
    ncol(comm$butterflies),
    ncol(comm$birds)
  )
)

richness_summary <- data.frame(
  Group = c(
    "Plants",
    "Butterflies",
    "Birds"
  ),
  Mean = round(
    colMeans(richness[3:5]),
    1
  ),
  Min = vapply(
    richness[3:5],
    min,
    numeric(1)
  ),
  Max = vapply(
    richness[3:5],
    max,
    numeric(1)
  ),
  row.names = NULL
)

cat("\nDATA OVERVIEW\n")
print(summary_table, row.names = FALSE)

cat("\nSPECIES RICHNESS PER SITE\n")
print(richness_summary, row.names = FALSE)

cat("\nCITY DISTRIBUTION\n")
print(table(environment$City))

cat("\nPRIMARY 35-SITE DATA VALIDATION COMPLETED\n")
cat("Sites:", nrow(environment), "\n")
cat("Cities:", length(unique(environment$City)), "\n")
cat("All community matrices aligned:", TRUE, "\n")
cat("SEED:", SEED, "\n")
cat("PERMUTATIONS:", PERMUTATIONS, "\n")


