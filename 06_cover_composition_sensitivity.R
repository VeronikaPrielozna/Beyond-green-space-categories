# 06 | Sensitivity to zero replacement in compositional vegetation cover
# Supplementary Material 2: alternative ILR zero replacements (0.1, 0.5, 1.0 pp).
# Run script 00 first in the same R session; select scripts 01, 03 and 04
# interactively when prompted. Each scenario runs in its own environment
# and output folder, leaving the primary analysis objects and files unchanged.
# The 06b_ output prefix is retained for compatibility with existing results.

local({
  required_objects <- c('environment', 'plants', 'butterflies', 'birds', 'output_dir')
  missing_objects <- required_objects[
    !vapply(required_objects, exists, logical(1), inherits = TRUE)
  ]
  
  if (length(missing_objects)) {
    stop('Run 00_prepare_data.R first. Missing: ',
         paste(missing_objects, collapse = ', '))
  }
  
  # Select source scripts independently of the results directory.
  choose_script <- function(expected_name) {
    cat("\nSelect ", expected_name, "\n", sep = "")
    path <- file.choose()
    if (!file.exists(path) || !identical(basename(path), expected_name)) {
      stop("Expected ", expected_name, "; selected: ", basename(path))
    }
    normalizePath(path, winslash = "/", mustWork = TRUE)
  }
  
  scripts <- c(
    env   = choose_script("01_environment_ordination.R"),
    comp  = choose_script("03_species_composition_environment.R"),
    cross = choose_script("04_dbRDA.R")
  )
  
  original_output_dir <- output_dir
  SEED <- 1234L
  
  
  # Accept both original percentages and ILR settings.
  env_source <- readLines(
    scripts['env'],
    warn = FALSE,
    encoding = 'UTF-8'
  )
  
  mode_idx <- grep(
    '^\\s*cover_mode\\s*<-\\s*"(percentages|ilr)"\\s*$',
    env_source
  )
  
  zero_idx <- grep(
    '^\\s*zero_replacement_pct\\s*<-\\s*0\\.5\\s*$',
    env_source
  )
  
  if (length(mode_idx) != 1L || length(zero_idx) != 1L) {
    stop(
      'Script 01 must contain exactly one cover_mode ',
      '("percentages" or "ilr") and ',
      'zero_replacement_pct <- 0.5 line.'
    )
  }
  
  # Zero replacement values in percentage points.
  deltas <- c(0.1, 0.5, 1.0)
  
  scenarios <- sprintf(
    'ilr_zero_%s',
    gsub('\\.', 'p', as.character(deltas))
  )
  
  scenario_dirs <- setNames(
    file.path(original_output_dir, paste0('06b_', scenarios)),
    scenarios
  )
  
  run_scenario <- function(delta, name) {
    
    # Isolate scenario-specific objects, including FAMD scores and dbRDA results.
    scenario_env <- new.env(parent = environment(run_scenario))
    scenario_env$output_dir <- scenario_dirs[[name]]
    
    dir.create(
      scenario_env$output_dir,
      recursive = TRUE,
      showWarnings = FALSE
    )
    
    code <- env_source
    
    # Force ILR for every scenario.
    code[mode_idx] <- 'cover_mode <- "ilr"'
    
    # Change zero replacement for the current scenario.
    code[zero_idx] <- sprintf(
      '  zero_replacement_pct <- %.3f',
      delta
    )
    
    tmp <- tempfile(fileext = '.R')
    
    writeLines(code, tmp, useBytes = TRUE)
    
    on.exit(unlink(tmp), add = TRUE)
    
    set.seed(SEED)
    
    source(tmp, local = scenario_env, encoding = 'UTF-8')
    source(scripts['comp'], local = scenario_env, encoding = 'UTF-8')
    source(scripts['cross'], local = scenario_env, encoding = 'UTF-8')
  }
  
  
  # Refit FAMD and community models for each replacement, including the 0.5 pp baseline.
  for (i in seq_along(deltas)) {
    cat('\nRUNNING: ', scenarios[i], ' (', deltas[i], ' percentage points)\n', sep='')
    run_scenario(deltas[i], scenarios[i])
  }
  
  # Collect every scenario in long form. This avoids assumptions about row ordering.
  collect <- function(filename, output_filename) {
    parts <- lapply(seq_along(scenarios), function(i) {
      path <- file.path(scenario_dirs[[scenarios[i]]], filename)
      if (!file.exists(path)) stop('Expected output missing: ', path)
      dat <- read.csv(path, check.names=FALSE, stringsAsFactors=FALSE)
      dat$Zero_replacement_pp <- deltas[i]
      dat$Scenario <- scenarios[i]
      dat
    })
    if (!all(vapply(parts, function(x) identical(names(x), names(parts[[1]])), logical(1)))) {
      stop('Output column names differ between scenarios: ', filename)
    }
    combined <- do.call(rbind, parts)
    rownames(combined) <- NULL
    write.csv(combined, file.path(original_output_dir, output_filename), row.names=FALSE, na='')
    combined
  }
  
  main <- collect('04_dbRDA_hypothesis_tests.csv', '06b_compare_main_associations.csv')
  city <- collect('04_dbRDA_city_sensitivity.csv', '06b_compare_city_sensitivity.csv')
  composition <- collect('03_composition_global_tests.csv', '06b_compare_environment_composition.csv')
  
  # Summarize significance using BH-adjusted p-values from each scenario.
  # The reverse exploratory model is outside the BH family; retain NA for it.
  summarize_significance <- function(dat, name) {
    p_candidates <- grep('(^|_)(P_adjusted_BH|P_BH|FDR_BH)$|^p_adj$|^p_adjusted$', names(dat), value=TRUE, ignore.case=TRUE)
    if (length(p_candidates) != 1L) {
      cat('BH significance summary skipped for ', name, '; inspect p-value column manually.\n', sep='')
      return(NULL)
    }
    pcol <- p_candidates[1]
    ids <- setdiff(names(dat)[!vapply(dat, is.numeric, logical(1))], 'Scenario')
    if (!length(ids)) {
      cat('No identifier columns for ', name, '; inspect manually.\n', sep='')
      return(NULL)
    }
    dat$Significant_BH_0p05 <- ifelse(is.na(dat[[pcol]]), NA, dat[[pcol]] < 0.05)
    out <- dat[, c('Scenario','Zero_replacement_pp',ids,pcol,'Significant_BH_0p05'), drop=FALSE]
    write.csv(out, file.path(original_output_dir, paste0('06b_significance_', name, '.csv')), row.names=FALSE)
    out
  }
  summarize_significance(main, 'main')
  summarize_significance(city, 'city')
  summarize_significance(composition, 'environment')
  
  cat('\nDONE. Combined outputs in the primary results folder:\n',
      '06b_compare_main_associations.csv\n',
      '06b_compare_city_sensitivity.csv\n',
      '06b_compare_environment_composition.csv\n', sep='')
  cat('Scenario outputs are stored separately; primary analysis objects are retained.\n')
})
