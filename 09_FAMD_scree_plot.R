# 09 – FAMD scree plot (Figure S1; Supplementary Material 2)
# Run after 01_environment_ordination_35.R in the same R session.
# Run scripts 00 and 01 first if starting in a clean R session.
# Refit with ncp = 10 because the primary FAMD was fitted with ncp = 2.
# The inertia CSV is a diagnostic output, not manuscript Table S2.

local({
  library(FactoMineR)
  library(ggplot2)
  
  if (!exists("X") || !is.data.frame(X)) {
    stop("Run 01_environment_ordination_35.R first: active environmental matrix 'X' is missing.")
  }
  if (nrow(X) != 35L) stop("Expected the primary FAMD matrix with 35 sites.")
  if (!exists("output_dir") || !is.character(output_dir) ||
      length(output_dir) != 1L || is.na(output_dir) || !nzchar(output_dir)) {
    output_dir <- file.path(getwd(), "results")
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  
  # Use exactly the active variables and coding from the main FAMD.
  # This supplementary fit does not modify the main 'famd' or 'scores' objects.
  n_axes <- min(10L, nrow(X) - 1L, ncol(X) + sum(vapply(X, function(v) {
    if (is.factor(v)) nlevels(droplevels(v)) - 1L else 0L
  }, integer(1))))
  if (n_axes < 3L) stop("Not enough dimensions to draw a scree plot beyond axis 2.")
  set.seed(if (exists("SEED")) SEED else 1234L)
  famd_s2 <- FactoMineR::FAMD(X, ncp = n_axes, graph = FALSE)
  eig <- as.matrix(famd_s2$eig)
  if (nrow(eig) < 3L || ncol(eig) < 3L) stop("FAMD returned fewer than three eigenvalues.")
  
  # Compare the first two eigenvalues with the original model.
  if (exists("famd") && !is.null(famd$eig) && nrow(famd$eig) >= 2L) {
    if (!isTRUE(all.equal(as.numeric(eig[1:2, 2]),
                          as.numeric(famd$eig[1:2, 2]), tolerance = 1e-6))) {
      warning("First two inertias differ from the main FAMD; check that X is unchanged.")
    }
  }
  
  inertia <- data.frame(
    Dimension = seq_len(nrow(eig)),
    Inertia_pct = as.numeric(eig[, 2]),
    Cumulative_inertia_pct = as.numeric(eig[, 3])
  )
  write.csv(inertia, file.path(output_dir, "09_FAMD_scree_inertia.csv"), row.names = FALSE)
  
  plot_data <- head(inertia, 10L)
  plot_data$Selection <- factor(
    ifelse(plot_data$Dimension <= 2L, "Retained axes", "Additional axes"),
    levels = c("Retained axes", "Additional axes")
  )
  
  FigureS1 <- ggplot(plot_data, aes(x = Dimension, y = Inertia_pct, fill = Selection)) +
    geom_col(width = 0.72, colour = "grey30", linewidth = 0.25) +
    geom_line(aes(group = 1), colour = "grey30", linewidth = 0.45) +
    geom_point(colour = "grey30", size = 1.7) +
    geom_text(aes(label = sprintf("%.1f%%", Inertia_pct)),
              vjust = -0.55, size = 3.7) +
    scale_fill_manual(values = c("Retained axes" = "#1B9E77",
                                 "Additional axes" = "grey70")) +
    scale_x_continuous(breaks = plot_data$Dimension) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.14))) +
    labs(x = "FAMD dimension", y = "Explained inertia (%)", fill = NULL) +
    theme_classic(base_size = 14) +
    theme(axis.title = element_text(size = 16),
          axis.text = element_text(size = 14),
          legend.position = "bottom",
          legend.text = element_text(size = 13))
  
  print(FigureS1)
  ggsave(file.path(output_dir, "Figure S1.png"), plot = FigureS1,
         width = 24, height = 12, units = "cm", dpi = 600)
  
  cat(sprintf("First 2 axes: %.2f%% + %.2f%% = %.2f%% cumulative inertia\n",
              inertia$Inertia_pct[1], inertia$Inertia_pct[2],
              inertia$Cumulative_inertia_pct[2]))
  cat("Axes plotted:", nrow(plot_data), "\n")
  cat("Saved: Figure S1.png and 09_FAMD_scree_inertia.csv in ", output_dir, "\n", sep = "")
  
})
