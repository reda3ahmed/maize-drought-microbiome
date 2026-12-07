# ============================================================================
# 11b_physiology_raw_anova.R — True per-plant ANOVA and Boxplots
# ============================================================================
# Public entry point: wrap_physiology_raw_anova(phys_raw)
# Called from _targets.R via:
#   tar_target(physiology_raw_anova, wrap_physiology_raw_anova(physiology_raw_tidy))
# Returns: list(anova = <tibble>, fig_root = <ggplot>, fig_leaf = <ggplot>)
# ============================================================================

suppressPackageStartupMessages({
  library(tidyverse); library(here)
})

# ---- internal: two-way ANOVA per (tissue, variable, timepoint) ------------
run_anova_raw <- function(df) {
  res <- df |>
    dplyr::group_by(tissue, variable, timepoint) |>
    dplyr::group_modify(function(.x, .y) {
      .x <- .x |> dplyr::filter(!is.na(value))
      if (nrow(.x) < 6 ||
          nlevels(droplevels(factor(.x$drought)))    < 2 ||
          nlevels(droplevels(factor(.x$temp_level))) < 2) {
        return(tibble::tibble())
      }
      fit <- stats::aov(value ~ drought * temp_level, data = .x)
      a   <- summary(fit)[[1]]
      tibble::tibble(
        term    = c("drought", "temp_level", "drought:temp_level"),
        p_value = a$`Pr(>F)`[1:3],
        eta_sq  = a$`Sum Sq`[1:3] / sum(a$`Sum Sq`, na.rm = TRUE)
      )
    }) |>
    dplyr::ungroup()
  
  # Guard: if the grouping produced nothing usable, return an empty tibble
  if (nrow(res) == 0 || !"term" %in% names(res)) {
    warning("run_anova_raw(): no valid ANOVA groups produced rows. ",
            "Check phys_raw$drought / phys_raw$temp_level for NA values.")
    return(tibble::tibble(
      tissue    = character(),
      variable  = character(),
      timepoint = integer()
    ))
  }
  
  res |>
    tidyr::pivot_wider(
      names_from  = term,
      values_from = c(p_value, eta_sq),
      names_glue  = "{.value}_{term}"
    )
}

# ---- internal: boxplot + jitter figure ------------------------------------
plot_raw_boxplots <- function(df, tis, vars, title) {
  d <- df |>
    dplyr::filter(tissue == tis, variable %in% vars, timepoint == 3)
  
  ggplot2::ggplot(d, ggplot2::aes(x = temp_level, y = value, fill = drought)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.7,
                          position = ggplot2::position_dodge(0.8)) +
    ggplot2::geom_point(ggplot2::aes(colour = drought),
                        position = ggplot2::position_jitterdodge(
                          jitter.width = 0.15, dodge.width = 0.8),
                        size = 1.5, alpha = 0.8, show.legend = FALSE) +
    ggplot2::facet_wrap(~ variable, scales = "free_y", ncol = 3) +
    ggplot2::scale_fill_manual(values   = PAL$drought) +
    ggplot2::scale_colour_manual(values = PAL$drought) +
    ggplot2::labs(x = "Temperature (°C)", y = NULL, fill = "Drought",
                  title = paste0(title, " (Per-Plant Data, 3d)")) +
    theme_manuscript() +
    ggplot2::theme(legend.position = "bottom")
}

# ---- PUBLIC ENTRY POINT ---------------------------------------------------
wrap_physiology_raw_anova <- function(phys_raw) {
  
  # Sanity check: bail out cleanly if phys_raw has no usable factor columns
  if (nrow(phys_raw) == 0) {
    warning("phys_raw is empty — returning empty physiology_raw_anova result")
    return(list(anova    = tibble::tibble(),
                fig_root = NULL,
                fig_leaf = NULL))
  }
  if (all(is.na(phys_raw$drought))) {
    warning("phys_raw$drought is entirely NA — check 11a's Treatment regex")
  }
  if (all(is.na(phys_raw$temp_level))) {
    warning("phys_raw$temp_level is entirely NA — check 11a's Treatment regex")
  }
  
  # Factor conversion (drop rows that cannot be used at all)
  phys_raw <- phys_raw |>
    dplyr::filter(!is.na(drought), !is.na(temp_level)) |>
    dplyr::mutate(
      temp_level = factor(temp_level,
                          levels = c(1, 2, 3, 4),
                          labels = c("30", "35", "40", "45")),
      drought    = factor(drought, levels = c("CK", "DS"))
    )
  
  # 1. ANOVA table
  anova_tbl <- run_anova_raw(phys_raw)
  
  # 2. Figures (returned, not saved — export_everything handles saving)
  vars_root <- c("MDA", "proline", "root_length", "root_volume")
  vars_leaf <- c("MDA", "proline", "Fv_Fm", "SPAD")
  
  fig_root <- plot_raw_boxplots(phys_raw, "root", vars_root, "Root Physiology")
  fig_leaf <- plot_raw_boxplots(phys_raw, "leaf", vars_leaf, "Leaf Physiology")
  
  list(anova    = anova_tbl,
       fig_root = fig_root,
       fig_leaf = fig_leaf)
}