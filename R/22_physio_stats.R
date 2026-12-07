run_physio_stats <- function(phys_raw) {
  suppressPackageStartupMessages({
    library(tidyverse); library(lmerTest); library(emmeans); library(here)
  })
  
  phys <- phys_raw |>
    dplyr::mutate(
      temp_f = factor(temp_level, levels = c(1, 2, 3, 4), labels = c("30", "35", "40", "45")),
      time_f = factor(timepoint),
      Replicate = factor(Replicate),
      drought = factor(drought)
    )
  
  anova_results <- list()
  tukey_results <- list()
  
  combos <- phys |> dplyr::distinct(tissue, variable) |> dplyr::arrange(tissue, variable)
  
  for (i in seq_len(nrow(combos))) {
    tis <- combos$tissue[i]
    var <- combos$variable[i]
    
    df <- phys |> 
      dplyr::filter(tissue == tis, variable == var) |>
      dplyr::filter(!is.na(value)) |>
      droplevels()
    
    if (nrow(df) < 10 || nlevels(df$drought) < 2 || nlevels(df$temp_f) < 2) next
    
    fit <- tryCatch({
      lmerTest::lmer(value ~ drought * temp_f * time_f + (1 | Replicate), data = df)
    }, error = function(e) NULL)
    
    if (is.null(fit)) next
    
    # --- Global ANOVA ---
    aov_tab <- tryCatch({
      as.data.frame(anova(fit, type = "III")) |>
        tibble::rownames_to_column("term") |>
        dplyr::mutate(tissue = tis, variable = var, .before = 1)
    }, error = function(e) NULL)
    
    if (!is.null(aov_tab)) anova_results[[paste(tis, var)]] <- aov_tab
    
    # --- 1. Drought effect across Temp & Time ---
    emm_drought <- tryCatch({
      emmeans::emmeans(fit, specs = ~ drought | temp_f * time_f)
    }, error = function(e) NULL)
    
    if (!is.null(emm_drought)) {
      pairs_drought <- tryCatch({
        as.data.frame(emmeans::contrast(emm_drought, method = "pairwise", adjust = "tukey")) |>
          dplyr::mutate(tissue = tis, variable = var, comparison_type = "Drought Effect (by Temp & Time)", .before = 1)
      }, error = function(e) NULL)
      
      if (!is.null(pairs_drought)) tukey_results[[paste(tis, var, "drought")]] <- pairs_drought
    }
    
    # --- 2. Temperature effect across Drought & Time ---
    emm_temp <- tryCatch({
      emmeans::emmeans(fit, specs = ~ temp_f | drought * time_f)
    }, error = function(e) NULL)
    
    if (!is.null(emm_temp)) {
      pairs_temp <- tryCatch({
        as.data.frame(emmeans::contrast(emm_temp, method = "pairwise", adjust = "tukey")) |>
          dplyr::mutate(tissue = tis, variable = var, comparison_type = "Temperature Effect (by Drought & Time)", .before = 1)
      }, error = function(e) NULL)
      
      if (!is.null(pairs_temp)) tukey_results[[paste(tis, var, "temp")]] <- pairs_temp
    }
  }
  
  final_anova <- dplyr::bind_rows(anova_results)
  # Apply BH-FDR correction across all physiology LMMs
  final_anova_FDR <- final_anova |>
    dplyr::mutate(p_adj = stats::p.adjust(`Pr(>F)`, method = "BH"))
  final_tukey <- dplyr::bind_rows(tukey_results)
  
  readr::write_csv(final_anova, here::here("output", "tables", "11_LMM_ANOVA_III_full.csv"))
  readr::write_csv(final_tukey, here::here("output", "tables", "11_LMM_TukeyHSD_full.csv"))
  readr::write_csv(final_anova_FDR, here::here("output", "tables", "11_LMM_ANOVA_III_full_FDR.csv"))
  
  return(list(anova = final_anova, tukey = final_tukey))
}

# Add to R/22_physio_stats.R
plot_physiology_correlation <- function(phys_raw) {
  suppressPackageStartupMessages({ library(tidyverse) })
  
  build_indices <- function(tissue, ox_vars, os_vars) {
    # Drop NAs FIRST
    phys <- phys_raw |>
      dplyr::filter(timepoint == 3, tissue == !!tissue) |>
      dplyr::select(drought, temp_level, Replicate, variable, value) |>
      tidyr::pivot_wider(names_from = variable, values_from = value) |>
      tidyr::drop_na() 
    
    # Run PCA only on complete cases
    phys$Oxidative_Index <- prcomp(scale(phys[, ox_vars]), center=TRUE, scale.=TRUE)$x[,1]
    phys$Osmotic_Index <- prcomp(scale(phys[, os_vars]), center=TRUE, scale.=TRUE)$x[,1]
    phys$Tissue <- tissue
    phys
  }
  
  root_df <- build_indices("root", c("MDA","POD","SOD"), c("proline","soluble_sugar"))
  leaf_df <- build_indices("leaf", c("CAT","MDA","POD","SOD"), c("proline","soluble_sugar"))
  
  plot_df <- dplyr::bind_rows(root_df, leaf_df) |>
    dplyr::group_by(Tissue) |>
    dplyr::mutate(
      Ox_Resid = residuals(lm(Oxidative_Index ~ drought * temp_level)),
      Os_Resid = residuals(lm(Osmotic_Index ~ drought * temp_level))
    ) |>
    dplyr::ungroup()
  
  ggplot2::ggplot(plot_df, ggplot2::aes(x = Ox_Resid, y = Os_Resid)) +
    ggplot2::geom_point(ggplot2::aes(colour = Tissue), size = 3, alpha = 0.8) +
    ggplot2::geom_smooth(ggplot2::aes(colour = Tissue), method = "lm", se = FALSE, linewidth = 1) +
    ggplot2::facet_wrap(~ Tissue) +
    ggplot2::scale_colour_manual(values = c(root = "#8C564B", leaf = "#2CA02C")) +
    ggplot2::labs(
      title = "Compartment-specific physiological architecture",
      subtitle = "Root: Independent residual stress axes | Leaf: Coupled residuals",
      x = "Oxidative Index (Residuals)",
      y = "Osmotic Index (Residuals)"
    ) +
    theme_manuscript() +
    ggplot2::theme(legend.position = "none")
}