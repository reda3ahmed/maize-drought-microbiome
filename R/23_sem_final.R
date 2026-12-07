# ============================================================================
# 23_sem_final.R — Definitive SEM pipeline based on LMM 3-way interactions
# ============================================================================
# Add to the top of R/23_sem_final.R
sem_path_plot <- function(sem_model, title = "", alpha = 0.05) {
  smry  <- summary(sem_model)
  coefs <- as.data.frame(smry$coefficients, stringsAsFactors = FALSE)
  
  # Filter out intercepts and interactions for visual clarity
  main <- coefs[coefs$Predictor != "(Intercept)" & !grepl(":", coefs$Predictor), ]
  if (!"Std.Estimate" %in% names(main)) main$Std.Estimate <- main$Estimate
  
  all_nodes <- unique(c(main$Response, main$Predictor))
  
  level_of <- function(n) {
    if (n %in% c("Drought", "Temp"))            return(0)
    if (grepl("Index|Fv_Fm|SPAD|cellulose", n)) return(1)
    if (n == "Shannon")                         return(2)
    if (n == "biomass")                         return(3)
    1.5
  }
  
  node_df <- data.frame(node = all_nodes, stringsAsFactors = FALSE) |>
    dplyr::mutate(
      x     = vapply(node, level_of, numeric(1)),
      label = dplyr::case_when(
        node == "Oxidative_Index" ~ "Oxidative",
        node == "Osmotic_Index"   ~ "Osmotic",
        node == "Fv_Fm"           ~ "Fv/Fm",
        node == "biomass"         ~ "Biomass",
        TRUE                      ~ node
      ),
      fill_col = ifelse(x == 0, "#F0F0F0", "#D6EAF8")
    ) |>
    dplyr::group_by(x) |>
    dplyr::mutate(y = if (dplyr::n() == 1) 0 else seq(1, -1, length.out = dplyr::n())) |>
    dplyr::ungroup()
  
  # Build edge data frame
  edge_df <- data.frame(
    Response     = as.character(main$Response),
    Predictor    = as.character(main$Predictor),
    Std.Estimate = as.numeric(main$Std.Estimate),
    P.Value      = as.numeric(main$P.Value),
    stringsAsFactors = FALSE
  )
  edge_df$x_from <- node_df$x[match(edge_df$Predictor, node_df$node)]
  edge_df$y_from <- node_df$y[match(edge_df$Predictor, node_df$node)]
  edge_df$x_to   <- node_df$x[match(edge_df$Response,  node_df$node)]
  edge_df$y_to   <- node_df$y[match(edge_df$Response,  node_df$node)]
  
  edge_df$sig    <- edge_df$P.Value < alpha
  edge_df$col    <- ifelse(!edge_df$sig, "grey65",
                           ifelse(edge_df$Std.Estimate > 0, "#C0392B", "#2874A6"))
  edge_df$lty    <- ifelse(edge_df$sig, "solid", "dashed")
  edge_df$lab    <- sprintf("%.2f%s", edge_df$Std.Estimate, ifelse(edge_df$sig, "*", ""))
  
  ggplot2::ggplot() +
    ggplot2::geom_segment(
      data = edge_df,
      ggplot2::aes(x = x_from, y = y_from, xend = x_to, yend = y_to,
                   colour = col, linetype = lty),
      linewidth = 0.9,
      arrow = ggplot2::arrow(length = ggplot2::unit(0.25, "cm"), type = "closed"),
      show.legend = FALSE
    ) +
    ggplot2::scale_colour_identity() +
    ggplot2::scale_linetype_identity() +
    ggplot2::geom_label(
      data = edge_df,
      ggplot2::aes(x = (x_from + x_to) / 2, y = (y_from + y_to) / 2, label = lab),
      size = 2.8, fill = "white", label.size = 0.1,
      label.padding = ggplot2::unit(0.08, "lines"), alpha = 0.95
    ) +
    ggplot2::geom_label(
      data = node_df,
      ggplot2::aes(x = x, y = y, label = label, fill = fill_col),
      size = 3.4, fontface = "bold",
      label.size = 0.4, label.padding = ggplot2::unit(0.35, "lines"),
      label.r = ggplot2::unit(0.2, "lines")
    ) +
    ggplot2::scale_fill_identity() +
    ggplot2::theme_void(base_size = 11) +
    ggplot2::coord_cartesian(xlim = c(-0.3, 3.3), clip = "off") +
    ggplot2::labs(
      title   = title,
      caption = paste0("Solid = p < ", alpha, "; dashed = n.s. Red = positive; blue = negative.\n",
                       "Labels = standardized main effects. Interaction terms omitted; see Table 1.")
    ) +
    ggplot2::theme(
      plot.title   = ggplot2::element_text(face = "bold", hjust = 0.5, size = 13),
      plot.caption = ggplot2::element_text(size = 8, colour = "grey40", hjust = 0.5)
    )
}

run_sem_master <- function(ps_16s, ps_its, phys_raw) {
  suppressPackageStartupMessages({
    library(tidyverse); library(phyloseq); library(piecewiseSEM)
  })
  set.seed(42)
  
  
  
  # 2. Helpers
  # Complete-case PCA (returns NA for incomplete rows)
  pca_index_cc <- function(df, vars, label) {
    vars <- intersect(vars, names(df))
    out  <- rep(NA_real_, nrow(df))
    if (length(vars) < 2) {
      message("  [", label, "] <2 available columns; index not computed.")
      return(out)
    }
    mat      <- as.matrix(df[, vars, drop = FALSE])
    complete <- stats::complete.cases(mat)
    if (sum(complete) < 2) return(out)
    
    pc <- prcomp(mat[complete, , drop = FALSE], center = TRUE, scale. = TRUE)
    out[complete] <- as.numeric(scale(pc$x[, 1]))
    message("  [", label, "] n_complete = ", sum(complete),
            "; PC1 explains ", round(100 * summary(pc)$importance[2, 1], 1), "% variance.")
    out
  }
  
  # Extract Day 3 Shannon for a specific tissue
  get_shannon <- function(ps, tissue) {
    sd <- data.frame(as.data.frame(phyloseq::sample_data(ps)), check.names = FALSE)
    sd$sample_id <- rownames(sd)
    keep <- sd$sample_id[sd$timepoint == "3d" & sd$tissue == tissue]
    ps_sub <- phyloseq::prune_samples(keep, ps)
    ps_sub <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_sub) > 0, ps_sub)
    rich <- phyloseq::estimate_richness(ps_sub, measures = "Shannon")
    rich$sample_id <- rownames(rich)
    rich |> dplyr::select(sample_id, Shannon)
  }
  
  # Master runner for a single SEM
  fit_sem_model <- function(tissue, kingdom, shannon_ps, 
                            ox_vars = NULL, os_vars = NULL, ph_vars = NULL, 
                            extra_vars = NULL) {
    
    label <- paste0(tissue, "_", kingdom)
    message("\n========================================")
    message("Building SEM: ", label)
    message("========================================")
    
    # A. Biomass (Day 9)
    biomass <- phys_raw |>
      dplyr::filter(timepoint == 9, tissue == !!tissue, variable == "fresh_weight") |>
      dplyr::group_by(drought, temp_level, Replicate) |>
      dplyr::summarise(biomass = mean(value, na.rm = TRUE), .groups = "drop") |>
      dplyr::mutate(sample_id = paste(drought, "3d", tissue, paste0("T", temp_level), Replicate, sep = "_"))
    
    # B. Physiology (Day 3)
    phys_3d <- phys_raw |>
      dplyr::filter(timepoint == 3, tissue == !!tissue) |>
      dplyr::select(drought, temp_level, Replicate, variable, value) |>
      tidyr::pivot_wider(names_from = variable, values_from = value) |>
      dplyr::mutate(sample_id = paste(drought, "3d", tissue, paste0("T", temp_level), Replicate, sep = "_"))
    
    # C. Build Indices based STRICTLY on LMM 3-way results
    if (!is.null(ox_vars)) phys_3d$Oxidative_Index <- pca_index_cc(phys_3d, ox_vars, paste0(label, "_Ox"))
    if (!is.null(os_vars)) phys_3d$Osmotic_Index   <- pca_index_cc(phys_3d, os_vars, paste0(label, "_Os"))
    if (!is.null(ph_vars)) phys_3d$Photo_Index     <- pca_index_cc(phys_3d, ph_vars, paste0(label, "_Photo"))
    
    # D. Merge Data
    shannon <- get_shannon(shannon_ps, tissue)
    
    carry_idx <- intersect(c("Oxidative_Index", "Osmotic_Index", "Photo_Index"), names(phys_3d))
    carry_extra <- intersect(extra_vars, names(phys_3d))
    
    sem_df <- shannon |>
      dplyr::inner_join(biomass, by = "sample_id") |>
      dplyr::inner_join(
        phys_3d |> dplyr::select(sample_id, dplyr::all_of(c(carry_idx, carry_extra))),
        by = "sample_id"
      ) |>
      dplyr::mutate(
        Drought = ifelse(drought == "DS", 1, 0),
        Temp    = as.numeric(stringr::str_remove(temp_level, "T")) * 5 + 25
      ) |>
      tidyr::drop_na()
    
    # E. Build Formulas
    rhs_vars <- c(carry_idx, carry_extra)
    if (length(rhs_vars) < 1) stop("No mediators for ", label)
    
    f_sh <- as.formula(paste("Shannon ~", paste(c(rhs_vars, "Drought * Temp"), collapse = " + ")))
    f_bm <- as.formula(paste("biomass ~ Shannon +", paste(c(rhs_vars, "Drought * Temp"), collapse = " + ")))
    
    # F. Fit Models
    models <- list()
    for (v in rhs_vars) {
      f_med <- as.formula(paste(v, "~ Drought * Temp"))
      models <- c(models, list(lm(f_med, data = sem_df)))
    }
    models <- c(models, list(lm(f_sh, data = sem_df), lm(f_bm, data = sem_df)))
    
    sem_model <- do.call(piecewiseSEM::psem, c(models, list(data = sem_df)))
    attr(sem_model, "model_label") <- label
    
    return(sem_model)
  }
  
  # ============================================================================
  # 3. FIT THE FOUR MODELS (Based on LMM 3-way significance)
  # ============================================================================
  # Leaf Photo node uses PCA of Fv_Fm + SPAD (both had 3-way P < 0.05)
  
  sem_root_bact <- fit_sem_model(
    tissue = "root", kingdom = "Bacteria", shannon_ps = ps_16s,
    ox_vars = c("MDA", "POD", "SOD"),            # CAT excluded (P=0.07)
    os_vars = c("proline", "soluble_sugar")      # Both significant 3-way
  )
  
  sem_root_fungi <- fit_sem_model(
    tissue = "root", kingdom = "Fungi", shannon_ps = ps_its,
    ox_vars = c("MDA", "POD", "SOD"),            
    os_vars = c("proline", "soluble_sugar")      
  )
  
  sem_leaf_fungi <- fit_sem_model(
    tissue = "leaf", kingdom = "Fungi", shannon_ps = ps_its,
    ox_vars = c("CAT", "MDA", "POD", "SOD"),     # All 4 significant in leaf
    os_vars = c("proline", "soluble_sugar"),     
    ph_vars = c("Fv_Fm", "SPAD")                 # Both significant in leaf
  )
  
  sem_stem_fungi <- fit_sem_model(
    tissue = "stem", kingdom = "Fungi", shannon_ps = ps_its,
    ox_vars = NULL, os_vars = NULL, ph_vars = NULL,
    extra_vars = c("cellulose")                  # Only cellulose survived LMM
  )
  
  # ============================================================================
  # 4. EXPORT EVERYTHING
  # ============================================================================
  models <- list(
    root_bacteria = sem_root_bact,
    root_fungi    = sem_root_fungi,
    leaf_fungi    = sem_leaf_fungi,
    stem_fungi    = sem_stem_fungi
  )
  
  message("\n=== Exporting SEM summaries ===")
  for (nm in names(models)) {
    smry <- summary(models[[nm]])
    writeLines(
      capture.output(print(smry)),
      here::here("output", "tables", paste0("23_", nm, "_SEM.txt"))
    )
  }
  
  message("\n=== Exporting path diagrams ===")
  # (Assuming sem_path_plot is defined in your 00_setup.R or loaded globally)
  for (nm in names(models)) {
    p <- sem_path_plot(models[[nm]], title = nm)
    save_fig(p, paste0("23_", nm, "_SEM_path"), width = 10, height = 6)
  }
  
  message("\n=== Exporting consolidated statistics ===")
  # Coefficient Table
  coefs_all <- purrr::map_dfr(names(models), function(nm) {
    smry  <- summary(models[[nm]])
    coefs <- as.data.frame(smry$coefficients)
    coefs$Model <- nm
    coefs[, c("Model","Response","Predictor","Estimate","Std.Error","DF","Crit.Value","P.Value","Std.Estimate")]
  })
  readr::write_csv(coefs_all, here::here("output","tables","23_SEM_all_coefficients.csv"))
  
  # Fit Table (Null-safe)
  fit_all <- purrr::map_dfr(names(models), function(nm) {
    smry <- summary(models[[nm]])
    get_val <- function(x) if(is.null(x) || length(x)==0) NA_real_ else as.numeric(unlist(x))[1]
    data.frame(
      Model = nm,
      n = get_val(smry$n),
      AIC = get_val(smry$AIC),
      FisherC = get_val(smry$Cstat),
      FisherC_df = get_val(smry$df),
      FisherC_p = get_val(smry$pValue),
      Pass = ifelse(get_val(smry$pValue) > 0.05, "yes", "no")
    )
  })
  readr::write_csv(fit_all, here::here("output","tables","23_SEM_all_fit.csv"))
  
  # D-Separation Table
  dsep_all <- purrr::map_dfr(names(models), function(nm) {
    smry <- summary(models[[nm]])
    dt <- as.data.frame(smry$dTable)
    if(nrow(dt) > 0) {
      dt$Model <- nm
      dt[, c("Model","Independ.Claim","Test.Type","DF","Crit.Value","P.Value")]
    } else {
      data.frame(Model = nm, Independ.Claim = NA, Test.Type = NA, DF = NA, Crit.Value = NA, P.Value = NA)
    }
  })
  readr::write_csv(dsep_all, here::here("output","tables","23_SEM_all_dsep.csv"))
  
  # R-squared Table
  r2_all <- purrr::map_dfr(names(models), function(nm) {
    smry <- summary(models[[nm]])
    r2 <- as.data.frame(smry$R2)
    r2$Model <- nm
    r2[, c("Model","Response","method","R.squared")]
  })
  readr::write_csv(r2_all, here::here("output","tables","23_SEM_all_r2.csv"))
  
  return(models)
}

