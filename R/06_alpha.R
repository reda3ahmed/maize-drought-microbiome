# ============================================================================
# 06_alpha.R — Alpha diversity computation, modelling, and visualisation
# ============================================================================

# ---- 1. Compute alpha diversity metrics -------------------------------------
# Works for both rarefied and CLR-transformed phyloseq objects.
# For CLR data, richness is meaningless — we compute only Shannon / Pielou.
compute_alpha <- function(ps, tree = NULL, kingdom_label, label = "rarefied") {
  raw <- as.matrix(phyloseq::otu_table(ps))
  if (!phyloseq::taxa_are_rows(ps)) raw <- t(raw)
  
  measures <- c("Observed", "Shannon", "Simpson", "InvSimpson")
  div <- phyloseq::estimate_richness(ps, measures = measures)
  
  # Guarantee div$sample_id == phyloseq sample order
  div$sample_id <- phyloseq::sample_names(ps)
  div$Pielou <- div$Shannon / log(pmax(div$Observed, 2))
  
  if (!is.null(tree)) {
    pd <- picante::pd(t(raw), tree, include.root = TRUE)
    div$PD <- pd$PD[match(div$sample_id, rownames(pd))]
  }
  
  # Direct column assignment from sample_data — no join
  meta <- as.data.frame(phyloseq::sample_data(ps))
  stopifnot(identical(rownames(meta), div$sample_id))
  for (col in names(meta)) {
    div[[col]] <- meta[[col]]
  }
  
  div$kingdom   <- kingdom_label
  div$transform <- label
  div
}

# ---- 2. Fit linear models and extract effects -------------------------------
fit_alpha_model <- function(df, formula, kingdom_label, model_label) {
  
  vars_needed <- all.vars(formula)
  
  df <- df |>
    dplyr::select(dplyr::all_of(vars_needed)) |>
    dplyr::filter(stats::complete.cases(dplyr::pick(dplyr::everything()))) |>
    droplevels()      # <— key: removes factor levels with zero observations
  
  # Guard: any factor with < 2 levels → return NA row instead of crashing
  for (v in vars_needed) {
    if (is.factor(df[[v]]) && nlevels(df[[v]]) < 2) {
      return(tibble::tibble(
        kingdom = kingdom_label,
        model   = model_label,
        term    = v,
        df      = NA_integer_,
        F       = NA_real_,
        p       = NA_real_,
        eta_sq  = NA_real_,
        note    = paste0("factor '", v, "' had <2 levels after subsetting")
      ))
    }
  }
  
  fit <- stats::lm(formula, data = df)
  aov_tab <- stats::anova(fit)
  
  tibble::tibble(
    kingdom   = kingdom_label,
    model     = model_label,
    term      = rownames(aov_tab),
    df        = aov_tab$Df,
    F         = aov_tab$`F value`,
    p         = aov_tab$`Pr(>F)`,
    eta_sq    = aov_tab$`Sum Sq` / sum(aov_tab$`Sum Sq`, na.rm = TRUE)
  ) |>
    dplyr::filter(!is.na(p))
}

# ---- 2b. Continuous-temperature coefficient extraction ---------------------
# Fits lm(metric ~ drought * temperature) on 3d samples. Reports slopes
# (diversity change per °C) and their interaction (do slopes differ by
# drought status?). Complements the categorical model in fit_alpha_model().
fit_alpha_continuous <- function(df, metric, kingdom_label) {
  df <- df |>
    dplyr::filter(timepoint == "3d") |>
    droplevels()
  
  fml <- stats::as.formula(paste(metric, "~ drought * temperature"))
  fit <- stats::lm(fml, data = df)
  coefs <- summary(fit)$coefficients
  
  tibble::tibble(
    kingdom  = kingdom_label,
    metric   = metric,
    term     = rownames(coefs),
    estimate = coefs[, "Estimate"],
    se       = coefs[, "Std. Error"],
    t        = coefs[, "t value"],
    p        = coefs[, "Pr(>|t|)"]
  )
}

# Per-tissue continuous model (for ITS)
fit_alpha_continuous_by_tissue <- function(df, metric, kingdom_label) {
  df <- df |>
    dplyr::filter(timepoint == "3d") |>
    droplevels()
  
  tissues <- levels(df$tissue)
  
  purrr::map_dfr(tissues, function(tt) {
    d <- df |> dplyr::filter(tissue == tt)
    if (nlevels(droplevels(d$drought)) < 2) return(NULL)
    
    fit <- stats::lm(
      stats::as.formula(paste(metric, "~ drought * temperature")),
      data = d
    )
    coefs <- summary(fit)$coefficients
    
    tibble::tibble(
      kingdom  = kingdom_label,
      metric   = metric,
      tissue   = tt,
      term     = rownames(coefs),
      estimate = coefs[, "Estimate"],
      se       = coefs[, "Std. Error"],
      t        = coefs[, "t value"],
      p        = coefs[, "Pr(>|t|)"]
    )
  })
}

# ---- 3. Post-hoc (Tukey HSD) for significant factors ------------------------
posthoc_tukey <- function(df, formula, factor_name, kingdom_label) {
  fit <- stats::aov(formula, data = df)
  emm <- emmeans::emmeans(fit, specs = factor_name)
  pairs <- as.data.frame(summary(emmeans::contrast(emm, method = "pairwise")))
  pairs$kingdom <- kingdom_label
  pairs
}

# ---- 4. Figures -------------------------------------------------------------
fig_alpha_box <- function(df, metric, kingdom_label, x_var = "temperature_f",
                          facet_var = NULL, colour_var = "drought",
                          transform_used = "rarefied") {
  p <- df |>
    ggplot2::ggplot(ggplot2::aes(x = .data[[x_var]],
                                 y = .data[[metric]],
                                 fill = .data[[colour_var]])) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.7,
                          position = ggplot2::position_dodge(0.8)) +
    ggplot2::geom_jitter(ggplot2::aes(colour = .data[[colour_var]]),
                         position = ggplot2::position_jitterdodge(
                           jitter.width = 0.15, dodge.width = 0.8),
                         size = 1.6, alpha = 0.8, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = PAL$drought) +
    ggplot2::scale_colour_manual(values = PAL$drought) +
    ggplot2::labs(
      x = "Temperature (°C)", y = metric,
      fill = "Drought",
      title = paste0(metric, " — ", kingdom_label, " (", transform_used, ")")
    ) +
    theme_manuscript()
  
  if (!is.null(facet_var))
    p <- p + ggplot2::facet_wrap(stats::as.formula(paste("~", facet_var)))
  p
}

fig_alpha_baseline <- function(df, metric, kingdom_label,
                               tissue_filter = NULL) {
  d <- df
  if (!is.null(tissue_filter))
    d <- d |> dplyr::filter(tissue == tissue_filter)
  d |>
    ggplot2::ggplot(ggplot2::aes(x = timepoint, y = .data[[metric]],
                                 fill = drought)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.7,
                          position = ggplot2::position_dodge(0.8)) +
    ggplot2::geom_jitter(ggplot2::aes(colour = drought),
                         position = ggplot2::position_jitterdodge(
                           jitter.width = 0.15, dodge.width = 0.8),
                         size = 1.6, alpha = 0.8, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = PAL$drought) +
    ggplot2::scale_colour_manual(values = PAL$drought) +
    ggplot2::labs(
      x = "Timepoint", y = metric, fill = "Drought",
      title = paste0(metric, " — baseline vs 3d (", kingdom_label, ")")
    ) +
    theme_manuscript()
}

fig_alpha_pd_tree <- function(df, kingdom_label) {
  df |>
    ggplot2::ggplot(ggplot2::aes(x = temperature_f, y = PD,
                                 fill = drought)) +
    ggplot2::geom_boxplot(outlier.shape = NA, alpha = 0.7,
                          position = ggplot2::position_dodge(0.8)) +
    ggplot2::geom_jitter(ggplot2::aes(colour = drought),
                         position = ggplot2::position_jitterdodge(
                           jitter.width = 0.15, dodge.width = 0.8),
                         size = 1.6, alpha = 0.8, show.legend = FALSE) +
    ggplot2::scale_fill_manual(values = PAL$drought) +
    ggplot2::scale_colour_manual(values = PAL$drought) +
    ggplot2::labs(x = "Temperature (°C)", y = "Faith's PD",
                  fill = "Drought",
                  title = paste0("Faith's PD — ", kingdom_label)) +
    theme_manuscript()
}

# ---- 4b. Linear regression figures for continuous temperature -------------
# 16S root: one panel, two lines (CK, DS) with CI ribbons
fig_alpha_regression_16S <- function(df, metric, kingdom_label,
                                     annotate = TRUE) {
  d <- df |> dplyr::filter(timepoint == "3d") |> droplevels()
  
  # Fit models for annotation
  ck_fit <- stats::lm(stats::as.formula(paste(metric, "~ temperature")),
                      data = d |> dplyr::filter(drought == "CK"))
  ds_fit <- stats::lm(stats::as.formula(paste(metric, "~ temperature")),
                      data = d |> dplyr::filter(drought == "DS"))
  inter_fit <- stats::lm(
    stats::as.formula(paste(metric, "~ drought * temperature")), data = d)
  inter_p <- summary(inter_fit)$coefficients[
    "droughtDS:temperature", "Pr(>|t|)"]
  
  ck_slope <- stats::coef(ck_fit)["temperature"]
  ds_slope <- stats::coef(ds_fit)["temperature"]
  
  lab <- paste0(
    "CK slope = ", sprintf("%+.3f", ck_slope),
    "\nDS slope = ", sprintf("%+.3f", ds_slope),
    "\nInteraction p = ", format.pval(inter_p, digits = 2, eps = 1e-4)
  )
  
  p <- ggplot2::ggplot(d, ggplot2::aes(x = temperature, y = .data[[metric]],
                                       colour = drought, fill = drought)) +
    ggplot2::geom_point(size = 2, alpha = 0.85) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x,
                         linewidth = 0.9, alpha = 0.2) +
    ggplot2::scale_colour_manual(values = PAL$drought) +
    ggplot2::scale_fill_manual(values = PAL$drought) +
    ggplot2::scale_x_continuous(breaks = c(30, 35, 40, 45)) +
    ggplot2::labs(
      x = "Temperature (°C)", y = metric,
      colour = "Drought", fill = "Drought",
      title = paste0(metric, " vs Temperature — ", kingdom_label)
    ) +
    theme_manuscript()
  
  if (annotate) {
    p <- p + ggplot2::annotate(
      "label", x = 30, y = Inf, hjust = 0, vjust = 1.15,
      label = lab, size = 3, fill = "white", label.size = 0.3
    )
  }
  p
}

# ITS: faceted by tissue, CK vs DS overlaid in each panel
fig_alpha_regression_ITS <- function(df, metric, kingdom_label,
                                     annotate = TRUE) {
  d <- df |> dplyr::filter(timepoint == "3d") |> droplevels()
  
  # Fit per-tissue interaction model
  stats_df <- d |>
    dplyr::group_by(tissue) |>
    dplyr::summarise(
      ck_slope = stats::coef(
        stats::lm(stats::as.formula(paste(metric, "~ temperature")),
                  data = dplyr::pick(dplyr::everything()) |>
                    dplyr::filter(drought == "CK"))
      )["temperature"],
      ds_slope = stats::coef(
        stats::lm(stats::as.formula(paste(metric, "~ temperature")),
                  data = dplyr::pick(dplyr::everything()) |>
                    dplyr::filter(drought == "DS"))
      )["temperature"],
      inter_p = tryCatch(
        summary(stats::lm(
          stats::as.formula(paste(metric, "~ drought * temperature")),
          data = dplyr::pick(dplyr::everything())))$coefficients[
            "droughtDS:temperature", "Pr(>|t|)"],
        error = function(e) NA_real_),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      label = paste0("CK: ", sprintf("%+.3f", ck_slope),
                     "\nDS: ", sprintf("%+.3f", ds_slope),
                     "\np = ", format.pval(inter_p, digits = 2, eps = 1e-4))
    )
  
  p <- ggplot2::ggplot(d, ggplot2::aes(x = temperature, y = .data[[metric]],
                                       colour = drought, fill = drought)) +
    ggplot2::geom_point(size = 1.8, alpha = 0.85) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x,
                         linewidth = 0.9, alpha = 0.2) +
    ggplot2::scale_colour_manual(values = PAL$drought) +
    ggplot2::scale_fill_manual(values = PAL$drought) +
    ggplot2::scale_x_continuous(breaks = c(30, 35, 40, 45)) +
    ggplot2::facet_wrap(~ tissue, nrow = 2, scales = "free_y") +
    ggplot2::labs(
      x = "Temperature (°C)", y = metric,
      colour = "Drought", fill = "Drought",
      title = paste0(metric, " vs Temperature — ", kingdom_label)
    ) +
    theme_manuscript()
  
  if (annotate) {
    p <- p + ggplot2::geom_text(
      data = stats_df, inherit.aes = FALSE,
      ggplot2::aes(x = 30, y = Inf, label = label),
      hjust = 0, vjust = 1.15, size = 2.6, colour = "grey20"
    )
  }
  p
}