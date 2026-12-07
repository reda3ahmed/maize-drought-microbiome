# ============================================================================
# 08_composition.R — Publication-quality taxonomic composition figures
# ============================================================================

# ---- 1. Aggregate counts per treatment group -------------------------------
# Instead of per-sample bars, we aggregate replicates within each treatment
# combination. This gives readable bars (~4 replicates worth of data each).
aggregate_by_treatment <- function(ps, rank, top_n = 12,
                                   na_label = "Unclassified",
                                   group_vars = c("tissue", "drought", "temperature_f")) {
  ps_agg <- phyloseq::tax_glom(ps, taxrank = rank, NArm = FALSE)
  df <- phyloseq::psmelt(ps_agg)
  df[[rank]] <- dplyr::coalesce(df[[rank]], na_label)
  
  # Keep top N taxa by total abundance; collapse the rest into "Other"
  keep <- df |>
    dplyr::group_by(.data[[rank]]) |>
    dplyr::summarise(total = sum(Abundance), .groups = "drop") |>
    dplyr::slice_max(total, n = top_n) |>
    dplyr::pull(1)
  
  df[[rank]] <- dplyr::if_else(df[[rank]] %in% keep, df[[rank]], "Other")
  
  # Aggregate to group level
  df |>
    dplyr::group_by(dplyr::across(dplyr::all_of(c(group_vars, rank)))) |>
    dplyr::summarise(reads = sum(Abundance), .groups = "drop") |>
    dplyr::group_by(dplyr::across(dplyr::all_of(group_vars))) |>
    dplyr::mutate(rel = reads / sum(reads)) |>
    dplyr::ungroup()
}

# ---- 2. Publication-quality stacked bar ------------------------------------
# Design: facet by tissue (rows), x = temperature, dodged bars for CK / DS.
fig_stacked_bar <- function(df_agg, rank, kingdom_label,
                            fill_palette = NULL) {
  
  d <- df_agg |>
    dplyr::mutate(
      temp_f  = factor(temperature_f, levels = c(30, 35, 40, 45)),
      drought = factor(drought, levels = c("CK", "DS"))
    )
  
  # Order taxa by mean abundance (largest at bottom of stack)
  tax_order <- d |>
    dplyr::group_by(.data[[rank]]) |>
    dplyr::summarise(m = mean(rel), .groups = "drop") |>
    dplyr::arrange(m) |>
    dplyr::pull(1)
  tax_order <- c(setdiff(tax_order, "Other"), "Other")
  d[[rank]] <- factor(d[[rank]], levels = tax_order)
  
  ggplot2::ggplot(d, ggplot2::aes(x = temp_f, y = rel, fill = .data[[rank]])) +
    ggplot2::geom_col(width = 0.85, colour = "grey20", linewidth = 0.15) +
    ggplot2::facet_grid(tissue ~ drought,
                        scales = "free_y", space = "free_y",
                        switch = "y") +
    ggplot2::scale_y_continuous(expand = c(0, 0),
                                labels = scales::label_percent(accuracy = 1)) +
    ggplot2::labs(
      x = "Temperature (°C)", y = "Relative abundance",
      fill = stringr::str_to_sentence(rank),
      title = paste0(rank, "-level composition — ", kingdom_label)
    ) +
    theme_manuscript() +
    ggplot2::theme(
      strip.placement     = "outside",
      strip.text.y.left   = ggplot2::element_text(angle = 0, face = "bold"),
      strip.text.x        = ggplot2::element_text(face = "bold"),
      panel.spacing       = ggplot2::unit(2, "pt"),
      legend.position     = "right"
    )
}

# ---- 3. Genus heatmap with full treatment info ----------------------------
# Design: facet by tissue; x = drought_temperature combos; y = top genera.
fig_genus_heatmap <- function(df_agg, rank, kingdom_label,
                              top_n = 15, min_rel = 1e-3,
                              facet_by = "tissue") {
  
  d <- df_agg |>
    dplyr::mutate(
      temp_f  = factor(temperature_f, levels = c(30, 35, 40, 45)),
      drought = factor(drought, levels = c("CK", "DS")),
      x_lab   = factor(
        paste0(as.character(drought), "_", temp_f),
        levels = c(paste0("CK_", c(30, 35, 40, 45)),
                   paste0("DS_", c(30, 35, 40, 45)))
      )
    )
  
  # Keep taxa that are both abundant and variable
  keep <- d |>
    dplyr::group_by(.data[[rank]]) |>
    dplyr::summarise(
      m = mean(rel),
      s = stats::sd(rel),
      .groups = "drop"
    ) |>
    dplyr::filter(m >= min_rel) |>
    dplyr::slice_max(m, n = top_n) |>
    dplyr::pull(1)
  
  d <- d |> dplyr::filter(.data[[rank]] %in% keep)
  
  # Order taxa by mean abundance (most abundant at top)
  tax_levels <- d |>
    dplyr::group_by(.data[[rank]]) |>
    dplyr::summarise(m = mean(rel), .groups = "drop") |>
    dplyr::arrange(m) |>
    dplyr::pull(1)
  d[[rank]] <- factor(d[[rank]], levels = tax_levels)
  
  d$x_lab <- droplevels(d$x_lab)
  
  ggplot2::ggplot(d, ggplot2::aes(x = x_lab, y = .data[[rank]], fill = rel)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
    ggplot2::facet_grid(stats::as.formula(paste(facet_by, "~ .")),
                        scales = "free", space = "free") +
    ggplot2::scale_fill_viridis_c(
      trans  = scales::pseudo_log_trans(sigma = 1e-4),
      labels = scales::label_percent(accuracy = 0.1),
      option = "D"
    ) +
    ggplot2::labs(x = NULL, y = NULL, fill = "Mean rel.\nabundance",
                  title = paste0("Top ", top_n, " ", rank, " — ", kingdom_label)) +
    theme_manuscript() +
    ggplot2::theme(
      axis.text.x  = ggplot2::element_text(angle = 45, hjust = 1, size = 8),
      axis.text.y  = ggplot2::element_text(size = 9),
      panel.grid   = ggplot2::element_blank(),
      strip.text.y = ggplot2::element_text(angle = 0, face = "bold")
    )
}

# ---- 4. Drought shift table (fixed) ----------------------------------------
# Compare mean rel abundance CK vs DS per tissue × phylum/rank
rank_drought_shift <- function(df_agg, rank) {
  df_agg |>
    dplyr::group_by(tissue, drought, .data[[rank]]) |>
    dplyr::summarise(rel = mean(rel), .groups = "drop") |>
    tidyr::pivot_wider(
      id_cols    = c(tissue, !!rlang::sym(rank)),
      names_from = drought,
      values_from = rel,
      values_fill = 0
    ) |>
    dplyr::rename(CK = CK, DS = DS) |>
    dplyr::mutate(
      direction = dplyr::case_when(
        CK == 0 & DS > 0 ~ "DS-only",
        DS == 0 & CK > 0 ~ "CK-only",
        CK == 0 & DS == 0 ~ "Absent",
        TRUE ~ "Both"
      ),
      log2FC = dplyr::if_else(CK > 0 & DS > 0,
                              log2(DS / CK), NA_real_),
      delta  = DS - CK
    ) |>
    dplyr::arrange(tissue, dplyr::desc(abs(delta)))
}