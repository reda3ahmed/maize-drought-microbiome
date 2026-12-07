run_funguild <- function(ps_its) {
  suppressPackageStartupMessages({
    library(tidyverse); library(phyloseq); library(FUNGuildR); library(here)
  })
  
  # 1. Extract taxonomy
  tax <- as.data.frame(phyloseq::tax_table(ps_its), stringsAsFactors = FALSE) |>
    tibble::rownames_to_column("ASV")
  
  # 2. Build taxonomy string
  tax_string <- tax |>
    dplyr::mutate(
      Taxonomy = paste(
        dplyr::coalesce(domain, "Fungi"), dplyr::coalesce(phylum, ""),
        dplyr::coalesce(class, ""), dplyr::coalesce(order, ""),
        dplyr::coalesce(family, ""), dplyr::coalesce(genus, ""),
        dplyr::coalesce(species, ""), sep = ";"
      )
    ) |> dplyr::select(ASV, Taxonomy)
  
  # 3. Run FUNGuildR
  input_df <- tax_string |> dplyr::mutate(row_id = ASV) |> dplyr::select(row_id, Taxonomy)
  
  guild_res_raw <- tryCatch({
    FUNGuildR::funguild_assign(input_df, tax_col = "Taxonomy")
  }, error = function(e) { message("FUNGuildR failed: ", e$message); NULL })
  if (is.null(guild_res_raw)) return(NULL)
  
  # 4. Re-attach ASV and filter
  stopifnot(nrow(guild_res_raw) == nrow(input_df))
  guild_res_full <- dplyr::bind_cols(guild_res_raw, input_df |> dplyr::select(ASV = row_id))
  
  guild_clean <- guild_res_full |>
    dplyr::filter(confidenceRanking %in% c("Highly Probable", "Probable")) |>
    dplyr::select(ASV, trophic_mode = trophicMode, guild = guild, confidence = confidenceRanking)
  
  # 5. Merge with abundance and TAXONOMY
  ps_ra <- phyloseq::transform_sample_counts(ps_its, function(x) x / sum(x))
  abund <- phyloseq::psmelt(ps_ra) |>
    dplyr::rename(ASV = OTU) |> # FIX psmelt naming
    dplyr::select(ASV, Sample, Abundance, tissue, drought, temperature_f, timepoint)
  
  # Join abund + guild + taxonomy
  tax_sub <- tax |> dplyr::select(ASV, phylum, class, order, family, genus)
  
  guild_abund_full <- abund |>
    dplyr::inner_join(guild_clean, by = "ASV") |>
    dplyr::left_join(tax_sub, by = "ASV")
  
  # 6. Summarise
  guild_summary <- guild_abund_full |>
    dplyr::group_by(tissue, drought, temperature_f, trophic_mode) |>
    dplyr::summarise(rel_abund = sum(Abundance), .groups = "drop") |>
    dplyr::group_by(tissue, drought, temperature_f) |>
    dplyr::mutate(rel_abund = rel_abund / sum(rel_abund)) |>
    dplyr::ungroup()
  
  # 7. New Figure: Guild level composition (Top 15)
  top_guilds <- guild_abund_full |>
    dplyr::group_by(guild) |>
    dplyr::summarise(tot = sum(Abundance)) |>
    dplyr::slice_max(tot, n = 15) |>
    dplyr::pull(guild)
  
  fig_guilds <- guild_abund_full |>
    dplyr::filter(guild %in% top_guilds) |>
    dplyr::group_by(tissue, drought, temperature_f, guild) |>
    dplyr::summarise(rel_abund = sum(Abundance), .groups = "drop") |>
    dplyr::group_by(tissue, drought, temperature_f) |>
    dplyr::mutate(rel_abund = rel_abund / sum(rel_abund)) |>
    dplyr::mutate(
      temp_f = factor(temperature_f, levels = c(30, 35, 40, 45)),
      drought = factor(drought, levels = c("CK", "DS"))
    ) |>
    ggplot2::ggplot(ggplot2::aes(x = temp_f, y = rel_abund, fill = guild)) +
    ggplot2::geom_col(width = 0.85, colour = "grey20", linewidth = 0.15) +
    ggplot2::facet_grid(tissue ~ drought, scales = "free_y", space = "free_y") +
    ggplot2::scale_y_continuous(expand = c(0, 0), labels = scales::label_percent()) +
    ggplot2::labs(x = "Temperature (°C)", y = "Relative abundance", fill = "Guild", title = "Top 15 Fungal Guilds") +
    theme_manuscript()
  
  list(
    clean     = guild_clean,
    full_data = guild_abund_full, # NEW: Unsummarized data
    abundance = guild_summary,
    fig_guilds = fig_guilds,      # NEW: Plot object
    n_assigned = nrow(guild_clean),
    n_total    = nrow(guild_res_raw)
  )
}