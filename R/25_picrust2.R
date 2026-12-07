# ============================================================================
# 25_picrust2.R — Bacterial functional prediction via PICRUSt2 (external)
# ============================================================================
run_picrust2 <- function(ps_16s, picrust2_env = "picrust2", threads = 4) {
  suppressPackageStartupMessages({
    library(tidyverse); library(phyloseq); library(here)
  })
  
  out_dir <- here::here("output", "picrust2")
  fs::dir_create(out_dir)
  
  # The correct output file has a .gz extension
  ko_file <- file.path(out_dir, "picrust2_out", "KO_metagenome_out", "pred_metagenome_unstrat.tsv.gz")
  
  # ONLY run PICRUSt2 if the result file does NOT exist.
  if (!file.exists(ko_file)) {
    
    # If it exists, it must be a failed/partial run, so we clear it.
    if (fs::dir_exists(file.path(out_dir, "picrust2_out"))) {
      fs::dir_delete(file.path(out_dir, "picrust2_out"))
    }
    
    # 1. Export ASV table and representative sequences
    otu <- as.data.frame(phyloseq::otu_table(ps_16s))
    otu <- tibble::rownames_to_column(otu, "ASV")
    readr::write_tsv(otu, file.path(out_dir, "asv_table.tsv"))
    
    seqs <- phyloseq::refseq(ps_16s)
    Biostrings::writeXStringSet(seqs, file.path(out_dir, "asv_seqs.fna"))
    
    wsl_path <- function(win_path) {
      p <- gsub("\\\\", "/", win_path)
      sub("^([A-Za-z]):/", "/mnt/\\L\\1/", p, perl = TRUE)
    }
    
    # 2. Run PICRUSt2 via conda
    conda_bin <- "/home/reda07/miniconda3/bin/conda" 
    
    # WE ADD env R_PROFILE_USER=/dev/null to prevent renv from loading in WSL!
    cmd <- sprintf(
      "wsl env R_PROFILE_USER=/dev/null RENV_CONFIG_AUTOLOADER_ENABLED=FALSE %s run --no-capture-output -n %s picrust2_pipeline.py -s %s -i %s -o %s -p %s --in_traits EC,KO",
      conda_bin,
      picrust2_env,
      wsl_path(file.path(out_dir, "asv_seqs.fna")),
      wsl_path(file.path(out_dir, "asv_table.tsv")),
      wsl_path(file.path(out_dir, "picrust2_out")),
      as.character(threads)
    )
    
    message("Running PICRUSt2 (takes ~30 mins)...")
    exit_code <- system(cmd)
    
    if (exit_code != 0 || !file.exists(ko_file)) {
      warning("PICRUSt2 failed or output is missing.")
      return(NULL)
    }
  } else {
    message("PICRUSt2 output already exists! Skipping the 30-minute WSL run.")
  }
  
  # 3. Import predicted KO abundances (readr handles .gz natively)
  message("Importing PICRUSt2 results...")
  # The correct output file has a .gz extension
  ko_file <- file.path(out_dir, "picrust2_out", "KO_metagenome_out", "pred_metagenome_unstrat.tsv.gz")
  if (!file.exists(ko_file)) return(NULL)
  ko_df <- readr::read_tsv(ko_file, show_col_types = FALSE)
  
  # --- FIX: Force the first column to be named "function." ---
  colnames(ko_df)[1] <- "function."
  # -----------------------------------------------------------
  
  # Summarise KO abundance per treatment × tissue
  ko_long <- ko_df |>
    tidyr::pivot_longer(-function., names_to = "Sample", values_to = "abundance")
  
  sd <- data.frame(phyloseq::sample_data(ps_16s), check.names = FALSE) |>
    tibble::rownames_to_column("Sample") |>
    dplyr::select(Sample, tissue, drought, temperature_f, timepoint)
  
  ko_full <- ko_long |> dplyr::left_join(sd, by = "Sample") # Full unsummarized KO
  
  ko_summary <- ko_full |>
    dplyr::group_by(tissue, drought, temperature_f, function.) |>
    dplyr::summarise(mean_abundance = mean(abundance, na.rm = TRUE), .groups = "drop")
  
  
  # 4. Import EC abundances (NEW)
  ec_file <- file.path(out_dir, "picrust2_out", "EC_metagenome_out", "pred_metagenome_unstrat.tsv.gz")
  ec_summary <- NULL; ec_full <- NULL; fig_ec <- NULL
  
  if (file.exists(ec_file)) {
    ec_df <- readr::read_tsv(ec_file, show_col_types = FALSE) 
    # --- FIX: Force the first column to be named "function." ---
    colnames(ec_df)[1] <- "function."
  
    ec_long <- ec_df |> tidyr::pivot_longer(-function., names_to = "Sample", values_to = "abundance")
    
    ec_full <- ec_long |> dplyr::left_join(sd, by = "Sample")
    
    ec_summary <- ec_full |>
      dplyr::group_by(tissue, drought, temperature_f, function.) |>
      dplyr::summarise(mean_abundance = mean(abundance, na.rm = TRUE), .groups = "drop")
  
    
    # --- Add NSI import ---
    # (Adjust the path if your PICRUSt2 version names the file differently)
    nsi_file <- file.path(out_dir, "picrust2_out", "intermediate", "hsp", "marker_nsti_predicted.tsv")
    nsi_df <- if(file.exists(nsi_file)) readr::read_tsv(nsi_file, show_col_types = FALSE) else NULL
    
   
    # Create EC Plot
    top_ec <- ec_summary |> dplyr::group_by(function.) |> 
      dplyr::summarise(m = mean(mean_abundance)) |> dplyr::slice_max(m, n = 20) |> dplyr::pull(function.)
    
    fig_ec <- ec_summary |>
      dplyr::filter(function. %in% top_ec) |>
      dplyr::mutate(
        temp_f = factor(temperature_f, levels = c(30, 35, 40, 45)),
        drought = factor(drought, levels = c("CK", "DS"))
      ) |>
      ggplot2::ggplot(ggplot2::aes(x = temp_f, y = function., fill = mean_abundance)) +
      ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
      ggplot2::facet_grid(tissue ~ drought, scales = "free", space = "free") +
      ggplot2::scale_fill_viridis_c(trans = "log10", labels = scales::label_comma()) +
      ggplot2::labs(x = "Temperature (°C)", y = NULL, fill = "Mean\nabundance", title = "PICRUSt2 EC abundance (top 20)") +
      theme_manuscript() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
  }
  
  list(
    raw = ko_df, summary = ko_summary, full_data = ko_full, n_ko = nrow(ko_df),
    ec_summary = ec_summary, ec_full = ec_full, fig_ec = fig_ec, nsi = nsi_df
  )
 
}

plot_picrust2 <- function(picrust2_res) {
  if (is.null(picrust2_res)) return(ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::labs(title = "PICRUSt2: No data"))
  
  # Top 20 KOs by mean abundance
  top_ko <- picrust2_res$summary |>
    dplyr::group_by(function.) |>
    dplyr::summarise(m = mean(mean_abundance, na.rm = TRUE), .groups = "drop") |>
    dplyr::slice_max(m, n = 20) |>
    dplyr::pull(function.)
  
  picrust2_res$summary |>
    dplyr::filter(function. %in% top_ko) |>
    dplyr::mutate(
      temp_f = factor(temperature_f, levels = c(30, 35, 40, 45)),
      drought = factor(drought, levels = c("CK", "DS"))
    ) |>
    ggplot2::ggplot(ggplot2::aes(x = temp_f, y = function., fill = mean_abundance)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.3) +
    ggplot2::facet_grid(tissue ~ drought, scales = "free", space = "free") +
    ggplot2::scale_fill_viridis_c(trans = "log10", labels = scales::label_comma()) +
    ggplot2::labs(x = "Temperature (°C)", y = NULL, fill = "Mean\nabundance",
                  title = "PICRUSt2 predicted KO abundance (top 20)") +
    theme_manuscript() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

plot_functional_pcoa <- function(picrust2_res, ps_16s, type = "KO") {
  if (is.null(picrust2_res)) return(NULL)
  
  if (type == "KO") {
    df <- picrust2_res$raw
    mat <- df |> tibble::column_to_rownames("function.") |> t() |> as.data.frame()
  } else {
    if (is.null(picrust2_res$ec_full)) return(NULL)
    df <- picrust2_res$ec_full |>
      dplyr::select(Sample, function., abundance) |>
      tidyr::pivot_wider(names_from = function., values_from = abundance, values_fill = 0)
    mat <- df |> tibble::column_to_rownames("Sample") |> as.data.frame()
  }
  
  mat[] <- lapply(mat, as.numeric)
  dist_bc <- vegan::vegdist(mat, method = "bray")
  pcoa_res <- ape::pcoa(dist_bc)
  
  coords <- as.data.frame(pcoa_res$vectors[, 1:2])
  colnames(coords) <- c("Axis.1", "Axis.2")
  coords$Sample <- rownames(coords)
  var_exp <- round(pcoa_res$values$Relative_eig[1:2] * 100, 1)
  
  sd <- data.frame(phyloseq::sample_data(ps_16s), check.names = FALSE) |>
    tibble::rownames_to_column("Sample") |>
    dplyr::select(Sample, tissue, drought, temperature_f)
  
  plot_df <- dplyr::left_join(coords, sd, by = "Sample") |>
    dplyr::mutate(
      temp_f = factor(temperature_f, levels = c(30, 35, 40, 45)),
      drought = factor(drought, levels = c("CK", "DS"))
    )
  
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = Axis.1, y = Axis.2, colour = temp_f, shape = drought)) +
    ggplot2::geom_point(size = 3.5, alpha = 0.8) +
    ggplot2::stat_ellipse(ggplot2::aes(group = temp_f), type = "norm", linetype = 2, alpha = 0.5) +
    # USE YOUR CUSTOM PALETTE HERE
    ggplot2::scale_colour_manual(values = PAL$temp) + 
    ggplot2::scale_shape_manual(values = c(CK = 16, DS = 17)) +
    ggplot2::labs(
      x = paste0("PCoA 1 (", var_exp[1], "%)"),
      y = paste0("PCoA 2 (", var_exp[2], "%)"),
      colour = "Temperature (°C)", shape = "Drought",
      title = paste0(type, " Functional Beta Diversity")
    ) +
    theme_manuscript() + ggplot2::theme(legend.position = "right")
  
  # Return BOTH the plot and the data
  return(list(plot = p, data = plot_df))
}