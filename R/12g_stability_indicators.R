# ============================================================================
# 12g_stability_indicators.R — Network stability + indicator species
# ============================================================================

run_stability_indicators <- function(ps_16s, ps_its, graph_tier2) {
  suppressPackageStartupMessages({
    library(tidyverse); library(phyloseq); library(igraph)
    library(microbiome); library(indicspecies)
    library(here)
  })
  
  set.seed(42)
  
  message("\n=== Priority 7 — Network stability ===")
  
  # ---- 2. Robustness ---------------------------------------------------------
  robustness_curve <- function(g, mode = c("random", "targeted"), n_steps = 50, seed = 42) {
    mode <- match.arg(mode)
    n <- igraph::vcount(g)
    if (n == 0) return(NULL)
    set.seed(seed)
    ord <- if (mode == "targeted") order(igraph::degree(g), decreasing = TRUE) else sample.int(n)
    
    steps <- unique(round(seq(1, n, length.out = n_steps)))
    sizes <- numeric(length(steps))
    for (i in seq_along(steps)) {
      keep <- setdiff(seq_len(n), ord[seq_len(steps[i])])
      if (length(keep) < 2) { sizes[i] <- 0; next }
      sizes[i] <- max(igraph::components(igraph::induced_subgraph(g, keep))$csize) / n
    }
    tibble::tibble(removal_frac = (steps - 1) / (n - 1), giant_frac = sizes, mode = mode)
  }
  
  net_names <- c("ITS_root_CK", "ITS_root_DS", "ITS_stem_CK", "ITS_stem_DS",
                 "ITS_leaf_CK", "ITS_leaf_DS", "ITS_ear_CK", "ITS_ear_DS",
                 "ITS_tassel_CK", "ITS_tassel_DS", "16S_root_CK", "16S_root_DS")
  
  robustness_all <- purrr::map_dfr(net_names, function(nm) {
    g <- graph_tier2[[nm]]
    if (is.null(g)) return(NULL)
    dplyr::bind_rows(
      robustness_curve(g, "random", 50, 42) |> dplyr::mutate(network = nm),
      robustness_curve(g, "targeted", 50, 42) |> dplyr::mutate(network = nm)
    )
  })
  
  stability_summary <- robustness_all |>
    dplyr::group_by(network, mode) |>
    dplyr::summarise(
      auc = sum(diff(removal_frac) * (head(giant_frac, -1) + tail(giant_frac, -1)) / 2),
      max_drop = max(-diff(giant_frac), na.rm = TRUE),
      half_life = { hit <- which(giant_frac < 0.5); if (length(hit) == 0) 1 else removal_frac[hit[1]] },
      .groups = "drop"
    )
  
  # ---- 3. Cohesion -----------------------------------------------------------
  cohesion_per_ps <- function(ps, label) {
    if (phyloseq::nsamples(ps) < 8) return(NULL)
    otu <- phyloseq::otu_table(ps)@.Data
    if (phyloseq::taxa_are_rows(ps)) otu <- t(otu)
    otu <- matrix(as.numeric(otu), nrow = nrow(otu), ncol = ncol(otu), dimnames = dimnames(otu))
    rel <- otu / rowSums(otu)
    rel <- rel[, colSums(rel) > 0, drop = FALSE]
    if (ncol(rel) < 5) return(NULL)
    
    cor_mat <- suppressWarnings(stats::cor(rel, method = "spearman"))
    cor_mat[is.na(cor_mat)] <- 0; diag(cor_mat) <- 0
    pos_mat <- pmax(cor_mat, 0); neg_mat <- pmin(cor_mat, 0)
    
    pos_coh <- numeric(nrow(rel)); neg_coh <- numeric(nrow(rel))
    for (i in seq_len(nrow(rel))) {
      w <- as.numeric(rel[i, ]); ww <- outer(w, w)
      denom <- sum(ww) - sum(w^2)
      if (denom > 0) {
        pos_coh[i] <- sum(pos_mat * ww) / denom
        neg_coh[i] <- sum(neg_mat * ww) / denom
      }
    }
    sd <- data.frame(as.data.frame(phyloseq::sample_data(ps)), check.names = FALSE)
    sd$sample <- rownames(sd)
    data.frame(sample = rownames(rel), positive = pos_coh, negative = neg_coh, stringsAsFactors = FALSE) |>
      dplyr::left_join(sd[, c("sample","drought","temperature","tissue","timepoint")], by = "sample") |>
      dplyr::mutate(kingdom = label)
  }
  
  cohesion_all <- dplyr::bind_rows(
    cohesion_per_ps(ps_16s, "Bacteria"),
    cohesion_per_ps(ps_its, "Fungi")
  ) |>
    dplyr::filter(as.character(timepoint) == "3d" | is.na(timepoint))
  
  cohesion_summary <- cohesion_all |>
    dplyr::group_by(kingdom, tissue, drought) |>
    dplyr::summarise(
      pos_mean = mean(positive, na.rm = TRUE),
      neg_mean = mean(negative, na.rm = TRUE),
      ratio    = pos_mean / abs(neg_mean),
      n        = dplyr::n(),
      .groups  = "drop"
    )
  
  message("\n=== Priority 8 — Indicator species ===")
  
  # ---- 4. Robust taxonomy extraction -----------------------------------------
  extract_tax_df <- function(ps, kingdom_label) {
    tt <- phyloseq::tax_table(ps)
    df <- data.frame(as.data.frame(tt, stringsAsFactors = FALSE), check.names = FALSE)
    df$asv <- rownames(df); df$kingdom <- kingdom_label
    df[, c("asv", "kingdom", "phylum", "class", "order", "family", "genus", "species")]
  }
  tax_combined <- dplyr::bind_rows(
    extract_tax_df(ps_16s, "Bacteria"),
    extract_tax_df(ps_its, "Fungi")
  )
  
  # ---- 5. Indicator species --------------------------------------------------
  indval_run <- function(ps, group_col, tissue_filter, kingdom, level_label) {
    sd <- data.frame(as.data.frame(phyloseq::sample_data(ps)), check.names = FALSE)
    sd$sample <- rownames(sd)
    mask <- as.character(sd$timepoint) == "3d"
    if ("tissue" %in% names(sd)) mask <- mask & as.character(sd$tissue) == tissue_filter
    keep <- as.character(sd$sample[mask])
    if (length(keep) < 8) return(NULL)
    
    ps_sub <- phyloseq::prune_samples(keep, ps)
    ps_sub <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_sub) > 0, ps_sub)
    otu <- as.matrix(phyloseq::otu_table(ps_sub))
    if (phyloseq::taxa_are_rows(ps_sub)) otu <- t(otu)
    
    sd_sub <- data.frame(as.data.frame(phyloseq::sample_data(ps_sub)), check.names = FALSE)
    grp_f <- droplevels(factor(sd_sub[[group_col]]))
    if (length(levels(grp_f)) < 2 || min(table(grp_f)) < 3) return(NULL)
    
    set.seed(42)
    res <- indicspecies::multipatt(otu, cluster = grp_f, func = "IndVal.g",
                                   duleg = TRUE, control = how(nperm = 999))
    
    sign_tbl <- tryCatch(as.data.frame(res$sign), error = function(e) NULL)
    if (is.null(sign_tbl) || nrow(sign_tbl) == 0) return(NULL)
    
    nm <- names(sign_tbl)
    p_col  <- grep("p.*val", nm, ignore.case = TRUE, value = TRUE, perl = TRUE)[1]
    st_col <- grep("^stat$|indval", nm, ignore.case = TRUE, value = TRUE, perl = TRUE)[1]
    
    if (is.na(p_col) || is.na(st_col)) {
      message("  unrecognized columns for ", kingdom, "/", tissue_filter)
      return(NULL)
    }
    
    sign_tbl$taxon    <- rownames(sign_tbl)
    sign_tbl$stat_val <- sign_tbl[[st_col]]
    sign_tbl$p_val    <- sign_tbl[[p_col]]
    
    if ("index" %in% names(sign_tbl)) {
      idx <- as.character(sign_tbl$index)
      lvls <- levels(grp_f)
      sign_tbl$ind_group <- vapply(idx, function(x) {
        parts <- as.integer(strsplit(x, "\\+")[[1]])
        parts <- parts[!is.na(parts) & parts <= length(lvls)]
        if (length(parts) == 0) return(NA_character_)
        paste(lvls[parts], collapse = "+")
      }, character(1))
    } else {
      s_cols <- grep("^s\\.", names(sign_tbl), value = TRUE)
      if (length(s_cols) > 0) {
        group_mat <- as.matrix(sign_tbl[, s_cols, drop = FALSE])
        best_idx  <- max.col(group_mat, ties.method = "first")
        sign_tbl$ind_group <- sub("^s\\.", "", s_cols[best_idx])
      } else {
        sign_tbl$ind_group <- NA_character_
      }
    }
    
    sign_tbl <- sign_tbl[!is.na(sign_tbl$p_val) & sign_tbl$p_val < 0.05, , drop = FALSE]
    if (nrow(sign_tbl) == 0) return(NULL)
    
    tibble::tibble(
      taxon     = sign_tbl$taxon,
      ind_group = sign_tbl$ind_group,
      stat      = sign_tbl$stat_val,
      p.value   = sign_tbl$p_val,
      level     = level_label,
      tissue    = tissue_filter,
      kingdom   = kingdom
    )
  }
  
  # ---- 6. Execute across levels ----------------------------------------------
  indval_results <- list()
  for (tm in list(c("Bacteria", "16S"), c("Fungi", "ITS"))) {
    ps <- if (tm[2] == "16S") ps_16s else ps_its
    tissues <- if (tm[2] == "16S") "root" else c("root","stem","leaf","ear","tassel")
    
    if (tm[2] == "ITS") {
      sd_its <- data.frame(as.data.frame(phyloseq::sample_data(ps)), check.names = FALSE)
      sd_its$drought_temp <- paste(sd_its$drought, sd_its$temperature_f, sep = "_")
      phyloseq::sample_data(ps) <- phyloseq::sample_data(sd_its)
    }
    
    for (tis in tissues) {
      for (level in c("drought", "temperature_f", "drought_temp")) {
        lvl_name <- ifelse(level == "drought_temp", "drought_x_temperature", level)
        r <- indval_run(ps, level, tis, tm[1], lvl_name)
        if (!is.null(r)) indval_results[[paste(tm[1], tis, lvl_name, sep="_")]] <- r
      }
    }
  }
  
  # ---- 7. Clean Join & FDR ---------------------------------------------------
  indval_all <- dplyr::bind_rows(indval_results)
  
  if (nrow(indval_all) > 0) {
    indval_all <- indval_all |>
      dplyr::left_join(tax_combined, by = c("taxon" = "asv", "kingdom")) |>
      dplyr::group_by(level, kingdom, tissue) |>
      dplyr::mutate(p_adj = stats::p.adjust(p.value, method = "BH")) |>
      dplyr::ungroup() |>
      dplyr::filter(p_adj < 0.05) |>
      dplyr::arrange(level, kingdom, tissue, p_adj)
    
    readr::write_csv(indval_all, here::here("output","tables","12h_indicator_species.csv"))
  }
  
  # ---- 8. Figures ------------------------------------------------------------
  if (nrow(indval_all) > 0 && "genus" %in% names(indval_all)) {
    fig_indval <- indval_all |>
      dplyr::filter(level == "drought") |>
      dplyr::group_by(kingdom, tissue) |>
      dplyr::slice_max(stat, n = 10) |>
      dplyr::ungroup() |>
      dplyr::mutate(
        lbl = dplyr::coalesce(
          dplyr::na_if(genus, "Unclassified"),
          dplyr::na_if(family, "Unclassified"),
          dplyr::na_if(phylum, "Unclassified"),
          paste0("ASV ", sub("^ASV", "", taxon))),
        label = paste0(kingdom, "/", tissue, "\n", lbl),
        label = forcats::fct_reorder(label, stat)) |>
      ggplot2::ggplot(ggplot2::aes(x = stat, y = label, fill = kingdom)) +
      ggplot2::geom_col(width = 0.75, colour = "grey20", linewidth = 0.15) +
      ggplot2::scale_fill_manual(values = c(Bacteria = "#4C72B0", Fungi = "#D6616B")) +
      ggplot2::labs(x = "IndVal statistic", y = NULL, fill = "Kingdom",
                    title = "Top drought indicator species per tissue") +
      theme_manuscript(base_size = 9) +
      ggplot2::theme(legend.position = "bottom")
  } else {
    fig_indval <- ggplot2::ggplot() + ggplot2::theme_void()
  }
  
  fig_robust <- if(nrow(robustness_all) > 0) {
    ggplot2::ggplot(robustness_all, ggplot2::aes(x = removal_frac, y = giant_frac, colour = network)) +
      ggplot2::geom_line(linewidth = 0.8) +
      ggplot2::facet_wrap(~ mode) +
      theme_manuscript() + ggplot2::theme(legend.position = "none")
  } else ggplot2::ggplot() + ggplot2::theme_void()
  
  fig_stab_auc <- if(nrow(stability_summary) > 0) {
    ggplot2::ggplot(stability_summary, ggplot2::aes(x = network, y = auc, fill = mode)) +
      ggplot2::geom_col(position = "dodge") +
      ggplot2::coord_flip() +
      theme_manuscript()
  } else ggplot2::ggplot() + ggplot2::theme_void()
  
  fig_cohesion <- if(nrow(cohesion_summary) > 0) {
    ggplot2::ggplot(cohesion_summary, ggplot2::aes(x = tissue, y = ratio, fill = drought)) +
      ggplot2::geom_col(position = "dodge") +
      ggplot2::facet_wrap(~ kingdom, scales = "free_y") +
      ggplot2::scale_fill_manual(values = PAL$drought) +
      theme_manuscript()
  } else ggplot2::ggplot() + ggplot2::theme_void()
  
  list(stab_sum = stability_summary, coh_sum = cohesion_summary, indval = indval_all, 
       fig_robust = fig_robust, fig_auc = fig_stab_auc, fig_coh = fig_cohesion, 
       fig_indval = fig_indval,
       graph_tier2 = graph_tier2)   # <-- ADD THIS LINE
}

