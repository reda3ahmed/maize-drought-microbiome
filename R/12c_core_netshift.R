# ============================================================================
# 12c_core_netshift.R — Core microbiome + NetShift driver analysis
# ============================================================================
# Two related analyses:
#   1. Core microbiome: taxa present in ≥80% of samples per group
#   2. NetShift: driver taxa whose network position shifts most CK → DS
# ----------------------------------------------------------------------------

run_core_netshift <- function(ps_16s_rare, ps_its_rare, ps_16s_da, ps_its_da, graph_tier2) {
  suppressPackageStartupMessages({
    library(tidyverse); library(phyloseq); library(igraph); library(here)
  })
  
  set.seed(42)
  
  cat("Tier 2 network names available:\n")
  print(names(graph_tier2))
  
  # ---- 2. Core microbiome per tissue × drought --------------------------------
  core_taxa <- function(ps, drought_level, tissue_filter = NULL, prev_threshold = 0.8) {
    sd_all <- data.frame(as.data.frame(phyloseq::sample_data(ps)), check.names = FALSE)
    mask <- as.character(sd_all$timepoint) == "3d" &
      as.character(sd_all$drought)   == drought_level
    if (!is.null(tissue_filter) && "tissue" %in% names(sd_all)) {
      mask <- mask & as.character(sd_all$tissue) == tissue_filter
    }
    keep <- as.character(sd_all$sample[mask])
    
    if (length(keep) < 4) return(NULL)
    
    ps_sub <- phyloseq::prune_samples(keep, ps)
    ps_sub <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_sub) > 0, ps_sub)
    
    otu <- as.matrix(phyloseq::otu_table(ps_sub))
    if (!phyloseq::taxa_are_rows(ps_sub)) otu <- t(otu)
    
    prev <- rowSums(otu > 0) / ncol(otu)
    core_ids <- rownames(otu)[prev >= prev_threshold]
    
    tax <- as.data.frame(phyloseq::tax_table(ps_sub), stringsAsFactors = FALSE)
    tax$asv <- rownames(tax)
    
    dplyr::filter(tax, asv %in% core_ids) |>
      dplyr::mutate(prevalence = prev[asv],
                    tissue = tissue_filter,
                    drought = drought_level)
  }
  
  build_cores <- function(ps, kingdom, tissues) {
    purrr::map_dfr(tissues, function(tis) {
      dplyr::bind_rows(
        core_taxa(ps, "CK", tis),
        core_taxa(ps, "DS", tis)
      ) |>
        dplyr::mutate(kingdom = kingdom)
    })
  }
  
  cores_16s <- build_cores(ps_16s_rare, "Bacteria", "root")
  cores_its <- build_cores(ps_its_rare, "Fungi",
                           c("root","stem","leaf","ear","tassel"))
  
  core_all <- dplyr::bind_rows(cores_16s, cores_its)
  
  core_summary <- core_all |>
    dplyr::group_by(kingdom, tissue, drought) |>
    dplyr::summarise(n_core = dplyr::n(),
                     core_asvs = paste(asv, collapse = ","),
                     .groups = "drop") |>
    dplyr::arrange(kingdom, tissue, drought)
  
  readr::write_csv(core_summary, here::here("output","tables","12c_core_summary.csv"))
  readr::write_csv(core_all,     here::here("output","tables","12c_core_taxa_long.csv"))
  
  cat("\n-- Core microbiome summary --\n")
  print(core_summary |> dplyr::select(-core_asvs), n = Inf)
  
  # ---- 5. NetShift driver score ----------------------------------------------
  netshift_drivers <- function(g_ck, g_ds, top_n = 15, label = "network") {
    if (is.null(g_ck) || is.null(g_ds)) return(NULL)
    
    nodes <- unique(c(igraph::V(g_ck)$name, igraph::V(g_ds)$name))
    
    deg_ck <- setNames(igraph::degree(g_ck, v = igraph::V(g_ck)), igraph::V(g_ck)$name)
    deg_ds <- setNames(igraph::degree(g_ds, v = igraph::V(g_ds)), igraph::V(g_ds)$name)
    btw_ck <- setNames(igraph::betweenness(g_ck, v = igraph::V(g_ck)), igraph::V(g_ck)$name)
    btw_ds <- setNames(igraph::betweenness(g_ds, v = igraph::V(g_ds)), igraph::V(g_ds)$name)
    
    d_ck <- ifelse(is.na(deg_ck[nodes]), 0, deg_ck[nodes])
    d_ds <- ifelse(is.na(deg_ds[nodes]), 0, deg_ds[nodes])
    b_ck <- ifelse(is.na(btw_ck[nodes]), 0, btw_ck[nodes])
    b_ds <- ifelse(is.na(btw_ds[nodes]), 0, btw_ds[nodes])
    
    deg_shift <- abs(d_ck - d_ds) / (d_ck + d_ds + 1)
    btw_shift <- abs(b_ck - b_ds) / (b_ck + b_ds + 1)
    presence_shift <- as.numeric((d_ck > 0) != (d_ds > 0))
    driver_score <- deg_shift + btw_shift + presence_shift
    
    tibble::tibble(
      network = label, taxon = nodes,
      degree_ck = d_ck, degree_ds = d_ds,
      betweenness_ck = b_ck, betweenness_ds = b_ds,
      deg_shift = deg_shift, btw_shift = btw_shift,
      presence_flip = presence_shift, driver_score = driver_score
    ) |>
      dplyr::arrange(dplyr::desc(driver_score)) |>
      dplyr::slice_head(n = top_n)
  }
  
  driver_pairs <- list(
    "ITS_root"   = c("ITS_root_CK", "ITS_root_DS"),
    "ITS_stem"   = c("ITS_stem_CK", "ITS_stem_DS"),
    "ITS_leaf"   = c("ITS_leaf_CK", "ITS_leaf_DS"),
    "ITS_ear"    = c("ITS_ear_CK", "ITS_ear_DS"),
    "ITS_tassel" = c("ITS_tassel_CK", "ITS_tassel_DS"),
    "16S_root"   = c("16S_root_CK", "16S_root_DS")
  )
  
  drivers_all <- purrr::map_dfr(names(driver_pairs), function(label) {
    pair <- driver_pairs[[label]]
    g_ck <- graph_tier2[[pair[1]]]
    g_ds <- graph_tier2[[pair[2]]]
    netshift_drivers(g_ck, g_ds, top_n = 15, label = label)
  })
  
  # --- DEFENSIVE GUARD: skip driver annotation if no networks available ---
  if (nrow(drivers_all) == 0 || !"network" %in% names(drivers_all)) {
    message("WARNING: No tier-2 networks available — skipping NetShift driver analysis.")
    drivers_all <- tibble::tibble(
      network = character(), taxon = character(),
      degree_ck = numeric(), degree_ds = numeric(),
      betweenness_ck = numeric(), betweenness_ds = numeric(),
      deg_shift = numeric(), btw_shift = numeric(),
      presence_flip = numeric(), driver_score = numeric(),
      kingdom = character(),
      phylum = character(),
      genus = character()
    )
  } else {
    # ---- 7. Annotate driver taxa with taxonomy ---------------------------------
    # Clean approach: strip any existing taxonomy columns from drivers_all, then join fresh
    tax_lookup <- dplyr::bind_rows(
      as.data.frame(phyloseq::tax_table(ps_16s_da), stringsAsFactors = FALSE) |>
        tibble::rownames_to_column("taxon") |>
        dplyr::select(taxon, phylum, class, order, family, genus, species) |>
        dplyr::mutate(kingdom = "Bacteria"),
      as.data.frame(phyloseq::tax_table(ps_its_da), stringsAsFactors = FALSE) |>
        tibble::rownames_to_column("taxon") |>
        dplyr::select(taxon, phylum, class, order, family, genus, species) |>
        dplyr::mutate(kingdom = "Fungi")
    )
    
    drivers_all <- drivers_all |>
      dplyr::select(
        network, taxon, degree_ck, degree_ds,
        betweenness_ck, betweenness_ds,
        deg_shift, btw_shift, presence_flip, driver_score
      ) |>
      dplyr::mutate(kingdom = ifelse(grepl("^16S", network), "Bacteria", "Fungi")) |>
      dplyr::left_join(tax_lookup, by = c("taxon", "kingdom"))
  }
  
  # Safeguard: guarantee columns exist (fallback if taxonomy join returns nothing)
  if (!"phylum" %in% names(drivers_all)) drivers_all$phylum <- NA_character_
  if (!"genus"  %in% names(drivers_all)) drivers_all$genus  <- NA_character_
  
  
  
  # ---- 8. Shared core taxa ---------------------------------------------------
  shared_core <- core_all |>
    dplyr::group_by(kingdom, tissue, asv) |>
    dplyr::summarise(n_drought = dplyr::n(), .groups = "drop") |>
    dplyr::filter(n_drought == 2) |>
    dplyr::left_join(core_all, by = c("kingdom","tissue","asv")) |>
    dplyr::distinct(kingdom, tissue, asv, .keep_all = TRUE)
  
  readr::write_csv(shared_core,  here::here("output","tables","12c_shared_core_taxa.csv"))
  readr::write_csv(drivers_all,  here::here("output","tables","12c_netshift_drivers.csv"))
  
  # UNCONDITIONAL SAFEGUARD — guarantees columns exist regardless of join behaviour
  for (col in c("phylum", "genus", "family", "order", "class", "species")) {
    if (!col %in% names(drivers_all)) drivers_all[[col]] <- NA_character_
  }
  
  cat("\n-- Top 5 NetShift drivers per network --\n")
  drivers_all |>
    dplyr::group_by(network) |>
    dplyr::slice_head(n = 5) |>
    dplyr::select(network, taxon, phylum, genus, degree_ck, degree_ds, driver_score) |>
    print(n = Inf)
  
  # ---- 9. Figures ------------------------------------------------------------
  fig_drivers <- drivers_all |>
    dplyr::group_by(network) |>
    dplyr::slice_head(n = 8) |>
    dplyr::ungroup() |>
    dplyr::mutate(label = paste0(taxon, "\n(",
                                 ifelse(is.na(genus) | genus == "Unclassified",
                                        phylum, genus), ")"),
                  label = forcats::fct_reorder(label, driver_score)) |>
    ggplot2::ggplot(ggplot2::aes(x = driver_score, y = label, fill = kingdom)) +
    ggplot2::geom_col(width = 0.75, colour = "grey20", linewidth = 0.15) +
    ggplot2::facet_wrap(~ network, ncol = 3, scales = "free_y") +
    ggplot2::scale_fill_manual(values = c(Bacteria = "#4C72B0", Fungi = "#D6616B")) +
    ggplot2::labs(x = "NetShift driver score", y = NULL, fill = "Kingdom",
                  title = "Top drought-driver taxa — network position change") +
    theme_manuscript(base_size = 9) +
    ggplot2::theme(legend.position = "bottom")
  
  save_fig(fig_drivers, "12c_netshift_drivers", width = 12, height = 10)
  
  fig_core <- core_summary |>
    ggplot2::ggplot(ggplot2::aes(x = tissue, y = n_core, fill = drought)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.75),
                      width = 0.7, colour = "grey20", linewidth = 0.2) +
    ggplot2::facet_wrap(~ kingdom, scales = "free_y") +
    ggplot2::scale_fill_manual(values = PAL$drought) +
    ggplot2::labs(x = NULL, y = "Number of core taxa (≥80% prevalence)",
                  fill = "Drought",
                  title = "Core microbiome per tissue and drought treatment") +
    theme_manuscript() +
    ggplot2::theme(legend.position = "bottom")
  
  save_fig(fig_core, "12c_core_counts", width = 8, height = 4.5)
  
  list(core = core_summary, shared = shared_core, drivers = drivers_all)
}

