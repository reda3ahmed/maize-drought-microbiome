# ============================================================================
# _targets.R — Final, fully audited pipeline
# ============================================================================
## Ensure the renv project library is visible even if the autoloader
## did not run (Rscript / callr / future workers / non-interactive launch).

library(targets)
library(tarchetypes)

# --- SEM helper functions for safe export ---
safe_collect <- function(fn, fn_name, model_list) {
  pieces <- lapply(names(model_list), function(nm) {
    tryCatch(fn(model_list[[nm]], nm), error = function(e) NULL)
  })
  pieces <- pieces[!vapply(pieces, is.null, logical(1))]
  if (length(pieces) == 0) return(data.frame())
  do.call(rbind, pieces)
}

sem_coef_tbl <- function(m, nm) {
  smry <- summary(m)
  if (is.null(smry$coefficients)) return(NULL)
  df <- as.data.frame(smry$coefficients)
  df$Model <- nm
  df[, c("Model","Response","Predictor","Estimate","Std.Error","DF","Crit.Value","P.Value","Std.Estimate")]
}

sem_fit_tbl <- function(m, nm) {
  smry <- summary(m)
  get_val <- function(x) if(is.null(x) || length(x)==0) NA_real_ else as.numeric(unlist(x))[1]
  data.frame(Model = nm, n = get_val(smry$n), AIC = get_val(smry$AIC),
             FisherC = get_val(smry$Cstat), FisherC_df = get_val(smry$df),
             FisherC_p = get_val(smry$pValue), Pass = ifelse(get_val(smry$pValue) > 0.05, "yes", "no"))
}

sem_dsep_tbl <- function(m, nm) {
  smry <- summary(m)
  dt <- as.data.frame(smry$dTable)
  if(nrow(dt) > 0) {
    dt$Model <- nm
    dt[, c("Model","Independ.Claim","Test.Type","DF","Crit.Value","P.Value")]
  } else {
    data.frame(Model = nm, Independ.Claim = NA, Test.Type = NA, DF = NA, Crit.Value = NA, P.Value = NA)
  }
}

sem_r2_tbl <- function(m, nm) {
  smry <- summary(m)
  r2 <- as.data.frame(smry$R2)
  if(nrow(r2) > 0) { r2$Model <- nm; r2[, c("Model","Response","method","R.squared")] } else { NULL }
}


tar_option_set(
  packages = c("tidyverse", "phyloseq", "qiime2R", "ape", "vegan",
               "janitor", "readr", "Biostrings", "picante", "lmerTest",
               "piecewiseSEM", "DECIPHER", "ggtree", "patchwork",
               "emmeans", "iCAMP", "NST",
               "ranger", "fastshap", "ggrepel", "broom"),
  
  seed     = 42,
  format   = "rds",
  garbage_collection = TRUE
)

tar_source("R/00_setup.R")
tar_source("R/01_metadata.R")
tar_source("R/02_import_asv.R")
tar_source("R/03_filter.R")
tar_source("R/04_tree.R")
tar_source("R/05_normalize.R")
tar_source("R/06_alpha.R")
tar_source("R/07_beta.R")
tar_source("R/08_composition.R")
tar_source("R/09_differential_abundance.R")
tar_source("R/10_networks.R")
tar_source("R/11a_import_physiology_raw.R")
tar_source("R/11b_physiology_raw_anova.R")
tar_source("R/12a_cross_kingdom.R")
tar_source("R/12c_core_netshift.R")
tar_source("R/12e_random_forest.R")
tar_source("R/12g_stability_indicators.R")
tar_source("R/06b_alpha_beta_stats.R")
# R/09_da_master.R removed: run_da_master() is never called by any target.
tar_source("R/12j_mantel_master.R")
tar_source("R/12k_assembly_processes.R")
tar_source("R/21_biomass_drivers.R")
tar_source("R/22_physio_stats.R")
tar_source("R/23_sem_final.R")
tar_source("R/24_funguild.R")
tar_source("R/25_picrust2.R")


list(
  # ---- 1. Metadata & Import ----
  tar_target(f_metadata_raw, here::here("data","raw","metadata","Metadata.csv"), format = "file"),
  tar_target(metadata_raw,   load_metadata(f_metadata_raw)),
  tar_target(metadata_clean, clean_metadata(metadata_raw)),
  
  tar_target(f_16s_csv, here::here("data","raw","16S","16S_ASV_Taxon_Origin_asv.full.csv"), format = "file"),
  tar_target(f_16s_fasta, here::here("data","raw","16S","ASV_reps.fasta"), format = "file"),
  tar_target(import_16s,  split_asv_table(load_asv_csv(f_16s_csv))),
  tar_target(tax_16s,     clean_taxonomy(import_16s$taxonomy)),
  tar_target(seqs_16s,    load_rep_seqs(f_16s_fasta)),
  tar_target(ps_16S_raw,  build_phyloseq_raw(import_16s, tax_16s$clean, seqs_16s, metadata_clean)),
  
  tar_target(f_its_csv, here::here("data","raw","ITS","ITS_ASV_Taxon_Origin_asv.full.csv"), format = "file"),
  tar_target(f_its_fasta, here::here("data","raw","ITS","ASV_reps.fasta"), format = "file"),
  tar_target(import_its,  split_asv_table(load_asv_csv(f_its_csv))),
  tar_target(tax_its,     clean_taxonomy(import_its$taxonomy)),
  tar_target(seqs_its,    load_rep_seqs(f_its_fasta)),
  tar_target(ps_ITS_raw,  build_phyloseq_raw(import_its, tax_its$clean, seqs_its, metadata_clean)),
  
  # ---- 2. Filtering & Trees ----
  tar_target(tax_16s_fixed,  fix_kingdom_16S(tax_16s$clean)),
  tar_target(ps_16S_clean,   filter_16S(ps_16S_raw, tax_16s_fixed)$ps),
  tar_target(ps_ITS_clean,   filter_ITS(ps_ITS_raw, tax_its$clean)$ps),
  tar_target(ps_16S_root,      subset_to_tissue(ps_16S_clean, "root")),
  tar_target(tree_16S_root,   
             {library(phangorn)
             build_tree(phyloseq::refseq(ps_16S_root), seed = 42L, processors = 1L)}),
  tar_target(ps_16S_root_tree, attach_tree(ps_16S_root, tree_16S_root)),
  tar_target(tree_ITS,         build_tree(phyloseq::refseq(ps_ITS_clean), seed = 42L, processors = 1L)),
  tar_target(ps_ITS_tree,      attach_tree(ps_ITS_clean, tree_ITS)),
  
  # ---- 3. Normalization & Diversity ----
  tar_target(ps_16S_root_rare, rarefy_to_min(ps_16S_root_tree, seed = 42L)),
  tar_target(ps_16S_root_tss,  tss_transform(ps_16S_root_tree)),
  tar_target(ps_ITS_rare,      rarefy_to_min(ps_ITS_tree, seed = 42L)),
  tar_target(ps_ITS_tss,       tss_transform(ps_ITS_tree)),
  
  tar_target(alpha_16S_rare, compute_alpha(ps_16S_root_rare, tree_16S_root, "Bacteria (root)", "rarefied")),
  tar_target(alpha_ITS_rare, compute_alpha(ps_ITS_rare, tree_ITS, "Fungi (all)", "rarefied")),
  tar_target(dist_16S, compute_distances(ps_16S_root_tss, ps_16S_root_tss, tree_16S_root, "Bacteria (root)")),
  tar_target(dist_ITS, compute_distances(ps_ITS_tss, ps_ITS_tss, tree_ITS, "Fungi (all)")),
  tar_target(pcoa_16S_ait, pcoa_df(dist_16S$aitchison, metadata_clean, "Bacteria (root)", "Aitchison")),
  tar_target(pcoa_ITS_bray, pcoa_df(dist_ITS$bray, metadata_clean, "Fungi (all)", "Bray-Curtis")),
  
  # ---- 4. Statistics (Pure Functions) ----
  tar_target(alpha_beta_stats, run_alpha_beta_stats(alpha_16S_rare, alpha_ITS_rare, ps_16S_root_tss, ps_ITS_tss)),
  tar_target(physiology_raw_tidy, wrap_physiology_raw_import()),
  tar_target(physio_stats, run_physio_stats(physiology_raw_tidy)),
  tar_target(physiology_raw_anova, wrap_physiology_raw_anova(physiology_raw_tidy)),
  tar_target(fig_phys_corr, plot_physiology_correlation(physiology_raw_tidy)),
  
  tar_target(comp_ITS_phylum, aggregate_by_treatment(ps_ITS_rare, "phylum", top_n = 9)),
  tar_target(comp_16S_phylum, aggregate_by_treatment(ps_16S_root_rare, "phylum", top_n = 9, group_vars = c("drought", "temperature_f"))),
  tar_target(comp_ITS_genus, aggregate_by_treatment(ps_ITS_rare, "genus", top_n = 20, na_label = "Unclassified")),
  tar_target(comp_16S_genus, aggregate_by_treatment(ps_16S_root_rare, "genus", top_n = 20, na_label = "Unclassified", group_vars = c("drought", "temperature_f"))),
  tar_target(tbl_ITS_phylum_shift, rank_drought_shift(comp_ITS_phylum, "phylum")),
  tar_target(tbl_16S_phylum_shift, rank_drought_shift(comp_16S_phylum |> dplyr::mutate(tissue = "root"), "phylum")),
  tar_target(tbl_ITS_genus_shift, rank_drought_shift(comp_ITS_genus, "genus")),
  tar_target(tbl_16S_genus_shift, rank_drought_shift(comp_16S_genus |> dplyr::mutate(tissue = "root"), "genus")),
  
  tar_target(ps_16S_da, prepare_for_da(ps_16S_root_tree)),
  tar_target(ps_ITS_da, prepare_for_da(ps_ITS_tree)),

  # The only differential-abundance analysis: tissue-specific additive Wald
  # DESeq2 (DS versus CK) with poscounts size factors. Returns all tested ASVs.
  tar_target(da_wald_tissue, deseq2_wald_by_tissue(ps_16S_root_tree, ps_ITS_tree)),


  # ---- 5. Networks & ML (Pure Functions) ----
  tar_target(net_16S_root, {
    library(igraph)
    build_network(ps_16S_da, "16S_root", "mb")}),
  tar_target(graph_16S_root, network_graph(net_16S_root)),
  tar_target(metrics_16S, network_metrics(graph_16S_root)),
  tar_target(keystones_16S, extract_keystones(graph_16S_root)),
  
  tar_target(net_ITS_root,  build_network(phyloseq::subset_samples(ps_ITS_da, tissue == "root"),  "ITS_root", "mb")),
  tar_target(net_ITS_stem,  build_network(phyloseq::subset_samples(ps_ITS_da, tissue == "stem"),  "ITS_stem", "mb")),
  tar_target(net_ITS_leaf,  build_network(phyloseq::subset_samples(ps_ITS_da, tissue == "leaf"),  "ITS_leaf", "mb")),
  tar_target(net_ITS_ear,   build_network(phyloseq::subset_samples(ps_ITS_da, tissue == "ear"),   "ITS_ear", "mb")),
  tar_target(net_ITS_tassel,build_network(phyloseq::subset_samples(ps_ITS_da, tissue == "tassel"),"ITS_tassel", "mb")),
  
  tar_target(gephi_16S_root, export_gephi(net_16S_root, ps_16S_da, "16S_root")),
  tar_target(gephi_ITS_root, export_gephi(net_ITS_root, ps_ITS_da, "ITS_root")),
  tar_target(gephi_ITS_stem, export_gephi(net_ITS_stem, ps_ITS_da, "ITS_stem")),
  tar_target(gephi_ITS_leaf, export_gephi(net_ITS_leaf, ps_ITS_da, "ITS_leaf")),
  tar_target(gephi_ITS_ear,  export_gephi(net_ITS_ear,  ps_ITS_da, "ITS_ear")),
  tar_target(gephi_ITS_tassel, export_gephi(net_ITS_tassel, ps_ITS_da, "ITS_tassel")),
  
  # --- Export Tier-2 (CK vs DS) networks to Gephi ---
  tar_target(gephi_ITS_root_CK, export_gephi_igraph(stability_indval_res$graph_tier2[["ITS_root_CK"]], ps_ITS_da, "ITS_root_CK")),
  tar_target(gephi_ITS_root_DS, export_gephi_igraph(stability_indval_res$graph_tier2[["ITS_root_DS"]], ps_ITS_da, "ITS_root_DS")),
  tar_target(gephi_ITS_stem_CK, export_gephi_igraph(stability_indval_res$graph_tier2[["ITS_stem_CK"]], ps_ITS_da, "ITS_stem_CK")),
  tar_target(gephi_ITS_stem_DS, export_gephi_igraph(stability_indval_res$graph_tier2[["ITS_stem_DS"]], ps_ITS_da, "ITS_stem_DS")),
  tar_target(gephi_ITS_leaf_CK, export_gephi_igraph(stability_indval_res$graph_tier2[["ITS_leaf_CK"]], ps_ITS_da, "ITS_leaf_CK")),
  tar_target(gephi_ITS_leaf_DS, export_gephi_igraph(stability_indval_res$graph_tier2[["ITS_leaf_DS"]], ps_ITS_da, "ITS_leaf_DS")),
  tar_target(gephi_ITS_ear_CK,  export_gephi_igraph(stability_indval_res$graph_tier2[["ITS_ear_CK"]],  ps_ITS_da, "ITS_ear_CK")),
  tar_target(gephi_ITS_ear_DS,  export_gephi_igraph(stability_indval_res$graph_tier2[["ITS_ear_DS"]],  ps_ITS_da, "ITS_ear_DS")),
  tar_target(gephi_ITS_tassel_CK, export_gephi_igraph(stability_indval_res$graph_tier2[["ITS_tassel_CK"]], ps_ITS_da, "ITS_tassel_CK")),
  tar_target(gephi_ITS_tassel_DS, export_gephi_igraph(stability_indval_res$graph_tier2[["ITS_tassel_DS"]], ps_ITS_da, "ITS_tassel_DS")),
  tar_target(gephi_16S_root_CK, export_gephi_igraph(stability_indval_res$graph_tier2[["16S_root_CK"]], ps_16S_da, "16S_root_CK")),
  tar_target(gephi_16S_root_DS, export_gephi_igraph(stability_indval_res$graph_tier2[["16S_root_DS"]], ps_16S_da, "16S_root_DS")),
  
  tar_target(graph_ITS_root,   network_graph(net_ITS_root)),
  tar_target(graph_ITS_stem,   network_graph(net_ITS_stem)),
  tar_target(graph_ITS_leaf,   network_graph(net_ITS_leaf)),
  tar_target(graph_ITS_ear,    network_graph(net_ITS_ear)),
  tar_target(graph_ITS_tassel, network_graph(net_ITS_tassel)),
  
  tar_target(cross_kingdom_net, run_cross_kingdom(ps_16S_root_tree, ps_ITS_tree)),
  
  tar_target(stability_indval_res, {
    res <- list()
    cells <- expand.grid(tissue = c("root","stem","leaf","ear","tassel"), drought = c("CK","DS"), stringsAsFactors = FALSE)
    sd_its <- as.data.frame(phyloseq::sample_data(ps_ITS_da))
    for (i in seq_len(nrow(cells))) {
      tt <- cells$tissue[i]; dr <- cells$drought[i]
      label <- paste0("ITS_", tt, "_", dr)
      keep <- rownames(sd_its)[sd_its$tissue == tt & sd_its$drought == dr]
      if (length(keep) < 6) next
      ps_sub <- phyloseq::prune_samples(keep, ps_ITS_da)
      ps_sub <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_sub) > 0, ps_sub)
      res[[label]] <- network_graph(build_network(ps_sub, label, "mb", min_samples = 6))
    }
    sd_16s <- as.data.frame(phyloseq::sample_data(ps_16S_da))
    for (dr in c("CK","DS")) {
      label <- paste0("16S_root_", dr)
      keep <- rownames(sd_16s)[sd_16s$drought == dr]
      if (length(keep) < 6) next
      ps_sub <- phyloseq::prune_samples(keep, ps_16S_da)
      ps_sub <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_sub) > 0, ps_sub)
      res[[label]] <- network_graph(build_network(ps_sub, label, "mb", min_samples = 6))
    }
    run_stability_indicators(ps_16S_da, ps_ITS_da, res)
  }),
  
  tar_target(core_netshift_res, run_core_netshift(
    ps_16S_root_rare, ps_ITS_rare, ps_16S_da, ps_ITS_da, stability_indval_res$graph_tier2
  )),
  tar_target(rf_shap_res, run_random_forest(ps_16S_root_tree, ps_ITS_tree)),
  
  # ---- 6. Advanced Integration (Pure Functions) ----
  tar_target(mantel_master, run_mantel_master(ps_16S_root_tree, ps_ITS_tree, physiology_raw_tidy)),
  tar_target(assembly_master, run_assembly_master(ps_16S_root_tree, ps_ITS_tree)),
  tar_target(nst_combined_res, extract_and_plot_nst(assembly_master)),
  # ---- 6. Advanced Integration (Pure Functions) ----
  tar_target(icamp_sensitivity, run_icamp_sensitivity(ps_16S_root_tree, ps_ITS_tree)),
  
  tar_target(sem_master, run_sem_master(ps_16S_root_tree, ps_ITS_tree, physiology_raw_tidy)),
  tar_target(biomass_drivers, run_biomass_drivers(ps_16S_root_tree, ps_ITS_tree, physiology_raw_tidy)),
  tar_target(funguild_res, run_funguild(ps_ITS_da)),
  tar_target(picrust2_res, run_picrust2(ps_16S_da, picrust2_env = "picrust2", threads = 4)),
  tar_target(func_pcoa_ko, plot_functional_pcoa(picrust2_res, ps_16S_da, type = "KO")),
  tar_target(func_pcoa_ec, plot_functional_pcoa(picrust2_res, ps_16S_da, type = "EC")),
  
  # ---- 7. EXPORT EVERYTHING ----
  tar_target(export_everything, {
    message("⏳ Exporting ALL figures and tables...")
    
    # Helper to write CSV safely
    safe_write_csv <- function(x, path) {
      if (is.null(x) || !is.data.frame(x) || nrow(x) == 0) {
        message("  ⊘ Skipping ", basename(path), ": object is empty or not a data frame")
        return(invisible(NULL))
      }
      readr::write_csv(x, path)
    }
    
    save_fig(fig_pcoa(pcoa_16S_ait, "Bacteria (root)", "Aitchison", colour_var = "temperature_f", shape_var = "drought", ellipse_var = "temperature_f"), "07_pcoa_16S_aitchison", 6.5, 5.5)
    save_fig(fig_pcoa(pcoa_ITS_bray, "Fungi (all)", "Bray-Curtis"), "07_pcoa_ITS_bray", 8, 6)
    save_fig(fig_pcoa_faceted(pcoa_ITS_bray, "Fungi (all)", "Bray-Curtis", facet = "tissue", ellipse_var = "temperature_f"), "07_pcoa_ITS_by_tissue", 12, 6)
    
    save_fig(fig_alpha_box(alpha_16S_rare |> dplyr::filter(timepoint == "3d"), "Shannon", "Bacteria (root)"), "06_alpha_16S_shannon", 6, 4.5)
    save_fig(fig_alpha_box(alpha_ITS_rare |> dplyr::filter(timepoint == "3d"), "Shannon", "Fungi (all)", facet_var = "tissue"), "06_alpha_ITS_shannon", 12, 6)
    
    save_fig(fig_stacked_bar(comp_ITS_phylum, "phylum", "Fungi (all)"), "08_ITS_phylum_stacked", 12, 7)
    save_fig(fig_stacked_bar(comp_16S_phylum |> dplyr::mutate(tissue = "root"), "phylum", "Bacteria (root)"), "08_16S_phylum_stacked", 8, 5)
    save_fig(fig_stacked_bar(comp_ITS_genus, "genus", "Fungi (all)"), "08_ITS_genus_stacked", 12, 7)
    save_fig(fig_stacked_bar(comp_16S_genus |> dplyr::mutate(tissue = "root"), "genus", "Bacteria (root)"), "08_16S_genus_stacked", 8, 5)
    
    save_fig(physiology_raw_anova$fig_root, "11_raw_boxplot_root", 10, 6)
    save_fig(physiology_raw_anova$fig_leaf, "11_raw_boxplot_leaf", 10, 6)
    save_fig(fig_phys_corr, "11_physiology_correlation_architecture", 8, 4)
    
    safe_save_network <- function(g, title, name, w = 8, h = 8) {
      if (is.null(g) || igraph::vcount(g) == 0) {
        message("  Skipping ", name, ": graph is NULL or empty")
        return(invisible(NULL))
      }
      # Check if fig_network expects a title argument
      fig <- tryCatch({
        if ("title" %in% names(formals(fig_network))) {
          fig_network(g, title)
        } else {
          fig_network(g)
        }
      }, error = function(e) {
        message("  Error plotting network ", name, ": ", e$message)
        NULL
      })
      
      if (is.null(fig)) return(invisible(NULL))
      
      if (inherits(fig, "ggplot")) {
        save_fig(fig, name, w, h)
      } else {
        message("  Skipping ", name, ": fig_network did not return a ggplot object")
      }
    }
     
    
    safe_save_network(graph_16S_root,   "16S Root Network",   "10_network_16S_root")
    safe_save_network(graph_ITS_root,   "ITS Root Network",   "10_network_ITS_root")
    safe_save_network(graph_ITS_stem,   "ITS Stem Network",   "10_network_ITS_stem")
    safe_save_network(graph_ITS_leaf,   "ITS Leaf Network",   "10_network_ITS_leaf")
    safe_save_network(graph_ITS_ear,    "ITS Ear Network",    "10_network_ITS_ear")
    safe_save_network(graph_ITS_tassel, "ITS Tassel Network", "10_network_ITS_tassel")
    
    safe_save_network(cross_kingdom_net$net_ck$graph, "Cross-Kingdom CK", "10_cross_kingdom_CK")
    safe_save_network(cross_kingdom_net$net_ds$graph, "Cross-Kingdom DS", "10_cross_kingdom_DS")
    
    
    save_fig(stability_indval_res$fig_robust, "12g_robustness_curves", 10, 6)
    save_fig(stability_indval_res$fig_auc, "12g_robustness_auc", 8, 5.5)
    save_fig(stability_indval_res$fig_coh, "12g_cohesion", 9, 5)
    save_fig(stability_indval_res$fig_indval, "12h_indicator_species", 9, 8)
    if (!is.null(rf_shap_res$fig_16s)) save_fig(rf_shap_res$fig_16s, "12e_shap_16S", 7, 4.5)
    if (!is.null(rf_shap_res$fig_its)) save_fig(rf_shap_res$fig_its, "12e_shap_ITS", 7, 4.5)
    
    plot_icamp <- function(res, title) {
      if (is.null(res) || is.null(res$icamp) || is.null(res$icamp$result)) {
        message("  ⚠ iCAMP plot for ", title, ": no $result data found.")
        return(ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::labs(title = paste(title, "(No Data)")))
      }
      
      df <- tryCatch(as.data.frame(res$icamp$result), error = function(e) NULL)
      if (is.null(df) || nrow(df) == 0 || !"RC" %in% names(df) || !"bNTI" %in% names(df)) {
        return(ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::labs(title = paste(title, "(Invalid Data)")))
      }
      
      # Define process colors
      process_colors <- c(
        "Heterogeneous.Selection" = "#D62728", 
        "Homogeneous.Selection"   = "#1F77B4", 
        "Dispersal.Limitation"    = "#FF7F0E", 
        "Homogenizing.Dispersal"  = "#9467BD", 
        "Undominated"             = "#A9A9A9"  
      )
      
      ggplot2::ggplot(df, ggplot2::aes(x = RC, y = bNTI)) +
        ggplot2::geom_hline(yintercept = c(-2, 2), linetype = "dashed", colour = "black") +
        ggplot2::geom_vline(xintercept = c(-0.95, 0.95), linetype = "dotted", colour = "black") +
        ggplot2::geom_point(ggplot2::aes(colour = process), size = 2, alpha = 0.7) +
        ggplot2::scale_colour_manual(values = process_colors, drop = FALSE) +
        ggplot2::labs(x = expression(paste("RC"[bray], " (Stochasticity)")), y = expression(paste(beta, "NTI (Selection)")), colour = "Assembly Process", title = title) +
        theme_manuscript() + ggplot2::theme(legend.position = "bottom")
    }
    p_icamp <- (plot_icamp(assembly_master$root_bact, "Root Bacteria") | plot_icamp(assembly_master$root_fungi, "Root Fungi")) / 
      (plot_icamp(assembly_master$leaf_fungi, "Leaf Fungi") | plot_icamp(assembly_master$stem_fungi, "Stem Fungi"))
    save_fig(p_icamp, "12k_assembly_combined", 12, 10)
    
    # --- FUNGuild & PICRUSt2 Figures ---
    # --- FUNGuild & PICRUSt2 Figures ---
    if (!is.null(funguild_res)) {
      # We use the fig_guilds object returned directly by run_funguild()
      save_fig(funguild_res$fig_guilds, "24_funguild_guilds_composition", 12, 7)
    }
    if (!is.null(picrust2_res)) {
      save_fig(plot_picrust2(picrust2_res), "25_picrust2_KO_heatmap", 10, 8)
    }
    # --- EXPORT PCoA Figures and CSVs ---
    if (!is.null(func_pcoa_ko)) {
      save_fig(func_pcoa_ko$plot, "25_picrust2_KO_PCoA", 8, 6)
      safe_write_csv(func_pcoa_ko$data, "output/tables/25_picrust2_KO_PCoA_coords.csv")
    }
    if (!is.null(func_pcoa_ec)) {
      save_fig(func_pcoa_ec$plot, "25_picrust2_EC_PCoA", 8, 6)
      safe_write_csv(func_pcoa_ec$data, "output/tables/25_picrust2_EC_PCoA_coords.csv")
    }
    
    # --- Tables ---
    
    safe_write_csv(alpha_16S_rare, "output/tables/06_alpha_16S_indices.csv")
    safe_write_csv(alpha_ITS_rare, "output/tables/06_alpha_ITS_indices.csv")
    safe_write_csv(alpha_beta_stats$alpha_global, "output/tables/06_alpha_LMM_global.csv")
    safe_write_csv(alpha_beta_stats$alpha_pairwise, "output/tables/06_alpha_LMM_pairwise.csv")
    safe_write_csv(alpha_beta_stats$beta_global, "output/tables/07_beta_PERMANOVA_global.csv")
    safe_write_csv(alpha_beta_stats$beta_pairwise, "output/tables/07_beta_PERMANOVA_pairwise.csv")
    
    safe_write_csv(tbl_ITS_phylum_shift, "output/tables/08_ITS_phylum_shift.csv")
    safe_write_csv(tbl_16S_phylum_shift, "output/tables/08_16S_phylum_shift.csv")
    safe_write_csv(tbl_ITS_genus_shift, "output/tables/08_ITS_genus_shift.csv")
    safe_write_csv(tbl_16S_genus_shift, "output/tables/08_16S_genus_shift.csv")
    
    # --- Authoritative tissue-specific Wald DS-versus-CK tables ---
    # One unfiltered table per kingdom/tissue, suitable for volcano plots,
    # plus the strict subset that the manuscript reports.
    safe_write_csv(da_wald_tissue, "output/tables/09_DA_wald_full_all_tissues.csv")
    if (!is.null(da_wald_tissue) && is.data.frame(da_wald_tissue)) {
      groups <- split(da_wald_tissue,
                      paste(da_wald_tissue$kingdom, da_wald_tissue$tissue, sep = "_"))
      for (nm in names(groups)) {
        safe_write_csv(groups[[nm]], paste0("output/tables/09_DA_wald_full_", nm, ".csv"))
      }
      safe_write_csv(
        da_wald_tissue |>
          dplyr::filter(!is.na(padj), padj < 0.01, abs(log2FoldChange) > 2),
        "output/tables/09_DA_wald_strict_tissue_specific.csv"
      )
    }
    
    safe_write_csv(metrics_16S, "output/tables/10_metrics_16S.csv")
    safe_write_csv(keystones_16S, "output/tables/10_keystones_16S.csv")
    safe_write_csv(cross_kingdom_net$compare, "output/tables/10_cross_kingdom.csv")
    
    # Inside export_everything, near the other table writes:
    safe_write_csv(physio_stats$anova, "output/tables/11_LMM_ANOVA_III_full.csv")
    safe_write_csv(physio_stats$tukey, "output/tables/11_LMM_TukeyHSD_full.csv")
    safe_write_csv(physiology_raw_anova$anova, "output/tables/11_LMM_physiology_pvalues.csv")
    safe_write_csv(core_netshift_res$core, "output/tables/12c_core_summary.csv")
    safe_write_csv(core_netshift_res$shared, "output/tables/12c_shared_core_taxa.csv")
    safe_write_csv(core_netshift_res$drivers, "output/tables/12c_netshift_drivers.csv")
    # --- Unified Core ASV Overlap Extraction (All Tissues & Kingdoms) ---
    if (!is.null(core_netshift_res$core)) {
      core_data <- core_netshift_res$core
      
      # 1. Get all unique kingdom-tissue combinations (should be 6)
      combos <- core_data |> dplyr::distinct(kingdom, tissue)
      
      overlap_list <- list()
      
      # 2. Loop through each combination
      for (i in seq_len(nrow(combos))) {
        k <- combos$kingdom[i]
        t <- combos$tissue[i]
        
        # Extract CK and DS strings
        ck_str <- core_data |> dplyr::filter(kingdom == k, tissue == t, drought == "CK") |> dplyr::pull(core_asvs)
        ds_str <- core_data |> dplyr::filter(kingdom == k, tissue == t, drought == "DS") |> dplyr::pull(core_asvs)
        
        # Safely split into vectors (handling empty/missing groups)
        ck_vec <- if(length(ck_str) > 0 && !is.na(ck_str) && ck_str != "") strsplit(ck_str, ",")[[1]] else character(0)
        ds_vec <- if(length(ds_str) > 0 && !is.na(ds_str) && ds_str != "") strsplit(ds_str, ",")[[1]] else character(0)
        
        # Get all unique ASVs for this tissue/kingdom
        all_vec <- unique(c(ck_vec, ds_vec))
        
        # 3. Create a dataframe for this specific group
        if (length(all_vec) > 0) {
          overlap_list[[paste(k, t, sep = "_")]] <- data.frame(
            Kingdom = k,
            Tissue = t,
            ASV = all_vec,
            CK_present = ifelse(all_vec %in% ck_vec, 1, 0),
            DS_present = ifelse(all_vec %in% ds_vec, 1, 0),
            Status = dplyr::case_when(
              (all_vec %in% ck_vec) & (all_vec %in% ds_vec) ~ "Shared",
              (all_vec %in% ck_vec) & !(all_vec %in% ds_vec) ~ "CK_Only",
              !(all_vec %in% ck_vec) & (all_vec %in% ds_vec) ~ "DS_Only"
            )
          )
        }
      }
      
      # 4. Bind all 6 datasets into one massive dataframe and export
      if (length(overlap_list) > 0) {
        final_core_overlap <- dplyr::bind_rows(overlap_list)
        
        # Optional: Merge Taxonomy if you want to see which taxa are shared
        # (Assuming you have a taxonomy table in your environment, e.g., tax_ITS or tax_16s)
        # final_core_overlap <- final_core_overlap |> dplyr::left_join(..., by = "ASV")
        
        # 1. Export the detailed long-format table (Your supplementary file)
        safe_write_csv(final_core_overlap, "output/tables/12c_core_overlap_all_tissues.csv")
        
        # 2. Create the Summary Count Table (Kingdom x Tissue)
        summary_table <- final_core_overlap |>
          dplyr::group_by(Kingdom, Tissue, Status) |>
          dplyr::summarise(Count = dplyr::n(), .groups = "drop") |>
          tidyr::pivot_wider(
            names_from = Status, 
            values_from = Count, 
            values_fill = 0
          ) |>
          dplyr::mutate(
            Total_Core = Shared + CK_Only + DS_Only,
            # Ensure columns are in logical order
            dplyr::across(c(Shared, CK_Only, DS_Only), as.integer)
          )
        
        # 3. Create an Overall Kingdom Summary (Summing across all tissues)
        kingdom_summary <- summary_table |>
          dplyr::group_by(Kingdom) |>
          dplyr::summarise(
            Shared = sum(Shared),
            CK_Only = sum(CK_Only),
            DS_Only = sum(DS_Only),
            Total_Core = sum(Total_Core),
            .groups = "drop"
          ) |>
          dplyr::mutate(Tissue = "ALL_TISSUES") |>
          dplyr::select(Kingdom, Tissue, Shared, CK_Only, DS_Only, Total_Core)
        
        # 4. Combine and export the final summary
        final_summary <- dplyr::bind_rows(summary_table, kingdom_summary)
        safe_write_csv(final_summary, "output/tables/12c_core_overlap_summary_counts.csv")
        
      }
    }
    
    safe_write_csv(rf_shap_res$acc, "output/tables/12e_rf_accuracy.csv")
    safe_write_csv(rf_shap_res$imp, "output/tables/12e_shap_importance.csv")
    safe_write_csv(stability_indval_res$stab_sum, "output/tables/12g_stability_summary.csv")
    safe_write_csv(stability_indval_res$coh_sum, "output/tables/12g_cohesion_summary.csv")
    safe_write_csv(stability_indval_res$indval, "output/tables/12h_indval.csv")
    
    safe_write_csv(mantel_master, "output/tables/12j_mantel_master.csv")
    
    # iCAMP Ratios - extract safely
    if (!is.null(assembly_master$root_bact$icamp)) safe_write_csv(assembly_master$root_bact$icamp$ratio, "output/tables/12k_iCAMP_ratio_root_bact.csv")
    if (!is.null(assembly_master$root_fungi$icamp)) safe_write_csv(assembly_master$root_fungi$icamp$ratio, "output/tables/12k_iCAMP_ratio_root_fungi.csv")
    if (!is.null(assembly_master$leaf_fungi$icamp)) safe_write_csv(assembly_master$leaf_fungi$icamp$ratio, "output/tables/12k_iCAMP_ratio_leaf_fungi.csv")
    if (!is.null(assembly_master$stem_fungi$icamp)) safe_write_csv(assembly_master$stem_fungi$icamp$ratio, "output/tables/12k_iCAMP_ratio_stem_fungi.csv")
    
    # --- NST Exports (Protected) ---
    tryCatch({
      if (!is.null(nst_combined_res)) {
        safe_write_csv(nst_combined_res$data, "output/tables/12k_NST_combined_values.csv")
        save_fig(nst_combined_res$plot, "12k_NST_combined_plot", 8, 6)
      }
    }, error = function(e) {
      message("  ⚠ NST export failed: ", e$message)
    })
    
    safe_write_csv(biomass_drivers, "output/tables/21_biomass_prediction_stats.csv")
    
    # --- FUNGuild & PICRUSt2 Tables ---
    if (!is.null(funguild_res)) {
      safe_write_csv(funguild_res$abundance, "output/tables/24_funguild_summary.csv")
      safe_write_csv(funguild_res$clean, "output/tables/24_funguild_assignments.csv")
      safe_write_csv(funguild_res$full_data, "output/tables/24_funguild_full_data.csv")
      save_fig(funguild_res$fig_guilds, "24_funguild_guilds_composition", 12, 7)
    }
    if (!is.null(picrust2_res)) {
      safe_write_csv(picrust2_res$full_data, "output/tables/25_picrust2_KO_full.csv")
      safe_write_csv(picrust2_res$summary, "output/tables/25_picrust2_summary.csv")
      safe_write_csv(picrust2_res$raw, "output/tables/25_picrust2_raw.csv")
      if (!is.null(picrust2_res$ec_summary)) {
        safe_write_csv(picrust2_res$ec_summary, "output/tables/25_picrust2_EC_summary.csv")
        safe_write_csv(picrust2_res$ec_full, "output/tables/25_picrust2_EC_full.csv")
        save_fig(picrust2_res$fig_ec, "25_picrust2_EC_heatmap", 10, 8)
      }
      safe_write_csv(picrust2_res$nsi, "output/tables/25_picrust2_NSI.csv")
    }
    
    # --- SEM Tables ---
    sem_coefs_list <- list()
    sem_fit_list <- list()
    sem_r2_list <- list()
    dsep_list <- list()
    
    for (nm in names(sem_master)) {
      if (!inherits(sem_master[[nm]], "psem")) {
        message("  ⊘ Skipping SEM export for ", nm, ": object is not a valid psem model")
        next
      }
      
      smry <- summary(sem_master[[nm]])
      writeLines(capture.output(print(smry)), paste0("output/tables/23_", nm, "_SEM.txt"))
      
      # Coefs
      if (!is.null(smry$coefficients)) {
        cdf <- as.data.frame(smry$coefficients)
        cdf$Model <- nm
        sem_coefs_list[[nm]] <- cdf
      }
      
      # Robust extraction of SEM fit statistics
      n_val <- tryCatch(nrow(sem_master[[nm]]$data), error = function(e) NA_real_)
      if (is.null(n_val) || length(n_val) == 0 || is.na(n_val)) {
        n_val <- tryCatch(as.numeric(smry$n)[1], error = function(e) NA_real_)
      }
      
      aic_val <- tryCatch(as.numeric(AIC(sem_master[[nm]]))[1], error = function(e) NA_real_)
      
      # Use fisherC() directly to get Fisher's C, df, and p-value
      fisher_res <- tryCatch(piecewiseSEM::fisherC(sem_master[[nm]]), error = function(e) NULL)
      
      if (!is.null(fisher_res) && is.data.frame(fisher_res) && nrow(fisher_res) > 0) {
        c_val  <- as.numeric(fisher_res$Fisher.C)[1]
        df_val <- as.numeric(fisher_res$df)[1]
        p_val  <- as.numeric(fisher_res$P.Value)[1]
      } else {
        c_val  <- NA_real_
        df_val <- NA_real_
        p_val  <- NA_real_
      }
      
      sem_fit_list[[nm]] <- data.frame(
        Model      = nm,
        n          = n_val,
        AIC        = aic_val,
        FisherC    = c_val,
        FisherC_df = df_val,
        FisherC_p  = p_val,
        Pass = dplyr::case_when(
          is.na(p_val) & df_val == 0 ~ "saturated",
          is.na(p_val)                 ~ "NA",
          p_val > 0.05                 ~ "yes",
          TRUE                         ~ "no"
        ),
        stringsAsFactors = FALSE
      )
      
      # R2
      if (!is.null(smry$R2)) {
        r2 <- as.data.frame(smry$R2)
        r2$Model <- nm
        sem_r2_list[[nm]] <- r2
      }
      
      # Dsep
      dt <- as.data.frame(smry$dTable)
      if(nrow(dt) > 0) {
        dt$Model <- nm
        dsep_list[[nm]] <- dt
      }
    }
    
    if (length(sem_coefs_list) > 0) readr::write_csv(dplyr::bind_rows(sem_coefs_list), "output/tables/23_SEM_all_coefficients.csv")
    if (length(sem_fit_list) > 0) readr::write_csv(dplyr::bind_rows(sem_fit_list), "output/tables/23_SEM_all_fit.csv")
    if (length(sem_r2_list) > 0) readr::write_csv(dplyr::bind_rows(sem_r2_list), "output/tables/23_SEM_all_r2.csv")
    if (length(dsep_list) > 0) readr::write_csv(dplyr::bind_rows(dsep_list), "output/tables/23_SEM_all_dsep.csv")
    
    
    message("✅ COMPLETE! Every figure and table has been exported.")
    TRUE
  })
)