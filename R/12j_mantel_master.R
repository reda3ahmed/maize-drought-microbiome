run_mantel_master <- function(ps_16s, ps_its, phys_raw) {
  suppressPackageStartupMessages({
    library(tidyverse); library(phyloseq); library(vegan)
  })
  set.seed(42)

  get_phys_matrix <- function(tissue, vars) {
    phys_raw |>
      dplyr::filter(timepoint == 3, tissue == !!tissue, variable %in% vars) |>
      dplyr::group_by(drought, temp_level, Replicate, variable) |>
      dplyr::summarise(value = mean(value, na.rm = TRUE), .groups = "drop") |>
      tidyr::pivot_wider(names_from = variable, values_from = value) |>
      dplyr::mutate(sample_id = paste(drought, "3d", tissue, paste0("T", temp_level), Replicate, sep = "_"))
  }
  
  run_integration <- function(ps, tissue_filter, phys_vars, label) {
    sd <- data.frame(as.data.frame(phyloseq::sample_data(ps)), check.names = FALSE)
    sd$sample <- rownames(sd)
    keep <- sd$sample[sd$timepoint == "3d" & sd$tissue == tissue_filter]
    
    ps_sub <- phyloseq::prune_samples(keep, ps)
    ps_sub <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_sub) > 0, ps_sub)
    
    ps_ra <- phyloseq::transform_sample_counts(ps_sub, function(x) x / sum(x))
    comm <- as.matrix(phyloseq::otu_table(ps_ra))
    if (phyloseq::taxa_are_rows(ps_ra)) comm <- t(comm)
    
    phys <- get_phys_matrix(tissue_filter, phys_vars)
    
    common <- intersect(rownames(comm), phys$sample_id)
    if (length(common) < 10) return(NULL)
    
    comm_sub <- comm[common, , drop = FALSE]
    phys_sub <- phys[match(common, phys$sample_id), ]
    
    # Filter to complete cases
    complete_idx <- stats::complete.cases(phys_sub[, phys_vars])
    phys_sub <- phys_sub[complete_idx, ]
    comm_sub <- comm_sub[complete_idx, ]
    
    if (nrow(phys_sub) < 10) {
      message("   Skipping ", label, ": <10 complete cases after NA removal.")
      return(NULL)
    }
    
    # Matrices for testing
    d_micro <- vegan::vegdist(comm_sub, method = "bray")
    d_phys  <- dist(scale(as.matrix(phys_sub[, phys_vars])))
    
    # 4. Mantel Test (Always runs)
    mt <- vegan::mantel(d_micro, d_phys, method = "spearman", permutations = 999)
    
    # 5. Procrustes Test (Needs >= 2 variables)
    pro_r <- NA_real_
    pro_p <- NA_real_
    
    if (length(phys_vars) >= 2) {
      ord_micro <- cmdscale(d_micro, k = 2)
      ord_phys  <- prcomp(scale(as.matrix(phys_sub[, phys_vars])))$x[, 1:2]
      pr <- vegan::protest(ord_micro, ord_phys, permutations = 999)
      pro_r <- pr$t0
      pro_p <- pr$signif
    }
    
    tibble::tibble(
      Analysis = label,
      Tissue = tissue_filter,
      n = sum(complete_idx),
      Mantel_rho = mt$statistic,
      Mantel_p = mt$signif,
      Procrustes_r = pro_r,
      Procrustes_p = pro_p
    )
  }
  
  message("Running Mantel/Procrustes...")
  
  res_root_bact <- run_integration(ps_16s, "root", 
                                   c("MDA", "POD", "SOD", "proline", "soluble_sugar"), "Root Bacteria")
  res_root_fungi <- run_integration(ps_its, "root", 
                                    c("MDA", "POD", "SOD", "proline", "soluble_sugar"), "Root Fungi")
  res_leaf_fungi <- run_integration(ps_its, "leaf", 
                                    c("CAT", "MDA", "POD", "SOD", "proline", "soluble_sugar", "Fv_Fm", "SPAD"), "Leaf Fungi")
  res_stem_fungi <- run_integration(ps_its, "stem", c("cellulose"), "Stem Fungi")
  
  final_mantel <- dplyr::bind_rows(res_root_bact, res_root_fungi, res_leaf_fungi, res_stem_fungi)
  
  readr::write_csv(final_mantel, here::here("output", "tables", "12j_mantel_master.csv"))

  print(final_mantel)
  final_mantel
}