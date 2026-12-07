# ============================================================================
# 21_biomass_drivers.R — Let statistics decide the SEM structure (Fixed Bug)
# ============================================================================
run_biomass_drivers <- function(ps_16s, ps_its, phys) {
  suppressPackageStartupMessages({
    library(tidyverse); library(phyloseq); library(vegan)
  })
  
  source("R/00_setup.R")
  
  # 2. Extract Day 9 Biomass and create a unique sample_id
  biomass <- phys |>
    dplyr::filter(timepoint == 9, variable == "fresh_weight") |>
    dplyr::group_by(tissue, drought, temp_level, Replicate) |>
    dplyr::summarise(biomass = mean(value, na.rm = TRUE), .groups = "drop") |>
    # CRITICAL FIX: Create the exact same ID format as the microbiome data
    dplyr::mutate(sample_id = paste(drought, "3d", tissue, paste0("T", temp_level), Replicate, sep = "_"))
  
  # 3. Run the Corrected Model
  run_biomass_model <- function(ps, tissue, kingdom) {
    sd <- data.frame(as.data.frame(phyloseq::sample_data(ps)), check.names = FALSE)
    sd$sample_id <- rownames(sd)
    
    # Filter to Day 3
    ps_3d <- phyloseq::prune_samples(sd$sample_id[sd$timepoint == "3d" & sd$tissue == tissue], ps)
    ps_3d <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_3d) > 0, ps_3d)
    ps_ra <- phyloseq::transform_sample_counts(ps_3d, function(x) x / sum(x))
    
    # Alpha
    alpha <- phyloseq::estimate_richness(ps_3d, measures = "Shannon")
    alpha$sample_id <- rownames(alpha)
    
    # Beta (PCoA 1)
    comm <- as.matrix(phyloseq::otu_table(ps_ra))
    if (phyloseq::taxa_are_rows(ps_ra)) comm <- t(comm)
    pcoa <- cmdscale(vegan::vegdist(comm, method = "bray"), k = 1)
    beta <- data.frame(sample_id = rownames(pcoa), PCoA1 = pcoa[,1])
    
    # Merge STRICTLY by sample_id
    df <- alpha |>
      dplyr::left_join(beta, by = "sample_id") |>
      dplyr::inner_join(biomass |> dplyr::filter(tissue == tissue), by = "sample_id")
    
    # Run Models
    m_alpha <- lm(biomass ~ Shannon + drought * temp_level, data = df)
    m_beta  <- lm(biomass ~ PCoA1 + drought * temp_level, data = df)
    
    tibble::tibble(
      Kingdom = kingdom, Tissue = tissue, n = nrow(df),
      Alpha_p = summary(m_alpha)$coefficients["Shannon", "Pr(>|t|)"],
      Beta_p = summary(m_beta)$coefficients["PCoA1", "Pr(>|t|)"]
    )
  }
  
  message("\nTesting Alpha vs Beta as predictors of Biomass (n=32)...")
  res_16s <- run_biomass_model(ps_16s, "root", "Bacteria")
  res_its_root <- run_biomass_model(ps_its, "root", "Fungi")
  res_its_leaf <- run_biomass_model(ps_its, "leaf", "Fungi")
  res_its_stem <- run_biomass_model(ps_its, "stem", "Fungi")
  
  final_res <- dplyr::bind_rows(res_16s, res_its_root, res_its_leaf, res_its_stem)
  print(final_res)
  write_csv(final_res, here::here("output","tables","21_biomass_prediction_stats.csv"))
  
}