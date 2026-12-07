run_alpha_beta_stats <- function(alpha_16s, alpha_its, ps_16s_tss, ps_its_tss) {
  suppressPackageStartupMessages({
    library(tidyverse); library(phyloseq); library(lmerTest); 
    library(emmeans); library(vegan)
  })
  set.seed(42)
  
  # ============================================================================
  # PART 1: ALPHA DIVERSITY (LMM + Pairwise)
  # ============================================================================
  run_alpha_lmm <- function(df, kingdom_label) {
    metrics <- c("Observed", "Shannon", "PD")
    
    df <- df |>
      dplyr::filter(timepoint == "3d") |> # <-- CRITICAL FIX: Filter to Day 3
      dplyr::mutate(
        temp_f = factor(temperature_f, levels = c(30, 35, 40, 45)),
        #time_f = factor(timepoint, levels = c("0d", "3d")),
        drought = factor(drought, levels = c("CK", "DS")),
        Replicate = factor(replicate_id)
      )
    
    global_res <- list()
    pairwise_res <- list()
    
    for (tis in unique(df$tissue)) {
      for (m in metrics) {
        if (!m %in% names(df)) next
        
        d <- df |> 
          dplyr::filter(tissue == tis, !is.na(.data[[m]])) |>
          droplevels()
        
        if (nrow(d) < 10) next
        
        # Global LMM
        fit <- tryCatch({
          lmerTest::lmer(as.formula(paste(m, "~ drought * temp_f + (1|Replicate)")), data = d)
        }, error = function(e) NULL)
        
        if (is.null(fit)) next
        
        # Extract Global ANOVA
        aov_tab <- tryCatch({
          as.data.frame(anova(fit, type = "III")) |>
            tibble::rownames_to_column("term") |>
            dplyr::filter(!is.na(`Pr(>F)`)) |>
            dplyr::mutate(kingdom = kingdom_label, tissue = tis, metric = m, .before = 1)
        }, error = function(e) NULL)
        
        if (!is.null(aov_tab)) global_res[[paste(tis, m)]] <- aov_tab
        
        # --- PAIRWISE COMPARISONS (Drought vs CK at each Temperature) ---
        # We test the effect of Drought at each Temp level
        emm <- tryCatch({ emmeans::emmeans(fit, ~ drought | temp_f) }, error = function(e) NULL)
        
        if (!is.null(emm)) {
          p_tab <- as.data.frame(emmeans::contrast(emm, method = "pairwise")) |>
            dplyr::filter(temp_f != "0d") |> # Only care about stress timepoint if any, or just keep all
            dplyr::mutate(kingdom = kingdom_label, tissue = tis, metric = m, .before = 1)
          
          pairwise_res[[paste(tis, m)]] <- p_tab
        }
      }
    }
    
    list(
      global = dplyr::bind_rows(global_res),
      pairwise = dplyr::bind_rows(pairwise_res)
    )
  }
  
  message("Running Alpha LMMs (Global & Pairwise)...")
  alpha_16s_res <- run_alpha_lmm(alpha_16s, "Bacteria")
  alpha_its_res <- run_alpha_lmm(alpha_its, "Fungi")
  
  readr::write_csv(dplyr::bind_rows(alpha_16s_res$global, alpha_its_res$global), 
                   here::here("output","tables","06_alpha_LMM_global.csv"))
  readr::write_csv(dplyr::bind_rows(alpha_16s_res$pairwise, alpha_its_res$pairwise), 
                   here::here("output","tables","06_alpha_LMM_pairwise.csv"))
  
  # ============================================================================
  # PART 2: BETA DIVERSITY (Global & Pairwise PERMANOVA)
  # ============================================================================
  run_beta_permanova <- function(ps_tss, kingdom_label) {
    meta <- data.frame(as.data.frame(phyloseq::sample_data(ps_tss)), check.names = FALSE)
    meta <- meta |>
      #dplyr::filter(timepoint == "3d") |> # <-- CRITICAL FIX: Filter to Day 3
      dplyr::mutate(
        temp_f = factor(temperature_f, levels = c(30, 35, 40, 45)),
        time_f = factor(timepoint, levels = c("0d", "3d")),
        drought = factor(drought, levels = c("CK", "DS"))
      )
    
    global_res <- list()
    pairwise_res <- list()
    
    for (tis in unique(meta$tissue)) {
      keep <- rownames(meta)[meta$tissue == tis]
      if (length(keep) < 10) next
      
      ps_sub <- phyloseq::prune_samples(keep, ps_tss)
      meta_sub <- meta[keep, ] |> droplevels()
      
      dist_bc <- phyloseq::distance(ps_sub, method = "bray")
      
      # --- GLOBAL PERMANOVA ---
      set.seed(42)
      perm <- tryCatch({
        vegan::adonis2(dist_bc ~ drought * temp_f * time_f, data = meta_sub, permutations = 999, by = "terms") 
      }, error = function(e) NULL)
      
      if (!is.null(perm)) {
        res_df <- as.data.frame(perm) |>
          tibble::rownames_to_column("term") |>
          dplyr::mutate(kingdom = kingdom_label, tissue = tis, metric = "Bray-Curtis", .before = 1)
        global_res[[tis]] <- res_df
      }
      
      # --- PAIRWISE PERMANOVA (Drought vs CK within each Temp) ---
      for (t in levels(meta_sub$temp_f)) {
        # Subset strictly to this temperature (and 3d timepoint to avoid time confound)
        keep_pair <- rownames(meta_sub)[meta_sub$temp_f == t & meta_sub$time_f == "3d"]
        if (length(keep_pair) < 6) next
        
        ps_pair <- phyloseq::prune_samples(keep_pair, ps_sub)
        meta_pair <- meta_sub[keep_pair, ] |> droplevels()
        
        # Ensure both CK and DS exist
        if (length(unique(meta_pair$drought)) < 2) next
        
        dist_pair <- phyloseq::distance(ps_pair, method = "bray")
        
        set.seed(42)
        perm_pair <- tryCatch({
          vegan::adonis2(dist_pair ~ drought, data = meta_pair, permutations = 999, by = "margin")
        }, error = function(e) NULL)
        
        if (!is.null(perm_pair)) {
          pair_df <- as.data.frame(perm_pair) |>
            tibble::rownames_to_column("term") |>
            dplyr::filter(term == "drought") |>
            dplyr::mutate(
              kingdom = kingdom_label, tissue = tis, temp_f = t, metric = "Bray-Curtis", .before = 1
            )
          pairwise_res[[paste(tis, t)]] <- pair_df
        }
      }
    }
    
    list(
      global = dplyr::bind_rows(global_res),
      pairwise = dplyr::bind_rows(pairwise_res)
    )
  }
  
  message("Running Beta PERMANOVAs (Global & Pairwise)...")
  beta_16s_res <- run_beta_permanova(ps_16s_tss, "Bacteria")
  beta_its_res <- run_beta_permanova(ps_its_tss, "Fungi")
  
  readr::write_csv(dplyr::bind_rows(beta_16s_res$global, beta_its_res$global), 
                   here::here("output","tables","07_beta_PERMANOVA_global.csv"))
  readr::write_csv(dplyr::bind_rows(beta_16s_res$pairwise, beta_its_res$pairwise), 
                   here::here("output","tables","07_beta_PERMANOVA_pairwise.csv"))
  
  alpha_16s_res <- run_alpha_lmm(alpha_16s, "Bacteria")
  alpha_its_res <- run_alpha_lmm(alpha_its, "Fungi")
  beta_16s_res <- run_beta_permanova(ps_16s_tss, "Bacteria")
  beta_its_res <- run_beta_permanova(ps_its_tss, "Fungi")
  
  list(
    alpha_global = dplyr::bind_rows(alpha_16s_res$global, alpha_its_res$global),
    alpha_pairwise = dplyr::bind_rows(alpha_16s_res$pairwise, alpha_its_res$pairwise),
    beta_global = dplyr::bind_rows(beta_16s_res$global, beta_its_res$global),
    beta_pairwise = dplyr::bind_rows(beta_16s_res$pairwise, beta_its_res$pairwise)
  )
  
  # ============================================================================
  # APPLY BENJAMINI-HOCHBERG FDR CORRECTION
  # ============================================================================
  alpha_global_all <- dplyr::bind_rows(alpha_16s_res$global, alpha_its_res$global) |>
    dplyr::group_by(kingdom) |>
    dplyr::mutate(p_adj = stats::p.adjust(`Pr(>F)`, method = "BH")) |>
    dplyr::ungroup()
  
  beta_global_all <- dplyr::bind_rows(beta_16s_res$global, beta_its_res$global) |>
    dplyr::group_by(kingdom) |>
    dplyr::mutate(p_adj = stats::p.adjust(`Pr(>F)`, method = "BH")) |>
    dplyr::ungroup()
  
  readr::write_csv(alpha_global_all, here::here("output","tables","06_alpha_LMM_global_FDR.csv"))
  readr::write_csv(beta_global_all, here::here("output","tables","07_beta_PERMANOVA_global_FDR.csv"))
  
  # Return updated objects
  list(
    alpha_global = alpha_global_all,
    alpha_pairwise = dplyr::bind_rows(alpha_16s_res$pairwise, alpha_its_res$pairwise),
    beta_global = beta_global_all,
    beta_pairwise = dplyr::bind_rows(beta_16s_res$pairwise, beta_its_res$pairwise)
  )
}

