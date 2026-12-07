# ============================================================================
# 12k_assembly_processes.R — Assembly processes (NST + iCAMP)
# ============================================================================
# Public entry point: run_assembly_master(ps_16s, ps_its)
# ============================================================================

run_assembly_master <- function(ps_16s, ps_its) {
  
  suppressPackageStartupMessages({
    library(tidyverse); library(phyloseq); library(iCAMP); library(NST)
  })
  set.seed(42)
  
  # ---- prep: build (samples x taxa) comm, tree, meta ---------------------
  prep_assembly <- function(ps, tissue_filter) {
    sd <- data.frame(as.data.frame(phyloseq::sample_data(ps)),
                     check.names = FALSE)
    sd$sample <- rownames(sd)
    keep <- sd$sample[sd$timepoint == "3d" & sd$tissue == tissue_filter]
    
    ps_sub <- phyloseq::prune_samples(keep, ps)
    ps_sub <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_sub) > 0, ps_sub)
    
    ps_ra <- phyloseq::transform_sample_counts(ps_sub, function(x) x / sum(x))
    mat   <- as.matrix(phyloseq::otu_table(ps_ra))
    comm  <- if (phyloseq::taxa_are_rows(ps_ra)) t(mat) else mat
    
    # Force exact names, then drop zero taxa
    rownames(comm) <- phyloseq::sample_names(ps_ra)
    colnames(comm) <- phyloseq::taxa_names(ps_ra)
    comm <- comm[, colSums(comm) > 0, drop = FALSE]
    
    tree <- phyloseq::phy_tree(ps_ra)
    
    meta <- data.frame(phyloseq::sample_data(ps_ra), check.names = FALSE)
    meta$Group <- paste(meta$drought, meta$temperature_f, sep = "_")
    # CRITICAL: align meta to comm row order
    meta <- meta[rownames(comm), , drop = FALSE]
    stopifnot(identical(rownames(comm), rownames(meta)))
    
    list(comm = comm, tree = tree, meta = meta)
  }
  
  # ---- NST: group keyed by sample IDs ------------------------------------
  run_nst <- function(dat, label) {
    comm <- as.matrix(dat$comm)
    meta <- dat$meta
    
    if (is.null(comm) || nrow(comm) == 0 || ncol(comm) == 0) {
      message("  NST skipped for ", label, ": comm matrix is empty")
      return(NULL)
    }
    
    # Ensure comm is samples x taxa
    if (nrow(comm) != nrow(meta) && ncol(comm) == nrow(meta)) {
      comm <- t(comm)
    }
    
    # --- FIX THE ROWNAMES ---
    # If rownames are just 1, 2, 3... or missing, replace them with real sample names
    if (is.null(rownames(comm)) || identical(rownames(comm), as.character(1:nrow(comm)))) {
      if (!is.null(rownames(meta))) {
        rownames(comm) <- rownames(meta)
      } else if (!is.null(meta$Sample)) {
        rownames(comm) <- as.character(meta$Sample)
      }
    }
    
    # Now align metadata to the fixed rownames
    meta <- meta[rownames(comm), , drop = FALSE]
    
    if (is.null(meta$Group)) {
      message("  NST skipped for ", label, ": 'Group' column missing")
      return(NULL)
    }
    
    group_df <- data.frame(
      sample = rownames(comm),
      Group  = as.character(meta$Group),
      stringsAsFactors = FALSE
    )
    rownames(group_df) <- group_df$sample
    
    # Ensure matrix is numeric
    comm[] <- as.numeric(comm)
    
    tryCatch(
      NST::tNST(
        comm        = comm,
        group       = group_df,
        dist.method = "bray",
        rand        = 999,
        output.rand = FALSE
      ),
      error = function(e) {
        message("  NST failed for ", label, ": ", e$message)
        NULL
      }
    )
  }
  
  # ---- iCAMP ------------------------------------------------------------
  run_icamp <- function(dat, label) {
    tryCatch({
      save_dir <- here::here("output", "logs", paste0("icamp_", label))
      dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)
      
      meta_grp <- data.frame(
        meta.com = as.character(dat$meta$Group),
        row.names = rownames(dat$comm)
      )
      
      iCAMP::qpen.cm(
        comm        = dat$comm,
        tree        = dat$tree,
        meta.group  = meta_grp,
        rand.time   = 999,
        nworker     = 4,
        wd          = save_dir,
        save.bNTIRC = TRUE
      )
    }, error = function(e) {
      message("  iCAMP failed for ", label, ": ", e$message)
      NULL
    })
  }
  
  # ---- driver -----------------------------------------------------------
  run_assembly <- function(ps, tissue, kingdom) {
    label <- paste0(kingdom, "_", tissue)
    message("\nRunning Assembly Processes for: ", kingdom, " | ", tissue)
    
    dat <- tryCatch(prep_assembly(ps, tissue),
                    error = function(e) { message("  prep failed: ", e$message); NULL })
    if (is.null(dat)) return(list(nst = NULL, icamp = NULL))
    
    message("  -> Running NST (tNST)...")
    nst_res <- run_nst(dat, label)
    if (!is.null(nst_res)) {
      readr::write_csv(
        nst_res$index,
        here::here("output","tables", paste0("12k_NST_", label, ".csv"))
      )
      message("    NST complete.")
    }
    
    message("  -> Running iCAMP (qpen.cm)...")
    icamp_res <- run_icamp(dat, label)
    if (!is.null(icamp_res) && !is.null(icamp_res$PAPrio.summary)) {
      readr::write_csv(
        icamp_res$PAPrio.summary,
        here::here("output","tables", paste0("12k_iCAMP_summary_", label, ".csv"))
      )
      message("    iCAMP complete.")
    }
    
    list(nst = nst_res, icamp = icamp_res)
  }
  
  # ---- run all four -----------------------------------------------------
  message("\n=== Running Assembly Models ===")
  res_list <- list(
    root_bact  = run_assembly(ps_16s, "root", "Bacteria"),
    root_fungi = run_assembly(ps_its, "root", "Fungi"),
    leaf_fungi = run_assembly(ps_its, "leaf", "Fungi"),
    stem_fungi = run_assembly(ps_its, "stem", "Fungi")
  )
  
  # ---- per-model table export (figure handled by export_everything) -----
  for (nm in names(res_list)) {
    ic <- res_list[[nm]]$icamp
    if (!is.null(ic)) {
      if (!is.null(ic$ratio))
        readr::write_csv(
          ic$ratio,
          here::here("output","tables", paste0("12k_iCAMP_ratio_", nm, ".csv")))
      if (!is.null(ic$result))
        readr::write_csv(
          ic$result,
          here::here("output","tables", paste0("12k_iCAMP_raw_", nm, ".csv")))
    }
  }
  message("✅ iCAMP CSVs exported successfully.")
  
  message("\n✅ Assembly process analysis complete.")
  return(res_list)
}

extract_and_plot_nst <- function(assembly_master) {
  datasets <- c("root_bact", "root_fungi", "leaf_fungi", "stem_fungi")
  labels <- c("Root Bacteria", "Root Fungi", "Leaf Fungi", "Stem Fungi")
  nst_list <- list()
  
  for (i in seq_along(datasets)) {
    obj <- assembly_master[[datasets[i]]]$nst
    if (is.null(obj)) next
    
    # tNST output is a list with $index (the NST matrix)
    if (is.list(obj) && !is.null(obj$index) && is.matrix(obj$index)) {
      mat <- obj$index
      # Extract only the upper triangle (since the matrix is symmetrical)
      vals <- mat[upper.tri(mat)]
      
      if (length(vals) > 0) {
        nst_list[[datasets[i]]] <- data.frame(
          NST_val = vals, 
          Dataset = labels[i]
        )
      }
    }
  }
  
  if (length(nst_list) == 0) return(NULL)
  
  nst_combined <- dplyr::bind_rows(nst_list)
  nst_combined$Dataset <- factor(nst_combined$Dataset, levels = labels[labels %in% unique(nst_combined$Dataset)])
  
  p <- ggplot2::ggplot(nst_combined, ggplot2::aes(x = Dataset, y = NST_val, fill = Dataset)) +
    ggplot2::geom_violin(alpha = 0.7, trim = FALSE) +
    ggplot2::geom_boxplot(width = 0.1, fill = "white", outlier.shape = NA) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed", color = "red", linewidth = 1) +
    ggplot2::scale_fill_brewer(palette = "Set2") +
    ggplot2::labs(
      x = NULL, 
      y = "NST (Normalized Stochasticity Ratio)", 
      title = "Community Assembly Processes (NST)",
      subtitle = "NST > 0.5 = Stochastic | NST < 0.5 = Deterministic"
    ) +
    theme_manuscript() +
    ggplot2::theme(legend.position = "none", axis.text.x = ggplot2::element_text(angle = 15, hjust = 1))
  
  return(list(data = nst_combined, plot = p))
}

run_icamp_sensitivity <- function(ps_16s, ps_its) {
  suppressPackageStartupMessages({ library(phyloseq); library(iCAMP); library(tidyverse) })
  message("Starting exhaustive iCAMP Sensitivity Analysis. This will take several hours...")
  
  # Define the 4 target datasets
  targets <- list(
    list(ps = ps_16s, tissue = "root", kingdom = "Bacteria"),
    list(ps = ps_its, tissue = "root", kingdom = "Fungi"),
    list(ps = ps_its, tissue = "leaf", kingdom = "Fungi"),
    list(ps = ps_its, tissue = "stem", kingdom = "Fungi")
  )
  
  perms <- c(99, 999, 9999)
  all_results <- list()
  
  for (tgt in targets) {
    label <- paste0(tgt$kingdom, "_", tgt$tissue)
    message("\n=== Processing dataset: ", label, " ===")
    
    # 1. Extract and filter data
    sd <- data.frame(as.data.frame(phyloseq::sample_data(tgt$ps)), check.names = FALSE)
    sd$sample <- rownames(sd)
    keep <- sd$sample[sd$timepoint == "3d" & sd$tissue == tgt$tissue]
    
    if (length(keep) < 10) {
      message("  Skipping ", label, ": < 10 samples.")
      next
    }
    
    ps_sub <- phyloseq::prune_samples(keep, tgt$ps)
    ps_sub <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_sub) > 0, ps_sub)
    
    # 2. Determine depths (80% of min, and 100% of min)
    min_depth <- min(phyloseq::sample_sums(ps_sub))
    depths <- c(floor(min_depth * 0.8), floor(min_depth * 0.9), min_depth)
    
    for (d in depths) {
      message("  -> Rarefying to depth: ", d)
      ps_rare <- phyloseq::rarefy_even_depth(ps_sub, sample.size = d, rngseed = 42, verbose = FALSE)
      
      # Convert to relative abundance for iCAMP
      ps_ra <- phyloseq::transform_sample_counts(ps_rare, function(x) x / sum(x))
      comm <- t(as.matrix(phyloseq::otu_table(ps_ra)))
      tree <- phyloseq::phy_tree(ps_ra)
      
      meta <- data.frame(phyloseq::sample_data(ps_ra), check.names = FALSE)
      meta$Group <- paste(meta$drought, meta$temperature_f, sep = "_")
      meta_grp <- data.frame(meta.com = as.character(meta$Group), row.names = rownames(comm))
      
      for (p in perms) {
        message("     -> Running permutations: ", p)
        
        save_dir <- here::here("output", "logs", paste0("icamp_sens_", label, "_", d, "_", p))
        dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)
        
        # Run iCAMP
        icamp_res <- tryCatch({
          iCAMP::qpen.cm(
            comm = comm, tree = tree, meta.group = meta_grp, 
            rand.time = p, nworker = 4, wd = save_dir, save.bNTIRC = FALSE
          )
        }, error = function(e) { 
          message("      Failed: ", e$message)
          NULL 
        })
        
        if (!is.null(icamp_res) && !is.null(icamp_res$ratio)) {
          res_df <- icamp_res$ratio
          res_df$Dataset <- label
          res_df$Tissue <- tgt$tissue
          res_df$Kingdom <- tgt$kingdom
          res_df$Depth <- d
          res_df$Permutations <- p
          
          all_results[[paste0(label, "_", d, "_", p)]] <- res_df
        }
      }
    }
  }
  
  final_df <- dplyr::bind_rows(all_results)
  readr::write_csv(final_df, here::here("output", "tables", "12k_iCAMP_sensitivity.csv"))
  return(final_df)
}