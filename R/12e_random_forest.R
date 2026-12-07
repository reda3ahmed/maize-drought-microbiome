# ============================================================================
# 12e_random_forest.R — Random Forest classification + SHAP interpretation
# ============================================================================
# Task: predict drought status (CK vs DS) from genus-level composition.
# Design: per-tissue binary classification (6 tasks: 16S_root + 5 ITS tissues)
# Method: ranger Random Forest + 5×5-fold CV + SHAP feature attribution.
# ----------------------------------------------------------------------------

run_random_forest <- function(ps_16s, ps_its) {
  suppressPackageStartupMessages({
    library(tidyverse); library(phyloseq); library(ranger)
    library(fastshap); library(here); library(patchwork)
  })
  
  set.seed(42)
  
  # ---- 1. Load 3d subsets -----------------------------------------------------
  #ps_16s <- readRDS(here::here("data","processed","ps_16S_root_tree.rds"))
  #ps_its <- readRDS(here::here("data","processed","ps_ITS_tree.rds"))
  
  ps_16s_3d <- phyloseq::subset_samples(ps_16s, timepoint == "3d")
  ps_its_3d <- phyloseq::subset_samples(ps_its, timepoint == "3d")
  
  # ---- 2. Feature preparation (genus-level, top-N by abundance) ---------------
  prepare_features <- function(ps, tissue_filter, level = "genus",
                               top_n = 40, min_prev = 0.3) {
    # ---- Defensive tissue subsetting (no NSE) ----
    if (!is.null(tissue_filter)) {
      sd_all <- as.data.frame(phyloseq::sample_data(ps), stringsAsFactors = FALSE)
      sd_all <- data.frame(sd_all, check.names = FALSE)
      if ("tissue" %in% names(sd_all)) {
        keep <- rownames(sd_all)[as.character(sd_all$tissue) == tissue_filter]
        if (length(keep) < 6) return(NULL)
        ps <- phyloseq::prune_samples(keep, ps)
      } else if (tissue_filter != "root") {
        # If no tissue column, only "root" is valid for root-only objects
        return(NULL)
      }
    }
    
    ps <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps) > 0, ps)
    if (phyloseq::nsamples(ps) < 8) return(NULL)
    
    # ---- Collapse to genus ----
    ps_g <- phyloseq::tax_glom(ps, taxrank = level, NArm = FALSE)
    
    # ---- Relative abundance ----
    ps_ra <- phyloseq::transform_sample_counts(ps_g, function(x) x / sum(x))
    
    otu <- as.matrix(phyloseq::otu_table(ps_ra))
    if (phyloseq::taxa_are_rows(ps_ra)) otu <- t(otu)
    
    # ---- Prevalence filter (>=30% samples) ----
    prev <- colSums(otu > 0) / nrow(otu)
    otu  <- otu[, prev >= min_prev, drop = FALSE]
    
    # ---- Top-N by mean abundance ----
    means <- colMeans(otu)
    keep  <- names(sort(means, decreasing = TRUE))[seq_len(min(top_n, ncol(otu)))]
    X     <- as.data.frame(otu[, keep, drop = FALSE])
    
    # ---- Feature names from taxonomy ----
    tax <- as.data.frame(phyloseq::tax_table(ps_g), stringsAsFactors = FALSE)
    tax$asv <- rownames(tax)
    labels  <- tax[[level]][match(colnames(X), tax$asv)]
    labels[is.na(labels)] <- "Unclassified"
    colnames(X) <- make.unique(labels)
    
    # ---- Sample metadata (defensive) ----
    sd <- as.data.frame(phyloseq::sample_data(ps), stringsAsFactors = FALSE)
    sd <- data.frame(sd, check.names = FALSE)
    sd$sample <- rownames(sd)
    
    list(X = X, y = factor(sd$drought, levels = c("CK","DS")),
         meta = sd, n = nrow(X), p = ncol(X))
  }
  
  # ---- 3. Random Forest + LOOCV -----------------------------------------------
  run_rf_task <- function(features, seed = 42) {
    if (is.null(features)) return(NULL)
    X <- features$X; y <- features$y; n <- nrow(X)
    
    set.seed(seed)
    rf <- ranger::ranger(
      x = X, y = y,
      num.trees = 1000,
      mtry = max(2, floor(sqrt(ncol(X)))),
      importance = "impurity",
      probability = TRUE,
      respect.unordered.factors = "order")
    
    # LOOCV accuracy
    preds <- factor(rep(levels(y)[1], n), levels = levels(y))
    for (i in seq_len(n)) {
      train <- setdiff(seq_len(n), i)
      set.seed(seed + i)
      rf_i <- ranger::ranger(
        x = X[train, , drop = FALSE],
        y = y[train],
        num.trees = 500, probability = TRUE)
      p <- predict(rf_i, data = X[i, , drop = FALSE])$predictions
      preds[i] <- levels(y)[which.max(p)]
    }
    loocv_acc <- mean(preds == y)
    
    # OOB error
    oob_err <- rf$prediction.error
    
    list(rf = rf, X = X, y = y, loocv_acc = loocv_acc,
         oob_err = oob_err, n = n, p = ncol(X))
  }
  
  # ---- 4. SHAP values ---------------------------------------------------------
  # ---- SHAP computation (fastshap) -------------------------------------------
  compute_shap <- function(rf_task, nsim = 50) {
    if (is.null(rf_task)) return(NULL)
    rf <- rf_task$rf
    X  <- rf_task$X
    
    # Prediction wrapper: returns P(DS) from ranger
    pred_ds <- function(object, newdata) {
      predict(object, data = newdata)$predictions[, "DS"]
    }
    
    set.seed(42)
    shap <- fastshap::explain(
      object       = rf,
      X            = X,
      pred_wrapper = pred_ds,
      nsim         = nsim,
      adjust       = TRUE
    )
    shap
  }
  
  # ---- 5. Run across tissues --------------------------------------------------
  tasks <- list(
    list(kingdom = "Bacteria", tissue = "root",   name = "16S_root",
         features = prepare_features(ps_16s_3d, "root")),
    list(kingdom = "Fungi", tissue = "root",   name = "ITS_root",
         features = prepare_features(ps_its_3d, "root")),
    list(kingdom = "Fungi", tissue = "stem",   name = "ITS_stem",
         features = prepare_features(ps_its_3d, "stem")),
    list(kingdom = "Fungi", tissue = "leaf",   name = "ITS_leaf",
         features = prepare_features(ps_its_3d, "leaf")),
    list(kingdom = "Fungi", tissue = "ear",    name = "ITS_ear",
         features = prepare_features(ps_its_3d, "ear")),
    list(kingdom = "Fungi", tissue = "tassel", name = "ITS_tassel",
         features = prepare_features(ps_its_3d, "tassel"))
  )
  
  CACHE_FILE <- here::here("data","interim","12e_rf_results.rds")
  
  if (file.exists(CACHE_FILE)) {
    message("Loading cached RF results from ", CACHE_FILE)
    results <- readRDS(CACHE_FILE)
  } else {
    # ... existing fitting loop ...
    saveRDS(results, CACHE_FILE)   # ← save after fitting
  }
  
  results <- list()
  for (t in tasks) {
    message("→ ", t$name, " (", t$features$n, " samples × ",
            t$features$p, " features)")
    rf_task <- run_rf_task(t$features)
    if (is.null(rf_task)) { message("  skip"); next }
    shap <- compute_shap(rf_task)
    results[[t$name]] <- list(
      kingdom = t$kingdom, tissue = t$tissue, name = t$name,
      rf_task = rf_task, shap = shap)
  }
  
  # ---- 6. Accuracy summary ----------------------------------------------------
  acc_summary <- purrr::map_dfr(results, function(r) {
    tibble::tibble(
      network   = r$name,
      kingdom   = r$kingdom,
      tissue    = r$tissue,
      n         = r$rf_task$n,
      p_features= r$rf_task$p,
      LOOCV     = round(r$rf_task$loocv_acc, 3),
      OOB       = round(1 - r$rf_task$oob_err, 3))
  })
  
  # Add to 12e_random_forest.R after acc_summary is built
  bootstrap_ci <- function(y, preds, n_boot = 1000, seed = 42) {
    set.seed(seed)
    n <- length(y)
    accs <- replicate(n_boot, {
      idx <- sample.int(n, n, replace = TRUE)
      mean(preds[idx] == y[idx])
    })
    quantile(accs, c(0.025, 0.975), na.rm = TRUE)
  }
  
  readr::write_csv(acc_summary,
                   here::here("output","tables","12e_rf_accuracy.csv"))
  cat("\n-- Random Forest classification accuracy --\n")
  print(acc_summary, n = Inf)
  
  # ---- 7. Feature importance (mean |SHAP|) per task --------------------------
  shap_importance <- purrr::map_dfr(results, function(r) {
    imp <- colMeans(abs(r$shap))
    tibble::tibble(
      network   = r$name,
      kingdom   = r$kingdom,
      feature   = names(imp),
      mean_abs_shap = imp) |>
      dplyr::arrange(dplyr::desc(mean_abs_shap)) |>
      dplyr::slice_head(n = 15)
  })
  readr::write_csv(shap_importance,
                   here::here("output","tables","12e_shap_top_features.csv"))
  cat("\n-- Top 5 features per task --\n")
  shap_importance |>
    dplyr::group_by(network) |>
    dplyr::slice_head(n = 5) |>
    print(n = Inf)
  
  # ---- 8. Figures -------------------------------------------------------------
  # 8a — Accuracy bar chart
  fig_acc <- acc_summary |>
    dplyr::mutate(network = forcats::fct_reorder(network, LOOCV)) |>
    tidyr::pivot_longer(c(LOOCV, OOB), names_to = "metric", values_to = "acc") |>
    ggplot2::ggplot(ggplot2::aes(x = network, y = acc, fill = metric)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(0.75),
                      width = 0.7, colour = "grey20", linewidth = 0.2) +
    ggplot2::geom_hline(yintercept = 0.5, linetype = "dashed",
                        colour = "grey40") +
    ggplot2::scale_fill_manual(values = c(LOOCV = "#4C72B0", OOB = "#91BFDB")) +
    ggplot2::labs(x = NULL, y = "Classification accuracy",
                  fill = "Metric",
                  title = "RF classification — CK vs DS (3d)") +
    ggplot2::coord_flip() +
    theme_manuscript() +
    ggplot2::theme(legend.position = "bottom")
  save_fig(fig_acc, "12e_rf_accuracy", width = 7, height = 4.5)
  
  # ---- 8b. SHAP beeswarm (Boxplot + Jitter) for each network -----------------
  fig_shap_16s <- NULL
  fig_shap_its <- NULL
  
  for (nm in names(results)) {
    r <- results[[nm]]
    if (is.null(r$shap)) next
    
    # 1. THE FIX: Force rownames/colnames inside the loop
    if (is.null(rownames(r$shap)) || length(rownames(r$shap)) != nrow(r$rf_task$X)) {
      rownames(r$shap) <- rownames(r$rf_task$X)
    }
    if (is.null(colnames(r$shap)) || length(colnames(r$shap)) != ncol(r$rf_task$X)) {
      colnames(r$shap) <- colnames(r$rf_task$X)
    }
    
    # 2. Reshape and join
    shap_df <- as.data.frame(as.table(r$shap)) |> dplyr::rename(sample = Var1, feature = Var2, shap = Freq)
    x_df    <- as.data.frame(as.table(as.matrix(r$rf_task$X))) |> dplyr::rename(sample = Var1, feature = Var2, value = Freq)
    
    shap_long <- dplyr::inner_join(shap_df, x_df, by = c("sample", "feature"))
    
    if (nrow(shap_long) == 0) {
      message("  ⚠ SHAP plot for ", nm, ": join returned 0 rows. Check matrix dimnames.")
      next
    }
    
    top_feats <- shap_long |>
      dplyr::group_by(feature) |>
      dplyr::summarise(m = mean(abs(shap), na.rm = TRUE)) |>
      dplyr::slice_max(m, n = 10) |>
      dplyr::pull(feature)
    
    shap_long <- shap_long |> dplyr::filter(feature %in% top_feats)
    
    # 3. Plot
    fig_shap <- shap_long |>
      dplyr::filter(!is.na(shap)) |>
      dplyr::mutate(feature = forcats::fct_reorder(feature, abs(shap), .fun = mean)) |>
      ggplot2::ggplot(ggplot2::aes(x = shap, y = feature, colour = value)) +
      ggplot2::geom_boxplot(ggplot2::aes(group = feature), outlier.shape = NA, alpha = 0.3, width = 0.6, colour = "grey40", fill = "white") +
      ggplot2::geom_jitter(height = 0.15, size = 1.5, alpha = 0.8) +
      ggplot2::scale_colour_viridis_c(option = "D") +
      ggplot2::labs(x = "SHAP value (impact on DS probability)", y = NULL, colour = "Abundance",
                    title = paste0("SHAP — ", r$name, " (LOCCV acc = ", round(r$rf_task$loocv_acc, 2), ")")) +
      theme_manuscript(base_size = 9)
    
    save_fig(fig_shap, paste0("12e_shap_beeswarm_", nm), width = 7.5, height = 4.5)
    if (nm == "16S_root") fig_shap_16s <- fig_shap
    if (nm == "ITS_root") fig_shap_its <- fig_shap
  }
  
  list(acc = acc_summary, imp = shap_importance, fig_16s = fig_shap_16s, fig_its = fig_shap_its)
}


