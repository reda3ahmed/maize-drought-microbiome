# ============================================================================
# 12a_cross_kingdom.R — Bacteria × Fungi co-occurrence networks (optimized)
# ============================================================================
# Scaling note: full ASV table (~3300 taxa) with SpiecEasi-MB is intractable
# at n=16-20. We filter to taxa present in ≥50% of samples AND with ≥0.1%
# mean relative abundance before network inference. This reduces the taxon
# pool to ~200-400 without losing biologically meaningful signal.
# ----------------------------------------------------------------------------
run_cross_kingdom <- function(ps_16s, ps_its) {
  suppressPackageStartupMessages({
    library(tidyverse); library(phyloseq); library(SpiecEasi)
    library(igraph); library(here)
  })
  
  set.seed(42)
  
  # ---- 1. Load phyloseq objects ----------------------------------------------
  #ps_16s <- readRDS(here::here("data","processed","ps_16S_root_tree.rds"))
  #ps_its <- readRDS(here::here("data","processed","ps_ITS_tree.rds"))
  
  ps_its_root <- phyloseq::subset_samples(ps_its, tissue == "root")
  ps_its_root <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_its_root) > 0,
                                      ps_its_root)
  
  # ---- 2. CRITICAL: subset to 3d only ----------------------------------------
  ps_16s_3d <- phyloseq::subset_samples(ps_16s, timepoint == "3d")
  ps_16s_3d <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_16s_3d) > 0, ps_16s_3d)
  ps_its_3d <- phyloseq::subset_samples(ps_its_root, timepoint == "3d")
  ps_its_3d <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_its_3d) > 0, ps_its_3d)
  
  cat("After 3d subset:\n")
  cat("  16S root: ", phyloseq::nsamples(ps_16s_3d), " samples, ",
      phyloseq::ntaxa(ps_16s_3d), " taxa\n", sep = "")
  cat("  ITS root: ", phyloseq::nsamples(ps_its_3d), " samples, ",
      phyloseq::ntaxa(ps_its_3d), " taxa\n", sep = "")
  
  # ---- 3. Aggressive prevalence + abundance filter ---------------------------
  filter_taxa_strict <- function(ps, min_prev = 0.5, min_mean_rel = 1e-3) {
    # Prevalence
    prev <- phyloseq::taxa_are_rows(ps)
    otu <- as.matrix(phyloseq::otu_table(ps))
    if (!prev) otu <- t(otu)
    rel  <- sweep(otu, 2, colSums(otu), "/")
    keep_prev <- rowSums(otu > 0) / ncol(otu) >= min_prev
    keep_abund <- rowMeans(rel) >= min_mean_rel
    keep <- keep_prev & keep_abund
    message("  Filtering: ", sum(keep), " of ", length(keep),
            " taxa retained (prev >= ", min_prev,
            ", mean rel >= ", min_mean_rel, ")")
    phyloseq::prune_taxa(keep, ps)
  }
  
  ps_16s_filt <- filter_taxa_strict(ps_16s_3d, 0.5, 1e-3)
  ps_its_filt <- filter_taxa_strict(ps_its_3d, 0.5, 1e-3)
  
  cat("After filtering:\n")
  cat("  16S: ", phyloseq::ntaxa(ps_16s_filt), " taxa\n", sep = "")
  cat("  ITS: ", phyloseq::ntaxa(ps_its_filt), " taxa\n", sep = "")
  
  # ---- 4. Extract OTU matrices -----------------------------------------------
  extract_otu <- function(ps) {
    otu <- as.matrix(phyloseq::otu_table(ps))
    if (phyloseq::taxa_are_rows(ps)) otu <- t(otu)
    otu
  }
  
  otu_16s <- extract_otu(ps_16s_filt)
  otu_its <- extract_otu(ps_its_filt)
  
  # ---- 5. Cross-domain network builder (optimized) ---------------------------
  build_cross_kingdom <- function(otu_16s, otu_its, label,
                                  nlambda = 20, rep_num = 10) {
    common <- intersect(rownames(otu_16s), rownames(otu_its))
    if (length(common) < 12) {
      message("  [", label, "] skip: only ", length(common), " common samples")
      return(NULL)
    }
    
    o1 <- otu_16s[common, , drop = FALSE]
    o2 <- otu_its[common, , drop = FALSE]
    
    o1 <- o1[, apply(o1, 2, sd) > 0, drop = FALSE]
    o2 <- o2[, apply(o2, 2, sd) > 0, drop = FALSE]
    
    n_total <- ncol(o1) + ncol(o2)
    message("  [", label, "] 16S: ", ncol(o1), " | ITS: ", ncol(o2),
            " | total: ", n_total, " | samples: ", nrow(o1))
    
    if (n_total > 800) {
      message("  [", label, "] total taxa > 800; taking top 300 per kingdom")
      o1 <- o1[, order(colMeans(o1), decreasing = TRUE)[1:min(300, ncol(o1))],
               drop = FALSE]
      o2 <- o2[, order(colMeans(o2), decreasing = TRUE)[1:min(300, ncol(o2))],
               drop = FALSE]
      message("  → reduced to 16S: ", ncol(o1), " | ITS: ", ncol(o2))
    }
    
    t0 <- Sys.time()
    se <- tryCatch(
      SpiecEasi::spiec.easi(
        list(o1, o2),
        method = "mb",
        nlambda = nlambda,
        lambda.min.ratio = 1e-2,
        pulsar.params = list(rep.num = rep_num, ncores = 2,
                             thresh = 0.05)
      ),
      error = function(e) { message("  failed: ", conditionMessage(e)); NULL })
    
    if (is.null(se)) return(NULL)
    message("  [", label, "] SpiecEasi done in ",
            round(difftime(Sys.time(), t0, units = "mins"), 1), " min")
    
    # ---- Extract edges ----
    adj <- as.matrix(SpiecEasi::getRefit(se))
    if (is.null(rownames(adj))) {
      all_ids <- c(colnames(o1), colnames(o2))
      rownames(adj) <- all_ids; colnames(adj) <- all_ids
    }
    
    edges <- which(adj != 0 & upper.tri(adj), arr.ind = TRUE)
    if (nrow(edges) == 0) {
      message("  [", label, "] 0 edges"); return(NULL)
    }
    
    n_16s <- ncol(o1)
    edge_df <- tibble::tibble(
      source      = colnames(adj)[edges[, "row"]],
      target      = colnames(adj)[edges[, "col"]],
      source_king = ifelse(edges[, "row"] <= n_16s, "Bacteria", "Fungi"),
      target_king = ifelse(edges[, "col"] <= n_16s, "Bacteria", "Fungi"),
      edge_type   = dplyr::case_when(
        source_king == "Bacteria" & target_king == "Bacteria" ~ "Bacteria-Bacteria",
        source_king == "Fungi"    & target_king == "Fungi"    ~ "Fungi-Fungi",
        TRUE                                                   ~ "Bacteria-Fungi")
    )
    
    g <- igraph::graph_from_adjacency_matrix(adj, mode = "undirected", diag = FALSE)
    igraph::V(g)$name <- colnames(adj)
    
    tax_16s <- as.data.frame(phyloseq::tax_table(ps_16s_filt), stringsAsFactors = FALSE)
    tax_16s$asv <- rownames(tax_16s)
    tax_its <- as.data.frame(phyloseq::tax_table(ps_its_filt), stringsAsFactors = FALSE)
    tax_its$asv <- rownames(tax_its)
    
    node_df <- tibble::tibble(
      Id        = colnames(adj),
      kingdom   = ifelse(seq_along(Id) <= n_16s, "Bacteria", "Fungi"),
      degree    = igraph::degree(g),
      betweenness = igraph::betweenness(g),
      group     = label
    ) |>
      dplyr::left_join(
        dplyr::bind_rows(
          tax_16s |> dplyr::mutate(kingdom = "Bacteria"),
          tax_its |> dplyr::mutate(kingdom = "Fungi")),
        by = c("Id" = "asv", "kingdom"))
    
    list(edges = edge_df, nodes = node_df, graph = g, label = label,
         n_16s = n_16s, n_its = ncol(o2), n_samples = nrow(o1))
  }
  
  # ---- 6. Build CK and DS networks ------------------------------------------
  sd_16s <- as.data.frame(phyloseq::sample_data(ps_16s_filt), stringsAsFactors = FALSE)
  sd_16s <- data.frame(sd_16s, check.names = FALSE)
  
  # Align samples
  common_samples <- intersect(rownames(otu_16s), rownames(otu_its))
  otu_16s <- otu_16s[common_samples, , drop = FALSE]
  otu_its <- otu_its[common_samples, , drop = FALSE]
  
  ck_samples <- common_samples[sd_16s$drought[match(common_samples, rownames(sd_16s))] == "CK"]
  ds_samples <- common_samples[sd_16s$drought[match(common_samples, rownames(sd_16s))] == "DS"]
  
  cat("\nCK samples: ", length(ck_samples), " | DS samples: ", length(ds_samples), "\n")
  
  net_ck <- build_cross_kingdom(otu_16s[ck_samples, , drop = FALSE],
                                otu_its[ck_samples, , drop = FALSE],
                                "CrossKingdom_CK")
  net_ds <- build_cross_kingdom(otu_16s[ds_samples, , drop = FALSE],
                                otu_its[ds_samples, , drop = FALSE],
                                "CrossKingdom_DS")
  
  # ---- 7. Compare ------------------------------------------------------------
  compare_cross_kingdom <- function(net_ck, net_ds) {
    if (is.null(net_ck) || is.null(net_ds)) return(NULL)
    classify <- function(df) {
      df |> dplyr::count(edge_type, name = "n") |>
        tidyr::pivot_wider(names_from = edge_type, values_from = n, values_fill = 0)
    }
    ck_sum <- classify(net_ck$edges); ds_sum <- classify(net_ds$edges)
    
    tibble::tibble(
      comparison        = "CK_vs_DS",
      total_edges_ck    = nrow(net_ck$edges),
      total_edges_ds    = nrow(net_ds$edges),
      bact_bact_ck      = ck_sum[["Bacteria-Bacteria"]] %||% 0,
      bact_bact_ds      = ds_sum[["Bacteria-Bacteria"]] %||% 0,
      fungi_fungi_ck    = ck_sum[["Fungi-Fungi"]] %||% 0,
      fungi_fungi_ds    = ds_sum[["Fungi-Fungi"]] %||% 0,
      cross_kingdom_ck  = ck_sum[["Bacteria-Fungi"]] %||% 0,
      cross_kingdom_ds  = ds_sum[["Bacteria-Fungi"]] %||% 0
    )
  }
  
  cross_compare <- compare_cross_kingdom(net_ck, net_ds)
  
  # ---- 8. Export -------------------------------------------------------------
  OUT_DIR <- here::here("output","network_exports")
  fs::dir_create(OUT_DIR)
  
  for (nm in c("CrossKingdom_CK", "CrossKingdom_DS")) {
    net <- if (nm == "CrossKingdom_CK") net_ck else net_ds
    if (is.null(net)) next
    readr::write_csv(net$edges, file.path(OUT_DIR, paste0("edges_", nm, ".csv")))
    readr::write_csv(net$nodes, file.path(OUT_DIR, paste0("nodes_", nm, ".csv")))
  }
  
  if (!is.null(cross_compare)) {
    readr::write_csv(cross_compare,
                     here::here("output","tables","12a_cross_kingdom_comparison.csv"))
    cat("\n-- Cross-kingdom comparison --\n"); print(cross_compare)
  }
  
  # ---- 9. Visualise ----------------------------------------------------------
  plot_cross_kingdom <- function(net, title) {
    if (is.null(net)) return(NULL)
    g <- net$graph
    col <- ifelse(igraph::V(g)$name %in%
                    net$nodes$Id[net$nodes$kingdom == "Bacteria"],
                  "#4C72B0", "#D6616B")
    set.seed(42)
    plot(g, layout = igraph::layout_with_fr(g),
         vertex.size = 4, vertex.label = NA,
         vertex.color = col, edge.width = 0.4,
         edge.color = "grey70", main = title)
  }
  
  pdf(here::here("output","figures","12a_cross_kingdom_CK.pdf"), width = 8, height = 8)
  plot_cross_kingdom(net_ck, "Cross-kingdom network — CK (root, 3d)")
  dev.off()
  
  pdf(here::here("output","figures","12a_cross_kingdom_DS.pdf"), width = 8, height = 8)
  plot_cross_kingdom(net_ds, "Cross-kingdom network — DS (root, 3d)")
  dev.off()
  
  list(compare = cross_compare, net_ck = net_ck, net_ds = net_ds)
}

