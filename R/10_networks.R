# ============================================================================
# 10_networks.R — Co-occurrence networks (SpiecEasi + igraph, no NetCoMi)
# ============================================================================

# ---- 1. Build network with SpiecEasi ----------------------------------------
build_network <- function(ps, group_label,
                          method = c("mb", "glasso", "sparcc"),
                          min_taxa = 10, min_samples = 6,
                          nlambda = 20, seed = 42L) {
  method <- match.arg(method)
  
  if (phyloseq::nsamples(ps) < min_samples) {
    message("  [", group_label, "] skipped: n < ", min_samples)
    return(NULL)
  }
  
  otu <- as.matrix(phyloseq::otu_table(ps))
  if (!phyloseq::taxa_are_rows(ps)) otu <- t(otu)
  # SpiecEasi wants samples × taxa
  otu <- t(otu)
  # Drop zero-variance taxa
  keep <- apply(otu, 2, function(x) sd(x) > 0)
  otu <- otu[, keep, drop = FALSE]
  if (ncol(otu) < min_taxa) return(NULL)
  
  set.seed(seed)
  res <- tryCatch({
    if (method == "sparcc") {
      se <- SpiecEasi::spiec.easi(
        otu, method = "sparcc",
        lambda.min.ratio = 1e-2, nlambda = nlambda,
        sel.criterion = 0, pulsar.select = FALSE
      )
    } else {
      se <- SpiecEasi::spiec.easi(
        otu, method = method,
        lambda.min.ratio = 1e-2, nlambda = nlambda,
        pulsar.params = list(rep.num = 20, ncores = 1)
      )
    }
    list(se = se, otu = otu, group = group_label, method = method,
         n_samples = nrow(otu), n_taxa = ncol(otu))
  }, error = function(e) {
    message("  [", group_label, "] failed: ", conditionMessage(e))
    NULL
  })
  res
}

# ---- 2. Extract adjacency + graph -------------------------------------------
network_graph <- function(net_obj) {
  if (is.null(net_obj)) return(NULL)
  adj <- tryCatch(SpiecEasi::getRefit(net_obj$se),
                  error = function(e) NULL)
  if (is.null(adj)) return(NULL)
  # Binary adjacency matrix
  adj_bin <- adj != 0
  diag(adj_bin) <- FALSE
  g <- igraph::graph_from_adjacency_matrix(adj_bin, mode = "undirected",
                                           diag = FALSE, weighted = NULL)
  igraph::V(g)$name <- colnames(net_obj$otu)
  attr(g, "n_samples") <- net_obj$n_samples
  attr(g, "group")     <- net_obj$group
  attr(g, "method")    <- net_obj$method
  g
}

# ---- 3. Keystones -----------------------------------------------------------
extract_keystones <- function(g, top_n = 10) {
  if (is.null(g) || igraph::vcount(g) == 0) return(NULL)
  tibble::tibble(
    taxon       = igraph::V(g)$name,
    degree      = igraph::degree(g),
    betweenness = igraph::betweenness(g),
    closeness   = igraph::closeness(g),
    group       = attr(g, "group"),
    method      = attr(g, "method"),
    n_samples   = attr(g, "n_samples")
  ) |>
    dplyr::slice_max(degree, n = top_n)
}

# ---- 4. Network metrics -----------------------------------------------------
network_metrics <- function(g) {
  if (is.null(g) || igraph::vcount(g) == 0) return(NULL)
  tibble::tibble(
    group          = attr(g, "group"),
    method         = attr(g, "method"),
    n_samples      = attr(g, "n_samples"),
    n_taxa         = igraph::vcount(g),
    n_edges        = igraph::ecount(g),
    density        = igraph::edge_density(g),
    mean_degree    = mean(igraph::degree(g)),
    modularity     = tryCatch(
      igraph::modularity(igraph::cluster_fast_greedy(g)),
      error = function(e) NA_real_),
    transitivity   = igraph::transitivity(g, type = "global"),
    mean_path      = tryCatch(igraph::mean_distance(g),
                              error = function(e) NA_real_)
  )
}

# ---- 5. Compare two networks (permutation test) -----------------------------
compare_networks <- function(g_ck, g_ds, label, n_perm = 999, seed = 42L) {
  if (is.null(g_ck) || is.null(g_ds)) {
    return(tibble::tibble(comparison = label, Jaccard = NA_real_,
                          p_perm = NA_real_, n_shared = NA_integer_))
  }
  
  # ---- Edge extraction (vectorized, no apply()) ----
  get_edges <- function(g) {
    el <- igraph::as_edgelist(g)
    if (nrow(el) == 0) return(character(0))
    # Canonical ordering: alphabetically smaller node first
    a <- pmin(el[, 1], el[, 2])
    b <- pmax(el[, 1], el[, 2])
    paste(a, b, sep = "__")
  }
  
  e1 <- get_edges(g_ck)
  e2 <- get_edges(g_ds)
  n1 <- length(e1)
  n2 <- length(e2)
  
  shared  <- intersect(e1, e2)
  union_  <- union(e1, e2)
  J <- if (length(union_) == 0) NA_real_ else length(shared) / length(union_)
  
  # ---- Fast permutation test ----
  # Null model: shuffle observed edges between the two networks, keeping
  # each network's edge count fixed. This preserves the true edge pool and
  # asks "how often would this much overlap occur by chance?"
  set.seed(seed)
  pool <- c(e1, e2)
  total <- length(pool)
  
  perm_j <- numeric(n_perm)
  for (i in seq_len(n_perm)) {
    shuf   <- sample.int(total, total, replace = FALSE)
    grp1   <- pool[shuf[1:n1]]
    grp2   <- pool[shuf[(n1 + 1):(n1 + n2)]]
    s <- length(intersect(grp1, grp2))
    u <- length(union(grp1, grp2))
    perm_j[i] <- if (u == 0) NA_real_ else s / u
  }
  p_perm <- mean(perm_j >= J, na.rm = TRUE)
  
  tibble::tibble(
    comparison = label,
    n_edges_ck = n1,
    n_edges_ds = n2,
    n_shared   = length(shared),
    Jaccard    = J,
    p_perm     = p_perm
  )
}

# ---- 6. Visualize ------------------------------------------------------------
export_gephi <- function(net_obj, ps_obj, label, out_dir = "output/network_exports", top_n_phyla = 15) {
  if (is.null(net_obj)) return(invisible(NULL))
  fs::dir_create(out_dir)
  
  adj  <- as.matrix(SpiecEasi::getRefit(net_obj$se))
  beta <- tryCatch(SpiecEasi::getOptBeta(net_obj$se), error = function(e) NULL)
  if (!is.null(beta)) beta <- as.matrix(beta)
  
  asv_ids <- colnames(net_obj$otu)
  if (is.null(rownames(adj))) { rownames(adj) <- asv_ids; colnames(adj) <- asv_ids }
  if (!is.null(beta) && is.null(rownames(beta))) { rownames(beta) <- asv_ids; colnames(beta) <- asv_ids }
  
  edges <- which(adj != 0 & upper.tri(adj), arr.ind = TRUE)
  if (nrow(edges) == 0) return(invisible(NULL))
  
  edges_df <- tibble::tibble(
    source = colnames(adj)[edges[, "row"]],
    target = colnames(adj)[edges[, "col"]],
    weight = if (!is.null(beta)) as.numeric(beta[edges]) else 1,
    sign   = ifelse(weight > 0, "positive", "negative")
  )
  
  g <- igraph::graph_from_adjacency_matrix(adj, mode = "undirected", diag = FALSE, weighted = TRUE)
  igraph::V(g)$name <- asv_ids
  
  tax <- as.data.frame(phyloseq::tax_table(ps_obj))
  tax$asv <- rownames(tax)
  
  nodes_df <- tibble::tibble(Id = asv_ids) |>
    dplyr::left_join(tax, by = c("Id" = "asv"))
  
  # Group the top phyla and collapse the rest to "Other"
  top_phyla <- nodes_df |>
    dplyr::count(phylum, sort = TRUE) |>
    utils::head(top_n_phyla) |>
    dplyr::pull(phylum)
  
  nodes_df <- nodes_df |>
    dplyr::mutate(
      phylum_grouped = ifelse(phylum %in% top_phyla, phylum, "Other"),
      Label = dplyr::coalesce(
        dplyr::na_if(genus, "Unclassified"), dplyr::na_if(family, "Unclassified"),
        dplyr::na_if(order, "Unclassified"), dplyr::na_if(phylum, "Unclassified"), "Unclassified"
      ),
      degree      = igraph::degree(g),
      betweenness = igraph::betweenness(g)
    )
  
  readr::write_csv(edges_df, file.path(out_dir, paste0("edges_", label, ".csv")))
  readr::write_csv(nodes_df, file.path(out_dir, paste0("nodes_", label, ".csv")))
}

export_gephi_igraph <- function(g, ps_obj, label, out_dir = "output/network_exports", top_n_phyla = 15) {
  if (is.null(g) || igraph::vcount(g) == 0) return(invisible(NULL))
  fs::dir_create(out_dir)
  
  edges_df <- igraph::as_data_frame(g, what = "edges")
  if (nrow(edges_df) == 0) return(invisible(NULL))
  # Create a dummy weight/sign if not present
  edges_df <- edges_df |> dplyr::mutate(weight = 1, sign = "positive")
  
  asv_ids <- igraph::V(g)$name
  tax <- as.data.frame(phyloseq::tax_table(ps_obj))
  tax$asv <- rownames(tax)
  
  nodes_df <- tibble::tibble(Id = asv_ids) |>
    dplyr::left_join(tax, by = c("Id" = "asv"))
  
  top_phyla <- nodes_df |> dplyr::count(phylum, sort = TRUE) |> utils::head(top_n_phyla) |> dplyr::pull(phylum)
  
  nodes_df <- nodes_df |>
    dplyr::mutate(
      phylum_grouped = ifelse(phylum %in% top_phyla, phylum, "Other"),
      Label = dplyr::coalesce(
        dplyr::na_if(genus, "Unclassified"), dplyr::na_if(family, "Unclassified"),
        dplyr::na_if(order, "Unclassified"), dplyr::na_if(phylum, "Unclassified"), "Unclassified"
      ),
      degree      = igraph::degree(g),
      betweenness = igraph::betweenness(g)
    )
  
  readr::write_csv(edges_df, file.path(out_dir, paste0("edges_", label, ".csv")))
  readr::write_csv(nodes_df, file.path(out_dir, paste0("nodes_", label, ".csv")))
}

# --- Add this at the bottom of R/10_networks.R ---
fig_network <- function(g, title = "Network") {
  if (is.null(g) || igraph::vcount(g) == 0) return(NULL)
  
  if (requireNamespace("ggraph", quietly = TRUE)) {
    p <- ggraph::ggraph(g, layout = 'fr') + 
      ggraph::geom_edge_link(alpha = 0.3, colour = "grey60") + 
      ggraph::geom_node_point(colour = "#1F77B4", size = 2.5) +
      ggplot2::labs(title = title) +
      ggplot2::theme_void() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
        legend.position = "none"
      )
    return(p)
  } else {
    message("⚠ ggraph package not installed. Install it using install.packages('ggraph')")
    return(NULL)
  }
}