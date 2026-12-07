# ============================================================================
# 07_beta.R — Beta diversity distances, PERMANOVA, dispersion, ordination
# ============================================================================

# ---- 1. Compute distance matrices -------------------------------------------
compute_distances <- function(ps_tss, ps_clr, tree, kingdom_label,
                              use_unifrac = TRUE) {
  
  # Bray-Curtis and Jaccard on TSS
  d_bc  <- phyloseq::distance(ps_tss, method = "bray")
  d_jac <- phyloseq::distance(ps_tss, method = "jaccard", binary = TRUE)
  
  # Aitchison on CLR
  d_ait <- phyloseq::distance(ps_clr, method = "euclidean")
  
  # UniFrac (uses tree + TSS data)
  d_uf <- NULL; d_wuf <- NULL
  if (use_unifrac && !is.null(tree)) {
    # Temporarily attach tree if not already present
    if (is.null(phyloseq::phy_tree(ps_tss, errorIfNULL = FALSE))) {
      phyloseq::phy_tree(ps_tss) <- tree
    }
    d_uf  <- phyloseq::UniFrac(ps_tss, weighted = FALSE)
    d_wuf <- phyloseq::UniFrac(ps_tss, weighted = TRUE)
  }
  
  list(
    kingdom  = kingdom_label,
    bray     = d_bc,
    jaccard  = d_jac,
    aitchison = d_ait,
    unifrac  = d_uf,
    wunifrac = d_wuf
  )
}

# ---- 2. Global PERMANOVA -----------------------------------------------------
permanova_global <- function(dist_obj, metadata, formula,
                             kingdom_label, metric_label,
                             n_perm = 9999, seed = 42L) {
  set.seed(seed)
  
  df <- as.data.frame(metadata, stringsAsFactors = FALSE)
  df <- data.frame(df, check.names = FALSE)
  
  labels_vec <- attr(dist_obj, "Labels")
  if (is.null(labels_vec)) labels_vec <- labels(dist_obj)
  if (is.null(labels_vec)) labels_vec <- rownames(as.matrix(dist_obj))
  if (is.null(labels_vec))
    stop("Cannot extract sample labels from distance matrix.")
  
  df$sample <- as.character(df$sample)
  m <- match(labels_vec, df$sample)
  if (any(is.na(m)))
    stop("Missing metadata for samples: ",
         paste(labels_vec[is.na(m)], collapse = ", "))
  df <- df[m, , drop = FALSE]
  rownames(df) <- df$sample
  
  vars <- all.vars(formula)
  miss <- setdiff(vars, names(df))
  if (length(miss))
    stop("Formula variables missing from metadata: ",
         paste(miss, collapse = ", "))
  
  for (v in vars) {
    if (is.character(df[[v]])) df[[v]] <- factor(df[[v]])
    if (is.factor(df[[v]]))    df[[v]] <- droplevels(df[[v]])
  }
  
  # ---- THE FIX -----------------------------------------------------------
  # The LHS of the formula must refer to a variable that exists in THIS
  # function's execution frame, because vegan evaluates YVAR only in
  # parent.frame(). Our distance matrix is the local variable `dist_obj`.
  term_labs <- attr(stats::terms(formula), "term.labels")
  fml_local <- stats::as.formula(
    paste("dist_obj ~", paste(term_labs, collapse = " + "))
  )
  # ------------------------------------------------------------------------
  
  fit <- vegan::adonis2(
    fml_local,
    data         = df,
    permutations = n_perm,
    by           = "terms"
  )
  
  tibble::tibble(
    kingdom = kingdom_label,
    metric  = metric_label,
    term    = rownames(fit),
    df      = fit$Df,
    SS      = fit$SumOfSqs,
    R2      = fit$R2,
    F       = fit$F,
    p       = fit$`Pr(>F)`
  ) |> dplyr::filter(!is.na(p))
}

# ---- 3. betadisper (dispersion homogeneity) ---------------------------------
betadisper_test <- function(dist_obj, metadata, group_var,
                            kingdom_label, metric_label,
                            n_perm = 9999, seed = 42L) {
  set.seed(seed)
  
  df <- as.data.frame(metadata, stringsAsFactors = FALSE)
  df <- data.frame(df, check.names = FALSE)
  
  labels_vec <- attr(dist_obj, "Labels")
  if (is.null(labels_vec)) labels_vec <- labels(dist_obj)
  if (is.null(labels_vec)) labels_vec <- rownames(as.matrix(dist_obj))
  
  df$sample <- as.character(df$sample)
  m <- match(labels_vec, df$sample)
  if (any(is.na(m)))
    stop("Missing metadata for samples: ",
         paste(labels_vec[is.na(m)], collapse = ", "))
  df <- df[m, , drop = FALSE]
  
  grp <- droplevels(factor(df[[group_var]]))
  bd  <- vegan::betadisper(dist_obj, group = grp)
  perm <- vegan::permutest(bd, permutations = n_perm)
  
  tibble::tibble(
    kingdom = kingdom_label,
    metric  = metric_label,
    group   = group_var,
    F       = perm$tab$F[1],
    p       = perm$tab$`Pr(>F)`[1]
  )
}

# ---- 4. PCoA from any distance matrix ---------------------------------------
pcoa_df <- function(dist_obj, metadata, kingdom_label, metric_label) {
  pco <- stats::cmdscale(dist_obj, k = 2, eig = TRUE)
  var_exp <- round(100 * pco$eig[1:2] / sum(pco$eig[pco$eig > 0]), 1)
  
  df <- as.data.frame(pco$points)
  colnames(df) <- c("Axis1", "Axis2")
  df$sample <- rownames(df)
  
  # Build metadata as a clean data.frame with sample as a plain column
  meta <- as.data.frame(metadata, stringsAsFactors = FALSE)
  meta <- data.frame(meta, check.names = FALSE)
  if (!"sample" %in% names(meta)) {
    meta$sample <- rownames(meta)
  }
  meta$sample <- as.character(meta$sample)
  
  df <- dplyr::left_join(df, meta, by = "sample")
  df$kingdom <- kingdom_label
  df$metric  <- metric_label
  attr(df, "var_exp") <- var_exp
  df
}

# ---- 5. PCoA figure ----------------------------------------------------------
fig_pcoa <- function(pcoa_tbl, kingdom_label, metric_label,
                     colour_var = "tissue", shape_var = "drought",
                     ellipse_var = "tissue") {
  var_exp <- attr(pcoa_tbl, "var_exp")
  
  ggplot2::ggplot(pcoa_tbl,
                  ggplot2::aes(x = Axis1, y = Axis2,
                               colour = .data[[colour_var]])) +
    ggplot2::stat_ellipse(ggplot2::aes(group = .data[[ellipse_var]], colour = .data[[ellipse_var]]), 
                          type = "norm", level = 0.68, linewidth = 0.6, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data[[shape_var]]),
                        size = 2.2, alpha = 0.9) +
    scale_colour_auto(colour_var) +                        # ← auto palette
    ggplot2::labs(
      x = paste0("PCoA 1 (", var_exp[1], "%)"),
      y = paste0("PCoA 2 (", var_exp[2], "%)"),
      colour = colour_var, shape = shape_var,
      title = paste0(metric_label, " — ", kingdom_label)
    ) +
    theme_manuscript()
}

# ---- 5b. Faceted PCoA (colour = temperature within each tissue) ---------
fig_pcoa_faceted <- function(pcoa_tbl, kingdom_label, metric_label,
                             facet = "tissue",
                             colour_var  = "temperature_f",
                             shape_var   = "drought",
                             ellipse_var = "drought",
                             nrow = 2) {
  var_exp <- attr(pcoa_tbl, "var_exp")
  
  ggplot2::ggplot(pcoa_tbl,
                  ggplot2::aes(x = Axis1, y = Axis2,
                               colour = .data[[colour_var]])) +
    ggplot2::stat_ellipse(ggplot2::aes(group = .data[[ellipse_var]], colour = .data[[ellipse_var]]), 
                          type = "norm", level = 0.68, linewidth = 0.5, linetype = 2, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data[[shape_var]]),
                        size = 1.9, alpha = 0.9) +
    scale_colour_auto(colour_var) +                        # ← auto palette
    ggplot2::facet_wrap(stats::as.formula(paste("~", facet)),
                        nrow = nrow, scales = "free") +
    ggplot2::labs(
      x = paste0("PCoA 1 (", var_exp[1], "%)"),
      y = paste0("PCoA 2 (", var_exp[2], "%)"),
      colour = colour_var, shape = shape_var,
      title = paste0(metric_label, " — ", kingdom_label, " (per tissue)")
    ) +
    theme_manuscript() +
    ggplot2::theme(legend.position = "right")
}

# ---- 6. NMDS figure ----------------------------------------------------------
fig_nmds <- function(dist_obj, metadata, kingdom_label, metric_label,
                     colour_var = "tissue", shape_var = "drought",
                     seed = 42L) {
  set.seed(seed)
  nm <- vegan::metaMDS(dist_obj, k = 2, trymax = 100, autotransform = FALSE,
                       trace = FALSE)
  
  df <- as.data.frame(nm$points)
  colnames(df) <- c("NMDS1", "NMDS2")
  df$sample <- rownames(df)
  
  meta <- as.data.frame(metadata, stringsAsFactors = FALSE)
  meta <- data.frame(meta, check.names = FALSE)
  if (!"sample" %in% names(meta)) meta$sample <- rownames(meta)
  meta$sample <- as.character(meta$sample)
  
  df <- dplyr::left_join(df, meta, by = "sample")
  
  ggplot2::ggplot(df, ggplot2::aes(x = NMDS1, y = NMDS2,
                                   colour = .data[[colour_var]])) +
    ggplot2::stat_ellipse(ggplot2::aes(group = .data[[colour_var]]),
                          type = "norm", level = 0.68,
                          linewidth = 0.6, show.legend = FALSE) +
    ggplot2::geom_point(ggplot2::aes(shape = .data[[shape_var]]),
                        size = 2.2, alpha = 0.9) +
    scale_colour_auto(colour_var) +                        # ← auto palette
    ggplot2::annotate("text", x = Inf, y = Inf, hjust = 1.1, vjust = 1.5,
                      label = paste0("stress = ", round(nm$stress, 3)),
                      size = 3.5) +
    ggplot2::labs(x = "NMDS1", y = "NMDS2",
                  colour = colour_var, shape = shape_var,
                  title = paste0("NMDS ", metric_label, " — ", kingdom_label)) +
    theme_manuscript()
}

# ---- 7. Per-tissue PERMANOVA -------------------------------------------------
permanova_by_tissue <- function(dist_obj, metadata, formula,
                                kingdom_label, metric_label,
                                n_perm = 9999, seed = 42L) {
  df <- as.data.frame(metadata, stringsAsFactors = FALSE)
  df <- data.frame(df, check.names = FALSE)
  df$sample <- as.character(df$sample)
  
  dm_full <- as.matrix(dist_obj)
  dm_labels <- rownames(dm_full)
  if (is.null(dm_labels)) dm_labels <- attr(dist_obj, "Labels")
  
  tissues <- unique(as.character(df$tissue))
  purrr::map_dfr(tissues, function(tt) {
    keep <- df$sample[df$tissue == tt]
    keep <- intersect(keep, dm_labels)
    if (length(keep) < 6) return(NULL)
    
    dm_sub <- stats::as.dist(dm_full[keep, keep, drop = FALSE])
    
    df_sub <- df[match(keep, df$sample), , drop = FALSE]
    rownames(df_sub) <- df_sub$sample
    for (v in all.vars(formula)) {
      if (is.character(df_sub[[v]])) df_sub[[v]] <- factor(df_sub[[v]])
      if (is.factor(df_sub[[v]]))    df_sub[[v]] <- droplevels(df_sub[[v]])
    }
    
    fml_env <- new.env(parent = parent.frame())
    for (nm in names(df_sub)) assign(nm, df_sub[[nm]], envir = fml_env)
    assign(".response", dm_sub, envir = fml_env)
    
    term_labs <- attr(stats::terms(formula), "term.labels")
    fml_local <- stats::as.formula(
      paste("dm_sub ~", paste(term_labs, collapse = " + "))
    )
    
    set.seed(seed)
    fit <- tryCatch(
      vegan::adonis2(fml_local, data = df_sub,
                     permutations = n_perm, by = "terms"),
      error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    
    tibble::tibble(
      kingdom = kingdom_label, metric = metric_label, tissue = tt,
      term = rownames(fit), df = fit$Df,
      R2 = fit$R2, F = fit$F, p = fit$`Pr(>F)`
    ) |> dplyr::filter(!is.na(p))
  })
}