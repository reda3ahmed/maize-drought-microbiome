# ============================================================================
# 05_normalize.R — Rarefaction, TSS, and CLR transforms
# ============================================================================

# ---- 1. Diagnostic: sample-depth distribution -------------------------------
qc_sample_depth <- function(ps, kingdom_label) {
  d <- phyloseq::sample_sums(ps)
  tibble::tibble(
    kingdom      = kingdom_label,
    n_samples    = length(d),
    min          = min(d),
    q1           = unname(stats::quantile(d, 0.25)),
    median       = unname(stats::median(d)),
    q3           = unname(stats::quantile(d, 0.75)),
    max          = max(d),
    mean         = mean(d),
    sd           = stats::sd(d),
    cv           = sd / mean,
    min_sample   = names(d)[which.min(d)],
    depth_5pct   = unname(stats::quantile(d, 0.05)),
    depth_10pct  = unname(stats::quantile(d, 0.10))
  )
}

# ---- 2. Rarefaction ---------------------------------------------------------
# Uses phyloseq::rarefy_even_depth with fixed seed for reproducibility.
# We use the *minimum* depth observed across samples so that no sample is
# dropped. This is the most conservative choice and keeps all n intact.
rarefy_to_min <- function(ps, seed = 42L, verbose = TRUE) {
  depths <- phyloseq::sample_sums(ps)
  depth  <- min(depths)
  if (verbose)
    message("  → Rarefying ", phyloseq::nsamples(ps), " samples to ",
            format(depth, big.mark = ","), " reads")
  ps_r <- phyloseq::rarefy_even_depth(
    ps, sample.size = depth, rngseed = seed, verbose = FALSE
  )
  ps_r <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_r) > 0, ps_r)
  attr(ps_r, "rarefaction_depth") <- depth
  ps_r
}

# ---- 3. TSS (relative abundance) --------------------------------------------
tss_transform <- function(ps) {
  phyloseq::transform_sample_counts(ps, function(x) x / sum(x))
}

# ---- 4. CLR (centered log-ratio) with Bayesian-multiplicative zero handling -
# Uses zCompositions::cmultRepl — the standard method for compositional
# microbiome data (Gloor et al. 2017, Frontiers in Microbiology).
clr_transform <- function(ps, seed = 42L) {
  set.seed(seed)
  otu <- as.matrix(phyloseq::otu_table(ps))
  if (!phyloseq::taxa_are_rows(ps)) otu <- t(otu)
  
  # cmultRepl expects samples in rows, taxa in columns
  otu_t <- t(otu)
  otu_imp <- zCompositions::cmultRepl(
    otu_t,
    label       = 0,      # zeros detected as exact zeros
    method      = "CZM",  # count zero multiplicative replacement
    output      = "p-counts",
    z.warning   = 0.99,
    suppress.print = TRUE
  )
  # CLR on the imputed counts
  otu_clr <- compositions::clr(otu_imp)
  
  # Back to phyloseq orientation
  otu_clr_t <- t(as.matrix(otu_clr))
  colnames(otu_clr_t) <- colnames(otu)
  
  ps_clr <- ps
  phyloseq::otu_table(ps_clr) <- phyloseq::otu_table(
    otu_clr_t, taxa_are_rows = TRUE
  )
  ps_clr
}

# ---- 5. Rarefaction curve diagnostic ----------------------------------------
fig_rarefaction_curve <- function(ps, kingdom_label, n_steps = 30) {
  depths <- phyloseq::sample_sums(ps)
  steps  <- unique(round(seq(min(depths), max(depths), length.out = n_steps)))
  otu    <- as.matrix(phyloseq::otu_table(ps))
  if (!phyloseq::taxa_are_rows(ps)) otu <- t(otu)
  
  set.seed(42)
  res <- purrr::map_dfr(steps, function(d) {
    sub <- apply(otu, 2, function(x) {
      # Multinomial subsampling without replacement approximation
      if (sum(x) <= d) return(x)
      as.vector(rmultinom(1, d, prob = x))
    })
    tibble::tibble(
      depth = d,
      mean_richness = mean(colSums(sub > 0)),
      sd_richness   = stats::sd(colSums(sub > 0))
    )
  })
  res$kingdom <- kingdom_label
  res
}

fig_rarefaction_plot <- function(curve_16S, curve_ITS) {
  dplyr::bind_rows(curve_16S, curve_ITS) |>
    ggplot2::ggplot(ggplot2::aes(x = depth, y = mean_richness,
                                 colour = kingdom)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = mean_richness - sd_richness,
                                      ymax = mean_richness + sd_richness,
                                      fill = kingdom),
                         alpha = 0.2, colour = NA) +
    ggplot2::geom_line(linewidth = 1) +
    ggplot2::facet_wrap(~ kingdom, scales = "free") +
    ggplot2::scale_x_continuous(labels = scales::comma) +
    ggplot2::labs(
      x = "Sequencing depth (reads)", y = "Mean observed richness",
      title = "Rarefaction curves"
    ) +
    theme_manuscript() +
    ggplot2::theme(legend.position = "none")
}

# ---- 6. Cross-check: post-rarefaction QC ------------------------------------
qc_after_rarefaction <- function(ps_rare, kingdom_label) {
  tibble::tibble(
    kingdom        = kingdom_label,
    n_samples      = phyloseq::nsamples(ps_rare),
    n_taxa         = phyloseq::ntaxa(ps_rare),
    depth_used     = attr(ps_rare, "rarefaction_depth"),
    sample_sums_min = min(phyloseq::sample_sums(ps_rare)),
    sample_sums_max = max(phyloseq::sample_sums(ps_rare))
  )
}