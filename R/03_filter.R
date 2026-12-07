# ============================================================================
# 03_filter.R — Filtering ASV tables to analysis-ready phyloseq objects
# ============================================================================

# ---- 1. Taxonomy fixes (from Step 2 review) ---------------------------------
fix_kingdom_16S <- function(tax_clean) {
  # Majorbio sets kingdom = "k__norank_d__Bacteria"; mirror domain -> kingdom
  if (all(is.na(tax_clean[, "kingdom"])) && !all(is.na(tax_clean[, "domain"]))) {
    tax_clean[, "kingdom"] <- tax_clean[, "domain"]
  }
  tax_clean
}

# ---- 2. Chloroplast / Mitochondria / Archaea detection (16S) ----------------
is_organelle_or_archaea <- function(tax_clean) {
  ranks <- c("domain", "kingdom", "phylum", "class", "order", "family", "genus")
  hits <- lapply(ranks, function(r) {
    x <- tax_clean[, r]
    grepl("chloroplast|mitochondria", x, ignore.case = TRUE) |
      grepl("^Archaea$", x, ignore.case = TRUE)
  })
  Reduce(`|`, hits)
}

# ---- 3. ITS: non-Fungi detection --------------------------------------------
is_non_fungal <- function(tax_clean) {
  k <- tax_clean[, "kingdom"]
  d <- tax_clean[, "domain"]
  !(grepl("fungi", k, ignore.case = TRUE) |
      grepl("fungi", d, ignore.case = TRUE))
}

# ---- 4. Generic abundance + prevalence filter -------------------------------
filter_by_abundance_prevalence <- function(ps,
                                           min_total_reads = 10L,
                                           min_samples     = 3L) {
  otu <- as.matrix(phyloseq::otu_table(ps))
  if (phyloseq::taxa_are_rows(ps)) {
    total <- rowSums(otu)
    prev  <- rowSums(otu > 0)
    keep  <- total >= min_total_reads & prev >= min_samples
  } else {
    total <- colSums(otu)
    prev  <- colSums(otu > 0)
    keep  <- total >= min_total_reads & prev >= min_samples
  }
  phyloseq::prune_taxa(keep, ps)
}

# ---- 5. Master filter function (16S) ----------------------------------------
# Design decision: Majorbio's delivered 16S table is already heavily filtered
# (no singletons, no rare taxa). Applying our own abundance/prevalence filter
# on top is redundant and drops samples. We therefore ONLY remove
# chloroplast / mitochondria / archaea — the biologically mandatory step.
filter_16S <- function(ps, tax_clean_fixed) {
  bad <- is_organelle_or_archaea(tax_clean_fixed)
  ps_clean <- phyloseq::prune_taxa(!bad, ps)
  
  list(
    ps = ps_clean,
    n_removed_taxonomy  = sum(bad),
    n_removed_abundance = 0L,
    n_samples_retained  = phyloseq::nsamples(ps_clean),
    thresholds = list(
      organelle_removal = TRUE,
      abundance_filter  = FALSE,
      prevalence_filter = FALSE
    )
  )
}

# ---- 6. Master filter function (ITS) ----------------------------------------
filter_ITS <- function(ps, tax_clean_fixed,
                       min_total_reads = 10L, min_samples = 3L) {
  bad <- is_non_fungal(tax_clean_fixed)
  ps1 <- phyloseq::prune_taxa(!bad, ps)
  removed_taxa <- sum(bad)
  
  ps2 <- filter_by_abundance_prevalence(ps1, min_total_reads, min_samples)
  ps2 <- phyloseq::prune_samples(phyloseq::sample_sums(ps2) > 0, ps2)
  
  list(
    ps = ps2,
    n_removed_taxonomy  = removed_taxa,
    n_removed_abundance = phyloseq::ntaxa(ps1) - phyloseq::ntaxa(ps2),
    n_samples_retained  = phyloseq::nsamples(ps2)
  )
}

# ---- 7. Before/after QC comparison ------------------------------------------
qc_compare_filtering <- function(ps_before, ps_after, kingdom_label) {
  # ASV-level
  asv_tbl <- tibble::tibble(
    kingdom      = kingdom_label,
    stage        = c("raw", "filtered"),
    n_asvs       = c(phyloseq::ntaxa(ps_before), phyloseq::ntaxa(ps_after)),
    n_samples    = c(phyloseq::nsamples(ps_before), phyloseq::nsamples(ps_after)),
    total_reads  = c(sum(phyloseq::sample_sums(ps_before)),
                     sum(phyloseq::sample_sums(ps_after))),
    median_reads = c(stats::median(phyloseq::sample_sums(ps_before)),
                     stats::median(phyloseq::sample_sums(ps_after))),
    min_reads    = c(min(phyloseq::sample_sums(ps_before)),
                     min(phyloseq::sample_sums(ps_after))),
    max_reads    = c(max(phyloseq::sample_sums(ps_before)),
                     max(phyloseq::sample_sums(ps_after)))
  )
  
  # Rank-level retention (using clean taxonomy)
  ranks <- c("phylum", "class", "order", "family", "genus")
  rank_tbl <- purrr::map_dfr(ranks, function(r) {
    tb <- phyloseq::tax_table(ps_before)[, r]
    ta <- phyloseq::tax_table(ps_after)[, r]
    tibble::tibble(
      kingdom = kingdom_label,
      rank    = r,
      n_raw   = dplyr::n_distinct(stats::na.omit(tb)),
      n_filt  = dplyr::n_distinct(stats::na.omit(ta))
    )
  })
  
  # Per-sample read depth comparison
  per_sample <- dplyr::full_join(
    tibble::tibble(sample = names(phyloseq::sample_sums(ps_before)),
                   reads_raw = as.numeric(phyloseq::sample_sums(ps_before))),
    tibble::tibble(sample = names(phyloseq::sample_sums(ps_after)),
                   reads_filt = as.numeric(phyloseq::sample_sums(ps_after))),
    by = "sample"
  ) |>
    dplyr::mutate(
      pct_retained = 100 * reads_filt / reads_raw,
      kingdom      = kingdom_label
    )
  
  list(asv_level = asv_tbl, rank_level = rank_tbl, per_sample = per_sample)
}

# ---- 8. Figures -------------------------------------------------------------
fig_depth_before_after <- function(comp) {
  comp$per_sample |>
    tidyr::pivot_longer(c(reads_raw, reads_filt),
                        names_to = "stage", values_to = "reads") |>
    dplyr::mutate(stage = dplyr::recode(stage,
                                        reads_raw  = "Raw",
                                        reads_filt = "Filtered")) |>
    ggplot2::ggplot(ggplot2::aes(x = reads, fill = stage)) +
    ggplot2::geom_histogram(bins = 40, colour = "white", linewidth = 0.2,
                            alpha = 0.7, position = "identity") +
    ggplot2::scale_x_continuous(labels = scales::comma) +
    ggplot2::labs(x = "Reads per sample", y = "Number of samples",
                  fill = NULL,
                  title = paste0("Read depth before/after filtering — ",
                                 unique(comp$asv_level$kingdom))) +
    theme_manuscript()
}

fig_phylum_before_after <- function(ps_before, ps_after, kingdom_label,
                                    top_n = 12) {
  build_df <- function(ps, stage) {
    phy <- phyloseq::tax_glom(ps, taxrank = "phylum", NArm = FALSE)
    phyloseq::psmelt(phy) |>
      dplyr::mutate(phylum = dplyr::coalesce(phylum, "Unclassified")) |>
      dplyr::group_by(sample, phylum) |>
      dplyr::summarise(reads = sum(Abundance), .groups = "drop") |>
      dplyr::group_by(sample) |>
      dplyr::mutate(rel = reads / sum(reads),
                    stage = stage) |>
      dplyr::ungroup()
  }
  df <- dplyr::bind_rows(build_df(ps_before, "Raw"),
                         build_df(ps_after,  "Filtered"))
  keep <- df |>
    dplyr::group_by(phylum) |>
    dplyr::summarise(t = sum(reads), .groups = "drop") |>
    dplyr::slice_max(t, n = top_n) |>
    dplyr::pull(phylum)
  df |>
    dplyr::mutate(phylum = dplyr::if_else(phylum %in% keep, phylum, "Other")) |>
    dplyr::group_by(stage, sample, phylum) |>
    dplyr::summarise(rel = sum(rel), .groups = "drop") |>
    ggplot2::ggplot(ggplot2::aes(x = sample, y = rel, fill = phylum)) +
    ggplot2::geom_col(width = 1) +
    ggplot2::facet_grid(~ stage, scales = "free_x", space = "free_x") +
    ggplot2::labs(x = NULL, y = "Relative abundance", fill = "Phylum",
                  title = paste0("Phylum composition before/after filtering — ",
                                 kingdom_label)) +
    ggplot2::theme(
      axis.text.x  = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank()
    ) +
    theme_manuscript()
}