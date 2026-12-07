# ============================================================================
# 04_tree.R — Phylogenetic tree construction from ASV representative sequences
# ============================================================================

# ---- 1. Subset phyloseq to one tissue ---------------------------------------
subset_to_tissue <- function(ps, tissue_name = "root") {
  sd <- as.data.frame(phyloseq::sample_data(ps))
  keep_samples <- rownames(sd)[sd$tissue == tissue_name]
  ps_sub <- phyloseq::prune_samples(keep_samples, ps)
  ps_sub <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_sub) > 0, ps_sub)
  ps_sub
}

# ---- 2. Build tree (DECIPHER + phangorn) ------------------------------------
build_tree <- function(seqs, seed = 42L, processors = 1L,
                       ml_optimize = TRUE, verbose = TRUE) {
  
  set.seed(seed)
  n <- length(seqs)
  
  if (verbose) message("  → Aligning ", n, " sequences (DECIPHER)...")
  aln <- DECIPHER::AlignSeqs(seqs, processors = processors, verbose = FALSE)
  
  if (verbose) message("  → Converting to phyDat...")
  phy <- phangorn::as.phyDat(aln)
  
  if (verbose) message("  → ML distance matrix...")
  dm <- phangorn::dist.ml(phy)
  
  if (verbose) message("  → Neighbor-joining starting tree...")
  tree <- phangorn::NJ(dm)
  
  if (ml_optimize) {
    if (verbose) message("  → ML optimization (GTR+Γ+I, NNI)...")
    fit <- phangorn::pml(tree, data = phy)
    fit <- phangorn::optim.pml(
      fit,
      model        = "GTR",
      optInv       = TRUE,
      optGamma     = TRUE,
      rearrangement = "NNI",
      control      = phangorn::pml.control(trace = 0)
    )
    tree <- fit$tree
  }
  
  if (verbose) message("  → Midpoint rooting...")
  tree <- phangorn::midpoint(tree)
  
  tree
}

# ---- 3. Tree QC --------------------------------------------------------------
qc_tree <- function(tree, ps, kingdom_label) {
  tibble::tibble(
    kingdom         = kingdom_label,
    n_tips          = length(tree$tip.label),
    n_asvs_expected = phyloseq::ntaxa(ps),
    tip_match       = setequal(tree$tip.label, phyloseq::taxa_names(ps)),
    is_rooted       = ape::is.rooted(tree),
    is_binary       = ape::is.binary(tree),
    n_internal      = tree$Nnode,
    total_branch_len = sum(tree$edge.length)
  )
}


# ---- 4. Attach tree to phyloseq ---------------------------------------------
attach_tree <- function(ps, tree) {
  if (!setequal(tree$tip.label, phyloseq::taxa_names(ps))) {
    stop("Tree tips do not match phyloseq taxa names.")
  }
  phyloseq::phy_tree(ps) <- tree
  ps
}

# ---- 5. Fan-plot preview -----------------------------------------------------
fig_tree_overview <- function(tree, kingdom_label) {
  ggtree::ggtree(tree, layout = "fan", linewidth = 0.15, color = "grey35",
                 open.angle = 15) +
    ggplot2::labs(
      title    = paste0(kingdom_label, " ASV phylogeny — ",
                        length(tree$tip.label), " tips"),
      subtitle = "Midpoint-rooted ML tree (GTR+Γ+I)"
    ) +
    theme_manuscript() +
    ggplot2::theme(
      axis.text  = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_blank()
    )
}