# ============================================================================
# 09_differential_abundance.R - DESeq2 ONLY (tissue-specific Wald DS vs CK)
# ============================================================================
# All LRT, ANCOM-BC2, MaAsLin2, ALDEx2 and multi-method consensus code has
# been removed. The only inferential analysis below is the additive Wald
# DS-versus-CK model with poscounts size factors. Volcano helpers are kept
# because they plot the unfiltered output of that single analysis.

prepare_for_da <- function(ps, min_reads = 10, min_prev_frac = 0.2,
                           min_sample_reads = 100) {
  otu <- as.matrix(phyloseq::otu_table(ps))
  if (!phyloseq::taxa_are_rows(ps)) otu <- t(otu)
  total <- rowSums(otu); prev <- rowSums(otu > 0) / ncol(otu)
  keep <- total >= min_reads & prev >= min_prev_frac
  ps_f <- phyloseq::prune_taxa(keep, ps)
  ps_f <- phyloseq::prune_samples(
    phyloseq::sample_sums(ps_f) >= min_sample_reads, ps_f)
  ps_f <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_f) > 0, ps_f)
  
  sd <- as.data.frame(phyloseq::sample_data(ps_f), stringsAsFactors = FALSE)
  sd <- data.frame(sd, check.names = FALSE)
  sd$drought       <- factor(sd$drought, levels = c("CK", "DS"))
  sd$temperature_f <- factor(sd$temperature_f, levels = c(30, 35, 40, 45))
  if ("tissue" %in% names(sd)) sd$tissue <- factor(sd$tissue)
  rownames(sd) <- sd$sample
  phyloseq::sample_data(ps_f) <- phyloseq::sample_data(sd)
  ps_f
}

fig_volcano <- function(df, kingdom_label, title_suffix = "",
                        lfc_col = "log2FoldChange",
                        p_col = "padj") {
  df <- df |>
    dplyr::filter(!is.na(.data[[p_col]])) |>
    dplyr::mutate(
      sig = dplyr::case_when(
        .data[[p_col]] < 0.05 & .data[[lfc_col]] >  1 ~ "Up (DS > CK)",
        .data[[p_col]] < 0.05 & .data[[lfc_col]] < -1 ~ "Down (DS < CK)",
        .data[[p_col]] < 0.05 ~ "Sig. (small LFC)",
        TRUE ~ "NS"),
      neg_log10_padj = -log10(pmax(.data[[p_col]], 1e-300)))
  
  cols <- c("Up (DS > CK)" = "#D62728", "Down (DS < CK)" = "#1F77B4",
            "Sig. (small LFC)" = "#9467BD", "NS" = "grey80")
  
  p <- ggplot2::ggplot(df, ggplot2::aes(x = .data[[lfc_col]],
                                        y = neg_log10_padj,
                                        colour = sig)) +
    ggplot2::geom_point(size = 1.4, alpha = 0.7) +
    ggplot2::scale_colour_manual(values = cols) +
    ggplot2::geom_hline(yintercept = -log10(0.05),
                        linetype = "dashed", colour = "grey40") +
    ggplot2::geom_vline(xintercept = c(-1, 1),
                        linetype = "dashed", colour = "grey40") +
    ggplot2::labs(x = expression(log[2]~"fold change"),
                  y = expression(-log[10]~"(adjusted p)"),
                  colour = NULL,
                  title = paste0("Differential abundance — ", kingdom_label,
                                 if (nzchar(title_suffix))
                                   paste0(" (", title_suffix, ")") else "")) +
    theme_manuscript()
  
  top <- df |>
    dplyr::filter(!is.na(.data[[p_col]]), .data[[p_col]] < 0.05) |>
    dplyr::arrange(.data[[p_col]]) |>
    dplyr::slice_head(n = 5)
  if (nrow(top) && "genus" %in% names(top)) {
    top$label <- ifelse(!is.na(top$genus) & top$genus != "Unclassified",
                        top$genus, top$phylum)
    p <- p + ggrepel::geom_text_repel(
      data = top, ggplot2::aes(label = label),
      size = 2.8, max.overlaps = 20, box.padding = 0.3)
  }
  p
}

deseq2_wald_by_tissue <- function(ps_16S, ps_ITS) {
  wald_one <- function(ps, tissue, kingdom) {
    sd <- as.data.frame(phyloseq::sample_data(ps), stringsAsFactors = FALSE)
    keep <- rownames(sd)[sd$tissue == tissue]
    if (length(keep) < 10) return(NULL)

    ps_sub <- phyloseq::prune_samples(keep, ps)
    ps_sub <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_sub) > 0, ps_sub)

    # Additive model, compositional size factors, Wald DS-versus-CK contrast.
    dds <- phyloseq::phyloseq_to_deseq2(ps_sub, ~ drought + temperature_f)
    dds <- DESeq2::estimateSizeFactors(dds, type = "poscounts")
    dds <- DESeq2::DESeq(dds, quiet = TRUE)
    res <- DESeq2::results(dds, contrast = c("drought", "DS", "CK"), alpha = 0.01)

    out <- as.data.frame(res) |>
      tibble::rownames_to_column("asv") |>
      dplyr::mutate(tissue = tissue, kingdom = kingdom,
                    method = "DESeq2_wald")

    # Optional taxonomy columns for volcano labelling.
    tax <- as.data.frame(phyloseq::tax_table(ps_sub), stringsAsFactors = FALSE)
    tax$asv <- rownames(tax)
    keep_cols <- intersect(c("asv", "phylum", "genus"), names(tax))
    if (length(keep_cols) > 1) {
      out <- out |> dplyr::left_join(tax[, keep_cols, drop = FALSE], by = "asv")
    }
    out
  }

  bact <- wald_one(ps_16S, "root", "Bacteria")
  fung <- dplyr::bind_rows(
    lapply(c("root", "stem", "leaf", "ear", "tassel"),
           function(t) wald_one(ps_ITS, t, "Fungi"))
  )
  dplyr::bind_rows(bact, fung)
}
