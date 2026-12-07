# ============================================================================
# 02_import_asv.R — ASV table import, taxonomy parsing, phyloseq construction
# ============================================================================
# All functions are pure (no side effects) so {targets} can cache them.
# ============================================================================

# ---- 1. Load ASV CSV ---------------------------------------------------------
load_asv_csv <- function(path) {
  stopifnot(file.exists(path))
  first_line <- readLines(path, n = 1, warn = FALSE)
  first_line <- sub("^\ufeff", "", first_line)
  
  counts <- c(tab   = stringr::str_count(first_line, "\t"),
              comma = stringr::str_count(first_line, ","),
              semi  = stringr::str_count(first_line, ";"))
  sep <- switch(names(which.max(counts)),
                tab = "\t", comma = ",", semi = ";")
  
  df <- readr::read_delim(
    path, delim = sep, show_col_types = FALSE,
    progress = FALSE, name_repair = "minimal"
  )
  
  nms <- names(df)
  
  # First column -> "asv" (robust to trailing spaces)
  nms[1] <- "asv"
  
  # Normalize taxonomy column names (case-insensitive), leave sample columns alone
  tax_ranks <- c("domain", "kingdom", "phylum", "class",
                 "order", "family", "genus", "species")
  for (r in tax_ranks) {
    idx <- which(tolower(trimws(nms)) == r)
    if (length(idx) == 1) nms[idx] <- r
  }
  names(df) <- nms
  
  if (!"asv" %in% names(df))
    stop("Column 'asv' not found in ", basename(path))
  
  df
}

# ---- 2. Split counts vs taxonomy --------------------------------------------
split_asv_table <- function(df) {
  tax_cols <- c("domain","kingdom","phylum","class",
                "order","family","genus","species")
  missing_tax <- setdiff(tax_cols, names(df))
  if (length(missing_tax))
    stop("Missing taxonomy columns: ", paste(missing_tax, collapse = ", "))
  
  asv_ids <- df$asv
  if (anyDuplicated(asv_ids)) stop("Duplicate ASV IDs detected")
  
  counts_df <- df |> dplyr::select(-dplyr::all_of(tax_cols), -asv)
  tax_df    <- df |> dplyr::select(dplyr::all_of(tax_cols))
  
  counts_mat <- as.matrix(counts_df)
  rownames(counts_mat) <- asv_ids
  storage.mode(counts_mat) <- "integer"
  
  tax_df$asv <- asv_ids
  list(
    asv_ids  = asv_ids,
    counts   = counts_mat,
    taxonomy = tax_df
  )
}

# ---- 3. Clean taxonomy strings ----------------------------------------------
clean_taxonomy <- function(tax_df) {
  
  ranks <- c("domain","kingdom","phylum","class",
             "order","family","genus","species")
  
  # Prefixes used by Majorbio/SILVA/UNITE
  prefixes <- c("d__","k__","p__","c__","o__","f__","g__","s__")
  
  strip_prefix <- function(x) {
    x <- as.character(x)
    for (p in prefixes) x <- sub(paste0("^", p), "", x)
    x
  }
  
  # Values that denote "no confident assignment"
  is_placeholder <- function(x) {
    is.na(x) |
      grepl("^norank",             x, ignore.case = TRUE) |
      grepl("^unclassified",       x, ignore.case = TRUE) |
      grepl("_Incertae_sedis$",    x) |
      grepl("^NA$",                x)
  }
  
  # Build parallel raw + clean tables
  clean <- tax_df |> dplyr::select(-asv)
  raw   <- clean
  
  for (r in ranks) {
    v <- strip_prefix(clean[[r]])
    v[is_placeholder(v)] <- NA_character_
    clean[[r]] <- v
  }
  # For 16S: Majorbio sets kingdom = "k__norank_d__Bacteria" for every bacterial ASV;
  # we mirror domain into kingdom so downstream code has a consistent field.
  if (all(is.na(clean[, "kingdom"])) && !all(is.na(clean[, "domain"]))) {
    clean[, "kingdom"] <- clean[, "domain"]
  }
  names(clean) <- ranks
  names(raw)   <- paste0(ranks, "_raw")
  
  # Taxa must have unique row names equal to ASV IDs
  asv_ids <- tax_df$asv
  clean_tbl <- as.matrix(clean); rownames(clean_tbl) <- asv_ids
  raw_tbl   <- as.matrix(raw);   rownames(raw_tbl)   <- asv_ids
  
  list(clean = clean_tbl, raw = raw_tbl)
}

# ---- 4. Load representative FASTA sequences ---------------------------------
load_rep_seqs <- function(fasta_path) {
  stopifnot(file.exists(fasta_path))
  seqs <- Biostrings::readDNAStringSet(fasta_path)
  names(seqs) <- sub("\\s+.*$", "", names(seqs))  # strip description after ID
  seqs
}

# ---- 5. Build raw phyloseq object -------------------------------------------
build_phyloseq_raw <- function(split, tax_clean, seqs, metadata) {
  
  # Subset taxonomy + sequences to ASVs present in the counts
  asvs <- rownames(split$counts)
  
  tax_clean <- tax_clean[asvs, , drop = FALSE]
  if (!is.null(seqs)) seqs <- seqs[asvs]
  
  otu <- phyloseq::otu_table(split$counts, taxa_are_rows = TRUE)
  tax <- phyloseq::tax_table(tax_clean)
  
  # sample_data: metadata must have rownames = sample IDs
  meta_df <- as.data.frame(metadata)
  rownames(meta_df) <- meta_df$sample
  # Ensure metadata sample order matches the count columns
  meta_df <- meta_df[colnames(split$counts), , drop = FALSE]
  sd <- phyloseq::sample_data(meta_df)
  
  args <- list(otu, tax, sd)
  if (!is.null(seqs)) args <- c(args, list(phyloseq::refseq(seqs)))
  
  do.call(phyloseq::phyloseq, args)
}


# ---- 6. QC summaries ---------------------------------------------------------
qc_read_depth <- function(ps, kingdom_label = NULL) {
  
  # Total reads per sample
  reads <- phyloseq::sample_sums(ps)
  
  # Observed richness per sample (extract the "Observed" column properly)
  rich_df <- phyloseq::estimate_richness(ps, measures = "Observed")
  richness <- as.numeric(rich_df[, "Observed"])
  names(richness) <- rownames(rich_df)
  
  # Compose per-sample table
  per_sample <- tibble::tibble(
    sample       = names(reads),
    total_reads  = as.numeric(reads),
    asv_richness = richness[sample]
  )
  
  # Kingdom label — inferred from tax_table if not given
  if (is.null(kingdom_label)) {
    tt <- phyloseq::tax_table(ps)
    dom <- unique(stats::na.omit(tt[, "domain"]))
    kingdom_label <- if (length(dom)) as.character(dom[1]) else "Unknown"
  }
  per_sample$kingdom <- kingdom_label
  
  per_sample <- per_sample |>
    dplyr::select(sample, kingdom, total_reads, asv_richness)
  
  summary <- per_sample |>
    dplyr::summarise(
      kingdom       = dplyr::first(kingdom),
      n_samples     = dplyr::n(),
      reads_min     = min(total_reads),
      reads_q1      = unname(stats::quantile(total_reads, 0.25)),
      reads_median  = unname(stats::median(total_reads)),
      reads_q3      = unname(stats::quantile(total_reads, 0.75)),
      reads_max     = max(total_reads),
      reads_mean    = mean(total_reads),
      reads_sd      = stats::sd(total_reads),
      asv_min       = min(asv_richness),
      asv_median    = unname(stats::median(asv_richness)),
      asv_max       = max(asv_richness),
      .groups       = "drop"
    )
  
  list(per_sample = per_sample, summary = summary)
}

qc_taxonomy_completeness <- function(tax_clean) {
  ranks <- c("domain","kingdom","phylum","class",
             "order","family","genus","species")
  tibble::tibble(
    rank             = ranks,
    n_unique         = apply(tax_clean, 2, function(x) length(unique(na.omit(x)))),
    n_missing        = apply(tax_clean, 2, function(x) sum(is.na(x))),
    pct_missing      = round(100 * n_missing / nrow(tax_clean), 2)
  )
}

# ---- 7. QC figures ----------------------------------------------------------
fig_read_depth <- function(qc) {
  ggplot2::ggplot(qc$per_sample,
                  ggplot2::aes(x = total_reads, fill = kingdom)) +
    ggplot2::geom_histogram(bins = 40, colour = "white", linewidth = 0.2) +
    ggplot2::facet_wrap(~ kingdom, scales = "free", ncol = 1) +
    ggplot2::scale_x_continuous(labels = scales::comma) +
    ggplot2::labs(
      x = "Total reads per sample", y = "Number of samples",
      title = "Sequencing depth per sample"
    ) +
    theme_manuscript()
}

fig_richness_raw <- function(qc) {
  ggplot2::ggplot(qc$per_sample,
                  ggplot2::aes(x = asv_richness, fill = kingdom)) +
    ggplot2::geom_histogram(bins = 40, colour = "white", linewidth = 0.2) +
    ggplot2::facet_wrap(~ kingdom, scales = "free", ncol = 1) +
    ggplot2::labs(
      x = "Observed ASVs per sample", y = "Number of samples",
      title = "ASV richness per sample (unfiltered)"
    ) +
    theme_manuscript()
}

fig_tax_phylum_raw <- function(ps) {
  phy <- phyloseq::tax_glom(ps, taxrank = "phylum", NArm = FALSE)
  df  <- phyloseq::psmelt(phy) |>
    dplyr::mutate(phylum = dplyr::coalesce(phylum, "Unclassified")) |>
    dplyr::group_by(sample, phylum) |>
    dplyr::summarise(reads = sum(Abundance), .groups = "drop") |>
    dplyr::group_by(sample) |>
    dplyr::mutate(rel_abund = reads / sum(reads)) |>
    dplyr::ungroup()
  
  # Keep top 15 phyla by total abundance
  keep <- df |>
    dplyr::group_by(phylum) |>
    dplyr::summarise(total = sum(reads), .groups = "drop") |>
    dplyr::slice_max(total, n = 15) |>
    dplyr::pull(phylum)
  
  df |>
    dplyr::mutate(phylum = dplyr::if_else(phylum %in% keep, phylum, "Other")) |>
    dplyr::group_by(sample, phylum) |>
    dplyr::summarise(rel_abund = sum(rel_abund), .groups = "drop") |>
    ggplot2::ggplot(ggplot2::aes(x = sample, y = rel_abund, fill = phylum)) +
    ggplot2::geom_col(width = 1) +
    ggplot2::labs(
      x = NULL, y = "Relative abundance", fill = "Phylum",
      title = "Phylum-level composition (unfiltered, all samples)"
    ) +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank()
    ) +
    theme_manuscript()
}