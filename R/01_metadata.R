# ============================================================================
# 01_metadata.R — Metadata import, cleaning, validation, and QC
# ----------------------------------------------------------------------------
# Exports functions used by _targets.R. Never run standalone.
# ============================================================================

# ---- 1. Load raw metadata ---------------------------------------------------
load_metadata <- function(path) {
  stopifnot(file.exists(path))
  readr::read_csv(
    path,
    locale        = readr::locale(encoding = "UTF-8"),
    show_col_types = FALSE,
    progress      = FALSE
  ) |>
    janitor::clean_names()        # Sample -> sample, Temperature -> temperature, etc.
}

# ---- 2. Clean and derive variables -----------------------------------------
clean_metadata <- function(raw) {
  
  required <- c("sample", "treatment", "tissue", "stress",
                "replicate", "temperature", "drought")
  missing_req <- setdiff(required, names(raw))
  if (length(missing_req))
    stop("Missing required columns: ", paste(missing_req, collapse = ", "))
  
  meta <- raw |>
    # (a) Drop redundant tissue indicator columns
    dplyr::select(-dplyr::any_of(c("tassel", "ear", "leaf", "stem", "root"))) |>
    # (b) Fix known typo
    dplyr::mutate(
      treatment = dplyr::if_else(sample == "CK_3d_ear_T2_2",
                                 "CK_3d_ear_T2", treatment)
    ) |>
    # (c) Derive analysis variables
    dplyr::mutate(
      temperature  = as.numeric(stringr::str_remove(temperature, "^T")),
      replicate_id = as.integer(stringr::str_remove(replicate, "^R")),
      timepoint    = dplyr::if_else(stringr::str_detect(treatment, "_0d_"),
                                    "0d", "3d"),
      design_group = dplyr::case_when(
        timepoint == "0d" & drought == "CK" ~ "Baseline_CK",
        timepoint == "0d" & drought == "DS" ~ "Baseline_DS",
        timepoint == "3d" & drought == "CK" ~ "Factorial_CK",
        timepoint == "3d" & drought == "DS" ~ "Factorial_DS",
        TRUE ~ NA_character_
      )
    ) |>
    # (d) Factor with meaningful ordering
    dplyr::mutate(
      tissue        = factor(tissue,
                             levels = c("root", "stem", "leaf", "ear", "tassel")),
      drought       = factor(drought, levels = c("CK", "DS")),
      timepoint     = factor(timepoint, levels = c("0d", "3d")),
      stress        = factor(stress,
                             levels = c("AbsoluteControl", "OnlyHeat",
                                        "DroughtOnly", "Drought_Heat")),
      temperature_f = factor(temperature, levels = c(30, 35, 40, 45))
    )
  
  meta
}

# ---- 3. Structural validation ----------------------------------------------
validate_metadata <- function(meta) {
  
  checks <- list()
  checks$n_samples            <- nrow(meta)
  checks$n_unique_samples     <- dplyr::n_distinct(meta$sample)
  checks$all_samples_unique   <- checks$n_samples == checks$n_unique_samples
  checks$n_unique_treatments  <- dplyr::n_distinct(meta$treatment)
  checks$tissues              <- as.character(levels(meta$tissue))
  checks$temperatures         <- sort(unique(meta$temperature))
  checks$stresses             <- as.character(levels(meta$stress))
  checks$n_replicates_per_trt <- meta |>
    dplyr::count(treatment) |>
    dplyr::pull(n) |>
    unique()
  
  # Consistency: treatment == sample minus trailing _<digit>
  checks$treatment_consistent <- all(
    stringr::str_remove(meta$sample, "_[0-9]+$") == meta$treatment
  )
  # Consistency: tissue appears inside treatment string
  # Majorbio abbreviates "tassel" as "tass" in treatment strings
  tissue_abbrev <- c(root = "root", stem = "stem", leaf = "leaf",
                     ear  = "ear",  tassel = "tass")
  checks$tissue_consistent <- all(
    mapply(
      function(trt, tis) {
        stringr::str_detect(
          trt,
          paste0("_", tissue_abbrev[[as.character(tis)]], "(_|$)")
        )
      },
      meta$treatment, meta$tissue
    )
  )
  # Consistency: drought letter appears in treatment string
  checks$drought_consistent <- all(
    stringr::str_detect(meta$treatment, paste0("^", as.character(meta$drought), "_"))
  )
  # Design cell counts
  checks$design_table <- meta |>
    dplyr::count(design_group, tissue, name = "n") |>
    tidyr::pivot_wider(names_from = design_group, values_from = n, values_fill = 0)
  
  checks
}

# ---- 4. Sample-ID cross-check against ASV table headers --------------------
read_asv_header <- function(path) {
  stopifnot(file.exists(path))
  first_line <- readLines(path, n = 1, warn = FALSE)
  # Strip UTF-8 BOM if present
  first_line <- sub("^\ufeff", "", first_line)
  # Auto-detect delimiter: whichever character appears most often
  counts <- c(
    tab   = stringr::str_count(first_line, "\t"),
    comma = stringr::str_count(first_line, ","),
    semi  = stringr::str_count(first_line, ";")
  )
  sep <- switch(names(which.max(counts)),
                tab   = "\t",
                comma = ",",
                semi  = ";")
  message("Detected delimiter in ", basename(path), ": '",
          ifelse(sep == "\t", "\\t", sep), "'")
  strsplit(first_line, sep, fixed = TRUE)[[1]]
}

crosscheck_sample_ids <- function(meta, path_16s, path_its) {
  tax_cols <- c("domain", "kingdom", "phylum", "class",
                "order", "family", "genus", "species")
  
  s16 <- setdiff(read_asv_header(path_16s)[-1], tax_cols)
  sI  <- setdiff(read_asv_header(path_its)[-1], tax_cols)
  m   <- as.character(meta$sample)
  
  tibble::tibble(
    comparison = c(
      "n_metadata", "n_16S_cols", "n_ITS_cols",
      "meta ∩ 16S", "meta ∩ ITS", "16S ∩ ITS",
      "in_meta_not_16S", "in_meta_not_ITS",
      "in_16S_not_meta", "in_ITS_not_meta"
    ),
    n = c(
      length(m), length(s16), length(sI),
      length(intersect(m, s16)), length(intersect(m, sI)),
      length(intersect(s16, sI)),
      length(setdiff(m, s16)), length(setdiff(m, sI)),
      length(setdiff(s16, m)), length(setdiff(sI, m))
    )
  )
}

# ---- 5. QC summary tables and figures --------------------------------------
summarise_metadata <- function(meta) {
  
  # Table A: counts by design × tissue
  tabA <- meta |>
    dplyr::count(design_group, tissue, name = "n") |>
    tidyr::pivot_wider(names_from = design_group, values_from = n,
                       values_fill = 0) |>
    dplyr::arrange(tissue)
  
  # Table B: counts by treatment (full grain)
  tabB <- meta |>
    dplyr::count(tissue, drought, timepoint, temperature, name = "n") |>
    dplyr::arrange(tissue, drought, timepoint, temperature)
  
  # Table C: treatment × replicate table
  tabC <- meta |>
    dplyr::count(treatment, name = "n") |>
    dplyr::arrange(treatment)
  
  list(counts_by_design_tissue = tabA,
       counts_by_full_grain    = tabB,
       counts_by_treatment     = tabC)
}

figure_design_heatmap <- function(meta) {
  tab <- meta |> dplyr::count(tissue, temperature_f, drought, timepoint) |>
    dplyr::mutate(temperature_f = factor(temperature_f)) # Force discrete
  
  ggplot2::ggplot(tab, ggplot2::aes(x = temperature_f, y = tissue, fill = drought)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.6, position = position_dodge(width = 0.9)) +
    ggplot2::geom_text(ggplot2::aes(label = n), colour = "white", fontface = "bold", size = 4, position = position_dodge(width = 0.9)) +
    ggplot2::facet_grid(timepoint ~ ., scales = "free_y", space = "free_y") +
    ggplot2::scale_fill_manual(values = PAL$drought) +
    ggplot2::labs(x = "Temperature (°C)", y = NULL, fill = "Drought",
                  title = "Sample design across tissues, temperatures, and timepoints") +
    theme_manuscript()
}