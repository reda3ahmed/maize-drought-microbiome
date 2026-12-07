# R/11a_import_physiology_raw.R  — function-only, silent
suppressPackageStartupMessages({
  library(tidyverse); library(readxl); library(here)
})
WB_RAW <- here::here("data", "raw", "physiology",
                     "Detailed_Version_Physiology_raw.xlsx")

read_sheet_quiet <- function(sheet) {
  suppressMessages(
    readxl::read_excel(WB_RAW, sheet = sheet,
                       col_names = FALSE, .name_repair = "minimal")
  )
}

extract_replicates <- function(sheet_data, ck_rows, ds_rows,
                               ck_cols, ds_cols, tissue, variable) {
  process_block <- function(rows, cols) {
    block <- sheet_data[rows, cols, drop = FALSE]
    if (ncol(block) > 0 && any(grepl("CK|DS|T1", block[[1]]))) {
      block$Treatment <- block[[1]]
      block <- block[, -1, drop = FALSE]
    } else {
      block$Treatment <- sheet_data[[1]][rows]
    }
    block[] <- lapply(block, as.character)
    n_reps <- ncol(block) - 1
    if (n_reps > 0) names(block)[1:n_reps] <- paste0("Rep_", seq_len(n_reps))
    block |>
      tidyr::pivot_longer(cols = -Treatment,
                          names_to = "Replicate", values_to = "value") |>
      dplyr::mutate(
        Replicate = as.integer(stringr::str_extract(Replicate, "\\d+")),
        value     = suppressWarnings(as.numeric(value))
      ) |>
      dplyr::filter(!is.na(value), !is.na(Treatment))
  }
  dplyr::bind_rows(process_block(ck_rows, ck_cols),
                   process_block(ds_rows, ds_cols)) |>
    dplyr::mutate(tissue = tissue, variable = variable)
}

wrap_physiology_raw_import <- function() {
  biomass <- read_sheet_quiet("Biomass")
  dw <- dplyr::bind_rows(
    extract_replicates(biomass, 4:19, 26:41,  2:7,  2:7, "stem", "dry_weight"),
    extract_replicates(biomass, 4:19, 26:41, 12:17, 12:17, "leaf", "dry_weight"),
    extract_replicates(biomass, 4:19, 26:41, 22:24, 22:24, "root", "dry_weight"))
  fw <- dplyr::bind_rows(
    extract_replicates(biomass, 48:63, 70:85,  2:7,  2:7, "stem", "fresh_weight"),
    extract_replicates(biomass, 48:63, 70:85, 12:17, 12:17, "leaf", "fresh_weight"),
    extract_replicates(biomass, 48:63, 70:85, 22:24, 22:24, "root", "fresh_weight"))
  
  physio <- read_sheet_quiet("Physiological and biochemical")
  leaf_vars   <- c("SOD","POD","CAT","MDA","soluble_sugar","proline")
  leaf_starts <- c(4, 43, 82, 121, 160, 199)
  leaf_phys <- purrr::map2_dfr(leaf_vars, leaf_starts,
                               \(v,s) extract_replicates(physio, s:(s+15), s:(s+15), 2:4, 10:13, "leaf", v))
  root_starts <- c(23, 62, 101, 140, 179, 218)
  root_phys <- purrr::map2_dfr(leaf_vars, root_starts,
                               \(v,s) extract_replicates(physio, s:(s+15), s:(s+15), 2:4, 10:13, "root", v))
  
  stem_chem <- read_sheet_quiet("Stem lignin and cellulo content")
  lignin    <- extract_replicates(stem_chem,  4:19,  4:19, 2:4, 10:13, "stem", "lignin")
  cellulose <- extract_replicates(stem_chem, 24:39, 24:39, 2:5, 11:15, "stem", "cellulose")
  
  photo <- read_sheet_quiet("Leaf photosynthetic index")
  spad  <- extract_replicates(photo, 4:19, 20:35, 2:4,  2:4, "leaf", "SPAD")
  fvfam <- extract_replicates(photo, 4:19, 20:35, 8:14, 8:14, "leaf", "Fv_Fm")
  
  root_scan <- read_sheet_quiet("Root scanning data")
  root_length  <- extract_replicates(root_scan,  4:19,  4:19, 2:4, 9:12, "root","root_length")
  root_surface <- extract_replicates(root_scan, 26:41, 26:41, 2:4, 9:12, "root","root_surface")
  root_diam    <- extract_replicates(root_scan, 48:63, 48:63, 2:4, 9:12, "root","root_diameter")
  root_vol     <- extract_replicates(root_scan, 70:85, 70:85, 2:4, 9:12, "root","root_volume")
  
  phys_raw <- dplyr::bind_rows(
    dw, fw, leaf_phys, root_phys, lignin, cellulose, spad, fvfam,
    root_length, root_surface, root_diam, root_vol) |>
    dplyr::mutate(
      timepoint  = as.integer(stringr::str_extract(Treatment, "^\\d+")),
      temp_level = as.integer(stringr::str_extract(Treatment, "(?<=T)\\d+")),
      drought    = stringr::str_extract(Treatment, "(CK|DS)$"),
      Replicate  = as.integer(Replicate)) |>
    dplyr::select(-Treatment)
  
  readr::write_csv(phys_raw,
                   here::here("data", "processed", "physiology_raw_tidy.csv"))
  message("✅ Saved raw physiology: ", nrow(phys_raw), " rows.")
  phys_raw
}