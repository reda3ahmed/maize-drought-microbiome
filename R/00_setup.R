# ============================================================================
# 00_setup.R — Project-wide setup: libraries, seed, themes, helper functions
# ----------------------------------------------------------------------------
# Sourced by every downstream script. Never run interactively alone.
# ============================================================================
# ─────────────────────────────────────────────────────────────────────────
# REPRODUCIBILITY NOTE: phyloseq's S4 classes (sample_data, otu_table,
# tax_table) extend data.frame but override methods in ways that break
# dplyr::left_join() and dplyr::select(). Always strip the S4 class with:
#   df <- data.frame(as.data.frame(phyloseq::sample_data(ps)),
#                    check.names = FALSE)
# ─────────────────────────────────────────────────────────────────────────
## ---- Reproducibility --------------------------------------------------------
set.seed(42)
options(
  scipen             = 999,
  stringsAsFactors   = FALSE,
  tibble.name_repair = "minimal"
)

# Conflict handling: dplyr wins, always (quiet = TRUE removes the spam)
conflicted::conflict_prefer("filter",    "dplyr", quiet = TRUE)
conflicted::conflict_prefer("select",    "dplyr", quiet = TRUE)
conflicted::conflict_prefer("rename",    "dplyr", quiet = TRUE)
conflicted::conflict_prefer("summarise", "dplyr", quiet = TRUE)
conflicted::conflict_prefer("mutate",    "dplyr", quiet = TRUE)
conflicted::conflict_prefer("count",    "dplyr", quiet = TRUE)

# NEW: Force base R set operations (prevents Biostrings/generics clashes)
conflicted::conflict_prefer("intersect", "base", quiet = TRUE)
conflicted::conflict_prefer("setdiff",   "base", quiet = TRUE)
conflicted::conflict_prefer("union",     "base", quiet = TRUE)
conflicted::conflict_prefer("setequal",  "base", quiet = TRUE)

## ---- Core libraries ---------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(phyloseq)
  library(qiime2R)
  library(ape)
  library(vegan)
  library(microbiome)
  library(patchwork)
  library(here)
  library(sessioninfo)
})

## ---- Global paths -----------------------------------------------------------
PATHS <- list(
  raw_16S     = here("data", "raw", "16S"),
  raw_ITS     = here("data", "raw", "ITS"),
  raw_meta    = here("data", "raw", "metadata"),
  interim     = here("data", "interim"),
  processed   = here("data", "processed"),
  figures     = here("output", "figures"),
  tables      = here("output", "tables"),
  logs        = here("output", "logs"),
  reports     = here("output", "reports")
)

## ---- Colour palettes (consistent across all figures) ------------------------
PAL <- list(
  # 4 treatments
  stress = c(
    AbsoluteControl = "#7F7F7F",
    OnlyHeat        = "#D62728",
    DroughtOnly     = "#1F77B4",
    Drought_Heat    = "#FF7F0E"
  ),
  # 5 tissues
  tissue = c(
    ear    = "#E6AB02",
    leaf   = "#2CA02C",
    root   = "#8C564B",
    stem   = "#9467BD",
    tassel = "#D6616B"
  ),
  # 2 drought levels
  drought = c(CK = "#1F77B4", DS = "#D62728"),
  # 4 temperatures
  temp = c(`30` = "#4575B4",   # cool blue
           `35` = "#91BFDB",   # pale blue
           `40` = "#FDAE61",   # warm orange
           `45` = "#D73027")   # hot red
)

## ---- ggplot2 theme ----------------------------------------------------------
theme_manuscript <- function(base_size = 11, base_family = "sans") {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
      panel.border     = element_rect(linewidth = 0.5, colour = "black"),
      axis.text        = element_text(colour = "black"),
      axis.title       = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey92", colour = "black"),
      strip.text       = element_text(face = "bold"),
      legend.key       = element_blank(),
      legend.background = element_blank(),
      plot.title       = element_text(face = "bold", size = base_size + 1),
      plot.subtitle    = element_text(colour = "grey30"),
      plot.caption     = element_text(colour = "grey40", size = base_size - 2)
    )
}
theme_set(theme_manuscript())

## ---- Helper functions -------------------------------------------------------
#' Save a figure to output/figures with consistent settings
save_fig <- function(plot, name, width = 7, height = 5, dpi = 320, device = c("pdf", "png")) {
  if (is.null(plot)) {
    message("  ⊘ Skipping ", name, ": plot is NULL")
    return(invisible(NULL))
  }
  if (!inherits(plot, c("ggplot", "gg", "patchwork", "ggarrange", "gtable"))) {
    message("  ⊘ Skipping ", name, ": object has class '", class(plot)[1], "', not a plot")
    return(invisible(NULL))
  }
  device <- match.arg(device, several.ok = TRUE)
  for (ext in device) {
    ggsave(
      filename = file.path(PATHS$figures, paste0(name, ".", ext)),
      plot     = plot, width = width, height = height, dpi = dpi
    )
  }
  invisible(plot)
}

#' Save a table to output/tables as CSV
save_tbl <- function(df, name, row.names = FALSE) {
  readr::write_csv(df, file.path(PATHS$tables, paste0(name, ".csv")), na = "")
  invisible(df)
}

#' Consistent palettes across figures — auto-select by variable name
scale_colour_auto <- function(var_name, ...) {
  switch(var_name,
         temperature_f = ggplot2::scale_colour_manual(values = PAL$temp,     ...),
         tissue        = ggplot2::scale_colour_manual(values = PAL$tissue,   ...),
         drought       = ggplot2::scale_colour_manual(values = PAL$drought,  ...),
         stress        = ggplot2::scale_colour_manual(values = PAL$stress,   ...),
         ggplot2::scale_colour_viridis_d(...)
  )
}

scale_fill_auto <- function(var_name, ...) {
  switch(var_name,
         temperature_f = ggplot2::scale_fill_manual(values = PAL$temp,       ...),
         tissue        = ggplot2::scale_fill_manual(values = PAL$tissue,     ...),
         drought       = ggplot2::scale_fill_manual(values = PAL$drought,    ...),
         stress        = ggplot2::scale_fill_manual(values = PAL$stress,     ...),
         ggplot2::scale_fill_viridis_d(...)
  )
}

#' Log session info to output/logs
log_session <- function(tag = "session") {
  f <- file.path(PATHS$logs, paste0(tag, "_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".txt"))
  writeLines(capture.output(sessionInfo()), f)
  invisible(f)
}

message("✅ 00_setup.R loaded — seed = 42, palettes + theme + helpers ready.")