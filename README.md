# Maize Microbiome — Drought × Heat Stress Across Five Tissues

**Design:** 384 BioSamples, 5 tissues (ear, leaf, root, stem, tassel),
2 drought levels (CK, DS), 4 temperatures (30, 35, 40, 45 °C), 4 replicates.
0d = baseline; 3d = 2 × 4 factorial.

**Data:** 16S rRNA V3–V4 (SILVA 138.2) and ITS1F/ITS2 (UNITE 9.0), DADA2 ASVs.

**Reproducibility:**
- Renv-locked package versions (`renv::restore()` to reproduce)
- Random seed: 42
- Pipeline orchestrated with `targets`
- Literate reports in Quarto

**Run order:** see `_targets.R`.

**Contact:** Reda Ahmed

## Scope of this repository

This repository contains the analysis code only: the `targets` pipeline definition
(`_targets.R`), the R scripts called by that pipeline, the `renv` lockfile, and
documentation. It intentionally does **not** contain raw sequencing reads, sample
metadata tables, physiological measurements, ASV tables, intermediate `targets`
objects, or generated figures/tables.

The live pipeline is the sole authority. Only R scripts listed in `tar_source()`
calls inside `_targets.R` are active. Other scripts kept locally for reference are
not part of the reproducible analysis and are excluded from this repository.

## Data availability

Raw sequencing reads were submitted to the NCBI Sequence Read Archive under
BioProject **PRJNA1574137** (submission SUB16684404; 384 BioSamples, paired 16S
rRNA and ITS libraries). The reads are scheduled for release with the associated
publication. Processed non-sequence datasets are available on reasonable request
and will be deposited in a restricted Zenodo record before publication.

## Requirements

- R 4.5.2 (or a compatible recent R version)
- `renv` for package restoration
- `targets` for pipeline execution

Restore the exact package environment with:

```r
renv::restore()
```

## Running the analysis

Open `maize_microbiome.Rproj`, restore the environment, then inspect `_targets.R`.
The full pipeline can be executed with:

```r
targets::tar_make()
```

The complete run is computationally expensive (iCAMP sensitivity analyses,
SpiEC/Easi networks, cross-kingdom networks). Individual scripts can also be run
standalone from saved `targets` objects when only specific outputs are needed.

## Citation

See `CITATION.cff`. Once the manuscript DOI is assigned, add it to `CITATION.cff`
and `.zenodo.json` before publishing the Zenodo release.

## Licence

MIT. See `LICENSE`.