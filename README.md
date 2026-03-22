# EOsPerio Manuscript Analysis Repository

This repository contains the data files and scripts used to reproduce the manuscript analyses and figures.

## Repository layout
- `data/`: input data files used by the manuscript scripts
- `scripts/`: active numbered manuscript scripts plus a top-level runner
- `scripts/archive_superseded/`: retired script variants kept for traceability
- `docs/`: scope notes, figure map, data dictionary, and supplementary-table plan

## Preprocessing scope
Species-level preprocessing included decontam at threshold P*=0.1 and an annotation-based review of incompatible taxa. A concise summary is provided in `data/preprocessing_summary.csv`.

## Running the analyses
Run the full manuscript workflow from the repository root with:

```sh
Rscript scripts/00_run_all_manuscript_figures.R
```

The canonical final manuscript pipeline is orchestrated by `scripts/00_run_all_manuscript_figures.R` and runs these active scripts in order:

1. `scripts/01_alpha_diversity_longitudinal_nofilters.R`
2. `scripts/02_beta_diversity_bray_longitudinal.R`
3. `scripts/03_taxonomic_composition_and_differential_abundance_CLR.R`
4. `scripts/04_species_heatmap_descriptive_Normalised.R`
5. `scripts/05_guild_level_analysis_Boxplots.R`

Superseded variants were moved to `scripts/archive_superseded/` and are not part of the active pipeline. Individual active scripts can also be run separately from the repository root. Running the scripts creates local outputs under `results/figures`, `results/tables`, and `results/logs`.

## Final manuscript inputs
The active final pipeline uses these repository data files:

- `data/metadata.csv`
- `data/phylum_abundance.csv`
- `data/genus_abundance.csv`
- `data/species_abundance.csv`
- `data/guild_species_annotations.csv`

No additional raw or unfiltered abundance input tables are required for the final alpha-diversity script.

## Repository scope
The repository includes abundance tables, metadata, annotation tables, and downstream analysis scripts. It does not include raw sequencing files or intermediate preprocessing files.
