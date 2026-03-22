# Repository Scope

This repository contains the study metadata, abundance tables, guild annotations, and analysis scripts used for the manuscript.

Included:
- Downstream statistical analysis scripts used for manuscript figures and tables
- The active final manuscript pipeline:
  `scripts/00_run_all_manuscript_figures.R`,
  `scripts/01_alpha_diversity_longitudinal_nofilters.R`,
  `scripts/02_beta_diversity_bray_longitudinal.R`,
  `scripts/03_taxonomic_composition_and_differential_abundance_CLR.R`,
  `scripts/04_species_heatmap_descriptive_Normalised.R`,
  `scripts/05_guild_level_analysis_Boxplots.R`
- Archived superseded script variants in `scripts/archive_superseded/`
- Input data tables required by those scripts
- Final active input tables:
  `data/metadata.csv`,
  `data/phylum_abundance.csv`,
  `data/genus_abundance.csv`,
  `data/species_abundance.csv`,
  `data/guild_species_annotations.csv`
- A concise preprocessing summary in `data/preprocessing_summary.csv`

Excluded:
- Raw sequencing files and end-to-end preprocessing from FASTQ
- Intermediate preprocessing files used during dataset preparation
- Any claim that contamination-handling steps can be rerun from this repository alone
