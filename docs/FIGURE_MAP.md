# Figure Map

| Script | Analysis area | Primary outputs |
| --- | --- | --- |
| `scripts/00_run_all_manuscript_figures.R` | Canonical manuscript runner | Executes the active final manuscript scripts in publication order |
| `scripts/01_alpha_diversity_longitudinal_nofilters.R` | Longitudinal alpha diversity | Main and supplementary alpha-diversity figures plus model summaries |
| `scripts/02_beta_diversity_bray_longitudinal.R` | Longitudinal Bray-Curtis beta diversity | Change-magnitude and PCoA figures plus PERMANOVA and QC tables |
| `scripts/03_taxonomic_composition_and_differential_abundance_CLR.R` | Taxonomic composition and CLR-based differential abundance | Composition panels, CLR differential-abundance figures, and rank-level result tables |
| `scripts/04_species_heatmap_descriptive_Normalised.R` | Descriptive species heatmap | Descriptive heatmap across microbial guilds, plotting matrix, and category assignment table |
| `scripts/05_guild_level_analysis_Boxplots.R` | Guild-level longitudinal analysis | Guild abundance figure, guild membership table, and longitudinal model outputs |

Superseded script variants are archived under `scripts/archive_superseded/`. Generated files are written to `results/figures`, `results/tables`, and `results/logs`.
