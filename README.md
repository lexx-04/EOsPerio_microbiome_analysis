# EOsPerio Manuscript Analysis Repository

This repository contains the data files and scripts used to reproduce the manuscript analyses and figures.

## Repository layout
- `data/`: input data files used by the manuscript scripts
- `scripts/`: numbered analysis scripts plus a top-level runner
- `results/`: generated figures, tables, and logs
- `docs/`: scope notes, figure map, data dictionary, and supplementary-table plan

## Preprocessing scope
Species-level preprocessing included decontam at threshold P*=0.1 and an annotation-based review of incompatible taxa. A concise summary is provided in `data/preprocessing_summary.csv`.

## Running the analyses
Run the full manuscript workflow from the repository root with:

```sh
Rscript scripts/00_run_all_manuscript_figures.R
```

Individual scripts can also be run separately from the repository root. Generated outputs are written to `results/figures`, `results/tables`, and `results/logs`.

## Repository scope
The repository includes abundance tables, metadata, annotation tables, and downstream analysis scripts. It does not include raw sequencing files or intermediate preprocessing files.
