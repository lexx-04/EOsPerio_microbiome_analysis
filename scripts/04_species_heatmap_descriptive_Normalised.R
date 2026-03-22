#!/usr/bin/env Rscript

# Descriptive species heatmap for the EOsPerio saliva shotgun metagenomics dataset.
# Values are displayed as log10 mean abundance by treatment arm and timepoint.
# The figure is descriptive rather than inferential.
# Species categories are read from the annotation table.
# Workflow summary: convert per-sample abundances to relative abundance, summarize by
# Group x Time, then apply the display transformation used for the heatmap.

suppressPackageStartupMessages({
  library(tidyverse)
  library(cowplot)
})

# ---------------------------
# User-editable parameters
# ---------------------------
# Input files
metadata_file <- "data/metadata.csv"
abundance_file <- "data/species_abundance.csv"
mapping_file  <- "data/guild_species_annotations.csv"

# Output locations
results_root <- "results"
figure_prefix <- file.path(results_root, "figures", "species_guild_heatmap")
table_prefix <- file.path(results_root, "tables", "species_guild_heatmap")
qc_file <- file.path(results_root, "logs", "species_guild_heatmap_qc_summary.txt")
for (dir_path in c(results_root, file.path(results_root, "figures"), file.path(results_root, "tables"), file.path(results_root, "logs"))) {
  if (!dir.exists(dir_path)) dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
}

# Expected metadata columns
meta_sample_col <- "#NAME"
meta_subject_col <- "SubjectID"
meta_group_col <- "Group"
meta_time_col <- "Time"

# Expected metadata values
expected_groups <- c("CSEO", "CHX", "H2O")
expected_times  <- c("baseline", "week2")

# Mapping file column names (edit to match your CSV)
map_species_col       <- "Species"        # will auto-fallback to "#NAME" if present
map_category_col      <- "Category"       # if absent, script will treat mapping as wide
map_relevant_col      <- "Relevant"       # set to "" to ignore
map_plot_category_col <- "PlotCategory"   # optional: set to "" if absent

# Category handling
exclude_categories <- c("Unknown", "Contaminant")
assignment_precedence <- c(
  "Red complex",
  "Periodontal inflammation",
  "Malodorous",
  "Acidogenic",
  "Nitrate reducers",
  "Other commensals"
)
category_order <- c(
  "Red complex",
  "Periodontal inflammation",
  "Malodorous",
  "Acidogenic",
  "Nitrate reducers",
  "Other commensals"
)

# Optional commensal handling (for wide mapping)
include_other_commensals <- TRUE
other_commensals_label   <- "Other commensals"
commensal_col_regex      <- "(?i)commensal"  # only used if such column(s) exist
use_uncategorized_as_commensals <- FALSE    # set TRUE to treat uncategorized rows as commensals

# Species label placement
label_pad_x <- 0.00   # shift from tile center (positive = right)
# Label strip padding (in panel units)
label_panel_pad_bottom <- 0.15  # small gap above heatmap
label_panel_pad_top <- 0.1     # small gap below group strip
label_hjust <- 0      # for rot=90, hjust controls vertical anchoring (0=start)
label_vjust <- 0.5    # for rot=90, vjust controls horizontal centering
label_panel_height_min <- 0.3  # minimum species label panel height
avg_char_width_factor <- 0.55  # avg character width in ems (for height estimate)
label_size <- 2.7
x_label_height_multiplier <- 3.2  # scale species label strip height
x_pad <- 0.00  # extra horizontal padding (tile units)

# Filtering options
plot_all_mapped_species <- TRUE
min_baseline_prevalence <- 0.10   # only used if plot_all_mapped_species == FALSE
min_mean_abundance      <- NA     # only used if plot_all_mapped_species == FALSE

# Analysis parameters
pseudocount <- 1e-5

# Abundance binning for heatmap
abundance_bin_method <- "pretty"  # "pretty" or "fixed" or "quantile"
abundance_fixed_breaks <- c(-Inf, 0, 0.5, 1, 1.5, 2, 2.5, 3, Inf)
abundance_n_bins <- 7

# Plot sizing (inches)
min_plot_width <- 16
max_plot_width <- 22
width_per_species <- 0.18
plot_height <- 7.5

# ---------------------------
# Helper functions
# ---------------------------
require_columns <- function(df, cols, df_name) {
  missing <- setdiff(cols, names(df))
  if (length(missing) > 0) {
    stop(
      sprintf(
        "%s is missing required column(s): %s",
        df_name,
        paste(missing, collapse = ", ")
      ),
      call. = FALSE
    )
  }
}

clean_species_name <- function(x) {
  x %>%
    stringr::str_trim() %>%
    stringr::str_squish()
}

clean_sample_id <- function(x) {
  x %>% stringr::str_trim()
}

parse_relevant_flag <- function(x) {
  if (is.logical(x)) return(dplyr::coalesce(x, FALSE))
  if (is.numeric(x)) return(x > 0)
  x_chr <- tolower(as.character(x))
  out <- x_chr %in% c("yes", "y", "true", "1", "relevant", "plot", "include")
  out[is.na(x_chr)] <- FALSE
  out
}

normalize_category_label <- function(x) {
  x_clean <- tolower(clean_species_name(x))
  dplyr::case_when(
    x_clean %in% c("red complex") ~ "Red complex",
    x_clean %in% c("periodontal inflammation") ~ "Periodontal inflammation",
    x_clean %in% c("malodor", "malodorous", "malodour") ~ "Malodorous",
    x_clean %in% c("caries", "cavities", "acidogenic") ~ "Acidogenic",
    x_clean %in% c("nitrate reducers", "nitrate reducer", "nitrate-reducers") ~ "Nitrate reducers",
    x_clean %in% c("commensal", "commensals", "other commensals") ~ "Other commensals",
    TRUE ~ NA_character_
  )
}

assign_display_category <- function(categories, precedence) {
  categories <- unique(categories[!is.na(categories) & categories != ""])
  if (length(categories) == 0) return(NA_character_)
  for (cat in precedence) {
    if (cat %in% categories) return(cat)
  }
  NA_character_
}

make_unique_labels <- function(x) {
  if (!any(duplicated(x))) return(x)
  make.unique(x, sep = " ")
}

make_abundance_breaks <- function(x, method, fixed_breaks, n_bins) {
  x <- x[is.finite(x)]
  if (length(x) == 0) return(fixed_breaks)
  if (method == "fixed") {
    return(fixed_breaks)
  }
  if (method == "quantile") {
    br <- unique(quantile(x, probs = seq(0, 1, length.out = n_bins + 1), na.rm = TRUE))
  } else {
    br <- unique(pretty(x, n = n_bins))
  }
  if (length(br) < 2) {
    br <- c(min(x, na.rm = TRUE), max(x, na.rm = TRUE))
  }
  br <- sort(br)
  br
}

# ---------------------------
# Load data
# ---------------------------
if (!file.exists(metadata_file)) stop("Metadata file not found: ", metadata_file, call. = FALSE)
if (!file.exists(abundance_file)) stop("Abundance file not found: ", abundance_file, call. = FALSE)
if (!file.exists(mapping_file))  stop("Mapping file not found: ", mapping_file, call. = FALSE)

meta_raw <- readr::read_csv(metadata_file, show_col_types = FALSE)
abun_raw <- readr::read_csv(abundance_file, show_col_types = FALSE)
map_raw  <- readr::read_csv(mapping_file, show_col_types = FALSE, col_types = readr::cols(.default = readr::col_character()))

# ---------------------------
# Validate metadata
# ---------------------------
require_columns(meta_raw, c(meta_sample_col, meta_subject_col, meta_group_col, meta_time_col), "Metadata")

meta <- meta_raw %>%
  rename(
    SampleID = all_of(meta_sample_col),
    SubjectID = all_of(meta_subject_col),
    Group = all_of(meta_group_col),
    Time = all_of(meta_time_col)
  ) %>%
  mutate(
    SampleID = clean_sample_id(SampleID),
    SubjectID = as.character(SubjectID),
    Group = as.character(Group),
    Time = as.character(Time)
  )

# Check expected values
unexpected_groups <- setdiff(unique(meta$Group), expected_groups)
unexpected_times  <- setdiff(unique(meta$Time), expected_times)
if (length(unexpected_groups) > 0) {
  stop("Unexpected Group values in metadata: ", paste(unexpected_groups, collapse = ", "), call. = FALSE)
}
if (length(unexpected_times) > 0) {
  stop("Unexpected Time values in metadata: ", paste(unexpected_times, collapse = ", "), call. = FALSE)
}

meta <- meta %>%
  mutate(
    Group = factor(Group, levels = expected_groups),
    Time = factor(Time, levels = expected_times)
  )

# Warn if a SubjectID appears in multiple treatment arms
multi_group_subjects <- meta %>%
  distinct(SubjectID, Group) %>%
  count(SubjectID) %>%
  filter(n > 1)
if (nrow(multi_group_subjects) > 0) {
  warning("Some SubjectID values appear in multiple groups; check metadata consistency.")
}

# Warn if multiple samples exist per subject/time
dup_time_samples <- meta %>%
  count(SubjectID, Group, Time) %>%
  filter(n > 1)
if (nrow(dup_time_samples) > 0) {
  warning("Multiple samples per SubjectID/Group/Time detected; they will be averaged for group/time means.")
}

# ---------------------------
# Validate abundance table
# ---------------------------
if (ncol(abun_raw) < 2) {
  stop("Abundance table must have species column + sample columns.", call. = FALSE)
}

# First column is species names
abun <- abun_raw
names(abun)[1] <- "Species_raw"

# Clean sample column names
sample_cols <- names(abun)[-1]
clean_sample_cols <- clean_sample_id(sample_cols)
if (any(duplicated(clean_sample_cols))) {
  stop("Duplicate sample IDs after trimming abundance column names.", call. = FALSE)
}
names(abun) <- c("Species_raw", clean_sample_cols)

# Convert abundance columns to numeric (silently introducing NAs if needed)
abun <- abun %>%
  mutate(across(-Species_raw, as.numeric))
na_abun_count <- sum(is.na(abun %>% select(-Species_raw)), na.rm = TRUE)
if (na_abun_count > 0) {
  warning("Abundance table contains NA values after numeric conversion (count = ",
          na_abun_count, "). Check for non-numeric entries.")
}

#### Total Sum Scaling ####
abun_mat <- abun %>% select(-Species_raw) %>% as.matrix()
col_sums <- colSums(abun_mat, na.rm = TRUE)
abun_mat_rel <- sweep(abun_mat, 2, col_sums, "/")
abun <- bind_cols(Species_raw = abun$Species_raw, as_tibble(abun_mat_rel))

# Clean species names and build key
abun <- abun %>%
  mutate(
    Species_display = clean_species_name(Species_raw),
    Species_key = tolower(Species_display)
  )

# Collapse duplicate species (after cleaning)
if (any(duplicated(abun$Species_key))) {
  message("Duplicate species detected after cleaning; collapsing by summing abundances.")
  abun <- abun %>%
    group_by(Species_key) %>%
    summarise(
      Species_display = first(Species_display),
      across(all_of(clean_sample_cols), ~sum(.x, na.rm = TRUE)),
      .groups = "drop"
    )
}

# ---------------------------
# Validate mapping file
# ---------------------------
# Resolve species column (auto-fallback if needed)
if (!(map_species_col %in% names(map_raw))) {
  if ("#NAME" %in% names(map_raw)) {
    message("Mapping file: using '#NAME' as species column.")
    map_species_col <- "#NAME"
  } else {
    stop("Mapping file is missing required species column. Available columns: ",
         paste(names(map_raw), collapse = ", "), call. = FALSE)
  }
}

# If map_category_col is absent, treat mapping as wide (one column per category)
mapping_is_wide <- !(map_category_col %in% names(map_raw))

if (!mapping_is_wide) {
  map <- map_raw %>%
    rename(
      MapSpecies = all_of(map_species_col),
      MapCategory = all_of(map_category_col)
    ) %>%
    mutate(
      MapSpecies = clean_species_name(as.character(MapSpecies)),
      MapCategory = clean_species_name(as.character(MapCategory)),
      Species_key = tolower(MapSpecies)
    )
} else {
  # Wide mapping: each category is a column with membership flags (e.g., Yes/No)
  non_category_cols <- c(map_species_col, "PMID", "PMC", "Notes", "Reference", "Source")
  category_cols <- setdiff(names(map_raw), non_category_cols)
  if (length(category_cols) == 0) {
    stop("Mapping file appears wide but no category columns found.", call. = FALSE)
  }
  message("Mapping file appears wide; treating these columns as categories: ",
          paste(category_cols, collapse = ", "))
  base_map <- map_raw %>%
    rename(MapSpecies = all_of(map_species_col)) %>%
    mutate(
      MapSpecies = clean_species_name(as.character(MapSpecies)),
      Species_key = tolower(MapSpecies)
    )

  long_map <- base_map %>%
    pivot_longer(cols = all_of(category_cols),
                 names_to = "MapCategory",
                 values_to = "Flag") %>%
    mutate(
      MapCategory = clean_species_name(as.character(MapCategory)),
      PlotRelevant = parse_relevant_flag(Flag)
    )

  comm_cols <- category_cols[grepl(commensal_col_regex, category_cols, perl = TRUE)]
  if (include_other_commensals && length(comm_cols) > 0) {
    long_map <- long_map %>%
      mutate(MapCategory = if_else(MapCategory %in% comm_cols,
                                   other_commensals_label,
                                   MapCategory))
  }

  map <- long_map %>%
    filter(PlotRelevant) %>%
    select(MapSpecies, MapCategory, Species_key, PlotRelevant)

  # Optional: add "Other commensals"
  if (include_other_commensals) {
    if (length(comm_cols) > 0) {
      message("Commensal column detected; using '", other_commensals_label, "' label for commensals.")
    } else if (use_uncategorized_as_commensals) {
      flagged_keys <- map %>% distinct(Species_key)
      other_map <- base_map %>%
        filter(!(Species_key %in% flagged_keys$Species_key)) %>%
        mutate(
          MapCategory = other_commensals_label,
          PlotRelevant = TRUE
        ) %>%
        select(MapSpecies, MapCategory, Species_key, PlotRelevant)
      if (nrow(other_map) > 0) {
        message("Added ", nrow(other_map), " species as '", other_commensals_label, "'.")
        map <- bind_rows(map, other_map)
      }
    } else {
      message("No commensal column found; set use_uncategorized_as_commensals = TRUE to add '",
              other_commensals_label, "' from uncategorized rows.")
    }
  }
}

# Relevant column (optional; only for long mapping)
if (!mapping_is_wide) {
  if (!is.null(map_relevant_col) && map_relevant_col != "") {
    if (!(map_relevant_col %in% names(map_raw))) {
      stop("Mapping file missing column: ", map_relevant_col, call. = FALSE)
    }
    map <- map %>%
      mutate(PlotRelevant = parse_relevant_flag(map_raw[[map_relevant_col]]))
  } else {
    map <- map %>% mutate(PlotRelevant = TRUE)
  }

  # PlotCategory column (optional)
  if (!is.null(map_plot_category_col) && map_plot_category_col != "") {
    if (!(map_plot_category_col %in% names(map_raw))) {
      stop("Mapping file missing column: ", map_plot_category_col, call. = FALSE)
    }
    map <- map %>%
      mutate(PlotCategory = clean_species_name(as.character(map_raw[[map_plot_category_col]])))
  } else {
    map <- map %>% mutate(PlotCategory = NA_character_)
  }
} else {
  # Wide mapping already filtered to relevant memberships
  map <- map %>% mutate(PlotCategory = NA_character_)
}

# Filter to relevant entries
map_relevant <- map %>% filter(PlotRelevant)

# Exclude unwanted categories (unless user overrides)
exclude_categories_clean <- tolower(clean_species_name(exclude_categories))
map_relevant <- map_relevant %>%
  filter(!(tolower(MapCategory) %in% exclude_categories_clean)) %>%
  filter(!(dplyr::coalesce(tolower(PlotCategory), "") %in% exclude_categories_clean))

# Normalize category labels to final figure labels
map_relevant <- map_relevant %>%
  mutate(
    MapCategory_norm = normalize_category_label(MapCategory),
    PlotCategory_norm = normalize_category_label(PlotCategory)
  )

# ---------------------------
# Sample ID validation
# ---------------------------
meta_samples <- meta$SampleID
abun_samples <- clean_sample_cols

missing_in_meta <- setdiff(abun_samples, meta_samples)
missing_in_abun <- setdiff(meta_samples, abun_samples)

if (length(missing_in_meta) > 0 || length(missing_in_abun) > 0) {
  msg <- c(
    "Sample ID mismatch between abundance table and metadata.",
    paste0("  In abundance only: ", ifelse(length(missing_in_meta) > 0, paste(head(missing_in_meta, 10), collapse = ", "), "none")),
    paste0("  In metadata only: ", ifelse(length(missing_in_abun) > 0, paste(head(missing_in_abun, 10), collapse = ", "), "none"))
  )
  stop(paste(msg, collapse = "\n"), call. = FALSE)
}

# Reorder abundance columns to match metadata order
meta_order <- meta %>%
  arrange(Group, SubjectID, Time) %>%
  pull(SampleID)

abun <- abun %>% select(Species_key, Species_display, all_of(meta_order))

# ---------------------------
# Keep paired subjects
# ---------------------------
paired_subjects <- meta %>%
  group_by(SubjectID, Group) %>%
  summarise(
    n_baseline = sum(Time == "baseline"),
    n_week2 = sum(Time == "week2"),
    .groups = "drop"
  ) %>%
  filter(n_baseline > 0, n_week2 > 0)

meta_paired <- meta %>%
  semi_join(paired_subjects, by = c("SubjectID", "Group"))

# Report retained subjects per arm
retained_counts <- meta_paired %>%
  distinct(SubjectID, Group) %>%
  count(Group, name = "n_subjects")

message("Retained paired subjects per arm:")
print(retained_counts)

# ---------------------------
# Pivot to long and join metadata
# ---------------------------
abun_long <- abun %>%
  pivot_longer(
    cols = all_of(meta_order),
    names_to = "SampleID",
    values_to = "Abundance"
  ) %>%
  left_join(meta_paired, by = "SampleID")

# Remove samples outside paired set (if any)
abun_long <- abun_long %>%
  filter(!is.na(SubjectID))

# ---------------------------
# Baseline means and prevalence (used for ordering)
# ---------------------------
baseline_stats <- abun_long %>%
  filter(Time == "baseline") %>%
  group_by(Species_key, Species_display) %>%
  summarise(
    BaselineMean = mean(Abundance, na.rm = TRUE),
    BaselinePrev = mean(Abundance > 0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(BaselineLog = log10(BaselineMean + pseudocount))

# ---------------------------
# Mean abundance by Group x Time (paired subjects only)
# ---------------------------
group_time_means <- abun_long %>%
  group_by(Species_key, Species_display, Group, Time) %>%
  summarise(
    MeanAbundance = mean(Abundance, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(LogMean = log10(MeanAbundance + pseudocount))

# ---------------------------
# Merge mapping and apply category rules
# ---------------------------
# Species present in abundance
abun_species_keys <- unique(abun$Species_key)

# Species present in mapping
map_species_keys <- unique(map_relevant$Species_key)

# Count exclusions
excluded_by_category <- map %>%
  filter(PlotRelevant) %>%
  filter(
    tolower(MapCategory) %in% exclude_categories_clean |
      dplyr::coalesce(tolower(PlotCategory), "") %in% exclude_categories_clean
  ) %>%
  distinct(Species_key) %>%
  nrow()

unmapped_count <- length(setdiff(abun_species_keys, map_species_keys))
mapped_absent_count <- length(setdiff(map_species_keys, abun_species_keys))

# Assign display category using explicit precedence
map_categories <- map_relevant %>%
  group_by(Species_key) %>%
  summarise(
    Species_name = first(MapSpecies),
    AllCategories = list(unique(na.omit(c(MapCategory_norm, PlotCategory_norm)))),
    n_categories = length(unique(na.omit(c(MapCategory_norm, PlotCategory_norm)))),
    DisplayCategory = assign_display_category(unique(na.omit(c(MapCategory_norm, PlotCategory_norm))),
                                             assignment_precedence),
    .groups = "drop"
  )

# Drop species without a display category
map_categories <- map_categories %>% filter(!is.na(DisplayCategory))

# QC: multi-category membership and assignment summary
multi_membership <- map_categories %>% filter(n_categories > 1)
message("Species with multiple category memberships: ", nrow(multi_membership))
if (nrow(multi_membership) > 0) {
  qc_multi <- multi_membership %>%
    transmute(
      Species = Species_name,
      MatchedCategories = map_chr(AllCategories, ~paste(.x, collapse = "; ")),
      DisplayCategory = DisplayCategory
    )
  print(qc_multi)
}
message("Assigned species per final category:")
print(map_categories %>% count(DisplayCategory, name = "n_species"))

# Build species-level table
species_table <- baseline_stats %>%
  inner_join(map_categories, by = "Species_key")

# Stop if nothing remains
if (nrow(species_table) == 0) {
  stop("No species remain after mapping/relevance/category filtering. Check mapping file and filters.", call. = FALSE)
}

# Optional filtering for rare taxa
if (!plot_all_mapped_species) {
  if (!is.na(min_baseline_prevalence)) {
    species_table <- species_table %>%
      filter(BaselinePrev >= min_baseline_prevalence)
  }
  if (!is.na(min_mean_abundance)) {
    species_table <- species_table %>%
      filter(BaselineMean >= min_mean_abundance)
  }
}

if (nrow(species_table) == 0) {
  stop("No species remain after applying prevalence/abundance filters.", call. = FALSE)
}

# Category ordering
if (length(category_order) == 0) {
  category_order <- species_table %>%
    distinct(DisplayCategory) %>%
    pull(DisplayCategory)
} else {
  # Keep only categories present and append any unspecified ones
  present_categories <- species_table %>% distinct(DisplayCategory) %>% pull(DisplayCategory)
  missing_in_data <- setdiff(category_order, present_categories)
  if (length(missing_in_data) > 0) {
    warning("Some categories in category_order are not present in data: ",
            paste(missing_in_data, collapse = ", "))
  }
  category_order <- c(intersect(category_order, present_categories),
                      setdiff(present_categories, category_order))
}

species_table <- species_table %>%
  mutate(DisplayCategory = factor(DisplayCategory, levels = category_order))

# Species ordering within category
species_table <- species_table %>%
  arrange(DisplayCategory, desc(BaselineMean), Species_display) %>%
  mutate(
    Species_label = make_unique_labels(Species_display),
    Species_factor = factor(Species_label, levels = unique(Species_label)),
    Species_index = row_number()
  )

 # (label panel height computed later, after row_map/all_rows)

# Common x-limits for all panels (adds padding at both ends)
x_min <- 0.5 - x_pad
x_max <- nrow(species_table) + 0.5 + x_pad

# Report category counts
message("\nCategory summary (species plotted):")
print(species_table %>% count(DisplayCategory, name = "n_species"))

# Short mapping/exclusion table
message("\nMapping summary:")
print(tibble(
  Metric = c(
    "Mapped species (relevant, not excluded)",
    "Excluded as Unknown/Contaminant",
    "Unmapped (in abundance only)",
    "Mapped but absent in abundance"
  ),
  Count = c(
    n_distinct(species_table$Species_key),
    excluded_by_category,
    unmapped_count,
    mapped_absent_count
  )
))

# ---------------------------
# Build plotting data frames
# ---------------------------
# Mean abundance by Group x Time (six rows)
row_map <- tribble(
  ~Group, ~Time, ~RowLabel,
  "H2O",  "baseline", "H2O baseline",
  "H2O",  "week2",    "H2O week2",
  "CSEO", "baseline", "CSEO baseline",
  "CSEO", "week2",    "CSEO week2",
  "CHX",  "baseline", "CHX baseline",
  "CHX",  "week2",    "CHX week2"
)

plot_data <- group_time_means %>%
  inner_join(species_table %>% select(Species_key, Species_label, Species_factor, DisplayCategory, Species_index),
             by = "Species_key") %>%
  left_join(row_map, by = c("Group", "Time")) %>%
  mutate(
    ValueType = "mean_abundance",
    ValueNumeric = LogMean
  ) %>%
  filter(!is.na(RowLabel))

# Ensure all species appear in all rows (even if missing)
all_rows <- row_map %>% distinct(RowLabel) %>% pull()
plot_data <- expand_grid(
  species_table %>% select(Species_key, Species_label, Species_factor, DisplayCategory, Species_index),
  RowLabel = all_rows
) %>%
  left_join(plot_data %>% select(Species_key, RowLabel, ValueNumeric),
            by = c("Species_key", "RowLabel")) %>%
  mutate(ValueType = "mean_abundance")

# Panel height scaling for layout (now that all_rows is defined)
n_heatmap_rows <- length(all_rows)
max_label_chars <- max(nchar(species_table$Species_label))
# Estimate label height in inches based on font size and avg character width
label_text_height_in <- (max_label_chars * label_size * avg_char_width_factor) / 72
# Solve for panel height in tile-units given total plot height and other panels
base_units <- 1 + n_heatmap_rows
ratio <- label_text_height_in / plot_height
if (ratio >= 0.9) {
  warning("Label text height is too large relative to plot height; consider reducing label_size.")
  ratio <- 0.9
}
label_panel_height_eff <- max(
  label_panel_height_min,
  (ratio * base_units + label_panel_pad_bottom + label_panel_pad_top) / (1 - ratio)
)
label_panel_height_eff <- label_panel_height_eff * x_label_height_multiplier
label_y_frac_eff <- label_panel_pad_bottom / label_panel_height_eff
panel_heights <- c(1, label_panel_height_eff, n_heatmap_rows)
message("Species label panel height: ", round(label_panel_height_eff, 2),
        " (max label length = ", max_label_chars, ")")

# Build abundance bins
abundance_breaks <- make_abundance_breaks(
  plot_data$ValueNumeric,
  method = abundance_bin_method,
  fixed_breaks = abundance_fixed_breaks,
  n_bins = abundance_n_bins
)

if (length(abundance_breaks) < 2) {
  stop("Unable to compute abundance bin breaks; check abundance values.", call. = FALSE)
}

message("Abundance bin breaks (log10): ", paste(format(abundance_breaks, digits = 3), collapse = ", "))

plot_data <- plot_data %>%
  mutate(
    RowLabel = factor(RowLabel, levels = all_rows),
    ValueBin = cut(ValueNumeric, breaks = abundance_breaks, include.lowest = TRUE, right = FALSE)
  )

abundance_levels <- levels(plot_data$ValueBin)

# ---------------------------
# Plot aesthetics
# ---------------------------
# Abundance palette (light to dark)
abundance_colors <- setNames(
  grDevices::hcl.colors(length(abundance_levels), "YlOrBr"),
  abundance_levels
)

# Category colors
category_levels <- levels(species_table$DisplayCategory)
category_palette_base <- c(
  "Red complex" = "#F3A0A8",
  "Periodontal inflammation" = "#FFC5D0",
  "Malodorous" = "#E4CBF9",
  "Acidogenic" = "#E2D4A8",
  "Nitrate reducers" = "#A4DDEF",
  "Other commensals" = "#A8E1BF"
)
category_palette <- category_palette_base[category_levels]

# ---------------------------
# Category header bands
# ---------------------------
# Build per-species index for boundary calculations
category_blocks <- species_table %>%
  group_by(DisplayCategory) %>%
  summarise(
    xmin = min(Species_index) - 0.5,
    xmax = max(Species_index) + 0.5,
    xcenter = (min(Species_index) + max(Species_index)) / 2,
    .groups = "drop"
  )

boundary_lines <- category_blocks
if (nrow(category_blocks) > 1) {
  boundary_lines <- category_blocks %>%
    slice_head(n = nrow(category_blocks) - 1) %>%
    mutate(xintercept = xmax)
} else {
  boundary_lines <- boundary_lines %>% mutate(xintercept = xmax)
}

common_margin <- margin(t = 2, r = 8, b = 2, l = 8)

header_plot <- ggplot(category_blocks) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = 0, ymax = 1, fill = DisplayCategory), color = "white") +
  geom_text(aes(x = xcenter, y = 0.5, label = DisplayCategory), size = 3.2) +
  scale_fill_manual(values = category_palette) +
  scale_x_continuous(limits = c(x_min, x_max), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme_void() +
  theme(
    legend.position = "none",
    plot.margin = common_margin
  )

# ---------------------------
# Species label row (colored by category)
# ---------------------------
species_label_plot <- ggplot(species_table,
                             aes(x = Species_index, y = 1, fill = DisplayCategory)) +
  geom_tile(
    aes(y = label_panel_height_eff / 2),
    color = "white", linewidth = 0.2, width = 1, height = label_panel_height_eff
  ) +
  geom_text(
    aes(x = Species_index + label_pad_x, y = label_panel_height_eff * label_y_frac_eff, label = Species_label),
    angle = 90, size = label_size, vjust = label_vjust, hjust = label_hjust, color = "black"
  ) +
  scale_fill_manual(values = category_palette) +
  scale_x_continuous(limits = c(x_min, x_max), expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, label_panel_height_eff), expand = c(0, 0)) +
  coord_cartesian(clip = "on") +
  theme_void() +
  theme(legend.position = "none",
        plot.margin = common_margin)

if (nrow(boundary_lines) > 0) {
  species_label_plot <- species_label_plot +
    geom_vline(data = boundary_lines, aes(xintercept = xintercept),
               color = "white", linewidth = 1.2)
}

# ---------------------------
# Mean abundance heatmap rows
# ---------------------------
plot_abundance <- ggplot(plot_data,
                         aes(x = Species_index, y = RowLabel, fill = ValueBin)) +
  geom_tile(color = "white", linewidth = 0.2, width = 1, height = 1) +
  scale_fill_manual(values = abundance_colors, drop = FALSE) +
  scale_x_continuous(limits = c(x_min, x_max), expand = c(0, 0)) +
  scale_y_discrete(limits = rev(all_rows)) +
  theme_minimal(base_size = 11) +
  theme(
    axis.title = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(hjust = 1),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    legend.position = "top",
    plot.margin = common_margin
  )

if (nrow(boundary_lines) > 0) {
  plot_abundance <- plot_abundance +
    geom_vline(data = boundary_lines, aes(xintercept = xintercept),
               color = "white", linewidth = 1.2)
}

# ---------------------------
# Legend
# ---------------------------
legend_abundance <- cowplot::get_legend(plot_abundance +
  guides(fill = guide_legend(title = "Log10 mean abundance (group x time)")) +
  theme(legend.position = "top"))

# Remove legends from main plot
plot_abundance <- plot_abundance + theme(legend.position = "none")

# ---------------------------
# Combine figure
# ---------------------------
aligned_panels <- cowplot::align_plots(
  header_plot,
  species_label_plot,
  plot_abundance,
  align = "v",
  axis = "lr"
)

panel_stack <- cowplot::plot_grid(
  plotlist = aligned_panels,
  ncol = 1,
  rel_heights = panel_heights
)

combined_plot <- cowplot::plot_grid(
  legend_abundance,
  panel_stack,
  ncol = 1,
  rel_heights = c(0.12, 0.88)
)

# ---------------------------
# Save outputs
# ---------------------------
# Determine width based on species count
n_species <- nrow(species_table)
plot_width <- max(min_plot_width, min(max_plot_width, n_species * width_per_species))

pdf_file <- paste0(figure_prefix, ".pdf")
png_file <- paste0(figure_prefix, ".png")

cowplot::save_plot(pdf_file, combined_plot, base_width = plot_width, base_height = plot_height)
cowplot::save_plot(png_file, combined_plot, base_width = plot_width, base_height = plot_height, dpi = 300)

# Plot matrix CSV
plot_matrix <- bind_rows(
  plot_data %>%
    select(Species_label, DisplayCategory, RowLabel, ValueType, ValueNumeric, ValueBin)
)

readr::write_csv(plot_matrix, paste0(table_prefix, "_plot_matrix.csv"))

# Species-category assignment CSV
species_assignment <- species_table %>%
  select(Species_label, Species_key, DisplayCategory, BaselineMean, BaselineLog, BaselinePrev)

readr::write_csv(species_assignment, paste0(table_prefix, "_species_category_assignment.csv"))

# QC summary text
qc_summary <- c(
  "Species guild heatmap QC summary",
  paste0("Date: ", Sys.Date()),
  paste0("Paired subjects retained: ", sum(retained_counts$n_subjects)),
  paste0("Species plotted: ", n_species),
  paste0("Excluded categories: ", paste(exclude_categories, collapse = ", ")),
  "",
  "Subjects per arm:",
  paste0("  ", retained_counts$Group, ": ", retained_counts$n_subjects)
)

writeLines(qc_summary, con = qc_file)

message("\nDone. Outputs saved under: ", results_root)

# ---------------------------
# Optional inferential testing (not used in figure)
# ---------------------------
# If you want paired Wilcoxon tests per arm (BH-adjusted), you can
# reshape abun_long to baseline/week2 per SubjectID and test
# log10(abundance + pseudocount) within each Group.
# Export separately and do not affect the figure.
