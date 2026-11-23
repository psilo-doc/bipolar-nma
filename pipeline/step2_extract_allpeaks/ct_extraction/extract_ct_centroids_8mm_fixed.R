#!/usr/bin/env Rscript

# ============================================================================
# DK Atlas Centroid Extraction & 8mm Sphere Creation (FIXED)
# ============================================================================
# Purpose: Extract centroids from DK atlas regions and create 8mm spheres
#          FIXED: Uses voxel coordinates directly without MNI conversion
#
# Date: January 2026
# ============================================================================

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
})

`%R%` <- function(x, n) strrep(x, n)

# ============================================================================
# CONFIGURATION
# ============================================================================

SPHERE_SIZE <- 8  # mm

BASE_DIR <- Sys.getenv("PROJECT_ROOT")  # root of the project tree; set before running

# Input files - USE THE SAME FILE for atlas and template to ensure alignment
ATLAS_FILE <- file.path(BASE_DIR, "00_raw_data/atlases/aparcinMNI152.nii.gz")
HO_ATLAS_FILE <- "/usr/local/fsl/data/atlases/HarvardOxford/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz"
DATA_CSV <- file.path(BASE_DIR, "00_raw_data/literature/ct_studies/data.csv")

# Output directory
OUTPUT_DIR <- file.path(BASE_DIR, sprintf("02_peak_outputs/ct_studies/centroid_%dmm_spheres", SPHERE_SIZE))
SCRIPT_DIR <- file.path(BASE_DIR, "01_scripts/extract_ct_peaks")

# Use the ATLAS FILE as template to ensure coordinates align
MNI_TEMPLATE <- ATLAS_FILE

# Create directories
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SCRIPT_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(OUTPUT_DIR, "documentation"), recursive = TRUE, showWarnings = FALSE)

# ============================================================================
# STEP 1: Extract DK Atlas Label Information
# ============================================================================

cat("=" %R% 70, "\n")
cat(sprintf("STEP 1: Extracting DK Atlas Labels (using %dmm spheres)\n", SPHERE_SIZE))
cat("=" %R% 70, "\n\n")

atlas_labels <- c(
  1:10,       # Subcortical
  1001:1035,  # Left cortical
  2001:2035   # Right cortical
)
cat(sprintf("Found %d atlas labels (range: %d to %d)\n",
            length(atlas_labels), min(atlas_labels), max(atlas_labels)))

# ============================================================================
# STEP 2: Create Centroid Extraction Function
# ============================================================================

cat("\n")
cat("=" %R% 70, "\n")
cat("STEP 2: Setting up centroid extraction\n")
cat("=" %R% 70, "\n\n")

extract_region_centroid <- function(atlas_file, label_value) {
  temp_dir <- tempdir()
  temp_mask <- file.path(temp_dir, sprintf("label_%d_mask.nii.gz", label_value))

  cmd_extract <- sprintf(
    "fslmaths %s -thr %d -uthr %d -bin %s",
    shQuote(atlas_file),
    label_value,
    label_value,
    shQuote(temp_mask)
  )

  system(cmd_extract, ignore.stdout = TRUE, ignore.stderr = TRUE)

  # Get center of gravity in VOXEL coordinates
  cmd_cog <- sprintf("fslstats %s -C", shQuote(temp_mask))
  cog_result <- system(cmd_cog, intern = TRUE)

  if (length(cog_result) == 0 || cog_result == "" || grepl("^\\s*$", cog_result)) {
    unlink(temp_mask)
    return(NULL)
  }

  coords <- as.numeric(strsplit(trimws(cog_result), "\\s+")[[1]])

  if (length(coords) != 3 || any(is.na(coords))) {
    unlink(temp_mask)
    return(NULL)
  }

  # Use voxel coordinates directly - no MNI conversion needed
  vox_x <- round(coords[1])
  vox_y <- round(coords[2])
  vox_z <- round(coords[3])

  unlink(temp_mask)

  return(data.frame(
    label = label_value,
    vox_x = vox_x,
    vox_y = vox_y,
    vox_z = vox_z
  ))
}

# ============================================================================
# STEP 3: Extract All Centroids
# ============================================================================

cat("\n")
cat("=" %R% 70, "\n")
cat("STEP 3: Extracting centroids for all labels\n")
cat("=" %R% 70, "\n\n")

cat("This may take a few minutes...\n\n")

all_centroids <- list()

pb <- txtProgressBar(min = 0, max = length(atlas_labels), style = 3)

for (i in seq_along(atlas_labels)) {
  label <- atlas_labels[i]

  centroid <- extract_region_centroid(ATLAS_FILE, label)

  if (!is.null(centroid)) {
    all_centroids[[length(all_centroids) + 1]] <- centroid
  }

  setTxtProgressBar(pb, i)
}

close(pb)

centroids_df <- bind_rows(all_centroids)

cat(sprintf("\n✓ Successfully extracted %d centroids\n", nrow(centroids_df)))

centroid_file <- file.path(OUTPUT_DIR, "documentation/dk_atlas_centroids.csv")
write_csv(centroids_df, centroid_file)
cat(sprintf("✓ Saved centroid lookup table: %s\n", centroid_file))

# ============================================================================
# STEP 3b: Extract Thalamus Centroids from Harvard-Oxford Atlas
# ============================================================================

cat("\n")
cat("=" %R% 70, "\n")
cat("STEP 3b: Extracting thalamus centroids from Harvard-Oxford atlas\n")
cat("=" %R% 70, "\n\n")

# Harvard-Oxford subcortical maxprob-thr25: Left Thalamus = 4, Right Thalamus = 15
ho_thal_labels <- c(4, 15)
ho_thal_names <- c("left_thalamus", "right_thalamus")
ho_internal_labels <- c(11, 12)  # Internal labels to avoid collision with DK labels 1-10

thal_centroids <- list()
for (k in seq_along(ho_thal_labels)) {
  centroid <- extract_region_centroid(HO_ATLAS_FILE, ho_thal_labels[k])
  if (!is.null(centroid)) {
    centroid$label <- ho_internal_labels[k]
    thal_centroids[[k]] <- centroid
    cat(sprintf("✓ %s: voxel (%d, %d, %d)\n",
                ho_thal_names[k], centroid$vox_x, centroid$vox_y, centroid$vox_z))
  } else {
    warning(sprintf("⚠️  Could not extract centroid for %s", ho_thal_names[k]))
  }
}

if (length(thal_centroids) > 0) {
  thal_df <- bind_rows(thal_centroids)
  centroids_df <- bind_rows(centroids_df, thal_df)
  cat(sprintf("\n✓ Added %d thalamus centroids to lookup table\n", nrow(thal_df)))
} else {
  warning("⚠️  No thalamus centroids extracted - check Harvard-Oxford atlas path")
}

# ============================================================================
# STEP 4: Create Region Name Mapping
# ============================================================================

cat("\n")
cat("=" %R% 70, "\n")
cat("STEP 4: Creating region name mapping\n")
cat("=" %R% 70, "\n\n")

dk_label_names <- c(
  "1" = "left_accumbens_area",
  "2" = "left_amygdala",
  "3" = "left_caudate",
  "4" = "left_hippocampus",
  "5" = "left_putamen",
  "6" = "right_accumbens_area",
  "7" = "right_amygdala",
  "8" = "right_caudate",
  "9" = "right_hippocampus",
  "10" = "right_putamen",
  "11" = "left_thalamus",
  "12" = "right_thalamus",
  "1001" = "left_bankssts",
  "1002" = "left_caudal_anterior_cingulate",
  "1003" = "left_caudal_middle_frontal",
  "1005" = "left_cuneus",
  "1006" = "left_entorhinal",
  "1007" = "left_fusiform",
  "1008" = "left_inferior_parietal",
  "1009" = "left_inferior_temporal",
  "1010" = "left_isthmus_cingulate",
  "1011" = "left_lateral_occipital",
  "1012" = "left_lateral_orbitofrontal",
  "1013" = "left_lingual",
  "1014" = "left_medial_orbitofrontal",
  "1015" = "left_middle_temporal",
  "1016" = "left_parahippocampal",
  "1017" = "left_paracentral",
  "1018" = "left_pars_opercularis",
  "1019" = "left_pars_orbitalis",
  "1020" = "left_pars_triangularis",
  "1021" = "left_pericalcarine",
  "1022" = "left_postcentral",
  "1023" = "left_posterior_cingulate",
  "1024" = "left_precentral",
  "1025" = "left_precuneus",
  "1026" = "left_rostral_anterior_cingulate",
  "1027" = "left_rostral_middle_frontal",
  "1028" = "left_superior_frontal",
  "1029" = "left_superior_parietal",
  "1030" = "left_superior_temporal",
  "1031" = "left_supramarginal",
  "1032" = "left_frontal_pole",
  "1033" = "left_temporal_pole",
  "1034" = "left_transverse_temporal",
  "1035" = "left_insula",
  "2001" = "right_bankssts",
  "2002" = "right_caudal_anterior_cingulate",
  "2003" = "right_caudal_middle_frontal",
  "2005" = "right_cuneus",
  "2006" = "right_entorhinal",
  "2007" = "right_fusiform",
  "2008" = "right_inferior_parietal",
  "2009" = "right_inferior_temporal",
  "2010" = "right_isthmus_cingulate",
  "2011" = "right_lateral_occipital",
  "2012" = "right_lateral_orbitofrontal",
  "2013" = "right_lingual",
  "2014" = "right_medial_orbitofrontal",
  "2015" = "right_middle_temporal",
  "2016" = "right_parahippocampal",
  "2017" = "right_paracentral",
  "2018" = "right_pars_opercularis",
  "2019" = "right_pars_orbitalis",
  "2020" = "right_pars_triangularis",
  "2021" = "right_pericalcarine",
  "2022" = "right_postcentral",
  "2023" = "right_posterior_cingulate",
  "2024" = "right_precentral",
  "2025" = "right_precuneus",
  "2026" = "right_rostral_anterior_cingulate",
  "2027" = "right_rostral_middle_frontal",
  "2028" = "right_superior_frontal",
  "2029" = "right_superior_parietal",
  "2030" = "right_superior_temporal",
  "2031" = "right_supramarginal",
  "2032" = "right_frontal_pole",
  "2033" = "right_temporal_pole",
  "2034" = "right_transverse_temporal",
  "2035" = "right_insula"
)

centroids_df <- centroids_df %>%
  mutate(
    region_name = dk_label_names[as.character(label)],
    region_name = ifelse(is.na(region_name), paste0("unknown_", label), region_name)
  ) %>%
  select(label, region_name, everything())

write_csv(centroids_df, centroid_file)
cat(sprintf("✓ Updated centroid lookup table with region names\n"))

# ============================================================================
# STEP 5: Process Studies and Create Spheres
# ============================================================================

cat("\n")
cat("=" %R% 70, "\n")
cat(sprintf("STEP 5: Processing studies and creating %dmm spheres\n", SPHERE_SIZE))
cat("=" %R% 70, "\n\n")

study_data <- read_csv(DATA_CSV, show_col_types = FALSE)

cat(sprintf("Processing %d studies...\n\n", nrow(study_data)))

normalize_region <- function(region) {
  region <- tolower(region)
  region <- trimws(region)
  region <- gsub("^l_", "left_", region)
  region <- gsub("^r_", "right_", region)
  region <- gsub("frontalpole", "frontal pole", region)
  region <- gsub("bankststs", "bankssts", region)
  region <- gsub("banksts", "bankssts", region)
  region <- gsub("accumbens_area", "accumbens area", region)
  region <- gsub("thalamus_proper", "thalamus", region)
  region <- gsub("_", " ", region)
  return(region)
}

match_region_to_label <- function(normalized_region, centroids_lookup) {
  exact_match <- centroids_lookup %>%
    filter(tolower(gsub("_", " ", region_name)) == normalized_region)

  if (nrow(exact_match) > 0) {
    return(exact_match$label[1])
  }

  partial_match <- centroids_lookup %>%
    filter(grepl(normalized_region, tolower(gsub("_", " ", region_name)), fixed = TRUE))

  if (nrow(partial_match) > 0) {
    return(partial_match$label[1])
  }

  return(NA)
}

study_summaries <- list()

for (i in seq_len(nrow(study_data))) {
  study_name <- study_data$study_name[i]
  regions_raw <- strsplit(study_data$regions[i], ",\\s*")[[1]]

  cat(sprintf("Processing: %s\n", study_name))

  study_dir <- file.path(OUTPUT_DIR, study_name)
  dir.create(study_dir, recursive = TRUE, showWarnings = FALSE)

  regions_normalized <- sapply(regions_raw, normalize_region)

  matched_centroids <- list()
  unmatched_regions <- character()

  for (region in regions_normalized) {
    if (is.na(region) || region == "") next

    label <- match_region_to_label(region, centroids_df)

    if (!is.na(label)) {
      centroid_info <- centroids_df %>% filter(label == !!label)
      matched_centroids[[length(matched_centroids) + 1]] <- centroid_info
    } else {
      unmatched_regions <- c(unmatched_regions, region)
      warning(sprintf("  ⚠️  No match found for: '%s'", region))
    }
  }

  if (length(matched_centroids) == 0) {
    warning(sprintf("  ⚠️  No centroids matched for study: %s", study_name))
    next
  }

  study_centroids <- bind_rows(matched_centroids)

  study_centroid_file <- file.path(study_dir, "centroids.csv")
  write_csv(study_centroids, study_centroid_file)

  cat(sprintf("  ✓ Matched %d regions\n", nrow(study_centroids)))

  all_peaks_file <- file.path(study_dir, "all_peaks.nii.gz")

  # Initialize with atlas file (same geometry)
  system(sprintf(
    "fslmaths %s -mul 0 %s -odt float",
    shQuote(ATLAS_FILE),
    shQuote(all_peaks_file)
  ), ignore.stdout = TRUE)

  for (j in seq_len(nrow(study_centroids))) {
    centroid <- study_centroids[j, ]

    # Use voxel coordinates directly - no conversion needed
    xv <- centroid$vox_x
    yv <- centroid$vox_y
    zv <- centroid$vox_z

    peak_file <- file.path(study_dir, sprintf("peak_%d.nii.gz", j))
    system(sprintf(
      "fslmaths %s -mul 0 -add 1 -roi %d 1 %d 1 %d 1 0 1 %s -odt float",
      shQuote(ATLAS_FILE),
      xv, yv, zv,
      shQuote(peak_file)
    ), ignore.stdout = TRUE)

    # Create sphere
    sphere_file <- file.path(study_dir, sprintf("peak_%d_sphere.nii.gz", j))
    system(sprintf(
      "fslmaths %s -kernel sphere %d -dilD %s -odt float",
      shQuote(peak_file),
      SPHERE_SIZE,
      shQuote(sphere_file)
    ), ignore.stdout = TRUE)

    # Binarize
    sphere_bin_file <- file.path(study_dir, sprintf("peak_%d_sphere_bin.nii.gz", j))
    system(sprintf(
      "fslmaths %s -bin %s",
      shQuote(sphere_file),
      shQuote(sphere_bin_file)
    ), ignore.stdout = TRUE)

    # Add to combined mask
    system(sprintf(
      "fslmaths %s -add %s %s",
      shQuote(all_peaks_file),
      shQuote(sphere_bin_file),
      shQuote(all_peaks_file)
    ), ignore.stdout = TRUE)

    unlink(c(peak_file, sphere_file, sphere_bin_file))
  }

  # Binarize final mask
  system(sprintf(
    "fslmaths %s -bin %s",
    shQuote(all_peaks_file),
    shQuote(all_peaks_file)
  ), ignore.stdout = TRUE)

  # Copy geometry from atlas
  system(sprintf(
    "fslcpgeom %s %s",
    shQuote(ATLAS_FILE),
    shQuote(all_peaks_file)
  ), ignore.stdout = TRUE)

  cat(sprintf("  ✓ Created all_peaks.nii.gz with %d %dmm spheres\n", nrow(study_centroids), SPHERE_SIZE))

  if (length(unmatched_regions) > 0) {
    writeLines(unmatched_regions, file.path(study_dir, "unmatched_regions.txt"))
  }

  study_summaries[[study_name]] <- data.frame(
    study = study_name,
    requested_regions = length(regions_raw),
    matched_regions = nrow(study_centroids),
    unmatched_regions = length(unmatched_regions),
    unmatched_labels = paste(unmatched_regions, collapse = "; "),
    all_peaks_exists = file.exists(all_peaks_file),
    sphere_size_mm = SPHERE_SIZE,
    stringsAsFactors = FALSE
  )

  cat("\n")
}

# ============================================================================
# STEP 6: Save Summary Report
# ============================================================================

cat("=" %R% 70, "\n")
cat("STEP 6: Saving summary report\n")
cat("=" %R% 70, "\n\n")

summary_df <- bind_rows(study_summaries)
summary_file <- file.path(OUTPUT_DIR, "documentation/summary_report.csv")
write_csv(summary_df, summary_file)

cat(sprintf("✓ Summary report saved: %s\n\n", summary_file))

cat("=" %R% 70, "\n")
cat("PROCESSING COMPLETE\n")
cat("=" %R% 70, "\n\n")

cat(sprintf("Sphere size: %dmm\n", SPHERE_SIZE))
cat(sprintf("Total studies processed: %d\n", nrow(summary_df)))
cat(sprintf("Total regions matched: %d\n", sum(summary_df$matched_regions)))
cat(sprintf("Total regions unmatched: %d\n", sum(summary_df$unmatched_regions)))

cat("\nOutput directory:\n")
cat(sprintf("  %s\n\n", OUTPUT_DIR))

cat("Next steps:\n")
cat("  1. Review summary_report.csv for any issues\n")
cat("  2. Copy new seeds to cluster\n")
cat("  3. Re-run dual regression for CT studies\n")
cat("  4. Re-run merge, randomise, parcellation\n")