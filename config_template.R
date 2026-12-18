# Copy to config.R (excluded from Git) and edit locally. All paths must remain
# outside this public code directory. Input preparation is not part of this release.
cognition_file <- "../private_inputs/analysis_ready_cognition.rds"
biomarker_file <- "../private_inputs/analysis_ready_biomarkers_long.rds"
domain_file <- "../private_inputs/biomarker_domains.csv"
output_dir <- "../private_results"

core_covariates <- c("gender", "race", "edu_r", "site", "egfr_binary",
  "obesity", "hypertension", "diabetes", "apoe_e4_carrier")
biomarker_covariates <- c(core_covariates, "kit_sheet")
# Explicit reference levels; remaining site/kit levels are supplied by the inputs.
factor_levels <- list(
  gender = c("Female", "Male"),
  race = c("White", "Chinese American", "Black", "Hispanic"),
  edu_r = c("High school or lower", "Some college", "Bachelor degree and higher"),
  egfr_binary = c("No CKD (eGFR>=60)", "Potential CKD (eGFR<60)"),
  obesity = c("No obesity", "Obesity", "Missing"),
  hypertension = c("No hypertension", "Hypertension", "Missing"),
  diabetes = c("No diabetes", "Diabetes", "Missing"),
  apoe_e4_carrier = c("Non-carrier", "Carrier", "Missing")
)
age_center <- 70
age_knots <- c(68, 76)
age_boundaries <- c(53, 105)
prediction_ages <- 55:90
minimum_support <- 100L
expected_biomarkers <- 129L
cluster_candidates <- 2:8
adopted_clusters <- 2L
cluster_bootstrap_replicates <- 100L
cluster_bootstrap_seed <- 20261127L
paired_bootstrap_replicates <- 1000L
paired_bootstrap_seed <- 20261205L
# These analyses require the optional fields described in README.md.
run_deviation_subgroups <- TRUE
run_paired_ptau_bootstrap <- TRUE
run_selection_weight_sensitivity <- TRUE
run_dementia_exclusion <- TRUE
