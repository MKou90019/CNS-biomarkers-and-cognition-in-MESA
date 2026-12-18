# 3. Derivation and analysis of age-adjusted deviations.
source("packages.R")
source("functions.R")
initialize_analysis()
part1 <- readRDS(file.path(output_dir, "01_cognitive_performance.rds"))
part2 <- readRDS(file.path(output_dir, "02_biomarker_trajectories.rds"))
cog <- part1$outcomes$GCC$data
protein <- part2$protein_long

# One cognition observation per analytic window: valid E6 takes priority over
# MIND-A. MIND-A uses E6 proteins but its own age, date, and clinical covariates.
cog$window <- ifelse(cog$exam == 6.5, 6, cog$exam)
cog <- cog |> dplyr::arrange(idno, window, exam) |>
  dplyr::group_by(idno, window) |> dplyr::slice_head(n = 1) |> dplyr::ungroup()
protein_fields <- c("idno", "exam", "Assay", "protein_value", "protein_z", "biomarker_gap", "kit_sheet")
paired <- dplyr::inner_join(cog, dplyr::select(protein, dplyr::all_of(protein_fields)),
  by = c("idno", "window" = "exam"), relationship = "many-to-many")
paired$GCC_gap <- paired$age_gap
paired <- dplyr::select(paired, -age_gap)
# Kit is a biomarker variable. Cognition input must not supply an unrelated kit.
if (!"kit_sheet" %in% names(paired)) stop("Ambiguous kit fields: omit kit_sheet from the cognition input.")
baseline_ids <- unique(paired$idno[paired$window == 5])
paired <- dplyr::filter(paired, idno %in% baseline_ids)
check_unique(paired, c("idno", "window", "Assay"))
paired <- code_covariates(paired, biomarker_covariates)
check_columns(paired, "exam_days")
if (any(!is.finite(paired$exam_days))) stop("Assessment dates in days since Exam 1 are required.")
scaffold <- paired |> dplyr::select(idno, window, exam, age, exam_days, GCC_z_overall,
  GCC_gap, baseline_age, dplyr::all_of(biomarker_covariates)) |> dplyr::distinct()
check_unique(scaffold, c("idno", "window"))
ipw <- observation_ipw(scaffold, protein)
paired <- dplyr::left_join(paired, ipw$weights, by = c("idno", "window"))
if (anyNA(paired$weight)) stop("An analytic row lacks its observation weight.")
# Standardize deviations across all eligible paired rows separately by assay.
gap_reference <- paired |> dplyr::group_by(Assay) |>
  dplyr::summarise(gap_mean = mean(biomarker_gap), gap_sd = sd(biomarker_gap),
    n = dplyr::n(), .groups = "drop")
if (any(gap_reference$gap_sd <= 0)) stop("Constant biomarker deviation.")
paired <- dplyr::left_join(paired, gap_reference, by = "Assay") |>
  dplyr::mutate(biomarker_gap_sd = (biomarker_gap-gap_mean)/gap_sd)
models <- list(); results <- list(); diagnostics <- list()
formula <- model_formula("GCC_gap", c("biomarker_gap_sd", biomarker_covariates))
for (assay in unique(paired$Assay)) {
  d <- paired[paired$Assay == assay, ]
  fit <- fit_lmm(formula, d, weights = d$weight)
  models[[assay]] <- fit
  results[[assay]] <- dplyr::mutate(exposure_result(fit, "biomarker_gap_sd"), Assay = assay)
  diagnostics[[assay]] <- dplyr::mutate(attr(fit, "diagnostics"), Assay = assay)
}
results <- dplyr::bind_rows(results) |> dplyr::mutate(q_value = p.adjust(p_value, "BH"))
results <- dplyr::left_join(results, dplyr::select(part2$assignments, Assay, cluster, membership_group), by = "Assay")
save_figure(volcano(results, part2$domains,
  "IPW-adjusted beta for age-adjusted biomarker deviation"), "part3_deviation_volcano", 6, 4)
save_figure(volcano(results, part2$domains,
  "IPW-adjusted beta for age-adjusted biomarker deviation", by_domain = TRUE), "part3_deviation_domains", 8, 5)
sample_counts <- scaffold |> dplyr::count(window, name = "observations")
write_results(list(deviation_associations = results, sample_counts = sample_counts,
  gap_standardization = gap_reference, ipw_model_results = ipw$model_results,
  ipw_pca_variance = ipw$pca_variance, ipw_diagnostics = ipw$diagnostics,
  outcome_diagnostics = dplyr::bind_rows(diagnostics)), "03_age_adjusted_deviations.xlsx")
saveRDS(list(data = paired, scaffold = scaffold, results = results, models = models,
  ipw = ipw, gap_reference = gap_reference, domains = part2$domains),
  file.path(output_dir, "03_age_adjusted_deviations.rds"))
message("Section 3 complete. Unit E5 weights; visit-specific stabilized follow-up weights.")
