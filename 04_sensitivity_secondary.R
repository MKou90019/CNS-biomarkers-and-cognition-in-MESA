# 4. Sensitivity and secondary analyses; uses private outputs of Sections 1-3.
source("packages.R")
source("functions.R")
initialize_analysis()
part1 <- readRDS(file.path(output_dir, "01_cognitive_performance.rds"))
part2 <- readRDS(file.path(output_dir, "02_biomarker_trajectories.rds"))
primary <- readRDS(file.path(output_dir, "03_age_adjusted_deviations.rds"))
long <- primary$data
assays <- unique(long$Assay)
candidate_assays <- primary$results$Assay[primary$results$q_value < .05]
tables <- list(); saved_models <- list()
add_fdr <- function(x) dplyr::mutate(dplyr::bind_rows(x), q_value = p.adjust(p_value, "BH"))
gap_formula <- model_formula("GCC_gap", c("biomarker_gap_sd", biomarker_covariates))

# 1. Conventional observed-level LMM on the identical paired rows and weights.
conventional <- list(); apparent_fit <- list(); conventional_models <- list()
for (assay in assays) {
  d <- long[long$Assay == assay, ]
  expanded <- expanded_age(d, part1$outcomes$GCC$basis,
    dplyr::distinct(d, idno, baseline_age))
  d <- expanded$data
  fit <- fit_lmm(model_formula("GCC_z_overall", c("protein_z", age_terms, biomarker_covariates)), d, d$weight)
  conventional_models[[assay]] <- fit
  conventional[[assay]] <- dplyr::mutate(exposure_result(fit, "protein_z"), Assay = assay)
  observed <- d$GCC_z_overall
  # Put both predictions on observed GCC scale for descriptive in-sample fit.
  deviation_prediction <- d$age_expected + as.numeric(predict(primary$models[[assay]], newdata = d, re.form = NA))
  direct_prediction <- as.numeric(predict(fit, newdata = d, re.form = NA))
  metrics <- function(prediction, model) {
    w <- d$weight/sum(d$weight)
    error <- observed-prediction
    data.frame(Assay = assay, model = model, RMSE = sqrt(sum(w*error^2)),
      MAE = sum(w*abs(error)), R2 = 1-sum(w*error^2)/sum(w*(observed-sum(w*observed))^2))
  }
  apparent_fit[[assay]] <- dplyr::bind_rows(metrics(deviation_prediction, "deviation"),
    metrics(direct_prediction, "conventional"))
}
tables$conventional <- add_fdr(conventional)
tables$apparent_fit <- dplyr::bind_rows(apparent_fit)
saved_models$conventional <- conventional_models
save_figure(volcano(tables$conventional, primary$domains,
  "IPW-adjusted beta per 1-SD higher biomarker"), "sensitivity1_conventional_volcano", 6, 4)
comparison <- dplyr::inner_join(dplyr::select(primary$results, Assay, deviation_beta = beta,
  deviation_q = q_value), dplyr::select(tables$conventional, Assay, conventional_beta = beta,
  conventional_q = q_value), by = "Assay")
comparison$label <- ifelse(comparison$deviation_q < .05 & comparison$conventional_q < .05,
  label_biomarker(comparison$Assay), "")
save_figure(ggplot2::ggplot(comparison, ggplot2::aes(deviation_beta, conventional_beta)) +
  ggplot2::geom_abline(intercept = 0, slope = 1, linetype = 3) + ggplot2::geom_point(size = 1.3) +
  ggrepel::geom_text_repel(ggplot2::aes(label = label), size = 2, seed = 1, max.overlaps = Inf) +
  ggplot2::labs(x = "Deviation model", y = "Conventional model") + ggplot2::theme_classic(base_size = 7),
  "sensitivity1_coefficient_comparison", 5, 4)
tables$coefficient_comparison <- comparison

# 2. Consecutive changes: no extra E5-E7 interval for three-visit participants.
intervals <- long |> dplyr::group_by(Assay, idno) |> dplyr::arrange(window, .by_group = TRUE) |>
  dplyr::mutate(end_window = dplyr::lead(window),
    interval_years = (dplyr::lead(exam_days)-exam_days)/365.25,
    start_age_centered_70 = age-age_center,
    delta_GCC_gap = dplyr::lead(GCC_gap)-GCC_gap,
    delta_biomarker_gap_sd = dplyr::lead(biomarker_gap_sd)-biomarker_gap_sd) |>
  dplyr::filter(!is.na(end_window)) |> dplyr::ungroup()
if (any(!is.finite(intervals$interval_years) | intervals$interval_years <= 0)) stop("Invalid interval duration.")
change_results <- list(); standardized_changes <- list(); change_models <- list(); change_diagnostics <- list()
for (assay in assays) {
  d <- droplevels(as.data.frame(intervals[intervals$Assay == assay, ]))
  change_sd <- sd(d$delta_biomarker_gap_sd)
  if (!is.finite(change_sd) || change_sd <= 0) stop("Constant biomarker change.")
  d$standardized_change <- (d$delta_biomarker_gap_sd-mean(d$delta_biomarker_gap_sd))/change_sd
  for (term in c("delta_biomarker_gap_sd", "standardized_change")) {
    formula <- reformulate(c(term, "interval_years", "start_age_centered_70", biomarker_covariates),
      response = "delta_GCC_gap")
    fit <- lm(formula, data = d, na.action = na.fail, singular.ok = FALSE)
    X <- model.matrix(fit); n <- nrow(X); k <- ncol(X); G <- dplyr::n_distinct(d$idno)
    if (G <= 1 || n <= k) stop("Insufficient independent participant clusters.")
    V <- sandwich::vcovCL(fit, cluster = d$idno, type = "HC1", cadjust = TRUE)
    bread <- solve(crossprod(X))
    scores <- rowsum(X*residuals(fit), d$idno, reorder = FALSE)
    manual <- bread %*% crossprod(scores) %*% bread * (n-1)/(n-k)*G/(G-1)
    if (max(abs(V-manual)) > 1e-8) stop("Cluster covariance check failed.")
    beta <- unname(coef(fit)[term]); se <- sqrt(V[term, term]); df <- G-1
    result <- data.frame(Assay = assay, beta = beta, se = se,
      conf_low = beta-qt(.975, df)*se, conf_high = beta+qt(.975, df)*se,
      p_value = 2*pt(-abs(beta/se), df), n_observations = n, n_participants = G)
    key <- paste(assay, term)
    change_models[[key]] <- list(fit = fit, clustered_covariance = V)
    change_diagnostics[[key]] <- data.frame(Assay = assay, term = term,
      rank = fit$rank, fixed_columns = ncol(X), change_sd = change_sd,
      manual_covariance_error = max(abs(V-manual)))
    if (term == "standardized_change") standardized_changes[[assay]] <- result else change_results[[assay]] <- result
  }
}
tables$change_by_change <- add_fdr(change_results)
tables$standardized_changes <- add_fdr(standardized_changes)
tables$change_diagnostics <- dplyr::bind_rows(change_diagnostics)
# Express a change in age-adjusted deviation in NPQ units, not raw NPQ change.
tables$change_npq_units <- tables$change_by_change |>
  dplyr::left_join(dplyr::select(part2$standardization, Assay, protein_sd = sd), by = "Assay") |>
  dplyr::left_join(dplyr::select(primary$gap_reference, Assay, gap_sd), by = "Assay") |>
  dplyr::mutate(dplyr::across(c(beta, se, conf_low, conf_high), ~.x/(protein_sd*gap_sd)))
saved_models$change <- change_models
save_figure(volcano(tables$change_by_change, primary$domains,
  "Beta for change in age-adjusted biomarker deviation"), "sensitivity2_change_volcano", 6, 4)
for (name in c("change_by_change", "standardized_changes", "change_npq_units")) {
  d <- tables[[name]] |> dplyr::filter(Assay %in% candidate_assays)
  d$label <- factor(label_biomarker(d$Assay), levels = rev(label_biomarker(candidate_assays)))
  p <- ggplot2::ggplot(d, ggplot2::aes(beta, label, xmin = conf_low, xmax = conf_high)) +
    ggplot2::geom_vline(xintercept = 0, linetype = 3) +
    ggplot2::geom_errorbar(orientation = "y", width = .15) + ggplot2::geom_point() +
    ggplot2::labs(x = "Association coefficient (95% CI)", y = NULL) + ggplot2::theme_classic(base_size = 7)
  save_figure(p, paste0("sensitivity2_", name, "_forest"), 6, max(4, .19*nrow(d)))
}

# 3. Paired participant bootstrap: retain original deviations, scales and IPW.
if (run_paired_ptau_bootstrap) {
  sites <- c(181, 217, 231)
  ptau_assays <- as.vector(rbind(paste0("BD-pTau-", sites), paste0("pTau-", sites)))
  if (any(!ptau_assays %in% assays)) stop("Confirm p-tau assay identifiers in the private input.")
  fields <- c("idno", "window", "GCC_gap", "weight", biomarker_covariates)
  common <- as.data.frame(long[long$Assay == ptau_assays[1], fields])
  common <- common[order(common$idno, common$window), ]
  key <- paste(common$idno, common$window, sep = ":")
  for (j in seq_along(ptau_assays)) {
    a <- long[long$Assay == ptau_assays[j], ]
    index <- match(key, paste(a$idno, a$window, sep = ":"))
    if (anyNA(index) || nrow(a) != nrow(common)) stop("Paired bootstrap samples differ.")
    common[[paste0("exposure", j)]] <- a$biomarker_gap_sd[index]
  }
  common$.within_participant_visit <- ave(seq_len(nrow(common)), common$idno, FUN = seq_along)
  common$idno <- factor(common$idno)
  # lmeresampler supplies the shared participant-case draws; explicit refits
  # preserve observation weights, which its automatic case refit does not retain.
  resampling_model <- primary$models[[ptau_assays[1]]]
  RNGkind("L'Ecuyer-CMRG")
  set.seed(paired_bootstrap_seed)
  streams <- vector("list", paired_bootstrap_replicates)
  streams[[1]] <- .Random.seed
  if (paired_bootstrap_replicates > 1) for (b in 2:paired_bootstrap_replicates)
    streams[[b]] <- parallel::nextRNGStream(streams[[b-1]])
  coefficients <- matrix(NA_real_, paired_bootstrap_replicates, length(ptau_assays),
    dimnames = list(NULL, ptau_assays))
  status <- list()
  for (b in seq_len(paired_bootstrap_replicates)) {
    assign(".Random.seed", streams[[b]], envir = .GlobalEnv)
    sampled <- lmeresampler::case_bootstrap(resampling_model, .f = lme4::fixef,
      B = 1L, resample = c(TRUE, FALSE), orig_data = common, .refit = FALSE)[[1]]
    sampled$idno <- factor(cumsum(sampled$.within_participant_visit == 1))
    if (dplyr::n_distinct(sampled$idno) != dplyr::n_distinct(common$idno)) stop("Incomplete participant draw.")
    for (j in seq_along(ptau_assays)) {
      sampled$biomarker_gap_sd <- sampled[[paste0("exposure", j)]]
      fit <- tryCatch(fit_lmm(gap_formula, sampled, sampled$weight), error = function(e) NULL)
      valid <- !is.null(fit)
      if (valid) coefficients[b, j] <- lme4::fixef(fit)[["biomarker_gap_sd"]]
      status[[length(status)+1]] <- data.frame(replicate = b, Assay = ptau_assays[j],
        success = valid, singular = if (valid) lme4::isSingular(fit) else NA)
    }
    message("Paired bootstrap ", b, "/", paired_bootstrap_replicates)
  }
  point <- setNames(primary$results$beta[match(ptau_assays, primary$results$Assay)], ptau_assays)
  summary <- lapply(seq_along(sites), function(j) {
    bd <- 2*j-1; regular <- 2*j
    valid <- is.finite(coefficients[, bd]) & is.finite(coefficients[, regular])
    if (sum(valid) < .95*paired_bootstrap_replicates) stop("Fewer than 95% valid paired bootstrap replicates.")
    draws <- coefficients[valid, bd]-coefficients[valid, regular]
    delta <- point[bd]-point[regular]
    ci_bd <- quantile(coefficients[valid, bd], c(.025, .975))
    ci_regular <- quantile(coefficients[valid, regular], c(.025, .975))
    ci_delta <- quantile(draws, c(.025, .975))
    data.frame(site = sites[j], BD_beta = point[bd], BD_lower = ci_bd[1], BD_upper = ci_bd[2],
      conventional_beta = point[regular], conventional_lower = ci_regular[1], conventional_upper = ci_regular[2],
      difference = delta, difference_lower = ci_delta[1], difference_upper = ci_delta[2],
      paired_p = (1+sum(abs(draws-delta) >= abs(delta)))/(length(draws)+1),
      successful = sum(valid), failed = sum(!valid))
  })
  tables$paired_ptau_comparisons <- dplyr::bind_rows(summary)
  tables$paired_ptau_diagnostics <- dplyr::bind_rows(status)
  saved_models$paired_bootstrap <- list(coefficients = coefficients, streams = streams)
}

# 4. Initial selection weights multiplied by UNTRUNCATED observation weights.
if (run_selection_weight_sensitivity) {
  baseline <- dplyr::filter(part1$outcomes$GCC$data, exam == 5)
  check_columns(baseline, "apoe_e4")
  baseline$apoe_e4_carrier <- factor(ifelse(baseline$apoe_e4 == 0, "Non-carrier",
    ifelse(baseline$apoe_e4 %in% c(1, 2), "Carrier", "Missing")), levels = c("Non-carrier", "Carrier", "Missing"))
  baseline$apoe_e4_carrier[is.na(baseline$apoe_e4_carrier)] <- "Missing"
  baseline <- droplevels(baseline)
  baseline$age_centered_70 <- baseline$age-age_center
  baseline$selected <- as.integer(baseline$idno %in% primary$ipw$baseline$idno)
  numerator <- checked_glm(selected~1, baseline)
  denominator <- checked_glm(reformulate(c("age_centered_70", core_covariates, "GCC_z_overall"),
    response = "selected"), baseline)
  pn <- predict(numerator, type = "response"); pd <- predict(denominator, type = "response")
  if (any(pd <= 0 | pd >= 1)) stop("Selection model violates strict estimated positivity.")
  if (any(pd < .001 | pd > .999)) warning("Near-boundary selection probabilities; inspect overlap.")
  baseline$selection_weight <- pn/pd
  rows <- primary$ipw$weights |>
    dplyr::left_join(dplyr::select(baseline, idno, selection_weight), by = "idno")
  rows$combined_raw <- rows$selection_weight*rows$weight_raw
  if (anyNA(rows$combined_raw)) stop("A participant lacks a selection weight.")
  trunc <- truncate_weights(rows$combined_raw)
  rows$combined_weight <- trunc$weights
  combined <- dplyr::left_join(long, dplyr::select(rows, idno, window, combined_weight), by = c("idno", "window"))
  results <- list(); fits <- list()
  for (assay in assays) {
    d <- combined[combined$Assay == assay, ]
    fit <- fit_lmm(gap_formula, d, d$combined_weight)
    results[[assay]] <- dplyr::mutate(exposure_result(fit, "biomarker_gap_sd"), Assay = assay)
    fits[[assay]] <- fit
  }
  tables$selection_weighted <- add_fdr(results)
  tables$selection_models <- dplyr::bind_rows(dplyr::mutate(broom::tidy(numerator), model = "numerator"),
    dplyr::mutate(broom::tidy(denominator), model = "denominator"))
  tables$combined_weight_diagnostics <- dplyr::bind_rows(
    dplyr::mutate(weight_summary(rows$combined_raw), version = "Before truncation"),
    dplyr::mutate(weight_summary(rows$combined_weight), version = "After truncation"))
  saved_models$selection <- list(fits = fits, denominator = denominator, numerator = numerator,
    baseline = baseline, weights = rows, lower_cutoff = trunc$lower, upper_cutoff = trunc$upper)
  save_figure(volcano(tables$selection_weighted, primary$domains,
    "Selection- and observation-IPW beta for biomarker deviation"), "sensitivity4_selection_volcano", 6, 4)
}

# Additional existing sensitivities: baseline-only analyses and dementia exclusion.
baseline_levels <- list(); baseline_gaps <- list(); dementia <- list(); dementia_models <- list()
for (assay in assays) {
  d <- long[long$Assay == assay & long$window == 5, ]
  for (analysis in c("levels", "gaps")) {
    exposure <- if (analysis == "levels") "protein_z" else "biomarker_gap_sd"
    outcome <- if (analysis == "levels") "GCC_z_overall" else "GCC_gap"
    # Historical E5-only specifications do not add age; preserve rather than alter.
    fit <- lm(reformulate(c(exposure, biomarker_covariates), response = outcome),
      data = d, na.action = na.fail, singular.ok = FALSE)
    row <- dplyr::filter(fixed_results(fit), term == exposure) |> dplyr::mutate(Assay = assay)
    if (analysis == "levels") baseline_levels[[assay]] <- row else baseline_gaps[[assay]] <- row
  }
  if (run_dementia_exclusion) {
    check_columns(long, "incident_dementia_through_exam7")
    a <- long[long$Assay == assay, ]
    if (anyNA(a$incident_dementia_through_exam7)) warning("Unknown incident dementia retained; not assumed disease-free.")
    a <- droplevels(a[is.na(a$incident_dementia_through_exam7) | a$incident_dementia_through_exam7 == 0, ])
    fit <- fit_lmm(gap_formula, a, a$weight)
    dementia[[assay]] <- dplyr::mutate(exposure_result(fit, "biomarker_gap_sd"), Assay = assay)
    dementia_models[[assay]] <- fit
  }
}
tables$exam5_observed_levels <- add_fdr(baseline_levels)
tables$exam5_deviations <- add_fdr(baseline_gaps)
if (run_dementia_exclusion) {
  tables$exclude_incident_dementia <- add_fdr(dementia)
  saved_models$dementia <- dementia_models
}
for (name in c("exam5_observed_levels", "exam5_deviations", if (run_dementia_exclusion) "exclude_incident_dementia"))
  save_figure(volcano(tables[[name]], primary$domains, "Association coefficient"), paste0("secondary_", name), 6, 4)

# Secondary subgroup fits and pooled interaction LRTs for primary Q<0.05 candidates.
# Exposure standardization and observation weights are not re-estimated by subgroup.
if (run_deviation_subgroups) {
  strata <- list(); interaction <- list(); subgroup_fits <- list(); alias_diagnostics <- list()
  for (modifier in c("gender", "race", "apoe_e4_carrier")) {
    for (assay in candidate_assays) {
      d <- long[long$Assay == assay, ]
      full <- fit_lmm(model_formula("GCC_gap", c(paste("biomarker_gap_sd *", modifier),
        setdiff(biomarker_covariates, modifier))), d, d$weight)
      columns <- colnames(lme4::getME(full, "X"))
      remove <- columns[grepl(":", columns) & grepl("biomarker_gap_sd", columns, fixed = TRUE)]
      comparison <- drop_columns_lrt(full, d, remove)
      interaction[[paste(modifier, assay)]] <- dplyr::mutate(comparison$table, Assay = assay, modifier = modifier)
      subgroup_fits[[paste(modifier, assay, "full")]] <- full
      for (group in setdiff(levels(d[[modifier]]), "Missing")) {
        a <- droplevels(d[d[[modifier]] == group, ])
        fit <- fit_lmm(model_formula("GCC_gap", c("biomarker_gap_sd", setdiff(biomarker_covariates, modifier))),
          a, a$weight, allow_redundancy = TRUE, protected = "biomarker_gap_sd")
        key <- paste(modifier, assay, group)
        strata[[key]] <- dplyr::mutate(exposure_result(fit, "biomarker_gap_sd"), Assay = assay,
          modifier = modifier, group = group)
        subgroup_fits[[key]] <- fit
        alias_diagnostics[[key]] <- dplyr::mutate(attr(fit, "diagnostics"), Assay = assay, modifier = modifier, group = group)
      }
    }
  }
  if (length(candidate_assays)) {
    tables$subgroup_interactions <- dplyr::bind_rows(interaction) |>
      dplyr::group_by(modifier) |> dplyr::mutate(q_value = p.adjust(p_value, "BH")) |> dplyr::ungroup()
    tables$subgroup_coefficients <- dplyr::bind_rows(strata) |>
      dplyr::group_by(modifier, group) |> dplyr::mutate(q_value = p.adjust(p_value, "BH")) |> dplyr::ungroup()
    tables$subgroup_diagnostics <- dplyr::bind_rows(alias_diagnostics)
    forest <- ggplot2::ggplot(tables$subgroup_coefficients,
      ggplot2::aes(beta, factor(label_biomarker(Assay)), xmin = conf_low, xmax = conf_high, color = group)) +
      ggplot2::geom_vline(xintercept = 0, linetype = 3) +
      ggplot2::geom_errorbar(orientation = "y", position = ggplot2::position_dodge(width = .7), width = .15) +
      ggplot2::geom_point(position = ggplot2::position_dodge(width = .7)) +
      ggplot2::facet_wrap(~modifier, nrow = 1) + ggplot2::theme_classic(base_size = 7) +
      ggplot2::theme(legend.position = "bottom") + ggplot2::labs(y = NULL, x = "Beta (95% CI)", color = "Group")
    save_figure(forest, "secondary_deviation_subgroups", 10, max(5, .22*length(candidate_assays)))
  }
  saved_models$subgroups <- subgroup_fits
}
write_results(tables, "04_sensitivity_secondary.xlsx")
saveRDS(list(tables = tables, models = saved_models, intervals = intervals),
  file.path(output_dir, "04_sensitivity_secondary.rds"))
message("Section 4 complete. Inspect convergence, positivity, bootstrap success and multiplicity families.")
