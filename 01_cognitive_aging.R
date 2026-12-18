# 1. Longitudinal modeling of cognitive performance.
# Run from this directory after preparing config.R and restricted inputs.
source("packages.R")
source("functions.R")
initialize_analysis()

cognition <- read_private(cognition_file)
check_columns(cognition, c("idno", "exam", "age", "exam_days", "cogvalid",
  "GCC", "logCASI", "dsc", "ds", core_covariates))
check_unique(cognition, c("idno", "exam"))
# Inputs have already excluded prevalent Exam 5 dementia and prepared covariates.
cognition <- cognition |>
  dplyr::filter(exam %in% c(5, 6, 6.5, 7), cogvalid == 1) |>
  dplyr::arrange(idno, exam, age)
gcc_values <- cognition$GCC[is.finite(cognition$GCC)]
gcc_reference <- data.frame(mean = mean(gcc_values), sd = sd(gcc_values), n = length(gcc_values))
if (!is.finite(gcc_reference$sd) || gcc_reference$sd <= 0) stop("Invalid GCC standardization reference.")
cognition$GCC_z_overall <- (cognition$GCC-gcc_reference$mean)/gcc_reference$sd
cognition <- dplyr::filter(cognition, is.finite(age))
cognition <- code_covariates(cognition, core_covariates)
# logCASI must be the existing analysis log score, not a new transformation.
cognition$zlogCASI <- (cognition$logCASI+0.97)/0.29
cognition$zDSC <- (cognition$dsc-50.98)/18.06
cognition$zDS <- (cognition$ds-15.44)/4.47
specifications <- c(GCC = "GCC_z_overall", CASI = "zlogCASI", DSC = "zDSC", DS = "zDS")
outcomes <- list(); predictions <- list(); rates <- list(); diagnostics <- list(); fixed <- list()
for (outcome in names(specifications)) {
  response <- specifications[[outcome]]
  d <- dplyr::filter(cognition, is.finite(.data[[response]]))
  expanded <- expanded_age(d)
  d <- expanded$data
  adjusted <- fit_lmm(model_formula(response, c(age_terms, core_covariates)), d)
  age_only <- fit_lmm(model_formula(response, age_terms), d)
  # Fixed-effects expectations exclude participant-specific random intercepts.
  d$age_expected <- as.numeric(predict(age_only, newdata = d, re.form = NA))
  d$age_gap <- d[[response]]-d$age_expected
  profiles <- d[!duplicated(d$idno), ]
  support <- support_counts(d, seq(min(prediction_ages), max(prediction_ages), .25))
  ages <- longest_run(support$age, support$nearby >= minimum_support & support$spanning >= minimum_support)
  inverse <- if (outcome == "GCC") "identity" else outcome
  curves <- age_curve(adjusted, profiles, expanded$basis, ages, transform = inverse)
  change_rate <- age_curve(adjusted, profiles, expanded$basis, ages, transform = inverse, rate = TRUE)
  observed <- d
  observed$display_value <- switch(outcome, GCC = d$GCC_z_overall,
    CASI = exp(d$logCASI), DSC = d$dsc, DS = d$ds)
  observed$Exam <- factor(observed$exam, levels = c(5, 6, 6.5, 7),
    labels = c("Exam 5", "Exam 6", "MIND-A", "Exam 7"))
  unit <- if (outcome == "GCC") "SD" else "points"
  p1 <- ggplot2::ggplot(observed, ggplot2::aes(age, display_value, group = idno)) +
    ggplot2::geom_line(color = "gray80", alpha = .20, linewidth = .15) +
    ggplot2::geom_point(ggplot2::aes(color = Exam), alpha = .25, size = .35) +
    ggplot2::geom_ribbon(data = curves, ggplot2::aes(age, ymin = lower, ymax = upper),
      inherit.aes = FALSE, fill = "gray60", alpha = .25) +
    ggplot2::geom_line(data = curves, ggplot2::aes(age, estimate), inherit.aes = FALSE,
      color = "black", linewidth = .6) +
    ggplot2::coord_cartesian(xlim = range(ages)) +
    ggplot2::labs(title = paste("a. Longitudinal trajectories of", outcome),
      x = "Age, years", y = paste(outcome, paste0("(", unit, ")"))) +
    ggplot2::theme_classic(base_size = 7)
  p2 <- ggplot2::ggplot(change_rate, ggplot2::aes(age, estimate)) +
    ggplot2::geom_hline(yintercept = 0, linetype = 3) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), fill = "gray80") +
    ggplot2::geom_line(color = "black", linewidth = .6) +
    ggplot2::labs(title = "b. Estimated longitudinal rate of cognitive change", x = "Age, years",
      y = paste(outcome, paste0("(", unit, "/year)"))) + ggplot2::theme_classic(base_size = 7)
  save_figure(p1/p2, paste0("part1_", outcome, "_longitudinal"), width = 5, height = 6)
  # Five-year changes use the full covariance of the difference, never CI endpoints.
  intervals <- dplyr::bind_rows(lapply(seq(55, 90, 5), function(a) {
    if (a < min(ages) || a+5 > max(ages)) return(NULL)
    X0 <- age_design(adjusted, profiles, expanded$basis, a, baseline_age = a)
    X1 <- age_design(adjusted, profiles, expanded$basis, a+5, baseline_age = a)
    if (outcome != "CASI") {
      multiplier <- switch(outcome, GCC = 1, DSC = 18.06, DS = 4.47)
      z <- contrast_ci(adjusted, matrix(colMeans(X1-X0)*multiplier, nrow = 1))
    } else {
      beta <- lme4::fixef(adjusted)
      y0 <- exp(-.97+.29*as.numeric(X0 %*% beta)); y1 <- exp(-.97+.29*as.numeric(X1 %*% beta))
      gradient <- colMeans(.29*(X1*y1-X0*y0))
      se <- sqrt(as.numeric(t(gradient) %*% as.matrix(vcov(adjusted)) %*% gradient))
      z <- data.frame(estimate = mean(y1-y0), se = se,
        lower = mean(y1-y0)-1.96*se, upper = mean(y1-y0)+1.96*se)
    }
    dplyr::mutate(z, age_start = a, age_end = a+5, annual_change = estimate/5,
      annual_lower = lower/5, annual_upper = upper/5)
  }))
  outcomes[[outcome]] <- list(data = d, adjusted = adjusted, age_only = age_only,
    basis = expanded$basis, support = support, decline_intervals = intervals)
  predictions[[outcome]] <- dplyr::mutate(curves, outcome = outcome)
  rates[[outcome]] <- dplyr::mutate(change_rate, outcome = outcome)
  diagnostics[[outcome]] <- dplyr::bind_rows(
    dplyr::mutate(attr(adjusted, "diagnostics"), model = "adjusted"),
    dplyr::mutate(attr(age_only, "diagnostics"), model = "age_only")) |> dplyr::mutate(outcome = outcome)
  fixed[[outcome]] <- dplyr::mutate(fixed_results(adjusted), outcome = outcome)
}

# GCC effect modification: retain baseline interactions when testing decline interactions.
d <- outcomes$GCC$data
profiles <- d[!duplicated(d$idno), ]
modifier_models <- list(); tests <- list(); subgroup_levels <- list(); subgroup_rates <- list()
for (modifier in c("gender", "race", "apoe_e4_carrier")) {
  formula <- model_formula("GCC_z_overall", c(paste0(modifier, " * (", paste(age_terms, collapse = "+"), ")"),
    setdiff(core_covariates, modifier)))
  fit <- fit_lmm(formula, d)
  columns <- colnames(lme4::getME(fit, "X"))
  interaction <- grepl(":", columns) & grepl(modifier, columns, fixed = TRUE)
  baseline_interactions <- columns[interaction & grepl("B0_", columns, fixed = TRUE)]
  decline_interactions <- columns[interaction & grepl("dB", columns, fixed = TRUE)]
  main <- columns[!grepl(":", columns) & startsWith(columns, modifier)]
  families <- list(longitudinal_rate = decline_interactions,
    baseline_difference = c(main, baseline_interactions), baseline_age_variation = baseline_interactions)
  reduced <- list()
  for (family in names(families)) {
    comparison <- drop_columns_lrt(fit, d, families[[family]])
    tests[[paste(modifier, family)]] <- dplyr::mutate(comparison$table, modifier = modifier, test = family)
    reduced[[family]] <- comparison$reduced
  }
  groups <- setdiff(levels(d[[modifier]]), "Missing")
  for (group in groups) {
    baseline_curve <- dplyr::bind_rows(lapply(prediction_ages, function(a)
      age_curve(fit, profiles, outcomes$GCC$basis, a, baseline_age = a,
        modifier = modifier, group = group)))
    subgroup_levels[[paste(modifier, group)]] <- dplyr::mutate(baseline_curve, modifier = modifier, group = group)
    ages <- seq(min(prediction_ages), max(prediction_ages), .25)
    support <- support_counts(d[d[[modifier]] == group, ], ages)
    keep <- support$nearby >= 50 & support$spanning >= 50
    if (any(keep)) {
      ages <- longest_run(ages, keep)
      subgroup_rates[[paste(modifier, group)]] <- age_curve(fit, profiles, outcomes$GCC$basis,
        ages, modifier = modifier, group = group, rate = TRUE) |>
        dplyr::mutate(modifier = modifier, group = group)
    }
  }
  modifier_models[[modifier]] <- list(full = fit, reduced = reduced)
}
modifier_tests <- dplyr::bind_rows(tests)
subgroup_levels <- dplyr::bind_rows(subgroup_levels); subgroup_rates <- dplyr::bind_rows(subgroup_rates)
for (modifier in unique(subgroup_levels$modifier)) {
  draw <- function(d, label) ggplot2::ggplot(d[d$modifier == modifier, ],
    ggplot2::aes(age, estimate, color = group, fill = group)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = .12, color = NA) +
    ggplot2::geom_line(linewidth = .6) + ggplot2::labs(x = "Age, years", y = label,
      color = modifier, fill = modifier) + ggplot2::theme_classic(base_size = 7)
  save_figure(draw(subgroup_levels, "Predicted standardized GCC (SD)") /
    draw(subgroup_rates, "Estimated GCC change (SD/year)"), paste0("part1_subgroup_", modifier), 5, 6)
}
write_results(list(gcc_reference = gcc_reference, model_diagnostics = dplyr::bind_rows(diagnostics),
  fixed_effects = dplyr::bind_rows(fixed), marginal_predictions = dplyr::bind_rows(predictions),
  longitudinal_rates = dplyr::bind_rows(rates), decline_intervals = dplyr::bind_rows(lapply(names(outcomes),
    function(x) dplyr::mutate(outcomes[[x]]$decline_intervals, outcome = x))),
  modifier_tests = modifier_tests, subgroup_levels = subgroup_levels, subgroup_rates = subgroup_rates),
  "01_cognitive_performance.xlsx")
saveRDS(list(outcomes = outcomes, gcc_reference = gcc_reference, modifier_models = modifier_models,
  modifier_tests = modifier_tests), file.path(output_dir, "01_cognitive_performance.rds"))
message("Section 1 complete. Outputs are private and outside the release directory.")
