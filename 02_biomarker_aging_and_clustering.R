# 2. Longitudinal modeling and clustering of biomarker trajectories.
source("packages.R")
source("functions.R")
initialize_analysis()
protein <- read_private(biomarker_file)
check_columns(protein, c("idno", "exam", "age", "Assay", "protein_value", biomarker_covariates))
check_unique(protein, c("idno", "exam", "Assay"))
protein <- protein |> dplyr::filter(exam %in% c(5, 6, 7), is.finite(age)) |>
  dplyr::arrange(idno, exam, Assay)
protein <- code_covariates(protein, biomarker_covariates)
assays <- unique(protein$Assay)
if (length(assays) != expected_biomarkers) stop("Unexpected biomarker panel size; review input preparation.")
if (any(!is.finite(protein$protein_value))) stop("Missing biomarker values: resolve eligible sample upstream.")
visits <- dplyr::distinct(protein, idno, exam, age, dplyr::across(dplyr::all_of(biomarker_covariates)))
check_unique(visits, c("idno", "exam"))
if (nrow(protein) != nrow(visits)*length(assays)) stop("Assays do not share the established complete panel.")
expanded <- expanded_age(visits)
visits <- expanded$data
basis <- expanded$basis
protein <- dplyr::left_join(protein, dplyr::select(visits, idno, exam, baseline_age,
  dplyr::all_of(age_terms)), by = c("idno", "exam"))
# Pooled eligible Exam 5/6/7 observation-weighted NPQ mean and sample SD.
standardization <- protein |> dplyr::group_by(Assay) |>
  dplyr::summarise(mean = mean(protein_value), sd = sd(protein_value), n = dplyr::n(), .groups = "drop")
if (any(standardization$sd <= 0)) stop("Constant biomarker.")
protein <- dplyr::left_join(protein, standardization, by = "Assay") |>
  dplyr::mutate(protein_z = (protein_value-mean)/sd)
domains <- read_private(domain_file)
check_columns(domains, c("protein_name", "domain"))
domains <- dplyr::distinct(dplyr::select(domains, protein_name, domain))
check_unique(domains, "protein_name")
if (any(!assays %in% domains$protein_name)) stop("Incomplete biological domain mapping.")

# Common consecutive one-year interval support, retained for level-trajectory grids.
support <- support_counts(visits, prediction_ages)
spans <- visits |> dplyr::group_by(idno) |>
  dplyr::summarise(first = min(age), last = max(age), n = dplyr::n(), .groups = "drop")
interval_support <- dplyr::bind_rows(lapply(head(prediction_ages, -1), function(a) data.frame(
  age_start = a, age_end = a+1,
  spanning = sum(spans$n >= 2 & spans$first <= a & spans$last >= a+1),
  near_start = support$nearby[match(a, support$age)],
  near_end = support$nearby[match(a+1, support$age)])))
interval_support$adequate <- with(interval_support,
  spanning >= minimum_support & near_start >= minimum_support & near_end >= minimum_support)
starts <- longest_run(interval_support$age_start, interval_support$adequate)
ages <- c(starts, max(starts)+1)
profiles <- visits[!duplicated(visits$idno), ]
adjusted_models <- list(); age_only_models <- list(); predictions <- list(); diagnostics <- list()
protein$age_expected <- rep(NA_real_, nrow(protein))
protein$biomarker_gap <- rep(NA_real_, nrow(protein))
formula <- model_formula("protein_z", c(age_terms, biomarker_covariates))
for (assay in assays) {
  d <- protein[protein$Assay == assay, ]
  fit <- fit_lmm(formula, d)
  age_only <- fit_lmm(model_formula("protein_z", age_terms), d)
  rows <- which(protein$Assay == assay)
  protein$age_expected[rows] <- as.numeric(predict(age_only, newdata = d, re.form = NA))
  protein$biomarker_gap[rows] <- d$protein_z-protein$age_expected[rows]
  adjusted_models[[assay]] <- fit; age_only_models[[assay]] <- age_only
  predictions[[assay]] <- dplyr::mutate(age_curve(fit, profiles, basis, ages), Assay = assay)
  diagnostics[[assay]] <- dplyr::bind_rows(
    dplyr::mutate(attr(fit, "diagnostics"), model = "adjusted"),
    dplyr::mutate(attr(age_only, "diagnostics"), model = "age_only")) |> dplyr::mutate(Assay = assay)
}
predictions <- dplyr::bind_rows(predictions)
level_matrix <- t(vapply(assays, function(a) predictions$estimate[predictions$Assay == a], numeric(length(ages))))
rownames(level_matrix) <- assays; colnames(level_matrix) <- ages
# Center and scale each predicted LEVEL profile across age before Euclidean/Ward.D2.
clustering_input <- scale_profiles(level_matrix)
reference <- cluster_profiles(clustering_input)
assignments <- data.frame(Assay = assays, cluster = as.integer(reference$assignment[assays])) |>
  dplyr::left_join(domains, by = c("Assay" = "protein_name"))

# Resample participants (all visits together), retaining original scales, basis,
# baseline ages, age grid and equally weighted prediction profiles in each refit.
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(cluster_bootstrap_seed)
replicate_seeds <- sample.int(.Machine$integer.max, cluster_bootstrap_replicates)
ids <- unique(visits$idno)
bootstrap_assignments <- matrix(NA_integer_, nrow = length(assays), ncol = cluster_bootstrap_replicates,
  dimnames = list(assays, NULL))
bootstrap_status <- list(); jaccard <- list(); selected_k <- list()
for (b in seq_len(cluster_bootstrap_replicates)) {
  set.seed(replicate_seeds[b])
  attempt <- tryCatch({
    draw <- sample(seq_along(ids), length(ids), replace = TRUE)
    index <- unlist(lapply(draw, function(i) which(visits$idno == ids[i])), use.names = FALSE)
    sampled <- visits[index, ]
    sampled$idno <- rep(seq_along(draw), vapply(draw, function(i) sum(visits$idno == ids[i]), integer(1)))
    M <- matrix(NA_real_, length(assays), length(ages), dimnames = list(assays, ages))
    singular <- 0L
    for (j in seq_along(assays)) {
      original <- protein[protein$Assay == assays[j], ]
      check_unique(original, c("idno", "exam"))
      key <- paste(visits$idno, visits$exam, sep = ":")
      original <- original[match(key, paste(original$idno, original$exam, sep = ":")), ]
      sampled$protein_z <- original$protein_z[index]
      fit <- fit_lmm(formula, sampled)
      singular <- singular+as.integer(lme4::isSingular(fit))
      M[j, ] <- age_curve(fit, profiles, basis, ages)$estimate
    }
    clustered <- cluster_profiles(scale_profiles(M))
    raw <- clustered$assignment[assays]
    ref <- reference$assignment[assays]
    same <- sum(raw == ref); swapped <- sum((3L-raw) == ref)
    if (same == swapped) stop("Ambiguous bootstrap label alignment.")
    aligned <- if (same > swapped) raw else 3L-raw
    jac <- vapply(1:2, function(k) max(vapply(1:2, function(j)
      sum(ref == k & raw == j)/sum(ref == k | raw == j), numeric(1))), numeric(1))
    list(aligned = aligned, jaccard = jac, singular = singular,
      selected_k = clustered$silhouette$k[which.max(clustered$silhouette$mean_silhouette)])
  }, error = function(e) list(error = conditionMessage(e)))
  if (is.null(attempt$error)) {
    bootstrap_assignments[, b] <- attempt$aligned
    jaccard[[as.character(b)]] <- data.frame(replicate = b, cluster = 1:2, jaccard = attempt$jaccard)
    selected_k[[as.character(b)]] <- data.frame(replicate = b, selected_k = attempt$selected_k)
    bootstrap_status[[b]] <- data.frame(replicate = b, success = TRUE, singular_models = attempt$singular, failure = "")
  } else bootstrap_status[[b]] <- data.frame(replicate = b, success = FALSE,
    singular_models = NA_integer_, failure = attempt$error)
  # No participant identifiers or data are printed to the console.
  message("Cluster bootstrap ", b, "/", cluster_bootstrap_replicates)
}
successful <- colSums(is.na(bootstrap_assignments)) == 0
if (!any(successful)) stop("All clustering bootstrap replicates failed.")
assignments$retention_percent <- 100*rowMeans(bootstrap_assignments[, successful, drop = FALSE] == assignments$cluster)
assignments$membership_group <- ifelse(assignments$retention_percent == 100,
  paste0("Stable membership in cluster ", assignments$cluster), "Variable cluster membership")
assignments$successful_replicates <- sum(successful)
if (sum(successful) != cluster_bootstrap_replicates)
  warning("Some refits failed: stability is conditional on successful replicates, not 100/100 stability.")
jaccard <- dplyr::bind_rows(jaccard)
stability <- jaccard |> dplyr::group_by(cluster) |> dplyr::summarise(mean = mean(jaccard),
  lower = quantile(jaccard, .025), upper = quantile(jaccard, .975), .groups = "drop")
cluster_summary <- assignments |> dplyr::group_by(cluster, domain) |>
  dplyr::summarise(n_biomarkers = dplyr::n(), biomarkers = paste(Assay, collapse = "; "), .groups = "drop")
plot_data <- dplyr::left_join(predictions, assignments, by = "Assay")
trajectory_plot <- function(facet) ggplot2::ggplot(plot_data,
  ggplot2::aes(age, estimate, group = Assay, color = domain)) +
  ggplot2::geom_line(linewidth = .4, alpha = .75) +
  ggplot2::facet_wrap(stats::reformulate(facet), scales = "fixed") +
  ggplot2::scale_color_manual(values = domain_colors) +
  ggplot2::labs(x = "Age, years", y = "Predicted standardized biomarker level", color = "Biological domain") +
  ggplot2::theme_classic(base_size = 7)
save_figure(trajectory_plot("cluster"), "part2_cluster_trajectories", 7, 4)
save_figure(trajectory_plot("membership_group"), "part2_membership_groups", 8, 4)
save_figure(ggplot2::ggplot(reference$silhouette, ggplot2::aes(k, mean_silhouette)) +
  ggplot2::geom_line() + ggplot2::geom_point() + ggplot2::theme_classic(base_size = 7) +
  ggplot2::labs(x = "Number of clusters", y = "Mean silhouette width"), "part2_silhouette", 4, 3)
save_figure(ggplot2::ggplot(stability, ggplot2::aes(factor(cluster), mean, ymin = lower, ymax = upper)) +
  ggplot2::geom_pointrange() + ggplot2::ylim(0, 1) + ggplot2::theme_classic(base_size = 7) +
  ggplot2::labs(x = "Cluster", y = "Jaccard similarity (bootstrap percentiles)"), "part2_stability", 4, 3)
save_figure(ggplot2::ggplot(assignments,
  ggplot2::aes(retention_percent, reorder(Assay, retention_percent))) +
  ggplot2::geom_point(color = "gray50") + ggplot2::facet_grid(cluster~., scales = "free_y", space = "free_y") +
  ggplot2::theme_classic(base_size = 7) + ggplot2::labs(x = "Bootstrap retention (%)", y = NULL),
  "part2_membership_retention", 5, 12)
write_results(list(standardization = standardization, interval_support = interval_support,
  model_diagnostics = dplyr::bind_rows(diagnostics), predictions = predictions,
  cluster_assignments = assignments, cluster_domain_summary = cluster_summary,
  silhouettes = reference$silhouette, bootstrap_status = dplyr::bind_rows(bootstrap_status),
  bootstrap_selected_k = dplyr::bind_rows(selected_k), cluster_stability = stability), "02_biomarker_trajectories.xlsx")
saveRDS(list(protein_long = protein, visits = visits, basis = basis, adjusted_models = adjusted_models,
  age_only_models = age_only_models, standardization = standardization, domains = domains,
  predictions = predictions, level_matrix = level_matrix, clustering_input = clustering_input,
  reference = reference, assignments = assignments, bootstrap_assignments = bootstrap_assignments,
  bootstrap_status = bootstrap_status, replicate_seeds = replicate_seeds, stability = stability),
  file.path(output_dir, "02_biomarker_trajectories.rds"))
message("Section 2 complete. Inspect bootstrap failures and silhouette results before interpretation.")
