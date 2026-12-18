# Shared modeling, prediction, weighting, and plotting functions.
check_columns <- function(d, columns, label = "input") {
  missing <- setdiff(columns, names(d))
  if (length(missing)) stop(label, " lacks: ", paste(missing, collapse = ", "))
}

# Enforce a code-only release directory; private inputs and outputs stay outside it.
outside_release <- function(path, must_work = TRUE) {
  root <- normalizePath(".", winslash = "/", mustWork = TRUE)
  resolved <- normalizePath(path, winslash = "/", mustWork = must_work)
  if (!must_work && !grepl("^(/|[A-Za-z]:)", resolved))
    resolved <- paste0(root, "/", resolved)
  # Resolve '..' even when the output directory has not yet been created.
  if (!must_work) {
    parent <- normalizePath(dirname(path), winslash = "/", mustWork = TRUE)
    resolved <- paste0(parent, "/", basename(path))
  }
  if (tolower(resolved) == tolower(root) ||
      startsWith(tolower(resolved), paste0(tolower(root), "/")))
    stop("Private inputs/outputs must be outside the public release directory.")
  resolved
}

initialize_analysis <- function() {
  if (!file.exists("config.R")) stop("Copy config_template.R to config.R and edit locally.")
  source("config.R", local = .GlobalEnv)
  out <- outside_release(output_dir, must_work = dir.exists(output_dir))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(out, "figures"), showWarnings = FALSE)
  invisible(out)
}

read_private <- function(path) {
  path <- outside_release(path)
  d <- switch(tolower(tools::file_ext(path)),
    rds = readRDS(path), csv = readr::read_csv(path, show_col_types = FALSE),
    stop("Use an analysis-ready CSV or RDS input."))
  if (!is.data.frame(d)) stop("Expected a data frame, not an analysis object.")
  if ("idno" %in% names(d)) d$idno <- as.character(d$idno)
  as.data.frame(d)
}

check_unique <- function(d, keys) {
  if (anyDuplicated(d[keys])) stop("Duplicate keys: ", paste(keys, collapse = ", "))
}

# Preserve supplied category coding; all imputation occurs in the private pipeline.
code_covariates <- function(d, covariates) {
  check_columns(d, covariates)
  for (v in covariates) {
    x <- as.character(d[[v]])
    lev <- factor_levels[[v]]
    if (is.null(lev)) lev <- if (is.factor(d[[v]])) levels(d[[v]]) else sort(unique(x))
    if (anyNA(x) || any(!x %in% lev))
      stop("Missing/unrecognized coding for ", v, "; prepare inputs as documented.")
    d[[v]] <- droplevels(factor(x, levels = lev))
  }
  d
}

age_terms <- c(paste0("B0_", 1:3), paste0("dB", 1:3))

# Evaluate one natural spline basis at current age, baseline age, and age 70.
expanded_age <- function(d, basis = NULL, baseline = NULL) {
  check_columns(d, c("idno", "age"))
  d <- droplevels(d)
  if (any(!is.finite(d$age))) stop("Non-finite age in eligible sample.")
  if (is.null(baseline)) {
    ordered <- if ("exam" %in% names(d)) dplyr::arrange(d, idno, exam, age) else dplyr::arrange(d, idno, age)
    baseline <- ordered |> dplyr::distinct(idno, .keep_all = TRUE) |>
      dplyr::transmute(idno, baseline_age = age)
  }
  check_unique(baseline, "idno")
  d <- dplyr::left_join(dplyr::select(d, -dplyr::any_of("baseline_age")), baseline, by = "idno")
  if (anyNA(d$baseline_age)) stop("Baseline age is unavailable.")
  if (is.null(basis)) basis <- splines::ns(d$age - age_center,
    knots = age_knots - age_center, Boundary.knots = age_boundaries - age_center)
  current <- predict(basis, d$age - age_center)
  initial <- predict(basis, d$baseline_age - age_center)
  centered <- sweep(initial, 2, as.numeric(predict(basis, 0)), "-")
  d[paste0("B0_", 1:3)] <- as.data.frame(centered)
  d[paste0("dB", 1:3)] <- as.data.frame(current - initial)
  list(data = d, basis = basis, baseline = baseline)
}

model_formula <- function(outcome, terms) {
  as.formula(paste(outcome, "~", paste(terms, collapse = " + "), "+ (1 | idno)"))
}

# ML fit with explicit checks; optionally remove only exactly redundant nuisance columns.
fit_lmm <- function(formula, data, weights = NULL, allow_redundancy = FALSE,
                    protected = character()) {
  data$idno <- factor(data$idno)
  frame <- model.frame(lme4::nobars(formula), data, na.action = na.fail)
  X <- model.matrix(lme4::nobars(formula), frame)
  rank <- qr(X)$rank
  dropped <- character()
  if (rank < ncol(X)) {
    if (!allow_redundancy) stop("Rank-deficient fixed-effect design; comparison not fitted.")
    # Exposure is retained first; nuisance columns can be removed only if redundant.
    order <- c(match(c("(Intercept)", protected), colnames(X)), seq_len(ncol(X)))
    order <- unique(order[!is.na(order)])
    keep <- integer()
    for (j in order) if (qr(X[, c(keep, j), drop = FALSE])$rank > length(keep)) keep <- c(keep, j)
    kept_names <- colnames(X)[keep]
    if (!all(protected %in% kept_names)) stop("Exposure is aliased.")
    reconstruction <- X[, keep, drop = FALSE] %*% qr.coef(qr(X[, keep, drop = FALSE]), X)
    if (max(abs(reconstruction - X)) > 1e-8) stop("Nuisance reduction changed the design span.")
    dropped <- setdiff(colnames(X), kept_names)
    manual_names <- paste0("fixed_", seq_along(keep))
    data[manual_names] <- as.data.frame(X[, keep, drop = FALSE])
    data$.response <- model.response(frame)
    formula <- as.formula(paste(".response ~ 0 +", paste(manual_names, collapse = "+"), "+ (1 | idno)"))
  }
  if (is.null(weights)) weights <- rep(1, nrow(data))
  if (length(weights) != nrow(data) || any(!is.finite(weights) | weights <= 0)) stop("Invalid weights.")
  data$.analysis_weight <- weights
  fit <- lmerTest::lmer(formula, data = data, weights = .analysis_weight,
    REML = FALSE, control = lme4::lmerControl(
      optCtrl = list(maxeval = 200000), check.rankX = "stop.deficient"))
  messages <- fit@optinfo$conv$lme4$messages
  serious <- messages[!grepl("boundary.*singular", messages, ignore.case = TRUE)]
  if (length(serious) || any(fit@optinfo$conv$opt != 0))
    stop("Mixed model did not converge; inspect diagnostics privately.")
  if (length(dropped)) attr(fit, "original_columns") <- setNames(kept_names, manual_names)
  attr(fit, "diagnostics") <- data.frame(n_observations = nobs(fit),
    n_participants = dplyr::n_distinct(data$idno), rank = rank,
    fixed_columns = ncol(X), singular = lme4::isSingular(fit),
    removed_redundant_nuisance = paste(dropped, collapse = "; "))
  fit
}

fixed_results <- function(fit) {
  z <- as.data.frame(coef(summary(fit)))
  p <- grep("^Pr", names(z), value = TRUE)[1]
  out <- data.frame(term = rownames(z), beta = z[["Estimate"]], se = z[["Std. Error"]],
    p_value = if (is.na(p)) NA_real_ else z[[p]], row.names = NULL)
  map <- attr(fit, "original_columns")
  if (length(map)) out$term <- unname(map[out$term])
  dplyr::mutate(out, conf_low = beta - 1.96 * se, conf_high = beta + 1.96 * se)
}

exposure_result <- function(fit, term) {
  out <- dplyr::filter(fixed_results(fit), .data$term == !!term)
  if (nrow(out) != 1) stop("Exposure coefficient unavailable.")
  dplyr::mutate(out, n_observations = nobs(fit),
    n_participants = unname(lme4::ngrps(fit)[[1]]))
}

# Fit a nested reduced model by removing exact columns of the full fixed design.
drop_columns_lrt <- function(full, data, remove) {
  X <- lme4::getME(full, "X")
  if (!length(remove) || any(!remove %in% colnames(X))) stop("Invalid LRT columns.")
  X <- X[, setdiff(colnames(X), remove), drop = FALSE]
  nm <- paste0("lrt_", seq_len(ncol(X)))
  data[nm] <- as.data.frame(X)
  data$.lrt_response <- model.response(model.frame(full))
  reduced <- fit_lmm(as.formula(paste(".lrt_response ~ 0 +",
    paste(nm, collapse = "+"), "+ (1 | idno)")), data,
    weights = weights(full))
  ll1 <- logLik(full); ll0 <- logLik(reduced)
  df <- attr(ll1, "df") - attr(ll0, "df")
  statistic <- 2 * as.numeric(ll1 - ll0)
  if (df <= 0 || statistic < -1e-6) stop("Invalid nested model comparison.")
  list(table = data.frame(LR = max(0, statistic), df = df,
    p_value = pchisq(max(0, statistic), df, lower.tail = FALSE)), reduced = reduced)
}

# Marginal fixed-effect design: one equally weighted profile per participant.
age_design <- function(fit, profiles, basis, age, baseline_age = 55, modifier = NULL, group = NULL) {
  nd <- profiles
  nd$age <- age
  nd$baseline_age <- baseline_age
  if (!is.null(modifier)) nd[[modifier]] <- factor(group, levels = levels(profiles[[modifier]]))
  nd <- expanded_age(nd, basis, dplyr::distinct(nd, idno, baseline_age))$data
  X <- model.matrix(delete.response(terms(lme4::nobars(formula(fit)))), nd,
    contrasts.arg = attr(lme4::getME(fit, "X"), "contrasts"))
  X[, names(lme4::fixef(fit)), drop = FALSE]
}

contrast_ci <- function(fit, L) {
  beta <- lme4::fixef(fit); V <- as.matrix(vcov(fit))
  estimate <- as.numeric(L %*% beta)
  se <- sqrt(pmax(0, rowSums((L %*% V) * L)))
  data.frame(estimate = estimate, se = se, lower = estimate - 1.96 * se, upper = estimate + 1.96 * se)
}

age_curve <- function(fit, profiles, basis, ages, baseline_age = 55, modifier = NULL, group = NULL,
                      transform = c("identity", "CASI", "DSC", "DS"), rate = FALSE) {
  transform <- match.arg(transform)
  inv <- switch(transform, identity = function(x) x, CASI = function(x) exp(-0.97 + 0.29*x),
    DSC = function(x) 50.98 + 18.06*x, DS = function(x) 15.44 + 4.47*x)
  deriv <- switch(transform, identity = function(x) rep(1, length(x)),
    CASI = function(x) 0.29*exp(-0.97+0.29*x), DSC = function(x) rep(18.06, length(x)),
    DS = function(x) rep(4.47, length(x)))
  beta <- lme4::fixef(fit); V <- as.matrix(vcov(fit))
  at <- function(a) {
    X <- age_design(fit, profiles, basis, a, baseline_age, modifier, group)
    eta <- as.numeric(X %*% beta)
    list(estimate = mean(inv(eta)), gradient = colMeans(X * deriv(eta)))
  }
  dplyr::bind_rows(lapply(ages, function(a) {
    if (!rate) p <- at(a) else {
      hi <- at(a+0.001); lo <- at(a-0.001)
      p <- list(estimate = (hi$estimate-lo$estimate)/0.002,
        gradient = (hi$gradient-lo$gradient)/0.002)
      check <- (at(a+0.0005)$estimate-at(a-0.0005)$estimate)/0.001
      if (abs(check-p$estimate) > 1e-7) stop("Derivative step-size check failed.")
    }
    se <- sqrt(max(0, as.numeric(t(p$gradient) %*% V %*% p$gradient)))
    data.frame(age = a, estimate = p$estimate, se = se,
      lower = p$estimate-1.96*se, upper = p$estimate+1.96*se)
  }))
}

support_counts <- function(d, ages) {
  visits <- dplyr::distinct(d, idno, age)
  spans <- visits |> dplyr::group_by(idno) |>
    dplyr::summarise(first = min(age), last = max(age), n = dplyr::n(), .groups = "drop")
  dplyr::bind_rows(lapply(ages, function(a) data.frame(age = a,
    nearby = dplyr::n_distinct(visits$idno[abs(visits$age-a) <= 2.5]),
    spanning = sum(spans$n >= 2 & spans$first <= a & spans$last >= a))))
}

longest_run <- function(values, keep) {
  if (!any(keep)) stop("No adequately supported consecutive age grid.")
  r <- rle(keep); ends <- cumsum(r$lengths)
  j <- which.max(ifelse(r$values, r$lengths, 0))
  values[seq.int(ends[j]-r$lengths[j]+1, ends[j])]
}

scale_profiles <- function(x) {
  s <- apply(x, 1, sd)
  if (any(!is.finite(s) | s <= 0)) stop("Constant/non-finite trajectory profile.")
  sweep(sweep(x, 1, rowMeans(x), "-"), 1, s, "/")
}

cluster_profiles <- function(x, k = adopted_clusters) {
  hc <- hclust(dist(x, method = "euclidean"), method = "ward.D2")
  groups <- cutree(hc, k)
  if (k == 2 && sum(groups == 2) > sum(groups == 1)) groups <- 3L-groups
  scores <- dplyr::bind_rows(lapply(cluster_candidates, function(j) {
    if (j >= nrow(x)) return(NULL)
    data.frame(k = j, mean_silhouette = mean(cluster::silhouette(cutree(hc, j), dist(x))[, 3]))
  }))
  list(tree = hc, assignment = groups, silhouette = scores)
}

ess <- function(w) sum(w)^2/sum(w^2)
truncate_weights <- function(w) {
  q <- quantile(w, c(0.01, 0.99), type = 7, names = FALSE)
  list(weights = pmin(pmax(w, q[1]), q[2]), lower = q[1], upper = q[2])
}
weight_summary <- function(w) data.frame(n = length(w), mean = mean(w), sd = sd(w),
  median = median(w), q1 = unname(quantile(w, .25)), q3 = unname(quantile(w, .75)),
  minimum = min(w), maximum = max(w), ESS = ess(w))

checked_glm <- function(formula, data) {
  fit <- glm(formula, data = data, family = binomial(), na.action = na.fail)
  if (!fit$converged || anyNA(coef(fit)) || any(!is.finite(coef(fit))))
    stop("Logistic model did not converge or has aliased coefficients.")
  fit
}

# Separate follow-up observation models within the eligible E5 paired population.
observation_ipw <- function(scaffold, protein_long) {
  check_unique(scaffold, c("idno", "window"))
  baseline <- dplyr::filter(scaffold, window == 5)
  if (any(!scaffold$idno %in% baseline$idno)) stop("Follow-up rows lack eligible E5 pairing.")
  pc_data <- protein_long |> dplyr::filter(exam == 5, idno %in% baseline$idno) |>
    dplyr::select(idno, Assay, protein_z) |>
    tidyr::pivot_wider(names_from = Assay, values_from = protein_z)
  pc_data <- pc_data[match(baseline$idno, pc_data$idno), ]
  M <- as.matrix(dplyr::select(pc_data, -idno))
  if (anyNA(M) || ncol(M) < 2) stop("Complete E5 proteomics required for PCA.")
  pca <- prcomp(M, center = FALSE, scale. = FALSE)
  variance <- data.frame(PC = paste0("PC", seq_along(pca$sdev)),
    proportion = pca$sdev^2/sum(pca$sdev^2))
  variance$cumulative <- cumsum(variance$proportion)
  n_pc <- which(variance$cumulative >= .5)[1]
  if (is.na(n_pc)) n_pc <- min(5, ncol(pca$x))
  n_pc <- max(2, min(5, n_pc, ncol(pca$x)))
  pc_names <- paste0("PC", seq_len(n_pc))
  baseline[pc_names] <- as.data.frame(pca$x[, seq_len(n_pc), drop = FALSE])
  numerator <- reformulate(c("age", core_covariates), response = "observed")
  denominator <- reformulate(c("age", biomarker_covariates, "GCC_z_overall", pc_names), response = "observed")
  rows <- list(dplyr::transmute(baseline, idno, window = 5,
    p_numerator = 1, p_denominator = 1, weight_raw = 1, weight = 1))
  models <- list(); results <- list(); diagnostics <- list()
  for (visit in c(6, 7)) {
    d <- baseline
    d$observed <- as.integer(d$idno %in% scaffold$idno[scaffold$window == visit])
    den <- checked_glm(denominator, d); num <- checked_glm(numerator, d)
    pn <- pmin(pmax(predict(num, type = "response"), .001), .999)
    pd <- pmin(pmax(predict(den, type = "response"), .001), .999)
    w <- pn[d$observed == 1]/pd[d$observed == 1]
    trunc <- truncate_weights(w)
    rows[[length(rows)+1]] <- data.frame(idno = d$idno[d$observed == 1], window = visit,
      p_numerator = pn[d$observed == 1], p_denominator = pd[d$observed == 1],
      weight_raw = w, weight = trunc$weights)
    models[[as.character(visit)]] <- list(numerator = num, denominator = den)
    results[[as.character(visit)]] <- dplyr::bind_rows(
      dplyr::mutate(broom::tidy(num), model = "numerator"),
      dplyr::mutate(broom::tidy(den), model = "denominator")) |> dplyr::mutate(window = visit)
    diagnostics[[as.character(visit)]] <- dplyr::bind_rows(
      dplyr::mutate(weight_summary(w), version = "Before truncation"),
      dplyr::mutate(weight_summary(trunc$weights), version = "After truncation")) |>
      dplyr::mutate(window = visit, lower_cutoff = trunc$lower, upper_cutoff = trunc$upper)
  }
  diagnostics[["5"]] <- dplyr::bind_rows(lapply(c("Before truncation", "After truncation"),
    function(v) dplyr::mutate(weight_summary(rep(1, nrow(baseline))), version = v, window = 5)))
  list(weights = dplyr::bind_rows(rows), models = models, pca = pca,
    pca_variance = variance, n_pc = n_pc, model_results = dplyr::bind_rows(results),
    diagnostics = dplyr::bind_rows(diagnostics), baseline = baseline)
}

domain_colors <- c("Amyloid & Tau Pathologies" = "#1B9E77", "Synuclein & Synaptic" = "#D95F02",
  "Vascular & Metabolism" = "#7570B3", "Neurodegeneration" = "#E7298A", "Inflammation" = "#66A61E")
label_biomarker <- function(x) {
  x <- gsub("BD[-_]pTau[-_]?", "BD-p-tau", x)
  x <- gsub("pTau[-_]?", "p-tau", x)
  x[x == "NEFL"] <- "NfL"
  x[tolower(x) == "abeta42_40_ratio"] <- "A\u03b242/A\u03b240"
  x
}
save_figure <- function(p, name, width = 7, height = 5) {
  ggplot2::ggsave(file.path(output_dir, "figures", paste0(name, ".png")), p,
    width = width, height = height, dpi = 600, bg = "white")
  ggplot2::ggsave(file.path(output_dir, "figures", paste0(name, ".pdf")), p,
    width = width, height = height, device = grDevices::cairo_pdf, bg = "white")
}
volcano <- function(results, domains, xlab, by_domain = FALSE) {
  d <- dplyr::left_join(results, domains, by = c("Assay" = "protein_name"))
  if (anyNA(d$domain) || any(!d$domain %in% names(domain_colors))) stop("Incomplete five-domain mapping.")
  d$color_group <- ifelse(d$q_value < .05, d$domain, "Non-significant")
  d$label <- ifelse(d$q_value < .05, label_biomarker(d$Assay), "")
  p <- ggplot2::ggplot(d, ggplot2::aes(beta, -log10(p_value), color = color_group)) +
    ggplot2::geom_point(size = 1.8) + ggplot2::geom_vline(xintercept = 0, linetype = 3) +
    ggrepel::geom_text_repel(ggplot2::aes(label = label), size = 2, max.overlaps = Inf, seed = 1) +
    ggplot2::scale_color_manual(values = c(domain_colors, "Non-significant" = "gray70"),
      limits = c(names(domain_colors), "Non-significant"), drop = FALSE) +
    ggplot2::labs(x = xlab, y = expression(-log[10](italic(P))), color = "Domains of significant biomarkers") +
    ggplot2::theme_classic(base_size = 7, base_family = "sans")
  if (by_domain) p <- p + ggplot2::facet_wrap(~domain, scales = "fixed") +
    ggplot2::theme(legend.position = "none")
  p
}
write_results <- function(tables, filename) {
  writexl::write_xlsx(tables, file.path(output_dir, filename))
}
