# CNS Biomarker Aging and Cognitive Performance

Analysis code for the MESA study of longitudinal cognitive performance, plasma
CNS-related biomarker trajectories, and associations between their age-adjusted
deviations. This release contains four numbered R scripts, shared functions,
configuration documentation, and a package lockfile. It contains **no study
data, sample data, fitted models, results, or participant-specific corrections**.

MESA participant-level data must be obtained separately through the **MESA
Coordinating Center**, subject to the applicable approvals and data-use agreement.
Access to this code does not provide permission to access or redistribute data.

## Workflow

| Order | Script | Analysis and outputs |
| --- | --- | --- |
| 1 | `01_cognitive_aging.R` | Expanded age models for GCC, CASI, Digit Symbol Coding, and Digit Span; age-only reference models; marginal curves, longitudinal rates, five-year contrasts, GCC subgroup tests; private workbook and model bundle. |
| 2 | `02_biomarker_aging_and_clustering.R` | Expanded adjusted and age-only models for 129 biomarkers; supported marginal level trajectories; Ward clustering, silhouette assessment, participant bootstrap, membership retention; private workbook and model bundle. |
| 3 | `03_cognition_biomarker_age_gap.R` | Pair cognition with biomarkers; estimate assessment-specific observation weights; standardize biomarker deviations; fit primary weighted deviation models; main and five-domain volcano plots; private workbook and weighted data/model bundle. |
| 4 | `04_sensitivity_secondary.R` | Conventional models, apparent-fit comparisons, change-by-change analyses, paired p-tau bootstrap, initial selection weighting, baseline-only/dementia-exclusion analyses, and subgroup models; private workbook, model bundle, volcano/scatter/forest figures. |

The first three scripts are the main analysis. Section 4 is complementary and
does not replace the primary observation-weighted deviation analysis. Figures
are generated within the corresponding scripts; there is no separate plotting
framework. Publication layout can be edited without changing model definitions.
The code reproduces analytical steps, not every historical manuscript-layout
revision, supplemental descriptive table, conference figure, or browser app.

## Run Locally

1. Use R **4.4.1**, the version used to prepare/check this release. Packages and
   transitive dependencies are recorded in `renv.lock`.
2. Install `renv` if necessary, then run `renv::restore()` from this directory in
   an approved environment with repository access. This requires network access
   and may require compilers for packages without compatible binaries.
3. Create a local `config.R` from `config_template.R`. Keep the real configuration
   private. Specify restricted input paths and an existing parent directory for
   `output_dir`. **Every input and output must be outside this code directory.**
4. Prepare the three input files described below within the secure environment.
   Their actual file names may differ from the generic template names.
5. Set the working directory to this release folder and run:

```r
source("01_cognitive_aging.R")
source("02_biomarker_aging_and_clustering.R")
source("03_cognition_biomarker_age_gap.R")
source("04_sensitivity_secondary.R")
```

`packages.R` checks dependencies without installing them. Section 2 performs 100
participant-bootstrap refits of the biomarker panel; Section 4 includes 1,000
paired participant-bootstrap draws for six p-tau models. These steps can take
substantial time. Optional Section 4 blocks can be disabled in the configuration;
report any deviations from the manuscript workflow. Seeds are fixed. Bootstrap
failures are reported rather than replaced by fabricated results.

**Environment caveat:** the installed `Rcpp` version was recorded as `1.1.1-1`
with unknown installation source. It has not been relabeled as a verified CRAN
installation. Its provenance and a clean lockfile restoration must be resolved
before claiming a fully restorable environment. Network restrictions prevented
a clean restoration test here. See the release checklist.

## Restricted Inputs

Only **analysis-ready** data are accepted. Dataset derivation, raw-data linkage,
ID corrections, QC decisions, outlier lists, covariate imputation code, and data
exports are deliberately not included. The following are schemas, not example
records. Do not add actual or synthetic data files to this repository.

### Cognition: One Row Per Participant and Examination

The input may be CSV or a data-frame RDS. Required fields:

| Field | Definition |
| --- | --- |
| `idno` | Private participant linkage key; treated as character. Never publish values. |
| `exam` | Numeric 5, 6, 6.5 (MIND-A), or 7. |
| `age` | Current age in years. |
| `exam_days` | Actual cognitive assessment time in days since the study's Exam 1 origin; required for interval analyses. |
| `cogvalid` | Harmonized common cognitive validity flag: 1 valid, otherwise excluded. Map the approved source validity indicator upstream. |
| `GCC` | Existing global cognitive composite before the additional pooled standardization in Section 1. |
| `logCASI` | Existing analysis log score, matching the original pipeline; do not invent a new CASI transformation. |
| `dsc`, `ds` | Original Digit Symbol Coding and Digit Span scores. |
| Core covariates | Defined below; prepared at the actual target cognitive visit. |
| `apoe_e4` | Optional for the selection sensitivity: genotype allele count 0, 1, or 2; missing remains missing. |
| `incident_dementia_through_exam7` | Optional for dementia-exclusion sensitivity: participant-level 0/1 indicator, consistent across records. |

Include valid-flagged GCC records with missing age in this input if they belong
to the existing GCC standardization reference: pooled GCC scaling occurs before
the model's age-availability restriction. Missing outcome values are handled
separately for each test. Do not include a `kit_sheet` field in the cognition file;
the paired assay supplies it.

### Biomarkers: One Row Per Participant, Examination, and Biomarker

Required fields: `idno`, `exam` (5/6/7 only), `age`, `Assay`, `protein_value`,
`kit_sheet`, and all core covariates at the biomarker visit. Values in
`protein_value` are original NPQ units, except that the derived A-beta42/40 marker
is **NPQ42 minus NPQ40**, still on the log-abundance scale. It is not an
exponentiated concentration ratio. Use the approved 129-marker panel, including
A-beta38 and the derived ratio, excluding separate A-beta40/A-beta42 exposures
and APOE4 as an exposure. Keep exact assay identifiers, including
`BD-pTau-181`, `BD-pTau-217`, `BD-pTau-231`, `pTau-181`, `pTau-217`, and `pTau-231`.

Inputs must already apply the final combined-kit rules (prefer the replacement
kit for repeat participant-examination measurements), sample-level outlier
exclusions, and approved linkage corrections. All biomarkers must share the
established complete eligible visit panel. The script stops if this contract is
violated instead of selecting a different sample or imputing proteins.

### Biological Domain Mapping

A private CSV or data-frame RDS with unique `protein_name` and `domain` fields,
covering every analytical marker exactly once. Include the derived ratio.
Use the approved five-domain mapping, not the separate eight-domain taxonomy:

- Amyloid & Tau Pathologies
- Synuclein & Synaptic
- Vascular & Metabolism
- Neurodegeneration
- Inflammation

The choice of original versus target-list-derived annotation must match the
specific manuscript figure/table. The later target-list annotation changes
VSNL1's domain; this release does not silently substitute one mapping for another.
Domain annotations do not change model estimates or fitted clusters.

### Core Covariates and Upstream Preparation

All three sections adjust for `gender`, `race`, `edu_r`, `site`, `egfr_binary`,
`obesity`, `hypertension`, `diabetes`, and `apoe_e4_carrier`. Sections 2-4 also
include `kit_sheet`. Plate is not included in the cognitive-aging model.
The exact category labels and reference levels are in `config_template.R`.
All race/ethnicity categories are retained. Keep supplied site/kit factor levels
consistent between inputs; the scripts do not rename or merge them.

Prepare covariates privately using the final analysis rules:

- Remove participants with prevalent dementia at Exam 5 before analysis.
  The approved event indicator and event days are compared with Exam 5 days.
  Unresolved dementia timing/status must be reported, not recoded as disease-free.
- Use observed target-visit disease status first. Diabetes codes 0/1 indicate no
  diabetes and 2/3 indicate diabetes. Hypertension retains existing positive status
  and adds systolic pressure >=130 or diastolic pressure >=80. For missing target
  disease status, use any available positive exam; otherwise any observed negative
  exam; otherwise the explicit `Missing` category.
- Impute BMI and continuous eGFR using target-examination medians before defining
  obesity (BMI >=30) and potential CKD (eGFR <60). MIND-A eGFR first uses available
  Exam 6 values. Preserve the approved education recovery/imputation rule.
- APOE carrier status is genotype-first (0 non-carrier; 1/2 carrier), supplemented
  only when genotype is missing by the approved participant-level Alamar-derived
  classification. The latter uses NPQ <5 versus >5 and majority across eligible
  measurements; unresolved ties/exact-threshold cases require explicit review.
  Use the prepared final variable; no participant-specific exceptions appear here.
- Keep an explicit `Missing` category where specified. Do not replace missing
  disease or APOE status with the reference group. Final covariates cannot contain
  unhandled NA values; the code stops rather than silently dropping observations.

## Statistical Specifications

### 1. Cognitive Performance

All adjusted and age-only models are random-intercept linear mixed models fitted
by maximum likelihood. There is **no linear-versus-spline selection** in the
current workflow. A single natural cubic spline basis with 3 df uses the preserved
internal knots at ages 68/76 and boundary knots at ages 53/105. Age is centered at
70. The same basis object is evaluated at current and baseline ages:

```text
B0 = B(baseline age) - B(70)
dB = B(current age) - B(baseline age)
outcome ~ B0_1 + B0_2 + B0_3 + dB1 + dB2 + dB3 + covariates + (1 | idno)
```

Baseline age is the age at the first eligible assessment of that outcome, not
necessarily Exam 5. GCC is standardized using the unweighted pooled mean and
sample SD of valid GCC records across exams. Model scales for components are
`(logCASI + 0.97)/0.29`, `(dsc - 50.98)/18.06`, and `(ds - 15.44)/4.47`.
Component figures/rates return to original test scales; CASI inverse-transforms
each profile before averaging, without residual/random-effect smearing. GCC
figures remain SD units.

Marginal fixed-effects curves fix baseline age at 55 and average over one equally
weighted first-eligible covariate profile per participant at every current age.
They are not observed follow-up of a cohort all starting at 55. Rates are
derivatives of the current-age contribution, checked with two finite-difference
step sizes. Confidence intervals use the full fixed-effect covariance matrix.
Main display support requires >=100 nearby participants within 2.5 years and
>=100 repeated participants spanning the age, within the longest supported run.

GCC modifier models are separate for gender, race/ethnicity, and APOE carrier
status. They contain modifier interactions with both B0 and dB. ML likelihood-ratio
tests remove (a) dB interactions only; (b) the modifier main effect plus B0
interactions; or (c) B0 interactions only. Exact fixed-design column subsets
preserve nesting and identical observations. Raw P values are reported for these
three prespecified modifiers. Group curves use the same pooled covariate profiles.
Subgroup rates require >=50 nearby and spanning participants within each group;
Missing APOE is omitted from plots, not automatically from model tests.

### 2. Biomarker Trajectories and Clustering

Standardize NPQ using each biomarker's pooled eligible Exam 5/6/7 observation mean
and sample SD. Baseline age is the first eligible biomarker assessment, defined
once across biomarkers. Fit adjusted and age-only expanded models with the same
spline specification as Section 1. There are no biomarker modifier analyses here.

Generate marginal **levels**, not annual-change profiles, on a 1-year attained-age
grid within 55-90, baseline age fixed at 55. Require >=100 repeated participants
spanning each adjacent interval and >=100 participants within 2.5 years of each
endpoint. Use the longest common supported interval run. Center and scale each
predicted level trajectory across age to mean zero/sample SD one, then compute
Euclidean distances and Ward's minimum-variance linkage (`ward.D2`). This second
standardization is for clustering only, not the y-axis of trajectory figures.

Evaluate silhouette widths for k=2-8 and report the preferred k. The adopted
manuscript partition is two clusters, with the larger cluster labeled 1. This is
an explicitly selected solution, not a claim that a different silhouette optimum
must always be ignored in new data.

Use 100 participant-bootstrap samples with replacement, retaining each drawn
participant's complete repeated observations and relabeling repeated draws as
different bootstrap clusters. Keep the original scales, spline basis, baseline
ages, prediction grid, and pooled prediction profiles fixed. Refit all biomarker
models and recluster. Report failures, best-match cluster Jaccard distributions,
and aligned membership retention. Jaccard percentile ranges are descriptive
bootstrap percentiles, not confidence intervals. Stable membership means the
reference assignment is retained in every successful replicate; claim 100/100
only when all 100 replicates succeeded. Variable membership is a stability group,
not a third fitted trajectory cluster.

### 3. Age-Adjusted Deviations and Observation Weights

Fit age-only expanded models separately in the full eligible cognitive and
biomarker samples, excluding all non-age covariates. Expectations use **fixed
effects only**, not conditional predictions containing participant random effects.
Deviation = observed standardized value minus its age-only expected value.
GCC deviation is not re-standardized to SD one.

The paired population must have eligible Exam 5 cognition and biomarkers.
Follow-up windows are Exam 6/MIND-A and Exam 7. At the midpoint, prefer valid
Exam 6 GCC; use MIND-A only if eligible Exam 6 GCC is unavailable, pairing it
with Exam 6 proteins while retaining MIND-A age/date/clinical covariates.
Partial/nonmonotone follow-up contributes available paired rows. Section 1 still
uses both Exam 6 and MIND-A when valid.

Observation IPW targets the eligible Exam 5 **paired analytic** population, not
the entire MESA cohort. Exam 5 weight is 1. For each follow-up window, estimate
separate logistic observation models using Exam 5 predictors only:

- Denominator: age, core covariates, kit, Exam 5 standardized GCC, and baseline
  proteomic PCs.
- Numerator: age and core covariates, excluding kit, GCC, and PCs.

PCA uses pooled-standardized Exam 5 protein values with `center=FALSE` and
`scale.=FALSE`, preserving the existing analysis implementation. Select at least
2 and at most 5 PCs, aiming for 50% cumulative variance. Both predicted
probabilities are clipped to [0.001, 0.999] before forming the numerator/denominator
ratio. Truncate stabilized weights at each follow-up window's empirical 1st/99th
percentiles over **observed participant-window rows**, not assay-duplicated rows.
Retain all observations; do not exclude participants or normalize weights again.
Weight summaries include effective sample size `(sum(w)^2)/sum(w^2)`.

Re-standardize each biomarker deviation using its unweighted pooled mean/sample
SD across all eligible paired analysis rows. Fit:

```text
GCC_gap ~ biomarker_gap_sd + core covariates + kit + (1 | idno)
```

Use observation weights, ML, lmerTest coefficient P values, Wald 95% intervals,
and Benjamini-Hochberg FDR across biomarkers. No extra age term is added to this
primary deviation model. Its coefficient describes age-adjusted deviations, not
raw protein change or an independently causal within-person effect.

### 4. Sensitivity and Secondary Analyses

- **Conventional observed-level model:** standardized GCC versus standardized
  biomarker, adjusting current and baseline age splines, core covariates, and kit;
  identical rows/observation weights. Apparent fixed-effect RMSE/MAE/R-squared
  compares predictions on the observed GCC scale. This is in-sample fit, not
  cross-validated performance or a cross-outcome AIC comparison.
- **Change-by-change:** consecutive available paired windows only (5-6, 6-7;
  5-7 only when the midpoint is absent). Regress GCC-deviation change on
  biomarker-deviation change, duration, starting age, and interval-start covariates
  including kit. Unweighted ordinary linear regression with participant-clustered
  HC1 covariance, cluster correction, t intervals/tests with G-1 df. Changes are
  not annualized. Additional outputs use NPQ-unit deviation changes and changes
  standardized *after* interval construction. FDR is across biomarkers for each
  version separately.
- **BD versus conventional p-tau:** paired participant-case bootstrap at sites
  181/217/231, 1,000 common draws across six primary deviation models. Explicit
  weighted refits preserve IPW; upstream deviations, scales, and weights stay
  fixed. Percentile intervals and null-centered two-sided paired bootstrap P
  values include the +1 correction. These three comparison P values are raw,
  not multiplicity-adjusted. Require >=95% valid paired replicates.
- **Initial selection weighting:** target valid-GCC Exam 5 participants from
  Section 1. Selection denominator includes age, core covariates, and Exam 5
  GCC; APOE here is genotype-only (Missing category), since protein-derived
  supplementation would encode selection. Numerator is intercept-only. Multiply
  by *untruncated* observation weights, with unit observation weights at Exam 5.
  Truncate the product once at pooled unique-assessment 1st/99th percentiles and
  apply at all assessments. Report positivity concerns.
- **Other existing checks:** exclusion of incident dementia through Exam 7;
  Exam 5-only observed-level and deviation regressions. The historical baseline
  observed-level specification has no extra age term; this is deliberately
  preserved rather than silently changed. Review its interpretation separately.
- **Subgroups:** primary FDR-significant biomarkers only; stratified weighted
  models for gender, all four race/ethnicity groups, and APOE. Pooled
  biomarker-deviation-by-modifier interactions use ML LRTs. BH correction is
  separate within each modifier across candidate biomarkers. Exactly redundant
  nuisance columns in strata may be reparameterized only after verifying the
  full fixed-design span is unchanged; never drop an aliased exposure.

All model-based intervals condition on estimated reference curves and weights
unless the specified bootstrap explicitly refits that stage. The code does not
claim to propagate all upstream uncertainty.

## Privacy and Reproducibility Checks

Only R scripts, Markdown documentation, `.gitignore`, and `renv.lock` belong in
this folder. Git ignores are a precaution, not a security boundary: never place
restricted data here, even temporarily. Locally generated RDS bundles contain
participant information and must stay in the private output directory.
Do not commit local `config.R`, saved workspaces, history, notebooks with executed
outputs, figures, logs, or spreadsheets. Inspect staged files and Git history,
not just the working directory, before publishing.

The release scripts passed syntax checks. Shared-basis evaluation, marginal GCC
and biomarker predictions, trajectory scaling/clustering, and the observation
weights were checked against saved local manuscript objects without copying
those objects into the release. A full end-to-end rerun using newly prepared
release inputs and a fresh dependency restoration has **not** been performed.
Complete `PUBLIC_RELEASE_CHECKLIST.md` before public upload.
