# CNS Biomarker Aging and Cognitive Performance

This repository presents the analysis code used to study cognitive aging,
plasma CNS biomarker aging, and associations between their age-adjusted
deviations in the Multi-Ethnic Study of Atherosclerosis (MESA).

The scripts document the analyses performed for the manuscript. Participant-level
data, fitted models, and analysis results are not included.

## Workflow

| Section | Script | Analyses |
| --- | --- | --- |
| Longitudinal modeling of cognitive performance | `01_cognitive_aging.R` | Mixed-effects models of GCC, CASI, Digit Symbol Coding, and Digit Span; predicted trajectories, rates of cognitive change, and GCC subgroup analyses. |
| Longitudinal modeling and clustering of biomarker trajectories | `02_biomarker_aging_and_clustering.R` | Mixed-effects models of 129 CNS biomarkers; predicted age-related trajectories, hierarchical clustering, and bootstrap assessment of cluster stability. |
| Derivation and analysis of age-adjusted deviations | `03_cognition_biomarker_age_gap.R` | Age-adjusted cognitive and biomarker deviations; inverse probability of observation weighting; associations between biomarker deviations and cognitive deviations. |
| Sensitivity and secondary analyses | `04_sensitivity_secondary.R` | Conventional observed-level models, change-by-change analyses, paired p-tau comparisons, selection-weighting analyses, baseline-only analyses, dementia exclusions, and subgroup analyses. |

Tables and figures are generated within the corresponding analysis scripts.

## Supporting Files

- `functions.R`: shared modeling, prediction, weighting, and plotting functions.
- `packages.R` and `renv.lock`: R package requirements and recorded versions.
- `config_template.R`: generic input and output settings, without real local paths.
- `PUBLIC_RELEASE_CHECKLIST.md`: checks to complete before publication.

## Restricted Inputs

The analyses used three types of prepared input:

- **Cognitive assessments:** one record per participant and visit at Exam 5,
  Exam 6, MIND-A, or Exam 7, including age, assessment timing, cognitive test
  scores, validity indicators, and covariates.
- **CNS biomarkers:** repeated Alamar measurements at Exams 5, 6, and 7,
  including biomarker names, NPQ values, assay kit, and covariates.
- **Biological domains:** a mapping of biomarkers to the five predefined domains:
  amyloid and tau pathologies, synuclein and synaptic, vascular and metabolism,
  neurodegeneration, and inflammation.

Covariates included gender, race/ethnicity, education, study site, kidney function,
obesity, hypertension, diabetes, and APOE epsilon4 carrier status. Biomarker
analyses additionally accounted for assay kit.

No actual or sample datasets are shared. Data preparation and participant-level
linkage scripts are not included. MESA participant-level data must be obtained
separately through the MESA Coordinating Center, subject to the applicable
approvals and data-use agreement.
