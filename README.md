# Seizure diary framework

An R workflow for investigating trial eligibility and interpreting changes in seizure frequency using longitudinal diaries. It implements the analytical sequence in Figure 1 of the SCN8A case study. It accepts data from other populations and diary platforms. The example uses only simulated participants.

**Start with the trial question.** How different are participants' long-term burdens? What can short diary windows tell us about those groups? How large a rate difference might appear under a stable rate? Does the ordering of days carry additional information after allowing for rate shifts?

The workflow estimates groups and reference distributions from the supplied cohort. It supplies no validated eligibility rule, treatment effect, responder threshold or optimal baseline duration.

## Quick start

Open `seizure-diary-framework.Rproj` in RStudio, or start R in this directory with project startup enabled. Allow the project profile to bootstrap renv, then run

```r
renv::restore()
source("run_example.R")
```

Confirm the installation prompt if shown. Open `output/example/demo/burden_summary.csv` and `classification.pdf` first. Expect 18 synthetic participants, three groups and three model families evaluated at three window lengths. The example runs all modules. **Demo p-values, adjusted tests and reference quantiles are for software checks only.** Every table includes the mode and each figure labels it.

Use R 4.3.0 with recommended packages for the tested environment. The lockfile records the package versions available on the analysis machine, including glmnet 4.1-7, cluster 2.1.4 and MASS 7.3-60. The exact historical submission environment was not archived. First use requires CRAN access or an appropriately populated cache. Older packages may require compilation. Use matching Rtools on Windows, Xcode command line tools and an R-compatible Fortran compiler on macOS, or C/C++ and Fortran compilers, make and R development headers on Linux. Allow space for RcppEigen and Matrix builds. If startup profiles are disabled, first run `source("renv/activate.R")`.

## Use another cohort

1. Review the [Excel dictionary](docs/data_dictionary.xlsx) or [CSV dictionary](docs/data_dictionary.csv). Prepare a private folder containing `diary.csv` and optionally `predictors.csv`. Use pseudonyms. Keep the linkage key elsewhere.
2. Check diary coverage against a source that can distinguish observed days from missing entries. Use one continuous verified interval per participant. Specify the interval selection rule before examining outcomes.
3. Run a demo in a new output folder, inspect exposure and counts, then run full mode. Use a distinct output root per analysis so older files from other modules cannot be confused with current results.

```r
source("run_analysis.R")
run_analysis("data", mode = "demo", output = "output/pilot")
run_analysis("data", mode = "full", output = "output/pilot")
run_analysis("data", modules = c("burden", "changes"), output = "output/sensitivity")
# Full study settings on the synthetic records
run_analysis("example_data", mode = "full", output = "output/example")
```

### Minimum diary

```csv
patient_id,date,count
SYN101,2040-01-09,0
SYN101,2040-01-10,3
SYN101,2040-01-11,1
```

These rows illustrate the schema only. The bundled example provides enough follow-up for analysis. A zero explicitly means an observed seizure-free day. A blank count or a gap between the first and last date stops analysis. A missing day at either end cannot be detected, so verify both endpoints independently. Do not compress time across gaps.

For individual events, use one row with count 1 per event, including repeated dates. Never combine a daily total with event rows for the same day. Include a zero row for each observed day with no events. Optional columns are `time`, `type`, `duration` and `during_sleep`. Use local diary dates and 24-hour clock times without offsets. The analysis treats these as a fixed clock without daylight-saving shifts. It cannot identify duplicate event submissions. Reconcile duplicates and classify events before export.

The optional baseline file has one row per participant, with `patient_id` and prespecified numeric or categorical predictors. Supply at least two design columns for glmnet. Exclude identifiers, post-baseline information, free text and outcomes. Numeric category codes are treated as continuous unless converted to text labels. Omit this file for diary-only analysis.

## Figure 1 and principal outputs

| Module | Trial question and output | Required analysis |
|---|---|---|
| `burden` | Compare normalized monthly means, variability and zero-month fractions in `burden_all_assignments.csv`. Inspect `burden.pdf` and silhouette scores. | Monthly exposure |
| `classification` | Compare participant accuracy and log loss in `classification_performance.csv` with window metrics, confusion counts and `classification.pdf`. | Burden groups |
| `changes` | Inspect `segments.pdf`, selected boundaries in `changes_all_change_points.csv`, fixed-window summaries and the lower-penalty sensitivity run. | Weekly counts and exposure |
| `simulation` | Examine maximum split differences and zero transitions by group in `simulation_reference.csv` and `variation.pdf`. | Burden and weekly dispersion |
| `recurrence` | Compare seizure-day risks after exposed and unexposed periods in `daily_recurrence.csv` and `recurrence.pdf`. | Primary segments |
| `episodicity` | Inspect event clumps and gap sensitivities in `daily_episodicity.csv`, `daily_clumps.csv` and `episodicity.pdf`. | Scope-specific segments |
| `periodicity` | Inspect the lag heatmap in `lags.pdf` and the participant maximum tests in `daily_periodicity.csv`. | Primary segments |

The runner computes prerequisites automatically. Simulations use dispersion estimates from the segmentation pipeline but scan the whole series independently. See [methods and adaptations](docs/methods.md) for the statistical details. Outputs also include the applied configuration, run settings, observation intervals and session information. These files can contain participant-level data or system paths. Keep them private.

## Settings and checks

Edit [config.R](config.R) before running. The first penalty is primary. The remaining penalties apply to the all-event sensitivity analysis. Type labels must match exactly. Use `TYPE_SCOPES <- character()` to disable subsets. Inspect the predictor list before interpreting a combined model.

| Resampling per eligible unit | Demo | Full |
|---|---:|---:|
| Local bootstrap per boundary | 19 | 500 |
| Stable-rate series per participant | 50 | 2,000 |
| Recurrence and autocorrelation permutations, each | 19 | 1,000 |
| Clump permutations per scope | 19 | 10,000 |

Full mode is the default for `run_analysis()`. It can take several minutes or longer. The number of weekly intervals drives segmentation cost. Classification expands event rows across overlapping windows, so large diaries can require substantial memory.

```r
source("tests/check.R")
source("run_example.R")
source("tests/integration.R")
```

Regenerate the bundled CSVs with `source("example_data/generate.R")` from the project root. This overwrites only the two synthetic inputs. See [verification notes](docs/verification.md).

## Prospective studies

Before enrollment, harmonize seizure definitions, training and reporting prompts across sites. Collect explicit daily completion, changes of reporter, treatment changes and diary interruptions. Prespecify eligibility rules, usable exposure, predictors available at enrollment, candidate windows and the endpoint. Report exclusions and compare reporting consistency across sites and time.

Use longitudinal data to develop the analysis and reserve an independent cohort for validation. For a prospective enrollment question, freeze the preprocessing and prediction rule, use a **single pre-enrollment window**, and evaluate against separately defined follow-up. Measure baseline-rate precision separately. The demonstration refits on each cohort and averages rolling predictions. Applying it at a new site assesses reproducibility of the workflow. Testing a frozen model requires a separate validation protocol. Reassess group separation, classification performance and reference distributions locally before considering trial use.

## Troubleshooting

- **Restore fails** — Check R version, network access, compiler availability and `renv::status()`. Restart R from the project root after installation.
- **Few profiles or classes** — PAM requires more than three participants and at least three distinct profiles. Each outer training set needs every class and enough windows for at least three inner folds. Check class balance and follow-up. Run other modules separately if these requirements fail.
- **No eligible simulations** — A participant needs an event, usable dispersion and a valid split with at least four weekly bins and 28 observed days on both sides.
- **Blank tests** — Review `analysis_status`, `theta_status`, valid replicate counts and denominators. Zero events, constant series or unavailable comparison days can make a test undefined. A missing test is not evidence of no effect.
- **Unexpected results** — Check `input_exposure.csv`, monthly totals, exact type spelling and the run mode. Rerunning a module replaces its own named files. Only use outputs from a completed run.

## Citation

Smelser K, Hammer MF. Seizure patterns within changing rates. An analytical framework for electronic seizure diaries in pediatric epilepsy trial design. [Journal, year, DOI]. Companion software, *Seizure diary framework*, [release tag and permanent archive DOI]. Record the software version, R session and configuration used in any analysis.

The study's clinical records and private data-processing scripts are excluded. The synthetic example illustrates implementation and cannot recreate the published cohort estimates.
