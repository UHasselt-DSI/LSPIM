# LSPIM final revision: code and numerical reference results

Code for **Longitudinal Probabilistic Index Models: Small-Sample Inference and Tests for Interaction**, by Stijn Jaspers, Johan Verbeeck and Olivier Thas.

This standalone R project contains the final simulation and data-analysis code, exact configurations, public shoulder data and compact numerical reference results. It contains **no manuscript text, LaTeX documents, article PDFs or pre-generated publication figures**. New results and plots are written locally to `output/`, which is excluded from Git.

## Run

Open `LSPIM_revision.Rproj`, or run these commands from this directory:

```sh
Rscript run.R setup       # Install missing R dependencies, if needed
Rscript run.R check       # Check R syntax and installed dependencies
Rscript run.R verify      # Check supplied reference values and configuration
Rscript run.R reproduce   # Refit shoulder analysis, generate plots, compare numerical results
```

In RStudio, use `source("run.R")`, then `run_revision("reproduce")`.

`reproduce` uses the supplied simulation summaries; it does **not** rerun the full simulations. `Rscript run.R shoulder` and `Rscript run.R plots` run its two stages separately. No LaTeX installation or manuscript file is required. Regenerated plots show the reference data; their page layout and filenames need not match the journal figures.

The numerical shoulder outputs are:

- `output/shoulder/Table_1.csv`: both panels of main Table 1.
- `output/shoulder/visit_effects.csv`: the separate six-visit treatment-effect family and simultaneous intervals.
- `output/shoulder/combined_contrasts.csv`: all 21 treatment-effect-constancy contrasts.
- `output/shoulder/model_coefficients.csv`: full coefficient output with explicitly unadjusted marginal tests.

`reference/shoulder/` holds the final revision values for comparison. Reproduction checks use numerical tolerances and the precision displayed in Table 1, because numerical integration can vary slightly across package versions.

## Simulations

Both null studies use four visits, balanced groups, complete follow-up and total sample sizes **16, 18, 20, 24, 26, 30, 40, 50 and 60**, with **10,000 datasets per sample size** and seed 1. The generators are Gaussian random-intercept (RI) and calibrated proportional-odds (PO). The exact settings are retained in `config/RI.*` and `config/PO.*`.

The power study compares the visit-versus-average, pairwise and combined single-step families under four Gaussian scenarios: gradual crossing effects, gradual non-crossing effects, delayed change, and final-visit change. It uses 10,000 datasets at each of the same nine sample sizes: **360,000 datasets in total**. Exact visit-specific target PIs are in `reference/power/population_treatment_PI.csv`.

`config/power_crossing.*` contains the original three scenarios; its filename does not mean all three cross PI = 0.50. `config/power_noncrossing.*` contains the added gradual non-crossing scenario. Keeping these two configurations preserves their original pattern-specific seed mapping. The two gradual profiles have identical differences between visit-specific logit-PIs but different overall PI levels; their comparison does not isolate crossing as a separate factor.

To rerun the full studies deliberately:

```sh
Rscript run.R typeI RI 10000 7
Rscript run.R typeI PO 10000 7
Rscript run.R power all 10000 7
```

The final two arguments are datasets per sample size and worker count. New simulation records and checkpoints go to `output/simulations/`, preserving `reference/`. The `all` power command combines the two configured jobs under `output/simulations/power/combined/`. Full runs are computationally substantial. Changing package versions, statistical sources or configurations can prevent checkpoint resumption; incompatible runs are not silently mixed.

To run the additional finite-sample LSPIM global Wald test for all four profiles, use `Rscript run.R power_wald all 10000 7`. It reuses the saved designs, replicate seeds, PGEE fit and Ford–Westgate covariance, and uses an `F(3, N-1)` reference at nominal 5%. Its results and checkpoints are written to `output/simulations/power_wald/`. The compact summary is in `reference/power/global_wald_summary.csv`. The rejection rates use the nominal cutoff and are conditional on a computable test.

Power uses valid tests, with exclusion counts supplied. The original numerical integration and near-threshold refinement rules are retained in `R/power_study.R`. Raw simulation records and large integration-warning logs are not distributed here.

The unchanged historical null engine retains benchmark/validation routines, including nparLD calculations. Those benchmark results were not reported in the revised paper and have been excluded from the release's reference summaries and plotting workflow. They may still be present among raw outputs of a new null simulation. Lachin's reported benchmark is retained.

## Shoulder analysis

`data/shoulder_raw.csv` is the public `nparLD::shoulder` dataset; attribution is in `data/SOURCE.txt`. The code verifies this copy against the installed package data. All 41 patients (19 control, 22 suction) contribute six assessments. Pain scores are reversed for fitting so PI > 0.50 favours suction. The analysis is marginal, without baseline covariate adjustment.

Both manuscript panels use single-step multivariate-t inference with 40 degrees of freedom. The 21 constancy contrasts form one family; the six visit-specific tests of PI = 0.50 form a separate family. Holm is not used for this data analysis; it remains a comparator in the simulations.

## What is retained, and why

`FILE_PURPOSES.csv` gives the role of every distributed file. The folder has one R implementation directory, no duplicated publication exports, no pilot results and no large simulation archives.

- `R/`: statistical engines and the small execution, numerical-export, plotting and verification modules they require.
- `config/`: exact RDS inputs and readable R versions of all four saved configurations. Readable files are for inspection; RDS files preserve the exact numerical inputs used by the launcher.
- `data/`: the public input dataset and its attribution.
- `reference/`: final numerical summaries and comparison values, without manuscript prose.
- `provenance/`: package versions, statistical source hashes, file hashes and a fingerprint identifying the local submission bundle checked.
- `verification/`: concise results of the release and submission-consistency checks.

The statistical engines `R/LSPIM_revision_typeI.R` and `R/power_study.R` are unchanged from the final production run. The shoulder computations are retained, while article-formatting writers and manuscript-file dependencies were removed. Reported-method simulation values are identical to the corresponding final production values; only unused benchmark rows were omitted.

The consistency check used the local `Manuscript_Overleaf.zip` identified in `provenance/submission_baseline.json`. It checked main Table 1, every power-table entry, target PIs, supplementary shoulder results and the validated simulation assets. This establishes agreement with that bundle, not independent confirmation of what the journal received or any later Overleaf edits. Details are in `verification/submission_match.txt`.

Historical and validation package versions are recorded in `provenance/`. No historical dependency lockfile was available; `setup` installs missing packages rather than claiming an exact historical software environment. `verify` checks compact summaries and data, not omitted individual simulation records.

## Upload

Upload this folder's contents into a dedicated `final_revision/` directory in `UHasselt-DSI/LSPIM`, retaining the structure. Commit the files themselves rather than only the ZIP. Do not add a locally generated `output/` directory. Nothing has been published automatically.

After upload, download or clone the repository, enter `final_revision/`, then run `Rscript run.R check` and `Rscript run.R verify`. The prepared ZIP contains the same compact source/reference release as this folder.
