# Additive linear mixed models: theta and alpha power

## 1. Workflow and rationale

```text
Reviewed cleaned EEG -> extract_theta_alpha_power.py
                     -> power_subject_condition_zone.csv
                     -> analyze_theta_alpha_mixed_additive.R
                     -> local model tables and manifest.csv
                     -> plot_theta_alpha_mixed_additive.py
                     -> local PNGs and plotting provenance
```

The previous statistical analysis of this protocol used `nlme::lme` in R
with a participant random intercept, additive condition and zone fixed
effects, and `varIdent` residual variances by zone. Use R again for this
model because `nlme` directly supports the same residual variance structure
and `emmeans` provides model-based marginal contrasts. Python continues to
handle EEG extraction and figures, preserving the current graphical style.
The two companion scripts explicitly refer to each other in their headers.

This stage changes the statistical model, not the final EEG features or
participant selection. The earlier R analysis used five conditions, a different
cohort, and a different PSD pipeline. Its condition labels are not interchangeable
with the current labels: old `REY Thinking` and `AUT Thinking` correspond to
the current marks 60 and 100. The present script uses only Resting (40),
REY (60) and AUT (100), exactly as in the current power ANOVAs. A comparison
with historical results needs to consider these differences separately.

## 2. Local execution

Keep both scripts in `D:/Doctorado/protocol2023/analisisFinal/Scripts/eeg_power`.
Each defines `BASE_DIR` at the top; change both if the project is relocated.
All input and output paths derive from that root. No EEG files are read or
modified, and no statistical outcomes are uploaded to GitHub.

1. In RStudio, open `analyze_theta_alpha_mixed_additive.R` and use **Source**.
   Alternatively run it with `Rscript` (if R is on `PATH`):

   ```powershell
   Rscript "D:/Doctorado/protocol2023/analisisFinal/Scripts/eeg_power/analyze_theta_alpha_mixed_additive.R"
   ```

2. When the R script finishes successfully, run the companion Python script
   in VS Code or PowerShell:

   ```powershell
   python "D:/Doctorado/protocol2023/analisisFinal/Scripts/eeg_power/plot_theta_alpha_mixed_additive.py"
   ```

Set `POWER_SCALE <- "log10"` (default) or `"linear"` in the R script only.
The Python script reads the exported scale. Both steps overwrite their
respective stable filenames under `Resultados/EEG/PotenciaBandas/Estadistica_Mixto_Aditivo`.
Run both after changing the scale; until the second step completes, old PNGs
may still be present. The plotting provenance records the R manifest hash
so one can verify that the figures belong to the current model tables.
Existing within-group and between-group ANOVA output folders are independent.

## 3. Inputs, model and statistical criteria

The R script reads `Resultados/EEG/PotenciaBandas/power_subject_condition_zone.csv`
(690 rows = 23 EEG participants × 3 conditions × 5 zones × 2 bands) and
`Protocolo2023_conducta.xlsx`, sheet `Hoja1` (25 participants). It uses exactly
the existing EEG statistical exclusions: 12 and 23 (EEG quality), 02 and 15
(REY outliers). Participants 01, 11 and 20 remain included. The resulting
balanced data set has 21 participants (13 Novelty, 8 Habituation) and
630 observations. Every participant contributes one value per condition,
zone and band, obtained from the preceding extraction's 12 five-second epochs.
No epoch or channel is considered an independent participant.

Fit four separate models, one per band and experimental group:

```r
nlme::lme(power ~ condition + zone,
          random = ~1 | participant,
          weights = nlme::varIdent(form = ~1 | zone), method = "REML")
```

Let `power` be the absolute band power in µV², or its base-10 logarithm
relative to 1 µV² (default), transformed after averaging the original power.
For subject i, condition c and zone z,

`Y_icz = mu + C_c + Z_z + b_i + e_icz`,

with independent participant intercepts `b_i ~ Normal(0, tau²)` and conditional
errors `e_icz ~ Normal(0, sigma_z²)`. One residual variance is estimated per
zone, with the reference SD and four estimated ratios. The only within-subject
covariance term is the random intercept; this structure assumes conditional
independence and a common condition effect across zones. There is no
condition-by-zone interaction, random slope or between-group contrast.

- Fit the full model by REML for fixed effects, variance parameters, residuals,
  estimated marginal means and contrasts.
- Fit the full and two reduced models by ML using the same observations and
  variance structure. Compare `condition + zone` versus `zone` (2 df), and
  versus `condition` (4 df), by likelihood-ratio tests with an approximate
  chi-square reference distribution. These test one main effect at a time.
- Estimate equal-weight marginal means for condition (over five zones) and
  zone (over three conditions). Use `emmeans` containment degrees of freedom
  and two-sided pairwise t contrasts: 3 condition plus 10 zone contrasts per
  model. Export estimates, SE, df, 95% confidence intervals and raw p values.
  No multiplicity adjustment is performed. Planned contrasts are exported
  regardless of omnibus significance; a nonsignificant result is not evidence
  of equivalence. A significant result in one group and a nonsignificant
  result in the other does not itself establish a group difference.
- Check numerical convergence, finite likelihoods, covariance-parameter
  uncertainty and a near-zero random intercept variance. Inspect normalized
  conditional residuals vs fitted values, normal Q-Q plots for normalized
  residuals and estimated random intercepts, and residual dispersion by zone.
  Export Shapiro–Wilk diagnostics for residuals and estimated random intercepts,
  plus a median-centered Levene-style diagnostic for normalized residuals.
  These p values are screening diagnostics, not exact independent-observation
  tests; estimated residuals and BLUPs are dependent/shrunken. The SD for each
  zone and plots help assess the residual variance model. With only 13 and 8
  subjects, inference from likelihood ratios and containment df is approximate;
  review flagged models before interpretation. Do not automatically discard
  observations, change the scale, or select an alternative model based on p.

The primary inference is the specified mixed model. To evaluate the impact of
the statistical model, compare it with the current ANOVA on the same cohort,
band, condition definitions and scale. A difference in p values alone is not
a justification to prefer either model.

## 4. Model outputs and figure inputs

All tables below are written by the R script as CSV, with UTF-8 encoding. Each
successful R run replaces the tables, then writes `manifest.csv` with file
MD5 checksums last. The Python plotter validates the manifest, row counts,
factor labels, contrast order and descriptive statistics before drawing.

| File | Dimensions/contents |
| --- | --- |
| `models.csv` | 4 rows: model size, likelihood/AIC/BIC, convergence, variance structure |
| `effects.csv` | 8 rows: two main effects × four models, ML LRT, df, p raw |
| `fixed_effects.csv` | 28 rows: seven treatment-coded coefficients per model |
| `emmeans.csv` | 32 rows: 3 condition + 5 zone EMMs × four models, estimates, SE, df, 95% CI |
| `comparisons.csv` | 52 rows: 3 condition + 10 zone EMM contrasts × four models |
| `diagnostics.csv` | 4 rows: residual and random intercept diagnostics, warnings, review flag |
| `residuals.csv` | 630 rows: one observation with fitted, response and normalized residual |
| `random_intercepts.csv` | 42 rows: one conditional random intercept per subject-band |
| `zone_variances.csv` | 20 rows: estimated residual SD/variance and normalized residual SD by zone/model |
| `participant_marginals.csv` | 336 rows: 21 × 2 × (3 + 5) observed subject marginal values |
| `descriptives.csv` | 32 rows: observed marginal mean, SD, SEM and n |
| `exclusions.csv` | 4 rows: excluded ID, group, reason |
| `versions.csv` | 4 rows: R and package versions as actually installed |
| `run_info.csv` | 9 rows: scale, model, alpha, paths, MD5 hashes and UTC execution time |
| `session_info.txt` | Full R session information |
| `manifest.csv` | 15 rows: filename and MD5 for all R exports above |

For the eight inference figures, bars show observed marginal means ± SEM
across participants, and the black swarm dots are individual participant
averages on the chosen scale. Marginalization in these descriptive bars is
an equal-weight arithmetic average of the other factor's observed cells.
The displayed raw p values are the **model-based** EMM contrasts, which
may not equal a test on the descriptive means when the model weights zones
differently. The numerical EMM estimates and their confidence intervals
are available in `emmeans.csv`. Condition plots show three brackets; zone
plots show all ten p values in a compact triangle below the five bars. Each
plot also displays its global ML LRT. Both groups share y limits for each
band and marginal factor. Four further PNGs show the diagnostics, not
additional hypothesis tests. English labels, the `cmocean.cm.curl` palette
(Novelty 0.27, Habituation 0.92), black nonoverlapping participant dots,
and PNG at 300 dpi are retained. Python records its actual versions and
figure hashes in `plot_environment.json`.

## 5. Functions, inputs and outputs

### R: `analyze_theta_alpha_mixed_additive.R`

| Function | Input | Output |
| --- | --- | --- |
| `check` | Logical predicate, message | Invisible NULL or error |
| `participant_id` | N recording stems/IDs | N two-digit string IDs |
| `load_data` | Two paths | 630 validated rows, four exclusions |
| `fit_model` | N × 15 observations, formula, estimation method | One lme object, warning text |
| `likelihood_test` | Two nested ML models, effect | One LRT row |
| `model_marginals` | REML model, factor, K levels | K EMM rows and K(K−1)/2 contrasts |
| `observed_marginals` | N × 15 group/band observations | N × 8 participant marginal rows and eight descriptive rows |
| `shapiro_diagnostic` | Numeric vector | Two diagnostics (W and p) |
| `diagnose_model` | REML model, N × 15 data, warnings | One diagnostic row, N × 15 residuals, N intercepts, five variances |
| `analyze_model` | N × 15 group/band rows, group and band | Named list of eleven result tables |
| `write_outputs` | Combined tables | Local CSVs, session info and manifest |
| `main` | Local settings and paths | Four model fits and complete local outputs |

### Python: `plot_theta_alpha_mixed_additive.py`

| Function | Input | Output |
| --- | --- | --- |
| `digest` | File path | MD5 string |
| `load_exports` | R output folder | Validated tables, scale, manifest MD5 |
| `select` | Table, group, band, optional factor | Matching rows |
| `p_label` | Numeric p value | String |
| `common_limits` | Marginal values and descriptives, band and factor | Two shared axis bounds |
| `plot_marginal` | Tables, group, band, factor, scale, path | One PNG: N × K values (K=3 or 5) and contrasts |
| `qq_panel` | Axis, N values, color, label | Q-Q plot on the supplied axis |
| `plot_diagnostics` | Tables, group, band, path | One four-panel PNG |
| `main` | Local root and R manifest | Twelve PNGs and Python environment JSON |

## 6. Dependencies and reproducibility

R: a recent R 4.x installation, packages `nlme`, `emmeans`, `readxl`. Install
missing packages in the local R console before sourcing the script:

```r
install.packages(c("nlme", "emmeans", "readxl"))
```

The historical R/package versions were not recorded in the provided script.
The actual R version and package versions of each new execution are saved in
`versions.csv` and `session_info.txt`; no package is silently installed or
upgraded by the analysis. See the official [nlme varIdent documentation](https://stat.ethz.ch/R-manual/R-devel/library/nlme/help/varIdent.html)
and [emmeans model documentation](https://rvlenth.github.io/emmeans/articles/models.html).

Python: Python 3.10+, NumPy, pandas, SciPy, Matplotlib, seaborn, cmocean.
The local environment previously recorded Python 3.10.7, NumPy 2.2.6,
pandas 2.2.2, SciPy 1.15.3, Matplotlib 3.10.3, seaborn 0.13.2 and
cmocean 4.0.3. The plotter records actual versions at runtime.
No participant data, result tables, or PNGs are committed to the repository.

Verification: the Python script compiled and a synthetic full-size export
fixture generated twelve readable PNGs; the manifest rejected a modified
input. A temporary substitute colormap was used only for verification because
cmocean was not installed in the verification environment. R was not installed
there, so the R implementation was reviewed statically against the documented
`nlme` and `emmeans` interfaces; its first execution and diagnostic review must
take place on the local computer. No participant analysis was executed here.
