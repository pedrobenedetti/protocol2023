# Between-group linear mixed models: theta and alpha power

## Workflow and local execution

```text
Reviewed cleaned EEG -> extract_theta_alpha_power.py
                     -> power_subject_condition_zone.csv
                     -> analyze_theta_alpha_mixed_groups.R
                     -> local model CSVs + manifest.csv
                     -> plot_theta_alpha_mixed_groups.py
                     -> local PNGs + plot_environment.json
```

This analysis extends the separate-group additive models described in
[MIXED_ADDITIVE.md](MIXED_ADDITIVE.md). It tests the experimental-group effect
and its interaction with condition while accounting for repeated measurements
and zone. R fits models and calculates inferential results; Python only plots
the exported results. Both scripts refer to each other in their headers.

Place both scripts in `D:/Doctorado/protocol2023/analisisFinal/Scripts/eeg_power`.
Set the same `BASE_DIR` in both if the project is relocated. All paths derive
from that root. In the R script, `POWER_SCALE <- "log10"` (default) selects the
base-10 logarithm or set `"linear"` for untransformed absolute power. Python
reads the scale from R. `RUN_SENSITIVITY <- TRUE` (default) also fits the
extra random-intercept model described below; set `FALSE` to skip it.

1. Open `analyze_theta_alpha_mixed_groups.R` in RStudio and click **Source**,
   or use the local PowerShell terminal:

   ```powershell
   Rscript "D:/Doctorado/protocol2023/analisisFinal/Scripts/eeg_power/analyze_theta_alpha_mixed_groups.R"
   ```

2. Once R finishes, run the Python companion in VS Code or PowerShell:

   ```powershell
   python "D:/Doctorado/protocol2023/analisisFinal/Scripts/eeg_power/plot_theta_alpha_mixed_groups.py"
   ```

Outputs are under `Resultados/EEG/PotenciaBandas/Estadistica_Mixto_Grupos`,
separate from the prior ANOVAs and additive mixed models. A successful repeat
run replaces the stable filenames. R stages CSVs and writes the checksummed
manifest last; Python checks it before and after plotting and records the
manifest hash. R does not overwrite the existing PNGs until Python is run.
Do not commit data, result tables or figures to GitHub.

## Inputs and model

Same data and exclusions as the earlier power analyses: 690 rows in
`power_subject_condition_zone.csv` (23 EEG participants × 3 conditions × 5
zones × 2 bands) and 25 participants in `Protocolo2023_conducta.xlsx`, sheet
`Hoja1`. Exclude IDs 02 and 15 (REY outliers), 12 and 23 (EEG quality). Retain
01, 11 and 20. Final: 21 participants (13 Novelty, 8 Habituation), 630 rows,
315 per band. Each observation is one participant-condition-zone mean of
absolute power from 12 five-second epochs. No extra EEG processing or
outlier detection is performed. The log10 transform is applied after averaging
power, relative to 1 µV².

For each band fit the primary model by REML:

```r
nlme::lme(power ~ group * condition + zone,
          random = ~1 | participant,
          weights = nlme::varIdent(form = ~1 | zone), method = "REML")
```

`Y_igcz = mu + G_g + C_c + Z_z + (G*C)_gc + b_i + e_igcz`,
where independent participant intercepts have variance tau² and conditional
residuals have five zone-specific variances sigma_z². Group is a between-subject
factor; condition (Resting, REY, AUT) and zone are within-subject factors.
Participant identifiers are unique across groups. Zone is additive: no
interaction with zone, and the variance by zone is shared across groups and
conditions. The random intercept accounts for subject-level dependence, but
assumes the remaining conditional residuals are independent; inference is
approximate, especially with only 21 participants.

For the sensitivity analysis, use the exact same fixed effects and residual
structure but `random = ~1 | participant/condition`. The extra independent
random intercept for each participant-condition cell adds one variance
parameter, allowing the five zones in the same participant and condition to
share additional covariance. It is a parsimonious way of allowing subject
responses to vary across conditions, not an unrestricted random slope model.
Compare estimates, SE, p, residual diagnostics and REML AIC/BIC across both
variants. The primary inference always refers to the agreed primary model;
there is no automatic p-based model selection, and sensitivity disagreement
must be reported. If the extra model fails, its error is in `sensitivity_status.csv`
and only the successful primary model's results are exported for that band.

## Inference and diagnostic criteria

The omnibus effects are joint Wald F tests of independent estimated marginal
mean (EMM) contrasts using `emmeans::test(joint = TRUE)` and containment
degrees of freedom. Unlike dropping main-effect terms from a model containing
an interaction, these explicitly test equal-weight marginal effects. For the
main effects of condition and zone, both groups enter the EMM with equal
weight, despite the unequal sample sizes. For group and condition equally
average zones; for group also average conditions. The numerator df are 1
(group), 2 (condition), 4 (zone), 2 (group × condition). The interaction is a
joint test of two independent differences of changes, REY−Resting and
AUT−Resting, between groups. No global ML likelihood-ratio p values from the
previous additive model are reused. Reference: [emmeans joint tests](https://rvlenth.github.io/emmeans/reference/joint_tests.html).

Export 20 planned two-sided t contrasts per band and successful variant,
with raw p, estimates, SE, containment df and unadjusted 95% CI:

- Group: Novelty − Habituation averaged over conditions and zones (1).
- Condition: Resting − REY, Resting − AUT, REY − AUT, averaged over groups/zones (3).
- Zone: all ten pairwise contrasts averaged over groups/conditions (10).
- Group within condition: Novelty − Habituation at Resting, REY and AUT,
  averaged over zones (3).
- Group difference in changes: `(Novelty change) − (Habituation change)` for
  REY − Resting, AUT − Resting, AUT − REY, averaged over zones (3).

A log10 difference back-transforms to a ratio, and a difference of log10
changes to a ratio of ratios. A main group effect cannot alone establish a
condition-specific difference. The interaction tests whether the condition
response differs by group; the three change contrasts describe where.
No multiplicity adjustment, threshold 0.05, no significance-based gate for
reporting the planned comparisons, no equivalence claims from nonsignificance.

Inspect conditional normalized residuals vs fitted values, residual and
subject-intercept normal Q-Q plots, residual dispersion by zone, Shapiro–Wilk
and approximate median-centered Levene-style p values, random variance
boundary flags, covariance parameter uncertainty and optimization warnings.
These tests screen for issues; their p values are approximate given fitted
residual dependence and BLUP shrinkage. The sensitivity variant includes a
nested random intercept and its variance is exported separately. Review both
models before drawing conclusions; the absence of diagnostic rejection does
not establish correct covariance or normality. A convergence failure in the
primary model stops the run without replacing result tables.

## Output tables and figures

Let M = number of successfully fitted band/variant pairs (2–4). The first nine
files below contain `scale`, `band`, `variant` and model-specific columns.
All CSVs are UTF-8 and use stable names. `primary` is used for all inference
figures; `sensitivity` results are available for explicit comparison.

| File | Rows and contents |
| --- | --- |
| `models.csv` | M: 315 observations per model, 21 participants, REML likelihood, AIC/BIC, covariance structure |
| `effects.csv` | 4M: effect, F, df1, df2, raw p |
| `fixed_effects.csv` | 10M: treatment-coded coefficient, SE, df, t, p |
| `emmeans.csv` | 16M: 2 group, 3 condition, 5 zone and 6 group-condition EMMs, SE, df, 95% CI |
| `comparisons.csv` | 20M: scope, contrast, estimate, SE, df, CI, t, p raw |
| `diagnostics.csv` | M: normality, variance, convergence/uncertainty review indicators |
| `residuals.csv` | 315M: participant, group, condition, zone, fitted and residuals |
| `random_intercepts.csv` | 21M: subject-level BLUPs |
| `zone_variances.csv` | 5M: estimated residual variances and normalized residual SD by zone |
| `participant_marginals.csv` | 630: 2 bands × 21 subjects × (1 overall + 3 condition + 5 zone + 3 group-condition + 3 changes) |
| `descriptives.csv` | 44: 2 bands × (2 overall group + 3 condition + 5 zone + 6 group-condition + 6 changes), mean, SD, SEM, n |
| `sensitivity_status.csv` | 2: completion, failure detail or disabled by band |
| `exclusions.csv` | 4: subject ID, group, reason |
| `versions.csv` | 4: R and packages |
| `run_info.csv` | 10: scale, model, paths, hashes, UTC time, sensitivity setting |
| `session_info.txt`, `manifest.csv` | R session; 16 checksummed exports |

Python creates five result PNGs per band: group, marginal condition, marginal
zone, grouped condition and grouped changes. Main effect p values appear in
headings; all pairwise p values appear in brackets or (for zones) a compact
matrix. Group × condition p appears in both grouped plots. Diagnostic figures
(one per successful model) contain four panels. Total: 12–14 PNGs (300 dpi)
under `Figuras`; obsolete sensitivity diagnostic PNGs are removed if that
variant is disabled/fails. The Python environment and output hashes are in
`plot_environment.json`.

Bars are observed participant means ± SEM on the selected model scale, and
black swarm dots are observed individual values. All participant margins
average over the relevant measured cells with equal weights. Pooled condition
and zone plots weight participants equally and label the difference from the
model's equal-group-weight EMMs. All reported inferential p values come from
R and not the observed descriptive bars. In grouped plots use
`cmocean.cm.curl(0.27)` (Novelty) and `cmocean.cm.curl(0.92)` (Habituation),
with pooled effects using 0.40. No random jitter changes point values. A log10
change plot displays a signed difference of log10 powers. SEM is calculated
across participants, never epochs or zones considered as independent samples.

## Functions and dependencies

| R function | Input | Output |
| --- | --- | --- |
| `check`, `participant_id` | predicate/message or N raw IDs | error or invisible NULL; N two-digit IDs |
| `load_data` | CSV/XLSX paths | 630 validated rows, 4 exclusion rows |
| `fit_model` | 315 rows, variant | fitted REML model and warnings |
| `contrast_rows`, `joint_effect` | EMM grid, coefficient lists, scope/effect | K t contrast rows or one joint F row |
| `pair_weights` | K ordered levels | K(K−1)/2 length-K vectors |
| `mean_rows` | EMM grid, scope and K labels | K EMM rows |
| `model_inference` | one REML fit | 4 effects, 16 EMMs, 20 contrasts |
| `observed_marginals` | 315 rows | 315 participant values, 22 descriptive rows |
| `shapiro_diagnostic` | numeric sample vector | W and p |
| `diagnose_model` | fit, 315 rows, variant and warnings | 1 diagnostic, 315 residuals, 21 BLUPs, 5 variances |
| `analyze_model` | one band, 315 rows, variant | nine model tables |
| `write_outputs` | all tables | staged local exports and manifest |
| `main` | local paths/settings | complete run |

| Python function | Input | Output |
| --- | --- | --- |
| `digest` | local file path | MD5 string |
| `load_exports` | R output path | validated tables, scale, manifest MD5 |
| `model_rows`, `margin_rows` | table, band and variant/scope | matching rows |
| `p_label` | numerical p | formatted label |
| `qq_panel` | axes, vector, color and label | diagnostic plot panel |
| `plot_marginal` | tables, band, scope, scale, path | one result PNG |
| `plot_diagnostics` | tables, band, variant, path | one diagnostic PNG |
| `main` | local settings/R files | 12–14 PNGs and provenance |

Use R 4.x with `nlme`, `emmeans`, `readxl` (install missing packages once
with `install.packages(c("nlme", "emmeans", "readxl"))`). The previous local
run recorded R 4.4.3, nlme 3.1-167, emmeans 1.10.7 and readxl 1.4.5. See
[nlme varIdent](https://stat.ethz.ch/R-manual/R-devel/library/nlme/help/varIdent.html)
and [emmeans model support](https://rvlenth.github.io/emmeans/articles/models.html).
Python 3.10+ with NumPy, pandas, SciPy, Matplotlib, seaborn and cmocean; the
previous Python environment was Python 3.10.7, NumPy 2.2.6, pandas 2.2.2,
SciPy 1.15.3, Matplotlib 3.10.3, seaborn 0.13.2, cmocean 4.0.3. Actual version
numbers are exported at each run, with no automatic package upgrades.

The scripts must run on the local computer. The R implementation was reviewed
statically (R not installed in the verification environment). No participant
analysis was executed in the verification environment.
The Python script compiled successfully. A synthetic full-size export fixture
(two primary and two sensitivity variants) produced 14 readable PNGs, and a
modified CSV was rejected by the manifest validator. A temporary substitute
colormap was used solely for this verification because cmocean was not
installed in the verification environment; the delivered script imports
and uses cmocean directly. Review local output plots and both model diagnostics.
