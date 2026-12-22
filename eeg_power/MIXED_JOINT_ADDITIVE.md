# Joint additive mixed models: theta and alpha power (M1)

## Workflow

This stage follows the comparison of nested fixed-effect structures in
[MIXED_TRIPLE.md](MIXED_TRIPLE.md). It provides complete inference and
diagnostics for the jointly fitted additive M1 model, which was selected
using the previous model comparison. It differs from the earlier
[MIXED_ADDITIVE.md](MIXED_ADDITIVE.md) workflow, where each experimental group
was fitted separately.

```text
extract_theta_alpha_power.py
    -> power_subject_condition_zone.csv
    -> analyze_theta_alpha_mixed_joint_additive.R
    -> local CSVs, manifest.csv and session information
    -> plot_theta_alpha_mixed_joint_additive.py
    -> local PNGs and plot_environment.json
```

Both scripts use one project root, `D:/Doctorado/protocol2023/analisisFinal`.
Place them in `Scripts/eeg_power` under that root. Set both `BASE_DIR`
values if moving the project. In R, set `POWER_SCALE <- "log10"` (default)
or `"linear"`; Python reads this setting from the R results.
`RUN_SENSITIVITY <- TRUE` (default) fits both covariance structures.

1. Source the R script in RStudio, or run from PowerShell:

   ```powershell
   Rscript "D:/Doctorado/protocol2023/analisisFinal/Scripts/eeg_power/analyze_theta_alpha_mixed_joint_additive.R"
   ```

2. After R completes, run the companion Python script:

   ```powershell
   python "D:/Doctorado/protocol2023/analisisFinal/Scripts/eeg_power/plot_theta_alpha_mixed_joint_additive.py"
   ```

Outputs are saved locally in
`Resultados/EEG/PotenciaBandas/Estadistica_Mixto_Aditivo_Conjunto`, with
figures in `Figuras`. R writes staged tables and replaces the manifest last;
Python validates table hashes and dimensions before plotting, stages the PNGs
and writes plot provenance. Successful reruns overwrite the same filenames.
Run Python again after R to refresh the plots. Preserve a copy of a completed
directory locally before changing scales if both scales are needed.
Participant data, tables and figures are excluded from GitHub.

## Inputs and cohort

The input is the previously extracted absolute band power:
`Resultados/EEG/PotenciaBandas/power_subject_condition_zone.csv`, 690 rows
(23 EEG participants × 3 conditions × 5 zones × 2 bands) and
`Protocolo2023_conducta.xlsx`, sheet `Hoja1`, containing 25 participants.
Exclude IDs 02 and 15 (REY outliers), 12 and 23 (EEG quality); retain 01, 11
and 20. Same cohort as the earlier mixed models: 21 participants
(13 Novelty, 8 Habituation); 630 observations, 315 per band.
Each observation is the participant-condition-zone mean absolute power of
12 five-second epochs. No additional extraction, artifact rejection, or
outlier detection is performed. Optional log10 transformation is applied
to the mean power relative to 1 µV².

## Statistical model

Fit theta and alpha separately:

```r
nlme::lme(power ~ group + condition + zone,
          random = ~1 | participant/condition,
          weights = nlme::varIdent(form = ~1 | zone),
          method = "REML")
```

The three fixed factors are group (between participants), condition and zone
(both within participants). There are eight fixed coefficients including the
intercept. In mathematical terms,

`Y(i,c,z) = mu + G(g(i)) + C(c) + Z(z) + b(i) + u(i,c) + e(i,c,z)`.

Independent normal random intercepts `b(i)` and `u(i,c)` model covariance
within a participant and within a participant-condition cell, respectively.
Five zone-specific residual variances are fitted with `varIdent`;
they are shared across groups and conditions. Remaining residuals are
assumed independent conditional on the random effects. Additional dependence
between the same zone across conditions is not explicitly modelled.
The sensitivity variant uses only `random = ~1 | participant`, retaining the
identical fixed effects and zone-specific residual variance structure.

Fit M1 by ML for comparison of covariance variants and compatibility with
the previous fixed-effect model comparison, and by REML for inference and
diagnostics. Export likelihood, AIC, BIC, number of parameters and marginal
and conditional R² (approximate variance partition; see MIXED_TRIPLE.md).
The ML table additionally reports ΔAIC and ΔBIC relative to the lowest
criterion within each band. Compare models on identical samples and scales.
ML and REML likelihoods are not directly interchangeable; no naive
likelihood-ratio test is performed on the extra random variance parameter,
whose null lies on the boundary. R² reflects in-sample model variance
partition rather than predictive accuracy. The chosen fixed effects,
covariance variants and scale are not selected automatically by this script.
A primary failure stops the analysis; optional sensitivity failures are
reported explicitly, without replacing or hiding the primary results.

### Inference

Use equal-weight estimated marginal means (EMMs) from the REML fit with
containment degrees of freedom. Three joint Wald F tests use independent
contrast vectors (rank 1, 2 and 4). Each of the 14 pairwise contrasts is
two-sided and reports the A−B estimate, SE, df, unadjusted 95% CI and raw p.

| Factor | EMMs | Pairwise contrasts |
| --- | ---: | ---: |
| Group | 2 | 1 |
| Condition | 3 | 3 |
| Zone | 5 | 10 |

The additive model constrains each fixed contrast to be constant across
levels of the other factors; there are no interaction effects or separate
condition-specific group effects to test in M1. The plotted group-by-condition
and group-by-zone profiles are descriptive. A lack of evidence for interaction
in the preceding full model does not establish identical distributions.
Use nominal alpha = 0.05 and raw p values without multiplicity adjustment.
Interpret the estimates, confidence intervals, sensitivity results, sample
size, prior data-driven model selection and multiplicity when reporting;
post-selection p values are conditional on the chosen model.

### Diagnostics

Review convergence, warnings, approximate covariance, near-zero random
variances, reference and zone-specific residual SD, normalized residual
versus fitted plots, residual Q-Q, dispersion by zone, and subject intercept
Q-Q. Shapiro–Wilk tests on normalized residuals and subject intercept
estimates and an approximate median-centered Levene-style test on normalized
residuals provide descriptive screening. These observations and estimated
BLUPs are not independent; threshold-based flags do not prove or disprove
assumptions. Review the underlying plots, especially the zone dispersion,
rather than treating a p value alone as decisive. The script records
participant-condition variance but does not export individual nested BLUPs.
There is no automatic change of test or model following a diagnostic flag.

## Figures

For each band, Python generates three marginal mean/SEM plots, one matrix
of the ten zone-pair p values, two descriptive group profiles (condition and
zone), and one fit-quality comparison plot (ML AIC, BIC and the two R²
measures). One diagnostic PNG is generated for each successful REML fit.
Total: 14 + M PNGs, where M is the number of successful band/variant fits
(typically 18 PNGs).

Observed bars are means ± SEM; each black point is one participant mean on
the analyzed scale. Horizontal swarm offsets avoid overlap without changing
measured power. Pooled observed bars weight participants equally, whereas
EMMs weight groups equally. Inferential p values in the main-effect
figures come from the primary REML fit. In the descriptive profiles,
the title shows the overall additive main-effect p values; no local group
or interaction tests are presented.

Use `cmocean.cm.curl` at these approved positions:

| Factor | Order | Novelty | Habituation |
| --- | --- | --- | --- |
| Group | — | .27 | .92 |
| Condition | Resting, REY, AUT | .27, .18, .08 | .65, .79, .92 |
| Zone | frontal, central, temporal_L, temporal_R, occipital | .17, .22, .27, .32, .37 | .98, .95, .92, .88, .84 |

Pooled bars use .40. For grouped bars each pair has center distance 0.82,
and successive pairs have center distance 1.43 between the adjacent bars
(bar width 0.70). Thus bars belonging to the same condition or zone
are visibly closer together than those belonging to neighboring categories.
Each individual point retains the correct bar center and y value.
Figures are written exclusively as PNG at 300 dpi.

## Output dimensions

M = 2–4, always two successful primary models when output is written.

| File | Rows / meaning |
| --- | --- |
| models.csv | M; REML fit quality, covariance structure and variance partitions |
| model_fit_ml.csv | M; ML fit quality, warnings, ΔAIC and ΔBIC |
| fixed_effects.csv | 8M; coefficient estimates and tests |
| effects.csv | 3M; joint Wald F tests |
| emmeans.csv | 10M; EMMs, SE, df and CI |
| comparisons.csv | 14M; raw pairwise tests and estimates on selected scale |
| diagnostics.csv | M; diagnostic summaries and review flag |
| residuals.csv | 315M; observed, fitted, response and normalized residuals |
| random_intercepts.csv | 21M; estimated subject intercepts |
| zone_variances.csv | 5M; estimated and observed dispersion by zone |
| participant_marginals.csv | 714; 357 rows per band, five descriptive scopes |
| descriptives.csv | 52; 26 mean, SD, SEM and n rows per band |
| exclusions.csv | 4; participant ID, group, reason |
| sensitivity_status.csv | 2; status for each band |
| versions.csv | 4; R and package versions |
| run_info.csv | 10; paths, hashes, scale, model, run settings and time |
| session_info.txt / manifest.csv | R session information / 17 hashed files |
| Figuras/*.png | 14 + M result/diagnostic figures |
| plot_environment.json | Python versions, manifest/script/figure hashes |

Observed descriptive scopes are Group (2 bars), Condition (3), Zone (5),
Group × Condition (6), and Group × Zone (10). The last two are descriptive
cross-classifications, not interaction terms of M1.

## Functions and dependencies

| R function | Input → output |
| --- | --- |
| check / participant_id | Predicate/message → invisible NULL or error; N recording stems → N padded IDs |
| load_data | CSV/XLSX paths → 630 validated power rows, four exclusions |
| fit_model | 315 band rows + variant/formula/method → fitted lme object and warnings |
| fit_quality | Fitted model + 315 rows → fit-statistic and variance-partition row |
| shapiro_diagnostic / diagnose_model | Vector → W and p; model + rows + variant + warnings → 1 diagnostic, 315 residual, 21 intercept and 5 zone rows |
| pair_weights | K-level EMM grid + 2×P pair matrix → P contrast vectors of length K |
| contrast_table | EMM object + P contrast vectors and metadata rows → P inferential rows |
| model_inference | Fitted REML M1 → 3 effects, 10 EMMs, 14 contrasts |
| observed_marginals | 315 band rows → 357 participant means, 26 grouped summaries |
| analyze_model | 315 rows + band/variant → full ML/REML output tables |
| write_outputs / main | Tables → staged exports and manifest; settings → complete workflow |

| Python function | Input → output |
| --- | --- |
| digest | Local file → MD5 string |
| model_rows / scope_rows / select / cells | Selection labels and data frame → selected rows or Cartesian settings |
| load_exports | Local result folder → validated tables, scale, manifest hash |
| label / color / p_label / effect_title / ylabel | Level or p/scale/model context → display text or RGBA |
| bar_panel | Axis, participant rows, K descriptions/slots/colors/positions, brackets → K bars with swarm points |
| plot_marginal | Band, factor, results, scale and path → one main-effect PNG |
| plot_group_profile | Band, condition or zone, results, scale and path → one paired descriptive PNG |
| plot_zone_matrix | Band, zone scope, results and path → one ten-comparison p matrix |
| plot_fit | ML fit table, band and path → four-panel fit-quality PNG |
| qq_panel / plot_diagnostics | Vector → Q-Q panel; 315 residuals and 21 intercepts → diagnostic PNG |
| main | Local settings + R exports → 14 + M PNGs and provenance |

Use the existing R and Python environments. Prior local versions:
R 4.4.3, nlme 3.1-167, emmeans 1.10.7, readxl 1.4.5; Python 3.10.7,
NumPy 2.2.6, pandas 2.2.2, SciPy 1.15.3, Matplotlib 3.10.3,
seaborn 0.13.2 and cmocean 4.0.3. Native numeric swarm positions require
seaborn 0.13 or newer. No additional dependency is needed. Actual versions
are recorded on each local run. R was unavailable in the verification
environment; the R implementation uses the same model fit, inference and
diagnostics routines as the locally executed full factorial script, adapted
to M1. No study data were analyzed here.

Python passed syntax compilation. Synthetic tables (both bands, both
covariance variants) exercised the complete plotting workflow and produced
18 readable PNGs. Tests confirmed the numeric centers of paired bars and
manifest rejection of modified inputs. A substitute colormap and reduced
resolution were used only in the verification environment; local runs use
the actual curl palette and 300 dpi.
