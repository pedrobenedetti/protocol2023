# Full-factorial linear mixed models of theta and alpha power

## Workflow and execution

This stage extends the additive and group-by-condition analyses in
[MIXED_ADDITIVE.md](MIXED_ADDITIVE.md) and [MIXED_GROUPS.md](MIXED_GROUPS.md).

```text
extract_theta_alpha_power.py
    -> power_subject_condition_zone.csv
    -> analyze_theta_alpha_mixed_triple.R
    -> local CSVs, diagnostics and manifest.csv
    -> plot_theta_alpha_mixed_triple.py
    -> local PNGs and plot_environment.json
```

Place the two new scripts in
`D:/Doctorado/protocol2023/analisisFinal/Scripts/eeg_power`. All paths are
derived from the single `BASE_DIR` in each script. Change both if relocating
the project. In R, set `POWER_SCALE <- "log10"` (default) or `"linear"`.
Set `RUN_SENSITIVITY <- TRUE` (default) to fit both covariance structures.
Python reads the scale from the R outputs; it never refits the model.

1. Source `analyze_theta_alpha_mixed_triple.R` from RStudio, or run:

   ```powershell
   Rscript "D:/Doctorado/protocol2023/analisisFinal/Scripts/eeg_power/analyze_theta_alpha_mixed_triple.R"
   ```

2. Once R finishes, run:

   ```powershell
   python "D:/Doctorado/protocol2023/analisisFinal/Scripts/eeg_power/plot_theta_alpha_mixed_triple.py"
   ```

Outputs are in `Resultados/EEG/PotenciaBandas/Estadistica_Mixto_Triple`.
Figures are PNG files in its `Figuras` subdirectory. Successful repeat runs
replace the stable filenames. Copy or rename a completed result directory
locally before rerunning on a different scale if both scales must be kept.
R stages the tables before replacement and writes the manifest last; Python
validates the manifest and dimensions, stages the PNGs, and records actual
dependency versions and hashes. R does not regenerate the plots on its own.
Results and participant data must remain local.

## Inputs, cohort and model

Read `power_subject_condition_zone.csv` (690 rows: 23 EEG participants ×
3 conditions × 5 zones × 2 bands) from the power extraction folder and
`Protocolo2023_conducta.xlsx` (sheet `Hoja1`, 25 participants) from the project
root. Same exclusions as the preceding models: 02 and 15 (REY outliers),
12 and 23 (EEG quality); retain 01, 11 and 20. After exclusions: 21 participants,
13 Novelty and 8 Habituation, 630 rows overall and 315 per band. Each response
is the mean absolute band power of 12 five-second epochs for one
participant-condition-zone cell. Zone membership and channel counts are
validated against the extraction workflow. No additional cleaning, artifact
rejection, or behavioral outlier detection occurs here. The optional log10
transform is applied to those previously averaged powers relative to 1 µV².

For theta and alpha separately, the primary model is:

```r
nlme::lme(power ~ group * condition * zone,
          random = ~1 | participant/condition,
          weights = nlme::varIdent(form = ~1 | zone),
          method = "REML")
```

Fixed effects: group, condition, zone, every two-factor interaction and the
group × condition × zone interaction (30 cell means / 30 fixed coefficients).
Group is between subjects; condition (Resting, REY, AUT) and zone (frontal,
central, temporal_L, temporal_R, occipital) are within subjects.

With response Y(i,c,z), fixed predictor Xβ, subject intercept b(i),
subject-condition intercept u(i,c), and residual e(i,c,z):

`Y(i,c,z) = Xβ + b(i) + u(i,c) + e(i,c,z)`.

Independent normal random intercepts have variances τ² and ω²; residuals have
five zone-specific variances σ²(z), shared across groups and conditions.
Observations of the same participant share b(i); observations of different
zones in the same participant and condition also share u(i,c). The covariance
structure assumes conditionally independent residuals; it does not separately
model extra dependence between the same zone across conditions or estimate
an unrestricted random-slope covariance matrix. It is intentionally
parsimonious for the sample size.

Sensitivity: same fixed effects and zone-specific residual variances, but
`random = ~1 | participant`. Both structures are fitted for both bands when
enabled. Primary results use the nested structure throughout; no automatic
selection by p value. A primary failure stops the run; a sensitivity failure
is written to `sensitivity_status.csv`. Check sensitivity agreement and the
diagnostic limitations before interpreting.

## Fit quality and fixed-effect model comparison

Fit each candidate by maximum likelihood (ML) within each band and covariance
variant, with identical observations, response scale and variance structure.

| Candidate | Fixed formula after `power ~` | Fixed coefficients |
| --- | --- | ---: |
| M1 | group + condition + zone | 8 |
| M2 | group * condition + zone | 10 |
| M3 | group * condition + group * zone | 14 |
| M3b | (group + condition + zone)^2 | 22 |
| M4 | group * condition * zone | 30 |

Export log-likelihood, AIC, BIC, parameter count, ΔAIC and ΔBIC relative to
the best candidate for that band and variant. Adjacent likelihood-ratio
tests use 2, 4, 8 and 8 additional parameters respectively; M3b versus M4
isolates the three-factor interaction. M3 to M3b tests adding condition ×
zone. Compare AIC/BIC on the same scale and data. Fixed-structure comparisons
must use ML; REML likelihoods are not comparable across different fixed
effects. The full M4 model is then refitted by REML for inference, independently
of the ranking. Compare covariance variants for the same fixed structure.

Approximate variance-explained measures are exported for all ML candidates and
the full REML fit. V_fixed is the variance of population fitted values over
the observed rows; V_random is the sum of random-intercept variances;
V_residual is the mean fitted zone-specific residual variance over the rows.

- R² marginal = V_fixed / (V_fixed + V_random + V_residual).
- R² conditional = (V_fixed + V_random) / the same denominator.

These are descriptive model-based variance partitions, not out-of-sample
predictive performance. A high conditional R² can reflect substantial
between-participant variance rather than explanatory fixed effects.

## Inference and diagnostics

Use equal-weight estimated marginal means (EMMs) from the full REML fit,
with `emmeans` containment degrees of freedom. Joint Wald F tests cover all
seven factorial effects. For each effect use a full-rank contrast basis
over its equal-weight marginal grid (product of independent factor contrast
vectors for interactions). Thus tests do not depend on the reference levels
chosen for treatment coding. Main effects average equally over the omitted
factors, and should be interpreted alongside interactions.

Export every two-sided pairwise simple contrast and pairwise product
interaction contrast, SE, df, raw p, and unadjusted 95% confidence interval.
Use nominal α = 0.05; no multiple-test adjustment. The large number of
comparisons increases the risk of false positives: interpret isolated
nominal findings in the context of the omnibus tests, effect magnitudes
and sensitivity analysis. The planned scope dimensions per band and variant:

| EMM scope | EMMs | Simple comparisons | Interaction contrasts |
| --- | ---: | ---: | ---: |
| Group | 2 | 1 | — |
| Condition | 3 | 3 | — |
| Zone | 5 | 10 | — |
| Group × Condition | 6 | 9 | 3 |
| Group × Zone | 10 | 25 | 10 |
| Condition × Zone | 15 | 45 | 30 |
| Group × Condition × Zone | 30 | 105 | 30 |
| Total | 71 | 198 | 73 |

Simple contrasts hold every other factor present in the scope fixed, and
average equally over absent factors. For the full interaction there are
15 Novelty–Habituation comparisons, 30 condition pairs within each group-zone,
and 60 zone pairs within each group-condition. Group × Condition includes
group comparisons by condition and all condition pairs within each group
averaged across zones; Group × Zone includes group comparisons by zone and
all zone pairs within each group averaged across conditions. Condition × Zone
includes pooled comparisons. Simple comparisons are A − B in listed factor
order. Interaction contrasts multiply the pair weights; group is
Novelty − Habituation and condition changes are later − earlier. The triple
contrast is the difference between two zones of the between-group difference
in a condition change. Labels in the CSV specify every subtraction.

Inspect normalized residuals versus fitted values, normal Q-Q plots for
normalized residuals and subject intercept estimates, dispersion by zone,
fitted variance ratios, convergence warnings and estimated covariance
parameters. Shapiro–Wilk on normalized residuals and subject intercept
estimates and a median-centered Levene-style screen on normalized residuals
are approximate diagnostics (estimated residuals/BLUPs are not independent
raw data). Review if diagnostic p < .05 or undefined, convergence warning,
problematic approximate covariance, or near-zero random variance. No automatic
switch of model: inspect plots and report limitations. The nested
participant-condition variance is reported; individual nested BLUPs are not
exported. Do not interpret a diagnostic p ≥ .05 as proof of normality.

## Plots and visual criteria

For each band, 12 sets of simple comparisons are plotted as observed
participant means ± SEM, with black horizontally displaced swarm points
(no vertical jitter). Group pairs appear side by side, with center distance .82 within a pair and
1.43 between adjacent pairs (bar width .70). Numeric swarm positions
keep the dots aligned to their own bars (seaborn 0.13 or newer). For each of the four
zone-comparison scopes, the accompanying matrix PNG displays every raw zone
pair p value. Four forest plots show model-based interaction contrasts with
unadjusted 95% CI; these are effect estimates, not descriptive bars.
One model comparison plot shows AIC, BIC and the two R² measures. Total:
42 result/fit PNGs across both bands, plus 2–4 diagnostic PNGs (one per
successful full fit). Result figures use the primary inference. Sensitivity
results are available as complete tables and fit/diagnostic plots.

Descriptive means average the selected-scale responses within each participant
first, so each point is a participant. A pooled bar weights participants
equally, whereas model EMMs weight experimental groups equally; these
summaries can differ because group sizes differ. Figure notes state this.
All inferential annotations are raw p from the full primary model.

Approved `cmocean.cm.curl` positions:

| Factor | Order | Novelty | Habituation |
| --- | --- | --- | --- |
| Group | — | .27 | .92 |
| Condition | Resting, REY, AUT | .27, .18, .08 | .65, .79, .92 |
| Zone | frontal, central, temporal_L, temporal_R, occipital | .17, .22, .27, .32, .37 | .98, .95, .92, .88, .84 |

Pooled observations use .40. All figures use PNG only.

## Export dimensions

Let M be the number of successful full models (2–4, both bands always have a
primary model). Each table includes band, scale and covariance variant where
applicable. Shapes are row counts; each row is a tidy record with named columns.

| File | Rows / content |
| --- | --- |
| models.csv | M; REML full fit quality and covariance structure |
| fixed_effects.csv | 30M; reference-coded coefficient estimates and tests |
| model_comparison.csv | 5M; ML fit statistics per candidate |
| model_lrt.csv | 4M; adjacent ML likelihood-ratio tests |
| effects.csv | 7M; joint marginal Wald F tests |
| emmeans.csv | 71M; marginal means and confidence intervals |
| comparisons.csv | 198M; simple contrasts in the seven scopes |
| interaction_contrasts.csv | 73M; two- and three-factor product contrasts |
| diagnostics.csv | M; diagnostic statistics, variances and review flag |
| residuals.csv | 315M; observed, fitted, raw and normalized residuals |
| random_intercepts.csv | 21M; subject intercept estimates |
| zone_variances.csv | 5M; fitted and observed zone dispersion |
| participant_marginals.csv | 1,974; 987 observed participant means per band |
| descriptives.csv | 142; 71 observed mean/SD/SEM rows per band |
| exclusions.csv | 4; ID, group and exclusion reason |
| sensitivity_status.csv | 2; status per band |
| versions.csv | 4; R and package versions |
| run_info.csv | 10; scale, model, source paths, hashes, time and switches |
| session_info.txt / manifest.csv | R session information / 19 file hashes |
| Figuras/*.png | 42 + M; result and diagnostic figures |
| plot_environment.json | Python packages, scale, R manifest/script/figure hashes |

## Functions

| R function | Input → output |
| --- | --- |
| check / participant_id | Predicate + message → stop or NULL; N IDs/stems → N padded IDs |
| load_data | Two paths → 630 validated power rows and 4 exclusion rows |
| fit_model | 315 rows + covariance variant + formula + estimation method → lme fit and warnings |
| fit_quality | lme fit + 315 rows → likelihood, information criteria and variance partition row |
| fit_ladder | Band rows + variant → 5 fit rows + 4 LRT rows |
| settings_grid / match_setting / pair_vector / level_pairs | Factor levels and EMM settings → grid, masks, contrast weights or 2×K level pairs |
| contrast_table | EMM object + K weight vectors + K metadata rows → K inferential rows |
| simple_contrasts | EMM scope and grid → exhaustive simple-pair rows |
| interaction_weights | EMM scope and grid → independent basis or exhaustive product contrasts |
| model_inference | M4 REML fit → 7 tests, 71 EMMs, 198 simple and 73 interaction contrasts |
| observed_marginals | 315 power rows → 987 per-participant and 71 descriptive rows |
| shapiro_diagnostic / diagnose_model | Vector → W/p; model + data → 1 diagnostic, 315 residual, 21 subject and 5 zone rows |
| analyze_model | 315 rows + band/variant → named fit, inference and diagnostic tables |
| write_outputs / main | Validated tables → staged CSVs and manifest; settings → complete workflow |

| Python function | Input → output |
| --- | --- |
| digest | File path → MD5 string |
| model_rows / scope_rows / select / cells | Tables and selection labels → filtered rows or Cartesian grid |
| load_exports | Output folder → validated table dictionary, scale, manifest hash |
| label / color / p_label / effect_title / ylabel | Factor, scope, scale or p scalar → display text or RGBA |
| bar_panel | Axis + observed values + K descriptors/slots/colors + contrasts → K bars with individual points |
| plot_simple | Tables + band/scope/target/scale/path → one PNG |
| plot_zone_matrix | Tables + band/scope/path → one PNG of 10 p values per panel |
| plot_interaction | Tables + band/scope/scale/path → one forest PNG (3–30 estimates) |
| plot_fit | Tables + band/path → four-panel fit PNG |
| qq_panel / plot_diagnostics | Diagnostic vector → Q-Q panel; 315 residuals + 21 intercepts → four-panel PNG |
| main | Local paths and manifest → 42 + M PNGs and plotting provenance |

## Dependencies and verification

Use the same local environments as the preceding models. R 4.4.3,
nlme 3.1-167, emmeans 1.10.7 and readxl 1.4.5 were recorded in the earlier
runs. Python 3.10.7, NumPy 2.2.6, pandas 2.2.2, SciPy 1.15.3,
Matplotlib 3.10.3, seaborn 0.13.2 and cmocean 4.0.3 were recorded for
plotting. These are previous local versions; outputs record actual
versions. R needs `nlme`, `emmeans`, `readxl`; Python needs
`numpy pandas scipy matplotlib seaborn cmocean`. No new dependency is
needed compared with the previous stage. The R implementation uses the
same validated input and covariance routines as earlier models, with new
full-factorial inference and fit comparisons. R was not available in the
verification environment, so fitting and inference require local execution.
No study data were processed here.

The Python script passed syntax compilation. The complete plotting workflow
was checked with synthetic tables for both bands and both covariance variants:
46 PNGs were generated and verified as readable, and a modified input file
was rejected by the manifest check. A substitute colormap and reduced
resolution were used solely for this verification because cmocean was not
installed in the verification environment. Local execution uses the actual
curl colormap and 300 dpi.

The paired-bar layout was subsequently verified with synthetic inputs:
bar centers are closer within a pair than between adjacent categories,
with native numerical swarm positions preserving the original values.
R does not need to be rerun to regenerate these updated figures.
