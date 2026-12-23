# Analysis decisions

Initial decision log for Protocol 2023. Participant codes are study-specific pseudonyms. This file contains neither names nor a code-to-name key. Future changes to the analysis set should record their date and reason.

## Cohort

- Initial behavioral sample: 25 participants (13 Novelty, 12 Habituation).
- IDs 32 and 33 completed training but not testing and are outside the initial behavioral sample.
- Exclusion from EEG analyses does not remove a participant's behavioral data.

## Behavioral outcomes

- REY is defined as `Test score / Training score`. The final behavioral comparison script uses the rounded REY values stored in `Protocolo2023_conducta.xlsx` (decision updated 2026-12-16).
- AUTo = fluency + flexibility + objective originality; AUTs = fluency + flexibility + subjective originality.
- Selection of the primary AUT scoring variant remains open.

## Behavioral outliers

- Agreed rule: apply Tukey fences separately by experimental group and outcome, `[Q1 - 1.5 × IQR, Q3 + 1.5 × IQR]`.
- Earlier screening of the unrounded REY score flagged IDs 02 and 15. The final script recalculates the fences using the rounded input and records the resulting exclusions locally; historical counts must not be assumed to carry over.
- Determine REY, AUTo, and AUTs outliers independently on the complete cohort within each experimental group. Exclude REY outliers from REY analyses; for AUTo and AUTs, exclude the union of REY outliers and that variant's own outliers. For the memory-focused EEG band-power analysis, exclude the confirmed REY outliers 02 and 15 in addition to EEG exclusions 12 and 23. Retain the AUT-only outliers 01 and 11. The same cohort is used in all three conditions and both bands. Do not silently filter participants at the extraction stage.
- The IQR rule was selected after examining the dataset. The inherited REY exclusion for AUT was added on 2026-12-16 after reviewing the first behavioral run. This chronology and any sensitivity to the change must be reported in the thesis and manuscript.

## Behavioral comparison tests

- Six independent-sample contrasts: three outcomes by experimental group and the same three by sex. Sex contrasts pool both experimental groups without adjustment.
- For each contrast, inspect Shapiro-Wilk p values within each level and report median-centered Levene p as a variance diagnostic. Use two-sided Welch if both normality p values are at least 0.05; otherwise use two-sided Mann-Whitney U with tie correction.
- Report raw p values only. The six comparisons are exploratory with respect to multiple testing. Bar plots are descriptive mean ± SEM with black nonoverlapping points even if Mann-Whitney is selected; label the actual test used.
- The test-selection rule preceded the first participant-data run; the inherited REY exclusion was added afterward. Discuss the normality gate, rounded/discrete scores, and the analysis-decision chronology when interpreting results.

## EEG quality

- EEG quality is assessed visually by participant and condition.
- ID 12 is excluded from EEG analyses because of a documented technical issue but retained in behavioral analyses.
- On 2026-12-21, after a targeted visual review of the historical cleaning choices, ID 23 was excluded for poor EEG signal quality. ID 20 remains included. The existing cached cleaned recordings and their historical interpolation/ICA choices were accepted for reuse. The EEG extraction cohort is 23 participants before behavioral outlier exclusions.
- No additional residual-artifact rejection of epochs will be performed. Each condition contributes twelve 5 s epochs; invalid input timing, recording discontinuities or nonfinite samples stop extraction for review.
- EEG and behavior sample sizes will be established from the final local exclusions for each outcome.

## Final recovery of missing EEG markers

- The eight single-marker cases were manually classified against the next-screen event (02/REY second; 13/REY first; 29/REY second; 11/Resting first; 15/Resting first; 24/Resting second; 22/AUT second; 34/AUT first). The final extractor implements these classifications; their recovered intervals will be validated during local execution.
- If the next-screen transition occurs approximately 60 s after the only observed condition marker, the observed marker is the first (start) marker. If it occurs approximately 30 s later, the observed marker is the second (midpoint) marker. Anchor the reconstructed 60 s block to the actual next-screen sample, exclusive, and validate the observed marker against the inferred start or midpoint.
- Divide each validated 60 s interval into twelve consecutive 5 s windows. Document the observed times, interpretation and interval for every reviewed subject-condition; check recording bounds and absence of overlap with other conditions. Do not infer timing or include a condition when its screen transition cannot be established. Use `MARK_TOLERANCE_SECONDS` from `config_protocolo.py` (0.1 s in the repository). For ordinary two-marker intervals, validate the midpoint and retain the first 60 s even when the next-screen event is delayed. A next-screen event slightly earlier than the nominal end anchors the block to that transition and is recorded; an early transition beyond tolerance stops extraction and reports its timing. Local extraction will check the timing.

## Absolute theta and alpha power

- Agreed on 2026-12-21: use the 23 reviewed cleaned recordings at 500 Hz, twelve nonoverlapping 5 s epochs per condition, and one full Hamming-tapered PSD segment per epoch (MNE Welch interface). Frequency spacing is 0.2 Hz.
- Retain the linear PSD from 1–30 Hz inclusive in a `23 × 3 × 12 × 128 × 146` array, in µV²/Hz. Integrate theta 4–8 Hz and alpha 8–12 Hz by the trapezoidal rule for each channel. Average channel powers equally within zones and then average the 12 epochs, all in linear units (µV²). The participant-condition-zone-band mean is the statistical unit; choose any log transform at the statistical stage.
- Retain the PSD archive for subsequent periodic/aperiodic analysis. The extractor and its local outputs are documented in [eeg_power/README.md](../eeg_power/README.md). No participant extraction has been run in this repository.

## Open checks

- Run the final band-power extractor locally; verify cache provenance, marker recovery, and that all 23 participants contribute three consecutive 60 s conditions. Subject 30 uses `30_test_2023_merged_raw.fif`; the extractor checks Status and recording boundaries.
- Run the absolute-power statistical analysis locally for the agreed 21-participant cohort; review normality diagnostics and consider log10 if needed.
- Review absolute-power statistical outputs before interpreting effects; historical feature estimates are not reused for this calculation.
- Fix primary hypotheses, multiplicity correction for later EEG/model analyses, and sensitivity analyses before interpreting final models.
- Fit preprocessing, PCA, and elastic net hyperparameters within participant-level cross-validation folds for predictive analyses.

## Absolute-power statistical analysis

- Within each group and band, condition × zone repeated-measures ANOVA with Greenhouse–Geisser sphericity correction; evaluate Shapiro–Wilk diagnostics on effect-specific contrasts and flag provisional omnibus results when indicated. The script defaults to linear participant-level power; log10 is selectable.
- Three planned paired condition contrasts per zone, group and band, with paired t-tests or Wilcoxon signed-rank according to normality of the paired differences. Two-sided raw pairwise p values; no multiplicity correction. The analysis does not directly test between-group interactions.
- Add the three marginal paired condition comparisons per group and band (12 tests), averaging the five zones equally for each participant on the selected analysis scale. Use the same paired test-selection rule and raw p values. Keep marginal and regional outputs separate.
- See [eeg_power/README.md](../eeg_power/README.md) for execution, model details and output definitions.

## Between-group absolute-power analysis

- Separate mixed ANOVA Group × Condition × Zone per band; group is between subjects and condition/zone are within subjects. Use Type-III equally weighted group means and pooled Greenhouse–Geisser correction for within effects. Same cohort as section 7; default log10 scale, selectable linear.
- Run four scopes of planned independent Novelty vs Habituation contrasts: overall, by condition, by zone, and by condition × zone. Welch t-test or Mann–Whitney U according to Shapiro–Wilk; 48 raw two-sided p values, no multiplicity correction.
- New entry point `eeg_power/analyze_theta_alpha_groups.py`; local output `Resultados/EEG/PotenciaBandas/Estadistica_Grupos`. Previous within-group outputs are archived locally by the user.
