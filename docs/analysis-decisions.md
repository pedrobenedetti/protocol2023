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
- Determine REY, AUTo, and AUTs outliers independently on the complete cohort within each experimental group. Exclude REY outliers from REY analyses; for AUTo and AUTs, exclude the union of REY outliers and that variant's own outliers. Behavioral outlier exclusions also apply to the final EEG band-power analysis, but the common exclusion list for its three-condition repeated-measures design remains to be selected after reviewing the detected outliers. Do not silently filter participants at the extraction stage.
- The IQR rule was selected after examining the dataset. The inherited REY exclusion for AUT was added on 2026-12-16 after reviewing the first behavioral run. This chronology and any sensitivity to the change must be reported in the thesis and manuscript.

## Behavioral comparison tests

- Six independent-sample contrasts: three outcomes by experimental group and the same three by sex. Sex contrasts pool both experimental groups without adjustment.
- For each contrast, inspect Shapiro-Wilk p values within each level and report median-centered Levene p as a variance diagnostic. Use two-sided Welch if both normality p values are at least 0.05; otherwise use two-sided Mann-Whitney U with tie correction.
- Report raw p values only. The six comparisons are exploratory with respect to multiple testing. Bar plots are descriptive mean ± SEM with black nonoverlapping points even if Mann-Whitney is selected; label the actual test used.
- The test-selection rule preceded the first participant-data run; the inherited REY exclusion was added afterward. Discuss the normality gate, rounded/discrete scores, and the analysis-decision chronology when interpreting results.

## EEG quality

- EEG quality is assessed visually by participant and condition.
- ID 12 is excluded from EEG analyses because of a documented technical issue but retained in behavioral analyses.
- IDs 20 and 23 remain provisionally included in EEG analyses pending signal review.
- EEG and behavior sample sizes will be established from the final local exclusions for each outcome.

## Planned review of missing EEG markers

- This rule is provisional and has not been applied to any recording. Review each subject and condition separately against the marker for the next screen, which indicates the task ended. Verify that the marker is truly the following screen transition, rather than an unrelated event.
- If that transition occurs approximately 60 s after the condition's only observed marker at time t, interpret the observed marker as the first (start) marker and take the half-open interval [t, t + 60 s).
- If the transition occurs approximately 30 s after the only observed marker at time t, interpret it as the second (midpoint) marker and take [t - 30 s, t + 30 s).
- Divide each validated 60 s interval into twelve consecutive 5 s windows. Document the observed times, interpretation and interval for every reviewed subject-condition; check recording bounds and absence of overlap with other conditions. Do not infer timing or include a condition when its screen transition cannot be established. The numerical tolerance for "approximately" remains to be set before applying the rule.

## Open checks

- Audit EEG file availability, event markers and channels; visually document signal quality by participant and condition. Subject 30's merged input is `30_test_2023_merged_raw.fif`; verify its Status channel and recording boundaries before spectral extraction.
- Decide the common behavioral-outlier exclusion list for EEG models after reviewing the local outlier report.
- Audit feature extraction and regional aggregation before reusing historical results.
- Fix primary hypotheses, multiplicity correction for later EEG/model analyses, and sensitivity analyses before interpreting final models.
- Fit preprocessing, PCA, and elastic net hyperparameters within participant-level cross-validation folds for predictive analyses.
