# Analysis decisions

Initial decision log for Protocol 2023. Participant codes are study-specific pseudonyms. This file contains neither names nor a code-to-name key. Future changes to the analysis set should record their date and reason.

## Cohort

- Initial behavioral sample: 25 participants (13 Novelty, 12 Habituation).
- IDs 32 and 33 completed training but not testing and are outside the initial behavioral sample.
- Exclusion from EEG analyses does not remove a participant's behavioral data.

## Behavioral outcomes

- REY = `Test score / Training score`. Use the original values and retain full numerical precision.
- AUTo = fluency + flexibility + objective originality; AUTs = fluency + flexibility + subjective originality.
- Selection of the primary AUT scoring variant remains open.

## Behavioral outliers

- Agreed rule: apply Tukey fences separately by experimental group and outcome, `[Q1 - 1.5 × IQR, Q3 + 1.5 × IQR]`.
- For REY, IDs 02 and 15 in Habituation are outside the fences and are excluded from the primary REY analysis. REY sample: 23 (13 Novelty, 10 Habituation).
- AUT exclusions will be specified separately for each outcome. A REY exclusion is not automatically applied to AUT or to EEG measures.
- This rule was selected after examining the dataset; the chronology must be reported in the thesis and manuscript.

## EEG quality

- EEG quality is assessed visually by participant and condition.
- ID 12 is excluded from EEG analyses because of a documented technical issue but retained in behavioral analyses.
- IDs 20 and 23 remain provisionally included in EEG analyses pending signal review.
- Potential EEG sample before behavioral outlier exclusions: 24 (13 Novelty, 11 Habituation). For analyses linking EEG to REY after also excluding 02 and 15: 22 (13 Novelty, 9 Habituation).

## Open checks

- Verify EEG file availability and visually document signal quality by participant and condition.
- Audit feature extraction and regional aggregation before reusing historical results.
- Fix primary hypotheses, multiplicity correction, and sensitivity analyses before interpreting final models.
- Fit preprocessing, PCA, and elastic net hyperparameters within participant-level cross-validation folds for predictive analyses.
