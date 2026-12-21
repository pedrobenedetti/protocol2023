# EEG theta and alpha power

This directory contains the input audit, event inspection, and final absolute
band-power extraction and statistical analysis for Protocol 2023. The EEG recordings and all analysis
outputs remain on Pedro's computer.

## 1. Workflow

```text
Raw BDF/FIF -> input/event audit -> existing reviewed clean/ICA cache
           -> corrected 60 s condition intervals -> 12 five-second epochs
           -> channel PSD archive -> theta/alpha integration -> zone means
           -> participant-condition-zone means -> statistical analysis and figures
```

`audit_eeg_inputs.py` was used for the original input audit of 24 EEG candidates
(excluding participant 12, before the subsequent exclusion of participant 23).
It checks recording availability, channel names, configured exclusions, and
marker-derived intervals; it does not clean the signal. Run it only if an
additional input audit is needed. `list_event_markers.py` provides a read-only
listing of the Status transitions and MNE annotations for a chosen recording.
Set `RECORDING_FILE` to select a BDF, EDF or FIF. It was used to confirm the
merged raw FIF for participant 30 and the timing of single-marker conditions.
These utilities are not prerequisites to rerun when the reviewed inputs remain
unchanged. They write stable audit names locally under `Resultados/EEG/PotenciaBandas`
and `Resultados/EEG/Marcas` respectively.

`extract_theta_alpha_power.py` is the final extraction entry point. It uses the
reviewed existing cleaned FIFs and does not run interpolation, filtering, ICA,
visual artifact screening, or feature extraction from the legacy pipeline.

## 2. Local layout and execution

The project root is `D:\Doctorado\protocol2023\analisisFinal`. The script sets
this path as `BASE_DIR` in its first lines; all input and output paths are
relative to it. Keep the original cleaning settings and source code unchanged
for cache verification. Use the same Python interpreter/environment as the
historical cleaning run.

| Input | Path relative to `BASE_DIR` | Meaning |
| --- | --- | --- |
| `NN_test_2023.bdf` | `..` | Original recording, used for source hash verification |
| `30_test_2023_merged_raw.fif` | `..` | Original merged recording for participant 30; use the FIF, not the EDF |
| `clean_raw.fif` | `../cache_pipeline/<subject>/<fingerprint>/clean_raw.fif` | Cleaned continuous EEG with preserved Status channel, 500 Hz |
| `solution-ica.fif`, `cache.json` | Same fingerprint directory as `clean_raw.fif` | Saved ICA and cache provenance, used for verification |
| `features.py`, `config_protocolo.py`, `config_sujetos.py`, `config_regiones.py`, `segmentacion.py`, `salidas.py` | `Scripts` | Original cleaning functions/settings, event extraction and helpers |
| `extract_theta_alpha_power.py` | `Scripts/eeg_power` | Local entry point for this analysis |

Download or copy the updated extractor from the repository to
`Scripts/eeg_power/extract_theta_alpha_power.py`, alongside the existing
project scripts. Run in VS Code or use PowerShell:

```powershell
python "D:\Doctorado\protocol2023\analisisFinal\Scripts\eeg_power\extract_theta_alpha_power.py"
```

This script processes all 23 eligible recordings, independent of the legacy
`SUBJECTS_TO_RUN`, `FEATURES_TO_RUN` and `REUSE_CLEAN_CACHE` selection flags.
The historical cache is read-only. It computes the expected cleaning fingerprint
from the original source path and SHA-256, processing and ICA settings, manual
exclusion lists, cleaning function source code, and MNE/NumPy/SciPy/scikit-learn
versions. It verifies the stored fingerprint and both FIF hashes. If any cache
is absent or mismatched, it raises an error identifying that participant. It
never fits a replacement ICA on its own. Do not alter the configuration merely
to make a mismatch pass. The legacy raw paths and cache folder are deliberately
one level above `BASE_DIR` because those files already exist there.

## 3. Cohort and epoch definition

The initial cohort of 25 includes 13 Novelty and 12 Habituation participants.
Participants 12 and 23 are excluded from EEG for signal quality/technical
reasons. Participant 20 remains included. Participants 32 and 33 completed
training only and are absent from the test cohort. The final extraction has 23
participants. Behavioral outlier exclusions and experimental group assignment
are applied later when defining the statistical analysis sample.

| Condition | Status code | Next-screen code | Duration | Epochs |
| --- | --- | --- | --- | --- |
| Resting | 40 | 50 | 60 s | 12 × 5 s |
| REY | 60 | 70 | 60 s | 12 × 5 s |
| AUT | 100 | 110 | 60 s | 12 × 5 s |

Ordinary blocks start at the first condition marker; the midpoint marker must
occur 30 s later, within `MARK_TOLERANCE_SECONDS` in `config_protocolo.py`
(default 0.1 s in the repository). A next-screen event at or after the nominal
60 s end is compatible with the two observed condition markers, including
when the screen is delayed by more than the midpoint tolerance. Analyze the
first 60 s only. If the screen is slightly earlier than the nominal end,
shift the full block to end at the actual screen transition, checking the
midpoint again. The shift is at most the stated tolerance; a greater early
transition stops extraction and reports the observed marker times. The
interval table records the screen delay relative to the nominal end.

For the eight adjudicated single-marker cases, use the actual next-screen
marker as the exclusive end, and reconstruct the start exactly 60 s earlier.
Check that the observed marker is at the inferred start or midpoint, within the
same tolerance. The classifications are 02/REY second, 13/REY first, 29/REY
second, 11/Resting first, 15/Resting first, 24/Resting second, 22/AUT second,
and 34/AUT first. Reject inconsistent marker counts, timing, phase transitions,
or overlapping/out-of-bounds intervals. This is a deterministic reconstruction
of the full conditions, not an inference from the EEG itself. The Status data
are unchanged. Sample intervals are half-open `[start, stop)`, relative to the
beginning of the cleaned recording; adjacent windows share no samples.

All 12 epochs are retained after the agreed visual cleaning review. There is no
additional rejection of residual artifacts, amplitudes, or residual-artifact
annotations. A recording join/acquisition gap inside a condition, nonfinite
samples, or invalid timing is an input error: stop rather than silently losing
or replacing an epoch. Subject 30's join must therefore be outside the analyzed
conditions.

## 4. Spectral estimation and regional power

- Each epoch contains 2,500 samples per channel at 500 Hz and uses a full 5 s
  Hamming window. MNE's `psd_array_welch` is used with `n_fft = n_per_seg = 2500`,
  `n_overlap = 0`, DC removal enabled, and mean aggregation. With one segment
  inside each epoch this is a tapered periodogram. The 12 epochs are averaged
  later, not treated as independent participants.
- Frequency spacing is 0.2 Hz. Retain the inclusive 1–30 Hz grid (146 bins),
  converting V²/Hz to µV²/Hz by multiplying by 10¹².
- Integrate the linear PSD by the trapezoidal rule across theta [4, 8] Hz and
  alpha [8, 12] Hz for each channel separately. These are absolute powers in
  µV². Average equally across channels in each region, then equally across all
  12 epochs. Region values are not calculated from an averaged EEG waveform.
- The regions are the five disjoint channel sets defined by `config_regiones.py`:
  frontal (21), temporal_L (18), temporal_R (18), occipital (28), and central (43).
  Require all 128 EEG channels and the fixed channel axis A1–A32, B1–B32,
  C1–C32, D1–D32; region membership is stored in the PSD archive.
- Preserve linear power. Log transformation, if chosen for the assumptions of
  statistical tests, is applied later to participant-condition-zone means.
  The PSD has both periodic and aperiodic contributions; a later stage can fit
  the archived spectra without rereading or reprocessing EEG.

## 5. Output files and array dimensions

Files are written under `BASE_DIR/Resultados/EEG/PotenciaBandas` only after all
23 subjects have been processed and their dimensions validated. Each successful
rerun replaces the same six filenames. Every file is staged before replacement;
`power_provenance.json` is written last and records the SHA-256 of the other
five files, allowing detection of an interrupted replacement. No figures or
statistical tests are created here. Do not commit the generated outputs to GitHub.

| File | Shape / meaning |
| --- | --- |
| `power_psd.npz` | 23 × 3 × 12 × 128 × 146 float64 PSD values, in µV²/Hz; explicit coordinate arrays |
| `power_epochs.csv` | 8,280 rows × 10 columns; one subject-condition-epoch-zone-band, power, time bounds and channel count |
| `power_subject_condition_zone.csv` | 690 rows × 8 columns; mean power for one subject-condition-zone-band, epoch and channel counts |
| `power_intervals.csv` | 69 rows; condition block sample/time bounds, observed markers, next-screen marker and delay, position, recovery method |
| `power_windows.csv` | 828 rows; subject, condition, epoch, sample bounds |
| `power_provenance.json` | Versions, interpreter, source/cache/output hashes, exclusions, method, parameters, PSD axes and shape |

The compressed NumPy archive is readable with `np.load(path, allow_pickle=False)`.
The `psd_uv2_hz` tensor has these axes and accompanying coordinate arrays:

| Axis | Coordinate key | Length |
| --- | --- | ---: |
| 0: subject | `subject_names` (recording stems) | 23 |
| 1: condition | `condition_codes`, `condition_names` | 3 |
| 2: epoch | `epoch_numbers` | 12 |
| 3: channel | `channel_names`, `channel_zones` | 128 |
| 4: frequency | `frequencies_hz` | 146 |

The scalar `sfreq_hz` is 500. The uncompressed PSD tensor occupies approximately
124 MB (float64). No pickle or participant-name key is included.

## 6. Functions and dependencies

| Function | Input | Output |
| --- | --- | --- |
| `versions` | Local Python environment | Installed package version dictionary |
| `cache_for_subject` | Subject key, configured bad channels/ICA, versions | Verified cleaned FIF path and provenance |
| `intervals_for_subject` | Subject, Status event list, sample count, Hz | Three block records and 36 epoch records |
| `validate_regions` | Clean Raw | Five zone-to-channel-index lists on the canonical 128-channel axis |
| `validate_recording_boundaries` | Clean Raw, three block records | Validates continuity; raises on recording joins/acquisition skips |
| `power_rows` | Clean Raw, 36 epochs, zone indices | 360 epoch-zone-band rows and 3 × 12 × 128 × 146 float64 PSD array |
| `replace_outputs` | Four data frames, five-axis PSD, subject axis, provenance | Six staged local files; no return value |
| `main` | Local configuration and 23 verified clean caches | Complete local PSD archive, power tables and provenance |

Required packages: Python 3.10+, MNE-Python, NumPy, SciPy, pandas, scikit-learn,
mne-connectivity, matplotlib, and dependencies of the existing `features.py`.
The local environment used for earlier work was Python 3.10.7, MNE 1.12.1,
NumPy 2.2.6, SciPy 1.15.3 and scikit-learn 1.5.1. These are historical versions;
the extraction records the actual interpreter and installed versions (including
pandas, mne-connectivity, matplotlib and specparam when installed). The original
four fingerprinted package versions must match the cached cleaning run. Do not
upgrade them just for extraction.

The implementation was statically compiled and synthetic checks verified marker
recovery, structural discontinuity detection, retention of residual artifact
annotations, spectral integration using known sinusoid powers, PSD array shape,
and archive serialization/output hashes. The spectral test used SciPy's Welch
implementation with the same parameters; MNE was unavailable in the verification
environment. No participant recordings were processed here. Final execution and
review of local outputs remain necessary.

## 7. Statistical analysis of absolute theta and alpha power

Run `analyze_theta_alpha_power.py` after successful extraction and review of
`power_subject_condition_zone.csv`. This step does not reopen the recordings
or extract EEG features again. Its working directory can be anywhere.

### Local inputs and execution

| Input / setting | Path relative to `BASE_DIR` | Dimensions |
| --- | --- | --- |
| Extracted means | `Resultados/EEG/PotenciaBandas/power_subject_condition_zone.csv` | 23 × 3 × 5 × 2 = 690 rows |
| Behavioral workbook | `Protocolo2023_conducta.xlsx`, sheet `Hoja1` | 25 participant rows; only subject and Grupo are used |
| Entry point | `Scripts/eeg_power/analyze_theta_alpha_power.py` | Python script |

```powershell
python "D:\Doctorado\protocol2023\analisisFinal\Scripts\eeg_power\analyze_theta_alpha_power.py"
```

Set `BASE_DIR` at the top of the script if the project is moved.
Set `POWER_SCALE = "linear"` (default) to analyze absolute power in µV², or
`POWER_SCALE = "log10"` to analyze log10(power / 1 µV²). The transformation
is applied to the participant-condition-zone-band arithmetic means after
extraction; both statistics and plots use the selected scale.

The agreed memory-focused EEG cohort excludes 02 and 15 (REY outliers), 12
and 23 (EEG exclusions). The AUT-only outliers 01 and 11 remain eligible.
The script validates a complete 21 × 3 × 5 × 2 = 630-row design, with 13 Novelty
and 8 Habituation participants; ID 30 is joined by its numeric ID despite
its merged-FIF recording suffix. No EEG power outliers are removed automatically.

### Statistical model and assumptions

- Fit four two-factor repeated-measures ANOVAs, one per band and experimental
  group. Within-subject factors: condition (Resting, REY, AUT) and zone
  (frontal, central, left temporal, right temporal, occipital). Report their
  main effects and interaction; subject is the independent sampling unit.
  These models do not directly test differences between groups.
- For each effect, orthonormal Helmert contrasts isolate its within-subject
  sum of squares and corresponding subject-by-effect error term. For effect
  dimension d and N participants, the unadjusted F has df d and (N−1)d.
  Partial eta-squared is SS_effect / (SS_effect + SS_error).
- Assess normality with Shapiro–Wilk (alpha 0.05) on each participant-level
  orthogonal contrast score (2 for condition, 4 for zone, 8 for interaction).
  A rejection or constant score flags the relevant ANOVA effect as provisional;
  review the diagnostics and consider the log scale before interpretation.
  Non-rejection does not establish multivariate normality, especially with
  this sample size. Independence between participants follows the design.
- Quantify sphericity using Greenhouse–Geisser epsilon calculated from the
  covariance of each effect's orthonormal contrast scores. Report Mauchly's
  first-order chi-square approximation when covariance is full rank and N > d;
  otherwise label it not estimable (the 8-dimensional interaction in the
  Habituation sample has at most rank 7). Use Greenhouse–Geisser-adjusted
  degrees of freedom for all omnibus p values; also report the unadjusted
  values. This addresses sphericity, not multiplicity across tests.
- Independently of omnibus significance, run the three planned paired
  comparisons within each zone, group and band: Resting–REY, Resting–AUT,
  REY–AUT (60 tests). Apply Shapiro–Wilk to participant differences. If normality
  is not rejected use a two-sided paired t-test; otherwise use two-sided
  Wilcoxon signed-rank (SciPy auto method, zero differences discarded except
  all-zero differences return p=1). Wilcoxon assumes a symmetric difference
  distribution; review that assumption when interpreting non-normal contrasts.
  No multiplicity adjustment is applied. The paired tests use participant IDs,
  not epochs or channels as independent observations.
- Also run the same three planned contrasts on marginal condition means, one
  set per group and band (12 additional tests). For each participant, average
  the five zone values with equal weight on the selected analysis scale;
  this is the marginal condition mean used by the condition main effect.
  In log10 mode, average the five log10 regional powers (the log10 of their
  geometric mean in linear units), rather than logging their arithmetic mean.
  The independent paired observations and SEM are participant-level; use the
  same Shapiro–Wilk and paired t-test/Wilcoxon rule and raw p values.
  Marginal contrasts complement the within-zone contrasts and remain separate
  in the output tables. They are computed regardless of omnibus significance.

Method references: [repeated-measures ANOVA](https://meth.ikmz.uzh.ch/RepeatedMeasurements.html),
[Greenhouse–Geisser epsilon](https://simfit.uk/ANOVA_repeat_measures.pdf),
[Mauchly's test](https://pingouin-stats.org/generated/pingouin.sphericity.html),
[Wilcoxon signed-rank test](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.wilcoxon.html).

### Local outputs (replaced on rerun)

All files are saved in `Resultados/EEG/PotenciaBandas/Estadistica`.

| Output | Dimensions / meaning |
| --- | --- |
| `anova.csv` | 12 rows: four models × three effects; F, df, both p values, epsilon, Mauchly diagnostics, partial eta-squared and normality flag |
| `assumptions.csv` | 56 rows: Shapiro–Wilk per orthogonal effect contrast, group and band |
| `comparisons.csv` | 60 rows: paired tests, sample size, mean/median differences, normality, statistic, df when applicable, raw p |
| `descriptives.csv` | 60 rows: N, mean, SD, SEM, median on selected scale |
| `comparisons_marginal.csv` | 12 rows: three paired contrasts per group and band, with `zone=all_zones_mean`; same fields as `comparisons.csv` |
| `descriptives_marginal.csv` | 12 rows: participant-level mean, SD, SEM, median for the three marginal conditions per group and band |
| `exclusions.csv` | Four study IDs, group and exclusion reason |
| `environment.json` | Python/package versions, input and script SHA-256, sample counts, chosen scale and methods |
| `Figuras/{theta,alpha}_{novelty,habituation}.png` | Four PNGs, 300 dpi; five regional panels each, three bars (mean ± SEM), black swarm points, raw paired p labels with test abbreviation |
| `Figuras/{theta,alpha}_{novelty,habituation}_marginal.png` | Four additional single-panel PNGs of the marginal condition means, same style and raw paired p labels |

Figures adopt the behavioral style and `cmocean.cm.curl` positions 0.27
(Novelty) and 0.92 (Habituation). For each band, regional figures share y-axis limits across groups; marginal figures have their own shared limits across groups.
A zero baseline is retained on both scales. In log10 mode the plotted mean and
SEM refer to the transformed values. The same filenames are used on reruns.

### Functions and dependencies

| Function | Inputs | Outputs |
| --- | --- | --- |
| `participant_id` | One ID/recording stem | Two-digit ID string |
| `load_data` | Power CSV and Excel path | 630-row selected long table and 4-row exclusion table |
| `subject_cube` | One group-band long table (N × 15 rows) | N × 3 × 5 float array |
| `normality` | N-vector of effect scores or paired differences | Shapiro W, p and flag |
| `repeated_measures_anova` | N × 3 × 5 array, group, band | Three ANOVA effect and fourteen diagnostic records |
| `paired_comparisons` | N × 3 × K array, group, band, K zone labels (K=5 regional or K=1 marginal) | 3K paired-test records and 3K descriptive records |
| `plot_band_group` | Group-band table, paired tests, descriptives, common y limits, output path, marginal flag | One regional 5-panel or marginal single-panel PNG |
| `main` | Local inputs and settings | All local result tables and figures |

Use the existing behavioral analysis environment (Python 3.10+). Historical
local versions: Python 3.10.7, pandas 2.2.2, openpyxl 3.1.5, NumPy 2.2.6,
SciPy 1.15.3, Matplotlib 3.10.3, seaborn 0.13.2, cmocean 4.0.3. No additional
ANOVA package is required. Exact runtime versions are recorded in the output
JSON; no upgrades to the cleaning environment are required.

Verification: compiled successfully; synthetic N=8 and N=13 designs matched
independent classical sums-of-squares calculations for all three F tests.
Paired results matched SciPy, and both scales, the ID join, table dimensions,
and figure rendering were exercised on fictional data. The verification
environment did not have cmocean, so the synthetic rendering used a temporary
substitute colormap; the production script uses cmocean. No inferential
analysis was run on participant data in the verification environment.

The marginal-analysis extension was verified with fictional N=8 and N=13
samples on both scales against direct participant-level equal-zone means,
paired SciPy tests, and SEM calculations. The complete synthetic workflow
produced the expected regional and marginal CSV dimensions and eight PNGs.
