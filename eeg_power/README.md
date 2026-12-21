# EEG theta and alpha power

This directory contains the input audit, event inspection, and final absolute
band-power extraction for Protocol 2023. The EEG recordings and all analysis
outputs remain on Pedro's computer.

## 1. Workflow

```text
Raw BDF/FIF -> input/event audit -> existing reviewed clean/ICA cache
           -> corrected 60 s condition intervals -> 12 five-second epochs
           -> channel PSD archive -> theta/alpha integration -> zone means
           -> participant-condition-zone means -> later statistical analysis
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
