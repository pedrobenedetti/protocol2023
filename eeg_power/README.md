# EEG theta and alpha power: input audit and definitive extraction

`audit_eeg_inputs.py` is the first stage of the final band-power workflow. Copy the
repository's existing `config_protocolo.py`, `config_sujetos.py`,
`config_regiones.py`, and `segmentacion.py` into the local `Scripts` directory,
and copy this script to `Scripts/eeg_power/audit_eeg_inputs.py`.

## Position and definitions

```text
Raw recordings -> input/event audit -> cleaning and 5 s windows -> band power
               -> participant summaries -> diagnostics -> repeated-measures ANOVA
```

This audit does **not** filter, interpolate, run ICA, calculate power, assess
visual signal quality, or apply behavioral outlier exclusions. Its findings
must be reviewed before the estimation and statistical stages are run.

`list_event_markers.py` follows up a questionable event audit. Copy it to
`Scripts/eeg_power/list_event_markers.py`; edit `RECORDING_FILE` at the top to
select a BDF, EDF or FIF. For subject 30, start with
`30_test_2023_merged_raw.fif`, then inspect `30_test_2023_Full.edf`,
`30_test_2023.bdf` and `30_test_2023_bis.bdf` if necessary. This script is
read-only and does not merge files or assign missing condition times.

`review_cleaning.py` is an interactive, read-only check of the historical
cleaning decisions **before** power extraction. Copy it to
`Scripts/eeg_power/review_cleaning.py` next to the extractor. Set `SUBJECT` at
the top (start with `01_test_2023`; for 30 use
`30_test_2023_merged_raw`). All paths derive from `BASE_DIR`. Run it on the
local computer with a graphical Python backend:

```powershell
python D:\Doctorado\protocol2023\analisisFinal\Scripts\eeg_power\review_cleaning.py
```

The source is the participant's BDF, except the merged raw FIF for 30. In the
first viewer, inspect the original recording with the historical bad channels
marked. Their names are also printed in the terminal. Click channel labels if
you would classify them differently, and close the viewer. The script prints
added/removed channels and **stops** if the list changed: an ICA fitted after
the old bad-channel choices cannot be assumed valid after changing them. MNE
applies the interactive bad-channel choices to the in-memory Raw when the
viewer closes. The source recording remains unchanged.

When the channel list agrees, the script checks the original input, cleaning
code/settings, package versions, and cached FIF/ICA hashes. It loads the
existing `solution-ica.fif` and compares its saved exclusions with
`config_sujetos.py`; disagreement stops the review. It reconstructs the
pre-ICA signal **in memory**, without refitting or saving, so that the
original ICA topographies and source time courses can be displayed. The
terminal shows the historical component indices while those viewers are
open. Click components if you would exclude a different set; closing the
source viewer prints the difference. When they agree, the saved clean FIF
opens for a final visual look. None of the interactive decisions are saved;
send the reviewed differences before any re-cleaning or power extraction.

| Review input | Shape / meaning |
| --- | --- |
| One original BDF/FIF | Continuous signal; nominally 128 EEG channels plus auxiliary channels and Status |
| `SUBJECT_CONFIG[SUBJECT]` | Two lists: bad EEG channel names and excluded ICA indices |
| `cache.json`, `solution-ica.fif`, `clean_raw.fif` | Matched cache fingerprint and hashes, fitted 15-component ICA, cleaned continuous signal |

| Review output | Shape / meaning |
| --- | --- |
| Terminal comparison | Previous and visually revised channel and ICA exclusion lists for one participant |
| Interactive windows | Original channels, 15 ICA scalp maps, ICA source time courses, saved cleaned signal |

There are no new output files. The inspection stage requires Python 3.10+,
MNE-Python, NumPy, SciPy, scikit-learn, pandas, matplotlib, cmocean,
mne-connectivity, and the dependencies imported by `features.py`. Local
versions are printed; the cache fingerprint requires the same versions of
MNE, NumPy, SciPy, and scikit-learn as the historical run. Keep the prior
cache and ICA files intact until the reviewed choices have been resolved.

## Inputs and outputs

The first lines of the script set `BASE_DIR` to
`D:\Doctorado\protocol2023\analisisFinal`. All other paths are derived from it.
The BDF recordings live one directory above the root. Subject 30 is mapped to
`30_test_2023_merged_raw.fif`; its subject-specific settings use the key
`30_test_2023_merged_raw`. Subject 12 is excluded from EEG auditing; 20 and 23
remain provisionally included. IDs 32 and 33 are not in the configuration.

| Input | Shape / meaning |
| --- | --- |
| BDF files, plus the merged FIF for 30 | One continuous recording per subject; 24 candidates |
| `SUBJECT_CONFIG` | Subject -> bad channels and manually excluded ICA component indices |
| `REGIONS` | Five nonoverlapping sets of BioSemi EEG channel names |
| `PROTOCOL` and `Status` | Three conditions, each 60 s, with repeated marker at 30 s; 12 expected 5 s windows |

Results replace the same names each time under
`Resultados/EEG/PotenciaBandas`:

| File | Shape / meaning |
| --- | --- |
| `auditoria_entradas.csv` | 24 rows x summary columns; input availability, channels, marker counts and windows |
| `auditoria_problemas.csv` | Zero or more rows x 3 columns (`subject`, `condition`, `message`) |
| `auditoria_entorno.json` | Paths, exclusions, settings, protocol and actual runtime package versions |

The marker script writes stable names under `Resultados/EEG/Marcas`:

| File | Shape / meaning |
| --- | --- |
| `marcas_<recording-stem>.csv` | N rows x 9 columns, one per stimulus-channel transition (including return to zero) or MNE annotation; N may be zero |
| `metadatos_<recording-stem>.json` | Input path, sampling rate, file duration, channel names/types, stimulus channels, event counts and runtime versions |

Run `python Scripts/eeg_power/list_event_markers.py` on Pedro's computer.
Times are seconds and HH:MM:SS.mmm from the beginning of the selected file.
`sample_absolute` additionally accounts for MNE `first_samp`; annotations
retain their descriptions and durations. All codes are reported after the
protocol's 16-bit Status mask, including codes other than 40/60/100; only
returns to zero are omitted from the printed onset list. The CSV keeps them.
Outputs for the same selected file overwrite prior results on rerun.

Run locally with `python Scripts/eeg_power/audit_eeg_inputs.py`. Inspect every
row marked `review`, `missing` or `error` and verify the merged FIF's `Status`
channel. If `Status` is absent in a selected recording, this script records
annotations but does not invent event times from the source BDFs.

## Dependencies

Python 3.10 or newer, MNE-Python, and NumPy are required. `scipy`, `pandas`,
`cmocean`, and `pingouin` versions are recorded when present; they are not
needed for this audit. The local interpreter and actual package versions are
recorded in `auditoria_entorno.json`. The upstream pipeline was previously
checked with Python 3.12.14, MNE 1.6.1 and NumPy 1.26.4; these are provenance,
not an asserted version of the user's local environment.

## Next stage

`extract_theta_alpha_power.py` is the next step. Copy it to
`Scripts/eeg_power/extract_theta_alpha_power.py` on the Windows PC; keep the
repository's `features.py`, `config_protocolo.py`, `config_sujetos.py`,
`config_regiones.py`, `segmentacion.py`, and `salidas.py` directly in `Scripts`.
Edit only `BASE_DIR` in the first lines if the project is relocated. Run locally:

```powershell
python D:\Doctorado\protocol2023\analisisFinal\Scripts\eeg_power\extract_theta_alpha_power.py
```

The script reads original BDFs from the parent of the project root; subject 30
uses `30_test_2023_merged_raw.fif`. It verifies the matching cached
`clean_raw.fif`, `solution-ica.fif`, source hash, processing settings, software
versions and cleaning function source code under the parent's `cache_pipeline`
directory. It uses the saved cleaned signal and does not refit ICA or revisit
manual channel classifications. A missing/mismatched cache stops the run with
the affected participant and does not publish partial new tables. Do not edit
the shared processing configuration merely to make a mismatched cache pass.

The event extraction requires 12 full 5 s epochs for every condition. Standard
blocks use the first and middle marks (separated by 30 ± the tolerance in
`config_protocolo.py`); the next-screen marker is checked if present. For the
eight manually classified missing-marker cases, the next-screen transition
(50 after Resting, 70 after REY, 110 after AUT) sets the end of the 60 s block.
An observed **first** mark must be 60 s before that transition; an observed
**second** mark must be 30 s before it. The adjudicated pairs are 02/REY second,
13/REY first, 29/REY second, 11/Resting first, 15/Resting first,
24/Resting second, 22/AUT second, and 34/AUT first. Timing and unexpected
transition checks stop on discrepancies. Subject 12 stays out of EEG; 20 and
23 remain candidates. Behavioral outliers are not filtered at this stage.

For each epoch, Welch estimates channel PSD density in V²/Hz with a full
5 s Hamming window and no overlap. Trapezoidal integration includes both
band edges for theta [4, 8] Hz and alpha [8, 12] Hz; the result is multiplied
by 10¹² to obtain µV². Channel powers are averaged within each of the five
predefined zones, then 12 epoch powers are averaged for each participant,
condition, zone and band. These are absolute linear powers; the later
periodic/aperiodic separation is a different analysis.

| Output under `Resultados/EEG/PotenciaBandas` | Rows × meaning |
| --- | --- |
| `power_epochs.csv` | 8,640 × participant, condition, 5 s epoch, zone, band, power (µV²), boundaries, channel count |
| `power_subject_condition_zone.csv` | 720 × participant, condition, zone, band, mean power (µV²), 12 epochs, channel count |
| `power_intervals.csv` | 72 × 60 s block boundaries, observed marks, inferred first/second position |
| `power_windows.csv` | 864 × 5 s window boundaries in sample coordinates |
| `power_provenance.json` | Methods, input and cache hashes, five zone channel lists, local interpreter and package versions |

All five files overwrite their previous names on a successful rerun. No
figures or statistical tests are produced; the unit for the next analysis is
one participant's condition-zone mean. The inferential exclusion list will be
settled after review of the behavioral outliers and visual EEG quality.

Extraction dependencies: Python 3.10+, MNE-Python, NumPy, SciPy, pandas,
scikit-learn, mne-connectivity, matplotlib, and the modules imported by the
repository's `features.py`. The script records the installed Python, MNE,
NumPy, SciPy, scikit-learn and pandas versions in `power_provenance.json`.
Use the original processing environment for cache fingerprint compatibility;
the repository does not claim a universal pinned environment for historical
caches.
