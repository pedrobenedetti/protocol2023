# EEG theta and alpha power: input and event audits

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

## Inputs and outputs

The first lines of the script set `BASE_DIR` to
`D:\Doctorado\protocol2023\analisisFinal`. All other paths are derived from it.
The BDF recordings live one directory above the root. Subject 30 is mapped to
`30_test_2023_Full.edf`, while its subject-specific settings retain the key
`30_test_2023_merged_raw`. Subject 12 is excluded from EEG auditing; 20 and 23
remain provisionally included. IDs 32 and 33 are not in the configuration.

| Input | Shape / meaning |
| --- | --- |
| BDF/FIF files, plus the merged EDF for 30 | One continuous recording per subject; 24 candidates |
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
row marked `review`, `missing` or `error` and verify the EDF's `Status` channel.
If `Status` is absent, this script records annotations but does not invent event
times from the two source BDFs. If EDF metadata or event alignment must be
reconstructed, resolve that separately before spectral estimation.

## Dependencies

Python 3.10 or newer, MNE-Python, and NumPy are required. `scipy`, `pandas`,
`cmocean`, and `pingouin` versions are recorded when present; they are not
needed for this audit. The local interpreter and actual package versions are
recorded in `auditoria_entorno.json`. The upstream pipeline was previously
checked with Python 3.12.14, MNE 1.6.1 and NumPy 1.26.4; these are provenance,
not an asserted version of the user's local environment.

## Next stage

The band-power extractor will integrate linear-scale PSD within theta 4–8 Hz
and alpha 8–12 Hz for each 5 s epoch, average channels per zone, then average
epochs per participant and condition. No epoch will be treated as an independent
participant. Behavioral exclusions will be chosen after reviewing the detected
outlier list and will be applied to the statistical stage, not to this audit.
