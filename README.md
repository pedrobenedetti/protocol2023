# Protocol2023

Reproducible analysis of a human EEG experiment on contextual novelty, visual memory (Rey–Osterrieth Complex Figure; REY), and divergent thinking (Alternative Uses Task; AUT). This repository is the clean workspace for the doctoral thesis and manuscript. Documentation and code are in English; the final results report will be in Spanish and kept locally.

## Scope and provenance

The EEG extraction pipeline is being migrated from [EEG-FeatExt](https://github.com/pedrobenedetti/EEG-FeatExt). The earlier single-file implementation and the historical preprocessing scripts remain available in [EEGfeatureExtraction](https://github.com/pedrobenedetti/EEGfeatureExtraction) and [Protocol2023-legacy](https://github.com/pedrobenedetti/Protocol2023-legacy). The original extraction code is retained as a reference for numerical comparisons. A script's presence in this repository does not by itself establish which version produced a historical result.

The final analysis uses a local root directory at D:\Doctorado\protocol2023\analisisFinal. Scripts belong in its Scripts subdirectory and generated outputs in Resultados. Every executable script must derive its input and output paths from that root. Repeated executions must replace the corresponding prior results; this requirement still needs to be implemented in the migrated extraction pipeline, which currently creates a new output directory per run. The input-data subdirectory and the final configuration must be verified before any real-data run.

## Analysis definitions

- REY is the test score divided by the participant's training score, with full numerical precision.
- AUTo is fluency + flexibility + objective originality; AUTs uses subjective originality instead. The primary AUT variant remains to be selected.
- Experimental groups are Novelty and Habituation. Behavioral outliers and EEG quality exclusions are applied separately and recorded in [analysis decisions](docs/analysis-decisions.md).
- The participant is the unit of inference and predictive validation. PCA and elastic net are exploratory until the final modelling plan is fixed.

## EEG extraction workflow

The migrated extraction design uses a shared cleaning step per recording, followed by interval validation, feature estimation, regional aggregation, and export. The original modular entry point is ejecutar_pipeline.py; features.py provides estimators and is not run directly.

| Stage | Files | Input and output |
|---|---|---|
| Configuration | config_protocolo.py, config_sujetos.py, config_regiones.py | Recording paths, subject-specific bad channels and ICA exclusions, event rules, bands, and channel regions |
| Cleaning and orchestration | ejecutar_pipeline.py | BDF or FIF recording to cleaned Raw and ICA cache |
| Segmentation | segmentacion.py | Status events and cleaned signal to validated blocks and 5 s windows |
| Estimation | features.py | Windows or whole blocks to spectral, connectivity, and complexity measures |
| Export | salidas.py | Estimates and metadata to subject-level workbook and detailed arrays |
| Wide transformation | featureExtraction_Reshape_2.py | Subject-level rows to one row per subject and condition; compatibility with the final extraction output must be checked |
| Verification | verificar_pipeline.py, verificar_integracion.py | Synthetic regression and end-to-end checks; not real participant analyses |
| Historical reference | referencia/featureExtraction_original.py | Unmodified extraction implementation used for comparisons |

Normalization, PCA, and statistical modelling follow the wide transformation. Earlier scripts for these stages require a separate compatibility and methodological review before they enter the final workflow. Document each adopted script's function, input and output files, array/table dimensions, dependencies, versions, and place in this sequence.

### Conditions and windows

| Status code | Condition | Block | Midpoint marker | Windows |
|---|---|---|---|---|
| 40 | Resting | 60 s | 40 at 30 s | 12 × 5 s |
| 60 | REY recall | 60 s | 60 at 30 s | 12 × 5 s |
| 100 | AUT | 60 s | 100 at 30 s | 12 × 5 s |

The second occurrence of each event code validates the midpoint of the same block. Sample intervals use half-open boundaries so adjacent windows do not share a sample. The original Status channel remains intact. Missing or inconsistent markers invalidate the affected condition and are recorded rather than silently shortening a block. The implementation also supports fixed intervals, intervals ending at a marker, and event-relative intervals; these alternatives do not change the current protocol by default.

### Shared cleaning and feature definitions

The extraction pipeline specifies a 50 Hz notch filter, EXG1/EXG2 reference, optional bad-channel interpolation, 1–30 Hz FIR filtering, resampling to 500 Hz, and one manually reviewed ICA solution per subject. It assumes BioSemi 128 channel names and a Status channel. Reuse of cleaned data requires matching input content, settings, exclusions, relevant software versions, and cleaning code.

The configured bands are delta 1–4 Hz, theta 4–8 Hz, alpha 8–12 Hz, and beta 12–30 Hz. Spectral parametrization, wSMI, permutation entropy, Lempel–Ziv complexity, and transfer entropy are computed on 5 s windows with their estimator-specific processing. LZC and TE are broadband; repeated values in band-labelled rows are not separate band estimates.

wPLI is estimated once per 60 s block and band from twelve 5 s epochs jointly, using MNE-Connectivity with conventional wPLI, Fourier mode, and frequency-band averaging. Consecutive epochs are not independent participants. Only computed channel-pair values are mirrored when a symmetric matrix is constructed; the aggregate table keeps unique interregional pairs.

The output name spec_period_* replaces the former spec_theta_*: the quantity is the integral, over the selected band, of observed PSD divided by the fitted linear-scale aperiodic background. This preserves the calculation but does not represent absolute power or the sum of fitted peaks. Values from bands of different widths are not directly comparable as if they were the same quantity.

### Outputs and quality controls

The extraction output is EEG_features_subject_level.xlsx, with one row per subject × band × condition and separate sheets for provenance, intervals, issues, quality, and regions. Detailed NPZ arrays and JSON descriptors retain axes, channel/region names, interval definitions, parameters, and versions. Event records, the effective configuration, a code snapshot, and an execution log support auditing. Failed or partial computations are recorded; missing values are not replaced with zero. A completed run must still be checked for issues and valid contributions.

The upstream implementation creates a separate directory for each run. Before it is adopted for final analyses, adapt this behavior to stable paths beneath Resultados and verify that a rerun safely replaces prior outputs.

## Verification and dependencies

The upstream project includes synthetic tests for segmentation, feature calculations against the historical reference, exports, and an end-to-end synthetic FIF workflow. Those checks do not establish physiological validity or statistical reliability on the study recordings. Confirm the local environment and inspect real recording quality before interpreting outputs.

The documented synthetic-test environment was Python 3.12.14, MNE 1.6.1, MNE-Connectivity 0.6.0, NumPy 1.26.4, SciPy 1.13.1, specparam 2.0.0rc3, pandas 2.2.3, and openpyxl 3.1.5. These are provenance for the upstream checks, not pinned requirements for the final local run. Record the actual interpreter and package versions used for final outputs.

## Repository and results policy

Do not commit EEG recordings, participant-name spreadsheets, participant keys, or analysis results to this public repository. Keep outputs under the local Resultados directory. The Spanish Word report will state statistical criteria, model specifications, the script used for each analysis, and the local output path. Figures are PNG only. Graphs use cmocean.cm.curl; group positions are Novelty 0.27 and Habituation 0.92, and sex positions are male 0.08 and female 0.73. Bar plots show mean ± SEM and nonoverlapping black individual points.
