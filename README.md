# Protocol2023

Reproducible analysis of a human EEG experiment on contextual novelty, visual memory (Rey–Osterrieth Complex Figure), and divergent thinking (Alternative Uses Task, AUT).

## Status

This repository starts a clean version of the analyses for the doctoral thesis and manuscript. Historical processing scripts remain in [Protocol2023-legacy](https://github.com/pedrobenedetti/Protocol2023-legacy), and earlier EEG feature extraction work remains in [EEG-FeatExt](https://github.com/pedrobenedetti/EEG-FeatExt). Scripts will be added here after review and validation for the final analysis.

## Working definitions

- REY: test score divided by the score obtained during training (`Test score / Training score`). Calculations retain full precision.
- AUT: fluency + flexibility + objective originality (`AUTo`) or subjective originality (`AUTs`). The primary scoring variant has not yet been selected.
- EEG: resting (event 40), REY recall (event 60), and AUT (event 100). EEG quality exclusions are recorded separately from behavioral exclusions.
- The participant is the unit of inference and predictive validation. PCA and elastic net remain exploratory pending review of the pipeline and its results.

## Data

Do not commit EEG recordings, spreadsheets containing names, or directly identifying participant data to this public repository. Local input data and outputs are excluded by `.gitignore`.
