"""Audit the recording inputs for the final theta/alpha band-power workflow.

Workflow stage: input and event validation, before cleaning or spectral estimation.
Input: 24 candidate recordings, subject/channel/ICA configuration and event rules.
Output: 24 subject rows x 20 fields, zero or more issue rows x 3 fields,
and one JSON file with software/configuration provenance.
No EEG samples are modified and no statistical analysis is performed.
"""

from pathlib import Path

# All input and output paths derive from this single editable root.
BASE_DIR = Path(r"D:\Doctorado\protocol2023\analisisFinal")
SCRIPTS_DIR = BASE_DIR / "Scripts"
RAW_DIR = BASE_DIR.parent
OUTPUT_DIR = BASE_DIR / "Resultados" / "EEG" / "PotenciaBandas"

import csv
from collections import Counter
import importlib.metadata
import json
import sys

sys.path.insert(0, str(SCRIPTS_DIR))

import mne
import numpy as np

import config_protocolo as cfg
from config_regiones import REGIONS
from config_sujetos import SUBJECT_CONFIG
from segmentacion import build_intervals, extract_events


EEG_EXCLUSIONS = {"12_test_2023": "EEG technical issue"}
RECORDING_NAMES = {"30_test_2023_merged_raw": "30_test_2023_merged_raw.fif"}
EXPECTED_WINDOWS = 12
FIELDS = (
    "subject", "recording", "status", "error", "sfreq_hz", "n_samples",
    "n_eeg_channels", "missing_region_channels", "missing_reference_channels",
    "missing_bad_channels", "n_bad_channels", "ica_excluded_components",
    "status_channel", "marker_counts", "n_annotations", "annotation_labels",
    "resting_windows", "rey_windows", "aut_windows", "n_issues",
)


def find_recording(subject: str) -> Path | None:
    """Map one configured subject ID to one local BDF/FIF or the merged EDF.

    Input: subject ID string. Output: one existing Path or None. If BDF and
    FIF both exist, the upstream pipeline's BDF-first precedence is retained.
    """
    if subject in RECORDING_NAMES:
        path = RAW_DIR / RECORDING_NAMES[subject]
        return path if path.is_file() else None
    return next((path for extension in (".bdf", ".fif")
                 if (path := RAW_DIR / f"{subject}{extension}").is_file()), None)


def open_header(path: Path):
    """Open one recording lazily; return an MNE Raw with no preload.

    Input: BDF/FIF/EDF path. Output: Raw metadata and on-demand Status data;
    the underlying EEG channels are not loaded into memory by this audit.
    """
    if path.suffix.lower() == ".bdf":
        return mne.io.read_raw_bdf(path, preload=False, verbose=False,
                                   misc=["EXG1", "EXG2"],
                                   exclude=cfg.PREPROCESS["excluded"])
    if path.suffix.lower() == ".edf":
        return mne.io.read_raw_edf(path, preload=False, verbose=False,
                                   stim_channel=cfg.STATUS_CHANNEL,
                                   exclude=cfg.PREPROCESS["excluded"])
    return mne.io.read_raw_fif(path, preload=False, verbose=False)


def inspect_subject(subject: str) -> tuple[dict, list[dict]]:
    """Audit one recording, region map, ICA list and 3 x 12 event windows.

    Input: one ID present in SUBJECT_CONFIG. Output: one summary dictionary
    and zero or more issue dictionaries. A failure affects only this subject.
    """
    settings = SUBJECT_CONFIG[subject]
    row = dict.fromkeys(FIELDS, "")
    row.update(subject=subject, status="review", n_bad_channels=len(settings["bad_channels"]),
               ica_excluded_components=",".join(map(str, settings["ica_exclude"])))
    issues = []
    path = find_recording(subject)
    row["recording"] = str(path if path is not None else
                           RAW_DIR / RECORDING_NAMES.get(subject, f"{subject}.bdf/.fif"))
    if path is None:
        row.update(status="missing", error="Recording not found")
        return row, issues

    raw = None
    try:
        raw = open_header(path)
        row["sfreq_hz"] = float(raw.info["sfreq"])
        row["n_samples"] = int(raw.n_times)
        eeg = [raw.ch_names[i] for i in mne.pick_types(raw.info, eeg=True,
                                                        meg=False, stim=False, exclude=[])]
        row["n_eeg_channels"] = len(eeg)
        missing_regions = sorted(set().union(*REGIONS.values()) - set(eeg))
        missing_reference = sorted({"EXG1", "EXG2"} - set(raw.ch_names))
        missing_bad = sorted(set(settings["bad_channels"]) - set(raw.ch_names))
        row["missing_region_channels"] = ",".join(missing_regions)
        row["missing_reference_channels"] = ",".join(missing_reference)
        row["missing_bad_channels"] = ",".join(missing_bad)
        labels = Counter(str(label) for label in raw.annotations.description)
        row["n_annotations"] = len(raw.annotations)
        row["annotation_labels"] = json.dumps(labels, ensure_ascii=False, sort_keys=True)
        if any(index < 0 or index >= cfg.ICA_SETTINGS["n_components"]
               for index in settings["ica_exclude"]):
            issues.append(dict(subject=subject, condition="all", message="ICA index out of range"))
        for name, missing in (("region", missing_regions), ("reference", missing_reference),
                              ("bad", missing_bad)):
            if missing:
                issues.append(dict(subject=subject, condition="all",
                                   message=f"Missing {name} channels: {missing}"))

        row["status_channel"] = cfg.STATUS_CHANNEL in raw.ch_names
        if row["status_channel"]:
            events = extract_events(raw, cfg.STATUS_CHANNEL, cfg.STATUS_MASK)
            row["marker_counts"] = json.dumps(
                {str(code): sum(e["code"] == code for e in events)
                 for code in cfg.PROTOCOL}, sort_keys=True)
            _, windows, problems = build_intervals(
                events, raw.n_times, raw.info["sfreq"], cfg.PROTOCOL,
                cfg.WINDOW_SECONDS, cfg.MARK_TOLERANCE_SECONDS, cfg.REMAINDER_POLICY)
            for problem in problems:
                issues.append(dict(subject=subject, condition=problem["condition"],
                                   message=problem["message"]))
            for code, field in ((40, "resting_windows"), (60, "rey_windows"),
                                (100, "aut_windows")):
                row[field] = sum(window["condition"] == code for window in windows)
                if row[field] != EXPECTED_WINDOWS:
                    issues.append(dict(subject=subject, condition=code,
                                       message=f"Expected {EXPECTED_WINDOWS} windows, got {row[field]}"))
        else:
            issues.append(dict(subject=subject, condition="all",
                               message="Status absent; cannot verify condition timing"))
        row["n_issues"] = len(issues)
        row["status"] = "ready" if not issues else "review"
    except Exception as error:
        row.update(status="error", error=f"{type(error).__name__}: {error}")
    finally:
        if raw is not None:
            raw.close()
    return row, issues


def write_csv(path: Path, rows: list[dict], fields: tuple[str, ...]) -> None:
    """Replace one named UTF-8 CSV from N dictionaries (N x len(fields))."""
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    """Audit 24 candidates, then replace stable local reports; never fit ICA."""
    if not SCRIPTS_DIR.is_dir():
        raise FileNotFoundError(f"Scripts directory missing: {SCRIPTS_DIR}")
    selected = sorted(set(SUBJECT_CONFIG) - set(EEG_EXCLUSIONS))
    rows, issues = [], []
    for subject in selected:
        row, subject_issues = inspect_subject(subject)
        rows.append(row)
        issues.extend(subject_issues)
        print(f"{subject}: {row['status']}; {row['recording']}")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    write_csv(OUTPUT_DIR / "auditoria_entradas.csv", rows, FIELDS)
    write_csv(OUTPUT_DIR / "auditoria_problemas.csv", issues,
              ("subject", "condition", "message"))
    versions = {"python": sys.version, "mne": mne.__version__,
                "numpy": np.__version__}
    for package in ("scipy", "pandas", "cmocean", "pingouin"):
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = None
    manifest = dict(versions=versions, base_dir=str(BASE_DIR), raw_dir=str(RAW_DIR),
                    outputs=str(OUTPUT_DIR), expected_windows=EXPECTED_WINDOWS,
                    eeg_exclusions=EEG_EXCLUSIONS, recording_names=RECORDING_NAMES,
                    subjects=selected, bands={"theta": [4, 8], "alpha": [8, 12]},
                    preprocessing=cfg.PREPROCESS, ica=cfg.ICA_SETTINGS,
                    region_names=list(REGIONS), protocol=cfg.PROTOCOL)
    (OUTPUT_DIR / "auditoria_entorno.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
    counts = Counter(row["status"] for row in rows)
    print(f"Audit saved in {OUTPUT_DIR}; participants={len(rows)}; statuses={dict(counts)}")


if __name__ == "__main__":
    main()
