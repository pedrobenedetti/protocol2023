"""Re-extract full 60 s EEG conditions and integrate theta/alpha PSD per 5 s.

Workflow: verified historical clean_raw.fif -> corrected event intervals ->
5 s windows -> channel band power -> zone means -> subject-condition means.
Run on Pedro's local Windows computer; no ICA is fitted by this script.
"""
from pathlib import Path
import hashlib
import importlib.metadata
import inspect
import json
import os
import sys
from uuid import uuid4

# EDIT ONLY THIS ROOT PATH when moving the project.
BASE_DIR = Path(r"D:\Doctorado\protocol2023\analisisFinal")
SCRIPT_DIR = BASE_DIR / "Scripts"
DATA_DIR = BASE_DIR.parent
CACHE_DIR = DATA_DIR / "cache_pipeline"
OUTPUT_DIR = BASE_DIR / "Resultados" / "EEG" / "PotenciaBandas"
sys.path.insert(0, str(SCRIPT_DIR))

import mne
import numpy as np
import pandas as pd
from scipy.integrate import trapezoid

import config_protocolo as cfg
import features as fx
from config_regiones import REGIONS
from config_sujetos import SUBJECT_CONFIG
from salidas import jsonable, sha256_file
from segmentacion import extract_events

BANDS_HZ = {"theta": (4.0, 8.0), "alpha": (8.0, 12.0)}
WINDOW_SECONDS = 5
MARK_TOLERANCE_SECONDS = cfg.MARK_TOLERANCE_SECONDS
# Manually adjudicated by Pedro using the following screen transition.
SINGLE_MARKER_POSITION = {
    ("02_test_2023", 60): "second",
    ("13_test_2023", 60): "first",
    ("29_test_2023", 60): "second",
    ("11_test_2023", 40): "first",
    ("15_test_2023", 40): "first",
    ("24_test_2023", 40): "second",
    ("22_test_2023", 100): "second",
    ("34_test_2023", 100): "first",
}
EXCLUDED_EEG = {"12_test_2023"}
EXPECTED_CONDITIONS = (40, 60, 100)


def versions():
    """Return installed version strings; no participant data are involved."""
    return {name: importlib.metadata.version(name)
            for name in ("mne", "numpy", "scipy", "scikit-learn", "pandas")}


def cache_for_subject(subject, settings, package_versions):
    """Verify historical input/code/config/runtime and hashes, then return clean FIF path.

    Inputs: subject key, bad/ICA settings, package versions. Output: (Path,
    provenance dict). Does not read EEG into memory, modify files, or refit ICA.
    """
    source = next((p for p in (DATA_DIR / f"{subject}.bdf", DATA_DIR / f"{subject}.fif")
                   if p.is_file()), None)
    if source is None:
        raise FileNotFoundError(f"{subject}: source BDF/FIF missing in {DATA_DIR}")
    fingerprint = dict(
        input=str(source.resolve()), input_sha256=sha256_file(source),
        preprocessing=cfg.PREPROCESS, ica=cfg.ICA_SETTINGS,
        subject_settings=settings,
        versions={k: package_versions[k] for k in
                  ("mne", "numpy", "scipy", "scikit-learn")},
        code=inspect.getsource(fx.preprocessing_mne) + inspect.getsource(fx.make_ICA))
    digest = hashlib.sha256(json.dumps(jsonable(fingerprint), sort_keys=True).encode()).hexdigest()
    folder = CACHE_DIR / subject / digest[:20]
    manifest, clean, ica = folder / "cache.json", folder / "clean_raw.fif", folder / "solution-ica.fif"
    if not all(p.is_file() for p in (manifest, clean, ica)):
        raise FileNotFoundError(f"{subject}: matching clean/ICA cache missing: {folder}. "
                                "Check the local environment and original processing configuration.")
    stored = json.loads(manifest.read_text(encoding="utf-8"))
    if stored.get("fingerprint") != jsonable(fingerprint):
        raise ValueError(f"{subject}: cache fingerprint differs from source, preprocessing, ICA, "
                         "manual settings, versions or cleaning code")
    if stored.get("raw_sha256") != sha256_file(clean) or stored.get("ica_sha256") != sha256_file(ica):
        raise ValueError(f"{subject}: cache file hash mismatch")
    return clean, {"source": str(source), "source_sha256": fingerprint["input_sha256"],
                   "clean": str(clean), "clean_sha256": stored["raw_sha256"],
                   "ica": str(ica), "ica_sha256": stored["ica_sha256"],
                   "cache_fingerprint_sha256": digest}


def intervals_for_subject(subject, events, n_times, sfreq):
    """Return three blocks and 36 windows in sample coordinates [start, stop).

    Input: marker list with sample/code, signal length and Hz. A single marker
    requires an explicit first/second decision and the corresponding next-screen
    marker 50/70/110. For a lone first marker it occurs ~60 s before the screen;
    for a lone second marker ~30 s before it. End is the actual screen sample,
    and start is exactly 60 s earlier. In the usual two-marker case the first
    marker is the start and the second must be ~30 s after it.
    """
    step = int(round(WINDOW_SECONDS * sfreq))
    length = 12 * step
    half = length // 2
    tolerance = int(round(MARK_TOLERANCE_SECONDS * sfreq))
    if step < 1 or abs(step / sfreq - WINDOW_SECONDS) > 1 / sfreq:
        raise ValueError(f"Invalid 5 s sampling grid: {sfreq}")
    blocks, windows = [], []
    for condition in EXPECTED_CONDITIONS:
        rule = cfg.PROTOCOL[condition]
        if rule["duration_s"] != 60 or rule["repeated_offsets_s"] != [30.0]:
            raise ValueError(f"Unexpected protocol configuration for {condition}")
        markers = [e for e in events if e["code"] == condition]
        screen_code = {40: 50, 60: 70, 100: 110}[condition]
        if len(markers) not in (1, 2):
            raise ValueError(f"{subject} {rule['name']}: expected 1 or 2 marks; found {len(markers)}")
        if len(markers) == 1:
            position = SINGLE_MARKER_POSITION.get((subject, condition))
            if position not in ("first", "second"):
                raise ValueError(f"{subject} {rule['name']}: single marker without adjudication")
            following = [e for e in events if e["code"] == screen_code
                         and e["sample"] > markers[0]["sample"]]
            if not following:
                raise ValueError(f"{subject} {rule['name']}: screen marker {screen_code} missing")
            screen = following[0]
            stop = screen["sample"]
            start = stop - length
            expected = start if position == "first" else start + half
            if abs(markers[0]["sample"] - expected) > tolerance:
                raise ValueError(f"{subject} {rule['name']}: {position} mark differs from "
                                 f"screen-derived position by {(markers[0]['sample'] - expected)/sfreq:.3f} s")
            method = "single_mark_screen"
        else:
            if (subject, condition) in SINGLE_MARKER_POSITION:
                raise ValueError(f"{subject} {rule['name']}: manual single-marker rule but two marks found")
            start = markers[0]["sample"]
            stop = start + length
            if abs(markers[1]["sample"] - (start + half)) > tolerance:
                raise ValueError(f"{subject} {rule['name']}: second mark outside 30 s tolerance")
            following = [e for e in events if e["code"] == screen_code
                         and e["sample"] > markers[1]["sample"]]
            screen = following[0] if following else None
            if screen is not None and abs(screen["sample"] - stop) > tolerance:
                raise ValueError(f"{subject} {rule['name']}: next screen outside 60 s tolerance")
            position = "both"
            method = "two_marks"
        if start < 0 or stop > n_times or stop - start != length:
            raise ValueError(f"{subject} {rule['name']}: 60 s interval outside recording")
        relevant_codes = set(EXPECTED_CONDITIONS) | {50, 70, 110}
        unexpected = [e for e in events if start < e["sample"] < stop
                      and e["code"] in relevant_codes
                      and not (e["code"] == condition and
                               (abs(e["sample"] - start) <= tolerance or
                                abs(e["sample"] - (start + half)) <= tolerance))]
        if unexpected:
            raise ValueError(f"{subject} {rule['name']}: phase marker inside reconstructed interval: {unexpected}")
        blocks.append(dict(subject=subject, condition=rule["name"], condition_code=condition,
                           start_sample=start, stop_sample=stop,
                           start_s=start / sfreq, stop_s=stop / sfreq,
                           observed_marker_samples=[e["sample"] for e in markers],
                           screen_sample=screen["sample"] if screen else None,
                           position=position, method=method))
        for index in range(12):
            windows.append(dict(subject=subject, condition=rule["name"],
                                condition_code=condition, epoch=index + 1,
                                start_sample=start + index * step,
                                stop_sample=start + (index + 1) * step))
    ordered = sorted(blocks, key=lambda b: b["start_sample"])
    if any(a["stop_sample"] > b["start_sample"] for a, b in zip(ordered, ordered[1:])):
        raise ValueError(f"{subject}: reconstructed conditions overlap")
    return blocks, windows


def validate_regions(raw):
    """Map five disjoint zones to EEG channel indices; require all channels."""
    eeg = set(raw.ch_names[i] for i in mne.pick_types(raw.info, eeg=True, exclude=[]))
    all_names = [channel for names in REGIONS.values() for channel in names]
    if len(set(all_names)) != len(all_names) or set(all_names) != eeg:
        raise ValueError(f"Region definitions must partition EEG channels; "
                         f"missing={sorted(set(all_names)-eeg)} extra={sorted(eeg-set(all_names))}")
    if len(REGIONS) != 5 or raw.info["bads"]:
        raise ValueError(f"Expected five zones and fully interpolated clean EEG; bads={raw.info['bads']}")
    return {zone: [raw.ch_names.index(ch) for ch in names] for zone, names in REGIONS.items()}


def validate_annotations(raw, windows):
    """Reject epochs touching any BAD or boundary annotation (seconds from Raw start)."""
    sfreq = raw.info["sfreq"]
    for ann in raw.annotations:
        if "bad" not in ann["description"].lower() and "boundary" not in ann["description"].lower():
            continue
        onset = ann["onset"] - raw.first_time
        end = onset + ann["duration"]
        for window in windows:
            a, b = window["start_sample"] / sfreq, window["stop_sample"] / sfreq
            if (a <= onset < b) if ann["duration"] == 0 else (a < end and b > onset):
                raise ValueError(f"{window['subject']} {window['condition']} epoch {window['epoch']} "
                                 f"crosses {ann['description']} annotation")


def power_rows(raw, windows, zone_indices):
    """Return 120 rows/condition: epoch x 5 zones x 2 bands, power in µV².

    Input: cleaned Raw and 36 5 s intervals. Welch: full 5 s Hamming window,
    0.2 Hz bins at 500 Hz, PSD density V²/Hz, no overlap. Trapezoidal integral
    includes both band edges; mean channel powers (linear scale) within zones.
    """
    sfreq = raw.info["sfreq"]
    rows = []
    for window in windows:
        a, b = window["start_sample"], window["stop_sample"]
        data = raw.get_data(start=a, stop=b, picks="eeg")
        if not np.isfinite(data).all():
            raise ValueError(f"{window['subject']}: nonfinite EEG in epoch {window['epoch']}")
        eeg_indices = list(mne.pick_types(raw.info, eeg=True, exclude=[]))
        psd, freq = mne.time_frequency.psd_array_welch(
            data, sfreq=sfreq, fmin=4, fmax=12, n_fft=b-a, n_per_seg=b-a,
            n_overlap=0, window="hamming", average="mean", verbose=False)
        for band, (lo, hi) in BANDS_HZ.items():
            mask = (freq >= lo - 1e-9) & (freq <= hi + 1e-9)
            if mask.sum() < 2 or abs(freq[mask][0]-lo) > 1e-9 or abs(freq[mask][-1]-hi) > 1e-9:
                raise ValueError(f"{band}: PSD grid missing band edge; cannot integrate exactly")
            channel_power = trapezoid(psd[:, mask], x=freq[mask], axis=-1) * 1e12
            for zone, raw_indices in zone_indices.items():
                positions = [eeg_indices.index(i) for i in raw_indices]
                value = float(np.mean(channel_power[positions]))
                if not np.isfinite(value) or value < 0:
                    raise ValueError(f"{window['subject']} {zone} {band}: invalid power {value}")
                rows.append(dict(subject=window["subject"], condition=window["condition"],
                                 condition_code=window["condition_code"], epoch=window["epoch"],
                                 zone=zone, band=band, power_uv2=value,
                                 start_s=a/sfreq, stop_s=b/sfreq,
                                 n_channels=len(raw_indices)))
    return rows


def replace_outputs(frames, provenance):
    """Overwrite stable CSV/JSON names after every subject has succeeded."""
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    for name, frame in frames.items():
        target = OUTPUT_DIR / f"{name}.csv"
        temporary = target.with_name(f".{name}.{uuid4().hex}.tmp")
        try:
            frame.to_csv(temporary, index=False, encoding="utf-8-sig", float_format="%.17g")
            os.replace(temporary, target)
        finally:
            temporary.unlink(missing_ok=True)
    target = OUTPUT_DIR / "power_provenance.json"
    temporary = target.with_name(f".{target.name}.{uuid4().hex}.tmp")
    try:
        temporary.write_text(json.dumps(jsonable(provenance), indent=2, ensure_ascii=False), encoding="utf-8")
        os.replace(temporary, target)
    finally:
        temporary.unlink(missing_ok=True)


def main():
    """Re-extract all eligible subjects or fail without publishing partial data."""
    subjects = [s for s in SUBJECT_CONFIG if s not in EXCLUDED_EEG]
    if len(subjects) != 24 or set(EXCLUDED_EEG) - set(SUBJECT_CONFIG):
        raise ValueError("Expected 24 EEG candidates and exclusion of participant 12")
    if set(SINGLE_MARKER_POSITION) - {(s, c) for s in subjects for c in EXPECTED_CONDITIONS}:
        raise ValueError("Single-marker adjudication refers to unknown participant/condition")
    package_versions = versions()
    rows, blocks, windows_all, sources = [], [], [], []
    for subject in subjects:
        print(f"Verifying and extracting {subject} ...", flush=True)
        clean_path, origin = cache_for_subject(subject, SUBJECT_CONFIG[subject], package_versions)
        raw = mne.io.read_raw_fif(clean_path, preload=False, verbose="ERROR")
        if cfg.STATUS_CHANNEL not in raw.ch_names:
            raise ValueError(f"{subject}: Status absent in clean FIF")
        zone_indices = validate_regions(raw)
        events = extract_events(raw, cfg.STATUS_CHANNEL, cfg.STATUS_MASK)
        subject_blocks, subject_windows = intervals_for_subject(subject, events, raw.n_times, raw.info["sfreq"])
        validate_annotations(raw, subject_windows)
        rows.extend(power_rows(raw, subject_windows, zone_indices))
        blocks.extend(subject_blocks)
        windows_all.extend(subject_windows)
        sources.append(dict(subject=subject, **origin, sfreq=raw.info["sfreq"], n_events=len(events)))
        raw.close()
    epochs = pd.DataFrame(rows)
    subject_means = (epochs.groupby(["subject", "condition", "condition_code", "zone", "band"],
                                     as_index=False, sort=False)
                     .agg(mean_power_uv2=("power_uv2", "mean"), n_epochs=("power_uv2", "size"),
                          n_channels=("n_channels", "first")))
    if (len(epochs), len(subject_means), len(blocks), len(windows_all)) != (8640, 720, 72, 864):
        raise ValueError("Unexpected output dimensions; no files were overwritten")
    if not subject_means["n_epochs"].eq(12).all():
        raise ValueError("Subject-condition-zone-band with fewer than 12 epochs")
    provenance = dict(script="eeg_power/extract_theta_alpha_power.py",
                      input_root=str(DATA_DIR), output_root=str(OUTPUT_DIR),
                      cache_root=str(CACHE_DIR), subject_count=len(subjects),
                      excluded_eeg=sorted(EXCLUDED_EEG), manual_marker_positions={
                          f"{s}:{c}": position for (s, c), position in SINGLE_MARKER_POSITION.items()},
                      versions={"python": sys.version, **package_versions},
                      bands_hz=BANDS_HZ, method="Welch density, full 5 s Hamming window; "
                      "trapezoidal integration including band endpoints; mean channels in "
                      "zone, then mean 12 epochs; linear power in microvolt squared",
                      source_cache=sources, regions=REGIONS,
                      statistical_exclusions="Deferred pending behavioral outlier review; no tests here")
    replace_outputs(dict(power_epochs=epochs, power_subject_condition_zone=subject_means,
                         power_intervals=pd.DataFrame(blocks),
                         power_windows=pd.DataFrame(windows_all)), provenance)
    print(f"Complete: {len(subjects)} participants, {len(epochs)} epoch-zone-band values; "
          f"outputs in {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
