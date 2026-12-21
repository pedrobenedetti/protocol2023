"""Re-extract full 60 s EEG conditions and integrate theta/alpha PSD per 5 s.

Workflow: verified historical clean_raw.fif -> corrected event intervals ->
5 s windows -> channel PSD archive and band power -> zone means ->
subject-condition means. All 12 windows are retained in each condition.
Run on Pedro's local Windows computer; no ICA is fitted by this script.
"""
from pathlib import Path
import hashlib
import importlib.metadata
import inspect
import json
import os
import sys
from tempfile import TemporaryDirectory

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
SFREQ_HZ = 500.0
N_EPOCHS = 12
PSD_RANGE_HZ = (1.0, 30.0)
FREQUENCIES_HZ = np.arange(5, 151, dtype=float) / WINDOW_SECONDS
CHANNEL_NAMES = [f"{bank}{number}" for bank in "ABCD" for number in range(1, 33)]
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
EXCLUDED_EEG = {"12_test_2023", "23_test_2023"}
EXPECTED_CONDITIONS = (40, 60, 100)


def versions():
    """Return installed version strings; no participant data are involved."""
    packages = ("mne", "numpy", "scipy", "scikit-learn", "pandas",
                "mne-connectivity", "matplotlib", "specparam")
    result = {}
    for name in packages:
        try:
            result[name] = importlib.metadata.version(name)
        except importlib.metadata.PackageNotFoundError:
            result[name] = None
    return result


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
    marker is the start and the second must be ~30 s after it. A later screen
    does not change that 60 s interval. If a screen is slightly earlier than
    the nominal end, anchor the full block to it within the timing tolerance
    to avoid sampling the following task.
    """
    step = int(round(WINDOW_SECONDS * sfreq))
    length = N_EPOCHS * step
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
            nominal_stop = markers[0]["sample"] + (length if position == "first" else half)
            stop = screen["sample"]
            start = stop - length
            expected = start if position == "first" else start + half
            if abs(markers[0]["sample"] - expected) > tolerance:
                raise ValueError(f"{subject} {rule['name']}: {position} mark differs from "
                                 f"screen-derived position by {(markers[0]['sample'] - expected)/sfreq:.3f} s; "
                                 f"mark={markers[0]['sample']/sfreq:.3f} s, "
                                 f"screen {screen_code}={screen['sample']/sfreq:.3f} s, "
                                 f"observed gap={(screen['sample']-markers[0]['sample'])/sfreq:.3f} s")
            method = "single_mark_screen"
        else:
            if (subject, condition) in SINGLE_MARKER_POSITION:
                raise ValueError(f"{subject} {rule['name']}: manual single-marker rule but two marks found")
            start = markers[0]["sample"]
            stop = start + length
            nominal_stop = stop
            if abs(markers[1]["sample"] - (start + half)) > tolerance:
                raise ValueError(f"{subject} {rule['name']}: second mark outside 30 s tolerance; "
                                 f"first={start/sfreq:.3f} s, second={markers[1]['sample']/sfreq:.3f} s, "
                                 f"gap={(markers[1]['sample']-start)/sfreq:.3f} s")
            following = [e for e in events if e["code"] == screen_code
                         and e["sample"] > markers[1]["sample"]]
            screen = following[0] if following else None
            # Two observed marks locate the block. The next screen can be
            # delayed (e.g., by an intervening wait); only an early transition
            # can cut into the intended EEG condition. Keep a strict guard
            # against a screen substantially earlier than the nominal end.
            if screen is not None and screen["sample"] < stop - tolerance:
                raise ValueError(f"{subject} {rule['name']}: screen {screen_code} occurs before "
                                 f"the 60 s block ends; first={start/sfreq:.3f} s, "
                                 f"second={markers[1]['sample']/sfreq:.3f} s, "
                                 f"next screen={screen['sample']/sfreq:.3f} s, "
                                 f"nominal end={stop/sfreq:.3f} s, "
                                 f"screen delay={(screen['sample']-stop)/sfreq:.3f} s")
            position = "both"
            method = "two_marks"
            if screen is not None and screen["sample"] < stop:
                stop = screen["sample"]
                start = stop - length
                method = "two_marks_early_screen"
                if abs(markers[1]["sample"] - (start + half)) > tolerance:
                    raise ValueError(f"{subject} {rule['name']}: second mark inconsistent with early screen")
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
                           screen_delay_s=(screen["sample"] - nominal_stop) / sfreq if screen else None,
                           position=position, method=method))
        for index in range(N_EPOCHS):
            windows.append(dict(subject=subject, condition=rule["name"],
                                condition_code=condition, epoch=index + 1,
                                start_sample=start + index * step,
                                stop_sample=start + (index + 1) * step))
    ordered = sorted(blocks, key=lambda b: b["start_sample"])
    if any(a["stop_sample"] > b["start_sample"] for a, b in zip(ordered, ordered[1:])):
        raise ValueError(f"{subject}: reconstructed conditions overlap")
    return blocks, windows


def validate_regions(raw):
    """Return zone -> indices into the fixed 128-channel BioSemi PSD axis.

    Input: cleaned Raw with EEG channels A1..D32. Output: five lists of integer
    indices in CHANNEL_NAMES order, independent of the channel order in the FIF.
    Every EEG channel must belong to exactly one zone.
    """
    eeg = set(raw.ch_names[i] for i in mne.pick_types(raw.info, eeg=True, exclude=[]))
    all_names = [channel for names in REGIONS.values() for channel in names]
    if (len(set(all_names)) != len(all_names) or set(all_names) != eeg
            or eeg != set(CHANNEL_NAMES)):
        raise ValueError(f"Region definitions must partition EEG channels; "
                         f"missing={sorted(set(all_names)-eeg)} extra={sorted(eeg-set(all_names))}")
    if len(REGIONS) != 5 or raw.info["bads"]:
        raise ValueError(f"Expected five zones and fully interpolated clean EEG; bads={raw.info['bads']}")
    return {zone: [CHANNEL_NAMES.index(ch) for ch in names] for zone, names in REGIONS.items()}


def validate_recording_boundaries(raw, blocks):
    """Ensure that the 60 s blocks do not cross a recording discontinuity.

    Input: cleaned Raw and three block intervals. Output: None or ValueError.
    No residual artifact annotations are used to reject epochs. Only actual
    recording joins or acquisition skips invalidate a continuous interval.
    """
    sfreq = raw.info["sfreq"]
    for ann in raw.annotations:
        description = ann["description"].lower()
        if "boundary" not in description and "acq_skip" not in description:
            continue
        onset = ann["onset"] - raw.first_time
        end = onset + ann["duration"]
        for block in blocks:
            a, b = block["start_sample"] / sfreq, block["stop_sample"] / sfreq
            crosses = (a < onset < b) if ann["duration"] == 0 else (a < end and b > onset)
            if crosses:
                raise ValueError(f"{block['subject']} {block['condition']}: block crosses "
                                 f"recording discontinuity {ann['description']}")


def power_rows(raw, windows, zone_indices):
    """Return (360 epoch-zone-band rows, subject PSD array).

    Inputs: cleaned Raw, 36 five-second intervals, and zone -> PSD channel
    indices. Subject PSD shape: (3 conditions, 12 epochs, 128 channels,
    146 frequencies), float64, in µV²/Hz. Each epoch uses a full 5 s Hamming
    window (one Welch segment) with 0.2 Hz frequency spacing and no overlap.
    Trapezoidal integration includes both edges of each band. Channel powers
    are averaged in the linear domain within each zone, in µV².
    """
    sfreq = raw.info["sfreq"]
    if sfreq != SFREQ_HZ:
        raise ValueError(f"Expected cleaned sampling rate {SFREQ_HZ} Hz, got {sfreq} Hz")
    subject_psd = np.empty((len(EXPECTED_CONDITIONS), N_EPOCHS, len(CHANNEL_NAMES),
                            len(FREQUENCIES_HZ)), dtype=np.float64)
    filled = set()
    rows = []
    for window in windows:
        a, b = window["start_sample"], window["stop_sample"]
        # Reading explicit names preserves the same channel axis across subjects.
        # Do not reject residual artifact annotations or change the cached Raw.
        data = raw.get_data(start=a, stop=b, picks=CHANNEL_NAMES, reject_by_annotation=None)
        if data.shape != (len(CHANNEL_NAMES), int(SFREQ_HZ * WINDOW_SECONDS)):
            raise ValueError(f"Unexpected epoch data shape: {data.shape}")
        if not np.isfinite(data).all():
            raise ValueError(f"{window['subject']}: nonfinite EEG in epoch {window['epoch']}")
        # One tapered periodogram per epoch; preserve the full spectrum before
        # integration for subsequent periodic/aperiodic parameterization.
        psd, freq = mne.time_frequency.psd_array_welch(
            data, sfreq=sfreq, fmin=PSD_RANGE_HZ[0], fmax=PSD_RANGE_HZ[1],
            n_fft=b-a, n_per_seg=b-a, n_overlap=0, window="hamming",
            average="mean", remove_dc=True, verbose=False)
        if freq.shape != FREQUENCIES_HZ.shape or not np.allclose(freq, FREQUENCIES_HZ, rtol=0, atol=1e-9):
            raise ValueError(f"Unexpected PSD frequency grid: {freq}")
        if psd.shape != (len(CHANNEL_NAMES), len(FREQUENCIES_HZ)):
            raise ValueError(f"Unexpected PSD shape: {psd.shape}")
        psd = psd * 1e12  # MNE EEG data in volts -> density in µV²/Hz.
        if not np.isfinite(psd).all() or np.any(psd < 0):
            raise ValueError(f"{window['subject']}: invalid PSD in epoch {window['epoch']}")
        position = (EXPECTED_CONDITIONS.index(window["condition_code"]), window["epoch"] - 1)
        if position in filled or not 0 <= position[1] < N_EPOCHS:
            raise ValueError(f"Invalid or duplicate epoch index: {position}")
        subject_psd[position] = psd
        filled.add(position)
        for band, (lo, hi) in BANDS_HZ.items():
            mask = (freq >= lo - 1e-9) & (freq <= hi + 1e-9)
            if mask.sum() < 2 or abs(freq[mask][0]-lo) > 1e-9 or abs(freq[mask][-1]-hi) > 1e-9:
                raise ValueError(f"{band}: PSD grid missing band edge; cannot integrate exactly")
            channel_power = trapezoid(psd[:, mask], x=freq[mask], axis=-1)
            for zone, positions in zone_indices.items():
                value = float(np.mean(channel_power[positions]))
                if not np.isfinite(value) or value < 0:
                    raise ValueError(f"{window['subject']} {zone} {band}: invalid power {value}")
                rows.append(dict(subject=window["subject"], condition=window["condition"],
                                 condition_code=window["condition_code"], epoch=window["epoch"],
                                 zone=zone, band=band, power_uv2=value,
                                 start_s=a/sfreq, stop_s=b/sfreq,
                                 n_channels=len(positions)))
    if len(filled) != len(EXPECTED_CONDITIONS) * N_EPOCHS:
        raise ValueError("Incomplete subject PSD array")
    return rows, subject_psd


def replace_outputs(frames, psd_array, subjects, provenance):
    """Write CSV/NPZ/JSON outputs after a complete, validated extraction.

    Inputs: four data frames, PSD tensor (23,3,12,128,146), subject axis and
    provenance dict. Outputs: six stable local filenames. Stage every file
    before replacement; publish the checksum manifest last. An interrupted
    replacement is detectable by comparing the recorded output hashes.
    """
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".power_stage_", dir=OUTPUT_DIR) as stage_dir:
        stage = Path(stage_dir)
        for name, frame in frames.items():
            frame.to_csv(stage / f"{name}.csv", index=False, encoding="utf-8-sig", float_format="%.17g")
        zone_by_channel = {ch: zone for zone, channels in REGIONS.items() for ch in channels}
        np.savez_compressed(
            stage / "power_psd.npz", psd_uv2_hz=psd_array,
            subject_names=np.asarray(subjects, dtype=str),
            condition_codes=np.asarray(EXPECTED_CONDITIONS, dtype=int),
            condition_names=np.asarray([cfg.PROTOCOL[c]["name"] for c in EXPECTED_CONDITIONS], dtype=str),
            epoch_numbers=np.arange(1, N_EPOCHS + 1),
            channel_names=np.asarray(CHANNEL_NAMES, dtype=str),
            channel_zones=np.asarray([zone_by_channel[ch] for ch in CHANNEL_NAMES], dtype=str),
            frequencies_hz=FREQUENCIES_HZ, sfreq_hz=np.asarray(SFREQ_HZ))
        files = sorted(stage.iterdir())
        provenance["output_sha256"] = {p.name: sha256_file(p) for p in files}
        manifest = stage / "power_provenance.json"
        manifest.write_text(json.dumps(jsonable(provenance), indent=2, ensure_ascii=False,
                                       allow_nan=False), encoding="utf-8")
        for file in files + [manifest]:
            os.replace(file, OUTPUT_DIR / file.name)


def main():
    """Re-extract all eligible subjects or fail without publishing partial data."""
    subjects = [s for s in SUBJECT_CONFIG if s not in EXCLUDED_EEG]
    if len(subjects) != 23 or set(EXCLUDED_EEG) - set(SUBJECT_CONFIG):
        raise ValueError("Expected 23 EEG candidates after excluding participants 12 and 23")
    if set(SINGLE_MARKER_POSITION) - {(s, c) for s in subjects for c in EXPECTED_CONDITIONS}:
        raise ValueError("Single-marker adjudication refers to unknown participant/condition")
    package_versions = versions()
    rows, blocks, windows_all, sources = [], [], [], []
    psd_array = np.empty((len(subjects), len(EXPECTED_CONDITIONS), N_EPOCHS,
                          len(CHANNEL_NAMES), len(FREQUENCIES_HZ)), dtype=np.float64)
    for subject_index, subject in enumerate(subjects):
        print(f"Verifying and extracting {subject} ...", flush=True)
        clean_path, origin = cache_for_subject(subject, SUBJECT_CONFIG[subject], package_versions)
        raw = mne.io.read_raw_fif(clean_path, preload=False, verbose="ERROR")
        try:
            if cfg.STATUS_CHANNEL not in raw.ch_names:
                raise ValueError(f"{subject}: Status absent in clean FIF")
            if raw.info["sfreq"] != SFREQ_HZ:
                raise ValueError(f"{subject}: unexpected cleaned sampling rate {raw.info['sfreq']}")
            zone_indices = validate_regions(raw)
            events = extract_events(raw, cfg.STATUS_CHANNEL, cfg.STATUS_MASK)
            subject_blocks, subject_windows = intervals_for_subject(subject, events, raw.n_times, raw.info["sfreq"])
            validate_recording_boundaries(raw, subject_blocks)
            subject_rows, psd_array[subject_index] = power_rows(raw, subject_windows, zone_indices)
            rows.extend(subject_rows)
            blocks.extend(subject_blocks)
            windows_all.extend(subject_windows)
            sources.append(dict(subject=subject, **origin, sfreq=raw.info["sfreq"], n_events=len(events)))
        finally:
            raw.close()
    epochs = pd.DataFrame(rows)
    subject_means = (epochs.groupby(["subject", "condition", "condition_code", "zone", "band"],
                                     as_index=False, sort=False)
                     .agg(mean_power_uv2=("power_uv2", "mean"), n_epochs=("power_uv2", "size"),
                          n_channels=("n_channels", "first")))
    if (len(epochs), len(subject_means), len(blocks), len(windows_all)) != (8280, 690, 69, 828):
        raise ValueError("Unexpected output dimensions; no files were overwritten")
    if epochs.duplicated(["subject", "condition_code", "epoch", "zone", "band"]).any():
        raise ValueError("Duplicate epoch-zone-band keys; no files were overwritten")
    if not subject_means["n_epochs"].eq(N_EPOCHS).all():
        raise ValueError("Subject-condition-zone-band with fewer than 12 epochs")
    provenance = dict(script="eeg_power/extract_theta_alpha_power.py",
                      input_root=str(DATA_DIR), output_root=str(OUTPUT_DIR),
                      cache_root=str(CACHE_DIR), subject_count=len(subjects),
                      excluded_eeg=sorted(EXCLUDED_EEG), manual_marker_positions={
                          f"{s}:{c}": position for (s, c), position in SINGLE_MARKER_POSITION.items()},
                      versions={"python": sys.version, "executable": sys.executable, **package_versions},
                      script_sha256=sha256_file(Path(__file__)),
                      bands_hz=BANDS_HZ, sfreq_hz=SFREQ_HZ, window_seconds=WINDOW_SECONDS,
                      epochs_per_condition=N_EPOCHS, marker_tolerance_seconds=MARK_TOLERANCE_SECONDS,
                      artifact_policy="All 12 epochs retained; no additional residual artifact rejection. "
                                      "Invalid timing, recording discontinuities and nonfinite data stop extraction.",
                      psd_archive={"file": "power_psd.npz", "array": "psd_uv2_hz", "shape": psd_array.shape,
                                   "axes": ["subject", "condition", "epoch", "channel", "frequency"],
                                   "units": "µV²/Hz", "frequency_range_hz": PSD_RANGE_HZ,
                                   "frequency_spacing_hz": 1/WINDOW_SECONDS, "dtype": str(psd_array.dtype)},
                      method="Welch density, one full 5 s Hamming window with DC removal and no overlap; "
                      "trapezoidal integration including band endpoints; mean channels in "
                      "zone, then mean 12 epochs; linear power in microvolt squared",
                      source_cache=sources, regions=REGIONS,
                      statistical_exclusions="Deferred pending behavioral outlier review; no tests here")
    replace_outputs(dict(power_epochs=epochs, power_subject_condition_zone=subject_means,
                         power_intervals=pd.DataFrame(blocks),
                         power_windows=pd.DataFrame(windows_all)), psd_array, subjects, provenance)
    print(f"Complete: {len(subjects)} participants, {len(epochs)} epoch-zone-band values; "
          f"outputs in {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
