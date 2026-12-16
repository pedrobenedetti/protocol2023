"""List every recorded stimulus transition and annotation in one EEG file.

Workflow position: event-timing diagnosis before cleaning or epoching.
Input: one BDF, EDF or FIF continuous recording, selected by filename.
Output: N event/annotation rows x 9 columns (N may be zero) plus one JSON
metadata file. EEG samples are read only for stimulus channels; no EEG analysis
or signal modification is performed.
"""

from pathlib import Path

# Edit these two lines for a different recording. All paths derive from BASE_DIR.
BASE_DIR = Path(r"D:\Doctorado\protocol2023\analisisFinal")
RECORDING_FILE = "30_test_2023_merged_raw.fif"
RAW_DIR = BASE_DIR.parent
OUTPUT_DIR = BASE_DIR / "Resultados" / "EEG" / "Marcas"

import csv
from collections import Counter
import json
import sys

import mne
import numpy as np


STATUS_MASK = 0xFFFF
CONDITION_NAMES = {40: "Resting", 60: "REY", 100: "AUT"}
FIELDS = ("source", "channel", "transition", "sample_in_file",
          "sample_absolute", "time_s_from_file_start", "time_hhmmss",
          "code_or_description", "raw_value")


def open_recording(path: Path):
    """Read one recording lazily; return MNE Raw of shape channels x samples.

    The function does not preprocess EEG. For an EDF, ask MNE to type Status
    as stimulus if the channel exists; other stimulus channels are also scanned.
    """
    if path.suffix.lower() == ".bdf":
        return mne.io.read_raw_bdf(path, preload=False, verbose=False,
                                   stim_channel="auto")
    if path.suffix.lower() == ".edf":
        return mne.io.read_raw_edf(path, preload=False, verbose=False,
                                   stim_channel="auto")
    if path.suffix.lower() == ".fif":
        return mne.io.read_raw_fif(path, preload=False, verbose=False)
    raise ValueError(f"Unsupported recording type: {path.suffix}")


def format_time(seconds: float) -> str:
    """Convert seconds from file start to HH:MM:SS.mmm for display."""
    sign = "-" if seconds < 0 else ""
    total_ms = round(abs(seconds) * 1000)
    hours, remainder = divmod(total_ms, 3_600_000)
    minutes, remainder = divmod(remainder, 60_000)
    secs, milliseconds = divmod(remainder, 1000)
    return f"{sign}{hours:02}:{minutes:02}:{secs:02}.{milliseconds:03}"


def scan_stim_channel(raw, channel: str) -> list[dict]:
    """Return all low-16-bit changes for one stimulus channel as N x 9 rows.

    Inputs: lazy MNE Raw and one channel name. Includes nonzero onsets and
    code changes as well as returns to zero. Unlike minimum-width event
    detectors, one-sample pulses are preserved for diagnosis.
    """
    values = raw.get_data(picks=[channel])[0]
    if not np.isfinite(values).all():
        raise ValueError(f"Non-finite samples in stimulus channel {channel}")
    full_values = np.rint(values).astype(np.int64)
    codes = full_values & STATUS_MASK
    previous = np.r_[0, codes[:-1]]
    positions = np.flatnonzero(codes != previous)
    sfreq = float(raw.info["sfreq"])
    rows = []
    for index in positions:
        code, old = int(codes[index]), int(previous[index])
        transition = "offset" if code == 0 else ("onset" if old == 0 else "change")
        seconds = float(index / sfreq)
        rows.append(dict(source="stim", channel=channel, transition=transition,
                         sample_in_file=int(index),
                         sample_absolute=int(raw.first_samp + index),
                         time_s_from_file_start=seconds,
                         time_hhmmss=format_time(seconds),
                         code_or_description=str(code),
                         raw_value=int(full_values[index])))
    return rows


def scan_annotations(raw) -> list[dict]:
    """Return MNE annotations as N x 9 rows with times relative to file start.

    MNE annotation onset can include raw.first_time; subtract that offset to
    place annotation and stimulus-channel times on the same file-relative axis.
    """
    rows = []
    sfreq = float(raw.info["sfreq"])
    for onset, duration, description in zip(raw.annotations.onset,
                                             raw.annotations.duration,
                                             raw.annotations.description):
        seconds = float(onset - raw.first_time)
        index = round(seconds * sfreq)
        rows.append(dict(source="annotation", channel="", transition="annotation",
                         sample_in_file=index,
                         sample_absolute=int(raw.first_samp + index),
                         time_s_from_file_start=seconds,
                         time_hhmmss=format_time(seconds),
                         code_or_description=str(description),
                         raw_value=f"duration_s={float(duration):.6f}"))
    return rows


def write_csv(path: Path, rows: list[dict]) -> None:
    """Replace a UTF-8 CSV containing N x 9 event/annotation fields."""
    with path.open("w", newline="", encoding="utf-8-sig") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    """Scan the selected file, print marks, and replace its named CSV/JSON."""
    if Path(RECORDING_FILE).name != RECORDING_FILE:
        raise ValueError("RECORDING_FILE must be a filename within RAW_DIR")
    path = RAW_DIR / RECORDING_FILE
    if not path.is_file():
        raise FileNotFoundError(path)
    raw = open_recording(path)
    try:
        stim_picks = mne.pick_types(raw.info, meg=False, eeg=False, stim=True,
                                    exclude=[])
        channels = [raw.ch_names[index] for index in stim_picks]
        # Scan Status even if a previous conversion assigned it a non-stim type.
        if "Status" in raw.ch_names and "Status" not in channels:
            channels.insert(0, "Status")
        rows = []
        for channel in channels:
            rows.extend(scan_stim_channel(raw, channel))
        rows.extend(scan_annotations(raw))
        rows.sort(key=lambda row: (row["time_s_from_file_start"],
                                   row["source"], row["channel"]))
        onsets = [row for row in rows
                  if row["source"] == "annotation" or row["transition"] != "offset"]
        metadata = {
            "recording": str(path), "python": sys.version, "mne": mne.__version__,
            "numpy": np.__version__, "sfreq_hz": float(raw.info["sfreq"]),
            "n_samples": int(raw.n_times), "duration_s": float(raw.n_times / raw.info["sfreq"]),
            "first_samp": int(raw.first_samp), "first_time_s": float(raw.first_time),
            "stim_channels_scanned": channels, "status_present": "Status" in raw.ch_names,
            "channel_types": dict(zip(raw.ch_names, raw.get_channel_types())),
            "n_annotations": len(raw.annotations),
            "annotation_orig_time": str(raw.annotations.orig_time),
            "n_transitions_and_annotations": len(rows),
            "n_mark_onsets_and_annotations": len(onsets),
            "counts_by_channel_and_code": {
                channel: dict(Counter(row["code_or_description"] for row in onsets
                                      if row["channel"] == channel))
                for channel in channels},
            "mask": hex(STATUS_MASK), "condition_codes": CONDITION_NAMES,
        }
    finally:
        raw.close()

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    stem = path.stem
    csv_path = OUTPUT_DIR / f"marcas_{stem}.csv"
    json_path = OUTPUT_DIR / f"metadatos_{stem}.json"
    write_csv(csv_path, rows)
    json_path.write_text(json.dumps(metadata, ensure_ascii=False, indent=2),
                         encoding="utf-8")
    print(f"Recording: {path}")
    print(f"Stim channels: {channels}; annotations: {metadata['n_annotations']}")
    for row in onsets:
        label = row["code_or_description"]
        if row["source"] == "stim" and label.isdigit():
            label += f" ({CONDITION_NAMES.get(int(label), 'other')})"
        print(f"{row['time_hhmmss']}  {row['source']}:{row['channel']}  {label}")
    if not onsets:
        print("No marks found in stimulus channels or annotations.")
    print(f"Saved {csv_path} and {json_path}")


if __name__ == "__main__":
    main()
