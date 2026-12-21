"""Interactively review prior bad-channel and ICA choices without writing EEG.

Workflow: original BDF/FIF + configured bad channels -> visual comparison;
if unchanged, verify the prior cache -> reconstruct pre-ICA data in memory ->
inspect the saved ICA and the previously cleaned FIF. No ICA fit, cleaning
output, figure, result table, or cache entry is created by this script.
"""
from pathlib import Path
import sys

# Choose the participant and edit the root only if the project is relocated.
BASE_DIR = Path(r"D:\Doctorado\protocol2023\analisisFinal")
SUBJECT = "01_test_2023"  # For 30 use "30_test_2023_merged_raw".
SCRIPT_DIR = BASE_DIR / "Scripts"
DATA_DIR = BASE_DIR.parent
sys.path.insert(0, str(SCRIPT_DIR))
sys.path.insert(0, str(SCRIPT_DIR / "eeg_power"))

import matplotlib.pyplot as plt
import mne
import cmocean

import config_protocolo as cfg
import features as fx
from config_sujetos import SUBJECT_CONFIG
from extract_theta_alpha_power import cache_for_subject, versions


def read_original(subject):
    """Read one source recording for channel inspection; return an MNE Raw.

    Input: configured subject key. Output: Raw with 128 EEG channels, Status and
    auxiliary channels. No data or metadata are saved to disk.
    """
    base = DATA_DIR / subject
    if base.with_suffix(".bdf").is_file():
        return mne.io.read_raw_bdf(
            base.with_suffix(".bdf"), preload=False, verbose="ERROR",
            eog=[], misc=["EXG1", "EXG2"], exclude=cfg.PREPROCESS["excluded"])
    if base.with_suffix(".fif").is_file():
        return mne.io.read_raw_fif(base.with_suffix(".fif"), preload=False, verbose="ERROR")
    raise FileNotFoundError(f"Original BDF/FIF absent: {base}")


def review_channels(subject, settings):
    """Show original EEG and return True only if the reviewed bad set agrees.

    The displayed marks are initialized from config_sujetos.py. Clicking
    channel names updates only this in-memory Raw. After the plot is closed,
    print both sets in the console, which can remain visible beside the plot.
    """
    raw = read_original(subject)
    historical = set(settings["bad_channels"])
    available = set(raw.ch_names)
    if historical - available:
        raise ValueError(f"Configured bad channels missing in source: {sorted(historical - available)}")
    raw.info["bads"] = sorted(historical)
    print("\nCHANNEL REVIEW (original recording, no interpolation)")
    print("Previously bad:", sorted(historical))
    print("Inspect the whole recording. Click channel names to revise marks in memory;")
    print("close the viewer to compare the resulting list in this terminal.", flush=True)
    raw.plot(block=True, n_channels=32, title=f"{subject} — review bad channels")
    reviewed = set(raw.info["bads"])
    plt.close("all")
    raw.close()
    print("Previously bad:", sorted(historical))
    print("Marked after inspection:", sorted(reviewed))
    print("Added:", sorted(reviewed - historical), "Removed:", sorted(historical - reviewed))
    return reviewed == historical


def review_saved_ica(subject, settings):
    """Inspect original fitted ICA topographies, sources and cleaned Raw.

    Input: unchanged configured bad channels and historical exclusion indices.
    Reconstruct pre-ICA Raw with the original preprocessing function in memory
    (EEG samples x channels); load the existing ICA (15 components) and cleaned
    FIF. Output: printed comparison of exclusions. Nothing is saved.
    """
    clean_path, origin = cache_for_subject(subject, settings, versions())
    ica_path = Path(origin["ica"])
    ica = mne.preprocessing.read_ica(ica_path, verbose="ERROR")
    configured = set(settings["ica_exclude"])
    stored = set(ica.exclude)
    if stored != configured:
        raise ValueError(f"Saved ICA exclusions {sorted(stored)} differ from "
                         f"config_sujetos.py {sorted(configured)}; stop and reconcile before review")
    print("\nICA REVIEW (saved fitted ICA; no refit)")
    print("Saved ICA:", ica_path)
    print("Previously excluded components:", sorted(stored), flush=True)
    print("Reconstructing the same pre-ICA signal in memory for component time courses...", flush=True)
    before_ica, _ = fx.preprocessing_mne(
        path=str(DATA_DIR), file=subject, bads=list(settings["bad_channels"]),
        raw_plot=False, filtered_plot=False, psd_plot=False, edit_marks=False,
        **cfg.PREPROCESS)
    fitted_channels = list(ica.ch_names)
    if fitted_channels != [ch for ch in before_ica.ch_names if ch in fitted_channels]:
        raise ValueError("ICA channels/order differ from the reconstructed pre-ICA signal")
    print("Inspect all 15 component topographies; close the window to see their time courses.", flush=True)
    ica.plot_components(title=f"{subject} — saved ICA topographies",
                        cmap=cmocean.cm.curl, show=True)
    plt.show(block=True)
    print("Inspect component time courses; click to change exclusions only in memory.", flush=True)
    ica.plot_sources(before_ica, title=f"{subject} — saved ICA sources", show=True, block=True)
    plt.close("all")
    reviewed = set(ica.exclude)
    print("Previously excluded:", sorted(stored))
    print("Excluded after inspection:", sorted(reviewed))
    print("Added:", sorted(reviewed - stored), "Removed:", sorted(stored - reviewed))
    before_ica.close()
    if reviewed != stored:
        print("ICA exclusions changed. Review/clean again before extracting power. "
              "This review changed no saved files.")
        return False
    print("ICA decisions agree. Inspect the previously saved clean signal; "
          "closing it also leaves its file unchanged.", flush=True)
    clean = mne.io.read_raw_fif(clean_path, preload=False, verbose="ERROR")
    clean.plot(block=True, n_channels=32, title=f"{subject} — saved clean_raw.fif")
    plt.close("all")
    clean.close()
    return True


def main():
    """Review one configured EEG participant; require explicit visual agreement."""
    if SUBJECT not in SUBJECT_CONFIG or SUBJECT == "12_test_2023":
        raise ValueError("Select one configured EEG participant other than 12")
    settings = SUBJECT_CONFIG[SUBJECT]
    print("Participant:", SUBJECT)
    print("Data root:", DATA_DIR)
    print("Python:", sys.version.split()[0], "packages:", versions())
    if not review_channels(SUBJECT, settings):
        print("Channel decisions changed. Stop: the existing ICA was fitted with the old "
              "bad-channel list; it cannot be reused. No files were modified.")
        return
    print("Channel list agrees; proceeding to the saved ICA.", flush=True)
    if review_saved_ica(SUBJECT, settings):
        print("Visual review completed. This is a per-subject check, not an automatic "
              "signal-quality pass; record your final decision outside the repository.")


if __name__ == "__main__":
    main()
