"""Plot between-group linear mixed models for Protocol 2023.

COMPANION SCRIPT: analyze_theta_alpha_mixed_groups.R (same directory).
Run R first. Python validates R exports and draws observed means ± SEM and
individual points with model-based raw p values; it never recomputes inference.
Inputs: 630 observed participant margins, 44 descriptive rows, 40 primary
contrasts, 8 primary effects and model diagnostics (plus sensitivity exports).
Outputs: ten primary result PNGs, two to four diagnostic PNGs, provenance.
See MIXED_GROUPS.md for the workflow, dependencies and table dimensions.
"""

from __future__ import annotations

import hashlib
import json
import platform
import warnings
from importlib.metadata import version
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import cmocean
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats

# All local paths are relative to the project root; use the same root as R.
BASE_DIR = Path(r"D:\Doctorado\protocol2023\analisisFinal")
OUTPUT_DIR = BASE_DIR / "Resultados" / "EEG" / "PotenciaBandas" / "Estadistica_Mixto_Grupos"
FIGURES_DIR = OUTPUT_DIR / "Figuras"

GROUPS = {"Novelty": (0.27, 13), "Habituation": (0.92, 8)}
BANDS = ("theta", "alpha")
CONDITIONS = ("Resting", "REY", "AUT")
ZONES = ("frontal", "central", "temporal_L", "temporal_R", "occipital")
DELTAS = ("REY - Resting", "AUT - Resting", "AUT - REY")
ZONE_LABELS = ("Frontal", "Central", "Left temporal", "Right temporal", "Occipital")
SCOPES = {"group": ("Overall",), "condition": CONDITIONS, "zone": ZONES,
          "group_condition": CONDITIONS, "group_delta": DELTAS}
MODEL_ROWS = {"models": 1, "effects": 4, "fixed_effects": 10, "emmeans": 16,
              "comparisons": 20, "diagnostics": 1, "residuals": 315,
              "random_intercepts": 21, "zone_variances": 5}
OTHER_ROWS = {"participant_marginals": 630, "descriptives": 44, "exclusions": 4,
              "versions": 4, "run_info": 10, "sensitivity_status": 2}
GROUP_SCOPES = {"group", "group_condition", "group_delta"}


def digest(path: Path) -> str:
    """Return the MD5 string for one local file (matches R tools::md5sum)."""
    h = hashlib.md5()
    with path.open("rb") as file:
        for chunk in iter(lambda: file.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def qq_panel(ax: plt.Axes, sample: np.ndarray, color: tuple, ylabel: str) -> None:
    """Draw a normal Q-Q plot for one finite N-vector with fitted reference line."""
    (theoretical, observed), (slope, intercept, _) = stats.probplot(sample, dist="norm")
    ax.scatter(theoretical, observed, color=color, edgecolor="none", s=25)
    ax.plot(theoretical, intercept + slope * theoretical, color="#303030", linewidth=1.3)
    ax.set(xlabel="Theoretical quantiles", ylabel=ylabel)


def load_exports(output: Path) -> tuple[dict[str, pd.DataFrame], str, str]:
    """Validate the R manifest, model keys, margins and contrast counts.

    Input: result directory. Output: all CSV tables, scale, manifest MD5.
    Reject interrupted exports, inconsistent participant margins or invalid p.
    """
    manifest_path = output / "manifest.csv"
    if not manifest_path.is_file():
        raise FileNotFoundError("Run analyze_theta_alpha_mixed_groups.R first.")
    manifest_hash = digest(manifest_path)
    manifest = pd.read_csv(manifest_path, dtype=str)
    required = {f"{name}.csv" for name in MODEL_ROWS | OTHER_ROWS} | {"session_info.txt"}
    if (set(manifest.columns) != {"filename", "md5"}
            or manifest["filename"].duplicated().any() or set(manifest["filename"]) != required):
        raise ValueError("Unexpected R manifest; rerun R.")
    for row in manifest.itertuples(index=False):
        path = output / row.filename
        if not path.is_file() or digest(path) != row.md5:
            raise ValueError(f"Missing or mismatched R export: {row.filename}")
    tables = {name: pd.read_csv(output / f"{name}.csv", dtype={"participant": str})
              for name in MODEL_ROWS | OTHER_ROWS}
    info = tables["run_info"].set_index("key")["value"]
    scale = info["scale"]
    if scale not in ("linear", "log10"):
        raise ValueError("Invalid model scale.")
    for name, n in OTHER_ROWS.items():
        if len(tables[name]) != n:
            raise ValueError(f"Unexpected {name} row count.")
    status = tables["sensitivity_status"]
    if (set(status["band"]) != set(BANDS) or not status["status"].isin(["completed", "failed", "disabled"]).all()):
        raise ValueError("Unexpected sensitivity status.")
    keys = {(b, "primary") for b in BANDS} | {
        (r.band, "sensitivity") for r in status.itertuples() if r.status == "completed"}
    for name, n in MODEL_ROWS.items():
        counts = tables[name].groupby(["band", "variant"]).size().to_dict()
        if counts != {k: n for k in keys}:
            raise ValueError(f"Unexpected model dimensions in {name}.")
    for name, table in tables.items():
        if "scale" in table and not table["scale"].eq(scale).all():
            raise ValueError(f"Scale mismatch in {name}.")
    for name in ("effects", "comparisons"):
        p = tables[name]["p_raw"].to_numpy(float)
        if not np.isfinite(p).all() or not ((0 <= p) & (p <= 1)).all():
            raise ValueError(f"Invalid p values in {name}.")
    expected_tests = {
        "group": ["Novelty - Habituation"],
        "condition": [f"{a} - {b}" for a, b in combinations(CONDITIONS, 2)],
        "zone": [f"{a} - {b}" for a, b in combinations(ZONES, 2)],
        "group_condition": list(CONDITIONS), "group_delta": list(DELTAS)}
    for band, variant in keys:
        effects = model_rows(tables["effects"], band, variant)
        tests = model_rows(tables["comparisons"], band, variant)
        if set(effects["effect"]) != {"group", "condition", "zone", "group:condition"}:
            raise ValueError(f"Unexpected effects for {band}/{variant}.")
        for scope, names in expected_tests.items():
            if list(tests.loc[tests["scope"].eq(scope), "comparison"]) != names:
                raise ValueError(f"Unexpected contrasts for {band}/{variant}/{scope}.")
    for band in BANDS:
        for scope, levels in SCOPES.items():
            vals = margin_rows(tables["participant_marginals"], band, scope)
            desc = margin_rows(tables["descriptives"], band, scope)
            groups = tuple(GROUPS) if scope in GROUP_SCOPES else ("Pooled",)
            expected = {(l, g): GROUPS[g][1] if g != "Pooled" else 21 for l in levels for g in groups}
            counts = vals.groupby(["level", "plot_group"]).size().to_dict()
            if (counts != expected or desc.duplicated(["level", "plot_group"]).any()
                    or desc.set_index(["level", "plot_group"])["n"].to_dict() != expected
                    or vals.duplicated(["level", "participant"]).any()
                    or not np.isfinite(vals["power"]).all()):
                raise ValueError(f"Invalid observed margins for {band}/{scope}.")
            actual = vals.groupby(["level", "plot_group"])["power"].agg(["mean", "sem"])
            ref = desc.set_index(["level", "plot_group"]).loc[actual.index, ["mean", "sem"]]
            if not np.allclose(actual, ref, rtol=1e-9, atol=1e-10):
                raise ValueError(f"Descriptives mismatch for {band}/{scope}.")
    if digest(manifest_path) != manifest_hash:
        raise ValueError("R exports changed during reading; run again.")
    return tables, scale, manifest_hash


def model_rows(table: pd.DataFrame, band: str, variant: str = "primary") -> pd.DataFrame:
    """Select one band and model variant from a model output table."""
    return table.loc[table["band"].eq(band) & table["variant"].eq(variant)]


def margin_rows(table: pd.DataFrame, band: str, scope: str) -> pd.DataFrame:
    """Select one band and descriptive marginal scope."""
    return table.loc[table["band"].eq(band) & table["scope"].eq(scope)].copy()


def p_label(p: float) -> str:
    """Format one raw p value for a figure."""
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"


def plot_marginal(tables: dict[str, pd.DataFrame], band: str, scope: str,
                  scale: str, path: Path) -> None:
    """Draw one primary inference PNG from participant margins and R tests.

    Inputs: 21-105 participant values and 1-10 EMM contrasts, depending on
    scope. Every dot represents one participant's observed marginal value.
    Bars are arithmetic mean ± SEM on the model scale. P values are R EMM
    tests; the pooled condition/zone descriptive bars weight participants
    equally while their inference gives both experimental groups equal weight.
    """
    levels = SCOPES[scope]
    grouped = scope in GROUP_SCOPES
    groups = tuple(GROUPS) if grouped else ("Pooled",)
    slots = [(l, g) for l in levels for g in groups]
    slot_names = [f"{l}|{g}" for l, g in slots]
    vals = margin_rows(tables["participant_marginals"], band, scope)
    desc = margin_rows(tables["descriptives"], band, scope).set_index(["level", "plot_group"]).loc[slots]
    vals["slot"] = vals["level"] + "|" + vals["plot_group"]
    tests = margin_rows(model_rows(tables["comparisons"], band), band, scope).set_index("comparison")["p_raw"]
    effects = model_rows(tables["effects"], band).set_index("effect")["p_raw"]
    diagnostic = model_rows(tables["diagnostics"], band).iloc[0]
    colors = [cmocean.cm.curl(GROUPS[g][0] if grouped else 0.40) for _, g in slots]
    low = min(0., vals["power"].min(), (desc["mean"] - desc["sem"]).min())
    high = max(0., vals["power"].max(), (desc["mean"] + desc["sem"]).max())
    span = max(high - low, 1e-8)
    floor = low - 0.06 * span if low < 0 or scope == "group_delta" else 0.
    height = 0.60 if scope == "condition" else 0.25
    ceiling = high + span * height
    if scope == "zone":
        fig, (ax, matrix_ax) = plt.subplots(2, 1, figsize=(10.5, 9.1),
                                            gridspec_kw={"height_ratios": [3, 1.8]})
    else:
        fig, ax = plt.subplots(figsize=(10.6 if len(slots) == 6 else 7.7, 6.7))
    title = {"group": "Group effect", "condition": "Condition effect", "zone": "Zone effect",
             "group_condition": "Group differences by condition", "group_delta": "Group differences in task-related changes"}[scope]
    fig.suptitle(f"{band.capitalize()} power — {title}", fontsize=19, weight="semibold")
    effect_name = "group:condition" if scope in ("group_condition", "group_delta") else scope
    effect_label = "Group × condition interaction" if effect_name == "group:condition" else f"{scope.capitalize()} effect"
    ax.set_title(f"{effect_label}: {p_label(effects[effect_name])} (joint Wald F)", fontsize=12, pad=10)
    ax.bar(np.arange(len(slots)), desc["mean"], yerr=desc["sem"], color=colors,
           width=0.68, alpha=0.90, edgecolor="none", capsize=5, ecolor="#303030",
           error_kw={"elinewidth": 1.6, "capthick": 1.6}, zorder=1)
    ylabel = (f"{band.capitalize()} power (µV²)" if scale == "linear" else
              f"log10({band} power / 1 µV²)")
    if scope == "group_delta":
        ylabel = f"Δ {ylabel}"
        ax.axhline(0, color="#444444", lw=1, zorder=0)
    ax.set(xlim=(-0.5, len(slots)-0.5), ylim=(floor, ceiling), xlabel="", ylabel=ylabel)
    ax.grid(axis="y", alpha=0.13, zorder=0)
    sns.despine(ax=ax)
    if scope == "group":
        brackets = [(0, 1, tests["Novelty - Habituation"], 0)]
    elif scope in ("group_condition", "group_delta"):
        brackets = [(2*i, 2*i+1, tests[level], 0) for i, level in enumerate(levels)]
    elif scope == "condition":
        brackets = [(a, b, tests[f"{levels[a]} - {levels[b]}"], i)
                    for i, (a, b) in enumerate(((0, 1), (1, 2), (0, 2)))]
    else:
        brackets = []
        matrix_ax.set_axis_off()
        cells = [["—" if i == j else "" for j in range(len(levels))] for i in range(len(levels))]
        for a, b in combinations(range(len(levels)), 2):
            p = tests[f"{levels[a]} - {levels[b]}"]
            cells[b][a] = "< 0.001" if p < 0.001 else f"{p:.3f}"
        table = matrix_ax.table(cellText=cells, colLabels=ZONE_LABELS, rowLabels=ZONE_LABELS,
                                cellLoc="center", loc="center", bbox=(0.15, 0., 0.84, 0.89))
        table.auto_set_font_size(False)
        table.set_fontsize(10)
        for (i, j), cell in table.get_celld().items():
            cell.set_edgecolor("#dedede")
            cell.set_facecolor("#f2f2f2" if i == 0 or j == -1 else "white")
        matrix_ax.set_title("Pairwise estimated marginal mean contrasts (raw p)", fontsize=12, pad=6)
    for a, b, p, i in brackets:
        y, h = high + span * (0.06 + 0.15*i), span * 0.025
        ax.plot([a, a, b, b], [y, y+h, y+h, y], color="#242424", lw=1.2)
        ax.text((a+b)/2, y+h+span*0.015, p_label(p), ha="center", va="bottom", fontsize=10)
    # Swarm preserves each y value. Fail explicitly if Seaborn cannot place all
    # points, instead of silently accepting an overlapping scatter cloud.
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*points cannot be placed.*")
        sns.swarmplot(data=vals, x="slot", y="power", order=slot_names, color="black", size=4.5,
                      edgecolor="white", linewidth=0.5, zorder=3, ax=ax, warn_thresh=0)
        if scope == "group":
            ax.set_xticks([0, 1], [f"{g}\nn = {GROUPS[g][1]}" for g in groups])
        elif grouped:
            ax.set_xticks([2*i+0.5 for i in range(len(levels))], levels, fontsize=11)
            from matplotlib.patches import Patch
            ax.legend(handles=[Patch(facecolor=cmocean.cm.curl(GROUPS[g][0]), alpha=.90,
                                     label=f"{g} (n={GROUPS[g][1]})") for g in groups],
                      loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2, frameon=False, fontsize=10)
        else:
            ax.set_xticks(range(len(levels)), ZONE_LABELS if scope == "zone" else levels, fontsize=11)
        ax.set(xlabel="", ylabel=ylabel, xlim=(-0.5, len(slots)-0.5), ylim=(floor, ceiling))
        flag = " | Review primary diagnostics" if diagnostic["assumptions_flag"] == "review" else ""
        note = ("Observed mean ± SEM; dots: individual participants; raw p values: primary model EMM contrasts"
                + flag)
        if not grouped:
            note += "\nPooled observations (n=21); inference weights both groups equally."
        fig.text(.5, .015, note, ha="center", va="bottom", fontsize=9)
        fig.tight_layout(rect=(.025, .09 if grouped and scope != "group" else .075, 1, .93), h_pad=2)
        fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_diagnostics(tables: dict[str, pd.DataFrame], band: str, variant: str, path: Path) -> None:
    """Draw a four-panel diagnostic PNG from 315 residuals and 21 intercepts."""
    r = model_rows(tables["residuals"], band, variant)
    b = model_rows(tables["random_intercepts"], band, variant)
    d = model_rows(tables["diagnostics"], band, variant).iloc[0]
    if not np.isfinite(r[["normalized_residual", "fitted"]]).all().all() or not np.isfinite(b["random_intercept"]).all():
        raise ValueError(f"Nonfinite diagnostics for {band}/{variant}.")
    color = cmocean.cm.curl(.40)
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
    fig.suptitle(f"{band.capitalize()} — {variant.capitalize()} model diagnostics (n=21)", fontsize=18, weight="semibold")
    ax = axes[0, 0]
    for g, (pos, _) in GROUPS.items():
        rows = r.loc[r["group"].eq(g)]
        ax.scatter(rows["fitted"], rows["normalized_residual"], color=cmocean.cm.curl(pos),
                   alpha=.7, edgecolor="none", s=23, label=g)
    ax.axhline(0, color="#303030", lw=1.2, linestyle="--")
    ax.set(xlabel="Conditional fitted value", ylabel="Normalized residual", title="Residuals vs fitted")
    ax.legend(frameon=False, fontsize=9)
    qq_panel(axes[0, 1], r["normalized_residual"].to_numpy(), color, "Normalized residual")
    axes[0, 1].set_title("Residual normal Q-Q")
    ax = axes[1, 0]
    sns.boxplot(data=r, x="zone", y="normalized_residual", order=ZONES, color=color,
                width=.55, showfliers=True, ax=ax)
    ax.axhline(0, color="#303030", lw=1.2, linestyle="--")
    ax.set(xlabel="", ylabel="Normalized residual", title="Residual dispersion by zone")
    ax.set_xticks(range(5), ZONE_LABELS, rotation=20, ha="right", fontsize=9)
    qq_panel(axes[1, 1], b["random_intercept"].to_numpy(), color, "Estimated subject intercept")
    axes[1, 1].set_title("Random intercept normal Q-Q")
    for ax in axes.flat:
        sns.despine(ax=ax)
        ax.grid(axis="y", alpha=.13)
    flag = "Review" if d["assumptions_flag"] == "review" else "No diagnostic rejection"
    fig.text(.5, .012, f"{flag}. Diagnostic p values are approximate; see diagnostics.csv.",
             ha="center", va="bottom", fontsize=10)
    fig.tight_layout(rect=(0, .055, 1, .94))
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    """Validate R tables and replace 10 primary plots, diagnostics and provenance."""
    tables, scale, manifest_hash = load_exports(OUTPUT_DIR)
    sns.set_theme(style="white", context="talk", font_scale=.85)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="plot-stage-", dir=FIGURES_DIR) as stage_name:
        stage = Path(stage_name)
        for band in BANDS:
            for scope in SCOPES:
                plot_marginal(tables, band, scope, scale, stage / f"{band}_{scope}.png")
        for r in tables["models"].itertuples():
            plot_diagnostics(tables, r.band, r.variant, stage / f"{r.band}_{r.variant}_diagnostics.png")
        figures = sorted(stage.glob("*.png"))
        if len(figures) != 10 + len(tables["models"]):
            raise RuntimeError("Unexpected PNG count.")
        if digest(OUTPUT_DIR / "manifest.csv") != manifest_hash:
            raise ValueError("R exports changed during plotting; run again.")
        provenance = {"scale": scale, "python": platform.python_version(),
                      "packages": {p: version(p) for p in
                                   ("numpy", "pandas", "scipy", "matplotlib", "seaborn", "cmocean")},
                      "r_manifest_md5": manifest_hash, "plot_script_md5": digest(Path(__file__)),
                      "figures_md5": {p.name: digest(p) for p in figures}}
        current = {p.name for p in figures}
        for figure in figures:
            figure.replace(FIGURES_DIR / figure.name)
        # Remove only obsolete diagnostic figures owned by this script if the
        # sensitivity fit was disabled or failed on this run.
        for band in BANDS:
            name = f"{band}_sensitivity_diagnostics.png"
            if name not in current:
                (FIGURES_DIR / name).unlink(missing_ok=True)
        info = stage / "plot_environment.json"
        info.write_text(json.dumps(provenance, indent=2), encoding="utf-8")
        info.replace(OUTPUT_DIR / "plot_environment.json")
    print(f"Saved {len(current)} {scale} PNGs in {FIGURES_DIR}")
    if tables["diagnostics"]["assumptions_flag"].eq("review").any():
        warnings.warn("Review flagged model diagnostics before interpreting inferential results.")
    if tables["sensitivity_status"]["status"].ne("completed").any():
        warnings.warn("Sensitivity models not all completed; see sensitivity_status.csv.")


if __name__ == "__main__":
    main()
