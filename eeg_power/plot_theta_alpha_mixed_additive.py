"""Plot additive linear mixed model results for Protocol 2023.

COMPANION SCRIPT: analyze_theta_alpha_mixed_additive.R (same directory).
Run the R script first. Python reads its verified CSV exports, uses the scale
selected in R, and draws figures; it never fits a model or reprocesses EEG.
Inputs: 336 participant marginal values, 32 descriptive rows, 52 EMM contrasts,
8 omnibus effects, 4 diagnostics, 630 residuals and 42 random intercepts.
Outputs: eight marginal effect PNGs, four diagnostic PNGs and Python provenance.
See MIXED_ADDITIVE.md for the complete workflow, dimensions and dependencies.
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
OUTPUT_DIR = BASE_DIR / "Resultados" / "EEG" / "PotenciaBandas" / "Estadistica_Mixto_Aditivo"
FIGURES_DIR = OUTPUT_DIR / "Figuras"

GROUPS = {"Novelty": (0.27, 13), "Habituation": (0.92, 8)}
BANDS = ("theta", "alpha")
LEVELS = {"condition": ("Resting", "REY", "AUT"),
          "zone": ("frontal", "central", "temporal_L", "temporal_R", "occipital")}
ZONE_LABELS = {"frontal": "Frontal", "central": "Central", "temporal_L": "Left temporal",
               "temporal_R": "Right temporal", "occipital": "Occipital"}
EXPECTED_ROWS = {"models": 4, "effects": 8, "fixed_effects": 28, "emmeans": 32,
                 "comparisons": 52, "diagnostics": 4, "residuals": 630,
                 "random_intercepts": 42, "zone_variances": 20,
                 "participant_marginals": 336, "descriptives": 32, "exclusions": 4,
                 "versions": 4, "run_info": 9}


def digest(path: Path) -> str:
    """Return the MD5 string for one local file (matches R tools::md5sum)."""
    h = hashlib.md5()
    with path.open("rb") as file:
        for chunk in iter(lambda: file.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def load_exports(output: Path) -> tuple[dict[str, pd.DataFrame], str, str]:
    """Validate the R manifest and expected row counts; return tables,
    selected scale and manifest MD5. Reject missing or partly replaced exports.
    """
    manifest_path = output / "manifest.csv"
    if not manifest_path.is_file():
        raise FileNotFoundError("Run analyze_theta_alpha_mixed_additive.R first.")
    manifest_hash = digest(manifest_path)
    manifest = pd.read_csv(manifest_path, dtype=str)
    required = {f"{name}.csv" for name in EXPECTED_ROWS} | {"session_info.txt"}
    if (set(manifest.columns) != {"filename", "md5"}
            or manifest["filename"].duplicated().any() or set(manifest["filename"]) != required):
        raise ValueError("Unexpected R manifest. Rerun the R script.")
    for row in manifest.itertuples(index=False):
        path = output / row.filename
        if not path.is_file() or digest(path) != row.md5:
            raise ValueError(f"Missing or mismatched R export: {row.filename}")
    tables = {name: pd.read_csv(output / f"{name}.csv", dtype={"participant": str})
              for name in EXPECTED_ROWS}
    for name, n in EXPECTED_ROWS.items():
        if len(tables[name]) != n:
            raise ValueError(f"Unexpected {name} row count: {len(tables[name])}, expected {n}")
    info = tables["run_info"].set_index("key")["value"]
    scale = info["scale"]
    if scale not in ("linear", "log10"):
        raise ValueError("Unexpected model scale.")
    for name, table in tables.items():
        if "scale" in table and not table["scale"].eq(scale).all():
            raise ValueError(f"Scale mismatch in {name}.")
    for name in ("effects", "comparisons"):
        p = tables[name]["p_raw"].to_numpy(float)
        if not np.isfinite(p).all() or not ((0 <= p) & (p <= 1)).all():
            raise ValueError(f"Invalid p values in {name}.")
    for group, (_, n) in GROUPS.items():
        for band in BANDS:
            for factor, levels in LEVELS.items():
                vals = select(tables["participant_marginals"], group, band, factor)
                desc = select(tables["descriptives"], group, band, factor)
                tests = select(tables["comparisons"], group, band, factor)
                if (len(vals) != n * len(levels) or vals["participant"].nunique() != n
                        or vals.duplicated(["participant", "level"]).any()
                        or set(vals["level"]) != set(levels) or not desc["n"].eq(n).all()
                        or len(desc) != len(levels) or set(desc["level"]) != set(levels)
                        or list(zip(tests["level_A"], tests["level_B"])) != list(combinations(levels, 2))):
                    raise ValueError(f"Incomplete margins or contrasts: {group}/{band}/{factor}")
                check = vals.groupby("level")["power"].agg(["mean", "sem"]).reindex(levels)
                ref = desc.set_index("level").reindex(levels)
                if (not np.isfinite(vals["power"]).all() or
                        not np.allclose(check[["mean", "sem"]], ref[["mean", "sem"]], rtol=1e-9, atol=1e-10)):
                    raise ValueError(f"Observed marginal descriptives mismatch: {group}/{band}/{factor}")
    if digest(manifest_path) != manifest_hash:
        raise ValueError("R exports changed during reading; run again.")
    return tables, scale, manifest_hash


def select(table: pd.DataFrame, group: str, band: str, factor: str | None = None) -> pd.DataFrame:
    """Filter an exported table by group and band, optionally marginal factor."""
    keep = table["group"].eq(group) & table["band"].eq(band)
    if factor is not None:
        keep &= table["factor"].eq(factor)
    return table.loc[keep]


def p_label(p: float) -> str:
    """Format one unadjusted p value for a figure."""
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"


def common_limits(values: pd.DataFrame, desc: pd.DataFrame, band: str, factor: str) -> tuple[float, float]:
    """Return data/SEM bounds shared across both groups for a band and factor."""
    v = values.loc[values["band"].eq(band) & values["factor"].eq(factor), "power"]
    d = desc.loc[desc["band"].eq(band) & desc["factor"].eq(factor)]
    return (min(0., v.min(), (d["mean"] - d["sem"]).min()),
            max(0., v.max(), (d["mean"] + d["sem"]).max()))


def plot_marginal(tables: dict[str, pd.DataFrame], group: str, band: str, factor: str,
                  scale: str, path: Path) -> None:
    """Draw one N x K participant marginal plot (K=3 or 5) and model p values.

    Bars are observed arithmetic marginal means ± SEM across participants.
    Model EMM contrasts are from R, not tests recomputed by Python. For five
    zones, ten pairwise p values are displayed in a compact lower triangle.
    """
    levels = LEVELS[factor]
    labels = levels if factor == "condition" else tuple(ZONE_LABELS[z] for z in levels)
    values = select(tables["participant_marginals"], group, band, factor)
    desc = select(tables["descriptives"], group, band, factor).set_index("level").loc[list(levels)]
    tests = select(tables["comparisons"], group, band, factor)
    effect = select(tables["effects"], group, band).set_index("effect").loc[factor]
    diag = select(tables["diagnostics"], group, band).iloc[0]
    color_position, n = GROUPS[group]
    color = cmocean.cm.curl(color_position)
    low, high = common_limits(tables["participant_marginals"], tables["descriptives"], band, factor)
    span = max(high - low, 1e-6)
    floor = low - 0.04 * span if low < 0 else 0.
    ceiling = high + (0.58 if factor == "condition" else 0.12) * span
    ylabel = (f"{band.capitalize()} power (µV²)" if scale == "linear" else
              f"log10({band} power / 1 µV²)")
    if factor == "condition":
        fig, ax = plt.subplots(figsize=(7.2, 6.4))
    else:
        fig, (ax, matrix_ax) = plt.subplots(2, 1, figsize=(9.5, 9.1),
                                            gridspec_kw={"height_ratios": [3, 1.8]})
    fig.suptitle(f"{band.capitalize()} power — {group} (n={n})", fontsize=20, weight="semibold")
    ax.set_title(f"{factor.capitalize()} effect: {p_label(effect['p_raw'])} (ML LRT)", fontsize=13, pad=10)
    ax.bar(np.arange(len(levels)), desc["mean"], yerr=desc["sem"], width=0.62,
           color=color, alpha=0.85, edgecolor="none", capsize=5, ecolor="#303030",
           error_kw={"elinewidth": 1.6, "capthick": 1.6}, zorder=1)
    ax.set(xlim=(-0.5, len(levels)-0.5), ylim=(floor, ceiling), xlabel="", ylabel=ylabel)
    ax.grid(axis="y", alpha=0.13, zorder=0)
    sns.despine(ax=ax)
    if factor == "condition":
        for i, (a, b) in enumerate(((0, 1), (1, 2), (0, 2))):
            p = tests.loc[tests["level_A"].eq(levels[a]) & tests["level_B"].eq(levels[b]), "p_raw"].iloc[0]
            y, h = high + span * (0.07 + 0.15 * i), span * 0.025
            ax.plot([a, a, b, b], [y, y+h, y+h, y], color="#242424", linewidth=1.2)
            ax.text((a+b)/2, y+h+span*0.018, p_label(p), ha="center", va="bottom", fontsize=10)
    else:
        # All 10 contrasts are shown without the clutter of 10 overlapping brackets.
        matrix_ax.set_axis_off()
        cells = [["—" if i == j else "" for j in range(len(levels))] for i in range(len(levels))]
        for r in tests.itertuples():
            a, b = levels.index(r.level_A), levels.index(r.level_B)
            cells[b][a] = "< 0.001" if r.p_raw < 0.001 else f"{r.p_raw:.3f}"
        table = matrix_ax.table(cellText=cells, colLabels=labels, rowLabels=labels,
                                cellLoc="center", loc="center", bbox=(0.15, 0.0, 0.84, 0.89))
        table.auto_set_font_size(False)
        table.set_fontsize(10)
        for (i, j), cell in table.get_celld().items():
            cell.set_edgecolor("#dedede")
            cell.set_facecolor("#f2f2f2" if i == 0 or j == -1 else "white")
        matrix_ax.set_title("Pairwise estimated marginal mean contrasts (raw p)", fontsize=12, pad=6)
    # Use a swarm rather than jitter: preserve y values and avoid coincident dots.
    sns.swarmplot(data=values, x="level", y="power", order=levels, color="black", size=5.0,
                  edgecolor="white", linewidth=0.6, zorder=3, ax=ax, warn_thresh=0)
    ax.set(xlabel="", ylabel=ylabel)
    ax.set_xticks(range(len(levels)), labels, fontsize=11)
    ax.tick_params(axis="y", labelsize=11)
    flag = " — review model diagnostics" if diag["assumptions_flag"] == "review" else ""
    fig.text(0.5, 0.015, "Observed mean ± SEM; dots: individual participants\n"
             "Raw pairwise p values: model estimated marginal means" + flag,
             ha="center", va="bottom", fontsize=10)
    fig.tight_layout(rect=(0.025, 0.075, 1, 0.93), h_pad=2)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def qq_panel(ax: plt.Axes, sample: np.ndarray, color: tuple, ylabel: str) -> None:
    """Draw a normal Q-Q plot for one finite N-vector with fitted reference line."""
    (theoretical, observed), (slope, intercept, _) = stats.probplot(sample, dist="norm")
    ax.scatter(theoretical, observed, color=color, edgecolor="none", s=25)
    ax.plot(theoretical, intercept + slope * theoretical, color="#303030", linewidth=1.3)
    ax.set(xlabel="Theoretical quantiles", ylabel=ylabel)


def plot_diagnostics(tables: dict[str, pd.DataFrame], group: str, band: str, path: Path) -> None:
    """Draw one 2 x 2 diagnostic PNG from R residuals and random intercepts.

    Inputs: N x 15 conditional residual rows, N random intercepts, one
    diagnostic row. No statistical tests are recomputed by Python.
    """
    r = select(tables["residuals"], group, band)
    b = select(tables["random_intercepts"], group, band)
    d = select(tables["diagnostics"], group, band).iloc[0]
    pos, n = GROUPS[group]
    color = cmocean.cm.curl(pos)
    if (len(r) != n * 15 or len(b) != n or not np.isfinite(r[["normalized_residual", "fitted"]]).all().all()
            or not np.isfinite(b["random_intercept"]).all()):
        raise ValueError(f"Invalid diagnostic inputs: {group}/{band}")
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
    fig.suptitle(f"{band.capitalize()} — {group}: model diagnostics (n={n})", fontsize=19, weight="semibold")
    ax = axes[0, 0]
    ax.scatter(r["fitted"], r["normalized_residual"], color=color, alpha=0.8, edgecolor="none", s=23)
    ax.axhline(0, color="#303030", linewidth=1.2, linestyle="--")
    ax.set(xlabel="Conditional fitted power", ylabel="Normalized residual", title="Residuals vs fitted")
    qq_panel(axes[0, 1], r["normalized_residual"].to_numpy(), color, "Normalized residual")
    axes[0, 1].set_title("Residual normal Q-Q")
    ax = axes[1, 0]
    sns.boxplot(data=r, x="zone", y="normalized_residual", order=LEVELS["zone"], color=color,
                width=0.55, showfliers=False, ax=ax)
    sns.swarmplot(data=r, x="zone", y="normalized_residual", order=LEVELS["zone"],
                  color="black", size=2.5, ax=ax, warn_thresh=0)
    ax.axhline(0, color="#303030", linewidth=1.2, linestyle="--")
    ax.set(xlabel="", ylabel="Normalized residual", title="Residual dispersion by zone")
    ax.set_xticks(range(5), ["Frontal", "Central", "Left temp.", "Right temp.", "Occipital"],
                  rotation=20, ha="right", fontsize=9)
    qq_panel(axes[1, 1], b["random_intercept"].to_numpy(), color, "Estimated random intercept")
    axes[1, 1].set_title("Random intercept normal Q-Q")
    for ax in axes.flat:
        sns.despine(ax=ax)
        ax.grid(axis="y", alpha=0.13)
    flag = "Review" if d["assumptions_flag"] == "review" else "No diagnostic rejection"
    fig.text(0.5, 0.012, f"{flag}. Diagnostic p values are approximate; see diagnostics.csv.",
             ha="center", va="bottom", fontsize=10)
    fig.tight_layout(rect=(0, 0.055, 1, 0.94))
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    """Validate local R exports and replace twelve PNGs and plotting provenance."""
    tables, scale, manifest_hash = load_exports(OUTPUT_DIR)
    sns.set_theme(style="white", context="talk", font_scale=0.88)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix="plot-stage-", dir=FIGURES_DIR) as stage_name:
        stage = Path(stage_name)
        for band in BANDS:
            for group in GROUPS:
                stem = f"{band}_{group.lower()}"
                for factor in LEVELS:
                    plot_marginal(tables, group, band, factor, scale, stage / f"{stem}_{factor}.png")
                plot_diagnostics(tables, group, band, stage / f"{stem}_diagnostics.png")
        figures = sorted(stage.glob("*.png"))
        if len(figures) != 12:
            raise RuntimeError("Expected twelve PNGs.")
        if digest(OUTPUT_DIR / "manifest.csv") != manifest_hash:
            raise ValueError("R exports changed during plotting; run again.")
        provenance = {"scale": scale, "python": platform.python_version(),
                      "packages": {p: version(p) for p in
                                   ("numpy", "pandas", "scipy", "matplotlib", "seaborn", "cmocean")},
                      "r_manifest_md5": manifest_hash, "plot_script_md5": digest(Path(__file__)),
                      "figures_md5": {p.name: digest(p) for p in figures}}
        for figure in figures:
            figure.replace(FIGURES_DIR / figure.name)
        info = stage / "plot_environment.json"
        info.write_text(json.dumps(provenance, indent=2), encoding="utf-8")
        info.replace(OUTPUT_DIR / "plot_environment.json")
    print(f"Saved twelve {scale} PNGs in {FIGURES_DIR}")
    if tables["diagnostics"]["assumptions_flag"].eq("review").any():
        warnings.warn("Review flagged models before interpreting inferential results.")


if __name__ == "__main__":
    main()
