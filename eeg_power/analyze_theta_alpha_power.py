"""Analyze participant-level absolute theta and alpha power.

Workflow: extracted participant-condition-zone means + behavioral group labels
-> fixed analysis cohort -> selected scale -> assumption diagnostics ->
condition x zone repeated-measures ANOVAs and planned paired comparisons ->
local CSV tables and PNG figures. No EEG preprocessing is repeated.

Input: 690 extracted rows (23 participants x 3 conditions x 5 zones x 2 bands)
and the 25-row behavioral workbook. Final analysis uses 630 rows (21 subjects).
Output: 4 ANOVAs (12 effects), 60 regional and 12 marginal planned comparisons,
diagnostic/descriptive tables and 8 PNGs. See eeg_power/README.md for details.

Python >= 3.10; NumPy, pandas, SciPy, openpyxl, Matplotlib, seaborn, cmocean.
The actual local versions and input hashes are recorded at runtime.
"""

from __future__ import annotations

import hashlib
import json
import platform
import re
from importlib.metadata import version
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import linalg, stats

# All paths are relative to this single project root.
BASE_DIR = Path(r"D:\Doctorado\protocol2023\analisisFinal")
POWER_SCALE = "linear"  # "linear" or "log10": applies to tests AND figures.
POWER_DIR = BASE_DIR / "Resultados" / "EEG" / "PotenciaBandas"
POWER_FILE = POWER_DIR / "power_subject_condition_zone.csv"
BEHAVIOR_FILE = BASE_DIR / "Protocolo2023_conducta.xlsx"
OUTPUT_DIR = POWER_DIR / "Estadistica"
FIGURES_DIR = OUTPUT_DIR / "Figuras"

ALPHA = 0.05
GROUPS = {"Novedad": ("Novelty", 0.27, 13), "Habituación": ("Habituation", 0.92, 8)}
CONDITIONS = ("Resting", "REY", "AUT")
CONDITION_CODES = dict(zip(CONDITIONS, (40, 60, 100)))
ZONES = {"frontal": 21, "central": 43, "temporal_L": 18, "temporal_R": 18, "occipital": 28}
MARGINAL_ZONE = "all_zones_mean"
ZONE_LABELS = {"frontal": "Frontal", "central": "Central", "temporal_L": "Left temporal",
               "temporal_R": "Right temporal", "occipital": "Occipital"}
BANDS = ("theta", "alpha")
EXCLUSIONS = {
    "02": "REY behavioral outlier",
    "15": "REY behavioral outlier",
    "12": "EEG exclusion",
    "23": "Poor EEG signal quality",
}


def participant_id(value: str) -> str:
    """Map a recording stem or two-digit ID to its participant ID (one string)."""
    match = re.fullmatch(r"(\d{1,2})(?:_test_2023(?:_merged_raw)?)?", str(value).strip())
    if not match:
        raise ValueError(f"Unrecognized participant identifier: {value!r}")
    return match.group(1).zfill(2)


def load_data(power_path: Path, behavior_path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Validate and join 690 power rows and 25 behavioral rows; return 630 selected
    subject-condition-zone-band rows and a four-row exclusion table.
    """
    power = pd.read_csv(power_path, dtype={"subject": str})
    behavior = pd.read_excel(behavior_path, sheet_name="Hoja1", dtype={"subject": str})
    required = {"subject", "condition", "condition_code", "zone", "band",
                "mean_power_uv2", "n_epochs", "n_channels"}
    if not required.issubset(power.columns) or not {"subject", "Grupo"}.issubset(behavior.columns):
        raise ValueError("Unexpected power or behavioral input columns.")
    behavior = behavior[["subject", "Grupo"]].copy()
    behavior["participant"] = behavior["subject"].map(participant_id)
    power["participant"] = power["subject"].map(participant_id)
    if len(behavior) != 25 or behavior["participant"].duplicated().any():
        raise ValueError("Expected 25 unique behavioral participants.")
    if behavior["Grupo"].isna().any() or set(behavior["Grupo"]) != set(GROUPS):
        raise ValueError("Invalid experimental group labels.")
    behavioral_ids = set(behavior["participant"])
    if not set(EXCLUSIONS).issubset(behavioral_ids):
        raise ValueError("An expected exclusion is absent from the behavioral workbook.")
    expected_eeg = behavioral_ids - {"12", "23"}
    if set(power["participant"]) != expected_eeg:
        raise ValueError("EEG input IDs differ from the expected 23-participant cohort.")
    keys = ["participant", "condition", "zone", "band"]
    expected = pd.MultiIndex.from_product(
        [sorted(expected_eeg), CONDITIONS, ZONES, BANDS], names=keys)
    actual = pd.MultiIndex.from_frame(power[keys])
    if actual.has_duplicates or len(actual) != len(expected) or not actual.isin(expected).all():
        raise ValueError("Expected exactly one row for every participant-condition-zone-band.")
    if not power["condition_code"].eq(power["condition"].map(CONDITION_CODES)).all():
        raise ValueError("Inconsistent condition codes.")
    if not power["n_epochs"].eq(12).all() or not power["n_channels"].eq(power["zone"].map(ZONES)).all():
        raise ValueError("Unexpected epoch or channel counts.")
    values = pd.to_numeric(power["mean_power_uv2"], errors="raise").to_numpy(dtype=float)
    if not np.isfinite(values).all() or (values <= 0).any():
        raise ValueError("Band powers must be positive and finite.")
    power["mean_power_uv2"] = values
    data = power.merge(behavior[["participant", "Grupo"]], on="participant",
                       how="left", validate="many_to_one").rename(columns={"Grupo": "group"})
    data = data.loc[~data["participant"].isin(EXCLUSIONS)].copy()
    counts = data.groupby("group")["participant"].nunique().to_dict()
    if counts != {key: info[2] for key, info in GROUPS.items()} or len(data) != 630:
        raise ValueError(f"Unexpected analysis sample: {counts}, {len(data)} rows.")
    if POWER_SCALE not in ("linear", "log10"):
        raise ValueError("POWER_SCALE must be 'linear' or 'log10'.")
    # Transform the extracted linear means, not the individual epochs or PSD bins.
    data["power"] = (data["mean_power_uv2"] if POWER_SCALE == "linear"
                     else np.log10(data["mean_power_uv2"]))
    exclusions = behavior.loc[behavior["participant"].isin(EXCLUSIONS),
                              ["participant", "Grupo"]].rename(columns={"Grupo": "group"})
    exclusions["reason"] = exclusions["participant"].map(EXCLUSIONS)
    return data, exclusions.sort_values("participant")


def subject_cube(data: pd.DataFrame) -> np.ndarray:
    """Return an N x 3 x 5 power array for one group and band, paired by ID."""
    columns = pd.MultiIndex.from_product([CONDITIONS, ZONES], names=["condition", "zone"])
    wide = data.pivot(index="participant", columns=["condition", "zone"], values="power")
    wide = wide.reindex(columns=columns).sort_index()
    if wide.isna().any().any():
        raise ValueError("Incomplete repeated-measures design.")
    return wide.to_numpy(dtype=float).reshape(len(wide), len(CONDITIONS), len(ZONES))


def normality(values: np.ndarray) -> dict:
    """Shapiro-Wilk for one N-vector of independent participant contrasts.

    Returns W, p and a diagnostic flag; a constant vector cannot be assessed.
    """
    if np.ptp(values) == 0:
        return {"shapiro_W": np.nan, "shapiro_p": np.nan, "normality": "constant"}
    result = stats.shapiro(values)
    return {"shapiro_W": float(result.statistic), "shapiro_p": float(result.pvalue),
            "normality": "review" if result.pvalue < ALPHA else "not_rejected"}


def repeated_measures_anova(cube: np.ndarray, group: str, band: str) -> tuple[list[dict], list[dict]]:
    """Compute a balanced two-factor within-subject ANOVA.

    Input: N x 3 x 5. Output: 3 effect rows and 14 Shapiro diagnostic rows.
    Orthogonal Helmert projections give N x 2, N x 4 and N x 8 effect scores.
    The univariate F uses each effect's subject x effect error term. Calculate
    Greenhouse-Geisser epsilon from each contrast covariance, including when
    the covariance is singular. Report p without correction for multiple tests.
    """
    n, c, z = cube.shape
    hc, hz = linalg.helmert(c), linalg.helmert(z)
    # Orthonormal projections, including normalized constant vectors on the
    # factor marginalized out for each main effect.
    effects = {
        "condition": cube.mean(axis=2) @ hc.T * np.sqrt(z),
        "zone": cube.mean(axis=1) @ hz.T * np.sqrt(c),
        "condition:zone": (hc @ cube @ hz.T).reshape(n, (c - 1) * (z - 1)),
    }
    rows, diagnostics = [], []
    for effect, scores in effects.items():
        d = scores.shape[1]
        means = scores.mean(axis=0)
        residuals = scores - means
        ss_effect = n * np.sum(means**2)
        ss_error = np.sum(residuals**2)
        df1, df2 = d, (n - 1) * d
        if ss_error <= 0:
            raise ValueError(f"Zero error variance for {group}/{band}/{effect}.")
        f_value = (ss_effect / df1) / (ss_error / df2)
        covariance = residuals.T @ residuals / (n - 1)
        # GG epsilon quantifies departure from sphericity; it needs no inverse.
        # Always use GG-adjusted degrees of freedom for ANOVA inference.
        epsilon = float(np.clip(np.trace(covariance)**2 /
                                (d * np.sum(covariance**2)), 1.0 / d, 1.0))
        # Mauchly's chi-square approximation is unavailable if covariance is
        # singular (e.g. the 8-dimensional interaction in the n=8 group).
        rank = int(np.linalg.matrix_rank(covariance))
        mauchly_w = mauchly_p = np.nan
        if n > d and rank == d:
            sign, logdet = np.linalg.slogdet(covariance)
            if sign > 0:
                log_w = min(0.0, logdet - d * np.log(np.trace(covariance) / d))
                f = 1 - (2 * d**2 + d + 2) / (6 * d * (n - 1))
                mauchly_w = np.exp(log_w)
                mauchly_p = stats.chi2.sf(-(n - 1) * f * log_w, d * (d + 1) / 2 - 1)
        checks = []
        for j in range(d):
            check = normality(scores[:, j])
            checks.append(check)
            diagnostics.append({"group": group, "band": band, "effect": effect,
                                "contrast_index": j + 1, "n": n, **check})
        review = any(check["normality"] != "not_rejected" for check in checks)
        rows.append({
            "group": group, "band": band, "effect": effect, "n": n,
            "SS_effect": ss_effect, "SS_error": ss_error, "F": f_value,
            "df1": df1, "df2": df2, "p_uncorrected": stats.f.sf(f_value, df1, df2),
            "epsilon_GG": epsilon, "df1_GG": epsilon * df1, "df2_GG": epsilon * df2,
            "p_GG": stats.f.sf(f_value, epsilon * df1, epsilon * df2),
            "partial_eta_squared": ss_effect / (ss_effect + ss_error),
            "covariance_rank": rank, "mauchly_W": mauchly_w, "mauchly_p_approx": mauchly_p,
            "sphericity": ("not_estimable" if np.isnan(mauchly_p)
                           else "rejected" if mauchly_p < ALPHA else "not_rejected"),
            "normality_flag": "review" if review else "not_rejected",
            "interpretation": "provisional: review normality" if review else "GG ANOVA",
        })
    return rows, diagnostics


def paired_comparisons(cube: np.ndarray, group: str, band: str,
                       zones: tuple[str, ...] = tuple(ZONES)) -> tuple[list[dict], list[dict]]:
    """Input N x 3 x K and K zone labels (K=5 regional or K=1 marginal).

    Return 3K two-sided planned paired tests and 3K descriptive rows.

    Shapiro-Wilk is applied to within-subject differences, not pooled observations.
    If normality is rejected or cannot be assessed, use Wilcoxon signed-rank.
    All-zero differences have p=1 (no evidence of a difference).
    No repeated observations are treated as independent, and no p values are
    adjusted for multiplicity.
    """
    n = len(cube)
    pairs, descriptions = [], []
    for j, zone in enumerate(zones):
        for i, condition in enumerate(CONDITIONS):
            values = cube[:, i, j]
            descriptions.append({"group": group, "band": band, "zone": zone,
                                 "condition": condition, "n": n,
                                 "mean": np.mean(values), "sd": np.std(values, ddof=1),
                                 "sem": stats.sem(values), "median": np.median(values)})
        for i, k in combinations(range(len(CONDITIONS)), 2):
            diff = cube[:, i, j] - cube[:, k, j]
            check = normality(diff)
            if check["normality"] == "not_rejected":
                result = stats.ttest_1samp(diff, popmean=0, alternative="two-sided")
                method, statistic, p_value, df = "Paired t-test", result.statistic, result.pvalue, n-1
            elif (diff == 0).all():
                method, statistic, p_value, df = "Wilcoxon (all differences zero)", 0.0, 1.0, np.nan
            else:
                result = stats.wilcoxon(diff, alternative="two-sided", method="auto", zero_method="wilcox")
                method, statistic, p_value, df = "Wilcoxon signed-rank", result.statistic, result.pvalue, np.nan
            pairs.append({"group": group, "band": band, "zone": zone,
                          "condition_A": CONDITIONS[i], "condition_B": CONDITIONS[k],
                          "n": n, "mean_difference_A_minus_B": np.mean(diff),
                          "median_difference_A_minus_B": np.median(diff),
                          **check, "method": method, "statistic": statistic, "df": df,
                          "p_raw": p_value})
    return pairs, descriptions


def plot_band_group(data: pd.DataFrame, contrasts: pd.DataFrame, descriptives: pd.DataFrame,
                    group: str, band: str, limits: tuple[float, float], path: Path,
                    marginal: bool = False) -> None:
    """Save one 5-panel regional or one single-panel marginal PNG per group/band.

    Input: N x 3 x K long-format values, 3K tests and 3K descriptive rows,
    with K=5 (regional) or K=1 (equal-weight regional marginal means).
    Limits contain the data and SEM bounds common to both groups for this band.
    Bars and black swarm points reproduce the behavioral figure style.
    """
    import matplotlib.pyplot as plt
    import seaborn as sns
    import cmocean

    label, position, n = GROUPS[group]
    sns.set_theme(style="white", context="talk", font_scale=0.88)
    if marginal:
        fig, ax = plt.subplots(figsize=(6.8, 6.2))
        panels = [ax]
        zones = (MARGINAL_ZONE,)
    else:
        fig, axes = plt.subplots(2, 3, figsize=(14, 9.3), sharey=True)
        panels = list(axes.flat)
        zones = tuple(ZONES)
    bottom, top = limits
    span = max(top - bottom, 1e-6)
    lower = bottom - 0.04 * span if bottom < 0 else 0.0
    ylabel = f"{band.capitalize()} power (µV²)" if POWER_SCALE == "linear" else f"log10({band} power / 1 µV²)"
    fig.suptitle(f"{band.capitalize()} power — {label} (n={n})", fontsize=20, weight="semibold")
    for ax, zone in zip(panels, zones):
        values = data.loc[data["zone"] == zone]
        ds = descriptives.loc[descriptives["zone"] == zone].set_index("condition").loc[list(CONDITIONS)]
        ax.bar(range(3), ds["mean"], yerr=ds["sem"], width=0.62, capsize=5,
               color=cmocean.cm.curl(position), alpha=0.85, edgecolor="none",
               ecolor="#303030", error_kw={"elinewidth": 1.6, "capthick": 1.6}, zorder=1)
        ax.set(xlim=(-0.5, 2.5), ylim=(lower, top + 0.63 * span),
               title="Mean across five zones" if marginal else ZONE_LABELS[zone],
               xlabel="", ylabel="")
        ax.set_xticks(range(3), CONDITIONS, fontsize=12)
        ax.tick_params(axis="y", labelsize=11)
        ax.grid(axis="y", alpha=0.13, zorder=0)
        sns.despine(ax=ax)
        # Short comparisons first; the comparison spanning all three bars is highest.
        for level, (a, b) in enumerate(((0, 1), (1, 2), (0, 2))):
            row = contrasts.loc[(contrasts["zone"] == zone) &
                                (contrasts["condition_A"] == CONDITIONS[a]) &
                                (contrasts["condition_B"] == CONDITIONS[b])].iloc[0]
            y = top + span * (0.09 + 0.16 * level)
            h = span * 0.025
            ax.plot([a, a, b, b], [y, y + h, y + h, y], color="#242424", linewidth=1.2)
            p = row["p_raw"]
            p_label = "p < 0.001" if p < 0.001 else f"p = {p:.3f}"
            test = "t" if row["method"] == "Paired t-test" else "W"
            ax.text((a + b) / 2, y + h + span * 0.025, f"{p_label} ({test})",
                    ha="center", va="bottom", fontsize=10)
        # Swarm positions use the final axis limits and keep the observed y values.
        sns.swarmplot(data=values, x="condition", y="power", order=CONDITIONS,
                      color="black", size=5.2, edgecolor="white", linewidth=0.6,
                      ax=ax, zorder=3, warn_thresh=0)
        ax.set(xlabel="", ylabel="")
        ax.set_xticks(range(3), CONDITIONS, fontsize=12)
    if marginal:
        ax.set_ylabel(ylabel, fontsize=14)
        fig.text(0.5, 0.02, "Mean ± SEM; dots: individual participants\n"
                 "t: paired t-test; W: Wilcoxon signed-rank; raw p values",
                 ha="center", va="bottom", fontsize=9)
        fig.tight_layout(rect=(0, 0.085, 1, 0.91))
    else:
        axes[1, 2].axis("off")
        axes[1, 2].text(0.08, 0.65, "Mean ± SEM\nBlack dots: individual participants\n"
                       "t: paired t-test\nW: Wilcoxon signed-rank\nTwo-sided, raw pairwise p values",
                       transform=axes[1, 2].transAxes, fontsize=12, va="top", linespacing=1.5)
        axes[0, 0].set_ylabel(ylabel, fontsize=14)
        axes[1, 0].set_ylabel(ylabel, fontsize=14)
        fig.tight_layout(rect=(0, 0, 1, 0.94), h_pad=2.0)
    fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    """Read the local inputs, run both bands/group models, and replace local outputs."""
    data, exclusions = load_data(POWER_FILE, BEHAVIOR_FILE)
    anova, diagnostics, comparisons, descriptives = [], [], [], []
    marginal_comparisons, marginal_descriptives = [], []
    # Equal-weight average of the five regions, on the selected analysis scale.
    # This yields one value per participant, condition and band (21 x 3 x 2).
    marginal_data = (data.groupby(["participant", "group", "band", "condition"],
                                  as_index=False)["power"].mean())
    marginal_data["zone"] = MARGINAL_ZONE
    for group in GROUPS:
        for band in BANDS:
            subset = data.loc[(data["group"] == group) & (data["band"] == band)]
            cube = subject_cube(subset)
            a, d = repeated_measures_anova(cube, group, band)
            p, ds = paired_comparisons(cube, group, band)
            # The marginal condition contrasts use the same equal-weight means
            # as the condition main effect. The SEM is across participants.
            mp, mds = paired_comparisons(cube.mean(axis=2, keepdims=True), group, band,
                                         (MARGINAL_ZONE,))
            anova.extend(a)
            diagnostics.extend(d)
            comparisons.extend(p)
            descriptives.extend(ds)
            marginal_comparisons.extend(mp)
            marginal_descriptives.extend(mds)

    anova = pd.DataFrame(anova)
    diagnostics = pd.DataFrame(diagnostics)
    comparisons = pd.DataFrame(comparisons)
    descriptives = pd.DataFrame(descriptives)
    marginal_comparisons = pd.DataFrame(marginal_comparisons)
    marginal_descriptives = pd.DataFrame(marginal_descriptives)
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    # A single scale setting is stored in every statistical table.
    for filename, frame in (("anova.csv", anova), ("assumptions.csv", diagnostics),
                            ("comparisons.csv", comparisons), ("descriptives.csv", descriptives),
                            ("comparisons_marginal.csv", marginal_comparisons),
                            ("descriptives_marginal.csv", marginal_descriptives)):
        frame.insert(0, "scale", POWER_SCALE)
        frame.to_csv(OUTPUT_DIR / filename, index=False, encoding="utf-8-sig")
    exclusions.to_csv(OUTPUT_DIR / "exclusions.csv", index=False, encoding="utf-8-sig")

    for band in BANDS:
        band_data = data.loc[data["band"] == band]
        band_ds = descriptives.loc[descriptives["band"] == band]
        # Identical limits across both groups and all five zones for a given band.
        limits = (min(0., band_data["power"].min(), (band_ds["mean"] - band_ds["sem"]).min()),
                  max(0., band_data["power"].max(), (band_ds["mean"] + band_ds["sem"]).max()))
        marg_data = marginal_data.loc[marginal_data["band"] == band]
        marg_ds = marginal_descriptives.loc[marginal_descriptives["band"] == band]
        # Common marginal y limits for the two groups, separate from regional plots.
        marginal_limits = (min(0., marg_data["power"].min(), (marg_ds["mean"] - marg_ds["sem"]).min()),
                           max(0., marg_data["power"].max(), (marg_ds["mean"] + marg_ds["sem"]).max()))
        for group, (label, _, _) in GROUPS.items():
            plot_band_group(band_data.loc[band_data["group"] == group],
                            comparisons.loc[(comparisons["band"] == band) & (comparisons["group"] == group)],
                            band_ds.loc[band_ds["group"] == group], group, band, limits,
                            FIGURES_DIR / f"{band}_{label.lower()}.png")
            plot_band_group(marg_data.loc[marg_data["group"] == group],
                            marginal_comparisons.loc[(marginal_comparisons["band"] == band) &
                                                     (marginal_comparisons["group"] == group)],
                            marg_ds.loc[marg_ds["group"] == group], group, band, marginal_limits,
                            FIGURES_DIR / f"{band}_{label.lower()}_marginal.png", marginal=True)

    provenance = {
        "scale": POWER_SCALE, "alpha_normality": ALPHA, "python": platform.python_version(),
        "packages": {name: version(name) for name in
                     ("numpy", "pandas", "scipy", "openpyxl", "matplotlib", "seaborn", "cmocean")},
        "inputs": {str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in (POWER_FILE, BEHAVIOR_FILE, Path(__file__))},
        "group_counts": data.groupby("group")["participant"].nunique().to_dict(),
        "model": "condition x zone repeated-measures ANOVA within each group and band",
        "anova_sphericity": "Greenhouse-Geisser for all effects; no multiplicity correction",
        "normality": "Shapiro-Wilk on Helmert scores; flag provisional omnibus results",
        "pairwise": "planned paired t-test or Wilcoxon signed-rank; raw two-sided p",
        "marginal_pairwise": "12 planned comparisons of equal-weight five-zone means on selected scale",
    }
    (OUTPUT_DIR / "environment.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")

    print(f"Scale: {POWER_SCALE}; participants: {provenance['group_counts']}")
    print(anova[["group", "band", "effect", "F", "df1_GG", "df2_GG", "p_GG",
                 "normality_flag"]].to_string(index=False))
    if (anova["normality_flag"] == "review").any():
        print("Review flagged ANOVA effects before interpretation; consider the log10 scale.")
    print(f"Analysis complete. Outputs: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
