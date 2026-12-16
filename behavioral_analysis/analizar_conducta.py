"""Compare behavioral outcomes by experimental group and by sex.

Workflow: local behavioral workbook -> groupwise outlier screening ->
outcome-specific exclusion unions -> assumption diagnostics -> six independent-
sample comparisons -> CSV and PNG.

Input: one Excel sheet with 25 participant rows and columns subject, Sexo,
Grupo, REY, AUTo, AUTs, FLU, FLX, ORIo, ORIs. REY is used as stored (rounded).
Each comparison has two independent groups; after exclusions its sample sizes
may differ by outcome. The subject is the unit of analysis.

Output: six rows in comparaciones.csv, six rows in supuestos.csv, twelve rows
in descriptivos.csv, zero or more rows in outliers.csv (direct detections) and
exclusiones.csv (actual analysis exclusions), six PNG figures, and entorno.json.
All outputs are replaced on a repeated local execution.

Dependencies: Python >=3.10; pandas, openpyxl, NumPy, SciPy, Matplotlib,
seaborn, cmocean. Actual versions are written to entorno.json at runtime.
Statistical decisions: two-sided raw p values only; no multiplicity adjustment.
"""

from __future__ import annotations

import json
import math
import sys
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats


# One editable root: all input and output paths are derived from it.
BASE_DIR = Path(r"D:\Doctorado\protocol2023\analisisFinal")
INPUT_FILE = BASE_DIR / "Protocolo2023_conducta.xlsx"
OUTPUT_DIR = BASE_DIR / "Resultados" / "Conducta"
FIGURES_DIR = OUTPUT_DIR / "Figuras"

ALPHA_NORMALITY = 0.05
OUTCOMES = ("REY", "AUTo", "AUTs")
GROUPS = ("Novedad", "Habituación")
SEXES = ("M", "F")
REQUIRED = ("subject", "Sexo", "Grupo", *OUTCOMES, "FLU", "FLX", "ORIo", "ORIs")


def load_behavior(path: Path) -> pd.DataFrame:
    """Read and validate one participant per row; return 25 x 11+ columns.

    Inputs: Excel path with the required columns; outputs: a validated table.
    Names, if present, are not copied to any result file.
    """
    data = pd.read_excel(path, sheet_name="Hoja1", dtype={"subject": "string"})
    missing = set(REQUIRED) - set(data.columns)
    if missing:
        raise ValueError(f"Missing input columns: {sorted(missing)}")
    data["subject"] = data["subject"].str.strip()
    if data["subject"].isna().any() or data["subject"].duplicated().any():
        raise ValueError("Participant IDs must be nonempty and unique.")
    if data["Grupo"].isna().any() or set(data["Grupo"]) != set(GROUPS):
        raise ValueError(f"Grupo must contain exactly {GROUPS}.")
    if data["Sexo"].isna().any() or set(data["Sexo"]) != set(SEXES):
        raise ValueError(f"Sexo must contain exactly {SEXES}.")
    for column in (*OUTCOMES, "FLU", "FLX", "ORIo", "ORIs"):
        data[column] = pd.to_numeric(data[column], errors="raise")
        if not np.isfinite(data[column].to_numpy(dtype=float)).all():
            raise ValueError(f"Missing or non-finite values in {column}.")
    if not np.allclose(data["AUTo"], data["FLU"] + data["FLX"] + data["ORIo"]):
        raise ValueError("AUTo does not equal FLU + FLX + ORIo.")
    if not np.allclose(data["AUTs"], data["FLU"] + data["FLX"] + data["ORIs"]):
        raise ValueError("AUTs does not equal FLU + FLX + ORIs.")
    return data


def remove_outliers(data: pd.DataFrame, outcome: str) -> tuple[pd.DataFrame, list[dict]]:
    """Apply 1.5 x IQR fences within each experimental group for one outcome.

    Input: N x participant table. Output: at most N rows and exclusion records.
    Detection for each outcome uses the complete cohort before any exclusions.
    Pandas' default linear interpolation defines the quartiles.
    """
    removed = []
    for group in GROUPS:
        subset = data.loc[data["Grupo"] == group]
        q1, q3 = subset[outcome].quantile([0.25, 0.75])
        iqr = q3 - q1
        lower, upper = q1 - 1.5 * iqr, q3 + 1.5 * iqr
        flagged = subset.loc[(subset[outcome] < lower) | (subset[outcome] > upper)]
        for _, row in flagged.iterrows():
            removed.append({"outcome": outcome, "subject": row["subject"],
                            "Grupo": group, "value": row[outcome],
                            "lower_fence": lower, "upper_fence": upper})
    excluded_ids = {row["subject"] for row in removed}
    return data.loc[~data["subject"].isin(excluded_ids)].copy(), removed


def apply_exclusions(data: pd.DataFrame, outcome: str,
                     detected: dict[str, list[dict]]) -> tuple[pd.DataFrame, list[dict]]:
    """Apply the union of REY and target-outcome flags to N participant rows.

    REY uses REY flags only. AUTo and AUTs use REY flags plus their own flags,
    each calculated from the original full cohort. Return the retained table
    and one exclusion record per subject for this outcome (0 to N rows).
    """
    sources = ("REY",) if outcome == "REY" else ("REY", outcome)
    reasons: dict[str, list[str]] = {}
    for source in sources:
        for record in detected[source]:
            reasons.setdefault(record["subject"], []).append(source)
    excluded = data.loc[data["subject"].isin(reasons)]
    exclusions = [
        {"outcome": outcome, "subject": row["subject"], "Grupo": row["Grupo"],
         "outcome_value": row[outcome],
         "criterion_outcomes": ",".join(reasons[row["subject"]])}
        for _, row in excluded.iterrows()
    ]
    return data.loc[~data["subject"].isin(reasons)].copy(), exclusions


def _mean_sem(values: np.ndarray) -> tuple[float, float]:
    """Return mean and sample SEM of one vector with at least two observations."""
    return float(np.mean(values)), float(stats.sem(values))


def compare(data: pd.DataFrame, outcome: str, factor: str, levels: tuple[str, str]):
    """Compare two independent groups for one outcome; return three flat rows.

    Input: filtered N x participant table, outcome and factor names. Output:
    one comparison row, one assumption row, and two descriptive rows.
    Shapiro p < 0.05 in either group selects Mann-Whitney U; otherwise Welch.
    Levene with median center is descriptive; Welch allows unequal variances.
    """
    arrays = [data.loc[data[factor] == level, outcome].to_numpy(dtype=float)
              for level in levels]
    if any(len(a) < 3 for a in arrays):
        raise ValueError(f"At least three observations per level required: {outcome}/{factor}")

    normality = [float(stats.shapiro(a).pvalue) if len(np.unique(a)) > 1 else math.nan
                 for a in arrays]
    levene = float(stats.levene(*arrays, center="median").pvalue)
    normal = all(np.isfinite(p) and p >= ALPHA_NORMALITY for p in normality)
    if normal:
        test = stats.ttest_ind(*arrays, equal_var=False, alternative="two-sided")
        method = "Welch t-test"
        statistic_name = "t"
        degrees_freedom = float(test.df)
    else:
        # Asymptotic mode corrects for ties in rounded REY and discrete AUT.
        test = stats.mannwhitneyu(*arrays, alternative="two-sided", method="asymptotic")
        method = "Mann-Whitney U"
        statistic_name = "U"
        degrees_freedom = math.nan

    means_sems = [_mean_sem(a) for a in arrays]
    comparison = {"outcome": outcome, "factor": factor, "level_1": levels[0],
                  "level_2": levels[1], "n_1": len(arrays[0]), "n_2": len(arrays[1]),
                  "method": method, "statistic_name": statistic_name,
                  "statistic": float(test.statistic), "df": degrees_freedom,
                  "p_raw": float(test.pvalue),
                  "mean_difference_1_minus_2": means_sems[0][0] - means_sems[1][0]}
    diagnostics = {"outcome": outcome, "factor": factor,
                   "shapiro_p_1": normality[0], "shapiro_p_2": normality[1],
                   "levene_median_p": levene, "normality_alpha": ALPHA_NORMALITY,
                   "selected_method": method}
    descriptives = [
        {"outcome": outcome, "factor": factor, "level": level, "n": len(array),
         "mean": mean_sem[0], "sem": mean_sem[1],
         "median": float(np.median(array)),
         "q1": float(np.quantile(array, 0.25)),
         "q3": float(np.quantile(array, 0.75))}
        for level, array, mean_sem in zip(levels, arrays, means_sems)
    ]
    return comparison, diagnostics, descriptives


def plot_comparison(data: pd.DataFrame, comparison: dict, descriptives: list[dict],
                    output: Path) -> None:
    """Save one mean +/- SEM bar figure with nonoverlapping black participant dots.

    Input: filtered participant rows, one test and two descriptive rows.
    Output: one PNG; repeat runs overwrite the same file.
    """
    import cmocean
    import matplotlib.pyplot as plt
    import seaborn as sns

    factor = comparison["factor"]
    outcome = comparison["outcome"]
    levels = GROUPS if factor == "Grupo" else SEXES
    labels = ("Novelty", "Habituation") if factor == "Grupo" else ("Male", "Female")
    positions = (0.27, 0.92) if factor == "Grupo" else (0.08, 0.73)
    colors = [cmocean.cm.curl(position) for position in positions]
    means = [row["mean"] for row in descriptives]
    errors = [row["sem"] for row in descriptives]
    sns.set_theme(style="white", context="talk", font_scale=0.88)
    fig, ax = plt.subplots(figsize=(5.8, 5.1))
    ax.bar([0, 1], means, yerr=errors, width=0.62, capsize=5,
           color=colors, alpha=0.85, edgecolor="none", ecolor="#303030",
           error_kw={"elinewidth": 1.6, "capthick": 1.6}, zorder=1)
    sns.swarmplot(data=data, x=factor, y=outcome, order=levels, color="black",
                  size=6.0, edgecolor="white", linewidth=0.6, ax=ax, zorder=3)
    ax.set_xticks([0, 1], [f"{label}\nn={row['n']}"
                           for label, row in zip(labels, descriptives)])
    ax.set_xlabel("")
    ax.set_ylabel("REY score" if outcome == "REY" else f"{outcome} score")
    ax.set_title(f"{outcome} by {'experimental group' if factor == 'Grupo' else 'sex'}",
                 fontsize=15, weight="semibold", pad=16)
    top = max(float(data[outcome].max()), *(m + e for m, e in zip(means, errors)))
    bottom = min(0.0, float(data[outcome].min()))
    span = max(top - bottom, 0.2 if outcome == "REY" else 2.0)
    bracket_y = top + span * 0.12
    ax.plot([0, 0, 1, 1], [bracket_y, bracket_y + span * 0.03,
                            bracket_y + span * 0.03, bracket_y],
            color="#242424", linewidth=1.2)
    p = comparison["p_raw"]
    p_label = "p < 0.001" if p < 0.001 else f"p = {p:.3f}"
    ax.text(0.5, bracket_y + span * 0.07, p_label, ha="center", fontsize=12)
    ax.text(0.5, 0.98, comparison["method"], ha="center", va="top",
            transform=ax.transAxes, fontsize=9, color="#555555")
    ax.set_ylim(bottom, bracket_y + span * 0.25)
    sns.despine(ax=ax)
    ax.grid(axis="y", alpha=0.13, zorder=0)
    fig.tight_layout()
    fig.savefig(output, dpi=300, bbox_inches="tight")
    plt.close(fig)


def _package_versions() -> dict:
    """Return local interpreter and dependency versions for runtime provenance."""
    packages = ("pandas", "openpyxl", "numpy", "scipy", "matplotlib", "seaborn", "cmocean")
    result = {"python": sys.version.split()[0]}
    for package in packages:
        try:
            result[package] = version(package)
        except PackageNotFoundError:
            result[package] = "not installed"
    return result


def main() -> None:
    """Run six contrasts and replace the named local result files and PNGs."""
    import cmocean  # Fail before writing any results if the palette is unavailable.

    data = load_behavior(INPUT_FILE)
    comparison_rows, diagnostic_rows, descriptive_rows = [], [], []
    outlier_rows, exclusion_rows = [], []
    detected = {outcome: remove_outliers(data, outcome)[1] for outcome in OUTCOMES}
    for outcome in OUTCOMES:
        outlier_rows.extend(detected[outcome])
    figures = []
    for outcome in OUTCOMES:
        filtered, exclusions = apply_exclusions(data, outcome, detected)
        exclusion_rows.extend(exclusions)
        for factor, levels, suffix in (("Grupo", GROUPS, "grupo"),
                                       ("Sexo", SEXES, "sexo")):
            comparison, diagnostics, descriptives = compare(filtered, outcome, factor, levels)
            comparison_rows.append(comparison)
            diagnostic_rows.append(diagnostics)
            descriptive_rows.extend(descriptives)
            figures.append((filtered, comparison, descriptives,
                            FIGURES_DIR / f"{outcome.lower()}_{suffix}.png"))

    # Create output directories only after all comparisons have been validated.
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(comparison_rows).to_csv(OUTPUT_DIR / "comparaciones.csv", index=False,
                                         encoding="utf-8-sig")
    pd.DataFrame(diagnostic_rows).to_csv(OUTPUT_DIR / "supuestos.csv", index=False,
                                         encoding="utf-8-sig")
    pd.DataFrame(descriptive_rows).to_csv(OUTPUT_DIR / "descriptivos.csv", index=False,
                                          encoding="utf-8-sig")
    pd.DataFrame(outlier_rows,
                 columns=("outcome", "subject", "Grupo", "value", "lower_fence", "upper_fence")
                 ).to_csv(OUTPUT_DIR / "outliers.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(exclusion_rows,
                 columns=("outcome", "subject", "Grupo", "outcome_value", "criterion_outcomes")
                 ).to_csv(OUTPUT_DIR / "exclusiones.csv", index=False, encoding="utf-8-sig")
    (OUTPUT_DIR / "entorno.json").write_text(
        json.dumps(_package_versions(), ensure_ascii=False, indent=2), encoding="utf-8")
    for filtered, comparison, descriptives, path in figures:
        plot_comparison(filtered, comparison, descriptives, path)
    print(f"Saved six comparisons and figures to {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
