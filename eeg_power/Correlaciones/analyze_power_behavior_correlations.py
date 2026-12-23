"""Protocol 2023: global theta/alpha and behavioral-score correlations.

Workflow: existing linear regional power CSV + behavioral workbook -> weighted
128-channel global power -> agreed outcome-specific exclusions -> correlations
by group and pooled -> local CSVs, PNGs and provenance. See README.md.
No EEG reprocessing, new outlier exclusions, or multiple-testing correction.
"""

from __future__ import annotations

import hashlib
import json
import math
import platform
import re
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats


# Editable settings. All input/output paths derive from BASE_DIR.
BASE_DIR = Path(r"D:\Doctorado\protocol2023\analisisFinal")
POWER_SCALE = "log10"  # "log10" or "linear"; applied AFTER channel averaging.
ALPHA_NORMALITY = 0.05
PERMUTATION_SEED = 2023
N_RESAMPLES = 49_999
# Optional explicit override after visual review (test IDs from correlations.csv).
SPEARMAN_OVERRIDES: tuple[str, ...] = ()

POWER_FILE = BASE_DIR / "Resultados" / "EEG" / "PotenciaBandas" / "power_subject_condition_zone.csv"
BEHAVIOR_FILE = BASE_DIR / "Protocolo2023_conducta.xlsx"
OUTPUT_DIR = BASE_DIR / "Resultados" / "EEG" / "Correlaciones"

GROUP_MAP = {"Novedad": "Novelty", "Habituación": "Habituation"}
GROUP_COLORS = {"Novelty": 0.27, "Habituation": 0.92}
SCOPES = ("Novelty", "Habituation", "Pooled")
ZONE_COUNTS = {"frontal": 21, "central": 43, "temporal_L": 18,
               "temporal_R": 18, "occipital": 28}
CONDITION_CODES = {"Resting": 40, "REY": 60, "AUT": 100}
BANDS = ("theta", "alpha")
EEG_EXCLUSIONS = {"12": "EEG quality/technical exclusion",
                  "23": "EEG poor signal quality"}
EXPECTED_OUTLIERS = {"REY": {"02", "15"}, "AUTs": {"11"}}
# Each tuple specifies an analysis family, power condition/band (if any), and score.
PAIRS = (
    ("rey_theta", "REY_EEG", "REY", "theta", "REY"),
    ("rey_alpha", "REY_EEG", "REY", "alpha", "REY"),
    ("auts_theta", "AUTs_EEG", "AUT", "theta", "AUTs"),
    ("auts_alpha", "AUTs_EEG", "AUT", "alpha", "AUTs"),
    ("rey_auts", "REY_AUTs", None, None, "AUTs"),
)
EXPECTED_COUNTS = {"REY_EEG": (13, 8), "AUTs_EEG": (12, 8), "REY_AUTs": (12, 10)}
PACKAGES = ("numpy", "pandas", "scipy", "matplotlib", "seaborn", "cmocean", "openpyxl")


def participant_id(value: object) -> str:
    """Normalize one recording stem or numeric ID to a two-digit string."""
    match = re.fullmatch(r"([0-9]{1,2})(?:_test_2023(?:_merged_raw)?)?", str(value).strip())
    if not match:
        raise ValueError(f"Unrecognized participant identifier: {value!r}")
    return f"{int(match.group(1)):02d}"


def load_behavior(path: Path) -> pd.DataFrame:
    """Read Hoja1 (25 rows) and return 25 x 4: participant, group, REY, AUTs.

    Validate unique IDs, the original 13/12 group sizes, finite scores,
    REY as stored (rounded), and AUTs = FLU + FLX + ORIs.
    """
    data = pd.read_excel(path, sheet_name="Hoja1", dtype={"subject": "string"})
    required = {"subject", "Grupo", "REY", "AUTs", "FLU", "FLX", "ORIs"}
    if not required.issubset(data.columns):
        raise ValueError(f"Behavior columns missing: {sorted(required - set(data.columns))}")
    data["participant"] = data["subject"].map(participant_id)
    data["group"] = data["Grupo"].map(GROUP_MAP)
    counts = data["group"].value_counts().to_dict()
    if len(data) != 25 or data["participant"].duplicated().any() or counts != {"Novelty": 13, "Habituation": 12}:
        raise ValueError("Expected 25 unique participants (13 Novelty, 12 Habituation).")
    if not set(EEG_EXCLUSIONS).issubset(data["participant"]):
        raise ValueError("Missing expected EEG-excluded participant.")
    for col in ("REY", "AUTs", "FLU", "FLX", "ORIs"):
        data[col] = pd.to_numeric(data[col], errors="raise")
        if not np.isfinite(data[col].to_numpy(dtype=float)).all():
            raise ValueError(f"Nonfinite behavioral values in {col}.")
    if not np.allclose(data["AUTs"], data["FLU"] + data["FLX"] + data["ORIs"]):
        raise ValueError("AUTs must equal FLU + FLX + ORIs.")
    return data[["participant", "group", "REY", "AUTs"]].sort_values("participant").reset_index(drop=True)


def behavioral_outliers(behavior: pd.DataFrame) -> pd.DataFrame:
    """Identify REY and AUTs flags on the original 25 x 4 table.

    Return three rows (outcome, participant, group, value, lower/upper fence).
    Stop if the flags differ from the approved behavioral analysis.
    """
    rows = []
    for outcome, expected_ids in EXPECTED_OUTLIERS.items():
        flagged = set()
        for group in GROUP_COLORS:
            subset = behavior.loc[behavior["group"].eq(group)]
            q1, q3 = subset[outcome].quantile([0.25, 0.75])
            iqr = q3 - q1
            lower, upper = q1 - 1.5 * iqr, q3 + 1.5 * iqr
            for row in subset.loc[(subset[outcome] < lower) | (subset[outcome] > upper)].itertuples():
                flagged.add(row.participant)
                rows.append({"outcome": outcome, "participant": row.participant,
                             "group": group, "value": getattr(row, outcome),
                             "lower_fence": lower, "upper_fence": upper})
        if flagged != expected_ids:
            raise ValueError(f"{outcome} outlier flags changed: expected {sorted(expected_ids)}, "
                             f"found {sorted(flagged)}. Review the workbook before continuing.")
    return pd.DataFrame(rows)


def load_global_power(path: Path, behavior: pd.DataFrame) -> pd.DataFrame:
    """Read 690 regional cells, validate axes, and return 92 x 8 global cells.

    Every participant-condition-band value is sum(linear region mean power *
    number of channels) / 128. Use only REY and AUT in the output.
    """
    power = pd.read_csv(path, encoding="utf-8-sig", dtype={"subject": "string"})
    required = {"subject", "condition", "condition_code", "zone", "band",
                "mean_power_uv2", "n_epochs", "n_channels"}
    if not required.issubset(power.columns):
        raise ValueError(f"Power columns missing: {sorted(required - set(power.columns))}")
    power["participant"] = power["subject"].map(participant_id)
    keys = ["participant", "condition", "zone", "band"]
    expected = pd.MultiIndex.from_product(
        [sorted(set(behavior["participant"]) - set(EEG_EXCLUSIONS)),
         list(CONDITION_CODES), list(ZONE_COUNTS), BANDS], names=keys)
    actual = pd.MultiIndex.from_frame(power[keys])
    if len(power) != 690 or actual.has_duplicates or not actual.sort_values().equals(expected.sort_values()):
        raise ValueError("Expected the complete 23 x 3 x 5 x 2 power grid, without duplicate cells.")
    for name, expected_values in (
            ("condition_code", power["condition"].map(CONDITION_CODES)),
            ("n_channels", power["zone"].map(ZONE_COUNTS)),
            ("n_epochs", 12)):
        values = pd.to_numeric(power[name], errors="raise")
        if not values.eq(expected_values).all():
            raise ValueError(f"Unexpected {name} in the regional power table.")
    power["mean_power_uv2"] = pd.to_numeric(power["mean_power_uv2"], errors="raise")
    if not np.isfinite(power["mean_power_uv2"]).all() or not power["mean_power_uv2"].gt(0).all():
        raise ValueError("Regional power must be finite and strictly positive.")
    power["n_channels"] = pd.to_numeric(power["n_channels"], errors="raise")
    power["weighted"] = power["mean_power_uv2"] * power["n_channels"]
    selected = power.loc[power["condition"].isin(("REY", "AUT"))]
    result = selected.groupby(["participant", "condition", "band"], as_index=False).agg(
        weighted_sum=("weighted", "sum"), n_channels=("n_channels", "sum"))
    if len(result) != 92 or not result["n_channels"].eq(128).all():
        raise ValueError("Expected 92 global cells with 128 channels in each.")
    result["power_uv2"] = result.pop("weighted_sum") / result["n_channels"]
    result["power"] = np.log10(result["power_uv2"]) if POWER_SCALE == "log10" else result["power_uv2"]
    result["power_scale"] = POWER_SCALE
    result = result.merge(behavior[["participant", "group"]], validate="many_to_one", on="participant")
    return result[["participant", "group", "condition", "band", "n_channels",
                   "power_uv2", "power_scale", "power"]]


def cohort_exclusions(behavior: pd.DataFrame, outliers: pd.DataFrame) -> pd.DataFrame:
    """Return 12 exclusion records for three distinct analysis cohorts.

    Each row has cohort, participant, group and reason(s).
    All AUTs-involving analyses inherit REY and AUTs flags; EEG analyses also
    exclude participants 12 and 23. No EEG exclusions in behavioral-only data.
    """
    rows = []
    for cohort in EXPECTED_COUNTS:
        reasons: dict[str, list[str]] = {}
        for r in outliers.itertuples():
            if r.outcome == "REY" or cohort != "REY_EEG":
                reasons.setdefault(r.participant, []).append(f"{r.outcome} groupwise IQR outlier")
        if cohort.endswith("_EEG"):
            for participant, reason in EEG_EXCLUSIONS.items():
                reasons.setdefault(participant, []).append(reason)
        for r in behavior.itertuples():
            if r.participant in reasons:
                rows.append({"cohort": cohort, "participant": r.participant,
                             "group": r.group, "reason": "; ".join(reasons[r.participant])})
    return pd.DataFrame(rows)


def pair_data(behavior: pd.DataFrame, power: pd.DataFrame, exclusions: pd.DataFrame,
              pair: tuple) -> pd.DataFrame:
    """Return N x 6 unique paired observations for one analysis family.

    N = 21 for REY_EEG, 20 for AUTs_EEG, 22 for REY_AUTs. x is global power
    in the selected scale (or REY for the behavioral pair); y is the score.
    """
    pair_id, cohort, condition, band, outcome = pair
    excluded = exclusions.loc[exclusions["cohort"].eq(cohort), "participant"]
    subset = behavior.loc[~behavior["participant"].isin(excluded)].copy()
    expected = dict(zip(GROUP_COLORS, EXPECTED_COUNTS[cohort]))
    if subset["group"].value_counts().to_dict() != expected:
        raise ValueError(f"{cohort}: participant counts differ from the approved cohort.")
    if condition is None:
        result = subset.rename(columns={"REY": "x", outcome: "y"})
    else:
        selected = power.loc[power["condition"].eq(condition) & power["band"].eq(band),
                             ["participant", "power"]]
        result = subset.merge(selected, on="participant", how="left", validate="one_to_one")
        result = result.rename(columns={"power": "x", outcome: "y"})
    if not np.isfinite(result[["x", "y"]].to_numpy(dtype=float)).all():
        raise ValueError(f"{pair_id}: missing/nonfinite paired data.")
    result["pair_id"] = pair_id
    result["cohort"] = cohort
    return result[["pair_id", "cohort", "participant", "group", "x", "y"]].sort_values("participant")


def spearman_permutation(x: np.ndarray, y: np.ndarray) -> tuple[float, float, str, int]:
    """Return Spearman rho and a two-sided pairings-permutation p, method, count.

    Rank once (average ranks for ties). Permuting only one standardized rank
    vector preserves both tie patterns and avoids redundant paired permutations.
    Exact enumeration when n! <= N_RESAMPLES; otherwise seeded Monte Carlo.
    """
    a, b = stats.rankdata(x), stats.rankdata(y)
    a, b = a - a.mean(), b - b.mean()
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b)

    def statistic(permuted: np.ndarray, axis: int = -1) -> np.ndarray:
        return np.sum(permuted * b, axis=axis)

    result = stats.permutation_test(
        (a,), statistic, permutation_type="pairings", vectorized=True,
        n_resamples=N_RESAMPLES, batch=1000, alternative="two-sided",
        rng=np.random.default_rng(PERMUTATION_SEED))
    exact = math.factorial(len(x)) <= N_RESAMPLES
    return float(np.clip(result.statistic, -1, 1)), float(result.pvalue), (
        "exact permutation" if exact else "Monte Carlo permutation"), len(result.null_distribution)


def correlate(data: pd.DataFrame, pair: tuple, scope: str) -> tuple[dict, dict]:
    """Return one correlation row and one assumptions row for N paired subjects.

    Use Pearson when both marginal Shapiro-Wilk screens and the OLS residual
    screen do not reject normality (or residuals are numerically zero).
    Otherwise use Spearman. Flag influential values for visual review; the
    pre-agreed exclusions are never changed here.
    """
    pair_id, cohort, condition, band, outcome = pair
    test_id = f"{pair_id}_{scope.lower()}"
    x, y = data["x"].to_numpy(float), data["y"].to_numpy(float)
    n = len(x)
    if n < 4 or np.ptp(x) == 0 or np.ptp(y) == 0:
        raise ValueError(f"{test_id}: at least four pairs and two nonconstant variables required.")
    shapiro_x, shapiro_y = float(stats.shapiro(x).pvalue), float(stats.shapiro(y).pvalue)
    regression = stats.linregress(x, y)
    fitted = regression.intercept + regression.slope * x
    residuals = y - fitted
    sxx = np.sum((x - x.mean()) ** 2)
    leverage = 1 / n + (x - x.mean()) ** 2 / sxx
    mse = np.sum(residuals ** 2) / (n - 2)
    perfect_fit = np.allclose(residuals, 0, atol=1e-12, rtol=0)
    if perfect_fit:
        shapiro_residual = math.nan
        max_cook, influential_id = 0.0, ""
    else:
        shapiro_residual = (float(stats.shapiro(residuals).pvalue)
                            if np.ptp(residuals) > 0 else math.nan)
        with np.errstate(divide="ignore", invalid="ignore"):
            cook = residuals ** 2 / (2 * mse) * leverage / (1 - leverage) ** 2
        # A near-unit leverage makes the ordinary Cook diagnostic undefined.
        cook = np.where(leverage >= 1 - 1e-12, np.inf, cook)
        i = int(np.argmax(cook))
        max_cook, influential_id = float(cook[i]), str(data.iloc[i]["participant"])
    normal = (shapiro_x >= ALPHA_NORMALITY and shapiro_y >= ALPHA_NORMALITY
              and (perfect_fit or shapiro_residual >= ALPHA_NORMALITY))
    override = test_id in SPEARMAN_OVERRIDES
    if normal and not override:
        res = stats.pearsonr(x, y, alternative="two-sided")
        coefficient, p_raw = float(res.statistic), float(res.pvalue)
        method, p_method, permutations = "Pearson", "parametric", 0
    else:
        coefficient, p_raw, p_method, permutations = spearman_permutation(x, y)
        method = "Spearman"
    counts = data["group"].value_counts()
    common = {"test_id": test_id, "pair_id": pair_id, "cohort": cohort, "scope": scope,
              "condition": condition or "", "band": band or "", "outcome": outcome,
              "power_scale": POWER_SCALE if band else "", "n": n}
    correlation = {**common, "n_novelty": int(counts.get("Novelty", 0)),
                   "n_habituation": int(counts.get("Habituation", 0)),
                   "method": method, "coefficient": coefficient, "p_raw": p_raw,
                   "p_method": p_method, "n_permutations": permutations}
    diagnostics = {**common, "shapiro_p_x": shapiro_x, "shapiro_p_y": shapiro_y,
                   "shapiro_p_ols_residual": shapiro_residual,
                   "perfect_linear_fit": perfect_fit,
                   "normality_alpha": ALPHA_NORMALITY, "normality_screen_pass": normal,
                   "manual_spearman_override": override, "selected_method": method,
                   "max_cook_distance": max_cook, "max_cook_participant": influential_id,
                   "cook_threshold": 4 / n, "influence_review": max_cook > 4 / n}
    return correlation, diagnostics


def plot_correlation(data: pd.DataFrame, result: dict, path: Path) -> None:
    """Save one group's/pooled N-point scatter plot, descriptive OLS line and p."""
    import cmocean

    sns.set_theme(style="white", context="talk", font_scale=0.85)
    fig, ax = plt.subplots(figsize=(6.0, 5.1))
    try:
        x, y = data["x"].to_numpy(float), data["y"].to_numpy(float)
        fit = stats.linregress(x, y)
        xx = np.linspace(x.min(), x.max(), 100)
        ax.plot(xx, fit.intercept + fit.slope * xx, color="#303030", lw=1.5, zorder=1,
                label="OLS fit (descriptive)")
        for group, position in GROUP_COLORS.items():
            subset = data.loc[data["group"].eq(group)]
            if not subset.empty:
                ax.scatter(subset["x"], subset["y"], color=cmocean.cm.curl(position),
                           s=60, linewidth=.6, edgecolor="white", zorder=3, label=group)
        title = (f"{result['band'].capitalize()} power vs {result['outcome']}"
                 if result["band"] else "REY vs AUTs")
        xlabel = ("REY score" if not result["band"] else
                  "log10(global power / 1 µV²)" if result["power_scale"] == "log10"
                  else "Global power (µV²)")
        symbol = "r" if result["method"] == "Pearson" else "ρ"
        p_label = "p < 0.001" if result["p_raw"] < .001 else f"p = {result['p_raw']:.3f}"
        ax.set(xlabel=xlabel, ylabel=f"{result['outcome']} score")
        ax.set_title(f"{title} — {result['scope']}\n"
                     f"{result['method']} {symbol} = {result['coefficient']:.3f}, "
                     f"{p_label}, n = {result['n']}", fontsize=14, weight="semibold", pad=13)
        # Display the group colors and distinguish the descriptive line from inference.
        ax.legend(frameon=False, fontsize=9, loc="best")
        sns.despine(ax=ax)
        ax.grid(axis="y", alpha=.13)
        ax.margins(.10)
        fig.tight_layout()
        fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
    finally:
        plt.close(fig)


def sha256(path: Path) -> str:
    """Return the hexadecimal SHA-256 digest of a local file."""
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    """Validate all inputs and write 15 tests, 15 PNGs and audit tables locally."""
    if POWER_SCALE not in ("log10", "linear"):
        raise ValueError("POWER_SCALE must be 'log10' or 'linear'.")
    expected_test_ids = {f"{pair[0]}_{scope.lower()}" for pair in PAIRS for scope in SCOPES}
    if not set(SPEARMAN_OVERRIDES).issubset(expected_test_ids):
        raise ValueError("Unknown test ID in SPEARMAN_OVERRIDES.")
    behavior = load_behavior(BEHAVIOR_FILE)
    outliers = behavioral_outliers(behavior)
    power = load_global_power(POWER_FILE, behavior)
    exclusions = cohort_exclusions(behavior, outliers)
    points, results, diagnostics = [], [], []
    plots = []
    for pair in PAIRS:
        paired = pair_data(behavior, power, exclusions, pair)
        points.append(paired)
        for scope in SCOPES:
            data = paired if scope == "Pooled" else paired.loc[paired["group"].eq(scope)]
            result, diagnostic = correlate(data, pair, scope)
            results.append(result)
            diagnostics.append(diagnostic)
            plots.append((data, result))
    points_table = pd.concat(points, ignore_index=True)
    if (len(results), len(points_table), len(exclusions), len(outliers)) != (15, 104, 12, 3):
        raise ValueError("Unexpected result dimensions.")
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    # Stage the complete run; overwrite stable names only after all figures exist.
    with TemporaryDirectory(prefix="correlations-stage-", dir=OUTPUT_DIR) as tmp:
        stage = Path(tmp)
        figures = stage / "Figuras"
        figures.mkdir()
        for name, table in {
            "global_power": power, "analysis_points": points_table,
            "correlations": pd.DataFrame(results), "assumptions": pd.DataFrame(diagnostics),
            "outliers": outliers, "exclusions": exclusions,
        }.items():
            table.to_csv(stage / f"{name}.csv", index=False, encoding="utf-8-sig")
        for data, result in plots:
            plot_correlation(data, result, figures / f"{result['test_id']}.png")
        meta = {
            "utc_time": datetime.now(timezone.utc).isoformat(),
            "python": platform.python_version(),
            "packages": {name: version(name) for name in PACKAGES},
            "power_scale": POWER_SCALE, "zone_channel_counts": ZONE_COUNTS,
            "normality_alpha": ALPHA_NORMALITY, "n_resamples": N_RESAMPLES,
            "permutation_seed": PERMUTATION_SEED, "spearman_overrides": SPEARMAN_OVERRIDES,
            "p_adjustment": "none", "power_file": str(POWER_FILE),
            "behavior_file": str(BEHAVIOR_FILE),
            "power_sha256": sha256(POWER_FILE), "behavior_sha256": sha256(BEHAVIOR_FILE),
            "script_sha256": sha256(Path(__file__)),
            "output_hashes": {p.relative_to(stage).as_posix(): sha256(p)
                              for p in sorted(stage.rglob("*")) if p.is_file()},
        }
        (stage / "run_info.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
        (OUTPUT_DIR / "Figuras").mkdir(exist_ok=True)
        for p in sorted(stage.rglob("*")):
            if p.is_file() and p.name != "run_info.json":
                p.replace(OUTPUT_DIR / p.relative_to(stage))
        (stage / "run_info.json").replace(OUTPUT_DIR / "run_info.json")
    print(pd.DataFrame(results)[["test_id", "n", "method", "coefficient", "p_raw"]].to_string(index=False))
    print(f"Saved 15 correlations and 15 PNGs in {OUTPUT_DIR}")
    if any(d["influence_review"] for d in diagnostics):
        print("Review plots for influential observations (assumptions.csv); no additional exclusions applied.")


if __name__ == "__main__":
    main()
