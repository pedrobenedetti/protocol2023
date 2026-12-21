"""Mixed group x condition x zone ANOVA and between-group contrasts.

Workflow: extracted participant-condition-zone power means -> validated cohort
-> selected power scale -> two mixed ANOVAs -> between-group contrasts at four
levels of aggregation -> participant-level descriptive tables and PNG figures.

Inputs: 690 power rows from 23 EEG participants and 25 behavioral workbook rows.
Use 21 participants (13 Novelty, 8 Habituation), 3 conditions, 5 zones, 2 bands.
Outputs: 14 ANOVA effect rows, 30 contrast-level assumption rows, 48 independent
group comparisons, 96 descriptive rows, 20 main-effect descriptive rows, 8 PNGs,
exclusions and environment JSON. All outputs are local and overwritten on rerun.

Python >= 3.10; NumPy, pandas, SciPy, openpyxl, Matplotlib, seaborn, cmocean.
Keep analyze_theta_alpha_power.py in the same directory for shared input
validation, participant indexing, settings and normality diagnostics.
"""

from __future__ import annotations

import hashlib
import json
import platform
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import linalg, stats

import analyze_theta_alpha_power as within

# All input and output paths derive from this root.
BASE_DIR = Path(r"D:\Doctorado\protocol2023\analisisFinal")
POWER_SCALE = "log10"  # "log10" or "linear"; tests and figures use the same scale.
POWER_DIR = BASE_DIR / "Resultados" / "EEG" / "PotenciaBandas"
POWER_FILE = POWER_DIR / "power_subject_condition_zone.csv"
BEHAVIOR_FILE = BASE_DIR / "Protocolo2023_conducta.xlsx"
OUTPUT_DIR = POWER_DIR / "Estadistica_Grupos"
FIGURES_DIR = OUTPUT_DIR / "Figuras"

GROUPS = within.GROUPS
CONDITIONS = within.CONDITIONS
ZONES = tuple(within.ZONES)
ZONE_LABELS = within.ZONE_LABELS
BANDS = within.BANDS
ALPHA = within.ALPHA
ALL = "all"
GROUP_ORDER = tuple(GROUPS)  # Novelty first; differences are Novelty minus Habituation.


def mixed_anova(cubes: dict[str, np.ndarray], band: str) -> tuple[list[dict], list[dict]]:
    """Return seven Type-III mixed ANOVA effects and 15 diagnostic rows per band.

    Input: group -> N_g x 3 x 5 participant power array, N_1=13, N_2=8.
    Orthogonal contrast scores isolate each within-subject effect. A two-group
    linear model is fit in each score space, with pooled subject-within-group
    residuals. Equal group weights define the condition and zone main effects
    (Type III); group interactions use the difference of group score means.
    Greenhouse-Geisser epsilon is applied to all non-scalar within effects.
    """
    a, b = (cubes[g] for g in GROUP_ORDER)
    n1, n2 = len(a), len(b)
    n = n1 + n2
    c, z = len(CONDITIONS), len(ZONES)
    hc, hz = linalg.helmert(c), linalg.helmert(z)

    # One normalized constant projection and three orthogonal within-effect
    # projections. The projections have dimensions 1, 2, 4 and 8 respectively.
    spaces = {
        "group": (a.mean(axis=(1, 2))[:, None] * np.sqrt(c*z),
                  b.mean(axis=(1, 2))[:, None] * np.sqrt(c*z)),
        "condition": (a.mean(axis=2) @ hc.T * np.sqrt(z),
                      b.mean(axis=2) @ hc.T * np.sqrt(z)),
        "zone": (a.mean(axis=1) @ hz.T * np.sqrt(c),
                 b.mean(axis=1) @ hz.T * np.sqrt(c)),
        "condition:zone": ((hc @ a @ hz.T).reshape(n1, (c-1)*(z-1)),
                           (hc @ b @ hz.T).reshape(n2, (c-1)*(z-1))),
    }
    rows, diagnostics = [], []
    for space, (x, y) in spaces.items():
        d = x.shape[1]
        mx, my = x.mean(axis=0), y.mean(axis=0)
        rx, ry = x - mx, y - my
        # The denominator is pooled within-group residual SS, not independent
        # condition/zone rows. Error df are d times the between-subject residual df.
        residual_df = n - 2
        ss_error = float(np.sum(rx**2) + np.sum(ry**2))
        if ss_error <= 0:
            raise ValueError(f"{band}/{space}: zero residual variance.")
        covariance = (rx.T @ rx + ry.T @ ry) / residual_df
        epsilon = 1.0 if d == 1 else float(np.clip(
            np.trace(covariance)**2 / (d * np.sum(covariance**2)), 1/d, 1))
        rank = int(np.linalg.matrix_rank(covariance))

        # Shapiro-Wilk within each group; median-centered Levene on the same
        # independent participant scores. These are diagnostics, not proof of
        # multivariate normality or equality of the full covariance matrices.
        normality_flag, variance_flag = False, False
        for j in range(d):
            nx, ny = within.normality(x[:, j]), within.normality(y[:, j])
            lv = stats.levene(x[:, j], y[:, j], center="median")
            normality_flag |= any(q["normality"] != "not_rejected" for q in (nx, ny))
            variance_flag |= not np.isfinite(lv.pvalue) or lv.pvalue < ALPHA
            diagnostics.append({
                "band": band, "score_space": space, "contrast_index": j+1,
                "n_novelty": n1, "n_habituation": n2,
                "shapiro_W_novelty": nx["shapiro_W"], "shapiro_p_novelty": nx["shapiro_p"],
                "normality_novelty": nx["normality"],
                "shapiro_W_habituation": ny["shapiro_W"], "shapiro_p_habituation": ny["shapiro_p"],
                "normality_habituation": ny["normality"],
                "levene_F": lv.statistic, "levene_p": lv.pvalue,
            })

        # For a group difference, Var(mean1 - mean2) = (1/n1 + 1/n2) Sigma.
        # For the Type-III within effect, Var((mean1 + mean2)/2) is 1/4 of
        # that covariance. The two hypothesis SS are therefore obtained
        # by dividing squared Euclidean norms by those scalar factors.
        variance_factor = 1/n1 + 1/n2
        ss_difference = float(np.sum((mx-my)**2) / variance_factor)
        hypotheses = [(space, ss_difference)] if space == "group" else [
            (space, float(np.sum(((mx+my)/2)**2) / (variance_factor/4))),
            ("group:"+space, ss_difference),
        ]
        for effect, ss_effect in hypotheses:
            df1, df2 = d, residual_df*d
            f = (ss_effect/df1)/(ss_error/df2)
            flags = "review" if normality_flag or variance_flag else "not_rejected"
            rows.append({
                "band": band, "effect": effect, "n_novelty": n1, "n_habituation": n2,
                "SS_effect": ss_effect, "SS_error": ss_error, "F": f,
                "df1": df1, "df2": df2, "p_uncorrected": stats.f.sf(f, df1, df2),
                "epsilon_GG": epsilon, "df1_GG": df1*epsilon, "df2_GG": df2*epsilon,
                "p_GG": stats.f.sf(f, df1*epsilon, df2*epsilon),
                "partial_eta_squared": ss_effect/(ss_effect+ss_error),
                "pooled_covariance_rank": rank,
                "normality_flag": "review" if normality_flag else "not_rejected",
                "variance_flag": "review" if variance_flag else "not_rejected",
                "assumptions_flag": flags,
            })
    return rows, diagnostics


def aggregate_power(data: pd.DataFrame) -> pd.DataFrame:
    """Return participant-level values for 4 comparison scopes (1008 rows).

    Input: 630 rows, one per participant x band x condition x zone.
    Output: 21 x 2 x (1+3+5+15) values; averaging only within participant
    on the chosen analysis scale with equal condition/zone weights.
    """
    keys = ["participant", "group", "band"]
    overall = data.groupby(keys, as_index=False)["power"].mean().assign(
        condition=ALL, zone=ALL, scope="overall")
    condition = data.groupby(keys+["condition"], as_index=False)["power"].mean().assign(
        zone=ALL, scope="condition")
    zone = data.groupby(keys+["zone"], as_index=False)["power"].mean().assign(
        condition=ALL, scope="zone")
    cells = data[keys+["condition", "zone", "power"]].copy().assign(scope="condition_zone")
    return pd.concat([overall, condition, zone, cells], ignore_index=True)


def compare_groups(values: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return 48 independent comparisons and 96 group descriptive rows.

    Input: 1008 participant-level rows, 24 comparison cells per band.
    Welch t-test when both Shapiro-Wilk diagnostics do not reject; otherwise
    Mann-Whitney U. P values are two-sided and raw. Group A is always Novelty.
    """
    tests, desc = [], []
    for (band, scope, condition, zone), cell in values.groupby(
            ["band", "scope", "condition", "zone"], sort=False):
        identity = dict(band=band, scope=scope, condition=condition, zone=zone)
        arrays = []
        for group in GROUP_ORDER:
            subset = cell.loc[cell["group"] == group]
            x = subset["power"].to_numpy()
            if len(x) != GROUPS[group][2] or subset["participant"].duplicated().any():
                raise ValueError(f"Incomplete or duplicated comparison cell: {identity}, {group}")
            arrays.append(x)
            desc.append({**identity, "group": group, "n": len(x), "mean": np.mean(x),
                         "sd": np.std(x, ddof=1), "sem": stats.sem(x), "median": np.median(x)})
        x, y = arrays
        nx, ny = within.normality(x), within.normality(y)
        lv = stats.levene(x, y, center="median")
        if nx["normality"] == ny["normality"] == "not_rejected":
            result = stats.ttest_ind(x, y, equal_var=False, alternative="two-sided")
            method, df = "Welch t-test", result.df
        else:
            result = stats.mannwhitneyu(x, y, alternative="two-sided", method="auto")
            method, df = "Mann-Whitney U", np.nan
        tests.append({**identity, "group_A": GROUP_ORDER[0], "group_B": GROUP_ORDER[1],
                      "n_A": len(x), "n_B": len(y),
                      "mean_difference_A_minus_B": np.mean(x)-np.mean(y),
                      "median_difference_A_minus_B": np.median(x)-np.median(y),
                      "shapiro_W_A": nx["shapiro_W"], "shapiro_p_A": nx["shapiro_p"],
                      "normality_A": nx["normality"],
                      "shapiro_W_B": ny["shapiro_W"], "shapiro_p_B": ny["shapiro_p"],
                      "normality_B": ny["normality"],
                      "levene_F": lv.statistic, "levene_p": lv.pvalue,
                      "method": method, "statistic": result.statistic, "df": df,
                      "p_raw": result.pvalue})
    return pd.DataFrame(tests), pd.DataFrame(desc)


def main_effect_descriptives(desc: pd.DataFrame) -> pd.DataFrame:
    """Return 20 main-effect descriptive rows (2 bands x (2+3+5) levels).

    Group means use their own participants. Condition and zone means give
    equal weight to the two group-specific means (Type III). SEM is
    sqrt(SEM_Novelty^2 + SEM_Habituation^2)/2 for these marginal means.
    """
    rows = []
    for band in BANDS:
        for scope, levels in (("overall", GROUP_ORDER), ("condition", CONDITIONS), ("zone", ZONES)):
            for level in levels:
                d = desc.loc[(desc["band"] == band) & (desc["scope"] == scope)]
                if scope == "overall":
                    r = d.loc[d["group"] == level].iloc[0]
                    rows.append(dict(band=band, effect="group", level=level, n=int(r["n"]),
                                     mean=r["mean"], sem=r["sem"]))
                else:
                    d = d.loc[d[scope] == level]
                    rows.append(dict(band=band, effect=scope, level=level, n=int(d["n"].sum()),
                                     mean=d["mean"].mean(), sem=np.sqrt(np.sum(d["sem"]**2))/2))
    return pd.DataFrame(rows)


def p_label(p: float) -> str:
    """Format a numeric p value for a plot (one string)."""
    return "p < 0.001" if p < 0.001 else f"p = {p:.3f}"


def y_limits(values: pd.DataFrame, desc: pd.DataFrame) -> tuple[float, float]:
    """Return lower and upper data/SEM bounds shared by comparable panels."""
    return (min(0., values["power"].min(), (desc["mean"]-desc["sem"]).min()),
            max(0., values["power"].max(), (desc["mean"]+desc["sem"]).max()))


def draw_group_panel(ax, values: pd.DataFrame, desc: pd.DataFrame, tests: pd.DataFrame,
                     category: str, levels: tuple, labels: tuple, limits: tuple,
                     title: str, ylabel: str) -> None:
    """Draw pairs of colored bars, independent subject dots, and between-group p.

    Input: 21 x K participant rows, 2K descriptive rows, K comparison rows,
    axis, K ordered levels and labels, shared data limits. No return value.
    """
    import cmocean
    import seaborn as sns

    bottom, top = limits
    span = max(top-bottom, 1e-6)
    positions = np.arange(len(levels))
    offsets = (-0.2, 0.2)
    for group, offset in zip(GROUP_ORDER, offsets):
        ds = desc.loc[desc["group"] == group].set_index(category).loc[list(levels)]
        ax.bar(positions+offset, ds["mean"], yerr=ds["sem"], width=0.36, capsize=4,
               color=cmocean.cm.curl(GROUPS[group][1]), alpha=0.85, edgecolor="none",
               ecolor="#303030", error_kw={"elinewidth": 1.4, "capthick": 1.4}, zorder=1)
    ax.set(xlim=(-0.5, len(levels)-0.5),
           ylim=(bottom-0.04*span if bottom < 0 else 0, top+0.30*span),
           title=title, xlabel="", ylabel=ylabel)
    sns.swarmplot(data=values, x=category, y="power", hue="group", order=list(levels),
                  hue_order=list(GROUP_ORDER), dodge=True, palette={g: "black" for g in GROUP_ORDER},
                  size=4.3, edgecolor="white", linewidth=0.5, legend=False, warn_thresh=0,
                  ax=ax, zorder=3)
    ax.set(xlabel="", ylabel=ylabel)
    ax.set_xticks(positions, labels, fontsize=11)
    ax.tick_params(axis="y", labelsize=11)
    ax.grid(axis="y", alpha=0.13, zorder=0)
    sns.despine(ax=ax)
    for j, level in enumerate(levels):
        r = tests.loc[tests[category] == level].iloc[0]
        l, rr = j+offsets[0], j+offsets[1]
        h, y = span*0.025, top+span*0.05
        ax.plot([l,l,rr,rr], [y,y+h,y+h,y], c="#242424", lw=1.2)
        tag = "t" if r["method"] == "Welch t-test" else "U"
        ax.text(j, y+h+span*0.025, f"{p_label(r['p_raw'])} ({tag})",
                ha="center", va="bottom", fontsize=9)


def draw_main_panel(ax, values: pd.DataFrame, effects: pd.DataFrame, factor: str,
                    levels: tuple, labels: tuple, ylabel: str, title: str) -> None:
    """Draw an equal-group-weight marginal main effect, with individual subject dots.

    Input: 21 x K participant marginal rows, K equal-weight means/SEMs,
    axis and K factor labels. No return value. Dot counts differ by group;
    the mean and SEM reflect equal group weights, matching the Type-III model.
    """
    import cmocean
    import seaborn as sns

    d = effects.set_index("level").loc[list(levels)]
    bottom, top = y_limits(values, d)
    span = max(top-bottom, 1e-6)
    ax.bar(range(len(levels)), d["mean"], yerr=d["sem"], width=0.62, capsize=4,
           color=cmocean.cm.curl(0.4), alpha=0.85, edgecolor="none", ecolor="#303030",
           error_kw={"elinewidth": 1.4, "capthick": 1.4}, zorder=1)
    ax.set(xlim=(-0.5, len(levels)-0.5),
           ylim=(bottom-0.04*span if bottom < 0 else 0, top+0.12*span),
           title=title, xlabel="", ylabel=ylabel)
    sns.swarmplot(data=values, x=factor, y="power", order=list(levels), color="black",
                  size=4.5, edgecolor="white", linewidth=0.5, warn_thresh=0, ax=ax, zorder=3)
    ax.set(xlabel="", ylabel=ylabel)
    ax.set_xticks(range(len(levels)), labels, fontsize=11)
    ax.tick_params(axis="y", labelsize=11)
    ax.grid(axis="y", alpha=0.13, zorder=0)
    sns.despine(ax=ax)


def plot_band(band: str, values: pd.DataFrame, desc: pd.DataFrame, tests: pd.DataFrame,
              anova: pd.DataFrame, main_desc: pd.DataFrame, output: Path) -> None:
    """Save four PNGs (main effects, group x condition, group x zone, cells).

    Inputs: one-band subset of participant values, group descriptives, tests,
    seven ANOVA effects and ten main-effect descriptives plus output directory.
    Figures show mean ± SEM, black nonoverlapping dots and raw comparison p.
    """
    import cmocean
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    import seaborn as sns

    sns.set_theme(style="white", context="talk", font_scale=0.85)
    ylabel = f"{band.capitalize()} power (µV²)" if POWER_SCALE == "linear" else f"log10({band} power / 1 µV²)"
    legend = [Patch(facecolor=cmocean.cm.curl(GROUPS[g][1]), alpha=0.85,
                    label=f"{GROUPS[g][0]} (n={GROUPS[g][2]})") for g in GROUP_ORDER]

    def effect_title(effect: str, title: str) -> str:
        r = anova.loc[anova["effect"] == effect].iloc[0]
        flag = " *" if r["assumptions_flag"] == "review" else ""
        return f"{title}\nANOVA {p_label(r['p_GG'])}{flag}"

    def scoped(scope: str) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
        return tuple(d.loc[d["scope"] == scope] for d in (values, desc, tests))

    # All three main effects in one figure. Group comparison p differs from
    # the ANOVA p when Welch or Mann-Whitney is selected.
    fig, ax = plt.subplots(1, 3, figsize=(15, 5.5), gridspec_kw={"width_ratios": [1, 1.4, 2.1]})
    v, d, t = scoped("overall")
    draw_group_panel(ax[0], v, d, t, "condition", (ALL,), ("Overall",), y_limits(v,d),
                     effect_title("group", "Group"), ylabel)
    for panel, factor, levels, labels in [
        (ax[1], "condition", CONDITIONS, CONDITIONS),
        (ax[2], "zone", ZONES, tuple(ZONE_LABELS[z] for z in ZONES)),
    ]:
        v, _, _ = scoped(factor)
        draw_main_panel(panel, v, main_desc.loc[main_desc["effect"] == factor], factor,
                        levels, labels, "", effect_title(factor, factor.capitalize()))
        if factor == "zone":
            panel.tick_params(axis="x", labelrotation=24)
    fig.suptitle(f"{band.capitalize()} — main effects", fontsize=18, weight="semibold")
    fig.legend(handles=legend, loc="lower center", bbox_to_anchor=(0.5, 0.065), ncol=2, fontsize=10)
    fig.text(0.5, 0.013, "Means ± SEM; condition/zone means weight both groups equally. "
             "* Review ANOVA assumptions. t: Welch; U: Mann–Whitney.", ha="center", fontsize=9)
    fig.tight_layout(rect=(0,0.14,1,0.91))
    fig.savefig(output/f"{band}_main_effects.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    # Marginal group comparisons: each condition (averaging zones) and
    # each zone (averaging conditions).
    for scope, effect, levels, labels, width in [
        ("condition", "group:condition", CONDITIONS, CONDITIONS, 8.2),
        ("zone", "group:zone", ZONES, tuple(ZONE_LABELS[z] for z in ZONES), 12),
    ]:
        v, d, t = scoped(scope)
        fig, ax = plt.subplots(figsize=(width, 6))
        draw_group_panel(ax, v, d, t, scope, levels, labels, y_limits(v,d),
                         effect_title(effect, f"{band.capitalize()} — group × {scope}"), ylabel)
        fig.legend(handles=legend, loc="lower center", bbox_to_anchor=(0.5, 0.06), ncol=2, fontsize=11)
        fig.text(0.5, 0.014, "Mean ± SEM; t: Welch; U: Mann–Whitney; raw p. "
                 "* Review ANOVA assumptions.", ha="center", fontsize=9)
        fig.tight_layout(rect=(0,0.14,1,1))
        fig.savefig(output/f"{band}_by_{scope}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

    # Regional condition-specific comparisons: common y-axis limits for all zones.
    v, d, t = scoped("condition_zone")
    limits = y_limits(v,d)
    fig, axes = plt.subplots(2, 3, figsize=(15.5, 9.5), sharey=True)
    for ax, zone in zip(axes.flat, ZONES):
        draw_group_panel(ax, v.loc[v["zone"] == zone], d.loc[d["zone"] == zone],
                         t.loc[t["zone"] == zone], "condition", CONDITIONS, CONDITIONS,
                         limits, ZONE_LABELS[zone], "")
    axes[0,0].set_ylabel(ylabel)
    axes[1,0].set_ylabel(ylabel)
    axes[1,2].axis("off")
    axes[1,2].legend(handles=legend, loc="upper left", frameon=False, fontsize=13)
    axes[1,2].text(0.05, 0.55, "Mean ± SEM\nDots: individual participants\n"
                   "t: Welch t-test\nU: Mann–Whitney U\nTwo-sided raw p values\n"
                   "* Review ANOVA assumptions", transform=axes[1,2].transAxes,
                   fontsize=11, va="top", linespacing=1.4)
    fig.suptitle(effect_title("group:condition:zone", f"{band.capitalize()} — group × condition × zone"),
                 fontsize=18, weight="semibold")
    fig.tight_layout(rect=(0,0,1,0.91))
    fig.savefig(output/f"{band}_by_condition_zone.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    """Run the two local mixed ANOVAs and 48 group contrasts; overwrite outputs."""
    # Reuse the validated cohort and apply this script's own scale setting.
    within.POWER_SCALE = POWER_SCALE
    data, exclusions = within.load_data(POWER_FILE, BEHAVIOR_FILE)
    anova, diagnostics = [], []
    for band in BANDS:
        cubes = {g: within.subject_cube(data.loc[(data["group"] == g) & (data["band"] == band)])
                 for g in GROUP_ORDER}
        a, d = mixed_anova(cubes, band)
        anova.extend(a)
        diagnostics.extend(d)
    anova, diagnostics = pd.DataFrame(anova), pd.DataFrame(diagnostics)
    values = aggregate_power(data)
    tests, desc = compare_groups(values)
    main_desc = main_effect_descriptives(desc)

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    for filename, frame in (("anova.csv", anova), ("assumptions.csv", diagnostics),
                            ("comparisons.csv", tests), ("descriptives.csv", desc),
                            ("main_effects_descriptives.csv", main_desc)):
        frame.insert(0, "scale", POWER_SCALE)
        frame.to_csv(OUTPUT_DIR/filename, index=False, encoding="utf-8-sig")
    exclusions.to_csv(OUTPUT_DIR/"exclusions.csv", index=False, encoding="utf-8-sig")
    for band in BANDS:
        plot_band(band, *(d.loc[d["band"] == band] for d in (values, desc, tests, anova, main_desc)),
                  FIGURES_DIR)
    provenance = {
        "scale": POWER_SCALE, "alpha_normality": ALPHA, "python": platform.python_version(),
        "packages": {name: version(name) for name in
                     ("numpy", "pandas", "scipy", "openpyxl", "matplotlib", "seaborn", "cmocean")},
        "inputs": {str(p): hashlib.sha256(p.read_bytes()).hexdigest()
                   for p in (POWER_FILE, BEHAVIOR_FILE, Path(__file__), Path(within.__file__))},
        "group_counts": data.groupby("group")["participant"].nunique().to_dict(),
        "model": "Type-III group x condition x zone mixed ANOVA, one per band",
        "anova_sphericity": "pooled Greenhouse-Geisser for all within effects",
        "comparisons": "48 planned Welch or Mann-Whitney U comparisons, two-sided raw p",
        "marginal_means": "equal weight of marginalized conditions, zones and (main effects) groups",
    }
    (OUTPUT_DIR/"environment.json").write_text(json.dumps(provenance, indent=2), encoding="utf-8")
    print(f"Scale: {POWER_SCALE}; participants: {provenance['group_counts']}")
    print(anova[["band", "effect", "F", "df1_GG", "df2_GG", "p_GG", "assumptions_flag"]].to_string(index=False))
    if (anova["assumptions_flag"] == "review").any():
        print("Review flagged ANOVA effects before interpreting them.")
    print(f"Analysis complete. Outputs: {OUTPUT_DIR}")


if __name__ == "__main__":
    main()
