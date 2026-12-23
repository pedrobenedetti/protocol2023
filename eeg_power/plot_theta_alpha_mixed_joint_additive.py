"""Plots for the joint additive theta and alpha mixed models (Protocol 2023).

COMPANION SCRIPT: analyze_theta_alpha_mixed_joint_additive.R. Run R first.
Reads observed participant margins and model-based contrasts, never refits.
Includes three main effects, marginal contrasts, descriptive profiles, fit
quality and diagnostics. See MIXED_JOINT_ADDITIVE.md for dimensions.
"""
from __future__ import annotations

import hashlib
import json
import platform
import warnings
from importlib.metadata import version
from itertools import combinations, product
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


# All paths derive from one project root; match the R script.
BASE_DIR = Path(r"D:\Doctorado\protocol2023\analisisFinal")
OUTPUT_DIR = BASE_DIR / "Resultados" / "EEG" / "PotenciaBandas" / "Estadistica_Mixto_Aditivo_Conjunto"
FIGURES_DIR = OUTPUT_DIR / "Figuras"
GROUPS = {"Novelty": (0.27, 13), "Habituation": (0.92, 8)}
BANDS = ("theta", "alpha")
CONDITIONS = ("Resting", "REY", "AUT")
ZONES = ("frontal", "central", "temporal_L", "temporal_R", "occipital")
ZONE_LABELS = ("Frontal", "Central", "Left temp.", "Right temp.", "Occipital")
LEVELS = {"group": tuple(GROUPS), "condition": CONDITIONS, "zone": ZONES}
INFER_SCOPES = ("group", "condition", "zone")
SCOPES = (*INFER_SCOPES, "group:condition", "group:zone")
# Approved cmocean curl positions, ordered as CONDITIONS / ZONES above.
CONDITION_COLORS = {"Novelty": (.27, .18, .08), "Habituation": (.65, .79, .92)}
ZONE_COLORS = {"Novelty": (.17, .22, .27, .32, .37), "Habituation": (.98, .95, .92, .88, .84)}
MODEL_ROWS = {"models": 1, "model_fit_ml": 1, "fixed_effects": 8,
              "effects": 3, "emmeans": 10, "comparisons": 14,
              "diagnostics": 1, "residuals": 315, "random_intercepts": 21, "zone_variances": 5}
OTHER_ROWS = {"participant_marginals": 714, "descriptives": 52, "exclusions": 4,
              "versions": 4, "run_info": 10, "sensitivity_status": 2}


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


def model_rows(table: pd.DataFrame, band: str, variant: str = "primary") -> pd.DataFrame:
    """Select a model-specific band/variant subset."""
    return table.loc[table["band"].eq(band) & table["variant"].eq(variant)].copy()


def scope_rows(table: pd.DataFrame, band: str, scope: str) -> pd.DataFrame:
    """Select a band and scope from an observed or inferential table."""
    return table.loc[table["band"].eq(band) & table["scope"].eq(scope)].copy()


def cells(factors: list[str]) -> list[dict[str, str]]:
    """Cartesian product of factor settings, or one empty setting."""
    return [dict(zip(factors, v)) for v in product(*(LEVELS[f] for f in factors))]


def select(table: pd.DataFrame, settings: dict[str, str]) -> pd.DataFrame:
    """Filter a table by exactly the specified factor labels."""
    return table.loc[np.logical_and.reduce([table[f].eq(v) for f, v in settings.items()])].copy() if settings else table.copy()


def load_exports(output: Path) -> tuple[dict[str, pd.DataFrame], str, str]:
    """Validate manifest, model cardinalities, p values and observed means/SEMs."""
    path = output / "manifest.csv"
    if not path.is_file():
        raise FileNotFoundError("Run analyze_theta_alpha_mixed_joint_additive.R first.")
    manifest_hash = digest(path)
    manifest = pd.read_csv(path, dtype=str)
    all_rows = MODEL_ROWS | OTHER_ROWS
    required = {f"{name}.csv" for name in all_rows} | {"session_info.txt"}
    if (set(manifest.columns) != {"filename", "md5"} or manifest.filename.duplicated().any()
            or set(manifest.filename) != required):
        raise ValueError("Unexpected R manifest; rerun R.")
    for row in manifest.itertuples(index=False):
        f = output / row.filename
        if not f.is_file() or digest(f) != row.md5:
            raise ValueError(f"Missing or changed R export: {row.filename}")
    t = {name: pd.read_csv(output / f"{name}.csv", dtype={"participant": str}) for name in all_rows}
    scale = t["run_info"].set_index("key").loc["scale", "value"]
    if scale not in ("linear", "log10"):
        raise ValueError("Invalid scale.")
    for k, n in OTHER_ROWS.items():
        if len(t[k]) != n:
            raise ValueError(f"Unexpected {k} dimensions.")
    status = t["sensitivity_status"]
    if set(status.band) != set(BANDS) or not status.status.isin(["completed", "failed", "disabled"]).all():
        raise ValueError("Invalid sensitivity status.")
    keys = {(b, "primary") for b in BANDS} | {(r.band, "sensitivity") for r in status.itertuples() if r.status == "completed"}
    for k, n in MODEL_ROWS.items():
        if t[k].groupby(["band", "variant"]).size().to_dict() != {key: n for key in keys}:
            raise ValueError(f"Unexpected {k} dimensions.")
    for k, frame in t.items():
        if "scale" in frame and not frame.scale.eq(scale).all():
            raise ValueError(f"Scale mismatch: {k}")
    for k in ("effects", "comparisons", "fixed_effects"):
        if not t[k].p_raw.between(0, 1).all():
            raise ValueError(f"Invalid p value: {k}")
    for band, variant in keys:
        tt = model_rows(t["comparisons"], band, variant)
        if set(model_rows(t["effects"], band, variant).effect) != set(INFER_SCOPES):
            raise ValueError("Unexpected additive effects.")
        for factor in INFER_SCOPES:
            expected = set(combinations(LEVELS[factor], 2))
            subset = tt.loc[tt.scope.eq(factor) & tt.target.eq(factor)]
            actual = list(subset[["level_A", "level_B"]].itertuples(index=False, name=None))
            if len(actual) != len(expected) or set(actual) != expected:
                raise ValueError(f"Incomplete marginal contrasts: {band}/{variant}/{factor}")
            if not subset[list(LEVELS)].eq("All").all().all():
                raise ValueError("Unexpected context-specific tests in an additive model.")
    for band in BANDS:
        for scope in SCOPES:
            factors = scope.split(":")
            v = scope_rows(t["participant_marginals"], band, scope)
            d = scope_rows(t["descriptives"], band, scope).set_index(list(LEVELS))
            expected = {tuple(s.get(f, "All") for f in LEVELS): GROUPS[s["group"]][1] if "group" in s else 21 for s in cells(factors)}
            if v.duplicated(["participant", *LEVELS]).any() or d.index.duplicated().any() or not np.isfinite(v.power).all():
                raise ValueError(f"Duplicate or nonfinite margins: {band}/{scope}")
            obs = v.groupby(list(LEVELS)).power.agg(n="size", mean="mean", sem="sem")
            if obs.n.to_dict() != expected or d.n.to_dict() != expected or not np.allclose(obs, d.loc[obs.index, ["n", "mean", "sem"]], rtol=1e-9, atol=1e-10):
                raise ValueError(f"Margins inconsistent: {band}/{scope}")
    if digest(path) != manifest_hash:
        raise ValueError("R manifest changed during reading.")
    return t, scale, manifest_hash


def label(factor: str, value: str) -> str:
    """Return a display label for one canonical factor level."""
    if factor == "zone" and value in ZONES:
        return ZONE_LABELS[ZONES.index(value)]
    return value


def color(group: str, factor: str, value: str) -> tuple:
    """Approved group, group-condition or group-zone color (pooled: .40)."""
    if group not in GROUPS:
        return cmocean.cm.curl(.40)
    pos = (CONDITION_COLORS[group][CONDITIONS.index(value)] if factor == "condition" else
           ZONE_COLORS[group][ZONES.index(value)] if factor == "zone" else GROUPS[group][0])
    return cmocean.cm.curl(float(pos))


def p_label(p: float, prefix: bool = True) -> str:
    """Readable raw p value, optionally without the p prefix for a matrix."""
    return (("p < " if prefix else "< ") + "0.001") if p < .001 else (f"p = {p:.3f}" if prefix else f"{p:.3f}")


def effect_title(t: dict, band: str, scope: str) -> str:
    """Format the additive-model joint test for this marginal scope."""
    p = model_rows(t["effects"], band).set_index("effect").loc[scope, "p_raw"]
    return f"{' × '.join(f.capitalize() for f in scope.split(':'))}: {p_label(p)} (joint Wald F)"


def ylabel(band: str, scale: str) -> str:
    """Power axis label for the original or log10 scale."""
    return f"{band.capitalize()} power (µV²)" if scale == "linear" else f"log10({band} power / 1 µV²)"


def bar_panel(ax, vals: pd.DataFrame, desc: pd.DataFrame, slots: list[dict],
              colors: list[tuple], low: float, high: float, brackets: list[tuple], xlabels: list[str],
              xticks: list[float] | None = None, positions: list[float] | None = None) -> None:
    """Draw N observed participant values in K bars, and selected model brackets.

    slots are disjoint selections from one marginal data table. Brackets are
    (slot-left, slot-right, raw p, vertical index); y values never receive jitter.
    Optional positions specify true numeric bar centers, allowing tighter pairs.
    """
    positions = list(range(len(slots))) if positions is None else positions
    ds, points = [], []
    for i, setting in enumerate(slots):
        row = select(desc, setting)
        if len(row) != 1:
            raise ValueError(f"Expected one descriptive row: {setting}")
        ds.append(row.iloc[0]); points.append(select(vals, setting).assign(slot=positions[i]))
    d = pd.DataFrame(ds)
    pts = pd.concat(points, ignore_index=True)
    span = max(high - low, 1e-8)
    roof = high + span * (.26 if not brackets else .22 + .15 * max(b[3] for b in brackets))
    ax.bar(positions, d["mean"], yerr=d["sem"], color=colors, width=.70,
           edgecolor="none", capsize=3, ecolor="#303030", error_kw={"elinewidth":1.1}, zorder=1)
    ax.set(xlim=(positions[0]-.55, positions[-1]+.55), ylim=(low-.05*span if low < 0 else 0, roof))
    ax.grid(axis="y", alpha=.13, zorder=0)
    for a, b, p, i in brackets:
        a, b = positions[a], positions[b]
        y, h = high + span*(.06+.15*i), span*.025
        ax.plot([a,a,b,b],[y,y+h,y+h,y], color="#242424", lw=1.1)
        ax.text((a+b)/2,y+h+span*.009,p_label(p),ha="center",va="bottom",fontsize=9)
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*points cannot be placed.*")
        sns.swarmplot(data=pts,x="slot",y="power",native_scale=True,
                      color="black",edgecolor="white",linewidth=.45,size=3.8,ax=ax,zorder=3,warn_thresh=0)
    ax.set_xticks(xticks if xticks is not None else positions, xlabels, fontsize=9)
    ax.set_xlabel(""); sns.despine(ax=ax)


def plot_marginal(t: dict, band: str, factor: str, scale: str, path: Path) -> None:
    """Draw one of three main effects with observed means ± SEM and model p."""
    v = scope_rows(t["participant_marginals"], band, factor)
    d = scope_rows(t["descriptives"], band, factor)
    tests = scope_rows(model_rows(t["comparisons"], band), band, factor)
    low = min(0., v.power.min(), (d["mean"]-d["sem"]).min())
    high = max(0., v.power.max(), (d["mean"]+d["sem"]).max())
    slots = [{factor: val} for val in LEVELS[factor]]
    colors = [color(val if factor == "group" else "All", factor, val) for val in LEVELS[factor]]
    labs = [label(factor, val) + (f"\nn={GROUPS[val][1]}" if factor == "group" else "\nn=21") for val in LEVELS[factor]]
    brackets = []
    if factor != "zone":
        pairs = sorted(combinations(range(len(slots)), 2), key=lambda ab: ab[1]-ab[0])
        for i, (a, b) in enumerate(pairs):
            p = select(tests, {"level_A": LEVELS[factor][a], "level_B": LEVELS[factor][b]}).p_raw.iloc[0]
            brackets.append((a, b, float(p), i))
    fig, ax = plt.subplots(figsize=(max(6.2, len(slots)*1.6), 5.9))
    fig.suptitle(f"{band.capitalize()} power — {factor.capitalize()} main effect\n{effect_title(t, band, factor)}",
                 fontsize=15, weight="semibold")
    bar_panel(ax, v, d, slots, colors, low, high, brackets, labs)
    ax.set_ylabel(ylabel(band, scale), fontsize=11)
    note = "Observed mean ± SEM; black dots: individual participants.\nRaw p from the primary additive REML model."
    if factor != "group":
        note += "\nPooled bars weight participants equally; model EMMs weight groups equally."
    if factor == "zone":
        note += "\nAll ten zone-pair p values are in the companion matrix PNG."
    if model_rows(t["diagnostics"], band).assumptions_flag.iloc[0] == "review":
        note += "\nReview primary model diagnostics."
    fig.text(.5, .012, note, ha="center", fontsize=9)
    fig.tight_layout(rect=(0, .16, 1, .89))
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*points cannot be placed.*")
        fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_group_profile(t: dict, band: str, factor: str, scale: str, path: Path) -> None:
    """One descriptive group-by-condition/zone figure; no interaction tests."""
    scope = f"group:{factor}"
    v = scope_rows(t["participant_marginals"], band, scope)
    d = scope_rows(t["descriptives"], band, scope)
    low = min(0., v.power.min(), (d["mean"]-d["sem"]).min())
    high = max(0., v.power.max(), (d["mean"]+d["sem"]).max())
    slots = [{factor: val, "group": g} for val in LEVELS[factor] for g in GROUPS]
    colors = [color(s["group"], factor, s[factor]) for s in slots]
    # Within-pair center distance .82; between-pair center distance 1.43.
    positions = [2.25*i+offset for i in range(len(LEVELS[factor])) for offset in (0., .82)]
    centers = [2.25*i+.41 for i in range(len(LEVELS[factor]))]
    fig, ax = plt.subplots(figsize=(12.2 if factor=="zone" else 9.0, 5.9))
    fig.suptitle(f"{band.capitalize()} power — descriptive {factor} profiles by group\n"
                 f"{effect_title(t, band, 'group')} | {effect_title(t, band, factor)}",
                 fontsize=13, weight="semibold")
    bar_panel(ax, v, d, slots, colors, low, high, [], [label(factor, x) for x in LEVELS[factor]],
              centers, positions)
    ax.set_ylabel(ylabel(band, scale), fontsize=11)
    note = ("Observed mean ± SEM; black dots: individual participants.\n"
            "Each pair: Novelty (left, n=13), Habituation (right, n=8).\n"
            "The p values in the title are additive main effects; no interaction or local group tests.")
    if model_rows(t["diagnostics"], band).assumptions_flag.iloc[0] == "review":
        note += "\nReview primary model diagnostics."
    fig.text(.5, .012, note, ha="center", fontsize=9)
    fig.tight_layout(rect=(0,.15,1,.90))
    with warnings.catch_warnings():
        warnings.filterwarnings("error", message=".*points cannot be placed.*")
        fig.savefig(path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def plot_zone_matrix(t: dict, band: str, scope: str, path: Path) -> None:
    """Draw the ten marginal zone-pair raw p values in one matrix."""
    factors = scope.split(":")
    settings = cells([f for f in factors if f != "zone"])
    tests = scope_rows(model_rows(t["comparisons"],band),band,scope)
    tests = tests.loc[tests.target.eq("zone")]
    ncols=min(2,len(settings)); nrows=(len(settings)+ncols-1)//ncols
    fig, axes=plt.subplots(nrows,ncols,figsize=(7*ncols,4*nrows+0.7),squeeze=False)
    fig.suptitle(f"{band.capitalize()} — zone pairwise comparisons\n{effect_title(t,band,scope)}",fontsize=15,weight="semibold")
    for ax,setting in zip(axes.flat,settings):
        ax.set_axis_off(); ax.set_title(" | ".join(label(f,v) for f,v in setting.items()) or "Marginal zones",fontsize=12)
        matrix=[["—" if i==j else "" for j in range(5)] for i in range(5)]
        for a,b in combinations(range(5),2):
            p=select(tests,dict(setting,level_A=ZONES[a],level_B=ZONES[b])).p_raw.iloc[0]
            matrix[b][a]=p_label(float(p),False)
        tab=ax.table(cellText=matrix,rowLabels=ZONE_LABELS,colLabels=ZONE_LABELS,cellLoc="center",bbox=(.18,.04,.80,.82))
        tab.auto_set_font_size(False); tab.set_fontsize(9)
        for (i,j),cell in tab.get_celld().items():
            cell.set_edgecolor("#dddddd"); cell.set_facecolor("#efefef" if i==0 or j==-1 else "white")
    for ax in list(axes.flat)[len(settings):]: ax.set_axis_off()
    fig.text(.5,.01,"Unadjusted two-sided EMM contrast p values from the primary model.",ha="center",fontsize=9)
    fig.tight_layout(rect=(0,.035,1,.9)); fig.savefig(path,dpi=300,bbox_inches="tight"); plt.close(fig)


def plot_fit(t: dict, band: str, path: Path) -> None:
    """Compare the two M1 covariance variants by ML fit statistics."""
    d = t["model_fit_ml"].loc[t["model_fit_ml"].band.eq(band)].set_index("variant")
    fig, axes = plt.subplots(2, 2, figsize=(9, 7))
    variants = [v for v in ("primary", "sensitivity") if v in d.index]
    for ax, col in zip(axes.flat, ["AIC", "BIC", "R2_marginal", "R2_conditional"]):
        for i, variant in enumerate(variants):
            value = float(d.loc[variant, col])
            ax.scatter(i, value, color=cmocean.cm.curl(.17 if variant=="primary" else .79), s=80)
            ax.annotate(f"{value:.3f}" if col.startswith("R2") else f"{value:.2f}",
                        (i,value), xytext=(0,9), textcoords="offset points", ha="center", fontsize=10)
        ax.set_xticks(range(len(variants)), [v.capitalize() for v in variants])
        ax.set(xlim=(-.5, len(variants)-.5), title=col.replace("_"," "))
        if col.startswith("R2"):
            ax.set_ylim(0,1.08)
        else:
            ax.margins(y=.22)
        ax.grid(axis="y", alpha=.15)
        sns.despine(ax=ax)
    fig.suptitle(f"{band.capitalize()} — additive model covariance comparison (ML)", fontsize=15, weight="semibold")
    fig.text(.5,.015,"Lower AIC/BIC indicates better penalized fit; R² is descriptive.",ha="center",fontsize=9)
    fig.tight_layout(rect=(0,.055,1,.91))
    fig.savefig(path,dpi=300,bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    """Validate R tables; write 14 result/fit PNGs plus two to four diagnostics."""
    t,scale,manifest_hash=load_exports(OUTPUT_DIR)
    sns.set_theme(style="white",context="talk",font_scale=.85)
    FIGURES_DIR.mkdir(parents=True,exist_ok=True)
    with TemporaryDirectory(prefix="plot-stage-",dir=FIGURES_DIR) as stage_name:
        stage=Path(stage_name)
        for band in BANDS:
            for factor in INFER_SCOPES:
                plot_marginal(t, band, factor, scale, stage/f"{band}_{factor}_main.png")
            plot_zone_matrix(t, band, "zone", stage/f"{band}_zone_p.png")
            for factor in ("condition", "zone"):
                plot_group_profile(t, band, factor, scale, stage/f"{band}_group_{factor}_descriptive.png")
            plot_fit(t,band,stage/f"{band}_model_fit.png")
        for r in t["models"].itertuples():
            plot_diagnostics(t,r.band,r.variant,stage/f"{r.band}_{r.variant}_diagnostics.png")
        figures=sorted(stage.glob("*.png"))
        if len(figures)!=14+len(t["models"]): raise RuntimeError(f"Unexpected PNG count: {len(figures)}")
        if digest(OUTPUT_DIR/"manifest.csv")!=manifest_hash: raise ValueError("R results changed while plotting.")
        info={"scale":scale,"python":platform.python_version(),"packages":{p:version(p) for p in ("numpy","pandas","scipy","matplotlib","seaborn","cmocean")},
              "r_manifest_md5":manifest_hash,"plot_script_md5":digest(Path(__file__)),"figures_md5":{p.name:digest(p) for p in figures}}
        current={p.name for p in figures}
        for f in figures: f.replace(FIGURES_DIR/f.name)
        for band in BANDS:
            name=f"{band}_sensitivity_diagnostics.png"
            if name not in current: (FIGURES_DIR/name).unlink(missing_ok=True)
        path=stage/"plot_environment.json"; path.write_text(json.dumps(info,indent=2),encoding="utf-8"); path.replace(OUTPUT_DIR/"plot_environment.json")
    print(f"Saved {len(current)} PNGs in {FIGURES_DIR}")
    if t["diagnostics"].assumptions_flag.eq("review").any(): warnings.warn("Review flagged model diagnostics.")
    if t["sensitivity_status"].status.ne("completed").any(): warnings.warn("Sensitivity not fully completed; see sensitivity_status.csv.")


if __name__ == "__main__":
    main()
