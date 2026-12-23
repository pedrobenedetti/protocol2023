# Global EEG power and behavior correlations

## Workflow

This stage follows the total theta/alpha band-power extraction and mixed-model
analyses. It reuses the **linear** regional power table from
`../extract_theta_alpha_power.py` and the original behavioral workbook. It does
not read EEG recordings, recompute PSDs, fit mixed models or exclude additional
EEG observations. No periodic/aperiodic separation or baseline subtraction is
performed here.

### Local execution

Place `analyze_power_behavior_correlations.py` at:

`D:/Doctorado/protocol2023/analisisFinal/Scripts/eeg_power/Correlaciones/analyze_power_behavior_correlations.py`

Set `BASE_DIR` at the beginning if the project moves. All source and output
paths are derived from this root. The editable `POWER_SCALE` setting is
`"log10"` by default or `"linear"`. Run locally from VS Code or PowerShell:

```powershell
python "D:/Doctorado/protocol2023/analisisFinal/Scripts/eeg_power/Correlaciones/analyze_power_behavior_correlations.py"
```

The input files are:

- `Protocolo2023_conducta.xlsx`, sheet `Hoja1`: original 25 participant rows
  with subject, Grupo, REY, AUTs, FLU, FLX and ORIs. REY is read as stored
  (rounded); AUTs must equal FLU + FLX + ORIs. AUTo is not used.
- `Resultados/EEG/PotenciaBandas/power_subject_condition_zone.csv`:
  690 rows (23 participants × 3 conditions × 5 zones × 2 bands), as exported
  by the power extraction script. Each regional power is in µV², averaged
  linearly over 12 five-second epochs and all the channels of the region.

### Global power

Calculate the channel-weighted regional average, before transforming:

`P_global = (21*P_frontal + 43*P_central + 18*P_temporal_L
+ 18*P_temporal_R + 28*P_occipital) / 128`.

Because the five zones partition all 128 EEG channels and all have the same
epoch count, this is equivalent to averaging all 128 individual channel
band-power values with equal weight. It is not an unweighted average of the
five regional means or a sum of channel powers. Theta is 4–8 Hz, alpha 8–12 Hz.
Use `log10(P_global / 1 µV²)` by default; never average log-transformed regional
power. Keep the original linear global power alongside the analyzed value.
Only REY and AUT are exported in this stage.

### Cohorts and exclusions

Use the original full behavioral cohort to recalculate the agreed 1.5 × IQR
fences separately by behavioral outcome and experimental group (linear
quartiles). The expected results are REY: 02 and 15; AUTs: 11. A changed
workbook that produces different flags stops the script for review. The
exclusions are fixed across theta and alpha and across group/pooled views.

| Cohort | Behavioral exclusions | EEG exclusions | Novelty | Habituation | Total |
|---|---|---|---:|---:|---:|
| REY_EEG | 02, 15 | 12, 23 | 13 | 8 | 21 |
| AUTs_EEG | 02, 15, 11 | 12, 23 | 12 | 8 | 20 |
| REY_AUTs | 02, 15, 11 | None | 12 | 10 | 22 |

Participants 12 and 23 remain eligible for behavioral-only correlations.
No exclusions based on correlation magnitude, residuals or EEG power.
No new automatic outlier deletion is performed.

### Analysis plan

Each row below is tested in Novelty, Habituation and both groups pooled
(15 tests in total). Use one independent pair per participant.

| Pair ID | X | Y |
|---|---|---|
| rey_theta | Global theta power, REY condition | REY |
| rey_alpha | Global alpha power, REY condition | REY |
| auts_theta | Global theta power, AUT condition | AUTs |
| auts_alpha | Global alpha power, AUT condition | AUTs |
| rey_auts | REY | AUTs |

The pooled correlation is an unadjusted association across both groups and
may reflect between-group as well as within-group differences. It is not
a partial correlation or a test of differences in correlations. No tests
by region, at rest, or of change from rest are performed.

For every pair and scope, check marginal normality using Shapiro–Wilk on
x and y, and screen OLS residual normality using Shapiro–Wilk (approximate
because the residuals are estimated). If all three screens have p >= .05
(or the residuals are numerically zero with both margins passing), use
the two-sided Pearson correlation with its parametric p value. Otherwise
use the two-sided Spearman rank correlation, including average ranks for
ties. For Spearman, calculate a pairings-permutation p value by permuting
one rank vector: exact if n! <= 49,999, otherwise 49,999 Monte Carlo
permutations using seed 2023. Report the actual number of permutations.
The two-sided permutation p uses SciPy's doubled smaller-tail convention.
No multiple-testing adjustment.

Marginal normality screens do not establish bivariate normality, and have
limited power at these sample sizes. Inspect all scatter plots for
linearity, spread and influence before interpreting Pearson. The maximum
OLS Cook distance (screening threshold 4/n) and its participant ID flag
potentially influential observations for review, not exclusion. If visual
review establishes a violation, the user can explicitly select Spearman for
the affected test ID via `SPEARMAN_OVERRIDES`; record this decision. Spearman
describes monotonic association. The plotted least-squares line is
descriptive in both cases, not the fitted model for Spearman inference.
A nonsignificant correlation does not establish lack of association.

### Outputs

All files are written to `Resultados/EEG/Correlaciones` beneath the root.
A successful rerun replaces the same named files. No participant names or
raw EEG files are copied. No results are committed to GitHub.

| File | Dimensions and contents |
|---|---|
| global_power.csv | 92 rows × 8 columns: 23 EEG participants × 2 conditions × 2 bands, participant/group, channel count, linear and analyzed global power, scale |
| analysis_points.csv | 104 rows × 6 columns: unique participant pairs for five pair IDs (21 + 21 + 20 + 20 + 22); pair, cohort, participant, group, numeric x/y |
| correlations.csv | 15 rows × 16 columns: test/pair ID, cohort/scope, condition, band, outcome, power scale, n and group counts, method, coefficient, raw p and p method/permutation count |
| assumptions.csv | 15 rows × 21 columns: matching test metadata, marginal/residual Shapiro p, perfect-fit indicator, threshold, normality flag, override, selected method, maximum Cook distance and participant, threshold and review flag |
| outliers.csv | 3 rows × 6 columns: original direct flags and fences for REY/AUTs |
| exclusions.csv | 12 rows × 4 columns: cohort-specific exclusions, participant, group, reason |
| Figuras/*.png | 15 PNGs, one per test ID, at 300 dpi |
| run_info.json | Actual Python/package versions, settings, source paths and SHA-256 hashes of inputs, script and all outputs |

The figures use the approved `cmocean.cm.curl` palette (Novelty .27,
Habituation .92), a single point per participant, a descriptive OLS line,
coefficient, raw p and n. All points retain their group color, including
in pooled plots; positions are not jittered. The plot shows the p rounded
for readability; correlations.csv preserves its numerical precision. No
figure other than PNG is produced.

### Functions and interfaces

| Function | Input | Output |
|---|---|---|
| participant_id | Single ID or recording stem | Two-digit ID string |
| load_behavior | Workbook path | Validated 25 × 4 DataFrame |
| behavioral_outliers | 25 × 4 behavioral table | 3 × 6 direct outlier table |
| load_global_power | Power CSV path; 25 × 4 behavior table | 92 × 8 global table |
| cohort_exclusions | 25 × 4 behavior table; 3 × 6 flags | 12 × 4 exclusions table |
| pair_data | Behavior, global power, exclusions, pair spec | N × 6 table; N=21,20,22 depending on cohort |
| spearman_permutation | Two finite nonconstant N-vectors | rho, two-sided p, permutation method and count |
| correlate | N × 6 subset, pair spec, scope | One results dict and one diagnostics dict |
| plot_correlation | N × 6 subset, result dict, PNG path | PNG file (no return value) |
| sha256 | File path | SHA-256 hex string |
| main | Configured paths/settings | Local output files (no return value) |

### Dependencies and versions

Python 3.10+ and NumPy, pandas, SciPy (>=1.15 for the permutation RNG
interface), Matplotlib, seaborn, cmocean and openpyxl. The previously recorded
study environment, suitable as the reference configuration, is Python 3.10.7,
NumPy 2.2.6, pandas 2.2.2, SciPy 1.15.3, Matplotlib 3.10.3,
seaborn 0.13.2, cmocean 4.0.3 and openpyxl 3.1.5. Exact versions of every local
execution are recorded in run_info.json. No packages are automatically
installed or upgraded. Output tables and figures are intended for a separate
Spanish report.

## Verification

The script passed syntax compilation and a complete synthetic-data verification of weighted channel averages, both correlation methods, tie-aware permutation p-values, output dimensions, and all 15 PNG exports. The synthetic rendering used a substitute palette because cmocean was unavailable in the verification environment; the actual script requires and uses cmocean. No study data were analyzed during verification.
