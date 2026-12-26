# GMT-scaled ΔVmax synthesis (Milton, k = 5)

`scripts/meta_analysis_gmt_scaled.py` combines one per-degree estimate per method into two summaries, at LMI and at landfall separately (units: m/s per °C):

- **Equal weighting (main text):** ŷ_EW, the mean of the five y_m, with a t₄ interval from their spread and P(μ_synthesis > 0).
- **Modified Knapp–Hartung (supplement sensitivity):** ŷ_KH, inverse-variance weighted with a DerSimonian–Laird τ̂², on the same t₄ reference.

No other summary is computed. Conventions shared with the rest of the paper are in `docs/CONVENTIONS.md`.

## Reproduce

```bash
python scripts/meta_analysis_gmt_scaled.py            # → data/outputs/synthesis/meta_analysis/, figures/meta_analysis/
```

Arguments: `--in-csv` (default `data/outputs/synthesis/authoritative_records.csv`), `--out-data-dir`, `--out-fig-dir`.

## Inputs

- **Table:** `data/outputs/synthesis/authoritative_records.csv` (the canonical event definitions).
- **Methods:** `PRIMARY_METHODS` in `scripts/method_metadata.py`, ordered most → least conditioned: `WRF`, `CSI: TCs`, `IRIS`, `Track-based analog`, `SLP-based analog`. The `method` column holds these names.
- **Per-degree values:** y_m = mean / ΔGMT_m and s_m = σ_m / ΔGMT_m, with ΔGMT_m = `gmt_change_c` (rounded to 0.1 °C, treated as exact).
- **Track-based analog:** one record, the moment-matched Normal of the equal-weight CHAZ + MIT-Open mixture, μ_TB = mean(μ_c) and σ_TB² = mean(σ_c²) + mean((μ_c − μ_TB)²). It is stored per °C (`gmt_change_c` = 1.0) in `data/intermediate/track_based/track_based_record.json`, written by `scripts/analog_records.py`.
- **Landfall:** WRF samples every member at 00Z 10 Oct, as CSI: TCs and IRIS do, and the track-based analog's analogs are centered on the 00Z 10 Oct position; the SLP-based analog uses the 10 Oct daily mean.

## Notation (matches the manuscript supplement)

Every symbol below has this meaning in the code, the output columns, the figures and the docs. The same table is the paper supplement's Table S3. Descriptive columns that encode no symbol (`lmi_mean_ms`, `gmt_change_c`, `dv_mean_ms_per_c`) keep their names.

**Conventions.** μ is reserved for the estimand. Every computed pooled value is a hatted y with a subscript naming the estimator, and its standard error is the matching ŝ. The output columns keep their names: `mu_synthesis_hat` and `se` hold ŷ_EW, ŝ_EW in the `Equal_weight_t` rows and ŷ_KH, ŝ_KH in the `DL_HKSJ_mod` rows. Bare ŷ, ŝ may stand for "the synthesis estimate" in prose and figures when the estimator is clear.

| Symbol | Meaning | Code / column |
|---|---|---|
| m, k | method index; number of methods (5) | `k` |
| ΔGMT_m | attributable warming of method m (°C, exact) | `gmt_change_c` (authoritative table), `delta_gmt_by_method` (`scaling_assumptions.json`) |
| σ_m | method m's absolute 1σ (m/s) | `lmi_sigma_ms`, `landfall_sigma_ms` |
| y_m | per-degree estimate, ΔV_max,m / ΔGMT_m | `y_m`, code `y` |
| s_m | per-degree uncertainty, σ_m / ΔGMT_m | `s_m`, code `s` (`s2` = s_m²) |
| μ_synthesis | **the estimand**: cross-method mean, which both syntheses estimate | — |
| θ_m | method-specific target: the value method m would return without sampling error (modified-KH model only) | (not stored) |
| ŷ_EW | equal-weighting estimate, (1/k) Σ y_m | `mu_synthesis_hat` (`Equal_weight_t`); code `mu` in `equal_weight()` |
| s_y | sample SD of the y_m, k − 1 denominator | (not stored) |
| ŝ_EW | standard error of ŷ_EW, s_y/√k | `se` (`Equal_weight_t`) |
| w_m | inverse-variance weights 1/s_m², used only for ȳ_w, Q and τ̂² | code `w` |
| ȳ_w | 1/s_m²-weighted mean, Σ w_m y_m / Σ w_m; the center of Q, not reported | code `mu_fe` |
| Q | Cochran's Q, Σ w_m (y_m − ȳ_w)²; ~ χ²_{k−1} if τ = 0; used to estimate τ̂² | `Q` (`DL_HKSJ_mod`) |
| τ, τ̂² | between-method SD; its DerSimonian–Laird variance estimate | `tau2` (`DL_HKSJ_mod`) |
| w*_m | random-effects weights 1/(s_m² + τ̂²) | code `w_star`; `w_star_mod_kh` in `inputs_*.csv` (normalized); `w_equal` = 1/k |
| ŷ_KH | modified-KH estimate, Σ w*_m y_m / Σ w*_m | `mu_synthesis_hat` (`DL_HKSJ_mod`) |
| q, q* | Knapp–Hartung scatter ratio, Σ w*_m (y_m − ŷ_KH)²/(k − 1); q* = max(1, q). Equals Q/(k − 1) only when τ̂² = 0 | `q`, `q_star` |
| ŝ_KH | standard error of ŷ_KH, √(q*/Σ w*_m) | `se` (`DL_HKSJ_mod`) |
| t_{k−1} | Student's t distribution with k − 1 = 4 degrees of freedom; t₄,₀.₉₇₅ = 2.776 | `reference` |
| P(μ_synthesis > 0) | sign confidence, F_t₄(ŷ_EW/ŝ_EW) or F_t₄(ŷ_KH/ŝ_KH), under independent method errors | `p_positive` |
| μ_c, σ_c; μ_TB, σ_TB | track-based catalog c (CHAZ, MIT-Open) per-degree mean and SD; their moment-matched combination | `y_m`, `s_m` of the `Track-based analog` row |

θ is never used for the pooled value: θ_m is the per-method target.

## Equal-weight synthesis (main text)

**Model.** y_m ~ N(μ_synthesis, σ²), independent, with σ² unknown. In random-effects terms σ² = τ² + mean(s_m²), so the methods' own noise is inside the scatter even though no s_m enters a formula.

```math
\hat y_{EW}=\frac1k\sum_m y_m,\qquad s_y^2=\frac{1}{k-1}\sum_m (y_m-\hat y_{EW})^2,\qquad \hat s_{EW}=\frac{s_y}{\sqrt k}
```

- **Why t₄.** (ŷ_EW − μ_synthesis)/ŝ_EW is a Student's t pivot with k − 1 = 4 degrees of freedom: a standard Normal divided by √(χ²₄/4), independent by Cochran's theorem. Its 97.5th percentile is 2.776, against 1.96 for a Normal; the extra width pays for estimating σ from five values.
- **95 % interval:** ŷ_EW ± t₄,₀.₉₇₅ ŝ_EW. The 68 % interval (`lo68`/`hi68`) uses t₄,₀.₈₄ = 1.134.
- **Sign confidence:** P(μ_synthesis > 0) = F_t₄(ŷ_EW/ŝ_EW), where F_t₄ is the t₄ CDF; for ν = 4, F(x) = ½ + x(x² + 6)/[4(x² + 4)^{3/2}]. It equals one minus the one-sided p-value for μ_synthesis ≤ 0, and the posterior P(μ > 0) under p(μ, σ) ∝ 1/σ, where μ | y = ŷ_EW + ŝ_EW·T, T ~ t₄. The damage synthesis samples exactly this distribution (`synthesis_damage_1p3c.csv`). The two-sided 95 % interval excludes zero only when P > 0.975.
- **Why the s_m are not used.** They are not one construct across methods (next section but one), so they neither set weights nor add a variance term. The observed scatter is not smaller than the stated s_m imply: ŝ_EW = 1.34 (LMI) and 0.90 (landfall) against √(mean(s_m²)/k) = 0.86 and 0.64.

**Assumptions and their direction.**

- **Independence.** With a common positive error correlation ρ, Var(ŷ_EW) = (σ²/k)[1 + (k − 1)ρ] while E[s_y²] = σ²(1 − ρ), so ŝ_EW understates the true SE by √{[1 + (k − 1)ρ]/(1 − ρ)} (1.75 at ρ = 0.3). The methods share ERA5, IBTrACS and potential-intensity theory, so **every `p_positive` is an upper bound on sign confidence**, and the true interval is wider.
- **Normality** cannot be checked at k = 5; one outlying method (the track-based analog at LMI) weighs heavily.
- **Unequal s_m** make s_y² only approximately a scaled χ²₄, so t₄ is approximate; ŝ_EW² stays unbiased for Var(ŷ_EW).

## Modified Knapp–Hartung (supplement sensitivity)

The chain is w_m → ȳ_w → Q → τ̂² → w*_m → ŷ_KH, q, ŝ_KH:

```math
\hat\tau^2=\max\!\left(0,\ \frac{Q-(k-1)}{\sum w_m-\sum w_m^2/\sum w_m}\right),\qquad \hat y_{KH}=\frac{\sum_m w^*_m y_m}{\sum_m w^*_m},\qquad \hat s_{KH}=\sqrt{\frac{q^*}{\sum_m w^*_m}}
```

The 95 % interval is ŷ_KH ± t₄,₀.₉₇₅ ŝ_KH, and P(μ_synthesis > 0) = F_t₄(ŷ_KH/ŝ_KH). The model is y_m = θ_m + e_m with θ_m ~ N(μ_synthesis, τ²) and e_m ~ N(0, s_m²). The floor q* ≥ 1 keeps ŝ_KH from falling below its model value when the methods agree more closely than their s_m imply (Knapp & Hartung 2003; Röver, Knapp & Friede 2015; Jackson et al. 2017). The t₄ reference is approximate here, because τ̂² is estimated. DL leaves little excess scatter once τ̂² is in the weights, so q comes out near 1; it is just above 1 at both timestamps (1.00005 and 1.076), so the floor binds at neither. The truncation is from Knapp & Hartung (2003); Röver et al. (2015) name the result modified Knapp–Hartung. At k = 5, q < 1 happens by chance with probability about 0.6, and an untruncated interval can then be narrower than the DL z-interval (Wiksten et al. 2016).

With s_m treated as known, the DL τ̂² is unbiased in the mean (before the floor), but its distribution is right-skewed: it falls below the true τ² more often than above it and is often exactly 0. Describe it that way, not as biased low.

Its estimator id in the outputs is `DL_HKSJ_mod`; the figures notebook labels it `ModKH_t`.

## Current values

Values are m/s per °C, with 95 % intervals.

| | ŷ_EW [95 %] | ŝ_EW | P(>0) | ŷ_KH [95 %] | ŝ_KH | P(>0) | Q (p) | τ̂² | q → q* |
|---|---|---|---|---|---|---|---|---|---|
| LMI | 2.12 [−1.61, 5.85] | 1.34 | 0.905 | 2.44 [−0.93, 5.81] | 1.21 | 0.943 | 18.92 (< 0.001) | 5.23 | 1.00005 (not floored) |
| Landfall | 2.33 [−0.18, 4.83] | 0.90 | 0.969 | 1.81 [0.10, 3.52] | 0.62 | 0.979 | 7.91 (0.09) | 0.79 | 1.08 (not floored) |

**The equal-weight headline excludes zero at neither timestamp; the modified-KH landfall interval excludes it narrowly** (lower bound 0.10). Heterogeneity is detectable at LMI, where Q is 4.7× its expectation of 4.

| Method | LMI y_m ± s_m | LMI w*_m | Landfall y_m ± s_m | Landfall w*_m |
|---|---|---|---|---|
| WRF | 5.38 ± 1.46 | 20 % | 5.66 ± 2.30 | 6 % |
| CSI: TCs | 3.46 ± 1.61 | 19 % | 1.86 ± 0.94 | 21 % |
| IRIS | 3.69 ± 0.84 | 25 % | 2.59 ± 0.65 | 29 % |
| Track-based analog | −1.99 ± 2.89 | 11 % | 0.77 ± 1.39 | 13 % |
| SLP-based analog | 0.06 ± 0.74 | 26 % | 0.76 ± 0.58 | 31 % |

Equal weighting gives each method 20 %. The track-based components per °C are CHAZ −3.90 ± 2.86 and MIT-Open −0.09 ± 1.12 at LMI, and 0.19 ± 1.52 and 1.35 ± 0.93 at landfall.

## σ is not the same construct across methods

This is why the headline ignores the s_m, and why the modified-KH weights should not be read as precision.

- **WRF:** the sampling SE of an unpaired difference of two 10-member ensemble means. It carries no configuration, nudging-target or landfall-timing uncertainty.
- **CSI: TCs:** Monte Carlo over parameter uncertainty (sensitivity α, ΔSST, decay fraction), so it includes a parametric term. The ΔSST σ is that of the attribution system's equal-weight mean of its two ΔSST estimates, with independent errors: the regression slope's standard error times ΔGMT (1.3 °C) for the observational estimate, and the CMIP6 inter-model spread for the model estimate (`metadata.dSST_mod_sigma` in the config). The tropical-mean ΔSST of the damping term carries no σ.
- **IRIS:** IRIS's own uncertainty as delivered: half the Δ spread of the ±1σ PI-trend event sets (`data/inputs/iris/iris_events_*_pi_{plus,minus}1sigma.csv`; asymmetric sides in `data/outputs/iris/milton_iris_inputs_summary.json`, `sigma_components_ms`). No other terms are added. The observed-intensity sensitivity (±10 kt) is stored but not in σ. It excludes IRIS's structural assumptions.
- **Track-based analog:** the moment-matched spread of the CHAZ + MIT-Open mixture, so it includes the between-catalog spread.
- **SLP-based analog:** the s.d. of the standard ClimaMeter resampling of the 60 pooled analog days, computed on current ERA5. It covers analog sampling only, not the choice of domain, event day, periods or number of analogs, and a two-sample permutation test gives spreads about √2 wider (LMI 0.61, landfall 0.50 m/s absolute). It is a lower bound, yet it earns the largest modified-KH weight (27 % LMI, 33 % landfall).

## Estimand and interpretation

- **μ_synthesis** is the mean per-degree attributable change across a population of attribution methods for which the five are treated as exchangeable representatives. It is **not** the true attributable change. It inherits any bias the methods share, and the methods target differently conditioned questions (storyline, conditional-probabilistic, analog).
- **It is not the average of these five targets** (θ̄ = Σθ_m/5, a fixed-effect target, whose SE would be ≈ 0.86 at LMI and 0.64 at landfall). ŝ_EW includes the between-method spread, so the interval is for the population mean.
- **Knutti et al. (2010):** the methods are an ensemble of opportunity, not a designed sample. Agreement need not mean correctness, and the spread is not a calibrated uncertainty. ŝ_EW = s_y/√k takes the "truth-centered" reading, in which uncertainty shrinks with k. Under the "indistinguishable" reading (Annan & Hargreaves 2010) the relevant spread is s_y itself: 3.00 (LMI) and 2.02 (landfall).
- **P(μ_synthesis > 0)** is confidence in the sign of the cross-method mean under independent errors. It is not the probability that climate change intensified Milton.

## Outputs

**Tables** (`data/outputs/synthesis/meta_analysis/`). Per-°C values are m/s per °C; every `lo95`/`hi95` is a 95 % interval, an exception to the repo's ±1σ default.

| File | Columns | Contents |
|---|---|---|
| `run_config.json` | `input_csv`, `methods`, `estimators` | The table the directory was built from, the method order, and each estimator's role |
| `inputs_{LMI,Landfall}.csv` | `timestamp, method, label, y_m, s_m, lo95, hi95, w_equal, w_star_mod_kh` | Per-method inputs (`lo95`/`hi95` = y_m ± 1.96 s_m) and both weight sets (normalized) |
| `small_sample_summary.csv` | `timestamp, estimator, mu_synthesis_hat, se, lo95, hi95, lo68, hi68, p_positive, tau2, Q, q, q_star, reference, k, note` | One row per timestamp × estimator (`Equal_weight_t`, `DL_HKSJ_mod`); `tau2`, `Q`, `q`, `q_star` are NaN for equal weighting |

**Figures:** `figures/meta_analysis/forest_{LMI,Landfall}.pdf` (methods ± 1.96 s_m, both syntheses with their t₄ intervals).

**Readers:** `notebooks/figures.ipynb` (`SUMMARY_CHOICE = "Equal_weight_t"`, Fig. 2 and Table 2) and `scripts/compact_damage_summary.py` (`synthesis_damage_1p3c.csv`).
