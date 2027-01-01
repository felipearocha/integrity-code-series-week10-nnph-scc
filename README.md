# Integrity Code Series — Week 10 — NNpHSCC Full-Physics Simulation

[![CI](https://github.com/felipearocha/integrity-code-series-week10-nnph-scc/actions/workflows/ci.yml/badge.svg)](https://github.com/felipearocha/integrity-code-series-week10-nnph-scc/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)](https://www.python.org/downloads/)
[![Tests: 229 passing](https://img.shields.io/badge/tests-229%20passing-brightgreen.svg)](tests)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.20172241.svg)](https://doi.org/10.5281/zenodo.20172241)

**Author:** Felipe Rocha — Independent Researcher

Physics-first simulator for Near-Neutral pH Stress Corrosion Cracking (NNpHSCC) on gas
transmission pipelines: crack growth with the HEDE component of Xing's model, Newman-Raju
geometry, dormancy, coalescence, a post-ILI Monte Carlo that samples model error explicitly, and
a Bayesian update from re-inspection.

## Problem Statement

Near-Neutral pH Stress Corrosion Cracking (NNpHSCC) accounts for a major fraction of
reportable incidents on gas transmission pipelines in North America. Two specific incidents
motivate this package:

- **2018 Prince George, BC rupture** — 914mm gas pipeline; NNpHSCC; downstream of a compressor station (Transportation Safety Board of Canada investigation)
- **2015 Unityville, PA rupture** — 609mm gas pipeline; NNpHSCC (US DOT/PHMSA failure investigation)

PHMSA §192.611(a)(4) (effective March 16, 2026) adds an integrity-management alternative for
confirming or restoring MAOP on eligible Class 3 segments after a class location change. Segments
with an in-service leak or rupture due to cracking on the segment, or on similar pipe within
5 miles, are excluded, so crack threats bear directly on its use. This package provides physics
background for evaluating that threat; it is not a compliance determination.

**Growth law:** the HEDE component of Xing's model, the most accurate of the models that Sun,
Zhou & Kang (2021) evaluated against 39 full-scale X52 crack growth rates (observed/predicted mean
1.06, COV 61.2%). The evaluation is theirs; this repository reproduces it and fitted nothing (see
[Comparison with measurements](#comparison-with-measurements)). Those rates do not test the
underload factor that dominates the pipeline rate here, nor anything outside constant-amplitude
loading on X52.

## Results

From `python run_all.py` (seed 42). The inputs are the nominal and `[ASSUMED]` values in
`src/constants.py`, so these numbers illustrate the model and do not describe a real pipeline.
The growth law agrees with measured X52 rates; its use at pipeline frequencies and under underload
spectra is [not validated](#comparison-with-measurements).

| Output | Value |
|---|---|
| Base metal, $a_0$ = 0.5 mm | 0.529 mm after 20 yr, dormant |
| HAZ, $a_0$ = 1.5 mm, model error 1.3 | no failure; 5.52 mm after 20 yr (0.12 mm/yr at the start), an output of `[ASSUMED]` inputs |
| Depth where $K_I$ reaches $K_{IH}$ (base metal, c/a = 4) | 4.88 mm |
| Monte Carlo, N = 10,000, post-ILI | PoF = 0.0040 at 20 yr; every failure is a leak (80% of wall) |
| Monte Carlo crack depth at 20 yr | P50 = 0.858 mm, P90 = 1.794 mm, P95 = 2.525 mm |
| GBR surrogate | $R^2$ = 0.7718, MAE = 0.078 mm |
| Colony, 25 cracks, one realisation | 25/25 dormant at start, 10 merges, no crack fails in 20 yr |
| Bayesian update, two detections | $a_0$ P50 0.826 mm to 1.282 mm, ESS 1000, 723, 400 (uses an assumed 0.15 mm/yr, not the growth law) |
| Crack growth rate vs potential | 1.0x at -750 mV, 2.0x at -850 mV, 5.0x at free corrosion `[ASSUMED]` |
| $K_{IH}$ at 10% / 30% / 100% H₂ | 14.2 / 10.0 / 5.5 MPa√m |
| Re-inspection interval $T^{*}$ | 18.4 yr from the cost model and the assumed 1% limit (first failure in the 30-crack colony); longer than the seven-year reassessment cap, so the cap governs |

**These results are on the slow side.** At a = 2 mm the pipeline rate is 0.055 mm/yr (Type I) and
0.0024 mm/yr (Type II), against the roughly 0.32 mm/yr that Sun et al. call typical of in-service
cracks. The low PoF, the long $T^{*}$ and the missing failures come from extrapolating the law to
pipeline frequencies and from the assumed `F_INT`, not from the measured data.

### Previous result -> new result

The growth law was replaced; the archived Zenodo release v1.0.1 predates this change.

| Output (seed 42, same inputs) | Previous law | This law |
|---|---|---|
| Predicted/measured, median of 39 rates (pipeline, X52 zone) | 10,400 | 1.05 |
| Re-inspection interval $T^{*}$ | 0.4 yr | 18.4 yr (above the 7-year cap, which governs) |
| Monte Carlo PoF at 20 yr, N = 10,000 | 0.1821 | 0.0040 |
| Monte Carlo depth at 20 yr, P50 / P90 / P95 | 0.953 / 10.160 / 10.160 mm | 0.858 / 1.794 / 2.525 mm |
| Baseline base metal, $a_0$ = 0.5 mm, depth at 20 yr | 0.510 mm | 0.529 mm |
| Baseline HAZ, $a_0$ = 1.5 mm | leak at 0.72 yr | no failure, 5.52 mm at 20 yr |
| First failure, 30-crack colony | 0.4 yr | 18.4 yr |
| 25-crack colony: merges / damage fraction at 20 yr | 17 / 0.840 | 10 / 0.000 |
| GBR surrogate $R^2$ / MAE | 0.9149 / 0.292 mm | 0.7718 / 0.078 mm |
| Type I / Type II rate | 1.19 | 22.75 |

Monte Carlo sensitivity and crack depth distribution:

![Monte Carlo crack depth CDF at 20 years, Spearman sensitivity tornado for eight inputs, and the model-error distribution](assets/figures/panel_e_mc_full.png)

Inspection interval analysis:

![Expected cost rate versus re-inspection interval, colony damage fraction over time, and optimal interval for four consequence scenarios](assets/figures/panel_k_inspection_optimizer.png)

All nine panels are in [`assets/figures/`](assets/figures), with the colony animation in
[`assets/animations/`](assets/animations).

## Governing Equations

[**view the full rendered reference**](https://htmlpreview.github.io/?https://github.com/felipearocha/integrity-code-series-week10-nnph-scc/blob/main/docs/equations.html)

Every constant is tagged to its source or to `[ASSUMED]`. The equations below are the ones the
code solves; the complete set is in **[docs/equations.html](docs/equations.html)**.

### Crack growth: HEDE component of Xing's model
**[SOURCE: Sun, Zhou & Kang 2021, Eqs. (6), (7) and Table 4]**

```math
\frac{da}{dN} = \left[\frac{4(1+\nu)\,\Omega}{3\pi\,k_B T\sqrt{2\pi}\,\ln(1/c_0)}\right]^{2}\frac{1+R}{1-R}\,\Delta K^{2}\;\times\;\begin{cases}(f/f_{\mathrm{crit}})^{-\gamma} & f > f_{\mathrm{crit}}\\ 1 & f \le f_{\mathrm{crit}}\end{cases}
```

```math
f_{\mathrm{crit}} = \frac{(1+\nu)\,\Omega D\,(K_{\max}+K_{\min})\,\bigl(r_p^{-1/2}-R_{eq}^{-1/2}\bigr)}{\pi\,(R_{eq}-r_p)^{2}\,k_B T\,3\sqrt{2\pi}}, \qquad r_p=\frac{1}{6\pi}\left(\frac{K_{\max}}{\sigma_y}\right)^{2}, \qquad R_{eq}=r_p+0.13\ \mathrm{mm}
```

SI units (K in Pa√m, da/dN in m). $R = K_{\min}/K_{\max}$, $\Omega$ = 2.0×10⁻³⁰ m³,
$D$ = 1.7×10⁻⁹ m²/s, $c_0$ = 0.16×10⁻⁶ (H/Fe, X52), $\gamma$ = 0.1 (as printed in the article).
$\nu$ = 0.3 and $T$ = 293.15 K are not printed there; $T$ is `[ASSUMED]` and reproduces its
Table 6. The pipeline multiplies this rate by the zone factor, the model error and, in the Monte
Carlo, assumed potential and CO₂ factors; those are not part of the published law.

### Hydrogen entry at the pipe surface
**[ASSUMED, calibrated to H-permeation trends]**

```math
C_H = C_{H,\mathrm{bulk}}\;e^{\,k_H\,(E_{\mathrm{CP}} - E_{\mathrm{pipe}})}\;10^{-0.3\,(\mathrm{pH}-7)}, \qquad C_H \le 0.15\ \mathrm{mol/m^3}
```

$E_{\mathrm{pipe}}$ is the pipe-to-soil potential [V CSE], an input to the model,
$E_{\mathrm{CP}}$ = -0.85 V, $k_H$ = 5.5 V⁻¹ and $C_{H,\mathrm{bulk}}$ = 0.02 mol/m³.

### Oriani-Fick hydrogen diffusion in the steel wall
**[SOURCE: Turnbull 1996; San Marchi 2012; lattice diffusivity ASSUMED]**

```math
\frac{\partial C_L}{\partial t} = D_{\mathrm{eff}}(T,\sigma_h)\,\frac{\partial^{2} C_L}{\partial r^{2}} + \frac{D_{\mathrm{eff}}\,V_H}{R\,T}\,\frac{\partial}{\partial r}\!\left(C_L\,\frac{\partial \sigma_h}{\partial r}\right)
```

$C_L$ is lattice hydrogen [mol/m³], $D_{\mathrm{eff}}$ the trap-corrected diffusivity [m²/s],
$\sigma_h$ the hydrostatic stress [Pa], $V_H$ the partial molar volume of hydrogen [m³/mol], $R$
the gas constant, $T$ temperature [K] and $r$ the through-wall coordinate [m]. Implemented in
`src/hydrogen_diffusion.py` (`run_H_diffusion`) as a standalone module: the crack-growth pipeline
does not call this solver. The surface value above feeds only the dormancy test, not the growth rate.

The code uses a lattice diffusivity D = 1.0×10⁻⁸ exp(−4 kJ/mol / RT) m²/s `[ASSUMED]`. Kiuchi &
McLellan (1983) give 7.23×10⁻⁸ exp(−5.69 kJ/mol / RT) m²/s for well-annealed iron up to 80 °C (as
quoted by [Zafra et al.](https://arxiv.org/abs/2112.00589)), 3.6 times higher at 15 °C. For pipe steel,
Sun et al. (2021) quote values from 2.7×10⁻¹¹ to 2.0×10⁻⁹ m²/s.

### Stress intensity factor — Newman-Raju surface crack
**[SOURCE: Newman & Raju 1981]**

```math
K_I = \sigma_h\,\sqrt{\frac{\pi\,a}{Q}}\;F, \qquad Q = 1 + 1.464\left(\frac{a}{c}\right)^{1.65}, \qquad F = M_1 + M_2\left(\frac{a}{t}\right)^{2} + M_3\left(\frac{a}{t}\right)^{4}
```

Here $\sigma_h$ is the hoop stress [MPa], $c$ the half-length, $t$ the wall thickness, and
$M_1$, $M_2$, $M_3$ the Newman-Raju functions of $a/c$ at the deepest point.

### Crack-tip acidification
**[SOURCE: Turnbull 1993, simplified; coefficients ASSUMED]**

```math
\mathrm{pH}_{\mathrm{tip}} = \mathrm{pH}_{\mathrm{bulk}} - 0.6\,\log_{10}\!\left(\frac{c}{a}\right) - 0.3\,v_{\mathrm{diss}} + 0.3\,\log_{10}(b + 1)
```

$v_{\mathrm{diss}}$ is the dissolution rate [mm/yr] and $b$ the HCO₃⁻/CO₂ concentration ratio,
limited to 2. The result is limited to the range from 4.5 to $\mathrm{pH}_{\mathrm{bulk}}$.

### Model structural uncertainty
**[SOURCE: Sun, Zhou & Kang 2021 — 39 crack growth rates from CanmetMATERIALS full-scale tests]**

```math
\left(\frac{da}{dt}\right)_{\mathrm{real}} = \left(\frac{da}{dt}\right)_{\mathrm{model}}\varepsilon_{\mathrm{model}}, \qquad \varepsilon_{\mathrm{model}} \sim \mathrm{LogNormal}(\mathrm{mean}=1.06,\ \mathrm{COV}=61.2\%)
```

### ILI probability of detection
**[ASSUMED: Weibull form]**

```math
\mathrm{POD}(a) = 1 - \exp\!\left[-\ln(10)\left(\frac{a}{a_{90}}\right)^{k}\right]
```

$a_{90}$ = 4 mm is the depth with POD = 90%, and $k$ = 2.

### API 579-1 Level 2 FAD curve
**[SOURCE: API 579-1/ASME FFS-1 Level 2, as quoted in Bourga et al. 2016]**

```math
K_r = \bigl(1 - 0.14\,L_r^{2}\bigr)\bigl(0.3 + 0.7\,e^{-0.65\,L_r^{6}}\bigr), \qquad L_r \le L_{r,\max} = \frac{1}{2}\left(1 + \frac{\sigma_{\mathrm{UTS}}}{\sigma_{\mathrm{SMYS}}}\right)
```

$K_r = K_I/K_{\mathrm{mat}}$ with $K_{\mathrm{mat}}$ = 70 MPa√m `[ASSUMED]`, and $L_r$ is the hoop
stress on the remaining wall divided by SMYS.

### H₂ blending — $K_{IH}$ degradation
**[SOURCE: Cui et al. 2024 at 3% and 10% H₂ and 40% CO₂; other table points ASSUMED]**

```math
K_{IH}(x_{\mathrm{H_2}}, x_{\mathrm{CO_2}}) = \frac{K_{IH,0}\;\mathrm{HDF}(x_{\mathrm{H_2}})}{\sqrt{c(x_{\mathrm{CO_2}})}}
```

$x$ is the mole fraction. HDF and $c$ are interpolated from `H2_BLEND_TABLE` and
`CO2_SYNERGY_TABLE` in `src/h2_blending.py`; the square root is `[ASSUMED]`, and the result is
limited to the range from 5 MPa√m to $K_{IH,0}$ = 25 MPa√m.

### Re-inspection interval
**[ASSUMED cost parameters and PoF limit]**

```math
\mathcal{C}(T) = \frac{C_{\mathrm{insp}} + \mathrm{PoF}(T)\,\mathrm{CoF}}{T}, \qquad T^{*} = \min\!\left(\arg\min_{T}\,\mathcal{C}(T),\;T_{\mathrm{PoF\,lim}}\right)
```

$T$ is the interval [yr], $C_{\mathrm{insp}}$ and CoF are costs [USD/km], and
$T_{\mathrm{PoF\,lim}}$ is the time when PoF reaches the assumed 1% limit. The result is also
checked against the seven-year reassessment cap in 49 CFR 192 subpart O.

## Comparison with measurements

Sun, Zhou & Kang (2021, [doi:10.1186/s43065-021-00042-1](https://doi.org/10.1186/s43065-021-00042-1),
CC BY 4.0) published 39 crack growth rates measured by CanmetMATERIALS on two full-scale X52 pipes
(OD 610 mm, wall 6.4 mm) in near-neutral pH soil, and ran several published models on them. The
rows are in [`validation/measured/`](validation/measured). `python -m validation.measured_comparison`
runs this repository's law on the same rows.

![Predicted against measured crack growth rate, log scales: the points scatter about the equal line, most within a factor of 2](validation/measured/sun2021_x52_fullscale.png)

**Check of the implementation**, observed/predicted as the article reports it:

| | Mean | COV | Min | Max |
|---|---|---|---|---|
| Sun et al. (2021), Table 5 | 1.06 | 61.2% | 0.16 | 2.49 |
| This code | 1.06 | 63.7% | 0.15 | 2.60 |

The six sensitivity cases of their Table 6 (other values of $D$, $\Omega$ and $c_0$) give the same
means to the printed digits: 1.46, 1.20, 0.29, 0.23, 0.74, 0.25. The article averages $K_{\max}$
over every depth measured in a test period and does not publish those depths, only each crack's
depth at the start and end of the whole test; that is the likely source of the COV difference.
Here $K_{\max}$ is the mean of the two, except cracks 1-9-1 and 1-9-2, which grew in period VII,
after the periods used for them, and take the initial depth. With the initial depth for all rows
the mean is 1.13, with the final depth 0.94, and with the mean depth for every row (no exception for
1-9) 1.03 (COV 66.8%). Between 288 K and 298 K it moves from 1.02 to 1.09. The 1-9 rule and
$T$ were both chosen with the article's numbers in view.

**Error on the data**, predicted/measured, n = 39: median 1.05, mean 1.53, range 0.39 to 6.70,
64% within a factor of 2. The `vintage_x52` and `base` zones give the same numbers, since neither
adds a factor and no crack is below its $K_{IH}$. By loading condition the median ratio runs from
0.64 (R = 0.80) to 3.33 (0.80 SMYS, R = 0.60).

Where the law misses on these data:

- **R:** for the nine pipe-2 cracks measured at both R = 0.53 and 0.80 under the same stress, the
  measured rate falls by a median factor of 0.75 and the law's by 0.50.
- **Specimen:** the median predicted/measured is 1.82 on pipe 1 and 0.73 on pipe 2. With only two
  pipes this cannot be separated from their different load histories.

Read this with three limits:

- The model evaluation on these data is the article's. This repository did not fit the law to them.
- Sun et al. chose the HEDE component because it did best on these data among the models they ran,
  and took $D$, $\Omega$ and $c_0$ from among published values that give means from 0.23 to 1.46.
  The full Xing model (their Eq. 8) over-predicts the same rates about eightfold.
- It covers a narrow envelope:

| | Measured rates | Pipeline case here |
|---|---|---|
| Frequency | 4.2×10⁻⁴ to 1.1×10⁻³ Hz | 1.2×10⁻⁵ and 9.3×10⁻⁵ Hz |
| R | 0.53 to 0.80 | 0.55 and 0.90 |
| $K_{\max}$ | 27 to 47 MPa√m | mostly below $K_{IH}$ (dormant) |
| Steel | X52 | X65 and HAZ |
| Loading | constant amplitude with holds | underload spectrum |

Below $f_{\mathrm{crit}}$ the predicted da/dt is proportional to frequency, so the pipeline rates
are an extrapolation of about one to two decades.

Not validated:

- underload interaction: at a = 2 mm, 96% of the Type I rate is the minor cycles multiplied by the
  `[ASSUMED]` `F_INT` = 10;
- any X65 or HAZ data, the HAZ zone factor 1.3, the ERW factor 2.0, the residual stress;
- field loading, coalescence, crack shape evolution;
- the dormancy rule and its 0.10 factor, and the $K_{IH}$ values;
- the dependence on potential, CO₂ and H₂ blending (assumed factors; hydrogen in the published law
  enters only through $\ln(1/c_0)$);
- the Monte Carlo PoF, the Bayesian update and the inspection interval.

## Quick Start

```bash
# Clone and install
git clone https://github.com/felipearocha/integrity-code-series-week10-nnph-scc.git
cd integrity-code-series-week10-nnph-scc
pip install -e .[dev]

# Verify (code against its own equations)
pytest tests/ -q                          # 229 tests
python -m validation.benchmarks           # textbook constants
python -m validation.measured_comparison  # growth law against measured rates

# Reproduce all panels + audit-chained outputs
python run_all.py
```

`run_all.py` takes about 2-3 minutes and overwrites the panels in `assets/`. Pixel differences
are expected across matplotlib versions and fonts.

## Limitations

- **No soil potential solve.** `E_pipe` is an input. The Laplace equation in `docs/equations.html`
  is background and is not solved here.
- **Hydrogen diffusion is not coupled.** The Oriani-Fick solver is standalone; the surface
  concentration enters only the dormancy test, not the growth rate.
- **One published law, narrow evidence.** The growth law is the HEDE component of Xing's model; it
  was checked on constant-amplitude X52 data only (see above). `c0` is the article's X52 value and
  is used for every zone.
- **The inspection interval uses a colony damage fraction** from one realisation as PoF. The 1%
  limit and the cost figures are assumptions, not regulation.
- **FAD inputs are simplified.** $K_{\mathrm{mat}}$ is assumed, and the HAZ curve in panel (h')
  uses $K_{IH}$ as a screening toughness.
- **Standards.** API 579-1 and BS 7910 were not checked against the standards themselves. The FAD
  curve comes from a published paper that quotes API 579-1. The B31.12 factor `HDF_B31_12` = 0.54
  is unverified.
- **Not validated for pipeline conditions.** See the list above.
- **Failed samples stop at their failure depth.** Growth is integrated in sub-steps of at most
  0.2% of the wall (Heun) and stops where the flaw first meets the limit state. The Monte Carlo
  depths at 10.16 mm are failed samples held at the leak depth, not grown depths, and the
  Spearman $\rho$ and the surrogate are fitted to that truncated depth.
- **Monte Carlo time step.** Dormancy is held over each output step. With N = 2,000, PoF is 0.006
  with 20, 80 and 320 output points; the table uses 20.
- **Archived release.** The Zenodo v1.0.1 archive predates the physics corrections in the
  [changelog](CHANGELOG.md).

## Repository Structure

```
integrity-code-series-week10-nnph-scc/
├── run_all.py
├── requirements.txt
├── pyproject.toml
├── README.md
├── conftest.py
├── docs/equations.html           LaTeX equations reference (MathJax)
├── paper/                        Manuscript (paper.md, paper.bib)
├── src/
│   ├── constants.py              All parameters with [SOURCE] tags
│   ├── hydrogen_diffusion.py     Oriani-Fick PDE + C_H_surface_from_potential
│   ├── pressure_spectrum.py      Xing HEDE law + VA loading
│   ├── microstructure.py         HAZ vs base metal zones (incl. vintage ERW)
│   ├── crack_growth.py           3D shape + residual stress + dormancy
│   ├── crack_tip_chemistry.py    Turnbull acidification
│   ├── model_uncertainty.py      Sun 2021 COV=61.2% epistemic error
│   ├── pod_ilicurve.py           ILI POD + post-inspection a0
│   ├── crack_colony.py           Full-physics colony + BS 7910 coalescence
│   ├── bayesian_update.py        Particle filter posterior
│   ├── fad_assessment.py         API 579-1 Level 2 FAD
│   ├── monte_carlo.py            8-param Monte Carlo (post-ILI)
│   ├── surrogate_gbr.py          GBR surrogate (8 features)
│   ├── audit_chain.py            SHA-256 hash-linked audit log
│   ├── cp_optimization.py        Non-monotonic CP curve
│   ├── h2_blending.py            H2 blend K_IH degradation
│   └── inspection_optimizer.py   Re-inspection interval
├── validation/benchmarks.py      Analytical checks and measured comparison
├── visualization/
│   ├── plot_all.py               6 core panels + colony GIF generator
│   └── plot_advanced.py          3 extended panels (CP, H2, inspection optimizer)
├── tests/                        229 tests
├── assets/figures/               9 panels (300 DPI)
├── assets/animations/            Crack colony GIF
└── assets/audit_chain.json
```

## New Mechanisms vs v1

| Mechanism | v1 | v2 | Source |
|-----------|----|----|--------|
| Crack growth model | Paris law | HEDE component of Xing's model | Sun et al. 2021 |
| Frequency dependence | Linear f | Saturation below f_crit(K, R, yield) | Sun et al. 2021, Eq. 7 |
| VA loading | Constant amplitude | Type I underload with F_INT=10 [ASSUMED] | Chen lit. via ScienceDirect Topics Ch.30 |
| Crack dormancy | None | Stage I/II criterion | Zhao et al. 2017 |
| Microstructure | Uniform | HAZ vs base, K_IH and da/dt different | Beavers et al. 2001 |
| ILI POD | LogNormal a0 | Post-inspection Weibull rejection sampling | [ASSUMED] |
| Model error | None | LogNormal(1.06, COV=61.2%) per crack | Sun et al. 2021 |
| Crack tip chemistry | None | Turnbull acidification, pH_tip(c/a) | Turnbull 1993 |
| Residual stress | None | BS 7910 Annex Q K_I_res at HAZ | BS 7910:2019 |
| Bayesian update | None | Particle filter posterior from re-ILI | Straub 2004 |
| 3D crack shape | 1D (a only) | 2D (a, c coupled ODEs) | Newman-Raju 1981 |
| Coalescence | Independent cracks | BS 7910:2019 merging rule | BS 7910:2019 |

## Key [ASSUMED] Parameters

| Parameter | Value | Basis |
|-----------|-------|-------|
| T in the growth law | 293.15 K | Not printed in Sun et al.; reproduces their Table 6 |
| H lattice D0, Ea | 1.0×10^-8 m²/s, 4 kJ/mol | [ASSUMED]; standalone diffusion solver only |
| K_IH base | 25 MPa√m | CEPA RP 3rd Ed. range 15–35 |
| K_IH HAZ | 17.5 MPa√m | 70% of base [ASSUMED] |
| F_INT | 10 | [ASSUMED] underload interaction — Chen lit. via ScienceDirect Topics Ch.30, not the journal |
| a_90 (POD) | 4 mm | Modern EMAT [ASSUMED] |
| C_H_bulk X65 | 0.02 mol/m³ | Sun et al. 2021 range calibrated |

## Escalation Table

| Week | Topic | Key escalation |
|------|-------|---------------|
| 8 | Creep-fatigue | New physics domain, triple coupling, Omega nonlinearity |
| 9 | CUI | 2 PDEs + Butler-Volmer kinetics, Strang splitting |
| 10 v1 | NNpHSCC | Crack colony |
| **10 v2** | **NNpHSCC full-physics** | **+12 mechanisms, Xing HEDE law, COV=61.2% epistemic** |

## Cybersecurity (STRIDE)

SHA-256 hash-chain audit for all runs (implemented in `src/audit_chain.py`). Sensor integrity checks
and a GBR surrogate OOD fallback are deployment recommendations, not implemented here.

## Source Confidence Tiers

Every equation and constant carries an explicit `[SOURCE: ...]` or `[ASSUMED]` tag,
graded by tier:

- **T1 (standard / peer-reviewed paper)** — read from a published source:
  Sun, Zhou & Kang
  2021 JIPR (HEDE component of Xing's model; mean 1.06, COV = 61.2% on 39 crack growth
  rates in CanmetMATERIALS full-scale tests), Zhao et al. 2017 (crack dormancy in Stage I),
  Turnbull 1993 (crack-tip acidification), Newman & Raju 1981 (semi-elliptical SIF),
  BS 7910:2019 (Annex Q residual-stress SIF, coalescence), ASME B31G / API 579-1 Level 2
  (failure limit state), Straub 2004 (Bayesian inspection update).
- **T2 (derived)** — quantities computed from T1 inputs (e.g. `pH_tip` propagated into `C_H_corrected`, post-inspection `a0`
  from the Weibull POD by rejection sampling).
- **T3 (practitioner / assumed)** — modelling choices that no standard fixes, each
  flagged `[ASSUMED]` in the README and source: the underload interaction factor
  `F_INT = 10` (tertiary web source, not the Chen 2007 journal), the ILI POD
  parameters `a_90 = 4 mm`, `k = 2`, the HAZ threshold `K_IH = 17.5 MPa√m` (70% of
  base), and the potential and CO₂ rate factors of the Monte Carlo.

The tiers are applied honestly: where a coefficient is an assumption rather than a
codified value it is tagged `[ASSUMED]` (T3) and listed in the "Key [ASSUMED]
Parameters" table above, not presented as a standard constant.

## Integrity Code Series

Part of an ongoing series of physics-first integrity simulators by Felipe Rocha:

| # | Repo | Domain |
|---|---|---|
| Week 3 | [integrity-code-series-week3-f1-lap-simulation](https://github.com/felipearocha/integrity-code-series-week3-f1-lap-simulation) | F1 lap simulation (six-state model) |
| Week 6 | [integrity-code-series-week6-smartphone-galvanic](https://github.com/felipearocha/integrity-code-series-week6-smartphone-galvanic) | Smartphone galvanic corrosion (Laplace + Butler-Volmer) |
| Week 7 | [integrity-code-series-week7-h2-lferw](https://github.com/felipearocha/integrity-code-series-week7-h2-lferw) | LF-ERW H2 conversion (H diffusion + HA-FCG + B31.12-form MAOP) |
| Week 8 | [integrity-code-series-week8-creep-fatigue-heater](https://github.com/felipearocha/integrity-code-series-week8-creep-fatigue-heater) | Creep-fatigue 9Cr-1Mo (Norton/Omega + Coffin-Manson) |
| Week 9 | [integrity-code-series-week9-cui](https://github.com/felipearocha/integrity-code-series-week9-cui) | CUI thermohygro-electrochemical (2 PDEs + Butler-Volmer, Strang) |
| **Week 10** | **[integrity-code-series-week10-nnph-scc](https://github.com/felipearocha/integrity-code-series-week10-nnph-scc)** | **NNpHSCC full-physics (Xing HEDE growth law + BS 7910) — this repo** |
| Week 11 | [integrity-code-series-week11-erosion-corrosion-multiphase](https://github.com/felipearocha/integrity-code-series-week11-erosion-corrosion-multiphase) | Erosion-corrosion multiphase (NORSOK M-506 + DNV-RP-O501 + G119 + API 579) |
| Bonus | [Vibration-Accelerated-Corrosion-Coupled-Mechano-Electrochemical-Simulation](https://github.com/felipearocha/Vibration-Accelerated-Corrosion-Coupled-Mechano-Electrochemical-Simulation) | Vibration-accelerated corrosion (SDOF + Butler-Volmer + Archard) |
| Bonus | [synthetic-integrity-digital-twin-piml](https://github.com/felipearocha/synthetic-integrity-digital-twin-piml) | Physics-informed neural-network surrogate |
| Bonus | [integrity-data-foundation](https://github.com/felipearocha/integrity-data-foundation) | Engineering data validation baseline |

## How to Cite

If this software contributes to your work, please cite both the software (this repository) and the underlying methods it implements.

**Software (archived release):**

> Rocha, F. (2026). *Integrity Code Series — Week 10 — NNpHSCC Full-Physics Simulation* (Version 1.0.1) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.20172241

**BibTeX:**

```bibtex
@software{rocha_2026_nnphscc_fullphysics,
  author       = {Rocha, Felipe},
  title        = {{Integrity Code Series --- Week 10 --- NNpHSCC
                   Full-Physics Simulation}},
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v1.0.1},
  doi          = {10.5281/zenodo.20172241},
  url          = {https://doi.org/10.5281/zenodo.20172241}
}
```

The two DOIs Zenodo provides are:

| DOI                                | What it points to                                                  |
|------------------------------------|--------------------------------------------------------------------|
| [`10.5281/zenodo.20172241`](https://doi.org/10.5281/zenodo.20172241) (concept) | Always resolves to the latest version — use this for citation in papers, CV, talks. |
| [`10.5281/zenodo.20172242`](https://doi.org/10.5281/zenodo.20172242) (version) | Pinned to v1.0.1 specifically — use when reproducibility matters. |

A machine-readable citation file is also available in [`CITATION.cff`](CITATION.cff) — GitHub will display a "Cite this repository" widget at the top right of the repo page that exports BibTeX / APA / RIS automatically.

## Disclaimer

Research tool only. Not for design, fitness-for-service, or safety-critical decisions without site-specific calibration and independent PE review.

## License

MIT — Felipe Rocha. See [LICENSE](LICENSE).
