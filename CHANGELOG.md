# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Changed (model) - crack growth law
- **The growth law is now the HEDE component of Xing's model** as printed by Sun, Zhou & Kang (2021), Eqs. (6), (7) and Table 4. The previous law (`A_CF (K_max dK^2 f^-0.1)^2` times a concentration factor, `A_CF` set to an assumed 0.3 mm/yr) over-predicted the 39 measured rates by a median factor of 10,400. The new one gives observed/predicted mean 1.06 and COV 63.7 % (article: 1.06, 61.2 %) and the six Table 6 means; predicted/measured median 1.05, 64 % within a factor of 2. The evaluation on these data is the article's; nothing was fitted here.
- `vintage_x52` growth factor 1.50 (assumed) -> 1.0, so the repository's X52 path is the law that agrees with the X52 data. Concentration no longer multiplies the rate (`C_H_bulk` is descriptive; HAZ factor on the rate 1.3 x 4^0.88 = 4.4 -> 1.3).
- Monte Carlo: the potential and CO2 factors now multiply the rate directly (before, through concentration to the 0.88); `C_H_mult` scales `c0`.
- Panel (j''): the two vintage X52 bar labels were swapped.
- Tests: 229. Five tests were re-pointed to flaws or horizons that still reach the limit state; tests of the removed equations were replaced by tests of the new ones, and the 0.2-0.4 mm/yr band (the old calibration target) by a hand calculation of the rate.

The archived release v1.0.1 predates this change.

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

### Added
- **Comparison with measurements.** The previous rate law run unchanged on the 39 full-scale X52 rates of Sun, Zhou & Kang (2021): median predicted/measured 10,400 (`vintage_x52`) and 3,200 (`base`), none within a factor of 2. The law is reported as not validated.
- The 61.2 % COV was described as the scatter of another model (HEDE component of Xing's), not of the previous law. Tests: 228.

### Fixed (model) - colony, inspection interval, solvers
- **Coalescence geometry.** A merged flaw now spans both cracks end to end; before, its centre was the mean of the two centres and a contained crack could shorten it. 25-crack colony: 19 -> 17 merges, damage fraction 0.880 -> 0.840.
- **Colony time step.** Coalescence and dormancy were applied only at output times, so the first failure of the 30-crack colony moved from 1.06 yr (30 points) to 0.38 yr (1200 points). The colony now advances in steps of at most 0.02 yr.
- **Re-inspection interval.** The PoF limit time was the first grid point above the crossing and `run_all.py` interpolated PoF between coarse output points. T* 0.9 -> 0.4 yr.
- **Hydrogen diffusion (standalone solver).** The flux term lacked the cell width; 10-day outer-face concentration 1.6e-28 -> 0.87 of the entry value.
- **Non-detection likelihood.** Now uses the same POD curve as the ILI model; P(not detected) at a90 0.368 -> 0.100.

### Fixed (docs/metadata) - repository audit
- Source tags corrected, no value changed: the hydrogen lattice diffusivity (1.0e-8 m2/s, 4 kJ/mol) is not Kiuchi & McLellan's (7.23e-8, 5.69) and is now `[ASSUMED]`; Sun et al. 2021 no longer cited for the HAZ hydrogen concentration; f_crit = 1e-3 Hz is attributed to the model of Chen et al., not Xing's; the 12 mm/yr of the HAZ baseline is labelled as a model output.
- Corrected the `sun_zhou_kang_2021` reference against Crossref: Sun H., Zhou W., Kang J. (2021), "A review of crack growth models for near-neutral pH stress corrosion cracking on oil and gas pipelines", JIPR 2(1), art. 28, DOI 10.1186/s43065-021-00042-1. The previous title, initial and article number were wrong.
- Corrected the description of 49 CFR 192.611(a)(4): it is an optional integrity-management alternative for eligible Class 3 segments, not an assessment requirement, and it excludes segments with a leak or rupture history due to cracking.
- Stopped claiming a Laplace soil-potential solve (none exists; `E_pipe` is an input) and noted that the Oriani-Fick solver is not called by the crack-growth pipeline.
- `pyproject.toml` and CHANGELOG links now use the current repository slug; removed the "Code style: ruff" badge (the code is not ruff-clean).

- Corrected Zhao 2017 (the DOI pointed to an unrelated paper) and Cui 2024 against Crossref. Dropped API 581, which the code does not use, and the BS 7910 clause number, which could not be verified.
- README equations now match the code and use GitHub math. Tests: 219.

### Fixed (model)
- **Failure event resolved in the integrator.** With a fixed step (0.25 yr baseline, 1.05 yr Monte Carlo) a fast flaw jumped past the 80% wall leak criterion to the 0.98·t depth cap in one step (HAZ baseline 8.07 -> 12.45 mm), and the failure time was the next output time. Growth now uses Heun sub-steps of at most 0.2% of the wall and stops at the limit-state crossing, in `integrate_full`, the Monte Carlo and the colony. The failure mode is reported. HAZ baseline: failure 1.25 -> 0.72 yr, depth 12.446 -> 10.160 mm, mode leak. Monte Carlo: PoF 0.1729 -> 0.1821 (all leaks), P50 0.951 -> 0.953 mm, P90 and P95 12.446 -> 10.160 mm, Spearman rho(a0) 0.888 -> 0.885, GBR R^2 0.9204 -> 0.9149, MAE 0.373 -> 0.292 mm. Colony: 19 merges and damage fraction 0.880 unchanged, failure times earlier. Re-inspection interval T* 1.5 -> 0.9 yr.
- **FAD curve.** The code used the BS 7910 Option 1 prefactor with the API exponent. It now uses the API 579-1 Level 2 curve as quoted by Bourga et al. (2016). `Kr(Lr = 1)` 0.5433 -> 0.5723.
- **POD.** `a90` was the Weibull scale, so POD(4 mm) was 63.2%, not 90%. POD(4 mm) 63.2% -> 90.0%; Monte Carlo PoF 0.1856 -> 0.1729, P50 0.988 -> 0.951 mm, colony merges 17 -> 19, damage fraction 0.760 -> 0.880, Bayes prior P50 0.839 -> 0.826 mm, posterior P50 1.297 -> 1.282 mm.
- **Reassessment cap.** The 5-year PHMSA limit had no source; the cap is now seven years (49 CFR 192 subpart O). The 1% PoF limit is labelled assumed.
- **Panels.** The K_IH crossing depth was hardcoded at 3.3 mm; it is now computed, 4.88 mm. Colony results are labelled damage fraction, not PoF. Panel (k'') no longer claims that higher CoF shortens T*: all four cases give 1.5 yr.

### Fixed (figures)
- Panel (a): the HAZ curve stops at the 0.98·t depth cap (12.45 mm) when the flaw goes critical at 1.25 yr; the cap is now drawn and labelled. The HAZ K_IH crossing was a hardcoded "~1.5 mm"; it is now computed with the weld residual stress, 1.1 mm.
- Panel (b): "EDOs" -> "ODEs". Panel (c): the HAZ K_I curve left the axes under the legend; the axis now shows it to 46.8 MPa√m.
- Panel (d): the figure computed its own minor-cycle ΔK (0.1 × major ΔK) instead of calling `da_dt_variable_amplitude`; it now plots the model rate law. Type I / Type II = 1.19 (the old figure showed the three types almost on top of each other).
- Panels (e), (g''), GIF: the 0.98·t cap is marked (13.9% of Monte Carlo samples sit on it). Panel (g') and the GIF used a 1 km axis for a colony 0.30 m long, and the coalesced flaws (depth at 20 yr) were plotted against an "initial a0" axis; both fixed. The GIF title said "probability of fracture (any crack > K_IH)"; it is the damage fraction of cracks past the failure limit state.
- Panel (h'): the HAZ path leaves the plot; its FAD crossing (a = 3.03 mm) is marked. Panels (i) and (j): the flat ends are the CGR-factor cap (16) and the K_IH floor (5 MPa√m); both labelled. Panel (k): the risk-cost curve was plotted as cost + 1, which drew a false flat line at 1 $/km/yr; zero values are now left out.
- Overlapping labels fixed in (e'), (i), (j''); label style made consistent (subscripts).

### CI
- Dependabot: `increase-if-necessary` for pip, one grouped PR for GitHub Actions. Bumped checkout, setup-python and upload-artifact.
- The ruff step was masked and reported 411 style findings. It now gates on syntax errors and undefined names.

### Fixed (physics) — second audit pass (headline-path remediation)
Four blockers and six high-severity findings on the paths that produce the headline numbers; tests raised to **215**.

- **Dormancy and the failure limit state are now separated.** A flaw is active (Stage II) iff `K_max >= K_IH` **and** `C_H >= C_H_crit`, and dormant otherwise. Because a base-metal flaw only reaches `K_IH = 25 MPa·m^0.5` near ~5 mm depth, sub-millimetre flaws sit below threshold and stay dormant, so a sub-mm colony now returns ~95-100% dormant — genuinely reproducing Zhao 2017's ~95%-dormant-below-1mm result. Earlier the code reported ~4% dormant while citing the 95% figure; that false-provenance mismatch is fixed.
- **`K >= K_IH` is no longer treated as rupture.** `K_IH` is the onset threshold for environmental cracking, not a failure criterion; using it as rupture froze active flaws. A flaw is now critical if `a >= 0.80·wall` (leak) **or** net-section plastic collapse via the Folias factor `M_T` **or** `K >= K_IC`. A coalesced (long) flaw fails by collapse at a shallower depth.
- **CP potential is now wired into the Monte Carlo** via the CGR-vs-potential curve (previously a no-op with identical output at every potential). Time-to-failure is maximised at the -750 mV optimum (~6.6 yr) and shorter at -850 mV NACE (~4.0 yr) and -680 mV free corrosion (~2.0 yr), demonstrating the "-750 mV optimal vs -850 mV NACE" operational claim.
- **`C_CO2` is now a causal Monte Carlo driver** through crack-tip pH/buffering (was sampled but inert).
- **Coalescence now fires.** BS 7910:2019 merging engages during colony growth in a clustered colony; it was structurally zero because cracks had been spread over 1000 m.
- **H2 blending K_IH degradation re-anchored on Cui et al. 2024**: `K_IH(3% H2) = 0.765x`, `K_IH(10% H2) = 0.569x`. So 10% H2 gives `K_IH = 14.2 MPa·m^0.5` and MAOP -43% (previously mislabelled 19.1 MPa·m^0.5 / -24%, understating the effect ~3x); 30% H2 -> ~10.0 MPa·m^0.5, -60%; 100% -> ~5.5 MPa·m^0.5, -78%.
- **Bayesian particle-filter demo is now informative**: prior `a0` P50 ~0.84 mm updates to posterior P50 ~1.30 mm, with ESS dropping 1000 -> 729 -> 407 (was flat / no-op). The panel is now a weighted-histogram posterior density (was a scribble over unsorted particles).
- **Aged-colony `a0` distribution mean raised to ~1.0 mm** (was 0.5 mm), representing an in-service line whose cracks grew for years, so a realistic active tail exists.
- Clarified that the Monte Carlo gives the headline PoF (≈ 0.18 for the aged colony population); the colony sim's `pof_final` is a damage fraction for one coalescence realisation, not the headline probability.
- `run_all.py` now runs on a Windows cp1252 console (UTF-8 guard).
- Citation honesty: `F_INT = 10` (underload interaction) is marked `[ASSUMED]` from a tertiary web source, not attributed to the Chen 2007 journal.

Model structural uncertainty is unchanged: LogNormal, mean 1.06, COV 61.2%, quantiles P05/P50/P95 = 0.358 / 0.904 / 2.286.

### Fixed (physics) — found in a rigorous physics/scholarship audit
- **Monte Carlo now integrates.** `run_monte_carlo` previously froze the crack-growth rate at the initial depth `a0` and extrapolated linearly, so PoF was identical for any `n_t` and under-predicted terminal growth. It now steps depth-by-depth (re-evaluating the rate as the crack deepens) via a new `_integrate_sample`, and PoF converges with `n_t`.
- **Failure criterion is now per-zone.** PoF used a single hard-coded 3.3 mm threshold; samples were moved onto the zone-dependent `K_IH` (HAZ crosses far earlier than base), removing the low bias on the most susceptible population. (This interim `K_IH` failure criterion was subsequently corrected in the second-pass remediation above: `K_IH` is the environmental-cracking onset threshold, not rupture; the limit state is now leak / plastic collapse / `K_IC`.)
- **Stress-intensity factor corrected to the true Newman-Raju surface-crack solution.** The deep-point boundary-correction was a Tada single-edge-crack polynomial mislabelled "Newman-Raju" that over-predicted `K` by up to ~2x for `a/t > 0.5`; replaced with `F = M1 + M2(a/t)^2 + M3(a/t)^4`. `A_CF_BASE` recalibrated (2.4e-14 -> 4.0e-14) to keep da/dt = 0.3 mm/yr at a = 2 mm, and `integrate_full` was set to terminate its trajectory once `K_I` reached `K_IH` so post-threshold rates never pollute the growth curve (the second-pass remediation above later replaced `K_IH`-as-rupture with the leak / plastic collapse / `K_IC` limit state).
- **Dormancy penalty is now applied** (was dead code: dormant and active cracks integrated identically), and the reported velocity `v(t)` now uses the same variable-amplitude rate law that advances the geometry (previously ~4x inconsistent).
- Clarified that the "Xing HEDE" model is cited second-hand via the Sun, Zhou & Kang 2021 review (no separate primary Xing reference is bundled).

### Added
- 11 hardening/regression tests (audit-chain tamper detection, seeded reproducibility, timestep convergence, and a lock against the frozen-rate Monte Carlo bug), bringing the suite to **205 tests** (clears the ICS2 QC Gate-3 >200 minimum).

### Fixed (packaging/docs)
- Corrected the `sun_zhou_kang_2021` BibTeX entry in `paper/paper.bib`: it pointed to a burst-capacity paper (IJPVP) but is cited for the NNpHSCC crack-growth model error (COV = 61.2%); now references the Sun, Zhou & Kang combined-model paper in *Journal of Infrastructure Preservation and Resilience* (vol. 2, art. 6), matching the project's `.zenodo.json`.
- Synced the README "Repository Structure" tree with the real module names (removed stale `_v2`/`_v3` suffixes, a non-existent `linkedin/` folder, and the wrong test/visualization filenames); figure count corrected to 9 panels.
- Removed an unresolved `[SOURCE: ...]` tag rendered as prose in the Unityville incident line and attributed both motivating incidents to their official investigating bodies.

### Changed
- Raised the supported-Python floor to **3.11** across the badge, `pyproject.toml` (`requires-python`, classifiers, ruff `target-version`) and `CONTRIBUTING.md`, matching the CI matrix (3.11, 3.12).

## [1.0.1] - 2026-05-13

### Added
- `.zenodo.json` with full Zenodo deposit metadata (creators, affiliation, keywords, references, related identifiers) so the archived release renders a professional citation page.
- DOI badge placeholder and `## How to Cite` section in `README.md` (citation block, BibTeX snippet, concept-vs-version DOI guidance).
- `identifiers:` section, `affiliation: "Independent Researcher"` and ORCID placeholder in `CITATION.cff`; abstract expanded to a full self-contained summary of the 15 coupled mechanisms.

### Changed
- Package version bumped from `1.0.0` to `1.0.1`.
- Citation file `CITATION.cff` and project metadata aligned with the Zenodo deposit so all three sources (GitHub UI widget, Zenodo deposit page, PyPI long description) agree.

### Why this release
- v1.0.0 predated activation of the Zenodo - GitHub integration, so it was never archived to Zenodo. v1.0.1 is the first release that will trigger Zenodo to mint a concept DOI and a version DOI, establishing a permanent citable record of this work.

## [1.0.0] - 2026-05-12

### Added
- Full-physics NNpHSCC simulation package with 15 coupled mechanisms.
- Chen-Sutherby-Xing combined-parameter crack growth law with frequency saturation at `f_crit = 10^-3 Hz`.
- Newman-Raju 3D semi-elliptical crack geometry (coupled `(a, c)` ODEs).
- BS 7910:2019 Annex Q residual stress SIF for as-welded HAZ.
- BS 7910:2019 coalescence rule for adjacent surface cracks.
- Turnbull (1993) crack-tip pH model with Fe2+ hydrolysis and CO2/HCO3- buffering.
- Non-monotonic CP potential model (minimum CGR at -750 mV CSE).
- Microstructure zones: base metal, HAZ, vintage X52 base, vintage X52 ERW seam weld.
- Crack dormancy criterion (Zhao 2017): Stage I to Stage II transition.
- Latin Hypercube Monte Carlo with 8 sampled parameters, post-ILI POD-corrected `a0`.
- Sun, Zhou and Kang (2021) model structural uncertainty (`COV = 61.2%`) as sampled epistemic variable.
- Bayesian particle-filter posterior update from re-inspection events (Straub 2004).
- API 579-1 Level 2 FAD assessment.
- ASME B31.8 / B31.12 MAOP comparison.
- H2 blending K_IH degradation model (Cui 2024).
- Risk-based inspection interval optimizer.
- SHA-256 hash-chained audit log of all runs.
- 11 publication-quality figures and an animated colony GIF.
- Full LaTeX equations reference (`equations.html`).
- 194 unit and integration tests; benchmarks against Faraday law, Tada flat-plate K_I, Weibull POD.

### Tests
- 194 / 194 passing on a clean Python 3.11+ extract.

[1.0.1]: https://github.com/felipearocha/integrity-code-series-week10-nnph-scc/releases/tag/v1.0.1
[1.0.0]: https://github.com/felipearocha/integrity-code-series-week10-nnph-scc/releases/tag/v1.0.0
