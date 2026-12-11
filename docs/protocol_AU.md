# Protocol AU: an outside audit of published discovered equations

Date: 2026-12-10. Frozen before any law was checked on any published model. Results go in `docs/AU_result.md`. Changes after the freeze go in dated addenda at the end of this file.

## Why

Every earlier unit used systems and data I chose and models I fit myself with STLSQ. A fair question is whether the gap between a good fit and a physical law comes from those choices. SRBench (La Cava et al., "Contemporary symbolic regression methods and their relative performance", NeurIPS 2021 Datasets and Benchmarks) published every model that 14 symbolic-regression methods produced on 130 problems with known true formulas: 116 formulas from the Feynman Lectures on Physics and the 14 right-hand sides of 7 two-state ODEs from Strogatz's book. I did not choose the problems, the methods, their settings or the models. This protocol checks those published models against laws that the true formula provably obeys.

It also tests `docs/law_limit.md` from the outside. Theorem 9 says that beyond the horizon no method can learn whether a law holds from the data. If that is the right picture, accurate models from methods that do not build the law in should break laws often, and mostly outside the data.

## Inputs

- SRBench `results/ground-truth_results.feather` (github.com/cavalab/srbench, Git LFS), sha256 `ec4d843c511d957d3f97f2497045d94b71da4095da486eab4d1cfad4ef0a73ad`, 79,038,794 bytes. 69,088 rows: 61,577 Feynman and 7,511 Strogatz. Methods: AFP, AFP_FE, AIFeynman, BSR, DSR, EPLEX, FEAT, FFX, GP-GOMEA, ITEA, MRGP, Operon, SBP-GP, gplearn. Target noise 0, 0.001, 0.01 and 0.1. Up to 10 seeds per method, problem and noise level.
- For each problem, the PMLB metadata (github.com/EpistasisLab/pmlb): the true formula and, for Feynman, the sampling range of every variable. For the 14 Strogatz problems, the PMLB data files (400 states each).
- `tools/fetch_AU_data.py` downloads all of them into the cache folder and prints their hashes.

## What is audited

Each row's published `symbolic_model` string. It is parsed with SRBench's own parser (`clean_pred_model` in `experiment/symbolic_utils.py`), copied into `src/audit_parse.py` with three changes:

1. No `round_floats` and no `simplify`. SRBench's step rounds every constant to 3 significant digits and sets constants below 1e-4 to zero. That can delete a small high-order term, which is exactly what matters outside the data. I audit the model as published.
2. log10 is log base 10 (SRBench maps it to the natural log).
3. Every log and every non-integer power takes the absolute value of its argument, as the protected primitives of most of these methods do. This can only remove violations.

In the search (`src/audit_check.py`), points within 1e-3 of a pole of the model or of a zero of a log argument are excluded, so a protected division or log cannot create a violation.

## Domains

`src/audit_problems.py`. The data box B1 is the stated sampling range of each variable (Feynman) or the range of each state in the data (Strogatz). The domain B_k grows it by a factor k. A variable that is a physical magnitude (every Feynman variable, Strogatz concentrations and populations, the glider's speed) goes to [lo / k, hi * k], or [0, hi * k] if lo = 0. Any other variable (angles, positions) goes to centre +- k times the half-width. Levels k = 1, 1.5, 2 and 4. **k = 2 is the primary level**: from half the smallest to twice the largest value of every physical magnitude. A problem enters level k only if an interval branch-and-bound proves its true formula finite on B_k.

## Laws

Mined from the true formula on each domain before any model is checked, and kept only where the interval prover (`src/audit_interval.py`, at most 40,000 boxes) proves a strict sign:

- SIGN: f > 0 on B_k (law f >= 0), or f < 0 (law f <= 0).
- MONO_i: df/dv_i > 0 on B_k (law df/dv_i >= 0), or < 0.
- FACE_i: for the six Strogatz equations whose state is a population or a concentration (bacres, lv, predprey), f_i >= 0 on the face v_i = 0 with the other state in [0, its upper end on B_k]. That is what keeps the state non-negative. The truth is 20 and 10 there for bacres and exactly 0 for lv and predprey.

`results/AU_mined_laws.json` holds every law, committed with this protocol:

| group | level k | truth finite on B_k | problems with a law | SIGN | MONO | FACE |
|---|---|---|---|---|---|---|
| Feynman | 1 | 113 | 98 | 91 | 326 | 0 |
| Feynman | 1.5 | 93 | 76 | 71 | 244 | 0 |
| Feynman | 2 | 89 | 73 | 68 | 236 | 0 |
| Feynman | 4 | 86 | 64 | 59 | 208 | 0 |
| Strogatz | 1 to 2 | 13 | 9 | 0 | 10 | 6 |
| Strogatz | 4 | 13 | 9 | 0 | 9 | 6 |

## Accuracy and populations

R^2 of the parsed model against the noiseless true formula on the data box: 4,096 uniform points in B1 for Feynman (seeded per problem), the 400 data states for Strogatz. The model must be finite at all of them. **Accurate** means R^2 >= 0.999, SRBench's own accuracy threshold.

- Population A, accurate but not exact: accurate, and SRBench's `symbolic_solution` is False.
- Population X, exact: accurate, and `symbolic_solution` is True (equal to the truth up to an added constant or a constant factor, after SRBench's rounding).

## Violations

For each model, law and level: the search in `src/audit_check.py` (2,048 scrambled Sobol points, log-uniform for magnitudes spanning a factor of 4 or more, every corner, 512 points on faces, bounded L-BFGS-B from the five lowest points), then the best point is evaluated with mpmath at 60 digits. A derivative law uses central differences in the search and mpmath's high-precision derivative for the check. The law quantity is divided by its scale, the RMS of the truth's law quantity over the data points. A **verified violation at tolerance tau** is a point in the domain, clear of the guards, with normalised value below -tau. The primary tolerance is tau = 0.01 (1% of the law quantity's typical size). I also report tau = 0 and 0.1.

A model violates at level k if any of its laws at level k has a verified violation. A model with none found is not proved to obey its laws, so every share is a lower bound.

## Gate AU0 (implementation)

Run on the true formulas only, before the audit.

- (a) The truth itself shows no verified violation at tau = 0.01, over every law at every level.
- (b) Planted violations: for every law at k = 2, the truth minus a degree-12 bump that changes the formula by at most 0.1% of its RMS on the data box, signed to break that law outside B1. At least 95% must be flagged at tau = 0.01.
- (c) Every planted model is accurate (R^2 >= 0.999).

If AU0 fails, stop and fix it before the audit.

## Predictions (stated before any published model was checked)

- **P1 (the gap).** In population A at k = 2 and tau = 0.01, the share of models with at least one verified violation is >= 0.25, for Feynman and for Strogatz separately.
- **P2 (where).** For both groups, the same share at k = 1 (inside the data box) is at most a quarter of the share at k = 2. Both shares are computed on the same models (population A models of problems with at least one law at both levels), each level with its own laws.
- **P3 (accuracy does not warn).** Within population A at k = 2 (both groups together), R^2 on the data box separates violators from non-violators with AUROC <= 0.70.
- **P4 (not one bad method).** Every method with at least 30 models in population A at k = 2 has a violation share >= 0.10.
- **P5 (exact models).** In population X at k = 2 and tau = 0.01, the violation share is <= 0.05.

Reported without a pass rule: shares by law type, method, noise level, level k and tolerance; model size against violation; how far outside the data box the witnesses lie; worked examples.

## Statistics

Shares get 95% intervals from a cluster bootstrap over problems (2,000 resamples, seed 20261210). AUROC is the Mann-Whitney statistic, with R^2 as the score for "no violation". Thresholds are compared as exact fractions of counts.

## Work done before the freeze

Before this commit I ran the law miner and gate AU0 on the true formulas, and ran the parser and the accuracy filter on all 69,088 published models to debug the parser. Their outputs are listed below. No law was checked on any published model before this commit.

- AU0: PASS, run again with the final code just before this commit. Truth: 0 verified violations in 1,366 law checks. Planted: 320 of 320 found; all 320 planted models accurate. (`results/AU_gate.json`)
- Parser and accuracy filter (`results/AU_parse.csv.gz`). To save time, each string is first evaluated with numpy under the same protected semantics, and a model whose R^2 there is below 0.99 (it cannot reach 0.999) is not parsed into sympy (status `ok_numeric`). On 260 sampled models the numpy and sympy values of R^2 agreed to 7e-12 and no accurate model was skipped.

| group | rows | parsed (sympy or numpy) | parse errors | accurate | accurate, not exact (A) | accurate, exact (X) | A on problems with a law at k = 2 | X on those |
|---|---|---|---|---|---|---|---|---|
| Feynman | 61,577 | 61,457 | 120 | 19,468 | 13,389 | 6,079 | 8,253 | 4,987 |
| Strogatz | 7,511 | 7,511 | 0 | 1,550 | 1,086 | 464 | 717 | 259 |

Parse errors by method: MRGP 35, AFP_FE 19, AIFeynman 19, EPLEX 18, AFP 14, SBP-GP 6, GP-GOMEA 3, Operon 3, BSR 1, FEAT 1, gplearn 1 (97 syntax errors, 13 complex or infinite constants, 5 divisions by zero, 4 timeouts, 1 unknown symbol).

Agreement with SRBench's own accuracy call at target noise 0 (its test-set R^2 >= 0.999 against my R^2 >= 0.999 on the data box): both 4,984; SRBench only 2,325; mine only 44; neither 7,769. The 2,325 are mostly MRGP (916), SBP-GP (443), FEAT (377), GP-GOMEA (207), Operon (189) and BSR (94). I looked at the reason on samples. MRGP's printed models do not reproduce its predictions (a known problem that SRBench's own parser comments on). Operon prints constants to 3 decimals and SBP-GP to 6, and some SBP-GP models multiply a printed `-0.000000` by constants near 1e12, so the published string is not the fitted model. For SBP-GP, reading `aq` as the analytic quotient reproduced accuracy for 49 of 120 sampled models against 16 of 120 for plain division, so the analytic quotient is kept. **So population A is defined by the published string, not by SRBench's score: a model is audited only if its published formula itself fits the truth on the data box.** Methods whose strings often fail to reproduce their own predictions contribute fewer models, and I report counts by method.

## What this will not show

- The models are what SRBench's runs produced, with SRBench's time budgets and settings. A method run differently could do better or worse.
- The laws are qualitative properties of the true formula (its sign and the direction it changes in each variable on a box) and the non-negativity of populations. They are not every physical law of each system, and a Feynman formula is not a dynamical system.
- Strogatz problems are single equations fitted to derivative data, as in SRBench, not whole systems fitted from trajectories.
- A model with no violation found is not proved to obey its laws.

## Addendum 1 (2026-12-11, procedure only, before any law result was looked at)

The first launch of the law stage processed 500 models in 283 s, which projected to more than 3 hours. A profile on six models showed 95% of the time in the L-BFGS-B refinement, which evaluates the model one point at a time with numerical gradients. I stopped the run and deleted its partial output without opening it. Two changes, both to how hard the search works, not to what counts as a violation:

1. The refinement around each of the five lowest sampled points is now a vectorised shrinking-box search: three rounds of 256 random points in a box around the current best, with half-widths 10%, 3% and 1% of each side (in log coordinates for the variables that are sampled log-uniformly). It replaces bounded L-BFGS-B.
2. The 60-digit check runs only when the best point's float value is below zero. A point with a non-negative value cannot be a violation at any tolerance, so its float value is recorded instead.

Gate AU0 was run again with this search and still passes (truth: 0 violations in 1,366 checks; planted: 320 of 320 found). The search is now about 45 times faster, so all four levels run in one pass. A weaker search could only find fewer violations, so the shares stay lower bounds.
