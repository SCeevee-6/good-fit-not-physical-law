# AU result: an outside audit of published discovered equations

Date: 2026-12-11. Protocol `docs/protocol_AU.md`, frozen at a85ce58, Addendum 1 (procedure only) at a10b5a2. Law stage run from a10b5a2: 21,018 models, all four levels, 796 s on 2 CPUs. Outputs: `results/AU_laws_1_1p5_2_4.csv.gz` (one row per model, law and level), `results/AU_summary.json`, `results/AU_shares.csv`, `results/AU_methods.csv`, figure `paper/figures/fig_AU.png` (`paper/make_audit_fig.py`).

## Short answer

Most accurate formulas that SRBench's 14 methods published break a law that the true formula provably obeys, within a factor of 2 of the sampled range: 63% of the Feynman models and 56% of the Strogatz models, and between 29% and 88% for every method. Even models with R^2 of 0.999999 on the data do it 30-37% of the time. Three of my five predictions held. The one about *where* failed in a useful way: sign laws break almost only outside the data, but monotone laws break inside it too.

![Audit of SRBench's published models](../paper/figures/fig_AU.png)

*(a) Share of accurate-but-not-exact models with at least one verified violation, against the domain factor k (1 is the data box). Error bars: 95% intervals from a bootstrap over problems; 8,252 Feynman models on 71 problems and 717 Strogatz models on 9 problems at k = 2. (b) The same share at k = 2 by method, with the number of models. (c) The most accurate model with a verified sign violation at k = 2 (chosen by that rule): AFP's formula for Feynman II.38.3, F = YAx/d, along the segment from the centre of the data box to the violation.*

## Gate AU0

PASS. The true formulas show no verified violation in 1,366 law checks, and 320 of 320 planted violations are found, all 320 planted models being accurate.

## Populations

21,018 published models reproduce the truth on the data box (R^2 >= 0.999): 19,468 Feynman and 1,550 Strogatz. On problems with at least one law at k = 2, population A (accurate, not marked exact by SRBench) has 8,252 Feynman models on 71 problems and 717 Strogatz models on 9 problems, and population X (exact) has 5,246. One law check timed out (counted nowhere), and 2,797 accurate models are on problems with no provable law.

## Predictions

| | rule | value | result |
|---|---|---|---|
| P1 | share of population A with a violation at k = 2, tau = 0.01, >= 0.25 in each group | Feynman 0.630 (5,197 of 8,252), Strogatz 0.562 (403 of 717) | held |
| P2 | share at k = 1 <= a quarter of the share at k = 2, same models | Feynman 0.415 against 0.630, Strogatz 0.418 against 0.562 | **did not hold** |
| P3 | R^2 separates violators from the rest with AUROC <= 0.70 | 0.723 (5,600 violators, 3,369 not) | **did not hold** (narrowly) |
| P4 | every method with >= 30 models has a share >= 0.10 | 12 methods; lowest AIFeynman 0.289 (246 of 850) | held |
| P5 | exact models (population X): share <= 0.05 | 0.0425 (223 of 5,246) | held |

## Where the violations are (descriptive)

Share of law checks in population A with a verified violation, by law type and level:

| group | law | k = 1 (data box) | k = 1.5 | k = 2 | k = 4 | k = 2 at tau = 1 |
|---|---|---|---|---|---|---|
| Feynman | SIGN (f keeps its sign) | 0.063 | 0.218 | 0.302 | 0.363 | 0.132 |
| Feynman | MONO (f rises or falls with v_i) | 0.231 | 0.395 | 0.462 | 0.533 | 0.367 |
| Strogatz | MONO | 0.351 | 0.414 | 0.500 | 0.513 | 0.412 |
| Strogatz | FACE (populations stay non-negative) | 0.198 | 0.207 | 0.216 | 0.227 | 0.123 |

- **Sign laws break outside the data.** Inside the data box 6.3% of sign checks fail at the 1% tolerance, and 0.5% fail by more than the formula's typical size. At k = 2, 30% fail, and 13% by more than its typical size.
- **Monotone laws break inside the data too.** 23% of Feynman monotone checks fail inside the data box, and 15% get the derivative wrong by more than its typical size. When a variable has a weak effect on the formula, a fit with R^2 >= 0.999 does not pin down the direction of that effect, even where there are data. This is the reason P2 failed.
- At k = 2, the worst point of 242 of the 14,226 violated sign and monotone checks lies inside the data box. The rest lie outside, where the violations are largest (median worst normalised value -102 at k = 2 against -7.7 at k = 1, over violating Feynman models).
- Every one of the 80 problems that have both a law at k = 2 and at least one model in population A (71 Feynman, 9 Strogatz) has at least one accurate published model that breaks a law.

By tolerance (population A): at k = 2 the share is 0.654 / 0.630 / 0.595 (Feynman) and 0.603 / 0.562 / 0.526 (Strogatz) at tau = 0 / 0.01 / 0.1, so the result does not hinge on the tolerance.

## What predicts a violation (descriptive)

| | share with a violation at k = 2 |
|---|---|
| Feynman, R^2 in [0.999, 0.9999) | 0.827 (2,547) |
| Feynman, R^2 in [0.9999, 0.99999) | 0.713 (2,235) |
| Feynman, R^2 in [0.99999, 0.999999) | 0.547 (1,163) |
| Feynman, R^2 >= 0.999999 | 0.373 (2,307) |
| Strogatz, R^2 >= 0.999999 | 0.295 (61) |
| smallest quarter of models (3-20 nodes) | 0.219 (2,273) |
| largest quarter (74 nodes and more) | 0.922 (2,224) |
| trained at target noise 0 / 0.001 / 0.01 / 0.1 | 0.495 / 0.497 / 0.674 / 0.752 |

Model size separates violators from the rest with AUROC 0.833, better than R^2 (0.723) or SRBench's own test R^2 (0.762). Smaller formulas break fewer laws, but even the smallest quarter breaks one 22% of the time.

By method (k = 2): SBP-GP 0.883 (631 models), GP-GOMEA 0.810 (1,521), BSR 0.688 (77), EPLEX 0.678 (1,023), Operon 0.671 (1,925), gplearn 0.670 (294), FFX 0.630 (184), AFP_FE 0.547 (896), AFP 0.498 (653), DSR 0.486 (220), ITEA 0.419 (695), AIFeynman 0.289 (850). Intervals are in `results/AU_methods.csv`. MRGP and FEAT contribute no models at all: none of their published strings reproduced the truth on the data box with R^2 >= 0.999 (see the fidelity note in the protocol).

## A worked example

Feynman II.38.3 is F = YAx/d with every variable sampled in [1, 5]. AFP, trained without noise, published

    F = (Y x / d) (A - Y d / (x^18 (e^Y - 0.326)^18)).

The second term is at most 7.6e-7 on the data box, so the formula matches the truth to R^2 = 1.0 in double precision, and SRBench does not count it as exact. At (Y, A, d, x) = (0.5, 0.5, 10, 0.5), each variable within a factor of 2 of its sampled range, the formula gives F = -213, where the true force is +0.0125. A term that is invisible in the data decides the sign of the force outside it. That is Theorem 9 of `docs/law_limit.md` in a symbolic-regression class: two formulas that the data cannot tell apart, which disagree about the law.

## Exact models

223 of the 5,246 models that SRBench counts as symbolic solutions break a law at k = 2 (369 monotone, 54 sign and 1 face checks; ITEA 85 models, GP-GOMEA 74). SRBench decides exactness after rounding constants to three digits, which can hide a small extra term. P5 held, so this does not suggest a fault in my checker. It does mean "exact" in a benchmark score is not the same as "obeys the laws of the true formula".

## What I take from it

1. On a benchmark I did not choose, with models I did not fit, a good fit is still not a physical law. Most accurate published formulas break a law of the true formula within twice the sampled range, for every one of the 12 methods with enough models.
2. "The violations sit outside the data" was too simple. Sign laws do behave that way. Monotone laws on weakly identified variables break inside the data too. Both cases follow the theory: what decides a law is its margin compared with what the data pin down, and distance from the data is one way for that margin to lose.
3. Accuracy is a weak warning and size a strong one, but no threshold on either makes the problem go away: 30-37% of six-nines models and 22% of the smallest formulas still break a law.
4. Theorem 9 says no method can avoid this from the data alone beyond the horizon. A law has to be built into the model's form, or checked before the formula is trusted outside its data. The checker here is cheap enough to run on every published model (21,018 models in 13 minutes on two CPUs).

## What this does not show

- The laws are the sign and the direction of change of the true formula on a box, and non-negativity of populations. They are not every physical law of each system, and a Feynman formula is not a dynamical system.
- A model with no violation found is not proved to obey its laws, so every share is a lower bound.
- The audited object is the published string. Where SRBench's string does not reproduce a method's predictions (MRGP, many SBP-GP and FEAT models, Operon's 3-decimal constants) the model is left out, so some methods are under-represented, and MRGP and FEAT are absent.
- Problems whose true formula is not finite on the grown box (relativistic factors, poles) drop out at that level: 89 of 116 Feynman problems are finite at k = 2, and 73 of those have a provable law.
- The models come from SRBench's 2021 runs with their time budgets and settings. A method run differently could do better or worse.
