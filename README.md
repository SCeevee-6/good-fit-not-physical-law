# good-fit-not-physical-law

## Project map

This repository contains two connected investigations into what physical laws can be inferred from measurements. The original study asks where data constrain laws in learned dynamical systems. The newer exploratory work asks when hidden physical quantities are identifiable from measurements, when they are fundamentally ambiguous, and which added measurement resolves that ambiguity. The exploratory studies remain grouped under [`exploratory/`](exploratory/) so their separate protocols, assumptions, simulations, and limits remain visible.

- **Data-driven law discovery:** start with [`docs/ROADMAP_v3.md`](docs/ROADMAP_v3.md), the F0 law-zone results, the proof that no method decides a law beyond the horizon ([`docs/law_limit.md`](docs/law_limit.md)) and the audit of published models ([`docs/AU_result.md`](docs/AU_result.md)). The project finds that equally accurate models can disagree about physical laws, especially away from observed states. Its earlier gates also record where counterexample-guided repair fails to improve on grid methods or costs predictive accuracy.
- **Measurement limits and hidden energy flow:** start with [`exploratory/hidden_storage.md`](exploratory/hidden_storage.md). It gives passive circuit realizations with identical terminal behavior and opposite internal energy flow, then characterizes feasible histories for matched delay networks.
- **Resolution limits for integrated measurements:** [`exploratory/local_theorem.md`](exploratory/local_theorem.md) treats local power-sign recovery under bounded rate of change. [`exploratory/mixed_theorem.md`](exploratory/mixed_theorem.md) adds accumulated meter noise and finite readout noise, with an upper bound for adaptive sampling.
- **Tests against recorded data:** [`exploratory/clock_findings.md`](exploratory/clock_findings.md) and the associated protocols evaluate injected signals on chronologically separated public clock and timing-counter records. These are offline injection tests, not new physical interventions.
- **Reproduction:** individual studies document their commands, inputs, frozen protocols, results, and limitations in their respective Markdown files. The original project setup below runs the dynamical-systems research.

The studies are at different evidence stages. Mathematical statements apply only under their stated assumptions. Simulated checks and offline signal injections do not establish experimental validation or publication priority. See each study report for its own assumptions, failed predictions, and next physical tests.

If an equation found from data predicts held-out data as well as the best one, can it still break a physical law it is supposed to obey? How often, where, and what fixes it?

Short answer so far: yes, very often, on simulated data, on real data, and on 21,018 published formulas from a benchmark I did not choose. Of the accurate formulas that 14 symbolic-regression methods published in SRBench, 63% (Feynman) and 56% (Strogatz) break a law that the true formula provably obeys, within twice the sampled range (unit AU). I also proved that this is not a weakness of any one method: beyond a horizon that grows only like (n/sigma^2)^(1/2d), no method can tell from the data whether a law holds, and least squares already reaches that limit (unit L). Building the law into the model's form fixes only the laws that form contains, and can make other laws worse. On systems with two to four variables a dense grid or random sampling finds and fixes what occurs, so an exact solver is not needed for search. Its value is the certificate and the small number of constraints.

Try it: [`docs/demo/index.html`](docs/demo/index.html) is an interactive map of where the data decide a law for a predator-prey model. Click to add measurements and watch the decided region grow; inspect a point to see two models the data cannot tell apart.

Where this goes next is in [`docs/ROADMAP_v3.md`](docs/ROADMAP_v3.md): working out exactly where the data decide whether a law holds, and which new measurement settles the rest. The first map of this (F0) is below.

Every experiment below had its protocol and pass rules committed before it ran. Failed rules stay in the tables.

## Setup in one paragraph

Systems: logistic predator-prey (A), SIR with varying population (B), A with the x^2 term removed from the library (A-mis), Holling type II predator-prey, whose truth is not a polynomial (H), a four-state SEIR (E4), hare-lynx pelt records 1845-1935 (R), and COVID-19 reported cases for 10 countries (E). Models come from sparse regression (STLSQ) over polynomial libraries. "Accuracy-equivalent" means held-out error within 10% of the best candidate. Laws are polynomial sign conditions that are linear in the model coefficients: positivity, trapping region, S' <= 0, R' >= 0, conservation. The checker is z3 with exact rational arithmetic plus a Bernstein branch-and-bound fallback. Repair adds each counterexample as a linear constraint and refits (C). The baselines are structure only (S, for example x' = x h(x, y)), a loop that takes its counterexamples from random sampling (Rnd), and soft penalties on a grid (Soft).

## Results

| unit | what it tested | frozen / run | outcome | doc |
|---|---|---|---|---|
| Pilot | gap, checker, repair, vs ordinary validation | protocol + addenda A-C | REVISE. 42-82% of equivalent models break a law (93-100% A-mis). Checker sound: 0 disagreements in 14,212 cross-checks. Repair 99.25% at median error x0.9993. **Fail:** AIC already ranks violators (AUROC 0.966), and 200 random points catch 97.6% | [pilot_report](docs/pilot_report.md) |
| 0A | witness loop vs structure vs random | 2026-11-08 | withdrawn: the B structure masked a true term | [gate_A](docs/gate_A_result.md) |
| 0A2 | same, corrected B | f996151e | Outcome 3. Counterexamples beat structure (C-S 0.317). Witnesses barely beat random ones (C-Rnd 0.017, 1 of 60) | [gate_A2](docs/gate_A2_result.md) |
| 0B | truth outside the library (H), narrow "needle" violations, 20 seeds | 9f1cf045 | G-B1 pass: 3365/3456 = 0.974 of equivalent H models break a law. G-B2 pass: C repairs 160/160. **G-B3 fail:** 0/3365 natural violations are narrow (smallest volume 0.064), so a sampler finds them. Replication pass | [gate_B](docs/gate_B_result.md) |
| 0R | real series: hare-lynx | frozen 0ad1896c, run fcfb358d | G-R1, G-R2, G-R3 pass. The selected model breaks hare positivity and the trapping law. 45/47 equivalent models break a law, C repairs 47/47. Fits are poor (validation error 0.89 training sd) | [gate_R](docs/gate_R_result.md) |
| taxonomy | which laws structure enforces | from existing runs | Positivity and conservation are enforced by form. Trapping and monotone laws need a check. Structure alone dropped H trapping-law satisfaction from 0.87 to 0.35 | [law_taxonomy](docs/law_taxonomy.md) |
| 0E | real series: COVID-19, 10 countries | 942d55e5 | G-E1 pass (10/10 selected models break a law), G-E2 pass (35/35). **G-E3 fail:** repair costs accuracy (median validation ratio 1.465). The structure that was exact on synthetic SIR leaves B2R open in 24/35 | [gate_E](docs/gate_E_result.md) |
| 0C | robustness: soft penalty, noise, independent sampling | 2109feba | Soft penalty on a dense grid verifies 320/320, same as C, so the loop is not needed at <= 3 states. Outcome 3 holds at 0.5% and 5% noise. 0/2871 accepted models fail 200k-point sampling. At 0.5% noise with a wrong library, repair costs accuracy (1.42-1.49) | [gate_C](docs/gate_C_result.md) |
| 0D | four states (E4) | frozen 3cbcb2e9, run 3641866a | Fine grid 80/80 (5148 rows), loop 69/80 (15 rows), pilot-budget grid 64/80, random loop 51/80, structure 7/80. **R-D1 not supported** (no coverage edge over a grid). C-Rnd grows to 0.225 | [gate_D](docs/gate_D_result.md) |
| S1 | Navier-Stokes closure energy test | frozen, not run | side track, parked | [protocol_S1](docs/protocol_S1.md) |
| F0 | where the data decide a law (zones over all equally good fits) | exploratory, no gates | Away from the data almost every law is undecided (hare-lynx 100%, SEIR 99%). Certified share is higher near data (SIR 0.58 vs 0.17). A refuted zone appears only when the truth is outside the library (Holling 0.35). A larger library decides less (A: 0.33 at degree 2, 0 at degrees 3 and 4) | [F0_result](docs/F0_result.md) |
| 0F | confidence set over all equally good fits: calibration, exact region certificates, real series, horizon bound, measurement design | frozen 01a24e87, addenda 1-3 at 04350905 | Calibrated on 2- and 3-state systems (coverage 92-96% at 95%); **fails on the 4-state system** (0/100). 93/93 region certificates verified exactly. COVID at degree 2: a quarter of each law domain refuted. The horizon bound holds at 680,000/680,000 points but is one-sided. **Design gate fails** (median ratio 1.42, needed 2); law design roughly halves trajectories only where the law starts fully undecided | [gate_F](docs/gate_F_result.md) |
| T | proofs for the horizon bound (item 7) and its open points | frozen c94c85d9, addendum 9dbe3826 | All 7 checks pass. Exact zone probabilities with the noise written in, a closed-form horizon bracket that grows like (n/sigma^2)^(1/2d), a finite horizon whenever the library degree is above the law's, and a projected lower bound that cuts the gap to the exact value from 2.4-2.9x to 1.1-1.4x | [law_horizon](docs/law_horizon.md) |
| 0G | bias-corrected set for noisy states (corrected-score estimate) | frozen 115fdf22 | E4 at degree 2 now calibrated (95/100, was 0/100); no loss on A and B (90-97). **Degree 3 still fails** (2/100). Hare-lynx: every law undecided, so the 0F refutation does not survive. COVID degree 2 refuted share 0.15 (0F 0.25) | [gate_G](docs/gate_G_result.md) |
| 0H | is A's under-coverage at 0.5 % noise smoothing bias? | frozen f86d577c | Yes. Removing the filter bias gives 97/97/99 covered (base 81/86/93). The bias grows about 12x relative to the set from 2 % to 0.5 %. A narrower filter (15) gives 92-96, not adopted | [gate_H](docs/gate_H_result.md) |
| R2 | tighter lower bound on the 0F-3 horizon rays (post hoc) | frozen 2c70484f | Bound holds at 680,000/680,000 points and cuts the gap to the true horizon 2-4x. **Censoring prediction held in only 2 of 10 cells** | [horizon_posthoc](docs/horizon_posthoc.md) |
| S1 | Navier-Stokes Galerkin closure, energy stability (protocol of 2026-11-08) | Addendum 1 at 46f63f2d | Gates pass (budget 2.4e-10). No linear closure is energy-stable at K = 1, 2, 3, as predicted: the subgrid scales are the only energy source for the resolved modes | [S1](docs/S1_result.md) |
| S1b | where the data decide the closure's energy law | frozen 7b87805d | Dissipation refuted at 100 % of observed states at K = 3 (75 % K = 2; **25 % at K = 1, prediction failed**), undecided off the data | [gate_S1b](docs/gate_S1b_result.md) |
| 0E5 | five-state SEIR: calibration and measurement design | frozen de1f37de, run 2e9c42cf | **Calibration fails** (34/100 at degree 2, predicted: lowest reliability 0.12). **Design censored**: 15/20 jobs hit the 6 h limit, and the other 5 stayed undecided at the cap under every arm. Post hoc, coverage tracks the lowest reliability across all systems | [gate_E5](docs/gate_E5_result.md) |
| L | does any method decide a law beyond the horizon? | frozen 3282a79 | No. Proved: the best possible error of any rule's verdict at a state is Phi(-mu0 / sqrt K), least squares attains it, and a rule that is never confidently wrong must abstain there. So the horizon (n/sigma^2)^(1/2d) holds for every method. Checks L1-L3 pass (six rules, all at or above the bound). **D1 failed:** ensemble SINDy was not overconfident (agreement 0.7); ridge and a Gaussian process were, wrong on the twin system in 98.5-100% of datasets | [law_limit](docs/law_limit.md) |
| AU | outside audit: SRBench's published models (14 methods, 116 Feynman formulas, 14 Strogatz ODE right-hand sides) against laws the true formula provably obeys | frozen a85ce58, Addendum 1 a10b5a2 | P1 held: **63% of accurate Feynman models and 56% of accurate Strogatz models break a law** within twice the sampled range (every method 29-88%). P4, P5 held. **P2 failed:** sign laws break outside the data, but monotone laws break inside it too (23%). **P3 failed narrowly:** R^2 warns only weakly (AUROC 0.72); model size warns strongly (0.83). Even six-nines models break a law 30-37% of the time | [AU_result](docs/AU_result.md) |

![Share of accuracy-equivalent models that break a law, by noise and by model size (pilot).](figures/fig4_gap.png)

*Pilot. Left: share of accuracy-equivalent models that break a law, by noise level, for all candidates and for parsimonious ones. Right: the share rises with the number of terms beyond the true model.*

![Counterexample-guided repair in the pilot: success, constraint rows and accuracy cost.](figures/fig3_ceg_repair.png)

![Law zones: where the data certify, refute or leave a law undecided (F0).](figures/fig_F0_zones.png)

*F0. a-d: the half-width of x' over all equally good fits (grey scale, log10) with the training data in black and each law's domain coloured by zone (blue certified, orange refuted, grey undecided). e: share of each law domain in each zone at the lowest library degree. f: certified share over the whole domain and near the data.*

![0F: calibration, certified share and measurement design.](figures/fig_0F.png)

*0F. a: calibration statistic per seed (1 is exact; coverage at 95 % nominal above each column). b: certified share of the law domains under the Rashomon set (R) and the confidence set (C), 2 % noise. c: trajectories added until a law is settled, per seed and arm (31 = not settled by the cap of 30).*

*Pilot repair. Counterexample-guided repair (CEG) fixes almost every violator with a few constraint rows. A dense grid needs about 300-450 rows. Random points at the same row budget fix 10-27%. The median accuracy cost is nil.*

![Audit of SRBench's published models: share of accurate models that break a law, by domain factor and by method, and one example.](paper/figures/fig_AU.png)

*AU. (a) Share of accurate, non-exact published models with a verified law violation against the domain factor k (1 = the data box). (b) The same at k = 2 by method. (c) AFP's formula for F = YAx/d fits the data to R^2 = 1.0 and gives F = -213 at a point within a factor 2 of the sampled ranges, where the true force is +0.0125.*

## What I take from it

1. A good fit is not evidence that a law holds. This held in every system, both real series, and for every one of the 12 SRBench methods with enough accurate models.
2. The violations are where there is no data. On hare-lynx the positivity witnesses are on the faces of the state box and the trapping witness is at hare = 5, while the smallest observed values are 0.03 and 0.11. On COVID the data sit in a corner of the simplex (I <= 0.0154, S >= 0.89). This is the thread ROADMAP_v3 follows.
3. Structure enforces exactly the laws it contains. If it excludes the truth it can make other laws worse (H trapping law, COVID B2R and B1S).
4. On 2-4 state systems the search part is easy. Random sampling and dense grids catch natural violations. The exact checker earns its place through certificates, through far fewer constraint rows (24 times fewer than the pilot-budget grid and over 300 times fewer than the fine grid at four states), and at four states through beating random counterexamples.
5. Repair is cheap only when the fit is good. It cost accuracy on COVID and at low noise with a wrong library.
6. Beyond the horizon the data cannot decide a law for any method (unit L). A method that answers confidently there is answering from its prior. In the audit, accuracy was a weak warning and size a strong one, but even six-nines models and the smallest formulas broke laws, so a law has to be built in or checked.

## What this does not show

- Real-data fits are poor: validation error above 1 training sd in 8 of 10 countries.
- The COVID panel is 10 correlated series from one pandemic, with 35 equivalent candidates in total.
- Synthetic systems have at most four states.
- The horizon band (ROADMAP_v3 item 7) is now proved, along with exact zone probabilities under exact regressors. The closed-form radius is a bracket, not a point prediction, and it does not cover the errors-in-variables case (E4).
- The exploratory branch adds mathematical theorems about law identifiability and measurement limits. They do not yet constitute a general theorem for all physical systems, and the original law-zone research remains open.
- The audit's laws are the sign and the direction of change of each true formula on a box, plus non-negativity of populations, not every law of each system. Its shares are lower bounds (a model with no violation found is not proved clean), and models whose published string does not reproduce the method's own predictions are left out (all of MRGP and FEAT).
- The 0F confidence set loses calibration when noise in the regressors dominates. The corrected set (0G) fixes this for the 4-state system at degree 2, but not at degree 3. A at 0.5 % noise fails for a different reason, smoothing bias (0H).

## Layout

| path | what |
|---|---|
| `src/` | systems and laws (`systems.py`), library and STLSQ (`lib.py`, `sindy.py`, `pool.py`), checkers (`verify.py`, `bern.py`, `bern_nd.py`), oracle (`oracle.py`), repair (`ceg.py`), one script set per protocol (`gate_a*.py`, `gate_b.py`, `needles.py`, `real_r.py`, `real_e.py`, `robust.py`, `dimtest.py`, `run_0*.py`, `analyze_0*.py`); the audit (`audit_parse.py`, `audit_interval.py`, `audit_problems.py`, `audit_check.py`, `run_AU.py`, `analyze_AU.py`) |
| `docs/` | protocols, results, roadmaps (v3 is current, v2 and v1 kept as history) |
| `results/` | per-job JSON and summary CSVs for every run |
| `data_raw/` | hare-lynx pelts (CRAN tsibbledata 0.4.1), JHU CSSE COVID files with sha256 in `docs/protocol_0E.md` |
| `tools/` | Kaggle launcher (`kaggle_launch.py`, `kaggle_0*.py`), GitHub push (`gh_push.py`), checks (`check_holling.py`, `check_mask.py`, `check_lawmap_math.py`), `law_table.py` |
| `tests/` | checker tests on hand-built good and bad models |

## Run

```
conda env create -f environment.yml
conda activate ceg-ode
python tests/test_verifier.py
python tools/check_lawmap_math.py          # identities used in ROADMAP_v3
python tools/kaggle_launch.py push D <commit> <kaggle_user> test   # any protocol: B, R, E, C, D
python tools/kaggle_launch.py status D <kaggle_user>
python tools/kaggle_launch.py fetch D <kaggle_user> <dir>
python src/analyze_0D.py
python tools/check_law_limit.py            # unit L checks (45 s)
python tools/fetch_AU_data.py              # audit inputs: SRBench results, PMLB metadata and Strogatz data
python src/run_AU.py mine && python src/run_AU.py gate && python src/run_AU.py parse 2 && python src/run_AU.py laws 2
python src/analyze_AU.py && python paper/make_audit_fig.py
```

Heavy runs go to Kaggle CPU kernels, which pull the frozen commit from this repo. Gate thresholds are compared as exact fractions. `src/savgol_np.py` replaces `scipy.signal`, which was blocked on the machine this was developed on.
