# Roadmap v3: where the data decide the law

Date: 2026-11-26. This replaces `docs/ROADMAP_v2.md` for planning. v2, v1 and their addenda stay as history, and every result under them stands. Each new unit gets a frozen protocol before its first run, as before.

## Why change direction

The v2 program answered its questions, and the answers mostly cut against the method it started from:

- Good fits break laws everywhere (pilot G1, G-B1 0.974, G-R2 45/47, G-E2 35/35).
- On 2-4 state systems random sampling and dense grids find and fix what occurs (G-B3 fail, 0C soft penalty 320/320, 0D fine grid 80/80). The exact loop is not needed for search there.
- The violations sit where there is no data (hare-lynx witnesses on the box faces and at hare = 5; COVID data in the corner I <= 0.0154, S >= 0.89 of a simplex the laws are posed on).

The third point is the useful one. If the data say nothing about a region, then whether a fitted model obeys a law there is decided by the fitting procedure, not by the data. Repairing one model does not address that. The better question is which statements about a law the data actually support.

## New question

Given a dataset and a model class, at which states do *all* models that fit the data equally well obey a law, at which states do they all break it, and where can the data not tell? Which new measurement shrinks the third region fastest? How far from the data does the third region start?

## The core objects

Notation: phi(u) is the library evaluated at state u, Theta the library matrix on the data, xi the stacked coefficients, r(xi) the (generalised) residual sum of squares, xi_hat its minimiser on a given support, G = Theta' W Theta.

1. **Data-consistent set.** E = {xi : r(xi) <= tau}, an ellipsoid (xi - xi_hat)' G (xi - xi_hat) <= eps with eps = tau - r(xi_hat). There are two thresholds:
   - Rashomon: tau = (1 + delta) r(xi_hat), delta = 0.1, which matches "accuracy-equivalent" in every earlier gate. Its width does not shrink with n (check 5).
   - Confidence: tau = r(xi_hat) + sigma^2 chi2_{p, 1-alpha}. Its width shrinks like n^-1/2. Savitzky-Golay derivatives have correlated noise, so W comes from the known filter covariance (generalised least squares), not the identity.
2. **Pointwise law bounds.** A law at u is a(u)' xi >= -tol, with a(u) polynomial in u. Over E:
   min, max of a(u)' xi = a(u)' xi_hat -/+ h(u),  h(u) = sqrt(eps K(u)),  K(u) = a(u)' G^-1 a(u).
   (Cauchy-Schwarz. Check 1.)
3. **Three zones.** Let m(u) = a(u)' xi_hat + tol.
   - Certified: m(u) >= h(u). Every equally good model obeys the law at u.
   - Refuted: m(u) + h(u) < 0 (the largest value over E is still below -tol). Every equally good model breaks it at u.
   - Undecided: everything else.

   Refutation is pointwise. "Every model breaks the law somewhere" is weaker and is not what this zone means.
4. **Region certificate.** "Certified on all of D" is the polynomial system m(u) >= 0 and m(u)^2 - eps K(u) >= 0 for all u in D. It has degree 2 deg a, and the existing z3 / Bernstein checker decides it. This is where the exact checker becomes necessary: a grid of points cannot certify a continuum of models over a continuum of states.
5. **Selection does not break it.** With an absolute threshold tau, the full-library set contains every sparse model with r <= tau, so one certificate on the full library covers every STLSQ support (check 2). The price is a wider set when library columns are nearly collinear.
6. **One more measurement.** Adding a data row f changes K by a rank-one update: K_new(u) = K(u) - (a(u)' G^-1 f)^2 / (1 + f' G^-1 f) (check 3). The effect of any candidate measurement on the whole zone map is therefore cheap to compute. That gives measurement design aimed at a law, not at the coefficients.
7. **Law horizon.** Take a single-equation law, a(u) = phi(u), with a full degree-d library and data inside a centrally symmetric convex set K with gauge g(u). Then K(u) is the inverse Christoffel function of the data, and for g(u) >= 1:

   sqrt(eps / n) T_d(g(u)) <= h(u) <= sqrt(eps) N T_d(g(u)),  N^2 = sup over K of K(v).

   The lower side uses p(x) = T_d(l(x)), with l a supporting linear functional, as a test polynomial. The upper side uses the Chebyshev extremal property along the line through u. Check 6 confirms both on a disk (the upper side is tight at the boundary, and the lower side is loose by about 5x in K). Laws that couple equations through a function V, such as trapping, scale this by |grad V(u)|^2. Since T_d(g) grows like (g + sqrt(g^2 - 1))^d / 2, the half-width grows exponentially in d outside the data. The horizon is where h(u) overtakes |m(u)|.

   What I still need to prove or settle:
   - (i) the statement with the noise model written in, as a closed-form horizon radius in sigma, d, n;
   - (ii) whether a library degree above the degree of the law's margin always gives a finite horizon;
   - (iii) a version for libraries that are not full degree (A-mis).

All six numerical checks are in `tools/check_lawmap_math.py`, with output in `results/check_lawmap_math.txt` (ALL_OK True on 2026-11-26).

## Gates

Draft thresholds. The binding values go into `docs/protocol_0F.md` and are frozen before any 0F run.

| gate | question | pass rule (draft) | if it fails |
|---|---|---|---|
| G-F0 | implementation | on synthetic runs, every violating point found by sampling models inside E lies outside the certified zone: 100% | bug, stop |
| G-F1 | calibration of the confidence set (A, B, E4, truth in library) | share of runs with xi_true in E >= 0.90 at alpha = 0.05, over >= 100 runs per system | drop probability wording, keep the Rashomon version |
| G-F2 | real series (0R, 0E): how much the data decide | report certified / refuted / undecided shares of each law's domain. Prediction stated in advance: undecided share >= 1/2 of the law domain and <= 1/5 inside the data hull | descriptive, reported either way |
| G-F3 | horizon (A, B, H, E4 over noise x degree x n) | measured horizon along rays within the proved two-sided band in >= 95% of rays. If a closed-form radius is proved by the freeze: median abs log(measured / predicted) <= log 1.25 | report the band only |
| G-F4 | design: new trajectories chosen for the law vs random starts, space-filling starts and D-optimal starts | trajectories needed until the undecided share of D is < 1/20. Median ratio random / law-design >= 2 with paired bootstrap lower end > 1, and law-design no worse than D-optimal on median. Cap 30 trajectories | drop the design claim |
| G-F5 | COVID retrospective, not gating | map from the early window vs later data: did later states land in zones that were certified, and did the refit agree? | exploratory only |

A measurement in G-F4 is a short trajectory from a chosen initial condition, sampled like the original data. Nobody can measure a derivative at an arbitrary state, but in a lab system or a simulation one can choose where to start.

## Work units

| unit | scope | output | where |
|---|---|---|---|
| F0 | zone maps for stored fits (A, B, H, E4 samples; hare-lynx primary; 10 COVID countries), Rashomon version only, no thresholds | maps plus undecided shares, used to set the 0F design | local, small |
| 0F protocol | write and freeze `docs/protocol_0F.md`: noise model and W, tau, alpha, domains, design arms, gate thresholds | frozen commit | local |
| 0F-1 | G-F0, G-F1 | calibration tables | Kaggle |
| 0F-2 | G-F2 on 0R and 0E stored fits | real-data zone tables and figures | Kaggle |
| 0F-3 | G-F3 sweep | horizon vs band | Kaggle |
| 0F-4 | G-F4 design comparison | trajectories-to-decision table | Kaggle |
| T | proposition 7 written out in full, then (i)-(iii) | `docs/law_horizon.md` with proofs and the numerical checks they rely on | by hand, checked by script |
| E5 (optional) | five-state system with a simplex checker for 5 variables | does law-design's edge grow with dimension? | Kaggle |

## Calendar

Target: project finished on 2027-01-15. Results freeze on 2027-01-03, so the last two weeks are write-up only.

- Nov 26 to Nov 30: F0 (done, see `docs/F0_result.md`), then write and freeze protocol 0F.
- Dec 1 to Dec 10: 0F-1 (G-F0, G-F1) and 0F-2 (real series) on Kaggle. Write out proposition 7 in full.
- Dec 11 to Dec 22: 0F-3 (horizon) and 0F-4 (design) on Kaggle. Work on (i), the closed-form radius.
- Dec 23 to Jan 2: robustness addenda, (ii) and (iii) if time. E5 only if every gate above is done.
- Jan 3: results freeze. Nothing new gets run after this date.
- Jan 4 to Jan 15: figures, write-up, preprint, repo cleanup. Finished on Jan 15.

## Kill rules

- G-F0 fails: stop and fix before anything else runs.
- G-F1 fails even with the filter covariance: probability claims are dropped, and the Rashomon version carries the project.
- G-F4 fails: the result is the zone map and the horizon, without a design claim.
- Proposition 7 does not hold in some case the checks did not cover: say so, keep the counterexample, and narrow the statement.

## What carries over

- The checker (z3 plus Bernstein, `bern_nd.py`), the laws, the testbeds, both real series, the Kaggle runners and the freeze discipline.
- The v2 results become the motivation and the control set. The law taxonomy is one section. 0C and 0D are the evidence that pointwise search is easy here, and the region certificate in item 4 is what search cannot do.
- Not continued: more gates on loop vs grid vs random at 2-4 states. S1 (Navier-Stokes closure) stays parked.

## Derivations I should be able to do without notes

Items 2, 3, 5 and 6, and both sides of the bound in item 7.

## Prior work to read and position against

All of these need confirming against the papers before they are cited:

- Data informativity for analysis and control (van Waarde, Eising, Camlibel, Trentelman), which works with the set of all systems consistent with the data.
- Dissipativity verification for polynomial systems from noisy data with SOS (Martin and Allgower, arXiv 2008.03231).
- Christoffel-Darboux kernels for data analysis (Lasserre, Pauwels, Putinar).
- Optimal design and the Kiefer-Wolfowitz equivalence theorem, the baseline for G-F4.
- Rashomon sets (Semenova, Rudin, Parr).
- Uncertainty in sparse model discovery (ensemble SINDy, Fasel et al.; Bayesian SINDy, Hirsh et al.).
- Counterexample-guided learning (Chang, Roohi, Gao; Abate et al.).
- Constrained SINDy (Loiseau and Brunton; Kaptanoglu et al.).

What I claim as mine has to survive that reading: law zones for discovered equations, the region certificate over the whole consistent set, the horizon bound, and design aimed at deciding a law, tested on synthetic systems and two real series.

## Addendum 1 (2026-11-26): F0 result and changes to the 0F draft

F0 is in `docs/F0_result.md`. It changes the draft gates as follows, before anything in 0F is frozen:

- The confidence set is the main object of 0F. The Rashomon set (factor 1.21 on the residual sum of squares) is reported next to it. F0 showed the Rashomon set is wide: stored models use at most 71 % of its half-width.
- G-F4 is restricted to laws with a positive true margin (A2, H2, B2S, B2R, E2S, E2R). Zero-margin face laws can only be certified where h < tol, which F0 shows the data rarely allow, and structure handles them anyway.
- When the data lie on an invariant set, the law domain is restricted to that set. For COVID this is S + I + R = 1, where the library matrix has rank 6 of 10 at degree 2.
- New item for T: "a refuted zone implies the truth is not in the library, if the law holds" is immediate from the definitions. F0 saw refuted zones only for H and COVID. How often a wrong library shows no refuted zone (A-mis shows none) is a G-F2 measurement.
- 0F fixes the set definition for real series: training data only, as in F0. Validation-selected models outside that set are reported, not dropped.

## Addendum 2 (2026-11-27): 0F result

0F is in `docs/gate_F_result.md`.
- G-F0 and G-F3 pass. G-F1 passes on A and B and fails on E4.
- G-F2: the hare-lynx prediction held and the COVID one did not.
- G-F4 fails, so the design claim is dropped (kill rule). The description that law design halves trajectories where a law starts fully undecided is kept as a description.

What is left before the 2027-01-03 freeze:
- T: write out item 7 with proofs (`docs/law_horizon.md`). Add the observation from 0F-3 that the lower side is what limits the horizon. Look for a tighter lower bound (the worst test polynomial, not T_d along one functional).
- A bias-corrected (errors-in-variables) estimator to fix E4 calibration, as a new frozen unit if attempted. If it is not done, the probability wording stays limited to A and B at 2 %.
- E5 is dropped. Not enough time, and 0F-4 showed nothing for it to build on.
- Figures and write-up from Jan 4.

## Addendum 3 (2026-11-27): unit T

Item 7 is written out with proofs in `docs/law_horizon.md`, frozen at c94c85d9 before its checks ran. All 7 checks pass, plus the H4b addendum.
- (i) With exact regressors and Gaussian noise the zone probabilities are exact: P(certified) = Phi(z - sqrt q), P(refuted) = Phi(-z - sqrt q), with z = mu / sqrt K. Combined with the band this gives a closed-form horizon bracket, T_d^-1(R / sqrt N2) <= g_med <= T_d^-1(R), R = mu0 sqrt(n) / (sigma sqrt q). The radius grows like (n / sigma^2)^(1 / (2d)).
- (ii) Yes: a library degree above the margin's degree always gives a finite horizon, with an explicit (loose) radius. With equal degrees it depends on the top-degree signal-to-noise ratio.
- (iii) For a library that is not full degree, the degree that counts along a direction is its line degree. For A-mis on the prey axis this is 1.
- The tighter lower bound asked for in Addendum 2 is the Christoffel function of the data projected onto one direction. No data-free test polynomial beats T_d(l) (Lemma 2).
- Not done: applying Corollary 6 to the 0F-3 runs. They used the errors-in-variables set and their data are already seen, so it can only be a labelled post-hoc section.

Left before the 2027-01-03 freeze: the optional bias-corrected E4 unit, then figures and write-up from Jan 4.

## Addendum 4 (2026-11-28): 0G result

0G is in `docs/gate_G_result.md` (frozen 115fdf22, run on Kaggle the same day).
- G-G1, G-G2 and G-G3 pass. E4 at degree 2 calibrates under the corrected-score set (95/100, from 0/100), with no loss on A and B. Probability wording now covers A, B and E4 at degree 2, at 2 % noise.
- E4 at degree 3 still fails (2/100), as predicted. Some directions have reliability near or below 0 there.
- Real series: hare-lynx becomes fully undecided, so the 0F refutation there does not survive. COVID at degree 2 keeps a smaller refuted zone (median 0.153 from 0.247).

Left before the 2027-01-03 freeze: figures and write-up from Jan 4. No further units are planned.

## Addendum 5 (2026-11-28): side tracks

Run at the user's request after 0G, each with its own frozen protocol or note.
- 0H (`docs/gate_H_result.md`): smoothing bias is why A under-covers at 0.5 % noise. Removing it with an oracle gives 97 / 97 / 99 covered of 100 at degrees 2 / 3 / 4, against 81 / 86 / 93. A window of 15 instead of 21 gives 92-96, but that was not adopted, since it was seen first.
- R2 (`docs/horizon_posthoc.md`, post hoc): the projected lower bound from `docs/law_horizon.md` Theorem 4 holds on all 680,000 points of the 0F-3 rays. It cuts the gap to the true horizon 2-4 fold. Censoring fell by half in only 2 of 10 cells, against my prediction of all.
- Circuit example (`docs/example_circuit.md`): identical port behaviour and opposite internal energy flow, as the opening example of the write-up.
- Read-budget note (`docs/readbudget_link.md`): the exploratory m^3 / m^4 scaling belongs to slope-bounded law classes. In a fixed library the cost is mu0^-2, so it says nothing about 0F-4.
- S1 (`docs/S1_result.md`): the Navier-Stokes Galerkin protocol from 2026-11-08, now run. All gates pass, and no linear closure is energy-stable at K = 1, 2, 3, as predicted, because the forcing lies outside every truncation.
- S1b (`docs/gate_S1b_result.md`): over the closure set, the dissipation law is refuted at every observed state at K = 3 (75 % at K = 2, 25 % at K = 1, where my prediction failed), and undecided almost everywhere else.
- E5 (`docs/protocol_0E5.md`): run 1 was lost at the Kaggle session limit, and run 2 is in progress (Addendum 1 there).

## Addendum 6 (2026-11-29): E5 result

`docs/gate_E5_result.md`. G-E5a fails as predicted (34/100 at degree 2; lowest reliability 0.12). G-E5b passes. G-E5c fails against my prediction: 15 of 20 design jobs hit the 6 h limit, and in the other 5 every arm was censored at the cap. Post hoc, across 0G and 0E5, coverage of the corrected set tracks the lowest reliability: >= 0.65 gives >= 90/100 except where smoothing bias acts (A at 0.5 %), and <= 0.35 fails. All side tracks are now done. What remains is the write-up from Jan 4. Results freeze 2027-01-03.

## Addendum 7 (2026-12-11): units L and AU

Two units added after Addendum 6, each with a frozen protocol, both before the 2027-01-03 freeze.

- L (`docs/law_limit.md`, frozen 3282a79). The question a reviewer would ask of the horizon: is it a property of my confidence set, or of the data? It is the data's. Theorem 9: for any decision rule, the worst-case error of its verdict on a law at u is at least Phi(-mu0 / sqrt K(u)), and least squares attains it. Corollary 10: the decidable radius of every method lies in the same bracket as Corollary 6 with z_beta in place of sqrt q, so it grows like (n / sigma^2)^(1/2d) whatever the method. Proposition 11: a rule that is never confidently wrong must abstain beyond the horizon, and the pointwise zone rule meets that bound at both ends. Checks L1-L3 pass. D1, my prediction that ensemble SINDy would be confidently wrong there, did not hold; ridge and a Gaussian process were.
- AU (`docs/protocol_AU.md`, frozen a85ce58, Addendum 1 a10b5a2; `docs/AU_result.md`). Every earlier test used my systems and my STLSQ fits. AU audits the 69,088 models that SRBench (NeurIPS 2021) published for 14 symbolic-regression methods on 116 Feynman formulas and 14 Strogatz ODE right-hand sides, against laws mined from each true formula and proved by interval arithmetic. Of the 21,018 published strings that reproduce the truth on the data box, 63% (Feynman) and 56% (Strogatz) of the non-exact ones break a law within twice the sampled range (P1 held); every method with 30 or more models is at or above 29% (P4 held); 4.3% of the exact ones do (P5 held). P2 failed: sign laws break outside the data, monotone laws also inside it. P3 failed narrowly: R^2 has AUROC 0.72 for violation, model size 0.83.

What this changes for the write-up: the audit becomes the opening evidence (a problem on public work, at scale), the horizon theory explains it, and Theorem 9 says why no method can fix it from data alone. The zone map and the certificate are the tools that follow.
