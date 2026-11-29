# Protocol 0E5 result: a five-state testbed

Run 2 on Kaggle 2026-11-28, from commit 2e9c42cf (`docs/protocol_0E5.md` with Addendum 1; run 1 was lost at the session limit and nothing from it was seen). One calibration kernel (100 jobs, no errors) and four design kernels of five seeds. `src/analyze_0E5.py` writes `results/0E5_gate.csv`, `0E5_calib.csv`, `0E5_zones.csv` and `0E5_design.csv`.

## Gates

| rule | value | threshold | prediction | result |
|---|---|---|---|---|
| G-E5a coverage at degree 2 (estimated; true sigma) | 34/100; 33/100 | >= 90 | fails | **fail**, as predicted |
| G-E5b sampled models contradicting the zone map | 0 (360 checks) | 0 | pass | pass |
| G-E5c design: median random / law (bootstrap low) | 1.000 (1.000), 10 pairs from 5 seeds | >= 1.5, low > 1 | pass | **fail**, prediction did not hold |
| R-E5a coverage at degree 3 | 5/100 (true sigma 6/100) | report | below 90 | below 90 |
| R-E5c E4 for comparison (0F-4) | 1.524 (1.286), 40 pairs | report | - | E5 minus E4: -0.52 |

## Calibration

The corrected set does not calibrate E5, even at degree 2. The median lowest reliability is 0.115 at degree 2 (10th percentile 0.047) and -0.43 at degree 3, where all 100 seeds have a non-positive reliability direction. Neither true sigma nor estimated sigma helps. No law was certified on its whole domain, so no region certificate was attempted.

## Design

- **15 of 20 design jobs hit the 6 h per-job limit** and are recorded as errors (seeds 200, 201, 203, 204, 206-210, 213, 215-219), as Addendum 1 says. The 5 that finished (seeds 202, 205, 211, 212, 214) ran 6.1-7.0 h each.
- In those 5, no arm brought either law below 1/20 undecided within 30 added trajectories. Every arm is censored at 31 for both laws, so each ratio is exactly 1, and G-E5c fails on a censored comparison, not because law design was worse.
- Post hoc and descriptive only (5 seeds): the median undecided share after 30 added trajectories was
  - E2S: law design 0.24, D-optimal 0.28, random 0.52, Halton 0.47;
  - E2R: law design 0.38, D-optimal 0.47, random 0.57, Halton 0.53.

  So law design shrank the undecided region most, but at five states and degree 3 the cap is far too low for any arm to reach the target. A larger cap would have needed more compute than the remaining calendar allows.

## Reliability predicts calibration (post hoc, across 0G and 0E5)

`tools/reliability_table.py`, `results/reliability_table.csv`, `figures/fig_reliability.png`. For every system, degree and noise level, coverage of the corrected set is plotted against the median lowest reliability across seeds.
- Every cell with median lowest reliability >= 0.65 covers >= 90/100, except A at 0.5 % noise (reliability 1.0, coverage 82-89). That exception is the smoothing bias found in 0H, which the correction does not address.
- Every cell at 0.35 or below fails: E4 degree 2 at 5 % noise has 0.34 and 85/100, E5 degree 2 has 0.12 and 34/100, and everything near or below 0 is under 40/100.
- This was not a frozen test. It suggests a usable rule for the write-up: compute the lowest reliability before trusting the corrected set, and do not use it below about 0.5. A frozen test of that threshold on fresh systems would be needed before claiming it.

## What changes

- Probability wording does not extend to E5.
- The design question at five states is not answered. The run ran out of trajectories (cap 30) and compute (6 h per job) before any arm decided the law. The design claim stays dropped, as after 0F-4.
