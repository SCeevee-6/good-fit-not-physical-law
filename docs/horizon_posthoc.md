# Unit R2 result (post hoc): the projected lower bound on the 0F-3 rays

Run on Kaggle 2026-11-28 from the frozen commit 2c70484f (`docs/protocol_0F3b.md`): 80 jobs, no errors. `src/analyze_0F3b.py` writes `results/0F3b_gate.csv` and `results/0F3b_horizon.csv`. Post hoc throughout: the rays and the 0F-3 results were seen before.

## Checks

| check | value | result |
|---|---|---|
| projected bound below the exact h^2 at every band point | 0 violations in 680,000 | pass |
| 0F-3 censoring counts reproduced | 680 of 680 rows | pass |

So Theorem 4 holds on the stacked errors-in-variables set as well, and the rays are exactly the 0F-3 rays.

## Censoring and tightness

| system, degree | censored share, T_d(l) bound -> projected | prediction (<= half) | median log(g_lower / g_true), T_d(l) vs projected |
|---|---|---|---|
| A, 2 | 0.889 -> 0.725 | did not hold | 0.035 vs 0.009 |
| A, 3 | 0.752 -> 0.567 | did not hold | 0.154 vs 0.072 |
| A, 4 | 0.530 -> 0.002 | held | 0.697 vs 0.175 |
| B, 2 | 0.897 -> 0.801 | did not hold | 0.213 vs 0.063 |
| B, 3 | 0.673 -> 0.249 | held | 0.847 vs 0.460 |
| H, 2 | 0.869 -> 0.717 | did not hold | 0.015 vs 0.005 |
| H, 3 | 0.822 -> 0.641 | did not hold | 0.065 vs 0.019 |
| H, 4 | 0.552 -> 0.384 | did not hold | 0.131 vs 0.048 |
| E4, 2 | 0.844 -> 0.710 | did not hold | 0.676 vs 0.404 |
| E4, 3 | 0.808 -> 0.621 | did not hold | 0.626 vs 0.266 |

- The projected bound is much tighter on every system and degree. Where a bracket closes, the lower bound's crossing moves 2 to 4 times closer to the true crossing (in log gauge).
- The censoring prediction held in 2 of 10 cells. Censoring falls everywhere, but in 8 cells by less than half. A ray stays censored if either end of the bracket fails to cross by g = 8. In many rays the margin |m| stays above even the exact h up to g = 8, and then no lower bound can close the bracket. I did not record the true crossing beyond g = 8, so that explanation is not checked.
- What the write-up can say: the projected bound replaces the T_d(l) bound as the lower side of the band. It is tighter, and its remaining gap to the true horizon is a factor of exp(0.005) to exp(0.46) in gauge.
