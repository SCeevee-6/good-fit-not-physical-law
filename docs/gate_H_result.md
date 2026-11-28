# Protocol 0H result: smoothing bias is why A under-covers at 0.5 % noise

Run on Kaggle 2026-11-28 from the frozen commit f86d577c (`docs/protocol_0H.md`): 200 jobs, no errors. `src/analyze_0H.py` writes `results/0H_gate.csv` and `results/0H_calib.csv`.

## Gates

| rule | value | threshold | result |
|---|---|---|---|
| G-H1 oracle coverage at 0.5 %, degrees 2 / 3 / 4 | 97 / 97 / 99 | >= 90 each | pass |
| G-H2 base coverage at 0.5 %, degrees 2 / 3 / 4 | 81 / 86 / 93 | < 90 at one or more | pass |
| G-H3 median bias noncentrality at 0.5 % vs 2 % | 1.95 vs 0.16, 2.07 vs 0.17, 2.37 vs 0.18 | ratio >= 4 at each degree | pass (about 12x) |

So the deterministic filter bias explains the low-noise under-coverage. Removing it with the oracle brings coverage to nominal at every degree. Its size relative to the set grows about 12-fold as the noise drops from 2 % to 0.5 %, because the bias stays fixed while the set shrinks.

## All arms (coverage of 100)

| arm | 0.5 %, degree 2 / 3 / 4 | 2 %, degree 2 / 3 / 4 |
|---|---|---|
| base (window 21) | 81 / 86 / 93 | 96 / 96 / 97 |
| oracle | 97 / 97 / 99 | 96 / 95 / 95 |
| known sigma | 81 / 86 / 92 | 95 / 95 / 96 |
| window 15 | 92 / 95 / 96 | 96 / 97 / 95 |
| window 31 | 10 / 12 / 19 | 88 / 89 / 87 |

- Known sigma changes nothing, so the noise estimate is not involved.
- A narrower window (15) brings 0.5 % coverage to 92-96 without the oracle and costs nothing at 2 %. A wider window (31) makes the bias far worse.
- The protocol said no window is adopted after seeing these numbers. Window 15 is therefore a descriptive result. Using it as the default would need its own frozen run on fresh seeds.

## What changes

- The open limit in `docs/gate_G_result.md` (A at 0.5 %) has an answer: smoothing bias, as guessed there, now tested.
- 0F item 3 called smoothing bias negligible at 2 %. That still holds (median noncentrality 0.16-0.18), but it is not negligible at 0.5 %.
- The probability wording stays A, B and E4 at degree 2 at 2 %. With the standard window, A at 0.5 % is still excluded.
