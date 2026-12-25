# Sensitivity of the offline recovery criterion

The CSVs and verification receipts for this section are in `02_Study_Reference/analyses/experiments/criteria/` in the companion data record. Use the [experiment guide](../README.md#prepare-the-analysis-directory) to assemble them and run the commands from `$WORK/study/analyses/`.

**Question.** Do the effects of removing the adaptive edge history or changing the phase-difference interval depend on a particular error tolerance or hold length? This is an exploratory reanalysis of trajectories already included in S21–S22. There is no new sample, tuning or operational specification.

## Design

Keep the 32 Galileo dates, three repetitions, rules for satellite inclusion, prior, assigned errors, graph, delivery and estimator fixed. Only the offline scoring rule changes. Use the same 240 samples from epochs 240 through 479 inclusive. Time tags are 30 s apart.

- For a hold window of *L*<sub>hold</sub> samples, compute the maximum of the centred network phase RMSE in each consecutive window of that length. Retain the minimum of those maxima, in ns. A trajectory passes exactly when this number is at most the tolerance. A later violation is possible.
- Cross *L*<sub>hold</sub> = 5, 15, 30 samples with tolerances of 1, 2 and 4 times the fixed reference scale. These are 2.5, 5 and 10 cm of equivalent vacuum light travel. A hold from first to last sample spans 120, 420 or 870 s. The original score uses the middle level in both dimensions. No score uses errors from before epoch 240.
- Recheck every primary decision and each last-100-sample mean against the original result rows. Keep signs, spatial patterns, dates and repetitions separate. Use integer counts within each row. Do not treat repeated runs on one date as independent evidence.

| Inputs and intervention | Groups | Outputs per group |
|---|---:|---:|
| Full product, geometry only, raw or fixed prior, with or without adaptive history | 4 | 96 |
| Same full product, subtract a prior from E14 or E11 only, adaptive history | 2 | 96 |
| Service screen with fixed prior, nominal geometry or T1/1, adaptive history | 2 | 96 |
| Same screen and prior, geometry, imposed magnitudes 4, 8, 12, 16, 20 and 24 ns per 30 s, with or without adaptive history, both signs and three spatial patterns | 12 | 576 |
| Same screen and prior, T2/1, nominal, phase step or mixed stress, original or 3–20-sample increment rule | 6 | 96 |

The 26 groups contain 8,256 repeated outputs. The initial scoring exercise used 8 and 24 ns per 30 s. The final replay covers the entire six-level grid on the geometry schedule, including the transition region. Both analyses are exploratory. The full-product and service-screen rows use different rosters. Only compare interventions on matching inputs.

## Reproduce

Set `AST_PUBLIC`, `AST_DATA` and `AST_NAV` as in the [experiment guide](../README.md). From `analyses/` use a fresh output directory.

```bash
python -B experiments/criteria/rescore.py --out "$WORK/score" --workers 4
python -B experiments/criteria/check.py --source "$WORK/score"
```

To audit the supplied tables without products, external packages or simulator execution use `python -B experiments/criteria/check.py`. Reference rows are read from `experiments/results/` in the assembled study. To use a full independent rerun instead, add `--results /path/to/full-run` to both commands.


## Data

- `errors.csv.xz`, a lossless XZ-compressed CSV readable with Python’s standard library, retains the centred network phase RMSE in ns at each epoch from 240 through 479. Join using `date, rep, arm, pattern, A`. The last two fields specify the spatial pattern and signed amplitude for the imposed offsets, and are empty and zero for the remaining groups.
- `scores.csv` records the last-100-sample mean and minimum peak at each hold length. H1 sets all history multipliers to one while retaining instantaneous robust weights. The `long` groups use only gaps of 3–20 epochs to update the increment.
- `summary.csv` counts attainments. The field `t2_h15` gives the primary criterion. The integer after `t` multiplies the reference scale and the integer after `h` counts hold samples. All counts include three repetitions on each of 32 dates.
- `report.json` compares each individual decision to its parent result. The standard-library audit computes the length of the longest consecutive run below or at the tolerance. It also checks the minimum peaks, mean tail errors and the available subsequent-exceedance flags.
- The [paired display](../../../docs/hold.html) compares settings on matched rows. Selecting a date restricts the comparisons to one product window. The displayed tolerance range is 0.5 to 20 cm. Counts include observations outside the plotted range.

The minimum peak is nondecreasing with the required window length, because each longer window contains shorter windows. The status of a run can change over the whole rectangle of 2.5–10 cm and 5–30 samples exactly when it qualifies at 10 cm for 5 samples and fails at 2.5 cm for 30 samples. The report also gives the largest 30-sample minimum peak among the original successes and the smallest 5-sample minimum peak among the original misses by schedule. These are descriptive separation bounds on observed trajectories.

The optional `--resume` flag reuses completed shards from the same program paths. Use a fresh folder whenever input bytes, software or settings differ. Results here are outside the main 24-stage replay and use exactly the same base and derived inputs.
