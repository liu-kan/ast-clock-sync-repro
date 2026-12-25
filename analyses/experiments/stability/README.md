# Residual stability in Figure 8

The CSVs and verification receipts for this section are in `02_Study_Reference/analyses/experiments/stability/` in the companion data record. Use the [experiment guide](../README.md#prepare-the-analysis-directory) to assemble them and run the commands from `$WORK/study/analyses/`.

This check uses the nominal T0 cases from the 24-hour study. They cover six dates, three constellations, eleven methods and a single realization in each cell. All 198 trajectories also belong to the original 2026 campaign. Selecting the cases changes no estimator or input. A recording function reads each state only after estimation.

## Definition and independent calculation

At each sample take the estimated phase minus the reference and remove its mean across satellites. Use the last 1,440 samples at 30 s intervals. This is a relative synchronization residual. It excludes common clock motion by construction.

Let *m*<sub>τ</sub> be the averaging time in 30 s steps (τ = 30*m*<sub>τ</sub> s). At each starting sample, form the means of three consecutive, adjacent, length-*m*<sub>τ</sub> intervals. Take the first mean minus twice the second plus the third. The RMS over starting samples and satellites, divided by √6, is the time deviation (TDEV) in ns. This implementation uses a cumulative sum of phase. The original helper instead sums the second differences. The overlapping Allan deviation (OADEV) uses the second differences of phase at separation *m*<sub>τ</sub>, with the appropriate time and unit conversion.

The process repeats after adding a common phase of 50 sin(0.004 *k*) + 0.05 *k* ns to every node error, with *k* counting from zero in the last 12 hours. The change is introduced after estimation. This checks the metric only. It does not simulate a physical clock disturbance.

- Individual results (`per_run.csv`) give the two measures and their differences from the original calculations for eight averaging times.
- Means by date (`date_means.csv`) average three constellation results. Summary (`summary.csv`) gives the mean and the lowest and highest date means for each estimator and averaging time. The range describes the six dates. It gives no confidence level.
- Verification (`receipt.json`) summarizes differences from the helper, from the published aggregate and from the common-phase check.

For 7,200 s the 12-hour segment yields 721 overlapping terms per satellite and two disjoint blocks of three intervals. Neither count estimates the effective degrees of freedom.

## Reproduce

To recalculate the published means from the supplied run records with only the Python standard library, use the [experiment guide](../README.md) to set `AST_PUBLIC` and `WORK`, then run `python -B experiments/stability/check.py --public "$AST_PUBLIC"`. This checks membership and averaging. Repeat estimation with the next command to check individual state calculations.

Set `AST_PUBLIC` and `AST_DATA` according to [the experiment instructions](../README.md). The required inputs are the 18 processed 24-hour products.

```bash
python -B experiments/stability/verify.py --out "$WORK/stability" --workers 2
```

The optional `--resume` flag is for interruptions when the inputs and program have not changed. The checker uses the base campaign as provided. The randomized-compound repair concerns a different subset and is never used in this calculation.
