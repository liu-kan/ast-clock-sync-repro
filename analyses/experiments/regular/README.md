# A critical offset on a regular two-group graph

The CSVs and verification receipts for this section are in `02_Study_Reference/analyses/experiments/regular/` in the companion data record. Use the [experiment guide](../README.md#prepare-the-analysis-directory) to assemble them and run the commands from `$WORK/study/analyses/`.

This is the deterministic example in Theorem 1 and Table S10a. Open the [interactive comparison](../../../docs/recovery.html) to explore the same recurrence. It works offline. The 32-date Galileo experiments use different assumptions and have no fixed analytical cutoff.

## Question and scope

Can two observers with the same initial state and the same exact inputs disagree about a 15-sample hold because only one uses link history? There are two equal groups. One gains and the other loses A/2 ns of phase per 30 s epoch. Each node has *n*<sub>in</sub> neighbours inside its own group and *n*<sub>out</sub> across groups. The graph is fixed, *n*<sub>in</sub> ≥ *n*<sub>out</sub> ≥ 1, all observations arrive on time and all declared uncertainties equal the reference unit. No noise is added. Only cross-group edges can vote, below the required 60% fraction. No reset is artificially disabled.

With *n*<sub>in</sub> = 3 and *n*<sub>out</sub> = 1, the critical A lies between 5.409 and 5.410 ns per epoch with history and between 7.207 and 7.208 without it. At A = 6 only the latter meets the hold. Moving a single contact across the groups at every node, keeping the degree at four, raises the first boundary to between 23.908 and 23.909 ns per epoch. In this symmetric example all within-group residuals are zero, yet the internal contacts affect normalization.

## Run without clock or orbit products

Start in `analyses/` with `AST_PUBLIC` and `WORK` as defined in the [experiment guide](../README.md).

~~~sh
python -B experiments/regular/verify.py --public "$AST_PUBLIC" --out "$WORK/regular"
python -B experiments/regular/check.py --source "$WORK/regular" --save "$WORK/regular/rational.json"
~~~

The threshold calculation itself needs only the Python standard library. These commands compute the scalar brackets and independently check the bundled endpoints.

~~~sh
python -B experiments/regular/verify.py --scalar-only --out "$WORK/regular_scalar"
python -B experiments/regular/check.py
~~~

* `critical.csv` gives the greatest passing and first failing points on a grid with spacing 0.001 ns. A missing upper endpoint means that 24 passes. This is a search limit. At each passing endpoint, `pass_score` bounds the maximum block minimum of 16 *Z*<sub>*k*</sub> / *k*² from below. At each failing endpoint, `fail_score` bounds it from above. Both are strictly separated from one. These scores are dimensionless.
* `observer.csv` has 35 direct network trajectories at 24 nodes and 12 additional controls at 28 nodes. The contact counts and group contrast are held fixed when the group size changes. `history = 1` means the ordinary history rule is on. `history = 0` fixes the multiplier at one. `best_peak_ns` is the minimum of the 226 block maxima. Phase and increment errors in the last columns measure the discrepancy between the network and the scalar solution.
* `report.json` gives the configuration hashes and comparison errors. `rational.json` records the second check. The scripts are [verify.py](verify.py) and [check.py](check.py).

## Why the endpoint checks suffice

In normalized units let E be the difference between the increment errors. Define Z = 1/E² and Y = C Z, where C is the common scale statistic. For A positive, Z starts at (s₀/A)², Y at 360 Z and the cross-group history H at one. Larger Z, Y or H cannot decrease any of their next values. The history update may also be held at one. Larger A starts with strictly smaller Z and preserves that ordering, so the least peak error over all candidate holds increases strictly. At A = 0 both phases remain zero. The full proof is in S14.2a.

One program searches in floating point, then validates each claimed endpoint by propagating both sides with directed decimal rounding. It uses a monotone reciprocal form of the gain and expands the rounded square root by one representable value. A separate implementation evaluates the original gain as a rational function, uses integer square roots and rounds outward on a grid of 10⁻⁴⁴. These programs check the stated constants as written, including the reference unit 0.08339102379953801 ns. Binary arithmetic in the untouched network implementation provides a separate numerical comparison.
