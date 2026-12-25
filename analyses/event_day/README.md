# The Galileo comparison on 10 February 2026

This single-day, post hoc experiment asks two questions. Does another final clock product show the E14 forcing used in the CODE case study? With geometry and delivery fixed, does changing only the clock field change the recovery result? The paired simulations are conditional on a chosen roster. They provide no extra independent observation days.

[View the comparison figure](E14_comparison.pdf) · Input manifest (`products.json`) · Independent checks (`../checks/event_day.json`)

## What the products can show

All times are GPS time on day 041 of 2026. A day contains 2,880 potential samples per satellite, including 00:00 and excluding the next midnight. We discard 28 records from GRG at the next midnight. The event lies before the 12:00–16:00 replay.

| Final clock series | Daily Galileo records | E14 samples | E14 at 12:00–16:00 | E11 median (ns / 30 s) | Common-set RMS difference from CODE (ps) |
| --- | ---: | ---: | ---: | ---: | ---: |
| CODE MGEX | 80,640 | 2,880 | 480 | 4.75040 | Reference |
| GFZ OPS | 77,760 | 0 | 0 | 4.75091 | 4.314 |
| ESA MGN | 77,760 | 0 | 0 | 4.75000 | 2.638 |
| CNES/CLS GRG OPS | 80,638 | 2,878 | 480 | 4.75055 | 3.125 |

- GFZ and ESA provide complete clocks for the same other 27 satellites. Both omit E14 in the PRN list and AS records. The GFZ rapid clock and orbit also lack E14. The [GFZ weekly report](https://isdc-data.gfz.de/gnss/products/final/w2405/GFZ0OPSFIN_20260410000_07D_07D_DSC.SUM.gz) records an E14 modelling problem and SP3 removal on day 041 (line 578 of the supplied source version). Its statement concerns the orbit. The clock omission is measured directly. The rapid and orbit samples are 300 s apart and are used only as coverage controls.
- GRG lacks E14 at 09:12:00 and 09:12:30. Increments ending at those epochs and at 09:13:00 are undefined. The last intact GRG increment before the gap and first after it are +14.416 and −13.024 ns relative to 27 peers. We never fill the gap. The 90 s endpoint change from 09:11:30 to 09:13:00, minus the median change of the peers over the same span, is +29.749 ns in CODE and +29.921 ns in GRG. This comparison cannot resolve the precise transition time.
- We difference consecutive 30 s samples, subtract the median peer increment at each step, then take the time median. For E14 the peers are the other 27. For E11 they are the other 26 after excluding E14 and E11. The E14 medians in CODE and GRG are +14.38966 and +14.38941 ns at 07:00–09:00, −13.04539 and −13.04448 ns at 10:00–12:00, and −13.00778 and −13.00541 ns at 12:00–16:00. In the trial window the median absolute difference over 479 paired increments is 0.002104 ns. These medians differ from the fitted phase slopes in Table S22 and the mean-centred state increments in `replay/inputs.csv`.
- The RMS column uses the **same 27 satellites** at all centres. At each of 479 steps we remove their mean increment in each product, difference against CODE and pool 12,933 squared differences. The diagnostic in `common.csv` uses a pair-specific roster, which includes E14 for GRG in the three complete shorter windows. The 28-satellite value should not be substituted in the last column.
- GFZ and ESA cannot corroborate the E14 transition itself. CODE and GRG are distinct analysis-centre products and may share observations or modelling assumptions. A clock-product difference cannot determine a physical clock failure, an operational steering action, a signal reception time or an absolute time-transfer accuracy.

## Sensitivity to the reference satellites

For each 30 s step with both endpoints inside a window, we used each peer in turn as the sole reference. We also removed one peer at a time before computing the median reference. In CODE and GRG, E14 gained time relative to every one of its 27 peers throughout 07:00–09:00 GPS time and lost time relative to every peer throughout 10:00–12:00 and 12:00–16:00. In all four products, E11 gained time relative to each of the 26 peers excluding E11 and E14 in all three windows. Each leave-one-out median gave the same signs. The 948 rows (`results/references/reference_choices.csv`) and their summary (`results/references/reference_sensitivity.json`) reuse the same observations. This check cannot locate the transition inside the GRG gap.

## Paired observer comparison

The three rosters contain 28 satellites (CODE, GRG), 27 excluding E14 (all four products), and 26 excluding E14 and E18 (all four, retrospective service screen). For every fixed roster the runner checks pair order, availability, noise scale, bias, contamination, delivery masks and the observation difference implied solely by the substituted phases. It uses CODE positions and, in the fixed arm, the same broadcast polynomial per satellite. Comparing different rosters also changes the reference mean, graph and noise indexing.

Each product and roster combination has 2 input variants × 5 schedules × 5 cases × 3 repetitions × 12 observer settings. The 18,000 outputs include 1,650 unfiltered CODE controls from the prior experiment and 1,800 screened CODE controls. The direct historical joins use the full keys. Of 12,600 within-roster comparisons against CODE, **11 changed attainment**. Six CODE passes became misses under persistent bias (T2/4 or T2/1) and five CODE misses became passes under mixed stress (T1/4). With 28 satellites there were three changes for GRG. With 27 there were three for ESA. With 26 there were three for GFZ and two for GRG. No nominal run changed attainment. Identical decisions do not imply equal RMSE. The paired results (`results/replay/pairs.csv`) give differences by cell and the audit (`../checks/event_day.json`) lists every discordant key. These dependent comparisons all refer to one selected day.

In nominal T0 the 28-satellite Full OMCO runs miss the criterion for both products with and without the fixed prior. Keeping all histories at one gives 3/3 in each cell. Confirmation relative to the 14:00 anchor takes 1,890–1,980 s without a prior and 5,340–5,550 s with the fixed prior. With a fixed prior 24–31 of the last 100 samples still exceed 5 cm **before** confirmation. No later sample breaches the threshold. This explains the apparent discrepancy between a tail mean above the 5 cm equivalent and successful attainment. All four products give 3/3 in these cells on both reduced rosters. The trajectories in the figure reuse 24 of the runs.

## Reproduce

For a reference-only check, follow [offline assembly](../../README.md#offline-reference-checks), enter `$WORK/study` and run `python -B analyses/event_day/verify.py` and `python -B analyses/event_day/reference_sensitivity.py`. The relative data paths on this page start at `analyses/event_day/` inside that workspace.

For a new comparison of just the seven event-day products, start in the code root. The companion record contributes four GFZ files. Its downloader obtains the CODE, ESA and GRG clocks. The event manifest in `02_Study_Reference/analyses/event_day/products.json` specifies the original names, sizes, sources and SHA-256 digests.

~~~sh
REPO="$PWD"
RECORD="$(cd ../02_Reproducibility_Data_Inputs && pwd)"
WORK=$(mktemp -d)
python -m pip install -r "$REPO/requirements.txt"
python -B "$RECORD/download_restricted_inputs.py" --event-day
python -B "$RECORD/verify_data_package.py" --git-repo "$REPO" \
  --workspace "$WORK/study" --assemble-event-day "$WORK/products"
cd "$WORK/study"
python -B analyses/event_day/products.py --inputs "$WORK/products"
python -B analyses/event_day/reproduce.py --inputs "$WORK/products" --out "$WORK/clocks"
~~~

For an offline comparison, reuse verified originals or provide them in the cache at the paths in `EXTERNAL_INPUTS.csv`. GRG uses anonymous FTP via the Wuhan University IGS mirror. The code in this directory only reads local products.

To repeat the reference check directly from the four final clock files, use the command below. If CODE is already in the study data tree, add `--code "$AST_DATA/raw/external_2026/COD0MGXFIN_20260410000_01D_30S_CLK.CLK.gz"`. The script uses decimal arithmetic and verifies all rows against the supplied files.

~~~sh
python analyses/event_day/reference_sensitivity.py --products "$WORK/products" \
  --out "$WORK/reference-sensitivity"
~~~

For the observer replay, complete the workspace with `python -B "$RECORD/verify_data_package.py" --git-repo "$REPO" --prepare-study "$WORK/study"` after obtaining `--source code igs bkg` from the data record. Set `AST_DATA="$WORK/study/data"`. The replay uses the 4 h Galileo product for 10 February and the required broadcast navigation files. It reuses CODE from the existing data tree if available. From the full study root run

~~~sh
python analyses/event_day/reproduce.py --inputs "$WORK/products" --data "$AST_DATA" \
  --out "$WORK/event-replay" --replay --workers 6
python -m pip install -r requirements-figures.txt
python analyses/event_day/plot.py --results "$WORK/event-replay" --out "$WORK/plots"
~~~

Use a fresh output directory. If an observer replay is interrupted, repeat the same command with `--resume` to check the code, inputs and stored outputs before reusing completed groups. The product-only command requires no 2025 files or observer runs. The second command group assumes the external inputs are already available. It compares the saved numerical fields with the shipped files at absolute tolerance 10⁻⁹ and relative tolerance 10⁻¹⁰ or tighter. The compressed containers themselves need not be byte-identical.

## Data and checks

- `compare.py` reads the RINEX clock header and satellite bias records. Coverage (`results/coverage.csv`), relative increments (`results/focal.csv`), the event (`results/event.csv`), adjacent steps (`results/adjacent.csv`) and the fixed intersection (`results/common_trial.csv`) retain missing values.
- `audit.py` parses the products independently in decimal arithmetic and recomputes all-pair quadratic sums. Its receipt (`results/decimal_check.json`) also records the endpoint changes and GFZ rapid, SP3 and weekly-report checks.
- `replay.py` saves individual outcomes (`results/replay/runs.csv.gz`), summaries (`results/replay/summary.csv`) and reference comparisons (`results/replay/reference_check.json`). `trajectories.py` directly replays Full OMCO and the history intervention for the unfiltered T0 cases and saves 5,760 post-anchor error samples. `verify.py` checks mask identity and verifies the scores using the 5 cm, 15-sample criterion.
- `plot.py` reads derived quantities only. Its diagnostic is separate from Figures 1–10. Original GNSS products are excluded from the code release. See [source credits](../NOTICES.md).
