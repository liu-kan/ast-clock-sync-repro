# Post-freeze and supplementary analyses

The baseline and 2026 protocols were frozen before these analyses. This directory contains the randomized compound-generator repair, post hoc input and history interventions, deterministic two-group and finite-window checks, recovery-criterion rescoring, and the 10 February 2026 four-centre clock-product comparison. Run the commands on this page from the **repository root** using Python 3.11 or later with assertions enabled. Original satellite products and prepared trajectories are obtained separately.

## Verify the bundled results

~~~sh
python src/verify_analyses.py
python analyses/event_day/verify.py
python analyses/event_day/reference_sensitivity.py
python analyses/experiments/src/check_results.py --public .
python analyses/experiments/regular/check.py
python analyses/experiments/stability/check.py --public .
python analyses/experiments/criteria/check.py
~~~

These seven checks use only the Python standard library. The first verifies exact byte digests in [`SHA256SUMS`](SHA256SUMS) across the distributed checkout (excluding the index file itself), checks `prior_sensitivity/results/SHA256SUMS`, and verifies the ten vector PDFs and three offline HTML pages against [`checks/figure_sources.json`](checks/figure_sources.json). Local working directories outside the manifest are ignored.

Install [`requirements.txt`](../requirements.txt) before running the numerical contrast and frozen-summary verifiers:

~~~sh
python -m pip install -r requirements.txt
python analyses/audit/validate_contrasts.py
python src/reproduce_2026_statistics.py --compare-frozen
~~~

`validate_contrasts.py` reconstructs the nine Table S18 contrasts using the repaired compound disturbance (bad-state exit probability 1/10 with entry probability 1/90), whereas `reproduce_2026_statistics.py --compare-frozen` verifies the original frozen study tables.

## Replay and component guides

| Topic | Documentation and files |
| --- | --- |
| Full replay from official GNSS products | [Experiment replay guide](experiments/README.md), input digests in [`checks/input_sources.json`](checks/input_sources.json) and header inventory in [`checks/product_headers.csv`](checks/product_headers.csv) |
| Galileo E14 and E11 on 10 February 2026 | [Four-centre comparison](event_day/README.md), [comparison plot](event_day/E14_comparison.pdf) and receipt [`checks/event_day.json`](checks/event_day.json) |
| Theorem 1 critical boundary on regular graphs | [Two-group calculation](experiments/regular/README.md) and [interactive model](../docs/recovery.html) |
| Criterion rescoring and 24 h residual TDEV | [Hold criterion sensitivity](experiments/criteria/README.md), [interactive explorer](../docs/hold.html) and [residual stability](experiments/stability/README.md) |
| Figure data sources | [Renderer inputs](checks/figure_sources.json), [compound-repair overlay](experiments/results/overlay/) and [Figure 10 tables](experiments/results/) |
| Galileo Open Service screening sources | [2025 status notes](experiments/sources/status25.md), [2026 status notes](experiments/sources/status26.md) and [`NOTICES.md`](NOTICES.md) |

For full numerical replay from the GNSS products (Zenodo input data record or provider downloads; see [Input data](../README.md#input-data)), change to `analyses/` and follow [`experiments/README.md`](experiments/README.md).

## Print, interactive, and diagnostic figures

~~~sh
python -m pip install -r requirements-figures.txt
python src/render_figures.py --suite all --engine both --formats pdf png --dpi 600 --out build
python src/test_figures.py
python analyses/event_day/plot.py --out build/event_day
~~~

The unified renderer builds the 10 study figures, 7 diagnostic figures and the three offline HTML pages under `build/`. The single-day 10 February comparison plot (`E14_comparison.pdf`) is rendered separately by `analyses/event_day/plot.py`.
