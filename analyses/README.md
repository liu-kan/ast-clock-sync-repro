# Post-freeze and supplementary analyses

The baseline and 2026 protocols were frozen before these analyses. This directory contains the randomized compound-generator repair, post hoc input and history interventions, deterministic two-group and finite-window checks, recovery-criterion rescoring, and the 10 February 2026 four-centre clock-product comparison.

## Choose the verification scope

Run `python -B src/verify_analyses.py` from the checkout to check the indexed code and published graphics. All commands below start in the **assembled study root**. Follow [Input data](../README.md#input-data) to create it. The code repository carries [the code index](SHA256SUMS) and [two data index digests](DATA.sha256). The companion record supplies the catalogs, analysis tables, checks, source notes and acquisition utility.

### Public reference checks

Use the [reference workspace](../README.md#offline-reference-checks) for these checks. The first six commands use only the standard library. Install requirements.txt (`../requirements.txt`) for the two statistical programs.

~~~sh
python -B src/verify_analyses.py --require-reference
python -B analyses/event_day/verify.py
python -B analyses/event_day/reference_sensitivity.py
python -B analyses/experiments/regular/check.py
python -B analyses/experiments/stability/check.py --public .
python -B analyses/experiments/criteria/check.py
python -B analyses/audit/validate_contrasts.py
python -B src/reproduce_2026_statistics.py --compare-frozen
~~~

`validate_contrasts.py` reconstructs the nine Table S18 contrasts with the repaired compound disturbance (bad-state exit probability 1/10 and entry probability 1/90). `reproduce_2026_statistics.py --compare-frozen` uses the original frozen tables.

### Full checks

Complete [local preparation](../README.md#prepare-the-full-study) before checking the selected navigation records, event-day increments, service-screen details or all 28 renderer inputs. The builder checks the 166 original inputs and 134 locally prepared NPZs separately. The first command below checks both the public tables and the six local tables. The second validates the numerical results.

~~~sh
python -B src/verify_analyses.py --require-data
python -B analyses/experiments/src/check_results.py --public .
~~~

## Replay and component guides

| Topic | Documentation and files |
| --- | --- |
| Full replay from official GNSS products | [Experiment replay guide](experiments/README.md), input digests in `checks/input_sources.json` and header inventory in `checks/product_headers.csv` |
| Galileo E14 and E11 on 10 February 2026 | [Four-centre comparison](event_day/README.md), [comparison plot](event_day/E14_comparison.pdf) and receipt `checks/event_day.json` |
| Theorem 1 critical boundary on regular graphs | [Two-group calculation](experiments/regular/README.md) and [interactive model](../docs/recovery.html) |
| Criterion rescoring and 24 h residual TDEV | [Hold criterion sensitivity](experiments/criteria/README.md), [interactive explorer](../docs/hold.html) and [residual stability](experiments/stability/README.md) |
| Figure data sources | Renderer inputs (`checks/figure_sources.json`), `experiments/results/overlay/` and `experiments/results/` |
| Galileo Open Service screening sources | 2025 status notes (`experiments/sources/status25.md`), 2026 status notes (`experiments/sources/status26.md`) and [`NOTICES.md`](NOTICES.md) |

The referenced paths are relative to `analyses/` in the assembled workspace. The three local experiment tables are `event_records.csv`, `event_steps.csv` and `service_records.csv`.

## Print, interactive, and diagnostic figures

~~~sh
python -m pip install -r requirements-figures.txt
python src/render_figures.py --suite all --engine both --formats pdf png --dpi 600 --out build
python src/test_figures.py
python analyses/event_day/plot.py --out build/event_day
~~~

The unified renderer builds the 10 study figures, 7 diagnostic figures and the offline site under `build/docs/`. To rebuild the website from its published display values alone, use the [site guide](../docs/README.md). The single-day 10 February comparison plot (`E14_comparison.pdf`) is rendered separately by `analyses/event_day/plot.py`.
