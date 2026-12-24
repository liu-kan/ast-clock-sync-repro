# Post Hoc Clock-Prior Sensitivity (Supplementary Section S20)

**Post hoc analysis.** These 77,154 algorithm outputs followed the 2026-12-03 freeze. Table S20 reports them separately. No frozen configuration or result is changed. Stable sorting in `src/constructive_observers.py` is a separate implementation correction.

## Question

In the main analysis the observers see the CODE reference clocks without any a priori clock model, so a satellite with a large frequency offset relative to the constellation (Galileo E14 and E11 on several dates) produces a large uncompensated offset contrast. An operational system would remove a clock model first. Do the nominal Full OMCO collapses persist when a prior clock model, known to all nodes, is removed from the reference clocks before the observers run?

## Design

- **Pairing.** Each run reuses the frozen 2026 runner (`src/run_external_2026_study.py`) unchanged: observer dispatch, measurement generation, link transport and metrics. Only the raw product clock `b_i^{raw}(k)` is replaced by `b_i^{raw}(k) − p_i(k)`, in the gauge of the original preparation (subtract the initial value, then the epoch-wise constellation mean). Measurement noise, contact masks, packet delays and fault draws depend only on the seed, date, constellation and repetition index, so every run with a prior is paired with the run without one (variant `raw`).
- **Scope.** Galileo; all 32 dates (twelve 2025 dates of Table S1 and the twenty 2026 dates); the 12:00–16:00 GPS window; three repetitions per date; networks T0, T1/4, T1/1, T2/4 and T2/1; the eleven 2026 methods (`configs/external_2026_freeze.json`).
- **Prior variants** (`src/broadcast_clock_prior.py`):

| Variant | Prior clock model |
|---|---|
| `raw` | none (setting of the main text) |
| `fresh` | broadcast: latest I/NAV record with t_oc ≤ t − 10 min, renewed every epoch |
| `frozen` | broadcast: latest record with t_oc ≤ 11:50, held over the window |
| `aged24` | broadcast: latest record with t_oc ≤ 11:50 on the previous day |
| `precfit` | linear fit to the CODE final clock over 10:00–12:00, extrapolated |
| `precfit_aged` | linear fit to the CODE final clock over 00:00–04:00, extrapolated |
| `mix<λ>`, `pmix<λ>` | dose–response: only (1 − λ) of the `frozen` / `precfit` prior is removed, so λ of the raw offset field remains |

The broadcast variants use the Galileo I/NAV (E5b/E1) clock polynomial of the IGS merged broadcast navigation files; F/NAV is used only where no I/NAV record exists. The files do not record transmission times, so causality is enforced by using only records whose reference epoch t_oc precedes the time of use by at least 10 min. Satellites with no usable record (E28 and E32 on some 2026 dates) stay uncompensated.

- **Run sets** (`--batch` of `src/run_prior_sensitivity.py`):

| Batch | Variants | Scenarios | Networks, methods | Runs |
|---|---|---|---|---|
| `nominal_broadcast` | raw, frozen, fresh, aged24 | nominal | 5 × 11 | 21,120 |
| `nominal_precise_fit` | precfit, precfit_aged | nominal | 5 × 11 | 10,560 |
| `dose_broadcast` | mix λ = 0.001, 0.003, 0.01, 0.03, 0.1, 0.3 | nominal | T0 × 7 | 1,386 |
| `dose_precise_fit` | pmix λ = 0.2, 0.3, …, 0.9 | nominal | T0 × 7 | 1,848 |
| `fault_scenarios` | raw, frozen | Mixed stress, Phase step, Frequency step, Persistent bias | 5 × 11 | 42,240 |
| total | | | | 77,154 |

The dose–response batches use the eleven dates on which Full OMCO fails in all three nominal T0 runs without a prior, and seven methods (Full OMCO, Uniform, Huber-only, Recovery + Huber, BDSR, BDSR-Async+, RDIF).

## Tie order of the BDSR-Async/Async+ timestamp sort

The peer-cache detector of BDSR-Async and BDSR-Async+ sorts cached edges by timestamp (`src/constructive_observers.py`, line 280). The frozen code (`src/frozen_historical/constructive_observers_frozen_20261203.py`) used NumPy's default `argsort`, which is not stable. Equal timestamps are common, and their order depends on whether NumPy dispatches the sort to its AVX2/AVX-512 code (NumPy 2.x with AVX2, NumPy 1.26 with AVX-512) or to its scalar code, so the same inputs could give slightly different BDSR-Async/Async+ results on different machines. The frozen 2025 and 2026 outputs match the stable order, and line 280 now sorts with `kind='stable'` (alongside the `baseline/experiment` path rename on line 20); `src/run_external_2026_study.py --check-manifests` checks the frozen copy against `configs/external_2026_freeze.json` and checks that the active file differs from it only in those two lines.

`--tie-order default` (`src/tie_order.py`) emulates the frozen code on the machine at hand. Two scripts rerun frozen runs with either order and count how often the two orders differ:

| Script | Frozen runs | Stable order | Default order (Intel CPU with AVX-512, NumPy 2.3.5) |
|---|---|---|---|
| `src/check_frozen_tie_order.py` | 2026: 1,080 Mixed-stress runs of BDSR-Async and BDSR-Async+ on T0, T1/4 and T2/4, compared in 120 per-date cells with `results_summary/external_2026_by_date.csv` | 120/120 cells (max. difference 4.4 × 10⁻¹⁶ ns) | 54/120 cells (max. difference 0.70 ns); attainment unchanged |
| `src/check_frozen_tie_order_2025.py` | 2025 reserved dates: 6,000 BDSR-Async runs (`results/extension_study/metrics.csv`, run by run) and 6,000 BDSR-Async+ runs (`results_summary/reserved_2025_extended_methods.csv`, 40 cells) | 6,000/6,000 runs (max. difference 1.4 × 10⁻¹⁴ ns) and 40/40 cells | 5,659/6,000 runs (max. difference 1.26 ns; 2 attainment outcomes changed) and 37/40 cells (1 attainment count changed) |

`src/sort_tie_probe.py` shows whether the two orders differ on a given machine.

## Inputs

Third-party inputs are not part of this repository. All of them, including the prepared products, are in the Zenodo input data record (https://doi.org/{{ZENODO_DATA_DOI}}; see [Input data](../README.md#input-data)). With the record, skip the commands below and pass `--proc-dir "$AST_DATA/processed" --raw-dir "$AST_DATA/raw" --nav-dir "$AST_DATA/raw/broadcast_navigation"`. To download them from the providers instead, run from the package root:

```sh
# 2025 and 2026 prepared products (main README) and the CODE final clock files they come from
python src/download_manifest_inputs.py --scope all
python src/prepare_development_products.py
python src/prepare_validation_products.py
python src/prepare_final_products.py
python src/download_external_2026_products.py --skip-gfz
python src/prepare_external_2026_products.py --only-4h

# 64 IGS merged broadcast navigation files (study dates and the day before), checked against
# the byte lengths and SHA-256 digests in prior_sensitivity/broadcast_navigation_files.csv
python prior_sensitivity/src/download_broadcast_navigation.py
```

Default locations: prepared products in `data/processed/`, CODE clock files in `data/raw/`, navigation files in `data/raw/broadcast_navigation/`; override with `--proc-dir`, `--raw-dir` and `--nav-dir`.

## Running

```sh
# all 77,154 runs into prior_sensitivity/results_repro/ (44 min with 22 workers on a 24-core machine)
python prior_sensitivity/src/run_prior_sensitivity.py --batch all --workers 12
python prior_sensitivity/src/residual_contrast.py

# tables and run-by-run comparison with the shipped results (non-zero exit on any difference)
python prior_sensitivity/src/summarize_prior_sensitivity.py --dir prior_sensitivity/results_repro --compare prior_sensitivity/results

# tie-order checks against the frozen 2026 and 2025 outputs (non-zero exit if the stable order does not reproduce them)
python prior_sensitivity/src/check_frozen_tie_order.py --tie-order stable
python prior_sensitivity/src/check_frozen_tie_order_2025.py --tie-order stable
python prior_sensitivity/src/sort_tie_probe.py
```

A single batch or a custom subset can be run with `--batch nominal_broadcast` or, for example, `--dates 2025-07-10 --variants raw frozen --networks T0_geometry --out one_date.csv`.

## Results (`results/`)

| File | Content |
|---|---|
| `nominal_broadcast.csv`, `nominal_precise_fit.csv`, `dose_broadcast.csv`, `dose_precise_fit.csv`, `fault_scenarios.csv` | one row per run: `date`, `system`, `variant`, `scenario`, `network`, `repetition`, `method`, `offline_attained`, `tail_mean_rmse_ns`, `post_fault_mean_rmse_ns`, `restricted_confirmation_s`, `detection_events`, `release_events` (identifiers as in Table S21) |
| `residual_contrast.csv` | per date and variant: largest absolute slope of a satellite phase relative to the constellation median (ns per 30 s), the satellite, E14 and E11 slopes, largest epoch step, prior age, prior source, uncompensated satellites |
| `raw_contrast_three_systems.csv` | the same contrast without a prior for GPS, Galileo and BDS-3 |
| `table_S22_residual_contrast.csv` | Table S22: median and maximum contrast over the 31 dates other than 2026-02-10, value on 2026-02-10, prior age at the window start (range over dates for the held broadcast priors; time since the end of the fit interval for the precise fits) |
| `table_S23_nominal_unattained.csv` | Table S23: unattained nominal runs for every network, method and variant, over all 32 dates and without 2026-02-10 |
| `table_S24_dose_response.csv` | Table S24: unattained T0 runs per method and λ (λ = 1 is the run without a prior) |
| `table_S25_fault_scenarios.csv` | Table S25: attainment, late-window and post-fault RMSE and confirmation time for every scenario, network, method and variant, without 2026-02-10 |
| `summary.txt` | readable summary of the above |
| `tie_order_check/` | per-run outputs and comparisons of `check_frozen_tie_order.py` (`runs_*.csv`, `cells_*.csv`) and `check_frozen_tie_order_2025.py` (`runs_2025_*.csv`, `cells_2025_async_plus_*.csv`) with the stable and the default order |
| `SHA256SUMS` | SHA-256 of every file in `results/` |

Section S20 treats 10 February 2026 separately. A change in the sign of the CODE E14 increments preceded the replay window. The selected 11:20 I/NAV record still extrapolated the earlier direction. This identifies a prior mismatch in the product-driven experiment. The [cross-centre check](../analyses/event_day/README.md) reports what GFZ, ESA and GRG cover and the limits of physical attribution.

## Provenance of the shipped results

The shipped per-run outputs were produced with these scripts on Linux (Intel CPU with AVX-512), CPython 3.11.18, NumPy 2.3.5, pandas 2.3.3, with the stable timestamp sort. They agree in every run with the records of the original analysis, which was run with an earlier version of the same scripts on the same machine under NumPy 2.4.6 and from which the numbers in Section S20 were taken (the BDSR-Async/Async+ runs of those records were repeated with the stable order). All values in Tables S22–S25 and in the text of Section S20 follow from the files in `results/`.

## License

Code under `src/`: MIT (root `LICENSE`). Result tables under `results/`: CC BY 4.0, like the other original summary tables of this package. Broadcast navigation files: IGS products, not part of this repository (included unmodified in the input data record).
