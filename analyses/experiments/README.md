# Reproduction guide for the post-freeze analyses

These experiments examine how selective link history suppresses feedback under persistent frequency offsets and how contact schedules restrict recovery, using synthetic relative observations driven by analysis-centre orbit and clock products. The frozen protocols and baseline tables remain in the repository root alongside the unified figure renderer (`e32e0702d3c5926e90a1e0379a78cccd9746da13`). No second checkout is needed.

Distinguish the frozen 2025/2026 benchmarks, the post hoc repair of the randomized compound burst exit probability, and the subsequent Galileo prior, service-screened, controlled-offset and single-contact experiments. The post hoc panels reuse dates and orbital geometry from the study products; run counts describe computations rather than independent observation days.

**Start in the `analyses/` directory of the checkout** (run `cd analyses` from the repository root). All shell examples below assume that location and a POSIX shell. Use a fresh directory outside the checkout for `$WORK`. The examples require Python 3.11+ with assertions enabled (tested with NumPy 2.3.5, pandas 2.3.3 and SciPy 1.16.3). Limit BLAS threads to 1 to avoid nested parallelism.

## Quick checks without GNSS inputs

The standard-library checks verify run counts, date and service-screen exclusions, paired history interventions, fixed-prediction projection identities, single-contact matching equivalence, compound-generator repair summaries, and link/switching sensitivity tables against the bundled CSV results:

~~~sh
python -B experiments/src/check_results.py
python -B experiments/criteria/check.py
WORK=$(mktemp -d)
export WORK
export AST_PUBLIC="$(cd .. && pwd)"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B experiments/src/check_results.py --public "$AST_PUBLIC" --save "$WORK/result_checks.json"
python -B experiments/stability/check.py --public "$AST_PUBLIC"
~~~

`check_results.py --public` also joins the 900 Galileo outputs shared between the 2026 core controls and the uncompensated S20 runs on six record keys to verify numerical consistency across paths.

With [`requirements.txt`](../../requirements.txt) installed, verify freeze contracts, rebuild all derived summary tables from the shipped per-run CSVs, and verify the nine Table S18 paired contrasts:

~~~sh
python -m pip install -r "$AST_PUBLIC/requirements.txt"
python -B "$AST_PUBLIC/src/run_extension_study.py" --check-contract
python -B "$AST_PUBLIC/src/run_external_2026_study.py" --check-manifests
python -B experiments/src/run_all.py --mode summaries --out "$WORK/summaries"
python -B audit/validate_contrasts.py
~~~

`validate_contrasts.py` reconstructs the nine Table S18 comparisons from paired records, evaluates the 10,000-resample date and month cluster bootstraps, and computes exact `2^20` and `2^10` sign-flip distributions by half-sample convolution. For comparison 8 (T2/4 mixed-stress attainment, BDSR-Async+ minus BDSR-Async), exact integer counting retains three boundary ties in 10,000 resamples (unadjusted `0.0003` vs the floating-point `1/10,001` floor; both equal `0.0009` after nine-contrast Holm adjustment; see [`../checks/contrasts.json`](../checks/contrasts.json)).

## Prepare input products

Obtain official GNSS products under each provider's terms of use using either provider download scripts (**A**) or pre-downloaded local directories (**B**), or use the Zenodo input data record (**C**), which already contains the prepared arrays. The 2025 and 2026 campaigns require versioned IGS metadata releases `2441` and `2446`, respectively.

**A. Fetch via official download utilities** (requires network access; add `--resume` after an interruption):

~~~sh
python -B experiments/src/prepare_inputs.py --public "$AST_PUBLIC" --out "$WORK/inputs" --fetch
~~~

**B. Prepare from local product directories** (supply the 2025 download root containing `data/raw` and `baseline/experiment/data/downloads`, the 53-file 2026 raw directory, and the 64-file RINEX broadcast navigation directory):

~~~sh
python -B experiments/src/prepare_inputs.py --public "$AST_PUBLIC" --out "$WORK/inputs" \
  --from25 /path/to/2025-download-root --from26 /path/to/external_2026 --nav /path/to/navigation
~~~

Verify all 166 raw inputs and 134 prepared `.npz` containers, and audit product headers:

~~~sh
export AST_DATA="$WORK/inputs/study/data"
export AST_NAV="$AST_DATA/raw/broadcast_navigation"
python -B experiments/src/verify_inputs.py --public "$AST_PUBLIC" \
  --root25 "$WORK/inputs/study" --data "$AST_DATA" --nav "$AST_NAV"
python -B experiments/src/product_headers.py --public "$AST_PUBLIC" \
  --study "$WORK/inputs/study" --csv "$WORK/product_headers.csv"
~~~

**C. Use the Zenodo input data record** (https://doi.org/{{ZENODO_DATA_DOI}}; no network access). The record holds the raw files and the 134 prepared `.npz` containers in the layout above, so `prepare_inputs.py` is not needed. Set the variables to the extracted record instead of `$WORK/inputs` and run the same checks:

~~~sh
DATA=/path/to/record/01_Redistributable_Open_Inputs
export AST_DATA="$DATA/study_data/data"
export AST_NAV="$AST_DATA/raw/broadcast_navigation"
python -B experiments/src/verify_inputs.py --public "$AST_PUBLIC" \
  --root25 "$DATA/study_data" --data "$AST_DATA" --nav "$AST_NAV"
python -B experiments/src/product_headers.py --public "$AST_PUBLIC" \
  --study "$DATA/study_data" --csv "$WORK/product_headers.csv"
~~~

To rebuild the prepared arrays from the raw files of the record, use **B** with `--from25 "$DATA/study_data" --from26 "$AST_DATA/raw/external_2026" --nav "$AST_NAV"`.

`prepare_inputs.py` uses separate working copies for the development/validation and reserved 2025 roles so frozen manifests in `$AST_PUBLIC/configs/` remain untouched. `verify_inputs.py` authenticates all 49 raw 2025 files, 53 raw 2026 files, and 64 broadcast navigation files, and compares every uncompressed `.npy` data array inside the 134 rebuilt `.npz` containers against [`sources/member_sha256.json`](sources/member_sha256.json) and [`sources/metadata_sha256.json`](sources/metadata_sha256.json) (see [`../checks/input_sources.json`](../checks/input_sources.json)). [`../checks/product_headers.csv`](../checks/product_headers.csv) records the 2024 vs 2026 CODE MGEX series citations and verifies 300 s SP3 orbit spacing and 30 s CLK sampling.

## Replay the post-freeze experiments

Use a fresh output directory outside `$AST_PUBLIC` and `$WORK/inputs` for each mode (`--resume` continues an interrupted run with identical code and inputs):

~~~sh
python -B experiments/src/run_all.py --mode diagnostics --workers 6 --out "$WORK/diagnostics"
python -B experiments/src/run_all.py --mode full --workers 6 --out "$WORK/full_analyses"
python -B experiments/src/run_all.py --mode prior --workers 6 --out "$WORK/priors"
~~~

- `diagnostics` runs the first nine stages (service screening, 10 February increments, six-date matched centres, fixed schedule rule, theoretical identities, and E14/E11 + history interventions).
- `full` runs all 24 orbital, projection, finite-window, single-contact, compound-repair, cached-release, quality-allocation, and switching stages and compares every generated CSV/CSV.GZ column against `experiments/results/` within `atol=1e-9, rtol=1e-10`.
- `prior` replays all 77,154 Section S20 clock-prior outputs across five batches (`results/prior_verification.json`).

## Replay the historical 2025 and 2026 campaigns separately

~~~sh
for phase in matched baseline extension extended
do
  python -B experiments/src/replay_2025.py --public "$AST_PUBLIC" --data "$AST_DATA" \
    --mode "$phase" --workers 6 --out "$WORK/study25_$phase" || break
done
python -B "$AST_PUBLIC/src/run_external_2026_study.py" --run-full --workers 6 \
  --proc-dir "$AST_DATA/processed" --out-dir "$WORK/study26"
python -B "$AST_PUBLIC/src/reproduce_2026_statistics.py" \
  --summary-dir "$WORK/study26" --compare-frozen
python -B experiments/src/verify_campaign.py --public "$AST_PUBLIC" \
  --replay "$WORK/study26" --save "$WORK/verification26.json"
~~~

`replay_2025.py` runs in disposable scratch copies and verifies the 1,680 matched-centre outputs ([`../checks/replay_2025_matched.json`](../checks/replay_2025_matched.json)), 66,000 baseline outputs ([`../checks/replay_2025_baseline.json`](../checks/replay_2025_baseline.json)), 12,000 extension outputs ([`../checks/replay_2025_extension.json`](../checks/replay_2025_extension.json)), and 18,000 extended-method outputs ([`../checks/replay_2025_extended.json`](../checks/replay_2025_extended.json)).

## Evidence map (`experiments/results/`)

| Study section | Result files |
|---|---|
| Theorem 1 and Table S10a | [`regular/`](regular/README.md) (`critical.csv`, `observer.csv`, `report.json`, `rational.json`) |
| §3 and S14 | `ten_nodes.csv`, `phase2_theory_verification.csv`, `reset_candidates.csv`, `theory_check.txt` |
| S22.6 | [`criteria/`](criteria/README.md) (`errors.csv.xz`, `scores.csv`, `summary.csv`, `report.json`) |
| Corollary 2 and S22.5 | `finite_window.csv.gz`, `finite_summary.csv` |
| §5.1 and S20–S21 | `diagnostic.csv`, `event_steps.csv`, `event_records.csv`, `event_windows.csv`, `control_centres.csv` |
| Same-state and closed-loop history tests | `history_trajectory.csv`, `rayleigh_probe.csv`, `direction_evaluation.csv`, `direction_summary.csv`, `mass_cap.csv`, `mass_summary.csv`, `feedback.csv.gz`, `feedback_summary.csv` |
| S15–S17 and switching | `DKCF_product.csv`, `gain.csv.gz`, `gain_summary.csv`, `sensitivity.csv.gz`, `static_schedule.csv`, `switch_tracks.csv.gz`, `switch_tracks_summary.csv`, `switching_distributed_quorum_audit.csv`, `switching_transients_audit.csv` |
| §5.4 and Figure 8(b) | [`stability/`](stability/README.md) (`per_run.csv`, `date_means.csv`, `summary.csv`, `receipt.json`) |
| S18–S19 | `compound_and_fixed.csv.gz`, `repair_by_regime.csv`, `contrast_differences_by_date.csv`, `S18_recomputed.csv`, `overlay/*`, `oosm_packets.csv`, `oosm_limits.csv` |
| S21.3 and Table 9 | `service_dates.csv`, `service_records.csv`, `service.csv.gz`, `service_summary.csv`, [`sources/status25.md`](sources/status25.md), [`sources/status26.md`](sources/status26.md) |
| §5.6, S22 and Figure 10 | `ramp.csv.gz`, `ramp_summary.csv`, `ramp_signed.csv`, `ramp_pooled.csv`, `ramp_days.csv`, `ramp_H1_minus_full.csv`, `ramp_graph.csv`, `observed_graph.csv`, `slot.csv.gz`, `slot_summary.csv`, `increments.csv.gz`, `increment_summary.csv`, `spacing_prior.csv.gz`, `spacing_prior_summary.csv`, `transport.csv.gz`, `transport_summary.csv` |
| S23 | `link.csv.gz`, `planning.csv.gz`, `link_summary.csv`, `quality_probe.csv`, `cached_releases.csv.gz`, `release_paths.csv.gz` |

The 10 February 2026 four-centre product comparison is described in [`../event_day/README.md`](../event_day/README.md). With the input data record, first collect its six event-day products in `$WORK/products` as in [step 2 of the main README](../../README.md#option-a-zenodo-input-data-record-and-the-esa-clock); `--fetch` then downloads only the ESA clock:

~~~sh
python -B event_day/verify.py
python -B event_day/reproduce.py --inputs "$WORK/products" --data "$AST_DATA" \
  --fetch --out "$WORK/february" --replay --workers 6
~~~

## Figures

~~~sh
python -m pip install -r "$AST_PUBLIC/requirements-figures.txt"
export MPLBACKEND=Agg
python -B "$AST_PUBLIC/src/render_figures.py" --engine both --formats pdf png --out "$WORK/render"
python -B "$AST_PUBLIC/src/test_figures.py"
~~~
