# Reproduction guide for the post-freeze analyses

These experiments examine how selective link history suppresses feedback under persistent frequency offsets and how contact schedules restrict recovery, using synthetic relative observations driven by analysis-centre orbit and clock products.

Treat the frozen 2025/2026 benchmarks, the repaired randomized compound generator and the later Galileo sensitivity studies as separate analyses. The later panels reuse dates and geometry. Run counts measure computation. Observations on the same date are correlated.

## Prepare the analysis directory

Create the [reference workspace](../../README.md#offline-reference-checks) or [full study](../../README.md#prepare-the-full-study) with the **companion data record**. Use Python 3.11 or later with assertions enabled. From the same shell, keep `REPO` pointing to the original checkout and set the analysis paths as follows.

~~~sh
export AST_PUBLIC="$WORK/study"
export AST_DATA="$AST_PUBLIC/data"
export AST_NAV="$AST_DATA/raw/broadcast_navigation"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
cd "$AST_PUBLIC/analyses"
~~~

In the following commands `AST_PUBLIC` points to the assembled copy, including the reference tables. Keep analysis outputs in fresh directories outside that copy.

## Checks with the public reference tables

~~~sh
python -B ../src/verify_analyses.py --require-reference
python -B experiments/criteria/check.py
python -B experiments/stability/check.py --public "$AST_PUBLIC"
python -B experiments/regular/check.py
python -B ../src/run_extension_study.py --check-contract
python -B ../src/run_external_2026_study.py --check-manifests
python -B experiments/src/run_all.py --mode summaries --out "$WORK/panel-summaries"
python -B audit/validate_contrasts.py
~~~

## Verify full study inputs

The record's `download_restricted_inputs.py --source code igs bkg` retrieves the 138 external main-study files. The record provides the other 28 originals. Assemble the full workspace with `verify_data_package.py --git-repo "$REPO" --prepare-study "$WORK/study"` in the record, then set the paths above. The following checks also work after a cache-based preparation.

~~~sh
python -B ../src/verify_analyses.py --require-data
python -B experiments/src/verify_inputs.py --public "$AST_PUBLIC" \
  --root25 "$AST_PUBLIC" --data "$AST_DATA" --nav "$AST_NAV"
python -B experiments/src/product_headers.py --public "$AST_PUBLIC" \
  --study "$AST_PUBLIC" --csv "$WORK/product_headers.csv"
python -B experiments/src/check_results.py --public "$AST_PUBLIC" --save "$WORK/result_checks.json"
~~~


`prepare_inputs.py` uses separate working copies for the development/validation and reserved 2025 roles so frozen manifests in `$AST_PUBLIC/configs/` remain untouched. `verify_inputs.py` authenticates all 49 raw 2025 files, 53 raw 2026 files, and 64 broadcast navigation files, and compares every uncompressed `.npy` data array inside the 134 rebuilt `.npz` containers against `experiments/sources/member_sha256.json` and `experiments/sources/metadata_sha256.json` (see `../checks/input_sources.json`). `../checks/product_headers.csv` records the 2024 vs 2026 CODE MGEX series citations and verifies 300 s SP3 orbit spacing and 30 s CLK sampling.

## Replay the post-freeze experiments

Use a fresh output directory outside `$AST_PUBLIC` for each mode (`--resume` continues an interrupted run with identical code and inputs):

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

`replay_2025.py` runs in disposable scratch copies and verifies the 1,680 matched-centre outputs (`../checks/replay_2025_matched.json`), 66,000 baseline outputs (`../checks/replay_2025_baseline.json`), 12,000 extension outputs (`../checks/replay_2025_extension.json`), and 18,000 extended-method outputs (`../checks/replay_2025_extended.json`).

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
| S21.3 and Table 9 | `service_dates.csv`, `service_records.csv`, `service.csv.gz`, `service_summary.csv`, `sources/status25.md`, `sources/status26.md` |
| §5.6, S22 and Figure 10 | `ramp.csv.gz`, `ramp_summary.csv`, `ramp_signed.csv`, `ramp_pooled.csv`, `ramp_days.csv`, `ramp_H1_minus_full.csv`, `ramp_graph.csv`, `observed_graph.csv`, `slot.csv.gz`, `slot_summary.csv`, `increments.csv.gz`, `increment_summary.csv`, `spacing_prior.csv.gz`, `spacing_prior_summary.csv`, `transport.csv.gz`, `transport_summary.csv` |
| S23 | `link.csv.gz`, `planning.csv.gz`, `link_summary.csv`, `quality_probe.csv`, `cached_releases.csv.gz`, `release_paths.csv.gz` |


`event_steps.csv`, `event_records.csv` and `service_records.csv` are regenerated locally during full preparation. The other result files and the two GSC source notes are in the record's `02_Study_Reference/` directory.

For the paired [four-centre event-day replay](../event_day/README.md), add the following commands after preparing the full study. The data record assembles the seven original products separately.

~~~sh
python -B "$RECORD/download_restricted_inputs.py" --event-day
python -B "$RECORD/verify_data_package.py" --assemble-event-day "$WORK/products"
python -B event_day/verify.py
python -B event_day/reproduce.py --inputs "$WORK/products" --data "$AST_DATA" \
  --out "$WORK/february" --replay --workers 6
~~~

## Figures

~~~sh
python -m pip install -r "$AST_PUBLIC/requirements-figures.txt"
export MPLBACKEND=Agg
python -B "$AST_PUBLIC/src/render_figures.py" --engine both --formats pdf png --out "$WORK/render"
python -B "$AST_PUBLIC/src/test_figures.py"
~~~
