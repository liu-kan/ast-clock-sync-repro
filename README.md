# Correction suppression and recovery limits in distributed satellite clock observers under unmodelled frequency offsets and restricted contacts

<strong>Code</strong> <a href="https://doi.org/10.5281/zenodo.24902925"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.24902925.svg" alt="Code DOI" title="Get the DOI badge!" height="20"
 align="absmiddle"></a> &nbsp;|&nbsp; <strong>Dataset</strong> <a href="https://doi.org/10.5281/zenodo.25623032"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25623032.svg" alt="Dataset DOI" title="Get
 the DOI badge!" height="20" align="absmiddle"></a>

This repository accompanies the study of distributed clock observers using simulated inter-satellite differences built from precise clock and orbit products. The measurements describe relative tracking under controlled conditions. The experiment does not attribute a clock-product change to a physical satellite fault.

The code release contains the programs, frozen protocols, verification tools, ten Matplotlib PDFs and three offline Plotly pages with shared local assets. To use it without downloading Git history, extract the source archive. The directory name is arbitrary. No Git installation is required for verification.

For numerical reproduction, download the companion data record on [Zenodo](https://doi.org/10.5281/zenodo.25623032). It provides the reference tables, product inventories, downloader and workspace builder. The [input check](#input-data) compares the two data indexes with [analyses/DATA.sha256](analyses/DATA.sha256) before assembling the workspace.

## Where to start

| Task | Start here |
| --- | --- |
| Inspect the ten print figures | [Matplotlib vector PDFs](figures/) and [regeneration commands](#regenerating-figures) |
| Explore the online figures | Open the study website linked from the software release. Use `#Fig3` or `#Fig10` for a specific figure, `recovery.html` for the Theorem 1 model and `hold.html` for criterion sensitivity. |
| Open the bundled offline edition | [Figures 1–10](docs/index.html) · [regular two-group calculation](docs/recovery.html) · [hold criterion explorer](docs/hold.html) |
| Check or replay the post-freeze analyses | [Analyses guide](analyses/README.md) · [experiment replay instructions](analyses/experiments/README.md) |
| Check the Galileo E14 and E11 comparison on 10 February 2026 | [Four-centre product comparison and paired observer replay](analyses/event_day/README.md) |
| Reproduce the 77,154 post hoc clock-prior runs | [Section S20](prior_sensitivity/README.md) |
| Recalculate statistics from the reference tables | [Offline checks](#offline-reference-checks) |
| Replay simulations from original inputs | [Input data](#input-data) and [full study](#prepare-the-full-study) |

Open `docs/index.html` locally to view the figures without a server. Keep the entire `docs/` directory together. The pages share a local Plotly runtime and load display values as needed. See [editing and publishing the website](docs/README.md) for the file layout. To check the code, protocols, licences and published graphics alone, run `python -B src/verify_analyses.py` from the code root. Its output reports the scope of the check. Use `--check-clean` to check that the release tree contains no extra data or acquisition scripts. Run the 25-file baseline contract test from the assembled workspace because three of its historical inputs are in the data record.

## Input data

Keep the data record intact. Start in the code directory containing `src/` and `analyses/` with Python 3.11 or later. The POSIX examples assume the following sibling directories. If the data record is elsewhere, set `RECORD` to its absolute path.

~~~text
project/
  02_Public_Reproducibility_Package/      code root (example directory name)
  02_Reproducibility_Data_Inputs/         companion record
    01_Redistributable_Open_Inputs/       GFZ originals and external retrieval manifest
    02_Study_Reference/                   reference results, source notes and checks
    download_restricted_inputs.py         only network entry point
    verify_data_package.py                offline checks and workspace assembly
  02_Reproducibility_Data_Local_Only/     created as needed, excluded from releases
~~~

~~~sh
REPO="$PWD"
RECORD="$(cd ../02_Reproducibility_Data_Inputs && pwd)"
WORK=$(mktemp -d)
export REPO RECORD WORK
python -m pip install -r "$REPO/requirements.txt"
python -B "$RECORD/verify_data_package.py" --git-repo "$REPO"
~~~

Keep the paths in the same shell. Print `$WORK` to locate the new folder, or assign a persistent empty directory outside the code and data directories. The verifier checks the public inventory and matches the two release indexes. A missing or mismatched file stops the workflow. Preserve the original bytes, including line endings of historical CSVs.

### Offline reference checks

This path requires the public data record and no separate GNSS downloads. It copies the indexed code and 233 public reference files into a fresh working directory. Run numerical checks **inside the assembled directory**.

~~~sh
python -B "$RECORD/verify_data_package.py" --git-repo "$REPO" --workspace "$WORK/study"
cd "$WORK/study"
python -B src/verify_analyses.py --require-reference
python -B src/run_extension_study.py --check-contract
python -B src/run_external_2026_study.py --check-manifests
python -B src/reproduce_2026_statistics.py --compare-frozen
python -B analyses/audit/validate_contrasts.py
python -B analyses/experiments/src/run_all.py --mode summaries --out "$WORK/summaries"
~~~

The two statistics programs cover the original Table S18 contrasts and the corrected compound-disturbance analysis respectively. The original calculation uses 20 dates, 10,000 bootstrap draws, Holm adjustment and all 2^20 sign flips. These checks validate reference results without replaying each observer. The complete figure-source check and six additional local tables require the full study.

### Prepare the full study

Use the same `REPO`, `RECORD` and `WORK` settings. The following commands also work directly after [setup](#input-data). They can complete a previously assembled reference workspace.

~~~sh
python -B "$RECORD/download_restricted_inputs.py"
python -B "$RECORD/download_restricted_inputs.py" --check
python -B "$RECORD/verify_data_package.py" --git-repo "$REPO" \
  --prepare-study "$WORK/study" --assemble-event-day "$WORK/products"
cd "$WORK/study"
export AST_PUBLIC="$PWD"
export AST_DATA="$PWD/data"
export AST_NAV="$AST_DATA/raw/broadcast_navigation"
python -B src/verify_analyses.py --require-data
python -B analyses/experiments/src/check_results.py --public "$AST_PUBLIC"
python -B src/run_external_2026_study.py --smoke-replay --proc-dir "$AST_DATA/processed" \
  --date 2026-01-10 --system galileo --scenario clock_jump --network T0_geometry \
  --rep 0 --methods bdsr rdif
python -B analyses/event_day/reproduce.py --inputs "$WORK/products" --out "$WORK/clocks"
~~~

With no options the data record's downloader reuses matching files and retrieves missing external originals under `../02_Reproducibility_Data_Local_Only/`, relative to the record. To choose another cache, supply the same `--local-dir` to the downloader and the workspace builder. For a main-study run alone, select `--source code igs bkg` on both downloader commands and omit `--assemble-event-day`. For the [event comparison alone](analyses/event_day/README.md#reproduce), use `--event-day` for the three external clocks. Select individual sources with `--source esa`, `--source code`, `--source igs`, `--source bkg` or `--source grg`.

| Input group | Included GFZ files | Fetched separately | Location inside the workspace |
|---|---:|---|---|
| 2025, 49 originals | 16 | 32 CODE, 1 IGS/DLR release 2441 | `data/raw/code_mgex_*/` and `baseline/experiment/data/downloads/` |
| 2026, 53 originals | 12 | 40 CODE, 1 IGS/DLR release 2446 | `data/raw/external_2026/` |
| Navigation | 0 | 64 daily records from BKG | `data/raw/broadcast_navigation/` |
| Event day, 7 products | 4 | ESA and GRG plus the 2026 CODE clock already counted | `$WORK/products/` outside the study tree |
| Prepared products | — | 134 NPZs generated locally | `data/processed/` |

The union has 172 original files, including 32 GFZ files and 140 external files. The builder checks the downloaded bytes and 860 numerical array members. It restores the historical paths for `reports/Data_Manifest.csv`, the product catalogs in `configs/`, provenance files in `data/raw/`, `prior_sensitivity/broadcast_navigation_files.csv`, `analyses/event_day/products.json`, `results/`, `results_summary/` and the analysis subdirectories. Three original screening tables and three event or service tables are rebuilt from local products and checked against their original byte digests.

Keep the whole workspace private. The builder uses copies, leaves the code directory untouched, and refuses conflicting files. If a replay writes over a reference in a disposable workspace, use a fresh directory for the next verification. For an unavailable mirror, place the original file at the `local_path` under the local cache as listed in the data record's `01_Redistributable_Open_Inputs/EXTERNAL_INPUTS.csv`, then repeat the offline check.

## Running tests and numerical studies

Use the assembled study root for all commands below. The [experiment guide](analyses/experiments/README.md) gives separate output locations for each campaign, including 66,000 reserved-date 2025 outputs and 1,680 matched-centre outputs. The following tests use the public reference workspace or the full workspace.

~~~sh
python -B src/test_formal_study.py
python -B src/test_constructive_and_external.py
python -B src/test_coherence_history_observer.py
~~~

The history test uses a deterministic fixture by default. In the full workspace, pass `--dev-dir "$AST_DATA/processed/code_development"` for the 10 July 2025 Galileo and BeiDou-3 records. Optional `--fixtures-dir` accepts archived dynamic-development records.

## Constructive Extension, Adapted Baselines, and 2026 Validation

The following programs use the historical paths inside the assembled study. Protocols stay in Git. Their input catalogs and reference results travel with the companion record.

- `src/constructive_observers.py` — Locked causal `bdsr` (Budget- and Drift-Safe Recovery: eliminates link history while isolating scalar drift confidence/normalization and retaining cross-channel `max(ζ_d, ζ_p)` residual gating alongside 3-point secant resets), `bdsr_async` (asynchronous fresh-epoch peer-buffer fallback, `W = 8` epochs), and `bdsr_async_plus` (coordinated quorum-gated switching to Track B `student_t_q0.001_a0.5` edge-state memory when smoothed short-gap spatial support `S̄_k < 0.50`), plus isolated causal OOSM sensitivity tracks. Network scheduling (`src/link_scheduler.py`) prioritizes oldest-last-served links first, breaking ties by distance and endpoint IDs.
- `src/external_sota_observers.py` — Adapted comparison filter implementations: Kalman-Consensus Information Filter (`dkcf`, adapted from Olfati-Saber 2009) and IRLS Huber Generalized M-Estimation Robust Distributed Information Filter (`rdif`, adapted from Gandhi & Mili 2010), tuned strictly on 2025 Development + Validation dates alongside `student_t_q0.001_a0.5` and `kalman_q0.001_a0.5` (`src/external_filter_observers.py`).
- `src/aerospace_metrics_helper.py` — Evaluation helpers (frequency-offset RMSE, worst-node post-fault p95 error, unconditional offline threshold re-exceedance, total outage duration, overlapping ADEV, and TDEV of relative tracking errors).
- `src/compute_conditional_reloss.py` — Secondary analysis script reading frozen `results_summary/external_2026_core_summary.csv` and exporting `results_summary/external_2026_conditional_reloss.csv` (re-exceedance count and conditional re-exceedance among attained runs, `NaN` when `attained_count == 0`).
- `src/reproduce_2026_statistics.py` — Historical statistical verifier for the original Table S18 analysis reconstructing all 9 pre-specified 2026 hierarchical date-cluster 95% CIs (`10,000` resamples), Holm–Bonferroni `p`-values, and exact `2^20` sign-flip randomization `p`-values strictly from a single summary directory (`--summary-dir`, defaulting to `results_summary/`, reading `external_2026_by_date.csv`, `external_2026_rand_compound_by_date.csv`, and `external_2026_hierarchical_bootstrap_holm.csv` together to prevent mixing new and frozen summaries). Passing `--compare-frozen` additionally checks exact contrast-key agreement against `results_summary/external_2026_hierarchical_bootstrap_holm.csv` within explicit `1e-12` tolerance and exits non-zero on any missing/duplicate contrast, non-finite value, or out-of-tolerance difference.
- `src/frozen_historical/` — Byte-identical archival snapshots (`constructive_observers_v1_frozen_20251202.py`, `run_extension_study_v1_frozen_20251202.py`, `prepare_external_2026_products_frozen_20261203.py`, `constructive_observers_frozen_20261203.py`) preserved to satisfy historical SHA-256 locks while active CLI scripts (`src/run_extension_study.py`, `src/prepare_external_2026_products.py`, `src/run_external_2026_study.py`, `src/run_reserved_2025_extended_methods.py`) remain fully self-contained inside this public directory. The active `src/constructive_observers.py` differs from `constructive_observers_frozen_20261203.py` only in the `baseline/experiment` import path (line 20) and the stable timestamp sort of line 280 (see the tie-order note under Part B).
- `src/run_extension_study.py` & `configs/extension_freeze.json` — Contract-bound 2025 reserved-date replay for the locked 2-method extension (`bdsr`, `bdsr_async`; `12,000` outputs over `1,200` paired inputs). Prints CLI help when run without arguments; `--check-contract` verifies freeze hashes and summary counts; `--run-full` replays shards/full outputs into `results/extension_repro/` by default; `--merge` aggregates shards in `--out-dir`; and `--overwrite-summaries` is required to overwrite the shipped summaries in `results/extension_study/`.
- `src/run_reserved_2025_extended_methods.py` — Reserved 2025 evaluation of `dkcf`, `rdif`, and `bdsr_async_plus` (`--run-full`), plus host-PC CPython runtime/RAM/payload profiling (`--cost-only`), defaulting outputs to `results/reserved_2025_extended_repro/` unless `--overwrite-summaries` is passed.
- `src/prepare_external_2026_products.py` and `src/run_external_2026_study.py` implement the 2026 campaign across 20 CODE dates, the 24-hour windows, six matched CODE/GFZ dates and the randomized fault cases. `--check-manifests` checks the frozen files and counts. `--smoke-replay` runs one case without changing the tables.

### Complete numerical replay

Use the [experiment guide](analyses/experiments/README.md#replay-the-historical-2025-and-2026-campaigns-separately) to run all 2025 and 2026 cases in independent output directories. For the 78,660-output 2026 campaign alone, use the full workspace and a fresh output directory.

~~~sh
python -B src/run_external_2026_study.py --run-full --proc-dir "$AST_DATA/processed" \
  --out-dir "$WORK/study26" --workers 6
python -B src/reproduce_2026_statistics.py --summary-dir "$WORK/study26" --compare-frozen
python -B analyses/experiments/src/verify_campaign.py --public "$AST_PUBLIC" \
  --replay "$WORK/study26" --save "$WORK/verification26.json"
~~~

The cache in BDSR-Async and BDSR-Async+ processes equal timestamps in stable order. The frozen implementation used the platform-dependent default sort. Its historical bytes are retained in `src/frozen_historical/constructive_observers_frozen_20261203.py`. The manifest check verifies that the active implementation differs only by the baseline path and the stable sort. See the [tie-order controls](prior_sensitivity/README.md).

## Post hoc clock-prior sensitivity

The [Section S20 analysis](prior_sensitivity/README.md) examines 77,154 Galileo observer outputs after subtracting either a broadcast model or a fit to earlier CODE samples. Use the public reference workspace to regenerate the summary tables. Replaying the observations requires the full workspace.

~~~sh
python -B prior_sensitivity/src/summarize_prior_sensitivity.py \
  --dir prior_sensitivity/results --out-dir "$WORK/prior-tables"
~~~

## Build the interactive website

Edit the three HTML entry points, `docs/styles/` and `docs/scripts/` directly. The [site guide](docs/README.md) maps each change to its source. Opening the HTML files works offline without a build. To create the deployable site from a source archive, run the following command with Python 3.11 or later.

~~~sh
python -B src/build_site.py --out build/site
~~~

This assembles the existing display snapshots with versioned assets. It needs no scientific packages, satellite products, credentials or network access. The [Pages workflow](.github/workflows/pages.yml) runs the release checks, exercises the controls in Chrome and builds a downloadable preview. For automatic publication, select **Settings → Pages → Build and deployment → Source → GitHub Actions** once. Pull requests only build and test the preview.

## Regenerating figures

Use the full workspace for Figure 10 and the figure tests. One of the 28 renderer inputs, `analyses/experiments/results/event_steps.csv`, is reconstructed from locally obtained event-day products. The checked-in PDFs and viewers remain available without preparing the study.

The same ten figure definitions drive Matplotlib and Plotly. The two engines use the same tables and retain distinct print and screen layouts. The checked-in PDFs are 164 mm wide. Page generation and static output need no browser, remote JavaScript or external figure tool.

~~~sh
python -m pip install -r requirements-figures.txt
python src/render_figures.py --engine both --formats pdf png --dpi 600 --out build
python src/test_figures.py
~~~

With `--out build` the files land in `build/figures/` and `build/docs/`. The HTML renderer copies the editable site and regenerates `plots/` and `vendor/` from the verified study inputs and pinned dependencies. Keep output separate from reference files. Other rendering commands follow.

~~~sh
python src/render_figures.py --engine html --out build
python src/render_figures.py --formats pdf png svg --dpi 600 --out build
python src/render_figures.py --suite all --engine both --out build
~~~

The last command includes seven historical and diagnostic plots in `build/figures/diagnostics/`. They stay outside the ten-figure viewer. The renderer checks figure geometry. For the independent 10 February 2026 comparison plot, see the [supplementary analyses guide](analyses/README.md).

| Figure | What to inspect |
| --- | --- |
| 1 | Study design, causal observer paths and evaluation, including the full 2^20 sign-flip count |
| 2 | Reference-clock contrasts, nominal error and satellite-specific interventions |
| 3 | Jump and recovery checks. Fine dotted reference lines mark the event. The single observation at age 8 is reported separately. |
| 4–6 | Recovery, robustness, constrained scheduling and switching controls |
| 7 | Twenty-date validation and corrected compound-disturbance contrast |
| 8 | Stability of centred tracking residuals over the final 12 hours of the daily runs. Only two disjoint three-averaging-time intervals fit at 7,200 s. |
| 9 | Reliability metrics and computational costs |
| 10 | Prior mismatch in CODE, current correction, offset interventions and sparse contacts |


## Third-party data

The companion record supplies 32 unmodified GFZ originals and the authors' study tables. The remaining 140 originals, the 134 locally built NPZ archives and the six reconstructed tables stay outside both distributions. Keep the provider credits and comply with the applicable terms for any further use.

| Provider | Products | Official source | Terms | Attribution |
|---|---|---|---|---|
| **GFZ** | 31 Final files including the weekly summary, 1 Rapid clock | [GFZ products](https://isdc.gfz.de/gnss-products) | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | Cite Männel et al. (2020), GFZ Data Services, [Final](https://doi.org/10.5880/GFZ.1.1.2020.002) and [Rapid](https://doi.org/10.5880/GFZ.1.1.2020.003), and indicate changes |
| **CODE / AIUB** (University of Bern) | `COD0MGXFIN` MGEX final orbits and clocks (2025, 2026) | `https://www.aiub.unibe.ch/download/CODE_MGEX/CODE/` | [CODE citation guidance](https://www.bernese.unibe.ch/publist/publist_code.php) and applicable IGS terms | Cite Dach et al. (2024), DOI `10.48350/197028`, and Dach et al. (2026), DOI `10.48620/97775` (earlier MGEX series: Prange et al. 2016, DOI `10.7892/boris.75882`) |
| **IGS / DLR** | Satellite metadata SINEX, release 2441 (2025 study) and release 2446 (2026 study) | `https://files.igs.org/pub/station/general/old_sat_meta/igs_satellite_metadata_2441.snx` and `https://files.igs.org/pub/station/general/old_sat_meta/igs_satellite_metadata_2446.snx` | IGS Data and Product Disclaimer and Terms of Use (`https://www.igs.org/wp-content/uploads/2020/09/IGS-Data-and-Product-Disclaimer-and-Terms-of-Use-200805.pdf`) | Acknowledge IGS; cite Steigenberger & Montenbruck (2024), DOI `10.57677/metadata-sinex` |
| **IGS / BKG** | Merged broadcast navigation files `BRDC00WRD_S` and `BRDC00IGS_R`; 64 daily files, 2025–2026 | `https://igs.bkg.bund.de/root_ftp/IGS/BRDC/` | IGS Data and Product Disclaimer and Terms of Use | Acknowledge IGS and BKG |
| **CNES/CLS** | `GRG0OPSFIN` final clock (10 February 2026) | [CNES/CLS](https://igsac-cnes.cls.fr/html/products.html), Wuhan University IGS mirror | Provider and applicable IGS terms | Credit CNES/CLS and IGS, cite [Katsigianni et al. (2019)](https://doi.org/10.1016/j.asr.2018.08.035) |
| **ESA Navigation Support Office** | `ESA0MGNFIN` final clock (10 February 2026) | [ESA week 2405](https://navigation-office.esa.int/products/gnss-products/2405/) | [ESA terms](https://navigation-office.esa.int/Terms_and_Conditions.html) | ESA data and related analysis © Navigation Support Office at ESA/ESOC (2026) |

The prepared `.npz` arrays are built from the CODE, GFZ and IGS files by `src/prepare_development_products.py`, `src/prepare_validation_products.py`, `src/prepare_final_products.py`, `src/prepare_matched_products.py` and `src/prepare_external_2026_products.py`. The verifier compares 860 data arrays against `analyses/experiments/sources/member_sha256.json`. Respect the source terms for embedded data.

The frozen manifests retain some historical path strings to preserve the registered digests. Use the assembled paths in the commands above. See the [supplementary source notes](analyses/NOTICES.md) for clock-product coverage, citations and terms.

## Licensing

The [MIT licence](LICENSE) covers the original code. Original study graphics and the authors' aggregate results in the data record use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Provider terms and bundled software licences remain applicable. See [NOTICES.md](NOTICES.md).
