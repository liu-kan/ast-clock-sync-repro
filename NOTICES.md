# License Scope and Third-Party Notices

This repository uses different licenses for different classes of material.

## Copyright

Copyright (c) 2026 The Authors.

This copyright notice applies to the original source code, the original aggregate summary
datasets, and the original manuscript figures in this repository. Third-party GNSS products
(IGS, CODE/AIUB, GFZ) and publisher PDFs are not covered by this notice or by the MIT /
CC BY 4.0 licenses above.

| Material | License | Location |
|---|---|---|
| Original source code (Python scripts, viewer template, configs, manifests) | MIT | `LICENSE` |
| Original aggregate summary datasets | CC BY 4.0 | `results/`, `results_summary/`, `prior_sensitivity/results/` |
| Original manuscript figures | CC BY 4.0 | `figures/Fig1.pdf`–`Fig10.pdf` and the manuscript graphics in `docs/index.html` |
| Plotly.js embedded in the three offline viewers | MIT, with bundled notices retained | [Plotly.js license](licenses/Plotly-js-MIT.txt) and `docs/*.html` |
| DejaVu Sans font subsets embedded in the PDFs and the standalone viewer | Bitstream Vera and applicable font notices | [Font license](licenses/DejaVu-Sans.txt) |
| Third-party GNSS products (IGS, CODE/AIUB, GFZ, CNES/CLS, ESA) | Provider terms; not included in this repository | Zenodo input data record (https://doi.org/{{ZENODO_DATA_DOI}}) or provider downloads |
| Publisher PDFs / externally sourced literature | Provider terms; not included | — |

The root `LICENSE` file contains the MIT text and applies to the original source code only. It does not apply to the original summary datasets or figures, which are released under CC BY 4.0, nor to any third-party material.

CC BY 4.0: https://creativecommons.org/licenses/by/4.0/

Third-party GNSS products are not included in this repository. They are published unmodified, under their providers' terms, in the Zenodo input data record (https://doi.org/{{ZENODO_DATA_DOI}}), except the ESA event-day clock, which `analyses/event_day/products.py --fetch` downloads from ESA and verifies. See [Input data](README.md#input-data) in the README for the data record and the official download and preparation workflow.

The manuscript PDFs are generated with Matplotlib. The interactive figures use Plotly.js. The original data and graphics in the viewer carry the same attribution as the print figures. The embedded library and font software retain their respective licenses.

See [additional sources and notices](analyses/NOTICES.md) for the supplementary analyses, including ESA and CNES/CLS clock products and the distinction between a source archive and a project web page.

## Historical verification scope

The release audit verified (i) file integrity and absence of restricted third-party data, (ii) statistical reproduction from the shipped summary tables (9 Table S18 contrasts, 10,000-draw cluster bootstrap, Holm-Bonferroni, exact 2^20 sign-flip checks), and (iii) the observer code path via a bounded smoke replay. It did not execute the full public download → prepare → replay chain end-to-end; readers should follow README Part B to obtain and prepare the third-party inputs.
