# License Scope and Third-Party Notices

This repository uses different licenses for different classes of material.

## Copyright

Copyright (c) 2026 The Authors.

This copyright notice applies to the original source code, the original aggregate summary
datasets in the companion record, and the manuscript figures in this repository. Third-party GNSS products
(IGS, CODE/AIUB, GFZ) and publisher PDFs are not covered by this notice or by the MIT /
CC BY 4.0 licenses above.

| Material | License | Location |
|---|---|---|
| Original source code (Python scripts, viewer template, configs, manifests) | MIT | `LICENSE` |
| Original aggregate summary datasets | CC BY 4.0 | Companion data record, under `02_Study_Reference/` |
| Original manuscript figures | CC BY 4.0 | `figures/Fig1.pdf`–`Fig10.pdf` and the manuscript graphics in `docs/index.html` |
| Plotly.js shared by the three offline viewers | MIT, with bundled notices retained | [Plotly.js license](licenses/Plotly-js-MIT.txt) and `docs/vendor/plotly.min.js` |
| DejaVu Sans font subsets embedded in the PDFs and the offline viewer | Bitstream Vera and applicable font notices | [Font license](licenses/DejaVu-Sans.txt) |
| Third-party GNSS products (IGS, CODE/AIUB, GFZ, CNES/CLS, ESA) | Provider terms; not included in this repository | GFZ originals in the companion record and other products from providers |
| Publisher PDFs / externally sourced literature | Provider terms; not included | — |

The root `LICENSE` file contains the MIT text and applies to the original source code only. It does not apply to the original summary datasets or figures, which are released under CC BY 4.0, nor to any third-party material.

CC BY 4.0: https://creativecommons.org/licenses/by/4.0/

The companion data record includes 32 GFZ originals with separate Final and Rapid credits. It also contains the authors' reference tables, acquisition utility and verification program. Its licence guide distinguishes results, provenance and provider material. The 140 other originals, 134 prepared archives and six reconstructed tables stay local. See [Input data](README.md#input-data).

The original Matplotlib PDFs and Plotly pages carry the authors' graphics licence. The interactive pages use visualisation snapshots under `docs/plots/` and share a local copy of Plotly.js. The library, font subsets and licence notices are under `docs/vendor/`. The library and fonts retain their own licences.

See the [supplementary notices](analyses/NOTICES.md) for product credits, the event-day comparison and the distinction between a hosting service and a product provider.
