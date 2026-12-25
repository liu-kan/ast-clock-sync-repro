# Interactive satellite clock figures

Open [the figure viewer](index.html) in a browser. Keep the complete directory together.
The three pages can run offline, including when opened as local files. No server or CDN is required.

- [Figure 3](index.html#Fig3) compares the jump response and propagation bound.
- [Figure 10](index.html#Fig10) shows the correction and recovery experiments.
- [Theorem 1](recovery.html#3-1-6000-phase) compares two history settings at 6 ns per 30 s.
- [Table S31e](hold.html#ramp24/15/all/50) changes the tolerance and duration used to score paired runs.

The study [software](https://doi.org/10.5281/zenodo.24902925) and
[data record](https://doi.org/10.5281/zenodo.25623032) are separate.

## Editing the software release

Edit the files under `docs/` in the source tree. A published build groups the same assets
under content-dependent paths. Changes in the build directory will not update the source.

| To change | Edit |
| --- | --- |
| Page structure, controls, instructions and links | `index.html`, `hold.html`, `recovery.html` |
| Appearance and narrow-screen layout | `styles/common.css` and the stylesheet for each page |
| Figure titles and captions | `scripts/captions.js` |
| Navigation, zoom and deep links | `scripts/figures.js` |
| Scoring descriptions and labels | `scripts/comparisons.js` |
| Table S31e computation and controls | `scripts/criteria.js` and `scripts/hold.js` |
| Theorem 1 recurrence and controls | `scripts/history.js` and `scripts/recovery.js` |
| Shared local script loader | `scripts/plots.js` |

The browser requests one figure or score group at a time. The files in `plots/` contain
only the displayed series, drawing instructions, interval limits, dates and paired peak
scores. The small assignment around each JSON value lets local pages load it as a classic
script. No JavaScript modules or network data requests are needed.

## Preview and build

From the software root with Python 3.11 or later, run the following commands.
The build uses the standard library. The logic checks use Node.js 22 or later.
The final command opens the built pages in headless Chrome. Set `CHROME_BIN` to the
path of the browser if it is not on the command path as `google-chrome`.

~~~sh
python -B src/build_site.py --check
node --test tests/site.test.mjs
python -B src/build_site.py --out build/site
node tests/browser.mjs build/site
~~~

Open `build/site/index.html`, or serve the entire `build/site/` directory on a static host.
The builder checks dependencies before writing. It refuses to replace modified output.
To record intentional website changes in the release index, run
`python -B src/build_site.py --check --refresh-index`, inspect the diff in
`analyses/SHA256SUMS`, then run `python -B src/verify_analyses.py`.
Only `docs/` entries are refreshed. Source code and protocol changes require independent review.

## Regenerate scientific displays

Keep manual edits out of `plots/` and `vendor/`. In a fully prepared study workspace with
the figure requirements installed, run `python -B src/render_figures.py --engine html --out build`.
This regenerates the plotted values, the font stylesheet and the local copy of Plotly.js in
`build/docs/`. It copies the editable pages, styles and scripts from the study workspace.
Compare the results before updating the source release. Use `python -B src/test_figures.py`
for the scientific checks. The full workspace is required for Figure 10.

Plotly.js 4.1.1 is the unmodified runtime distributed with Plotly.py 7.2.0.
Its three viewers share one copy. The font stylesheet contains two DejaVu Sans subsets.
The vendor directory includes the Plotly.js MIT and DejaVu notices.

## GitHub Pages

Select **Settings → Pages → Build and deployment → Source → GitHub Actions** once.
The workflow in `.github/workflows/pages.yml` tests each push and pull request.
Download the `interactive-site` artifact from the run summary, extract the whole archive
and open `index.html`. Previews expire after seven days. Preview jobs have read access only.
Production pushes and manual runs can deploy after Pages is enabled. Use
**Actions → Interactive figures → Run workflow** to rebuild after enabling Pages.
Only the site is published. No study workspace, product cache or private token is needed.
