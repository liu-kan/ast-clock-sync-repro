"use strict";

(() => {
  const get = id => document.getElementById(id);
  const picker = get("pick");
  const chart = get("chart");
  const frame = get("scroll");
  const wrap = get("wrap");
  const keys = Object.keys(figureNotes);
  const zoom = get("zoom");
  let enlarged = false;
  let size;
  let revision = 0;

  // Derive the standard GitHub Pages project URL without fixing an owner or name.
  const source = get("study-source");
  const owner = /^([a-z0-9-]+)\.github\.io$/i.exec(location.hostname);
  const project = /^\/([a-z0-9_.-]+)(?:\/|$)/i.exec(location.pathname);
  if (location.protocol === "file:") {
    source.href = "README.md";
    source.textContent = "Study guide";
  } else if (owner && project && !/\.html?$/i.test(project[1])) {
    source.href = "https://github.com/" + owner[1] + "/" + project[1];
    source.textContent = "Study repository";
  }

  keys.forEach((key, i) => picker.add(new Option("Figure " + (i + 1), key)));

  function fit() {
    if (!size) return;
    const available = frame.clientWidth;
    const width = enlarged ? Math.max(1260, available * 1.35) : available;
    const scale = width / size.width;
    chart.style.transform = "scale(" + scale + ")";
    wrap.style.width = width + "px";
    wrap.style.height = Math.ceil(size.height * scale) + "px";
  }

  // Plotly measures labels on first draw. Wait for the two embedded font weights.
  const fonts = document.fonts?.load
    ? Promise.allSettled([400, 700].map(w => document.fonts.load(w + ' 16px "DejaVu Sans"')))
    : Promise.resolve();

  async function show(requested) {
    const current = ++revision;
    const key = keys.includes(requested) ? requested : keys[0];
    picker.value = key;
    const note = figureNotes[key];
    const title = "Figure " + (picker.selectedIndex + 1) + ". " + note.title;
    get("title").textContent = title;
    get("caption").textContent = note.caption;
    get("link").href = "#" + key;
    get("guide").textContent = (key === "Fig1" ? "" : "Hover over a data point or table cell to inspect its value. ")
      + "Use the arrow buttons to change figures.";
    document.title = title + " | Correction suppression in satellite clock observers";
    get("plot-error").hidden = true;
    frame.scrollLeft = 0;
    frame.setAttribute("aria-busy", "true");
    try {
      history.replaceState(null, "", "#" + key);
    } catch {
      // Some local file viewers do not support history updates.
    }

    try {
      const [spec] = await Promise.all([loadStudyPlot(key), fonts]);
      if (current !== revision) return;  // Ignore a late response after navigation.
      size = spec.layout;
      fit();
      // Plotly mutates its input. Leave the cached snapshot unchanged on return visits.
      const {data, layout} = structuredClone(spec);
      await Plotly.newPlot(chart, data, layout, {
        displayModeBar: false,
        scrollZoom: false,
        responsive: false,
        mathjax: false,
      });
    } catch (error) {
      if (current === revision) showPlotError(error);
    } finally {
      if (current === revision) frame.setAttribute("aria-busy", "false");
    }
  }

  function step(delta) {
    show(keys[(picker.selectedIndex + delta + keys.length) % keys.length]);
  }

  picker.onchange = () => show(picker.value);
  get("prev").onclick = () => step(-1);
  get("next").onclick = () => step(1);
  zoom.onclick = () => {
    enlarged = !enlarged;
    zoom.setAttribute("aria-pressed", String(enlarged));
    zoom.textContent = enlarged ? "Fit width" : "Enlarge";
    fit();
  };
  window.addEventListener("hashchange", () => show(location.hash.slice(1)));
  window.addEventListener("resize", fit);
  show(location.hash.slice(1));
})();
