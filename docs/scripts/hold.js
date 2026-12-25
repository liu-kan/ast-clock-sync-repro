"use strict";

(() => {
  const get = id => document.getElementById(id);
  const defaults = ["ramp24", 15, "all", 50];
  const days = studyPlots.days;
  const chart = get("chart");
  let revision = 0;

  for (const [name, pair] of Object.entries(comparisons)) {
    get("case").add(new Option(pair.title, name));
  }
  get("day").add(new Option("All 32 dates", "all"));
  for (const label of days) get("day").add(new Option(label, label));

  function plotLayout(threshold) {
    return {
      margin: {t: 16, r: 16, l: 59, b: 57},
      showlegend: false,
      dragmode: false,
      font: {family: "system-ui, sans-serif", size: 13, color: "#142c40"},
      xaxis: {
        title: {text: "Tolerance (cm)", standoff: 9},
        range: [0, 20.08], dtick: 5, fixedrange: true, gridcolor: "#e2e9ef", zeroline: false,
      },
      yaxis: {
        title: {text: "Attainment (%)", standoff: 6},
        range: [-2, 103], dtick: 25, fixedrange: true, gridcolor: "#d2dce6", zeroline: false,
      },
      shapes: [{
        type: "line", x0: threshold, x1: threshold, y0: -2, y1: 103,
        line: {color: "#455767", width: 1.4, dash: "dot"},
      }],
      hovermode: "closest",
      hoverlabel: {namelength: -1},
    };
  }

  async function paint() {
    const current = ++revision;
    const key = get("case").value;
    const hold = Number(get("hold").value);
    const day = get("day").value;
    const tenths = Math.round(10 * get("range").value);
    const pair = comparisons[key];
    get("plot-error").hidden = true;
    chart.setAttribute("aria-busy", "true");
    try {
      const rows = await loadStudyPlot(pair.group);
      if (current !== revision) return;
      const {a, b, first, second, both, neither, n, threshold} = scorePairs(rows, pair, days, hold, day, tenths);

      get("link").href = "#" + [key, hold, day, tenths].join("/");
      get("unit").textContent = threshold.toFixed(1) + " cm";
      get("design").textContent = pair.note;
      get("label0").textContent = pair.first;
      get("label1").textContent = pair.second;
      get("count0").textContent = (first + both) + " / " + n;
      get("count1").textContent = (second + both) + " / " + n;
      get("pair").textContent = "Both " + both + "   ·   First only " + first
        + "   ·   Second only " + second + "   ·   Neither " + neither;
      get("span").textContent = hold + " samples over " + ((hold - 1) * 30) + " s at "
        + (threshold * 1e7 / 299792458).toFixed(4) + " ns";

      const curves = [attainmentCurve(a, 0, pair.first), attainmentCurve(b, 1, pair.second)];
      chart.setAttribute("aria-label", pair.first + " " + (first + both) + " of " + n + ", "
        + pair.second + " " + (second + both) + " of " + n + ". Threshold " + threshold + " cm.");
      await Plotly.react(chart, curves, plotLayout(threshold), {
        displayModeBar: false, responsive: true, scrollZoom: false,
      });
    } catch (error) {
      if (current === revision) showPlotError(error);
    } finally {
      if (current === revision) chart.setAttribute("aria-busy", "false");
    }
  }

  function restore(state) {
    let [key, hold, day, tenths] = state;
    if (state.length !== 4 || !Object.hasOwn(comparisons, key) || ![5, 15, 30].includes(+hold)
        || (day !== "all" && !days.includes(day)) || !Number.isInteger(+tenths) || +tenths < 5 || +tenths > 200) {
      [key, hold, day, tenths] = defaults;
    }
    get("case").value = key;
    get("hold").value = String(hold);
    get("day").value = day;
    get("range").value = String(tenths / 10);
    paint();
  }

  for (const id of ["case", "hold", "day"]) get(id).onchange = paint;
  get("range").oninput = paint;
  for (const [id, value] of [["low", 2.5], ["base", 5], ["high", 10]]) {
    get(id).onclick = () => {
      get("range").value = String(value);
      paint();
    };
  }
  get("reset").onclick = () => restore(defaults);
  const fromHash = () => restore(location.hash.slice(1).split("/"));
  window.addEventListener("hashchange", fromHash);
  fromHash();
})();
