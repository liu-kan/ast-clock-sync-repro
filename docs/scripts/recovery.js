"use strict";

(() => {
  const get = id => document.getElementById(id);
  const designs = studyPlots.recovery;
  const graph = get("graph");
  const number = get("amount");
  const slider = get("offset");
  const select = get("view");
  const canvas = get("figure");
  const timeline = Array.from({length: 479}, (_, i) => i + 1);
  const views = {
    phase: ["Relative phase RMSE (ns)", "The dotted line marks the phase criterion."],
    step: ["Increment error contrast (ns per epoch)", "This contrast is twice the per-group increment error magnitude."],
    gain: ["Fraction corrected", "The fraction corrected on each update depends on the joint gate and local normalization."],
    memory: ["Cross-group history", "Internal links retain unit history. The memory floor for cross-group links is 0.15."],
  };

  let design = designs["3-1"];
  let milli = 6000;
  let mode = "phase";
  let pending = false;

  function interval([low, high]) {
    return high ? low + "–" + high : "Above 24";
  }

  // Both the table and selector use the same verified interval file.
  for (const [key, entry] of Object.entries(designs)) {
    const {n_in: within, n_out: across, on, off} = entry;
    const name = within + " within + " + across + " across";
    const total = within + across;
    graph.add(new Option(name + " (" + total + " total)", key));
    const row = get("limits").insertRow();
    row.id = "row-" + key;
    for (const value of [within, across, total, interval(on), interval(off)]) {
      row.insertCell().textContent = value;
    }
    const button = document.createElement("button");
    button.id = "load-" + key;
    button.type = "button";
    button.textContent = "Select";
    button.setAttribute("aria-label", "Select " + within + " within and " + across + " across");
    button.onclick = () => set(key, milli, mode);
    row.insertCell().append(button);
  }

  function schedule() {
    if (pending) return;
    pending = true;
    requestAnimationFrame(() => {
      pending = false;
      paint().catch(showPlotError);
    });
  }

  function set(key, amount, kind) {
    design = designs[key];
    milli = Number.isFinite(amount) ? Math.max(0, Math.min(24000, Math.round(amount))) : 6000;
    mode = kind;
    graph.value = key;
    select.value = mode;
    // Both HTML controls use ns per 30 s. Only the URL and model use integer steps.
    number.value = (milli / 1000).toFixed(3);
    slider.value = number.value;
    get("link").href = "#" + [key, milli, mode].join("-");
    get("edgeLow").textContent = "Try " + design.on[0];
    get("edgeHigh").textContent = "Try " + design.on[1];
    for (const id of Object.keys(designs)) {
      get("row-" + id).setAttribute("data-selected", id === key ? "yes" : "no");
    }
    schedule();
  }

  function describe(runs, log) {
    runs.forEach((run, i) => {
      get("mark" + i).textContent = run.met ? "Criterion met" : "Not attained";
      get("mark" + i).className = run.met ? "status met" : "status";
      get("limit" + i).textContent = interval(i ? design.off : design.on);
      get("best" + i).textContent = run.best < .0001
        ? "<0.0001 ns" : run.best.toFixed(run.best < 1 ? 4 : 2) + " ns";
      get("at" + i).textContent = run.met ? run.confirmation + " s" : "—";
    });
    const message = runs[0].met ? "Both settings meet the criterion."
      : runs[1].met ? "Only the observer with history fixed at one meets the criterion."
        : "Both settings miss the criterion.";
    get("interpret").textContent = message + " Each node has " + design.n_in
      + " contacts within its group and " + design.n_out + " across groups.";
    get("note").textContent = views[mode][1] + " Shading marks the evaluation window."
      + (log ? " Log scale. Values below 0.0001 are shown at the lower edge." : "")
      + " Coincident curves may overlap.";
  }

  function drawLayout(log, floor) {
    const shapes = [{
      type: "rect", xref: "x", x0: 240, x1: 479, yref: "paper", y0: 0, y1: 1,
      line: {width: 0}, fillcolor: "#edf5f4", layer: "below",
    }];
    const annotations = [{
      xref: "x", x: 360, yref: "paper", y: 1.01, yanchor: "bottom", showarrow: false,
      text: "Evaluation", font: {color: "#35635b", size: 12},
    }];
    if (mode === "phase") {
      shapes.push({
        type: "line", xref: "x", x0: 0, x1: 479, yref: "y", y0: 2 * unit, y1: 2 * unit,
        line: {color: "#4f5262", width: 1.5, dash: "dot"},
      });
      annotations.push({
        x: 478, y: Math.log10(2 * unit), xanchor: "right", yanchor: "bottom",
        showarrow: false, text: "0.1668 ns", bgcolor: "#edf5f4",
        font: {size: 11, color: "#424353"},
      });
    }

    const narrow = canvas.clientWidth < 490;
    const style = {
      gridcolor: "#d8e2e8", zeroline: false, fixedrange: true, showline: true,
      linecolor: "#8da4b5", automargin: true, tickfont: {size: 12},
    };
    const yaxis = {
      ...style,
      title: {text: views[mode][0], font: {size: narrow ? 12 : 14}},
      type: log ? "log" : "linear",
      range: log ? [-4.12, mode === "phase" ? 3.95 : 1.55] : [0, 1.045],
    };
    if (log) {
      yaxis.tickmode = "array";
      yaxis.tickvals = [.0001, .001, .01, .1, 1, 10];
      if (mode === "phase") yaxis.tickvals.push(100, 1000);
      yaxis.ticktext = yaxis.tickvals.map(x => x === floor ? "≤0.0001" : String(x));
    }
    return {
      margin: {l: narrow ? 64 : 91, r: 19, b: 54, t: 30},
      font: {family: "system-ui, sans-serif", size: 13, color: "#173549"},
      showlegend: false, hovermode: "x unified", hoverlabel: {namelength: -1},
      shapes, annotations, yaxis,
      xaxis: {
        ...style,
        title: {text: "Epoch (30 s per update)", font: {size: 14}},
        range: [0, 479], tickmode: "array",
        tickvals: narrow ? [1, 120, 240, 360, 479] : [1, 60, 120, 180, 240, 300, 360, 420, 479],
      },
    };
  }

  async function paint() {
    get("plot-error").hidden = true;
    const runs = [true, false].map(on => historyRun(design.n_in, design.n_out, milli, on));
    const log = mode === "phase" || mode === "step";
    const floor = .0001;
    describe(runs, log);
    const traces = runs.map((run, i) => ({
      type: "scatter", x: timeline,
      y: run[mode].slice(1).map(z => log ? Math.max(floor, z) : z),
      customdata: run[mode].slice(1).map(z => log && z < floor ? "<0.0001" : z.toPrecision(5)),
      mode: "lines", name: i ? "History fixed at one" : "Full OMCO",
      line: {
        color: i ? "#b44321" : "#155a97", width: i ? 2.3 : 2.85,
        dash: i ? "dash" : "solid", simplify: false,
      },
      hovertemplate: "%{customdata}<extra>%{fullData.name}</extra>",
    }));
    await Plotly.react(canvas, traces, drawLayout(log, floor), {
      displayModeBar: false, responsive: true, scrollZoom: false, displaylogo: false,
    });
  }

  function restore() {
    const match = location.hash.match(/^#(\d+-\d+)-(\d{1,5})-(phase|step|gain|memory)$/);
    if (match && Object.hasOwn(designs, match[1]) && Number(match[2]) <= 24000) {
      set(match[1], Number(match[2]), match[3]);
    } else {
      set("3-1", 6000, "phase");
    }
  }

  number.onchange = () => set(graph.value, number.value === "" ? milli : Number(number.value) * 1000, mode);
  slider.oninput = () => set(graph.value, Number(slider.value) * 1000, mode);
  graph.onchange = () => set(graph.value, milli, mode);
  select.onchange = () => set(graph.value, milli, select.value);
  get("inside").onclick = () => set("3-1", milli, mode);
  get("across").onclick = () => set("2-2", milli, mode);
  get("edgeLow").onclick = () => set(graph.value, 1000 * Number(design.on[0]), "phase");
  get("edgeHigh").onclick = () => set(graph.value, 1000 * Number(design.on[1]), "phase");
  get("reset").onclick = () => set("3-1", 6000, "phase");
  window.addEventListener("hashchange", restore);
  window.addEventListener("resize", schedule);
  restore();
})();
