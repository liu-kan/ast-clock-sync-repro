"use strict";

// Classic scripts also work when the directory is opened directly via file://.
// Resolve the data directory against this script, even under a project subpath.
const studyPlots = Object.create(null);
const plotDirectory = new URL("../plots/", document.currentScript.src);
const loadingPlots = new Map();

function loadStudyPlot(key) {
  if (!/^[A-Za-z0-9]+$/.test(key)) {
    throw new Error("Invalid plot identifier");
  }
  if (studyPlots[key]) return Promise.resolve(studyPlots[key]);
  if (loadingPlots.has(key)) return loadingPlots.get(key);

  const request = new Promise((resolve, reject) => {
    const script = document.createElement("script");
    script.src = new URL(key + ".js", plotDirectory).href;
    script.onload = () => {
      if (studyPlots[key]) resolve(studyPlots[key]);
      else reject(new Error("Invalid plot file for " + key));
    };
    script.onerror = () => reject(new Error("Cannot open " + script.src));
    document.head.append(script);
  });
  loadingPlots.set(key, request);
  return request.finally(() => loadingPlots.delete(key));
}

function showPlotError(error) {
  console.error(error);
  const warning = document.getElementById("plot-error");
  warning.textContent = "Unable to display the chart. Keep the plots, scripts, styles and vendor folders beside the HTML pages.";
  warning.hidden = false;
}
