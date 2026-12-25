"use strict";

// Scalar recurrence in Supplementary Section S14.2a.
// The control and the shared link use thousandths of ns per 30 s internally.
const unit = 0.08339102379953801;

function historyRun(nIn, nOut, milli, useHistory) {
  let E = milli / 1000 / unit;
  let C = 360;
  let H = 1;
  const phase = [0];
  const step = [0];
  const gain = [0];
  const memory = [1];

  for (let k = 1; k < 480; k++) {
    const norm = Math.hypot(k, 1) * E;
    const G = norm > 0 ? Math.min(1, 2.5 * Math.sqrt(1.5 + 2 * C) / norm) : 1;
    const mu = (nIn + nOut * H) / (nIn + nOut);
    const gamma = 1.6 * nOut * G * H / (mu + nIn + nOut * G * H);

    C = Math.max(2, .9 * C + .025 * (1 + k * k) * (gamma * E) ** 2);
    E *= 1 - gamma;
    if (useHistory) H = .95 * H + .05 * Math.max(.15, G);

    phase.push(k * E * unit / 2);
    step.push(E * unit);
    gain.push(gamma);
    memory.push(H);
  }

  // Scan the actual errors before applying the log chart's display floor.
  let best = Infinity;
  let blockStart = 240;
  let confirmation = null;
  for (let start = 240; start <= 465; start++) {
    let peak = 0;
    for (let j = start; j < start + 15; j++) peak = Math.max(peak, phase[j]);
    if (peak < best) {
      best = peak;
      blockStart = start;
    }
    if (peak <= 2 * unit && confirmation === null) {
      confirmation = (start + 14 - 240) * 30;
    }
  }
  return {phase, step, gain, memory, best, blockStart, confirmation, met: confirmation !== null};
}
