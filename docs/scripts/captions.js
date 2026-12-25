"use strict";

// The keys are stable figure identifiers used by incoming links.
const figureNotes = {
  Fig1: {
    title: "Study design and output selection",
    caption: "The historical benchmark, the held-out dates and the subsequent tests answer different"
      + " questions. Only track selection uses the smoothed network-wide statistic.",
  },
  Fig2: {
    title: "Frequency contrasts and the Galileo example",
    caption: "Panel (b) shows E16 on 10 July 2025. The E14 and E11 interventions change the forcing of the"
      + " whole network. These product patterns do not establish a satellite malfunction.",
  },
  Fig3: {
    title: "Jump response and the propagation bound",
    caption: "Fine dotted lines mark the jump at 2 h. At age τ = 8 there is a single candidate. Its mean and"
      + " 95th percentile coincide and are shown separately.",
  },
  Fig4: {
    title: "Reserved dates in 2025",
    caption: "Eleven estimators face the same inputs within each setting. The networks differ in their link"
      + " schedules and contact capacity.",
  },
  Fig5: {
    title: "Ablation and sensitivity",
    caption: "Development and validation runs isolate changes in the offset scale, precision weights and"
      + " release rule.",
  },
  Fig6: {
    title: "Contact limits and switching",
    caption: "The fixed schedules and the within-record transitions test different uses of edge memory. The"
      + " delayed-packet arm is a sensitivity test.",
  },
  Fig7: {
    title: "Twenty held-out dates in 2026",
    caption: "Compound results use the corrected burst transition. Intervals use paired date resampling."
      + " Runs on a date share the reference products.",
  },
  Fig8: {
    title: "Long windows and clock products",
    caption: "Panel (b) shows time deviation of the centred estimation residual on the final 12 h. It"
      + " excludes common clock motion. The six matched dates exclude 10 February.",
  },
  Fig9: {
    title: "Tracking and host-computer costs",
    caption: "Post-confirmation exceedance in (b) uses all runs as its denominator. The cost measurements in"
      + " (d) are from the 2025 host benchmark.",
  },
  Fig10: {
    title: "Correction suppression and recovery",
    caption: "Panel (a) uses CODE. The GFZ and ESA final clock files omit E14 on this date. Full-product"
      + " interventions and a same-state recomputation probe the effect of historical weighting. The"
      + " controlled offsets use a service-screened Galileo roster. In (e) and (f) the same contact can"
      + " repeat. In (f), λ = 0 removes the entire fixed model and λ = 1 leaves the input uncompensated."
      + " The oracle uses unavailable truth. The restricted rule updates the increment only at gaps of"
      + " 3–20 epochs.",
  },
};
