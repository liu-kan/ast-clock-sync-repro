"use strict";

// Order here determines the menu. Names a and b refer to paired score arms.
const comparisons = {
  ramp24: {
    group: "ramp24",
    title: "Imposed ±24 ns per 30 s",
    a: "ramp24",
    b: "ramp24_H1",
    first: "Adaptive history",
    second: "History fixed at 1",
    note: "Service screen, fixed prior, T0. The leading imposed increment has magnitude 24 ns per 30 s."
      + " Compare history settings on identical perturbations.",
  },
  ramp20: {
    group: "ramp20",
    title: "Imposed ±20 ns per 30 s",
    a: "ramp20",
    b: "ramp20_H1",
    first: "Adaptive history",
    second: "History fixed at 1",
    note: "Service screen, fixed prior, T0. The leading imposed increment has magnitude 20 ns per 30 s."
      + " Compare history settings on identical perturbations.",
  },
  ramp16: {
    group: "ramp16",
    title: "Imposed ±16 ns per 30 s",
    a: "ramp16",
    b: "ramp16_H1",
    first: "Adaptive history",
    second: "History fixed at 1",
    note: "Service screen, fixed prior, T0. The leading imposed increment has magnitude 16 ns per 30 s."
      + " Compare history settings on identical perturbations.",
  },
  ramp12: {
    group: "ramp12",
    title: "Imposed ±12 ns per 30 s",
    a: "ramp12",
    b: "ramp12_H1",
    first: "Adaptive history",
    second: "History fixed at 1",
    note: "Service screen, fixed prior, T0. The leading imposed increment has magnitude 12 ns per 30 s."
      + " Compare history settings on identical perturbations.",
  },
  ramp8: {
    group: "ramp8",
    title: "Imposed ±8 ns per 30 s",
    a: "ramp8",
    b: "ramp8_H1",
    first: "Adaptive history",
    second: "History fixed at 1",
    note: "Service screen, fixed prior, T0. The leading imposed increment has magnitude 8 ns per 30 s."
      + " Compare history settings on identical perturbations.",
  },
  ramp4: {
    group: "ramp4",
    title: "Imposed ±4 ns per 30 s",
    a: "ramp4",
    b: "ramp4_H1",
    first: "Adaptive history",
    second: "History fixed at 1",
    note: "Service screen, fixed prior, T0. The leading imposed increment has magnitude 4 ns per 30 s."
      + " Compare history settings on identical perturbations.",
  },
  normal: {
    group: "contacts",
    title: "T2/1 under nominal",
    a: "T2_normal",
    b: "long_normal",
    first: "Original difference",
    second: "Difference over 3–20 epochs",
    note: "Service screen, fixed prior, T2/1. Under nominal conditions the restricted rule keeps the"
      + " phase correction but updates the increment only if a sample 3–20 epochs old is available.",
  },
  clock_jump: {
    group: "contacts",
    title: "T2/1 under phase step",
    a: "T2_clock_jump",
    b: "long_clock_jump",
    first: "Original difference",
    second: "Difference over 3–20 epochs",
    note: "Service screen, fixed prior, T2/1. Under phase step conditions the restricted rule keeps the"
      + " phase correction but updates the increment only if a sample 3–20 epochs old is available.",
  },
  storm_100: {
    group: "contacts",
    title: "T2/1 under mixed stress",
    a: "T2_storm_100",
    b: "long_storm_100",
    first: "Original difference",
    second: "Difference over 3–20 epochs",
    note: "Service screen, fixed prior, T2/1. Under mixed stress conditions the restricted rule keeps the"
      + " phase correction but updates the increment only if a sample 3–20 epochs old is available.",
  },
  E14: {
    group: "priors",
    title: "E14 prior alone",
    a: "raw",
    b: "E14",
    first: "No prior",
    second: "Prior on E14",
    note: "Full product roster, nominal T0. Change the clock input for E14 alone. All satellites and"
      + " inter-satellite errors remain in the experiment.",
  },
  E11: {
    group: "priors",
    title: "E11 prior alone",
    a: "raw",
    b: "E11",
    first: "No prior",
    second: "Prior on E11",
    note: "Full product roster, nominal T0. Change the clock input for E11 alone. All satellites and"
      + " inter-satellite errors remain in the experiment.",
  },
  prior: {
    group: "priors",
    title: "Prior on the full roster",
    a: "raw",
    b: "frozen",
    first: "No prior",
    second: "Fixed prior",
    note: "Full product roster, nominal T0. Compare clock inputs with the observer history active. The"
      + " selected broadcast record is held for the full window.",
  },
  raw: {
    group: "priors",
    title: "History with no prior",
    a: "raw",
    b: "raw_H1",
    first: "Adaptive history",
    second: "History fixed at 1",
    note: "Full product roster, nominal T0, no prior. Keep the instantaneous robust weight in both runs.",
  },
  frozen: {
    group: "priors",
    title: "History with fixed prior",
    a: "frozen",
    b: "frozen_H1",
    first: "Adaptive history",
    second: "History fixed at 1",
    note: "Full product roster, nominal T0, fixed prior. Keep the instantaneous robust weight in both"
      + " runs.",
  },
  contacts: {
    group: "contacts",
    title: "Geometry and T1/1",
    a: "screen",
    b: "T1",
    first: "T0",
    second: "T1/1",
    note: "Service screen, fixed prior, nominal inputs. T0 uses the geometry schedule. T1/1 allows at"
      + " most one contact per node and epoch.",
  },
  interval: {
    group: "contacts",
    title: "T1/1 and T2/1",
    a: "T1",
    b: "T2_normal",
    first: "T1/1",
    second: "T2/1",
    note: "Service screen, fixed prior, nominal inputs. The two one-contact schedules differ in"
      + " persistence, setup and delivery. This contrast does not isolate one of those factors.",
  },
};
