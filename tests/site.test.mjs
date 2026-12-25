// Run with "node --test tests/site.test.mjs". No browser, downloads or npm install.
import assert from "node:assert/strict";
import {readFileSync} from "node:fs";
import {join, resolve} from "node:path";
import {test} from "node:test";
import {fileURLToPath, pathToFileURL} from "node:url";
import {createContext, runInContext, Script} from "node:vm";

const root = process.env.SITE_DIR
  ? resolve(process.env.SITE_DIR)
  : fileURLToPath(new URL("../docs/", import.meta.url));
const read = path => readFileSync(path, "utf8");
const files = page => [...read(join(root, page + ".html")).matchAll(/<script defer src="([^"]+)"/g)]
  .map(match => join(root, match[1]));

function load(page) {
  const context = createContext({URL});
  const runtime = files(page);
  const requested = [];
  const run = code => runInContext(code, context);
  const execute = path => runInContext(read(path), context, {filename: path});

  // Model script loading relative to the loader's real source path. The browser
  // test separately exercises rendering and controls against the built files.
  context.document = {
    currentScript: {src: pathToFileURL(runtime[1]).href},
    createElement: tag => {
      assert.equal(tag, "script");
      return {};
    },
    head: {
      append(script) {
        const path = fileURLToPath(script.src);
        requested.push(path);
        queueMicrotask(() => {
          execute(path);
          script.onload();
        });
      },
    },
  };
  for (const path of runtime.slice(1, -1)) execute(path);
  new Script(read(runtime.at(-1)));  // Parse the DOM controller without a browser.
  return {run, requested, plot: run("loadStudyPlot")};
}

test("The plot loader resolves offline paths, caches visits and preserves all ten figures", async () => {
  const {run, plot, requested} = load("index");
  const keys = Object.keys(run("figureNotes"));
  assert.deepEqual(keys, Array.from({length: 10}, (_, i) => "Fig" + (i + 1)));
  const [first, repeated] = await Promise.all([plot("Fig3"), plot("Fig3")]);
  assert.equal(first, repeated);
  assert.equal(first, await plot("Fig3"));
  assert.equal(requested.length, 1);
  assert.throws(() => plot("../private"), /Invalid/);

  const expected = [0, 18, 12, 33, 38, 14, 41, 15, 40, 37];
  for (const [i, key] of keys.entries()) {
    const {data, layout} = await plot(key);
    assert.equal(data.length, expected[i]);
    assert.ok(layout.width > 0 && layout.height > 0);
    const labels = layout.annotations.map(a => a.text);
    if (key === "Fig1") assert.ok(labels.some(t => t.includes("2<sup>20</sup> sign flips")));
    if (key === "Fig3") assert.ok(labels.includes("Age 8  ·  1 case"));
  }
  assert.equal(requested.length, 10);
});

test("The two-group recurrence agrees with all certified endpoints", () => {
  const {run} = load("recovery");
  const designs = run("studyPlots.recovery");
  const simulate = run("historyRun");
  assert.equal(Object.keys(designs).length, 6);
  for (const design of Object.values(designs)) {
    for (const active of [true, false]) {
      const [low, high] = active ? design.on : design.off;
      const result = text => simulate(design.n_in, design.n_out, Math.round(1000 * Number(text)), active);
      assert.ok(result(low).met);
      if (high) assert.equal(result(high).met, false);
    }
  }
  assert.equal(simulate(3, 1, 6000, true).confirmation, null);
  assert.equal(simulate(3, 1, 6000, false).confirmation, 420);
});

test("All criterion contrasts preserve paired runs and use the full denominator", async () => {
  const {run, plot} = load("hold");
  const days = run("studyPlots.days");
  const cases = run("comparisons");
  const score = run("scorePairs");
  const curve = run("attainmentCurve");
  assert.equal(days.length, 32);
  assert.equal(Object.keys(cases).length, 16);
  for (const [key, pair] of Object.entries(cases)) {
    const rows = await plot(pair.group);
    const perDay = key.startsWith("ramp") ? 18 : 3;
    for (const hold of [5, 15, 30]) {
      for (const day of ["all", ...days]) {
        let previous = 0;
        for (const tolerance of [5, 25, 50, 100, 200]) {
          const {first, second, both, neither, n} = score(rows, pair, days, hold, day, tolerance);
          assert.equal(n, perDay * (day === "all" ? 32 : 1));
          assert.equal(first + second + both + neither, n);
          assert.ok(both >= previous);
          previous = both;
          if (key === "E14" && day === "all" && hold === 15 && tolerance === 50) {
            assert.deepEqual([second + neither, first + neither], [33, 3]);
          }
        }
      }
    }
  }
  const steps = curve([1, 1, 2, 21], 0, "example");
  assert.deepEqual([...steps.y], [0, 50, 75, 75]);
});
