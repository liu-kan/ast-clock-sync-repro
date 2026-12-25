"use strict";

// Table S31e. Each row holds the day index and the least peak errors (ns)
// over all windows of 5, 15 and 30 consecutive samples, respectively.
function scorePairs(rows, comparison, days, hold, day, tenths) {
  const column = {5: 1, 15: 2, 30: 3}[hold];
  const readArm = name => rows[name]
    .filter(row => day === "all" || days[row[0]] === day)
    .map(row => row[column] * 299792458 / 1e7);

  const a = readArm(comparison.a);
  const b = readArm(comparison.b);
  if (!a.length || a.length !== b.length) throw new Error("Inconsistent paired rows");

  const threshold = tenths / 10;
  const counts = {both: 0, first: 0, second: 0, neither: 0};
  for (let i = 0; i < a.length; i++) {
    if (a[i] <= threshold) {
      if (b[i] <= threshold) counts.both++;
      else counts.first++;
    } else if (b[i] <= threshold) {
      counts.second++;
    } else {
      counts.neither++;
    }
  }
  return {a, b, ...counts, n: a.length, threshold};
}

function attainmentCurve(source, index, name) {
  const sorted = source.slice().sort((a, b) => a - b);
  const x = [0];
  const y = [0];
  const count = [0];
  for (let i = 0; i < sorted.length && sorted[i] <= 20; i++) {
    // One step per distinct tolerance. Keep the full denominator off scale.
    if (sorted[i + 1] === sorted[i]) continue;
    x.push(sorted[i]);
    y.push(100 * (i + 1) / sorted.length);
    count.push(i + 1);
  }
  x.push(20);
  y.push(y.at(-1));
  count.push(count.at(-1));

  return {
    x, y, name,
    customdata: count,
    type: "scatter",
    mode: "lines",
    line: {
      shape: "hv",
      simplify: false,
      color: index ? "#a24016" : "#155a97",
      width: 2.6,
      dash: index ? "dash" : "solid",
    },
    hovertemplate: "%{x:.3f} cm · %{customdata} of " + sorted.length + "<extra>" + name + "</extra>",
  };
}
