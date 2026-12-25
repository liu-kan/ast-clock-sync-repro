// Exercise the built offline pages in Chrome. No server, npm packages or open
// debugging ports are needed. Use CHROME_BIN to select a local Chromium build.
import assert from "node:assert/strict";
import {spawn} from "node:child_process";
import {mkdtemp, rm} from "node:fs/promises";
import {tmpdir} from "node:os";
import {join, resolve} from "node:path";
import {pathToFileURL} from "node:url";
import {setTimeout as delay} from "node:timers/promises";

const site = resolve(process.argv[2] || "build/site");
const profile = await mkdtemp(join(tmpdir(), "clock-figures-"));
const browser = spawn(process.env.CHROME_BIN || "google-chrome", [
  "--headless", "--disable-gpu", "--disable-background-networking", "--no-first-run",
  "--remote-debugging-pipe", "--user-data-dir=" + profile, "about:blank",
], {stdio: ["ignore", "ignore", "inherit", "pipe", "pipe"]});

const pending = new Map();
const failures = [];
let serial = 0;
let sessionId;
let buffer = "";

// The Chrome DevTools pipe sends one zero-terminated JSON message per request.
function send(method, params = {}, session = sessionId) {
  return new Promise((resolve, reject) => {
    const id = ++serial;
    const timer = setTimeout(() => {
      pending.delete(id);
      reject(new Error("Timeout: " + method));
    }, 15000);
    pending.set(id, response => {
      clearTimeout(timer);
      pending.delete(id);
      if (response.error) reject(new Error(method + ": " + response.error.message));
      else resolve(response.result);
    });
    browser.stdio[3].write(JSON.stringify({id, method, params, sessionId: session}) + "\0");
  });
}

function rejectPending(error) {
  for (const finish of pending.values()) finish({error});
}
browser.on("error", rejectPending);
browser.stdio[3].on("error", rejectPending);
const exited = new Promise(resolve => browser.once("close", code => {
  rejectPending(new Error("Chrome closed with code " + code));
  resolve();
}));
browser.stdio[4].setEncoding("utf8");
browser.stdio[4].on("data", chunk => {
  buffer += chunk;
  let end;
  while ((end = buffer.indexOf("\0")) !== -1) {
    const message = JSON.parse(buffer.slice(0, end));
    buffer = buffer.slice(end + 1);
    pending.get(message.id)?.(message);
    if (message.method === "Runtime.exceptionThrown") {
      const info = message.params.exceptionDetails;
      failures.push(info.exception?.description || info.text);
    }
    if (message.method === "Network.requestWillBeSent") {
      const url = message.params.request.url;
      if (/^https?:/.test(url)) failures.push("Unexpected network request: " + url);
    }
  }
});

async function evaluate(expression) {
  const reply = await send("Runtime.evaluate", {expression, returnByValue: true});
  if (reply.exceptionDetails) throw new Error(reply.exceptionDetails.exception?.description || expression);
  return reply.result.value;
}

async function waitFor(condition) {
  const deadline = Date.now() + 15000;
  while (Date.now() < deadline) {
    assert.deepEqual(failures, []);
    try {
      if (await evaluate("Boolean(" + condition + ")")) return;
    } catch (error) {
      // Chrome may replace the previous execution context during Page.navigate.
      if (!/context was destroyed|Cannot find context/i.test(error.message)) throw error;
    }
    await delay(80);
  }
  throw new Error("Page did not reach: " + condition);
}

async function open(name, hash, selector) {
  const url = pathToFileURL(join(site, name + ".html")).href;
  const navigation = await send("Page.navigate", {url: url + hash});
  assert.ok(!navigation.errorText, navigation.errorText);
  await waitFor("location.href.startsWith(" + JSON.stringify(url) + ") && document.readyState === 'complete'"
    + " && document.querySelector('" + selector + " svg.main-svg') && !document.querySelector('#plot-error:not([hidden])')");
}

async function exercise() {
  const {targetId} = await send("Target.createTarget", {url: "about:blank"});
  ({sessionId} = await send("Target.attachToTarget", {targetId, flatten: true}));
  await send("Page.enable");
  await send("Runtime.enable");
  await send("Network.enable");
  await send("Emulation.setDeviceMetricsOverride", {width: 1280, height: 960, deviceScaleFactor: 1, mobile: false});

  await open("index", "#Fig3", "#chart");
  await waitFor("document.querySelector('#scroll').getAttribute('aria-busy') === 'false'");
  assert.equal(await evaluate("document.querySelector('#pick').value"), "Fig3");
  assert.equal(await evaluate("document.querySelector('#chart').data.length"), 12);
  await evaluate("document.querySelector('#zoom').click()");
  assert.equal(await evaluate("document.querySelector('#zoom').getAttribute('aria-pressed')"), "true");
  await evaluate("document.querySelector('#zoom').click()");
  for (let n = 1; n <= 10; n++) {
    await evaluate("location.hash = '#Fig" + n + "'");
    await waitFor("document.querySelector('#pick').value === 'Fig" + n + "'"
      + " && document.querySelector('#scroll').getAttribute('aria-busy') === 'false'"
      + " && document.querySelector('#chart svg.main-svg')");
  }

  await send("Emulation.setDeviceMetricsOverride", {width: 390, height: 900, deviceScaleFactor: 1, mobile: true});
  await open("recovery", "#3-1-6000-phase", "#figure");
  assert.equal(await evaluate("Number(document.querySelector('#offset').value)"), 6);
  await evaluate("document.querySelector('#edgeLow').click()");
  await waitFor("document.querySelector('#mark0').textContent === 'Criterion met'");
  assert.equal(await evaluate("document.querySelector('#amount').value"), "5.409");
  await evaluate("document.querySelector('#edgeHigh').click()");
  await waitFor("document.querySelector('#mark0').textContent === 'Not attained'");
  await evaluate("document.querySelector('#offset').value = '7.208'; document.querySelector('#offset').dispatchEvent(new Event('input'))");
  await waitFor("document.querySelector('#amount').value === '7.208' && document.querySelector('#mark1').textContent === 'Not attained'");

  await open("hold", "#E14/15/all/50", "#chart");
  await waitFor("document.querySelector('#count0').textContent === '63 / 96'");
  assert.equal(await evaluate("document.querySelector('#count1').textContent"), "93 / 96");
  await evaluate("document.querySelector('#reset').click()");
  await waitFor("document.querySelector('#count0').textContent === '48 / 576'");
  await evaluate("document.querySelector('#high').click()");
  await waitFor("document.querySelector('#unit').textContent === '10.0 cm'");
  assert.deepEqual(failures, []);
  console.log("Chrome verified the ten figures, zoom, thresholds, paired counts and local asset loading.");
}

try {
  await exercise();
} finally {
  browser.kill();
  await exited;
  await rm(profile, {recursive: true, force: true, maxRetries: 3});
}
