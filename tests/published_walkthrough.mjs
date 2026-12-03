// Browser walkthrough of "Load published experiment" (src/workspace.py serve).
//
//   node tests/published_walkthrough.mjs                        a fresh install: no research weights
//   node tests/published_walkthrough.mjs --models frozen        the frozen checkpoints on this machine
//   node tests/published_walkthrough.mjs --shot FILE.png        also save a full-page picture (2x)
//
// It starts the server on a free loopback port with its own work directory,
// presses "Load published experiment" and checks the four questions a scientist
// would ask. Every number on screen is compared with the record committed next
// to the data (examples/published/.../experiment.json) and with the command line
// (`python src/workspace.py published`), to the last digit. It also checks that
// the synthetic model is never used for real data, that the 1536-well plates are
// drawn with each well's source position, and that a new session returns to
// blinded mode. Needs Node with Playwright and Chromium.

import { createRequire } from "node:module";
import { spawn, spawnSync } from "node:child_process";
import fs from "node:fs";
import net from "node:net";
import os from "node:os";
import path from "node:path";
import { fileURLToPath } from "node:url";

const require = createRequire(import.meta.url);
const { chromium } = require("playwright");

const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const args = process.argv.slice(2);
const option = (name, fallback) => (args.includes(name) ? args[args.indexOf(name) + 1] : fallback);
const MODELS = option("--models", "synthetic-demo");
const PYTHON = option("--python", process.env.QHL_PYTHON || "python");
const SHOT = option("--shot", null);
const OUT = path.resolve(option("--out", fs.mkdtempSync(path.join(os.tmpdir(), "qhl-published-walkthrough-"))));
const WAIT = 240000;
const ENV = { ...process.env, OPENBLAS_NUM_THREADS: "1", OMP_NUM_THREADS: "1" };
const EXAMPLE = path.join(ROOT, "examples", "published", "gdsc2-talazoparib-sclc-1");
const record = JSON.parse(fs.readFileSync(path.join(EXAMPLE, "experiment.json"), "utf8"));

const checks = [];
function check(name, passed, detail = "") {
  checks.push({ name, passed: Boolean(passed), detail: String(detail) });
  console.log(`${passed ? "ok  " : "FAIL"}  ${name}${detail ? "  [" + detail + "]" : ""}`);
}
const freePort = () => new Promise((resolve, reject) => {
  const probe = net.createServer();
  probe.once("error", reject);
  probe.listen(0, "127.0.0.1", () => { const { port } = probe.address(); probe.close(() => resolve(port)); });
});

fs.mkdirSync(OUT, { recursive: true });
const workDir = path.join(OUT, "work");
const port = await freePort();
const base = `http://127.0.0.1:${port}`;
const server = spawn(PYTHON, [path.join(ROOT, "src", "workspace.py"), "--models", MODELS, "--work-dir", workDir,
  "serve", "--port", String(port)], { env: ENV, stdio: ["ignore", "pipe", "pipe"] });
let serverLog = "";
server.stdout.on("data", chunk => { serverLog += chunk; });
server.stderr.on("data", chunk => { serverLog += chunk; });
const stopped = new Promise(resolve => server.once("exit", resolve));
const stop = async () => {
  if (server.exitCode === null && server.signalCode === null) {
    server.kill("SIGTERM");
    const timer = setTimeout(() => server.kill("SIGKILL"), 5000);
    await stopped;
    clearTimeout(timer);
  }
};
process.on("exit", () => { if (server.exitCode === null && server.signalCode === null) server.kill("SIGKILL"); });

let browser;
let failed = false;
try {
  const started = Date.now();
  while (!serverLog.includes("QHL experiment workspace")) {
    if (server.exitCode !== null) throw new Error("the server stopped: " + serverLog);
    if (Date.now() - started > WAIT) throw new Error("the server did not start: " + serverLog);
    await new Promise(resolve => setTimeout(resolve, 200));
  }
  browser = await chromium.launch();
  const context = await browser.newContext({ viewport: { width: 1280, height: 1000 }, deviceScaleFactor: SHOT ? 2 : 1 });
  const page = await context.newPage();
  page.setDefaultTimeout(WAIT);
  const problems = [], outside = [];
  page.on("console", message => { if (message.type() === "error") problems.push("console: " + message.text()); });
  page.on("pageerror", error => problems.push("page: " + error.message));
  page.on("requestfailed", request => problems.push("request failed: " + request.url()));
  page.on("request", request => { const url = request.url(); if (!url.startsWith(base + "/") && !url.startsWith("data:")) outside.push(url); });
  const text = selector => page.locator(selector).textContent();
  const num = async selector => Number(await page.getAttribute(selector, "data-value"));
  const tab = async name => { await page.click(`#tab-${name}`); await page.waitForSelector(`#panel-${name}:not([hidden])`); };

  await page.goto(base + "/");
  await page.waitForSelector("#load-published");
  const state0 = await (await page.request.get(base + "/api/state")).json();
  check("the published experiment sits beside the synthetic example",
    (await text("#load-published")).trim() === "Load published experiment" && (await text("#load-example")).trim() === "Load synthetic example");
  check("a new session starts in blinded mode", state0.mode.blinded === true && (await page.getAttribute("#mode-blinded", "aria-pressed")) === "true");

  await page.click("#load-published");
  await page.waitForSelector("#published");
  const state = await (await page.request.get(base + "/api/state")).json();
  const weights = state.models.kind === "frozen";
  check("real data never use the synthetic model", state.models.kind !== "synthetic-demo" && !(await page.isVisible("#synthetic")), state.models.kind);
  check("the session is marked not blinded, because the outcomes are public", state.mode.blinded === false && (await text("#seal-box")).includes("Not blinded"));

  // --- the command line, on the same committed files ---------------------------------------------
  const cliDir = path.join(OUT, "cli");
  const cli = spawnSync(PYTHON, [path.join(ROOT, "src", "workspace.py"), "--models", MODELS, "--work-dir", workDir, "published", "--out", cliDir], { env: ENV, encoding: "utf8" });
  if (cli.status !== 0) throw new Error("workspace.py published failed: " + cli.stderr);
  const walk = JSON.parse(fs.readFileSync(path.join(cliDir, "walkthrough.json"), "utf8"));
  const [A, B] = record.cells;

  // --- 1. What was tested? --------------------------------------------------------------------------
  const q1 = await text("#q1");
  check("1: structure drawn", (await page.locator("#q1 .structure svg").count()) === 1);
  check("1: compound, both cell models, tissue, concentration, assay and exposure are named",
    ["talazoparib", A.name, B.name, A.sanger_model_id, B.sanger_model_id, A.rrid, "Small Cell Lung Cancer", record.dose.concentration_as_released, "CellTiter-Glo", "1536-well", "4 days"].every(s => q1.includes(s)));
  const hrefs = await page.$$eval("#q1 a", nodes => nodes.map(n => n.href));
  check("1: links to the source record (release file and data dictionary) and to the compound and cell records",
    hrefs.includes(record.study.url) && hrefs.includes(record.study.dictionary_url) && hrefs.includes(record.compound.pubchem_url) &&
    hrefs.includes(A.links.cell_model_passports) && hrefs.includes(B.links.cellosaurus), hrefs.length + " links");

  // --- 2. What happened? -----------------------------------------------------------------------------
  for (const [label, cell] of [["A", A], ["B", B]]) {
    const percent = await num(`td[data-measured-percent="${cell.name}"]`), log2 = await num(`td[data-measured-log2="${cell.name}"]`);
    check(`2: ${cell.name} measured value equals the committed record and the command line`,
      percent === cell.expected.percent_of_vehicle && log2 === cell.expected.log2 && log2 === walk.q2[label.toLowerCase()].measured.value,
      `${percent.toFixed(2)}% · ${log2}`);
  }
  const diffCells = await page.$$eval("#q2-difference td[data-value]", nodes => nodes.map(n => Number(n.dataset.value)));
  check("2: signed difference A − B in percentage points and log2 equals the record",
    diffCells[0] === record.expected.A_minus_B.percentage_points && diffCells[1] === record.expected.A_minus_B.log2, diffCells.join(" · "));
  check("2: one plain-English sentence says which line was inhibited more", (await text("#q2-sentence")) === walk.q2.sentence, walk.q2.sentence);
  const plateRows = await page.$$eval("#q2-table tr[data-plate-row]", rows => rows.map(r => [r.dataset.plateRow, ...[...r.querySelectorAll("td[data-value]")].map(td => Number(td.dataset.value))]));
  const plateOk = plateRows.length === record.plates.length && plateRows.every(([barcode, percent, log2]) => {
    const p = record.plates.find(x => x.barcode === barcode);
    return p && percent === 100 * p.viability && log2 === p.log2;
  });
  check("2: every plate's reading, controls and normalized value are shown and equal the record", plateOk, `${plateRows.length} plates`);
  const q2 = await text("#q2");
  check("2: controls, replicates and the absence of a collapsed source value are explained",
    q2.includes("DMSO wells (tag NC-1)") && q2.includes("blank wells") && q2.includes("median across plates") && q2.includes("nothing here is a collapsed value"));

  // --- 3. What did QHL predict? ----------------------------------------------------------------------
  const statuses = await page.$$eval("#q3-table tr[data-q3-model]", rows => rows.map(r => r.dataset.status || "measured"));
  if (weights) {
    let same = true;
    for (const p of walk.q3.predictions) {
      const a = await num(`#q3-table tr[data-q3-model="${p.model}"] td[data-cell="A"]`), b = await num(`#q3-table tr[data-q3-model="${p.model}"] td[data-cell="B"]`);
      if (a !== p.a || b !== p.b) same = false;
    }
    check("3: each prediction on screen equals the command line's, to the last digit", same);
    check("3: the E2 ordering is shown as wrong", (await text('#q3-table tr[data-q3-model="E2_expression"]')).includes("wrong order"));
    check("3: E0 and E1 have no cell term and say so", (await text('#q3-table tr[data-q3-model="E0_dose_median"]')).includes("no cell term"));
    check("3: checkpoint, reference group and training status are stated",
      (await text("#q3")).includes("qhl-hts002-equation-candidate-0.3.0-E2_expression") && (await text("#q3")).includes("Reference group") && (await text("#q3")).includes("not_in_prism_split"));
  } else {
    check("3: without research weights every prediction reads unavailable", statuses.filter(s => s !== "measured").every(s => s === "unavailable") && statuses.length === 5, statuses.join());
    check("3: the measurements stay visible and the synthetic model is named as a separate choice",
      (await text("#q3-unavailable")).includes("Load synthetic example") && Number.isFinite(await num(`td[data-measured-log2="${A.name}"]`)));
  }

  // --- 4. What might explain the difference? ---------------------------------------------------------
  const q4 = await text("#q4");
  check("4: the published association, its source, cell context and measurement are shown",
    q4.includes("SLFN11") && q4.includes("Murai") && q4.includes("NCI-60, pan-cancer; 36 small cell lung cancer lines") && q4.includes("Pearson r = 0.62"));
  check("4: a published association is kept apart from a model feature", q4.includes("literature") && q4.includes("model feature"));
  check("4: the source's own values for the two lines are shown", q4.includes("6.54") && q4.includes("12.07"));
  check("4: the page says directly that the association does not explain this pair", (await text("#q4-verdict")).startsWith("No."));
  check(weights ? "4: the model's own gene terms are shown, and SLFN11 is not among its genes" : "4: model features need the research weights, and the page says so",
    weights ? (await text("#q4-model")).includes("SLFN11 is not one of the 200 genes") : (await text("#q4-model")).includes("not installed"));

  // --- the pair view, the plate and the session ----------------------------------------------------
  check("the two-cell comparison opens on the published pair",
    (await page.inputValue("#pair-a")) === A.name && (await page.inputValue("#pair-b")) === B.name &&
    Number(await page.getAttribute('#pair-table tr[data-pair="Measured viability"] td.diff', "data-value")) === record.expected.A_minus_B.log2);
  if (SHOT) await page.screenshot({ path: SHOT, fullPage: true });
  await tab("plate");
  await page.click('button[data-plate="54357"]');
  check("a 1536-well plate is drawn as 32 × 48", (await page.getAttribute("#plate-grid", "data-format")) === "1536" &&
    (await page.locator("#plate-grid .well").count()) === 1536);
  await page.click('#plate-grid .well[data-well="M32"]');
  check("the talazoparib well shows its source position and raw reading", (await text("#well-detail")).includes("POSITION 608") && (await text("#well-detail")).includes("40329"));
  await page.click("#new-session");
  await page.waitForFunction(() => document.querySelector("#mode-blinded").getAttribute("aria-pressed") === "true");
  const fresh = await (await page.request.get(base + "/api/state")).json();
  check("after the published experiment, a new session is blinded again", fresh.mode.blinded === true && fresh.published === null);
  await page.click("#load-example");
  await page.waitForFunction(() => document.querySelectorAll("#results-table tr[data-row]").length > 0);
  const synthetic = await (await page.request.get(base + "/api/state")).json();
  check("the synthetic example is still its own choice and still runs blinded",
    synthetic.published === null && synthetic.mode.blinded === true && synthetic.mode.acceptance.sealed_before_outcomes === true && synthetic.models.kind === state0.models.kind);
  check("the page asked nothing of any other host", outside.length === 0, outside.slice(0, 3).join(" "));
  check("no console error, page error or failed request", problems.length === 0, problems.slice(0, 3).join(" | "));

  failed = checks.some(c => !c.passed);
  const summary = { models: state.models.kind, passed: checks.filter(c => c.passed).length, failed: checks.filter(c => !c.passed).length, checks, out: OUT };
  fs.writeFileSync(path.join(OUT, "published-walkthrough-result.json"), JSON.stringify(summary, null, 1));
  console.log(`\n${summary.passed} checks passed, ${summary.failed} failed (${state.models.kind}).`);
} catch (error) {
  failed = true;
  console.error("Walkthrough stopped: " + (error && error.stack ? error.stack : error));
  console.error(serverLog);
} finally {
  if (browser) await browser.close();
  await stop();
}
process.exit(failed ? 1 : 0);
