// Browser test of the research beta's one comparison path (the workspace's Compare tab), run from a clone.
//
//   node tests/research_beta.mjs                          as the clone is: no weights, no private cache
//   node tests/research_beta.mjs --archive FILE.zip       also import the official GDSC2 8.5 archive on the page
//   node tests/research_beta.mjs --shots DIR              also save screenshots
//
// The engine's Python is read from QHL_PYTHON (or --python). Run with the interpreter that has the
// engine's dependencies, e.g. QHL_PYTHON=/path/to/venv/bin/python; with a bare `python` that lacks them
// the server starts but reports no models, and the walkthrough then waits for a page it cannot draw.
//
// With the research weights installed (the frozen checkpoints and the public PRISM 19Q4 and DepMap 24Q4 inputs
// they read; docs/research-beta.md, "Research weights") the same script checks the frozen viability predictions. It starts `python src/workspace.py serve` (models "auto", as the launch command does)
// on a free loopback port with its own empty work directory, and walks the first five steps for three comparisons
// (step 6, the prediction for a researcher's own drug and cells, is checked for its model-absent state):
//
//   1. the committed Tahoe-100M pair (Topotecan, BT-474 vs SW480, RNA-defined cycling fraction);
//   2. the published GDSC2 pair (talazoparib, NCI-H1105 vs NCI-H146, viability), before and after the import;
//   3. the SYNTHETIC example: a supported pair, an unfamiliar structure, and a tumor-derived sample.
//
// Every number the page shows is compared with `python src/workspace.py compare` and with an independent
// source: `src/cell_state_view.py`, `src/compare_example.py check`, `src/published_example.py check` and the
// registered values in examples/published/.../experiment.json. Needs Node with Playwright and Chromium.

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
const PYTHON = option("--python", process.env.QHL_PYTHON || "python");
const ARCHIVE = option("--archive", null) ? path.resolve(option("--archive", null)) : null;
const SHOTS = option("--shots", null) ? path.resolve(option("--shots", null)) : null;
const OUT = path.resolve(option("--out", fs.mkdtempSync(path.join(os.tmpdir(), "qhl-research-beta-"))));
const WAIT = 300000;
const ENV = { ...process.env, OPENBLAS_NUM_THREADS: "1", OMP_NUM_THREADS: "1" };
const TOPOTECAN = "topotecan (hydrochloride)";
const record = JSON.parse(fs.readFileSync(path.join(ROOT, "examples", "published", "gdsc2-talazoparib-sclc-1", "experiment.json"), "utf8"));
const VIABILITY = ["E0_dose_median", "E1_tissue", "E2_expression", "E2_scaled"];
const CELL_STATE = ["M0_no_change", "M1_drug_dose", "M2_drug_dose_composition", "M2b_slope"];

const checks = [];
function check(name, passed, detail = "") {
  checks.push({ name, passed: Boolean(passed), detail: String(detail) });
  console.log(`${passed ? "ok  " : "FAIL"}  ${name}${detail ? "  [" + detail + "]" : ""}`);
}
const close = (a, b, tol = 1e-9) => a !== null && b !== null && a !== undefined && b !== undefined && Math.abs(Number(a) - Number(b)) <= tol;
const sign = v => (v > 0 ? "+" : v < 0 ? "−" : "");
const fmt = v => sign(v) + Math.abs(v).toFixed(3);
const fmtPp = v => `${sign(v)}${Math.abs(v).toFixed(1)} pp`;

function python(argv, cwd = ROOT) {
  const run = spawnSync(PYTHON, argv, { cwd, env: ENV, encoding: "utf8", maxBuffer: 1 << 28 });
  if (run.status !== 0) throw new Error(`${argv.join(" ")} failed: ${run.stderr.slice(-2000)}`);
  return JSON.parse(run.stdout);
}
const cliWork = path.join(OUT, "cli-work");
const compareCli = (...more) => python([path.join("src", "workspace.py"), "--work-dir", cliWork, "compare", ...more]);

async function freePort() {
  return new Promise(resolve => {
    const probe = net.createServer();
    probe.listen(0, "127.0.0.1", () => { const { port } = probe.address(); probe.close(() => resolve(port)); });
  });
}

fs.mkdirSync(OUT, { recursive: true });
if (SHOTS) fs.mkdirSync(SHOTS, { recursive: true });
const workDir = path.join(OUT, "work");
const port = await freePort();
const base = `http://127.0.0.1:${port}`;
const server = spawn(PYTHON, [path.join(ROOT, "src", "workspace.py"), "--work-dir", workDir, "serve", "--port", String(port)],
  { cwd: ROOT, env: ENV, stdio: ["ignore", "pipe", "pipe"] });
let serverLog = "";
server.stdout.on("data", c => { serverLog += c; });
server.stderr.on("data", c => { serverLog += c; });
process.on("exit", () => { if (server.exitCode === null) server.kill("SIGKILL"); });

let browser, failed = false, stage = "start";
try {
  const started = Date.now();
  while (!serverLog.includes("Helios experiment workspace")) {
    if (server.exitCode !== null) throw new Error("the server stopped: " + serverLog);
    if (Date.now() - started > WAIT) throw new Error("the server did not start: " + serverLog);
    await new Promise(r => setTimeout(r, 200));
  }
  browser = await chromium.launch();
  const context = await browser.newContext({ viewport: { width: 1280, height: 1000 }, deviceScaleFactor: SHOTS ? 2 : 1 });
  const page = await context.newPage();
  page.setDefaultTimeout(WAIT);
  const problems = [], outside = [];
  page.on("console", m => { if (m.type() === "error" && !m.text().includes("409")) problems.push("console: " + m.text()); });
  page.on("pageerror", e => problems.push("page: " + e.message));
  page.on("requestfailed", r => problems.push("request failed: " + r.url()));
  page.on("request", r => { const u = r.url(); if (!u.startsWith(base + "/") && !u.startsWith("data:")) outside.push(u); });
  const text = sel => page.locator(sel).first().textContent();
  const attr = (sel, name) => page.getAttribute(sel, name);
  const value = async sel => { const v = await attr(sel, "data-value"); return v === null ? null : Number(v); };
  // A comparison can arrive in two passes: the drug and endpoint first, the chosen pair a moment later.
  // Waiting only for the fields asked about would read the page mid-render, so the panel also has to stop
  // changing before anything is checked.
  const rendered = async want => {
    await page.waitForFunction(w => {
      const d = (document.querySelector("#panel-compare") || { dataset: {} }).dataset;
      return Object.entries(w).every(([k, v]) => d[k] === v);
    }, want);
    await page.waitForFunction(() => {
      const el = document.querySelector("#panel-compare");
      const now = el ? JSON.stringify({ ...el.dataset }) : "";
      const was = window.__panelWas;
      window.__panelWas = now;
      return was === now;                       // two reads in a row agree, so the render has finished
    }, null, { polling: 400 });
  };
  const shot = async name => { if (SHOTS) await page.screenshot({ path: path.join(SHOTS, `research-beta-${name}.png`), fullPage: true }); };
  const cellText = (row, role) => text(`#cmp-table tr[data-row="${row}"] td[data-role="${role}"]`);

  await page.goto(base + "/");
  const state0 = await (await page.request.get(base + "/api/state")).json();
  const weights = state0.models.kind === "frozen";
  console.log(`models on this machine: ${state0.models.kind}${weights ? " (research weights installed)" : ""}`);

  // --- 1. the committed Tahoe-100M pair: RNA-defined cycling fraction --------------------------------
  stage = "cycling";
  // Since the Studio became the application's front door, the address opens on My case and Compare is a tab
  // the researcher chooses. Choosing it is the first step of this walkthrough, not an assumption about the page.
  check("the address opens on My case, not on a comparison",
    (await page.getAttribute("#tab-mycase", "aria-pressed")) === "true" && (await page.isHidden("#panel-compare")));
  await page.click("#tab-compare");
  await rendered({ drug: TOPOTECAN, endpoint: "cycling" });
  check("the Compare tab opens with the committed two-line example",
    (await page.locator("#panel-compare").isVisible()) && (await attr("#panel-compare", "data-a")) === "CVCL_0179" &&
    (await attr("#panel-compare", "data-b")) === "CVCL_0546" && (await attr("#panel-compare", "data-dose")) === "0.5");
  check("cycling: the endpoint box names RNA-defined cycling fraction and percentage points",
    (await text("#cmp-endpoint")).includes("RNA-defined cycling fraction") && (await text("#cmp-endpoint")).includes("percentage points"));
  const cyc = compareCli("--drug", TOPOTECAN);
  const lines = {};
  for (const line of ["CVCL_0179", "CVCL_0546"])
    lines[line] = python([path.join("src", "cell_state_view.py"), "--drug", "Topotecan (hydrochloride)", "--dose", "0.5", "--line", line]);
  const stored = python([path.join("src", "compare_example.py"), "check"]);
  let cycOk = true, cycDetail = [];
  for (const [i, role] of [[0, "A"], [1, "B"]]) {
    const side = cyc.cells[i], shown = await value(`#cmp-table td[data-kind="measured"][data-role="${role}"]`);
    const independent = lines[side.id].summary.measured_delta_pp_mean;
    const recomputed = stored.measured_changes.filter(r => r.cell_line === side.id).map(r => r.recomputed);
    const mean = recomputed.reduce((a, b) => a + b, 0) / recomputed.length;
    const okText = (await cellText("measured", role)).startsWith(fmtPp(shown));
    cycOk = cycOk && close(shown, side.measured.value) && close(shown, independent) && close(shown, mean) && okText;
    cycDetail.push(`${side.id} ${fmtPp(shown)}`);
    for (const m of CELL_STATE.slice(1)) {
      const p = side.predictions.find(x => x.model === m);
      const s = await value(`#cmp-table tr[data-row="${m}"] td[data-role="${role}"]`);
      cycOk = cycOk && close(s, p.value) && close(s, lines[side.id].summary.predicted_delta_pp_mean[m]);
    }
  }
  const cycDiff = await value('#cmp-table td[data-kind="measured-difference"]');
  check("cycling: measured changes and held-out predictions equal the CLI, cell_state_view.py and the stored phase counts",
    cycOk && stored.ok && close(cycDiff, cyc.difference.measured), cycDetail.join(", ") + `, A − B ${fmtPp(cycDiff)}`);
  check("cycling: only cell-state models are shown; M0 is the no-change reference",
    (await page.locator(VIABILITY.map(m => `#cmp-table tr[data-row="${m}"]`).join(",")).count()) === 0 &&
    (await text('#cmp-table tr[data-row="M0_no_change"]')).toLowerCase().includes("reference"));
  check("cycling: the plate disagreement of SW480 and the shared treated wells are stated",
    (await text("#cmp-result")).includes("SW480 (CVCL_0546): its 2 plates differ by") && (await text("#cmp-result")).includes("same treated well"));
  check("cycling source: the pinned Tahoe-100M release is linked and every well is listed",
    (await text("#cmp-dataset")).includes("Tahoe-100M") &&
    (await page.$$eval("#cmp-source a", ns => ns.map(n => n.href))).some(h => h.includes("349e2a55f5538a3e73b32a06c6bdd8e9e87011e8")) &&
    (await page.locator("#cmp-wells tr").count()) >= 5);
  // What a researcher reads on screen, checked against the committed example file read here directly (not
  // through Python): the two cell models, the dose, the unit, and each prediction as the mean of the
  // per-plate predictions recorded in the file.
  const example = JSON.parse(fs.readFileSync(path.join(ROOT, "examples", "compare", "tahoe-topotecan-bt474-sw480.json"), "utf8"));
  const pickText = async sel => page.$eval(sel, s => s.options[s.selectedIndex].textContent);
  let recOk = true; const recDetail = [];
  for (const [i, role] of [[0, "A"], [1, "B"]]) {
    const line = example.lines[i];
    for (const m of CELL_STATE.slice(1)) {
      const recorded = line.predictions.map(p => p[m]).reduce((a, b) => a + b, 0) / line.predictions.length;
      const s = await value(`#cmp-table tr[data-row="${m}"] td[data-role="${role}"]`);
      recOk = recOk && close(s, recorded);
      if (m === "M1_drug_dose") recDetail.push(`${line.cell_name} M1 ${fmtPp(s)}`);
    }
  }
  // Named parts, so a failure says which one: a bare && chain only ever reports "false".
  const parts = {
    "cell A": (await pickText("#cmp-a")).includes("BT-474"),
    "cell B": (await pickText("#cmp-b")).includes("SW480"),
    dose: (await pickText("#cmp-dose")).startsWith("0.5 µM"),
    "units A": (await cellText("measured", "A")).includes("pp"),
    "units B": (await cellText("measured", "B")).includes("pp"),
    "recorded predictions": recOk,
    "release link": await page.$$eval("#cmp-source a", (ns, rel) => ns.some(n => n.href === rel), example.release),
  };
  const missing = Object.entries(parts).filter(([, ok]) => !ok).map(([name]) => name);
  check("cycling: on screen, BT-474 and SW480 at 0.5 µM, in pp, with the predictions recorded in the committed example",
    missing.length === 0,
    recDetail.join(", ") + `; source ${example.release.split("/tree/")[1].slice(0, 7)}` +
    (missing.length ? `; FAILED: ${missing.join(", ")}; on screen A="${await pickText("#cmp-a")}" B="${await pickText("#cmp-b")}" dose="${await pickText("#cmp-dose")}"` : ""));
  const litCards = await page.locator("#cmp-lit-records .lit-rec").count();
  check("cycling literature: the measured records for the compound are listed with their source",
    litCards > 0 && (await text("#cmp-lit-counts")).length > 0 && (await page.$$eval("#cmp-lit a", ns => ns.some(n => /pubmed|doi\.org|ebi\.ac\.uk/.test(n.href)))),
    `${litCards} records`);
  // Laptop width (this page is 1280 px wide): every record keeps the assay, exposure, finding and source in
  // their own labelled fields, at a readable size, with no sideways scrolling.
  const readable = await page.$$eval("#cmp-lit-records .lit-rec", cards => cards.map(card => {
    const field = label => [...card.querySelectorAll(".lit-fields > div")].find(d => d.querySelector("dt").textContent === label);
    const box = n => n ? n.getBoundingClientRect() : null;
    const parts = { assay: field("Assay and endpoint"), exposure: field("Exposure"), source: field("Source"), finding: card.querySelector(".lit-finding") };
    return Object.fromEntries(Object.entries(parts).map(([k, n]) => [k, n ? { w: box(n).width, right: box(n).right,
      px: parseFloat(getComputedStyle(n.querySelector("dd") || n).fontSize), text: (n.querySelector("dd") || n).textContent.trim() } : null]));
  }));
  const wide = await page.evaluate(() => document.documentElement.scrollWidth <= window.innerWidth);
  const badCards = readable.filter(c => Object.values(c).some(f => !f || !f.text || f.px < 13 || f.right > 1280) ||
    c.assay.w < 600 || c.source.w < 600 || c.exposure.w < 150);
  check("cycling literature at 1280 px: assay, exposure, finding and source are each readable in every record",
    readable.length === litCards && badCards.length === 0 && wide,
    `${readable.length} records; first: ${readable[0] ? `${readable[0].finding.text} | ${readable[0].exposure.text}` : "none"}`);
  check("cycling: the mechanism annotation change between ChEMBL releases is stated", (await text("#cmp-mechanism")).includes("ChEMBL 35"));
  const step6 = await (await page.request.get(base + "/api/cycle/status")).json();
  await rendered({ cycle: step6.kind });
  check("step 6: without the frozen cycle-response model the page says so, lists the rebuild commands and switches Predict off; with it, the track record is shown",
    step6.kind === "absent"
      ? (await page.locator("#cyc-absent").isVisible()) && (await page.locator("#cyc-run").isDisabled()) &&
        (await text("#cyc-absent")).includes("python src/cycle_response.py freeze-model") && (await page.locator("#cyc-prediction").count()) === 0
      : (await page.locator("#cyc-run").isEnabled()) && (await page.locator("#cyc-absent").count()) === 0,
    `model: ${step6.kind}`);
  await shot("1-cycling");

  // --- 2. the published GDSC2 pair: viability ---------------------------------------------------------
  stage = "published, before import";
  await page.click("#load-published");
  await rendered({ drug: "talazoparib", endpoint: "viability" });
  const [A, B] = record.cells;
  check("published: 'Load published experiment' opens the pair at the registered dose",
    (await attr("#panel-compare", "data-a")) === A.name && (await attr("#panel-compare", "data-b")) === B.name &&
    (await text("#cmp-pick")).includes("4 d as recorded"));
  check("published: the endpoint box names viability, log2(viability / vehicle) and the exposure note",
    (await text("#cmp-endpoint")).includes("log2(viability / vehicle) on the same plate") &&
    (await text("#cmp-endpoint")).includes("These plates record four days from treatment to readout"));
  check("published source: release file, Genome Research Limited credit and Sanger's data policy",
    (await page.$$eval("#cmp-source a", ns => ns.map(n => n.href))).includes(record.study.url) &&
    (await text("#cmp-attribution")).includes("Genome Research Limited"));
  const pubBefore = compareCli("--load", "published");
  const predictionsMatch = async (cli) => {
    let ok = true, n = 0;
    for (const [i, role] of [[0, "A"], [1, "B"]]) for (const m of VIABILITY) {
      const p = cli.cells[i].predictions.find(x => x.model === m);
      if (p.status === "predicted") { ok = ok && close(await value(`#cmp-table tr[data-row="${m}"] td[data-role="${role}"]`), p.value); n++; }
      else ok = ok && (await attr(`#cmp-table tr[data-row="${m}"] td[data-role="${role}"]`, "data-status")) === p.status;
    }
    return [ok, n];
  };
  check("published before import: no reading is shown and the import step names the official file",
    (await attr("#panel-compare", "data-measured")) === "import_needed import_needed" &&
    (await page.locator("#cmp-archive").count()) === 1 && (await text("#cmp-import")).includes(record.study.file));
  {
    const [ok, n] = await predictionsMatch(pubBefore);
    check(weights ? "published: the four frozen viability predictions equal the CLI" : "published: with no weights each prediction is 'unavailable', with the reason",
      ok && (weights ? n === 8 : n === 0 && (await text("#cmp-table")).includes("Research weights are not installed")), `${n} predicted cells`);
  }
  await shot("2-published-before-import");

  if (ARCHIVE) {
    stage = "published, import";
    await page.setInputFiles("#cmp-archive", ARCHIVE);
    await rendered({ drug: "talazoparib", measured: "measured measured" });
    const state = await (await page.request.get(base + "/api/state")).json();
    check("import: the archive was checked by SHA-256 and the page stayed on Compare",
      state.published.imported === true && state.published.import.archive_sha256 === record.study.file_sha256 &&
      (await page.locator("#panel-compare").isVisible()));
    stage = "published, after import";
    const pubCli = compareCli("--load", "published", "--archive", ARCHIVE);
    // independent: published_example.py re-imports the archive in its own temporary directory and recomputes
    const report = python([path.join("src", "published_example.py"), "check", "--archive", ARCHIVE]);
    fs.writeFileSync(path.join(OUT, "published-check.json"), JSON.stringify(report, null, 1));
    const steps = Object.entries(report), step = prefix => (steps.find(([k]) => k.startsWith(prefix)) || [null, {}])[1];
    // step 2 recomputes each well from the raw archive; steps 3 and 4 need the saved labels and the weights
    const perCell = (step("2.").detail || {}).per_cell_log2 || {}, source = ((step("2.").detail || {}).signed_difference_A_minus_B || {}).independent_from_source || {};
    const a = await value('#cmp-table td[data-kind="measured"][data-role="A"]'), b = await value('#cmp-table td[data-kind="measured"][data-role="B"]');
    const d = await value('#cmp-table td[data-kind="measured-difference"]'), dp = await value('#cmp-table td[data-kind="percent-difference"]');
    check("after import: measured log2 values and A − B equal the CLI and the registered values",
      close(a, pubCli.cells[0].measured.value) && close(b, pubCli.cells[1].measured.value) && close(d, pubCli.difference.measured) &&
      close(d, record.expected.A_minus_B.log2) && close(dp, record.expected.A_minus_B.percentage_points) &&
      (await cellText("measured", "A")).startsWith(fmt(a)) && (await cellText("measured", "B")).startsWith(fmt(b)),
      `${fmt(a)} / ${fmt(b)}, A − B ${fmt(d)} log2, ${dp.toFixed(1)} points`);
    check("after import: published_example.py check, from the raw archive, gives the same per-cell values and difference",
      steps.every(([, s]) => s.result !== "FAILED") && step("2.").result === "passed" &&
      close(a, (perCell[A.name] || {}).independent) && close(b, (perCell[B.name] || {}).independent) && close(d, source.log2) &&
      (!weights || step("4.").result === "passed"),
      steps.map(([k, s]) => `${k.slice(0, 2)} ${s.result}`).join(", "));
    const plates = await page.$$eval("#cmp-plates tr[data-plate]", rs => rs.map(r => Number(r.querySelector("td[data-value]").dataset.value)));
    const cliPlates = pubCli.source.rows.map(r => r.percent_of_vehicle);
    check("after import: the per-plate % of DMSO rows equal the CLI",
      plates.length === 5 && plates.every((v, i) => close(v, cliPlates[i])), plates.map(v => v.toFixed(2)).join(" "));
    const [ok, n] = await predictionsMatch(pubCli);
    check(weights ? "after import: the frozen viability predictions and their differences equal the CLI" : "after import: still no prediction without the weights",
      ok && (weights ? n === 8 && close(await value('#cmp-table td[data-kind="predicted-difference"][data-model="E0_dose_median"]'), 0) : n === 0), `${n} predicted cells`);
    check("after import: the literature step states the published association and its source values",
      (await text("#cmp-lit-verdict")).length > 0 && (await text("#cmp-lit-source")).includes("Murai") && (await page.locator("#cmp-lit-table tr").count()) === 3);
    await shot("3-published-after-import");
  }

  // --- 3. the SYNTHETIC example ------------------------------------------------------------------------
  stage = "synthetic";
  await page.click("#load-example");
  await rendered({ synthetic: "true" });
  const sel = await page.$eval("#panel-compare", p => ({ ...p.dataset }));
  const banner = await text("#synthetic"), flag = await text("#cmp-flag");
  check("synthetic: flagged at the top of the page, on the Compare tab and around the page",
    (await page.locator("#synthetic").isVisible()) && banner.startsWith("SYNTHETIC EXAMPLE") &&
    (await page.locator("#cmp-flag").isVisible()) && flag.startsWith("SYNTHETIC EXAMPLE") &&
    (await page.locator("body.synthetic-session").count()) === 1);
  check("synthetic: every measured cell, the drug and the source say SYNTHETIC",
    (await page.locator('#cmp-table td[data-kind="measured"].syn').count()) === 2 &&
    (await text('#cmp-table tr[data-row="measured"]')).toUpperCase().includes("SYNTHETIC") &&
    (await page.$eval("#cmp-drug", s => s.selectedOptions[0].textContent)).includes("SYNTHETIC") &&
    (await text("#cmp-dataset")).includes("SYNTHETIC"));
  check("synthetic: each prediction row is tagged as synthetic model or synthetic inputs",
    await page.$$eval("#cmp-table tr[data-row^='E']", rs => rs.length === 4 && rs.every(r => !r.querySelector("td[data-value]:not([data-value=''])") || /synthetic (model|inputs)/i.test(r.textContent))));
  const synCli = compareCli("--load", "synthetic", "--drug", sel.drug, "--a", sel.a, "--b", sel.b);
  {
    const [ok, n] = await predictionsMatch(synCli);
    check("synthetic: measured values and predictions equal the CLI",
      ok && close(await value('#cmp-table td[data-kind="measured"][data-role="A"]'), synCli.cells[0].measured.value) &&
      close(await value('#cmp-table td[data-kind="measured"][data-role="B"]'), synCli.cells[1].measured.value), `${n} predicted cells`);
  }
  await shot("4-synthetic");

  stage = "unfamiliar structure";
  await page.selectOption("#cmp-drug", "cmpd x");
  await rendered({ drug: "cmpd x" });
  const ux = await page.$eval("#panel-compare", p => ({ ...p.dataset }));
  const uxCli = compareCli("--load", "synthetic", "--drug", "cmpd x", "--a", ux.a, "--b", ux.b);
  check("unfamiliar structure: both measurements are shown and equal the CLI",
    close(await value('#cmp-table td[data-kind="measured"][data-role="A"]'), uxCli.cells[0].measured.value) &&
    close(await value('#cmp-table td[data-kind="measured"][data-role="B"]'), uxCli.cells[1].measured.value));
  check("unfamiliar structure: every prediction is withheld and the page says why",
    (await page.locator("#cmp-table td.withheld[data-model]").count()) === 8 && (await page.locator("#cmp-withheld").isVisible()) &&
    (await text("#cmp-withheld")).toLowerCase().includes("no helios model for this structure"));
  check("unfamiliar structure: the drug step shows the structure and what is known about it",
    (await page.locator("#cmp-drug-body svg").count()) >= 1 && (await text("#cmp-drug-body")).length > 40);
  await shot("5-unfamiliar-structure");

  stage = "tumor-derived sample";
  await page.selectOption("#cmp-drug", "cmpd a");
  await rendered({ drug: "cmpd a" });
  await page.selectOption("#cmp-a", "PT-01");
  await rendered({ drug: "cmpd a", a: "PT-01" });
  const pt = await page.$eval("#panel-compare", p => ({ ...p.dataset }));
  const ptCli = compareCli("--load", "synthetic", "--drug", "cmpd a", "--a", "PT-01", "--b", pt.b);
  check("tumor-derived sample: its measurement is shown and equals the CLI",
    close(await value('#cmp-table td[data-kind="measured"][data-role="A"]'), ptCli.cells[0].measured.value));
  check("tumor-derived sample: its predictions are withheld with the reason; the cell line's are shown",
    (await page.locator('#cmp-table td.withheld[data-role="A"]').count()) === 4 &&
    (await text("#cmp-table")).includes("cancer cell lines only") && (await text("#cmp-result")).includes("different types") &&
    (await text('#cmp-evidence [data-role="A"]')).includes("tumor-derived"));
  await shot("6-tumor-sample");

  check("the page asked nothing of any other host", outside.length === 0, outside.slice(0, 3).join(" "));
  check("no console error, page error or failed request", problems.length === 0, problems.slice(0, 3).join(" | "));
  const summary = { models: state0.models.kind, weights, imported: Boolean(ARCHIVE), passed: checks.filter(c => c.passed).length,
    failed: checks.filter(c => !c.passed).length, checks, out: OUT };
  failed = summary.failed > 0;
  fs.writeFileSync(path.join(OUT, "research-beta-result.json"), JSON.stringify(summary, null, 1));
  console.log(`\n${summary.passed} checks passed, ${summary.failed} failed (models ${state0.models.kind}, ${ARCHIVE ? "archive imported" : "no archive"}).`);
} catch (error) {
  failed = true;
  console.error(`Stopped (${stage}): ` + (error && error.stack ? error.stack : error));
  // What the comparison panel actually held when the wait gave up, so the next run starts from a fact.
  try {
    const page = (await browser.contexts()[0].pages())[0];
    console.error("panel at the time: " + JSON.stringify(await page.evaluate(() => {
      const el = document.querySelector("#panel-compare");
      return {dataset: el ? {...el.dataset} : null, hidden: el ? el.hidden : null,
              flag: (document.querySelector("#cmp-flag") || {}).textContent || "",
              banner: (document.querySelector("#error") || {}).textContent || ""};
    })));
  } catch (also) { console.error("could not read the panel: " + also.message); }
} finally {
  if (browser) await browser.close();
  server.kill("SIGTERM");
}
process.exit(failed ? 1 : 0);
