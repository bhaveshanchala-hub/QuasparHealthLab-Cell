// Browser test of the workspace's Gene response tab, run from a clone. Needs Node with Playwright and Chromium.
//
//   node tests/gene_response.mjs                    the public example, then synthetic uploads
//   node tests/gene_response.mjs --python PATH      the Python that has the workspace's requirements
//   node tests/gene_response.mjs --shots DIR        also save screenshots (do not commit screenshots of real data)
//
// It starts `python src/workspace.py serve` on a free loopback port with its own empty work directory and checks:
//
//   1. the public example (GSE243545 aggregates): every value on the page against `python src/gene_response.py view`
//      and one row against the study's source trace (experiments/helios-response-1/trace.json);
//   2. one patient against all patients, the baseline-only patient ("follow-up unavailable"), composition kept
//      apart from RNA, the candidate table and what the RNA observation is attached to;
//   3. synthetic coded uploads written by this script: a pair, candidates given together, a refused manifest;
//   4. that the page asks nothing of any other host and raises no error apart from the one expected refusal.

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
const SHOTS = option("--shots", null) ? path.resolve(option("--shots", null)) : null;
const OUT = path.resolve(option("--out", fs.mkdtempSync(path.join(os.tmpdir(), "qhl-gene-response-"))));
const WAIT = 300000;
const ENV = { ...process.env, OPENBLAS_NUM_THREADS: "1", OMP_NUM_THREADS: "1" };
const UNAVAILABLE = "follow-up unavailable";

const checks = [];
function check(name, passed, detail = "") {
  checks.push({ name, passed: Boolean(passed), detail: String(detail) });
  console.log(`${passed ? "ok  " : "FAIL"}  ${name}${detail ? "  [" + detail + "]" : ""}`);
}
const sign = v => (v > 0 ? "+" : v < 0 ? "−" : "");
const fmt = v => sign(v) + Math.abs(v).toFixed(3);
const val = v => Number(v).toFixed(3);
const num = v => Number(v).toLocaleString("en-US");

function cli(...more) {
  const run = spawnSync(PYTHON, [path.join("src", "gene_response.py"), "view", ...more], { cwd: ROOT, env: ENV, encoding: "utf8", maxBuffer: 1 << 28 });
  if (run.status !== 0) throw new Error(`gene_response.py view ${more.join(" ")} failed: ${run.stderr.slice(-2000)}`);
  return JSON.parse(run.stdout);
}
async function freePort() {
  return new Promise(resolve => {
    const probe = net.createServer();
    probe.listen(0, "127.0.0.1", () => { const { port } = probe.address(); probe.close(() => resolve(port)); });
  });
}

// Synthetic coded uploads. P02's plasma cells go from 10% to 40% of the sample while GENE1 inside them stays put.
fs.mkdirSync(OUT, { recursive: true });
if (SHOTS) fs.mkdirSync(SHOTS, { recursive: true });
const UNIT = "log2(1 + counts per 10,000)";
const HEADER = "measurement_id,patient_id,intervention,time_point,baseline,cell_population,cells,sample_id,sample_cells,unit,source";
const ROWS = [
  ["M01", "P01", "vaccine V", "before", "yes", "tumor B", 400, "S01", 1000],
  ["M02", "P01", "vaccine V", "week 12", "no", "tumor B", 300, "S02", 1000],
  ["M04", "P02", "vaccine V", "before", "yes", "tumor plasma", 100, "S04", 1000],
  ["M05", "P02", "vaccine V", "week 12", "no", "tumor plasma", 400, "S05", 1000],
  ["M08", "P03", "vaccine V", "before", "yes", "tumor B", 250, "S06", 900],
];
const manifestText = header => [header, ...ROWS.map(r => [...r, `"${UNIT}"`, `SYNTHETIC sample ${r[7]}`].join(","))].join("\n") + "\n";
const files = {
  manifest: path.join(OUT, "synthetic-manifest.csv"), expression: path.join(OUT, "synthetic-expression.csv"),
  candidates: path.join(OUT, "synthetic-candidates.csv"), named: path.join(OUT, "synthetic-manifest-with-a-name-column.csv"),
};
fs.writeFileSync(files.manifest, manifestText(HEADER));
fs.writeFileSync(files.named, manifestText(HEADER + ",patient_name"));
fs.writeFileSync(files.expression, "gene,M01,M02,M04,M05,M08\nGENE1,2.0,3.5,1.25,1.25,4.0\nGENE2,0.5,0.25,1.0,2.0,0.5\n");
fs.writeFileSync(files.candidates, "candidate_id,intervention,source_gene_or_alteration,patient_id,recognition_assay,recognition_result,recognition_source\n" +
  "C1,vaccine V,GENEA p.V600E,P01,IFN-gamma ELISpot,positive (synthetic),lab record R1\n" +
  "C2A,vaccine V,GENEB frameshift,P02,IFN-gamma ELISpot,negative (synthetic),lab record R2\nC2B,vaccine V,GENEC fusion,P02,,,\n");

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
  while (!serverLog.includes("QHL experiment workspace")) {
    if (server.exitCode !== null) throw new Error("the server stopped: " + serverLog);
    if (Date.now() - started > WAIT) throw new Error("the server did not start: " + serverLog);
    await new Promise(r => setTimeout(r, 200));
  }
  browser = await chromium.launch();
  const context = await browser.newContext({ viewport: { width: 1280, height: 1000 }, deviceScaleFactor: SHOTS ? 2 : 1 });
  const page = await context.newPage();
  page.setDefaultTimeout(WAIT);
  const problems = [], outside = [];
  let refusals = 0;
  page.on("console", m => { if (m.type() !== "error") return; if (m.text().includes("status of 409")) refusals++; else problems.push("console: " + m.text()); });
  page.on("pageerror", e => problems.push("page: " + e.message));
  page.on("requestfailed", r => problems.push("request failed: " + r.url()));
  page.on("request", r => { const u = r.url(); if (!u.startsWith(base + "/") && !u.startsWith("data:")) outside.push(u); });
  const text = async sel => (await page.locator(sel).first().textContent()) || "";
  const data = () => page.evaluate(() => ({ ...document.getElementById("panel-generesponse").dataset }));
  const rendered = want => page.waitForFunction(w => {
    const d = document.getElementById("panel-generesponse").dataset;
    return Object.entries(w).every(([k, v]) => d[k] === v);
  }, want);
  const cell = (table, patient, cls) => text(`#${table} tr[data-patient="${patient}"] td${cls}`);
  const shot = async name => { if (SHOTS) await page.screenshot({ path: path.join(SHOTS, `gene-response-${name}.png`), fullPage: true }); };
  const gene = async name => { await page.fill("#gr-gene", name); await page.locator("#gr-gene").blur(); };

  // ---- the page still opens on Compare; the new tab starts empty --------------------------------------------
  stage = "open";
  await page.goto(base + "/");
  await page.waitForSelector("#panel-compare[data-a]");
  check("the page opens on Compare", await page.getAttribute("#tab-compare", "aria-pressed") === "true" && await page.isHidden("#panel-generesponse"));
  await page.click("#tab-generesponse");
  await page.waitForSelector("#gr-howto");
  check("before any upload the tab explains the three files and shows no selector",
    (await text("#gr-howto")).includes("measurement_id") && await page.isHidden("#gr-pick") && (await text("#gr-body")) === "");
  check("the format examples are served by this machine",
    (await page.locator("#gr-howto a").evaluateAll(a => a.map(x => x.getAttribute("href")))).join(" ") ===
    ["manifest.csv", "expression.csv", "candidates.csv"].map(n => `/gene-response/example/${n}`).join(" "));

  // ---- 1. the public example -----------------------------------------------------------------------------------
  stage = "public example";
  await page.click("#gr-example");
  await rendered({ patient: "LPL-003", gene: "IGF1", population: "tumor plasma-like", scope: "one" });
  let want = cli("--patient", "LPL-003", "--population", "tumor plasma-like", "--gene", "IGF1");
  let rna = want.pairs[0].rna, d = await data();
  check("the example opens on the reproduction: IGF1 in plasma-like tumor cells of LPL-003",
    (await text("#gr-title")) === "IGF1 · tumor plasma-like · LPL-003" && (await text("#gr-example-about")).includes("GSE243545") && (await text("#gr-example-about")).includes("not synthetic"));
  check("baseline, follow-up and signed change equal the command line",
    Number(d.baseline) === rna.baseline.value && Number(d.followUp) === rna.follow_up.value && Number(d.change) === rna.signed_change,
    `${d.baseline} → ${d.followUp}, ${d.change}`);
  check("the headline states both values and the signed change",
    (await text("#gr-lead")) === `${val(rna.baseline.value)} at baseline, ${val(rna.follow_up.value)} at follow-up: signed change ${fmt(rna.signed_change)} (${rna.direction}).`, await text("#gr-lead"));
  check("the unit is shown with the values", (await text("#gr-kind")).includes(want.unit) && (await text("#gr-kind")).includes("measured"));
  check("the table shows values, cell counts and the source samples",
    (await cell("gr-table", "LPL-003", ".base")) === val(rna.baseline.value) && (await cell("gr-table", "LPL-003", ".follow")) === val(rna.follow_up.value) &&
    (await cell("gr-table", "LPL-003", ".change")) === fmt(rna.signed_change) && (await text('#gr-table tr[data-patient="LPL-003"]')).includes(num(rna.baseline.cells)) &&
    (await text('#gr-table tr[data-patient="LPL-003"]')).includes(rna.baseline.sample_id) && (await text('#gr-table tr[data-patient="LPL-003"]')).includes(rna.follow_up.sample_id));
  check("the chart draws one baseline dot and one follow-up dot, each with a keyboard-reachable target",
    await page.locator("#gr-body svg.gr-chart circle.hit").count() === 2 && (await page.locator("#gr-body svg.gr-chart circle.hit").first().getAttribute("aria-label")).includes("baseline"));
  await page.locator("#gr-body svg.gr-chart circle.hit").first().hover();
  check("hovering a dot shows its value, cells and sample",
    await page.isVisible("#gr-tip") && (await text("#gr-tip")).includes(val(rna.baseline.value)) && (await text("#gr-tip")).includes(`${num(rna.baseline.cells)} cells`));
  await page.mouse.move(5, 5);
  check("the view says it makes no prediction and reports the held-out test as lost",
    (await text("#gr-kind")).includes("no prediction") && (await text("#gr-held-out")).includes("did not beat") && (await text("#gr-held-out")).includes("EXPLORATORY") &&
    (await text("#gr-held-out")).includes("Lowest: predicting zero change"));
  check("a before/after difference is not called an effect of the vaccine", (await text("#gr-caution")).includes("does not show that the intervention caused it"));
  await shot("1-public-example");

  // ---- one row traced to its source ------------------------------------------------------------------------------
  stage = "traced row";
  await page.selectOption("#gr-patient", "LPL-001");
  await page.selectOption("#gr-population", "tumor mature B");
  await gene("fos");
  await rendered({ patient: "LPL-001", gene: "FOS", population: "tumor mature B" });
  const trace = JSON.stringify(JSON.parse(fs.readFileSync(path.join(ROOT, "experiments", "helios-response-1", "trace.json"), "utf8")));
  want = cli("--patient", "LPL-001", "--population", "tumor mature B", "--gene", "FOS");
  rna = want.pairs[0].rna; d = await data();
  check("LPL-001, FOS, tumor mature B equals the command line and the study's source trace",
    Number(d.baseline) === rna.baseline.value && Number(d.followUp) === rna.follow_up.value && Number(d.change) === rna.signed_change &&
    [d.baseline, d.followUp, rna.baseline.sample_id, rna.follow_up.sample_id].every(t => trace.includes(t)), `${d.baseline} → ${d.followUp}, ${d.change}`);
  const comp = want.pairs[0].composition;
  check("composition is a separate block with cell counts, not RNA",
    (await text("#gr-composition-block")).includes("counted from cells, not RNA") &&
    (await text('#gr-composition tr[data-patient="LPL-001"]')).includes(`${comp.baseline_percent.toFixed(1)}% (${num(comp.baseline_cells[0])} of ${num(comp.baseline_cells[1])} cells)`) &&
    (await text('#gr-composition tr[data-patient="LPL-001"]')).includes(`${sign(comp.change_points)}${Math.abs(comp.change_points).toFixed(1)} points`) &&
    !(await text("#gr-table")).includes("points"), await text('#gr-composition tr[data-patient="LPL-001"]'));
  check("one candidate was delivered to this patient, so the observation is attached to it",
    d.attachedTo === "the one candidate this intervention delivered" && await page.locator("#gr-candidate-table tbody tr").count() === 1 &&
    (await text('#gr-candidate-table tr[data-candidate="IDIOTYPE-LPL-001"]')).includes("attached") &&
    (await text('#gr-candidate-table tr[data-candidate="IDIOTYPE-LPL-001"]')).includes("idiotype") &&
    (await text('#gr-candidate-table tr[data-candidate="IDIOTYPE-LPL-001"]')).includes("response reported"));

  stage = "unknown gene";
  await gene("NOT_A_GENE");
  await page.waitForSelector("#gr-gene-msg:not([hidden])");
  check("an unknown gene is refused on the page and the view stays on the last gene",
    (await text("#gr-gene-msg")).includes("is not in the uploaded expression file") && (await data()).gene === "FOS" && (await text("#gr-title")).startsWith("FOS"));
  await gene("FOS");
  await page.waitForSelector("#gr-gene-msg", { state: "hidden" });

  // ---- all patients, and the baseline-only patient --------------------------------------------------------------
  stage = "all patients";
  await page.click("#gr-scope-all");
  await rendered({ scope: "all", gene: "FOS" });
  want = cli("--population", "tumor mature B", "--gene", "FOS", "--scope", "all", "--patient", "LPL-001");
  const m = want.summary;
  check("all patients: one row per patient, each counted once",
    await page.locator("#gr-table tbody tr").count() === want.pairs.length && want.pairs.length === 9 &&
    (await text("#gr-summary")) === `${m.patients_with_both_values} of ${m.patients_listed} patient(s) have a value at both time points: up in ${m.up}, down in ${m.down}; median signed change ${fmt(m.median_signed_change)}.`,
    await text("#gr-summary"));
  let same = true;
  for (const p of want.pairs) {
    const shown = await cell("gr-table", p.patient_id, ".change");
    if (shown !== (p.rna.signed_change === null ? "—" : fmt(p.rna.signed_change))) same = false;
  }
  check("every patient's signed change equals the command line", same);
  check("the baseline-only patient keeps its measured baseline and is labelled follow-up unavailable",
    (await cell("gr-table", "LPL-006", ".follow")) === UNAVAILABLE && (await cell("gr-table", "LPL-006", ".base")) === val(want.pairs.find(p => p.patient_id === "LPL-006").rna.baseline.value) &&
    (await text("#gr-body svg.gr-chart")).includes(UNAVAILABLE) && (await text('#gr-composition tr[data-patient="LPL-006"]')).includes(UNAVAILABLE));
  check("across patients the RNA observations belong to the vaccine as a whole",
    (await data()).attachedTo === "the vaccine as a whole" && await page.locator("#gr-candidate-table tbody tr").count() === 9 &&
    !(await text("#gr-candidate-table")).includes("attached:"));
  await shot("2-all-patients");

  stage = "baseline only";
  await page.click("#gr-scope-one");
  await page.selectOption("#gr-patient", "LPL-006");
  await rendered({ scope: "one", patient: "LPL-006" });
  d = await data();
  check("one patient, baseline only: the value is shown, the change is not, nothing is attached to a candidate",
    d.followUpStatus === UNAVAILABLE && d.baseline !== "" && d.followUp === "" && d.change === "" && (await text("#gr-lead")).endsWith(`at baseline; ${UNAVAILABLE}.`) &&
    d.attachedTo === "nothing yet" && await page.locator("#gr-body svg.gr-chart circle.hit").count() === 1, await text("#gr-lead"));

  // ---- 3. synthetic coded uploads ---------------------------------------------------------------------------------
  stage = "synthetic uploads";
  await page.setInputFiles("#gr-manifest", files.manifest);
  await page.waitForFunction(() => document.getElementById("panel-generesponse").dataset.ready === "false" && (document.getElementById("gr-files") || {}).textContent.includes("synthetic-manifest.csv"));
  check("a manifest alone asks for the expression file and no longer shows the example",
    (await text("#gr-files")).includes("Now upload the gene-expression file") && await page.locator("#gr-example-about").count() === 0 && await page.isHidden("#gr-pick"));
  await page.setInputFiles("#gr-expression", files.expression);
  await rendered({ ready: "true", patient: "P01", gene: "GENE1" });
  d = await data();
  check("an uploaded pair shows the uploaded values and their difference", d.baseline === "2" && d.followUp === "3.5" && d.change === "1.5" && d.attachedTo === "",
    `${d.baseline} → ${d.followUp}, ${d.change}`);
  check("without a candidate table nothing is said about candidates", (await text("#gr-attached")).includes("No candidate table was uploaded"));
  await page.setInputFiles("#gr-candidates", files.candidates);
  await rendered({ patient: "P01", attachedTo: "the one candidate this intervention delivered" });
  await page.selectOption("#gr-patient", "P02");
  await page.selectOption("#gr-population", "tumor plasma");
  await rendered({ patient: "P02", population: "tumor plasma" });
  d = await data();
  check("candidates given together: the observation is attached to the vaccine as a whole, not to either",
    d.attachedTo === "the vaccine as a whole" && await page.locator("#gr-candidate-table tbody tr").count() === 2 &&
    !(await text("#gr-candidate-table")).includes("attached:") && (await text("#gr-attached")).includes("cannot tell their effects apart"));
  check("the population grew from 10% to 40% of the sample while RNA inside it did not change",
    d.change === "0" && (await text('#gr-composition tr[data-patient="P02"]')).includes("+30.0 points") && (await cell("gr-table", "P02", ".change")) === "—".replace("—", fmt(0)));
  await page.selectOption("#gr-patient", "P03");
  await page.selectOption("#gr-population", "tumor B");
  await rendered({ patient: "P03", population: "tumor B" });
  check("an uploaded baseline-only patient shows the measured value and follow-up unavailable",
    (await data()).baseline === "4" && (await data()).followUpStatus === UNAVAILABLE && (await cell("gr-table", "P03", ".follow")) === UNAVAILABLE);
  await shot("3-synthetic-upload");

  stage = "refused upload";
  await page.setInputFiles("#gr-manifest", files.named);
  await page.waitForSelector("#message:not([hidden])");
  check("a manifest with a name column is refused and the earlier upload stays",
    (await text("#message")).includes("unexpected column(s) patient_name") && (await data()).patient === "P03" && refusals === 1, await text("#message"));
  const stored = fs.readdirSync(path.join(workDir, "sessions")).flatMap(s => fs.readdirSync(path.join(workDir, "sessions", s, "uploads")).map(f => path.join(s, f)));
  check("the three accepted uploads were stored under this machine's work directory and the refused one was not", stored.length === 3 && stored.some(f => f.includes("synthetic-manifest")) && stored.some(f => f.includes("synthetic-expression")) && !stored.some(f => f.includes("name-column")), stored.length + " file(s); the refused file was not kept");

  stage = "clear";
  await page.click("#gr-clear");
  await page.waitForSelector("#gr-howto");
  check("Clear empties the view", await page.isHidden("#gr-pick") && (await text("#gr-body")) === "");
  await page.click("#tab-compare");
  check("the Compare tab is unchanged", await page.isVisible("#panel-compare[data-a]") && await page.isHidden("#panel-generesponse"));

  check("the page asked nothing of any other host", outside.length === 0, outside.slice(0, 3).join(" "));
  check("no console error, page error or failed request, apart from the one expected refusal", problems.length === 0 && refusals === 1, problems.slice(0, 3).join(" | "));
  const summary = { passed: checks.filter(c => c.passed).length, failed: checks.filter(c => !c.passed).length, checks, out: OUT };
  failed = summary.failed > 0;
  fs.writeFileSync(path.join(OUT, "gene-response-result.json"), JSON.stringify(summary, null, 1));
  console.log(`\n${summary.passed} checks passed, ${summary.failed} failed.`);
} catch (error) {
  failed = true;
  console.error(`Stopped (${stage}): ` + (error && error.stack ? error.stack : error));
  console.error(serverLog.slice(-1500));
} finally {
  if (browser) await browser.close();
  server.kill("SIGTERM");
}
process.exit(failed ? 1 : 0);
