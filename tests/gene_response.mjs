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
//   3. synthetic coded uploads written by this script: a pair, then four candidate files with the exact wording
//      the page shows for each (one proposed candidate, ten proposed candidates, a legacy file with no status,
//      a documented combination shown as a regimen), a refused candidate file and a refused manifest;
//   4. that the page asks nothing of any other host and raises no error apart from the two expected refusals.

// The engine's Python is read from QHL_PYTHON (or --python). Run with the interpreter that has the
// engine's dependencies, e.g. QHL_PYTHON=/path/to/venv/bin/python; with a bare `python` that lacks them
// the server starts but reports no models, and the walkthrough then waits for a page it cannot draw.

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
  named: path.join(OUT, "synthetic-manifest-with-a-name-column.csv"),
  oneProposed: path.join(OUT, "synthetic-candidates-one-proposed.csv"), tenProposed: path.join(OUT, "synthetic-candidates-ten-proposed.csv"),
  legacy: path.join(OUT, "synthetic-candidates-legacy.csv"), combination: path.join(OUT, "synthetic-candidates-combination.csv"),
  noSource: path.join(OUT, "synthetic-candidates-no-administration-source.csv"),
};
fs.writeFileSync(files.manifest, manifestText(HEADER));
fs.writeFileSync(files.named, manifestText(HEADER + ",patient_name"));
fs.writeFileSync(files.expression, "gene,M01,M02,M04,M05,M08\nGENE1,2.0,3.5,1.25,1.25,4.0\nGENE2,0.5,0.25,1.0,2.0,0.5\n");
// Four candidate files. The legacy one has no status column, as files written before statuses existed.
const LEGACY_HEADER = "candidate_id,intervention,source_gene_or_alteration,patient_id,recognition_assay,recognition_result,recognition_source\n";
const STATUS_HEADER = "candidate_id,intervention,source_gene_or_alteration,patient_id,status,administration_source,recognition_assay,recognition_result,recognition_source\n";
fs.writeFileSync(files.oneProposed, STATUS_HEADER + "N1,vaccine V,GENEA p.V600E,P01,proposed,,,,\n");
fs.writeFileSync(files.tenProposed, STATUS_HEADER + Array.from({ length: 10 }, (_, i) => `N${i + 1},vaccine V,GENE${i + 1} variant,P01,proposed,,,,\n`).join(""));
fs.writeFileSync(files.legacy, LEGACY_HEADER +
  "C1,vaccine V,GENEA p.V600E,P01,IFN-gamma ELISpot,positive (synthetic),lab record R1\n" +
  "C2A,vaccine V,GENEB frameshift,P02,IFN-gamma ELISpot,negative (synthetic),lab record R2\nC2B,vaccine V,GENEC fusion,P02,,,\n");
fs.writeFileSync(files.combination, STATUS_HEADER +
  "C1,vaccine V,GENEA p.V600E,P01,documented as administered,dosing log D1 (synthetic),IFN-gamma ELISpot,positive (synthetic),lab record R1\n" +
  "C2A,vaccine V,GENEB frameshift,P02,documented as administered,dosing log D2 (synthetic),IFN-gamma ELISpot,negative (synthetic),lab record R2\n" +
  "C2B,vaccine V,GENEC fusion,P02,documented as administered,pharmacy record D3 (synthetic),,,\n" +
  "C2C,vaccine V,GENEE splice,P02,proposed,,,,\n" +
  "C3,vaccine V,GENED p.G12D,P03,documented as administered,dosing log D4 (synthetic),,,\n");
fs.writeFileSync(files.noSource, STATUS_HEADER + "X1,vaccine V,GENEA p.V600E,P01,documented as administered,,,,\n");
const NO_CONTROL = "A before/after difference without a control arm does not show that the intervention caused it: time, sampling and handling change RNA too.";
const NOT_INFERRED = "Helios does not infer administration from the number of rows uploaded.";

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
  // The application opens on My case now that the Studio is its front door; Compare and the gene-response
  // screen are tabs a researcher chooses. Both are opened here rather than assumed.
  check("the page opens on My case", await page.getAttribute("#tab-mycase", "aria-pressed") === "true" &&
    await page.isHidden("#panel-generesponse") && await page.isHidden("#panel-compare"));
  await page.click("#tab-compare");
  await page.waitForSelector("#panel-compare[data-a]");
  check("Compare opens when it is chosen", await page.getAttribute("#tab-compare", "aria-pressed") === "true");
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
  const mine = want.candidates;
  check("one candidate is documented as administered to this patient, with its source, so the observation is attached to it",
    d.attachedTo === "the one candidate documented as administered" && await page.locator("#gr-candidate-table tbody tr").count() === 1 &&
    (await text("#gr-attached")) === `RNA observations attached to: ${mine.attached_to}. ${mine.statement}` &&
    (await text('#gr-candidate-table tr[data-candidate="IDIOTYPE-LPL-001"] td.status')) === "documented as administered" &&
    (await text('#gr-candidate-table tr[data-candidate="IDIOTYPE-LPL-001"] td.admin-source')) === mine.rows[0].administration_source && mine.rows[0].administration_source.includes("PMID 39128904") &&
    (await text('#gr-candidate-table tr[data-candidate="IDIOTYPE-LPL-001"] td.link')) === "attached: the one candidate documented as administered" &&
    (await text('#gr-candidate-table tr[data-candidate="IDIOTYPE-LPL-001"]')).includes("idiotype") &&
    (await text('#gr-candidate-table tr[data-candidate="IDIOTYPE-LPL-001"]')).includes("response reported"), await text("#gr-attached"));
  check("the documented administration shows the same measured change as the RNA table",
    await page.locator("#gr-regimen-table tbody tr").count() === 1 && (await text("#gr-regimen-table td.for b")) === "the documented administration of IDIOTYPE-LPL-001" &&
    (await text("#gr-regimen-table td.change")) === fmt(want.pairs[0].rna.signed_change) && (await text("#gr-candidate-count")) === "9 candidate(s): 9 documented as administered.",
    await text("#gr-regimen-table tbody"));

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
  check("across patients the RNA observations belong to the intervention as a whole and no candidate is linked",
    (await data()).attachedTo === "the intervention as a whole" && await page.locator("#gr-candidate-table tbody tr").count() === 9 &&
    (await text("#gr-attached")) === `RNA observations attached to: ${want.candidates.attached_to}. ${want.candidates.statement}` &&
    (await page.locator("#gr-candidate-table td.link").allTextContents()).every(t => t === "documented as administered; not linked individually") &&
    await page.locator("#gr-regimen-table tbody tr").count() === 9 && (await text('#gr-regimen-table tr[data-patient="LPL-006"] td.follow')) === UNAVAILABLE, await text("#gr-attached"));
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

  // ---- the four candidate files: exact wording ---------------------------------------------------------------------
  const attached = () => text("#gr-attached");
  const rowCell = (id, cls) => text(`#gr-candidate-table tr[data-candidate="${id}"] td.${cls}`);
  const links = () => page.locator("#gr-candidate-table td.link").allTextContents();
  const NOT_ATTACHED = "RNA observations attached to: the intervention. ";

  stage = "one proposed candidate";
  await page.setInputFiles("#gr-candidates", files.oneProposed);
  await rendered({ patient: "P01", candidateStatuses: "1 proposed" });
  d = await data();
  check("one proposed candidate: exact wording, and it is not treated as administered",
    (await attached()) === NOT_ATTACHED + `1 candidate is listed for this patient and intervention: 1 proposed. It is not documented as administered. ${NOT_INFERRED} The RNA observation belongs to the intervention as named in the manifest and is not attached to this candidate.` &&
    d.attachedTo === "the intervention" && d.regimens === "", await attached());
  check("one proposed candidate: the row says proposed, no administration source and not attached; no regimen is shown",
    await page.locator("#gr-candidate-table tbody tr").count() === 1 && (await rowCell("N1", "status")) === "proposed" && (await rowCell("N1", "admin-source")) === "none: proposed, not administered" &&
    (await rowCell("N1", "link")) === "not attached: proposed, not documented as administered" && await page.locator("#gr-regimen-table").count() === 0 &&
    (await text("#gr-candidate-count")) === "1 candidate(s): 1 proposed.", await text("#gr-candidate-table tbody"));
  check("the three statuses are explained on the page",
    (await page.locator("#gr-statuses li").allTextContents()).join(" | ") === "proposed: the lab is considering the candidate; the file does not document that it was given. | documented as administered: a named record documents that the candidate was given; the record is shown as its source. | unknown: the file does not say whether the candidate was given.",
    (await page.locator("#gr-statuses li").allTextContents()).join(" | "));

  stage = "ten proposed candidates";
  await page.setInputFiles("#gr-candidates", files.tenProposed);
  await rendered({ patient: "P01", candidateStatuses: "10 proposed" });
  d = await data();
  check("ten proposed candidates: exact wording, and none is treated as administered",
    (await attached()) === NOT_ATTACHED + `10 candidates are listed for this patient and intervention: 10 proposed. None is documented as administered. ${NOT_INFERRED} The RNA observation belongs to the intervention as named in the manifest and is not attached to any candidate.` &&
    d.attachedTo === "the intervention" && d.regimens === "", await attached());
  check("ten proposed candidates: ten rows, each proposed and not attached; no regimen is shown",
    await page.locator("#gr-candidate-table tbody tr").count() === 10 && await page.locator('#gr-candidate-table tr[data-status="proposed"]').count() === 10 &&
    (await links()).every(t => t === "not attached: proposed, not documented as administered") && await page.locator("#gr-regimen-table").count() === 0 &&
    (await text("#gr-candidate-count")) === "10 candidate(s): 10 proposed.", (await links()).join(" | "));
  await shot("3-ten-proposed");

  stage = "legacy candidate file";
  await page.setInputFiles("#gr-candidates", files.legacy);
  await rendered({ patient: "P01", candidateStatuses: "1 unknown" });
  d = await data();
  check("a legacy file with one row for the patient: exact wording, status unknown, not called the delivered candidate",
    (await attached()) === NOT_ATTACHED + `1 candidate is listed for this patient and intervention: 1 unknown. It is not documented as administered. ${NOT_INFERRED} The RNA observation belongs to the intervention as named in the manifest and is not attached to this candidate. No status is recorded in this file, so every candidate loads as unknown.` &&
    d.attachedTo === "the intervention" && d.regimens === "" && (await rowCell("C1", "status")) === "unknown" && (await rowCell("C1", "admin-source")) === "none recorded" &&
    (await rowCell("C1", "link")) === "not attached: administration status unknown" && (await text("#gr-candidate-count")) === "3 candidate(s): 3 unknown.", await attached());
  await page.selectOption("#gr-patient", "P02");
  await page.selectOption("#gr-population", "tumor plasma");
  await rendered({ patient: "P02", population: "tumor plasma", candidateStatuses: "2 unknown" });
  check("a legacy file with two rows for the patient: exact wording, and two rows are not read as given together",
    (await attached()) === NOT_ATTACHED + `2 candidates are listed for this patient and intervention: 2 unknown. None is documented as administered. ${NOT_INFERRED} The RNA observation belongs to the intervention as named in the manifest and is not attached to any candidate. No status is recorded in this file, so every candidate loads as unknown.` &&
    (await links()).join(" | ") === "not attached: administration status unknown | not attached: administration status unknown" &&
    await page.locator("#gr-regimen-table").count() === 0 && !(await text("#gr-candidates-block")).includes("together"), await attached());

  stage = "documented combination";
  await page.setInputFiles("#gr-candidates", files.combination);
  await rendered({ patient: "P01", attachedTo: "the one candidate documented as administered" });      // an upload returns to the first patient
  await page.selectOption("#gr-patient", "P02");
  await page.selectOption("#gr-population", "tumor plasma");
  await rendered({ patient: "P02", population: "tumor plasma", attachedTo: "the regimen as a whole" });
  d = await data();
  check("a documented combination: exact wording, attached to the regimen as a whole and to no single candidate",
    (await attached()) === `RNA observations attached to: the regimen as a whole. 3 candidates are listed for this patient and intervention: 1 proposed, 2 documented as administered. C2A and C2B are documented as administered together under this intervention. The experiment cannot tell their effects apart, so the observed gene change is shown for the regimen as a whole and is not linked to any single candidate. The 1 proposed candidate is not part of it. ${NO_CONTROL}` &&
    d.regimens === "P02: C2A + C2B" && d.candidateStatuses === "1 proposed, 2 documented as administered", await attached());
  check("a documented combination: each administered candidate shows its source; the proposed one shows none",
    (await rowCell("C2A", "status")) === "documented as administered" && (await rowCell("C2A", "admin-source")) === "dosing log D2 (synthetic)" &&
    (await rowCell("C2B", "status")) === "documented as administered" && (await rowCell("C2B", "admin-source")) === "pharmacy record D3 (synthetic)" &&
    (await rowCell("C2C", "status")) === "proposed" && (await rowCell("C2C", "admin-source")) === "none: proposed, not administered" &&
    (await links()).join(" | ") === "part of the regimen as a whole; not linked individually | part of the regimen as a whole; not linked individually | not attached: proposed, not documented as administered" &&
    (await text("#gr-candidate-count")) === "5 candidate(s): 1 proposed, 4 documented as administered.", await text("#gr-candidate-table tbody"));
  const regimen = cls => text(`#gr-regimen-table tr[data-regimen="C2A + C2B"] td.${cls}`);
  check("a documented combination: the observed gene change is one row for the regimen as a whole, with both sources",
    await page.locator("#gr-regimen-table tbody tr").count() === 1 && (await text("#gr-regimen-title")) === "Observed gene change, by documented administration" &&
    (await text('#gr-regimen-table tr[data-regimen="C2A + C2B"] td.for b')) === "the regimen as a whole (C2A + C2B)" &&
    (await text('#gr-regimen-table tr[data-regimen="C2A + C2B"] td.for .fine')) === "regimen of 2 candidates administered together" &&
    (await page.locator('#gr-regimen-table tr[data-regimen="C2A + C2B"] td.sources div').allTextContents()).join(" | ") === "C2A: dosing log D2 (synthetic) | C2B: pharmacy record D3 (synthetic)" &&
    (await regimen("base")) === "1.250 (before)" && (await regimen("follow")) === "1.250 (week 12)" && (await regimen("change")) === fmt(0) && d.change === "0" &&
    (await text("#gr-regimen-note")) === `GENE1 in tumor plasma, in ${UNIT}. Candidates documented as administered together are one row: the regimen as a whole. Pick another gene above to see its change for the same regimen.`,
    await text("#gr-regimen-table tbody"));
  await shot("4-documented-combination");
  await gene("GENE2");
  await rendered({ gene: "GENE2", patient: "P02" });
  check("another gene shows its observed change for the same regimen as a whole",
    (await regimen("base")) === "1.000 (before)" && (await regimen("follow")) === "2.000 (week 12)" && (await regimen("change")) === fmt(1) &&
    (await data()).regimens === "P02: C2A + C2B" && (await text("#gr-regimen-note")).startsWith("GENE2 in tumor plasma"), await text("#gr-regimen-table tbody"));
  await gene("GENE1");
  await rendered({ gene: "GENE1", patient: "P02" });
  await page.selectOption("#gr-patient", "P01");
  await page.selectOption("#gr-population", "tumor B");
  await rendered({ patient: "P01", population: "tumor B", attachedTo: "the one candidate documented as administered" });
  check("one documented candidate: exact wording with its source, attached to that documented administration",
    (await attached()) === `RNA observations attached to: the one candidate documented as administered. 1 candidate is listed for this patient and intervention: 1 documented as administered. C1 is documented as administered (source: dosing log D1 (synthetic)). The RNA observation is attached to that documented administration. ${NO_CONTROL}` &&
    (await rowCell("C1", "link")) === "attached: the one candidate documented as administered" && (await rowCell("C1", "admin-source")) === "dosing log D1 (synthetic)" &&
    (await text('#gr-regimen-table tr[data-regimen="C1"] td.for b')) === "the documented administration of C1" && (await text('#gr-regimen-table tr[data-regimen="C1"] td.change')) === fmt(1.5), await attached());
  await page.click("#gr-scope-all");
  await rendered({ scope: "all", population: "tumor B" });
  check("all patients: each documented administration is its own row and nothing is linked to one candidate",
    (await data()).regimens === "P01: C1; P03: C3" && (await data()).attachedTo === "the intervention as a whole" &&
    (await text('#gr-regimen-table tr[data-patient="P03"] td.follow')) === UNAVAILABLE && !(await links()).some(t => t.startsWith("attached:")), (await data()).regimens);
  await page.click("#gr-scope-one");
  await rendered({ scope: "one", patient: "P01" });

  stage = "refused candidate file";
  await page.setInputFiles("#gr-candidates", files.noSource);
  await page.waitForFunction(() => { const m = document.getElementById("message"); return !m.hidden && m.textContent.includes("administration_source"); });
  check("a documented administration without a source is refused and the earlier candidates stay",
    (await text("#message")).includes("candidate 'X1' has status 'documented as administered' but administration_source is empty. Name the record that documents it, or set the status to 'unknown'.") &&
    refusals === 1 && (await text("#gr-candidate-count")) === "5 candidate(s): 1 proposed, 4 documented as administered.", await text("#message"));
  await page.selectOption("#gr-patient", "P02");
  await page.selectOption("#gr-population", "tumor plasma");
  await rendered({ patient: "P02", population: "tumor plasma" });
  d = await data();
  check("the population grew from 10% to 40% of the sample while RNA inside it did not change",
    d.change === "0" && (await text('#gr-composition tr[data-patient="P02"]')).includes("+30.0 points") && (await cell("gr-table", "P02", ".change")) === "—".replace("—", fmt(0)));
  await page.selectOption("#gr-patient", "P03");
  await page.selectOption("#gr-population", "tumor B");
  await rendered({ patient: "P03", population: "tumor B" });
  check("an uploaded baseline-only patient shows the measured value and follow-up unavailable",
    (await data()).baseline === "4" && (await data()).followUpStatus === UNAVAILABLE && (await cell("gr-table", "P03", ".follow")) === UNAVAILABLE);
  await shot("5-synthetic-baseline-only");

  stage = "refused upload";
  await page.setInputFiles("#gr-manifest", files.named);
  await page.waitForFunction(() => { const m = document.getElementById("message"); return !m.hidden && m.textContent.includes("patient_name"); });
  check("a manifest with a name column is refused and the earlier upload stays",
    (await text("#message")).includes("unexpected column(s) patient_name") && (await data()).patient === "P03" && refusals === 2, await text("#message"));
  const stored = fs.readdirSync(path.join(workDir, "sessions")).flatMap(s => fs.readdirSync(path.join(workDir, "sessions", s, "uploads")).map(f => path.join(s, f)));
  check("the six accepted uploads were stored under this machine's work directory and the two refused ones were not", stored.length === 6 && stored.some(f => f.includes("synthetic-manifest")) && stored.some(f => f.includes("synthetic-expression")) && stored.filter(f => f.includes("synthetic-candidates")).length === 4 && !stored.some(f => f.includes("name-column")) && !stored.some(f => f.includes("no-administration-source")), stored.length + " file(s); the refused file was not kept");

  stage = "clear";
  await page.click("#gr-clear");
  await page.waitForSelector("#gr-howto");
  check("Clear empties the view", await page.isHidden("#gr-pick") && (await text("#gr-body")) === "");
  await page.click("#tab-compare");
  check("the Compare tab is unchanged", await page.isVisible("#panel-compare[data-a]") && await page.isHidden("#panel-generesponse"));

  check("the page asked nothing of any other host", outside.length === 0, outside.slice(0, 3).join(" "));
  check("no console error, page error or failed request, apart from the two expected refusals", problems.length === 0 && refusals === 2, problems.slice(0, 3).join(" | "));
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
