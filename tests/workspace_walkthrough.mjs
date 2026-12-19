// Browser walkthrough of the local experiment workspace (src/workspace.py serve).
//
//   node tests/workspace_walkthrough.mjs                       synthetic demonstration checkpoint
//   node tests/workspace_walkthrough.mjs --models frozen       the frozen checkpoints on this machine
//   node tests/workspace_walkthrough.mjs --docs                also refresh docs/images/workspace-*.png
//
// It starts the server on a free loopback port with its own work directory,
// clicks through the page in Chromium and checks what a scientist would see:
// a supported cell-line prediction, an unfamiliar compound, a tumor-derived
// sample with measured plate results, an expression file that lacks required
// genes, a DNA-only file and the blinded order (seal, then outcomes). Every
// prediction on screen is compared with the output of the command line
// (`python src/workspace.py predict`) run on the example files downloaded from
// the page. Needs Node with Playwright and Chromium; all values are synthetic.
// --docs is refused unless the server runs the SYNTHETIC demonstration model.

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
const OUT = path.resolve(option("--out", fs.mkdtempSync(path.join(os.tmpdir(), "qhl-workspace-walkthrough-"))));
const DOCS = args.includes("--docs");
const WAIT = 240000;
const ENV = { ...process.env, OPENBLAS_NUM_THREADS: "1", OMP_NUM_THREADS: "1" };
const MODEL_KEYS = ["E0_dose_median", "E1_tissue", "E2_expression", "E2_scaled"];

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
function parseCsv(text) {
  const rows = [];
  let row = [], field = "", quoted = false;
  for (let i = 0; i < text.length; i++) {
    const ch = text[i];
    if (quoted) {
      if (ch === '"' && text[i + 1] === '"') { field += '"'; i++; } else if (ch === '"') quoted = false; else field += ch;
    } else if (ch === '"') quoted = true;
    else if (ch === ",") { row.push(field); field = ""; }
    else if (ch === "\n" || ch === "\r") {
      if (ch === "\r" && text[i + 1] === "\n") i++;
      row.push(field); field = ""; if (row.length > 1 || row[0] !== "") rows.push(row); row = [];
    } else field += ch;
  }
  if (field !== "" || row.length) { row.push(field); rows.push(row); }
  const header = rows.shift();
  return rows.map(r => Object.fromEntries(header.map((h, i) => [h, r[i] ?? ""])));
}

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
const stop = async () => {            // SIGTERM, not SIGINT: a shell may start this script with SIGINT ignored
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
  while (!serverLog.includes("Helios experiment workspace")) {
    if (server.exitCode !== null) throw new Error("the server stopped: " + serverLog);
    if (Date.now() - started > WAIT) throw new Error("the server did not start: " + serverLog);
    await new Promise(resolve => setTimeout(resolve, 200));
  }
  check("server prints a loopback address", serverLog.includes(`http://127.0.0.1:${port}/`), serverLog.split("\n")[0]);

  browser = await chromium.launch();
  const context = await browser.newContext({ viewport: { width: 1440, height: 1000 }, deviceScaleFactor: 2 });
  const page = await context.newPage();
  page.setDefaultTimeout(WAIT);
  const problems = [], outside = [];
  let refusals = 0;                     // the browser logs the one expected refusal (outcomes before the seal)
  page.on("console", message => {
    if (message.type() !== "error") return;
    if (message.text().includes("status of 409")) refusals++; else problems.push("console: " + message.text());
  });
  page.on("pageerror", error => problems.push("page: " + error.message));
  page.on("requestfailed", request => problems.push("request failed: " + request.url()));
  page.on("request", request => { const url = request.url(); if (!url.startsWith(base + "/") && !url.startsWith("data:")) outside.push(url); });

  const text = selector => page.locator(selector).textContent();   // not innerText: tags are upper-cased by CSS
  const tab = async name => { await page.click(`#tab-${name}`); await page.waitForSelector(`#panel-${name}:not([hidden])`); };
  const loaded = async () => { await page.waitForFunction(() => document.querySelectorAll("#results-table tr[data-row]").length > 0); };
  const chooseGroup = async match => {
    const value = await page.$$eval("#group-select option", (options, wanted) => {
      const found = options.find(o => o.textContent.startsWith(wanted));
      return found ? found.value : null;
    }, match);
    if (value === null) throw new Error(`no drug-dose group starting with "${match}"`);
    await page.selectOption("#group-select", value);
    return value;
  };
  const onScreen = async () => {         // every model cell of every drug-dose group, as the page shows it
    const groups = await page.$$eval("#group-select option", options => options.map(o => o.value));
    const cells = [];
    for (const group of groups) {
      await page.selectOption("#group-select", group);
      const found = await page.$$eval("#results-table td[data-model]", (nodes, id) => nodes.map(n => ({
        group: id, sample: n.dataset.sample, model: n.dataset.model, value: n.dataset.value ?? null,
        withheld: n.dataset.withheld ?? null, shown: n.textContent })), group);
      cells.push(...found);
    }
    return cells;
  };

  // --- the page -----------------------------------------------------------------------------
  const response = await page.goto(base + "/");
  check("page loads with a restrictive content security policy",
    response.status() === 200 && (response.headers()["content-security-policy"] || "").includes("default-src 'none'"));
  await page.waitForFunction(() => document.querySelector("#model-line").textContent.length > 8);
  const state0 = await (await page.request.get(base + "/api/state")).json();
  const synthetic = state0.models.synthetic;
  console.log(`models: ${state0.models.label}`);
  check("model line names the loaded checkpoint", (await text("#model-line")).includes(state0.models.label));
  check("synthetic banner is shown exactly when the model is the demonstration one",
    (await page.locator("#synthetic").isVisible()) === synthetic && (!synthetic || (await text("#synthetic")).includes("SYNTHETIC demonstration model")));
  check("requested model kind is the one served", MODELS === "auto" || state0.models.kind === MODELS, state0.models.kind);
  if (DOCS && !synthetic) throw new Error("--docs is only for the synthetic demonstration model");

  // --- downloadable example files -------------------------------------------------------------
  const examples = async open => {
    if ((await page.$eval("details:has(#example-list)", node => node.open)) !== open) await page.click("summary:has-text('Example files')");
  };
  await examples(true);
  await page.waitForFunction(() => document.querySelectorAll("#example-list a").length >= 8);
  const links = await page.$$eval("#example-list a", nodes => nodes.map(n => ({ name: n.getAttribute("download"), href: n.getAttribute("href") })));
  const downloads = path.join(OUT, "downloaded-example");
  fs.mkdirSync(downloads, { recursive: true });
  for (const link of links) {
    const got = await page.request.get(base + link.href);
    if (got.status() !== 200) throw new Error("download failed: " + link.href);
    fs.writeFileSync(path.join(downloads, link.name), await got.body());
  }
  const file = name => path.join(downloads, name);
  check("eight example files download from the page", links.length === 8 &&
    fs.readFileSync(file("samples.csv"), "utf8").startsWith("sample_code,sample_type,tissue,donor_code"), links.map(l => l.name).join(" "));
  await examples(false);                                             // closed again: the screenshots start at the tabs
  check("example sample codes are coded identifiers",
    parseCsv(fs.readFileSync(file("samples.csv"), "utf8")).every(r => /^(CL|PT)-\d\d$/.test(r.sample_code) && /^D-\d\d$/.test(r.donor_code)));

  // --- 1. Load example experiment: a supported cell-line prediction ------------------------------
  await page.click("#load-example");
  await loaded();
  await page.waitForFunction(() => (document.querySelector("#panel-compare") || {dataset: {}}).dataset.synthetic === "true");
  check("'Load synthetic example' opens the Compare tab, flagged SYNTHETIC", await page.locator("#panel-compare").isVisible() &&
    (await page.locator("body.synthetic-session").count()) === 1 && (await text("#cmp-flag")).includes("SYNTHETIC EXAMPLE"));
  await page.click("#tab-results");
  await page.waitForSelector("#panel-results:not([hidden])");
  const firstGroup = await page.$eval("#group-select", node => node.selectedOptions[0].textContent);
  const e2 = await page.getAttribute('td[data-model="E2_expression"][data-sample="CL-01"]', "data-value");
  check("supported cell line CL-01 has an E2 prediction", e2 !== null && Number.isFinite(Number(e2)), `${firstGroup}: E2 = ${e2}`);
  const header = await text("#results-table tr:first-child");
  check("columns are labelled measured or predicted", (header.match(/predicted/g) || []).length === 4 && (header.match(/measured/g) || []).length === 1);
  const legend = await text("#legend");
  check("legend gives units and sources for both kinds of value",
    legend.includes("log2(viability / vehicle) on the same plate") && legend.includes("outcomes.csv") && legend.includes("log2 fold change in viability against vehicle") && legend.includes("saved checkpoints"));
  const reference = await text("#reference");
  check("scaled-E2 reference lists its 12 samples and leaves the tumor out",
    reference.includes("12 samples from 12 donors") && reference.includes("CL-01") && reference.includes("CL-12") && !reference.includes("PT-01"), reference.slice(0, 120));
  check("blinded example was sealed before its outcomes", (await page.getAttribute("#mode-blinded", "aria-pressed")) === "true");

  // --- on-screen predictions against the command line ------------------------------------------
  const cliOut = path.join(OUT, "cli");
  const cli = spawnSync(PYTHON, [path.join(ROOT, "src", "workspace.py"), "--models", MODELS, "--work-dir", workDir, "predict",
    "--drug", file("supported-drug.smi"), "--drug", file("unfamiliar-compound.sdf"), "--samples", file("samples.csv"),
    "--expression", file("expression.csv"), "--plate", file("plate-map.csv"), "--outcomes", file("outcomes.csv"),
    "--out", cliOut], { env: ENV, encoding: "utf8" });
  if (cli.status !== 0) throw new Error("command line failed: " + cli.stderr);
  const cliRows = parseCsv(fs.readFileSync(path.join(cliOut, "predictions.csv"), "utf8"));
  const cliBy = new Map(cliRows.map(r => [`${r.condition_id.split("|").slice(1).join("|")}#${r.sample}#${r.model}`, r]));
  const screen = await onScreen();
  let compared = 0, equal = 0, worst = 0, withheldSame = 0, withheld = 0;
  for (const cell of screen) {
    const row = cliBy.get(`${cell.group}#${cell.sample}#${cell.model}`);
    if (!row) { problems.push("no command-line row for " + JSON.stringify(cell)); continue; }
    if (cell.value !== null) {
      compared++;
      const difference = Math.abs(Number(cell.value) - Number(row.prediction));
      worst = Math.max(worst, Number.isNaN(difference) ? Infinity : difference);
      if (row.status === "predicted" && Number(cell.value) === Number(row.prediction)) equal++;
    } else {
      withheld++;
      if (row.status === "withheld" && row.reason_code === cell.withheld && row.prediction === "") withheldSame++;
    }
  }
  const cliPredicted = cliRows.filter(r => r.status === "predicted").length;
  check("every prediction on screen equals the command line's, to the last digit",
    compared > 0 && compared === equal && compared === cliPredicted, `${equal} of ${compared} equal, largest difference ${worst}, command line has ${cliPredicted}`);
  check("every withheld cell on screen is withheld by the command line for the same reason",
    withheld === withheldSame && withheld === cliRows.length - cliPredicted, `${withheldSame} of ${withheld}`);
  const comparison = { on_screen_predictions: compared, equal_to_command_line: equal, largest_absolute_difference: worst,
    on_screen_withheld: withheld, withheld_with_same_reason: withheldSame, command_line_rows: cliRows.length };

  // --- compare two cells -------------------------------------------------------------------
  await chooseGroup("CMPD-A");
  await page.selectOption("#pair-a", "CL-01");
  await page.selectOption("#pair-b", "CL-02");
  await page.waitForSelector("#pair-table");
  const value = async selector => { const v = await page.getAttribute(selector, "data-value"); return v === null ? null : Number(v); };
  const pairValue = label => value(`#pair-table tr[data-pair="${label}"] td.diff`);
  const measuredA = await value('td[data-measured="CL-01"]'), measuredB = await value('td[data-measured="CL-02"]');
  const e2A = await value('td[data-model="E2_expression"][data-sample="CL-01"]'), e2B = await value('td[data-model="E2_expression"][data-sample="CL-02"]');
  check("pair view shows the measured difference of the two cells", measuredA !== null && measuredB !== null && (await pairValue("Measured viability")) === measuredA - measuredB, `${measuredA} - ${measuredB}`);
  check("pair view shows the predicted E2 difference next to it", (await pairValue("E2 expression")) === e2A - e2B, `${e2A} - ${e2B}`);
  check("E0's zero difference is explained, not presented as a finding",
    (await pairValue("E0 drug and dose")) === 0 && (await text('#pair-table tr[data-pair="E0 drug and dose"]')).includes("Zero by construction"));

  // --- 2. an unfamiliar compound ---------------------------------------------------------------
  await chooseGroup("CMPD-X");
  const unfamiliar = await page.$$eval('#results-table tr[data-row="CL-01"] td[data-model]', nodes => nodes.map(n => n.dataset.withheld ?? "value"));
  check("unfamiliar compound: no model predicts it", unfamiliar.join() === "no_model,no_model,no_model,no_e2", unfamiliar.join());
  check("unfamiliar compound: its measured result is still shown", Number.isFinite(await value('td[data-measured="CL-01"]')));
  const withheldX = await text("#withheld-list");
  check("unfamiliar compound: the reason, checkpoint and supported domain are stated",
    withheldX.includes("nothing here predicts an unseen molecule") && withheldX.includes("Checkpoint: ") && withheldX.includes("Supported domain: Cancer cell lines"));
  await tab("drug");
  const cardX = page.locator('#drug-cards .card:has([data-drug="CMPD-X"])'), cardA = page.locator('#drug-cards .card:has([data-drug="CMPD-A"])');
  check("unfamiliar compound opens with a 2D structure and no identity match",
    (await cardX.locator("svg").count()) === 1 && (await cardX.textContent()).includes("no Helios model") && /Identity match\s*none/.test(await cardX.textContent()));
  const cardText = await cardA.textContent();
  check("supported compound shows its exact identity match, models and doses",
    (await cardA.locator("svg").count()) === 1 && cardText.includes("model available") && cardText.includes("exact structure (parent InChIKey equality)") &&
    MODEL_KEYS.length === 4 && ["E0 drug and dose", "E1 tissue", "E2 expression", "Scaled E2"].every(label => cardText.includes(label)) && cardText.includes("µM"));
  if (DOCS) await page.screenshot({ path: path.join(ROOT, "docs", "images", "workspace-drug.png"), fullPage: true });
  await page.screenshot({ path: path.join(OUT, "drug.png"), fullPage: true });

  // --- 3. a tumor-derived sample with measured plate results -------------------------------------
  await tab("samples");
  const tumorRow = await text('#samples-table tr[data-sample="PT-01"]');
  check("tumor-derived sample is imported and shown with its type, tissue and donor code",
    tumorRow.includes("tumor-derived") && tumorRow.includes("D-13") && tumorRow.includes("no model evidence"), tumorRow.replace(/\s+/g, " ").slice(0, 110));
  const facts = await text("#expression-facts");
  check("expression panel shows gene-ID format, normalization and layout",
    facts.includes("SYMBOL (ENTREZ)") && facts.includes("declared: log2(TPM+1)") && facts.includes("genes in columns") && facts.includes("Nothing is transformed"));
  const found = await text("#coverage-table tr[data-coverage] td:nth-child(2)"), status = await text("#coverage-table tr[data-coverage] td:nth-child(3)");
  check("required-gene coverage is complete for the supported drug", /^(\d+) of \1$/.test(found.trim()) && status.includes("complete"), `${found} · ${status}`);
  await page.screenshot({ path: path.join(OUT, "samples.png"), fullPage: true });
  await tab("plate");
  await page.click('button[data-plate="P2"]');
  check("plate is drawn as a 96-well grid", (await page.getAttribute("#plate-grid", "data-format")) === "96" && (await page.locator("#plate-grid .well").count()) === 96);
  await page.click('#plate-grid .well[data-well="F03"]');
  const detail = await text("#well-detail");
  check("clicking a well shows its sample, compound, dose and measurement",
    detail.includes("PT-01") && detail.includes("tumor-derived") && detail.includes("CMPD-A") && detail.includes("uM") && detail.includes("RLU") && detail.includes("log2 vs vehicle"), detail.replace(/\s+/g, " ").slice(0, 160));
  check("the clicked tumor well shows measured data and withheld predictions",
    detail.includes("measured") && detail.includes("E0 drug and dose, E1 tissue, E2 expression: withheld.") && detail.includes("Scaled E2: withheld.") && detail.includes("fitted on cancer cell lines only"));
  await page.screenshot({ path: path.join(OUT, "plate.png"), fullPage: true });
  if (DOCS) await page.screenshot({ path: path.join(ROOT, "docs", "images", "workspace-plate.png"), fullPage: true });
  await tab("results");
  await chooseGroup("CMPD-A");
  const tumorCells = await page.$$eval('#results-table tr[data-row="PT-01"] td[data-model]', nodes => nodes.map(n => n.dataset.withheld ?? "value"));
  const tumorMeasured = await value('td[data-measured="PT-01"]');
  check("tumor row: measured result shown, every research prediction withheld",
    Number.isFinite(tumorMeasured) && tumorCells.join() === "unsupported_sample_type,unsupported_sample_type,unsupported_sample_type,no_e2", `measured ${tumorMeasured}; ${tumorCells.join()}`);
  check("tumor row: scaled E2 explains that there is no compatible reference", (await text("#withheld-list")).includes("no compatible reference"));
  check("no cell on the page shows a scaled-E2 value for a sample outside the reference",
    (await page.locator('td[data-model="E2_scaled"][data-sample="PT-01"][data-value]').count()) === 0);
  await page.selectOption("#pair-a", "CL-01");
  await page.selectOption("#pair-b", "PT-01");
  const mixed = await text("#pair-table");
  check("comparing a cell line with the tumor shows the measured difference and why the predicted one is missing",
    Number.isFinite(await pairValue("Measured viability")) && (await pairValue("E2 expression")) === null && mixed.includes("different types") && mixed.includes("PT-01:"));
  await page.selectOption("#pair-b", "CL-02");
  await page.screenshot({ path: path.join(OUT, "results.png"), fullPage: true });
  if (DOCS) await page.screenshot({ path: path.join(ROOT, "docs", "images", "workspace-example.png"), fullPage: true });

  // --- 4. an expression file that lacks required genes ---------------------------------------------
  await examples(true);
  await page.click("#example-missing");
  await page.waitForSelector("#panel-samples:not([hidden])");
  await page.waitForFunction(() => /E2 withheld/.test(document.querySelector("#coverage-table")?.textContent || ""));
  const lacking = await text("#coverage-table tr[data-coverage] td:nth-child(3)");
  const counts = (await text("#coverage-table tr[data-coverage] td:nth-child(2)")).trim().match(/^(\d+) of (\d+)$/);
  check("missing genes: the count and the names of the missing genes are shown",
    counts && Number(counts[2]) - Number(counts[1]) === 3 && lacking.includes("missing:"), `${counts ? counts[0] : "?"} · ${lacking.replace(/\s+/g, " ").slice(0, 150)}`);
  await tab("results");
  await chooseGroup("CMPD-A");
  const lackingCells = await page.$$eval('#results-table tr[data-row="CL-01"] td[data-model]', nodes => nodes.map(n => n.dataset.withheld ?? "value"));
  check("missing genes: E2 and scaled E2 are withheld, E0 and E1 are still shown", lackingCells.join() === "value,value,missing_genes,no_e2", lackingCells.join());
  const lackingReason = await text("#withheld-list");
  check("missing genes: the reason says the model is not run on a partial gene set",
    lackingReason.includes(`3 of the ${counts ? counts[2] : "?"} genes`) && lackingReason.includes("not run on a partial gene set"));
  await page.screenshot({ path: path.join(OUT, "missing-genes.png"), fullPage: true });

  // --- a DNA-only file ----------------------------------------------------------------------
  await page.click("#example-dna");
  await page.waitForSelector("#dna-notice");
  check("DNA-only file: the page explains that measured pretreatment RNA is required",
    (await text("#dna-notice")).includes("measured pretreatment RNA") && (await text('#samples-table tr[data-sample="CL-01"]')).includes("DNA only"));
  await tab("results");
  await chooseGroup("CMPD-A");
  check("DNA-only file: the expression model is withheld for that reason",
    (await page.getAttribute('td[data-model="E2_expression"][data-sample="CL-01"]', "data-withheld")) === "dna_only");

  // --- the blinded order, by hand, with the downloaded files -----------------------------------------
  await page.click("#new-session");
  await page.waitForFunction(() => document.querySelectorAll("#drug-cards .card").length === 0);
  const send = async (input, name, done) => { await page.setInputFiles(input, file(name)); await page.waitForFunction(done); };
  await send("#drug-file", "supported-drug.smi", () => document.querySelectorAll("#drug-cards .card").length === 1);
  await send("#drug-file", "unfamiliar-compound.sdf", () => document.querySelectorAll("#drug-cards .card").length === 2);
  await send("#samples-file", "samples.csv", () => document.querySelectorAll("#samples-table tr[data-sample]").length === 13);
  await send("#expression-file", "expression.csv", () => document.querySelector("#expression-facts") !== null);
  await send("#plate-file", "plate-map.csv", () => document.querySelectorAll("#results-table tr[data-row]").length > 0);
  await tab("plate");
  await page.setInputFiles("#outcomes-file", file("outcomes.csv"));
  await page.waitForFunction(() => !document.querySelector("#message").hidden);
  check("blinded mode: outcomes are refused before the seal", (await text("#message")).includes("seal the predictions before loading outcomes"));
  await tab("results");
  check("blinded mode: nothing measured is shown after the refused upload", (await text('td[data-measured="CL-01"]')).includes("not loaded"));
  await tab("plate");
  await page.click("#seal");
  await page.waitForSelector("#seal-digest");
  const digest = ((await text("#seal-digest")).match(/[0-9a-f]{64}/) || [null])[0];
  check("blinded mode: sealing shows the SHA-256 of the prediction record", digest !== null, digest);
  await page.setInputFiles("#outcomes-file", file("outcomes.csv"));
  await page.waitForFunction(() => document.querySelector("#seal-box").textContent.includes("sealed first"));
  check("blinded mode: outcomes are accepted after the seal and inputs are locked", (await text("#seal-box")).includes("Inputs are now locked") && await page.locator("#seal").isDisabled());
  await tab("results");
  await chooseGroup("CMPD-A");
  const byHand = await page.getAttribute('td[data-model="E2_expression"][data-sample="CL-01"]', "data-value");
  check("files uploaded by hand give the same prediction as the example button", byHand === e2, `${byHand} = ${e2}`);
  check("files uploaded by hand show the measured value once outcomes are in", (await value('td[data-measured="CL-01"]')) === measuredA);
  const sealRecord = JSON.parse(fs.readFileSync(path.join((await (await page.request.get(base + "/api/state")).json()).session_directory, "prediction_record.json"), "utf8"));
  check("the sealed record on disk is the one shown", sealRecord.record_sha256 === digest);

  check("the page asked nothing of any other host", outside.length === 0, outside.slice(0, 3).join(" "));
  check("no console error, page error or failed request, apart from the one expected refusal",
    problems.length === 0 && refusals === 1, problems.slice(0, 3).join(" | ") || `${refusals} refusal(s)`);
  check("footer states that the prototype gives no treatment recommendation", (await text("footer")).includes("no treatment recommendation"));

  if (DOCS) {                             // a 256-colour palette keeps the committed pictures small; optional
    const pictures = ["workspace-example.png", "workspace-plate.png", "workspace-drug.png"].map(name => path.join(ROOT, "docs", "images", name));
    const shrink = spawnSync(PYTHON, ["-c", "import sys\nfrom PIL import Image\nfor p in sys.argv[1:]:\n    Image.open(p).convert('RGB')" +
      ".quantize(colors=256, method=Image.Quantize.MEDIANCUT, dither=Image.Dither.NONE).save(p, optimize=True)", ...pictures], { env: ENV, encoding: "utf8" });
    console.log(shrink.status === 0 ? "docs/images/workspace-*.png written (256-colour palette)" : "docs/images/workspace-*.png written as captured (Pillow not available)");
  }
  failed = checks.some(c => !c.passed);
  const summary = { models: state0.models.kind, label: state0.models.label, passed: checks.filter(c => c.passed).length,
    failed: checks.filter(c => !c.passed).length, comparison, first_group: firstGroup, checks, out: OUT };
  fs.writeFileSync(path.join(OUT, "walkthrough-result.json"), JSON.stringify(summary, null, 1));
  console.log(`\n${summary.passed} checks passed, ${summary.failed} failed (${state0.models.kind}).`);
  console.log(`On-screen predictions compared with the command line: ${equal} of ${compared} equal, largest difference ${worst}.`);
  console.log(`Output kept in ${OUT}`);
} catch (error) {
  failed = true;
  console.error("Walkthrough stopped: " + (error && error.stack ? error.stack : error));
  console.error(serverLog);
} finally {
  if (browser) await browser.close();
  await stop();
}
process.exit(failed ? 1 : 0);
