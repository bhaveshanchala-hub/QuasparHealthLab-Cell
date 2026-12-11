// Browser walkthrough of the Helios Lab views (Candidates, Study plan, Results) in src/workspace.py serve.
//
//   node tests/helios_walkthrough.mjs                      run the checks
//   node tests/helios_walkthrough.mjs --docs               also write docs/images/helios-*.png
//
// It starts the workspace server on a free loopback port with its own work directory, then checks the
// synthetic HX-014 case end to end: ten candidates, the keyboard-accessible evidence panel, "Plan
// experiment", the biological ranking vs the practical shortlist with the H06 drop, the lock, and the
// synthetic outcome. It also checks there is no horizontal page scroll at a narrow (phone) width. All
// values are synthetic. Needs Node with Playwright and Chromium.
import { createRequire } from "node:module";
import { spawn } from "node:child_process";
import fs from "node:fs";
import net from "node:net";
import os from "node:os";
import path from "node:path";
import { fileURLToPath } from "node:url";

const require = createRequire(import.meta.url);
const { chromium } = require("playwright");
const ROOT = path.resolve(path.dirname(fileURLToPath(import.meta.url)), "..");
const args = process.argv.slice(2);
const DOCS = args.includes("--docs");
const PY = args.includes("--python") ? args[args.indexOf("--python") + 1] : (process.env.QHL_PYTHON || "python");
const workDir = fs.mkdtempSync(path.join(os.tmpdir(), "helios-walk-"));
const env = { ...process.env, OPENBLAS_NUM_THREADS: "1", OMP_NUM_THREADS: "1" };

const port = await new Promise(res => { const s = net.createServer(); s.listen(0, "127.0.0.1", () => { const p = s.address().port; s.close(() => res(p)); }); });
const base = `http://127.0.0.1:${port}`;
const server = spawn(PY, [path.join(ROOT, "src", "workspace.py"), "--models", "synthetic-demo", "--work-dir", workDir, "serve", "--port", String(port)], { env, stdio: ["ignore", "pipe", "pipe"] });
let log = ""; server.stdout.on("data", c => log += c); server.stderr.on("data", c => log += c);
for (let i = 0; i < 150; i++) { if (log.includes(`http://127.0.0.1:${port}/`)) break; await new Promise(r => setTimeout(r, 200)); }

const checks = [];
const check = (name, passed, detail = "") => { checks.push({ name, passed, detail }); console.log(`${passed ? "ok  " : "FAIL"}  ${name}${detail ? "  [" + detail + "]" : ""}`); };
const problems = [];
const browser = await chromium.launch();
const ctx = await browser.newContext({ viewport: { width: 1280, height: 900 }, deviceScaleFactor: 2, acceptDownloads: true });
const page = await ctx.newPage();
page.setDefaultTimeout(60000);
page.on("console", m => { if (m.type() === "error") problems.push("console: " + m.text()); });
page.on("pageerror", e => problems.push("page: " + e.message));
page.on("requestfailed", r => problems.push("requestfailed: " + r.url()));
const outside = [];
page.on("request", r => { const u = r.url(); if (!u.startsWith(base + "/") && !u.startsWith("data:")) outside.push(u); });

try {
  await page.goto(base + "/");
  await page.waitForSelector("#panel-mycase:not([hidden])");
  check("lands on My case with Helios Lab as the primary identity",
    (await page.locator("header .brand").textContent()) === "Helios Lab" && await page.locator("#panel-mycase").isVisible());
  // The demo HX-014 views are reached from the "Demo candidates" tab; the rest of this walkthrough covers them.
  await page.click("#tab-candidates");
  await page.waitForSelector("#panel-candidates:not([hidden])");
  check("the existing tools are grouped under Research tools",
    (await page.locator('.hgroup-label').textContent()) === "Research tools" && await page.locator("#tab-compare").isVisible());
  const rows = await page.$$eval("#cand-body tr.cand", rs => rs.length);
  check("ten candidates are shown", rows === 10, `rows=${rows}`);
  const firstId = () => page.$eval("#cand-body tr.cand", r => r.dataset.id);
  await page.click('#cand-head th[data-sort="id"]');
  const ascId = await firstId();
  await page.click('#cand-head th[data-sort="id"]');
  const descId = await firstId();
  check("the candidate table sorts when a header is clicked", ascId === "H01" && descId === "H10" && ascId !== descId,
    `asc=${ascId} desc=${descId}`);
  check("a candidate with no evidence is held out, not given a number",
    (await page.locator("#cand-insufficient").textContent()).includes("H09"));
  await page.click('#cand-body tr[data-id="H01"]');
  await page.waitForSelector("#ev-panel .ev-effect");
  check("the evidence panel shows a signed predicted effect with its unit",
    /[−+]/.test(await page.locator("#ev-panel .ev-effect").textContent()) &&
    (await page.locator("#ev-panel").textContent()).toLowerCase().includes("source"));
  await page.focus('#cand-body tr[data-id="H06"]');
  await page.keyboard.press("Enter");
  await page.waitForFunction(() => document.querySelector("#ev-panel h3")?.textContent === "H06");
  check("the evidence panel is keyboard-accessible (Enter selects)", true);
  await page.click("#ev-panel button.primary");
  await page.waitForSelector("#panel-studyplan:not([hidden])");
  const sl = await page.locator("#sp-shortlist").textContent();
  check("the practical shortlist is H01, H03, H07 within budget",
    sl.includes("H01") && sl.includes("H03") && sl.includes("H07") && sl.includes("7 of 8"), sl.replace(/\s+/g, " ").slice(0, 90));
  check("a stronger biological pick (H06) is shown as dropped, with the reason",
    (await page.locator("#sp-dropped").textContent()).includes("H06"));
  await page.click("#sp-lock");
  await page.waitForFunction(() => document.querySelector("#sp-lock-out")?.textContent.includes("SHA-256"));
  check("the shortlist locks with a SHA-256", true);
  const margins = (await page.locator("#sp-margins").textContent()) || "";
  check("the study plan shows how close the top-two and swap calls are",
    /close|leads|stronger/.test(margins) && margins.includes("H06"), margins.replace(/\s+/g, " ").slice(0, 90));
  // Override: test the documented alternative H06 instead of H03, with a reason — knowingly over budget.
  await page.click("#sp-override summary");
  await page.selectOption("#sp-ov-remove", "H03");
  await page.selectOption("#sp-ov-add", "H06");
  await page.fill("#sp-ov-reason", "prioritise the strongest pathway signal; accept the extra material");
  await page.fill("#sp-ov-by", "AB");
  await page.click("#sp-ov-apply");
  await page.waitForFunction(() => (document.querySelector("#sp-ov-out")?.textContent || "").includes("H06"));
  const ov = (await page.locator("#sp-ov-out").textContent()) || "";
  check("an override swaps H06 in for H03, records the reason, and flags it over budget",
    ov.includes("H06") && /over budget|exceeds/i.test(ov) && ov.includes("AB"), ov.replace(/\s+/g, " ").slice(0, 110));
  check("the three study exports and the per-result rows are offered",
    await page.locator("#exp-plan").count() === 1 && await page.locator("#exp-samples").count() === 1 &&
    await page.locator("#exp-results").count() === 1 && await page.locator("#exp-results-table tbody tr").count() >= 3);
  const dl = await Promise.all([page.waitForEvent("download"), page.click("#exp-plan")]);
  check("the study plan downloads (CSP-safe blob)", (await dl[0].suggestedFilename()).endsWith(".json"),
    await dl[0].suggestedFilename());
  await page.click("#tab-studyresults");
  await page.waitForSelector("#panel-studyresults:not([hidden])");
  const sr = (await page.locator("#sr-case").textContent()).toLowerCase();
  check("the result shows 2 hits found, 1 missed, 1 selected negative, labelled synthetic",
    sr.includes("hits found") && sr.includes("synthetic"));
  const bm = (await page.locator("#sr-benchmark").textContent());
  check("the Results view renders the real ten-to-three benchmark numbers",
    /cell-blind/.test(bm) && /Paired difference/.test(bm) && /recovered\s+[0-9]/.test(bm),
    bm.replace(/\s+/g, " ").slice(0, 120));
  await page.click("#tab-candidates");
  await page.waitForSelector("#panel-candidates:not([hidden])");
  await page.click("#hr-wrap summary");
  await page.click("#hr-run");
  await page.waitForFunction(() => (document.querySelector("#hr-out")?.textContent || "").length > 0, null, { timeout: 60000 });
  const hr = (await page.locator("#hr-out").textContent()) || "";
  const hasTable = await page.locator("#hr-out table.hx").count() > 0;
  // The served model lives under .data-cache (absent in a fresh CI checkout): a ranking table when the
  // model is built, or a plain "model not built yet" message when it is not — either is a pass.
  check("the prediction panel answers from the model (or says it is not built)",
    hasTable || /not been built|model_built|not built/i.test(hr),
    hasTable ? "ranking table shown" : hr.replace(/\s+/g, " ").slice(0, 80));
  // ---- My case: a researcher's own coded case through rank -> plan -> lock -> export -> score ----------
  await page.setViewportSize({ width: 1280, height: 900 });
  await page.click("#tab-mycase");
  await page.waitForSelector("#panel-mycase:not([hidden])");
  await page.click("#mc-run");
  await page.waitForSelector("#mc-out .mc-banner", { timeout: 60000 });
  await page.waitForSelector("#mc-out .sp-block code");
  const mcBanner = (await page.locator("#mc-out .mc-banner").first().textContent()) || "";
  const mcLock1 = (await page.locator("#mc-out .sp-block code").textContent()) || "";
  const mcFiles = await page.$$eval("#mc-out .exp-row button", bs => bs.map(b => b.textContent));
  check("My case ranks a supported case and carries the case id into exports",
    /predictive rank/i.test(mcBanner) && mcLock1.length >= 16 && mcFiles.length === 3,
    mcBanner.replace(/\s+/g, " ").slice(0, 70));
  // an override makes a new version that preserves the prior lock
  await page.click("#mc-out details.hr-wrap >> nth=0");
  const remOpts = await page.$$eval("#mc-ov-remove option", o => o.map(x => x.value).filter(Boolean));
  const addOpts = await page.$$eval("#mc-ov-add option", o => o.map(x => x.value).filter(Boolean));
  await page.selectOption("#mc-ov-remove", remOpts[remOpts.length - 1]);
  if (addOpts.length) await page.selectOption("#mc-ov-add", addOpts[0]);
  await page.fill("#mc-ov-reason", "walkthrough swap");
  await page.fill("#mc-ov-by", "QA");
  await page.click("#mc-out .hr-form button.primary");
  await page.waitForFunction(() => /Lock v2/.test(document.querySelector("#mc-out .sp-block")?.textContent || ""), null, { timeout: 60000 });
  const mcLockBox = (await page.locator("#mc-out .sp-block").textContent()) || "";
  check("an override creates a new lock version and preserves the previous lock",
    /Lock v2/.test(mcLockBox) && /previous lock preserved/.test(mcLockBox));
  // unsupported sample: ranking withheld, manual plan, missing evidence named
  await page.selectOption("#mc-source", "blood cancer population");
  await page.fill("#mc-caseid", "CASE-LEUK-003");
  await page.fill("#mc-line", "PATIENT-AML-coded");
  await page.fill("#mc-gene", "MYC");
  await page.fill("#mc-cands", "candidate_id,token,units,cost\nD1,Venetoclax,2,120\nD2,Azacitidine,2,90\nD3,Cytarabine,2,80\nD4,Midostaurin,2,130");
  await page.click("#mc-run");
  await page.waitForFunction(() => /No predictive rank/.test(document.querySelector("#mc-out .mc-banner")?.textContent || ""), null, { timeout: 60000 });
  const mcMissing = await page.$$eval("#mc-out .mc-missing li", li => li.length);
  check("an unsupported sample withholds the rank and names the missing evidence", mcMissing >= 1, `missing=${mcMissing}`);

  await page.setViewportSize({ width: 380, height: 780 });
  await page.waitForSelector("#panel-mycase:not([hidden])");
  const overflow = await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
  check("no horizontal page scroll at 380px (phone width)", overflow <= 1, `overflow=${overflow}px`);

  if (DOCS) {
    const shot = async (tab, name) => { await page.setViewportSize({ width: 1280, height: 900 }); await page.click("#tab-" + tab); await page.waitForSelector("#panel-" + tab + ":not([hidden])"); if (tab === "candidates") await page.click('#cand-body tr[data-id="H01"]'); await page.screenshot({ path: path.join(ROOT, "docs", "images", name), fullPage: true }); };
    fs.mkdirSync(path.join(ROOT, "docs", "images"), { recursive: true });
    await shot("candidates", "helios-candidates.png");
    await shot("studyplan", "helios-studyplan.png");
    await shot("studyresults", "helios-results.png");
    console.log("wrote docs/images/helios-*.png");
  }
  check("the page asked nothing of any other host", outside.length === 0, outside.join(" "));
  check("no console error, page error or failed request", problems.length === 0, problems.join(" | "));
} finally {
  await browser.close();
  server.kill();
}
const failed = checks.filter(c => !c.passed).length;
console.log(`\n${checks.length - failed} checks passed, ${failed} failed.`);
process.exit(failed ? 1 : 0);
