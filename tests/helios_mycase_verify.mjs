// §5 real-model proof for the "My case" workflow: the browser agrees with the CLI, two cases run in
// succession without state bleed, a result file from the wrong case is refused in the UI, and the layout
// holds at laptop and phone widths. Unlike tests/helios_walkthrough.mjs (synthetic-demo, CI-safe), this
// needs the built helios-shortlist-2 model under .data-cache, so it is run locally, not in CI.
//
//   QHL_PYTHON=/path/to/python node tests/helios_mycase_verify.mjs [--docs]
//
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
const DOCS = args.includes("--docs");
const PY = process.env.QHL_PYTHON || "python";
const workDir = fs.mkdtempSync(path.join(os.tmpdir(), "helios-mc-"));
const env = { ...process.env, OPENBLAS_NUM_THREADS: "1", OMP_NUM_THREADS: "1" };

// A non-lung case: CVCL_0320 is a Bowel (colorectal) line, held out of training.
const LINE = "CVCL_0320", GENE = "FOS", DIR = "decrease", DOSE = "5", HOURS = "24";
const PANEL = ["AZD1390", "EX229", "Afatinib", "Irinotecan", "TAK-901", "Minodronic acid",
               "AT7519", "PF-06260933", "LY-2584702 (tosylate salt)", "Tubulin inhibitor 6"];
const candCsv = "candidate_id,token,units,cost\n" +
  PANEL.map((t, i) => `C${String(i + 1).padStart(2, "0")},${t},2,100`).join("\n");

const checks = [];
const check = (name, passed, detail = "") => { checks.push({ name, passed }); console.log(`${passed ? "ok  " : "FAIL"}  ${name}${detail ? "  [" + detail + "]" : ""}`); };

// ---- CLI ground truth -------------------------------------------------------------------------------
const cli = spawnSync(PY, [path.join(ROOT, "src", "helios_shortlist2.py"), "rank",
  "--cell-line", LINE, "--gene", GENE, "--direction", DIR, "--dose", DOSE,
  "--candidates", PANEL.join(",")], { env, encoding: "utf8" });
let cliTop = null, cliServed = null;
try { const d = JSON.parse(cli.stdout); cliTop = d.top_three; cliServed = d.served_model; } catch (e) { /* reported below */ }
check("the CLI ranks the non-lung case and returns a top-three", Array.isArray(cliTop) && cliTop.length === 3,
  cliTop ? cliTop.join(", ") : (cli.stdout || cli.stderr || "").slice(0, 120));

// ---- browser ----------------------------------------------------------------------------------------
const port = await new Promise(res => { const s = net.createServer(); s.listen(0, "127.0.0.1", () => { const p = s.address().port; s.close(() => res(p)); }); });
const base = `http://127.0.0.1:${port}`;
// default --models auto loads the built frozen model when present
const server = spawn(PY, [path.join(ROOT, "src", "workspace.py"), "--work-dir", workDir, "serve", "--port", String(port)], { env, stdio: ["ignore", "pipe", "pipe"] });
let log = ""; server.stdout.on("data", c => log += c); server.stderr.on("data", c => log += c);
for (let i = 0; i < 200; i++) { if (log.includes(`http://127.0.0.1:${port}/`)) break; await new Promise(r => setTimeout(r, 200)); }

const browser = await chromium.launch();
const ctx = await browser.newContext({ viewport: { width: 1280, height: 900 }, deviceScaleFactor: 2, acceptDownloads: true });
const page = await ctx.newPage();
page.setDefaultTimeout(60000);
const problems = [];
page.on("console", m => { if (m.type() === "error") problems.push("console: " + m.text()); });
page.on("pageerror", e => problems.push("page: " + e.message));
const outside = [];
page.on("request", r => { const u = r.url(); if (!u.startsWith(base + "/") && !u.startsWith("data:")) outside.push(u); });

const fillCase = async (caseId, line, gene, cands, cancer) => {
  await page.fill("#mc-caseid", caseId);
  await page.selectOption("#mc-source", "established cell line");
  await page.fill("#mc-cancer", cancer);
  await page.fill("#mc-gene", gene);
  await page.selectOption("#mc-dir", DIR);
  await page.selectOption("#mc-dose", DOSE);
  await page.fill("#mc-hours", HOURS);
  await page.fill("#mc-line", line);
  await page.fill("#mc-cands", cands);
  await page.click("#mc-run");
};
const topThreeFromDom = async () => {
  // The "Strongest predicted effect" decision marks its top-three as tr.chosen, in rank order; each
  // candidate cell reads "C01: AZD1390" — take the token after the colon.
  const cells = await page.$$eval(".mc-decision.supported table tbody tr.chosen td:nth-child(2)",
    tds => tds.map(td => td.textContent.split(":").slice(1).join(":").trim()));
  return cells.length ? cells : null;
};

try {
  await page.goto(base + "/");
  await page.waitForSelector("#panel-mycase:not([hidden])");

  // (1) supported non-lung case: browser top-three must equal the CLI's
  await fillCase("CASE-CRC-777", LINE, GENE, candCsv, "Bowel");
  await page.waitForSelector("#mc-out .mc-banner", { timeout: 90000 });
  const bTop = await topThreeFromDom();
  check("the browser ranks the same non-lung case and shows a top-three", Array.isArray(bTop) && bTop.length === 3,
    bTop ? bTop.join(", ") : "none");
  check("browser top-three equals the CLI top-three (same engine, same inputs)",
    bTop && cliTop && JSON.stringify(bTop) === JSON.stringify(cliTop),
    `browser=[${bTop}] cli=[${cliTop}]`);

  // lock, then score a correct results file (header-named columns + case_id), then a wrong-case file
  await page.waitForSelector("#mc-out .sp-block code");
  await page.getByText("Import measured outcomes and score against the lock").click();
  const scoreBtn = page.getByRole("button", { name: "Score", exact: true });
  const okCsv = "case_id,candidate_id,measured_effect\n" +
    PANEL.map((t, i) => `CASE-CRC-777,C${String(i + 1).padStart(2, "0")},${(-1.2 + i * 0.12).toFixed(3)}`).join("\n");
  await page.fill("#mc-outcomes", okCsv);
  await scoreBtn.click();
  await page.waitForSelector("#mc-score-out .mc-banner", { timeout: 60000 });
  const okBanner = (await page.locator("#mc-score-out .mc-banner").first().textContent()) || "";
  check("a correctly case-stamped results file is matched to the lock", /Matched to lock/.test(okBanner),
    okBanner.replace(/\s+/g, " ").slice(0, 80));

  const wrongCsv = "case_id,candidate_id,measured_effect\n" +
    PANEL.map((t, i) => `CASE-OTHER-999,C${String(i + 1).padStart(2, "0")},${(-1.0 + i * 0.1).toFixed(3)}`).join("\n");
  await page.fill("#mc-outcomes", wrongCsv);
  await scoreBtn.click();
  await page.waitForFunction(() => /refused/i.test(document.querySelector("#mc-score-out .mc-banner")?.textContent || ""), null, { timeout: 60000 });
  const wrongTxt = (await page.locator("#mc-score-out").textContent()) || "";
  check("a results file from the wrong case is refused, naming the case-id mismatch",
    /refused/i.test(wrongTxt) && /case_id/i.test(wrongTxt), wrongTxt.replace(/\s+/g, " ").slice(0, 110));

  // (C2) round-trip the ACTUAL exported blank file (it quotes effect_unit, which contains commas — the
  // parser must honour the quotes or every later column misaligns), then prove a stale export is refused.
  const blankV1 = await page.evaluate(() => mcState.exports.results_table_csv);
  const sel = await page.evaluate(() => (mcState.lock.locked.selection || []).slice());
  const caseIdNow = await page.evaluate(() => mcState.case.case_id);
  const nSel = sel.length;
  const scoreAndRead = async (csv) => {
    // clear the previous result first, so we wait for THIS score's banner, not a lingering one
    await page.evaluate(() => { const b = document.querySelector("#mc-score-out"); if (b) b.innerHTML = ""; });
    await page.fill("#mc-outcomes", csv);
    await scoreBtn.click();
    await page.waitForFunction(() => {
      const b = document.querySelector("#mc-score-out .mc-banner");
      return !!b && /Matched to lock|refused/i.test(b.textContent || "");
    }, null, { timeout: 60000 });
    return (await page.locator("#mc-score-out .mc-banner").first().textContent() || "").replace(/\s+/g, " ");
  };
  const blankBanner = await scoreAndRead(blankV1);
  check("the untouched exported blank file reimports as all-unknown (0 tested)",
    /Matched to lock/.test(blankBanner) && /Tested 0,/.test(blankBanner) && new RegExp(`unknown ${nSel}\\b`).test(blankBanner),
    blankBanner.slice(0, 90));

  // one measured cell, the rest blank -> exactly one tested
  const partial = "case_id,candidate_id,measured_effect\n" +
    sel.map((cid, i) => `${caseIdNow},${cid},${i === 0 ? "-0.55" : ""}`).join("\n");
  const partialBanner = await scoreAndRead(partial);
  check("a partial file (one measured, the rest blank) scores exactly one tested",
    /Matched to lock/.test(partialBanner) && /Tested 1,/.test(partialBanner) && new RegExp(`unknown ${nSel - 1}\\b`).test(partialBanner),
    partialBanner.slice(0, 90));

  // apply an override in the UI: swap off the first selected candidate for one that is not selected; this
  // makes a NEW lock version and re-exports. The blank file from the earlier version must then be refused.
  const override = await page.evaluate((selIds) => {
    const all = (mcState.case.candidates || []).map(c => c.candidate_id);
    const put = all.find(i => !selIds.includes(i));
    return { take: selIds[0], put };
  }, sel);
  await page.getByText(/Swap a candidate|change the plan/).click();
  await page.selectOption("#mc-ov-remove", override.take);
  await page.selectOption("#mc-ov-add", override.put);
  await page.fill("#mc-ov-reason", "documented alternative fits the bench better");
  await page.fill("#mc-ov-by", "BA");
  await page.click("#mc-out .hr-form button.primary");
  await page.waitForFunction(() => (mcState.lock && mcState.lock.version) >= 2, null, { timeout: 60000 });
  // the score box was re-rendered by renderMyCase; re-open it and import the STALE v1 file
  await page.getByText("Import measured outcomes and score against the lock").click();
  const staleBanner = await scoreAndRead(blankV1);
  check("a results file from before an override is refused as a stale export",
    /refused/i.test(staleBanner), staleBanner.slice(0, 110));
  const staleTxt = (await page.locator("#mc-score-out").textContent() || "").replace(/\s+/g, " ");
  check("the stale-export refusal names the lock mismatch", /stale export/i.test(staleTxt), staleTxt.slice(0, 140));

  // the correctly re-exported (v2) blank file is accepted again
  const blankV2 = await page.evaluate(() => mcState.exports.results_table_csv);
  const v2Banner = await scoreAndRead(blankV2);
  check("the current (post-override) blank export is accepted",
    /Matched to lock/.test(v2Banner) && /Tested 0,/.test(v2Banner), v2Banner.slice(0, 90));

  // (2) two cases in succession: load a different supported case; the output must switch to it
  // (renderMyCase rebuilds #mc-out only after its awaits, so wait for the new case id to land)
  await fillCase("CASE-SKIN-222", "CVCL_1381", "FOS", candCsv, "Skin");   // CVCL_1381 = Skin, held out
  await page.waitForFunction(() => /CASE-SKIN-222/.test(document.querySelector("#mc-out")?.textContent || ""),
    null, { timeout: 90000 });
  const out2 = (await page.locator("#mc-out").textContent()) || "";
  check("a second case in succession replaces the first (no state bleed)",
    out2.includes("CASE-SKIN-222") && !out2.includes("CASE-CRC-777") && !out2.includes("CASE-OTHER-999"),
    out2.match(/CASE-[A-Z0-9-]+/g)?.join(" ") || "");

  // (3) layouts
  await page.setViewportSize({ width: 1024, height: 768 });
  await page.waitForTimeout(200);
  const lap = await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
  check("no horizontal page scroll at 1024px (laptop width)", lap <= 1, `overflow=${lap}px`);
  if (DOCS) { await page.screenshot({ path: path.join(ROOT, "docs", "images", "helios-mycase-laptop.png"), fullPage: true }); }
  await page.setViewportSize({ width: 380, height: 780 });
  await page.waitForTimeout(200);
  const ph = await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
  check("no horizontal page scroll at 380px (phone width)", ph <= 1, `overflow=${ph}px`);

  check("the page asked nothing of any other host", outside.length === 0, outside.join(" "));
  check("no console or page error", problems.length === 0, problems.join(" | "));
} finally {
  await browser.close();
  server.kill();
}
const failed = checks.filter(c => !c.passed).length;
console.log(`\n${checks.length - failed} checks passed, ${failed} failed.`);
process.exit(failed ? 1 : 0);
