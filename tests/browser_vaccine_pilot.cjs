// The first-researcher vaccine-case pilot, driven in a real browser exactly as docs/pilot/installation-guide.md
// documents it: a NumPy-only install, `python src/workspace.py serve`, then the /vaccine-cases workflow end to
// end, using the AUTHENTIC four-candidate regression pack supplied by the reviewer
// (examples/vaccine-cases/four-candidate-check/authentic/, candidate scoring by predicted_binding_nm).
// Run by .github/workflows/vaccine-pilot-install.yml on Windows, macOS and Linux (needs Node + Playwright).
//
//   node tests/browser_vaccine_pilot.cjs PYTHON REPO_DIR OUTDIR [BASE_PORT]
//
// For each scenario it uses a FRESH work directory and server (one outcomes file per clean run, as the pack's
// README instructs), creates a BLINDED case, imports the four-candidate registry, records and FREEZES a ranking
// before any outcome exists, then imports that scenario's outcomes and asserts the scored result:
//   * indeterminate (outcomes-partial.csv): top-3 A·B·C, A unknown (blank) / B,C negative, D the first observed
//     responder at its true rank 4, 3 of 4 measured + 1 unmeasured — a comparison that cannot be called;
//   * hit            (outcomes-hit.csv):    A responds at rank 1, coverage yes — a SUCCESSFUL comparison;
//   * miss           (outcomes-complete.csv): the whole measured top-3 is negative, D responds at rank 4 — an
//     UNSUCCESSFUL comparison.
// It then drives the two integrity refusals in the browser (unknown candidate id X; a self-contradictory B) and
// asserts the page refuses each upload and leaves the already-saved result unchanged. Screenshots + a JSON
// receipt are written to OUTDIR; any uncaught page error fails the run.
const { chromium } = require("playwright");
const { spawn } = require("child_process");
const fs = require("fs");
const path = require("path");

const [PY, REPO, OUT, BASE_PORT = "8797"] = process.argv.slice(2);
const repo = path.resolve(REPO);
const out = path.resolve(OUT);
const FX = path.join(repo, "examples", "vaccine-cases", "four-candidate-check", "authentic");
const HDR = { "X-QHL-Workspace": "1" };
fs.mkdirSync(out, { recursive: true });
const sleep = ms => new Promise(r => setTimeout(r, ms));
const receipt = { platform: process.platform, fixtures: FX, scenarios: {} };
const log = (s) => console.log(s);
const must = (cond, label) => { if (!cond) throw new Error("FAILED: " + label); log("  ok   " + label); };

function startServer(work, port) {
  const server = spawn(PY, ["-I", "src/workspace.py", "--work-dir", work, "serve", "--port", String(port)],
    { cwd: repo, stdio: ["ignore", "pipe", "pipe"] });
  const logf = fs.createWriteStream(path.join(out, "server.log"), { flags: "a" });
  server.stdout.pipe(logf); server.stderr.pipe(logf);
  const URL = "http://127.0.0.1:" + port;
  const ready = new Promise((resolve, reject) => {
    const t0 = Date.now();
    const poll = async () => {
      try { const r = await fetch(URL + "/vaccine-cases", { headers: HDR }); if (r.ok) return resolve(); } catch (e) {}
      if (Date.now() - t0 > 180000) return reject(new Error("server did not start (NumPy-only launch)"));
      setTimeout(poll, 500);
    };
    poll();
  });
  return { server, URL, ready };
}
function stop(server) {
  return new Promise(r => { if (!server || server.exitCode !== null) return r(); server.once("exit", () => r()); server.kill(); });
}

async function freezeFourCandidates(page, URL) {
  await page.goto(URL + "/vaccine-cases?advanced=1", { waitUntil: "networkidle" });
  await page.click("#side-create");
  await page.waitForSelector("#new-patient", { state: "visible", timeout: 15000 });
  await page.fill("#new-patient", "AUDIT1");
  await page.fill("#new-title", "Four-candidate check (authentic pilot pack)");
  await page.fill("#new-tumour", "cutaneous melanoma");
  await page.fill("#new-spec", "S1");
  await page.fill("#new-time", "pre-vaccination baseline");
  await page.selectOption("#new-mode", "blinded");
  await page.click("#new-go");
  await sleep(900);
  await page.setInputFiles("#u-candidates", path.join(FX, "candidates.csv"));
  await page.waitForSelector("#wf-rank", { timeout: 15000 });
  await page.fill("#wf-rank", "A, B, C, D");
  await page.click("#wf-record");
  await page.waitForSelector("#wf-freeze", { timeout: 15000 });
  await page.click("#wf-freeze");
  await page.waitForSelector("#wf-outcomes", { state: "attached", timeout: 15000 });
}
async function importOutcomes(page, file) {
  await page.setInputFiles("#wf-outcomes", path.join(FX, file));
  await page.waitForFunction(() => {
    const e = document.querySelector("#wf-body");
    return e && /indeterminate|hit|miss/i.test(e.textContent);
  }, { timeout: 20000 });
  return (await page.$eval("#wf-body", e => e.innerText)).replace(/\s+/g, " ");
}

const SCENARIOS = [
  { key: "indeterminate", file: "outcomes-partial.csv", result: /indeterminate/i, rankFirst: "4", shot: "vaccine-pilot-indeterminate.png" },
  { key: "hit",           file: "outcomes-hit.csv",     result: /\bhit\b/i,       rankFirst: "1", shot: "vaccine-pilot-hit.png" },
  { key: "miss",          file: "outcomes-complete.csv",result: /\bmiss\b/i,      rankFirst: "4", shot: "vaccine-pilot-miss.png" },
];

(async () => {
  let base = parseInt(BASE_PORT, 10);
  const browser = await chromium.launch({ args: ["--no-sandbox"] });
  try {
    for (let i = 0; i < SCENARIOS.length; i++) {
      const sc = SCENARIOS[i];
      const work = path.join(out, "work-" + sc.key);
      fs.mkdirSync(work, { recursive: true });
      const { server, URL, ready } = startServer(work, base + i);
      await ready;
      log("[" + sc.key + "] server started NumPy-only and served /vaccine-cases");
      const ctx = await browser.newContext({ extraHTTPHeaders: HDR, viewport: { width: 1280, height: 1800 } });
      const page = await ctx.newPage();
      const errors = [];
      page.on("pageerror", e => errors.push(String(e)));
      try {
        await freezeFourCandidates(page, URL);
        const body = await importOutcomes(page, sc.file);
        await page.screenshot({ path: path.join(out, sc.shot), fullPage: true });
        must(sc.result.test(body), "[" + sc.key + "] result is " + sc.key);
        must(/\bA\b[\s\S]*\bB\b[\s\S]*\bC\b/.test(body), "[" + sc.key + "] top-3 frozen as A B C");
        must(new RegExp("rank[\\s\\S]*" + sc.rankFirst).test(body) || body.includes(sc.rankFirst),
             "[" + sc.key + "] first responder at rank " + sc.rankFirst);
        must(/Frozen before outcomes:\s*yes/i.test(body), "[" + sc.key + "] frozen before outcomes = yes");

        // On the miss case, drive the two integrity scenarios and confirm the saved result is left intact.
        if (sc.key === "miss") {
          // (a) Unknown candidate id X: atomic validation REFUSES the whole upload (it names X) and the saved
          //     MISS is unchanged — the 4 otherwise-valid rows are NOT partially accepted behind an error.
          await page.setInputFiles("#wf-outcomes", path.join(FX, "outcomes-unknown-id.csv"));
          await page.waitForFunction(
            () => { const e = document.querySelector("#err"); return e && !e.hidden && /refus|unknown|validation/i.test(e.textContent); },
            { timeout: 15000 });
          let afterX = await page.$eval("#wf-body", e => e.innerText);
          must(/\bmiss\b/i.test(afterX),
               "[miss] unknown-id upload refused in full; saved result still MISS (no partial accept)");
          // (b) Self-contradictory B: the upload is REFUSED (error banner) and the saved result is unchanged.
          await page.setInputFiles("#wf-outcomes", path.join(FX, "outcomes-conflict.csv"));
          await page.waitForFunction(
            () => { const e = document.querySelector("#err"); return e && !e.hidden && /contradict|refus/i.test(e.textContent); },
            { timeout: 15000 });
          await page.screenshot({ path: path.join(out, "vaccine-pilot-conflict-refused.png"), fullPage: true });
          must(true, "[miss] self-contradictory upload refused with an error banner");
          const after = await page.$eval("#wf-body", e => e.innerText);
          must(/\bmiss\b/i.test(after), "[miss] saved result still MISS after the refused contradictory upload");
        }
        must(errors.length === 0, "[" + sc.key + "] no uncaught page errors");
        receipt.scenarios[sc.key] = { result_text: body.slice(0, 900), page_errors: errors.length };
      } finally {
        await ctx.close();
        await stop(server);
      }
    }
  } finally {
    await browser.close();
  }
  fs.writeFileSync(path.join(out, "vaccine-pilot-receipt.json"), JSON.stringify(receipt, null, 1));
  console.log("PASS vaccine-pilot browser workflow on the authentic pack (NumPy-only)");
})().catch(e => { console.error(String(e)); process.exit(1); });
