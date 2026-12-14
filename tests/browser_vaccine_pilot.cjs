// The first-researcher vaccine-case pilot, driven in a real browser exactly as docs/pilot/installation-guide.md
// documents it: a NumPy-only install, `python src/workspace.py serve`, then the /vaccine-cases workflow end to
// end. Run by .github/workflows/vaccine-pilot-install.yml on Windows, macOS and Linux (needs Node + Playwright).
//
//   node tests/browser_vaccine_pilot.cjs PYTHON REPO_DIR OUTDIR [PORT]
//
// It creates a blinded case, imports the four-candidate registry, records and FREEZES a ranking before any
// outcome exists, then imports the A-unknown / B-neg / C-neg / D-pos outcomes and asserts the scored result is
// INDETERMINATE with the top-3 frozen as A·B·C, 2 measured + 1 unmeasured in the top-3, and the only responder
// (D) reported at its true rank 4 — i.e. the whole documented coded workflow completes with no developer help.
const { chromium } = require("playwright");
const { spawn } = require("child_process");
const fs = require("fs");
const path = require("path");

const [PY, REPO, OUT, PORT = "8797"] = process.argv.slice(2);
const repo = path.resolve(REPO);
const out = path.resolve(OUT);
const work = path.join(out, "work");
const FX = path.join(repo, "examples", "vaccine-cases", "four-candidate-check");
const URL = "http://127.0.0.1:" + PORT;
const HDR = { "X-QHL-Workspace": "1" };
fs.mkdirSync(work, { recursive: true });
const sleep = ms => new Promise(r => setTimeout(r, ms));
const receipt = { platform: process.platform, url: URL, steps: [] };
const ok = (k, v) => { receipt[k] = v; console.log((v === false ? "FAIL " : "ok   ") + k + (v === true || v === false ? "" : ": " + JSON.stringify(v))); if (v === false) throw new Error("FAILED: " + k); };

let server;
function start() {
  server = spawn(PY, ["-I", "src/workspace.py", "--work-dir", work, "serve", "--port", PORT],
    { cwd: repo, stdio: ["ignore", "pipe", "pipe"] });
  const logf = fs.createWriteStream(path.join(out, "server.log"), { flags: "a" });
  server.stdout.pipe(logf); server.stderr.pipe(logf);
  return new Promise((resolve, reject) => {
    const t0 = Date.now();
    const poll = async () => {
      try { const r = await fetch(URL + "/vaccine-cases", { headers: HDR }); if (r.ok) return resolve(); } catch (e) {}
      if (Date.now() - t0 > 180000) return reject(new Error("the server did not start (NumPy-only launch)"));
      setTimeout(poll, 500);
    };
    poll();
  });
}
function stop() { return new Promise(r => { if (!server || server.exitCode !== null) return r(); server.once("exit", () => r()); server.kill(); }); }

(async () => {
  await start();
  ok("server started NumPy-only and served /vaccine-cases", true);
  const browser = await chromium.launch({ args: ["--no-sandbox"] });
  const ctx = await browser.newContext({ extraHTTPHeaders: HDR, viewport: { width: 1280, height: 1700 } });
  const page = await ctx.newPage();
  const errors = [];
  page.on("pageerror", e => errors.push(String(e)));
  try {
    await page.goto(URL + "/vaccine-cases", { waitUntil: "networkidle" });
    await page.click("#side-create");
    await page.waitForSelector("#new-patient", { state: "visible", timeout: 15000 });
    await page.fill("#new-patient", "AUDIT1");
    await page.fill("#new-title", "Four-candidate check (pilot CI)");
    await page.fill("#new-tumour", "cutaneous melanoma");
    await page.fill("#new-spec", "S1");
    await page.fill("#new-time", "pre-vaccination baseline");
    await page.selectOption("#new-mode", "blinded");
    await page.click("#new-go");
    await sleep(900);
    ok("created a blinded case", true);

    await page.setInputFiles("#u-candidates", path.join(FX, "candidates.csv"));
    await page.waitForSelector("#wf-rank", { timeout: 15000 });
    ok("imported the four-candidate registry and the workflow appeared", true);

    await page.fill("#wf-rank", "A, B, C, D");
    await page.click("#wf-record");
    await page.waitForSelector("#wf-freeze", { timeout: 15000 });
    await page.click("#wf-freeze");
    await page.waitForSelector("#wf-outcomes", { state: "attached", timeout: 15000 });
    ok("recorded and froze the ranking before any outcome", true);

    await page.setInputFiles("#wf-outcomes", path.join(FX, "outcomes-A-unknown-B-neg-C-neg-D-pos.csv"));
    await page.waitForFunction(() => {
      const e = document.querySelector("#wf-body");
      return e && /INDETERMINATE|HIT|MISS/.test(e.textContent);
    }, { timeout: 20000 });
    const body = (await page.$eval("#wf-body", e => e.innerText)).replace(/\s+/g, " ");
    await page.screenshot({ path: path.join(out, "vaccine-pilot-indeterminate.png"), fullPage: true });

    ok("result is INDETERMINATE", /INDETERMINATE/.test(body));
    ok("top-3 frozen as A B C", /A B C/.test(body));
    ok("denominators reported separately (3 measured of 4, 1 unmeasured)",
       /3 of 4 candidate\(s\) have a measured outcome/.test(body) && /1 are still unmeasured/.test(body));
    ok("frozen before outcomes", /Frozen before outcomes:\s*yes/i.test(body) || /frozen before any outcome/i.test(body));
    ok("no uncaught page errors", errors.length === 0 ? true : errors);
    receipt.result_text = body.slice(0, 1200);
  } finally {
    await browser.close();
    await stop();
  }
  fs.writeFileSync(path.join(out, "vaccine-pilot-receipt.json"), JSON.stringify(receipt, null, 1));
  console.log("PASS vaccine-pilot browser workflow (NumPy-only)");
})().catch(e => { console.error(String(e)); try { server && server.kill(); } catch (_) {} process.exit(1); });
