// The corrected four-person usability pilot, driven in a real browser exactly as the participant packet
// (docs/pilot/participant/) instructs: a NumPy-only install, `python src/workspace.py serve`, then the
// /vaccine-cases workflow with the two counterbalanced synthetic tasks in examples/vaccine-cases/pilot-tasks/.
//
//   node tests/browser_pilot_tasks.cjs PYTHON REPO_DIR OUTDIR [BASE_PORT]
//
// For each task it uses a FRESH work directory and server, creates a BLINDED practice case, imports the
// candidate table, records the ASSIGNED order (which differs from a sort by the invented binding column),
// freezes it before any outcome, then — only after the freeze — imports the coordinator-released observations
// and reads the verdict for the recorded ranking. The EXPECTED verdicts live only in this harness and the
// coordinator answer key, never in the participant materials. It then stops the server, restarts it on the
// SAME work directory, reopens the case and confirms the order, SHA-256 and verdict reproduce. Screenshots and
// a JSON receipt are written to OUTDIR; any uncaught page error fails the run.
const { chromium } = require("playwright");
const { spawn } = require("child_process");
const fs = require("fs");
const path = require("path");

const [PY, REPO, OUT, BASE_PORT = "8820"] = process.argv.slice(2);
const repo = path.resolve(REPO);
const out = path.resolve(OUT);
const FX = path.join(repo, "examples", "vaccine-cases", "pilot-tasks");
const HDR = { "X-QHL-Workspace": "1" };
fs.mkdirSync(out, { recursive: true });
const sleep = ms => new Promise(r => setTimeout(r, ms));
const receipt = { platform: process.platform, fixtures: FX, tasks: {} };
const must = (cond, label) => { if (!cond) throw new Error("FAILED: " + label); console.log("  ok   " + label); };

// The private answer key (A = HIT, B = INDETERMINATE) — verified here, never shown to participants.
const TASKS = [
  { key: "A", patient: "PILOTA", order: ["K7", "M2", "Q9", "V4"], verdict: /\bhit\b/i, firstRank: "2" },
  { key: "B", patient: "PILOTB", order: ["T6", "F3", "N8", "R5"], verdict: /indeterminate/i, firstRank: "4" },
];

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
const bodyText = (page) => page.$eval("#wf-body", e => e.innerText).then(t => t.replace(/\s+/g, " "));
const shaOf = (txt) => (txt.match(/[0-9a-f]{64}/i) || [""])[0];
const orderInSequence = (txt, ids) => new RegExp(ids.join("[\\s\\S]*?"), "i").test(txt);

async function assertRecordedRow(page, t) {
  const cells = await page.locator("#wf-body tbody tr").first().locator("td").allInnerTexts();
  const norm = s => s.trim().replace(/\s+/g, " ");
  must(cells.length === 6 && norm(cells[0]) === "your recorded ranking", "found the recorded order row");
  must(norm(cells[1]) === t.order.slice(0, 3).join(" "), "exact frozen top three");
  must(t.verdict.test(norm(cells[2])), "recorded verdict matches the key");
  must(norm(cells[3]) === (t.key === "A" ? "1" : "0"), "positives in the recorded first three");
  must(norm(cells[4]) === "2 / 1", "two measured and one unknown in the first three");
  must(norm(cells[5]) === t.firstRank, "first measured positive at the original rank");
}

async function freezeAssigned(page, URL, t) {
  await page.goto(URL + "/vaccine-cases?advanced=1", { waitUntil: "networkidle" });
  await page.click("#side-create");
  await page.waitForSelector("#new-patient", { state: "visible", timeout: 15000 });
  await page.fill("#new-patient", t.patient);
  await page.fill("#new-title", "Pilot task " + t.key);
  await page.fill("#new-spec", "S1");
  await page.selectOption("#new-mode", "blinded");          // the participant is told to choose Blinded evaluation
  await page.check("#new-syn");                              // and tick Practice with invented inputs
  await page.click("#new-go");
  await sleep(900);
  await page.setInputFiles("#u-candidates", path.join(FX, "task-" + t.key, "candidates.csv"));
  await page.waitForSelector("#wf-rank", { timeout: 15000 });
  await page.fill("#wf-rank", t.order.join(", "));
  await page.click("#wf-record");
  await page.waitForSelector("#wf-freeze", { timeout: 15000 });
  await page.click("#wf-freeze");
  await page.waitForSelector("#wf-outcomes", { state: "attached", timeout: 15000 });
}
async function importObservations(page, t) {
  await page.setInputFiles("#wf-outcomes", path.join(FX, "task-" + t.key, "observations.csv"));
  await page.waitForFunction(() => {
    const e = document.querySelector("#wf-body");
    return e && /indeterminate|hit|miss/i.test(e.textContent);
  }, { timeout: 20000 });
  return bodyText(page);
}

(async () => {
  let base = parseInt(BASE_PORT, 10);
  const browser = await chromium.launch({ args: ["--no-sandbox"] });
  try {
    for (let i = 0; i < TASKS.length; i++) {
      const t = TASKS[i];
      const work = path.join(out, "work-" + t.key);
      fs.mkdirSync(work, { recursive: true });
      const port = base + i;
      let { server, URL, ready } = startServer(work, port);
      await ready;
      console.log("[task " + t.key + "] server started NumPy-only and served /vaccine-cases");
      const ctx = await browser.newContext({ extraHTTPHeaders: HDR, viewport: { width: 1280, height: 1800 } });
      const page = await ctx.newPage();
      const errors = [];
      page.on("pageerror", e => errors.push(String(e)));
      try {
        await freezeAssigned(page, URL, t);
        const frozen = await bodyText(page);
        const sha = shaOf(frozen);
        must(sha.length === 64, "[" + t.key + "] frozen ranking shows a 64-char SHA-256");
        must(orderInSequence(frozen, t.order), "[" + t.key + "] saved order preserved as " + t.order.join(" "));
        const body = await importObservations(page, t);
        await page.screenshot({ path: path.join(out, "pilot-task-" + t.key + ".png"), fullPage: true });
        must(t.verdict.test(body), "[" + t.key + "] recorded-ranking verdict is " + (t.key === "A" ? "HIT" : "INDETERMINATE"));
        must(/Frozen before outcomes:\s*yes/i.test(body), "[" + t.key + "] frozen before outcomes = yes");
        await assertRecordedRow(page, t);
        must(errors.length === 0, "[" + t.key + "] no uncaught page errors");

        // Restart reproducibility: same work directory, reopen the case, confirm order + SHA + verdict reproduce.
        await ctx.close();
        await stop(server);
        ({ server, URL, ready } = startServer(work, port));
        await ready;
        const ctx2 = await browser.newContext({ extraHTTPHeaders: HDR, viewport: { width: 1280, height: 1800 } });
        const page2 = await ctx2.newPage();
        const errors2 = [];
        page2.on("pageerror", e => errors2.push(String(e)));
        const listed0 = await fetch(URL + "/api/vaccine-cases", { headers: HDR }).then(r => r.json());
        const caseId = (listed0.cases.find(c => c.patient === t.patient) || {}).case_id;  // practice mode prefixes SYNTHETIC-
        must(!!caseId, "[" + t.key + "] case persists on disk after restart");
        // The case is reopened from the list in the page. No address names a case: the identifier carries
        // the coded patient, and an address is kept in history, in bookmarks and in whatever restores a session.
        await page2.goto(URL + "/vaccine-cases?advanced=1", { waitUntil: "networkidle" });
        const entry = page2.locator('#caselist [data-case="' + caseId + '"]');
        await entry.waitFor({ state: "visible", timeout: 15000 });
        await entry.click();
        await page2.waitForFunction(() => {
          const e = document.querySelector("#wf-body");
          return e && /indeterminate|hit|miss/i.test(e.textContent);
        }, { timeout: 20000 });
        const after = await bodyText(page2);
        await page2.screenshot({ path: path.join(out, "pilot-task-" + t.key + "-restart.png"), fullPage: true });
        must(shaOf(after) === sha, "[" + t.key + "] SHA-256 reproduces after restart");
        must(orderInSequence(after, t.order), "[" + t.key + "] saved order reproduces after restart");
        must(t.verdict.test(after), "[" + t.key + "] verdict reproduces after restart");
        await assertRecordedRow(page2, t);
        must(errors2.length === 0, "[" + t.key + "] no page errors after restart");
        receipt.tasks[t.key] = { sha256: sha, result_text: body.slice(0, 700), reproduced: true, page_errors: errors.length + errors2.length };
        await ctx2.close();
      } finally {
        await stop(server);
      }
    }
  } finally {
    await browser.close();
  }
  fs.writeFileSync(path.join(out, "pilot-tasks-receipt.json"), JSON.stringify(receipt, null, 1));
  console.log("PASS pilot-tasks browser workflow (NumPy-only): task A = HIT, task B = INDETERMINATE, both reproduce after restart");
})().catch(e => { console.error(String(e)); process.exit(1); });
