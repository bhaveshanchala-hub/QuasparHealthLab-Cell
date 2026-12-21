// The laboratory's side of the practice rehearsal, as an outside operator does it from
// docs/lab-rehearsal-quickstart.md (needs Node and Playwright; run by .github/workflows/lab-quickstart.yml on
// Windows, macOS and Linux).
//
//   node tests/browser_lab_quickstart.cjs LAB_PYTHON LAB_FOLDER OUTDIR
//
// LAB_FOLDER is the laboratory's own install (a clean download of the commit, its own .venv, no frozen bundle, no
// cases). The laboratory's server is started with the quickstart's own command, `python src/workspace.py serve
// --site lab`, from that folder, and is stopped and started again twice, as an operator closing the app would.
// Every practice input comes from the laboratory's page. Only the files the page says to send leave the
// laboratory's side.
//
// The coordinator's side is tests/replay_coordinator.py: the real coordinator install code, but with no frozen
// bundle, so it cannot verify eligibility (that import is not exercised here) and its lock is REPLAYED (the
// SYNTHETIC example's fixed-seed picks, never model inference). The real-model coordinator is exercised by
// tests/browser_two_site_rehearsal.cjs where the bundle exists. Writes OUTDIR/lab-quickstart.json.
const { chromium } = require("playwright");
const { spawn, execFileSync } = require("child_process");
const fs = require("fs");
const path = require("path");
const [PY, LAB, OUT] = process.argv.slice(2).map(p => path.resolve(p));
const HERE = path.resolve(__dirname, "..");
const URL = "http://127.0.0.1:8765";
const log = { steps: [], sent: [], platform: process.platform };
const ok = (k, v) => { log[k] = v; console.log((v === false ? "FAIL " : "ok   ") + k + (v === true || v === false ? "" : ": " + JSON.stringify(v))); if (v === false) throw new Error("FAILED: " + k); };
const D = { downloads: path.join(OUT, "lab-downloads"), own: path.join(OUT, "lab-own-files"), coordinator: path.join(OUT, "coordinator") };
for (const d of Object.values(D)) fs.mkdirSync(d, { recursive: true });

let server;
function start() {
  server = spawn(PY, ["src/workspace.py", "serve", "--site", "lab"], { cwd: LAB, stdio: ["ignore", "pipe", "pipe"] });
  const logf = fs.createWriteStream(path.join(OUT, "lab-server.log"), { flags: "a" });
  server.stdout.pipe(logf); server.stderr.pipe(logf);
  return new Promise((resolve, reject) => {
    const t0 = Date.now();
    const poll = async () => {
      try { const r = await fetch(URL + "/api/cases"); if (r.ok) return resolve(); } catch (e) {}
      if (Date.now() - t0 > 240000) return reject(new Error("the laboratory's server did not start"));
      setTimeout(poll, 500);
    };
    poll();
  });
}
function stop() { return new Promise(r => { if (!server || server.exitCode !== null) return r(); server.once("exit", () => r()); server.kill(); }); }
let restarting = false;          // the app is deliberately stopped: a refused connection then is expected
async function restart(page, why) {
  restarting = true;
  await stop(); await start();
  await page.reload(); await page.waitForSelector("#case:not([hidden]), #welcome:not([hidden])");
  restarting = false;
  log.steps.push("closed and reopened the app " + why);
}
const coordinator = (...args) => execFileSync(PY, ["-I", path.join(HERE, "tests", "replay_coordinator.py"), D.coordinator, ...args], { maxBuffer: 1 << 28 }).toString().trim();
async function waitText(page, sel, needle, timeout = 120000) {
  await page.waitForFunction(([s, n]) => { const e = document.querySelector(s); return e && !e.closest("[hidden]") && e.textContent.includes(n); }, [sel, needle], { timeout });
}
const nextText = async page => (await page.locator("#next b").first().textContent()).trim();
async function download(page, selector, folder) {
  const [dl] = await Promise.all([page.waitForEvent("download"), page.click(selector)]);
  const file = path.join(folder, dl.suggestedFilename());
  await dl.saveAs(file);
  return file;
}
function walk(d) { return fs.existsSync(d) ? fs.readdirSync(d, { withFileTypes: true }).flatMap(e => e.isDirectory() ? walk(path.join(d, e.name)) : [path.join(d, e.name)]) : []; }

(async () => {
  ok("laboratory install has no frozen bundle", !fs.existsSync(path.join(LAB, ".data-cache", "cell-pick-1", "bundle", "manifest.json")));
  ok("laboratory install has no cases yet", !fs.existsSync(path.join(LAB, ".data-cache", "workspace", "cases")));
  await start();
  const browser = await chromium.launch();
  const ctx = await browser.newContext({ viewport: { width: 1280, height: 900 }, acceptDownloads: true });
  const L = await ctx.newPage();
  const errors = [];
  L.on("pageerror", e => errors.push(String(e)));
  L.on("console", m => {
    if (m.type() !== "error" || /status of (403|409)/.test(m.text())) return;
    if (restarting && /ERR_CONNECTION_REFUSED/.test(m.text())) { log.steps.push("ignored while stopped: " + m.text()); return; }
    errors.push(m.text());
  });
  L.on("dialog", d => d.accept());
  try {
    await L.goto(URL + "/cases");
    await waitText(L, "#site-tag", "Laboratory install");
    // The first click.
    await L.click("#go-create");
    await L.fill("#new-title", "Practice rehearsal (invented)");
    await L.check("#new-syn");
    await L.click("#new-go");
    await waitText(L, "#syn", "SYNTHETIC PRACTICE");
    // The case identifier stays in the page: it is never written into the address.
    const caseId = await L.evaluate(() => current);
    ok("case created", caseId);
    const pack = await download(L, "#tmpl", D.downloads);
    const names = JSON.parse(execFileSync(PY, ["-I", "-c", "import sys,json,zipfile,os;z=zipfile.ZipFile(sys.argv[1]);[open(os.path.join(sys.argv[2],n.split('/',1)[1]),'wb').write(z.read(n)) for n in z.namelist()];print(json.dumps([n.split('/',1)[1] for n in z.namelist()]))", pack, D.own], { maxBuffer: 1 << 28 }).toString());
    ok("practice files from the lab's page", path.basename(pack) + ": " + names.join(", "));
    ok("practice files hold no outcomes", !names.includes("tumour_response.csv"));
    await L.setInputFiles("#u-models", path.join(D.own, "models.csv")); await waitText(L, "#f-models-info", "saved");
    await L.setInputFiles("#u-panel", path.join(D.own, "panel.csv")); await waitText(L, "#f-panel-info", "saved");
    await L.setInputFiles("#u-header", path.join(D.own, "profile_header.txt")); await waitText(L, "#f-header-info", "gene columns");
    await L.click("#check");
    await waitText(L, "#next", "Send handoff to coordinator");
    const chk = await L.locator("#p-check").textContent();
    ok("check without the bundle says what remains for the coordinator", chk.includes("Could not verify") && chk.includes("Still to verify by the Helios coordinator"));
    ok("next action", await nextText(L));
    const handoff = await download(L, "#next-send", D.downloads);
    log.sent.push(path.basename(handoff));
    await waitText(L, "#next", "Wait for the coordinator's verification report");

    await restart(L, "after sending the handoff");
    await L.click("text=Practice rehearsal (invented)");
    ok("after reopening, the case is where it was", (await nextText(L)).includes("Wait for the coordinator's verification report"));

    const lock = coordinator("handoff", handoff, D.downloads);
    ok("replayed coordinator returned a lock file (REPLAYED, not model output)", path.basename(lock));
    await L.setInputFiles("#u-import-case", lock);
    await waitText(L, "#next", "Acknowledge this lock");
    ok("picks are not on the lab's computer", (await L.locator("#lock-body").textContent()).includes("The picks are not on this computer"));
    const plate = await download(L, `a[href*="plate-map.csv"]`, D.downloads);
    const rows = fs.readFileSync(plate, "utf8").trim().split(/\r?\n/);
    ok("plate map rows", rows.length - 1);
    ok("plate map columns", rows[0]);

    await L.click("#next-act");
    await L.fill("#ts-ref", "SYNTHETIC practice: no real third-party timestamp");
    await L.click("#do-receipt");
    await waitText(L, "#next", "Send acknowledgement to coordinator");
    const ack = await download(L, "#next-send", D.downloads);
    log.sent.push(path.basename(ack));
    coordinator("ack", ack);
    await waitText(L, "#next", "download the invented outcomes");
    ok("next action after acknowledging", await nextText(L));
    await L.click("#next-act");
    const outcomes = await download(L, "#practice-outcomes", D.downloads);
    ok("invented outcomes from the lab's page", path.basename(outcomes));
    await L.setInputFiles("#u-release", outcomes);
    await waitText(L, "#next", "Send released outcomes to coordinator");
    const release = await download(L, "#next-send", D.downloads);
    log.sent.push(path.basename(release));

    const methods = ["drug_and_dose", "constant_profile", "wrong_donor", "pick_rank", "RNA-guided picks"];
    const labFiles = walk(path.join(LAB, ".data-cache", "workspace")).concat(walk(D.downloads));
    const hits = [];
    for (const f of labFiles) {
      const members = f.endsWith(".zip") ? JSON.parse(execFileSync(PY, ["-I", "-c", "import sys,json,zipfile;z=zipfile.ZipFile(sys.argv[1]);print(json.dumps({n: z.read(n).decode('utf-8','replace') for n in z.namelist()}))", f], { maxBuffer: 1 << 28 }).toString()) : { [path.basename(f)]: fs.readFileSync(f, "utf8") };
      for (const [n, body] of Object.entries(members)) {
        if (/predictions\.csv$/.test(n)) hits.push(f + " holds " + n);
        for (const w of methods) if (body.includes(w)) hits.push(f + ": " + w);
      }
    }
    ok("pre-result laboratory files inspected", labFiles.length);
    log.pre_result_hits = hits;
    ok("no picks or method names on the laboratory's side before the result", hits.length === 0);

    const result = coordinator("release", release, D.downloads);
    await L.setInputFiles("#u-import-case", result);
    await waitText(L, "#next", "Read the result");
    ok("result banner is SYNTHETIC", (await L.locator("#p-result").textContent()).includes("SYNTHETIC PRACTICE"));
    ok("verdict on invented outcomes", (await L.locator(".verdict b").textContent()).trim());
    await restart(L, "after the result");
    await L.click("text=Practice rehearsal (invented)");
    ok("after reopening, the result is still there", (await nextText(L)).includes("Read the result"));
    log.sent_names = log.sent;
    ok("every file sent is labelled SYNTHETIC", log.sent.every(n => n.startsWith("SYNTHETIC-")));
    log.page_errors = errors;
    ok("no page errors", errors.length === 0);
    log.result = "PASS";
  } catch (e) {
    log.result = "FAIL: " + e.message;
    log.errors = errors;
    try { await L.screenshot({ path: path.join(OUT, "failure.png"), fullPage: true }); } catch (x) {}
    process.exitCode = 1;
  } finally {
    fs.writeFileSync(path.join(OUT, "lab-quickstart.json"), JSON.stringify(log, null, 1));
    await browser.close();
    await stop();
  }
})();
