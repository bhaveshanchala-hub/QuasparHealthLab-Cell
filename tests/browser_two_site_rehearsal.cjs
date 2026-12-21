// Two-operator rehearsal for /cases (needs Node and Playwright; not part of CI).
//
//   node tests/browser_two_site_rehearsal.cjs PYTHON OUTDIR [FIXTURES]
//
// Without FIXTURES (the way an outside laboratory works), the laboratory gets every practice input from its own page:
// "Download practice files" for the metadata and invented profiles, and, only after it acknowledges the lock,
// "Download invented outcomes for this practice case". QHL_LAB_ROOT and QHL_LAB_PYTHON run the laboratory's server
// from a separate checkout (for example a clean download of the commit under test, with no bundle and no cases).
//
// Starts two independent installs of the app: the laboratory's (no frozen bundle) and the Helios coordinator's
// (frozen bundle at its default path, or QHL_BUNDLE). Each has its own work folder under OUTDIR and its own browser
// context with its own download folder; they share no files. The only files that cross are the ones each page's
// next step says to send, copied from the sender's downloads to the receiver's inbox, plus the laboratory's own
// profiles.csv when its page says to send it. FIXTURES, if given, holds the laboratory's own invented (SYNTHETIC)
// files instead: models.csv, panel.csv, profile_header.txt, profiles.csv, tumour_response.csv.
//
// Both servers are restarted after the lock. Before scoring, every file in the laboratory's work folder and
// downloads is searched for the picks. A wrong-case import, a wrong-install import, a repeated import, a repeated
// release and a repeated score are tried and must leave both cases usable. Writes OUTDIR/rehearsal.json.
const { chromium } = require("playwright");
const { spawn } = require("child_process");
const fs = require("fs");
const path = require("path");
const [PY, OUT, FX] = process.argv.slice(2);
const ROOT = path.resolve(__dirname, "..");
const PORT = { lab: 8821, coordinator: 8822 };
const log = { steps: [], transfers: [] };
const ok = (k, v) => { log[k] = v; console.log((v === false ? "FAIL " : "ok   ") + k + (v === true || v === false ? "" : ": " + JSON.stringify(v))); if (v === false) throw new Error("FAILED: " + k); };
const dirs = {};
for (const side of ["lab", "coordinator"]) {
  dirs[side] = { work: path.join(OUT, side, "work"), downloads: path.join(OUT, side, "downloads"), inbox: path.join(OUT, side, "inbox") };
  for (const d of Object.values(dirs[side])) fs.mkdirSync(d, { recursive: true });
}
const own = path.join(OUT, "lab", "own-files");          // the laboratory's own files, outside the app
fs.mkdirSync(own, { recursive: true });
if (FX) for (const n of ["models.csv", "panel.csv", "profile_header.txt", "profiles.csv", "tumour_response.csv"]) fs.copyFileSync(path.join(FX, n), path.join(own, n));
const LAB_ROOT = process.env.QHL_LAB_ROOT ? path.resolve(process.env.QHL_LAB_ROOT) : ROOT;
const LAB_PY = process.env.QHL_LAB_PYTHON || PY;
log.inputs = FX ? "FIXTURES folder" : "the laboratory's own page (practice downloads)";
log.lab_root = LAB_ROOT;

const procs = {};
function start(side) {
  const args = ["-I", "src/workspace.py", "--work-dir", dirs[side].work, "serve", "--port", String(PORT[side])];
  if (side === "lab") args.push("--bundle", path.join(OUT, "lab", "no-bundle-here"));
  else if (process.env.QHL_BUNDLE) args.push("--bundle", process.env.QHL_BUNDLE);
  const p = spawn(side === "lab" ? LAB_PY : PY, args, { cwd: side === "lab" ? LAB_ROOT : ROOT, stdio: ["ignore", "pipe", "pipe"] });
  const logf = fs.createWriteStream(path.join(OUT, side, "server.log"), { flags: "a" });
  p.stdout.pipe(logf); p.stderr.pipe(logf);
  procs[side] = p;
  return new Promise((resolve, reject) => {
    const t0 = Date.now();
    const poll = async () => {
      try { const r = await fetch(`http://127.0.0.1:${PORT[side]}/api/cases`); if (r.ok) return resolve(); } catch (e) {}
      if (Date.now() - t0 > 180000) return reject(new Error(side + " server did not start"));
      setTimeout(poll, 500);
    };
    poll();
  });
}
function stop(side) { return new Promise(r => { const p = procs[side]; p.once("exit", () => r()); p.kill("SIGTERM"); }); }
let restarting = false;          // both servers deliberately stopped: a refused connection then is expected
async function restartBoth(pages, tag, caseId) {
  restarting = true;
  await Promise.all([stop("lab"), stop("coordinator")]);
  await Promise.all([start("lab"), start("coordinator")]);
  // A reload lands on the case list, because no case is named in the address. Each side reopens its case
  // from the list, the way an operator who has just started the app again does.
  for (const side of ["lab", "coordinator"]) {
    await pages[side].reload();
    await pages[side].click(`[data-case="${caseId}"]`);
    await pages[side].waitForSelector("#case:not([hidden])");
  }
  restarting = false;
  log.steps.push("restarted both servers " + tag);
}

async function waitText(page, sel, needle, timeout = 180000) {
  await page.waitForFunction(([s, n]) => { const e = document.querySelector(s); return e && !e.closest("[hidden]") && e.textContent.includes(n); }, [sel, needle], { timeout });
}
async function nextText(page) { return (await page.locator("#next b").first().textContent()).trim(); }
async function send(page, side, to) {
  // The operator clicks the one primary button of the next step and sends exactly that file.
  const [dl] = await Promise.all([page.waitForEvent("download"), page.click("#next-send")]);
  const name = dl.suggestedFilename();
  const file = path.join(dirs[side].downloads, name);
  await dl.saveAs(file);
  fs.copyFileSync(file, path.join(dirs[to].inbox, name));
  log.transfers.push({ from: side, to, file: name, bytes: fs.statSync(file).size });
  return path.join(dirs[to].inbox, name);
}
async function api(page, method, p, role, body) {
  return page.evaluate(async ([m, p, role, body]) => {
    const r = await fetch(p, { method: m, headers: { "X-QHL-Workspace": "1", "X-QHL-Role": role }, body: m === "GET" ? undefined : (body || "{}") });
    const t = await r.text(); let j = null; try { j = JSON.parse(t); } catch (e) {}
    return { status: r.status, error: j && j.error, notice: j && j.notice, json: j };
  }, [method, p, role, body]);
}
async function shot(page, name) { await page.screenshot({ path: path.join(OUT, name + ".png"), fullPage: true }); }
function walk(d) { return fs.readdirSync(d, { withFileTypes: true }).flatMap(e => e.isDirectory() ? walk(path.join(d, e.name)) : [path.join(d, e.name)]); }

(async () => {
  await Promise.all([start("lab"), start("coordinator")]);
  const browser = await chromium.launch();
  const pages = {}, errors = [];
  for (const side of ["lab", "coordinator"]) {
    const ctx = await browser.newContext({ viewport: { width: 1280, height: 900 }, acceptDownloads: true });
    const page = await ctx.newPage();
    page.on("pageerror", e => errors.push(side + ": " + String(e)));
    page.on("console", m => {
      if (m.type() !== "error" || /status of (403|409)/.test(m.text())) return;
      if (restarting && /ERR_CONNECTION_REFUSED/.test(m.text())) { log.steps.push("ignored while stopped: " + m.text()); return; }
      errors.push(side + ": " + m.text());
    });
    page.on("dialog", d => d.accept());
    await page.goto(`http://127.0.0.1:${PORT[side]}/cases`);
    await page.waitForSelector("#welcome:not([hidden])");
    pages[side] = page;
  }
  const L = pages.lab, C = pages.coordinator;
  try {
    // ---- laboratory: set up the install, create a practice case, describe and check it --------------------------
    await L.click("#site-lab");
    await waitText(L, "#site-tag", "Laboratory install");
    await L.click("#go-create");
    await L.fill("#new-title", "Two-site practice (invented)");
    await L.check("#new-syn");
    await L.click("#new-go");
    await waitText(L, "#syn", "SYNTHETIC PRACTICE");
    // The case identifier stays in the page: it is never written into the address.
    const caseId = await L.evaluate(() => current);
    ok("lab case id", caseId);
    ok("lab role choices are laboratory and plate reader only",
       JSON.stringify(await L.$$eval("#role option", os => os.map(o => o.value))) === '["lab","reader"]');
    if (!FX) {
      // The laboratory's practice inputs come from its own page, not from a developer's checkout.
      const [pk] = await Promise.all([L.waitForEvent("download"), L.click("#tmpl")]);
      const pack = path.join(dirs.lab.downloads, pk.suggestedFilename());
      await pk.saveAs(pack);
      const members = JSON.parse(require("child_process").execFileSync(PY, ["-I", "-c", "import sys,json,zipfile,os;z=zipfile.ZipFile(sys.argv[1]);out=sys.argv[2];names=z.namelist();[open(os.path.join(out,n.split('/',1)[1]),'wb').write(z.read(n)) for n in names];print(json.dumps(names))", pack, own], { maxBuffer: 1 << 28 }).toString());
      ok("practice files downloaded from the lab's page", pk.suggestedFilename() + ": " + members.map(n => n.split("/")[1]).join(", "));
      ok("practice files hold metadata and profiles, and no outcomes",
         ["models.csv", "panel.csv", "profile_header.txt", "profiles.csv"].every(n => fs.existsSync(path.join(own, n))) && !fs.existsSync(path.join(own, "tumour_response.csv")));
    }
    await L.setInputFiles("#u-models", path.join(own, "models.csv"));
    await waitText(L, "#f-models-info", "saved");
    await L.setInputFiles("#u-panel", path.join(own, "panel.csv"));
    await waitText(L, "#f-panel-info", "saved");
    await L.setInputFiles("#u-header", path.join(own, "profile_header.txt"));
    await waitText(L, "#f-header-info", "gene columns");
    await L.click("#check");
    await waitText(L, "#next", "Send handoff to coordinator");
    const chk = await L.locator("#p-check").textContent();
    ok("lab check: could not verify without the bundle", chk.includes("Could not verify"));
    ok("lab sees what it checked", chk.includes("Checked on this install"));
    ok("lab sees what the coordinator still verifies", chk.includes("Still to verify by the Helios coordinator"));
    ok("eligibility and study size shown as separate milestones",
       chk.includes("Technically eligible (a pilot)") && chk.includes("Useful study") && chk.includes("Planned confirmatory study"));
    ok("lab next action", await nextText(L));
    await shot(L, "01-lab-checked");
    const handoff = await send(L, "lab", "coordinator");
    await waitText(L, "#next", "Wait for the coordinator's verification report");
    ok("lab next action after sending", await nextText(L));

    // A second practice case on the laboratory's install, used only for the wrong-case imports below.
    await L.click("#side-create");
    await L.fill("#new-title", "Second practice case (invented)");
    await L.check("#new-syn");
    await L.click("#new-go");
    await waitText(L, "#c-title", "Second practice case");
    const otherId = await L.evaluate(() => current);
    await L.setInputFiles("#u-models", path.join(own, "models.csv")); await waitText(L, "#f-models-info", "saved");
    await L.setInputFiles("#u-panel", path.join(own, "panel.csv")); await waitText(L, "#f-panel-info", "saved");
    await L.setInputFiles("#u-header", path.join(own, "profile_header.txt")); await waitText(L, "#f-header-info", "gene columns");
    await L.click("#check");
    await waitText(L, "#next", "Send handoff to coordinator");
    const handoff2 = await send(L, "lab", "coordinator");
    const wrongInstall = await L.evaluate(async f => {
      const b = Uint8Array.from(atob(f), c => c.charCodeAt(0));
      const r = await fetch("/api/cases/import", { method: "POST", headers: { "X-QHL-Workspace": "1", "X-QHL-Role": "lab" }, body: b });
      return [r.status, (await r.json()).error];
    }, fs.readFileSync(handoff).toString("base64"));
    ok("wrong-install import (the lab's own handoff into the lab's install) refused",
       wrongInstall[0] === 409 && wrongInstall[1].includes("for the helios coordinator"));
    await L.click(`text=Two-site practice (invented)`);
    await waitText(L, "#c-title", "Two-site practice");

    // ---- coordinator: set up, import the handoff, verify with the frozen bundle -----------------------------------
    await C.click("#site-coordinator");
    await waitText(C, "#site-tag", "Helios coordinator install");
    ok("coordinator cannot create cases", await C.locator("#w-create").isHidden());
    await C.setInputFiles("#u-import-welcome", handoff);
    await waitText(C, "#next", "Verify eligibility with the frozen bundle");
    ok("coordinator case keeps the laboratory's case id", (await C.evaluate(() => current)) === caseId);
    ok("coordinator case is labelled synthetic", (await C.locator("#syn").textContent()).includes("SYNTHETIC PRACTICE"));
    ok("coordinator role choices are coordinator only",
       JSON.stringify(await C.$$eval("#role option", os => os.map(o => o.value))) === '["coordinator"]');
    ok("coordinator next action", await nextText(C));
    await C.click("#next-act");
    await waitText(C, "#next", "Send verification report to lab");
    ok("coordinator verification", (await C.locator("#check-head").textContent()).trim());
    await shot(C, "02-coordinator-verified");
    const verification = await send(C, "coordinator", "lab");
    await waitText(C, "#next", "Add profiles.csv from the lab");
    ok("coordinator next action after verification", await nextText(C));

    // ---- laboratory: import the verification, send profiles ---------------------------------------------------------
    await L.setInputFiles("#next-import", verification);
    await waitText(L, "#next", "Send profiles.csv to coordinator, then import the lock record");
    ok("lab next action after verification", await nextText(L));
    ok("lab shows the coordinator's verification", (await L.locator("#check-head").textContent()).includes("Verified by the Helios coordinator with the frozen model: Eligible"));
    await shot(L, "03-lab-verified");
    fs.copyFileSync(path.join(own, "profiles.csv"), path.join(dirs.coordinator.inbox, "profiles.csv"));
    log.transfers.push({ from: "lab", to: "coordinator", file: "profiles.csv", bytes: fs.statSync(path.join(own, "profiles.csv")).size, note: "the laboratory's own file, sent outside the app" });

    // ---- coordinator: profiles, lock with the frozen model, send the lock record -----------------------------------
    await C.setInputFiles("#u-profiles", path.join(dirs.coordinator.inbox, "profiles.csv"));
    await waitText(C, "#next", "Make and lock the picks");
    const t0 = Date.now();
    await C.click("#next-act");
    await waitText(C, "#next", "Send lock record to lab", 300000);
    ok("lock seconds", (Date.now() - t0) / 1000);
    ok("coordinator sees the picks", (await C.locator("#lock-body").textContent()).includes("RNA-guided picks"));
    ok("lock made by the frozen model", (await C.locator("#lock-body").textContent()).includes("frozen model qhl-cell-pick-model/1"));
    await shot(C, "04-coordinator-locked");
    const lockFile = await send(C, "coordinator", "lab");
    await waitText(C, "#next", "Import the lab's acknowledgement");

    // ---- coordinator: the second handoff (for wrong-case tests) ---------------------------------------------------
    await C.setInputFiles("#u-import-any", handoff2);
    await waitText(C, "#c-title", "Second practice case");

    // ---- laboratory: import the lock record; wrong-case import first -------------------------------------------------
    await L.click(`text=Second practice case (invented)`);
    await waitText(L, "#c-title", "Second practice case");
    await L.setInputFiles("#u-import-case", lockFile);
    await waitText(L, "#err", "not for the case open here");
    ok("wrong-case import (lock into another case) refused", (await L.locator("#err").textContent()).trim());
    ok("other case unchanged after wrong-case import", (await nextText(L)).includes("Wait for the coordinator's verification report"));
    await L.click(`text=Two-site practice (invented)`);
    await waitText(L, "#c-title", "Two-site practice");
    await L.setInputFiles("#next-import", lockFile);
    await waitText(L, "#next", "Acknowledge this lock");
    ok("lab next action after the lock", await nextText(L));
    ok("lab: picks not on this computer", (await L.locator("#lock-body").textContent()).includes("The picks are not on this computer"));
    const dup = await L.evaluate(async ([id, f]) => {
      const b = Uint8Array.from(atob(f), c => c.charCodeAt(0));
      const r = await fetch(`/api/cases/${id}/import`, { method: "POST", headers: { "X-QHL-Workspace": "1", "X-QHL-Role": "lab" }, body: b });
      return [r.status, (await r.json()).notice];
    }, [caseId, fs.readFileSync(lockFile).toString("base64")]);
    ok("repeated lock import is harmless", dup[0] === 200 && dup[1].startsWith("Already imported"));
    // The plate map download, the lab's record download, and every role the lab could ask for.
    const [pm] = await Promise.all([L.waitForEvent("download"), L.click(`a[href*="plate-map.csv"]`)]);
    await pm.saveAs(path.join(dirs.lab.downloads, pm.suggestedFilename()));
    const [rec] = await Promise.all([L.waitForEvent("download"), L.click("#export")]);
    await rec.saveAs(path.join(dirs.lab.downloads, rec.suggestedFilename()));
    await L.selectOption("#role", "reader");
    await waitText(L, "#role-note", "Plate reader");
    const [rec2] = await Promise.all([L.waitForEvent("download"), L.click("#export")]);
    await rec2.saveAs(path.join(dirs.lab.downloads, "reader-" + rec2.suggestedFilename()));
    await L.selectOption("#role", "lab");
    await waitText(L, "#role-note", "Laboratory lead");
    const asCoord = await api(L, "GET", `/api/cases/${caseId}`, "coordinator");
    const exportCoord = await api(L, "GET", `/api/cases/${caseId}/export?role=coordinator`, "coordinator");
    ok("lab install refuses the coordinator role (view, export)", asCoord.status === 403 && exportCoord.status === 403);
    const lockAsCoord = await api(L, "POST", `/api/cases/${caseId}/lock`, "coordinator");
    ok("lab install refuses to lock", lockAsCoord.status === 403);
    const ackOnCoord = await api(C, "POST", `/api/cases/${caseId}/receipt`, "lab");
    ok("coordinator install refuses to acknowledge for the lab", ackOnCoord.status === 403);
    await shot(L, "05-lab-lock-imported");

    await restartBoth(pages, "after the lock", caseId);
    await C.click(`text=Two-site practice (invented)`);
    await waitText(C, "#c-title", "Two-site practice");
    ok("lab after restart", await nextText(L));
    ok("coordinator after restart", await nextText(C));
    ok("state preserved across restart", (await nextText(L)).includes("Acknowledge this lock") && (await nextText(C)).includes("Import the lab's acknowledgement"));

    // ---- laboratory: acknowledge, send the acknowledgement --------------------------------------------------------
    await L.click("#next-act");
    await L.fill("#ts-ref", "SYNTHETIC practice: no real third-party timestamp");
    await L.click("#do-receipt");
    await waitText(L, "#next", "Send acknowledgement to coordinator");
    const ack = await send(L, "lab", "coordinator");
    await waitText(L, "#next", "download the invented outcomes");
    ok("lab next action after acknowledging", await nextText(L));

    // ---- coordinator: import the acknowledgement; wrong-case first ----------------------------------------------
    await C.click(`text=Second practice case (invented)`);
    await waitText(C, "#c-title", "Second practice case");
    await C.setInputFiles("#u-import-case", ack);
    await waitText(C, "#err", "not for the case open here");
    ok("wrong-case import (acknowledgement into another case) refused", (await C.locator("#err").textContent()).trim());
    ok("other coordinator case unchanged", (await nextText(C)).includes("Verify eligibility"));
    await C.click(`text=Two-site practice (invented)`);
    await waitText(C, "#c-title", "Two-site practice");
    await C.setInputFiles("#next-import", ack);
    await waitText(C, "#next", "Import released outcomes");
    ok("coordinator next action after the acknowledgement", await nextText(C));

    // ---- laboratory: release the invented outcomes -----------------------------------------------------------------
    await L.click("#next-act");
    let outcomes = path.join(own, "tumour_response.csv");
    if (!FX) {
      const [oc] = await Promise.all([L.waitForEvent("download"), L.click("#practice-outcomes")]);
      outcomes = path.join(dirs.lab.downloads, oc.suggestedFilename());
      await oc.saveAs(outcomes);
      ok("invented outcomes downloaded from the lab's page after the acknowledgement", oc.suggestedFilename());
    }
    await L.setInputFiles("#u-release", outcomes);
    await waitText(L, "#next", "Send released outcomes to coordinator");
    const again = await L.evaluate(async ([id, f]) => {
      const r = await fetch(`/api/cases/${id}/release`, { method: "POST", headers: { "X-QHL-Workspace": "1", "X-QHL-Role": "lab" }, body: f });
      return [r.status, (await r.json()).error];
    }, [caseId, fs.readFileSync(outcomes, "utf8")]);
    ok("repeated release refused", again[0] === 409 && again[1].includes("already released"));
    ok("lab still usable after repeated release", (await nextText(L)).includes("Send released outcomes"));
    const releaseFile = await send(L, "lab", "coordinator");
    await waitText(L, "#next", "Send released outcomes to coordinator");

    // ---- inspect everything the laboratory holds before scoring -------------------------------------------------------
    // No file named predictions.csv anywhere on the laboratory's side (folders or inside zips), and no method name
    // in any file. (record.json cites the name "predictions.csv" beside its SHA-256: a fingerprint, not the picks.)
    const methods = ["drug_and_dose", "constant_profile", "wrong_donor", "pick_rank", "RNA-guided picks"];
    const labFiles = walk(path.join(OUT, "lab")).filter(f => !f.startsWith(own) && !f.endsWith("server.log"));
    const zipList = f => require("child_process").execFileSync(PY, ["-I", "-c", "import sys,json,zipfile;z=zipfile.ZipFile(sys.argv[1]);print(json.dumps({n: z.read(n).decode('utf-8','replace') for n in z.namelist()}))", f], { maxBuffer: 1 << 28 }).toString();
    const hits = [];
    for (const f of labFiles) {
      const members = f.endsWith(".zip") ? JSON.parse(zipList(f)) : { [path.basename(f)]: fs.readFileSync(f, "utf8") };
      for (const [name, body] of Object.entries(members)) {
        if (/predictions\.csv$/.test(name)) hits.push(path.relative(OUT, f) + " holds " + name);
        for (const w of methods) if (body.includes(w)) hits.push(path.relative(OUT, f) + (f.endsWith(".zip") ? "/" + name : "") + ": " + w);
      }
    }
    const viewJson = JSON.stringify((await api(L, "GET", `/api/cases/${caseId}`, "lab")).json) + JSON.stringify((await api(L, "GET", `/api/cases/${caseId}`, "reader")).json);
    for (const w of ["\"picks\"", "drug_and_dose", "constant_profile", "wrong_donor"]) if (viewJson.includes(w)) hits.push("lab page data: " + w);
    ok("pre-score laboratory files inspected (including zip members)", labFiles.length);
    log.pre_score_hits = hits;
    ok("pre-score laboratory files hold no picks, predictions file or method identities", hits.length === 0);
    log.pre_score_lab_files = labFiles.map(f => path.relative(OUT, f));
    const pmCsv = fs.readFileSync(path.join(dirs.lab.downloads, pm.suggestedFilename()), "utf8").trim().split("\n");
    ok("plate map header", pmCsv[0]);
    ok("plate map rows (models x 10)", pmCsv.length - 1);

    // ---- coordinator: import the release (retry too), score once, send the result -------------------------------
    await C.setInputFiles("#next-import", releaseFile);
    await waitText(C, "#next", "Score once");
    await C.setInputFiles("#u-import-case", releaseFile);
    await waitText(C, "#notice", "Already imported");
    ok("repeated release import is harmless", (await C.locator("#notice").textContent()).trim());
    await C.click("#next-act");
    await waitText(C, "#next", "Send result to lab");
    const rescore = await api(C, "POST", `/api/cases/${caseId}/score`, "coordinator");
    ok("repeated score refused", rescore.status === 409 && rescore.error.includes("already been scored"));
    ok("coordinator verdict", (await C.locator(".verdict b").textContent()).trim());
    await shot(C, "06-coordinator-scored");
    const resultFile = await send(C, "coordinator", "lab");
    await waitText(C, "#next", "Result sent to the laboratory");

    // ---- laboratory: import the result ---------------------------------------------------------------------------
    await L.setInputFiles("#u-import-case", resultFile);
    await waitText(L, "#next", "Read the result");
    ok("lab result banner is synthetic", (await L.locator("#p-result").textContent()).includes("SYNTHETIC PRACTICE"));
    ok("lab sees the picks after the result", (await L.locator("#lock-body").textContent()).includes("RNA-guided picks"));
    ok("lab verdict", (await L.locator(".verdict b").textContent()).trim());
    await L.setInputFiles("#u-import-case", resultFile);
    await waitText(L, "#notice", "Already imported");
    await shot(L, "07-lab-result");

    await restartBoth(pages, "after the result", caseId);
    ok("final lab state after restart", await nextText(L));
    ok("final coordinator state after restart", await nextText(C));
    ok("every transferred file name is labelled SYNTHETIC", log.transfers.filter(t => t.file.endsWith(".zip")).every(t => t.file.startsWith("SYNTHETIC-")));
    log.case_id = caseId; log.other_case_id = otherId; log.wrong_install = wrongInstall;
    log.page_errors = errors;
    ok("no page errors", errors.length === 0);
    log.result = "PASS";
  } catch (e) {
    log.result = "FAIL: " + e.message;
    log.errors = errors;
    for (const side of ["lab", "coordinator"]) { try { await shot(pages[side], "failure-" + side); } catch (x) {} }
    process.exitCode = 1;
  } finally {
    fs.writeFileSync(path.join(OUT, "rehearsal.json"), JSON.stringify(log, null, 1));
    await browser.close();
    await Promise.all([stop("lab"), stop("coordinator")]).catch(() => {});
  }
})();
