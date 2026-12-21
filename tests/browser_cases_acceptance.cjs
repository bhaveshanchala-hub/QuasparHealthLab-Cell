// Optional browser acceptance for /cases (needs Node and Playwright; not part of CI).
//   python src/workspace.py serve                       (empty work folder)
//   node tests/browser_cases_acceptance.cjs http://127.0.0.1:8765 example OUTDIR   then restart the server
//   node tests/browser_cases_acceptance.cjs http://127.0.0.1:8765 reopen OUTDIR    then restart again
//   node tests/browser_cases_acceptance.cjs http://127.0.0.1:8765 incomplete-after-restart OUTDIR
//   node tests/browser_cases_acceptance.cjs http://127.0.0.1:8765 realpath OUTDIR FIXTURES   (needs the frozen bundle;
//     FIXTURES = models.csv, panel.csv, profile_header.txt, profiles.csv, tumour_response.csv, all SYNTHETIC)
const { chromium } = require("playwright");
const fs = require("fs");
const [BASE, PHASE, OUT, FX] = process.argv.slice(2);
const log = {};
const ok = (k, v) => { log[k] = v; if (v === false) throw new Error("FAILED: " + k); };

async function text(page, sel) { return (await page.locator(sel).innerText()).trim(); }
async function waitText(page, sel, needle, timeout = 120000) {
  await page.waitForFunction(([s, n]) => { const e = document.querySelector(s); return e && !e.closest("[hidden]") && e.textContent.includes(n); }, [sel, needle], { timeout });
}
async function post(page, path) {
  return page.evaluate(async p => { const r = await fetch(p, { method: "POST", headers: { "X-QHL-Workspace": "1", "X-QHL-Role": "coordinator" }, body: "{}" }); return [r.status, (await r.json()).error || ""]; }, path);
}
async function shot(page, name) { await page.screenshot({ path: `${OUT}/${name}.png`, fullPage: true }); }

(async () => {
  const browser = await chromium.launch();
  const ctx = await browser.newContext({ viewport: { width: 1280, height: 900 }, acceptDownloads: true });
  const page = await ctx.newPage();
  const errors = [];
  page.on("pageerror", e => errors.push(String(e)));
  page.on("console", m => { if (m.type() === "error") errors.push(m.text()); });
  page.on("dialog", d => d.accept());
  try {
    if (PHASE === "example") {
      await page.goto(BASE + "/cases");
      await page.waitForSelector("#welcome:not([hidden])");
      ok("first launch shows Try an example", await page.locator("#go-example").isVisible());
      ok("first launch shows Create a case", await page.locator("#go-create").isVisible());
      ok("sidebar titled Cases", (await text(page, "aside h2")) === "Cases");
      await shot(page, "01-first-launch");
      await page.click("#go-example");
      await waitText(page, "#syn", "SYNTHETIC EXAMPLE");
      // No case is named in the address, so the identifier is read from the page itself.
      const id = await page.evaluate(() => current);
      ok("example case id", id);
      ok("the address names no case", !(await page.evaluate(() => location.href)).includes(id));
      fs.writeFileSync(`${OUT}/example-id.txt`, id);
      await page.click("#check");
      await waitText(page, "#check-head", "Could not verify");
      ok("check names bundle as unverifiable", (await text(page, "#issues")).includes("Compound coverage could not be verified"));
      await shot(page, "02-example-check");
      await waitText(page, "#next", "replayed");
      await page.click("#switch-role");
      await waitText(page, "#role-note", "Helios coordinator");
      await page.click("#do-lock");
      await waitText(page, "#lock-body", "Locked");
      ok("coordinator sees picks", await page.locator("#lock-body table").first().isVisible());
      ok("lock says replayed", (await text(page, "#lock-body")).includes("not made by the frozen model"));
      const relock = await post(page, `/api/cases/${id}/lock`);
      ok("second lock refused (409)", relock[0] === 409 && relock[1].includes("already locked"));
      await shot(page, "03-example-locked-coordinator");
      await page.selectOption("#role", "reader");
      await waitText(page, "#lock-body", "Picks hidden for your role");
      ok("plate reader: picks hidden", !(await page.locator("#lock-body").innerText()).includes("RNA-guided picks"));
      await page.click("#switch-role");     // next actor: laboratory lead
      await waitText(page, "#role-note", "Laboratory lead");
      ok("lab: picks hidden before result", (await text(page, "#lock-body")).includes("Picks hidden"));
      await shot(page, "04-example-lab-blinded");
      await page.click("#do-receipt");
      await waitText(page, "#receipt-body", "Acknowledged");
      await page.click("#do-release");
      await waitText(page, "#release-body", "Released");
      await page.click("#switch-role");     // coordinator scores
      await waitText(page, "#role-note", "Helios coordinator");
      await page.click("#do-score");
      await waitText(page, "#result-body", "Registered verdict");
      log.verdict_title = (await page.locator("#result-body .verdict b").innerText()).trim();
      const rescore = await post(page, `/api/cases/${id}/score`);
      ok("second score refused (409)", rescore[0] === 409 && rescore[1].includes("already been scored"));
      ok("result labelled synthetic", (await text(page, "#result-body")).includes("SYNTHETIC"));
      ok("provenance table shows replayed", (await text(page, "#prov")).includes("replayed"));
      await shot(page, "05-example-result");
      await page.selectOption("#role", "lab");
      await waitText(page, "#role-note", "Laboratory lead");
      const [dl] = await Promise.all([page.waitForEvent("download"), page.click("#export")]);
      log.export_name = dl.suggestedFilename();
      await dl.saveAs(`${OUT}/${dl.suggestedFilename()}`);
      ok("export labelled synthetic", log.export_name.startsWith("SYNTHETIC-"));
    } else if (PHASE === "reopen") {
      const id = fs.readFileSync(`${OUT}/example-id.txt`, "utf8").trim();
      await page.goto(BASE + "/cases");
      await page.waitForSelector("#caselist button");
      const side = await text(page, "#caselist");
      ok("sidebar lists example as Scored", side.includes("SYNTHETIC example") && side.includes("Scored"));
      log.sidebar = side;
      await page.click("#caselist button");
      await waitText(page, "#result-body", "Registered verdict");
      ok("reopened same case", (await page.evaluate(() => current)) === id);
      log.reopened_verdict_title = (await page.locator("#result-body .verdict b").innerText()).trim();
      await shot(page, "06-reopened-after-restart");
      // a separate case with incomplete metadata
      await page.click("#side-create");
      await page.fill("#new-title", "Incomplete screen (acceptance test)");
      await page.fill("#new-desc", "Planned: 2 models, panel not written yet");
      await page.click("#new-go");
      await page.waitForSelector("#case:not([hidden])");
      const models = "model_code,donor_group_code,model_type,oncotree_lineage,site_band,donor_treatment_band,passage_band,overlaps_training_donors,profile_planned\n" +
        "M2001,D901,organoid,Bowel,primary,treatment_naive,<=5,no,yes\nM2002,D902,organoid,Bowel,metastasis,pretreated,6-15,no,\n";
      await page.fill("#f-models", models);
      await page.click("#check");
      await waitText(page, "#check-head", "Not eligible");
      const issues = await text(page, "#issues");
      log.incomplete_issues = issues;
      ok("blocker names panel.csv", issues.includes("panel.csv has not been added"));
      ok("blocker names profile_header.txt", issues.includes("profile_header.txt has not been added"));
      ok("blocker names models.csv → profile_planned", issues.includes("models.csv → profile_planned"));
      await shot(page, "07-incomplete-blockers");
      const id2 = await page.evaluate(() => current);
      fs.writeFileSync(`${OUT}/incomplete-id.txt`, id2);
      await page.reload();
      // A reload lands on the case list, because the address names no case. The case is reopened from there.
      await page.click(`[data-case="${id2}"]`);
      await waitText(page, "#check-head", "Not eligible");
      ok("entered models.csv preserved after reload", (await page.inputValue("#f-models")) === models);
      ok("title preserved", (await page.inputValue("#c-title-in")) === "Incomplete screen (acceptance test)");
      ok("description preserved", (await page.inputValue("#c-desc")) === "Planned: 2 models, panel not written yet");
    } else if (PHASE === "incomplete-after-restart") {
      const id2 = fs.readFileSync(`${OUT}/incomplete-id.txt`, "utf8").trim();
      await page.goto(BASE + "/cases");
      await page.click(`[data-case="${id2}"]`);
      await waitText(page, "#check-head", "Not eligible");
      ok("incomplete case: work preserved across restart", (await page.inputValue("#f-models")).includes("M2002,D902"));
      ok("incomplete case: next action after restart", (await text(page, "#next")).includes("Fix the blocking issues"));
    } else if (PHASE === "realpath") {
      await page.goto(BASE + "/cases");
      await page.waitForSelector("#side-create");
      await page.click("#side-create");
      await page.fill("#new-title", "Practice: real frozen model on invented inputs");
      await page.check("#new-syn");
      await page.click("#new-go");
      await waitText(page, "#syn", "SYNTHETIC PRACTICE CASE");
      await page.setInputFiles("#u-models", `${FX}/models.csv`);
      await waitText(page, "#f-models-info", "saved");
      await page.setInputFiles("#u-panel", `${FX}/panel.csv`);
      await waitText(page, "#f-panel-info", "saved");
      await page.setInputFiles("#u-header", `${FX}/profile_header.txt`);
      await waitText(page, "#f-header-info", "gene columns");
      log.header_info = await text(page, "#f-header-info");
      await page.click("#check");
      await waitText(page, "#check-head", "Eligible");
      log.real_check = await text(page, "#check-head");
      await shot(page, "08-real-bundle-eligible");
      await page.click("#switch-role");
      await waitText(page, "#role-note", "Helios coordinator");
      await page.setInputFiles("#u-profiles", `${FX}/profiles.csv`);
      await waitText(page, "#lock-body", "profiles.csv added");
      const t0 = Date.now();
      await page.click("#do-lock");
      await waitText(page, "#lock-body", "Locked", 600000);
      log.real_lock_seconds = (Date.now() - t0) / 1000;
      log.real_lock = (await text(page, "#lock-body .okbox"));
      ok("real lock names frozen model", log.real_lock.includes("qhl-cell-pick-model/1"));
      log.real_picks_heading = await page.locator("#lock-body h3").first().innerText();
      await shot(page, "09-real-bundle-locked");
      await page.click("#switch-role");
      await waitText(page, "#role-note", "Laboratory lead");
      await page.click("#do-receipt");
      await waitText(page, "#receipt-body", "Acknowledged");
      await page.setInputFiles("#u-release", `${FX}/tumour_response.csv`);
      await waitText(page, "#release-body", "Released");
      await page.click("#switch-role");
      await waitText(page, "#role-note", "Helios coordinator");
      await page.click("#do-score");
      await waitText(page, "#result-body", "Registered verdict");
      log.real_verdict = await page.locator("#result-body .mono").first().innerText();
      log.real_primary = await page.locator("#result-body td.mono").first().innerText();
      await shot(page, "10-real-bundle-result");
      const [dl] = await Promise.all([page.waitForEvent("download"), page.click("#export")]);
      log.real_export_name = dl.suggestedFilename();
      await dl.saveAs(`${OUT}/${dl.suggestedFilename()}`);
    }
    const expected = errors.filter(e => e.includes("status of 409"));
    log.expected_409_refusals_logged_by_browser = expected.length;
    const unexpected = errors.filter(e => !e.includes("status of 409"));
    ok("no unexpected page errors", unexpected.length === 0 || (log.errors = unexpected, false));
    ok("409s only from the deliberate repeat clicks", expected.length === (PHASE === "example" ? 2 : 0));
    log.result = "PASS";
  } catch (e) {
    log.result = "FAIL: " + e.message; log.errors = errors;
    await shot(page, `fail-${PHASE}`).catch(() => {});
  }
  console.log(JSON.stringify(log, null, 1));
  await browser.close();
  process.exit(log.result === "PASS" ? 0 : 1);
})();
