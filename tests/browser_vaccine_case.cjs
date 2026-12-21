// Optional browser acceptance for /vaccine-cases (needs Node and Playwright; not part of CI).
// The normal researcher workflow from a clean install:
//   python src/workspace.py --work-dir WORKDIR serve            (empty work folder, keep WORKDIR stable)
//   node tests/browser_vaccine_case.cjs http://127.0.0.1:8765 walk   OUTDIR     then restart with the SAME --work-dir
//   node tests/browser_vaccine_case.cjs http://127.0.0.1:8765 reopen OUTDIR
// It opens a real published case, inspects a candidate's cells and citations, opens the synthetic demo,
// compares the two shortlists, freezes the picks, confirms a second lock is refused, exports the record, and
// checks that a mismatched specimen / another patient's result is refused (shown under "Refused records") and
// never silently creates a conclusion. No page error is tolerated.
const { chromium } = require("playwright");
const fs = require("fs");
const [BASE, PHASE, OUT] = process.argv.slice(2);
const log = {};
const ok = (k, v) => { log[k] = v; if (v === false) throw new Error("FAILED: " + k); };

async function text(page, sel) { return (await page.locator(sel).innerText()).trim(); }
async function waitText(page, sel, needle, timeout = 120000) {
  await page.waitForFunction(([s, n]) => { const e = document.querySelector(s); return e && !e.closest("[hidden]") && e.textContent.includes(n); }, [sel, needle], { timeout });
}
async function apiPost(page, path, body) {
  return page.evaluate(async ([p, b]) => { const r = await fetch(p, { method: "POST", headers: { "X-QHL-Workspace": "1" }, body: b || "{}" }); return [r.status, await r.json().catch(() => ({}))]; }, [path, body]);
}
async function shot(page, name) { await page.screenshot({ path: `${OUT}/${name}.png`, fullPage: true }); }

(async () => {
  const browser = await chromium.launch();
  const ctx = await browser.newContext({ viewport: { width: 1280, height: 1000 }, deviceScaleFactor: 2, acceptDownloads: true });
  const page = await ctx.newPage();
  const errors = [];
  page.on("pageerror", e => errors.push(String(e)));
  page.on("console", m => { if (m.type() === "error") errors.push(m.text()); });
  page.on("dialog", d => d.accept());
  try {
    if (PHASE === "walk") {
      // 1. clean install: welcome
      await page.goto(BASE + "/vaccine-cases?advanced=1");
      await page.waitForSelector("#welcome:not([hidden])");
      ok("welcome asks the product question", (await text(page, "#welcome h1")).toLowerCase().includes("best supported"));
      ok("published examples listed", (await page.locator("#publist button").count()) >= 1);
      await shot(page, "01-welcome");

      // 2. open a REAL published case; inspect a candidate's cells + citations; induced stays unknown
      await page.locator("#publist button", { hasText: "12T" }).first().click().catch(async () => { await page.locator("#publist button").first().click(); });
      await waitText(page, "#c-origin", "Real published");
      ok("matrix has four question columns", (await page.locator("#matrix-head th").count()) === 5);
      const mtext = await text(page, "#matrix-body");
      ok("published case: induced-after unknown", mtext.toLowerCase().includes("unknown"));
      ok("published case cites its source", (await text(page, "#meta-source")).length > 0 || mtext.toLowerCase().includes("source:"));
      ok("numerical shortlist withheld for a case without pretreatment inputs", (await text(page, "#shortlist-body")).toLowerCase().includes("not shown"));
      await shot(page, "02-published-12T");

      // 3. synthetic demo: the two shortlists, moved in/out
      await page.click("#side-demo");
      await waitText(page, "#syn", "SYNTHETIC");
      fs.writeFileSync(`${OUT}/demo-id.txt`, await page.evaluate(() => current));
      await waitText(page, "#shortlist-body", "Helios recognition top 3");
      const sl = await text(page, "#shortlist-body");
      ok("shortlist shows binding-only top 3", sl.includes("Binding-only top 3"));
      ok("shortlist reports a moved candidate", sl.includes("into top 3 under Helios") || sl.includes("out of top 3 under Helios"));
      ok("shortlist carries the calibration note", sl.toLowerCase().includes("ranking") && sl.toLowerCase().includes("not"));
      await shot(page, "03-demo-shortlist");

      // 3b. Case overview (Part 8): one coherent view; every figure labels denominator/source/model version.
      await page.waitForSelector("#p-overview .ovsteps li");
      ok("overview shows the full step strip", (await page.locator("#ov-steps li").count()) === 8);
      const ovFigs = await page.locator("#ov-figures .ovfig tr").allInnerTexts();
      ok("overview states the candidate denominator", ovFigs.some(t => /Candidates in this case/.test(t)));
      ok("overview labels the shortlist with a model version", ovFigs.some(t => /Shortlist budget/.test(t) && /qhl-vaccine-case-demo-model/.test(t)));
      ok("overview cross-links to held-out validation", (await page.locator("#ov-validation").count()) === 1);
      ok("overview cross-links to model diagnostics", (await page.locator("#ov-diagnostics").count()) === 1);
      const ovText = await text(page, "#p-overview");
      ok("overview shows no percentage or placeholder", !/\d\s?%/.test(ovText) && !/\b(TODO|TBD|lorem|placeholder)\b/i.test(ovText));

      // 4. freeze the picks; a second lock is refused
      await page.click("#do-lock");
      await waitText(page, "#lock-body", "Locked");
      const sha = (await text(page, "#lock-body")).match(/[0-9a-f]{16,}/);
      ok("lock shows a picks fingerprint", !!sha);
      // The case identifier is read from the page; the address never carries it.
      const id = await page.evaluate(() => current);
      ok("the address names no case", !(await page.evaluate(() => location.href)).includes(id));
      const relock = await apiPost(page, `/api/vaccine-cases/${id}/lock`);
      ok("second lock is idempotent/refused", relock[0] === 200 && relock[1].locked === true);
      await shot(page, "04-demo-locked");

      // 5. export the record (download)
      const [dl] = await Promise.all([page.waitForEvent("download"), page.click("#export")]);
      const p = `${OUT}/record.json`; await dl.saveAs(p);
      const rec = JSON.parse(fs.readFileSync(p, "utf8"));
      ok("exported record is locked and self-contained", rec.locked === true && !!rec.evidence_matrix && !!rec.shortlist);
      ok("exported record is labelled synthetic", rec.meta.synthetic === true);

      // 6. guard: a wrong-patient post-vax record is refused and makes no conclusion
      const bad = JSON.stringify({ kind: "prepost", data: { patient: rec.meta.patient, specimen: rec.meta.specimen, records: [{ candidate_id: rec.evidence_matrix.candidates[0].candidate_id, patient: "SOMEONE-ELSE", prevax: 0, postvax: 9, threshold: 1 }] } });
      const r = await apiPost(page, `/api/vaccine-cases/${id}/import`, bad);
      ok("import accepted the file", r[0] === 200);
      // A reload lands on the case list, because the address names no case; the case is reopened there.
      await page.reload();
      await page.click(`[data-case="${id}"]`);
      await waitText(page, "#syn", "SYNTHETIC");
      await waitText(page, "#rejected", "Refused records");
      ok("wrong-patient record refused in the UI", (await text(page, "#rejected")).includes("patient_mismatch"));
      await shot(page, "05-guard-refused");
      ok("no page errors", errors.length === 0);
    } else if (PHASE === "reopen") {
      // after a restart with the same work-dir: the demo case, its matrix and its lock persist
      await page.goto(BASE + "/vaccine-cases?advanced=1");
      await page.waitForSelector("#welcome:not([hidden]), #case:not([hidden])");
      const id = fs.readFileSync(`${OUT}/demo-id.txt`, "utf8").trim();
      // The case is reopened from the list in the page: an address never names a case.
      await page.click(`[data-case="${id}"]`);
      await waitText(page, "#syn", "SYNTHETIC");
      await waitText(page, "#lock-body", "Locked");
      ok("lock survived restart", (await text(page, "#lock-body")).includes("Locked"));
      ok("matrix survived restart", (await page.locator("#matrix-body tr").count()) >= 1);
      ok("no page errors on reopen", errors.length === 0);
      await shot(page, "06-reopen-after-restart");
    } else {
      throw new Error("unknown phase " + PHASE);
    }
    fs.writeFileSync(`${OUT}/${PHASE}-result.json`, JSON.stringify({ ok: true, log, errors }, null, 1));
    console.log("PASS", PHASE, JSON.stringify(log));
  } catch (e) {
    fs.writeFileSync(`${OUT}/${PHASE}-result.json`, JSON.stringify({ ok: false, error: String(e), log, errors }, null, 1));
    console.error("FAIL", PHASE, String(e), "errors:", errors.slice(0, 5));
    process.exitCode = 1;
  } finally {
    await browser.close();
  }
})();
