// Action-to-visible timings in a real browser, on synthetic cases. Started by hosted/bench/browser.py.
//
//   node hosted/bench/browser_timing.cjs BASE PLAN.json OUT.json
//
// Every duration is measured inside the page with performance.now(): from the click to the first frame
// painted after the result is in the document (a requestAnimationFrame followed by a task). Nothing a case
// contains is written to the output: only durations and counts.
const fs = require('fs');
const {chromium} = require('playwright');
const [base, planPath, outPath] = process.argv.slice(2);
const plan = JSON.parse(fs.readFileSync(planPath, 'utf8'));

// Click `selector` and resolve with the time until `done()` holds and the next frame has been painted.
const timed = (page, selector, doneSource, limit = 30000) => page.evaluate(([selector, doneSource, limit]) => new Promise((resolve, reject) => {
  const done = new Function('return (' + doneSource + ')()');
  const target = document.querySelector(selector);
  if (!target) return reject(new Error('nothing matches ' + selector));
  let finished = false;
  const finish = () => {
    if (finished || !done()) return;
    finished = true; watch.disconnect();
    requestAnimationFrame(() => setTimeout(() => resolve(performance.now() - started), 0));
  };
  const watch = new MutationObserver(finish);
  watch.observe(document.documentElement, {childList: true, subtree: true, attributes: true, characterData: true});
  setTimeout(() => { if (!finished) { watch.disconnect(); reject(new Error('timed out waiting after ' + selector)); } }, limit);
  const started = performance.now();
  target.click();
  finish();
}), [selector, doneSource, limit]);

(async () => {
  const browser = await chromium.launch();
  const context = await browser.newContext({viewport: {width: 1440, height: 900}});
  const page = await context.newPage();
  page.setDefaultTimeout(30000);
  page.on('dialog', d => d.accept());
  const errors = [];
  page.on('pageerror', e => errors.push(String(e).slice(0, 120)));
  await page.goto(base + '/app', {waitUntil: 'networkidle'});
  await page.locator('button[value=' + plan.user + ']').click();
  await page.waitForURL(/\/app/);
  await page.goto(base + '/app?lab=' + plan.lab, {waitUntil: 'networkidle'});
  const results = [];
  for (const item of plan.cases) {
    const row = {targets: item.targets, repeat: item.repeat};
    // Import: from pressing the button to a painted table with every row.
    await page.goto(base + '/app?lab=' + plan.lab, {waitUntil: 'networkidle'});
    await page.setInputFiles('#upload', {name: 'candidates.csv', mimeType: 'text/csv', buffer: Buffer.from(fs.readFileSync(item.file))});
    await page.locator('[data-act=run]:visible').first().waitFor();
    row.import_to_table_ms = await timed(page, '[data-act=run]', `() => document.querySelectorAll('.trow').length >= ${item.targets}`);
    row.rows_shown = await page.locator('.trow').count();
    // A draft edit: add or remove one target; the draft and its evidence summary repaint.
    row.edit_to_evidence_ms = [];
    for (let k = 0; k < item.edits; k++) {
      const i = (k * 7 + 3) % item.targets;
      const before = await page.evaluate(() => document.querySelector('#draft .counts').textContent + '|' + document.querySelectorAll('#draft .choice').length);
      const ms = await timed(page, `.trow[data-i="${i}"] [data-act=toggle]`,
        `() => document.querySelector('#draft .counts').textContent + '|' + document.querySelectorAll('#draft .choice').length !== ${JSON.stringify(before)}`);
      row.edit_to_evidence_ms.push(ms);
    }
    // Open one target's evidence.
    row.evidence_open_ms = await timed(page, '.trow[data-i="1"] button.target', `() => document.querySelector('#modal').open && document.querySelector('#content .flow')`);
    await page.locator('[data-act=close]:visible').first().click();
    // Save the draft: the request, the answer and the painted confirmation.
    row.save_to_confirmed_ms = await timed(page, '[data-act=save]', `() => /Saved · Version 1/.test(document.querySelector('#draft .draftStatus').textContent)`);
    // Reopen the case in a fresh page load: navigation start to a painted table.
    const hash = await page.evaluate(() => location.hash);
    await page.goto(base + '/blank-for-timing', {waitUntil: 'commit'}).catch(() => {});
    await page.goto(base + '/app?lab=' + plan.lab + hash, {waitUntil: 'commit'});
    row.reopen_to_table_ms = await page.evaluate(n => new Promise(resolve => {
      const check = () => {
        if (document.querySelectorAll('.trow').length >= n) { requestAnimationFrame(() => setTimeout(() => resolve(performance.now()), 0)); return true; }
        return false;
      };
      if (!check()) { const w = new MutationObserver(() => { if (check()) w.disconnect(); }); w.observe(document.documentElement, {childList: true, subtree: true}); }
    }), item.targets);
    row.reopened_saved_draft = await page.evaluate(() => /Saved · Version 1/.test(document.querySelector('#draft .draftStatus').textContent));
    // Remove the case so the next repeat starts from the same place.
    row.removed = await page.evaluate(async id => {
      const host = window.HELIOS_HOST;
      const r = await fetch(host.apiRoot + '/' + encodeURIComponent(id) + '/delete', {method: 'POST',
        headers: Object.assign({'Content-Type': 'application/json'}, host.headers), body: '{}'});
      return r.status;
    }, decodeURIComponent(hash.slice(1)));
    results.push(row);
  }
  await browser.close();
  fs.writeFileSync(outPath, JSON.stringify({results, page_errors: errors}, null, 1));
})().catch(error => { console.error(String(error && error.stack || error)); process.exit(1); });
