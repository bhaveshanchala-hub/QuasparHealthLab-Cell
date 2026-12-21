// node tests/browser_quality.cjs PYTHON [PORT] [--shots DIR]
//
// What a researcher meets before any of the science matters: whether the wait is explained, whether
// two targets can be told apart, whether a visible control leads anywhere, whether the keyboard alone
// can do the work, and whether the case fits a phone.
//
// Each check below reproduces something that was wrong in the browser workspace before this test:
//   1. the engine filled its bar and then sat at 100% for two seconds with one unchanging line;
//   2. a column of researcher-style identifiers showed only the shared case prefix, so every row read
//      the same and no two targets could be distinguished;
//   3. panels and a footer sent a researcher to Advanced tools, which the browser build does not serve,
//      and the footer link pointed at "#";
//   4. the case header overflowed a 390px phone by 145px, scrolling the whole page sideways.
const assert = require('node:assert/strict');
const path = require('node:path');
const fs = require('node:fs');
const {spawn} = require('node:child_process');
const {chromium} = require('playwright');

const args = process.argv.slice(2);
const shotAt = args.indexOf('--shots');
const shots = shotAt >= 0 ? args[shotAt + 1] : null;
const rest = shotAt >= 0 ? args.slice(0, shotAt) : args;
const [python = 'python', port = '8967'] = rest;
const root = path.resolve(__dirname, '..');
const origin = 'http://127.0.0.1:' + port;
const checks = [];
const ok = (name, detail) => {checks.push(name); console.log('ok  ' + name + (detail ? '  — ' + detail : ''))};
let server, browser, log = '';

// Researcher-style codes: a long shared case prefix and a short number that is the only thing telling
// two rows apart. That shape is what made the identifier column unreadable.
const TAG = 'QL' + Date.now().toString(36).toUpperCase();
const PATIENT = 'PT-' + TAG;
const COLUMNS = ['candidate_id', 'patient', 'specimen', 'mhc_allele', 'predicted_binding_nm',
                 'tumor_expression', 'tumor_expression_units', 'gene_expressed', 'displayed',
                 'hla_class', 'assay', 'peptide_ifn_gamma', 't_cell_source', 'peptide_assay'];
const csv = () => [COLUMNS.join(','), ...Array.from({length: 12}, (unused, i) => {
  const rna = ['yes', 'no', ''][i % 3], shown = ['yes', 'no', ''][(i + 1) % 3];
  const seen = ['positive', 'negative', ''][(i + 2) % 3];
  return [`${PATIENT}-${String(i + 1).padStart(3, '0')}`, PATIENT, 'BX-' + TAG,
          ['HLA-A*02:01', 'HLA-B*07:02', 'HLA-A*01:01'][i % 3], String(40 + i * 37),
          (12.5 + i).toFixed(2), 'TPM', rna, shown, shown ? 'I' : '',
          shown ? 'mass spectrometry' : '', seen, seen ? 'tumor_infiltrating' : '',
          seen ? 'IFN-gamma ELISpot' : ''].join(',');
})].join('\n') + '\n';
const give = text => ({name: 'registry.csv', mimeType: 'text/csv', buffer: Buffer.from(text)});

async function start() {
  server = spawn(python, ['-I', 'src/studio_bundle.py', '--serve', port],
                 {cwd: root, stdio: ['ignore', 'pipe', 'pipe']});
  server.stdout.on('data', d => {log += d});
  server.stderr.on('data', d => {log += d});
  for (let i = 0; i < 200; i++) {
    if (server.exitCode != null) throw new Error('The preview server exited: ' + log.slice(-400));
    try {if ((await fetch(origin + '/')).ok) return;} catch {}
    await new Promise(r => setTimeout(r, 200));
  }
  throw new Error('The preview server did not answer: ' + log.slice(-400));
}
const stop = async () => {
  if (server && server.exitCode === null) await new Promise(r => {server.once('exit', r); server.kill()});
};

(async () => {
  try {
    if (shots) fs.mkdirSync(shots, {recursive: true});
    await start();
    browser = await chromium.launch({headless: true});
    const problems = [];
    const watch = page => page.on('pageerror', e => problems.push('pageerror: ' + e));
    const ready = page => page.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady,
                                               null, {timeout: 180000});
    const open = async page => {
      await page.setInputFiles('#upload', give(csv()));
      await page.locator('#modal[open]').waitFor();
      await page.locator('[data-act=openCase]:visible').first().click().catch(() => {});
      if (await page.locator('#pv-agree').count()) {
        await page.check('#pv-agree');
        await page.locator('[data-act=openCase]:visible').first().click();
      }
      await page.locator('#case:not([hidden]) .trow').first().waitFor();
    };

    // ---- 1. the wait is named, and the bar does not fill before the work is done -------------------
    const first = await browser.newPage({viewport: {width: 1440, height: 900}});
    watch(first);
    first.setDefaultTimeout(60000);
    const seen = [];
    first.goto(origin + '/', {waitUntil: 'commit'}).catch(() => {});
    const until = Date.now() + 180000;
    while (Date.now() < until) {
      const line = await first.evaluate(() => {
        const el = document.getElementById('engine');
        if (!el) return null;
        return {text: el.firstChild.textContent.trim(), bar: el.querySelector('i').style.width,
                done: el.classList.contains('ready')};
      }).catch(() => null);
      if (line && (!seen.length || seen[seen.length - 1].text !== line.text)) seen.push(line);
      if (line && line.done) break;
      await new Promise(r => setTimeout(r, 40));
    }
    await ready(first);
    const stages = seen.map(s => s.text);
    assert.ok(stages.length >= 3,
              'the engine start showed only ' + stages.length + ' message(s): ' + JSON.stringify(stages));
    assert.ok(stages.some(t => /\d+\.\d+ of \d+\.\d+ MB/.test(t)),
              'no step said how much of the engine had arrived: ' + JSON.stringify(stages));
    const early = seen.filter(s => !s.done && s.bar === '100%');
    assert.deepEqual(early.map(s => s.text), [],
                     'the bar reached its end while the engine was still starting');
    ok('the engine start is explained in steps and the bar never fills before it is ready',
       stages.length + ' steps: ' + stages.map(t => t.split('…')[0]).join(' · '));

    // ---- 2. two targets can be told apart ---------------------------------------------------------
    await open(first);
    const column = await first.locator('.trow .target').evaluateAll(
      cells => cells.map(c => c.innerText.split('\n')[0].trim()));
    assert.equal(new Set(column).size, column.length,
                 'the identifier column repeated itself, so targets cannot be told apart: ' +
                 JSON.stringify(column.slice(0, 4)));
    const tail = String(column.length).padStart(3, '0');
    assert.ok(column.some(t => t.endsWith(tail)),
              'the characters that tell the last target apart were cut off: ' + JSON.stringify(column.slice(-2)));
    // The full identifier is still one run of text, so it reads, selects and copies whole: only the
    // shared prefix is allowed to shrink on screen, and nothing is dropped from the text itself.
    const whole = await first.locator('.trow .target .idcell').first().evaluate(el => el.textContent);
    assert.equal(whole, PATIENT + '-001',
                 'the identifier is not written out in full behind the shortened prefix: ' + JSON.stringify(whole));
    assert.ok(!column[0].includes('\n'),
              'the identifier was split across lines instead of staying one run of text');
    ok('every row shows the characters that tell its target apart', JSON.stringify(column.slice(0, 2)));

    // ---- 3. no visible control leads nowhere, and nothing offers a page this build does not serve ---
    const dead = await first.evaluate(() => [...document.querySelectorAll('a[href]')]
      .filter(a => a.offsetParent !== null && ['#', ''].includes(a.getAttribute('href')))
      .map(a => a.textContent.trim()));
    assert.deepEqual(dead, [], 'a visible link went nowhere: ' + dead.join(', '));
    for (const act of ['guide', 'help']) {
      await first.locator(`[data-act=${act}]:visible`).first().click();
      await first.locator('#modal[open]').waitFor();
      const text = await first.locator('#modal[open]').innerText();
      assert.ok(!/Advanced tools/.test(text),
                act + ' sends the researcher to a page this build does not serve');
      await first.keyboard.press('Escape');
      await first.locator('#modal[open]').waitFor({state: 'detached'}).catch(() => {});
    }
    await first.locator('[data-act=source]:visible').first().click().catch(() => {});
    if (await first.locator('#modal[open]').count()) {
      const text = await first.locator('#modal[open]').innerText();
      assert.ok(!/Advanced tools/.test(text), 'Case inputs offers a page this build does not serve');
      await first.keyboard.press('Escape');
    }
    const named = await first.evaluate(() =>
      [...document.querySelectorAll('button,a[href],input,select,textarea,[tabindex]')]
        .filter(e => !e.disabled && e.offsetParent !== null && e.getAttribute('tabindex') !== '-1')
        .map(e => ({tag: e.tagName, name: (e.getAttribute('aria-label') || e.title || e.textContent || '').trim()})));
    const unnamed = named.filter(e => !e.name);
    assert.deepEqual(unnamed, [], 'controls a screen reader cannot name: ' + JSON.stringify(unnamed));
    ok('every visible control leads somewhere, is named, and offers no page this build lacks',
       named.length + ' controls');

    // ---- 4. the keyboard alone opens a target, adds it to the draft, and gets its place back -------
    await first.locator('.trow .target').first().focus();
    await first.keyboard.press('Enter');
    await first.locator('#modal[open]').waitFor();
    assert.match(await first.locator('#modal[open]').innerText(), new RegExp(PATIENT),
                 'Enter on a focused target did not open it');
    await first.keyboard.press('Escape');
    await first.locator('#modal[open]').waitFor({state: 'detached'}).catch(() => {});
    const back = await first.evaluate(() => document.activeElement && document.activeElement.className);
    assert.match(String(back), /target|trow/,
                 'focus did not come back to the target after the panel closed, it went to ' + back);
    const before = await first.locator('.choices .choice').count();
    await first.locator('.trow [data-act=toggle]').first().focus();
    await first.keyboard.press('Enter');
    await first.waitForFunction(n => document.querySelectorAll('.choices .choice').length !== n, before);
    ok('the keyboard alone opens a target and changes the draft, and focus returns to the row');

    // ---- 5. an empty view says why it is empty -----------------------------------------------------
    await first.locator('#case [data-act=findTarget]:visible').first().click();
    await first.fill('#query', 'ZZZZ-NO-SUCH-TARGET');
    await first.waitForFunction(() => document.querySelector('#table .none'));
    const none = (await first.innerText('#table .none')).trim();
    assert.ok(none.length > 8, 'an empty table said nothing: ' + JSON.stringify(none));
    assert.ok(!/Advanced tools/.test(none), 'the empty table names a page this build does not serve');
    await first.fill('#query', '');
    if (shots) await first.screenshot({path: path.join(shots, 'quality-desktop.png')});
    ok('an empty view explains itself', JSON.stringify(none));

    // ---- 6. the case fits a phone, and every header action stays reachable --------------------------
    const phone = await browser.newPage({viewport: {width: 390, height: 844},
                                         deviceScaleFactor: 2, isMobile: true, hasTouch: true});
    watch(phone);
    phone.setDefaultTimeout(60000);
    await phone.goto(origin + '/', {waitUntil: 'load'});
    await ready(phone);
    await open(phone);
    const spill = await phone.evaluate(() =>
      document.documentElement.scrollWidth - document.documentElement.clientWidth);
    assert.ok(spill <= 1, 'the case view scrolls the page sideways on a phone by ' + spill + 'px');
    const reach = await phone.evaluate(() => {
      const strip = document.getElementById('actions');
      strip.scrollLeft = strip.scrollWidth;
      return {fits: strip.lastElementChild.getBoundingClientRect().right
                    <= document.documentElement.clientWidth + 1,
              count: strip.children.length};
    });
    assert.ok(reach.fits, 'the last header action cannot be brought into view on a phone');
    const phoneId = (await phone.locator('.trow .target').first().innerText()).split('\n')[0].trim();
    assert.ok(phoneId.endsWith('001'), 'the identifier is unreadable on a phone: ' + JSON.stringify(phoneId));
    if (shots) await phone.screenshot({path: path.join(shots, 'quality-phone.png')});
    ok('the case fits a phone with no sideways scroll, readable identifiers and every action reachable',
       reach.count + ' header actions · ' + JSON.stringify(phoneId));

    assert.deepEqual(problems, [], 'the pages reported errors: ' + problems.join(' | '));
    ok('no script error during the walkthrough');

    console.log(`\nPASS ${checks.length} checks. Fictional records only; nothing here measures research accuracy.`);
  } catch (error) {
    console.error('\nFAILED: ' + (error && error.message));
    console.error(error);
    process.exitCode = 1;
  } finally {
    if (browser) await browser.close();
    await stop();
  }
})();
