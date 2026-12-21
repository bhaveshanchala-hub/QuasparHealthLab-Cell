// node tests/browser_privacy.cjs PYTHON [PORT]
//
// Two things a researcher's own codes must never do: appear outside the application interface, and
// survive a clear. Every identifier below carries a marker string invented when the test starts, so a
// single search of the page, its hidden elements, its attributes, the Sample Map it frames and the
// address bar is enough to say whether anything was left behind.
//
// Check 1 reproduces: the open case put its patient code in the document title and its case key in the
// URL fragment, so the codes appeared in the window title, in session restore and in browser history.
// Check 2 reproduces: clearing the workspace hid the Sample Map matrix but kept its rendered rows,
// selected targets, baseline and search text, so the next case was opened over the last one's values.
const assert = require('node:assert/strict');
const path = require('node:path');
const {spawn} = require('node:child_process');
const {chromium} = require('playwright');

const [python = 'python', port = '8961'] = process.argv.slice(2);
const root = path.resolve(__dirname, '..');
const origin = 'http://127.0.0.1:' + port;
const checks = [];
const failures = [];
const ok = (name, detail) => {checks.push(name); console.log('ok  ' + name + (detail ? '  — ' + detail : ''))};
// The two defects are independent, so one failing must not hide the state of the other: a failed group
// is recorded, the run continues, and the exit code is set at the end.
const group = (name, detail, body) => {
  try {body(); ok(name, detail)}
  catch (err) {failures.push(name + ': ' + err.message); console.log('FAIL  ' + name + '\n      ' + err.message)}
};
let server, browser, log = '';

// One marker, in every identifier the researcher supplies.
const TAG = 'MKR' + Date.now().toString(36).toUpperCase() + 'Z';
const PATIENT = 'PT-' + TAG;
const SPECIMENS = ['BXA-' + TAG, 'BXB-' + TAG];
const TARGETS = ['C01', 'C02', 'C03', 'C04'].map(n => TAG + '-' + n);

const COLUMNS = ['candidate_id', 'patient', 'specimen', 'mhc_allele', 'predicted_binding_nm',
                 'tumor_expression', 'tumor_expression_units', 'gene_expressed', 'displayed',
                 'hla_class', 'assay', 'peptide_ifn_gamma', 't_cell_source', 'peptide_assay'];
const CALLS = {                                   // per specimen: what each target has reported
  0: ['yes', 'no', 'yes', ''],
  1: ['no', 'yes', '', 'yes'],
};
const caseCsv = which => [COLUMNS.join(','), ...TARGETS.map((id, i) => [
  id, PATIENT, SPECIMENS[which], 'HLA-A*02:01', 20 + i * 11, 90 - i * 7, 'TPM',
  CALLS[which][i] || '', CALLS[which][i] || '', CALLS[which][i] ? 'I' : '',
  CALLS[which][i] ? 'mass spectrometry' : '',
  CALLS[which][i] === 'yes' ? 'positive' : CALLS[which][i] === 'no' ? 'negative' : '',
  CALLS[which][i] ? 'tumor_infiltrating' : '', CALLS[which][i] ? 'IFN-gamma ELISpot' : '',
].join(','))].join('\n') + '\n';
const give = (text, name) => ({name, mimeType: 'text/csv', buffer: Buffer.from(text)});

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
    await start();
    browser = await chromium.launch({headless: true});
    const context = await browser.newContext({viewport: {width: 1440, height: 900}});
    const p = await context.newPage();
    p.setDefaultTimeout(40000);
    const problems = [];
    p.on('pageerror', e => problems.push('pageerror: ' + e));
    p.on('dialog', d => d.accept());
    const act = name => p.locator(`[data-act=${name}]:visible`).first().click();
    const dialog = () => p.locator('#modal[open]');
    const ready = () => p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady,
                                          null, {timeout: 180000});

    await p.goto(origin + '/', {waitUntil: 'load'});
    await ready();

    const openCase = async which => {
      await p.setInputFiles('#upload', give(caseCsv(which), 'targets-' + which + '.csv'));
      await dialog().waitFor();
      await act('openCase');
      const consent = p.getByText('Confirm that you are authorized to work with these records here.').first();
      if (await consent.count()) {await p.check('#pv-agree'); await act('openCase')}
      await p.locator('#case:not([hidden]) .trow').first().waitFor();
    };

    await openCase(0);
    const shown = await p.innerText('#case');
    assert.match(shown, new RegExp(PATIENT), 'the open case shows the researcher their own code');

    // ---- check 1: the codes stay inside the interface -----------------------------------------------
    const place = () => p.evaluate(() => ({
      href: location.href, hash: location.hash, title: document.title,
      state: JSON.stringify(history.state || null),
    }));
    const here = await place();
    group('an open case puts no researcher code in the address, the history entry or the window title',
          here.title + ' · ' + here.href.replace(origin, ''), () => {
      assert.ok(!here.href.includes(TAG),
                'the address holds a researcher code: ' + here.href);
      assert.ok(!here.hash.includes(TAG),
                'the URL fragment holds a researcher code: ' + here.hash);
      assert.ok(!here.title.includes(TAG) && !here.title.includes(PATIENT),
                'the document title holds a researcher code: ' + here.title);
      assert.ok(!here.state.includes(TAG),
                'the history entry holds a researcher code: ' + here.state);
      assert.equal(here.title, 'Helios Studio', 'the window title is the application, not the case');
    });

    // A reload is the moment a leaked fragment would reopen the case from the address bar.
    await p.reload({waitUntil: 'load'});
    await ready();
    const after = await place();
    group('a reload carries no researcher code in the address or the window title', after.title, () => {
      assert.ok(!after.href.includes(TAG) && !after.title.includes(TAG),
                'a reload restored a researcher code into the address or title: ' + after.href);
    });

    // Reloading the tab empties the browser workspace by design, so the case is opened again here.
    // ---- a second specimen, linked through a reviewed crosswalk -------------------------------------
    await p.locator('#home:not([hidden])').waitFor();
    await openCase(0);
    await act('home');
    await p.locator('#home:not([hidden])').waitFor();
    await openCase(1);

    const linked = await p.evaluate(async () => {
      const call = window.HELIOS_HOST.call;
      const cw = await call('/api/sample-map/crosswalk-template');
      cw.case.label = 'REVIEWED-CASE';
      cw.case.same_case_reviewed = true;
      const when = cw.records[0].time_point || 'pre-vaccine';
      for (const r of cw.records) r.time_point = r.time_point || when;
      for (const t of cw.targets) t.identity = 'peptide ' + t.target;
      cw.review = {reviewer: 'QA-REVIEWER-1', reviewed_on: new Date().toISOString().slice(0, 10),
                   confirms_identity_time_point_and_assays: true};
      const made = await call('/api/sample-map/link', {crosswalk: cw});
      return {map_id: made.map_id, samples: made.samples.length, targets: made.targets.length};
    });
    assert.equal(linked.samples, 2, 'the reviewed crosswalk linked both specimens: ' +
                 JSON.stringify(linked));
    ok('two specimens of the case link into one map through a reviewed crosswalk',
       linked.samples + ' specimens, ' + linked.targets + ' targets');

    // ---- fill the map with the researcher's own values, then look away ------------------------------
    await act('sampleMap');
    const frame = p.frameLocator('#mapFrame');
    await frame.locator('#matrix tr').first().waitFor();
    await frame.locator('#matrix button.target').nth(0).click();
    await frame.locator('#matrix button.target').nth(1).click();
    await frame.locator('#reference').click();
    await frame.locator('#matrix button.target').nth(2).click();
    await frame.locator('#search').fill(TAG);                   // search text is part of the case too
    await frame.locator('#matrix td button.tile').first().click();
    await frame.locator('#dialog[open]').waitFor();
    await frame.locator('#close').click();

    const mapHas = await p.evaluate(tag => {
      const doc = document.getElementById('mapFrame').contentDocument;
      return doc.documentElement.outerHTML.includes(tag);
    }, TAG);
    assert.ok(mapHas, 'the map should be showing the researcher values before the workspace is cleared');
    ok('the Sample Map holds the researcher values, a draft, a baseline and search text');

    await p.keyboard.press('Escape');

    // ---- check 2: clearing leaves nothing of the case anywhere in the tab ---------------------------
    await act('clearWorkspace');
    await p.waitForFunction(() => document.querySelectorAll('#case:not([hidden]) .trow').length === 0,
                            null, {timeout: 60000});
    await ready();

    const left = await p.evaluate(tag => {
      const frame = document.getElementById('mapFrame');
      const doc = frame && frame.contentDocument;
      const win = frame && frame.contentWindow;
      const map = doc ? doc.documentElement.outerHTML : '';
      const spots = root => {
        const found = [];
        for (const el of root ? root.querySelectorAll('*') : [])
          if (!el.querySelector('*') && (el.outerHTML || '').includes(tag))
            found.push((el.id || el.tagName) + (el.closest('[id]') ? '<' + el.closest('[id]').id : ''));
        return found.slice(0, 10);
      };
      const where = spots(doc);
      return {
        page: document.documentElement.outerHTML.includes(tag),
        pageWhere: spots(document),
        map: map.includes(tag),
        where: where.slice(0, 8),
        search: doc ? (doc.getElementById('search') || {}).value : null,
        matrix: doc ? (doc.getElementById('matrix') || {}).innerHTML.length : null,
        columns: doc ? (doc.getElementById('columns') || {}).innerHTML.length : null,
        comparison: doc ? (doc.getElementById('comparison') || {}).innerHTML.length : null,
        caseLabel: doc ? (doc.getElementById('case-label') || {}).textContent : null,
        dialogBody: doc ? (doc.getElementById('dialog-body') || {}).innerHTML.length : null,
        state: win && win.HELIOS_MAP_STATE ? win.HELIOS_MAP_STATE() : null,
        title: document.title, href: location.href,
        storage: JSON.stringify(Object.entries(localStorage)) + JSON.stringify(Object.entries(sessionStorage)),
      };
    }, TAG);

    group('clearing the workspace empties the records, the tables, the hidden elements, the search ' +
          'field, the dialogs and the Sample Map', null, () => {
      assert.ok(!left.page, 'the cleared page still holds the researcher marker in ' +
                JSON.stringify(left.pageWhere));
      assert.ok(!left.map, 'the cleared Sample Map still holds the researcher marker in ' +
                JSON.stringify(left.where));
      assert.equal(left.search, '', 'the Sample Map search field kept its text');
      assert.equal(left.matrix, 0, 'the Sample Map matrix kept its rendered rows');
      assert.equal(left.columns, 0, 'the Sample Map kept its specimen column headers');
      assert.equal(left.comparison, 0, 'the Sample Map kept its comparison panel');
      assert.equal(left.caseLabel, '', 'the Sample Map kept the case label');
      assert.equal(left.dialogBody, 0, 'the Sample Map kept the contents of its last dialog');
      assert.ok(!left.storage.includes(TAG), 'browser storage holds a researcher code');
      assert.ok(!left.href.includes(TAG) && !left.title.includes(TAG), 'the address or title kept a code');
    });

    group('no selected target, baseline or document is left in the Sample Map',
          left.state ? JSON.stringify(left.state) : 'state not reported', () => {
      assert.ok(left.state, 'the Sample Map does not report its own state, so clearing cannot be checked');
      assert.deepEqual({draft: left.state.draft, base: left.state.base, doc: left.state.doc},
                       {draft: [], base: [], doc: null},
                       'the Sample Map kept its selected targets or baseline in memory: ' +
                       JSON.stringify(left.state));
    });

    // ---- and a different case cannot show the last one's values -------------------------------------
    const SECOND = TAG + 'SECOND';
    const other = caseCsv(0).replace(new RegExp(TAG, 'g'), SECOND);
    await p.setInputFiles('#upload', give(other, 'second.csv'));
    await dialog().waitFor();
    await act('openCase');
    const consent = p.getByText('Confirm that you are authorized to work with these records here.').first();
    if (await consent.count()) {await p.check('#pv-agree'); await act('openCase')}
    await p.locator('#case:not([hidden]) .trow').first().waitFor();
    const second = await p.evaluate(() => document.documentElement.outerHTML);
    await act('sampleMap');
    await frame.locator('#empty:not([hidden]), #matrix tr').first().waitFor();
    const mapAfter = await p.evaluate(tag => {
      const doc = document.getElementById('mapFrame').contentDocument;
      return doc.documentElement.outerHTML.includes(tag + '-C01');
    }, TAG);
    group('a different case opened after the clear shows only its own records, in the case and in the map',
          null, () => {
      assert.ok(!second.includes(TAG + '-C01'),
                'the next case shows targets from the case that was cleared');
      assert.ok(second.includes(SECOND), 'the next case shows its own records');
      assert.ok(!mapAfter, 'the Sample Map shows targets from the case that was cleared');
    });

    group('no page error during the whole run', null,
          () => assert.deepEqual(problems, [], 'the page reported no errors'));

    console.log(`\n${checks.length} checks passed` + (failures.length ? `, ${failures.length} FAILED` : ''));
    if (failures.length) {
      for (const line of failures) console.error('  - ' + line);
      process.exitCode = 1;
    }
  } catch (error) {
    console.error('\nFAILED: ' + (error && error.message));
    console.error(error);
    process.exitCode = 1;
  } finally {
    if (browser) await browser.close();
    await stop();
  }
})();
