// node tests/browser_privacy_sweep.cjs PYTHON [PORT]
//
// An independent sweep of the whole researcher workflow, watching every request the browser makes
// rather than only the paths it asks the preview server for. Each identifier, filename, measurement,
// project name, reviewer, map label, search box and literature question carries one marker invented
// when the run starts, so a single search of every recorded method, address, header and request body
// answers the question the verification asks: did any of the researcher's case information leave the
// tab. The same workflow runs once with the network connected and once with it disconnected.
//
// The run also checks the refusal: a browser that does not apply the rule which keeps the files inside
// the tab must not be allowed to open research records at all.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {spawn} = require('node:child_process');
const {chromium} = require('playwright');

const [python = 'python', port = '8963'] = process.argv.slice(2);
const root = path.resolve(__dirname, '..');
const origin = 'http://127.0.0.1:' + port;
const checks = [];
const ok = (name, detail) => {checks.push(name); console.log('ok  ' + name + (detail ? '  — ' + detail : ''))};
let server, browser, log = '', work = '';

// ---- one marker, carried by everything the researcher supplies -------------------------------------
const TAG = 'MKR' + Date.now().toString(36).toUpperCase() + 'Z';
const PATIENT = 'PT-' + TAG;
const SPECIMEN = 'BX-' + TAG;
const REVIEWER = 'REV-' + TAG;
const QUESTION = 'peptide ' + TAG + ' recognised after vaccination';
const FILE_A = 'registry-' + TAG + '.csv';
const FILE_B = 'registry-' + TAG + '-corrected.csv';
// A measurement is a researcher value too: this one is unique enough to find in a request body.
const ODD_EXPRESSION = '97531.5';

const COLUMNS = ['candidate_id', 'patient', 'specimen', 'mhc_allele', 'predicted_binding_nm',
                 'tumor_expression', 'tumor_expression_units', 'gene_expressed', 'displayed',
                 'hla_class', 'assay', 'peptide_ifn_gamma', 't_cell_source', 'peptide_assay'];
const CALLS = ['yes', 'no', 'yes', '', 'no', 'yes', '', 'yes', 'no'];
const TARGETS = CALLS.map((_, i) => TAG + '-C' + String(i + 1).padStart(2, '0'));
const rows = (flip = -1) => TARGETS.map((id, i) => {
  const call = i === flip ? (CALLS[i] === 'yes' ? 'no' : 'yes') : CALLS[i];
  return [id, PATIENT, SPECIMEN, 'HLA-A*02:01', 18 + i * 9,
          i === 0 ? ODD_EXPRESSION : 120 - i * 7, 'TPM',
          call || '', call || '', call ? 'I' : '', call ? 'mass spectrometry' : '',
          call === 'yes' ? 'positive' : call === 'no' ? 'negative' : '',
          call ? 'tumor_infiltrating' : '', call ? 'IFN-gamma ELISpot' : ''].join(',');
});
const csv = (flip = -1) => [COLUMNS.join(','), ...rows(flip)].join('\n') + '\n';
const give = (text, name) => ({name, mimeType: 'text/csv', buffer: Buffer.from(text)});
// A file the application must refuse: the identifier column is missing altogether.
const BROKEN = 'patient,specimen\n' + PATIENT + ',' + SPECIMEN + '\n';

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
    work = fs.mkdtempSync(path.join(os.tmpdir(), 'helios-privacy-'));
    browser = await chromium.launch({headless: true});
    const context = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true});

    // ---- the recorder: every request the tab makes, in full ----------------------------------------
    // Recorded at the context, not the page, so a request from the Sample Map frame or the worker is
    // seen as well. Headers are read from the request as it was sent, request bodies included.
    const seen = [];
    context.on('request', r => {
      let body = null;
      try {body = r.postData()} catch {}
      seen.push({method: r.method(), url: r.url(), kind: r.resourceType(),
                 headers: r.headers(), body: body, frame: (() => {try {return r.frame().url()} catch {return ''}})()});
    });
    context.on('requestfailed', r => {
      seen.push({method: r.method(), url: r.url(), kind: r.resourceType(), headers: {}, body: null,
                 failed: (r.failure() || {}).errorText || 'failed', frame: ''});
    });

    const p = await context.newPage();
    p.setDefaultTimeout(45000);
    const problems = [];
    p.on('pageerror', e => problems.push('pageerror: ' + e));
    p.on('console', m => {
      if (m.type() === 'error' && !/Content Security Policy|Refused to connect|status of 4\d\d|sendBeacon|ERR_INTERNET_DISCONNECTED|Failed to (load|fetch)/.test(m.text()))
        problems.push('console: ' + m.text());
    });
    p.on('dialog', d => d.accept());
    const act = name => p.locator(`[data-act=${name}]:visible`).first().click();
    const dialog = () => p.locator('#modal[open]');
    const ready = () => p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady,
                                          null, {timeout: 180000});
    const save = async click => {
      const [download] = await Promise.all([p.waitForEvent('download'), click]);
      const where = path.join(work, download.suggestedFilename());
      await download.saveAs(where);
      return {name: download.suggestedFilename(), path: where, text: fs.readFileSync(where, 'utf8')};
    };
    const openCase = async (text, name) => {
      await p.setInputFiles('#upload', give(text, name));
      await dialog().waitFor();
      await act('openCase');
      const consent = p.getByText('Confirm that you are authorized to work with these records here.').first();
      if (await consent.count()) {await p.check('#pv-agree'); await act('openCase')}
      await p.locator('#case:not([hidden]) .trow').first().waitFor();
    };

    await p.goto(origin + '/', {waitUntil: 'load'});
    await ready();
    const proof = await p.evaluate(() => ({locked: window.HELIOS_HOST.locked,
                                           worker: window.HELIOS_HOST.workerLocked,
                                           proof: window.HELIOS_HOST.lockProof || ''}));
    assert.equal(proof.locked, true, 'the page did not apply the rule');
    assert.equal(proof.worker, true, 'the worker did not apply the rule for itself');
    assert.ok(proof.proof, 'the page did not check the rule, it only set it');
    ok('the tab applies the rule that keeps files inside it, and proves it before opening anything',
       proof.proof);

    // ======================================================================= the complete workflow ===
    // ``navigate`` leaves out the browser-history part of the walk. Back, Forward and a reload all need
    // the page itself to be fetched again, which a disconnected browser cannot do for any site; they are
    // checked on the connected run and again after the network comes back.
    const walk = async (label, navigate = true) => {
      const started = seen.length;

      // 1. a file that cannot be read is refused, and says why
      await p.setInputFiles('#upload', give(BROKEN, 'broken-' + TAG + '.csv'));
      await dialog().waitFor();
      const refusal = await dialog().innerText();
      assert.match(refusal, /candidate_id|identifier|column/i,
                   label + ': a file without an identifier column was not explained');
      assert.equal(await p.locator('#case:not([hidden]) .trow').count(), 0,
                   label + ': a file that cannot be read still opened a case');
      await act('close').catch(() => {});

      // 2. import, 3. the evidence behind a row
      await openCase(csv(), FILE_A);
      assert.equal(await p.locator('.trow').count(), TARGETS.length,
                   label + ': the case does not hold every row of the file');
      await p.locator('.trow').first().click();
      await dialog().waitFor();
      const detail = await dialog().innerText();
      assert.ok(detail.includes(FILE_A), label + ': the detail does not name the file it came from');
      assert.match(detail, /row \d+/i, label + ': the detail does not name the row');
      await act('close');
      await act('evidenceMap');
      await p.locator('.heat').waitFor();
      await act('close');

      // 4. a draft, edited and saved
      await p.locator(`.trow:has-text("${TARGETS[8]}") [data-act=toggle]`).first().click();
      const picked = await p.locator('.choices .choice').allInnerTexts();
      assert.ok(picked.some(t => t.includes(TARGETS[8])), label + ': the edited draft lost its target');
      await p.locator('[data-act=save]').click();

      // 5. literature search, asked in the researcher's own words
      await act('research');
      await dialog().waitFor();
      await p.fill('#askText', QUESTION);
      await p.locator('[data-act=ask]').click();
      await p.waitForFunction(() => {
        const out = document.getElementById('askOut');
        return out && out.textContent.trim() && !/^Searching/.test(out.textContent.trim());
      }, null, {timeout: 120000});
      const answer = await p.innerText('#askOut');
      assert.ok(answer.length > 0, label + ': the literature search returned nothing at all');
      await act('close');

      // 6. a corrected file for the same case, and What changed?
      await act('home');
      await p.locator('#starters').waitFor();
      await p.setInputFiles('#upload', give(csv(2), FILE_B));
      await dialog().waitFor();
      await p.check('#pv-agree').catch(() => {});
      await act('openCase');
      await p.locator('#case:not([hidden]) .trow').first().waitFor();
      if (!/What changed\?/.test(await dialog().innerText().catch(() => ''))) {
        await act('whatChanged');
        await dialog().waitFor();
      }
      const changed = await dialog().innerText();
      assert.ok(changed.includes(TARGETS[2]), label + ': What changed? does not name the correction');
      assert.ok(changed.includes(FILE_A) && changed.includes(FILE_B),
                label + ': What changed? does not name both sources');
      const report = await save(act('changeReport'));
      assert.ok(report.text.includes(TARGETS[2]), label + ': the change report lost the correction');
      await act('close');

      // A draft belongs to the revision it was built on, so the corrected revision gets its own.
      await p.locator(`.trow:has-text("${TARGETS[8]}") [data-act=toggle]`).first().click();
      await p.locator('[data-act=save]').click();

      // 7. the Sample Map over the researcher's own records
      await act('sampleMap');
      await p.locator('#mapLayer:not([hidden])').waitFor();
      const frame = p.frameLocator('#mapFrame');
      await frame.locator('body').waitFor();
      // One case of one specimen cannot be mapped across specimens, so the map says so rather than
      // drawing anything. Where a map is open the search box takes the marker too.
      if (await frame.locator('#search').isEnabled()) await frame.locator('#search').fill(TAG);
      else assert.match(await frame.locator('#empty').innerText(), /reviewed crosswalk|No sample map yet/,
                        label + ': an empty Sample Map does not say what is missing');
      await frame.locator('body').press('Escape');
      await p.locator('#mapLayer[hidden]').waitFor({state: 'attached'});

      // 8. an export of the case, and 9. the project file
      const project = await save(act('saveProject'));
      assert.ok(project.text.includes(TARGETS[0]) && project.text.includes(PATIENT),
                label + ': the project file does not hold the records that were opened');
      const saved = JSON.parse(project.text);
      const revisions = saved.cases[0].revisions;
      assert.equal(revisions.length, 2, label + ': the project file lost a revision');
      assert.deepEqual(revisions.map(r => r.files[0].name), [FILE_A, FILE_B],
                       label + ': the project file lost the name of a source file');
      assert.deepEqual(revisions.map(r => r.drafts.length), [1, 1],
                       label + ': the project file lost a saved draft');

      // 10. clearing, 11. reopening the project through the file picker the button opens
      await act('clearWorkspace');
      await p.locator('#starters').waitFor();
      await ready();
      assert.equal(await p.locator('#cases .historyItem').count(), 0,
                   label + ': a case was left behind by the clear');
      const [chooser] = await Promise.all([p.waitForEvent('filechooser'), act('openProject')]);
      await chooser.setFiles(project.path);
      await p.locator('#case:not([hidden]) .trow').first().waitFor();
      const back = await p.innerText('#case');
      assert.ok(back.includes(PATIENT), label + ': the reopened project lost the case code');
      assert.equal(await p.locator('.trow').count(), TARGETS.length,
                   label + ': the reopened project lost rows');
      const draftBack = await p.locator('.choices .choice').allInnerTexts();
      assert.ok(draftBack.some(t => t.includes(TARGETS[8])),
                label + ': the reopened project lost the saved draft');
      // The comparison is rebuilt from the reopened revisions, not carried in the file as a result.
      await act('whatChanged');
      await dialog().waitFor();
      const again = await dialog().innerText();
      assert.ok(again.includes(TARGETS[2]) && again.includes(FILE_A) && again.includes(FILE_B),
                label + ': the comparison does not come back with the reopened project');
      await act('close');

      // 12. navigation: Back, Forward and a reload
      await act('home');
      await p.locator('#starters').waitFor();
      if (navigate) {
        await p.goBack().catch(() => {});
        await p.goForward().catch(() => {});
        await p.reload({waitUntil: 'load'});
        await ready();
        await p.locator('#starters').waitFor();
        assert.ok(!(await p.innerText('body')).includes(TAG),
                  label + ': a reload brought the case back into the page');
      } else {
        await act('clearWorkspace').catch(() => {});
        await p.locator('#starters').waitFor();
        await ready();
      }

      return seen.length - started;
    };

    const onlineRequests = await walk('connected');
    ok('the complete workflow runs with the network connected', onlineRequests + ' requests recorded');

    // ---- and the same workflow with the network disconnected ---------------------------------------
    // The page and the engine are already in the tab, as they are for a researcher who disconnects after
    // opening the application; nothing more is fetched from here on.
    await context.setOffline(true);
    const offlineRequests = await walk('disconnected', false);
    ok('the same workflow runs with the network disconnected', offlineRequests + ' requests recorded');

    // ---- reconnecting changes nothing: no request waits for the network to come back ----------------
    const beforeBack = seen.length;
    await context.setOffline(false);
    await p.reload({waitUntil: 'load'});
    await ready();
    await openCase(csv(), FILE_A);
    await p.waitForTimeout(3000);
    const reconnected = seen.slice(beforeBack);
    ok('work continues after the network is reconnected', reconnected.length + ' requests recorded');

    // ================================================================= what the recorder recorded ===
    const marks = [TAG, PATIENT, SPECIMEN, REVIEWER, QUESTION, FILE_A, FILE_B, ODD_EXPRESSION];
    const carried = seen.filter(r => {
      const all = r.method + ' ' + r.url + ' ' + JSON.stringify(r.headers) + ' ' + (r.body || '');
      return marks.some(m => all.includes(m));
    });
    assert.deepEqual(carried.map(r => r.method + ' ' + r.url).slice(0, 5), [],
                     'a request carried researcher case information: ' +
                     JSON.stringify(carried.slice(0, 3)));
    ok('no address, header or request body of any recorded request carries a researcher value',
       seen.length + ' requests inspected, ' + marks.length + ' markers searched');

    // Every destination, and what each one was for. A blob: address is the page's own memory.
    const places = new Map();
    for (const r of seen) {
      if (r.url.startsWith('blob:') || r.url.startsWith('data:')) continue;
      const u = new URL(r.url);
      assert.equal(u.origin, origin, 'a request went somewhere other than this page: ' + r.url);
      assert.ok(u.pathname === '/' || u.pathname === '/favicon.ico' || u.pathname.startsWith('/workspace/'),
                'a request asked for something other than this application\'s own public files: ' + r.url);
      // The only thing allowed after the question mark is the checksum of a public engine file, which
      // is what lets a browser keep it. Anything else in a query string could carry a research value.
      assert.ok(u.search === '' || /^\?v=[0-9a-f]{32}$/.test(u.search),
                'a request carried a query string that was not a published checksum: ' + r.url);
      places.set(u.origin + u.pathname, (places.get(u.origin + u.pathname) || 0) + 1);
    }
    ok('every request went to this application\'s own public files and nowhere else',
       places.size + ' distinct addresses, all on ' + origin);

    // ---- the operational log keeps none of the testing values --------------------------------------
    for (const m of marks)
      assert.ok(!log.includes(m), 'the server log holds a researcher value: ' + m);
    assert.ok(!/\bPT-|\bBX-/.test(log), 'the server log holds a case or specimen code');
    ok('the server log holds no identifier, filename, measurement or question from the run',
       log.length + ' bytes of log inspected');

    assert.deepEqual(problems, [], 'the page reported errors: ' + problems.join(' | '));
    ok('no page error during the connected run, the disconnected run or the reconnection');

    await p.close();

    // ================================================== a browser that does not apply the rule =======
    // Private processing must not begin where the tab cannot be closed off. Here the page's own request
    // to apply the rule is dropped on the way to the browser, exactly as a browser that ignored it
    // would behave, and the application must refuse to open research records at all.
    const weak = await browser.newContext({viewport: {width: 1280, height: 800}});
    await weak.addInitScript(() => {
      const append = Element.prototype.append;
      const isRule = n => n && n.tagName === 'META' &&
        (n.getAttribute('http-equiv') || '').toLowerCase() === 'content-security-policy';
      Element.prototype.append = function (...nodes) {return append.apply(this, nodes.filter(n => !isRule(n)))};
    });
    const w = await weak.newPage();
    w.setDefaultTimeout(180000);
    await w.goto(origin + '/', {waitUntil: 'load'});
    await w.locator('#engine.failed').waitFor();
    const refusalText = await w.innerText('#engine');
    assert.match(refusalText, /rule that keeps your files inside this tab/,
                 'the refusal does not say why private processing will not start: ' + refusalText);
    assert.equal(await w.locator('#openData').isDisabled(), true,
                 'Open my data is still offered in a browser that does not apply the rule');
    const stopped = await w.evaluate(() => ({ready: !!window.HELIOS_HOST.engineReady,
                                             error: window.HELIOS_HOST.engineError || ''}));
    assert.equal(stopped.ready, false, 'the engine reported itself ready without the rule');
    assert.match(stopped.error, /will\s+not open research records/);
    await weak.close();
    ok('a browser that does not apply the rule is refused, with the reason, and cannot open data',
       refusalText.split('\n')[0]);

    console.log('\n' + checks.length + ' checks passed');
  } catch (error) {
    console.error('\nFAILED: ' + (error && error.message));
    console.error(error);
    process.exitCode = 1;
  } finally {
    if (browser) await browser.close();
    await stop();
    if (work) fs.rmSync(work, {recursive: true, force: true});
  }
})();
