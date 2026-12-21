// node tests/browser_multi_specimen.cjs PYTHON [PORT]
//
// One researcher's case across three specimens, from three ordinary coded registry files to a saved
// project that is opened again — all of it through the application, with nothing edited by hand.
//
// It exists because two things were never covered. The reviewed crosswalk that a Sample Map needs could
// only be supplied as a JSON file the researcher wrote themselves, and the project file was saved and
// read as a file rather than reopened through the application. Both are driven here: the review is
// completed in the form the page offers, and the project is reopened through the file picker.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {spawn} = require('node:child_process');
const {chromium} = require('playwright');

const [python = 'python', port = '8968'] = process.argv.slice(2);
const root = path.resolve(__dirname, '..');
const origin = 'http://127.0.0.1:' + port;
const checks = [];
const ok = (name, detail) => {checks.push(name); console.log('ok  ' + name + (detail ? '  — ' + detail : ''))};
// A message the page writes in answer to a click appears a tick later, so wait for it rather than read an
// empty element and call the refusal missing.
const textMatching = async (locator, re, label, ms = 10000) => {
  const until = Date.now() + ms;
  let seen = '';
  for (;;) {
    seen = await locator.innerText().catch(() => '');
    if (re.test(seen) || Date.now() > until) break;
    await new Promise(r => setTimeout(r, 100));
  }
  assert.match(seen, re, label);
  return seen;
};
let server, browser, log = '', work = '';

// ---- the researcher's own records: ordinary laboratory codes, no marker, no prefix ------------------
const PATIENT = 'RW-2291';
const SPECIMENS = ['RW-2291-T1', 'RW-2291-T2', 'RW-2291-T3'];
const TIME_POINT = 'pre-vaccine';
const REVIEWER = 'MK-REVIEW-2';
const LABEL = 'RW-2291-CASE';
// Twelve targets, each on one allele in every specimen, with what the reviewer will call them.
const TARGETS = [
  ['NEO-001', 'HLA-A*02:01', 'KRAS G12D 9-mer'],
  ['NEO-002', 'HLA-A*02:01', 'TP53 R175H 9-mer'],
  ['NEO-003', 'HLA-B*07:02', 'CTNNB1 S37F 10-mer'],
  ['NEO-004', 'HLA-A*01:01', 'IDH1 R132H 9-mer'],
  ['NEO-005', 'HLA-B*07:02', 'PIK3CA E545K 10-mer'],
  ['NEO-006', 'HLA-A*02:01', 'EGFR L858R 9-mer'],
  ['NEO-007', 'HLA-A*03:01', 'NRAS Q61K 9-mer'],
  ['NEO-008', 'HLA-B*44:02', 'BRAF V600E 10-mer'],
  ['NEO-009', 'HLA-A*02:01', 'SF3B1 K700E 9-mer'],
  ['NEO-010', 'HLA-A*11:01', 'FBXW7 R465C 9-mer'],
  ['NEO-011', 'HLA-B*07:02', 'ARID1A Q456X 10-mer'],
  ['NEO-012', 'HLA-A*02:01', 'RNF43 G659V 9-mer'],
];
// What each specimen reported for each target: yes, no, or nothing at all.
const REPORTED = [
  ['yes', 'no', 'yes', '', 'no', 'yes', '', 'yes', 'no', 'yes', '', 'no'],
  ['no', 'no', 'yes', 'yes', '', 'yes', 'no', '', 'no', 'yes', 'yes', ''],
  ['', 'yes', 'yes', 'no', 'no', '', 'yes', 'yes', '', 'no', '', 'yes'],
];
const COLUMNS = ['candidate_id', 'patient', 'specimen', 'mhc_allele', 'predicted_binding_nm',
                 'tumor_expression', 'tumor_expression_units', 'gene_expressed', 'displayed',
                 'hla_class', 'assay', 'peptide_ifn_gamma', 't_cell_source', 'peptide_assay'];
const csv = which => [COLUMNS.join(','), ...TARGETS.map(([id, allele], i) => {
  const call = REPORTED[which][i];
  return [id, PATIENT, SPECIMENS[which], allele, 22 + i * 13 + which, 140 - i * 9, 'TPM',
          call || '', call || '', allele.startsWith('HLA-A') ? 'I' : 'I',
          call ? 'mass spectrometry' : '',
          call === 'yes' ? 'positive' : call === 'no' ? 'negative' : '',
          call ? 'tumor_infiltrating' : '', call ? 'IFN-gamma ELISpot' : ''].join(',');
})].join('\n') + '\n';
const fileName = which => 'registry-' + SPECIMENS[which] + '.csv';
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
    work = fs.mkdtempSync(path.join(os.tmpdir(), 'helios-multi-'));
    browser = await chromium.launch({headless: true});
    const context = await browser.newContext({viewport: {width: 1440, height: 980}, acceptDownloads: true});
    const p = await context.newPage();
    p.setDefaultTimeout(45000);
    const problems = [], sent = [];
    p.on('pageerror', e => problems.push('pageerror: ' + e));
    p.on('console', m => {
      if (m.type() === 'error' && !/Content Security Policy|Refused to connect|status of 4\d\d|sendBeacon/.test(m.text()))
        problems.push('console: ' + m.text());
    });
    p.on('request', r => {if (!r.url().startsWith('blob:')) sent.push(r.method() + ' ' + new URL(r.url()).pathname)});
    p.on('dialog', d => d.accept());
    const shots = process.env.SHOTS || '';
    const shot = async name => {
      if (!shots) return;
      fs.mkdirSync(shots, {recursive: true});
      await p.screenshot({path: path.join(shots, name + '.png'), fullPage: false, scale: 'css'});
    };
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
    const frame = () => p.frameLocator('#mapFrame');
    const openMap = async () => {
      await act('sampleMap');
      await p.locator('#mapLayer:not([hidden])').waitFor();
      await frame().locator('body').waitFor();
    };
    const closeMap = async () => {
      // Escape inside the frame closes an open dialog first, as it does for a researcher.
      if (await frame().locator('#dialog[open]').count()) await frame().locator('#close').click();
      await frame().locator('body').press('Escape');
      await p.locator('#mapLayer[hidden]').waitFor({state: 'attached'});
    };

    await p.goto(origin + '/', {waitUntil: 'load'});
    await ready();

    // ---- 1. three specimens, each opened as its own case from its own file ------------------------
    for (let which = 0; which < SPECIMENS.length; which++) {
      if (which) {
        await act('home');
        await p.locator('#starters').waitFor();
      }
      await p.setInputFiles('#upload', give(csv(which), fileName(which)));
      await dialog().waitFor();
      const review = await p.innerText('#content');
      assert.ok(review.includes(PATIENT) && review.includes(SPECIMENS[which]),
                'the review names the codes in the file: ' + review.slice(0, 120));
      await act('openCase');
      const consent = p.getByText('Confirm that you are authorized to work with these records here.').first();
      if (await consent.count()) {await p.check('#pv-agree'); await act('openCase')}
      await p.locator('#case:not([hidden]) .trow').first().waitFor();
      assert.equal(await p.locator('.trow').count(), TARGETS.length,
                   SPECIMENS[which] + ': every row of the file is listed');
    }
    assert.equal(await p.locator('#cases .historyItem').count(), SPECIMENS.length,
                 'all three specimens are in the workspace at once');
    await shot('01-three-specimens');
    ok('three specimens of one case open as three cases from three registry files',
       SPECIMENS.join(', '));

    // ---- 2. the map says what is missing, and the review is completed in the page -----------------
    await openMap();
    assert.match(await frame().locator('#empty').innerText(), /No sample map yet/,
                 'an empty map explains itself instead of drawing something');
    await frame().locator('#start-link').click();
    await frame().locator('#cw-form #cw-link').waitFor();
    // Every specimen, every target and the HLA the cases hold are already in the form.
    const listed = await frame().locator('#cw-form dd').allInnerTexts();
    assert.equal(listed.length, SPECIMENS.length, 'the form lists each specimen being linked');
    for (const s of SPECIMENS)
      assert.ok((await frame().locator('#cw-form dl').innerText()).includes(s), 'the form names ' + s);
    // The form lists the targets in the order the cases hold them, which is not the order of the file.
    const shown = await frame().locator('#cw-form .cwrow > b').allInnerTexts();
    assert.deepEqual([...shown].sort(), TARGETS.map(t => t[0]).sort(),
                     'the form lists every target of the cases, once');
    const alleles = await frame().locator('#cw-form [data-presentation]').evaluateAll(
      els => els.map(el => el.value));
    assert.deepEqual(alleles, shown.map(id => (TARGETS.find(t => t[0] === id) || [])[1]),
                     'the form carries the HLA label each case already holds, beside its own target');
    await shot('02-crosswalk-form');

    // Refused first, to show the review is required and not a formality.
    await frame().locator('#cw-link').click();
    await textMatching(frame().locator('#cw-err'), /label|identity|reviewer|confirm/i,
                       'an unsigned, unnamed review is refused with the reason');
    assert.ok(await frame().locator('#empty').isVisible(), 'and nothing was linked');

    await frame().locator('#cw-label').fill(LABEL);
    // These registries carry no time point of their own, so the review has to state it once, for every
    // specimen. A record with no time point is refused: records can only be compared at the same one.
    assert.equal(await frame().locator('#cw-time').inputValue(), '',
                 'the time point is empty because the files do not state one');
    await frame().locator('#cw-time').fill(TIME_POINT);
    for (let i = 0; i < shown.length; i++)
      await frame().locator(`[data-identity="${i}"]`).fill(
        (TARGETS.find(t => t[0] === shown[i]) || [])[2]);
    await frame().locator('#cw-by').fill(REVIEWER);
    await frame().locator('#cw-ok').check();
    await frame().locator('#cw-link').click();
    await frame().locator('#matrix tr').first().waitFor();
    ok('the reviewed crosswalk is completed in the form the page offers, with no JSON edited by hand',
       LABEL + ' reviewed by ' + REVIEWER);

    // ---- 3. the map holds the researcher's own records, all three specimens -----------------------
    const header = await frame().locator('#case-label').innerText();
    assert.ok(header.includes(LABEL) && header.includes('3 samples') && header.includes('12 targets'),
              'the map names the case, its specimens and its targets: ' + header);
    assert.equal(await frame().locator('#data-tag').innerText(), 'Research records');
    assert.equal(await frame().locator('#columns th').count(), SPECIMENS.length + 1,
                 'one column per specimen');
    assert.equal(await frame().locator('#matrix tr').count(), TARGETS.length,
                 'one row per target');
    await shot('03-sample-map');
    ok('the map opens over the three specimens with every target of the case',
       header.replace(/\s+/g, ' '));

    // ---- 4. the three measurements, and the source behind one reported value ----------------------
    const seenTitles = [];
    for (const m of [0, 1, 2]) {
      await frame().locator(`#modes button[data-mode="${m}"]`).click();
      await p.waitForTimeout(80);
      seenTitles.push((await frame().locator(`#modes button[data-mode="${m}"]`).innerText()).trim());
      assert.equal(await frame().locator('#matrix tr').count(), TARGETS.length,
                   'measurement ' + m + ' redraws every target');
    }
    assert.equal(seenTitles.length, 3, 'three measurements: ' + seenTitles.join(' | '));
    await frame().locator('#modes button[data-mode="1"]').click();
    const firstTarget = (await frame().locator('#matrix button.target').first().innerText()).trim();
    const identityOf = id => (TARGETS.find(t => t[0] === id) || [])[2];
    await frame().locator('#matrix td button.tile').first().click();
    await frame().locator('#dialog[open]').waitFor();
    const source = await frame().locator('#dialog-body').innerText();
    assert.ok(source.includes(identityOf(firstTarget)),
              'the source detail names what the reviewer said ' + firstTarget + ' is');
    // A linked case carries its own provenance: the map names the record and the revision it read, and
    // the file and row behind the value are in that case's evidence detail in Studio, checked below.
    assert.match(source, /Record \d+/, 'the map names the record the value was read from');
    assert.match(source, /revision/i, 'and the revision of that record');
    await shot('04-source-row');
    await frame().locator('#close').click();
    await closeMap();
    await p.locator('#cases .historyItem').first().click();
    await p.locator('#case:not([hidden]) .trow').first().waitFor();
    await p.locator('.trow').first().click();
    await dialog().waitFor();
    const behind = await dialog().innerText();
    assert.ok(SPECIMENS.some((s, i) => behind.includes(fileName(i))),
              'the case names the registry file the value came from: ' + behind.slice(0, 160));
    assert.match(behind, /row \d+/i, 'and the row inside it');
    await act('close');
    await openMap();
    await frame().locator('#matrix tr').first().waitFor();
    ok('every measurement redraws; a value names its identity and record in the map, and its file and ' +
       'row in the case', seenTitles.join(' · '));

    // ---- 5. a baseline, a draft and the comparison between them -----------------------------------
    const pick = id => frame().locator(`#matrix button.target[data-target="${id}"]`).click();
    const mapState = () => p.evaluate(() => {
      const w = document.getElementById('mapFrame').contentWindow;
      return w.HELIOS_MAP_STATE();
    });
    // Each tick redraws the matrix, so wait for the draft itself to change before the next one: a click
    // that lands on a button the redraw has already replaced is lost, and the draft is then short a target.
    const setInDraft = async (id, wanted) => {
      for (let attempt = 0; attempt < 3; attempt++) {
        if ((await mapState()).draft.includes(id) === wanted) return;
        await pick(id);
        for (let i = 0; i < 40; i++) {
          if ((await mapState()).draft.includes(id) === wanted) return;
          await p.waitForTimeout(50);
        }
      }
      assert.fail('the target ' + id + (wanted ? ' could not be ticked' : ' could not be unticked'));
    };
    const first3 = [TARGETS[0][0], TARGETS[2][0], TARGETS[5][0]];
    // Start from whatever the draft holds now and end with exactly these three, the way a researcher
    // ticking targets does: a target already in the draft is left alone, anything else is taken out.
    for (const id of (await mapState()).draft) if (!first3.includes(id)) await setInDraft(id, false);
    for (const id of first3) await setInDraft(id, true);
    assert.deepEqual((await mapState()).draft.sort(), [...first3].sort(),
                     'the three chosen targets are the draft');
    await frame().locator('#reference').click();                   // this draft becomes the baseline
    await setInDraft(TARGETS[5][0], false);                        // one target out
    await setInDraft(TARGETS[9][0], true);                         // another in
    const state = await mapState();
    assert.equal(state.base.length, 3, 'the baseline holds the three targets it was taken from');
    assert.equal(state.draft.length, 3, 'and the draft still holds three');
    assert.notDeepEqual(state.base, state.draft, 'the draft has moved away from the baseline');
    const panel = await frame().locator('#picks').innerText();
    assert.ok(panel.length > 20, 'the panel compares the two drafts: ' + panel.slice(0, 120));
    await shot('05-compare-drafts');
    ok('a baseline is taken from a draft and the two are compared in the page',
       state.base.join(', ') + '  →  ' + state.draft.join(', '));

    // ---- 6. the map draft is saved, and the audit table is exported -------------------------------
    await frame().locator('#save').click();
    await p.waitForTimeout(300);
    const audit = await save(frame().locator('#export').click().then(
      () => frame().locator('#csv').click()));
    const lines = audit.text.trim().split('\n');
    assert.ok(lines.length > TARGETS.length, 'the audit table holds every target: ' + lines.length + ' lines');
    for (const [id] of TARGETS) assert.ok(audit.text.includes(id), 'the table names ' + id);
    for (const s of SPECIMENS) assert.ok(audit.text.includes(s), 'the table names ' + s);
    assert.ok(audit.text.includes(REVIEWER) || audit.text.includes(LABEL),
              'and says which reviewed case it is');
    ok('the saved draft and the audit table carry the researcher\'s own codes', audit.name);

    // ---- 7. the whole project, saved, cleared and reopened through the file picker ----------------
    await closeMap();
    const project = await save(act('saveProject'));
    const body = JSON.parse(project.text);
    assert.equal(body.cases.length, SPECIMENS.length, 'the project holds all three cases');
    assert.equal(body.maps.length, 1, 'and the sample map');
    assert.ok(body.maps[0].drafts.length >= 1, 'and the draft saved on that map');

    await act('clearWorkspace');
    await p.locator('#starters').waitFor();
    await ready();
    assert.equal(await p.locator('#cases .historyItem').count(), 0, 'the workspace is empty');
    await openMap();
    assert.match(await frame().locator('#empty').innerText(), /No sample map yet/,
                 'and so is the map');
    await closeMap();

    const [chooser] = await Promise.all([p.waitForEvent('filechooser'), act('openProject')]);
    await chooser.setFiles(project.path);
    await p.waitForFunction(n => document.querySelectorAll('#cases .historyItem').length === n,
                            SPECIMENS.length, {timeout: 60000});
    assert.equal(await p.locator('#cases .historyItem').count(), SPECIMENS.length,
                 'all three cases come back');
    await shot('06-reopened');
    ok('the project file saves three cases and a sample map, and is reopened through the file picker',
       project.name);

    // ---- 8. everything in the reopened project is the case that was saved -------------------------
    await p.locator('#cases .historyItem').first().click();
    await p.locator('#case:not([hidden]) .trow').first().waitFor();
    const reopened = await p.innerText('#case');
    assert.ok(reopened.includes(PATIENT), 'the reopened case carries its patient code');
    assert.equal(await p.locator('.trow').count(), TARGETS.length, 'and every row');
    await openMap();
    await frame().locator('#matrix tr').first().waitFor();
    const back = await frame().locator('#case-label').innerText();
    assert.ok(back.includes(LABEL) && back.includes('3 samples'),
              'the reopened map is the same reviewed case: ' + back);
    assert.equal(await frame().locator('#matrix tr').count(), TARGETS.length,
                 'with every target drawn again');
    const after = await p.evaluate(() => {
      const w = document.getElementById('mapFrame').contentWindow;
      return w.HELIOS_MAP_STATE();
    });
    assert.deepEqual([after.base, after.draft], [state.base, state.draft],
                     'and the baseline and draft exactly as they were saved');
    const detail = await frame().locator('#matrix td button.tile').first().click()
      .then(() => frame().locator('#dialog[open]').waitFor())
      .then(() => frame().locator('#dialog-body').innerText());
    assert.ok(TARGETS.some(t => detail.includes(t[2])),
              'the reviewer\'s identity survived the round trip: ' + detail.slice(0, 160));
    assert.match(detail, /Record \d+/, 'and so did the record each value was read from');
    await frame().locator('#close').click();
    await closeMap();
    ok('every record, draft, revision, comparison and source is the one that was saved',
       back.replace(/\s+/g, ' '));

    // ---- 9. nothing left this computer, and the server log holds none of it -----------------------
    const out = sent.filter(r => !/^GET \/(workspace\/)?[\w.\-]*$/.test(r));
    assert.deepEqual(out, [], 'a request left the tab: ' + out.join(', '));
    assert.equal((await context.cookies()).length, 0, 'the workspace sets no cookie');
    for (const code of [PATIENT, ...SPECIMENS, REVIEWER, LABEL, 'NEO-001'])
      assert.ok(!log.includes(code), 'the server log holds ' + code);
    assert.deepEqual(problems, [], 'the page reported errors: ' + problems.join(' | '));
    ok('no request, cookie or log line carried any of it off this computer',
       sent.length + ' requests, all for the application\'s own files');

    console.log('\nPASS ' + checks.length + ' checks. The researcher\'s own records; nothing here ' +
                'measures research accuracy.');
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
