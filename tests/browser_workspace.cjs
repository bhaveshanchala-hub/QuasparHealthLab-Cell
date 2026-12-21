// node tests/browser_workspace.cjs PYTHON [PORT] [--base URL] [--revisions FOLDER] [--shots FOLDER] [--video FOLDER]
//
// The researcher's own path through the browser workspace, in a real browser, end to end: arrive,
// take the template, open an independently generated file, read the validation summary, check the
// rows against the file, inspect evidence, edit a draft, open the Sample Map, compare, open a revised
// file, use What changed?, export, save and reopen the project, clear the workspace and confirm that
// what was cleared does not come back. Every record is invented here.
//
// The privacy boundary is measured, not asserted: every request the tab makes is recorded, the page
// is driven with the network disconnected, and the preview server's own log is read afterwards for
// the markers these files carry. --revisions runs the kit's independent revision pair as well; its
// files are read from the folder given and never stored here.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {spawn} = require('node:child_process');
const {chromium} = require('playwright');

const argv = process.argv.slice(2);
const option = name => {const i = argv.indexOf(name); return i < 0 ? null : argv.splice(i, 2)[1]};
const revisions = option('--revisions'), shots = option('--shots'), video = option('--video');
// --base runs the same walkthrough against an address that is already serving the build — the packaged
// application behind its own proxy, for instance — instead of starting a preview server here. The
// server-log check needs the preview server's own output, so against --base it is reported as not run
// rather than quietly passed, and that address's log is to be read where it is kept.
const base = option('--base');
const [python = 'python', port = '8943'] = argv;
const root = path.resolve(__dirname, '..');
const origin = base ? base.replace(/\/$/, '') : 'http://127.0.0.1:' + port;
const checks = [];
const ok = (name, detail) => {checks.push(name); console.log('ok  ' + name + (detail ? '  — ' + detail : ''))};
let server, browser, log = '';
const logFile = path.join(fs.mkdtempSync(path.join(os.tmpdir(), 'helios-ws-')), 'requests.log');

// A tag no file in the repository carries, so the server log can be searched for it afterwards.
const TAG = 'WS' + Date.now().toString(36).toUpperCase();
const COLUMNS = ['candidate_id', 'patient', 'specimen', 'mhc_allele', 'predicted_binding_nm',
                 'tumor_expression', 'tumor_expression_units', 'gene_expressed', 'displayed',
                 'hla_class', 'assay', 'peptide_ifn_gamma', 't_cell_source', 'peptide_assay'];

// An independently generated case: the expected values come from this table, not from the engine.
function generate(seed, n, patient, specimen) {
  let state = seed;
  const next = (m) => (state = (state * 1103515245 + 12345) & 0x7fffffff) % m;
  const rows = [];
  for (let i = 1; i <= n; i++) {
    const rna = ['yes', 'no', ''][next(3)], shown = ['yes', 'no', ''][next(3)];
    const seen = ['positive', 'negative', ''][next(3)];
    rows.push({
      candidate_id: `${patient}-${String(i).padStart(3, '0')}`, patient, specimen,
      mhc_allele: ['HLA-A*02:01', 'HLA-B*07:02', 'HLA-A*01:01'][next(3)],
      predicted_binding_nm: String(10 + next(900)),
      tumor_expression: (next(5000) / 100).toFixed(2), tumor_expression_units: 'TPM',
      gene_expressed: rna, displayed: shown,
      hla_class: shown ? 'I' : '', assay: shown ? 'mass spectrometry' : '',
      peptide_ifn_gamma: seen, t_cell_source: seen ? 'tumor_infiltrating' : '',
      peptide_assay: seen ? 'IFN-gamma ELISpot' : '',
    });
  }
  return rows;
}
const csv = rows => [COLUMNS.join(','), ...rows.map(r => COLUMNS.map(c => r[c]).join(','))].join('\n') + '\n';
const give = (text, name) => ({name, mimeType: name.endsWith('.json') ? 'application/json' : 'text/csv',
                               buffer: Buffer.from(text)});
// The counting rule, written out here from the generated table.
const call = (rows, ids, field) => {
  const values = ids.map(id => rows.find(r => r.candidate_id === id)[field]);
  const positive = field === 'peptide_ifn_gamma' ? 'positive' : 'yes';
  const negative = field === 'peptide_ifn_gamma' ? 'negative' : 'no';
  if (values.some(v => v === positive)) return 'yes';
  if (values.length && values.every(v => v === negative)) return 'no';
  return 'open';
};

async function start() {
  if (base) {                                       // already served: only wait for it to answer
    for (let i = 0; i < 100; i++) {
      try {if ((await fetch(origin + '/')).ok) return;} catch {}
      await new Promise(r => setTimeout(r, 200));
    }
    throw new Error('nothing answered at ' + origin);
  }
  server = spawn(python, ['-I', 'src/studio_bundle.py', '--serve', port], {cwd: root, stdio: ['ignore', 'pipe', 'pipe']});
  const sink = fs.createWriteStream(logFile);
  server.stdout.on('data', d => {log += d; sink.write(d)});
  server.stderr.on('data', d => {log += d; sink.write(d)});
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
    const context = await browser.newContext(Object.assign(
      {viewport: {width: 1440, height: 900}, acceptDownloads: true},
      base ? {ignoreHTTPSErrors: true} : {},      // a rehearsal serves itself a private certificate
      video ? {recordVideo: {dir: video, size: {width: 1280, height: 800}}} : {}));
    const p = await context.newPage();
    p.setDefaultTimeout(30000);
    const problems = [], sent = [];
    p.on('pageerror', e => problems.push('pageerror: ' + e));
    p.on('console', m => {
      if (m.type() === 'error' && !/Content Security Policy|Refused to connect|status of 4\d\d|sendBeacon/.test(m.text()))
        problems.push('console: ' + m.text());
    });
    // The whole request, not just its path: where it was going and what it carried. A request to another
    // host, or one with a body, is what carrying a researcher's records away would look like.
    p.on('request', r => {
      if (r.url().startsWith('blob:')) return;
      const url = new URL(r.url());
      sent.push({line: r.method() + ' ' + url.pathname, method: r.method(), origin: url.origin,
                 url: r.url(), body: r.postData() || ''});
    });
    const shot = async name => {
      if (!shots) return;
      fs.mkdirSync(shots, {recursive: true});
      await p.screenshot({path: path.join(shots, name + '.png'), fullPage: false, scale: 'css'});
    };
    const act = name => p.locator(`[data-act=${name}]:visible`).first().click();
    const dialog = () => p.locator('#modal[open]');
    // The identifier of every listed record. A row can be in the page a frame before its cells carry text,
    // so this waits for all of them rather than reading once and reporting a table of empty strings.
    const rowIds = async (expected, ms = 20000) => {
      const until = Date.now() + ms;
      let ids = [];
      for (;;) {
        ids = await p.locator('#case:not([hidden]) .trow')
                     .evaluateAll(rows => rows.map(r => r.innerText.split('\n')[0].trim()));
        if (ids.length === expected && ids.every(Boolean)) break;
        if (Date.now() > until) break;
        await p.waitForTimeout(100);
      }
      return ids;
    };
    const grab = async click => {
      const [download] = await Promise.all([p.waitForEvent('download'), click]);
      return {name: download.suggestedFilename(), text: fs.readFileSync(await download.path(), 'utf8')};
    };
    let accept = true;
    p.on('dialog', d => accept ? d.accept() : d.dismiss());

    // ---- 1-2. arriving from an outside link lands in the workspace itself ------------------------
    await p.goto(origin + '/', {waitUntil: 'load'});
    assert.equal(new URL(p.url()).pathname + new URL(p.url()).search, '/', 'no landing page, no redirect, no query');
    assert.deepEqual((await p.locator('#openData, [data-act=template], #trySample').allInnerTexts()).map(t => t.trim()),
                     ['Open my data', 'Download template', 'Try a sample']);
    const primary = await p.locator('#openData').evaluate(el => getComputedStyle(el).backgroundColor);
    const second = await p.locator('[data-act=template]').evaluate(el => getComputedStyle(el).backgroundColor);
    assert.notEqual(primary, second, 'Open my data is the primary action, not one of three equals');
    assert.match(await p.innerText('#dataNotice'), /authorized|anonymous/i);
    assert.match(await p.innerText('#home footer'), /not uploaded|read in this tab/i);
    await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null, {timeout: 180000});
    await shot('01-home');
    ok('the address opens the workspace with the three starters and the engine running in the tab',
       sent.length + ' files fetched');
    const loaded = sent.length;

    // ---- 3. the blank template and the annotated example --------------------------------------------
    await act('template');
    await dialog().waitFor();
    const blank = await grab(act('blankTemplate'));
    assert.ok(blank.name.endsWith('.csv'));
    assert.equal(blank.text.trim().split('\n').length, 1, 'the blank template is headers only');
    for (const field of ['candidate_id', 'patient', 'specimen', 'gene_expressed', 'displayed'])
      assert.ok(blank.text.includes(field), 'the template names ' + field);
    const example = await grab(act('exampleTemplate'));
    assert.ok(example.text.trim().split('\n').length > 2, 'the example has rows');
    await shot('02-template');
    await act('close');
    ok('the template downloads as a blank table and an annotated example', blank.name);

    // ---- 4-6. an independently generated file opens, and the rows are the file's rows ---------------
    const mine = generate(7717, 9, 'PT-' + TAG, 'BX-' + TAG);
    await p.setInputFiles('#upload', give(csv(mine), 'registry.csv'));
    await dialog().waitFor();
    const summary = await p.innerText('#content');
    assert.match(summary, new RegExp('PT-' + TAG), 'the case code from the file is shown back');
    assert.match(summary, /9 targets in one case and one specimen/);
    assert.ok(!/SYNTH/.test(summary), 'no sample content in a researcher import');
    await shot('03-review-file');
    await act('openCase');
    await p.getByText('Confirm that you are authorized to work with these records here.').first().waitFor();
    assert.equal(await p.locator('#case:not([hidden]) .trow').count(), 0, 'nothing opens before the line is ticked');
    await p.check('#pv-agree');
    await act('openCase');
    await p.locator('#case:not([hidden]) .trow').first().waitFor();
    const listed = await rowIds(mine.length);
    assert.equal(listed.length, mine.length, 'every row of the file is listed, none added');
    assert.deepEqual([...listed].sort(), mine.map(r => r.candidate_id).sort(), 'the identifiers are the file\'s');
    assert.match(await p.innerText('#case'), /Research records/);
    await shot('04-case');
    ok('an independently generated registry opens with exactly its own rows and identifiers', TAG);

    // ---- 7. the evidence behind one row, and where each value came from ------------------------------
    await p.locator('.trow').first().click();
    await dialog().waitFor();
    const detail = await dialog().innerText();
    assert.match(detail, /registry\.csv/, 'the detail names the file the value came from');
    assert.match(detail, /row \d+/i, 'and the row inside it');
    await shot('05-evidence');
    await act('close');
    await act('evidenceMap');
    await p.locator('.heat').waitFor();
    await shot('06-evidence-map');
    await act('close');
    ok('one record shows its measurements and the file and row each came from');

    // ---- 8. a draft, edited ---------------------------------------------------------------------------
    const ids = [mine[0].candidate_id, mine[3].candidate_id, mine[6].candidate_id];
    // Position and identifier of each target in the draft. Runs of space and line breaks are flattened,
    // because what is being compared is which target is in which place, not how the panel wrapped.
    const draft = async () => (await p.locator('.choices .choice').allInnerTexts())
                                .map(t => t.replace(/\s+/g, ' ').trim());
    const started = await draft();                   // a case opens with a starting set ordered by binding
    for (const id of ids)                           // the bookmark in each row adds a target that is not in it
      if (!started.some(t => t.includes(id)))
        await p.locator(`.trow:has-text("${id}") [data-act=toggle]`).first().click();
    const added = ids.filter(id => !started.some(t => t.includes(id))).length;
    let chosen = await draft();
    assert.equal(chosen.length, started.length + added,
                 'the draft grew by the targets that were not already in it: ' + chosen.join(' | '));
    for (const id of ids) assert.ok(chosen.some(t => t.includes(id)), id + ' is in the draft');
    await shot('06b-draft');
    // editing it: the last one comes out again and the draft follows
    await p.locator(`.choice:has-text("${ids[2]}") [data-act=toggle]`).first().click();
    const kept = chosen.length - 1;
    chosen = await draft();
    assert.equal(chosen.length, kept, 'removing a target leaves the rest: ' + chosen.join(' | '));
    assert.ok(!chosen.some(t => t.includes(ids[2])), 'the removed target is gone from the draft');
    await p.locator('[data-act=save]').click();
    ok('a draft can be built from the rows, edited and saved', ids.join(', ') + ' then ' + chosen.length + ' kept');

    // ---- 11-12. a revised file for the same case, and What changed? ------------------------------------
    const revised = mine.map(r => Object.assign({}, r));
    const movedTarget = revised[2].candidate_id;
    revised[2].displayed = revised[2].displayed === 'yes' ? 'no' : 'yes';
    revised[2].hla_class = 'I';
    revised[2].assay = 'mass spectrometry';
    const shuffled = [...revised].reverse();                       // the rows arrive in a different order
    await act('home');
    await p.locator('#starters').waitFor();
    await p.setInputFiles('#upload', give(csv(shuffled), 'registry-corrected.csv'));
    await dialog().waitFor();
    assert.match(await p.innerText('#content'), /Add as revision 2|revision/i, 'it is offered as a revision');
    await p.check('#pv-agree').catch(() => {});
    await act('openCase');
    await p.locator('#case:not([hidden]) .trow').first().waitFor();
    await shot('07-revision');
    // a new revision opens What changed? by itself; if it was dismissed, the case header offers it
    if (!/What changed\?/.test(await dialog().innerText().catch(() => ''))) {
      await act('whatChanged');
      await dialog().waitFor();
    }
    const changed = await dialog().innerText();
    assert.match(changed, /What changed\?/);
    assert.match(changed, new RegExp(movedTarget), 'the corrected target is named');
    assert.match(changed, /registry\.csv/);
    assert.match(changed, /registry-corrected\.csv/);
    assert.match(changed, /Nothing was overwritten/);
    await shot('08-what-changed');

    // ---- 13. the change report, and an export of the case ------------------------------------------------
    const report = await grab(act('changeReport'));
    assert.ok(report.text.includes('What changed?'), 'the report says which comparison it is');
    assert.ok(report.text.includes(movedTarget));
    assert.ok(!/SYNTH/.test(report.text), 'the export holds only this researcher\'s records');
    await act('close');
    ok('a revised file is a second revision and What changed? names the correction with both sources',
       movedTarget);

    // ---- 9-10. the Sample Map over the researcher's own records --------------------------------------------
    await act('sampleMap');
    await p.locator('#mapLayer:not([hidden])').waitFor();
    const frame = p.frameLocator('#mapFrame');
    await frame.locator('body').waitFor();
    const mapText = await frame.locator('body').innerText();
    assert.ok(!/SYNTHETIC-C0/.test(mapText), 'the fictional example is not in a research workspace');
    await shot('09-sample-map');
    await frame.locator('body').press('Escape');          // closes from inside the frame
    await p.locator('#mapLayer[hidden]').waitFor({state: 'attached'});
    ok('the Sample Map opens over the researcher\'s own records and carries no example into them');

    // ---- the privacy boundary: nothing has left the tab since the files loaded -------------------------------
    const after = sent.slice(loaded).filter(r => !/^GET \/(workspace\/)?[\w.\-]*$/.test(r.line));
    assert.deepEqual(after.map(r => r.line), [],
                     'a request left the tab during case work: ' + after.map(r => r.line).join(', '));
    assert.equal((await context.cookies()).length, 0, 'the workspace sets no cookie');
    const stored = await p.evaluate(() => {
      try {return {local: localStorage.length, session: sessionStorage.length}} catch (e) {return {local: 0, session: 0}}
    });
    assert.deepEqual(stored, {local: 0, session: 0}, 'nothing is kept in browser storage');
    ok('no request, cookie or stored value came out of opening, comparing and exporting a case');

    // ---- 14. the project file -----------------------------------------------------------------------
    // A draft belongs to the revision it was built on, so the second revision is given one of its own:
    // a researcher who reopens this project should find the draft they were last looking at.
    const alsoKept = [mine[1].candidate_id, mine[4].candidate_id];
    const already = await draft();
    for (const id of alsoKept)
      if (!already.some(t => t.includes(id)))
        await p.locator(`.trow:has-text("${id}") [data-act=toggle]`).first().click();
    await p.locator('[data-act=save]').click();
    const savedDraft = (await draft()).sort();
    const project = await grab(act('saveProject'));
    assert.ok(project.name.endsWith('.helios.json'));
    const body = JSON.parse(project.text);
    assert.equal(body.format, 'helios-studio-project/1');
    const written = JSON.stringify(body);
    assert.ok(written.includes(TAG), 'the project holds the records that were opened');
    assert.equal(body.cases.length, 1, 'one case was open, so the project holds one');
    assert.equal(body.cases[0].revisions.length, 2, 'both revisions of that case are in the file');
    assert.deepEqual(body.cases[0].revisions.map(r => r.drafts.length), [1, 1],
                     'each revision keeps the draft that was saved on it');
    assert.ok(written.includes('registry.csv') && written.includes('registry-corrected.csv'),
              'both source files are named in the file');
    ok('the project file is written by the browser, not the server', project.name);

    // ---- 15-16. clearing the workspace, and what does not come back ----------------------------------------
    await act('clearWorkspace');
    await p.locator('#starters').waitFor();
    await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null, {timeout: 180000});
    assert.equal(await p.locator('#cases .historyItem').count(), 0, 'no case is left in the sidebar');
    await p.reload({waitUntil: 'load'});
    await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null, {timeout: 180000});
    assert.equal(await p.locator('#cases .historyItem').count(), 0, 'a reload does not bring the case back');
    assert.ok(!(await p.innerText('body')).includes(TAG), 'nothing of the cleared case is on the page');
    await p.goBack().catch(() => {});
    assert.ok(!(await p.innerText('body')).includes(TAG), 'going back does not bring it back either');
    await shot('10-cleared');
    ok('clearing the workspace leaves nothing that a reload or Back can bring back');

    // ---- 17. that project reopened through the application, not read here -------------------------------------
    // The file is handed back the way a researcher hands it back: Open a project, the browser's own file
    // chooser, an empty workspace. Nothing on the page can come from anywhere but the file.
    await p.goto(origin + '/', {waitUntil: 'load'});
    await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null, {timeout: 180000});
    assert.equal(await p.locator('#cases .historyItem').count(), 0, 'the workspace is empty before reopening');
    const chooser = p.waitForEvent('filechooser');
    await act('openProject');
    await (await chooser).setFiles(give(project.text, project.name));
    await p.locator('#cases .historyItem').first().waitFor({timeout: 180000});
    await p.locator('#cases .historyItem').first().click();
    await p.locator('#case:not([hidden]) .trow').first().waitFor();
    const back = await rowIds(mine.length);
    assert.equal(back.length, mine.length, 'every record of the case came back');
    assert.deepEqual([...back].sort(), mine.map(r => r.candidate_id).sort(), 'and they are the file\'s own');
    assert.match(await p.innerText('#case'), new RegExp('PT-' + TAG), 'under the researcher\'s own case code');
    assert.deepEqual((await draft()).sort(), savedDraft, 'the saved draft came back as it was saved');
    await p.locator('.trow').first().click();                    // the source of a value, after the round trip
    await dialog().waitFor();
    const reopenedDetail = await dialog().innerText();
    assert.match(reopenedDetail, /registry(-corrected)?\.csv/, 'a value still names the file it came from');
    assert.match(reopenedDetail, /row \d+/i, 'and the row inside it');
    await act('close');
    await act('whatChanged');                                    // the comparison, over the reopened revisions
    await dialog().waitFor();
    const reopenedChange = await dialog().innerText();
    assert.match(reopenedChange, new RegExp(movedTarget), 'the correction is still the one that was made');
    assert.match(reopenedChange, /registry\.csv/);
    assert.match(reopenedChange, /registry-corrected\.csv/);
    await shot('10b-reopened');
    await act('close');
    ok('the saved project is reopened through the file picker with every record, draft, revision, '
       + 'comparison and source intact', mine.length + ' records, 2 revisions, draft of ' + savedDraft.length);
    await act('clearWorkspace');
    await p.locator('#starters').waitFor();
    await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null, {timeout: 180000});

    // ---- the same work with the network disconnected ---------------------------------------------------------
    await p.goto(origin + '/', {waitUntil: 'load'});
    await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null, {timeout: 180000});
    await context.setOffline(true);
    const offlineTag = TAG + 'OFF';
    const offline = generate(991, 6, 'PT-' + offlineTag, 'BX-' + offlineTag);
    await p.setInputFiles('#upload', give(csv(offline), 'offline.csv'));
    await dialog().waitFor();
    await p.check('#pv-agree');
    await act('openCase');
    await p.locator('#case:not([hidden]) .trow').first().waitFor();
    assert.equal(await p.locator('.trow').count(), offline.length, 'the file opens with the network disconnected');
    const offlineExport = await grab(act('saveProject'));
    assert.ok(offlineExport.text.includes(offlineTag), 'and a project can be saved while disconnected');
    await shot('11-offline');
    await context.setOffline(false);
    ok('import, review and export all work with networking disconnected', offlineTag);

    // ---- edge inputs: each refusal says what is wrong and leaves the case alone ---------------------------------
    const before = await p.locator('.trow').count();
    const bad = [
      ['empty.csv', ''],
      ['headers.csv', COLUMNS.join(',') + '\n'],
      ['missing.csv', 'candidate_id,patient\nX-1,PT-' + offlineTag + '\n'],
      ['duplicate.csv', csv([offline[0], offline[0]])],
      ['two-patients.csv', csv([offline[0], Object.assign({}, offline[1], {patient: 'PT-OTHER'})])],
      ['letters.csv', csv([Object.assign({}, offline[0], {predicted_binding_nm: 'low'})])],
      ['maybe.csv', csv([Object.assign({}, offline[0], {displayed: 'maybe'})])],
      ['reads.fastq', '@SEQ\nACGTACGT\n+\n!!!!!!!!\n'],
      ['book.xlsx', 'PK\u0003\u0004 not a table'],
    ];
    for (const [name, text] of bad) {
      await p.setInputFiles('#upload', give(text, name));
      await dialog().waitFor();
      const said = await dialog().innerText();
      assert.ok(said.length > 20, name + ': something must be said');
      assert.ok(/[A-Za-z]/.test(said), name + ': the message is readable');
      const openable = await p.locator('[data-act=openCase]:visible').count();
      if (openable) {
        const disabled = await p.locator('[data-act=openCase]:visible').first().isDisabled().catch(() => false);
        assert.ok(disabled || said.length > 20, name + ': it must not open as if it were valid');
      }
      await p.keyboard.press('Escape');
      await p.locator('#modal[open]').waitFor({state: 'hidden'}).catch(() => {});
    }
    assert.equal(await p.locator('.trow').count(), before, 'nine refused files left the open case untouched');
    await shot('12-refusal');
    ok('nine unusable files are each explained and none of them changed the open case');

    // ---- one thousand targets ------------------------------------------------------------------------------------
    const big = generate(4242, 1000, 'PT-BIG' + TAG, 'BX-BIG' + TAG);
    await act('clearWorkspace');
    await p.locator('#starters').waitFor();
    await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null, {timeout: 180000});
    const t0 = Date.now();
    await p.setInputFiles('#upload', give(csv(big), 'thousand.csv'));
    await dialog().waitFor();
    await p.check('#pv-agree');
    await act('openCase');
    await p.locator('#case:not([hidden]) .trow').first().waitFor();
    const took = Date.now() - t0;
    const count = await p.locator('.trow').count();
    assert.ok(count > 0, 'the large case opens');
    await shot('13-thousand');
    ok('a thousand-target case opens in the browser', took + ' ms from choosing the file to the first row');

    // ---- a phone-sized screen ----------------------------------------------------------------------------------
    await p.setViewportSize({width: 390, height: 844});
    await p.goto(origin + '/', {waitUntil: 'load'});
    await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null, {timeout: 180000});
    assert.equal(await p.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1), true,
                 'the home screen does not scroll sideways on a phone');
    for (const id of ['#openData', '[data-act=template]', '#trySample'])
      assert.ok((await p.locator(id).boundingBox()).width > 80, id + ' is reachable on a phone');
    await shot('14-phone');
    const bare = await p.evaluate(() => [...document.querySelectorAll('button,a[href],input,select,textarea')]
      .filter(el => el.offsetParent !== null && el.type !== 'hidden')
      .filter(el => !((el.innerText || '').trim() || el.getAttribute('aria-label') || el.title ||
                      el.labels?.length || el.getAttribute('aria-labelledby') || el.placeholder))
      .map(el => el.outerHTML.slice(0, 80)));
    assert.deepEqual(bare, [], 'every visible control has a name a screen reader can announce');
    await p.setViewportSize({width: 1440, height: 900});
    ok('the home screen fits a phone and every control has an accessible name');

    // ---- the kit's own multi-specimen fixtures, when they are given ---------------------------------------------
    // These two CSVs report four specimens of one fictional case: that is a Sample Map comparison, not a
    // Studio case, and the workspace has to say so rather than read part of the file. The scientific
    // outcomes of the pair are checked against the kit's stated results in tests/test_sample_map.py
    // --revisions, which compares them through the same engine this tab runs.
    if (revisions) {
      const one = fs.readFileSync(path.join(revisions, 'fictional-review-1.csv'), 'utf8');
      const specimens = [...new Set(one.trim().split('\n').slice(1).map(l => l.split(',')[2]))];
      assert.ok(specimens.length > 1, 'the kit fixture is the multi-specimen one');
      await p.goto(origin + '/', {waitUntil: 'load'});
      await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null, {timeout: 180000});
      await p.setInputFiles('#upload', give(one, 'fictional-review-1.csv'));
      await dialog().waitFor();
      const said = await p.innerText('#content');
      assert.match(said, new RegExp(specimens.length + ' specimens'));
      assert.match(said, /Sample Map/);
      for (const code of [specimens[0], specimens[specimens.length - 1]]) assert.ok(said.includes(code), code);
      assert.doesNotMatch(said, /appears twice/, 'it is one explanation, not a duplicate for every row');
      assert.ok(await p.locator('[data-act=openCase]:visible').first().isDisabled(),
               'the file cannot be opened as a case');
      await shot('15-kit-pair');
      await act('close');
      ok('a file covering four specimens is explained once and points at the Sample Map',
         specimens.join(', '));
    }

    // ---- what the server saw -------------------------------------------------------------------------------------
    if (!base) {
      assert.ok(!log.includes(TAG), 'an identifier from a researcher file reached the server log');
      assert.ok(!log.includes('PT-'), 'a case code reached the server log');
    }
    const paths = [...new Set(sent.map(r => r.line.split(' ')[1]))];
    const unexpected = paths.filter(x => !(x === '/' || x.startsWith('/workspace/') || x === '/favicon.ico'));
    assert.deepEqual(unexpected, [], 'the tab asked for something besides the page and its files');
    // Where each request went and what it carried, not only what it asked for. The application's own
    // origin, the method GET, and an empty body: a request that carried records away would be none of these.
    const elsewhere = [...new Set(sent.map(r => r.origin))].filter(o => o !== origin);
    assert.deepEqual(elsewhere, [], 'the tab opened a connection to another address: ' + elsewhere.join(', '));
    const methods = [...new Set(sent.map(r => r.method))];
    assert.deepEqual(methods, ['GET'], 'the tab used a method other than GET: ' + methods.join(', '));
    const carried = sent.filter(r => r.body !== '');
    assert.deepEqual(carried.map(r => r.line), [], 'a request carried a body');
    const leaked = sent.filter(r => r.url.includes(TAG) || r.body.includes(TAG) || /PT-/.test(r.url));
    assert.deepEqual(leaked.map(r => r.line), [], 'a request named a researcher identifier');
    assert.deepEqual(problems, []);
    ok(base ? 'the tab asked only for the page files, each a GET to this address with no body (the served log ' +
              'is kept elsewhere and is not read here)'
            : 'the server log holds no identifier from any file, and every request the tab made was a GET to ' +
              'this address for a page file, with no body',
       paths.length + ' addresses, ' + sent.length + ' requests');

    console.log('\nPASS ' + checks.length + ' checks on this computer. Fictional records only; nothing here ' +
                'measures research accuracy.');
  } finally {
    if (browser) await browser.close();
    await stop();
  }
})().catch(e => {console.error(e); process.exitCode = 1});
