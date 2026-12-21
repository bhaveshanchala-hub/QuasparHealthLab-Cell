// node tests/browser_formats.cjs PYTHON [PORT]
//
// The same case, given to the browser workspace three ways: one CSV registry that carries every
// measurement, the registry split into a candidate table plus separate tumour-RNA, surface-display and
// T-cell tables, and the whole case as JSON. A researcher who keeps their records in any of those
// shapes must see the same records and the same evidence; nothing may be added, dropped or invented
// along the way. The records are invented here and the expected values come from this file.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {spawn} = require('node:child_process');
const {chromium} = require('playwright');

const [python = 'python', port = '8951'] = process.argv.slice(2);
const root = path.resolve(__dirname, '..');
const origin = 'http://127.0.0.1:' + port;
const checks = [];
const ok = (name, detail) => {checks.push(name); console.log('ok  ' + name + (detail ? '  — ' + detail : ''))};
let server, browser, log = '';

const TAG = 'FMT' + Date.now().toString(36).toUpperCase();
const PATIENT = 'PT-' + TAG, SPECIMEN = 'BX-' + TAG;

// Nine invented targets. Three states on purpose: measured yes, measured no, and not measured at all.
const RECORDS = [
  {id: 'C01', nm: 18.4, tpm: 142.0, rna: 'yes', shown: 'yes', seen: 'positive'},
  {id: 'C02', nm: 44.1, tpm: 88.5, rna: 'yes', shown: 'no', seen: 'negative'},
  {id: 'C03', nm: 121.7, tpm: 12.3, rna: 'no', shown: '', seen: ''},
  {id: 'C04', nm: 9.6, tpm: 301.2, rna: 'yes', shown: 'yes', seen: ''},
  {id: 'C05', nm: 260.3, tpm: 4.1, rna: '', shown: '', seen: ''},
  {id: 'C06', nm: 77.9, tpm: 55.0, rna: 'yes', shown: '', seen: 'positive'},
  {id: 'C07', nm: 15.2, tpm: 210.8, rna: 'no', shown: 'no', seen: 'negative'},
  {id: 'C08', nm: 310.5, tpm: 0.9, rna: '', shown: 'yes', seen: ''},
  {id: 'C09', nm: 52.0, tpm: 19.7, rna: 'yes', shown: 'yes', seen: 'positive'},
].map(r => Object.assign(r, {candidate_id: TAG + '-' + r.id}));

const COLUMNS = ['candidate_id', 'patient', 'specimen', 'mhc_allele', 'predicted_binding_nm',
                 'tumor_expression', 'tumor_expression_units', 'gene_expressed', 'displayed',
                 'hla_class', 'assay', 'peptide_ifn_gamma', 't_cell_source', 'peptide_assay'];

const wide = r => ({
  candidate_id: r.candidate_id, patient: PATIENT, specimen: SPECIMEN, mhc_allele: 'HLA-A*02:01',
  predicted_binding_nm: r.nm, tumor_expression: r.tpm, tumor_expression_units: 'TPM',
  gene_expressed: r.rna, displayed: r.shown,
  hla_class: r.shown ? 'I' : '', assay: r.shown ? 'mass spectrometry' : '',
  peptide_ifn_gamma: r.seen, t_cell_source: r.seen ? 'tumor_infiltrating' : '',
  peptide_assay: r.seen ? 'IFN-gamma ELISpot' : '',
});
const table = (columns, rows) =>
  [columns.join(','), ...rows.map(r => columns.map(c => r[c] === undefined ? '' : r[c]).join(','))].join('\n') + '\n';
const give = (text, name) => ({name, mimeType: name.endsWith('.json') ? 'application/json' : 'text/csv',
                               buffer: Buffer.from(text)});

// One file with everything in it.
const ONE_CSV = table(COLUMNS, RECORDS.map(wide));

// The same case split the way a lab that keeps one table per assay would keep it.
const SPLIT = [
  give(table(['candidate_id', 'patient', 'specimen', 'mhc_allele', 'predicted_binding_nm',
              'tumor_expression', 'tumor_expression_units'],
             RECORDS.map(r => ({candidate_id: r.candidate_id, patient: PATIENT, specimen: SPECIMEN,
                                mhc_allele: 'HLA-A*02:01', predicted_binding_nm: r.nm,
                                tumor_expression: r.tpm, tumor_expression_units: 'TPM'}))),
       'candidates.csv'),
  give(table(['candidate_id', 'patient', 'specimen', 'gene_expressed'],
             RECORDS.filter(r => r.rna !== '').map(r => ({candidate_id: r.candidate_id, patient: PATIENT,
                                                          specimen: SPECIMEN, gene_expressed: r.rna}))),
       'rna.csv'),
  give(table(['candidate_id', 'patient', 'specimen', 'displayed', 'hla_class', 'assay'],
             RECORDS.filter(r => r.shown !== '').map(r => ({candidate_id: r.candidate_id, patient: PATIENT,
                                                            specimen: SPECIMEN, displayed: r.shown,
                                                            hla_class: 'I', assay: 'mass spectrometry'}))),
       'display.csv'),
  give(table(['candidate_id', 'patient', 'specimen', 'peptide_ifn_gamma', 't_cell_source', 'peptide_assay'],
             RECORDS.filter(r => r.seen !== '').map(r => ({candidate_id: r.candidate_id, patient: PATIENT,
                                                           specimen: SPECIMEN, peptide_ifn_gamma: r.seen,
                                                           t_cell_source: 'tumor_infiltrating',
                                                           peptide_assay: 'IFN-gamma ELISpot'}))),
       'tcell.csv'),
];

// And the same case as JSON.
const ONE_JSON = JSON.stringify(RECORDS.map(wide), null, 1);

async function start() {
  server = spawn(python, ['-I', 'src/studio_bundle.py', '--serve', port], {cwd: root, stdio: ['ignore', 'pipe', 'pipe']});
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
    p.setDefaultTimeout(30000);
    const problems = [];
    p.on('pageerror', e => problems.push('pageerror: ' + e));
    const act = name => p.locator(`[data-act=${name}]:visible`).first().click();
    const dialog = () => p.locator('#modal[open]');
    p.on('dialog', d => d.accept());

    await p.goto(origin + '/', {waitUntil: 'load'});
    await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null, {timeout: 180000});

    // What one import looks like once it is open: the rows, and the evidence state of each measurement.
    const readCase = async files => {
      await p.setInputFiles('#upload', files);
      await dialog().waitFor();
      const summary = await p.innerText('#content');
      await act('openCase');
      const consent = p.getByText('Confirm that you are authorized to work with these records here.').first();
      if (await consent.count()) {await p.check('#pv-agree'); await act('openCase')}
      await p.locator('#case:not([hidden]) .trow').first().waitFor();
      // What the researcher sees in the table: the identifier, the binding value and the three
      // measurement marks, each of which carries its measurement and its state in its own label.
      const rows = await p.locator('.trow').evaluateAll(list => list.map(row => ({
        id: (row.querySelector('.target .idcell') || {}).textContent.trim(),
        binding: (row.querySelector('.num') || {}).textContent.trim(),
        marks: Array.from(row.querySelectorAll('.status')).map(s => (s.getAttribute('title') || '').trim()),
      })));
      const ids = rows.map(r => r.id);
      const cells = {};
      for (const row of rows) cells[row.id] = row.marks;
      return {summary, rows, ids, cells};
    };
    const clear = async () => {
      await act('clearWorkspace');                   // the worker is torn down and started again from memory
      await p.waitForFunction(() => document.querySelectorAll('#case:not([hidden]) .trow').length === 0,
                              null, {timeout: 60000});
      await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady,
                              null, {timeout: 180000});
    };

    // ---- one CSV with every measurement in it ------------------------------------------------------
    const one = await readCase(give(ONE_CSV, 'registry.csv'));
    assert.equal(one.ids.length, RECORDS.length, 'every row of the file is listed: ' + one.rows.length);
    assert.deepEqual([...one.ids].sort(), RECORDS.map(r => r.candidate_id).sort());
    assert.match(one.summary, new RegExp(PATIENT), 'the case code from the file is shown back');
    ok('one CSV registry opens with exactly its own ' + RECORDS.length + ' rows', PATIENT);

    // ---- the same case split across a candidate table and three assay tables -----------------------
    await clear();
    const split = await readCase(SPLIT);
    assert.deepEqual([...split.ids].sort(), [...one.ids].sort(),
                     'the split tables hold the same identifiers');
    assert.ok(split.cells, 'the case view is readable');
    assert.deepEqual(split.cells, one.cells,
                     'the split tables give the same measurements, cell for cell');
    ok('a candidate table plus separate RNA, display and T-cell tables give the same records',
       Object.keys(split.cells).length + ' targets, 3 measurements each');

    // ---- and the same case as JSON ------------------------------------------------------------------
    await clear();
    const asJson = await readCase(give(ONE_JSON, 'registry.json'));
    assert.deepEqual([...asJson.ids].sort(), [...one.ids].sort(), 'the JSON holds the same identifiers');
    assert.deepEqual(asJson.cells, one.cells, 'the JSON gives the same measurements, cell for cell');
    ok('the JSON equivalent of the same case gives the same records');

    // ---- what was not measured stays not measured, in every shape -----------------------------------
    const titles = ['Tumor RNA', 'Surface display', 'T-cell recognition'];
    const wanted = r => [r.rna, r.shown, r.seen].map((value, i) => titles[i] + ' · ' +
      (value === 'yes' || value === 'positive' ? 'Positive'
       : value === 'no' || value === 'negative' ? 'Negative' : 'Unknown'));
    const blanks = RECORDS.filter(r => r.rna === '' || r.shown === '' || r.seen === '');
    assert.ok(blanks.length >= 3, 'the generated case has targets with measurements missing');
    for (const record of RECORDS) {
      const want = wanted(record);
      for (const [shape, read] of [['one CSV', one], ['split tables', split], ['JSON', asJson]])
        assert.deepEqual(read.cells[record.candidate_id], want,
                         `${shape} read ${record.candidate_id} as ` +
                         `${JSON.stringify(read.cells[record.candidate_id])} instead of ${JSON.stringify(want)}`);
    }
    ok('every measurement reads as the file wrote it, and one never made stays unknown in all three shapes',
       blanks.length + ' targets with a measurement missing: ' + blanks.map(r => r.id).join(' '));

    assert.deepEqual(problems, [], 'the page reported no errors');
    ok('no page error in any of the three imports');

    // ---- the desktop product, given the same bytes ---------------------------------------------------
    // The browser runs the desktop engine in a worker. On the records both products support, the two have
    // to agree; if they ever stop agreeing, this is where it shows.
    const folder = fs.mkdtempSync(path.join(os.tmpdir(), 'helios-parity-'));
    const written = path.join(folder, 'candidates.csv');
    fs.writeFileSync(written, ONE_CSV);
    const desktop = await new Promise((resolve, reject) => {
      const run = spawn(python, ['-I', 'tests/desktop_case_states.py', written],
                        {cwd: root, stdio: ['ignore', 'pipe', 'pipe']});
      let out = '', err = '';
      run.stdout.on('data', d => out += d);
      run.stderr.on('data', d => err += d);
      run.on('exit', code => code === 0 ? resolve(JSON.parse(out))
                                        : reject(new Error('the desktop engine exited ' + code + ': ' + err.slice(-400))));
    });
    fs.rmSync(folder, {recursive: true, force: true});
    assert.deepEqual(Object.keys(desktop).sort(), Object.keys(one.cells).sort(),
                     'the desktop product reads the same targets');
    assert.deepEqual(desktop, one.cells,
                     'the desktop product and the browser read the same measurements');
    ok('the desktop product, given the same file, reads the same records as the tab',
       Object.keys(desktop).length + ' targets agree');

    console.log(`\n${checks.length} checks passed`);
  } catch (error) {
    console.error('\nFAILED: ' + (error && error.message));
    console.error(error);
    process.exitCode = 1;
  } finally {
    if (browser) await browser.close();
    await stop();
  }
})();
