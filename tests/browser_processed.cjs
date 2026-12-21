// node tests/browser_processed.cjs PYTHON [PORT] [--shots FOLDER]
//
// The one usable path for processed sequencing results, in a real browser: drop a paired somatic VCF,
// a tumor RNA table and a pVACseq all_epitopes.tsv on "Open my data", read what Helios proposes each
// file is, confirm the roles and the case details in the page (no JSON, no digest typed anywhere),
// open the case, and check the rows against the files this test read itself.
//
// It also checks the refusals a researcher will actually meet — a missing report, an unanswered
// detail, an unread file — that the ordinary CSV path still opens unchanged, and that every request
// the tab made while doing all of it went to this origin and carried nothing from the files.
//
// The files are the shipped synthetic example under tests/fixtures/processed. They are invented.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const path = require('node:path');
const {spawn} = require('node:child_process');
const {chromium} = require('playwright');

const argv = process.argv.slice(2);
const option = name => {const i = argv.indexOf(name); return i < 0 ? null : argv.splice(i, 2)[1]};
const shots = option('--shots');
const [python = 'python', port = '8938'] = argv;
const root = path.resolve(__dirname, '..');
const origin = 'http://127.0.0.1:' + port;
const checks = [];
const ok = (name, detail) => {checks.push(name); console.log('ok  ' + name + (detail ? '  — ' + detail : ''))};
let server, browser, log = '';

const FIXTURES = path.join(root, 'tests', 'fixtures', 'processed');
const read = name => fs.readFileSync(path.join(FIXTURES, name), 'utf8');
const give = (name, mime) => ({name, mimeType: mime, buffer: Buffer.from(read(name))});
const DROP = [give('paired.vcf', 'text/plain'), give('expression.csv', 'text/csv'),
              give('results.all_epitopes.tsv', 'text/tab-separated-values')];

// What the files say, read here rather than asked of the engine. The expected candidate count is the
// number of report rows whose position is one the VCF carries as a PASS single-base substitution.
const vcfPositions = new Set(read('paired.vcf').split('\n')
  .filter(l => l && !l.startsWith('#')).map(l => l.split('\t')[1]));
const reportRows = read('results.all_epitopes.tsv').trim().split('\n').slice(1);
const head = read('results.all_epitopes.tsv').split('\n')[0].split('\t');
const startAt = head.indexOf('Start');
const EXPECTED = reportRows.filter(r => vcfPositions.has(String(Number(r.split('\t')[startAt]) + 1))).length;
const GENES = read('expression.csv').trim().split('\n').length - 1;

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
    const context = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true});
    const p = await context.newPage();
    p.setDefaultTimeout(30000);
    const problems = [], sent = [];
    p.on('pageerror', e => problems.push('pageerror: ' + e));
    p.on('console', m => {
      if (m.type() === 'error' && !/Content Security Policy|Refused to connect|status of 4\d\d|sendBeacon/.test(m.text()))
        problems.push('console: ' + m.text());
    });
    p.on('request', r => {
      if (r.url().startsWith('blob:')) return;
      const url = new URL(r.url());
      sent.push({line: r.method() + ' ' + url.pathname, origin: url.origin, body: r.postData() || ''});
    });
    const shot = async name => {
      if (!shots) return;
      fs.mkdirSync(shots, {recursive: true});
      await p.screenshot({path: path.join(shots, name + '.png'), fullPage: false, scale: 'css'});
    };
    const act = name => p.locator(`[data-act=${name}]:visible`).first().click();
    const dialog = () => p.locator('#modal[open]');
    const answer = async (field, value) => {
      const box = p.locator(`[data-answer="${field}"]`);
      if (await box.evaluate(el => el.tagName) === 'SELECT') await box.selectOption(value);
      else await box.fill(value);
      await box.dispatchEvent('change');
    };
    const grab = async click => {
      const [download] = await Promise.all([p.waitForEvent('download'), click]);
      return {name: download.suggestedFilename(), text: fs.readFileSync(await download.path(), 'utf8')};
    };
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
    p.on('dialog', d => d.accept());

    // ---- 1. the workspace, with the drop zone naming processed results ------------------------------
    await p.goto(origin + '/', {waitUntil: 'load'});
    await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null, {timeout: 180000});
    assert.match(await p.innerText('#choose'), /processed results/i,
                 'the drop zone says processed results are read here too');
    await act('guide');
    await dialog().waitFor();
    const guide = await p.innerText('#content');
    for (const phrase of ['all_epitopes', 'somatic VCF', 'RNA'])
      assert.ok(guide.includes(phrase), 'the file guide names ' + phrase);
    assert.match(guide, /not read here|Not opened here/i, 'the guide still says what is not read');
    await shot('01-guide');
    await act('close');
    ok('the workspace names the processed exports in the drop zone and the file guide');

    // ---- 2. a drop without the predictor report names it and offers the review it can open ---------
    await p.setInputFiles('#upload', [DROP[0], DROP[1]]);
    await dialog().waitFor();
    const partial = await p.innerText('#content');
    assert.match(partial, /Candidate predictions/,
                 'the missing role is named, not a generic failure');
    assert.match(partial, /all_epitopes\.tsv/, 'the exact export that is missing is named');
    assert.match(partial, /will not invent candidates/,
                 'the page says what it will and will not do without that report');
    assert.equal(await p.locator('[data-act=openProcessed]').innerText(), 'Review variants and RNA',
                 'the only thing on offer is the review, not a case');
    await act('close');
    ok('a drop without the predictor report names it and offers the variants and RNA review');

    // ---- 3. the whole drop: roles proposed from contents, digests computed by Helios ----------------
    await p.setInputFiles('#upload', DROP);
    await dialog().waitFor();
    const review = await p.innerText('#content');
    assert.match(review, /Nothing has been opened yet/);
    assert.match(review, /VCFv4\.3/, 'the VCF role gives the reason it was proposed');
    assert.match(review, /SHA-256 [0-9a-f]{16}/, 'Helios shows a digest it computed itself');
    for (const role of ['somatic_vcf', 'rna_expression', 'epitope_predictions'])
      assert.equal(await p.locator(`select[data-role="${role}"]`).inputValue(),
                   {somatic_vcf: 'paired.vcf', rna_expression: 'expression.csv',
                    epitope_predictions: 'results.all_epitopes.tsv'}[role],
                   'the proposed file for ' + role);
    // Every manifest question is in the page, and the ones a sequence cannot answer are empty.
    const asked = await p.locator('[data-answer]').evaluateAll(els => els.map(e => e.dataset.answer));
    for (const field of ['patient', 'specimen', 'tumor_dna', 'normal_dna', 'normal_source', 'tumor_rna',
                         'primary_site', 'biopsy_site', 'time_point', 'diagnosis', 'context_source',
                         'build', 'hla', 'predictor', 'predictor_version', 'binding_units', 'data_origin'])
      assert.ok(asked.includes(field), 'the page asks for ' + field);
    assert.equal(await p.locator('[data-answer="primary_site"]').inputValue(), '',
                 'no site is proposed from a sequence');
    assert.equal(await p.locator('[data-answer="binding_units"]').inputValue(), '',
                 'no unit is proposed for a score');
    assert.equal(await p.locator('[data-answer="build"]').inputValue(), 'GRCh38',
                 'the build the VCF declares is offered');
    assert.equal(await p.locator('[data-answer="hla"]').inputValue(), 'HLA-A*02:01, HLA-B*07:02',
                 'the alleles the report used are written out to be confirmed, not typed from scratch');
    assert.ok(!/\{|"patient":|sha256":/.test(review), 'no JSON to type and no digest to paste');
    await shot('02-confirm');
    ok('every file is proposed with a reason and every case detail is asked', EXPECTED + ' rows expected');

    // ---- 4. an unanswered detail is refused, not filled in ------------------------------------------
    await p.check('#pr-agree');
    await act('openProcessed');
    await p.locator('#content .error').waitFor();
    const stillMissing = await p.innerText('#content .error');
    assert.match(stillMissing, /tumor dna|normal dna|predictor|unit|allele|origin/i,
                 'the refusal names what is still missing: ' + stillMissing);
    assert.equal(await p.locator('#case:not([hidden]) .trow').count(), 0, 'nothing opened');
    ok('an unanswered case detail refuses the import instead of being guessed');

    // ---- 5. the researcher answers, and one case opens ----------------------------------------------
    await p.evaluate(() => document.querySelector('#content .error')?.remove());
    for (const [field, value] of [['tumor_dna', 'T17'], ['normal_dna', 'N17'], ['tumor_rna', 'R17'],
                                  ['normal_source', 'blood_cell_dna'], ['primary_site', 'Skin'],
                                  ['biopsy_site', 'Liver'], ['context_source', 'SYNTHETIC-PATH-01'],
                                  ['predictor', 'pVACseq'], ['predictor_version', 'example-7.1.7'],
                                  ['binding_units', 'nM'], ['data_origin', 'synthetic']])
      await answer(field, value);
    await p.fill('#pr-title', 'Processed example');
    await p.check('#pr-agree');
    await act('openProcessed');
    await Promise.race([p.locator('#case:not([hidden]) .trow').first().waitFor(),
                        p.locator('#content .error').waitFor().then(async () =>
                          {throw new Error('refused: ' + await p.innerText('#content .error'))})]);
    const listed = await rowIds(EXPECTED);
    assert.equal(listed.length, EXPECTED, 'the case holds one row per report row that joined');
    assert.ok(listed.every(id => /^SYN-[0-9A-F]{16}$/.test(id)), 'candidate ids: ' + listed.slice(0, 2));
    const page = await p.innerText('#case');
    assert.match(page, /Synthetic IDs|synthetic/i, 'the case is labelled as an example everywhere');
    assert.ok(!/SIINFEKL|peptide_sequence/.test(page), 'no sequence text is shown or stored');
    await shot('03-case');
    ok('the confirmed answers and three files open exactly one case', listed.length + ' candidates');

    // ---- 6. the record behind the case, read back through the engine --------------------------------
    const held = await p.evaluate(async () => {
      const call = window.HELIOS_BRIDGE.call;
      const listed = await call('/api/vaccine-cases');
      return await call('/api/vaccine-cases/' + listed.cases[0].case_id + '/ledger');
    });
    assert.equal(held.profile, 'helios-processed-intake/1');
    assert.equal(held.ledger.candidates.length, EXPECTED);
    assert.equal(Object.keys(held.ledger.genes).length, GENES, 'every RNA row was read');
    assert.equal(held.ledger.manifest.primary_site, 'Skin', 'the answers are what the record keeps');
    assert.ok(held.ledger.candidates.every(c => c.sources && Object.keys(c.sources).length),
              'every candidate names the file and row it came from');
    const where = held.ledger.candidates[0].sources;
    assert.equal(where.candidate.file, 'epitope_predictions');
    assert.ok(where.candidate.row > 1 && where.variant.row > 1, 'the physical row in each file');
    assert.equal(held.ledger.file_names.epitope_predictions, 'results.all_epitopes.tsv',
                 'and the record says which dropped file that role was');
    const [first, second] = held.ledger.candidates;
    assert.equal(first.gene_expression, second.gene_expression, 'the same gene expression');
    assert.notEqual(String(first.variant_rna_fraction), String(second.variant_rna_fraction),
                    'and different variant-specific RNA evidence');
    ok('the reconciliation record is stored with the revision and answers which file supports a row',
       'same expression, different variant RNA');

    // ---- 6b. the tumor profile leads the page, in the words that were confirmed ---------------------
    const profile = await p.innerText('#profile');
    for (const phrase of ['SYNTHETIC-017', 'BX-02', 'Skin', 'Liver', 'GRCh38', 'T17', 'N17', 'R17',
                          'blood cell DNA', 'pVACseq example-7.1.7', 'nM', 'HLA-A*02:01, HLA-B*07:02'])
      assert.ok(profile.includes(phrase), 'the profile states ' + phrase);
    assert.match(profile, /7 variant rows \(7 read, 0 refused\)/, 'the counts are of rows actually read');
    assert.match(profile, /2 variants had no candidate row/);
    assert.match(profile, /percentile is a rank among\s+predictions, never a concentration/);
    assert.match(profile, /a Helios example/, 'and says these are example records');
    await shot('04-profile');
    ok('the case leads with a tumor profile and the counts of what was read');

    // ---- 6c. what was not read, named and counted ---------------------------------------------------
    await act('notRead');
    await dialog().waitFor();
    const refused = await p.innerText('#content');
    assert.match(refused, /paired\.vcf/);
    assert.match(refused, /2 variants in the VCF has no candidate row|2 variants in the VCF/);
    assert.match(refused, /row 9, 12/, 'the unlinked rows are named so they can be found');
    assert.match(refused, /not a negative result/);
    await act('close');
    ok('the page says what was not read and why, with the rows named');

    // ---- 6d. one candidate: which files support it, what is missing, what differs -------------------
    await p.locator('#case:not([hidden]) .trow').first().click();
    await dialog().waitFor();
    const one = await p.innerText('#content');
    assert.match(one, /Which files support this candidate/);
    for (const name of ['paired.vcf', 'expression.csv', 'results.all_epitopes.tsv'])
      assert.ok(one.includes(name), 'the detail names ' + name);
    assert.match(one, /Median MT IC50 Score/, 'and the columns the values were read from');
    assert.equal(await p.locator('.sources [role=row]').count(), 4,
                 'the variant, the candidate row and the expression row are all visible');
    assert.match(one, /Same gene, different variant evidence/,
                 'the shipped example explains same expression, different variant RNA');
    assert.match(one, /Not in these files:[^]*predicted percentile/,
                 'a measurement that is absent is named, not counted as negative');
    assert.match(one, /Specimens sampled for this case[^]*T17[^]*N17[^]*R17/);
    assert.ok(!/SIINFEKL|MT Epitope Seq[^]*[A-Z]{8}/.test(one), 'no epitope sequence is shown');
    await shot('05-candidate');
    await act('close');
    ok('a candidate answers which files support it, what is missing and what differs');

    // ---- 6e. both exports, written by the browser ---------------------------------------------------
    const summary = await grab(act('printSummary'));
    assert.ok(summary.name.endsWith('.html'));
    assert.match(summary.text, /<!doctype html>/i);
    assert.match(summary.text, /Helios evidence summary/);
    assert.match(summary.text, /SYNTHETIC-017/);
    assert.equal((summary.text.match(/<tr>/g) || []).length, EXPECTED + 1, 'one row per candidate, plus the head');
    assert.match(summary.text, /not a concentration/);
    assert.ok(!/<script/i.test(summary.text), 'the printable page carries no script');
    const file = await grab(act('recordFile'));
    const written = JSON.parse(file.text);
    assert.equal(written.format, 'helios-evidence-record/1');
    assert.equal(written.record.candidates.length, EXPECTED);
    assert.ok(written.not_in_the_candidate_table.length, 'and says what the CSV table cannot hold');
    assert.equal(written.ledger_sha256, held.ledger_sha256, 'the record is the one stored with the case');
    ok('the evidence summary and the coded record are written by the browser',
       summary.name + ' · ' + file.name);

    // ---- 7. the ordinary candidate table still opens unchanged --------------------------------------
    await act('clearWorkspace');
    await p.locator('#starters').waitFor();
    const table = 'candidate_id,patient,specimen,mhc_allele,predicted_binding_nm\n' +
                  'LB-1,LB-9,LB-9-T1,HLA-A*02:01,18\nLB-2,LB-9,LB-9-T1,HLA-B*07:02,240\n';
    await p.setInputFiles('#upload', {name: 'registry.csv', mimeType: 'text/csv', buffer: Buffer.from(table)});
    await dialog().waitFor();
    assert.ok(await p.locator('[data-act=openCase]').count(), 'a CSV still goes down the candidate path');
    await p.check('#pv-agree');
    await act('openCase');
    await p.locator('#case:not([hidden]) .trow').first().waitFor();
    assert.deepEqual((await rowIds(2)).sort(), ['LB-1', 'LB-2'], 'the CSV path is unchanged');
    assert.match(await p.innerText('#case'), /Research records/, 'and is still recorded as research');
    ok('a normal CSV candidate import is unaffected by the processed path');

    // ---- 8. the review a drop without a predictor report can still be read as ----------------------
    await act('clearWorkspace');
    await p.locator('#starters').waitFor();
    await p.setInputFiles('#upload', [DROP[0], DROP[1]]);
    await dialog().waitFor();
    for (const [field, value] of [['tumor_dna', 'T17'], ['normal_dna', 'N17'], ['tumor_rna', 'R17'],
                                  ['normal_source', 'blood_cell_dna'], ['primary_site', 'Skin'],
                                  ['biopsy_site', 'Liver'], ['context_source', 'SYNTHETIC-PATH-01'],
                                  ['predictor', 'pVACseq'], ['predictor_version', 'example-7.1.7'],
                                  ['binding_units', 'nM'], ['data_origin', 'synthetic'],
                                  // With no report to read them from, the researcher supplies the alleles.
                                  ['hla', 'HLA-A*02:01, HLA-B*07:02']])
      await answer(field, value);
    await p.check('#pr-agree');
    await act('openProcessed');
    await Promise.race([p.locator('[data-act=reviewRecord]').waitFor(),
                        p.locator('#content .error').waitFor().then(async () =>
                          {throw new Error('refused: ' + await p.innerText('#content .error'))})]);
    const only = await p.innerText('#content');
    assert.match(only, /no case was opened and no candidate was\s+invented/,
                 'the review says plainly that nothing was opened: ' + only.slice(0, 120));
    assert.equal(await p.locator('[aria-label="Variants read"] [role=row]').count(), vcfPositions.size + 1,
                 'every PASS variant is in the review, with a header row');
    assert.equal(await p.locator('[aria-label="Tumor RNA read"] [role=row]').count(), GENES + 1,
                 'every gene row the table carries is in the review');
    assert.match(only, /0 alt \/ 50 ref|alt \/ \d+ ref/, 'the read counts behind a variant are shown');
    assert.match(only, /all_epitopes\.tsv/, 'the export that would add candidates is named');
    assert.equal(await p.locator('#case:not([hidden]) .trow').count(), 0, 'no case row exists');
    const reviewFile = await grab(act('reviewRecord'));
    const asWritten = JSON.parse(reviewFile.text);
    assert.equal(asWritten.stored, false);
    assert.equal(asWritten.record.candidates.length, 0, 'the record holds no candidate');
    assert.equal(asWritten.record.variants.length, vcfPositions.size);
    assert.ok(!/SIINFEKL/.test(reviewFile.text), 'and no sequence text');
    await shot('06-variants-only');
    await act('close');
    ok('a drop without the predictor report opens a readable variants and RNA review, and no case');

    // ---- 9. nothing left the tab -------------------------------------------------------------------
    const away = sent.filter(r => r.origin !== origin);
    assert.deepEqual(away, [], 'requests to another origin: ' + JSON.stringify(away).slice(0, 300));
    const carried = sent.filter(r => /SYNTHETIC-017|BX-02|710001|GENE-01|EG-01/.test(r.body + r.line));
    assert.deepEqual(carried, [], 'a request carried file content: ' + JSON.stringify(carried).slice(0, 300));
    assert.deepEqual(problems, [], 'page errors: ' + problems.join(' | '));
    ok('no request left this origin and none carried anything from the files', sent.length + ' requests');

    console.log('\n' + checks.length + ' checks passed');
  } catch (err) {
    console.error('\nFAILED: ' + (err && err.stack || err));
    console.error(log.slice(-800));
    process.exitCode = 1;
  } finally {
    if (browser) await browser.close();
    await stop();
  }
})();
