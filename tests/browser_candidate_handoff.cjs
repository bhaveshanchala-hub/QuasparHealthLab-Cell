// node tests/browser_candidate_handoff.cjs PYTHON [PORT] [--shots FOLDER]
//
// The second entry path, continued, in a real browser: drop a paired somatic VCF and a tumour RNA
// table with no candidate report, confirm the case details, read the review that opens, and then come
// back with the report a laboratory produced and let it join the review that was already confirmed.
//
// What is checked: that both entry paths are named rather than discovered; that the missing input is
// named outright; that the reviewed context is held and reachable after the review is closed; that the
// coded job manifest carries the build, the alleles and the input fingerprints and no file contents;
// that a changed input is refused by name and the review survives it; that an incomplete run record is
// refused naming what is undeclared; that a complete one is recorded beside the case; that Helios says
// it cannot generate a report and which requirements are unverified; and that no request left this
// origin while any of it happened.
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
const [python = 'python', port = '8941'] = argv;
const root = path.resolve(__dirname, '..');
const origin = 'http://127.0.0.1:' + port;
const checks = [];
const ok = (name, detail) => {checks.push(name); console.log('ok  ' + name + (detail ? '  — ' + detail : ''))};
let server, browser, log = '';

const FIXTURES = path.join(root, 'tests', 'fixtures', 'processed');
const read = name => fs.readFileSync(path.join(FIXTURES, name), 'utf8');
const give = (name, mime, text) => ({name, mimeType: mime, buffer: Buffer.from(text ?? read(name))});
const VCF = () => give('paired.vcf', 'text/plain');
const RNA = () => give('expression.csv', 'text/csv');
const REPORT = () => give('results.all_epitopes.tsv', 'text/tab-separated-values');

// What the files say, counted here rather than asked of the engine: the expected candidate count is
// the number of report rows whose position is one the VCF carries.
const vcfPositions = new Set(read('paired.vcf').split('\n')
  .filter(l => l && !l.startsWith('#')).map(l => l.split('\t')[1]));
const head = read('results.all_epitopes.tsv').split('\n')[0].split('\t');
const startAt = head.indexOf('Start');
const EXPECTED = read('results.all_epitopes.tsv').trim().split('\n').slice(1)
  .filter(r => vcfPositions.has(String(Number(r.split('\t')[startAt]) + 1))).length;

// A complete declaration of a run this test pretends a laboratory did. Helios ran nothing.
const RUN = [['tool', 'pVACseq'], ['tool_version', 'example-7.1.7'], ['reference_build', 'GRCh38'],
             ['reference_sha256', 'a'.repeat(64)], ['annotation_release', 'example-110'],
             ['predictor', 'example-predictor'], ['predictor_version', 'example-2.0'],
             ['alleles', 'HLA-A*02:01, HLA-B*07:02'], ['ran_offline', 'yes'],
             ['approved_by', 'Example laboratory committee']];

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
    const engine = fn => p.evaluate(fn);
    const offer = async files => {
      await p.locator('[data-act=pickReport]:visible').first().click();
      await p.setInputFiles('#reportFile', files);
      await p.locator('#content [data-run="tool"]').waitFor();
    };
    const failed = () => p.locator('#content .gaps li.bad').allTextContents();
    p.on('dialog', d => d.accept());

    await p.goto(origin + '/', {waitUntil: 'load'});
    await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null, {timeout: 180000});

    // ---- 1. both entry paths are named, and the missing input is named outright ---------------------
    await p.setInputFiles('#upload', [VCF(), RNA()]);
    await dialog().waitFor();
    const step = await p.innerText('#content');
    assert.match(step, /Which path these files are on/, 'the path is stated, not discovered');
    assert.match(step, /A candidate report/, 'the other path is still shown with what it needs');
    assert.match(step, /No candidate report yet/, 'the path these files are on is named');
    assert.match(step, /Missing: Candidate predictions \(all_epitopes\.tsv\)/,
                 'the missing input is named outright: ' + step.slice(0, 200));
    assert.match(step, /added later without setting the case up again/,
                 'the page says the report can join this review later');
    assert.deepEqual(await p.locator('#content .gaps li.ok strong').allTextContents(),
                     ['\u2713 No candidate report yet'], 'exactly the path in play is marked');
    await shot('01-entry-paths');
    ok('the review step names both entry paths and the input that is missing');

    // ---- 2. the review opens, and the answers confirmed for it are held ------------------------------
    for (const [field, value] of [['tumor_dna', 'T17'], ['normal_dna', 'N17'], ['tumor_rna', 'R17'],
                                  ['normal_source', 'blood_cell_dna'], ['primary_site', 'Skin'],
                                  ['biopsy_site', 'Liver'], ['context_source', 'SYNTHETIC-PATH-01'],
                                  ['predictor', 'pVACseq'], ['predictor_version', 'example-7.1.7'],
                                  ['binding_units', 'nM'], ['hla', 'HLA-A*02:01, HLA-B*07:02'],
                                  ['data_origin', 'synthetic']])
      await answer(field, value);
    // With no report in the drop there is nothing to propose the alleles from, so the researcher
    // supplies them. That is the point of the question, and the report is checked against the answer.
    await p.check('#pr-agree');
    await act('openProcessed');
    await p.locator('[data-act=pickReport]').first().waitFor();
    const review = await p.innerText('#content');
    assert.match(review, /no case was opened and no candidate was\s+invented/i, 'no candidates are invented');
    assert.match(review, /same bytes/, 'the review says the two files are checked again, byte for byte');
    assert.match(review, /Can Helios generate the report\?/, 'the question is answered in the review itself');
    assert.match(review, /does not generate candidate reports/, 'and the answer is no');
    const named = await p.locator('#content .gaps li strong').allTextContents();
    for (const requirement of ['An approved tool', 'Required annotations and references', 'Pinned versions',
                               'Authorization', 'Verified offline execution'])
      assert.ok(named.includes(requirement), 'the unverified requirement is named: ' + requirement);
    assert.equal(await p.locator('#case:not([hidden]) .trow').count(), 0, 'no case was opened');
    const held = await engine(() => window.HELIOS_BRIDGE.call('/api/vaccine-cases/pending'));
    assert.equal(held.pending.length, 1, 'one review is waiting');
    assert.equal(held.pending[0].patient, 'SYNTHETIC-017');
    assert.equal(held.pending[0].missing_role, 'epitope_predictions');
    assert.ok(!JSON.stringify(held).includes('SIINFEKL'), 'the context holds no file contents');
    await shot('02-review-waiting');
    ok('the variants and RNA review holds the confirmed answers and says generation is unavailable');

    // ---- 3. the coded job manifest, with no file contents in it -------------------------------------
    const job = await grab(act('jobFile'));
    const body = JSON.parse(job.text);
    assert.equal(job.name, 'Helios-candidate-job-BX-02.json', 'the job is named for the specimen');
    assert.equal(body.reference_build, 'GRCh38');
    assert.deepEqual(body.alleles, ['HLA-A*02:01', 'HLA-B*07:02']);
    assert.equal(body.binding_units_expected, 'nM');
    assert.deepEqual(body.inputs.map(i => i.role), ['somatic_vcf', 'rna_expression']);
    assert.ok(body.inputs.every(i => /^[0-9a-f]{64}$/.test(i.sha256)), 'each input carries its fingerprint');
    assert.ok(body.wanted.columns_required.includes('binding'), 'the fields the profile reads are named');
    assert.deepEqual(body.declare_with_the_output.map(d => d.field).slice(0, 3),
                     ['tool', 'tool_version', 'reference_build']);
    assert.match(body.helios_did_not.join(' '), /did not run this tool/);
    assert.ok(!/##fileformat|SIINFEKL|\t/.test(job.text), 'the job carries no file contents');
    ok('the coded job manifest carries the build, alleles and fingerprints and no file contents');

    // ---- 4. a changed input is refused by name, and the review survives it ---------------------------
    await act('close');
    await act('waitingList');
    await dialog().waitFor();
    assert.match(await p.innerText('#content'), /SYNTHETIC-017 · BX-02/,
                 'the waiting review is reachable after the review itself was closed');
    await offer([give('paired.vcf', 'text/plain', read('paired.vcf').replace('##fileformat', '##edited\n##fileformat')),
                 RNA(), REPORT()]);
    const changed = (await failed()).join(' ');
    assert.match(changed, /paired\.vcf is not the same file any more/, 'the changed input is named: ' + changed);
    assert.equal(await p.locator('[data-act=joinOpen]').getAttribute('disabled'), '',
                 'the report cannot be added against a file that moved');
    await act('close');
    await act('waitingList');
    assert.match(await p.innerText('#content'), /SYNTHETIC-017 · BX-02/, 'the review is unchanged');
    ok('a changed input is refused by name and the reviewed context survives it');

    // ---- 5. an incomplete run record is refused naming what is undeclared ----------------------------
    await offer([VCF(), RNA(), REPORT()]);
    assert.deepEqual(await failed(), [], 'the right files pass every check');
    for (const [field, value] of RUN.slice(0, 4)) await p.fill(`[data-run="${field}"]`, value);
    await act('joinOpen');
    await p.locator('#content .error').waitFor();
    const partial = await p.innerText('#content .error');
    for (const word of ['annotation release', 'predictor', 'approved by'])
      assert.ok(partial.includes(word), 'the refusal names ' + word + ': ' + partial);
    assert.equal(await p.locator('#case:not([hidden]) .trow').count(), 0, 'nothing opened');
    await shot('03-run-refused');
    ok('an incomplete run record is refused naming every field it does not declare');

    // ---- 6. the report joins the review, and the declared run is recorded beside the case ------------
    for (const [field, value] of RUN) await p.fill(`[data-run="${field}"]`, value);
    await shot('04-run-declared');
    await act('joinOpen');
    await p.locator('#case:not([hidden]) .trow').first().waitFor();
    const rows = await p.locator('#case:not([hidden]) .trow').count();
    assert.equal(rows, EXPECTED, 'the case holds one row per report row that joined');
    const record = await engine(async () => {
      const call = window.HELIOS_BRIDGE.call;
      const listed = await call('/api/vaccine-cases');
      return await call('/api/vaccine-cases/' + listed.cases[0].case_id + '/ledger');
    });
    const from = record.ledger.from_context;
    assert.ok(from, 'the case records the review it came from');
    assert.match(from.reviewed, /^\d{4}-\d\d-\d\dT/, 'with when that review was confirmed');
    assert.deepEqual(from.inputs_unchanged, ['somatic_vcf', 'rna_expression'],
                     'and which inputs were the same bytes');
    assert.ok(from.checks.every(c => c.ok), 'and every check that let it in');
    assert.equal(record.ledger.run.approved_by, 'Example laboratory committee',
                 'the declared run travels with the case');
    assert.equal(record.ledger.run.ran_offline, true);
    assert.match(record.ledger.run.recorded_by_helios, /did not run this tool/,
                 'and the record says Helios did not run it');
    assert.equal(record.ledger.manifest.primary_site, 'Skin',
                 'the answers confirmed before the report arrived are the ones the case keeps');
    await shot('05-case-opened');
    ok('the report joins the review and the declared run is recorded beside the case', rows + ' candidates');

    // ---- 7. the wait is over, so nothing is left waiting ---------------------------------------------
    const after = await engine(() => window.HELIOS_BRIDGE.call('/api/vaccine-cases/pending'));
    assert.deepEqual(after.pending, [], 'the reviewed context is spent, not kept beside the case');
    assert.equal(await p.locator('#waitingChip').isVisible(), false, 'and nothing is said to be waiting');
    ok('the reviewed context is released once its case is open');

    // ---- 8. nothing left this origin, and nothing from the files was sent ----------------------------
    const away = sent.filter(r => r.origin !== origin);
    assert.deepEqual(away, [], 'every request stayed on this origin: ' + JSON.stringify(away.slice(0, 3)));
    const leaked = sent.filter(r => /SYNTHETIC-017|BX-02|HLA-A\*02:01|710001|laboratory committee/.test(r.body));
    assert.deepEqual(leaked, [], 'no request carried a case value: ' + JSON.stringify(leaked.slice(0, 2)));
    assert.deepEqual(problems, [], 'the page reported no errors');
    ok('no request left this origin and none carried anything from the files', sent.length + ' requests');

    console.log('\n' + checks.length + ' checks passed');
  } catch (err) {
    console.error('\nFAILED: ' + (err && err.stack || err));
    if (log) console.error('--- server ---\n' + log.slice(-1200));
    process.exitCode = 1;
  } finally {
    if (browser) await browser.close();
    await stop();
  }
})();
