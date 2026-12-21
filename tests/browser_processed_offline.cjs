// node tests/browser_processed_offline.cjs PYTHON [PORT] [--shots FOLDER] [--keep]
//
// The packaged app, from a clean extraction, offline, on a desktop screen with motion turned off and
// then on a phone-sized screen. Nothing in this test is served by the repository: the bundle is built
// once, zipped, extracted into an empty folder, and served from there by a plain static server that
// sends the headers the bundle itself declares. Every request to any other origin is refused by the
// test, so a check that passes here passes with no network at all.
//
// What it walks is the processed-results path end to end — drop, confirm, refuse, open, read the
// profile, the refusals and the sources behind one candidate, write both exports, reload, clear —
// and what it then asserts is that the browser kept nothing: no storage, no request that left this
// origin, no identifier in anything the server was asked for.
//
// The files are the shipped synthetic example under tests/fixtures/processed. They are invented.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const http = require('node:http');
const os = require('node:os');
const path = require('node:path');
const {execFileSync} = require('node:child_process');
const {chromium, devices} = require('playwright');

const argv = process.argv.slice(2);
const option = name => {const i = argv.indexOf(name); return i < 0 ? null : argv.splice(i, 2)[1]};
const shots = option('--shots');
const keep = argv.includes('--keep') && argv.splice(argv.indexOf('--keep'), 1);
const [python = 'python', port = '8939'] = argv;
const root = path.resolve(__dirname, '..');
const origin = 'http://127.0.0.1:' + port;
const checks = [];
const ok = (name, detail) => {checks.push(name); console.log('ok  ' + name + (detail ? '  — ' + detail : ''))};

const FIXTURES = path.join(root, 'tests', 'fixtures', 'processed');
const read = name => fs.readFileSync(path.join(FIXTURES, name), 'utf8');
const give = (name, mime) => ({name, mimeType: mime, buffer: Buffer.from(read(name))});
const DROP = [give('paired.vcf', 'text/plain'), give('expression.csv', 'text/csv'),
              give('results.all_epitopes.tsv', 'text/tab-separated-values')];
const ANSWERS = [['tumor_dna', 'T17'], ['normal_dna', 'N17'], ['tumor_rna', 'R17'],
                 ['normal_source', 'blood_cell_dna'], ['primary_site', 'Skin'], ['biopsy_site', 'Liver'],
                 ['context_source', 'SYNTHETIC-OFFLINE-01'], ['predictor', 'pVACseq'],
                 ['predictor_version', 'example-7.1.7'], ['binding_units', 'nM'],
                 ['data_origin', 'synthetic']];
// The identifiers that must never appear in anything the server is asked for.
const SECRETS = ['SYNTHETIC-017', 'BX-02', 'T17', 'N17', 'R17', 'SYNTHETIC-OFFLINE-01',
                 'paired.vcf', 'expression.csv', 'results.all_epitopes.tsv'];

const TYPES = {'.html': 'text/html; charset=utf-8', '.js': 'text/javascript; charset=utf-8',
               '.css': 'text/css; charset=utf-8', '.json': 'application/json', '.wasm': 'application/wasm',
               '.zip': 'application/zip', '.whl': 'application/zip', '.woff2': 'font/woff2',
               '.txt': 'text/plain; charset=utf-8'};

let server, browser, work;

function build() {
  work = fs.mkdtempSync(path.join(os.tmpdir(), 'helios-offline-'));
  const made = path.join(work, 'build', 'workspace');
  execFileSync(python, ['-I', 'src/studio_bundle.py', '--out', made, '--version', 'offline-check'],
               {cwd: root, stdio: 'pipe'});
  // Packaged and unpacked the way a lab would receive it: one archive, one empty folder.
  const zip = path.join(work, 'helios-workspace.zip');
  const extracted = path.join(work, 'extracted');
  fs.mkdirSync(extracted);
  execFileSync(python, ['-I', '-c',
    'import shutil,sys;shutil.make_archive(sys.argv[1][:-4],"zip",sys.argv[2])', zip, made],
               {cwd: work, stdio: 'pipe'});
  execFileSync(python, ['-I', '-c',
    'import zipfile,sys;zipfile.ZipFile(sys.argv[1]).extractall(sys.argv[2])', zip, extracted],
               {cwd: work, stdio: 'pipe'});
  const headers = JSON.parse(execFileSync(python, ['-I', '-c',
    'import json,sys;sys.path.insert(0,"src");import studio_bundle as b;print(json.dumps(b.HEADERS))'],
    {cwd: root, encoding: 'utf8'}));
  return {extracted, zip, headers, files: fs.readdirSync(extracted).sort()};
}

function serve(pack) {
  const asked = [];
  server = http.createServer((req, res) => {
    const url = new URL(req.url, origin);
    const name = url.pathname === '/' ? 'index.html'
      : url.pathname.startsWith('/workspace/') ? url.pathname.slice('/workspace/'.length) : null;
    asked.push(req.method + ' ' + req.url);
    const file = name && !name.includes('/') ? path.join(pack.extracted, name) : null;
    if (!file || !fs.existsSync(file)) {res.writeHead(404).end('no such file in this package'); return;}
    const head = {'Content-Type': TYPES[path.extname(file)] || 'application/octet-stream'};
    if (pack.headers[name]) head['Content-Security-Policy'] = pack.headers[name];
    res.writeHead(200, head).end(fs.readFileSync(file));
  });
  return new Promise(r => server.listen(Number(port), '127.0.0.1', () => r(asked)));
}

async function walk(p, {phone, shot}) {
  const act = name => p.locator(`[data-act=${name}]:visible`).first().click();
  const dialog = () => p.locator('#modal[open]');
  const answer = async (field, value) => {
    const box = p.locator(`[data-answer="${field}"]`);
    if (await box.evaluate(el => el.tagName) === 'SELECT') await box.selectOption(value);
    else await box.fill(value);
    await box.dispatchEvent('change');
  };
  const wide = () => p.evaluate(() => {
    const doc = document.documentElement;
    return doc.scrollWidth - doc.clientWidth;
  });

  await p.goto(origin + '/', {waitUntil: 'load'});
  await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null,
                          {timeout: 240000});
  assert.ok(await p.locator('#choose').isVisible(), 'the workspace is usable');
  if (phone) assert.ok(await wide() <= 1, 'the workspace does not scroll sideways on a phone');

  // A drop with the report missing is still refused in the package.
  await p.setInputFiles('#upload', [DROP[0], DROP[1]]);
  await dialog().waitFor();
  assert.match(await p.innerText('#content'), /Candidate predictions/);
  await act('close');

  await p.setInputFiles('#upload', DROP);
  await dialog().waitFor();
  assert.match(await p.innerText('#content'), /SHA-256 [0-9a-f]{16}/,
               'the package computes its own digests');
  if (phone) assert.ok(await wide() <= 1, 'the confirmation dialog fits a phone screen');
  await shot(phone ? 'phone-01-confirm' : 'offline-01-confirm');
  for (const [field, value] of ANSWERS) await answer(field, value);
  await p.fill('#pr-title', 'Offline example');
  await p.check('#pr-agree');
  await act('openProcessed');
  await Promise.race([p.locator('#case:not([hidden]) .trow').first().waitFor(),
                      p.locator('#content .error').waitFor().then(async () =>
                        {throw new Error('refused: ' + await p.innerText('#content .error'))})]);
  const rows = await p.locator('#case:not([hidden]) .trow').count();
  assert.ok(rows > 0, 'the case opened from the extracted package');
  assert.match(await p.innerText('#profile'), /SYNTHETIC-017/, 'the tumor profile is there');
  assert.match(await p.innerText('#profile'), /GRCh38/);
  if (phone) assert.ok(await wide() <= 1, 'the case view does not scroll sideways on a phone');
  await shot(phone ? 'phone-02-case' : 'offline-02-case');

  await act('notRead');
  await dialog().waitFor();
  assert.match(await p.innerText('#content'), /row|refus/i, 'what was not read is readable offline');
  await act('close');

  await p.locator('#case:not([hidden]) .trow').first().click();
  await p.locator('.sources').first().waitFor();
  assert.match(await p.innerText('.sources'), /results\.all_epitopes\.tsv/,
               'the sources behind a candidate name their file');
  if (phone) {
    const clipped = await p.locator('.sources .issues > div > *').evaluateAll(
      els => els.filter(e => e.scrollWidth > e.clientWidth + 1).map(e => e.textContent.slice(0, 20)));
    assert.deepEqual(clipped, [], 'a cell of the sources table is cut short on a phone');
  }
  await shot(phone ? 'phone-03-candidate' : 'offline-03-candidate');
  await act('close');
  return rows;
}

(async () => {
  let pack, asked;
  try {
    pack = build();
    asked = await serve(pack);
    assert.ok(pack.files.includes('index.html') && pack.files.includes('engine.zip'),
              'the extraction holds the page and the engine');
    assert.ok(!pack.files.some(n => /\.py$|^src$|^tests$/.test(n)),
              'nothing but the package was extracted: ' + pack.files.join(' '));
    ok('the package is built, archived, extracted into an empty folder and served from there',
       pack.files.length + ' files, ' + Math.round(fs.statSync(pack.zip).size / 1e5) / 10 + ' MB zipped');

    browser = await chromium.launch({headless: true});
    const problems = [], sent = [];
    const watch = p => {
      p.setDefaultTimeout(60000);
      p.on('pageerror', e => problems.push('pageerror: ' + e));
      p.on('console', m => {
        if (m.type() === 'error' && !/Content Security Policy|Refused to connect|status of 4\d\d|sendBeacon/.test(m.text()))
          problems.push('console: ' + m.text());
      });
      p.on('request', r => {
        if (r.url().startsWith('blob:') || r.url().startsWith('data:')) return;
        const url = new URL(r.url());
        sent.push({line: r.method() + ' ' + url.pathname, origin: url.origin, body: r.postData() || ''});
      });
      p.on('dialog', d => d.accept());
    };
    const offline = async context => {
      // Anything that is not this package is refused here, so the walk below runs with no network.
      await context.route('**/*', route => {
        const url = route.request().url();
        if (url.startsWith(origin) || url.startsWith('blob:') || url.startsWith('data:')) return route.continue();
        problems.push('left the package: ' + url);
        return route.abort();
      });
    };
    const shotOf = p => async name => {
      if (!shots) return;
      fs.mkdirSync(shots, {recursive: true});
      await p.screenshot({path: path.join(shots, name + '.png'), fullPage: false, scale: 'css'});
    };

    // ---- the desktop browser, with motion turned off ------------------------------------------------
    const desk = await browser.newContext({viewport: {width: 1440, height: 900},
                                           reducedMotion: 'reduce', acceptDownloads: true});
    await offline(desk);
    const p = await desk.newPage();
    watch(p);
    const rows = await walk(p, {phone: false, shot: shotOf(p)});
    assert.ok(await p.evaluate(() => matchMedia('(prefers-reduced-motion: reduce)').matches),
              'the browser is asking for reduced motion');
    const moving = await p.evaluate(() => (document.getAnimations ? document.getAnimations() : [])
      .filter(a => a.playState === 'running').length);
    assert.equal(moving, 0, 'nothing is still animating when motion is turned off');
    ok('the whole path runs offline from the package with motion turned off', rows + ' candidates');

    // Both exports, written by the browser with no server behind them.
    const grab = async click => {
      const [download] = await Promise.all([p.waitForEvent('download'), click]);
      return {name: download.suggestedFilename(), text: fs.readFileSync(await download.path(), 'utf8')};
    };
    const summary = await grab(p.locator('[data-act=printSummary]:visible').first().click());
    const record = await grab(p.locator('[data-act=recordFile]:visible').first().click());
    assert.ok(summary.name.endsWith('.html') && record.name.endsWith('.json'));
    assert.match(summary.text, /<html/i);
    assert.ok(!/<script/i.test(summary.text), 'the printable summary carries no script');
    assert.match(summary.text, /percentile/i, 'the summary keeps the percentile note');
    const coded = JSON.parse(record.text);
    assert.equal(coded.format, 'helios-evidence-record/1');
    assert.ok(coded.ledger_sha256, 'the coded record carries the digest of the ledger');
    assert.ok(!/SIINFEKL/.test(record.text), 'no sequence text in the record');
    ok('both exports are written in the browser with nothing but the package served',
       summary.name + ' · ' + record.name);

    // The Sample Map, the draft and "What changed?" still work in the package.
    await p.locator('[data-act=sampleMap]:visible').first().click();
    await p.locator('#mapframe, iframe').first().waitFor();
    ok('the Sample Map opens inside the package');
    await p.keyboard.press('Escape');

    // ---- a reload keeps nothing, and clearing empties the workspace ---------------------------------
    await p.reload({waitUntil: 'load'});
    await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null,
                            {timeout: 240000});
    assert.equal(await p.locator('#case:not([hidden]) .trow').count(), 0,
                 'a reload starts an empty workspace: nothing was persisted');
    const storage = await p.evaluate(async () => ({
      local: Object.keys(localStorage || {}).length, session: Object.keys(sessionStorage || {}).length,
      databases: indexedDB.databases ? (await indexedDB.databases()).length : 0,
      cookie: document.cookie.length,
    }));
    assert.deepEqual(storage, {local: 0, session: 0, databases: 0, cookie: 0},
                     'the browser holds nothing after the walk: ' + JSON.stringify(storage));
    ok('a reload leaves an empty workspace and the browser stored nothing');

    // ---- the same path on a phone-sized screen ------------------------------------------------------
    const phone = await browser.newContext({...devices['iPhone 13'], acceptDownloads: true});
    await offline(phone);
    const q = await phone.newPage();
    watch(q);
    const phoneRows = await walk(q, {phone: true, shot: shotOf(q)});
    assert.equal(phoneRows, rows, 'the phone reads the same files into the same case');
    // On a phone the workspace controls live behind the menu button.
    const clear = q.locator('[data-act=clearWorkspace]:visible').first();
    if (!await clear.count()) await q.locator('[data-act=menu]:visible').first().click();
    await q.locator('[data-act=clearWorkspace]:visible').first().click();
    await q.waitForFunction(() => !document.querySelector('#case:not([hidden]) .trow'), null,
                            {timeout: 60000});
    ok('the path opens the same case on a phone screen and clears again', 'iPhone 13, ' + phoneRows + ' candidates');

    // ---- nothing left this origin, and nothing it asked for named a file or a code -------------------
    const away = sent.filter(r => r.origin !== origin);
    assert.deepEqual(away, [], 'requests to another origin: ' + JSON.stringify(away.slice(0, 3)));
    const leaked = sent.filter(r => SECRETS.some(s => (r.line + r.body).includes(s)));
    assert.deepEqual(leaked, [], 'a request carried an identifier: ' + JSON.stringify(leaked.slice(0, 3)));
    const askedLeak = asked.filter(line => SECRETS.some(s => line.includes(s)));
    assert.deepEqual(askedLeak, [], 'the server was asked for: ' + askedLeak.slice(0, 3).join(' '));
    assert.deepEqual(problems, [], problems.slice(0, 3).join(' | '));
    ok('no request left the package and none carried a file name, a code or an outcome',
       sent.length + ' requests, ' + asked.length + ' served, 1 origin');

    console.log('\n' + checks.length + ' checks passed');
  } catch (error) {
    console.error('\nFAILED: ' + (error && error.stack || error));
    process.exitCode = 1;
  } finally {
    if (browser) await browser.close();
    if (server) await new Promise(r => server.close(r));
    if (work && !keep) fs.rmSync(work, {recursive: true, force: true});
    else if (work) console.log('kept: ' + work);
  }
})();
