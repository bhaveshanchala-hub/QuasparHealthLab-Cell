// node tests/clean_install_studio.cjs PYTHON [PORT] [--keep DIR]
//
// The packaged build, installed the way a researcher receives it: Studio is written out to a folder
// of its own with `python -I src/studio_bundle.py --out DIR --version V`, that folder is served by an
// ordinary static file server with no repository behind it and no Python of ours in the process, and
// the whole import is done in a real browser against that copy.
//
// What this proves that the other browser tests do not: the files in the package are the files the
// product needs (no path still reaching into the checkout), the manifest's digests match the bytes
// shipped beside it, the engine starts from those bytes, a case opens, the comparison opens, and the
// tab reaches nothing outside the folder it was served from. Everything dropped is the shipped
// synthetic example; no researcher record is involved.
const assert = require('node:assert/strict');
const crypto = require('node:crypto');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {spawn} = require('node:child_process');
const {chromium} = require('playwright');

const argv = process.argv.slice(2);
const option = name => {const i = argv.indexOf(name); return i < 0 ? null : argv.splice(i, 2)[1]};
const keep = option('--keep');
const [python = 'python', port = '8939'] = argv;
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
const ANSWERS = [['tumor_dna', 'T17'], ['normal_dna', 'N17'], ['tumor_rna', 'R17'],
                 ['normal_source', 'blood_cell_dna'], ['primary_site', 'Skin'], ['biopsy_site', 'Liver'],
                 ['context_source', 'SYNTHETIC-INSTALL-01'], ['predictor', 'pVACseq'],
                 ['predictor_version', 'example-7.1.7'], ['binding_units', 'nM'],
                 ['data_origin', 'synthetic']];

function run(cmd, args, options) {
  return new Promise((resolve, reject) => {
    const child = spawn(cmd, args, {stdio: ['ignore', 'pipe', 'pipe'], ...options});
    let out = '';
    for (const stream of [child.stdout, child.stderr]) stream.on('data', d => {out += d.toString()});
    child.on('error', reject);
    child.on('exit', code => code === 0 ? resolve(out) : reject(new Error(cmd + ' exited ' + code + '\n' + out)));
  });
}

async function main() {
  // ---- 1. build the package into a folder of its own ------------------------------------------------
  const out = keep || fs.mkdtempSync(path.join(os.tmpdir(), 'helios-package-'));
  fs.rmSync(out, {recursive: true, force: true});
  const built = await run(python, ['-I', 'src/studio_bundle.py', '--out', out, '--version', 'clean-install-check'],
                          {cwd: root});
  assert.match(built, /files,/, built);
  ok('the package builds into an empty folder', built.trim().split('\n').pop());

  // ---- 2. the manifest describes the bytes that shipped beside it -----------------------------------
  const manifest = JSON.parse(fs.readFileSync(path.join(out, 'manifest.json'), 'utf8'));
  const listed = manifest.files || manifest;
  const entries = Array.isArray(listed) ? listed.map(f => [f.path, f.sha256]) : Object.entries(listed)
    .map(([name, info]) => [name, typeof info === 'string' ? info : (info || {}).sha256]);
  assert.ok(entries.length >= 15, 'the manifest lists the package: ' + entries.length + ' entries');
  for (const [name, want] of entries) {
    const file = path.join(out, name);
    assert.ok(fs.existsSync(file), name + ' is named in the manifest but is not in the package');
    if (!want) continue;
    const got = crypto.createHash('sha256').update(fs.readFileSync(file)).digest('hex');
    assert.equal(got, want, name + ' does not match its digest in the manifest');
  }
  ok('every file the manifest names is in the package and matches its digest', entries.length + ' files');

  // ---- 3. serve it with a plain static server, no repository behind it -------------------------------
  // The package is written for a site that serves index.html at the root and the rest of the folder
  // under /workspace/ (`python src/studio_bundle.py --out build/workspace`), so that is how it is laid
  // out here. http.server has no idea what Helios is: it hands out these files and nothing else.
  const site = fs.mkdtempSync(path.join(os.tmpdir(), 'helios-site-'));
  fs.mkdirSync(path.join(site, 'workspace'), {recursive: true});
  for (const name of fs.readdirSync(out)) {
    const where = name === 'index.html' ? path.join(site, name) : path.join(site, 'workspace', name);
    fs.copyFileSync(path.join(out, name), where);
  }
  server = spawn(python, ['-I', '-m', 'http.server', String(port), '--bind', '127.0.0.1', '--directory', site],
                 {stdio: ['ignore', 'pipe', 'pipe']});
  for (const stream of [server.stdout, server.stderr]) stream.on('data', d => {log += d.toString()});
  for (let i = 0; i < 100; i++) {
    try {
      const res = await fetch(origin + '/workspace/manifest.json');
      if (res.ok) break;
    } catch (err) { /* not up yet */ }
    await new Promise(r => setTimeout(r, 100));
  }

  browser = await chromium.launch();
  const context = await browser.newContext();
  const seen = [];
  context.on('request', r => seen.push(r.url()));
  const page = await context.newPage();
  const problems = [];
  page.on('pageerror', e => problems.push(String(e)));
  await page.goto(origin + '/', {waitUntil: 'load'});
  await page.locator('#choose').waitFor();
  await page.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null,
                             {timeout: 180000});
  ok('the engine starts from the packaged bytes, served by a file server that knows nothing about it');

  // ---- 4. a real import, answered in the page -------------------------------------------------------
  await page.setInputFiles('#upload', DROP);
  await page.locator('#modal[open]').waitFor();
  await page.locator('select[data-role="epitope_predictions"]').waitFor();
  for (const [field, value] of ANSWERS) {
    const box = page.locator(`[data-answer="${field}"]`);
    if (await box.evaluate(el => el.tagName) === 'SELECT') await box.selectOption(value);
    else await box.fill(value);
    await box.dispatchEvent('change');
  }
  await page.fill('#pr-title', 'Clean install check');
  await page.check('#pr-agree');
  await page.locator('[data-act=openProcessed]:visible').first().click();
  await Promise.race([page.locator('#case:not([hidden]) .trow').first().waitFor({timeout: 120000}),
                      page.locator('#content .error').waitFor({timeout: 120000}).then(async () => {
                        throw new Error('the packaged build refused the import: '
                                        + await page.innerText('#content .error'));
                      })]);
  const rows = await page.locator('#case:not([hidden]) .trow').count();
  assert.ok(rows > 0, 'the packaged engine opened a case with rows in it');
  ok('the shipped synthetic example opens into a reviewed case', rows + ' candidate rows');

  // ---- 5. the first screen's one action still works here --------------------------------------------
  await page.locator('[data-act=compareTargets]:visible').first().click();
  await page.locator('#modal[open] .targetCard').first().waitFor({timeout: 60000});
  const cards = await page.locator('#modal[open] .targetCard').count();
  assert.equal(cards, 3, 'the comparison shows three slots');
  ok('the shortlist comparison opens from the packaged build', cards + ' slots');

  // ---- 6. nothing was fetched from anywhere but the folder it was served from ------------------------
  const away = seen.filter(u => !u.startsWith(origin) && !u.startsWith('blob:') && !u.startsWith('data:'));
  assert.deepEqual(away, [], 'requests left the package: ' + away.join(', '));
  assert.deepEqual(problems, [], 'the page reported errors: ' + problems.join(' | '));
  ok('no request left the packaged origin', seen.length + ' requests, all local');

  fs.rmSync(site, {recursive: true, force: true});
  if (!keep) fs.rmSync(out, {recursive: true, force: true});
  else console.log('package kept in ' + out);
}

main().then(async () => {
  console.log('\n' + checks.length + ' checks passed');
  if (browser) await browser.close();
  if (server) server.kill();
  process.exit(0);
}).catch(async err => {
  console.error('\nFAILED: ' + (err && err.stack || err));
  if (log) console.error('--- server log ---\n' + log.slice(-2000));
  if (browser) await browser.close();
  if (server) server.kill();
  process.exit(1);
});
