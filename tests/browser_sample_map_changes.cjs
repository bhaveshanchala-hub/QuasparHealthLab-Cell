// node tests/browser_sample_map_changes.cjs PYTHON [PORT]
//
// What changed?, in the desktop product's own Sample Map page, driven in a real browser: load the
// built-in example, keep a draft of three targets on Surface display, load the example's corrected
// revision, and read what the page says changed. The expected rows are the ones the engine test holds
// for the same pair, so this check is about the interface showing them, not about the rule.
//
// Fictional built-in records only. The page talks to a loopback server started here and stopped again.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {spawn} = require('node:child_process');
const {chromium} = require('playwright');

const [python = 'python', port = '8954'] = process.argv.slice(2);
const root = path.resolve(__dirname, '..');
const origin = 'http://127.0.0.1:' + port;
const work = fs.mkdtempSync(path.join(os.tmpdir(), 'helios-smc-'));
const checks = [];
const ok = (name, detail) => {checks.push(name); console.log('ok  ' + name + (detail ? '  — ' + detail : ''))};
let server, browser, log = '';

async function start() {
  server = spawn(python, ['-I', 'src/workspace.py', '--work-dir', work, 'serve', '--port', port],
                 {cwd: root, stdio: ['ignore', 'pipe', 'pipe']});
  server.stdout.on('data', d => {log += d});
  server.stderr.on('data', d => {log += d});
  for (let i = 0; i < 200; i++) {
    if (server.exitCode != null) throw new Error('the server exited: ' + log.slice(-400));
    try {if ((await fetch(origin + '/sample-map')).ok) return;} catch {}
    await new Promise(r => setTimeout(r, 200));
  }
  throw new Error('the server did not answer: ' + log.slice(-400));
}

(async () => {
  try {
    await start();
    browser = await chromium.launch({headless: true});
    const context = await browser.newContext({viewport: {width: 1440, height: 950}});
    const p = await context.newPage();
    p.setDefaultTimeout(30000);
    const problems = [];
    p.on('pageerror', e => problems.push('pageerror: ' + e));

    await p.goto(origin + '/sample-map', {waitUntil: 'load'});
    await p.locator('#empty:not([hidden]) button, #scroller table tbody tr').first().waitFor();

    // The built-in example, if the page opened empty.
    const loadExample = p.locator('#empty:not([hidden]) button').first();
    if (await loadExample.count()) await loadExample.click();
    await p.waitForFunction(() => typeof doc !== 'undefined' && doc && doc.map_id === 'SM-EXAMPLE',
                            null, {timeout: 30000});   // `doc` is a script-level binding, not a window property
    ok('the example map opens in the desktop Sample Map');

    // Surface display, and the three targets the answer key uses.
    await p.locator('#modes button[data-mode="1"]').click();
    const want = ['SYNTHETIC-C06', 'SYNTHETIC-C02', 'SYNTHETIC-C19'];
    const draftNow = () => p.evaluate(() => draft.slice());
    for (const id of want)
      if (!(await draftNow()).includes(id)) await p.locator(`[data-target="${id}"]`).click();
    for (const id of (await draftNow()))
      if (!want.includes(id)) await p.locator(`[data-target="${id}"]`).click();
    assert.deepEqual((await draftNow()).slice().sort(), [...want].sort());
    ok('the draft holds the three targets of the comparison, on Surface display',
       (await draftNow()).join(' '));

    // What changed?, before there is anything to compare with.
    await p.locator('#views button[data-view=changes]').click();
    await p.locator('#changes:not([hidden])').waitFor();
    const first = await p.innerText('#changes');
    assert.match(first, /one evidence revision/i, 'the page says there is nothing to compare with yet');
    assert.ok(await p.locator('#example-revision').count(), 'and offers the example revision');
    ok('with one revision the page says so instead of inventing a comparison');

    // The corrected revision of the same example.
    await p.locator('#example-revision').click();
    await p.waitForFunction(() => typeof doc !== 'undefined' && doc && doc.revision === 2,
                            null, {timeout: 30000});
    await p.locator('#changes:not([hidden])').waitFor();
    await p.waitForFunction(() => {
      const shown = document.querySelector('#changes').innerText;
      return !/one evidence revision/i.test(shown) && !/Comparing/i.test(shown);
    }, null, {timeout: 60000});                      // the comparison is computed after the panel is drawn
    const text = await p.innerText('#changes');
    assert.deepEqual((await draftNow()).slice().sort(), [...want].sort(),
                     'the draft survived the revision');
    ok('the corrected revision loads and the comparison stays on the same three targets');

    // The four specimen calls of this pair. These are the engine's own answer for the built-in example
    // against its built-in revision, read out of sample_map.changes with the same selection and
    // measurement: Core, Margin and Node keep their call, and Liver stops being a negative because the
    // one record that made it negative is no longer reported.
    const lines = text.split('\n').map(line => line.trim()).filter(Boolean);
    const callOf = name => {
      const at = lines.findIndex(line => line === name);
      assert.ok(at >= 0, 'the change report names ' + name + ': ' + lines.slice(0, 12).join(' / '));
      return [lines[at + 1], lines[at + 2]];
    };
    assert.deepEqual(callOf('Core'), ['Positive', 'Positive']);
    assert.deepEqual(callOf('Margin'), ['Positive', 'Positive']);
    assert.deepEqual(callOf('Node'), ['Positive', 'Positive']);
    assert.deepEqual(callOf('Liver'), ['Negative', 'Unresolved'],
                     'the only call that moves is Liver, from negative to unresolved');
    ok('the four specimen calls match the engine: only Liver moves, negative to unresolved');

    // A call that did not move still says whether a record underneath it did, and a call that moved
    // names the record responsible, with the file and row on both sides.
    assert.match(text, /No selected record changed/, 'a genuinely unchanged specimen says so');
    assert.match(text, /The call is the same\. 1 selected record changed underneath it/,
                 'and a specimen whose record moved without changing the call says that instead');
    assert.match(text, /C19[^\n]*Negative\s*→\s*Unreported/, 'the record behind the Liver change is named');
    assert.match(text, /row \d+[^\n]*row \d+/, 'with the earlier and later row');
    assert.match(text, /Helios-Synthetic\.csv/, 'the earlier file is named');
    assert.match(text, /Helios-Synthetic-revised\.csv/, 'and the later one');
    // The engine's totals for this pair are three positive specimens of four on each side, and the panel
    // leads with that count rather than with a difference that is not there.
    const count = text.match(/(\d+)\s*\/\s*(\d+)/);
    assert.ok(count, 'the panel shows the specimen count: ' + lines.slice(0, 6).join(' / '));
    assert.deepEqual([count[1], count[2]], ['3', '4'], 'three of four specimens positive, as the engine has it');
    ok('each change names its record and both source locations; the count reads ' + count[0]);

    // The earlier revision is still there to go back to.
    const options = await p.locator('#against option').allInnerTexts();
    assert.ok(options.some(o => /Revision 1/.test(o)), 'revision 1 is still listed: ' + options.join(' | '));
    ok('the earlier revision is kept and can be chosen again', options.join(' | '));

    assert.deepEqual(problems, [], 'the page reported no errors');
    ok('no page error');

    console.log(`\n${checks.length} checks passed`);
  } catch (error) {
    console.error('\nFAILED: ' + (error && error.message));
    console.error(error);
    process.exitCode = 1;
  } finally {
    if (browser) await browser.close();
    if (server && server.exitCode === null) await new Promise(r => {server.once('exit', r); server.kill()});
    fs.rmSync(work, {recursive: true, force: true});
  }
})();
