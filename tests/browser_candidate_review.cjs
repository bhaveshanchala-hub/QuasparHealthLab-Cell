// node tests/browser_candidate_review.cjs PYTHON [PORT] [--shots FOLDER]
//
// Which three targets should a researcher review first? This drives that question through a real
// browser against a clean packaged build: open the shipped processed example, see the one primary
// action on the first screen, compare three distinct targets, read why one of them sits where it does,
// ask what a swap would change, make the swap, and watch the original recommendation stay reachable.
//
// It also checks the things that make the comparison trustworthy rather than merely present: the two
// alleles of one variant are one target and not two that agree, a value no file carried reads "not
// reported in these files", a reported zero stays a zero, every reading names its file and row, no
// learned model is claimed, and nothing the tab did sent a case value anywhere.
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
const [python = 'python', port = '8940'] = argv;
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

// What the report says, read here rather than asked of the engine.
const REPORT = read('results.all_epitopes.tsv').trim().split('\n').map(l => l.split('\t'));
const COLS = REPORT[0];
const col = name => COLS.indexOf(name);
const vcfPositions = new Set(read('paired.vcf').split('\n')
  .filter(l => l && !l.startsWith('#')).map(l => l.split('\t')[1]));
const joined = REPORT.slice(1)
  .filter(r => vcfPositions.has(String(Number(r[col('Start')]) + 1)));
const EXPECTED = joined.length;
const affinityOf = row => row[col('Median MT IC50 Score')];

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
    p.on('dialog', d => d.accept());

    // ---- 1. open the shipped processed example, exactly as a researcher would --------------------
    await p.goto(origin + '/', {waitUntil: 'load'});
    await p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null,
                            {timeout: 180000});
    await p.setInputFiles('#upload', DROP);
    await dialog().waitFor();
    for (const [field, value] of [['tumor_dna', 'T17'], ['normal_dna', 'N17'], ['tumor_rna', 'R17'],
                                  ['normal_source', 'blood_cell_dna'], ['primary_site', 'Skin'],
                                  ['biopsy_site', 'Liver'], ['context_source', 'SYNTHETIC-PATH-01'],
                                  ['predictor', 'pVACseq'], ['predictor_version', 'example-7.1.7'],
                                  ['binding_units', 'nM'], ['data_origin', 'synthetic']])
      await answer(field, value);
    await p.fill('#pr-title', 'Comparison example');
    await p.check('#pr-agree');
    await act('openProcessed');
    await Promise.race([p.locator('#case:not([hidden]) .trow').first().waitFor(),
                        p.locator('#content .error').waitFor().then(async () =>
                          {throw new Error('refused: ' + await p.innerText('#content .error'))})]);
    await p.locator('#profile .profile').waitFor();
    assert.equal(await p.locator('#case:not([hidden]) .trow').count(), EXPECTED,
                 'the case holds one row per report row that joined');
    ok('the shipped processed example opens as one case', EXPECTED + ' candidate rows');

    // ---- 2. the first screen leads with one action: compare the shortlist ------------------------
    const bar = p.locator('#compareBar .compareBar');
    await bar.waitFor();
    assert.match(await bar.innerText(), /Which targets should be reviewed first/,
                 'the first screen asks the question the researcher came with');
    // The draft opens with the starting set the binding order proposes, so the action already names
    // what it would compare rather than asking the researcher to discover it.
    assert.match(await bar.innerText(), /3 distinct targets from 3 selected rows/,
                 'the starting set is already counted as targets: ' + await bar.innerText());
    assert.equal(await p.locator('#compareBar [data-act=compareTargets]').count(), 1,
                 'exactly one primary compare action');
    // The action sits above the table and the draft, on the first screen, not behind a menu.
    const order = await p.evaluate(() => {
      const ids = ['compareBar', 'profile', 'draft'];
      return ids.map(id => document.getElementById(id)?.getBoundingClientRect().top ?? null);
    });
    assert.ok(order[0] !== null && order[0] < order[1] && order[1] < order[2],
              'the compare action is above the profile card and the draft: ' + JSON.stringify(order));
    await shot('01-first-screen');
    ok('one primary action to compare the shortlist sits on the first screen');

    // ---- 3. an empty shortlist is explained, not silently empty ----------------------------------
    const clearDraft = async () => {
      for (;;) {
        const marks = p.locator('.trow [data-act=toggle][aria-pressed="true"]');
        if (!await marks.count()) break;
        await marks.first().click();
      }
    };
    await clearDraft();
    await p.waitForFunction(() => /Select up to 3 targets/.test(
      document.getElementById('compareBar')?.innerText || ''));
    await act('compareTargets');
    await dialog().waitFor();
    const nothing = await p.innerText('#content');
    assert.match(nothing, /No targets were chosen yet/, 'the empty comparison says why it is empty');
    assert.equal((nothing.match(/Empty/g) || []).length, 3, 'all three slots are shown as empty');
    await shot('02-no-targets-chosen');
    await act('close');
    ok('a comparison with nothing chosen explains the empty slots');

    // ---- 4. choose the two candidates the demonstration names ------------------------------------
    // The 41 nM prediction is the stronger one with no variant-specific RNA; the 72 nM candidate
    // reports a fraction of 0.25 at depth 40. Both are in the same gene at 42 TPM.
    const pickByAffinity = async value => {
      const i = await p.locator('#case:not([hidden]) .trow').evaluateAll((rows, want) =>
        rows.findIndex(r => r.querySelector('.num')?.textContent.trim() === want), value);
      assert.ok(i >= 0, 'a row with binding ' + value + ' is in the table');
      await p.locator(`.trow [data-act=toggle][data-i="${i}"]`).click();
      return i;
    };
    const rowAt = async value => {
      const i = await p.locator('#case:not([hidden]) .trow').evaluateAll((rows, want) =>
        rows.findIndex(r => r.querySelector('.num')?.textContent.trim() === want), value);
      assert.ok(i >= 0, 'a row with binding ' + value + ' is in the table');
      return i;
    };
    const strongRow = await pickByAffinity('41');
    const weakerRow = await pickByAffinity('72');
    await p.waitForFunction(() => /2 distinct targets/.test(
      document.getElementById('compareBar')?.innerText || ''));
    assert.match(await bar.innerText(), /2 distinct targets from 2 selected rows/,
                 'the action counts distinct targets, not rows: ' + await bar.innerText());
    ok('the primary action counts distinct targets as the draft changes');

    // ---- 5. the required demonstration, side by side ---------------------------------------------
    await act('compareTargets');
    await dialog().waitFor();
    await p.locator('#content .targetCard').first().waitFor();
    const cards = p.locator('#content .three > .targetCard');
    assert.equal(await cards.count(), 3, 'three slots, two filled and one empty');
    const first = await cards.nth(0).innerText();
    const second = await cards.nth(1).innerText();
    assert.match(first, /\b41 nM\b/, 'the stronger prediction with its unit');
    assert.match(second, /\b72 nM\b/, 'the other prediction with its unit');
    for (const text of [first, second])
      assert.match(text, /42 TPM/, 'both targets show the gene-level expression they share');
    assert.match(first, /Variant-specific RNA[\s\S]{0,80}not reported in these files/,
                 'the stronger prediction says its variant RNA is not reported');
    assert.match(second, /0\.25 of 40 reads carry the variant/,
                 'the other target states its fraction of its own depth');
    // Predicted and measured are not merged, and no measured assay is claimed for either.
    for (const text of [first, second]) {
      assert.match(text, /Predicted affinity/);
      assert.match(text, /Predicted percentile/);
      assert.match(text, /T-cell recognition[\s\S]{0,80}not reported in these files/,
                   'recognition is reported absent, never negative');
      assert.ok(!/Negative/i.test(text), 'nothing reads as a negative result: ' + text.slice(0, 200));
      assert.match(text, /two different quantities/,
                   'an affinity and a percentile are said to be different quantities');
    }
    // Every reading names the file and the row it came from.
    assert.ok((await cards.nth(0).locator('.src').count()) >= 3,
              'the readings name the files and rows they came from');
    assert.match(await cards.nth(0).innerText(), /results\.all_epitopes\.tsv · row \d+/,
                 'a source line names the researcher\'s own file and a physical row');
    // The empty slot keeps its place and says why.
    assert.match(await cards.nth(2).innerText(), /fewer than 3 distinct targets/,
                 'the third slot explains itself');
    await shot('03-three-targets');
    ok('the 41 nM and 72 nM targets are compared with their shared gene RNA and their own variant RNA');

    // ---- 6. the reported zero stays a zero -------------------------------------------------------
    await act('close');
    await clearDraft();
    const zeroRow = await rowAt('119');
    await p.locator(`.trow [data-act=toggle][data-i="${zeroRow}"]`).click();
    await act('compareTargets');
    await dialog().waitFor();
    await p.locator('#content .targetCard').first().waitFor();
    const zeroText = await p.locator('#content .three > .targetCard').first().innerText();
    assert.match(zeroText, /0 of 28 reads carry the variant/,
                 'a reported zero is shown as zero, not as missing: ' + zeroText.slice(0, 400));
    assert.ok(!/Variant-specific RNA fraction\s*\n?\s*not reported/.test(zeroText),
              'the zero is not folded into "not reported in these files"');
    ok('a reported zero fraction stays visible as a zero');

    // ---- 7. two alleles of one variant are one target, with both rows inside it -------------------
    await act('close');
    await clearDraft();
    const sameVariant = joined
      .map((r, i) => ({i, key: r[col('Chromosome')] + ':' + r[col('Start')]}))
      .reduce((acc, r) => {(acc[r.key] ||= []).push(r.i); return acc}, {});
    const pair = Object.values(sameVariant).find(list => list.length > 1);
    assert.ok(pair, 'the fixture carries two rows of one variant');
    for (const value of pair.map(i => affinityOf(joined[i]))) await pickByAffinity(value);
    await act('compareTargets');
    await dialog().waitFor();
    await p.locator('#content .targetCard').first().waitFor();
    const folded = await p.innerText('#content');
    assert.equal(await p.locator('#content .three > .targetCard:not(.empty)').count(), 1,
                 'two alleles of one variant make one target, not two');
    assert.match(folded, /another transcript or allele of/,
                 'the folded row is named with the reason it was folded');
    assert.match(folded, /2 rows in the report name this one variant/,
                 'both underlying rows are kept and counted inside the target');
    const alleles = (folded.match(/HLA-[A-Z]\*\d\d:\d\d/g) || []);
    assert.ok(new Set(alleles).size >= 2, 'both alleles of the variant are still shown: ' + alleles);
    ok('three rows of one variant are one assay target and no row is dropped');

    // ---- 8. why this target? ---------------------------------------------------------------------
    await act('close');
    await p.locator(`.trow[data-act=detail][data-i="${strongRow}"] .target`).click();
    await dialog().waitFor();
    assert.equal(await p.locator('[data-act=whyTarget]').count(), 1,
                 'the target panel offers "Why this target?"');
    await act('whyTarget');
    await p.locator('#content .targetCard').first().waitFor();
    const why = await p.innerText('#content');
    assert.match(why, /predicted affinity, strongest first/, 'the actual ordering rule is named');
    assert.match(why, /\d+ of \d+ candidate rows with a predicted affinity/,
                 'where this target sits in that order: ' + why.slice(0, 200));
    assert.match(why, /No learned model contributed to this order/,
                 'no model is claimed for the order');
    assert.match(why, /not reported in these files/, 'missing evidence is highlighted, not hidden');
    await shot('04-why-this-target');
    ok('"Why this target?" explains the real ordering rule and names what is missing');

    // ---- 9. what changes if I swap it? ------------------------------------------------------------
    await act('close');
    // The draft holds the 41 nM target, whose variant-specific RNA is missing. Swapping in the 72 nM
    // target, which reports 0.25 of 40 reads, should be reported as gaining that measurement.
    await clearDraft();
    await p.locator(`.trow [data-act=toggle][data-i="${strongRow}"]`).click();
    await p.locator(`.trow[data-act=detail][data-i="${weakerRow}"] .target`).click();
    await dialog().waitFor();
    await act('swapTarget');
    await p.locator('.swapPick').waitFor();
    const leaving = await p.locator('.swapPick [data-act=swapRun]').first()
      .getAttribute('data-out');
    await p.locator('.swapPick [data-act=swapRun]').first().click();
    await p.locator('#content .targetCard').first().waitFor();
    const swap = await p.innerText('#content');
    assert.match(swap, /Gained[\s\S]{0,60}variant-specific RNA/,
                 'the swap says which measurement is gained: ' + swap.slice(0, 300));
    assert.match(swap, /same specimen of the same patient/,
                 'the swap states that both targets are from the same specimen');
    assert.match(swap, /not which target is more likely/,
                 'a gain is not presented as a better chance of a response');
    await shot('05-what-a-swap-changes');
    ok('"What changes if I swap it?" reports gained and lost evidence by specimen and assay');

    // ---- 10. a manual edit changes the draft only --------------------------------------------------
    const before = await p.evaluate(() => document.getElementById('draft').innerText);
    await act('swapApply');
    await p.waitForFunction(b => document.getElementById('draft').innerText !== b, before);
    const draft = await p.innerText('#draft');
    assert.match(draft, /Unsaved changes/, 'the swap changed the draft and nothing else');
    assert.ok(/data-act="reset"/.test(await p.innerHTML('#draft')) || /Reset/.test(draft),
              'the original recommendation is still reachable under Reset');
    assert.equal(await p.evaluate(async () =>
      (await window.HELIOS_BRIDGE.call('/api/vaccine-cases')).cases[0].revisions), 1,
      'a draft edit created no evidence revision');
    ok('a swap changes the draft while the original recommendation stays reachable');

    // ---- 11. a refusal is shown as a refusal -------------------------------------------------------
    const refused = await p.evaluate(async () => {
      try {
        const listed = await window.HELIOS_BRIDGE.call('/api/vaccine-cases');
        await window.HELIOS_BRIDGE.call(
          '/api/vaccine-cases/' + listed.cases[0].case_id + '/compare',
          {candidate_ids: ['NOT-A-CANDIDATE'], revision: 9});
        return null;
      } catch (err) {return {status: err.status, message: err.message}}
    });
    assert.ok(refused, 'comparing a revision that is not in the workspace is refused');
    assert.equal(refused.status, 409);
    assert.match(refused.message, /evidence revision/, refused.message);
    ok('a comparison of a revision this workspace does not hold is refused', refused.message);

    // ---- 11b. the downloaded record carries the engine's own order ---------------------------------
    // A ranking that is right in the engine and subtly different in the file a researcher keeps is the
    // failure this check exists for. The record the page writes is compared against the engine's answer
    // for the same revision, read back through the same worker.
    await act('reset');                       // back to the recommendation the engine proposed
    await p.waitForFunction(() => !/Unsaved changes/.test(document.getElementById('draft').innerText));
    const exported = await p.evaluate(async () => {
      const kept = [];
      const real = window.URL.createObjectURL;
      window.URL.createObjectURL = blob => {kept.push(blob); return real.call(window.URL, blob)};
      document.querySelector('[data-act=export]').click();
      await new Promise(r => setTimeout(r, 300));
      window.URL.createObjectURL = real;
      const text = await kept[kept.length - 1].text();
      const listed = await window.HELIOS_BRIDGE.call('/api/vaccine-cases');
      const engine = await window.HELIOS_BRIDGE.call(
        '/api/vaccine-cases/' + listed.cases[0].case_id + '/studio');
      return {record: JSON.parse(text), ordering: engine.ordering, rows: engine.rows.map(r => r.id)};
    });
    assert.deepEqual(exported.record.starting_set, exported.ordering.starting_set,
                     'the exported starting set is the engine\'s starting set');
    assert.deepEqual(exported.record.targets.map(t => t.id), exported.ordering.starting_set,
                     'the exported targets are those same rows, in that order');
    assert.equal(exported.record.order.method, exported.ordering.method);
    assert.equal(exported.record.order.binder_threshold, exported.ordering.binder_threshold);
    assert.deepEqual(exported.record.order.folded_into_starting_set,
                     exported.ordering.folded_into_starting_set,
                     'any row folded out of the draft is named in the record too');
    assert.equal(exported.record.order.learned_model_used, false,
                 'no learned model contributed to this order');
    assert.equal(new Set(exported.record.starting_set).size, 3,
                 'the record keeps three distinct rows: ' + JSON.stringify(exported.record.starting_set));
    ok('the downloaded record reproduces the engine order, starting set and threshold');

    // ---- 11c. the shortlist goes to a laboratory and the answers come back -------------------------
    // The whole §6 round trip through the page: lock the three the engine proposed, download the coded
    // manifest and the blinded template, fill the template in, read it back, and see what the result is
    // allowed to claim. The template must carry no prediction - that is what keeps the readout blinded.
    await act('labTesting');
    await dialog().waitFor();
    await p.locator('[data-act=lockShortlist]').waitFor();
    await p.locator('#labEndpoint').fill('pre-existing T-cell recognition by IFN-g ELISPOT, any sample');
    await shot('08-plan-laboratory-testing');
    await act('lockShortlist');
    await p.locator('[data-act=labOutcomes]').waitFor();
    const lab = await p.evaluate(async () => {
      const listed = await window.HELIOS_BRIDGE.call('/api/vaccine-cases');
      const key = listed.cases[0].case_id;
      const state = await window.HELIOS_BRIDGE.call(
        '/api/vaccine-cases/' + key + '/validation');
      const engine = await window.HELIOS_BRIDGE.call('/api/vaccine-cases/' + key + '/studio');
      return {key, state, starting_set: engine.ordering.starting_set};
    });
    assert.ok(lab.state.frozen, 'locking the shortlist froze it through the case engine');
    assert.deepEqual(lab.state.manifest.selections.locked_shortlist, lab.starting_set,
                     'the manifest locks the shortlist the researcher saw');
    assert.deepEqual(lab.state.manifest.selections.binding_order_shortlist, lab.starting_set,
                     'and records what the binding order would have chosen, at the freeze');
    assert.equal(lab.state.manifest.ranking_sha256, lab.state.recorded.ranking_sha256,
                 'the manifest carries the digest of the freeze it came from');
    const sheet = lab.state.template.text;
    const header = sheet.split('\r\n')[0];
    const body = sheet.trim().split('\r\n').slice(1);
    assert.equal(body.length, lab.state.manifest.to_assay.length, 'a row per candidate to assay');
    for (const word of ['rank', 'affinity', 'predict', 'score', 'nm']) {
      assert.ok(!sheet.toLowerCase().includes(word),
                'the blinded template must not carry "' + word + '": ' + sheet);
    }
    assert.deepEqual(body.map(line => line.split(',')[0]), body.map(line => line.split(',')[0]).sort(),
                     'its rows are sorted by identifier, not by rank');
    // Fill it in the way a laboratory would: one positive, the rest negative, every column answered.
    const filled = [header].concat(body.map((line, i) => {
      const cell = line.split(',');
      return [cell[0], cell[1], cell[2], 'yes', i === 0 ? 'positive' : 'negative', 'baseline', 'blood',
              'IFN-g ELISPOT', '>=50 SFC per 1e6 over background', 'ok', 'none',
              'run 2026-12-21 plate 4', ''].join(',');
    })).join('\r\n') + '\r\n';
    const scored = await p.evaluate(async ([key, text]) => await window.HELIOS_BRIDGE.call(
      '/api/vaccine-cases/' + key + '/validation-outcomes', {text}), [lab.key, filled]);
    assert.equal(scored.outcomes.version, 1, 'the readout was accepted once');
    assert.ok(scored.score.comparable,
              'both orders chose the same three here, so the comparison is supported');
    assert.equal(scored.score.methods.locked_shortlist.positives.length, 1);
    assert.deepEqual(scored.score.missing_counterfactual, []);
    const noReason = await p.evaluate(async ([key, text]) => {
      try {
        await window.HELIOS_BRIDGE.call('/api/vaccine-cases/' + key + '/validation-outcomes', {text});
        return null;
      } catch (err) { return err.message }
    }, [lab.key, filled.replace('positive', 'negative')]);
    assert.ok(/needs an explicit reason/.test(noReason || ''),
              'a correction without a reason is refused: ' + noReason);
    const after = await p.evaluate(async key => await window.HELIOS_BRIDGE.call(
      '/api/vaccine-cases/' + key + '/validation'), lab.key);
    assert.equal(after.versions.length, 1, 'the refused correction stored nothing');
    assert.equal(after.contribution.enabled, false,
                 'the contribution process stays disabled in the shipped build');
    await act('close');
    await act('labTesting');                  // reopened, so the panel shows the result it now holds
    await p.locator('[data-act=labOutcomes]').waitFor();
    const shown = await p.locator('#content').innerText();
    assert.ok(/Every candidate both methods chose was assayed/.test(shown),
              'the panel says what the assays support: ' + shown.slice(0, 400));
    assert.ok(/1 of 3 positive/.test(shown), 'and what each order found: ' + shown.slice(0, 400));
    await shot('09-laboratory-result');
    await act('close');
    ok('a locked shortlist exports a coded manifest and a blinded template, and the answers score once');

    // ---- 12. the same comparison on a phone --------------------------------------------------------
    await p.setViewportSize({width: 390, height: 844});
    await p.locator('#compareBar .compareBar').waitFor();
    const narrow = await p.evaluate(() => {
      const el = document.querySelector('#compareBar [data-act=compareTargets]');
      const r = el.getBoundingClientRect();
      return {visible: r.width > 0 && r.height > 0, width: r.width,
              scroll: document.documentElement.scrollWidth, inner: window.innerWidth};
    });
    assert.ok(narrow.visible, 'the primary action is reachable on a phone');
    assert.ok(narrow.scroll <= narrow.inner + 1,
              'the first screen does not scroll sideways on a phone: ' + JSON.stringify(narrow));
    await shot('06-mobile-first-screen');
    await act('compareTargets');
    await dialog().waitFor();
    await p.locator('#content .targetCard').first().waitFor();
    const stacked = await p.evaluate(() => {
      const list = [...document.querySelectorAll('#content .three > .targetCard')];
      return {count: list.length, tops: list.map(el => Math.round(el.getBoundingClientRect().top)),
              overflow: document.querySelector('#modal').scrollWidth
                      - document.querySelector('#modal').clientWidth};
    });
    assert.equal(stacked.count, 3, 'all three slots are still there on a phone');
    assert.ok(new Set(stacked.tops).size === stacked.tops.length,
              'the targets stack rather than being squeezed into three columns');
    assert.ok(stacked.overflow <= 1, 'the comparison does not scroll sideways: ' + stacked.overflow);
    await shot('07-mobile-three-targets');
    await act('close');
    await p.setViewportSize({width: 1440, height: 900});
    ok('the comparison stacks on a phone with all three slots and no sideways scroll');

    // ---- 13. nothing left this machine -------------------------------------------------------------
    const outside = sent.filter(r => r.origin !== origin);
    assert.deepEqual(outside, [], 'a request left this origin: ' + JSON.stringify(outside));
    const leaked = sent.filter(r => /SYNTHETIC-017|BX-02|T17|N17|R17|0\.25/.test(r.body + r.line));
    assert.deepEqual(leaked, [], 'a case value was put in a request: ' + JSON.stringify(leaked));
    assert.deepEqual(problems, [], 'the page reported problems: ' + problems.join('; '));
    ok('no request left this origin and no case value was sent', sent.length + ' requests, all local');

    console.log('\n' + checks.length + ' checks passed');
  } catch (err) {
    console.error('\nFAILED: ' + (err && err.stack || err));
    if (log.trim()) console.error('\nserver log:\n' + log.slice(-1500));
    process.exitCode = 1;
  } finally {
    if (browser) await browser.close();
    await stop();
  }
})();
