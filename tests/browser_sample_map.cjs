// node tests/browser_sample_map.cjs PYTHON [PORT] [--pilot FOLDER] [--shots FOLDER]
//
// Drives the Sample Map view in a real browser against the local Helios server. Every check is a
// correctness check on fictional records. Nothing here measures research accuracy or time saved.
// --pilot runs the kit's two participant cases against its coordinator key (never stored here).
// --shots writes screenshots of the states a reviewer will want to see.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {spawn} = require('node:child_process');
const {chromium} = require('playwright');
const argv = process.argv.slice(2);
const option = name => {const i = argv.indexOf(name); return i < 0 ? null : argv.splice(i, 2)[1]};
const pilot = option('--pilot'), shots = option('--shots');
const [python = 'python', port = '8926'] = argv;
const root = path.resolve(__dirname, '..');
const work = fs.mkdtempSync(path.join(os.tmpdir(), 'helios-sample-map-'));
const origin = 'http://127.0.0.1:' + port, url = origin + '/sample-map';
let server, browser;
async function start(){
  server = spawn(python, ['-I', 'src/workspace.py', '--work-dir', work, 'serve', '--port', port], {cwd: root, stdio: 'inherit'});
  for(let i = 0; i < 100; i++){
    if(server.exitCode != null) throw new Error('Workspace exited');
    try {if((await fetch(url)).ok) return;} catch {}
    await new Promise(resolve => setTimeout(resolve, 180));
  }
  throw new Error('Workspace did not respond');
}
async function stop(){
  if(server && server.exitCode === null && server.signalCode === null) await new Promise(r => {server.once('exit', r); server.kill()});
}
// A small CSV reader for the exported audit table (quoted fields, doubled quotes, CRLF).
function table(text){
  const rows = []; let row = [], value = '', quoted = false;
  for(let i = 0; i < text.length; i++){
    const c = text[i];
    if(quoted){if(c === '"'){if(text[i + 1] === '"'){value += '"'; i++} else quoted = false} else value += c}
    else if(c === '"') quoted = true;
    else if(c === ','){row.push(value); value = ''}
    else if(c === '\n'){row.push(value); rows.push(row); row = []; value = ''}
    else if(c !== '\r') value += c;
  }
  const [head, ...body] = rows;
  return body.map(r => Object.fromEntries(head.map((h, i) => [h, r[i]])));
}
const combos = (items, n) => n === 0 ? [[]] : items.flatMap((x, i) => combos(items.slice(i + 1), n - 1).map(rest => [x, ...rest]));
const post = async (route, body) => {
  const res = await fetch(origin + route, {method: 'POST', headers: {'Content-Type': 'application/json', 'X-QHL-Workspace': '1'}, body: JSON.stringify(body)});
  return {status: res.status, data: await res.json()};
};
(async () => {
  try{
    await start();
    browser = await chromium.launch({headless: true});
    const context = await browser.newContext({viewport: {width: 1366, height: 768}, acceptDownloads: true});
    const p = await context.newPage();
    p.setDefaultTimeout(8000);
    const errors = [], outside = [], refused = [];
    p.on('pageerror', e => errors.push(String(e)));
    // The browser logs every refusal the server sends on purpose. Those are counted, not ignored.
    p.on('console', m => {if(m.type() === 'error') (/status of 409/.test(m.text()) ? refused : errors).push(m.text())});
    p.on('request', r => {if(!r.url().startsWith(origin) && !r.url().startsWith('blob:') && !r.url().startsWith('data:')) outside.push(r.url())});
    const shot = async (name, target = p, fullPage = true) => {if(shots){fs.mkdirSync(shots, {recursive: true}); await target.screenshot({path: path.join(shots, name + '.png'), fullPage})}};
    const ready = () => p.waitForFunction(() => typeof doc !== 'undefined' && doc && document.querySelector('#matrix tr'));
    const src = await (await fetch(origin + '/api/sample-map/template.csv')).text();
    const lines = src.trim().split('\r\n');
    const records = lines.slice(1).map(l => l.split(','));
    const targets = [...new Set(records.map(r => r[0]))], sites = [...new Set(records.map(r => r[2]))];
    const key = new Map(records.map(r => [r[2] + '|' + r[0], r]));
    const dialogText = () => p.locator('#dialog').innerText();
    const save = async button => {
      const [download] = await Promise.all([p.waitForEvent('download'), p.click(button)]);
      return fs.readFileSync(await download.path(), 'utf8');
    };
    const give = (text, name = 'example.csv') => ({name, mimeType: 'text/csv', buffer: Buffer.from(text)});

    // ---- the Studio home offers the view, and the view leads back -----------------------------------
    await p.goto(origin + '/vaccine-cases', {waitUntil: 'networkidle'});
    await p.click('#sampleMap');
    await p.waitForURL(/\/sample-map/);
    await ready();
    assert.equal(await p.locator('.trail a').getAttribute('href'), '/vaccine-cases');

    // ---- the example: same count, different specimens ----------------------------------------------
    assert.equal((await p.locator('#swap').textContent()).trim(), 'Swap C19 for C08');
    assert.ok((await p.locator('#swap').boundingBox()).y < 768, 'The swap is on the first screen');
    // Before the swap Node is Positive, and the page still says what is unknown there.
    assert.deepEqual(await p.locator('.compare .chip').allInnerTexts(), ['Positive', 'Positive', 'Positive', 'Positive', 'Positive', 'Positive', 'Negative', 'Negative']);
    assert.deepEqual(await p.locator('.compare .gap').allInnerTexts(), ['Still unknown in draft · C02 (Unreported)']);
    await shot('01-example-start');
    await p.click('#swap');
    assert.equal((await p.locator('.big').innerText()).split('3 / 4').length - 1, 2);
    const insight = await p.locator('.insight').innerText();
    assert.ok(insight.includes('Node lost') && insight.includes('Liver gained'), insight);
    assert.deepEqual(await p.locator('.compare .chip').allInnerTexts(), ['Positive', 'Positive', 'Positive', 'Positive', 'Positive', 'Unresolved', 'Negative', 'Positive']);
    assert.deepEqual(await p.locator('.compare .gap').allInnerTexts(), ['Still unknown in draft · C02 (Unreported)']);
    assert.ok((await p.locator('#definition').innerText()).includes('Counts refer to sampled specimens only'));
    await shot('02-example-swapped');
    await p.click('[data-id=SYNTHETIC-C02][data-site=SYNTH-Node]');
    let text = await dialogText();
    assert.ok(text.includes('Unreported') && text.includes('row 19'), text);
    assert.ok(text.includes('Record') && text.includes('revision'), text);
    await shot('03-source-detail', p, false);     // a dialog covers the window, not the whole page
    await p.keyboard.press('Escape');
    await p.click('[data-id=SYNTHETIC-C05][data-site=SYNTH-Liver]');
    assert.ok((await dialogText()).includes('No matching row'));
    await p.keyboard.press('Escape');
    await p.click('#export');
    const svg = await save('#svg');
    assert.ok(svg.startsWith('<svg') && svg.includes('SYNTHETIC CASE') && svg.includes('C19') && svg.includes('C08') && svg.includes('helios-sample-map-rule/1'));
    assert.ok(!/<script|onload=|href=/i.test(svg));
    if(shots) fs.writeFileSync(path.join(shots, 'Example-Comparison.svg'), svg);
    const audit = table(await save('#csv'));
    assert.equal(audit.length, 32);
    assert.equal(audit.filter(r => r.call === 'No row').length, 1);
    for(const r of audit){
      const rec = key.get(r.specimen + '|' + r.candidate_id);
      assert.equal(r.source_field, 'displayed');
      assert.equal(r.map_id, 'SM-EXAMPLE');
      if(rec) assert.deepEqual(records[Number(r.source_row) - 2], rec);
    }
    await p.keyboard.press('Escape');
    console.log('PASS Studio link, example swap, unresolved and missing records, source detail, SVG and full audit CSV');

    // ---- layout at eight widths, three measurements --------------------------------------------------
    for(const width of [320, 375, 390, 768, 960, 1024, 1280, 1440]){
      await p.setViewportSize({width, height: 860});
      for(const mode of [0, 1, 2]){
        await p.click('[data-mode="' + mode + '"]');
        assert.ok(await p.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1), 'No sideways scroll at ' + width);
        assert.equal(await p.locator('[data-target][aria-pressed=true]').count(), 3);
        assert.equal(await p.locator('#key span').count(), 10);
      }
      if(width < 930){
        await p.click('#jump');
        assert.equal(await p.evaluate(() => document.activeElement.id), 'swap');
      }
      if(width === 390){await p.click('[data-mode="1"]'); await shot('04-mobile-390')}
    }
    for(const button of ['#help', '#maps', '#open', '#export']){   // dialogs fit a phone too
      await p.setViewportSize({width: 320, height: 700});
      await p.click(button);
      await p.waitForSelector('#dialog[open]');
      assert.ok(await p.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1 && document.querySelector('#dialog').getBoundingClientRect().right <= innerWidth + 1), 'Dialog fits: ' + button);
      await p.keyboard.press('Escape');
    }
    await p.setViewportSize({width: 1366, height: 768});
    await p.click('[data-mode="1"]');
    await p.click('#reset');
    await p.click('[data-target=SYNTHETIC-C08]');       // a fourth target is refused, the draft is unchanged
    assert.equal(await p.locator('[data-target][aria-pressed=true]').count(), 3);
    assert.ok((await p.locator('#hint').innerText()).includes('The draft is full'));
    await p.click('#filter');
    assert.equal(await p.locator('#matrix tr').count(), 3);
    await p.fill('#search', 'C02');
    assert.equal(await p.locator('#matrix tr').count(), 1);
    await p.fill('#search', '');
    await p.click('#filter');
    await p.click('[data-target=SYNTHETIC-C02]');
    await p.click('#reference');
    assert.deepEqual(await p.evaluate(() => base.map(short)), ['C06', 'C19']);
    await p.click('[data-target=SYNTHETIC-C10]');
    await p.click('#swap');
    assert.deepEqual(await p.evaluate(() => draft.map(short)), ['C06', 'C19']);
    console.log('PASS eight widths, three measurements, dialogs on a phone, filters, cap, custom baseline and restore');

    // ---- the page and the server apply the same rule -------------------------------------------------
    const subsets = [0, 1, 2, 3].flatMap(n => combos(targets, n));
    assert.equal(subsets.length, 93);
    let compared = 0;
    for(let m = 0; m < 3; m++){
      const field = ['gene_expressed', 'displayed', 'peptide_ifn_gamma'][m];
      const local = await p.evaluate(([sets, m]) => sets.map(ids => review([], ids, m).map(r => r.now.status)), [subsets, m]);
      for(let s = 0; s < subsets.length; s++){
        const ids = subsets[s];
        const out = await post('/api/sample-map/SM-EXAMPLE/export', {format: 'csv', baseline: [], draft: ids, modality: m});
        const rows = table(out.data.text);
        sites.forEach((site, i) => {
          const calls = ids.map(id => (key.get(site + '|' + id) || [])[3 + m]);
          const want = !ids.length ? 'empty' : calls.includes('yes') ? 'yes' : calls.every(c => c === 'no') ? 'no' : 'open';
          const exported = rows.find(r => r.specimen === site).draft_sample_status;
          assert.equal(local[s][i], want, field + ' ' + site + ' ' + ids);
          assert.equal(exported, {yes: 'Positive', no: 'Negative', open: 'Unresolved', empty: 'Empty'}[want]);
          compared++;
        });
      }
    }
    assert.equal(compared, 93 * 3 * 4);
    console.log('PASS 93 selections x 3 measurements x 4 specimens = ' + compared + ' statuses: page, server export and an independent reading of the CSV agree');

    // ---- invalid files change nothing ------------------------------------------------------------------
    const unchanged = async () => assert.deepEqual(await p.evaluate(() => [doc.map_id, doc.case.label, draft.length, doc.targets.length]), ['SM-EXAMPLE', 'SYNTH-101', 2, 8]);
    const listed = async () => (await (await fetch(origin + '/api/sample-map')).json()).maps.length;
    const mapsBefore = await listed();
    await p.click('#open');
    await p.check('#agree');
    const bad = [src.replace('SYNTH-101', 'SYNTH-222'), src + lines[1], src.replace('no', 'unknown'), src.replace('SYNTHETIC-', 'REAL-'),
      src.replaceAll('displayed', 'gene_expressed'), src.replaceAll('displayed', 'other'), src.replace('SYNTH-Core', 'SYNTH-<s>'), src.replace('yes', '"yes'), lines[0]];
    for(const text of bad){
      await p.setInputFiles('#files', give(text));
      await p.click('#load-btn');
      await p.waitForFunction(() => document.querySelector('#err').textContent.includes('unchanged') && !document.querySelector('#load-btn').disabled);
      await unchanged();
      await p.evaluate(() => {document.querySelector('#err').textContent = ''});
    }
    await p.uncheck('#agree');
    await p.setInputFiles('#files', give(src));
    await p.click('#load-btn');
    await p.waitForFunction(() => document.querySelector('#err').textContent.includes('confirmation'));
    assert.equal(await listed(), mapsBefore);
    await p.check('#agree');

    // ---- several files for one case, row provenance, a map of its own --------------------------------
    await p.setInputFiles('#files', [give(lines.slice(0, 9).join('\n'), 'one.csv'), give([lines[0], ...lines.slice(9, 17)].join('\n'), 'two.csv')]);
    await p.click('#load-btn');
    await p.waitForSelector('#dialog', {state: 'hidden'});
    assert.deepEqual(await p.evaluate(() => [doc.samples.length, draft.length, doc.origin]), [2, 0, 'synthetic_csv']);
    const imported = await p.evaluate(() => doc.map_id);
    assert.match(imported, /^SM-[A-F0-9]{8}$/);
    assert.equal(await listed(), mapsBefore + 1);
    await p.click('[data-target=SYNTHETIC-C19]');
    await p.click('#reference');
    await p.click('[data-target=SYNTHETIC-C08]');
    assert.deepEqual(await p.evaluate(() => [base.length, draft.length]), [1, 2]);
    await p.click('[data-id=SYNTHETIC-C08][data-site=SYNTH-Margin]');
    text = await dialogText();
    assert.ok(text.includes('File 2 · row 5') && text.includes('two.csv'), text);
    await p.keyboard.press('Escape');
    console.log('PASS nine invalid files and a missing confirmation rejected with nothing changed, multi-file import, row provenance');

    // ---- saving, reload and restart ------------------------------------------------------------------
    assert.ok((await p.locator('#save').innerText()).includes('Save this comparison'));
    await p.click('#save');
    await p.waitForFunction(() => document.querySelector('#save').textContent.includes('Saved · revision 1'));
    await p.click('[data-mode="0"]');
    await p.click('#save');
    await p.waitForFunction(() => document.querySelector('#save').textContent.includes('Saved · revision 2'));
    const kept = await p.evaluate(() => [doc.map_id, base.slice(), draft.slice(), mode]);
    await p.reload();
    await ready();
    assert.deepEqual(await p.evaluate(() => [doc.map_id, base.slice(), draft.slice(), mode]), kept);
    await stop();
    await start();                                       // a new server process over the same folder
    await p.reload();
    await ready();
    assert.deepEqual(await p.evaluate(() => [doc.map_id, base.slice(), draft.slice(), mode]), kept);
    assert.equal(await p.evaluate(() => doc.drafts.length), 2);
    assert.deepEqual(await p.evaluate(() => [localStorage.length, sessionStorage.length]), [0, 0]);
    await p.click('#maps');
    await p.waitForSelector('.maplist button');           // the list is fetched when the dialog opens
    assert.ok(await p.locator('.maplist button').count() >= 2);
    await p.click('.maplist button[data-map=SM-EXAMPLE]');
    await p.waitForFunction(() => doc.map_id === 'SM-EXAMPLE');
    await p.click('#help');
    await p.click('#restore');
    await p.waitForSelector('#dialog', {state: 'hidden'});
    console.log('PASS saved comparison survives a reload and a restart of the server; nothing kept in the browser');

    // ---- linking existing synthetic Studio cases through a reviewed crosswalk -------------------------
    const head = 'candidate_id,patient,specimen,gene_expressed,displayed,peptide_ifn_gamma,mhc_allele\n';
    const cases = [];
    for(const [name, rows] of [['Core', ['C01,yes,yes,positive,HLA-A01', 'C02,no,no,negative,HLA-A02', 'C03,yes,,not_tested,HLA-B07']], ['Node', ['C01,yes,no,negative,HLA-A01', 'C02,yes,yes,positive,HLA-A02', 'C03,no,yes,positive,HLA-B07']]]){
      const body = head + rows.map(r => {const [id, ...rest] = r.split(','); return ['SYNTHETIC-' + id, 'SYNTH-101-' + name, 'SYNTH-' + name, ...rest].join(',')}).join('\n') + '\n';
      // These are invented example records, and the example origin is declared: a SYNTHETIC- code is never
      // taken as proof of it, so an undeclared import of files carrying those codes is refused.
      const made = await post('/api/vaccine-cases/studio-import',
                              {files: [{name: name + '.csv', text: body}], data_origin: 'synthetic'});
      assert.equal(made.status, 200, JSON.stringify(made.data).slice(0, 300));
      cases.push('SYNTHETIC-SYNTH-101-' + name);
    }
    const before = JSON.stringify(await (await fetch(origin + '/api/vaccine-cases')).json());
    const template = await (await fetch(origin + '/api/sample-map/crosswalk-template')).json();
    assert.deepEqual(template.records.map(r => r.case_id).sort(), cases.slice().sort());
    assert.equal(template.format, 'helios-sample-map-crosswalk/2');
    template.records.forEach(r => assert.match(r.revision, /^[a-f0-9]{64}$/));
    const upload = obj => ({name: 'crosswalk.json', mimeType: 'application/json', buffer: Buffer.from(JSON.stringify(obj))});
    await p.click('#open');
    await p.setInputFiles('#crosswalk', upload(template));      // unsigned: ID text alone links nothing
    await p.click('#link-btn');
    await p.waitForFunction(() => document.querySelector('#link-err').textContent.includes('unchanged'));
    assert.ok((await p.locator('#link-err').innerText()).includes('reviewed crosswalk'));
    const reviewed = JSON.parse(JSON.stringify(template));
    reviewed.case = {label: 'SYNTH-101', same_case_reviewed: true};
    reviewed.records.forEach(r => {r.time_point = 'pre-treatment biopsy'});
    reviewed.targets.forEach(t => {t.identity = 'fictional target ' + t.target.slice(-3)});
    reviewed.review = {reviewer: 'REVIEWER-02', reviewed_on: '2026-06-01', confirms_identity_time_point_and_assays: true};
    const mixed = JSON.parse(JSON.stringify(reviewed));
    mixed.records[1].time_point = 'after treatment';
    await p.setInputFiles('#crosswalk', upload(mixed));
    await p.click('#link-btn');
    await p.waitForFunction(() => document.querySelector('#link-err').textContent.includes('different time points'));
    const outdated = JSON.parse(JSON.stringify(reviewed));
    outdated.records[0].revision = '0'.repeat(64);
    await p.setInputFiles('#crosswalk', upload(outdated));
    await p.click('#link-btn');
    await p.waitForFunction(() => document.querySelector('#link-err').textContent.includes('current case revision'));
    const absent = JSON.parse(JSON.stringify(reviewed));
    absent.targets[0].presentation = '';
    await p.setInputFiles('#crosswalk', upload(absent));
    await p.click('#link-btn');
    await p.waitForFunction(() => document.querySelector('#link-err').textContent.includes('HLA label'));
    await p.setInputFiles('#crosswalk', upload(reviewed));
    await p.click('#link-btn');
    await p.waitForSelector('#dialog', {state: 'hidden'});
    assert.deepEqual(await p.evaluate(() => [doc.origin, doc.samples.length, doc.targets.length, doc.crosswalk.kind]), ['studio_cases', 2, 3, 'reviewed']);
    await p.click('[data-target=SYNTHETIC-C01]');
    await p.click('#reference');
    await p.click('[data-target=SYNTHETIC-C01]');
    await p.click('[data-target=SYNTHETIC-C02]');
    assert.deepEqual(await p.locator('.compare .chip').allInnerTexts(), ['Positive', 'Negative', 'Negative', 'Positive']);
    await p.click('[data-id=SYNTHETIC-C02][data-site=SYNTH-Node]');
    text = await dialogText();
    assert.ok(text.includes('SYNTHETIC-SYNTH-101-Node') && text.includes('pre-treatment biopsy') && text.includes('fictional target C02') && text.includes('HLA-A02'), text);
    await p.keyboard.press('Escape');
    await p.click('[data-mode="2"]');                    // T-cell source is not stated in these cases
    assert.equal(await p.locator('.tile.unsourced').count(), 5);
    assert.deepEqual(await p.locator('.compare .chip').allInnerTexts(), ['Unresolved', 'Unresolved', 'Unresolved', 'Unresolved']);
    await shot('05-linked-cases-t-cell-source-not-stated');
    assert.equal(JSON.stringify(await (await fetch(origin + '/api/vaccine-cases')).json()), before, 'Linking changed the case list');
    console.log('PASS unsigned and mixed-time crosswalks refused, reviewed crosswalk links two Studio cases read-only, unsourced T-cell results count for no specimen');

    const similar = JSON.parse(JSON.stringify(reviewed));
    similar.targets[1].target = 'C01';
    await p.click('#open');
    await p.setInputFiles('#crosswalk', upload(similar));
    await p.click('#link-btn');
    await p.waitForSelector('#dialog', {state: 'hidden'});
    const labels = await p.locator('#matrix [data-target]').allTextContents();
    assert.deepEqual(labels.map(t => t.trim()).slice(0,2), ['SYNTHETIC-C01','C01']);
    await p.click('[data-target=SYNTHETIC-C01]');
    await p.click('[data-target=C01]');
    assert.deepEqual(await p.locator('#picks button').allTextContents(), ['SYNTHETIC-C01','C01']);
    console.log('PASS stale and incomplete reviews refused, similar target labels stay distinct');

    // ---- one specimen: no statement about other sites --------------------------------------------------
    const one = JSON.parse(JSON.stringify(reviewed));
    one.records = one.records.slice(0, 1);
    one.targets.forEach(t => {t.members = {[one.records[0].case_id]: t.members[one.records[0].case_id]}});
    await p.click('#open');
    await p.setInputFiles('#crosswalk', upload(one));
    await p.click('#link-btn');
    await p.waitForSelector('#dialog', {state: 'hidden'});
    assert.equal(await p.locator('#title').innerText(), 'Evidence in one specimen');
    await p.click('[data-mode="1"]');
    await p.click('[data-target=SYNTHETIC-C01]');
    await p.click('#reference');
    await p.click('[data-target=SYNTHETIC-C03]');
    text = await p.locator('.panel').innerText();
    assert.ok(text.includes('One specimen was sampled') && text.includes('Still unknown in draft') && text.includes('missing'), text);
    assert.ok(!/\/ 1\b/.test(text) && !text.includes('across') && !text.includes('Samples with'), text);
    assert.equal(await p.locator('.single tbody tr').count(), 2);
    assert.equal(await p.locator('.single tbody tr').first().locator('td').count(), 3);   // all three measurements, kept apart
    await shot('06-single-specimen');
    await p.setViewportSize({width: 375, height: 800});
    assert.ok(await p.evaluate(() => document.documentElement.scrollWidth <= innerWidth + 1));
    await p.setViewportSize({width: 1366, height: 768});
    await p.click('#export');
    const lone = await save('#svg');
    assert.ok(lone.includes('in one specimen') && lone.includes('Nothing here compares sites') && !lone.includes('across samples'));
    await p.keyboard.press('Escape');
    console.log('PASS single specimen shows its missing measurements and sources and makes no cross-site statement');

    // ---- the kit's two pilot cases (optional) ----------------------------------------------------------
    if(pilot){
      const answers = fs.readFileSync(path.join(pilot, 'coordinator', 'Answer-key.md'), 'utf8');
      for(const letter of ['A', 'B']){
        await p.click('#open');
        await p.setInputFiles('#files', path.join(pilot, 'participant', 'Case-' + letter + '.csv'));
        await p.check('#agree');
        await p.click('#load-btn');
        await p.waitForSelector('#dialog', {state: 'hidden'});
        for(const n of [1, 2, 3]) await p.click('[data-target=SYNTHETIC-' + letter + '0' + n + ']');
        await p.click('#reference');
        for(const n of [3, 4]) await p.click('[data-target=SYNTHETIC-' + letter + '0' + n + ']');
        assert.equal((await p.locator('.big').innerText()).split('3 / 4').length - 1, 2);
        await p.click('#export');
        const rows = table(await save('#csv'));
        assert.equal(rows.length, 32);
        const pairs = [];
        for(const site of [...new Set(rows.map(r => r.specimen))].sort()){
          const t = rows.filter(r => r.specimen === site), a = t[0].baseline_sample_status, b = t[0].draft_sample_status;
          pairs.push(a + '>' + b);
          const line = a === b ? '—' : t.filter(r => r.call === 'Positive' && r.baseline !== r.draft).map(r => r.source_row + ' (' + r.candidate_id.split('-').pop() + ')').join(', ');
          assert.ok(answers.includes('| ' + site.slice(6) + ' | ' + a + ' | ' + b + ' | ' + line + ' |'), [site, a, b, line].join(' '));
        }
        assert.deepEqual(pairs.sort(), ['Negative>Positive', 'Positive>Positive', 'Positive>Positive', 'Positive>Unresolved']);
        await p.keyboard.press('Escape');
      }
      console.log('PASS both pilot cases: both status changes and every answer-key row');
    } else console.log('SKIP the two pilot cases (pass --pilot FOLDER; the coordinator key is not stored in this repository)');

    // ---- the largest accepted example ------------------------------------------------------------------
    const big = [lines[0]];
    for(let j = 0; j < 4; j++) for(let i = 0; i < 1000; i++) big.push('SYNTHETIC-T' + i + ',SYNTH-555,SYNTH-S' + j + ',yes,no,yes');
    await p.click('#open');
    await p.check('#agree');
    await p.setInputFiles('#files', give(big.join('\n')));
    await p.click('#load-btn');
    await p.waitForSelector('#dialog', {state: 'hidden'});
    assert.equal(await p.locator('button.tile').count(), 4000);
    await p.fill('#search', 'T999');
    await p.click('[data-target=SYNTHETIC-T999]');
    assert.equal(await p.evaluate(() => draft[0]), 'SYNTHETIC-T999');
    // No map is ever named in the address, so a page load returns to the map made most recently rather
    // than to the built-in example, which stays one click away in Saved maps. The browser keeps nothing.
    const mine = await p.evaluate(() => doc.map_id);
    await p.goto(url);
    await ready();
    assert.deepEqual(await p.evaluate(() => [doc.map_id, localStorage.length, sessionStorage.length]), [mine, 0, 0]);
    assert.ok(!(await p.evaluate(() => location.href)).includes(mine), 'the address does not name the map');
    await p.click('#maps');
    await p.click('.maplist button[data-map=SM-EXAMPLE]');
    await p.waitForFunction(() => doc.map_id === 'SM-EXAMPLE');
    assert.deepEqual(errors, []);
    assert.equal(refused.length, 13, 'Nine invalid files and four crosswalks were refused, nothing else');
    assert.deepEqual(outside, []);
    console.log('PASS 1,000 targets x 4 specimens, no page errors, no request left this computer');
  }finally{
    if(browser) await browser.close();
    await stop();
    fs.rmSync(work, {recursive: true, force: true});
  }
})().catch(e => {console.error(e); process.exitCode = 1});
