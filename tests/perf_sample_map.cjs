// node tests/perf_sample_map.cjs PYTHON [PORT] [--out FILE]
//
// How long the Sample Map takes to respond on this computer. Importing a file and editing a draft are
// measured separately, at 20, 100 and 1,000 targets across four specimens, in one browser against one
// local server. The numbers describe this machine only. They are not a production latency figure, and
// passing correctness checks says nothing about how useful the view is.
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {spawn, execFileSync} = require('node:child_process');
const {chromium} = require('playwright');
const argv = process.argv.slice(2);
const option = name => {const i = argv.indexOf(name); return i < 0 ? null : argv.splice(i, 2)[1]};
const out = option('--out');
const [python = 'python', port = '8927'] = argv;
const root = path.resolve(__dirname, '..');
const work = fs.mkdtempSync(path.join(os.tmpdir(), 'helios-sample-map-perf-'));
const origin = 'http://127.0.0.1:' + port;
const SIZES = [20, 100, 1000], SPECIMENS = 4;
const IMPORTS = 20, PAGE_IMPORTS = 10, EDITS = 200, SWITCHES = 30, SAVES = 30;
let server, browser;
async function start(){
  server = spawn(python, ['-I', 'src/workspace.py', '--work-dir', work, 'serve', '--port', port], {cwd: root, stdio: 'ignore'});
  for(let i = 0; i < 100; i++){
    if(server.exitCode != null) throw new Error('Workspace exited');
    try {if((await fetch(origin + '/sample-map')).ok) return;} catch {}
    await new Promise(resolve => setTimeout(resolve, 180));
  }
  throw new Error('Workspace did not respond');
}
async function stop(){
  if(server && server.exitCode === null && server.signalCode === null) await new Promise(r => {server.once('exit', r); server.kill()});
}
// Nearest-rank percentiles over every sample taken; nothing is trimmed.
function summary(samples){
  const sorted = samples.slice().sort((a, b) => a - b);
  const at = q => sorted[Math.max(0, Math.ceil(q * sorted.length) - 1)];
  const round = v => Math.round(v * 100) / 100;
  return {n: sorted.length, p50_ms: round(at(.5)), p95_ms: round(at(.95)), max_ms: round(sorted[sorted.length - 1])};
}
// Fictional calls from a fixed sequence, so every run measures the same file.
function csv(n){
  let seed = 20261219;
  const next = () => (seed = (seed * 1103515245 + 12345) % 2147483648) / 2147483648;
  const word = () => {const r = next(); return r < .4 ? 'yes' : r < .8 ? 'no' : r < .88 ? '' : r < .92 ? 'conflict' : r < .95 ? 'pooled' : r < .97 ? 'not_tested' : r < .99 ? 'failed_qc' : 'withheld'};
  const lines = ['candidate_id,patient,specimen,gene_expressed,displayed,peptide_ifn_gamma'];
  for(let s = 0; s < SPECIMENS; s++) for(let i = 0; i < n; i++){
    if(next() < .02) continue;                                // a few targets have no row in a specimen
    lines.push(['SYNTHETIC-T' + String(i).padStart(4, '0'), 'SYNTH-PERF', 'SYNTH-S' + s, word(), word(), word()].join(','));
  }
  return lines.join('\n') + '\n';
}
(async () => {
  try{
    await start();
    browser = await chromium.launch({headless: true});
    const p = await (await browser.newContext({viewport: {width: 1366, height: 768}})).newPage();
    p.setDefaultTimeout(30000);
    const ready = () => p.waitForFunction(() => typeof doc !== 'undefined' && doc && document.querySelector('#matrix tr'));
    const results = [], skips = [];
    for(const n of SIZES){
      const text = csv(n), bytes = Buffer.byteLength(text), row = {targets: n, specimens: SPECIMENS, rows: text.trim().split('\n').length - 1, file_bytes: bytes};

      // 1. Import, server only: request sent to validated map returned (parse, validate, write, view).
      const serverImport = [];
      let mapId = null;
      for(let i = 0; i < IMPORTS; i++){
        const t = performance.now();
        const res = await fetch(origin + '/api/sample-map/import', {method: 'POST', headers: {'Content-Type': 'application/json', 'X-QHL-Workspace': '1'}, body: JSON.stringify({files: [{name: 'perf.csv', text}], confirmed: true})});
        const view = await res.json();
        serverImport.push(performance.now() - t);
        if(!res.ok) throw new Error('Import refused: ' + JSON.stringify(view));
        mapId = view.map_id;
      }
      row.import_server_round_trip = summary(serverImport);

      // 2. Import, as a researcher sees it: "Open files" pressed to the map drawn and painted.
      await p.goto(origin + '/sample-map');
      await ready();
      const pageImport = [];
      for(let i = 0; i < PAGE_IMPORTS; i++){
        await p.click('#open');
        await p.check('#agree');
        await p.setInputFiles('#files', {name: 'perf.csv', mimeType: 'text/csv', buffer: Buffer.from(text)});
        const before = await p.evaluate(() => doc.map_id);
        pageImport.push(await p.evaluate(before => new Promise(done => {
          const t = performance.now();
          document.querySelector('#load-btn').click();
          const wait = () => (doc.map_id !== before && !document.querySelector('#dialog').open)
            ? requestAnimationFrame(() => requestAnimationFrame(() => done(performance.now() - t))) : setTimeout(wait, 1);
          wait();
        }), before));
      }
      row.import_in_page_click_to_painted = summary(pageImport);

      // 3. Draft edits on the imported map: one target ticked or cleared. "handler" is the click handler
      //    plus a forced layout; "painted" also waits for the next frame to be presented.
      const edits = await p.evaluate(count => new Promise(async done => {
        const buttons = [...document.querySelectorAll('[data-target]')], handler = [], painted = [];
        let seed = 7;
        const pick = () => buttons[(seed = (seed * 1103515245 + 12345) % 2147483648) % buttons.length];
        for(let i = 0; i < count; i++){
          // Alternate: add a target, then clear it, so the draft never fills and no click is refused.
          const button = i % 2 ? document.querySelector('[data-target][aria-pressed=true]') : pick();
          const t = performance.now();
          button.click();
          document.body.getBoundingClientRect();
          handler.push(performance.now() - t);
          await new Promise(frame => requestAnimationFrame(() => requestAnimationFrame(frame)));
          painted.push(performance.now() - t);
        }
        done({handler, painted, left: draft.length});
      }), EDITS);
      if(edits.left !== 0) throw new Error('The edit sequence did not return to an empty draft');
      row.draft_edit_handler_and_layout = summary(edits.handler);
      row.draft_edit_to_painted = summary(edits.painted);

      // 4. Switching measurement redraws the whole matrix.
      const switches = await p.evaluate(count => new Promise(async done => {
        const times = [];
        for(let i = 0; i < count; i++){
          const t = performance.now();
          document.querySelector('[data-mode="' + (i % 3) + '"]').click();
          document.body.getBoundingClientRect();
          await new Promise(frame => requestAnimationFrame(() => requestAnimationFrame(frame)));
          times.push(performance.now() - t);
        }
        done(times);
      }), SWITCHES);
      row.measurement_switch_to_painted = summary(switches);

      // 5. Saving a comparison: one request to the local server, appended to the map's history.
      const ids = ['SYNTHETIC-T0000', 'SYNTHETIC-T0001', 'SYNTHETIC-T0002'], saves = [];
      for(let i = 0; i < SAVES; i++){
        const t = performance.now();
        const res = await fetch(origin + '/api/sample-map/' + mapId + '/drafts', {method: 'POST', headers: {'Content-Type': 'application/json', 'X-QHL-Workspace': '1'}, body: JSON.stringify({baseline: ids.slice(0, 2), draft: ids.slice(i % 2), modality: i % 3, revision: i})});
        await res.json();
        saves.push(performance.now() - t);
        if(!res.ok) throw new Error('Save refused');
      }
      row.save_server_round_trip = summary(saves);
      results.push(row);
      console.log(n + ' targets: edit p50 ' + row.draft_edit_to_painted.p50_ms + ' ms, p95 ' + row.draft_edit_to_painted.p95_ms + ' ms (n=' + row.draft_edit_to_painted.n + '); import in page p50 ' + row.import_in_page_click_to_painted.p50_ms + ' ms, p95 ' + row.import_in_page_click_to_painted.p95_ms + ' ms (n=' + row.import_in_page_click_to_painted.n + ')');
    }
    let commit = 'unknown', dirty = null;
    try{commit = execFileSync('git', ['rev-parse', 'HEAD'], {cwd: root}).toString().trim(); dirty = execFileSync('git', ['status', '--porcelain'], {cwd: root}).toString().trim() !== ''}catch{}
    const report = {
      what: 'Sample Map response times on one computer. Import and draft editing are measured separately. Not a production latency figure and not a measure of research value.',
      measured: new Date().toISOString(), commit, uncommitted_changes: dirty,
      hardware: {cpu: os.cpus()[0].model, logical_cpus: os.cpus().length, memory_gb: Math.round(os.totalmem() / 2 ** 30), platform: os.platform() + ' ' + os.release()},
      software: {node: process.version, browser: 'Chromium ' + browser.version() + ' (headless)', python: execFileSync(python, ['-I', '--version']).toString().trim(), viewport: '1366 x 768'},
      method: {percentiles: 'nearest rank over all samples; none discarded', frame: 'painted = two animation frames after the action, so it includes up to one display interval of waiting',
        samples_per_size: {import_server_round_trip: IMPORTS, import_in_page_click_to_painted: PAGE_IMPORTS, draft_edit: EDITS, measurement_switch: SWITCHES, save_server_round_trip: SAVES}},
      skipped: skips, results,
    };
    const text = JSON.stringify(report, null, 1) + '\n';
    if(out){fs.mkdirSync(path.dirname(path.resolve(out)), {recursive: true}); fs.writeFileSync(out, text)}
    else console.log(text);
    console.log('Skipped: ' + (skips.length ? skips.join('; ') : 'none'));
  }finally{
    if(browser) await browser.close();
    await stop();
    fs.rmSync(work, {recursive: true, force: true});
  }
})().catch(e => {console.error(e); process.exitCode = 1});
