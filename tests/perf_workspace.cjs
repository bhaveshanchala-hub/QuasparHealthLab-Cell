// node tests/perf_workspace.cjs PYTHON [PORT] [--reps N] [--sizes 20,100,1000] [--out FILE]
//
// How long the browser workspace takes to answer a researcher, measured in a real browser at the moment
// the answer is on the screen: the row appears, the count moves, the figure is drawn, the file arrives.
// Nothing here measures research accuracy, usefulness or anything about people.
//
// Every number is wall-clock in this container, on one CPU, with the engine running in a Web Worker in
// the tab. First visit (the runtime is fetched and the engine starts) is kept apart from warm work.
'use strict';
const assert = require('assert');
const {chromium} = require('playwright');
const {spawn} = require('child_process');
const fs = require('fs');
const os = require('os');
const path = require('path');

const args = process.argv.slice(2);
const flag = (name, fallback) => {
  const at = args.indexOf(name);
  if (at < 0) return fallback;
  const value = args[at + 1];
  args.splice(at, 2);
  return value;
};
const out = flag('--out', null);
const reps = Number(flag('--reps', 20));
const sizes = flag('--sizes', '20,100,1000').split(',').map(Number);
const python = args[0] || 'python3';
const port = Number(args[1] || 8966);
const origin = `http://127.0.0.1:${port}`;

// ---- the fictional registries these timings are taken on ----------------------------------------------
const COLUMNS = ['candidate_id', 'patient', 'specimen', 'mhc_allele', 'predicted_binding_nm',
                 'tumor_expression', 'tumor_expression_units', 'gene_expressed', 'displayed',
                 'peptide_ifn_gamma', 't_cell_source'];
const ALLELES = ['HLA-A*02:01', 'HLA-A*01:01', 'HLA-B*07:02', 'HLA-B*44:03', 'HLA-C*07:01'];
function generate(seed, n, tag) {
  let s = seed >>> 0;
  const next = () => (s = (s * 1103515245 + 12345) >>> 0) / 4294967296;
  const pick = list => list[Math.floor(next() * list.length)];
  const rows = [];
  for (let i = 1; i <= n; i++) {
    const call = () => (next() < 0.45 ? 'yes' : next() < 0.75 ? 'no' : '');
    const t = call();
    rows.push({candidate_id: `${tag}-${String(i).padStart(4, '0')}`, patient: `PT-${tag}`,
               specimen: `BX-${tag}`, mhc_allele: pick(ALLELES),
               predicted_binding_nm: String(Math.round(5 + next() * 900)),
               tumor_expression: (next() * 90).toFixed(2), tumor_expression_units: 'TPM',
               gene_expressed: call(), displayed: call(), peptide_ifn_gamma: t,
               t_cell_source: t ? 'tumor_infiltrating' : ''});
  }
  return rows;
}
const csv = rows => [COLUMNS.join(',')].concat(rows.map(r => COLUMNS.map(c => r[c] ?? '').join(','))).join('\n') + '\n';
const give = (text, name) => ({name, mimeType: 'text/csv', buffer: Buffer.from(text, 'utf8')});

// ---- statistics ----------------------------------------------------------------------------------------
const quantile = (list, q) => {
  const sorted = [...list].sort((a, b) => a - b);
  if (!sorted.length) return null;
  const at = (sorted.length - 1) * q;
  const low = Math.floor(at), high = Math.ceil(at);
  return +(sorted[low] + (sorted[high] - sorted[low]) * (at - low)).toFixed(1);
};
const ms = n => (n == null ? '—' : n.toFixed(1));

async function main() {
  const server = spawn(python, ['-I', 'src/studio_bundle.py', '--serve', String(port)],
                       {stdio: ['ignore', 'pipe', 'pipe']});
  let log = '';
  for (const stream of [server.stdout, server.stderr]) stream.on('data', d => {log += d.toString()});
  const stop = () => {try {server.kill('SIGTERM')} catch (e) {}};
  process.on('exit', stop);
  for (let i = 0; i < 100 && !/http:\/\/127\.0\.0\.1/.test(log); i++) await new Promise(r => setTimeout(r, 100));
  assert.ok(/http:\/\/127\.0\.0\.1/.test(log), 'the workspace preview server did not start: ' + log);

  const browser = await chromium.launch();
  const context = await browser.newContext({viewport: {width: 1440, height: 900}});
  const p = await context.newPage();
  const cdp = await context.newCDPSession(p);
  await cdp.send('Performance.enable');
  const heap = async () => {
    const {metrics} = await cdp.send('Performance.getMetrics');
    return (metrics.find(m => m.name === 'JSHeapUsedSize') || {}).value / (1024 * 1024);
  };
  const problems = [];
  p.on('pageerror', e => problems.push('pageerror: ' + e));
  p.on('dialog', d => d.accept());        // "discard unsaved draft changes?" belongs to the workflow
  const act = name => p.locator(`[data-act=${name}]:visible`).first().click();
  const dialog = () => p.locator('#modal[open]');
  const shut = async () => {                      // a dialog the workflow opened by itself, closed again
    while (await dialog().count())
      await dialog().locator('[data-act=close]').first().click({timeout: 5000}).catch(() => {});
    await p.waitForTimeout(80);                   // the overlay takes a frame or two to leave the page
  };
  const engine = () => p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady,
                                         null, {timeout: 240000});
  const time = async work => {const at = Date.now(); await work(); return Date.now() - at};
  const rows = [], notes = [];                      // one line per measurement, printed at the end
  const record = (phase, what, targets, n, list) => {
    rows.push({phase, what, targets, n,
               p50: quantile(list, 0.5), p95: quantile(list, 0.95),
               p99: n >= 20 ? quantile(list, 0.99) : null, max: Math.max(...list)});
    const last = rows[rows.length - 1];
    console.log(`${phase.padEnd(11)} ${what.padEnd(34)} ${String(targets).padStart(5)}  n=${String(n).padStart(2)}` +
                `  p50 ${ms(last.p50).padStart(8)}  p95 ${ms(last.p95).padStart(8)}  p99 ${ms(last.p99).padStart(8)}`);
  };

  try {
    // ---- first visit: the page, then the engine ----------------------------------------------------------
    const cold = {};
    cold.page = await time(async () => {
      await p.goto(origin + '/', {waitUntil: 'load'});
      await p.locator('#starters').waitFor();
    });
    cold.engine = await time(() => engine());
    record('first visit', 'page ready (runtime fetched)', 0, 1, [cold.page]);
    record('first visit', 'engine ready in the tab', 0, 1, [cold.engine]);
    // a warm reload: the same files come from the browser cache
    const warmPage = [], warmEngine = [];
    for (let i = 0; i < 3; i++) {
      warmPage.push(await time(async () => {
        await p.goto(origin + '/', {waitUntil: 'load'});
        await p.locator('#starters').waitFor();
      }));
      warmEngine.push(await time(() => engine()));
    }
    record('warm', 'page ready (cached)', 0, warmPage.length, warmPage);
    record('warm', 'engine ready in the tab', 0, warmEngine.length, warmEngine);

    for (const size of sizes) {
      const tag = 'P' + size;
      const made = generate(4201 + size, size, tag);
      const revised = made.map(r => Object.assign({}, r));
      revised[1].displayed = revised[1].displayed === 'yes' ? 'no' : 'yes';

      // ---- importing a file, from choosing it to the first row on screen --------------------------------
      const imports = [];
      const importReps = size >= 1000 ? 3 : 5;
      for (let i = 0; i < importReps; i++) {
        const copy = made.map(r => Object.assign({}, r, {
          candidate_id: r.candidate_id.replace(tag, tag + i), patient: `PT-${tag}${i}`, specimen: `BX-${tag}${i}`}));
        imports.push(await time(async () => {
          await p.setInputFiles('#upload', give(csv(copy), 'registry.csv'));
          await dialog().waitFor();
          await p.check('#pv-agree');
          await act('openCase');
          await p.locator('#case:not([hidden]) .trow').first().waitFor();
        }));
        await act('home');
        await p.locator('#starters').waitFor();
      }
      record('warm', 'open a file (file picker to first row)', size, imports.length, imports);

      // one case of this size stays open for the rest of the measurements
      await p.setInputFiles('#upload', give(csv(made), 'registry.csv'));
      await dialog().waitFor();
      await p.check('#pv-agree');
      await act('openCase');
      await p.locator('#case:not([hidden]) .trow').first().waitFor();

      // ---- reopening the case from the sidebar ----------------------------------------------------------
      const opens = [];
      for (let i = 0; i < reps; i++) {
        await act('home');
        await p.locator('#starters').waitFor();
        opens.push(await time(async () => {
          await p.locator(`.historyItem:has-text("${tag}")`).first().click();
          await p.locator('#case:not([hidden]) .trow').first().waitFor();
        }));
      }
      record('warm', 'open the case again from the sidebar', size, opens.length, opens);

      // ---- editing a populated draft: the counts move with the selection ---------------------------------
      const first = made[0].candidate_id, second = made[1].candidate_id;
      for (const id of [first, second, made[2].candidate_id])
        await p.locator(`.trow:has-text("${id}") [data-act=toggle]`).first().click();
      const edits = [];
      for (let i = 0; i < reps; i++) {
        const target = i % 2 ? second : first;
        edits.push(await time(async () => {
          const before = await p.locator('.choices .choice').count();
          await p.locator(`.trow:has-text("${target}") [data-act=toggle]`).first().click();
          await p.waitForFunction(n => document.querySelectorAll('.choices .choice').length !== n, before);
        }));
      }
      record('warm', 'edit a populated draft (count redrawn)', size, edits.length, edits);

      // The number above is what this harness can see from outside: it includes Playwright finding the
      // row by its text among every row on the page, which no researcher waits for. The number below is
      // what the application itself spends — the click handler and the paint that follows it — measured
      // inside the page, with the row already in hand.
      const inPage = [];
      for (let i = 0; i < reps; i++) {
        const spot = await p.evaluate(id => {
          const row = [...document.querySelectorAll('.trow')].find(r => r.textContent.includes(id));
          return row ? Number(row.dataset.i) : -1;
        }, i % 2 ? second : first);
        if (spot < 0) break;
        inPage.push(await p.evaluate(async at => {
          const mark = document.querySelector(`.trow[data-i="${at}"] [data-act=toggle]`);
          const t0 = performance.now();
          mark.click();
          await new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)));
          return performance.now() - t0;
        }, spot));
      }
      if (inPage.length) record('warm', 'edit a populated draft (in the page)', size, inPage.length, inPage);

      // ---- scrolling the table of targets -------------------------------------------------------------
      // Two numbers, because they answer different questions. The first is how long the page takes to put
      // the far end of the table on screen. The second is what the scroll feels like: the gap between
      // drawn frames while it is moving, which is what a researcher sees as smooth or not.
      const jumps = [];
      for (let i = 0; i < Math.min(reps, 10); i++) {
        const to = i % 2 ? 1 : 0;
        jumps.push(await time(async () => {
          await p.evaluate(end => {
            const box = document.scrollingElement;
            box.scrollTop = end ? box.scrollHeight : 0;
          }, to);
          await p.evaluate(() => new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r))));
        }));
      }
      record('warm', 'jump to the end of the table', size, jumps.length, jumps);
      const frames = await p.evaluate(async () => {
        const box = document.scrollingElement;
        const gaps = [];
        let last = performance.now();
        box.scrollTop = 0;
        await new Promise(done => {
          let step = 0;
          const tick = now => {
            gaps.push(now - last); last = now;
            box.scrollTop += 240;                       // about a screenful every four frames
            if (++step < 60 && box.scrollTop + box.clientHeight < box.scrollHeight) requestAnimationFrame(tick);
            else done();
          };
          requestAnimationFrame(tick);
        });
        box.scrollTop = 0;
        return gaps.slice(1);                           // the first gap is the wait for the first frame
      });
      if (frames.length) record('warm', 'frame gap while scrolling (ms)', size, frames.length, frames);
      else notes.push(`at ${size} targets the table did not scroll, so no frame gaps were measured`);

      // ---- asking the literature, which loads its library on the first question -------------------------
      const askOnce = async question => time(async () => {
        await p.fill('#askText', question);
        await act('ask');
        await p.waitForFunction(() => {
          const out = document.getElementById('askOut');
          return out && out.textContent.trim() && !/^Searching/.test(out.textContent.trim());
        }, null, {timeout: 120000});
      });
      await shut();
      await act('research');
      await p.locator('#askText').waitFor();
      const firstAsk = await askOnce('neoantigen specific T cells detected after peptide vaccination');
      record('first visit', 'ask the literature (library loaded)', size, 1, [firstAsk]);
      const asks = [];
      for (let i = 0; i < Math.min(reps, 10); i++)
        asks.push(await askOnce(['peptide vaccination induced CD8 T cell responses',
                                 'HLA class I presentation of mutated peptides',
                                 'immunogenicity of predicted neoantigens'][i % 3]));
      record('warm', 'ask the literature (library in memory)', size, asks.length, asks);
      await shut();

      // ---- the evidence map, drawn from the open case -----------------------------------------------------
      const maps = [];
      for (let i = 0; i < reps; i++) {
        maps.push(await time(async () => {
          await act('evidenceMap');
          await p.locator('.heat').first().waitFor();
        }));
        await shut();
      }
      record('warm', 'draw the evidence map', size, maps.length, maps);

      // ---- exporting the case as CSV ---------------------------------------------------------------------
      const exports = [];
      for (let i = 0; i < Math.min(reps, 10); i++) {
        exports.push(await time(async () => {
          const [download] = await Promise.all([p.waitForEvent('download'), act('export')]);
          await download.path();
        }));
      }
      record('warm', 'export the case (file in hand)', size, exports.length, exports);

      // ---- a corrected revision, and What changed? --------------------------------------------------------
      await act('home');
      await p.locator('#starters').waitFor();
      const addRevision = await time(async () => {
        await p.setInputFiles('#upload', give(csv([...revised].reverse()), 'registry-corrected.csv'));
        await dialog().waitFor();
        await p.check('#pv-agree').catch(() => {});
        await act('openCase');
        await p.locator('#case:not([hidden]) .trow').first().waitFor();
      });
      record('warm', 'add a corrected revision', size, 1, [addRevision]);
      // a new revision opens What changed? by itself, a moment after the rows are on screen
      await dialog().waitFor({timeout: 15000}).catch(() => {});
      await shut();
      const changes = [];
      for (let i = 0; i < Math.min(reps, 10); i++) {
        await shut();                              // nothing of the last round is still over the page
        changes.push(await time(async () => {
          await act('whatChanged');
          await dialog().waitFor();
          await p.locator('#content').first().waitFor();
        }));
        await shut();
      }
      record('warm', 'render What changed?', size, changes.length, changes);

      // ---- the Sample Map over this case, and switching the measurement ------------------------------------
      const opened = await time(async () => {
        await act('sampleMap');
        await p.locator('#mapLayer:not([hidden])').waitFor();
        await p.frameLocator('#mapFrame').locator('body').waitFor();
      });
      record('warm', 'open the Sample Map', size, 1, [opened]);
      const frame = p.frameLocator('#mapFrame');
      const switches = [];
      // Switching measurement is measured only when this case has a map to switch inside. Over a researcher's
      // own records the map stays empty until a reviewed crosswalk links the specimens, which is the product's
      // rule, not a gap in the harness; the measurement switch on the built-in sample is covered by the Sample
      // Map's own browser check.
      const tabs = frame.locator('#modes:not([hidden]) button[data-mode]');
      const howMany = await tabs.count();
      for (let i = 0; i < Math.min(reps, 10) && howMany > 1; i++) {
        const want = String((i + 2) % howMany);           // a different measurement each time round
        switches.push(await time(async () => {
          await frame.locator(`#modes button[data-mode="${want}"]`).click();
          await frame.locator(`#modes button[data-mode="${want}"][aria-pressed=true]`).waitFor();
        }));
      }
      if (switches.length) record('warm', 'switch the measurement in the map', size, switches.length, switches);
      else notes.push(`at ${size} targets the map held no linked specimens, so no measurement switch was timed`);
      await frame.locator('body').press('Escape');
      await p.locator('#mapLayer[hidden]').waitFor({state: 'attached'});

      console.log(`            heap after ${size} targets: ${(await heap()).toFixed(1)} MB`);
      await act('clearWorkspace');
      await p.locator('#starters').waitFor();
      await engine();
    }

    assert.deepEqual(problems, [], 'the page reported an error while being measured');
    const report = {
      platform: `${os.type()} ${os.release()} ${os.arch()}, ${os.cpus().length} CPU, ` +
                `${(os.totalmem() / 2 ** 30).toFixed(1)} GiB`,
      measured: new Date().toISOString(), origin: 'local preview server, not a public address',
      note: 'Visible completion in a real browser. Fictional records only; no research claim.',
      rows, notes,
    };
    if (out) {
      fs.mkdirSync(path.dirname(out), {recursive: true});
      fs.writeFileSync(out, JSON.stringify(report, null, 1));
      console.log('wrote ' + out);
    }
    for (const line of notes) console.log('Not measured: ' + line);
    console.log(`\nPlatform: ${report.platform}`);
    console.log('All timings are milliseconds of visible completion on this machine, local only.');
  } finally {
    await browser.close().catch(() => {});
    stop();
  }
}

main().catch(err => {console.error(err); process.exitCode = 1});
