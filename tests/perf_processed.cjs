// node tests/perf_processed.cjs PYTHON [PORT] [--reps N] [--rows 1000] [--out FILE]
//
// How long the processed-results path takes to answer a researcher, measured in a real browser at the
// moment the answer is on the screen: the review is up, the first row is painted, the draft count has
// moved, the file is in hand. Every number is wall-clock in this container, on one CPU, with the
// engine in a Web Worker in the tab. Nothing here measures research accuracy or anything about people.
//
// Cold start is kept apart from warm work, and the whole workflow — drop, confirm, open — is timed as
// one figure as well as in parts, because that is the thing a researcher waits through.
//
// The files are generated here and are invented: coded rows, no sequence from anybody.
'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs');
const {spawn} = require('node:child_process');
const {chromium} = require('playwright');

const args = process.argv.slice(2);
const flag = (name, fallback) => {
  const at = args.indexOf(name);
  if (at < 0) return fallback;
  const value = args[at + 1];
  args.splice(at, 2);
  return value;
};
const out = flag('--out', null);
const reps = Number(flag('--reps', 7));
const ROWS = Number(flag('--rows', 1000));
const python = args[0] || 'python3';
const port = Number(args[1] || 8967);
const origin = `http://127.0.0.1:${port}`;

const quantile = (list, q) => {
  const sorted = [...list].sort((a, b) => a - b);
  if (!sorted.length) return null;
  const at = (sorted.length - 1) * q;
  const low = Math.floor(at), high = Math.ceil(at);
  return +(sorted[low] + (sorted[high] - sorted[low]) * (at - low)).toFixed(1);
};
const ms = n => (n == null ? '—' : n.toFixed(1));

// ---- the invented processed exports these timings are taken on ---------------------------------------
const ALLELES = ['HLA-A*02:01', 'HLA-B*07:02'];
function files(n) {
  const vcf = ['##fileformat=VCFv4.3', '##reference=GRCh38', '##contig=<ID=7>',
               '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">',
               '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tN17\tT17'];
  const rna = ['patient,specimen,gene_id,tumor_expression,units,gene_expressed'];
  const tsv = ['Chromosome\tStart\tStop\tReference\tVariant\tTranscript\tEnsembl Gene ID\tGene Name\t' +
               'HLA Allele\tMT Epitope Seq\tMedian MT IC50 Score\tTumor RNA Depth\tTumor RNA VAF'];
  for (let i = 0; i < n; i++) {
    const pos = 710001 + i, gene = 'EG-' + String(i + 1).padStart(4, '0');
    vcf.push(`7\t${pos}\t.\tC\tT\t.\tPASS\t.\tAD\t50,0\t${25 + (i % 20)},16`);
    rna.push(`SYNTHETIC-017,BX-02,${gene},${(i % 97) + 1},TPM,${i % 3 === 0 ? 'yes' : ''}`);
    tsv.push([7, pos - 1, pos, 'C', 'T', 'TX-' + String(i + 1).padStart(4, '0'), gene,
              'GENE-' + String(i + 1).padStart(4, '0'), ALLELES[i % ALLELES.length],
              'SYNTHETIC_' + (i + 1), 50 + (i % 400), 40 + (i % 20),
              ((i % 50) / 100).toFixed(2)].join('\t'));
  }
  const give = (name, mimeType, text) => ({name, mimeType, buffer: Buffer.from(text, 'utf8')});
  return [give('paired.vcf', 'text/plain', vcf.join('\n') + '\n'),
          give('expression.csv', 'text/csv', rna.join('\n') + '\n'),
          give('results.all_epitopes.tsv', 'text/tab-separated-values', tsv.join('\n') + '\n')];
}
const ANSWERS = [['tumor_dna', 'T17'], ['normal_dna', 'N17'], ['tumor_rna', 'R17'],
                 ['normal_source', 'blood_cell_dna'], ['primary_site', 'Skin'], ['biopsy_site', 'Liver'],
                 ['context_source', 'SYNTHETIC-PERF-01'], ['predictor', 'pVACseq'],
                 ['predictor_version', 'example-7.1.7'], ['binding_units', 'nM'],
                 ['data_origin', 'synthetic']];

async function main() {
  const server = spawn(python, ['-I', 'src/studio_bundle.py', '--serve', String(port)],
                       {stdio: ['ignore', 'pipe', 'pipe']});
  let log = '';
  for (const stream of [server.stdout, server.stderr]) stream.on('data', d => {log += d.toString()});
  const stop = () => {try {server.kill('SIGTERM')} catch (e) {}};
  process.on('exit', stop);
  for (let i = 0; i < 200 && !/http:\/\/127\.0\.0\.1/.test(log); i++) await new Promise(r => setTimeout(r, 100));
  assert.ok(/http:\/\/127\.0\.0\.1/.test(log), 'the workspace preview server did not start: ' + log);

  const browser = await chromium.launch();
  const context = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true});
  const p = await context.newPage();
  p.setDefaultTimeout(180000);
  const problems = [];
  p.on('pageerror', e => problems.push('pageerror: ' + e));
  p.on('dialog', d => d.accept());
  const act = name => p.locator(`[data-act=${name}]:visible`).first().click();
  const dialog = () => p.locator('#modal[open]');
  const engine = () => p.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady,
                                         null, {timeout: 300000});
  const time = async work => {const at = Date.now(); await work(); return Date.now() - at};
  const answer = async (field, value) => {
    const box = p.locator(`[data-answer="${field}"]`);
    if (await box.evaluate(el => el.tagName) === 'SELECT') await box.selectOption(value);
    else await box.fill(value);
    await box.dispatchEvent('change');
  };
  const rows = [];
  const record = (phase, what, size, list) => {
    rows.push({phase, what, rows: size, n: list.length, p50: quantile(list, 0.5),
               p95: quantile(list, 0.95), max: Math.max(...list)});
    const last = rows[rows.length - 1];
    console.log(`${phase.padEnd(11)} ${what.padEnd(38)} ${String(size).padStart(5)}  n=${String(list.length).padStart(2)}` +
                `  p50 ${ms(last.p50).padStart(9)}  p95 ${ms(last.p95).padStart(9)}  max ${ms(last.max).padStart(9)}`);
  };

  const DROP = files(ROWS);
  const SMALL = files(20);
  try {
    // ---- cold start: the page, then the engine in the tab ------------------------------------------
    const coldPage = await time(async () => {
      await p.goto(origin + '/', {waitUntil: 'load'});
      await p.locator('#choose').waitFor();
    });
    const coldEngine = await time(() => engine());
    record('cold start', 'page ready (runtime fetched)', 0, [coldPage]);
    record('cold start', 'engine ready in the tab', 0, [coldEngine]);
    record('cold start', 'cold start, page open to engine ready', 0, [coldPage + coldEngine]);

    const warmPage = [], warmEngine = [];
    for (let i = 0; i < 3; i++) {
      warmPage.push(await time(async () => {
        await p.goto(origin + '/', {waitUntil: 'load'});
        await p.locator('#choose').waitFor();
      }));
      warmEngine.push(await time(() => engine()));
    }
    record('warm', 'page ready (cached)', 0, warmPage);
    record('warm', 'engine ready in the tab', 0, warmEngine);

    // ---- validating the files: what the researcher is shown before anything opens -------------------
    for (const [size, drop] of [[20, SMALL], [ROWS, DROP]]) {
      const checks = [];
      for (let i = 0; i < reps; i++) {
        checks.push(await time(async () => {
          await p.setInputFiles('#upload', drop);
          await dialog().waitFor();
          await p.locator('select[data-role="epitope_predictions"]').waitFor();
        }));
        await act('close');
      }
      record('warm', 'validate the files (review on screen)', size, checks);
    }

    // ---- the whole workflow, and the first usable table inside it -----------------------------------
    for (const [size, drop] of [[20, SMALL], [ROWS, DROP]]) {
      const whole = [], tables = [];
      for (let i = 0; i < reps; i++) {
        const began = Date.now();
        await p.setInputFiles('#upload', drop);
        await dialog().waitFor();
        await p.locator('select[data-role="epitope_predictions"]').waitFor();
        for (const [field, value] of ANSWERS) await answer(field, value);
        await p.fill('#pr-title', 'Timing ' + size + ' #' + i);
        await p.check('#pr-agree');
        const opened = await time(async () => {
          await act('openProcessed');
          await p.locator('#case:not([hidden]) .trow').first().waitFor();
        });
        whole.push(Date.now() - began);
        tables.push(opened);
        // Each repetition starts from an empty workspace, so no two are measured on different states.
        await p.evaluate(() => window.HELIOS_BRIDGE.call('/api/project/clear', {}));
        await p.reload({waitUntil: 'load'});
        await engine();
      }
      record('warm', 'first usable table (confirm to first row)', size, tables);
      record('warm', 'the whole workflow (drop to table)', size, whole);
    }

    // ---- one case open: editing a draft, and the two exports ----------------------------------------
    await p.setInputFiles('#upload', DROP);
    await dialog().waitFor();
    await p.locator('select[data-role="epitope_predictions"]').waitFor();
    for (const [field, value] of ANSWERS) await answer(field, value);
    await p.fill('#pr-title', 'Timing exports');
    await p.check('#pr-agree');
    await act('openProcessed');
    await p.locator('#case:not([hidden]) .trow').first().waitFor();
    const held = await p.locator('#case:not([hidden]) .trow').count();

    // The draft is edited by the same control a researcher clicks, and the figure is what the page
    // spends: the click handler and the paint that follows it, measured inside the tab.
    const edits = [];
    for (let i = 0; i < Math.max(reps, 20); i++) {
      const spent = await p.evaluate(async at => {
        const rows = document.querySelectorAll('#case .trow');
        const mark = rows[at % rows.length] && rows[at % rows.length].querySelector('[data-act=toggle]');
        if (!mark) return -1;
        const t0 = performance.now();
        mark.click();
        await new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)));
        return performance.now() - t0;
      }, i);
      if (spent < 0) break;
      edits.push(spent);
    }
    if (edits.length) record('warm', 'edit the draft and see the page redraw', held, edits);
    while (await dialog().count()) await act('close').catch(() => {});

    const grab = async click => {
      const [download] = await Promise.all([p.waitForEvent('download'), click]);
      return download;
    };
    const summaries = [], records = [];
    for (let i = 0; i < reps; i++) {
      summaries.push(await time(async () => {await grab(act('printSummary'))}));
      records.push(await time(async () => {await grab(act('recordFile'))}));
    }
    record('warm', 'printable evidence summary (file in hand)', held, summaries);
    record('warm', 'coded evidence record (file in hand)', held, records);

    assert.deepEqual(problems, [], problems.slice(0, 3).join(' | '));
    const report = {
      format: 'helios-processed-timings/1',
      measured: new Date().toISOString(),
      origin: 'local preview server, not a public address',
      machine: {cpus: require('node:os').cpus().length, platform: process.platform,
                memory_gb: +(require('node:os').totalmem() / 1e9).toFixed(1)},
      rows_in_the_large_case: held, repetitions: reps,
      note: 'Wall clock in one container on one CPU. Sequencing, upstream computation and any '
            + 'laboratory work are outside every number here.',
      measurements: rows,
    };
    if (out) {fs.writeFileSync(out, JSON.stringify(report, null, 1)); console.log('\nwrote ' + out);}
  } finally {
    await browser.close();
    stop();
  }
}

main().catch(error => {console.error(error); process.exitCode = 1});
