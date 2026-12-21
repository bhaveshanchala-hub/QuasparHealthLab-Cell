// node tests/perf_candidate_review.cjs PYTHON [PORT] [--reps N] [--out FILE] [--root DIR] [--label NAME]
//
// How long a researcher waits, at three case sizes, measured in a real browser on this machine. The
// same file runs against an older tree with --root, so the before and after figures come from one
// harness, one container and one browser build rather than from two different measurements.
//
// The phases are the ones a person actually waits through, kept apart because they have different
// causes: the engine starting in the tab (cold, then warm), the files being read, the confirmation
// turning into a table they can use, the ranking and comparison the engine computes, and an edit
// turning into a redrawn page.
//
// Every case here is generated and coded: no sequence and no person's data in any of it. Nothing in
// these numbers says anything about scientific accuracy; they are wall clock on one CPU.
'use strict';
const assert = require('node:assert/strict');
const fs = require('node:fs');
const os = require('node:os');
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
const reps = Number(flag('--reps', 5));
const root = flag('--root', process.cwd());
const label = flag('--label', 'this tree');
const SIZES = (flag('--sizes', '20,100,1000')).split(',').map(Number);
const python = args[0] || 'python3';
const port = Number(args[1] || 8968);
const origin = `http://127.0.0.1:${port}`;

const quantile = (list, q) => {
  const sorted = [...list].sort((a, b) => a - b);
  if (!sorted.length) return null;
  const at = (sorted.length - 1) * q;
  const low = Math.floor(at), high = Math.ceil(at);
  return +(sorted[low] + (sorted[high] - sorted[low]) * (at - low)).toFixed(1);
};
const ms = n => (n == null ? '—' : n.toFixed(1));

// ---- the generated processed exports these timings are taken on --------------------------------------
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
// The same answers again as the engine's own request takes them, for the phase that goes straight to
// the worker with no dialog to fill in. The page sends exactly this shape.
const ROLES = {somatic_vcf: 'paired.vcf', rna_expression: 'expression.csv',
               epitope_predictions: 'results.all_epitopes.tsv'};
const MANIFEST = {patient: 'SYNTHETIC-017', specimen: 'BX-02', tumor_dna: 'T17', normal_dna: 'N17',
                  normal_source: 'blood_cell_dna', tumor_rna: 'R17', primary_site: 'Skin',
                  biopsy_site: 'Liver', time_point: 'unknown', diagnosis: 'unknown',
                  context_source: 'SYNTHETIC-PERF-01', build: 'GRCh38', hla: ALLELES.slice(),
                  predictor: 'pVACseq', predictor_version: 'example-7.1.7', binding_units: 'nM',
                  data_origin: 'synthetic', confirmed: true};
const ANSWERS = [['tumor_dna', 'T17'], ['normal_dna', 'N17'], ['tumor_rna', 'R17'],
                 ['normal_source', 'blood_cell_dna'], ['primary_site', 'Skin'], ['biopsy_site', 'Liver'],
                 ['context_source', 'SYNTHETIC-PERF-01'], ['predictor', 'pVACseq'],
                 ['predictor_version', 'example-7.1.7'], ['binding_units', 'nM'],
                 ['data_origin', 'synthetic']];

async function main() {
  const server = spawn(python, ['-I', 'src/studio_bundle.py', '--serve', String(port)],
                       {cwd: root, stdio: ['ignore', 'pipe', 'pipe']});
  let log = '';
  for (const stream of [server.stdout, server.stderr]) stream.on('data', d => {log += d.toString()});
  const stop = () => {try {server.kill('SIGTERM')} catch (e) {}};
  process.on('exit', stop);
  for (let i = 0; i < 300 && !/http:\/\/127\.0\.0\.1/.test(log); i++) await new Promise(r => setTimeout(r, 100));
  assert.ok(/http:\/\/127\.0\.0\.1/.test(log), 'the preview server did not start: ' + log);

  const browser = await chromium.launch();
  const context = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true});
  const p = await context.newPage();
  p.setDefaultTimeout(240000);
  const problems = [];
  p.on('pageerror', e => problems.push('pageerror: ' + e));
  p.on('dialog', d => d.accept());
  const act = name => p.locator(`[data-act=${name}]:visible`).first().click();
  const present = async name => (await p.locator(`[data-act=${name}]`).count()) > 0;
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
  const open = async () => {
    await p.goto(origin + '/', {waitUntil: 'load'});
    await p.locator('#choose').waitFor();
    await engine();
  };
  const fresh = async () => {
    await p.evaluate(() => window.HELIOS_BRIDGE.call('/api/project/clear', {}));
    await open();
  };
  const confirmed = async (drop, title) => {
    await p.setInputFiles('#upload', drop);
    await dialog().waitFor();
    await p.locator('select[data-role="epitope_predictions"]').waitFor();
    for (const [field, value] of ANSWERS) await answer(field, value);
    await p.fill('#pr-title', title);
    await p.check('#pr-agree');
  };
  const table = () => p.locator('#case:not([hidden]) .trow').first().waitFor();

  const rows = [];
  const skipped = [];
  const record = (phase, what, size, list) => {
    // The samples themselves are kept, not only their quantiles: a single run of five repetitions is
    // noisy enough at 1,000 targets that two runs of one tree can disagree by a second, so pooling
    // several runs is the only way to say anything about a difference between two trees.
    rows.push({phase, what, targets: size, n: list.length, p50: quantile(list, 0.5),
               p95: quantile(list, 0.95), max: +Math.max(...list).toFixed(1),
               samples: list.map(v => +v.toFixed(1))});
    const last = rows[rows.length - 1];
    console.log(`${phase.padEnd(10)} ${what.padEnd(42)} ${String(size).padStart(5)}  n=${String(list.length).padStart(2)}` +
                `  p50 ${ms(last.p50).padStart(9)}  p95 ${ms(last.p95).padStart(9)}  max ${ms(last.max).padStart(9)}`);
  };
  const skip = (what, why) => {skipped.push({what, why}); console.log(`skipped    ${what}: ${why}`)};

  const CASES = new Map(SIZES.map(n => [n, files(n)]));
  try {
    // ---- the engine starting in the tab: once cold, then warm ---------------------------------------
    const coldPage = await time(async () => {
      await p.goto(origin + '/', {waitUntil: 'load'});
      await p.locator('#choose').waitFor();
    });
    const coldEngine = await time(() => engine());
    record('cold', 'page ready (runtime and engine fetched)', 0, [coldPage]);
    record('cold', 'engine ready in the tab', 0, [coldEngine]);
    record('cold', 'engine startup, page open to ready', 0, [coldPage + coldEngine]);

    const warmPage = [], warmEngine = [];
    for (let i = 0; i < 3; i++) {
      warmPage.push(await time(async () => {
        await p.goto(origin + '/', {waitUntil: 'load'});
        await p.locator('#choose').waitFor();
      }));
      warmEngine.push(await time(() => engine()));
    }
    record('warm', 'page ready (cached)', 0, warmPage);
    record('warm', 'engine startup, page open to ready', 0, warmEngine);

    for (const size of SIZES) {
      const drop = CASES.get(size);
      // ---- the files being read, and the whole wait from dropping them to a table --------------------
      const checks = [], confirms = [], wholes = [];
      for (let i = 0; i < reps; i++) {
        const began = Date.now();
        checks.push(await time(async () => {
          await p.setInputFiles('#upload', drop);
          await dialog().waitFor();
          await p.locator('select[data-role="epitope_predictions"]').waitFor();
        }));
        for (const [field, value] of ANSWERS) await answer(field, value);
        await p.fill('#pr-title', `Timing ${size} #${i}`);
        await p.check('#pr-agree');
        confirms.push(await time(async () => {
          await act('openProcessed');
          await table();
        }));
        wholes.push(Date.now() - began);
        await fresh();           // every repetition starts from an empty workspace
      }
      record('warm', 'drop to the import review on screen', size, checks);
      record('warm', 'confirmation to a usable table', size, confirms);
      record('warm', 'drop to a usable table (the whole wait)', size, wholes);

      // ---- the engine's share of that wait, with no page to redraw ----------------------------------
      // The same files accepted through the bridge, into a workspace of its own, timing only the call:
      // the worker reads them, validates them, writes the revision, ranks it and serializes the answer,
      // and the page does nothing with what comes back. Against "confirmation to a usable table" above,
      // this says how much of the wait is the engine and how much is drawing the table.
      {
        const engineOnly = [];
        for (let i = 0; i < reps; i++) {
          const got = await p.evaluate(async files => {
            const t0 = performance.now();
            const held = await window.HELIOS_BRIDGE.call('/api/vaccine-cases/processed-import', files);
            return {ms: performance.now() - t0, rows: (held.rows || []).length};
          }, {files: drop.map(f => ({name: f.name, text: f.buffer.toString('utf8')})),
              roles: ROLES, manifest: MANIFEST});
          if (!got.rows) { break; }
          engineOnly.push(got.ms);
          await fresh();
        }
        if (engineOnly.length) record('warm', 'the engine alone: accept and rank, nothing drawn', size, engineOnly);
        else skip(`the engine alone at ${size}`, 'the import through the bridge returned no rows');
      }

      // ---- one case open: the ranking, the comparison, and an edit redrawing the page ----------------
      await confirmed(drop, `Timing ${size} open`);
      await act('openProcessed');
      await table();
      const held = await p.locator('#case:not([hidden]) .trow').count();

      // The stored case coming back out of the engine, ranking and all. The engine keeps the described
      // view of a recent revision, so this is the warm path a researcher takes when they reopen a case
      // they already have open; the cost of computing the ranking itself is measured out of the browser
      // by tests/perf_ranking.py, where it can be timed without that cache in the way.
      const key = await p.evaluate(async () => {
        const list = await window.HELIOS_BRIDGE.call('/api/vaccine-cases');
        return (list.cases || list)[0].case_id;
      }).catch(() => null);
      if (key) {
        const ranks = [];
        for (let i = 0; i < reps; i++) {
          ranks.push(await p.evaluate(async k => {
            const t0 = performance.now();
            await window.HELIOS_BRIDGE.call(`/api/vaccine-cases/${k}/studio`);
            return performance.now() - t0;
          }, key));
        }
        record('warm', 'stored case returned by the engine', size, ranks);
      } else {
        skip(`stored case returned by the engine at ${size}`, 'the case list did not name a key');
      }

      if (await present('compareTargets')) {
        const panels = [];
        for (let i = 0; i < reps; i++) {
          panels.push(await time(async () => {
            await act('compareTargets');
            await p.locator('#modal[open] .targetCard').first().waitFor();
          }));
          await act('close');
        }
        record('warm', 'compare the shortlist (click to panel)', size, panels);
      } else {
        skip(`compare the shortlist at ${size}`, 'this tree has no shortlist comparison');
      }

      const edits = [];
      for (let i = 0; i < Math.max(reps, 20); i++) {
        const spent = await p.evaluate(async at => {
          const marks = document.querySelectorAll('#case .trow [data-act=toggle]');
          if (!marks.length) return -1;
          const mark = marks[at % marks.length];
          const t0 = performance.now();
          mark.click();
          await new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)));
          return performance.now() - t0;
        }, i);
        if (spent < 0) break;
        edits.push(spent);
      }
      if (edits.length) record('warm', 'edit the draft and see the page redraw', held, edits);
      else skip(`edit the draft at ${size}`, 'no draft control was on the row');
      while (await dialog().count()) await act('close').catch(() => {});
      await fresh();
    }

    assert.deepEqual(problems, [], problems.slice(0, 3).join(' | '));
    const report = {
      format: 'helios-candidate-review-timings/1',
      tree: label,
      served_from: root,
      measured: new Date().toISOString(),
      origin: 'local preview server on 127.0.0.1, not a public address',
      machine: {cpus: os.cpus().length, model: (os.cpus()[0] || {}).model || 'unknown',
                platform: process.platform, memory_gb: +(os.totalmem() / 1e9).toFixed(1),
                browser: 'chromium ' + browser.version()},
      repetitions: reps,
      sizes: SIZES,
      note: 'Wall clock in one container on one CPU, engine in a Web Worker in the tab. Sequencing, '
            + 'upstream prediction and laboratory work are outside every number here. No learned '
            + 'model is Studio\'s default ordering, so the ranking figure is the binding order the '
            + 'engine computes, not a learned-model inference.',
      skipped,
      measurements: rows,
    };
    if (out) {fs.writeFileSync(out, JSON.stringify(report, null, 1)); console.log('\nwrote ' + out);}
  } finally {
    await browser.close();
    stop();
  }
}

main().catch(error => {console.error(error); process.exitCode = 1});
