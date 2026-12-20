// node hosted/tests/browser_hosted.cjs BASE_URL
//
// Drives a running development instance in a real browser, with synthetic data only: the public
// demonstration with no account, then two private lab workspaces. It needs the development sign-in
// fixture, so it cannot run against production. Every case it creates is deleted again.
const assert = require('node:assert/strict');
const fs = require('node:fs');
const {chromium} = require('playwright');
const [base='http://127.0.0.1:8080'] = process.argv.slice(2);
const checks = [];
const ok = (name, detail) => { checks.push(name); if (process.env.VERBOSE) console.log('ok  ' + name + (detail ? '  ' + detail : '')); };

(async () => {
  const browser = await chromium.launch({headless: true});
  const watch = page => {
    const problems = [];
    page.on('pageerror', e => problems.push('pageerror: ' + e));
    page.on('console', m => { if (m.type() === 'error' && !/status of 4\d\d/.test(m.text())) problems.push('console: ' + m.text()); });
    return problems;
  };
  const fits = async (page, label) => assert.equal(
    await page.evaluate(() => document.documentElement.scrollWidth <= innerWidth), true, label + ' must not scroll sideways');
  // Every visible control has a name a screen reader can announce.
  const named = async (page, label) => {
    const bare = await page.evaluate(() => [...document.querySelectorAll('button,a[href],input,select,textarea')]
      .filter(el => el.offsetParent !== null && el.type !== 'hidden')
      .filter(el => !((el.innerText || '').trim() || el.getAttribute('aria-label') || el.title || el.labels?.length ||
                      el.getAttribute('aria-labelledby') || el.placeholder))
      .map(el => el.outerHTML.slice(0, 90)));
    assert.deepEqual(bare, [], label + ': controls without an accessible name');
  };
  try {
    // ------------------------------------------------------------------ 0. the research workspace at the root
    // A researcher's own coded file is read by the engine in their browser. After the page has loaded its
    // files the browser itself refuses any further connection, so the test counts requests, not promises.
    {
      const own = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true});
      const w = await own.newPage();
      w.setDefaultTimeout(15000);
      const wProblems = watch(w), sent = [];
      // A blob: address is the worker script the page built in memory; it never reaches the network.
      w.on('request', r => { if (!r.url().startsWith('blob:')) sent.push(r.method() + ' ' + new URL(r.url()).pathname); });
      w.on('dialog', d => d.accept());
      const got = await w.goto(base + '/');
      const policy = got.headers()['content-security-policy'];
      assert.match(policy, /default-src 'none'/);
      assert.match(policy, /script-src 'self' 'wasm-unsafe-eval';/);
      assert.ok(!/'unsafe-eval'|script-src[^;]*'unsafe-inline'|https?:/.test(policy), 'no eval, inline script or outside address');
      assert.equal(new URL(w.url()).pathname + new URL(w.url()).search, '/', 'no redirect, no query');
      const starters = await w.locator('#openData, [data-act=template], #trySample').allInnerTexts();
      assert.deepEqual(starters.map(t => t.trim()), ['Open my data', 'Download template', 'Try a sample']);
      await w.waitForFunction(() => window.HELIOS_HOST && window.HELIOS_HOST.engineReady, null, {timeout: 120000});
      const outside = sent.filter(r => !/^GET \/(workspace\/[\w.\-]+)?$/.test(r));
      assert.ok(sent.length > 10 && !outside.length, 'only the page files were fetched: ' + outside.join(', '));
      assert.equal((await own.cookies()).length, 0, 'the workspace sets no cookie');
      ok('the root is the research workspace: three starters, restrictive policy, no cookie', sent.length + ' files');
      const loaded = sent.length;
      // The browser now refuses connections from this page, whatever the script asks for.
      const refused = await w.evaluate(async () => {
        const tries = {};
        try { await fetch('/healthz'); tries.fetch = 'sent'; } catch (e) { tries.fetch = 'refused'; }
        tries.beacon = navigator.sendBeacon('/healthz', 'x') ? 'queued' : 'refused';
        return tries;
      });
      assert.equal(refused.fetch, 'refused');
      const rows = ['candidate_id,patient,specimen,mhc_allele,predicted_binding_nm,tumor_expression,tumor_expression_units,gene_expressed,displayed,peptide_ifn_gamma,t_cell_source'];
      const tag = 'HB' + Date.now().toString(36).toUpperCase();
      for (let i = 1; i <= 7; i++) rows.push([`${tag}-${i}`, 'PT-' + tag, 'BX-' + tag, 'HLA-A*02:01', 40 * i, (3.5 * i).toFixed(1), 'TPM',
        i % 2 ? 'yes' : 'no', i % 3 ? 'yes' : '', i === 2 ? 'yes' : '', i === 2 ? 'peripheral_blood' : ''].join(','));
      await w.setInputFiles('#upload', {name: 'registry.csv', mimeType: 'text/csv', buffer: Buffer.from(rows.join('\n') + '\n')});
      await w.locator('#modal[open] .okline').waitFor();
      assert.match(await w.innerText('#content'), new RegExp('PT-' + tag));
      assert.match(await w.innerText('#content'), /7 targets in one case and one specimen/);
      await w.locator('[data-act=openCase]').click();
      await w.getByText('Confirm that you are authorized to work with these records here.').first().waitFor();
      assert.equal(await w.locator('#case:not([hidden]) .trow').count(), 0, 'the case opens only after the authorization line is ticked');
      await w.check('#pv-agree');
      await w.locator('[data-act=openCase]').click();
      await w.locator('#case:not([hidden]) .trow').first().waitFor();
      const shown = await w.locator('.trow').count();
      assert.equal(shown, 7, 'every row of the file is listed');
      const text = await w.innerText('#case');
      assert.match(text, new RegExp(tag + '-1'));
      assert.match(text, /Research records/);
      assert.ok(!/SYNTH/.test(text), 'no sample content in a researcher case');
      await w.locator('[data-act=evidenceMap]:visible').first().click();
      await w.locator('.heat').waitFor();
      await w.locator('[data-act=close]:visible').first().click();
      assert.deepEqual(sent.slice(loaded).filter(r => !/healthz/.test(r)), [], 'opening and reviewing a case asked the server for nothing');
      assert.equal(sent.slice(loaded).length, 0, 'even the refused attempts never left the browser');
      assert.equal((await own.cookies()).length, 0);
      ok('a researcher file with its own identifiers opens in the browser with no request to the server', tag);
      // The sample is a separate place: the tour, never this workspace.
      await w.locator('[data-act=home]:visible').first().click();
      const [tour] = await Promise.all([own.waitForEvent('page'), w.locator('#trySample').click()]);
      await tour.waitForLoadState();
      assert.equal(new URL(tour.url()).pathname, '/demo');
      assert.match(await tour.innerText('#where'), /Public demonstration/);
      assert.deepEqual((await (await own.request.get(base + '/api/demo/vaccine-cases')).json()).cases, [], 'the tour starts empty: nothing came across');
      await tour.close();
      ok('Try a sample opens the tour in its own tab and carries nothing over');
      assert.deepEqual(wProblems.filter(x => !/Content Security Policy|Refused to connect|sendBeacon/.test(x)), []);
      await own.close();
    }

    // ------------------------------------------------------------------ 1. public demonstration, no account
    const visit = await browser.newContext({viewport: {width: 1440, height: 900}, acceptDownloads: true});
    const p = await visit.newPage();
    p.setDefaultTimeout(10000);
    const problems = watch(p);
    const act = name => p.locator('[data-act=' + name + ']:visible').first().click();
    const names = () => p.locator('.choiceName').allTextContents();
    const response = await p.goto(base + '/demo', {waitUntil: 'networkidle'});
    const headers = response.headers();
    assert.match(headers['content-security-policy'], /default-src 'none'|default-src 'self'/);
    assert.ok(!/unsafe-inline|unsafe-eval/.test(headers['content-security-policy'].split('style-src')[0]), 'scripts need a nonce');
    assert.equal(headers['x-content-type-options'], 'nosniff');
    ok('home page serves with a restrictive content policy');
    assert.match(await p.innerText('#where'), /Public demonstration/);
    assert.match(await p.getAttribute('#where', 'aria-label'), /Where your work is stored: Public demonstration/);
    ok('the page says where work is stored: public demonstration');
    // The approved interface is intact: the sphere, the centred upload, the collapsible history.
    const orb = () => p.locator('#orb').evaluate(c => c.toDataURL());
    const first = await orb();
    await p.waitForFunction(before => document.querySelector('#orb').toDataURL() !== before, first);
    await p.emulateMedia({reducedMotion: 'reduce'});
    await p.waitForSelector('#orbControl:disabled');
    const still = await orb(); await p.waitForTimeout(200); assert.equal(still, await orb());
    await p.emulateMedia({reducedMotion: 'no-preference'});
    ok('the sphere animates and holds still under reduced motion');
    const drop = await p.locator('#drop').boundingBox();
    assert.ok(Math.abs((drop.x + drop.width / 2) - (290 + (1440 - 290) / 2)) < 60 || Math.abs((drop.x + drop.width / 2) - 720) < 200,
      'the upload composer stays centred');
    assert.equal(await p.locator('#sidebar').isVisible(), true);
    await p.getByRole('button', {name: 'Close sidebar', exact: true}).first().click();
    assert.equal(await p.locator('#sidebar').isVisible(), false);
    await p.getByRole('button', {name: 'Open sidebar', exact: true}).first().click();
    ok('centred upload and collapsible history');
    // Every link on the page leads somewhere real.
    const hrefs = await p.locator('nav.aboutLinks a').evaluateAll(as => as.map(a => [a.textContent, a.getAttribute('href')]));
    assert.deepEqual(hrefs.map(h => h[0]), ['Methods', 'Limitations', 'Privacy', 'Deletion', 'File formats', 'Contact',
      'Sample file', 'Run Helios on your own computer']);
    for (const [text, href] of hrefs) {
      const r = await visit.request.get(base + href);
      assert.equal(r.status(), 200, text + ' must answer');
      const body = await r.text();
      if (!href.startsWith('/sample/')) assert.match(body, /<h1/, text + ' is a real page');
      assert.ok(body.length > 200, text + ' is not a stub');
    }
    ok('methods, limitations, privacy, deletion, formats, contact, sample and local-app links all answer');
    await named(p, 'home');
    // Keyboard: the sample case can be opened without a pointer, and focus is visible.
    await p.locator('[data-act=demo]').focus();
    const outline = await p.locator('[data-act=demo]').evaluate(el => {
      const s = getComputedStyle(el); return s.outlineStyle + ' ' + s.outlineWidth + ' ' + s.boxShadow;
    });
    assert.ok(!/^none 0px none$/.test(outline), 'focused control must show a focus indicator: ' + outline);
    await p.keyboard.press('Enter');
    await p.locator('.trow').first().waitFor();
    ok('keyboard opens the sample case with visible focus');
    const start = await names();
    assert.ok(start.length >= 1);
    assert.match(await p.innerText('.results'), /Predicted binding/);
    await act('basis');
    assert.match(await p.innerText('#content'), /No learned model produced the order above/);
    await act('close');
    ok('the order states its method and that no learned model took part');
    // Inspect evidence, edit, compare, export.
    await p.getByRole('button', {name: 'View ' + start[0] + ' evidence', exact: true}).first().click();
    assert.match(await p.innerText('#content'), /No learned model contributed to this target/);
    await act('close');
    await p.getByRole('button', {name: 'Remove ' + start[0], exact: true}).first().click();
    assert.equal((await names()).includes(start[0]), false);
    await act('compare');
    assert.match(await p.innerText('#content'), new RegExp('Removed ' + start[0]));
    await act('close');
    await act('save');
    await p.getByText('Saved · Version 1').waitFor();
    const [exported] = await Promise.all([p.waitForEvent('download'), act('export')]);
    const exportedText = fs.readFileSync(await exported.path(), 'utf8');
    assert.ok(exportedText.length > 100 && !exportedText.includes(start[0] + ',selected'), 'export reflects the edited draft');
    ok('evidence, edit, compare, save and export work with no account');
    await act('record');
    assert.match(await p.innerText('#content'), /public demonstration/i);
    assert.match(await p.innerText('#content'), /private lab workspace/);
    await act('close');
    ok('Advanced tools explains what needs a private workspace');
    for (const width of [360, 800, 1280]) { await p.setViewportSize({width, height: 780}); await fits(p, 'demo case at ' + width); }
    await p.setViewportSize({width: 360, height: 780});
    await named(p, 'demo case at 360');
    await p.locator('[data-act=home]:visible, [aria-label="Open sidebar"]:visible').first().waitFor();
    ok('the case view fits 360 px');
    // A fresh visitor sees nothing of the first.
    const stranger = await browser.newContext({viewport: {width: 360, height: 780}});
    const s = await stranger.newPage();
    const strangerProblems = watch(s);
    await s.goto(base + '/demo', {waitUntil: 'networkidle'});
    await fits(s, 'home at 360');
    assert.deepEqual((await (await stranger.request.get(base + '/api/demo/vaccine-cases')).json()).cases, []);
    const caseId = await p.evaluate(() => location.hash.slice(1) || null);
    const mine = (await (await visit.request.get(base + '/api/demo/vaccine-cases')).json()).cases;
    assert.equal(mine.length, 1);
    assert.notEqual((await stranger.request.get(base + '/api/demo/vaccine-cases/' + mine[0].case_id + '/studio')).status(), 200);
    assert.equal((await stranger.request.get(base + '/api/me')).status(), 401);
    for (const id of ['#orb', '#drop', '#starters']) {
      const box = await s.locator(id).boundingBox();
      assert.ok(box && box.x >= 0 && box.x + box.width <= 360, id + ' must fit a phone screen');
    }
    assert.deepEqual(strangerProblems, []);
    await stranger.close();
    ok('a second visitor cannot see the first visitor\'s case; home fits 360 px', caseId || '');
    assert.deepEqual(problems, [], 'no script or policy errors in the demonstration');
    await visit.close();

    // ------------------------------------------------------------------ 2. a private lab workspace
    const signIn = async (who, width = 1440) => {
      const context = await browser.newContext({viewport: {width, height: 900}, acceptDownloads: true});
      const page = await context.newPage();
      page.setDefaultTimeout(10000);
      const errs = watch(page);
      page.on('dialog', d => d.accept());
      await page.goto(base + '/app', {waitUntil: 'networkidle'});
      assert.match(await page.innerText('h1'), /Development sign-in fixture/);
      await page.locator('button[value=' + who + ']').click();
      await page.waitForURL(/\/app/);
      await page.waitForLoadState('networkidle');
      return {context, page, errs};
    };
    const makeLab = async (page, name) => {
      // Signed in with no workspace selected: the create panel, or the workspace panel when one exists already.
      if (!(await page.locator('#labName').isVisible().catch(() => false))) {
        if (!(await page.locator('[data-act=workspace]').isVisible())) await page.getByRole('button', {name: 'Open sidebar', exact: true}).first().click();
        await page.locator('[data-act=workspace]:visible').first().click();
        await page.locator('details', {hasText: 'Create another workspace'}).locator('summary').click();
      }
      await page.fill('#labName', name);
      await page.locator('[data-act=createLab]:visible').click();
      await page.waitForURL(/lab=/);
      await page.waitForLoadState('networkidle');
      return new URL(page.url()).searchParams.get('lab');
    };
    const ada = await signIn('ada');
    const a = ada.page;
    const A = name => a.locator('[data-act=' + name + ']:visible').first().click();
    const stamp = Date.now().toString(36);
    const labOne = await makeLab(a, 'Browser lab one ' + stamp);
    assert.match(await a.innerText('#where'), /Hosted workspace/);
    assert.match(await a.innerText('#where'), new RegExp('Browser lab one ' + stamp));
    assert.equal(await a.locator('#error').isVisible(), false);
    ok('sign-in, workspace creation and the hosted location indicator');
    assert.match(await a.innerText('#intakeHint', {timeout: 3000}).catch(() => a.locator('#intakeHint').textContent()),
      /synthetic data only/);
    assert.equal(await a.locator('#synthetic').isDisabled(), true);
    ok('real data is closed by default: the workspace accepts synthetic data only');
    // A bad file is refused whole, naming the row and the field.
    const sample = await (await ada.context.request.get(base + '/sample/candidates.csv')).text();
    const patient = 'SYNTH-B' + stamp.toUpperCase();
    const good = sample.replace(/SYNTH-P21/g, patient);
    const upload = (page, text, name = 'candidates.csv') => page.setInputFiles('#upload', {name, mimeType: 'text/csv', buffer: Buffer.from(text)});
    await upload(a, good.replace('41.5,tpm', 'forty,tpm').replace('SYNTHETIC-S02', 'SYNTHETIC-S01'));
    await A('run');
    await a.locator('#error .issues').waitFor();
    const refused = await a.innerText('#error');
    assert.match(refused, /Row/); assert.match(refused, /Field/);
    assert.match(refused, /tumor_expression|candidate_id/);
    const listed = await (await ada.context.request.get(base + '/api/labs/' + labOne + '/vaccine-cases')).json();
    assert.equal(listed.cases.length, 0, 'a refused file stores nothing');
    ok('a bad upload is refused whole with row and field', refused.split('\n').slice(0, 2).join(' | '));
    await A('removeFile');
    await upload(a, good);
    await A('run');
    await a.locator('.trow').first().waitFor();
    const rows = await a.locator('.trow').count();
    assert.equal(rows, sample.trim().split('\n').length - 1, 'every row of the file is shown');
    const chosen = await a.locator('.choiceName').allTextContents();
    await a.getByRole('button', {name: 'Remove ' + chosen[0], exact: true}).first().click();
    await A('save');
    await a.getByText('Saved · Version 1').waitFor();
    assert.match(await a.innerText('#where'), /draft/);
    ok('import to a usable table, edit and save');
    const caseCode = await a.evaluate(() => current());
    // A new browser session finds the draft exactly as saved.
    const again = await signIn('ada');
    await again.page.goto(base + '/app?lab=' + labOne + '#' + caseCode, {waitUntil: 'networkidle'});
    if (!(await again.page.locator('.trow').first().isVisible().catch(() => false))) {
      await again.page.locator('#history button, [data-act=load]').first().click();
    }
    await again.page.locator('.trow').first().waitFor();
    assert.deepEqual(await again.page.locator('.choiceName').allTextContents(), chosen.slice(1));
    assert.deepEqual(again.errs, []);
    await again.context.close();
    ok('the saved draft reopens unchanged in a new browser session');
    // Case record: drafts and the frozen order are separate; the freeze needs an explicit choice.
    await A('record');
    await a.locator('#content h3').first().waitFor();
    assert.match(await a.innerText('#content'), /Stored in the hosted workspace/);
    assert.equal(await a.locator('#content input[name=endpoint]:checked').count(), 0, 'no endpoint is preselected');
    assert.equal(await a.locator('#freezeOk').isChecked(), false);
    await a.locator('#content [data-act=freeze]').click();
    await a.locator('#content .error, #error:visible, .toast').first().waitFor({timeout: 4000}).catch(() => {});
    assert.equal((await (await ada.context.request.get(base + '/api/labs/' + labOne + '/vaccine-cases/' + caseCode + '/studio')).json()).hosted.frozen, false);
    if (!(await a.locator('#modal[open]').count())) await A('record');
    await a.locator('#content input[name=endpoint][value=post_vaccination_readout]').check();
    await a.locator('#freezeOk').check();
    await a.locator('#content [data-act=freeze]').click();
    await a.getByText(/The frozen order can never be changed/).waitFor();
    assert.match(await a.innerText('#where'), /frozen record/);
    ok('freeze requires an endpoint and a confirmation, then the order is fixed');
    // Measured outcomes: wrong patient refused whole, then accepted; a correction needs a reason.
    const ids = good.trim().split('\n').slice(1).map(l => l.split(',')[0]);
    const states = ['tested_positive', 'tested_negative', 'untested', 'failed_qc', 'withheld', 'pooled', 'conflicting', 'unknown'];
    const table = (who, flip) => ['candidate_id,patient,specimen,result_state,value,qc_status,endpoint_dataset,assay,time_point,threshold,units,selection_method,source']
      .concat(ids.map((id, i) => {
        let st = states[i % states.length];
        if (flip && i === 0) st = 'tested_negative';
        const qc = st === 'failed_qc' ? 'fail' : st.startsWith('tested') ? 'pass' : 'not_reported';
        const value = st === 'tested_positive' ? '180' : st === 'tested_negative' ? '9' : '';
        return [id, who, 'SYNTH-TUMOUR-1', st, value, qc, 'post_vaccination_readout', 'IFN-gamma ELISPOT', 'week 12 after first dose', 50,
          'sfu_per_1e6_cells', 'all_targets_tested', 'Synthetic assay run A'].join(',');
      })).join('\r\n') + '\r\n';
    const attach = async (text, reason) => {
      if (!(await a.locator('#outFile').isVisible().catch(() => false))) await a.locator('#content details summary').first().click();
      await a.setInputFiles('#outFile', {name: 'outcomes.csv', mimeType: 'text/csv', buffer: Buffer.from(text)});
      await a.fill('#outReason', reason || '');
      await a.locator('#content [data-act=attachOutcomes]').click();
    };
    await attach(table('SYNTH-SOMEONE-ELSE'));
    await a.locator('#issueSlot .issues').waitFor();
    assert.match(await a.innerText('#issueSlot'), /patient/);
    ok('outcomes for a different patient are refused whole, in place');
    await attach(table(patient));
    await a.locator('#content').getByText(/table version 1,/).waitFor();
    assert.match(await a.innerText('#content'), /tested positive/);
    await attach(table(patient, true));
    await a.locator('#issueSlot .error, #content .error').first().waitFor();
    await attach(table(patient, true), 'Plate 2 was re-read after a QC review');
    await a.locator('#content').getByText(/table version 2,/).waitFor();
    ok('outcomes attach after the freeze; a correction needs a reason and makes version 2');
    const [file] = await Promise.all([a.waitForEvent('download'), a.locator('#content [data-act=downloadRecord]').click()]);
    const record = JSON.parse(fs.readFileSync(await file.path(), 'utf8'));
    assert.ok(record.hosted_records && JSON.stringify(record).includes('post_vaccination_readout'));
    const current = record.hosted_records['outcomes-post_vaccination_readout.json'];
    assert.equal(current.version, 2);
    assert.equal(current.history.length, 2, 'the correction and its reason are in the history');
    assert.equal(record.hosted_records['versions/outcomes-post_vaccination_readout.v1.json'].version, 1, 'version 1 is kept');
    ok('the full case record exports with both outcome versions');
    // Contribution: optional, one action, nothing preselected, nothing sent by looking.
    assert.equal(await a.locator('#content [data-act=contribute]').count(), 1);
    await a.locator('#content [data-act=contribute]').click();
    await a.getByText('Exactly what would be sent').waitFor();
    assert.equal(await a.locator('[data-purpose]:checked').count(), 0, 'no purpose is preselected');
    assert.equal(await a.locator('#previewOk').isChecked(), false);
    const previewText = await a.innerText('#content');
    assert.ok(!previewText.includes(patient), 'the preview never shows the local patient code');
    assert.match(previewText, /Never included/);
    await fits(a, 'contribution preview');
    await a.locator('#content [data-act=close]').click();
    const contrib = await (await ada.context.request.get(base + '/api/labs/' + labOne + '/contributions')).json();
    assert.equal(contrib.requests.length, 0); assert.equal(contrib.receipts.length, 0);
    ok('"Contribute reviewed results" is optional, shows every field, and previewing sends nothing');
    // A second lab cannot reach the first lab's case by any address.
    const chen = await signIn('chen', 360);
    const c = chen.page;
    const labTwo = await makeLab(c, 'Browser lab two ' + stamp);
    assert.notEqual(labTwo, labOne);
    for (const tail of ['', '/vaccine-cases', '/vaccine-cases/' + caseCode + '/studio', '/vaccine-cases/' + caseCode + '/record', '/contributions', '/audit']) {
      assert.equal((await chen.context.request.get(base + '/api/labs/' + labOne + tail)).status(), 404, 'cross-lab ' + tail);
    }
    await c.goto(base + '/app?lab=' + labOne + '#' + caseCode, {waitUntil: 'networkidle'});
    assert.equal(await c.locator('.trow').count(), 0);
    assert.ok(!(await c.content()).includes('Browser lab one'), 'another lab\'s name is never shown');
    await c.goto(base + '/app?lab=' + labTwo, {waitUntil: 'networkidle'});
    await upload(c, good);                                   // the same local identifiers in a different lab
    await c.locator('[data-act=run]:visible').first().click();
    await c.locator('.trow').first().waitFor();
    await fits(c, 'hosted case at 360');
    await named(c, 'hosted case at 360');
    await c.locator('[data-act=record]:visible').first().click().catch(async () => {
      await c.getByRole('button', {name: 'Open sidebar', exact: true}).first().click();
      await c.locator('[data-act=record]:visible').first().click();
    });
    await c.locator('#content h3').first().waitFor();
    assert.match(await c.innerText('#content'), /Save a draft first|Freeze saved version/);
    await fits(c, 'case record at 360');
    const two = await (await chen.context.request.get(base + '/api/labs/' + labTwo + '/vaccine-cases/' + caseCode + '/studio')).json();
    assert.equal(two.hosted.frozen, false, 'the second lab\'s case with the same code is its own, unfrozen');
    assert.deepEqual(chen.errs, []);
    ok('a second lab with identical local identifiers is fully separate; hosted pages fit 360 px');
    // Deletion, then sign out.
    await c.locator('#content [data-act=deleteCase]').click();
    await c.fill('#deleteCode', caseCode);
    await c.locator('#content [data-act=deleteNow]').click();
    await c.locator('#modal:not([open])').waitFor({state: 'attached'});
    assert.equal((await chen.context.request.get(base + '/api/labs/' + labTwo + '/vaccine-cases/' + caseCode + '/studio')).status(), 404);
    await A('record');
    await a.locator('#content [data-act=deleteCase]').click();
    assert.match(await a.innerText('#content'), /cannot be undone/);
    await a.fill('#deleteCode', 'wrong');
    await a.locator('#content [data-act=deleteNow]').click();
    await a.waitForTimeout(300);
    assert.equal((await ada.context.request.get(base + '/api/labs/' + labOne + '/vaccine-cases/' + caseCode + '/studio')).status(), 200);
    if (!(await a.locator('#deleteCode').isVisible().catch(() => false))) { await A('record'); await a.locator('#content [data-act=deleteCase]').click(); }
    await a.fill('#deleteCode', caseCode);
    await a.locator('#content [data-act=deleteNow]').click();
    await a.locator('#orb').waitFor();
    assert.equal((await ada.context.request.get(base + '/api/labs/' + labOne + '/vaccine-cases/' + caseCode + '/studio')).status(), 404);
    ok('deletion needs the case code typed, then the case is gone for good');
    for (const [who, lab] of [[ada, labOne], [chen, labTwo]]) {
      const host = await who.page.evaluate(() => window.HELIOS_HOST.headers);
      const closed = await who.context.request.post(base + '/api/labs/' + lab + '/close', {data: {}, headers: {...host, Origin: base}});
      assert.equal(closed.status(), 200);
    }
    await a.locator('[data-act=signOut]:visible').first().click();
    await a.waitForURL(u => !/\/app/.test(String(u)));
    assert.equal((await ada.context.request.get(base + '/api/me')).status(), 401);
    ok('workspaces close and sign-out ends the session');
    assert.deepEqual(ada.errs, [], 'no script or policy errors in the workspace');
    await ada.context.close(); await chen.context.close();
    console.log(JSON.stringify({ok: true, base, checks: checks.length, passed: checks}, null, 1));
  } catch (error) {
    console.log(JSON.stringify({ok: false, base, passed: checks, failed_after: checks.at(-1) || null, error: String(error && error.stack || error)}, null, 1));
    process.exitCode = 1;
  } finally {
    await browser.close();
  }
})();
