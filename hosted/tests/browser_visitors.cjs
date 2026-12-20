// node hosted/tests/browser_visitors.cjs BASE_URL
//
// Two people using the sample tour at the same time, in two real browsers, against an address that is
// already serving the build — the packaged application behind its own proxy, for instance. It checks
// the three things the acceptance notes ask for and that nothing else here covers: a visitor who
// arrives from an outside page lands on the tour; two independent visitors keep separate work; and a
// visitor who clears the tour does not get it back by refreshing, going Back or typing the address.
//
// Nothing a researcher owns is involved: the tour holds built-in fictional records only.
const {chromium} = require('playwright');

const base = (process.argv[2] || '').replace(/\/$/, '');
if (!base) {
  console.error('usage: node hosted/tests/browser_visitors.cjs BASE_URL');
  process.exit(2);
}

const checks = [];
const failures = [];
const check = (name, pass, detail) => {
  checks.push(name);
  if (pass) console.log('ok  ' + name + (detail ? '  — ' + detail : ''));
  else {failures.push(name); console.log('FAILED  ' + name + (detail ? '  — ' + detail : ''))}
};

// The tour's own calls carry this header; a call without it is refused, which is the point of the
// check below. Nothing here reaches the researcher workspace at the root.
const SEND = {'content-type': 'application/json', 'x-qhl-workspace': '1'};

async function visitor(browser) {
  const context = await browser.newContext({ignoreHTTPSErrors: true});
  const page = await context.newPage();
  const post = (path, body) => page.evaluate(async a => {
    const r = await fetch('/api/demo/sample-map' + a.path,
                          {method: 'POST', headers: a.SEND, body: JSON.stringify(a.body || {})});
    const text = await r.text();
    let json = null; try {json = JSON.parse(text)} catch (e) {}
    return {status: r.status, body: json, text: text.slice(0, 160)};
  }, {path, body: body || {}, SEND});
  const read = path => page.evaluate(async a => {
    const r = await fetch('/api/demo/sample-map' + a.path);
    const text = await r.text();
    let json = null; try {json = JSON.parse(text)} catch (e) {}
    return {status: r.status, body: json, text: text.slice(0, 160)};
  }, {path});
  const cookie = async () => (await context.cookies())
    .filter(c => c.name.includes('demo')).map(c => c.name + '=' + c.value).join(' ');
  return {context, page, post, read, cookie,
          saved: async id => (((await read('/' + id)).body || {}).drafts || []).map(d => d.name)};
}

(async () => {
  const browser = await chromium.launch();
  try {
    // One visitor arrives the way a reader of an outside page does: a link on another origin.
    const outside = await visitor(browser);
    await outside.page.goto('about:blank');
    await outside.page.setContent(`<a id="go" href="${base}/demo">Try the sample</a>`);
    await Promise.all([outside.page.waitForNavigation({waitUntil: 'load'}), outside.page.click('#go')]);
    const landed = outside.page.url().replace(/\/$/, '');
    const body = await outside.page.textContent('body');
    check('a link on an outside page lands on the sample tour',
          landed === base + '/demo' && /sample|tour/i.test(body), landed);
    await outside.context.close();

    const a = await visitor(browser), b = await visitor(browser);
    await a.page.goto(base + '/demo', {waitUntil: 'load'});   // the tour first, so Back has somewhere to go
    await a.page.goto(base + '/demo/sample-map', {waitUntil: 'load'});
    await b.page.goto(base + '/demo/sample-map', {waitUntil: 'load'});
    const mapA = await a.post('/example'), mapB = await b.post('/example');
    check('both visitors open the built-in example at the same time',
          mapA.status === 200 && mapB.status === 200,
          `${(mapA.body || {}).map_id} and ${(mapB.body || {}).map_id}`);

    const cookieA = await a.cookie(), cookieB = await b.cookie();
    check('each visitor is a separate session', !!cookieA && !!cookieB && cookieA !== cookieB);

    const refused = await a.page.evaluate(async path => {
      const r = await fetch(path, {method: 'POST', headers: {'content-type': 'application/json'}, body: '{}'});
      return r.status;
    }, '/api/demo/sample-map/example');
    check('a call that did not come from the tour page is refused', refused === 403, 'status ' + refused);

    // One visitor saves a comparison. It must stay with that visitor.
    const ids = ((mapA.body || {}).targets || []).slice(0, 3).map(t => t.id);
    const name = 'FIRST-VISITOR-ONLY';
    const save = await a.post('/' + mapA.body.map_id + '/drafts',
                              {name, baseline: ids, draft: ids, modality: 1, revision: 0});
    check('the first visitor saves a comparison', save.status === 200, save.text.slice(0, 60));
    check('the saved comparison belongs to the visitor who saved it',
          (await a.saved(mapA.body.map_id)).includes(name));
    const seenByB = await b.saved(mapB.body.map_id);
    check('the second visitor sees none of it', seenByB.length === 0, JSON.stringify(seenByB));
    const pageB = await b.page.textContent('body');
    check('and nothing of it reaches the second visitor\u2019s page', !pageB.includes(name));

    // The first visitor clears the tour. Nothing brings it back.
    const reset = await a.page.evaluate(async a2 => {
      const r = await fetch('/api/demo/reset', {method: 'POST', headers: a2.SEND, body: '{}'});
      return r.status;
    }, {SEND});
    check('clearing the tour is accepted', reset === 200, 'status ' + reset);
    await a.page.reload({waitUntil: 'load'});
    await a.page.waitForTimeout(1200);
    const afterRefresh = await a.saved(mapA.body.map_id);
    check('a refresh does not bring the cleared comparison back',
          !afterRefresh.includes(name), JSON.stringify(afterRefresh));
    await a.page.goBack({waitUntil: 'load'}).catch(() => {});
    await a.page.waitForTimeout(600);
    check('going Back does not bring it back', !(await a.saved(mapA.body.map_id)).includes(name));
    await a.page.goto(base + '/demo/sample-map', {waitUntil: 'load'});
    await a.page.waitForTimeout(1200);
    const afterDirect = await a.saved(mapA.body.map_id);
    const text = await a.page.textContent('body');
    check('typing the address again does not bring it back',
          !afterDirect.includes(name) && !text.includes(name), JSON.stringify(afterDirect));

    // The other visitor was never touched by any of that.
    const stillB = await b.read('/' + mapB.body.map_id);
    check('the second visitor is still working, untouched', stillB.status === 200,
          'status ' + stillB.status);
  } finally {
    await browser.close();
  }

  console.log(`\n${checks.length - failures.length} checks passed, ${failures.length} failed`);
  if (failures.length) process.exit(1);
})().catch(error => {console.error(error); process.exit(1)});
