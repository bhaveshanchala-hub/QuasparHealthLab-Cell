// Browser check of the built website. Run through website/tests/run_browser.py, which builds and serves it.
//   node website/tests/browser_site.cjs http://127.0.0.1:PORT [screenshot-directory]
const { chromium } = require('playwright');
const base = process.argv[2], shots = process.argv[3];
let failed = 0;
const check = (name, ok, detail) => { console.log(`${ok ? 'ok  ' : 'FAIL'} ${name}${ok || !detail ? '' : ' — ' + detail}`); if (!ok) failed++; };
const PAGES = ['/', '/platform/', '/research/', '/validation/', '/docs/', '/docs/formats/', '/docs/local/', '/docs/hosting/', '/docs/api/', '/about/', '/contact/', '/launch/'];

(async () => {
  const browser = await chromium.launch({ args: ['--no-proxy-server'] });
  const problems = [], elsewhere = [];
  const open = async (viewport, extra = {}) => {
    const context = await browser.newContext({ viewport, deviceScaleFactor: shots ? 2 : 1, ...extra });
    const page = await context.newPage();
    page.on('console', m => { if (m.type() === 'error') problems.push(m.text()); });
    page.on('pageerror', e => problems.push(e.message));
    page.on('request', r => { if (!r.url().startsWith(base) && !r.url().startsWith('data:')) elsewhere.push(r.url()); });
    return { context, page };
  };
  const ink = page => page.evaluate(() => {
    const c = document.getElementById('orb'), d = c.getContext('2d').getImageData(0, 0, c.width, c.height).data;
    let painted = 0, sum = 0;
    for (let i = 3; i < d.length; i += 4 * 97) { if (d[i] > 0) painted++; sum = (sum + d[i] * (i % 8191) + d[i - 1]) % 2147483647; }
    return { painted, sum };
  });

  // Desktop
  let { context, page } = await open({ width: 1360, height: 900 });
  await page.goto(base + '/', { waitUntil: 'load' });
  check('home: the headline is the one agreed', (await page.textContent('h1')).trim() === 'Accelerating personalized cancer vaccine discovery.');
  check('home: the sphere is the first thing in the hero, above the headline',
    await page.evaluate(() => document.getElementById('orb').getBoundingClientRect().bottom <= document.querySelector('h1').getBoundingClientRect().top + 2));
  await page.waitForSelector('#orb[data-ready="1"]');
  const first = await ink(page);
  check('home: the sphere is painted', first.painted > 2000, String(first.painted));
  await page.waitForTimeout(450);
  const second = await ink(page);
  check('home: the sphere moves', second.sum !== first.sum);
  await page.click('#orbControl');
  await page.waitForTimeout(120);
  const held = await ink(page);
  await page.waitForTimeout(400);
  check('home: the sphere holds still when paused', (await ink(page)).sum === held.sum);
  check('home: the pause control says what it will do', (await page.getAttribute('#orbControl', 'aria-label')) === 'Play animation');
  await page.click('#orbControl');
  await page.waitForTimeout(300);
  check('home: and moves again when played', (await ink(page)).sum !== held.sum);
  const primary = page.locator('.hero .acts a').first();
  check('home: the primary action is Launch Studio', (await primary.textContent()).trim() === 'Launch Studio' && (await primary.getAttribute('class')) === 'go');
  check('home: Launch Studio is in view without scrolling', await primary.evaluate(el => el.getBoundingClientRect().bottom <= innerHeight));
  const font = await page.evaluate(async () => { await document.fonts.ready; return document.fonts.check('16px DM'); });
  check('home: the Studio typeface is loaded from this site', font);
  if (shots) await page.screenshot({ path: `${shots}/website-home.png` });
  if (shots) await page.screenshot({ path: `${shots}/website-home-full.png`, fullPage: true });

  for (const path of PAGES) {
    await page.goto(base + path, { waitUntil: 'load' });
    const over = await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
    check(`${path}: fits a desktop window`, over <= 0, `${over}px too wide`);
    check(`${path}: one h1`, (await page.locator('h1').count()) === 1);
    if (shots && path !== '/') await page.screenshot({ path: `${shots}/website${path.replace(/\/$/, '').replace(/\//g, '-')}.png`, fullPage: true });
  }
  await page.goto(base + '/validation/');
  check('validation: its own navigation entry is marked current', (await page.getAttribute('nav [data-nav="validation"]', 'aria-current')) === 'page'
    && (await page.locator('nav [aria-current]').count()) === 1);
  await page.goto(base + '/');
  await page.click('nav >> text=Platform');
  await page.waitForURL('**/platform/');
  check('navigation: Platform opens the platform page', (await page.textContent('h1')).trim() === 'Helios Studio');
  await page.click('.brand >> nth=0');
  await page.waitForURL(base + '/');
  check('navigation: the mark leads home', true);
  await page.keyboard.press('Tab');
  check('keyboard: the first stop is “Skip to content”', (await page.evaluate(() => document.activeElement.textContent)) === 'Skip to content');
  const missing = await page.goto(base + '/no-such-page/');
  check('a missing page answers 404', missing.status() === 404);
  await context.close();

  // Reduced motion
  ({ context, page } = await open({ width: 1360, height: 900 }, { reducedMotion: 'reduce' }));
  await page.goto(base + '/');
  await page.waitForSelector('#orb[data-ready="1"]');
  const still = await ink(page);
  await page.waitForTimeout(400);
  check('reduced motion: the sphere is drawn', still.painted > 2000);
  check('reduced motion: and does not move', (await ink(page)).sum === still.sum);
  check('reduced motion: the pause control is switched off', await page.isDisabled('#orbControl'));
  await context.close();

  // Phone
  ({ context, page } = await open({ width: 390, height: 800 }, { hasTouch: true, isMobile: true }));
  for (const path of PAGES) {
    await page.goto(base + path, { waitUntil: 'load' });
    const over = await page.evaluate(() => document.documentElement.scrollWidth - document.documentElement.clientWidth);
    check(`${path}: fits a phone`, over <= 0, `${over}px too wide`);
  }
  await page.goto(base + '/');
  check('phone: the menu starts closed', !(await page.isVisible('nav')) && (await page.getAttribute('#menu', 'aria-expanded')) === 'false');
  await page.click('#menu');
  check('phone: the menu opens and offers Launch Studio', (await page.isVisible('nav >> text=Launch Studio')) && (await page.getAttribute('#menu', 'aria-expanded')) === 'true');
  if (shots) await page.screenshot({ path: `${shots}/website-phone-menu.png` });
  await page.click('nav >> text=Research');
  await page.waitForURL('**/research/');
  check('phone: a menu choice opens its page', (await page.textContent('h1')).includes('Questions'));
  await page.goto(base + '/');
  if (shots) await page.screenshot({ path: `${shots}/website-phone-home.png` });
  await context.close();

  check('no request left this site', elsewhere.length === 0, elsewhere.slice(0, 3).join(' '));
  const real = problems.filter(p => !/no-such-page|404/.test(p));
  check('no errors in the console', real.length === 0, real.slice(0, 3).join(' | '));
  await browser.close();
  console.log(failed ? `${failed} check(s) failed` : 'all checks passed');
  process.exit(failed ? 1 : 0);
})();
