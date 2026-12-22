// node tests/browser_studio.cjs PYTHON [PORT]
const assert = require('node:assert/strict');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {spawn} = require('node:child_process');
const {chromium} = require('playwright');
const [python='python', port='8924'] = process.argv.slice(2);
const root = path.resolve(__dirname,'..');
const work = fs.mkdtempSync(path.join(os.tmpdir(),'helios-studio-'));
const url = 'http://127.0.0.1:'+port+'/vaccine-cases';
let server, browser;
async function start(){
  server=spawn(python,['-I','src/workspace.py','--work-dir',work,'serve','--port',port],{cwd:root,stdio:'inherit'});
  for(let i=0;i<100;i++){
    if(server.exitCode!=null) throw new Error('Workspace exited');
    try {if((await fetch(url)).ok) return;} catch {}
    await new Promise(resolve=>setTimeout(resolve,180));
  }
  throw new Error('Workspace did not respond');
}
async function stop(){
  if(server&&server.exitCode===null&&server.signalCode===null) await new Promise(r=>{server.once('exit',r);server.kill()});
}
(async()=>{
  try{
    await start();
    browser=await chromium.launch({headless:true});
    const p=await browser.newPage({viewport:{width:1440,height:900}});
    p.setDefaultTimeout(8000);
    const errors=[];p.on('pageerror',e=>errors.push(String(e)));
    const byName=name=>p.getByRole('button',{name,exact:true}).first().click();
    const act=name=>p.locator('[data-act='+name+']:visible').first().click();
    const names=()=>p.locator('.choiceName').allTextContents();
    const upload=buf=>p.setInputFiles('#upload',{name:'case.csv',mimeType:'text/csv',buffer:Buffer.from(buf)});
    // With reduced motion the sphere is one fixed frame. Capture it before any case exists.
    // A case is opened from the list in the page, never from the address, so the third capture clicks
    // its way into one instead of asking for it by name in the URL.
    const still=async(open=null)=>{
      const quiet=await browser.newContext({reducedMotion:'reduce'});
      const q=await quiet.newPage();
      await q.goto(url,{waitUntil:'networkidle'});
      if(open)await open(q);
      const frame=await q.locator('#orb').evaluate(c=>c.toDataURL());
      await quiet.close();
      return frame;
    };
    const design=await still();
    await p.goto(url,{waitUntil:'networkidle'});
    // The decorative sphere animates only on the visible home screen.
    const orb=()=>p.locator('#orb').evaluate(c=>c.toDataURL());
    const expectStill=async()=>{
      const frame=await orb();
      await p.waitForTimeout(180);
      assert.ok(frame===(await orb()),'Paused orb must not change');
    };
    const expectMoving=async()=>{
      const frame=await orb();
      await p.waitForFunction(before=>document.querySelector('#orb').toDataURL()!==before,frame);
    };
    await p.emulateMedia({reducedMotion:'no-preference'});
    await expectMoving();
    await byName('Pause animation');await expectStill();
    await byName('Play animation');await expectMoving();
    await p.emulateMedia({reducedMotion:'reduce'});
    await p.waitForSelector('#orbControl:disabled');
    await expectStill();
    await p.emulateMedia({reducedMotion:'no-preference'});
    await expectMoving();
    // Thousands of individually drawn specks in every frame.
    const specks=await p.evaluate(()=>new Promise(done=>{
      const proto=CanvasRenderingContext2D.prototype,arc=proto.arc,clear=proto.clearRect;
      let count=-1;
      proto.clearRect=function(...a){
        if(count<0)count=0;else{proto.arc=arc;proto.clearRect=clear;done(count)}
        return clear.apply(this,a);
      };
      proto.arc=function(...a){if(count>=0)count++;return arc.apply(this,a)};
    }));
    assert.ok(specks>=5000,'Expected thousands of specks per frame, saw '+specks);
    // Blue through violet only: blue is the strongest channel of every solid pixel.
    const ink=await p.locator('#orb').evaluate(c=>{
      const d=c.getContext('2d').getImageData(0,0,c.width,c.height).data;
      let solid=0,off=0;
      for(let i=0;i<d.length;i+=4)if(d[i+3]>128){solid++;if(d[i+2]<d[i]||d[i+2]<d[i+1])off++}
      return {solid,off};
    });
    assert.ok(ink.solid>20000&&ink.off===0,'Sphere palette left the blue-violet range: '+JSON.stringify(ink));
    // It holds still behind a dialog and in a background tab, then resumes.
    await act('help');await p.locator('#modal[open]').waitFor();await expectStill();
    await act('close');await expectMoving();
    await p.evaluate(()=>{
      Object.defineProperty(document,'hidden',{configurable:true,get:()=>true});
      document.dispatchEvent(new Event('visibilitychange'));
    });
    await expectStill();
    await p.evaluate(()=>{delete document.hidden;document.dispatchEvent(new Event('visibilitychange'))});
    await expectMoving();
    // Desktop: the case history sidebar is visible and collapses.
    assert.equal(await p.locator('#sidebar').isVisible(),true);
    await byName('Close sidebar');assert.equal(await p.locator('#sidebar').isVisible(),false);
    await byName('Open sidebar');assert.equal(await p.locator('#sidebar').isVisible(),true);
    await act('demo');
    await p.locator('.trow').first().waitFor();
    await expectStill();
    assert.deepEqual(await names(),['C06','C02','C19']);
    // Adding a target to a draft must never look like an assay result.
    const glyphs=selector=>p.locator(selector+' svg').evaluateAll(nodes=>nodes.map(n=>n.dataset.glyph));
    assert.deepEqual(await glyphs('.selectTarget[aria-pressed=true]'),['bookmark','bookmark','bookmark']);
    assert.equal(await p.locator('.selectTarget[aria-pressed=false] [data-glyph=addBookmark]').count(),17);
    assert.deepEqual(await p.locator('.trow').first().locator('.status svg').evaluateAll(nodes=>nodes.map(n=>n.dataset.glyph)),['check','check','minus']);
    const unknown=p.locator('.trow .status.unk').first();
    assert.match(await unknown.getAttribute('aria-label'),/Unknown/);
    await unknown.click();await p.locator('#content .assay').first().waitFor();await act('close');
    // The page states which method ordered the table, its limits, and whether a model took part.
    assert.match(await p.innerText('.results'),/Predicted binding affinity, strongest first \(nM\)/);
    await act('basis');
    const basis=await p.innerText('#content');
    assert.match(basis,/confident binder at or below 500 nM/);
    assert.match(basis,/supplied predictions from your file, not laboratory measurements/);
    assert.match(basis,/No learned model produced the order above/);
    await act('close');
    await byName('View C02 evidence');
    assert.deepEqual(await glyphs('#content .assayicon'),['rna','display','tCell','tumor','vaccinated']);
    assert.deepEqual(await glyphs('#content [data-act=toggle]'),['removeBookmark']);
    assert.match(await p.innerText('#content'),/Tumor recognition/);await act('close');
    await byName('Remove C02');await byName('Add C10');await byName('Move C10 up');
    await act('compare');assert.match(await p.innerText('#content'),/Added C10/);await act('close');
    await act('save');await p.getByText('Saved · Version 1').waitFor();
    // With a case open, nothing outside the page names it: the address stays the application's own, the
    // window keeps a generic title and no history entry carries a code from the file.
    assert.deepEqual(await p.evaluate(()=>[location.href,document.title,JSON.stringify(history.state||null)]),
                     [url, 'Helios Studio', 'null'],'an open case is named outside the page');
    await stop();await start();await p.reload({waitUntil:'networkidle'});
    // A reload returns to the case list, because no case is named in the address any more. The saved
    // draft is still there: it is reached the way a researcher reaches it, by opening the case again.
    assert.deepEqual(await names(),[]);
    await p.locator('.historyItem').first().click();
    await p.locator('#case:not([hidden])').waitFor();
    assert.deepEqual(await names(),['C06','C10','C19']);
    for(const width of [360, 800, 1024, 1280]){
      await p.setViewportSize({width,height:820});
      assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true);
    }
    await byName('New case');
    await expectMoving();
    // Phone: the sidebar becomes a drawer, and the sphere and composer fit the screen.
    await p.setViewportSize({width:390,height:844});
    assert.equal(await p.locator('#sidebar').isVisible(),false);
    for(const id of ['#orb','#drop','#starters']){
      const box=await p.locator(id).boundingBox();
      assert.ok(box&&box.x>=0&&box.x+box.width<=390,id+' must fit a phone screen');
    }
    assert.equal(await p.evaluate(()=>document.documentElement.scrollWidth<=innerWidth),true);
    await byName('Open sidebar');assert.equal(await p.locator('#sidebar').isVisible(),true);
    await p.keyboard.press('Escape');assert.equal(await p.locator('#sidebar').isVisible(),false);
    await expectMoving();
    await p.setViewportSize({width:1440,height:900});
    await upload('candidate_id,patient,specimen\nQ1,A,S\nQ2,B,S');
    await act('run');await p.locator('#error').waitFor();assert.match(await p.innerText('#error'),/patient/);
    await act('removeFile');
    const [file]=await Promise.all([p.waitForEvent('download'),act('template')]);
    const blank=fs.readFileSync(await file.path(),'utf8');
    // The template ships sample rows under the example codes. A researcher is told to replace them, so
    // uploading it unchanged is refused: the sample rows must never open as somebody's own research.
    // The refusal is answered in Case details, so that block has to be on screen with the question in it.
    await upload(blank);
    await act('run');await p.locator('#error').waitFor();
    assert.match(await p.innerText('#error'),/example codes \(SYNTHETIC-T01/);
    assert.equal(await p.locator('#synthetic').isVisible(),true,'the origin question must be on screen');
    // Replacing the sample codes with the researcher's own is the other remedy the refusal names, and it
    // opens the case as research records. This is the path a filled-in template actually takes.
    await act('removeFile');
    await upload(blank.replace(/SYNTHETIC-T0/g,'CR04').replace(/DEMO07/g,'CR04P'));
    await act('run');await p.locator('.trow').first().waitFor();
    assert.doesNotMatch(await p.innerText('#case .hrow'),/Synthetic/,'own records are not badged as synthetic');
    await byName('New case');
    // The same file, opened as the example it is, keeps the sample rows apart from research.
    await upload(blank);
    await act('options');await p.locator('#synthetic').check();
    await act('run');await byName('View SYNTHETIC-T01 evidence');
    assert.match(await p.innerText('#content'),/blinded/);
    await p.locator('#content .assay').filter({hasText:'Tumor recognition'}).locator('summary').click();
    assert.match(await p.innerText('#content'),/Synthetic report A/);
    // How each measurement is known, kept apart, and no model credited for the order.
    assert.match(await p.innerText('#content .states'),/Measured/);
    assert.match(await p.innerText('#content'),/Not measured:/);
    assert.match(await p.innerText('#content'),/No learned model contributed to this target/);
    // Published evidence for the reported assays, with citations, on demand only.
    await byName('Find published evidence');
    await p.waitForFunction(()=>!/Searching the evidence library/.test(document.getElementById('lit')?.innerText||''),null,{timeout:60000});
    const lit=await p.innerText('#lit');
    assert.ok(/verified claims|closely enough|not available/.test(lit),'literature panel must answer: '+lit);
    if(/verified claims/.test(lit)){
      await p.locator('#lit .assay').first().locator('summary').click();
      assert.match(await p.innerText('#lit'),/DOI |PMID |release/);
      assert.match(await p.innerText('#lit'),/Limitations:/);
      assert.match(await p.innerText('#lit'),/no weight in the order of targets/);
    }
    await act('close');
    assert.equal(await p.locator('.choiceName').count(),3);
    await byName('New case');
    await upload('candidate_id,gene_expressed,displayed,peptide_ifn_gamma\nZ9,yes,no,yes\nX32,yes,,');
    await act('run');await p.fill('#patient','CA069');await p.fill('#specimen','S1');await act('run');
    await p.locator('.trow').first().waitFor();assert.deepEqual(await names(),[]);
    await byName('Add Z9');await act('save');await p.getByText('Saved · Version 1').waitFor();
    await act('search');await p.fill('#find','CA069');await p.locator('#matches button').first().click();
    await p.locator('#advanced').click();await p.locator('#side-create').waitFor();await p.waitForLoadState('networkidle');await p.locator('#back-studio').click();
    // The link back from the advanced page names no case either, so it lands on the case list. The case
    // and its saved draft are reached from there, by searching for the coded case the way a researcher does.
    await p.locator('#case').waitFor({state:'hidden'});
    await act('search');await p.fill('#find','CA069');await p.locator('#matches button').first().click();
    await p.locator('.trow').first().waitFor();assert.deepEqual(await names(),['Z9']);
    // A case given as a binding percentile is ordered on its own scale, and the weak binder is excluded.
    await byName('New case');
    await upload('candidate_id,patient,specimen,predicted_binding_rank\nR1,CB070,S1,0.2\nR2,CB070,S1,8\nR3,CB070,S1,1.1');
    await act('run');
    await p.locator('.trow').first().waitFor();
    assert.deepEqual(await names(),['R1','R3']);
    assert.match(await p.innerText('.results'),/Predicted binding percentile, strongest first \(%Rank\)/);
    assert.match(await p.innerText('.thead'),/%Rank/);
    // No confident binder: Helios explains the abstention instead of starting a draft.
    await byName('New case');
    await upload('candidate_id,patient,specimen,predicted_binding_nm\nW1,CB071,S1,900\nW2,CB071,S1,1500');
    await act('run');
    await p.locator('.trow').first().waitFor();
    assert.deepEqual(await names(),[]);
    assert.match(await p.innerText('.results'),/No target binds at or below 500 nM/);
    // Editing a draft updates the evidence comparison immediately, in coverage terms only.
    await byName('New case');
    await upload('candidate_id,patient,specimen,predicted_binding_nm,gene_expressed,displayed\nE1,CB072,S1,120,yes,yes\nE2,CB072,S1,300,yes,\nE3,CB072,S1,480,,');
    await act('run');
    await p.locator('.trow').first().waitFor();
    await act('save');await p.getByText('Saved · Version 1').waitFor();
    assert.equal(await p.locator('.changes').count(),0,'a saved draft shows no pending changes');
    await byName('Remove E3 from draft');
    await p.locator('.changes').waitFor();
    const chg=await p.innerText('.changes');
    assert.match(chg,/Since the saved version/);
    assert.match(chg,/Targets removed/);
    assert.match(chg,/Measurements resolved/);
    assert.match(chg,/not a prediction of vaccine effect/);
    // The literature panel is reachable from the draft and keeps case questions off the library.
    await byName('Ask the literature');
    assert.deepEqual(await glyphs('.asks button'),['support','contradict','replication','gaps']);
    assert.deepEqual(await glyphs('#askBox [data-act=ask]'),['search']);
    await byName('What measurements are missing for this case?');
    assert.deepEqual(await glyphs('#askBox [data-act=ask]'),['gaps']);
    assert.equal(await p.innerText('#askBox [data-act=ask]'),'Check case');
    await act('ask');
    await p.locator('#askOut').waitFor();
    await p.waitForFunction(()=>document.getElementById('askOut')?.innerText.length>20);
    assert.match(await p.innerText('#askOut'),/From this case record|Every question in this case/);
    assert.match(await p.innerText('#askOut'),/not a negative result/);
    // "The opposite" lists a passage only when that passage itself matches closely. For an observation
    // whose close passages are all positive it says so instead of listing loosely related negative papers.
    const askLibrary=async(kind,text)=>{
      await byName(kind);
      await p.fill('#askText',text);
      await act('ask');
      await p.waitForFunction(()=>{const t=document.getElementById('askOut')?.innerText||'';return t.length>20&&!/^Searching/.test(t)},null,{timeout:60000});
      return p.innerText('#askOut');
    };
    const opposite=await askLibrary('Which studies report the opposite?','epitope spreading occurs after cancer vaccination');
    if(!/not available/.test(opposite)){
      assert.match(opposite,/none of them is recorded as a negative or inconclusive finding/);
      assert.match(opposite,/not evidence that no such study exists/);
      assert.equal(await p.locator('#askOut .assay').count(),0,'no loosely related paper may be listed as the opposite');
      const support=await askLibrary('What published evidence supports this?','epitope spreading occurs after cancer vaccination');
      assert.match(support,/closely matching passage/);
      const close=await p.locator('#askOut>.flow .assay').count();
      assert.ok(close>=1,'a close passage is listed');
      if(await p.locator('#askOut details.loose').count()){
        assert.match(await p.innerText('#askOut details.loose summary'),/loosely related passages?, not counted/);
        assert.equal(await p.locator('#askOut details.loose').evaluate(e=>e.open),false,'loosely related passages start collapsed');
        await p.locator('#askOut details.loose>summary').focus();
        await p.keyboard.press('Enter');
        assert.equal(await p.locator('#askOut details.loose').evaluate(e=>e.open),true,'opens from the keyboard');
        assert.match(await p.innerText('#askOut details.loose'),/are not counted as matches/);
      }
    }
    await act('close');
    assert.deepEqual(errors,[]);
    // Decorative only: the fixed frame is the same with no cases, with saved cases, and with a case open.
    assert.equal(await still(),design,'The sphere changed after cases were saved');
    assert.equal(await still(async q=>{
      await q.locator('.historyItem').first().click();
      await q.locator('#case:not([hidden])').waitFor();
    }),design,'The sphere changed with an open case');
    // Motion never jumps or restarts. Step a controlled clock through 24 s, long enough for
    // every halo and many drifting specks to wrap, and compare successive frames.
    const timed=await browser.newPage({viewport:{width:900,height:700}});
    await timed.clock.install();
    await timed.goto(url,{waitUntil:'domcontentloaded'});
    await timed.clock.runFor(300);
    const change=()=>timed.locator('#orb').evaluate(c=>{
      const d=c.getContext('2d').getImageData(0,0,c.width,c.height).data,q=window.orbBefore;
      let sum=0;
      if(q)for(let i=0;i<d.length;i++)sum+=Math.abs(d[i]-q[i]);
      window.orbBefore=d;
      return sum/d.length;
    });
    await change();
    const steps=[];
    for(let i=0;i<240;i++){await timed.clock.runFor(100);steps.push(await change())}
    const ordered=steps.slice().sort((a,b)=>a-b),typical=ordered[120];
    assert.ok(ordered[0]>typical/3,'The sphere stalled: '+ordered[0]+' against a typical '+typical);
    assert.ok(ordered[239]<typical*3,'The sphere jumped: '+ordered[239]+' against a typical '+typical);
    await timed.close();
    console.log('PASS Studio intake, evidence, edits, restart, responsive layout, advanced tools, sphere motion.');
  }finally{
    if(browser)await browser.close();
    await stop();
    fs.rmSync(work,{recursive:true,force:true});
  }
})().catch(e=>{console.error(e);process.exitCode=1});
