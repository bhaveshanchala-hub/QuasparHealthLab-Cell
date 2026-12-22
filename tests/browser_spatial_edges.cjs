// The conditions a researcher does not choose: no 3D graphics, no network, a narrow window, a system
// set to reduce motion, and an outcome the workspace is holding back.
//
//   python src/studio_bundle.py --serve 8951 --version check
//   NODE_PATH=<playwright> node tests/browser_spatial_edges.cjs
//
// This runs against the packaged build, the same one a researcher installs.
const {chromium}=require('playwright');
const BASE='http://127.0.0.1:'+(process.env.PORT||8951)+'/';
const SHOTS=process.env.SHOTS||'/var/tmp/wsx/shots-spatial';
let passed=0,failed=0;
const ok=(what,cond,note)=>{if(cond)passed++;else failed++;
 console.log('  '+(cond?'pass':'FAIL')+'  '+what+(note!==undefined?'  '+note:''))};

async function ready(context,opts){
 const page=await context.newPage(opts||{viewport:{width:1440,height:960}});
 await page.goto(BASE,{waitUntil:'domcontentloaded'});
 await page.waitForFunction(()=>window.HELIOS_HOST&&window.HELIOS_HOST.engineReady===true
   &&window.HELIOS_SPATIAL,null,{timeout:240000});
 return page;
}
async function openExample(page){
 await page.click('[data-act="spatialOpen"]');
 await page.waitForSelector('#sExample',{timeout:30000});
 await page.click('#sExample');
 await page.waitForFunction(()=>window.HELIOS_SPATIAL.state()!==null,null,{timeout:120000});
 await page.waitForTimeout(500);
}

(async()=>{
 const browser=await chromium.launch({args:['--no-sandbox','--use-gl=swiftshader','--enable-unsafe-swiftshader']});

 // --- 1. no 3D graphics at all --------------------------------------------------------------------
 {
  const context=await browser.newContext();
  // Not "a slow GPU": webgl2 simply is not there, the way it is not there on a locked-down machine.
  await context.addInitScript(()=>{
   const real=HTMLCanvasElement.prototype.getContext;
   HTMLCanvasElement.prototype.getContext=function(kind,...rest){
    if(String(kind).indexOf('webgl')===0)return null;
    return real.call(this,kind,...rest);
   };
  });
  const page=await ready(context);
  await openExample(page);
  ok('without 3D graphics the viewer says so instead of failing',
    await page.evaluate(()=>window.HELIOS_SPATIAL.fallback()===true));
  const text=await page.textContent('#spatialLayer');
  ok('it names what is still available', /3D graphics are not available/.test(text)&&/slices/.test(text));
  const slices=await page.evaluate(()=>Object.keys(window.HELIOS_SPATIAL.slices()).length);
  ok('the linked slices are still drawn', slices===3, slices);
  const ev=await page.evaluate(()=>window.HELIOS_SPATIAL.evidence());
  ok('and the evidence is still read', ev&&ev.samples.length===4, ev&&ev.samples.length);
  ok('the measurement is still the researcher\u2019s to choose',
    await page.evaluate(async()=>{await window.HELIOS_SPATIAL.setMeasurement('peptide_ifn_gamma');
      return window.HELIOS_SPATIAL.evidence().measurement==='peptide_ifn_gamma'}));
  await page.screenshot({path:SHOTS+'/08-no-webgl.png',fullPage:false});
  await context.close();
 }

 // --- 2. offline, with a marker that belongs to this case -------------------------------------------
 {
  const context=await browser.newContext();
  const page=await ready(context);
  await context.setOffline(true);
  const failedRequests=[];
  page.on('requestfailed',r=>failedRequests.push(r.url()));
  await openExample(page);
  const state=await page.evaluate(()=>window.HELIOS_SPATIAL.state());
  ok('the lesion opens with the network switched off', state!==null&&state.geometry.voxels===83110,
    state&&state.geometry.voxels);
  const shown=await page.textContent('#spatialLayer');
  ok('and it is this case, not a cached picture of another', /SYNTH-201/.test(shown)&&/SYNTH-S03/.test(shown));
  ok('nothing was even attempted over the network', failedRequests.length===0,
    failedRequests.slice(0,3).join(' '));
  await context.setOffline(false);
  await context.close();
 }

 // --- 3. a system asking for less motion -------------------------------------------------------------
 {
  const context=await browser.newContext({reducedMotion:'reduce'});
  const page=await ready(context);
  await openExample(page);
  const moving=await page.evaluate(()=>{
   const out=[];
   for(const el of document.querySelectorAll('#spatialLayer *')){
    const s=getComputedStyle(el);
    const dur=parseFloat(s.animationDuration)||0,tr=parseFloat(s.transitionDuration)||0;
    if((dur>0.01&&s.animationName!=='none')||tr>0.01)out.push(el.className+' '+s.animationName+' '+s.transitionDuration);
   }
   return out;
  });
  ok('nothing animates when the system asks for less motion', moving.length===0, moving.slice(0,3).join(' | '));
  // And the lesion does not drift on its own in any case: no spin, ever.
  const first=await page.evaluate(()=>window.HELIOS_SPATIAL.view());
  await page.waitForTimeout(1200);
  const later=await page.evaluate(()=>window.HELIOS_SPATIAL.view());
  ok('the lesion holds still until a researcher turns it',
    first.yaw===later.yaw&&first.pitch===later.pitch, JSON.stringify(later));
  await context.close();
 }

 // --- 4. a window that changes size --------------------------------------------------------------------
 {
  const context=await browser.newContext();
  const page=await ready(context,{viewport:{width:1440,height:960}});
  await openExample(page);
  const wide=await page.evaluate(()=>window.HELIOS_SPATIAL.painted());
  for(const size of [{width:980,height:820},{width:600,height:900},{width:390,height:844},
                     {width:1440,height:960}]){
   await page.setViewportSize(size);
   await page.waitForTimeout(450);
   const scroll=await page.evaluate(()=>document.documentElement.scrollWidth-document.documentElement.clientWidth);
   ok('no sideways scroll at '+size.width+' px', scroll<=1, scroll);
   const pins=await page.evaluate(()=>{
    const box=document.getElementById('sCanvas').getBoundingClientRect();
    return [...document.querySelectorAll('#spatialLayer .pin')].every(p=>{
     const r=p.getBoundingClientRect();
     return r.left>=box.left-20&&r.right<=box.right+20&&r.top>=box.top-20&&r.bottom<=box.bottom+20;
    });
   });
   ok('the markers stay over the lesion at '+size.width+' px', pins);
  }
  const back=await page.evaluate(()=>window.HELIOS_SPATIAL.painted());
  ok('the lesion is still drawn after four resizes', back&&back.lit>1000&&back.lit<back.total*0.9,
    back&&back.lit);
  await context.close();
 }

 // --- 5. a result the workspace is holding back never reaches the page ---------------------------------
 {
  const context=await browser.newContext();
  const page=await ready(context);
  const seen=[];
  await page.evaluate(()=>{
   // Every worker answer, captured before the view has had a chance to read it.
   window.__spatialTraffic=[];
   const call=window.HELIOS_HOST.call;
   window.HELIOS_HOST.call=async(...a)=>{const out=await call(...a);
    try{window.__spatialTraffic.push(JSON.stringify(out))}catch(e){}return out};
  });
  await openExample(page);
  await page.evaluate(()=>window.HELIOS_SPATIAL.setMode('replay'));
  await page.waitForFunction(()=>window.HELIOS_SPATIAL.replay()!==null,null,{timeout:30000});
  await page.evaluate(()=>window.HELIOS_SPATIAL.setMode('compare'));
  await page.waitForTimeout(400);
  const traffic=await page.evaluate(()=>window.__spatialTraffic.join('\n'));
  const dom=await page.evaluate(()=>document.getElementById('spatialLayer').innerHTML);
  const exported=await page.evaluate(()=>window.HELIOS_SPATIAL.exportText());
  const outcomeWords=/\b(responder|non_responder|nonresponder|survival|shrink|regression|tumou?r_response|efficacy|vaccinated|post_vaccination_outcome)\b/i;
  ok('no outcome word in any worker answer', !outcomeWords.test(traffic),
    (traffic.match(outcomeWords)||[''])[0]);
  ok('no outcome word in the page', !outcomeWords.test(dom), (dom.match(outcomeWords)||[''])[0]);
  ok('no outcome word in the export', !outcomeWords.test(exported));
  // A target with no record at this specimen must leave the specimen unresolved rather than let the
  // negatives around it settle the answer. For "Surface display" at SYNTH-S03 the draft holds C06 (no),
  // C02 (blank) and C08 (no): two negatives and one unknown is not a negative.
  const unresolved=await page.evaluate(async()=>{
   await window.HELIOS_SPATIAL.setMeasurement('displayed');
   const e=window.HELIOS_SPATIAL.evidence();
   const row=e.samples.find(s=>s.specimen==='SYNTH-S03');
   return {draft:row.draft.status,targets:e.draft,
    unresolved:(row.draft.unresolved||[]).map(c=>c.target+'='+c.state),
    positives:row.draft.positives};
  });
  ok('two negatives and one missing record do not add up to a negative',
    unresolved.draft!=='no'&&unresolved.draft!=='yes', JSON.stringify(unresolved));
  ok('and the target with no record is named, not hidden',
    unresolved.unresolved.join(' ')==='SYNTHETIC-C02=blank'&&unresolved.positives.length===0,
    JSON.stringify(unresolved.unresolved));
  // Clicking that specimen must say which row of which file reported nothing.
  const why=await page.evaluate(async()=>{
   await window.HELIOS_SPATIAL.pick('SYNTH-S03');
   await new Promise(r=>setTimeout(r,500));
   return document.getElementById('sSources').textContent;
  });
  ok('the source panel says which row reported nothing',
    /C02/.test(why)&&/evidence\.csv/.test(why)&&/does not report a result|Unreported/.test(why),
    why.slice(0,120));
  ok('the export states the measurement it is about',
    /displayed|Surface display|peptide_ifn_gamma|T-cell recognition|gene_expressed|Tumor RNA/.test(exported));
  await context.close();
 }

 await browser.close();
 console.log('\n'+passed+' checks passed, '+failed+' failed');
 process.exit(failed?1:0);
})().catch(e=>{console.error('HARNESS ERROR',e);process.exit(2)});
