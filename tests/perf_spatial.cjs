// What the spatial review actually costs, measured in the packaged build rather than estimated.
//
//   python src/studio_bundle.py --serve 8951 --version check
//   NODE_PATH=<playwright> node tests/perf_spatial.cjs > report.json
//
// Every number here is a measurement of this machine running this build on the small synthetic fixture.
// A 112x96x72 phantom is not a clinical scan: the reader, the surface and the slices all scale with
// voxel count, and nothing here says how long a real volume would take. The engine-side scaling run in
// tests/perf_spatial.py is the companion measurement for that, and it is still synthetic.
const {chromium}=require('playwright');
const PORT=process.env.PORT||8951;
const BOOTS=Number(process.env.BOOTS||5);
const SWAPS=Number(process.env.SWAPS||25);
const ROTATE_MS=Number(process.env.ROTATE_MS||3000);
const out={machine:null,build:null,runs:{}};

const stat=xs=>{
 const s=[...xs].sort((a,b)=>a-b);
 const at=p=>s[Math.min(s.length-1,Math.max(0,Math.ceil(p/100*s.length)-1))];
 return {n:s.length,min:+s[0].toFixed(2),p50:+at(50).toFixed(2),p95:+at(95).toFixed(2),
  max:+s[s.length-1].toFixed(2),mean:+(s.reduce((a,b)=>a+b,0)/s.length).toFixed(2)};
};

async function boot(browser,withSpatial){
 const page=await browser.newPage({viewport:{width:1440,height:960}});
 const t0=Date.now();
 await page.goto('http://127.0.0.1:'+PORT+'/',{waitUntil:'domcontentloaded'});
 await page.waitForFunction(()=>window.HELIOS_HOST&&window.HELIOS_HOST.engineReady===true,null,{timeout:240000});
 const ready=Date.now()-t0;
 if(!withSpatial){await page.close();return {ready}}
 return {ready,page};
}

(async()=>{
 const os=require('os');
 out.machine={cpus:os.cpus().length,model:(os.cpus()[0]||{}).model,
  memory_GB:+(os.totalmem()/2**30).toFixed(1),platform:os.platform(),release:os.release(),
  renderer:'software (SwiftShader); no graphics card in this container'};
 const browser=await chromium.launch({args:['--no-sandbox','--use-gl=swiftshader','--enable-unsafe-swiftshader',
  '--js-flags=--expose-gc']});

 // ---- how long the ordinary workspace takes to come up, with the spatial build in place -----------
 const boots=[];
 for(let i=0;i<BOOTS;i++){const r=await boot(browser,false);boots.push(r.ready)}
 out.runs.studio_startup_ms=stat(boots);

 const {page}=await boot(browser,true);
 out.build=await page.evaluate(async()=>{
  const m=await (await fetch('/workspace/manifest.json').catch(()=>null)||{json:()=>null}).json?.()||null;
  return m?{version:m.version,files:Object.keys(m.files).length}:{version:'not readable after the lock'};
 }).catch(()=>({version:'not readable after the lock'}));

 // ---- opening the example: first slice, first usable surface ---------------------------------------
 const opens=[],firstSlice=[],firstSurface=[];
 for(let i=0;i<3;i++){
  if(i)await page.reload({waitUntil:'domcontentloaded'});
  await page.waitForFunction(()=>window.HELIOS_HOST&&window.HELIOS_HOST.engineReady===true,null,{timeout:240000});
  await page.click('[data-act="spatialOpen"]');
  await page.waitForSelector('#sExample',{timeout:30000});
  const marks=await page.evaluate(async()=>{
   const t0=performance.now();
   document.getElementById('sExample').click();
   const wait=async test=>{while(!test())await new Promise(r=>setTimeout(r,8));return performance.now()-t0};
   const opened=await wait(()=>window.HELIOS_SPATIAL.state()!==null);
   const slice=await wait(()=>{const s=window.HELIOS_SPATIAL.slices();
    if(!Object.keys(s).length)return false;
    return [...document.querySelectorAll('.sFrame canvas')].some(c=>c.width>8)});
   const surface=await wait(()=>{const m=window.HELIOS_SPATIAL.mesh();
    if(!m)return false;const p=window.HELIOS_SPATIAL.painted();return p&&p.lit>1000});
   return {opened,slice,surface};
  });
  opens.push(marks.opened);firstSlice.push(marks.slice);firstSurface.push(marks.surface);
 }
 out.runs.open_review_ms=stat(opens);
 out.runs.time_to_first_slice_ms=stat(firstSlice);
 out.runs.time_to_first_usable_surface_ms=stat(firstSurface);
 out.runs.mesh=await page.evaluate(()=>window.HELIOS_SPATIAL.mesh());
 out.runs.geometry=await page.evaluate(()=>window.HELIOS_SPATIAL.state().geometry);

 // ---- edit to paint: swap one target and wait until the screen shows the answer ---------------------
 await page.evaluate(()=>window.HELIOS_SPATIAL.setMeasurement('peptide_ifn_gamma'));
 await page.waitForTimeout(300);
 const swaps=await page.evaluate(async n=>{
  const S=window.HELIOS_SPATIAL,times=[];
  const pair=['SYNTHETIC-C19','SYNTHETIC-C08'];
  for(let i=0;i<n;i++){
   const [a,b]=i%2?[pair[1],pair[0]]:pair;
   const t0=performance.now();
   await S.swap(a,b);
   // the screen, not just the answer: wait for the browser to have laid out and painted the panel
   await new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(r)));
   times.push(performance.now()-t0);
  }
  return times;
 },SWAPS);
 out.runs.edit_to_paint_ms=stat(swaps);
 out.runs.edit_to_paint_target='under 100 ms at p95 on this fixture';
 out.runs.edit_to_paint_meets_target=stat(swaps).p95<100;

 // ---- frame rate while rotating ---------------------------------------------------------------------
 out.runs.rotation=await page.evaluate(async ms=>{
  const canvas=document.getElementById('sCanvas');
  const box=canvas.getBoundingClientRect();
  let frames=0,stop=false;
  const count=()=>{frames++;if(!stop)requestAnimationFrame(count)};
  requestAnimationFrame(count);
  const t0=performance.now();
  let x=box.left+box.width/2,y=box.top+box.height/2;
  canvas.dispatchEvent(new PointerEvent('pointerdown',{bubbles:true,clientX:x,clientY:y,pointerId:1}));
  while(performance.now()-t0<ms){
   x+=3;if(x>box.right-10)x=box.left+10;
   canvas.dispatchEvent(new PointerEvent('pointermove',{bubbles:true,clientX:x,clientY:y,pointerId:1}));
   await new Promise(r=>setTimeout(r,8));
  }
  canvas.dispatchEvent(new PointerEvent('pointerup',{bubbles:true,clientX:x,clientY:y,pointerId:1}));
  stop=true;
  const seconds=(performance.now()-t0)/1000;
  return {seconds:+seconds.toFixed(2),frames,fps:+(frames/seconds).toFixed(1)};
 },ROTATE_MS);

 // ---- does it stop when nobody is looking ------------------------------------------------------------
 out.runs.idle=await page.evaluate(async()=>{
  let frames=0,stop=false;
  const count=()=>{frames++;if(!stop)requestAnimationFrame(count)};
  requestAnimationFrame(count);
  await new Promise(r=>setTimeout(r,1500));
  stop=true;
  return {frames_in_1500ms_untouched:frames,
   note:'the page keeps its own rAF loop for this count; the viewer draws only on demand'};
 });

 // ---- memory ------------------------------------------------------------------------------------------
 out.runs.memory=await page.evaluate(()=>{
  const m=performance.memory;
  return m?{js_heap_used_MB:+(m.usedJSHeapSize/2**20).toFixed(1),
   js_heap_total_MB:+(m.totalJSHeapSize/2**20).toFixed(1),
   note:'the page only. The engine, the runtime and the voxels live in the worker, whose WebAssembly '
        +'heap is not visible from here; the engine-side measurement covers those.'}
   :{note:'performance.memory is not available in this browser'};
 });

 // ---- and when the review is closed -------------------------------------------------------------------
 await page.evaluate(()=>window.HELIOS_SPATIAL.close());
 await page.waitForTimeout(800);
 out.runs.after_close=await page.evaluate(async()=>{
  const open=(await window.HELIOS_HOST.call('/api/spatial')).open;
  const m=performance.memory;
  return {reviews_open:open.length,
   js_heap_used_MB:m?+(m.usedJSHeapSize/2**20).toFixed(1):null};
 });

 await browser.close();
 process.stdout.write(JSON.stringify(out,null,1)+'\n');
})().catch(e=>{console.error('HARNESS ERROR',e);process.exit(2)});
