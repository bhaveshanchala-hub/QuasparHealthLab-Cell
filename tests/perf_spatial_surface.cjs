// What the smooth display costs, measured in the built application and comparable across revisions.
//
//   python src/studio_bundle.py --serve 8951 --version check
//   NODE_PATH=<playwright> PORT=8951 node tests/perf_spatial_surface.cjs > report.json
//
// The same script runs against an older build (one without the smooth display): everything that build
// does not have is reported as null instead of failing, so two reports can be laid side by side.
// Every number is a measurement of this machine, this browser and the synthetic fixtures. Nothing here
// says how a clinical scan would behave.
const {chromium}=require('playwright');
const zlib=require('zlib'),fs=require('fs'),os=require('os'),path=require('path'),crypto=require('crypto');
const PORT=process.env.PORT||8951;
const BOOTS=Number(process.env.BOOTS||5),SWAPS=Number(process.env.SWAPS||40),PICKS=Number(process.env.PICKS||24);
const ROTATE_MS=Number(process.env.ROTATE_MS||4000);
const LARGE=process.env.LARGE!=='0';
const out={port:PORT,machine:null,renderer:null,runs:{}};
const stat=xs=>{
 if(!xs.length)return null;
 const s=[...xs].sort((a,b)=>a-b),at=p=>s[Math.min(s.length-1,Math.max(0,Math.ceil(p/100*s.length)-1))];
 return {n:s.length,min:+s[0].toFixed(2),p50:+at(50).toFixed(2),p95:+at(95).toFixed(2),max:+s[s.length-1].toFixed(2)};
};

// ---- a synthetic lattice big enough to exceed a display budget ----------------------------------------
// Small separate cubes inside a ball: almost every voxel face is open, which is the worst case for a
// surface and nothing like tissue. It is declared synthetic and carries one invented site.
function lattice(dir,n,pitch,name){
 const data=Buffer.alloc(n*n*n),c=(n-1)/2,r=n/2-4;let voxels=0,at=null;
 for(let k=2;k<n-2;k+=pitch)for(let j=2;j<n-2;j+=pitch)for(let i=2;i<n-2;i+=pitch){
  if(Math.hypot(i-c,j-c,k-c)>r)continue;
  for(let a=0;a<2;a++)for(let b=0;b<2;b++)for(let d=0;d<2;d++){data[(i+a)+n*((j+b)+n*(k+d))]=1;voxels++}
  if(!at&&Math.hypot(i-c,j-c,k-c)<pitch)at=[i,j,k];
 }
 const s=0.5,h=Buffer.alloc(352);
 h.writeInt32LE(348,0);h.writeInt16LE(3,40);h.writeInt16LE(n,42);h.writeInt16LE(n,44);h.writeInt16LE(n,46);
 h.writeInt16LE(1,48);h.writeInt16LE(1,50);h.writeInt16LE(1,52);h.writeInt16LE(1,54);
 h.writeInt16LE(2,70);h.writeInt16LE(8,72);
 h.writeFloatLE(1,76);h.writeFloatLE(s,80);h.writeFloatLE(s,84);h.writeFloatLE(s,88);
 h.writeFloatLE(352,108);h.writeFloatLE(1,112);h.writeUInt8(2,123);
 h.writeInt16LE(0,252);h.writeInt16LE(2,254);
 const o=-s*c;[[s,0,0,o],[0,s,0,o],[0,0,s,o]].forEach((row,r2)=>row.forEach((v,c2)=>h.writeFloatLE(v,280+16*r2+4*c2)));
 h.write('n+1\0',344,'latin1');
 const mask=zlib.gzipSync(Buffer.concat([h,data]),{level:1});
 const sha=b=>crypto.createHash('sha256').update(b).digest('hex');
 const pos=at.map(v=>(o+s*v).toFixed(3));
 const sites='patient,specimen,lesion,time_point,frame,coordinate_system,unit,x,y,z,mask_sha256,location_kind\n'
  +`SYNTH-900,SYNTH-Q01,L01,T1,SYNTH-F90,RAS,mm,${pos.join(',')},${sha(mask)},synthetic_landmark\n`;
 const evidence='candidate_id,patient,specimen,gene_expressed,displayed,peptide_ifn_gamma\n'
  +['SYNTHETIC-Z01','SYNTHETIC-Z02','SYNTHETIC-Z03'].map(t=>`${t},SYNTH-900,SYNTH-Q01,yes,no,`).join('\n')+'\n';
 const declared={origin:'synthetic',case:'SYNTH-900',lesion:'L01',time_point:'T1',frame:'SYNTH-F90',
  files_sha256:{[name+'-mask.nii.gz']:sha(mask),[name+'-sites.csv']:sha(sites),[name+'-evidence.csv']:sha(evidence)}};
 const files={[name+'-mask.nii.gz']:mask,[name+'-sites.csv']:sites,[name+'-evidence.csv']:evidence,[name+'-case.json']:JSON.stringify(declared)};
 for(const [f,body] of Object.entries(files))fs.writeFileSync(path.join(dir,f),body);
 return {paths:Object.keys(files).map(f=>path.join(dir,f)),voxels,grid:[n,n,n]};
}

(async()=>{
 out.machine={cpus:os.cpus().length,model:(os.cpus()[0]||{}).model,memory_GB:+(os.totalmem()/2**30).toFixed(1),platform:os.platform()};
 const browser=await chromium.launch({args:['--no-sandbox','--use-gl=swiftshader','--enable-unsafe-swiftshader','--enable-precise-memory-info']});
 const base='http://127.0.0.1:'+PORT;
 const ready=page=>page.waitForFunction(()=>window.HELIOS_HOST&&window.HELIOS_HOST.engineReady===true&&window.HELIOS_SPATIAL,null,{timeout:240000});

 // ---- ordinary startup: time, and every byte the page asked for before a review is opened ----------
 const boots=[];let bytes=null;
 for(let i=0;i<BOOTS;i++){
  const context=await browser.newContext({viewport:{width:1440,height:960}});
  const page=await context.newPage(),sizes={};
  page.on('response',async r=>{try{const u=new URL(r.url());if(u.port===String(PORT))sizes[u.pathname]=(await r.body()).length}catch(e){}});
  const t0=Date.now();
  await page.goto(base+'/',{waitUntil:'domcontentloaded'});await ready(page);
  boots.push(Date.now()-t0);
  await page.waitForTimeout(400);
  if(!bytes)bytes=sizes;
  await context.close();
 }
 out.runs.studio_startup_ms=stat(boots);
 const total=Object.values(bytes).reduce((a,b)=>a+b,0);
 out.runs.startup_bytes={total,files:Object.keys(bytes).length,
  spatial_js:bytes['/workspace/spatial.js']||null,spatial_css:bytes['/workspace/spatial.css']||null,
  engine_zip:bytes['/workspace/engine.zip']||null,example_zip:bytes['/workspace/example.zip']||null,
  without_runtime:Object.entries(bytes).filter(([k])=>!/pyodide|\.whl|\.wasm|python_stdlib/.test(k)).reduce((a,[,b])=>a+b,0)};

 const context=await browser.newContext({viewport:{width:1440,height:960}});
 const page=await context.newPage();
 const errors=[];page.on('pageerror',e=>errors.push(String(e.message)));
 await page.goto(base+'/',{waitUntil:'domcontentloaded'});await ready(page);
 out.renderer=await page.evaluate(()=>{
  const gl=document.createElement('canvas').getContext('webgl2')||document.createElement('canvas').getContext('webgl');
  if(!gl)return {webgl:false};
  const ext=gl.getExtension('WEBGL_debug_renderer_info');
  const name=ext?gl.getParameter(ext.UNMASKED_RENDERER_WEBGL):gl.getParameter(gl.RENDERER);
  return {webgl:true,name,software:/swiftshader|llvmpipe|software/i.test(name),cores:navigator.hardwareConcurrency};
 });

 // ---- opening the example: first slice, first surface, smooth display; and how long the page stalled --
 const watch=()=>page.evaluate(()=>{
  window.__long=[];window.__gaps=[];window.__stop=false;
  try{window.__obs=new PerformanceObserver(l=>{for(const e of l.getEntries())window.__long.push(e.duration)});window.__obs.observe({entryTypes:['longtask']})}catch(e){}
  let last=performance.now();const tick=t=>{window.__gaps.push(t-last);last=t;if(!window.__stop)requestAnimationFrame(tick)};requestAnimationFrame(tick);
 });
 const stalls=()=>page.evaluate(()=>{window.__stop=true;if(window.__obs)window.__obs.disconnect();
  const long=window.__long,g=window.__gaps.slice(2);
  return {long_tasks:long.length,longest_task_ms:long.length?+Math.max(...long).toFixed(1):0,long_task_total_ms:+long.reduce((a,b)=>a+b,0).toFixed(1),
   longest_frame_gap_ms:g.length?+Math.max(...g).toFixed(1):null,frames:g.length}});
 const opens=[],slice=[],surface=[],smooth=[],stall=[];
 for(let i=0;i<5;i++){
  if(i){await page.reload({waitUntil:'domcontentloaded'});await ready(page)}
  await page.click('[data-act="spatialOpen"]');await page.waitForSelector('#sExample',{timeout:30000});
  await watch();
  const marks=await page.evaluate(async()=>{
   const S=window.HELIOS_SPATIAL,t0=performance.now();
   document.getElementById('sExample').click();
   const wait=async(test,limit)=>{while(!test()){if(performance.now()-t0>limit)return null;await new Promise(r=>setTimeout(r,4))}return performance.now()-t0};
   const opened=await wait(()=>S.state()!==null,120000);
   const slice=await wait(()=>Object.keys(S.slices()).length>0&&[...document.querySelectorAll('.sFrame canvas')].some(c=>c.width>8),120000);
   const surface=await wait(()=>{const m=S.mesh();if(!m)return false;const p=S.painted();return p&&p.lit>1000},120000);
   const has=S.mesh()&&'displayMode' in S.mesh();
   const smooth=has?await wait(()=>S.mesh().displayMode==='smooth',20000):null;
   return {opened,slice,surface,smooth};
  });
  await page.waitForTimeout(300);
  stall.push(await stalls());
  opens.push(marks.opened);slice.push(marks.slice);surface.push(marks.surface);if(marks.smooth!=null)smooth.push(marks.smooth);
 }
 out.runs.open_review_ms=stat(opens);
 out.runs.time_to_first_slice_ms=stat(slice);
 out.runs.time_to_usable_3d_ms=stat(surface);
 out.runs.time_to_smooth_display_ms=stat(smooth);
 out.runs.main_thread_during_open={longest_task_ms:stat(stall.map(s=>s.longest_task_ms)),long_task_total_ms:stat(stall.map(s=>s.long_task_total_ms)),
  longest_frame_gap_ms:stat(stall.map(s=>s.longest_frame_gap_ms)),note:'a long task is the browser\'s own report of main-thread work over 50 ms'};
 out.runs.mesh=await page.evaluate(()=>{const m=window.HELIOS_SPATIAL.mesh();return {triangles:m.triangles,exact:m.exact,displayMode:m.displayMode??null,maxShiftMM:m.maxShiftMM??null,ms:m.ms??null}});

 // ---- selecting a site: click to readout, three planes and source on screen ---------------------------
 out.runs.marker_response_ms=stat(await page.evaluate(async n=>{
  const S=window.HELIOS_SPATIAL,ids=S.state().samples.map(s=>s.specimen),times=[];
  for(let i=0;i<n;i++){
   const id=ids[i%ids.length],site=S.state().samples.find(s=>s.specimen===id),t0=performance.now();
   const pin=document.querySelector(`#sPins .pin[data-specimen="${id}"]`)||document.querySelector(`button.specimen[data-specimen="${id}"]`);
   pin.click();
   while(true){
    const sl=S.slices(),h=document.querySelector('#sSources h3');
    const planes=[0,1,2].every(a=>sl[a]&&site.voxel.includes(sl[a].index));
    if(planes&&h&&h.textContent===id)break;
    if(performance.now()-t0>20000)break;
    await new Promise(r=>setTimeout(r,2));
   }
   await new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(r)));
   times.push(performance.now()-t0);
   pin.click();await new Promise(r=>setTimeout(r,60));
  }
  return times;
 },PICKS));

 // ---- edit to paint -----------------------------------------------------------------------------------
 await page.evaluate(()=>window.HELIOS_SPATIAL.setMeasurement('peptide_ifn_gamma'));await page.waitForTimeout(300);
 out.runs.edit_to_paint_ms=stat(await page.evaluate(async n=>{
  const S=window.HELIOS_SPATIAL,times=[],pair=['SYNTHETIC-C19','SYNTHETIC-C08'];
  for(let i=0;i<n;i++){const [a,b]=i%2?[pair[1],pair[0]]:pair,t0=performance.now();await S.swap(a,b);
   await new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(r)));times.push(performance.now()-t0)}
  return times;
 },SWAPS));

 // ---- camera: frame intervals while the researcher drags ----------------------------------------------
 const drag=()=>page.evaluate(async ms=>{
  const canvas=document.getElementById('sCanvas'),box=canvas.getBoundingClientRect(),gaps=[];
  let stop=false,last=performance.now();
  const tick=t=>{gaps.push(t-last);last=t;if(!stop)requestAnimationFrame(tick)};requestAnimationFrame(tick);
  const t0=performance.now();let x=box.left+box.width/2,y=box.top+box.height/2;
  canvas.dispatchEvent(new PointerEvent('pointerdown',{bubbles:true,clientX:x,clientY:y,pointerId:1}));
  while(performance.now()-t0<ms){x+=3;if(x>box.right-10)x=box.left+10;
   canvas.dispatchEvent(new PointerEvent('pointermove',{bubbles:true,clientX:x,clientY:y,pointerId:1}));await new Promise(r=>setTimeout(r,8))}
  canvas.dispatchEvent(new PointerEvent('pointerup',{bubbles:true,clientX:x,clientY:y,pointerId:1}));stop=true;
  const g=gaps.slice(2).sort((a,b)=>a-b),sec=(performance.now()-t0)/1000;
  return {fps:+(g.length/sec).toFixed(1),frame_ms_p50:+g[Math.floor(g.length*0.5)].toFixed(1),frame_ms_p95:+g[Math.floor(g.length*0.95)].toFixed(1),frame_ms_max:+g[g.length-1].toFixed(1)};
 },ROTATE_MS);
 const modes=await page.evaluate(()=>!!document.getElementById('sSmooth'));
 if(modes){
  await page.click('#sSmooth');await page.waitForTimeout(300);out.runs.camera_smooth=await drag();
  await page.click('#sOriginal');await page.waitForTimeout(300);out.runs.camera_voxel_faces=await drag();
  await page.click('#sSmooth');
 }else{out.runs.camera_smooth=null;out.runs.camera_voxel_faces=await drag()}

 // ---- memory the page can see --------------------------------------------------------------------------
 const heap=()=>page.evaluate(()=>performance.memory?+(performance.memory.usedJSHeapSize/2**20).toFixed(1):null);
 const cdp=await context.newCDPSession(page);
 const dom=async()=>{const m=(await cdp.send('Performance.getMetrics')).metrics;const g=n=>(m.find(x=>x.name===n)||{}).value;
  return {js_heap_used_MB:+(g('JSHeapUsedSize')/2**20).toFixed(1),js_heap_total_MB:+(g('JSHeapTotalSize')/2**20).toFixed(1)}};
 await cdp.send('Performance.enable');
 out.runs.memory_review_open=Object.assign({page_heap_MB:await heap()},await dom(),
  {note:'the page only; the engine and the voxels live in a worker whose memory the page cannot read'});
 await page.keyboard.press('Escape');await page.waitForTimeout(800);
 await cdp.send('HeapProfiler.collectGarbage').catch(()=>{});
 out.runs.memory_after_close=Object.assign({page_heap_MB:await heap()},await dom(),
  {reviews_open:await page.evaluate(async()=>(await window.HELIOS_HOST.call('/api/spatial')).open.length)});

 // ---- a surface over the display budget, and one the engine has to reduce ------------------------------
 if(LARGE){
  const dir=fs.mkdtempSync(path.join(os.tmpdir(),'helios-large-'));
  for(const [name,n,pitch] of [['large',120,4],['reduced',200,3]]){
   const made=lattice(dir,n,pitch,name),row={grid:made.grid,voxels:made.voxels};
   try{
    await page.reload({waitUntil:'domcontentloaded'});await ready(page);
    await page.click('[data-act="spatialOpen"]');await page.waitForSelector('#sPick',{timeout:30000});
    const [dialog]=await Promise.all([page.waitForEvent('filechooser'),page.click('#sPick')]);
    await dialog.setFiles(made.paths);
    await page.waitForSelector('#sOpen',{timeout:120000});
    await page.evaluate(()=>{for(const [k,v] of Object.entries({case:'SYNTH-900',lesion:'L01',time_point:'T1',frame:'SYNTH-F90'})){const f=document.getElementById('sD_'+k);if(f&&!f.value)f.value=v}});
    await watch();
    const t0=Date.now();
    await page.click('#sOpen');
    const done=await page.waitForFunction(()=>{const S=window.HELIOS_SPATIAL,e=document.getElementById('sError');
      if(e&&!e.hidden&&e.textContent)return 'refused: '+e.textContent;
      const m=S.mesh();if(!m||!S.state())return false;
      if('displayMode' in m&&m.displayMode==null)return false;
      const p=S.painted();return p&&p.lit>1000?'drawn':false},null,{timeout:420000}).then(h=>h.jsonValue());
    row.open_to_drawn_ms=Date.now()-t0;row.result=done;
    await page.waitForTimeout(1500);
    Object.assign(row,await stalls());
    if(done==='drawn'){
     Object.assign(row,await page.evaluate(()=>{const S=window.HELIOS_SPATIAL,m=S.mesh(),s=S.state();return {
       triangles:m.triangles,exact:m.exact,displayMode:m.displayMode??null,maxShiftMM:m.maxShiftMM??null,
       engine_voxels:s.geometry.voxels,engine_mL:s.geometry.mL,
       title:document.getElementById('sViewTitle')?.textContent??null,note:document.getElementById('sMeshNote')?.textContent??null,
       smooth_button_disabled:document.getElementById('sSmooth')?document.getElementById('sSmooth').disabled:null,
       faces_button:document.getElementById('sOriginal')?.textContent??null,pins:document.querySelectorAll('#sPins .pin').length}}));
     row.measured_voxels_match=row.engine_voxels===made.voxels;
     row.camera=await drag();
     row.page_heap_MB=await heap();
    }
   }catch(e){row.result='harness: '+String(e.message).split('\n')[0]}
   out.runs['surface_'+name]=row;
  }
 }
 out.page_errors=errors;
 await browser.close();
 process.stdout.write(JSON.stringify(out,null,1)+'\n');
})().catch(e=>{console.error('HARNESS ERROR',e);process.exit(2)});
