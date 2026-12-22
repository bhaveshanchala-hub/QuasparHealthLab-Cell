// A researcher's own files, opened through the ordinary file picker in the packaged build.
//   python src/studio_bundle.py --serve 8951 --version check
//   NODE_PATH=<playwright> PYTHON=<python with numpy> node tests/browser_spatial_own_files.cjs
//
// The case is SYNTH-417, written by tests/make_spatial_acceptance_case.py without any Helios code, and
// it is unlike the shipped example in every way that matters to a viewer: a mirrored sagittal grid,
// unequal voxels, LPS positions, a bridge one voxel across, a detached satellite and single-voxel specks.
// What the application then says and draws is compared with a reference in physical millimetres that
// the same script worked out on its own. The geometry in this file is written here from that
// reference; it is not read back from the application.
const {chromium}=require('playwright');
const fs=require('fs'),os=require('os'),path=require('path'),crypto=require('crypto');
const {execFileSync}=require('child_process');
const PORT=process.env.PORT||8951,PY=process.env.PYTHON||'python';
const SHOTS=process.env.SHOTS||path.join(os.tmpdir(),'helios-own-files-shots');
const ROOT=path.resolve(__dirname,'..');
let pass=0,fail=0;
const ok=(name,cond,extra='')=>{if(cond){pass++;console.log('  pass  '+name+(extra?'  '+extra:''))}
 else{fail++;console.log('  FAIL  '+name+(extra?'  '+extra:''))}};
const near=(a,b,t)=>Math.abs(a-b)<=t;

// ---- the case and its reference -------------------------------------------------------------------
const DIR=fs.mkdtempSync(path.join(os.tmpdir(),'helios-own-files-'));
execFileSync(PY,['-I',path.join(ROOT,'tests','make_spatial_acceptance_case.py'),DIR],{encoding:'utf8'});
const WANT=JSON.parse(fs.readFileSync(path.join(DIR,'reference','expected.json'),'utf8'));
const NAMES=['ACC-image.nii.gz','ACC-mask.nii.gz','ACC-sites.csv','ACC-evidence.csv','ACC-case.json'];
const ALL=NAMES.map(n=>path.join(DIR,'files',n));
const SITES=fs.readFileSync(path.join(DIR,'files','ACC-sites.csv'),'utf8');
const CASE=JSON.parse(fs.readFileSync(path.join(DIR,'files','ACC-case.json'),'utf8'));
const EVIDENCE=fs.readFileSync(path.join(DIR,'files','ACC-evidence.csv'),'utf8');
const A=WANT.affine;
const ras=(i,j,k)=>[0,1,2].map(r=>A[r][0]*i+A[r][1]*j+A[r][2]*k+A[r][3]);
const VOXELS=[];for(const [j,k,a,b] of WANT.voxel_runs)for(let i=a;i<=b;i++)VOXELS.push([i,j,k]);
const SOLID=new Set(VOXELS.map(v=>v.join(',')));
const CENTRES=VOXELS.map(v=>ras(...v));
// Voxels with solid all round them: still inside after any display shift smaller than a voxel.
const DEEP=VOXELS.filter(([i,j,k])=>{for(let a=-1;a<=1;a++)for(let b=-1;b<=1;b++)for(let c=-1;c<=1;c++)
 if(!SOLID.has([i+a,j+b,k+c].join(',')))return false;return true}).map(v=>ras(...v));
const BOX=WANT.bounds_ras_mm,MID=[0,1,2].map(c=>(BOX[0][c]+BOX[1][c])/2);

// A variant of the case with one file edited and the description's checksum restated to match, the way
// a researcher who corrected a table would have to.
let variants=0;
function variant(edit){
 const dir=path.join(DIR,'variant-'+(++variants));fs.mkdirSync(dir);
 const made={sites:SITES,evidence:EVIDENCE,declared:JSON.parse(JSON.stringify(CASE)),omit:[]};
 edit(made);
 const sha=t=>crypto.createHash('sha256').update(t).digest('hex');
 made.declared.files_sha256['ACC-sites.csv']=sha(made.sites);
 made.declared.files_sha256['ACC-evidence.csv']=sha(made.evidence);
 fs.writeFileSync(path.join(dir,'ACC-sites.csv'),made.sites);
 fs.writeFileSync(path.join(dir,'ACC-evidence.csv'),made.evidence);
 fs.writeFileSync(path.join(dir,'ACC-case.json'),JSON.stringify(made.declared,null,2));
 return ['ACC-image.nii.gz','ACC-mask.nii.gz'].map(n=>path.join(DIR,'files',n))
  .concat(['ACC-sites.csv','ACC-evidence.csv','ACC-case.json'].filter(n=>!made.omit.includes(n)).map(n=>path.join(dir,n)));
}
function row(text,specimen,change){
 const lines=text.trimEnd().split('\n'),head=lines[0].split(',');
 return lines.map((line,n)=>{
  if(!n)return line;
  const cell=line.split(',');
  if(cell[head.indexOf('specimen')]!==specimen)return line;
  for(const [k,v] of Object.entries(change))cell[head.indexOf(k)]=v;
  return cell.join(',');
 }).join('\n')+'\n';
}
function without(text,column){
 const lines=text.trimEnd().split('\n'),at=lines[0].split(',').indexOf(column);
 return lines.map(l=>l.split(',').filter((_,i)=>i!==at).join(',')).join('\n')+'\n';
}

(async()=>{
 fs.mkdirSync(SHOTS,{recursive:true});
 const browser=await chromium.launch({args:['--no-sandbox','--use-gl=swiftshader','--enable-unsafe-swiftshader']});
 const problems=[];
 const S=()=>window.HELIOS_SPATIAL;

 async function start(viewport,phone){
  const context=await browser.newContext(phone?{viewport,deviceScaleFactor:2,isMobile:true,hasTouch:true}
   :{viewport,deviceScaleFactor:1});
  const page=await context.newPage();
  page.on('console',m=>{if(m.type()==='error')problems.push(m.text())});
  page.on('pageerror',e=>problems.push('pageerror: '+e.message));
  page.external=[];
  page.on('request',r=>{if(!r.url().startsWith('http://127.0.0.1:'+PORT)&&!/^(blob|data):/.test(r.url()))page.external.push(r.url())});
  await page.goto('http://127.0.0.1:'+PORT+'/',{waitUntil:'domcontentloaded'});
  await page.waitForFunction(()=>window.HELIOS_HOST&&window.HELIOS_HOST.engineReady===true&&window.HELIOS_SPATIAL,null,{timeout:240000});
  return page;
 }
 async function chooserOpen(page){
  if(await page.evaluate(()=>document.getElementById('spatialLayer').hidden)){
   if(!(await page.isVisible('[data-act="spatialOpen"]')))await page.evaluate(()=>document.body.classList.add('navOpen'));
   await page.click('[data-act="spatialOpen"]');
  }
  await page.waitForSelector('#sPick',{timeout:20000});
 }
 // The ordinary picker: click the button, answer the operating system's dialog with these files.
 async function choose(page,files){
  await chooserOpen(page);
  // Anything left from an earlier look is marked, so that only the form built for these files is used.
  await page.evaluate(()=>document.getElementById('sOpen')?.setAttribute('data-earlier','1'));
  const [dialog]=await Promise.all([page.waitForEvent('filechooser'),page.click('#sPick')]);
  await dialog.setFiles(files);
  await page.waitForSelector('#sOpen:not([data-earlier])',{timeout:60000});
 }
 async function opened(page){
  await page.waitForFunction(()=>window.HELIOS_SPATIAL.state()!==null&&window.HELIOS_SPATIAL.mesh()!==null
   &&window.HELIOS_SPATIAL.evidence()!==null&&Object.keys(window.HELIOS_SPATIAL.slices()).length===3,null,{timeout:180000});
 }
 async function refused(page,files,before){
  await choose(page,files);
  if(before)await before();
  await page.click('#sOpen');
  await page.waitForFunction(()=>{const e=document.getElementById('sError');return e&&!e.hidden&&e.textContent.length>0},null,{timeout:60000});
  const said=await page.textContent('#sError');
  const nothing=await page.evaluate(()=>window.HELIOS_SPATIAL.state()===null&&!document.querySelector('#sPins .pin')&&!document.getElementById('sCanvas'));
  return {said,nothing};
 }
 const close=async page=>{await page.keyboard.press('Escape');
  await page.waitForFunction(()=>document.getElementById('spatialLayer').hidden&&window.HELIOS_SPATIAL.state()===null)};
 const settle=page=>page.evaluate(()=>new Promise(r=>requestAnimationFrame(()=>requestAnimationFrame(()=>setTimeout(r,220)))));

 // What is on the screen, measured from the screen.
 const seen=page=>page.evaluate(()=>{
  const box=document.getElementById('sCanvas').getBoundingClientRect();
  const bar=document.querySelector('#sScale i').getBoundingClientRect();
  const label=document.querySelector('#sScale span').textContent;
  const pins={};
  for(const p of document.querySelectorAll('#sPins .pin')){const r=p.getBoundingClientRect();
   pins[p.dataset.specimen]=[(r.left+r.right)/2-box.left,(r.top+r.bottom)/2-box.top]}
  return {box:{w:box.width,h:box.height},pxPerMM:bar.width/parseFloat(label),label,pins,view:window.HELIOS_SPATIAL.view()};
 });
 // Where a point in patient millimetres should be on the canvas: the lesion's box centred, one scale
 // in both directions, right to the right and anterior up at rest, turned by yaw about the screen's
 // vertical and then pitch about its horizontal. The scale is the one the on-screen ruler states.
 function place(now,p){
  const {yaw,pitch}=now.view,cy=Math.cos(yaw),sy=Math.sin(yaw),cp=Math.cos(pitch),sp=Math.sin(pitch);
  const X=p[0]-MID[0],Y=p[1]-MID[1],Z=p[2]-MID[2];
  return [now.box.w/2+(cy*X+sy*Z)*now.pxPerMM,now.box.h/2-(sp*sy*X+cp*Y-sp*cy*Z)*now.pxPerMM];
 }
 const frac=(now,xy)=>[xy[0]/now.box.w,xy[1]/now.box.h];
 function pinsAgree(now,tolerance){
  let worst=0;
  for(const site of WANT.sites.filter(s=>s.placement==='inside_mask')){
   const want=place(now,site.ras_mm),got=now.pins[site.specimen];
   if(!got)return {worst:Infinity,missing:site.specimen};
   worst=Math.max(worst,Math.hypot(want[0]-got[0],want[1]-got[1]));
  }
  return {worst,ok:worst<=tolerance};
 }
 // The picture against the reference voxels: lit where the lesion is, dark where it is not.
 async function silhouette(page,now,inside,count){
  let seed=417;const random=()=>(seed=(seed*1664525+1013904223)>>>0)/4294967296;
  const lit=[];for(let n=0;n<count;n++)lit.push(place(now,inside[Math.floor(random()*inside.length)]));
  const all=CENTRES.map(c=>place(now,c)),clear=2.4*now.pxPerMM,dark=[];
  for(let tries=0;dark.length<count&&tries<20000;tries++){
   const p=[random()*now.box.w,random()*now.box.h];
   if(all.every(q=>Math.abs(q[0]-p[0])>clear||Math.abs(q[1]-p[1])>clear||Math.hypot(q[0]-p[0],q[1]-p[1])>clear))dark.push(p);
  }
  const answers=await page.evaluate(points=>window.HELIOS_SPATIAL.litAt(points),lit.concat(dark).map(p=>frac(now,p)));
  return {lit:answers.slice(0,lit.length).filter(Boolean).length,ofLit:lit.length,
   dark:answers.slice(lit.length).filter(v=>v===false).length,ofDark:dark.length};
 }

 // =============================================== desktop ===============================================
 const page=await start({width:1440,height:960});
 console.log('engine ready');

 // ---- 1. the picker, the inspection and the declaration ---------------------------------------------
 await choose(page,ALL);
 const table=await page.$$eval('#sInspect table.sTable tbody tr',rows=>rows.map(r=>r.innerText.replace(/\s+/g,' ')));
 ok('all five files are listed after the picker closes',table.length===5,String(table.length));
 const role=(name,word)=>table.some(t=>t.includes(name)&&t.includes(word));
 ok('the mask is read as a segmentation, the image as imaging',role('ACC-mask.nii.gz','Reviewed segmentation')&&role('ACC-image.nii.gz','Imaging volume'));
 ok('the two tables and the description are recognised',role('ACC-sites.csv','Sample positions')&&role('ACC-evidence.csv','Evidence table')&&role('ACC-case.json','Reviewed description'));
 ok('the storage order is stated before anything is accepted',table.some(t=>t.includes('ACC-mask.nii.gz')&&t.includes('PIL')),table.find(t=>t.includes('ACC-mask'))||'');
 const fields=await page.evaluate(()=>['case','lesion','time_point','frame'].map(k=>document.getElementById('sD_'+k).value));
 ok('case, lesion, visit and frame come from the description, not from file names',
   JSON.stringify(fields)===JSON.stringify([WANT.case,WANT.lesion,WANT.time_point,WANT.frame]),fields.join(' | '));
 ok('a declared synthetic case is announced before it is opened',await page.isVisible('#sDeclaredSynthetic'));
 await page.screenshot({path:SHOTS+'/01-own-files-chosen.png'});
 const t0=Date.now();
 await page.click('#sOpen');
 await opened(page);
 const openedIn=Date.now()-t0;
 await settle(page);

 // ---- 2. what the engine says, against the reference ------------------------------------------------
 const st=await page.evaluate(()=>window.HELIOS_SPATIAL.state());
 const mesh=await page.evaluate(()=>window.HELIOS_SPATIAL.mesh());
 ok('voxel count matches the reference',st.geometry.voxels===WANT.voxels,st.geometry.voxels+' / '+WANT.voxels);
 ok('volume matches the reference',near(st.geometry.mL/WANT.mL,1,1e-6),st.geometry.mL+' / '+WANT.mL);
 ok('unequal voxel spacing is read per axis',st.mask.spacing_mm.every((v,i)=>near(v,WANT.spacing_mm[i],1e-6)),st.mask.spacing_mm.join(' x '));
 ok('the grid is reported as stored: posterior, inferior, left',st.mask.axis_directions==='PIL',st.mask.axis_directions);
 ok('a mirrored grid is called left-handed',st.mask.handedness==='left-handed',st.mask.handedness);
 ok('both transforms were read and found to agree',/sform \(qform agrees\)/.test(st.mask.affine_source),st.mask.affine_source);
 ok('the review is synthetic because its description says so',st.origin==='synthetic');
 ok('and says so on screen as the researcher\'s own files',(await page.textContent('#sOriginPill'))==='Synthetic · your files'
   &&/synthetic case from your files/.test(await page.textContent('#sSub')));
 ok('six sites are placed, in the order of the evidence',JSON.stringify(st.samples.map(s=>s.specimen))===JSON.stringify(WANT.placed),st.samples.map(s=>s.specimen).join(','));
 const ref=Object.fromEntries(WANT.sites.map(s=>[s.specimen,s]));
 ok('each lands in the reference voxel',st.samples.every(s=>JSON.stringify(s.voxel)===JSON.stringify(ref[s.specimen].voxel)));
 ok('LPS positions are shown as the RAS millimetres the reference has',
   st.samples.every(s=>s.ras_mm.every((v,i)=>near(v,ref[s.specimen].ras_mm[i],1e-5))));
 ok('each keeps the file and row it was read from',st.samples.every(s=>s.file==='ACC-sites.csv'&&s.line===ref[s.specimen].row));
 ok('the site outside the segmentation is held, not placed',JSON.stringify(Object.fromEntries(st.held.map(h=>[h.specimen,h.placement])))===JSON.stringify(WANT.held));
 ok('the specimen with no row is unmapped',JSON.stringify(st.unmapped.map(u=>u.specimen))===JSON.stringify(WANT.unmapped));
 ok('two specimens in one voxel are reported as sharing it',st.shared_voxels.length===1
   &&JSON.stringify(st.shared_voxels[0])===JSON.stringify(WANT.shared_voxel));
 ok('the surface is exact: two triangles for every open voxel face',mesh.exact===true&&mesh.triangles===2*WANT.open_faces,mesh.triangles+' / '+2*WANT.open_faces);
 ok('the surface box is the box of the voxels',mesh.bounds.every((end,e)=>end.every((v,c)=>near(v,BOX[e][c],1e-4))));
 for(const field of WANT.fields){
  await page.evaluate(f=>window.HELIOS_SPATIAL.setMeasurement(f),field);
  await page.evaluate(([b,d])=>window.HELIOS_SPATIAL.setDraft(d),[WANT.baseline,WANT.draft]);
  const ev=await page.evaluate(()=>window.HELIOS_SPATIAL.evidence());
  const rows=[...ev.samples,...ev.held,...ev.unmapped];
  const wrong=rows.flatMap(r=>['baseline','draft'].filter(side=>r[side].status!==WANT.status[field][side][r.specimen]).map(side=>r.specimen+'/'+side));
  ok('the counting rule gives the reference answers for '+field,rows.length===8&&!wrong.length,wrong.join(' ')||rows.map(r=>r.draft.status).join(' '));
  await page.evaluate(()=>window.HELIOS_SPATIAL.undo());
 }
 await page.evaluate(f=>window.HELIOS_SPATIAL.setMeasurement(f),WANT.fields[0]);
 await settle(page);

 // ---- 3. the smooth display and the original faces ---------------------------------------------------
 ok('the default display is the smooth one, and says it is a display',mesh.displayMode==='smooth'
   &&(await page.textContent('#sViewTitle'))==='Smooth · display only');
 ok('its shift is stated and is smaller than the smallest voxel',mesh.maxShiftMM>0&&mesh.maxShiftMM<Math.min(...WANT.spacing_mm),mesh.maxShiftMM.toFixed(4)+' mm');
 const note=await page.textContent('#sMeshNote');
 ok('the note beside it sends the reader to the original slices',/Illustrative/.test(note)&&/original slices/.test(note)&&note.includes(mesh.maxShiftMM.toFixed(3)),note);
 ok('nothing the smooth display did changed a measurement',await page.evaluate(want=>{
   const s=window.HELIOS_SPATIAL.state();return s.geometry.voxels===want},WANT.voxels));
 await page.locator('#sCanvas').focus();
 await page.keyboard.press('Home');await settle(page);
 let now=await seen(page);
 ok('the ruler is a round number of millimetres',/^(1|2|5|10|20|50) mm$/.test(now.label),now.label);
 let agree=pinsAgree(now,1.0);
 ok('every marker is where the reference and the ruler put it (smooth)',agree.ok,'worst '+agree.worst.toFixed(3)+' px at '+now.pxPerMM.toFixed(3)+' px/mm');
 const smoothPins=JSON.stringify(now.pins);
 let drawn=await silhouette(page,now,DEEP,300);
 ok('the smooth picture is lit over the lesion\'s interior',drawn.lit===drawn.ofLit,drawn.lit+' of '+drawn.ofLit);
 ok('and dark everywhere the lesion is not',drawn.dark===drawn.ofDark&&drawn.ofDark>=200,drawn.dark+' of '+drawn.ofDark);
 const tiny=WANT.speck_voxels.map(v=>ras(...v)),thin=WANT.bridge_voxels.map(v=>ras(...v));
 const lit=async points=>(await page.evaluate(p=>window.HELIOS_SPATIAL.litAt(p),points.map(p=>frac(now,place(now,p))))).filter(Boolean).length;
 ok('the single-voxel specks are still drawn in smooth mode',await lit(tiny)===tiny.length);
 ok('the bridge is still drawn in smooth mode',await lit(thin)===thin.length);
 await page.screenshot({path:SHOTS+'/02-own-files-smooth.png'});

 await page.click('#sOriginal');await settle(page);
 const voxelMesh=await page.evaluate(()=>window.HELIOS_SPATIAL.mesh());
 ok('Voxel faces shows the original boundary and says so',voxelMesh.displayMode==='voxel'&&voxelMesh.maxShiftMM===0
   &&(await page.textContent('#sViewTitle'))==='Original voxel faces');
 now=await seen(page);
 ok('the markers do not move when the display changes',JSON.stringify(now.pins)===smoothPins);
 drawn=await silhouette(page,now,CENTRES,400);
 ok('every sampled voxel of the reference is under the drawn surface',drawn.lit===drawn.ofLit,drawn.lit+' of '+drawn.ofLit);
 ok('and nothing is drawn where the reference has no voxel',drawn.dark===drawn.ofDark&&drawn.ofDark>=200,drawn.dark+' of '+drawn.ofDark);
 ok('specks and bridge are drawn in voxel mode',await lit(tiny)===tiny.length&&await lit(thin)===thin.length);
 await page.screenshot({path:SHOTS+'/03-own-files-voxel-faces.png'});

 // Turned, zoomed and from another side: the same agreement, in both modes.
 for(const keys of [['ArrowLeft','ArrowLeft','ArrowLeft','ArrowUp'],['ArrowRight','ArrowRight','ArrowRight','ArrowRight','ArrowRight','ArrowRight','ArrowRight','ArrowRight','ArrowDown','ArrowDown','ArrowDown','+','+']]){
  await page.locator('#sCanvas').focus();
  for(const k of keys)await page.keyboard.press(k);
  await settle(page);
  now=await seen(page);agree=pinsAgree(now,1.0);
  drawn=await silhouette(page,now,CENTRES,300);
  ok('after turning: markers, ruler and surface agree with the reference',agree.ok&&drawn.lit===drawn.ofLit&&drawn.dark===drawn.ofDark,
    'yaw '+now.view.yaw.toFixed(2)+' pitch '+now.view.pitch.toFixed(2)+' zoom '+now.view.zoom.toFixed(2)+' worst '+agree.worst.toFixed(3)+' px, lit '+drawn.lit+'/'+drawn.ofLit+', dark '+drawn.dark+'/'+drawn.ofDark);
 }
 await page.click('#sSmooth');await settle(page);
 now=await seen(page);
 // The bridge in profile, in smooth mode: a third of the way from its centre line to its edge, in the
 // direction it is narrowest on screen, has to be lesion. A display that thinned it would be dark there.
 {
  const mid=WANT.bridge_voxels[Math.floor(WANT.bridge_voxels.length/2)];
  const c=place(now,ras(...mid)),across=place(now,ras(mid[0],mid[1],mid[2]+0.33)),up=place(now,ras(mid[0],mid[1]+0.33,mid[2]));
  const probes=[c,across,[2*c[0]-across[0],2*c[1]-across[1]],up,[2*c[0]-up[0],2*c[1]-up[1]]];
  const got=await page.evaluate(p=>window.HELIOS_SPATIAL.litAt(p),probes.map(p=>frac(now,p)));
  ok('the bridge is drawn at its voxel width in smooth mode, not as a thread',got.every(Boolean),got.join(','));
 }
 await page.screenshot({path:SHOTS+'/04-own-files-turned.png'});
 await page.locator('#sCanvas').focus();await page.keyboard.press('Home');await settle(page);

 // ---- 4. every site can be reached, and the selected one is clear everywhere --------------------------
 const list=await page.$$eval('#sPanel button.specimen',bs=>bs.map(b=>({id:b.dataset.specimen,text:b.innerText.replace(/\s+/g,' ')})));
 ok('all eight specimens have a list entry',list.length===8,list.map(l=>l.id).join(','));
 ok('the held one says why in the list',list.some(l=>l.id==='SYNTH-H01'&&/Held · outside the segmentation/.test(l.text)));
 ok('the unmapped one says so in the list',list.some(l=>l.id==='SYNTH-U01'&&/Unmapped/.test(l.text)));
 ok('held and unmapped specimens have no marker',await page.evaluate(()=>!document.querySelector('#sPins [data-specimen="SYNTH-H01"]')&&!document.querySelector('#sPins [data-specimen="SYNTH-U01"]')));
 now=await seen(page);
 const apart=Math.hypot(now.pins['SYNTH-P02'][0]-now.pins['SYNTH-P03'][0],now.pins['SYNTH-P02'][1]-now.pins['SYNTH-P03'][1]);
 ok('the two markers in one voxel overlap on screen',apart<10,apart.toFixed(2)+' px apart');
 // The one underneath cannot be clicked on the picture. Its list entry reaches it.
 for(const id of ['SYNTH-P02','SYNTH-P03']){
  await page.click(`#sPanel button.specimen[data-specimen="${id}"]`);
  await page.waitForFunction(want=>{const r=document.getElementById('sSiteReadout');return r&&!r.hidden&&r.textContent.includes(want)
    &&document.querySelector('#sSources h3')?.textContent===want},id,{timeout:30000});
  const read=await page.textContent('#sSiteReadout');
  const r=ref[id];
  ok(id+' is reached from the list and reads back its recorded position',read.includes('RAS ('+r.ras_mm.map(v=>v.toFixed(3)).join(', ')+') mm')
    &&read.includes('ACC-sites.csv · row '+r.row)&&read.includes('synthetic landmark'),read);
  ok(id+' is the marker on top',await page.evaluate(want=>document.querySelector('#sPins .pin.picked')?.dataset.specimen===want,id));
 }
 // The site on the bridge, selected on the picture itself.
 await page.click('#sPins .pin[data-specimen="SYNTH-P05"]');
 await page.waitForFunction(()=>document.querySelector('#sSources h3')?.textContent==='SYNTH-P05',null,{timeout:30000});
 await page.waitForFunction(v=>{const s=window.HELIOS_SPATIAL.slices(),g=window.HELIOS_SPATIAL.state().slice_planes;
   return [0,1,2].every(a=>s[a]&&s[a].index===v[g[a].grid_axis])},ref['SYNTH-P05'].voxel,{timeout:30000});
 await settle(page);
 const planes=await page.evaluate(()=>{const s=window.HELIOS_SPATIAL.slices();return [0,1,2].map(a=>{
   const frame=document.querySelector(`.sSlice[data-axis="${a}"] .sFrame`).getBoundingClientRect();
   const cv=document.getElementById('sSlice'+a).getBoundingClientRect();
   const dot=document.querySelector(`#sDots${a} .dot.picked`),h=document.querySelector(`#sDots${a} .hair.h`),v=document.querySelector(`#sDots${a} .hair.v`);
   const d=dot&&dot.getBoundingClientRect();
   return {plane:s[a].plane,index:s[a].index,letter:s[a].index_letter,width:s[a].width,height:s[a].height,across:s[a].across_mm,up:s[a].up_mm,
    edges:[...document.querySelectorAll(`#sEdges${a} i`)].map(i=>i.className+':'+i.textContent).join(' '),
    cap:document.getElementById('sCap'+a).textContent,box:[cv.width,cv.height],
    dot:d&&[(d.left+d.right)/2-cv.left,(d.top+d.bottom)/2-cv.top],away:dot&&dot.classList.contains('away'),
    hairs:!!(h&&v),label:document.querySelector(`#sDots${a} .here`)?.textContent,frame:[frame.width,frame.height]}})});
 const world=[0,1,2].map(w=>{const g=[0,1,2].reduce((b,c)=>Math.abs(A[w][c])>Math.abs(A[w][b])?c:b,0);
  const ends=[A[w][3],A[w][3]+A[w][g]*(WANT.grid[g]-1)];return {g,low:Math.min(...ends),step:Math.abs(A[w][g]),count:WANT.grid[g]}});
 const layout=[[1,2,'left:P right:A top:S bottom:I'],[0,2,'left:L right:R top:S bottom:I'],[0,1,'left:L right:R top:A bottom:P']];
 const site=ref['SYNTH-P05'];
 planes.forEach((p,a)=>{
  const [aw,uw,letters]=layout[a];
  ok(p.plane+': cut along the grid axis that really is '+p.plane,p.index===site.voxel[world[a].g]&&p.cap===('ijk'[world[a].g]+' = '+p.index),p.cap);
  ok(p.plane+': its four edges are lettered from the transform',p.edges===letters,p.edges);
  ok(p.plane+': a millimetre is the same length across and up',near((p.box[0]/(p.width*p.across))/(p.box[1]/(p.height*p.up)),1,0.02),
    (p.box[0]/(p.width*p.across)).toFixed(3)+' and '+(p.box[1]/(p.height*p.up)).toFixed(3)+' px/mm');
  const x=((site.ras_mm[aw]-world[aw].low)/world[aw].step+0.5)/world[aw].count*p.box[0];
  const y=(1-((site.ras_mm[uw]-world[uw].low)/world[uw].step+0.5)/world[uw].count)*p.box[1];
  ok(p.plane+': the selected site is marked where the reference puts it, with a crosshair and its name',
    p.dot&&!p.away&&p.hairs&&p.label==='SYNTH-P05'&&Math.hypot(p.dot[0]-x,p.dot[1]-y)<1.5,p.dot?Math.hypot(p.dot[0]-x,p.dot[1]-y).toFixed(2)+' px off':'no marker');
 });
 const source=await page.innerText('#sSources');
 ok('the source panel names the file and row and every target behind the answer',source.includes('from ACC-sites.csv row '+site.row)
   &&WANT.targets.every(t=>source.includes(t))&&/ACC-evidence\.csv row \d+/.test(source));
 await page.screenshot({path:SHOTS+'/05-own-files-site-on-three-planes.png',fullPage:true});
 // A held specimen is explained where the researcher looks for it.
 await page.click('#sPanel button.specimen[data-specimen="SYNTH-H01"]');
 await page.waitForFunction(()=>document.querySelector('#sSources h3')?.textContent==='SYNTH-H01',null,{timeout:30000});
 const heldSaid=await page.innerText('#sSources');
 ok('a held specimen says it is not placed, and why, with its row',/Not placed\./.test(heldSaid)&&/outside the reviewed segmentation/.test(heldSaid)
   &&heldSaid.includes('ACC-sites.csv row '+ref['SYNTH-H01'].row),heldSaid.slice(0,200).replace(/\s+/g,' '));
 ok('and it is not drawn anywhere',await page.evaluate(()=>!document.querySelector('#sPins .pin.picked')&&!document.querySelector('.sSlice .dot.picked')));
 await page.click('#sPanel button.specimen[data-specimen="SYNTH-H01"]');

 // ---- 5. edits and a draft swap leave the case alone --------------------------------------------------
 const fixed=async()=>({now:await seen(page),facts:await page.evaluate(()=>{const s=window.HELIOS_SPATIAL.state(),e=window.HELIOS_SPATIAL.evidence(),m=window.HELIOS_SPATIAL.mesh();
   return JSON.stringify({geometry:s.geometry,mask:s.mask,files:s.files,samples:s.samples,held:s.held,unmapped:s.unmapped,digest:s.evidence_digest,
    mapped:[e.counts.baseline.mapped,e.counts.draft.mapped],triangles:m.triangles,bounds:m.bounds,shift:m.maxShiftMM})})});
 const before=await fixed();
 await page.evaluate(b=>window.HELIOS_SPATIAL.setDraft(b),WANT.baseline);
 await page.selectOption('#sDraftRows select[data-slot="2"]',WANT.draft[2]);
 await page.waitForFunction(d=>JSON.stringify(window.HELIOS_SPATIAL.draft())===JSON.stringify(d)&&JSON.stringify(window.HELIOS_SPATIAL.evidence().draft)===JSON.stringify(d),WANT.draft,{timeout:30000});
 await settle(page);
 const swapped=await fixed();
 const ev=await page.evaluate(()=>window.HELIOS_SPATIAL.evidence());
 ok('swapping a target in the form changes the answers to the reference\'s',[...ev.samples,...ev.held,...ev.unmapped]
   .every(r=>r.draft.status===WANT.status[WANT.fields[0]].draft[r.specimen]&&r.baseline.status===WANT.status[WANT.fields[0]].baseline[r.specimen]));
 ok('and changes nothing about the case: geometry, files, coordinates, counts placed',swapped.facts===before.facts);
 ok('no marker moves at a fixed camera',JSON.stringify(swapped.now.pins)===JSON.stringify(before.now.pins));
 ok('the changed specimens are listed with the targets gained and lost',ev.changed.length>0&&(await page.innerText('#sPanel')).includes('What changed'));
 await page.screenshot({path:SHOTS+'/06-own-files-draft-swapped.png'});
 for(const field of WANT.fields.slice(1)){await page.click(`#sPanel [data-measure="${field}"]`);
  await page.waitForFunction(f=>window.HELIOS_SPATIAL.evidence().measurement===f,field,{timeout:30000})}
 await page.click('#sSaveBaseline');await page.click('#sUndo').catch(()=>{});
 await page.click(`#sPanel [data-measure="${WANT.fields[0]}"]`);
 await page.waitForFunction(f=>window.HELIOS_SPATIAL.evidence().measurement===f,WANT.fields[0],{timeout:30000});
 await settle(page);
 const edited=await fixed();
 ok('changing the measurement, saving a baseline and undoing leave the case alone too',
   JSON.parse(edited.facts).geometry.voxels===WANT.voxels&&JSON.stringify(JSON.parse(edited.facts).samples)===JSON.stringify(JSON.parse(before.facts).samples)
   &&JSON.stringify(edited.now.pins)===JSON.stringify(before.now.pins)&&JSON.parse(edited.facts).digest===JSON.parse(before.facts).digest);
 const exported=await page.evaluate(()=>window.HELIOS_SPATIAL.exportText());
 ok('the export carries the recorded positions, the held reason and the display notice',exported.includes('SYNTH-P05,inside_mask,'+site.voxel.join(','))
   &&/SYNTH-H01,outside_mask,.*outside the reviewed segmentation/.test(exported)&&/smooth 3D surface is a display only/.test(exported)&&exported.includes('origin,synthetic'));

 // ---- 6. quick hands: no stale marker, slice or source -------------------------------------------------
 const order=['SYNTH-P01','SYNTH-P06','SYNTH-P04','SYNTH-P05','SYNTH-P02','SYNTH-P06','SYNTH-P01','SYNTH-P04'];
 await page.evaluate(ids=>{for(const id of ids)document.querySelector(`#sPanel button.specimen[data-specimen="${id}"]`).click()},order);
 const last=order[order.length-1];
 await page.waitForFunction(want=>document.querySelector('#sSources h3')?.textContent===want,last,{timeout:30000});
 await page.waitForTimeout(900);
 const after=await page.evaluate(()=>{const s=window.HELIOS_SPATIAL.slices(),g=window.HELIOS_SPATIAL.state().slice_planes;return {
   index:[0,1,2].map(a=>s[a].index),axes:g.map(x=>x.grid_axis),range:[0,1,2].map(a=>Number(document.getElementById('sRange'+a).value)),
   cap:[0,1,2].map(a=>document.getElementById('sCap'+a).textContent),picked:[...document.querySelectorAll('#sPins .pin.picked')].map(p=>p.dataset.specimen),
   dots:[0,1,2].map(a=>[...document.querySelectorAll(`#sDots${a} .here`)].map(e=>e.textContent).join()),source:document.querySelector('#sSources h3').textContent,
   read:document.getElementById('sSiteReadout').textContent}});
 const lv=ref[last].voxel;
 ok('after eight rapid selections the three planes are the last site\'s',after.index.every((v,a)=>v===lv[after.axes[a]])&&after.range.every((v,a)=>v===lv[after.axes[a]])
   &&after.cap.every((c,a)=>c.endsWith('= '+lv[after.axes[a]])),after.cap.join(' '));
 ok('and so are the marker, the crosshair, the readout and the source',JSON.stringify(after.picked)===JSON.stringify([last])&&after.dots.every(d=>d===last)
   &&after.source===last&&after.read.startsWith(last),after.picked.join()+' | '+after.dots.join()+' | '+after.source);

 // ---- 7. close, reopen, switch case --------------------------------------------------------------------
 await close(page);
 ok('closing gives the review back to the engine',await page.evaluate(()=>window.HELIOS_SPATIAL.state()===null&&window.HELIOS_SPATIAL.mesh()===null));
 await chooserOpen(page);
 await page.click('#sExample');
 await opened(page);await settle(page);
 const swapCase=await page.evaluate(()=>({case:window.HELIOS_SPATIAL.state().case,pins:[...document.querySelectorAll('#sPins .pin')].map(p=>p.dataset.specimen),
   tri:window.HELIOS_SPATIAL.mesh().triangles,caps:[0,1,2].map(a=>document.getElementById('sCap'+a).textContent),
   read:document.getElementById('sSiteReadout').hidden,title:document.getElementById('sTitle').textContent,
   edges:document.getElementById('sEdges2').textContent,pill:document.getElementById('sOriginPill').textContent,
   dots:[...document.querySelectorAll('.sSlice .dot')].length,here:document.querySelectorAll('.sSlice .here').length}));
 ok('the shipped example opens after the researcher\'s case with nothing of it left',swapCase.case==='SYNTH-201'&&swapCase.pins.length===4
   &&swapCase.pins.every(p=>/^SYNTH-S0[1-4]$/.test(p))&&swapCase.tri===32988&&swapCase.read&&swapCase.here===0&&swapCase.pill==='Synthetic example'
   &&/SYNTH-201/.test(swapCase.title),JSON.stringify(swapCase));
 ok('the example\'s planes are still cut along i, j and k',swapCase.caps.map(c=>c[0]).join('')==='ijk',swapCase.caps.join(' '));
 await close(page);
 // Closed while it is still opening: nothing may arrive afterwards.
 await chooserOpen(page);
 await page.click('#sExample');
 await page.keyboard.press('Escape');
 await page.waitForTimeout(6000);
 ok('a case closed while opening stays closed',await page.evaluate(()=>window.HELIOS_SPATIAL.state()===null&&document.getElementById('spatialLayer').hidden));
 for(let n=0;n<3;n++){
  await choose(page,ALL);await page.click('#sOpen');
  if(n===1){await page.waitForFunction(()=>window.HELIOS_SPATIAL.state()!==null,null,{timeout:120000});await close(page);continue}  // closed while the surface is being prepared
  await opened(page);await settle(page);
  if(n<2)await close(page);
 }
 const again=await page.evaluate(()=>({case:window.HELIOS_SPATIAL.state().case,mode:window.HELIOS_SPATIAL.mesh().displayMode,
   pins:[...document.querySelectorAll('#sPins .pin')].map(p=>p.dataset.specimen),lit:window.HELIOS_SPATIAL.painted().lit}));
 ok('reopened three times, closed once mid-preparation: the case is whole and drawn',again.case===WANT.case&&again.mode==='smooth'
   &&JSON.stringify(again.pins)===JSON.stringify(WANT.placed)&&again.lit>2000,JSON.stringify(again));
 ok('nothing left this computer while a researcher\'s files were open',page.external.length===0,page.external.slice(0,3).join(' '));
 await close(page);

 // ---- 8. what must not become a verified point ---------------------------------------------------------
 let r=await refused(page,ALL,()=>page.fill('#sD_frame','SYNTH-F99'));
 ok('a frame that is not the tables\' frame is refused',/frame/.test(r.said)&&r.nothing,r.said.slice(0,110));
 await page.fill('#sD_frame',WANT.frame);await page.click('#sOpen');await opened(page);
 ok('after a refusal the field can be corrected and the same files opened, without choosing them again',
   await page.evaluate(want=>window.HELIOS_SPATIAL.state().case===want&&window.HELIOS_SPATIAL.state().samples.length===6,WANT.case));
 await close(page);
 r=await refused(page,ALL,()=>page.fill('#sD_frame',''));
 ok('a review with no frame stated is refused',/does not state its frame/.test(r.said)&&r.nothing,r.said.slice(0,110));
 r=await refused(page,ALL,()=>page.fill('#sD_case','SYNTH-999'));
 ok('positions for another case are refused',/SYNTH-417/.test(r.said)&&/SYNTH-999/.test(r.said)&&r.nothing,r.said.slice(0,110));
 r=await refused(page,variant(v=>{v.sites=row(v.sites,'SYNTH-P04',{time_point:'T9'})}));
 ok('a site from another visit is refused, with its row',/time point T9/.test(r.said)&&/Row 5/.test(r.said)&&r.nothing,r.said.slice(0,110));
 r=await refused(page,variant(v=>{v.sites=row(v.sites,'SYNTH-P04',{frame:''})}));
 ok('a site with no frame is refused',/frame \(blank\)/.test(r.said)&&r.nothing,r.said.slice(0,110));
 r=await refused(page,variant(v=>{v.sites=without(v.sites,'frame')}));
 ok('a table with no frame column is refused',/frame/.test(r.said)&&r.nothing,r.said.slice(0,110));
 r=await refused(page,variant(v=>{v.sites=row(v.sites,'SYNTH-P04',{z:''})}));
 ok('one missing coordinate is refused, not filled in',/no z coordinate/.test(r.said)&&r.nothing,r.said.slice(0,110));
 r=await refused(page,variant(v=>{v.sites=row(v.sites,'SYNTH-P04',{unit:'cm'})}));
 ok('centimetres are refused, not converted',/millimetres/.test(r.said)&&r.nothing,r.said.slice(0,110));
 r=await refused(page,variant(v=>{v.sites=row(v.sites,'SYNTH-P04',{mask_sha256:'0'.repeat(64)})}));
 ok('a site drawn on another segmentation is refused',/different segmentation/.test(r.said)&&r.nothing,r.said.slice(0,110));
 r=await refused(page,variant(v=>{v.omit=['ACC-case.json']}),async()=>{
  await page.fill('#sD_case',WANT.case);await page.fill('#sD_lesion',WANT.lesion);await page.fill('#sD_time_point',WANT.time_point);await page.fill('#sD_frame',WANT.frame)});
 ok('invented sites opened as research records are refused',/invented position/.test(r.said)&&r.nothing,r.said.slice(0,120));
 r=await refused(page,variant(v=>{delete v.declared.origin}));
 ok('and so are they when the description does not say synthetic',/invented position/.test(r.said)&&r.nothing,r.said.slice(0,120));
 r=await refused(page,variant(v=>{const extra=v.evidence.trimEnd().split('\n').filter(l=>l.includes(',SYNTH-U01,')).map(l=>l.replace('SYNTH-U01','SYNTH-U02'));
   v.evidence=v.evidence.trimEnd()+'\n'+extra.join('\n')+'\n'}));
 ok('a ninth specimen is refused in words, not with a crash',/8 specimens/.test(r.said)&&r.nothing,r.said.slice(0,120));

 // These open, and the doubtful row is held: listed with its evidence, drawn nowhere.
 async function held(files,specimen,reason,label){
  await choose(page,files);await page.click('#sOpen');await opened(page);await settle(page);
  const got=await page.evaluate(id=>{const s=window.HELIOS_SPATIAL.state(),e=window.HELIOS_SPATIAL.evidence();return {
    placed:s.samples.map(x=>x.specimen),held:Object.fromEntries(s.held.map(h=>[h.specimen,h.placement])),raw:s.held.find(h=>h.specimen===id),
    pins:[...document.querySelectorAll('#sPins .pin')].map(p=>p.dataset.specimen),mapped:e.counts.draft.mapped,review:e.counts.draft.held_for_review,
    dots:[0,1,2].map(a=>window.HELIOS_SPATIAL.slices()[a].samples.map(x=>x.specimen)),
    entry:document.querySelector(`#sPanel button.specimen[data-specimen="${id}"]`)?.innerText.replace(/\s+/g,' ')}},specimen);
  ok(label,!got.placed.includes(specimen)&&got.held[specimen]===reason&&!got.pins.includes(specimen)&&got.dots.every(d=>!d.includes(specimen))
    &&got.entry&&got.entry.includes('Held ·')&&got.mapped===got.pins.length,(got.entry||'no entry')+' · '+got.pins.length+' markers');
  return got;
 }
 let h=await held(variant(v=>{v.sites=row(v.sites,'SYNTH-P04',{unit:''})}),'SYNTH-P04','convention_not_stated','a site with no unit is held, not assumed to be millimetres');
 ok('its numbers are kept exactly as written and it has no voxel',h.raw&&JSON.stringify(h.raw.given)===JSON.stringify(ref['SYNTH-P04'].written_lps_mm)&&!('voxel' in h.raw)&&!('ras_mm' in h.raw));
 await page.screenshot({path:SHOTS+'/07-own-files-held-no-unit.png'});await close(page);
 h=await held(variant(v=>{v.sites=row(v.sites,'SYNTH-P04',{coordinate_system:''})}),'SYNTH-P04','convention_not_stated','a site with no coordinate system is held, not read as RAS');
 await close(page);
 h=await held(variant(v=>{v.sites=without(v.sites,'coordinate_system')}),'SYNTH-P01','convention_not_stated','a table with no coordinate system column places nothing');
 ok('no marker at all is drawn from such a table',h.pins.length===0&&h.placed.length===0&&h.review===7,h.pins.length+' markers, '+h.review+' held');
 await close(page);
 h=await held(variant(v=>{v.sites=row(v.sites,'SYNTH-P04',{x:'',y:'',z:''})}),'SYNTH-P04','no_position','a site with no position is listed and never becomes a zero');
 ok('a blank is not a zero: nothing was placed for it',h.raw&&!('given' in h.raw)&&!('voxel' in h.raw));
 await close(page);
 h=await held(variant(v=>{v.sites=row(v.sites,'SYNTH-P04',{x:'-120',y:'0',z:'0'})}),'SYNTH-P04','out_of_frame','a site outside the image is held');
 await close(page);
 h=await held(variant(v=>{v.sites=row(v.sites,'SYNTH-P04',{location_kind:'blood',x:'',y:'',z:''})}),'SYNTH-P04','not_in_this_lesion','a blood sample is listed and not placed in the lesion');
 await close(page);

 // ---- 9. the same case at other shapes of window ---------------------------------------------------------
 for(const [w,hgt,name] of [[1920,1080,'wide'],[1024,1366,'tablet-portrait']]){
  await page.setViewportSize({width:w,height:hgt});
  await choose(page,ALL);await page.click('#sOpen');await opened(page);await settle(page);
  for(const mode of ['#sSmooth','#sOriginal']){
   await page.click(mode);await settle(page);
   now=await seen(page);agree=pinsAgree(now,1.0);drawn=await silhouette(page,now,mode==='#sSmooth'?DEEP:CENTRES,200);
   ok(name+' '+w+'x'+hgt+' '+(mode==='#sSmooth'?'smooth':'voxel')+': markers, ruler and surface agree',agree.ok&&drawn.lit===drawn.ofLit&&drawn.dark===drawn.ofDark,
     'canvas '+Math.round(now.box.w)+'x'+Math.round(now.box.h)+', '+now.pxPerMM.toFixed(2)+' px/mm, worst '+agree.worst.toFixed(3)+' px');
  }
  await close(page);
 }
 await page.context().close();

 // =============================================== phone =================================================
 const phone=await start({width:390,height:844},true);
 await choose(phone,ALL);await phone.click('#sOpen');await opened(phone);await settle(phone);
 const pst=await phone.evaluate(()=>window.HELIOS_SPATIAL.state());
 ok('phone: the same lesion, measured the same',pst.geometry.voxels===WANT.voxels&&pst.samples.length===6);
 for(const mode of ['#sSmooth','#sOriginal']){
  await phone.click(mode);await settle(phone);
  now=await seen(phone);agree=pinsAgree(now,1.0);
  let seed=417;const random=()=>(seed=(seed*1664525+1013904223)>>>0)/4294967296;
  const inside=mode==='#sSmooth'?DEEP:CENTRES,probe=[];for(let n=0;n<200;n++)probe.push(frac(now,place(now,inside[Math.floor(random()*inside.length)])));
  const got=await phone.evaluate(p=>window.HELIOS_SPATIAL.litAt(p),probe);
  ok('phone '+(mode==='#sSmooth'?'smooth':'voxel')+': markers, ruler and surface agree',agree.ok&&got.every(Boolean),
    'canvas '+Math.round(now.box.w)+'x'+Math.round(now.box.h)+', '+now.pxPerMM.toFixed(2)+' px/mm, worst '+agree.worst.toFixed(3)+' px');
 }
 ok('phone: the page does not scroll sideways',await phone.evaluate(()=>document.documentElement.scrollWidth<=window.innerWidth+1));
 ok('phone: every specimen still has a list entry',(await phone.$$('#sPanel button.specimen')).length===8);
 ok('phone: the display note is on screen with the picture',await phone.evaluate(()=>{const n=document.getElementById('sMeshNote');return n&&n.getBoundingClientRect().width>0&&/voxel faces|Illustrative/.test(n.textContent)}));
 await phone.click('#sSmooth');await settle(phone);
 await phone.screenshot({path:SHOTS+'/08-own-files-phone.png'});
 await phone.context().close();

 // The page asks for its own manifest once after locking itself, to prove the browser now refuses it.
 const real=problems.filter(p=>!/manifest\.json/.test(p));
 ok('the page proved it cannot connect to anything',problems.some(p=>/Content Security Policy/.test(p)));
 ok('no other page errors in any of it',real.length===0,real.slice(0,3).join(' | '));
 console.log(JSON.stringify({case:WANT.case,openedMs:openedIn,voxels:WANT.voxels,mL:WANT.mL,grid:WANT.grid,spacing:WANT.spacing_mm,
  triangles:mesh.triangles,maxShiftMM:mesh.maxShiftMM,shots:SHOTS}));
 console.log(pass+' checks passed, '+fail+' failed');
 await browser.close();
 process.exit(fail?1:0);
})().catch(e=>{console.error(e);process.exit(1)});
