'use strict';
// The spatial review inside Studio. A researcher opens their own imaging and reviewed segmentation here,
// sees the lesion drawn from that segmentation, and reads what the evidence says at each sampled point.
//
// This file draws. It decides nothing. Every number on the screen - the volume, the voxel count, the
// position of each marker, the state of each measurement, the counts and their denominators - is
// computed by the engine from the voxels and the transform as they arrived, and is shown here exactly as
// the engine answered. The mesh is a picture of the segmentation; no measurement is ever read back from
// it, and nothing is interpolated between the sampled points.
//
// Three rules this view keeps:
//   * Nothing moves unless a researcher moves it. There is no idle animation, no pulse and no looping
//     motion, because movement in a picture of a tumour reads as a biological process, and none was
//     measured. Drawing also stops while the view is hidden or untouched.
//   * A marker is placed only where a reviewed position put it. Nothing is snapped to the nearest
//     interesting voxel, and a specimen with no position stays in the unmapped list with its evidence.
//   * The counts are of sampled specimens, never of the lesion's volume. There is no heat map over
//     unsampled tissue, because there is no measurement of unsampled tissue.
(()=>{
const H=window.HELIOS_HOST;if(!H)return;
const q=id=>document.getElementById(id);
const safe=v=>String(v??'').replace(/[<>&"']/g,c=>({'<':'&lt;','>':'&gt;','&':'&amp;','"':'&quot;',"'":'&#39;'}[c]));
const mm=(v,n=1)=>Number(v).toFixed(n);
const GLYPH={yes:'\u2713',no:'\u2212',open:'?',empty:'\u2013'};
const WORD={yes:'Positive',no:'Negative',open:'Unresolved',empty:'No record'};
const PLANES=['sagittal','coronal','axial'];
// Why a specimen with evidence has no marker. Each of these is a row a person has to look at.
const HELD={outside_mask:'outside the segmentation',out_of_frame:'outside this image',
 convention_not_stated:'unit or coordinate system not stated',no_position:'no position recorded',
 not_in_this_lesion:'not a sample of this lesion'};
const REDUCED=()=>window.matchMedia&&window.matchMedia('(prefers-reduced-motion: reduce)').matches;

let state=null;          // the open review, as the engine described it
let mesh=null;           // the display surface, decoded for the renderer
let cancelDisplay=null,settleTimer=0;
let session=0;          // counts closings, so a case that finishes opening after its view was closed is dropped
let gl=null,program=null,buffers=null,depthPass=null,canvas=null;
let view={yaw:-0.62,pitch:0.34,zoom:1,opacity:1,surface:true,markers:true};
let evidence=null,picked=null,measurement=null,draft=null,baseline=null,savedBaseline=null,history=[];
let mode='compare',replay=null;
let frame=0,needsDraw=false,occlusionAt=0,occluded={},slices={},intake=null,fallback=false;

// ------------------------------------------------------------------------------- the layer and its shell
document.body.insertAdjacentHTML('beforeend','<div id="spatialLayer" hidden aria-label="Spatial review">'
 +'<div class="sHead"><button class="icon" data-act="spatialClose" data-icon="close" aria-label="Close the spatial review" title="Close"></button>'
 +'<div class="sWhere"><h2 id="sTitle">Spatial review</h2><small id="sSub"></small></div>'
 +'<span class="spacer"></span><div id="sHeadTools" class="flex"></div></div>'
 +'<div class="sBody" id="sBody"></div></div>');

const layer=()=>q('spatialLayer');
const shown=()=>!layer().hidden;

function closeView(){
 layer().hidden=true;session++;
 if(cancelDisplay)cancelDisplay();clearTimeout(settleTimer);
 stop();
 // The voxels go as soon as the view does. Nothing drawn from them is kept either.
 if(state)H.call('/api/spatial/close',{id:state.id}).catch(()=>{});
 state=null;mesh=null;evidence=null;picked=null;slices={};occluded={};releaseGL();
}
function stop(){if(frame)cancelAnimationFrame(frame);frame=0;needsDraw=false}
function releaseGL(){
 // A context that is not released keeps its buffers and its textures. This view gives them back.
 if(gl){
  for(const b of Object.values(buffers||{}))if(b&&b.buffer)gl.deleteBuffer(b.buffer);
  if(program)gl.deleteProgram(program);
  if(depthPass&&!depthPass.off){gl.deleteFramebuffer(depthPass.fb);gl.deleteTexture(depthPass.tex);gl.deleteRenderbuffer(depthPass.rb);
   gl.deleteProgram(depthPass.program)}
  const lose=gl.getExtension('WEBGL_lose_context');if(lose)lose.loseContext();
 }
 gl=null;program=null;buffers=null;depthPass=null;canvas=null;
}

// ------------------------------------------------------------------------------- opening files
async function openSpatial(opts){
 q('modal')?.close();document.body.classList.remove('navOpen');
 layer().hidden=false;
 if(!state){await chooser(opts&&opts.map)}
 else paint();
}

function fileRow(f){
 const known={segmentation:'Reviewed segmentation',image:'Imaging volume',positions:'Sample positions',
  evidence:'Evidence table',declaration:'Reviewed description'};
 return `<tr><td><b>${safe(f.name)}</b><br><small>${(f.bytes/1024).toFixed(0)} kB · ${safe(f.sha256.slice(0,12))}…</small></td>`
  +`<td>${f.role?safe(known[f.role]||f.role):'<span class="sPill">Not read</span>'}<br><small>${safe(f.detail||'')}</small>`
  +(f.matches_description===true?'<br><small class="sMatch">Checksum matches the description</small>'
    :f.matches_description===false?'<br><small class="sMatch no"><b>Checksum does not match the description</b></small>':'')+'</td></tr>';
}

async function chooser(mapId){
 const body=q('sBody');
 q('sTitle').textContent='Explore a lesion in 3D';
 q('sSub').textContent='Optional. Studio works the same way without it.';
 q('sHeadTools').innerHTML='';
 body.innerHTML=`<div class="sPanel" style="grid-column:1/-1;max-width:720px">
  <div class="sCard"><h3>Your own files</h3>
   <p class="sNote">Choose an imaging volume and the reviewed binary segmentation drawn on it, plus the table of
    sample positions. Everything is read in this tab: no image, no header and no file name is sent anywhere, and
    the imaging is not written to disk or kept after you close this view.</p>
   <div class="sControls" style="margin-top:11px">
    <button class="btn" id="sPick">Choose files</button>
    <input id="sFiles" type="file" multiple accept=".nii,.nii.gz,.csv,.json" hidden>
    <span class="small" id="sPickHint">NIfTI-1 (.nii, .nii.gz), CSV, and the optional description sidecar</span>
   </div>
   <div id="sInspect"></div>
  </div>
  <div class="sCard"><h3>The synthetic example</h3>
   <p class="sNote">A made-up lesion with made-up measurements, shipped with Studio so the view can be tried
    without opening research records. It is not a scan of a person and carries no clinical meaning.</p>
   <div class="sControls" style="margin-top:11px"><button class="outline" id="sExample">Open the synthetic example</button></div>
  </div>
  <div class="sCard"><h3>What this profile reads</h3><div id="sProfile" class="sNote"></div></div></div>`;
 // The picker is emptied first: a browser reports only a change, so choosing the same names again, after
 // correcting a file on disk, would otherwise do nothing at all.
 q('sPick').onclick=()=>{q('sFiles').value='';q('sFiles').click()};
 q('sFiles').onchange=e=>inspect([...e.target.files],mapId).catch(H.onSpatialFail);
 q('sExample').onclick=()=>example().catch(H.onSpatialFail);
 try{
  const info=await H.call('/api/spatial');
  q('sProfile').innerHTML='<p><b>Reads</b></p><ul>'+info.profile.reads.map(r=>`<li>${safe(r)}</li>`).join('')
   +'</ul><p><b>Refuses, with the reason</b></p><ul>'+info.profile.refuses.map(r=>`<li>${safe(r)}</li>`).join('')
   +'</ul><p><b>Not in this release</b></p><ul>'+info.profile.not_in_this_release.map(r=>`<li>${safe(r)}</li>`).join('')+'</ul>';
 }catch(e){}
}

async function readFiles(list){
 const out=[];
 for(const f of list)out.push({name:f.name,buffer:await f.arrayBuffer()});
 return out;
}

async function inspect(list,mapId){
 if(!list.length)return;
 // Whatever was looked at before is gone from the screen while these are read, so a button from the
 // last look can never open the wrong files.
 intake=null;const mine=session;
 q('sInspect').innerHTML='<p class="sNote" id="sReading" role="status" style="margin-top:11px">Reading '
  +list.length+(list.length===1?' file':' files')+' in this tab…</p>';
 const seen=await H.call('/api/spatial/inspect',{},await readFiles(list));
 if(mine!==session||!q('sInspect'))return;
 // The page keeps the picker's own handles and no bytes. The bytes are read from disk again when the
 // researcher confirms, and again if a refusal is corrected and tried once more, and the engine checks
 // each time that they are still the files the description names.
 intake={list,seen,mapId};
 const d=seen.declaration||{};
 q('sInspect').innerHTML=`<table class="sTable"><thead><tr><th>File</th><th>Read as</th></tr></thead><tbody>`
  +seen.files.map(fileRow).join('')+'</tbody></table>'
  +(seen.missing.length?`<div class="sWarn" style="margin-top:11px"><b>Still needed</b><ul class="sNote">`
    +seen.missing.map(m=>`<li>${safe(m)}</li>`).join('')+'</ul></div>':'')
  +`<h3 style="margin-top:14px">Confirm what these files are</h3>
    <p class="sNote">Helios does not infer a case, a lesion or a time point from a file. A sample from another
     lesion or another scan is never placed in this one, so these are the answers it checks every row against.</p>
    <div class="sTargets">
     ${['case','lesion','time_point','frame'].map(k=>`<label class="sTarget"><span class="tag" style="width:94px">`
      +safe({case:'Case',lesion:'Lesion',time_point:'Time point',frame:'Frame'}[k])
      +`</span><input id="sD_${k}" value="${safe(d[k]||'')}" placeholder="${k==='lesion'?'optional':'required'}"></label>`).join('')}
     <label class="sTarget"><span class="tag" style="width:94px">Segmentation</span>
      <select id="sD_mask">${seen.files.filter(f=>/\.nii(\.gz)?$/i.test(f.name)).map(f=>
        `<option value="${safe(f.name)}"${f.role==='segmentation'?' selected':''}>${safe(f.name)}</option>`).join('')}</select></label>
     <label class="sTarget"><span class="tag" style="width:94px">Tumour label</span>
      <input id="sD_label" value="${safe(d.surface_label??1)}" inputmode="numeric"></label>
    </div>
    ${d.origin==='synthetic'?`<p class="sNote" id="sDeclaredSynthetic" style="margin-top:10px"><span class="sPill">Synthetic</span>
      The description supplied with these files declares them invented. The review will say so throughout.</p>`:''}
    <div class="sControls" style="margin-top:12px"><button class="btn" id="sOpen">Open this review</button>
     <span class="small">${seen.ready?'':'A reviewed segmentation and the evidence are both required.'}</span></div>
    <div class="error" id="sError" role="alert" hidden></div>`;
 q('sOpen').onclick=()=>confirmOpen().catch(H.onSpatialFail);
}

async function confirmOpen(){
 const declared={case:q('sD_case').value.trim(),lesion:q('sD_lesion').value.trim()||null,
  time_point:q('sD_time_point').value.trim()||null,frame:q('sD_frame').value.trim(),
  mask_file:q('sD_mask').value,surface_label:Number(q('sD_label').value)||1};
 const sidecar=(intake.seen.declaration)||{};
 for(const k of ['grid','sform','files_sha256'])if(sidecar[k])declared[k]=sidecar[k];
 // Only a description can say a case is invented, and it is carried through unchanged. Without one the
 // files are research records, and an invented site among them is refused by the engine.
 if(sidecar.origin==='synthetic')declared.origin='synthetic';
 if(intake.mapId)declared.map_id=intake.mapId;
 const box=q('sError');if(box){box.hidden=true;box.textContent=''}
 const button=q('sOpen');button.disabled=true;
 try{
  let files;
  try{files=await readFiles(intake.list)}
  catch(e){throw new Error('One of the chosen files could not be read again. Choose the files once more.')}
  await openWith(files,declared,intake.mapId);
 }finally{if(q('sOpen'))q('sOpen').disabled=false}
}

async function openWith(files,declared,mapId){
 const t0=performance.now(),mine=session;
 const out=await H.call('/api/spatial/open',{declared,origin:declared.origin||'research'},
  files.map(f=>({name:f.name,buffer:f.buffer})));
 // Closed while the engine was still reading: the review is given straight back, and nothing is drawn.
 if(mine!==session){H.call('/api/spatial/close',{id:out.id}).catch(()=>{});return}
 state=out;state.openedIn=Math.round(performance.now()-t0);intake=null;
 measurement=state.measurements[0].field;
 baseline=(state.targets||[]).slice(0,3);savedBaseline=null;history=[];
 draft=baseline.slice();
 await shell();
}

async function example(){
 // The example is opened by the engine from the files shipped inside this build. The page fetches
 // nothing: by the time this view is open, it has already told the browser to refuse every connection.
 const t0=performance.now(),mine=session;
 const out=await H.call('/api/spatial/example',{});
 if(mine!==session){H.call('/api/spatial/close',{id:out.id}).catch(()=>{});return}
 state=out;state.openedIn=Math.round(performance.now()-t0);intake=null;
 measurement=state.measurements[0].field;
 baseline=(out.example.baseline||[]).slice();
 draft=(out.example.draft||[]).slice();
 savedBaseline={name:'As supplied with the example',ids:baseline.slice()};
 history=[];
 await shell();
}

// ------------------------------------------------------------------------------- the view itself
async function shell(){
 fallback=false;occlusionAt=-Infinity;occluded={};picked=null;mode='compare';replay=null;
 view={yaw:-0.62,pitch:0.34,zoom:1,opacity:1,surface:true,markers:true,smooth:false};
 q('sTitle').textContent=state.case+(state.lesion?' · '+state.lesion:'');
 const ownSynthetic=state.origin==='synthetic'&&!state.example;
 q('sSub').textContent=[state.frame,state.time_point,ownSynthetic?'synthetic case from your files':
  state.origin==='synthetic'?'synthetic example':'your records'].filter(Boolean).join(' · ');
 q('sHeadTools').innerHTML='<span class="sPill" id="sOriginPill"></span>'
  +'<button class="outline" data-act="spatialExport">Export this review</button>';
 q('sOriginPill').textContent=ownSynthetic?'Synthetic · your files':
  state.origin==='synthetic'?'Synthetic example':'Research records · this tab only';
 q('sBody').innerHTML=`<div class="sStage">
   <div class="sView" id="sView">
    <div class="sGrid"></div>
    <canvas id="sCanvas" width="760" height="760" tabindex="0" role="img"
     aria-label="The reviewed segmentation of this lesion, drawn from its voxels. Use the arrow keys to turn it."></canvas>
    <div class="sLabel"><b id="sViewTitle">Reviewed segmentation</b><span id="sViewSub"></span></div>
    <svg class="sAxes" width="94" height="58" viewBox="0 0 94 58" aria-hidden="true" id="sAxesArt"></svg>
    <div class="sHint" id="sViewHint"></div>
    <div class="sScale" id="sScale"></div>
    <div id="sPins"></div>
   </div>
   <div id="sSiteReadout" class="sSiteReadout" role="status" hidden></div>
   <div class="sControls" id="sViewTools"></div>
   <div class="sSlices" id="sSlices"></div>
  </div>
  <div class="sPanel" id="sPanel"></div>`;
 tools();
 startRenderer();
 buildSlices();
 const opened=state;
 await refreshEvidence();
 if(state!==opened)return;
 await loadSurface();
}

function tools(){
 q('sViewTools').innerHTML=`
  <div class="sShape" role="group" aria-label="Surface style">
   <button id="sSmooth" disabled aria-pressed="false">Smooth</button>
   <button id="sOriginal" disabled aria-pressed="false">Voxel faces</button>
  </div>
  <button class="outline" id="sReset">Reset view</button>
  <label><input type="checkbox" id="sSurface" checked> Surface</label>
  <label>Opacity <input type="range" id="sOpacity" min="25" max="100" value="100" aria-label="Surface opacity"></label>
  <label><input type="checkbox" id="sMarkers" checked> Markers</label>
  <label>Zoom <input type="range" id="sZoom" min="60" max="260" value="100" aria-label="Zoom"></label>
  <span class="small" id="sMeshNote"></span>`;
 q('sSmooth').onclick=()=>showSurface(true);
 q('sOriginal').onclick=()=>showSurface(false);
 q('sReset').onclick=()=>{view.yaw=-0.62;view.pitch=0.34;view.zoom=1;q('sZoom').value=100;paint()};
 q('sSurface').onchange=e=>{view.surface=e.target.checked;paint()};
 q('sMarkers').onchange=e=>{view.markers=e.target.checked;paint()};
 q('sOpacity').oninput=e=>{view.opacity=Number(e.target.value)/100;occlusionAt=-Infinity;paint()};
 q('sZoom').oninput=e=>{view.zoom=Number(e.target.value)/100;paint()};
}

// ---- the renderer ---------------------------------------------------------------------------------
// Display copy only. Match the four edges of each voxel face, never a triangle diagonal.
// The source arrays stay byte-identical. The engine alone owns geometry measurements and sites.
function displaySurface(m,spacing,frame){
 const n=m.pos.length/3;
 if(!m.exact||m.step!==1)return {reason:'The engine reduced this surface for display.'};
 if(m.triangles>320000)return {reason:'This mesh exceeds the 320,000 triangle smoothing budget.'};
 if(!n||n%4||m.idx.length!==n*1.5||m.nrm.length!==n*3||
    !(spacing?.length===3&&spacing.every(x=>Number.isFinite(x)&&x>0))||
    !m.span.every(x=>Number.isFinite(x)&&x>0))return {reason:'Unsupported surface layout.'};
 const minStep=Math.min(...spacing),gridError=Math.hypot(...m.span)/65535;
 if(gridError>minStep*0.10)return {reason:'Position resolution is too coarse.'};
 // Each packed 16-bit triple has a unique integer key. Do not weld close but distinct positions.
 const ids=new Uint32Array(n),points=new Map();
 for(let i=0;i<n;i++){
  const k=m.pos[3*i]*4294967296+m.pos[3*i+1]*65536+m.pos[3*i+2];
  if(!points.has(k))points.set(k,points.size);
  ids[i]=points.get(k);
 }
 const count=points.size, edges=new Map(),pin=new Uint8Array(count),degree=new Uint8Array(count);
 const next=i=>(i&~3)+((i+1)&3);
 const base=new Float64Array(count*3);
 // Corner-only and ambiguous edge contacts must not bridge two islands. A vertex's incident
 // faces should form a single ring. Leave any other junction in place and keep its flat normals.
 const ring=new Int32Array(n).fill(-1),first=new Int32Array(count).fill(-1);
 for(let i=0;i<n;i++){
  const a=ids[i],b=ids[next(i)];
  if(a===b)return {reason:'Collapsed face.'};
  degree[a]++;first[a]=i;
  for(let c=0;c<3;c++)base[3*a+c]=m.pos[3*i+c]*m.span[c]/65535;
  const key=Math.min(a,b)*count+Math.max(a,b),j=edges.get(key);
  if(j===undefined)edges.set(key,i);
  else if(j<0)pin[a]=pin[b]=1;
  else{
   // Pair directed corners regardless of the order used to wind a particular face.
   ring[i]=j;ring[j]=i;
   edges.set(key,-1);
  }
 }
 // Walk by following the physical winding so the next face always leaves via its other edge.
 const other=i=>(i&~3)+((i+3)&3);
 for(let i=0;i<count;i++){
  const start=first[i];let corner=start,steps=0,out=start;
  do{
   const mate=ring[out];
   if(mate<0){pin[i]=1;break}
   corner=ids[mate]===i?mate:next(mate);
   out=corner===mate?other(mate):corner;
   steps++;
  }while(corner!==start&&steps<=degree[i]);
  if(steps!==degree[i])pin[i]=1;
 }
 edges.clear();points.clear();
 // A run of single voxels joining two parts of a lesion is the one shape a relaxation all but erases:
 // every vertex on it is an outside corner, so all of them move inwards and a bridge one voxel across
 // is drawn as a thread. Where the frame is known, each face is put back on the original lattice and a
 // voxel that is a link in such a run keeps its corners exactly where the mask has them. Nothing is
 // added: this only decides which original corners are left alone.
 let held=0;
 if(frame&&frame.inverse?.length===9&&frame.origin?.length===3&&frame.low?.length===3){
  const I=frame.inverse,o=frame.origin,low=frame.low,open=new Map(),of=new Float64Array(n/4);
  const at=(i,r)=>{
   const x=low[0]+m.pos[3*i]*m.span[0]/65535-o[0],y=low[1]+m.pos[3*i+1]*m.span[1]/65535-o[1],
    z=low[2]+m.pos[3*i+2]*m.span[2]/65535-o[2];
   return Math.round(I[3*r]*x+I[3*r+1]*y+I[3*r+2]*z+0.5);
  };
  let known=true;
  for(let f=0;f<n&&known;f+=4){
   const c=[0,1,2].map(r=>[at(f,r),at(f+1,r),at(f+2,r),at(f+3,r)]);
   const flat=[0,1,2].filter(r=>c[r].every(v=>v===c[r][0]));
   if(flat.length!==1){known=false;break}
   const a=flat[0],out=I[3*a]*m.nrm[3*f]+I[3*a+1]*m.nrm[3*f+1]+I[3*a+2]*m.nrm[3*f+2];
   const cell=[0,1,2].map(r=>r===a?c[r][0]-(out>0?1:0):Math.min(...c[r]));
   if(!out||cell.some(v=>v<0||v>131071)){known=false;break}
   const key=cell[0]+131072*(cell[1]+131072*cell[2]);
   of[f/4]=key;open.set(key,(open.get(key)||0)|1<<(2*a+(out>0?1:0)));
  }
  // Open on two opposite pairs of faces and solid at both ends of the third axis: a straight link. A
  // staircase corner also has four open faces, but its two solid neighbours meet at a right angle,
  // and holding those would leave the smooth surface studded with single voxels.
  if(known)for(let f=0;f<n;f+=4){const faces=open.get(of[f/4]);
   if(faces===15||faces===51||faces===60)for(let i=f;i<f+4;i++)if(!pin[ids[i]]){pin[ids[i]]=1;held++}}
 }
 // Protect tiny components. The smoothed copy never drops faces or changes connectivity.
 const root=Uint32Array.from({length:count},(_,i)=>i),size=new Uint32Array(count).fill(1);
 const find=i=>{while(root[i]!==i){root[i]=root[root[i]];i=root[i]}return i};
 for(let i=0;i<n;i++){
  let a=find(ids[i]),b=find(ids[next(i)]);
  if(a!==b){if(size[a]<size[b])[a,b]=[b,a];root[b]=a;size[a]+=size[b]}
 }
 let free=0;
 for(let i=0;i<count;i++){if(size[find(i)]<96)pin[i]=1;if(!pin[i])free++}
 if(!free)return {reason:'Small or ambiguous components are kept in voxel view.'};
 const sums=new Float64Array(base.length);
 function mean(arr){
  sums.fill(0);
  for(let i=0;i<n;i++){
   const a=3*ids[i],b=3*ids[next(i)],d=3*ids[other(i)];
   for(let c=0;c<3;c++)sums[a+c]+=arr[b+c]+arr[d+c];
  }
  for(let i=0;i<count;i++)for(let c=0;c<3;c++)sums[3*i+c]/=degree[i]*2;
 }
 // Bounded relaxation in physical space. The limit is a rendering choice, not a claim
 // about the biological boundary. Quantize back onto the same grid and measure the shift.
 const v=base.slice(),bound=0.94*minStep;
 let maxShift=0;
 for(let pass=0;pass<10;pass++){
  mean(v);
  for(let i=0;i<count;i++)if(!pin[i]){
   const a=i*3;
   for(let c=a;c<a+3;c++)v[c]+=(sums[c]-v[c])*0.56;
   const len=Math.hypot(v[a]-base[a],v[a+1]-base[a+1],v[a+2]-base[a+2]);
   if(len>bound)for(let c=a;c<a+3;c++)v[c]=base[c]+(v[c]-base[c])*bound/len;
  }
 }
 for(let i=0;i<count;i++){
  const a=i*3;
  for(let c=0;c<3;c++)v[a+c]=Math.round(v[a+c]*65535/m.span[c])*m.span[c]/65535;
 }
 // If a stretched corner folds back, reduce the shift locally and recheck its neighbours.
 // Cross products are compared after quantization. Never release a newly inverted triangle.
 const faceDot=(a,b,d)=>{
  const x=v[b]-v[a],y=v[b+1]-v[a+1],z=v[b+2]-v[a+2],
   u=v[d]-v[a],w=v[d+1]-v[a+1],h=v[d+2]-v[a+2];
  const X=base[b]-base[a],Y=base[b+1]-base[a+1],Z=base[b+2]-base[a+2],
   U=base[d]-base[a],W=base[d+1]-base[a+1],H=base[d+2]-base[a+2];
  return (y*h-z*w)*(Y*H-Z*W)+(z*u-x*h)*(Z*U-X*H)+(x*w-y*u)*(X*W-Y*U);
 };
 for(let pass=0;;pass++){
  let altered=false;
  for(let t=0;t<m.idx.length;t+=3){
   const a=3*ids[m.idx[t]],b=3*ids[m.idx[t+1]],d=3*ids[m.idx[t+2]];
   if(faceDot(a,b,d)>0)continue;
   if(pass===12)return {reason:'The display copy would fold a triangle.'};
   for(const j of [a,b,d])for(let c=0;c<3;c++){
    const k=j+c;
    v[k]=Math.round((v[k]+base[k])*0.5*65535/m.span[c])*m.span[c]/65535;
   }
   altered=true;
  }
  if(!altered)break;
 }
 for(let a=0;a<v.length;a+=3)
  maxShift=Math.max(maxShift,Math.hypot(v[a]-base[a],v[a+1]-base[a+1],v[a+2]-base[a+2]));
 // Face area weighted normals in mm, then a light normal filter to suppress voxel banding.
 const normals=new Float64Array(v.length);
 function unit(){
  for(let i=0;i<normals.length;i+=3){
   const len=Math.hypot(normals[i],normals[i+1],normals[i+2])||1;
   for(let j=i;j<i+3;j++)normals[j]/=len;
  }
 }
 for(let t=0;t<m.idx.length;t+=3){
  const a=3*ids[m.idx[t]],b=3*ids[m.idx[t+1]],d=3*ids[m.idx[t+2]];
  const x=v[b]-v[a],y=v[b+1]-v[a+1],z=v[b+2]-v[a+2];
  const u=v[d]-v[a],w=v[d+1]-v[a+1],h=v[d+2]-v[a+2];
  const nx=y*h-z*w,ny=z*u-x*h,nz=x*w-y*u;
  for(let j=0;j<3;j++){
   const p=ids[m.idx[t+j]]*3;
   normals[p]+=nx;normals[p+1]+=ny;normals[p+2]+=nz;
  }
 }
 unit();
 for(let pass=0;pass<5;pass++){
  mean(normals);
  for(let j=0;j<normals.length;j++)normals[j]=0.35*normals[j]+0.65*sums[j];
  unit();
 }
 // Recess shading comes only from the local shape, never from an assay or texture.
 const spread=v.slice();
 for(let pass=0;pass<15;pass++){mean(spread);spread.set(sums)}
 const pos=new Uint16Array(m.pos.length),nrm=m.nrm.slice(),shade=new Uint8Array(n);
 for(let i=0;i<n;i++){
  const a=ids[i]*3;
  let bend=0;
  for(let c=0;c<3;c++){
   pos[3*i+c]=Math.round(v[a+c]*65535/m.span[c]);
   if(!pin[ids[i]]&&Math.hypot(normals[a],normals[a+1],normals[a+2])>0.5)
    nrm[3*i+c]=Math.round(127*normals[a+c]);
   bend+=normals[a+c]*(spread[a+c]-v[a+c]);
  }
  shade[i]=Math.round(255*Math.max(0.52,Math.min(1,0.945-0.42*bend/minStep)));
 }
 return {pos,nrm,shade,maxShift,protectedVertices:count-free,narrowVertices:held};
}
const VERT=`#version 300 es
in vec3 aPos; in vec3 aNormal; in float aShade;
uniform mat4 uProj; uniform mat3 uRot; uniform vec3 uLow; uniform vec3 uSpan; uniform vec3 uCentre;
out vec3 vN; out float vDepth; out float vShade;
void main(){
 vec3 world=uLow+aPos*uSpan-uCentre;
 vec3 eye=uRot*world;
 vN=normalize(uRot*aNormal);
 vDepth=eye.z;
 vShade=aShade;
 gl_Position=uProj*vec4(eye,1.0);
}`;
const FRAG=`#version 300 es
precision highp float;
in vec3 vN; in float vDepth; in float vShade;
uniform float uAlpha; uniform float uSmooth;
out vec4 colour;
void main(){
 vec3 n=normalize(vN);
 if(uSmooth<0.5){
  float key=max(dot(n,normalize(vec3(-0.35,0.55,0.75))),0.0);
  float fill=max(dot(n,normalize(vec3(0.6,-0.2,0.4))),0.0);
  float lit=0.30+0.62*key+0.22*fill;
  vec3 base=mix(vec3(0.42,0.33,0.78),vec3(0.70,0.62,0.98),clamp(lit,0.0,1.0));
  colour=vec4(base*clamp(lit,0.15,1.25)*uAlpha,uAlpha);
  return;
 }
 // A single illustrative material. No procedural texture or encoded tissue properties.
 vec3 key=normalize(vec3(-0.60,0.74,0.54)),eye=vec3(0.,0.,1.);
 float diffuse=clamp((dot(n,key)+0.32)/1.32,0.,1.);
 float bounce=pow(max(dot(n,normalize(vec3(0.66,-0.78,0.48))),0.),2.);
 float edge=pow(1.-clamp(n.z,0.,1.),2.5);
 float glint=max(0.,dot(n,normalize(key+eye)));
 float rim=pow(max(dot(n,normalize(vec3(0.86,0.44,-0.18))),0.),3.);
 vec3 layer=mix(vec3(.27,.065,.14),vec3(.92,.54,.48),diffuse);
 layer+=vec3(.09,.15,.14)*diffuse*diffuse;
 layer+=vec3(.20,.10,.13)*bounce+vec3(.44,.37,.44)*rim;
 layer+=vec3(.12,.08,.10)*edge;
 layer*=vShade;
 layer+=(.13*pow(glint,14.)+.18*pow(glint,94.))*vShade*vec3(.95,.88,.93);
 colour=vec4(clamp(layer,0.,1.)*uAlpha,uAlpha);
}`;
// Depth packed into two bytes of an ordinary 8-bit colour buffer. A float colour buffer would be
// tidier, but it is an optional extension and this has to work on the software renderer a researcher
// falls back to on a machine without a graphics card.
const DEPTH_FRAG=`#version 300 es
precision highp float;
in vec3 vN; in float vDepth;
out vec4 colour;
void main(){
 float z=clamp(gl_FragCoord.z,0.0,0.999999);
 float high=floor(z*255.0);
 float low=floor((z*255.0-high)*255.0);
 colour=vec4(high/255.0,low/255.0,0.0,1.0);
}`;

function compile(src,kind){const s=gl.createShader(kind);gl.shaderSource(s,src);gl.compileShader(s);
 if(!gl.getShaderParameter(s,gl.COMPILE_STATUS))throw new Error(gl.getShaderInfoLog(s));return s}
function link(vs,fs){const p=gl.createProgram();gl.attachShader(p,compile(vs,gl.VERTEX_SHADER));
 gl.attachShader(p,compile(fs,gl.FRAGMENT_SHADER));gl.linkProgram(p);
 if(!gl.getProgramParameter(p,gl.LINK_STATUS))throw new Error(gl.getProgramInfoLog(p));return p}

function startRenderer(){
 canvas=q('sCanvas');
 // The canvas keeps its alpha so the panel's own gradient shows behind the lesion rather than a flat black.
 try{gl=canvas.getContext('webgl2',{antialias:true,alpha:true,depth:true,
  powerPreference:'low-power'})}catch(e){gl=null}
 if(!gl){fallback=true;canvas.hidden=true;
  q('sView').insertAdjacentHTML('beforeend','<div class="sLabel" style="top:auto;bottom:46px;max-width:76%">'
   +'<b>3D graphics are not available in this browser</b><span>The linked slices and the evidence table below '
   +'show the same review. Nothing has been left out.</span></div>');
  return}
 try{program=link(VERT,FRAG)}catch(e){gl=null;fallback=true;canvas.hidden=true;return}
 gl.clearColor(0,0,0,0);
 gl.enable(gl.DEPTH_TEST);
 bindGestures();
}

function bindGestures(){
 let dragging=false,last=null;
 const move=(dx,dy)=>{view.yaw+=dx*0.0075;view.pitch=Math.max(-1.45,Math.min(1.45,view.pitch+dy*0.0075));paint()};
 canvas.addEventListener('pointerdown',e=>{dragging=true;last=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId)});
 canvas.addEventListener('pointermove',e=>{if(!dragging)return;move(e.clientX-last[0],e.clientY-last[1]);last=[e.clientX,e.clientY]});
 for(const ev of ['pointerup','pointercancel'])canvas.addEventListener(ev,()=>{dragging=false});
 canvas.addEventListener('wheel',e=>{e.preventDefault();
  view.zoom=Math.max(0.6,Math.min(2.6,view.zoom*(e.deltaY>0?0.92:1.08)));
  q('sZoom').value=Math.round(view.zoom*100);paint()},{passive:false});
 canvas.addEventListener('keydown',e=>{
  const step=0.12;
  if(e.key==='ArrowLeft')move(-step/0.0075,0);else if(e.key==='ArrowRight')move(step/0.0075,0);
  else if(e.key==='ArrowUp')move(0,-step/0.0075);else if(e.key==='ArrowDown')move(0,step/0.0075);
  else if(e.key==='Home'){view.yaw=-0.62;view.pitch=0.34;view.zoom=1;paint()}
  else if(e.key==='+'||e.key==='='){view.zoom=Math.min(2.6,view.zoom*1.1);paint()}
  else if(e.key==='-'){view.zoom=Math.max(0.6,view.zoom/1.1);paint()}
  else return;
  e.preventDefault();
 });
}

// Build once, off the UI thread. Only the anonymous display buffers and voxel spacing cross
// this boundary, without file names, evidence, sample positions or any network operation.
function prepareDisplay(source,spacing,frame){
 if(!source.exact||source.triangles>320000)return Promise.resolve(displaySurface(source,spacing,frame));
 return new Promise(resolve=>{
  let w,url,timeout,done=false;
  const finish=result=>{
   if(done)return;
   done=true;clearTimeout(timeout);if(w)w.terminate();if(url)URL.revokeObjectURL(url);
   if(cancelDisplay===abort)cancelDisplay=null;
   resolve(result);
  };
  const abort=()=>finish({reason:'Display preparation was interrupted.'});
  cancelDisplay=abort;
  try{
   const script="'use strict';\n"+displaySurface.toString()+
    '\nself.onmessage=e=>{const d=displaySurface(...e.data);self.postMessage(d,d.pos?[d.pos.buffer,d.nrm.buffer,d.shade.buffer]:[])}';
   url=URL.createObjectURL(new Blob([script],{type:'text/javascript'}));
   w=new Worker(url);
   w.onerror=e=>{e.preventDefault();abort()};
   w.onmessage=e=>finish(e.data);
   w.onmessageerror=abort;
   timeout=setTimeout(abort,8500);
   const {span,pos,nrm,idx,exact,step,triangles}=source;
   w.postMessage([{span,pos,nrm,idx,exact,step,triangles},spacing,frame]);
  }catch(e){abort()}
 });
}
function showSurface(smooth){
 if(!mesh)return;
 const d=mesh.display;
 view.smooth=!!(smooth&&d?.pos&&gl);
 const btn=q('sSmooth'),raw=q('sOriginal');
 btn.disabled=!d?.pos||!gl;raw.disabled=!gl;
 btn.setAttribute('aria-pressed',String(view.smooth));
 raw.setAttribute('aria-pressed',String(!view.smooth&&!!gl));
 raw.textContent=mesh.exact?'Voxel faces':'Reduced faces';
 q('sViewTitle').textContent=!gl?'Slice review':view.smooth?'Smooth · display only':
   mesh.exact?'Original voxel faces':'Reduced voxel faces';
 q('sMeshNote').textContent=!gl?'3D surface unavailable.':view.smooth?
   'Illustrative shading. Vertices shifted up to '+mm(d.maxShift,3)+' mm for display. Check boundaries on the original slices.':
   mesh.triangles.toLocaleString()+' triangles · '+mesh.attribution+(d?.reason?' · '+d.reason:'');
 if(gl)upload();
 occlusionAt=-Infinity;paint();
}

async function loadSurface(){
 if(!state)return;
 const t0=performance.now();
 const opened=state;
 const out=await H.call('/api/spatial/'+encodeURIComponent(state.id)+'/surface');
 if(state!==opened)return;
 const bytes=s=>{const bin=atob(s);const u=new Uint8Array(bin.length);for(let i=0;i<bin.length;i++)u[i]=bin.charCodeAt(i);return u};
 const pos=new Uint16Array(bytes(out.positions).buffer);
 const nrm=new Int8Array(bytes(out.normals).buffer);
 const raw=bytes(out.indices);
 const idx=out.index_bytes===2?new Uint16Array(raw.buffer):new Uint32Array(raw.buffer);
 const [low,high]=out.bounds_ras_mm;
 const source={...out,pos,nrm,idx,low,span:[high[0]-low[0],high[1]-low[1],high[2]-low[2]],
  centre:[(low[0]+high[0])/2,(low[1]+high[1])/2,(low[2]+high[2])/2],
  radius:Math.max(high[0]-low[0],high[1]-low[1],high[2]-low[2])/2,
  ms:Math.round(performance.now()-t0)};
 q('sViewSub').textContent=state.geometry.voxels.toLocaleString()+' voxels · '+mm(state.geometry.mL,2)+' mL';
 q('sMeshNote').textContent='Preparing surface…';
 // The transform is the engine's own, inverted here only to name each face's voxel. No voxel, file
 // name or position goes to the worker: three numbers of origin and nine of the inverse.
 const frame=(A=>{
  if(!A||A.length<3)return null;
  const [a,b,c]=[A[0],A[1],A[2]];
  const det=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
  if(!Number.isFinite(det)||!det)return null;
  return {low:source.low,origin:[a[3],b[3],c[3]],inverse:[
   (b[1]*c[2]-b[2]*c[1])/det,(a[2]*c[1]-a[1]*c[2])/det,(a[1]*b[2]-a[2]*b[1])/det,
   (b[2]*c[0]-b[0]*c[2])/det,(a[0]*c[2]-a[2]*c[0])/det,(a[2]*b[0]-a[0]*b[2])/det,
   (b[0]*c[1]-b[1]*c[0])/det,(a[1]*c[0]-a[0]*c[1])/det,(a[0]*b[1]-a[1]*b[0])/det]};
 })(state.mask.affine);
 const display=gl?await prepareDisplay(source,state.mask.spacing_mm,frame):null;
 if(state!==opened)return;
 mesh={...source,display,ms:Math.round(performance.now()-t0)};
 showSurface(true);
}

function upload(){
 for(const b of Object.values(buffers||{}))if(b?.buffer)gl.deleteBuffer(b.buffer);
 const data=view.smooth?mesh.display:mesh;
 const vbo=(data,size,type)=>{const b=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,b);
  gl.bufferData(gl.ARRAY_BUFFER,data,gl.STATIC_DRAW);return {buffer:b,size,type}};
 buffers={pos:vbo(data.pos,3,gl.UNSIGNED_SHORT),nrm:vbo(data.nrm,3,gl.BYTE),
  shade:data.shade?vbo(data.shade,1,gl.UNSIGNED_BYTE):null,
  idx:(()=>{const b=gl.createBuffer();gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,b);
   gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,mesh.idx,gl.STATIC_DRAW);
   return {buffer:b,count:mesh.idx.length,type:mesh.index_bytes===2?gl.UNSIGNED_SHORT:gl.UNSIGNED_INT}})()};
}

function rotation(){
 const cy=Math.cos(view.yaw),sy=Math.sin(view.yaw),cp=Math.cos(view.pitch),sp=Math.sin(view.pitch);
 // Column-major 3x3: yaw about the vertical axis, then pitch about the horizontal one.
 return new Float32Array([cy,sp*sy,-cp*sy, 0,cp,sp, sy,-sp*cy,cp*cy]);
}
// Keep millimetres isotropic even in a wide or narrow viewport.
function viewport(){
 const box=canvas?.getBoundingClientRect();
 const w=Math.max(1,box?.width||1),h=Math.max(1,box?.height||1);
 const r=(mesh?mesh.radius:40)*1.42/view.zoom;
 const pxPerMM=Math.min(w,h)/(2*r);
 return {w,h,rx:w/(2*pxPerMM),ry:h/(2*pxPerMM),pxPerMM};
}
function projection(){
 const r=(mesh?mesh.radius:40)*1.42/view.zoom;
 // Orthographic: a millimetre is the same length wherever it is on the screen, which is what makes the
 // scale bar truthful.
 const {rx,ry}=viewport();
 return new Float32Array([1/rx,0,0,0, 0,1/ry,0,0, 0,0,-1/(r*4),0, 0,0,0,1]);
}
function project(pointRAS){
 const R=rotation(),c=mesh?mesh.centre:[0,0,0];
 const w=[pointRAS[0]-c[0],pointRAS[1]-c[1],pointRAS[2]-c[2]];
 const e=[R[0]*w[0]+R[3]*w[1]+R[6]*w[2],R[1]*w[0]+R[4]*w[1]+R[7]*w[2],R[2]*w[0]+R[5]*w[1]+R[8]*w[2]];
 const r=(mesh?mesh.radius:40)*1.42/view.zoom;
 const {rx,ry}=viewport();
 return {x:(e[0]/rx*0.5+0.5),y:(0.5-e[1]/ry*0.5),z:e[2],depth:-e[2]/(r*4)*0.5+0.5};
}

function paint(){
 if(!shown()||document.hidden){return}
 needsDraw=true;
 if(frame)return;
 frame=requestAnimationFrame(()=>{frame=0;if(needsDraw){needsDraw=false;render()}});
}
function render(){
 if(!shown())return;
 if(gl&&mesh&&buffers){
  const dpr=Math.min(window.devicePixelRatio||1,2);
  const box=canvas.getBoundingClientRect();
  const w=Math.max(1,Math.round(box.width*dpr)),h=Math.max(1,Math.round(box.height*dpr));
  if(canvas.width!==w||canvas.height!==h){canvas.width=w;canvas.height=h}
  gl.viewport(0,0,canvas.width,canvas.height);
  gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
  if(view.surface)drawSurface(program,view.opacity);
 }
 placePins();
 scaleBar();
 axes();
}
function drawSurface(prog,alpha){
 gl.useProgram(prog);
 const attr=(name,b,normalize)=>{const loc=gl.getAttribLocation(prog,name);if(loc<0)return;
  gl.bindBuffer(gl.ARRAY_BUFFER,b.buffer);gl.enableVertexAttribArray(loc);
  gl.vertexAttribPointer(loc,b.size,b.type,normalize,0,0)};
 attr('aPos',buffers.pos,true);attr('aNormal',buffers.nrm,true);
 const shade=gl.getAttribLocation(prog,'aShade');
 if(buffers.shade)attr('aShade',buffers.shade,true);
 else if(shade>=0){gl.disableVertexAttribArray(shade);gl.vertexAttrib1f(shade,1)}
 const u=name=>gl.getUniformLocation(prog,name);
 gl.uniformMatrix4fv(u('uProj'),false,projection());
 gl.uniformMatrix3fv(u('uRot'),false,rotation());
 gl.uniform3fv(u('uLow'),new Float32Array(mesh.low));
 gl.uniform3fv(u('uSpan'),new Float32Array(mesh.span));
 gl.uniform3fv(u('uCentre'),new Float32Array(mesh.centre));
 if(u('uAlpha'))gl.uniform1f(u('uAlpha'),alpha);
 if(u('uSmooth'))gl.uniform1f(u('uSmooth'),view.smooth?1:0);
 // This transparent canvas already composites premultiplied colour against the viewer.
 // Keep depth writes on so rendering a translucent shell is independent of triangle order.
 gl.disable(gl.BLEND);gl.depthMask(true);
 gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,buffers.idx.buffer);
 gl.drawElements(gl.TRIANGLES,buffers.idx.count,buffers.idx.type,0);
 gl.depthMask(true);
}

// Which markers the surface hides. Read from a small depth pass rather than guessed, and only when the
// view has settled, so turning the lesion stays smooth.
function occlusion(){
 // Nothing is obscured when the surface is see-through: a marker under a 70% surface is visible, and
 // saying otherwise would be a worse answer than saying nothing.
 if(!gl||!mesh||!buffers||!view.surface||view.opacity<0.92)return {};
 if(!depthPass){
  try{
   const size=192;
   const tex=gl.createTexture();gl.bindTexture(gl.TEXTURE_2D,tex);
   gl.texImage2D(gl.TEXTURE_2D,0,gl.RGBA8,size,size,0,gl.RGBA,gl.UNSIGNED_BYTE,null);
   gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MIN_FILTER,gl.NEAREST);
   gl.texParameteri(gl.TEXTURE_2D,gl.TEXTURE_MAG_FILTER,gl.NEAREST);
   const rb=gl.createRenderbuffer();gl.bindRenderbuffer(gl.RENDERBUFFER,rb);
   gl.renderbufferStorage(gl.RENDERBUFFER,gl.DEPTH_COMPONENT16,size,size);
   const fb=gl.createFramebuffer();gl.bindFramebuffer(gl.FRAMEBUFFER,fb);
   gl.framebufferTexture2D(gl.FRAMEBUFFER,gl.COLOR_ATTACHMENT0,gl.TEXTURE_2D,tex,0);
   gl.framebufferRenderbuffer(gl.FRAMEBUFFER,gl.DEPTH_ATTACHMENT,gl.RENDERBUFFER,rb);
   const ok=gl.checkFramebufferStatus(gl.FRAMEBUFFER)===gl.FRAMEBUFFER_COMPLETE;
   gl.bindFramebuffer(gl.FRAMEBUFFER,null);
   if(!ok){depthPass={off:true};return {}}
   depthPass={fb,tex,rb,size,program:link(VERT,DEPTH_FRAG),pixels:new Uint8Array(size*size*4)};
  }catch(e){depthPass={off:true};return {}}
 }
 if(depthPass.off)return {};
 const {fb,size,pixels}=depthPass;
 gl.bindFramebuffer(gl.FRAMEBUFFER,fb);
 gl.viewport(0,0,size,size);
 gl.clearColor(1,1,0,1);gl.clear(gl.COLOR_BUFFER_BIT|gl.DEPTH_BUFFER_BIT);
 drawSurface(depthPass.program,1);
 gl.readPixels(0,0,size,size,gl.RGBA,gl.UNSIGNED_BYTE,pixels);
 gl.bindFramebuffer(gl.FRAMEBUFFER,null);
 gl.clearColor(0,0,0,0);
 const out={};
 for(const s of state.samples){
  const p=project(s.ras_mm);
  const px=Math.min(size-1,Math.max(0,Math.round(p.x*(size-1))));
  const py=Math.min(size-1,Math.max(0,Math.round((1-p.y)*(size-1))));
  const at=(py*size+px)*4;
  const front=(pixels[at]*255+pixels[at+1])/65025;
  // A point is behind the surface when the nearest triangle along this line of sight is closer to the
  // eye than the point is. The tolerance is about a third of a millimetre on the small fixture.
  out[s.specimen]=front<p.depth-0.002;
 }
 return out;
}

function placePins(){
 const host=q('sPins');if(!host)return;
 if(!view.markers||fallback||!mesh){host.innerHTML='';return}
 const rows=(evidence&&evidence.samples)||[];
 const now=performance.now();
 clearTimeout(settleTimer);
 if(now-occlusionAt>=140){occluded=occlusion();occlusionAt=now}
 else if(mesh&&gl)settleTimer=setTimeout(()=>{if(shown()&&state&&view.markers){occlusionAt=-Infinity;placePins()}},150);
 const focus=document.activeElement?.closest?.('#sPins .pin')?.dataset.specimen;
 host.innerHTML=rows.map((row,n)=>{
  const place=state.samples.find(s=>s.specimen===row.specimen);
  if(!place)return '';
  const p=project(place.ras_mm);
  const status=row.draft.status;
  const behind=occluded[row.specimen]?' behind':'';
  const tag=state.origin==='synthetic'&&/^SYNTH-S[0-9]{2}$/.test(row.specimen)?row.specimen.slice(-3):row.specimen;
  return `<button class="pin ${status}${behind}${rows.length<=4&&tag.length<=8?' short':''}${picked===row.specimen?' picked':''}" data-specimen="${safe(row.specimen)}"
   style="left:${(p.x*100).toFixed(3)}%;top:${(p.y*100).toFixed(3)}%"
   title="${safe(row.specimen)} · ${safe(WORD[status])}${behind?' · behind the surface':''}"
   aria-label="${safe(row.specimen)}, ${safe(WORD[status])}${behind?', behind the surface from here':''}">`
   +`<em>${GLYPH[status]}</em><span aria-hidden="true">${safe(tag)}</span></button>`;
 }).join('');
 for(const b of host.querySelectorAll('.pin')){
  b.onclick=()=>pick(b.dataset.specimen);
  if(focus===b.dataset.specimen)b.focus({preventScroll:true});
 }
}

function scaleBar(){
 const el=q('sScale');if(!el||!mesh)return;
 const {w,pxPerMM}=viewport();
 const budget=Math.min(w*0.22,108);
 const unit=10**Math.floor(Math.log10(budget/pxPerMM));
 const nice=[5,2,1].map(x=>x*unit).find(v=>v*pxPerMM<=budget+1e-6)||unit;
 el.innerHTML=`<i style="width:${(nice*pxPerMM).toFixed(2)}px"></i><span>${Number(nice.toPrecision(3))} mm</span>`;
}

function axes(){
 const art=q('sAxesArt');if(!art)return;
 const R=rotation();
 const dirs=[['R',[1,0,0]],['A',[0,1,0]],['S',[0,0,1]]];
 const o=[47,29];
 art.innerHTML=dirs.map(([letter,v])=>{
  const x=R[0]*v[0]+R[3]*v[1]+R[6]*v[2],y=R[1]*v[0]+R[4]*v[1]+R[7]*v[2];
  const tx=o[0]+x*20,ty=o[1]-y*20;
  return `<line x1="${o[0]}" y1="${o[1]}" x2="${tx}" y2="${ty}" stroke="#8e95bf" stroke-width="1.3"/>`
   +`<text x="${tx}" y="${ty}" dx="${x>=0?3:-3}" dy="${y>=0?-2:9}" fill="#cfd3ea" font-size="10.5"
      text-anchor="${x>=0?'start':'end'}">${letter}</text>`;
 }).join('');
 q('sViewHint').textContent='Drag or use arrows to rotate · '+state.mask.axis_directions;
}

// A point is never snapped to a display surface. These are the original RAS coordinates.
function siteReadout(){
 const el=q('sSiteReadout');if(!el)return;
 const site=state?.samples.find(s=>s.specimen===picked);
 el.hidden=!site;
 el.textContent=site?[site.specimen,site.location_kind.replace(/_/g,' '),
  'RAS ('+site.ras_mm.map(v=>mm(v,3)).join(', ')+') mm',site.file+' · row '+site.line].join('   /   '):'';
}

// ---- the linked slices -----------------------------------------------------------------------------
function buildSlices(){
 const host=q('sSlices');
 if(!state.has_image&&!state.geometry){host.innerHTML='';return}
 host.innerHTML=PLANES.map((plane,axis)=>{
  const view=state.slice_planes[axis],count=view.count;
  const start=state.samples.length?state.samples[0].voxel[view.grid_axis]:Math.floor(count/2);
  return `<div class="sSlice" data-axis="${axis}">
   <div class="sCap"><b>${plane[0].toUpperCase()+plane.slice(1)}</b><span id="sCap${axis}"></span></div>
   <div class="sFrame"><canvas id="sSlice${axis}" width="8" height="8"></canvas><div id="sDots${axis}"></div>
    <div class="sEdges" id="sEdges${axis}" aria-hidden="true"></div></div>
   <input type="range" id="sRange${axis}" min="0" max="${count-1}" value="${start}"
    aria-label="${plane} slice index">
   <div class="sCap"><span id="sOrigin${axis}"></span></div></div>`;
 }).join('');
 for(let axis=0;axis<3;axis++){
  const range=q('sRange'+axis);
  range.oninput=()=>loadSlice(axis,Number(range.value));
  loadSlice(axis,Number(range.value));
 }
}

const sliceRequests=[0,0,0];
async function loadSlice(axis,index){
 if(!state)return;
 const opened=state,token=++sliceRequests[axis];
 const out=await H.call('/api/spatial/'+encodeURIComponent(state.id)+'/slice',
  {axis:PLANES[axis],index,window:'robust'});
 if(state!==opened||sliceRequests[axis]!==token)return;
 slices[axis]=out;
 const cv=q('sSlice'+axis);if(!cv)return;
 cv.width=out.width;cv.height=out.height;
 cv.style.aspectRatio=(out.width*out.across_mm)+' / '+(out.height*out.up_mm);
 const ctx=cv.getContext('2d');
 const img=ctx.createImageData(out.width,out.height);
 const grey=atob(out.pixels),edge=atob(out.mask);
 for(let i=0;i<out.width*out.height;i++){
  const v=grey.charCodeAt(i),m=edge.charCodeAt(i);
  // The segmentation is drawn over the image as a light tint, not as a fill: the image underneath has
  // to stay readable, because that is what the boundary was drawn on.
  img.data[i*4]=m?Math.round(v*0.74+0.26*86):v;
  img.data[i*4+1]=m?Math.round(v*0.74+0.26*231):v;
  img.data[i*4+2]=m?Math.round(v*0.74+0.26*197):v;
  img.data[i*4+3]=255;
 }
 ctx.putImageData(img,0,0);
 // The index is the file's own, along whichever grid axis this view holds fixed. The letters on the
 // four edges come from the transform, so a file stored the other way round is still read correctly.
 q('sCap'+axis).textContent=out.index_letter+' = '+out.index;
 q('sEdges'+axis).innerHTML=['left','right','top','bottom'].map(e=>`<i class="${e}">${safe(out.edges[e])}</i>`).join('');
 q('sOrigin'+axis).textContent=out.across_axis+' across · '+out.up_axis+' up · origin '
  +out.origin_ras_mm.map(v=>mm(v,1)).join(', ')+' mm'
  +(out.tilt_deg>0.5?' · grid tilted '+mm(out.tilt_deg,1)+'° from the body axes':'');
 cv.setAttribute('aria-label',out.plane+' cross-section, '+out.index_letter+' = '+out.index+'. Left of the picture is '
  +out.edges.left+', right is '+out.edges.right+', top is '+out.edges.top+', bottom is '+out.edges.bottom+'.');
 slicePins(axis);
}

function slicePins(axis){
 const out=slices[axis],host=q('sDots'+axis);
 if(!out||!host)return;
 host.innerHTML=out.samples.map(s=>{
  const row=(evidence&&evidence.samples||[]).find(r=>r.specimen===s.specimen);
  const status=row?row.draft.status:'no';
  return `<div class="dot ${status}${s.on_this_plane?'':' away'}${picked===s.specimen?' picked':''}"
   style="left:${(s.x/out.width*100).toFixed(3)}%;top:${(s.y/out.height*100).toFixed(3)}%"
   title="${safe(s.specimen)}${s.on_this_plane?' on this plane':' '+s.slices_away+' slices away'}"></div>`;
 }).join('')
 // The selected site gets a crosshair in every plane, drawn through the position as it was recorded,
 // so the same place can be found on all three without reading a marker's colour.
 +out.samples.filter(s=>s.specimen===picked).map(s=>
   `<i class="hair h" style="top:${(s.y/out.height*100).toFixed(3)}%"></i>`
   +`<i class="hair v" style="left:${(s.x/out.width*100).toFixed(3)}%"></i>`
   +`<b class="here" style="left:${(s.x/out.width*100).toFixed(3)}%;top:${(s.y/out.height*100).toFixed(3)}%">${safe(s.specimen)}${
     s.on_this_plane?'':' · '+s.slices_away+' away'}</b>`).join('');
}

async function centreOn(specimen){
 const place=state.samples.find(s=>s.specimen===specimen);
 if(!place)return;
 await Promise.all([0,1,2].map(axis=>{
  const range=q('sRange'+axis);
  const at=place.voxel[state.slice_planes[axis].grid_axis];
  if(range){range.value=at;return loadSlice(axis,at)}
 }));
}

function pick(specimen){
 picked=picked===specimen?null:specimen;siteReadout();
 panel();paint();
 for(let axis=0;axis<3;axis++)slicePins(axis);
 if(picked)centreOn(picked).catch(()=>{});
}

// ---- the evidence panel ----------------------------------------------------------------------------
async function refreshEvidence(){
 if(!state)return;
 const t0=performance.now(),opened=state;
 const got=await H.call('/api/spatial/'+encodeURIComponent(state.id)+'/evidence',
  {baseline,draft,measurement});
 // An answer for a review that has since been closed or replaced is not shown over the one on screen.
 if(state!==opened)return;
 evidence=got;
 evidence.ms=Math.round(performance.now()-t0);
 panel();
 // The lesion has not moved: a different shortlist changes what the markers say, not where they are or
 // what the surface looks like. So the markers are re-placed and the surface is left on screen as it
 // is, which is both what the kit requires and the difference between an answer that lands in well
 // under a tenth of a second and one that waits on a full redraw of 33,000 triangles.
 if(shown()){placePins();slicePins(0);slicePins(1);slicePins(2)}
}

function counts(side){
 const c=evidence.counts[side];
 return `<div class="sNums">
  <div><b>${c.positive}</b><span>Positive of ${c.mapped} placed</span></div>
  <div><b>${c.unresolved+c.empty}</b><span>Unresolved or no record</span></div>
  <div><b>${c.unmapped+c.held_for_review}</b><span>Unmapped or held</span></div></div>`;
}

function stateCell(cell){
 return `<span class="glyph ${cell.status}" aria-hidden="true">${GLYPH[cell.status]}</span>`
  +`<span class="small">${safe(WORD[cell.status])}</span>`;
}

function panel(){
 const p=q('sPanel');if(!p||!evidence)return;
 const changed=new Set(evidence.changed.map(c=>c.specimen));
 const rows=[...evidence.samples,...evidence.held,...evidence.unmapped];
 p.innerHTML=`
 <div class="sModes" role="tablist" aria-label="What this review is showing">
  <button role="tab" class="sMode${mode==='compare'?' on':''}" data-mode="compare"
   aria-selected="${mode==='compare'}">Compare drafts
   <small>Evidence already in hand</small></button>
  <button role="tab" class="sMode${mode==='replay'?' on':''}" data-mode="replay"
   aria-selected="${mode==='replay'}">Replay observed results
   <small>What was measured afterwards</small></button>
 </div>
 ${mode==='replay'?replayPanel():''}
 <div class="sCard"${mode==='replay'?' hidden':''}>
  <div class="row"><h3>This lesion</h3><span class="sPill">${safe(state.mask.affine_source)}</span></div>
  <p class="sNote">${state.geometry.voxels.toLocaleString()} selected voxels ·
   <b>${mm(state.geometry.mL,2)} mL</b> (${mm(state.geometry.mm3,2)} mm³) ·
   voxel ${state.mask.spacing_mm.map(v=>mm(v,4)).join(' × ')} mm</p>
  <p class="sNote">${safe(state.geometry.how)}</p>
 </div>
 <div class="sCard"${mode==='replay'?' hidden':''}>
  <div class="row"><h3>Measurement</h3></div>
  <p class="sNote">One at a time. These are different experiments and Helios never pools them.</p>
  <div class="sControls" style="margin-top:9px">${state.measurements.map(m=>
   `<button class="sPill${m.field===measurement?' on':''}" data-measure="${safe(m.field)}">${safe(m.title)}</button>`).join('')}</div>
 </div>
 <div class="sCard"${mode==='replay'?' hidden':''}>
  <div class="row"><h3>Compare drafts</h3><span class="small">${evidence.ms} ms</span></div>
  <p class="sNote">Change one target and see which sampled places gain or lose supporting evidence. A
   selection is a choice of targets to review. It is not a biological result.</p>
  <div class="sTargets" id="sDraftRows"></div>
  <div class="sControls" style="margin-top:10px">
   <button class="outline" id="sSaveBaseline">Save as baseline</button>
   <button class="outline" id="sUndo"${history.length?'':' disabled'}>Undo</button>
   <button class="outline" id="sRevert"${savedBaseline?'':' disabled'}>Back to baseline</button>
  </div>
  ${savedBaseline?`<p class="sNote" style="margin-top:8px">Baseline: <b>${safe(savedBaseline.name)}</b> ·
    ${savedBaseline.ids.map(safe).join(', ')}</p>`:''}
  ${counts('draft')}
  ${evidence.changed.length?`<p class="sNote" style="margin-top:10px"><b>What changed</b></p>
   <ul class="sNote">${evidence.changed.map(c=>`<li><b>${safe(c.specimen)}</b> ${safe(WORD[c.from])} →
    ${safe(WORD[c.to])}${c.lost.length?' · lost '+c.lost.map(safe).join(', '):''}${c.gained.length?' · gained '+c.gained.map(safe).join(', '):''}</li>`).join('')}</ul>`
   :'<p class="sNote" style="margin-top:10px">No sampled specimen changes its answer between these two selections for this measurement.</p>'}
  ${(evidence.resupported||[]).length?`<p class="sNote" style="margin-top:8px"><b>Same answer, different target</b></p>
   <ul class="sNote">${evidence.resupported.map(c=>`<li><b>${safe(c.specimen)}</b> stays ${safe(WORD[c.to])}${c.lost.length?' · lost '+c.lost.map(safe).join(', '):''}${c.gained.length?' · gained '+c.gained.map(safe).join(', '):''}</li>`).join('')}</ul>`:''}
 </div>
 <div class="sCard"${mode==='replay'?' hidden':''}>
  <div class="row"><h3>At each sample</h3><span class="small">${rows.length} specimens</span></div>
  <table class="sTable"><thead><tr><th>Specimen</th><th>Baseline</th><th>Draft</th></tr></thead><tbody>
  ${rows.map(r=>{
   const place=state.samples.find(s=>s.specimen===r.specimen);
   const where=place?`voxel ${place.voxel.join(', ')}`:(r.placement==='unmapped'?'Unmapped · no position supplied'
    :'Held · '+(HELD[r.placement]||'for review'));
   return `<tr class="${picked===r.specimen?'picked ':''}${changed.has(r.specimen)?'changed':''}">
    <td><button class="specimen" data-specimen="${safe(r.specimen)}" title="${safe(r.why||'')}">
     <span class="glyph ${r.draft.status}" aria-hidden="true">${GLYPH[r.draft.status]}</span>
     <span>${safe(r.specimen)}<br><small>${safe(where)}</small></span></button></td>
    <td>${stateCell(r.baseline)}</td><td>${stateCell(r.draft)}</td></tr>`;
  }).join('')}
  </tbody></table>
  <div class="sLegend" style="margin-top:11px">
   <span><i style="background:#79e7c5"></i>${GLYPH.yes} Positive</span>
   <span><i style="background:#ebedf6"></i>${GLYPH.no} Negative</span>
   <span><i style="background:#fed087"></i>${GLYPH.open} Unresolved</span>
   <span><i style="background:transparent;border-style:dashed"></i>Behind the surface</span>
  </div>
 </div>
 <div class="sCard" id="sSources"${mode==='replay'?' hidden':''}><h3>Source</h3>
  <p class="sNote">Select a specimen to see every target behind its answer, with the file and row it came from.</p></div>
 <div class="sCard"><h3>What this view does not claim</h3>
  <ul class="sNote">${[...state.limits,...evidence.limits].map(l=>`<li>${safe(l)}</li>`).join('')}</ul>
  <p class="sNote">${safe(state.rule_text)}</p>
 </div>`;
 for(const b of p.querySelectorAll('[data-mode]'))b.onclick=()=>switchMode(b.dataset.mode);
 if(mode==='replay')return;
 for(const b of p.querySelectorAll('[data-measure]'))b.onclick=()=>{measurement=b.dataset.measure;refreshEvidence().catch(H.onSpatialFail)};
 for(const b of p.querySelectorAll('button.specimen'))b.onclick=()=>pick(b.dataset.specimen);
 q('sSaveBaseline').onclick=()=>{savedBaseline={name:'Saved '+new Date().toLocaleTimeString([],{timeStyle:'short'}),ids:draft.slice()};
  baseline=draft.slice();refreshEvidence().catch(H.onSpatialFail)};
 q('sUndo').onclick=()=>{const was=history.pop();if(was){draft=was;refreshEvidence().catch(H.onSpatialFail)}};
 q('sRevert').onclick=()=>{if(savedBaseline){history.push(draft.slice());draft=savedBaseline.ids.slice();
  refreshEvidence().catch(H.onSpatialFail)}};
 draftRows();
 if(picked)loadSources(picked).catch(()=>{});
}

// ---- the second mode ------------------------------------------------------------------------------
async function switchMode(next){
 mode=next;
 if(mode==='replay'&&!replay){
  try{replay=await H.call('/api/spatial/'+encodeURIComponent(state.id)+'/replay')}
  catch(e){replay={available:false,why:e.message,rows:[],missing_to_place:[],limits:[],
   placed_on_the_lesion:[]}}
 }
 panel();
}

function replayPanel(){
 const r=replay;
 if(!r)return '<div class="sCard"><p class="sNote">Reading\u2026</p></div>';
 const head=`<div class="sCard"><div class="row"><h3>Observed results</h3>
   ${r.available?`<span class="sPill on">${safe(r.study.kind==='retrospective'?'Retrospective study':'Released by this workspace')}</span>`:''}</div>
  <p class="sNote">What was actually measured for this case, shown where it was recorded. A measured
   result is a different kind of claim from a draft comparison, and Helios keeps the two apart.</p>`;
 if(!r.available)
  return head+`<div class="sWarn" style="margin-top:11px"><b>${safe(r.why)}</b>
    <p class="sNote" style="margin-top:6px">Results reach this view by one road only: freeze the
     shortlist for this case, export its coded manifest and blinded template, have the laboratory fill
     the template in, and read it back in the case view. Nothing else opens this mode.</p></div>
   ${missingCard()}</div>`;
 const c=r.counts;
 return head+`
  <p class="sNote" style="margin-top:9px">Read back ${safe(r.study.released||'')} ·
   version ${safe(r.study.version)} · ${safe((r.study.content_sha256||'').slice(0,12))}…
   ${r.study.reason?'· '+safe(r.study.reason):''}</p>
  <div class="sNums"><div><b>${c.tested}</b><span>Assayed of ${c.rows} rows</span></div>
   <div><b>${c.tumor}</b><span>From tumour tissue</span></div>
   <div><b>${c.blood+c.lymph_node}</b><span>From blood or a node</span></div></div>
  ${r.time_points.map(group=>`<h3 style="margin-top:14px">${safe({baseline:'Baseline',
    on_treatment:'On treatment',follow_up:'Follow-up',not_stated:'Time point not stated'}[group.time_point]
    ||group.time_point)}</h3>
   <table class="sTable"><thead><tr><th>Candidate</th><th>Result</th><th>Specimen</th><th>Assay</th></tr></thead>
   <tbody>${group.rows.map(row=>`<tr><td><b>${safe(row.candidate)}</b></td>
    <td>${row.tested?safe(row.call):'<span class="sPill">Not assayed</span>'}
     ${row.quality_flag&&row.quality_flag!=='ok'?'<br><small>'+safe(row.quality_flag)+'</small>':''}</td>
    <td>${safe((row.specimen_source||'').replace(/_/g,' '))}</td>
    <td>${safe(row.assay||'')}${row.assay_definition?'<br><small>'+safe(row.assay_definition)+'</small>':''}
     ${row.provenance?'<br><small>'+safe(row.provenance)+'</small>':''}</td></tr>`).join('')}</tbody></table>`).join('')}
  ${missingCard()}
  <p class="sNote" style="margin-top:12px"><b>What this does not say</b></p>
  <ul class="sNote">${r.limits.map(l=>`<li>${safe(l)}</li>`).join('')}</ul>
  </div>`;
}

function missingCard(){
 return `<div class="sWarn" style="margin-top:12px"><b>Why none of this is drawn on the lesion</b>
  <p class="sNote" style="margin-top:6px">An observed result records which candidate was assayed and
   what sort of specimen it came from. It does not record which of this case's sampled specimens the
   material came from, so there is no position to put it at. Helios will not choose one.</p>
  <p class="sNote" style="margin-top:6px">These are the fields a result would need before it could be
   shown at a place:</p>
  <ul class="sNote">${(replay.missing_to_place||[]).map(l=>`<li>${safe(l)}</li>`).join('')}</ul></div>`;
}

function draftRows(){
 const host=q('sDraftRows');if(!host)return;
 host.innerHTML=draft.map((id,n)=>{
  const moved=baseline[n]!==id;
  return `<div class="sTarget${moved?' swapped':''}"><span class="tag">Target ${n+1}</span>
   <select data-slot="${n}">${state.targets.map(t=>
    `<option value="${safe(t)}"${t===id?' selected':''}${draft.includes(t)&&t!==id?' disabled':''}>${safe(t)}</option>`).join('')}</select>
   ${moved?`<span class="tag">was ${safe(baseline[n]||'\u2014')}</span>`:''}</div>`;
 }).join('');
 for(const s of host.querySelectorAll('select'))s.onchange=()=>{
  history.push(draft.slice());
  draft=draft.slice();draft[Number(s.dataset.slot)]=s.value;
  refreshEvidence().catch(H.onSpatialFail);
 };
}

async function loadSources(specimen){
 const opened=state,field=measurement;
 const out=await H.call('/api/spatial/'+encodeURIComponent(state.id)+'/sources',{specimen,measurement});
 if(opened!==state||specimen!==picked||field!==measurement)return;
 const host=q('sSources');if(!host)return;
 const place=state.samples.find(s=>s.specimen===specimen);
 host.innerHTML=`<div class="row"><h3>${safe(specimen)}</h3><span class="small">${safe(out.title)}</span></div>
  ${place?`<p class="sNote">voxel ${place.voxel.join(', ')} · ${place.ras_mm.map(v=>mm(v,3)).join(', ')} mm ·
   from ${safe(place.file)} row ${place.line} · ${safe(place.placement.replace(/_/g,' '))}
   ${place.offset_mm!==null?'· '+mm(place.offset_mm,3)+' mm from the voxel centre':''}</p>`
   :`<p class="sNote" id="sNotPlaced">${(()=>{
      const h=[...evidence.held,...evidence.unmapped].find(r=>r.specimen===specimen)||{};
      const raw=(state.held||[]).find(r=>r.specimen===specimen);
      return '<b>Not placed.</b> '+safe(h.why||'This specimen has no reviewed position in this frame.')
       +(raw&&raw.given?' As written: '+raw.given.map(v=>safe(v)).join(', ')+'.':'')
       +(raw&&raw.file?' From '+safe(raw.file)+' row '+safe(raw.line)+'.':'')})()}</p>`}
  <table class="sTable sSources"><tbody>${out.targets.map(t=>
   `<tr><td><b>${safe(t.target)}</b>${draft.includes(t.target)?' <span class="sPill on">in the draft</span>':''}
     ${baseline.includes(t.target)&&!draft.includes(t.target)?' <span class="sPill">was in the baseline</span>':''}</td>
    <td>${safe(t.state_label)}<br><small>${safe(t.why||'')}</small></td>
    <td><small>${safe(t.source.name||'')}${t.source.row?' row '+t.source.row:''}</small></td></tr>`).join('')}
  </tbody></table>
  <p class="sNote">Evidence revision ${safe(out.revision||'')} · ${safe((out.digest||'').slice(0,12))}…</p>`;
}

// ---- export ----------------------------------------------------------------------------------------
function exportReview(){
 const csv=exportText();if(csv===null)return;
 H.download?.('Helios-spatial-review-'+state.case+'-'+new Date().toISOString().slice(0,10)+'.csv',
  csv,'text/csv;charset=utf-8');
}

// The text of the export, built apart from the saving of it so that an acceptance test can read exactly
// what leaves the application rather than something assembled to look like it.
function exportText(){
 if(!evidence)return null;
 const when=new Date().toISOString();
 const lines=[['Helios spatial review'],['exported',when],['case',state.case],['lesion',state.lesion||''],
  ['time point',state.time_point||''],['frame',state.frame],['origin',state.origin],
  ['segmentation',state.mask.name+' sha256 '+state.mask.sha256],
  ['transform',state.mask.affine_source],['axis directions',state.mask.axis_directions],
  ['selected voxels',state.geometry.voxels],['volume mm3',state.geometry.mm3],['volume mL',state.geometry.mL],
  ['measurement',evidence.measurement+' ('+evidence.title+')'],
  ['baseline',evidence.baseline.join(' | ')],['draft',evidence.draft.join(' | ')],[],
  ['specimen','placement','voxel i','voxel j','voxel k','x mm','y mm','z mm','baseline','draft','gained','lost',
   'position file','position row','why not placed']];
 const find=s=>state.samples.find(p=>p.specimen===s);
 for(const r of [...evidence.samples,...evidence.held,...evidence.unmapped]){
  const p=find(r.specimen),c=evidence.changed.find(x=>x.specimen===r.specimen)||{gained:[],lost:[]};
  lines.push([r.specimen,r.placement||'unmapped',...(p?p.voxel:['','','']),...(p?p.ras_mm:['','','']),
   WORD[r.baseline.status],WORD[r.draft.status],c.gained.join(' '),c.lost.join(' '),
   p?p.file:'',p?p.line:'',p?'':(r.why||'')]);
 }
 lines.push([],['The smooth 3D surface is a display only. Every number in this file comes from the original voxels and the positions as supplied.'],
  ['Counts are of sampled specimens, never of the volume of the lesion.'],
  ['Nothing is inferred for tissue that was not sampled.'],
  ['A selection in a draft is a choice of targets to review, not a biological label.'],
  [state.rule_text]);
 return lines.map(row=>row.map(v=>{const s=String(v??'');
  return /[",\n]/.test(s)?'"'+s.replace(/"/g,'""')+'"':s}).join(',')).join('\r\n');
}

// ---- lifecycle ---------------------------------------------------------------------------------------
document.addEventListener('visibilitychange',()=>{if(document.hidden)stop();else if(shown())paint()});
window.addEventListener('resize',()=>{if(shown())paint()});
document.addEventListener('keydown',e=>{if(e.key==='Escape'&&shown()&&!q('modal')?.open)closeView()});

H.onSpatialFail=err=>{
 const box=q('sError');
 const text=(err&&err.message)||'That could not be read.';
 if(box){box.textContent=text;box.hidden=false}
 else if(q('sBody'))q('sBody').insertAdjacentHTML('afterbegin',
  `<div class="sWarn" style="grid-column:1/-1">${safe(text)}</div>`);
};
window.HELIOS_SPATIAL={open:openSpatial,close:closeView,
 // What the acceptance tests read: the engine's own answers, not anything measured off the picture.
 state:()=>state,evidence:()=>evidence,mode:()=>mode,replay:()=>replay,setMode:switchMode,mesh:()=>mesh&&{triangles:mesh.triangles,exact:mesh.exact,
  displayMode:!gl?'slices':view.smooth?'smooth':mesh.exact?'voxel':'reduced',
  maxShiftMM:view.smooth?mesh.display.maxShift:0,
  attribution:mesh.attribution,bounds:mesh.bounds_ras_mm,ms:mesh.ms},
 slices:()=>slices,occluded:()=>occluded,fallback:()=>fallback,view:()=>Object.assign({},view),
 exportText,
 // Draws a frame and reads it straight back, so an acceptance test can prove the lesion reached the
 // screen rather than trusting that it was asked to. The canvas keeps no drawing buffer between
 // frames, which is why this draws and reads in the one call.
 painted:()=>{
  if(!gl||!mesh||!buffers)return null;
  render();
  const w=canvas.width,h=canvas.height,px=new Uint8Array(w*h*4);
  gl.readPixels(0,0,w,h,gl.RGBA,gl.UNSIGNED_BYTE,px);
  let lit=0;for(let i=3;i<px.length;i+=4)if(px[i]>8)lit++;
  return {lit,total:w*h};
 },
 // Whether the surface reached the screen at these places, each given as a fraction of the canvas from
 // its top left corner. The caller decides where to look: nothing here is projected on its behalf, so a
 // test can bring its own geometry and find out whether the picture agrees with it.
 litAt:points=>{
  if(!gl||!mesh||!buffers)return null;
  render();
  const w=canvas.width,h=canvas.height,px=new Uint8Array(4);
  return points.map(([fx,fy])=>{
   const x=Math.floor(fx*w),y=Math.floor((1-fy)*h);
   if(!(x>=0&&y>=0&&x<w&&y<h))return null;
   gl.readPixels(x,y,1,1,gl.RGBA,gl.UNSIGNED_BYTE,px);return px[3]>8;
  });
 },
 pick,setMeasurement:m=>{measurement=m;return refreshEvidence()},
 setDraft:ids=>{history.push(draft.slice());draft=ids.slice();return refreshEvidence()},
 swap:(out,into)=>{history.push(draft.slice());draft=draft.map(t=>t===out?into:t);return refreshEvidence()},
 undo:()=>{const was=history.pop();if(was){draft=was;return refreshEvidence()}return Promise.resolve()},
 draft:()=>draft.slice(),baseline:()=>baseline.slice()};
H.spatialActions={spatialOpen:openSpatial,spatialClose:closeView,spatialExport:exportReview};
})();
