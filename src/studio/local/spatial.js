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
const REDUCED=()=>window.matchMedia&&window.matchMedia('(prefers-reduced-motion: reduce)').matches;

let state=null;          // the open review, as the engine described it
let mesh=null;           // the display surface, decoded for the renderer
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
 layer().hidden=true;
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
  if(depthPass){gl.deleteFramebuffer(depthPass.fb);gl.deleteTexture(depthPass.tex);gl.deleteRenderbuffer(depthPass.rb);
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
 else draw(true);
}

function fileRow(f){
 const known={segmentation:'Reviewed segmentation',image:'Imaging volume',positions:'Sample positions',
  evidence:'Evidence table',declaration:'Reviewed description'};
 return `<tr><td><b>${safe(f.name)}</b><br><small>${(f.bytes/1024).toFixed(0)} kB · ${safe(f.sha256.slice(0,12))}…</small></td>`
  +`<td>${f.role?safe(known[f.role]||f.role):'<span class="sPill">Not read</span>'}<br><small>${safe(f.detail||'')}</small></td></tr>`;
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
 q('sPick').onclick=()=>q('sFiles').click();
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
 const files=await readFiles(list);
 // The bytes are handed over once for the look, and once more to open: the page keeps a copy for the
 // second hand-over only until the researcher confirms, and nothing is kept after that.
 const copies=files.map(f=>({name:f.name,buffer:f.buffer.slice(0)}));
 const seen=await H.call('/api/spatial/inspect',{},files);
 intake={files:copies,seen,mapId};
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
 if(intake.mapId)declared.map_id=intake.mapId;
 await openWith(intake.files,declared,intake.mapId);
}

async function openWith(files,declared,mapId){
 const t0=performance.now();
 const out=await H.call('/api/spatial/open',{declared,origin:declared.origin||'research'},
  files.map(f=>({name:f.name,buffer:f.buffer})));
 state=out;state.openedIn=Math.round(performance.now()-t0);intake=null;
 measurement=state.measurements[0].field;
 baseline=(state.targets||[]).slice(0,3);savedBaseline=null;history=[];
 draft=baseline.slice();
 await shell();
}

async function example(){
 // The example is opened by the engine from the files shipped inside this build. The page fetches
 // nothing: by the time this view is open, it has already told the browser to refuse every connection.
 const t0=performance.now();
 const out=await H.call('/api/spatial/example',{});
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
 q('sTitle').textContent=state.case+(state.lesion?' · '+state.lesion:'');
 q('sSub').textContent=[state.frame,state.time_point,state.origin==='synthetic'?'synthetic example':'your records']
  .filter(Boolean).join(' · ');
 q('sHeadTools').innerHTML='<span class="sPill" id="sOriginPill"></span>'
  +'<button class="outline" data-act="spatialExport">Export this review</button>';
 q('sOriginPill').textContent=state.origin==='synthetic'?'Synthetic example':'Research records · this tab only';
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
   <div class="sControls" id="sViewTools"></div>
   <div class="sSlices" id="sSlices"></div>
  </div>
  <div class="sPanel" id="sPanel"></div>`;
 tools();
 startRenderer();
 buildSlices();
 await refreshEvidence();
 await loadSurface();
}

function tools(){
 q('sViewTools').innerHTML=`
  <button class="outline" id="sReset">Reset view</button>
  <label><input type="checkbox" id="sSurface" checked> Surface</label>
  <label>Opacity <input type="range" id="sOpacity" min="25" max="100" value="100" aria-label="Surface opacity"></label>
  <label><input type="checkbox" id="sMarkers" checked> Markers</label>
  <label>Zoom <input type="range" id="sZoom" min="60" max="260" value="100" aria-label="Zoom"></label>
  <span class="small" id="sMeshNote"></span>`;
 q('sReset').onclick=()=>{view.yaw=-0.62;view.pitch=0.34;view.zoom=1;q('sZoom').value=100;paint()};
 q('sSurface').onchange=e=>{view.surface=e.target.checked;paint()};
 q('sMarkers').onchange=e=>{view.markers=e.target.checked;paint()};
 q('sOpacity').oninput=e=>{view.opacity=Number(e.target.value)/100;paint()};
 q('sZoom').oninput=e=>{view.zoom=Number(e.target.value)/100;paint()};
}

// ---- the renderer ---------------------------------------------------------------------------------
const VERT=`#version 300 es
in vec3 aPos; in vec3 aNormal;
uniform mat4 uProj; uniform mat3 uRot; uniform vec3 uLow; uniform vec3 uSpan; uniform vec3 uCentre;
out vec3 vN; out float vDepth;
void main(){
 vec3 world=uLow+aPos*uSpan-uCentre;
 vec3 eye=uRot*world;
 vN=normalize(uRot*aNormal);
 vDepth=eye.z;
 gl_Position=uProj*vec4(eye,1.0);
}`;
const FRAG=`#version 300 es
precision highp float;
in vec3 vN; in float vDepth;
uniform float uAlpha; uniform float uRange;
out vec4 colour;
void main(){
 vec3 n=normalize(vN);
 // Flat scientific shading: one key light, one fill, a little ambient. No specular highlight, because a
 // highlight reads as wet tissue and this is a segmentation, not a photograph.
 float key=max(dot(n,normalize(vec3(-0.35,0.55,0.75))),0.0);
 float fill=max(dot(n,normalize(vec3(0.6,-0.2,0.4))),0.0);
 float lit=0.30+0.62*key+0.22*fill;
 vec3 base=mix(vec3(0.42,0.33,0.78),vec3(0.70,0.62,0.98),clamp(lit,0.0,1.0));
 // Premultiplied, because the canvas keeps its alpha and the browser composites it that way.
 colour=vec4(base*clamp(lit,0.15,1.25)*uAlpha,uAlpha);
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

async function loadSurface(){
 if(!state)return;
 const t0=performance.now();
 const out=await H.call('/api/spatial/'+encodeURIComponent(state.id)+'/surface');
 const bytes=s=>{const bin=atob(s);const u=new Uint8Array(bin.length);for(let i=0;i<bin.length;i++)u[i]=bin.charCodeAt(i);return u};
 const pos=new Uint16Array(bytes(out.positions).buffer);
 const nrm=new Int8Array(bytes(out.normals).buffer);
 const raw=bytes(out.indices);
 const idx=out.index_bytes===2?new Uint16Array(raw.buffer):new Uint32Array(raw.buffer);
 const [low,high]=out.bounds_ras_mm;
 mesh={...out,pos,nrm,idx,low,span:[high[0]-low[0],high[1]-low[1],high[2]-low[2]],
  centre:[(low[0]+high[0])/2,(low[1]+high[1])/2,(low[2]+high[2])/2],
  radius:Math.max(high[0]-low[0],high[1]-low[1],high[2]-low[2])/2,
  ms:Math.round(performance.now()-t0)};
 q('sMeshNote').textContent=out.triangles.toLocaleString()+' triangles · '+out.attribution;
 q('sViewSub').textContent=state.geometry.voxels.toLocaleString()+' voxels · '+mm(state.geometry.mL,2)+' mL';
 if(gl)upload();
 paint();
}

function upload(){
 const vbo=(data,size,type)=>{const b=gl.createBuffer();gl.bindBuffer(gl.ARRAY_BUFFER,b);
  gl.bufferData(gl.ARRAY_BUFFER,data,gl.STATIC_DRAW);return {buffer:b,size,type}};
 buffers={pos:vbo(mesh.pos,3,gl.UNSIGNED_SHORT),nrm:vbo(mesh.nrm,3,gl.BYTE),
  idx:(()=>{const b=gl.createBuffer();gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER,b);
   gl.bufferData(gl.ELEMENT_ARRAY_BUFFER,mesh.idx,gl.STATIC_DRAW);
   return {buffer:b,count:mesh.idx.length,type:mesh.index_bytes===2?gl.UNSIGNED_SHORT:gl.UNSIGNED_INT}})()};
}

function rotation(){
 const cy=Math.cos(view.yaw),sy=Math.sin(view.yaw),cp=Math.cos(view.pitch),sp=Math.sin(view.pitch);
 // Column-major 3x3: yaw about the vertical axis, then pitch about the horizontal one.
 return new Float32Array([cy,sp*sy,-cp*sy, 0,cp,sp, sy,-sp*cy,cp*cy]);
}
function projection(){
 const r=(mesh?mesh.radius:40)*1.42/view.zoom;
 // Orthographic: a millimetre is the same length wherever it is on the screen, which is what makes the
 // scale bar truthful.
 return new Float32Array([1/r,0,0,0, 0,1/r,0,0, 0,0,-1/(r*4),0, 0,0,0,1]);
}
function project(pointRAS){
 const R=rotation(),c=mesh?mesh.centre:[0,0,0];
 const w=[pointRAS[0]-c[0],pointRAS[1]-c[1],pointRAS[2]-c[2]];
 const e=[R[0]*w[0]+R[3]*w[1]+R[6]*w[2],R[1]*w[0]+R[4]*w[1]+R[7]*w[2],R[2]*w[0]+R[5]*w[1]+R[8]*w[2]];
 const r=(mesh?mesh.radius:40)*1.42/view.zoom;
 return {x:(e[0]/r*0.5+0.5),y:(0.5-e[1]/r*0.5),z:e[2],depth:-e[2]/(r*4)*0.5+0.5};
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
 const u=name=>gl.getUniformLocation(prog,name);
 gl.uniformMatrix4fv(u('uProj'),false,projection());
 gl.uniformMatrix3fv(u('uRot'),false,rotation());
 gl.uniform3fv(u('uLow'),new Float32Array(mesh.low));
 gl.uniform3fv(u('uSpan'),new Float32Array(mesh.span));
 gl.uniform3fv(u('uCentre'),new Float32Array(mesh.centre));
 if(u('uAlpha'))gl.uniform1f(u('uAlpha'),alpha);
 if(alpha<1){gl.enable(gl.BLEND);gl.blendFunc(gl.ONE,gl.ONE_MINUS_SRC_ALPHA);gl.depthMask(false)}
 else{gl.disable(gl.BLEND);gl.depthMask(true)}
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
 if(!view.markers||fallback){host.innerHTML='';return}
 const rows=(evidence&&evidence.samples)||[];
 const now=performance.now();
 if(now-occlusionAt>140){occluded=occlusion();occlusionAt=now}
 host.innerHTML=rows.map((row,n)=>{
  const place=state.samples.find(s=>s.specimen===row.specimen);
  if(!place)return '';
  const p=project(place.ras_mm);
  const status=row.draft.status;
  const behind=occluded[row.specimen]?' behind':'';
  return `<button class="pin ${status}${behind}${picked===row.specimen?' picked':''}" data-specimen="${safe(row.specimen)}"
   style="left:${(p.x*100).toFixed(3)}%;top:${(p.y*100).toFixed(3)}%"
   title="${safe(row.specimen)} · ${safe(WORD[status])}${behind?' · behind the surface':''}"
   aria-label="${safe(row.specimen)}, ${safe(WORD[status])}${behind?', behind the surface from here':''}">`
   +`<em>${GLYPH[status]}</em></button>`;
 }).join('');
 for(const b of host.querySelectorAll('.pin'))b.onclick=()=>pick(b.dataset.specimen);
}

function scaleBar(){
 const el=q('sScale');if(!el||!mesh)return;
 const r=mesh.radius*1.42/view.zoom;                     // half the picture, in millimetres
 const across=2*r;
 const nice=[1,2,5,10,20,50,100].find(v=>v>=across/5)||100;
 el.innerHTML=`<i style="width:${(nice/across*100).toFixed(2)}%"></i><span>${nice} mm</span>`;
 el.firstChild.style.width=(nice/across*260).toFixed(1)+'px';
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
 q('sViewHint').textContent='Drag or use the arrow keys to turn · '+state.mask.axis_directions
  +' · right is the patient\u2019s '+(state.mask.axis_directions[0]==='R'?'right':'left')+' along the first grid axis';
}

// ---- the linked slices -----------------------------------------------------------------------------
function buildSlices(){
 const host=q('sSlices');
 if(!state.has_image&&!state.geometry){host.innerHTML='';return}
 host.innerHTML=PLANES.map((plane,axis)=>{
  const count=state.slice_planes[axis].count;
  const start=state.samples.length?state.samples[0].voxel[axis]:Math.floor(count/2);
  return `<div class="sSlice" data-axis="${axis}">
   <div class="sCap"><b>${plane[0].toUpperCase()+plane.slice(1)}</b><span id="sCap${axis}"></span></div>
   <div class="sFrame"><canvas id="sSlice${axis}" width="8" height="8"></canvas><div id="sDots${axis}"></div></div>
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

async function loadSlice(axis,index){
 if(!state)return;
 const out=await H.call('/api/spatial/'+encodeURIComponent(state.id)+'/slice',
  {axis:PLANES[axis],index,window:'robust'});
 slices[axis]=out;
 const cv=q('sSlice'+axis);if(!cv)return;
 cv.width=out.width;cv.height=out.height;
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
 q('sCap'+axis).textContent=out.plane==='axial'?('k = '+out.index):(out.plane==='coronal'?('j = '+out.index):('i = '+out.index));
 q('sOrigin'+axis).textContent=out.across_axis+' across · '+out.up_axis+' up · origin '
  +out.origin_ras_mm.map(v=>mm(v,1)).join(', ')+' mm';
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
 }).join('');
}

async function centreOn(specimen){
 const place=state.samples.find(s=>s.specimen===specimen);
 if(!place)return;
 for(let axis=0;axis<3;axis++){
  const range=q('sRange'+axis);
  if(range){range.value=place.voxel[axis];await loadSlice(axis,place.voxel[axis])}
 }
}

function pick(specimen){
 picked=picked===specimen?null:specimen;
 panel();paint();
 for(let axis=0;axis<3;axis++)slicePins(axis);
 if(picked)centreOn(picked).catch(()=>{});
 if(picked)loadSources(picked).catch(()=>{});
}

// ---- the evidence panel ----------------------------------------------------------------------------
async function refreshEvidence(){
 const t0=performance.now();
 evidence=await H.call('/api/spatial/'+encodeURIComponent(state.id)+'/evidence',
  {baseline,draft,measurement});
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
   const where=place?`voxel ${place.voxel.join(', ')}`:(r.placement==='unmapped'?'Unmapped':'Held for review');
   return `<tr class="${picked===r.specimen?'picked ':''}${changed.has(r.specimen)?'changed':''}">
    <td><button class="specimen" data-specimen="${safe(r.specimen)}">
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
 const out=await H.call('/api/spatial/'+encodeURIComponent(state.id)+'/sources',{specimen,measurement});
 const host=q('sSources');if(!host)return;
 const place=state.samples.find(s=>s.specimen===specimen);
 host.innerHTML=`<div class="row"><h3>${safe(specimen)}</h3><span class="small">${safe(out.title)}</span></div>
  ${place?`<p class="sNote">voxel ${place.voxel.join(', ')} · ${place.ras_mm.map(v=>mm(v,3)).join(', ')} mm ·
   from ${safe(place.file)} row ${place.line} · ${safe(place.placement.replace(/_/g,' '))}
   ${place.offset_mm!==null?'· '+mm(place.offset_mm,3)+' mm from the voxel centre':''}</p>`
   :'<p class="sNote">This specimen has no reviewed position in this frame.</p>'}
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
   'position file','position row']];
 const find=s=>state.samples.find(p=>p.specimen===s);
 for(const r of [...evidence.samples,...evidence.held,...evidence.unmapped]){
  const p=find(r.specimen),c=evidence.changed.find(x=>x.specimen===r.specimen)||{gained:[],lost:[]};
  lines.push([r.specimen,r.placement||'unmapped',...(p?p.voxel:['','','']),...(p?p.ras_mm:['','','']),
   WORD[r.baseline.status],WORD[r.draft.status],c.gained.join(' '),c.lost.join(' '),
   p?p.file:'',p?p.line:'']);
 }
 lines.push([],['Counts are of sampled specimens, never of the volume of the lesion.'],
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
 pick,setMeasurement:m=>{measurement=m;return refreshEvidence()},
 setDraft:ids=>{history.push(draft.slice());draft=ids.slice();return refreshEvidence()},
 swap:(out,into)=>{history.push(draft.slice());draft=draft.map(t=>t===out?into:t);return refreshEvidence()},
 undo:()=>{const was=history.pop();if(was){draft=was;return refreshEvidence()}return Promise.resolve()},
 draft:()=>draft.slice(),baseline:()=>baseline.slice()};
H.spatialActions={spatialOpen:openSpatial,spatialClose:closeView,spatialExport:exportReview};
})();
