// The smooth display, checked on a lesion built to be awkward for it. Run in a NumPy-enabled checkout:
//   node tests/check_spatial_surface_case.cjs [python] [directory made by make_spatial_acceptance_case.py]
// It loads the same routine Studio runs, hands it the engine's own surface of SYNTH-417, and compares
// what comes back with a reference worked out in tests/make_spatial_acceptance_case.py without Helios.
'use strict';
const fs=require('node:fs'),os=require('node:os'),path=require('node:path'),assert=require('node:assert/strict');
const {execFileSync}=require('node:child_process');
const root=path.resolve(__dirname,'..'),py=process.argv[2]||'python';
let dir=process.argv[3];
if(!dir){
 dir=fs.mkdtempSync(path.join(os.tmpdir(),'helios-acceptance-'));
 execFileSync(py,['-I',path.join(root,'tests','make_spatial_acceptance_case.py'),dir],{encoding:'utf8'});
}
const program=fs.readFileSync(path.join(root,'src','studio','local','spatial.js'),'utf8');
function section(start,end){
 const i=program.indexOf(start),j=program.indexOf(end,i+1);
 assert.ok(i>=0&&j>i);
 return program.slice(i,j);
}
const display=new Function(section('function displaySurface(','const VERT=')+';return displaySurface')();
const engine=JSON.parse(execFileSync(py,['-I','-c',`
import sys, json, pathlib
sys.path.insert(0, 'src')
from spatial_review import SpatialStore
root = pathlib.Path(sys.argv[1]) / 'files'
files = [{'name': p.name, 'bytes': p.read_bytes()} for p in sorted(root.iterdir()) if p.suffix != '.json']
store = SpatialStore()
case = store.accept(files, json.loads((root / 'ACC-case.json').read_text()))
example = store.example()
print(json.dumps(dict(case=case, source=store.surface(case['id']),
                      example=dict(case=example, source=store.surface(example['id'])))))
`,dir],{cwd:root,maxBuffer:256e6,encoding:'utf8'}));
const want=JSON.parse(fs.readFileSync(path.join(dir,'reference','expected.json'),'utf8'));

function load(source,mask){
 const m=source,unpack=(key,T)=>new T(Uint8Array.from(Buffer.from(m[key],'base64')).buffer);
 m.pos=unpack('positions',Uint16Array);m.nrm=unpack('normals',Int8Array);
 m.idx=unpack('indices',m.index_bytes===2?Uint16Array:Uint32Array);
 m.low=m.bounds_ras_mm[0];m.span=m.bounds_ras_mm[1].map((x,i)=>x-m.low[i]);
 const [a,b,c]=mask.affine;
 const det=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0]);
 const frame={low:m.low,origin:[a[3],b[3],c[3]],inverse:[
  (b[1]*c[2]-b[2]*c[1])/det,(a[2]*c[1]-a[1]*c[2])/det,(a[1]*b[2]-a[2]*b[1])/det,
  (b[2]*c[0]-b[0]*c[2])/det,(a[0]*c[2]-a[2]*c[0])/det,(a[2]*b[0]-a[0]*b[2])/det,
  (b[0]*c[1]-b[1]*c[0])/det,(a[1]*c[0]-a[0]*c[1])/det,(a[0]*b[1]-a[1]*b[0])/det]};
 return {m,frame,spacing:mask.spacing_mm};
}
const {m,frame,spacing}=load(engine.source,engine.case.mask);
const sub=(p,q)=>p.map((v,i)=>v-q[i]),dot=(a,b)=>a[0]*b[0]+a[1]*b[1]+a[2]*b[2];
const xyz=(arr,i)=>[0,1,2].map(c=>m.low[c]+m.span[c]*arr[3*i+c]/65535);
const normal=(p,i)=>{const a=xyz(p,m.idx[i]),u=sub(xyz(p,m.idx[i+1]),a),v=sub(xyz(p,m.idx[i+2]),a);
 return [u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]]};

// ---- the engine and the reference describe the same lesion -----------------------------------------
const facts=engine.case.geometry;
assert.equal(facts.voxels,want.voxels);
assert.ok(Math.abs(facts.mL-want.mL)/want.mL<1e-6,'volume '+facts.mL+' against '+want.mL);
assert.equal(engine.case.mask.axis_directions,want.axis_directions);
assert.equal(engine.case.mask.handedness,'left-handed');
assert.equal(m.exact,true);assert.equal(m.step,1);
assert.equal(m.triangles,2*want.open_faces,'an exact surface has two triangles for every open voxel face');
for(let c=0;c<3;c++)for(const end of [0,1])
 assert.ok(Math.abs(m.bounds_ras_mm[end][c]-want.bounds_ras_mm[end][c])<1e-4,'the surface box is the box of the voxels');
// The stored winding has to agree with the stored normal on a mirrored grid, or lighting turns inside out.
for(let i=0;i<m.idx.length;i+=3)
 assert.ok(dot(normal(m.pos,i),[0,1,2].map(c=>m.nrm[3*m.idx[i]+c]))>0,'winding against its normal at '+i/3);

// ---- the display copy ---------------------------------------------------------------------------------
const before=[m.pos.slice(),m.nrm.slice(),m.idx.slice()];
const d=display(m,spacing,frame);
assert.ok(d.pos,d.reason);
assert.deepEqual([m.pos,m.nrm,m.idx],before,'the engine arrays are not touched');
assert.deepEqual(display(m,spacing,frame),d,'the same input gives the same display');
assert.ok(d.maxShift>0&&d.maxShift<Math.min(...spacing),'shift '+d.maxShift);
let measured=0;
for(let i=0;i<m.vertices;i++)measured=Math.max(measured,Math.hypot(...sub(xyz(d.pos,i),xyz(m.pos,i))));
assert.ok(Math.abs(measured-d.maxShift)<1e-8,'the reported shift is the measured one');
for(let i=0;i<m.idx.length;i+=3)
 assert.ok(dot(normal(m.pos,i),normal(d.pos,i))>0,'triangle turned over or collapsed at '+i/3);

// ---- what must not be softened ------------------------------------------------------------------------
const A=want.affine,ras=(i,j,k)=>[0,1,2].map(r=>A[r][0]*i+A[r][1]*j+A[r][2]*k+A[r][3]);
const index=new Map();
for(let v=0;v<m.vertices;v++){const key=[0,1,2].map(c=>m.pos[3*v+c]).join(',');
 if(!index.has(key))index.set(key,[]);index.get(key).push(v)}
const packed=p=>[0,1,2].map(c=>Math.round((p[c]-m.low[c])*65535/m.span[c])).join(',');
function corners(cells,copy){
 const out=[];
 for(const [ci,cj,ck] of cells)for(const di of [-.5,.5])for(const dj of [-.5,.5])for(const dk of [-.5,.5]){
  const hit=index.get(packed(ras(ci+di,cj+dj,ck+dk)));
  assert.ok(hit,'a corner of a voxel that should be on the surface is missing from it');
  for(const v of hit)out.push({from:xyz(m.pos,v),to:xyz(copy.pos,v)});
 }
 return out;
}
const worst=list=>Math.max(...list.map(p=>Math.hypot(...sub(p.to,p.from))));
const width=(list,c)=>Math.max(...list.map(p=>p.to[c]))-Math.min(...list.map(p=>p.to[c]));
assert.equal(want.components.length,4);
assert.equal(worst(corners(want.speck_voxels,d)),0,'a speck of one or two voxels is drawn exactly as it is');
const bridge=corners(want.bridge_voxels,d);
assert.equal(worst(bridge),0,'a bridge one voxel across keeps every original corner');
assert.ok(d.narrowVertices>0);
const middle=want.bridge_voxels[Math.floor(want.bridge_voxels.length/2)];
const kept=corners([middle],d);
assert.ok(Math.abs(width(kept,0)-2.0)<1e-3&&Math.abs(width(kept,2)-1.2)<1e-3,'the bridge is drawn 2.0 by 1.2 mm');
// Without the frame the routine cannot tell which voxels form a link, and this is what it then does.
// Kept as a measurement so that the reason for the guard stays on the record.
const loose=display(m,spacing),thin=corners([middle],loose);
assert.ok(loose.pos&&loose.narrowVertices===0);
const unguarded=[width(thin,0),width(thin,2)];
assert.ok(unguarded[0]<2.0*0.6&&unguarded[1]<1.2*0.6,'the unguarded routine was expected to thin the bridge');

// ---- one millimetre scale for the picture and the markers ---------------------------------------------
const projectFor=new Function('canvas','view','mesh',section('function rotation()','function paint()')+
 ';return {project,viewport,projection,rotation}');
m.radius=Math.max(...m.span)/2;m.centre=m.span.map((v,i)=>m.low[i]+v/2);
let poses=0;
for(const [w,h] of [[980,508],[382,382],[310,420]])for(const [yaw,pitch,zoom] of [[0,0,1],[-.62,.34,1],[.93,-.52,1.6]]){
 const v=projectFor({getBoundingClientRect:()=>({width:w,height:h})},{yaw,pitch,zoom},m);
 const P=v.projection(),R=v.rotation();
 assert.ok(Math.abs(P[0]*w-P[5]*h)<1e-4,'a millimetre is the same length across and up');
 for(const site of want.sites.filter(s=>s.placement==='inside_mask')){
  const u=sub(site.ras_mm,m.centre),p=v.project(site.ras_mm);
  const eye=[0,1,2].map(i=>dot([R[i],R[i+3],R[i+6]],u));
  assert.ok(Math.abs(p.x-(1+P[0]*eye[0])/2)<1e-6&&Math.abs(p.y-(1-P[5]*eye[1])/2)<1e-6);
  poses++;
 }
}

// ---- and the shipped example, with the same guard on ----------------------------------------------------
const ex=load(engine.example.source,engine.example.case.mask);
const exd=display(ex.m,ex.spacing,ex.frame),exloose=display(ex.m,ex.spacing);
assert.ok(exd.pos&&exd.maxShift<Math.min(...ex.spacing));
console.log(JSON.stringify({case:engine.case.case,voxels:facts.voxels,mL:facts.mL,orientation:engine.case.mask.axis_directions,
 triangles:m.triangles,maxVertexShiftMM:d.maxShift,heldInPlace:d.protectedVertices,narrowVertices:d.narrowVertices,
 bridgeDrawnMM:[width(kept,0),width(kept,2)],bridgeWithoutGuardMM:unguarded.map(v=>+v.toFixed(3)),siteProjections:poses,
 example:{maxVertexShiftMM:exd.maxShift,narrowVertices:exd.narrowVertices,withoutGuardShiftMM:exloose.maxShift}}));
