// Run with node tests/check_spatial_surface.cjs in a NumPy-enabled checkout.
// Loads the same mask and JS routine that Studio runs. No NIfTI or 3D npm packages needed.
'use strict';
const fs=require('node:fs'),path=require('node:path'),assert=require('node:assert/strict');
const {execFileSync}=require('node:child_process');
const root=path.resolve(__dirname,'..');
const program=fs.readFileSync(path.join(root,'src','studio','local','spatial.js'),'utf8');
function section(start,end){
 const i=program.indexOf(start),j=program.indexOf(end,i+1);
 assert.ok(i>=0&&j>i);
 return program.slice(i,j);
}
const display=new Function(section('function displaySurface(','const VERT=')+';return displaySurface')();
const geometry=JSON.parse(execFileSync(process.argv[2]||'python',['-I','-c',`
import sys, json
sys.path.insert(0, 'src')
from spatial_review import SpatialStore
s=SpatialStore()
case=s.example()
print(json.dumps(dict(source=s.surface(case['id']),sites=case['samples'],mask=case['mask'],facts=case['geometry'])))
`],{cwd:root,maxBuffer:8000000,encoding:'utf8'}));
const m=geometry.source,spacing=geometry.mask.spacing_mm;
const unpack=(key,T)=>new T(Uint8Array.from(Buffer.from(m[key],'base64')).buffer);
m.pos=unpack('positions',Uint16Array);m.nrm=unpack('normals',Int8Array);
m.idx=unpack('indices',m.index_bytes===2?Uint16Array:Uint32Array);
m.span=m.bounds_ras_mm[1].map((x,i)=>x-m.bounds_ras_mm[0][i]);
const before=[m.pos.slice(),m.nrm.slice(),m.idx.slice()];
assert.equal(geometry.facts.voxels,83110);assert.equal(geometry.facts.mL,65.74130859375);
assert.equal(geometry.sites.length,4);assert.equal(m.triangles,32988);
const d=display(m,spacing);
assert.ok(d.pos,d.reason);
assert.deepEqual([m.pos,m.nrm,m.idx],before);
assert.deepEqual(display(m,spacing),d);
assert.equal(d.pos.length,m.pos.length);assert.equal(d.nrm.length,m.nrm.length);
assert.equal(d.shade.length,m.vertices);
assert.ok(d.protectedVertices>0);
assert.ok(d.maxShift>0&&d.maxShift<Math.min(...spacing));
const xyz=(arr,i)=>m.span.map((span,c)=>span*arr[3*i+c]/65535);
const delta=(p,q)=>p.map((v,i)=>v-q[i]);
const dot=(a,b)=>a.reduce((sum,v,i)=>sum+v*b[i],0);
function normal(p,i){
 const a=xyz(p,m.idx[i]),u=delta(xyz(p,m.idx[i+1]),a),v=delta(xyz(p,m.idx[i+2]),a);
 return [u[1]*v[2]-u[2]*v[1],u[2]*v[0]-u[0]*v[2],u[0]*v[1]-u[1]*v[0]];
}
let max=0;
const locations=new Map();
for(let i=0;i<m.vertices;i++){
 const a=xyz(m.pos,i),b=xyz(d.pos,i);
 max=Math.max(max,Math.hypot(...delta(a,b)));
 const key=a.join(',');
 if(locations.has(key))assert.deepEqual(locations.get(key),b);
 locations.set(key,b);
 assert.ok(Math.hypot(...d.nrm.subarray(i*3,i*3+3))>124);
}
assert.ok(Math.abs(max-d.maxShift)<1e-8);
for(let i=0;i<m.idx.length;i+=3)
 assert.ok(dot(normal(m.pos,i),normal(d.pos,i))>0,'triangle turned over or collapsed at '+i/3);
assert.ok(display({...m,exact:false,step:2},spacing).reason);
assert.ok(display({...m,triangles:320002},spacing).reason);
assert.ok(display(m,[0,1,2]).reason);
assert.ok(display({...m,pos:new Uint16Array(12),idx:new Uint16Array(6),nrm:new Int8Array(12)},spacing).reason);
const projectFor=new Function('canvas','view','mesh',section('function rotation()','function paint()')+
 ';return {project,viewport,projection,rotation}') ;
m.radius=Math.max(...m.span)/2;m.centre=m.span.map((v,i)=>m.bounds_ras_mm[0][i]+v/2);
let poses=0;
for(const [width,height] of [[980,508],[382,382],[310,420]]){
 for(const [yaw,pitch,zoom] of [[0,0,1],[-.62,.34,1],[.93,-.52,1.6]]){
  const v=projectFor({getBoundingClientRect:()=>({width,height})},{yaw,pitch,zoom},m);
  const P=v.projection(),R=v.rotation();
  assert.ok(Math.abs(P[0]*width-P[5]*height)<1e-4);
  for(const site of geometry.sites){
   const u=delta(site.ras_mm,m.centre),p=v.project(site.ras_mm);
   const eye=[0,1,2].map(i=>dot([R[i],R[i+3],R[i+6]],u));
   assert.ok(Math.abs(p.x-(1+P[0]*eye[0])/2)<1e-6);
   assert.ok(Math.abs(p.y-(1-P[5]*eye[1])/2)<1e-6);
   assert.ok(Math.abs(p.depth-(1+P[10]*eye[2])/2)<1e-6);
   poses++;
  }
 }
}
console.log(JSON.stringify({voxels:geometry.facts.voxels,mL:geometry.facts.mL,facesChecked:m.triangles,
 points:locations.size,maxVertexShiftMM:max,constrained:d.protectedVertices,siteProjections:poses}));
