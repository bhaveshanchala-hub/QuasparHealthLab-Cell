'use strict';
// The research engine of the browser workspace. This script runs in a worker the page builds from memory,
// after the page has already told the browser to refuse every connection. It receives the Python runtime and
// the Helios engine as bytes, starts them, and answers the page's calls. It has no way to reach a network:
// the only fetch it can perform is answered from the bytes it was handed.
let kernel=null,py=null,arrays=null;
const post=(m,t)=>self.postMessage(m,t||[]);
function isolate(assets){
 const types={wasm:'application/wasm',zip:'application/zip',json:'application/json',whl:'application/zip'};
 const served=url=>{
  const name=String(url&&url.url||url).split('/').pop().split('?')[0];
  if(!assets[name])return Promise.reject(new TypeError('The research workspace does not use the network ('+name+').'));
  return Promise.resolve(new Response(assets[name].slice(0),{status:200,headers:{'Content-Type':types[name.split('.').pop()]||'application/octet-stream'}}));
 };
 self.fetch=served;
 for(const name of ['XMLHttpRequest','WebSocket','EventSource','WebTransport','RTCPeerConnection','BroadcastChannel','indexedDB','caches'])
  try{Object.defineProperty(self,name,{value:undefined,configurable:false,writable:false})}catch(e){}
 self.importScripts=()=>{throw new Error('The research workspace does not load code after it starts.')};
 if(self.navigator)try{Object.defineProperty(self.navigator,'sendBeacon',{value:()=>false})}catch(e){}
}
async function start(assets){
 // One check of the boundary before anything is opened: with the page's rule in force the browser must
 // refuse this request for a public, data-free file. The reference to the real fetch is then dropped.
 let real=self.fetch.bind(self),locked=false;
 try{await real(self.origin+'/workspace/manifest.json',{cache:'no-store'})}catch(e){locked=true}
 real=null;
 isolate(assets);
 const t0=performance.now();
 const root=self.origin+'/helios-memory/';
 py=await loadPyodide({indexURL:root,lockFileURL:root+'pyodide-lock.json',stdout:()=>{},stderr:()=>{}});
 post({event:'stage',stage:'runtime',ms:Math.round(performance.now()-t0)});
 py.unpackArchive(assets['engine.zip'],'zip',{extractDir:'/app'});
 // The synthetic spatial example travels in the verified manifest so it can be opened with no
 // connection, but it is not unpacked here. A researcher who never opens the 3D viewer should not pay
 // for it at startup, so the archive is kept as bytes and unpacked the first time it is asked for.
 exampleZip=assets['example.zip']||null;
 py.runPython(`
import sys
sys.path.insert(0, '/app/src')
import studio_local
kernel = studio_local.Kernel('/work')
`);
 kernel=py.globals.get('kernel');
 post({event:'ready',ms:Math.round(performance.now()-t0),locked});
 // Two things the engine does not need before it can open a researcher's files, prepared behind the
 // workspace rather than in front of it. The array library is used by parts of the engine further in,
 // and every request waits for it, so no answer can be given without it. The literature index is slow
 // to build and is only read by a literature question.
 arrays=py.loadPackage('numpy',{messageCallback:()=>{},errorCallback:()=>{}})
  .then(()=>post({event:'arrays',ms:Math.round(performance.now()-t0)}));
 setTimeout(async()=>{await arrays;const t=performance.now();let ok=false;
  try{ok=py.runPython('studio_local.warm_literature()')}catch(e){}
  post({event:'literature',ok:!!ok,ms:Math.round(performance.now()-t)})},50);
}
let exampleZip=null,exampleReady=false;

// The one request that needs the example on disk, unpacked on its way through and never again.
function needExample(text){
 if(exampleReady||!exampleZip||!text||text.indexOf('/api/spatial/example')<0)return;
 py.unpackArchive(exampleZip,'zip',{extractDir:'/example'});
 exampleReady=true;exampleZip=null;
}

self.onmessage=async e=>{
 const m=e.data;
 if(m.start){start(m.start).catch(err=>post({event:'failed',message:String(err&&err.message||err)}));return}
 if(arrays)await arrays;                       // nothing is answered until the whole engine is in place
 let out,files=null;
 // The binary side channel. A researcher's imaging arrives as transferred buffers and is handed to the
 // engine as bytes; it is never decoded as text, never logged, and the only reference to it is dropped
 // as soon as the request is answered, so the browser can reclaim it.
 if(m.files&&m.files.length)files=py.toPy(m.files.map(f=>({name:f.name,bytes:new Uint8Array(f.buffer)})));
 try{needExample(m.text);out=kernel.call(m.text,files)}
 catch(err){out=JSON.stringify({status:500,body:{error:'The research engine stopped on this request. Nothing was changed.'}})}
 finally{if(files&&files.destroy)try{files.destroy()}catch(e){}
  if(m.files)for(const f of m.files)f.buffer=null;
  files=null}
 post({id:m.id,text:out});
};
