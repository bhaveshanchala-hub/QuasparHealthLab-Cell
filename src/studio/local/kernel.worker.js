'use strict';
// The research engine of the browser workspace. This script runs in a worker the page builds from memory,
// after the page has already told the browser to refuse every connection. It receives the Python runtime and
// the Helios engine as bytes, starts them, and answers the page's calls. It has no way to reach a network:
// the only fetch it can perform is answered from the bytes it was handed.
let kernel=null,py=null;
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
 await py.loadPackage('numpy',{messageCallback:()=>{},errorCallback:()=>{}});
 py.unpackArchive(assets['engine.zip'],'zip',{extractDir:'/app'});
 py.runPython(`
import sys
sys.path.insert(0, '/app/src')
import studio_local
kernel = studio_local.Kernel('/work')
`);
 kernel=py.globals.get('kernel');
 post({event:'ready',ms:Math.round(performance.now()-t0),locked});
 // The literature index is optional and slow to build, so it is prepared after the workspace is usable.
 setTimeout(()=>{const t=performance.now();let ok=false;try{ok=py.runPython('studio_local.warm_literature()')}catch(e){}
  post({event:'literature',ok:!!ok,ms:Math.round(performance.now()-t)})},50);
}
self.onmessage=e=>{
 const m=e.data;
 if(m.start){start(m.start).catch(err=>post({event:'failed',message:String(err&&err.message||err)}));return}
 let out;
 try{out=kernel.call(m.text)}catch(err){out=JSON.stringify({status:500,body:{error:'The research engine stopped on this request. Nothing was changed.'}})}
 post({id:m.id,text:out});
};
