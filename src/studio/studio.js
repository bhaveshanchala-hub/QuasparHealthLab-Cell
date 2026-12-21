
'use strict';
const $ = id => document.getElementById(id);
const esc = v => String(v ?? '').replace(/[<>&"']/g, c => ({'<':'&lt;','>':'&gt;','&':'&amp;','"':'&quot;',"'":'&#39;'}[c]));
// 24-unit, round-stroke drawings. The result symbols describe observations.
// Draft membership and navigation have their own separate visual vocabulary.
const panelFrame='M4 3.5H20Q22 3.5 22 5.5V18.5Q22 20.5 20 20.5H4Q2 20.5 2 18.5V5.5Q2 3.5 4 3.5ZM9 4V20';
const circle='M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0Z';
const sheet='M14 2H6Q4 2 4 4V20Q4 22 6 22H18Q20 22 20 20V8L14 2V8H20';
const bookmark='M6 3.5Q6 2.5 7 2.5H17Q18 2.5 18 3.5V21L12 17L6 21Z';
const paths = {
 panelClose:panelFrame+'M17 9l-3 3 3 3', panelOpen:panelFrame+'M14 9l3 3-3 3',
 newCase:'M3 8V6a2 2 0 0 1 2-2h5l2 2h7a2 2 0 0 1 2 2v10a2 2 0 0 1-2 2H5a2 2 0 0 1-2-2V8h18M12 11v6m-3-3h6',
 edit:'M4 16L16.5 3.5a2.83 2.83 0 0 1 4 4L8 20l-5 1 1-5ZM14.5 5.5l4 4',
 search:'M17 10A7 7 0 1 1 3 10A7 7 0 1 1 17 10M15 15L21 21',
 sliders:'M3 6H7M13 6H21M3 18H12M18 18H21M13 6A3 3 0 1 1 7 6A3 3 0 1 1 13 6M18 18A3 3 0 1 1 12 18A3 3 0 1 1 18 18',
 grid:'M4 4h6v6H4ZM14 4h6v6h-6ZM4 14h6v6H4ZM14 14h6v6h-6Z',
 help:circle+'M9 9A3 3 0 1 1 13.3 11.7Q12 12.3 12 14M12 17H12.01',
 info:circle+'M12 11v5M12 7h.01',
 device:'M4 4H20Q22 4 22 6V15Q22 17 20 17H4Q2 17 2 15V6Q2 4 4 4ZM12 17V20M8 21H16',
 book:'M12 6Q8 3 2 5V19Q8 17 12 20Q16 17 22 19V5Q16 3 12 6V20',
 upload:'M3 15v4a2 2 0 0 0 2 2h14a2 2 0 0 0 2-2v-4M12 16V3M6.5 8.5 12 3l5.5 5.5',
 forward:'M4 12H20M13 5l7 7-7 7',
 up:'M12 20V4M5 11L12 4L19 11',down:'M12 4V20M5 13L12 20L19 13',
 flask:'M8 3H16M10 3V10L4 19Q3 21 5 21H19Q21 21 20 19L14 10V3M8 13H16',
 download:'M12 3V15M7 10L12 15L17 10M3 15V19Q3 21 5 21H19Q21 21 21 19V15',
 lock:'M6 10H18Q20 10 20 12V19Q20 21 18 21H6Q4 21 4 19V12Q4 10 6 10M7 10V7A5 5 0 1 1 17 7V10M12 14V17',
 close:'M6 6L18 18M6 18L18 6',plus:'M5 12H19M12 5V19',minus:'M5 12H19',right:'M9 6L15 12L9 18',
 file:sheet+'M8 13H16M8 17H14',
 copy:'M9 9h10q1 0 1 1v10q0 1-1 1H9q-1 0-1-1V10q0-1 1-1ZM4 15V4q0-1 1-1h11',
 history:'M3 11A9 9 0 1 1 5 18M3 5V11H9M12 7V12L15 15',
 undo:'M9 5 3 11l6 6M3 11h11a6 6 0 0 1 6 6v2',
 compare:'M10 4H4a1 1 0 0 0-1 1v14a1 1 0 0 0 1 1h6ZM14 4h6a1 1 0 0 1 1 1v14a1 1 0 0 1-1 1h-6ZM6 9h1m-1 4h1m10-4h1m-1 4h1',
 bookmark,addBookmark:bookmark+'M9 10h6M12 7v6',removeBookmark:bookmark+'M9 10h6',
 // A single folded strand, a displayed marker, a receptor, and a tumor cell in focus.
 rna:'M4 21c0-2.8 2.2-4.6 5.6-5.3l4.8-1c3.2-.7 5.1-2.5 5.1-5.4A5.8 5.8 0 0 0 13.7 3H4M7 3v4m5-4v4m4-3-1.5 3.5M9 16l1 4m4-5 1 4m3-6 2.5 2.5',
 display:'M2 17Q12 14 22 17M3 21q9-2.5 18 0M12 15V10M6 5v1a5 4 0 0 0 5 4h2a5 4 0 0 0 5-4V5M9.5 4h5',
 tCell:'M17 11a7.5 7.5 0 1 1-5-5M8 5V2M3.5 8 1.8 6.5M4.5 18l-2 1.5M12 20.3l.5 2M17 16l3 1M12.5 10.5 18 5M18 2v3.5h3.5M11 13a2.25 2.25 0 1 1-4.5 0 2.25 2.25 0 1 1 4.5 0Z',
 tumor:'M3 8V5q0-2 2-2h3M16 3h3q2 0 2 2v3M21 16v3q0 2-2 2h-3M8 21H5q-2 0-2-2v-3M8 9c.6-3.7 6-4.1 7.1-.9 3.3.1 4.3 5.4 1.3 6.7-.5 3.6-5.3 4.4-7.1 1.7C5.4 17 4.4 10.7 8 9ZM12 12h.01',
 vaccinated:'M14 3l7 7m-4-4 3-3m-1.5-1.5 4 4M15 5 5 15v4h4L19 9M5 19l-3 3M9 11l2 2m1-5 2 2',
 // Observation states never double as draft buttons.
 check:'M4 12L10 18L20 6',unknown:'M8 8a4 4 0 1 1 6 3.45C12.4 12.4 12 13 12 14.5M12 19h.01',
 conflict:'M10.4 4a1.85 1.85 0 0 1 3.2 0l8 14a1.8 1.8 0 0 1-1.6 2.7H4A1.8 1.8 0 0 1 2.4 18ZM12 9v4.5M12 17h.01',
 predicted:'M12 2.5 21.5 12 12 21.5 2.5 12ZM12 12h.01',
 measured:'M3 6h18v12H3ZM7.5 6v5M12 6v3M16.5 6v5',
 pooled:'M12 3 2 8l10 5 10-5ZM2 12l10 5 10-5M2 16l10 5 10-5',
 // A book with a lens is a lookup, never a verdict on a paper.
 literature:'M11 19q-4-3-9-1V5q5-2 10 1 5-3 10-1v5M12 6v5M19.5 15.5a4 4 0 1 1-8 0 4 4 0 1 1 8 0ZM18.5 18.5l3.5 3.5',
 support:'M19 10V4q0-2-2-2H5Q3 2 3 4v16q0 2 2 2h6M7 7h8M7 11h4M19 15.5a3.5 3.5 0 1 1-7 0 3.5 3.5 0 1 1 7 0ZM18 18l4 4',
 contradict:'M4 8H20L16 4M20 16H4L8 20',
 replication:'M7 4q0-2 2-2h10q2 0 2 2v11q0 2-2 2H9q-2 0-2-2ZM3 7v13q0 2 2 2h12M11 7h6M11 11h4',
 gaps:'M9 4H6Q4 4 4 6v14q0 2 2 2h12q2 0 2-2V6q0-2-2-2h-3M9 2h6v4H9ZM9.5 12a2.5 2.5 0 1 1 3.5 2.3Q12 15 12 16M12 19h.01',
 quote:'M3 7h7v6q0 5-6 6m-1-12v6h7M14 7h7v6q0 5-6 6m-1-12v6h7'
};
const icon=(name,size=19)=>{
 if(!Object.hasOwn(paths,name))throw new Error('Unregistered icon '+name);
 return `<svg data-glyph="${name}" width="${size}" height="${size}" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.75" stroke-linejoin="round" stroke-linecap="round" aria-hidden="true" focusable="false"><path d="${paths[name]}"/></svg>`;
};
document.querySelectorAll('[data-icon]').forEach(el=>el.insertAdjacentHTML('afterbegin',icon(el.dataset.icon)));

// Decorative only. Positions, color and timing are independent of case data.
function drawOrb(){
 const canvas=$('orb'), control=$('orbControl'), g=canvas.getContext('2d');
 if(!g){control.hidden=true;return}
 const {sin,cos,PI,sqrt}=Math, turn=2*PI, N=5200, depthSteps=8;
 const reduced=matchMedia('(prefers-reduced-motion: reduce)');
 let seed=1635;
 const random=()=>((seed=seed*16807%2147483647)/2147483647);

 // Stable points on a gently uneven sphere. Keep a fixed identity for each
 // speck so the surface flows continuously without random frame-to-frame noise.
 // Each speck stores its direction. paint() derives the radius so the swells
 // can drift across the surface instead of turning with it like a rigid shell.
 const cloud=[];
 for(let i=0;i<N;i++){
  const h=2*(i+.5)/N-1, a=i*2.39996323, l=sqrt(1-h*h), x=cos(a)*l, z=sin(a)*l;
  const grain=53+random()*2, phase=4*h+2.2*z+1.5*x;
  cloud.push({x,y:h,z,grain,size:.25+.63*random(),waveX:cos(phase),waveY:sin(phase)});
 }
 const dust=Array.from({length:55},(_,i)=>({
  angle:random()*turn, offset:random(), speed:.105+random()*.086,
  size:.48+random()**3*1.26, color:i%4?'#a78aff':'#7350f9'
 }));
 const glow=g.createRadialGradient(0,0,3,0,0,71);
 glow.addColorStop(0,'#faf7ff');glow.addColorStop(.72,'#e8e2ff');glow.addColorStop(1,'#ffffff00');
 const palette=Array.from({length:depthSteps},(_,d)=>Array.from({length:36},(_,k)=>
  'hsla('+(220+1.85*k)+',88%,'+(71-2.5*d)+'%,'+(.28+.1*d)+')'));
 const px=new Float32Array(N),py=new Float32Array(N),sizes=new Float32Array(N);
 const depth=Array.from({length:depthSteps},()=>new Uint16Array(N)),lengths=new Uint16Array(depthSteps);
 g.setTransform(canvas.width/210,0,0,canvas.height/148,canvas.width/2,canvas.height/2);

 function paint(t){
  const rhythm=t*turn/5.8, breath=sin(rhythm), yaw=t*turn/64, tilt=.135*sin(t*.39);
  const cy=cos(yaw),sy=sin(yaw),ct=cos(tilt),st=sin(tilt);
  const waveX=cos(t*1.12),waveY=sin(t*1.12);
  // Four slow, unrelated drifts. The combined surface never returns to a
  // recognisable start, and at t=0 it is exactly the still design.
  const m1=t*.16,m2=t*.11,m3=t*.13,m4=t*.09;
  g.clearRect(-105,-74,210,148);
  g.globalAlpha=.8+.18*breath;g.fillStyle=glow;g.fillRect(-72,-72,144,144);
  // Each halo starts inside the surface, then fades out before the canvas edge.
  for(let j=0;j<2;j++){
   const u=(t/5.8+j*.5+.13)%1;
   g.beginPath();g.ellipse(0,0,50+48*u,47+24*u,-.15,0,turn);
   g.globalAlpha=.34*sin(PI*u)**2;g.strokeStyle='#ae91ff';g.lineWidth=.68;g.stroke();
  }
  g.save();g.rotate(-.32);
  for(let j=0;j<2;j++){
   const angle=j*.29-.11+.12*sin(t*.25+j*2);
   const a=80-j*6+breath,b=27+j*6+2*cos(t*.32+j);
   g.beginPath();g.ellipse(0,0,a,b,angle,0,turn);
   g.strokeStyle='#bfa8ff';g.globalAlpha=.82;g.lineWidth=.55;g.stroke();
   const p=t*(j?-.31:.34)+j*PI;
   g.save();g.rotate(angle);g.beginPath();g.arc(cos(p)*a,sin(p)*b,1.35,0,turn);
   g.fillStyle='#8d67fa';g.fill();g.restore();
  }
  lengths.fill(0);
  for(let i=0;i<N;i++){
   const v=cloud[i];
   const r=v.grain+4.7*sin(5*v.y+3*v.z+m1)*cos(5*v.x-2*v.z-m2)+3*cos(7*v.y+3*v.x+m3)*sin(4*v.z+v.x-m4);
   const s=r*(1+.032*breath+.026*(waveX*v.waveX+waveY*v.waveY));
   const z=v.z*cy-v.x*sy,dist=r*(z*ct+v.y*st);
   const layer=Math.max(0,Math.min(depthSteps-1,Math.floor((dist+60)/15)));
   px[i]=s*(v.x*cy+v.z*sy);py[i]=s*(v.y*ct-z*st);
   sizes[i]=v.size*(1+dist*.0028);
   depth[layer][lengths[layer]++]=i;
  }
  // Coarse depth bins keep nearer points on top without sorting thousands of
  // objects or allocating a new palette on every frame.
  g.globalAlpha=1;
  for(let d=0;d<depthSteps;d++){
   for(let j=0;j<lengths[d];j++){
    const i=depth[d][j],x=px[i],y=py[i];
    const color=Math.round(17+12*sin(x*.04+y*.03)+4.5*sin(y/19+t*.19));
    g.fillStyle=palette[d][color];g.beginPath();g.arc(x,y,sizes[i],0,turn);g.fill();
   }
  }
  g.restore();
  for(const mote of dust){
   const u=(mote.offset+t*mote.speed)%1,a=mote.angle+t*.064+.1*sin(PI*u);
   g.globalAlpha=.88*sin(PI*u)**2;
   g.beginPath();g.arc(cos(a)*(53+47*u),sin(a)*(49+22*u),mote.size,0,turn);
   g.fillStyle=mote.color;g.fill();
  }
  g.globalAlpha=1;
 }

 let frame=0, elapsed=0, last=0, next=0, inView=true, paused=false;
 const period=1000/30;
 function animate(now){
  if(now>=next-1){
   if(last)elapsed+=Math.min(now-last,80)*.001;
   last=now;next=next&&now-next<period?next+period:now+period;
   paint(elapsed);
  }
  frame=requestAnimationFrame(animate);
 }
 function sync(){
  control.disabled=reduced.matches;
  control.title=reduced.matches?'':(paused?'Play animation':'Pause animation');
  control.setAttribute('aria-label',control.title||'Decorative sphere');
  // A dialog blurs whatever is behind it. Hold still instead of making the
  // browser redraw and re-blur a moving canvas nobody is looking at.
  const active=!document.hidden&&!$('home').hidden&&!$('modal').open&&inView&&!paused&&!reduced.matches;
  if(active&&!frame){last=next=0;frame=requestAnimationFrame(animate)}
  if(!active&&frame){cancelAnimationFrame(frame);frame=0}
 }
 control.addEventListener('click',()=>{paused=!paused;sync()});
 document.addEventListener('visibilitychange',sync);
 reduced.addEventListener('change',sync);
 const watch=new MutationObserver(sync);
 watch.observe($('home'),{attributes:true,attributeFilter:['hidden']});
 watch.observe($('modal'),{attributes:true,attributeFilter:['open']});
 if('IntersectionObserver' in window){
  new IntersectionObserver(entries=>{inView=entries[entries.length-1].isIntersecting;sync()}).observe(canvas);
 }
 paint(0);sync();
}
drawOrb();

let files=[],catalog=[],data=null,rows=[],ord=null,selected=[],start=[],saved=[],dirty=false,filter='all',query='',versionName='',note='',busy=false;
// Set only by the hosted service. The local application never defines it, so every default below is
// what the local application has always shown.
const host=window.HELIOS_HOST||{};
const place={saved:'saved on this computer',unreachable:'Could not reach Helios. Check that its local window is still open.',
 kept:'Files and drafts stay in the local workspace on this computer.',searched:'No patient data leaves this machine.',...(host.text||{})};
const apiRoot=host.apiRoot||'/api/vaccine-cases';
const isSmall=()=>matchMedia('(max-width: 800px)').matches;
const current=()=>data?.local?.key||data?.view.meta.case_id;
const pretty=m=>m.origin==='synthetic_demo'?'Melanoma sample':m.title||m.patient;
const short=id=>data?.view.meta.origin==='synthetic_demo'?id.replace(/^SYNTHETIC-CASE01-/,''):id;
const label=id=>esc(short(id));
// A researcher's own target codes usually share a long case prefix, and a column wide enough only
// for that prefix tells them nothing: every row reads the same. The whole identifier is still
// written out, but the shared part is the part allowed to shrink, so the characters that tell two
// targets apart are always on screen.
let stem='';
function stemOf(list){
 if(list.length<2)return '';
 const first=short(list[0].id);
 let n=first.length;
 for(const r of list){const other=short(r.id);let i=0;while(i<n&&i<other.length&&first[i]===other[i])i++;n=i}
 const cut=Math.max(first.lastIndexOf('-',n-1),first.lastIndexOf('_',n-1),first.lastIndexOf('.',n-1))+1;
 return cut>=4&&list.every(r=>short(r.id).length-cut>=2)?first.slice(0,cut):'';
}
function idCell(id){
 const text=short(id);
 if(!(stem&&text.startsWith(stem)))return `<span class="idcell">${esc(text)}</span>`;
 // The shared part is an inline-block that may be shortened; the characters that tell two targets
 // apart follow it as ordinary text, so the identifier stays one run of text to read, select or copy.
 const tail=text.slice(stem.length);
 return `<span class="idcell"><span class="stem" style="max-width:calc(100% - ${tail.length}ch)">${esc(stem)}</span>${esc(tail)}</span>`;
}
// No case identifier is ever put in a link, an address or a window title: a researcher's own codes
// belong inside the application, not in the address bar, the browser's history or a restored session.
const adv=()=>host.advanced||'/vaccine-cases?advanced=1';
// The advanced pages are part of the installed application and are not served to the browser workspace.
// Where they cannot be reached, neither the link nor the sentences that send a researcher to them appear:
// a control that does nothing and a route that does not exist are worse than their absence.
const hasAdv=()=>adv()!=='#';
// Where each target sits in the table, and the call each measurement reported for it, worked out once
// when a case opens. At a thousand targets a draft edit used to search the whole table again for every
// identifier in the draft and for every measurement counted, several hundred scans for one click.
let rowAt=new Map(),callAt=new Map();
function index(list){
 rowAt=new Map(list.map((r,i)=>[r.id,i]));
 stem=stemOf(list);
 callAt=new Map(evidence.map(([key])=>[key,list.map(r=>state(r.cells[key])[0])]));
}
const byId=id=>rows[rowAt.get(id)];
const btn=(act,text,glyph='',cls='outline',attrs='')=>`<button class="${cls}" data-act="${act}" ${attrs}>${glyph?icon(glyph,16):''}${text}</button>`;
const ib=(act,title,glyph,attrs='')=>btn(act,'',glyph,'icon',`aria-label="${esc(title)}" title="${esc(title)}" ${attrs}`);
async function api(path,body){
 // A host that keeps the work inside the page answers here; no request leaves the browser.
 if(host.call)return host.call(apiRoot+path,body);
 const options={headers:{'X-QHL-Workspace':'1',...(host.headers||{})}};
 if(body!==undefined) Object.assign(options,{method:'POST',body:JSON.stringify(body),headers:{...options.headers,'Content-Type':'application/json'}});
 const r=await fetch(apiRoot+path,options);
 const obj=await r.json();
 // The whole refusal, not only its words: a refusal can name what the researcher may do next.
 if(!r.ok) throw Object.assign(new Error(obj.error||'Unable to open this case.'),{status:r.status,issues:obj.issues,detail:obj});
 return obj;
}
let timer;
function notify(message){
 clearTimeout(timer);$('toast').textContent=message;$('toast').hidden=false;timer=setTimeout(()=>$('toast').hidden=true,4500);
}
function modal(title,content){
 $('modalTitle').textContent=title;$('content').innerHTML=content;
 if(!$('modal').open)$('modal').showModal();
 $('modal').scrollTop=0;
}
function fail(err){
 if(host.onFail?.(err))return;
 const msg=err.message==='Failed to fetch'?place.unreachable:err.message;
 if($('modal').open){$('content').querySelector('.error')?.remove();$('content').insertAdjacentHTML('beforeend',`<div class="error" role="alert">${esc(msg)}</div>`);return}
 if(!data){
  $('error').textContent=msg;$('error').hidden=false;
  // Two refusals are answered in Case details and nowhere else: a missing code, and files that carry
  // the example codes. Open that block so the answer is on screen, instead of naming a remedy the
  // researcher then has to go looking for. Helios still never answers the origin question for them.
  if(/coded (patient|specimen)|example codes/i.test(msg))$('extra').hidden=false;
  $('error').scrollIntoView({block:'nearest'});
 }else notify(msg);
}
function clearError(){$('error').hidden=true}
function download(name,body,mime='application/json'){
 const blob=URL.createObjectURL(new Blob([body],{type:mime})),a=document.createElement('a');
 a.href=blob;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(blob),5000);
}
function template(){
 if(host.template)return host.template();
 download('Helios-template.csv',[
 'candidate_id,patient,specimen,gene_expressed,displayed,peptide_ifn_gamma,predicted_binding_nm,tumor_expression,mhc_allele,tumor_recognition,tumor_recognition_source',
 'SYNTHETIC-T01,DEMO07,S1,yes,yes,no,190,12,HLA-A*02:01,no,Synthetic report A',
 'SYNTHETIC-T02,DEMO07,S1,yes,,yes,240,18,HLA-A*02:01,yes,Synthetic report B',
 'SYNTHETIC-T03,DEMO07,S1,no,no,,370,0,HLA-A*02:01,,',
 'SYNTHETIC-T04,DEMO07,S1,yes,yes,yes,410,8,HLA-A*02:01,,',''].join('\r\n'),'text/csv;charset=utf-8');
}
function guide(){
 if(host.guide)return host.guide();
 modal('Upload a tumor profile',`<p>Start with a table of coded targets for one patient and one tumor specimen. Use CSV or a JSON array of records. Keep names and other identifying information out of the files and filenames.</p>
 <h3>Required</h3><p>One unique <code>candidate_id</code> per row. Include <code>patient</code> and <code>specimen</code> in your file or enter the codes in Case details.</p>
 <h3>Optional evidence</h3><p>Use yes, no or a blank for <code>gene_expressed</code>, <code>displayed</code> and <code>peptide_ifn_gamma</code> (before vaccination). Leave missing measurements blank. Include <code>predicted_binding_nm</code> for binding order.</p>
 <details><summary>Direct evidence of tumor recognition</summary><p>Include <code>tumor_recognition</code> and its documented <code>tumor_recognition_source</code> only if the assay measured recognition of this patient’s tumor. Report the pre-vaccination call as yes or no. Leave both blank when unavailable.</p></details>
 <details><summary>Using multiple files</summary><p>Use candidates.csv with matching candidate IDs in features.csv, rna.csv, display.csv or tcell.csv. JSON equivalents work too. Put each measurement in one file only.</p></details>
 <p>Replace all sample rows in the template. A code is never taken as proof of where records came from: say whether a case holds your own research records or synthetic example data when you open it, and Helios records that answer. Files carrying the example codes are refused unless they are opened as an example. Raw sequences, pathology images and clinical reports are unsupported. ${hasAdv()?'Use Advanced tools for post-vaccination outcomes.':'Measurements taken after vaccination are not read here; the installed application has a separate workflow for them.'}</p>
 <div class="footerrow">${btn('template','Download CSV template','download','btn')}</div>`);
}
function help(){
 if(host.help)return host.help();
 modal('Using Helios',`<h3>1. Open one case</h3><p>Choose a coded candidate file or try the synthetic sample. ${esc(place.kept)}</p>
 <h3>2. Review the evidence</h3><p>Select a target to see the recorded assays and sources. Binding is a supplied prediction. Missing data stay unknown.</p>
 <h3>3. Edit the target set</h3><p>Select a bookmark to add or remove a target. Reorder targets with the arrows, then compare the reported evidence. Saving a draft keeps a version you can reopen.${hasAdv()?' Advanced tools has the separate formal ranking and freeze workflow.':''}</p>
 <p>For research only. Helios cannot simulate a vaccine, estimate clinical benefit or recommend treatment.</p>
 <div class="footerrow">${btn('guide','File guide','book')}${btn('close','Got it','','btn')}</div>`);
}
function attachments(){
 clearError();
 $('attached').innerHTML=files.map((f,i)=>`<div class="file">${icon('file')}<span class="cut">${esc(f.name)}</span>${ib('removeFile','Remove '+f.name,'close',`data-i="${i}"`)}</div>`).join('');
 $('choose').hidden=$('starters').hidden=!!files.length;
 $('options').hidden=$('intakeHint').hidden=!files.length;
 if(!files.length)$('extra').hidden=true;
 $('run').setAttribute('aria-label',files.length?'Review case':'Choose tumor files');
 $('run').classList.toggle('withFile',!!files.length);
 $('run').title=$('run').getAttribute('aria-label');
 $('run').innerHTML=(files.length?'Review case':'')+icon(files.length?'forward':'plus');
}
function attach(list){
 const incoming=Array.from(list);
 if(!host.submit&&incoming.some(f=>!/\.(csv|json)$/i.test(f.name)))throw new Error('Choose a coded CSV or JSON candidate table. Raw sequencing files and scans are unsupported.');
 if(files.length+incoming.length>5)throw new Error('Use one candidate list and up to four evidence files.');
 if([...files,...incoming].reduce((a,b)=>a+b.size,0)>20*1024*1024)throw new Error('Select files totaling 20 MB or less.');
 files.push(...incoming);attachments();
 if(host.submit)return host.submit(files);
}
$('upload').onchange=e=>{const chosen=Array.from(e.target.files);e.target.value='';Promise.resolve().then(()=>attach(chosen)).catch(fail)};
for(const name of ['dragover','dragleave','drop'])window.addEventListener(name,e=>{
 if(!e.dataTransfer.types.includes('Files'))return;e.preventDefault();
 if(data||busy||$('modal').open)return;
 $('drop').classList.toggle('over',name==='dragover');
 if(name==='drop'){const dropped=Array.from(e.dataTransfer.files);Promise.resolve().then(()=>attach(dropped)).catch(fail)}
});
function drawList(el,term=''){
 const match=catalog.filter(m=>[pretty(m),m.patient,m.tumour_type].join(' ').toLowerCase().includes(term.toLowerCase()));
 el.innerHTML=match.map(m=>`<button class="historyItem ${m.case_id===current()?'active':''}" data-act="load" data-id="${esc(m.case_id)}">${m.synthetic?icon('flask',15):''}<span>${esc(pretty(m))}</span></button>`).join('')+(!match.length?`<div class="empty">${term?'No matching cases':place.none||'No saved cases yet'}</div>`:'');
}
async function refresh(){
 catalog=(await api('?studio=1')).cases.sort((a,b)=>String(b.created).localeCompare(String(a.created)));
 drawList($('cases'));
}
function search(){
 modal('Search cases',`<input id="find" type="search" placeholder="Search by case, patient code or tumor type" aria-label="Search cases"><div class="matches" id="matches"></div>`);
 $('find').oninput=()=>drawList($('matches'),$('find').value);$('find').oninput();$('find').focus();
}
async function submit(){
 if(!files.length){$('upload').click();return}
 if(host.submit)return host.submit(files);
 const payload={files:await Promise.all(files.map(async f=>({name:f.name,text:await f.text()}))),
 patient:$('patient').value,specimen:$('specimen').value,tumour_type:$('tumor').value,synthetic:$('synthetic').checked,
 // Said out loud, not guessed from the codes. The engine records this answer with the case and refuses an
 // undeclared import of files that carry the example codes rather than deciding for the researcher.
 data_origin:$('synthetic').checked?'synthetic':'research',study_mode:'blinded'};
 clearError();activate(await api('/studio-import',payload));
}


const evidence=[
 ['expressed','Tumor RNA','rna'],['displayed','Surface display','display'],
 ['recognized_before','T-cell recognition','tCell'],['autologous_recognition','Tumor recognition','tumor'],
 ['induced_after','After vaccination','vaccinated']
];
// Which column of the researcher's own files stands behind each row of evidence. The engine records the
// file and row for every value it read (data.local.where); the desktop server does not supply it, and then
// no source line is drawn rather than a guessed one.
const spotFields={expressed:['gene_expressed','tumor_expression'],displayed:['displayed'],
 recognized_before:['peptide_ifn_gamma','t_cell_source'],autologous_recognition:['tumor_recognition'],
 induced_after:[]};
function spotOf(id){return (data.local?.where||{})[id]||{}}
function spotLine(spot,fields){
 const seen=new Set(),out=[];
 for(const f of fields){
  const s=spot[f];if(!s||seen.has(s.file+'#'+s.row))continue;
  seen.add(s.file+'#'+s.row);
  out.push(`${s.file} ${s.unit||'row'} ${s.row}`+(s.column&&s.column!==f?` · column ${s.column}`:''));
 }
 return out.length?`<small class="spot">${icon('file',13)} ${out.map(esc).join('<br>')}</small>`:'';
}
function state(c){
 if(c?.state==='withheld')return ['held','Withheld'];
 if(c?.state==='group')return ['other','Pooled'];
 if(c?.state==='conflicting')return ['warn','Conflict'];
 if(c?.state==='predicted')return ['predict','Predicted'];
 if(c?.state==='measured'&&c.call==='positive')return ['yes','Positive'];
 if(c?.state==='measured'&&c.call==='negative')return ['no','Negative'];
 if(c?.state==='measured')return ['other','Measured'];
 return ['unk','Unknown'];
}
// Results use the same text, glyph and color in the table and legend.
const resultIcons={Positive:'check',Negative:'minus',Unknown:'unknown',Predicted:'predicted',
 Conflict:'conflict',Pooled:'pooled',Measured:'measured',Withheld:'lock'};
function mark(cls,txt,title){
 const description=esc(title?title+' · '+txt:txt);
 return `<span class="status ${cls}" title="${description}" ${title?'role="img" aria-label="'+description+'"':'aria-hidden="true"'}>${icon(resultIcons[txt],16)}</span>`;
}
function legend(list){
 const available=new Map();
 for(const [r] of list){
  for(const [key] of evidence.slice(0,3)){
   const [cls,txt]=state(r.cells[key]);
   available.set(txt,cls);
  }
 }
 return Object.keys(resultIcons).filter(txt=>available.has(txt)).map(txt=>
  `<span class="legendItem">${mark(available.get(txt),txt)}${txt}</span>`).join('');
}
const shown=i=>rows[i]&&selected.includes(rows[i].id);
function setLocation(){
 // The address stays the application's own, whichever case is open.
 if(location.hash)history.replaceState(null,'',location.pathname+location.search);
 $('advanced').href=adv();$('modal').close();
 document.body.classList.remove('navOpen');window.scrollTo(0,0);
}
function clean(){
 files=[];attachments();['patient','specimen','tumor'].forEach(id=>$(id).value='');$('synthetic').checked=false;
}
// Everything the page itself can still be holding once a case is closed: the last dialog it drew, the
// last error or message, and the file the browser still has selected on the upload control. home() leaves
// the case view empty; this empties what sits outside it. It makes no claim about memory the browser or
// the operating system may still hold.
function forget(){
 $('content').innerHTML='';$('modalTitle').textContent='';
 if($('modal').open)$('modal').close();
 $('error').textContent='';$('error').hidden=true;
 $('toast').textContent='';$('toast').hidden=true;
 if($('query'))$('query').value='';
 try{$('upload').value=''}catch(e){}
 drawList($('cases'));
}
function home(){
 data=null;rows=[];index([]);dirty=false;clean();
 $('case').hidden=true;$('case').innerHTML=$('actions').innerHTML=$('crumb').innerHTML='';$('home').hidden=false;
 document.title='Helios Studio';setLocation();drawList($('cases'));host.onHome?.();
}
function activate(payload){
 data=payload;filter='all';query='';dirty=false;
 const m=data.view.meta;
 const cells=new Map(data.view.matrix.candidates.map(row=>[row.candidate_id,row]));
 rows=data.rows.map(r=>({...r,cells:cells.get(r.id)}));
 index(rows);
 ord=data.ordering;start=ord.starting_set.slice();
 const latest=data.drafts.at(-1),compatible=latest?.basis===data.basis;
 selected=compatible?latest.ids.slice():start.slice();saved=selected.slice();
 versionName=compatible?latest.name:'Vaccine draft';note=compatible?latest.note:'';
 $('home').hidden=true;$('case').hidden=false;
 $('crumb').innerHTML=`${icon('right',14)}<span class="cut">${esc(m.patient)}</span>`;
 $('actions').innerHTML=(host.caseActions?.(data)||'')+ib('evidenceMap','Evidence map','grid')+ib('versions','History','history')+btn('export','Export','download','outline');
 document.title='Helios Studio';clean();setLocation();
 const meta=[m.origin==='synthetic_demo'?'CASE01':m.tumour_type,m.specimen&&m.origin!=='synthetic_demo'?m.specimen:'',rows.length+' candidate'+(rows.length===1?'':'s')].filter(Boolean);
 $('case').innerHTML=`<div class="caseHeading">
 <div class="hrow"><h1>${esc(pretty(m))}</h1>${m.synthetic?'<span class="badge">Synthetic</span>':''}${host.caseBadge?.(data)||''}</div>
 <div class="small meta">${meta.map(esc).join(' &nbsp;·&nbsp; ')} &nbsp;·&nbsp; ${btn('source','View inputs','','link')}</div></div>
 ${host.caseNotice?.(data)||''}
 ${latest&&!compatible?'<div class="notice">The evidence changed since the last save. A new draft has been started. Earlier versions remain in history.</div>':''}
 ${data.view.ranking_frozen||data.view.locked?'<div class="notice">This case has a frozen record. Your exploratory draft is separate and cannot change that record.</div>':''}
 <div id="compareBar"></div>
 <div id="profile"></div>
 <div class="bench">
  <section class="results">
   <div class="hrow"><h2>Candidate targets</h2><div class="spacer"></div>${ib('findTarget','Find a target','search')}</div>
   <input type="search" id="query" placeholder="Find a target or HLA" aria-label="Find a target or HLA" hidden>
   <p class="small">${esc(ord.method_label)}. ${btn('basis','How it works','','link')}</p>
   ${ord.abstained&&ord.abstain_reason?`<p class="small muted">${esc(ord.abstain_reason)}</p>`:''}
   <div class="filters" id="filters"></div><div id="table"></div>
  </section>
  <section id="draft" aria-label="Vaccine draft"></section>
 </div><div class="casefoot">Research use only · Drafts summarize reported evidence and cannot predict a patient’s response.</div>`;
 $('query').oninput=e=>{query=e.target.value;table()};
 const entry=host.entry?.(data)||m;
 catalog=[entry,...catalog.filter(other=>other.case_id!==entry.case_id)];
 drawList($('cases'));render();host.onCase?.(data);
}
// The bookmark in a row, in one place: the table draws a thousand of them and a click rewrites one.
const rowMark=i=>btn('toggle',icon(shown(i)?'bookmark':'addBookmark',19),'','selectTarget',
 `aria-label="${shown(i)?'Remove':'Add'} ${label(rows[i].id)}" title="${shown(i)?'Remove from':'Add to'} draft · ${label(rows[i].id)}" aria-pressed="${shown(i)}" data-i="${i}"`);
function table(){
 const list=rows.map((r,i)=>[r,i]).filter(([r,i])=>{
  const missing=evidence.slice(0,3).some(([k])=>state(r.cells[k])[0]==='unk');
  return (filter==='all'||(filter==='picked'?shown(i):missing))&&[r.id,r.allele].join(' ').toLowerCase().includes(query.toLowerCase());
 });
 $('filters').innerHTML=[['all','All targets'],['picked','In draft'],['unknown','Missing data']].map(([k,name])=>btn('filter',name,'','tab',`data-f="${k}" aria-pressed="${filter===k}"`)).join('');
 if(!list.length){$('table').innerHTML=`<div class="none">${rows.length?'No targets match this view.':(hasAdv()?'No candidate targets found. Add a candidate table in Advanced tools.':'No candidate targets found. Open a table with one <code>candidate_id</code> per row.')}</div>`;return}
 const value=r=>ord.scale==='%Rank'?r.binding_rank:r.binding_nm;
 $('table').innerHTML=`<div class="tgrid thead"><span>Target</span><span>Binding${ord.scale?`<span class="unit"> ${esc(ord.scale)}</span>`:''}</span><span>RNA</span><span>Display</span><span>T cells</span><span title="Select a bookmark to add or remove a target">Draft</span></div>
 ${list.map(([r,i])=>`<div class="tgrid trow" data-act="detail" data-i="${i}">
 <button class="target" aria-label="View ${label(r.id)} evidence" title="${label(r.id)}">${idCell(r.id)}<small class="cut">${esc(r.allele||'')}</small></button>
 <span class="num${r.eligible?'':' weak'}"${!r.eligible&&value(r)!=null?` title="Above the ${ord.binder_threshold} ${esc(ord.scale)} confident-binder threshold"`:''}>${esc(value(r)??'—')}</span>
 ${evidence.slice(0,3).map(([k,t])=>mark(...state(r.cells[k]),t)).join('')}
 ${rowMark(i)}
 </div>`).join('')}
 <div class="legend">${legend(list)} ${btn('basis','Details','','link')}</div>`;
}
function count(ids,key){
 const states=callAt.get(key)||[];
 let pos=0,neg=0;
 for(const id of ids){const s=states[rowAt.get(id)];if(s==='yes')pos++;else if(s==='no')neg++}
 return {pos,neg,unknown:ids.length-pos-neg};
}


function draft(){
 const latest=data.drafts.at(-1),currentSave=latest?.basis===data.basis;
 // The one action the first screen leads with: compare the shortlist. It is redrawn with the draft
 // because what it would compare changes every time a target is added or removed.
 const bar=$('compareBar');if(bar)bar.innerHTML=host.compareAction?.(data,selected.slice())||'';
 dirty=JSON.stringify(selected)!==JSON.stringify(saved)||versionName!==(currentSave?latest.name:'Vaccine draft')||note!==(currentSave?latest.note:'');
 $('draft').innerHTML=`<div class="draftHead"><h2>${esc(versionName)}</h2><div class="spacer"></div>${ib('name','Edit name and notes','edit')}</div>
 <p class="small draftStatus">${dirty?'Unsaved changes':currentSave?'Saved · Version '+latest.revision:start.length?'Starting set by binding':'Select targets from this case'}${dirty?btn('reset','Reset','undo','link'):''}</p>
 <div class="choices">${selected.map((id,j)=>`<div class="choice"><span class="ordinal">${j+1}</span>
 <button class="choiceName" data-act="detail" data-i="${rowAt.get(id)}" title="${label(id)}">${idCell(id)}</button>
 <div class="spacer"></div>${ib('move','Move '+short(id)+' up','up',`data-j="${j}" ${j===0?'disabled':''}`)}
 ${ib('moveDown','Move '+short(id)+' down','down',`data-j="${j}" ${j===selected.length-1?'disabled':''}`)}
 ${ib('toggle','Remove '+short(id)+' from draft','close',`data-i="${rowAt.get(id)}"`)}</div>`).join('')||'<div class="emptyDraft">Select a bookmark in the Draft column to add a target.</div>'}</div>
 <div class="sumhead"><b>Evidence in this tumor</b>${ib('explain','About the evidence','info')}</div>
 <div class="counts">${evidence.slice(0,4).map(([key,t,g])=>{
 const c=count(selected,key),unresolved=selected.length&&c.unknown===selected.length,delta=c.pos-count(saved,key).pos;
 return `<div class="evidRow"><div class="summaryline">${icon(g,16)}<span>${t}</span><div class="spacer"></div>${delta?`<span class="delta">${delta>0?'+':''}${delta}</span>`:''}<b>${!selected.length?"—":unresolved?"Unresolved":c.pos+" / "+selected.length}</b></div>
 <div class="track" title="${c.pos} positive, ${c.neg} negative, ${c.unknown} unresolved"><i style="width:${100*c.pos/(selected.length||1)}%"></i><em class="dashed" style="width:${100*c.unknown/(selected.length||1)}%"></em></div></div>`;
 }).join('')}</div>
 <p class="key">Positive results / selected targets${evidence.slice(0,4).some(([k])=>count(selected,k).unknown)?'<br>Dashed segments indicate unresolved results.':''}</p>
 ${changeStrip()}
 <div class="draftLinks">${btn('compare','Compare changes','compare','link')}${btn('research','Ask the literature','literature','link')}${host.draftLink?.(data)||''}</div>
 ${btn('save','Save draft','','btn wide',(!dirty&&currentSave)||(!selected.length&&!latest)?'disabled':'')}
 ${currentSave?btn('versions','Version history','','link hist'):''}`;
}
// Resolved measurements over all measurements asked of the selected targets. Counts coverage of the
// evidence, never anything about whether a vaccine would work.
function resolved(ids){
 let known=0,total=0;
 for(const [key] of evidence.slice(0,4)){const c=count(ids,key);known+=c.pos+c.neg;total+=ids.length}
 return {known,total};
}
function changeStrip(){
 const base=saved,changed=JSON.stringify(selected)!==JSON.stringify(base);
 if(!changed)return '';
 const added=selected.filter(id=>!base.includes(id)),removed=base.filter(id=>!selected.includes(id));
 const now=resolved(selected),was=resolved(base);
 const gained=[],lost=[],fresh=[];
 for(const [key,title] of evidence.slice(0,4)){
  const a=count(selected,key),b=count(base,key);
  if(a.pos>b.pos)gained.push(title);
  if(a.pos<b.pos)lost.push(title);
  if(a.unknown>b.unknown)fresh.push(title);
 }
 const pct=r=>r.total?Math.round(100*r.known/r.total):0;
 const line=(t,v)=>v?`<div class="chgRow"><span>${t}</span><div class="spacer"></div><b>${v}</b></div>`:'';
 return `<div class="changes"><div class="chgHead">Since the saved version</div>
 ${line('Targets added',added.map(label).join(', '))}
 ${line('Targets removed',removed.map(label).join(', '))}
 ${!added.length&&!removed.length?'<div class="chgRow"><span>Order changed</span><div class="spacer"></div><b>same targets</b></div>':''}
 ${line('Evidence gained',gained.join(', '))}
 ${line('Evidence lost',lost.join(', '))}
 ${line('New unresolved results',fresh.join(', '))}
 <div class="chgRow"><span>Measurements resolved</span><div class="spacer"></div><b>${now.known} / ${now.total}<small>${pct(now)===pct(was)?'':` was ${pct(was)}%`}</small></b></div>
 <p class="key">Coverage of the measurements in this case. It is not a prediction of vaccine effect or tumor response.</p></div>`;
}
function render(){table();draft()}
function toggle(i){
 const id=rows[i].id;
 if(selected.includes(id))selected=selected.filter(v=>v!==id);else selected.push(id);
 // Rewriting every row to change one bookmark is the slowest thing a click can ask for, and at a
 // thousand targets it is felt. Only the row that changed is rewritten. The views that select by
 // draft membership do change which rows belong, so those are drawn again in full.
 const one=filter==='all'&&$('table').querySelector(`.trow[data-i="${i}"] [data-act=toggle]`);
 if(one)one.outerHTML=rowMark(i);else table();
 draft();
}
function inspect(i){
 const r=rows[i];
 const spot=spotOf(r.id);
 const cells=evidence.map(([key,title,g])=>{
  const c=r.cells[key]||{};
  const [cl,txt]=state(c);
  if(key==='induced_after'&&data.view.matrix.post_vaccination_withheld_blinded)return `<div class="withheld">${icon('lock',16)} Post-vaccination results are blinded</div>`;
  const source=(c.source_refs||[]).map(s=>[s.citation,s.location,s.doi].filter(Boolean).join(' · ')).filter(Boolean).concat(c.sources||[]);
  const context=[c.assay,c.specimen,c.time_point,c.t_cell_source].filter(Boolean);
  return `<details class="assay"><summary><span class="assayicon">${icon(g)}</span><span>${title}</span><span class="spacer"></span><span class="call ${cl}">${txt}</span>${icon('right',15)}</summary>
   <div class="readout">${esc(c.result||'No evidence supplied.')} ${esc(c.note||'')}
   ${context.length?`<small>${context.map(esc).join(' · ')}</small>`:''}${source.length?`<small>${[...new Set(source)].map(esc).join('<br>')}</small>`:''}${spotLine(spot,spotFields[key]||[])}</div></details>`;
 }).join('');
 const bind=ord.scale==='%Rank'?r.binding_rank:r.binding_nm;
 modal('Target '+short(r.id),`<p>${[data.view.meta.patient,r.allele,bind!=null?`Predicted binding ${bind} ${ord.scale}`+(r.eligible?'':' · above the confident-binder threshold'):'Binding unknown',data.view.meta.synthetic?'Synthetic':''].filter(Boolean).map(esc).join(' · ')}</p>
 ${r.expression!=null?'<p class="small">Reported expression &nbsp; <b>'+esc(r.expression)+' '+esc(r.expression_units||'(units unspecified)')+'</b></p>':''}
 ${spotLine(spot,['candidate_id','predicted_binding_nm','predicted_binding_rank','tumor_expression','mhc_allele'])}
 ${host.sourceBlock?.(r)||''}
 <div class="flow">${cells}</div>
 <p class="small">Open any row to see the reported assay and source. A peptide response alone does not establish tumor recognition or killing.</p>
 ${evidenceSummary(r)}
 ${host.targetLinks?.(r,i)||''}
 <div class="lit" id="lit"><div class="footerrow">${btn('lookup','Find published evidence','literature','link',`data-i="${i}"`)}</div></div>
 <div class="footerrow">${btn('toggle',shown(i)?'Remove from draft':'Add to draft',shown(i)?'removeBookmark':'addBookmark','btn',`data-i="${i}"`)}</div>`);
}
// How each piece of this target's evidence is known, kept apart: measured, predicted, conflicting,
// withheld and not measured are different things and Studio never merges them.
function evidenceSummary(r){
 const ev=r.evidence||{},counts=ev.counts||{},labels=ev.state_labels||{};
 const seen=Object.keys(counts).filter(k=>counts[k]);
 const miss=(ev.by_state?.unknown||[]).map(x=>x.question);
 const held=(ev.by_state?.withheld||[]).map(x=>x.question);
 const clash=(ev.by_state?.conflicting||[]).map(x=>x.question);
 return `<div class="states">${seen.map(k=>`<span class="stateChip ${k}">${icon(({measured:'measured',predicted:'predicted',conflicting:'conflict',withheld:'lock',unknown:'unknown',group:'pooled'})[k]||'file',14)}${esc(labels[k]||k)} ${counts[k]}</span>`).join('')}</div>
 ${miss.length?`<p class="small"><b>Not measured:</b> ${miss.map(esc).join(' · ')}</p>`:''}
 ${held.length?`<p class="small"><b>Withheld:</b> ${held.map(esc).join(' · ')}</p>`:''}
 ${clash.length?`<p class="small"><b>Conflicting:</b> ${clash.map(esc).join(' · ')}</p>`:''}
 <p class="small">${miss.length?'A measurement that is absent was not performed. It is not a negative result. ':''}No learned model contributed to this target's place in the list.</p>`;
}
// ---- Evidence map: every target against every measurement, drawn only from the records of this case.
// A cell is a reported call, a supplied prediction, a conflict, a withheld result or nothing at all, and
// each keeps its own glyph and colour. Nothing is inferred and no two measurements are combined.
const mapCols=evidence.slice(0,4);
let mapSort='file',mapFilter='all',mapAll=false;
const stateOf=(r,key)=>state(r.cells[key])[1];
const measuredCount=r=>mapCols.filter(([k])=>['Positive','Negative','Measured'].includes(stateOf(r,k))).length;
const dataLabel=()=>host.dataLabel?.(data)||(data.view.meta.synthetic?'Synthetic':'Local case records');
function mapRows(){
 let list=rows.map((r,i)=>[r,i]);
 if(mapFilter==='draft')list=list.filter(([r])=>selected.includes(r.id));
 if(mapFilter==='conflict')list=list.filter(([r])=>mapCols.some(([k])=>stateOf(r,k)==='Conflict'));
 if(mapFilter==='missing')list=list.filter(([r])=>mapCols.some(([k])=>stateOf(r,k)==='Unknown'));
 const bind=r=>(ord.scale==='%Rank'?r.binding_rank:r.binding_nm)??Infinity;
 if(mapSort==='binding')list.sort((a,b)=>bind(a[0])-bind(b[0]));
 if(mapSort==='measured')list.sort((a,b)=>measuredCount(b[0])-measuredCount(a[0]));
 if(mapSort==='draft')list.sort((a,b)=>selected.includes(b[0].id)-selected.includes(a[0].id));
 return list;
}
function completeness(){
 const order=['Positive','Negative','Measured','Conflict','Pooled','Predicted','Withheld','Unknown'];
 const cls={Positive:'yes',Negative:'no',Measured:'other',Conflict:'warn',Pooled:'other',Predicted:'predict',Withheld:'held',Unknown:'unk'};
 return mapCols.map(([key,title])=>{
  const n={};for(const r of rows){const t=stateOf(r,key);n[t]=(n[t]||0)+1}
  const done=(n.Positive||0)+(n.Negative||0)+(n.Measured||0);
  const parts=order.filter(t=>n[t]);
  return `<div class="completeRow"><span>${title}</span><div class="stack" role="img" aria-label="${esc(title+': '+parts.map(t=>n[t]+' '+t.toLowerCase()).join(', '))}">${parts.map(t=>`<i class="seg ${cls[t]}" style="flex:${n[t]}" title="${n[t]} ${t.toLowerCase()}"></i>`).join('')}</div><small>${done} of ${rows.length} with a definite call${n.Conflict?' · '+n.Conflict+' conflicting':''}</small></div>`;
 }).join('');
}
function evidenceMap(){
 const list=mapRows(),cap=mapAll?list.length:Math.min(list.length,200);
 const opt=(v,t,cur)=>`<option value="${v}" ${v===cur?'selected':''}>${t}</option>`;
 const bind=r=>{const v=ord.scale==='%Rank'?r.binding_rank:r.binding_nm;return v==null?'<span class="muted">—</span>':esc(v)};
 modal('Evidence map',`<p class="small">${esc(dataLabel())} · ${rows.length} target${rows.length===1?'':'s'}. Each cell is what the opened files report for one target and one measurement. A blank was not measured; it is not a negative result. Binding is a supplied prediction.</p>
 <h3>Completeness</h3><div class="complete">${completeness()}</div>
 <div class="legend mapLegend">${Object.keys(resultIcons).filter(t=>rows.some(r=>mapCols.some(([k])=>stateOf(r,k)===t))).map(t=>`<span class="legendItem">${mark(({Positive:'yes',Negative:'no',Unknown:'unk',Predicted:'predict',Conflict:'warn',Pooled:'other',Measured:'other',Withheld:'held'})[t],t)}${t}</span>`).join('')}</div>
 <div class="mapTools"><label>Sort<select id="mapSort">${opt('file','File order',mapSort)}${opt('binding','Binding, strongest first',mapSort)}${opt('measured','Most measured first',mapSort)}${opt('draft','Draft first',mapSort)}</select></label>
 <label>Show<select id="mapFilter">${opt('all','All targets',mapFilter)}${opt('draft','In the draft',mapFilter)}${opt('conflict','With a conflict',mapFilter)}${opt('missing','With something not measured',mapFilter)}</select></label></div>
 <div class="heat" role="table" aria-label="Evidence by target and measurement"><div class="heatRow heatHead" role="row"><span role="columnheader">Target</span><span role="columnheader">Binding${ord.scale?' ('+esc(ord.scale)+')':''}</span>${mapCols.map(([,t,g])=>`<span role="columnheader" title="${t}">${icon(g,15)}<em>${t.replace('recognition','rec.')}</em></span>`).join('')}</div>
 ${list.slice(0,cap).map(([r,i])=>`<div class="heatRow" role="row"><button class="link cut" role="cell" data-act="detail" data-i="${i}" title="Open ${label(r.id)}">${selected.includes(r.id)?icon('bookmark',13):''}${label(r.id)}</button><span role="cell" class="num">${bind(r)}</span>${mapCols.map(([k,t])=>{const [c,x]=state(r.cells[k]);return `<span role="cell" class="heatCell ${c}">${mark(c,x,t)}</span>`}).join('')}</div>`).join('')||'<p class="small">No target matches this filter.</p>'}</div>
 ${cap<list.length?`<div class="footerrow start">${btn('mapAll','Show all '+list.length+' targets','','link')}</div>`:''}
 <div class="footerrow">${btn('mapCsv','Table (CSV)','download')}${btn('mapSvg','Figure (SVG)','download','btn')}</div>`);
 $('mapSort').onchange=e=>{mapSort=e.target.value;evidenceMap()};
 $('mapFilter').onchange=e=>{mapFilter=e.target.value;evidenceMap()};
}
const mapStamp=()=>new Date().toISOString().slice(0,10);
const csvCell=v=>{let t=String(v??'');if(/^[=+\-@\t\r]/.test(t))t="'"+t;return /[",\r\n]/.test(t)?'"'+t.replace(/"/g,'""')+'"':t};
function mapCsv(){
 const head=['data','case','specimen','candidate_id','in_draft','mhc_allele','predicted_binding_nm','predicted_binding_rank','tumor_expression','tumor_expression_units',...mapCols.map(([,t])=>t)];
 const m=data.view.meta;
 const body=mapRows().map(([r])=>[dataLabel(),m.patient,m.specimen,r.id,selected.includes(r.id),r.allele,r.binding_nm,r.binding_rank,r.expression,r.expression_units,...mapCols.map(([k])=>stateOf(r,k))]);
 download('Helios-evidence-map-'+current()+'.csv',[head,...body].map(l=>l.map(csvCell).join(',')).join('\r\n')+'\r\n','text/csv;charset=utf-8');
}
function mapSvg(){
 const list=mapRows(),m=data.view.meta,w=760,rh=20,top=118,left=230,cw=118;
 const fill={Positive:'#0b795e',Negative:'#8a8795',Measured:'#4a6fa5',Conflict:'#b7791f',Pooled:'#4a6fa5',Predicted:'#6845e8',Withheld:'#7e5924',Unknown:'#ffffff'};
 const sign={Positive:'+',Negative:'−',Measured:'m',Conflict:'!',Pooled:'p',Predicted:'◇',Withheld:'w',Unknown:'?'};
 const x=v=>esc(v);
 const cellsFor=(r,y)=>mapCols.map(([k],c)=>{const t=stateOf(r,k),cx=left+c*cw;
  return `<rect x="${cx}" y="${y}" width="${cw-6}" height="${rh-4}" rx="4" fill="${fill[t]}" ${t==='Unknown'?'stroke="#a8a5b4" stroke-dasharray="3 2"':''}/><text x="${cx+(cw-6)/2}" y="${y+12}" text-anchor="middle" font-size="11" font-weight="700" fill="${t==='Unknown'?'#6d6c79':'#fff'}">${sign[t]}</text>`}).join('');
 const used=[...new Set(list.flatMap(([r])=>mapCols.map(([k])=>stateOf(r,k))))];
 const h=top+list.length*rh+64;
 const svg=`<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" font-family="Helvetica, Arial, sans-serif" role="img" aria-label="Evidence map">
<rect width="${w}" height="${h}" fill="#ffffff"/>
<text x="24" y="34" font-size="11" letter-spacing="1.2" fill="#6845e8">HELIOS / EVIDENCE MAP / ${x(dataLabel().toUpperCase())}</text>
<text x="24" y="60" font-size="19" font-weight="600" fill="#24232b">${x(m.patient)} · ${x(m.specimen||'')} · ${list.length} of ${rows.length} targets</text>
<text x="24" y="80" font-size="11" fill="#6d6c79">Reported calls as supplied. A blank was not measured. Binding is a supplied prediction. Not a prediction of vaccine response.</text>
${mapCols.map(([,t],c)=>`<text x="${left+c*cw+(cw-6)/2}" y="${top-10}" text-anchor="middle" font-size="11" font-weight="600" fill="#24232b">${t}</text>`).join('')}
<text x="24" y="${top-10}" font-size="11" font-weight="600" fill="#24232b">Target</text><text x="${left-14}" y="${top-10}" text-anchor="end" font-size="11" font-weight="600" fill="#24232b">Binding${ord.scale?' '+x(ord.scale):''}</text>
${list.map(([r],i)=>{const y=top+i*rh,b=ord.scale==='%Rank'?r.binding_rank:r.binding_nm;return `<text x="24" y="${y+12}" font-size="11" fill="#24232b">${selected.includes(r.id)?'● ':''}${x(short(r.id).slice(0,26))}</text><text x="${left-14}" y="${y+12}" text-anchor="end" font-size="11" fill="#6d6c79">${b==null?'':x(b)}</text>${cellsFor(r,y)}`}).join('\n')}
${used.map((t,i)=>`<rect x="${24+i*92}" y="${h-44}" width="14" height="14" rx="3" fill="${fill[t]}" ${t==='Unknown'?'stroke="#a8a5b4" stroke-dasharray="3 2"':''}/><text x="${44+i*92}" y="${h-33}" font-size="10.5" fill="#24232b">${sign[t]} ${t}</text>`).join('')}
<text x="24" y="${h-12}" font-size="10" fill="#898996">● in the current draft · exported ${mapStamp()} · Helios Studio · research use only</text>
</svg>`;
 download('Helios-evidence-map-'+current()+'.svg',svg,'image/svg+xml;charset=utf-8');
}
function citation(m){
 const src=m.source||{},ctx=m.assay_context||{};
 const idpart=[src.doi?'DOI '+src.doi:'',src.pmid?'PMID '+src.pmid:'',src.pmcid||'',src.database?src.database+' release':''].filter(Boolean).join(' · ');
 const context=[ctx.evidence_system,ctx.species,ctx.specimen,ctx.cancer_type,ctx.observation_level,ctx.finding_direction&&'finding: '+ctx.finding_direction].filter(Boolean);
 return `<details class="assay"><summary><span>${esc(m.statement)}</span><span class="spacer"></span><span class="call ${ctx.finding_direction==='negative'?'no':ctx.finding_direction==='inconclusive'?'warn':'other'}">${esc((m.evidence_strength||'').replace(/_/g,' '))}</span>${icon('right',15)}</summary>
  <div class="readout">${m.quote?`<span class="quotation">${icon('quote',17)}<em>&ldquo;${esc(m.quote)}&rdquo;</em></span> <small>quoted from the ${esc(m.quote_location||'abstract')}</small>`:''}
  <small>${esc(src.citation||'')}${idpart?' · '+esc(idpart):''}</small>
  ${context.length?`<small>${context.map(esc).join(' · ')}</small>`:''}
  ${m.study_population?`<small><b>Study population:</b> ${esc(m.study_population)}</small>`:''}
  ${m.limitations?.length?`<small><b>Limitations:</b> ${m.limitations.map(esc).join('; ')}</small>`:''}
  ${m.contradictory_findings?.length?`<small><b>Recorded contradictions:</b> ${m.contradictory_findings.map(esc).join('; ')}</small>`:''}
  <small>${m.is_primary_research?'Primary research':esc((m.publication_type||'').replace(/_/g,' '))}${m.verified?' · citation verified against PubMed':''}</small></div></details>`;
}
function matches(found){
 const close=found.matches||[],loose=found.related||[];
 if(found.below_floor||!close.length&&!loose.length)return `<p>${esc(found.reason||'No passage in the library matches closely enough to show.')}</p>`;
 return `${close.length?`<div class="flow">${close.map(citation).join('')}</div>
 <p class="key">${close.length} closely matching passage${close.length>1?'s':''} from ${found.study_families} distinct stud${found.study_families===1?'y':'ies'}, found by word match over 1,582 verified claims. Helios does not judge whether they support your observation, and they have no weight in the order of targets.</p>`:`<p>${esc(found.reason||'')}</p>`}
 ${loose.length?`<details class="loose"><summary>${icon('right',15)}<span>${loose.length} loosely related passage${loose.length>1?'s':''}, not counted</span></summary>
 <p class="key">These share some words with your wording but do not match it closely. They are shown so nothing is hidden, and are not counted as matches.</p>
 <div class="flow">${loose.map(citation).join('')}</div></details>`:''}`;
}
async function lookup(i){
 const r=rows[i],box=$('lit');
 if(!box)return;
 box.innerHTML='<p class="small">Searching the evidence library…</p>';
 const terms=[data.view.matrix.tumour_type,...evidence.slice(0,3).map(([k])=>r.cells[k]?.assay).filter(Boolean)].filter(Boolean).join(' ');
 try{
  const out=await api('/'+encodeURIComponent(current())+'/studio-ask',{kind:'support',question:terms});
  box.innerHTML=`<div class="litHead">Published evidence for these assays in ${esc(data.view.matrix.tumour_type||'this tumor type')}</div>
   ${out.ok?matches(out.answer.retrieval):`<p>${esc(out.reason||'The evidence library is not available.')}</p>`}
   <p class="key">Searched on the assays this case reports, not on the coded target id. ${esc(place.searched)}</p>`;
 }catch(err){box.innerHTML=`<p class="small">${esc(err.message||'Search failed.')}</p>`}
}
let askKind='support';
function research(){
 const q=[['support','What published evidence supports this?'],['contradict','Which studies report the opposite?'],
          ['replication','Has this been reported by more than one group?'],['gaps','What measurements are missing for this case?']];
 modal('Ask the literature',`<div class="asks">${q.map(([k,t])=>`<button class="${k===askKind?'pill on':'pill'}" data-act="askKind" data-kind="${k}" aria-pressed="${k===askKind}">${icon(k,17)}<span>${esc(t)}</span></button>`).join('')}</div>
 <div id="askBox">${askKind==='gaps'?'<p class="small">Reads this case record only. No literature is consulted.</p>':'<p class="small">Type the observation in your own words. Helios returns verified passages with their citations; it does not decide the answer.</p>'}
  ${askKind==='gaps'?'':'<input id="askText" type="text" placeholder="e.g. neoantigen specific T cells detected after peptide vaccination" autocomplete="off">'}
  <div class="footerrow">${askKind==='gaps'?btn('ask','Check case','gaps','btn'):btn('ask','Search','search','btn')}</div></div>
 <div id="askOut"></div>`);
 setTimeout(()=>$('askText')?.focus(),30);
}
const flagged=(m,glyph,kind)=>`<span class="flag">${icon(glyph,14)}<span><b>${kind}</b> ${esc(m.question)}</span></span>`;
async function askNow(){
 const out=$('askOut'),text=$('askText')?.value||'';
 if(!out)return;
 out.innerHTML=askKind==='gaps'?'<p class="small">Checking this case…</p>':'<p class="small">Searching…</p>';
 try{
  const request=askKind==='gaps'?{kind:askKind,ids:selected}:{kind:askKind,question:text};
  const res=await api('/'+encodeURIComponent(current())+'/studio-ask',request);
  if(!res.ok){out.innerHTML=`<p>${esc(res.reason||'That question is not available.')}</p>`;return}
  const a=res.answer;
  if(a.grounded_in==='case record'){
   const list=a.candidates.filter(c=>c.missing.length||c.withheld.length||c.conflicting.length);
   const scope=selected.length?'Draft':'Entire case';
   out.innerHTML=`<div class="litHead withIcon">${icon('file',15)} From this case record · ${scope} (${a.candidates.length})</div>
    ${list.length?`<div class="compare"><div><b>Target</b><b>Not measured</b><b>Withheld or conflicting</b></div>
    ${list.map(c=>`<div><span>${label(c.candidate_id)}</span><span>${c.missing.map(m=>esc(m.question)).join('<br>')||'—'}</span><span>${[...c.withheld.map(m=>flagged(m,'lock','Withheld')),...c.conflicting.map(m=>flagged(m,'conflict','Conflict'))].join('')||'—'}</span></div>`).join('')}</div>`
    :'<p>No missing, withheld or conflicting results were found for the targets checked.</p>'}
    <p class="key">${esc(a.note)}</p>`;
   return;
  }
  out.innerHTML=`<div class="litHead">${esc(res.blurb)}</div>${matches(a.retrieval)}
   ${a.replication?`<p class="small">${esc(a.replication.reading)}</p>`:''}
   ${a.recorded_contradictions?.length?`<p class="small"><b>Contradictions the library records:</b><br>${a.recorded_contradictions.map(c=>esc(c.recorded)).join('<br>')}</p>`:''}
   ${a.note?`<p class="small">${esc(a.note)}</p>`:''}
   <p class="key">${esc(a.library.benchmark)}</p>`;
 }catch(err){out.innerHTML=`<p class="small">${esc(err.message||'Search failed.')}</p>`}
}
function modelPanel(){
 const c=ord.model_comparison||{};
 const head='<p>No learned model produced the order above. It comes from the supplied binding values alone.</p>';
 if(!c.available)return head+`<p>${esc(c.reason||'A learned-model comparison is not available for this case.')}</p>
  ${c.model_status?`<p class="small">Model artifact: ${esc(c.model_status)}</p>`:''}
  ${c.missing_binding_for?.length?`<p class="small">Targets without a binding value: ${c.missing_binding_for.map(esc).join(', ')}</p>`:''}`;
 const list=ids=>ids?.length?ids.map(label).join(', '):'none';
 return head+`<p>A separate comparison is available for this case: ${esc(c.model_version||'a fitted model')}${c.training_cohort?`, trained on ${esc(c.training_cohort)}`:''}${c.model_is_synthetic?' (synthetic demonstration model)':''}. It is shown for information and does not reorder the table.</p>
 <div class="compare"><div><b>Top ${ord.budget}</b><b>Binding only</b><b>With the model</b></div>
 <div><span>Targets</span><span>${list(c.binding_top3)}</span><span>${list(c.model_top3)}</span></div></div>
 ${c.moved_in?.length||c.moved_out?.length?`<p class="small">The model would add ${list(c.moved_in)} and drop ${list(c.moved_out)}.</p>`:'<p class="small">Both methods select the same targets.</p>'}
 <p class="small">${esc(c.endpoint||'')}</p>
 <p class="small">${esc(c.calibration_note||'')}</p>
 <p class="small">In the one held-out evaluation on an independent published cohort, this model did not rank observed responses better than binding alone. Helios therefore keeps binding as the default order.</p>`;
}
function comparison(baseline=saved,heading='Starting set'){
 const added=selected.filter(id=>!baseline.includes(id)),removed=baseline.filter(id=>!selected.includes(id));
 const unchanged=JSON.stringify(selected)===JSON.stringify(baseline);
 const summarize=(ids,key)=>{const c=count(ids,key);return `${c.pos} / ${ids.length}<small>${c.unknown?c.unknown+' unresolved':' '}</small>`};
 modal('Compare changes',`<p>${unchanged?'The target set is unchanged.':!added.length&&!removed.length?'Only the target order changed.':`Added <b>${added.map(label).join(', ')||'none'}</b><br>Removed <b>${removed.map(label).join(', ')||'none'}</b>`}</p>
 <div class="compare"><div><b>Positive results</b><b>${esc(heading)}</b><b>Current</b></div>
 ${evidence.slice(0,4).map(([key,t])=>`<div><span>${t}</span><span>${summarize(baseline,key)}</span><span>${summarize(selected,key)}</span></div>`).join('')}</div>
 <p>Counts show positive measurements over all selected targets. Unresolved includes missing or conflicting data, predictions and results without a definite call. This comparison cannot tell whether a vaccine would work.</p>
 <div class="footerrow">${JSON.stringify(start)!==JSON.stringify(saved)&&baseline!==start?btn('initial','Compare to starting set','','link'):''}${btn('close','Done','','btn')}</div>`);
}
function source(){
 if(host.source)return host.source(data);
 const m=data.view.meta;
 modal('Case inputs',`<h3>${esc(pretty(m))}${m.synthetic?' · Synthetic':''}</h3><p>${[m.patient,m.specimen,m.tumour_type].filter(Boolean).map(esc).join(' · ')}</p>
 <p>${data.files.map(esc).join('<br>')||'See each target for its source.'}</p>
 <h3>Where these records come from</h3><p>${esc(m.origin_basis||'Not recorded.')}</p>
 <p>${esc(data.view.matrix.post_vaccination_note||'Retrospective evidence may include observed outcomes.')} ${esc(data.view.matrix.blinding_note||'')}</p>
 ${hasAdv()?`<div class="footerrow"><a class="outline" href="${adv()}">Advanced tools</a></div>`:''}`);
}
function nameDraft(){
 modal('Edit draft',`<label>Draft name<input id="versionName" value="${esc(versionName)}" maxlength="80"></label><label>Research notes<textarea id="note" rows="4" maxlength="1500" placeholder="Why did you choose these targets?">${esc(note)}</textarea></label>
 <div class="footerrow">${btn('applyName','Apply','','btn')}</div>`);
}
function versions(){
 modal('History',`${host.history?.(data)||''}<h3>Saved drafts</h3><p>Opening an earlier version changes your working selection. Save it as a new version to keep it.</p>
 ${data.drafts.slice().reverse().map(v=>`<section class="revision"><div class="hrow"><strong>v${v.revision} · ${esc(v.name)}</strong><span class="spacer"></span>
 ${v.basis===data.basis?btn('restore','Open','','outline',`data-i="${v.revision-1}"`):'<small>Evidence changed</small>'}</div><small>${esc(new Date(v.saved).toLocaleString())}</small>
 <p>${v.ids.map(label).join(', ')||'Empty selection'}</p>${esc(v.note)}</section>`).join('')||'No versions saved yet.'}`);
}
async function save(){
 const revision=await api('/'+encodeURIComponent(current())+'/studio-drafts',{basis:data.basis,ids:selected,revision:data.drafts.length,name:versionName,note});
 data.drafts.push(revision);saved=selected.slice();draft();notify('Version '+revision.revision+' '+place.saved);
}
function exportDraft(){
 const m=data.view.meta;
 const obj={format:'helios-target-draft/1',...(host.exportExtra?.(data)||{}),purpose:'Exploratory research target selection only. No prediction of clinical response.',synthetic:m.synthetic,
  data_origin:m.data_origin||'unknown',origin_basis:m.origin_basis||null,case_id:current(),patient:m.patient,specimen:m.specimen,
  basis:data.basis,study_mode:data.view.study_mode,post_vaccination_withheld:data.view.matrix.post_vaccination_withheld_blinded,
  name:versionName,note,starting_set:start,
  order:{method:ord.method,method_label:ord.method_label,binding_scale:ord.scale,binder_threshold:ord.binder_threshold,
   abstained:ord.abstained,reason:ord.abstain_reason,limitations:ord.limitations,learned_model_used:ord.model_used,
   folded_into_starting_set:ord.folded_into_starting_set||[],
   learned_model_comparison:ord.model_comparison,note:'Draft order can be edited manually after the starting set.'},
  saved_version:dirty||data.drafts.at(-1)?.basis!==data.basis?null:data.drafts.length,
  targets:selected.map(id=>byId(id)),sources:data.files};
 download(current()+'-draft.json',JSON.stringify(obj,null,2));
}


function readVersion(v){
 selected=v?v.ids.slice():start.slice();versionName=v?.name||'Vaccine draft';note=v?.note||'';$('modal').close();render();
}
async function load(id){activate(await api('/'+encodeURIComponent(id)+'/studio'))}
const actions={
 menu:()=>document.body.classList.toggle(isSmall()?'navOpen':'minimal'),
 pick:()=>$('upload').click(),options:()=>{$('extra').hidden=!$('extra').hidden},
 removeFile:({i})=>{files.splice(+i,1);attachments()},
 run:submit,home,search,guide,help,template,save,versions,source,
 evidenceMap:()=>{mapAll=false;evidenceMap()},mapAll:()=>{mapAll=true;evidenceMap()},mapCsv,mapSvg,
 demo:async()=>host.demo?host.demo():load((await api('/open-demo',{})).meta.case_id),
 load:({id})=>load(id),close:()=>$('modal').close(),
 findTarget:()=>{const el=$('query');el.hidden=!el.hidden;el.value='';query='';table();if(!el.hidden)el.focus()},
 filter:({f})=>{filter=f;table()},detail:({i})=>inspect(+i),
 toggle:({i})=>{$('modal').close();toggle(+i)},
 move:({j})=>{selected.splice(+j-1,0,selected.splice(+j,1)[0]);draft()},
 moveDown:({j})=>{selected.splice(+j+1,0,selected.splice(+j,1)[0]);draft()},
 name:nameDraft,applyName:()=>{versionName=$('versionName').value.trim()||'Vaccine draft';note=$('note').value.trim();$('modal').close();draft()},
 reset:()=>readVersion(data.drafts.at(-1)?.basis===data.basis?data.drafts.at(-1):null),
 restore:({i})=>readVersion(data.drafts[+i]),
 export:exportDraft,
 research,ask:askNow,lookup:({i})=>lookup(+i),
 askKind:({kind})=>{askKind=kind;research()},
 compare:()=>comparison(saved,data.drafts.at(-1)?.basis===data.basis?'Last saved':'Starting set'),initial:()=>comparison(start),
 basis:()=>modal('How targets are ordered',`<p><b>${esc(ord.method_label)}</b>${ord.scale?` · a target counts as a confident binder at or below ${ord.binder_threshold} ${esc(ord.scale)}, the threshold used by the Helios ranking engine`:''}. Up to ${ord.budget} confident binders start the draft; ties keep the order of your file.</p>
 ${ord.abstain_reason?`<p>${esc(ord.abstain_reason)}</p>`:''}
 <h3>Limitations</h3><ul>${ord.limitations.map(t=>`<li>${esc(t)}</li>`).join('')}</ul>
 <h3>Was a model used?</h3>${modelPanel()}
 <h3>Reading the columns</h3><p>RNA is reported gene expression. Display is peptide display on HLA. T cells refers to recognition before vaccination. A check indicates a positive result, a minus a negative result, and a gray question mark missing evidence. Click a target for details. A filled purple bookmark means the target is in your draft. Click the bookmark to add or remove it.</p>`),
 explain:()=>modal('Reading the evidence',`<p>Each bar counts the selected targets with a positive measurement, divided by all targets in your draft. The change beside a count is relative to your last save or the starting set.</p><p>Unknown results stay unknown. Use Compare changes to see unresolved counts. T-cell recognition refers to the pre-vaccination measurement. Tumor recognition requires a separately documented assay on this tumor. An unresolved row has no definitive individual calls.</p><p>Editing the set changes these counts only. It cannot simulate an immune response.</p>`)
};
// A host that can clear its whole workspace asks the page to let go of what it drew.
host.forget=forget;
document.addEventListener('click',async e=>{
 const el=e.target.closest('[data-act]');
 if(!el||busy)return;
 const act=el.dataset.act;
 if(dirty&&['home','load','restore','reset'].includes(act)&&!confirm('Discard unsaved draft changes?'))return;
 busy=true;document.body.classList.add('busy');
 try{await actions[act](el.dataset)}catch(err){fail(err)}finally{busy=false;document.body.classList.remove('busy')}
});
window.addEventListener('beforeunload',e=>{if(dirty){e.preventDefault();e.returnValue=true}});
document.addEventListener('keydown',e=>{
 if(e.key==='Escape'&&!$('modal').open)document.body.classList.remove('navOpen');
 if((e.ctrlKey||e.metaKey)&&e.key.toLowerCase()==='k'&&!$('modal').open){e.preventDefault();search()}
});
$('modal').addEventListener('click',e=>{if(e.target===$('modal')){
 const r=$('modal').getBoundingClientRect();if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)$('modal').close();
}});
if(host.start)host.start();
// A case is opened from the list in the page, never from the address: an address that named a case
// would put a researcher's codes in the history, in a bookmark and in anything that restores a session.
else refresh().catch(fail);
