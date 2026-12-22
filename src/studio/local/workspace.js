'use strict';
// The browser workspace over the Studio page. A researcher's files are read in this tab by the same engine
// the desktop product runs, inside a worker that is built from memory after the page has told the browser
// to refuse every connection. This script holds no scoring, ordering or evidence logic: it fetches the
// engine, starts it, and shows what it answers. It never sends a file name, a value, an identifier, a
// selection or a result anywhere, and it keeps nothing in browser storage.
(()=>{
const H=window.HELIOS_HOST={mode:'workspace',apiRoot:'/api/vaccine-cases',advanced:'#',
 text:{saved:'saved in this tab. Save a project file to keep it',
  unreachable:'The research engine in this tab stopped. Reload the page to start it again.',
  kept:'Your files are read in this browser tab and are not uploaded. Save a project file to keep your work.',
  searched:'The search runs in this tab against the built-in library. Nothing about your case is sent.',none:'No open cases'}};
const base='/workspace/';
const q=id=>document.getElementById(id);
const safe=v=>String(v??'').replace(/[<>&"']/g,c=>({'<':'&lt;','>':'&gt;','&':'&amp;','"':'&quot;',"'":'&#39;'}[c]));
const when=v=>v?new Date(v).toLocaleString([], {dateStyle:'medium',timeStyle:'short'}):'';
const plural=(n,word)=>n+' '+word+(n===1?'':'s');

// ---------------------------------------------------------------- static page changes, before Studio starts
const local=document.querySelector('.local');
local.innerHTML='<span class="localIcon" data-icon="device"></span><div>Browser workspace<small>This tab only · not uploaded</small></div>';
local.setAttribute('role','status');
q('advanced').outerHTML=`<button class="nav" data-act="sampleMap" data-icon="grid">Sample Map</button>
<button class="nav" data-act="spatialOpen" data-icon="flask">Spatial review</button>
<button class="nav" data-act="saveProject" data-icon="download">Save project file</button>
<button class="nav" data-act="openProject" data-icon="upload">Open project file</button>
<button class="nav" data-act="clearWorkspace" data-icon="undo">Clear workspace</button>
<a class="nav" id="advanced" href="#" hidden></a>`;
q('upload').removeAttribute('accept');
q('upload').insertAdjacentHTML('afterend','<input id="projectFile" type="file" accept=".json,application/json" hidden>'
 +'<input id="reportFile" type="file" multiple hidden>'
 +'<input id="outcomeFile" type="file" accept=".csv,text/csv" hidden>');
// The second entry path leaves a reviewed context behind. This chip is how a researcher gets back to it
// after a reload, so the report can be added to the review they already confirmed.
q('starters').insertAdjacentHTML('beforeend',
 '<button class="chip" id="waitingChip" data-act="waitingList" data-icon="history" hidden></button>');
q('choose').textContent='Drop coded tables, or processed results for one specimen';
q('starters').insertAdjacentHTML('afterend','<div id="engine" role="status" aria-live="polite">Preparing the research engine…<div class="bar"><i></i></div>'
 +'<small class="once">Helios runs its engine inside this tab, so the engine is downloaded once and then '
 +'kept by your browser. The wait is for the engine, not for your files: no file is opened until it is ready, '
 +'and none of them is uploaded.</small></div>');
q('intakeHint').className='gone';
document.querySelector('.recent .caption').textContent='Open cases';
document.querySelector('#home footer').innerHTML='<span data-icon="lock"></span> Files are read in this tab and are not uploaded <span>·</span> Research use only';
document.body.insertAdjacentHTML('beforeend','<div id="mapLayer" hidden><iframe id="mapFrame" title="Sample Map"></iframe></div>');
for(const id of ['openData','choose','run'])q(id).disabled=true;

// ---------------------------------------------------------------- the engine: fetched once, then offline
let bundle=null,worker=null,engine=null,blobURL=null,seq=0,unsaved=false,literature='preparing';
const waiting=new Map();
const mb=n=>(n/1e6).toFixed(1);
const hex=buf=>[...new Uint8Array(buf)].map(b=>b.toString(16).padStart(2,'0')).join('');
function progress(text,fraction){
 const el=q('engine');el.firstChild.textContent=text;
 if(fraction!==undefined)el.querySelector('i').style.width=Math.round(fraction*100)+'%';
}
async function fetchBundle(){
 const manifest=await (await fetch(base+'manifest.json',{cache:'no-cache'})).json();
 const names=[...manifest.worker,...manifest.memory],total=names.reduce((n,f)=>n+manifest.files[f].bytes,0);
 let got=0;const files={};
 await Promise.all(names.map(async name=>{
  // The checksum the manifest publishes is part of the address, so a browser that has this exact file
  // may keep it for good: a different build has a different checksum, and so a different address.
  const r=await fetch(base+name+'?v='+manifest.files[name].sha256.slice(0,32));
  if(!r.ok)throw new Error('A part of the research engine could not be loaded ('+name+').');
  const reader=r.body.getReader(),parts=[];
  for(;;){const {done,value}=await reader.read();if(done)break;parts.push(value);got+=value.length;
   // Say how much, because on a slow connection a bare line gives a researcher nothing to judge by.
   // The bar is kept short of its end here on purpose: the download is about two thirds of the wait,
   // and a bar that fills and then stops for two seconds reads as a page that has stopped working.
   progress('Loading the research engine… '+mb(got)+' of '+mb(total)+' MB',0.6*got/total)}
  const body=new Uint8Array(parts.reduce((n,p)=>n+p.length,0));let at=0;for(const p of parts){body.set(p,at);at+=p.length}
  if(hex(await crypto.subtle.digest('SHA-256',body))!==manifest.files[name].sha256)throw new Error('A part of the research engine did not match its checksum ('+name+'). Reload the page.');
  files[name]=body;
 }));
 return {manifest,files};
}
// From here on the browser itself refuses every connection from this page; the worker is created
// afterwards and inherits that rule. Navigation (for example to the sample tour) is not a connection.
function lock(){
 if(H.locked)return;
 const meta=document.createElement('meta');meta.httpEquiv='Content-Security-Policy';meta.content="connect-src 'none'";
 document.head.append(meta);H.locked=true;
}
// The rule is not taken on trust. The page asks the browser once for one of its own public, data-free
// files and requires the request not to go through. A browser that lets it through is not applying the
// rule, and this page will not open research records in it. The worker makes the same check for itself.
async function proveLock(){
 try{await fetch(base+'manifest.json',{cache:'no-store'});return ''}
 catch(e){return 'the browser refused the page its own file ('+(e&&e.name||'blocked')+')'}
}
const NO_RULE='This browser did not apply the rule that keeps your files inside this tab, so Helios will '+
 'not open research records here. Update the browser, or use the desktop application.';
function spawn(){
 const {manifest,files}=bundle;
 if(!blobURL)blobURL=URL.createObjectURL(new Blob(manifest.worker.flatMap(n=>[files[n],'\n;\n']),{type:'text/javascript'}));
 worker=new Worker(blobURL);
 literature='preparing';
 return new Promise((resolve,reject)=>{
  worker.onerror=e=>{H.engineError=e.message;reject(new Error('The research engine could not start in this browser.'));e.preventDefault?.()};
  worker.onmessage=e=>{
   const m=e.data;
   if(m.event==='ready'){H.engineMs=m.ms;H.workerLocked=m.locked;
    if(!m.locked){H.engineError=NO_RULE;reject(new Error(NO_RULE));return}
    resolve()}
   else if(m.event==='failed'){H.engineError=m.message;reject(new Error('The research engine could not start in this browser.'))}
   else if(m.event==='literature')literature=m.ok?'ready':'unavailable';
   // What each part of the start took, for the latency harness. No research value of any kind.
   else if(m.event==='stage'||m.event==='arrays'){H.stages=Object.assign(H.stages||{},{[m.stage||m.event]:m.ms});
    if(m.stage==='runtime')progress('Preparing the research tools…',0.9)}
   else if(m.id){const done=waiting.get(m.id);waiting.delete(m.id);done?.(m.text)}
  };
  const memory={};for(const n of manifest.memory)memory[n]=files[n].buffer.slice(0);
  worker.postMessage({start:memory});
 });
}
async function boot(){
 try{
  bundle=await fetchBundle();
  // The Sample Map page is loaded now, while loading is still allowed; it then talks only to this page.
  await new Promise(done=>{const f=q('mapFrame');f.onload=done;f.onerror=done;f.src=base+'sample-map.html'});
  lock();
  H.lockProof=await proveLock();
  if(!H.lockProof){H.engineError=NO_RULE;throw new Error(NO_RULE)}
  progress('Starting the research engine…',0.65);
  await spawn();
  q('engine').classList.add('ready');progress('Ready to open files.');
  for(const id of ['openData','choose','run'])q(id).disabled=false;
  H.engineReady=true;
 }catch(err){
  q('engine').classList.add('failed');progress(err.message||'The research engine could not start in this browser.');
  throw err;
 }
}
H.call=async(path,body,files)=>{
 await engine;
 // Imaging travels beside the request, not inside it: the raw bytes of each chosen file are handed to
 // the worker as transferable buffers, so a scan is never turned into text and never copied twice. The
 // page keeps no reference afterwards, which is what lets the browser reclaim the memory.
 const carried=(files||[]).map(f=>({name:f.name,buffer:f.buffer}));
 const text=await new Promise(done=>{const id=++seq;waiting.set(id,done);
  worker.postMessage({id,text:JSON.stringify({method:body===undefined?'GET':'POST',path,body}),
   files:carried.length?carried:undefined},carried.map(f=>f.buffer))});
 const {status,body:out}=JSON.parse(text);
 if(status!==200){const {error,...rest}=out||{};throw Object.assign(new Error(error||'The request was refused.'),{status},rest)}
 if(body!==undefined&&/studio-import|studio-drafts|\/drafts|\/link|\/revise|\/remove|pending\/[^/]+\/report|project\/open/.test(path))unsaved=true;
 return out;
};
window.HELIOS_BRIDGE={call:(path,body,files)=>H.call(path,body,files),close:()=>{q('mapLayer').hidden=true;q('mapFrame').blur()},
 studioCase:id=>{q('mapLayer').hidden=true;load(id).catch(fail)}};
H.start=()=>{engine=boot();engine.then(refresh).catch(()=>{})};
H.dataLabel=d=>d.local?.data_label;
H.exportExtra=d=>({data:d.local?.data_label,evidence_revision:d.local?.revision,
 data_origin:d.local?.data_origin||'unknown',origin_basis:d.local?.origin_basis||null});
H.entry=d=>catalog.find(m=>m.case_id===d.local.key)||{case_id:d.local.key,patient:d.view.meta.patient,specimen:d.view.meta.specimen,title:d.view.meta.title,tumour_type:d.view.meta.tumour_type,synthetic:d.view.meta.synthetic,created:new Date().toISOString()};

// ---------------------------------------------------------------- open my data: read, review, confirm
let intake=null;       // {files, mapping, kinds, patient, specimen, title, tumour, preview, agreed, revise}
async function read(list,extra=''){
 const out=[];
 for(const f of list){
  if(f.size>20*1024*1024)throw new Error(f.name+' is larger than 20 MB.');
  // Only text exports are read. Anything else is named to the engine, which explains why it is not
  // opened. The extension only decides whether to read the bytes; what a file IS comes from its
  // contents, read by the engine.
  const readable=new RegExp('\\.('+(extra?'csv|json|'+extra:'csv|json')+')$','i');
  out.push({name:f.name,text:readable.test(f.name)?await f.text():''});
 }
 return out;
}
// Processed pipeline exports are a different profile from a candidate table, and a VCF or a .tsv is
// never a Studio candidate table. The extension routes the files to the reader that looks at them
// first; neither reader decides what a file is from its name.
const PROCESSED_LOOKING=/\.(vcf|tsv|tab|txt)$/i;
H.submit=async list=>{
 const chosen=Array.from(list);
 files=[];attachments();
 if(!chosen.length)return;
 if(chosen.some(f=>PROCESSED_LOOKING.test(f.name))){
  processed={files:await read(chosen,'vcf|tsv|tab|txt'),roles:{},answers:{},title:'',agreed:false,
   revise:H.reviseKey||null,reviseOrigin:H.reviseOrigin||null};
  H.reviseKey=null;H.reviseOrigin=null;
  await processedInspect();
  return;
 }
 intake={files:await read(chosen),mapping:{},kinds:{},patient:'',specimen:'',title:'',tumour:'',agreed:false,
  // Where these records come from. Your own records unless you say otherwise; the engine refuses an
  // undeclared import of files that carry the example codes rather than guessing.
  origin:H.reviseOrigin||'research',revise:H.reviseKey||null};
 H.reviseKey=null;H.reviseOrigin=null;
 await inspectNow();
};
const declared=()=>({files:intake.files,mapping:intake.mapping,kinds:intake.kinds,patient:intake.patient,specimen:intake.specimen,origin:intake.origin});
async function inspectNow(){
 intake.preview=await H.call('/api/vaccine-cases/inspect',declared());
 review();
}
const statusText={exact:'Recognized',confirmed:'Confirmed',suggested:'Suggested',unknown:'Not recognized','left out':'Left out'};
// Where these records come from, said out loud before anything opens. Helios records the answer with the
// case and keeps the two kinds apart afterwards: in the case list, the Sample Map, every export, and in
// the project file. A file name or a code is never the answer; this choice is.
function originBlock(p){
 const marks=p.example_codes||[],listed=[...new Set(marks.map(m=>m.code))].slice(0,6);
 const pick=(value,label,note)=>`<label class="checkline"><input type="radio" name="pv-origin" value="${value}" ${intake.origin===value?'checked':''}> ${label} <span class="small">${note}</span></label>`;
 return `<section class="fileCard" aria-label="Where these records come from"><strong>Where these records come from</strong>
 ${marks.length?`<div class="notice">${plural(listed.length,'code')} in these files carry the example marker (${listed.map(safe).join(', ')}). Helios ships invented examples under codes like these. If these are your own records, change the codes; if this is an example, say so below.</div>`:
  '<p class="small">No example codes were found in these files.</p>'}
 ${pick('research','My own research records','Kept apart from every example, and the only kind the Sample Map links.')}
 ${pick('synthetic','A Helios example','Labelled as synthetic everywhere, never offered as a contribution.')}
 <p class="small">A case keeps this answer. Later evidence revisions of it have to be of the same kind.</p></section>`;
}
function review(){
 const p=intake.preview,errors=p.issues.filter(i=>i.level==='error'),warnings=p.issues.filter(i=>i.level!=='error');
 const codes=p.case||{},one=v=>(v||[]).length===1;
 const fact=(title,value)=>`<div>${title}<b>${value}</b></div>`;
 const code=(kind,label)=>one(codes[kind])?fact(label,safe(codes[kind][0])):
  `<div>${label}<input id="pv-${kind}" value="${safe(intake[kind])}" maxlength="64" placeholder="${(codes[kind]||[]).length?'Several in the files':'Not in the files'}" aria-label="${label}"></div>`;
 const existing=p.existing,revising=existing&&(intake.revise===existing.key||true);
 const suggested=p.files.flatMap(f=>f.columns.filter(c=>c.status==='suggested'));
 const fileCard=f=>`<section class="fileCard"><div class="hrow"><strong class="cut">${safe(f.name)}</strong><span class="spacer"></span>
  <label class="small">Table <select data-kind="${safe(f.name)}" aria-label="Kind of table in ${safe(f.name)}">${[['candidates','Candidate registry'],['features','Calculated features'],['rna','Tumor RNA calls'],['display','Surface-display calls'],['tcell','T-cell assay records']].map(([k,t])=>`<option value="${k}" ${k===f.kind?'selected':''}>${t}</option>`).join('')}</select></label>
  <span class="small">${plural(f.rows,'row')}</span></div>
  <div class="cols" role="table" aria-label="Columns of ${safe(f.name)}"><div role="row"><span>Your column</span><span>Read as</span><span>Status</span></div>
  ${f.columns.map(c=>`<div role="row"><code>${safe(c.header)}</code>
   <select data-file="${safe(f.name)}" data-header="${safe(c.header)}" aria-label="Read column ${safe(c.header)} as">${c.status==='unknown'?'<option value="?" selected>Choose…</option>':''}<option value="" ${c.status==='left out'?'selected':''}>Leave this column out</option>${c.choices.map(x=>`<option value="${x}" ${c.field===x&&c.status!=='left out'&&c.status!=='unknown'?'selected':''}>${x}</option>`).join('')}</select>
   <span class="tag ${c.status==='left out'?'out':c.status}">${statusText[c.status]||safe(c.status)}</span></div>`).join('')}</div></section>`;
 const issueRows=list=>list.map(i=>`<div role="row" class="${i.level}"><span>${safe(i.file||'')}</span><span>${safe(i.row??'—')}</span><span>${safe(i.field||'—')}</span><span class="${i.level}">${safe(i.message)}</span></div>`).join('');
 const ready=p.ok&&!p.needs_confirmation;
 q('modal').classList.add('wide');
 modal(existing?'Add revised data':'Check your files before opening',`
 <p class="small">Nothing has been opened yet. Helios read ${plural(p.files.length,'table')} in this tab and shows below how it would read ${p.files.length===1?'it':'them'}. Values are never altered and nothing is filled in for you.</p>
 <div class="facts">${code('patient','Case code')}${code('specimen','Specimen code')}${fact('Targets',p.targets??'—')}${Object.entries(p.counts||{}).map(([t,n])=>fact(t,n+' reported')).join('')}</div>
 ${originBlock(p)}
 ${existing?`<div class="notice">A case with these codes is already open (${safe(existing.title||existing.key)}, ${plural(existing.revisions,'evidence revision')}). These files will be added as revision ${existing.revisions+1}. The earlier revision stays exactly as it is, so you can see what changed.</div>`:''}
 ${p.files.map(fileCard).join('')}
 ${suggested.length?`<div class="footerrow start">${btn('confirmColumns','Confirm '+plural(suggested.length,'suggested column'),'check','outline')}</div>`:''}
 ${errors.length?`<h3>${plural(p.errors??errors.length,'problem')} to fix</h3><div class="issues" role="table" aria-label="Problems found"><div role="row"><span>File</span><span>Row</span><span>Field</span><span>Problem</span></div>${issueRows(errors)}</div>${p.more_issues?'<p class="small">More problems were found than are listed. Fix these and choose the files again.</p>':''}`:''}
 ${warnings.length?`<h3>${plural(warnings.length,'note')}</h3><div class="issues" role="table" aria-label="Notes"><div role="row"><span>File</span><span>Row</span><span>Field</span><span>Note</span></div>${issueRows(warnings)}</div>`:''}
 ${!errors.length&&p.needs_confirmation?'<p class="small">Confirm or change the suggested and unrecognized columns above to continue.</p>':''}
 ${ready?`<div class="okline">${icon('check',16)} Every row was read. ${plural(p.targets,'target')} in one case and one specimen.</div>`:''}
 ${(p.gaps||[]).length?`<h3>Not in these files</h3><ul class="gaps">${p.gaps.map(g=>`<li>${safe(g)}</li>`).join('')}</ul><p class="small">Missing measurements stay missing. Views that need them say so.</p>`:''}
 ${existing?'':`<div class="grid"><label>Case title <span class="small">(optional)</span><input id="pv-title" maxlength="80" value="${safe(intake.title)}"></label><label>Tumor type <span class="small">(optional)</span><input id="pv-tumour" maxlength="100" value="${safe(intake.tumour)}"></label></div>`}
 <label class="checkline"><input type="checkbox" id="pv-agree" ${intake.agreed?'checked':''}> I am authorized to work with these coded research records here. They hold no names, record numbers or other direct identifiers.</label>
 <div class="footerrow">${btn('close','Cancel','','outline')}${btn('openCase',existing?'Add as revision '+(existing.revisions+1):'Open case','forward','btn',ready?'':'disabled')}</div>`);
 const content=q('content');
 content.querySelectorAll('select[data-header]').forEach(el=>el.onchange=()=>{
  if(el.value==='?')return;
  (intake.mapping[el.dataset.file]??={})[el.dataset.header]=el.value;keep();inspectNow().catch(fail)});
 content.querySelectorAll('select[data-kind]').forEach(el=>el.onchange=()=>{intake.kinds[el.dataset.kind]=el.value;delete intake.mapping[el.dataset.kind];keep();inspectNow().catch(fail)});
 for(const kind of ['patient','specimen']){const el=q('pv-'+kind);if(el)el.onchange=()=>{intake[kind]=el.value.trim();keep();inspectNow().catch(fail)}}
 content.querySelectorAll('input[name="pv-origin"]').forEach(el=>el.onchange=()=>{keep();review()});
}
function keep(){
 intake.agreed=!!q('pv-agree')?.checked;
 if(q('pv-title'))intake.title=q('pv-title').value;if(q('pv-tumour'))intake.tumour=q('pv-tumour').value;
 const origin=q('content')?.querySelector('input[name="pv-origin"]:checked');
 if(origin)intake.origin=origin.value;
}
async function confirmColumns(){
 keep();
 for(const f of intake.preview.files)for(const c of f.columns)if(c.status==='suggested')(intake.mapping[f.name]??={})[c.header]=c.field;
 await inspectNow();
}
async function openCase(){
 keep();
 if(!intake.agreed)throw new Error('Confirm that you are authorized to work with these records here.');
 const existing=intake.preview.existing;
 let opened;
 try{
  opened=await H.call('/api/vaccine-cases/studio-import',{...declared(),title:intake.title,tumour_type:intake.tumour,revise:existing?.key});
 }catch(err){
  // The engine refused because these files carry example codes and nothing said they are an example.
  // Show the codes it found and let the researcher answer; Helios never answers this for them.
  if(err.open_as&&err.example_codes)intake.preview={...intake.preview,example_codes:err.example_codes};
  else if(err.preview)intake.preview=err.preview;
  if(err.open_as||err.preview)review();
  throw err;
 }
 const revision=opened.local.revision;
 intake=null;closeWide();await refresh();activate(opened);
 notify(revision>1?'Evidence revision '+revision+' added. Revision '+(revision-1)+' is unchanged.':'Case opened in this tab. Nothing was uploaded.');
 if(revision>1)await whatChanged();
}
// ------------------------------------------------- processed results: confirm the roles and the manifest
// The manifest is built here, from questions, so nobody types JSON and nobody types a hash. Every answer
// the files themselves declare is offered as a choice and still confirmed; Helios proposes and never
// decides. The engine reads nothing until Open case.
let processed=null;    // {files, review, roles, answers, title, agreed, revise, reviseOrigin}
const ROLE_NAMES={manifest:'Case manifest',somatic_vcf:'Paired somatic VCF',
 rna_expression:'Tumor RNA expression',epitope_predictions:'Candidate predictions (all_epitopes.tsv)'};
const NORMAL_SOURCES=[['blood_cell_dna','Blood cell DNA'],['matched_normal_tissue_dna','Matched normal tissue DNA']];
async function processedInspect(){
 processed.review=await H.call('/api/vaccine-cases/processed-inspect',{files:processed.files});
 for(const [role,name] of Object.entries(processed.review.roles))processed.roles[role]??=name;
 for(const quest of processed.review.questions){
  if(processed.answers[quest.field]!==undefined)continue;
  // The alleles the report itself used are offered together, written out so they can be read and
  // changed. The two DNA codes are never proposed: which sample is the tumour is the researcher's to say.
  if(quest.field==='hla'&&quest.proposed.length)processed.answers.hla=quest.proposed.join(', ');
  else if(quest.proposed.length===1&&quest.field!=='tumor_dna'&&quest.field!=='normal_dna')
   processed.answers[quest.field]=quest.proposed[0];
 }
 if(processed.reviseOrigin)processed.answers.data_origin=processed.reviseOrigin;
 processedReview();
}
function processedAnswers(){
 const content=q('content');if(!content)return;
 content.querySelectorAll('[data-answer]').forEach(el=>{
  const value=el.tagName==='SELECT'?el.value:el.value.trim();
  if(el.dataset.answer==='hla')processed.answers.hla=value;
  else processed.answers[el.dataset.answer]=value;
 });
 content.querySelectorAll('select[data-role]').forEach(el=>{
  if(el.value)processed.roles[el.dataset.role]=el.value;else delete processed.roles[el.dataset.role];
 });
 processed.title=q('pr-title')?.value||processed.title;
 processed.agreed=!!q('pr-agree')?.checked;
}
// The two ways into a review, named rather than discovered from what appears. The path these files are on
// is marked, the other is still shown with what it would need, and the missing input is named outright.
function pathBlock(full,partial,r){
 const path=(on,title,detail,opens)=>`<li class="${on?'ok':''}"><strong>${on?'\u2713 ':''}${safe(title)}</strong>
  <br><span class="small">${safe(detail)} ${safe(opens)}</span></li>`;
 const missing=(r.missing_roles||[]).map(safe).join(', ');
 return `<section class="fileCard" aria-label="Which entry path these files are on"><strong>Which path these files are on</strong>
 <ul class="gaps">
 ${path(full,'A candidate report','The paired somatic VCF, the tumour RNA table and a candidate predictions report.',
  'Opens a candidate review.')}
 ${path(partial,'No candidate report yet','The paired somatic VCF and the tumour RNA table on their own.',
  'Opens a review of the variants and the tumour RNA, with no candidates. Helios holds the answers you confirm '
  +'here so the report can be added later without setting the case up again.')}
 </ul>
 ${partial?`<div class="notice">Missing: <strong>Candidate predictions (all_epitopes.tsv)</strong>. Helios will not
  invent candidates: no case is opened and no case is stored. You will be able to add the report to this same
  review, or export a coded job for the generator your laboratory already approves.</div>`
  :!full&&missing?`<div class="notice">Missing: <strong>${missing}</strong>. Neither path can be opened without
  ${r.missing_roles.length===1?'it':'them'}. Choose the missing ${r.missing_roles.length===1?'file':'files'} and
  try again.</div>`:''}</section>`;
}
function processedReview(){
 const r=processed.review,named=processed.files.map(f=>f.name);
 const unread=r.files.filter(f=>!f.role);
 const answer=quest=>{
  const value=processed.answers[quest.field]??'';
  const opts=list=>list.map(([v,t])=>`<option value="${safe(v)}" ${String(value)===String(v)?'selected':''}>${safe(t)}</option>`).join('');
  if(quest.field==='data_origin')
   return `<select data-answer="data_origin" aria-label="${safe(quest.label)}"><option value="">Choose…</option>${opts([['research','My own research records'],['synthetic','A Helios example']])}</select>`;
  if(quest.field==='normal_source')
   return `<select data-answer="normal_source" aria-label="${safe(quest.label)}"><option value="">Choose…</option>${opts(NORMAL_SOURCES)}</select>`;
  if(quest.field==='tumor_dna'||quest.field==='normal_dna')
   return `<select data-answer="${quest.field}" aria-label="${safe(quest.label)}"><option value="">Choose…</option>${opts(quest.proposed.map(v=>[v,v]))}</select>`;
  if(quest.field==='build'||(quest.proposed.length>1&&quest.field!=='hla'))
   return `<select data-answer="${quest.field}" aria-label="${safe(quest.label)}"><option value="">Choose…</option>${opts((quest.proposed.length?quest.proposed:['GRCh37','GRCh38','hg19','hg38']).map(v=>[v,v]))}</select>`;
  return `<input data-answer="${quest.field}" value="${safe(value||(quest.proposed.length===1?quest.proposed[0]:''))}" maxlength="200"
   placeholder="${quest.unknown_allowed?'unknown':safe(quest.proposed[0]||'')}" aria-label="${safe(quest.label)}">`;
 };
 const questionRow=quest=>`<div role="row"><span>${safe(quest.label)}<small>${safe(quest.help)}</small></span>
  <span>${answer(quest)}</span>
  <span class="small">${quest.from_file?'Proposed from '+safe(quest.from_file):quest.unknown_allowed?'Unknown is valid':'You supply this'}</span></div>`;
 const roleRow=role=>`<div role="row"><span>${safe(ROLE_NAMES[role])}</span>
  <span><select data-role="${role}" aria-label="File read as ${safe(ROLE_NAMES[role])}"><option value="">Not chosen</option>${named.map(n=>`<option value="${safe(n)}" ${processed.roles[role]===n?'selected':''}>${safe(n)}</option>`).join('')}</select></span>
  <span class="small">${(f=>f?safe(f.because||'')+'<br>SHA-256 '+safe((f.sha256||'').slice(0,16))+'\u2026':'')(r.files.find(f=>f.name===processed.roles[role]))}</span></div>`;
 // A candidate review needs all three files. Without the predictor report the researcher can still open
 // the variants and RNA review, so the step is not blocked — the button says which one it will open.
 const chosen=x=>!!processed.roles[x];
 const full=r.ready&&['somatic_vcf','rna_expression','epitope_predictions'].every(chosen);
 const partial=!full&&chosen('somatic_vcf')&&chosen('rna_expression')&&!chosen('epitope_predictions');
 const ready=full||partial;
 q('modal').classList.add('wide');
 modal('Check these processed results before opening',`
 <p class="small">Nothing has been opened yet. Helios read ${plural(r.files.length,'file')} in this tab and proposes
 what each one is, from its contents. You confirm every role and every detail below; Helios fills in nothing
 and converts nothing.</p>
 <h3>Which file is which</h3>
 <div class="issues cols3" role="table" aria-label="File roles"><div role="row"><span>Role</span><span>File</span><span>Why it was proposed</span></div>
 ${['somatic_vcf','rna_expression','epitope_predictions'].map(roleRow).join('')}</div>
 ${pathBlock(full,partial,r)}
 ${unread.length?`<h3>${plural(unread.length,'file')} not read</h3><ul class="gaps">${unread.map(f=>`<li><strong>${safe(f.name)}</strong> — ${safe(f.explanation||'')}</li>`).join('')}</ul>`:''}
 <h3>The case these files describe</h3>
 <p class="small">These answers become the case manifest. Helios computes each file's SHA-256 itself, so there
 is no JSON and no hash to type. Unknown is a valid answer wherever it says so, and no site, stage or
 diagnosis is ever derived from a sequence.</p>
 <div class="issues cols3 tall" role="table" aria-label="Case details to confirm"><div role="row"><span>Detail</span><span>Your answer</span><span>Where it came from</span></div>
 ${r.questions.map(questionRow).join('')}</div>
 ${r.existing?`<div class="notice">A case with these codes is already open (${safe(r.existing.title||r.existing.key)}, ${plural(r.existing.revisions,'evidence revision')}). These files would be added as revision ${r.existing.revisions+1}.</div>`:''}
 <div class="grid"><label>Case title <span class="small">(optional)</span><input id="pr-title" maxlength="80" value="${safe(processed.title)}"></label></div>
 <label class="checkline"><input type="checkbox" id="pr-agree" ${processed.agreed?'checked':''}> I am authorized to work with these coded research records here. They hold no names, record numbers or other direct identifiers.</label>
 <div class="footerrow">${btn('close','Cancel','','outline')}${btn('openProcessed',partial?'Review variants and RNA':r.existing?'Add as revision '+(r.existing.revisions+1):'Open case','forward','btn',ready?'':'disabled')}</div>`);
 const content=q('content');
 content.querySelectorAll('select[data-role]').forEach(el=>el.onchange=()=>{processedAnswers();processedReview()});
 content.querySelectorAll('[data-answer]').forEach(el=>el.onchange=()=>processedAnswers());
}
async function openProcessed(){
 processedAnswers();
 if(!processed.agreed)throw new Error('Confirm that you are authorized to work with these records here.');
 const a=processed.answers,blank=v=>v===''||v===undefined||v===null;
 const manifest={normal_source:a.normal_source,build:a.build,data_origin:a.data_origin,confirmed:true,
  hla:String(a.hla||'').split(/[,;\s]+/).filter(Boolean)};
 for(const key of ['patient','specimen','tumor_dna','normal_dna','tumor_rna','predictor','predictor_version','binding_units'])
  manifest[key]=String(a[key]??'').trim();
 // Unknown travels as unknown. A blank answer to one of these is not a value Helios invents.
 for(const key of ['primary_site','biopsy_site','time_point','diagnosis','context_source'])
  manifest[key]=blank(a[key])?'unknown':String(a[key]).trim();
 // The digests from the review step travel with the import, so the case can only be built from the
 // bytes the roles and answers were confirmed against.
 const seen={};for(const f of processed.review.files)if(f.sha256)seen[f.name]=f.sha256;
 const opened=await H.call('/api/vaccine-cases/processed-import',{
  files:processed.files,roles:processed.roles,manifest,title:processed.title,seen,
  revise:processed.revise||processed.review.existing?.key||null});
 // No candidates exist in these files. Nothing was stored and no case was opened; what was read is
 // shown as a variants and RNA review instead, so the work of confirming the files is not wasted.
 if(opened.review){
  processed=null;closeWide();generation=opened.generation||generation;
  await loadWaiting();
  variantsAndRnaReview(opened.review,opened.context);return;
 }
 const revision=opened.local.revision;
 processed=null;closeWide();await refresh();activate(opened);
 notify(revision>1?'Evidence revision '+revision+' added. Revision '+(revision-1)+' is unchanged.':'Case opened in this tab. Nothing was uploaded.');
 if(revision>1)await whatChanged();
}
// A reconciliation with no candidates in it. The files were still read, so what they do say is shown:
// which variants were called and how much tumour and matched-normal evidence stands behind each one,
// what the tumour RNA measured for each gene, what was refused, and the exact export that is missing.
// No case is stored and no candidate or score is invented here.
let reviewOnly=null;
function variantsAndRnaReview(rec,context){
 reviewOnly=rec;
 const m=rec.manifest,c=rec.counts,num=v=>blank(v)?'—':safe(v);
 const vrow=v=>`<div role="row"><span>${safe(v.row)}</span><span class="mono">${safe(v.chromosome)}:${safe(v.position)}</span>
  <span class="mono">${safe(v.reference)}\u2192${safe(v.alternate)}</span>
  <span>${num(v.tumor_dna_alt_reads)} alt / ${num(v.tumor_dna_ref_reads)} ref</span>
  <span>${num(v.normal_dna_alt_reads)} alt / ${num(v.normal_dna_ref_reads)} ref</span></div>`;
 const grow=g=>`<div role="row"><span>${safe(g.row)}</span><span class="mono">${safe(g.gene_id)}</span>
  <span>${num(g.expression)}</span><span>${safe(g.units||'not declared')}</span>
  <span>${blank(g.call)?'no call in the file':safe(g.call)}</span></div>`;
 q('modal').classList.add('wide');
 modal('What these files support, without candidate predictions',`
 <div class="notice">No candidate predictions exist in these files, so no case was opened and no candidate was
 invented. Nothing was stored in this tab. To review candidates, add ${safe(rec.needed_export||'the predictor report')}
 ${context?'below: this review is held, and you are not asked these questions again.':'and open the files again.'}</div>
 <p class="small">${safe(m.patient)} · ${safe(m.specimen)} · ${safe(blank(m.diagnosis)?'diagnosis unknown':m.diagnosis)} ·
 genome build ${safe(m.build)} · ${m.data_origin==='synthetic'?'a Helios example':'research records'}.
 Read from ${plural(Object.keys(rec.file_sha256||{}).length,'file')}:
 ${plural(c.variant_rows_read,'variant row')} (${c.variants_accepted} read, ${c.variants_refused} refused) and
 ${plural(c.expression_rows_read,'gene row')} (${c.genes_accepted} read, ${c.genes_refused} refused).</p>
 <h3>Variants read (${rec.variants.length})</h3>
 <div class="issues cols5 tall" role="table" aria-label="Variants read">
 <div role="row"><span>Row</span><span>Position</span><span>Change</span><span>Tumor DNA reads</span><span>Matched-normal reads</span></div>
 ${rec.variants.map(vrow).join('')}</div>
 <p class="small">Read counts are quoted from the VCF's per-sample AD field for the samples confirmed as the tumour
 and the matched normal. No variant allele fraction is computed for you and no threshold calls a variant real.</p>
 <h3>Tumor RNA read (${rec.genes.length})</h3>
 <div class="issues cols5 tall" role="table" aria-label="Tumor RNA read">
 <div role="row"><span>Row</span><span>Gene</span><span>Value</span><span>Units</span><span>Expressed call</span></div>
 ${rec.genes.map(grow).join('')}</div>
 <p class="small">Values and units are as written in the table. Helios rescales nothing, applies no universal
 expression threshold, and treats a missing call as missing rather than as "not expressed".</p>
 <h3>What was not read</h3>
 ${Object.keys(rec.inputs).map(role=>gapBlock(rec,role)).join('')}
 <p class="small">Helios performed no sequencing, no alignment, no variant calling and no binding prediction. It
 read the files named above and reconciled them.</p>
 ${context?`<section class="fileCard" aria-label="Adding the candidate report later"><strong>When the report arrives</strong>
 <p class="small">The answers you just confirmed are held in this tab, with the fingerprints of the two files
 they were confirmed against. Add ${safe(rec.needed_export||'the report')} and the case opens from this same
 review: you are not asked these questions again, and none of your answers is taken on trust — the two files
 have to be the same bytes, and the report is read by the same profile, with the same refusals.</p>
 <div class="footerrow start">${btn('pickReport','Add the candidate report','upload','btn',`data-key="${safe(context.key)}"`)}
 ${btn('jobFile','Export a job for your lab','download','outline',`data-key="${safe(context.key)}"`)}</div></section>
 ${generationBlock()}`:''}
 <div class="footerrow">${btn('close','Done','','outline')}${btn('reviewRecord','Evidence record','download','btn')}</div>`);
}
// The same coded record the review just showed, so this reconciliation can be filed even though no case
// was stored. It carries no sequence text and no candidate.
function reviewRecord(){
 if(!reviewOnly)return;
 const m=reviewOnly.manifest;
 download('Helios-variants-and-rna-'+(m.patient||'case')+'-'+(m.specimen||'specimen')+'.json',
  JSON.stringify({format:'helios-evidence-record/1',profile:reviewOnly.profile,
   review:'variants and RNA only, no candidate predictions',stored:false,
   exported:new Date().toISOString(),
   note:'Coded research records. No case was opened and no candidate or score exists in this file. Values are '
       +'quoted as written in the files named here; nothing was converted.',
   needed_for_candidates:reviewOnly.needed_export,record:reviewOnly},null,1));
 notify('Review record saved. No case was opened and nothing was stored in this tab.');
}
// ------------------------------------------- the second entry path, continued: adding the report later
// A variants-and-RNA review leaves a reviewed context in the engine: the answers that were confirmed and
// the fingerprints of the two files they were confirmed against. This is how a researcher comes back to
// it — with the report their laboratory produced, or to export the coded job that asks for one. Helios
// generates nothing here, and says which requirements would each have to be verified before it could.
let awaiting=[];       // the reviewed contexts this workspace holds
let joining=null;      // {key, files, checked}
async function loadWaiting(){
 if(!H.engineReady)return;
 try{awaiting=(await H.call('/api/vaccine-cases/pending')).pending||[]}catch(e){awaiting=[]}
 const chip=q('waitingChip');if(!chip)return;
 chip.hidden=!awaiting.length;
 chip.textContent=awaiting.length===1?'1 review waiting for its candidate report'
  :awaiting.length+' reviews waiting for their candidate reports';
}
H.onHome=()=>{loadWaiting().catch(()=>{})};
const contextOf=key=>awaiting.find(c=>c.key===key);
function waitingList(){
 if(!awaiting.length){notify('No review in this tab is waiting for a candidate report.');return}
 const card=c=>`<section class="fileCard"><div class="hrow"><strong>${safe(c.patient)} · ${safe(c.specimen)}</strong>
  <span class="spacer"></span><span class="small">Reviewed ${safe(when(c.created))}</span></div>
  <p class="small">${plural(c.counts?.variants_accepted||0,'variant')} and
  ${plural(c.counts?.genes_accepted||0,'gene')} were read and reviewed. Missing:
  <strong>${safe(c.missing_title)}</strong> — ${safe(c.needed_export)}.</p>
  <p class="small">The answers you confirmed are held, with the fingerprints of the two files they were
  confirmed against. Nothing else was kept: no file contents, and no candidates, because there are none.</p>
  <div class="footerrow start">${btn('pickReport','Add the candidate report','upload','btn',`data-key="${safe(c.key)}"`)}
  ${btn('jobFile','Export a job for your lab','download','outline',`data-key="${safe(c.key)}"`)}
  ${btn('dropContext','Forget this review','','link',`data-key="${safe(c.key)}"`)}</div></section>`;
 q('modal').classList.add('wide');
 modal('Reviews waiting for a candidate report',`
 <p class="small">Each of these is a specimen whose paired somatic VCF and tumour RNA table you already
 reviewed and confirmed. Adding the report opens the case without asking those questions again — and
 without taking any of their answers on trust: the two files have to be the same bytes, and the report is
 read by the same profile, with the same refusals, as any other import.</p>
 ${awaiting.map(card).join('')}
 ${generationBlock()}
 <div class="footerrow">${btn('close','Done','','outline')}</div>`);
}
function generationBlock(){
 const g=generation;if(!g)return '';
 return `<section class="fileCard" aria-label="Generating a candidate report"><strong>Can Helios generate the report?</strong>
 <p class="small">${safe(g.reason)}</p>
 <ul class="gaps">${(g.requirements||[]).map(r=>`<li><strong>${safe(r.requirement)}</strong> — ${safe(r.needs)}
  <br><span class="small">Not verified here: ${safe(r.why_not)}</span></li>`).join('')}</ul>
 <p class="small">What works instead: ${(g.what_works_instead||[]).map(safe).join(' ')}</p></section>`;
}
let generation=null;
async function jobFile({key}){
 const out=await H.call(`/api/vaccine-cases/pending/${encodeURIComponent(key)}/job`,{});
 generation=out.generation;
 download(out.filename,out.text);
 notify('Job manifest saved. It names the codes, the build, the alleles and the input fingerprints. '
  +'Helios will not run anything: your laboratory runs its own tool, offline.');
}
function pickReport({key}){
 joining={key,files:null,checked:null};
 const input=q('reportFile');
 input.value='';
 input.onchange=()=>{const list=Array.from(input.files||[]);input.value='';if(list.length)joinFiles(list).catch(fail)};
 input.click();
}
async function joinFiles(list){
 const context=contextOf(joining.key);
 if(!context)throw new Error('That reviewed context is no longer in this tab.');
 joining.files=await read(list,'vcf|tsv|tab|txt');
 joining.checked=await H.call(`/api/vaccine-cases/pending/${encodeURIComponent(joining.key)}/preflight`,
  {files:joining.files});
 generation=joining.checked.generation;
 joinReview();
}
function joinReview(){
 const out=joining.checked,context=contextOf(joining.key);
 const line=c=>`<li class="${c.ok?'ok':'bad'}">${c.ok?'\u2713':'\u2715'} ${safe(c.text)}</li>`;
 q('modal').classList.add('wide');
 modal('Does this report belong to this review?',`
 <p class="small">${safe(context?.patient||'')} · ${safe(context?.specimen||'')}. Nothing has been opened and
 nothing has been stored by this check. The manifest you confirmed is not asked for again; every answer in
 it is checked again against these files.</p>
 <h3>What was checked</h3>
 <ul class="gaps">${(out.checks||[]).map(line).join('')}</ul>
 ${out.files_ready===false?`<div class="notice">This report was not added. Fix what is marked above and choose the files
  again. Your review is unchanged.</div>`
  :out.ready?'':`<div class="notice">This report was not added, because the run record below does not hold together.
  Correct it here — the files are the right ones — or clear every run field to add the report with no run
  record at all. Your review is unchanged.</div>`}
 <h3>The run that produced it <span class="small">(optional)</span></h3>
 <p class="small">Helios did not run this tool and cannot check how it ran. If you declare the run, every
 field is required: an incomplete declaration reads as provenance, so a partial one is not recorded. A
 report without a run record opens, and says that no run was declared.</p>
 <div class="issues cols3 tall" role="table" aria-label="Run record">
 <div role="row"><span>Field</span><span>Your answer</span><span>What it means</span></div>
 ${RUN_ASK.map(([field,help])=>`<div role="row"><span>${safe(field.replace(/_/g,' '))}</span>
  <span><input data-run="${field}" maxlength="200" value="${safe(joining.run?.[field]||'')}"
   aria-label="${safe(field.replace(/_/g,' '))}"></span><span class="small">${safe(help)}</span></div>`).join('')}</div>
 ${out.run_problem?`<div class="notice">${safe(out.run_problem)}</div>`:''}
 <div class="footerrow">${btn('close','Cancel','','outline')}
 ${btn('joinOpen','Add the report and open the case','forward','btn',
  out.files_ready===false?'disabled':'')}</div>`);
}
// The run fields, asked in the engine's own order, with the engine's own words for each one.
const RUN_ASK=[['tool','The generator that produced this report, by name.'],
 ['tool_version','Its version, as your run record gives it.'],
 ['reference_build','The build the run used. It has to be the build this case confirmed.'],
 ['reference_sha256','The checksum of the reference the run read.'],
 ['annotation_release','The annotation release the run read.'],
 ['predictor','The binding predictor the run called.'],
 ['predictor_version','Its version.'],
 ['alleles','The allele set the run was given, separated by commas.'],
 ['ran_offline','Yes, if the run had no network access. Helios cannot check this.'],
 ['approved_by','Who at the institution approved running this tool on these records.']];
function runAnswers(){
 const content=q('content');if(!content)return null;
 const out={};let any=false;
 content.querySelectorAll('[data-run]').forEach(el=>{
  const value=el.value.trim();if(value)any=true;
  out[el.dataset.run]=el.dataset.run==='alleles'?value.split(/[,;\s]+/).filter(Boolean):value;
 });
 joining.run=Object.fromEntries(Object.entries(out).map(([k,v])=>[k,Array.isArray(v)?v.join(', '):v]));
 return any?out:null;
}
async function joinOpen(){
 const run=runAnswers();
 // The declaration is checked before anything opens, so an incomplete one is refused while the review is
 // still on screen rather than after a case exists.
 if(run){
  joining.checked=await H.call(`/api/vaccine-cases/pending/${encodeURIComponent(joining.key)}/preflight`,
   {files:joining.files,run});
  if(!joining.checked.ready){joinReview();throw new Error(joining.checked.run_problem
   ||'This report was not added. The checks above say why.')}
 }
 const opened=await H.call(`/api/vaccine-cases/pending/${encodeURIComponent(joining.key)}/report`,
  {files:joining.files,...(run?{run}:{})});
 joining=null;closeWide();await loadWaiting();await refresh();activate(opened);
 notify(opened.run_declared
  ? 'Case opened from the review you had, with the run you declared recorded beside it. Helios ran nothing.'
  : 'Case opened from the review you had. No run record was declared, and none is implied.');
}
async function dropContext({key}){
 await H.call(`/api/vaccine-cases/pending/${encodeURIComponent(key)}/remove`,{});
 await loadWaiting();
 if(awaiting.length)waitingList();else{closeWide();notify('That review is no longer held in this tab.')}
}
function closeWide(){q('modal').close();q('modal').classList.remove('wide')}
q('modal').addEventListener('close',()=>q('modal').classList.remove('wide'));

// ---------------------------------------------------------------- the open case: revisions and inputs
const revs=d=>d.local.revisions;
// The badge says where the case's records came from, not what their codes look like. A case restored from
// a project saved before Helios recorded that is marked as unrecorded rather than counted as either kind.
const originBadge={research:['research','Research records'],synthetic:['','Synthetic IDs'],unknown:['warn','Origin not recorded']};
H.caseBadge=d=>{
 const [cls,text]=originBadge[d.local.data_origin]||originBadge.unknown;
 return `<span class="badge ${cls}" title="${safe(d.local.origin_basis||'')}">${text}</span><button class="badge rev" data-act="versions" title="Evidence revisions and saved drafts">Evidence r${d.local.revision} of ${revs(d).length}</button>`;
};
H.caseActions=d=>btn('addRevision','<span class="wideOnly">Add revised data</span>','upload','outline','aria-label="Add revised data" title="Add corrected or newer files for this case"')
 +(revs(d).length>1?btn('whatChanged','<span class="wideOnly">What changed?</span>','compare','outline','aria-label="What changed?" title="Compare two evidence revisions"'):'');
H.caseNotice=d=>d.local.latest?'':`<div class="notice">You are viewing evidence revision ${d.local.revision}. Revision ${revs(d).length} is the latest. ${btn('openRevision','Open the latest','','link',`data-n="${revs(d).length}"`)}</div>`;
H.history=d=>`<h3>Evidence revisions</h3><div class="timeline">${revs(d).slice().reverse().map(r=>`<div class="${r.n===d.local.revision?'now':''}"><div class="hrow"><strong>Revision ${r.n}</strong><span class="spacer"></span>${r.n===d.local.revision?'<small>Open now</small>':btn('openRevision','Open','','outline',`data-n="${r.n}"`)}</div>
 <small>${safe(when(r.imported))} · ${plural(r.targets,'target')} · ${r.files.map(f=>safe(f.name)).join(', ')} · ${plural(d.local.drafts_by_revision[r.n-1],'saved draft')}</small></div>`).join('')}</div>
 ${revs(d).length>1?`<div class="footerrow start">${btn('whatChanged','What changed between revisions?','compare','outline')}</div>`:'<p class="small">Add revised data to keep both versions and see exactly what changed.</p>'}`;
H.source=d=>{
 const m=d.view.meta,r=revs(d)[d.local.revision-1];
 modal('Case inputs',`<h3>${safe(m.title||m.patient)} · ${safe(d.local.data_label)}</h3><p>${[m.patient,m.specimen,m.tumour_type].filter(Boolean).map(safe).join(' · ')}</p>
 <p class="small">Evidence revision ${r.n} of ${revs(d).length}, opened ${safe(when(r.imported))}. Read in this tab from:</p>
 <section class="fileCard" aria-label="Where these records come from"><strong>Where these records come from</strong>
  <p class="small">${safe(d.local.origin_basis||'Not recorded.')}</p></section>
 ${r.files.map(f=>`<section class="fileCard"><div class="hrow"><strong class="cut">${safe(f.name)}</strong><span class="spacer"></span><span class="small">${safe(f.kind)} · ${plural(f.rows,'row')}</span></div>
  <p class="small">${f.columns.map(c=>c.field&&c.field!==c.header?`${safe(c.header)} → ${safe(c.field)}`:safe(c.header)+(c.field?'':' (left out)')).join(' · ')}</p><p class="small mono cut" title="SHA-256 of the file as opened">${safe(f.sha256)}</p></section>`).join('')}
 <p class="small">${safe(d.view.matrix.post_vaccination_note||'')} ${safe(d.view.matrix.blinding_note||'')}</p>
 <div class="footerrow">${btn('removeCase','Remove this case','close','outline')}${btn('close','Done','','btn')}</div>`);
};
async function openRevision({n}){closeWide();activate(await H.call('/api/vaccine-cases/'+encodeURIComponent(current())+'/studio?rev='+n))}
// A revision belongs to the case it corrects, so it is offered as the same kind of records. A case whose
// origin was never recorded is left at the default, and the engine refuses rather than guess for it.
function addRevision(){
 H.reviseKey=current();
 const held=data?.local?.data_origin;
 H.reviseOrigin=held==='research'||held==='synthetic'?held:null;
 q('upload').click();
}
async function removeCase(){
 if(!confirm('Remove this case, its revisions and its drafts from this tab? Files you exported are not affected.'))return;
 await H.call('/api/vaccine-cases/'+encodeURIComponent(current())+'/remove',{});
 q('modal').close();dirty=false;await refresh();home();notify('Case removed from this tab.');
}

// ---------------------------------------------------------------- What changed? between two revisions
let pair=null;
const callName={yes:'Positive',no:'Negative',open:'Unresolved',empty:'No selection'},callClass={yes:'yes',no:'no',open:'warn',empty:'unk'};
const spot=s=>s?`${safe(s.file||'')}${s.row?' · row '+s.row:''}${s.column?' · '+safe(s.column):''}`:'no row';
async function whatChanged(){
 const d=data,last=revs(d).length;
 if(last<2){modal('What changed?',`<p>This case has one evidence revision. Add corrected or newer files for the same case and specimen; Helios keeps both and shows exactly what differs.</p><div class="footerrow">${btn('addRevision','Add revised data','upload','btn')}</div>`);return}
 pair??={from:last-1,to:last};
 if(pair.to>last||pair.key!==d.local.key)pair={from:last-1,to:last};
 pair.key=d.local.key;
 const out=await H.call('/api/vaccine-cases/'+encodeURIComponent(d.local.key)+'/changes',{from:pair.from,to:pair.to,ids:selected});
 const pick=(name,cur)=>`<label>${name}<select id="chg-${name==='Before'?'from':'to'}">${revs(d).map(r=>`<option value="${r.n}" ${r.n===cur?'selected':''}>Revision ${r.n} · ${safe(when(r.imported))}</option>`).join('')}</select></label>`;
 const calls=out.measurements.map(m=>{const c=m.calls[0]||{};return `<div class="callRow ${c.changed?'moved':''}"><span>${safe(m.measurement)}</span><span class="call ${callClass[c.before]||'unk'}">${callName[c.before]||'—'}</span>${icon('forward',15)}<span class="call ${callClass[c.after]||'unk'}">${callName[c.after]||'—'}</span><small>${safe(c.why||'')}</small></div>`}).join('');
 // Records are reported once, by the first measurement's comparison, which lists every measurement.
 const records=out.measurements[0].records,mine=records.filter(r=>r.in_selection),others=records.filter(r=>!r.in_selection);
 const row=r=>`<div role="row"><span class="${r.in_selection?'sel':''}">${label(r.target)}${r.in_selection?'<small>in your draft</small>':''}</span><span>${safe(r.measurement)}<small>${safe(out.change_kinds[r.kind]||r.kind)}</small></span><span>${safe(out.states[r.before]||r.before)} → ${safe(out.states[r.after]||r.after)}</span><span><small>Before</small>${spot(r.before_source)}</span><span><small>After</small>${spot(r.after_source)}</span></div>`;
 const head='<div role="row"><span>Target</span><span>Measurement</span><span>Reported</span><span>Earlier source</span><span>Later source</span></div>';
 const vrow=v=>`<div role="row"><span class="${v.in_selection?'sel':''}">${label(v.target)}${v.in_selection?'<small>in your draft</small>':''}</span><span>${safe(v.title)}<small>${safe(out.change_kinds[v.kind]||v.kind)}</small></span><span>${safe(v.before??'blank')} → ${safe(v.after??'blank')}</span><span><small>Before</small>${spot(v.before_source)}</span><span><small>After</small>${spot(v.after_source)}</span></div>`;
 const review=out.saved.filter(s=>s.needs_review),fine=out.saved.filter(s=>!s.needs_review);
 q('modal').classList.add('wide');
 modal('What changed?',`<p class="small">Your draft is held fixed (${selected.length?selected.map(label).join(', '):'no targets selected'}). The two evidence revisions of this case are compared record by record, matched by target code and specimen, never by row position.</p>
 <div class="pair">${pick('Before',out.from)}${pick('After',out.to)}</div>
 ${out.identical?'<div class="same" role="status">Nothing changed. Every record and value is the same in both revisions, even if the rows are in a different order.</div>':`
 <h3>Calls for your draft</h3><div>${calls}</div>
 <p class="small">A call is positive when at least one selected target has a reported positive result, negative only when every selected target was tested negative, and otherwise unresolved. Measurements are never combined.</p>
 <h3>${plural(records.length,'record')} changed</h3>
 ${mine.length?`<div class="chg" role="table" aria-label="Changed records in your draft">${head}${mine.map(row).join('')}</div>`:records.length?'<p class="small">None of the changed records belongs to a target in your draft.</p>':'<p class="small">No yes/no call changed.</p>'}
 ${others.length?`<details ${mine.length?'':'open'}><summary>${plural(others.length,'changed record')} outside your draft</summary><div class="chg" role="table" aria-label="Changed records outside your draft">${head}${others.map(row).join('')}</div></details>`:''}
 ${out.values.length?`<h3>${plural(out.values.length,'value')} changed</h3><div class="chg" role="table" aria-label="Changed values">${head.replace('Reported','Value')}${out.values.map(vrow).join('')}</div>`:''}`}
 ${out.saved.length?`<h3>Saved drafts</h3>${review.map(s=>`<p class="small reviewLine warn">${icon('conflict',15)}<span><b>${safe(s.name)}</b> (revision ${s.revision}, v${s.draft}) needs another look. ${safe(s.reason)}</span></p>`).join('')}${fine.map(s=>`<p class="small reviewLine">${icon('check',15)}<span><b>${safe(s.name)}</b> (revision ${s.revision}, v${s.draft}). ${safe(s.reason)}</span></p>`).join('')}`:''}
 <p class="small">Both revisions stay in this workspace. Nothing was overwritten.</p>
 <div class="footerrow">${btn('changeReport','Change report (CSV)','download','outline')}${btn('close','Done','','btn')}</div>`);
 q('chg-from').onchange=q('chg-to').onchange=()=>{
  const a=+q('chg-from').value,b=+q('chg-to').value;
  if(a===b){notify('Choose two different revisions.');return}
  pair={key:d.local.key,from:Math.min(a,b),to:Math.max(a,b)};whatChanged().catch(fail)};
}
async function changeReport(){
 const out=await H.call('/api/vaccine-cases/'+encodeURIComponent(current())+'/export',{format:'changes',from:pair.from,to:pair.to,ids:selected});
 download(out.filename,out.text,out.mime+';charset=utf-8');
}

// ------------------------------------------------ the record behind a case built from processed files
// A case opened from processed exports keeps the whole reconciliation record. The page reads it back
// from the engine, verified against its digest, and never rebuilds any of it from the candidate table:
// the profile above the table, the sources behind one candidate, and both exports come from that record.
let record=null,recordFor='';
const recordNow=d=>d&&recordFor===d.local.key+'#'+d.local.revision?record:null;
const hasRecord=d=>!!revs(d)[d.local.revision-1]?.profile;
const fileOf=(rec,role)=>(rec.file_names||{})[role]||role;
const blank=v=>v===null||v===undefined||v==='';
const SOURCE_TITLE={variant:'The variant',candidate:'The candidate row',expression:'The gene expression'};
const NORMAL_WORDS={blood_cell_dna:'blood cell DNA',matched_normal_tissue_dna:'matched normal tissue DNA'};
async function loadRecord(d){
 const want=d.local.key+'#'+d.local.revision;
 if(recordFor===want)return record;
 record=null;recordFor=want;
 if(!hasRecord(d))return null;
 const out=await H.call('/api/vaccine-cases/'+encodeURIComponent(d.local.key)+'/ledger?rev='+d.local.revision);
 if(recordFor===want)record=out.ledger?Object.assign({digest:out.ledger_sha256,revalidation:out.revalidation},out.ledger):null;
 return record;
}
H.onCase=d=>{
 const slot=q('profile');if(!slot)return;
 slot.innerHTML=hasRecord(d)?'<p class="small">Reading the record behind this case…</p>':'';
 if(!hasRecord(d))return;
 loadRecord(d).then(rec=>{
  if(recordNow(data)!==rec||!q('profile'))return;
  q('profile').innerHTML=rec?revalidationNotice(rec)+profileCard(rec):'';
  // The compare action counts distinct targets, which only the record can tell it, so it is drawn
  // again once the record is in hand rather than left saying the record is still being read.
  const bar=q('compareBar');if(bar&&H.compareAction)bar.innerHTML=H.compareAction(d,selected.slice())||'';
 }).catch(err=>{
  if(q('profile'))q('profile').innerHTML=`<div class="notice">${safe(err.message)}</div>`;
 });
};
// A case read before Helios refused a repeated key whose facts disagree keeps the reading it was given:
// an earlier revision is never rewritten. What the workspace can do is say so and name the rows to look
// at again. The old lock stands; correcting the evidence takes a new reviewed revision.
function revalidationNotice(rec){
 const r=rec.revalidation;
 if(!r||!r.warning)return '';
 return `<div class="notice warn" role="status">${icon('conflict',16)}
 <div><b>This case was read under earlier import rules.</b> <span>${safe(r.warning)}</span>
 ${r.rows_to_check.length?`<p class="small">Rows named by this record: ${r.rows_to_check.map(safe).join(', ')}.
  ${Object.entries(r.repeated_keys).map(([what,list])=>`<br>${safe(what)}: row ${list.map(safe).join(', ')}`).join('')}</p>`:''}
 <p class="small">Nothing here is changed by this warning. Opening the same files again creates a new reviewed
  revision and leaves this one exactly as it is, and any draft frozen against this revision keeps the evidence
  it was frozen against.</p>
 <div class="footerrow start">${btn('addRevision','Open the files again','upload','outline')}</div></div></div>`;
}
// What this case is, in the words the researcher confirmed at import. Nothing here is derived from a
// sequence, and every count is of rows actually read.
function profileCard(rec){
 const m=rec.manifest,c=rec.counts;
 const fact=(title,value)=>`<div>${title}<b>${safe(blank(value)?'unknown':value)}</b></div>`;
 const normal=[m.normal_dna,NORMAL_WORDS[m.normal_source]||m.normal_source].filter(Boolean).join(' · ');
 const linked=c.candidate_rows_read-c.candidates_accepted;
 return `<section class="profile" aria-label="Tumor profile">
 <div class="hrow"><h2>Tumor profile</h2><div class="spacer"></div>
  ${btn('notRead','What was not read','info','link')}${btn('printSummary','Printable summary','file','outline')}${btn('recordFile','Evidence record','download','outline')}</div>
 <div class="facts">
  ${fact('Patient',m.patient)}${fact('Specimen',m.specimen)}${fact('Primary cancer',m.diagnosis)}
  ${fact('Primary site',m.primary_site)}${fact('Biopsy site',m.biopsy_site)}${fact('Time point',m.time_point)}
  ${fact('Tumor DNA',m.tumor_dna)}${fact('Matched normal',normal)}${fact('Tumor RNA',m.tumor_rna)}
  ${fact('Genome build',m.build)}${fact('Class I alleles',(m.hla||[]).join(', '))}${fact('Source records',m.context_source)}
  ${fact('Candidate report',[m.predictor,m.predictor_version].filter(Boolean).join(' '))}${fact('Binding reported in',m.binding_units)}
  ${fact('These records are',m.data_origin==='synthetic'?'a Helios example':'research records')}
 </div>
 <p class="small">Read from ${plural(Object.keys(rec.file_sha256||{}).length,'file')}:
 ${plural(c.variant_rows_read,'variant row')} (${c.variants_accepted} read, ${c.variants_refused} refused),
 ${plural(c.expression_rows_read,'gene row')} (${c.genes_accepted} read, ${c.genes_refused} refused),
 ${plural(c.candidate_rows_read,'candidate row')} (${c.candidates_accepted} read, ${c.candidates_refused} refused).
 ${c.variants_with_no_candidate} variant${c.variants_with_no_candidate===1?'':'s'} had no candidate row.
 ${c.candidates_with_variant_rna} candidate${c.candidates_with_variant_rna===1?'':'s'} carry a variant-specific RNA measurement,
 ${c.candidates_with_gene_expression} a gene-level expression value, ${c.candidates_with_affinity} a predicted affinity in
 ${safe(m.binding_units)}, and ${c.candidates_with_percentile} a predicted percentile — a percentile is a rank among
 predictions, never a concentration.${linked?'':''}</p>
 <p class="small">Every line above is an answer confirmed when these files were opened. No site, stage, spatial
 map or disease burden is derived from a sequence, and no threshold decides what counts as expressed.</p>
 </section>`;
}
// Why a row is not in this case. Counted by reason, with the physical rows named, so the share of each
// file that Helios could not use is visible rather than implied.
function gapBlock(rec,role){
 const got=rec.inputs[role]||{},refused=got.refused||{},rows=got.refused_rows||{};
 const reasons=Object.keys(refused);
 if(got.present===false)
  return `<section class="fileCard"><div class="hrow"><strong class="cut">${safe(ROLE_NAMES[role]||role)}</strong><div class="spacer"></div>
   <span class="small">not chosen</span></div>
   <p class="small">No such file was opened, so nothing was read from one and no candidate exists. Helios needs
   ${safe(got.needed_export||'that export')}.</p></section>`;
 return `<section class="fileCard"><div class="hrow"><strong class="cut">${safe(fileOf(rec,role))}</strong><div class="spacer"></div>
  <span class="small">${got.accepted} of ${plural(got.rows,'row')} read</span></div>
  ${reasons.length?`<ul class="gaps">${reasons.map(why=>`<li>${plural(refused[why],'row')} — ${safe(why)}${(rows[why]||[]).length?` <span class="mono">(row ${(rows[why]||[]).slice(0,8).join(', ')}${(rows[why]||[]).length>8?'…':''})</span>`:''}</li>`).join('')}</ul>`
   :'<p class="small">Every row in this file was read.</p>'}
  ${(got.unmapped_columns||[]).length?`<p class="small">${plural(got.unmapped_columns.length,'column')} this profile does not read: ${got.unmapped_columns.slice(0,10).map(safe).join(', ')}${got.unmapped_columns.length>10?'…':''}</p>`:''}
  ${(got.alleles_unused||[]).length?`<p class="small">Alleles in the report that the manifest does not confirm: ${got.alleles_unused.map(safe).join(', ')}</p>`:''}</section>`;
}
function notRead(){
 const rec=recordNow(data);if(!rec)return;
 const block=role=>gapBlock(rec,role);
 q('modal').classList.add('wide');
 modal('What was not read, and why',`
 <p class="small">Nothing was dropped silently. Each row Helios could not use is counted under the reason it was
 refused, and the rows are named so they can be found in the file.</p>
 ${Object.keys(rec.inputs).map(block).join('')}
 ${(rec.unlinked_variant_rows||[]).length?`<p class="small"><b>${plural(rec.unlinked_variant_rows.length,'variant')}</b> in the VCF has no candidate row in the report (row ${rec.unlinked_variant_rows.join(', ')}). The variant was still read.</p>`:''}
 ${(rec.unlinked_gene_rows||[]).length?`<p class="small"><b>${plural(rec.unlinked_gene_rows.length,'gene')}</b> in the RNA table matched no candidate (row ${rec.unlinked_gene_rows.join(', ')}).</p>`:''}
 ${(rec.issues||[]).length?`<h3>${plural(rec.issues.length,'refused row')}${rec.more_issues?' (first '+rec.issues.length+' of more)':''}</h3>
  <div class="issues" role="table" aria-label="Refused rows"><div role="row"><span>File</span><span>Row</span><span>Reason</span><span>What it means</span></div>
  ${rec.issues.map(i=>`<div role="row"><span>${safe(fileOf(rec,i.file))}</span><span>${safe(i.row??'—')}</span><span>${safe(i.reason||'')}</span><span>${safe(i.message||'')}</span></div>`).join('')}</div>`:''}
 <p class="small">A refused row is a row Helios will not interpret. It is not a negative result, and nothing was
 converted to make one fit.</p>
 <div class="footerrow">${btn('close','Done','','btn')}</div>`);
}
// Which files stand behind one candidate, what disagrees, what is missing, and which specimens were
// sampled. Every value is quoted as it was written, with the column it was written in.
H.sourceBlock=r=>{
 const rec=recordNow(data);if(!rec)return '';
 const c=(rec.candidates||[]).find(x=>x.candidate_id===r.id);if(!c)return '';
 const m=rec.manifest;
 const cols=s=>typeof s.columns==='string'?s.columns:Object.values(s.columns||{}).join(', ');
 const rows=Object.entries(c.sources||{}).map(([kind,s])=>`<div role="row"><span>${SOURCE_TITLE[kind]||safe(kind)}</span>
  <span class="cut">${safe(fileOf(rec,s.file))}</span><span>row ${safe(s.row)}</span><span class="small">${safe(cols(s))}</span></div>`).join('');
 const missing=[];
 if(blank(c.predicted_affinity))missing.push('a predicted affinity for this epitope');
 if(blank(c.predicted_percentile))missing.push('a predicted percentile');
 if(blank(c.variant_rna_fraction))missing.push('a variant-specific RNA fraction for this variant');
 if(blank(c.variant_rna_depth))missing.push('a variant-specific RNA depth');
 if(blank(c.gene_expression))missing.push('a gene-level expression value for '+(c.gene||c.gene_id||'this gene'));
 if(blank(c.gene_expressed_call))missing.push('an expressed / not-expressed call in the RNA table');
 // Two candidates in the same gene share its expression and can still differ in what was measured at
 // the variant itself. That is a different measurement, not a disagreement, and the page says so.
 const sameGene=(rec.candidates||[]).filter(x=>x!==c&&x.gene_id&&x.gene_id===c.gene_id);
 const differs=sameGene.filter(x=>String(x.variant_rna_fraction)!==String(c.variant_rna_fraction)
  ||String(x.variant_rna_depth)!==String(c.variant_rna_depth));
 return `<section class="sources" aria-label="Which files support this candidate">
 <h3>Which files support this candidate</h3>
 <div class="issues cols4 tall" role="table" aria-label="Sources"><div role="row"><span>Evidence</span><span>File</span><span>Row</span><span>Columns read</span></div>${rows}</div>
 <div class="facts small">
  ${c.predicted_affinity!=null?`<div>Predicted affinity<b>${safe(c.predicted_affinity)} ${safe(c.predicted_affinity_units||'')}</b></div>`:''}
  ${c.predicted_percentile!=null?`<div>Predicted percentile<b>${safe(c.predicted_percentile)}</b></div>`:''}
  ${c.gene_expression!=null?`<div>Gene expression<b>${safe(c.gene_expression)} ${safe(c.gene_expression_units||'')}</b></div>`:''}
  ${c.variant_rna_fraction!=null?`<div>Variant RNA fraction<b>${safe(c.variant_rna_fraction)}</b></div>`:''}
  ${c.variant_rna_depth!=null?`<div>Variant RNA depth<b>${safe(c.variant_rna_depth)}</b></div>`:''}
  ${c.tumor_dna_alt_reads!=null?`<div>Tumor DNA reads<b>${safe(c.tumor_dna_alt_reads)} of ${safe(c.tumor_dna_alt_reads+c.tumor_dna_ref_reads)}</b></div>`:''}
  ${c.normal_dna_alt_reads!=null?`<div>Matched-normal reads<b>${safe(c.normal_dna_alt_reads)} of ${safe(c.normal_dna_alt_reads+c.normal_dna_ref_reads)}</b></div>`:''}
 </div>
 ${differs.length?`<p class="small"><b>Same gene, different variant evidence.</b> ${safe(differs.length===1?differs[0].candidate_id.slice(0,10):plural(differs.length,'other candidate'))}
  ${differs.length===1?'is':'are'} in ${safe(c.gene||c.gene_id)} too, so ${differs.length===1?'it carries':'they carry'} the same gene-level expression
  (${safe(c.gene_expression??'none recorded')} ${safe(c.gene_expression_units||'')}), which is measured for the gene. The RNA fraction and depth
  above are measured at this variant, and the report gives ${blank(c.variant_rna_fraction)?'none for it':'one for it'}. Gene expression and
  variant-specific RNA are different measurements and Helios keeps them apart.</p>`:''}
 ${(c.conflicts||[]).length?`<p class="small warn"><b>Disagrees:</b> ${c.conflicts.map(safe).join(' · ')}</p>`:''}
 ${missing.length?`<p class="small"><b>Not in these files:</b> ${missing.map(safe).join(' · ')}. A measurement that is absent was not
  performed; it is not a negative result, and no model filled it in.</p>`:''}
 <p class="small">Specimens sampled for this case: tumor DNA ${safe(m.tumor_dna)}, matched normal ${safe(m.normal_dna)}
  (${safe(NORMAL_WORDS[m.normal_source]||m.normal_source)}), tumor RNA ${safe(m.tumor_rna)}, all from specimen ${safe(m.specimen)}.</p>
 </section>`;
};
// ------------------------------------------------------- three targets, side by side, with their sources
// Which three targets should a researcher review first? The engine reads the reconciliation record stored
// with the open revision, verified against its digest, and returns up to three DISTINCT assay targets.
// Distinct means distinct variants: the tumour and matched-normal read counts, the gene-level RNA and the
// variant-specific RNA belong to the variant, while a predicted affinity belongs to one allele-and-epitope
// row, so three rows of one variant are one target with three rows inside it, never three agreeing targets.
// Nothing below is computed in this tab. Every value, unit, source row and stated absence is printed as the
// record wrote it, and a value no file carried reads "not reported in these files" rather than zero.
const REVIEW_SLOTS=3;
const NOT_REPORTED_TEXT='not reported in these files';
let swapIn='';
const varKey=r=>[r.chromosome,r.position,r.reference,r.alternate].join('\u0000');
const rowFor=(rec,id)=>(rec?.candidates||[]).find(c=>c.candidate_id===id);
// How many distinct targets a shortlist actually names, and how many of its rows fold into one of them.
function shortlistShape(rec,sel){
 const keys=new Set();let known=0;
 for(const id of sel){const row=rowFor(rec,id);if(!row)continue;known++;keys.add(varKey(row))}
 return {targets:keys.size,folded:known-keys.size,unknown:sel.length-known};
}
// The one primary action the first screen leads with. It is redrawn with the draft, so what it offers to
// compare is always what is selected now, counted as targets rather than as rows.
H.compareAction=(d,sel)=>{
 if(!hasRecord(d))return '';
 const rec=recordNow(d),shape=rec?shortlistShape(rec,sel):null;
 const line=!rec?'Reading the record behind this case…'
  :!sel.length?`Select up to ${REVIEW_SLOTS} targets in the table below, then compare what stands behind them side by side.`
  :`${plural(shape.targets,'distinct target')} from ${plural(sel.length,'selected row')}`
   +(shape.folded?`; ${plural(shape.folded,'row')} ${shape.folded===1?'is a transcript or allele':'are transcripts or alleles'} of a target already there`:'')
   +`. A comparison holds ${REVIEW_SLOTS}.`;
 return `<section class="compareBar" aria-label="Compare the shortlist"><div class="hrow">
 <div><strong>Which targets should be reviewed first?</strong><p class="small">${line}</p></div>
 <div class="spacer"></div>
 ${btn('compareTargets','Compare the shortlist','compare','btn','aria-label="Compare the evidence behind the shortlist"')}
 </div></section>`;
};
// --------------------------------------------- testing a locked shortlist in a laboratory, and scoring it
// Two files leave this panel and one comes back. The manifest says what to assay and carries both methods'
// selections as they stood at the freeze; the template is blinded, so whoever fills it in cannot read a
// prediction out of it. Both are written by the engine in this tab. Nothing is sent anywhere - there is no
// endpoint to send it to - and an imported outcome scores a comparison and nothing else: no weight in
// Helios is fitted from it.
let lab=null;
const labPath=d=>'/api/vaccine-cases/'+encodeURIComponent(d.local.key)+'/validation';
async function labTesting(){
 lab=await H.call(labPath(data)+'?rev='+data.local.revision);
 labPanel();
}
function labPanel(){
 q('modal').classList.add('wide');
 modal('Test this shortlist in a laboratory', lab.frozen?labFrozen():labOpen());
}
function labOpen(){
 const shape=recordNow(data)?shortlistShape(recordNow(data),selected.slice()):null;
 const ready=selected.length&&(!shape||shape.targets===selected.length);
 return `<p class="small">Helios can put ${REVIEW_SLOTS} targets in front of you. Whether that order finds more
 than binding alone on <em>this</em> case is a question only your laboratory answers. Locking the shortlist
 writes two files: a coded manifest of what to assay, and a blinded template to fill in.</p>
 <h3>The shortlist to lock</h3>
 <div class="choices">${selected.map((id,j)=>`<div class="choice"><span class="ordinal">${j+1}</span>
  <code class="mono">${safe(id)}</code></div>`).join('')
  ||'<div class="emptyDraft">Select targets in the table first. A shortlist is locked once.</div>'}</div>
 ${shape&&shape.folded?`<div class="notice warn">${plural(shape.folded,'row')} in this selection
  ${shape.folded===1?'is another transcript or allele':'are other transcripts or alleles'} of a target already
  in it. A shortlist of ${REVIEW_SLOTS} slots is ${REVIEW_SLOTS} distinct targets, so this one is refused.</div>`:''}
 <label>What the assay will answer
 <input id="labEndpoint" maxlength="200" placeholder="pre-existing T-cell recognition by IFN-g ELISPOT, any sample"></label>
 <p class="small">Write the endpoint in your own words. It is recorded with the freeze and printed on the
 manifest, so a later reader knows which question the calls answer. Leave it blank and the case engine's own
 endpoint is recorded instead.</p>
 <div class="notice">The freeze happens once. After it, the shortlist cannot be changed and outcomes can be
 read back; before it, no outcome can be imported at all. That order is what keeps the readout honest.</div>
 <div class="footerrow">${btn('close','Cancel','','outline')}
 ${btn('lockShortlist','Lock the shortlist and export','lock','btn',ready?'':'disabled')}</div>`;
}
function labFrozen(){
 const m=lab.manifest,s=lab.score,sel=m?m.selections:null;
 const c=lab.contribution||{},i=lab.induced_response||{};
 const ids=list=>(list||[]).map(id=>`<code class="mono">${safe(id)}</code>`).join(' ')||'—';
 return `<section class="fileCard" aria-label="The locked shortlist">
 <div class="hrow"><strong>Frozen${lab.recorded?.frozen_at?' '+safe(when(lab.recorded.frozen_at)):''}</strong>
  <span class="spacer"></span><span class="small">${safe(m?.endpoint||'endpoint not recorded')}</span></div>
 <p class="small">Your shortlist: ${ids(sel?.locked_shortlist)}</p>
 <p class="small">What ${safe(sel?.method_of_comparator||'the binding order')} would have chosen:
  ${ids(sel?.binding_order_shortlist)}</p>
 <p class="small">Both selections were recorded at the freeze and are never recomputed once an outcome exists.
  ${m?`The manifest also names ${plural((m.counterfactual_pool||[]).length,'candidate')} that neither order
  chose: assaying only the picks of one order cannot show what the other would have found.`:''}</p>
 ${lab.frozen_inputs&&lab.frozen_inputs.changed?`<div class="notice warn">${safe(lab.frozen_inputs.note)}</div>`:''}
 <div class="footerrow start">${btn('labManifest','Testing manifest (JSON)','download','outline')}
  ${btn('labTemplate','Blinded outcome template (CSV)','download','outline')}
  ${btn('labOutcomes','Read the filled-in template','upload','btn')}</div></section>
 ${lab.versions.length?`<h3>Outcomes read back</h3>
 ${lab.versions.map(v=>`<p class="small">Version ${safe(v.version)}${v.reason?' · '+safe(v.reason):' · first import'}
  <br><code class="mono">${safe(String(v.content_sha256).slice(0,16))}…</code></p>`).join('')}`:''}
 ${s?labScore(s):'<p class="small">No outcomes have been read back yet. The score appears once they are.</p>'}
 <details><summary>Two things this panel will not do</summary>
 <p class="small"><b>${safe(c.what_it_would_be)}</b> ${safe(c.why_it_is_disabled)} It waits on:</p>
 <ul class="small">${(c.waits_on||[]).map(t=>`<li>${safe(t)}</li>`).join('')}</ul>
 <ul class="small">${(c.meanwhile||[]).map(t=>`<li>${safe(t)}</li>`).join('')}</ul>
 <p class="small"><b>${safe(i.endpoint)}</b> is a different endpoint from the one above, ${safe(i.distinct_from)},
 and cannot be read from this file. It needs:</p>
 <ul class="small">${(i.requires||[]).map(t=>`<li>${safe(t)}</li>`).join('')}</ul>
 <p class="small">${safe(i.separates?.why||'')} ${safe(i.refused_without||'')}</p></details>
 <div class="footerrow">${btn('close','Done','','outline')}</div>`;
}
function labScore(s){
 const side=(title,found)=>`<div class="readRow"><span>${safe(title)}</span>
  <b>${found.positives.length} of ${found.picks.length} positive</b>
  <small class="src">${found.untested.length?plural(found.untested.length,'pick')+' not assayed':'all assayed'}${
   found.indeterminate.length?' · '+plural(found.indeterminate.length,'indeterminate call'):''}</small></div>`;
 return `<h3>What these assays support</h3>
 ${side('Your locked shortlist',s.methods.locked_shortlist)}
 ${side('The binding order',s.methods.binding_order_shortlist)}
 <div class="notice ${s.comparable?'':'warn'}">${safe(s.claim)}${s.missing_counterfactual.length?
  ` Missing: ${s.missing_counterfactual.map(safe).join(', ')}.`:''}</div>
 <p class="small">${s.tested} assayed · ${s.tested_positive} positive · ${s.tested_negative} negative ·
 ${s.indeterminate} indeterminate · ${s.untested} not assayed. An untested candidate is neither a positive
 nor a negative, and is never counted as one.</p>
 ${s.difference?`<p class="small">${safe(s.difference.note)}</p>`:''}
 <ul class="small">${s.not_claimed.map(t=>`<li>${safe(t)}</li>`).join('')}</ul>`;
}
async function lockShortlist(){
 const endpoint=(q('labEndpoint')?.value||'').trim();
 lab=await H.call(labPath(data)+'-lock',{candidate_ids:selected.slice(),revision:data.local.revision,
  endpoint:endpoint||undefined,note:note||undefined});
 lab=await H.call(labPath(data)+'?rev='+data.local.revision);
 labPanel();
 notify('Shortlist frozen. The manifest and the blinded template are ready to download.');
}
function labManifest(){
 download('Helios-testing-manifest-'+(lab.manifest.case_id||'case')+'.json',
  JSON.stringify(lab.manifest,null,1));
}
function labTemplate(){
 const t=lab.template;
 download(t.filename,t.text,'text/csv;charset=utf-8');
}
function labOutcomes(){
 const input=q('outcomeFile');
 input.value='';
 input.onchange=()=>{const f=(input.files||[])[0];input.value='';if(f)readOutcomes(f).catch(fail)};
 input.click();
}
async function readOutcomes(file){
 const text=await file.text();
 let reason;
 // A correction to an already-accepted set needs a reason of its own, and the engine refuses it without
 // one. Asking here means the reason is the researcher's words, not a sentence this page made up.
 if(lab.versions.length&&typeof prompt==='function'){
  reason=prompt('If these outcomes differ from the set already read back, this is a correction and the '
   +'record has to say why. Give the reason:');
  if(reason===null)return;
 }
 await H.call(labPath(data)+'-outcomes',{text,revision:data.local.revision,reason:reason||undefined});
 lab=await H.call(labPath(data)+'?rev='+data.local.revision);
 labPanel();
}
// The way into the panel above, offered beside the other things a draft can lead to. It appears only for a
// case with a reconciliation record behind it, because a manifest names the target, predictor and units of
// every row it asks a laboratory to assay, and a candidate table alone does not carry them.
H.draftLink=d=>hasRecord(d)?btn('labTesting','Plan laboratory testing','lock','link'):'';
// Where one reading came from: the file as the researcher named it, the row in that file, and the columns
// read from it. A reading with no source is one the files did not carry, and says so.
const srcCols=s=>s&&s.columns?(typeof s.columns==='string'?s.columns:Object.values(s.columns).join(', ')):'';
const srcLine=(rec,s)=>s?`<small class="src"${srcCols(s)?` title="Columns read: ${safe(srcCols(s))}"`:''}>${safe(fileOf(rec,s.file))} · row ${safe(s.row)}</small>`:'';
const readRow=(rec,title,v,extra='')=>`<div class="readRow${v.reported?'':' absent'}"><span>${safe(title)}</span><b>${safe(v.text)}</b>${extra}${srcLine(rec,v.source)}</div>`;
const idLine=id=>`<p class="small idLine"><code class="mono">${safe(id)}</code>${btn('copyId','Copy','copy','link',`data-id="${safe(id)}"`)}</p>`;
function targetCard(t,n,rec){
 const p=t.predicted,gene=t.rna.gene_level,variant=t.rna.variant_specific,dna=t.dna;
 const rows=(t.all_rows_for_this_target||p.rows).map(r=>`<div class="predRow">
  <div class="hrow"><strong>${safe(r.allele||'allele not reported')}</strong><span class="spacer"></span><small>row ${safe(r.row)}</small></div>
  <p class="small">${[r.transcript,r.protein_change,r.epitope_length?r.epitope_length+'-mer':''].filter(Boolean).map(safe).join(' · ')||'no transcript or protein change reported'}</p>
  ${readRow(rec,'Predicted affinity',r.affinity)}
  ${readRow(rec,'Predicted percentile',r.percentile)}
  <p class="small">${[r.predictor,r.predictor_version].filter(Boolean).map(safe).join(' ')||'Predictor not named in these files'}</p>
  ${idLine(r.candidate_id)}</div>`).join('');
 const dnaPair=v=>v==null?NOT_REPORTED_TEXT:safe(v);
 return `<article class="targetCard" aria-label="Target ${n}: ${safe(t.target_id)}">
 <div class="cardHead"><p class="slotNo">Target ${n} of ${REVIEW_SLOTS}</p>
  <h3>${safe(t.variant.gene||t.variant.gene_id||'Gene not named in these files')}</h3>
  <p class="small">${safe(t.target_id)}${t.variant.build?' · '+safe(t.variant.build):''}${t.variant.gene_id&&t.variant.gene!==t.variant.gene_id?' · '+safe(t.variant.gene_id):''}</p>
  ${idLine(t.asked_for)}
  <p class="small">${safe(t.ordering.text)}. The rule is ${safe(t.ordering.rule)}. ${safe(t.ordering.model_text)}</p></div>
 <h4>Predicted, per allele and epitope</h4>
 <p class="small">${safe(p.note)}</p>
 ${rows}
 ${(t.all_rows_for_this_target||[]).length>1?`<p class="small">${plural(t.all_rows_for_this_target.length,'row')} in the report name this one variant. They carry the same tumour measurements below, so they are one assay target.</p>`:''}
 <h4>Measured at the tumour</h4>
 ${readRow(rec,'Gene-level RNA',gene,`<small>${safe(gene.call_text||'')}</small>`)}
 ${readRow(rec,'Variant-specific RNA depth',variant.depth)}
 ${readRow(rec,'Variant-specific RNA fraction',variant.fraction)}
 <p class="small">${variant.reported?safe(variant.text)+'.':'No variant-specific RNA is reported for this variant.'} Gene-level RNA and variant-specific RNA are different measurements: a gene can be expressed while the mutant allele itself was never seen in RNA, and Helios never reads one as the other.</p>
 <div class="readRow${dna.tumor_alt_reads==null?' absent':''}"><span>Tumour DNA</span><b>${dnaPair(dna.tumor_alt_reads)} of ${dnaPair(dna.tumor_alt_reads==null||dna.tumor_ref_reads==null?null:dna.tumor_alt_reads+dna.tumor_ref_reads)} reads</b><small>sample ${safe(dna.tumor_sample||'not named')}</small>${srcLine(rec,dna.source)}</div>
 <div class="readRow${dna.normal_alt_reads==null?' absent':''}"><span>Matched normal</span><b>${dnaPair(dna.normal_alt_reads)} of ${dnaPair(dna.normal_alt_reads==null||dna.normal_ref_reads==null?null:dna.normal_alt_reads+dna.normal_ref_reads)} reads</b><small>sample ${safe(dna.normal_sample||'not named')} · ${safe(dna.normal_source_text||'source not recorded')}</small></div>
 ${dna.note?`<p class="small">${safe(dna.note)} It says whether this variant is somatic in this specimen. It is not a measurement of what a healthy organ expresses.</p>`:''}
 <h4>Not in these files</h4>
 <div class="notMeasured">${t.not_in_this_profile.map(a=>`<div class="readRow absent"><span>${safe(a.assay)}</span><b>${NOT_REPORTED_TEXT}</b><small>${safe(a.why)}</small></div>`).join('')}</div>
 ${t.missing.length?`<p class="small warn">${icon('unknown',15)} Also not reported for this target: ${t.missing.map(safe).join(' · ')}.</p>`:''}
 ${t.conflicts.length?`<p class="small warn">${icon('conflict',15)} <b>Disagrees:</b> ${t.conflicts.map(safe).join(' · ')}</p>`:''}
 <p class="small">Nothing above shows that this target would raise an immune response. No such measurement is in these files.</p>
 </article>`;
}
// The comparison itself: the targets, then every row the shortlist named that is not beside them, and why.
function comparisonBody(out,rec){
 // An empty slot keeps its place so three targets are always three slots. The reason is given once,
 // on the first of them, rather than repeated word for word in each.
 const empties=Array.from({length:out.slots_empty},(_x,k)=>`<article class="targetCard empty" aria-label="Empty slot ${out.targets.length+k+1}">
  <div class="cardHead"><p class="slotNo">Target ${out.targets.length+k+1} of ${REVIEW_SLOTS}</p><h3>Empty</h3></div>
  <p class="small">${k?'Nothing to show in this slot either.':safe(out.why_empty||'')}</p></article>`).join('');
 return `<p class="small">Case ${safe(out.key)}, evidence revision ${safe(out.revision)}. ${plural(out.distinct_targets_in_case,'distinct target')} across ${plural(out.candidate_rows_in_case,'candidate row')} in this record. Read from the record stored with this revision, verified against its digest.</p>
 <div class="three">${out.targets.map((t,k)=>targetCard(t,k+1,rec)).join('')}${empties}</div>
 ${out.merged.length?`<h3>Rows shown inside a target, not beside it</h3>${out.merged.map(m=>`<p class="small">${idLine(m.candidate_id)}${safe(m.why)}</p>`).join('')}`:''}
 ${out.not_found.length?`<h3>Not in this record</h3>${out.not_found.map(m=>`<p class="small warn">${idLine(m.candidate_id)}${safe(m.why)}</p>`).join('')}`:''}
 <p class="small">${safe(out.note)} Each reading names the file and the row it was read from; the columns read from
 that row are listed in full in the target's own panel and in the evidence record export.</p>`;
}
async function compareTargets(){
 const rec=await loadRecord(data);
 const out=await H.call('/api/vaccine-cases/'+encodeURIComponent(current())+'/compare',
  {revision:data.local.revision,candidate_ids:selected.slice()});
 q('modal').classList.add('wide');
 modal('Compare the shortlist',comparisonBody(out,rec)
  +`<div class="footerrow">${btn('close','Done','','btn')}</div>`);
}
// "Why this target?" — the ordering rule that put it where it is, what supports it, and what is missing.
// It is the same reading the comparison shows, for one target, reached from the target's own panel.
H.targetLinks=(r,i)=>hasRecord(data)?`<div class="footerrow start">
 ${btn('whyTarget','Why this target?','info','outline',`data-i="${i}"`)}
 ${btn('swapTarget','What changes if I swap it?','compare','outline',`data-i="${i}"`)}</div>`:'';
async function whyTarget({i}){
 const id=rows[+i].id,rec=await loadRecord(data);
 const out=await H.call('/api/vaccine-cases/'+encodeURIComponent(current())+'/compare',
  {revision:data.local.revision,candidate_ids:[id]});
 const t=out.targets[0];
 q('modal').classList.add('wide');
 modal('Why this target?',!t?'<p>This target is not in the record stored with this revision.</p>':
 `<p>${safe(t.ordering.text)}.</p>
 <p class="small">The order this case uses is <b>${safe(t.ordering.rule)}</b>${t.ordering.units?' in '+safe(t.ordering.units):''}, the default this build ships with. ${safe(t.ordering.model_text)} A row with no predicted affinity has no place in that order and is not put last as though it had been measured and found weak.</p>
 ${t.ordering.unranked?'<p class="small warn">This target has no predicted affinity, so it has no place in the binding order at all.</p>':''}
 <div class="three one">${targetCard(t,1,rec)}</div>
 <p class="small">${safe(out.note)}</p>
 <div class="footerrow">${btn('compareTargets','Compare the shortlist','compare','outline')}${btn('close','Done','','btn')}</div>`);
}
// "What changes if I swap it?" — which measurement a shortlist would gain and which it would lose, by
// specimen and by assay. A swap changes the draft only; the order the case shipped with stays beside it.
async function swapTarget({i}){
 const id=rows[+i].id;
 if(!selected.length){modal('What changes if I swap it?','<p>Your draft is empty, so there is nothing to swap out. Add a target to the draft first.</p>'
  +`<div class="footerrow">${btn('close','Done','','btn')}</div>`);return}
 if(selected.includes(id)){modal('What changes if I swap it?',`<p>${label(id)} is already in your draft. Open a target that is not in the draft to see what it would change.</p>`
  +`<div class="footerrow">${btn('close','Done','','btn')}</div>`);return}
 swapIn=id;
 modal('What changes if I swap it?',`<p class="small">${label(id)} would take the place of one target in your draft. Choose which one leaves.</p>
 <div class="swapPick">${selected.map(out=>`<div class="hrow"><span>${label(out)}</span><span class="spacer"></span>${btn('swapRun','Swap this one out','compare','outline',`data-out="${safe(out)}"`)}</div>`).join('')}</div>
 <p class="small">Nothing is changed by looking. A swap you then make changes the draft only, and the original recommendation stays available beside it.</p>
 <div class="footerrow">${btn('close','Cancel','','outline')}</div>`);
}
async function swapRun({out}){
 const rec=await loadRecord(data);
 const res=await H.call('/api/vaccine-cases/'+encodeURIComponent(current())+'/swap',
  {revision:data.local.revision,candidate_ids:selected.slice(),out,in:swapIn});
 const list=(title,items,cls)=>`<div class="readRow ${cls}"><span>${title}</span><b>${items.length?safe(items.join(' · ')):'none'}</b></div>`;
 q('modal').classList.add('wide');
 modal('What changes if I swap it?',`<p><b>${label(res.out.candidate_id)}</b> (${safe(res.out.target_id||'target not in this record')}) leaves, <b>${label(res['in'].candidate_id)}</b> (${safe(res['in'].target_id)}) arrives.</p>
 <p class="small">${safe(res.specimen.text)} Patient ${safe(res.specimen.patient)}, specimen ${safe(res.specimen.specimen)}${res.specimen.time_point?', '+safe(res.specimen.time_point):''}.</p>
 <h3>By assay</h3>
 ${list('Gained',res.evidence_gained,'yes')}
 ${list('Lost',res.evidence_lost,'warn')}
 ${list('Unchanged',res.evidence_unchanged,'')}
 <p class="small">${safe(res.note)}</p>
 <h3>The shortlist after the swap</h3>
 ${comparisonBody(res.after,rec)}
 <div class="footerrow">${btn('swapApply','Make this swap in the draft','edit','btn',`data-out="${safe(out)}"`)}${btn('close','Leave the draft as it is','','outline')}</div>`);
}
// A manual edit changes the draft and nothing else. The starting set stays reachable under Reset and in
// "Compare with the starting set", so the original recommendation is never replaced by the edit.
function swapApply({out}){
 const at=selected.indexOf(out);
 if(at<0){notify('That target is no longer in your draft.');return}
 selected[at]=swapIn;q('modal').close();render();
 notify('Draft updated. The original recommendation is still under Reset.');
}

// The two exports. The record is written as it is stored, so a reader gets the same values, the same
// units and the same file, row and column references Helios used.
function recordFile(){
 const rec=recordNow(data);if(!rec)return;
 download('Helios-evidence-record-'+current()+'-r'+data.local.revision+'.json',
  JSON.stringify({format:'helios-evidence-record/1',profile:rec.profile,case:current(),
   revision:data.local.revision,exported:new Date().toISOString(),ledger_sha256:rec.digest,
   note:'Coded research records. Values are quoted as written in the files named here; nothing was converted.',
   not_in_the_candidate_table:rec.omitted_from_table,record:rec},null,1));
}
// A summary made to be printed or filed: one page of what this case is, what was read, what was refused
// and what each candidate rests on. It is written here as plain escaped text, with no user markup.
function printSummary(){
 const rec=recordNow(data);if(!rec)return;
 const m=rec.manifest,c=rec.counts;
 const row=x=>`<tr><td>${safe(x.candidate_id)}</td><td>${safe(x.gene||x.gene_id||'')}</td><td>${safe(x.allele)}</td>
  <td>${safe(blank(x.predicted_affinity)?'—':x.predicted_affinity+' '+(x.predicted_affinity_units||''))}</td>
  <td>${safe(blank(x.predicted_percentile)?'—':x.predicted_percentile)}</td>
  <td>${safe(blank(x.gene_expression)?'—':x.gene_expression+' '+(x.gene_expression_units||''))}</td>
  <td>${safe(blank(x.variant_rna_fraction)?'—':x.variant_rna_fraction)}</td>
  <td>${safe(blank(x.variant_rna_depth)?'—':x.variant_rna_depth)}</td>
  <td>${safe(fileOf(rec,(x.sources||{}).candidate?.file||'epitope_predictions'))} row ${safe((x.sources||{}).candidate?.row||'')}</td></tr>`;
 const head=['Candidate','Gene','Allele','Predicted affinity','Percentile','Gene expression','Variant RNA fraction','Variant RNA depth','Read from']
  .map(t=>`<th>${t}</th>`).join('');
 const page=`<!doctype html><html lang="en"><head><meta charset="utf-8"><title>Helios evidence summary</title>
<style>body{font:13px/1.5 system-ui,sans-serif;color:#17171c;margin:28px;max-width:60em}
h1{font-size:19px;margin:0 0 2px}h2{font-size:14px;margin:18px 0 6px}table{border-collapse:collapse;width:100%;font-size:11.5px}
th,td{border:1px solid #d7d7e0;padding:4px 6px;text-align:left;vertical-align:top}th{background:#f4f4f8}
dl{display:grid;grid-template-columns:auto 1fr;gap:2px 12px;margin:0}dt{color:#5a5a68}dd{margin:0}
p.note{color:#5a5a68}@media print{body{margin:0}}</style></head><body>
<h1>Helios evidence summary</h1>
<p class="note">Case ${safe(current())}, evidence revision ${safe(data.local.revision)}. Prepared ${safe(new Date().toLocaleString())}.
Research use only. ${m.data_origin==='synthetic'?'These are invented example records.':'Coded research records.'}</p>
<h2>Tumor profile</h2><dl>
${[['Patient',m.patient],['Specimen',m.specimen],['Primary cancer',m.diagnosis],['Primary site',m.primary_site],
   ['Biopsy site',m.biopsy_site],['Time point',m.time_point],['Tumor DNA',m.tumor_dna],
   ['Matched normal',[m.normal_dna,NORMAL_WORDS[m.normal_source]||m.normal_source].filter(Boolean).join(' · ')],
   ['Tumor RNA',m.tumor_rna],['Genome build',m.build],['Class I alleles',(m.hla||[]).join(', ')],
   ['Candidate report',[m.predictor,m.predictor_version].filter(Boolean).join(' ')],
   ['Binding reported in',m.binding_units],['Source records',m.context_source]]
  .map(([t,v])=>`<dt>${t}</dt><dd>${safe(blank(v)?'unknown':v)}</dd>`).join('')}</dl>
<h2>What was read</h2>
<p>${plural(c.variant_rows_read,'variant row')} (${c.variants_accepted} read, ${c.variants_refused} refused),
${plural(c.expression_rows_read,'gene row')} (${c.genes_accepted} read, ${c.genes_refused} refused),
${plural(c.candidate_rows_read,'candidate row')} (${c.candidates_accepted} read, ${c.candidates_refused} refused).
${c.variants_with_no_candidate} variant${c.variants_with_no_candidate===1?'':'s'} had no candidate row.</p>
<dl>${Object.entries(rec.file_sha256||{}).map(([role,hash])=>`<dt>${safe(fileOf(rec,role))}</dt><dd>SHA-256 ${safe(hash)}</dd>`).join('')}</dl>
<h2>Candidates read (${rec.candidates.length})</h2>
<table><thead><tr>${head}</tr></thead><tbody>${rec.candidates.map(row).join('')}</tbody></table>
<p class="note">A percentile is a rank among predictions, not a concentration. Gene expression is measured for the
gene; a variant RNA fraction is measured at the variant. A blank cell means the measurement is not in these files:
it was not performed, and it is not a negative result. Helios performed no sequencing, no alignment, no variant
calling and no binding prediction; it reconciled the files named above.</p>
<p class="note">Reconciliation record SHA-256 ${safe(rec.digest||'')}.</p>
</body></html>`;
 download('Helios-evidence-summary-'+current()+'-r'+data.local.revision+'.html',page,'text/html;charset=utf-8');
 notify('Evidence summary saved. Open it in a browser to read or print it.');
}

// ---------------------------------------------------------------- template, guide and help
let kit=null;
async function templates(){return kit??=await H.call('/api/vaccine-cases/templates')}
H.template=async()=>{
 const t=await templates();
 q('modal').classList.add('wide');
 modal('Download template',`<p>One row per target, for one coded case and one specimen. Use your own codes. Leave a cell blank when something was not measured; a blank is never read as a negative result.</p>
 <div class="footerrow start">${btn('blankTemplate','Blank CSV','download','btn')}${btn('exampleTemplate','Annotated example','download','outline')}</div>
 <h3>Fields</h3><div class="fields" role="table" aria-label="Field definitions"><div role="row"><span>Field</span><span>Meaning</span><span>Required</span></div>
 ${t.fields.map(f=>`<div role="row"><code>${safe(f.field)}</code><span>${safe(f.meaning)}</span><span>${f.required?'Yes':''}</span></div>`).join('')}</div>
 <h3>Annotated example</h3><pre class="sample" tabindex="0">${safe(t.example.text)}</pre><ul class="gaps">${t.example.notes.map(n=>`<li>${safe(n)}</li>`).join('')}</ul>
 <p class="small">The example rows are fictional. They are never added to a case you open.</p>`);
};
H.guide=async()=>{
 const t=await templates();
 modal('What is supported',`<h3>Opened here</h3><p>${safe(t.supported)}</p>
 <div class="flow">${t.tables.map(x=>`<details class="assay"><summary><span>${safe(x.title)}</span><span class="spacer"></span><code>${safe(x.file)}</code>${icon('right',15)}</summary><div class="readout"><small>${x.columns.map(safe).join(' · ')}</small></div></details>`).join('')}</div>
 <p class="small">Name each file after its table (for example <code>rna.csv</code>) or choose the table when you review the files. Columns with other names can be matched before anything is opened.</p>
 <h3>Processed results from your pipeline</h3>
 <p>A paired somatic VCF, a gene-level tumor RNA table and a pVACseq <code>all_epitopes.tsv</code> for one
 specimen open together as one case. Drop all three. Helios proposes what each file is from its contents,
 asks the case details it cannot read, computes every file's SHA-256 itself, and shows what it refused and
 why before anything opens. It reads single-base substitutions in confirmed class I alleles; other variant
 classes and unconfirmed alleles are refused row by row and counted.</p>
 <p class="small">Nothing is renamed, no coordinate is shifted, no unit is converted, and a predicted
 percentile is never read as a concentration. Raw reads, alignments and sequence files are not read here.</p>
 <h3>Not opened here</h3><p>${safe(t.not_supported)}</p>
 <h3>Before you open a file</h3><p>Open only coded research records you are authorized to work with here. A code does not by itself make a record anonymous. Helios reviews the evidence you supply. It does not establish vaccine response or clinical benefit.</p>
 <h3>Where your data goes</h3><p>Files are read by an engine running in this browser tab. They are not uploaded, and nothing is kept after you close or clear the tab unless you save a project file.</p>
 <div class="footerrow">${btn('template','Download template','download','outline')}${btn('close','Done','','btn')}</div>`);
};
H.help=()=>modal('Using Helios',`<h3>1. Open your data</h3><p>Choose a coded target table for one case and one specimen, or start from the template. You review how every column is read before anything opens.</p>
 <h3>2. Review the evidence</h3><p>Select a target to see what was reported and the file and row it came from. Binding is a supplied prediction. Missing data stay missing.</p>
 <h3>3. Build and compare drafts</h3><p>Add or remove targets, compare with your last save, and open the Evidence map or the Sample Map. When your records are corrected, add them as a new revision and use What changed?.</p>
 <h3>4. Keep your work</h3><p>${safe(H.text.kept)}</p>
 <p>For research only. Helios cannot simulate a vaccine, estimate clinical benefit or recommend treatment.</p>
 <p class="small">Build ${safe(document.querySelector('meta[name=helios-build]')?.content||'')} · <a href="/workspace/THIRD-PARTY-NOTICES.txt" target="_blank" rel="noopener">Open-source notices</a></p>
 <div class="footerrow">${btn('guide','What is supported','book')}${btn('close','Got it','','btn')}</div>`);
H.demo=()=>{
 // The sample is a separate tour with fictional data. It never mixes with a researcher's case.
 if(catalog.length)window.open('/demo','_blank','noopener');else location.href='/demo';
};

// ---------------------------------------------------------------- project file, clearing, Sample Map
async function saveProject(){
 if(!catalog.length)throw new Error('Open a case first. There is nothing to save yet.');
 if(dirty&&!confirm('Your current draft has unsaved changes that will not be in the project file. Save the project anyway?'))return;
 const out=await H.call('/api/project/save',{});
 download(out.filename,out.text,out.mime);unsaved=false;
 notify('Project file saved to your downloads. It holds your files and drafts; keep it where your records may be kept.');
}
function openProject(){
 if(catalog.length){modal('Open project file',`<p>A project file opens into an empty workspace. Save the current work if you need it, then clear the workspace and open the project.</p><div class="footerrow">${btn('saveProject','Save project file','download','outline')}${btn('clearWorkspace','Clear workspace','undo','btn')}</div>`);return}
 q('projectFile').click();
}
q('projectFile').onchange=async e=>{
 const file=e.target.files[0];e.target.value='';
 if(!file)return;
 try{
  if(file.size>120*1024*1024)throw new Error('That project file is larger than Helios writes.');
  const done=await H.call('/api/project/open',{text:await file.text()});
  unsaved=false;await refresh();mapReset();
  notify('Project opened: '+plural(done.cases,'case')+(done.maps?', '+plural(done.maps,'sample map'):'')
   +(done.pending?.length?', '+plural(done.pending.length,'review')+' waiting for a candidate report':'')+'.');
  await loadWaiting();
  if(catalog.length===1)await load(catalog[0].case_id);
 }catch(err){fail(err)}
};
async function clearWorkspace(){
 if(!catalog.length&&!data){notify('The workspace is already empty.');return}
 if(!confirm('Clear every case, revision, draft and sample map from this tab?'+(unsaved?' You have work that is not in a saved project file.':'')+' Files you already exported or saved stay where you put them.'))return;
 // End the engine and start a new one from the copy held in memory; no request is made. Anything the
 // page itself drew is emptied as well, including the hidden parts: a dialog that is only closed still
 // holds the records it was drawn from, and the Sample Map behind the case still holds its matrix.
 worker.terminate();waiting.clear();worker=null;
 dirty=false;unsaved=false;intake=null;pair=null;kit=null;catalog=[];literature='preparing';
 processed=null;reviewOnly=null;joining=null;awaiting=[];generation=null;
 home();H.forget?.();mapReset();
 engine=spawn();await engine;await refresh();await loadWaiting();
 notify('Workspace cleared. Nothing it was showing is left in this tab.');
}
const mapWindow=()=>q('mapFrame').contentWindow;
function mapReset(){try{mapWindow().HELIOS_MAP?.reset()}catch(e){}}
async function sampleMap(){
 q('modal').close();document.body.classList.remove('navOpen');
 q('mapLayer').hidden=false;
 try{await mapWindow().HELIOS_MAP?.refresh()}catch(e){}
 q('mapFrame').focus();
}
window.addEventListener('beforeunload',e=>{if(unsaved&&catalog.length){e.preventDefault();e.returnValue=true}});
// A page restored from the browser's history shows what the engine holds now, never an earlier screen.
window.addEventListener('pageshow',e=>{if(e.persisted&&H.engineReady){dirty=false;home();refresh().catch(()=>{})}});
document.addEventListener('keydown',e=>{if(e.key==='Escape'&&!q('mapLayer').hidden&&!mapWindow().document.querySelector('dialog[open]'))q('mapLayer').hidden=true});

H.onFail=err=>{
 if(err.issues?.length&&!q('modal').open){
  q('error').innerHTML=safe(err.message)+'<br>'+err.issues.slice(0,8).map(i=>safe([i.file,i.row?'row '+i.row:'',i.field,i.message].filter(Boolean).join(' · '))).join('<br>');
  q('error').hidden=false;return true;
 }
 return false;
};
H.literature=()=>literature;
// The spatial review is a separate script and saves its own export through the same download path, so a
// researcher gets one kind of file from one kind of button wherever they are in Studio.
H.download=(name,text,mime)=>download(name,text,mime);
const extra={confirmColumns,openCase,openProcessed,openRevision,addRevision,removeCase,whatChanged,changeReport,saveProject,openProject,clearWorkspace,sampleMap,notRead,recordFile,printSummary,reviewRecord,
 compareTargets,whyTarget,swapTarget,swapRun,swapApply,
 labTesting,lockShortlist,labManifest,labTemplate,labOutcomes,
 waitingList,pickReport,jobFile,joinOpen,dropContext,
 copyId:({id})=>{navigator.clipboard?.writeText(id).then(
  ()=>notify('Identifier copied. It is the whole code, not a shortened one.'),
  ()=>notify('This browser would not let the page copy. Select the code and copy it.'))
  ??notify('This browser has no clipboard for pages. Select the code and copy it.')},
 blankTemplate:async()=>{const t=await templates();download(t.blank.filename,t.blank.text,'text/csv;charset=utf-8')},
 exampleTemplate:async()=>{const t=await templates();download('Helios-example-'+t.example.filename,t.example.text,'text/csv;charset=utf-8')}};
H.ready=()=>Object.assign(actions,extra,H.spatialActions||{});
})();
