'use strict';
// The Sample Map view. It shows reported calls and applies one counting rule; it predicts nothing.
// The server holds the comparison, validates every import and writes every export. This script draws
// the map and applies the same rule locally so that editing a draft does not wait for a request.
const $=id=>document.getElementById(id);
const esc=v=>String(v??'').replace(/[<>&"']/g,c=>({'<':'&lt;','>':'&gt;','&':'&amp;','"':'&quot;',"'":'&#39;'}[c]));
const paths={
 reset:'M3 11a9 9 0 1 1 2 7M3 4v7h7',
 down:'M12 3v12m-5-5 5 5 5-5M4 15v5h16v-5',
 upload:'M12 15V3m-5 5 5-5 5 5M4 15v5h16v-5',
 close:'M6 6l12 12M6 18 18 6',
 help:'M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0M9 9a3 3 0 1 1 4.5 2.6Q12 12 12 14m0 3h.01',
 info:'M22 12a10 10 0 1 1-20 0 10 10 0 1 1 20 0M12 11v5m0-9h.01',
 search:'M17 10a7 7 0 1 1-14 0 7 7 0 1 1 14 0m-2 5 6 6',
 local:'M3 4h18v13H3zM12 17v4m-5 0h10',
 arrow:'M4 12h16m-6-6 6 6-6 6',
 swap:'M3 7h17m-5-5 5 5-5 5M21 17H4m5 5-5-5 5-5',
 list:'M8 6h13M8 12h13M8 18h13M3 6h.01M3 12h.01M3 18h.01',
 save:'M5 3h11l4 4v13a1 1 0 0 1-1 1H5a1 1 0 0 1-1-1V4a1 1 0 0 1 1-1ZM8 3v5h7M8 21v-7h8v7',
 link:'M10 14a4 4 0 0 0 5.7 0l3-3a4 4 0 0 0-5.7-5.7l-1 1M14 10a4 4 0 0 0-5.7 0l-3 3a4 4 0 0 0 5.7 5.7l1-1',
 check:'M5 12l4.5 4.5L19 7',dash:'M6 12h12',
 pooled:'M12 3 2 8l10 5 10-5ZM2 12l10 5 10-5M2 16l10 5 10-5',
 withheld:'M6 10h12v10H6ZM8 10V7a4 4 0 0 1 8 0v3',
 failed:'M12 3 2 20h20ZM12 10v4m0 3h.01',
 rna:'M3 3c0 9 18 9 18 18M3 21C3 12 21 12 21 3M7 5h10m-6 4h2m-4 7h6M6 19h12',
 surface:'M3 17c6-4 12-4 18 0M3 21c6-4 12-4 18 0M12 14V9m-5-6v2a5 4 0 0 0 10 0V3M10 4h4',
 tcell:'M20 12a8 8 0 1 1-16 0 8 8 0 1 1 16 0M15 11a3 3 0 1 1-6 0 3 3 0 1 1 6 0M12 4V1m0 19v3M4 12H1m19 0h3M6 6 4 4m14 14 2 2M6 18l-2 2M18 6l2-2'
};
function icon(name,n=17){return '<svg aria-hidden="true" width="'+n+'" height="'+n+'" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-linejoin="round" stroke-linecap="round" stroke-width="1.85"><path d="'+paths[name]+'"/></svg>'}
for(const i of document.querySelectorAll('[data-icon]'))i.innerHTML=icon(i.dataset.icon);

const short=s=>doc?.full_labels?s:s.replace(/^SYNTHETIC-|^SYNTH-/,'');
const list=ids=>ids.length?ids.map(short).join(', '):'None';
const eq=(a,b)=>a.length===b.length&&a.every(x=>b.includes(x));
const names={yes:'Positive',no:'Negative',open:'Unresolved',empty:'Empty'};
const symbol={yes:'',no:'',conflict:'!',pooled:'',unsourced:'~',withheld:'',not_tested:'∅',failed_qc:'',blank:'?',absent:'·'};
const glyph={yes:'check',no:'dash',pooled:'pooled',withheld:'withheld',failed_qc:'failed'};
const markup=(v,n=17)=>glyph[v]?icon(glyph[v],n):symbol[v];
let doc=null,base=[],draft=[],mode=1,filter=false,busy=false;

async function api(path,body){
 const options={headers:{'X-QHL-Workspace':'1'}};
 if(body!==undefined){options.method='POST';options.headers['Content-Type']='application/json';options.body=JSON.stringify(body)}
 let res;
 try{res=await fetch('/api/sample-map'+path,options)}
 catch{throw Error('Could not reach Helios. Check that its local window is still open.')}
 const data=await res.json().catch(()=>({}));
 if(!res.ok)throw Error(data.error||'Helios could not complete that.');
 return data;
}

// ---- the rule, identical to src/sample_map.py ----------------------------------------------------
const cell=(id,s,m)=>doc.cells[id]?.[s]?.c[m]||'absent';
function evaluate(ids,s,m){
 if(!ids.length)return {status:'empty',positives:[],unresolved:[]};
 const states=ids.map(id=>[id,cell(id,s,m)]);
 const positives=states.filter(x=>x[1]==='yes').map(x=>x[0]);
 const status=positives.length?'yes':states.every(x=>x[1]==='no')?'no':'open';
 return {status,positives,unresolved:states.filter(x=>x[1]!=='yes'&&x[1]!=='no').map(([target,state])=>({target,state}))};
}
const review=(prev,now,m)=>doc.samples.map((s,i)=>({s,i,old:evaluate(prev,i,m),now:evaluate(now,i,m)}));

// ---- state ---------------------------------------------------------------------------------------
const isExample=()=>doc.origin==='example';
const atStart=()=>isExample()&&eq(base,doc.example.baseline)&&eq(base,draft);
const single=()=>doc.samples.length===1;
const lastSaved=()=>doc.drafts.at(-1);
const dirty=()=>{const s=lastSaved();return !s||s.modality!==mode||s.baseline.join()!==base.join()||s.draft.join()!==draft.join()};
function install(view){
 doc=view;filter=false;$('search').value='';
 const saved=lastSaved();
 if(saved){base=saved.baseline.slice();draft=saved.draft.slice();mode=saved.modality}
 else{mode=1;base=isExample()?doc.example.baseline.slice():[];draft=base.slice()}
 history.replaceState(null,'',location.pathname+'#'+doc.map_id);
 const n=doc.samples.length;
 $('case-label').textContent=doc.case.label+'  ·  '+n+' sample'+(n===1?'':'s')+'  ·  '+doc.targets.length+' targets';
 $('title').textContent=single()?'Evidence in one specimen':'Evidence across samples';
 $('lead').textContent=single()?'One specimen was sampled. See what is reported for the targets in your draft, and what is missing.':'See which specimens have a positive result for at least one target in your draft.';
 $('panel-title').textContent=single()?'This specimen':'Compare drafts';
 const stale=doc.records.filter(r=>r.stale);
 const notices=[];
 if(stale.length)notices.push('A linked case changed or is unavailable ('+stale.map(r=>r.record_id).join(', ')+'). The map still shows the revision it was made from.');
 if(doc.origin==='studio_cases'&&!doc.crosswalk?.format)notices.push('This older review did not record which case revisions the reviewer saw.');
 if(notices.length)notices.push('Download a new crosswalk template and review it before linking the current cases.');
 $('notice').hidden=!notices.length;
 $('notice').textContent=notices.join(' ');
 renderAll();
}
function renderAll(){
 $('modes').innerHTML=doc.titles.map((t,i)=>'<button data-mode="'+i+'" aria-pressed="'+(i===mode)+'">'+icon(['rna','surface','tcell'][i],16)+esc(t)+'</button>').join('');
 $('key').innerHTML=Object.keys(doc.states).map(k=>'<span><b class="'+k+'">'+markup(k,13)+'</b>'+esc(doc.states[k])+'</span>').join('');
 $('columns').innerHTML='<tr><th scope="col">Target</th>'+doc.samples.map(s=>'<th scope="col">'+esc(short(s))+'</th>').join('')+'</tr>';
 $('matrix').parentElement.style.minWidth=doc.samples.length>4?(doc.samples.length*78+128)+'px':'';
 matrix();panel();
}
function matrix(){
 const term=$('search').value.trim().toLowerCase();
 const visible=doc.targets.map(t=>t.id).filter(id=>(!filter||draft.includes(id))&&id.toLowerCase().includes(term));
 $('amount').textContent=visible.length;
 $('filter').setAttribute('aria-pressed',filter);
 $('matrix').innerHTML=visible.map(id=>{
   const on=draft.includes(id),name=esc(short(id));
   return '<tr><th scope="row"><button class="target" data-target="'+esc(id)+'" aria-pressed="'+on+'" title="'+(on?'Remove ':'Add ')+name+'"><span class="box">'+(on?icon('check',14):'')+'</span>'+name+'</button></th>'+
   doc.samples.map((s,i)=>{
     const v=cell(id,i,mode);
     const desc=esc([short(id),short(s),doc.titles[mode],doc.states[v],'View source'].join(' · '));
     return '<td><button class="tile '+v+'" data-id="'+esc(id)+'" data-site="'+esc(s)+'" aria-label="'+desc+'" title="'+desc+'">'+markup(v,v==='yes'?18:17)+'</button></td>';
   }).join('')+'</tr>'}).join('')||'<tr><td colspan="'+(doc.samples.length+1)+'">No matching targets. Try clearing the filters.</td></tr>';
 hint();
}
function hint(){$('hint').removeAttribute('role');$('hint').textContent='Choose up to three targets. Click a result to inspect its source.'}

function summarize(rows){
 if(!draft.length)return ['Choose up to three targets on the left to start a draft.'];
 if(single()){
   const r=rows[0],gone=r.old.positives.filter(x=>!r.now.positives.includes(x)),come=r.now.positives.filter(x=>!r.old.positives.includes(x));
   if(!base.length)return ['Set a baseline to compare two drafts for this specimen.'];
   if(eq(base,draft))return ['Change a target to see what the draft gains or loses in this specimen.'];
   if(r.old.status!==r.now.status)return ['The status of this specimen changed from '+names[r.old.status].toLowerCase()+' to '+names[r.now.status].toLowerCase()+'.'];
   if(gone.length||come.length)return ['The status is unchanged. Positive targets changed from '+list(r.old.positives)+' to '+list(r.now.positives)+'.'];
   return ['The selected targets changed. The status and the positive targets stayed the same.'];
 }
 if(!base.length)return ['Set a baseline to compare two drafts. No targets were selected automatically.'];
 if(eq(base,draft)){
   const one=rows.find(r=>r.now.positives.length===1&&r.now.status==='yes'&&isExample()&&r.s==='SYNTH-Node')||rows.find(r=>r.now.positives.length===1);
   if(one)return [short(one.now.positives[0])+' is the only selected target with a positive result in '+short(one.s)+'.'+(atStart()&&mode===1?' Try the swap below.':'')];
   return ['Change a target to see which samples gain or lose positive results.'];
 }
 const lines=[],secondary=[];
 for(const r of rows){
   const s=short(r.s),was=r.old.status,now=r.now.status;
   if(was==='yes'&&now!=='yes')lines.push(s+' lost its '+(r.old.positives.length===1?'only positive':'positive results')+' ('+list(r.old.positives)+'). '+(now==='open'?'The remaining evidence is unresolved.':'All selected results are negative.'));
   else if(was!=='yes'&&now==='yes')lines.push(s+' gained a positive result from '+list(r.now.positives)+'.');
   else if(now!==was)lines.push(s+' changed from '+names[was].toLowerCase()+' to '+names[now].toLowerCase()+'.');
   else if(!eq(r.now.positives,r.old.positives))secondary.push(s+' still has a positive result. Supporting targets changed from '+list(r.old.positives)+' to '+list(r.now.positives)+'.');
 }
 return lines.length?lines:secondary.length?secondary:['The selected targets changed. Sample summaries and positive target IDs stayed the same.'];
}
const chip=r=>'<span class="chip '+r.status+'" title="'+esc(r.positives.length?'Positive targets · '+list(r.positives):names[r.status])+'">'+({yes:'Positive',no:'Negative',open:'Unresolved',empty:'—'})[r.status]+'</span>';
// What is still unknown is shown for every specimen, including the positive ones.
const gaps=r=>r.now.unresolved.length?'<span class="gap"><b>Still unknown in draft</b> · '+r.now.unresolved.map(u=>esc(short(u.target))+' ('+esc(doc.states[u.state])+')').join(', ')+'</span>':'';
function where(id,i){
 const e=doc.cells[id]?.[i];
 if(!e)return 'No row';
 const src=doc.sources.find(x=>x.index===e.f);
 return (isExample()?'Example CSV':src?.label||'Source')+(e.r?' · row '+e.r:'')+(e.m?' · '+e.m:'');
}
function panel(){
 $('picks').innerHTML=draft.map(x=>'<button data-drop="'+esc(x)+'" aria-label="Remove '+esc(short(x))+'">'+esc(short(x))+icon('close',13)+'</button>').join('')+Array.from({length:doc.limits.draft-draft.length},()=>'<span>Open</span>').join('');
 const rows=review(base,draft,mode);
 const insight='<div class="insight">'+icon('info')+'<div>'+summarize(rows).map(line=>'<p>'+esc(line)+'</p>').join('')+'</div></div>';
 const what=['RNA results','display results','T-cell results'][mode];
 if(single()){
   // One specimen: its status, then every measurement for the selected targets with where it came from.
   const r=rows[0],chosen=[...new Set([...base,...draft])];
   const table=chosen.length?'<table class="single"><thead><tr><th>Target</th>'+doc.titles.map(t=>'<th>'+esc(t)+'</th>').join('')+'</tr></thead><tbody>'+chosen.map(id=>'<tr><th scope="row">'+esc(short(id))+(draft.includes(id)?'':'<small>baseline only</small>')+'</th>'+doc.titles.map((_,m)=>{const v=cell(id,0,m);return '<td>'+esc(doc.states[v])+(v==='yes'||v==='no'?'':'<small>missing</small>')+'<small>'+esc(where(id,0))+'</small></td>'}).join('')+'</tr>').join('')+'</tbody></table>':'';
   $('comparison').innerHTML='<div class="score"><h3>Positive '+what+' in '+esc(short(doc.samples[0]))+'</h3><div class="big"><span class="status chip '+r.old.status+'">'+(r.old.status==='empty'?'—':names[r.old.status])+'</span>'+icon('arrow',22)+'<span class="status chip '+r.now.status+'">'+(r.now.status==='empty'?'—':names[r.now.status])+'</span></div></div><div class="compare">'+gaps(r)+'</div>'+table+insight+'<p id="definition" class="hint">Baseline · '+esc(list(base))+'<br>One specimen was sampled. Nothing here compares sites or describes the rest of the tumor. Vaccine response is unknown.</p>';
 }else{
   const count=k=>rows.filter(r=>r[k].status==='yes').length;
   const score=k=>'<span class="'+(k==='now'?'new':'')+'">'+(rows[0][k].status==='empty'?'—':count(k))+'<small> / '+rows.length+'</small></span>';
   const grid=rows.map(r=>'<span class="sp '+(r.old.status!==r.now.status?'mark':'')+'">'+esc(short(r.s))+'</span>'+chip(r.old)+'<span class="line '+(r.old.status!==r.now.status?'move':'')+'">'+icon('arrow',15)+'</span>'+chip(r.now)+gaps(r)).join('');
   $('comparison').innerHTML='<div class="score"><h3>Samples with positive '+what+'</h3><div class="big">'+score('old')+icon('arrow',26)+score('now')+'</div></div><div class="compare"><span class="th" style="text-align:left">Sample</span><span class="th">Baseline</span><span></span><span class="th">Draft</span>'+grid+'</div>'+insight+'<p id="definition" class="hint">Baseline · '+esc(list(base))+'<br>Counts refer to sampled specimens only. Vaccine response is unknown.</p>';
 }
 $('swap').innerHTML=atStart()?icon('swap')+'Swap C19 for C08':eq(base,draft)?'Clear draft':base.length?'Restore baseline':'Clear draft';
 $('jump').textContent=atStart()?'Try a swap ↓':'Compare drafts ↓';
 $('reference').disabled=!draft.length||eq(base,draft);
 $('reset').title=isExample()?'Return to the example starting draft':'Clear the baseline and draft';
 const changed=dirty();
 $('save').innerHTML=icon('save',15)+(changed?'Save this comparison':'Saved · revision '+lastSaved().revision);
 $('save').disabled=!changed||busy||(!base.length&&!draft.length);
}
function redraw(id){
 const el=document.activeElement;
 if(!filter&&id){
   const target=document.querySelector('[data-target="'+CSS.escape(id)+'"]');
   if(target){
     const yes=draft.includes(id);target.setAttribute('aria-pressed',yes);target.title=(yes?'Remove ':'Add ')+short(id);
     target.querySelector('.box').innerHTML=yes?icon('check',14):'';
   }
   hint();
 }else matrix();
 panel();
 if(id&&!document.contains(el))(document.querySelector('[data-target="'+CSS.escape(id)+'"]')||$('filter')).focus({preventScroll:true});
}
function toggle(id){
 if(draft.includes(id))draft=draft.filter(x=>x!==id);
 else if(draft.length<doc.limits.draft)draft.push(id);
 else{$('hint').textContent='The draft is full. Remove one target before adding '+short(id)+'.';$('hint').setAttribute('role','alert');$('hint').scrollIntoView({block:'nearest'});return}
 redraw(id);
}
function dialog(title,body){
 $('dialog-title').textContent=title;$('dialog-body').innerHTML=body;
 $('dialog').setAttribute('aria-labelledby','dialog-title');
 if(!$('dialog').open)$('dialog').showModal();
}
function fail(err){dialog('Something needs attention','<p role="alert" id="err">'+esc(err.message)+'</p>')}
function details(id,s){
 const i=doc.samples.indexOf(s),entry=doc.cells[id]?.[i],state=cell(id,i,mode);
 const target=doc.targets.find(t=>t.id===id),record=doc.records.find(r=>r.specimen===s);
 const src=entry?doc.sources.find(x=>x.index===entry.f):null;
 const rows=[['Target',id],['Identity',target.identity+(target.presentation?' · presented on '+target.presentation:'')],['Specimen',s],
  ['Record',record.record_id+' · revision '+record.revision.slice(0,12)+(record.stale?' · changed since':'')],
  ['Source',entry?where(id,i)+(src&&!isExample()?' · '+src.name:''):'No matching row'],['Time point',record.time_point],
  ['Selected field',doc.fields[mode]],['Reported',entry?doc.states[state]:'Unavailable'],
  ...doc.titles.map((t,m)=>[t,doc.states[cell(id,i,m)]])];
 dialog(short(id)+' · '+short(s),'<p>Synthetic case · '+esc(doc.case.label)+'</p><dl>'+rows.map(([a,b])=>'<dt>'+esc(a)+'</dt><dd>'+esc(b)+'</dd>').join('')+'</dl><p>'+esc(doc.why[state])+'</p>');
}
function download(file,body,type){
 const url=URL.createObjectURL(new Blob([body],{type:type+';charset=utf-8'}));
 const el=document.createElement('a');el.download=file;el.href=url;el.click();setTimeout(()=>URL.revokeObjectURL(url),30000);
}
async function act(run){
 if(busy)return;busy=true;
 try{await run()}catch(err){fail(err)}finally{busy=false;if(doc)panel()}
}

// ---- controls ------------------------------------------------------------------------------------
$('matrix').onclick=e=>{const b=e.target.closest('button');if(!b)return;if(b.dataset.target)toggle(b.dataset.target);else details(b.dataset.id,b.dataset.site)};
$('picks').onclick=e=>{const b=e.target.closest('button');if(b)toggle(b.dataset.drop)};
$('modes').onclick=e=>{const b=e.target.closest('button');if(!b)return;mode=Number(b.dataset.mode);renderAll();$('modes').children[mode].focus({preventScroll:true})};
$('filter').onclick=()=>{filter=!filter;matrix()};
$('search').oninput=matrix;
$('reference').onclick=()=>{if(!draft.length)return;base=draft.slice();panel()};
$('swap').onclick=()=>{draft=atStart()?doc.example.swap.slice():eq(draft,base)?[]:base.slice();redraw()};
$('reset').onclick=()=>{base=isExample()?doc.example.baseline.slice():[];draft=base.slice();filter=false;$('search').value='';redraw()};
$('save').onclick=()=>act(async()=>{
 const entry=await api('/'+doc.map_id+'/drafts',{baseline:base,draft,modality:mode,revision:doc.drafts.length});
 doc.drafts.push(entry);
});
$('close').onclick=()=>$('dialog').close();
$('dialog').onclick=e=>{if(e.target===$('dialog')){const r=e.target.getBoundingClientRect();if(e.clientX<r.left||e.clientX>r.right||e.clientY<r.top||e.clientY>r.bottom)e.target.close()}};
$('jump').onclick=()=>{$('swap').focus({preventScroll:true});document.querySelector('.panel').scrollIntoView({block:'start'})};
$('help').setAttribute('aria-label','Guide');
$('help').onclick=$('methods').onclick=()=>dialog('Reading the sample map','<p>Each column is a separate specimen. Each row is a target that a reviewer has confirmed is the same target in every specimen. Switch measurement types to see each kind of evidence separately. They are never combined.</p><h3>Try the example</h3><p>Start on Surface display. Swap C19 for C08. The count stays at three of four, but the samples with a positive result change. Open a cell to see the record it came from.</p><h3>How a sample is counted</h3><ul><li><strong>Positive</strong> means one or more selected targets have a yes reported for that specimen. Other selected results may still be unknown, and the panel lists them.</li><li><strong>Negative</strong> means every selected target has an explicit no.</li><li><strong>Unresolved</strong> means there is no yes and at least one result is unreported, conflicting, pooled, without a stated specimen source, withheld, not tested, failed quality control or has no row. An empty draft has no status.</li></ul><p>A result reported for a pool or for the patient is never copied onto specimens. These are reported findings from synthetic specimens. A sample count cannot show the fraction of a tumor affected, whether a vaccine will work, or the shape of a tumor.</p><h3>Using your own example</h3><p>Import synthetic CSVs or link synthetic Studio cases with a reviewed crosswalk, select up to three targets, set a baseline, then change the selection. Nothing is saved until you choose Save, and a saved comparison never changes a case or the map it was made from.</p><button class="border" id="restore">Return to the built-in synthetic example</button>');
$('dialog-body').addEventListener('click',e=>{
 const b=e.target.closest('button');if(!b)return;
 if(b.id==='restore')act(async()=>{install(await api('/example',{}));$('dialog').close()});
 if(b.dataset.map)act(async()=>{install(await api('/'+b.dataset.map));$('dialog').close()});
});
$('maps').onclick=()=>act(async()=>{
 const found=await api('');
 dialog('Saved maps','<p>Each map is its own comparison. Opening one never changes it, and importing never replaces one.</p><div class="maplist">'+(found.maps.map(m=>'<button data-map="'+esc(m.map_id)+'" aria-current="'+(m.map_id===doc.map_id)+'"><span>'+esc(m.case)+' · '+m.samples+' sample'+(m.samples===1?'':'s')+' · '+m.targets+' targets</span><small>'+esc(m.map_id)+' · '+esc({example:'built-in example',synthetic_csv:'synthetic CSV',studio_cases:'linked Studio cases'}[m.origin]||m.origin)+'</small></button>').join('')||'<p>No maps yet.</p>')+'</div>');
});
$('open').onclick=()=>{
 dialog('Import synthetic examples','<p>Choose one combined CSV or several files for the same fictional case. No real patient records or sequences. Each import makes a new map; a map or a Studio case is never replaced, and nothing changes if validation fails.</p><button class="border" id="get-template">'+icon('down')+' Download example CSV</button><p>Use all six headers in the example. Enter <code>yes</code>, <code>no</code>, <code>conflict</code>, <code>pooled</code>, <code>withheld</code>, <code>not_tested</code>, <code>failed_qc</code> or leave a result blank. IDs must start with SYNTHETIC- for targets and SYNTH- for case and specimen codes.</p><p>The map ignores numeric inputs and checks HLA consistency if present. Use only specimen-specific pre-vaccine T-cell results. Mark a blood or pooled result <code>pooled</code>; do not copy it across samples.</p><label>CSV files · up to 5 MB total<input type="file" id="files" accept=".csv" multiple></label><label><input type="checkbox" id="agree"> I confirm this is synthetic data, shared IDs refer to the same target, and samples use comparable measurements from the same time point.</label><p role="alert" id="err"></p><button class="violet" id="load-btn">Open files</button><h3>Link existing synthetic Studio cases</h3><p>Studio keeps one specimen per case. To compare several, attach a crosswalk in which a reviewer states which cases are the same patient, which candidates are the same target, and the shared time point. The cases are read, never changed.</p><button class="border" id="get-crosswalk">'+icon('down')+' Download a crosswalk to complete</button><label>Reviewed crosswalk · JSON<input type="file" id="crosswalk" accept=".json"></label><p role="alert" id="link-err"></p><button class="border" id="link-btn">'+icon('link')+' Link cases</button>');
 $('get-template').onclick=()=>act(async()=>{const r=await fetch('/api/sample-map/template.csv');download('Helios-Synthetic.csv',await r.text(),'text/csv')});
 $('get-crosswalk').onclick=()=>act(async()=>download('Helios-crosswalk.json',JSON.stringify(await api('/crosswalk-template'),null,1),'application/json'));
 const btn=$('load-btn');
 btn.onclick=async()=>{
   const files=[...$('files').files];
   try{
     if(!files.length)throw Error('Select one or more CSV files.');
     if(files.length>8||files.reduce((sum,f)=>sum+f.size,0)>5000000)throw Error('Use up to eight CSVs totaling at most 5 MB.');
     if(!$('agree').checked)throw Error('Please check the confirmation before importing.');
     btn.disabled=true;
     const loaded=await Promise.all(files.map(async f=>({name:f.name,text:await f.text()})));
     const view=await api('/import',{files:loaded,confirmed:true});
     if(!$('dialog').open||btn!==$('load-btn'))return;
     install(view);$('dialog').close();
   }catch(err){if(btn===$('load-btn'))$('err').textContent=err.message+' Your map is unchanged.'}
   finally{btn.disabled=false}
 };
 const link=$('link-btn');
 link.onclick=async()=>{
   try{
     const file=$('crosswalk').files[0];
     if(!file)throw Error('Choose a completed crosswalk file.');
     if(file.size>2000000)throw Error('The crosswalk is larger than 2 MB.');
     let crosswalk;
     try{crosswalk=JSON.parse(await file.text())}catch{throw Error('The crosswalk is not valid JSON.')}
     link.disabled=true;
     const view=await api('/link',{crosswalk});
     if(!$('dialog').open||link!==$('link-btn'))return;
     install(view);$('dialog').close();
   }catch(err){if(link===$('link-btn'))$('link-err').textContent=err.message+' Your map is unchanged.'}
   finally{link.disabled=false}
 };
};
$('export').onclick=()=>{
 const n=doc.samples.length;
 dialog('Export review','<p>This export includes the current measurement, <strong>'+esc(doc.titles[mode].toLowerCase())+'</strong>, for '+(n===1?'the one specimen':'all '+n+' samples')+'. Search filters do not alter the export.</p><h3>Meeting figure</h3><p>A scalable image of the baseline, draft, sample status, what is still unknown, and every target in either list.</p><button id="svg" class="violet" '+(!(base.length||draft.length)?'disabled':'')+'>'+icon('down')+'Download figure · SVG</button><h3>Audit table</h3><p>All '+doc.targets.length+' targets including missing rows, with draft membership, the map and record revisions, source files and their checksums, source rows and the rule that was applied.</p><button id="csv" class="border">'+icon('down')+'Download table · CSV</button><p>All exports are labeled synthetic and are written by Helios from the saved map, not from what is on screen.</p>');
 const send=format=>act(async()=>{const out=await api('/'+doc.map_id+'/export',{format,baseline:base,draft,modality:mode});download(out.filename,out.text,out.mime)});
 $('svg').onclick=()=>send('svg');
 $('csv').onclick=()=>send('csv');
};
(async()=>{
 try{
   const wanted=decodeURIComponent(location.hash.slice(1));
   let view=null;
   if(/^SM-[A-Z0-9]{6,12}$/.test(wanted))view=await api('/'+wanted).catch(()=>null);
   install(view||await api('/example',{}));
 }catch(err){document.querySelector('main').innerHTML='<p role="alert" style="padding:40px 0">'+esc(err.message)+'</p>'}
})();
