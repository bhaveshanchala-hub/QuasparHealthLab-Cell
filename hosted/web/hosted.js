'use strict';
// The hosted layer over the Studio page. It adds where the work is stored, sign-in, the lab workspace and
// the case record (freeze, measured outcomes, export, deletion, contribution). It calls the same server
// engine as the local application and contains no scoring, ordering or evidence logic of its own.
(()=>{
const H=window.HELIOS_HOST,demo=H.mode==='demo',lab=H.lab||null,gates=H.deployment.gates;
const q=id=>document.getElementById(id);
const safe=v=>String(v??'').replace(/[<>&"']/g,c=>({'<':'&lt;','>':'&gt;','&':'&amp;','"':'&quot;',"'":'&#39;'}[c]));
const when=v=>v?new Date(v).toLocaleString([], {dateStyle:'medium',timeStyle:'short'}):'';
const labRoot=lab?'/api/labs/'+lab.id:'';
let state=null;            // the latest hosted block for the open case

async function call(path,body,method){
 const options={method:method||(body===undefined?'GET':'POST'),headers:{...(H.headers||{})}};
 if(!H.headers?.['X-Helios-CSRF'])options.headers['X-QHL-Workspace']='1';
 if(body!==undefined){options.body=JSON.stringify(body);options.headers['Content-Type']='application/json'}
 const r=await fetch(path,options);
 const obj=await r.json().catch(()=>({error:'Helios returned an unreadable answer.'}));
 if(!r.ok)throw Object.assign(new Error(obj.error||'The request was refused.'),{status:r.status,issues:obj.issues,truncated:obj.truncated});
 return obj;
}
const issueList=err=>`<p>${safe(err.message)}</p><div class="issues" role="table" aria-label="Problems found">
 <div role="row" class="issueHead"><span role="columnheader">File</span><span role="columnheader">Row</span><span role="columnheader">Field</span><span role="columnheader">Problem</span></div>
 ${err.issues.map(i=>`<div role="row"><span role="cell">${safe(i.file||'')}</span><span role="cell">${safe(i.row??'—')}</span><span role="cell">${safe(i.field||'—')}</span><span role="cell">${safe(i.message)}</span></div>`).join('')}</div>
 ${err.truncated?'<p class="small">More problems were found than are listed. Fix these and try again.</p>':''}`;

// ---------------------------------------------------------------- static page changes, before Studio starts
const local=document.querySelector('.local');
const where=demo?['Public demonstration','Synthetic data · this visit only']:lab?['Hosted workspace',lab.name]:['Hosted workspace','No lab selected'];
local.innerHTML=`<span class="localIcon" data-icon="${demo?'flask':'lock'}"></span><div id="whereText">${safe(where[0])}<small>${safe(where[1])}</small></div>`;
local.id='where';local.setAttribute('role','status');local.setAttribute('aria-label','Where your work is stored: '+where.join(', '));
q('advanced').outerHTML='<button class="nav" id="advanced" data-act="record" data-icon="sliders">Advanced tools</button>';
const links=H.links,about=[['methods','Methods'],['limitations','Limitations'],['privacy','Privacy'],['deletion','Deletion'],['formats','File formats'],['contact','Contact']];
const foot=document.querySelector('#home footer');
foot.innerHTML=`<span data-icon="lock"></span> ${demo?'Synthetic data only · Nothing is saved to an account':'Stored in your lab’s private hosted workspace'} <span>·</span> Research use only`;
foot.insertAdjacentHTML('afterend',`<nav class="aboutLinks" aria-label="About Helios">${about.map(([k,t])=>`<a href="${links[k]}">${t}</a>`).join('')}<a href="${links.sample}" download>Sample file</a><a href="${links.local}">Run Helios on your own computer</a></nav>`);
q('intakeHint').textContent=demo?'Synthetic data only: every target id must begin with SYNTHETIC-. Leave out names, raw sequences and outcomes.'
 :lab?.data_class==='real_authorized'?'Use coded data only. Leave out names, dates, raw sequences and outcomes.'
 :'This workspace accepts synthetic data only: every target id must begin with SYNTHETIC-.';
if(demo||lab?.data_class!=='real_authorized'){const box=q('synthetic');box.checked=true;box.disabled=true;box.parentElement.title='This workspace accepts synthetic data only'}
const side=document.querySelector('.sidefoot');
if(demo){
 // The tour is fictional by construction. A researcher's own records open in the workspace at the root,
 // where they are read in the browser; the tour never offers to take them.
 q('openData').lastChild.textContent='Open a synthetic file';
 q('trySample').lastChild.textContent='Open the sample';
 q('lede').textContent='A tour with fictional data. Open the sample, review the evidence and build a draft.';
 q('dataNotice').innerHTML='This tour accepts fictional data only. To work with your own coded records, <a href="/">open the workspace</a>: they are read in your browser and are not sent to this server.';
 side.insertAdjacentHTML('afterbegin','<a class="nav" href="/" data-icon="upload">Open my own data</a><a class="nav" href="/demo/sample-map" data-icon="grid">Sample Map</a>');
 side.insertAdjacentHTML('afterbegin',(H.deployment.sign_in?'<a class="nav" href="/auth/login" data-icon="lock">Sign in to a lab workspace</a>':'')+'<button class="nav" data-act="resetDemo" data-icon="undo">Clear this demonstration</button>');
}else{
 side.insertAdjacentHTML('afterbegin',`<button class="nav" data-act="workspace" data-icon="lock">Workspace and members</button>`);
 local.insertAdjacentHTML('afterend',`<div class="account"><span class="cut" title="${safe(H.user.email)}">${safe(H.user.email)}</span><button class="link" data-act="signOut">Sign out</button></div>`);
}

// ---------------------------------------------------------------- hooks the Studio script calls
H.onFail=err=>{
 if(err.status===401&&!demo){location.href='/auth/login';return true}
 if(!demo&&!lab)return true;          // signed in without a workspace: the create/join panel is already open
 if(err.issues?.length){
  if(q('modal').open&&q('issueSlot')){q('issueSlot').innerHTML=`<div class="error" role="alert">${issueList(err)}</div>`;return true}
  if(!data){q('error').innerHTML=issueList(err);q('error').hidden=false;q('error').scrollIntoView({block:'nearest'});return true}
 }
 return false;
};
H.onCase=payload=>{
 state=payload.hosted||null;
 if(demo)return;
 q('actions').insertAdjacentHTML('afterbegin',`<button class="outline" data-act="record" aria-label="Case record" title="Case record">${icon('lock',16)}<span class="wideOnly">Case record</span></button>`);
 q('whereText').innerHTML=`Hosted workspace<small>${safe(lab.name)} · ${state?.frozen?'frozen record':'draft'}</small>`;
};
H.onHome=()=>{state=null;if(!demo&&lab)q('whereText').innerHTML=`Hosted workspace<small>${safe(lab.name)}</small>`};

// ---------------------------------------------------------------- the case record
const caseRoot=()=>H.apiRoot+'/'+encodeURIComponent(current());
async function fresh(){const d=await call(caseRoot()+'/studio');state=d.hosted;data.hosted=d.hosted;return d}
async function record(){
 if(demo){
  modal('Advanced tools',`<p>This is the public demonstration. It keeps a draft for this visit only, on synthetic data.</p>
  <p>Freezing an order, attaching measured outcomes, exporting the full case record and deleting a case belong to a private lab workspace${H.deployment.sign_in?'':', which is not open on this instance'}.</p>
  <div class="footerrow">${H.deployment.sign_in?'<a class="outline" href="/auth/login">Sign in to a lab workspace</a>':''}${btn('resetDemo','Clear this demonstration','undo','outline')}</div>`);
  return;
 }
 if(!current()){modal('Advanced tools','<p>Open a case to see its record: freeze, measured outcomes, export and deletion.</p>');return}
 const d=await fresh(),h=d.hosted,latest=d.drafts.at(-1),canWrite=h.role&&h.role!=='viewer',canDelete=['owner','reviewer'].includes(h.role);
 const tables=Object.entries(h.outcomes);
 const endpointChoice=Object.entries(h.endpoints).map(([k,t])=>`<label class="checkline"><input type="radio" name="endpoint" value="${k}"> ${safe(t)}</label>`).join('');
 modal('Case record',`<p class="small" role="status">${icon('lock',14)} Stored in the hosted workspace <b>${safe(lab.name)}</b> · case version ${h.version} · your role: ${safe(h.role)}</p>
 <h3>Draft and frozen order</h3>
 ${h.frozen?`<p>Frozen ${safe(when(h.freeze.frozen_at))} from saved version ${h.freeze.draft_revision}: ${h.freeze.order.length} targets, to be compared with <b>${safe(h.freeze.endpoint)}</b>. The frozen order can never be changed. Drafts stay editable and separate.</p><p class="small mono">Lock ${safe(h.freeze.engine_lock_sha256.slice(0,16))}…</p>`
 :!latest||latest.basis!==d.basis||dirty?`<p>${dirty?'Save your draft changes first.':'Save a draft first.'} A freeze fixes one saved version as the order to be scored later, before any outcome is attached.</p>`
 :canWrite?`<p>Freeze saved version ${latest.revision} (${latest.ids.length} targets) as the order to be scored later. This happens once and cannot be undone.</p>
  <fieldset><legend>Which measured endpoint will this order be compared with?</legend>${endpointChoice}</fieldset>
  <label class="checkline"><input type="checkbox" id="freezeOk"> I understand the frozen order cannot be changed</label>
  <div class="footerrow">${btn('freeze','Freeze this version','lock','btn')}</div>`:'<p>Your role cannot freeze an order.</p>'}
 <h3>Measured outcomes</h3>
 ${tables.length?tables.map(([k,t])=>`<p><b>${safe(h.endpoints[k])}</b> · table version ${t.version}, attached ${safe(when(t.attached_at))}${t.scored?'':' · kept separately; not compared with the frozen order'}<br><span class="small">${Object.entries(t.counts).filter(([,n])=>n).map(([s,n])=>`${n} ${s.replace(/_/g,' ')}`).join(' · ')}</span></p>`).join(''):'<p>None attached.</p>'}
 ${h.frozen&&canWrite?`<details${tables.length?'':' open'}><summary>${tables.length?'Attach another table or a correction':'Attach a measured-outcome table'}</summary>
  <p class="small">One CSV or JSON table per endpoint dataset, listing every target once with an explicit state. All rows are accepted or none are. <a href="${links.outcomes_template}" download>Download the outcome template</a></p>
  <label>Outcome table<input type="file" id="outFile" accept=".csv,.json"></label>
  <label>Reason for correction <span class="small">(required only when replacing a table already attached)</span><input id="outReason" maxlength="300"></label>
  <div id="issueSlot"></div><div class="footerrow">${btn('attachOutcomes','Attach outcomes','upload','btn')}</div></details>`:h.frozen?'':'<p class="small">Outcomes can be attached after an order is frozen, so the order cannot be chosen with hindsight.</p>'}
 <h3>Export and deletion</h3>
 <div class="footerrow start">${btn('downloadRecord','Download full case record','download','outline')}${canDelete?btn('deleteCase','Delete this case','close','outline danger'):''}</div>
 ${h.contribution?`<h3>Research contribution</h3>${h.contribution.available&&canWrite?`<p class="small">Optional. Nothing from this case is shared unless you choose this, a second reviewer in your lab approves it, and your lab has a verified authorisation on file.</p><div class="footerrow start">${btn('contribute','Contribute reviewed results','','outline')}</div>`:`<p class="small">${safe(h.contribution.reason||'Not available for your role.')}</p>`}`:''}`);
}
async function freeze(){
 const endpoint=document.querySelector('input[name=endpoint]:checked')?.value;
 if(!endpoint)throw new Error('Choose which measured endpoint this order will be compared with.');
 if(!q('freezeOk').checked)throw new Error('Confirm that you understand the frozen order cannot be changed.');
 await call(caseRoot()+'/freeze',{draft_revision:data.drafts.length,expect_version:state.version,endpoint_dataset:endpoint});
 q('modal').close();await load(current());notify('Order frozen. It can no longer be changed.');await record();
}
async function attachOutcomes(){
 const file=q('outFile').files[0];
 if(!file)throw new Error('Choose an outcome table.');
 const result=await call(caseRoot()+'/outcomes',{file:{name:file.name,text:await file.text()},reason:q('outReason').value.trim()||null,expect_version:state.version});
 q('modal').close();await load(current());
 notify(result.unchanged?'This table is identical to the one already attached.':'Outcome table version '+result.version+' attached.');await record();
}
async function downloadRecord(){
 const r=await fetch(caseRoot()+'/record',{headers:H.headers});
 if(!r.ok)throw new Error('The record could not be exported.');
 download(current()+'-hosted-record.json',await r.text());
}
function deleteCase(){
 modal('Delete this case',`<p>This removes the case, its drafts, its frozen record and its outcome tables from the hosted workspace <b>${safe(lab.name)}</b>. It cannot be undone. Encrypted backups expire on the schedule in the <a href="${links.deletion}">deletion page</a>, and a deleted case is removed again if a backup is ever restored.</p>
 <p>Contributions already submitted from this case are separate: withdraw them under Workspace and members.</p>
 <label>Type the case code <b>${safe(current())}</b> to confirm<input id="deleteCode" autocomplete="off"></label>
 <div class="footerrow">${btn('close','Cancel','','outline')}${btn('deleteNow','Delete permanently','','btn danger')}</div>`);
}
async function deleteNow(){
 if(q('deleteCode').value.trim()!==current())throw new Error('The code does not match.');
 const id=current();await call(caseRoot()+'/delete',{});
 catalog=catalog.filter(m=>m.case_id!==id);q('modal').close();dirty=false;home();notify('Case deleted.');
}

// ---------------------------------------------------------------- contribution: preview, permission, review
let preview=null;
async function contribute(){
 preview=await call(caseRoot()+'/contribution/preview',{});
 const show=v=>typeof v==='object'&&v!==null?(Array.isArray(v)?v.join(', '):Object.entries(v).map(([k,x])=>`${k.replace(/_/g,' ')}: ${x}`).join(' · ')):String(v??'not stated');
 modal('Contribute reviewed results',`<p>${safe(preview.who_decides)}</p>
 <h3>Exactly what would be sent</h3>
 <div class="fields">${preview.fields.map(f=>`<div><b>${safe(f.field)}</b><span>${safe(show(f.value))}</span><small>${safe(f.why)}</small></div>`).join('')}</div>
 <details><summary>See the complete record</summary><pre class="recordText" tabindex="0">${safe(JSON.stringify(preview.record,null,1))}</pre></details>
 <h3>Never included</h3><ul>${preview.never_included.map(t=>`<li>${safe(t)}</li>`).join('')}</ul>
 <h3>What may it be used for?</h3><p class="small">Answer each purpose separately. Nothing is selected for you.</p>
 ${preview.purposes.map(p=>{const a=preview.authorizations[p.id];return `<label class="checkline purpose"><input type="checkbox" data-purpose="${p.id}"> <span><b>${p.id.replace(/_/g,' ')}</b><br>${safe(p.text)}<br><small>${a.verified?'Authorisation on file, verified by the operator, valid until '+safe(when(a.valid_until)):a.pending_verification?'Authorisation recorded by your lab, not yet verified by the operator':'No authorisation on file for this purpose'}</small></span></label>`}).join('')}
 <h3>Storage, retention and withdrawal</h3><p class="small">${safe(preview.storage)} ${safe(preview.retention)}</p><p class="small">${safe(preview.withdrawal)}</p><p class="small">${safe(preview.clinical_claim)} Terms: ${safe(preview.terms_version)} (<a href="${links.terms}" target="_blank" rel="noopener">read</a>).</p>
 <label class="checkline"><input type="checkbox" id="previewOk"> I have reviewed every field above</label>
 <div class="footerrow">${btn('close','Not now','','outline')}${btn('prepare','Prepare for lab review','','btn')}</div>`);
}
async function prepare(){
 const purposes={};document.querySelectorAll('[data-purpose]').forEach(b=>purposes[b.dataset.purpose]=b.checked);
 const done=await call(caseRoot()+'/contribution',{purposes,terms_version:preview.terms_version,payload_sha256:preview.payload_sha256,reviewed_preview:q('previewOk').checked});
 modal('Prepared for lab review',`<p>${safe(done.next)}</p><p>Nothing has been sent. A reviewer finds this request under Workspace and members.</p><div class="footerrow">${btn('close','Done','','btn')}</div>`);
}

// ---------------------------------------------------------------- workspace: members, invitations, contributions
async function workspace(){
 if(!lab){noLab();return}
 const [view,contrib]=await Promise.all([call(labRoot),call(labRoot+'/contributions')]);
 const owner=view.role==='owner',senior=owner||view.role==='reviewer';
 const others=H.labs.filter(l=>l.id!==lab.id);
 modal('Workspace and members',`<p><b>${safe(view.lab.name)}</b> · your role: ${safe(view.role)}<br><span class="small">${view.lab.data_class==='real_authorized'?'Authorised by the operator for real coded data.':'Synthetic data only. Real data stays closed until the operator records your lab’s authorisation.'} ${view.usage.cases} of ${view.lab.max_cases} cases used.</span></p>
 ${others.length?`<h3>Your other workspaces</h3><p>${others.map(l=>`<a href="/app?lab=${l.id}">${safe(l.name)}</a>`).join(' · ')}</p>`:''}
 ${senior?`<h3>Members</h3><div class="members">${view.members.map(m=>`<div><span class="cut">${safe(m.email)}</span><span>${safe(m.role)}${m.revoked_at?' · access revoked':m.expires_at?' · until '+safe(when(m.expires_at)):''}</span>${owner&&m.role!=='owner'&&!m.revoked_at?btn('revoke','Revoke','','link',`data-user="${m.id}"`):'<span></span>'}</div>`).join('')}</div>`:''}
 ${owner?`<details><summary>Invite a colleague</summary><p class="small">Helios does not send email. It creates a single-use code that you pass on yourself; it expires after 72 hours.</p>
  <label>Role<select id="inviteRole"><option value="member">Member: import, edit, save, freeze</option><option value="reviewer">Reviewer: also approve contributions and delete cases</option><option value="viewer">Viewer: read only</option></select></label>
  <div class="footerrow">${btn('invite','Create invitation code','','outline')}</div><div id="inviteOut" role="status"></div></details>`:''}
 <details><summary>Join another workspace with a code</summary><label>Invitation code<input id="joinCode" autocomplete="off"></label><div class="footerrow">${btn('join','Join','','outline')}</div></details>
 <details><summary>Create another workspace</summary><label>Workspace name<input id="labName" maxlength="80"></label><div class="footerrow">${btn('createLab','Create','','outline')}</div></details>
 <h3>Research contributions</h3>
 ${contrib.gate==='off'?'<p class="small">Contributions are closed on this instance.</p>':`
 <p class="small">${contrib.gate==='synthetic'?'Open for synthetic rehearsal data only. ':''}Each purpose needs an authorisation on file, verified by the operator.</p>
 <div class="members">${Object.entries(contrib.authorizations).map(([p,a])=>`<div><span>${p.replace(/_/g,' ')}</span><span>${a.verified?'verified until '+safe(when(a.valid_until)):a.pending_verification?'recorded, awaiting operator verification':'none on file'}</span><span></span></div>`).join('')}</div>
 ${owner?`<details><summary>Record an authorisation document</summary><label>Purpose<select id="authPurpose">${H.purposes.map(p=>`<option value="${p}">${p.replace(/_/g,' ')}</option>`).join('')}</select></label>
  <label>Reference of your approval or agreement document<input id="authRef" maxlength="120" placeholder="e.g. your ethics or data-use approval number"></label>
  <label>Valid for (days)<input id="authDays" type="number" min="1" max="1098" value="365"></label><div class="footerrow">${btn('recordAuth','Record','','outline')}</div></details>`:''}
 ${contrib.requests.length?`<h4>Requests</h4><div class="members">${contrib.requests.map(r=>`<div><span class="cut">${safe(r.case_id||'deleted case')}</span><span>${safe(r.state.replace(/_/g,' '))} · ${Object.entries(r.purposes).filter(([,v])=>v).map(([k])=>k.replace(/_/g,' ')).join(', ')}</span>
  ${r.state==='awaiting_lab_review'&&senior?`<span>${r.mine?'':btn('approve','Approve','','link',`data-request="${r.id}"`)}${btn('decline',r.mine?'Cancel':'Decline','','link',`data-request="${r.id}"`)}</span>`:'<span></span>'}</div>`).join('')}</div>`:'<p class="small">No contribution has been prepared.</p>'}
 ${contrib.receipts.length?`<h4>Receipts</h4><div class="members">${contrib.receipts.map(r=>`<div><span class="mono cut" title="${r.receipt_id}">${r.receipt_id.slice(0,13)}…</span><span>${safe(r.state)} · ${r.purposes.map(p=>p.replace(/_/g,' ')).join(', ')} · in ${r.snapshots} dataset snapshot${r.snapshots==1?'':'s'}, ${r.model_versions} model version${r.model_versions==1?'':'s'}</span>${r.state!=='withdrawn'?btn('withdraw','Withdraw','','link',`data-receipt="${r.receipt_id}"`):'<span></span>'}</div>`).join('')}</div>`:''}`}
 ${owner?`<h3>Close this workspace</h3><p class="small">Closing removes every case in it after the grace period on the <a href="${links.deletion}">deletion page</a>.</p><div class="footerrow start">${btn('closeLab','Close workspace','','outline danger')}</div>`:''}`);
}
function noLab(){
 modal('Create your lab workspace',`<p>A lab workspace is private to the people you invite. It starts as synthetic-data only; real coded data stays closed until the operator has recorded your lab’s authorisation.</p>
 ${H.user.verified?`<label>Workspace name<input id="labName" maxlength="80" placeholder="e.g. Tumour immunology group"></label><div class="footerrow">${btn('createLab','Create workspace','','btn')}</div>`:'<p class="error">Your sign-in provider has not verified your email address, so a workspace cannot be created.</p>'}
 <details><summary>I have an invitation code</summary><label>Invitation code<input id="joinCode" autocomplete="off"></label><div class="footerrow">${btn('join','Join','','outline')}</div></details>`);
}
const extra={
 record,freeze,attachOutcomes,downloadRecord,deleteCase,deleteNow,contribute,prepare,workspace,
 resetDemo:async()=>{if(!confirm('Clear every case in this demonstration?'))return;await call('/api/demo/reset',{});dirty=false;location.href='/demo'},
 signOut:async()=>{await call('/auth/logout',{});location.href='/'},
 createLab:async()=>{const made=await call('/api/labs',{name:q('labName').value});location.href='/app?lab='+made.id},
 join:async()=>{const joined=await call('/api/invites/accept',{invite:q('joinCode').value.trim()});location.href='/app?lab='+joined.lab},
 invite:async()=>{const made=await call(labRoot+'/invites',{role:q('inviteRole').value,hours:72});q('inviteOut').innerHTML=`<p>Pass this code on yourself. It works once.</p><input readonly aria-label="Invitation code" value="${safe(made.invite)}">`},
 revoke:async({user})=>{if(!confirm('Revoke this member’s access now?'))return;await call(labRoot+'/members/'+user,{action:'revoke'});await workspace()},
 recordAuth:async()=>{await call(labRoot+'/authorizations',{purpose:q('authPurpose').value,basis_ref:q('authRef').value,valid_days:+q('authDays').value});await workspace();notify('Recorded. The operator must verify it.')},
 approve:async({request})=>{if(!confirm('Approve this contribution? The record shown in its preview is then sent to the restricted store.'))return;const r=await call(labRoot+'/contributions/'+request+'/review',{decision:'approve',confirm:true});await workspace();notify(r.state==='submitted'?'Submitted. Receipt '+r.receipt.slice(0,8)+'… is held in quarantine.':r.reason)},
 decline:async({request})=>{await call(labRoot+'/contributions/'+request+'/review',{decision:'decline'});await workspace()},
 withdraw:async({receipt})=>{if(!confirm('Withdraw this contribution? It is excluded from every later dataset and from model promotion.'))return;await call(labRoot+'/receipts/'+receipt+'/withdraw',{reason:'permission_withdrawn'});await workspace();notify('Withdrawn.')},
 closeLab:async()=>{if(!confirm('Close this workspace and schedule all of its cases for deletion?'))return;await call(labRoot+'/close',{});location.href='/app'}
};
// Links written by the Studio script that point at the record panel.
document.addEventListener('click',e=>{const a=e.target.closest('a[href="#record"]');if(a){e.preventDefault();q('modal').close();record().catch(fail)}});
H.ready=()=>{Object.assign(actions,extra);if(!demo&&!lab)noLab()};
})();
