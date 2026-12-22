// The spatial review, driven in the packaged build. Everything asserted here is read from the engine's
// own answers through window.HELIOS_SPATIAL, never measured off the picture.
const {chromium}=require('playwright');
// Drive the spatial review in the packaged build:
//   python src/studio_bundle.py --serve 8951 --version check
//   NODE_PATH=<playwright> node tests/browser_spatial.cjs
const PORT=process.env.PORT||8951;
const SHOTS=process.env.SHOTS||require('path').join(require('os').tmpdir(),'helios-spatial-shots');
let pass=0,fail=0;
const ok=(name,cond,extra='')=>{if(cond){pass++;console.log('  pass  '+name+(extra?'  '+extra:''))}
 else{fail++;console.log('  FAIL  '+name+(extra?'  '+extra:''))}};

(async()=>{
 require('fs').mkdirSync(SHOTS,{recursive:true});
 const browser=await chromium.launch({args:['--no-sandbox','--use-gl=swiftshader','--enable-unsafe-swiftshader']});
 const page=await browser.newPage({viewport:{width:1440,height:960},deviceScaleFactor:2});
 const problems=[];
 page.on('console',m=>{if(m.type()==='error')problems.push(m.text())});
 page.on('pageerror',e=>problems.push('pageerror: '+e.message));
 const net=[];
 page.on('request',r=>net.push(r.url()));

 await page.goto('http://127.0.0.1:'+PORT+'/',{waitUntil:'domcontentloaded'});
 await page.waitForFunction(()=>window.HELIOS_HOST&&window.HELIOS_HOST.engineReady===true&&window.HELIOS_SPATIAL,null,{timeout:240000});
 console.log('engine ready');

 // --- the ordinary workspace is untouched until the viewer is asked for -------------------------
 ok('spatial script present', await page.evaluate(()=>typeof window.HELIOS_SPATIAL==='object'));
 ok('viewer closed at startup', await page.evaluate(()=>document.getElementById('spatialLayer').hidden===true));
 ok('no engine work done for it yet', await page.evaluate(()=>window.HELIOS_SPATIAL.state()===null));

 // --- open it ------------------------------------------------------------------------------------
 await page.click('[data-act="spatialOpen"]');
 await page.waitForSelector('#sExample',{timeout:20000});
 await page.waitForFunction(()=>/NIfTI/.test(document.getElementById('sProfile').textContent),null,{timeout:30000});
 await page.screenshot({path:SHOTS+'/01-open-files.png'});
 ok('the profile is shown before any file is read',
   (await page.textContent('#sProfile')).includes('NIfTI'));

 const t0=Date.now();
 await page.click('#sExample');
 await page.waitForFunction(()=>window.HELIOS_SPATIAL.state()!==null&&window.HELIOS_SPATIAL.mesh()!==null
   &&window.HELIOS_SPATIAL.evidence()!==null,null,{timeout:180000});
 const opened=Date.now()-t0;
 console.log('opened in '+opened+' ms');

 const st=await page.evaluate(()=>window.HELIOS_SPATIAL.state());
 ok('voxel count is the kit\'s', st.geometry.voxels===83110, String(st.geometry.voxels));
 ok('volume is the kit\'s', Math.abs(st.geometry.mL-65.74130859375)<1e-9, String(st.geometry.mL));
 ok('transform came from the sform', /sform/.test(st.mask.affine_source), st.mask.affine_source);
 ok('orientation letters are RAS', st.mask.axis_directions==='RAS', st.mask.axis_directions);
 ok('four specimens are placed', st.samples.length===4, st.samples.map(s=>s.specimen).join(','));
 ok('none held, none unmapped', st.held.length===0&&st.unmapped.length===0);

 const mesh=await page.evaluate(()=>window.HELIOS_SPATIAL.mesh());
 ok('a real mesh was built from the mask', mesh.triangles>10000, mesh.triangles+' triangles');
 ok('the mesh is exact, not reduced', mesh.exact===true, mesh.attribution);

 // --- the picture is actually drawn ---------------------------------------------------------------
 const painted=await page.evaluate(()=>({...window.HELIOS_SPATIAL.painted(),fallback:window.HELIOS_SPATIAL.fallback()}));
 ok('the surface is on the canvas', painted.fallback||(painted.lit>20000&&painted.lit<painted.total*0.9),
   painted.lit+' of '+painted.total+' pixels drawn, fallback='+painted.fallback);
 const pins=await page.$$('#sPins .pin');
 ok('one marker per placed specimen', pins.length===4, String(pins.length));
 await page.screenshot({path:SHOTS+'/02-lesion.png'});

 // Compare modes at precisely the same pose. A screenshot alone cannot verify placement.
 if(!painted.fallback){
  const capture=()=>page.evaluate(()=>{
   const viewer=window.HELIOS_SPATIAL;
   viewer.painted();
   const data=viewer.state(),overlay=document.querySelector('#sPins');
   return {mode:viewer.mesh().displayMode,shift:viewer.mesh().maxShiftMM,
    stable:JSON.stringify([data.geometry,data.samples,viewer.evidence(),
     [...overlay.querySelectorAll('.pin')].map(el=>[el.dataset.specimen,el.style.left,el.style.top])])};
  });
  const first=await capture();
  ok('smooth mode rendered with bounded displacement',first.mode==='smooth'&&first.shift>0&&first.shift<0.75);
  await page.click('#sOriginal');
  const original=await capture();
  ok('voxel view keeps every site and evidence value',original.mode==='voxel'&&original.shift===0&&first.stable===original.stable);
  await page.screenshot({path:SHOTS+'/02-voxel-faces.png'});
  await page.click('#sSmooth');
  const back=await capture();
  ok('switching back preserves geometry and evidence',back.mode==='smooth'&&back.stable===first.stable&&back.shift===first.shift);
  const scale=await page.evaluate(()=>{
   const c=document.querySelector('#sCanvas').getBoundingClientRect();
   const mm=parseFloat(document.querySelector('#sScale span').textContent);
   const bar=document.querySelector('#sScale i').getBoundingClientRect();
   return Math.abs(bar.width-mm*Math.min(c.width,c.height)/(60.75*1.42));
  });
  ok('horizontal ruler agrees with physical projection',scale<0.1,scale+' CSS px');
 }

 // --- turning it ------------------------------------------------------------------------------------
 const before=await page.evaluate(()=>document.querySelector('#sPins .pin').style.left);
 await page.focus('#sCanvas');
 for(let i=0;i<6;i++)await page.keyboard.press('ArrowRight');
 await page.waitForTimeout(350);
 const after=await page.evaluate(()=>document.querySelector('#sPins .pin').style.left);
 ok('the arrow keys turn the lesion and carry the markers', before!==after, before+' -> '+after);
 const beh=await page.evaluate(()=>window.HELIOS_SPATIAL.occluded());
 ok('behind-the-surface is decided per marker', Object.keys(beh).length===4, JSON.stringify(beh));
 await page.screenshot({path:SHOTS+'/03-turned.png'});
 await page.click('#sReset');await page.waitForTimeout(250);

 // --- the slices ---------------------------------------------------------------------------------
 const sl=await page.evaluate(()=>window.HELIOS_SPATIAL.slices());
 ok('three planes are loaded', Object.keys(sl).length===3, Object.values(sl).map(s=>s.plane).join(','));
 ok('the planes are the three named ones',
   ['sagittal','coronal','axial'].every(p=>Object.values(sl).some(s=>s.plane===p)));
 const drawn=await page.evaluate(()=>{
  const c=document.getElementById('sSlice2');const x=c.getContext('2d').getImageData(0,0,c.width,c.height).data;
  let n=0;for(let i=0;i<x.length;i+=4)if(x[i]+x[i+1]+x[i+2]>24)n++;return {n,w:c.width,h:c.height};
 });
 ok('the axial slice has image in it', drawn.n>500, drawn.n+' pixels of '+drawn.w+'x'+drawn.h);

 // --- the required swap -------------------------------------------------------------------------
 // The kit's requirement is stated for an individual measurement, so it is checked on one: swapping
 // C19 for C08 must cost S03 its positive record and give S04 one, leaving the count and the geometry
 // alone. The draft is first put back to the baseline and the swap made again live, so a hard-coded
 // example could not pass.
 await page.evaluate(()=>window.HELIOS_SPATIAL.setMeasurement('peptide_ifn_gamma'));
 await page.waitForTimeout(400);
 const base=await page.evaluate(()=>window.HELIOS_SPATIAL.evidence());
 const read=(e,s,side)=>{const r=e.samples.find(x=>x.specimen===s);return r?r[side].status:'?'};
 ok('the measurement switcher reaches the engine', base.measurement==='peptide_ifn_gamma', base.title);
 ok('S03 is positive in the baseline', read(base,'SYNTH-S03','baseline')==='yes');
 ok('S04 is negative in the baseline', read(base,'SYNTH-S04','baseline')==='no');
 ok('S03 loses its positive record and becomes unresolved', read(base,'SYNTH-S03','draft')==='open',
   read(base,'SYNTH-S03','draft'));
 ok('S04 gains one', read(base,'SYNTH-S04','draft')==='yes', read(base,'SYNTH-S04','draft'));
 ok('the positive count is the same before and after the swap',
   base.counts.baseline.positive===base.counts.draft.positive,
   base.counts.baseline.positive+' -> '+base.counts.draft.positive);
 ok('only those two specimens change their answer',
   base.changed.length===2&&base.changed.every(c=>['SYNTH-S03','SYNTH-S04'].includes(c.specimen)
     &&c.status_changed&&(c.gained.length||c.lost.length)),
   JSON.stringify(base.changed.map(c=>[c.specimen,c.from,c.to,c.lost,c.gained])));
 ok('the change names the target behind it',
   base.changed.some(c=>c.lost.includes('SYNTHETIC-C19'))&&base.changed.some(c=>c.gained.includes('SYNTHETIC-C08')));
 const geomBefore=JSON.stringify(base.geometry);

 // put the draft back, then make the swap live
 await page.evaluate(()=>window.HELIOS_SPATIAL.setDraft(window.HELIOS_SPATIAL.baseline()));
 await page.waitForTimeout(400);
 const flat=await page.evaluate(()=>window.HELIOS_SPATIAL.evidence());
 ok('with the baseline as the draft nothing changes', flat.changed.length===0,
   JSON.stringify(flat.changed));
 ok('S03 is positive again', read(flat,'SYNTH-S03','draft')==='yes');
 const pinsFlat=await page.evaluate(()=>[...document.querySelectorAll('#sPins .pin')].map(p=>p.style.left+','+p.style.top));

 await page.evaluate(()=>window.HELIOS_SPATIAL.swap('SYNTHETIC-C19','SYNTHETIC-C08'));
 await page.waitForTimeout(400);
 const now=await page.evaluate(()=>window.HELIOS_SPATIAL.evidence());
 ok('the live swap reproduces the required result',
   read(now,'SYNTH-S03','draft')==='open'&&read(now,'SYNTH-S04','draft')==='yes',
   read(now,'SYNTH-S03','draft')+' / '+read(now,'SYNTH-S04','draft'));
 ok('the geometry is untouched by the swap', JSON.stringify(now.geometry)===geomBefore);
 ok('the occupied voxel count is identical', now.geometry.voxels===83110);
 const pinsAfter=await page.evaluate(()=>[...document.querySelectorAll('#sPins .pin')].map(p=>p.style.left+','+p.style.top));
 ok('the markers do not move when the selection changes',
   JSON.stringify(pinsFlat)===JSON.stringify(pinsAfter));
 await page.evaluate(()=>window.HELIOS_SPATIAL.undo());
 await page.waitForTimeout(350);
 const undone=await page.evaluate(()=>window.HELIOS_SPATIAL.evidence());
 ok('undo puts the draft back', read(undone,'SYNTH-S03','draft')==='yes');
 await page.evaluate(()=>window.HELIOS_SPATIAL.swap('SYNTHETIC-C19','SYNTHETIC-C08'));
 await page.waitForTimeout(400);
 await page.screenshot({path:SHOTS+'/04-swapped.png'});

 // --- picking a specimen --------------------------------------------------------------------------
 await page.click('#sPins .pin[data-specimen="SYNTH-S03"]');
 await page.waitForSelector('#sSources table',{timeout:20000});
 const locator=await page.textContent('#sSiteReadout');
 ok('selected site shows coordinates and provenance',locator.includes('SYNTH-S03')&&locator.includes('10.125')
   &&locator.includes('locations.csv')&&locator.includes('row 4'),locator);
 const src=await page.textContent('#sSources');
 ok('the source panel names the file and row behind the answer', /row \d+/.test(src));
 ok('the source panel names the exact position', /voxel \d+, \d+, \d+/.test(src));
 await page.screenshot({path:SHOTS+'/05-source.png'});

 // --- the second mode --------------------------------------------------------------------------------
 await page.evaluate(()=>window.HELIOS_SPATIAL.setMode('replay'));
 await page.waitForFunction(()=>window.HELIOS_SPATIAL.replay()!==null,null,{timeout:30000});
 await page.waitForTimeout(250);
 const rep=await page.evaluate(()=>window.HELIOS_SPATIAL.replay());
 ok('the replay mode opens separately', await page.evaluate(()=>window.HELIOS_SPATIAL.mode()==='replay'));
 ok('with nothing released it says so', rep.available===false&&/No follow-up results available/.test(rep.why), rep.why);
 ok('it shows no observed result it does not have', rep.rows.length===0);
 ok('nothing is ever placed on the lesion', rep.placed_on_the_lesion.length===0);
 const replayText=await page.textContent('#sPanel');
 ok('it names the one road to an outcome', /freeze the\s+shortlist/i.test(replayText.replace(/\s+/g,' '))
   ||/freeze the shortlist/i.test(replayText.replace(/\s+/g,' ')));
 ok('it lists the fields a result would need to be placed', /specimen_id/.test(replayText));
 // Hidden means hidden: the cards are out of the layout and out of the accessibility tree, not merely
 // scrolled away, so neither a reader nor a screen reader meets them in this mode.
 const onScreen=await page.evaluate(()=>[...document.querySelectorAll('#sPanel .sCard')]
   .filter(c=>c.offsetParent!==null).map(c=>(c.querySelector('h3')||{}).textContent||''));
 ok('the draft comparison is not on screen in this mode',
   !onScreen.some(t=>/Compare drafts|At each sample|Measurement/.test(t)), JSON.stringify(onScreen));
 await page.screenshot({path:SHOTS+'/07-replay.png'});
 await page.evaluate(()=>window.HELIOS_SPATIAL.setMode('compare'));
 await page.waitForTimeout(300);
 ok('and the comparison comes back', (await page.textContent('#sPanel')).includes('Compare drafts'));

 // --- the counts are of specimens, never of volume --------------------------------------------------
 const panel=await page.textContent('#sPanel');
 ok('every count states its denominator', /of \d+ placed/.test(panel));
 ok('the view says what it does not claim',
   /fraction of positive samples/i.test(panel)||/not .*volume/i.test(panel));
 ok('no interpolation is claimed', !/heat ?map|interpolat/i.test(panel.replace(/No interpolation[^.]*\./gi,'')));

 // --- nothing left the tab -------------------------------------------------------------------------
 const outside=net.filter(u=>!u.startsWith('http://127.0.0.1:'+PORT)&&!u.startsWith('blob:'));
 ok('no request left this machine', outside.length===0, outside.join(' '));
 const imaging=net.filter(u=>/\.nii/.test(u));
 ok('no imaging file was ever fetched over the network', imaging.length===0, imaging.join(' '));
 const opened2=net.filter(u=>/example/.test(u));
 ok('the example travels in the verified manifest, fetched once at startup',
   opened2.length===1&&/example\.zip\?v=/.test(opened2[0]), opened2.join(' '));

 // --- a phone ---------------------------------------------------------------------------------------
 await page.setViewportSize({width:390,height:844});
 await page.waitForTimeout(450);
 const overflow=await page.evaluate(()=>document.documentElement.scrollWidth-document.documentElement.clientWidth);
 ok('no sideways scroll on a phone', overflow<=1, String(overflow));
 ok('the evidence comes first on a phone', await page.evaluate(()=>{
  const b=document.getElementById('sPanel').getBoundingClientRect();
  const v=document.getElementById('sView').getBoundingClientRect();return b.top<v.top}));
 await page.screenshot({path:SHOTS+'/06-phone.png',fullPage:false});
 await page.setViewportSize({width:1440,height:960});

 // --- closing gives the voxels back --------------------------------------------------------------
 await page.keyboard.press('Escape');
 await page.waitForTimeout(600);
 ok('closing clears the open review', await page.evaluate(()=>window.HELIOS_SPATIAL.state()===null));
 const openNow=await page.evaluate(async()=>(await window.HELIOS_HOST.call('/api/spatial')).open);
 ok('the engine holds no voxels afterwards', openNow.length===0, JSON.stringify(openNow));

 // The two the workspace causes on purpose: it proves its own lock by making a request that must fail.
 const unexpected=problems.filter(t=>!/manifest\.json/.test(t));
 ok('the page proved its lock', problems.some(t=>/Content Security Policy/.test(t)));
 ok('no other console errors', unexpected.length===0, unexpected.slice(0,3).join(' | '));
 console.log('\n'+pass+' checks passed, '+fail+' failed · opened in '+opened+' ms');
 await browser.close();
 process.exit(fail?1:0);
})().catch(async e=>{console.error('HARNESS ERROR',e);process.exit(2)});
