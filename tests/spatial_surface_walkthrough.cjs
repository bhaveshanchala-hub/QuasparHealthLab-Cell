// A researcher-driven walkthrough of the 3D review, recorded from a running build.
//   node tests/spatial_surface_walkthrough.cjs http://127.0.0.1:8955 OUT_DIR [CASE_DIR]
// Every movement is a real mouse or keyboard action on the page; nothing is injected into it and the
// camera never moves by itself. CASE_DIR is the output of tests/make_spatial_acceptance_case.py; with
// it the recording goes on to open that case through the file picker.
const {chromium}=require('playwright');
const fs=require('fs'),path=require('path');
const [BASE='http://127.0.0.1:8951',OUT='walkthrough',CASE='']=process.argv.slice(2);
(async()=>{
 fs.mkdirSync(OUT,{recursive:true});
 const browser=await chromium.launch({args:['--no-sandbox','--use-gl=swiftshader','--enable-unsafe-swiftshader']});
 const context=await browser.newContext({viewport:{width:1280,height:800},recordVideo:{dir:OUT,size:{width:1280,height:800}}});
 const page=await context.newPage();
 const pause=ms=>page.waitForTimeout(ms);
 const drawn=()=>page.waitForFunction(()=>{const S=window.HELIOS_SPATIAL,m=S.mesh();return S.state()&&m&&S.evidence()&&Object.keys(S.slices()).length===3
   &&(!('displayMode' in m)||m.displayMode==='smooth'||document.getElementById('sSmooth')?.disabled)},null,{timeout:180000});
 // A drag across the picture, the way a hand does it: press, move in small steps, release.
 async function drag(fromX,toX,fromY,toY,ms){
  const box=await page.locator('#sCanvas').boundingBox(),steps=Math.round(ms/24);
  const at=t=>[box.x+box.width*(fromX+(toX-fromX)*t),box.y+box.height*(fromY+(toY-fromY)*t)];
  await page.mouse.move(...at(0));await page.mouse.down();
  for(let i=1;i<=steps;i++){await page.mouse.move(...at(i/steps));await pause(24)}
  await page.mouse.up();
 }
 await page.goto(BASE+'/',{waitUntil:'domcontentloaded'});
 await page.waitForFunction(()=>window.HELIOS_HOST&&window.HELIOS_HOST.engineReady===true&&window.HELIOS_SPATIAL,null,{timeout:240000});
 await pause(800);
 await page.click('[data-act="spatialOpen"]');await page.waitForSelector('#sExample');await pause(1200);
 await page.click('#sExample');await drawn();await pause(1500);
 // One full turn and a little more, then tilt.
 await drag(0.12,0.92,0.55,0.55,7000);await pause(400);
 await drag(0.92,0.50,0.55,0.30,3200);await pause(900);
 // The original boundary is one click away.
 await page.click('#sOriginal');await pause(1800);
 await drag(0.40,0.62,0.45,0.50,2400);await pause(900);
 await page.click('#sSmooth');await pause(1400);
 await page.click('#sReset');await pause(900);
 // A site, in the picture and in the three original planes.
 await page.click('#sPins .pin[data-specimen="SYNTH-S03"]');await pause(1600);
 await page.locator('.sSlice').first().scrollIntoViewIfNeeded();await pause(2600);
 await page.locator('#sSources').scrollIntoViewIfNeeded();await pause(2200);
 await page.locator('#sCanvas').scrollIntoViewIfNeeded();await pause(600);
 // One target changed: the answers move, the lesion and the markers do not.
 await page.click('#sPanel [data-measure="peptide_ifn_gamma"]');await pause(1500);
 // The example opens with the supplied draft, which already holds the change. Put the baseline back,
 // make the change by hand, and undo it.
 await page.click('#sRevert');await pause(2200);
 await page.selectOption('#sDraftRows select[data-slot="2"]','SYNTHETIC-C08');await pause(2800);
 await page.click('#sUndo');await pause(1800);
 await page.keyboard.press('Escape');await pause(900);
 if(CASE){
  const names=['ACC-image.nii.gz','ACC-mask.nii.gz','ACC-sites.csv','ACC-evidence.csv','ACC-case.json'].map(n=>path.join(CASE,'files',n));
  await page.click('[data-act="spatialOpen"]');await page.waitForSelector('#sPick');await pause(900);
  const [dialog]=await Promise.all([page.waitForEvent('filechooser'),page.click('#sPick')]);
  await dialog.setFiles(names);
  await page.waitForSelector('#sOpen');await pause(2600);
  await page.locator('#sOpen').scrollIntoViewIfNeeded();await pause(1500);
  await page.click('#sOpen');await drawn();await pause(1500);
  await drag(0.12,0.92,0.55,0.55,7000);await pause(500);
  await page.click('#sOriginal');await pause(1600);await page.click('#sSmooth');await pause(1200);
  await page.click('#sReset');await pause(700);
  await page.click('#sPins .pin[data-specimen="SYNTH-P05"]');await pause(1500);
  await page.locator('.sSlice').first().scrollIntoViewIfNeeded();await pause(2800);
  await page.locator('#sSources').scrollIntoViewIfNeeded();await pause(2200);
 }
 const video=page.video();
 await context.close();
 const file=await video.path();
 fs.renameSync(file,path.join(OUT,'helios-surface-walkthrough.webm'));
 await browser.close();
 console.log(path.join(OUT,'helios-surface-walkthrough.webm'));
})().catch(e=>{console.error(e);process.exit(1)});
