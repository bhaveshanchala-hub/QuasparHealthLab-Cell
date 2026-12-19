"""Rebuild the desktop distribution and its read-only-input, synthetic HTML preview."""
import argparse
import base64
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import zipfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import studio_drafts
import vaccine_case

START = """HELIOS  /  VACCINE STUDIO

On Windows, extract the entire ZIP to a new folder. Close any old Helios
server with Ctrl+C. Double-click Start Helios.bat and leave its window open.
On macOS or Linux, run bash "Start Helios.command" from this folder.

Use Python 3.12. First launch downloads NumPy 1.26.4 if needed. After setup,
the app runs locally. If a browser tab does not open, go to
http://127.0.0.1:8787/vaccine-cases

Try a sample case to start. Click a target for its evidence. Use the bookmark
in the Draft column to add or remove a target. A filled bookmark means the
target is in the draft. Compare changes, then save your draft.
Export downloads a JSON snapshot. Advanced tools opens formal study records.

For your own research, download the CSV template. Replace all example rows.
Use one coded patient, one specimen and one row per candidate. The file guide
explains each field. Do not include personal identifiers in files or notes.
No raw sequence files or patient reports. This local service has no login.
Use a trusted computer. Coded cases are kept in your home folder under
Helios/Studio. A folder from an earlier version (qhl-pilot/Studio) keeps
being used where it is.

The starting set uses up to three supplied binding estimates, lowest nM
first. With no estimates the draft starts empty. The measurements on screen
are the ones reported for this case. Changing a draft only changes the set
and the evidence summary. This software does not design vaccine sequences,
simulate tumor response or recommend treatment.

Press Ctrl+C in the server window when finished.
"""
BATCH = """@echo off
setlocal DisableDelayedExpansion
cd /d "%~dp0application" || exit /b 1
call pilot\\launch-windows.bat
exit /b %errorlevel%
"""
UNIX = '''#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/application"
exec bash pilot/launch.sh
'''
INCLUDE = [
    'src', 'pilot/launch.sh', 'pilot/launch-macos.command', 'pilot/launch-windows.bat',
    'pilot/launch_studio.py', 'LICENSE', 'experiments/display-recognition-1/examples',
    'experiments/vaccine-case-1/demo-model.json', 'experiments/vaccine-case-1/evidence-index.json',
    'experiments/vaccine-case-1/plan.json',
    # the verified claim library Studio searches (5.3 MB, BM25 only: no vectors, no model needed)
    'experiments/evidence-library-2/library.json',
]
# The pilot instrument holds the answers to the pilot's marked statements. It is run by
# the coordinator from the Helios checkout and must never reach a participant's install.
EXCLUDE = {'src/studio_pilot.py'}


def git(*args):
    return subprocess.check_output(['git', *args],cwd=ROOT).decode().strip()


def archive(out):
    paths=[p for p in git('ls-files','--',*INCLUDE).splitlines() if p not in EXCLUDE]
    if git('status','--porcelain','--',*INCLUDE):
        raise RuntimeError("Commit the release files in the local source checkout before packaging.")
    files={'Start Helios.bat':BATCH.replace('\n','\r\n').encode(),
           'Start Helios.command':UNIX.encode(),'Read me.txt':START.encode()}
    for name in paths:
        p=ROOT/name
        if (p.is_symlink() or p.suffix not in ('.py','.js','.html','.woff2','.txt','.css','.json',
                                              '.sql','.sh','.command','.bat','') or
                (p.suffix=='.json' and not name.startswith('experiments/'))):
            raise ValueError(name)
        raw=p.read_bytes()
        if p.suffix=='.bat':
            raw=raw.replace(b'\r\n',b'\n').replace(b'\n',b'\r\n')
        files['application/'+name]=raw
    for required in ('src/studio/studio.js','src/qhl_studio.py','src/studio_drafts.py','pilot/launch_studio.py'):
        assert 'application/'+required in files
    manifest={'source':git('rev-parse','HEAD'),'python':'3.12','numpy':'1.26.4',
              'sha256':{k:hashlib.sha256(v).hexdigest() for k,v in files.items()}}
    files['application/manifest.json']=json.dumps(manifest,indent=2).encode()
    dest=out/'Helios-Studio.zip'
    with zipfile.ZipFile(dest,'w') as z:
        for name,raw in files.items():
            info=zipfile.ZipInfo('Helios-Studio/'+name)
            info.create_system=3
            info.external_attr=(0o100755 if name.endswith(('.sh','.command')) else 0o100644)<<16
            z.writestr(info,raw,compress_type=zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(dest) as z:
        assert z.testzip() is None
        for k,v in files.items():
            assert z.read('Helios-Studio/'+k)==v
    print(dest,len(files),'files verified')


def preview(out):
    with tempfile.TemporaryDirectory() as root:
        demo=studio_drafts.load(vaccine_case.VaccineCaseStore(root).open_synthetic_demo())
    assert demo['view']['meta']['synthetic']
    # Embed only what the target editor displays. No underlying models or private store.
    demo['view']={k:demo['view'][k] for k in ('meta','matrix','study_mode','locked','ranking_frozen')}
    assets=ROOT/'src/studio'
    text=lambda name:(assets/name).read_text(encoding='utf-8')
    font=base64.b64encode((assets/'dm-sans.woff2').read_bytes()).decode()
    css=text('style.css').replace('/studio/dm-sans.woff2','data:font/woff2;base64,'+font)
    js=text('studio.js')
    a=js.index('async function api(')
    b=js.index('let timer;',a)
    stub="""const example=__SAMPLE__;
async function api(path,body){
 const id=example.view.meta.case_id;
 if(path==='?studio=1')return {cases:[example.view.meta]};
 if(path==='/open-demo')return example.view;
 if(path==='/'+id+'/studio')return JSON.parse(JSON.stringify(example));
 if(path==='/'+id+'/studio-drafts'){
  const entry={...body,revision:example.drafts.length+1,saved:new Date().toISOString()};
  example.drafts.push(entry);return entry;
 }
 throw Error('Open the installed app to work with other cases.');
}
""".replace('__SAMPLE__',json.dumps(demo,ensure_ascii=True).replace('<',r'\u003c'))
    js=js[:a]+stub+js[b:]
    js=js.replace("if(hash!==location.hash)history.replaceState(null,'',location.pathname+hash);","")
    js=js.replace("if(location.hash.length>1)await load(decodeURIComponent(location.hash.slice(1)))","")
    js=js.replace("saved on this computer","saved for this preview session")
    js=js.replace("Files and drafts stay in the local workspace on this computer.","The preview uses invented data. Reloading clears edits. Export a draft to keep it.")
    js+="""
function installInfo(){
 modal('Open the desktop app','<p>This interactive preview uses only the synthetic case. To read your own coded files, extract the Helios Studio ZIP and run Start Helios.bat.</p><p>Draft versions in the preview last until you reload. Use Export to keep a copy.</p><div class="footerrow">'+btn('demo','Try a sample case','flask','btn')+'</div>');
}
actions.pick=actions.run=installInfo;
$('upload').disabled=true;
document.addEventListener('click',e=>{if(e.target.closest('a')){e.preventDefault();installInfo()}},true);
window.addEventListener('drop',e=>{e.preventDefault();e.stopImmediatePropagation();$('drop').classList.remove('over');installInfo()},true);
"""
    html=text('index.html').replace('__STUDIO_CSS__',css).replace('__STUDIO_JS__',js)
    html=html.replace(' nonce="__NONCE__"','').replace('Local workspace<small>On this computer','Interactive preview<small>Sample data only')
    html=html.replace('Files stay on this device','Sample preview').replace('Drop coded CSV or JSON files here','Open the desktop app to upload your own files')
    html=html.replace('<title>','''<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'; script-src 'unsafe-inline'; font-src data:; img-src data:; base-uri 'none'"><title>''')
    html+='\n<!--\n'+text('OFL.txt').replace('--','- -')+'\n'+(ROOT/'LICENSE').read_text().replace('--','- -')+'\n-->'
    dest=out/'Helios-Preview.html'
    dest.write_text(html,encoding='utf-8')
    print(dest)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    dest=parser.parse_args().output
    dest.mkdir(parents=True,exist_ok=True)
    archive(dest)
    preview(dest)
