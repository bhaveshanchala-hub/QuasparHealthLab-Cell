'use strict';
// The Sample Map inside the browser workspace. This page is framed by the Studio page and reaches the
// research engine only through it; the page itself is served with a policy that allows no connection.
window.HELIOS_HOST={
 data:'research',frame:true,sample:'/demo/sample-map',
 unreachable:'The research engine in this tab stopped. Reload the page to start it again.',
 call:(path,body)=>parent.HELIOS_BRIDGE.call(path,body),
 setup({$}){
  for(const a of document.querySelectorAll('a[href="/vaccine-cases"]')){a.href='#';a.addEventListener('click',e=>{e.preventDefault();parent.HELIOS_BRIDGE.close()})}
  $('brand').setAttribute('aria-label','Back to your cases');
  $('where-line').textContent='Browser workspace · Read in this tab, not uploaded · Kept only in a project file you save';
  $('open').innerHTML=$('open').innerHTML.replace('Import','Link cases').replace(' CSV','');
  // Escape closes the map from inside the frame too: the Studio page behind it never sees these keys.
  document.addEventListener('keydown',e=>{
   if(e.key==='Escape'&&!document.querySelector('dialog[open]'))parent.HELIOS_BRIDGE.close();
  });
 }
};
