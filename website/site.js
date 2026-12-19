// Helios Lab website. No network requests, no storage, no analytics.
(function(){
 'use strict';
 var top=document.querySelector('.top'),menu=document.getElementById('menu'),nav=document.getElementById('nav');
 function shade(){if(top)top.classList.toggle('scrolled',window.scrollY>4)}
 window.addEventListener('scroll',shade,{passive:true});shade();
 if(menu&&nav){
  var close=function(){nav.classList.remove('open');menu.setAttribute('aria-expanded','false')};
  menu.addEventListener('click',function(){
   var open=!nav.classList.contains('open');
   nav.classList.toggle('open',open);menu.setAttribute('aria-expanded',String(open));
  });
  nav.addEventListener('click',function(e){if(e.target.closest('a'))close()});
  document.addEventListener('keydown',function(e){if(e.key==='Escape')close()});
 }
 var here=document.body.getAttribute('data-page');
 document.querySelectorAll('[data-nav]').forEach(function(a){
  if(a.getAttribute('data-nav')===here)a.setAttribute('aria-current','page');else a.removeAttribute('aria-current');
 });

 // The sphere. Decorative only: its positions, colour and timing depend on nothing but the clock.
 // The drawing code between the two markers is copied by website/build.py, unchanged, from the
 // Studio's own page (src/studio/studio.js), so the website and the application show the same sphere.
 function drawOrb(canvas,control){
  var g=canvas.getContext('2d');
  if(!g){control.disabled=true;return}
/*__ORB_CORE__*/
  var frame=0,elapsed=0,last=0,next=0,inView=true,paused=false,period=1000/30;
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
   var shown=canvas.offsetParent!==null;
   var active=!document.hidden&&shown&&inView&&!paused&&!reduced.matches;
   if(active&&!frame){last=next=0;frame=requestAnimationFrame(animate)}
   if(!active&&frame){cancelAnimationFrame(frame);frame=0}
  }
  control.addEventListener('click',function(){paused=!paused;sync()});
  document.addEventListener('visibilitychange',sync);
  window.addEventListener('hashchange',function(){setTimeout(sync,0)});
  reduced.addEventListener('change',sync);
  if('IntersectionObserver' in window){
   new IntersectionObserver(function(entries){inView=entries[entries.length-1].isIntersecting;sync()}).observe(canvas);
  }
  paint(0);sync();
  canvas.setAttribute('data-ready','1');
 }
 var orb=document.getElementById('orb'),control=document.getElementById('orbControl');
 if(orb&&control)drawOrb(orb,control);
})();
