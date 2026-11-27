'use strict';
(() => {
  if(!window.HTMLDialogElement || !HTMLDialogElement.prototype.showModal)return;
  const storageKey='molecular-qubit-atlas:opening:qubit-neighbours';
  const filmUrl='movies/atlas-opening.mp4?v=qubit-neighbours';
  let dialog,video,playButton,progress,clock,openedBy,enteringGraph;
  const format=s=>'0:'+String(Math.floor(s)).padStart(2,'0');
  function playbackState(){
    playButton.textContent=video.paused?'Play':'Pause';
    playButton.setAttribute('aria-label',video.paused?'Play opening film':'Pause opening film');
  }
  function updateTime(){
    const duration=video.duration;
    if(!Number.isFinite(duration) || duration<=0)return;
    progress.max=duration;progress.value=video.currentTime;
    clock.textContent=format(video.currentTime)+' / '+format(duration);
  }
  function play(){
    const promise=video.play();
    if(promise)promise.catch(()=>{if(dialog.open)playbackState()});
  }
  function build(){
    dialog=document.createElement('dialog');
    dialog.className='opening-film';
    dialog.setAttribute('aria-labelledby','film-title');
    dialog.innerHTML='<div class="film-inner"><div class="film-top"><img src="brand/el-agente.png" alt="El Agente"><h2 id="film-title">Molecular qubit atlas</h2></div><video muted playsinline preload="metadata" poster="movies/atlas-opening.jpg?v=qubit-neighbours" aria-label="How AI agents searched for a longer-lived molecular qubit" aria-describedby="film-description"></video><p id="film-description" class="film-description">A supervised team used each checked calculation to choose the next molecular design. After comparing chlorine and bromine, the agents predicted that adding iodine to a neighbouring ion would shorten the qubit’s spin lifetime when a broader range of crystal vibrations could contribute. The final plot compares the calculated spin lifetimes of the parent crystal and four halogen substitutions at eight vibrational linewidths from 2 to 30 inverse centimetres. Iodine and fluorine exceed the parent at narrow linewidths. Chlorine gives the longest lifetime at the broader settings. The dashed parent line marks a ratio of one, and a dotted guide marks a lifetime 20 percent longer than the parent.</p><div class="film-transport"><button type="button" data-play>Play</button><progress aria-label="Film progress" max="42" value="0"></progress><span class="film-clock">0:00</span><button type="button" class="film-full" aria-label="Watch film in full screen" title="Full screen"><svg aria-hidden="true" width="20" height="20" viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="2"><path d="M3 9V3h6 M15 3h6v6 M21 15v6h-6 M9 21H3v-6"/></svg></button><button type="button" class="film-enter">Enter report <span aria-hidden="true">→</span></button></div><a class="film-graph" href="#overview?chapter=lifetime&amp;s=R5_pI&amp;sigma=3">Explore the lifetime graph from Figure 5a <span aria-hidden="true">→</span></a></div>';
    document.body.append(dialog);
    video=dialog.querySelector('video');video.muted=true;video.defaultMuted=true;
    playButton=dialog.querySelector('[data-play]');progress=dialog.querySelector('progress');clock=dialog.querySelector('.film-clock');
    video.addEventListener('loadedmetadata',updateTime);video.addEventListener('timeupdate',updateTime);
    video.addEventListener('play',playbackState);video.addEventListener('pause',playbackState);
    video.addEventListener('ended',()=>{if(dialog.open)dialog.close()});
    video.addEventListener('error',()=>{if(dialog.open)dialog.close()});
    playButton.onclick=()=>{if(video.paused)play();else video.pause()};
    const full=dialog.querySelector('.film-full');
    const stage=dialog.querySelector('.film-inner');
    function updateFull(){
      const active=!!document.fullscreenElement || !!video.webkitDisplayingFullscreen;
      full.setAttribute('aria-label',active?'Exit full screen':'Watch film in full screen');
      full.title=active?'Exit full screen':'Full screen';
    }
    if(!stage.requestFullscreen && !video.webkitEnterFullscreen)full.hidden=true;
    full.onclick=async()=>{
      try{
        if(document.fullscreenElement)await document.exitFullscreen();
        else if(stage.requestFullscreen)await stage.requestFullscreen();
        else video.webkitEnterFullscreen();
      }catch{window.open(filmUrl,'_blank','noopener')}
    };
    document.addEventListener('fullscreenchange',updateFull);
    video.addEventListener('webkitbeginfullscreen',updateFull);
    video.addEventListener('webkitendfullscreen',updateFull);
    dialog.querySelector('.film-enter').onclick=()=>dialog.close();
    dialog.querySelector('.film-graph').addEventListener('click',event=>{
      if(event.button!==0 || event.metaKey || event.ctrlKey || event.shiftKey || event.altKey)return;
      enteringGraph=true;
      dialog.close();
    });
    dialog.addEventListener('close',()=>{
      video.pause();
      if(document.fullscreenElement===stage)document.exitFullscreen().catch(()=>{});
      if(video.webkitDisplayingFullscreen && video.webkitExitFullscreen)video.webkitExitFullscreen();
      document.documentElement.classList.remove('showing-film');
      document.dispatchEvent(new Event('atlas-film-change'));
      if(enteringGraph){
        const heading=document.querySelector('#lifetime h2');
        heading?.focus({preventScroll:true});
        document.getElementById('lifetime')?.scrollIntoView({block:'start'});
      }else if(openedBy?.isConnected)openedBy.focus({preventScroll:true});
      else document.getElementById('content')?.focus({preventScroll:true});
    });
    document.addEventListener('visibilitychange',()=>{if(document.hidden && dialog.open)video.pause()});
    window.addEventListener('hashchange',()=>{if(dialog.open)dialog.close()});
    window.addEventListener('pagehide',()=>{if(dialog.open)dialog.close()});
  }
  function openFilm(trigger){
    if(!dialog)build();
    if(dialog.open)return;
    openedBy=trigger;enteringGraph=false;
    if(!video.getAttribute('src'))video.src=filmUrl;
    else video.currentTime=0;
    try{sessionStorage.setItem(storageKey,'seen')}catch{}
    dialog.showModal();
    document.documentElement.classList.add('showing-film');
    dialog.querySelector('.film-enter').focus({preventScroll:true});
    document.dispatchEvent(new Event('atlas-film-change'));
    updateTime();play();
  }
  document.addEventListener('click',e=>{
    const a=e.target.closest?.('a[data-play-opening]');
    if(!a || e.defaultPrevented || e.button!==0 || e.metaKey || e.ctrlKey || e.shiftKey || e.altKey)return;
    e.preventDefault();openFilm(a);
  });
  if(document.body.dataset.entry!=='overview' || (location.hash && location.hash!=='#overview') || location.search)return;
  if(matchMedia('(prefers-reduced-motion: reduce)').matches || navigator.connection?.saveData)return;
  if(performance.getEntriesByType('navigation')[0]?.type==='back_forward')return;
  try{if(sessionStorage.getItem(storageKey))return}catch{}
  openFilm(null);
})();
