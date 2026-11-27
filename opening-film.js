'use strict';
(() => {
  if(!window.HTMLDialogElement || !HTMLDialogElement.prototype.showModal)return;
  const storageKey='molecular-qubit-atlas:opening:v1';
  const filmUrl='movies/atlas-opening.mp4';
  let dialog,video,playButton,progress,clock,openedBy;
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
    dialog.innerHTML='<div class="film-inner"><div class="film-top"><img src="brand/el-agente.png" alt="El Agente"><h2 id="film-title">Molecular qubit atlas</h2></div><video muted playsinline preload="metadata" poster="movies/atlas-opening.jpg" aria-label="Opening film" aria-describedby="film-description"></video><p id="film-description" class="film-description">The parent vanadyl ion vibrates. Replacing hydrogen on a neighbouring ion with iodine changes the predicted spin lifetime. Compared with the parent, it is 53% longer at a pair linewidth of 3 inverse centimetres and 20% shorter at 20 inverse centimetres.</p><div class="film-transport"><button type="button" data-play>Play</button><progress aria-label="Film progress" max="12" value="0"></progress><span class="film-clock">0:00</span><button type="button" class="film-enter">Enter report <span aria-hidden="true">→</span></button></div></div>';
    document.body.append(dialog);
    video=dialog.querySelector('video');video.muted=true;video.defaultMuted=true;
    playButton=dialog.querySelector('[data-play]');progress=dialog.querySelector('progress');clock=dialog.querySelector('.film-clock');
    video.addEventListener('loadedmetadata',updateTime);video.addEventListener('timeupdate',updateTime);
    video.addEventListener('play',playbackState);video.addEventListener('pause',playbackState);
    video.addEventListener('ended',()=>{if(dialog.open)dialog.close()});
    video.addEventListener('error',()=>{if(dialog.open)dialog.close()});
    playButton.onclick=()=>{if(video.paused)play();else video.pause()};
    dialog.querySelector('.film-enter').onclick=()=>dialog.close();
    dialog.addEventListener('close',()=>{
      video.pause();
      document.documentElement.classList.remove('showing-film');
      document.dispatchEvent(new Event('atlas-film-change'));
      if(openedBy?.isConnected)openedBy.focus({preventScroll:true});
      else document.getElementById('content')?.focus({preventScroll:true});
    });
    document.addEventListener('visibilitychange',()=>{if(document.hidden && dialog.open)video.pause()});
    window.addEventListener('hashchange',()=>{if(dialog.open)dialog.close()});
    window.addEventListener('pagehide',()=>{if(dialog.open)dialog.close()});
  }
  function openFilm(trigger){
    if(!dialog)build();
    if(dialog.open)return;
    openedBy=trigger;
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
