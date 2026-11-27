'use strict';
(() => {
  if (!window.HTMLDialogElement || !HTMLDialogElement.prototype.showModal) return;
  let dialog, viewport, image, label, percent, smaller, larger, fit;
  let sourceLink, scale=1, baseline=1, observer;
  function updateSize(factor, atX, atY) {
    if (!image.naturalWidth || !dialog.open) return;
    const box=viewport.getBoundingClientRect();
    const prev=image.getBoundingClientRect();
    const mx=atX ?? box.left+box.width/2, my=atY ?? box.top+box.height/2;
    const rx=prev.width ? (mx-prev.left)/prev.width : .5;
    const ry=prev.height ? (my-prev.top)/prev.height : .5;
    baseline=Math.min(1,(viewport.clientWidth-4)/image.naturalWidth,(viewport.clientHeight-4)/image.naturalHeight);
    scale=Math.max(1,Math.min(factor,1/baseline));
    image.style.width=Math.max(1,Math.round(image.naturalWidth*baseline*scale))+'px';
    const next=image.getBoundingClientRect();
    viewport.scrollLeft+=next.left+rx*next.width-mx;
    viewport.scrollTop+=next.top+ry*next.height-my;
    percent.textContent=Math.round(scale*100)+'%';
    smaller.disabled=fit.disabled=scale<=1.001;
    larger.disabled=scale*baseline>=.999;
    image.style.cursor=larger.disabled?'zoom-out':'zoom-in';
  }
  function createViewer() {
    dialog=document.createElement('dialog');
    dialog.className='figure-lens';
    dialog.setAttribute('aria-labelledby','figure-lens-label');
    dialog.innerHTML='<div class="lens-bar"><strong id="figure-lens-label"></strong><div class="lens-zoom" role="group" aria-label="Magnification"><button type="button" data-smaller aria-label="Zoom out">−</button><output aria-label="Magnification relative to fit"></output><button type="button" data-larger aria-label="Zoom in">+</button><button type="button" data-fit>Fit</button></div><button type="button" class="lens-close">Close</button></div><div class="lens-scroll" tabindex="0" aria-label="Scrollable enlarged figure"><div class="lens-plane"><img alt=""></div></div>';
    document.body.append(dialog);
    viewport=dialog.querySelector('.lens-scroll');
    image=dialog.querySelector('img');
    label=dialog.querySelector('strong');
    percent=dialog.querySelector('output');
    smaller=dialog.querySelector('[data-smaller]');larger=dialog.querySelector('[data-larger]');fit=dialog.querySelector('[data-fit]');
    fit.onclick=()=>updateSize(1);
    larger.onclick=()=>updateSize(scale*1.6);
    smaller.onclick=()=>updateSize(scale/1.6);
    image.onclick=e=>updateSize(larger.disabled?1:scale*1.8,e.clientX,e.clientY);
    dialog.querySelector('.lens-close').onclick=()=>dialog.close();
    dialog.onkeydown=e=>{
      if(e.ctrlKey || e.metaKey || e.altKey)return;
      if(e.key==='+' || e.key==='='){e.preventDefault();larger.click()}
      if(e.key==='-'){e.preventDefault();smaller.click()}
      if(e.key==='0'){e.preventDefault();fit.click()}
    };
    dialog.onclick=e=>{if(e.target===dialog)dialog.close()};
    image.onload=()=>updateSize(1);
    image.onerror=()=>{const url=sourceLink?.href;dialog.close();if(url)location.assign(url)};
    if(window.ResizeObserver)observer=new ResizeObserver(()=>updateSize(scale));
    dialog.addEventListener('close',()=>{
      observer?.disconnect();
      document.documentElement.classList.remove('showing-figure');
      if(sourceLink?.isConnected)sourceLink.focus({preventScroll:true});
    });
    window.addEventListener('hashchange',()=>{if(dialog.open)dialog.close()});
  }
  document.addEventListener('click',e=>{
    const anchor=e.target.closest?.('a[data-figure-view]');
    if(!anchor || e.defaultPrevented || e.button!==0 || e.metaKey || e.ctrlKey || e.shiftKey || e.altKey)return;
    const thumb=anchor.querySelector('img');
    if(!thumb)return;
    e.preventDefault();
    if(!dialog)createViewer();
    sourceLink=anchor;
    label.textContent=anchor.dataset.figureView;
    image.alt=thumb.alt;
    scale=1;image.style.width='1px';percent.textContent='100%';
    image.src=thumb.currentSrc||thumb.src;
    dialog.showModal();
    document.documentElement.classList.add('showing-figure');
    observer?.observe(viewport);
    updateSize(1);
    dialog.querySelector('.lens-close').focus({preventScroll:true});
  });
})();
