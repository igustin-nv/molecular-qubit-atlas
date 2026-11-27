'use strict';
function motionControls(frames) {
  return '<button id="play">Play motion</button><label class="note">Frame <input style="vertical-align:middle;width:82px;padding:0" id="frame" type="range" min="0" max="'+(frames-1)+'" value="0"></label>';
}
function installMotion(stage, count, serial, display, playRequested=false) {
  const play = $('play'), scrub = $('frame');
  const label = document.createElement('output');
  label.setAttribute('for', 'frame');
  scrub.after(label);
  const preference = matchMedia('(prefers-reduced-motion: reduce)');
  let playing = playRequested || !preference.matches, visible = false, timer = 0, current = 0;
  let update = 0;
  const defaultDisplay = async (n,id) => {
    await gl.setFrame(n);
    if (serial===glSerial && id===update) gl.render();
  };
  const show = n => {
    current = n;
    scrub.value = n;
    label.textContent = (n + 1) + ' / ' + count;
    const pending = ++update;
    return Promise.resolve((display || defaultDisplay)(n,pending));
  };
  function schedule() {
    clearTimeout(timer);
    if (!playing || !visible || document.hidden || document.documentElement.classList.contains('showing-film') || serial !== glSerial) return;
    timer = setTimeout(() => show((current + 1) % count).then(schedule), 85);
  }
  function setPlaying(value) {
    playing = value;
    play.textContent = value ? 'Pause motion' : 'Play motion';
    play.setAttribute('aria-pressed', String(value));
    schedule();
  }
  play.onclick = () => setPlaying(!playing);
  scrub.oninput = () => { setPlaying(false); show(+scrub.value); };
  const watch = new IntersectionObserver(([entry]) => { visible = entry.isIntersecting; schedule(); });
  const preferenceChanged = () => { if (preference.matches) setPlaying(false); };
  watch.observe(stage);
  document.addEventListener('visibilitychange', schedule);
  document.addEventListener('atlas-film-change',schedule);
  preference.addEventListener('change', preferenceChanged);
  clearMotion = () => {
    playing = false;
    clearTimeout(timer);
    watch.disconnect();
    document.removeEventListener('visibilitychange', schedule);
    document.removeEventListener('atlas-film-change',schedule);
    preference.removeEventListener('change', preferenceChanged);
  };
  show(0);
  setPlaying(playing);
}

// Play the same source frames on a two-dimensional canvas if WebGL is unavailable.
async function showMovieFallback(stage, v, serial, film, playRequested) {
  const frames=[];
  if(v.plate) {
    frames.push(v.plate.atoms.map(([elem,x,y,z])=>({elem,x,y,z})));
  } else {
    const lines=v.raw.trim().split(/\r?\n/);
    for(let at=0;at<lines.length;){
      if(!lines[at].trim()){at++;continue}
      const n=Number(lines[at]);if(!Number.isInteger(n)||n<1)throw Error('Invalid coordinates');
      const frame=lines.slice(at+2,at+2+n).map(line=>{
        const [elem,x,y,z]=line.trim().split(/\s+/);
        return {elem,x:+x,y:+y,z:+z};
      });
      if(frame.length!==n)throw Error('Incomplete coordinates');
      frames.push(frame);at+=n+2;
    }
  }
  const canvas=document.createElement('canvas');
  canvas.className='motion-canvas';
  canvas.setAttribute('aria-label',frames.length>1?'Animated molecular displacement':'Molecular coordinates; drag to rotate or use the arrow keys');
  const ctx=canvas.getContext('2d');
  let last=0,showH=false;
  let paint;
  if(film) {
    const sheet=new Image();sheet.src='movies/'+film+'.webp';await sheet.decode();
    if(serial!==glSerial)return;
    const w=sheet.naturalWidth/5,ht=sheet.naturalHeight/4;
    canvas.width=w;canvas.height=ht;
    paint=i=>ctx.drawImage(sheet,(i%5)*w,Math.floor(i/5)*ht,w,ht,0,0,w,ht);
  } else {
    const atoms=frames[0];
    let edges=v.plate?.bonds;
    if(!edges){
      useFrameTopology({frames:[atoms],selectedAtoms:()=>atoms});
      edges=atoms.flatMap((a,i)=>a.bonds.filter(j=>j>i).map(j=>[i,j]));
    }
    const corners=(v.plate?.corners || (v.raw && frameCorners(v.raw)) || []).map(([x,y,z])=>({x,y,z}));
    const farAtoms=new Set(v.plate?.backgroundAtoms||[]);
    const fixedCamera=Boolean(v.plate || v.aligned);
    const orient=a=>fixedCamera?a:{x:.91*a.x-.415*a.y,y:.36*a.x+.79*a.y-.50*a.z,z:.21*a.x+.46*a.y+.86*a.z};
    let yaw=0,pitch=0;
    const project=a=>{
      const p=orient(a),c=Math.cos(yaw),s=Math.sin(yaw),cy=Math.cos(pitch),sy=Math.sin(pitch);
      const x=c*p.x+s*p.z,z=-s*p.x+c*p.z;
      return {x,y:cy*p.y-sy*z,z:sy*p.y+cy*z};
    };
    const w=800,ht=400;canvas.width=w;canvas.height=ht;
    paint=i=>{
      last=i;
      const visible=atoms.map((a,i)=>i).filter(i=>showH||atoms[i].elem!=='H');
      const reference=visible.map(i=>project(atoms[i])).concat(corners.map(project));
      const lo=['x','y'].map(k=>Math.min(...reference.map(p=>p[k]))-.65);
      const hi=['x','y'].map(k=>Math.max(...reference.map(p=>p[k]))+.65);
      const scale=.94*Math.min(w/(hi[0]-lo[0]),ht/(hi[1]-lo[1]));
      const cx=(lo[0]+hi[0])/2,cy=(lo[1]+hi[1])/2;
      const screen=a=>{const p=project(a);return {x:w/2+(p.x-cx)*scale,y:ht/2-(p.y-cy)*scale,z:p.z}};
      const pts=frames[i].map(screen),bounds=corners.map(screen);
      const shapes=edges.filter(([a,b])=>showH||(atoms[a].elem!=='H'&&atoms[b].elem!=='H')).map(([a,b])=>({a,b,z:(pts[a].z+pts[b].z)/2}));
      for(const a of visible)shapes.push({a,z:pts[a].z});
      shapes.sort((a,b)=>a.z-b.z);
      ctx.globalAlpha=1;ctx.fillStyle='white';ctx.fillRect(0,0,w,ht);
      ctx.lineWidth=1;ctx.lineCap='round';ctx.strokeStyle='#8b9caa';
      for(let a=0;a<bounds.length;a++)for(let b=a+1;b<bounds.length;b++)if([1,2,4].includes(a^b)){
        ctx.beginPath();ctx.moveTo(bounds[a].x,bounds[a].y);ctx.lineTo(bounds[b].x,bounds[b].y);ctx.stroke();
      }
      for(const {a,b} of shapes){
        const p=pts[a];ctx.globalAlpha=farAtoms.has(a) && (b===undefined || farAtoms.has(b)) ? .35 : 1;
        if(b!==undefined){
          const q=pts[b];ctx.beginPath();ctx.lineWidth=.19*scale;ctx.strokeStyle='#899292';ctx.lineCap='round';
          ctx.moveTo(p.x,p.y);ctx.lineTo(q.x,q.y);ctx.stroke();
        }else{
          const r=(RADII[atoms[a].elem]||.4)*.86*scale,color=PALETTE[atoms[a].elem]||'#65758a';
          const rgb=[1,3,5].map(j=>parseInt(color.slice(j,j+2),16));
          const pigment=(factor,lift)=>'rgb('+rgb.map(n=>Math.min(255,Math.round(n*factor+lift))).join(',')+')';
          const g=ctx.createRadialGradient(p.x-r*.28,p.y-r*.36,0,p.x,p.y,r);
          g.addColorStop(0,pigment(1,26));g.addColorStop(.34,color);g.addColorStop(1,pigment(.66,0));
          ctx.fillStyle=g;ctx.beginPath();ctx.arc(p.x,p.y,r,0,2*Math.PI);ctx.fill();
        }
      }
    };
    canvas.tabIndex=0;canvas.style.touchAction='none';canvas.style.cursor='grab';
    let dragging=null;
    canvas.onpointerdown=e=>{
      dragging={x:e.clientX,y:e.clientY,id:e.pointerId};
      canvas.setPointerCapture?.(e.pointerId);canvas.style.cursor='grabbing';
    };
    canvas.onpointermove=e=>{
      if(!dragging||dragging.id!==e.pointerId)return;
      yaw+=(e.clientX-dragging.x)*.012;pitch+=(e.clientY-dragging.y)*.012;
      dragging.x=e.clientX;dragging.y=e.clientY;paint(last);
    };
    canvas.onpointerup=canvas.onpointercancel=()=>{dragging=null;canvas.style.cursor='grab'};
    canvas.onkeydown=e=>{
      if(!['ArrowLeft','ArrowRight','ArrowUp','ArrowDown','Home'].includes(e.key))return;
      e.preventDefault();
      if(e.key==='Home'){yaw=0;pitch=0}
      else if(e.key==='ArrowLeft'||e.key==='ArrowRight')yaw+=e.key==='ArrowLeft'?-.16:.16;
      else pitch+=e.key==='ArrowUp'?-.16:.16;
      paint(last);
    };
  }
  if(serial!==glSerial)return;
  stage.replaceChildren(canvas);
  const animated=frames.length>1;
  $('viewtools').innerHTML=(animated?motionControls(frames.length):'')+
    (film?'':'<button id="reset">Reset view</button>')+
    (!film&&frames[0].some(a=>a.elem==='H')?'<label class="note"><input type="checkbox" id="hydrogen"> Show H</label>':'');
  const setKey=()=>$('atomkey').innerHTML=legend([...new Set(frames[0].map(a=>a.elem).filter(el=>showH||el!=='H'))]);
  if(!film)$('reset').onclick=()=>canvas.dispatchEvent(new KeyboardEvent('keydown',{key:'Home'}));
  if($('hydrogen'))$('hydrogen').onchange=e=>{showH=e.target.checked;setKey();paint(last)};
  setKey();
  $('viewstatus').textContent=frames[0].length+' atoms'+(animated?' · '+frames.length+' frames':'')+(film?' · fixed view':' · Drag to rotate');
  if(animated)installMotion(stage,frames.length,serial,paint,playRequested);else paint(0);
}
