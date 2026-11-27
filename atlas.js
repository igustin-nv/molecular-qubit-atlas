'use strict';
const A=ATLAS, $=id=>document.getElementById(id), byId=Object.fromEntries(A.items.map(x=>[x.id,x])), byName=Object.fromEntries(A.items.map(x=>[x.n,x]));
const modelIds=A.models.map(x=>x.salt_id), priority=['SEED','R3_F','R4_pCl','R4_pBr','R5_pI'];
const names=Object.fromEntries(modelIds.map((s,i)=>[s,['Parent salt','dmid · model 1','dmid · model 2','C₃S₅ · model 1','C₃S₅ · model 2','C₅H₆S₄','MoO host','NEt₄','AsPh₄','para-F','para-CN','meta-F','para-Cl','para-Br','para-I','meta-Br','para-ethynyl'][i]]));
const SALT_COLORS={SEED:'#65758a',R3_F:'#b85f87',R4_pCl:'#397fa5',R4_pBr:'#b08b20',R5_pI:'#9870bc'};
const seriesColor=id=>SALT_COLORS[id]||'#397fa5';
const sections=[['overview','Read the study','⌂'],['structures','Molecules & crystals','◈'],['orbitals','Orbitals & spin','◒'],['modes','Vibrations','∿'],['pairs','Mode pairs','⋈'],['lifetimes','Spin lifetimes','τ'],['packing','Crystal packing','▧'],['figures','Paper figures','▦'],['campaign','Campaign','⌁'],['files','File library','≡']];
const h=s=>String(s??'').replace(/[&<>"']/g,c=>({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));
const chem=s=>h(s).replace(/\b(ortho|meta|para)(?=[-– ])/gi,'<i>$1</i>');
const number=(v,d=2)=>v===''||v==null?'—':Number(v).toLocaleString('en-US',{maximumFractionDigits:d});
const size=b=>b>=1e6?(b/1e6).toFixed(1)+' MB':b>=1000?Math.round(b/1000)+' kB':b+' B';
const u=(page,params={})=>'#'+page+(Object.keys(params).length?'?'+new URLSearchParams(Object.entries(params).filter(([,v])=>v!=null&&v!=='')):'');
const alink=(url,label,cl='')=>'<a class="'+cl+'" href="'+h(url)+'">'+label+'</a>';
const fileLink=(id,label)=>alink(u('file',{id}),h(label||byId[id]?.n),'');
const download=(file,label='Download source')=>'<a class="btn" download="'+h(file.file)+'" href="raw/'+encodeURIComponent(file.file)+'">'+h(label)+'</a>';
const title=(sup,head,desc)=>'<p class="eyebrow">'+h(sup)+'</p><h1>'+head+'</h1><p class="intro">'+desc+'</p>';
const facts=items=>'<dl>'+items.map(([k,v])=>'<div class="fact"><dt>'+h(k)+'</dt><dd>'+v+'</dd></div>').join('')+'</dl>';
const linkto=(page,params,label)=>alink(u(page,params),label,'pathlink');
const opts=(vals,sel)=>vals.map(v=>{const [k,t]=Array.isArray(v)?v:[v,v];return '<option value="'+h(k)+'" '+(String(k)===String(sel)?'selected':'')+'>'+h(t)+'</option>'}).join('');
function field(id,label,values,selected){return '<label class="filter">'+h(label)+'<select id="'+id+'">'+opts(values,selected)+'</select></label>'}
const saltField=(s,ids=modelIds)=>field('salt','Crystal model',ids.map(x=>[x,names[x]||x]),s);
const searchField=(label,placeholder='',value=val('q',''))=>'<label class="filter">'+h(label)+'<input type="search" id="search" placeholder="'+h(placeholder)+'" value="'+h(value)+'"></label>';
const seg=(page,key,vals,selected,base)=>'<div class="seg">'+vals.map(([v,t])=>alink(u(page,{...base,[key]:v}),h(t),selected===v?'on':'')).join('')+'</div>';
const tbl=(heads,body)=>'<div class="scroll"><table><thead><tr>'+heads.map(x=>'<th>'+h(x)+'</th>').join('')+'</tr></thead><tbody>'+body.map(row=>'<tr>'+row.map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('')+'</tbody></table></div>';
const legend=els=>'<div class="legend"><b>Atoms</b>'+Object.keys(PALETTE).filter(e=>els.includes(e)).sort().map(e=>'<span><i class="dot" style="background:'+PALETTE[e]+'"></i>'+e+'</span>').join('')+'</div>';
const body=s=>{$('content').innerHTML=s};
let page,params,epoch=0;
const val=(key,fallback)=>params.get(key)||fallback;
function listState(){
  return {q:params.get('q')||undefined,p:params.get('p')||undefined};
}
function saveListState(changes){
  for(const [key,value] of Object.entries(changes)){
    if(value)params.set(key,value);else params.delete(key);
  }
  const next=u(page,Object.fromEntries(params));
  if(next!==location.hash){
    try{history.replaceState(history.state,'',next)}catch(error){/* The active selection still works in a restricted local viewer. */}
  }
}
function bindFields(map,base={}){
  for(const [id,key] of Object.entries(map)){
    const select=$(id);if(!select)continue;
    select.onchange=()=>{location.hash=u(page,{...base,q:params.get('q'),analysis:params.get('analysis'),[key]:select.value})};
  }
}
const allSalts=[...new Set([...modelIds,...A.funnels.map(f=>f.salt_id)])];
const fileBy=(s,pattern)=>A.items.find(f=>f.s===s&&pattern.test(f.n));
const payloads=new Map(),pending=new Map();
window.atlasPayload=(key,v)=>{pending.get(key)?.ok(v)};
window.atlasCompressed=(key,blob)=>{
 const request=pending.get(key);
 if(!request)return;
 try{request.ok(unpackAtlasText(blob))}catch(error){request.fail(error)}
};
function chunk(key,folder='chunks'){
 if(payloads.has(key))return Promise.resolve(payloads.get(key));if(pending.has(key))return pending.get(key).promise;
 let resolve,reject;const promise=new Promise((r,j)=>{resolve=r;reject=j});const tag=document.createElement('script');
 const done=()=>{tag.remove();pending.delete(key)};
 pending.set(key,{promise,ok(v){payloads.set(key,v);if(payloads.size>20)payloads.delete(payloads.keys().next().value);done();resolve(v)},fail(e){done();reject(e)}});
 tag.onerror=()=>pending.get(key)?.fail(new Error('Unable to open '+key));tag.src=folder+'/'+encodeURIComponent(key)+'.js';document.head.appendChild(tag);return promise;
}
const data=async k=>JSON.parse(await chunk(k));
async function records(k){const t=await data(k);return t.rows.map(row=>Object.fromEntries(t.cols.map((c,i)=>[c,row[i]])))}
function paginate(container,rows,headers,render,{pageSize=20,query=null,match=null,filter=null}={}){
 const remember=Boolean(query);
 let p=remember?Math.max(0,Math.floor(Number(val('p',1))||1)-1):0;
 const target=$(container);
 function paint(){let q=(query?.value||'').toLowerCase().trim();const found=rows.filter(r=>(!filter||filter(r))&&(!q||(match?match(r):Object.values(r).join(' ')).toLowerCase().includes(q)));const pages=Math.max(1,Math.ceil(found.length/pageSize));p=Math.min(p,pages-1);
 target.innerHTML='<div class="tabletop"><strong>'+number(found.length,0)+' '+(found.length===1?'record':'records')+'</strong><span class="note">'+(found.length?'Showing '+number(p*pageSize+1,0)+'–'+number(Math.min((p+1)*pageSize,found.length),0):'Try a different filter')+'</span></div>'+tbl(headers,found.slice(p*pageSize,(p+1)*pageSize).map(render))+(pages>1?'<div class="pager"><button data-step="-1" '+(!p?'disabled':'')+'>← Previous</button><span class="note">Page '+(p+1)+' of '+pages+'</span><button data-step="1" '+(p+1===pages?'disabled':'')+'>Next →</button></div>':'');
 target.querySelectorAll('[data-step]').forEach(b=>b.onclick=()=>{p+=Number(b.dataset.step);if(remember)saveListState({p:p?p+1:undefined});paint()});}
 function reset(){p=0;if(remember)saveListState({p:undefined,q:query.value});paint()}if(query)query.oninput=reset;paint();return reset;
}
let gl=null, glNode=null, activeModel=null,glSerial=0,resizeObs=null,homeView=null;
let clearMotion=()=>{};
let graphicsAvailable;
function canRender3D(){
  if(graphicsAvailable===undefined){
    const probe=document.createElement('canvas');
    const context=probe.getContext('webgl2')||probe.getContext('webgl')||probe.getContext('experimental-webgl');
    graphicsAvailable=!!context;
    context?.getExtension('WEBGL_lose_context')?.loseContext();
  }
  return graphicsAvailable;
}
function release(){
  glSerial++;
  try {
    clearMotion();resizeObs?.disconnect();
    if(gl){gl.stopAnimate();gl.removeAllModels();gl.removeAllShapes();gl.removeAllSurfaces();gl.removeAllLabels()}
  }catch(error){
    // Safari may have reclaimed this graphics context while the tab was in the background.
    gl=null;activeModel=null;
  }finally{
    clearMotion=()=>{};resizeObs?.disconnect();glNode?.remove();
  }
}
function tidyXYZ(raw){return raw.replace(/^\s*([A-Z][a-z]?)\s+([-\d.eE+]+)\s+([-\d.eE+]+)\s+([-\d.eE+]+).*$/gm,'$1 $2 $3 $4')}
function addCorners(corners){if(!corners)return;for(let i=0;i<8;i++)for(let j=i+1;j<8;j++)if([1,2,4].includes(i^j)){const v=a=>({x:a[0],y:a[1],z:a[2]});gl.addLine({start:v(corners[i]),end:v(corners[j]),color:'#879a9e',linewidth:1.5})}}
function frameCorners(raw){const m=/Lattice="([^"]+)"/.exec(raw.slice(0,800));if(!m)return;const v=m[1].trim().split(/\s+/).map(Number);return Array.from({length:8},(_,i)=>[0,1,2].map(k=>((i>>2)&1)*v[k]+((i>>1)&1)*v[3+k]+(i&1)*v[6+k]))}
function paintModel(model, showH, scale, visible, opacity=1) {
  const elements=[...new Set(model.selectedAtoms({}).map(atom=>atom.elem))];
  for (const el of elements) {
    const color=PALETTE[el] || '#65758a';
    const rgb=[1,3,5].map(i=>parseInt(color.slice(i,i+2),16));
    const neutral=[.54,.58,.59];
    const bond='#'+rgb.map((value,i)=>Math.round(.46*value+.54*255*neutral[i]).toString(16).padStart(2,'0')).join('');
    const display=visible && (el!=='H' || showH);
    model.setStyle({elem:el},display ? {
      sphere:{radius:(RADII[el] || .4)*scale,color,opacity},
      stick:{radius:.112*scale,color:bond,singleBonds:true,opacity}
    } : {});
  }

}

// Fit the visible coordinates to the actual canvas aspect ratio in orthographic projection.
function fitPaperView(points, stage, margin, molecule=false) {
  const low=[Infinity,Infinity,Infinity], high=[-Infinity,-Infinity,-Infinity];
  for(const pos of points) for(let d=0;d<3;d++){
    low[d]=Math.min(low[d],pos[d]);high[d]=Math.max(high[d],pos[d]);
  }
  const center=low.map((v,i)=>(v+high[i])/2);
  const aspect=stage.clientWidth/Math.max(1,stage.clientHeight);
  const radius=Math.max((high[0]-low[0])/aspect,high[1]-low[1],.1)*margin/2;
  const guide=gl.addModel();
  guide.addAtoms([-1,1].map(sign=>({elem:'X',x:center[0],y:center[1]+sign*radius,z:center[2],bonds:[],bondOrder:[]})));
  guide.setStyle({},{});
  gl.setView([0,0,0,0,0,0,0,1]);
  gl.zoomTo({model:guide});
  gl.removeModel(guide);
  gl.setSlab(-100,100);
  gl.render();
  const corners=gl.modelToScreen([low,high].map(([x,y,z])=>({x,y,z})));
  const width=Math.abs(corners[1].x-corners[0].x), height=Math.abs(corners[1].y-corners[0].y);
  const padX=molecule ? .90 : 1/margin, padY=molecule ? .84 : 1/margin;
  if(width>0 && height>0)gl.zoom(Math.min(padX*stage.clientWidth/width,padY*stage.clientHeight/height));

}

function useFrameTopology(model) {
  // The first frame defines covalent neighbours throughout a displacement movie.
  const first=model.selectedAtoms({});
  const cov={C:.76,S:1.05,V:1.53,O:.66,P:1.07,N:.71,F:.57,Cl:1.02,Br:1.20,I:1.39,Mo:1.54,As:1.19,H:.31};
  const box=3.7, cells=new Map(), bonds=first.map(()=>[]);
  first.forEach((a,i)=>{
    const cell=[a.x,a.y,a.z].map(v=>Math.floor(v/box));
    for(let x=-1;x<=1;x++)for(let y=-1;y<=1;y++)for(let z=-1;z<=1;z++){
      const nearby=cells.get([cell[0]+x,cell[1]+y,cell[2]+z].join(','))||[];
      for(const j of nearby){
        const b=first[j],distance=(a.x-b.x)**2+(a.y-b.y)**2+(a.z-b.z)**2;
        if(distance>.45**2 && distance<(1.17*(cov[a.elem]+cov[b.elem]))**2){
          bonds[i].push(j);bonds[j].push(i);
        }
      }
    }
    const key=cell.join(',');if(!cells.has(key))cells.set(key,[]);cells.get(key).push(i);
  });
  const orders=bonds.map(edges=>edges.map(()=>1));
  const frames=model.frames.length?model.frames:[first];
  for(const frame of frames)frame.forEach((atom,i)=>{atom.bonds=bonds[i];atom.bondOrder=orders[i]});
}
function visual(head,sub,opts={}){
 return '<div class="plate"><div class="platehead"><strong>'+head+'</strong><span class="minor">'+h(sub)+'</span></div><div class="stage" id="stage"><p class="note">Loading coordinates…</p></div><div class="visual-controls controls" id="viewtools"></div><div class="platefoot"><div id="atomkey"></div><span class="note" id="viewstatus"></span></div></div>';
}
async function view3d(get,options={}){
 clearMotion();const run=++glSerial;const stage=$('stage');if(!stage)return;let v;
 try{
 v=await get();if(run!==glSerial||!stage.isConnected)return;
 stage.innerHTML='';
 if(!canRender3D())throw Error('WebGL is unavailable');
 if(!gl){
   glNode=document.createElement('div');glNode.className='gl';stage.appendChild(glNode);
   const lib=window.$3Dmol||window['3Dmol'];installPaperLighting(lib);
   // A single viewport uses the native canvas. WebKit can return null when 3Dmol transfers an offscreen frame.
   gl=lib.createViewer(glNode,{rows:1,cols:1,row:0,col:0,backgroundColor:'white',antialias:true,disableFog:true,minimumZoomToDistance:.12});
 }
 else stage.appendChild(glNode);
 gl.setProjection('orthographic');gl.setView([0,0,0,0,0,0,0,1]);
 gl.stopAnimate();gl.removeAllModels();gl.removeAllShapes();gl.removeAllSurfaces();gl.removeAllLabels();
 resizeObs?.disconnect();resizeObs=new ResizeObserver(()=>{if(stage.isConnected){gl.resize();gl.render()}});resizeObs.observe(stage);
 let model;let frames=1;
 if(v.plate){const p=v.plate;model=gl.addModel();const atoms=p.atoms.map(([elem,x,y,z])=>({elem,x,y,z,bonds:[],bondOrder:[]}));if(p.bonds){for(const [a,b] of p.bonds){atoms[a].bonds.push(b);atoms[b].bonds.push(a);atoms[a].bondOrder.push(1);atoms[b].bondOrder.push(1)}model.addAtoms(atoms)}
 else{gl.removeModel(model);model=gl.addModel(atoms.length+'\nAtlas coordinates in paper orientation\n'+atoms.map(a=>[a.elem,a.x,a.y,a.z].join(' ')).join('\n'),'xyz')};addCorners(p.corners)}
 else if(v.frames){model=gl.addModelsAsFrames(tidyXYZ(v.raw),'xyz');frames=model.getNumFrames();addCorners(frameCorners(v.raw))}
 else{const format=v.format==='extxyz'?'xyz':v.format;model=gl.addModel(format==='xyz'?tidyXYZ(v.raw):v.raw,format,{normalizeAssembly:false});if(format==='cif'){gl.addUnitCell(model,{box:{color:'#8398a8'},alabel:'',blabel:'',clabel:''})}else if(v.format==='extxyz')addCorners(frameCorners(v.raw))}
 const originalAtoms=model.selectedAtoms({}).slice();
 const atomN=originalAtoms.length;if(!atomN)throw Error('The coordinate reader returned zero atoms.');
 if (!v.plate && v.format!=='cif') useFrameTopology(model);
 activeModel=model;let showH=false,frameworkVisible=true;
 const scale=v.plate?.corners || v.format==='cif' || v.format==='extxyz' ? .87 : .86;
 const background=v.plate?.backgroundAtoms?.length?gl.createModelFrom({model,index:v.plate.backgroundAtoms},true):null;
 let emphasize=true;
 const elements=[...new Set(originalAtoms.map(atom=>atom.elem))];
 const drawAtoms=()=>{
   paintModel(model,showH,scale,frameworkVisible);
   if(background)paintModel(background,showH,scale,frameworkVisible,emphasize ? .26 : 1);
   if($('atomkey'))$('atomkey').innerHTML=frameworkVisible?legend(elements.filter(el=>el!=='H'||showH)):'';
 };
 drawAtoms();
 if(v.mesh){const vec=([x,y,z])=>({x,y,z});for(const m of v.mesh)gl.addCustom({vertexArr:m.v.map(vec),faceArr:m.f,normalArr:m.n.map(vec),color:m.color,opacity:.91})}
 else if(Array.isArray(v.iso)){for(const [value,color] of v.iso)gl.addVolumetricData(v.raw,'cube',{isoval:value,color,opacity:.9,smoothness:1})}
 gl.resize();
 const allPoints=originalAtoms.filter(a=>a.elem!=='H').flatMap(a=>{
   const r=(RADII[a.elem]||.4)*scale;
   return [[a.x-r,a.y-r,a.z-r],[a.x+r,a.y+r,a.z+r]];
 });
 const moleculeExtent=allPoints.concat(v.plate?.corners || []);
 const surfaceExtent=v.mesh?.flatMap(mesh=>mesh.v);
 if(v.plate || v.aligned)fitPaperView(moleculeExtent,stage,1.22,true);
 else {gl.zoomTo({model});gl.rotate(-25,'z');gl.rotate(27,'x');gl.zoom(1.12)}
 gl.render();homeView=gl.getView().slice();
 const tools=$('viewtools');tools.innerHTML=(frames>1?motionControls(frames):'')+'<button id="reset">Reset view</button>'+(v.iso?'<button id="fullMol">Metal-site close-up</button><label class="note"><input type="checkbox" id="framework" checked> Show atoms</label>':'')+(elements.includes('H')?'<label class="note"><input type="checkbox" id="hydrogen"> Show H</label>':'')+(background?'<label class="note"><input type="checkbox" id="emphasize" checked> Emphasize spin-bearing ions</label>':'')+(options.extra||'');
 const stat=$('viewstatus');stat.textContent=number(atomN,0)+' atoms'+(frames>1?' · '+frames+' frames':'')+' · Drag to rotate';
 if(background)$('emphasize').onchange=e=>{emphasize=e.target.checked;drawAtoms();gl.render()};
 if($('hydrogen'))$('hydrogen').onchange=e=>{showH=e.target.checked;drawAtoms();gl.render()};
 $('reset').onclick=()=>{if(v.iso){frameworkVisible=true;$('framework').checked=true;$('fullMol').textContent='Metal-site close-up';drawAtoms()}gl.setView(homeView);gl.render()};
 if(frames>1) installMotion(stage,frames,run,undefined,options.playRequested);

 if(v.iso){
   const detailPoints=(surfaceExtent||[]).concat(originalAtoms.filter(a=>a.elem==='O'||a.elem==='V').map(a=>[a.x,a.y,a.z]));
   $('fullMol').onclick=e=>{const detail=e.target.textContent==='Metal-site close-up';frameworkVisible=true;$('framework').checked=true;drawAtoms();if(detail && detailPoints.length)fitPaperView(detailPoints,stage,1.65);else gl.setView(homeView);e.target.textContent=detail?'Full anion':'Metal-site close-up';gl.render()};
   $('framework').onchange=e=>{frameworkVisible=e.target.checked;drawAtoms();gl.render()};
 }
 if(options.after)options.after();
 }catch(error){
   if(run!==glSerial)return;
   if(gl && glNode?.parentElement===stage){
     // Discard a partially initialized viewer so subsequent sections can start with a fresh canvas.
     clearMotion();resizeObs?.disconnect();glNode.remove();gl=null;activeModel=null;
   }
   if(v?.frames || (!v?.iso && (v?.plate || ['xyz','extxyz'].includes(v?.format)))){
     try{await showMovieFallback(stage,v,run,options.movieFallback,options.playRequested);return}
     catch(fallbackError){if(run!==glSerial)return}
   }
   if(options.fallback){
     stage.innerHTML='<img src="'+h(options.fallback)+'" alt="Molecular view in the manuscript orientation">';
     if(v?.plate)$('atomkey').innerHTML=legend([...new Set(v.plate.atoms.map(a=>a[0]).filter(el=>el!=='H'))]);
   } else stage.innerHTML='<p class="note">3D view unavailable in this browser.<br>'+h(error.message)+'</p>';
   if($('viewstatus'))$('viewstatus').textContent='Static view';
 }
}
function structures(){
 const s=modelIds.includes(val('s','SEED'))?val('s','SEED'):'SEED', m=A.models.find(m=>m.salt_id===s);const kinds=[['anion','Anion'],['cation','Counterion'],['crystal','Unit cell']];
 const k=kinds.some(([id])=>id===val('k','anion'))?val('k','anion'):'anion',key=s+'_'+k, live=val('view','paper')==='3d', base={s,k},vname=kinds.find(a=>a[0]===k)[1];const file=byName[k==='crystal'?s+'.extxyz':key+'.xyz'];
 const pp=priority.includes(s);const neighbours=modelIds.map(x=>alink(u('structures',{s:x,k,view:live?'3d':''}),'<img loading="lazy" alt="" src="plates/'+x+'_'+k+'.png"><b>'+chem(names[x])+'</b><small>'+h(x)+'</small>','thumb '+(x===s?'on':''))).join('');
 body(title('Molecular structures','Structure atlas','Inspect the spin-bearing ion, counterion and unit cell of each crystal model used in the lifetime calculations.')+
 '<div class="toolbar">'+saltField(s)+field('kind','Component',kinds,k)+'</div><div class="grid"><div>'+ (live?visual(chem(names[s])+' · '+vname,'Interactive coordinates'):'<div class="plate"><div class="platehead"><strong>'+chem(names[s])+' · '+vname+'</strong><span class="minor">Manuscript rendering</span></div><div class="stage"><img src="plates/'+key+'.png" alt="'+h(names[s]+' '+vname)+'"></div><div class="platefoot">'+legend(PLATES[key]||[]) +alink(u('structures',{...base,view:'3d'}),'Rotate in 3D ↗','btn primary')+'</div></div>')+(live?'<div class="panel-caption">'+alink(u('structures',base),'Return to manuscript view')+'</div>':'')+'</div><aside class="side"><p class="eyebrow">'+h(s)+'</p><h2>'+chem(names[s])+'</h2><p>'+chem(m.label)+'</p>'+facts([['Atoms per unit cell',m.atoms_per_cell],['V anions per cell',m.V_anions_per_cell],['Largest ligand fold',number(m.max_fold_deg,1)+'°']])+linkto('lifetimes',{s},'Explore spin lifetimes')+(pp?linkto('orbitals',{s},'Inspect orbitals & spin'): '')+linkto('files',{s},'All files for this model')+(s==='SEED'?linkto('fold',{},'Inspect the parent fold scan'):'')+'<div class="actions">'+download(file,'Download '+file.x.toUpperCase())+(k==='crystal'?download(byName[s+'.cif'],'CIF'):'')+'</div></aside></div><section class="section"><h2>Crystal models <span class="count">/ 17</span></h2><div class="thumbs">'+neighbours+'</div></section>');
 bindFields({salt:'s',kind:'k'},{...base,view:live?'3d':''});if(live)view3d(async()=>({plate:await chunk(key,'plates')}),{fallback:'plates/'+key+'.png'});
}
function dCharacter(key) {
  const subs={dxy:'xy',dyz:'yz',dxz:'xz','dx2-y2':'x²−y²',dz2:'z²'};
  return key in subs ? '<i>d</i><sub>'+subs[key]+'</sub>' : h(key);
}

function orbitals() {
  const s=priority.includes(val('s','SEED'))?val('s','SEED'):'SEED';
  const fs=A.orbitals[s];
  const i=Math.min(5,Math.max(0,Math.floor(Number(val('i','1')) || 0)));
  const j=val('level','1')==='0'?0:1;
  const grid=val('grid','full')==='full'?'full':'browser';
  const resolution=grid==='full'?'raw':'browser';
  const ss={s,i,level:j,grid}, f=fs[i], file=f[resolution], key='surface_'+file+'_'+j;
  const surfaceName=i?'Ligand-field orbital '+i:'Ground-state spin density';
  const keyColor=(name,color)=>'<span><i style="background:'+color+'"></i>'+name+'</span>';
  const phaseKey='<div class="legend phase-key">'+(i?
    keyColor('+ phase','#397fa5')+keyColor('− phase','#b85f87'):
    keyColor('Positive spin density','#9870bc'))+'</div>';
  const strip=fs.map((field,n)=>{
    const label=n?'LF '+n:'Spin density';
    return '<a class="orbital-choice" href="'+h(u('orbitals',{...ss,i:n}))+'" aria-current="'+(n===i)+'">'+
      '<img src="orbitals/detail_'+field[resolution]+'_'+j+'.png" alt="">'+label+'</a>';
  }).join('');
  const detail=facts([
    ['Isovalue',number(f.suggested_isovalues[j],5)+' '+(i?'bohr<sup>−3/2</sup>':'e bohr<sup>−3</sup>')],
    ...(i ? [['NEVPT2 energy',number(f.nevpt2_lf_energy_cm1,1)+' cm⁻¹'],
      ['Largest d character',dCharacter(f.ideal_d_weights_sorted[0][0])+' · '+number(100*f.ideal_d_weights_sorted[0][1],1)+'%']]
      : [['Grid integral',number(f.grid_integral,4)]])
  ]);
  body(title('Electronic structure','Orbitals & spin density',
    'Compare the five ligand-field orbitals and the ground-state spin density at vanadium. The contours sit on the atoms used in the calculation. Rotate the anion or zoom in on the metal site.')+
    '<div class="toolbar">'+saltField(s,priority)+
    field('orb','Surface',fs.map((_,n)=>[n,n?'Ligand-field orbital '+n:'Ground-state spin density']),i)+
    field('level','Enclosed fraction',[[0,'50%'],[1,'80%']],j)+
    field('resolution','Grid',[['full','Full · 80³'],['browser','Coarse · 40³']],grid)+'</div>'+
    '<div class="grid"><div>'+visual(chem(names[s])+' · '+surfaceName,'')+
    '<div class="orbital-strip" aria-label="Choose a surface">'+strip+'</div></div>'+
    '<aside class="side"><h2>'+surfaceName+'</h2>'+phaseKey+detail+
    '<div class="metal-detail"><img src="orbitals/detail_'+file+'_'+j+'.png" alt="Selected contour and atoms near vanadium"><span>Metal-site detail</span></div>'+
    '<div class="actions">'+download(byId[file],grid==='full'?'Download full CUBE':'Download coarse CUBE')+'</div></aside></div>'+
    '<p class="panel-caption">The contour encloses '+(j?'80':'50')+'% of the '+(i?'squared orbital amplitude':'positive spin density')+
    ' on the full grid. Surfaces use cubic interpolation between grid samples. '+(s==='SEED'?'The parent uses a start-orbital replicate with identical inputs and final CASSCF energy. Its NEVPT2 ligand-field levels agree within 0.6 cm⁻¹. ':'')+
    fileLink(fileBy(s,/^cubes_metadata/)?.id,'Orbital metadata and provenance')+'</p>'+
    '<section class="section"><h2>Ligand-field levels</h2>'+
    tbl(['Orbital','NEVPT2 (cm⁻¹)','CASSCF (cm⁻¹)','Largest d contribution'],fs.slice(1).map((r,n)=>[
      alink(u('orbitals',{...ss,i:n+1}),'LF '+(n+1)),number(r.nevpt2_lf_energy_cm1,1),number(r.casscf_lf_energy_cm1,1),
      dCharacter(r.ideal_d_weights_sorted[0][0])+' · '+number(100*r.ideal_d_weights_sorted[0][1],1)+'%'
    ]))+'</section>');
  bindFields({salt:'s',orb:'i',level:'level',resolution:'grid'},ss);
  view3d(()=>data(key),{fallback:'orbitals/overlay_'+file+'_'+j+'.png'});
}
function conditionSelection(){
 const s=priority.includes(val('s','SEED'))?val('s','SEED'):'SEED', cs=A.conditions.filter(r=>r.salt_id===s);
 const sets=[...new Set(cs.map(r=>r.sampling+'|'+r.coupling_set))];const set=sets.includes(val('set','gamma|main'))?val('set','gamma|main'):sets[0];const [sampling,coupling]=set.split('|');
 const line=cs.filter(r=>r.sampling===sampling&&r.coupling_set===coupling);const sig=Number(val('sigma','3'));const cond=line.find(r=>+r.sigma_cm1===sig)||line[0];
 return {s,sets,set,sampling,coupling,line,sig:+cond.sigma_cm1,cond};
}
const humanSet=s=>s.split('|').map((v,i)=>i?(v==='main'?'main':'validator, 800 cm⁻¹'):(v==='gamma'?'Γ point':'Dense grid')).join(' · ');
function modeLabel(id){const parts=id.split(':');return 'Band '+parts[3].slice(1)+' · '+parts[2]+' · '+parts[4]}
async function modes(token){
 const {s,set,sets,sampling,coupling}=conditionSelection();const base={s,set};const rows=await records(A.modeindex[s]);if(token!==epoch)return;
 const selected=rows.filter(r=>r.sampling===sampling&&r.coupling_set===coupling);const mode=selected.find(r=>r.mode_id===params.get('mode'))||selected.find(r=>r.band_index_0based==='154')||selected[0],id=mode.mode_id;
 const animations=A.items.filter(f=>f.mode===id);const an=animations.find(f=>f.x==='xyz'&&f.path.some(p=>p.includes('/anim_cluster_'+sampling+'_'+coupling+'/')));const supercell=animations.find(f=>f.x==='extxyz');const cell=supercell&&val('motion','anion')==='cell';
 const vec=fileBy(s,new RegExp('^cluster_vectors_'+sampling+'_'+coupling+'(?:-|\\.)'));const changeMode=r=>u('modes',{...base,...listState(),mode:r.mode_id,motion:cell?'cell':undefined});
 body(title('Lattice dynamics','Vibrations','Select a mode by frequency, wavevector or type of motion. Play the atomic displacement or step through it frame by frame.')+
 '<div class="toolbar">'+saltField(s,priority)+field('set','Sampling & couplings',sets.map(v=>[v,humanSet(v)]),set)+(supercell?field('motion','Animation',[['anion','Embedded anion'],['cell','Periodic supercell']],cell?'cell':'anion'):'')+'</div><div class="grid">'+visual(chem(names[s])+' · '+number(mode.frequency_cm1,2)+' cm⁻¹',cell?'Periodic supercell':'Embedded anion')+'<aside class="side"><p class="eyebrow">Mode '+h(mode.band_index_0based)+'</p><h2>'+number(mode.frequency_cm1,2)+' cm⁻¹</h2><p>'+h(mode.motion_description)+'</p>'+facts([['Reduced q',h(mode.q_frac_reduced)],['Standing-wave part',h(mode.part)],['First-shell weight',number(mode.first_shell_weight,4)],['Anion weight in cell',number(mode.w_anion_cell,4)]])+(an||cell?download(cell?supercell:an,'Animation '+(cell?'EXTXYZ':'XYZ')):fileLink(vec.id,'Source displacement vector'))+'</aside></div><p class="panel-caption">'+(an||cell?'Exported trajectory.':'Animation reconstructed from the deposited mass-weighted vector.')+' Maximum displayed displacement is 0.25 Å. The scale is exaggerated to make motion visible.</p><section class="section"><h2>Mode index</h2>'+searchField('Find a mode','Band, wavevector, frequency or motion')+'<div id="modesList"></div></section>');
 bindFields({salt:'s'},base);bindFields({set:'set'},{...base,mode:id,motion:cell?'cell':undefined});bindFields({motion:'motion'},{...base,mode:id});
 paginate('modesList',selected,['Band','Frequency (cm⁻¹)','Wavevector q','Part','Motion'],r=>[alink(changeMode(r),'Band '+h(r.band_index_0based)),number(r.frequency_cm1,2),h(r.q_frac_reduced),h(r.part),h(r.motion_description)],{query:$('search'),match:r=>[r.band_index_0based,'Band '+r.band_index_0based,r.frequency_cm1,number(r.frequency_cm1,2),r.mode_id,r.motion_description,r.q_frac_reduced].join(' ')});
 view3d(async()=>{if(cell||an)return {raw:await chunk((cell?supercell:an).id),frames:true};const v=await data(vec.id);const x=v.modes.find(r=>r.mode_id===id).x,c=v.cluster;const d=c.masses_amu.map((m,i)=>x.slice(3*i,3*i+3).map(n=>n/Math.sqrt(m)));const max=Math.max(...d.map(a=>Math.hypot(...a)));const frames=Array.from({length:20},(_,i)=>{const amp=max ? 0.25*Math.sin(i*Math.PI/10)/max : 0;return c.symbols.length+'\n'+id+' from cluster vector\n'+c.symbols.map((e,a)=>e+' '+c.positions_metal_frame_angstrom[a].map((n,j)=>(n+d[a][j]*amp).toFixed(6)).join(' ')).join('\n')});return {raw:frames.join('\n'),frames:true}});
}
function drawHeat(el,H){
 const canvas=document.createElement('canvas');canvas.width=520;canvas.height=320;canvas.style.cssText='display:block;width:100%;max-width:620px;height:auto;margin:auto';canvas.setAttribute('role','img');canvas.setAttribute('aria-label','Absorbed versus emitted frequency; color shows rate in each bin');
 el.appendChild(canvas);const ctx=canvas.getContext('2d'),edge=H.bin_edges_cm1,n=edge.length-1,left=60,top=15,w=425,ht=245;
 const max=Math.max(...H.cells.map(r=>r[2]));ctx.fillStyle='#ffffff';ctx.fillRect(left,top,w,ht);
 for(const [i,j,z] of H.cells){const a=Math.log1p(z)/Math.log1p(max);ctx.fillStyle='rgb('+[246-204*a,247-158*a,249-112*a].map(Math.round).join(',')+')';ctx.fillRect(left+i*w/n,top+(n-1-j)*ht/n,Math.max(1,w/n+.1),Math.max(1,ht/n+.1))}
 ctx.fillStyle='#14263d';ctx.font='13px Arial';ctx.textAlign='center';for(let i=0;i<=4;i++){const t=i/4;ctx.fillText(Math.round(edge[n]*t),left+w*t,top+ht+18);ctx.textAlign='right';ctx.fillText(Math.round(edge[n]*t),left-6,top+ht*(1-t)+4);ctx.textAlign='center'}ctx.fillText('Absorbed frequency (cm⁻¹)',left+w/2,305);ctx.save();ctx.translate(15,top+ht/2);ctx.rotate(-Math.PI/2);ctx.fillText('Emitted frequency (cm⁻¹)',0,0);ctx.restore();
 const read=document.createElement('p');read.className='note';read.textContent='Darker bins carry a larger rate. Select a bin to read its contribution.';el.appendChild(read);canvas.onclick=e=>{const rect=canvas.getBoundingClientRect(),x=(e.clientX-rect.left)*520/rect.width,y=(e.clientY-rect.top)*320/rect.height;const i=Math.floor((x-left)*n/w),j=n-1-Math.floor((y-top)*n/ht);if(i<0||i>=n||j<0||j>=n)return;const z=H.cells.find(r=>r[0]===i&&r[1]===j)?.[2]||0;read.textContent='Absorbed '+edge[i]+'–'+edge[i+1]+' cm⁻¹ · Emitted '+edge[j]+'–'+edge[j+1]+' cm⁻¹ · Rate '+number(z,3)+' s⁻¹';};
}
async function pairs(token){
 const {s,set,sets,line,cond,sig}=conditionSelection();const base={s,set,sigma:sig};const k=cond.condition_id.replaceAll('|','_');
 const [rs,H]=await Promise.all([data('pair_'+k),data('heat_'+k)]);if(token!==epoch)return;
 const mode=(id,frequency)=>alink(u('modes',{s,set,mode:id}),number(frequency,2)+' cm⁻¹')+'<br><span class="note">'+h(modeLabel(id))+'</span>';
 body(title('Spin–phonon relaxation','Mode pairs','See which absorbed and emitted vibrations contribute to the relaxation rate. Select either frequency in the table to inspect that mode.')+'<div class="toolbar">'+saltField(s,priority)+field('set','Sampling & couplings',sets.map(v=>[v,humanSet(v)]),set)+field('sig','Linewidth σ (cm⁻¹)',line.map(r=>[+r.sigma_cm1,+r.sigma_cm1]),sig)+'</div><div class="grid"><div class="box"><h3>Rate by frequency pair</h3><div id="heatplot"></div></div><aside class="side"><p class="eyebrow">'+h(s)+'</p><h2>'+chem(names[s])+'</h2>'+facts([['Recomputed T₁',number(cond.T1_us_recomputed,4)+' µs'],['Total rate',number(cond.rate_total_s_1,0)+' s⁻¹'],['Exported pairs',number(cond.n_pairs_exported,0)],['Rate in exported pairs',number(100*cond.captured_fraction,2)+'%'],['Omitted rate fraction',number(100*cond.omitted_fraction,2)+'%']])+linkto('lifetimes',{s,sigma:sig,sampling:cond.sampling},'Compare model lifetimes')+linkto('files',{s,q:'mismatch_cumulative'},'Cumulative mismatch curves')+'</aside></div><section class="section"><h2>Ordered contributions</h2>'+searchField('Find a pair','Mode ID, band or wavevector')+'<div id="pairlist"></div></section>');
 $('pairlist').closest('section').insertAdjacentHTML('beforebegin','<section class="section"><h2>Where the rate comes from</h2><div id="pairMore"></div></section>');
 pairBreakdown(token,conditionSelection(),base).catch(e=>{if(token===epoch)$('pairMore').textContent=e.message});
 bindFields({salt:'s',set:'set',sig:'sigma'},base);drawHeat($('heatplot'),H);
 paginate('pairlist',rs,['Rank','Absorbed mode','Emitted mode','Mismatch (cm⁻¹)','Rate (s⁻¹)','Share','Cumulative'],r=>[h(r[0]),mode(r[1],r[3]),mode(r[2],r[4]),number(r[5],3),number(r[6],2),number(100*r[7],3)+'%',number(100*r[8],2)+'%'],{query:$('search'),match:r=>[...r.slice(1,5),modeLabel(r[1]),modeLabel(r[2]),number(r[3],2),number(r[4],2)].join(' ')});
}
const widths=[2,3,5,7,10,15,20,30];
function lifetimes(){
 const s=modelIds.includes(val('s','R5_pI'))?val('s','R5_pI'):'R5_pI',sampling=val('sampling','dense')==='gamma'?'gamma':'dense',sig=widths.includes(+val('sigma',3))?+val('sigma',3):3;const base={s,sampling,sigma:sig};
 const rows=A.lifetime.filter(r=>r.sampling===sampling);const get=(x,w)=>rows.find(r=>r.salt_id===x&&+r.sigma_cm1===w);
 const r=get(s,sig);const channels=s==='SEED'?[s]:[s,'SEED'];const xx=w=>55+440*(w-2)/28;const ymax=Math.ceil(Math.max(...channels.flatMap(x=>widths.map(w=>+get(x,w).T1_us)))*1.12);const yy=y=>210-177*y/ymax;
 const svg='<svg class="plot" viewBox="0 0 530 270" role="img" aria-label="Computed lifetime in microseconds versus linewidth">'+Array.from({length:5},(_,i)=>{const v=ymax*i/4;return '<path d="M55 '+yy(v)+'h440" stroke="#e5ebef"/><text x="44" y="'+(yy(v)+4)+'" text-anchor="end">'+number(v,1)+'</text>'}).join('')+widths.map(w=>'<text x="'+xx(w)+'" y="231" text-anchor="middle">'+w+'</text>').join('')+'<text x="270" y="258" text-anchor="middle">Linewidth σ (cm⁻¹)</text><text transform="translate(15,120) rotate(-90)" text-anchor="middle">T₁ (µs)</text><path d="M'+xx(sig)+' 22V210" stroke="#9db1bf" stroke-dasharray="3 4"/>'+channels.slice().reverse().map(x=>{const color=seriesColor(x);return '<polyline fill="none" stroke="'+color+'" stroke-width="2.8" points="'+widths.map(w=>xx(w)+','+yy(get(x,w).T1_us)).join(' ')+'"/>'+widths.map(w=>'<a href="'+h(u('lifetimes',{...base,s:x,sigma:w}))+'"><circle cx="'+xx(w)+'" cy="'+yy(get(x,w).T1_us)+'" r="'+(w===sig?'6':'4')+'" fill="'+color+'"><title>'+h(names[x])+', σ '+w+' cm⁻¹, T₁ '+get(x,w).T1_us+' µs</title></circle></a>').join('')}).join('')+'</svg>';
 const matrix='<div class="scroll"><div class="heat"><b class="rowlabel">Model / σ</b>'+widths.map(w=>'<b>'+w+'</b>').join('')+modelIds.map(x=>alink(u('lifetimes',{...base,s:x}),chem(names[x]),'rowlabel')+widths.map(w=>{const t=get(x,w),v=+t.T1_over_seed;const col=v>=1?'152,112,188':'57,127,165',a=.06+Math.min(.5,Math.abs(v-1)*.58);return '<a style="background:rgba('+col+','+a+')" href="'+h(u('lifetimes',{s:x,sampling,sigma:w}))+'" title="'+h(names[x])+', σ '+w+', '+t.T1_us+' µs">'+number(v,2)+'×</a>'}).join('')).join('')+'</div></div>';
 body(title('Relaxation at 300 K · 0.345 T','Spin lifetimes','Compare predicted T₁ across 17 crystal models. Select a linewidth on the curve or a cell in the comparison below.')+'<div class="toolbar">'+saltField(s)+field('sampling','Phonon sampling',[['dense','Dense q grid'],['gamma','Γ point']],sampling)+field('sigma','Linewidth σ (cm⁻¹)',widths,sig)+'</div><div class="grid"><div class="box"><h3>Lifetime across linewidths</h3>'+svg+'<div class="chartlegend">'+channels.map(x=>'<span style="color:'+(seriesColor(x))+'">● '+chem(names[x])+'</span>').join('')+'</div></div><aside class="side"><p class="eyebrow">'+chem(names[s])+'</p><div class="metric">'+number(r.T1_us,3)+' µs</div>'+facts([['Ratio to parent',number(r.T1_over_seed,3)+'×'],['Linewidth σ',sig+' cm⁻¹'],['Phonon grid',h(r.grid)],['Modes',number(r.n_modes,0)]])+linkto('structures',{s},'Inspect structure')+(priority.includes(s)?linkto('pairs',{s,set:sampling+'|main',sigma:sig},'Inspect contributing pairs'):'')+'</aside></div><section class="section"><h2>Lifetime relative to parent</h2><p class="note">Each column compares models at the same linewidth (cm⁻¹). Purple is longer than the parent. Blue is shorter.</p>'+matrix+'</section><section class="section">'+download(byName['t1_vs_sigma_paper.tab'],'Download lifetime table')+'</section>');
 const ranked=modelIds.map(x=>get(x,sig)).sort((a,b)=>b.T1_us-a.T1_us);
 $('content').insertAdjacentHTML('beforeend','<section class="section"><h2>Ranking at σ = '+sig+' cm⁻¹</h2>'+tbl(['Rank','Model','T₁ (µs)','Ratio to parent','q grid'],ranked.map((row,i)=>[String(i+1),alink(u('lifetimes',{...base,s:row.salt_id}),chem(names[row.salt_id])),number(row.T1_us,4),number(row.T1_over_seed,4)+'×',h(row.grid)]))+'</section>');
 bindFields({salt:'s',sampling:'sampling',sigma:'sigma'},base);
}
async function packing(token){
 const rows=await data('packing');if(token!==epoch)return;
 const listLink=()=>{const state=Object.fromEntries(params);delete state.candidate;delete state.file;return u('packing',state)};
 const id=params.get('candidate'),specific=rows.find(r=>r.candidate_id===id);
 if(specific){const f=specific,choices=f.files.slice().sort((a,b)=>Number(b[1]==='uma_relaxed')-Number(a[1]==='uma_relaxed')),item=choices.find(([key])=>params.get('file')===key)||choices[0];const record=item&&byId[item[0]];
 body(alink(params.has('s')||params.has('status')||params.has('q')||params.has('has')?listLink():u('packing',{s:f.salt_id}),'← Packing candidates','breadcrumb')+title('Crystal packing candidate',h(f.candidate_id),h(f.selection_reason||f.selection_status))+
 (record?'<div class="toolbar">'+field('geometry','Crystal geometry',choices.map(([k,g])=>[k,(g==='dft_final'?'DFT final':'UMA relaxed')+' · '+byId[k].n]),item[0])+'</div>':'')+
 '<div class="grid">'+(record?visual(item[1]==='dft_final'?'DFT-relaxed crystal':'UMA-relaxed crystal',record.n):'<div class="box"><h3>Candidate record</h3><p>The export contains the screening record for this candidate. A crystal coordinate file was not included.</p></div>')+
 '<aside class="side"><p class="eyebrow">'+h(f.salt_id)+'</p><h2>'+h(f.selection_status)+'</h2>'+facts([['Formula units / cell',h(f.formula_units_per_cell)],['UMA rank (zero-based)',f.uma_rank_within_salt===''?'—':h(f.uma_rank_within_salt)],['UMA ΔE (kJ/mol/FU)',number(f.uma_delta_E_kJ_mol_per_fu,3)],['DFT ΔE (kJ/mol/FU)',number(f.dft_delta_E_kJ_mol_per_fu,3)],['UMA maximum fold',f.uma_max_fold_deg?number(f.uma_max_fold_deg,2)+'°':'—']])+(record?download(record,'Download CIF'):'')+(modelIds.includes(f.t1_crystal_model)?linkto('lifetimes',{s:f.t1_crystal_model},'Lifetime of selected model'):'')+'</aside></div>');
 bindFields({geometry:'file'},{...Object.fromEntries(params),candidate:id});if(record)view3d(async()=>({plate:await chunk('cif_'+record.id,'plates')}));return;
 }
 const s=val('s','R5_pI'),status=val('status','all'),has=val('has','all');const funnel=A.funnels.find(f=>f.salt_id===s);const group=s==='all'?rows:rows.filter(r=>r.salt_id===s);
 const ordered=group.slice().sort((a,b)=>(!!b.files.length)-(!!a.files.length)||(a.uma_rank_within_salt===''?Infinity:+a.uma_rank_within_salt)-(b.uma_rank_within_salt===''?Infinity:+b.uma_rank_within_salt)||a.candidate_id.localeCompare(b.candidate_id));
 const candidateLink=(candidate,file)=>u('packing',{s,status,has,...listState(),candidate,file});
 const subset=ordered.filter(r=>(status==='all'||r.selection_status===status)&&(has==='all'||r.files.length));const see=subset.find(r=>r.files.length);
 body(title('Crystal structure prediction','Packing explorer','Follow a CLARI candidate through UMA ranking and, where available, DFT relaxation. Browse all 6,600 recorded candidates across 22 packing funnels.')+
 '<div class="toolbar">'+field('funnel','Packing funnel',[['all','All 22 funnels'],...A.funnels.map(x=>[x.salt_id,names[x.salt_id]||x.salt_id])],s)+field('status','Selection',[['all','All statuses'],...[...new Set(rows.map(r=>r.selection_status))].sort()],status)+field('has','Coordinates',[['all','All records'],['yes','With crystal CIF']],has)+searchField('Find a candidate','Sample ID or selection reason')+'</div>'+
 (funnel?'<div class="box"><div class="tabletop"><h3>'+chem(names[s]||s)+' packing funnel</h3>'+(see?alink(candidateLink(see.candidate_id),'Open a crystal ↗','btn'):'')+'</div>'+tbl(['CLARI samples','UMA converged','Identity passed','Shortlisted','DFT candidates relaxed'],[[funnel.n_clari_samples,funnel.n_uma_converged,funnel.n_identity_ok||'—',funnel.n_shortlisted||'—',funnel.n_dft_candidates_relaxed||'—']])+'</div>':'')+'<div id="candidates"></div><p class="panel-caption">The campaign reported 6,798 proposals. The recovered per-candidate export contains 6,600 records. '+fileLink(byName['missing_assets.json'].id,'Count reconciliation')+'</p>');
 bindFields({funnel:'s',status:'status',has:'has'},{s,status,has});
 paginate('candidates',subset,['Candidate','Selection','UMA rank⁰','UMA ΔE (kJ/mol/FU)','DFT ΔE (kJ/mol/FU)','Crystal files'],r=>[alink(candidateLink(r.candidate_id),h(r.candidate_id)),h(r.selection_status),h(r.uma_rank_within_salt||'—'),number(r.uma_delta_E_kJ_mol_per_fu,2),number(r.dft_delta_E_kJ_mol_per_fu,2),r.files.map(([key,kind])=>alink(candidateLink(r.candidate_id,key),kind==='dft_final'?'DFT CIF':'UMA CIF')).join(' · ')||'—'],{query:$('search'),match:r=>r.candidate_id+' '+r.selection_reason});
}
function figName(f){const txt=f.caption.replace(/^(?:Supplementary )?Fig\. (?:S)?\d+\.\s*/,'');return txt.slice(0,txt.indexOf('.')+1).replace(/\.$/,'')||f.stem}
const figLabel=f=>f.stem[0]==='S'?'Supplementary figure '+f.stem.split('_')[0]:'Figure '+Number(f.stem.split('_')[0]);
const figData={
  '01_agent_campaign':['campaign',{},'Campaign activity',['agent_workload.tab','network_edges.tab','compute_by_salt_and_stage.tab']],
  '02_round_path':['campaign',{},'Follow the rounds',['rounds_overview.tab','t1_vs_sigma_paper.tab']],
  '03_campaign':['fold',{angle:35},'Explore the fold scan',['nearest_halogen_sulfur_contacts.tab','fold_scan_upper_dpi.tab']],
  '04_fold':['lifetimes',{s:'R5_pI',sampling:'gamma',sigma:20},'Iodine at the forecast linewidth',['round5_hypotheses_ORIGINAL.md','validator_receipt_rcpt-f0670a4fa30c.json','nearest_halogen_sulfur_contacts.tab']],
  '05_linewidth_and_candidates':['overview',{chapter:'lifetime',s:'R5_pI',sigma:3},'Explore Figure 5a',['t1_vs_sigma_paper.tab']],
  '06_pair_mechanism':['pairs',{s:'R5_pI',set:'dense|main',sigma:20},'Explore iodine vibration pairs',['pair_mismatch_decomposition.tab']],
  'S1_parent_structure':['modes',{s:'SEED',set:'gamma|main',mode:'SEED:G111:q0.0.0:b154:re'},'Play the parent vibration',['seed_rate_by_band.tab']],
  'S2_chemical_series':['structures',{s:'R5_pI',k:'cation'},'Inspect the iodinated counterion',['salts.tab']],
  'S3_network':['lifetimes',{s:'R5_pI',sampling:'gamma',sigma:20},'Iodine lifetime calculation',['ledger_export_round5.json','validator_receipt_rcpt-f0670a4fa30c.json','compute_by_salt_and_stage.tab']],
  'S4_iodine_test':['lifetimes',{s:'R5_pI',sampling:'dense',sigma:20},'Inspect the sampling check',['round5_hypotheses_ORIGINAL.md','nearest_halogen_sulfur_contacts.tab','t1_vs_sigma_paper.tab']],
  'S5_packing_screen':['packing',{s:'S_3Br',has:'yes'},'Inspect screened packings',['flat_ligand_screen.tab','uma_vs_dft_fold_calibration.tab']],
  'S6_model_comparison':['lifetimes',{s:'R3_F',sampling:'dense',sigma:3},'Compare all 17 crystal models',['t1_vs_sigma_paper.tab']],
  'S7_sampling':['lifetimes',{s:'R2_NEt4',sampling:'gamma',sigma:5},'Compare phonon sampling',['seed_sampling_convergence.tab','t1_vs_sigma_paper.tab']],
  'S8_communication':['campaign',{},'Explore the campaign activity',['delegations_by_day.tab','science_tool_calls.tab']]
};
function figurePreview(url,label,description){
 return '<a href="'+h(url)+'" data-figure-view="'+h(label)+'" class="figure-expander"><img class="article-img" src="'+h(url)+'" alt="'+h(description)+'"><span class="enlarge-hint">Enlarge figure</span></a>';
}
function figures(){
 const idx=A.figs.findIndex(f=>f.stem===params.get('fig'));
 if(idx!==-1){
   const f=A.figs[idx],d=figData[f.stem],base='figures/'+f.stem;
   const label=figLabel(f),caption=figName(f);
   const previous=idx?alink(u('figures',{fig:A.figs[idx-1].stem}),'← Previous','btn'):'';
   const next=idx<A.figs.length-1?alink(u('figures',{fig:A.figs[idx+1].stem}),'Next →','btn'):'';
   const formats=['pdf','svg','png'].map(x=>'<a class="btn" href="'+base+'.'+x+'">'+x.toUpperCase()+'</a>').join('');
   const image=figurePreview(base+'.png',label,label+' — '+caption);
   const evidence=d[3].map(name=>fileLink(byName[name].id,name.replace(/\.(tab|md|json)$/,'').replaceAll('_',' '))).join(' ');
   body(alink(u('figures'),'← All 14 figures','breadcrumb')+title(label,chem(caption),'')+
     '<div class="actions">'+previous+next+formats+'</div><div class="section">'+image+'</div>'+
     '<p class="figcaption">'+chem(f.caption)+'</p><div class="actions">'+alink(u(d[0],d[1]),h(d[2]),'btn')+evidence+
     (f.stem==='04_fold'?alink(u('fold'),'Explore the fold scan →','btn'):'')+'</div>');
   return;
 }
 const cards=fs=>'<div class="gallery">'+fs.map(f=>alink(u('figures',{fig:f.stem}),
   '<picture><source type="image/webp" srcset="figures/thumbs/'+f.stem+'.webp"><img loading="lazy" src="figures/'+f.stem+'.png" alt=""></picture>'+
   '<small>'+figLabel(f)+'</small><b>'+chem(figName(f))+'</b>','figcard')).join('')+'</div>';
 body(title('Manuscript & supplement','Paper figures','Open a figure at full resolution, read its caption and explore the associated data.')+'<h2>Main figures</h2>'+cards(A.figs.slice(0,6))+'<section class="section"><h2>Supplementary figures</h2>'+cards(A.figs.slice(6))+'</section>');
}
async function campaign(token){
 const daily=await records(byName['run_history_daily.tab'].id);if(token!==epoch)return;
 const choice=val('measure','orchestrator_turns');const metrics=[['orchestrator_turns','Discovery-agent turns'],['periodic_dft_delegations','Periodic DFT delegations'],['slurm_jobs_started','Slurm jobs started'],['validator_receipts','Validator receipts']];const t=metrics.find(a=>a[0]===choice)||metrics[0],max=Math.max(...daily.map(r=>+r[t[0]]));
 const chart='<svg class="plot" viewBox="0 0 760 195" role="img" aria-label="'+t[1]+' per day"><path d="M42 150H742" fill="none" stroke="#c6d2dc"/>'+daily.map((r,i)=>{const dx=690/daily.length,ht=max?119*r[t[0]]/max:0;return '<rect x="'+(44+dx*i)+'" y="'+(150-ht)+'" width="'+(dx-2)+'" height="'+ht+'" fill="#397fa5"><title>'+r.date+' · '+r[t[0]]+' '+t[1]+'</title></rect>'+(i%7===0?'<text x="'+(43+dx*i)+'" y="174">'+h(r.date.slice(5))+'</text>':'')}).join('')+'<text x="8" y="39">'+max+'</text><text x="20" y="151">0</text></svg>';
 const links=['agent_workload','delegation_edges','delegations_by_day','compute_by_salt_and_stage','science_tool_calls','pipeline_stages','run_history_daily'];
 body(title('Multi-agent design campaign','Campaign record','Trace the search from its parent benchmark through the design rounds, compute workload and validator results.')+'<div class="toolbar">'+field('measure','Daily activity',metrics,t[0])+'</div><div class="box"><h3>'+t[1]+' by day</h3>'+chart+'</div><div class="section"><h2>Design rounds</h2>'+A.rounds.map(r=>'<details><summary>'+(/^\d+$/.test(r.round)?'Round ':'')+h(r.round)+' · '+chem(r.salts)+'</summary><p>'+chem(r.hypothesis_one_line)+'</p><p><strong>Outcome.</strong> '+chem(r.outcome_one_line)+'</p><small>'+h(r.dates_2026)+'</small></details>').join('')+'</div><section class="section"><h2>Campaign tables</h2>'+links.map(n=>'<div class="listline">'+fileLink(byName[n+'.tab'].id,n.replaceAll('_',' '))+'<span class="note">'+byName[n+'.tab'].rows+' rows</span></div>').join('')+'</section>');bindFields({measure:'measure'});
}
function files(){
 const s=val('s','all'),g=val('g','all'),x=val('x','all');const groups=[...new Set(A.items.map(f=>f.g))].sort(),extensions=[...new Set(A.items.map(f=>f.x))].sort();
 body(title('Local Borealis collection','File library','Search all 1,568 files by name, model or recovered release path. Open a record to inspect its data and download the source.')+'<div class="toolbar">'+searchField('Search files','Name, mode ID or path',val('q',''))+field('category','Collection',[['all','All collections'],...groups],g)+field('salt','Model or funnel',[['all','All models & funnels'],...allSalts.map(z=>[z,names[z]||z])],s)+field('format','Format',[['all','All formats'],...extensions.map(z=>[z,z.toUpperCase()])],x)+'</div><div id="filelist"></div><section class="section"><h2>Data coverage</h2><p class="note">17 lifetime models · 5 linked mode and orbital exports · 22 packing funnels. The local validation report records '+h(A.validation.n_checks)+' checks and '+h(A.validation.n_failed)+' failures. '+fileLink(byName['validation.json'].id,'Validation report')+' · '+fileLink(byName['missing_assets.json'].id,'Export limitations')+'</p></section>');
 const current=()=>({s:$('salt').value,g:$('category').value,x:$('format').value,q:$('search').value});
 const filtered=A.items.filter(f=>(g==='all'||f.g===g)&&(s==='all'||f.s===s)&&(x==='all'||f.x===x));
 paginate('filelist',filtered,['File','Model / funnel','Collection','Size'],r=>[alink(u('file',{id:r.id,back:u('files',{...current(),...listState()})}),h(r.n)),chem(names[r.s]||r.s||'—'),h(r.g),size(r.bytes)],{query:$('search'),match:r=>[r.n,r.s,names[r.s],r.mode,...r.path].join(' ')});
 for(const id of ['salt','category','format'])$(id).onchange=()=>location.hash=u('files',current());
}
async function fileView(token){
 const f=byId[val('id','')];if(!f){body(title('File library','File unavailable',alink(u('files'),'Return to the library')));return}
 const back=val('back','');const l=alink(/^#files(?:\?|$)/.test(back)?back:u('files',f.s?{s:f.s}:{}),'← File library','breadcrumb');const downloadText='Download '+f.x.toUpperCase()+(f.file.endsWith('.gz')?' (.gz)':'');const controls='<div class="actions">'+download(f,downloadText)+(f.borealis?alink('https://borealisdata.ca/api/access/datafile/'+f.borealis+'?format=original','Borealis original ↗','btn'):'')+'</div>';
 let preview='';const modelFile=['xyz','extxyz','cif','cube'].includes(f.x);
 if(modelFile)preview=visual(chem(names[f.s]||f.s||'Coordinates'),f.x.toUpperCase());else if(f.x==='tab')preview=searchField('Search table','Search all rows')+'<div id="rawtable"></div>';
 else if(['png','svg'].includes(f.x)){
   const raster=f.x==='svg'?byName[f.n.replace(/\.svg$/i,'.png')]:f;
   const src='raw/'+encodeURIComponent((raster||f).file);
   preview=figurePreview(src,f.n,'Deposited figure '+f.n);
 }
 else if(f.x==='pdf')preview='<object width="100%" height="600" type="application/pdf" data="raw/'+encodeURIComponent(f.file)+'"><a href="raw/'+encodeURIComponent(f.file)+'">Open PDF</a></object>';
 else if(f.preview)preview='<pre id="source"></pre>';else preview='<p class="note">Use the download to open this binary file.</p>';
 body(l+title(f.g,'<span style="overflow-wrap:anywhere">'+h(f.n)+'</span>',[f.s?chem(names[f.s]||f.s):'',f.x.toUpperCase(),size(f.bytes)].filter(Boolean).join(' · '))+controls+'<section class="section">'+preview+'</section><details class="section"><summary>File details and provenance</summary><p class="source">'+f.path.map(h).join('<br>')+'</p><p class="source">SHA-256 '+h(f.sha)+'</p></details>');
 if(modelFile){
  if(f.x==='cube'){const field=(A.orbitals[f.s]||[]).find(r=>r.raw===f.id||r.browser===f.id);if(field){const idx=A.orbitals[f.s].indexOf(field);$('viewtools').previousElementSibling.insertAdjacentHTML('beforebegin','<div class="visual-controls">'+alink(u('orbitals',{s:f.s,i:idx,grid:field.raw===f.id?'full':'browser'}),'Open orbital controls →')+'</div>');view3d(()=>data('surface_'+f.id+'_1'),{fallback:'orbitals/overlay_'+f.id+'_1.png'});return}}
  if(f.x==='cif'){view3d(async()=>({plate:await chunk('cif_'+f.id,'plates')}));return}
  if(modelIds.includes(f.s)&&f.n===f.s+'.extxyz'){view3d(async()=>({plate:await chunk(f.s+'_crystal','plates')}));return}
  view3d(async()=>({raw:await chunk(f.id),format:f.x,frames:!!f.mode}));return}
 if(f.x==='tab'){const t=await data(f.id);if(token!==epoch)return;paginate('rawtable',t.rows,t.cols,r=>r.map(x=>'<span class="clip">'+chem(x)+'</span>'),{query:$('search'),pageSize:25,match:r=>r.join(' ')});scatterTable(t,$('rawtable'));return}
 if($('source')){const txt=await chunk(f.id);if(token!==epoch)return;$('source').textContent=txt+(f.partial?'\n\nPreview ends here. The download contains the complete file.':'')}
}
async function route(){
 studyChartObserver?.disconnect();
 release();const token=++epoch;const hash=location.hash.slice(1),q=hash.indexOf('?');page=(q<0?hash:hash.slice(0,q))||document.body.dataset.entry||'overview';params=new URLSearchParams(q<0?'':hash.slice(q+1));const pages={overview:studyStory,fold,structures,orbitals,modes,pairs,lifetimes,packing,figures,campaign,files,file:fileView};
 if(!pages[page])page='overview';const navPage=page==='file'?'files':page==='fold'?'structures':page;
 const keepSalt=params.get('s');const href=p=>u(p,keepSalt&&(['lifetimes','structures'].includes(p)&&modelIds.includes(keepSalt)||['modes','pairs','orbitals'].includes(p)&&priority.includes(keepSalt)||p==='files'&&allSalts.includes(keepSalt))?{s:keepSalt}:{});
 const entryUrl=p=>(p==='overview'?'index':p)+'.html'+(href(p).includes('?')?href(p):'');
 for(const link of document.querySelectorAll('a[data-section]')){
   const active=link.dataset.section===navPage;
   link.href=entryUrl(link.dataset.section);
   link.classList.toggle('active',active);
   if(active)link.setAttribute('aria-current','page');else link.removeAttribute('aria-current');
 }
 const chapterLinks=document.querySelector('.nav-chapters');
 if(chapterLinks)chapterLinks.hidden=page!=='overview';
 const mobile=$('mobileNav');
 if(mobile){mobile.value=navPage;mobile.onchange=()=>{
   const choice=mobile.value;
   location.href=choice==='article'||choice==='supplement'?choice+'.html':entryUrl(choice);
 }}
 document.title=(sections.find(x=>x[0]===navPage)?.[1]||'Record')+' · Molecular qubit atlas';body('<p class="note" role="status">Opening '+h(navPage)+'…</p>');window.scrollTo(0,0);
 try{
   await pages[page](token);
   if(token===epoch && page!=='overview'){
     const chapters={structures:'design',orbitals:'design',packing:'design',campaign:'design',fold:'design',lifetimes:'lifetime',pairs:'mechanism',modes:'mechanism'};
     const part=chapters[page];
     const labels={design:'Chemical search',lifetime:'Lifetime crossover',mechanism:'Vibration pairs'};
     if(part)$('content').insertAdjacentHTML('afterbegin',alink(u('overview',{chapter:part,s:params.get('s'),sigma:params.get('sigma')}),'← Study / '+labels[part],'back-to-study'));
   }
 }catch(e){if(token===epoch){body('<h1>Unable to open this view</h1><p>'+h(e.message)+'</p>'+alink(u('files'),'Browse the file library'));console.error(e)}}
}
window.addEventListener('hashchange',route);route();
function scatterTable(t,host){
 const nums=t.cols.map((name,j)=>{let good=0,bad=0;for(const r of t.rows){const v=r[j];if(v==null||v==='')continue;if(Number.isFinite(Number(v)))good++;else bad++}return good>1&&bad===0?[j,name]:null}).filter(Boolean);
 if(nums.length<2)return;
 const d=document.createElement('details');d.className='rawplot';d.innerHTML='<summary>Plot numeric columns</summary><div class="toolbar">'+field('plotx','Horizontal axis',nums,nums[0][0])+field('ploty','Vertical axis',nums,nums[1][0])+'</div><canvas aria-label="Scatter plot of selected numeric columns" role="img"></canvas><p class="note chart-note"></p>';host.before(d);
 const canvas=d.querySelector('canvas'),note=d.querySelector('.chart-note');let points=[];
 function draw(){if(!d.open)return;const ix=+$('plotx').value,iy=+$('ploty').value,q=$('search').value.toLowerCase().trim();const rs=t.rows.filter(r=>r[ix]!==''&&r[iy]!==''&&(!q||r.join(' ').toLowerCase().includes(q)));const W=780,H=305,X=76,Y=15,w=676,ht=223;canvas.width=W*2;canvas.height=H*2;const ctx=canvas.getContext('2d');ctx.scale(2,2);ctx.fillStyle='#fff';ctx.fillRect(0,0,W,H);points=[];note.textContent=number(rs.length,0)+' plotted records. Select a point to read its values.';if(!rs.length)return;
 let x0=Infinity,x1=-Infinity,y0=Infinity,y1=-Infinity;for(const r of rs){x0=Math.min(x0,+r[ix]);x1=Math.max(x1,+r[ix]);y0=Math.min(y0,+r[iy]);y1=Math.max(y1,+r[iy])}if(x0===x1){x0-=.5;x1+=.5}if(y0===y1){y0-=.5;y1+=.5}
 ctx.font='12px Arial';ctx.strokeStyle='#e0e7ec';for(let i=0;i<5;i++){const a=i/4,yy=Y+ht*(1-a);ctx.beginPath();ctx.moveTo(X,yy);ctx.lineTo(X+w,yy);ctx.stroke();ctx.fillStyle='#14263d';ctx.textAlign='right';ctx.fillText(Number((y0+(y1-y0)*a).toPrecision(3)).toString(),X-7,yy+4);ctx.textAlign='center';ctx.fillText(Number((x0+(x1-x0)*a).toPrecision(3)).toString(),X+w*a,Y+ht+19)}
 ctx.fillText(t.cols[ix],X+w/2,H-13);ctx.save();ctx.translate(14,Y+ht/2);ctx.rotate(-Math.PI/2);ctx.fillText(t.cols[iy],0,0);ctx.restore();ctx.fillStyle=rs.length>500?'#397fa565':'#397fa5ce';for(const r of rs){const x=X+(+r[ix]-x0)*w/(x1-x0),y=Y+(y1-+r[iy])*ht/(y1-y0);ctx.beginPath();ctx.arc(x,y,rs.length>500?2.1:3.6,0,Math.PI*2);ctx.fill();points.push([x,y,r])}}
 canvas.onclick=e=>{if(!points.length)return;const box=canvas.getBoundingClientRect(),x=(e.clientX-box.left)*780/box.width,y=(e.clientY-box.top)*305/box.height;let best=null,dist=Infinity;for(const p of points){const d=(p[0]-x)**2+(p[1]-y)**2;if(d<dist){dist=d;best=p}}if(dist>225)return;const ix=+$('plotx').value,iy=+$('ploty').value;note.textContent=best[2][0]+' · '+t.cols[ix]+' = '+best[2][ix]+' · '+t.cols[iy]+' = '+best[2][iy]};
 d.ontoggle=draw;$('plotx').onchange=draw;$('ploty').onchange=draw;$('search').addEventListener('input',draw);
}
async function pairBreakdown(token,selection,base){
 const {s,cond,sig,sampling,coupling,set}=selection;
 const host=$('pairMore');if(!host)return;
 const opts=[['mismatch','Frequency mismatch'],['groups','Bloch-group pairs'],['marginal','Single-mode contributions']];host.innerHTML='<div class="toolbar">'+field('analysis','Rate breakdown',opts,val('analysis','mismatch'))+'</div><div id="breakdown"></div>';
 let seq=0;async function setView(){const serial=++seq;const which=$('analysis').value;const f=fileBy(s,{mismatch:/^mismatch_cumulative/,groups:/^top_bloch_group_pairs/,marginal:/^mode_marginals/}[which]);const rows=await records(f.id);if(epoch!==token||serial!==seq)return;const dest=$('breakdown');const a=rows.filter(r=>which==='marginal'?r.sampling===sampling&&r.coupling_set===coupling:r.condition_id===cond.condition_id);
 if(which==='mismatch'){
 const finite=a.filter(r=>Number.isFinite(+r.abs_mismatch_hi_cm1));const last=finite.at(-1);if(!last)return;
 const lim=Math.min(50,+last.abs_mismatch_hi_cm1),shown=finite.filter(r=>+r.abs_mismatch_hi_cm1<=lim);const x=z=>54+440*z/lim,y=z=>181-z*154;const coords=['54,181',...shown.map(r=>x(+r.abs_mismatch_hi_cm1)+','+y(+r.cumulative_fraction))];
 dest.innerHTML='<div class="columns"><div><h3>Cumulative share of relaxation</h3><svg class="plot" viewBox="0 0 528 232" role="img" aria-label="Cumulative rate share by maximum absolute frequency mismatch">'+[0,.25,.5,.75,1].map(t=>'<path d="M54 '+y(t)+'h440" stroke="#e4eaee"/><text text-anchor="end" x="47" y="'+(y(t)+4)+'">'+100*t+'%</text>').join('')+'<polyline points="'+coords.join(' ')+'" stroke="#9870bc" fill="none" stroke-width="3"/>'+[0,.25,.5,.75,1].map(t=>'<text x="'+x(t*lim)+'" y="203" text-anchor="middle">'+number(t*lim,1)+'</text>').join('')+'<text x="271" y="226" text-anchor="middle">Maximum |frequency mismatch| (cm⁻¹)</text></svg></div><div>'+tbl(['Mismatch up to','Cumulative rate'],[1,3,5,10,20,50].filter(z=>finite.some(r=>+r.abs_mismatch_hi_cm1===z)).map(z=>[z+' cm⁻¹',number(100*finite.find(r=>+r.abs_mismatch_hi_cm1===z).cumulative_fraction,2)+'%']))+'</div></div>';
 }else if(which==='groups'){
 dest.innerHTML='<p class="note">Degenerate standing-wave partners are combined by Bloch group. Select a frequency to inspect its representative mode.</p><div id="grouplist"></div>';
 paginate('grouplist',a,['Rank','First group','Second group','Rate (s⁻¹)','Share'],r=>[h(r.rank),alink(u('modes',{s,set,mode:r.representative_mode_1}),number(r.frequency_1_cm1,2)+' cm⁻¹')+'<br>'+h(r.bloch_group_1),alink(u('modes',{s,set,mode:r.representative_mode_2}),number(r.frequency_2_cm1,2)+' cm⁻¹')+'<br>'+h(r.bloch_group_2),number(r.rate_s_1,2),number(100*r.fraction_of_total,3)+'%'],{pageSize:10});
 }else{const aa='absorbed_s'+sig+'_s_1',ee='emitted_s'+sig+'_s_1';a.sort((r,v)=>(+v[aa]+ +v[ee])-(+r[aa]+ +r[ee]));dest.innerHTML='<p class="note">Ordered by the sum of the absorbed and emitted contributions at this linewidth.</p><div id="marginlist"></div>';paginate('marginlist',a,['Mode','Frequency (cm⁻¹)','Absorbed rate (s⁻¹)','Emitted rate (s⁻¹)'],r=>[alink(u('modes',{s,set,mode:r.mode_id}),h(modeLabel(r.mode_id))),number(r.frequency_cm1,2),number(r[aa],2),number(r[ee],2)],{pageSize:10})}
 dest.insertAdjacentHTML('beforeend','<p class="panel-caption">'+fileLink(f.id,'Inspect the complete source table')+'</p>');}
 $('analysis').onchange=()=>{saveListState({analysis:$('analysis').value});setView().catch(e=>{if(epoch===token)$('breakdown').textContent=e.message})};await setView();
}
async function fold(token){
 const rows=await records(byName['fold_scan_upper_dpi.tab'].id);if(token!==epoch)return;
 const measured=rows.find(r=>+r.fold_deg===15.4),series=rows.filter(r=>r!==measured).sort((a,b)=>a.fold_deg-b.fold_deg);
 const r=series.find(r=>+r.fold_deg===+val('angle',15))||series[0],source=byName['f'+String(r.fold_deg).padStart(2,'0')+'.xyz'];
 body(alink(u('structures',{s:'SEED'}),'← Parent structure','breadcrumb')+title('Parent vanadyl anion','Ligand fold scan','One ligand is folded in the parent embedding. Follow the change in its upper dπ ligand-field level across the deposited geometries.')+'<div class="toolbar">'+field('angle','Fold angle',series.map(x=>[x.fold_deg,x.fold_deg+'°']),r.fold_deg)+'</div><div class="grid">'+visual('One-ligand fold · '+h(r.fold_deg)+'°','Embedded parent anion')+'<aside class="side"><p class="eyebrow">Upper dπ level</p><div class="metric">'+number(r.upper_dpi_level_cm1,0)+'</div><p>cm⁻¹ · SA-CASSCF/NEVPT2</p>'+facts([['Parent crystal fold','15.4°'],['Parent level',number(measured.upper_dpi_level_cm1,0)+' cm⁻¹']])+download(source,'Download folded XYZ')+'</aside></div><section class="section"><h2>Calculated scan</h2>'+tbl(['One-ligand fold','Upper dπ level (cm⁻¹)','Shift from crystal reference (cm⁻¹)'],series.map(z=>[alink(u('fold',{angle:z.fold_deg}),z.fold_deg+'°'),number(z.upper_dpi_level_cm1,0),number(z.upper_dpi_level_cm1-measured.upper_dpi_level_cm1,0)]))+'</section>');
 bindFields({angle:'angle'});view3d(async()=>({raw:await chunk(source.id),format:'xyz'}));
}
