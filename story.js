'use strict';

const designCases = {
  R3_F: ['Fluorine', 'One fluorine warranted a second test', 'Fluorine at the para position gave a modest gain in the first calculation. Moving it one position around the ring removed its narrow-linewidth advantage. The agents kept the original site for the heavier halogens.'],
  R4_pCl: ['Chlorine', 'Chlorine left the ligand nearly flat', 'The nearest chlorine contact was to a sulfur on the outer ring. The ligand folded less than in the parent, and at broad linewidth the chlorine salt retained a longer calculated lifetime.'],
  R4_pBr: ['Bromine', 'Bromine pointed towards a metal-bound sulfur', 'The carbon–bromine bond pointed almost directly at a sulfur attached to vanadium. The ligand folded more strongly, and its calculated lifetime fell below the parent’s at broad linewidth. This result prompted the iodine forecast.'],
  R5_pI: ['Iodine', 'Iodine tested the forecast from bromine', 'Before calculating the packing, the agents forecast faster relaxation at broad linewidth. The folded iodine salt met that forecast. Its longer lifetime at narrow linewidth was unexpected.']
};
const studyMovies = {
  parent: {file:'SEED_G111_q0.0.0_b154_re.xyz', label:'Parent · 371.35 cm⁻¹', title:'The vibration that motivated the first edit', text:'Vanadium moves relative to the four coordinating sulfurs as the V=O bond tilts. This is one member of the targeted parent vibration family.', set:'gamma|main'},
  absorb: {file:'R5_pI_D322_q1.1.1_b58_cos.xyz', label:'Iodine · absorbed · 209.85 cm⁻¹', title:'Iodine pair · absorbed vibration', text:'First member of the highest-ranked ordered pair at a linewidth of 20 cm⁻¹. The view follows the vanadyl anion within the crystal mode.', set:'dense|main'},
  emit: {file:'R5_pI_D322_q1.1.0_b59_cos.xyz', label:'Iodine · emitted · 227.47 cm⁻¹', title:'Iodine pair · emitted vibration', text:'Second member of the same ordered pair. The two vibrations differ in frequency by 17.62 cm⁻¹.', set:'dense|main'}
};

let studyChartObserver;
async function studyStory(token) {
  $('content').replaceChildren($('study-template').content.cloneNode(true));
  const rows = A.lifetime.filter(row => row.sampling === 'dense');
  const widths = [...new Set(rows.map(row => +row.sigma_cm1))].sort((a,b)=>a-b);
  const get = (salt,w) => rows.find(r=>r.salt_id===salt && +r.sigma_cm1===w);
  const initial = new URLSearchParams(params);
  let selected = priority.includes(initial.get('s')) ? initial.get('s') : 'R5_pI';
  let designSalt = selected==='SEED' ? 'R5_pI' : selected;
  let width = widths.includes(+initial.get('sigma')) ? +initial.get('sigma') : 3;
  const thresholds = [1,3,5,10,20];
  let cutoff = thresholds.includes(+initial.get('cut')) ? +initial.get('cut') : 10;
  let currentMovie = Object.hasOwn(studyMovies,initial.get('motion')) ? initial.get('motion') : 'parent';
  let mismatch = null;
  let chapter = initial.get('chapter') || '';
  const reachable = ['workflow','benchmark','design','screen','lifetime','mechanism','outlook'];
  function remember() {
    const query = {s:selected, sigma:width, cut:cutoff, motion:currentMovie, chapter};
    for(const key of ['stage','round','control','screen'])if(initial.has(key))query[key]=initial.get(key);
    try { history.replaceState(null,'',u('overview',query)); }
    catch (error) { if(error.name!=='SecurityError')throw error; }
  }
  function saveEvidence(id,key,value){
    chapter=id;initial.set(key,value);remember();
  }
  function jump(id) {
    chapter = id;
    remember();
    const dest = id ? $(id) : document.querySelector('.story-motion');
    dest.scrollIntoView({block:'start',behavior:'auto'});
  }
  document.querySelectorAll('[data-chapter]').forEach(link=>link.onclick=e=>{
    if(e.metaKey || e.ctrlKey || e.shiftKey || e.altKey) return;
    e.preventDefault();jump(link.dataset.chapter);
  });
  $('study-mode').innerHTML=opts(Object.entries(studyMovies).map(([id,m])=>[id,m.label]),currentMovie);
  function movie(playRequested=false) {
    const m = studyMovies[currentMovie], source=byName[m.file];
    const key = 'movie_' + m.file.slice(0,-4);
    $('storyMovie').innerHTML=visual(m.title,'');
    $('movieCaption').innerHTML=m.text+' Displacements enlarged to 0.25 Å. '+
      alink(u('modes',{s:source.s, set:m.set, mode:source.mode}),'Mode data →');
    $('study-mode').value=currentMovie;
    return view3d(async()=>({raw:await chunk(key),frames:true,aligned:true}),{movieFallback:key,playRequested});
  }
  $('study-mode').onchange=e=>{currentMovie=e.target.value;chapter='';remember();movie()};
  document.querySelectorAll('[data-watch]').forEach(b=>b.onclick=()=>{
    currentMovie=b.dataset.watch; jump('');movie(true);
  });
  const shapes={SEED:'<circle r="4"/>',R3_F:'<path d="M0 -5 5 4H-5Z"/>',R4_pCl:'<rect x="-4" y="-4" width="8" height="8"/>',R4_pBr:'<path d="M0 5 5 -4H-5Z"/>',R5_pI:'<path d="M0 -5 5 0 0 5 -5 0Z"/>'};
  const saltName=s=>s==='SEED'?'Parent':designCases[s][0];
  const swatch=s=>'<svg aria-hidden="true" viewBox="-6 -6 12 12" width="12" height="12" fill="'+seriesColor(s)+'">'+shapes[s]+'</svg>';
  function chooseSalt(s){
    selected=s;
    if(s!=='SEED')designSalt=s;
    paintChoices();paintLifetime();remember();
  }
  for(const id of ['designOptions','lifetimeOptions']){
    const salts=id==='designOptions'?Object.keys(designCases):priority;
    $(id).innerHTML=salts.map(s=>'<button type="button" data-choice="'+s+'">'+swatch(s)+saltName(s)+'</button>').join('');
    $(id).addEventListener('click',e=>{
      const b=e.target.closest('[data-choice]'); if(!b) return;
      chapter=id==='designOptions'?'design':'lifetime';chooseSalt(b.dataset.choice);
    });
  }
  function paintChoices() {
    const m=A.models.find(x=>x.salt_id===designSalt), [name,head,copy]=designCases[designSalt];
    for(const [id,salt] of [['designOptions',designSalt],['lifetimeOptions',selected]])
      $(id).querySelectorAll('[data-choice]').forEach(b=>b.setAttribute('aria-pressed',b.dataset.choice===salt));
    $('roundLabel').textContent='Round '+m.round+' · '+name;
    $('designTitle').textContent=head;
    $('designText').innerHTML=chem(copy);
    for (const [id,kind] of [['designCation','cation'],['designAnion','anion']]) {
      $(id).src='plates/'+designSalt+'_'+kind+'.png';
      $(id).alt=name+' salt, '+(kind==='cation'?'substituted counterion':'vanadyl anion')+' in the manuscript orientation';
    }
    $('cationKey').innerHTML=legend(PLATES[designSalt+'_cation']);
    $('anionKey').innerHTML=legend(PLATES[designSalt+'_anion']);
    $('foldLabel').textContent=number(m.max_fold_deg,1)+'° largest fold';
    $('designLinks').innerHTML=alink(u('structures',{s:designSalt,k:'crystal',view:'3d'}),'Rotate the crystal →')+
      alink(u('orbitals',{s:designSalt,i:0}),'See spin density →')+alink(u('campaign'),'Campaign record →');
  }
  $('studyWidth').max=widths.length-1;
  $('mechanismWidth').innerHTML=opts(widths.map(w=>[w,w+' cm⁻¹']),width);
  $('pairCut').innerHTML=opts(thresholds.map(t=>[t,t+' cm⁻¹']),cutoff);
  function setWidth(w,section='lifetime') {
    if(!widths.includes(w))return;
    width=w;chapter=section;paintLifetime();paintMechanism();remember();
  }
  $('studyWidth').oninput=e=>setWidth(widths[+e.target.value]);
  $('mechanismWidth').onchange=e=>setWidth(+e.target.value,'mechanism');
  $('pairCut').onchange=e=>{cutoff=+e.target.value;chapter='mechanism';paintMechanism();remember()};
  const left=44,top=23,bottom=216;
  let right=414;
  const x=w=>left+(right-left)*(w-widths[0])/(widths.at(-1)-widths[0]);
  const y=r=>bottom-(bottom-top)*(r-.40)/(1.61-.40);
  const label=s=>s==='SEED'?'Parent':'<tspan font-style="italic">para</tspan>'+names[s].slice(4);
  $('lifeSources').innerHTML=fileLink(byName['t1_vs_sigma_paper.tab'].id,'Open the deposited lifetime table')+
    alink('article.html#fig-5','Figure 5 in the manuscript');
  function paintLifetime() {
    right=$('lifePlot').clientWidth<440?290:414;
    const current=get(selected,width), parent=get('SEED',width);
    const w=+current.T1_over_seed, pc=100*(w-1);
    const curves=priority.filter(s=>s!==selected).concat(selected).map(s=>{
      const points=widths.map(v=>[x(v),y(+get(s,v).T1_over_seed)]);
      const color=seriesColor(s),dash=s==='SEED'?' stroke-dasharray="4 3"':'';
      return '<g data-series="'+s+'" fill="'+color+'"><polyline fill="none" stroke="'+color+'" stroke-width="'+(s===selected?2.7:1.8)+'"'+dash+' points="'+points.map(p=>p.join(',')).join(' ')+'"/>'+
        points.map(([px,py])=>'<g transform="translate('+px+' '+py+')" stroke="white" stroke-width=".6">'+shapes[s]+'</g>').join('')+'</g>';
    }).join('');
    const ticks=[.5,.75,1,1.25,1.5], xTicks=[2,5,10,15,20,30];
    const axes='<path d="M'+left+' '+top+'V'+bottom+'H'+right+'" class="life-axis"/>'+
      ticks.map(t=>'<path d="M'+left+' '+y(t)+'h-4" class="life-axis"/><text text-anchor="end" x="'+(left-7)+'" y="'+(y(t)+4)+'">'+t.toFixed(2)+'×</text>').join('')+
      xTicks.map(v=>'<path d="M'+x(v)+' '+bottom+'v4" class="life-axis"/><text x="'+x(v)+'" y="235" text-anchor="middle">'+v+'</text>').join('');
    const endpointLabels=priority.map(s=>{
      const offset=s==='SEED'?3:s==='R4_pCl'?-2:0;
      return '<text x="'+(right+8)+'" y="'+(y(+get(s,widths.at(-1)).T1_over_seed)+4+offset)+'" data-label="'+s+'">'+label(s)+'</text>';
    }).join('');
    $('lifePlot').innerHTML='<svg class="data-svg" viewBox="0 0 '+(right+69)+' 263" role="img" aria-label="Figure 5a. Spin lifetime relative to the parent versus vibrational linewidth for the parent and four halogen substitutions.">'+
      '<text x="'+left+'" y="13">Spin lifetime relative to parent</text>'+axes+
      '<path d="M'+left+' '+y(1.2)+'H'+right+'" class="life-threshold"/><text text-anchor="end" x="'+right+'" y="'+(y(1.2)-5)+'">20% longer</text>'+
      '<path d="M'+x(width)+' '+top+'V'+bottom+'" class="cursor-line"/>'+curves+
      '<circle cx="'+x(width)+'" cy="'+y(w)+'" r="7.5" fill="none" stroke="'+seriesColor(selected)+'" stroke-width="1.6"/>'+endpointLabels+
      '<text x="'+((left+right)/2)+'" y="257" text-anchor="middle">Vibrational linewidth, σ (cm⁻¹)</text></svg>';
    $('widthLabel').textContent=width+' cm⁻¹';
    $('studyWidth').value=widths.indexOf(width);
    $('studyWidth').setAttribute('aria-valuetext',width+' inverse centimetres, '+saltName(selected)+', '+number(w,3)+' times the parent lifetime');
    $('mechanismWidth').value=width;
    $('readoutSalt').textContent=selected==='SEED'?'Parent reference':saltName(selected)+' versus parent';
    $('lifeRatio').textContent=number(w,2)+'×';
    $('lifeComparison').textContent=selected==='SEED'?number(parent.T1_us,2)+' µs in the parent crystal at this linewidth.':number(current.T1_us,2)+' µs versus '+number(parent.T1_us,2)+' µs for the parent. The calculated lifetime is '+number(Math.abs(pc),1)+'% '+(pc>=0?'longer':'shorter')+'.';
    $('lifeMore').href=u('lifetimes',{s:selected,sampling:'dense',sigma:width});
    $('lifeTableWidth').textContent=width+' cm⁻¹';
    const ranked=priority.map(s=>get(s,width)).sort((a,b)=>+b.T1_us- +a.T1_us);
    $('lifeTable').innerHTML=tbl(['Crystal','Lifetime (µs)','Relative to parent'],ranked.map(r=>[
      swatch(r.salt_id)+' '+(r.salt_id==='SEED'?'Parent':chem(names[r.salt_id])),h(r.T1_us),h(r.T1_over_seed)+'×']));
  }
  // Translate to SVG units, including any padding from preserveAspectRatio.
  function pickPosition(e) {
    const endpoint=e.target.closest('[data-label]');
    if(endpoint && e.type==='click'){chapter='lifetime';chooseSalt(endpoint.dataset.label);return;}
    const svg=$('lifePlot').firstElementChild;
    const point=new DOMPoint(e.clientX,e.clientY).matrixTransform(svg.getScreenCTM().inverse());
    if(point.x<left-6 || point.x>right+6 || point.y<top-6 || point.y>bottom+6)return;
    const best=widths.reduce((a,b)=>Math.abs(point.x-x(a))<=Math.abs(point.x-x(b))?a:b);
    if(e.type==='click'){
      const distance=s=>Math.hypot(point.x-x(best),point.y-y(+get(s,best).T1_over_seed));
      const nearest=priority.reduce((a,b)=>distance(a)<=distance(b)?a:b,selected);
      if(nearest!==selected && distance(nearest)<=10){
        width=best;chapter='lifetime';chooseSalt(nearest);paintMechanism();return;
      }
    }
    if(best!==width)setWidth(best);
  }
  $('lifePlot').onclick=pickPosition;
  $('lifePlot').onpointermove=e=>{if(e.pointerType==='mouse')pickPosition(e)};
  function paintMechanism() {
    if(!mismatch)return;
    const counts=['SEED','R5_pI'].map((salt,i)=>{
      const cond=A.conditions.find(c=>c.condition_id===salt+'|dense|main|s'+width);
      const bin=mismatch[i].find(r=>r.condition_id===cond.condition_id&&+r.abs_mismatch_hi_cm1===cutoff);
      const total=+cond.rate_total_s_1, near=total*(+bin.cumulative_fraction);
      return [near,total-near,total];
    });
    const delta=counts[1].map((d,i)=>(d-counts[0][i])/1000);
    const limit=Math.ceil(Math.max(...delta.map(Math.abs))/25)*25||25;
    const x0=317, dx=176/limit;
    const labels=['Within '+cutoff+' cm⁻¹','Above '+cutoff+' cm⁻¹','All pairs'];
    const colors=['#397fa5','#b08b20','#9870bc'];
    const signed=n=>(n>0?'+':n<0?'−':'')+number(Math.abs(n),1);
    const bars=delta.map((d,i)=>{
      const yy=44+i*41, length=Math.abs(d)*dx;
      return '<text x="7" y="'+(yy+4)+'">'+labels[i]+'</text><rect x="'+(d<0?x0-length:x0)+'" y="'+(yy-9)+'" width="'+length+'" height="18" fill="'+colors[i]+'"><title>'+labels[i]+': '+signed(d)+' thousand per second</title></rect>';
    }).join('');
    $('mechanismPlot').innerHTML='<svg class="data-svg" viewBox="0 0 535 192" role="img" aria-label="'+h(labels.map((t,i)=>t+' '+signed(delta[i])+' thousand per second').join(', '))+'">'+
      '<path d="M'+(x0-176)+' 23v118 M'+(x0+176)+' 23v118" class="grid-line"/>'+bars+'<path d="M'+x0+' 19v125" stroke="#65758a"/>'+
      [-limit,0,limit].map(d=>'<text text-anchor="middle" x="'+(x0+d*dx)+'" y="159">'+(d>0?'+':'')+d+'</text>').join('')+
      '<text text-anchor="middle" x="318" y="184">Rate difference (10³ s⁻¹)</text></svg>';
    $('rateChange').textContent=signed(delta[2])+' × 10³ s⁻¹';
    $('rateExplanation').textContent='At σ = '+width+' cm⁻¹, pairs within '+cutoff+' cm⁻¹ contribute '+signed(delta[0])+', and pairs farther apart contribute '+signed(delta[1])+' thousand s⁻¹ to the difference.';
    $('pairsMore').href=u('pairs',{s:'R5_pI',set:'dense|main',sigma:width});
  }
  $('studySources').innerHTML=alink(u('figures'),'All 14 paper figures →')+alink(u('files'),'Browse 1,568 source files →')+
    alink('https://doi.org/10.5683/SP4/SG6QHU','Borealis dataset ↗');
  studyEvidence(initial,saveEvidence);paintChoices();paintLifetime();
  studyChartObserver=new ResizeObserver(([entry])=>{
    if(epoch===token && (entry.contentRect.width<440)!==(right===290))paintLifetime();
  });
  studyChartObserver.observe($('lifePlot'));
  const startMovie=movie();
  const extraPanels=[['validation_controls.tab',studyControls,'controlValues'],['flat_ligand_screen.tab',studyScreen,'screenRows']];
  const extras=extraPanels.map(async ([name,render,id])=>{
    try {
      const table=await records(byName[name].id);
      if(epoch===token)render(table,initial,saveEvidence);
    } catch(error) {
      if(epoch===token)$(id).innerHTML='<p>Open the deposited table to read these results. '+fileLink(byName[name].id,'Source table')+'</p>';
    }
  });
  try {
    mismatch=await Promise.all(['SEED','R5_pI'].map(s=>records(fileBy(s,/^mismatch_cumulative/).id)));
    if(epoch!==token)return;
    paintMechanism();
  } catch(error) {
    if(epoch===token)$('mechanismPlot').innerHTML='<p>The rate plot could not load. '+alink(u('figures',{fig:'06_pair_mechanism'}),'Open Figure 6')+'</p>';
  }
  await Promise.all([startMovie,...extras]);
  if(epoch===token && chapter===initial.get('chapter') && reachable.includes(chapter)){
    $(chapter).scrollIntoView({block:'start'});
    if(chapter==='lifetime' && [document.body,$('content')].includes(document.activeElement))
      $(chapter).querySelector('h2').focus({preventScroll:true});
  }
}

// Each link opens the particular forecast, structure, or calculation behind a decision.
function studyEvidence(initial,save) {
  const figure = (stem,label)=>alink(u('figures',{fig:stem}),label);
  const source = (filename,label)=>fileLink(byName[filename].id,label);
  const stages = [
    ['Forecast the change','The discovery agent recorded a prediction before jobs began. A hypothesis agent proposed mechanisms, and a literature specialist searched for relevant structures and prior work. The investigator approved the scope and stopping criteria.',source('round5_hypotheses_ORIGINAL.md','Read the original iodine forecast')],
    ['Build the crystal','El Agente Estructural built the starting ions. CLARI sampled possible packings, and UMA relaxed the candidates and ranked them by estimated free energy at 300 K. Selected packings advanced to periodic DFT.',alink(u('packing',{s:'R5_pI'}),'Inspect iodine packing candidates')],
    ['Calculate the response','Periodic DFT in CP2K 2024.2 supplied the crystal vibrations. Quntur used multireference calculations in ORCA 6.0 to find how each displacement changed the electronic states of the vanadyl ion.',alink(u('orbitals',{s:'R5_pI',i:0}),'Inspect the iodine salt’s spin density')+source('pipeline_stages.tab','Calculation settings')],
    ['Check the prediction','Cuántico formulated the two-phonon relaxation model. La Agente Teórica checked its algebra and physical limits. A separate validator recomputed the lifetime from the submitted modes and couplings, and the discovery agent used the result to choose the next test.',source('judge_receipt_R5_pI_rcpt-f0670a4fa30c.json','Open the signed iodine result')+alink('article.html#methods','Relaxation equations')]
  ];
  const flow=$('workflowSteps'), evidence=$('workflowEvidence');
  flow.innerHTML=stages.map(([label],i)=>'<button type="button" data-step="'+i+'">'+h(label)+'</button>').join('');
  function stage(i){
    flow.querySelectorAll('button').forEach((b,n)=>b.setAttribute('aria-pressed',n===i));
    const [label,text,links]=stages[i];
    evidence.innerHTML='<h3>'+h(label)+'</h3><p>'+h(text)+'</p><div class="source-links">'+links+'</div>';
  }
  const stageKeys=['forecast','pack','couplings','validate'];
  flow.onclick=e=>{const b=e.target.closest('button');if(b){const i=+b.dataset.step;stage(i);save('workflow','stage',stageKeys[i])}};
  stage(Math.max(0,stageKeys.indexOf(initial.get('stage'))));
  const rounds=[
    ['1 · Edit the ligands','Would reducing the target motion slow relaxation?','Replacing a thione sulfur with oxygen weakened the targeted pathway. Other vibrations gained enough weight to shorten the lifetime. The agents moved the search to the ions around the vanadyl complex. A separate molybdenyl-host control isolated the effect of a neighbouring spin-bearing ion.',figure('S2_chemical_series','Ligand edits and host control')+alink(u('lifetimes',{s:'R1_DMID_m1',sigma:7}),'Ligand-edit lifetime')],
    ['2 · Replace the whole counterion','Could a different counterion restrain the ligands?','Tetraethylammonium changed the close contacts. Tetraphenylarsonium kept the phenyl rings while replacing phosphorus with arsenic. Both predicted crystals folded a ligand and lost lifetime at broad linewidth. The next designs changed just one ring site.',alink(u('structures',{s:'R2_NEt4',k:'crystal'}),'Tetraethylammonium crystal')+alink(u('structures',{s:'R2_AsPh4',k:'crystal'}),'Tetraphenylarsonium crystal')],
    ['3 · Test fluorine and cyano','Which single-site edit should the team pursue?','The para-cyano salt relaxed faster at a zone-centre linewidth of 10 cm⁻¹. Fluorine gave a modest gain there even though the modes expected to explain it contributed more strongly. The next round separated the effects of ring position and halogen identity.',alink(u('lifetimes',{s:'R3_CN',sampling:'gamma',sigma:10}),'Cyano lifetime')+alink(u('lifetimes',{s:'R3_F',sampling:'gamma',sigma:10}),'Fluorine lifetime')],
    ['4 · Compare position and halogen','Could a fold help explain faster relaxation?','Moving fluorine to the meta position removed its narrow-linewidth advantage. Chlorine lay closest to an outer-ring sulfur, whereas bromine pointed towards a vanadium-bound sulfur. A controlled bend in the parent lowered an electronic excitation at large folds. Swapping geometries and fields showed that both affected the excitation energy in the chlorine salt.',figure('03_campaign','Halogen contacts and field controls')+alink(u('fold',{angle:35}),'Rotate the controlled bend')],
    ['5 · Test the iodine forecast','Would iodine reproduce the bromine result?','Iodine folded by 39.6° and relaxed faster at broad linewidth, as forecast. Its narrow-linewidth gain was unexpected. The two multiply chlorinated counterions also exceeded their 20° fold threshold. Both stopped before phonons, so their lifetimes remain unknown.',source('round5_hypotheses_ORIGINAL.md','Preregistered predictions')+source('judge_receipt_R5_pI_rcpt-f0670a4fa30c.json','Validator result')+figure('04_fold','Iodine and stopped chlorine designs')],
    ['6 · Test the flatter candidates','Would selecting flatter packings preserve the lifetime?','The parallel screen selected meta-bromo and para-ethynyl counterions. Both passed the electronic-energy test for continuing to a lifetime calculation. Their lifetimes at 20 cm⁻¹ fell below the parent’s in both the zone-centre and matched-grid comparisons.',figure('S5_packing_screen','Screen outcomes')+alink('supplement.html#table-s10','Forecasts and outcomes')]
  ];
  const select=$('decisionRound');
  const round=Number(initial.get('round'));
  select.innerHTML=opts(rounds.map(([t],i)=>[i,t]),Number.isInteger(round)&&round>=1&&round<=rounds.length?round-1:0);
  function decision(){
    const [,head,copy,links]=rounds[+select.value];
    $('decisionDetail').innerHTML='<h3>'+h(head)+'</h3><p>'+chem(copy)+'</p><div class="source-links">'+links+figure('02_round_path','All six rounds in Figure 2')+'</div>';
  }
  select.onchange=()=>{decision();save('design','round',String(+select.value+1))};decision();
  $('benchmarkAtoms').innerHTML=legend(PLATES.SEED_anion);
  $('controlLinks').innerHTML=source('validation_controls.tab','Deposited control values')+alink('supplement.html#table-s1','Supplementary Table S1');
  $('screenLinks').innerHTML=source('flat_ligand_screen.tab','All 11 fold estimates')+source('uma_vs_dft_fold_calibration.tab','UMA–DFT calibration')+figure('S5_packing_screen','Packing screen in Figure S5');
}

function studyControls(rows,initial,save) {
  const select=$('controlCase');
  const label=r=>r.control.startsWith('(PPh4)')?'Parent salt, blind · '+r.measurement_T_K+' K':r.control.includes('CuOEP')?'Copper octaethylporphyrin, blind · 30–300 K':'Vanadyl phthalocyanine · '+r.measurement_T_K+' K';
  const parent=rows.findIndex(r=>r.control.startsWith('(PPh4)'));
  const key=r=>r.control.startsWith('(PPh4)')?'parent':r.control.includes('CuOEP')?'cuoep':'vopc-'+r.measurement_T_K;
  const chosen=rows.findIndex(r=>key(r)===initial.get('control'));
  select.innerHTML=opts(rows.map((r,i)=>[i,label(r)]),chosen<0?parent:chosen);
  function show(){
    const r=rows[+select.value];
    if(!r.T1_computed){
      $('controlValues').innerHTML='<p>The blind copper test covered 18 temperatures between 30 and 300 K. Calculated and measured lifetimes agreed within factors of 1.1–1.8. The deposited summary reports that range across temperatures.</p>';
      return;
    }
    const unit=r.unit==='us'?'µs':r.unit, top=Math.max(+r.T1_computed,+r.T1_measured);
    const bar=(name,value,color)=>'<div class="control-bar"><span>'+name+'</span><div><i style="width:'+100*value/top+'%;background:'+color+'"></i></div><strong>'+number(value,3)+' '+h(unit)+'</strong></div>';
    $('controlValues').innerHTML=bar('Calculated',+r.T1_computed,'#397fa5')+bar('Measured',+r.T1_measured,'#9870bc')+
      '<p>'+(r.control.startsWith('(PPh4)')?'Experiment used a magnetically diluted sample. The blind value is the original benchmark. The later linewidth curves recalculate the parent at each plotted condition.':'Vanadyl phthalocyanine was diluted in titanyl phthalocyanine. This temperature series checked the magnitude and temperature dependence of the relaxation model.')+'</p>';
  }
  select.onchange=()=>{show();save('benchmark','control',key(rows[+select.value]))};show();
}

function studyScreen(rows,initial,save) {
  const funnels={'ortho-Br':'S_2Br','ortho-Cl':'S_2Cl','ortho-F':'S_2F','2-naphthyl':'S_2Naph','meta-Br':'S_3Br','meta-Cl':'S_3Cl','para-ethynyl':'S_4CCH','para-NO2':'S_4NO2','para-phenyl':'S_4Ph','PPN+ counterion':'S_PPN','para-Cl on As core':'S_pClAs'};
  const ordered=rows.slice().sort((a,b)=>+a.UMA_max_fold_deg- +b.UMA_max_fold_deg);
  const group=$('screenRows'),result=$('screenOutcome');
  group.innerHTML='<div class="fold-scale"><span>Lowest-energy packing</span><div><span>0°</span><span>24° cutoff</span><span>50°</span></div></div>'+
    ordered.map((r,i)=>'<button class="fold-row" data-screen="'+i+'" type="button" aria-label="'+h(r.cation+', '+r.UMA_max_fold_deg+' degrees')+'"><span>'+chem(r.cation)+'</span><span class="fold-track"><i style="width:'+(2*+r.UMA_max_fold_deg)+'%;background:'+(r.screen_verdict_cut_24deg==='flat'?'#397fa5':'#80919c')+'"></i></span><b>'+number(r.UMA_max_fold_deg,1)+'°</b></button>').join('');
  function choose(i){
    group.querySelectorAll('button').forEach((button,n)=>button.setAttribute('aria-pressed',i===n));
    const r=ordered[i], fund=A.funnels.find(k=>k.salt_id===funnels[r.cation]),model=A.models.find(m=>m.salt_id===fund?.campaign_salt_alias);
    const packing=alink(u('packing',{s:fund.salt_id}),'Inspect packing candidates');
    let detail;
    if(model){
      const get=w=>A.lifetime.find(t=>t.salt_id===model.salt_id&&t.sampling==='dense'&&+t.sigma_cm1===w);
      detail='<p>DFT gave a '+number(model.max_fold_deg,1)+'° largest fold and an upper dπ excitation of '+number(model.dd3_upper_dpi_cm1,0)+' cm⁻¹. The salt advanced to a lifetime calculation.</p>'+
        '<div class="screen-ratios">'+[10,20].map(w=>'<span><strong>'+number(get(w).T1_over_seed,3)+'×</strong>parent at '+w+' cm⁻¹</span>').join('')+'</div><p class="note">Matched phonon grids, 300 K, 0.345 T.</p>'+
        '<div class="source-links">'+packing+alink(u('lifetimes',{s:model.salt_id,sigma:20}),'Compare its lifetime')+'</div>';
    }else{
      detail='<p>The '+number(r.UMA_max_fold_deg,1)+'° estimated fold exceeded the 24° selection threshold. This counterion stopped at the packing screen.</p><div class="source-links">'+packing+'</div>';
    }
    result.innerHTML='<p class="round-label">'+(model?'Selected for refinement':'Screened out')+'</p><h3>'+chem(r.cation)+'</h3>'+detail;
  }
  group.onclick=e=>{const b=e.target.closest('button');if(b){const i=+b.dataset.screen;choose(i);save('screen','screen',funnels[ordered[i].cation])}};
  choose(Math.max(0,ordered.findIndex(r=>funnels[r.cation]===initial.get('screen'))));
}
