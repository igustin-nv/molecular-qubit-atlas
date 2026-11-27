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

async function studyStory(token) {
  $('content').replaceChildren($('study-template').content.cloneNode(true));
  const rows = A.lifetime.filter(row => row.sampling === 'dense');
  const widths = [...new Set(rows.map(row => +row.sigma_cm1))].sort((a,b)=>a-b);
  const get = (salt,w) => rows.find(r=>r.salt_id===salt && +r.sigma_cm1===w);
  const initial = new URLSearchParams(params);
  let selected = Object.hasOwn(designCases,initial.get('s')) ? initial.get('s') : 'R5_pI';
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
  const buttons = () => Object.entries(designCases).map(([k,v])=>
    '<button type="button" data-choice="'+k+'" aria-pressed="'+(k===selected)+'"><i style="background:'+seriesColor(k)+'"></i>'+h(v[0])+'</button>').join('');
  for(const id of ['designOptions','lifetimeOptions']){
    $(id).innerHTML=buttons();
    $(id).addEventListener('click',e=>{
      const b=e.target.closest('[data-choice]'); if(!b) return;
      selected=b.dataset.choice;chapter=id==='designOptions'?'design':'lifetime';paintChoices();paintLifetime();remember();
    });
  }
  function paintChoices() {
    const m=A.models.find(x=>x.salt_id===selected), [name,head,copy]=designCases[selected];
    document.querySelectorAll('[data-choice]').forEach(b=>b.setAttribute('aria-pressed',b.dataset.choice===selected));
    $('roundLabel').textContent='Round '+m.round+' · '+name;
    $('designTitle').textContent=head;
    $('designText').innerHTML=chem(copy);
    for (const [id,kind] of [['designCation','cation'],['designAnion','anion']]) {
      $(id).src='plates/'+selected+'_'+kind+'.png';
      $(id).alt=name+' salt, '+(kind==='cation'?'substituted counterion':'vanadyl anion')+' in the manuscript orientation';
    }
    $('cationKey').innerHTML=legend(PLATES[selected+'_cation']);
    $('anionKey').innerHTML=legend(PLATES[selected+'_anion']);
    $('foldLabel').textContent=number(m.max_fold_deg,1)+'° largest fold';
    $('designLinks').innerHTML=alink(u('structures',{s:selected,k:'crystal',view:'3d'}),'Rotate the crystal →')+
      alink(u('orbitals',{s:selected,i:0}),'See spin density →')+alink(u('campaign'),'Campaign record →');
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
  const x=w=>49+(w-widths[0])/(widths.at(-1)-widths[0])*466;
  const y=r=>191-(r-.25)/1.5*159;
  function paintLifetime() {
    const current=get(selected,width), parent=get('SEED',width);
    const w=+current.T1_over_seed, pc=100*(w-1);
    const yTicks=[.25,.5,.75,1,1.25,1.5,1.75];
    const curves=priority.filter(s=>s!=='SEED'&&s!==selected).concat(selected).map(s=>{
      const is=s===selected, color=seriesColor(s);
      return '<g opacity="'+(is?1:.48)+'"><polyline points="'+widths.map(v=>x(v)+','+y(+get(s,v).T1_over_seed)).join(' ')+'" fill="none" stroke="'+color+'" stroke-width="'+(is?3.5:1.8)+'"/>'+
        widths.map(v=>'<circle cx="'+x(v)+'" cy="'+y(+get(s,v).T1_over_seed)+'" r="'+(is?3.7:2.4)+'" fill="'+color+'"/>').join('')+'</g>';
    }).join('');
    $('lifePlot').innerHTML='<svg class="data-svg" viewBox="0 0 545 240" role="img" aria-label="Calculated spin lifetime relative to the parent versus linewidth"><text x="49" y="15">Lifetime relative to parent</text>'+
      yTicks.map(t=>'<path d="M49 '+y(t)+'H515" class="'+(t===1?'parent-line':'grid-line')+'"/><text text-anchor="end" x="41" y="'+(y(t)+4)+'">'+number(t,2)+'×</text>').join('')+curves+
      '<path d="M'+x(width)+' 26 V195" class="cursor-line"/><circle cx="'+x(width)+'" cy="'+y(w)+'" r="6.5" fill="'+seriesColor(selected)+'" stroke="white" stroke-width="2"/>'+
      widths.map(v=>'<path d="M'+x(v)+' 191v5" stroke="#65758a"/>'+('<text x="'+(x(v)+(v===2?-3:v===3?2:0))+'" y="212" text-anchor="middle">'+v+'</text>')).join('')+
      '<text x="284" y="234" text-anchor="middle">Phonon-pair linewidth σ (cm⁻¹)</text></svg>';
    $('widthLabel').textContent=width+' cm⁻¹';
    $('studyWidth').value=widths.indexOf(width);$('studyWidth').setAttribute('aria-valuetext',width+' inverse centimetres');
    $('mechanismWidth').value=width;
    $('readoutSalt').textContent=designCases[selected][0]+' versus parent';
    $('lifeRatio').textContent=number(w,2)+'×';
    $('lifeComparison').textContent=number(current.T1_us,2)+' µs versus '+number(parent.T1_us,2)+' µs for the parent. The calculated lifetime is '+number(Math.abs(pc),1)+'% '+(pc>=0?'longer':'shorter')+'.';
    $('lifeMore').href=u('lifetimes',{s:selected,sampling:'dense',sigma:width});
  }
  // Translate to SVG units, including any padding from preserveAspectRatio.
  function pickPosition(e) {
    const svg=$('lifePlot').firstElementChild;
    const point=new DOMPoint(e.clientX,e.clientY).matrixTransform(svg.getScreenCTM().inverse());
    if(point.x<40 || point.x>527 || point.y<18 || point.y>207)return;
    const best=widths.reduce((a,b)=>Math.abs(point.x-x(a))<=Math.abs(point.x-x(b))?a:b);
    if(best!==width)setWidth(best);
  }
  $('lifePlot').onpointerdown=pickPosition;
  $('lifePlot').onpointermove=e=>{if(e.pointerType==='mouse'||e.buttons===1)pickPosition(e)};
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
  if(epoch===token && reachable.includes(initial.get('chapter')))$(initial.get('chapter')).scrollIntoView({block:'start'});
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
