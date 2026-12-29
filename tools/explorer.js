'use strict';
const el = id => document.getElementById(id);
const models = JSON.parse(el('data').textContent);
const values = Object.values(models);
const selects = ['i','j','k'].map(el);
const sub = x => String(x).replace(/\d/g, i => '₀₁₂₃₄₅₆₇₈₉'[i]);
const fmt = (x, places=8) => Number(x).toFixed(places);
const norm = s => s.normalize('NFKC').toLowerCase().replace(/[−–]/g,'-').replace(/[′’]/g,"'").replace(/[\s{}]/g,'');
const aliases = new Map(values.map(m=>[m, new Map(m.ends.flatMap(r=>
  [r.boundary,r.legacy_label].map(id=>[norm(id),r.boundary])))]));
const symmetry = {'none_seen':'None detected', 'Rep(S3)?':'Rep(S₃)', 'Z2':'ℤ₂', 'S3':'S₃', 'SO(3)_7':'SO(3)₇'};
const position = {'pair+':'Pair +','pair-':'Pair −', 'dual':'Fixed (dual)', 'fixed':'Fixed','1':'Generator'};
const hints = {
 T1:'Six even and five odd scalars. Some zeros are imposed by the proposed duality rules.',
 T2:'All 13 fitted self-couplings are nonzero. The disk and sphere comparisons use a separate sign convention.',
 T3:'Rank 9 is the only singlet of the proposed SO(3)₇ lines.',
 T4:'Seven projected twists replace the five odd fields of T₅. Compare C₂₂₂ here with C₁₁₁ in T₅.',
 T5:'Eight invariant fields are shared with T₄. Compare C₁₁₁ here with C₂₂₂ in T₄.'
};
let model = values[0], view='Boundaries', selected, rank=1, chi='36', exportRows=[];

function node(tag, text, cls) {
  const n = document.createElement(tag);
  if (text !== undefined) n.textContent = text;
  if (cls) n.className = cls;
  return n;
}
function button(text, fn, active, cls) {
  const b = node('button', text, cls);
  if (active !== undefined) b.setAttribute('aria-pressed',String(active));
  b.onclick = fn;
  return b;
}
function optionList(select, options, value) {
  select.replaceChildren(...options.map(([id,text])=>new Option(text,id)));
  select.value=value;
}
function label(id) {
  const match = /^A(\d\d)(\+|-|_0)$/.exec(id);
  return match ? 'A'+sub(+match[1])+({'+':'⁺','-':'⁻','_0':'⁰'})[match[2]] : id;
}
function endButton(m, r) {
  const b = button(label(r.boundary),()=>selectEnd(m, r),undefined,'link math');
  b.title = m.theory+' · '+r.boundary;
  b.setAttribute('aria-label',b.title);
  return b;
}
function sidebar() {
  const term=norm(el('find').value);
  let group='';
  el('choices').replaceChildren();
  for (const m of values) {
    if (term && ![m.theory,m.source_id,m.companion_key,m.brane_key,m.c_fit].some(x=>norm(x).includes(term))) continue;
    const b = button('',()=>choose(m),model===m,group!==m.family?'new':'');
    b.append(node('span',m.name),node('span',fmt(m.c_fit,6)),node('span',fmt(m.scalar_gap,6)));
    b.setAttribute('aria-label',m.theory+' · c = '+m.c_fit+' · source '+m.source_id);
    b.title=m.theory+' · source '+m.source_id+(m.companion_key?' · '+m.companion_key:'');
    group=m.family;
    el('choices').append(b);
  }
  if (!el('choices').children.length) el('choices').append(node('p','No matching theories.','muted'));
}
function summary() {
  const m=model;
  document.title=m.theory+' · '+view+' · Boundary bootstrap';
  el('theory').textContent=m.name;
  el('facts').replaceChildren();
  for (const [title,value] of [['Central charge',m.c_fit],['First scalar',fmt(m.scalar_gap,6)],
      ['Second scalar',fmt(m.second_scalar,6)],['Proposed symmetry',symmetry[m.proposed_symmetry]||m.proposed_symmetry]]) {
    const item=node('div',undefined,'fact');
    item.append(node('span',title,'kicker'),node('b',value));
    el('facts').append(item);
  }
  const meta=el('identity');
  meta.replaceChildren();
  for (const [k,v] of [['Source',m.source_id],['Companion',m.companion_key],['Annulus key',m.brane_key!==m.companion_key?m.brane_key:''],
                       ['Earlier v2',m.previous_v2!==m.theory?models[m.previous_v2].name:'']]) {
    if (!v) continue;
    const span=node('span',k+' ');
    span.append(node('b',v));
    meta.append(span);
  }
  for(const [field,group] of [['Z2_orbifold','ℤ₂'],['Z3_orbifold','ℤ₃'],['S3_orbifold','S₃']]){
    const target=models[m[field]];
    if(target) meta.append(target===m ? node('span',group+' self-orbifold') :
         button(group+' → '+target.name,()=>choose(target),undefined,'link'));
  }
  if(!m.ends.length) meta.append(node('span','Boundary catalogue covers T₁–T₅.'));
}
function choose(m, requested=view, end) {
  const changed=m!==model;
  if(changed || !selected) selected=m.ends[0];
  if(end) selected=end;
  if(changed) rank=1;
  model=m;
  const tabs=[];
  if(m.ends.length) tabs.push(['Boundaries',m.ends.length],['Annuli',m.pairs.length]);
  tabs.push(['Scalars',m.scalars.length],['Spin',m.spin.length]);
  if(m.forecasts.length || m.ends.length) tabs.push(['Lattice']);
  if(['T4','T5'].includes(m.theory)) tabs.push(['Gauging']);
  view=tabs.some(([name])=>name===requested)?requested:'Scalars';
  el('pick').value=m.theory;
  sidebar();
  summary();
  el('kinds').replaceChildren(...tabs.map(([name,n])=>{
    const b=button(name,()=>choose(model,name),name===view);
    if(n) b.append(node('span',n.toLocaleString('en-US')));
    return b;
  }));
  el('boundaryPanel').hidden=view!=='Boundaries';
  el('scalarPanel').hidden=view!=='Scalars';
  el('controls').hidden=view!=='Annuli' && !(view==='Lattice' && m.forecasts.length);
  el('gauging').hidden=view!=='Gauging';
  el('table').hidden=view==='Gauging';
  el('subset').hidden=view!=='Boundaries';
  el('subset').value='all';
  el('filter').value='';
  el('filter').placeholder=view==='Boundaries'?'ID or original label':(view==='Annuli'?'Second end':'Filter rows');
  if(view==='Boundaries') inspectEnd();
  if(view==='Scalars') scalarPanel();
  if(!el('controls').hidden) controls();
  if(!el('table').hidden) showTable(true);
}
function selectEnd(m,r) {
  if(model===m && view==='Boundaries') {
    selected=r;
    inspectEnd();
    highlight();
  } else choose(m,'Boundaries',r);
}
function inspectEnd(){
  const m=model,r=selected, detail=el('selected');
  const top=node('div',undefined,'row spread');
  top.append(node('h2',label(r.boundary)),node('code',m.theory+' / '+r.boundary));
  const dl=node('dl');
  function line(k,v){
    const dd=node('dd');
    if(Array.isArray(v)) v.forEach((b,i)=>{if(i)dd.append(' + ');dd.append(b);});
    else dd.textContent=v;
    dl.append(node('dt',k),dd);
  }
  line('Overlap g',fmt(r.g,10));
  line('First h',fmt(r.h_first,10));
  if(m.theory==='T1'){
    line('Original ID',r.legacy_label);
    for(const [symbol,ids] of [['η',[r.eta_image]],['N',[r.N_image_1,r.N_image_2]]]){
      line(symbol,ids.filter(Boolean).map(id=>endButton(m,m.ends.find(x=>x.boundary===id))));
    }
  } else {
    line('Orbit',r.orbit+' · '+(position[r.position]||r.position));
    const peers=m.ends.filter(x=>x!==r && x.orbit===r.orbit);
    if(peers.length)line(m.theory==='T3'?'Same orbit':'Partner',peers.map(x=>endButton(m,x)));
    if(m.Z2_orbifold) {
      const other=models[m.Z2_orbifold];
      line('In '+other.name,other.ends.filter(x=>x.orbit===r.orbit).map(x=>endButton(other,x)));
    }
  }
  line('Vacuum test',r.direct_vacuum_test==='1'?'Direct':'By symmetry');
  detail.replaceChildren(top,dl);
  if(r.archive_status==='less secure') detail.append(node('p','Flagged as less secure in the archive.','warn'));
  drawPlot();
}
function drawPlot(){
  if(view!=='Boundaries')return;
  const svg=el('plot'), W=svg.clientWidth,H=svg.clientHeight;
  if(!W)return;
  svg.setAttribute('viewBox','0 0 '+W+' '+H);
  svg.replaceChildren();
  function draw(tag,attrs,text){
    const n=document.createElementNS(svg.namespaceURI,tag);
    for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);
    if(text!==undefined)n.textContent=text;
    svg.append(n);
    return n;
  }
  const left=42,right=W-14,top=16,bottom=H-28;
  const step=Math.max(...model.ends.map(r=>+r.g))>3?1:.5;
  const xmax=Math.ceil(Math.max(...model.ends.map(r=>+r.g))/step)*step;
  const ymin=Math.floor(Math.log10(Math.min(...model.ends.map(r=>+r.h_first))));
  const x=v=>left+v*(right-left)/xmax;
  const y=v=>bottom-(Math.log10(v)-ymin)*(bottom-top)/(1-ymin);
  const G=model.counts.G;
  draw('rect',{x:left,y:top,width:x(G)-left,height:bottom-top,fill:'#e5f4ed'});
  for(let i=0;i<=xmax;i+=step){
    draw('line',{x1:x(i),x2:x(i),y1:top,y2:bottom,class:'grid'});
    draw('text',{x:x(i),y:bottom+18,'text-anchor':'middle'},i);
  }
  for(let j=ymin;j<=1;j++){
    const v=10**j, cy=y(v);
    draw('line',{x1:left,x2:right,y1:cy,y2:cy,...(j===0?{stroke:'#839895','stroke-dasharray':'4 4'}:{class:'grid'})});
    draw('text',{x:left-7,y:cy+4,'text-anchor':'end'},v.toFixed(Math.max(0,-j)));
  }
  draw('line',{x1:x(G),x2:x(G),y1:top,y2:bottom,stroke:'#67ad94','stroke-dasharray':'3 3'});
  const groups=new Map();
  for(const r of model.ends){
    const key=r.g+','+r.h_first;
    if(!groups.has(key))groups.set(key,[]);
    groups.get(key).push(r);
  }
  for(const group of [...groups.values()].sort((a,b)=>a.includes(selected)-b.includes(selected))){
    const active=group.includes(selected), r=group[0];
    const c=draw('circle',{cx:x(+r.g),cy:y(+r.h_first),r:active?6:4.2,class:active?'point active':'point'});
    const title=document.createElementNS(svg.namespaceURI,'title');
    title.textContent=group.map(z=>z.boundary).join(', ')+' · g = '+r.g+' · h = '+r.h_first;
    c.append(title);
    c.onclick=()=>selectEnd(model,group[(group.indexOf(selected)+1)%group.length]);
  }
  el('cutoff').textContent='Shaded area · '+model.counts.through_G+' with g < '+G;
}
function controls(){
  const box=el('controls'), row=node('div',undefined,'row');
  const select=node('select');
  const parent=node('label',view==='Annuli'?'First end':'Bond dimension χ');
  parent.append(select);
  row.append(parent);
  box.replaceChildren(row);
  if(view==='Annuli'){
    optionList(select,model.ends.map(r=>[r.boundary,r.boundary+(model.theory==='T1'?' · '+r.legacy_label:'')]),selected.boundary);
    select.onchange=()=>{
      selected=model.ends.find(r=>r.boundary===select.value);
      el('filter').value='';
      controls();showTable(true);
    };
    row.append(button('Inspect '+label(selected.boundary),()=>choose(model,'Boundaries'),undefined,'link'));
    box.append(node('p','Each row pairs this end with a second boundary. Select the second end to inspect its self spectrum.','muted'));
  }else{
    optionList(select,['28','32','36'].map(c=>[c,c]),chi);
    select.onchange=()=>{chi=select.value;showTable(true);};
  }
}
function scalarPanel(){
  const d=model;
  el('ope').hidden=!d.companion_key;
  el('hint').textContent=hints[d.theory]||'Signed spectrum from Table S1. Repeated scalar dimensions retain their multiplicities. Scalar OPEs are available for T₁–T₅.';
  el('axis').replaceChildren();el('tags').replaceChildren();
  for(let j=0;j<=4;j++){
    const tick=node('span',j/2);tick.style.left=(j*25)+'%';el('axis').append(tick);
  }
  for(const s of selects)optionList(s,d.scalars.map(r=>[r.i,r.i]),String(rank));
  for(const r of d.scalars){
    const mark=button('',()=>inspect(+r.i));
    mark.title='Rank '+r.i+' · Δ = '+r.Delta_work;
    mark.setAttribute('aria-label',mark.title);
    mark.style.left=(50*Number(r.Delta_work))+'%';
    el('axis').append(mark);
    const tag=button('Δ'+sub(r.i),()=>inspect(+r.i));
    tag.title=mark.title;
    el('tags').append(tag);
  }
  inspect(rank);
}
function inspect(i){
  rank=i;
  const r=model.scalars[i-1];
  el('scalarTitle').textContent='Δ'+sub(i)+' = '+r.Delta_work;
  for(const id of ['tags','axis'])el(id).querySelectorAll('button').forEach((b,n)=>b.setAttribute('aria-pressed',String(n+1===i)));
  if(model.companion_key){
    for(const sel of selects)sel.value=r.i;
    lookup();
  }
  highlight();
}
function lookup(){
  const ids=selects.map(s=>Number(s.value));
  const [value,rule]=model.cubic[ids.slice().sort((a,b)=>a-b).join(',')];
  el('value').textContent='C('+ids.join(', ')+') = '+value;
  el('rule').textContent=rule;
  el('kin').textContent='Fit dimensions  ·  '+ids.map(i=>model.scalars[i-1].Delta_for_OPE).join('  /  ');
}
function tableSpec(){
  const m=model;
  if(view==='Boundaries'){
    let rows=m.ends;
    const mode=el('subset').value;
    if(mode==='direct')rows=rows.filter(r=>r.direct_vacuum_test==='1');
    if(mode==='checked')rows=rows.filter(r=>r.checked_range==='1');
    if(mode==='stable')rows=rows.filter(r=>+r.h_first>1);
    const columns=[['boundary','Boundary',r=>endButton(m,r)]];
    if(m.theory==='T1'){
      columns.push(['boundary','ID',r=>node('code',r.boundary)],['legacy_label','Original']);
    }else columns.push(['orbit','Orbit']);
    columns.push(['g','Overlap g'],['h_first','First h'],['position','Position',r=>position[r.position]||r.position],
                 ['checked_range','In range',r=>r.checked_range==='1'?'Yes':'No'],
                 ['direct_vacuum_test','Vacuum test',r=>r.direct_vacuum_test==='1'?'Direct':'By symmetry']);
    return {title:'Boundary candidates',columns,rows,
      text:'One row per boundary in order of g. Select a label to inspect the orbit. '+(m.theory==='T1'?'The 15 triples are numbered by g on the + member.':'The first h excludes the identity.')};
  }
  if(view==='Annuli'){
    const a=selected.boundary;
    const pairs=new Map();
    for(const [x,y,gap,alt,nrel,nalt] of m.pairs){
      if(a!==x && a!==y) continue;
      const b=a===x?y:x;
      pairs.set(b,{first:a,second:b,gap,gap_alt:alt,nrel,nrel_alt:nalt,vac:a===b?'1':'0'});
    }
    const ends=new Map(m.ends.map(r=>[r.boundary,r]));
    const rows=m.ends.map(r=>pairs.get(r.boundary));
    return {title:'Strips from '+label(a),rows,columns:[
      ['second','Second end',r=>endButton(m,ends.get(r.second))],['vac','Strip',r=>r.vac==='1'?'Self':'Changing'],
      ['gap','First h'],['gap_alt','Alternative h'],['nrel','0 < h < 1'],['nrel_alt','Alternative count']],
      text:'The first positive weight excludes the vacuum on a self strip. Counts include multiplicity. The alternative fit tests sensitivity to truncation.'};
  }
  if(view==='Scalars'){
    const cols=[['i','Rank',r=>button('Δ'+sub(r.i),()=>inspect(+r.i),+r.i===rank,'link')],['Delta_work','Dimension Δ']];
    if(m.companion_key) cols.push(['sector','Sector'],['C_iii','Cᵢᵢᵢ'],['Delta_for_OPE','Δ in OPE fit'],['amplitude_fit','Fit']);
    return {title:'Relevant scalars',rows:m.scalars,columns:cols,
            text:'Nonidentity scalar primaries with 0 < Δ < 2.'+(m.companion_key?' Select a rank to load its self-coupling. Signs depend on field conventions.':' Ranks are local to this theory.')};
  }
  if(view==='Spin'){
    const cols=[['Delta','Dimension Δ'],['J','Spin J'],['orientation','Orientation']];
    if(m.companion_key)cols.push(['sector','Sector'],['label','Fit label']);
    return {title:'Spinning primaries',columns:cols,rows:m.spin,
      text:m.companion_key?'Nonzero spin below Δ = 3. A pair gives both spin orientations, a signed row gives one.':'Nonzero spin below Δ = 2 from Table S1. Both signs of spin are listed separately.'};
  }
  if(m.forecasts.length)return {title:'Lattice levels',rows:m.forecasts.filter(x=>x.chi===chi),
     columns:[['spin','Spin J'],['rank','Level'],['forecast','Forecast'],['TNR','TNR'],['difference','TNR − forecast']],
     text:'Table S2 forecasts include descendants. Levels are ordered by dimension within each spin. Their ranks differ from primary ranks.'};
  return {title:'Lattice comparison',
    rows:m.scalars.map(r=>({i:r.i,Delta_work:r.Delta_work,lattice:m.lattice[r.i][0],difference:m.lattice[r.i][1],sector:r.sector})),
    columns:[['i','Rank',r=>button('Δ'+sub(r.i),()=>{rank=+r.i;choose(m,'Scalars');},undefined,'link')],
             ['Delta_work','Bootstrap Δ'],['lattice','Lattice Δ'],['difference','Lattice − bootstrap'],['sector','Sector']],
    text:'Table II uses the scalar rank in each theory. T₄ and T₅ share eight lattice measurements for invariant fields.'};
}
function searchTerm(){
  const raw=el('filter').value.trim();
  // Keep the zero superscript distinct from the last digit of orbit 10.
  const term=norm(raw.replace(/⁰$/,'^0'));
  if(model.theory==='T1' && (view==='Boundaries'||view==='Annuli')){
    const m=/^a_?(\d{1,2})(?:\^?([+-])|[_^]0)?$/.exec(term);
    if(m)return 'a'+m[1].padStart(2,'0')+(m[2]||(/[_^]0$/.test(term)?'_0':''));
  }
  return term;
}
function matches(r,term){
  if(!term)return true;
  // Single-letter IDs take precedence over substring matches such as "A" in "Pair".
  if(view==='Boundaries'||view==='Annuli'){
    const id=aliases.get(model).get(term);
    if(id)return (r.boundary||r.second)===id;
  }
  if(view==='Boundaries'){
    const tags=[r.boundary,r.legacy_label,r.orbit,position[r.position]||r.position];
    if(tags.some(t=>norm(t).includes(term)))return true;
    return /^\d/.test(term) && [r.g,r.h_first].some(x=>x.includes(term));
  }
  if(view==='Annuli'){
    const b=model.ends.find(e=>e.boundary===r.second);
    if([r.second,b.legacy_label,r.vac==='1'?'self':'changing'].some(t=>norm(t).includes(term)))return true;
    if(!/^[-\d.]/.test(term))return false;
  }
  return Object.values(r).some(x=>norm(x).includes(term));
}
function highlight(){
  for(const tr of el('body').rows){
    const active=(view==='Boundaries' && tr.dataset.id===selected?.boundary)||
                 (view==='Scalars' && tr.dataset.id===String(rank));
    tr.classList.toggle('selected',active);
    const b=tr.querySelector('button');
    if(b && (view==='Scalars'||view==='Boundaries'))b.setAttribute('aria-pressed',String(active));
  }
}
function showTable(reset=false){
  const spec=tableSpec(), term=searchTerm();
  el('dataTitle').textContent=spec.title;
  el('intro').textContent=spec.text;
  el('head').replaceChildren();el('body').replaceChildren();
  const header=el('head').insertRow();
  for(const [,title] of spec.columns){
    const th=node('th',title);th.scope='col';header.append(th);
  }
  exportRows=[];
  for(const row of spec.rows){
    if(!matches(row,term))continue;
    exportRows.push({theory:model.theory,...row});
    const tr=el('body').insertRow();
    tr.dataset.id=row.boundary||row.i||'';
    for(const [field,,render] of spec.columns){
      const cell=tr.insertCell();
      if(render)cell.append(render(row));
      else if(['g','gap','gap_alt','h_first','Delta_work','Delta','C_iii','Delta_for_OPE','lattice','forecast','TNR','difference'].includes(field)){
        cell.textContent=fmt(row[field],9);cell.title=row[field];
      }else cell.textContent=row[field]||'—';
    }
  }
  if(!exportRows.length){
    const td=el('body').insertRow().insertCell();
    td.colSpan=spec.columns.length;td.textContent='No matches. Try another label or clear the filters.';
  }
  highlight();
  el('download').disabled=!exportRows.length;
  el('status').textContent=model.name+'  ·  '+exportRows.length+' of '+(view==='Boundaries'?model.ends.length:spec.rows.length)+
      ' rows  ·  CSV includes full stored precision.';
  if(reset)el('results').scrollTo(0,0);
}
function download(){
  if(!exportRows.length)return;
  const keys=Object.keys(exportRows[0]);
  const quote=s=>'"'+String(s).replaceAll('"','""')+'"';
  const lines=[keys.join(','),...exportRows.map(r=>keys.map(k=>quote(r[k])).join(','))];
  const blob=new Blob([lines.join('\r\n')+'\r\n'],{type:'text/csv;charset=utf-8'});
  const a=node('a');
  a.href=URL.createObjectURL(blob);
  a.download=model.theory+'-'+view.toLowerCase()+(view==='Annuli'?'-'+selected.boundary:'')+'.csv';
  a.click();setTimeout(()=>URL.revokeObjectURL(a.href),1500);
}
optionList(el('pick'),values.map(m=>[m.theory,m.name+'   ·   c = '+fmt(m.c_fit,8)+'   ·   Source '+m.source_id]),'T1');
el('pick').onchange=()=>choose(models[el('pick').value]);
el('help').onclick=()=>el('guide').showModal();
el('find').oninput=sidebar;
el('filter').oninput=()=>showTable(true);
el('subset').onchange=()=>showTable(true);
el('strips').onclick=()=>choose(model,'Annuli');
el('download').onclick=download;
for(const s of selects)s.onchange=lookup;
new ResizeObserver(drawPlot).observe(el('plot'));
choose(model);
