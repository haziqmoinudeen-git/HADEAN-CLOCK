const el=id=>document.getElementById(id), h=ledger.head;
const set=(id,s)=>{el(id).textContent=s};
set('power',h.m);set('tail',(100*h.older4).toFixed(4)+'%');set('shift',h.prior.toFixed(4)+' to '+h.iln.toFixed(4));
set('boot',h.boot[0].toFixed(3)+'–'+h.boot[2].toFixed(3));set('gain',h.gain60.toFixed(2));
for(const f of ledger.fits){
  el('model').add(new Option(f.fit,f.fit,f.fit==='C60',f.fit==='C60'));
  if(['LG','WAG','C10','C20','C40','C60'].includes(f.fit)){
    const tr=el('fits').insertRow();
    for(const x of [f.fit,...[f.D,f.mean_post,f.rho].map(v=>(+v).toFixed(4))]) tr.insertCell().textContent=x;
  }
}
function refresh(){
  const fit=ledger.fits.find(x=>x.fit===el('model').value), key=el('benchmark').value;
  const matched=ledger.refs.find(x=>x.model===fit.fit);
  el('ref').options[0].disabled=!matched;
  if(!matched&&el('ref').value==='matched') el('ref').value='native';
  const mode=el('ref').value,rate=el('rate');
  rate.readOnly=mode!=='manual';
  if(rate.readOnly) rate.value=(mode==='matched'?matched:ledger.refs.find(x=>x.model==='native')).max_q975;
  set('scope','');set('detail','');
  try{
    const z=chronology(+fit.D,+fit.mean_post,+el('age').value,+el('mult').value,ledger.bench[key],+rate.value);
    set('answer',z.age.toFixed(4)+' Ga');
    for(const [label,x] of [['Post-LUCA rate',z.post],['Chosen ancestral rate',z.ancestral],['Required rate',z.required],['Required ÷ post-LUCA rate',z.internal],['Required ÷ reference rate',z.external]]){
      const p=document.createElement('p'),b=document.createElement('b');
      b.textContent=x===null?'—':x.toPrecision(6);p.append(label,b);el('detail').append(p);
    }
    set('scope',(z.required===null?'No positive interval remains. ': '')+
      (['RNA','habitability'].includes(key)?'Modelled start. ':'Formation reference. ')+
      ({matched:'Comparison with the model-matched descendant endpoint.',native:'Comparison with the original fixed LG endpoint.',manual:'Comparison with the specified rate.'})[mode]);
  }catch(e){set('answer',e.message)}
}
el('control').oninput=refresh;el('control').onreset=()=>setTimeout(refresh,0);el('control').onsubmit=e=>e.preventDefault();refresh();
function list(){
  set('files','');
  for(const t of ledger.tables.filter(x=>[x.id,x.title,x.caption].join(' ').toLowerCase().includes(el('search').value.toLowerCase()))){
    const a=document.createElement('a');a.href='data/'+t.id+'.tsv';a.textContent=t.title+' · TSV';el('files').append(a);
  }
  if(!el('files').children.length)set('files','No matching tables.');
}
el('search').oninput=list;list();
