'use strict';
(function(){
  const el=id=>document.getElementById(id), num=id=>+el(id).value, checked=id=>el(id).checked, M=OrbitMechanisms;
  const color={selected:'#b74e17',baseline:'#647887',edrift:'#167d90',grad:'#26834e',curv:'#7f50a2',additive:'#263f6b',gc:'#226eb0',residual:'#ac3972',ablation:'#172d45'};
  const names={stream:'Parallel streaming',edrift:'E × B drift',grad:'Grad-B drift',curv:'Curvature drift',selected:'Combined',baseline:'Parallel-only reference'};
  let mode='reduced',result=null;
  const fmt=x=>Math.abs(x)<5e-10?'0':Math.abs(x)<.001?x.toExponential(2):x.toFixed(4);
  const player=OrbitPlayback.createPlayback({durationMs:10000,initial:1,onFrame:p=>{el('progress').value=p;draw()},onState:playing=>{el('play').textContent=playing?'Pause':'Play';el('play').setAttribute('aria-pressed',String(playing))}});
  function params(){return {E:num('electric'),vpar:num('parallel'),vperp:num('perp'),T:num('duration'),q0:num('q0'),qa:num('qa'),field:el('field').value,reference:el('reference').value}}
  function flags(){return Object.fromEntries(M.keys.map(k=>[k,checked(k)]))}
  function scales(){
    const p=params(),B=num('bscale'),R=num('rscale'),L=R/3,q=1.602176634e-19,m=3.3435837724e-27,omega=q*B/m,V=L*omega,par=p.vpar*V,perp=p.vperp*V,E=p.E*V*B;
    for(const id of ['electric','parallel','perp','duration','q0','qa'])el(id+'v').textContent=num(id).toString();
    el('azv').textContent=(num('az')*180/Math.PI).toFixed(0)+'°';el('bscalev').textContent=B.toFixed(1)+' T';el('rscalev').textContent=R.toFixed(1)+' m';
    el('electric-benchmark').textContent=(E/1000).toFixed(1)+' kV/m; 1 kV/m at 1 T → 1 km/s drift.';
    el('parallel-benchmark').textContent=(par/1000).toFixed(0)+' km/s; 1 keV D⁺ ≈ 310 km/s.';
    el('perp-benchmark').textContent=(perp/1000).toFixed(0)+' km/s; 10 keV D⁺ ≈ 980 km/s.';
    el('duration-benchmark').textContent=(p.T/(2*Math.PI)).toFixed(1)+' gyroperiods; '+(p.T/omega*1e6).toFixed(2)+' μs; '+(p.vpar?p.T*p.vpar/(6*Math.PI):0).toFixed(2)+' reference toroidal turns.';
    el('scales').textContent='D⁺: '+(m*(par*par+perp*perp)/(2*q*1000)).toFixed(1)+' keV; gyroradius '+(100*perp/omega).toFixed(1)+' cm; gyrofrequency '+(omega/(2*Math.PI*1e6)).toFixed(2)+' MHz; v/c '+(Math.hypot(par,perp)/299792458).toFixed(3)+'. '+(Math.hypot(par,perp)/299792458>.1?'Non-relativistic model may be inaccurate at these scales.':'');
  }
  function run(){
    const wasPlaying=player.playing, old=player.progress;
    player.pause();scales();
    result=mode==='reduced'?M.reducedComparison(params(),flags()):M.fullComparison(params());
    for(const option of el('ablation').options)if(option.value)option.disabled=!result.series['without-'+option.value];
    if(el('ablation').value&&!result.series['without-'+el('ablation').value])el('ablation').value='';
    el('figure-interaction').textContent=mode==='reduced'?'Do the motions interact?':'How much does the field change the orbit?';
    el('helical-controls').hidden=el('field').value!=='hel';
    el('comparison-title').textContent=mode==='reduced'?'Guiding-centre experiment':'Full particle experiment';
    el('model-description').textContent=mode==='reduced'?'The orange curve combines the enabled terms. Compare it with the grey streaming-only reference and the individual enabled drifts, each calculated from the same launch point.':'The orange curve is integrated with the selected physical fields; the grey reference changes only the specified field. Drifts arise from the Lorentz force rather than switches.';
    el('effects-section').hidden=mode!=='reduced';
    el('interaction-description').textContent=mode==='reduced'?'Combined orbit minus the sum of independent single-motion displacements from the same stationary launch. Zero means additive in these coordinates. The isolated drift overlays above retain reference streaming for visual comparison.':'Selected full-particle displacement minus reference displacement at the same time. This includes changes in gyrophase as well as mean motion; it is not an isolated drift coefficient.';
    el('interaction-note').textContent=mode==='reduced'?'E × B changes R and therefore the local streaming rate and grad-B drift. In the prescribed 1/R field, the curvature drift is constant and does not couple to R in this approximation. The dashed additive prediction is a coordinate construction, not a physical orbit.':'The local gyrocentre is an approximate diagnostic, not an independently integrated guiding-centre solution. All switches in this mode change physical fields or display only.';
    let end=result.series.selected.at(-1)?.t??0;
    el('status').textContent='Common interval: 0–'+end.toFixed(2)+' normalised time'+(result.cutoff?' · stopped before '+(names[result.cutoff.key]||result.cutoff.key.replace('without-','without ').replace('only-','only '))+' sampled wall crossing at t = '+result.cutoff.t.toFixed(2):' · requested interval completed')+'.'+(mode==='full'?' Boris Δt = '+result.h.toFixed(3)+'; max |Δ(K − EZ)| selected / reference: '+result.errors.map(x=>x.toExponential(2)).join(' / '):' Analytic restricted guiding-centre trajectories.');
    player.seek(old);if(wasPlaying&&old<1)player.play();
  }
  function changeMode(next){mode=next;el('mode-reduced').setAttribute('aria-pressed',String(mode==='reduced'));el('mode-full').setAttribute('aria-pressed',String(mode==='full'));el('reduced-controls').hidden=mode!=='reduced';el('full-controls').hidden=mode!=='full';run()}
  function line(ctx,pts,c,w=1,dash=[]){if(!pts.length)return;ctx.beginPath();ctx.setLineDash(dash);pts.forEach(([x,y],i)=>i?ctx.lineTo(x,y):ctx.moveTo(x,y));ctx.strokeStyle=c;ctx.lineWidth=w;ctx.stroke();ctx.setLineDash([])}
  function marker(ctx,x,y,c){ctx.beginPath();ctx.arc(x,y,3.8,0,Math.PI*2);ctx.fillStyle=c;ctx.fill();ctx.strokeStyle='white';ctx.lineWidth=1;ctx.stroke()}
  function traces(){
    const s=result.series,arr=[{data:s.baseline,c:color.baseline,label:mode==='reduced'?(result.flags.stream?'Parallel-only reference':'Stationary reference'):'Reference orbit',dash:[5,4]}];
    if(mode==='reduced'&&checked('isolated'))for(const k of ['edrift','grad','curv'])if(s['only-'+k])arr.push({data:s['only-'+k],c:color[k],label:names[k]+' only + reference streaming'});
    if(mode==='reduced'&&el('ablation').value&&s['without-'+el('ablation').value])arr.push({data:s['without-'+el('ablation').value],c:color.ablation,label:'Without '+names[el('ablation').value],dash:[6,3],w:2});
    if(mode==='full'&&checked('gc'))arr.push({data:s.selected.map(o=>({t:o.t,r:o.g,x:o.gx})),c:color.gc,label:'Selected local gyrocentre',dash:[4,3]});
    if(mode==='reduced'&&checked('additive'))arr.push({data:result.additive,c:color.additive,label:'Additive prediction (unwrapped only)',dash:[3,4]});
    arr.push({data:s.selected,c:color.selected,label:mode==='reduced'?'Combined motions':'Selected full orbit',w:2.5});
    return arr;
  }
  function drawTor(arr,i){
    const c=el('tor').getContext('2d'),W=c.canvas.width,H=c.canvas.height,az=num('az'),a=Math.cos(az),b=Math.sin(az),tau=2*Math.PI;
    const project=r=>[W/2+W*.085*(r[0]*a-r[1]*b),H/2+W*.085*(.48*(r[0]*b+r[1]*a)-.88*r[2])];
    const xyz=(t,f,r=1)=>[(3+r*Math.cos(t))*Math.cos(f),(3+r*Math.cos(t))*Math.sin(f),r*Math.sin(t)];
    c.clearRect(0,0,W,H);
    for(let j=0;j<12;j++)line(c,Array.from({length:97},(_,k)=>project(xyz(j*tau/12,k*tau/96))),'#c4d2da',.8);
    for(let j=0;j<20;j++)line(c,Array.from({length:49},(_,k)=>project(xyz(k*tau/48,j*tau/20))),'#d0dbe1',.8);
    if(mode==='full'&&result.p.field==='hel'&&checked('lines'))for(const r of [.35,.7,.95]){
      const q=result.p.q0+(result.p.qa-result.p.q0)*r*r;
      line(c,Array.from({length:1001},(_,k)=>{const t=2*tau*k/1000,w=Math.floor((t+Math.PI)/tau),a=t-tau*w,f=q*(2*Math.atan2(Math.sqrt((3-r)/(3+r))*Math.sin(a/2),Math.cos(a/2))+tau*w);return project(xyz(t,f,r))}),'#b2a1c9',1);
    }
    for(const tr of arr){if(!tr.data[0]?.r)continue;line(c,tr.data.slice(0,i+1).map(o=>project(o.r)),tr.c,tr.w||1.7,tr.dash);if(tr.data[i])marker(c,...project(tr.data[i].r),tr.c)}
  }
  function plot(canvas,arr,i){
    const c=canvas.getContext('2d'),W=canvas.width,H=canvas.height,L=76,R=W-20,T=16,B=35,row=(H-T-B)/3,end=result.series.selected.at(-1)?.t||1;
    c.clearRect(0,0,W,H);c.font='11px system-ui';c.fillStyle='#3d5765';
    for(let j=0;j<3;j++){
      const top=T+j*row+18,bot=T+(j+1)*row-14;let lo=0,hi=0;
      for(const tr of arr)for(const o of tr.data){lo=Math.min(lo,o.x[j]);hi=Math.max(hi,o.x[j])}
      if(hi-lo<1e-10){lo=-.001;hi=.001}else{const pad=.08*(hi-lo);lo-=pad;hi+=pad}
      const y=v=>bot-(v-lo)/(hi-lo)*(bot-top),x=t=>L+(R-L)*t/end;
      c.fillStyle='#3d5765';c.fillText(['s = R₀Δφ','ΔR (radial)','ΔZ (vertical)'][j],L,top-5);
      for(const v of [hi,(hi+lo)/2,lo]){line(c,[[L,y(v)],[R,y(v)]],'#dce4e9',.8);c.fillText(fmt(v),3,y(v)+3)}
      line(c,[[L,y(0)],[R,y(0)]],'#879fab',1,[4,3]);
      for(const tr of arr){line(c,tr.data.slice(0,i+1).map(o=>[x(o.t),y(o.x[j])]),tr.c,tr.w||1.5,tr.dash);if(tr.data[i])marker(c,x(tr.data[i].t),y(tr.data[i].x[j]),tr.c)}
      const t=result.series.selected[i]?.t||0;line(c,[[x(t),top],[x(t),bot]],'#91a2ae',.8,[2,3]);
    }
    for(let k=0;k<=4;k++){const x=L+(R-L)*k/4;c.fillStyle='#3d5765';c.fillText((end*k/4).toFixed(1),x-9,H-20)}
    c.fillText('Elapsed normalised time',L+(R-L)/2-60,H-5);
  }
  function spatialPlot(canvas,arr,i){
    const c=canvas.getContext('2d'),W=canvas.width,H=canvas.height,L=76,R=W-20,T=16,B=35,row=(H-T-B)/2;
    let xmin=0,xmax=0;for(const tr of arr)for(const o of tr.data){xmin=Math.min(xmin,o.x[0]);xmax=Math.max(xmax,o.x[0])}
    if(xmax-xmin<1e-10){xmin=-.001;xmax=.001}
    const x=v=>L+(R-L)*(v-xmin)/(xmax-xmin);
    c.clearRect(0,0,W,H);c.font='11px system-ui';c.fillStyle='#3d5765';
    for(let j=1;j<=2;j++){
      const top=T+(j-1)*row+18,bot=T+j*row-14;let lo=0,hi=0;
      for(const tr of arr)for(const o of tr.data){lo=Math.min(lo,o.x[j]);hi=Math.max(hi,o.x[j])}
      if(hi-lo<1e-10){lo=-.001;hi=.001}else{const pad=.08*(hi-lo);lo-=pad;hi+=pad}
      const y=v=>bot-(v-lo)/(hi-lo)*(bot-top);
      c.fillStyle='#3d5765';c.fillText(j===1?'ΔR (radial)':'ΔZ (vertical)',L,top-5);
      for(const v of [hi,(hi+lo)/2,lo]){line(c,[[L,y(v)],[R,y(v)]],'#dce4e9',.8);c.fillText(fmt(v),3,y(v)+3)}
      line(c,[[L,y(0)],[R,y(0)]],'#879fab',1,[4,3]);
      for(const tr of arr){line(c,tr.data.slice(0,i+1).map(o=>[x(o.x[0]),y(o.x[j])]),tr.c,tr.w||1.5,tr.dash);if(tr.data[i])marker(c,x(tr.data[i].x[0]),y(tr.data[i].x[j]),tr.c)}
    }
    for(let k=0;k<=4;k++){c.fillStyle='#3d5765';c.fillText(fmt(xmin+(xmax-xmin)*k/4),L+(R-L)*k/4-10,H-20)}
    c.fillText('Unwrapped toroidal distance s = R₀Δφ',L,H-5);
  }
  function draw(){
    if(!result||!result.series.selected.length)return;
    const last=result.series.selected.length-1,i=Math.min(last,Math.round(player.progress*last)),o=result.series.selected[i],arr=traces(),delta=result.residual[i].x;
    el('time').textContent=o.t.toFixed(2)+' / '+result.series.selected[last].t.toFixed(2);
    el('legend').replaceChildren(...arr.map(tr=>{const s=document.createElement('span'),w=document.createElement('i');w.className='swatch';w.style.borderColor=tr.c;if(tr.dash)w.style.borderTopStyle='dashed';s.append(w,document.createTextNode(tr.label));return s}));
    drawTor(arr,i);if(el('flat-axis').value==='distance')spatialPlot(el('flat'),arr,i);else plot(el('flat'),arr,i);plot(el('difference'),[{data:result.residual,c:color.residual,w:2}],i);
    el('interaction-values').textContent=(mode==='reduced'?'Non-additive residual':'Selected − reference')+' at t = '+o.t.toFixed(2)+':  Δs '+fmt(delta[0])+'  ·  ΔR '+fmt(delta[1])+'  ·  ΔZ '+fmt(delta[2])+' (normalised lengths)';
    if(mode==='reduced'){
      const rates=M.rates(result.p,result.flags,o);
      el('effects').replaceChildren(...M.keys.map(k=>{const row=document.createElement('tr'),without=result.series['without-'+k]?.[i],diff=without?o.x.map((v,j)=>v-without.x[j]):[0,0,0];
        for(const v of [names[k]+(result.flags[k]?'':' (off)'),rates[k].map(fmt).join(', '),...diff.map(fmt)]){const td=document.createElement('td');td.textContent=v;row.append(td)}return row}));
    }
  }
  el('mode-reduced').onclick=()=>changeMode('reduced');el('mode-full').onclick=()=>changeMode('full');
  el('presets').querySelectorAll('button').forEach(b=>b.onclick=()=>{const p=b.dataset.preset;for(const k of M.keys)el(k).checked=p==='all'||k==='stream'||k===p;run()});
  for(const id of ['electric','parallel','perp','duration','q0','qa'])el(id).oninput=run;
  for(const id of [...M.keys,'field','reference'])el(id).onchange=run;
  for(const id of ['isolated','additive','gc','lines','ablation','flat-axis'])el(id).onchange=draw;
  el('az').oninput=()=>{scales();draw()};for(const id of ['bscale','rscale'])el(id).oninput=scales;
  el('play').onclick=()=>player.toggle();el('restart').onclick=()=>{player.pause();player.seek(0);player.play()};el('progress').oninput=()=>player.seek(num('progress'));
  const query=new URLSearchParams(location.search);
  if(['tor','hel','uni'].includes(query.get('field')))el('field').value=query.get('field');
  if(query.get('mode')==='full')changeMode('full');else run();
})();
