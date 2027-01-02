(function(){
'use strict';
const W=LinearWaveAnalysis,el=id=>document.getElementById(id),tau=2*Math.PI;
const inputs=['model','harmonic','amplitude','speed','plasma','launch','neighbor'];
const query=new URLSearchParams(location.search);
const names={acoustic:'Acoustic',langmuir:'Warm Langmuir',alfven:'Shear Alfvén'};
const desc={
 acoustic:'Compression raises pressure; pressure gradients accelerate the fluid, while velocity convergence changes density. This ideal sound model can represent the long-wavelength ion-acoustic limit with an appropriate effective sound speed.',
 langmuir:'Electron compression leaves a charge imbalance against stationary ions. The resulting electric field restores the electron displacement; electron pressure adds a k-dependent correction. This is a warm electrostatic fluid model, not kinetic damping.',
 alfven:'Field-line bending creates magnetic tension. The transverse fluid velocity induces a transverse magnetic perturbation. Density stays unperturbed in this parallel, uniform ideal-MHD limit.'
};
const defaults={acoustic:.6,langmuir:.35,alfven:1.5};
let model,initial,imported=null,duration=1,lastModel='acoustic';
let {createPlayback}=OrbitPlayback;
const player=createPlayback({durationMs:12000,initial:0,onFrame:p=>{el('time').value=p;render()},onState:playing=>{el('play').textContent=playing?'Pause':'Play';el('play').setAttribute('aria-pressed',String(playing))}});
function fmt(x){return !Number.isFinite(x)?'—':Math.abs(x)>1e4||Math.abs(x)>0&&Math.abs(x)<.001?x.toExponential(2):Number(x.toFixed(3)).toString()}
function makeModel(){
 const kind=el('model').value;
 const minimum=kind==='langmuir'?0:.05;el('speed').min=String(minimum);
 if(+el('speed').value<minimum)el('speed').value=minimum;
 model={kind,c:+el('speed').value,omega_p:kind==='langmuir'?+el('plasma').value:0,L:tau};
 initial=W.launch(model,+el('harmonic').value,+el('amplitude').value,el('launch').value,el('neighbor').checked);
 duration=3*tau/W.omega(model,initial[0].m)
}
function bounds(){
 let p=0,u=0,F=0;
 for(const z of initial){const k=W.k(model,z.m),w=W.omega(model,z.m),Z=k/w;
   const amp=(Math.hypot(z.q[0]+Z*z.u[0],z.q[1]+Z*z.u[1])+Math.hypot(z.q[0]-Z*z.u[0],z.q[1]-Z*z.u[1]))/2;
   p+=amp;u+=w/k*amp;F+=model.omega_p**2/k*amp
 }return {p:Math.max(p,1e-10),u:Math.max(u,1e-10),F:Math.max(F,1e-10)}
}
function color(x){x=Math.max(-1,Math.min(1,x));const b=x>=0?[196,79,40]:[36,120,178],v=Math.abs(x);return 'rgb('+b.map(n=>Math.round(215*(1-v)+v*n)).join(',')+')'}
function line(ctx,points,color,width=1){if(!points.length)return;ctx.beginPath();points.forEach(([x,y],j)=>j?ctx.lineTo(x,y):ctx.moveTo(x,y));ctx.strokeStyle=color;ctx.lineWidth=width;ctx.stroke()}
function axesText(ctx,txt,x,y,color='#42616e'){ctx.fillStyle=color;ctx.font='13px system-ui';ctx.fillText(txt,x,y)}
function drawRing(states,B){
 const canvas=el('ring'),ctx=canvas.getContext('2d'),CW=canvas.width,CH=canvas.height;
 ctx.clearRect(0,0,CW,CH);
 const a=+el('angle').value*Math.PI/180,scale=205;
 function proj(x,y,z){return [CW/2+scale*(x*Math.cos(a)-y*Math.sin(a)),CH/2+scale*(.44*(x*Math.sin(a)+y*Math.cos(a))-.85*z)]}
 function tor(r,theta,phi){return [(1+r*Math.cos(theta))*Math.cos(phi),(1+r*Math.cos(theta))*Math.sin(phi),r*Math.sin(theta)]}
 for(let i=0;i<12;i++){const theta=tau*i/12;line(ctx,Array.from({length:121},(_,j)=>proj(...tor(.26,theta,tau*j/120))),'#c3d1d6')}
 for(let i=0;i<24;i++){let phi=tau*i/24;line(ctx,Array.from({length:49},(_,j)=>proj(...tor(.26,tau*j/48,phi))),'#d0dce0')}
 // Geometrical centre line is not a particle orbit; colour is the same q or δB/B0 as the first profile.
 const N=Math.max(180,32*Math.max(...states.map(z=>z.m)));
 for(let j=0;j<N;j++){const f=j/N,g=(j+1)/N,v=W.field(model,states,model.L*(f+g)/2).perturbation;
   function point(r){const phi=r*tau;const z=model.kind==='alfven'?6*W.field(model,states,model.L*r).displacement*tau/model.L:0;return proj(Math.cos(phi),Math.sin(phi),z)}
   line(ctx,[point(f),point(g)],color(v/B.p),5)
 }
 const parcels=48;
 for(let j=0;j<parcels;j++){
   const f=j/parcels,x=f*model.L,xi=W.field(model,states,x).displacement;
   const ph=f*tau+(model.kind==='alfven'?0:6*xi*tau/model.L);
   const vert=model.kind==='alfven'?6*xi*tau/model.L:0;
   const pp=proj(Math.cos(ph),Math.sin(ph),vert);
   ctx.beginPath();ctx.arc(pp[0],pp[1],2.65,0,tau);ctx.fillStyle='#213749';ctx.fill()
 }
 axesText(ctx,model.kind==='alfven'?'Colour: δB⊥/B₀  ·  bent field line and transverse displacement':'Colour: δn/n₀  ·  parcels move along the ring',18,24);
 axesText(ctx,'Displacement amplified ×6; geometry only.',18,CH-12)
}
function drawProfiles(states,B){
 const canvas=el('profiles'),ctx=canvas.getContext('2d'),CW=canvas.width,CH=canvas.height;
 ctx.clearRect(0,0,CW,CH);const N=Math.max(300,32*Math.max(...states.map(z=>z.m)));
 const values=Array.from({length:N+1},(_,j)=>W.field(model,states,model.L*j/N));
 const names=model.kind==='alfven'?['Magnetic perturbation δB⊥/B₀','Transverse velocity u/vref']:['Density perturbation δn/n₀','Longitudinal velocity u/vref',...(model.kind==='langmuir'?['Electric acceleration F (normalized)']:[])];
 const keys=['perturbation','velocity','electricAcceleration'],scales=[B.p,B.u,B.F],h=(CH-30)/names.length,L=64,R=CW-17;
 names.forEach((name,j)=>{
   const top=j*h+25,bottom=(j+1)*h-8,mid=(top+bottom)/2;
   const extent=1.12*Math.max(scales[j],...values.map(v=>Math.abs(v[keys[j]])),1e-10);
   axesText(ctx,name,L,top-8);
   line(ctx,[[L,mid],[R,mid]],'#a9bac7');line(ctx,[[L,top],[L,bottom]],'#a9bac7');
   axesText(ctx,'+'+fmt(extent),5,top+9);axesText(ctx,'0',10,mid+4);axesText(ctx,'−'+fmt(extent),5,bottom);
   for(let f of [.25,.5,.75,1])line(ctx,[[L+(R-L)*f,top],[L+(R-L)*f,bottom]],'#e4ebed');
   const points=values.map((v,i)=>[L+(R-L)*i/N,mid-(bottom-top)*.5*v[keys[j]]/extent]);
   line(ctx,points,j===0?'#b74e17':j===1?'#2478bd':'#087b73',2.3)
 });
 const bottom=CH-10; [0,.25,.5,.75,1].forEach(f=>axesText(ctx,String(f),L+(R-L)*f-4,bottom));
 axesText(ctx,'s / circumference',CW/2-50,CH-26)
}
function drawDispersion(){
 const canvas=el('dispersion'),ctx=canvas.getContext('2d'),CW=canvas.width,CH=canvas.height,L=66,R=CW-25,T=23,B=CH-45;
 ctx.clearRect(0,0,CW,CH);
 const Kmax=Math.max(13,...initial.map(z=>z.m))*tau/model.L, maxW=Math.hypot(model.c*Kmax,model.omega_p)*1.12;
 const X=k=>L+(R-L)*k/Kmax,Y=w=>B-(B-T)*w/maxW;
 line(ctx,[[L,T],[L,B],[R,B]],'#859da8',1.2);
 for(let z=0;z<=4;z++){const k=Kmax*z/4,w=maxW*z/4;line(ctx,[[L,Y(w)],[R,Y(w)]],'#e2e9eb');axesText(ctx,fmt(w),6,Y(w)+4);axesText(ctx,fmt(k),X(k)-7,B+17)}
 axesText(ctx,'ω (normalized)',L,T-6);axesText(ctx,'k (normalized)',CW/2-50,CH-8);
 line(ctx,Array.from({length:161},(_,i)=>{const k=i*Kmax/160;return [X(k),Y(Math.hypot(model.c*k,model.omega_p))]}),'#087b73',2.6);
 if(model.kind==='langmuir'){line(ctx,[[L,Y(model.omega_p)],[R,Y(model.omega_p)]],'#a2b3bb',1.2);axesText(ctx,'cold plasma limit',L+8,Y(model.omega_p)-7)}
 for(let z of initial){const k=W.k(model,z.m),w=W.omega(model,z.m);ctx.beginPath();ctx.arc(X(k),Y(w),5,0,tau);ctx.fillStyle='#b74e17';ctx.fill();axesText(ctx,'m='+z.m,X(k)+7,Y(w)-7,'#a13e20')}
}
function updateLabels(){
 const m=initial[0].m,k=W.k(model,m),w=W.omega(model,m),g=W.group(model,m);
 el('model-explanation').textContent=desc[model.kind];
 el('harmonic-value').textContent=imported?initial.map(z=>z.m).join(', '):m;
 el('amplitude-value').textContent=imported?'CSV':Math.round(+el('amplitude').value*100)+'%';
 el('speed-value').textContent=fmt(model.c);
 el('plasma-control').hidden=model.kind!=='langmuir';
 el('plasma-value').textContent=fmt(model.omega_p);
 const benchmark=model.kind==='acoustic'?'1 keV cold-ion D⁺ ion-acoustic scale ≈0.22 (isothermal electrons).':model.kind==='alfven'?'B = 2 T, D⁺ density 10²⁰ m⁻³ gives vA/vref ≈3.1.':'c = √3 vte/vref; at 1 keV ≈23 with these reference units (outside the illustrative range).';
 el('speed-scale').textContent=benchmark;
 el('profile-caption').textContent=model.kind==='alfven'?'The magnetic perturbation and transverse velocity oscillate together; density is constant. In a +s wave, δB and u have opposite signs.':'Density and fluid velocity are distinct fields. A crest moves around the ring, but individual parcels move only a small distance about equilibrium.';
 el('dispersion-caption').textContent='Selected harmonic: k = '+fmt(k)+', ω = '+fmt(w)+', phase-speed magnitude ω/k = '+fmt(w/k)+', group speed (positive branch) dω/dk = '+fmt(g)+'. '+(model.kind==='langmuir'?'The frequency has a finite value at k=0, unlike acoustic and Alfvén waves.':'The straight relation means adjacent harmonics travel at the same speed in this ideal limit.');
 const maxKL=model.kind==='langmuir'?Math.max(...initial.map(z=>W.k(model,z.m)))*model.c/(Math.sqrt(3)*model.omega_p):0;
 el('validity').textContent=model.kind==='langmuir'?'Largest kλD ≈ '+fmt(maxKL)+'. '+(maxKL>.3?'Outside the small-kλD regime: the warm-fluid curve is an illustration, not a quantitatively reliable kinetic dispersion.':'Small kλD regime; Landau damping is still omitted.'):'Linear, homogeneous, nondissipative model. The ring does not include global tokamak curvature, shear, boundaries or radial transport.';
 el('angle-value').textContent=el('angle').value+'°';
}
function render(){
 if(!model||!initial)return;
 let t=duration*player.progress,states;
 if(imported){const sample=W.nearest(imported.samples,t);t=sample.t;states=sample.states}else states=W.exact(model,initial,t);
 const B=bounds();drawRing(states,B);drawProfiles(states,B);drawDispersion();
 const E0=W.energy(model,initial),E=W.energy(model,states),energyError=E0===0?0:(E-E0)/E0;
 el('time-value').textContent=fmt(t)+' / '+fmt(duration);el('time-value').title='Normalized time; illustrative physical time '+fmt(3*t)+' μs';
 el('readout').textContent=names[model.kind]+' · '+(imported?'Julia-format CSV samples':'Exact reference · slowed playback')+' · t = '+fmt(t)+' (normalized; '+fmt(3*t)+' μs at reference scales) · Δenergy/E₀ = '+energyError.toExponential(2)+(imported?' · modal error vs exact = '+W.modalError(states,W.exact(model,initial,t)).toExponential(2):'');
 el('angle-value').textContent=el('angle').value+'°';
}
function configure(){
 player.pause();makeModel();updateLabels();player.seek(0)
}
for(const id of inputs)el(id).addEventListener('input',()=>{
 if(imported)return;
 if(id==='model'&&el('model').value!==lastModel){lastModel=el('model').value;el('speed').value=defaults[lastModel]}
 configure()
});
el('play').onclick=()=>player.toggle();el('restart').onclick=()=>{player.pause();player.seek(0);player.play()};
el('time').oninput=()=>player.seek(+el('time').value);el('angle').oninput=render;
el('load').addEventListener('change',async()=>{
 const file=el('load').files?.[0];if(!file)return;
 try{
   if(file.size>20e6)throw Error('Wave CSV exceeds 20 MB');
   const data=W.parseCSV(await file.text());
   player.pause();imported=data;model=data.model;initial=data.initial;duration=data.samples.at(-1).t;
   inputs.forEach(id=>el(id).disabled=true);document.body.classList.add('is-imported');el('model').value=model.kind;
   el('source').textContent='Source: '+file.name+' · '+data.samples.length+' stored Julia-format samples; c = '+fmt(model.c)+', Ωp = '+fmt(model.omega_p)+', L = '+fmt(model.L)+'. Wave controls are fixed to the saved run.';
   el('error').textContent='';updateLabels();player.seek(0)
 }catch(e){el('error').textContent=e.message}
});
el('reset').onclick=()=>{
 imported=null;inputs.forEach(id=>el(id).disabled=false);document.body.classList.remove('is-imported');
 el('model').value=lastModel;el('load').value='';el('source').textContent='Source: exact analytical browser reference.';el('error').textContent='';configure()
};
const selected=query.get('model');
if(Object.hasOwn(names,selected)){el('model').value=selected;lastModel=selected;el('speed').value=defaults[selected]}
configure();
})();
