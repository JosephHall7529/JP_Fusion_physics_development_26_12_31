(function(){
'use strict';
const A=MHDAnalysis,$=id=>document.getElementById(id),B=A.branches,cols=['#ae3a2f','#17678b','#7650a1'],names=['Fast','Slow','Shear Alfvén'],physics=['cs','va','theta','harmonic','launch','periods',...B],num=id=>Number($(id).value);
let imported=null,model,initial,duration,progress=0,filename='';
const fmt=(x,n=3)=>Number(x).toFixed(n),context=id=>$(id).getContext('2d');
const playback=OrbitPlayback.createPlayback({durationMs:14000,initial:0,onFrame:p=>{progress=p; $('time').value=p;render()},onState:playing=>{$('play').textContent=playing?'Pause':'Play';$('play').setAttribute('aria-pressed',String(playing))}});
function line(c,points,color,width=1){if(!points.length)return;c.beginPath();c.strokeStyle=color;c.lineWidth=width;points.forEach(([x,y],i)=>i?c.lineTo(x,y):c.moveTo(x,y));c.stroke()}
function text(c,s,x,y,color='#34465a',size=13){c.fillStyle=color;c.font=size+'px system-ui';c.fillText(s,x,y)}
function clear(id){const c=context(id);c.clearRect(0,0,c.canvas.width,c.canvas.height);return c}
function arrow(c,a,b,color,width=1.6){const dx=b[0]-a[0],dy=b[1]-a[1],l=Math.hypot(dx,dy);if(l<1)return;line(c,[a,b],color,width);const t=Math.atan2(dy,dx),h=Math.min(7,l*.45);line(c,[[b[0]-h*Math.cos(t-.45),b[1]-h*Math.sin(t-.45)],b,[b[0]-h*Math.cos(t+.45),b[1]-h*Math.sin(t+.45)]],color,width)}
function rings(modes){const c=clear('ring'),W=c.canvas.width,H=c.canvas.height,ang=num('angle')*Math.PI/180,tilt=.56,scale=77,R=2.65,r=.55;
 const xyz=(p,a=0)=>[(R+r*Math.cos(a))*Math.cos(p),(R+r*Math.cos(a))*Math.sin(p),r*Math.sin(a)];
 function proj([x,y,z]){const xx=x*Math.cos(ang)-y*Math.sin(ang),yy=x*Math.sin(ang)+y*Math.cos(ang);return [W/2+scale*xx,H/2+scale*(tilt*yy-.83*z)]}
 const centre=p=>[R*Math.cos(p),R*Math.sin(p),0],basis=(p,u)=>[-u[0]*Math.sin(p)+u[1]*Math.cos(p),u[0]*Math.cos(p)+u[1]*Math.sin(p),u[2]],add=(a,b,k=1)=>a.map((v,i)=>v+k*b[i]);
 for(let j=0;j<12;j++)line(c,Array.from({length:97},(_,i)=>proj(xyz(2*Math.PI*i/96,j*Math.PI/6))),'#c4d2da',.7);
 for(let j=0;j<24;j++)line(c,Array.from({length:33},(_,i)=>proj(xyz(j*Math.PI/12,2*Math.PI*i/32))),'#d0dbe0',.7);
 const N=160,idx=num('colour'),sample=Array.from({length:N},(_,i)=>A.field(model,modes,model.L*i/N)),max=Math.max(.000001,...sample.map(v=>Math.abs(v[idx])));
 for(let i=0;i<N;i++){const p=2*Math.PI*i/N,v=sample[i][idx]/max,colour=v>=0?'rgba(181,57,44,'+(.2+.8*Math.abs(v))+')':'rgba(32,105,168,'+(.2+.8*Math.abs(v))+')';line(c,[proj(centre(p)),proj(centre(2*Math.PI*(i+1)/N))],colour,5)}
 const maxu=Math.max(.08,...sample.map(v=>Math.hypot(...v.slice(1,4))));for(let i=0;i<32;i++){const p=2*Math.PI*i/32,v=A.field(model,modes,model.L*i/32),a=centre(p),b=basis(p,v.slice(1,4));arrow(c,proj(a),proj(add(a,b,.36/maxu)),'#253441')}
 const p=Math.PI/3,th=model.theta*Math.PI/180,a=centre(p);arrow(c,proj(a),proj(add(a,basis(p,[Math.cos(th),Math.sin(th),0]),.85)),'#247b55',3);
 text(c,'B₀',...proj(add(a,basis(p,[Math.cos(th),Math.sin(th),0]),1.03)),'#247b55',15);text(c,'Colour scale ±'+max.toExponential(2),18,H-18);text(c,'Velocity arrows: reference scale 0.08 (capped)',18,22);
}
function profiles(modes){const c=clear('profiles'),W=c.canvas.width,H=c.canvas.height,left=78,right=W-15,N=240;
 const data=Array.from({length:N+1},(_,i)=>A.field(model,modes,model.L*i/N)),groups=[{ix:[0],labels:['δρ/ρ₀'],colors:['#247b55']},{ix:[1,2,3],labels:['uₓ','uᵧ','u_z'],colors:['#b24a3b','#17678b','#7650a1']},{ix:[4,5],labels:['δBᵧ/B₀','δB_z/B₀'],colors:['#17678b','#7650a1']}];
 groups.forEach((g,j)=>{const top=20+j*126,mid=top+54,bottom=top+105,max=Math.max(1e-8,...data.flatMap(v=>g.ix.map(i=>Math.abs(v[i])))),x=i=>left+(right-left)*i/N,y=v=>mid-v/max*43;line(c,[[left,mid],[right,mid]],'#b9cad3');line(c,[[left,top+9],[left,bottom]],'#b9cad3');text(c,max.toExponential(1),5,top+13);text(c,'0',42,mid+4);text(c,'−'+max.toExponential(1),2,bottom);g.ix.forEach((idx,l)=>{line(c,data.map((v,i)=>[x(i),y(v[idx])]),g.colors[l],2);text(c,g.labels[l],left+l*115,top-5,g.colors[l])})});for(let i=0;i<=4;i++)text(c,(i/4).toFixed(2),left+(right-left)*i/4-10,H-18);text(c,'s / circumference',W/2-50,H-3);
}
function dispersion(){const c=clear('dispersion'),W=c.canvas.width,H=c.canvas.height,l=62,r=W-24,t=25,b=H-47,ymax=Math.hypot(model.cs,model.va)*1.12,x=th=>l+(r-l)*th/90,y=v=>b-(b-t)*v/ymax;
 for(let j=0;j<=4;j++){const v=ymax*j/4;line(c,[[l,y(v)],[r,y(v)]],'#e1e7eb');text(c,fmt(v,2),9,y(v)+4)}
 for(let j=0;j<=3;j++){const th=j*30;line(c,[[x(th),t],[x(th),b]],'#e1e7eb');text(c,th+'°',x(th)-10,b+20)}line(c,[[x(model.theta),t],[x(model.theta),b]],'#526272',1.4);
 B.forEach((br,j)=>{line(c,Array.from({length:91},(_,th)=>[x(th),y(A.speeds({...model,theta:th})[br])]),cols[j],2.7);c.beginPath();c.fillStyle=cols[j];c.arc(x(model.theta),y(A.speeds(model)[br]),4,0,2*Math.PI);c.fill();text(c,names[j],l+j*166,16,cols[j])});text(c,'Angle between k and B₀',W/2-85,H-4);text(c,'c / vref',8,14);
}
function render(){if(!model)return;const requested=duration*progress,f=imported?A.nearest(imported.frames,requested):null,t=f?f.t:requested,modes=f?f.modes:A.exact(model,initial,t),e=A.energy(modes),e0=A.energy(initial),be=A.branchEnergy(model,modes),sp=A.speeds(model);
 $('time-value').textContent=fmt(t,2)+' τ · '+fmt(t*3,1)+' μs';$('angle-value').textContent=num('angle')+'°';
 $('branches').innerHTML=B.map((br,j)=>{let v=A.eigenmode(model,br).v,frac=v[1]**2/(v[1]**2+v[2]**2+v[3]**2);return '<tr><td style="color:'+cols[j]+'">'+names[j]+'</td><td>'+fmt(sp[br])+'</td><td>'+fmt(A.k(model,modes[0].h)*sp[br])+'</td><td>'+fmt(100*frac,1)+'%</td><td>'+(e?fmt(100*be[br]/e,1)+'%':'—')+'</td></tr>'}).join('');
 const err=imported?A.error(modes,A.exact(model,initial,t)):0;const actualMax=Math.max(...Array.from({length:129},(_,i)=>Math.max(...A.field(model,modes,model.L*i/128).map(Math.abs))));let note=model.theta===90?'Slow and shear branches are stationary in this limit. ':model.theta===0&&Math.abs(model.cs-model.va)<1e-10?'Parallel equal-speed degeneracy: basis choice is not unique. ':'';
 if(actualMax>.15)note+='Some perturbations are large relative to reference units; reduce amplitudes for the linear approximation. ';
 if(sp.slow>0&&sp.slow*duration*A.k(model,modes[0].h)<2*Math.PI)note+='This window is shorter than one slow-wave period. Increase the time window or move away from 90°. ';
 $('validity').textContent=note;$('diagnostic').textContent='Mean energy '+e.toExponential(4)+' · relative change '+(e0?((e-e0)/e0).toExponential(2):'—')+(imported?' · max modal error vs exact '+err.toExponential(2):' · exact linear reference')+(modes.length>1?' · frequency shown for first harmonic m='+modes[0].h:'');
 rings(modes);profiles(modes);
}
function sync(){playback.pause();model=imported?imported.model:{cs:num('cs'),va:num('va'),theta:num('theta'),L:2*Math.PI};initial=imported?imported.frames[0].modes:A.initial(model,num('harmonic'),Object.fromEntries(B.map(b=>[b,num(b)])),$('launch').value);duration=imported?imported.frames.at(-1).t:num('periods')*2*Math.PI/(A.k(model,num('harmonic'))*A.speeds(model).fast);
 for(const id of physics)$(id).disabled=!!imported;for(const id of ['cs','va','theta','harmonic','periods',...B]){$(id+'-value').textContent=imported?(['cs','va','theta'].includes(id)?fmt(model[id],2)+(id==='theta'?'°':''):id==='harmonic'?initial.map(m=>m.h).join(', '):'CSV'):num(id)+(id==='theta'?'°':'')}
 $('source').textContent=imported?'Source: imported numerical samples from '+filename+'. Parameters shown are from the file.':'Source: exact analytical browser reference.';dispersion();playback.seek(0);
}
physics.forEach(id=>$(id).addEventListener('input',sync));$('launch').addEventListener('change',sync);$('play').addEventListener('click',()=>playback.toggle());$('restart').addEventListener('click',()=>{playback.pause();playback.seek(0)});$('time').addEventListener('input',()=>{playback.pause();playback.seek(num('time'))});['angle','colour'].forEach(id=>$(id).addEventListener('input',render));$('colour').addEventListener('change',render);
$('load').addEventListener('change',async()=>{const file=$('load').files[0];if(!file)return;try{const data=A.parseCSV(await file.text());imported=data;filename=file.name;$('error').textContent='';sync()}catch(e){$('error').textContent=e.message}});$('reset').addEventListener('click',()=>{imported=null;$('load').value='';$('error').textContent='';sync()});
sync();
})();
