/* Lightweight independent analytical reference and Julia CSV reader.
   No browser PDE integrator; production RK4 lives in src/LinearWaves.jl. */
(function(root,factory){if(typeof module==='object'&&module.exports)module.exports=factory();else root.LinearWaveAnalysis=factory()})(globalThis,function(){
  'use strict';
  function validate(model){
    if(!['acoustic','langmuir','alfven'].includes(model.kind)||![model.c,model.omega_p,model.L].every(Number.isFinite)||model.L<=0||model.c<0||model.omega_p<0||
       (model.kind==='langmuir'?model.omega_p<=0:model.c<=0||model.omega_p!==0))throw Error('Invalid model');
  }
  function k(model,m){if(!Number.isInteger(m)||m<=0)throw Error('Positive integer harmonic required');return 2*Math.PI*m/model.L}
  function omega(model,m){return Math.hypot(model.c*k(model,m),model.omega_p)}
  function group(model,m){return model.c**2*k(model,m)/omega(model,m)}
  function launch(model,m,A,kind='right',neighbor=false){
    validate(model);if(!Number.isFinite(A)||A<0||!['right','left','standing'].includes(kind))throw Error('Invalid launch');
    const hs=neighbor?[m,m+1]:[m],sign=kind==='standing'?0:kind==='left'?-1:1;
    return hs.map(h=>({m:h,q:[A/hs.length,0],u:[sign*omega(model,h)/k(model,h)*A/hs.length,0]}))
  }
  // Apply cos(wt) I + sin(wt) M/w to each independent complex mode.
  function exact(model,initial,t){
    return initial.map(({m,q,u})=>{const K=k(model,m),w=omega(model,m),c=Math.cos(w*t),s=Math.sin(w*t);
      return {m,q:[c*q[0]+K/w*s*u[1],c*q[1]-K/w*s*u[0]],u:[c*u[0]+w/K*s*q[1],c*u[1]-w/K*s*q[0]]}
    })
  }
  function field(model,states,x){
    let q=0,u=0,xi=0,F=0;
    for(const z of states){const K=k(model,z.m),c=Math.cos(K*x),s=Math.sin(K*x);
      const real=z.q[0]*c-z.q[1]*s,imag=z.q[0]*s+z.q[1]*c;
      q+=real;u+=z.u[0]*c-z.u[1]*s;xi-=imag/K;F+=model.omega_p**2*imag/K;
    }
    return {perturbation:model.kind==='alfven'?-q:q,velocity:u,displacement:xi,electricAcceleration:F}
  }
  const norm2=z=>z[0]**2+z[1]**2;
  function energy(model,states){return states.reduce((sum,z)=>sum+(norm2(z.u)+(omega(model,z.m)/k(model,z.m))**2*norm2(z.q))/4,0)}
  function modalError(a,b){
    if(a.length!==b.length)throw Error('Mode count differs');
    return Math.max(...a.map((z,i)=>{const r=b[i];if(z.m!==r.m)throw Error('Mode order differs');return Math.max(Math.hypot(z.q[0]-r.q[0],z.q[1]-r.q[1]),Math.hypot(z.u[0]-r.u[0],z.u[1]-r.u[1]))}))
  }
  function parseCSV(text){
    const lines=text.trim().split(/\r?\n/);
    if(lines.shift()!=='model,c,omega_p,L,t,harmonic,q_re,q_im,u_re,u_im')throw Error('Select a wave CSV exported by 06_linear_waves.jl');
    const samples=[], limit=200000;if(!lines.length||lines.length>limit)throw Error('Empty or oversized wave data');
    let model=null,prev=-Infinity,entry=null;
    for(const line of lines){
      const parts=line.split(',');if(parts.length!==10||parts.slice(1).some(x=>x.trim()===''))throw Error('Malformed row');
      const [kind]=parts,[c,omega_p,L,t,m,qr,qi,ur,ui]=parts.slice(1).map(Number),mm={kind,c,omega_p,L};
      if(![c,omega_p,L,t,m,qr,qi,ur,ui].every(Number.isFinite)||t<0||!Number.isInteger(m)||m<=0||m>256)throw Error('Invalid row or harmonic beyond viewer limit (256)');
      if(!model){validate(mm);if(L<1e-8||L>1e8||c>1e8||omega_p>1e8)throw Error('Imported normalisation outside viewer limits');model=mm}else if(model.kind!==kind||model.c!==c||model.omega_p!==omega_p||model.L!==L)throw Error('Model changes within file');
      if(t<prev)throw Error('Times must be sorted');
      if(t!==prev){entry={t,states:[]};samples.push(entry);prev=t}
      if(entry.states.some(z=>z.m===m))throw Error('Duplicate harmonic at one time');
      entry.states.push({m,q:[qr,qi],u:[ur,ui]})
    }
    if(samples.length<2||Math.abs(samples[0].t)>1e-12||samples.at(-1).t<=0)throw Error('Need initial and subsequent times');
    const harmonics=samples[0].states.map(z=>z.m);
    if(harmonics.length>30||samples.some(a=>a.states.length!==harmonics.length||a.states.some((z,i)=>z.m!==harmonics[i])))throw Error('Inconsistent mode list');
    return {model,samples,initial:samples[0].states};
  }
  function nearest(samples,t){
    let lo=0,hi=samples.length-1;
    while(hi-lo>1){const mid=(lo+hi)>>1;if(samples[mid].t<=t)lo=mid;else hi=mid}
    return Math.abs(samples[lo].t-t)<=Math.abs(samples[hi].t-t)?samples[lo]:samples[hi]
  }
  return {validate,k,omega,group,launch,exact,field,energy,modalError,parseCSV,nearest}
});
