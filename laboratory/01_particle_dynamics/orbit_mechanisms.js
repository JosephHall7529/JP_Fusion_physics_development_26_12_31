/* Normalised, restricted toroidal GC model and independent midpoint Boris viewer.
   Canonical SI numerical models are in src/GuidingCentre.jl and src/FullOrbit.jl. */
(function(root,factory){if(typeof module==='object'&&module.exports)module.exports=factory();else root.OrbitMechanisms=factory()})(globalThis,function(){
  const R0=3, keys=['stream','edrift','grad','curv'];
  const add=(a,b)=>a.map((x,i)=>x+b[i]), sub=(a,b)=>a.map((x,i)=>x-b[i]), mul=(a,s)=>a.map(x=>x*s),dot=(a,b)=>a.reduce((s,x,i)=>s+x*b[i],0),cross=(a,b)=>[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]];
  const outside=r=>Math.hypot(Math.hypot(r[0],r[1])-R0,r[2])>=1;
  function reducedPoint(t,p,f){
    const k=f.edrift?p.E/R0:0, R=R0*Math.exp(-k*t);
    const I=k===0?t:Math.expm1(k*t)/k;
    const phi=f.stream?p.vpar/R0*I:0;
    const z=(f.grad?p.vperp*p.vperp/(2*R0)*I:0)+(f.curv?p.vpar*p.vpar/R0*t:0);
    const r=[R*Math.cos(phi),R*Math.sin(phi),p.vperp+z];
    return {t,r,x:[R0*phi,R-R0,z],R,phi};
  }
  function reducedComparison(p,f){
    const base={stream:!!f.stream,edrift:false,grad:false,curv:false};
    const definitions=[{key:'selected',flags:{...f}},{key:'baseline',flags:base}];
    for(const key of keys.filter(k=>f[k])){
      definitions.push({key:'without-'+key,flags:{...f,[key]:false}});
      if(key!=='stream')definitions.push({key:'only-'+key,flags:{...base,[key]:true}});
    }
    const series=Object.fromEntries(definitions.map(d=>[d.key,[]])),additive=[],residual=[];
    const n=Math.max(1,Math.ceil(p.T/.2)); let cutoff=null;
    for(let i=0;i<=n;i++){
      const t=p.T*i/n, points=definitions.map(d=>reducedPoint(t,p,d.flags));
      const hit=points.findIndex(o=>outside(o.r));
      if(hit>=0){cutoff={key:definitions[hit].key,t};break}
      definitions.forEach((d,j)=>series[d.key].push(points[j]));
      // Independent terms from the same stationary launch, not streaming-conditioned overlays.
      let a=[0,0,0];
      for(const key of keys.filter(k=>f[k]))a=add(a,reducedPoint(t,p,{[key]:true}).x);
      additive.push({t,x:a});residual.push({t,x:sub(points[0].x,a)});
    }
    return {series,additive,residual,cutoff,mode:'reduced',p,flags:{...f}};
  }
  function rates(p,f,o){
    return {stream:[f.stream?R0*p.vpar/o.R:0,0,0],edrift:[0,f.edrift?-p.E*o.R/R0:0,0],grad:[0,0,f.grad?p.vperp*p.vperp/(2*o.R):0],curv:[0,0,f.curv?p.vpar*p.vpar/R0:0]};
  }
  function field(r,p,kind){
    if(kind==='uni')return [0,1,0];
    const [x,y,z]=r,R=Math.hypot(x,y),u=R-R0,rr=Math.hypot(u,z),base=mul([-y,x,0],R0/(R*R));
    if(kind!=='hel')return base;
    const q=p.q0+(p.qa-p.q0)*rr*rr,C=R0/(q*Math.sqrt(R0*R0-rr*rr));
    return add(base,[-C*z*x/(R*R),-C*z*y/(R*R),C*u/R]);
  }
  function boris(r,v,h,E,p,kind){
    const rh=add(r,mul(v,h/2)),u=add(v,[0,0,E*h/2]),tau=mul(field(rh,p,kind),h/2),sigma=mul(tau,2/(1+dot(tau,tau)));
    const vn=add(add(u,cross(add(u,cross(u,tau)),sigma)),[0,0,E*h/2]);
    return [add(rh,mul(vn,h/2)),vn];
  }
  function fullComparison(p){
    const refKind=p.reference==='toroidal'?'tor':p.reference==='uniform'?'uni':p.field;
    const refE=p.reference==='noE'?0:p.E;
    const specs=[{key:'selected',kind:p.field,E:p.E},{key:'baseline',kind:refKind,E:refE}];
    const states=specs.map(()=>({r:[R0,0,0],v:[p.vperp,p.vpar,0],phi:0,prev:0,gphi:0,gprev:0,g0:null,err:0}));
    const series={selected:[],baseline:[]},residual=[];
    const n=Math.max(1,Math.ceil(p.T/.04)),h=p.T/n,U0=(p.vpar*p.vpar+p.vperp*p.vperp)/2;let cutoff=null;
    for(let i=0;i<=n;i++){
      const t=i*h,hit=states.findIndex(s=>outside(s.r));
      if(hit>=0){cutoff={key:specs[hit].key,t};break}
      specs.forEach((spec,j)=>{
        const s=states[j],r=s.r,v=s.v,a=Math.atan2(r[1],r[0]);
        s.phi+=Math.atan2(Math.sin(a-s.prev),Math.cos(a-s.prev));s.prev=a;
        const b=field(r,p,spec.kind),g=add(r,mul(cross(v,b),1/dot(b,b))),ga=Math.atan2(g[1],g[0]);
        if(s.g0===null){s.g0=g;s.gprev=ga}
        s.gphi+=Math.atan2(Math.sin(ga-s.gprev),Math.cos(ga-s.gprev));s.gprev=ga;
        const x=[R0*s.phi,Math.hypot(r[0],r[1])-R0,r[2]],gx=[R0*s.gphi,Math.hypot(g[0],g[1])-Math.hypot(s.g0[0],s.g0[1]),g[2]-s.g0[2]];
        series[spec.key].push({t,r,x,g,gx});
        s.err=Math.max(s.err,Math.abs(dot(v,v)/2-U0-spec.E*r[2]));
        if(i<n)[s.r,s.v]=boris(r,v,h,spec.E,p,spec.kind);
      });
      residual.push({t,x:sub(series.selected.at(-1).x,series.baseline.at(-1).x)});
    }
    return {series,residual,cutoff,mode:'full',p,refKind,refE,errors:states.map(s=>s.err),h};
  }
  return {keys,reducedPoint,reducedComparison,rates,fullComparison,field,boris};
});
