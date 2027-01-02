const test=require('node:test'),assert=require('node:assert/strict');
const W=require('../laboratory/02_collective_dynamics/wave_analysis.js');
const models=[{kind:'acoustic',c:.6,omega_p:0,L:2*Math.PI},{kind:'langmuir',c:.35,omega_p:8,L:2*Math.PI},{kind:'alfven',c:1.5,omega_p:0,L:2*Math.PI}];
const near=(a,b,tol=1e-9)=>assert.ok(Math.abs(a-b)<tol,`${a} vs ${b}`);
test('exact reference: dispersion, travelling directions, standing nodes, energy',()=>{
 for(const model of models){
   const m=3,A=.04,k=W.k(model,m),w=W.omega(model,m),t=.37,x=.8,sign=model.kind==='alfven'?-1:1;
   near(w*w,model.omega_p**2+(k*model.c)**2);
   for(const direction of ['right','left']){
     const init=W.launch(model,m,A,direction),d=direction==='right'?1:-1,z=W.exact(model,init,t),f=W.field(model,z,x);
     near(f.perturbation,sign*A*Math.cos(k*x-d*w*t));
     near(f.velocity,d*A*w/k*Math.cos(k*x-d*w*t));
     near(f.displacement,-A/k*Math.sin(k*x-d*w*t));near(W.energy(model,z),W.energy(model,init));
   }
   const init=W.launch(model,m,A,'standing'),f=W.field(model,W.exact(model,init,Math.PI/(2*w)),x);
   near(f.perturbation,0); assert.ok(Math.abs(f.velocity)>0);
 }
 near(W.group({...models[1],c:0},3),0);
});
test('field derivatives obey continuity, momentum, Poisson or induction/tension; two modes superpose',()=>{
 const h=1e-5;
 for(const model of models){
   const init=W.launch(model,3,.04,'standing',true),t=.45,x=1.2;
   const f=(t,x)=>W.field(model,W.exact(model,init,t),x),now=f(t,x),tp=f(t+h,x),tm=f(t-h,x),xp=f(t,x+h),xm=f(t,x-h);
   const get=(a,b,key)=>(a[key]-b[key])/(2*h);
   const sign=model.kind==='alfven'?-1:1;
   near(sign*get(tp,tm,'perturbation'),-get(xp,xm,'velocity'),1e-7);
   near(get(tp,tm,'velocity'),-(model.c**2)*sign*get(xp,xm,'perturbation')+now.electricAcceleration,1e-7);
   near(get(xp,xm,'electricAcceleration'),model.omega_p**2*sign*now.perturbation,1e-7);
   near(get(tp,tm,'displacement'),now.velocity,1e-7);
   const a=W.field(model,W.exact(model,[init[0]],t),x),b=W.field(model,W.exact(model,[init[1]],t),x);
   near(now.perturbation,a.perturbation+b.perturbation);near(now.velocity,a.velocity+b.velocity);
 }
});
test('independent real-valued RK4 benchmark converges at fourth order against exact modal reference',()=>{
 // This verifies the equation and benchmark used in Julia, not execution of Julia source.
 for(const model of models){
   const init=W.launch(model,3,.04,'standing',true),T=2*Math.PI/W.omega(model,3),ref=W.exact(model,init,T);
   const errors=[32,64,128].map(n=>{
     const h=T/n;
     const z=init.map(z=>{
       const k=W.k(model,z.m),w=W.omega(model,z.m);
       const rhs=a=>[k*a[3],-k*a[2],w*w/k*a[1],-w*w/k*a[0]];
       const add=(a,b,c)=>a.map((v,i)=>v+c*b[i]);
       let a=[...z.q,...z.u];
       for(let j=0;j<n;j++){const f=rhs(a),g=rhs(add(a,f,h/2)),r=rhs(add(a,g,h/2)),s=rhs(add(a,r,h));a=a.map((v,i)=>v+h*(f[i]+2*g[i]+2*r[i]+s[i])/6)}
       return {m:z.m,q:a.slice(0,2),u:a.slice(2)}
     });return W.modalError(z,ref)
   });
   assert.ok(errors[0]/errors[1]>12&&errors[0]/errors[1]<20);
   assert.ok(errors[1]/errors[2]>12&&errors[1]/errors[2]<20);
   console.log(model.kind,'RK4 errors',errors.map(e=>e.toExponential(3)).join(', '),'ratios',(errors[0]/errors[1]).toFixed(2),(errors[1]/errors[2]).toFixed(2))
 }
});
test('imports Julia-format modal CSV, preserves order, nearest actual sample, rejects invalid rows',()=>{
 const model=models[1],initial=W.launch(model,2,.03,'right',true),header='model,c,omega_p,L,t,harmonic,q_re,q_im,u_re,u_im';
 const rows=[0,.1,.2].flatMap(t=>W.exact(model,initial,t).map(z=>[model.kind,model.c,model.omega_p,model.L,t,z.m,...z.q,...z.u].join(',')));
 const run=W.parseCSV([header,...rows].join('\n'));
 assert.equal(run.samples.length,3);near(W.nearest(run.samples,.18).t,.2);
 near(W.modalError(run.samples[2].states,W.exact(model,run.initial,.2)),0);
 assert.throws(()=>W.parseCSV([header,...rows,rows[0]].join('\n')));
 assert.throws(()=>W.parseCSV([header,rows[0],rows[0]].join('\n')));
 assert.throws(()=>W.parseCSV(header+'\nlangmuir,.35,8,6.28,0,999999999,.1,0,0,0'));
});

test('wave page initialises selected branch; play/pause, model, and uploaded data controls are wired',async()=>{
 const fs=require('node:fs'),path=require('node:path'),vm=require('node:vm');
 const root=path.join(__dirname,'../laboratory/02_collective_dynamics'),html=fs.readFileSync(path.join(root,'linear_waves.html'),'utf8'),nodes={},frames=new Map();let frameId=0;
 class Node {
   constructor(tag,attrs){this.value=(attrs.match(/\bvalue="([^"]*)"/)||[])[1]||'';this.checked=false;this.disabled=false;this.hidden=/\bhidden\b/.test(attrs);this.attrs={};this.listeners={};this.textContent='';this.width=+(attrs.match(/\bwidth="([^"]*)"/)||[])[1]||640;this.height=+(attrs.match(/\bheight="([^"]*)"/)||[])[1]||420;}
   addEventListener(type,fn){this.listeners[type]=fn}setAttribute(k,v){this.attrs[k]=v}
   getContext(){if(!this.ctx){this.ctx={};for(const k of ['clearRect','beginPath','lineTo','moveTo','stroke','fill','arc','fillText'])this.ctx[k]=()=>{}}return this.ctx}
 }
 for(const m of html.matchAll(/<([\w-]+)([^>]*\bid="([^"]+)"[^>]*)>/g))nodes[m[3]]=new Node(m[1],m[2]);
 for(const m of html.matchAll(/<select[^>]*id="([^"]+)"[^>]*>([\s\S]*?)<\/select>/g))nodes[m[1]].value=(m[2].match(/<option value="([^"]+)"/)||[])[1];
 let document={body:{classList:{add(){},remove(){}}},getElementById:id=>{assert.ok(nodes[id],id);return nodes[id]}};
 const context=vm.createContext({document,location:{search:'?model=langmuir'},URLSearchParams,requestAnimationFrame:cb=>{frames.set(++frameId,cb);return frameId},cancelAnimationFrame:id=>frames.delete(id),console});
 for(const m of html.matchAll(/<script src="([^"]+)"><\/script>/g))vm.runInContext(fs.readFileSync(path.join(root,m[1]),'utf8'),context,{filename:m[1]});
 assert.equal(nodes.model.value,'langmuir');assert.equal(nodes['plasma-control'].hidden,false);
 nodes.play.onclick();
 for(const t of [0,250]){const [key,cb]=frames.entries().next().value;frames.delete(key);cb(t)}
 assert.ok(+nodes.time.value>0);nodes.play.onclick();assert.equal(nodes.play.textContent,'Play');
 nodes.model.value='alfven';nodes.model.listeners.input();assert.equal(nodes['plasma-control'].hidden,true);assert.match(nodes.readout.textContent,/Shear Alfvén/);
 const model=models[0],init=W.launch(model,3,.04),rows=[0,.1].flatMap(t=>W.exact(model,init,t).map(z=>[model.kind,model.c,model.omega_p,model.L,t,z.m,...z.q,...z.u].join(',')));
 nodes.load.files=[{size:1000,name:'acoustic.csv',text:async()=>['model,c,omega_p,L,t,harmonic,q_re,q_im,u_re,u_im',...rows].join('\n')}];
 await nodes.load.listeners.change();assert.equal(nodes.model.disabled,true);assert.match(nodes.readout.textContent,/Julia-format CSV samples/);
 nodes.reset.onclick();assert.equal(nodes.model.disabled,false);assert.equal(nodes.model.value,'alfven');assert.match(nodes.readout.textContent,/Exact reference/);
});
