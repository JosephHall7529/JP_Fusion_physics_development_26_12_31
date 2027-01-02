const test=require('node:test'),assert=require('node:assert/strict');
const A=require('../laboratory/02_collective_dynamics/mhd_analysis.js'),near=(a,b,tol=1e-10)=>assert.ok(Math.abs(a-b)<tol,`${a} vs ${b}`),model={cs:.7,va:1.5,theta:45,L:2*Math.PI};
test('six orthonormal eigenvectors satisfy symmetric MHD matrix for limiting and oblique angles',()=>{
 for(const theta of [0,.001,30,45,89.999,90])for(const [cs,va] of [[.7,1.5],[1.5,.7],[1,1]]){
  const m={cs,va,theta,L:2*Math.PI},sp=A.speeds(m),M=A.matrix(m),pairs=A.branches.flatMap(b=>[1,-1].map(d=>A.eigenmode(m,b,d)));
  for(const [i,p] of pairs.entries()){for(const [j,q] of pairs.entries())near(p.v.reduce((s,x,k)=>s+x*q.v[k],0),i===j?1:0);M.forEach((row,j)=>near(row.reduce((s,x,k)=>s+x*p.v[k],0),p.lambda*p.v[j]))}
  near(sp.fast**2+sp.slow**2,cs**2+va**2);if(theta===90){near(sp.slow,0);near(sp.alfven,0);near(sp.fast,Math.hypot(cs,va))}
  if(theta===0){near(sp.fast,Math.max(cs,va));near(sp.slow,Math.min(cs,va))}
 }
});
test('linear superposition, standing velocity nodes, shear incompressibility and conserved branch energies',()=>{
 const amp={fast:.04,slow:.025,alfven:.025},init=A.initial(model,3,amp,'standing'),f0=A.field(model,init,.2);f0.slice(1,4).forEach(x=>near(x,0));
 const z=A.exact(model,init,2.1),f=A.field(model,z,.25),e=A.branchEnergy(model,z);near(A.energy(z),A.energy(init));for(const b of A.branches)near(e[b],amp[b]**2/4);
 const parts=A.branches.map(b=>A.field(model,A.exact(model,A.initial(model,3,Object.fromEntries(A.branches.map(c=>[c,c===b?amp[b]:0])),'standing'),2.1),.25));f.forEach((x,i)=>near(x,parts.reduce((s,p)=>s+p[i],0)));near(parts[2][0],0);near(parts[2][1],0);near(parts[2][2],0);
});
test('coupled six-state RK4 benchmark converges fourth-order against independent exact reference',()=>{
 const init=[...A.initial(model,3,{fast:.04,slow:.02,alfven:.01}),...A.initial(model,5,{fast:.03,slow:0,alfven:.02},'standing')],T=2*Math.PI/(5*A.speeds(model).fast),ref=A.exact(model,init,T),M=A.matrix(model);
 const errors=[32,64,128].map(n=>{const h=T/n;return A.error(init.map(({h:mode,z})=>{const k=A.k(model,mode),rhs=x=>M.map(row=>row.reduce((p,a,j)=>[p[0]+k*a*x[j][1],p[1]-k*a*x[j][0]],[0,0])),add=(x,y,c)=>x.map((v,i)=>v.map((a,j)=>a+c*y[i][j]));let u=z;for(let i=0;i<n;i++){const a=rhs(u),b=rhs(add(u,a,h/2)),c=rhs(add(u,b,h/2)),d=rhs(add(u,c,h));u=u.map((v,j)=>v.map((x,l)=>x+h*(a[j][l]+2*b[j][l]+2*c[j][l]+d[j][l])/6))}return {h:mode,z:u}}),ref)});
 assert.ok(errors[0]/errors[1]>12&&errors[0]/errors[1]<20);assert.ok(errors[1]/errors[2]>12&&errors[1]/errors[2]<20);console.log('MHD RK4 errors',errors.map(e=>e.toExponential(3)).join(', '),'ratios',errors[0]/errors[1],errors[1]/errors[2])
});
function csv(){const initial=A.initial(model,3,{fast:.04,slow:.025,alfven:.025});return [A.header,...[0,.1,.2].flatMap(t=>A.exact(model,initial,t).map(({h,z})=>[model.cs,model.va,model.theta,model.L,t,h,...z.flat()].join(',')))].join('\n')}
test('validates Julia CSV, sample times and rejects malformed or changing harmonics',()=>{let parsed=A.parseCSV(csv());assert.equal(parsed.frames.length,3);near(A.nearest(parsed.frames,.18).t,.2);near(A.error(parsed.frames[2].modes,A.exact(model,parsed.frames[0].modes,.2)),0);assert.throws(()=>A.parseCSV(csv()+'\n'+csv().split('\n')[1]));assert.throws(()=>A.parseCSV(csv().replace(',0.2,3,',',0.2,4,')));assert.throws(()=>A.parseCSV(csv().replace(',0.2,3,',',0.2,3,NaN,')))});
test('MHD laboratory starts, plays, pauses, scrubs, adds branches and loads numerical samples',async()=>{
 const fs=require('node:fs'),path=require('node:path'),vm=require('node:vm'),root=path.join(__dirname,'../laboratory/02_collective_dynamics'),html=fs.readFileSync(path.join(root,'mhd_waves.html'),'utf8'),nodes={},frames=new Map();let frameId=0;
 class Node{constructor(tag,attrs){this.value=(attrs.match(/\bvalue="([^"]*)"/)||[])[1]||'';this.disabled=false;this.attrs={};this.listeners={};this.textContent='';this.width=+(attrs.match(/\bwidth="([^"]*)"/)||[])[1]||640;this.height=+(attrs.match(/\bheight="([^"]*)"/)||[])[1]||420}addEventListener(t,fn){this.listeners[t]=fn}setAttribute(k,v){this.attrs[k]=v}getContext(){if(!this.ctx){this.ctx={canvas:this};for(const k of ['clearRect','beginPath','lineTo','moveTo','stroke','fill','arc','fillText'])this.ctx[k]=()=>{}}return this.ctx}}
 for(const m of html.matchAll(/<([\w-]+)([^>]*\bid="([^"]+)"[^>]*)>/g))nodes[m[3]]=new Node(m[1],m[2]);
 for(const m of html.matchAll(/<select[^>]*id="([^"]+)"[^>]*>([\s\S]*?)<\/select>/g))nodes[m[1]].value=(m[2].match(/<option value="([^"]+)"/)||[])[1];
 const ctx=vm.createContext({document:{getElementById:id=>{assert.ok(nodes[id],id);return nodes[id]}},requestAnimationFrame:cb=>{frames.set(++frameId,cb);return frameId},cancelAnimationFrame:id=>frames.delete(id)});
 for(const file of ['../01_particle_dynamics/orbit_playback.js','mhd_analysis.js','mhd_lab.js'])vm.runInContext(fs.readFileSync(path.join(root,file),'utf8'),ctx,{filename:file});
 assert.match(nodes.branches.innerHTML,/100.0%/);nodes.play.listeners.click();for(const t of [0,250]){const [key,cb]=frames.entries().next().value;frames.delete(key);cb(t)}assert.ok(+nodes.time.value>0);nodes.play.listeners.click();assert.equal(nodes.play.textContent,'Play');
 nodes.slow.value='.04';nodes.slow.listeners.input();assert.match(nodes.branches.innerHTML,/50.0%/);nodes.theta.value='90';nodes.theta.listeners.input();assert.match(nodes.validity.textContent,/stationary/);
 nodes.time.value=.5;nodes.time.listeners.input();assert.equal(+nodes.time.value,.5);
 nodes.load.files=[{name:'combined.csv',text:async()=>csv()}];await nodes.load.listeners.change();assert.equal(nodes.theta.disabled,true);assert.match(nodes.source.textContent,/combined.csv/);nodes.reset.listeners.click();assert.equal(nodes.theta.disabled,false);
});
