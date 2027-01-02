/* Run from repo root: node --test test/orbit_laboratory.test.js */
const test=require('node:test'),assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),vm=require('node:vm');
const root=path.join(__dirname,'../laboratory/01_particle_dynamics');
const M=require(path.join(root,'orbit_mechanisms.js')),P=require(path.join(root,'orbit_playback.js'));
const p={E:.005,vpar:.12,vperp:.12,T:80,q0:1,qa:3,field:'tor',reference:'noE'};
const all={stream:true,edrift:true,grad:true,curv:true},none={stream:false,edrift:false,grad:false,curv:false};
const close=(a,b,tol=1e-10)=>assert.ok(Math.abs(a-b)<tol,`${a} != ${b}`);
function clock(){let id=0;const frames=new Map();return {frames,request:fn=>{frames.set(++id,fn);return id},cancel:id=>frames.delete(id),tick(t){for(const [id,fn] of [...frames]){frames.delete(id);fn(t)}}}}
test('playback advances, pauses, resumes, seeks, completes and restarts',()=>{
  const c=clock(),states=[];let frame=1;
  const player=P.createPlayback({durationMs:1000,requestFrame:c.request,cancelFrame:c.cancel,onFrame:x=>frame=x,onState:s=>states.push(s)});
  player.play();assert.equal(frame,0);c.tick(0);c.tick(16);close(frame,.016);
  player.pause();assert.equal(c.frames.size,0);c.tick(100);close(frame,.016);
  player.play();c.tick(1000);c.tick(1100);close(frame,.116);
  player.seek(.5);c.tick(1500);c.tick(1600);close(frame,.6);
  c.tick(2100);assert.equal(frame,1);assert.equal(player.playing,false);
  player.play();assert.equal(frame,0);assert.equal(player.playing,true);assert.ok(states.includes(false));
});
test('isolated motions have the expected direction and magnitude',()=>{
  const t=40;
  const e=M.reducedPoint(t,p,{...none,edrift:true});close(e.x[1],3*(Math.exp(-p.E*t/3)-1));close(e.x[2],0);
  const g=M.reducedPoint(t,p,{...none,grad:true});close(g.x[2],p.vperp**2*t/6);
  const c=M.reducedPoint(t,p,{...none,curv:true});close(c.x[2],p.vpar**2*t/3);
  const s=M.reducedPoint(t,p,{...none,stream:true});close(s.x[0],p.vpar*t);close(s.x[1],0);close(s.x[2],0);
  assert.deepEqual(M.reducedPoint(t,p,none).x,[0,0,0]);
});
test('additivity holds at E=0 and the interaction with radial drift is predicted analytically',()=>{
  const zero=M.reducedComparison({...p,E:0},all);
  for(const o of zero.residual)for(const x of o.x)close(x,0);
  const r=M.reducedComparison(p,all),last=r.residual.at(-1),t=last.t,k=p.E/3,excess=Math.expm1(k*t)/k-t;
  close(last.x[0],p.vpar*excess);close(last.x[1],0);close(last.x[2],p.vperp**2/6*excess);
  assert.ok(last.x[0]>0&&last.x[2]>0);
  const w=r.series['without-edrift'].at(-1);assert.equal(w.t,t);assert.ok(r.series.selected.at(-1).x[1]-w.x[1]<0);
  const off=M.reducedComparison(p,none);assert.ok(off.residual.every(o=>o.x.every(x=>x===0)));
});
test('reduced comparisons stop before earliest sampled wall crossing, with matched times',()=>{
  const r=M.reducedComparison({...p,E:.02,T:240},all);
  assert.ok(r.cutoff);const selected=r.series.selected;
  for(const series of Object.values(r.series)){assert.equal(series.length,selected.length);assert.equal(series.at(-1).t,selected.at(-1).t);assert.ok(series.every(o=>Math.hypot(Math.hypot(o.r[0],o.r[1])-3,o.r[2])<1))}
  assert.ok(selected.at(-1).t<r.cutoff.t);
});
test('Boris reference shares launch and time; magnetic-only energy conservation and identical references',()=>{
  const r=M.fullComparison({...p,E:0,field:'uni'});assert.ok(r.errors.every(x=>x<1e-13));
  assert.ok(r.residual.every(o=>o.x.every(x=>x===0)));
  const h=M.fullComparison({...p,field:'hel',reference:'toroidal'});
  assert.deepEqual(h.series.selected[0].r,h.series.baseline[0].r);
  assert.equal(h.series.selected.length,h.series.baseline.length);
  assert.equal(h.series.selected.at(-1).t,h.series.baseline.at(-1).t);
  assert.ok(h.residual.some(o=>o.x.some(x=>Math.abs(x)>1e-4)));
  assert.ok(h.errors.every(Number.isFinite));
});
// Lightweight DOM/canvas and animation harness; does not replace a real browser layout test.
function page(file,search=''){
  const html=fs.readFileSync(path.join(root,file),'utf8'),nodes={},c=clock();
  class Element{
    constructor(tag,attrs=''){this.tag=tag;this.value=(attrs.match(/\bvalue="([^"]*)"/)||[])[1]||'';this.checked=/\bchecked\b/.test(attrs);this.hidden=/\bhidden\b/.test(attrs);this.style={};this.children=[];this.options=[];this.attrs={};this.textContent='';this.dataset={};this.width=+(attrs.match(/\bwidth="([^"]*)"/)||[])[1]||560;this.height=+(attrs.match(/\bheight="([^"]*)"/)||[])[1]||420;}
    setAttribute(k,v){this.attrs[k]=v}append(...v){this.children.push(...v)}replaceChildren(...v){this.children=v}querySelectorAll(){return this.children}
    getContext(){if(!this.ctx){this.ctx={canvas:this};for(const k of ['clearRect','beginPath','setLineDash','lineTo','moveTo','stroke','fill','arc','fillText'])this.ctx[k]=()=>{}}return this.ctx}
  }
  for(const m of html.matchAll(/<([\w-]+)([^>]*\bid="([^"]+)"[^>]*)>/g))nodes[m[3]]=new Element(m[1],m[2]);
  for(const m of html.matchAll(/<select[^>]*id="([^"]+)"[^>]*>([\s\S]*?)<\/select>/g)){
    const o=[...m[2].matchAll(/<option([^>]*)>/g)].map(x=>new Element('option',x[1]));nodes[m[1]].options=o;nodes[m[1]].value=(o.find((_,i)=>/<option[^>]*selected/.test([...m[2].matchAll(/<option([^>]*)>/g)][i][0]))||o[0]).value;
  }
  if(nodes.presets)for(const m of html.matchAll(/<button data-preset="([^"]+)"/g)){const b=new Element('button');b.dataset.preset=m[1];nodes.presets.children.push(b)}
  const document={getElementById:id=>{assert.ok(nodes[id],`missing element: ${id}`);return nodes[id]},createElement:tag=>new Element(tag),createTextNode:s=>s};
  const context=vm.createContext({document,location:{search},URLSearchParams,requestAnimationFrame:c.request,cancelAnimationFrame:c.cancel,console});
  for(const m of html.matchAll(/<script(?: src="([^"]+)")?>([\s\S]*?)<\/script>/g))vm.runInContext(m[1]?fs.readFileSync(path.join(root,m[1]),'utf8'):m[2],context,{filename:m[1]||file});
  return {nodes,clock:c};
}
test('toroidal page playback actually updates slider; pause, scrub and restart work',()=>{
  const {nodes:n,clock:c}=page('toroidal_orbit.html');
  n.play.onclick();c.tick(0);c.tick(16);assert.ok(+n.p.value>0);assert.equal(n.play.textContent,'Pause');
  n.play.onclick();const saved=n.p.value;c.tick(250);assert.equal(n.p.value,saved);assert.equal(n.play.textContent,'Play');
  n.p.value='.75';n.p.oninput();assert.equal(n['progress-value'].value,'75%');n.restart.onclick();assert.equal(+n.p.value,0);
});
test('full lab controls render, presets change physics, ablation and spatial view work, helical link opens full mode',()=>{
  const {nodes:n,clock:c}=page('full_orbit.html');
  assert.equal(n.effects.children.length,4);assert.match(n['interaction-values'].textContent,/Non-additive residual/);
  n.presets.children.find(b=>b.dataset.preset==='stream').onclick();assert.equal(n.edrift.checked,false);
  assert.match(n['interaction-values'].textContent,/Δs 0  ·  ΔR 0  ·  ΔZ 0/);
  n.presets.children.find(b=>b.dataset.preset==='all').onclick();assert.equal(n.edrift.checked,true);
  n.ablation.value='grad';n.ablation.onchange();assert.ok(n.legend.children.some(e=>e.children.includes('Without Grad-B drift')));
  n['flat-axis'].value='distance';n['flat-axis'].onchange();
  n.play.onclick();c.tick(0);c.tick(200);assert.ok(+n.progress.value>0);n.play.onclick();
  n['mode-full'].onclick();assert.equal(n['effects-section'].hidden,true);assert.match(n.status.textContent,/Boris/);
  n.field.value='hel';n.field.onchange();assert.equal(n['helical-controls'].hidden,false);
  const hel=page('full_orbit.html','?mode=full&field=hel').nodes;
  assert.equal(hel.field.value,'hel');assert.equal(hel['mode-full'].attrs['aria-pressed'],'true');assert.equal(hel['helical-controls'].hidden,false);
});
