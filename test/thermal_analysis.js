// Run: node test/thermal_analysis.js
const assert=require("node:assert/strict");
global.window=global;
require("../laboratory/01_particle_dynamics/ensemble_analysis.js");
require("../laboratory/01_particle_dynamics/thermal_example.js");
for(let j=0;j<4;j++)require("../laboratory/01_particle_dynamics/thermal_case_"+j+".js");
const {analyze}=require("../laboratory/01_particle_dynamics/thermal_analysis.js");
const t=Array.from({length:11},(_,i)=>i);
const g=(x,D)=>({N:8,fraction:.5,mean_x:x,mean_x2:x*x,speed:1,nu:1,
  mean_dr:t.map(()=>0),variance:t.map(v=>2*D*v),msd:t.map(v=>2*D*v),
  batch_variance:[t.map(v=>2*D*v),t.map(v=>2*D*v)]});
const d={r0:.5,a:1,R0:3,q_safety:1};
const c={t,groups:[g(1,1),g(2,3)],energy_error:0,first_exit_time:null};
const m=analyze(d,c,0,10).moments;
for(const [key,value] of Object.entries({L0:2,L1:3.5,L2:6.5,D_energy:3.5/1.5,particle_temperature:.5,energy_temperature:1.25}))
 assert.ok(Math.abs(m[key]-value)<1e-12,key);
assert.equal(analyze(d,c,0,1).moments,null);
const example=window.thermalExample;
for(const c of example.cases){
 assert.equal(c.groups.reduce((s,g)=>s+g.N,0),example.N);
 assert.ok(Math.abs(c.groups.reduce((s,g)=>s+g.energy_fraction,0)-1)<1e-12);
 assert.equal(c.tracks.length,c.t.length);
 assert.ok(c.tracks.every(frame=>frame.length===c.track_energy.length));
 assert.ok(analyze(example,c,1000,2000).moments);
}
assert.equal(example.cases[0].model,"coulomb");
assert.equal(example.cases[3].model,"constant");
assert.ok(example.cases[2].groups[0].nu>example.cases[2].groups.at(-1).nu);
assert.ok(example.cases[3].groups.every(g=>Math.abs(g.nu-example.cases[3].nu_th)<1e-12));
console.log("Thermal convolution and four bundled datasets passed.");
