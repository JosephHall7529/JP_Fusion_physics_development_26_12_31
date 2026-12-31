/* Energy-bin fits and a discrete Maxwellian convolution, shared by the laboratory and Node test. */
(function(root){
const A=root.transportAnalysis||(typeof require!=="undefined"?require("./ensemble_analysis.js"):null);
function analyze(data,c,start,end){
 const groups=c.groups.map(g=>{
   let fit=null;
   if(g.N>=4&&g.variance&&g.batch_variance.length>=2){
     const f=A.diagnostics({...data,speed:g.speed_min??g.speed},{...g,nu:g.nu_min??g.nu,t:c.t,energy_error:c.energy_error,
        first_exit_time:c.first_exit_time},start,end);
     if(f)fit=f;
   }
   return {...g,fit};
 });
 if(!groups.length||groups.some(g=>!g.fit))return {groups,moments:null};
 const L0=groups.reduce((s,g)=>s+g.fraction*g.fit.D,0);
 const L1=groups.reduce((s,g)=>s+g.fraction*g.mean_x*g.fit.D,0);
 const L2=groups.reduce((s,g)=>s+g.fraction*g.mean_x2*g.fit.D,0);
 const mean=groups.reduce((s,g)=>s+g.fraction*g.mean_x,0);
 return {groups,moments:{L0,L1,L2,D_energy:L1/mean,particle_temperature:L1-1.5*L0,energy_temperature:L2-1.5*L1}};
}
root.thermalAnalysis={analyze};
if(typeof module!=="undefined")module.exports=root.thermalAnalysis;
})(typeof window==="undefined"?globalThis:window);
