/* Fit the same sample moments as Julia. No independence assumption over times. */
(function(root){
function mean(x){return x.reduce((s,v)=>s+v,0)/x.length}
function fit(t,variance,dr,batch,start,end){
  const k=t.map((v,i)=>i).filter(i=>t[i]>=start&&t[i]<=end);
  if(k.length<3)return null;
  const x=k.map(i=>t[i]), X=mean(x), xx=x.reduce((s,v)=>s+(v-X)**2,0);
  const slope=w=>{const y=k.map(i=>w[i]),Y=mean(y);return y.reduce((s,v,i)=>s+(x[i]-X)*(v-Y),0)/xx};
  const D=slope(variance)/2, V=slope(dr), bd=batch.map(b=>slope(b)/2), B=mean(bd);
  const se=Math.sqrt(bd.reduce((s,v)=>s+(v-B)**2,0)/(bd.length-1)/bd.length);
  const y=k.map(i=>variance[i]), Y=mean(y), intercept=Y-2*D*X;
  const ss=y.reduce((s,v)=>s+(v-Y)**2,0);
  const R2=ss?1-y.reduce((s,v,i)=>s+(v-intercept-2*D*x[i])**2,0)/ss:null;
  return {D,V,se,intercept,R2,start:x[0],end:x.at(-1),n:k.length};
}
function diagnostics(d,c,start,end){
  const f=fit(c.t,c.variance,c.mean_dr,c.batch_variance,start,end);
  if(!f)return null;
  const eps=d.r0/d.R0,tau=d.q_safety*d.R0/(d.speed*Math.sqrt(eps)),dur=f.end-f.start;
  const mid=(f.start+f.end)/2,early=fit(c.t,c.variance,c.mean_dr,c.batch_variance,f.start,mid),late=fit(c.t,c.variance,c.mean_dr,c.batch_variance,mid,f.end);
  const ratio=Math.sqrt(Math.max(...c.msd.filter((_,i)=>c.t[i]>=f.start&&c.t[i]<=f.end)))/Math.min(d.r0,d.a-d.r0);
  const warnings=[];
  if(c.nu===0)warnings.push("Collisionless control");
  if(f.start<2*tau)warnings.push("Early orbital transient");
  if(dur<2*tau)warnings.push("Short bounce-scale fit");
  if(c.nu>0&&c.nu*dur/eps<3)warnings.push("Few detrapping-scale intervals");
  if(ratio>.25)warnings.push("Large radial excursion");
  if(c.first_exit_time!==null)warnings.push("Truncated before first boundary crossing");
  if(f.D<=0)warnings.push("Nonpositive slope");
  if(!early||!late)warnings.push("Too few samples for split-window comparison");
  else if(Math.abs(early.D-late.D)>Math.max(2*f.se,.25*Math.abs(f.D)))warnings.push("Split-window disagreement");
  if(f.R2!==null&&f.R2<.9)warnings.push("Weak linearity");
  if(f.se>0&&Math.abs(f.D)<2*f.se)warnings.push("Slope unresolved by batch error");
  if(c.energy_error>1e-3)warnings.push("Energy drift above 0.1%");
  return {...f,tau,bounces:dur/tau,detrapping:c.nu*dur/eps,ratio,early:early?.D,late:late?.D,warnings};
}
root.transportAnalysis={fit,diagnostics};
if(typeof module!=="undefined")module.exports=root.transportAnalysis;
})(typeof window==="undefined"?globalThis:window);
