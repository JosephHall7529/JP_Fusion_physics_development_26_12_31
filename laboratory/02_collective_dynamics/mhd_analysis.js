/* Independent analytical polarizations and CSV reader for local ideal MHD. */
(function(root,factory){if(typeof module==='object'&&module.exports)module.exports=factory();else root.MHDAnalysis=factory()})(globalThis,function(){
'use strict';
const branches=['fast','slow','alfven'], directions=[1,-1], S=Math.SQRT1_2;
function validate(m){if(![m.cs,m.va,m.theta,m.L].every(Number.isFinite)||m.cs<=0||m.va<=0||m.L<=0||m.theta<0||m.theta>90)throw Error('Invalid model');return m}
function trig(m){return m.theta===0?[0,1]:m.theta===90?[1,0]:[Math.sin(m.theta*Math.PI/180),Math.cos(m.theta*Math.PI/180)]}
function speeds(m){validate(m);const [s,c]=trig(m),a=m.va,b=m.cs,fast=Math.sqrt((a*a+b*b+Math.hypot(b*b+a*a*(s*s-c*c),2*a*a*s*c))/2);return {fast,slow:a*b*c/fast,alfven:a*c}}
function matrix(m){const [s,c]=trig(m),a=m.va,b=m.cs;return [[0,b,0,0,0,0],[b,0,0,0,a*s,0],[0,0,0,0,-a*c,0],[0,0,0,0,0,-a*c],[0,a*s,-a*c,0,0,0],[0,0,0,-a*c,0,0]]}
function eigenmode(m,b,d=1){if(!branches.includes(b)||!directions.includes(d))throw Error('Invalid branch/direction');const sp=speeds(m),[s,c]=trig(m),a=m.va,q=m.cs;if(b==='alfven')return {lambda:d*sp.alfven,v:[0,0,0,d*S,0,-S]};const phi=Math.atan2(-2*a*a*s*c,q*q+a*a*(s*s-c*c))/2;let x=Math.cos(phi),y=Math.sin(phi);if(m.theta===0)[x,y]=q>=a?[1,0]:[0,-1];const p=q*x/sp.fast,g=a*(s*x-c*y)/sp.fast;return {lambda:d*sp[b],v:(b==='fast'?[p,d*x,d*y,0,g,0]:[g,-d*y,d*x,0,-p,0]).map(v=>v*S)}}
const zero=()=>Array.from({length:6},()=>[0,0]);
function initial(m,h,amp,launch='right'){if(!Number.isInteger(h)||h<1||!['right','left','standing'].includes(launch)||branches.some(b=>!Number.isFinite(amp[b])||amp[b]<0))throw Error('Invalid initial state');const z=zero();for(const b of branches){const v=eigenmode(m,b,launch==='left'?-1:1).v,w=eigenmode(m,b,-1).v;v.forEach((x,i)=>z[i][0]+=amp[b]*(launch==='standing'?(x+w[i])*S:x))}return [{h,z}]}
const k=(m,h)=>2*Math.PI*h/m.L;
function project(v,z){return v.reduce((r,x,i)=>[r[0]+x*z[i][0],r[1]+x*z[i][1]],[0,0])}
function exact(m,modes,t){return modes.map(({h,z})=>{const out=zero();for(const b of branches)for(const d of directions){const {lambda,v}=eigenmode(m,b,d),[r,i]=project(v,z),ph=-k(m,h)*lambda*t,c=Math.cos(ph),s=Math.sin(ph);v.forEach((x,j)=>{out[j][0]+=x*(r*c-i*s);out[j][1]+=x*(r*s+i*c)})}return {h,z:out}})}
function field(m,modes,x){const u=Array(6).fill(0);for(const {h,z} of modes){const ph=k(m,h)*x,c=Math.cos(ph),s=Math.sin(ph);z.forEach(([r,i],j)=>u[j]+=r*c-i*s)}return [u[0]/m.cs,...u.slice(1,4),u[4]/m.va,u[5]/m.va]}
function energy(modes){return modes.reduce((a,{z})=>a+z.reduce((b,[r,i])=>b+(r*r+i*i)/4,0),0)}
function branchEnergy(m,modes){return Object.fromEntries(branches.map(b=>[b,modes.reduce((a,{z})=>a+directions.reduce((sum,d)=>{const [r,i]=project(eigenmode(m,b,d).v,z);return sum+(r*r+i*i)/4},0),0)]))}
function error(a,b){return Math.max(...a.flatMap(({z},j)=>z.map(([r,i],l)=>Math.hypot(r-b[j].z[l][0],i-b[j].z[l][1]))))}
const header='cs,va,theta,L,t,harmonic,p_re,p_im,ux_re,ux_im,uy_re,uy_im,uz_re,uz_im,gy_re,gy_im,gz_re,gz_im';
function parseCSV(input){if(input.length>20e6)throw Error('CSV exceeds 20 MB');const rows=input.trim().split(/\r?\n/);if(rows.shift()!==header||rows.length===0)throw Error('Expected CSV exported by 07_linear_mhd.jl');let model=null,frames=[];for(const line of rows){const cells=line.split(','),v=cells.map(Number);if(v.length!==18||cells.some(x=>x.trim()==='')||!v.every(Number.isFinite))throw Error('Malformed row');const [cs,va,theta,L,t,h]=v;if(!model)model=validate({cs,va,theta,L});if(cs!==model.cs||va!==model.va||theta!==model.theta||L!==model.L||t<0||h<1||!Number.isInteger(h)||h>256)throw Error('Inconsistent parameters');let f=frames.at(-1);if(!f||f.t!==t){if(f&&t<=f.t)throw Error('Non-increasing time');f={t,modes:[]};frames.push(f)}if(f.modes.some(x=>x.h===h))throw Error('Duplicate harmonic');f.modes.push({h,z:Array.from({length:6},(_,i)=>v.slice(6+2*i,8+2*i))})}if(frames.length<2||frames[0].t!==0)throw Error('Need initial frame and at least one later frame');const hs=frames[0].modes.map(x=>x.h).join(',');if(frames.some(f=>f.modes.map(x=>x.h).join(',')!==hs))throw Error('Harmonics changed between frames');return {model,frames}}
function nearest(frames,t){let l=0,r=frames.length-1;while(r-l>1){let i=(l+r)>>1;if(frames[i].t<t)l=i;else r=i}return Math.abs(frames[l].t-t)<=Math.abs(frames[r].t-t)?frames[l]:frames[r]}
return {branches,validate,speeds,matrix,eigenmode,initial,k,exact,field,energy,branchEnergy,error,header,parseCSV,nearest};
});
