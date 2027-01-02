/* Lightweight regression of the navigation, lazy mounting and height messaging.
   This checks behaviour; it is not a browser-layout or rendering test. */
const test=require('node:test');
const assert=require('node:assert/strict');
const fs=require('node:fs');
const vm=require('node:vm');
const path=require('node:path');
const src=fs.readFileSync(path.join(__dirname,'../laboratory/assets/reader.js'),'utf8');
const embed=fs.readFileSync(path.join(__dirname,'../laboratory/assets/figure-embed.js'),'utf8');
function element(id='',children=[]){
  const attributes=new Map(), classes=new Set();
  return {id,children,hidden:false,dataset:{},classList:{add:x=>classes.add(x),contains:x=>classes.has(x)},contentWindow:{},
    append(node){this.children.push(node)},
    contains(other){return Boolean(other&&(other===this||this.children.some(c=>c.contains(other))))},
    setAttribute(k,v){attributes.set(k,String(v));if(k==='height')this.height=String(v)},
    getAttribute:k=>attributes.get(k),removeAttribute:k=>attributes.delete(k),
    scrollIntoView(){this.scrolled=true}};
}
function reader(hash=''){
  const vp1=element('vp1'),vp2=element('vp2');
  vp1.dataset={frameSrc:'toroidal_orbit.html?embed=1&focus=geometry',frameTitle:'Geometry'};
  vp2.dataset={frameSrc:'ensemble_transport.html?embed=1&focus=diffusion',frameTitle:'Diffusion'};
  const anchor=element('subtopic'), section1=element('chapter-1',[anchor,vp1]),section10=element('chapter-10',[vp2]),cover=element('book-cover');
  const links=['#top','#chapter-1','#chapter-10'].map(h=>{const a=element();a.setAttribute('href',h);return a});
  const contents=element('contents'); contents.querySelectorAll=()=>links;
  const book=element('',[cover,section1,section10]);book.querySelectorAll=sel=>sel.startsWith(':scope')?[cover,section1,section10]:[vp1,vp2];
  const body=element('body'), events={};
  const location={hash}; const document={body,querySelector:()=>book,getElementById:key=>({contents,'book-cover':cover,'chapter-1':section1,'chapter-10':section10,subtopic:anchor}[key]||null),createElement:()=>element()};
  const window={scrollTo(){},addEventListener:(type,fn)=>{events[type]=fn},IntersectionObserver:true};
  let io;
  class IntersectionObserver {constructor(cb){this.cb=cb;this.observed=new Set();io=this} observe(el){this.observed.add(el)}unobserve(el){this.observed.delete(el)}}
  vm.runInNewContext(src,{document,window,location,IntersectionObserver,console});
  return {vp1,vp2,section1,section10,cover,body,links,location,events,io,anchor};
}
test('cover and chapters remain deep-linkable; figures mount only in the active chapter',()=>{
  const r=reader();
  assert.equal(r.cover.hidden,false);assert.equal(r.section1.hidden,true);assert.equal(r.io.observed.size,0);
  r.location.hash='#chapter-1';r.events.hashchange();
  assert.equal(r.section1.hidden,false);assert.equal(r.cover.hidden,true);
  assert.equal(r.links[1].getAttribute('aria-current'),'location');
  assert.equal(r.io.observed.has(r.vp1),true);assert.equal(r.io.observed.has(r.vp2),false);
  r.io.cb([{target:r.vp1,isIntersecting:true},{target:r.vp2,isIntersecting:true}]);
  assert.equal(r.vp1.children.length,1);assert.equal(r.vp2.children.length,0);
  const frame=r.vp1.children[0];
  assert.equal(frame.title,'Geometry');
  r.events.message({data:{type:'fusion-textbook-figure-height',height:500},source:{}});
  assert.equal(frame.height,'680');
  r.events.message({data:{type:'fusion-textbook-figure-height',height:500},source:frame.contentWindow});
  assert.equal(frame.height,'504');
  r.events.message({data:{type:'fusion-textbook-figure-height',height:99999},source:frame.contentWindow});
  assert.equal(frame.height,'504');
  r.location.hash='#chapter-10';r.events.hashchange();
  r.io.cb([{target:r.vp2,isIntersecting:true}]);
  assert.equal(r.section1.hidden,true);assert.equal(r.vp2.children.length,1);
  r.location.hash='#subtopic';r.events.hashchange();
  assert.equal(r.section1.hidden,false);assert.equal(r.anchor.scrolled,true);assert.equal(r.vp1.children.length,1);
  r.location.hash='#contents';r.events.hashchange();
  assert.equal(r.cover.hidden,false);
});
test('a direct chapter hash opens chapter on first visit',()=>{
  const r=reader('#chapter-10');assert.equal(r.section10.hidden,false);assert.equal(r.cover.hidden,true);assert.ok(r.io.observed.has(r.vp2));
});
test('standalone laboratory never enters focused embedding',()=>{
  const window={};window.parent=window;
  const body={dataset:{}};
  vm.runInNewContext(embed,{window,document:{body},location:{search:'?embed=1&focus=geometry'},URLSearchParams});
  assert.deepEqual(body.dataset,{});
});
test('embedded geometry reports finite body height without touching solver state',()=>{
  const body={dataset:{},getBoundingClientRect:()=>({height:540})};
  const messages=[];let scheduled;
  const window={parent:{postMessage:(data,target)=>messages.push([data.type,data.height,target])},addEventListener(){},requestAnimationFrame:cb=>{scheduled=cb}};
  vm.runInNewContext(embed,{window,document:{body,addEventListener(){}},location:{search:'?embed=1&focus=geometry'},URLSearchParams});
  assert.equal(body.dataset.textbookEmbed,'geometry');scheduled();
  assert.deepEqual(messages,[['fusion-textbook-figure-height',540,'*']]);
});
