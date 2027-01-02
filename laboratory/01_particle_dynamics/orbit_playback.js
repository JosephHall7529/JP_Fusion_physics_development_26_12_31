/* Time-based playback independent of range-input quantisation. */
(function(root,factory){if(typeof module==='object'&&module.exports)module.exports=factory();else root.OrbitPlayback=factory()})(globalThis,function(){
  function createPlayback({durationMs=8000,initial=1,onFrame=()=>{},onState=()=>{},requestFrame=cb=>requestAnimationFrame(cb),cancelFrame=id=>cancelAnimationFrame(id)}={}){
    let p=Math.max(0,Math.min(1,initial)),running=false,last=null,id=null;
    function frame(t){
      id=null;if(!running)return;
      if(last!==null)p=Math.min(1,p+Math.max(0,t-last)/durationMs);
      last=t;onFrame(p);
      if(p>=1){running=false;last=null;onState(false)}else id=requestFrame(frame);
    }
    function pause(){if(id!==null)cancelFrame(id);id=null;last=null;if(running){running=false;onState(false)}}
    function seek(value){p=Math.max(0,Math.min(1,Number(value)));last=null;onFrame(p);if(p>=1)pause()}
    function play(){if(running)return;if(p>=1)seek(0);running=true;last=null;onState(true);id=requestFrame(frame)}
    return {play,pause,seek,toggle:()=>running?pause():play(),get progress(){return p},get playing(){return running}};
  }
  return {createPlayback};
});
