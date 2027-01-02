(() => {
  const slider = document.getElementById("phase-angle");
  if (!slider) return;
  const get = id => document.getElementById(id);
  function draw() {
    const deg = Number(slider.value), d = deg*Math.PI/180;
    const density = x => Math.cos(x+d), velocity = x => Math.sin(x);
    const flux = x => density(x)*velocity(x);
    const path = (fn,y) => Array.from({length:241},(_,i) =>
      (i?"L":"M")+(20+600*i/240)+" "+(y-30*fn(4*Math.PI*i/240))).join(" ");
    get("phase-density").setAttribute("d",path(density,55));
    get("phase-velocity").setAttribute("d",path(velocity,145));
    get("phase-flux").setAttribute("d",path(flux,235));
    const mean = -Math.sin(d)/2;
    get("phase-mean").setAttribute("d","M20 "+(235-30*mean)+" H620");
    get("phase-value").textContent=deg+"°";
    get("phase-result").textContent="Mean normalized flux: "+(Math.abs(mean)<1e-12?"0.000":mean.toFixed(3))+". "+(Math.abs(mean)<1e-12?"Inward and outward contributions cancel.":mean>0?"Net outward transport.":"Net inward transport.");
  }
  slider.addEventListener("input",draw); draw();
})();
