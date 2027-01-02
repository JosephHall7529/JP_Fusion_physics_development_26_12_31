/* Presentation-only alternate view of an existing lab.
   Never change a solver, slider, dataset, or control event handler. */
(function () {
  'use strict';
  if (typeof window === 'undefined' || window.parent === window) return;
  const params = new URLSearchParams(location.search);
  if (params.get('embed') !== '1') return;
  const focus = params.get('focus') || '';
  const body = document.body;
  body.dataset.textbookEmbed = focus;
  const hide = element => { if (element) element.classList.add('embed-hidden'); };
  const id = key => document.getElementById(key);
  const card = key => id(key)?.closest('.card, .figure-card, section.panel');
  const grid = key => id(key)?.closest('.grid');
  const hideGrid = key => hide(grid(key));
  const controlsCard = key => hide(id(key)?.closest('.card'));

  // Keep the visual focus of each embedded activity; every original element is
  // still present so standalone views and the existing scientific JS remain intact.
  if (focus === 'banana') {
    hide(card('figure-torus')); hide(card('figure-unwrapped'));
  }
  if (focus === 'orbit' || focus === 'helical') {
    const controls = document.querySelector('.orbit-lab .layout > aside');
    if (controls) {
      const details = document.createElement('details');
      details.className = 'figure-control-disclosure';
      const summary = document.createElement('summary');
      summary.textContent = focus === 'helical' ? 'Adjust magnetic field and launch conditions' : 'Adjust motions and launch conditions';
      details.append(summary);
      controls.before(details);
      details.append(controls);
    }
    const effects = id('effects-section');
    const interaction = id('figure-interaction')?.closest('section');
    if (focus === 'helical') { hide(effects); hide(interaction); }
    else if (effects && interaction) {
      const details = document.createElement('details');
      details.className = 'figure-control-disclosure figure-diagnostics';
      const summary = document.createElement('summary');
      summary.textContent = 'Individual contributions and interaction residual';
      effects.before(details);
      details.append(summary,effects,interaction);
    }
    hide(document.querySelector('.orbit-lab .layout > main > details:not(.figure-diagnostics)'));
  }
  if (['trajectories','diffusion','distribution','thermal-diffusion','thermal-moments'].includes(focus)) {
    // The full lab accepts user datasets. In the text, identify the bundled data,
    // while leaving data loading and reset controls available in the standalone view.
    hide(id('load')); hide(document.querySelector('label[for="load"]')); hide(id('reset'));
    const fitCard = card('figure-fit-window');
    const stats = id('stats'), warn = id('warn');
    const statsHeading = id('figure-fit-summary') || id('figure-thermal-moments');
    const raw = card('figure-energy-measurements');
    const diagnosticNote = raw?.nextElementSibling;
    if (focus === 'trajectories') {
      hide(fitCard); hide(stats); hide(warn); hide(statsHeading);
      hideGrid('figure-radial-moments');
    } else if (focus === 'diffusion') {
      hideGrid('figure-torus'); controlsCard('time'); controlsCard('angle');
    } else {
      hideGrid('figure-torus'); hide(id('legend')); controlsCard('time'); controlsCard('angle');
      if (focus === 'distribution') {
        hide(fitCard); hideGrid('figure-radial-moments'); hide(statsHeading); hide(stats); hide(warn); hide(raw); hide(diagnosticNote);
      } else {
        hideGrid('figure-energy-distribution');
        if (focus === 'thermal-diffusion') { hide(statsHeading); hide(stats); hide(warn); hide(raw); hide(diagnosticNote); }
      }
    }
  }
  // Body geometry changes when disclosures open or the viewport width changes.
  // This avoids nested scrolling in normal use and works across opaque file origins.
  let previous = 0, scheduled = false;
  function report() {
    scheduled = false;
    const height = Math.ceil(body.getBoundingClientRect().height);
    if (height >= 120 && height !== previous) {
      previous = height;
      window.parent.postMessage({type:'fusion-textbook-figure-height',height},'*');
    }
  }
  function queue() {
    if (scheduled) return;
    scheduled = true;
    window.requestAnimationFrame(report);
  }
  if ('ResizeObserver' in window) {
    const observer = new ResizeObserver(queue);
    observer.observe(body);
  }
  window.addEventListener('resize',queue);
  window.addEventListener('load',queue);
  document.addEventListener('toggle',queue,true);
  queue();
})();
