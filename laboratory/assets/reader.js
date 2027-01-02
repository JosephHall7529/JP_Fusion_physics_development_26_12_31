/* Progressive enhancement: anchor-addressable chapter reading and lazy inline figures.
   Offline file:// and hosted copies use the same local HTML pages. */
(function () {
  'use strict';
  if (typeof window === 'undefined' || !document.querySelector) return;
  const book = document.querySelector('.book-chapters');
  if (!book) return;
  const sections = [...book.querySelectorAll(':scope > section[id], :scope > header[id]')];
  const contents = document.getElementById('contents');
  const cover = document.getElementById('book-cover');
  const viewports = [...book.querySelectorAll('[data-frame-src]')];
  const frames = new Map();
  let active = null;
  let observer = null;

  function targetForHash(hash) {
    if (!hash || hash === '#top' || hash === '#contents') return cover;
    let id;
    try { id = decodeURIComponent(hash.slice(1)); } catch (_) { return cover; }
    const target = document.getElementById(id);
    return sections.find(section => section === target || section.contains(target)) || cover;
  }
  function isActive(viewport) {
    return active && active.contains(viewport) && !active.hidden;
  }
  function mount(viewport) {
    if (!isActive(viewport) || frames.has(viewport)) return;
    const frame = document.createElement('iframe');
    frame.title = viewport.dataset.frameTitle || 'Interactive physics figure';
    frame.className = 'textbook-frame';
    frame.setAttribute('loading', 'lazy');
    frame.setAttribute('height', '680');
    frame.setAttribute('referrerpolicy','no-referrer');
    frames.set(viewport, frame);
    frame.src = viewport.dataset.frameSrc;
    viewport.append(frame);
    viewport.classList.add('mounted');
    if (observer) observer.unobserve(viewport);
  }
  function activate(shouldScroll) {
    const target = targetForHash(location.hash);
    active = target;
    sections.forEach(section => { section.hidden = section !== target; });
    const chapter = target.id;
    document.body.dataset.readerPage = chapter;
    contents.querySelectorAll('a[href^="#"]').forEach(link => {
      const current = link.getAttribute('href') === '#' + chapter ||
        (target === cover && link.getAttribute('href') === '#top');
      if (current) link.setAttribute('aria-current', 'location');
      else link.removeAttribute('aria-current');
    });
    const visible = viewports.filter(isActive);
    if (observer) {
      viewports.forEach(viewport => observer.unobserve(viewport));
      visible.forEach(viewport => { if (!frames.has(viewport)) observer.observe(viewport); });
    } else visible.forEach(mount);
    if (shouldScroll) {
      const id = location.hash ? location.hash.slice(1) : 'top';
      const inner = document.getElementById(id);
      // A sub-section anchor remains useful even in single-chapter reading mode.
      if (inner && target.contains(inner) && inner !== target) inner.scrollIntoView();
      else window.scrollTo({top: 0, behavior:'auto'});
    }
  }

  window.addEventListener('message', event => {
    const data = event.data;
    if (!data || data.type !== 'fusion-textbook-figure-height' ||
        !Number.isFinite(data.height) || data.height < 120 || data.height > 10000) return;
    // Local file origins are opaque; verify the specific window, not a string origin.
    for (const frame of frames.values()) {
      if (event.source === frame.contentWindow) {
        frame.height = String(Math.ceil(data.height) + 4);
        break;
      }
    }
  });
  if ('IntersectionObserver' in window) {
    observer = new IntersectionObserver(entries => {
      for (const entry of entries) if (entry.isIntersecting) mount(entry.target);
    }, {rootMargin:'500px 0px'});
  }
  document.body.classList.add('reader-enhanced');
  window.addEventListener('hashchange', () => activate(true));
  activate(Boolean(location.hash));
})();
