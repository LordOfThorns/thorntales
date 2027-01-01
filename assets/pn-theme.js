/* pn-theme.js — Polar Night / Polar Day: the light theme of the Polar Night pages.

   The choice lives in localStorage `pn-theme` ('day' or nothing) and is shown as
   <html data-pn="day">; a tiny inline script in the head of polar-night.html sets it before
   the first paint, so every Polar Night page keeps it. It is switched by a small sun / moon
   button in the top menu (every Polar Night page) and by a click on the moon
   (or the sun) of the front page (moon.js). A change fires the event `pn-theme` on window,
   so the moon, the snow and the frost (pn-frost.js) can redraw.
*/
(function () {
  'use strict';

  const root = document.documentElement;
  const isDay = () => root.dataset.pn === 'day';

  function set(day) {
    if (day) root.dataset.pn = 'day'; else delete root.dataset.pn;
    try { if (day) localStorage.setItem('pn-theme', 'day'); else localStorage.removeItem('pn-theme'); } catch (e) { /* private mode */ }
    window.dispatchEvent(new CustomEvent('pn-theme', { detail: { day } }));
  }


  // a small sun / moon in the top menu, on every Polar Night page
  const SUN = '<svg viewBox="0 0 24 24" aria-hidden="true"><circle cx="12" cy="12" r="4.2"/>'
    + '<path d="M12 2.5v2.6M12 18.9v2.6M2.5 12h2.6M18.9 12h2.6M5.3 5.3l1.8 1.8M16.9 16.9l1.8 1.8M5.3 18.7l1.8-1.8M16.9 7.1l1.8-1.8"/></svg>';
  const MOON = '<svg viewBox="0 0 24 24" aria-hidden="true"><path class="pn-theme__moon" d="M19.5 14.6A8 8 0 0 1 9.4 4.5a8 8 0 1 0 10.1 10.1z"/></svg>';
  let btn = null;
  function paint() {
    if (!btn) return;
    // the button shows where it leads: the sun at night, the moon by day
    const label = window.I18n ? I18n.t(isDay() ? 'pn.toNight' : 'pn.toDay') : '';
    btn.innerHTML = isDay() ? MOON : SUN;
    btn.title = label;
    btn.setAttribute('aria-label', label);
  }
  function mount() {
    const bar = document.querySelector('.site-nav__inner');
    if (!bar || btn) return;
    btn = document.createElement('button');
    btn.type = 'button';
    btn.className = 'pn-theme';
    btn.addEventListener('click', () => set(!isDay()));
    bar.insertBefore(btn, bar.querySelector('.lang-switch') || bar.querySelector('.site-nav__toggle'));
    paint();
  }
  window.addEventListener('pn-theme', paint);
  if (document.querySelector('.site-nav__inner')) mount();
  else document.addEventListener('DOMContentLoaded', mount);
  window.PNTheme = { isDay, set };
})();
