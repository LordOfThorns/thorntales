/* moon.js — the moon over the Polar Night front page (polar-night.html without a query).

   Its phase follows the reader's clock, one whole lunar month per day: new moon at noon,
   waxing through the afternoon and evening, full at midnight, waning towards the morning.
   Drawn on a small canvas in the page header; looked at again every minute. A click switches
   Polar Night / Polar Day (pn-theme.js); by day the sun is drawn instead.
*/
(function () {
  'use strict';

  if (location.search) return;
  const top = document.querySelector('.pn-page .top');
  if (!top) return;

  const cv = document.createElement('canvas');
  cv.className = 'pn-moon';
  cv.setAttribute('aria-hidden', 'true');
  // a click on the moon brings the polar day, a click on the sun the night (pn-theme.js)
  cv.setAttribute('role', 'button');
  cv.tabIndex = 0;
  const label = () => (window.I18n ? I18n.t(document.documentElement.dataset.pn === 'day' ? 'pn.toNight' : 'pn.toDay') : '');
  const flip = () => { if (window.PNTheme) PNTheme.set(!PNTheme.isDay()); };
  cv.addEventListener('click', flip);
  cv.addEventListener('keydown', (e) => { if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); flip(); } });
  top.appendChild(cv);
  const ctx = cv.getContext('2d');

  // 0 = new moon (noon), 0.5 = full moon (midnight)
  function phaseNow() {
    const d = new Date();
    const h = d.getHours() + d.getMinutes() / 60;
    return ((h + 12) % 24) / 24;
  }

  // by day (pn-theme.js) the sun stands in place of the moon: a low, pale polar sun
  function drawSun(css) {
    const r = css * 0.34; // the same size as the moon
    // wide soft light around it
    const glow = ctx.createRadialGradient(0, 0, r * 0.6, 0, 0, css / 2);
    glow.addColorStop(0, 'rgba(255, 246, 214, .75)');
    glow.addColorStop(0.35, 'rgba(255, 240, 200, .28)');
    glow.addColorStop(1, 'rgba(255, 240, 200, 0)');
    ctx.fillStyle = glow;
    ctx.fillRect(-css / 2, -css / 2, css, css);
    // faint long rays, turned a little each minute
    const turn = (Date.now() / 60000) % 360 * Math.PI / 180;
    ctx.save();
    ctx.rotate(turn);
    for (let i = 0; i < 12; i++) {
      const a = i * Math.PI / 6;
      const len = css * (i % 2 ? 0.44 : 0.5);
      const g = ctx.createLinearGradient(0, 0, Math.cos(a) * len, Math.sin(a) * len);
      g.addColorStop(0, 'rgba(255, 248, 225, .5)');
      g.addColorStop(1, 'rgba(255, 248, 225, 0)');
      ctx.strokeStyle = g;
      ctx.lineWidth = i % 2 ? 1 : 1.6;
      ctx.beginPath();
      ctx.moveTo(Math.cos(a) * r * 1.1, Math.sin(a) * r * 1.1);
      ctx.lineTo(Math.cos(a) * len, Math.sin(a) * len);
      ctx.stroke();
    }
    ctx.restore();
    // the disk
    ctx.save();
    ctx.shadowColor = 'rgba(255, 244, 205, .95)';
    ctx.shadowBlur = r * 0.5;
    const face = ctx.createRadialGradient(-r * 0.25, -r * 0.25, r * 0.1, 0, 0, r);
    face.addColorStop(0, '#fffdf4');
    face.addColorStop(0.75, '#fff3cf');
    face.addColorStop(1, '#ffe7a8');
    ctx.beginPath();
    ctx.arc(0, 0, r, 0, Math.PI * 2);
    ctx.fillStyle = face;
    ctx.fill();
    ctx.restore();
  }

  function draw() {
    cv.title = label();
    cv.setAttribute('aria-label', label());
    const css = cv.clientWidth || 96;
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    cv.width = Math.round(css * dpr);
    cv.height = Math.round(css * dpr);
    const p = phaseNow();
    const c = Math.cos(2 * Math.PI * p);
    const lit = (1 - c) / 2;               // share of the disk in light
    const r = css * 0.34;

    ctx.setTransform(dpr, 0, 0, dpr, css / 2 * dpr, css / 2 * dpr);
    ctx.clearRect(-css, -css, css * 2, css * 2);
    if (document.documentElement.dataset.pn === "day") return drawSun(css);

    // halo, brighter the fuller the moon
    const halo = ctx.createRadialGradient(0, 0, r * 0.9, 0, 0, css / 2);
    halo.addColorStop(0, `rgba(190, 205, 255, ${0.05 + 0.2 * lit})`);
    halo.addColorStop(1, 'rgba(190, 205, 255, 0)');
    ctx.fillStyle = halo;
    ctx.fillRect(-css / 2, -css / 2, css, css);

    // the dark side, barely seen in earthshine
    ctx.beginPath();
    ctx.arc(0, 0, r, 0, Math.PI * 2);
    ctx.fillStyle = 'rgba(60, 72, 110, .13)';
    ctx.fill();
    ctx.strokeStyle = 'rgba(150, 165, 215, .07)';
    ctx.lineWidth = 1;
    ctx.stroke();

    if (lit < 0.004) return;
    // the lit part: a half disk and the terminator ellipse; waning = mirrored
    ctx.save();
    if (p > 0.5) ctx.scale(-1, 1);
    ctx.beginPath();
    ctx.arc(0, 0, r, -Math.PI / 2, Math.PI / 2, false);
    ctx.ellipse(0, 0, r * Math.abs(c), r, 0, Math.PI / 2, -Math.PI / 2, c > 0);
    ctx.closePath();
    ctx.restore();
    ctx.save();
    ctx.shadowColor = 'rgba(200, 215, 255, .55)';
    ctx.shadowBlur = r * 0.35;
    const face = ctx.createRadialGradient(-r * 0.3, -r * 0.35, r * 0.1, 0, 0, r * 1.05);
    face.addColorStop(0, '#f4f1e6');
    face.addColorStop(0.7, '#dcdccf');
    face.addColorStop(1, '#b9bdb8');
    ctx.fillStyle = face;
    ctx.fill();
    ctx.restore();

  }

  draw();
  window.addEventListener('resize', draw);
  window.addEventListener('pn-theme', draw);
  setInterval(draw, 60000);
  // for trying the phases: PNMoon.at(hour)
  window.PNMoon = { at(h) { const real = phaseNow; phaseNow = () => ((h + 12) % 24) / 24; draw(); phaseNow = real; } };
})();
