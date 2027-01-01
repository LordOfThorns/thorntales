/* pn-frost.js — the volumes of Polar Night as frozen windows (polar-night.js, the cycle page).

   PNFrost.dress(root) gives every volume card (.pn-vol) a crust of ice with frost ferns
   growing in from its edges (a canvas behind the text, thickest in the corners, thin in the
   middle so the title stays readable) and a row of icicles hanging from its lower edge
   (an SVG under the card, outside its cut corners); now and then a drop forms on a tip and
   falls. The frost is drawn again when a card changes size or the theme (pn-theme.js).
*/
(function () {
  'use strict';

  const reduce = window.matchMedia('(prefers-reduced-motion: reduce)').matches;
  const rnd = (a, b) => a + Math.random() * (b - a);
  const CUT = 18; // the cut corners of .pn-vol (clip-path in style.css)

  // ---------- Frost ferns ----------

  function fern(ctx, x, y, ang, len, depth, alpha) {
    if (len < 2 || depth > 4) return;
    const steps = Math.max(2, Math.round(len / 5));
    let px = x, py = y, a = ang;
    ctx.beginPath();
    ctx.moveTo(px, py);
    const pts = [];
    for (let i = 1; i <= steps; i++) {
      a += rnd(-0.12, 0.12);
      px += Math.cos(a) * len / steps;
      py += Math.sin(a) * len / steps;
      ctx.lineTo(px, py);
      pts.push([px, py, a, i / steps]);
    }
    ctx.strokeStyle = FERN_DAY ? `rgba(255, 255, 255, ${Math.min(0.9, alpha * 2.6)})` : `rgba(225, 240, 255, ${alpha})`;
    ctx.lineWidth = Math.max(0.35, 0.95 - depth * 0.18);
    ctx.stroke();
    // side branches at about 60 degrees, shorter towards the tip
    for (const [bx, by, ba, k] of pts) {
      if (Math.random() < 0.15) continue;
      const side = len * (1 - k) * rnd(0.3, 0.55);
      fern(ctx, bx, by, ba + rnd(0.9, 1.2), side, depth + 1, alpha * 0.85);
      if (Math.random() < 0.8) fern(ctx, bx, by, ba - rnd(0.9, 1.2), side, depth + 1, alpha * 0.85);
    }
  }

  let FERN_DAY = false; // light theme of Polar Night (pn-theme.js): whiter, denser frost
  function drawFrost(cv) {
    FERN_DAY = document.documentElement.dataset.pn === "day";
    const card = cv.parentElement;
    const w = card.clientWidth, h = card.clientHeight;
    if (!w || !h) return;
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    cv.width = Math.round(w * dpr);
    cv.height = Math.round(h * dpr);
    const ctx = cv.getContext('2d');
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, w, h);
    ctx.lineCap = 'round';

    // the ice crust: milky at the edges, almost clear glass in the middle
    const crust = ctx.createRadialGradient(w * 0.5, h * 0.45, Math.min(w, h) * 0.2, w * 0.5, h * 0.5, Math.max(w, h) * 0.75);
    crust.addColorStop(0, FERN_DAY ? "rgba(255, 255, 255, .04)" : "rgba(170, 205, 240, .03)");
    crust.addColorStop(1, FERN_DAY ? (card.classList.contains("pn-vol--cover") ? "rgba(245, 250, 255, .5)" : "rgba(255, 255, 255, .55)") : "rgba(190, 220, 250, .22)"); // by day a cover still gets a milky edge of ice
    ctx.fillStyle = crust;
    ctx.fillRect(0, 0, w, h);

    // ferns grow in from the edges; more of them and longer near the corners
    const m = Math.min(w, h);
    const seeds = Math.round((w + h) / 3.5);
    for (let i = 0; i < seeds; i++) {
      const edge = Math.floor(Math.random() * 4);
      const t = Math.random();
      const corner = Math.pow(Math.abs(t - 0.5) * 2, 3); // 0 in the middle of an edge, 1 at a corner
      let x, y, ang;
      if (edge === 0) { x = t * w; y = 0; ang = Math.PI / 2; }
      else if (edge === 1) { x = w; y = t * h; ang = Math.PI; }
      else if (edge === 2) { x = t * w; y = h; ang = -Math.PI / 2; }
      else { x = 0; y = t * h; ang = 0; }
      if (Math.random() > 0.35 + corner * 0.65) continue;
      const len = m * rnd(0.05, 0.16) * (0.5 + corner * 2.2);
      fern(ctx, x, y, ang + rnd(-0.9, 0.9), len, 0, rnd(0.1, 0.24));
    }

    // glints of hoarfrost
    for (let i = 0; i < (w * h) / 900; i++) {
      const x = rnd(0, w), y = rnd(0, h);
      const dx = Math.min(x, w - x), dy = Math.min(y, h - y);
      if (Math.min(dx, dy) > m * 0.28 && Math.random() < 0.85) continue;
      ctx.fillStyle = `rgba(240, 248, 255, ${rnd(0.15, 0.55)})`;
      ctx.fillRect(x, y, rnd(0.6, 1.5), rnd(0.6, 1.5));
    }

    // a sunny day over a cover (the picture shows through): the ice must be seen, so a pale
    // icy glaze, a wide sun glare across the glass and sparkles where the sun catches the frost
    if (FERN_DAY && card.classList.contains('pn-vol--cover')) {
      ctx.fillStyle = 'rgba(225, 240, 255, .1)';
      ctx.fillRect(0, 0, w, h);
      const glare = ctx.createLinearGradient(w * 0.15, 0, w * 0.75, h);
      glare.addColorStop(0.2, 'rgba(255, 255, 255, 0)');
      glare.addColorStop(0.36, 'rgba(255, 253, 240, .26)');
      glare.addColorStop(0.44, 'rgba(255, 255, 255, .08)');
      glare.addColorStop(0.52, 'rgba(255, 253, 240, .16)');
      glare.addColorStop(0.66, 'rgba(255, 255, 255, 0)');
      ctx.fillStyle = glare;
      ctx.fillRect(0, 0, w, h);
      // sparkles: a bright dot with a thin four-pointed star
      for (let i = 0; i < (w * h) / 2600; i++) {
        const x = rnd(0, w), y = rnd(0, h), s = rnd(1.5, 4.5), a = rnd(0.5, 0.95);
        ctx.strokeStyle = `rgba(255, 255, 250, ${a * 0.7})`;
        ctx.lineWidth = 0.6;
        ctx.beginPath();
        ctx.moveTo(x - s, y); ctx.lineTo(x + s, y);
        ctx.moveTo(x, y - s); ctx.lineTo(x, y + s);
        ctx.stroke();
        ctx.fillStyle = `rgba(255, 255, 255, ${a})`;
        ctx.fillRect(x - 0.7, y - 0.7, 1.4, 1.4);
      }
      return;
    }

    // a cold sheen across the glass
    const sheen = ctx.createLinearGradient(0, 0, w, h);
    sheen.addColorStop(0.18, 'rgba(255, 255, 255, 0)');
    sheen.addColorStop(0.26, 'rgba(230, 242, 255, .07)');
    sheen.addColorStop(0.34, 'rgba(255, 255, 255, 0)');
    ctx.fillStyle = sheen;
    ctx.fillRect(0, 0, w, h);
  }

  // ---------- Icicles ----------

  function icicles(li, card) {
    const w = card.clientWidth;
    const svgNS = 'http://www.w3.org/2000/svg';
    const H = 46;
    const svg = document.createElementNS(svgNS, 'svg');
    svg.setAttribute('class', 'pn-icicles');
    svg.setAttribute('aria-hidden', 'true');
    svg.setAttribute('viewBox', `0 0 ${w} ${H}`);
    svg.setAttribute('width', w);
    svg.setAttribute('height', H);
    const id = `ice${Math.random().toString(36).slice(2, 8)}`;
    svg.innerHTML = `<defs>
      <linearGradient id="${id}" x1="0" y1="0" x2="1" y2="0">
        <stop offset="0" stop-color="rgba(150,190,230,.55)"/>
        <stop offset=".45" stop-color="rgba(235,245,255,.92)"/>
        <stop offset="1" stop-color="rgba(140,180,225,.5)"/>
      </linearGradient></defs>`;
    // a thin rim of ice along the edge, then the icicles under it
    let d = `M${CUT} 0 L${w} 0 L${w} 2.5 `;
    const tips = [];
    let x = w - rnd(4, 10);
    const phase = rnd(0, 6.28);
    const parts = [];
    while (x > CUT + 6) {
      const swell = 0.6 + 0.4 * (0.5 + 0.5 * Math.sin(x * 0.045 + phase) * Math.sin(x * 0.013 + phase * 2)); // icicles grow in clusters
      const r = Math.random();
      const len = (r < 0.4 ? rnd(3, 9) : r < 0.86 ? rnd(10, 24) : rnd(26, H - 4)) * (r < 0.86 ? swell : 1);
      const half = 1.2 + len * rnd(0.09, 0.14);
      const bend = rnd(-1.2, 1.2);
      const i = parts.length;
      parts.push({ i, x, half, len, d: `M${x - half} 1 Q${x - half * 0.5} ${len * 0.55} ${x + bend} ${len} Q${x + half * 0.5} ${len * 0.55} ${x + half} 1 Z` });
      if (len > 14) tips.push([x + bend, len, i]);
      x -= half * 2 + rnd(0, 8);
    }
    d += `Q${(w + CUT) / 2} 4 ${CUT} 2.5 Z`;
    svg.innerHTML += `<path d="${d}" fill="url(#${id})"/>`
      // each icicle in its own group with a wider invisible hit box: a click knocks it down
      + parts.map((p) => `<g class="pn-icicle" data-i="${p.i}"><rect x="${p.x - p.half - 3}" y="0" width="${p.half * 2 + 6}" height="${p.len + 4}" fill="transparent"/>`
        + `<path d="${p.d}" fill="url(#${id})" stroke="rgba(255,255,255,.35)" stroke-width=".5"/></g>`).join('');
    svg.addEventListener('click', (e) => { const g = e.target.closest('.pn-icicle'); if (g) fall(g, li); });
    li.appendChild(svg);

    // a drop now and then from the longer icicles
    if (reduce) return;
    for (const [tx, ty, ti] of tips) {
      if (Math.random() < 0.5) continue;
      const drop = document.createElement('span');
      drop.className = 'pn-drop';
      drop.dataset.i = ti;
      drop.style.left = `${tx}px`;
      drop.style.top = `calc(100% + ${ty - 1}px)`;
      drop.style.animationDelay = `${rnd(0, 14).toFixed(1)}s`;
      drop.style.animationDuration = `${rnd(9, 16).toFixed(1)}s`;
      li.appendChild(drop);
    }
  }

  // A clicked icicle breaks off and falls, turning a little, then grows back slowly
  function fall(g, li) {
    if (g.dataset.gone) return;
    g.dataset.gone = '1';
    li.querySelectorAll(`.pn-drop[data-i="${g.dataset.i}"]`).forEach((el) => { el.style.visibility = 'hidden'; });
    const back = () => {
      delete g.dataset.gone;
      li.querySelectorAll(`.pn-drop[data-i="${g.dataset.i}"]`).forEach((el) => { el.style.visibility = ''; });
    };
    if (reduce || !g.animate) { g.style.opacity = '0'; setTimeout(() => { g.style.opacity = ''; back(); }, 20000); return; }
    const turn = rnd(-40, 40), drift = rnd(-14, 14);
    const drop = g.animate([
      { transform: 'translate(0, 0) rotate(0deg)', opacity: 1 },
      { transform: `translate(${drift * 0.15}px, 3px) rotate(${turn * 0.05}deg)`, opacity: 1, offset: 0.12 }, // it gives way
      { transform: `translate(${drift}px, 260px) rotate(${turn}deg)`, opacity: 0 },
    ], { duration: 900, easing: 'cubic-bezier(.55, 0, .95, .5)', fill: 'forwards' });
    drop.onfinish = () => {
      setTimeout(() => {
        drop.cancel();
        const grow = g.animate([{ transform: 'scaleY(0)' }, { transform: 'scaleY(1)' }], { duration: 5000, easing: 'ease-out' });
        grow.onfinish = back;
      }, rnd(18000, 35000));
    };
  }

  // ---------- Dressing the cards ----------

  const seen = new WeakMap();
  const ro = 'ResizeObserver' in window ? new ResizeObserver((items) => {
    for (const it of items) {
      const card = it.target;
      const w = `${Math.round(card.clientWidth)}x${Math.round(card.clientHeight)}`;
      if (seen.get(card) === w) continue;
      seen.set(card, w);
      drawFrost(card.querySelector('.pn-vol__frost'));
      const li = card.parentElement;
      li.querySelectorAll('.pn-icicles, .pn-drop').forEach((el) => el.remove());
      icicles(li, card);
    }
  }) : null;

  function dress(root) {
    for (const card of root.querySelectorAll('.pn-vol')) {
      if (card.querySelector('.pn-vol__frost')) continue;
      const cv = document.createElement('canvas');
      cv.className = 'pn-vol__frost';
      cv.setAttribute('aria-hidden', 'true');
      card.prepend(cv);
      card.parentElement.classList.add('pn-vol-li');
      if (ro) ro.observe(card);
      else { drawFrost(cv); icicles(card.parentElement, card); }
    }
  }

  // the theme changed: draw the frost again in the other light
  window.addEventListener('pn-theme', () => document.querySelectorAll('.pn-vol__frost').forEach(drawFrost));

  window.PNFrost = { dress };
})();
