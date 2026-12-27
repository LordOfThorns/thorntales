/* paper-burn.js — a sheet of paper flares up and burns away (poetry.html, collection cards).

   PaperBurn.burn(el, clientX, clientY, done)
     Fire starts where the sheet was clicked and eats it with a ragged front: brown scorch
     ahead, flames and sparks on the front, a black char rim with a glowing edge, then a hole
     (the element is cut by a CSS mask drawn on a small canvas every frame). Smoke rises, ash
     flakes fall. done() is called when the sheet is gone.
   PaperBurn.reset(el)  puts a burnt sheet back (coming back to the page from history).
*/
(function () {
  'use strict';

  const CELL = 2;        // px per cell of the burn field
  const MARGIN = 12;     // mask cells around the sheet (its drop shadow burns with it)
  const SPREAD = 0.95;   // s for the fire to reach the far corner
  const PAD = { top: 130, side: 50, bottom: 40 }; // room around the sheet for flames and smoke
  const rnd = (a, b) => a + Math.random() * (b - a);

  // ---------- Value noise ----------
  function hash(x, y, s) {
    let h = (x * 374761393 + y * 668265263 + s * 982451653) | 0;
    h = Math.imul(h ^ (h >>> 13), 1274126177);
    return ((h ^ (h >>> 16)) >>> 0) / 4294967295;
  }
  function noise(x, y, s) {
    const xi = Math.floor(x), yi = Math.floor(y), xf = x - xi, yf = y - yi;
    const u = xf * xf * (3 - 2 * xf), v = yf * yf * (3 - 2 * yf);
    const a = hash(xi, yi, s), b = hash(xi + 1, yi, s), c = hash(xi, yi + 1, s), d = hash(xi + 1, yi + 1, s);
    return a + (b - a) * u + (c - a) * v + (a - b - c + d) * u * v;
  }

  // ---------- Soft round sprites for fire and smoke ----------
  function sprite(r, g, b) {
    const c = document.createElement('canvas');
    c.width = c.height = 64;
    const x = c.getContext('2d');
    const gr = x.createRadialGradient(32, 32, 0, 32, 32, 32);
    gr.addColorStop(0, `rgba(${r},${g},${b},1)`);
    gr.addColorStop(0.35, `rgba(${r},${g},${b},.55)`);
    gr.addColorStop(1, `rgba(${r},${g},${b},0)`);
    x.fillStyle = gr;
    x.fillRect(0, 0, 64, 64);
    return c;
  }
  let SPR = null;
  const sprites = () => (SPR ||= {
    white: sprite(255, 245, 210), yellow: sprite(255, 200, 80), orange: sprite(255, 120, 30),
    red: sprite(190, 40, 10), smoke: sprite(70, 66, 62),
  });

  function burn(el, cx, cy, done) {
    el.classList.add('is-burning');
    const r = el.getBoundingClientRect();
    const w = r.width, h = r.height;
    const ox = cx - r.left, oy = cy - r.top; // ignition point on the sheet
    const fold = parseFloat(getComputedStyle(el).getPropertyValue('--fold')) || 0;

    // burn field: when each cell catches fire (T) and how long it chars (C)
    const gw = Math.ceil(w / CELL), gh = Math.ceil(h / CELL);
    const seed = Math.floor(rnd(0, 1e6));
    const maxD = Math.max(Math.hypot(ox, oy), Math.hypot(w - ox, oy), Math.hypot(ox, h - oy), Math.hypot(w - ox, h - oy));
    const T = new Float32Array(gw * gh), C = new Float32Array(gw * gh), inside = new Uint8Array(gw * gh);
    const order = [];
    for (let j = 0; j < gh; j++) {
      for (let i = 0; i < gw; i++) {
        const x = (i + 0.5) * CELL, y = (j + 0.5) * CELL;
        const n = noise(x / 26, y / 26, seed) * 0.65 + noise(x / 9, y / 9, seed + 7) * 0.35;
        const k = j * gw + i;
        T[k] = Math.max(0, (Math.hypot(x - ox, y - oy) / maxD) * SPREAD + (n - 0.5) * 0.42);
        C[k] = 0.2 + noise(x / 14, y / 14, seed + 3) * 0.16;
        inside[k] = fold && x > w - fold && y < fold - (w - x) ? 0 : 1; // the folded corner is empty
        order.push(k);
      }
    }
    order.sort((a, b) => T[a] - T[b]);
    let endT = 0;
    for (let k = 0; k < T.length; k++) endT = Math.max(endT, T[k] + C[k]);

    // small canvases: the colours over the sheet and the mask that cuts it
    const tint = document.createElement('canvas');
    tint.width = gw; tint.height = gh;
    const tctx = tint.getContext('2d');
    const timg = tctx.createImageData(gw, gh);
    const mw = gw + MARGIN * 2, mh = gh + MARGIN * 2;
    const mask = document.createElement('canvas');
    mask.width = mw; mask.height = mh;
    const mctx = mask.getContext('2d');
    const mimg = mctx.createImageData(mw, mh);
    const mpx = MARGIN * CELL;
    el.style.setProperty('--burn-mask-size', `${mw * CELL}px ${mh * CELL}px`);
    el.style.setProperty('--burn-mask-pos', `${-mpx}px ${-mpx}px`);

    // the fire layer over the sheet
    const cv = document.createElement('canvas');
    cv.className = 'paper-burn';
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    const W = w + PAD.side * 2, H = h + PAD.top + PAD.bottom;
    cv.width = Math.round(W * dpr); cv.height = Math.round(H * dpr);
    // fixed, not absolute: a layer sticking out past the window must not widen the page
    cv.style.cssText = `left:${r.left - PAD.side}px;top:${r.top - PAD.top}px;width:${W}px;height:${H}px`;
    document.body.appendChild(cv);
    el._burnCanvas = cv;
    const ctx = cv.getContext('2d');
    const S = sprites();
    const parts = [];
    let front = 0; // index in `order`: cells before it have caught fire

    // the first flare where the match touched the paper
    for (let i = 0; i < 26; i++) {
      const a = rnd(0, Math.PI * 2), s = rnd(20, 90);
      parts.push({ k: 'flame', x: ox, y: oy, vx: Math.cos(a) * s, vy: Math.sin(a) * s - 60, life: 0, max: rnd(0.3, 0.55), size: rnd(10, 22) });
    }

    const t0 = performance.now();
    let last = t0, finished = false;
    function frame(now) {
      const t = (now - t0) / 1000, dt = Math.min(0.1, (now - last) / 1000);
      last = now;

      // follow the sheet if the page scrolls
      const rr = el.getBoundingClientRect();
      cv.style.left = `${rr.left - PAD.side}px`;
      cv.style.top = `${rr.top - PAD.top}px`;

      // field -> tint and mask
      const td = timg.data, md = mimg.data;
      for (let j = 0; j < gh; j++) {
        for (let i = 0; i < gw; i++) {
          const k = j * gw + i, p = k * 4, d = t - T[k], c = C[k];
          let R = 0, G = 0, B = 0, A = 0;
          if (!inside[k]) { /* nothing there */ }
          else if (d < -0.16) { /* untouched paper */ }
          else if (d < 0) { R = 95; G = 52; B = 16; A = ((d + 0.16) / 0.16) * 175; }           // scorch ahead
          else if (d < 0.035) { R = 255; G = 170; B = 60; A = 200; }                           // the flame front
          else if (d < c) {
            const e = (d - 0.035) / (c - 0.035);                                                // char, glowing at its crumbling edge
            const glow = e > 0.6 ? (e - 0.6) / 0.4 : 0;
            R = 22 + glow * 233; G = 14 + glow * 90; B = 8 + glow * 10; A = 255;
          }
          td[p] = R; td[p + 1] = G; td[p + 2] = B; td[p + 3] = A;
        }
      }
      for (let j = 0; j < mh; j++) {
        const sj = Math.min(gh - 1, Math.max(0, j - MARGIN));
        for (let i = 0; i < mw; i++) {
          const si = Math.min(gw - 1, Math.max(0, i - MARGIN));
          const k = sj * gw + si;
          md[(j * mw + i) * 4 + 3] = t - T[k] < C[k] ? 255 : 0;
        }
      }
      tctx.putImageData(timg, 0, 0);
      mctx.putImageData(mimg, 0, 0);
      el.style.setProperty('--burn-mask', `url(${mask.toDataURL()})`);

      // new flames on the front, ash where it crumbles
      while (front < order.length && T[order[front]] <= t) front++;
      let lo = front;
      while (lo > 0 && T[order[lo - 1]] > t - 0.08) lo--;
      const span = front - lo;
      if (span > 0 && t < endT) {
        const n = Math.min(8, 1 + span / 22);
        for (let m = 0; m < n; m++) {
          const k = order[lo + Math.floor(Math.random() * span)];
          if (!inside[k]) continue;
          const x = ((k % gw) + 0.5) * CELL, y = (Math.floor(k / gw) + 0.5) * CELL;
          parts.push({ k: 'flame', x, y, vx: rnd(-12, 12), vy: rnd(-150, -70), life: 0, max: rnd(0.22, 0.45), size: rnd(5, 11) });
          if (Math.random() < 0.12) parts.push({ k: 'spark', x, y, vx: rnd(-50, 50), vy: rnd(-320, -140), life: 0, max: rnd(0.5, 1) });
          if (Math.random() < 0.08) parts.push({ k: 'smoke', x, y: y - 10, vx: rnd(-10, 10), vy: rnd(-60, -35), life: 0, max: rnd(1, 1.6), size: rnd(14, 26) });
          if (Math.random() < 0.06) parts.push({ k: 'ash', x, y, vx: rnd(-20, 20), vy: rnd(-30, 10), life: 0, max: rnd(0.8, 1.4), size: rnd(1.5, 3.5), rot: rnd(0, 6), vr: rnd(-8, 8) });
        }
      }

      // draw
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, W, H);
      ctx.translate(PAD.side, PAD.top);
      ctx.imageSmoothingEnabled = true;
      ctx.drawImage(tint, 0, 0, gw * CELL, gh * CELL);
      if (t < 0.25) {
        // the flash
        const a = 1 - t / 0.25;
        ctx.globalCompositeOperation = 'lighter';
        ctx.globalAlpha = a * 0.9;
        const s = 60 + t * 500;
        ctx.drawImage(S.white, ox - s, oy - s, s * 2, s * 2);
        ctx.globalAlpha = 1;
        ctx.globalCompositeOperation = 'source-over';
      }
      for (const q of parts) {
        q.life += dt;
        const k = q.life / q.max;
        if (k >= 1) continue;
        if (q.k === 'flame') {
          q.vx *= 0.96; q.vy -= 40 * dt;
          q.x += q.vx * dt + Math.sin(q.life * 30 + q.size) * 0.6; q.y += q.vy * dt;
          const s = q.size * (k < 0.2 ? 0.5 + k * 2.5 : 1 - (k - 0.2) * 0.9);
          ctx.globalCompositeOperation = 'lighter';
          ctx.globalAlpha = 0.8 * (1 - k);
          ctx.drawImage(k < 0.3 ? S.yellow : k < 0.65 ? S.orange : S.red, q.x - s, q.y - s * 1.3, s * 2, s * 2.6);
        } else if (q.k === 'spark') {
          q.vy += 260 * dt; q.x += q.vx * dt; q.y += q.vy * dt;
          ctx.globalCompositeOperation = 'lighter';
          ctx.globalAlpha = 1 - k;
          ctx.fillStyle = 'rgb(255, 210, 120)';
          ctx.fillRect(q.x - 0.8, q.y - 0.8, 1.6, 1.6);
        } else if (q.k === 'smoke') {
          q.vx += rnd(-20, 20) * dt; q.x += q.vx * dt; q.y += q.vy * dt;
          const s = q.size * (1 + k * 1.6);
          ctx.globalCompositeOperation = 'source-over';
          ctx.globalAlpha = 0.28 * Math.sin(Math.PI * k) * Math.min(1, (q.y + PAD.top) / 60);
          ctx.drawImage(S.smoke, q.x - s, q.y - s, s * 2, s * 2);
        } else {
          q.vy += 90 * dt; q.vx += Math.sin(q.life * 6 + q.rot) * 40 * dt;
          q.x += q.vx * dt; q.y += q.vy * dt; q.rot += q.vr * dt;
          ctx.globalCompositeOperation = 'source-over';
          ctx.globalAlpha = 0.8 * (1 - k);
          ctx.fillStyle = 'rgb(40, 36, 32)';
          ctx.save(); ctx.translate(q.x, q.y); ctx.rotate(q.rot);
          ctx.fillRect(-q.size / 2, -q.size / 3, q.size, q.size * 0.66);
          ctx.restore();
        }
      }
      ctx.globalAlpha = 1;
      ctx.globalCompositeOperation = 'source-over';
      for (let i = parts.length - 1; i >= 0; i--) if (parts[i].life >= parts[i].max) parts.splice(i, 1);

      if (!finished && t > endT + 0.12) {
        finished = true;
        if (done) done();
      }
      if (t < endT + 2.5) requestAnimationFrame(frame);
      else ctx.clearRect(-PAD.side, -PAD.top, W, H); // nothing frozen if the page stays
    }
    requestAnimationFrame(frame);
  }

  function reset(el) {
    el.classList.remove('is-burning');
    el.style.removeProperty('--burn-mask');
    if (el._burnCanvas) { el._burnCanvas.remove(); el._burnCanvas = null; }
  }

  window.PaperBurn = { burn, reset };
})();
