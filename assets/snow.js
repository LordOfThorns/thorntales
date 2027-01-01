/* snow.js — snow over the Polar Night front page (polar-night.html without a query).

   One fixed canvas over the window (pointer-events: none). Flakes of three depths fall and
   sway; those that reach the end of the page settle into drifts lying on the page bottom
   (a height per 3 px column, slumping to a steady slope). Now and then a blizzard comes:
   the wind rises, much more snow flies almost level, pale streaks and haze cross the
   screen and the wind lifts snow off the crests of the drifts. Reduced motion: only the
   drifts, still.
*/
(function () {
  'use strict';

  if (location.search) return; // volumes, chapters, notes and the workshop stay calm
  const reduce = window.matchMedia('(prefers-reduced-motion: reduce)').matches;

  const cv = document.createElement('canvas');
  cv.className = 'pn-snow';
  cv.setAttribute('aria-hidden', 'true');
  document.body.appendChild(cv);
  // room under the footer for the drifts
  const floor = document.createElement('div');
  floor.className = 'pn-snow-floor';
  floor.setAttribute('aria-hidden', 'true');
  document.body.appendChild(floor);
  const ctx = cv.getContext('2d');

  const CW = 3;                 // css px per drift column
  const rnd = (a, b) => a + Math.random() * (b - a);
  const ease = (k) => (k <= 0 ? 0 : k >= 1 ? 1 : k * k * (3 - 2 * k));

  let W = 0, H = 0, dpr = 1;
  let maxH = 60;                // highest drift, css px
  let drift = new Float32Array(0);
  let flakes = [];
  let streaks = [];
  let clock = 0;
  let storm = null;             // { t, len, dir, peak }
  let nextStorm = rnd(14000, 26000);
  let wind = 0;                 // px/s, + to the right
  let breeze = rnd(-14, 14);

  function resize() {
    const oldW = W;
    dpr = Math.min(2, window.devicePixelRatio || 1);
    W = window.innerWidth;
    H = window.innerHeight;
    cv.width = Math.round(W * dpr);
    cv.height = Math.round(H * dpr);
    maxH = Math.max(34, Math.min(72, H * 0.085));
    floor.style.height = `${Math.round(maxH + 14)}px`;
    const n = Math.ceil(W / CW) + 1;
    const next = new Float32Array(n);
    if (oldW && drift.length) {
      for (let i = 0; i < n; i++) next[i] = drift[Math.min(drift.length - 1, Math.floor(i * drift.length / n))];
    } else {
      // a first snowfall already lies: low dunes of a few sizes
      const ph = [rnd(0, 6), rnd(0, 6), rnd(0, 6)];
      for (let i = 0; i < n; i++) {
        const x = i / n;
        const w = 0.55 + 0.3 * Math.sin(x * 6 + ph[0]) + 0.18 * Math.sin(x * 15 + ph[1]) + 0.07 * Math.sin(x * 37 + ph[2]);
        next[i] = maxH * 0.55 * w;
      }
    }
    drift = next;
  }

  // ---------- Flakes ----------

  function newFlake(top, stormy) {
    const z = Math.random();                    // 0 far .. 1 near
    const r = stormy ? rnd(0.5, 1.6) : 0.5 + z * z * 2.6;
    return {
      x: rnd(-40, W + 40), y: top ? rnd(-40, -4) : rnd(-20, H),
      r, z,
      vy: stormy ? rnd(20, 110) : 16 + z * 46 + rnd(-4, 4), // near flakes fall faster
      ph: rnd(0, 6.28), fr: rnd(0.4, 1.2), amp: rnd(6, 20) * (0.4 + z),
      a: 0.35 + z * 0.55, stormy,
    };
  }

  const calmCount = () => Math.round(Math.min(450, W * H / 4500));

  // page bottom in window coordinates: the drifts lie on it
  const ground = () => document.documentElement.scrollHeight - window.scrollY;

  function colOf(x) { return Math.max(0, Math.min(drift.length - 1, Math.round(x / CW))); }

  function settle(x, r) {
    const i = colOf(x);
    const v = r * r * 0.55;
    drift[i] += v * 0.5;
    if (i > 0) drift[i - 1] += v * 0.25;
    if (i < drift.length - 1) drift[i + 1] += v * 0.25;
  }

  // snow slides down until no step is steeper than the slope; too high drifts sink slowly
  function slump(dt) {
    const s = 1.1;
    for (let pass = 0; pass < 2; pass++) {
      for (let i = 0; i < drift.length - 1; i++) {
        const d = drift[i] - drift[i + 1];
        if (d > s) { const m = (d - s) * 0.5; drift[i] -= m; drift[i + 1] += m; }
        else if (d < -s) { const m = (-d - s) * 0.5; drift[i] += m; drift[i + 1] -= m; }
      }
    }
    // wind and settling round the surface off a little
    const soft = Math.min(0.2, dt * 0.0004);
    let prev = drift[0];
    for (let i = 1; i < drift.length - 1; i++) {
      const cur = drift[i];
      drift[i] += ((prev + drift[i + 1]) / 2 - cur) * soft;
      prev = cur;
    }
    const sink = dt * 0.0012;
    for (let i = 0; i < drift.length; i++) {
      if (drift[i] > maxH * 0.75) drift[i] -= (drift[i] - maxH * 0.75) * sink + (drift[i] > maxH ? (drift[i] - maxH) * 0.2 : 0);
    }
  }

  // ---------- Blizzard ----------

  function stormLevel() {
    if (!storm) return 0;
    const k = storm.t / storm.len;
    return storm.peak * ease(Math.min(1, k / 0.25)) * ease(Math.min(1, (1 - k) / 0.35));
  }

  function step(dt) {
    clock += dt;
    const s = dt / 1000;

    if (!storm && clock > nextStorm) {
      storm = { t: 0, len: rnd(7000, 12000), dir: Math.random() < 0.5 ? -1 : 1, peak: rnd(0.75, 1) };
    }
    if (storm) {
      storm.t += dt;
      if (storm.t >= storm.len) { storm = null; nextStorm = clock + rnd(25000, 50000); breeze = rnd(-14, 14); }
    }
    const g = stormLevel();
    const gustNoise = Math.sin(clock / 700) * 0.25 + Math.sin(clock / 260) * 0.12;
    const target = breeze + (storm ? storm.dir * g * (430 + 160 * gustNoise) : 0);
    wind += (target - wind) * Math.min(1, s * 1.6);

    // keep the air full: calm snow always, storm snow while the blizzard lasts
    const want = calmCount() + Math.round(g * Math.min(700, W * H / 2200));
    while (flakes.length < want) {
      const f = newFlake(true, flakes.length >= calmCount());
      // in a storm new snow comes in from the windward side too
      if (Math.abs(wind) > 80 && Math.random() < 0.6) { f.x = wind > 0 ? rnd(-60, -5) : rnd(W + 5, W + 60); f.y = rnd(-20, H * 0.9); }
      flakes.push(f);
    }

    const gy = ground();
    const out = [];
    for (const f of flakes) {
      f.ph += f.fr * s;
      const push = wind * (0.35 + f.z * 0.65) * (f.stormy ? 1.25 : 1);
      f.vx = push + Math.cos(f.ph) * f.amp * 0.6;
      // storm snow tumbles: its fall speed shakes with the gusts
      f.vn = f.vy + (f.stormy ? 40 + Math.sin(clock / 320 + f.ph * 3) * 45 : 0) + Math.abs(wind) * 0.05;
      f.x += f.vx * s;
      f.y += f.vn * s;
      const floorY = gy - drift[colOf(f.x)];
      if (f.y >= floorY - f.r && f.x > -2 && f.x < W + 2 && gy < H + maxH) {
        settle(f.x, f.r);
        continue;
      }
      if (f.y > H + 20 || f.x < -120 || f.x > W + 120) {
        // a storm flake gone is not replaced once the blizzard dies down
        continue;
      }
      out.push(f);
    }
    // calm snow keeps its number; the extra storm snow thins out as the storm ends
    flakes = out.length > want ? out.filter((f, i) => !f.stormy || i < want) : out;

    // wind lifts snow off the crests
    if (g > 0.35 && gy < H + maxH) {
      const tries = Math.round(g * 6);
      for (let k = 0; k < tries; k++) {
        const i = Math.floor(Math.random() * drift.length);
        if (drift[i] < 6) continue;
        drift[i] -= 0.5;
        flakes.push({ x: i * CW, y: gy - drift[i] - 1, r: rnd(0.5, 1.2), z: 0.6, vy: rnd(-70, -20), ph: 0, fr: 0, amp: 0, a: 0.7, stormy: true, lift: true });
      }
    }
    for (const f of flakes) if (f.lift) { f.vy += 90 * s; if (f.vy > 20) f.lift = false; }

    // streaks of the blizzard
    if (g > 0.2 && Math.random() < g * s * 18) {
      streaks.push({ x: wind > 0 ? -200 : W + 200, y: rnd(0, H), len: rnd(80, 260), a: rnd(0.05, 0.16) * g, v: wind * rnd(2.2, 3.4), w: rnd(0.6, 1.6) });
    }
    streaks = streaks.filter((k) => { k.x += k.v * s; return k.x > -400 && k.x < W + 400; });

    slump(dt);
    return g;
  }

  // ---------- Drawing ----------

  function drawDrifts(gy) {
    if (gy - maxH - 4 > H) return;
    // the crest as a smooth curve through the column heights
    const crest = (dx, dy) => {
      ctx.moveTo(dx, gy - drift[0] + dy);
      for (let i = 1; i < drift.length - 1; i++) {
        ctx.quadraticCurveTo(i * CW + dx, gy - drift[i] + dy, (i + 0.5) * CW + dx, gy - (drift[i] + drift[i + 1]) / 2 + dy);
      }
      ctx.lineTo(W + dx, gy - drift[drift.length - 1] + dy);
    };
    ctx.beginPath();
    crest(0, 0);
    ctx.lineTo(W + 2, gy + 2);
    ctx.lineTo(-2, gy + 2);
    ctx.closePath();
    const top = gy - maxH;
    const fill = ctx.createLinearGradient(0, top, 0, gy);
    fill.addColorStop(0, 'rgba(232, 240, 255, .96)');
    fill.addColorStop(0.5, 'rgba(214, 226, 248, .95)');
    fill.addColorStop(1, 'rgba(170, 188, 228, .93)');
    ctx.fillStyle = fill;
    ctx.fill();
    // a cold blue shadow under the crest, as if lit from above
    ctx.save();
    ctx.clip();
    ctx.beginPath();
    crest(3, 7);
    ctx.strokeStyle = 'rgba(80, 105, 170, .32)';
    ctx.lineWidth = 9;
    ctx.stroke();
    ctx.restore();
    // frost glints that come and go on the surface
    for (let i = 2; i < drift.length; i += 5) {
      const tw = Math.sin(clock * 0.0017 + i * 12.9898) * Math.sin(clock * 0.0006 + i * 4.1);
      if (tw < 0.8) continue;
      const depth = (i * 7.31 % 1) * Math.min(14, drift[i] * 0.6);
      ctx.fillStyle = `rgba(255, 255, 255, ${(tw - 0.8) * 4.5})`;
      ctx.fillRect(i * CW, gy - drift[i] + 2 + depth, 1.4, 1.4);
    }
    // bright rim
    ctx.beginPath();
    crest(0, 0.5);
    ctx.strokeStyle = 'rgba(255, 255, 255, .8)';
    ctx.lineWidth = 1.2;
    ctx.stroke();
  }

  function draw(g) {
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);
    if (g > 0) {
      ctx.fillStyle = `rgba(200, 215, 240, ${0.09 * g})`;
      ctx.fillRect(0, 0, W, H);
    }
    for (const k of streaks) {
      const grad = ctx.createLinearGradient(k.x, 0, k.x + Math.sign(k.v) * k.len, 0);
      grad.addColorStop(0, 'rgba(230, 238, 255, 0)');
      grad.addColorStop(1, `rgba(230, 238, 255, ${k.a})`);
      ctx.strokeStyle = grad;
      ctx.lineWidth = k.w;
      ctx.beginPath();
      ctx.moveTo(k.x, k.y);
      ctx.lineTo(k.x + Math.sign(k.v) * k.len, k.y + k.len * 0.04);
      ctx.stroke();
    }
    ctx.lineCap = 'round';
    for (const f of flakes) {
      ctx.fillStyle = `rgba(232, 240, 255, ${f.a})`;
      const vx = f.vx || 0, vy = f.vn || f.vy;
      const sp = Math.hypot(vx, vy);
      if (sp > 160) {
        // fast snow blurs along its own path, the faster the longer
        const k = Math.min(0.045, (sp - 120) / 9000) * (0.5 + f.z);
        ctx.strokeStyle = `rgba(232, 240, 255, ${f.a * 0.8})`;
        ctx.lineWidth = f.r * 1.3;
        ctx.beginPath();
        ctx.moveTo(f.x, f.y);
        ctx.lineTo(f.x - vx * k, f.y - vy * k);
        ctx.stroke();
      } else {
        ctx.beginPath();
        ctx.arc(f.x, f.y, f.r, 0, Math.PI * 2);
        ctx.fill();
      }
    }
    drawDrifts(ground());
  }

  resize();
  window.PNSnow = { storm: () => { nextStorm = clock; } }; // for trying the blizzard from the console
  window.addEventListener('resize', resize);
  if (reduce) {
    draw(0);
    window.addEventListener('scroll', () => draw(0), { passive: true });
    window.addEventListener('resize', () => draw(0));
    return;
  }
  for (let i = 0; i < calmCount(); i++) flakes.push(newFlake(false, false));
  let last = performance.now();
  function frame(now) {
    const dt = Math.min(50, now - last);
    last = now;
    draw(step(dt));
    requestAnimationFrame(frame);
  }
  requestAnimationFrame(frame);
})();
