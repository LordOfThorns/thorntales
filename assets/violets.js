/* violets.js — violets growing on the contacts page (contacts.html).

   The flowers stand on the ground strip <div class="violets">; everything is drawn on one
   fixed canvas over the page (pointer-events: none), in page coordinates, so loose petals
   can fly over the whole window. Now and then a gust of wind crosses the screen (seen as
   pale streaks): stems bend, petals and buds tear off and fly; a bare flower grows a new
   bud after a while. A click on a petal (or a bud) raises a small gust there that tears it.
*/
(function () {
  'use strict';

  const ground = document.querySelector('.violets');
  if (!ground) return;
  const reduce = window.matchMedia('(prefers-reduced-motion: reduce)').matches;

  const cv = document.createElement('canvas');
  cv.className = 'violets-sky';
  cv.setAttribute('aria-hidden', 'true');
  document.body.appendChild(cv);
  const ctx = cv.getContext('2d');

  const SPEED = 650;          // px/s, how fast a gust front crosses the screen
  const DEG = Math.PI / 180;
  const rnd = (a, b) => a + Math.random() * (b - a);
  const lerp = (a, b, k) => a + (b - a) * k;
  const ease = (k) => (k <= 0 ? 0 : k >= 1 ? 1 : k * k * (3 - 2 * k));

  // petals in the head frame (0 = right, +90 = down): two upper, two side, the lower lip
  const PETALS = [
    { a: -118, len: 1.0, wid: 0.58, dark: 9 },
    { a: -62, len: 1.0, wid: 0.58, dark: 9 },
    { a: 172, len: 0.9, wid: 0.48, dark: 0 },
    { a: 8, len: 0.9, wid: 0.48, dark: 0 },
    { a: 90, len: 1.0, wid: 0.62, dark: 0, lip: true },
  ];
  const BUD_A = 118; // closed petals point along the bud (drawBud: +y turned by 0.5 rad)
  const OPEN_AT = [0.3, 0.36, 0.14, 0.18, 0]; // when each petal starts to unfold: the lip first

  let W = 0, H = 0, dpr = 1;
  let flowers = [];
  let parts = [];   // loose petals and buds
  let streaks = []; // visible wind
  let gusts = [];
  let clock = 0; // ms of animation time (stops while the tab sleeps)
  let nextGust = rnd(4000, 7000);
  let G = { x: 0, y: 0, w: 0 }; // ground line in page coordinates

  // ---------- Setup ----------

  function newFlower(u, wait) {
    const f = {
      u, h: rnd(55, 105), s: rnd(1.25, 1.7), lean: rnd(-0.35, 0.35),
      flex: rnd(0.8, 1.2), ph: rnd(0, 6.28), fr: rnd(0.8, 1.3),
      hue: rnd(258, 284), sat: rnd(42, 62), lit: rnd(40, 52),
      state: reduce ? 'bloom' : 'sprout', t: 0, wait: reduce ? 0 : wait,
      timer: 0, center: true, petals: [],
      leaves: [],
    };
    const n = 3 + Math.floor(Math.random() * 3);
    for (let i = 0; i < n; i++) {
      const side = i === 0 ? -1 : i === 1 ? 1 : (Math.random() < 0.5 ? -1 : 1);
      f.leaves.push({ side, len: rnd(14, 30) * f.s, size: rnd(10, 15) * f.s, ang: side * rnd(20, 70) * DEG, ph: rnd(0, 6.28), fx: rnd(0.65, 1), hue: rnd(132, 150) });
    }
    resetPetals(f);
    return f;
  }

  function resetPetals(f) {
    f.petals = PETALS.map((p) => ({ ...p, on: true }));
    f.center = true;
  }

  // grass like on the projects page: a dense back layer behind the flowers, a sparse short
  // front one; x is a share of the ground width
  const GRASS = [
    { step: 3, h: [16, 54], w: [2, 3.6], tops: ['rgba(70,125,150,.55)', 'rgba(100,155,175,.6)'], foot: 'rgba(5,10,20,.9)' },
    { step: 9, h: [8, 24], w: [2.4, 4.2], tops: ['rgba(110,165,185,.7)', 'rgba(140,195,210,.75)'], foot: 'rgba(3,6,12,.95)' },
  ];
  let grassW = 0;

  function buildGrass(width) {
    for (const L of GRASS) {
      L.blades = [];
      for (let x = -10; x < width + 10; x += L.step * rnd(0.6, 1.4)) {
        L.blades.push({ u: x / width, h: rnd(L.h[0], L.h[1]), w: rnd(L.w[0], L.w[1]), flex: rnd(0.7, 1.3), lean: rnd(-0.15, 0.15), ph: rnd(0, 6.28), shade: Math.random() < 0.35 ? 1 : 0 });
      }
    }
  }

  // forget-me-nots: a few low clusters between the violets, each a stem or two of tiny
  // sky-blue florets; strong gusts take florets away, they come back later
  let forgets = [];
  function buildForgets() {
    forgets = [];
    const us = flowers.map((f) => f.u).sort((a, b) => a - b);
    const gaps = [];
    for (let i = 0; i <= us.length; i++) gaps.push([i ? us[i - 1] : 0, i < us.length ? us[i] : 1]);
    for (const [a, b] of gaps) {
      if (Math.random() < 0.45) continue;
      const u = lerp(a, b, rnd(0.3, 0.7));
      const stems = [];
      const ns = 1 + Math.floor(Math.random() * 3);
      for (let k = 0; k < ns; k++) {
        const fl = [];
        const n = 5 + Math.floor(Math.random() * 6);
        for (let j = 0; j < n; j++) fl.push({ dx: rnd(-7, 7), dy: rnd(-6, 5) - j * 0.6, r: rnd(2.7, 3.7), on: true, timer: 0, hue: rnd(200, 215), wait: rnd(0, 1.2) });
        stems.push({ dx: rnd(-9, 9), h: rnd(26, 50), lean: rnd(-0.3, 0.3), ph: rnd(0, 6.28), fl });
      }
      forgets.push({ u, stems, grow: 0, wait: reduce ? 0 : rnd(1, 3.5) });
    }
  }

  function build() {
    const r = ground.getBoundingClientRect();
    if (Math.abs(r.width - grassW) > 1) { grassW = r.width; buildGrass(r.width); }
    const n = Math.max(3, Math.min(7, Math.round(r.width / 105)));
    if (flowers.length === n) return;
    flowers = [];
    for (let i = 0; i < n; i++) {
      const u = (i + 0.5 + rnd(-0.25, 0.25)) / n;
      flowers.push(newFlower(u, i * 0.45 + rnd(0, 0.6)));
    }
    buildForgets();
  }

  function resize() {
    dpr = Math.min(2, window.devicePixelRatio || 1);
    W = window.innerWidth;
    H = window.innerHeight;
    cv.width = Math.round(W * dpr);
    cv.height = Math.round(H * dpr);
    build();
  }

  function measure() {
    const r = ground.getBoundingClientRect();
    G = { x: r.left + window.scrollX, y: r.bottom + window.scrollY - 16, w: r.width };
  }

  // ---------- Wind ----------

  // signed wind strength at screen x (about -1.3..1.3)
  function windAt(now, x) {
    let v = 0;
    for (const g of gusts) {
      const d = g.local ? Math.abs(x - g.x0) : (g.dir > 0 ? x + 200 : W + 200 - x);
      const p = (now - g.start - (d / SPEED) * 1000) / g.dur;
      if (p <= 0 || p >= 1) continue;
      let e = Math.sin(Math.PI * p);
      e *= e * (1 + 0.3 * Math.sin(p * 23 + g.seed));
      if (g.local) e *= Math.exp(-Math.abs(x - g.x0) / 200);
      v += g.dir * g.str * e;
    }
    return v;
  }

  function addGust(now, opts) {
    const g = { start: now, dur: rnd(2200, 3800), str: rnd(0.35, 1.15), dir: Math.random() < 0.7 ? 1 : -1, seed: rnd(0, 6), ...opts };
    gusts.push(g);
    // streaks ride with the front
    const n = g.local ? 4 : Math.round(5 + g.str * 8);
    const top = G.y - window.scrollY - 230, bottom = G.y - window.scrollY + 10;
    for (let i = 0; i < n; i++) {
      const len = rnd(90, 200);
      let x, y, delay;
      if (g.local) {
        x = g.x0 - g.dir * rnd(140, 260);
        y = g.y0 + rnd(-40, 40);
        delay = rnd(0, 250);
      } else {
        x = g.dir > 0 ? -len : W + len;
        y = rnd(top, bottom);
        delay = rnd(0, g.dur * 0.7);
      }
      streaks.push({ x, y: y + window.scrollY, len, dir: g.dir, v: SPEED * rnd(0.9, 1.25), amp: rnd(3, 9), ph: rnd(0, 6), born: now + delay, life: g.local ? 0.9 : rnd(1.6, 2.6), a: rnd(0.12, 0.28) * Math.min(1, g.str + 0.3) });
    }
  }

  // ---------- Geometry ----------

  function stemOf(f, now, w) {
    const bx = G.x + f.u * G.w, by = G.y;
    const grow = f.state === 'sprout' ? ease(f.t) : 1;
    const len = f.h * grow;
    const sway = (Math.sin(now * 0.0011 * f.fr + f.ph) * 2.5 + w * 24 * f.flex) * grow;
    const hx = bx + f.lean * len * 0.25 + sway;
    const hy = by - len + Math.abs(sway) * 0.18;
    return { bx, by, hx, hy, cx: bx + (hx - bx) * 0.2, cy: by - len * 0.6, tilt: sway * 0.025 + f.lean * 0.3, grow };
  }

  // one petal of the head: angle in the head frame, length, width, open share
  function petalPose(f, p, i, st, open, now, w) {
    const e = ease((open - OPEN_AT[i]) / (1 - OPEN_AT[i]));
    const flutter = Math.sin(now * 0.02 + i * 1.7 + f.ph) * 0.18 * Math.min(1, Math.abs(w));
    const a = lerp(BUD_A, p.a, e) * DEG + st.tilt + flutter;
    const L = 12 * f.s * p.len * (0.85 + 0.15 * e);
    const Wd = 12 * f.s * p.wid * (0.26 + 0.74 * e);
    return { a, L, W: Wd, e };
  }

  // the top of one forget-me-not stem (page coordinates) and the wind there
  function forgetTip(c, s, now) {
    const bx = G.x + c.u * G.w + s.dx;
    const w = windAt(now, bx - window.scrollX);
    const g = ease(c.grow);
    const sway = (Math.sin(now * 0.0014 + s.ph) * 1.5 + w * 14) * g;
    return { bx, x: bx + s.lean * s.h * 0.3 * g + sway, y: G.y - s.h * g + Math.abs(sway) * 0.15, w, g };
  }

  function drawFloret(fl, scale) {
    const r = fl.r * scale;
    ctx.fillStyle = `hsl(${fl.hue}, 70%, 68%)`;
    ctx.beginPath();
    for (let k = 0; k < 5; k++) {
      const a = k * 1.2566 - 1.57;
      ctx.moveTo(Math.cos(a) * r * 0.55 + r * 0.45, Math.sin(a) * r * 0.55);
      ctx.arc(Math.cos(a) * r * 0.55, Math.sin(a) * r * 0.55, r * 0.45, 0, Math.PI * 2);
    }
    ctx.fill();
    ctx.fillStyle = 'hsl(50, 90%, 72%)';
    ctx.beginPath();
    ctx.arc(0, 0, r * 0.24, 0, Math.PI * 2);
    ctx.fill();
  }

  function openOf(f) {
    return f.state === 'open' ? f.t : f.state === 'bloom' || f.state === 'bare' ? 1 : 0;
  }

  // ---------- Update ----------

  function tear(f, i, st, now, w, push) {
    const p = f.petals[i];
    if (!p.on) return;
    const pose = petalPose(f, p, i, st, openOf(f), now, w);
    p.on = false;
    parts.push({
      kind: 'petal', x: st.hx + Math.cos(pose.a) * pose.L * 0.5, y: st.hy + Math.sin(pose.a) * pose.L * 0.5,
      vx: (push || w * 140) + rnd(-20, 20), vy: rnd(-45, -10), rot: pose.a, vr: rnd(-4, 4),
      spin: rnd(0, 6), sp: rnd(3, 8), L: pose.L, W: pose.W, f, p, life: 0, land: null,
    });
    if (f.petals.every((q) => !q.on)) { f.state = 'bare'; f.timer = rnd(4, 8); }
  }

  function tearBud(f, st, w, push) {
    const k = f.state === 'bud' ? f.t : 1;
    parts.push({
      kind: 'bud', x: st.hx, y: st.hy, vx: (push || w * 120) + rnd(-15, 15), vy: rnd(-35, -10),
      rot: st.tilt, vr: rnd(-5, 5), spin: 0, sp: 0, k, f, life: 0, land: null,
    });
    f.state = 'bare';
    f.center = false;
    f.timer = rnd(3, 6);
  }

  function update(now, dt) {
    if (!reduce && now > nextGust) {
      addGust(now, {});
      nextGust = now + rnd(6500, 15000);
    }
    gusts = gusts.filter((g) => now < g.start + g.dur + ((W + 600) / SPEED) * 1000);

    for (const f of flowers) {
      if (f.wait > 0) { f.wait -= dt; continue; }
      const st = stemOf(f, now, windAt(now, G.x + f.u * G.w - window.scrollX));
      const w = windAt(now, st.hx - window.scrollX);
      if (f.state === 'sprout') { f.t += dt / 2.2; if (f.t >= 1) { f.state = 'bud'; f.t = 0; } }
      else if (f.state === 'bud') { f.t += dt / 2; if (f.t >= 1) { f.state = 'open'; f.t = 0; } }
      else if (f.state === 'open') { f.t += dt / 1.6; if (f.t >= 1) { f.state = 'bloom'; f.t = 1; } }
      else if (f.state === 'bare') { f.timer -= dt; if (f.timer <= 0) { resetPetals(f); f.state = 'bud'; f.t = 0; } }

      const aw = Math.abs(w);
      const closed = f.state === 'bud' || (f.state === 'open' && f.t < 0.5);
      if (closed && f.state !== 'sprout') {
        if (f.t > 0.3 && Math.random() < 0.45 * Math.max(0, aw - 0.6) ** 2 * dt) tearBud(f, st, w);
      } else if (f.state === 'open' || f.state === 'bloom') {
        const rate = 1.8 * Math.max(0, aw - 0.32) ** 2;
        for (let i = 0; i < f.petals.length; i++) if (f.petals[i].on && Math.random() < rate * dt) tear(f, i, st, now, w);
      }
    }

    for (const c of forgets) {
      if (c.wait > 0) { c.wait -= dt; continue; }
      c.grow = Math.min(1, c.grow + dt / 2.5);
      for (const s of c.stems) {
        const tip = forgetTip(c, s, now);
        const aw = Math.abs(tip.w);
        for (const fl of s.fl) {
          if (!fl.on) { fl.timer -= dt; if (fl.timer <= 0) { fl.on = true; fl.wait = 0; fl.open = 0; } continue; }
          fl.open = Math.min(1, (fl.open ?? 0) + dt / 1.5);
          if (c.grow >= 1 && Math.random() < 1.2 * Math.max(0, aw - 0.55) ** 2 * dt) {
            fl.on = false;
            fl.timer = rnd(6, 12);
            parts.push({ kind: 'forget', x: tip.x + fl.dx, y: tip.y + fl.dy, vx: tip.w * 120 + rnd(-15, 15), vy: rnd(-30, -5), rot: rnd(0, 6), vr: rnd(-5, 5), spin: rnd(0, 6), sp: rnd(3, 7), fl, life: 0, land: null });
          }
        }
      }
    }

    for (const q of parts) {
      q.life += dt;
      if (q.land != null) { q.vx *= 0.9; q.x += q.vx * dt; continue; }
      const w = windAt(now, q.x - window.scrollX);
      const air = w * 230 + Math.sin(q.life * q.sp + q.spin) * 35;
      q.vx += (air - q.vx) * Math.min(1, dt * 1.6);
      q.vy += (q.kind === 'bud' ? 80 : 38) * dt;
      q.vy -= Math.abs(w) * 30 * dt;                    // gusts lift a little
      q.vy = Math.min(q.vy, q.kind === 'bud' ? 120 : 45);
      q.x += q.vx * dt;
      q.y += q.vy * dt;
      q.rot += q.vr * dt * (0.4 + Math.abs(w));
      q.spin += q.sp * dt;
      const floor = G.y + 4 + (q.seedY ??= rnd(0, 10));
      if (q.y >= floor && q.vy > 0 && q.x > G.x - 40 && q.x < G.x + G.w + 40) { q.y = floor; q.land = q.life; }
    }
    // landed ones fade after a while, flown-off ones leave the screen
    parts = parts.filter((q) => {
      if (q.land != null) return q.life - q.land < 7;
      return q.x > -80 && q.x < W + 80 && q.y < G.y + 400 && q.life < 30;
    });
    streaks = streaks.filter((s) => now < s.born + s.life * 1000);
  }

  // ---------- Drawing ----------

  function petalPath(L, Wd) {
    ctx.beginPath();
    ctx.moveTo(0, 0);
    ctx.bezierCurveTo(L * 0.25, -Wd * 0.95, L * 1.12, -Wd * 0.85, L, 0);
    ctx.bezierCurveTo(L * 1.12, Wd * 0.85, L * 0.25, Wd * 0.95, 0, 0);
  }

  function drawPetal(f, p, L, Wd, e = 1) {
    const g = ctx.createLinearGradient(0, 0, L, 0);
    const l = f.lit - p.dark;
    if (p.lip) {
      // the pale throat shows only as the petal opens (a closed bud is violet all over)
      const k = ease((e - 0.5) / 0.5);
      g.addColorStop(0, `hsl(${lerp(f.hue, 48, k)}, ${lerp(f.sat, 70, k)}%, ${lerp(l + 4, 78, k)}%)`);
      g.addColorStop(0.22, `hsl(${f.hue}, ${lerp(f.sat, f.sat * 0.4, k)}%, ${lerp(l + 4, 88, k)}%)`);
      g.addColorStop(0.45, `hsl(${f.hue}, ${f.sat}%, ${l + 6}%)`);
    } else {
      g.addColorStop(0, `hsl(${f.hue}, ${f.sat * 0.6}%, ${l + 26}%)`);
      g.addColorStop(0.4, `hsl(${f.hue}, ${f.sat}%, ${l + 4}%)`);
    }
    g.addColorStop(1, `hsl(${f.hue + 6}, ${f.sat}%, ${l - 10}%)`);
    petalPath(L, Wd);
    ctx.fillStyle = g;
    ctx.fill();
    ctx.strokeStyle = `hsla(${f.hue}, 40%, 12%, .45)`;
    ctx.lineWidth = 0.6;
    ctx.stroke();
    if (p.lip || p.a === 172 || p.a === 8) {
      // dark honey guides from the throat
      ctx.strokeStyle = `hsla(${f.hue + 10}, 60%, 16%, .75)`;
      ctx.lineWidth = 0.7;
      const n = p.lip ? 5 : 3;
      for (let i = 0; i < n; i++) {
        const k = (i - (n - 1) / 2) / n;
        ctx.beginPath();
        ctx.moveTo(L * 0.08, 0);
        ctx.quadraticCurveTo(L * 0.3, Wd * k * 0.9, L * (p.lip ? 0.55 : 0.4) - Math.abs(k) * L * 0.15, Wd * k * 1.2);
        ctx.stroke();
      }
    }
  }

  function drawBud(f, k, rot) {
    const s = f.s * (0.45 + 0.55 * k);
    ctx.save();
    ctx.rotate(rot + 0.5);
    const g = ctx.createLinearGradient(0, -2, 0, 12 * s);
    g.addColorStop(0, `hsl(${f.hue}, ${f.sat}%, ${f.lit - 8}%)`);
    g.addColorStop(1, `hsl(${f.hue + 8}, ${f.sat}%, ${f.lit - 18}%)`);
    ctx.beginPath();
    ctx.moveTo(0, 0);
    ctx.bezierCurveTo(4.5 * s, 2 * s, 3.5 * s, 9 * s, 0, 12 * s);
    ctx.bezierCurveTo(-3.5 * s, 9 * s, -4.5 * s, 2 * s, 0, 0);
    ctx.fillStyle = g;
    ctx.fill();
    // sepals
    ctx.strokeStyle = 'hsl(140, 28%, 26%)';
    ctx.lineWidth = 1.2;
    ctx.beginPath();
    ctx.moveTo(0, 0); ctx.quadraticCurveTo(3 * s, 2 * s, 2.5 * s, 5 * s);
    ctx.moveTo(0, 0); ctx.quadraticCurveTo(-3 * s, 2 * s, -2.5 * s, 5 * s);
    ctx.stroke();
    ctx.restore();
  }

  // the left half of a violet leaf in unit size: heart-shaped with a deep notch at the
  // petiole and a scalloped (crenate) edge, from the notch (0, 0) round to the tip (0, -1.15)
  const LEAF = (() => {
    const P = [[0, 0], [-0.52, 0.46], [-1.1, -0.28], [0, -1.15]];
    const pts = [];
    const N = 44, TEETH = 11;
    for (let i = 0; i <= N; i++) {
      const t = i / N, u = 1 - t;
      const b = (k) => u * u * u * P[0][k] + 3 * u * u * t * P[1][k] + 3 * u * t * t * P[2][k] + t * t * t * P[3][k];
      const d = (k) => 3 * u * u * (P[1][k] - P[0][k]) + 6 * u * t * (P[2][k] - P[1][k]) + 3 * t * t * (P[3][k] - P[2][k]);
      const dx = d(0), dy = d(1), l = Math.hypot(dx, dy) || 1;
      const tooth = t > 0.05 && t < 0.96 ? 0.035 * Math.abs(Math.sin(t * Math.PI * TEETH)) : 0;
      pts.push([b(0) + (dy / l) * tooth, b(1) - (dx / l) * tooth]);
    }
    return pts;
  })();

  function leafPath(sx, sy, half) {
    ctx.beginPath();
    ctx.moveTo(0, 0);
    for (const [x, y] of LEAF) ctx.lineTo(x * sx, y * sy);
    if (half) { ctx.lineTo(0, 0); return; }
    for (let i = LEAF.length - 1; i >= 0; i--) ctx.lineTo(-LEAF[i][0] * sx, LEAF[i][1] * sy);
    ctx.closePath();
  }

  function drawLeaf(x, y, size, ang, lf) {
    ctx.save();
    ctx.translate(x, y);
    ctx.rotate(ang);
    const sx = size * lf.fx, sy = size;
    const h = lf.hue;
    const g = ctx.createRadialGradient(0, -sy * 0.5, 0, 0, -sy * 0.45, sy * 1.05);
    g.addColorStop(0, `hsl(${h}, 30%, 27%)`);
    g.addColorStop(0.7, `hsl(${h + 6}, 30%, 18%)`);
    g.addColorStop(1, `hsl(${h + 10}, 32%, 11%)`);
    leafPath(sx, sy);
    ctx.fillStyle = g;
    ctx.fill();
    ctx.strokeStyle = `hsla(${h - 20}, 30%, 55%, .16)`;
    ctx.lineWidth = 0.6;
    ctx.stroke();
    // the leaf is folded a little along the midrib: one half lies in shade
    leafPath(lf.side > 0 ? -sx : sx, sy, true);
    ctx.fillStyle = 'rgba(0, 0, 0, .2)';
    ctx.fill();
    // veins: the midrib, palmate veins from the base, two pairs higher up
    ctx.strokeStyle = `hsla(${h - 30}, 32%, 58%, .3)`;
    ctx.lineWidth = 0.75;
    ctx.beginPath();
    ctx.moveTo(0, 0);
    ctx.quadraticCurveTo(sx * 0.04, -sy * 0.6, 0, -sy * 1.08);
    for (const side of [-1, 1]) {
      for (const [from, ti] of [[0.04, 10], [0.06, 19], [0.42, 30], [0.68, 37]]) {
        const [ex, ey] = LEAF[ti];
        const tx = -side * ex * sx * 0.84, ty = ey * sy * 0.86;
        const fy = -sy * from;
        ctx.moveTo(0, fy);
        ctx.quadraticCurveTo(tx * 0.45, fy + (ty - fy) * 0.15 - sy * 0.12, tx, ty);
      }
    }
    ctx.stroke();
    ctx.restore();
  }

  function drawGrass(L, now) {
    const base = G.y + 3;
    const sx = window.scrollX;
    for (let s = 0; s < 2; s++) {
      ctx.beginPath();
      for (const bl of L.blades) {
        if (bl.shade !== s) continue;
        const x = G.x + bl.u * G.w;
        const bend = bl.lean + Math.sin(now * 0.0012 + bl.ph) * 0.05 + windAt(now, x - sx) * 0.6 * bl.flex;
        const h = bl.h * (1 - Math.min(0.4, Math.abs(bend) * 0.32)); // a bent blade is lower
        const tipX = x + bend * bl.h, tipY = base - h;
        const midX = x + bend * bl.h * 0.35, midY = base - h * 0.55;
        ctx.moveTo(x - bl.w / 2, base);
        ctx.quadraticCurveTo(midX - bl.w * 0.2, midY, tipX, tipY);
        ctx.quadraticCurveTo(midX + bl.w * 0.2, midY, x + bl.w / 2, base);
        ctx.closePath();
      }
      const gr = ctx.createLinearGradient(0, base, 0, base - L.h[1]);
      gr.addColorStop(0, L.foot);
      gr.addColorStop(1, L.tops[s]);
      ctx.fillStyle = gr;
      ctx.fill();
    }
  }

  function drawForgets(now) {
    for (const c of forgets) {
      if (c.wait > 0) continue;
      for (const s of c.stems) {
        const tip = forgetTip(c, s, now);
        ctx.strokeStyle = 'hsl(150, 22%, 26%)';
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.moveTo(tip.bx, G.y);
        ctx.quadraticCurveTo(tip.bx + (tip.x - tip.bx) * 0.2, G.y - s.h * 0.55 * tip.g, tip.x, tip.y);
        // short twigs to the florets
        for (const fl of s.fl) {
          if (!fl.on) continue;
          ctx.moveTo(tip.x, tip.y + 2);
          ctx.lineTo(tip.x + fl.dx * tip.g, tip.y + fl.dy * tip.g);
        }
        ctx.stroke();
        if (c.grow < 0.6) continue;
        const k = ease((c.grow - 0.6) / 0.4);
        for (const fl of s.fl) {
          if (!fl.on) continue;
          ctx.save();
          ctx.translate(tip.x + fl.dx * tip.g, tip.y + fl.dy * tip.g);
          drawFloret(fl, k * ease(fl.open ?? 0));
          ctx.restore();
        }
      }
    }
  }

  function draw(now) {
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);
    const sx = window.scrollX, sy = window.scrollY;
    ctx.translate(-sx, -sy);
    const visible = G.y - sy > -250 && G.y - sy < H + 300;

    if (visible) {
      // a cold shadow of earth under the flowers
      // (a radial gradient squeezed into a flat ellipse, so it has no edges)
      ctx.save();
      ctx.translate(G.x + G.w / 2, G.y + 4);
      ctx.scale(1, 22 / (G.w * 0.55));
      const sg = ctx.createRadialGradient(0, 0, 0, 0, 0, G.w * 0.55);
      sg.addColorStop(0, 'rgba(0,0,0,.42)');
      sg.addColorStop(1, 'rgba(0,0,0,0)');
      ctx.fillStyle = sg;
      ctx.beginPath();
      ctx.arc(0, 0, G.w * 0.55, 0, Math.PI * 2);
      ctx.fill();
      ctx.restore();

      drawGrass(GRASS[0], now);
      const poses = flowers.map((f) => (f.wait > 0 ? null : stemOf(f, now, windAt(now, G.x + f.u * G.w - sx))));
      // leaves
      flowers.forEach((f, i) => {
        const bx = G.x + f.u * G.w, w = windAt(now, bx - sx);
        const grow = f.wait > 0 ? 0 : poses[i].grow;
        for (const lf of f.leaves) {
          const sw = Math.sin(now * 0.0013 + lf.ph) * 0.04 + w * 0.18;
          const g2 = Math.min(1, grow * 1.6);
          if (g2 <= 0) continue;
          const tx = bx + lf.side * lf.len * 0.55 * g2, ty = G.y - lf.len * 0.35 * g2;
          ctx.strokeStyle = 'hsl(140, 24%, 22%)';
          ctx.lineWidth = 1.1;
          ctx.beginPath();
          ctx.moveTo(bx, G.y);
          ctx.quadraticCurveTo(bx + lf.side * lf.len * 0.2, G.y - lf.len * 0.35 * g2, tx, ty);
          ctx.stroke();
          drawLeaf(tx, ty, lf.size * g2, lf.ang + sw, lf);
        }
      });
      drawForgets(now);
      // stems and heads
      flowers.forEach((f, i) => {
        const st = poses[i];
        if (!st) return;
        ctx.strokeStyle = 'hsl(140, 22%, 24%)';
        ctx.lineWidth = 1.5 * f.s;
        ctx.beginPath();
        ctx.moveTo(st.bx, st.by);
        ctx.quadraticCurveTo(st.cx, st.cy, st.hx, st.hy);
        ctx.stroke();
        if (f.state === 'sprout') return;
        const w = windAt(now, st.hx - sx);
        ctx.save();
        ctx.translate(st.hx, st.hy);
        if (f.state === 'bud') {
          drawBud(f, f.t, st.tilt);
        } else {
          const open = openOf(f);
          // back petals first, the lip last
          const order = [0, 1, 2, 3, 4];
          for (const j of order) {
            const p = f.petals[j];
            if (!p.on) continue;
            const pose = petalPose(f, p, j, st, open, now, w);
            ctx.save();
            ctx.rotate(pose.a);
            drawPetal(f, p, pose.L, pose.W, pose.e);
            ctx.restore();
          }
          // the bud's skin fades while the petals inside begin to part
          if (open < 0.35) {
            ctx.globalAlpha = 1 - open / 0.35;
            drawBud(f, 1, st.tilt);
            ctx.globalAlpha = 1;
          }
          if (f.center && f.state !== 'bare') {
            // the heart shows only once the petals have spread
            const c = ease((open - 0.55) / 0.45);
            if (c > 0) {
              ctx.fillStyle = `hsla(46, 85%, 60%, ${c})`;
              ctx.beginPath();
              ctx.arc(0, 0, 1.9 * f.s * (0.5 + 0.5 * c), 0, Math.PI * 2);
              ctx.fill();
            }
          } else {
            // a bare flower keeps only its small green seed box
            ctx.fillStyle = 'hsl(140, 26%, 26%)';
            ctx.beginPath();
            ctx.arc(0, 0, 1.4 * f.s, 0, Math.PI * 2);
            ctx.fill();
          }
        }
        ctx.restore();
      });
      drawGrass(GRASS[1], now);
    }

    // loose petals and buds
    for (const q of parts) {
      const fade = q.land != null ? Math.max(0, 1 - (q.life - q.land - 4) / 3) : 1;
      if (fade <= 0) continue;
      ctx.save();
      ctx.globalAlpha = Math.min(1, fade);
      ctx.translate(q.x, q.y);
      ctx.rotate(q.rot);
      if (q.kind === 'forget') {
        ctx.scale(1, q.land != null ? 1 : Math.max(0.2, Math.abs(Math.cos(q.spin))));
        drawFloret(q.fl, 1);
      } else if (q.kind === 'bud') {
        drawBud(q.f, q.k, 0);
      } else {
        const flip = q.land != null ? 1 : Math.cos(q.spin);
        ctx.scale(1, Math.max(0.12, Math.abs(flip)));
        ctx.translate(-q.L / 2, 0);
        drawPetal(q.f, q.p, q.L, q.W);
      }
      ctx.restore();
    }

    // wind streaks
    ctx.lineCap = 'round';
    for (const s of streaks) {
      const age = (now - s.born) / 1000;
      if (age < 0) continue;
      const k = age / s.life;
      const head = s.x + s.dir * s.v * age;
      const alpha = s.a * Math.sin(Math.PI * k);
      const N = 14;
      for (let i = 0; i < N - 1; i++) {
        const x1 = head - s.dir * (s.len * i) / N, x2 = head - s.dir * (s.len * (i + 1)) / N;
        const y1 = s.y + Math.sin(s.ph + i * 0.45 + age * 3) * s.amp;
        const y2 = s.y + Math.sin(s.ph + (i + 1) * 0.45 + age * 3) * s.amp;
        ctx.strokeStyle = `rgba(205, 212, 255, ${alpha * (1 - i / N)})`;
        ctx.lineWidth = 1.1;
        ctx.beginPath();
        ctx.moveTo(x1 + sx, y1);
        ctx.lineTo(x2 + sx, y2);
        ctx.stroke();
      }
    }
  }

  // ---------- Clicks ----------

  // the petal (or bud) under a point in page coordinates
  function hit(px, py, now) {
    let best = null, bd = Infinity;
    for (const f of flowers) {
      if (f.wait > 0 || f.state === 'sprout' || f.state === 'bare') continue;
      const st = stemOf(f, now, windAt(now, G.x + f.u * G.w - window.scrollX));
      if (f.state === 'bud') {
        const d = Math.hypot(px - st.hx, py - (st.hy + 5 * f.s));
        if (d < 12 * f.s && d < bd) { bd = d; best = { f, st, bud: true }; }
        continue;
      }
      const w = windAt(now, st.hx - window.scrollX);
      f.petals.forEach((p, i) => {
        if (!p.on) return;
        const pose = petalPose(f, p, i, st, openOf(f), now, w);
        const cx = st.hx + Math.cos(pose.a) * pose.L * 0.55, cy = st.hy + Math.sin(pose.a) * pose.L * 0.55;
        const d = Math.hypot(px - cx, py - cy);
        if (d < pose.L * 0.5 + 5 && d < bd) { bd = d; best = { f, st, i, w }; }
      });
    }
    return best;
  }

  const skip = (e) => e.target.closest && e.target.closest('a, button, input, textarea, select, [contenteditable]');

  window.addEventListener('pointerdown', (e) => {
    if (skip(e)) return;
    const now = clock;
    const px = e.clientX + window.scrollX, py = e.clientY + window.scrollY;
    const h = hit(px, py, now);
    if (!h) return;
    const dir = Math.sign(px - h.st.hx) || (Math.random() < 0.5 ? -1 : 1);
    addGust(now - 350, { local: true, x0: e.clientX, y0: e.clientY, dir, str: 0.95, dur: 1500 });
    if (h.bud) tearBud(h.f, h.st, 0, dir * 160);
    else tear(h.f, h.i, h.st, now, h.w, dir * 170);
  });

  window.addEventListener('pointermove', (e) => {
    if (e.pointerType !== 'mouse') return;
    const over = !skip(e) && hit(e.clientX + window.scrollX, e.clientY + window.scrollY, clock);
    document.documentElement.style.cursor = over ? 'pointer' : '';
  });

  // ---------- Loop ----------

  window.addEventListener('resize', resize);
  resize();
  let last = performance.now();
  function frame(now) {
    const dt = Math.min(0.1, (now - last) / 1000);
    last = now;
    clock += dt * 1000;
    measure();
    update(clock, dt);
    draw(clock);
    requestAnimationFrame(frame);
  }
  requestAnimationFrame(frame);
})();
