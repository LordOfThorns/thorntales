/* projects.js
   Floating soap-bubble field for projects.html.
   Real projects are links with a small world floating inside; small decorative bubbles
   can be popped for fun and respawn. Below: night sky, grass with daisies, fireflies, moths.
*/
(function () {
  'use strict';

  const tr = (key, fallback) => (window.I18n ? I18n.t(key) : fallback);

  // To add a project, add an entry here (texts: keys in i18n.js).
  const PROJECTS = [
    {
      label: tr('nav.mapGen', 'Генератор карт'),
      desc: tr('projects.mapGen.desc', 'странные карты несуществующих миров'),
      href: '/terrain.html',
      world: 'maps',
    },
    {
      label: tr('nav.randomGen', 'Генератор всего'),
      desc: tr('projects.randomGen.desc', 'случайные вещи и существа'),
      href: '/random.html',
      world: 'odds',
    },
    {
      label: tr('nav.lingua', 'Солитёр Лингва'),
      desc: tr('projects.lingua.desc', 'изучение языков через карточную игру'),
      href: '/lingua.html',
      world: 'cards',
    },
    {
      label: tr('nav.conlang', 'Конструктор языков'),
      desc: tr('projects.conlang.desc', 'вымышленные языки: слова, звуки, правила'),
      href: '/conlang.html',
      world: 'glyphs',
    },
  ];

  const DECOR_COUNT = 11;
  const POP_DELAY_MS = 420;

  const field = document.getElementById('bubbles');
  if (!field) return;

  const reducedMotion = window.matchMedia('(prefers-reduced-motion: reduce)');
  const bubbles = [];
  let W = 0;
  let H = 0;

  // Bubbles fly above the grass: their lowest point is a bit below the grass tips
  let floorY = 0;

  function measure() {
    // the field spans the window; 100vw in CSS includes the scrollbar, so tell CSS its width
    const sbw = window.innerWidth - document.documentElement.clientWidth;
    document.documentElement.style.setProperty('--sbw', `${Math.max(0, sbw)}px`);
    W = field.clientWidth;
    H = field.clientHeight;
    grass.resize();
    floorY = H - grass.height * 0.55;
  }

  function projectSize() {
    return Math.max(140, Math.min(250, W * 0.165));
  }

  function rand(a, b) { return a + Math.random() * (b - a); }

  // ---------- Creation ----------

  function createProjectBubble(p, i) {
    const el = document.createElement('a');
    el.className = 'bubble bubble--project';
    el.href = p.href;
    el.innerHTML = `
      ${Worlds.build(p.world)}
      <span class="bubble__label">${escapeHtml(p.label)}</span>
      ${p.desc ? `<span class="bubble__desc">${escapeHtml(p.desc)}</span>` : ''}`;
    field.appendChild(el);

    const b = makeBody(el, projectSize(), { project: true });
    // Start projects roughly in the middle so they are visible right away
    // Spread them over the width; on a narrow screen they stack loosely instead
    b.x = Math.min(W - b.r, Math.max(b.r, (W * (i + 1)) / (PROJECTS.length + 1)));
    b.y = W < 600 ? b.r + ((floorY - b.r * 2) * i) / Math.max(1, PROJECTS.length - 1) : floorY / 2 + (i % 2 ? -1 : 1) * b.r * 0.25;
    bubbles.push(b);

    el.addEventListener('click', (e) => {
      if (e.button !== 0 || e.ctrlKey || e.metaKey || e.shiftKey || e.altKey) return;
      if (reducedMotion.matches) return;
      e.preventDefault();
      pop(b);
      setTimeout(() => { window.location.href = p.href; }, POP_DELAY_MS);
    });
  }

  function createDecorBubble() {
    const el = document.createElement('span');
    el.className = 'bubble bubble--decor';
    el.setAttribute('aria-hidden', 'true');
    // some small bubbles hold a tiny thing of their own
    if (Math.random() < 0.45) el.innerHTML = Worlds.trinket();
    field.appendChild(el);

    const b = makeBody(el, rand(18, 64), { project: false });
    placeFree(b);
    bubbles.push(b);

    el.addEventListener('pointerdown', () => {
      if (b.popping) return;
      pop(b);
      setTimeout(() => {
        // Respawn somewhere else
        el.classList.remove('is-popping');
        b.popping = false;
        b.r = rand(9, 32);
        applySize(b);
        placeFree(b);
        el.classList.add('is-appearing');
        setTimeout(() => el.classList.remove('is-appearing'), 600);
      }, POP_DELAY_MS + 900);
    });
  }

  function makeBody(el, size, opts) {
    const b = {
      el,
      r: size / 2,
      x: 0,
      y: 0,
      vx: rand(-1, 1),
      vy: rand(-1, 1),
      phase: rand(0, Math.PI * 2),   // for the wobble
      hue: rand(0, 360),             // iridescence offset
      project: opts.project,
      hovered: false,
      popping: false,
    };
    // Base speed: projects drift slower than small bubbles
    const speed = opts.project ? 0.22 : rand(0.25, 0.6);
    const len = Math.hypot(b.vx, b.vy) || 1;
    b.vx = (b.vx / len) * speed;
    b.vy = (b.vy / len) * speed;
    b.speed = speed;

    el.style.setProperty('--hue', `${b.hue.toFixed(0)}deg`);
    el.style.setProperty('--tw', `${(-rand(0, 3.4)).toFixed(2)}s`); // sparkles twinkle out of step
    applySize(b);

    el.addEventListener('pointerenter', () => { b.hovered = true; });
    el.addEventListener('pointerleave', () => { b.hovered = false; });
    el.addEventListener('focus', () => { b.hovered = true; });
    el.addEventListener('blur', () => { b.hovered = false; });
    return b;
  }

  function applySize(b) {
    b.el.style.width = `${b.r * 2}px`;
    b.el.style.height = `${b.r * 2}px`;
  }

  function placeFree(b) {
    // Try a few random spots that don't overlap other bubbles
    for (let attempt = 0; attempt < 40; attempt++) {
      b.x = rand(b.r, Math.max(b.r, W - b.r));
      b.y = rand(b.r, Math.max(b.r, floorY - b.r));
      const clash = bubbles.some((o) => o !== b && Math.hypot(o.x - b.x, o.y - b.y) < o.r + b.r + 6);
      if (!clash) return;
    }
  }

  function pop(b) {
    b.popping = true;
    b.el.classList.add('is-popping');
    burst(b);
  }

  // The film vanishes at once; what is left is a thin ring and droplets flying off its rim
  function burst(b) {
    const el = document.createElement('span');
    el.className = 'bubble-burst';
    el.setAttribute('aria-hidden', 'true');
    el.style.transform = `translate(${b.x.toFixed(1)}px, ${b.y.toFixed(1)}px)`;
    el.style.setProperty('--r', `${b.r.toFixed(1)}px`);
    const ring = document.createElement('span');
    ring.className = 'bubble-burst__ring';
    el.append(ring);
    const drops = Math.max(6, Math.min(16, Math.round(b.r / 3)));
    for (let i = 0; i < drops; i++) {
      const a = (i / drops) * Math.PI * 2 + rand(-0.3, 0.3);
      const far = b.r * rand(1.25, 1.85);
      const d = document.createElement('span');
      d.className = 'bubble-burst__drop';
      d.style.setProperty('--sx', `${(Math.cos(a) * b.r).toFixed(1)}px`);
      d.style.setProperty('--sy', `${(Math.sin(a) * b.r).toFixed(1)}px`);
      d.style.setProperty('--dx', `${(Math.cos(a) * far).toFixed(1)}px`);
      d.style.setProperty('--dy', `${(Math.sin(a) * far + rand(4, 14)).toFixed(1)}px`); // droplets fall a little
      d.style.setProperty('--dur', `${Math.round(rand(320, 520))}ms`);
      el.append(d);
    }
    field.append(el);
    setTimeout(() => el.remove(), 650);
  }

  // ---------- Night: sky, grass, fireflies ----------
  // Canvases inside the field, bottom to top: the sky with twinkling stars, the back grass
  // (behind the bubbles), then the front grass with fireflies (in front of them).
  // The wind is a slow wave plus gusts running across the field; blades under a low bubble
  // lean away from it, and the cursor ruffles them: they swing with its motion and spring back.

  const grass = (() => {
    const make = (cls) => {
      const cv = document.createElement('canvas');
      cv.className = `bubble-field__night bubble-field__night--${cls}`;
      cv.setAttribute('aria-hidden', 'true');
      field.append(cv);
      return cv;
    };
    const sky = { cv: make('sky') };
    const layers = [
      { cv: make('back'), step: 3.2, hMin: 0.45, hMax: 1, wMin: 2.2, wMax: 4,
        tops: ['rgba(70,125,150,.55)', 'rgba(100,155,175,.6)'], foot: 'rgba(5,10,20,.95)',
        daisyEvery: 130, clump: 4, dMin: 0.5, dMax: 0.98, dSize: [5, 7.4], dAlpha: 0.62 },
      { cv: make('front'), step: 7, hMin: 0.22, hMax: 0.6, wMin: 2.6, wMax: 4.6,
        tops: ['rgba(110,165,185,.75)', 'rgba(140,195,210,.8)'], foot: 'rgba(3,6,12,1)',
        daisyEvery: 260, clump: 3, dMin: 0.4, dMax: 0.75, dSize: [6.5, 9], dAlpha: 0.9 },
    ];
    const air = { cv: make('air') }; // moths fly over the whole field, in front of the bubbles
    const g = { height: 0 };
    let gw = 0;
    let gh = 0;      // field height
    let ch = 0;      // grass canvases are taller than the grass: fireflies fly above it
    let stars = [];
    let flies = [];
    let moths = [];

    // the cursor over the field (field coordinates); vx = its last horizontal move
    const ptr = { x: -1e4, y: -1e4, vx: 0, at: 0, inside: false };
    field.addEventListener('pointermove', (e) => {
      const r = field.getBoundingClientRect();
      const x = e.clientX - r.left;
      ptr.vx = ptr.inside ? x - ptr.x : 0;
      ptr.x = x;
      ptr.y = e.clientY - r.top;
      ptr.at = performance.now();
      ptr.inside = true;
    });
    field.addEventListener('pointerleave', () => { ptr.inside = false; ptr.x = -1e4; });

    function setup(cv, w, h) {
      const dpr = Math.min(2, window.devicePixelRatio || 1);
      cv.width = Math.round(w * dpr);
      cv.height = Math.round(h * dpr);
      cv.style.height = `${h}px`;
      const ctx = cv.getContext('2d');
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      return ctx;
    }

    g.resize = () => {
      gw = field.clientWidth;
      gh = field.clientHeight;
      g.height = Math.round(Math.max(70, Math.min(130, gh * 0.2)));
      ch = Math.round(g.height * 2.2);

      sky.ctx = setup(sky.cv, gw, gh);
      stars = [];
      const n = Math.round((gw * gh) / 3600);
      for (let i = 0; i < n; i++) {
        const big = Math.random() < 0.08;
        stars.push({
          x: rand(0, gw),
          y: rand(0, gh - g.height * 0.6),
          r: big ? rand(1.2, 1.8) : rand(0.5, 1.1),
          a: big ? rand(0.7, 1) : rand(0.35, 0.85),
          speed: rand(0.4, 1.6),
          phase: rand(0, Math.PI * 2),
          blue: Math.random() < 0.5,
          big,
        });
      }

      for (const L of layers) {
        L.ctx = setup(L.cv, gw, ch);
        L.fills = L.tops.map((top) => {
          const gr = L.ctx.createLinearGradient(0, ch, 0, ch - g.height);
          gr.addColorStop(0, L.foot);
          gr.addColorStop(1, top);
          return gr;
        });
        L.blades = [];
        for (let x = -6; x < gw + 6; x += L.step * rand(0.6, 1.4)) {
          L.blades.push({
            x,
            h: g.height * rand(L.hMin, L.hMax),
            w: rand(L.wMin, L.wMax),
            flex: rand(0.7, 1.3),       // some blades give in to the wind more
            lean: rand(-0.12, 0.12),    // own slant at rest
            phase: rand(0, Math.PI * 2),
            shade: Math.random() < 0.35 ? 1 : 0,
            ro: 0,                      // ruffle: extra bend from the cursor, springs back
            rv: 0,
          });
        }
        // night daisies among the blades; a few have closed for the night
        L.daisies = [];
        // they grow in small clumps here and there
        for (let cx = rand(0, L.daisyEvery); cx < gw; cx += L.daisyEvery * rand(0.5, 1.5)) {
          for (let k = 1 + Math.floor(rand(0, L.clump)); k > 0; k--) {
            L.daisies.push({
              x: cx + rand(-22, 22),
              h: g.height * rand(L.dMin, L.dMax),
              size: rand(L.dSize[0], L.dSize[1]),
              flex: rand(0.6, 1),
              lean: rand(-0.1, 0.1),
              phase: rand(0, Math.PI * 2),
              tilt: rand(0.38, 0.62),        // how much of the flower's face we see
              turn: rand(0, Math.PI),        // where the petals start
              petals: 11 + Math.floor(rand(0, 5)),
              closed: Math.random() < 0.22,
              ro: 0,
              rv: 0,
            });
          }
        }
      }

      // a few fireflies here and there over the grass
      const count = Math.max(3, Math.min(11, Math.round(gw / 130)));
      flies = Array.from({ length: count }, () => ({
        x: rand(0, gw),
        y: rand(ch - g.height * 2, ch - g.height * 0.6),
        dir: rand(0, Math.PI * 2),
        speed: rand(0.15, 0.35),
        phase: rand(0, Math.PI * 2),
        blink: rand(0.5, 1.1),
      }));

      air.ctx = setup(air.cv, gw, gh);
      // pale moths wander over the field and are drawn to the bubbles' light
      const mc = Math.max(3, Math.min(8, Math.round(gw / 220)));
      moths = Array.from({ length: mc }, () => newMoth());
    };

    function wind(x, t) {
      const span = gw + 800;
      const gustX = ((t * 110) % span) - 400; // a gust runs left to right every ~15 s
      const gust = Math.exp(-(((x - gustX) / 170) ** 2)) * 0.16;
      return 0.07 + 0.05 * Math.sin(t * 0.7 + x * 0.006) + 0.03 * Math.sin(t * 1.7 + x * 0.021) + gust;
    }

    function drawSky(t) {
      const ctx = sky.ctx;
      ctx.clearRect(0, 0, gw, gh);
      for (const s of stars) {
        const tw = 0.55 + 0.45 * Math.sin(t * s.speed + s.phase);
        ctx.globalAlpha = s.a * tw;
        ctx.fillStyle = s.blue ? '#cfe4ff' : '#f2f0ff';
        ctx.beginPath();
        ctx.arc(s.x, s.y, s.r, 0, Math.PI * 2);
        ctx.fill();
        if (s.big) { // a faint cross of light on the brightest ones
          ctx.globalAlpha = s.a * tw * 0.35;
          ctx.fillRect(s.x - s.r * 4, s.y - 0.3, s.r * 8, 0.6);
          ctx.fillRect(s.x - 0.3, s.y - s.r * 4, 0.6, s.r * 8);
        }
      }
      ctx.globalAlpha = 1;
    }

    // the cursor: a move across the blade tips swings them, standing in the grass parts it
    function ruffleBlade(bl, ruffle) {
      if (ptr.inside) {
        const dx = bl.x - ptr.x;
        const reach = 46;
        const depth = ptr.y - (gh - bl.h); // > 0: the cursor is below this blade's tip
        if (Math.abs(dx) < reach && depth > -22) {
          const k = (1 - Math.abs(dx) / reach) * Math.min(1, (depth + 22) / 30);
          if (ruffle) bl.rv += Math.max(-30, Math.min(30, ptr.vx)) * 0.0045 * k;
          bl.rv += Math.sign(dx || 1) * 0.012 * k;
        }
      }
      bl.rv += -bl.ro * 0.07;   // spring back
      bl.rv *= 0.88;            // and calm down
      bl.ro += bl.rv;
    }

    // wind + own sway + cursor + low bubbles pushing it aside
    function bendOf(bl, t, low) {
      let bend = bl.lean + wind(bl.x, t) * bl.flex + Math.sin(t * 2.6 + bl.phase) * 0.02 + bl.ro;
      for (const b of low) {
        const dx = bl.x - b.x;
        const reach = b.r * 1.15;
        if (Math.abs(dx) > reach) continue;
        const dy = (b.y + b.r) - (gh - bl.h); // how deep the bubble sinks into this blade
        if (dy < -14) continue;
        const k = Math.min(1, (dy + 14) / 34) * (1 - Math.abs(dx) / reach);
        bend += Math.sign(dx || 1) * 0.45 * k;
      }
      return Math.max(-1.1, Math.min(1.1, bend));
    }

    // a daisy on a thin stem: petals around an old-gold heart, seen a little from the side;
    // a closed one holds its petals up in a narrow cup
    function drawDaisy(ctx, d, bend, base, alpha) {
      const h = d.h * (1 - Math.min(0.35, Math.abs(bend) * 0.3));
      const tipX = d.x + bend * d.h;
      const tipY = base - h;
      ctx.globalAlpha = alpha;
      ctx.strokeStyle = 'rgba(60,105,110,.9)';
      ctx.lineWidth = 1.2;
      ctx.beginPath();
      ctx.moveTo(d.x, base);
      ctx.quadraticCurveTo(d.x + bend * d.h * 0.3, base - h * 0.55, tipX, tipY);
      ctx.stroke();

      ctx.save();
      ctx.translate(tipX, tipY);
      ctx.rotate(bend * 0.6);
      const s = d.size;
      ctx.shadowColor = 'rgba(200,220,255,.55)';
      ctx.shadowBlur = 6;
      ctx.fillStyle = 'rgba(226,232,244,.92)';
      if (d.closed) {
        for (let i = 0; i < 5; i++) {
          const a = -Math.PI / 2 + (i - 2) * 0.22;
          ctx.beginPath();
          ctx.ellipse(Math.cos(a) * s * 0.55, Math.sin(a) * s * 0.55, s * 0.6, s * 0.16, a, 0, Math.PI * 2);
          ctx.fill();
        }
        ctx.shadowBlur = 0;
        ctx.fillStyle = 'rgba(70,110,100,1)';
        ctx.beginPath();
        ctx.ellipse(0, 0, s * 0.32, s * 0.22, 0, 0, Math.PI * 2);
        ctx.fill();
      } else {
        ctx.beginPath();
        for (let i = 0; i < d.petals; i++) {
          const a = d.turn + (i / d.petals) * Math.PI * 2;
          const px = Math.cos(a) * s * 0.62;
          const py = Math.sin(a) * s * 0.62 * d.tilt;
          const pa = Math.atan2(Math.sin(a) * d.tilt, Math.cos(a));
          ctx.moveTo(px + s * 0.5, py);
          ctx.ellipse(px, py, s * 0.55, s * 0.15 * (0.6 + 0.4 * d.tilt), pa, 0, Math.PI * 2);
        }
        ctx.fill();
        ctx.shadowBlur = 0;
        ctx.fillStyle = 'rgb(201,162,74)';
        ctx.beginPath();
        ctx.ellipse(0, -s * 0.04, s * 0.28, s * 0.28 * d.tilt + 0.6, 0, 0, Math.PI * 2);
        ctx.fill();
      }
      ctx.restore();
      ctx.globalAlpha = 1;
    }

        function drawGrass(L, t, low, ruffle) {
      const ctx = L.ctx;
      const base = ch + 1;
      ctx.clearRect(0, 0, gw, ch);
      for (let s = 0; s < 2; s++) {
        ctx.beginPath();
        for (const bl of L.blades) {
          if (s === 0) ruffleBlade(bl, ruffle);
          if (bl.shade !== s) continue;
          const bend = bendOf(bl, t, low);
          const h = bl.h * (1 - Math.min(0.4, Math.abs(bend) * 0.32)); // a bent blade is lower
          const tipX = bl.x + bend * bl.h;
          const tipY = base - h;
          const midX = bl.x + bend * bl.h * 0.35;
          const midY = base - h * 0.55;
          ctx.moveTo(bl.x - bl.w / 2, base);
          ctx.quadraticCurveTo(midX - bl.w * 0.2, midY, tipX, tipY);
          ctx.quadraticCurveTo(midX + bl.w * 0.2, midY, bl.x + bl.w / 2, base);
          ctx.closePath();
        }
        ctx.fillStyle = L.fills[s];
        ctx.fill();
      }
      for (const d of L.daisies) {
        ruffleBlade(d, ruffle);
        drawDaisy(ctx, d, bendOf(d, t, low) * 0.8, base, L.dAlpha);
      }
    }

    function drawFlies(ctx, t, moving) {
      ctx.globalCompositeOperation = 'lighter';
      for (const f of flies) {
        if (moving) {
          f.dir += Math.sin(t * 0.9 + f.phase) * 0.03 + rand(-0.05, 0.05);
          f.x += Math.cos(f.dir) * f.speed;
          f.y += Math.sin(f.dir) * f.speed * 0.6;
          // keep to the band just over the grass, and inside the field
          const top = ch - g.height * 2.05;
          const bottom = ch - g.height * 0.55;
          if (f.y < top) { f.y = top; f.dir = Math.abs(f.dir) % Math.PI; }
          if (f.y > bottom) { f.y = bottom; f.dir = -Math.abs(f.dir) % Math.PI; }
          if (f.x < -10) f.x = gw + 10;
          if (f.x > gw + 10) f.x = -10;
        }
        // a slow glow, then dark for a while
        const glow = Math.max(0, Math.sin(t * f.blink + f.phase));
        const a = glow * glow;
        if (a < 0.02) continue;
        const r = 9 + 5 * a;
        const gr = ctx.createRadialGradient(f.x, f.y, 0, f.x, f.y, r);
        gr.addColorStop(0, `rgba(235,255,190,${0.95 * a})`);
        gr.addColorStop(0.18, `rgba(200,250,150,${0.55 * a})`);
        gr.addColorStop(1, 'rgba(160,230,120,0)');
        ctx.fillStyle = gr;
        ctx.fillRect(f.x - r, f.y - r, r * 2, r * 2);
      }
      ctx.globalCompositeOperation = 'source-over';
    }

    function newMoth() {
      return {
        x: rand(0, gw),
        y: rand(gh * 0.2, gh * 0.85),
        dir: rand(0, Math.PI * 2),
        speed: rand(0.6, 1.1),
        size: rand(4.5, 7),
        flap: rand(0, Math.PI * 2),
        flapRate: rand(0.5, 0.8),
        phase: rand(0, Math.PI * 2),
        target: null,        // a bubble it circles for a while
        orbit: rand(0, Math.PI * 2),
        until: 0,
      };
    }

    function moveMoth(m, t, dt) {
      // now and then pick a project bubble to circle round, or wander free
      if (t > m.until) {
        const lit = bubbles.filter((b) => b.project && !b.popping);
        m.target = lit.length && Math.random() < 0.55 ? lit[Math.floor(rand(0, lit.length))] : null;
        m.until = t + rand(6, 14);
        m.orbitDir = Math.random() < 0.5 ? -1 : 1;
      }
      let want;
      if (m.target && !m.target.popping) {
        m.orbit += 0.012 * m.orbitDir * dt;
        const rr = m.target.r * (1.1 + 0.15 * Math.sin(t * 0.7 + m.phase));
        const tx = m.target.x + Math.cos(m.orbit) * rr;
        const ty = m.target.y + Math.sin(m.orbit) * rr;
        want = Math.atan2(ty - m.y, tx - m.x);
      } else {
        want = m.dir + Math.sin(t * 0.8 + m.phase) * 0.6;
      }
      // turn towards it, with the jittery flight of a moth
      let dd = want - m.dir;
      dd = Math.atan2(Math.sin(dd), Math.cos(dd));
      m.dir += (dd * 0.06 + rand(-0.18, 0.18)) * dt;
      const sp = m.speed * (0.7 + 0.5 * Math.abs(Math.sin(m.flap)));
      m.x += Math.cos(m.dir) * sp * dt;
      m.y += Math.sin(m.dir) * sp * dt;
      m.flap += m.flapRate * dt;
      // stay inside the field, above the grass roots
      const pad = 12;
      if (m.x < pad) { m.x = pad; m.dir = Math.PI - m.dir; }
      if (m.x > gw - pad) { m.x = gw - pad; m.dir = Math.PI - m.dir; }
      if (m.y < gh * 0.1) { m.y = gh * 0.1; m.dir = -m.dir; }
      if (m.y > gh - g.height * 0.5) { m.y = gh - g.height * 0.5; m.dir = -m.dir; }
    }

    function drawMoths(t, moving, dt) {
      const ctx = air.ctx;
      ctx.clearRect(0, 0, gw, gh);
      for (const m of moths) {
        if (moving) moveMoth(m, t, dt);
        const s = m.size;
        const open = 0.18 + 0.82 * Math.abs(Math.sin(m.flap)); // wings seen from above as they beat
        ctx.save();
        ctx.translate(m.x, m.y);
        ctx.rotate(m.dir + Math.PI / 2);
        ctx.shadowColor = 'rgba(210,225,255,.7)';
        ctx.shadowBlur = 7;
        for (const side of [-1, 1]) {
          ctx.save();
          ctx.scale(side * open, 1);
          ctx.fillStyle = 'rgba(236,236,230,.88)';
          ctx.beginPath(); // forewing
          ctx.moveTo(0, -s * 0.25);
          ctx.quadraticCurveTo(s * 0.8, -s * 1.05, s * 1.15, -s * 0.35);
          ctx.quadraticCurveTo(s * 0.7, s * 0.15, 0, s * 0.1);
          ctx.fill();
          ctx.fillStyle = 'rgba(215,215,212,.8)';
          ctx.beginPath(); // hindwing
          ctx.moveTo(0, 0);
          ctx.quadraticCurveTo(s * 0.85, s * 0.05, s * 0.6, s * 0.65);
          ctx.quadraticCurveTo(s * 0.25, s * 0.85, 0, s * 0.5);
          ctx.fill();
          ctx.restore();
        }
        ctx.shadowBlur = 0;
        ctx.fillStyle = 'rgba(190,185,175,.95)';
        ctx.beginPath();
        ctx.ellipse(0, s * 0.1, s * 0.13, s * 0.55, 0, 0, Math.PI * 2);
        ctx.fill();
        ctx.restore();
      }
    }

        g.draw = (t, moving, dt) => {
      const ruffle = performance.now() - ptr.at < 80; // the cursor has just moved
      // only bubbles low enough to touch the grass can push it
      const low = bubbles.filter((b) => !b.popping && b.y + b.r > gh - g.height - 14);
      drawSky(t);
      drawGrass(layers[0], t, low, ruffle);
      drawGrass(layers[1], t, low, ruffle);
      drawFlies(layers[1].ctx, t, moving);
      drawMoths(t, moving, dt || 1);
    };
    return g;
  })();

  // ---------- Worlds inside the bubbles ----------
  // Each project bubble holds a small world of its own that drifts behind the label:
  // cards for the patience game, odds and ends for the random generator, bits of maps
  // for the map generator. Things are SVG; CSS drifts, sways and flips them.

  const Worlds = (() => {
    const GOLD = '#c2a15a';
    const PAPER = '#e6dfcc';
    const INK = '#1a1822';
    const R = (a, b) => +(a + Math.random() * (b - a)).toFixed(1);
    const pick = (arr) => arr[Math.floor(Math.random() * arr.length)];

    // an irregular blob (a continent / island) as a path around (cx, cy)
    function blob(cx, cy, r, bumps, rough) {
      const n = 14;
      const ph = Math.random() * 6.3;
      const ph2 = Math.random() * 6.3;
      const pts = [];
      for (let i = 0; i < n; i++) {
        const a = (i / n) * Math.PI * 2;
        const k = 1 + rough * (Math.sin(a * bumps + ph) * 0.6 + Math.sin(a * (bumps + 3) + ph2) * 0.4)
          + (Math.random() - 0.5) * rough * 0.5;
        pts.push([cx + Math.cos(a) * r * k, cy + Math.sin(a) * r * k * 0.82]);
      }
      // smooth closed curve through midpoints
      let d = '';
      for (let i = 0; i < n; i++) {
        const p = pts[i];
        const q = pts[(i + 1) % n];
        const m = [(p[0] + q[0]) / 2, (p[1] + q[1]) / 2];
        if (i === 0) {
          const z = pts[n - 1];
          d += `M${((z[0] + p[0]) / 2).toFixed(1)} ${((z[1] + p[1]) / 2).toFixed(1)}`;
        }
        d += `Q${p[0].toFixed(1)} ${p[1].toFixed(1)} ${m[0].toFixed(1)} ${m[1].toFixed(1)}`;
      }
      return d + 'Z';
    }

    const svg = (body, vb = '0 0 40 40') => `<svg viewBox="${vb}" aria-hidden="true">${body}</svg>`;

    // ----- cards: a face (suit or a letter of some language) and a black-and-gold back
    const CARD_FACES = [
      ['♠', INK], ['♥', '#a3333a'], ['♦', '#a3333a'], ['♣', INK],
      ['A', INK], ['ß', INK], ['Ñ', '#a3333a'], ['Я', INK], ['ω', '#a3333a'], ['Ö', INK],
    ];
    function card() {
      const [g, c] = pick(CARD_FACES);
      const front = svg(
        `<rect x="1" y="1" width="38" height="54" rx="4.5" fill="${PAPER}" stroke="#9c8f72" stroke-width="1"/>`
        + `<rect x="4" y="4" width="32" height="48" rx="2.5" fill="none" stroke="${c}" stroke-opacity=".25" stroke-width=".8"/>`
        + `<text x="7.5" y="13" font-size="8" font-weight="700" fill="${c}" text-anchor="middle">${g}</text>`
        + `<text x="32.5" y="49" font-size="8" font-weight="700" fill="${c}" text-anchor="middle" transform="rotate(180 32.5 46.3)">${g}</text>`
        + `<text x="20" y="34" font-size="19" font-weight="700" fill="${c}" text-anchor="middle">${g}</text>`,
        '0 0 40 56');
      const back = svg(
        `<defs><pattern id="cb" width="6" height="6" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">`
        + `<path d="M0 0H6M0 0V6" stroke="${GOLD}" stroke-opacity=".45" stroke-width=".7"/></pattern></defs>`
        + `<rect x="1" y="1" width="38" height="54" rx="4.5" fill="#0e0d14" stroke="${GOLD}" stroke-width="1.2"/>`
        + `<rect x="5" y="5" width="30" height="46" rx="2" fill="url(#cb)" stroke="${GOLD}" stroke-opacity=".7" stroke-width=".7"/>`
        + `<path d="M20 17l6 11-6 11-6-11z" fill="#0e0d14" stroke="${GOLD}" stroke-width="1"/>`,
        '0 0 40 56');
      return `<span class="w-card"><span class="w-card__face">${front}</span><span class="w-card__face w-card__face--back">${back}</span></span>`;
    }

    // ----- odds and ends
    const ODDS = {
      die: () => {
        const pip = (x, y) => `<circle cx="${x}" cy="${y}" r="2.3" fill="${INK}"/>`;
        return svg(`<rect x="7" y="7" width="26" height="26" rx="5" fill="${PAPER}" stroke="#8f8468"/>`
          + pip(13.5, 13.5) + pip(26.5, 13.5) + pip(20, 20) + pip(13.5, 26.5) + pip(26.5, 26.5));
      },
      key: () => svg(`<g fill="none" stroke="${GOLD}" stroke-width="2.6" stroke-linecap="round">`
        + `<circle cx="11" cy="20" r="6"/><path d="M17 20H35M29 20v5M33 20v4"/></g>`
        + `<circle cx="11" cy="20" r="2" fill="${GOLD}"/>`),
      feather: () => svg(`<path d="M31 5C17 9 9 21 8 35c6-4 18-10 23-30z" fill="#d9dde6" fill-opacity=".85"/>`
        + `<path d="M31 5C22 15 14 25 8 35" stroke="#8e94a3" stroke-width="1" fill="none"/>`
        + `<path d="M18 23l-5-1M21 19l-5-2M24 15l-4-2" stroke="#9aa0ae" stroke-width=".7"/>`),
      eye: () => svg(`<path d="M3 20Q20 5 37 20Q20 35 3 20z" fill="#e9e6dc"/>`
        + `<circle cx="20" cy="20" r="7.5" fill="#3d6b77"/><circle cx="20" cy="20" r="3.4" fill="#06070c"/>`
        + `<circle cx="17.5" cy="17.5" r="1.4" fill="#fff"/>`
        + `<path class="w-lid" d="M3 20Q20 5 37 20Q20 35 3 20z" fill="#2a2a36"/>`),
      cup: () => svg(`<path d="M8 15h20l-2.5 13a5 5 0 0 1-5 4h-5a5 5 0 0 1-5-4z" fill="${PAPER}" stroke="#8f8468"/>`
        + `<path d="M28 18c6 0 6 7 0 7" fill="none" stroke="#8f8468" stroke-width="2"/>`
        + `<path d="M12 21h12" stroke="${GOLD}" stroke-width="1.4"/>`
        + `<path d="M15 11c-2-3 2-4 0-7M21 11c-2-3 2-4 0-7" stroke="#cdd6e6" stroke-opacity=".6" fill="none"/>`),
      fish: () => svg(`<path d="M5 20Q17 8 29 20Q17 32 5 20z" fill="#b9c7d4"/>`
        + `<path d="M28 20l8-7v14z" fill="#9fb0c0"/><circle cx="11" cy="18.5" r="1.5" fill="${INK}"/>`
        + `<path d="M15 14q3 6 0 12M19 13q3 7 0 14" stroke="#8798a8" fill="none" stroke-width=".8"/>`),
      moon: () => svg(`<path d="M27 6A15 15 0 1 0 27 34A12 12 0 1 1 27 6z" fill="${GOLD}"/>`),
      button: () => svg(`<circle cx="20" cy="20" r="13" fill="#7a3b3b" stroke="#4a2424" stroke-width="1.5"/>`
        + `<circle cx="20" cy="20" r="9.5" fill="none" stroke="#9a5555"/>`
        + `<circle cx="16.5" cy="16.5" r="1.8" fill="${INK}"/><circle cx="23.5" cy="16.5" r="1.8" fill="${INK}"/>`
        + `<circle cx="16.5" cy="23.5" r="1.8" fill="${INK}"/><circle cx="23.5" cy="23.5" r="1.8" fill="${INK}"/>`),
      pawn: () => svg(`<circle cx="20" cy="10" r="5" fill="#ddd6c4"/><path d="M15 16h10l-2 3 4 13H13l4-13z" fill="#ddd6c4"/>`
        + `<rect x="10" y="31" width="20" height="4" rx="1.5" fill="#c9c0a9"/>`),
      bottle: () => svg(`<rect x="16" y="4" width="8" height="5" rx="1" fill="#8a6b45"/>`
        + `<path d="M17 9h6v6c5 2 7 6 7 10a10 10 0 0 1-20 0c0-4 2-8 7-10z" fill="#5fa3a6" fill-opacity=".35" stroke="#a8d8dc" stroke-opacity=".8"/>`
        + `<path d="M11.5 24h17a8.5 8.5 0 0 1-17 0z" fill="#8fe0c8" fill-opacity=".7"/>`),
      watch: () => svg(`<circle cx="20" cy="22" r="13" fill="${PAPER}" stroke="${GOLD}" stroke-width="2.4"/>`
        + `<rect x="17.5" y="4" width="5" height="5" rx="1.5" fill="${GOLD}"/>`
        + `<path d="M20 22V14M20 22l5 3" stroke="${INK}" stroke-width="1.6" stroke-linecap="round"/>`),
      bone: () => svg(`<path d="M10 14a4 4 0 1 1 5-4l11 11a4 4 0 1 1 4 5 4 4 0 1 1-5 4L14 19a4 4 0 1 1-4-5z" fill="#ddd5c0"/>`),
      star: () => svg(`<path d="M20 3l4 13 13 4-13 4-4 13-4-13-13-4 13-4z" fill="#e8d9a8"/>`),
    };

    // ----- pieces of maps
    const MAPS = {
      land: () => {
        const d = blob(20, 20, R(10, 13), Math.floor(R(2, 5)), 0.28);
        const lake = Math.random() < 0.5 ? `<ellipse cx="${R(16, 24)}" cy="${R(17, 23)}" rx="2" ry="1.3" fill="#2f6273"/>` : '';
        return svg(`<path d="${d}" fill="#c4b282" transform="translate(20 20) scale(1.08) translate(-20 -20)"/>`
          + `<path d="${d}" fill="#6e955c"/>`
          + `<path d="M${R(13, 18)} ${R(15, 19)}l3 -4 3 4 2-3 3 4" fill="none" stroke="#9b8f6a" stroke-width="1.2"/>`
          + lake);
      },
      volcano: () => svg(`<path d="${blob(20, 30, 14, 3, 0.18)}" fill="#3d4f3a"/>`
        + `<path d="M9 31L17 15h6l8 16z" fill="#5b4a3c"/><path d="M17 15h6l-1 3h-4z" fill="#ff8a3a"/>`
        + `<path d="M19.5 17l-2 6M21 17l1.5 5" stroke="#ff7a2a" stroke-width="1.1" stroke-linecap="round"/>`
        + `<g class="w-smoke"><circle cx="20" cy="10" r="3" fill="#a8aab8" fill-opacity=".55"/>`
        + `<circle cx="23" cy="6" r="2.4" fill="#a8aab8" fill-opacity=".4"/><circle cx="25" cy="2.5" r="1.8" fill="#a8aab8" fill-opacity=".25"/></g>`),
      scrap: () => {
        const d = blob(19, 21, 8, 3, 0.3);
        return svg(`<path d="M5 7l9-2 9 2 12-1-1 9 1 9-2 10-11-1-9 2-8-1 1-9-2-9z" fill="#d9caa0"/>`
          + `<path d="${d}" fill="none" stroke="#6e5a3a" stroke-width="1"/>`
          + `<path d="M8 30q6-8 12-8t11-10" fill="none" stroke="#a3333a" stroke-width="1" stroke-dasharray="2 1.6"/>`
          + `<path d="M28.5 9.5l4 4M32.5 9.5l-4 4" stroke="#a3333a" stroke-width="1.4"/>`);
      },
      compass: () => svg(`<circle cx="20" cy="20" r="14" fill="none" stroke="${GOLD}" stroke-opacity=".6"/>`
        + `<path d="M20 3l3 14 14 3-14 3-3 14-3-14-14-3 14-3z" fill="${GOLD}"/>`
        + `<path d="M20 3l3 14-3 3zM37 20l-14 3-3-3zM20 37l-3-14 3-3zM3 20l14-3 3 3z" fill="#7d6532"/>`),
      globe: () => svg(`<circle cx="20" cy="20" r="14" fill="#1f4c5e"/>`
        + `<path d="${blob(15, 17, 6, 3, 0.35)}" fill="#5f7d55"/><path d="${blob(26, 26, 4, 2, 0.35)}" fill="#7a8b55"/>`
        + `<ellipse cx="20" cy="20" rx="6" ry="14" fill="none" stroke="#a8c8d8" stroke-opacity=".3"/>`
        + `<path d="M6 20h28M8 13h24M8 27h24" stroke="#a8c8d8" stroke-opacity=".25"/>`
        + `<circle cx="20" cy="20" r="14" fill="none" stroke="#a8c8d8" stroke-opacity=".5"/>`),
      peaks: () => svg(`<path d="M4 30l8-14 5 7 6-12 7 11 6 8z" fill="#7d7a70"/>`
        + `<path d="M23 11l-3 5 3-1 3 2zM12 16l-2 4 2-1 2 1z" fill="#e8ecf2"/>`),
    };

    // ----- letters: sound signs and runes of scripts that do not exist
    const SOUNDS = ['ʃ', 'ŋ', 'θ', 'ə', 'ʒ', 'ɣ', 'ð', 'ɛ', 'χ', 'ʔ', 'ɲ', 'æ', 'ɮ', 'ʎ'];
    function sound() {
      return svg(`<text x="20" y="29" font-size="26" fill="#cfd9e8" text-anchor="middle">${pick(SOUNDS)}</text>`);
    }
    // a rune: a few broken strokes between points of a 3x4 grid, in old gold
    function rune() {
      const P = () => [8 + Math.floor(R(0, 2.99)) * 12, 4 + Math.floor(R(0, 3.99)) * 10.7];
      let d = '';
      const strokes = 2 + Math.floor(R(0, 2.99));
      for (let i = 0; i < strokes; i++) {
        const a = P(); const b = P(); const c = P();
        d += `M${a[0]} ${a[1].toFixed(1)}L${b[0]} ${b[1].toFixed(1)}`;
        if (Math.random() < 0.5) d += `L${c[0]} ${c[1].toFixed(1)}`;
      }
      return svg(`<path d="M20 2V38${d}" fill="none" stroke="${GOLD}" stroke-width="2.4" stroke-linecap="square" stroke-linejoin="miter"/>`);
    }

    // ----- for small bubbles: one tiny thing each
    const TRINKETS = [ODDS.moon, ODDS.star, ODDS.eye, ODDS.key, ODDS.feather, MAPS.land, ODDS.fish];

    // one drifting thing; sizes and drifts are in % of the bubble, so worlds scale with it
    function item(inner, o) {
      const s = o.s;
      const style = [
        `--x:${o.x}`, `--y:${o.y}`, `--s:${s}`,
        `--dx:${R(-o.drift, o.drift)}`, `--dy:${R(-o.drift, o.drift)}`,
        `--dur:${R(14, 26)}s`, `--del:${R(-26, 0)}s`,
        `--r0:${R(-40, 40)}deg`, `--sw:${R(8, 30)}deg`, `--rdur:${R(7, 15)}s`,
        `--o:${o.o}`, `--fl:${R(5, 11)}s`,
      ].join(';');
      return `<span class="w-item${o.cls ? ` ${o.cls}` : ''}" style="${style}">${inner}</span>`;
    }

    // places items on a loose ring + a few in the middle, so they don't all hide behind the label
    function scatter(n, maker, size, extra = () => ({})) {
      let out = '';
      const a0 = Math.random() * 6.3;
      for (let i = 0; i < n; i++) {
        const a = a0 + (i / n) * Math.PI * 2 + R(-0.3, 0.3);
        const far = Math.random() < 0.35; // far things are smaller, dimmer and a bit blurred
        const rr = R(17, 31);
        out += item(maker(i), {
          x: (50 + Math.cos(a) * rr).toFixed(1),
          y: (50 + Math.sin(a) * rr).toFixed(1),
          s: (far ? size * 0.65 : size) * R(0.85, 1.15),
          o: far ? 0.55 : 0.92,
          drift: 6,
          cls: far ? 'w-far' : '',
          ...extra(i),
        });
      }
      return out;
    }

    function build(kind) {
      let inner = '';
      if (kind === 'cards') {
        inner = scatter(7, () => card(), 19, () => ({ cls: 'w-flip' }));
      } else if (kind === 'odds') {
        const keys = Object.keys(ODDS).sort(() => Math.random() - 0.5).slice(0, 10);
        inner = scatter(keys.length, (i) => ODDS[keys[i]](), 19,
          (i) => (keys[i] === 'eye' ? { cls: 'w-eye' } : (Math.random() < 0.4 ? { cls: 'w-tumble' } : {})));
      } else if (kind === 'maps') {
        const list = ['land', 'volcano', 'land', 'scrap', 'compass', 'land', 'globe', 'peaks', 'volcano'];
        inner = scatter(list.length, (i) => MAPS[list[i]](), 24);
      } else if (kind === 'glyphs') {
        inner = scatter(10, (i) => (i % 2 ? rune() : sound()), 18, () => (Math.random() < 0.5 ? { cls: 'w-tumble' } : {}));
      } else {
        // a project without its own world: slow golden motes
        inner = scatter(9, () => svg('<circle cx="20" cy="20" r="5" fill="#e8d9a8"/>'), 6);
      }
      return `<span class="bubble__world" aria-hidden="true">${inner}</span>`;
    }

    function trinket() {
      const f = pick(TRINKETS);
      return `<span class="bubble__world bubble__world--small" aria-hidden="true">${
        item(f(), { x: 50, y: 52, s: 46, o: 0.75, drift: 5, cls: f === ODDS.eye ? 'w-eye' : '' })}</span>`;
    }

    return { build, trinket };
  })();

  // ---------- Simulation ----------

  function step(dt) {
    const t = performance.now() / 1000;

    for (const b of bubbles) {
      if (b.popping) continue;
      // Hovered bubbles almost stop so they are easy to click
      const k = b.hovered ? 0.08 : 1;
      // Gentle wobble so paths are not straight lines
      const wobX = Math.cos(t * 0.6 + b.phase) * 0.06;
      const wobY = Math.sin(t * 0.8 + b.phase) * 0.08;
      b.x += (b.vx + wobX) * k * dt;
      b.y += (b.vy + wobY) * k * dt;

      // Walls
      if (b.x < b.r) { b.x = b.r; b.vx = Math.abs(b.vx); }
      if (b.x > W - b.r) { b.x = W - b.r; b.vx = -Math.abs(b.vx); }
      if (b.y < b.r) { b.y = b.r; b.vy = Math.abs(b.vy); }
      if (b.y > floorY - b.r) { b.y = floorY - b.r; b.vy = -Math.abs(b.vy); }
    }

    // Soft collisions between bubbles
    for (let i = 0; i < bubbles.length; i++) {
      const a = bubbles[i];
      if (a.popping) continue;
      for (let j = i + 1; j < bubbles.length; j++) {
        const c = bubbles[j];
        if (c.popping) continue;
        const dx = c.x - a.x;
        const dy = c.y - a.y;
        const dist = Math.hypot(dx, dy) || 0.001;
        const overlap = a.r + c.r - dist;
        if (overlap <= 0) continue;

        const nx = dx / dist;
        const ny = dy / dist;
        // Heavier (bigger) bubbles move less
        const ma = a.r * a.r;
        const mc = c.r * c.r;
        const total = ma + mc;
        a.x -= nx * overlap * (mc / total);
        a.y -= ny * overlap * (mc / total);
        c.x += nx * overlap * (ma / total);
        c.y += ny * overlap * (ma / total);

        // Exchange velocity along the normal (elastic-ish)
        const rel = (c.vx - a.vx) * nx + (c.vy - a.vy) * ny;
        if (rel < 0) {
          const imp = (2 * rel) / total;
          a.vx += imp * mc * nx; a.vy += imp * mc * ny;
          c.vx -= imp * ma * nx; c.vy -= imp * ma * ny;
        }
      }
    }

    // Keep each bubble near its own cruising speed (no slow-down or runaway after collisions)
    for (const b of bubbles) {
      const v = Math.hypot(b.vx, b.vy) || 0.001;
      const target = b.speed;
      const f = 1 + (target / v - 1) * 0.02;
      b.vx *= f;
      b.vy *= f;
    }
  }

  function render() {
    for (const b of bubbles) {
      b.el.style.transform = `translate(${(b.x - b.r).toFixed(1)}px, ${(b.y - b.r).toFixed(1)}px)`;
    }
  }

  let last = performance.now();
  function frame(now) {
    // dt in "60fps frames", capped so a background tab doesn't teleport bubbles
    const dt = Math.min(3, (now - last) / 16.67);
    last = now;
    if (!reducedMotion.matches) step(dt);
    render();
    grass.draw(reducedMotion.matches ? 0 : now / 1000, !reducedMotion.matches, dt);
    requestAnimationFrame(frame);
  }

  // ---------- Start ----------

  measure();
  PROJECTS.forEach(createProjectBubble);
  for (let i = 0; i < DECOR_COUNT; i++) createDecorBubble();
  render();
  field.classList.add('is-ready');
  requestAnimationFrame(frame);

  window.addEventListener('resize', () => {
    measure();
    for (const b of bubbles) {
      if (b.project) {
        b.r = projectSize() / 2;
        applySize(b);
      }
      b.x = Math.min(Math.max(b.x, b.r), W - b.r);
      b.y = Math.min(Math.max(b.y, b.r), floorY - b.r);
    }
  });

  // Back/forward cache: un-pop the project bubble when coming back
  window.addEventListener('pageshow', (e) => {
    if (!e.persisted) return;
    for (const b of bubbles) {
      if (b.project && b.popping) {
        b.popping = false;
        b.el.classList.remove('is-popping');
      }
    }
  });

  function escapeHtml(s) {
    return String(s ?? '').replace(/[&<>"']/g, (ch) => ({
      '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#039;',
    }[ch]));
  }
})();
