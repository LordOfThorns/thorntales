/* map-sketch.js — the creative mode of the map generator (terrain.html).

   The reader paints on a small grid of the world (W x H, 2:1, wraps east-west like the map).
   Two layers:
     data    0 = free (the generator decides), 1 = sea, 2 = land, 3 = lake (land with a lake on it)
     heights -1..1 per cell: the reader's own relief, raised or lowered while the mouse is held
             (0 = leave it to the generator)
   Tools: the brush (optionally with a ragged edge) and the fill (a closed contour filled with
   land, sea, lake or erased). Height brushes always paint; the fill is for the first layer only.
   MapSketch.get() gives { w, h, data, heights, freedom, onlyMine } for TerrainMap.render
   (opts.sketch) or null when the mode is off or nothing is drawn. MapSketch.mapDrawn(canvas)
   shows the last drawn map under the sketch, to trace or correct it.
   The sketch lives in localStorage (SKEY) and can be saved to / opened from a JSON file.
*/
(function () {
  'use strict';

  const $ = (id) => document.getElementById(id);
  const box = $('sketchBox');
  if (!box) return;

  const W = 512, H = 256;
  const SKEY = 'map-sketch';
  const UNDO_MAX = 40;
  const HEIGHT_RATE = 0.9; // height brushes: change per second at the centre of the brush
  const HQ = 50;           // heights are kept in steps of 1/HQ in the saved sketch
  // colours of the codes on the sketch (free is transparent)
  const COLORS = [null, [38, 86, 160, 200], [178, 150, 92, 225], [126, 205, 238, 235]];

  const t = (k) => (window.I18n ? I18n.t(k) : k);
  const on = $('skOn'), body = $('skBody'), cv = $('skCanvas'), under = $('skUnder');
  const cursor = $('skCursor');
  const sizeIn = $('skSize'), freeIn = $('skFreedom'), freeOut = $('skFreedomOut');
  const onlyIn = $('skOnly'), showIn = $('skShowMap'), roughIn = $('skRough');

  let data = new Uint8Array(W * H);
  let heights = new Float32Array(W * H);
  let paint = 2;       // 0..3 = a code of the first layer; 'up' | 'down' | 'flat' = heights
  let tool = 'brush';  // 'brush' | 'fill'
  const undo = [];
  cv.width = W; cv.height = H;
  under.width = W; under.height = H;
  const ctx = cv.getContext('2d');
  const img = ctx.createImageData(W, H);
  const isHeight = () => typeof paint === 'string';

  // ----- drawing the sketch -----
  // The codes in their colours; heights make them lighter or darker, with a thin contour line
  // every 1/5 of the range. Heights on free places are shown as light or dark veils.
  function paintAll() {
    const d = img.data;
    for (let y = 0; y < H; y++) {
      for (let x = 0; x < W; x++) {
        const i = y * W + x, o = i * 4;
        const hv = heights[i];
        const c = COLORS[data[i]];
        let r = 0, g = 0, b = 0, a = 0;
        if (c) {
          const k = 1 + 0.55 * hv;
          r = c[0] * k; g = c[1] * k; b = c[2] * k; a = c[3];
        } else if (Math.abs(hv) > 0.01) {
          [r, g, b] = hv > 0 ? [235, 222, 190] : [8, 12, 26];
          a = Math.min(210, Math.abs(hv) * 240);
        }
        if (Math.abs(hv) > 0.04) {
          const q = Math.floor(hv * 5);
          const qr = Math.floor(heights[y * W + ((x + 1) % W)] * 5);
          const qd = y + 1 < H ? Math.floor(heights[i + W] * 5) : q;
          if (q !== qr || q !== qd) { r *= 0.5; g *= 0.5; b *= 0.5; a = Math.max(a, 170); }
        }
        d[o] = r; d[o + 1] = g; d[o + 2] = b; d[o + 3] = a;
      }
    }
    ctx.putImageData(img, 0, 0);
  }

  // smooth value noise on the sketch grid, seamless east-west (for the ragged brush edge)
  function hash(x, y) {
    let n = (x * 374761393 + y * 668265263) ^ 0x5bd1e995;
    n = Math.imul(n ^ (n >>> 13), 1274126177);
    return ((n ^ (n >>> 16)) >>> 0) / 4294967296;
  }
  function vnoise(x, y, cell) {
    const px = Math.round(W / cell);
    const gx = x / cell, gy = y / cell;
    const x0 = Math.floor(gx), y0 = Math.floor(gy);
    const fx = gx - x0, fy = gy - y0;
    const sx = fx * fx * (3 - 2 * fx), sy = fy * fy * (3 - 2 * fy);
    const a = ((x0 % px) + px) % px, b = (a + 1) % px;
    const v00 = hash(a, y0), v10 = hash(b, y0), v01 = hash(a, y0 + 1), v11 = hash(b, y0 + 1);
    return (v00 + (v10 - v00) * sx) * (1 - sy) + (v01 + (v11 - v01) * sx) * sy;
  }
  // the edge of the ragged brush: the same noise everywhere, so overlapping stamps agree
  const roughEdge = (x, y, r) => 0.62 + 0.5 * vnoise(x, y, Math.max(3, r * 0.7)) + 0.28 * vnoise(x, y, Math.max(2, r * 0.25));

  const wrapI = (x, y) => y * W + (((x % W) + W) % W);

  // a round stamp of the brush at sketch pixel (cx, cy); east-west wraps
  function stamp(cx, cy, r) {
    const rough = roughIn && roughIn.checked;
    const R = rough ? r * 1.25 : r;
    const y0 = Math.max(0, Math.floor(cy - R)), y1 = Math.min(H - 1, Math.ceil(cy + R));
    for (let y = y0; y <= y1; y++) {
      for (let x = Math.floor(cx - R); x <= Math.ceil(cx + R); x++) {
        const dx = x - cx, dy = y - cy;
        const lim = rough ? r * roughEdge(((x % W) + W) % W, y, r) : r;
        if (dx * dx + dy * dy > lim * lim) continue;
        data[wrapI(x, y)] = paint;
      }
    }
  }
  function line(a, b, r) {
    // the shortest way across the east-west seam
    let dx = b.x - a.x;
    if (dx > W / 2) dx -= W; else if (dx < -W / 2) dx += W;
    const dy = b.y - a.y;
    const steps = Math.max(1, Math.ceil(Math.hypot(dx, dy) / Math.max(1, r * 0.4)));
    for (let k = 1; k <= steps; k++) stamp(a.x + dx * k / steps, a.y + dy * k / steps, r);
  }

  // height brushes: while held, the ground under the brush rises or sinks (soft towards the edge)
  function heightStep(cx, cy, r, dt) {
    const amount = HEIGHT_RATE * dt;
    const y0 = Math.max(0, Math.floor(cy - r)), y1 = Math.min(H - 1, Math.ceil(cy + r));
    for (let y = y0; y <= y1; y++) {
      for (let x = Math.floor(cx - r); x <= Math.ceil(cx + r); x++) {
        const q = ((x - cx) ** 2 + (y - cy) ** 2) / (r * r);
        if (q > 1) continue;
        const f = (1 - q) * (1 - q);
        const i = wrapI(x, y);
        if (paint === 'flat') heights[i] *= Math.max(0, 1 - amount * 2.5 * f);
        else heights[i] = Math.max(-1, Math.min(1, heights[i] + (paint === 'up' ? 1 : -1) * amount * f));
      }
    }
  }

  // fill: the area of the same code around the clicked cell (4 neighbours, wraps east-west)
  function fill(sx, sy) {
    const x0 = ((Math.floor(sx) % W) + W) % W, y0 = Math.max(0, Math.min(H - 1, Math.floor(sy)));
    const from = data[y0 * W + x0];
    if (from === paint) return false;
    const queue = new Int32Array(W * H);
    let qh = 0, qt = 0;
    queue[qt++] = y0 * W + x0;
    data[y0 * W + x0] = paint;
    while (qh < qt) {
      const i = queue[qh++];
      const x = i % W, y = (i / W) | 0;
      const ns = [y * W + (x + 1) % W, y * W + (x + W - 1) % W, y > 0 ? i - W : -1, y < H - 1 ? i + W : -1];
      for (const j of ns) if (j >= 0 && data[j] === from) { data[j] = paint; queue[qt++] = j; }
    }
    return true;
  }

  // ----- pointer -----
  const radius = () => Number(sizeIn.value) || 8;
  const toSketch = (e) => {
    const r = cv.getBoundingClientRect();
    return { x: (e.clientX - r.left) / r.width * W, y: (e.clientY - r.top) / r.height * H };
  };
  function showCursor(e) {
    const r = cv.getBoundingClientRect();
    const d = radius() * 2 * r.width / W;
    cursor.hidden = false;
    cursor.classList.toggle('is-fill', tool === 'fill' && !isHeight());
    cursor.style.width = cursor.style.height = `${d}px`;
    cursor.style.left = `${e.clientX - r.left}px`;
    cursor.style.top = `${e.clientY - r.top}px`;
  }
  const pushUndo = () => {
    undo.push({ d: data.slice(), h: heights.slice() });
    if (undo.length > UNDO_MAX) undo.shift();
  };
  let last = null;     // the brush is down (sketch point)
  let held = null;     // a height brush is held: { p, t, timer } (a timer, not frames: it keeps time even when frames are rare)
  function holdLoop() {
    if (!held) return;
    const now = performance.now();
    const dt = Math.min(0.25, (now - held.t) / 1000);
    held.t = now;
    heightStep(held.p.x, held.p.y, radius(), dt);
    paintAll();
  }
  cv.addEventListener('pointerdown', (e) => {
    if (e.button > 0) return;
    e.preventDefault();
    const p = toSketch(e);
    pushUndo();
    if (isHeight()) {
      held = { p, t: performance.now(), timer: setInterval(holdLoop, 30) };
    } else if (tool === 'fill') {
      if (fill(p.x, p.y)) { paintAll(); save(); } else undo.pop();
      return;
    } else {
      last = p;
      stamp(p.x, p.y, radius());
      paintAll();
    }
    try { cv.setPointerCapture(e.pointerId); } catch (err) { /* no such pointer */ }
  });
  cv.addEventListener('pointermove', (e) => {
    if (e.pointerType !== 'touch') showCursor(e);
    if (held) { held.p = toSketch(e); return; }
    if (!last) return;
    const p = toSketch(e);
    line(last, p, radius());
    last = p;
    paintAll();
  });
  const end = () => {
    if (held) { holdLoop(); clearInterval(held.timer); held = null; save(); }
    if (last) { last = null; save(); }
  };
  cv.addEventListener('pointerup', end);
  cv.addEventListener('pointercancel', end);
  cv.addEventListener('pointerleave', () => { cursor.hidden = true; });

  // ----- tools -----
  const toolBtns = box.querySelectorAll('[data-tool]');
  const setTool = (v) => {
    tool = v;
    toolBtns.forEach((x) => x.classList.toggle('is-on', x.dataset.tool === v));
  };
  box.querySelector('.sketch-brushes').addEventListener('click', (e) => {
    const b = e.target.closest('[data-brush]');
    if (!b) return;
    const v = b.dataset.brush;
    paint = /^\d$/.test(v) ? Number(v) : v;
    box.querySelectorAll('[data-brush]').forEach((x) => x.classList.toggle('is-on', x === b));
    // the fill works on the first layer only
    toolBtns.forEach((x) => { if (x.dataset.tool === 'fill') x.disabled = isHeight(); });
    if (isHeight() && tool === 'fill') setTool('brush');
  });
  toolBtns.forEach((b) => b.addEventListener('click', () => setTool(b.dataset.tool)));
  $('skUndo').addEventListener('click', () => {
    if (!undo.length) return;
    const u = undo.pop();
    data = u.d;
    heights = u.h;
    paintAll();
    save();
  });
  $('skClear').addEventListener('click', () => {
    if (!data.some((v) => v) && !heights.some((v) => v)) return;
    pushUndo();
    data = new Uint8Array(W * H);
    heights = new Float32Array(W * H);
    paintAll();
    save();
  });
  // the land, seas and lakes of the map now shown become the sketch (heights stay as they are)
  $('skFromMap').addEventListener('click', () => {
    const TM = window.TerrainMap;
    const hs = TM && TM.lastHeights, n = TM && TM.lastSize;
    if (!hs || !n) { alert(t('sketch.noMap')); return; }
    const nh = hs.length / n, sea = TM.lastSeaLevel, lake = TM.lastLake;
    pushUndo();
    for (let y = 0; y < H; y++) {
      const my = Math.min(nh - 1, Math.floor((y + 0.5) / H * nh));
      for (let x = 0; x < W; x++) {
        const i = my * n + Math.min(n - 1, Math.floor((x + 0.5) / W * n));
        data[y * W + x] = lake && lake[i] ? 3 : hs[i] > sea ? 2 : 1;
      }
    }
    paintAll();
    save();
  });

  const showFreedom = () => { freeOut.textContent = `${freeIn.value}%`; };
  freeIn.addEventListener('input', () => { showFreedom(); save(); });
  onlyIn.addEventListener('change', save);
  if (roughIn) roughIn.addEventListener('change', save);
  showIn.addEventListener('change', () => { under.hidden = !showIn.checked; save(); });
  on.addEventListener('change', () => { body.hidden = !on.checked; save(); });

  // ----- keeping it: localStorage and a JSON file -----
  // run-length text: "<value>:<count in base 36>" joined by dots (codes, or heights x HQ)
  function pack(a, mul) {
    const out = [];
    for (let i = 0; i < a.length;) {
      const v = Math.round(a[i] * mul);
      let j = i + 1;
      while (j < a.length && Math.round(a[j] * mul) === v) j++;
      out.push(`${v}:${(j - i).toString(36)}`);
      i = j;
    }
    return out.join('.');
  }
  function unpack(s, Type, lo, hi, mul) {
    if (typeof s !== 'string') return null;
    const a = new Type(W * H);
    let p = 0;
    for (const part of s.split('.')) {
      const [vs, cs] = part.split(':');
      const v = Number(vs), cnt = parseInt(cs, 36);
      if (!Number.isInteger(v) || v < lo || v > hi || !(cnt > 0) || p + cnt > a.length) return null;
      a.fill(v / mul, p, p + cnt);
      p += cnt;
    }
    return p === a.length ? a : null;
  }
  // version 1 stored the codes as "<code><count>" without the colon
  function unpackV1(s) {
    if (typeof s !== 'string') return null;
    return unpack(s.split('.').map((x) => `${x[0]}:${x.slice(1)}`).join('.'), Uint8Array, 0, 3, 1);
  }
  const state = () => ({
    v: 2, w: W, h: H, rle: pack(data, 1), hts: pack(heights, HQ),
    freedom: Number(freeIn.value), onlyMine: onlyIn.checked, rough: !!(roughIn && roughIn.checked),
    on: on.checked, showMap: showIn.checked,
  });
  function save() {
    try { localStorage.setItem(SKEY, JSON.stringify(state())); } catch (err) { /* full or private */ }
  }
  function load(o, withSwitches) {
    if (!o || o.w !== W || o.h !== H || (o.v !== 1 && o.v !== 2)) return false;
    const a = o.v === 1 ? unpackV1(o.rle) : unpack(o.rle, Uint8Array, 0, 3, 1);
    if (!a) return false;
    const hs = o.v === 2 && o.hts ? unpack(o.hts, Float32Array, -HQ, HQ, HQ) : new Float32Array(W * H);
    if (!hs) return false;
    data = a;
    heights = hs;
    if (Number.isFinite(o.freedom)) freeIn.value = Math.max(0, Math.min(100, o.freedom));
    onlyIn.checked = !!o.onlyMine;
    if (roughIn) roughIn.checked = !!o.rough;
    if (withSwitches) {
      on.checked = !!o.on;
      showIn.checked = o.showMap !== false;
    }
    return true;
  }
  $('skSave').addEventListener('click', () => {
    const blob = new Blob([JSON.stringify(state())], { type: 'application/json' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = 'map-sketch.json';
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
  });
  const file = $('skFile');
  $('skLoad').addEventListener('click', () => file.click());
  file.addEventListener('change', async () => {
    const f = file.files && file.files[0];
    file.value = '';
    if (!f) return;
    let o = null;
    try { o = JSON.parse(await f.text()); } catch (err) { o = null; }
    const before = { d: data.slice(), h: heights.slice() };
    if (!load(o, false)) { alert(t('sketch.badFile')); return; }
    undo.push(before);
    showFreedom();
    paintAll();
    save();
  });

  // ----- the map under the sketch -----
  function mapDrawn(src) {
    if (!src || !src.width) return;
    const c = under.getContext('2d');
    c.clearRect(0, 0, W, H);
    c.drawImage(src, 0, 0, W, H);
  }

  // ----- start -----
  try { load(JSON.parse(localStorage.getItem(SKEY) || 'null'), true); } catch (err) { /* ignore */ }
  body.hidden = !on.checked;
  under.hidden = !showIn.checked;
  showFreedom();
  paintAll();

  window.MapSketch = {
    get() {
      const drawn = data.some((v) => v), raised = heights.some((v) => v);
      if (!on.checked || (!drawn && !raised)) return null;
      return {
        w: W, h: H, data: data.slice(), heights: raised ? heights.slice() : null,
        freedom: Number(freeIn.value) / 100, onlyMine: onlyIn.checked,
      };
    },
    mapDrawn,
  };
})();
