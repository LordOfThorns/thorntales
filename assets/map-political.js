/* map-political.js — political map over the generated world (terrain.html).

   The reader draws borders by hand on the main map; they are shown only over land, so a
   line may be drawn loosely across the sea, and the ends of a new line stick to a border
   nearby. Land cut off by borders and the sea is a country: the fill tool tints it, the
   label tool writes names (size and angle in map units, so they scale like the map).
   The layers of the generated picture (zones, relief shading, rivers) can be hidden for a
   clean political map, and the whole world is downloaded as a PNG.

   Everything is in map pixels of the current world (x may run past the seam: lines are
   drawn in three copies). Kept in localStorage `map-political`, saved to / opened from a
   JSON file. terrain-page.js asks: base() (a plain picture instead of the generated one,
   or null), hideDetail(), draw(ctx, view) over the map, active() / pointer() for the tools.
*/
(function () {
  'use strict';

  const $ = (id) => document.getElementById(id);
  const box = $('polBox');
  if (!box || !window.TerrainMap) return;
  const t = (k) => (window.I18n ? I18n.t(k) : k);

  const SKEY = 'map-political';
  const RES = 2;              // the land mask, countries and plain picture: px per map px
  const EXPORT = 3;           // the downloaded picture: px per map px
  const SNAP = 12;            // the ends of a line stick to a border this close (css px)
  const STEP = 3;             // a point of a drawn line every this many css px
  const ALPHA_ZONES = 0.42;   // country tint over the generated picture
  const ALPHA_PLAIN = 0.8;    // ... over the plain one
  const PALETTE = ['#c9a66b', '#b5654a', '#7d9a6a', '#6f8fb0', '#a07aa8',
    '#d0b85c', '#8c6d4f', '#5f9c96', '#c48f9a', '#9aa05a'];
  const C_SEA0 = [178, 204, 216], C_SEA1 = [160, 190, 206]; // plain sea: shallow, deep
  const C_PAPER = [238, 230, 208], C_COAST = [86, 90, 96], C_RIVER = [112, 154, 186];
  const INK = 'rgba(58, 38, 34, 0.95)', HALO = 'rgba(250, 242, 220, 0.6)';

  // ---------- state ----------
  let st = { v: 1, n: 0, borders: [], fills: [], labels: [] };
  let on = false, tool = 'border', colour = PALETTE[0], selected = -1;
  let layers = { zones: true, relief: true, rivers: true };
  const undo = [];
  let world = null;           // { n, nh, lk, sReg, regMask, dispMask, maskCv, plainCv, ... }
  let fillCv = null, regions = null;
  let stroke = null, moving = null, view = null;

  const snapshot = () => JSON.stringify({ borders: st.borders, fills: st.fills, labels: st.labels });
  function pushUndo() { undo.push(snapshot()); if (undo.length > 60) undo.shift(); }
  function save() {
    try { localStorage.setItem(SKEY, JSON.stringify({ ...st, on, layers })); } catch (e) { /* full */ }
  }
  const redraw = () => dispatchEvent(new Event('terrain-redraw'));

  // ---------- the world: land fields, mask, plain picture ----------
  // sReg > 0 on land (lakes included), < 0 in the sea: the height, blurred a little so the
  // coast is a smooth line; lk = -1 in lakes, +1 elsewhere (sharp). Both read bilinearly.
  function mapDrawn() {
    const TM = window.TerrainMap;
    const h = TM.lastHeights, n = TM.lastSize, nh = TM.lastHeight;
    if (!h || !n) return;
    const sea = TM.lastSeaLevel, open = TM.lastOpenSea, lake = TM.lastLake;
    const N = n * nh, lk = new Float32Array(N), sReg = new Float32Array(N), shade = new Float32Array(N);
    for (let i = 0; i < N; i++) {
      const d = h[i] - sea;
      lk[i] = lake && lake[i] ? -1 : 1; // lakes: their own sharp field (a blur would drown them)
      sReg[i] = open[i] ? Math.min(d, 0) : Math.max(d, 1e-4);
    }
    // relief shading for the plain picture: light from the north-west
    for (let y = 0; y < nh; y++) {
      const ya = Math.max(0, y - 1) * n, yb = Math.min(nh - 1, y + 1) * n;
      for (let x = 0; x < n; x++) {
        const gx = h[y * n + (x + 1) % n] - h[y * n + (x + n - 1) % n];
        const gy = h[yb + x] - h[ya + x];
        shade[y * n + x] = Math.max(0.62, Math.min(1.12, 1 - (gx + gy) * 9 * (n / 1280)));
      }
    }
    // a world of another size: everything drawn is scaled to it
    if (st.n && st.n !== n) rescale(n / st.n);
    st.n = n;
    // heights near the sea level are often flat, so their zero line follows the cells: a
    // light blur first makes the coast a smooth line
    blur3(sReg, n, nh); blur3(sReg, n, nh);
    blur3(lk, n, nh, true); // rounds the corners of lakes (1-2-1: one-cell lakes stay, read at 0.6)
    world = { n, nh, h, sea, lk, sReg, shade, seed: TM.lastSeed };
    world.dispMask = maskOf(sReg, RES, lk);
    world.regMask = world.dispMask; // lakes part countries like the sea
    world.maskCv = alphaCanvas(world.dispMask, n * RES, nh * RES);
    world.plainCv = null;
    rebuild();
  }

  // 3x3 blur in place (box, or 1-2-1 with centre), wrapping east-west
  function blur3(s, n, nh, centre) {
    const c = centre ? 2 : 1, k = c + 2;
    const t = new Float32Array(s.length);
    for (let y = 0; y < nh; y++) {
      for (let x = 0; x < n; x++) t[y * n + x] = (s[y * n + (x + n - 1) % n] + c * s[y * n + x] + s[y * n + (x + 1) % n]) / k;
    }
    for (let y = 0; y < nh; y++) {
      const a = Math.max(0, y - 1) * n, b = Math.min(nh - 1, y + 1) * n;
      for (let x = 0; x < n; x++) s[y * n + x] = (t[a + x] + c * t[y * n + x] + t[b + x]) / k;
    }
  }

  function rescale(k) {
    st.borders = st.borders.map((b) => b.map((v) => Math.round(v * k * 100) / 100));
    st.fills.forEach((f) => { f.x *= k; f.y *= k; });
    st.labels.forEach((l) => { l.x *= k; l.y *= k; l.s *= k; });
  }

  function sample(s, X, Y) {
    const { n, nh } = world;
    let fx = X - 0.5, fy = Math.max(0, Math.min(nh - 1.001, Y - 0.5));
    const x0 = Math.floor(fx), y0 = Math.floor(fy), tx = fx - x0, ty = fy - y0;
    const xa = ((x0 % n) + n) % n, xb = (xa + 1) % n, ya = y0 * n, yb = Math.min(nh - 1, y0 + 1) * n;
    return (s[ya + xa] * (1 - tx) + s[ya + xb] * tx) * (1 - ty) + (s[yb + xa] * (1 - tx) + s[yb + xb] * tx) * ty;
  }

  // 0..255 land share of every pixel at E px per map px (a soft edge one pixel wide)
  function maskOf(s, E, lk) {
    const W = world.n * E, H = world.nh * E, out = new Uint8ClampedArray(W * H);
    for (let y = 0; y < H; y++) {
      for (let x = 0; x < W; x++) {
        const X = (x + 0.5) / E, Y = (y + 0.5) / E;
        let a = 127.5 + sample(s, X, Y) / 0.001 * 127.5;
        if (lk && a > 0) a = Math.min(a, 127.5 + (sample(lk, X, Y) - 0.6) * 500);
        out[y * W + x] = a;
      }
    }
    return out;
  }

  function alphaCanvas(a, W, H) {
    const c = document.createElement('canvas');
    c.width = W; c.height = H;
    const g = c.getContext('2d'), img = g.createImageData(W, H);
    for (let i = 0; i < a.length; i++) img.data[i * 4 + 3] = a[i];
    g.putImageData(img, 0, 0);
    return c;
  }

  // the plain picture: pale sea darker with depth, paper land, optional relief shading and
  // rivers, a thin coastline
  function plainPicture(E) {
    const { n, nh, h, sea, sReg, lk, shade } = world;
    const W = n * E, H = nh * E, mask = E === RES ? world.dispMask : maskOf(sReg, E, lk);
    const c = document.createElement('canvas');
    c.width = W; c.height = H;
    const g = c.getContext('2d'), img = g.createImageData(W, H), d = img.data;
    for (let y = 0; y < H; y++) {
      const Y = (y + 0.5) / E;
      for (let x = 0; x < W; x++) {
        const i = y * W + x, X = (x + 0.5) / E, a = mask[i] / 255;
        let r, gg, b;
        if (a < 1) {
          const dep = Math.pow(Math.max(0, Math.min(1, (sea - sample(h, X, Y)) / sea)), 0.7);
          r = C_SEA0[0] + (C_SEA1[0] - C_SEA0[0]) * dep;
          gg = C_SEA0[1] + (C_SEA1[1] - C_SEA0[1]) * dep;
          b = C_SEA0[2] + (C_SEA1[2] - C_SEA0[2]) * dep;
        }
        if (a > 0) {
          const sh = layers.relief ? sample(shade, X, Y) : 1;
          const lr = C_PAPER[0] * sh, lg = C_PAPER[1] * sh, lb = C_PAPER[2] * sh;
          r = a < 1 ? r + (lr - r) * a : lr;
          gg = a < 1 ? gg + (lg - gg) * a : lg;
          b = a < 1 ? b + (lb - b) * a : lb;
          // coastline: land next to water
          if (a > 0.5 && ((x > 0 && mask[i - 1] < 128) || (x < W - 1 && mask[i + 1] < 128)
            || (y > 0 && mask[i - W] < 128) || (y < H - 1 && mask[i + W] < 128))) {
            r += (C_COAST[0] - r) * 0.75; gg += (C_COAST[1] - gg) * 0.75; b += (C_COAST[2] - b) * 0.75;
          }
        }
        d[i * 4] = r; d[i * 4 + 1] = gg; d[i * 4 + 2] = b; d[i * 4 + 3] = 255;
      }
    }
    g.putImageData(img, 0, 0);
    const paths = window.TerrainMap.lastRiverPaths;
    if (layers.rivers && paths) {
      g.setTransform(E, 0, 0, E, 0, 0);
      g.strokeStyle = `rgb(${C_RIVER.join(',')})`;
      g.lineCap = 'round'; g.lineJoin = 'round';
      for (const p of paths) {
        if (p.length < 2) continue;
        for (let k = 1; k < p.length; k++) {
          g.lineWidth = 0.25 + 0.75 * Math.max(0, p[k].f || 0);
          g.beginPath();
          g.moveTo(p[k - 1].x, p[k - 1].y);
          g.lineTo(p[k].x, p[k].y);
          g.stroke();
        }
      }
    }
    return c;
  }

  // ---------- countries: land cut by borders and the sea ----------
  function strokeBorders(g, width) {
    g.lineCap = 'round'; g.lineJoin = 'round'; g.lineWidth = width;
    for (const b of st.borders) {
      for (let k = -1; k <= 1; k++) {
        g.beginPath();
        g.moveTo(b[0] + k * world.n, b[1]);
        for (let j = 2; j < b.length; j += 2) g.lineTo(b[j] + k * world.n, b[j + 1]);
        g.stroke();
      }
    }
  }

  function rebuild() {
    if (!world) return;
    const { n, nh } = world, W = n * RES, H = nh * RES, N = W * H;
    const wc = document.createElement('canvas');
    wc.width = W; wc.height = H;
    const wg = wc.getContext('2d');
    wg.setTransform(RES, 0, 0, RES, 0, 0);
    wg.strokeStyle = '#000';
    strokeBorders(wg, 1.2);
    const wd = wg.getImageData(0, 0, W, H).data;
    const reg = world.regMask;
    const lab = new Int32Array(N).fill(-1), q = new Int32Array(N);
    const open = (i) => reg[i] >= 128 && wd[i * 4 + 3] < 60;
    let count = 0;
    for (let s = 0; s < N; s++) {
      if (lab[s] >= 0 || !open(s)) continue;
      let qh = 0, qt = 0;
      q[qt++] = s; lab[s] = count;
      while (qh < qt) {
        const i = q[qh++], x = i % W, y = (i - x) / W;
        const nb = [y * W + (x + 1) % W, y * W + (x + W - 1) % W, y > 0 ? i - W : -1, y < H - 1 ? i + W : -1];
        for (const j of nb) if (j >= 0 && lab[j] < 0 && open(j)) { lab[j] = count; q[qt++] = j; }
      }
      count++;
    }
    regions = { lab, W, H };
    // colours of the regions from the fills (a later fill of the same region wins)
    const rc = new Array(count).fill(null);
    for (const f of st.fills) {
      const id = regionAt(f.x, f.y);
      if (id >= 0) rc[id] = f.c;
    }
    const rgb = rc.map((c) => (c ? [parseInt(c.slice(1, 3), 16), parseInt(c.slice(3, 5), 16), parseInt(c.slice(5, 7), 16)] : null));
    // the pixels under the borders take a neighbour's colour, so no gap shows
    const id = lab.slice();
    for (let pass = 0; pass < 3; pass++) {
      const nxt = id.slice();
      for (let i = 0; i < N; i++) {
        if (id[i] >= 0 || reg[i] < 128) continue;
        const x = i % W;
        const c = id[(i - x) + (x + 1) % W] >= 0 ? id[(i - x) + (x + 1) % W]
          : id[(i - x) + (x + W - 1) % W] >= 0 ? id[(i - x) + (x + W - 1) % W]
            : i >= W && id[i - W] >= 0 ? id[i - W] : i + W < N && id[i + W] >= 0 ? id[i + W] : -1;
        if (c >= 0) nxt[i] = c;
      }
      id.set(nxt);
    }
    fillCv = fillCv || document.createElement('canvas');
    fillCv.width = W; fillCv.height = H;
    const fg = fillCv.getContext('2d'), img = fg.createImageData(W, H), d = img.data;
    const disp = world.dispMask;
    for (let i = 0; i < N; i++) {
      const c = id[i] >= 0 ? rgb[id[i]] : null;
      if (!c || !disp[i]) continue;
      d[i * 4] = c[0]; d[i * 4 + 1] = c[1]; d[i * 4 + 2] = c[2]; d[i * 4 + 3] = disp[i];
    }
    fg.putImageData(img, 0, 0);
    redraw();
  }

  // the region under a map point (looks a few pixels around when it falls on a border)
  function regionAt(x, y) {
    if (!regions) return -1;
    const { lab, W, H } = regions;
    const cx = Math.round(x * RES), cy = Math.round(y * RES);
    for (let r = 0; r <= 4; r++) {
      for (let dy = -r; dy <= r; dy++) {
        for (let dx = -r; dx <= r; dx++) {
          if (Math.max(Math.abs(dx), Math.abs(dy)) !== r) continue;
          const yy = cy + dy;
          if (yy < 0 || yy >= H) continue;
          const v = lab[yy * W + (((cx + dx) % W) + W) % W];
          if (v >= 0) return v;
        }
      }
    }
    return -1;
  }

  // ---------- drawing ----------
  const measure = document.createElement('canvas').getContext('2d');
  const fontOf = (s) => `600 ${s}px "Noto Sans", sans-serif`;
  function labelBox(L) {
    measure.font = fontOf(L.s);
    measure.letterSpacing = `${L.s * 0.08}px`;
    return { w: measure.measureText(L.t).width, h: L.s };
  }
  function drawLabel(g, L, dx, sel) {
    g.save();
    g.translate(L.x + dx, L.y);
    g.rotate((L.a || 0) * Math.PI / 180);
    g.font = fontOf(L.s);
    g.letterSpacing = `${L.s * 0.08}px`;
    g.textAlign = 'center';
    g.textBaseline = 'middle';
    g.lineJoin = 'round';
    g.lineWidth = L.s * 0.22;
    g.strokeStyle = HALO;
    g.strokeText(L.t, 0, 0);
    g.fillStyle = INK;
    g.fillText(L.t, 0, 0);
    if (sel) {
      const b = labelBox(L);
      g.setLineDash([L.s * 0.25, L.s * 0.2]);
      g.lineWidth = Math.max(0.3, L.s * 0.05);
      g.strokeStyle = 'rgba(240, 214, 140, 0.95)';
      g.strokeRect(-b.w / 2 - L.s * 0.3, -b.h * 0.7, b.w + L.s * 0.6, b.h * 1.4);
    }
    g.restore();
  }

  // fills and borders, cut to land by the mask, then the labels; g is in map units
  // (pxPerMap = device px per map px), copies = the x shifts to draw
  function paint(g, W, H, setT, pxPerMap, copies, maskCv, alpha) {
    g.clearRect(0, 0, W, H);
    setT(g);
    g.imageSmoothingEnabled = true;
    g.globalAlpha = alpha;
    for (const k of copies) if (fillCv) g.drawImage(fillCv, k, 0, world.n, world.nh);
    g.globalAlpha = 1;
    const lw = Math.min(3.2, 1.1 + 0.4 * Math.max(0, Math.log2(pxPerMap))) / pxPerMap;
    const lines = stroke ? st.borders.concat([stroke.pts]) : st.borders;
    g.lineCap = 'round'; g.lineJoin = 'round';
    for (const [style, width] of [[HALO, lw + 2.2 / pxPerMap], [INK, lw]]) {
      g.strokeStyle = style; g.lineWidth = width;
      for (const b of lines) {
        if (b.length < 4) continue;
        for (const k of copies) {
          for (const w of [-world.n, 0, world.n]) {
            g.beginPath();
            g.moveTo(b[0] + k + w, b[1]);
            for (let j = 2; j < b.length; j += 2) g.lineTo(b[j] + k + w, b[j + 1]);
            g.stroke();
          }
        }
      }
    }
    // cut to land: the mask copies drawn into a second canvas, kept where it is opaque
    const m = scratch(1, W, H), mg = m.getContext('2d');
    mg.setTransform(1, 0, 0, 1, 0, 0);
    mg.clearRect(0, 0, W, H);
    setT(mg);
    mg.imageSmoothingEnabled = true;
    for (const k of copies) mg.drawImage(maskCv, k, 0, world.n, world.nh);
    g.setTransform(1, 0, 0, 1, 0, 0);
    g.globalCompositeOperation = 'destination-in';
    g.drawImage(m, 0, 0);
    g.globalCompositeOperation = 'source-over';
    setT(g);
    st.labels.forEach((L, i) => { for (const k of copies) drawLabel(g, L, k, i === selected); });
  }

  const scratches = [];
  function scratch(i, W, H) {
    const c = scratches[i] || (scratches[i] = document.createElement('canvas'));
    if (c.width !== W || c.height !== H) { c.width = W; c.height = H; }
    return c;
  }

  // over the map in the window: ctx has the map transform; view = {ox, oy, scale, dpr, viewW}
  function draw(ctx, v) {
    view = v;
    if (!on || !world) return;
    const W = ctx.canvas.width, H = ctx.canvas.height, k = v.dpr * v.scale;
    const ov = scratch(0, W, H), g = ov.getContext('2d');
    const copies = [0, world.n, -world.n].filter((c) => c + world.n > v.ox && c < v.ox + v.viewW);
    const setT = (x) => x.setTransform(k, 0, 0, k, -v.ox * k, -v.oy * k);
    g.setTransform(1, 0, 0, 1, 0, 0);
    paint(g, W, H, setT, k, copies, world.maskCv, layers.zones ? ALPHA_ZONES : ALPHA_PLAIN);
    ctx.save();
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.drawImage(ov, 0, 0);
    ctx.restore();
  }

  function base() {
    if (!on || layers.zones || !world) return null;
    if (!world.plainCv) world.plainCv = plainPicture(RES);
    return world.plainCv;
  }

  // ---------- tools ----------
  const wrapDx = (dx) => { const n = world.n; return ((dx % n) + n * 1.5) % n - n / 2; };
  function nearestVertex(x, y, r) {
    let best = null, bd = r;
    for (const b of st.borders) {
      for (let j = 0; j < b.length; j += 2) {
        const dx = wrapDx(b[j] - x), d = Math.hypot(dx, b[j + 1] - y);
        if (d < bd) { bd = d; best = [x + dx, b[j + 1]]; }
      }
    }
    return best;
  }
  function borderNear(x, y, r) {
    let best = -1, bd = r;
    st.borders.forEach((b, i) => {
      for (let j = 0; j + 2 < b.length; j += 2) {
        const ax = x + wrapDx(b[j] - x), ay = b[j + 1], bx = ax + (b[j + 2] - b[j]), by = b[j + 3];
        const vx = bx - ax, vy = by - ay, L = vx * vx + vy * vy || 1;
        const tt = Math.max(0, Math.min(1, ((x - ax) * vx + (y - ay) * vy) / L));
        const d = Math.hypot(x - ax - vx * tt, y - ay - vy * tt);
        if (d < bd) { bd = d; best = i; }
      }
    });
    return best;
  }
  function labelAt(x, y) {
    for (let i = st.labels.length - 1; i >= 0; i--) {
      const L = st.labels[i], b = labelBox(L), a = -(L.a || 0) * Math.PI / 180;
      const dx = wrapDx(x - L.x), dy = y - L.y;
      const lx = dx * Math.cos(a) - dy * Math.sin(a), ly = dx * Math.sin(a) + dy * Math.cos(a);
      if (Math.abs(lx) < b.w / 2 + L.s * 0.3 && Math.abs(ly) < L.s * 0.75) return i;
    }
    return -1;
  }

  // a drawn line: drop points closer than the noise of the hand, then cut corners twice
  function smooth(p) {
    const keep = [p[0], p[1]];
    const eps = 0.9 / (view ? view.scale : 1);
    for (let j = 2; j < p.length - 2; j += 2) {
      if (Math.hypot(p[j] - keep[keep.length - 2], p[j + 1] - keep[keep.length - 1]) > eps) keep.push(p[j], p[j + 1]);
    }
    keep.push(p[p.length - 2], p[p.length - 1]);
    let a = keep;
    for (let it = 0; it < 2; it++) {
      const o = [a[0], a[1]];
      for (let j = 0; j + 2 < a.length; j += 2) {
        o.push(0.75 * a[j] + 0.25 * a[j + 2], 0.75 * a[j + 1] + 0.25 * a[j + 3],
          0.25 * a[j] + 0.75 * a[j + 2], 0.25 * a[j + 1] + 0.75 * a[j + 3]);
      }
      o.push(a[a.length - 2], a[a.length - 1]);
      a = o;
    }
    return a.map((v) => Math.round(v * 100) / 100);
  }

  function pointer(type, e, x, y) {
    if (!on || !world || tool === 'move') return false;
    const r = (px) => px / view.scale;
    if (type === 'down') {
      if (tool === 'border') {
        const s = nearestVertex(x, y, r(SNAP));
        stroke = { pts: s ? [s[0], s[1]] : [x, y] };
      } else if (tool === 'fill') {
        const id = regionAt(x, y);
        if (id >= 0) {
          pushUndo();
          st.fills = st.fills.filter((f) => regionAt(f.x, f.y) !== id);
          st.fills.push({ x: Math.round(x * 100) / 100, y: Math.round(y * 100) / 100, c: colour });
          rebuild(); save();
        }
      } else if (tool === 'label') {
        const i = labelAt(x, y);
        if (i >= 0) {
          pushUndo();
          select(i);
          moving = { i, dx: st.labels[i].x - x, dy: st.labels[i].y - y };
        } else {
          const text = textIn.value.trim();
          if (!text) { textIn.focus(); return true; }
          pushUndo();
          st.labels.push({ x, y, t: text, s: sizeOf(Number(sizeIn.value)), a: Number(angleIn.value) });
          select(st.labels.length - 1);
          save();
        }
        redraw();
      } else if (tool === 'erase') {
        const li = labelAt(x, y), bi = li < 0 ? borderNear(x, y, r(8)) : -1;
        if (li >= 0) { pushUndo(); st.labels.splice(li, 1); select(-1); save(); redraw(); }
        else if (bi >= 0) { pushUndo(); st.borders.splice(bi, 1); rebuild(); save(); }
        else {
          const id = regionAt(x, y), keep = st.fills.filter((f) => regionAt(f.x, f.y) !== id);
          if (id >= 0 && keep.length !== st.fills.length) { pushUndo(); st.fills = keep; rebuild(); save(); }
        }
      }
      return true;
    }
    if (type === 'move') {
      if (stroke) {
        const p = stroke.pts, lx = p[p.length - 2], ly = p[p.length - 1];
        // stay continuous across the seam
        const xx = lx + wrapDx(x - lx);
        if (Math.hypot(xx - lx, y - ly) >= r(STEP)) { p.push(xx, y); redraw(); }
      } else if (moving) {
        const L = st.labels[moving.i];
        L.x = x + moving.dx; L.y = y + moving.dy;
        redraw();
      }
      return true;
    }
    // up
    if (stroke) {
      const p = stroke.pts;
      stroke = null;
      if (p.length >= 4) {
        const s = nearestVertex(p[p.length - 2], p[p.length - 1], r(SNAP));
        if (s) { p[p.length - 2] = s[0]; p[p.length - 1] = s[1]; }
        // the first point in the world's range
        const shift = Math.floor(p[0] / world.n) * world.n;
        pushUndo();
        st.borders.push(smooth(p.map((v, j) => (j % 2 ? v : v - shift))));
        rebuild(); save();
      } else redraw();
    }
    if (moving) { moving = null; save(); }
    return true;
  }

  // ---------- the panel ----------
  const onIn = $('polOn'), body = $('polBody');
  const textIn = $('polText'), sizeIn = $('polSize'), angleIn = $('polAngle');
  const sizeOf = (v) => Math.round(2 * Math.pow(50, v / 100) * 100) / 100;      // slider -> map px
  const sliderOf = (s) => Math.max(0, Math.min(100, Math.round(Math.log(s / 2) / Math.log(50) * 100)));

  function select(i) {
    selected = i;
    const L = st.labels[i];
    $('polDelLabel').disabled = !L;
    if (L) { textIn.value = L.t; sizeIn.value = sliderOf(L.s); angleIn.value = L.a || 0; }
  }
  function setTool(name) {
    tool = name;
    box.querySelectorAll('[data-ptool]').forEach((b) => b.classList.toggle('is-on', b.dataset.ptool === name));
    $('polFillRow').hidden = name !== 'fill';
    $('polLabelRow').hidden = name !== 'label';
    if (name !== 'label') select(-1);
    syncCursor();
    redraw();
  }
  function syncCursor() {
    const c = $('map');
    if (c) c.classList.toggle('is-drawing', on && tool !== 'move');
  }
  function setOn(v) {
    on = v;
    body.hidden = !on;
    syncCursor();
    save();
    if (world) world.plainCv = null;
    redraw();
  }
  function syncLayers() {
    $('polRelief').disabled = layers.zones;
    $('polRivers').disabled = layers.zones;
    if (world) world.plainCv = null;
    save();
    redraw();
  }

  // palette
  const pal = $('polPalette');
  PALETTE.forEach((c) => {
    const b = document.createElement('button');
    b.type = 'button';
    b.className = 'pol-swatch';
    b.style.background = c;
    b.dataset.c = c;
    b.setAttribute('aria-label', c);
    pal.appendChild(b);
  });
  const custom = $('polColour');
  function setColour(c) {
    colour = c;
    pal.querySelectorAll('.pol-swatch').forEach((b) => b.classList.toggle('is-on', b.dataset.c === c));
    custom.value = c;
  }
  pal.addEventListener('click', (e) => { const b = e.target.closest('.pol-swatch'); if (b) setColour(b.dataset.c); });
  custom.addEventListener('input', () => setColour(custom.value));

  box.querySelectorAll('[data-ptool]').forEach((b) => b.addEventListener('click', () => setTool(b.dataset.ptool)));
  onIn.addEventListener('change', () => setOn(onIn.checked));
  // the selected label follows the text, size and angle fields
  let editing = false;
  const startEdit = () => { if (selected >= 0 && !editing) { pushUndo(); editing = true; } };
  const endEdit = () => { editing = false; save(); };
  for (const el of [textIn, sizeIn, angleIn]) {
    el.addEventListener('focus', startEdit);
    el.addEventListener('pointerdown', startEdit);
    el.addEventListener('change', endEdit);
    el.addEventListener('blur', endEdit);
    el.addEventListener('input', () => {
      const L = st.labels[selected];
      if (!L) return;
      if (el === textIn && textIn.value.trim()) L.t = textIn.value;
      if (el === sizeIn) L.s = sizeOf(Number(sizeIn.value));
      if (el === angleIn) L.a = Number(angleIn.value);
      redraw();
    });
  }
  $('polDelLabel').addEventListener('click', () => {
    if (selected < 0) return;
    pushUndo();
    st.labels.splice(selected, 1);
    select(-1);
    save(); redraw();
  });
  for (const [id, key] of [['polZones', 'zones'], ['polRelief', 'relief'], ['polRivers', 'rivers']]) {
    $(id).addEventListener('change', () => { layers[key] = $(id).checked; syncLayers(); });
  }
  function doUndo() {
    const s = undo.pop();
    if (!s) return;
    const o = JSON.parse(s);
    st.borders = o.borders; st.fills = o.fills; st.labels = o.labels;
    select(-1);
    rebuild(); save();
  }
  $('polUndo').addEventListener('click', doUndo);
  $('polClear').addEventListener('click', () => {
    if (!st.borders.length && !st.fills.length && !st.labels.length) return;
    pushUndo();
    st.borders = []; st.fills = []; st.labels = [];
    select(-1);
    rebuild(); save();
  });
  addEventListener('keydown', (e) => {
    if (!on || /^(INPUT|TEXTAREA|SELECT)$/.test(document.activeElement?.tagName || '')) return;
    if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'z') { e.preventDefault(); doUndo(); }
    else if ((e.key === 'Delete' || e.key === 'Backspace') && selected >= 0) { e.preventDefault(); $('polDelLabel').click(); }
    else if (e.key === 'Escape' && selected >= 0) { select(-1); redraw(); }
  });

  // files
  $('polSave').addEventListener('click', () => {
    const blob = new Blob([JSON.stringify(st)], { type: 'application/json' });
    download(URL.createObjectURL(blob), 'map-political.json');
  });
  const file = $('polFile');
  $('polLoad').addEventListener('click', () => file.click());
  file.addEventListener('change', async () => {
    const f = file.files && file.files[0];
    file.value = '';
    if (!f) return;
    let o = null;
    try { o = JSON.parse(await f.text()); } catch (err) { o = null; }
    if (!valid(o)) { alert(t('pol.badFile')); return; }
    pushUndo();
    st = { v: 1, n: o.n, borders: o.borders, fills: o.fills, labels: o.labels };
    if (world && st.n !== world.n) { rescale(world.n / st.n); st.n = world.n; }
    select(-1);
    rebuild(); save();
  });
  const valid = (o) => o && o.v === 1 && o.n > 0 && Array.isArray(o.borders) && Array.isArray(o.fills) && Array.isArray(o.labels);

  function download(href, name) {
    const a = document.createElement('a');
    a.href = href;
    a.download = name;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(href), 2000);
  }

  // the whole world as a PNG, EXPORT px per map px
  $('polPng').addEventListener('click', () => {
    if (!world) return;
    const E = EXPORT, W = world.n * E, H = world.nh * E;
    const c = document.createElement('canvas');
    c.width = W; c.height = H;
    const g = c.getContext('2d');
    g.imageSmoothingEnabled = true;
    g.imageSmoothingQuality = 'high';
    const src = layers.zones ? (window.TerrainMap.shown || null) : plainPicture(E);
    if (src) g.drawImage(src, 0, 0, W, H);
    const o = document.createElement('canvas');
    o.width = W; o.height = H;
    const sel = selected;
    selected = -1;
    const maskCv = alphaCanvas(maskOf(world.sReg, E, world.lk), W, H);
    paint(o.getContext('2d'), W, H, (x) => x.setTransform(E, 0, 0, E, 0, 0), E, [0, -world.n, world.n],
      maskCv, layers.zones ? ALPHA_ZONES : ALPHA_PLAIN);
    selected = sel;
    g.drawImage(o, 0, 0);
    c.toBlob((b) => { if (b) download(URL.createObjectURL(b), `map-${world.seed || 'world'}.png`); }, 'image/png');
  });

  // ---------- start ----------
  try {
    const o = JSON.parse(localStorage.getItem(SKEY) || 'null');
    if (valid(o)) {
      st = { v: 1, n: o.n, borders: o.borders, fills: o.fills, labels: o.labels };
      on = !!o.on;
      if (o.layers) layers = { zones: o.layers.zones !== false, relief: o.layers.relief !== false, rivers: o.layers.rivers !== false };
    }
  } catch (e) { /* ignore */ }
  onIn.checked = on;
  body.hidden = !on;
  $('polZones').checked = layers.zones;
  $('polRelief').checked = layers.relief;
  $('polRivers').checked = layers.rivers;
  syncLayers();
  setColour(PALETTE[0]);
  setTool('border');

  window.MapPolitical = {
    mapDrawn,
    draw,
    base,
    hideDetail: () => on && !layers.zones,
    active: () => on && tool !== 'move',
    pointer,
  };
})();
