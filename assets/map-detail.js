/* map-detail.js
   The detailed view of a zoomed-in map (terrain.html). The generated map stays the frame of
   the world; closer than about one and a half screen pixels per map pixel, the map is drawn
   again, finer, in square tiles on a fixed grid of world coordinates (one grid per zoom
   level: 2, 4, 8, 16 detail pixels per map pixel). Tiles are kept (the last TILE_KEEP), so
   a place seen once comes back at once when the map is dragged over it again.
   Tiles are drawn in parallel by Web Workers running this same file (it loads
   terrain-map.js there for the noise and the zone rules, gets the world's arrays once and
   then only tile requests); without workers they are drawn on the page, one by one.
   Everything in a tile is a function of world coordinates (with a margin around the tile
   for the blurs and the neighbours), so tiles meet without seams and every visit gives the
   same picture:
   - heights: the map heights through a smooth (bicubic) curve plus finer octaves of noise,
     as strong as the local slope (crests and gullies in the mountains, gentle plains),
     ridged in the mountains;
   - rivers: the smoothed river lines of the map, sharp, in valleys cut along them; closer in,
     the smaller streams of the same drainage (TerrainMap.riverPaths with a lower threshold)
     join them;
   - water: the coast from the fine heights, the map's lakes and also its small lakes (too
     small for the map), lakes of a few km in wet flat land (many more in cold, once
     glaciated country), salt flats, snow and ice of the season layer, with crisp noisy edges;
   - zones: the map zones with smooth ragged borders, mountains worked out again from the
     fine heights (rock, meadows, snow on the peaks, green valleys);
   - shading and colours as on the map (terrain-map.js, drawMap).
   The details are plausible invention, not physics: the big picture never changes.
*/
(function () {
  'use strict';

  const IN_WORKER = typeof WorkerGlobalScope !== 'undefined' && self instanceof WorkerGlobalScope;
  const clamp = (v, a, b) => (v < a ? a : v > b ? b : v);
  const lerp = (a, b, t) => a + (b - a) * t;

  const TILE = 256;            // detail px per tile side
  const TILE_KEEP = 110;       // tiles kept in memory (~0.5 MB each)
  const LEVELS = [2, 4, 8, 16]; // detail px per map px
  const DETAIL_TOP = 4;        // the coarsest added wavelength, map px
  const DETAIL_SLOPE = 0.55;   // share of the local slope carried on to finer scales
  const DETAIL_BASE = 0.0006;  // relief per map px of wavelength on flat ground
  const VALLEY = 0.9;          // rivers cut valleys this deep (share of the local detail)
  const RIVER_GROW = 0.5;      // river lines grow as zoom^this (real rivers are thin)
  const STREAMS = { 2: 0.35, 4: 0.15, 8: 0.07, 16: 0.04 }; // streams down to this share of the river threshold
  const POND_THR = 0.75;       // noise above this is a lake (lower where cold and wet)
  const POND_FLAT = 0.02;      // only where the local relief is under this
  const POND_RAIN = 0.42;      // ... and it is this wet
  const MOUNTAIN_IDS = new Set([6, 13, 14]); // snow, alpine meadows, rock: from fine heights
  const GULLY = 1.0;           // dry gullies cut this deep (share of the local detail)
  const DRY = { 8: 0.02, 16: 0.007 }; // dry gullies down to this share of the river threshold
  const DUNE_GAP = 0.8;        // dunes: map px between crests (sand seas in hot deserts)
  const DUNE_H = 0.02;         // ... their height
  const BEACH_ALT = 0.007;     // beaches: shores lower than this (share of the land range) and gentle
  const CLIFF_SLOPE = 0.02;    // cliffs: shores steeper than this
  const GLACIER_T = 0.23;      // glacier tongues: valleys this cold or colder (snow line is 0.12)
  const C_BEACH = [226, 211, 164], C_CLIFF = [118, 110, 102], C_ICE = [210, 225, 236], C_MARSH = [86, 112, 92];
  const MAX_WORKERS = 4;

  // a canvas for drawing the river lines: OffscreenCanvas where there is one (workers)
  const makeCanvas = (w, h) => (typeof OffscreenCanvas !== 'undefined'
    ? new OffscreenCanvas(w, h)
    : Object.assign(document.createElement('canvas'), { width: w, height: h }));

  // ---------- The world as the renderer needs it ----------
  // raw: the arrays of the map (copied to the workers once per world);
  // prepWorld adds the local slope and the softened masks
  function prepWorld(raw) {
    const { h, n, nh } = raw;
    const s = new Float32Array(n * nh);
    for (let y = 0; y < nh; y++) {
      const ym = Math.max(0, y - 1), yp = Math.min(nh - 1, y + 1);
      for (let x = 0; x < n; x++) {
        const xm = x ? x - 1 : n - 1, xp = x < n - 1 ? x + 1 : 0;
        const gx = (h[y * n + xp] - h[y * n + xm]) * 0.5;
        const gy = (h[yp * n + x] - h[ym * n + x]) * 0.5;
        s[y * n + x] = Math.hypot(gx, gy);
      }
    }
    // open sea, lakes, small lakes and salt flats softened: their edges are smooth lines,
    // not the steps of the map cells
    const soft = (m) => boxBlur(boxBlur(Float32Array.from(m), n, nh, 1, true), n, nh, 1, true);
    return Object.assign({}, raw, {
      slope: boxBlur(s, n, nh, 2, true),
      seaSoft: soft(raw.openSea), lakeSoft: soft(raw.lake), smallSoft: soft(raw.small), flatSoft: soft(raw.flat),
      wetSoft: soft(raw.wet),
      lines: {},
    });
  }

  // small streams follow the grid of the drainage (straight runs, right angles): resampled
  // every half pixel, smoothed (about a Gaussian of 2 px: repeated 1-2-1 averaging, the
  // ends stay, so the mouth stays on its river) and bent a little by noise across the course
  function softStream(p, seed, wfbm, n, nh) {
    const STEP = 0.5, PASSES = 32;
    let q = [p[0]];
    for (let k = 1; k < p.length; k++) {
      const a = p[k - 1], b = p[k];
      const len = Math.hypot(b.x - a.x, b.y - a.y), m = Math.max(1, Math.round(len / STEP));
      for (let j = 1; j <= m; j++) {
        const t = j / m;
        q.push({ x: a.x + (b.x - a.x) * t, y: a.y + (b.y - a.y) * t, f: b.f });
      }
    }
    const last = q.length - 1;
    if (last < 2) return q;
    let xs = Float64Array.from(q, (o) => o.x), ys = Float64Array.from(q, (o) => o.y);
    let x2 = new Float64Array(xs), y2 = new Float64Array(ys);
    for (let it = 0; it < PASSES; it++) {
      for (let k = 1; k < last; k++) {
        x2[k] = (xs[k - 1] + 2 * xs[k] + xs[k + 1]) * 0.25;
        y2[k] = (ys[k - 1] + 2 * ys[k] + ys[k + 1]) * 0.25;
      }
      [xs, x2] = [x2, xs]; [ys, y2] = [y2, ys];
    }
    const out = [];
    for (let k = 0; k <= last; k += 2) {
      let x = xs[k], y = ys[k];
      if (k > 0 && k < last) {
        const dx = xs[Math.min(last, k + 1)] - xs[k - 1], dy = ys[Math.min(last, k + 1)] - ys[k - 1];
        const len = Math.hypot(dx, dy) || 1;
        const taper = Math.min(1, k / 12, (last - k) / 12);
        const w = (wfbm(x / n, y / nh, Math.round(nh / 8), seed + 9400, 2) - 0.5) * 3 * taper;
        x -= dy / len * w; y += dx / len * w;
      }
      out.push({ x, y, f: q[k].f, t: Math.min(1, k / 14) }); // t: the stream grows from its source
    }
    if (out[out.length - 1] !== q[last]) out.push(q[last]);
    return out;
  }

  // separable box blur; wrap = the rows wrap east-west
  function boxBlur(src, w, hgt, r, wrap) {
    const tmp = new Float32Array(src.length), out = new Float32Array(src.length);
    const k = 1 / (2 * r + 1);
    for (let y = 0; y < hgt; y++) {
      const o = y * w;
      let s = 0;
      const at = (xx) => src[o + (wrap ? ((xx % w) + w) % w : clamp(xx, 0, w - 1))];
      for (let d = -r; d <= r; d++) s += at(d);
      for (let x = 0; x < w; x++) {
        tmp[o + x] = s * k;
        s += at(x + r + 1) - at(x - r);
      }
    }
    for (let x = 0; x < w; x++) {
      let s = 0;
      const at = (yy) => tmp[clamp(yy, 0, hgt - 1) * w + x];
      for (let d = -r; d <= r; d++) s += at(d);
      for (let y = 0; y < hgt; y++) {
        out[y * w + x] = s * k;
        s += at(y + r + 1) - at(y - r);
      }
    }
    return out;
  }

  // the zone of the nearest land cell, in rings up to 4 cells out (0 if none)
  function nearestLand(ids, n, nh, x, y) {
    for (let r = 1; r <= 4; r++) {
      let best = 0, bd = Infinity;
      for (let dy = -r; dy <= r; dy++) {
        const yy = y + dy;
        if (yy < 0 || yy >= nh) continue;
        for (let dx = -r; dx <= r; dx++) {
          if (Math.max(Math.abs(dx), Math.abs(dy)) !== r) continue;
          const id = ids[yy * n + (((x + dx) % n) + n) % n];
          const d = dx * dx + dy * dy;
          if (id && d < bd) { bd = d; best = id; }
        }
      }
      if (best) return best;
    }
    return 0;
  }

  // Catmull-Rom weights
  function cubicW(t, w) {
    const t2 = t * t, t3 = t2 * t;
    w[0] = (-t3 + 2 * t2 - t) * 0.5;
    w[1] = (3 * t3 - 5 * t2 + 2) * 0.5;
    w[2] = (-3 * t3 + 4 * t2 + t) * 0.5;
    w[3] = (t3 - t2) * 0.5;
  }

  // One area: top-left at map px (ox, oy), Z detail px per map px, W x H detail px.
  // Wd = prepWorld(...) plus the look (layer, tint, colors, zones) and the river lines of
  // level Z; lib = TerrainMap._lib. Returns { rgba, id, alt, cls }.
  function renderArea(Wd, lib, ox, oy, Z, W, H) {
    const { n, nh, sea, h, temp, rain, salty, far, ids, seed, ds, zones, colors, layer, tint } = Wd;
    const px = nh / 768;
    const landRange = 1 - sea;
    const { wfbm, biomeId, ATLAS, reliefWash, SH_L } = lib;

    // the margin covers the blurs (heights, valleys) and the neighbours
    const rS = Math.max(1, Math.round(Z * 0.6));
    const vBlur = Math.max(1, 1.2 * px * Z);
    const M = rS + 2;                         // around the tile, for the blurs and the neighbours
    const Mc = M + Math.ceil(vBlur * 2.5);    // the river canvas also covers the valley blur
    const Wc = W + 2 * Mc, Hc = H + 2 * Mc;
    const Wm = W + 2 * M, Hm = H + 2 * M, Nm = Wm * Hm;

    // ---- rivers: sharp lines, and soft valleys along them ----
    let riverMask, valleyMask, gullyMask;
    {
      const cv = makeCanvas(Wc, Hc);
      const g = cv.getContext('2d', { willReadFrequently: true });
      const lines = Wd.lines[Z] || [];
      const x0 = ox - Mc / Z - 4, x1 = ox + (W + Mc) / Z + 4, y0 = oy - Mc / Z - 4, y1 = oy + (H + Mc) / Z + 4;
      // which: 0 = water (rivers and streams), 1 = valleys of rivers and streams, 2 = dry gullies
      const draw = (widthOf, blur, which) => {
        g.clearRect(0, 0, Wc, Hc);
        g.strokeStyle = '#fff'; g.lineCap = 'round'; g.lineJoin = 'round';
        for (const l of lines) {
          if ((which === 2) !== !!l.dry) continue;
          if (l.y1 < y0 || l.y0 > y1) continue;
          const p = l.p;
          for (const shift of [-n, 0, n]) {
            if (l.x1 + shift < x0 || l.x0 + shift > x1) continue;
            for (let k = 1; k < p.length; k++) {
              const a = p[k - 1], b = p[k];
              const ax = a.x + shift, bx = b.x + shift;
              if (Math.max(ax, bx) < x0 || Math.min(ax, bx) > x1 || Math.max(a.y, b.y) < y0 || Math.min(a.y, b.y) > y1) continue;
              g.lineWidth = widthOf(b.f) * (b.t ?? 1);
              g.beginPath();
              g.moveTo((ax - ox) * Z + Mc, (a.y - oy) * Z + Mc);
              g.lineTo((bx - ox) * Z + Mc, (b.y - oy) * Z + Mc);
              g.stroke();
            }
          }
        }
        // the strokes, then for the valleys two box blurs (close to a Gaussian; the canvas
        // blur filter is slow on a canvas that is read back), then the tile with its margin
        const d = g.getImageData(0, 0, Wc, Hc).data;
        let a = new Float32Array(Wc * Hc);
        for (let i = 0; i < a.length; i++) a[i] = d[i * 4 + 3] / 255;
        if (blur) {
          const r = Math.max(1, Math.round(blur * 1.2));
          a = boxBlur(boxBlur(a, Wc, Hc, r, false), Wc, Hc, r, false);
        }
        const out = new Float32Array(Nm), o = Mc - M;
        for (let y = 0; y < Hm; y++) out.set(a.subarray((y + o) * Wc + o, (y + o) * Wc + o + Wm), y * Wm);
        return out;
      };
      const grow = Math.pow(Z, RIVER_GROW);
      // map rivers by their flow; small streams (f < 0) thinner, down to a hair
      riverMask = draw((f) => Math.max(0.8, (f >= 0 ? 0.9 + 2.1 * f : 0.9 * (0.3 + 0.7 * (1 + f))) * px * grow), 0, 0);
      valleyMask = draw((f) => (f >= 0 ? 1.2 + 3 * f : 0.8 * (1 + f) + 0.4) * px * Z, vBlur, 1);
      // gullies: narrow, sharper grooves along the dry lines of the drainage (the two closest zoom levels)
      gullyMask = lines.length && lines[lines.length - 1].dry // the dry ones come last
        ? draw((f) => (0.45 + 0.6 * (1 + f)) * (1 + 0.5 * f) * px * Z, Math.max(1, 0.18 * px * Z), 2) : null;
    }

    // ---- the map's jag of zone borders, smooth at this scale: on a coarser lattice ----
    const G = Math.max(1, Math.floor(Z / 3));
    const gw = Math.ceil(Wm / G) + 2, gh = Math.ceil(Hm / G) + 2;
    const jxG = new Float32Array(gw * gh), jyG = new Float32Array(gw * gh);
    {
      const jag = 3 * px, jagF = 1.6 * px; // as on the map (drawMap: BORDER_JAG)
      for (let gy = 0; gy < gh; gy++) {
        const cy = oy + (gy * G - M + 0.5) / Z - 0.5, vj = cy / (nh - 1);
        for (let gx = 0; gx < gw; gx++) {
          const cx = ox + (gx * G - M + 0.5) / Z - 0.5, uj = cx / n;
          jxG[gy * gw + gx] = (wfbm(uj, vj, 30, seed + 9110, 2, 0.5) - 0.5) * 2 * jag
            + (wfbm(uj, vj, 95, seed + 9111, 1, 0.5) - 0.5) * 2 * jagF;
          jyG[gy * gw + gx] = (wfbm(uj, vj, 30, seed + 9120, 2, 0.5) - 0.5) * 2 * jag
            + (wfbm(uj, vj, 95, seed + 9121, 1, 0.5) - 0.5) * 2 * jagF;
        }
      }
    }

    // ---- pass 1: heights and the map fields at every detail pixel ----
    const hF = new Float32Array(Nm), hB = new Float32Array(Nm);
    const tB = new Float32Array(Nm), rB = new Float32Array(Nm);
    const seaW = new Float32Array(Nm), lakeW = new Float32Array(Nm), saltyW = new Float32Array(Nm);
    const flatW = new Float32Array(Nm), farW = new Float32Array(Nm), ampW = new Float32Array(Nm);
    const smallW = new Float32Array(Nm);
    const wetW = new Float32Array(Nm);
    const cid = new Int16Array(Nm);
    const octs = Math.max(1, Math.ceil(Math.log2(DETAIL_TOP * Z / 1.5)));
    const s0 = Math.max(1, Math.round(nh / DETAIL_TOP));
    const meanD = 0.5 * (1 - Math.pow(0.5, octs));
    const sJag = Math.max(1, Math.round(nh / 1.6)); // fine raggedness of zone borders
    const sJagC = Math.max(1, Math.round(nh / 4));  // ... and coarser bends
    const sErg = Math.max(1, Math.round(nh / 10));   // sand seas and the turn of their dunes
    // one main direction of the dunes for the world (a turn of the coordinates far from the
    // origin by a varying angle would twist them into moire), bent a little by noise
    const duneAng = (seed % 628) / 100;
    const wx = new Float64Array(4), wy = new Float64Array(4);
    const col = new Int32Array(4), rowI = new Int32Array(4);
    const zc = new Int16Array(4), zw = new Float64Array(4);
    let i00 = 0, i10 = 0, i01 = 0, i11 = 0, w00 = 0, w10 = 0, w01 = 0, w11 = 0;
    const bil = (f) => f[i00] * w00 + f[i10] * w10 + f[i01] * w01 + f[i11] * w11;

    for (let y = 0; y < Hm; y++) {
      const Y = oy + (y - M + 0.5) / Z;
      const cy = Y - 0.5, yi = Math.floor(cy), fy = cy - yi;
      cubicW(fy, wy);
      for (let k = 0; k < 4; k++) rowI[k] = clamp(yi - 1 + k, 0, nh - 1) * n;
      const r0 = clamp(yi, 0, nh - 1) * n, r1 = clamp(yi + 1, 0, nh - 1) * n;
      const v = Y / nh, vj = cy / (nh - 1);
      const gy = y / G, gyi = Math.floor(gy), gfy = gy - gyi;
      for (let x = 0; x < Wm; x++) {
        const X = ox + (x - M + 0.5) / Z;
        const cx = X - 0.5, xi = Math.floor(cx), fx = cx - xi;
        cubicW(fx, wx);
        for (let k = 0; k < 4; k++) col[k] = (((xi - 1 + k) % n) + n) % n;
        let hb = 0;
        for (let a = 0; a < 4; a++) {
          const ro = rowI[a];
          hb += wy[a] * (wx[0] * h[ro + col[0]] + wx[1] * h[ro + col[1]] + wx[2] * h[ro + col[2]] + wx[3] * h[ro + col[3]]);
        }
        i00 = r0 + col[1]; i10 = r0 + col[2]; i01 = r1 + col[1]; i11 = r1 + col[2];
        w00 = (1 - fx) * (1 - fy); w10 = fx * (1 - fy); w01 = (1 - fx) * fy; w11 = fx * fy;
        const k = y * Wm + x;
        const slope = bil(Wd.slope);
        const altB = Math.max(0, (hb - sea) / landRange);

        // finer relief: noise as strong as the local slope, ridged in the mountains
        const u = X / n;
        let d = (wfbm(u, v, s0, seed + 9300, octs) - meanD) * 2;
        const wm = clamp((altB - 0.2) / 0.35, 0, 1);
        if (wm > 0) d = lerp(d, (0.32 - Math.abs(d)) * 1.5, wm);
        const amp = DETAIL_TOP * (DETAIL_SLOPE * slope + DETAIL_BASE);
        let hf = hb + d * amp;
        if (hb > sea) {
          hf -= valleyMask[k] * VALLEY * amp; // the river's valley
          if (gullyMask) hf -= gullyMask[k] * GULLY * amp * clamp(altB * 8, 0, 1); // a dry gully
        }
        hF[k] = hf; hB[k] = hb; ampW[k] = amp;
        tB[k] = bil(temp); rB[k] = bil(rain);
        seaW[k] = bil(Wd.seaSoft); lakeW[k] = bil(Wd.lakeSoft); saltyW[k] = bil(salty);
        flatW[k] = bil(Wd.flatSoft); farW[k] = bil(far); smallW[k] = bil(Wd.smallSoft);
        wetW[k] = bil(Wd.wetSoft);

        // the zone: the map's jag moves the sample point; there the share of each zone among
        // the 4 nearest cells, plus a fine noise per zone, picks the winner (smooth ragged
        // borders instead of pixel steps)
        if (seaW[k] < 0.999 || hf > sea) {
          const gx = x / G, gxi = Math.floor(gx), gfx = gx - gxi, g0 = gyi * gw + gxi;
          const jx = lerp(lerp(jxG[g0], jxG[g0 + 1], gfx), lerp(jxG[g0 + gw], jxG[g0 + gw + 1], gfx), gfy);
          const jy = lerp(lerp(jyG[g0], jyG[g0 + 1], gfx), lerp(jyG[g0 + gw], jyG[g0 + gw + 1], gfx), gfy);
          const qx = cx + jx, qy = cy + jy;
          const qxi = Math.floor(qx), qyi = Math.floor(qy), qfx = qx - qxi, qfy = qy - qyi;
          const xa = ((qxi % n) + n) % n, xb = (xa + 1) % n;
          const ya = clamp(qyi, 0, nh - 1) * n, yb = clamp(qyi + 1, 0, nh - 1) * n;
          zc[0] = ids[ya + xa]; zc[1] = ids[ya + xb]; zc[2] = ids[yb + xa]; zc[3] = ids[yb + xb];
          let id = 0;
          if (zc[0] === zc[1] && zc[0] === zc[2] && zc[0] === zc[3]) id = zc[0];
          else {
            zw[0] = (1 - qfx) * (1 - qfy); zw[1] = qfx * (1 - qfy); zw[2] = (1 - qfx) * qfy; zw[3] = qfx * qfy;
            const uj = cx / n;
            let best = -1;
            for (let a = 0; a < 4; a++) {
              const za = zc[a];
              if (!za) continue; // land never takes a colour from the sea
              let m = 0, seen = false;
              for (let b = 0; b < 4; b++) { if (zc[b] === za) { if (b < a) seen = true; m += zw[b]; } }
              if (seen) continue;
              m += (wfbm(uj, vj, sJag, seed + 9112 + za * 37, 2) - 0.5) * 0.9
                + (wfbm(uj, vj, sJagC, seed + 9113 + za * 37, 2) - 0.5) * 1.6; // bends of a few cells
              if (m > best) { best = m; id = za; }
            }
          }
          // land where the map has water (a lake or sea cell): the zone of the nearest land cell
          if (!id) id = nearestLand(ids, n, nh, Math.round(cx), Math.round(cy));
          cid[k] = id;
          // dunes in the sand seas of deserts (not on salt flats): crests across the wind,
          // a gentle slope up and a steep one down (a sawtooth), the direction wandering
          // slowly; only where a noise says "sand sea", the rest is stony desert
          if ((id === 1 || id === 2) && Z >= 4 && hf > sea && flatW[k] < 0.02) {
            const erg = clamp((wfbm(u, v, sErg, seed + 9710, 2) - 0.42) * 6, 0, 1) * (id === 1 ? 1 : 0.5);
            if (erg > 0) {
              const ang = duneAng;
              const s = (X * Math.cos(ang) + Y * Math.sin(ang)) / DUNE_GAP + wfbm(u, v, sJagC, seed + 9712, 2) * 3;
              const fr = s - Math.floor(s);
              const saw = fr < 0.75 ? fr / 0.75 : (1 - fr) / 0.25;
              hF[k] += saw * DUNE_H * erg * clamp((altB - 0.005) * 40, 0, 1);
            }
          }
        }
      }

    }

    // smooth heights for the broad shading and the slopes
    const hS = boxBlur(hF, Wm, Hm, rS, false);


    // ---- pass 2: what each pixel is (0 land, 1 sea, 2 lake, 3 salt lake) ----
    const cls = new Uint8Array(Nm);
    const sEdge = Math.max(1, Math.round(nh / 1.3));
    const sEdgeC = Math.max(1, Math.round(nh / 3.5));
    const sPond = Math.max(1, Math.round(nh / 1.5)); // lakes of about a map px
    const sSpeck = Math.max(1, Math.round(nh / 0.22)); // pools and tufts of marshes
    const edgeNoise = (k) => {
      const x = k % Wm, y = (k / Wm) | 0;
      const u = (ox + (x - M + 0.5) / Z) / n, v = (oy + (y - M + 0.5) / Z) / nh;
      // bays and points of a few map px, and a finer fray
      return (wfbm(u, v, sEdgeC, seed + 9131, 2) - 0.5) * 1.5 + (wfbm(u, v, sEdge, seed + 9130, 2) - 0.5) * 0.6;
    };
    const edge = (w, k) => w >= 0.98 || (w > 0.02 && w + edgeNoise(k) > 0.5);
    for (let k = 0; k < Nm; k++) {
      if (hF[k] <= sea && seaW[k] > 0.2) { cls[k] = 1; continue; }
      if (edge(lakeW[k], k)) { cls[k] = saltyW[k] > 0.5 ? 3 : 2; continue; }
      if (Z >= 4 && hF[k] > sea) {
        // small lakes of the map (too small to draw there), and lakes of a few km in wet flat
        // country: blobs of noise, many more where it is cold (old glacier beds, as in
        // Finland or Canada), none on slopes, salt flats or the river line
        if (edge(smallW[k], k)) { cls[k] = 2; continue; }
        if (rB[k] > POND_RAIN && flatW[k] < 0.02 && riverMask[k] < 0.3 && ampW[k] < POND_FLAT) {
          const cold = clamp((0.5 - tB[k]) / 0.2, 0, 1), wet = clamp((rB[k] - POND_RAIN) / 0.35, 0, 1);
          const thr = POND_THR - 0.07 * cold - 0.03 * wet + 0.08 * ampW[k] / POND_FLAT;
          const x = k % Wm, y = (k / Wm) | 0;
          const u = (ox + (x - M + 0.5) / Z) / n, v = (oy + (y - M + 0.5) / Z) / nh;
          if (wfbm(u, v, sPond, seed + 9500, 3) > thr) cls[k] = 2;
        }
      }
    }


    // ---- pass 3: colours ----
    const data = new Uint8ClampedArray(W * H * 4);
    const zB = 9 / px * Z, zF = 5 / px * Z;
    const shade = (f, k, z) => {
      const dzdx = (f[k + 1] - f[k - 1]) * 0.5 * z, dzdy = (f[k + Wm] - f[k - Wm]) * 0.5 * z;
      const inv = 1 / Math.sqrt(dzdx * dzdx + dzdy * dzdy + 1);
      return Math.max(0, (-dzdx * SH_L[0] - dzdy * SH_L[1] + SH_L[2]) * inv) / SH_L[2];
    };
    const bands = ATLAS.depthBands;
    const ld = layer || null; // the season layer RGBA of the whole map
    const idOut = new Uint8Array(W * H), altOut = new Uint8Array(W * H), clsOut = new Uint8Array(W * H);

    for (let y = 0; y < H; y++) {
      const Y = oy + (y + 0.5) / Z, v = Y / nh;
      for (let x = 0; x < W; x++) {
        const k = (y + M) * Wm + x + M;
        const X = ox + (x + 0.5) / Z, u = X / n;
        let r, g, b;
        const c = cls[k];
        const alt = clamp((hF[k] - sea) / landRange, 0, 1);
        if (c === 1) {
          // sea: depth bands from the smooth seabed, never shallow far from land
          let depth = Math.max(farW[k], clamp((sea - hS[k]) / sea, 0, 1));
          depth += (wfbm(u, v, sEdge, seed + 9140, 1) - 0.5) * 0.025;
          let bi = 0;
          while (bi < bands.length - 1 && depth > bands[bi].to) bi++;
          const from = bi > 0 ? bands[bi - 1].to : 0;
          const inBand = clamp((depth - from) / (bands[bi].to - from), 0, 1);
          const cc = bands[bi].c, cn = bands[Math.min(bi + 1, bands.length - 1)].c;
          const a = inBand * 0.18;
          r = lerp(cc[0], cn[0], a); g = lerp(cc[1], cn[1], a); b = lerp(cc[2], cn[2], a);
        } else if (c >= 2) {
          const cc = c === 3 ? ATLAS.saltLake : ATLAS.lake;
          r = cc[0]; g = cc[1]; b = cc[2];
        } else {
          // the zone; mountains from the fine heights
          // land where the map has sea (a new islet, a ragged cape): the zone from the climate
          let id = cid[k] || biomeId(Math.max(hF[k], sea + 1e-6), sea, tB[k], rB[k], ds, 0, false, 0.1);
          const gx = (hS[k + 1] - hS[k - 1]) * 0.5 * Z, gy = (hS[k + Wm] - hS[k - Wm]) * 0.5 * Z;
          const slope = Math.hypot(gx, gy) * px;
          const altB = Math.max(0, (hB[k] - sea) / landRange);
          const tF = tB[k] - 0.65 * (alt - altB);
          if (zones) {
            const fid = biomeId(Math.max(hF[k], sea + 1e-6), sea, tF, rB[k], ds, slope, false, 0.1);
            if (MOUNTAIN_IDS.has(fid) || MOUNTAIN_IDS.has(id)) id = fid;
          }
          // glacier tongues: in cold mountains the ice flows down the valleys and gullies
          // below the snow line
          let ice = 0;
          if (zones && MOUNTAIN_IDS.has(id) && id !== 6 && (tF < GLACIER_T || alt > 0.72)) {
            const groove = valleyMask[k] + (gullyMask ? gullyMask[k] : 0);
            ice = clamp((groove - 0.2) * 3, 0, 1);
          }
          // marshes: the wetlands of the zone map, and closest in also wet flat valley floors
          const marsh = zones && flatW[k] < 0.02 && tB[k] > 0.22 && (edge(wetW[k] * 1.4, k)
            || (Z >= 8 && rB[k] > 0.5 && ampW[k] < 0.012 && valleyMask[k] > 0.45));
          idOut[y * W + x] = ice ? 6 : marsh ? 15 : id;
          const cc = zones ? (colors[id] || ATLAS.lowland) : ATLAS.lowland;
          r = cc[0]; g = cc[1]; b = cc[2];
          if (marsh) {
            r = lerp(r, C_MARSH[0], 0.5); g = lerp(g, C_MARSH[1], 0.5); b = lerp(b, C_MARSH[2], 0.5);
          }
          if (ice) { r = lerp(r, C_ICE[0], ice); g = lerp(g, C_ICE[1], ice); b = lerp(b, C_ICE[2], ice); }
          const wash = reliefWash(alt) * (id === 6 || ice ? 0.25 : 1);
          r = lerp(r, ATLAS.ink[0], wash); g = lerp(g, ATLAS.ink[1], wash); b = lerp(b, ATLAS.ink[2], wash);
          const sh = 0.45 * shade(hS, k, zB) + 0.55 * shade(hF, k, zF);
          const s = clamp(1 + (sh - 1) * 0.9, 0.58, 1.2);
          r *= s; g *= s; b *= s;
          // marsh: tufts and small pools (closest in, where they are big enough to see)
          if (marsh && Z >= 8) {
            const sp = wfbm(u, v, sSpeck, seed + 9700, 2);
            if (sp > 0.64) { r = ATLAS.lake[0]; g = ATLAS.lake[1]; b = ATLAS.lake[2]; }
            else if (sp < 0.38) { r *= 0.84; g *= 0.86; b *= 0.84; }
          }
          // the shore: sandy beaches on low gentle coasts (not in the polar cold), bare
          // rock on steep ones
          if (seaW[k] > 0.05) {
            if (slope < CLIFF_SLOPE * 0.6 && tB[k] > 0.28 && riverMask[k] < 0.3
              && alt + edgeNoise(k) * BEACH_ALT * 0.8 < BEACH_ALT) {
              r = lerp(r, C_BEACH[0], 0.7); g = lerp(g, C_BEACH[1], 0.7); b = lerp(b, C_BEACH[2], 0.7);
            } else if (slope > CLIFF_SLOPE) {
              const a = clamp((slope - CLIFF_SLOPE) / 0.03, 0, 1) * 0.6 * clamp(seaW[k] * 4, 0, 1);
              r = lerp(r, C_CLIFF[0], a); g = lerp(g, C_CLIFF[1], a); b = lerp(b, C_CLIFF[2], a);
            }
          }
          // salt flats
          if (edge(flatW[k], k)) {
            const a = 0.55 + 0.4 * wfbm(u, v, 90, seed + 7717, 2);
            r = lerp(r, ATLAS.saltFlat[0], a); g = lerp(g, ATLAS.saltFlat[1], a); b = lerp(b, ATLAS.saltFlat[2], a);
          }
          // rivers
          const rv = riverMask[k] * 0.95;
          if (rv > 0) { r = lerp(r, ATLAS.river[0], rv); g = lerp(g, ATLAS.river[1], rv); b = lerp(b, ATLAS.river[2], rv); }
          // coastline: a thin dark line on the land side
          const n1 = cls[k - 1], n2 = cls[k + 1], n3 = cls[k - Wm], n4 = cls[k + Wm];
          const coast = n1 === 1 || n2 === 1 || n3 === 1 || n4 === 1 ? 0.8 : n1 || n2 || n3 || n4 ? 0.55 : 0;
          if (coast) { r = lerp(r, ATLAS.coast[0], coast); g = lerp(g, ATLAS.coast[1], coast); b = lerp(b, ATLAS.coast[2], coast); }
        }
        altOut[y * W + x] = Math.round(alt * 255);
        clsOut[y * W + x] = c;

        // snow and ice of the season layer, with a crisp ragged edge
        if (ld) {
          const cx = X - 0.5, cy = Y - 0.5, xi = Math.floor(cx), yi = Math.floor(cy);
          const fx = cx - xi, fy = cy - yi;
          const xa = ((xi % n) + n) % n, xb = (xa + 1) % n;
          const ya = clamp(yi, 0, nh - 1), yb = clamp(yi + 1, 0, nh - 1);
          const q0 = (ya * n + xa) * 4, q1 = (ya * n + xb) * 4, q2 = (yb * n + xa) * 4, q3 = (yb * n + xb) * 4;
          const a0 = ld[q0 + 3], a1 = ld[q1 + 3], a2 = ld[q2 + 3], a3 = ld[q3 + 3];
          if (a0 | a1 | a2 | a3) {
            const e0 = (1 - fx) * (1 - fy) * a0 / 255, e1 = fx * (1 - fy) * a1 / 255;
            const e2 = (1 - fx) * fy * a2 / 255, e3 = fx * fy * a3 / 255;
            const A = e0 + e1 + e2 + e3, aMax = Math.max(a0, a1, a2, a3) / 255;
            if (A > 0.001) {
              const cr = (ld[q0] * e0 + ld[q1] * e1 + ld[q2] * e2 + ld[q3] * e3) / A;
              const cg = (ld[q0 + 1] * e0 + ld[q1 + 1] * e1 + ld[q2 + 1] * e2 + ld[q3 + 1] * e3) / A;
              const cb = (ld[q0 + 2] * e0 + ld[q1 + 2] * e1 + ld[q2 + 2] * e2 + ld[q3 + 2] * e3) / A;
              const e = aMax >= 0.99 && A >= 0.99 ? 1 : clamp((A / aMax + edgeNoise(k) * 0.35 - 0.5) * 8 + 0.5, 0, 1);
              const a = e * aMax;
              if (a > 0) { r = lerp(r, cr, a); g = lerp(g, cg, a); b = lerp(b, cb, a); }
            }
          }
        }
        if (tint) {
          const t = tint.k;
          r *= 1 - t + t * tint.color[0] / 255; g *= 1 - t + t * tint.color[1] / 255; b *= 1 - t + t * tint.color[2] / 255;
        }
        const o = (y * W + x) * 4;
        data[o] = clamp(r, 0, 255); data[o + 1] = clamp(g, 0, 255); data[o + 2] = clamp(b, 0, 255); data[o + 3] = 255;
      }

    }
    return { rgba: data, id: idOut, alt: altOut, cls: clsOut };
  }

  // ---------- In a worker: the world once, then tiles ----------
  if (IN_WORKER) {
    self.window = self; // terrain-map.js puts TerrainMap on window
    let lib = null, Wd = null, look = null;
    self.onmessage = (e) => {
      const m = e.data;
      try {
        if (m.type === 'init') { importScripts(m.lib); lib = self.TerrainMap._lib; return; }
        if (m.type === 'world') { self.TerrainMap._setAspect(m.raw.n / m.raw.nh); Wd = prepWorld(m.raw); return; }
        if (m.type === 'look') { look = m.look; return; }
        if (m.type === 'lines') { if (Wd) Wd.lines[m.Z] = m.lines; return; }
        if (m.type === 'tile') {
          const r = renderArea(Object.assign(Wd, look), lib, m.ox, m.oy, m.Z, TILE + 1, TILE + 1);
          self.postMessage({ type: 'tile', job: m.job, ...r }, [r.rgba.buffer, r.id.buffer, r.alt.buffer, r.cls.buffer]);
        }
      } catch (err) {
        self.postMessage({ type: 'error', job: m.job, message: String(err && err.stack || err) });
      }
    };
    return;
  }

  // ---------- On the page: the world, the workers, the kept tiles ----------
  const SELF_URL = document.currentScript && document.currentScript.src;
  const state = {
    cache: new Map(), queue: [], inflight: new Map(), onTile: null,
    gen: 0,          // a new world or look: tiles of older generations are dropped
    worldOf: null,   // the TerrainMap.lastHeights the world was built from
    raw: null, local: null, look: null, sentLines: new Set(),
    pool: null,      // [{ w, busy }] or [] when workers do not work here
  };

  // the map's arrays the renderer reads
  function rawWorld(TM) {
    const n = TM.lastSize, nh = TM.lastHeight;
    return {
      n, nh, sea: TM.lastSeaLevel, seed: TM.lastSeed, ds: TM.lastDesertStrength ?? 0.35,
      h: TM.lastHeights, temp: TM.lastTemp, rain: TM.lastRain, ids: TM.lastDrawIds,
      openSea: TM.lastOpenSea, lake: TM.lastLake, salty: TM.lastSalty, flat: TM.lastSaltFlat,
      small: TM.lastSmallLake || new Uint8Array(n * nh), far: TM.lastFarDepth,
      wet: Uint8Array.from(TM.lastBiomeIds, (id) => (id === 15 ? 1 : 0)), // wetlands of the zone map
    };
  }

  function makePool() {
    state.pool = [];
    if (!SELF_URL || typeof Worker === 'undefined' || typeof OffscreenCanvas === 'undefined') return;
    const libEl = [...document.scripts].find((s) => /terrain-map\.js/.test(s.src));
    if (!libEl) return;
    const k = Math.max(1, Math.min(MAX_WORKERS, (navigator.hardwareConcurrency || 2) - 1));
    try {
      for (let i = 0; i < k; i++) {
        const w = new Worker(SELF_URL);
        const slot = { w, busy: null };
        w.onmessage = (e) => done(slot, e.data);
        w.onerror = (e) => { console.error('detail worker failed', e.message); dropPool(); };
        w.postMessage({ type: 'init', lib: libEl.src });
        state.pool.push(slot);
      }
    } catch (err) {
      console.error('no detail workers', err);
      dropPool();
    }
  }
  // workers do not work here: draw on the page from now on
  function dropPool() {
    for (const s of state.pool || []) s.w.terminate();
    state.pool = [];
    state.inflight.clear();
    state.sentLines.clear();
    pump();
  }

  // a new world or another season layer / starlight / zone colours: the kept tiles are of no use
  function reset(layer, tint) {
    const TM = window.TerrainMap;
    if (!TM || !TM.lastHeights || !TM.lastDrawIds || !TM._lib) return;
    if (!state.pool) makePool();
    state.gen++;
    state.cache.clear();
    state.queue = [];
    state.inflight.clear();
    for (const s of state.pool) s.busy = null;
    if (state.worldOf !== TM.lastHeights || state.pathsOf !== TM.lastRiverPaths) {
      state.worldOf = TM.lastHeights;
      state.pathsOf = TM.lastRiverPaths;
      state.raw = rawWorld(TM);
      state.local = null;
      state.lines = {};
      state.sentLines.clear();
      for (const s of state.pool) s.w.postMessage({ type: 'world', raw: state.raw });
    }
    state.look = {
      layer: layer ? layer.data : null, tint: tint || null,
      colors: TM._lib.zoneColors(), zones: TM.lastMode !== 'height',
    };
    for (const s of state.pool) s.w.postMessage({ type: 'look', look: state.look });
  }

  // river lines for a level: the map's rivers plus the smaller streams, with bounding boxes
  function riverLines(Z) {
    if (state.lines[Z]) return state.lines[Z];
    const TM = window.TerrainMap, raw = state.raw;
    const withBox = (p, small) => {
      let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
      for (const q of p) { x0 = Math.min(x0, q.x); x1 = Math.max(x1, q.x); y0 = Math.min(y0, q.y); y1 = Math.max(y1, q.y); }
      return { p, x0, x1, y0, y1, small };
    };
    const main = (TM.lastRiverPaths || []).map((p) => withBox(p, false));
    let small = [];
    try {
      small = (TM.riverPaths ? TM.riverPaths(STREAMS[Z] || 0.35) : [])
        .map((p) => withBox(softStream(p, raw.seed, TM._lib.wfbm, raw.n, raw.nh), true));
    } catch (e) { console.error(e); small = []; }
    // dry gullies: the same drainage further up, ending where the streams begin
    let dry = [];
    if (DRY[Z]) {
      try {
        dry = TM.riverPaths(DRY[Z], STREAMS[Z])
          .map((p) => Object.assign(withBox(softStream(p, raw.seed + 1, TM._lib.wfbm, raw.n, raw.nh), true), { dry: true }));
      } catch (e) { console.error(e); dry = []; }
    }
    state.lines[Z] = main.concat(small, dry);
    return state.lines[Z];
  }

  // the level for a zoom (detail px per map px wanted), or 0 = no details
  function level(z) {
    if (z < 1.6) return 0;
    let best = LEVELS[0];
    for (const Z of LEVELS) if (Z <= z * 1.2) best = Z; // a bit coarser rather than slow
    return best;
  }

  // tiles of level Z covering the map rectangle (x0, y0, w, h) (map px; x may pass the seam):
  // [{ Z, tx, ty, x (map px of its left edge, unwrapped), y }]
  function tilesFor(Z, x0, y0, w, h) {
    const TM = window.TerrainMap, n = TM.lastSize, nh = TM.lastHeight;
    const span = TILE / Z, cols = Math.ceil(n / span), rows = Math.ceil(nh / span);
    const out = [];
    const ty0 = clamp(Math.floor(y0 / span), 0, rows - 1), ty1 = clamp(Math.floor((y0 + h) / span), 0, rows - 1);
    const tx0 = Math.floor(x0 / span), tx1 = Math.floor((x0 + w) / span);
    for (let ty = ty0; ty <= ty1; ty++) {
      for (let t = tx0; t <= tx1; t++) {
        const tx = ((t % cols) + cols) % cols;
        out.push({ Z, tx, ty, x: Math.floor(t / cols) * n + tx * span, y: ty * span });
      }
    }
    // the middle first
    const cx = x0 + w / 2, cy = y0 + h / 2;
    out.sort((a, b) => Math.hypot(a.x + span / 2 - cx, a.y + span / 2 - cy) - Math.hypot(b.x + span / 2 - cx, b.y + span / 2 - cy));
    return out;
  }

  const keyOf = (Z, tx, ty) => `${Z}/${tx}/${ty}`;
  function get(Z, tx, ty) {
    const k = keyOf(Z, tx, ty);
    const e = state.cache.get(k);
    if (e) { state.cache.delete(k); state.cache.set(k, e); } // most recent last
    return e;
  }

  // what is wanted now (the visible tiles, middle first); missing ones are drawn in the
  // background and onTile() is called after each
  function want(list, onTile) {
    state.onTile = onTile;
    if (!state.raw) return;
    state.queue = list.filter((t) => {
      const k = keyOf(t.Z, t.tx, t.ty);
      return !state.cache.has(k) && !state.inflight.has(k);
    });
    pump();
  }

  let jobs = 0, localBusy = false;
  function pump() {
    if (!state.raw) return;
    if (state.pool && state.pool.length) {
      for (const slot of state.pool) {
        if (slot.busy || !state.queue.length) continue;
        const t = state.queue.shift();
        const k = keyOf(t.Z, t.tx, t.ty);
        if (state.cache.has(k) || state.inflight.has(k)) continue;
        if (!state.sentLines.has(t.Z)) {
          const lines = riverLines(t.Z);
          for (const s of state.pool) s.w.postMessage({ type: 'lines', Z: t.Z, lines });
          state.sentLines.add(t.Z);
        }
        const job = ++jobs;
        slot.busy = { job, k, gen: state.gen };
        state.inflight.set(k, job);
        slot.w.postMessage({ type: 'tile', job, Z: t.Z, ox: t.tx * TILE / t.Z, oy: t.ty * TILE / t.Z });
      }
      return;
    }
    // no workers: one tile at a time on the page, a pause between them
    if (localBusy || !state.queue.length) return;
    localBusy = true;
    setTimeout(() => {
      localBusy = false;
      const t = state.queue.shift();
      if (!t) return;
      const k = keyOf(t.Z, t.tx, t.ty);
      if (!state.cache.has(k)) {
        try {
          if (!state.local) state.local = prepWorld(state.raw);
          state.local.lines[t.Z] = riverLines(t.Z);
          const r = renderArea(Object.assign(state.local, state.look), window.TerrainMap._lib,
            t.tx * TILE / t.Z, t.ty * TILE / t.Z, t.Z, TILE + 1, TILE + 1);
          keep(k, r);
        } catch (err) {
          console.error('detail tile failed', err);
        }
      }
      pump();
    }, 0);
  }

  // a finished tile from a worker
  function done(slot, m) {
    const b = slot.busy;
    slot.busy = null;
    if (m.type === 'error') console.error('detail tile failed', m.message);
    if (m.type === 'error' && !m.job) { dropPool(); return; } // the worker could not start
    if (b && state.inflight.get(b.k) === b.job) state.inflight.delete(b.k);
    if (m.type === 'tile' && b && b.job === m.job && b.gen === state.gen) keep(b.k, m);
    pump();
  }

  // one more tile in the cache (one detail px more on the right and bottom: neighbouring
  // tiles overlap, no hairline between them)
  function keep(k, r) {
    const cv = document.createElement('canvas');
    cv.width = TILE + 1; cv.height = TILE + 1;
    cv.getContext('2d').putImageData(new ImageData(r.rgba, TILE + 1, TILE + 1), 0, 0);
    state.cache.set(k, { canvas: cv, id: r.id, alt: r.alt, cls: r.cls });
    while (state.cache.size > TILE_KEEP) state.cache.delete(state.cache.keys().next().value);
    if (state.onTile) state.onTile();
  }

  // What the detailed view shows at map point (X, Y) at level Z: { id, alt, cls } or null
  function at(X, Y, Z) {
    const TM = window.TerrainMap;
    if (!Z || !TM.lastSize) return null;
    const n = TM.lastSize, span = TILE / Z, cols = Math.ceil(n / span);
    const Xw = ((X % n) + n) % n;
    const tx = Math.floor(Xw / span) % cols, ty = Math.floor(Y / span);
    const e = state.cache.get(keyOf(Z, tx, ty));
    if (!e) return null;
    const x = Math.floor((Xw - tx * span) * Z), y = Math.floor((Y - ty * span) * Z);
    if (x < 0 || y < 0 || x > TILE || y > TILE) return null;
    const i = y * (TILE + 1) + x;
    return { id: e.id[i], alt: e.alt[i] / 255, cls: e.cls[i] };
  }

  window.MapDetail = { TILE, level, tilesFor, get, want, reset, at };
})();
