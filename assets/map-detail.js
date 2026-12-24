/* map-detail.js
   The detailed view of a zoomed-in window (terrain.html). The generated map stays the frame
   of the world; when the reader zooms in past about one screen pixel per map pixel, only the
   visible window is drawn again, finer:
   - heights: the map heights through a smooth (bicubic) curve plus finer octaves of the same
     kind of noise, as strong as the local slope (steep mountains get crests and gullies,
     plains stay gentle); in the mountains the detail is ridged. The noise lives on world
     coordinates, so every zoom and every position gives the same details;
   - rivers: the smoothed river lines of the map, drawn sharp, in valleys cut along them;
   - coast, lakes, salt flats, snow and ice: the map masks with a noisy, crisp edge;
   - zones: the map zones with jagged edges at every scale, but mountains are worked out
     again from the fine heights (rock, meadows, snow on the peaks, green valleys);
   - shading and colours as on the map (terrain-map.js, drawMap).
   The details are plausible invention, not physics: the big picture never changes.
*/
(function () {
  'use strict';

  const clamp = (v, a, b) => (v < a ? a : v > b ? b : v);
  const lerp = (a, b, t) => a + (b - a) * t;

  const DETAIL_TOP = 4;        // the coarsest added wavelength, map px
  const DETAIL_SLOPE = 0.55;   // share of the local slope carried on to finer scales
  const DETAIL_BASE = 0.0006;  // relief per map px of wavelength on flat ground
  const VALLEY = 0.9;          // rivers cut valleys this deep (share of the local detail)
  const RIVER_GROW = 0.5;      // river lines grow as zoom^this (real rivers are thin)
  const MOUNTAIN_IDS = new Set([6, 13, 14]); // snow, alpine meadows, rock: from fine heights

  // ---------- Per world: the local slope ----------
  let world = null;
  function worldData(TM) {
    if (world && world.h === TM.lastHeights) return world;
    const h = TM.lastHeights, n = TM.lastSize, nh = TM.lastHeight;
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
    world = { h, slope: boxBlur(s, n, nh, 2, true) };
    return world;
  }

  // separable box blur; wrap = the rows wrap east-west
  function boxBlur(src, w, hgt, r, wrap) {
    const tmp = new Float32Array(src.length), out = new Float32Array(src.length);
    const k = 1 / (2 * r + 1);
    for (let y = 0; y < hgt; y++) {
      const o = y * w;
      for (let x = 0; x < w; x++) {
        let s = 0;
        for (let d = -r; d <= r; d++) {
          let xx = x + d;
          if (wrap) xx = ((xx % w) + w) % w; else xx = clamp(xx, 0, w - 1);
          s += src[o + xx];
        }
        tmp[o + x] = s * k;
      }
    }
    for (let y = 0; y < hgt; y++) {
      for (let x = 0; x < w; x++) {
        let s = 0;
        for (let d = -r; d <= r; d++) s += tmp[clamp(y + d, 0, hgt - 1) * w + x];
        out[y * w + x] = s * k;
      }
    }
    return out;
  }

  // Catmull-Rom weights
  function cubicW(t, w) {
    const t2 = t * t, t3 = t2 * t;
    w[0] = (-t3 + 2 * t2 - t) * 0.5;
    w[1] = (3 * t3 - 5 * t2 + 2) * 0.5;
    w[2] = (-3 * t3 + 4 * t2 + t) * 0.5;
    w[3] = (t3 - t2) * 0.5;
  }

  const pause = () => new Promise((r) => setTimeout(r, 0));

  // opts: { ox, oy (map px at the top-left), Z (detail px per map px), W, H (detail px),
  //         layer (ImageData of the season layer, map size, or null), tint ({color, k} or null),
  //         token ({cancel}) }. Resolves to a canvas W x H, or null when cancelled.
  async function render(opts) {
    const TM = window.TerrainMap, L = TM && TM._lib;
    if (!L || !TM.lastHeights || !TM.lastDrawIds) return null;
    const { ox, oy, Z, W, H, layer, tint, token } = opts;
    const n = TM.lastSize, nh = TM.lastHeight, sea = TM.lastSeaLevel;
    const h = TM.lastHeights, temp = TM.lastTemp, rain = TM.lastRain;
    const openSea = TM.lastOpenSea, lake = TM.lastLake, salty = TM.lastSalty, flat = TM.lastSaltFlat;
    const far = TM.lastFarDepth, ids = TM.lastDrawIds, seed = TM.lastSeed;
    const ds = TM.lastDesertStrength ?? 0.35;
    const zones = TM.lastMode !== 'height';
    const px = nh / 768;
    const landRange = 1 - sea;
    const { wfbm, biomeId, zoneColors, ATLAS, reliefWash, SH_L } = L;
    const colors = zoneColors();
    const wd = worldData(TM);

    const M = 2, Wm = W + 2 * M, Hm = H + 2 * M, Nm = Wm * Hm;
    let t0 = performance.now();
    const step = async () => {
      if (performance.now() - t0 > 12) { await pause(); t0 = performance.now(); }
      return token && token.cancel;
    };

    // ---- rivers: sharp lines, and soft valleys along them ----
    const riverMask = new Float32Array(Nm), valleyMask = new Float32Array(Nm);
    {
      const cv = document.createElement('canvas');
      cv.width = Wm; cv.height = Hm;
      const g = cv.getContext('2d');
      const paths = TM.lastRiverPaths || [];
      const draw = (widthOf, blur) => {
        g.clearRect(0, 0, Wm, Hm);
        g.filter = blur ? `blur(${blur}px)` : 'none';
        g.strokeStyle = '#fff'; g.lineCap = 'round'; g.lineJoin = 'round';
        const x0 = ox - M / Z, x1 = ox + (W + M) / Z, y0 = oy - M / Z, y1 = oy + (H + M) / Z;
        for (const p of paths) {
          if (p.length < 2) continue;
          let minX = Infinity, maxX = -Infinity;
          for (const q of p) { if (q.x < minX) minX = q.x; if (q.x > maxX) maxX = q.x; }
          for (const shift of [-n, 0, n]) {
            if (maxX + shift < x0 - 4 || minX + shift > x1 + 4) continue;
            for (let k = 1; k < p.length; k++) {
              const a = p[k - 1], b = p[k];
              if (Math.max(a.y, b.y) < y0 - 4 || Math.min(a.y, b.y) > y1 + 4) continue;
              g.lineWidth = widthOf(b.f);
              g.beginPath();
              g.moveTo((a.x + shift - ox) * Z + M, (a.y - oy) * Z + M);
              g.lineTo((b.x + shift - ox) * Z + M, (b.y - oy) * Z + M);
              g.stroke();
            }
          }
        }
        const d = g.getImageData(0, 0, Wm, Hm).data;
        const out = new Float32Array(Nm);
        for (let i = 0; i < Nm; i++) out[i] = d[i * 4 + 3] / 255;
        return out;
      };
      const grow = Math.pow(Z, RIVER_GROW);
      riverMask.set(draw((f) => Math.max(1, (0.9 + 2.1 * f) * px * grow), 0));
      valleyMask.set(draw((f) => (1.2 + 3 * f) * px * Z, Math.max(1, 1.2 * px * Z)));
    }
    if (await step()) return null;

    // ---- pass 1: heights and the map fields at every detail pixel ----
    const hF = new Float32Array(Nm), hB = new Float32Array(Nm);
    const tB = new Float32Array(Nm), rB = new Float32Array(Nm);
    const seaW = new Float32Array(Nm), lakeW = new Float32Array(Nm), saltyW = new Float32Array(Nm);
    const flatW = new Float32Array(Nm), farW = new Float32Array(Nm), ampW = new Float32Array(Nm);
    const cid = new Int16Array(Nm);
    const octs = Math.max(1, Math.ceil(Math.log2(DETAIL_TOP * Z / 1.5)));
    const s0 = Math.max(1, Math.round(nh / DETAIL_TOP));
    const meanD = 0.5 * (1 - Math.pow(0.5, octs));
    const sJag = Math.max(1, Math.round(nh / 1.6)); // fine jag of zone borders, ~1.6 map px
    const jag = 3 * px, jagF = 1.6 * px;            // as on the map (drawMap: BORDER_JAG)
    const wx = new Float64Array(4), wy = new Float64Array(4);
    const col = new Int32Array(4), rowI = new Int32Array(4);
    const zc = new Int16Array(4), zw = new Float64Array(4);

    for (let y = 0; y < Hm; y++) {
      const Y = oy + (y - M + 0.5) / Z;
      const cy = Y - 0.5, yi = Math.floor(cy), fy = cy - yi;
      cubicW(fy, wy);
      for (let k = 0; k < 4; k++) rowI[k] = clamp(yi - 1 + k, 0, nh - 1) * n;
      const r0 = clamp(yi, 0, nh - 1) * n, r1 = clamp(yi + 1, 0, nh - 1) * n;
      const v = Y / nh, vj = cy / (nh - 1);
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
        // bilinear corners
        const c0 = col[1], c1 = col[2];
        const i00 = r0 + c0, i10 = r0 + c1, i01 = r1 + c0, i11 = r1 + c1;
        const w00 = (1 - fx) * (1 - fy), w10 = fx * (1 - fy), w01 = (1 - fx) * fy, w11 = fx * fy;
        const bil = (f) => f[i00] * w00 + f[i10] * w10 + f[i01] * w01 + f[i11] * w11;
        const k = y * Wm + x;
        const slope = bil(wd.slope);
        const altB = Math.max(0, (hb - sea) / landRange);

        // finer relief: noise as strong as the local slope, ridged in the mountains
        const u = X / n;
        let d = (wfbm(u, v, s0, seed + 9300, octs) - meanD) * 2;
        const wm = clamp((altB - 0.2) / 0.35, 0, 1);
        if (wm > 0) d = lerp(d, (0.32 - Math.abs(d)) * 1.5, wm);
        const amp = DETAIL_TOP * (DETAIL_SLOPE * slope + DETAIL_BASE);
        let hf = hb + d * amp;
        if (hb > sea) hf -= valleyMask[k] * VALLEY * amp; // the river's valley
        hF[k] = hf; hB[k] = hb; ampW[k] = amp;
        tB[k] = bil(temp); rB[k] = bil(rain);
        seaW[k] = bil(openSea); lakeW[k] = bil(lake); saltyW[k] = bil(salty);
        flatW[k] = bil(flat); farW[k] = bil(far);

        // the zone: the map's jag (drawMap: colour from a jittered point) moves the sample
        // point; there the share of each zone among the 4 nearest cells, plus a fine noise
        // per zone, picks the winner: smooth ragged borders instead of pixel steps
        if (seaW[k] < 0.999 || hf > sea) {
          const uj = cx / n;
          const jx = (wfbm(uj, vj, 30, seed + 9110, 2, 0.5) - 0.5) * 2 * jag
            + (wfbm(uj, vj, 95, seed + 9111, 1, 0.5) - 0.5) * 2 * jagF;
          const jy = (wfbm(uj, vj, 30, seed + 9120, 2, 0.5) - 0.5) * 2 * jag
            + (wfbm(uj, vj, 95, seed + 9121, 1, 0.5) - 0.5) * 2 * jagF;
          const qx = cx + jx, qy = cy + jy;
          const qxi = Math.floor(qx), qyi = Math.floor(qy), qfx = qx - qxi, qfy = qy - qyi;
          const xa = ((qxi % n) + n) % n, xb = (xa + 1) % n;
          const ya = clamp(qyi, 0, nh - 1) * n, yb = clamp(qyi + 1, 0, nh - 1) * n;
          zc[0] = ids[ya + xa]; zc[1] = ids[ya + xb]; zc[2] = ids[yb + xa]; zc[3] = ids[yb + xb];
          zw[0] = (1 - qfx) * (1 - qfy); zw[1] = qfx * (1 - qfy); zw[2] = (1 - qfx) * qfy; zw[3] = qfx * qfy;
          let id = 0;
          if (zc[0] === zc[1] && zc[0] === zc[2] && zc[0] === zc[3]) id = zc[0];
          else {
            let best = -1;
            for (let a = 0; a < 4; a++) {
              const za = zc[a];
              if (!za) continue; // land never takes a colour from the sea
              let m = 0, seen = false;
              for (let b = 0; b < 4; b++) { if (zc[b] === za) { if (b < a) seen = true; m += zw[b]; } }
              if (seen) continue;
              m += (wfbm(uj, vj, sJag, seed + 9112 + za * 37, 2) - 0.5) * 0.9;
              if (m > best) { best = m; id = za; }
            }
          }
          if (!id) id = Math.max(ids[i00], ids[i10], ids[i01], ids[i11]);
          cid[k] = id;
        }
      }
      if ((y & 7) === 7 && await step()) return null;
    }

    // smooth heights for the broad shading and the slopes
    const rS = Math.max(1, Math.round(Z * 0.6));
    const hS = boxBlur(hF, Wm, Hm, rS, false);
    if (await step()) return null;

    // ---- pass 2: what each pixel is (0 land, 1 sea, 2 lake) ----
    const cls = new Uint8Array(Nm);
    const sEdge = Math.max(1, Math.round(nh / 1.3));
    const edgeNoise = (k) => {
      const x = k % Wm, y = (k / Wm) | 0;
      return wfbm((ox + (x - M + 0.5) / Z) / n, (oy + (y - M + 0.5) / Z) / nh, sEdge, seed + 9130, 2) - 0.5;
    };
    for (let k = 0; k < Nm; k++) {
      if (hF[k] <= sea && seaW[k] > 0.02) { cls[k] = 1; continue; }
      const lw = lakeW[k];
      if (lw >= 0.98 || (lw > 0.02 && lw + edgeNoise(k) * 0.6 > 0.5)) cls[k] = 2;
    }
    if (await step()) return null;

    // ---- pass 3: colours ----
    const out = document.createElement('canvas');
    out.width = W; out.height = H;
    const ctx = out.getContext('2d');
    const img = ctx.createImageData(W, H);
    const data = img.data;
    const zB = 9 / px * Z, zF = 5 / px * Z;
    const shade = (f, k, z) => {
      const dzdx = (f[k + 1] - f[k - 1]) * 0.5 * z, dzdy = (f[k + Wm] - f[k - Wm]) * 0.5 * z;
      const inv = 1 / Math.sqrt(dzdx * dzdx + dzdy * dzdy + 1);
      return Math.max(0, (-dzdx * SH_L[0] - dzdy * SH_L[1] + SH_L[2]) * inv) / SH_L[2];
    };
    const bands = ATLAS.depthBands;
    const ld = layer ? layer.data : null;
    const fineId = new Int16Array(W * H), fineAlt = new Float32Array(W * H);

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
        } else if (c === 2) {
          const cc = saltyW[k] > 0.5 ? ATLAS.saltLake : ATLAS.lake;
          r = cc[0]; g = cc[1]; b = cc[2];
        } else {
          // the zone; mountains from the fine heights
          let id = cid[k] || 7;
          if (zones) {
            const gx = (hS[k + 1] - hS[k - 1]) * 0.5 * Z, gy = (hS[k + Wm] - hS[k - Wm]) * 0.5 * Z;
            const slope = Math.hypot(gx, gy) * px;
            const altB = Math.max(0, (hB[k] - sea) / landRange);
            const tF = tB[k] - 0.65 * (alt - altB);
            const fid = biomeId(Math.max(hF[k], sea + 1e-6), sea, tF, rB[k], ds, slope, false, 0.1);
            if (MOUNTAIN_IDS.has(fid) || MOUNTAIN_IDS.has(id)) id = fid;
          }
          fineId[y * W + x] = id;
          const cc = zones ? (colors[id] || ATLAS.lowland) : ATLAS.lowland;
          r = cc[0]; g = cc[1]; b = cc[2];
          const wash = reliefWash(alt) * (id === 6 ? 0.25 : 1);
          r = lerp(r, ATLAS.ink[0], wash); g = lerp(g, ATLAS.ink[1], wash); b = lerp(b, ATLAS.ink[2], wash);
          const sh = 0.45 * shade(hS, k, zB) + 0.55 * shade(hF, k, zF);
          const s = clamp(1 + (sh - 1) * 0.9, 0.58, 1.2);
          r *= s; g *= s; b *= s;
          // salt flats
          const fw = flatW[k];
          if (fw > 0.02 && (fw >= 0.98 || fw + edgeNoise(k) * 0.6 > 0.5)) {
            const a = 0.55 + 0.4 * wfbm(u, v, 90, seed + 7717, 2);
            r = lerp(r, ATLAS.saltFlat[0], a); g = lerp(g, ATLAS.saltFlat[1], a); b = lerp(b, ATLAS.saltFlat[2], a);
          }
          // rivers
          const rv = riverMask[k] * 0.95;
          if (rv > 0) { r = lerp(r, ATLAS.river[0], rv); g = lerp(g, ATLAS.river[1], rv); b = lerp(b, ATLAS.river[2], rv); }
          // coastline: a thin dark line on the land side
          const nb = [cls[k - 1], cls[k + 1], cls[k - Wm], cls[k + Wm]];
          const coast = nb.includes(1) ? 0.8 : nb.includes(2) ? 0.55 : 0;
          if (coast) { r = lerp(r, ATLAS.coast[0], coast); g = lerp(g, ATLAS.coast[1], coast); b = lerp(b, ATLAS.coast[2], coast); }
        }
        fineAlt[y * W + x] = c === 0 ? alt : c === 1 ? -1 : 0;

        // snow and ice of the season layer, with a crisp ragged edge
        if (ld) {
          const cx = X - 0.5, cy = Y - 0.5, xi = Math.floor(cx), yi = Math.floor(cy);
          const fx = cx - xi, fy = cy - yi;
          const xa = ((xi % n) + n) % n, xb = (xa + 1) % n;
          const ya = clamp(yi, 0, nh - 1), yb = clamp(yi + 1, 0, nh - 1);
          const q = [(ya * n + xa) * 4, (ya * n + xb) * 4, (yb * n + xa) * 4, (yb * n + xb) * 4];
          const w = [(1 - fx) * (1 - fy), fx * (1 - fy), (1 - fx) * fy, fx * fy];
          let A = 0, aMax = 0, cr = 0, cg = 0, cb = 0;
          for (let j = 0; j < 4; j++) {
            const a = ld[q[j] + 3] / 255;
            A += a * w[j];
            if (a > aMax) aMax = a;
            cr += ld[q[j]] * a * w[j]; cg += ld[q[j] + 1] * a * w[j]; cb += ld[q[j] + 2] * a * w[j];
          }
          if (aMax > 0.01 && A > 0.001) {
            const edge = aMax >= 0.99 && A >= 0.99 ? 1 : clamp((A / aMax + edgeNoise(k) * 0.7 - 0.5) * 8 + 0.5, 0, 1);
            const a = edge * aMax;
            if (a > 0) {
              r = lerp(r, cr / A, a); g = lerp(g, cg / A, a); b = lerp(b, cb / A, a);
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
      if ((y & 7) === 7 && await step()) return null;
    }
    ctx.putImageData(img, 0, 0);
    // for the hover and the point summary: what the detail shows
    last = { ox, oy, Z, W, H, id: fineId, alt: fineAlt, cls: (() => {
      const c = new Uint8Array(W * H);
      for (let y = 0; y < H; y++) for (let x = 0; x < W; x++) c[y * W + x] = cls[(y + M) * Wm + x + M];
      return c;
    })(), heights: TM.lastHeights };
    return out;
  }

  let last = null;
  // What the detailed view shows at map point (X, Y) (map px, fractional), or null
  function at(X, Y) {
    const TM = window.TerrainMap;
    if (!last || last.heights !== TM.lastHeights) return null;
    const n = TM.lastSize;
    let dx = (X - last.ox) * last.Z;
    if (dx < 0) dx += n * last.Z;
    if (dx >= n * last.Z) dx -= n * last.Z;
    const x = Math.floor(dx), y = Math.floor((Y - last.oy) * last.Z);
    if (x < 0 || y < 0 || x >= last.W || y >= last.H) return null;
    const i = y * last.W + x;
    return { id: last.id[i], alt: last.alt[i], cls: last.cls[i] };
  }

  window.MapDetail = { render, at, forget: () => { last = null; } };
})();
