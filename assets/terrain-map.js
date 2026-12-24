/* terrain-map.js
   Procedural terrain + rivers + climate/biomes + pseudo-tectonics (Voronoi plates).
   No deps. Canvas2D.

   Public API:
     TerrainMap.render({
       canvas, size, seed, seaLevel, riverThreshold,
       continentsMin, continentsMax,
       plates, windDir,
       sketch   // creative mode, optional: { w, h, data, heights, freedom, onlyMine } (see sketchGrid)
     })
*/

(function () {
  'use strict';

  // -------------------- Utilities --------------------

  function clamp(x, a, b) { return x < a ? a : (x > b ? b : x); }
  function lerp(a, b, t) { return a + (b - a) * t; }
  function smoothstep(t) { return t * t * (3 - 2 * t); }
  function fract(x) { return x - Math.floor(x); }
  function length2(x, y) { return Math.sqrt(x * x + y * y); }

  // Fast-ish seeded RNG (Mulberry32)
  function mulberry32(seed) {
    let t = seed >>> 0;
    return function () {
      t += 0x6D2B79F5;
      let r = Math.imul(t ^ (t >>> 15), 1 | t);
      r ^= r + Math.imul(r ^ (r >>> 7), 61 | r);
      return ((r ^ (r >>> 14)) >>> 0) / 4294967296;
    };
  }

  // Hash for integer coords -> [0,1)
  function hash2i(x, y, seed) {
    let n = (x * 374761393 + y * 668265263) ^ (seed * 1442695041);
    n = (n ^ (n >>> 13)) * 1274126177;
    n = (n ^ (n >>> 16)) >>> 0;
    return n / 4294967296;
  }

  // The world wraps around east-west like a real planet: the left edge of the map
  // continues at the right edge. Top and bottom are the poles and do not wrap.
  // So every x coordinate is periodic: u = x / n is in [0, 1) and u = 1 is u = 0 again,
  // noise repeats across the width, and neighbours of the first column are in the last.
  function wrapX(x, n) { return ((x % n) + n) % n; }
  // shortest signed east-west distance between two u in [0, 1)
  function wrapD(du) { return du - Math.round(du); }

  // Value noise (grid) with smooth interpolation.
  // px > 0: the lattice repeats every px cells along x (seamless east-west)
  function valueNoise2(x, y, seed, px) {
    let x0 = Math.floor(x);
    const y0 = Math.floor(y);
    let x1 = x0 + 1;
    const y1 = y0 + 1;
    const sx = smoothstep(x - x0);
    const sy = smoothstep(y - y0);
    if (px) { x0 = wrapX(x0, px); x1 = (x0 + 1) % px; }

    const v00 = hash2i(x0, y0, seed);
    const v10 = hash2i(x1, y0, seed);
    const v01 = hash2i(x0, y1, seed);
    const v11 = hash2i(x1, y1, seed);

    const ix0 = lerp(v00, v10, sx);
    const ix1 = lerp(v01, v11, sx);
    return lerp(ix0, ix1, sy);
  }

  // Fractal Brownian Motion (fBm). px > 0: seamless east-west, the lattice of the first
  // octave repeats every px cells (lacunarity must be a whole number for this)
  function fbm(x, y, seed, octaves, lacunarity, gain, px) {
    let amp = 0.5;
    let freq = 1.0;
    let sum = 0.0;
    for (let i = 0; i < octaves; i++) {
      sum += amp * valueNoise2(x * freq, y * freq, seed + i * 1013, px ? px * freq : 0);
      freq *= lacunarity;
      amp *= gain;
    }
    return sum; // ~[0,1]
  }

  // Seamless fBm over the map: u in [0, 1) wraps, s = features across the map (whole number)
  function wfbm(u, v, s, seed, octaves, gain = 0.5) {
    return fbm(u * s * ASPECT, v * s, seed, octaves, 2.0, gain, s * ASPECT);
  }
  
  // -------------------- Wind --------------------
  // Planetary wind belts plus a weak, large-scale meander.
  // lat 0 = equator (map middle), 1 = pole (top/bottom), same as computeTemperature.
  //   easterly trades 0..1/3 (30 deg), westerlies 1/3..2/3, polar easterlies 2/3..1 (as on Earth);
  //   meridional part: trades blow towards the equator, westerlies towards the pole.
  // The meander is the curl of a smooth noise field, scaled to at most WIND_MEANDER of the
  // belt wind, so it bends the flow but cannot turn it into closed eddies.
  // Speed is NOT renormalised: calm belts (~30 and 60 deg) stay calm and become dry,
  // like the subtropical highs on Earth.
  const WIND_MEANDER = 0.35;
  const WIND_MERIDIONAL = 0.35;

  // gh = grid height; the grid is ASPECT times wider, cells stay square
  function buildWindField(gh, seed) {
    const g = Math.round(gh * ASPECT); // grid width (the row length)
    const vx = new Float32Array(g * gh);
    const vy = new Float32Array(g * gh);
    const spd = new Float32Array(g * gh);

    // Low frequency, 2 octaves: broad meanders only (high octaves made small eddies)
    const psi = new Float32Array(g * gh);
    for (let y = 0; y < gh; y++) {
      for (let x = 0; x < g; x++) {
        psi[idx(x, y, g)] = wfbm(x / g, y / (gh - 1), 2, seed + 2000, 2, 0.45);
      }
    }

    // curl(psi) is divergence free; scale it by its maximum
    const cx = new Float32Array(g * gh);
    const cy = new Float32Array(g * gh);
    let cmax = 1e-9;
    for (let y = 0; y < gh; y++) {
      for (let x = 0; x < g; x++) {
        const xm = wrapX(x - 1, g), xp = wrapX(x + 1, g);
        const ym = Math.max(0, y - 1), yp = Math.min(gh - 1, y + 1);
        const dx = psi[idx(xp, y, g)] - psi[idx(xm, y, g)];
        const dy = psi[idx(x, yp, g)] - psi[idx(x, ym, g)];
        const i = idx(x, y, g);
        cx[i] = dy;
        cy[i] = -dx;
        cmax = Math.max(cmax, Math.hypot(dx, dy));
      }
    }

    for (let y = 0; y < gh; y++) {
      const v = y / (gh - 1);
      const north = v < 0.5;
      const lat = Math.abs(v - 0.5) * 2;

      // c cells per hemisphere (3 on Earth): the belt wind turns at the cell borders,
      // easterly in the tropical cell; one slow cell has weak easterlies everywhere
      const c = PLANET.cells;
      const pts = [0, ...cellBorders(c), 1];
      let j = 0;
      while (j < pts.length - 2 && lat > pts[j + 1]) j++;
      // belt wind: strongest inside a cell, calm at its borders (-cos over a stretched
      // latitude that puts the borders at half steps)
      const fl = j === 0 ? (c === 1 ? lat : 0.5 * lat / pts[1])
        : (j - 0.5) + (lat - pts[j]) / (pts[j + 1] - pts[j]) * (j === pts.length - 2 ? 0.5 : 1);
      const zonal = c === 1 ? -0.5 : -Math.cos(Math.PI * fl);
      // surface flow: towards the equator in the tropical cell, then alternating
      const poleward = (j % 2 === 0 ? -1 : 1) * Math.sin(Math.PI * (lat - pts[j]) / (pts[j + 1] - pts[j]));
      const bx = zonal;
      const by = WIND_MERIDIONAL * poleward * (north ? -1 : 1); // screen y points south

      for (let x = 0; x < g; x++) {
        const i = idx(x, y, g);
        let ax = bx, ay = by;
        if (PLANET.locked) {
          // surface wind from the night side towards the point under the star (map centre):
          // the way the sunlight grows; calm under the star and on the far side
          const lon = (x / g - 0.5) * 2 * Math.PI, la = (0.5 - v) * Math.PI;
          ax = -Math.sin(lon);
          ay = Math.sin(la) * Math.cos(lon); // screen y points south
        }
        const wx = ax + WIND_MEANDER * cx[i] / cmax;
        const wy = ay + WIND_MEANDER * cy[i] / cmax;
        const len = Math.hypot(wx, wy) + 1e-9;
        vx[i] = wx / len;
        vy[i] = wy / len;
        spd[i] = clamp(len, 0.05, 1.4);
      }
    }

    return { g, gh, vx, vy, spd };
  }

// u wraps east-west (u = x / width), v is clamped (v = y / (height - 1))
function sampleWindBilinear(wind, u, v) {
  const g = wind.g;
  const x = (u - Math.floor(u)) * g;
  const gh = wind.gh || g;
  const y = clamp(v * (gh - 1), 0, gh - 1);

  const x0 = Math.floor(x) % g, y0 = Math.floor(y);
  const x1 = (x0 + 1) % g;
  const y1 = Math.min(y0 + 1, gh - 1);

  const tx = x - x0, ty = y - y0;

  const i00 = idx(x0, y0, g), i10 = idx(x1, y0, g);
  const i01 = idx(x0, y1, g), i11 = idx(x1, y1, g);

  const vx0 = lerp(wind.vx[i00], wind.vx[i10], tx);
  const vx1 = lerp(wind.vx[i01], wind.vx[i11], tx);
  const vy0 = lerp(wind.vy[i00], wind.vy[i10], tx);
  const vy1 = lerp(wind.vy[i01], wind.vy[i11], tx);
  const sp0 = lerp(wind.spd[i00], wind.spd[i10], tx);
  const sp1 = lerp(wind.spd[i01], wind.spd[i11], tx);

  return {
    vx: lerp(vx0, vx1, ty),
    vy: lerp(vy0, vy1, ty),
    spd: lerp(sp0, sp1, ty),
  };
}

function sampleHeightNearest(h, n, u, v) {
  const nh = h.length / n;
  const x = wrapX(Math.floor(u * n + 0.5), n);
  const y = clamp((v * (nh - 1) + 0.5) | 0, 0, nh - 1);
  return h[idx(x, y, n)];
}


  // 2D index helpers. Maps are W x H (the world is twice as wide as it is high, like a
  // map of a planet): in every function n is the WIDTH (the row length), the height is
  // passed as nh or taken from an array (nh = array.length / n).
  function idx(x, y, n) { return y * n + x; }

  // Width / height of the world. Noise and distances along x are scaled by it, so
  // features stay round although u (0..1 across) covers twice the distance of v.
  let ASPECT = 1;

  // Neighbors (8-connected)
  const N8 = [
    [-1, -1], [0, -1], [1, -1],
    [-1, 0],           [1, 0],
    [-1, 1],  [0, 1],  [1, 1]
  ];

  // -------------------- Continents / base height --------------------

  function buildHeightmap(n, nh, seed, continentsMin, continentsMax) {
    const h = new Float32Array(n * nh);
    const rng = mulberry32(seed);

    const cmin = Math.max(1, continentsMin | 0);
    const cmax = Math.max(cmin, continentsMax | 0);
    const continents = cmin + ((rng() * (cmax - cmin + 1)) | 0);

    // Each continent is a chain of rotated, elongated blobs along a bending spine:
    // bulky in the middle, tapering to the ends (peninsulas). Sometimes a side branch
    // (a large peninsula) and sometimes a negative blob that bites out a bay or inland sea.
    // Positions are in u (0..1 across the width) and v (0..1 down the height); sizes and
    // steps are in v units, so moves along x are divided by ASPECT
    const blobs = [];
    for (let c = 0; c < continents; c++) {
      // the world is ASPECT times larger than a square one: continents grow by sqrt(ASPECT)
      // so they cover the same share of it
      const size = (0.08 + rng() * 0.10) * Math.sqrt(ASPECT);
      const w = 0.8 + rng() * 1.0;
      const nodes = 3 + ((rng() * 4) | 0);
      const step = size * 0.85;
      let dir = rng() * Math.PI * 2;
      let x = rng() - Math.cos(dir) * step * (nodes - 1) / 2 / ASPECT; // anywhere east-west: the world wraps
      let y = 0.18 + rng() * 0.64 - Math.sin(dir) * step * (nodes - 1) / 2;
      const spine = [];

      for (let j = 0; j < nodes; j++) {
        const t = nodes > 1 ? j / (nodes - 1) : 0.5;
        const taper = (0.5 + 0.5 * Math.sin(Math.PI * t)) * (0.85 + 0.3 * rng());
        blobs.push({
          x, y, ang: dir,
          rx: size * taper * (1.2 + rng() * 0.8),   // along the spine
          ry: size * taper * (0.7 + rng() * 0.4),   // across
          w: w * 0.62,
        });
        spine.push({ x, y, dir, taper });
        dir += (rng() - 0.5) * 1.1;
        x += Math.cos(dir) * step / ASPECT;
        y += Math.sin(dir) * step;
      }

      // side branch: a large peninsula
      if (rng() < 0.6) {
        const s = spine[(rng() * spine.length) | 0];
        let bdir = s.dir + (rng() < 0.5 ? -1 : 1) * (0.8 + rng() * 0.8);
        let bx = s.x, by = s.y;
        const parts = 2 + ((rng() * 2) | 0);
        for (let j = 1; j <= parts; j++) {
          const k = 1 - j / (parts + 1);
          bx += Math.cos(bdir) * step * 0.7 / ASPECT;
          by += Math.sin(bdir) * step * 0.7;
          blobs.push({ x: bx, y: by, ang: bdir, rx: size * 0.55 * k + 0.01, ry: size * 0.32 * k + 0.008, w: w * 0.62 });
          bdir += (rng() - 0.5) * 0.8;
        }
      }

      // bay or inland sea
      if (rng() < 0.45) {
        const s = spine[(rng() * spine.length) | 0];
        const side = rng() < 0.5 ? -1 : 1;
        const off = size * (0.3 + rng() * 0.5);
        blobs.push({
          x: s.x + Math.cos(s.dir + side * Math.PI / 2) * off / ASPECT,
          y: s.y + Math.sin(s.dir + side * Math.PI / 2) * off,
          ang: s.dir, rx: size * (0.35 + rng() * 0.3), ry: size * (0.25 + rng() * 0.2), w: -w * 0.55,
        });
      }
    }
    for (const b of blobs) { b.cos = Math.cos(b.ang); b.sin = Math.sin(b.ang); }

    // Two scales of bending: the broad one moves whole continents, the middle one bends
    // their long sides (a stretched blob alone gave coasts straight as a ruler)
    function warp(u, v) {
      const wx = wfbm(u, v, 2, seed + 900, 3, 0.5) - 0.5;
      const wy = wfbm(u, v, 2, seed + 901, 3, 0.5) - 0.5;
      const mx = wfbm(u, v, 6, seed + 902, 2, 0.5) - 0.5;
      const my = wfbm(u, v, 6, seed + 903, 2, 0.5) - 0.5;
      return [u + (wx * 0.10 + mx * 0.07) / ASPECT, v + wy * 0.10 + my * 0.07];
    }

    for (let y = 0; y < nh; y++) {
      for (let x = 0; x < n; x++) {
        const u0 = x / n; // periodic east-west
        const v0 = y / (nh - 1);
        const [u, v] = warp(u0, v0);

        let cont = 0;
        for (let k = 0; k < blobs.length; k++) {
          const b = blobs[k];
          const dx = wrapD(u - b.x) * ASPECT, dy = v - b.y; // through the east-west seam, in v units
          const along = (dx * b.cos + dy * b.sin) / b.rx;
          const across = (-dx * b.sin + dy * b.cos) / b.ry;
          const q = along * along + across * across;
          if (q > 12) continue; // negligible, skip exp
          cont += Math.exp(-q) * b.w;
        }

        cont = cont / (continents * 0.95);
        cont = clamp(cont, 0, 1);
        cont = Math.pow(cont, 1.35);

        const shore = wfbm(u, v, 6, seed + 111, 5, 0.5);
        const shore2 = wfbm(u, v, 18, seed + 112, 4, 0.5);
        // fine detail: small bays, capes and inlets along every coast
        const shore3 = wfbm(u, v, 46, seed + 113, 2, 0.5);
        const coast = clamp(cont + (shore - 0.5) * 0.22 + (shore2 - 0.5) * 0.10 + (shore3 - 0.5) * 0.06, 0, 1);

        const d = wfbm(u, v, 22, seed + 30, 5, 0.5);
        let height = 0.82 * coast + 0.18 * d;

        h[idx(x, y, n)] = height;
      }
    }

    normalize01(h);
    return h;
  }

  function normalize01(a) {
    let min = Infinity, max = -Infinity;
    for (let i = 0; i < a.length; i++) { if (a[i] < min) min = a[i]; if (a[i] > max) max = a[i]; }
    const inv = 1 / (max - min + 1e-9);
    for (let i = 0; i < a.length; i++) a[i] = (a[i] - min) * inv;
  }

  // -------------------- Pseudo-tectonics (Voronoi plates) --------------------

  function generatePlates(seed, platesCount) {
    const rng = mulberry32(seed + 777);
    const p = [];
    const count = clamp(platesCount | 0, 4, 40);

    for (let i = 0; i < count; i++) {
      const x = rng();
      const y = rng();
      const ang = rng() * Math.PI * 2;
      const spd = 0.25 + rng() * 0.85; // relative speed
      const vx = Math.cos(ang) * spd;
      const vy = Math.sin(ang) * spd;

      // oceanic vs continental tendency (decides which side of a collision gets the range)
      const type = rng() < 0.55 ? 0 : 1; // 0 oceanic, 1 continental
      // Size radius with a heavy tail: most plates are small, a few are giant
      // (like Earth). Bigger r pushes the plate's edges outwards.
      const r = PLATE_R_MAX * Math.pow(rng(), 3);
      p.push({ x, y, vx, vy, type, r2: r * r });
    }
    return p;
  }

  const PLATE_R_MAX = 0.32;

  // Power diagram (weighted Voronoi with score = distance^2 - r^2): plates get very
  // different sizes, cells stay convex (no ring-shaped microplates) and the edge
  // between two plates is still a straight line, so the distance to it is exact.
  // For each cell: nearest plate A, second nearest B and the distance to the A|B edge.
  // The lookup position is domain-warped so edges wobble.
  const PLATE_WARP = 0.10;

  function computePlateFields(n, nh, plates, seed) {
    const ids = new Int16Array(n * nh);
    const ids2 = new Int16Array(n * nh);
    const edge = new Float32Array(n * nh);

    for (let y = 0; y < nh; y++) {
      const v0 = y / (nh - 1);
      for (let x = 0; x < n; x++) {
        const u0 = x / n; // periodic east-west
        const u = u0 + (wfbm(u0, v0, 3, seed + 610, 3, 0.5) - 0.5) * 2 * PLATE_WARP / ASPECT;
        const v = v0 + (wfbm(u0, v0, 3, seed + 611, 3, 0.5) - 0.5) * 2 * PLATE_WARP;

        let a = 0, b = 0, da = Infinity, db = Infinity;
        for (let k = 0; k < plates.length; k++) {
          const dx = wrapD(u - plates[k].x) * ASPECT, dy = v - plates[k].y; // in v units
          const s = dx * dx + dy * dy - plates[k].r2;
          if (s < da) { db = da; b = a; da = s; a = k; }
          else if (s < db) { db = s; b = k; }
        }

        const i = idx(x, y, n);
        ids[i] = a;
        ids2[i] = b;
        // distance from p to the A|B power line
        const A = plates[a], B = plates[b];
        const ab = Math.hypot((wrapD(u - A.x) - wrapD(u - B.x)) * ASPECT, B.y - A.y) + 1e-9; // A and B as seen from here
        edge[i] = (db - da) / (2 * ab);
      }
    }

    return { ids, ids2, edge };
  }

  // Ridged multifractal noise: sharp crests with valleys between them, 0..~1.
  // Seamless east-west: x = u * s, the lattice repeats every s cells (octaves double it)
  function ridged(x, y, seed, octaves, s) {
    let sum = 0, amp = 0.5, freq = 1, weight = 1, norm = 0;
    for (let o = 0; o < octaves; o++) {
      let r = 1 - Math.abs(2 * valueNoise2(x * freq, y * freq, seed + o * 131, s * freq) - 1);
      r *= r;
      r *= weight;
      weight = clamp(r * 1.6, 0, 1);
      sum += r * amp;
      norm += amp;
      amp *= 0.5;
      freq *= 2;
    }
    return sum / norm;
  }

  // Mountain/rift field along plate edges, roughly -0.5..1.2 (not normalised:
  // collision strength matters). Profiles depend on the kind of boundary:
  //   convergent, both continental:  wide range centred on the edge
  //   convergent, mixed:             range on the continental side, trench on the other
  //   divergent:                     rift valley (negative), slight shoulders
  //   transform (sliding):           low broken hills
  // Inside a belt, ridged noise makes separate crests, peaks and passes, and the belt
  // strength changes along the edge, so ranges have gaps and high sections.
  function buildUpliftMap(n, plates, plateFields, seed) {
    const nh = plateFields.ids.length / n; // map height (n is the width)
    const { ids, ids2, edge } = plateFields;
    const uplift = new Float32Array(n * nh);

    for (let y = 0; y < nh; y++) {
      const v = y / (nh - 1);
      for (let x = 0; x < n; x++) {
        const u = x / n; // periodic east-west
        const i = idx(x, y, n);
        const d = edge[i];
        if (d > 0.16) continue;

        const A = plates[ids[i]], B = plates[ids2[i]];
        let nx = wrapD(B.x - A.x) * ASPECT, ny = B.y - A.y;
        const inv = 1 / (Math.hypot(nx, ny) + 1e-9);
        nx *= inv; ny *= inv;
        const rvx = B.vx - A.vx, rvy = B.vy - A.vy;
        const conv = -(rvx * nx + rvy * ny);          // > 0 plates collide
        const shear = Math.abs(rvx * -ny + rvy * nx);

        // belt strength and width vary along the edge
        const along = wfbm(u, v, 5, seed + 520, 3, 0.5);       // ~0.2..0.8
        // varies along the edge, but not so much that a range breaks into separate lumps
        const strength = clamp(0.45 + (along - 0.5) * 1.6, 0.4, 1.25);
        const width = 0.035 + 0.03 * wfbm(u, v, 4, seed + 521, 2, 0.5);

        // crest detail; warped so ridges are not grid aligned
        const wu = u + (wfbm(u, v, 6, seed + 530, 2, 0.5) - 0.5) * 0.05 / ASPECT;
        const wv = v + (wfbm(u, v, 6, seed + 531, 2, 0.5) - 0.5) * 0.05;
        const crest = ridged(wu * 22 * ASPECT, wv * 22, seed + 540, 5, 22 * ASPECT);         // ~0..1, crests ~10-30 px apart

        let up = 0;
        if (conv > 0.05) {
          let center = 0;
          if (A.type === 1 && B.type === 0) center = width * 0.9;      // range inland on A
          const t = (d - center) / width;
          const env = Math.exp(-t * t);
          const both = A.type === 1 && B.type === 1 ? 1.35 : 1;        // continental collision
          up += conv * strength * both * env * (0.25 + 1.15 * crest);
          if (A.type === 0 && B.type === 1) {
            up -= conv * 0.3 * Math.exp(-Math.pow(d / (width * 0.9), 2));   // trench
          }
        } else if (conv < -0.05) {
          const t = d / (width * 0.6);
          up += conv * 0.18 * Math.exp(-t * t);                        // rift valley (conv < 0); sometimes a rift lake
          const s = (d - width * 0.9) / (width * 0.5);
          up += -conv * 0.12 * Math.exp(-s * s) * (0.5 + crest);       // rift shoulders
        }
        const tt = d / (width * 0.7);
        up += shear * 0.12 * Math.exp(-tt * tt) * crest;               // transform hills

        uplift[i] = up;
      }
    }

    const out = blurred(uplift, n, Math.max(1, Math.round(n / 384)));

    // Normalise by the top 1% of uplift, so the Mountains slider sets peak height
    // predictably (the raw value is a product of several random factors, ~0.2 typical)
    const pos = [];
    for (let i = 0; i < out.length; i += 3) if (out[i] > 0) pos.push(out[i]);
    pos.sort((a, b) => a - b);
    const p99 = pos.length ? pos[Math.floor(pos.length * 0.99)] : 1;
    const inv = 1 / Math.max(p99, 1e-6);
    // rifts and trenches stay shallow: lowlands are only ~0.07..0.17 above the sea
    for (let i = 0; i < out.length; i++) {
      const v = out[i] * inv;
      out[i] = v > 0 ? Math.min(v, 1.3) : Math.max(v * 0.35, -0.3);
    }
    return out;
  }

  // A plate counts as continental when enough of it is land in the base heightmap,
  // so collisions and coastal ranges happen where the continents actually are.
  function assignPlateTypes(plates, plateFields, h, seaLevel) {
    const land = new Float64Array(plates.length);
    const all = new Float64Array(plates.length);
    for (let i = 0; i < h.length; i += 3) {
      const id = plateFields.ids[i];
      all[id]++;
      if (h[i] > seaLevel) land[id]++;
    }
    for (let k = 0; k < plates.length; k++) {
      plates[k].type = all[k] > 0 && land[k] / all[k] > 0.3 ? 1 : 0;
    }
  }

  // Box blur into a new array: wraps east-west, clamped at the poles
  function blurred(src, n, radius) {
    const nh = src.length / n; // map height (n is the width)
    const r = Math.max(0, radius | 0);
    if (r === 0) return Float32Array.from(src);
    const tmp = new Float32Array(src.length);
    const out = new Float32Array(src.length);
    const inv = 1 / (2 * r + 1);

    for (let y = 0; y < nh; y++) {
      const row = y * n;
      let sum = 0;
      for (let k = -r; k <= r; k++) sum += src[row + wrapX(k, n)];
      for (let x = 0; x < n; x++) {
        tmp[row + x] = sum * inv;
        sum += src[row + wrapX(x + r + 1, n)] - src[row + wrapX(x - r, n)];
      }
    }
    for (let x = 0; x < n; x++) {
      let sum = 0;
      for (let k = -r; k <= r; k++) sum += tmp[clamp(k, 0, nh - 1) * n + x];
      for (let y = 0; y < nh; y++) {
        out[y * n + x] = sum * inv;
        sum += tmp[Math.min(y + r + 1, nh - 1) * n + x] - tmp[Math.max(y - r, 0) * n + x];
      }
    }
    return out;
  }

  // -------------------- Relief on land --------------------
  // The continent field defines the coastline only. Its inland part is compressed into
  // lowlands/plateaus (a shelf instead of a dome), then hills and mountains are added.
  const PLAINS_HEIGHT = 0.07;   // how high inland lowlands get above the sea
  const PLAINS_SCALE = 0.05;    // how fast land rises from the coast to that level
  const PLATEAU_HEIGHT = 0.10;  // broad uplands in some regions
  const HILLS_HEIGHT = 0.07;

  // -------------------- Coast types --------------------
  // Fjords on cold mountainous coasts; smooth coasts with sand bars and lagoons on warm
  // lowland coasts (only in some stretches, chosen by noise). Distances are in px at 768.
  const FJORD_REACH = 34;       // how far inland fjords cut
  const FJORD_DEPTH = 0.32;
  const SMOOTH_REACH = 7;       // band around the coastline that gets smoothed
  const BAR_FROM = 4, BAR_TO = 6; // sand bar distance from the shore
  const BAR_MAX_DEPTH = 0.08;   // only over shallow water (depth as share of sea level)

  // Breadth-first distance (4-neighbour, in cells) from every cell where src is 1
  function bfsDistance(src, n, maxDist) {
    const nh = src.length / n; // map height (n is the width)
    const dist = new Int16Array(n * nh).fill(-1);
    const queue = new Int32Array(n * nh);
    let qh = 0, qt = 0;
    for (let i = 0; i < src.length; i++) if (src[i]) { dist[i] = 0; queue[qt++] = i; }
    while (qh < qt) {
      const i = queue[qh++];
      const d = dist[i];
      if (d >= maxDist) continue;
      const x = i % n, y = (i / n) | 0;
      const l = x > 0 ? i - 1 : i + n - 1;   // east-west neighbours wrap
      const r = x < n - 1 ? i + 1 : i - n + 1;
      if (dist[l] < 0) { dist[l] = d + 1; queue[qt++] = l; }
      if (dist[r] < 0) { dist[r] = d + 1; queue[qt++] = r; }
      if (y > 0 && dist[i - n] < 0) { dist[i - n] = d + 1; queue[qt++] = i - n; }
      if (y < nh - 1 && dist[i + n] < 0) { dist[i + n] = d + 1; queue[qt++] = i + n; }
    }
    return dist;
  }

  function shapeCoasts(h, n, seed, seaLevel) {
    const nh = h.length / n; // map height (n is the width)
    const N = n * nh;
    const px = nh / 768;
    const isSea = new Uint8Array(N), isLand = new Uint8Array(N);
    for (let i = 0; i < N; i++) { if (h[i] <= seaLevel) isSea[i] = 1; else isLand[i] = 1; }
    const reach = Math.ceil(Math.max(FJORD_REACH, SMOOTH_REACH, BAR_TO + 1) * px);
    const toSea = bfsDistance(isSea, n, reach);   // on land: distance to the sea
    const toLand = bfsDistance(isLand, n, reach); // in the sea: distance to land

    // Per cell: how cold (same bent latitude as computeTemperature) and which coast style
    const cold = new Float32Array(N);
    const smoothType = new Float32Array(N);
    for (let y = 0; y < nh; y++) {
      const v = y / (nh - 1);
      for (let x = 0; x < n; x++) {
        const i = idx(x, y, n);
        if (toSea[i] < 0 && toLand[i] < 0) continue; // far from any coast
        const u = x / n; // periodic east-west
        const warp = (wfbm(u, v, 3, seed + 800, 3, 0.5) - 0.5) * 2 * TEMP_LAT_WARP;
        const lat = clamp(Math.abs(v - 0.5) * 2.0 + warp, 0, 1);
        cold[i] = smoothstep(clamp((lat - 0.55) / 0.2, 0, 1));
        smoothType[i] = smoothstep(clamp((wfbm(u, v, 3, seed + 1250, 3, 0.5) - 0.48) * 5, 0, 1))
          * (1 - cold[i]);
      }
    }

    // Fjords: narrow branching channels (ridge lines of ridged noise) cut into cold
    // mountainous coasts, deepest at the shore, fading inland
    const fjordReach = FJORD_REACH * px;
    for (let y = 0; y < nh; y++) {
      const v = y / (nh - 1);
      for (let x = 0; x < n; x++) {
        const i = idx(x, y, n);
        const d = toSea[i];
        if (d <= 0 || d > fjordReach || cold[i] <= 0) continue;
        const relief = clamp((h[i] - seaLevel - 0.015) / 0.05, 0, 1); // hilly or mountainous coasts
        if (relief <= 0) continue;
        const u = x / n; // periodic east-west
        const lines = ridged(u * 26 * ASPECT, v * 26, seed + 1300, 3, 26 * ASPECT);
        const channel = smoothstep(clamp((lines - 0.6) / 0.2, 0, 1));
        const fade = Math.pow(1 - d / fjordReach, 0.6);
        h[i] -= channel * fade * Math.sqrt(cold[i] * relief) * FJORD_DEPTH;
      }
    }

    // Smooth coasts: blend heights near the shoreline towards a blurred copy
    const soft = blurred(h, n, Math.max(2, Math.round(5 * px)));
    const smoothReach = SMOOTH_REACH * px;
    for (let i = 0; i < N; i++) {
      const s = smoothType[i];
      if (s <= 0) continue;
      const d = toSea[i] >= 0 && isLand[i] ? toSea[i] : (toLand[i] >= 0 ? toLand[i] : 999);
      if (d > smoothReach) continue;
      const k = s * (1 - d / (smoothReach + 1));
      // never raise mountains or deepen open sea much: blend only near sea level
      if (Math.abs(h[i] - seaLevel) > 0.06) continue;
      h[i] = lerp(h[i], soft[i], k);
    }

    // Sand bars over shallow water in front of smooth coasts; gaps keep lagoons open
    const barFrom = BAR_FROM * px, barTo = BAR_TO * px;
    for (let y = 0; y < nh; y++) {
      const v = y / (nh - 1);
      for (let x = 0; x < n; x++) {
        const i = idx(x, y, n);
        if (h[i] > seaLevel || smoothType[i] < 0.35) continue;
        const d = toLand[i];
        if (d < barFrom || d > barTo) continue;
        const depth = (seaLevel - h[i]) / seaLevel;
        if (depth > BAR_MAX_DEPTH) continue;
        const u = x / n; // periodic east-west
        if (wfbm(u, v, 40, seed + 1270, 2, 0.5) < 0.38) continue; // inlets
        h[i] = seaLevel + 0.003;
      }
    }
  }

  const MOUNTAINS_SCALE =3.0;   // normalised uplift (top 1% = 1) x Mountains slider (0.18) x this
  const MOUNTAINS_AT_SEA = 0.25;

  function shapeLand(h, n, seed, seaLevel) {
    const nh = h.length / n; // map height (n is the width)
    for (let y = 0; y < nh; y++) {
      const v = y / (nh - 1);
      for (let x = 0; x < n; x++) {
        const u = x / n; // periodic east-west
        const i = idx(x, y, n);
        const e = h[i] - seaLevel;
        if (e <= 0) continue;
        const coastRise = 1 - Math.exp(-e / PLAINS_SCALE);             // 0 at coast -> 1 inland
        const plateau = smoothstep(clamp((wfbm(u, v, 3, seed + 700, 3, 0.5) - 0.45) * 4, 0, 1));
        const hillMask = smoothstep(clamp((wfbm(u, v, 4, seed + 710, 2, 0.5) - 0.4) * 3, 0, 1));
        const hills = ridged(u * 16 * ASPECT, v * 16, seed + 720, 4, 16 * ASPECT);
        h[i] = seaLevel + coastRise * (PLAINS_HEIGHT + PLATEAU_HEIGHT * plateau + HILLS_HEIGHT * hillMask * hills);
      }
    }
  }

  // -------------------- Erosion --------------------

  // Stream-power erosion: each pass routes water over the terrain and lowers every land
  // cell by k * sqrt(flow) * slope towards the cell it drains into. Big streams cut
  // valleys, the land left between them becomes sharp, branching ridges. On flat
  // lowlands the slope is ~0, so they barely change.
  const STREAM_ERODE_PASSES = 4;
  const STREAM_ERODE_K = 0.15;   // upper slopes: flow ~1..100 cells, slope ~0.005

  // Erosion is computed at half resolution (4x cheaper) and the removed material is
  // applied to the full map with bilinear interpolation, which also softens D8 steps.
  function streamErodeHalf(h, n, seaLevel, passes, k) {
    const nh = h.length / n; // map height (n is the width)
    if (nh < 384) { streamErode(h, n, seaLevel, passes, k); return; }
    const m = n >> 1, mh = nh >> 1; // half width, half height
    const small = new Float32Array(m * mh);
    for (let y = 0; y < mh; y++) {
      for (let x = 0; x < m; x++) {
        const i = idx(x * 2, y * 2, n);
        small[idx(x, y, m)] = (h[i] + h[i + 1] + h[i + n] + h[i + n + 1]) * 0.25;
      }
    }
    const before = Float32Array.from(small);
    // k is per cell; at half resolution cells are twice as long, flow counts 4x smaller
    streamErode(small, m, seaLevel, passes, k * 1.4);
    for (let y = 0; y < nh; y++) {
      const v = clamp((y + 0.5) / 2 - 0.5, 0, mh - 1);
      const y0 = Math.floor(v), y1 = Math.min(y0 + 1, mh - 1), ty = v - y0;
      for (let x = 0; x < n; x++) {
        const i = idx(x, y, n);
        if (h[i] <= seaLevel) continue;
        const u = (x + 0.5) / 2 - 0.5;           // wraps east-west
        const fx = Math.floor(u), tx = u - fx;
        const x0 = wrapX(fx, m), x1 = (x0 + 1) % m;
        const d = (a, b) => small[idx(a, b, m)] - before[idx(a, b, m)];
        const delta = lerp(lerp(d(x0, y0), d(x1, y0), tx), lerp(d(x0, y1), d(x1, y1), tx), ty);
        h[i] = Math.max(seaLevel + 1e-4, h[i] + delta);
      }
    }
  }

  function streamErode(h, n, seaLevel, passes, k) {
    for (let p = 0; p < passes; p++) {
      const { filled, order } = fillDepressions(h, n, seaLevel);
      const down = computeFlowDir(filled, n);
      const acc = computeFlowAccum(down, order);
      for (let i = 0; i < h.length; i++) {
        const j = down[i];
        if (j < 0 || h[i] <= seaLevel) continue;
        const drop = h[i] - h[j];
        if (drop <= 0) continue;
        const dist = (i % n !== j % n) && (((i / n) | 0) !== ((j / n) | 0)) ? 1.414 : 1;
        const e = k * Math.sqrt(acc[i]) * (drop / dist);
        h[i] -= Math.min(e, drop * 0.9);
      }
    }
  }

  // Index of the neighbour (x + dx, y + dy): wraps east-west, -1 beyond a pole
  function nbr(x, y, dx, dy, n, nh) {
    const ny = y + dy;
    if (ny < 0 || ny >= nh) return -1;
    return ny * n + wrapX(x + dx, n);
  }

  function thermalErode(h, n, iterations, talus) {
    const nh = h.length / n; // map height (n is the width)
    const tmp = new Float32Array(h.length);

    for (let it = 0; it < iterations; it++) {
      tmp.set(h);

      for (let y = 1; y < nh - 1; y++) {
        for (let x = 0; x < n; x++) {          // every column: east-west wraps
          const i = idx(x, y, n);
          const hi = tmp[i];

          let maxDrop = 0;
          let to = -1;

          for (let k = 0; k < 8; k++) {
            const j = nbr(x, y, N8[k][0], N8[k][1], n, nh);
            const drop = hi - tmp[j];
            if (drop > maxDrop) {
              maxDrop = drop;
              to = j;
            }
          }

          if (maxDrop > talus) {
            const move = (maxDrop - talus) * 0.25;
            h[i] -= move;
            h[to] += move;
          }
        }
      }

      for (let i = 0; i < h.length; i++) h[i] = clamp(h[i], 0, 1);
    }
  }

  // -------------------- Hydrology --------------------

  // Priority-Flood + epsilon (Barnes et al. 2014): depressions are filled up to their
  // spill level, and every filled cell gets a tiny extra rise away from the outlet, so
  // water keeps flowing across filled areas instead of stopping on a perfect flat.
  // Returns the filled surface (Float64 so the tiny steps are representable) and
  // the order cells were processed in (non-decreasing height), used for accumulation.
  const FILL_EPSILON = 1e-7;

  // Outlets (where water leaves the map): the polar rows and, when seaLevel is given,
  // every cell of the sea. East and west are not edges any more: the world wraps.
  function fillDepressions(h, n, seaLevel) {
    const nh = h.length / n; // map height (n is the width)
    const size = n * nh;
    const visited = new Uint8Array(size);
    const out = Float64Array.from(h);
    const order = new Int32Array(size);
    let orderLen = 0;

    const heapH = new Float64Array(size);
    const heapI = new Int32Array(size);
    let heapSize = 0;

    function heapPush(height, index) {
      let i = heapSize++;
      heapH[i] = height;
      heapI[i] = index;
      while (i > 0) {
        const p = (i - 1) >> 1;
        if (heapH[p] <= heapH[i]) break;
        const th = heapH[p]; heapH[p] = heapH[i]; heapH[i] = th;
        const ti = heapI[p]; heapI[p] = heapI[i]; heapI[i] = ti;
        i = p;
      }
    }

    function heapPop() {
      const resH = heapH[0];
      const resI = heapI[0];
      heapSize--;
      if (heapSize > 0) {
        heapH[0] = heapH[heapSize];
        heapI[0] = heapI[heapSize];
        let i = 0;
        while (true) {
          const l = i * 2 + 1;
          const r = l + 1;
          if (l >= heapSize) break;
          let m = l;
          if (r < heapSize && heapH[r] < heapH[l]) m = r;
          if (heapH[i] <= heapH[m]) break;
          const th = heapH[i]; heapH[i] = heapH[m]; heapH[m] = th;
          const ti = heapI[i]; heapI[i] = heapI[m]; heapI[m] = ti;
          i = m;
        }
      }
      return [resH, resI];
    }

    function markAndPush(i) {
      visited[i] = 1;
      heapPush(out[i], i);
    }

    for (let x = 0; x < n; x++) {
      markAndPush(idx(x, 0, n));
      markAndPush(idx(x, nh - 1, n));
    }
    if (seaLevel !== undefined) {
      for (let i = n; i < size - n; i++) if (h[i] <= seaLevel) markAndPush(i);
    }

    while (heapSize > 0) {
      const [ch, ci] = heapPop();
      order[orderLen++] = ci;
      const cx = ci % n;
      const cy = (ci / n) | 0;

      for (let k = 0; k < 8; k++) {
        const ni = nbr(cx, cy, N8[k][0], N8[k][1], n, nh);
        if (ni < 0 || visited[ni]) continue;
        visited[ni] = 1;

        // a little uneven rise on filled flats, so they drain in branching, uneven paths
        // (an even step made the water cross them in straight lines)
        if (out[ni] <= ch) out[ni] = ch + FILL_EPSILON * (1 + 6 * hash2i(ni % n, (ni / n) | 0, 6007));
        heapPush(out[ni], ni);
      }
    }

    return { filled: out, order };
  }

  // Flow directions (D8): every cell drains to a lower neighbour.
  // Without wander: the steepest drop, measured per distance (a diagonal step is sqrt 2 long;
  // the raw drop alone favoured diagonals and drew 45-degree lines).
  // With wander (rivers, a seed given): among the lower neighbours the choice is bent by a
  // smooth field of preferred directions, so water swings in long curves instead of running
  // along the grid like a circuit trace. Only lower neighbours are ever chosen, so the flow
  // still always goes downhill and the flood order (fillDepressions) stays valid.
  const FLOW_WANDER = 0.9;
  const N8_DIST = N8.map(([dx, dy]) => Math.hypot(dx, dy));
  const N8_ANG = N8.map(([dx, dy]) => Math.atan2(dy, dx));
  function computeFlowDir(h, n, seed) {
    const nh = h.length / n; // map height (n is the width)
    const down = new Int32Array(n * nh);
    down.fill(-1);
    const wander = seed !== undefined;

    for (let y = 1; y < nh - 1; y++) {
      const v = y / (nh - 1);
      for (let x = 0; x < n; x++) {          // every column: east-west wraps
        const i = idx(x, y, n);
        const hi = h[i];
        let theta = 0;
        if (wander) {
          const u = x / n;
          theta = (wfbm(u, v, 14, seed + 5100, 2) - 0.5) * 4 * Math.PI + (hash2i(x, y, seed + 5101) - 0.5) * 1.2;
        }

        let best = -1;
        let bestS = 0;

        for (let k = 0; k < 8; k++) {
          const j = nbr(x, y, N8[k][0], N8[k][1], n, nh);
          const hj = h[j];
          if (hj >= hi) continue;
          let s = (hi - hj) / N8_DIST[k];
          if (wander) s *= 1 + FLOW_WANDER * Math.cos(N8_ANG[k] - theta);
          if (s > bestS) {
            bestS = s;
            best = j;
          }
        }

        down[i] = best;
      }
    }

    return down;
  }

  // Water a land cell adds to rivers: only where it rains more than in a desert.
  // Average land rain is ~0.4, so a cell gives ~0.5 on average and the Rivers
  // threshold keeps roughly its old meaning (drainage area in cells).
  const RUNOFF_WET = 2.4;      // per unit of rain above the desert line
  const RIVER_DRY_LOSS = 0.012; // share of a river lost per px (at 768) of desert

  // order: cells by non-decreasing filled height (from fillDepressions), so walking it
  // backwards visits every cell before the lower cell it drains into.
  // runoff (optional): water each cell contributes; 1 per cell if omitted.
  // keep (optional): share of the water a cell passes on (dry land loses some).
  function computeFlowAccum(down, order, runoff, keep) {
    const nCells = down.length;
    const acc = new Float32Array(nCells);
    if (runoff) acc.set(runoff); else acc.fill(1);

    for (let k = order.length - 1; k >= 0; k--) {
      const i = order[k];
      const d = down[i];
      if (d >= 0) acc[d] += keep ? acc[i] * keep[i] : acc[i];
    }

    return acc;
  }

  // -------------------- Planet (prototype) --------------------
  // opts.planet = { tilt (degrees), flux (sunlight, Earth = 1), cells (wind cells per
  // hemisphere: 1 slow rotation, 3 like Earth, 5 fast) }. Everything is measured against
  // Earth: with tilt 23.44, flux 1 and 3 cells the maps are exactly as without it.
  //  - Temperature: annual mean sunlight by latitude for the tilt (the standard daily
  //    insolation formula averaged over a year), times flux, as an effective temperature
  //    (sunlight^1/4), turned into the map's 0..1 temperature through Earth's own curve.
  //    At tilt > ~54 degrees the poles get more sun in a year than the equator.
  //  - Slow rotation carries heat better: the equator-pole contrast is softened.
  //  - Wind cells: the belts (and the calm, dry belts between them) follow the cell count;
  //    rain is also raised where surface winds meet and lowered where they part, relative
  //    to Earth's pattern.
  //  - Atmosphere (opts.planet.atmo): greenhouse warming, how well heat is spread between
  //    the equator and the poles (and between day and night), how strong the seasons are.
  //  - Tidal locking (opts.planet.locked): one side always faces the star. Zones then lie
  //    in rings around the point under the star (the middle of the map): a hot day side,
  //    a frozen night side, a liveable ring near the edge of the light. Winds blow from the
  //    night side towards that point, where the air rises and it rains most.
  //  - Seasons (seasonLayer below): snow and sea ice for one moment of the year, dry seasons
  //    of savannas and shrubs; drawn on top of the map, so it can change without a new map.
  const EARTH = { tilt: 23.44, flux: 1, cells: 3, locked: false, atmo: 'earth', ecc: 0.0167 };
  const ATMO = {
    //        greenhouse  heat spread  season strength
    thin:  { green: -0.15, spread: 1.2,  season: 1.3 },
    earth: { green: 0,     spread: 1,    season: 1 },
    thick: { green: 0.14,  spread: 0.7,  season: 0.6 },
    venus: { green: 0.4,   spread: 0.35, season: 0.25 },
  };
  // Earth curve of the 0..1 temperature by latitude (0 equator, 1 pole). With the zone
  // thresholds of biomeId (and cooling with height) it puts hot zones up to ~35 deg, temperate
  // forests and steppes around 45 deg, taiga from ~55 deg, tundra from ~65 deg, as on Earth
  // (1.2 put rainforest at 40 deg, 0.85 taiga and tundra at 45 deg)
  const EARTH_TEMP_EXP = 1.0;
  let PLANET = EARTH;
  let LAT_TEMP = null;      // temperature at lat 0..1 (LAT_STEPS + 1 values), null = Earth
  const LAT_STEPS = 256;
  const BELT_RAIN = 0.7;    // how strongly rising / sinking air changes rain
  const HEAT_SPREAD = 0.8;  // share of the difference from Earth's curve left after heat transport

  // Annual mean daily sunlight at latitude phi for axial tilt eps (radians); 1/pi of the
  // solar constant units, circular orbit
  function annualInsolation(phi, eps) {
    const N = 120;
    const p = Math.min(phi, Math.PI / 2 - 1e-4);
    let s = 0;
    for (let k = 0; k < N; k++) {
      const dec = Math.asin(Math.sin(eps) * Math.sin(((k + 0.5) / N) * 2 * Math.PI));
      const c = -Math.tan(p) * Math.tan(dec);
      const h0 = c >= 1 ? 0 : c <= -1 ? Math.PI : Math.acos(c); // half day length
      s += h0 * Math.sin(p) * Math.sin(dec) + Math.cos(p) * Math.cos(dec) * Math.sin(h0);
    }
    return s / N / Math.PI;
  }

  function buildLatTemp(planet) {
    const earthTemp = (lat) => 1 - Math.pow(lat, EARTH_TEMP_EXP); // the generator's Earth curve
    const tauOf = (tilt, flux) => {
      const a = new Float64Array(LAT_STEPS + 1);
      for (let k = 0; k <= LAT_STEPS; k++) {
        a[k] = Math.pow(flux * annualInsolation((k / LAT_STEPS) * Math.PI / 2, tilt * Math.PI / 180), 0.25);
      }
      return a;
    };
    const te = tauOf(EARTH.tilt, 1);
    const norm = te[0];
    for (let k = 0; k <= LAT_STEPS; k++) te[k] /= norm; // Earth: 1 at the equator, falling
    const tp = tauOf(planet.tilt, planet.flux);
    const slope = 1 / (te[0] - te[LAT_STEPS]); // temperature per unit of tau beyond Earth's range
    const out = new Float32Array(LAT_STEPS + 1);
    for (let k = 0; k <= LAT_STEPS; k++) {
      const tau = tp[k] / norm;
      let temp;
      if (tau >= te[0]) temp = 1 + (tau - te[0]) * slope;
      else if (tau <= te[LAT_STEPS]) temp = (tau - te[LAT_STEPS]) * slope;
      else {
        // Earth's latitude with the same sunlight (te falls monotonically)
        let lo = 0, hi = LAT_STEPS;
        while (hi - lo > 1) { const m = (lo + hi) >> 1; if (te[m] >= tau) lo = m; else hi = m; }
        const f = (te[lo] - tau) / (te[lo] - te[hi] + 1e-12);
        temp = earthTemp((lo + f) / LAT_STEPS);
      }
      out[k] = clamp(temp, -0.8, 1.6);
    }
    // Winds and currents carry heat: Earth's curve already includes that, but the
    // difference from Earth is spread out as well (pulled towards its global mean)
    {
      let mean = 0, wsum = 0;
      for (let k = 0; k <= LAT_STEPS; k++) {
        const w = Math.cos((k / LAT_STEPS) * Math.PI / 2); // area of the latitude band
        mean += (out[k] - earthTemp(k / LAT_STEPS)) * w; wsum += w;
      }
      mean /= wsum;
      for (let k = 0; k <= LAT_STEPS; k++) {
        const e = earthTemp(k / LAT_STEPS);
        out[k] = e + mean + HEAT_SPREAD * (out[k] - e - mean);
      }
    }
    // slow rotation spreads heat towards the poles, fast rotation keeps it in the tropics;
    // a thick atmosphere spreads it too, a thin one hardly
    const atmo = ATMO[planet.atmo] || ATMO.earth;
    const spread = (planet.cells <= 1 ? 0.7 : planet.cells >= 5 ? 1.15 : 1) * atmo.spread;
    spreadAround(out, spread, (k) => Math.cos((k / LAT_STEPS) * Math.PI / 2));
    for (let k = 0; k <= LAT_STEPS; k++) out[k] += atmo.green;
    return out;
  }

  // Pull a table towards its area-weighted mean (heat transport); w(k) = area of step k
  function spreadAround(out, spread, w) {
    if (spread === 1) return;
    let mean = 0, wsum = 0;
    for (let k = 0; k <= LAT_STEPS; k++) { mean += out[k] * w(k); wsum += w(k); }
    mean /= wsum;
    for (let k = 0; k <= LAT_STEPS; k++) out[k] = mean + (out[k] - mean) * spread;
  }

  // Effective temperature (sunlight^1/4, Earth's equator = 1) turned into the map's 0..1
  // temperature through Earth's curve, extended in a straight line beyond Earth's range
  function tauToTemp(tau, te) {
    const slope = 1 / (te[0] - te[LAT_STEPS]);
    if (tau >= te[0]) return 1 + (tau - te[0]) * slope;
    if (tau <= te[LAT_STEPS]) return (tau - te[LAT_STEPS]) * slope;
    let lo = 0, hi = LAT_STEPS;
    while (hi - lo > 1) { const m = (lo + hi) >> 1; if (te[m] >= tau) lo = m; else hi = m; }
    const f = (te[lo] - tau) / (te[lo] - te[hi] + 1e-12);
    return 1 - Math.pow((lo + f) / LAT_STEPS, EARTH_TEMP_EXP);
  }

  // Earth's annual sunlight by latitude as tau (equator = 1) and its scale
  let EARTH_TAU = null;
  function earthTau() {
    if (EARTH_TAU) return EARTH_TAU;
    const te = new Float64Array(LAT_STEPS + 1);
    for (let k = 0; k <= LAT_STEPS; k++) {
      te[k] = Math.pow(annualInsolation((k / LAT_STEPS) * Math.PI / 2, EARTH.tilt * Math.PI / 180), 0.25);
    }
    const norm = te[0];
    for (let k = 0; k <= LAT_STEPS; k++) te[k] /= norm;
    EARTH_TAU = { te, norm };
    return EARTH_TAU;
  }

  // Tidally locked planet: temperature by the angle from the point under the star,
  // s = angle / 180 deg (0 under the star, 0.5 the edge of the light, 1 the far side)
  function buildLockedTemp(planet) {
    const { te, norm } = earthTau();
    const atmo = ATMO[planet.atmo] || ATMO.earth;
    const out = new Float32Array(LAT_STEPS + 1);
    for (let k = 0; k <= LAT_STEPS; k++) {
      const sun = Math.max(0, Math.cos((k / LAT_STEPS) * Math.PI)); // the star always at this height
      const tau = Math.pow(planet.flux * sun, 0.25) / norm;
      out[k] = clamp(tauToTemp(tau, te), -0.8, 1.6);
    }
    // wind carries heat from the day side to the night side; much more with thick air
    const rot = planet.cells <= 1 ? 0.85 : planet.cells >= 5 ? 1.1 : 1;
    spreadAround(out, clamp(0.5 * atmo.spread * rot, 0.15, 0.9), (k) => Math.sin((k / LAT_STEPS) * Math.PI) + 1e-3);
    for (let k = 0; k <= LAT_STEPS; k++) out[k] += atmo.green;
    return out;
  }

  // Angle from the point under the star (map centre) over 180 deg, for a locked planet
  function lockedS(u, v) {
    const lon = (u - 0.5) * 2 * Math.PI, lat = (0.5 - v) * Math.PI;
    return Math.acos(clamp(Math.cos(lat) * Math.cos(lon), -1, 1)) / Math.PI;
  }

  function latTemp(lat) {
    if (!LAT_TEMP) return 1.0 - Math.pow(lat, EARTH_TEMP_EXP);
    const f = clamp(lat, 0, 1) * LAT_STEPS;
    const k = Math.min(LAT_STEPS - 1, Math.floor(f));
    return lerp(LAT_TEMP[k], LAT_TEMP[k + 1], f - k);
  }

  function isEarth(p) {
    return Math.abs(p.tilt - EARTH.tilt) < 0.01 && Math.abs(p.flux - 1) < 1e-4 && p.cells === 3
      && !p.locked && p.atmo === 'earth';
  }

  // Wind cell borders (lat 0..1) for c cells per hemisphere: where the belt wind turns.
  // c = 3 gives 0.25 and 0.75, the borders the generator always used.
  function cellBorders(c) {
    const b = [];
    for (let k = 0; k < c - 1; k++) b.push((k + 1) / c); // Earth (3): 30 and 60 degrees
    return b;
  }

  // +1 where surface winds meet and air rises (wet: the equator, polar fronts),
  // -1 where they part and air sinks (dry: subtropical highs, the poles)
  function convergence(c, lat) {
    const pts = [0, ...cellBorders(c), 1];
    let j = 0;
    while (j < pts.length - 2 && lat > pts[j + 1]) j++;
    const t = clamp((lat - pts[j]) / (pts[j + 1] - pts[j] + 1e-9), 0, 1);
    const a = j % 2 === 0 ? 1 : -1;
    return lerp(a, -a, (1 - Math.cos(Math.PI * t)) / 2);
  }

  // -------------------- Seasons layer --------------------
  // One moment of the year on top of the drawn map (no new map needed): seasonal snow on
  // land, sea ice, frozen lakes, and the dry season of savannas, shrubs and steppes.
  // lam = the planet's position in its year (solar longitude, 0 = spring equinox of the
  // north), or null for the year as a whole (then only ice that stays all year).
  // The swing of sunlight is damped: land warms and cools with a delay, the sea far less;
  // a thick atmosphere evens the seasons out, a thin one sharpens them.
  const SEASON_GAIN = 0.5;   // share of the sunlight swing that reaches the land temperature
  const SEASON_SEA = 0.25;   // the sea follows the seasons this much less (it stores heat)
  const SEASON_MAX = 0.45;   // the swing is capped: in the polar night sunlight drops to zero
  const SNOW_T = 0.11;       // land below this is under snow (the year-mean ice line is ~0.12)
  const ICE_T = 0.16;        // sea below this freezes (Earth: all year above ~82 deg, in winter to ~72 deg)
  const PERIHELION = 283 * Math.PI / 180; // Earth's: early January (northern winter)

  function dailyInsolation(phi, dec) {
    const p = clamp(phi, -Math.PI / 2 + 1e-4, Math.PI / 2 - 1e-4);
    const c = -Math.tan(p) * Math.tan(dec);
    const h0 = c >= 1 ? 0 : c <= -1 ? Math.PI : Math.acos(c);
    return (h0 * Math.sin(p) * Math.sin(dec) + Math.cos(p) * Math.cos(dec) * Math.sin(h0)) / Math.PI;
  }

  // Change of temperature from the year mean at solar longitude lam, by signed latitude
  // (index LAT_STEPS = equator, 0 = south pole, 2 * LAT_STEPS = north pole)
  function seasonDelta(planet, lam) {
    const { te, norm } = earthTau();
    const slope = 1 / (te[0] - te[LAT_STEPS]);
    const eps = planet.tilt * Math.PI / 180;
    const dec = Math.asin(Math.sin(eps) * Math.sin(lam));
    const e = planet.ecc || 0;
    // closer to the star = more light; relative to the year mean, which flux already holds
    const near = Math.pow((1 + e * Math.cos(lam - PERIHELION)) / (1 - e * e), 2) * Math.sqrt(1 - e * e);
    const atmo = ATMO[planet.atmo] || ATMO.earth;
    const out = new Float32Array(2 * LAT_STEPS + 1);
    for (let k = -LAT_STEPS; k <= LAT_STEPS; k++) {
      const phi = (k / LAT_STEPS) * Math.PI / 2;
      const now = Math.pow(planet.flux * near * dailyInsolation(phi, dec), 0.25);
      const year = Math.pow(planet.flux * annualInsolation(Math.abs(phi), eps), 0.25);
      out[k + LAT_STEPS] = clamp((now - year) / norm * slope * SEASON_GAIN, -SEASON_MAX, SEASON_MAX) * atmo.season;
    }
    return out;
  }

  // Seamless noise that shifts the ice and snow line: a hard edge, but broken into floes
  // and tongues instead of a smooth band. Cached per map size (the layer is redrawn live).
  let ICE_EDGE = null, ICE_FLOES = null;
  const ICE_FLOE_BAND = 0.05;  // temperature band past the pack edge with loose floes
  function iceEdgeNoise(n, nh) {
    if (ICE_EDGE && ICE_EDGE.length === n * nh) return ICE_EDGE;
    ICE_EDGE = new Float32Array(n * nh);
    ICE_FLOES = new Float32Array(n * nh); // small blobs: wfbm at a fine scale
    for (let y = 0; y < nh; y++) {
      const v = y / (nh - 1);
      for (let x = 0; x < n; x++) {
        const u = x / n;
        ICE_EDGE[idx(x, y, n)] = (wfbm(u, v, 18, 7300, 2, 0.5) - 0.5) * 0.05
          + (wfbm(u, v, 90, 7301, 1, 0.5) - 0.5) * 0.03;
        ICE_FLOES[idx(x, y, n)] = wfbm(u, v, 110, 7302, 1, 0.5);
      }
    }
    // stretch the floe noise to 0..1, so the thresholds below mean the same on any size
    let lo = Infinity, hi = -Infinity;
    for (const v of ICE_FLOES) { if (v < lo) lo = v; if (v > hi) hi = v; }
    for (let i = 0; i < ICE_FLOES.length; i++) ICE_FLOES[i] = (ICE_FLOES[i] - lo) / (hi - lo + 1e-9);
    return ICE_EDGE;
  }

  function seasonLayer(lam) {
    const TM = window.TerrainMap;
    const temp = TM.lastTemp, ids = TM.lastBiomeIds;
    if (!temp || !ids) return null;
    const n = TM.lastSize, nh = TM.lastHeight, planet = TM.lastPlanet || EARTH, lake = TM.lastLake;
    const seasonal = lam != null && !planet.locked;
    const delta = seasonal ? seasonDelta(planet, lam) : null;
    const canvas = document.createElement('canvas');
    canvas.width = n; canvas.height = nh;
    const ctx = canvas.getContext('2d');
    const img = ctx.createImageData(n, nh);
    const d = img.data;
    const ice = new Uint8Array(n * nh); // 1 sea ice / frozen lake, 2 seasonal snow
    const tiltK = Math.min(1, planet.tilt / 15); // little tilt, little dry season
    const edge = iceEdgeNoise(n, nh); // ragged, crisp ice and snow edges
    const FLOES = ICE_FLOES;
    const put = (i, c, a) => { const o = i * 4; d[o] = c[0]; d[o + 1] = c[1]; d[o + 2] = c[2]; d[o + 3] = a * 255; };
    for (let y = 0; y < nh; y++) {
      const sl = 0.5 - y / (nh - 1);                       // signed latitude, + north
      const dRow = delta ? delta[Math.round((sl * 2 + 1) * LAT_STEPS)] : 0;
      // +1 summer, -1 winter in this hemisphere
      const summer = seasonal ? Math.sin(lam) * (sl >= 0 ? 1 : -1) * tiltK : 0;
      for (let x = 0; x < n; x++) {
        const i = idx(x, y, n);
        const id = ids[i];
        if (id === 0 || (lake && lake[i])) {
          // sea (and lakes): ice where it is cold enough
          const t = temp[i] + dRow * (id === 0 ? SEASON_SEA : 0.7);
          // the pack, and loose floes in a band beyond its edge (fewer farther out)
          const past = t + edge[i] - ICE_T;
          const cover = past < 0 || (past < ICE_FLOE_BAND && FLOES[i] > 0.62 + 0.25 * past / ICE_FLOE_BAND) ? 1 : 0;
          if (cover) { put(i, SEA_ICE, 0.94); ice[i] = 1; }
          continue;
        }
        if (id === BIOME.SNOW) continue; // ice all year already
        const t = temp[i] + dRow;
        const cover = t + edge[i] < SNOW_T ? 1 : 0;
        if (cover) { put(i, ATLAS.snow, 0.9); ice[i] = 2; continue; }
        if (!seasonal) continue;
        // dry seasons: savannas and seasonal forests dry out in winter (the rains follow the
        // sun), shrubs and steppes in summer (Mediterranean and continental droughts)
        let dry = 0;
        if (id === BIOME.SAVANNA || id === BIOME.SEASONAL_FOREST) dry = Math.max(0, -summer);
        else if (id === BIOME.SHRUBLAND) dry = Math.max(0, summer);
        else if (id === BIOME.STEPPE) dry = Math.max(0, summer) * 0.6;
        if (dry > 0.02) put(i, DRY_GRASS, dry * 0.4);
      }
    }
    ctx.putImageData(img, 0, 0);
    TM.lastIce = ice;
    return canvas;
  }
  const SEA_ICE = [224, 234, 242];
  const DRY_GRASS = [186, 156, 98];

  // -------------------- Climate --------------------

  // Latitude is bent by noise (warm and cold tongues, like ocean currents and air masses),
  // so climate zones are not straight horizontal bands.
  const TEMP_LAT_WARP = 0.16;
  const TEMP_LOCAL = 0.05;

  function computeTemperature(h, n, seaLevel, seed) {
    const nh = h.length / n; // map height (n is the width)
    const t = new Float32Array(n * nh);
    for (let y = 0; y < nh; y++) {
      const v = y / (nh - 1);
      for (let x = 0; x < n; x++) {
        const u = x / n; // periodic east-west
        const i = idx(x, y, n);
        const height = h[i];
        const warp = (wfbm(u, v, 3, seed + 800, 3, 0.5) - 0.5) * 2 * TEMP_LAT_WARP;
        // 0 equator -> 1 poles; on a locked planet: 0 under the star -> 1 the far side
        const lat = PLANET.locked
          ? clamp(lockedS(u, v) + warp * 0.5, 0, 1)
          : clamp(Math.abs(v - 0.5) * 2.0 + warp, 0, 1);
        // base temperature curve (nonlinear: wider tropics) + local variation
        const base = latTemp(lat) // Earth: 1 - lat^EARTH_TEMP_EXP; other planets: see Planet above
          + (wfbm(u, v, 8, seed + 810, 2, 0.5) - 0.5) * 2 * TEMP_LOCAL;

        // altitude cooling (only above sea)
        const alt = Math.max(0, (height - seaLevel) / (1 - seaLevel + 1e-9));
        let temp = base - alt * 0.65;

        // slight coastal moderation: ocean areas less extreme
        if (height <= seaLevel) temp = base * 0.92 + 0.08;

        t[i] = clamp(temp, 0, 1);
      }
    }
    return t;
  }

  // -------------------- Ocean currents --------------------
  // Wind-driven gyres, as in the classic models of ocean circulation (Sverdrup interior
  // + a Stommel western boundary layer): the curl of the wind stress is balanced by the
  // change of the Coriolis force with latitude (beta), so the inside of every ocean basin
  // drifts slowly north or south and the water comes back in a narrow, fast current along
  // the western edge of the basin (the Gulf Stream, the Kuroshio). The stream function is
  // integrated westward along each row from the eastern shore of the basin.
  // On top: the direct wind drift of the surface water and the Ekman transport (to the
  // right of the wind in the north, to the left in the south); where it carries water
  // away from a coast, or apart along the equator under the trade winds, cold deep water
  // comes up (upwelling: Peru, California, Namibia).
  // The water carries heat: the sea temperature is moved along the currents and relaxed
  // towards the latitude climate. The anomaly (the zonal mean removed: Earth's latitude
  // curve already holds the mean heat transport) is added to the sea and, carried by the
  // wind, to the coasts: mild winters behind warm currents, cool dry coasts with fogs by
  // cold ones. Everything follows the planet: no gyres on a tidally locked world, weak
  // ones on a slowly turning planet, more and narrower ones on a fast one (more wind cells).
  const GYRE_K = { 1: 0.35, 3: 1, 5: 1 }; // gyre strength by the number of wind cells
  const GYRE_SCALE = 0.008;    // stream function -> speed (speed ~1 in a strong western current)
  const WBC_WIDTH = 1.3;       // western boundary layer, grid cells
  const PSI_DAMP = 0.01;       // friction of open circulation (rows of open ocean round the planet)
  const PSI_SWEEPS = 220;      // Gauss-Seidel sweeps
  const DRIFT = 0.07;          // direct wind drift of the surface water
  const SST_RELAX = 0.4;       // map heights a current at speed 1 carries its heat (e-fold)
  const UPWELL_T = 0.14;       // how much colder upwelled water is (temperature index)
  const ANOM_MAX = 0.11;       // cap of the sea temperature anomaly (~7 C)
  const AIR_REACH = 0.08;      // map heights the wind carries the sea's mark inland (e-fold)
  const AIR_GAIN = 1.0;        // share of the sea anomaly felt on the coast
  const OCEAN_STAB = 8;        // rain on land: x exp(k * anomaly), cold coasts are dry

  function buildOcean(h, n, seaLevel, temp, wind) {
    const g = wind.g, gh = wind.gh, G = g * gh;
    const nh = h.length / n;
    const sx = n / g, sy = nh / gh;
    const D = 1 / gh; // cell size in map heights

    // coarse land share and mean sea temperature per cell
    const landF = new Float32Array(G), Tb = new Float32Array(G);
    for (let y = 0; y < gh; y++) {
      const y0 = Math.floor(y * sy), y1 = Math.max(y0 + 1, Math.floor((y + 1) * sy));
      for (let x = 0; x < g; x++) {
        const x0 = Math.floor(x * sx), x1 = Math.max(x0 + 1, Math.floor((x + 1) * sx));
        let l = 0, c = 0, ts = 0, tc = 0, ta = 0;
        for (let yy = y0; yy < y1; yy++) {
          for (let xx = x0; xx < x1; xx++) {
            const i = idx(xx, yy, n);
            c++; ta += temp[i];
            if (h[i] > seaLevel) l++; else { ts += temp[i]; tc++; }
          }
        }
        const j = idx(x, y, g);
        landF[j] = l / c;
        Tb[j] = tc ? ts / tc : ta / c;
      }
    }
    const sea = new Uint8Array(G);
    for (let j = 0; j < G; j++) sea[j] = landF[j] < 0.5 ? 1 : 0;
    // islands do not stop a gyre: only land masses of some size are walls
    const wall = new Uint8Array(G);
    for (let j = 0; j < G; j++) wall[j] = 1 - sea[j];
    dropSmallRegions(wall, g, Math.max(4, Math.round(14 * (gh / 106) * (gh / 106))));

    const cosY = new Float32Array(gh), latY = new Float32Array(gh);
    for (let y = 0; y < gh; y++) {
      latY[y] = (0.5 - y / (gh - 1)) * Math.PI; // + north
      cosY[y] = Math.max(0.12, Math.cos(latY[y]));
    }

    // wind stress (quadratic in the wind speed), east and north components
    const tx = new Float32Array(G), tn = new Float32Array(G);
    for (let j = 0; j < G; j++) {
      const s = wind.spd[j];
      tx[j] = wind.vx[j] * s * s;
      tn[j] = -wind.vy[j] * s * s; // screen y points south
    }

    const locked = PLANET.locked;
    const gk = locked ? 0 : (GYRE_K[PLANET.cells] ?? 1);
    const psi = new Float32Array(G);
    if (gk > 0) {
      // curl of the stress on the sphere: d(tn)/dx - d(tx cos)/dy / cos
      const curl = new Float32Array(G);
      for (let y = 0; y < gh; y++) {
        const ym = Math.max(0, y - 1), yp = Math.min(gh - 1, y + 1);
        for (let x = 0; x < g; x++) {
          const j = idx(x, y, g);
          const dtn = (tn[idx(wrapX(x + 1, g), y, g)] - tn[idx(wrapX(x - 1, g), y, g)]) / (2 * D * cosY[y]);
          // north is y - 1
          const dtx = (tx[idx(x, ym, g)] * cosY[ym] - tx[idx(x, yp, g)] * cosY[yp]) / ((yp - ym) * D * cosY[y]);
          curl[j] = dtn - dtx;
        }
      }
      // Stommel's equation on the grid: WBC * laplace(psi) + d(psi)/dx_east = curl / beta,
      // psi = 0 on the shores. beta ~ cos(lat) and the east step of a cell ~ cos(lat), so
      // they cancel. Far from the western shore it is Sverdrup's balance (psi integrated
      // westward from the eastern shore), near it the friction term closes the gyre in a
      // narrow current. Gauss-Seidel sweeping each row from east to west carries the
      // westward integration in one sweep; the sweeps then smooth it across the rows.
      // A little damping keeps rows of open ocean round the planet finite.
      const K = 4 * WBC_WIDTH + 1 + PSI_DAMP;
      for (let it = 0; it < PSI_SWEEPS; it++) {
        for (let y = 1; y < gh - 1; y++) {
          for (let x = g - 1; x >= 0; x--) {
            const j = idx(x, y, g);
            if (wall[j]) continue;
            const e = psi[idx(wrapX(x + 1, g), y, g)], w = psi[idx(wrapX(x - 1, g), y, g)];
            const nb = e + w + psi[j - g] + psi[j + g];
            psi[j] = (WBC_WIDTH * nb + e - curl[j] * D) / K;
          }
        }
      }
    }
    // velocities (screen directions: x east, y south), in "speed units"
    const ux = new Float32Array(G), uy = new Float32Array(G);
    for (let y = 0; y < gh; y++) {
      const ym = Math.max(0, y - 1), yp = Math.min(gh - 1, y + 1);
      const lat = latY[y], alat = Math.abs(lat);
      // the surface drift turns ~30 deg to the right of the wind in the north (left in the south)
      const a = (lat >= 0 ? 1 : -1) * 0.52 * clamp(alat / 0.17, 0, 1);
      const ca = Math.cos(a), sa = Math.sin(a);
      for (let x = 0; x < g; x++) {
        const j = idx(x, y, g);
        if (!sea[j]) continue;
        const U = (psi[idx(x, yp, g)] - psi[idx(x, ym, g)]) / ((yp - ym) * D);
        const V = (psi[idx(wrapX(x + 1, g), y, g)] - psi[idx(wrapX(x - 1, g), y, g)]) / (2 * D * cosY[y]);
        const de = DRIFT * (tx[j] * ca + tn[j] * sa);  // clockwise turn by a
        const dn = DRIFT * (-tx[j] * sa + tn[j] * ca);
        ux[j] = gk * GYRE_SCALE * U + de;
        uy[j] = -(gk * GYRE_SCALE * V + dn);
      }
    }

    // upwelling: Ekman transport away from a coast, and apart along the equator
    const LS = blurred(landF, g, 1);
    const up = new Float32Array(G);
    if (!locked) {
      const fMin = Math.sin(5 * Math.PI / 180);
      for (let y = 1; y < gh - 1; y++) {
        const lat = latY[y];
        const f = Math.sin(lat);
        const fe = (f >= 0 ? 1 : -1) * Math.max(fMin, Math.abs(f));
        const eq = Math.exp(-Math.pow(lat / (6 * Math.PI / 180), 2));
        for (let x = 0; x < g; x++) {
          const j = idx(x, y, g);
          if (!sea[j]) continue;
          let u = 0;
          if (LS[j] > 0.04) {
            // offshore direction: down the land share (east, north)
            const ne = -(LS[idx(wrapX(x + 1, g), y, g)] - LS[idx(wrapX(x - 1, g), y, g)]);
            const nn = (LS[idx(x, y + 1, g)] - LS[idx(x, y - 1, g)]); // north = y - 1
            const len = Math.hypot(ne, nn);
            if (len > 1e-4) {
              const me = tn[j] / fe, mn = -tx[j] / fe; // Ekman transport
              u += Math.max(0, (me * ne + mn * nn) / len) * 0.15 * clamp(LS[j] / 0.25, 0, 1);
            }
          }
          u += Math.max(0, -tx[j]) * eq * 0.8; // trade winds pull the water apart at the equator
          up[j] = 1 - Math.exp(-u);
        }
      }
    }

    // sea temperature carried by the currents
    let th = Float32Array.from(Tb), thn = new Float32Array(G);
    const lam = 1 / (SST_RELAX * gh);
    // a tidally locked world: the surface water only drifts with the wind towards the point
    // under the star; how its heat reaches the night side needs a model of its own, so no
    // temperature marks there
    const steps = locked ? 0 : Math.ceil(3 * SST_RELAX * gh);
    for (let it = 0; it < steps; it++) {
      for (let y = 0; y < gh; y++) {
        for (let x = 0; x < g; x++) {
          const j = idx(x, y, g);
          if (!sea[j]) { thn[j] = Tb[j]; continue; }
          // where this water was one step ago (bilinear over sea cells only)
          const px = x - ux[j], py = clamp(y - uy[j], 0, gh - 1);
          const fx = Math.floor(px), fy = Math.min(gh - 2, Math.floor(py));
          const ax = px - fx, ay = py - fy;
          let s = 0, w = 0;
          for (let c = 0; c < 4; c++) {
            const cx = wrapX(fx + (c & 1), g), cy = fy + (c >> 1);
            const k = idx(cx, cy, g);
            if (!sea[k]) continue;
            const wt = ((c & 1) ? ax : 1 - ax) * ((c >> 1) ? ay : 1 - ay);
            s += th[k] * wt; w += wt;
          }
          const v = w > 1e-6 ? s / w : th[j];
          const target = Tb[j] - UPWELL_T * up[j];
          const l = Math.min(1, lam * (1 + 3 * up[j]));
          thn[j] = v + (target - v) * l;
        }
      }
      const t = th; th = thn; thn = t;
    }

    // anomaly: zonal mean removed, softly capped
    const A = new Float32Array(G);
    for (let y = 0; y < gh; y++) {
      let s = 0, c = 0;
      for (let x = 0; x < g; x++) { const j = idx(x, y, g); if (sea[j]) { s += th[j] - Tb[j]; c++; } }
      const mean = c ? s / c : 0;
      for (let x = 0; x < g; x++) {
        const j = idx(x, y, g);
        if (sea[j]) A[j] = ANOM_MAX * Math.tanh((th[j] - Tb[j] - mean) / ANOM_MAX);
      }
    }

    // the sea's mark carried inland by the wind (fading over land)
    let F = Float32Array.from(A), Fn = new Float32Array(G);
    const airSteps = Math.ceil(3 * AIR_REACH * gh) + 6;
    for (let it = 0; it < airSteps; it++) {
      for (let y = 0; y < gh; y++) {
        for (let x = 0; x < g; x++) {
          const j = idx(x, y, g);
          if (sea[j]) { Fn[j] = A[j]; continue; }
          const s = wind.spd[j];
          const px = x - wind.vx[j] * s, py = clamp(y - wind.vy[j] * s, 0, gh - 1);
          const fx = Math.floor(px), fy = Math.min(gh - 2, Math.floor(py));
          const ax = px - fx, ay = py - fy;
          const k00 = idx(wrapX(fx, g), fy, g), k10 = idx(wrapX(fx + 1, g), fy, g);
          const k01 = idx(wrapX(fx, g), fy + 1, g), k11 = idx(wrapX(fx + 1, g), fy + 1, g);
          const v = lerp(lerp(F[k00], F[k10], ax), lerp(F[k01], F[k11], ax), ay);
          const nb = (F[idx(wrapX(x - 1, g), y, g)] + F[idx(wrapX(x + 1, g), y, g)]
            + F[idx(x, Math.max(0, y - 1), g)] + F[idx(x, Math.min(gh - 1, y + 1), g)]) * 0.25;
          const decay = Math.exp(-Math.max(s, 0.3) / (AIR_REACH * gh));
          Fn[j] = (0.75 * v + 0.25 * nb) * decay;
        }
      }
      const t = F; F = Fn; Fn = t;
    }
    for (let j = 0; j < G; j++) if (!sea[j]) F[j] *= AIR_GAIN;

    return { g, gh, sea, ux, uy, up, A, F, landF };
  }

  // bilinear sample of a field on the ocean grid at map coordinates (u wraps, v clamped)
  function oceanSample(o, field, u, v) {
    const x = (u - Math.floor(u)) * o.g - 0.5;
    const y = clamp(v * o.gh - 0.5, 0, o.gh - 1);
    const fx = Math.floor(x), fy = Math.min(o.gh - 2, Math.floor(y));
    const ax = x - fx, ay = y - fy;
    const x0 = wrapX(fx, o.g), x1 = wrapX(fx + 1, o.g);
    return lerp(
      lerp(field[idx(x0, fy, o.g)], field[idx(x1, fy, o.g)], ax),
      lerp(field[idx(x0, fy + 1, o.g)], field[idx(x1, fy + 1, o.g)], ax), ay);
  }

  // the currents' heat added to the temperature map (sea and coasts)
  function applyOcean(temp, h, n, seaLevel, o) {
    const nh = temp.length / n;
    for (let y = 0; y < nh; y++) {
      const v = (y + 0.5) / nh;
      for (let x = 0; x < n; x++) {
        const i = idx(x, y, n);
        temp[i] = clamp(temp[i] + oceanSample(o, o.F, (x + 0.5) / n, v), 0, 1);
      }
    }
  }

  // -------------------- Moisture / rain --------------------
  // Moisture is transported by the wind on a coarse grid (semi-Lagrangian advection),
  // iterated until it reaches a steady state:
  //   ocean      recharges the air (warm sea -> more moisture);
  //   land       rains out a share every step: base rate + orographic lift (air going
  //              uphill along the wind), much less on the lee side (rain shadow);
  //              part of the rain evaporates back (plants, lakes);
  //   cold air   holds less, the excess falls out.
  // Every cell gets its moisture from the whole upwind area, not from one traced line,
  // so the result follows coasts and mountains instead of wind streamlines.
  // Returns rain index 0..1 per pixel (ocean = 1).
  // Measured on 5 seeds, share of land pixels on a zone border: per-gully lift 14.7%,
  // no orography 5.7%, smoothed (6 cells, x2) 7.9%: ranges still cast rain shadows.
  const OROGRAPHY_SMOOTH = 6;  // coarse cells (1 cell = 4 px at 768)
  const OROGRAPHY_GAIN = 2;    // compensates the lower slopes of the smoothed height
  const ITCZ_RAIN = 0.006;     // extra rain rate in the tropical belt (pBase is ~0.009)
  const ITCZ_RECYCLE = 0.35;   // extra share of that rain given back to the air
  const MONSOON = 0.35;        // strongest onshore wind part (the belt wind is ~1)
  const MONSOON_R = 14;        // coarse cells: how far from the coast land counts

  function computeRain(h, n, seaLevel, temp, wind, desertStrength, ocean) {
    const ds = clamp(desertStrength ?? 0.35, 0, 1);
    const nh = h.length / n;           // map height (n is the width)
    const cgh = Math.min(nh, 192);     // coarse grid: height, and square cells
    const scale = nh / cgh;
    const cg = Math.round(n / scale);  // coarse grid width (twice the height)
    const dt = 1.2;                    // coarse cells the air moves per step at speed 1

    const pBase = 0.003 + 0.016 * ds;  // more deserts -> land dries the air faster
    const kOro = 5;                    // lift is ~0.02 per step on the steepest 10% of slopes
    const kShadow = 45;                // descending air: base rate drops to ~30%
    const recycle = 0.3;
    const recharge = 0.25;
    const mix = 0.25;                  // light mixing with neighbours, removes thin filaments
    // desertStrength changes how far inland moisture gets, not how wet coasts are
    const pRef = 0.0035 * (pBase / (0.003 + 0.016 * 0.35));

    // Coarse height (sea level as floor) and temperature
    const H = new Float32Array(cg * cgh);
    const T = new Float32Array(cg * cgh);
    const land = new Uint8Array(cg * cgh);
    for (let y = 0; y < cgh; y++) {
      const y0 = Math.floor(y * scale), y1 = Math.max(y0 + 1, Math.floor((y + 1) * scale));
      for (let x = 0; x < cg; x++) {
        const x0 = Math.floor(x * scale), x1 = Math.max(x0 + 1, Math.floor((x + 1) * scale));
        let sh = 0, st = 0, c = 0;
        for (let yy = y0; yy < y1; yy++) {
          for (let xx = x0; xx < x1; xx++) {
            const i = idx(xx, yy, n);
            sh += Math.max(h[i], seaLevel);
            st += temp[i];
            c++;
          }
        }
        const j = idx(x, y, cg);
        H[j] = sh / c;
        T[j] = st / c;
        land[j] = H[j] > seaLevel + 1e-6 ? 1 : 0;
      }
    }

    // Wind displacement per step and orographic lift (wind . grad H)
    const WX = new Float32Array(cg * cgh);
    const WY = new Float32Array(cg * cgh);
    const LIFT = new Float32Array(cg * cgh);
    for (let y = 0; y < cgh; y++) {
      for (let x = 0; x < cg; x++) {
        const j = idx(x, y, cg);
        const w = sampleWindBilinear(wind, x / cg, y / (cgh - 1));
        WX[j] = w.vx * w.spd * dt;
        WY[j] = w.vy * w.spd * dt;
      }
    }
    // Monsoon: in summer land heats faster than the sea and draws moist sea air inland,
    // which is why east coasts in the subtropics and the middle latitudes are wet (China,
    // the eastern USA) although the main wind blows from land to sea there. In a yearly
    // mean this is an onshore part of the wind (towards more land), strongest between
    // ~10 and ~40 deg and in warm places; on west coasts it mostly cancels the offshore
    // trade wind, so the dry west coasts of the subtropics stay dry.
    if (!PLANET.locked && MONSOON > 0) {
      const LS = blurred(Float32Array.from(land), cg, MONSOON_R);
      let gmax = 1e-9;
      const GX = new Float32Array(cg * cgh), GY = new Float32Array(cg * cgh);
      for (let y = 0; y < cgh; y++) {
        for (let x = 0; x < cg; x++) {
          const j = idx(x, y, cg);
          GX[j] = (LS[idx(wrapX(x + 1, cg), y, cg)] - LS[idx(wrapX(x - 1, cg), y, cg)]) * 0.5;
          GY[j] = (LS[idx(x, Math.min(cgh - 1, y + 1), cg)] - LS[idx(x, Math.max(0, y - 1), cg)]) * 0.5;
          gmax = Math.max(gmax, Math.hypot(GX[j], GY[j]));
        }
      }
      for (let y = 0; y < cgh; y++) {
        const lat = Math.abs(y / (cgh - 1) - 0.5) * 2;
        const band = smoothstep01(0.03, 0.12, lat) * (1 - smoothstep01(0.42, 0.58, lat));
        for (let x = 0; x < cg; x++) {
          const j = idx(x, y, cg);
          const warm = clamp((T[j] - 0.3) / 0.3, 0, 1);
          const k = MONSOON * band * warm * dt / gmax;
          WX[j] += GX[j] * k;
          WY[j] += GY[j] * k;
        }
      }
    }
    // Lift is taken from a smoothed height: rain shadows belong to whole ranges,
    // not to every gully (per-gully lift made wet/dry stripes on every eroded slope)
    const oroR = OROGRAPHY_SMOOTH;
    const HS = oroR > 0 ? blurred(H, cg, oroR) : H;
    const oroK = oroR > 0 ? OROGRAPHY_GAIN : 1;
    for (let y = 0; y < cgh; y++) {
      for (let x = 0; x < cg; x++) {
        const xm = wrapX(x - 1, cg), xp = wrapX(x + 1, cg);
        const ym = Math.max(0, y - 1), yp = Math.min(cgh - 1, y + 1);
        const gx = (HS[idx(xp, y, cg)] - HS[idx(xm, y, cg)]) * 0.5 * oroK;
        const gy = (HS[idx(x, yp, cg)] - HS[idx(x, ym, cg)]) * 0.5 * oroK;
        const j = idx(x, y, cg);
        LIFT[j] = WX[j] * gx + WY[j] * gy;
      }
    }

    let Q = new Float32Array(cg * cgh);   // moisture in the air
    let Qn = new Float32Array(cg * cgh);
    const PR = new Float32Array(cg * cgh); // precipitation per step
    // rising or sinking air by latitude for the planet's wind cells, relative to Earth
    // (all 1 on Earth-like planets)
    // (a locked planet: air rises under the star and sinks on the far side)
    const belt = new Float32Array(cg * cgh).fill(1);
    if (PLANET.locked) {
      for (let y = 0; y < cgh; y++) {
        const lat = Math.abs(y / (cgh - 1) - 0.5) * 2;
        for (let x = 0; x < cg; x++) {
          const s = lockedS(x / cg, y / (cgh - 1));
          const conv = clamp(Math.cos(s * Math.PI) * 1.6 - 0.3, -1, 1);
          belt[idx(x, y, cg)] = Math.exp(BELT_RAIN * 1.3 * (conv - convergence(EARTH.cells, lat)));
        }
      }
    } else if (PLANET.cells !== EARTH.cells) {
      for (let y = 0; y < cgh; y++) {
        const lat = Math.abs(y / (cgh - 1) - 0.5) * 2;
        const b = Math.exp(BELT_RAIN * (convergence(PLANET.cells, lat) - convergence(EARTH.cells, lat)));
        for (let x = 0; x < cg; x++) belt[idx(x, y, cg)] = b;
      }
    }
    // The tropical rain belt (ITCZ): rising air near the equator rains on its own, not
    // only from what the wind brings, and over the year the belt swings with the sun
    // (about +-15 deg on Earth), so 0..~20 deg get convective rain; tropical forests also
    // give much of the rain back to the air, so moisture reaches far inland (the Amazon).
    // Without this a big tropical continent dried out a few hundred km from the coast.
    const trop = new Float32Array(cgh);
    if (!PLANET.locked) {
      const swing = 0.06 + 0.65 * Math.min(PLANET.tilt, 45) / 90; // Earth: ~0.23 = 21 deg
      for (let y = 0; y < cgh; y++) {
        const lat = Math.abs(y / (cgh - 1) - 0.5) * 2;
        trop[y] = 1 - smoothstep01(swing * 0.45, swing, lat);
      }
    }
    // the mark of the sea currents on the air over land: cold coasts are stable and dry
    const stab = new Float32Array(cg * cgh).fill(1);
    if (ocean) {
      for (let y = 0; y < cgh; y++) {
        for (let x = 0; x < cg; x++) {
          const j = idx(x, y, cg);
          if (land[j]) stab[j] = Math.exp(OCEAN_STAB * oceanSample(ocean, ocean.F, (x + 0.5) / cg, (y + 0.5) / cgh));
        }
      }
    }
    const evap = (j) => 0.35 + 0.65 * T[j];
    const capacity = (j) => 0.2 + 0.8 * T[j];
    for (let j = 0; j < Q.length; j++) Q[j] = land[j] ? 0 : evap(j);

    function sampleQ(u, v) {
      // air from beyond a pole is open-ocean air; east-west it comes round the planet
      if (v < 0 || v > cgh - 1) return 0.6;
      const fx = Math.floor(u), y0 = Math.floor(v);
      const tx = u - fx, ty = v - y0;
      const x0 = wrapX(fx, cg), x1 = (x0 + 1) % cg, y1 = Math.min(y0 + 1, cgh - 1);
      return lerp(
        lerp(Q[idx(x0, y0, cg)], Q[idx(x1, y0, cg)], tx),
        lerp(Q[idx(x0, y1, cg)], Q[idx(x1, y1, cg)], tx),
        ty
      );
    }

    // Enough steps for air to cross the whole map
    const iterations = Math.ceil((cgh * 1.3) / dt);
    for (let it = 0; it < iterations; it++) {
      for (let y = 0; y < cgh; y++) {
        for (let x = 0; x < cg; x++) {
          const j = idx(x, y, cg);
          let q = sampleQ(x - WX[j], y - WY[j]); // where this air was one step ago
          const nb = (
            Q[idx(wrapX(x - 1, cg), y, cg)] + Q[idx(wrapX(x + 1, cg), y, cg)] +
            Q[idx(x, Math.max(0, y - 1), cg)] + Q[idx(x, Math.min(cgh - 1, y + 1), cg)]
          ) * 0.25;
          q = q * (1 - mix) + nb * mix;

          if (!land[j]) {
            q += (evap(j) - q) * recharge;
            PR[j] = 0;
          } else {
            const lift = LIFT[j];
            const tk = trop[y] * clamp((T[j] - 0.45) / 0.3, 0, 1); // warm tropics only
            let rate = pBase + ITCZ_RAIN * tk + (lift > 0 ? kOro * lift : 0);
            if (lift < 0) rate *= Math.exp(kShadow * lift);
            rate *= belt[j] * stab[j];
            let p = q * clamp(rate, 0, 0.9);
            const excess = q - p - capacity(j);
            if (excess > 0) p += excess;
            q -= p * (1 - recycle - ITCZ_RECYCLE * tk);
            PR[j] = p;
          }
          Qn[j] = q;
        }
      }
      const tmp = Q; Q = Qn; Qn = tmp;
    }

    // Back to full resolution (bilinear over land cells only) and to a 0..1 index
    const rain = new Float32Array(n * nh);
    for (let y = 0; y < nh; y++) {
      const v = clamp((y + 0.5) / scale - 0.5, 0, cgh - 1);
      const y0 = Math.floor(v), y1 = Math.min(y0 + 1, cgh - 1), ty = v - y0;
      for (let x = 0; x < n; x++) {
        const i = idx(x, y, n);
        if (h[i] <= seaLevel) { rain[i] = 1; continue; }
        const u = (x + 0.5) / scale - 0.5;       // wraps east-west
        const fx = Math.floor(u), tx = u - fx;
        const x0 = wrapX(fx, cg), x1 = (x0 + 1) % cg;
        let s = 0, wsum = 0;
        const corners = [
          [idx(x0, y0, cg), (1 - tx) * (1 - ty)], [idx(x1, y0, cg), tx * (1 - ty)],
          [idx(x0, y1, cg), (1 - tx) * ty],       [idx(x1, y1, cg), tx * ty],
        ];
        for (const [j, wgt] of corners) {
          if (land[j]) { s += PR[j] * wgt; wsum += wgt; }
        }
        const p = wsum > 0 ? s / wsum : 0;
        rain[i] = 1 - Math.exp(-p / pRef);
      }
    }
    return rain;
  }


  // -------------------- Rendering helpers --------------------

  function hillshade(h, n, x, y) {
    const nh = h.length / n; // map height (n is the width)
    const xm1 = wrapX(x - 1, n);
    const xp1 = wrapX(x + 1, n);
    const ym1 = clamp(y - 1, 0, nh - 1);
    const yp1 = clamp(y + 1, 0, nh - 1);

    const dzdx = h[idx(xp1, y, n)] - h[idx(xm1, y, n)];
    const dzdy = h[idx(x, yp1, n)] - h[idx(x, ym1, n)];

    const lx = -0.6, ly = -0.6, lz = 0.7;
    let nx = -dzdx, ny = -dzdy, nz = 1.0;
    const invLen = 1 / Math.sqrt(nx * nx + ny * ny + nz * nz);
    nx *= invLen; ny *= invLen; nz *= invLen;

    let dot = nx * lx + ny * ly + nz * lz;
    dot = clamp(dot, 0, 1);
    return dot;
  }
  
  // Hillshade normalised so flat ground = 1, with vertical exaggeration z;
  // light from the north-west and above
  const SH_L = (() => { const l = Math.hypot(-0.6, -0.6, 0.7); return [-0.6 / l, -0.6 / l, 0.7 / l]; })();
  function shadeAt(h, n, x, y, z) {
    const nh = h.length / n;
    const dzdx = (h[idx(wrapX(x + 1, n), y, n)] - h[idx(wrapX(x - 1, n), y, n)]) * 0.5 * z;
    const dzdy = (h[idx(x, Math.min(nh - 1, y + 1), n)] - h[idx(x, Math.max(0, y - 1), n)]) * 0.5 * z;
    const inv = 1 / Math.sqrt(dzdx * dzdx + dzdy * dzdy + 1);
    const dot = (-dzdx * SH_L[0] - dzdy * SH_L[1] + SH_L[2]) * inv;
    return Math.max(0, dot) / SH_L[2];
  }

  function heightColor(height, seaLevel) {
  if (height <= seaLevel) return oceanColor(height, seaLevel);

  const t = (height - seaLevel) / (1 - seaLevel + 1e-9);

  // Hypsometric tint: green -> yellow -> brown -> white
  if (t < 0.20) return [70, 140, 80];     // lowlands
  if (t < 0.45) return [145, 170, 90];    // plains / savanna-ish
  if (t < 0.65) return [170, 165, 110];   // high plains
  if (t < 0.82) return [140, 125, 105];   // mountains
  return [235, 235, 240];                 // high peaks / snow
}

  function oceanColor(height, seaLevel) {
    const t = height / (seaLevel + 1e-9);
    const deep = [10, 30, 70];
    const shallow = [40, 120, 180];
    return [
      (deep[0] + (shallow[0] - deep[0]) * t) | 0,
      (deep[1] + (shallow[1] - deep[1]) * t) | 0,
      (deep[2] + (shallow[2] - deep[2]) * t) | 0
    ];
  }
  
  function biomeColor(height, seaLevel, temp, rain, desertStrength) {
    if (height <= seaLevel) return oceanColor(height, seaLevel);

    const alt = (height - seaLevel) / (1 - seaLevel + 1e-9);
	
	const ds = clamp(desertStrength ?? 0.35, 0, 1);
	const k = ds * ds;

	// Сдвигаем пороги: при больших deserts пустыня появляется чаще.
	const desertCut = 0.18 + 0.18 * k;   // 0.18 .. 0.36
	const steppeCut = 0.36 + 0.12 * k;   // 0.36 .. 0.48

    // snow by altitude or cold
    if (temp < 0.14 || alt > 0.88) return [235, 235, 240];

    // tundra / cold steppe
    if (temp < 0.28) {
      if (rain < 0.30) return [150, 155, 130]; // cold dry
      return [120, 145, 120];                  // taiga-ish
    }

	// hot deserts
	if (rain < desertCut) {
	  if (temp > 0.55) return [200, 180, 110]; // sand
	  return [175, 170, 135];                  // semi-arid / cold desert
	}

	// grassland / savanna
	if (rain < steppeCut) {
	  if (temp > 0.55) return [165, 175, 80];  // savanna
	  return [120, 165, 95];                   // steppe
	}

    // forests
    if (rain < 0.65) {
      if (temp > 0.55) return [55, 140, 80];   // tropical seasonal forest
      return [45, 125, 70];                    // temperate forest
    }

    // rainforests / very wet
    if (temp > 0.55) return [35, 120, 75];     // rainforest
    return [55, 120, 95];                      // wet temperate
  }
  // -------------------- Atlas style rendering --------------------
  // Atlas look: muted zone colours, a crisp dark coastline, elevation as a smooth wash
  // (darker with height) under a hillshade that shows ridges, a calm muted sea.

  const ATLAS = {
    lowland: [158, 194, 132],      // height mode base (no biomes)
    ink: [62, 66, 44],             // elevation wash
    inkAlpha: 0.12,
    reliefMax: 0.5,                // how dark the wash gets at the highest point
    // height steps for the hover tooltip ("height 3 of 7"); the map itself is smooth
    layers: [0.08, 0.18, 0.30, 0.44, 0.60, 0.78],
    snow: [238, 238, 244],
    // Sea depth steps, like a nautical chart: depth = (sea - h) / sea, band up to `to`.
    // Muted grey-blue, so the sea does not outshine the land
    depthBands: [
      { to: 0.03, c: [94, 136, 148] },   // shallows
      { to: 0.08, c: [80, 122, 140] },   // shelf
      { to: 0.15, c: [66, 106, 130] },
      // deep steps close in colour: open sea stays calm instead of blotchy
      { to: 0.25, c: [56, 94, 120] },
      { to: 0.40, c: [50, 86, 113] },
      { to: 1.01, c: [46, 80, 107] },    // deep sea
    ],
    coast: [34, 40, 44],           // the coastline
    shore: [226, 232, 190],        // pale edge on the land side
    river: [70, 128, 182],         // bluer and brighter than the sea: reads on forests
    lake: [78, 128, 156],          // like the shelf, a bit deeper
    saltLake: [104, 150, 150],     // closed salty lakes: greyer, a little green
    saltFlat: [222, 214, 192],     // dry salt flats
  };
  const reliefWash = (alt) => ATLAS.reliefMax * Math.pow(alt, 0.85);

  // Seabed depth as a share of sea level. Measured near coasts: 1-3 px out the median
  // depth is ~0.03, 8-12 px out it ranges ~0.08..0.28, so the shelf width varies a lot.
  const SHORE_SHALLOW_DEPTH = 0.06; // pale shore on land only next to water this shallow

  const LAKE_MIN_DEPTH = 0.006; // filled depth (height units) to count as a lake
  const LAKE_MIN_AREA = 30;     // pixels at size 768 (scaled with map area); smaller ones are noise

  // -------------------- Meandering rivers --------------------
  // Every river is traced from its source along the flow directions until it joins
  // another river, a lake or the sea. The cell path is smoothed (Chaikin corner
  // cutting), then bent sideways by an uneven wave: a smooth noise along the river, so loops
  // differ in length and depth (an even sine looked like a circuit trace). Bends grow with the
  // river; on steep ground they shrink but never vanish. Ends stay fixed so
  // tributaries meet their river. Lines are drawn anti-aliased, wider downstream.
  const MEANDER_AMP = 6;          // px at 768, for a big lowland river
  const MEANDER_WAVE = 26;        // px at 768, for a big river (average loop length)
  const MEANDER_FLAT_SLOPE = 0.006; // above this slope (per px at 768) bends shrink
  const MEANDER_STEEP = 0.35;     // share of the bend left on steep ground
  const RIVER_MIN_LEN = 30;       // px at 768: shorter river systems are not drawn
  const RIVER_MIN_BIG = 6;        // ... unless they carry this many times the threshold

  function chaikin(pts, passes) {
    let p = pts;
    for (let k = 0; k < passes; k++) {
      if (p.length < 3) return p;
      const out = [p[0]];
      for (let i = 0; i < p.length - 1; i++) {
        const a = p[i], b = p[i + 1];
        out.push({ x: a.x * 0.75 + b.x * 0.25, y: a.y * 0.75 + b.y * 0.25, f: a.f * 0.75 + b.f * 0.25 });
        out.push({ x: a.x * 0.25 + b.x * 0.75, y: a.y * 0.25 + b.y * 0.75, f: a.f * 0.25 + b.f * 0.75 });
      }
      out.push(p[p.length - 1]);
      p = out;
    }
    return p;
  }

  let RIVER_PATHS = []; // smoothed river lines of the last map: [{x, y, f}] in map px
  // opt (the detailed view, map-detail.js): { fThreshold, minLenK } = only return the paths,
  // with a lower threshold; streams below fThreshold get f < 0 (thinner, no meanders)
  function rasterizeRivers(h, acc, down, n, seaLevel, threshold, lake, openSea, seed, opt) {
    const nh = h.length / n; // map height (n is the width)
    const N = n * nh;
    const px = nh / 768;
    const out = new Float32Array(N);
    const paths = [];
    if (!opt) RIVER_PATHS = paths;
    if (!down) return out;

    const isRiver = new Uint8Array(N);
    let accMax = 1;
    for (let i = 0; i < N; i++) {
      if (openSea[i] || lake[i] || acc[i] <= threshold) continue;
      isRiver[i] = 1;
      if (acc[i] > accMax) accMax = acc[i];
    }

    // Short coastal streams: on an even slope to the sea water runs down in parallel
    // lines, each gathers the same and crosses the threshold at the same distance from the
    // shore, which drew a comb of equal short rivers. A river system whose longest course
    // (source to mouth) is shorter than RIVER_MIN_LEN is not drawn, unless it is big.
    {
      const cells = [];
      for (let i = 0; i < N; i++) if (isRiver[i]) cells.push(i);
      cells.sort((a, b) => acc[a] - acc[b]); // upstream before downstream
      const upLen = new Float32Array(N);
      for (const i of cells) {
        const d = down[i];
        if (d < 0 || !isRiver[d]) continue;
        const diag = (d % n) !== (i % n) && ((d / n) | 0) !== ((i / n) | 0);
        const l = upLen[i] + (diag ? 1.414 : 1);
        if (l > upLen[d]) upLen[d] = l;
      }
      // the mouth decides for the whole system: walk downstream, newest first
      const keepSys = new Int8Array(N); // 0 unknown, 1 keep, -1 drop
      const minLen = RIVER_MIN_LEN * px * (opt ? opt.minLenK : 1), bigFlow = threshold * RIVER_MIN_BIG;
      for (let k = cells.length - 1; k >= 0; k--) {
        const i = cells[k];
        const d = down[i];
        if (d >= 0 && isRiver[d] && keepSys[d]) { keepSys[i] = keepSys[d]; continue; }
        keepSys[i] = upLen[i] >= minLen || acc[i] >= bigFlow ? 1 : -1; // a mouth
      }
      for (const i of cells) if (keepSys[i] < 0) isRiver[i] = 0;
    }
    const logThr = Math.log(Math.max(2, opt ? opt.fThreshold : threshold));
    const logMax = Math.log(accMax + 1e-9);
    const fThr = opt ? opt.fThreshold : threshold;
    const flowT = (a) => (a < fThr ? -(1 - Math.sqrt(a / fThr)) : clamp((Math.log(Math.max(a, 1)) - logThr) / (logMax - logThr + 1e-9), 0, 1));

    const hasDonor = new Uint8Array(N);
    for (let i = 0; i < N; i++) if (isRiver[i] && down[i] >= 0 && isRiver[down[i]]) hasDonor[down[i]] = 1;

    const canvas = document.createElement('canvas');
    canvas.width = n; canvas.height = nh;
    const g = canvas.getContext('2d');
    g.strokeStyle = '#fff';
    g.lineCap = 'round';
    g.lineJoin = 'round';

    const visited = new Uint8Array(N);
    const rng = mulberry32(seed + (opt ? 4343 : 4242));
    for (let s = 0; s < N; s++) {
      if (!isRiver[s] || hasDonor[s] || (opt && acc[s] > fThr)) continue;
      // trace downstream
      const cells = [];
      let i = s;
      // the detailed view adds only the small streams: they end where they meet a map river
      while (i >= 0 && isRiver[i] && !visited[i] && !(opt && acc[i] > fThr)) {
        visited[i] = 1;
        cells.push(i);
        i = down[i];
      }
      if (i >= 0) cells.push(i); // the junction, lake shore or sea cell we ran into
      if (cells.length < 2) continue;

      // a river may cross the east-west seam: unwrap x so the path stays continuous
      // (it is drawn three times below, shifted by the map width, and clipped by the canvas)
      let pts = [];
      for (const c of cells) {
        let x = (c % n) + 0.5;
        if (pts.length) {
          const prev = pts[pts.length - 1].x;
          x += Math.round((prev - x) / n) * n;
        }
        pts.push({ x, y: ((c / n) | 0) + 0.5, f: flowT(acc[c]) });
      }
      pts = chaikin(pts, 2);

      // length along the path, for the wave phase and the end taper
      const len = [0];
      for (let k = 1; k < pts.length; k++) {
        len.push(len[k - 1] + Math.hypot(pts[k].x - pts[k - 1].x, pts[k].y - pts[k - 1].y));
      }
      const total = len[len.length - 1];
      let phase = rng() * 50; // where along the noise this river starts
      const bent = pts.map((p, k) => {
        const a = pts[Math.max(0, k - 1)], b = pts[Math.min(pts.length - 1, k + 1)];
        let tx = b.x - a.x, ty = b.y - a.y;
        const tl = Math.hypot(tx, ty) || 1;
        tx /= tl; ty /= tl;
        const cx = wrapX(Math.floor(p.x), n), cy = clamp(p.y | 0, 0, nh - 1);
        const slope = Math.hypot(
          h[idx(wrapX(cx + 1, n), cy, n)] - h[idx(wrapX(cx - 1, n), cy, n)],
          h[idx(cx, Math.min(nh - 1, cy + 1), n)] - h[idx(cx, Math.max(0, cy - 1), n)]
        ) * 0.5 / px;
        const flat = MEANDER_STEEP + (1 - MEANDER_STEEP) * (1 - smoothstep(clamp(slope / MEANDER_FLAT_SLOPE, 0, 1)));
        const pf = Math.max(0, p.f);
        const wave = (8 + MEANDER_WAVE * pf) * px;
        if (k > 0) phase += (len[k] - len[k - 1]) / wave; // in loops
        const taper = clamp(Math.min(len[k], total - len[k]) / (wave * 0.5), 0, 1);
        const amp = (0.6 + MEANDER_AMP * pf) * px * flat * taper * (p.f < 0 ? 0.6 : 1);
        // two scales of smooth noise along the river: big uneven loops and small wobbles
        const row = s * 0.0137;
        const off = ((valueNoise2(phase, row, seed + 4300) - 0.5) * 3.2
          + (valueNoise2(phase * 2.7, row + 50, seed + 4301) - 0.5) * 0.9) * amp;
        return { x: p.x - ty * off, y: p.y + tx * off, f: p.f };
      });

      paths.push(bent); // the detailed view redraws them as sharp lines
      if (opt) continue;
      for (const shift of [-n, 0, n]) {
        for (let k = 1; k < bent.length; k++) {
          const a = bent[k - 1], b = bent[k];
          if (Math.max(a.x, b.x) + shift < -8 || Math.min(a.x, b.x) + shift > n + 8) continue;
          g.lineWidth = (0.9 + 2.1 * b.f) * px;
          g.beginPath();
          g.moveTo(a.x + shift, a.y);
          g.lineTo(b.x + shift, b.y);
          g.stroke();
        }
      }
    }

    if (opt) return paths;
    const data = g.getImageData(0, 0, n, nh).data;
    for (let i = 0; i < N; i++) out[i] = data[i * 4 + 3] / 255;
    return out;
  }

  // 1 for open sea: connected water (4-neighbour, wrapping east-west) at or below sea level
  // that reaches a pole, or is large. Now that east and west wrap, an ocean may circle the
  // planet without touching any map edge; small enclosed basins stay lakes.
  const OPEN_SEA_SHARE = 0.02; // a water body this large (share of the map) is sea anyway

  function connectedToEdge(h, n, seaLevel) {
    const nh = h.length / n; // map height (n is the width)
    const N = n * nh;
    const sea = new Uint8Array(N);
    const seen = new Uint8Array(N);
    const queue = new Int32Array(N);
    const big = Math.max(64, N * OPEN_SEA_SHARE);
    for (let s = 0; s < N; s++) {
      if (seen[s] || h[s] > seaLevel) continue;
      let qh = 0, qt = 0, pole = false;
      seen[s] = 1;
      queue[qt++] = s;
      while (qh < qt) {
        const i = queue[qh++];
        const x = i % n, y = (i / n) | 0;
        if (y === 0 || y === nh - 1) pole = true;
        for (const [dx, dy] of [[-1, 0], [1, 0], [0, -1], [0, 1]]) {
          const j = nbr(x, y, dx, dy, n, nh);
          if (j >= 0 && !seen[j] && h[j] <= seaLevel) { seen[j] = 1; queue[qt++] = j; }
        }
      }
      if (pole || qt >= big) for (let k = 0; k < qt; k++) sea[queue[k]] = 1;
    }
    return sea;
  }

  // Remove connected regions (8-neighbour) smaller than minArea from a 0/1 mask
  // -------------------- Lakes by water balance --------------------
  // Every closed hollow of the land (a basin of the filled surface, fillDepressions) gets
  // the water that runs into it: the runoff of its own cells plus what rivers bring from
  // upstream. A lake loses water by evaporation from its surface, more in a warm climate.
  // The lake rises from the deepest point until evaporation from its surface equals the
  // inflow. If it reaches the rim before that, it is full and spills: a river carries the
  // rest on (a fresh lake with an outflow). If not, it is a closed, salty lake (the Dead
  // Sea, the Caspian), and a basin with too little water is a dry hollow (Death Valley);
  // where the lake of wetter years would stand, a salt flat is left. Basins downstream get
  // what upstream lakes pass on, so the sums are repeated a few times (it settles fast).
  const LAKE_EVAP = 7;          // evaporation from a lake cell per unit of warmth (runoff units)
  const LAKE_EVAP_T0 = 0.2;     // below this temperature index lakes hardly evaporate
  const LAKE_RAIN = 4;          // rain falling on a lake cell, per unit of the rain index (same units)
  const SALT_FLAT_X = 3;        // a salt flat: what a closed lake would cover with this much more water
  const SALT_FLAT_RAIN = 0.3;   // ... only in a dry climate (wetter ground is a marsh or meadow)
  const BASIN_EPS = 3e-4;       // filled deeper than this = inside a basin (less: the fill jitter)
  const BALANCE_PASSES = 3;

  // net loss of a lake cell: evaporation minus the rain on it; the cell no longer gives
  // its land runoff (that was counted in the inflow), so it is added back
  const lakeLoss = (t, r, ro) => LAKE_EVAP * Math.max(0.02, t - LAKE_EVAP_T0) - LAKE_RAIN * r + ro;

  // flow accumulation along any set of flow directions (a forest): cells are taken in
  // topological order (a cell after everything that drains into it)
  function accumulateTopo(down, runoff, keep) {
    const N = down.length;
    const acc = Float32Array.from(runoff);
    const indeg = new Int32Array(N);
    for (let i = 0; i < N; i++) if (down[i] >= 0) indeg[down[i]]++;
    const queue = new Int32Array(N);
    let qh = 0, qt = 0;
    for (let i = 0; i < N; i++) if (indeg[i] === 0) queue[qt++] = i;
    while (qh < qt) {
      const i = queue[qh++];
      const d = down[i];
      if (d < 0) continue;
      acc[d] += acc[i] * keep[i];
      if (--indeg[d] === 0) queue[qt++] = d;
    }
    return acc;
  }

  function balanceLakes(h, hf, n, seaLevel, temp, rain, runoff, keep, down, acc0) {
    const nh = h.length / n, N = n * nh, px = nh / 768;
    const open = connectedToEdge(h, n, seaLevel);
    const minLake = Math.round(LAKE_MIN_AREA * px * px);
    // lakes rise over a slightly smoothed surface: shores follow the valley, not pixel noise
    const hs = blurred(h, n, Math.max(2, Math.round(4 * px)));

    // basins: connected filled cells (8 neighbours) deep enough somewhere
    const lab = new Int32Array(N).fill(-1);
    const basins = [];
    const stack = new Int32Array(N);
    for (let s = 0; s < N; s++) {
      if (lab[s] !== -1 || open[s] || hf[s] - h[s] <= BASIN_EPS) continue;
      const cells = [];
      let deepest = 0, top = 0;
      lab[s] = -2; stack[top++] = s;
      while (top > 0) {
        const i = stack[--top];
        cells.push(i);
        deepest = Math.max(deepest, hf[i] - h[i]);
        const x = i % n, y = (i / n) | 0;
        for (let k = 0; k < 8; k++) {
          const j = nbr(x, y, N8[k][0], N8[k][1], n, nh);
          if (j >= 0 && lab[j] === -1 && !open[j] && hf[j] - h[j] > BASIN_EPS) { lab[j] = -2; stack[top++] = j; }
        }
      }
      if (deepest < LAKE_MIN_DEPTH || cells.length < minLake) { for (const i of cells) lab[i] = -3; continue; }
      const b = basins.length;
      for (const i of cells) lab[i] = b;
      cells.sort((a, c) => hs[a] - hs[c]); // from the deepest point up
      const ecum = new Float64Array(cells.length);
      let e = 0;
      for (let k = 0; k < cells.length; k++) { const c = cells[k]; e += lakeLoss(temp[c], rain[c], runoff[c]); ecum[k] = e; }
      basins.push({ cells, ecum, inflow: 0, wet: 0, full: false });
    }
    for (let i = 0; i < N; i++) if (lab[i] < -1) lab[i] = -1;

    let acc = acc0, down2 = down, keep2 = keep;
    for (let pass = 0; pass < BALANCE_PASSES; pass++) {
      // inflow: runoff inside + water brought in from outside
      for (const B of basins) B.inflow = 0;
      for (let u = 0; u < N; u++) {
        const lu = lab[u];
        if (lu >= 0) basins[lu].inflow += runoff[u];
        const d = down2[u];
        if (d >= 0 && lab[d] >= 0 && lab[d] !== lu) basins[lab[d]].inflow += acc[u] * keep2[u];
      }
      // how far each lake rises
      for (const B of basins) {
        const { ecum, inflow } = B;
        // the lake rises level by level and stops at the first level whose total loss is
        // more than the inflow (in a wet climate the loss may even be negative)
        let lo = 0;
        while (lo < ecum.length && ecum[lo] <= inflow) lo++;
        // a flat floor floods all at once (cells of the same height are not split)
        while (lo > 0 && lo < ecum.length && hs[B.cells[lo]] <= hs[B.cells[lo - 1]] + 1e-9) lo++;
        B.wet = lo;
        B.full = lo === ecum.length;
      }
      // new flow: full lakes pass on what they do not evaporate; in closed basins water
      // runs down the real slopes to the lake (or to the bottom of a dry hollow) and stays
      down2 = Int32Array.from(down);
      keep2 = Float32Array.from(keep);
      for (let b = 0; b < basins.length; b++) {
        const B = basins[b];
        if (B.full) {
          const share = B.inflow > 0 ? Math.max(0, 1 - B.ecum[B.ecum.length - 1] / B.inflow) : 0;
          for (const i of B.cells) if (down[i] >= 0 && lab[down[i]] !== b) keep2[i] *= share;
          continue;
        }
        for (let k = 0; k < B.cells.length; k++) {
          const i = B.cells[k];
          if (k < B.wet) { down2[i] = -1; continue; }
          const x = i % n, y = (i / n) | 0;
          let best = -1, bestS = 0;
          for (let q = 0; q < 8; q++) {
            const j = nbr(x, y, N8[q][0], N8[q][1], n, nh);
            if (j < 0 || lab[j] !== b || h[j] >= h[i]) continue;
            const s = (h[i] - h[j]) / N8_DIST[q];
            if (s > bestS) { bestS = s; best = j; }
          }
          down2[i] = best;
        }
      }
      acc = accumulateTopo(down2, runoff, keep2);
    }

    // masks: lake water (fresh lakes spill, closed ones are salty) and salt flats
    const lake = new Float32Array(N), salty = new Uint8Array(N), saltFlat = new Uint8Array(N);
    const smallLake = new Uint8Array(N); // lakes under the minimum size: only the detailed view shows them
    let lakeCells = 0, saltCells = 0, closed = 0;
    for (const B of basins) {
      const wet = B.wet >= minLake || B.full ? B.wet : 0;
      for (let k = 0; k < wet; k++) { lake[B.cells[k]] = 1; if (!B.full) salty[B.cells[k]] = 1; }
      if (!wet) for (let k = 0; k < B.wet; k++) smallLake[B.cells[k]] = 1;
      lakeCells += wet;
      if (B.full || B.inflow <= 0) continue;
      closed++;
      // the lake of wet years: where SALT_FLAT_X times the inflow would reach
      let k = wet;
      for (; k < B.cells.length && B.ecum[k] <= B.inflow * SALT_FLAT_X; k++) {
        if (rain[B.cells[k]] < SALT_FLAT_RAIN) { saltFlat[B.cells[k]] = 1; saltCells++; }
      }
    }
    // smooth the ragged edge (a majority over a small disc), never over lake water
    const soft = blurred(saltFlat, n, Math.max(2, Math.round(3 * px)));
    for (let i = 0; i < N; i++) saltFlat[i] = soft[i] > 0.5 && !lake[i] && lab[i] >= 0 ? 1 : 0;
    dropSmallRegions(saltFlat, n, Math.max(4, Math.round(6 * px * px)));
    return { lake, salty, saltFlat, smallLake, acc, down: down2, stats: { basins: basins.length, closed, lakeCells, saltCells } };
  }

  // Transition belts between zones. On Earth a desert does not meet a dense forest:
  // between them lie savanna, steppe or shrubs; and lowland ice gives way to tundra
  // before the taiga. Forest cells within about `r` px of a desert become the open zone
  // that fits their climate; forest cells near lowland ice become tundra. The width of a
  // belt wanders with noise (0.45r..1.55r), so its edge is not the straight sides of the
  // diamonds a distance in cells draws.
  function addTransitions(ids, h, n, seaLevel, r, seed) {
    const N = ids.length, nh = N / n;
    const desert = new Uint8Array(N), ice = new Uint8Array(N);
    for (let i = 0; i < N; i++) {
      const id = ids[i];
      if (id === BIOME.HOT_DESERT || id === BIOME.COLD_DESERT) desert[i] = 1;
      // ice low down = polar ice cap (ice on high mountains already has rock and meadows around it)
      else if (id === BIOME.SNOW && (h[i] - seaLevel) / (1 - seaLevel + 1e-9) < 0.45) ice[i] = 1;
    }
    const rMax = Math.ceil(r * 1.55);
    const toDesert = bfsDistance(desert, n, rMax);
    const toIce = bfsDistance(ice, n, rMax);
    const sC = Math.max(1, Math.round(nh / (r * 2.5))), sF = Math.max(1, Math.round(nh / (r * 0.8)));
    for (let i = 0; i < N; i++) {
      const dI = toIce[i], dD = toDesert[i];
      if (dI <= 0 && dD <= 0) continue;
      const u = (i % n) / n, v = ((i / n) | 0) / nh;
      const reach = r * (0.45 + 0.8 * wfbm(u, v, sC, seed + 6101, 2) + 0.3 * wfbm(u, v, sF, seed + 6102, 2));
      const id = ids[i];
      const nearIce = dI > 0 && dI <= reach;
      const nearDesert = dD > 0 && dD <= reach;
      if (nearIce && (id === BIOME.TAIGA || id === BIOME.TEMPERATE_FOREST || id === BIOME.WET_TEMPERATE)) {
        ids[i] = BIOME.TUNDRA;
      } else if (nearDesert) {
        if (id === BIOME.RAINFOREST || id === BIOME.SEASONAL_FOREST) ids[i] = BIOME.SAVANNA;
        else if (id === BIOME.TEMPERATE_FOREST || id === BIOME.WET_TEMPERATE) ids[i] = BIOME.SHRUBLAND;
        else if (id === BIOME.TAIGA) ids[i] = BIOME.STEPPE;
      }
    }
  }

  // Volcanic island chains over hotspots (like Hawaii): a plate slides over a fixed plume,
  // so a line of islands forms, the youngest high and the older ones worn down, sinking
  // into seamounts. Placed only in open ocean, away from the coasts.
  function addIslandChains(h, n, seed, seaLevel) {
    const nh = h.length / n;
    const rng = mulberry32(seed + 4242);
    const chains = 3 + ((rng() * 4) | 0);
    for (let c = 0; c < chains; c++) {
      let u = rng(), v = 0.12 + rng() * 0.76;
      const dir = rng() * Math.PI * 2;
      const count = 4 + ((rng() * 6) | 0);
      const step = 0.018 + rng() * 0.016;           // v units between islands
      const r0 = 0.007 + rng() * 0.007;             // radius of the youngest island
      for (let k = 0; k < count; k++) {
        const age = k / Math.max(1, count - 1);     // 0 youngest .. 1 oldest
        const cx = wrapX(Math.round(u * n), n), cy = Math.round(v * (nh - 1));
        u += Math.cos(dir) * step / ASPECT + (rng() - 0.5) * 0.006;
        v += Math.sin(dir) * step + (rng() - 0.5) * 0.006;
        if (cy < 2 || cy > nh - 3) break;
        if (h[idx(cx, cy, n)] > seaLevel - 0.05) continue; // no islands on shelves or land
        const peak = seaLevel + (0.07 - 0.11 * age) * (0.7 + rng() * 0.6); // old ones drown
        const rad = r0 * (1 - 0.45 * age) * (0.8 + rng() * 0.5) * (nh - 1); // px
        const R = Math.ceil(rad * 2.2);
        for (let dy = -R; dy <= R; dy++) {
          const y = cy + dy;
          if (y < 0 || y >= nh) continue;
          for (let dx = -R; dx <= R; dx++) {
            const x = wrapX(cx + dx, n);
            const i = idx(x, y, n);
            // irregular outline: the distance is bent by noise
            const wob = 1 + 0.35 * (wfbm(x / n, y / (nh - 1), 40, seed + 4300 + c, 2, 0.5) - 0.5) * 2;
            const d = Math.hypot(dx, dy) / (rad * wob);
            const w = Math.exp(-d * d * 1.6);
            if (w < 0.01) continue;
            h[i] = Math.max(h[i], lerp(h[i], peak, w));
          }
        }
      }
    }
  }

  function dropSmallRegions(mask, n, minArea) {
    const nh = mask.length / n; // map height (n is the width)
    const seen = new Uint8Array(mask.length);
    const stack = new Int32Array(mask.length);
    const region = [];
    for (let s = 0; s < mask.length; s++) {
      if (!mask[s] || seen[s]) continue;
      let top = 0;
      stack[top++] = s;
      seen[s] = 1;
      region.length = 0;
      while (top > 0) {
        const i = stack[--top];
        region.push(i);
        const x = i % n, y = (i / n) | 0;
        for (let k = 0; k < 8; k++) {
          const j = nbr(x, y, N8[k][0], N8[k][1], n, nh);
          if (j >= 0 && mask[j] && !seen[j]) { seen[j] = 1; stack[top++] = j; }
        }
      }
      if (region.length < minArea) for (const i of region) mask[i] = 0;
    }
  }

  // Zone colours: told apart by lightness as well as hue, in families. Forests are the
  // darker greens (rainforest darkest, taiga bluish, temperate rainforest teal), open dry
  // land is light and warm (steppe yellow-green, savanna straw, deserts sand / grey-beige),
  // cold and high ground is greyish (tundra sage, rock brownish, meadows fresh light green).
  const ATLAS_BIOMES = {
    1: [218, 196, 144],  // hot desert: sand
    2: [192, 180, 160],  // cold desert / semi-arid: grey-beige
    3: [206, 186, 104],  // savanna: straw
    4: [50, 88, 82],     // taiga: dark blue-green
    5: [152, 166, 150],  // tundra: cool sage grey
    6: ATLAS.snow,       // snow and ice
    7: [178, 198, 122],  // steppe / grassland: light yellow-green
    8: [108, 152, 72],   // seasonal forest: yellow-green
    9: [72, 130, 74],    // temperate forest: mid green
    10: [26, 86, 56],    // rainforest: darkest green
    11: [42, 108, 98],   // temperate rainforest: teal
    12: [154, 156, 96],  // shrubland: olive
    13: [166, 190, 142], // alpine meadow: fresh light green
    14: [134, 122, 112], // bare rock: brownish grey
    15: [128, 148, 98],  // wetland: marsh olive (a bluish one read as a smeared river)
  };

  // Fewer zones (the default view): close zones share one colour, so the map reads at a
  // glance; the hover still names the exact zone. Each group is shown by its first id.
  const ZONE_GROUPS = [
    { key: 'forest', ids: [8, 9, 10, 11], c: [62, 118, 72] },     // forests
    { key: 'taiga', ids: [4], c: [52, 88, 80] },
    { key: 'grass', ids: [3, 7, 12], c: [188, 182, 116] },        // steppe, savanna, shrubs
    { key: 'desert', ids: [1, 2], c: [214, 194, 150] },
    { key: 'cold', ids: [5, 13], c: [158, 172, 150] },            // tundra, alpine meadows
    { key: 'rock', ids: [14], c: [134, 122, 112] },
    { key: 'snow', ids: [6], c: ATLAS.snow },
  ];
  const GROUP_COLORS = {};
  for (const g of ZONE_GROUPS) for (const id of g.ids) GROUP_COLORS[id] = g.c;
  let MORE_ZONES = false; // set by render() / redraw()
  let LAST_DRAW = null;    // drawMap arguments of the last map
  let LAST_CURRENTS = null; // drawCurrents arguments when the currents view is shown
  const zoneColors = () => (MORE_ZONES ? ATLAS_BIOMES : GROUP_COLORS);

  // Ragged borders: colours and heights are read from a point shifted by fine noise,
  // so every border becomes jagged and crisp (no blending, no smudging).
  // Amplitudes in px at size 768.
  const BORDER_JAG = 3;      // ~25 px features
  const BORDER_JAG_FINE = 1.6; // ~8 px features

  function smoothstep01(a, b, x) {
    const t = clamp((x - a) / (b - a), 0, 1);
    return t * t * (3 - 2 * t);
  }

  // Distance in px from every cell to the nearest land cell (4 neighbours, wraps east-west),
  // counted up to max; farther cells get max
  const SEA_FAR_FROM = 10, SEA_FAR_TO = 26; // px at 768: the shelf may reach this far
  const SEA_FAR_DEPTH = 0.26;               // open sea never shallower than this
  function distanceToLand(land, n, nh, max) {
    const N = n * nh;
    const dist = new Float32Array(N).fill(max);
    let q = [];
    for (let i = 0; i < N; i++) if (land[i]) { dist[i] = 0; q.push(i); }
    for (let d = 1; d < max && q.length; d++) {
      const next = [];
      for (const i of q) {
        const x = i % n, y = (i / n) | 0;
        const nb = [idx(wrapX(x - 1, n), y, n), idx(wrapX(x + 1, n), y, n),
          y > 0 ? i - n : -1, y < nh - 1 ? i + n : -1];
        for (const j of nb) if (j >= 0 && dist[j] > d) { dist[j] = d; next.push(j); }
      }
      q = next;
    }
    return dist;
  }

  // A copy of the zone ids with every wetland cell given a neighbouring zone, spreading in
  // from the edges of each wetland patch (they are bands a few px wide along rivers)
  function absorbWetlands(ids, n, nh) {
    const out = Int16Array.from(ids);
    for (let pass = 0; pass < 40; pass++) {
      let left = 0;
      const prev = Int16Array.from(out);
      for (let y = 0; y < nh; y++) {
        for (let x = 0; x < n; x++) {
          const i = idx(x, y, n);
          if (prev[i] !== 15) continue;
          const nb = [idx(wrapX(x - 1, n), y, n), idx(wrapX(x + 1, n), y, n),
            idx(x, Math.max(0, y - 1), n), idx(x, Math.min(nh - 1, y + 1), n)];
          let got = 0;
          for (const j of nb) if (prev[j] !== 15 && prev[j] !== 0) { got = prev[j]; break; }
          if (got) out[i] = got; else left++;
        }
      }
      if (!left) break;
    }
    return out;
  }

function drawMap(ctx, h, acc, temp, rain, biomeIds, n, seaLevel, riverThreshold, mode, desertStrength, lakes, seed, down) {
  const nh = h.length / n; // map height (n is the width)
  const img = ctx.createImageData(n, nh);
  const data = img.data;
  const N = n * nh;
  const px = nh / 768; // scale effects with map size

  // Sea = water below sea level that is connected to the map edge. Basins inside a
  // continent that dip below sea level are lakes, not sea (otherwise they got ocean
  // colours and a shelf glow inside lakes).
  const openSea = connectedToEdge(h, n, seaLevel);

  // Lakes from the water balance (balanceLakes, worked out in render)
  const lake = lakes ? Float32Array.from(lakes.lake) : new Float32Array(N);
  const salty = lakes ? lakes.salty : new Uint8Array(N);
  const saltFlat = lakes ? lakes.saltFlat : new Uint8Array(N);
  // inland water below sea level (only small seas drawn in the creative mode are left)
  for (let i = 0; i < N; i++) if (h[i] <= seaLevel && !openSea[i]) lake[i] = 1;
  // creative mode: drawn lakes and small drawn inland seas are always water
  if (SKETCH) {
    for (let i = 0; i < N; i++) {
      if (openSea[i]) continue;
      if (SKETCH.K[i] || (SKETCH.coreS[i] > 0.5 && h[i] <= seaLevel)) lake[i] = 1;
    }
  }
  window.TerrainMap.lastLake = lake; // for the hover tooltip and the point summary
  window.TerrainMap.lastSalty = salty; window.TerrainMap.lastSaltFlat = saltFlat;

  // Rivers: traced as smooth meandering lines (see rasterizeRivers), 0..1 coverage
  const river = rasterizeRivers(h, acc, down, n, seaLevel, riverThreshold, lake, openSea, seed);
  window.TerrainMap.lastRiver = river; // for the point summary (map-point.js)
  // for the detailed view (map-detail.js)
  Object.assign(window.TerrainMap, { lastOpenSea: openSea, lastRiverPaths: RIVER_PATHS, lastSeed: seed });

  // Fewer zones: wetlands are not a group of their own; they take the colour of the zone
  // around them (grown in from the neighbours). The hover still names them.
  if (!MORE_ZONES && mode !== 'height') biomeIds = absorbWetlands(biomeIds, n, nh);
  window.TerrainMap.lastDrawIds = biomeIds; // as coloured (map-detail.js)

  // Land mask and per-pixel base colour
  const land = new Float32Array(N);
  const R = new Float32Array(N), G = new Float32Array(N), B = new Float32Array(N);
  const snow = new Float32Array(N);
  for (let i = 0; i < N; i++) {
    if (openSea[i]) continue;
    land[i] = 1; // includes inland water, drawn as lake on top
    const c = mode === 'height' ? ATLAS.lowland : (zoneColors()[biomeIds[i]] || ATLAS.lowland);
    R[i] = c[0]; G[i] = c[1]; B[i] = c[2];
    if (mode !== 'height' && biomeIds[i] === 6) snow[i] = 1;
  }

  const snowSoft = blurred(snow, n, Math.max(1, Math.round(2 * px)));

  // Softened zone colours (land only, so coasts don't pull in black): borders between
  // zones get a narrow blend instead of a hard cut, zones themselves stay flat
  const ZONE_BLEND = 0.2; // little: a wide blend looked like water spilt on the colours
  const blendR = Math.max(1, Math.round(2 * px));
  const landSoft = blurred(land, n, blendR);
  const RS = blurred(R, n, blendR), GS = blurred(G, n, blendR), BS = blurred(B, n, blendR);
  const zones = mode !== 'height';

  // Heights for the elevation wash (smooth) and for the hillshade: a broad one that shows
  // ridges and valleys, plus the raw heights for fine detail
  const hc = blurred(h, n, 1);
  const hBroad = blurred(h, n, Math.max(1, Math.round(2 * px)));
  const zBroad = 9 / px, zFine = 5 / px; // vertical exaggeration (heights are tiny per px)

  // Coastline: land pixels that touch open sea (1) or a lake (2), 4 neighbours
  const coast = new Uint8Array(N);
  for (let y = 0; y < nh; y++) {
    for (let x = 0; x < n; x++) {
      const i = idx(x, y, n);
      if (!land[i] || lake[i]) continue;
      const nb = [idx(wrapX(x - 1, n), y, n), idx(wrapX(x + 1, n), y, n),
        idx(x, Math.max(0, y - 1), n), idx(x, Math.min(nh - 1, y + 1), n)];
      for (const j of nb) {
        if (!land[j]) { coast[i] = 1; break; }
        if (lake[j]) coast[i] = 2;
      }
    }
  }

  // Jitter offset per pixel: colour and height are taken from a nearby point,
  // which turns every border into a crisp jagged line
  const jx = new Int32Array(N);
  const jy = new Int32Array(N);
  const jag = BORDER_JAG * px, jagF = BORDER_JAG_FINE * px;
  for (let y = 0; y < nh; y++) {
    const v = y / (nh - 1);
    for (let x = 0; x < n; x++) {
      const i = idx(x, y, n);
      const u = x / n; // periodic east-west
      const ox = (wfbm(u, v, 30, seed + 9110, 2, 0.5) - 0.5) * 2 * jag
               + (wfbm(u, v, 95, seed + 9111, 1, 0.5) - 0.5) * 2 * jagF;
      const oy = (wfbm(u, v, 30, seed + 9120, 2, 0.5) - 0.5) * 2 * jag
               + (wfbm(u, v, 95, seed + 9121, 1, 0.5) - 0.5) * 2 * jagF;
      const sx = wrapX(Math.round(x + ox), n);
      const sy = clamp(Math.round(y + oy), 0, nh - 1);
      const j = idx(sx, sy, n);
      // land never pulls a colour from the sea (water may pull from land: depth 0)
      jx[i] = land[i] && !land[j] ? x : sx;
      jy[i] = land[i] && !land[j] ? y : sy;
    }
  }

  // Sea depth (follows the real seabed, so shelves are wide where the bottom is shallow
  // far out and absent off steep coasts); a light blur keeps band edges from speckling
  const hSea = blurred(h, n, Math.max(1, Math.round(2 * px)));
  // Shallows hug the coasts: the noisy seabed rose near the surface in the open ocean and
  // drew pale blots far from any land. Away from land (and islands) the sea is never
  // shallower than SEA_FAR_DEPTH; within the shelf width the real seabed shows.
  const landDist = distanceToLand(land, n, nh, Math.ceil(SEA_FAR_TO * px) + 1);
  const farDepth = (j) => SEA_FAR_DEPTH * smoothstep01(SEA_FAR_FROM * px, SEA_FAR_TO * px, landDist[j]);
  const farArr = new Float32Array(N);
  for (let i = 0; i < N; i++) farArr[i] = land[i] ? 0 : farDepth(i);
  window.TerrainMap.lastFarDepth = farArr; // the open sea is never shallower (map-detail.js)
  const seaDepth = (j) => (land[j] ? 0 : Math.max(farDepth(j), clamp((seaLevel - hSea[j]) / (seaLevel + 1e-9), 0, 1)));
  const shelf = new Float32Array(N); // 1 where the water is shallow
  for (let i = 0; i < N; i++) {
    if (!land[i] && seaDepth(i) < SHORE_SHALLOW_DEPTH) shelf[i] = 1;
  }
  // On land: how shallow the nearby water is (beaches on shallow coasts only),
  // and how close the water is
  const nearShelf = blurred(shelf, n, Math.max(1, Math.round(3 * px)));
  const nearWater = blurred(land, n, Math.max(1, Math.round(3 * px)));


  for (let y = 0; y < nh; y++) {
    for (let x = 0; x < n; x++) {
      const i = idx(x, y, n);
      let r, g, b;

      if (!land[i]) {
        // Ocean: stepped depth bands with jagged edges, a slight shade inside each band
        const depth = seaDepth(idx(jx[i], jy[i], n));
        const bands = ATLAS.depthBands;
        let k = 0;
        while (k < bands.length - 1 && depth > bands[k].to) k++;
        const from = k > 0 ? bands[k - 1].to : 0;
        const inBand = clamp((depth - from) / (bands[k].to - from), 0, 1);
        const c = bands[k].c, cn = bands[Math.min(k + 1, bands.length - 1)].c;
        const a = inBand * 0.18;
        r = lerp(c[0], cn[0], a); g = lerp(c[1], cn[1], a); b = lerp(c[2], cn[2], a);
      } else {
        // Colour from the jittered point: crisp, jagged borders
        const j = idx(jx[i], jy[i], n);
        r = R[j]; g = G[j]; b = B[j];
        if (zones && landSoft[j] > 0.01) {
          r = lerp(r, RS[j] / landSoft[j], ZONE_BLEND);
          g = lerp(g, GS[j] / landSoft[j], ZONE_BLEND);
          b = lerp(b, BS[j] / landSoft[j], ZONE_BLEND);
        }

        // Elevation: a smooth wash, darker with height (no terraces)
        const alt = clamp((hc[i] - seaLevel) / (1 - seaLevel + 1e-9), 0, 1);
        const wash = reliefWash(alt) * (1 - 0.75 * snowSoft[i]); // keep snow fields light
        r = lerp(r, ATLAS.ink[0], wash); g = lerp(g, ATLAS.ink[1], wash); b = lerp(b, ATLAS.ink[2], wash);

        // Hillshade, light from the north-west: broad ridges plus fine detail; 1 = flat
        const sh = 0.45 * shadeAt(hBroad, n, x, y, zBroad) + 0.55 * shadeAt(h, n, x, y, zFine);
        const shade = clamp(1 + (sh - 1) * 0.9, 0.58, 1.2);
        r *= shade; g *= shade; b *= shade;

        // Pale edge along shallow shores (beaches), inside the coastline
        const shoreK = (1 - smoothstep01(0.55, 0.95, nearWater[i])) * 0.4 * clamp(nearShelf[i] * 2.5, 0, 1);
        r = lerp(r, ATLAS.shore[0], shoreK); g = lerp(g, ATLAS.shore[1], shoreK); b = lerp(b, ATLAS.shore[2], shoreK);

        // Salt flats: pale, a little uneven
        if (saltFlat[i] && !lake[i]) {
          const a = 0.55 + 0.4 * wfbm((i % n) / n, ((i / n) | 0) / nh, 90, seed + 7717, 2);
          r = lerp(r, ATLAS.saltFlat[0], a); g = lerp(g, ATLAS.saltFlat[1], a); b = lerp(b, ATLAS.saltFlat[2], a);
        }

        // Rivers
        const rv = river[i] * 0.95 * (1 - lake[i]);
        if (rv > 0) {
          r = lerp(r, ATLAS.river[0], rv); g = lerp(g, ATLAS.river[1], rv); b = lerp(b, ATLAS.river[2], rv);
        }

        // Lakes: crisp edge, like the sea
        if (lake[i]) { const c = salty[i] ? ATLAS.saltLake : ATLAS.lake; r = c[0]; g = c[1]; b = c[2]; }

        // Coastline: a thin dark line on the land side (lighter around lakes)
        if (coast[i]) {
          const a = coast[i] === 1 ? 0.8 : 0.55;
          r = lerp(r, ATLAS.coast[0], a); g = lerp(g, ATLAS.coast[1], a); b = lerp(b, ATLAS.coast[2], a);
        }
      }

      const o = i * 4;
      data[o + 0] = clamp(r, 0, 255) | 0;
      data[o + 1] = clamp(g, 0, 255) | 0;
      data[o + 2] = clamp(b, 0, 255) | 0;
      data[o + 3] = 255;
    }
  }

  ctx.putImageData(img, 0, 0);
}

  
  function debugBiomeStats(h, temp, rain, n, seaLevel, desertStrength) {
  const ds = clamp(desertStrength ?? 0.35, 0, 1);
  const k = ds * ds;
  const desertCut = 0.18 + 0.18 * k;
  const steppeCut = 0.36 + 0.12 * k;

  let land = 0, desert = 0, steppe = 0, forest = 0, snow = 0;
  let rMin =  1e9, rMax = -1e9, rSum = 0;

  for (let i = 0; i < h.length; i++) {
    if (h[i] <= seaLevel) continue;
    land++;

    const alt = (h[i] - seaLevel) / (1 - seaLevel + 1e-9);
    const t = temp[i];
    const r = rain[i];

    rMin = Math.min(rMin, r);
    rMax = Math.max(rMax, r);
    rSum += r;

    if (t < 0.14 || alt > 0.88) { snow++; continue; }
    if (t < 0.28) { /* tundra/taiga */ continue; }

    if (r < desertCut) desert++;
    else if (r < steppeCut) steppe++;
    else if (r < 0.65) forest++;
  }

  const rAvg = land ? (rSum / land) : 0;
  console.log('[BiomeStats] ds=', ds.toFixed(2),
    'desertCut=', desertCut.toFixed(3),
    'steppeCut=', steppeCut.toFixed(3),
    'rain(min/avg/max)=', rMin.toFixed(3), rAvg.toFixed(3), rMax.toFixed(3),
    'land=', land,
    'desert%=', land ? (100*desert/land).toFixed(1) : '0',
    'steppe%=', land ? (100*steppe/land).toFixed(1) : '0',
    'forest%=', land ? (100*forest/land).toFixed(1) : '0',
    'snow%=', land ? (100*snow/land).toFixed(1) : '0'
  );
}


function drawWindDebug(ctx, wind, n, nh) {
  ctx.clearRect(0, 0, n, nh);

  // лёгкая сетка линий
  ctx.fillStyle = '#0b1020';
  ctx.fillRect(0, 0, n, nh);

  const stepPx = Math.max(14, (nh / 48) | 0);
  ctx.strokeStyle = 'rgba(120, 255, 160, 0.65)';
  ctx.lineWidth = 1;

  for (let y = stepPx; y < nh; y += stepPx) {
    for (let x = stepPx; x < n; x += stepPx) {
      const u = x / n; // periodic east-west
      const v = y / (nh - 1);
      const w = sampleWindBilinear(wind, u, v);

      // speed 0.05..1.4: calm belts get short strokes
      const len = 4 + 22 * w.spd / 1.4;
      const x2 = x + w.vx * len;
      const y2 = y + w.vy * len;

      ctx.beginPath();
      ctx.moveTo(x, y);
      ctx.lineTo(x2, y2);
      ctx.stroke();
    }
  }
}


// The currents view: the map dimmed, the sea tinted by its temperature anomaly (warm red,
// cold blue) and streamlines with arrowheads along the currents (longer = faster)
function drawCurrents(ctx, o, h, n, seaLevel, seed) {
  const nh = h.length / n;
  const px = nh / 768;
  const img = ctx.getImageData(0, 0, n, nh);
  const d = img.data;
  const sample = (f, u, v) => window.TerrainMap._oceanSample(o, f, u, v);
  for (let y = 0; y < nh; y++) {
    const v = (y + 0.5) / nh;
    for (let x = 0; x < n; x++) {
      const i = y * n + x, k = i * 4;
      if (h[i] > seaLevel) { // land: faded towards the night colour
        d[k] = d[k] * 0.45 + 14; d[k + 1] = d[k + 1] * 0.45 + 16; d[k + 2] = d[k + 2] * 0.45 + 26;
        continue;
      }
      const a = sample(o.A, (x + 0.5) / n, v) / 0.09; // ~ -1 .. 1
      const s = Math.min(1, Math.abs(a)) * 0.65;
      const c = a > 0 ? [214, 86, 62] : [64, 140, 226];
      d[k] = d[k] * (1 - s) + c[0] * s; d[k + 1] = d[k + 1] * (1 - s) + c[1] * s; d[k + 2] = d[k + 2] * (1 - s) + c[2] * s;
    }
  }
  ctx.putImageData(img, 0, 0);

  // streamlines from a jittered grid
  const rnd = mulberry32(seed ^ 0x5eed);
  const step = Math.max(12, Math.round(22 * px));
  const sea = (x, y) => {
    const gx = clamp(Math.floor(((x % n) + n) % n / n * o.g), 0, o.g - 1);
    const gy = clamp(Math.floor(y / nh * o.gh), 0, o.gh - 1);
    return o.sea[gy * o.g + gx];
  };
  const vel = (x, y) => {
    const u = x / n, v = y / nh;
    return [sample(o.ux, u, v), sample(o.uy, u, v)];
  };
  ctx.lineCap = 'round'; ctx.lineJoin = 'round';
  ctx.strokeStyle = 'rgba(244, 238, 222, 0.82)';
  ctx.fillStyle = 'rgba(244, 238, 222, 0.82)';
  ctx.lineWidth = Math.max(1, 1.1 * px);
  for (let y0 = step / 2; y0 < nh; y0 += step) {
    for (let x0 = step / 2; x0 < n; x0 += step) {
      let x = x0 + (rnd() - 0.5) * step * 0.8, y = y0 + (rnd() - 0.5) * step * 0.8;
      if (!sea(x, y)) continue;
      const [vx0, vy0] = vel(x, y);
      const s0 = Math.hypot(vx0, vy0);
      if (s0 < 0.04) continue;
      // length grows with speed, like a short exposure of drifting floats
      const len = Math.min(3.2, 0.6 + 2.2 * Math.sqrt(s0)) * step * 0.55;
      const pts = [[x, y]];
      let done = 0;
      const ds = Math.max(1.5, 2.5 * px);
      while (done < len) {
        const [vx, vy] = vel(x, y);
        const s = Math.hypot(vx, vy);
        if (s < 0.02) break;
        x += vx / s * ds; y += vy / s * ds;
        if (y < 0 || y >= nh || !sea(x, y)) break;
        pts.push([x, y]); done += ds;
      }
      if (pts.length < 3) continue;
      ctx.globalAlpha = clamp(0.35 + s0, 0.35, 1);
      ctx.beginPath();
      ctx.moveTo(pts[0][0], pts[0][1]);
      for (let k = 1; k < pts.length; k++) ctx.lineTo(pts[k][0], pts[k][1]);
      ctx.stroke();
      // arrowhead
      const [ex, ey] = pts[pts.length - 1], [bx, by] = pts[pts.length - 3];
      const ang = Math.atan2(ey - by, ex - bx), ah = Math.max(3, 3.5 * px) * (1 + 0.4 * Math.min(1, s0));
      ctx.beginPath();
      ctx.moveTo(ex + Math.cos(ang) * ah * 0.6, ey + Math.sin(ang) * ah * 0.6);
      ctx.lineTo(ex + Math.cos(ang + 2.5) * ah, ey + Math.sin(ang + 2.5) * ah);
      ctx.lineTo(ex + Math.cos(ang - 2.5) * ah, ey + Math.sin(ang - 2.5) * ah);
      ctx.closePath();
      ctx.fill();
    }
  }
  ctx.globalAlpha = 1;
}
// Biome ids (colours in ATLAS_BIOMES, names in i18n.js as biome.<id>)
const BIOME = {
  OCEAN: 0, HOT_DESERT: 1, COLD_DESERT: 2, SAVANNA: 3, TAIGA: 4, TUNDRA: 5, SNOW: 6,
  STEPPE: 7, SEASONAL_FOREST: 8, TEMPERATE_FOREST: 9, RAINFOREST: 10, WET_TEMPERATE: 11,
  SHRUBLAND: 12, ALPINE: 13, ROCK: 14, WETLAND: 15,
};

// Altitudinal zonation: a mountain rising above its surroundings is wetter than the
// plain around it (more orographic rain, less evaporation in cool air), so its slopes
// get belts: desert -> steppe/shrubs -> forest -> alpine meadows -> rock -> snow.
// Driven by height above the regional average (not absolute height), so wide high
// plateaus can stay dry, like Tibet or the Altiplano.
const MOUNTAIN_WET = 0.55;  // extra effective moisture on a strongly raised slope
const RISE_FULL = 0.22;     // height above the surroundings (share of land range) for full effect
const ZONE_WARP = 14;        // the rain for choosing zones is read up to ~this/3 px aside (at 768)

// slope: height difference to neighbours (height units per pixel at 768)
// wet: the cell is on a big, slow river or by a lake (flat, lots of water)
// rise: height above the regional average, as a share of the land height range
function biomeId(height, seaLevel, temp, rain, desertStrength, slope, wet, rise) {
  if (height <= seaLevel) return BIOME.OCEAN;

  const alt = (height - seaLevel) / (1 - seaLevel + 1e-9);
  const ds = clamp(desertStrength ?? 0.35, 0, 1);
  const k = ds * ds;

  const desertCut = 0.18 + 0.18 * k;
  const steppeCut = 0.36 + 0.12 * k;
  const shrubCut = steppeCut + 0.10;

  if (temp < 0.12 || alt > 0.86) return BIOME.SNOW;

  // effective moisture: rain plus the mountain bonus
  const t = clamp((rise || 0) / RISE_FULL, 0, 1);
  const moist = rain + MOUNTAIN_WET * t * t * (3 - 2 * t);

  // high mountains: bare rock on steep or dry slopes, meadows elsewhere
  if (alt > 0.68 || (alt > 0.45 && slope > 0.03)) return BIOME.ROCK;
  if (alt > 0.5) return moist < 0.3 ? BIOME.ROCK : BIOME.ALPINE;

  if (wet && temp > 0.25 && rain > 0.3) return BIOME.WETLAND;

  if (temp < 0.2) return BIOME.TUNDRA;
  if (temp < 0.34) return moist < 0.28 ? BIOME.TUNDRA : BIOME.TAIGA;

  const hot = temp > 0.56; // ~35 deg on lowland with the linear Earth curve
  if (moist < desertCut) return hot ? BIOME.HOT_DESERT : BIOME.COLD_DESERT;
  if (moist < steppeCut) return hot ? BIOME.SAVANNA : BIOME.STEPPE;
  if (moist < shrubCut) return temp > 0.45 ? BIOME.SHRUBLAND : BIOME.STEPPE;
  if (temp < 0.42) return BIOME.TAIGA;
  if (moist < 0.68) return hot ? BIOME.SEASONAL_FOREST : BIOME.TEMPERATE_FOREST;
  return hot ? BIOME.RAINFOREST : BIOME.WET_TEMPERATE;
}

function smoothBiomeIds(ids, h, n, seaLevel, iterations) {
  const nh = h.length / n; // map height (n is the width)
  const out = new Int16Array(ids.length);
  const counts = new Int16Array(32); // хватит на небольшую палитру

  for (let it = 0; it < iterations; it++) {
    out.set(ids);

    for (let y = 1; y < nh - 1; y++) {
      for (let x = 0; x < n; x++) {          // every column: east-west wraps
        const i = idx(x, y, n);
        if (h[i] <= seaLevel) continue; // океан не трогаем

        counts.fill(0);

        // текущий + 8 соседей
        for (let k = 0; k < 8; k++) {
          const j = nbr(x, y, N8[k][0], N8[k][1], n, nh);
          const id = ids[j];
          if (id > 0) counts[id]++;
        }
        const self = ids[i];
        if (self > 0) counts[self]++;

        // найти победителя
        let bestId = self;
        let best = -1;
        for (let id = 1; id < counts.length; id++) {
          if (counts[id] > best) { best = counts[id]; bestId = id; }
        }

        // меняем только если реально “большинство”, чтобы не смазывать границы
        if (best >= 6) out[i] = bestId; // 6 из 9
      }
    }

    ids.set(out);
  }
}



  // -------------------- Public API --------------------


  // -------------------- Creative mode: the reader's sketch --------------------
  // opts.sketch = { w, h, data, heights, freedom, onlyMine }: a small grid (w x h, the world 2:1, wraps
  // east-west) with 0 = free (the generator decides), 1 = sea, 2 = land, 3 = lake (land with
  // a lake on it). The sketch is laid over the base heights once, before the land is shaped,
  // so erosion and the coasts may still move the line a little (wanted: it looks natural).
  //   freedom 0..1: how far the generator may move the drawn coasts (a wider soft edge,
  //                 a stronger bend of the line, a weaker pull of the heights)
  //   onlyMine:     what is not drawn is sea (no random continents)
  // At the end only big losses are put back: a drawn isthmus cut by the sea, a drawn sea
  // filled up. Drawn lakes are always water (outside the lake budget).
  let SKETCH = null; // the sketch on the map grid for the current render, or null

  function sketchGrid(sk, n, nh, seed) {
    const W = sk.w | 0, H = sk.h | 0, data = sk.data;
    if (!W || !H || !data || data.length !== W * H) return null;
    const freedom = clamp(Number(sk.freedom) || 0, 0, 1);
    const N = n * nh;
    const L = new Float32Array(N), S = new Float32Array(N), K = new Float32Array(N);
    const O = sk.onlyMine ? new Float32Array(N) : null; // the empty places under "only mine"
    const cL = new Float32Array(N), cS = new Float32Array(N);
    const code = (v) => (v === 0 && sk.onlyMine ? 1 : v);
    // the drawn line is bent by a smooth noise, more with more freedom
    const amp = 0.008 + 0.04 * freedom; // in v units
    const bw = (n >> 2) + 1;
    const bend = new Float32Array(bw * ((nh >> 2) + 1)), bend2 = new Float32Array(bend.length);
    let any = false;
    for (let y = 0; y < nh; y++) {
      const v0 = y / (nh - 1);
      for (let x = 0; x < n; x++) {
        const u0 = x / n;
        const i = y * n + x;
        // straight sample (for the safeguard at the end)
        const sx0 = wrapX(Math.floor(u0 * W), W), sy0 = clamp(Math.floor(v0 * H), 0, H - 1);
        const c0 = code(data[sy0 * W + sx0]);
        cL[i] = c0 >= 2 ? 1 : 0;
        cS[i] = c0 === 1 ? 1 : 0;
        // bent sample; the bend is smooth, so it is worked out once per 4 x 4 block
        if ((x & 3) === 0 && (y & 3) === 0) {
          const bu = (x + 2) / n, bv = Math.min(1, (y + 2) / (nh - 1));
          bend[(y >> 2) * bw + (x >> 2)] = (wfbm(bu, bv, 5, seed + 4401, 3) - 0.5) * 2 * amp / ASPECT + (wfbm(bu, bv, 16, seed + 4403, 2) - 0.5) * amp * 0.8 / ASPECT;
          bend2[(y >> 2) * bw + (x >> 2)] = (wfbm(bu, bv, 5, seed + 4402, 3) - 0.5) * 2 * amp + (wfbm(bu, bv, 16, seed + 4404, 2) - 0.5) * amp * 0.8;
        }
        const du = bend[(y >> 2) * bw + (x >> 2)];
        const dv = bend2[(y >> 2) * bw + (x >> 2)];
        const sx = wrapX(Math.floor((u0 + du) * W), W), sy = clamp(Math.floor((v0 + dv) * H), 0, H - 1);
        const c = code(data[sy * W + sx]);
        if (c) any = true;
        L[i] = c >= 2 ? 1 : 0;
        S[i] = c === 1 ? 1 : 0;
        if (O && data[sy * W + sx] === 0) O[i] = 1;
        K[i] = data[sy0 * W + sx0] === 3 ? 1 : 0; // lakes are not bent: they stay where drawn
      }
    }
    // the reader's own heights (-1..1 on the sketch grid), smoothly stretched over the map
    let Hm = null;
    if (sk.heights && sk.heights.length === W * H) {
      Hm = new Float32Array(N);
      let raised = false;
      for (let y = 0; y < nh; y++) {
        const gy = clamp(y / (nh - 1) * H - 0.5, 0, H - 1);
        const y0 = Math.floor(gy), y1 = Math.min(H - 1, y0 + 1), fy = gy - y0;
        for (let x = 0; x < n; x++) {
          const gx = x / n * W - 0.5;
          const x0 = Math.floor(gx), fx = gx - x0;
          const a = wrapX(x0, W), b = wrapX(x0 + 1, W);
          const v = (sk.heights[y0 * W + a] * (1 - fx) + sk.heights[y0 * W + b] * fx) * (1 - fy)
            + (sk.heights[y1 * W + a] * (1 - fx) + sk.heights[y1 * W + b] * fx) * fy;
          Hm[y * n + x] = v;
          if (v) raised = true;
        }
      }
      if (raised) any = true; else Hm = null;
    }
    if (!any) return null;
    const px = n / 1280;
    const r = Math.max(2, Math.round((6 + 16 * freedom) * px)); // the soft edge: room for a ragged coast
    const rc = Math.max(2, Math.round(6 * px));                 // core = the drawn shape shrunk a little
    // thin strokes keep their strength (a blur alone would melt a narrow isthmus into the sea)
    const bL = blurred(L, n, r), bS = blurred(S, n, r);
    for (let i = 0; i < N; i++) { bL[i] = Math.max(bL[i], L[i] * 0.75); bS[i] = Math.max(bS[i], S[i] * 0.75); }
    return { freedom, L: bL, S: bS, K, Hm, O: O ? blurred(O, n, r) : null, coreL: blurred(cL, n, rc), coreS: blurred(cS, n, rc) };
  }

  // pull the base heights towards the sketch (before shapeLand)
  function applySketch(h, n, seed, seaLevel, g) {
    const nh = h.length / n;
    const k = 1 - 0.65 * g.freedom;
    const jag = 0.7 + 0.8 * g.freedom; // how ragged the coast is: bays, capes, inlets
    for (let y = 0; y < nh; y++) {
      const v = y / (nh - 1);
      for (let x = 0; x < n; x++) {
        const i = y * n + x;
        if (g.L[i] <= 0 && g.S[i] <= 0) continue;
        const u = x / n;
        // near the drawn coast the line is roughened at three scales, like the coasts of
        // the generated continents; the push fades out towards the inside of the shapes,
        // so it never punches holes into the drawn land or sea
        const fl = 1 - (2 * g.L[i] - 1) ** 2, fs = 1 - (2 * g.S[i] - 1) ** 2;
        let off = 0;
        if (fl > 0.01 || fs > 0.01) {
          off = ((wfbm(u, v, 9, seed + 4420, 4) - 0.5) * 1.6 + (wfbm(u, v, 24, seed + 4421, 3) - 0.5) * 1.0
            + (wfbm(u, v, 60, seed + 4422, 2) - 0.5) * 0.6) * jag;
        }
        const wl = smoothstep(clamp(g.L[i] + off * fl, 0, 1)) * k;
        let ws = smoothstep(clamp(g.S[i] - off * fs, 0, 1)) * k;
        // "only mine": the empty places are sea at full strength, whatever the freedom
        if (g.O) ws = Math.max(ws, smoothstep(clamp(g.O[i] - off * fs, 0, 1)));
        if (wl <= 0 && ws <= 0) continue;
        const d = wfbm(u, v, 10, seed + 4410, 3); // ~0.25..0.75: the drawn land is not one flat height
        const landT = Math.max(h[i], seaLevel + 0.03 + 0.3 * Math.max(0, d - 0.25));
        const seaT = Math.min(h[i], seaLevel - 0.04 - 0.3 * Math.max(0, d - 0.25));
        h[i] = clamp(h[i] + (landT - h[i]) * wl + (seaT - h[i]) * ws, 0, 1);
      }
    }
  }

  // the reader's own heights, added after the mountains and before erosion: raised ground in
  // the sea becomes an island, lowered ground at the coast becomes sea, a lowered hollow inland
  // a basin (a lake if it is deep and wet enough), raised land gets cold and snowy peaks
  const USER_UP = 0.4, USER_DOWN = 0.3;
  function applySketchHeights(h, n, seed, g) {
    const nh = h.length / n;
    for (let y = 0; y < nh; y++) {
      const v = y / (nh - 1);
      for (let x = 0; x < n; x++) {
        const i = y * n + x;
        const hv = g.Hm[i];
        if (!hv) continue;
        // a little texture, so a raised patch is not one smooth dome
        const tex = 0.7 + 0.6 * wfbm(x / n, v, 14, seed + 4430, 3);
        h[i] = clamp(h[i] + hv * (hv > 0 ? USER_UP : USER_DOWN) * tex, 0, 1);
      }
    }
  }

  // after erosion: put back only what erosion and the coast shaping took from the core of
  // the drawn shapes (a cut isthmus, a filled sea). What the sketch itself made ragged
  // (land or sea already before erosion, see SKETCH.before) is left as it is.
  function sketchSafeguard(h, n, seaLevel, g) {
    if (g.freedom >= 0.85 || !g.before) return;
    for (let i = 0; i < h.length; i++) {
      if (g.coreL[i] > 0.97 && g.before[i] && h[i] <= seaLevel) h[i] = seaLevel + 0.004;
      else if (g.coreS[i] > 0.97 && !g.before[i] && h[i] > seaLevel) h[i] = seaLevel - 0.01;
    }
  }

  // drawn lakes: every patch becomes a hollow a little below its rim, so rivers run into it
  function carveSketchLakes(h, n, seaLevel, g) {
    const nh = h.length / n, N = h.length;
    const seen = new Uint8Array(N);
    const queue = new Int32Array(N);
    for (let s = 0; s < N; s++) {
      if (!g.K[s] || seen[s]) continue;
      let qh = 0, qt = 0, rim = Infinity;
      seen[s] = 1;
      queue[qt++] = s;
      while (qh < qt) {
        const i = queue[qh++];
        const x = i % n, y = (i / n) | 0;
        for (const [dx, dy] of [[-1, 0], [1, 0], [0, -1], [0, 1]]) {
          const j = nbr(x, y, dx, dy, n, nh);
          if (j < 0) continue;
          if (g.K[j]) { if (!seen[j]) { seen[j] = 1; queue[qt++] = j; } } else rim = Math.min(rim, h[j]);
        }
      }
      const surface = Math.max(seaLevel + 0.003, (Number.isFinite(rim) ? rim : seaLevel + 0.02) - 0.004);
      for (let k = 0; k < qt; k++) {
        const i = queue[k];
        h[i] = Math.max(seaLevel + 0.002, Math.min(h[i], surface - 0.002 - 0.003 * hash2i(i % n, (i / n) | 0, 77)));
      }
    }
  }
  function render(opts) {
    const canvas = opts.canvas;
    if (!canvas) throw new Error('TerrainMap.render: canvas is required');

    // The world is twice as wide as it is high (like a map of a planet): size = width
    const n = opts.size || 1280;
    const nh = n >> 1;
    ASPECT = n / nh;
    // the planet (prototype): Earth when not given
    const pl = opts.planet || {};
    PLANET = {
      tilt: clamp(Number(pl.tilt ?? EARTH.tilt), 0, 90),
      flux: clamp(Number(pl.flux ?? 1), 0.05, 20),
      cells: [1, 3, 5].includes(pl.cells) ? pl.cells : 3,
      locked: !!pl.locked,
      atmo: ATMO[pl.atmo] ? pl.atmo : 'earth',
      ecc: clamp(Number(pl.ecc ?? EARTH.ecc), 0, 0.9),
    };
    LAT_TEMP = isEarth(PLANET) ? null : PLANET.locked ? buildLockedTemp(PLANET) : buildLatTemp(PLANET);
    const seed = (opts.seed ?? 1337) | 0;
    const seaLevel = clamp(opts.seaLevel ?? 0.50, 0.05, 0.95);
    const riverThreshold = opts.riverThreshold ?? 600;

    const continentsMin = opts.continentsMin ?? 2;
    const continentsMax = opts.continentsMax ?? 6;

    const platesCount = clamp((opts.plates ?? 16) | 0, 4, 40);
    const windDir = (opts.windDir ?? 'W'); // 'W','E','N','S'

    canvas.width = n;
    canvas.height = nh;
    const ctx = canvas.getContext('2d', { alpha: false });

    // 1) Base height from continents
    let h = buildHeightmap(n, nh, seed, continentsMin, continentsMax);
    // 1b) Creative mode: the reader's sketch of seas, lands and lakes
    SKETCH = opts.sketch ? sketchGrid(opts.sketch, n, nh, seed) : null;
    if (SKETCH) applySketch(h, n, seed, seaLevel, SKETCH);

    // 2) Land relief: lowlands, plateaus and hills instead of one dome per continent
    shapeLand(h, n, seed, seaLevel);
    // 2b) Volcanic island chains in the open ocean
    addIslandChains(h, n, seed, seaLevel);

    // 3) Mountains, rifts and island arcs along plate edges
    const plates = generatePlates(seed, platesCount);
    const plateFields = computePlateFields(n, nh, plates, seed);
    assignPlateTypes(plates, plateFields, h, seaLevel);
    const uplift = buildUpliftMap(n, plates, plateFields, seed);
	const mountainsStrength = clamp(opts.mountainsStrength ?? 0.18, 0, 0.6);

	for (let i = 0; i < h.length; i++) {
	  // full strength on land, weaker at sea (island arcs, mid-ocean ridges)
	  const m = clamp((h[i] - seaLevel + 0.04) / 0.08, 0, 1);
	  const factor = MOUNTAINS_AT_SEA + (1 - MOUNTAINS_AT_SEA) * m * m * (3 - 2 * m);
	  h[i] = clamp(h[i] + uplift[i] * mountainsStrength * MOUNTAINS_SCALE * factor, 0, 1);
	}

    // 4) Erosion (light) after tectonics
    if (SKETCH && SKETCH.O) { // "only mine": no volcanic chains or island arcs in the empty sea
      for (let i = 0; i < h.length; i++) if (SKETCH.O[i] > 0.95 && h[i] > seaLevel) h[i] = seaLevel - 0.02;
    }
    if (SKETCH && SKETCH.Hm) applySketchHeights(h, n, seed, SKETCH); // the reader's own relief
    if (SKETCH) { // land and sea as the sketch left them, for the safeguard after erosion
      SKETCH.before = new Uint8Array(h.length);
      for (let i = 0; i < h.length; i++) SKETCH.before[i] = h[i] > seaLevel ? 1 : 0;
    }
    streamErodeHalf(h, n, seaLevel, STREAM_ERODE_PASSES, STREAM_ERODE_K);
    thermalErode(h, n, 7, 0.017);
    shapeCoasts(h, n, seed, seaLevel);
    // 4b) Inland basins below sea level (not joined to the ocean) would all count as sea
    // in the climate and the zones. They become hollows just above the sea for all the
    // sums; the water balance (balanceLakes) decides whether they hold a lake, and their
    // real depth below the sea is kept for the point summary (a dry one = a Death Valley).
    if (SKETCH) sketchSafeguard(h, n, seaLevel, SKETCH);
    const belowSea = new Float32Array(h.length); // height units below the sea, 0 elsewhere
    {
      const open = connectedToEdge(h, n, seaLevel);
      for (let i = 0; i < h.length; i++) {
        // a small sea the reader drew inside a continent stays water (drawMap makes it a lake)
        if (h[i] <= seaLevel && !open[i] && !(SKETCH && SKETCH.coreS[i] > 0.5)) {
          // the old shape squeezed to a gentle slope (exact flats make the water flow slow
          // to compute), high enough that rivers do not cut it below the sea
          belowSea[i] = seaLevel - h[i];
          h[i] = seaLevel + Math.max(0.006, 0.012 + (h[i] - seaLevel) * 0.25);
        }
      }
    }

    if (SKETCH) carveSketchLakes(h, n, seaLevel, SKETCH);

    // 5) Climate (before hydrology: river flow depends on rain)
    const temp = computeTemperature(h, n, seaLevel, seed);
    const windGrid = buildWindField(Math.max(64, Math.min(128, (nh / 6) | 0)), seed);
    // 5b) Ocean currents from the wind and the shape of the seas; their heat goes into temp
    const ocean = opts.currents === false ? null : buildOcean(h, n, seaLevel, temp, windGrid);
    if (ocean) applyOcean(temp, h, n, seaLevel, ocean);
	const desertStrength = clamp(opts.desertStrength ?? 0.35, 0, 1);


    // Absolute 0..1 index, no per-map min/max stretch (it used to amplify tiny differences)
    const rain = computeRain(h, n, seaLevel, temp, windGrid, desertStrength, ocean);

    // 6) Hydrology: fill depressions (with a tiny slope), D8 flow, rain-weighted accumulation
    const { filled: hf, order: flowOrder } = fillDepressions(h, n, seaLevel);
    const down = computeFlowDir(hf, n, seed); // rivers wander in curves (see computeFlowDir)
    // Rivers are fed only where it rains more than in a desert (the same line as the
    // desert zone), and lose water on their way through dry land (evaporation, seepage):
    // a big river from wet mountains still crosses a desert, but no river starts in one.
    const ds2 = desertStrength * desertStrength;
    const dryCut = 0.18 + 0.18 * ds2, semiCut = 0.36 + 0.12 * ds2; // as in biomeId
    const runoff = new Float32Array(n * nh);
    const keep = new Float32Array(n * nh);
    const lossPx = RIVER_DRY_LOSS / (nh / 768); // per px: the same loss per km on any size
    for (let i = 0; i < runoff.length; i++) {
      if (h[i] <= seaLevel) { keep[i] = 1; continue; }
      runoff[i] = RUNOFF_WET * Math.max(0, rain[i] - dryCut);
      keep[i] = 1 - lossPx * clamp((semiCut - rain[i]) / semiCut, 0, 1);
    }
    const acc0 = computeFlowAccum(down, flowOrder, runoff, keep);
    // 6b) Lakes by water balance: closed basins keep their water (the flow is redone)
    const lakes = balanceLakes(h, hf, n, seaLevel, temp, rain, runoff, keep, down, acc0);
    const acc = lakes.acc;
    window.TerrainMap.lastLakeStats = lakes.stats;
    window.TerrainMap.lastBelowSea = belowSea;
    window.TerrainMap.lastSmallLake = lakes.smallLake;

	debugBiomeStats(h, temp, rain, n, seaLevel, desertStrength);

    // 7) Draw	
	const mode = ['height', 'wind', 'currents'].includes(opts.mode) ? opts.mode : 'biomes';

	if (mode === 'wind') {
	  LAST_DRAW = null;
	  drawWindDebug(ctx, windGrid, n, nh);
	  return;
	}
	
	const biomeIds = new Int16Array(n * nh);
	const slopeScale = nh / 768;
	// wetlands: along rivers on flat ground (was flow > 2x threshold and slope < 0.004,
	// which almost never happened: 0.0% of land on 5 test seeds)
	const wetFlow = Math.max(150, riverThreshold);
	// a floodplain is a band a few px wide around the river (a 1 px strip was erased by
	// the zone smoothing below)
	const bigRiver = new Float32Array(n * nh);
	for (let i = 0; i < bigRiver.length; i++) if (h[i] > seaLevel && acc[i] > wetFlow) bigRiver[i] = 1;
	const nearRiver = blurred(bigRiver, n, Math.max(2, Math.round(3 * slopeScale)));
	// regional average height (sea counts as sea level) for the mountain moisture bonus
	const hFloor = new Float32Array(n * nh);
	for (let i = 0; i < hFloor.length; i++) hFloor[i] = Math.max(h[i], seaLevel);
	const hRegion = blurred(hFloor, n, Math.max(4, Math.round(32 * slopeScale)));
	const zoneBendS = Math.max(1, Math.round(nh / 20)), zoneWarp = ZONE_WARP * slopeScale;
	const landRange = 1 - seaLevel + 1e-9;
	for (let y = 0; y < nh; y++) {
	  for (let x = 0; x < n; x++) {
	    const i = idx(x, y, n);
	    const xm = wrapX(x - 1, n), xp = wrapX(x + 1, n); // east-west wraps
	    const ym = Math.max(0, y - 1), yp = Math.min(nh - 1, y + 1);
	    const slope = Math.hypot(h[idx(xp, y, n)] - h[idx(xm, y, n)], h[idx(x, yp, n)] - h[idx(x, ym, n)]) * 0.5 * slopeScale;
	    const wet = nearRiver[i] > 0.05 && slope < 0.012;
	    const rise = (h[i] - hRegion[i]) / landRange;
	    // the rain fronts follow the wind belts and the coarse wind grid: long straight
	    // lines. For choosing the zone the rain is read a few px aside (a smooth noisy
	    // shift), which bends them; rivers and the climate keep the real rain
	    const wx = (wfbm(x / n, y / nh, zoneBendS, seed + 6201, 2) - 0.5) * 2 * zoneWarp;
	    const wy = (wfbm(x / n, y / nh, zoneBendS, seed + 6202, 2) - 0.5) * 2 * zoneWarp;
	    const rz = rain[idx(wrapX(Math.round(x + wx), n), Math.max(0, Math.min(nh - 1, Math.round(y + wy))), n)];
	    biomeIds[i] = biomeId(h[i], seaLevel, temp[i], rz, desertStrength, slope, wet, rise);
	  }
	}
	// savanna / steppe / shrubs between deserts and forests, tundra between ice and forest
	addTransitions(biomeIds, h, n, seaLevel, Math.max(4, Math.round(11 * slopeScale)), seed);
	smoothBiomeIds(biomeIds, h, n, seaLevel, 2);

	window.TerrainMap.lastMode = mode;
	window.TerrainMap.lastBiomeIds = biomeIds; // for the hover tooltip (0 = sea)
	window.TerrainMap.lastSize = n;
	window.TerrainMap.lastHeight = nh;
	window.TerrainMap.lastHeights = h;
	window.TerrainMap.lastSeaLevel = seaLevel;
	// for the seasons layer (seasonLayer): the year-mean temperature and the planet
	window.TerrainMap.lastTemp = temp;
	window.TerrainMap.lastRain = rain; window.TerrainMap.lastWind = windGrid; // for checks in the console
	window.TerrainMap.lastPlanet = { ...PLANET };
	window.TerrainMap.lastDesertStrength = desertStrength;
	window.TerrainMap.lastOcean = ocean; // currents: map-point.js and the currents view

    MORE_ZONES = !!opts.moreZones;
    // kept for redraw(): switching "more zones" repaints without building a new world
    // the currents view is the zone map with the currents drawn over it
    LAST_DRAW = [ctx, h, acc, temp, rain, biomeIds, n, seaLevel, riverThreshold, mode === 'currents' ? 'biomes' : mode, desertStrength, lakes, seed, lakes.down];
    LAST_CURRENTS = mode === 'currents' && ocean ? [ctx, ocean, h, n, seaLevel, seed] : null;
    drawMap(...LAST_DRAW);
    if (LAST_CURRENTS) drawCurrents(...LAST_CURRENTS);
	
  }

  // Colours and the last mode, for the legend (map-legend.js)
  window.TerrainMap = {
    render, biomeColors: ATLAS_BIOMES, atlas: ATLAS,
    lastMode: null, lastBiomeIds: null, lastLake: null, lastSize: 0,
    lastHeights: null, lastSeaLevel: 0,
    // the planet module (planet-system.js) uses these for its explanations
    annualInsolation, latTempFor: (p) => buildLatTemp({ ...EARTH, ...p }),
    seasonLayer, lastIce: null, seaIceColor: SEA_ICE,
    seasonDelta, latSteps: LAT_STEPS, // for the point summary (map-point.js)
    _oceanSample: oceanSample, // for drawCurrents (outside this closure) and map-point.js
    // the small streams below the river threshold (thrK = share of it), for map-detail.js;
    // they end where the flow passes stopK x the threshold (1 = where the map rivers begin)
    riverPaths(thrK, stopK = 1) {
      if (!LAST_DRAW) return [];
      const [, h, acc, , , , n, seaLevel, thr, , , , seed, down] = LAST_DRAW;
      const T = window.TerrainMap;
      return rasterizeRivers(h, acc, down, n, seaLevel, Math.max(2, thr * thrK), T.lastLake, T.lastOpenSea, seed, { fThreshold: thr * stopK, minLenK: 0.3 });
    },
    // for the detailed view of a zoomed-in window (map-detail.js)
    _lib: { wfbm, biomeId, BIOME, zoneColors, ATLAS, reliefWash, SH_L, smoothstep01, SEA_FAR_DEPTH },
    // the width / height of the world for the noise, set by render(); a worker of
    // map-detail.js has no map of its own and sets it from the world it gets
    _setAspect: (a) => { ASPECT = a; },
    // the colour a zone has on the map now (groups unless "more zones")
    zoneColor: (id) => zoneColors()[id],
    groups: ZONE_GROUPS,
    moreZones: () => MORE_ZONES,
    // repaint the last map with fewer / more zones (the sketch, if any, is still in SKETCH)
    redraw(more) {
      MORE_ZONES = !!more;
      if (LAST_DRAW) drawMap(...LAST_DRAW);
      if (LAST_DRAW && LAST_CURRENTS) drawCurrents(...LAST_CURRENTS);
      return !!LAST_DRAW;
    },
  };
})();
