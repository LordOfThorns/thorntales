/* map-point.js — click a point on the terrain map (terrain.html) for a summary of it:
   climate by months (temperature and rain), the climate type (Köppen), notable features,
   likely plants and animals, and how good the place is to live in.
   Everything is worked out at the click from what the generator already keeps
   (TerrainMap.last*): nothing is computed in advance. Needs terrain-map.js and i18n.js.
   The numbers are estimates: the map's 0..1 temperature and rain index are turned into
   degrees and millimetres through Earth-like curves. */
(function () {
  'use strict';

  const canvas = document.getElementById('map');
  const panel = document.getElementById('mapPoint');
  const stage = canvas && canvas.closest('.map-stage');
  if (!canvas || !panel || !stage) return;

  const t = (key, vars) => (window.I18n ? I18n.t(key, vars) : key);
  const has = (key) => window.I18n && I18n.has(key);
  const clamp = (v, a, b) => Math.max(a, Math.min(b, v));
  const lerp = (a, b, k) => a + (b - a) * k;
  const esc = (s) => String(s ?? '').replace(/[&<>"']/g, (ch) => ({
    '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#039;',
  }[ch]));
  const smooth = (a, b, x) => { const k = clamp((x - a) / (b - a), 0, 1); return k * k * (3 - 2 * k); };

  // ---------- Map temperature (0..1) -> degrees C ----------
  // Fitted to the generator's zone lines: ice caps < 0.12, tundra < 0.2, taiga < 0.34..0.42,
  // hot zones > 0.56, the equator ~1 (Earth: about -18, -9, 0..5, 18, 27 C).
  const T_PTS = [[0, -35], [0.12, -18], [0.2, -9], [0.34, 0], [0.42, 5], [0.56, 18], [0.75, 23], [1, 27], [1.4, 40]];
  const TOP_M = 5500; // height of the highest land, m
  function toC(v) {
    if (v <= T_PTS[0][0]) return T_PTS[0][1] + (v - T_PTS[0][0]) * 60;
    for (let k = 1; k < T_PTS.length; k++) {
      if (v <= T_PTS[k][0]) {
        const [a, ca] = T_PTS[k - 1], [b, cb] = T_PTS[k];
        return lerp(ca, cb, (v - a) / (b - a));
      }
    }
    return T_PTS[T_PTS.length - 1][1];
  }

  // ---------- Rain index (0..1) -> mm a year ----------
  // Through the generator's own zone lines for the chosen desert strength: the desert line
  // ~250 mm, the steppe line ~500 mm, forests from ~1300 mm up to rainforest ~3500 mm.
  function toMm(r, ds) {
    const k = ds * ds;
    const pts = [[0, 10], [0.18 + 0.18 * k, 250], [0.36 + 0.12 * k, 500], [0.68, 1300], [1, 3500]];
    for (let j = 1; j < pts.length; j++) {
      if (r <= pts[j][0]) return lerp(pts[j - 1][1], pts[j][1], (r - pts[j - 1][0]) / (pts[j][0] - pts[j - 1][0]));
    }
    return 3500;
  }

  // ---------- Around the point ----------
  // distance to open sea (px, up to max), and to the sea straight east and west
  function seaAround(TM, x, y, max) {
    const n = TM.lastSize, nh = TM.lastHeight, ids = TM.lastBiomeIds;
    const sea = (xx, yy) => yy >= 0 && yy < nh && ids[yy * n + ((xx % n) + n) % n] === 0;
    let dist = max;
    for (let r = 1; r < max && dist === max; r++) {
      for (let k = -r; k <= r && dist === max; k++) {
        if (sea(x + k, y - r) || sea(x + k, y + r) || sea(x - r, y + k) || sea(x + r, y + k)) dist = r;
      }
    }
    let east = max * 3, west = max * 3;
    for (let r = 1; r < max * 3; r++) { if (sea(x + r, y)) { east = r; break; } }
    for (let r = 1; r < max * 3; r++) { if (sea(x - r, y)) { west = r; break; } }
    return { dist, east, west };
  }
  // the strongest river and whether a lake is near (within r px)
  function waterAround(TM, x, y, r) {
    const n = TM.lastSize, nh = TM.lastHeight, rv = TM.lastRiver, lake = TM.lastLake;
    let river = 0, lk = false;
    for (let dy = -r; dy <= r; dy++) {
      const yy = y + dy;
      if (yy < 0 || yy >= nh) continue;
      for (let dx = -r; dx <= r; dx++) {
        const i = yy * n + (((x + dx) % n) + n) % n;
        if (rv && rv[i] > river) river = rv[i];
        if (lake && lake[i] && !(TM.lastSalty && TM.lastSalty[i])) lk = true; // salt water is no use
      }
    }
    return { river, lake: lk };
  }
  function slopeAt(TM, x, y) {
    const n = TM.lastSize, nh = TM.lastHeight, h = TM.lastHeights;
    const at = (xx, yy) => h[clamp(yy, 0, nh - 1) * n + ((xx % n) + n) % n];
    const px = nh / 768;
    return Math.hypot(at(x + 2, y) - at(x - 2, y), at(x, y + 2) - at(x, y - 2)) / 4 / px;
  }

  // ---------- Months ----------
  // Solar longitude for month m (0 = January): 0 at the March equinox (~day 80)
  const monthLam = (m) => ((m + 0.5) / 12 - 80 / 365) * 2 * Math.PI;

  function climate(TM, x, y) {
    const n = TM.lastSize, nh = TM.lastHeight, i = y * n + x;
    const planet = TM.lastPlanet || { tilt: 23.44 };
    const px = nh / 768;
    const latDeg = (0.5 - y / (nh - 1)) * 180;      // + north
    const lat = Math.abs(latDeg);
    const north = latDeg >= 0;
    const ids = TM.lastBiomeIds;
    const isSea = ids[i] === 0;
    const isLake = !!(TM.lastLake && TM.lastLake[i]);
    const ds = TM.lastDesertStrength ?? 0.35;
    const around = seaAround(TM, x, y, Math.round(60 * px));
    const distKm = around.dist * 26 / px; // 1 px at 768 is ~26 km on an Earth-sized world

    // temperature by month: the year mean plus the season swing for this latitude,
    // weaker by the sea (water stores heat), stronger deep inland
    // Height: the generator cools land by 0.65 of its index at the top; here the sea-level
    // temperature is taken back and cooled by the real lapse rate (6.5 C per km), so
    // mountains are as cold as on Earth (the index curve is too flat in the hot range)
    const alt = Math.max(0, (TM.lastHeights[i] - TM.lastSeaLevel) / (1 - TM.lastSeaLevel));
    const altM = isSea || isLake ? 0 : alt * TOP_M;
    const mean0 = TM.lastTemp[i] + (isSea ? 0 : alt * 0.65);
    const cont = 0.8 * (isSea ? 0.25 : isLake ? 0.6 : 0.4 + 0.75 * smooth(0, 45 * px, around.dist));
    const steps = TM.latSteps || 256;
    const row = clamp(Math.round((latDeg / 90 + 1) * steps), 0, 2 * steps);
    // the season swing for this latitude, as a smooth wave: the planet model caps the swing
    // near the poles, which drew flat shelves of equal winter months
    const raw = [];
    for (let m = 0; m < 12; m++) raw.push(planet.locked || !TM.seasonDelta ? 0 : TM.seasonDelta(planet, monthLam(m))[row]);
    const rMax = Math.max(...raw), rMin = Math.min(...raw);
    const rMid = raw.reduce((a, b) => a + b, 0) / 12, tAmp = (rMax - rMin) / 2;
    const hot = raw.indexOf(rMax) + 0.5; // the warmest month lags the solstice a little
    const T = [];
    for (let m = 0; m < 12; m++) {
      const d = rMid + tAmp * Math.cos((m - hot) / 12 * 2 * Math.PI);
      let v = toC(mean0 + d * cont) - 6.5 * altM / 1000;
      if (isSea) v = Math.max(-1.8, v); // sea water freezes at about -1.8 C
      T.push(v);
    }

    // rain: the year total, spread over the months by the local regime. Cold air holds
    // little water, so the same rain index gives much less in cold lands.
    const coldK = Math.pow(clamp((mean0 - 0.08) / 0.5, 0.12, 1), 1.3);
    const P_year = isSea ? 0 : toMm(TM.lastRain[i], ds) * coldK;
    const swing = (0.06 + 0.65 * Math.min(planet.tilt || 0, 45) / 90) * 90; // tropical belt, deg
    const summer = north ? 6 : 0; // month of the rain peak in summer (July / January)
    const winter = (summer + 6) % 12;
    const westCoast = around.west < around.east && around.west < 25 * px;
    const eastCoast = around.east < around.west && around.east < 40 * px;
    const inland = around.dist > 25 * px;
    let amp = 0.2, peak = summer, regime = 'even';
    if (planet.locked) { amp = 0; regime = 'even'; }
    else if (lat < 5) { amp = 0.1; regime = 'equatorial'; }
    else if (lat < swing + 3) { amp = 0.95 * smooth(4, swing, lat); regime = 'tropicalWet'; }
    else if (lat < 42) {
      if (westCoast && lat > 28) { amp = 0.85; peak = winter; regime = 'medit'; }
      else if (eastCoast) { amp = 0.65; regime = 'monsoon'; }
      else { amp = 0.4; regime = 'continental'; }
    } else if (lat < 62) {
      if (westCoast) { amp = 0.25; peak = (winter + 11) % 12; regime = 'oceanic'; }
      else if (inland) { amp = 0.55; regime = 'continental'; }
      else { amp = 0.35; regime = 'continental'; }
    } else { amp = 0.45; regime = 'polar'; }
    const w = [];
    for (let m = 0; m < 12; m++) w.push(Math.max(0.02, 1 + amp * 1.1 * Math.cos((m - peak) / 12 * 2 * Math.PI)));
    const ws = w.reduce((a, b) => a + b, 0);
    const P = w.map((v) => P_year * v / ws);

    return { latDeg, lat, north, isSea, isLake, T, P, P_year, regime, around, distKm, swing, planet };
  }

  // ---------- Köppen climate type ----------
  function koppen(c) {
    const { T, P, north } = c;
    const Tmax = Math.max(...T), Tmin = Math.min(...T);
    const Tann = T.reduce((a, b) => a + b, 0) / 12;
    const Pann = P.reduce((a, b) => a + b, 0);
    const sumIdx = north ? [3, 4, 5, 6, 7, 8] : [9, 10, 11, 0, 1, 2];
    const winIdx = north ? [9, 10, 11, 0, 1, 2] : [3, 4, 5, 6, 7, 8];
    const Ps = sumIdx.map((m) => P[m]), Pw = winIdx.map((m) => P[m]);
    const Psum = Ps.reduce((a, b) => a + b, 0);
    if (Tmax < 10) return Tmax > 0 ? 'ET' : 'EF';
    const share = Pann > 0 ? Psum / Pann : 0.5;
    const th = 20 * Tann + (share >= 0.7 ? 280 : share >= 0.3 ? 140 : 0);
    if (Pann < th) return (Pann < th / 2 ? 'BW' : 'BS') + (Tann >= 18 ? 'h' : 'k');
    const Pmin = Math.min(...P);
    if (Tmin >= 18) {
      if (Pmin >= 60) return 'Af';
      if (Pmin >= 100 - Pann / 25) return 'Am';
      return 'Aw';
    }
    const g = Tmin > -3 ? 'C' : 'D';
    let s = 'f';
    if (Math.min(...Ps) < 40 && Math.min(...Ps) < Math.max(...Pw) / 3) s = 's';
    else if (Math.min(...Pw) < Math.max(...Ps) / 10) s = 'w';
    const warm = T.filter((v) => v >= 10).length;
    const k = Tmax >= 22 ? 'a' : warm >= 4 ? 'b' : (g === 'D' && Tmin < -38) ? 'd' : 'c';
    return g + s + k;
  }
  // a short name for the type (the full code is shown too)
  function koppenName(code) {
    const direct = ['Af', 'Am', 'Aw', 'BWh', 'BWk', 'BSh', 'BSk', 'ET', 'EF', 'Cfa'];
    if (direct.includes(code)) return t('climate.' + code);
    if (code[0] === 'C') return t(code[1] === 's' ? 'climate.Cs' : code[1] === 'w' ? 'climate.Cw' : 'climate.Cfb');
    return t(code[2] === 'a' || code[2] === 'b' ? 'climate.Dab' : 'climate.Dcd');
  }

  // ---------- Notable features ----------
  function features(c, code, TM, x, y) {
    const out = [];
    const { T, P, lat, planet } = c;
    const Tmax = Math.max(...T), Tmin = Math.min(...T);
    const Tann = T.reduce((a, b) => a + b, 0) / 12;
    const mon = (m) => t('month.' + m);
    if (!c.isSea) {
      // the rainy and the dry season
      const avg = c.P_year / 12;
      if (c.P_year > 200) {
        const wet = P.map((v) => v > avg * 1.25);
        const dry = P.map((v) => v < avg * 0.45);
        const span = (flags) => {
          // the longest run of true months, wrapping round the year
          let best = null;
          for (let s = 0; s < 12; s++) {
            if (!flags[s] || flags[(s + 11) % 12]) continue;
            let len = 0;
            while (len < 12 && flags[(s + len) % 12]) len++;
            if (!best || len > best.len) best = { s, len };
          }
          return best && best.len >= 2 && best.len <= 9 ? best : null;
        };
        const w = span(wet), d = span(dry);
        if (c.regime === 'monsoon' && w) out.push(t('feat.monsoon', { from: mon(w.s), to: mon((w.s + w.len - 1) % 12) }));
        else if (c.regime === 'medit' && d) out.push(t('feat.dryFull', { from: mon(d.s), to: mon((d.s + d.len - 1) % 12) }));
        else if (w && (c.regime === 'tropicalWet')) out.push(t('feat.wet', { from: mon(w.s), to: mon((w.s + w.len - 1) % 12) }));
        else if (d) out.push(t('feat.dry', { from: mon(d.s), to: mon((d.s + d.len - 1) % 12) }));
      }
      if (c.P_year < 250 && Tmax >= 10) out.push(t('feat.arid'));
      const frost = T.filter((v) => v < 0).length;
      if (frost >= 1 && Tmax > 0) out.push(t('feat.frost', { n: frost }));
      if (Tann < -2 && Tmax < 18) out.push(t('feat.permafrost'));
      if (Tmax - Tmin > 35) out.push(t('feat.continental', { d: Math.round(Tmax - Tmin) }));
      else if (Tmax - Tmin < 8 && lat > 25) out.push(t('feat.maritime'));
      if (Tmin >= 22 && c.P_year > 1500) out.push(t('feat.steam'));
      const alt = (TM.lastHeights[y * TM.lastSize + x] - TM.lastSeaLevel) / (1 - TM.lastSeaLevel);
      if (alt > 0.35) out.push(t('feat.mountain'));
      // lakes and basins from the water balance (terrain-map.js, balanceLakes)
      const ii = y * TM.lastSize + x;
      if (c.isLake) out.push(t(TM.lastSalty && TM.lastSalty[ii] ? 'feat.saltLake' : 'feat.freshLake'));
      else if (TM.lastSaltFlat && TM.lastSaltFlat[ii]) out.push(t('feat.saltFlat'));
      else if (TM.lastBelowSea && TM.lastBelowSea[ii] > 0) out.push(t('feat.dryBasin'));
    } else {
      const iceMonths = T.filter((v) => v <= -1.79).length;
      if (iceMonths >= 12) out.push(t('feat.packIce'));
      else if (iceMonths > 0) out.push(t('feat.seaIce', { n: iceMonths }));
    }
    // ocean currents (terrain-map.js buildOcean): direction, warmth, upwelling
    const cur = currentAt(TM, x, y);
    if (cur) {
      const d = Math.round(Math.abs(cur.dC));
      const dir = cur.speed > 0.12 ? t('dir.' + cur.dir) : '';
      if (c.isSea) {
        if (cur.dC >= 1.5 && dir) out.push(t('feat.currentWarm', { dir, d }));
        else if (cur.dC <= -1.5 && dir) out.push(t('feat.currentCold', { dir, d }));
        else if (dir) out.push(t('feat.current', { dir }));
        if (cur.up > 0.35) out.push(t('feat.upwelling'));
      } else if (c.around.dist <= 40 * (TM.lastHeight / 768)) {
        if (cur.dC <= -1.5) out.push(t(Tmax >= 12 ? 'feat.coldCoastFog' : 'feat.coldCoast', { d }));
        else if (cur.dC >= 1.5) out.push(t(lat > 30 ? 'feat.warmCoastWinter' : 'feat.warmCoast', { d }));
      }
    }
    if (!planet.locked) {
      const polar = 90 - (planet.tilt || 0);
      if (lat > polar && planet.tilt > 1) out.push(t('feat.polarNight'));
    } else {
      out.push(t('feat.locked'));
    }
    return out;
  }


  // the currents at a map pixel: temperature mark in C, flow direction (0 = north, clockwise
  // in 8 steps), speed and upwelling; null without the ocean model
  function currentAt(TM, x, y) {
    const o = TM.lastOcean;
    if (!o || !TM._oceanSample) return null;
    const n = TM.lastSize, nh = TM.lastHeight, i = y * n + x;
    const u = (x + 0.5) / n, v = (y + 0.5) / nh;
    const F = TM._oceanSample(o, o.F, u, v);
    const tNow = TM.lastTemp[i];
    const dC = toC(tNow) - toC(tNow - F);
    const ux = TM._oceanSample(o, o.ux, u, v), uy = TM._oceanSample(o, o.uy, u, v);
    const ang = Math.atan2(ux, -uy); // from north, clockwise (screen y points south)
    const dir = ((Math.round(ang / (Math.PI / 4)) % 8) + 8) % 8;
    return { dC, dir, speed: Math.hypot(ux, uy), up: TM._oceanSample(o, o.up, u, v) };
  }
  // ---------- Plants and animals ----------
  function life(c, TM, x, y) {
    const i = y * TM.lastSize + x;
    const id = TM.lastBiomeIds[i];
    const Tann = c.T.reduce((a, b) => a + b, 0) / 12;
    if (c.isSea) {
      const k = Tann < 5 ? 'Cold' : Tann > 20 ? 'Warm' : 'Mild';
      const cu = currentAt(TM, x, y);
      const up = cu && cu.up > 0.35 ? ', ' + t('fauna.upwelling') : ''; // cold rich water
      return { flora: t('flora.sea' + k), fauna: t('fauna.sea' + k) + up };
    }
    const ii = y * TM.lastSize + x;
    if (c.isLake && TM.lastSalty && TM.lastSalty[ii]) return { flora: t('flora.saltLake'), fauna: t('fauna.saltLake') };
    if (c.isLake) return { flora: t('flora.lake'), fauna: t(Tann > 18 ? 'fauna.lakeWarm' : 'fauna.lake') };
    if (TM.lastSaltFlat && TM.lastSaltFlat[ii]) return { flora: t('flora.saltFlat'), fauna: t('fauna.saltFlat') };
    const warm = Tann > 20 && has('flora.' + id + 'w'); // tropical variant (wetlands)
    let flora = has('flora.' + id) ? t('flora.' + id + (warm ? 'w' : '')) : '';
    let fauna = has('fauna.' + id) ? t('fauna.' + id + (warm ? 'w' : '')) : '';
    const water = waterAround(TM, x, y, 3);
    const extra = [];
    if (id !== 15 && (water.river > 0.3 || water.lake)) extra.push(t(Tann > 18 ? 'fauna.riverWarm' : 'fauna.river'));
    if (c.around.dist <= 3) extra.push(t(Tann < 5 ? 'fauna.coastCold' : Tann > 20 ? 'fauna.coastWarm' : 'fauna.coast'));
    const cur = currentAt(TM, x, y);
    if (cur && cur.up > 0.35) extra.push(t('fauna.upwelling')); // cold rich water: fish and those who eat it
    if (extra.length) fauna += ', ' + extra.join(', ');
    return { flora, fauna };
  }

  // ---------- How good the place is to live in ----------
  function living(c, code, TM, x, y) {
    if (c.isSea || c.isLake) return null;
    const i = y * TM.lastSize + x;
    const id = TM.lastBiomeIds[i];
    const { T } = c;
    const Tmax = Math.max(...T), Tmin = Math.min(...T);
    const Tann = T.reduce((a, b) => a + b, 0) / 12;
    const alt = (TM.lastHeights[i] - TM.lastSeaLevel) / (1 - TM.lastSeaLevel);
    const slope = slopeAt(TM, x, y);
    const water = waterAround(TM, x, y, 4);
    const pros = [], cons = [];
    let s = 50;
    // water
    if (water.river > 0.3) { s += 15; pros.push('river'); }
    else if (water.lake) { s += 10; pros.push('lake'); }
    if (c.P_year < 250) {
      if (water.river > 0.3 || water.lake) { pros.push('oasis'); s -= 5; }
      else { s -= 30; cons.push('dry'); }
    } else if (c.P_year >= 500 && c.P_year <= 2200 && !(TM.lastSaltFlat && TM.lastSaltFlat[i])) { s += 8; pros.push('rain'); }
    // sea
    if (c.around.dist <= 2) { s += 12; pros.push('harbour'); }
    else if (!(water.river > 0.3) && !water.lake && c.around.dist >= 40) { s -= 6; cons.push('far'); }
    // warmth
    if (Tann >= 8 && Tann <= 22 && Tmin > -12 && Tmax < 32) { s += 12; pros.push('mild'); }
    if (Tmax < 10 && Tmin > -8) { s -= 30; cons.push('chill'); }
    else if (Tmin < -15 || Tmax < 10) { s -= Tmax < 10 ? 35 : 15; cons.push('cold'); }
    if (Tmax > 33) { s -= 10; cons.push('hot'); }
    if (Tmin >= 22 && c.P_year > 1800) { s -= 8; cons.push('disease'); }
    // soil
    const fertile = { 7: 1, 8: 1, 9: 1, 3: 0.5, 12: 0.5, 15: 0.6, 11: 0.6, 10: 0.2, 4: 0.1 };
    const poor = { 1: 1, 2: 1, 5: 1, 6: 1, 14: 1, 13: 0.5 };
    const saltFlat = TM.lastSaltFlat && TM.lastSaltFlat[i];
    if (saltFlat) { s -= 20; cons.push('salt'); }
    else if (fertile[id] >= 0.5) { s += 12 * fertile[id]; pros.push('fertile'); }
    else if (poor[id]) { s -= 15 * poor[id]; cons.push(id === 6 ? 'ice' : 'poor'); }
    if (!saltFlat && [4, 9, 10, 11, 8].includes(id)) pros.push('forest');
    if (id === 15) { s -= 6; cons.push('swamp'); }
    if (Tann < -2 && id !== 6) cons.push('permafrost');
    // ground
    if (slope > 0.02) { s -= 15; cons.push('steep'); }
    else if (slope < 0.006 && alt < 0.3) { s += 6; pros.push('flat'); }
    if (alt > 0.55) { s -= 12; cons.push('high'); }
    s = clamp(Math.round(s), 0, 100);
    const level = s >= 80 ? 5 : s >= 62 ? 4 : s >= 45 ? 3 : s >= 25 ? 2 : 1;
    return { score: s, level, pros: [...new Set(pros)], cons: [...new Set(cons)] };
  }

  // ---------- Drawing the panel ----------
  // 12 months: rain as bars, temperature as a line with its values
  function chart(c) {
    // at sea there are no rain bars: a lower chart without the empty band
    const W = 360, H = c.isSea ? 96 : 150, top = 22, bottom = H - 26, left = 6, colW = (W - left * 2) / 12;
    // temperature uses the full height, rain bars the lower 60 percent
    const lo = Math.min(...c.T), hi = Math.max(...c.T), mid = (lo + hi) / 2, half = Math.max(c.isSea ? 6 : 12, (hi - lo) / 2 + 4);
    const tMin = mid - half, tMax = mid + half;
    const ty = (v) => bottom - (v - tMin) / (tMax - tMin) * (bottom - top);
    const pMax = Math.max(150, ...c.P);
    let bars = '', dots = '', labels = '', line = '';
    for (let m = 0; m < 12; m++) {
      const cx = left + colW * (m + 0.5);
      const ph = c.P[m] / pMax * (bottom - top) * 0.6;
      if (!c.isSea) bars += `<rect x="${(cx - colW * 0.32).toFixed(1)}" y="${(bottom - ph).toFixed(1)}" width="${(colW * 0.64).toFixed(1)}" height="${ph.toFixed(1)}" class="mp-bar"><title>${Math.round(c.P[m])} ${esc(t('point.mm'))}</title></rect>`;
      const y = ty(c.T[m]);
      line += `${m ? 'L' : 'M'}${cx.toFixed(1)} ${y.toFixed(1)}`;
      dots += `<circle cx="${cx.toFixed(1)}" cy="${y.toFixed(1)}" r="2.6" class="mp-dot"/>`
        + `<text x="${cx.toFixed(1)}" y="${(y - 7).toFixed(1)}" class="mp-tval">${Math.round(c.T[m])}°</text>`;
      labels += `<text x="${cx.toFixed(1)}" y="${H - 10}" class="mp-month">${esc(t('monthShort.' + m))}</text>`;
    }
    const zero = tMin < 0 && tMax > 0 ? `<line x1="${left}" x2="${W - left}" y1="${ty(0).toFixed(1)}" y2="${ty(0).toFixed(1)}" class="mp-zero"/>` : '';
    return `<svg class="mp-chart" viewBox="0 0 ${W} ${H}" role="img" aria-label="${esc(t('point.chart'))}">${bars}${zero}<path d="${line}" class="mp-line"/>${dots}${labels}</svg>`;
  }

  function render(TM, x, y, fx, fy) {
    const c = climate(TM, x, y);
    const i = y * TM.lastSize + x;
    const id = TM.lastBiomeIds[i];
    const salty = TM.lastSalty && TM.lastSalty[i];
    // zoomed in: the detailed view (map-detail.js) has its own heights and mountain zones
    const d = fx != null && window.MapDetail ? MapDetail.at(fx, fy, TM.view && TM.view.detail) : null;
    const dl = d && d.cls === 0 && !c.isSea && !c.isLake ? d : null;
    const name = c.isSea ? t('legend.sea') : c.isLake ? t(salty ? 'legend.saltLake' : 'legend.lake')
      : d && d.cls >= 2 ? t(d.cls === 3 ? 'legend.saltLake' : 'legend.lake') // a small lake of the detailed view
      : d && d.cls === 1 ? t('legend.sea')
      : TM.lastSaltFlat && TM.lastSaltFlat[i] ? t('legend.saltFlat')
      : t('biome.' + (dl ? dl.id : id));
    // a basin below the sea (its real depth is kept, the sums use a hollow just above it)
    const below = TM.lastBelowSea ? TM.lastBelowSea[i] : 0;
    const belowM = Math.max(10, Math.round(Math.min(450, below / TM.lastSeaLevel * 1500) / 10) * 10);
    const lon = (x / TM.lastSize) * 360 - 180;
    const coord = `${Math.abs(Math.round(c.latDeg))}° ${t(c.latDeg >= 0 ? 'point.N' : 'point.S')}, `
      + `${Math.abs(Math.round(lon))}° ${t(lon >= 0 ? 'point.E' : 'point.W')}`;
    const alt = dl ? dl.alt : (TM.lastHeights[i] - TM.lastSeaLevel) / (1 - TM.lastSeaLevel);
    const height = c.isSea
      ? t('point.depth', { m: Math.round(-alt * TM.lastSeaLevel / (1 - TM.lastSeaLevel) * 5000 / 10) * 10 })
      : below > 0 ? t('point.below', { m: belowM })
      : t('point.height', { m: Math.max(0, Math.round(alt * TOP_M / 50) * 50) });
    const code = c.isSea ? '' : koppen(c);
    const Tann = c.T.reduce((a, b) => a + b, 0) / 12;
    const sumLine = c.isSea
      ? t('point.seaTemp', { t: Math.round(Tann) })
      : t('point.year', { t: Math.round(Tann), p: Math.round(c.P_year / 10) * 10 });
    const feats = features(c, code, TM, x, y);
    const lf = life(c, TM, x, y);
    const lv = living(c, code, TM, x, y);

    panel.innerHTML = `
      <header class="mp-head">
        <div>
          <h2 class="mp-title">${esc(name)}</h2>
          <p class="mp-sub">${esc(coord)} · ${esc(height)}</p>
        </div>
        <button class="mp-close" type="button" aria-label="${esc(t('point.close'))}">×</button>
      </header>
      ${code ? `<p class="mp-climate">${esc(koppenName(code))} <span class="mp-code">${esc(t('point.koppen'))} ${esc(code)}</span></p>` : ''}
      <p class="mp-year">${esc(sumLine)}</p>
      ${chart(c)}
      ${feats.length ? `<ul class="mp-feats">${feats.map((f) => `<li>${esc(f)}</li>`).join('')}</ul>` : ''}
      <div class="mp-life">
        ${lf.flora ? `<p><b>${esc(t('point.flora'))}</b> ${esc(lf.flora)}</p>` : ''}
        ${lf.fauna ? `<p><b>${esc(t('point.fauna'))}</b> ${esc(lf.fauna)}</p>` : ''}
      </div>
      ${lv ? `
      <div class="mp-live">
        <p class="mp-live__head"><b>${esc(t('point.live'))}</b>
          <span class="mp-meter" aria-hidden="true">${[1, 2, 3, 4, 5].map((k) => `<i class="${k <= lv.level ? 'on' : ''}"></i>`).join('')}</span>
          ${esc(t('live.s' + lv.level))}</p>
        ${lv.pros.length ? `<p class="mp-pros">${lv.pros.map((k) => esc(t('live.' + k))).join(' · ')}</p>` : ''}
        ${lv.cons.length ? `<p class="mp-cons">${lv.cons.map((k) => esc(t('live.' + k))).join(' · ')}</p>` : ''}
      </div>` : ''}`;
    panel.hidden = false;
    panel.querySelector('.mp-close').addEventListener('click', close);
  }

  // ---------- The marker and clicks ----------
  const marker = document.createElement('span');
  marker.className = 'map-marker';
  marker.hidden = true;
  stage.appendChild(marker);
  let point = null; // { x, y } map pixel shown in the panel

  function placeMarker() {
    const TM = window.TerrainMap;
    const v = TM && TM.view;
    if (!point || !v) { marker.hidden = true; return; }
    const n = TM.lastSize;
    let dx = ((point.x + 0.5 - v.ox) % n + n) % n;
    const cx = dx * v.scale, cy = (point.y + 0.5 - v.oy) * v.scale;
    const w = canvas.clientWidth, h = canvas.clientHeight;
    if (cx < 0 || cy < 0 || cx > w || cy > h) { marker.hidden = true; return; }
    marker.style.left = `${cx}px`;
    marker.style.top = `${cy}px`;
    marker.hidden = false;
  }

  function close() {
    point = null;
    panel.hidden = true;
    marker.hidden = true;
  }

  function mapPixel(e) {
    const TM = window.TerrainMap;
    if (!TM || !TM.lastBiomeIds || !TM.lastTemp) return null;
    const mode = document.getElementById('mode');
    if (mode && mode.value === 'wind') return null;
    const rect = canvas.getBoundingClientRect();
    const cx = e.clientX - rect.left, cy = e.clientY - rect.top;
    const n = TM.lastSize, nh = TM.lastHeight;
    let x, y, fx = null, fy = null;
    if (TM.pick) {
      const p = TM.pick(cx, cy);
      if (!p) return null;
      x = p.x; y = p.y;
    } else if (TM.view) {
      fx = TM.view.ox + cx / TM.view.scale; fy = TM.view.oy + cy / TM.view.scale;
      x = ((Math.floor(TM.view.ox + cx / TM.view.scale) % n) + n) % n;
      y = Math.floor(TM.view.oy + cy / TM.view.scale);
    } else return null;
    return y >= 0 && y < nh ? { x, y, fx, fy } : null;
  }

  // a click is a press and release without moving (moving drags the map)
  let down = null;
  canvas.addEventListener('pointerdown', (e) => {
    down = e.button === 0 ? { x: e.clientX, y: e.clientY, at: performance.now() } : null;
  });
  canvas.addEventListener('pointerup', (e) => {
    if (!down) return;
    if (window.MapPolitical && MapPolitical.active()) { down = null; return; } // drawing, not asking
    const moved = Math.hypot(e.clientX - down.x, e.clientY - down.y);
    const quick = performance.now() - down.at < 600;
    down = null;
    if (moved > 5 || !quick) return;
    const p = mapPixel(e);
    if (!p) return;
    point = p;
    try { render(window.TerrainMap, p.x, p.y, p.fx, p.fy); } catch (err) { console.error('point summary failed', err); return; }
    placeMarker();
  });
  addEventListener('terrain-view', placeMarker);
  addEventListener('keydown', (e) => { if (e.key === 'Escape' && point) close(); });

  // a new map, another language: the old summary no longer fits
  window.MapPoint = {
    reset: close,
    refresh() { if (point && window.TerrainMap) render(window.TerrainMap, point.x, point.y, point.fx, point.fy); },
  };
  if (window.I18n && I18n.onChange) I18n.onChange(() => window.MapPoint.refresh());
})();
