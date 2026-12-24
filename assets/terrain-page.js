/* terrain-page.js — the settings panel of the map generator (terrain.html).

   The panel speaks the reader's language (i18n.js) and shows the settings as plain choices;
   here they become the numbers TerrainMap.render() expects:
     sea       5..95 %             -> seaLevel 0.05..0.95
     rivers    0 (few)..100 (many) -> riverThreshold 2000..200 (a lower threshold, more rivers)
     mountains 0..100 %            -> mountainsStrength 0..0.6
     deserts   0..100 %            -> desertStrength 0..1
     creative mode (map-sketch.js)   -> sketch { w, h, data, heights, freedom, onlyMine } or null

   Drawing a map takes one to four seconds and blocks the page, so a spinner is shown
   first (two frames are let through so it is painted; it turns with a CSS transform, which
   keeps going while the script works), the button is off until the map is ready, and clicks
   made meanwhile are dropped.
*/
(function () {
  'use strict';

  const $ = (id) => document.getElementById(id);
  const form = $('mapForm');
  const canvas = $('map');
  const button = $('gen');
  const loading = $('mapLoading');
  if (!form || !canvas || !window.TerrainMap) return;

  const int = (el, lo, hi, def) => {
    const v = Math.round(Number(el.value));
    return Number.isFinite(v) ? Math.max(lo, Math.min(hi, v)) : def;
  };

  // values shown next to the sliders
  const outputs = [
    ['sea', 'seaOut'], ['rivers', 'riversOut'], ['mount', 'mountOut'], ['desert', 'desertOut'],
  ];
  function showValues() {
    for (const [inp, out] of outputs) $(out).textContent = `${$(inp).value}%`;
  }

  function settings() {
    let contMin = int($('contMin'), 1, 10, 2);
    let contMax = int($('contMax'), 1, 10, 6);
    if (contMax < contMin) [contMin, contMax] = [contMax, contMin];
    $('contMin').value = contMin;
    $('contMax').value = contMax;
    const seed = int($('seed'), -2147483648, 2147483647, 6000);
    $('seed').value = seed;
    return {
      canvas: work, // drawn off screen, then shown through the window (show())
      seed,
      size: int($('size'), 512, 2048, 1280), // width; the height is half
      mode: $('mode').value || 'biomes',
      continentsMin: contMin,
      continentsMax: contMax,
      seaLevel: int($('sea'), 5, 95, 30) / 100,
      riverThreshold: Math.round(2000 - int($('rivers'), 0, 100, 78) * 18),
      mountainsStrength: (int($('mount'), 0, 100, 30) / 100) * 0.6,
      desertStrength: int($('desert'), 0, 100, 35) / 100,
      plates: 18,
      windDir: 'W',
      planet: window.PlanetSystem ? PlanetSystem.planet() : null, // prototype (planet-system.js)
      sketch: window.MapSketch ? MapSketch.get() : null, // creative mode (map-sketch.js)
      moreZones: $('moreZones').checked, // every zone its own colour (default: groups)
    };
  }

  let busy = false;
  function setBusy(on) {
    busy = on;
    button.disabled = on;
    $('seedRandom').disabled = on;
    loading.hidden = !on;
    form.setAttribute('aria-busy', String(on));
    canvas.classList.toggle('is-busy', on);
  }

  function generate() {
    if (busy) return; // a map is being drawn: impatient clicks change nothing
    const opts = settings();
    $('mapEmpty')?.remove(); // the note in the empty window goes with the first map
    setBusy(true);
    // let the browser paint the spinner before the heavy work blocks the page
    requestAnimationFrame(() => requestAnimationFrame(() => setTimeout(() => {
      try {
        TerrainMap.render(opts);
        if (work.width !== shownN) scale = 0; // another size: choose the scale again
        shownN = work.width;
        compose();
        draw();
        if (window.MapLegend) MapLegend.render(opts.mode);
        if (window.MapPoint) MapPoint.reset(); // a new world: the old point summary is gone
        if (window.MapSketch) MapSketch.mapDrawn(work);
        if (window.MapPolitical) MapPolitical.mapDrawn();
      } catch (e) {
        console.error('map failed', e);
      }
      // clicks made while the page was busy arrive right after: they meet a disabled button
      setTimeout(() => setBusy(false), 150);
    }, 0)));
  }

  form.addEventListener('submit', (e) => {
    e.preventDefault();
    generate();
  });
  form.addEventListener('input', (e) => {
    if (e.target.classList.contains('map-slider')) showValues();
  });
  $('seedRandom').addEventListener('click', () => {
    if (busy) return;
    $('seed').value = 1 + Math.floor(Math.random() * 999999);
    generate();
  });

  // ---------- The window onto the world ----------
  // The world is twice as wide as high and wraps around (terrain-map.js). It is drawn off
  // screen (work) and shown through a window (.map-stage): as wide as the page and about as
  // tall as the old square map. The reader can drag the map inside it (east-west it never
  // ends, north-south it stops at the poles), resize the window by its bottom-right corner
  // (CSS resize) and switch to the zoomed-out view, where the whole world fits the old width.
  // TerrainMap.view = { ox, oy, scale } (map pixel at the top-left corner, css px per map
  // pixel) is read by map-hover.js.
  const work = document.createElement('canvas');
  const stage = canvas.parentElement;
  const zoomBtn = $('zoomToggle');
  const COLUMN = 948;   // width of the page column, the old width of the map
  let base = null;      // what is shown: the drawn map (work) with the time of year and the starlight
  const shown = document.createElement('canvas');
  let ox = 0, oy = 0;   // map pixel shown at the top-left corner of the window
  let scale = 0;        // css px per map pixel; 0 = choose for the current layout
  let zoomedOut = true; // the whole world at first; "Zoom in" shows it closer
  let shownN = 0;       // width of the map now shown

  // Window size for the current mode (forgets a size the reader set by hand)
  function layout() {
    const full = stage.parentElement.clientWidth;
    if (zoomedOut) {
      const w = Math.min(full, COLUMN);
      stage.style.width = `${w}px`;
      stage.style.height = `${Math.round(w / 2)}px`;
    } else {
      // tall enough to look at, within the screen, no taller than wide (phones get a square)
      // and never so low that the world would be seen twice
      const h = Math.max(Math.min(800, full, Math.max(260, innerHeight * 0.75)), full / 2);
      stage.style.width = '';
      stage.style.height = `${Math.round(h)}px`;
    }
    scale = 0;
    if (zoomBtn) {
      zoomBtn.dataset.i18n = zoomedOut ? 'terrain.zoomIn' : 'terrain.zoomOut';
      if (window.I18n) zoomBtn.textContent = I18n.t(zoomBtn.dataset.i18n);
    }
    draw();
  }

  // The drawn map plus what needs no new map (planet-system.js): snow, ice and dry seasons
  // for the chosen moment of the year (or ice that stays all year), and the colour of
  // the starlight. Not in the wind and currents views.
  function compose() {
    if (!work.width) return;
    shown.width = work.width;
    shown.height = work.height;
    const g = shown.getContext('2d');
    g.drawImage(work, 0, 0);
    const PS = window.PlanetSystem;
    layerData = null; tintNow = null;
    if (TerrainMap.lastMode !== 'wind' && TerrainMap.lastMode !== 'currents' && TerrainMap.seasonLayer) {
      const layer = TerrainMap.seasonLayer(PS ? PS.season() : null);
      if (layer) g.drawImage(layer, 0, 0);
      if (layer) layerData = layer.getContext('2d').getImageData(0, 0, layer.width, layer.height);
      const tint = PS && PS.tint();
      tintNow = tint || null;
      if (tint) {
        g.globalCompositeOperation = 'multiply';
        g.globalAlpha = tint.k;
        g.fillStyle = `rgb(${tint.color.join(',')})`;
        g.fillRect(0, 0, shown.width, shown.height);
        g.globalCompositeOperation = 'source-over';
        g.globalAlpha = 1;
      }
    } else {
      TerrainMap.lastIce = null;
    }
    base = shown;
    TerrainMap.shown = shown; // the picture for the political map's download
    texDirty = true;
    if (window.MapDetail) MapDetail.reset(layerData, tintNow); // the kept tiles are of another picture
    draw();
  }
  if (window.PlanetSystem) PlanetSystem.onLive(() => { if (!busy && base) compose(); });

  function draw() {
    const w = stage.clientWidth, h = stage.clientHeight;
    const dpr = window.devicePixelRatio || 1;
    const cw = Math.max(1, Math.round(w * dpr)), ch = Math.max(1, Math.round(h * dpr));
    if (canvas.width !== cw || canvas.height !== ch) { canvas.width = cw; canvas.height = ch; }
    if (!base || !w || !h) return;
    zoomBox.hidden = globe;
    if (globe) { drawGlobe(); return; }
    TerrainMap.pick = null;
    const n = base.width, nh = base.height;
    if (!scale) scale = zoomedOut ? w / n : h / nh;
    scale = Math.max(scale, w / n); // never show the world twice side by side
    // a window taller than the map shrinks to it
    if (h > nh * scale + 1) { stage.style.height = `${Math.floor(nh * scale)}px`; return; }
    const viewW = w / scale, viewH = h / scale;
    ox = ((ox % n) + n) % n;
    oy = Math.max(0, Math.min(nh - viewH, oy));
    const ctx = canvas.getContext('2d');
    ctx.setTransform(dpr * scale, 0, 0, dpr * scale, 0, 0);
    ctx.imageSmoothingQuality = 'high';
    // the political map may put a plain picture in place of the generated one
    const pic = (window.MapPolitical && MapPolitical.base()) || base;
    ctx.drawImage(pic, -ox, -oy, n, nh);
    if (n - ox < viewW) ctx.drawImage(pic, n - ox, -oy, n, nh); // the part past the seam
    if (!(window.MapPolitical && MapPolitical.hideDetail())) drawDetail(ctx, viewW, viewH);
    if (window.MapPolitical) MapPolitical.draw(ctx, { ox, oy, scale, dpr, viewW, viewH });
    ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
    drawScale(ctx, nh);
    TerrainMap.view = { ox, oy, scale, detail: detailLevel() };
    dispatchEvent(new Event('terrain-view')); // map-point.js moves its marker
  }

  // ---------- Zoom and the detailed view (map-detail.js) ----------
  // Closer than about one and a half screen pixels per map pixel, the map is drawn again
  // with finer details in tiles on a fixed grid (MapDetail keeps them): the visible ones are
  // drawn first, then a ring around the window, so dragging rarely shows a blurry edge and a
  // place seen once comes back at once. A tile not ready yet shows the coarser one, if kept.
  const SCALE_MAX = 12;     // css px per map pixel at the closest
  const KM_ROUND = 40075;   // the world's width, km (an Earth-sized planet)
  let layerData = null, tintNow = null; // what compose() laid over the map

  function detailLevel() {
    const mode = TerrainMap.lastMode;
    if (!window.MapDetail || globe || !base || mode === 'wind' || mode === 'currents') return 0;
    return MapDetail.level(scale * (window.devicePixelRatio || 1));
  }

  // draws the kept tiles over the map (ctx in map px) and asks for the missing ones
  function drawDetail(ctx, viewW, viewH) {
    const Z = detailLevel();
    if (!Z) return;
    const span = MapDetail.TILE / Z;
    const tiles = MapDetail.tilesFor(Z, ox, oy, viewW, viewH);
    for (const t of tiles) {
      let e = MapDetail.get(Z, t.tx, t.ty);
      if (e) { ctx.drawImage(e.canvas, t.x - ox, t.y - oy, span + 1 / Z, span + 1 / Z); continue; }
      // not ready: a kept tile of the level below or above, if any
      for (const Z2 of [Z / 2, Z * 2]) {
        const span2 = MapDetail.TILE / Z2;
        const near = MapDetail.tilesFor(Z2, t.x, t.y, span - 1e-6, span - 1e-6);
        for (const t2 of near) {
          e = MapDetail.get(Z2, t2.tx, t2.ty);
          if (!e) continue;
          // clip to this tile's square
          ctx.save();
          ctx.beginPath(); ctx.rect(t.x - ox, t.y - oy, span, span); ctx.clip();
          ctx.drawImage(e.canvas, t2.x - ox, t2.y - oy, span2 + 1 / Z2, span2 + 1 / Z2);
          ctx.restore();
        }
      }
    }
    // the visible tiles first, then a ring of half a window around
    const ring = MapDetail.tilesFor(Z, ox - viewW / 2, oy - viewH / 2, viewW * 2, viewH * 2);
    const seen = new Set(tiles.map((t) => `${t.tx}/${t.ty}`));
    MapDetail.want(tiles.concat(ring.filter((t) => !seen.has(`${t.tx}/${t.ty}`))), tileReady);
  }
  let tileFrame = 0;
  function tileReady() {
    if (tileFrame) return;
    tileFrame = requestAnimationFrame(() => { tileFrame = 0; draw(); });
  }

  // the scale bar in the lower left corner: a round length that is 60-130 css px long
  function drawScale(ctx, nh) {
    const kmPerPx = KM_ROUND / 2 / nh / scale; // along a meridian: true everywhere
    const target = 110 * kmPerPx;
    const p = Math.pow(10, Math.floor(Math.log10(target)));
    const m = target / p;
    const km = (m >= 5 ? 5 : m >= 2 ? 2 : 1) * p;
    const len = km / kmPerPx;
    const label = km >= 1 ? `${km.toLocaleString(I18n.lang)} ${I18n.t('terrain.km')}` : `${Math.round(km * 1000)} ${I18n.t('terrain.m')}`;
    const x = 12, y = stage.clientHeight - 14;
    ctx.save();
    ctx.font = '600 12px "Noto Sans", sans-serif';
    ctx.textBaseline = 'bottom';
    const tw = ctx.measureText(label).width;
    ctx.fillStyle = 'rgba(10, 10, 22, 0.62)';
    ctx.fillRect(x - 6, y - 24, Math.max(len, tw) + 12, 32);
    ctx.strokeStyle = '#e8d9a8';
    ctx.lineWidth = 2;
    ctx.beginPath();
    ctx.moveTo(x, y - 5); ctx.lineTo(x, y); ctx.lineTo(x + len, y); ctx.lineTo(x + len, y - 5);
    ctx.stroke();
    ctx.fillStyle = '#e8d9a8';
    ctx.fillText(label, x, y - 6);
    ctx.restore();
  }

  // zoom by factor f keeping the map point under (cx, cy) (css px in the window) in place;
  // false when it is already as close / as far as it goes
  function zoomAt(f, cx, cy) {
    if (!base || globe || busy) return false;
    const n = base.width;
    const s = clampN(scale * f, stage.clientWidth / n, SCALE_MAX);
    if (Math.abs(s - scale) < 1e-9) return false;
    const X = ox + cx / scale, Y = oy + cy / scale;
    scale = s;
    ox = X - cx / scale;
    oy = Y - cy / scale;
    draw();
    return true;
  }
  const zoomBox = document.createElement('div');
  zoomBox.className = 'map-zoom';
  zoomBox.hidden = true;
  for (const [f, label, key] of [[2, '+', 'terrain.zoomPlus'], [0.5, '−', 'terrain.zoomMinus']]) {
    const b = document.createElement('button');
    b.type = 'button';
    b.textContent = label;
    const name = window.I18n ? I18n.t(key) : key;
    b.title = name;
    b.setAttribute('aria-label', name);
    b.addEventListener('click', () => zoomAt(f, stage.clientWidth / 2, stage.clientHeight / 2));
    zoomBox.appendChild(b);
  }
  stage.appendChild(zoomBox);
  // the wheel over the map zooms; at the closest / farthest it scrolls the page as usual
  canvas.addEventListener('wheel', (e) => {
    if (!base || globe || busy) return;
    const dy = e.deltaMode === 1 ? e.deltaY * 16 : e.deltaMode === 2 ? e.deltaY * 400 : e.deltaY;
    const rect = canvas.getBoundingClientRect();
    const f = Math.exp(-clampN(dy, -200, 200) * (e.ctrlKey ? 0.01 : 0.0025));
    if (zoomAt(f, e.clientX - rect.left, e.clientY - rect.top) || e.ctrlKey) e.preventDefault();
  }, { passive: false });
  canvas.addEventListener('dblclick', (e) => {
    const rect = canvas.getBoundingClientRect();
    zoomAt(e.shiftKey ? 0.5 : 2, e.clientX - rect.left, e.clientY - rect.top);
  });

  // ---------- The globe ----------
  // "Show as a globe": the same map (with the time of year and the starlight) wrapped on a
  // sphere, orthographic view. Every pixel of the disc is turned back into latitude and
  // longitude and takes its colour from the map; a soft light from the upper left and a
  // blue haze at the rim (the air). Drag to turn it; left alone it slowly turns by itself.
  // The disc is drawn at most GLOBE_RES px across and scaled up, to stay fast.
  // TerrainMap.pick(x, y) (css px in the canvas -> map pixel) is read by map-hover.js.
  const globeBtn = $('globeToggle');
  const GLOBE_RES = 560;
  let globe = false;
  let gLon = 0, gTilt = 0.35;   // longitude at the centre of the disc, tilt towards the viewer
  let lastTouch = 0;            // the globe turns by itself again 2.5 s after the reader lets go
  let tex = null, texDirty = true;
  let geo = null;               // per-pixel point on the sphere, light and rim for size geo.S
  const gCanvas = document.createElement('canvas');
  let gImg = null;

  function makeGeo(S) {
    const N = S * S;
    const x = new Float32Array(N), y = new Float32Array(N), z = new Float32Array(N);
    const light = new Float32Array(N), rim = new Float32Array(N), alpha = new Float32Array(N);
    const L = [-0.48, 0.42, 0.77]; // light from the upper left, a bit in front
    for (let j = 0; j < S; j++) {
      for (let i = 0; i < S; i++) {
        const p = j * S + i;
        const nx = ((i + 0.5) / S) * 2 - 1, ny = ((j + 0.5) / S) * 2 - 1;
        const r2 = nx * nx + ny * ny;
        if (r2 > 1) continue;
        const nz = Math.sqrt(1 - r2);
        x[p] = nx; y[p] = -ny; z[p] = nz;
        const d = Math.max(0, nx * L[0] - ny * L[1] + nz * L[2]);
        light[p] = Math.min(1.08, 0.38 + 0.74 * d);
        rim[p] = Math.pow(1 - nz, 2.2) * 0.6;
        alpha[p] = Math.min(1, (1 - Math.sqrt(r2)) * S / 2); // soft edge, one pixel wide
      }
    }
    gCanvas.width = gCanvas.height = S;
    gImg = gCanvas.getContext('2d').createImageData(S, S);
    return { S, x, y, z, light, rim, alpha };
  }

  // For the current tilt: map row start (row * width) and longitude 0..1 of each pixel
  function tiltTables(th) {
    const { S, x, y, z, alpha } = geo;
    const N = S * S;
    geo.rows = geo.rows || new Int32Array(N);
    geo.lon = geo.lon || new Float32Array(N);
    const ct = Math.cos(gTilt), st = Math.sin(gTilt);
    const tw = tex.width;
    for (let p = 0; p < N; p++) {
      if (alpha[p] <= 0) continue;
      // from the view back to the globe: undo the tilt
      const yw = y[p] * ct + z[p] * st;
      const zw = -y[p] * st + z[p] * ct;
      const lat = Math.asin(yw > 1 ? 1 : yw < -1 ? -1 : yw);
      const ty = Math.min(th - 1, Math.max(0, ((0.5 - lat / Math.PI) * th) | 0));
      geo.rows[p] = ty * tw;
      geo.lon[p] = Math.atan2(x[p], zw) / (Math.PI * 2) + 0.5; // 0..1
    }
    geo.tilt = gTilt;
    geo.th = th;
  }

  // disc size and place in the canvas (device px)
  function globeBox() {
    const W = canvas.width, H = canvas.height;
    const D = Math.min(W, H) * 0.9;
    return { W, H, D, left: (W - D) / 2, top: (H - D) / 2 };
  }

  function drawGlobe() {
    const ctx = canvas.getContext('2d');
    const { W, H, D, left, top } = globeBox();
    ctx.setTransform(1, 0, 0, 1, 0, 0);
    ctx.clearRect(0, 0, W, H);
    if (texDirty || !tex) {
      tex = base.getContext('2d').getImageData(0, 0, base.width, base.height);
      texDirty = false;
    }
    const S = Math.max(64, Math.min(GLOBE_RES, Math.round(D)));
    if (!geo || geo.S !== S) geo = makeGeo(S);
    const { light, rim, alpha } = geo;
    const tw = tex.width, th = tex.height, td = tex.data, od = gImg.data;
    const TWO_PI = Math.PI * 2;
    // latitude (map row) and longitude of every pixel depend only on the tilt: worked out
    // once per tilt; turning the globe then only shifts the longitude
    if (!geo.rows || geo.tilt !== gTilt || geo.th !== th) tiltTables(th);
    const { rows, lon } = geo;
    let shift = gLon / TWO_PI; // lon[] already holds the +0.5
    shift -= Math.floor(shift);
    for (let p = 0, N = S * S; p < N; p++) {
      const o = p * 4;
      const a = alpha[p];
      if (a <= 0) { od[o + 3] = 0; continue; }
      let u = lon[p] + shift;
      if (u >= 1) u -= 1;
      const tx = (u * tw) | 0;
      const ti = (rows[p] + (tx < tw ? tx : tw - 1)) * 4;
      const l = light[p], r = rim[p];
      od[o] = td[ti] * l * (1 - r) + 150 * r;
      od[o + 1] = td[ti + 1] * l * (1 - r) + 192 * r;
      od[o + 2] = td[ti + 2] * l * (1 - r) + 255 * r;
      od[o + 3] = a * 255;
    }
    gCanvas.getContext('2d').putImageData(gImg, 0, 0);
    // the air: a faint glow around the disc
    const cx = W / 2, cy = H / 2, R = D / 2;
    const halo = ctx.createRadialGradient(cx, cy, R * 0.96, cx, cy, R * 1.09);
    halo.addColorStop(0, 'rgba(130, 180, 255, 0.35)');
    halo.addColorStop(1, 'rgba(130, 180, 255, 0)');
    ctx.fillStyle = halo;
    ctx.beginPath(); ctx.arc(cx, cy, R * 1.09, 0, TWO_PI); ctx.fill();
    ctx.imageSmoothingEnabled = true;
    ctx.imageSmoothingQuality = 'high';
    ctx.drawImage(gCanvas, left, top, D, D);
    TerrainMap.view = null;
    dispatchEvent(new Event('terrain-view')); // no flat view: the marker hides
    TerrainMap.pick = pickGlobe;
  }

  // css px in the canvas -> map pixel { x, y } on the globe, or null off the disc
  function pickGlobe(cx, cy) {
    if (!globe || !base) return null;
    const dpr = canvas.width / (canvas.getBoundingClientRect().width || 1);
    const { W, H, D } = globeBox();
    const nx = (cx * dpr - W / 2) / (D / 2), ny = (cy * dpr - H / 2) / (D / 2);
    const r2 = nx * nx + ny * ny;
    if (r2 > 1) return null;
    const vy = -ny, vz = Math.sqrt(1 - r2);
    const yw = vy * Math.cos(gTilt) + vz * Math.sin(gTilt);
    const zw = -vy * Math.sin(gTilt) + vz * Math.cos(gTilt);
    let u = (Math.atan2(nx, zw) + gLon) / (Math.PI * 2) + 0.5;
    u -= Math.floor(u);
    const n = base.width, nh = base.height;
    return {
      x: Math.min(n - 1, Math.floor(u * n)),
      y: Math.min(nh - 1, Math.max(0, Math.floor((0.5 - Math.asin(clampN(yw, -1, 1)) / Math.PI) * nh))),
    };
  }
  const clampN = (v, lo, hi) => Math.max(lo, Math.min(hi, v));

  // slow turning while nobody touches it, only while it is on screen
  let onScreen = true, spinRaf = 0, spinLast = 0;
  function spin(now) {
    spinRaf = 0;
    if (!globe) return;
    const dt = spinLast ? Math.min(0.1, (now - spinLast) / 1000) : 0;
    spinLast = now;
    if (!drag && !busy && now - lastTouch > 2500 && onScreen && base) {
      gLon += dt * 0.12;
      draw();
    }
    spinRaf = requestAnimationFrame(spin);
  }
  if (window.IntersectionObserver) {
    new IntersectionObserver((en) => { onScreen = en[0].isIntersecting; }).observe(stage);
  }

  function setGlobe(on) {
    globe = on;
    stage.classList.toggle('is-globe', on);
    if (globeBtn) {
      globeBtn.dataset.i18n = on ? 'terrain.flatMap' : 'terrain.globe';
      if (window.I18n) globeBtn.textContent = I18n.t(globeBtn.dataset.i18n);
    }
    const hint = $('mapHint');
    if (hint) {
      hint.dataset.i18n = on ? 'terrain.globeHint' : 'terrain.dragHint';
      if (window.I18n) hint.textContent = I18n.t(hint.dataset.i18n);
    }
    if (on) {
      // start with the part of the map that was in the middle of the window
      if (base && scale) gLon = ((ox + stage.clientWidth / scale / 2) / base.width - 0.5) * Math.PI * 2;
      spinLast = 0;
      if (!spinRaf) spinRaf = requestAnimationFrame(spin);
    } else {
      // back to the flat map, the same longitude in the middle
      if (base && scale) ox = (gLon / (Math.PI * 2) + 0.5) * base.width - stage.clientWidth / scale / 2;
      TerrainMap.pick = null;
    }
    draw();
  }
  if (globeBtn) globeBtn.addEventListener('click', () => setGlobe(!globe));

  // the window follows the page width, the reader's resizing and its own height changes
  if (window.ResizeObserver) new ResizeObserver(() => draw()).observe(stage);
  let resizeTimer = 0;
  addEventListener('resize', () => {
    clearTimeout(resizeTimer);
    resizeTimer = setTimeout(() => { if (zoomedOut) layout(); else draw(); }, 100);
  });

  if (zoomBtn) zoomBtn.addEventListener('click', () => { zoomedOut = !zoomedOut; layout(); });

  // the corner grip: the reader makes the window smaller or larger (the map keeps its scale)
  const grip = document.createElement('span');
  grip.className = 'map-resize';
  grip.setAttribute('aria-hidden', 'true');
  stage.appendChild(grip);
  let sizing = null;
  grip.addEventListener('pointerdown', (e) => {
    if (e.button !== 0) return;
    e.preventDefault();
    sizing = { x: e.clientX, y: e.clientY, w: stage.offsetWidth, h: stage.offsetHeight };
    grip.setPointerCapture?.(e.pointerId);
  });
  grip.addEventListener('pointermove', (e) => {
    if (!sizing) return;
    const full = stage.parentElement.clientWidth;
    // the window stays centred, so the width changes twice as fast as the pointer moves
    const w = Math.max(200, Math.min(full, sizing.w + (e.clientX - sizing.x) * 2));
    const h = Math.max(140, sizing.h + (e.clientY - sizing.y));
    stage.style.width = w >= full ? '' : `${Math.round(w)}px`;
    stage.style.height = `${Math.round(h)}px`;
    draw();
  });
  const endSizing = () => { sizing = null; };
  grip.addEventListener('pointerup', endSizing);
  grip.addEventListener('pointercancel', endSizing);

  let drag = null;
  // the political map's tools take the pointer instead of dragging (map-political.js)
  let polDown = false;
  const pol = () => !globe && window.MapPolitical && MapPolitical.active();
  const polAt = (type, e) => {
    const r = canvas.getBoundingClientRect();
    return MapPolitical.pointer(type, e, ox + (e.clientX - r.left) / scale, oy + (e.clientY - r.top) / scale);
  };
  addEventListener('terrain-redraw', () => requestAnimationFrame(draw));
  canvas.addEventListener('pointerdown', (e) => {
    if (busy || !base || e.button !== 0) return;
    if (pol() && polAt('down', e)) {
      polDown = true;
      try { canvas.setPointerCapture(e.pointerId); } catch (err) { /* not a real pointer */ }
      return;
    }
    drag = { x: e.clientX, y: e.clientY, ox, oy, lon: gLon, tilt: gTilt };
    try { canvas.setPointerCapture(e.pointerId); } catch (err) { /* not a real pointer */ }
    canvas.classList.add('is-dragging');
  });
  canvas.addEventListener('pointermove', (e) => {
    if (polDown) { polAt('move', e); return; }
    if (!drag) return;
    if (globe) {
      // the point under the pointer follows it: one disc radius of travel = one radian
      const R = globeBox().D / 2 / (canvas.width / (canvas.getBoundingClientRect().width || 1));
      gLon = drag.lon - (e.clientX - drag.x) / R;
      gTilt = clampN(drag.tilt + (e.clientY - drag.y) / R, -1.4, 1.4);
      lastTouch = performance.now();
    } else {
      ox = drag.ox - (e.clientX - drag.x) / scale;
      oy = drag.oy - (e.clientY - drag.y) / scale;
    }
    draw();
  });
  const stop = (e) => {
    if (polDown) { polDown = false; polAt('up', e); }
    drag = null; canvas.classList.remove('is-dragging');
  };
  canvas.addEventListener('pointerup', stop);
  canvas.addEventListener('pointercancel', stop);
  // keyboard: the map can be focused and moved with the arrow keys
  canvas.tabIndex = 0;
  const KEYS = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1] };
  canvas.addEventListener('keydown', (e) => {
    if ((e.key === '+' || e.key === '=' || e.key === '-') && !globe) {
      e.preventDefault();
      zoomAt(e.key === '-' ? 0.5 : 2, stage.clientWidth / 2, stage.clientHeight / 2);
      return;
    }
    const k = KEYS[e.key];
    if (!base || !k) return;
    e.preventDefault();
    if (globe) {
      gLon += k[0] * Math.PI / 12;
      gTilt = clampN(gTilt - k[1] * 0.15, -1.4, 1.4);
      lastTouch = performance.now();
    } else {
      ox += k[0] * base.width / 24;
      oy += k[1] * base.height / 12;
    }
    draw();
  });

  // ---------- The planetary system folds away (folded at first; the choice is remembered) ----------
  // Folded or not, its settings still go into the map.
  const fold = $('planetFold'), foldBody = $('planetBody');
  if (fold && foldBody) {
    const FOLD_KEY = 'map-planet-open';
    const setFold = (open) => {
      foldBody.hidden = !open;
      fold.setAttribute('aria-expanded', String(open));
      try { localStorage.setItem(FOLD_KEY, open ? '1' : '0'); } catch (e) { /* private mode */ }
      if (open) dispatchEvent(new Event('resize')); // the orrery measures itself again
    };
    let open = false;
    try { open = localStorage.getItem(FOLD_KEY) === '1'; } catch (e) { open = false; }
    foldBody.hidden = !open;
    fold.setAttribute('aria-expanded', String(open));
    fold.addEventListener('click', () => setFold(foldBody.hidden));
  }

  // "More zones": every zone gets its own colour; by default close zones share one.
  // Only repaints the last map (no new world); remembered in the browser.
  const moreZones = $('moreZones');
  moreZones.checked = localStorage.getItem('map-more-zones') === '1';
  moreZones.addEventListener('change', () => {
    localStorage.setItem('map-more-zones', moreZones.checked ? '1' : '0');
    if (busy || !TerrainMap.redraw(moreZones.checked)) return;
    compose();
    if (window.MapLegend) MapLegend.render();
  });

  // No map is drawn on page load: drawing blocks the page for seconds, and the reader may want
  // to change the settings or sketch first. The window stays empty until "Generate".

  showValues();
  layout();
})();
