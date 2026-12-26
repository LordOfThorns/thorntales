/* lingua-game.js
   Solitaire Lingua: a patience game with word categories.
   Shared by lingua.html and the Android app (android/lingua), so it has no site dependencies:
   strings come through opts.t(key, vars), translations objects through opts.pick(value).

   Deck file (JSON):
     { "format": "thorntales-lingua", "version": 1, "title": "...", "learn": "es", "native": "ru",
       "categories": [ { "name": "Comida", "t": "Еда", "cards": [ { "w": "pan", "t": "хлеб" }, ... ] } ] }
   Every category holds 3 to 8 cards; a deck needs at least 2 categories.

   Rules: columns of cards (only the top one face up), a stock you draw from one by one, 4 slots.
   A category card opens an empty slot; then the words of that category go onto it. When all
   words of a category are in its slot, the stack leaves and the slot is free again.
   In the columns a word goes onto a word (or the category card) of the same category; a run of
   one category moves together; anything may go into an empty column. Every move and every draw
   costs one move; the budget comes from a greedy solver run on the same deal.

   LinguaDeck.normalize(raw) / validate(deck) / sample(lang) / MIN_WORDS / MAX_WORDS
   LinguaGame.mount(el, { deck, t, pick, difficulty }) -> { setDeck(deck), newDeal(), restart(), destroy() }
*/
(function (root) {
  'use strict';

  const FORMAT = 'thorntales-lingua';
  const MIN_WORDS = 3;
  const MAX_WORDS = 8;
  const MIN_CATS = 2;
  const MAX_CATS = 60;
  const MAX_LEN = 40;
  const SLOTS = 4;
  const DIFF = {
    easy:   { cats: 4, slack: 1.5 },
    normal: { cats: 5, slack: 1.25 },
    hard:   { cats: 6, slack: 1.08 },
  };

  // =====================================================
  // Deck
  // =====================================================

  const clean = (v) => (typeof v === 'string' ? v.replace(/\s+/g, ' ').trim()
    : typeof v === 'number' ? String(v) : '');
  // a translation is a string, or { ru, en, de } in the built-in sample
  const cleanTr = (v) => (v && typeof v === 'object' ? v : clean(v));

  function normalize(raw) {
    if (!raw || typeof raw !== 'object' || !Array.isArray(raw.categories)) return null;
    return {
      format: FORMAT,
      version: 1,
      title: clean(raw.title),
      learn: clean(raw.learn),
      native: clean(raw.native),
      categories: raw.categories.map((c) => ({
        name: clean(c && c.name),
        t: cleanTr(c && c.t),
        cards: Array.isArray(c && c.cards)
          ? c.cards.map((w) => ({ w: clean(w && w.w), t: cleanTr(w && w.t) }))
          : [],
      })),
    };
  }

  // -> { ok, errors: [{ code, cat, ci, wi, w, n }] }
  function validate(deck) {
    const errors = [];
    if (!deck) return { ok: false, errors: [{ code: 'badFile' }] };
    const cats = deck.categories;
    if (cats.length < MIN_CATS) errors.push({ code: 'noCats' });
    if (cats.length > MAX_CATS) errors.push({ code: 'manyCats', n: MAX_CATS });
    const seen = new Set();
    cats.forEach((c, ci) => {
      const label = c.name || `#${ci + 1}`;
      if (!c.name) errors.push({ code: 'catName', n: ci + 1, ci });
      else if (c.name.length > MAX_LEN) errors.push({ code: 'long', w: c.name, ci });
      const filled = c.cards.filter((w) => w.w).length;
      if (filled < MIN_WORDS) errors.push({ code: 'few', cat: label, ci });
      if (filled > MAX_WORDS) errors.push({ code: 'many', cat: label, ci });
      c.cards.forEach((w, wi) => {
        if (!w.w) {
          // empty rows are dropped; a translation without its word is a slip
          if (w.t) errors.push({ code: 'emptyWord', cat: label, ci, wi });
          return;
        }
        if (w.w.length > MAX_LEN) errors.push({ code: 'long', w: w.w, ci, wi });
        const key = w.w.toLocaleLowerCase();
        if (seen.has(key)) errors.push({ code: 'dup', w: w.w, ci, wi });
        else seen.add(key);
      });
    });
    return { ok: errors.length === 0, errors };
  }

  // the deck as it is saved and played: no empty rows
  function compact(deck) {
    return { ...deck, categories: deck.categories.map((c) => ({ ...c, cards: c.cards.filter((w) => w.w) })) };
  }

  // Built-in sample: Spanish words, hints in the interface language
  const SAMPLE = [
    ['Comida', 'Еда|Food|Essen', [
      ['pan', 'хлеб|bread|Brot'], ['queso', 'сыр|cheese|Käse'], ['manzana', 'яблоко|apple|Apfel'],
      ['huevo', 'яйцо|egg|Ei'], ['leche', 'молоко|milk|Milch'], ['arroz', 'рис|rice|Reis']]],
    ['Animales', 'Животные|Animals|Tiere', [
      ['perro', 'собака|dog|Hund'], ['gato', 'кошка|cat|Katze'], ['caballo', 'лошадь|horse|Pferd'],
      ['pájaro', 'птица|bird|Vogel'], ['pez', 'рыба|fish|Fisch']]],
    ['Colores', 'Цвета|Colours|Farben', [
      ['rojo', 'красный|red|rot'], ['azul', 'синий|blue|blau'], ['verde', 'зелёный|green|grün'],
      ['amarillo', 'жёлтый|yellow|gelb'], ['negro', 'чёрный|black|schwarz'], ['blanco', 'белый|white|weiß']]],
    ['Familia', 'Семья|Family|Familie', [
      ['madre', 'мать|mother|Mutter'], ['padre', 'отец|father|Vater'],
      ['hermano', 'брат|brother|Bruder'], ['hermana', 'сестра|sister|Schwester']]],
    ['El tiempo', 'Погода|Weather|Wetter', [
      ['lluvia', 'дождь|rain|Regen'], ['nieve', 'снег|snow|Schnee'], ['sol', 'солнце|sun|Sonne'],
      ['viento', 'ветер|wind|Wind'], ['nube', 'облако|cloud|Wolke']]],
    ['Casa', 'Дом|House|Haus', [
      ['puerta', 'дверь|door|Tür'], ['ventana', 'окно|window|Fenster'], ['mesa', 'стол|table|Tisch'],
      ['silla', 'стул|chair|Stuhl'], ['cama', 'кровать|bed|Bett'], ['llave', 'ключ|key|Schlüssel'],
      ['techo', 'крыша, потолок|roof, ceiling|Dach, Decke']]],
    ['Cuerpo', 'Тело|Body|Körper', [
      ['mano', 'рука|hand|Hand'], ['cabeza', 'голова|head|Kopf'], ['ojo', 'глаз|eye|Auge'], ['pie', 'ступня|foot|Fuß']]],
  ];
  const SAMPLE_TITLE = { ru: 'Испанский: первые слова', en: 'Spanish: first words', de: 'Spanisch: erste Wörter' };

  function sample(lang) {
    const k = { ru: 0, en: 1, de: 2 }[lang] ?? 0;
    const tr = (s) => s.split('|')[k];
    return {
      format: FORMAT,
      version: 1,
      title: SAMPLE_TITLE[lang] || SAMPLE_TITLE.ru,
      learn: 'es',
      native: lang || 'ru',
      categories: SAMPLE.map(([name, t, words]) => ({
        name, t: tr(t), cards: words.map(([w, wt]) => ({ w, t: tr(wt) })),
      })),
    };
  }

  // =====================================================
  // Engine (plain data, so the solver can copy it)
  // =====================================================

  function mulberry(seed) {
    let a = seed >>> 0;
    return () => {
      a = (a + 0x6D2B79F5) >>> 0;
      let t = a;
      t = Math.imul(t ^ (t >>> 15), t | 1);
      t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
      return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
  }

  function shuffle(arr, rnd) {
    for (let i = arr.length - 1; i > 0; i--) {
      const j = Math.floor(rnd() * (i + 1));
      [arr[i], arr[j]] = [arr[j], arr[i]];
    }
    return arr;
  }

  // Only the deck's filled words take part
  function playable(deck) {
    return deck.categories.map((c) => ({ name: c.name, t: c.t, cards: c.cards.filter((w) => w.w) }));
  }

  function deal(deck, diffKey, seed) {
    const rnd = mulberry(seed);
    const d = DIFF[diffKey] || DIFF.normal;
    const all = playable(deck);
    const chosen = shuffle(all.map((_, i) => i), rnd).slice(0, Math.min(d.cats, all.length));
    const cats = chosen.map((i) => ({ name: all[i].name, t: all[i].t, size: all[i].cards.length }));
    const cards = [];
    cats.forEach((c, ci) => {
      cards.push({ id: cards.length, cat: ci, head: true, text: c.name, tr: c.t });
      all[chosen[ci]].cards.forEach((w) => cards.push({ id: cards.length, cat: ci, head: false, text: w.w, tr: w.t }));
    });
    const order = shuffle(cards.map((c) => c.id), rnd);
    const nCols = cards.length > 30 ? 5 : 4;
    const inTab = Math.round(cards.length * 0.5);
    const cols = Array.from({ length: nCols }, () => []);
    for (let k = 0; k < inTab; k++) cols[k % nCols].push({ id: order[k], up: false });
    cols.forEach((c) => { if (c.length) c[c.length - 1].up = true; });
    return {
      cats,
      cards,
      cols,
      stock: order.slice(inTab),            // the top is the last one
      waste: [],
      slots: Array.from({ length: SLOTS }, () => ({ cat: -1, ids: [] })),
      done: [],                             // collected categories
      gone: [],                             // ids of collected cards
      used: 0,
      max: 0,
    };
  }

  const clone = (st) => ({
    cats: st.cats,
    cards: st.cards,
    cols: st.cols.map((c) => c.map((e) => ({ id: e.id, up: e.up }))),
    stock: st.stock.slice(),
    waste: st.waste.slice(),
    slots: st.slots.map((s) => ({ cat: s.cat, ids: s.ids.slice() })),
    done: st.done.slice(),
    gone: st.gone.slice(),
    used: st.used,
    max: st.max,
  });

  // ids of col[idx..] if they can move together: face up, one category, a category card only at the bottom
  function runAt(st, ci, idx) {
    const c = st.cols[ci];
    if (idx < 0 || idx >= c.length || !c[idx].up) return null;
    const first = st.cards[c[idx].id];
    for (let j = idx + 1; j < c.length; j++) {
      const k = st.cards[c[j].id];
      if (!c[j].up || k.head || k.cat !== first.cat) return null;
    }
    return c.slice(idx).map((e) => e.id);
  }

  function runStart(st, ci) {
    const c = st.cols[ci];
    if (!c.length) return -1;
    let i = c.length - 1;
    while (i > 0 && runAt(st, ci, i - 1)) i--;
    return i;
  }

  function srcIds(st, src) {
    if (src.type === 'waste') return st.waste.length ? [st.waste[st.waste.length - 1]] : null;
    if (src.type === 'col') return runAt(st, src.i, src.idx);
    return null;
  }

  function fits(st, ids, dst) {
    const first = st.cards[ids[0]];
    if (dst.type === 'slot') {
      const s = st.slots[dst.i];
      if (s.cat < 0) return first.head;
      return !first.head && first.cat === s.cat;
    }
    const c = st.cols[dst.i];
    if (!c.length) return true;
    const top = c[c.length - 1];
    return top.up && !first.head && st.cards[top.id].cat === first.cat;
  }

  function canMove(st, src, dst) {
    const ids = srcIds(st, src);
    if (!ids) return false;
    if (dst.type === 'col' && src.type === 'col' && src.i === dst.i) return false;
    return fits(st, ids, dst);
  }

  // free follow-ups: uncovered cards turn over, full slots leave
  function settle(st) {
    st.cols.forEach((c) => { if (c.length && !c[c.length - 1].up) c[c.length - 1].up = true; });
    st.slots.forEach((s) => {
      if (s.cat >= 0 && s.ids.length === st.cats[s.cat].size + 1) {
        st.done.push(s.cat);
        st.gone.push(...s.ids);
        s.cat = -1;
        s.ids = [];
      }
    });
  }

  function doMove(st, src, dst) {
    const ids = src.type === 'waste' ? [st.waste.pop()] : st.cols[src.i].splice(src.idx).map((e) => e.id);
    if (dst.type === 'col') ids.forEach((id) => st.cols[dst.i].push({ id, up: true }));
    else {
      const s = st.slots[dst.i];
      if (s.cat < 0) s.cat = st.cards[ids[0]].cat;
      s.ids.push(...ids);
    }
    st.used++;
    settle(st);
  }

  function draw(st) {
    if (st.stock.length) st.waste.push(st.stock.pop());
    else if (st.waste.length) { st.stock = st.waste.reverse(); st.waste = []; }
    else return false;
    st.used++;
    return true;
  }

  const won = (st) => st.done.length === st.cats.length;

  function legalMoves(st) {
    const srcs = [];
    if (st.waste.length) srcs.push({ type: 'waste' });
    st.cols.forEach((c, i) => {
      for (let idx = c.length - 1; idx >= 0 && runAt(st, i, idx); idx--) srcs.push({ type: 'col', i, idx });
    });
    const out = [];
    for (const src of srcs) {
      for (let s = 0; s < st.slots.length; s++) {
        const dst = { type: 'slot', i: s };
        if (canMove(st, src, dst)) out.push({ src, dst });
      }
      for (let c = 0; c < st.cols.length; c++) {
        const dst = { type: 'col', i: c };
        if (canMove(st, src, dst)) out.push({ src, dst });
      }
    }
    return out;
  }

  // Greedy player who doesn't peek: its move count sets the budget
  function score(st, m) {
    const { src, dst } = m;
    const reveals = src.type === 'col' && src.idx > 0 && !st.cols[src.i][src.idx - 1].up;
    const first = st.cards[srcIds(st, src)[0]];
    if (dst.type === 'slot') return (st.slots[dst.i].cat >= 0 ? 100 : 80) + (reveals ? 5 : 0);
    // only whole runs move between columns
    if (src.type === 'col' && src.idx !== runStart(st, src.i)) return 0;
    const destEmpty = !st.cols[dst.i].length;
    if (destEmpty) {
      if (src.type === 'waste') return first.head ? 25 : 15;
      return reveals ? 40 : 0;
    }
    if (src.type === 'waste') return 50;
    if (reveals) return 60;
    if (src.idx === 0) return 30; // empties a column
    return 0;
  }

  function solve(st0) {
    const st = clone(st0);
    let idle = 0;
    for (let step = 0; step < 4000; step++) {
      if (won(st)) return st.used;
      let best = null;
      let bestScore = 0;
      for (const m of legalMoves(st)) {
        const s = score(st, m);
        if (s > bestScore) { bestScore = s; best = m; }
      }
      if (best) { doMove(st, best.src, best.dst); idle = 0; continue; }
      if (!draw(st)) return -1;
      if (++idle > (st.stock.length + st.waste.length) * 2 + 4) return -1;
    }
    return -1;
  }

  function newGame(deck, diffKey, seed) {
    const d = DIFF[diffKey] || DIFF.normal;
    for (let a = 0; a < 60; a++) {
      const st = deal(deck, diffKey, seed + a * 7919);
      const need = solve(st);
      if (need > 0) {
        st.max = Math.ceil(need * d.slack) + 2;
        return st;
      }
    }
    const st = deal(deck, diffKey, seed);
    st.max = st.cards.length * 3;
    return st;
  }

  // =====================================================
  // View
  // =====================================================

  const LONG_MS = 420;
  const DRAG_PX = 8;

  function esc(s) {
    return String(s ?? '').replace(/[&<>"']/g, (ch) => ({
      '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#039;',
    }[ch]));
  }

  function mount(el, opts) {
    const t = opts.t || ((k) => k);
    const pick = opts.pick || ((v) => (v && typeof v === 'object' ? Object.values(v)[0] : v));
    let deck = opts.deck;
    let diff = DIFF[opts.difficulty] ? opts.difficulty : 'normal';
    let st = null;
    let initial = null;
    let cardEls = new Map();
    let geo = null;     // card size and zone offsets
    let lastPos = new Map();
    let zTimer = 0;

    el.classList.add('lg');
    el.innerHTML = `
      <div class="lg-tools">
        <button type="button" class="lg-btn" data-act="new">${esc(t('lingua.newDeal'))}</button>
        <button type="button" class="lg-btn" data-act="restart">${esc(t('lingua.restart'))}</button>
        <label class="lg-diff"><span>${esc(t('lingua.diff'))}</span>
          <select class="lg-select">
            ${Object.keys(DIFF).map((k) => `<option value="${k}"${k === diff ? ' selected' : ''}>${esc(t('lingua.diff.' + k))}</option>`).join('')}
          </select>
        </label>
      </div>
      <div class="lg-table">
        <div class="lg-top">
          <div class="lg-zone lg-stock" data-zone="stock" role="button" tabindex="0" aria-label="${esc(t('lingua.stock'))}"></div>
          <div class="lg-zone lg-waste" data-zone="waste"></div>
          <div class="lg-score">
            <div><span>${esc(t('lingua.moves'))}</span><b class="lg-score__moves"></b></div>
            <div><span>${esc(t('lingua.stacks'))}</span><b class="lg-score__stacks"></b></div>
          </div>
        </div>
        <div class="lg-slots"></div>
        <div class="lg-cols"></div>
        <div class="lg-layer"></div>
        <div class="lg-tip" hidden></div>
        <div class="lg-end" hidden></div>
      </div>`;

    const table = el.querySelector('.lg-table');
    const layer = el.querySelector('.lg-layer');
    const slotsEl = el.querySelector('.lg-slots');
    const colsEl = el.querySelector('.lg-cols');
    const stockEl = el.querySelector('.lg-stock');
    const wasteEl = el.querySelector('.lg-waste');
    const tip = el.querySelector('.lg-tip');
    const endEl = el.querySelector('.lg-end');
    const movesEl = el.querySelector('.lg-score__moves');
    const stacksEl = el.querySelector('.lg-score__stacks');
    const select = el.querySelector('.lg-select');

    el.querySelector('[data-act="new"]').addEventListener('click', () => start());
    el.querySelector('[data-act="restart"]').addEventListener('click', () => restart());
    select.addEventListener('change', () => { diff = select.value; start(); });

    function start() {
      if (!deck) return;
      st = newGame(deck, diff, (Math.random() * 2 ** 31) >>> 0);
      initial = clone(st);
      build();
    }

    function restart() {
      if (!initial) return;
      st = clone(initial);
      build();
    }

    // ---------- DOM for one deal ----------

    function build() {
      endEl.hidden = true;
      tip.hidden = true;
      layer.textContent = '';
      cardEls = new Map();
      lastPos = new Map();
      slotsEl.innerHTML = st.slots.map((_, i) => `<div class="lg-zone lg-slot" data-zone="slot" data-i="${i}"><span class="lg-slot__mark" aria-hidden="true"></span></div>`).join('');
      colsEl.innerHTML = st.cols.map((_, i) => `<div class="lg-zone lg-col" data-zone="col" data-i="${i}"></div>`).join('');
      table.style.setProperty('--n', String(Math.max(st.cols.length, SLOTS)));
      for (const c of st.cards) {
        const d = document.createElement('div');
        d.className = 'lg-card' + (c.head ? ' lg-card--head' : '');
        d.dataset.id = String(c.id);
        d.innerHTML = `<span class="lg-card__face">${c.head ? '<span class="lg-card__mark" aria-hidden="true"></span>' : ''}<span class="lg-card__w"${deck.learn ? ` lang="${esc(deck.learn)}"` : ''}>${esc(c.text)}</span></span>`;
        layer.append(d);
        cardEls.set(c.id, d);
      }
      // a badge per slot: collected / size
      for (let i = 0; i < SLOTS; i++) {
        const b = document.createElement('div');
        b.className = 'lg-badge';
        b.dataset.slot = String(i);
        layer.append(b);
      }
      render(true);
    }

    // ---------- Layout ----------

    function measure() {
      const n = Math.max(st.cols.length, SLOTS);
      const w = table.clientWidth;
      const gap = Math.max(5, Math.min(14, w * 0.02));
      const cw = Math.floor(Math.min(96, (w - gap * (n - 1)) / n));
      const ch = Math.round(cw * 1.38);
      table.style.setProperty('--cw', `${cw}px`);
      table.style.setProperty('--ch', `${ch}px`);
      table.style.setProperty('--gap', `${gap}px`);
      table.style.setProperty('--fs', `${Math.max(11, Math.min(16, cw * 0.16)).toFixed(1)}px`);
      return {
        cw,
        ch,
        down: Math.max(7, Math.round(ch * 0.11)),
        up: Math.max(20, Math.round(ch * 0.27)),
        head: Math.round(ch * 0.3),           // words in a slot leave the category name visible
        fan: Math.round(cw * 0.2),
      };
    }

    // long words shrink until they fit the card width (phrases still wrap between words)
    function fitText() {
      layer.classList.add('is-measure');
      for (const d of cardEls.values()) {
        const w = d.querySelector('.lg-card__w');
        w.style.fontSize = '';
        const avail = d.firstElementChild.clientWidth - 6;
        const need = w.scrollWidth;
        if (need > avail) {
          const fs = parseFloat(getComputedStyle(w).fontSize);
          w.style.fontSize = `${Math.max(7, fs * avail / need).toFixed(1)}px`;
        }
      }
      layer.classList.remove('is-measure');
    }

    function offsetIn(zone) {
      const a = table.getBoundingClientRect();
      const b = zone.getBoundingClientRect();
      return { x: b.left - a.left, y: b.top - a.top };
    }

    function render(instant) {
      geo = measure();
      if (instant) fitText();
      const pos = new Map();   // id -> { x, y, z, up, cls }
      // columns: grow them so the page makes room for long stacks
      st.cols.forEach((c, i) => {
        let h = 0;
        c.forEach((e, k) => { if (k < c.length - 1) h += e.up ? geo.up : geo.down; });
        colsEl.children[i].style.height = `${h + geo.ch}px`;
      });
      const slotH = geo.ch + geo.head + 14;
      for (const z of slotsEl.children) z.style.height = `${slotH}px`;

      // stock
      const so = offsetIn(stockEl);
      st.stock.forEach((id, k) => pos.set(id, { x: so.x, y: so.y, z: 10 + k, up: false, stock: true }));
      stockEl.classList.toggle('is-empty', !st.stock.length);
      stockEl.classList.toggle('can-recycle', !st.stock.length && st.waste.length > 1);
      stockEl.dataset.n = st.stock.length ? String(st.stock.length) : '';
      // waste: the last three fanned
      const wo = offsetIn(wasteEl);
      const wn = st.waste.length;
      st.waste.forEach((id, k) => {
        const f = Math.max(0, k - Math.max(0, wn - 3));
        pos.set(id, { x: wo.x + f * geo.fan, y: wo.y, z: 10 + k, up: true, top: k === wn - 1 });
      });
      // slots
      st.slots.forEach((s, i) => {
        const o = offsetIn(slotsEl.children[i]);
        s.ids.forEach((id, k) => {
          const y = k === 0 ? 0 : geo.head + Math.min(k - 1, 7) * 2;
          pos.set(id, { x: o.x, y: o.y + y, z: 10 + k, up: true, inSlot: true });
        });
        slotsEl.children[i].classList.toggle('is-open', s.cat >= 0);
      });
      // columns
      st.cols.forEach((c, i) => {
        const o = offsetIn(colsEl.children[i]);
        let y = 0;
        const rs = runStart(st, i);
        c.forEach((e, k) => {
          pos.set(e.id, { x: o.x, y: o.y + y, z: 10 + k, up: e.up, top: e.up && k >= rs });
          y += e.up ? geo.up : geo.down;
        });
      });

      // collected cards fly off from where they were
      for (const id of st.gone) {
        const d = cardEls.get(id);
        if (!d || d.classList.contains('is-gone')) continue;
        d.classList.add('is-gone');
        setTimeout(() => d.remove(), instant ? 0 : 700);
      }

      let moved = false;
      for (const [id, p] of pos) {
        const d = cardEls.get(id);
        if (!d) continue;
        const prev = lastPos.get(id);
        const changed = !prev || prev.x !== p.x || prev.y !== p.y;
        if (changed && prev && !instant) moved = true;
        d.classList.toggle('is-down', !p.up);
        d.classList.toggle('is-live', !!p.top);
        d.classList.toggle('in-stock', !!p.stock);
        d.style.transition = instant ? 'none' : '';
        d.style.transform = `translate(${p.x}px, ${p.y}px)`;
        // a card in flight is drawn above the rest until it lands
        d.style.zIndex = String(changed && prev && !instant ? 400 + p.z : p.z);
        // taps go through a card in flight (a quick second tap on the stock must draw again)
        if (changed && prev && !instant) d.classList.add('is-fly');
        lastPos.set(id, p);
      }
      if (instant) void layer.offsetWidth; // apply without animation, then turn transitions back on
      for (const d of cardEls.values()) if (instant) d.style.transition = '';
      if (moved) clearTimeout(zTimer);
      if (moved) zTimer = setTimeout(() => {
        for (const [id, p] of lastPos) {
          const d = cardEls.get(id);
          if (d) { d.style.zIndex = String(p.z); d.classList.remove('is-fly'); }
        }
      }, 280);

      // slot badges
      for (const b of layer.querySelectorAll('.lg-badge')) {
        const i = Number(b.dataset.slot);
        const s = st.slots[i];
        const o = offsetIn(slotsEl.children[i]);
        b.hidden = s.cat < 0;
        if (s.cat >= 0) {
          b.textContent = `${s.ids.length - 1}/${st.cats[s.cat].size}`;
          b.style.transform = `translate(${o.x + geo.cw - 4}px, ${o.y + slotH - 4}px) translate(-100%, -100%)`;
        }
      }

      const left = st.max - st.used;
      movesEl.textContent = String(left);
      movesEl.classList.toggle('is-low', left <= 5);
      stacksEl.textContent = `${st.done.length}/${st.cats.length}`;
      checkEnd();
    }

    function checkEnd() {
      let kind = null;
      if (won(st)) kind = 'win';
      else if (st.used >= st.max) kind = 'lose';
      else if (!legalMoves(st).length && !st.stock.length && !st.waste.length) kind = 'stuck';
      if (!kind) { endEl.hidden = true; return; }
      const title = kind === 'win' ? t('lingua.win') : kind === 'lose' ? t('lingua.lose') : t('lingua.stuck');
      const sub = kind === 'win'
        ? t('lingua.winSub', { n: st.max - st.used })
        : t('lingua.loseSub', { n: st.done.length, total: st.cats.length });
      endEl.innerHTML = `
        <div class="lg-end__box">
          <p class="lg-end__title">${esc(title)}</p>
          <p class="lg-end__sub">${esc(sub)}</p>
          <div class="lg-end__btns">
            <button type="button" class="lg-btn" data-act="again">${esc(t('lingua.again'))}</button>
            <button type="button" class="lg-btn lg-btn--main" data-act="next">${esc(t('lingua.newDeal'))}</button>
          </div>
        </div>`;
      endEl.classList.toggle('is-win', kind === 'win');
      endEl.querySelector('[data-act="again"]').addEventListener('click', restart);
      endEl.querySelector('[data-act="next"]').addEventListener('click', () => start());
      setTimeout(() => { if (st && endEl.innerHTML) endEl.hidden = false; }, kind === 'win' ? 650 : 250);
    }

    // ---------- Where a card is ----------

    function locate(id) {
      if (st.waste[st.waste.length - 1] === id) return { type: 'waste' };
      for (let i = 0; i < st.cols.length; i++) {
        const idx = st.cols[i].findIndex((e) => e.id === id);
        if (idx >= 0) return { type: 'col', i, idx };
      }
      return null;
    }

    const over = () => won(st) || st.used >= st.max;

    function act(src, dst) {
      if (over() || !canMove(st, src, dst)) return false;
      doMove(st, src, dst);
      render(false);
      return true;
    }

    // tap: the best place for the card (its slot, then a matching column, then an empty column)
    function autoMove(src) {
      const ids = srcIds(st, src);
      if (!ids) return false;
      const slots = st.slots.map((_, i) => ({ type: 'slot', i }));
      const open = slots.filter((d) => st.slots[d.i].cat >= 0);
      const empty = slots.filter((d) => st.slots[d.i].cat < 0);
      const cols = st.cols.map((_, i) => ({ type: 'col', i })).filter((d) => !(src.type === 'col' && d.i === src.i));
      const full = cols.filter((d) => st.cols[d.i].length);
      const bare = cols.filter((d) => !st.cols[d.i].length);
      // a run already at the bottom of its column gains nothing in another empty column
      const bareOk = !(src.type === 'col' && src.idx === 0);
      const order = [...open, ...empty, ...full, ...(bareOk ? bare : [])];
      for (const dst of order) if (act(src, dst)) return true;
      return false;
    }

    function shake(ids) {
      for (const id of ids) {
        const d = cardEls.get(id);
        if (!d) continue;
        d.classList.remove('is-shake');
        void d.offsetWidth;
        d.classList.add('is-shake');
      }
    }

    function drawCard() {
      if (st && !over() && draw(st)) render(false);
    }

    // ---------- Pointer: tap, drag, long press ----------

    let press = null;

    function showTip(id) {
      const c = st.cards[id];
      const d = cardEls.get(id);
      const p = lastPos.get(id);
      if (!c || !d || !p) return;
      const tr = pick(c.tr);
      tip.innerHTML = `<b>${esc(c.text)}</b><span>${tr ? esc(tr) : `<i>${esc(t('lingua.noTr'))}</i>`}</span>`;
      tip.hidden = false;
      const tw = tip.offsetWidth;
      const x = Math.max(0, Math.min(table.clientWidth - tw, p.x + geo.cw / 2 - tw / 2));
      let y = p.y - tip.offsetHeight - 8;
      if (y < 0) y = p.y + geo.ch + 8;
      tip.style.transform = `translate(${x}px, ${y}px)`;
      d.classList.add('is-peek');
      if (navigator.vibrate) try { navigator.vibrate(12); } catch (e) { /* ignore */ }
    }

    function hideTip() {
      tip.hidden = true;
      for (const d of layer.querySelectorAll('.is-peek')) d.classList.remove('is-peek');
    }

    layer.addEventListener('pointerdown', (e) => {
      if (e.button !== 0 || press) return;
      const d = e.target.closest('.lg-card');
      if (!d || d.classList.contains('is-down') || d.classList.contains('is-gone')) return;
      const id = Number(d.dataset.id);
      const src = locate(id);
      const ids = src ? srcIds(st, src) : null;
      press = { id, src, ids, x: e.clientX, y: e.clientY, drag: false, peek: false, pid: e.pointerId };
      press.timer = setTimeout(() => {
        if (!press || press.drag) return;
        press.peek = true;
        showTip(id);
      }, LONG_MS);
      if (ids) {
        try { d.setPointerCapture(e.pointerId); } catch (err) { /* ignore */ }
      }
    });

    layer.addEventListener('pointermove', (e) => {
      if (!press || e.pointerId !== press.pid) return;
      const dx = e.clientX - press.x;
      const dy = e.clientY - press.y;
      if (!press.drag) {
        if (Math.hypot(dx, dy) < DRAG_PX) return;
        clearTimeout(press.timer);
        if (press.peek || !press.ids) return;
        press.drag = true;
        hideTip();
      }
      press.ids.forEach((id, k) => {
        const d = cardEls.get(id);
        const p = lastPos.get(id);
        d.classList.add('is-drag');
        d.style.zIndex = String(900 + k);
        d.style.transform = `translate(${p.x + dx}px, ${p.y + dy}px)`;
      });
    });

    function endPress(e, cancelled) {
      if (!press || (e && e.pointerId !== press.pid)) return;
      const p = press;
      press = null;
      clearTimeout(p.timer);
      if (p.peek) { setTimeout(hideTip, 500); return; }
      if (p.drag) {
        for (const id of p.ids) cardEls.get(id).classList.remove('is-drag');
        let ok = false;
        if (!cancelled && e) {
          const under = document.elementsFromPoint(e.clientX, e.clientY);
          const dst = dropTarget(under, p.ids);
          if (dst) ok = act(p.src, dst);
        }
        if (!ok) render(false);
        return;
      }
      if (cancelled) return;
      if (!p.ids) { shake([p.id]); return; }
      if (!autoMove(p.src)) shake(p.ids);
    }

    // a card under the pointer stands for its zone
    function dropTarget(under, ids) {
      for (const n of under) {
        const card = n.closest && n.closest('.lg-card');
        if (card && !ids.includes(Number(card.dataset.id)) && !card.classList.contains('is-gone')) {
          const id = Number(card.dataset.id);
          for (let i = 0; i < st.cols.length; i++) if (st.cols[i].some((x) => x.id === id)) return { type: 'col', i };
          for (let i = 0; i < st.slots.length; i++) if (st.slots[i].ids.includes(id)) return { type: 'slot', i };
          continue;
        }
        const z = n.closest && n.closest('[data-zone]');
        if (z && (z.dataset.zone === 'col' || z.dataset.zone === 'slot')) return { type: z.dataset.zone, i: Number(z.dataset.i) };
      }
      return null;
    }

    layer.addEventListener('pointerup', (e) => endPress(e, false));
    layer.addEventListener('pointercancel', (e) => endPress(e, true));
    el.addEventListener('contextmenu', (e) => { if (e.target.closest('.lg-table')) e.preventDefault(); });

    stockEl.addEventListener('click', drawCard);
    stockEl.addEventListener('keydown', (e) => {
      if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); drawCard(); }
    });

    let resizeTimer = 0;
    const onResize = () => {
      clearTimeout(resizeTimer);
      resizeTimer = setTimeout(() => { if (st) render(true); }, 80);
    };
    window.addEventListener('resize', onResize);

    if (deck) start();

    return {
      setDeck(next) { deck = next; start(); },
      newDeal: start,
      restart,
      destroy() { window.removeEventListener('resize', onResize); el.innerHTML = ''; },
      // for tests
      _state: () => st,
      _solve: (d, k, seed) => solve(newGame(d, k, seed)),
    };
  }

  root.LinguaDeck = { normalize, validate, compact, sample, FORMAT, MIN_WORDS, MAX_WORDS, MIN_CATS };
  root.LinguaGame = { mount, _engine: { deal, solve, newGame, legalMoves, doMove, draw, won, clone } };
})(window);
