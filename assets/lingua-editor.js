/* lingua-editor.js
   Deck editor for lingua.html: categories (3–8 words each), word + translation per row,
   live checks, autosave in localStorage, JSON file download / open.

   LinguaEditor.mount(el, { t, onPlay(deck), onChange(deck, ok) }) -> { deck(), ok() }
   Enter jumps word -> translation -> next row (a new row if there is room);
   pasting several lines into a word field ("word - translation", tab or ";") fills rows.
*/
(function () {
  'use strict';

  const STORE_KEY = 'lingua-deck';
  const { MIN_WORDS, MAX_WORDS, MAX_SEQ } = LinguaDeck;
  const maxOf = (c) => (c.type === 'seq' ? MAX_SEQ : MAX_WORDS);

  function esc(s) {
    return String(s ?? '').replace(/[&<>"']/g, (ch) => ({
      '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#039;',
    }[ch]));
  }

  const IMG_ICON = '<svg viewBox="0 0 24 24" aria-hidden="true"><rect x="3" y="5" width="18" height="14" rx="2"/><circle cx="9" cy="10" r="1.8"/><path d="m4 18 5.5-5.5 4 4 2.5-2.5L20 18"/></svg>';

  // a picture from the computer, shrunk to 240px and stored as JPEG in the deck
  function shrink(file, done) {
    const r = new FileReader();
    r.onload = () => {
      const im = new Image();
      im.onload = () => {
        const k = Math.min(1, 240 / Math.max(im.width, im.height));
        const c = document.createElement('canvas');
        c.width = Math.max(1, Math.round(im.width * k));
        c.height = Math.max(1, Math.round(im.height * k));
        const x = c.getContext('2d');
        x.fillStyle = '#fff';
        x.fillRect(0, 0, c.width, c.height);
        x.drawImage(im, 0, 0, c.width, c.height);
        done(c.toDataURL('image/jpeg', 0.82));
      };
      im.onerror = () => done(null);
      im.src = r.result;
    };
    r.onerror = () => done(null);
    r.readAsDataURL(file);
  }

  const blankCat = () => ({ name: '', t: '', type: '', cards: Array.from({ length: MIN_WORDS }, () => ({ w: '', t: '' })) });
  const blankDeck = () => ({ title: '', learn: '', native: '', categories: [blankCat(), blankCat()] });

  // translations from the built-in sample may be objects; the editor works with strings only
  const asText = (v) => (v && typeof v === 'object' ? (Object.values(v)[0] || '') : (v || ''));

  function toModel(deck) {
    return {
      title: deck.title || '',
      learn: deck.learn || '',
      native: deck.native || '',
      categories: deck.categories.map((c) => ({
        name: c.name || '',
        t: asText(c.t),
        type: c.type === 'seq' ? 'seq' : '',
        // a compound is edited as "warten + auf"
        cards: c.cards.map((w) => {
          const o = { w: w.w2 ? `${w.w} + ${w.w2}` : (w.w || ''), t: asText(w.t) };
          if (w.img) { o.img = w.img; o.imgPair = !!w.imgPair; }
          return o;
        }),
      })),
    };
  }

  function load() {
    try {
      const raw = localStorage.getItem(STORE_KEY);
      if (!raw) return null;
      const d = LinguaDeck.normalize(JSON.parse(raw));
      return d ? toModel(d) : null;
    } catch (e) { return null; }
  }

  function mount(el, opts) {
    const t = opts.t || ((k) => k);
    let model = load() || toModel(opts.initial || blankDeck());
    let check = { ok: false, errors: [] };

    el.classList.add('lgx');
    el.innerHTML = `
      <p class="lgx-help">${esc(t('lingua.ed.help'))}</p>
      <div class="lgx-meta">
        <label><span>${esc(t('lingua.ed.deckName'))}</span><input class="lgx-in" data-k="title" maxlength="80"></label>
        <label><span>${esc(t('lingua.ed.learn'))}</span><input class="lgx-in" data-k="learn" maxlength="20" placeholder="es"></label>
        <label><span>${esc(t('lingua.ed.native'))}</span><input class="lgx-in" data-k="native" maxlength="20" placeholder="ru"></label>
      </div>
      <div class="lgx-cats"></div>
      <button type="button" class="lgx-add lgx-add--cat">${esc(t('lingua.ed.addCat'))}</button>
      <ul class="lgx-status" aria-live="polite"></ul>
      <div class="lgx-btns">
        <button type="button" class="lg-btn lg-btn--main" data-act="play">${esc(t('lingua.ed.play'))}</button>
        <button type="button" class="lg-btn" data-act="save">${esc(t('lingua.ed.download'))}</button>
        <button type="button" class="lg-btn" data-act="open">${esc(t('lingua.ed.open'))}</button>
        <button type="button" class="lg-btn" data-act="clear">${esc(t('lingua.ed.new'))}</button>
        <input type="file" class="lgx-file" accept=".json,application/json">
        <input type="file" class="lgx-file lgx-imgfile" accept="image/*">
      </div>`;

    const catsEl = el.querySelector('.lgx-cats');
    const statusEl = el.querySelector('.lgx-status');
    const fileIn = el.querySelector('.lgx-file');
    const imgIn = el.querySelector('.lgx-imgfile');
    let imgFor = null;   // { ci, wi } of the row that waits for a picture
    const playBtn = el.querySelector('[data-act="play"]');
    const saveBtn = el.querySelector('[data-act="save"]');

    function renderMeta() {
      for (const k of ['title', 'learn', 'native']) el.querySelector(`[data-k="${k}"]`).value = model[k];
    }

    function rowHtml(ci, wi, w) {
      return `
        <div class="lgx-row" data-ci="${ci}" data-wi="${wi}">
          <input class="lgx-in" data-f="w" value="${esc(w.w)}" maxlength="40" placeholder="${esc(t('lingua.ed.word'))}"${model.learn ? ` lang="${esc(model.learn)}"` : ''} autocomplete="off" spellcheck="false">
          <input class="lgx-in" data-f="t" value="${esc(w.t)}" maxlength="80" placeholder="${esc(t('lingua.ed.tr'))}" autocomplete="off">
          <button type="button" class="lgx-imgbtn" data-act="img" title="${esc(t('lingua.ed.img'))}" aria-label="${esc(t('lingua.ed.img'))}">${w.img ? `<img src="${esc(w.img)}" alt="">` : IMG_ICON}</button>
          <button type="button" class="lgx-x" data-act="delWord" title="${esc(t('lingua.ed.delWord'))}" aria-label="${esc(t('lingua.ed.delWord'))}">×</button>
        </div>
        ${w.img ? `<div class="lgx-imgopts" data-ci="${ci}" data-wi="${wi}">
          <label><input type="checkbox" data-f="imgPair"${w.imgPair ? ' checked' : ''}> ${esc(t('lingua.ed.imgPair'))}</label>
          <button type="button" class="lgx-add" data-act="delImg">${esc(t('lingua.ed.imgDel'))}</button>
        </div>` : ''}`;
    }

    function renderCats() {
      catsEl.innerHTML = model.categories.map((c, ci) => `
        <div class="lgx-cat" data-ci="${ci}">
          <div class="lgx-row lgx-row--head" data-ci="${ci}">
            <input class="lgx-in" data-f="name" value="${esc(c.name)}" maxlength="40" placeholder="${esc(t('lingua.ed.catName'))}" autocomplete="off">
            <input class="lgx-in" data-f="ct" value="${esc(c.t)}" maxlength="80" placeholder="${esc(t('lingua.ed.tr'))}" autocomplete="off">
            <span></span>
            <button type="button" class="lgx-x" data-act="delCat" title="${esc(t('lingua.ed.delCat'))}" aria-label="${esc(t('lingua.ed.delCat'))}">×</button>
          </div>
          ${c.cards.map((w, wi) => rowHtml(ci, wi, w)).join('')}
          <div class="lgx-cat__foot">
            <button type="button" class="lgx-add" data-act="addWord"${c.cards.length >= maxOf(c) ? ' hidden' : ''}>${esc(t('lingua.ed.addWord'))}</button>
            <label class="lgx-seq"><input type="checkbox" data-f="seq"${c.type === 'seq' ? ' checked' : ''}> ${esc(t('lingua.ed.seq'))}</label>
            <span class="lgx-count"></span>
          </div>
        </div>`).join('');
      refresh();
    }

    // checks + counters + error marks, without touching the inputs
    function refresh() {
      const deck = LinguaDeck.normalize(model);
      check = LinguaDeck.validate(deck);
      model.categories.forEach((c, ci) => {
        const box = catsEl.querySelector(`.lgx-cat[data-ci="${ci}"]`);
        if (!box) return;
        const filled = c.cards.filter((w) => w.w.trim()).length;
        const cnt = box.querySelector('.lgx-count');
        cnt.textContent = t('lingua.ed.count', { n: filled, min: MIN_WORDS, max: maxOf(c) });
        cnt.classList.toggle('is-bad', filled < MIN_WORDS || filled > maxOf(c));
        box.querySelector('[data-act="addWord"]').hidden = c.cards.length >= maxOf(c);
      });
      for (const n of catsEl.querySelectorAll('.is-bad')) n.classList.remove('is-bad');
      for (const e of check.errors) {
        if (e.ci == null) continue;
        const box = catsEl.querySelector(`.lgx-cat[data-ci="${e.ci}"]`);
        if (!box) continue;
        if (e.code === 'few' || e.code === 'many' || e.code === 'seqMany') box.classList.add('is-bad');
        if (e.code === 'catName' || (e.code === 'long' && e.wi == null)) box.querySelector('[data-f="name"]').classList.add('is-bad');
        if (e.wi != null) {
          const inp = box.querySelector(`.lgx-row[data-wi="${e.wi}"] [data-f="w"]`);
          if (inp) inp.classList.add('is-bad');
        }
      }
      const msgs = check.errors.map((e) => t('lingua.err.' + e.code, e));
      const uniq = [...new Set(msgs)];
      if (check.ok) {
        const cards = deck.categories.reduce((s, c) => s + c.cards.filter((w) => w.w).length, 0);
        statusEl.innerHTML = `<li class="is-ok">${esc(t('lingua.ed.ok', { cats: deck.categories.length, cards }))}</li>`;
      } else {
        statusEl.innerHTML = uniq.slice(0, 6).map((m) => `<li>${esc(m)}</li>`).join('')
          + (uniq.length > 6 ? `<li>…</li>` : '');
      }
      playBtn.disabled = !check.ok;
      saveBtn.disabled = !check.ok;
      try { localStorage.setItem(STORE_KEY, JSON.stringify(model)); } catch (e) { /* ignore */ }
      if (opts.onChange) opts.onChange(LinguaDeck.compact(deck), check.ok);
    }

    function focusCell(ci, wi, f) {
      const inp = catsEl.querySelector(`.lgx-row[data-ci="${ci}"][data-wi="${wi}"] [data-f="${f}"]`);
      if (inp) inp.focus();
    }

    // ---------- Events ----------

    el.addEventListener('input', (e) => {
      const inp = e.target;
      if (inp.dataset.k) { model[inp.dataset.k] = inp.value; refresh(); return; }
      if (inp.dataset.f === 'imgPair') {
        const o = inp.closest('.lgx-imgopts');
        model.categories[Number(o.dataset.ci)].cards[Number(o.dataset.wi)].imgPair = inp.checked;
        refresh();
        return;
      }
      if (inp.dataset.f === 'seq') {
        const c = model.categories[Number(inp.closest('.lgx-cat').dataset.ci)];
        c.type = inp.checked ? 'seq' : '';
        renderCats();
        return;
      }
      const row = inp.closest('.lgx-row');
      if (!row) return;
      const ci = Number(row.dataset.ci);
      const c = model.categories[ci];
      if (inp.dataset.f === 'name') c.name = inp.value;
      else if (inp.dataset.f === 'ct') c.t = inp.value;
      else c.cards[Number(row.dataset.wi)][inp.dataset.f] = inp.value;
      refresh();
    });

    el.addEventListener('keydown', (e) => {
      if (e.key !== 'Enter' || e.isComposing) return;
      const inp = e.target;
      const row = inp.closest && inp.closest('.lgx-row');
      if (!row) return;
      e.preventDefault();
      const ci = Number(row.dataset.ci);
      const c = model.categories[ci];
      if (inp.dataset.f === 'name') { inp.parentNode.querySelector('[data-f="ct"]').focus(); return; }
      if (inp.dataset.f === 'ct') { focusCell(ci, 0, 'w'); return; }
      const wi = Number(row.dataset.wi);
      if (inp.dataset.f === 'w') { focusCell(ci, wi, 't'); return; }
      if (wi + 1 < c.cards.length) { focusCell(ci, wi + 1, 'w'); return; }
      if (c.cards.length < MAX_WORDS) {
        c.cards.push({ w: '', t: '' });
        renderCats();
        focusCell(ci, wi + 1, 'w');
      }
    });

    // several lines pasted into a word field become rows
    el.addEventListener('paste', (e) => {
      const inp = e.target;
      if (inp.dataset.f !== 'w') return;
      const text = (e.clipboardData || window.clipboardData).getData('text');
      const lines = text.split(/\r?\n/).map((s) => s.trim()).filter(Boolean);
      if (lines.length < 2) return;
      e.preventDefault();
      const row = inp.closest('.lgx-row');
      const ci = Number(row.dataset.ci);
      const c = model.categories[ci];
      let wi = Number(row.dataset.wi);
      for (const line of lines) {
        if (wi >= MAX_WORDS) break;
        const m = line.split(/\t|;|\s[-–—=]\s/);
        const w = { w: (m[0] || '').trim(), t: m.slice(1).join(', ').trim() };
        if (wi < c.cards.length) c.cards[wi] = w; else c.cards.push(w);
        wi++;
      }
      renderCats();
      focusCell(ci, Math.min(wi, c.cards.length) - 1, 't');
    });

    el.addEventListener('click', (e) => {
      const b = e.target.closest('button');
      if (!b) return;
      const act = b.dataset.act || (b.classList.contains('lgx-add--cat') ? 'addCat' : '');
      const row = b.closest('.lgx-row');
      const box = b.closest('.lgx-cat');
      const ci = box ? Number(box.dataset.ci) : -1;
      if (act === 'img') {
        imgFor = { ci, wi: Number(row.dataset.wi) };
        imgIn.value = '';
        imgIn.click();
        return;
      }
      if (act === 'delImg') {
        const o = b.closest('.lgx-imgopts');
        const w = model.categories[ci].cards[Number(o.dataset.wi)];
        delete w.img;
        delete w.imgPair;
        renderCats();
        return;
      }
      if (act === 'addCat') {
        model.categories.push(blankCat());
        renderCats();
        const last = catsEl.querySelector('.lgx-cat:last-child [data-f="name"]');
        if (last) last.focus();
      } else if (act === 'delCat') {
        const c = model.categories[ci];
        const empty = !c.name && c.cards.every((w) => !w.w && !w.t);
        if (!empty && !window.confirm(t('lingua.ed.confirmDelCat', { cat: c.name || `#${ci + 1}` }))) return;
        model.categories.splice(ci, 1);
        renderCats();
      } else if (act === 'addWord') {
        const c = model.categories[ci];
        if (c.cards.length >= MAX_WORDS) return;
        c.cards.push({ w: '', t: '' });
        renderCats();
        focusCell(ci, c.cards.length - 1, 'w');
      } else if (act === 'delWord') {
        model.categories[ci].cards.splice(Number(row.dataset.wi), 1);
        renderCats();
      } else if (act === 'play') {
        if (check.ok && opts.onPlay) opts.onPlay(LinguaDeck.compact(LinguaDeck.normalize(model)));
      } else if (act === 'save') {
        download();
      } else if (act === 'open') {
        fileIn.value = '';
        fileIn.click();
      } else if (act === 'clear') {
        if (!window.confirm(t('lingua.ed.confirmNew'))) return;
        model = blankDeck();
        renderMeta();
        renderCats();
      }
    });

    imgIn.addEventListener('change', () => {
      const file = imgIn.files && imgIn.files[0];
      const target = imgFor;
      if (!file || !target) return;
      shrink(file, (url) => {
        const w = model.categories[target.ci] && model.categories[target.ci].cards[target.wi];
        if (!url || !w) return;
        w.img = url;
        renderCats();
      });
    });

    fileIn.addEventListener('change', () => {
      const f = fileIn.files && fileIn.files[0];
      if (!f) return;
      const r = new FileReader();
      r.onload = () => {
        let d = null;
        try { d = LinguaDeck.normalize(JSON.parse(String(r.result))); } catch (e) { d = null; }
        if (!d) { window.alert(t('lingua.err.badFile')); return; }
        model = toModel(d);
        renderMeta();
        renderCats();
      };
      r.readAsText(f);
    });

    function download() {
      if (!check.ok) return;
      const deck = LinguaDeck.compact(LinguaDeck.normalize(model));
      const json = JSON.stringify(deck, null, 2);
      const blob = new Blob([json], { type: 'application/json' });
      const name = (deck.title || 'lingua-deck').replace(/[\\/:*?"<>|]+/g, '').replace(/\s+/g, '-').slice(0, 60) || 'lingua-deck';
      const a = document.createElement('a');
      a.href = URL.createObjectURL(blob);
      a.download = `${name}.json`;
      document.body.append(a);
      a.click();
      a.remove();
      setTimeout(() => URL.revokeObjectURL(a.href), 2000);
    }

    renderMeta();
    renderCats();

    return {
      deck: () => LinguaDeck.compact(LinguaDeck.normalize(model)),
      ok: () => check.ok,
    };
  }

  window.LinguaEditor = { mount, toModel };
})();
