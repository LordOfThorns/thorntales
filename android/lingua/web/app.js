/* app.js
   Android shell of Solitaire Lingua: the deck list (built-in sample + decks opened from files,
   kept in localStorage) and the game screen. MainActivity calls LinguaApp.receive(text) with
   the contents of an opened deck file and LinguaApp.back() on the back button.
*/
(function () {
  'use strict';

  const t = (k, vars) => I18n.t(k, vars);
  const pick = (v) => I18n.pick(v);
  const STORE = 'lingua-decks';
  const PREFS = 'lingua-app-prefs';

  const home = document.getElementById('home');
  const gameScreen = document.getElementById('game');
  const list = home.querySelector('.decks');
  const fileIn = document.getElementById('file');
  const toastEl = document.querySelector('.toast');
  let game = null;

  // decks opened from files; "added" (ms) is kept next to the deck for sorting by date
  function load() {
    try {
      const arr = JSON.parse(localStorage.getItem(STORE) || '[]');
      if (!Array.isArray(arr)) return [];
      return arr.map((raw) => {
        const d = LinguaDeck.normalize(raw);
        if (d) d.added = Number(raw.added) || 0;
        return d;
      }).filter(Boolean);
    } catch (e) { return []; }
  }
  function save(decks) {
    try { localStorage.setItem(STORE, JSON.stringify(decks)); } catch (e) { /* ignore */ }
  }

  function esc(s) {
    return String(s ?? '').replace(/[&<>"']/g, (ch) => ({
      '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#039;',
    }[ch]));
  }

  let prefs = {};   // {theme: 'dark'|'light', lang: ''|code, sort: 'date'|'name'}
  try { prefs = JSON.parse(localStorage.getItem(PREFS) || '{}') || {}; } catch (e) { prefs = {}; }
  function setPref(k, v) {
    prefs[k] = v;
    try { localStorage.setItem(PREFS, JSON.stringify(prefs)); } catch (e) { /* ignore */ }
  }

  // ---------- Theme ----------

  const themeBtn = home.querySelector('.app-theme');
  function applyTheme() {
    const light = prefs.theme === 'light';
    document.documentElement.dataset.theme = light ? 'light' : 'dark';
    themeBtn.setAttribute('aria-pressed', String(light));
    themeBtn.title = t('lingua.app.theme');
    themeBtn.setAttribute('aria-label', t('lingua.app.theme'));
  }
  themeBtn.addEventListener('click', () => {
    setPref('theme', prefs.theme === 'light' ? 'dark' : 'light');
    applyTheme();
  });
  applyTheme();

  // ---------- Deck list ----------

  const filterBox = home.querySelector('.deck-filter');
  const sortSel = home.querySelector('.deck-sort');

  function langName(code) {
    try {
      const n = new Intl.DisplayNames([I18n.lang], { type: 'language' }).of(code);
      if (n && n !== code) return n.charAt(0).toUpperCase() + n.slice(1);
    } catch (e) { /* old WebView */ }
    return code.toUpperCase();
  }

  function renderList() {
    const decks = load();
    // every deck as {deck, i (index in storage, -1 = built-in), sid, n (order among built-ins)}
    let all = LinguaDeck.SAMPLE_IDS.map((id, n) => ({ deck: LinguaDeck.sample(I18n.lang, id), i: -1, sid: id, n }))
      .concat(decks.map((d, i) => ({ deck: d, i, n: 0 })));

    // language filter: only languages there are decks for; hidden while there is just one
    const langs = [...new Set(all.map((x) => x.deck.learn).filter(Boolean))]
      .sort((a, b) => langName(a).localeCompare(langName(b), I18n.lang));
    const cur = langs.includes(prefs.lang) ? prefs.lang : '';
    filterBox.hidden = langs.length < 2;
    filterBox.innerHTML = ['', ...langs].map((l) =>
      `<button type="button" data-lang-filter="${esc(l)}" aria-pressed="${l === cur}">${esc(l ? langName(l) : t('lingua.app.all'))}</button>`).join('');
    if (cur) all = all.filter((x) => x.deck.learn === cur);

    // order: newest opened files first, then the built-ins in their own order; or by title
    sortSel.value = prefs.sort === 'name' ? 'name' : 'date';
    if (sortSel.value === 'name') {
      all.sort((a, b) => (a.deck.title || '').localeCompare(b.deck.title || '', I18n.lang, { sensitivity: 'base' }));
    } else {
      const when = (x) => (x.i >= 0 ? x.deck.added || 1 : 0);
      all.sort((a, b) => when(b) - when(a) || a.n - b.n);
    }

    const item = (deck, i, sid) => `
      <li class="deck">
        <button type="button" class="deck__open" data-i="${i}"${sid ? ` data-sample="${sid}"` : ''}>
          <span class="deck__title">${esc(deck.title || '—')}</span>
          <span class="deck__meta">${esc(t('lingua.app.cats', { n: deck.categories.length }))}${deck.learn ? ` · ${esc(langName(deck.learn))}` : ''}</span>
        </button>
        ${i >= 0 ? `<button type="button" class="deck__del" data-del="${i}" aria-label="${esc(t('lingua.app.delete'))}" title="${esc(t('lingua.app.delete'))}">×</button>` : ''}
      </li>`;
    list.innerHTML = all.map((x) => item(x.deck, x.i, x.sid)).join('');
  }

  filterBox.addEventListener('click', (e) => {
    const b = e.target.closest('[data-lang-filter]');
    if (!b) return;
    setPref('lang', b.dataset.langFilter);
    renderList();
  });
  sortSel.addEventListener('change', () => {
    setPref('sort', sortSel.value);
    renderList();
  });

  list.addEventListener('click', (e) => {
    const del = e.target.closest('[data-del]');
    if (del) {
      const decks = load();
      const d = decks[Number(del.dataset.del)];
      if (d && window.confirm(t('lingua.app.confirmDelete', { title: d.title || '—' }))) {
        decks.splice(Number(del.dataset.del), 1);
        save(decks);
        renderList();
      }
      return;
    }
    const open = e.target.closest('[data-i]');
    if (!open) return;
    const i = Number(open.dataset.i);
    openDeck(i < 0 ? LinguaDeck.sample(I18n.lang, open.dataset.sample) : load()[i]);
  });

  // ---------- Game ----------

  function openDeck(deck) {
    if (!deck) return;
    home.hidden = true;
    gameScreen.hidden = false;
    gameScreen.querySelector('.app-title').textContent = deck.title || '';
    window.scrollTo(0, 0);
    if (!game) {
      game = LinguaGame.mount(document.getElementById('board'), { deck, t, pick });
    } else game.setDeck(deck);
  }

  function showHome() {
    gameScreen.hidden = true;
    home.hidden = false;
    renderList();
  }

  gameScreen.querySelector('.app-back').addEventListener('click', showHome);

  // ---------- Files ----------

  let toastTimer = 0;
  function toast(msg) {
    toastEl.textContent = msg;
    toastEl.hidden = false;
    clearTimeout(toastTimer);
    toastTimer = setTimeout(() => { toastEl.hidden = true; }, 3200);
  }

  function receive(text) {
    let deck = null;
    try { deck = LinguaDeck.normalize(JSON.parse(String(text || ''))); } catch (e) { deck = null; }
    const check = LinguaDeck.validate(deck);
    if (!check.ok) {
      const e = check.errors[0];
      toast(t('lingua.err.' + e.code, e));
      return;
    }
    deck = { ...LinguaDeck.compact(deck), added: Date.now() };
    const decks = load();
    const same = decks.findIndex((d) => d.title === deck.title);
    if (same >= 0) decks[same] = deck; else decks.push(deck);
    save(decks);
    renderList();
    toast(t('lingua.app.added', { title: deck.title || '—' }));
    openDeck(deck);
  }

  document.getElementById('open').addEventListener('click', () => {
    if (window.LinguaAndroid) window.LinguaAndroid.pickFile();
    else { fileIn.value = ''; fileIn.click(); }   // in a desktop browser while testing
  });
  fileIn.addEventListener('change', () => {
    const f = fileIn.files && fileIn.files[0];
    if (!f) return;
    const r = new FileReader();
    r.onload = () => receive(r.result);
    r.readAsText(f);
  });

  // ---------- Language ----------

  const langBox = home.querySelector('.app-lang');
  langBox.innerHTML = I18n.langs.map((l) =>
    `<button type="button" data-lang="${l}" aria-pressed="${l === I18n.lang}">${l.toUpperCase()}</button>`).join('');
  langBox.addEventListener('click', (e) => {
    const b = e.target.closest('[data-lang]');
    if (b) I18n.setLang(b.dataset.lang);
  });

  window.LinguaApp = {
    receive,
    back() {
      if (!gameScreen.hidden) { showHome(); return true; }
      return false;
    },
  };

  renderList();
})();
