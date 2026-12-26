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
  const DIFF_KEY = 'lingua-diff';

  const home = document.getElementById('home');
  const gameScreen = document.getElementById('game');
  const list = home.querySelector('.decks');
  const fileIn = document.getElementById('file');
  const toastEl = document.querySelector('.toast');
  let game = null;

  function load() {
    try {
      const arr = JSON.parse(localStorage.getItem(STORE) || '[]');
      return Array.isArray(arr) ? arr.map(LinguaDeck.normalize).filter(Boolean) : [];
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

  // ---------- Deck list ----------

  function renderList() {
    const decks = load();
    const item = (deck, i) => `
      <li class="deck">
        <button type="button" class="deck__open" data-i="${i}">
          <span class="deck__title">${esc(deck.title || '—')}</span>
          <span class="deck__meta">${esc(t('lingua.app.cats', { n: deck.categories.length }))}${deck.learn ? ` · ${esc(deck.learn)}` : ''}</span>
        </button>
        ${i >= 0 ? `<button type="button" class="deck__del" data-del="${i}" aria-label="${esc(t('lingua.app.delete'))}" title="${esc(t('lingua.app.delete'))}">×</button>` : ''}
      </li>`;
    list.innerHTML = item(LinguaDeck.sample(I18n.lang), -1) + decks.map(item).join('');
  }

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
    openDeck(i < 0 ? LinguaDeck.sample(I18n.lang) : load()[i]);
  });

  // ---------- Game ----------

  function openDeck(deck) {
    if (!deck) return;
    home.hidden = true;
    gameScreen.hidden = false;
    gameScreen.querySelector('.app-title').textContent = deck.title || '';
    window.scrollTo(0, 0);
    if (!game) {
      let diff = 'normal';
      try { diff = localStorage.getItem(DIFF_KEY) || 'normal'; } catch (e) { /* ignore */ }
      game = LinguaGame.mount(document.getElementById('board'), { deck, t, pick, difficulty: diff });
      document.querySelector('#board .lg-select').addEventListener('change', (e) => {
        try { localStorage.setItem(DIFF_KEY, e.target.value); } catch (err) { /* ignore */ }
      });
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
    deck = LinguaDeck.compact(deck);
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
