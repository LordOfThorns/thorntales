/* lingua-page.js
   lingua.html: the trial game (sample deck or the reader's own deck from the editor) and the editor.
*/
(function () {
  'use strict';

  const t = (k, vars) => I18n.t(k, vars);
  const pick = (v) => I18n.pick(v);
  const DIFF_KEY = 'lingua-diff';

  const sample = LinguaDeck.sample(I18n.lang);
  const select = document.getElementById('lingua-deck');
  let mine = null;   // the editor's deck while it is valid

  let diff = 'normal';
  try { diff = localStorage.getItem(DIFF_KEY) || 'normal'; } catch (e) { /* ignore */ }

  const gameEl = document.getElementById('lingua-game');
  const game = LinguaGame.mount(gameEl, { deck: sample, t, pick, difficulty: diff });
  gameEl.querySelector('.lg-select').addEventListener('change', (e) => {
    try { localStorage.setItem(DIFF_KEY, e.target.value); } catch (err) { /* ignore */ }
  });

  function fillSelect() {
    const cur = select.value || 'sample';
    const mineLabel = mine && mine.title ? `${t('lingua.deckMine')}: ${mine.title}` : t('lingua.deckMine');
    select.innerHTML = `
      <option value="sample">${esc(sample.title)}</option>
      <option value="mine"${mine ? '' : ' disabled'}>${esc(mineLabel)}</option>`;
    select.value = cur === 'mine' && mine ? 'mine' : 'sample';
  }

  select.addEventListener('change', () => {
    game.setDeck(select.value === 'mine' && mine ? mine : sample);
  });

  LinguaEditor.mount(document.getElementById('lingua-editor'), {
    t,
    initial: sample,
    onChange(deck, ok) {
      mine = ok ? deck : null;
      fillSelect();
    },
    onPlay(deck) {
      mine = deck;
      fillSelect();
      select.value = 'mine';
      game.setDeck(deck);
      document.getElementById('play').scrollIntoView({ behavior: 'smooth', block: 'start' });
    },
  });
  fillSelect();

  function esc(s) {
    return String(s ?? '').replace(/[&<>"']/g, (ch) => ({
      '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#039;',
    }[ch]));
  }
})();
