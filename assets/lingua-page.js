/* lingua-page.js
   lingua.html: the trial game (a built-in sample deck or the reader's own deck from the editor) and the editor.
*/
(function () {
  'use strict';

  const t = (k, vars) => I18n.t(k, vars);
  const pick = (v) => I18n.pick(v);

  const samples = {};
  for (const id of LinguaDeck.SAMPLE_IDS) samples[id] = LinguaDeck.sample(I18n.lang, id);
  const first = LinguaDeck.SAMPLE_IDS[0];
  const select = document.getElementById('lingua-deck');
  let mine = null;   // the editor's deck while it is valid

  const gameEl = document.getElementById('lingua-game');
  const game = LinguaGame.mount(gameEl, { deck: samples[first], t, pick });

  function fillSelect() {
    const cur = select.value || first;
    const mineLabel = mine && mine.title ? `${t('lingua.deckMine')}: ${mine.title}` : t('lingua.deckMine');
    select.innerHTML = LinguaDeck.SAMPLE_IDS.map((id) => `<option value="${id}">${esc(samples[id].title)}</option>`).join('')
      + `<option value="mine"${mine ? '' : ' disabled'}>${esc(mineLabel)}</option>`;
    select.value = cur === 'mine' ? (mine ? 'mine' : first) : (samples[cur] ? cur : first);
  }

  select.addEventListener('change', () => {
    game.setDeck(select.value === 'mine' && mine ? mine : samples[select.value] || samples[first]);
  });

  LinguaEditor.mount(document.getElementById('lingua-editor'), {
    t,
    initial: samples[first],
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
