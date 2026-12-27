/* lingua-game.js
   Solitaire Lingua: a patience game with word categories.
   Shared by lingua.html and the Android app (android/lingua), so it has no site dependencies:
   strings come through opts.t(key, vars), translation objects through opts.pick(value).

   Deck file (JSON):
     { "format": "thorntales-lingua", "version": 1, "title": "...", "learn": "de", "native": "ru",
       "categories": [ { "name": "Obst", "t": "Фрукты", "cards": [ { "w": "der Apfel", "t": "яблоко" }, ... ] },
                       { "name": "Zahlen", "type": "seq", "cards": [ ...in order... ] },
                       { "name": "Verben", "cards": [ { "w": "warten", "w2": "auf", "t": "ждать" } ] } ] }
   A category holds 3 to 8 words (an ordered "seq" category 3 to 4); a deck needs at least 2 categories.
   A word with w2 is a compound card: it is dealt as two halves that must be put together first.
   In the editor a compound is typed as "warten + auf".

   Rules: columns of cards (only the top one face up), a stock you draw from one by one, 4 slots.
   A category card opens an empty slot; then the words of that category go onto it (an ordered
   category only in its order). When all words are in, the stack leaves and the slot is free.
   In the columns a word goes onto a word of the same category; a category card may go onto a word
   of its category, but then nothing except a joker goes onto it and it leaves only to a slot; a run of
   one category moves together; anything may go into an empty column. Nothing goes onto a lone
   half except its other half. A joker (bought for blots) takes any card; when it is uncovered
   again, it breaks. Every move and every draw costs one move; the budget comes from a greedy
   solver that plays the same deal several times with random choices (hard = its best run).

   LinguaDeck.normalize(raw) / validate(deck) / compact(deck) / sample(lang, id) / SAMPLE_IDS
   LinguaBlots.get() / add(n) / spend(n) / on(fn)       ink blots, kept in localStorage
   LinguaGame.mount(el, { deck, t, pick, difficulty, mode }) -> { setDeck(deck), newDeal(), restart(), destroy() }
   Modes: classic, knock (3 wrong drops lose, cards are only dragged), speed (lingua-speed.js).
*/
(function (root) {
  'use strict';

  const FORMAT = 'thorntales-lingua';
  const MIN_WORDS = 3;
  const MAX_WORDS = 8;
  const MAX_SEQ = 4;
  const MIN_CATS = 2;
  const MAX_CATS = 60;
  const MAX_LEN = 40;
  const MAX_IMG = 400000;     // a picture as a data URL, already shrunk by the editor
  const SLOTS = 4;
  // q: which quantile of the solver's runs sets the budget, slack: a factor on it
  const DIFF = {
    easy:   { cats: 4, q: 0.35, slack: 1.04 },
    normal: { cats: 5, q: 0.1, slack: 1 },
    hard:   { cats: 6, q: 0,   slack: 1 },
  };
  const RUNS = 20;            // solver runs per deal
  const STREAK_N = 6;         // moves in a row that earn blots
  const STREAK_PRIZE = 5;
  const START_BLOTS = 15;
  const PRICES = { hint: 5, undo: 5, joker: 15, moves: 40, tip: 3 };
  const KNOCK_TIPS = 3;       // free translations per game on the tightrope, then they cost blots
  const BUY_MOVES = 5;
  const KNOCK_LIVES = 3;
  const MODES = ['classic', 'knock', 'speed'];

  // =====================================================
  // Deck
  // =====================================================

  const clean = (v) => (typeof v === 'string' ? v.replace(/\s+/g, ' ').trim()
    : typeof v === 'number' ? String(v) : '');
  // a translation is a string, or { ru, en, de }
  const cleanTr = (v) => (v && typeof v === 'object' ? v : clean(v));

  // "warten + auf" -> { w: "warten", w2: "auf" }
  function splitWord(w, w2) {
    w = clean(w);
    w2 = clean(w2);
    if (!w2) {
      const m = w.split(/\s+\+\s+/);
      if (m.length === 2 && m[0] && m[1]) { w = m[0]; w2 = m[1]; }
    }
    return { w, w2 };
  }

  function normalize(raw) {
    if (!raw || typeof raw !== 'object' || !Array.isArray(raw.categories)) return null;
    return {
      format: FORMAT,
      version: 1,
      title: clean(raw.title),
      learn: clean(raw.learn),
      native: clean(raw.native),
      categories: raw.categories.map((c) => {
        const out = {
          name: clean(c && c.name),
          t: cleanTr(c && c.t),
          cards: Array.isArray(c && c.cards)
            ? c.cards.map((x) => {
              const { w, w2 } = splitWord(x && x.w, x && x.w2);
              const o = { w, t: cleanTr(x && x.t) };
              const img = x && typeof x.img === 'string' && /^data:image\/[a-z+]+;base64,/.test(x.img) && x.img.length < MAX_IMG ? x.img : '';
              if (img) {
                // a picture card; with imgPair it is dealt as two halves: the picture and the word
                o.img = img;
                if (x.imgPair) o.imgPair = true;
              } else if (w2) o.w2 = w2;
              return o;
            })
            : [],
        };
        if (c && (c.type === 'seq' || c.seq === true)) out.type = 'seq';
        return out;
      }),
    };
  }

  const fullWord = (x) => (x.w2 ? `${x.w} ${x.w2}` : x.w);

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
      if (c.type === 'seq' && filled > MAX_SEQ) errors.push({ code: 'seqMany', cat: label, ci, n: MAX_SEQ });
      else if (filled > MAX_WORDS) errors.push({ code: 'many', cat: label, ci });
      c.cards.forEach((w, wi) => {
        if (!w.w) {
          // empty rows are dropped; a translation without its word is a slip
          if (w.img) errors.push({ code: 'imgWord', cat: label, ci, wi });
          else if (w.t) errors.push({ code: 'emptyWord', cat: label, ci, wi });
          return;
        }
        if (w.w.length > MAX_LEN || (w.w2 && w.w2.length > MAX_LEN)) errors.push({ code: 'long', w: fullWord(w), ci, wi });
        const key = fullWord(w).toLocaleLowerCase();
        if (seen.has(key)) errors.push({ code: 'dup', w: fullWord(w), ci, wi });
        else seen.add(key);
      });
    });
    return { ok: errors.length === 0, errors };
  }

  // the deck as it is saved and played: no empty rows
  function compact(deck) {
    return { ...deck, categories: deck.categories.map((c) => ({ ...c, cards: c.cards.filter((w) => w.w) })) };
  }

  // Built-in samples. Hints are "ru|en|de" strings; a missing part falls back to English.
  // A 4th element 'seq' makes an ordered category; "a + b" is a compound card.
  const SAMPLE_ES = [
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
      ['silla', 'стул|chair|Stuhl'], ['cama', 'кровать|bed|Bett'], ['llave', 'ключ|key|Schlüssel']]],
    ['Números', 'Числа по порядку|Numbers in order|Zahlen der Reihe nach', [
      ['uno', 'один|one|eins'], ['dos', 'два|two|zwei'], ['tres', 'три|three|drei'], ['cuatro', 'четыре|four|vier']], 'seq'],
    ['Verbos con preposición', 'Глаголы с предлогом|Verbs with a preposition|Verben mit Präposition', [
      ['pensar + en', 'думать о|to think about|denken an'], ['soñar + con', 'мечтать о|to dream of|träumen von'],
      ['depender + de', 'зависеть от|to depend on|abhängen von'], ['tratar + de', 'пытаться|to try to|versuchen']]],
  ];
  const SAMPLE_DE = [
    ['Obst', 'Фрукты|Fruit', [
      ['der Apfel', 'яблоко|apple'], ['die Birne', 'груша|pear'], ['die Kirsche', 'вишня|cherry'],
      ['die Traube', 'виноград|grape'], ['die Banane', 'банан|banana'], ['die Pflaume', 'слива|plum']]],
    ['Tiere', 'Животные|Animals', [
      ['der Hund', 'собака|dog'], ['die Katze', 'кошка|cat'], ['das Pferd', 'лошадь|horse'],
      ['der Vogel', 'птица|bird'], ['die Maus', 'мышь|mouse'], ['der Fuchs', 'лиса|fox']]],
    ['Kleidung', 'Одежда|Clothes', [
      ['das Hemd', 'рубашка|shirt'], ['die Hose', 'брюки|trousers'], ['der Schuh', 'ботинок|shoe'],
      ['die Jacke', 'куртка|jacket'], ['der Hut', 'шляпа|hat'], ['der Rock', 'юбка|skirt']]],
    ['Küche', 'Кухня|Kitchen', [
      ['der Löffel', 'ложка|spoon'], ['die Gabel', 'вилка|fork'], ['das Messer', 'нож|knife'],
      ['der Teller', 'тарелка|plate'], ['die Tasse', 'чашка|cup']]],
    ['Wetter', 'Погода|Weather', [
      ['der Regen', 'дождь|rain'], ['der Schnee', 'снег|snow'], ['die Sonne', 'солнце|sun'],
      ['der Wind', 'ветер|wind'], ['die Wolke', 'облако|cloud'], ['der Nebel', 'туман|fog']]],
    ['Bewegung', 'Движение|Movement', [
      ['gehen', 'идти|to walk'], ['laufen', 'бежать|to run'], ['springen', 'прыгать|to jump'],
      ['fahren', 'ехать|to ride, to drive'], ['fliegen', 'лететь|to fly'], ['schwimmen', 'плыть|to swim']]],
    ['Zahlen', 'Числа по порядку|Numbers in order', [
      ['eins', 'один|one'], ['zwei', 'два|two'], ['drei', 'три|three'], ['vier', 'четыре|four']], 'seq'],
    ['Farben des Regenbogens', 'Цвета радуги по порядку|Rainbow colours in order', [
      ['rot', 'красный|red'], ['orange', 'оранжевый|orange'], ['gelb', 'жёлтый|yellow'], ['grün', 'зелёный|green']], 'seq'],
    ['Verben mit Präposition', 'Глаголы с предлогом|Verbs with a preposition', [
      ['warten + auf', 'ждать (кого-то)|to wait for'], ['denken + an', 'думать о|to think of'],
      ['Angst haben + vor', 'бояться|to be afraid of'], ['sich freuen + über', 'радоваться (чему-то)|to be glad about'],
      ['träumen + von', 'мечтать о|to dream of']]],
  ];
  // der / die / das: good for the speed mode
  const SAMPLE_ART = [
    ['der', 'мужской род|masculine', [
      ['Tisch', 'стол|table'], ['Stuhl', 'стул|chair'], ['Baum', 'дерево|tree'], ['Mond', 'луна|moon'],
      ['Löffel', 'ложка|spoon'], ['Käse', 'сыр|cheese'], ['Zug', 'поезд|train'], ['Schlüssel', 'ключ|key']]],
    ['die', 'женский род|feminine', [
      ['Lampe', 'лампа|lamp'], ['Sonne', 'солнце|sun'], ['Tür', 'дверь|door'], ['Gabel', 'вилка|fork'],
      ['Milch', 'молоко|milk'], ['Blume', 'цветок|flower'], ['Stadt', 'город|town'], ['Uhr', 'часы|clock']]],
    ['das', 'средний род|neuter', [
      ['Fenster', 'окно|window'], ['Buch', 'книга|book'], ['Messer', 'нож|knife'], ['Haus', 'дом|house'],
      ['Brot', 'хлеб|bread'], ['Auto', 'машина|car'], ['Bett', 'кровать|bed'], ['Wasser', 'вода|water']]],
  ];
  // Vegetables and fruit in pictures (drawn here as small SVGs); a 4th element true = picture + word halves
  const PICS = {
    tomato: '<circle cx="50" cy="56" r="32" fill="#e0412f"/><ellipse cx="38" cy="46" rx="8" ry="5" fill="#f07a68" opacity=".7"/><path d="M50 26l5 8 9-3-6 7 8 4-10 1-1 8-5-7-5 7-1-8-10-1 8-4-6-7 9 3z" fill="#3c8a3a"/><path d="M50 27v-9" stroke="#3c8a3a" stroke-width="3" stroke-linecap="round"/>',
    cucumber: '<g transform="rotate(-35 50 50)"><rect x="12" y="38" width="76" height="25" rx="12.5" fill="#3f8f3a"/><rect x="18" y="42" width="64" height="6" rx="3" fill="#6cb75a" opacity=".6"/><g fill="#2c6b2a"><circle cx="28" cy="56" r="1.8"/><circle cx="42" cy="52" r="1.8"/><circle cx="56" cy="57" r="1.8"/><circle cx="70" cy="52" r="1.8"/></g></g>',
    carrot: '<path d="M64 28c8 4 12 12 8 18L26 86c-3 3-7 0-5-4L54 30c3-4 6-4 10-2z" fill="#f08a24"/><path d="M40 60l8 3M49 47l7 3M32 73l6 2" stroke="#c96a12" stroke-width="2" stroke-linecap="round"/><path d="M66 30c2-10 8-16 16-18M66 30c6-6 14-8 22-6M66 30c-2-8 0-16 6-20" stroke="#3c8a3a" stroke-width="4" stroke-linecap="round" fill="none"/>',
    onion: '<path d="M50 22c4 8 30 22 30 42 0 14-14 22-30 22S20 78 20 64c0-20 26-34 30-42z" fill="#b9658a"/><path d="M50 26c-6 14-14 26-14 40s6 18 14 20M50 26c6 14 14 26 14 40s-6 18-14 20" stroke="#8e4468" stroke-width="2" fill="none"/><path d="M50 22c-2-6 0-12 4-16" stroke="#6aa84f" stroke-width="3" fill="none" stroke-linecap="round"/><path d="M42 86c4 4 12 4 16 0" stroke="#d8c49a" stroke-width="3" fill="none"/>',
    potato: '<path d="M20 56c-2-16 14-28 32-26 18 2 30 14 28 28-2 16-18 22-32 20-14-1-27-8-28-22z" fill="#c49a5c"/><path d="M30 46c6-8 16-10 24-9" stroke="#dcbc84" stroke-width="3" fill="none" stroke-linecap="round"/><g fill="#8b6a3a"><circle cx="38" cy="50" r="2"/><circle cx="58" cy="44" r="1.6"/><circle cx="66" cy="62" r="2"/><circle cx="44" cy="66" r="1.6"/></g>',
    cabbage: '<circle cx="50" cy="54" r="32" fill="#7fbf5e"/><path d="M50 22c-14 10-18 24-14 40M50 22c14 10 18 24 14 40M24 46c10 0 18 6 22 16M76 46c-10 0-18 6-22 16M50 86V56" stroke="#4f9140" stroke-width="2.5" fill="none" stroke-linecap="round"/>',
    pepper: '<path d="M30 40c-6 6-8 22-4 34 4 10 12 14 18 10 4 4 10 4 14 0 6 4 14 0 18-10 4-12 2-28-4-34-6-6-14-4-20-2-8-2-16-4-22 2z" fill="#d8322a"/><path d="M50 40c0 16 0 30-2 44" stroke="#a8231d" stroke-width="2" fill="none"/><path d="M44 38c0-6 4-8 6-8s6 2 6 8z" fill="#3c8a3a"/><path d="M50 30c0-6 2-10 6-12" stroke="#3c8a3a" stroke-width="3.5" fill="none" stroke-linecap="round"/>',
    apple: '<path d="M50 34c-10-8-30-6-32 14-2 22 14 38 24 38 4 0 6-2 8-2s4 2 8 2c10 0 26-16 24-38-2-20-22-22-32-14z" fill="#d6332b"/><path d="M50 34c0-8 2-14 6-18" stroke="#6b4423" stroke-width="3" stroke-linecap="round" fill="none"/><path d="M54 24c6-8 16-8 20-4-6 6-14 8-20 4z" fill="#4c9a3c"/><ellipse cx="34" cy="50" rx="5" ry="9" fill="#f07a6e" opacity=".6"/>',
    pear: '<path d="M50 24c-8 0-10 8-10 16 0 8-16 14-16 30 0 12 12 18 26 18s26-6 26-18c0-16-16-22-16-30 0-8-2-16-10-16z" fill="#c9cf4a"/><path d="M50 24c0-6 2-10 5-13" stroke="#6b4423" stroke-width="3" stroke-linecap="round" fill="none"/><path d="M55 18c5-5 12-5 15-2-5 4-10 5-15 2z" fill="#4c9a3c"/><ellipse cx="38" cy="70" rx="4" ry="8" fill="#e4e88a" opacity=".7"/>',
    cherry: '<path d="M36 60C40 40 50 26 66 16M66 16c0 16 2 30 4 42" stroke="#5a7a2a" stroke-width="3" fill="none" stroke-linecap="round"/><path d="M66 16c6-6 14-6 18-2-6 5-12 6-18 2z" fill="#4c9a3c"/><circle cx="34" cy="70" r="14" fill="#b3122a"/><circle cx="70" cy="68" r="14" fill="#c8182f"/><circle cx="29" cy="65" r="3.5" fill="#fff" opacity=".5"/><circle cx="65" cy="63" r="3.5" fill="#fff" opacity=".5"/>',
    banana: '<path d="M20 38c6 28 28 44 62 36 4-1 4-5 0-6-26 4-44-10-52-32-2-4-11-3-10 2z" fill="#f2cf3a"/><path d="M26 42c8 18 24 28 46 28" stroke="#c9a224" stroke-width="2" fill="none"/><path d="M21 38l-5-6 9-2z" fill="#6b4423"/><path d="M82 74l4 1-2-5z" fill="#6b4423"/>',
    lemon: '<g transform="rotate(-20 50 52)"><ellipse cx="50" cy="52" rx="32" ry="23" fill="#f5e04a"/><ellipse cx="16" cy="52" rx="6" ry="5" fill="#f5e04a"/><ellipse cx="84" cy="52" rx="6" ry="5" fill="#f5e04a"/><ellipse cx="40" cy="44" rx="11" ry="4" fill="#fff" opacity=".45"/></g>',
  };
  const svgData = (body) => 'data:image/svg+xml;base64,' + btoa(`<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 100"><rect width="100" height="100" fill="#fff"/>${body}</svg>`);
  const SAMPLE_VEG = [
    ['Gemüse', 'Овощи|Vegetables', [
      ['die Tomate', 'помидор|tomato', 'tomato'], ['die Gurke', 'огурец|cucumber', 'cucumber', true],
      ['die Karotte', 'морковь|carrot', 'carrot'], ['die Zwiebel', 'лук|onion', 'onion', true],
      ['die Kartoffel', 'картофель|potato', 'potato'], ['der Kohl', 'капуста|cabbage', 'cabbage', true],
      ['die Paprika', 'перец|bell pepper', 'pepper']]],
    ['Obst', 'Фрукты|Fruit', [
      ['der Apfel', 'яблоко|apple', 'apple'], ['die Birne', 'груша|pear', 'pear', true],
      ['die Kirsche', 'вишня|cherry', 'cherry'], ['die Banane', 'банан|banana', 'banana'],
      ['die Zitrone', 'лимон|lemon', 'lemon', true]]],
    ['Tageszeiten', 'Время суток|Times of day', [
      ['der Morgen', 'утро|morning'], ['der Mittag', 'полдень|noon'], ['der Abend', 'вечер|evening'], ['die Nacht', 'ночь|night']], 'seq'],
    ['Verben mit Präposition', 'Глаголы с предлогом|Verbs with a preposition', [
      ['warten + auf', 'ждать (кого-то)|wait for'], ['denken + an', 'думать о|think of'],
      ['sich freuen + auf', 'радоваться (предстоящему)|look forward to'], ['Angst haben + vor', 'бояться (чего-то)|be afraid of'],
      ['träumen + von', 'мечтать о|dream of']]],
  ];
  const SAMPLES = {
    es: { learn: 'es', data: SAMPLE_ES, title: { ru: 'Испанский: первые слова', en: 'Spanish: first words', de: 'Spanisch: erste Wörter' } },
    de: { learn: 'de', data: SAMPLE_DE, title: { ru: 'Немецкий: первые слова', en: 'German: first words', de: 'Deutsch: erste Wörter' } },
    art: { learn: 'de', data: SAMPLE_ART, title: { ru: 'Немецкий: der, die, das', en: 'German: der, die, das', de: 'Deutsch: der, die, das' } },
    veg: { learn: 'de', data: SAMPLE_VEG, title: { ru: 'Немецкий: все типы карт', en: 'German: every kind of card', de: 'Deutsch: alle Kartenarten' } },
  };
  const SAMPLE_IDS = Object.keys(SAMPLES);

  // more built-in decks (lingua-decks-de.js): { learn, title: {ru, en, de}, data }
  function addSamples(id, s) {
    SAMPLES[id] = s;
    if (!SAMPLE_IDS.includes(id)) SAMPLE_IDS.push(id);
  }

  function sample(lang, which) {
    const s = SAMPLES[which] || SAMPLES.es;
    const k = { ru: 0, en: 1, de: 2 }[lang] ?? 0;
    const parts = s.data[0][1].split('|').length;
    const tr = (str) => { const p = str.split('|'); return p[k] ?? p[1]; };
    return normalize({
      title: s.title[lang] || s.title.ru,
      learn: s.learn,
      native: k < parts ? (lang || 'ru') : 'en',
      categories: s.data.map(([name, t, words, type]) => ({
        name, t: tr(t), type, cards: words.map(([w, wt, pic, pair]) => (pic ? { w, t: tr(wt), img: svgData(PICS[pic]), imgPair: !!pair } : { w, t: tr(wt) })),
      })),
    });
  }

  // =====================================================
  // Ink blots: the currency, kept between games
  // =====================================================

  const Blots = (() => {
    const KEY = 'lingua-blots';
    let n = START_BLOTS;
    try {
      const v = localStorage.getItem(KEY);
      if (v != null && !Number.isNaN(Number(v))) n = Math.max(0, Math.floor(Number(v)));
    } catch (e) { /* ignore */ }
    const subs = new Set();
    const save = () => {
      try { localStorage.setItem(KEY, String(n)); } catch (e) { /* ignore */ }
      subs.forEach((fn) => fn(n));
    };
    return {
      get: () => n,
      add(k) { n += k; save(); },
      spend(k) { if (n < k) return false; n -= k; save(); return true; },
      on(fn) { subs.add(fn); return () => subs.delete(fn); },
    };
  })();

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
    return deck.categories.map((c) => ({ name: c.name, t: c.t, seq: c.type === 'seq', cards: c.cards.filter((w) => w.w) }));
  }

  function deal(deck, diffKey, seed) {
    const rnd = mulberry(seed);
    const d = DIFF[diffKey] || DIFF.normal;
    const all = playable(deck);
    const chosen = shuffle(all.map((_, i) => i), rnd).slice(0, Math.min(d.cats, all.length));
    const cats = chosen.map((i) => ({ name: all[i].name, t: all[i].t, size: all[i].cards.length, seq: all[i].seq }));
    const cards = [];
    const add = (o) => { o.id = cards.length; cards.push(o); return o; };
    cats.forEach((c, ci) => {
      add({ cat: ci, head: true, text: c.name, full: c.name, tr: c.t, part: 0 });
      all[chosen[ci]].cards.forEach((w, ord) => {
        if (w.img && w.imgPair) {
          const a = add({ cat: ci, head: false, text: '', img: w.img, full: w.w, tr: w.t, ord, part: 1 });
          const b = add({ cat: ci, head: false, text: w.w, full: w.w, tr: w.t, ord, part: 2, pair: a.id });
          a.pair = b.id;
        } else if (w.w2) {
          const a = add({ cat: ci, head: false, text: w.w, full: fullWord(w), tr: w.t, ord, part: 1 });
          const b = add({ cat: ci, head: false, text: w.w2, full: fullWord(w), tr: w.t, ord, part: 2, pair: a.id });
          a.pair = b.id;
        } else add({ cat: ci, head: false, text: w.img ? '' : w.w, img: w.img || '', full: w.w, tr: w.t, ord, part: 0 });
      });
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
      broken: [],                           // ids of broken jokers
      merged: {},                           // first half id -> second half id, once put together
      jokers: {},                           // joker id -> true once a card has lain on it
      used: 0,
      max: 0,
      mistakes: 0,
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
    broken: st.broken.slice(),
    merged: { ...st.merged },
    pairs: { ...st.pairs },
    jokers: { ...st.jokers },
    used: st.used,
    max: st.max,
    mistakes: st.mistakes,
  });

  // a half that is not yet put together with its pair
  const isHalf = (st, id) => {
    const c = st.cards[id];
    return c.part > 0 && st.merged[id] == null;
  };

  // can lone half b join lone half a? its own pair, or any half of the same category with the same
  // text as that pair (two "auf" halves look the same, so either one fits)
  // the current partner of a half (pairs may be swapped during a game; cards are shared between states)
  const pairOf = (st, id) => (st.pairs && st.pairs[id] != null ? st.pairs[id] : st.cards[id].pair);

  const canJoin = (st, a, b) => {
    if (!isHalf(st, a) || !isHalf(st, b)) return false;
    const A = st.cards[a];
    const B = st.cards[b];
    if (pairOf(st, a) === b) return true;
    if (A.cat !== B.cat || A.part + B.part !== 3) return false;
    // the first half carries the word and its translation, so the second half must read the same
    // as the first half's own partner
    const p1 = A.part === 1 ? a : b;
    const p2 = st.cards[A.part === 1 ? b : a];
    const own = st.cards[pairOf(st, p1)];
    return isHalf(st, pairOf(st, a)) && isHalf(st, pairOf(st, b)) && own.text === p2.text && (own.img || '') === (p2.img || '');
  };

  // join a and b; when b was not a's own pair, the two other halves become a pair instead
  const repair = (st, a, b) => {
    const a2 = pairOf(st, a);
    if (a2 === b) return;
    const b2 = pairOf(st, b);
    st.pairs = { ...st.pairs, [a]: b, [b]: a, [a2]: b2, [b2]: a2 };
  };

  // ids of col[idx..] if they can move together: face up, one category, a joker only at the bottom,
  // a category card or a lone half only on top
  function runAt(st, ci, idx) {
    const c = st.cols[ci];
    if (idx < 0 || idx >= c.length || !c[idx].up) return null;
    let cat = null;
    for (let j = idx; j < c.length; j++) {
      const k = st.cards[c[j].id];
      if (!c[j].up) return null;
      // a category card ends a run: nothing but a joker may lie on it
      if (k.head && (j !== c.length - 1 || j !== idx)) return null;
      if (j > idx && (k.joker || isHalf(st, c[j - 1].id))) return null;
      if (!k.joker) {
        if (cat === null) cat = k.cat;
        else if (k.cat !== cat) return null;
      }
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
      let cat = s.cat;
      let n = s.ids.length;
      for (const id of ids) {
        const c = st.cards[id];
        if (c.joker) return false;
        if (n === 0) {
          if (!c.head) return false;
          cat = c.cat;
        } else {
          if (c.head || c.cat !== cat || isHalf(st, id)) return false;
          if (st.cats[cat].seq && c.ord !== n - 1) return false;   // ordered: in its turn only
        }
        n++;
      }
      return true;
    }
    const col = st.cols[dst.i];
    if (!col.length) return true;
    const top = col[col.length - 1];
    if (!top.up) return false;
    const tc = st.cards[top.id];
    if (first.joker) return !tc.joker && !isHalf(st, top.id);
    if (tc.joker) return true;                                    // anything onto a joker
    if (isHalf(st, top.id)) return ids.length === 1 && canJoin(st, top.id, ids[0]);
    if (tc.head) return false;                                    // a category card closes its column
    return first.cat === tc.cat;                                  // a word or its category card onto a word
  }

  function canMove(st, src, dst) {
    const ids = srcIds(st, src);
    if (!ids) return false;
    if (dst.type === 'col' && src.type === 'col' && src.i === dst.i) return false;
    // a category card lying on open words leaves only for a slot
    if (dst.type === 'col' && src.type === 'col' && st.cards[ids[0]].head && src.idx > 0 && st.cols[src.i][src.idx - 1].up) return false;
    return fits(st, ids, dst);
  }

  // free follow-ups: uncovered cards turn over, used jokers break, full slots leave
  function settle(st) {
    st.cols.forEach((c) => {
      while (c.length && st.cards[c[c.length - 1].id].joker && st.jokers[c[c.length - 1].id]) st.broken.push(c.pop().id);
      if (c.length && !c[c.length - 1].up) c[c.length - 1].up = true;
    });
    st.slots.forEach((s) => {
      if (s.cat >= 0 && s.ids.length === st.cats[s.cat].size + 1) {
        st.done.push(s.cat);
        for (const id of s.ids) {
          st.gone.push(id);
          if (st.merged[id] != null) st.gone.push(st.merged[id]);
        }
        s.cat = -1;
        s.ids = [];
      }
    });
  }

  function doMove(st, src, dst) {
    const ids = src.type === 'waste' ? [st.waste.pop()] : st.cols[src.i].splice(src.idx).map((e) => e.id);
    if (dst.type === 'col') {
      const col = st.cols[dst.i];
      const top = col[col.length - 1];
      if (top && st.cards[top.id].joker) st.jokers[top.id] = true;
      if (top && isHalf(st, top.id) && ids.length === 1 && canJoin(st, top.id, ids[0])) {
        repair(st, top.id, ids[0]);
        // the halves join; the first half stands for the whole word
        const a = st.cards[top.id].part === 1 ? top.id : ids[0];
        col.pop();
        col.push({ id: a, up: true });
        st.merged[a] = pairOf(st, a);
      } else ids.forEach((id) => col.push({ id, up: true }));
    } else {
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

  // a bought joker lands on the waste
  function addJoker(st) {
    const id = st.cards.length;
    st.cards = st.cards.concat({ id, cat: -2, joker: true, head: false, text: '', full: '', part: 0 });
    st.waste.push(id);
    return id;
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

  // Greedy player who doesn't peek: its move counts set the budget
  function score(st, m) {
    const { src, dst } = m;
    const reveals = src.type === 'col' && src.idx > 0 && !st.cols[src.i][src.idx - 1].up;
    const first = st.cards[srcIds(st, src)[0]];
    if (first.joker) return 0;
    if (dst.type === 'slot') return (st.slots[dst.i].cat >= 0 ? 100 : 80) + (reveals ? 5 : 0);
    const col = st.cols[dst.i];
    const top = col.length ? col[col.length - 1].id : -1;
    if (top >= 0 && isHalf(st, top)) return 90 + (reveals ? 5 : 0);   // puts a compound together
    // a category card on a column closes it: the greedy player avoids that
    if (first.head && col.length) return reveals ? 35 : 0;
    // only whole runs move between columns
    if (src.type === 'col' && src.idx !== runStart(st, src.i)) return 0;
    if (!col.length) {
      if (src.type === 'waste') return first.head ? 25 : 15;
      return reveals ? 40 : 0;
    }
    if (src.type === 'waste') return 50;
    if (reveals) return 60;
    if (src.idx === 0) return 30; // empties a column
    return 0;
  }

  // rnd: random tie-breaks and a little noise, so runs differ; without it the run is plain greedy
  function solve(st0, rnd) {
    const st = clone(st0);
    let idle = 0;
    for (let step = 0; step < 4000; step++) {
      if (won(st)) return st.used;
      let best = null;
      let bestScore = 0;
      for (const m of legalMoves(st)) {
        let s = score(st, m);
        if (s <= 0) continue;
        if (rnd) s += rnd() * 22;
        if (s > bestScore) { bestScore = s; best = m; }
      }
      if (best) { doMove(st, best.src, best.dst); idle = 0; continue; }
      if (!draw(st)) return -1;
      if (++idle > (st.stock.length + st.waste.length) * 2 + 4) return -1;
    }
    return -1;
  }

  function quantile(sorted, q) {
    const i = Math.min(sorted.length - 1, Math.max(0, Math.round(q * (sorted.length - 1))));
    return sorted[i];
  }

  function newGame(deck, diffKey, seed) {
    const d = DIFF[diffKey] || DIFF.normal;
    for (let a = 0; a < 40; a++) {
      const s = seed + a * 7919;
      const st = deal(deck, diffKey, s);
      const runs = [];
      for (let r = 0; r < RUNS; r++) {
        const n = solve(st, r ? mulberry(s * 31 + r * 977) : null);
        if (n > 0) runs.push(n);
      }
      if (runs.length >= RUNS * 0.6) {
        runs.sort((x, y) => x - y);
        st.max = Math.ceil(quantile(runs, d.q) * d.slack);
        st.runs = runs;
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

  const BLOT_SVG = '<svg class="lg-blot" viewBox="0 0 24 24" aria-hidden="true"><path d="M15.2 2.2Q14.6 9.3 19.6 9.5Q16.4 12.8 21.0 18.3Q13.7 15.6 12.3 19.8Q9.9 16.9 4.4 19.2Q7.4 13.6 2.9 11.1Q7.7 9.7 6.7 4.2Q11.2 8.1 15.2 2.2Z"/><circle cx="21.3" cy="5.2" r="1.4"/><circle cx="2.6" cy="18.6" r="1.1"/><circle cx="20.6" cy="20.4" r=".8"/><path d="M10.4 18.8c.9 0 1.2 1.6 1.2 2.6a1.1 1.1 0 0 1-2.2 0c0-1 .1-2.6 1-2.6z"/></svg>';

  function blotPrice(n) {
    return `${BLOT_SVG}<span>${n}</span>`;
  }

  function mount(el, opts) {
    const t = opts.t || ((k) => k);
    const pick = opts.pick || ((v) => (v && typeof v === 'object' ? Object.values(v)[0] : v));
    const stored = (k, def, ok) => {
      try { const v = localStorage.getItem(k); return ok(v) ? v : def; } catch (e) { return def; }
    };
    const keep = (k, v) => { try { localStorage.setItem(k, v); } catch (e) { /* ignore */ } };
    let deck = opts.deck;
    let diff = DIFF[opts.difficulty] ? opts.difficulty : stored('lingua-diff', 'normal', (v) => !!DIFF[v]);
    let mode = MODES.includes(opts.mode) ? opts.mode : stored('lingua-mode', 'classic', (v) => MODES.includes(v));
    if (mode === 'speed' && !root.LinguaSpeed) mode = 'classic';
    let st = null;
    let initial = null;
    let cardEls = new Map();
    let geo = null;     // card size and zone offsets
    let lastPos = new Map();
    let zTimer = 0;
    let hist = [];      // states before each move, for undo
    let hintTimer = 0;
    let streak = 0;
    let free = { hint: 1, undo: 1 };
    let speed = null;

    el.classList.add('lg');
    el.innerHTML = `
      <div class="lg-tools">
        <button type="button" class="lg-btn" data-act="new">${esc(t('lingua.newDeal'))}</button>
        <button type="button" class="lg-btn" data-act="restart">${esc(t('lingua.restart'))}</button>
        <span class="lg-opts">
          <label class="lg-opt"><span>${esc(t('lingua.mode'))}</span>
            <select class="lg-select lg-select--mode">
              ${MODES.filter((k) => k !== 'speed' || root.LinguaSpeed).map((k) => `<option value="${k}"${k === mode ? ' selected' : ''}>${esc(t('lingua.mode.' + k))}</option>`).join('')}
            </select>
          </label>
          <label class="lg-opt"><span>${esc(t('lingua.diff'))}</span>
            <select class="lg-select lg-select--diff">
              ${Object.keys(DIFF).map((k) => `<option value="${k}"${k === diff ? ' selected' : ''}>${esc(t('lingua.diff.' + k))}</option>`).join('')}
            </select>
          </label>
        </span>
      </div>
      <p class="lg-note" hidden></p>
      <div class="lg-solitaire">
        <div class="lg-table">
          <div class="lg-status">
            <span class="lg-wallet" title="${esc(t('lingua.blots'))}">${BLOT_SVG}<b class="lg-wallet__n"></b></span>
            <span class="lg-streak" title="${esc(t('lingua.streakTip', { n: STREAK_N, prize: STREAK_PRIZE }))}">
              <span class="lg-streak__label">${esc(t('lingua.streak'))}</span>
              <span class="lg-streak__bar">${'<i></i>'.repeat(STREAK_N)}</span>
            </span>
            <span class="lg-knock">
              <span class="lg-tips" title="${esc(t('lingua.tipsTip', { n: PRICES.tip }))}"></span>
              <span class="lg-lives" title="${esc(t('lingua.lives'))}"></span>
            </span>
          </div>
          <div class="lg-top">
            <div class="lg-banner" title="${esc(t('lingua.moves'))}">
              <span class="lg-banner__label">${esc(t('lingua.moves'))}</span>
              <b class="lg-banner__moves"></b>
              <span class="lg-pips" title="${esc(t('lingua.stacks'))}"></span>
            </div>
            <div class="lg-zone lg-waste" data-zone="waste"></div>
            <div class="lg-zone lg-stock" data-zone="stock" role="button" tabindex="0" aria-label="${esc(t('lingua.stock'))}"></div>
          </div>
          <div class="lg-slots"></div>
          <div class="lg-cols"></div>
          <div class="lg-layer"></div>
          <div class="lg-tip" hidden></div>
          <div class="lg-toast" hidden></div>
          <div class="lg-end" hidden></div>
        </div>
        <div class="lg-bar">
          <button type="button" class="lg-round" data-act="hint">
            <svg viewBox="0 0 24 24" aria-hidden="true"><path d="M9 18h6M10 21h4M12 3a6 6 0 0 0-3.6 10.8c.7.6 1.1 1.3 1.1 2.2h5c0-.9.4-1.6 1.1-2.2A6 6 0 0 0 12 3z"/></svg>
            <span>${esc(t('lingua.hintBtn'))}</span><small class="lg-price"></small>
          </button>
          <button type="button" class="lg-round" data-act="undo">
            <svg viewBox="0 0 24 24" aria-hidden="true"><path d="M9 14 4 9l5-5"/><path d="M4 9h10a6 6 0 0 1 0 12h-3"/></svg>
            <span>${esc(t('lingua.undo'))}</span><small class="lg-price"></small>
          </button>
          <button type="button" class="lg-round" data-act="joker">
            <svg viewBox="0 0 24 24" aria-hidden="true"><rect x="5" y="3" width="14" height="18" rx="2.5"/><path d="m12 7.5 1.3 2.8 3 .3-2.3 2 .7 3-2.7-1.6-2.7 1.6.7-3-2.3-2 3-.3z"/></svg>
            <span>${esc(t('lingua.joker'))}</span><small class="lg-price"></small>
          </button>
          <button type="button" class="lg-round" data-act="moves">
            <svg viewBox="0 0 24 24" aria-hidden="true"><path d="M12 5v14M5 12h14"/></svg>
            <span>${esc(t('lingua.buyMoves', { n: BUY_MOVES }))}</span><small class="lg-price"></small>
          </button>
        </div>
      </div>
      <div class="lg-speed" hidden></div>`;

    const table = el.querySelector('.lg-table');
    const layer = el.querySelector('.lg-layer');
    const slotsEl = el.querySelector('.lg-slots');
    const colsEl = el.querySelector('.lg-cols');
    const stockEl = el.querySelector('.lg-stock');
    const wasteEl = el.querySelector('.lg-waste');
    const tip = el.querySelector('.lg-tip');
    const toastEl = el.querySelector('.lg-toast');
    const endEl = el.querySelector('.lg-end');
    const movesEl = el.querySelector('.lg-banner__moves');
    const pipsEl = el.querySelector('.lg-pips');
    const walletEl = el.querySelector('.lg-wallet__n');
    const streakBar = el.querySelector('.lg-streak__bar');
    const livesEl = el.querySelector('.lg-lives');
    const tipsEl = el.querySelector('.lg-tips');
    const knockEl = el.querySelector('.lg-knock');
    let tipsLeft = KNOCK_TIPS;
    const noteEl = el.querySelector('.lg-note');
    const solEl = el.querySelector('.lg-solitaire');
    const speedEl = el.querySelector('.lg-speed');
    const modeSel = el.querySelector('.lg-select--mode');
    const diffSel = el.querySelector('.lg-select--diff');
    const btn = (k) => el.querySelector(`[data-act="${k}"]`);

    btn('new').addEventListener('click', () => (mode === 'speed' ? speed && speed.restart() : start()));
    btn('restart').addEventListener('click', () => (mode === 'speed' ? speed && speed.restart() : restart()));
    diffSel.addEventListener('change', () => {
      diff = diffSel.value;
      keep('lingua-diff', diff);
      if (mode === 'speed') { if (speed) speed.setDifficulty(diff); } else start();
    });
    modeSel.addEventListener('change', () => {
      mode = modeSel.value;
      keep('lingua-mode', mode);
      applyMode(true);
    });
    btn('hint').addEventListener('click', () => buy('hint'));
    btn('undo').addEventListener('click', () => buy('undo'));
    btn('joker').addEventListener('click', () => buy('joker'));
    btn('moves').addEventListener('click', () => buy('moves'));

    const offBlots = Blots.on(() => updateShop());

    function applyMode(restartGame) {
      const sp = mode === 'speed';
      solEl.hidden = sp;
      speedEl.hidden = !sp;
      btn('restart').hidden = sp;
      noteEl.hidden = mode === 'classic';
      noteEl.textContent = mode === 'classic' ? '' : t('lingua.note.' + mode, { n: KNOCK_LIVES });
      if (sp) {
        if (speed) speed.setDeck(deck);
        else speed = root.LinguaSpeed.mount(speedEl, { deck, t, pick, difficulty: diff, blots: Blots });
      } else {
        if (speed) speed.stop();
        if (restartGame || !st) start();
      }
    }

    function start() {
      if (!deck) return;
      st = newGame(deck, diff, (Math.random() * 2 ** 31) >>> 0);
      initial = clone(st);
      resetRound();
      build();
    }

    function restart() {
      if (!initial) return;
      st = clone(initial);
      resetRound();
      build();
    }

    function resetRound() {
      pendingHit = -1;
      riderTimers.forEach(clearTimeout);
      el.querySelectorAll('.lg-rider, .lg-bullet').forEach((n) => n.remove());
      hist = [];
      streak = 0;
      free = { hint: 1, undo: 1 };
      tipsLeft = KNOCK_TIPS;
    }

    // ---------- Shop and streak ----------

    function toast(text, good) {
      toastEl.innerHTML = text;
      toastEl.classList.toggle('is-good', !!good);
      toastEl.hidden = false;
      toastEl.classList.remove('is-show');
      void toastEl.offsetWidth;
      toastEl.classList.add('is-show');
      clearTimeout(toast.timer);
      toast.timer = setTimeout(() => { toastEl.hidden = true; }, 1600);
    }

    function bumpStreak() {
      streak++;
      if (streak >= STREAK_N) {
        streak = 0;
        Blots.add(STREAK_PRIZE);
        toast(`+${STREAK_PRIZE} ${BLOT_SVG}`, true);
        streakBar.classList.remove('is-full');
        void streakBar.offsetWidth;
        streakBar.classList.add('is-full');
      }
      drawStreak();
    }

    function breakStreak() {
      streak = 0;
      drawStreak();
    }

    function drawStreak() {
      [...streakBar.children].forEach((s, k) => s.classList.toggle('is-on', k < streak));
    }

    function priceOf(k) {
      return free[k] > 0 ? 0 : PRICES[k];
    }

    function updateShop() {
      walletEl.textContent = String(Blots.get());
      if (!st) return;
      const n = Blots.get();
      for (const k of ['hint', 'undo', 'joker', 'moves']) {
        const b = btn(k);
        const p = priceOf(k);
        b.querySelector('.lg-price').innerHTML = p ? blotPrice(p) : esc(t('lingua.free'));
        let ok = n >= p;
        if (k === 'undo') ok = ok && hist.length > 0 && !over();
        if (k === 'hint' || k === 'joker') ok = ok && !over();
        if (k === 'moves') ok = ok && !won(st) && !knocked();
        b.disabled = !ok;
      }
    }

    function buy(k) {
      if (!st) return;
      const p = priceOf(k);
      if (k === 'undo' && (!hist.length || over())) return;
      if ((k === 'hint' || k === 'joker') && over()) return;
      if (k === 'moves' && (won(st) || knocked())) return;
      if (p && !Blots.spend(p)) { toast(esc(t('lingua.poor'))); return; }
      if (!p) free[k]--;
      if (k === 'hint') hint();
      else if (k === 'undo') undo();
      else if (k === 'joker') {
        clearHint();
        hist.push(clone(st));
        const id = addJoker(st);
        makeCard(st.cards[id]);
        lastPos.set(id, { x: offsetIn(stockEl).x, y: offsetIn(stockEl).y });   // flies out of the stock
        render(false);
      } else {
        st.max += BUY_MOVES;
        endEl.hidden = true;
        render(false);
      }
      updateShop();
    }

    // undo puts the cards back but the move stays spent
    function undo() {
      if (!st || !hist.length || over()) return;
      clearHint();
      unselect();
      breakStreak();
      const used = st.used;
      const mistakes = st.mistakes;
      const prev = hist.pop();
      // a collected stack, a joined compound or a joker comes back: draw the table anew
      const rebuild = prev.gone.length !== st.gone.length || prev.broken.length !== st.broken.length
        || prev.cards.length !== st.cards.length || Object.keys(prev.merged).length !== Object.keys(st.merged).length;
      st = prev;
      st.used = used;
      st.mistakes = mistakes;
      if (rebuild) build(); else render(false);
    }

    function clearHint() {
      clearTimeout(hintTimer);
      for (const n of el.querySelectorAll('.is-hint')) n.classList.remove('is-hint');
    }

    // the move the greedy solver would make; else the stock
    function hint() {
      if (!st || over()) return;
      clearHint();
      let best = null;
      let bestScore = 0;
      for (const m of legalMoves(st)) {
        const s = score(st, m);
        if (s > bestScore) { bestScore = s; best = m; }
      }
      const glow = (id) => { const d = cardEls.get(id); if (d) d.classList.add('is-hint'); };
      if (best) {
        srcIds(st, best.src).forEach(glow);
        const d = best.dst;
        const ids = d.type === 'slot' ? st.slots[d.i].ids : st.cols[d.i].map((e) => e.id);
        if (ids.length) glow(ids[ids.length - 1]);
        else (d.type === 'slot' ? slotsEl : colsEl).children[d.i].classList.add('is-hint');
      } else if (st.stock.length || st.waste.length) {
        stockEl.classList.add('is-hint');
      } else {
        toast(esc(t('lingua.noHint')));
      }
      hintTimer = setTimeout(clearHint, 1800);
    }

    // ---------- DOM for one deal ----------

    function makeCard(c) {
      const d = document.createElement('div');
      let cls = 'lg-card';
      if (c.head) cls += ' lg-card--head' + (st.cats[c.cat].seq ? ' lg-card--seq' : '');
      if (c.joker) cls += ' lg-card--joker';
      if (c.part) cls += ` lg-card--half lg-card--half${c.part}`;
      if (c.img) cls += ' lg-card--img';
      d.className = cls;
      d.dataset.id = String(c.id);
      const lang = deck.learn ? ` lang="${esc(deck.learn)}"` : '';
      let inner;
      if (c.joker) inner = `<span class="lg-card__star" aria-hidden="true">✶</span><span class="lg-card__w">${esc(t('lingua.joker'))}</span>`;
      else {
        const mark = c.head ? `<span class="lg-card__mark" aria-hidden="true"></span>${st.cats[c.cat].seq ? '<span class="lg-card__seq" aria-hidden="true">1→</span>' : ''}` : '';
        const pic = c.img ? `<img class="lg-card__img" src="${esc(c.img)}" alt="" draggable="false">` : '';
        inner = `${mark}${pic}<span class="lg-card__w"${lang}>${esc(c.part === 1 && st.merged[c.id] != null ? c.full : c.text)}</span>`;
      }
      d.innerHTML = `<span class="lg-card__face">${inner}</span>`;
      if (c.part === 1 && st.merged[c.id] != null) d.classList.add('is-joined');
      layer.append(d);
      cardEls.set(c.id, d);
      return d;
    }

    function build() {
      sel = null;
      endEl.hidden = true;
      tip.hidden = true;
      layer.textContent = '';
      cardEls = new Map();
      lastPos = new Map();
      slotsEl.innerHTML = st.slots.map((_, i) => `<div class="lg-zone lg-slot" data-zone="slot" data-i="${i}"><span class="lg-slot__mark" aria-hidden="true"></span></div>`).join('');
      colsEl.innerHTML = st.cols.map((_, i) => `<div class="lg-zone lg-col" data-zone="col" data-i="${i}"></div>`).join('');
      table.style.setProperty('--n', String(Math.max(st.cols.length, SLOTS)));
      const hidden = new Set([...st.gone, ...st.broken, ...Object.values(st.merged)]);
      for (const c of st.cards) if (!hidden.has(c.id)) makeCard(c);
      // per slot: a counter on the top card (collected / size) and the category name above it
      for (let i = 0; i < SLOTS; i++) {
        const b = document.createElement('div');
        b.className = 'lg-badge';
        b.dataset.slot = String(i);
        const l = document.createElement('div');
        l.className = 'lg-label';
        l.dataset.slot = String(i);
        layer.append(b, l);
      }
      pipsEl.innerHTML = st.cats.map(() => '<i></i>').join('');
      knockEl.hidden = mode !== 'knock';
      drawStreak();
      render(true);
    }

    // ---------- Layout ----------

    function measure() {
      const n = Math.max(st.cols.length, SLOTS);
      const cs = getComputedStyle(table);
      const w = table.clientWidth - parseFloat(cs.paddingLeft) - parseFloat(cs.paddingRight);
      const gap = Math.max(5, Math.min(16, w * 0.022));
      const cw = Math.floor(Math.min(104, (w - gap * (n - 1)) / n));
      const ch = Math.round(cw * 1.36);
      table.style.setProperty('--cw', `${cw}px`);
      table.style.setProperty('--ch', `${ch}px`);
      table.style.setProperty('--gap', `${gap}px`);
      table.style.setProperty('--fs', `${Math.max(11, Math.min(18, cw * 0.18)).toFixed(1)}px`);
      return {
        cw,
        ch,
        down: Math.max(8, Math.round(ch * 0.12)),
        up: Math.max(22, Math.round(ch * 0.26)),
        fan: Math.max(14, Math.round(cw * 0.24)),
      };
    }

    // long words shrink until the longest single word fits (phrases may wrap between words)
    const ruler = document.createElement('canvas').getContext('2d');
    // hyphenation needs a dictionary the browser may not have: test it once on a long German word
    const canHyphenate = (() => {
      try {
        const p = document.createElement('span');
        p.lang = 'de';
        p.textContent = 'Donaudampfschifffahrt';
        p.style.cssText = 'position:absolute;visibility:hidden;width:60px;font:16px sans-serif;line-height:20px;hyphens:auto;-webkit-hyphens:auto;display:block';
        document.body.append(p);
        const ok = p.offsetHeight > 30;
        p.remove();
        return ok;
      } catch (e) { return false; }
    })();
    const FIT_MIN = canHyphenate ? 9 : 7;
    function fitText() {
      for (const d of cardEls.values()) fitOne(d);
    }
    function fitOne(d) {
      const w = d.querySelector('.lg-card__w');
      if (!w || !w.textContent) return;
      w.style.fontSize = '';
      w.classList.remove('is-hy');
      const cs = getComputedStyle(w);
      ruler.font = `${cs.fontWeight} ${cs.fontSize} ${cs.fontFamily}`;
      const need = Math.max(...w.textContent.split(/\s+/).map((s) => ruler.measureText(s).width));
      const avail = d.firstElementChild.clientWidth - 8;
      if (need <= avail) return;
      // shrink, but not below FIT_MIN px: a word still too long is hyphenated instead (lang is set on the word)
      const fs = parseFloat(cs.fontSize) * avail / need;
      w.style.fontSize = `${Math.max(FIT_MIN, fs).toFixed(1)}px`;
      if (fs < FIT_MIN) w.classList.add('is-hy');
    }
    // the web font may arrive after the first layout
    if (document.fonts && document.fonts.ready) document.fonts.ready.then(() => { if (st) fitText(); });

    function offsetIn(zone) {
      const a = table.getBoundingClientRect();
      const b = zone.getBoundingClientRect();
      return { x: b.left - a.left, y: b.top - a.top };
    }

    function render(instant) {
      geo = measure();
      if (instant) fitText();
      const pos = new Map();   // id -> { x, y, z, up, ... }
      // columns: grow them so the page makes room for long stacks
      st.cols.forEach((c, i) => {
        let h = 0;
        c.forEach((e, k) => { if (k < c.length - 1) h += e.up ? geo.up : geo.down; });
        colsEl.children[i].style.height = `${h + geo.ch}px`;
      });

      // stock
      const so = offsetIn(stockEl);
      st.stock.forEach((id, k) => pos.set(id, { x: so.x, y: so.y, z: 10 + k, up: false, stock: true }));
      stockEl.classList.toggle('is-empty', !st.stock.length);
      stockEl.classList.toggle('can-recycle', !st.stock.length && st.waste.length > 1);
      stockEl.dataset.n = st.stock.length ? String(st.stock.length) : '';
      // waste: the last three fanned towards the stock, older ones show their edge
      const wo = offsetIn(wasteEl);
      const wn = st.waste.length;
      const shown = Math.min(3, wn);
      const wx = wo.x + wasteEl.offsetWidth - geo.cw - (shown - 1) * geo.fan;
      st.waste.forEach((id, k) => {
        const f = Math.max(0, k - (wn - shown));
        const top = k === wn - 1;
        pos.set(id, { x: wx + f * geo.fan, y: wo.y, z: 10 + k, up: true, top, edge: !top });
      });
      // slots: the cards lie on each other, the top one shows
      st.slots.forEach((s, i) => {
        const o = offsetIn(slotsEl.children[i]);
        s.ids.forEach((id, k) => pos.set(id, { x: o.x, y: o.y, z: 10 + k, up: true, inSlot: true }));
        slotsEl.children[i].classList.toggle('is-open', s.cat >= 0);
      });
      // columns
      st.cols.forEach((c, i) => {
        const o = offsetIn(colsEl.children[i]);
        let y = 0;
        const rs = runStart(st, i);
        c.forEach((e, k) => {
          pos.set(e.id, { x: o.x, y: o.y + y, z: 10 + k, up: e.up, top: e.up && k >= rs, under: e.up && k < c.length - 1 });
          y += e.up ? geo.up : geo.down;
        });
      });

      // halves put together: the second one melts into the first
      for (const [a, b] of Object.entries(st.merged)) {
        const da = cardEls.get(Number(a));
        if (da && !da.classList.contains('is-joined')) {
          da.classList.add('is-joined');
          da.querySelector('.lg-card__w').textContent = st.cards[a].full;
          fitOne(da);
        }
        const db = cardEls.get(b);
        if (db && !db.classList.contains('is-gone')) {
          const p = pos.get(Number(a));
          if (p) db.style.transform = `translate(${p.x}px, ${p.y}px)`;
          db.classList.add('is-gone', 'is-melt');
          setTimeout(() => db.remove(), instant ? 0 : 500);
        }
      }
      // collected cards fly off, broken jokers crack
      for (const id of [...st.gone, ...st.broken]) {
        const d = cardEls.get(id);
        if (!d || d.classList.contains('is-gone')) continue;
        d.classList.add('is-gone');
        if (st.cards[id].joker) d.classList.add('is-crack');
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
        d.classList.toggle('is-under', !!p.under);
        d.classList.toggle('is-edge', !!p.edge);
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
          if (d && p.z != null) { d.style.zIndex = String(p.z); d.classList.remove('is-fly'); }
        }
      }, 280);

      // slot counters and category labels
      for (const b of layer.querySelectorAll('.lg-badge, .lg-label')) {
        const i = Number(b.dataset.slot);
        const s = st.slots[i];
        const o = offsetIn(slotsEl.children[i]);
        const isLabel = b.classList.contains('lg-label');
        b.hidden = s.cat < 0 || (isLabel && s.ids.length < 2);
        if (b.hidden) continue;
        if (isLabel) {
          b.textContent = st.cats[s.cat].name;
          b.style.width = `${geo.cw}px`;
          b.style.transform = `translate(${o.x}px, ${o.y}px) translate(0, -100%)`;
        } else {
          b.textContent = `${s.ids.length - 1}/${st.cats[s.cat].size}`;
          b.style.transform = `translate(${o.x + geo.cw - 5}px, ${o.y + 4}px) translate(-100%, 0)`;
        }
      }

      const left = st.max - st.used;
      movesEl.textContent = String(Math.max(0, left));
      movesEl.classList.toggle('is-low', left <= 5);
      [...pipsEl.children].forEach((p, k) => p.classList.toggle('is-done', k < st.done.length));
      tipsEl.innerHTML = tipsLeft > 0 ? esc(t('lingua.tipsLeft', { n: tipsLeft })) : `${esc(t('lingua.tipsPaid'))} ${blotPrice(PRICES.tip)}`;
      livesEl.innerHTML = Array.from({ length: KNOCK_LIVES }, (_, k) => `<i class="${k < KNOCK_LIVES - st.mistakes || k === pendingHit ? 'is-on' : ''}"></i>`).join('');
      updateShop();
      checkEnd();
    }

    const knocked = () => mode === 'knock' && st.mistakes >= KNOCK_LIVES;

    function checkEnd() {
      let kind = null;
      if (won(st)) kind = 'win';
      else if (knocked()) kind = 'knocked';
      else if (st.used >= st.max) kind = 'lose';
      else if (!legalMoves(st).length && !st.stock.length && !st.waste.length) kind = 'stuck';
      if (!kind) { endEl.hidden = true; return; }
      const title = t('lingua.' + kind);
      const sub = kind === 'win'
        ? t('lingua.winSub', { n: st.max - st.used })
        : t('lingua.loseSub', { n: st.done.length, total: st.cats.length });
      const canBuy = kind === 'lose';
      endEl.innerHTML = `
        <div class="lg-end__box">
          <p class="lg-end__title">${esc(title)}</p>
          <p class="lg-end__sub">${esc(sub)}</p>
          <div class="lg-end__btns">
            ${canBuy ? `<button type="button" class="lg-btn lg-btn--main" data-end="moves"${Blots.get() < PRICES.moves ? ' disabled' : ''}>${esc(t('lingua.buyMoves', { n: BUY_MOVES }))} · ${blotPrice(PRICES.moves)}</button>` : ''}
            <button type="button" class="lg-btn" data-end="again">${esc(t('lingua.again'))}</button>
            <button type="button" class="lg-btn${canBuy ? '' : ' lg-btn--main'}" data-end="next">${esc(t('lingua.newDeal'))}</button>
          </div>
        </div>`;
      endEl.classList.toggle('is-win', kind === 'win');
      endEl.querySelector('[data-end="again"]').addEventListener('click', restart);
      endEl.querySelector('[data-end="next"]').addEventListener('click', () => start());
      const mb = endEl.querySelector('[data-end="moves"]');
      if (mb) mb.addEventListener('click', () => buy('moves'));
      // on the rope the last shot lands first
      const wait = kind === 'win' ? 650 : kind === 'knocked' ? 1500 : 250;
      setTimeout(() => { if (st && endEl.innerHTML) endEl.hidden = !checkStill(kind); }, wait);
    }
    // the end may be gone by the time the overlay would show (moves bought)
    function checkStill(kind) {
      if (kind === 'win') return won(st);
      if (kind === 'knocked') return knocked();
      if (kind === 'lose') return st.used >= st.max;
      return true;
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

    const over = () => won(st) || st.used >= st.max || knocked();

    function act(src, dst) {
      if (over() || !canMove(st, src, dst)) return false;
      clearHint();
      hist.push(clone(st));
      if (hist.length > 300) hist.shift();
      doMove(st, src, dst);
      bumpStreak();
      render(false);
      return true;
    }

    // a rejected try: breaks the streak, and on the rope costs a life
    function mistake(ids) {
      shake(ids);
      breakStreak();
      if (mode === 'knock' && !over()) {
        st.mistakes++;
        pendingHit = KNOCK_LIVES - st.mistakes;   // that diamond stays lit until the shot lands
        render(false);
        shoot(pendingHit);
      }
    }

    // ---------- The rider: rides in and shoots the lost life ----------

    let pendingHit = -1;
    let riderTimers = [];
    const RIDER_SVG = `
      <svg viewBox="0 0 100 120" aria-hidden="true">
        <g class="lg-rider__body">
          <path d="M40 118 44 84h7l1 34zM56 118l2-34h7l-2 34z" fill="#1b1510"/>
          <path d="M33 86c0-22 4-36 19-36s19 14 19 36z" fill="#2c2416" stroke="#c9a24a" stroke-width="1.2"/>
          <path d="M52 52v34" stroke="#c9a24a" stroke-width="1"/>
          <g fill="#e2c06a">
            <rect x="38" y="58" width="3" height="9" rx="1"/><rect x="42.5" y="58" width="3" height="9" rx="1"/>
            <rect x="58.5" y="58" width="3" height="9" rx="1"/><rect x="63" y="58" width="3" height="9" rx="1"/>
          </g>
          <path d="M35 76h34" stroke="#c9a24a" stroke-width="2"/>
          <path d="M33 86c-1 8 0 18 2 24h8l1-24zM71 86c1 8 0 18-2 24h-8l-1-24z" fill="#2c2416"/>
          <circle cx="52" cy="38" r="11" fill="#e8c9a0"/>
          <path d="M43 42c3 4 6 1 9 0 3 1 6 4 9 0-2 5-6 5-9 3-3 2-7 2-9-3z" fill="#1b1510"/>
          <circle cx="48" cy="36" r="1.3" fill="#1b1510"/><circle cx="56" cy="36" r="1.3" fill="#1b1510"/>
          <path d="M45 33l5 1M59 33l-5 1" stroke="#1b1510" stroke-width="1.4" stroke-linecap="round"/>
          <path d="M39 30c-1-12 3-19 13-19s14 7 13 19z" fill="#3b3226"/>
          <path d="M40 26c4-2 8-2 12 0s8 2 12 0M40 20c4-2 8-2 12 0s8 2 12 0M42 14c3-2 7-2 10 0s7 2 10 0" stroke="#5a4c38" stroke-width="2" fill="none"/>
          <path d="M39 30h26" stroke="#c9a24a" stroke-width="1.4"/>
        </g>
        <g class="lg-rider__arm">
          <path d="M60 56h26" stroke="#2c2416" stroke-width="8" stroke-linecap="round"/>
          <circle cx="88" cy="56" r="3.5" fill="#e8c9a0"/>
          <path d="M86 52h14v4H90l-1 6h-4l1-6z" fill="#6b6f78" stroke="#1b1510" stroke-width=".8"/>
          <circle class="lg-rider__flash" cx="102" cy="54" r="6" fill="#ffd970"/>
        </g>
      </svg>`;

    function shoot(lifeIdx) {
      riderTimers.forEach(clearTimeout);
      riderTimers = [];
      el.querySelectorAll('.lg-rider, .lg-bullet').forEach((n) => n.remove());
      const target = livesEl.children[lifeIdx];
      const reduce = window.matchMedia && window.matchMedia('(prefers-reduced-motion: reduce)').matches;
      if (!target || reduce) { landHit(); return; }
      const rider = document.createElement('div');
      rider.className = 'lg-rider';
      rider.innerHTML = RIDER_SVG;
      table.append(rider);
      // aim from where the rider stops (offsetLeft ignores the slide-in transform):
      // the arm turns around the shoulder (60, 56 in the drawing), the muzzle is at (100, 54)
      const s = rider.offsetWidth / 100;
      const sx = rider.offsetLeft + 60 * s;
      const sy = rider.offsetTop + 56 * s;
      const tb = table.getBoundingClientRect();
      const gb = target.getBoundingClientRect();
      const tx = gb.left - tb.left - table.clientLeft + gb.width / 2;
      const ty = gb.top - tb.top - table.clientTop + gb.height / 2;
      // the barrel sits 2 units above the line through the shoulder, so aim a touch lower
      const ang = Math.atan2(ty - sy, tx - sx) + Math.asin(Math.min(1, (2 * s) / Math.hypot(tx - sx, ty - sy)));
      rider.querySelector('.lg-rider__arm').style.transform = `rotate(${(ang * 180 / Math.PI).toFixed(2)}deg)`;
      const mx = sx + (40 * Math.cos(ang) + 2 * Math.sin(ang)) * s;
      const my = sy + (40 * Math.sin(ang) - 2 * Math.cos(ang)) * s;
      void rider.offsetWidth;   // start the slide-in now, not on the next frame
      rider.classList.add('is-in');
      riderTimers.push(setTimeout(() => {
        rider.classList.add('is-fire');
        const b = document.createElement('div');
        b.className = 'lg-bullet';
        table.append(b);
        const dist = Math.hypot(tx - mx, ty - my);
        b.style.width = `${Math.min(46, dist * 0.3)}px`;
        b.animate([
          { transform: `translate(${mx}px, ${my}px) rotate(${ang}rad) translateX(-100%)` },
          { transform: `translate(${tx}px, ${ty}px) rotate(${ang}rad) translateX(-100%)` },
        ], { duration: 170, easing: 'linear', fill: 'forwards' });
        riderTimers.push(setTimeout(() => { b.remove(); landHit(); }, 170));
      }, 520));
      riderTimers.push(setTimeout(() => rider.classList.remove('is-in', 'is-fire'), 1150));
      riderTimers.push(setTimeout(() => rider.remove(), 1600));
    }

    function landHit() {
      const i = pendingHit;
      pendingHit = -1;
      const d = livesEl.children[i];
      if (!d) return;
      d.classList.remove('is-on');
      d.classList.add('is-hit');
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
      unselect();
      if (!st || over() || (!st.stock.length && !st.waste.length)) return;
      clearHint();
      hist.push(clone(st));
      draw(st);
      render(false);   // a draw neither adds to the streak nor breaks it
    }

    // ---------- Pointer: tap, drag, long press ----------

    let press = null;

    function showTip(id) {
      const c = st.cards[id];
      const d = cardEls.get(id);
      const p = lastPos.get(id);
      if (!c || !d || !p || c.joker) return;
      // on the tightrope translations are counted: a few free, then for blots
      if (mode === 'knock') {
        if (tipsLeft > 0) tipsLeft--;
        else if (!Blots.spend(PRICES.tip)) { toast(esc(t('lingua.poor'))); return; }
        render(false);
      }
      const tr = pick(c.tr);
      tip.innerHTML = `<b>${esc(c.full || c.text)}</b><span>${tr ? esc(tr) : `<i>${esc(t('lingua.noTr'))}</i>`}</span>`;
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
        if (press.peek || !press.ids || over()) return;
        press.drag = true;
        unselect();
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
        let wrong = false;
        if (!cancelled && e) {
          const under = document.elementsFromPoint(e.clientX, e.clientY);
          const dst = dropTarget(under, p.ids);
          if (dst && !(dst.type === 'col' && p.src.type === 'col' && dst.i === p.src.i)) {
            ok = act(p.src, dst);
            wrong = !ok;
          }
        }
        if (!ok) render(false);
        if (wrong) mistake(p.ids);
        return;
      }
      if (cancelled || over()) return;
      // tap = pick the card, a second tap on a place puts it there; the game never chooses for the player
      if (sel) {
        if (sel.ids.includes(p.id)) { unselect(); return; }
        const dst = zoneOfCard(p.id);
        if (dst) { place(dst); return; }
      }
      if (p.ids) select(p.src, p.ids); else { unselect(); shake([p.id]); }
    }

    // ---------- Tap to pick, tap to place ----------

    let sel = null;   // { src, ids }

    function select(src, ids) {
      unselect();
      sel = { src, ids };
      for (const id of ids) { const d = cardEls.get(id); if (d) d.classList.add('is-sel'); }
    }

    function unselect() {
      sel = null;
      for (const d of layer.querySelectorAll('.is-sel')) d.classList.remove('is-sel');
    }

    function zoneOfCard(id) {
      for (let i = 0; i < st.cols.length; i++) if (st.cols[i].some((x) => x.id === id)) return { type: 'col', i };
      for (let i = 0; i < st.slots.length; i++) if (st.slots[i].ids.includes(id)) return { type: 'slot', i };
      return null;
    }

    function place(dst) {
      const s = sel;
      unselect();
      if (!s || over()) return;
      if (dst.type === 'col' && s.src.type === 'col' && dst.i === s.src.i) return;
      if (!act(s.src, dst)) mistake(s.ids);
    }

    // a tap on an empty slot or column
    function onZoneTap(e) {
      const z = e.target.closest('[data-zone]');
      if (!z || !sel) return;
      place({ type: z.dataset.zone, i: Number(z.dataset.i) });
    }
    slotsEl.addEventListener('click', onZoneTap);
    colsEl.addEventListener('click', onZoneTap);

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
    el.addEventListener('contextmenu', (e) => { if (e.target.closest('.lg-table, .lgs')) e.preventDefault(); });

    stockEl.addEventListener('click', drawCard);
    stockEl.addEventListener('keydown', (e) => {
      if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); drawCard(); }
    });

    let resizeTimer = 0;
    const onResize = () => {
      clearTimeout(resizeTimer);
      resizeTimer = setTimeout(() => { if (st && mode !== 'speed') render(true); }, 80);
    };
    window.addEventListener('resize', onResize);

    walletEl.textContent = String(Blots.get());
    if (deck) applyMode(true);

    return {
      setDeck(next) {
        deck = next;
        if (mode === 'speed') { if (speed) speed.setDeck(deck); st = null; } else start();
      },
      newDeal: start,
      restart,
      destroy() {
        window.removeEventListener('resize', onResize);
        offBlots();
        if (speed) speed.destroy();
        el.innerHTML = '';
      },
      // for tests
      _state: () => st,
      _solve: (d, k, seed) => solve(newGame(d, k, seed)),
    };
  }

  root.LinguaDeck = { normalize, validate, compact, sample, splitWord, addSamples, SAMPLE_IDS, FORMAT, MIN_WORDS, MAX_WORDS, MAX_SEQ, MIN_CATS };
  root.LinguaBlots = Blots;
  root.LinguaGame = { mount, PRICES, _engine: { deal, solve, newGame, legalMoves, doMove, draw, won, clone, addJoker, canMove, fits, DIFF } };
})(window);
