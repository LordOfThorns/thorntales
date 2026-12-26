/* lingua-speed.js
   Solitaire Lingua, the "speed" mode: a few bins (3–5 categories of the deck), words fly in one
   after another and wait in a short queue; the player sorts the front word by tapping a bin
   (or drags any waiting word onto a bin, or presses 1–5). The round runs on a clock:
   a wrong bin takes time, a quick right answer gives a little, a run of quick answers gives more;
   a word that falls out of a full queue takes time too. Sorting the goal number of words before the clock runs out wins;
   the record is the fastest win (seconds) per deck and level. Runs of right answers earn ink blots.

   LinguaSpeed.mount(el, { deck, t, pick, difficulty, blots }) -> { setDeck, setDifficulty, restart, stop, destroy }
   Needs lingua-game.js (LinguaDeck) and lingua.css.
*/
(function (root) {
  'use strict';

  const LEVELS = {
    easy:   { bins: 3, goal: 25, time: 75, every: 2.3, fastest: 1.0 },
    normal: { bins: 4, goal: 35, time: 60, every: 1.9, fastest: 0.8 },
    hard:   { bins: 5, goal: 45, time: 50, every: 1.5, fastest: 0.6 },
  };
  const QUEUE = 4;            // words waiting; one more pushes the oldest out
  const WRONG = 4;            // seconds taken for a wrong bin
  const DROP = 2;             // seconds taken for a word that fell out
  const QUICK_MS = 1600;      // an answer this fast is quick
  const QUICK_BONUS = 0.5;
  const RUN_N = 5;            // quick answers in a row ...
  const RUN_BONUS = 3;        // ... give this many seconds
  const BLOT_RUN = 10;        // right answers in a row earn blots
  const BLOT_PRIZE = 5;
  const SPEEDUP = 0.97;       // the gap between words shrinks after each right answer

  function esc(s) {
    return String(s ?? '').replace(/[&<>"']/g, (ch) => ({
      '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#039;',
    }[ch]));
  }

  function shuffle(a) {
    for (let i = a.length - 1; i > 0; i--) {
      const j = Math.floor(Math.random() * (i + 1));
      [a[i], a[j]] = [a[j], a[i]];
    }
    return a;
  }

  // the rider in the corner: calm, grins at a good answer, gets scared or swears at a bad one
  const BUST_SVG = `
    <svg viewBox="0 0 60 64" aria-hidden="true">
      <path d="M8 64c0-14 9-20 22-20s22 6 22 20z" fill="#2c2416" stroke="#c9a24a" stroke-width="1"/>
      <g fill="#e2c06a"><rect x="15" y="50" width="2.5" height="8" rx="1"/><rect x="19" y="50" width="2.5" height="8" rx="1"/>
        <rect x="38.5" y="50" width="2.5" height="8" rx="1"/><rect x="42.5" y="50" width="2.5" height="8" rx="1"/></g>
      <path d="M30 44v20" stroke="#c9a24a" stroke-width="1"/>
      <circle cx="30" cy="32" r="13" fill="#e8c9a0"/>
      <path d="M15 24c-1-14 4-21 15-21s16 7 15 21z" fill="#3b3226"/>
      <path d="M16 19c5-2 9-2 14 0s9 2 14 0M17 12c4-2 8-2 13 0s9 2 13 0" stroke="#5a4c38" stroke-width="2" fill="none"/>
      <path d="M15 24h30" stroke="#c9a24a" stroke-width="1.5"/>
      <g class="m m-calm">
        <path d="M22 28h5M33 28h5" stroke="#1b1510" stroke-width="1.6" stroke-linecap="round"/>
        <circle cx="24.5" cy="31" r="1.4" fill="#1b1510"/><circle cx="35.5" cy="31" r="1.4" fill="#1b1510"/>
        <path d="M20 38c3 3 7 1 10 0 3 1 7 3 10 0-2 4-7 4-10 2-3 2-8 2-10-2z" fill="#1b1510"/>
      </g>
      <g class="m m-grin">
        <path d="M22 28.5l5-.5M33 26l5-1.5" stroke="#1b1510" stroke-width="1.6" stroke-linecap="round"/>
        <path d="M22.5 31.5q2-1.6 4 0M33.5 31.5q2-1.6 4 0" stroke="#1b1510" stroke-width="1.5" fill="none" stroke-linecap="round"/>
        <path d="M19 36c3 3 8 0 11-1 3 1 8 2 12-3-2 6-8 6-12 4-3 2-9 3-11 0z" fill="#1b1510"/>
        <path d="M27 41q5 2 9-1" stroke="#7a3b2a" stroke-width="1.4" fill="none" stroke-linecap="round"/>
      </g>
      <g class="m m-scared">
        <path d="M21 25.5q3-2 6 0M33 25.5q3-2 6 0" stroke="#1b1510" stroke-width="1.6" fill="none" stroke-linecap="round"/>
        <circle cx="24.5" cy="31" r="3" fill="#fff" stroke="#1b1510" stroke-width="1"/><circle cx="24.5" cy="31" r="1.2" fill="#1b1510"/>
        <circle cx="35.5" cy="31" r="3" fill="#fff" stroke="#1b1510" stroke-width="1"/><circle cx="35.5" cy="31" r="1.2" fill="#1b1510"/>
        <path d="M21 38c3 2 6 1 9 0 3 1 6 2 9 0-2 3-6 3-9 2-3 1-7 1-9-2z" fill="#1b1510"/>
        <ellipse cx="30" cy="42" rx="2.4" ry="2.8" fill="#5a2a1c"/>
        <path d="M44 22q2 4 0 6q-2-2 0-6z" fill="#9fd3ff"/>
      </g>
      <g class="m m-angry">
        <path d="M21 26l6 2.5M39 26l-6 2.5" stroke="#1b1510" stroke-width="2" stroke-linecap="round"/>
        <circle cx="24.5" cy="31" r="1.4" fill="#1b1510"/><circle cx="35.5" cy="31" r="1.4" fill="#1b1510"/>
        <path d="M19 39c3-3 8-1 11-2 3 1 8-1 11 2-3-1-8 0-11 1-3-1-8-2-11-1z" fill="#1b1510"/>
        <rect x="26" y="40.5" width="8" height="2.6" rx=".8" fill="#fff" stroke="#1b1510" stroke-width=".7"/>
      </g>
    </svg>`;

  function mount(el, opts) {
    const t = opts.t || ((k) => k);
    const pick = opts.pick || ((v) => v);
    const blots = opts.blots || null;
    let deck = opts.deck;
    let level = LEVELS[opts.difficulty] ? opts.difficulty : 'normal';

    let bins = [];          // [{ name, t }]
    let pool = [];          // words still to come in this cycle
    let all = [];           // every word of the chosen bins
    let queue = [];         // [{ uid, w, tr, bin, el, front }]
    let uid = 0;
    let running = false;
    let timeLeft = 0;       // ms
    let gap = 0;            // ms between words
    let nextAt = 0;
    let lastTs = 0;
    let raf = 0;
    let score = 0;
    let elapsed = 0;        // ms played, for the record
    let startAt = 0;
    let quickRun = 0;
    let rightRun = 0;
    let lastWord = '';
    let geo = { cw: 90, ch: 122 };

    el.innerHTML = `
      <div class="lgs">
        <div class="lgs-head">
          <div class="lgs-clock"><b class="lgs-time">0</b><span>${esc(t('lingua.sp.sec'))}</span></div>
          <div class="lgs-score"><span>${esc(t('lingua.sp.score'))}</span><b class="lgs-n">0</b></div>
          <div class="lgs-run" title="${esc(t('lingua.sp.runTip', { n: RUN_N, s: RUN_BONUS }))}">${'<i></i>'.repeat(RUN_N)}</div>
          <div class="lgs-rider is-calm"><span class="lgs-bubble"></span>${BUST_SVG}</div>
        </div>
        <div class="lgs-timebar"><i></i></div>
        <div class="lgs-lane"></div>
        <div class="lgs-bins"></div>
        <div class="lgs-fx"></div>
        <div class="lgs-pop"></div>
      </div>`;
    const box = el.querySelector('.lgs');
    const timeEl = el.querySelector('.lgs-time');
    const barEl = el.querySelector('.lgs-timebar i');
    const scoreEl = el.querySelector('.lgs-n');
    const runEl = el.querySelector('.lgs-run');
    const lane = el.querySelector('.lgs-lane');
    const binsEl = el.querySelector('.lgs-bins');
    const fx = el.querySelector('.lgs-fx');
    const pop = el.querySelector('.lgs-pop');
    const riderEl = el.querySelector('.lgs-rider');
    const bubbleEl = el.querySelector('.lgs-bubble');
    let moodTimer = 0;

    function mood(m, say) {
      riderEl.className = `lgs-rider is-${m}`;
      void riderEl.offsetWidth;
      riderEl.classList.add('is-pop');
      bubbleEl.textContent = say || '';
      bubbleEl.hidden = !say;
      clearTimeout(moodTimer);
      moodTimer = setTimeout(() => { riderEl.className = 'lgs-rider is-calm'; bubbleEl.hidden = true; }, 1500);
    }
    const SWEAR = ['#@%!', '@$#!', '%#@&!'];
    const oops = () => (Math.random() < 0.5 ? mood('scared', '!!') : mood('angry', SWEAR[Math.floor(Math.random() * SWEAR.length)]));

    const bestKey = () => `lingua-speed-time:${deck && deck.title}:${level}`;
    const getBest = () => { try { return Number(localStorage.getItem(bestKey())) || 0; } catch (e) { return 0; } };
    const setBest = (n) => { try { localStorage.setItem(bestKey(), String(n)); } catch (e) { /* ignore */ } };

    // ---------- Setup ----------

    function prepare() {
      stop();
      const L = LEVELS[level];
      const cats = deck.categories.filter((c) => c.cards.some((w) => w.w));
      const chosen = shuffle(cats.slice()).slice(0, Math.min(L.bins, cats.length));
      bins = chosen.map((c) => ({ name: c.name, t: c.t }));
      all = [];
      chosen.forEach((c, bi) => c.cards.forEach((w) => {
        if (w.w) all.push({ w: w.w2 ? `${w.w} ${w.w2}` : w.w, tr: w.t, bin: bi, img: w.img || '', showWord: !w.img || !!w.imgPair });
      }));
      pool = [];
      queue.forEach((q) => q.el.remove());
      queue = [];
      score = 0;
      elapsed = 0;
      quickRun = 0;
      rightRun = 0;
      timeLeft = L.time * 1000;
      gap = L.every * 1000;
      binsEl.style.setProperty('--b', String(bins.length));
      binsEl.innerHTML = bins.map((b, i) => `
        <button type="button" class="lgs-bin" data-bin="${i}">
          <span class="lgs-bin__key">${i + 1}</span>
          <span class="lgs-bin__name"${deck.learn ? ` lang="${esc(deck.learn)}"` : ''}>${esc(b.name)}</span>
          <span class="lgs-bin__n">0</span>
        </button>`).join('');
      measure();
      paint();
      showPop('start');
    }

    function measure() {
      const w = lane.clientWidth || 320;
      const cw = Math.floor(Math.min(130, Math.max(92, w / 3.3)));
      geo = { cw, ch: Math.round(cw * 1.36) };
      box.style.setProperty('--cw', `${cw}px`);
      box.style.setProperty('--ch', `${geo.ch}px`);
      box.style.setProperty('--fs', `${Math.min(21, cw * 0.18).toFixed(1)}px`);
      lane.style.height = `${geo.ch + 24}px`;
      placeQueue();
    }

    function paint() {
      const s = Math.max(0, timeLeft / 1000);
      timeEl.textContent = s >= 10 ? String(Math.ceil(s)) : s.toFixed(1);
      timeEl.classList.toggle('is-low', s <= 10);
      barEl.style.width = `${Math.min(100, (timeLeft / (LEVELS[level].time * 1000)) * 100)}%`;
      scoreEl.textContent = `${score} / ${LEVELS[level].goal}`;
      [...runEl.children].forEach((r, k) => r.classList.toggle('is-on', k < quickRun % RUN_N));
    }

    // ---------- Overlay ----------

    function showPop(kind) {
      const best = getBest();
      const L = LEVELS[level];
      const secs = (ms) => (ms / 1000).toFixed(1);
      let title;
      let lines;
      let act = 'again';
      if (kind === 'start') {
        title = t('lingua.mode.speed');
        lines = [t('lingua.sp.intro', { n: L.goal, s: L.time })];
        if (best) lines.push(t('lingua.sp.best', { s: secs(best) }));
        act = 'go';
      } else if (kind === 'win') {
        const rec = !best || elapsed < best;
        if (rec) setBest(Math.round(elapsed));
        title = t('lingua.sp.win');
        lines = [t('lingua.sp.time', { s: secs(elapsed) }), rec ? t('lingua.sp.record') : t('lingua.sp.best', { s: secs(best) })];
      } else {
        title = t('lingua.sp.over');
        lines = [t('lingua.sp.result', { n: score, g: L.goal })];
        if (best) lines.push(t('lingua.sp.best', { s: secs(best) }));
      }
      pop.innerHTML = `
        <div class="lg-end__box">
          <p class="lg-end__title">${esc(title)}</p>
          ${lines.map((s) => `<p class="lg-end__sub">${esc(s)}</p>`).join('')}
          <div class="lg-end__btns"><button type="button" class="lg-btn lg-btn--main" data-sp="${act}">${esc(t(act === 'go' ? 'lingua.sp.go' : 'lingua.sp.again'))}</button></div>
        </div>`;
      pop.hidden = false;
      const b = pop.querySelector('[data-sp]');
      b.addEventListener('click', () => (b.dataset.sp === 'go' ? go() : (prepare(), go())));
    }

    // ---------- Loop ----------

    function go() {
      pop.hidden = true;
      running = true;
      lastTs = performance.now();
      startAt = lastTs;
      nextAt = lastTs;
      raf = requestAnimationFrame(tick);
    }

    function tick(ts) {
      if (!running) return;
      const dt = Math.min(100, ts - lastTs);
      lastTs = ts;
      timeLeft -= dt;
      elapsed = ts - startAt;
      if (ts >= nextAt) {
        arrive(ts);
        nextAt = ts + gap;
      }
      if (timeLeft <= 0) { finish(); return; }
      paint();
      raf = requestAnimationFrame(tick);
    }

    function stop() {
      running = false;
      cancelAnimationFrame(raf);
    }

    function finish(won) {
      stop();
      elapsed = performance.now() - startAt;
      if (!won) timeLeft = 0;
      paint();
      for (const q of queue) q.el.classList.add('is-out');
      if (won) mood('grin', '!');
      showPop(won ? 'win' : 'end');
    }

    function nextWord() {
      if (!pool.length) pool = shuffle(all.slice());
      let w = pool.pop();
      // the same word twice in a row looks like a glitch
      if (w.w === lastWord && pool.length) { const o = pool.pop(); pool.unshift(w); w = o; }
      lastWord = w.w;
      return w;
    }

    function arrive(ts) {
      if (queue.length >= QUEUE) {
        const old = queue.shift();
        old.el.classList.add('is-drop');
        setTimeout(() => old.el.remove(), 500);
        timeLeft -= DROP * 1000;
        quickRun = 0;
        rightRun = 0;
        flash(`−${DROP}`, false);
        mood('scared', '!!');
        if (queue[0]) queue[0].front = ts;
      }
      const w = nextWord();
      const d = document.createElement('div');
      d.className = 'lg-card lgs-card is-new' + (w.img ? ' lg-card--img' : '') + (w.img && w.showWord ? ' has-word' : '');
      const pic = w.img ? `<img class="lg-card__img" src="${esc(w.img)}" alt="" draggable="false">` : '';
      d.innerHTML = `<span class="lg-card__face">${pic}<span class="lg-card__w"${deck.learn ? ` lang="${esc(deck.learn)}"` : ''}>${w.showWord ? esc(w.w) : ''}</span></span>`;
      lane.append(d);
      const q = { uid: ++uid, ...w, el: d, front: queue.length ? 0 : ts };
      queue.push(q);
      fit(d);
      placeQueue();
      requestAnimationFrame(() => d.classList.remove('is-new'));
    }

    // the front word sits on the left, the rest wait to the right, smaller
    function placeQueue() {
      const w = lane.clientWidth;
      queue.forEach((q, k) => {
        const s = k === 0 ? 1 : 0.78;
        const x = k === 0 ? Math.max(0, w * 0.5 - geo.cw * 1.35) : w * 0.5 - geo.cw * 0.1 + (k - 1) * geo.cw * 0.55;
        q.el.style.transform = `translate(${x}px, ${k === 0 ? 12 : 12 + geo.ch * 0.11}px) scale(${s})`;
        q.el.style.zIndex = String(50 - k);
        q.el.classList.toggle('is-front', k === 0);
      });
    }

    const ruler = document.createElement('canvas').getContext('2d');
    function fit(d) {
      const w = d.querySelector('.lg-card__w');
      if (!w.textContent) return;
      const cs = getComputedStyle(w);
      ruler.font = `${cs.fontWeight} ${cs.fontSize} ${cs.fontFamily}`;
      const need = Math.max(...w.textContent.split(/\s+/).map((s) => ruler.measureText(s).width));
      const avail = geo.cw - 14;
      if (need > avail) w.style.fontSize = `${Math.max(8, parseFloat(cs.fontSize) * avail / need).toFixed(1)}px`;
    }

    function flash(text, good) {
      const f = document.createElement('span');
      f.className = 'lgs-flash' + (good ? ' is-good' : '');
      f.textContent = text;
      fx.append(f);
      setTimeout(() => f.remove(), 1000);
    }

    // ---------- Answers ----------

    function answer(q, bi) {
      if (!running || !q) return;
      const now = performance.now();
      const binEl = binsEl.children[bi];
      if (q.bin === bi) {
        const quick = q.front && now - q.front <= QUICK_MS;
        score++;
        rightRun++;
        mood('grin');
        if (score >= LEVELS[level].goal) { binEl.querySelector('.lgs-bin__n').textContent = String(Number(binEl.querySelector('.lgs-bin__n').textContent) + 1); q.el.remove(); queue = queue.filter((x) => x !== q); finish(true); return; }
        binEl.querySelector('.lgs-bin__n').textContent = String(Number(binEl.querySelector('.lgs-bin__n').textContent) + 1);
        gap = Math.max(LEVELS[level].fastest * 1000, gap * SPEEDUP);
        if (quick) {
          quickRun++;
          timeLeft += QUICK_BONUS * 1000;
          if (quickRun % RUN_N === 0) { timeLeft += RUN_BONUS * 1000; flash(`+${RUN_BONUS}`, true); } else flash(`+${QUICK_BONUS}`, true);
        } else quickRun = 0;
        if (blots && rightRun % BLOT_RUN === 0) { blots.add(BLOT_PRIZE); flash(`+${BLOT_PRIZE} ✒`, true); }
        // the word flies into its bin
        const a = lane.getBoundingClientRect();
        const b = binEl.getBoundingClientRect();
        q.el.style.transform = `translate(${b.left - a.left + b.width / 2 - geo.cw / 2}px, ${b.top - a.top}px) scale(.4)`;
        q.el.classList.add('is-in');
        q.el.classList.remove('is-front');
        setTimeout(() => q.el.remove(), 350);
        queue = queue.filter((x) => x !== q);
        if (queue[0] && !queue[0].front) queue[0].front = now;
        binEl.classList.remove('is-right', 'is-wrong');
        void binEl.offsetWidth;
        binEl.classList.add('is-right');
        placeQueue();
        // an empty lane: the next word comes at once
        if (!queue.length) nextAt = Math.min(nextAt, now + 250);
      } else {
        timeLeft -= WRONG * 1000;
        quickRun = 0;
        rightRun = 0;
        flash(`−${WRONG}`, false);
        oops();
        binEl.classList.remove('is-right', 'is-wrong');
        void binEl.offsetWidth;
        binEl.classList.add('is-wrong');
        q.el.classList.remove('is-shake');
        void q.el.offsetWidth;
        q.el.classList.add('is-shake');
      }
      paint();
    }

    binsEl.addEventListener('click', (e) => {
      const b = e.target.closest('[data-bin]');
      if (b && !drag) answer(queue[0], Number(b.dataset.bin));
    });

    const onKey = (e) => {
      if (!running || el.closest('[hidden]')) return;
      const n = Number(e.key);
      if (n >= 1 && n <= bins.length) { e.preventDefault(); answer(queue[0], n - 1); }
    };
    document.addEventListener('keydown', onKey);

    // drag any waiting word onto a bin; a long press shows the translation
    let drag = null;
    lane.addEventListener('pointerdown', (e) => {
      const d = e.target.closest('.lgs-card');
      const q = d && queue.find((x) => x.el === d);
      if (!q || !running) return;
      const r = d.getBoundingClientRect();
      drag = { q, x: e.clientX, y: e.clientY, ox: r.left, oy: r.top, moved: false, pid: e.pointerId };
      drag.timer = setTimeout(() => {
        if (drag && !drag.moved) {
          const tr = pick(q.tr);
          flash(tr || t('lingua.noTr'), true);
        }
      }, 420);
      try { d.setPointerCapture(e.pointerId); } catch (err) { /* ignore */ }
    });
    lane.addEventListener('pointermove', (e) => {
      if (!drag || e.pointerId !== drag.pid) return;
      const dx = e.clientX - drag.x;
      const dy = e.clientY - drag.y;
      if (!drag.moved && Math.hypot(dx, dy) < 8) return;
      if (!drag.moved) { drag.moved = true; clearTimeout(drag.timer); }
      const a = lane.getBoundingClientRect();
      drag.q.el.classList.add('is-drag');
      drag.q.el.style.zIndex = '90';
      drag.q.el.style.transform = `translate(${drag.ox - a.left + dx}px, ${drag.oy - a.top + dy}px) scale(1)`;
    });
    const endDrag = (e) => {
      if (!drag || (e && e.pointerId !== drag.pid)) return;
      const d = drag;
      clearTimeout(d.timer);
      d.q.el.classList.remove('is-drag');
      setTimeout(() => { drag = null; }, 0);
      if (!d.moved) { drag = null; return; }
      const under = e ? document.elementsFromPoint(e.clientX, e.clientY) : [];
      const bin = under.map((n) => n.closest && n.closest('[data-bin]')).find(Boolean);
      if (bin) {
        if (queue[0] !== d.q && !d.q.front) d.q.front = performance.now() - QUICK_MS;   // only the front word counts as quick
        answer(d.q, Number(bin.dataset.bin));
      }
      placeQueue();
    };
    lane.addEventListener('pointerup', endDrag);
    lane.addEventListener('pointercancel', endDrag);

    let rt = 0;
    const onResize = () => { clearTimeout(rt); rt = setTimeout(measure, 80); };
    window.addEventListener('resize', onResize);

    prepare();

    return {
      setDeck(next) { deck = next; prepare(); },
      setDifficulty(k) { if (LEVELS[k]) level = k; prepare(); },
      restart() { prepare(); },
      stop() { if (running) prepare(); },
      destroy() {
        stop();
        document.removeEventListener('keydown', onKey);
        window.removeEventListener('resize', onResize);
        el.innerHTML = '';
      },
    };
  }

  root.LinguaSpeed = { mount };
})(window);
