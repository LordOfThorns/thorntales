/* pn-workshop.js — the workshop of Polar Night: boards of cards (polar-night.html?ws).

   ?ws          the list of boards ("tables and schemes")
   ?ws=<id>     one board. The admin edits right there, every change is saved by itself
                (a moment after the last one); others only look (if the status lets them).

   A board (table pn_boards, column data):
     cards: [{ k, x, y, w, title, text, date, line, people: [{ note, name }], tags: [] }]
     links: [{ k, a, b, label }]        an arrow from card a to card b
   Storylines with their colours are shared by all boards (table pn_lines): a card takes the
   colour of its line. Uses window.PN from polar-night.js.
*/
(function () {
  'use strict';

  const db = window.Auth ? Auth.client : null;
  const W = 220; // default card width
  const GRID = 10;
  const PAD = 600; // empty room around the cards while editing
  const SAVE_MS = 1200;
  const MIN_SCALE = 0.15;
  const MAX_SCALE = 2;
  const SIZE_KEY = 'pn-ws-size'; // the size the board area was stretched to (this browser only)

  let PN = null;
  let t = (k) => k;
  let esc = (s) => String(s);

  const base = () => location.pathname;
  const wsUrl = (id) => `${base()}?ws${id ? `=${encodeURIComponent(id)}` : ''}`;
  const newKey = (p) => `${p}${Math.random().toString(36).slice(2, 8)}`;
  const snap = (v) => Math.round(v / GRID) * GRID;
  const shortName = (s) => String(s || '').replace(/\s*\(.*\)\s*$/, '').trim() || String(s || '');
  const NO_COLOR = '#8f9bb3';

  function normalize(data) {
    const d = data && typeof data === 'object' ? data : {};
    const cards = (Array.isArray(d.cards) ? d.cards : []).filter((c) => c && c.k).map((c) => ({
      k: String(c.k), x: Number(c.x) || 0, y: Number(c.y) || 0, w: Math.max(140, Math.min(480, Number(c.w) || W)),
      title: String(c.title || ''), text: String(c.text || ''), date: String(c.date || ''), line: String(c.line || ''),
      people: (Array.isArray(c.people) ? c.people : []).filter((p) => p && (p.note || p.name)).map((p) => ({ note: String(p.note || ''), name: String(p.name || '') })),
      tags: (Array.isArray(c.tags) ? c.tags : []).map(String).filter(Boolean),
    }));
    const keys = new Set(cards.map((c) => c.k));
    const links = (Array.isArray(d.links) ? d.links : []).filter((l) => l && keys.has(l.a) && keys.has(l.b) && l.a !== l.b)
      .map((l) => ({ k: String(l.k || newKey('l')), a: l.a, b: l.b, label: String(l.label || '') }));
    return { cards, links };
  }

  // ---------- routing ----------

  async function route(P) {
    PN = window.PN;
    ({ t, esc } = PN);
    const root = PN.root;
    root.innerHTML = `<p class="text-note">${esc(t('account.loading'))}</p>`;
    if (!db) { root.innerHTML = `<p class="text-note">${esc(t('ws.loadFailed'))}</p>`; return; }
    const [b, l, n] = await Promise.all([
      PN.soft(db.from('pn_boards').select('id,num,title,status,updated_at' + (P.ws ? ',data' : '')).order('num'), 'boards'),
      PN.soft(db.from('pn_lines').select('*').order('num'), 'lines'),
      PN.soft(db.from('pn_lore').select('id,title,kind'), 'notes'),
    ]);
    if (b.error) { root.innerHTML = `<p class="text-note">${esc(t('ws.loadFailed'))}: ${esc(b.error.message)}</p>`; return; }
    const boards = b.data || [];
    const lines = l.data || [];
    const notes = n.data || [];
    if (!P.ws) return list(boards);
    const row = boards.find((x) => x.id === P.ws);
    if (!row) return list(boards, PN.notFound());
    return board(row, lines, notes, boards);
  }

  // ---------- the list of boards ----------

  function list(boards, note) {
    const root = PN.root;
    PN.header(t('ws.title'), esc(t('ws.sub')));
    PN.crumbs([{ label: t('ws.title') }]);
    const shown = boards.filter((x) => PN.isAdmin || x.status !== 'draft');
    root.innerHTML = `
      ${note ? `<p class="text-note">${note}</p>` : ''}
      <h2 class="pn-part__title">${esc(t('ws.boards'))}</h2>
      ${shown.length ? `<ul class="ws-boards">${shown.map((x) => `
        <li class="ws-boards__item"><a href="${esc(wsUrl(x.id))}">${esc(x.title)}</a>${PN.statusMark(x)}</li>`).join('')}
      </ul>` : `<p class="text-note">${esc(t('ws.none'))}</p>`}
      ${PN.isAdmin ? `<p><button class="btn" type="button" data-act="new">${esc(t('ws.newBoard'))}</button></p>
      <p class="poem-edit__error" hidden></p>` : ''}
      <p class="texts-back"><a href="${esc(base())}">${esc(t('pn.toCycle'))}</a></p>`;
    root.querySelector('[data-act="new"]')?.addEventListener('click', async (e) => {
      e.currentTarget.disabled = true;
      const id = `board-${Date.now().toString(36)}`;
      const { error } = await db.from('pn_boards').insert({ id, title: t('ws.newTitle'), status: 'draft', data: { cards: [], links: [] }, num: boards.length + 1 });
      if (error) {
        const p = root.querySelector('.poem-edit__error');
        p.textContent = PN.failed(error);
        p.hidden = false;
        e.currentTarget.disabled = false;
        return;
      }
      location.href = wsUrl(id);
    });
  }

  // ---------- one board ----------

  function board(row, linesIn, notes, boards) {
    const root = PN.root;
    const edit = PN.isAdmin;
    const D = normalize(row.data);
    const meta = { title: row.title, status: row.status };
    let lines = linesIn.map((l) => ({ ...l }));
    const noteBy = new Map(notes.map((x) => [x.id, x]));
    const chars = notes.filter((x) => x.kind === 'character').sort((a, b) => a.title.localeCompare(b.title, 'ru'));
    const lineBy = () => new Map(lines.map((l) => [l.id, l]));
    const personName = (p) => (p.note && noteBy.get(p.note) ? shortName(noteBy.get(p.note).title) : p.name || '?');

    let sel = null; // { kind: 'c' | 'l', k } or { kind: 'g' } for several cards (their keys in picked)
    let picked = new Set();
    let arrowFrom = null;
    let filter = '';
    let scale = 1;
    let vb = null;
    let saveTimer = null;
    let saving = false;
    let pending = false;

    PN.header(meta.title, PN.statusMark(meta));
    PN.crumbs([{ label: t('ws.title'), href: wsUrl() }, { label: meta.title }]);
    root.innerHTML = `
      <div class="ws-bar">
        ${edit ? `
        <input class="input ws-bar__title" maxlength="200" value="${esc(meta.title)}" aria-label="${esc(t('ws.boardTitle'))}">
        <select class="input ws-bar__status" aria-label="${esc(t('pn.whoSees'))}">
          ${['draft', 'reviewers', 'members', 'public'].map((s) => `<option value="${s}"${s === meta.status ? ' selected' : ''}>${esc(t(`pn.status.${s}`))}</option>`).join('')}
        </select>
        <button class="btn" type="button" data-act="addCard">${esc(t('ws.addCard'))}</button>
        <button class="btn btn--ghost" type="button" data-act="lines" aria-expanded="false">${esc(t('ws.lines'))}</button>` : ''}
        <label class="ws-bar__filter"><span>${esc(t('ws.filter'))}</span> <select class="input" data-act="filter"></select></label>
        ${edit ? `<span class="ws-bar__state text-note" role="status"></span>` : ''}
      </div>
      <div class="ws-lines panel" hidden></div>
      <p class="text-note tree-hint">${esc(t(edit ? 'ws.hintEdit' : 'ws.hintView'))}</p>
      <div class="tree-wrap ws-wrap">
        <div class="tree-zoom" role="group">
          <button class="btn btn--ghost" type="button" data-zoom="out" aria-label="−">−</button>
          <button class="btn btn--ghost" type="button" data-zoom="fit">${esc(t('tree.fit'))}</button>
          <button class="btn btn--ghost" type="button" data-zoom="in" aria-label="+">+</button>
        </div>
        <div class="ws-frame"><div class="ws-canvas${edit ? ' is-edit' : ''}"><div class="ws-sizer"><div class="ws-stage">
          <svg class="ws-links" xmlns="http://www.w3.org/2000/svg">
            <defs><marker id="wsArrow" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="8" markerHeight="8" orient="auto-start-reverse">
              <path d="M0,0 L10,5 L0,10 z" class="ws-arrowhead"></path></marker></defs>
            <g class="ws-links__g"></g>
          </svg>
          <div class="ws-cards"></div>
        </div></div></div>
        <div class="ws-grip" title="${esc(t('ws.resize'))}" aria-hidden="true"></div></div>
        <aside class="tree-panel ws-panel" hidden></aside>
      </div>
      ${edit ? `<p class="poem-edit__actions"><span class="poem-edit__spacer"></span><button class="btn btn--ghost" type="button" data-act="deleteBoard">${esc(t('ws.deleteBoard'))}</button></p>` : ''}
      <p class="texts-back"><a href="${esc(wsUrl())}">${esc(t('ws.toList'))}</a></p>`;

    const canvas = root.querySelector('.ws-canvas');
    const sizer = root.querySelector('.ws-sizer');
    const stage = root.querySelector('.ws-stage');
    const svg = root.querySelector('.ws-links');
    const linkG = root.querySelector('.ws-links__g');
    const cardsBox = root.querySelector('.ws-cards');
    const panel = root.querySelector('.ws-panel');
    const linesBox = root.querySelector('.ws-lines');
    const stateEl = root.querySelector('.ws-bar__state');
    const filterSel = root.querySelector('[data-act="filter"]');
    const byK = (k) => D.cards.find((c) => c.k === k);
    const isPicked = (k) => (sel?.kind === 'c' && sel.k === k) || (sel?.kind === 'g' && picked.has(k));

    // ----- saving -----
    const setState = (s, cls) => { if (stateEl) { stateEl.textContent = s; stateEl.className = `ws-bar__state text-note${cls ? ` ${cls}` : ''}`; } };
    async function saveNow() {
      if (saving) { pending = true; return; }
      saving = true;
      pending = false;
      setState(t('ws.saving'));
      const { error } = await db.from('pn_boards').update({ title: meta.title || t('ws.untitled'), status: meta.status, data: D }).eq('id', row.id);
      saving = false;
      if (error) { setState(PN.failed(error), 'is-error'); pending = true; return; }
      if (pending) { saveNow(); return; }
      setState(t('ws.saved'));
    }
    const touch = () => {
      if (!edit) return;
      pending = true;
      setState(t('ws.unsaved'));
      clearTimeout(saveTimer);
      saveTimer = setTimeout(saveNow, SAVE_MS);
    };
    window.addEventListener('beforeunload', (e) => { if (pending || saving) { e.preventDefault(); e.returnValue = ''; } });

    // ----- the filter -----
    const drawFilter = () => {
      const lb = lineBy();
      const usedLines = [...new Set(D.cards.map((c) => c.line).filter(Boolean))].filter((id) => lb.has(id));
      const tags = [...new Set(D.cards.flatMap((c) => c.tags))].sort((a, b) => a.localeCompare(b, 'ru'));
      const people = [...new Map(D.cards.flatMap((c) => c.people).map((p) => [p.note || `n:${p.name}`, personName(p)]))].sort((a, b) => a[1].localeCompare(b[1], 'ru'));
      filterSel.innerHTML = `<option value="">${esc(t('ws.filterAll'))}</option>
        ${usedLines.length ? `<optgroup label="${esc(t('ws.line'))}">${usedLines.map((id) => `<option value="line:${esc(id)}">${esc(lb.get(id).name)}</option>`).join('')}</optgroup>` : ''}
        ${tags.length ? `<optgroup label="${esc(t('ws.tags'))}">${tags.map((x) => `<option value="tag:${esc(x)}">#${esc(x)}</option>`).join('')}</optgroup>` : ''}
        ${people.length ? `<optgroup label="${esc(t('ws.people'))}">${people.map(([k, name]) => `<option value="p:${esc(k)}">${esc(name)}</option>`).join('')}</optgroup>` : ''}`;
      filterSel.value = filter;
      if (filterSel.value !== filter) filter = '';
    };
    const matches = (c) => {
      if (!filter) return true;
      const [kind, ...rest] = filter.split(':');
      const v = rest.join(':');
      if (kind === 'line') return c.line === v;
      if (kind === 'tag') return c.tags.includes(v);
      return c.people.some((p) => (p.note || `n:${p.name}`) === v);
    };
    filterSel.addEventListener('change', () => { filter = filterSel.value; render(); });

    // ----- drawing -----
    const cardHtml = (c) => {
      const line = lineBy().get(c.line);
      const color = line ? line.color : NO_COLOR;
      const cls = `ws-card${isPicked(c.k) ? ' is-sel' : ''}${arrowFrom && arrowFrom !== c.k ? ' is-target' : ''}${matches(c) ? '' : ' is-dim'}`;
      return `
        <div class="${cls}" data-k="${esc(c.k)}" style="left:${c.x - vb.x}px;top:${c.y - vb.y}px;width:${c.w}px;--c:${color}">
          ${line || c.date ? `<div class="ws-card__head">${line ? `<span class="ws-card__line">${esc(line.name)}</span>` : '<span></span>'}${c.date ? `<span class="ws-card__date">${esc(c.date)}</span>` : ''}</div>` : ''}
          <div class="ws-card__title">${esc(c.title || t('ws.untitled'))}</div>
          ${c.text ? `<div class="ws-card__text">${esc(c.text.length > 400 ? `${c.text.slice(0, 400)}…` : c.text)}</div>` : ''}
          ${c.people.length ? `<div class="ws-card__people">${c.people.map((p) => `<span class="ws-chip">${esc(personName(p))}</span>`).join('')}</div>` : ''}
          ${c.tags.length ? `<div class="ws-card__tags">${c.tags.map((x) => `<span class="ws-tag">#${esc(x)}</span>`).join(' ')}</div>` : ''}
        </div>`;
    };
    const boxOf = (k) => {
      const el = cardsBox.querySelector(`[data-k="${CSS.escape(k)}"]`);
      const c = byK(k);
      return { x: c.x, y: c.y, w: c.w, h: el ? el.offsetHeight : 80 };
    };
    // where the line from the centre of r towards (tx, ty) leaves the box
    const edgePoint = (r, tx, ty) => {
      const cx = r.x + r.w / 2;
      const cy = r.y + r.h / 2;
      const dx = tx - cx;
      const dy = ty - cy;
      if (!dx && !dy) return [cx, cy];
      const k = Math.min(Math.abs((r.w / 2 + 4) / (dx || 1e-9)), Math.abs((r.h / 2 + 4) / (dy || 1e-9)));
      return [cx + dx * k, cy + dy * k];
    };
    const drawLinks = () => {
      linkG.innerHTML = D.links.map((l) => {
        const a = boxOf(l.a);
        const b = boxOf(l.b);
        const [x1, y1] = edgePoint(a, b.x + b.w / 2, b.y + b.h / 2);
        const [x2, y2] = edgePoint(b, a.x + a.w / 2, a.y + a.h / 2);
        const dim = !matches(byK(l.a)) || !matches(byK(l.b));
        const d = `M${x1 - vb.x},${y1 - vb.y} L${x2 - vb.x},${y2 - vb.y}`;
        return `<g class="ws-link${sel?.kind === 'l' && sel.k === l.k ? ' is-sel' : ''}${dim ? ' is-dim' : ''}" data-link="${esc(l.k)}">
          <path class="ws-link__hit" d="${d}"></path>
          <path class="ws-link__line" d="${d}" marker-end="url(#wsArrow)"></path>
          ${l.label ? `<text class="tree-link__label" x="${(x1 + x2) / 2 - vb.x}" y="${(y1 + y2) / 2 - vb.y}">${esc(l.label)}</text>` : ''}
        </g>`;
      }).join('');
    };
    const bounds = (pad) => {
      if (!D.cards.length) return { x: 0, y: 0, w: 1400, h: 800 };
      const xs = D.cards.map((c) => c.x);
      const ys = D.cards.map((c) => c.y);
      const x = Math.min(...xs) - pad;
      const y = Math.min(...ys) - pad;
      const hs = D.cards.map((c) => c.y + (cardsBox.querySelector(`[data-k="${CSS.escape(c.k)}"]`)?.offsetHeight || 200));
      return { x, y, w: Math.max(...D.cards.map((c) => c.x + c.w)) + pad - x, h: Math.max(...hs) + pad - y };
    };
    const applySize = () => {
      stage.style.width = `${vb.w}px`;
      stage.style.height = `${vb.h}px`;
      stage.style.transform = `scale(${scale})`;
      stage.style.setProperty('--ws-hit', `${Math.round(14 / Math.min(1, scale))}px`); // arrows stay easy to click when zoomed out
      sizer.style.width = `${vb.w * scale}px`;
      sizer.style.height = `${vb.h * scale}px`;
      svg.setAttribute('width', vb.w);
      svg.setAttribute('height', vb.h);
    };
    const render = () => {
      cardsBox.innerHTML = D.cards.map(cardHtml).join('');
      drawLinks();
    };
    // the area grows with the cards; it never shrinks while the page is open, so nothing jumps
    const grow = () => {
      const nb = bounds(edit ? PAD : 40);
      if (!vb) { vb = nb; applySize(); render(); return; }
      const x = Math.min(vb.x, nb.x);
      const y = Math.min(vb.y, nb.y);
      const nv = { x, y, w: Math.max(vb.x + vb.w, nb.x + nb.w) - x, h: Math.max(vb.y + vb.h, nb.y + nb.h) - y };
      const dx = (vb.x - nv.x) * scale;
      const dy = (vb.y - nv.y) * scale;
      vb = nv;
      applySize();
      render();
      canvas.scrollLeft += dx;
      canvas.scrollTop += dy;
    };
    const fit = () => {
      const b = bounds(30);
      scale = Math.max(MIN_SCALE, Math.min(1, (canvas.clientWidth - 2) / b.w, (canvas.clientHeight - 2) / b.h));
      applySize();
      canvas.scrollLeft = (b.x - vb.x) * scale;
      canvas.scrollTop = (b.y - vb.y) * scale;
    };
    // zoom keeping the board point at (ox, oy) of the canvas in place (default: the centre)
    const zoom = (f, ox = canvas.clientWidth / 2, oy = canvas.clientHeight / 2) => {
      const cx = (canvas.scrollLeft + ox) / scale;
      const cy = (canvas.scrollTop + oy) / scale;
      scale = Math.max(MIN_SCALE, Math.min(MAX_SCALE, scale * f));
      applySize();
      canvas.scrollLeft = cx * scale - ox;
      canvas.scrollTop = cy * scale - oy;
    };
    // the mouse wheel zooms around the pointer
    canvas.addEventListener('wheel', (e) => {
      e.preventDefault();
      const step = e.deltaMode === 1 ? 0.06 : e.deltaMode === 2 ? 1 : 0.0018;
      const r = canvas.getBoundingClientRect();
      zoom(Math.exp(-Math.max(-300, Math.min(300, e.deltaY)) * step), e.clientX - r.left - canvas.clientLeft, e.clientY - r.top - canvas.clientTop);
    }, { passive: false });
    root.querySelector('.tree-zoom').addEventListener('click', (e) => {
      const b = e.target.closest('[data-zoom]');
      if (!b) return;
      if (b.dataset.zoom === 'fit') fit();
      else zoom(b.dataset.zoom === 'in' ? 1.25 : 0.8);
    });
    // a point of the page -> board coordinates
    const toBoard = (ev) => {
      const r = stage.getBoundingClientRect();
      return { x: (ev.clientX - r.left) / scale + vb.x, y: (ev.clientY - r.top) / scale + vb.y };
    };

    // ----- the side panel -----
    const chipList = (items, f) => items.map((x, i) => `<span class="ws-chip">${esc(x)}${edit ? ` <button type="button" class="ws-chip__x" data-del="${f}" data-i="${i}" aria-label="×">×</button>` : ''}</span>`).join('');
    const drawPanel = () => {
      if (!sel) { panel.hidden = true; panel.innerHTML = ''; return; }
      panel.hidden = false;
      if (sel.kind === 'g') {
        const cs = [...picked].map(byK).filter(Boolean);
        const same = cs.every((c) => c.line === cs[0].line) ? cs[0].line : null;
        panel.innerHTML = `
          <h2 class="tree-panel__name">${esc(t('ws.picked', { n: cs.length }))}</h2>
          <p class="tree-panel__hint">${esc(t('ws.pickedHint'))}</p>
          <label class="field"><span class="field__label">${esc(t('ws.line'))}</span>
            <select class="input" data-gf="line">
              ${same === null ? `<option value="" selected disabled>${esc(t('ws.lineMixed'))}</option>` : ''}
              <option value=""${same === '' ? ' selected' : ''}>${esc(t('ws.noLine'))}</option>
              ${lines.map((l) => `<option value="${esc(l.id)}"${l.id === same ? ' selected' : ''}>${esc(l.name)}</option>`).join('')}</select></label>
          <div class="ws-panel__acts">
            <button class="btn btn--ghost" type="button" data-act="unpick">${esc(t('ws.unpick'))}</button>
            <button class="btn btn--ghost" type="button" data-act="delCards">${esc(t('ws.deleteCards'))}</button>
          </div>`;
        return;
      }
      if (sel.kind === 'c') {
        const c = byK(sel.k);
        const line = lineBy().get(c.line);
        if (!edit) {
          panel.innerHTML = `
            ${line ? `<p class="ws-card__line" style="--c:${line.color}">${esc(line.name)}</p>` : ''}
            <h2 class="tree-panel__name">${esc(c.title || t('ws.untitled'))}</h2>
            ${c.date ? `<p class="text-meta">${esc(c.date)}</p>` : ''}
            ${c.text ? `<p class="ws-panel__text">${esc(c.text)}</p>` : ''}
            ${c.people.length ? `<p>${c.people.map((p) => (p.note && noteBy.get(p.note)
              ? `<a class="ws-chip" href="${esc(`${base()}?lore=${encodeURIComponent(p.note)}`)}">${esc(personName(p))}</a>`
              : `<span class="ws-chip">${esc(personName(p))}</span>`)).join(' ')}</p>` : ''}
            ${c.tags.length ? `<p>${c.tags.map((x) => `<span class="ws-tag">#${esc(x)}</span>`).join(' ')}</p>` : ''}`;
          return;
        }
        const allTags = [...new Set(D.cards.flatMap((x) => x.tags))].sort((a, b) => a.localeCompare(b, 'ru'));
        panel.innerHTML = `
          <label class="field"><span class="field__label">${esc(t('ws.cardTitle'))}</span>
            <input class="input" data-f="title" maxlength="200" value="${esc(c.title)}"></label>
          <label class="field"><span class="field__label">${esc(t('ws.line'))}</span>
            <select class="input" data-f="line"><option value="">${esc(t('ws.noLine'))}</option>
              ${lines.map((l) => `<option value="${esc(l.id)}"${l.id === c.line ? ' selected' : ''}>${esc(l.name)}</option>`).join('')}</select></label>
          <label class="field"><span class="field__label">${esc(t('ws.cardDate'))}</span>
            <input class="input" data-f="date" maxlength="60" value="${esc(c.date)}" placeholder="${esc(t('ws.cardDateHint'))}"></label>
          <label class="field"><span class="field__label">${esc(t('ws.cardText'))}</span>
            <textarea class="input ws-panel__area" data-f="text" maxlength="5000" rows="5">${esc(c.text)}</textarea></label>
          <div class="field"><span class="field__label">${esc(t('ws.people'))}</span>
            <div class="ws-chips">${chipList(c.people.map(personName), 'people')}</div>
            <input class="input" data-add="people" list="wsPeople" placeholder="${esc(t('ws.peopleHint'))}">
            <datalist id="wsPeople">${chars.map((x) => `<option value="${esc(x.title)}">`).join('')}</datalist></div>
          <div class="field"><span class="field__label">${esc(t('ws.tags'))}</span>
            <div class="ws-chips">${chipList(c.tags.map((x) => `#${x}`), 'tags')}</div>
            <input class="input" data-add="tags" list="wsTags" placeholder="${esc(t('ws.tagsHint'))}">
            <datalist id="wsTags">${allTags.map((x) => `<option value="${esc(x)}">`).join('')}</datalist></div>
          <div class="ws-panel__acts">
            <button class="btn" type="button" data-act="arrow">${esc(t('ws.arrow'))}</button>
            <button class="btn btn--ghost" type="button" data-act="dup">${esc(t('ws.duplicate'))}</button>
            <button class="btn btn--ghost" type="button" data-act="delCard">${esc(t('ws.deleteCard'))}</button>
          </div>
          ${arrowFrom ? `<p class="tree-panel__hint">${esc(t('ws.arrowHint'))}</p>` : ''}`;
      } else {
        const l = D.links.find((x) => x.k === sel.k);
        if (!edit) { sel = null; panel.hidden = true; return; }
        panel.innerHTML = `
          <h2 class="tree-panel__name">${esc(byK(l.a).title || t('ws.untitled'))} → ${esc(byK(l.b).title || t('ws.untitled'))}</h2>
          <label class="field"><span class="field__label">${esc(t('ws.arrowLabel'))}</span>
            <input class="input" data-f="label" maxlength="80" value="${esc(l.label)}"></label>
          <div class="ws-panel__acts">
            <button class="btn btn--ghost" type="button" data-act="reverse">${esc(t('ws.reverse'))}</button>
            <button class="btn btn--ghost" type="button" data-act="delLink">${esc(t('ws.deleteArrow'))}</button>
          </div>`;
      }
    };
    const select = (s) => { sel = s; if (!s || s.kind !== 'g') picked = new Set(); arrowFrom = null; render(); drawPanel(); };
    // several cards: one key turns into a plain selection, none clears it
    const pickSet = (keys) => {
      const ks = [...keys].filter((k) => byK(k));
      if (ks.length > 1) { picked = new Set(ks); select({ kind: 'g' }); } else select(ks.length ? { kind: 'c', k: ks[0] } : null);
    };
    const pickedKeys = () => (sel?.kind === 'g' ? [...picked] : sel?.kind === 'c' ? [sel.k] : []);

    panel.addEventListener('input', (e) => {
      if (e.target.dataset.gf === 'line' && sel?.kind === 'g') {
        for (const k of picked) { const c = byK(k); if (c) c.line = e.target.value; }
        touch();
        render();
        drawFilter();
        drawPanel();
        return;
      }
      const f = e.target.dataset.f;
      if (!f || !sel) return;
      if (sel.kind === 'c') {
        byK(sel.k)[f] = f === 'text' ? e.target.value : e.target.value.trim();
        render();
        if (f === 'line') drawFilter();
      } else {
        D.links.find((x) => x.k === sel.k)[f] = e.target.value.trim();
        drawLinks();
      }
      touch();
    });
    panel.addEventListener('keydown', (e) => {
      const f = e.target.dataset.add;
      if (!f || e.key !== 'Enter') return;
      e.preventDefault();
      const v = e.target.value.trim().replace(/^#/, '');
      if (!v) return;
      const c = byK(sel.k);
      if (f === 'tags') { if (!c.tags.includes(v)) c.tags.push(v); } else {
        const n = chars.find((x) => x.title.toLowerCase() === v.toLowerCase() || shortName(x.title).toLowerCase() === v.toLowerCase());
        const p = n ? { note: n.id, name: shortName(n.title) } : { note: '', name: v };
        if (!c.people.some((q) => (q.note && q.note === p.note) || (!q.note && q.name === p.name))) c.people.push(p);
      }
      touch();
      render();
      drawFilter();
      drawPanel();
      panel.querySelector(`[data-add="${f}"]`)?.focus();
    });
    panel.addEventListener('click', (e) => {
      const del = e.target.closest('[data-del]');
      if (del) {
        byK(sel.k)[del.dataset.del].splice(Number(del.dataset.i), 1);
        touch();
        render();
        drawFilter();
        drawPanel();
        return;
      }
      const b = e.target.closest('[data-act]');
      if (!b) return;
      const act = b.dataset.act;
      if (act === 'unpick') { select(null); return; }
      if (act === 'delCards') {
        const ks = new Set(picked);
        if (!confirm(t('ws.deleteCardsAsk', { n: ks.size }))) return;
        D.cards = D.cards.filter((c) => !ks.has(c.k));
        D.links = D.links.filter((l) => !ks.has(l.a) && !ks.has(l.b));
        touch();
        drawFilter();
        select(null);
        return;
      }
      if (act === 'arrow') { arrowFrom = sel.k; render(); drawPanel(); return; }
      if (act === 'dup') {
        const c = byK(sel.k);
        const copy = { ...c, k: newKey('c'), x: c.x + 30, y: c.y + 30, people: c.people.map((p) => ({ ...p })), tags: [...c.tags] };
        D.cards.push(copy);
        touch();
        sel = { kind: 'c', k: copy.k };
        grow();
        drawPanel();
        return;
      }
      if (act === 'delCard') {
        D.cards = D.cards.filter((c) => c.k !== sel.k);
        D.links = D.links.filter((l) => l.a !== sel.k && l.b !== sel.k);
        touch();
        drawFilter();
        select(null);
        return;
      }
      if (act === 'reverse') {
        const l = D.links.find((x) => x.k === sel.k);
        [l.a, l.b] = [l.b, l.a];
        touch();
        drawLinks();
        drawPanel();
        return;
      }
      if (act === 'delLink') {
        D.links = D.links.filter((l) => l.k !== sel.k);
        touch();
        select(null);
      }
    });

    // ----- storylines and their colours (shared by all boards) -----
    const drawLines = () => {
      linesBox.innerHTML = `
        <ul class="ws-lines__list">${lines.map((l) => `
          <li class="ws-lines__item" data-line="${esc(l.id)}">
            <input type="color" value="${esc(l.color)}" data-lf="color" aria-label="${esc(t('ws.lineColor'))}">
            <input class="input" value="${esc(l.name)}" maxlength="100" data-lf="name" aria-label="${esc(t('ws.lineName'))}">
            <button class="btn btn--ghost" type="button" data-lact="del" aria-label="${esc(t('ws.lineDelete'))}" title="${esc(t('ws.lineDelete'))}">×</button>
          </li>`).join('')}
        </ul>
        <p class="ws-lines__add"><input class="input" maxlength="100" placeholder="${esc(t('ws.lineName'))}" data-lnew>
          <button class="btn" type="button" data-lact="add">${esc(t('ws.addLine'))}</button></p>
        <p class="poem-edit__error" hidden></p>`;
    };
    const lineFail = (err) => { const p = linesBox.querySelector('.poem-edit__error'); if (p) { p.textContent = PN.failed(err); p.hidden = false; } };
    const lineTimers = new Map();
    linesBox.addEventListener('input', (e) => {
      const f = e.target.dataset.lf;
      const li = e.target.closest('[data-line]');
      if (!f || !li) return;
      const l = lines.find((x) => x.id === li.dataset.line);
      l[f] = f === 'name' ? e.target.value.trim() || l.name : e.target.value;
      render();
      drawFilter();
      clearTimeout(lineTimers.get(l.id));
      lineTimers.set(l.id, setTimeout(async () => {
        const { error } = await db.from('pn_lines').update({ name: l.name, color: l.color }).eq('id', l.id);
        if (error) lineFail(error);
      }, 600));
    });
    linesBox.addEventListener('click', async (e) => {
      const b = e.target.closest('[data-lact]');
      if (!b) return;
      if (b.dataset.lact === 'add') {
        const inp = linesBox.querySelector('[data-lnew]');
        const name = inp.value.trim();
        if (!name) { inp.focus(); return; }
        const palette = ['#7fb2e5', '#e5a97f', '#9fd49a', '#c99be8', '#e57f9a', '#e5d47f', '#7fe0d4', '#b8b8c8'];
        const l = { id: `line-${Date.now().toString(36)}`, num: lines.length + 1, name, color: palette[lines.length % palette.length] };
        const { error } = await db.from('pn_lines').insert(l);
        if (error) { lineFail(error); return; }
        lines.push(l);
        drawLines();
        drawPanel();
        return;
      }
      const li = b.closest('[data-line]');
      const l = lines.find((x) => x.id === li.dataset.line);
      if (!confirm(t('ws.lineDeleteAsk', { name: l.name }))) return;
      const { error } = await db.from('pn_lines').delete().eq('id', l.id);
      if (error) { lineFail(error); return; }
      lines = lines.filter((x) => x.id !== l.id);
      drawLines();
      render();
      drawFilter();
      drawPanel();
    });

    // ----- the bar -----
    if (edit) {
      const titleIn = root.querySelector('.ws-bar__title');
      titleIn.addEventListener('input', () => {
        meta.title = titleIn.value.trim();
        PN.header(meta.title || t('ws.untitled'), PN.statusMark(meta));
        touch();
      });
      root.querySelector('.ws-bar__status').addEventListener('change', (e) => {
        meta.status = e.target.value;
        PN.header(meta.title || t('ws.untitled'), PN.statusMark(meta));
        touch();
      });
      root.querySelector('[data-act="lines"]').addEventListener('click', (e) => {
        linesBox.hidden = !linesBox.hidden;
        e.currentTarget.setAttribute('aria-expanded', String(!linesBox.hidden));
        if (!linesBox.hidden) drawLines();
      });
      const addCard = (x, y) => {
        const c = { k: newKey('c'), x: snap(x), y: snap(y), w: W, title: '', text: '', date: '', line: '', people: [], tags: [] };
        while (D.cards.some((o) => Math.abs(o.x - c.x) < 40 && Math.abs(o.y - c.y) < 40)) { c.x += 30; c.y += 30; }
        D.cards.push(c);
        touch();
        sel = { kind: 'c', k: c.k };
        arrowFrom = null;
        grow();
        drawPanel();
        panel.querySelector('[data-f="title"]')?.focus();
      };
      root.querySelector('[data-act="addCard"]').addEventListener('click', () => {
        addCard(vb.x + (canvas.scrollLeft + canvas.clientWidth / 2) / scale - W / 2, vb.y + (canvas.scrollTop + canvas.clientHeight / 2) / scale - 50);
      });
      canvas.addEventListener('dblclick', (e) => {
        if (e.target.closest('.ws-card, .ws-link')) return;
        const p = toBoard(e);
        addCard(p.x - W / 2, p.y - 20);
      });
      root.querySelector('[data-act="deleteBoard"]').addEventListener('click', async () => {
        if (!confirm(t('ws.deleteAsk', { title: meta.title }))) return;
        clearTimeout(saveTimer);
        pending = false;
        const { error } = await db.from('pn_boards').delete().eq('id', row.id);
        if (error) { setState(PN.failed(error), 'is-error'); return; }
        location.href = wsUrl();
      });
    }

    // ----- cards: click, drag (the picked ones move together); arrows -----
    // Shift / Ctrl + click adds a card to the selection or takes it away.
    let drag = null;
    const cardEl = (k) => cardsBox.querySelector(`[data-k="${CSS.escape(k)}"]`);
    canvas.addEventListener('pointerdown', (e) => {
      const el = e.target.closest('.ws-card');
      if (!edit || !el || e.button > 0) return;
      const c = byK(el.dataset.k);
      const keys = isPicked(c.k) && sel.kind === 'g' ? [...picked] : [c.k];
      const items = keys.map(byK).filter(Boolean).map((x) => ({ c: x, el: cardEl(x.k), ox: x.x, oy: x.y }));
      drag = { c, items, p0: toBoard(e), sx: e.clientX, sy: e.clientY, moved: false, id: e.pointerId };
      try { el.setPointerCapture(e.pointerId); } catch (err) { /* no such pointer */ }
    });
    canvas.addEventListener('pointermove', (e) => {
      if (!drag || e.pointerId !== drag.id) return;
      if (!drag.moved && Math.hypot(e.clientX - drag.sx, e.clientY - drag.sy) < 4) return;
      drag.moved = true;
      const p = toBoard(e);
      const dx = p.x - drag.p0.x;
      const dy = p.y - drag.p0.y;
      for (const it of drag.items) {
        it.c.x = it.ox + dx;
        it.c.y = it.oy + dy;
        if (it.el) { it.el.style.left = `${it.c.x - vb.x}px`; it.el.style.top = `${it.c.y - vb.y}px`; }
      }
      drawLinks();
    });
    const endDrag = (e) => {
      if (!drag || e.pointerId !== drag.id) return;
      const d = drag;
      drag = null;
      if (d.moved) {
        // snap by the grabbed card so the group keeps its shape
        const sx = snap(d.c.x) - d.c.x;
        const sy = snap(d.c.y) - d.c.y;
        for (const it of d.items) { it.c.x = Math.round(it.c.x + sx); it.c.y = Math.round(it.c.y + sy); }
        touch();
        grow();
        return;
      }
      if (arrowFrom) {
        if (d.c.k !== arrowFrom && !D.links.some((l) => l.a === arrowFrom && l.b === d.c.k)) {
          D.links.push({ k: newKey('l'), a: arrowFrom, b: d.c.k, label: '' });
          touch();
        }
        const from = arrowFrom;
        arrowFrom = null;
        sel = { kind: 'c', k: from };
        render();
        drawPanel();
        return;
      }
      if (e.shiftKey || e.ctrlKey || e.metaKey) {
        const ks = new Set(pickedKeys());
        if (ks.has(d.c.k)) ks.delete(d.c.k); else ks.add(d.c.k);
        pickSet(ks);
        return;
      }
      select({ kind: 'c', k: d.c.k });
    };
    canvas.addEventListener('pointerup', endDrag);
    canvas.addEventListener('pointercancel', endDrag);

    // ----- click and drag an empty place (or anything, for readers) to move the board -----
    // Touch keeps the native scrolling; the middle button pans from anywhere.
    let pan = null;
    let panned = false; // swallow the click that ends a pan
    canvas.addEventListener('pointerdown', (e) => {
      if (drag || e.pointerType === 'touch') return;
      const onCard = edit && e.target.closest('.ws-card');
      if (!(e.button === 1 || (e.button === 0 && !onCard))) return;
      if (e.target.closest('input, textarea, select, button, a')) return;
      e.preventDefault(); // no text selection, no autoscroll of the middle button
      // Shift + drag on an empty place draws a frame that picks the cards it touches
      const band = edit && e.button === 0 && (e.shiftKey || e.ctrlKey || e.metaKey);
      pan = { id: e.pointerId, sx: e.clientX, sy: e.clientY, l: canvas.scrollLeft, t: canvas.scrollTop, moved: false, band, p0: band ? toBoard(e) : null, el: null };
      panned = false;
    });
    canvas.addEventListener('pointermove', (e) => {
      if (!pan || e.pointerId !== pan.id) return;
      const dx = e.clientX - pan.sx;
      const dy = e.clientY - pan.sy;
      if (!pan.moved) {
        if (Math.hypot(dx, dy) < 4) return;
        pan.moved = true;
        if (pan.band) { pan.el = document.createElement('div'); pan.el.className = 'ws-band'; stage.appendChild(pan.el); } else canvas.classList.add('is-panning');
        try { canvas.setPointerCapture(e.pointerId); } catch (err) { /* no such pointer */ }
      }
      if (pan.band) {
        const p = toBoard(e);
        pan.r = { x: Math.min(p.x, pan.p0.x), y: Math.min(p.y, pan.p0.y), w: Math.abs(p.x - pan.p0.x), h: Math.abs(p.y - pan.p0.y) };
        Object.assign(pan.el.style, { left: `${pan.r.x - vb.x}px`, top: `${pan.r.y - vb.y}px`, width: `${pan.r.w}px`, height: `${pan.r.h}px` });
        return;
      }
      canvas.scrollLeft = pan.l - dx;
      canvas.scrollTop = pan.t - dy;
    });
    const endPan = (e) => {
      if (!pan || e.pointerId !== pan.id) return;
      const p = pan;
      panned = p.moved;
      pan = null;
      canvas.classList.remove('is-panning');
      if (p.el) p.el.remove();
      if (p.band && p.r) {
        const hit = D.cards.filter((c) => {
          const b = boxOf(c.k);
          return b.x < p.r.x + p.r.w && b.x + b.w > p.r.x && b.y < p.r.y + p.r.h && b.y + b.h > p.r.y;
        }).map((c) => c.k);
        pickSet(new Set([...pickedKeys(), ...hit]));
      }
      if (panned) setTimeout(() => { panned = false; }, 0);
    };
    canvas.addEventListener('pointerup', endPan);
    canvas.addEventListener('pointercancel', endPan);

    // ----- the corner grip stretches the board area (height down, width both ways, centred) -----
    const wrap = root.querySelector('.ws-wrap');
    const grip = root.querySelector('.ws-grip');
    const outerW = () => wrap.parentElement.clientWidth;
    const maxW = () => Math.max(outerW(), document.documentElement.clientWidth - 24);
    let size = null; // { w, h } or null for the usual size
    try { size = JSON.parse(localStorage.getItem(SIZE_KEY) || 'null'); } catch (err) { size = null; }
    const applyFrame = () => {
      if (!size) {
        wrap.style.width = '';
        wrap.style.marginLeft = '';
        canvas.style.height = '';
        return;
      }
      const w = Math.round(Math.max(outerW(), Math.min(maxW(), size.w || 0)));
      const wide = w > outerW();
      wrap.style.width = wide ? `${w}px` : '';
      wrap.style.marginLeft = wide ? `${Math.round((outerW() - w) / 2)}px` : '';
      canvas.style.height = size.h ? `${Math.round(Math.max(240, Math.min(4000, size.h)))}px` : '';
    };
    const saveSize = () => { try { if (size) localStorage.setItem(SIZE_KEY, JSON.stringify(size)); else localStorage.removeItem(SIZE_KEY); } catch (err) { /* private mode */ } };
    let rs = null;
    grip.addEventListener('pointerdown', (e) => {
      if (e.button > 0) return;
      e.preventDefault();
      rs = { id: e.pointerId, sx: e.clientX, sy: e.clientY, w: wrap.offsetWidth, h: canvas.offsetHeight };
      grip.setPointerCapture(e.pointerId);
      document.body.classList.add('is-resizing');
    });
    grip.addEventListener('pointermove', (e) => {
      if (!rs || e.pointerId !== rs.id) return;
      // the area is centred, so the width changes twice as fast to keep the corner under the pointer
      size = { w: rs.w + 2 * (e.clientX - rs.sx), h: rs.h + (e.clientY - rs.sy) };
      applyFrame();
    });
    const endResize = (e) => {
      if (!rs || e.pointerId !== rs.id) return;
      rs = null;
      document.body.classList.remove('is-resizing');
      saveSize();
    };
    grip.addEventListener('pointerup', endResize);
    grip.addEventListener('pointercancel', endResize);
    grip.addEventListener('dblclick', () => { size = null; saveSize(); applyFrame(); });
    window.addEventListener('resize', applyFrame);
    applyFrame();

    canvas.addEventListener('click', (e) => {
      if (panned) { panned = false; return; }
      const card = e.target.closest('.ws-card');
      if (card) { if (!edit) select({ kind: 'c', k: card.dataset.k }); return; }
      const l = e.target.closest('.ws-link');
      if (l && edit) { select({ kind: 'l', k: l.dataset.link }); return; }
      if (!arrowFrom && !e.target.closest('.tree-zoom')) select(null);
    });
    document.addEventListener('keydown', (e) => {
      if (e.key === 'Escape' && (arrowFrom || sel)) { arrowFrom = null; select(null); return; }
      const typing = /^(INPUT|TEXTAREA|SELECT)$/.test(document.activeElement?.tagName || '');
      if (edit && !typing && e.key === 'Delete' && sel) {
        e.preventDefault();
        panel.querySelector(`[data-act="${{ c: 'delCard', g: 'delCards', l: 'delLink' }[sel.kind]}"]`)?.click();
      }
    });

    // ----- start -----
    drawFilter();
    vb = { x: -PAD, y: -PAD, w: 1400 + 2 * PAD, h: 800 + 2 * PAD };
    applySize();
    render(); // cards are measured once they are on the page
    vb = null;
    grow();
    if (D.cards.length) fit();
    if (edit) setState(t('ws.saved'));
  }

  window.PNWorkshop = { route };
})();
