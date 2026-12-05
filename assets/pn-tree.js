/* pn-tree.js — family trees of Polar Night (polar-night.html?lore&tree=<id>[&edit]).

   A tree is drawn by hand: cards of people placed freely, links between them.
   Data (table pn_trees, column data):
     people: [{ k, note, name, sex, born, x, y }]   note = id of a pn_lore note or '';
                                                    name = the name shown (a copy of the
                                                    note title when it is empty)
     links:  [{ k, a, b, type, label }]             type: parent (a is a parent of b) |
                                                    spouse | sibling | other
   Everyone who may see the tree sees the names in it; photos and links to notes only
   for notes the reader may open. Called from pn-lore.js with a context (see PNLore).
*/
(function () {
  'use strict';

  const W = 140; // card size in tree units
  const H = 156;
  const GRID = 10;
  const TYPES = ['parent', 'spouse', 'sibling', 'other'];
  const svgNS = 'http://www.w3.org/2000/svg';

  let C = null; // context from pn-lore.js
  let t = (k) => k;
  let esc = (s) => String(s);

  const newKey = (p) => `${p}${Math.random().toString(36).slice(2, 8)}`;
  const snap = (v) => Math.round(v / GRID) * GRID;
  // "Name (Full Name)" -> "Name"
  const shortName = (s) => String(s || '').replace(/\s*\(.*\)\s*$/, '').trim() || String(s || '');

  function normalize(data) {
    const d = data && typeof data === 'object' ? data : {};
    const people = (Array.isArray(d.people) ? d.people : []).filter((p) => p && p.k).map((p) => ({
      k: String(p.k), note: String(p.note || ''), name: String(p.name || ''), sex: ['m', 'f'].includes(p.sex) ? p.sex : '',
      born: String(p.born || ''), x: Number(p.x) || 0, y: Number(p.y) || 0,
    }));
    const keys = new Set(people.map((p) => p.k));
    const links = (Array.isArray(d.links) ? d.links : []).filter((l) => l && keys.has(l.a) && keys.has(l.b) && l.a !== l.b).map((l) => ({
      k: String(l.k || newKey('l')), a: l.a, b: l.b, type: TYPES.includes(l.type) ? l.type : 'other', label: String(l.label || ''),
    }));
    return { people, links };
  }

  // ---------- who is who to whom ----------

  function relations(D, k) {
    const byK = new Map(D.people.map((p) => [p.k, p]));
    const word = (other, m, f, any) => t(`tree.rel.${byK.get(other)?.sex === 'm' ? m : byK.get(other)?.sex === 'f' ? f : any}`);
    const parentsOf = (x) => D.links.filter((l) => l.type === 'parent' && l.b === x).map((l) => l.a);
    const childrenOf = (x) => D.links.filter((l) => l.type === 'parent' && l.a === x).map((l) => l.b);
    const out = [];
    const seen = new Set();
    const add = (other, rel, label) => {
      const key = `${other}|${rel}`;
      if (seen.has(key) || other === k) return;
      seen.add(key);
      out.push({ other, rel: label ? `${rel} (${label})` : rel });
    };
    for (const l of D.links) {
      if (l.a !== k && l.b !== k) continue;
      const other = l.a === k ? l.b : l.a;
      if (l.type === 'parent') {
        if (l.a === k) add(other, word(other, 'son', 'daughter', 'child'), l.label);
        else add(other, word(other, 'father', 'mother', 'parent'), l.label);
      } else if (l.type === 'spouse') add(other, word(other, 'husband', 'wife', 'spouse'), l.label);
      else if (l.type === 'sibling') add(other, word(other, 'brother', 'sister', 'sibling'), l.label);
      else add(other, l.label || t('tree.rel.link'));
    }
    // worked out from the links: siblings share a parent or are linked as siblings
    const siblingsOf = (x) => {
      const s = new Set();
      for (const l of D.links) if (l.type === 'sibling' && (l.a === x || l.b === x)) s.add(l.a === x ? l.b : l.a);
      for (const p of parentsOf(x)) for (const c of childrenOf(p)) s.add(c);
      s.delete(x);
      return [...s];
    };
    for (const s of siblingsOf(k)) add(s, word(s, 'brother', 'sister', 'sibling'));
    for (const p of parentsOf(k)) {
      for (const g of parentsOf(p)) add(g, word(g, 'grandfather', 'grandmother', 'grandparent'));
      for (const u of siblingsOf(p)) {
        add(u, word(u, 'uncle', 'aunt', 'auntUncle'));
        for (const c of childrenOf(u)) add(c, word(c, 'cousinM', 'cousinF', 'cousin'));
      }
    }
    for (const s of siblingsOf(k)) for (const c of childrenOf(s)) add(c, word(c, 'nephew', 'niece', 'nibling'));
    for (const c of childrenOf(k)) for (const g of childrenOf(c)) add(g, word(g, 'grandson', 'granddaughter', 'grandchild'));
    return out;
  }

  // ---------- drawing ----------

  function geometry(D) {
    const byK = new Map(D.people.map((p) => [p.k, p]));
    const cx = (p) => p.x + W / 2;
    const cy = (p) => p.y + H / 2;
    const isCouple = (a, b) => D.links.some((l) => l.type === 'spouse' && ((l.a === a && l.b === b) || (l.a === b && l.b === a)));
    const parentsOf = new Map();
    for (const l of D.links) if (l.type === 'parent') (parentsOf.get(l.b) || parentsOf.set(l.b, []).get(l.b)).push(l.a);
    const shapes = [];
    for (const l of D.links) {
      const a = byK.get(l.a);
      const b = byK.get(l.b);
      let d;
      let lx;
      let ly;
      if (l.type === 'parent') {
        const ps = parentsOf.get(l.b) || [];
        const top = b.y;
        if (ps.length === 2 && isCouple(ps[0], ps[1])) {
          // children of a couple hang from the middle of the marriage line
          const [p1, p2] = ps.map((k) => byK.get(k));
          const sx = (cx(p1) + cx(p2)) / 2;
          const sy = (cy(p1) + cy(p2)) / 2;
          const mid = Math.max(p1.y + H, p2.y + H, sy) + (top - Math.max(p1.y + H, p2.y + H)) / 2;
          d = `M${sx},${sy} V${mid} H${cx(b)} V${top}`;
          ly = (mid + top) / 2;
        } else {
          const from = a.y + H;
          const mid = from + (top - from) / 2;
          d = `M${cx(a)},${from} V${mid} H${cx(b)} V${top}`;
          ly = (mid + top) / 2;
        }
        lx = cx(b);
      } else if (l.type === 'sibling') {
        const up = Math.min(a.y, b.y) - 22;
        d = `M${cx(a)},${a.y} V${up} H${cx(b)} V${b.y}`;
        lx = (cx(a) + cx(b)) / 2;
        ly = up;
      } else {
        d = `M${cx(a)},${cy(a)} L${cx(b)},${cy(b)}`;
        lx = (cx(a) + cx(b)) / 2;
        ly = (cy(a) + cy(b)) / 2;
      }
      shapes.push({ l, d, lx, ly });
    }
    return shapes;
  }

  function linksSvg(D, sel) {
    return geometry(D).map(({ l, d, lx, ly }) => `
      <g class="tree-link tree-link--${l.type}${sel === l.k ? ' is-sel' : ''}" data-link="${esc(l.k)}">
        <path class="tree-link__hit" d="${d}"></path>
        ${l.type === 'spouse' ? `<path class="tree-link__under" d="${d}"></path>` : ''}
        <path class="tree-link__line" d="${d}"></path>
        ${l.label ? `<text class="tree-link__label" x="${lx}" y="${ly}">${esc(l.label)}</text>` : ''}
      </g>`).join('');
  }

  function bounds(D, pad) {
    if (!D.people.length) return { x: 0, y: 0, w: 1000, h: 600 };
    const xs = D.people.map((p) => p.x);
    const ys = D.people.map((p) => p.y);
    const x = Math.min(...xs) - pad;
    const y = Math.min(...ys) - pad - 30;
    return { x, y, w: Math.max(...xs) + W + pad - x, h: Math.max(...ys) + H + pad - y };
  }

  // ---------- the page ----------

  async function show(ctx, row, edit) {
    C = ctx;
    ({ t, esc } = C.PN);
    const PN = C.PN;
    const root = PN.root;
    const isNew = !row;
    const tree = row || { id: '', title: '', status: 'draft', data: {} };
    const D = normalize(tree.data);
    const noteBy = new Map(C.notes.map((n) => [n.id, n]));
    const nameOf = (p) => shortName(p.name || noteBy.get(p.note)?.title || '?');
    const bornOf = (p) => C.fmtBorn(p.born || noteBy.get(p.note)?.born || '');
    // photos of the notes the reader may see
    const photos = await C.sign(D.people.map((p) => noteBy.get(p.note)?.photo).filter(Boolean));
    const photoOf = (p) => photos.get(noteBy.get(p.note)?.photo || '') || '';

    let sel = null; // { kind: 'p' | 'l', k }
    let linking = null; // { from, type }
    let dirty = false;
    let scale = 1;
    let vb = null;

    const title = isNew ? t('tree.newTitle') : tree.title;
    PN.header(title, `${PN.statusMark(tree)}${!edit && PN.isAdmin && !isNew ? ` <a class="poem__edit-btn" href="${esc(C.treeUrl(tree.id, { edit: '' }))}">${esc(t('pn.edit'))}</a>` : ''}`);
    PN.crumbs([{ label: t('pn.universe'), href: C.loreUrl() }, { label: title }]);
    root.innerHTML = `
      ${edit ? `
      <form class="panel tree-form">
        <div class="text-edit__row">
          <label class="field tree-form__title">
            <span class="field__label">${esc(t('pn.fieldTitle'))}</span>
            <input class="input" name="title" maxlength="200" required value="${esc(tree.title)}">
          </label>
        </div>
        <fieldset class="pn-edit__who">
          <legend class="field__label">${esc(t('pn.whoSees'))}</legend>
          ${C.STATUSES.map((s) => `<label class="pn-edit__opt"><input type="radio" name="status" value="${s}"${s === tree.status ? ' checked' : ''}><span>${esc(t(`pn.status.${s}`))}</span></label>`).join('')}
        </fieldset>
        <div class="tree-add">
          <label class="field">
            <span class="field__label">${esc(t('tree.add'))}</span>
            <select class="input" name="pick">
              ${C.notes.filter((n) => n.kind === 'character').sort((a, b) => a.title.localeCompare(b.title, 'ru')).map((n) => `<option value="${esc(n.id)}">${esc(n.title)}</option>`).join('')}
              <option value="">${esc(t('tree.free'))}</option>
            </select>
          </label>
          <label class="field tree-add__name" hidden>
            <span class="field__label">${esc(t('tree.name'))}</span>
            <input class="input" name="newName" maxlength="120">
          </label>
          <button class="btn" type="button" data-act="add">+</button>
        </div>
        <p class="poem-edit__error" hidden></p>
        <div class="poem-edit__actions">
          <button class="btn btn--primary" type="submit">${esc(t('pn.save'))}</button>
          <a class="btn btn--ghost" href="${esc(isNew ? C.loreUrl() : C.treeUrl(tree.id))}">${esc(t('pn.cancel'))}</a>
          <span class="poem-edit__spacer"></span>
          ${isNew ? '' : `<button class="btn btn--ghost" type="button" data-act="delete">${esc(t('pn.delete'))}</button>`}
        </div>
      </form>` : ''}
      <p class="text-note tree-hint">${esc(t(edit ? 'tree.hintEdit' : 'tree.hintView'))}</p>
      <div class="tree-wrap">
        <div class="tree-zoom" role="group">
          <button class="btn btn--ghost" type="button" data-zoom="out" aria-label="−">−</button>
          <button class="btn btn--ghost" type="button" data-zoom="fit">${esc(t('tree.fit'))}</button>
          <button class="btn btn--ghost" type="button" data-zoom="in" aria-label="+">+</button>
        </div>
        <div class="tree-canvas${edit ? ' is-edit' : ''}"></div>
        <aside class="tree-panel" hidden></aside>
      </div>
      <p class="texts-back"><a href="${esc(C.loreUrl())}">${esc(t('lore.toList'))}</a></p>`;

    const canvas = root.querySelector('.tree-canvas');
    const panel = root.querySelector('.tree-panel');
    const form = root.querySelector('.tree-form');

    // ----- drawing -----
    const nodeSvg = (p) => {
      const ph = photoOf(p);
      const isSel = sel?.kind === 'p' && sel.k === p.k;
      return `
      <g class="tree-node${isSel ? ' is-sel' : ''}${linking && linking.from !== p.k ? ' is-target' : ''}" data-k="${esc(p.k)}" transform="translate(${p.x},${p.y})">
        <foreignObject width="${W}" height="${H}">
          <div class="tree-card${p.sex ? ` tree-card--${p.sex}` : ''}">
            <span class="tree-card__photo">${ph ? `<img src="${esc(ph)}" alt="" draggable="false">` : `<span>${esc(nameOf(p).slice(0, 1))}</span>`}</span>
            <span class="tree-card__name">${esc(nameOf(p))}</span>
            ${bornOf(p) ? `<span class="tree-card__born">${esc(bornOf(p))}</span>` : ''}
          </div>
        </foreignObject>
      </g>`;
    };
    const draw = () => {
      const nb = bounds(D, edit ? 400 : 40);
      if (edit && vb) {
        // the drawing area only grows while editing, so cards do not jump
        const x = Math.min(vb.x, nb.x);
        const y = Math.min(vb.y, nb.y);
        const nv = { x, y, w: Math.max(vb.x + vb.w, nb.x + nb.w) - x, h: Math.max(vb.y + vb.h, nb.y + nb.h) - y };
        const dx = (vb.x - nv.x) * scale;
        const dy = (vb.y - nv.y) * scale;
        vb = nv;
        render();
        canvas.scrollLeft += dx;
        canvas.scrollTop += dy;
        return;
      }
      vb = nb;
      render();
    };
    const render = () => {
      canvas.innerHTML = `
        <svg class="tree-svg" xmlns="${svgNS}" viewBox="${vb.x} ${vb.y} ${vb.w} ${vb.h}" width="${vb.w * scale}" height="${vb.h * scale}">
          <g class="tree-links">${linksSvg(D, sel?.kind === 'l' ? sel.k : null)}</g>
          <g class="tree-nodes">${D.people.map(nodeSvg).join('')}</g>
        </svg>
        ${D.people.length ? '' : `<p class="text-note tree-empty">${esc(t('tree.empty'))}</p>`}`;
    };
    const redrawLinks = () => {
      const g = canvas.querySelector('.tree-links');
      if (g) g.innerHTML = linksSvg(D, sel?.kind === 'l' ? sel.k : null);
    };
    // the whole tree in view (the empty margins of the editor left out)
    const fit = () => {
      const b = bounds(D, 30);
      scale = Math.max(0.3, Math.min(1, (canvas.clientWidth - 2) / b.w, edit ? (canvas.clientHeight - 2) / b.h : 1));
      render();
      canvas.scrollLeft = (b.x - vb.x) * scale;
      canvas.scrollTop = (b.y - vb.y) * scale;
    };
    const zoom = (f) => {
      const cxs = (canvas.scrollLeft + canvas.clientWidth / 2) / scale;
      const cys = (canvas.scrollTop + canvas.clientHeight / 2) / scale;
      scale = Math.max(0.3, Math.min(2, scale * f));
      render();
      canvas.scrollLeft = cxs * scale - canvas.clientWidth / 2;
      canvas.scrollTop = cys * scale - canvas.clientHeight / 2;
    };
    root.querySelector('.tree-zoom').addEventListener('click', (e) => {
      const b = e.target.closest('[data-zoom]');
      if (!b) return;
      if (b.dataset.zoom === 'fit') fit();
      else zoom(b.dataset.zoom === 'in' ? 1.25 : 0.8);
    });

    // ----- the side panel -----
    const byK = (k) => D.people.find((p) => p.k === k);
    const touch = () => { dirty = true; };
    const drawPanel = () => {
      if (!sel) { panel.hidden = true; panel.innerHTML = ''; return; }
      panel.hidden = false;
      if (sel.kind === 'p') {
        const p = byK(sel.k);
        const n = noteBy.get(p.note);
        const rel = relations(D, p.k);
        const relHtml = rel.length
          ? `<ul class="tree-rel">${rel.map((r) => `<li><a href="#" data-goto="${esc(r.other)}">${esc(nameOf(byK(r.other)))}</a> — ${esc(r.rel)}</li>`).join('')}</ul>`
          : `<p class="text-note">${esc(t('tree.noRelations'))}</p>`;
        panel.innerHTML = `
          <h2 class="tree-panel__name">${esc(nameOf(p))}</h2>
          ${bornOf(p) ? `<p class="text-meta">${esc(t('lore.born'))}: ${esc(bornOf(p))}</p>` : ''}
          ${n ? `<p><a href="${esc(C.loreUrl(n.id))}">${esc(t('tree.openNote'))}</a></p>` : ''}
          <h3 class="tree-panel__sub">${esc(t('tree.relations'))}</h3>
          ${relHtml}
          ${edit ? `
          <div class="tree-panel__edit">
            <label class="field"><span class="field__label">${esc(t('tree.name'))}</span>
              <input class="input" data-f="name" maxlength="120" value="${esc(p.name)}" placeholder="${esc(p.note ? t('tree.nameHint') : '')}"></label>
            <label class="field"><span class="field__label">${esc(t('tree.sex'))}</span>
              <select class="input" data-f="sex">
                <option value="">—</option>
                <option value="m"${p.sex === 'm' ? ' selected' : ''}>${esc(t('tree.male'))}</option>
                <option value="f"${p.sex === 'f' ? ' selected' : ''}>${esc(t('tree.female'))}</option>
              </select></label>
            <label class="field"><span class="field__label">${esc(t('lore.born'))}</span>
              <input class="input" data-f="born" maxlength="60" value="${esc(p.born)}" placeholder="${esc(p.note ? t('tree.bornHint') : '')}"></label>
            <div class="tree-panel__link">
              <label class="field"><span class="field__label">${esc(t('tree.linkAs'))}</span>
                <select class="input" data-f="linkType">
                  <option value="parent">${esc(t('tree.linkParentOf'))}</option>
                  <option value="child">${esc(t('tree.linkChildOf'))}</option>
                  <option value="spouse">${esc(t('tree.linkSpouse'))}</option>
                  <option value="sibling">${esc(t('tree.linkSibling'))}</option>
                  <option value="other">${esc(t('tree.linkOther'))}</option>
                </select></label>
              <button class="btn" type="button" data-act="link">${esc(t('tree.linkGo'))}</button>
            </div>
            ${linking ? `<p class="tree-panel__hint">${esc(t('tree.linkPickHint'))}</p>` : ''}
            <button class="btn btn--ghost" type="button" data-act="removePerson">${esc(t('tree.removePerson'))}</button>
          </div>` : ''}`;
      } else {
        const l = D.links.find((x) => x.k === sel.k);
        panel.innerHTML = `
          <h2 class="tree-panel__name">${esc(nameOf(byK(l.a)))} — ${esc(nameOf(byK(l.b)))}</h2>
          <label class="field"><span class="field__label">${esc(t('tree.type'))}</span>
            <select class="input" data-f="type">${TYPES.map((ty) => `<option value="${ty}"${ty === l.type ? ' selected' : ''}>${esc(t(`tree.type.${ty}`))}</option>`).join('')}</select></label>
          <label class="field"><span class="field__label">${esc(t('tree.label'))}</span>
            <input class="input" data-f="label" maxlength="60" value="${esc(l.label)}" placeholder="${esc(t('tree.labelHint'))}"></label>
          <div class="poem-edit__actions">
            ${l.type === 'parent' ? `<button class="btn btn--ghost" type="button" data-act="swap">${esc(t('tree.swap'))}</button>` : ''}
            <button class="btn btn--ghost" type="button" data-act="removeLink">${esc(t('tree.removeLink'))}</button>
          </div>`;
      }
    };
    const select = (s) => { sel = s; linking = null; render(); drawPanel(); };

    panel.addEventListener('input', (e) => {
      const f = e.target.dataset.f;
      if (!f || f === 'linkType') return;
      if (sel?.kind === 'p') {
        const p = byK(sel.k);
        p[f] = e.target.value.trim();
        touch();
        render();
        if (f !== 'name' && f !== 'born') drawPanel();
      } else if (sel?.kind === 'l') {
        const l = D.links.find((x) => x.k === sel.k);
        l[f] = e.target.value.trim();
        touch();
        redrawLinks();
        if (f === 'type') drawPanel();
      }
    });
    panel.addEventListener('change', (e) => { if (e.target.dataset.f === 'name' || e.target.dataset.f === 'born') drawPanel(); });
    panel.addEventListener('click', (e) => {
      const go = e.target.closest('[data-goto]');
      if (go) { e.preventDefault(); select({ kind: 'p', k: go.dataset.goto }); scrollToNode(go.dataset.goto); return; }
      const b = e.target.closest('[data-act]');
      if (!b) return;
      const act = b.dataset.act;
      if (act === 'link') {
        linking = { from: sel.k, type: panel.querySelector('[data-f="linkType"]').value };
        render();
        drawPanel();
      } else if (act === 'removePerson') {
        D.people = D.people.filter((p) => p.k !== sel.k);
        D.links = D.links.filter((l) => l.a !== sel.k && l.b !== sel.k);
        touch();
        select(null);
      } else if (act === 'swap') {
        const l = D.links.find((x) => x.k === sel.k);
        [l.a, l.b] = [l.b, l.a];
        touch();
        render();
        drawPanel();
      } else if (act === 'removeLink') {
        D.links = D.links.filter((l) => l.k !== sel.k);
        touch();
        select(null);
      }
    });
    const scrollToNode = (k) => {
      const p = byK(k);
      if (!p) return;
      canvas.scrollTo({ left: (p.x - vb.x + W / 2) * scale - canvas.clientWidth / 2, top: (p.y - vb.y + H / 2) * scale - canvas.clientHeight / 2, behavior: 'smooth' });
    };

    // ----- clicks and dragging on the canvas -----
    const toSvg = (ev) => {
      const svg = canvas.querySelector('svg');
      const pt = svg.createSVGPoint();
      pt.x = ev.clientX;
      pt.y = ev.clientY;
      return pt.matrixTransform(svg.getScreenCTM().inverse());
    };
    const finishLink = (to) => {
      const { from, type } = linking;
      linking = null;
      if (to === from) { render(); drawPanel(); return; }
      const [a, b] = type === 'child' ? [to, from] : [from, to];
      const ty = type === 'child' ? 'parent' : type;
      const same = D.links.find((l) => l.type === ty && ((l.a === a && l.b === b) || (ty !== 'parent' && l.a === b && l.b === a)));
      if (!same) { D.links.push({ k: newKey('l'), a, b, type: ty, label: '' }); touch(); }
      render();
      drawPanel();
    };
    let drag = null;
    canvas.addEventListener('pointerdown', (e) => {
      const g = e.target.closest('.tree-node');
      if (!edit || !g || e.button > 0) return;
      const p = byK(g.dataset.k);
      const pt = toSvg(e);
      drag = { p, g, dx: pt.x - p.x, dy: pt.y - p.y, sx: e.clientX, sy: e.clientY, moved: false, id: e.pointerId };
      try { g.setPointerCapture(e.pointerId); } catch (err) { /* no such pointer: drag without capture */ }
      e.preventDefault();
    });
    canvas.addEventListener('pointermove', (e) => {
      if (!drag || e.pointerId !== drag.id) return;
      if (!drag.moved && Math.hypot(e.clientX - drag.sx, e.clientY - drag.sy) < 4) return;
      drag.moved = true;
      const pt = toSvg(e);
      drag.p.x = pt.x - drag.dx;
      drag.p.y = pt.y - drag.dy;
      drag.g.setAttribute('transform', `translate(${drag.p.x},${drag.p.y})`);
      redrawLinks();
    });
    const endDrag = (e) => {
      if (!drag || e.pointerId !== drag.id) return;
      const d = drag;
      drag = null;
      if (d.moved) {
        d.p.x = snap(d.p.x);
        d.p.y = snap(d.p.y);
        touch();
        draw();
        drawPanel();
      } else if (linking) finishLink(d.p.k);
      else select({ kind: 'p', k: d.p.k });
    };
    canvas.addEventListener('pointerup', endDrag);
    canvas.addEventListener('pointercancel', endDrag);
    canvas.addEventListener('click', (e) => {
      if (edit && e.target.closest('.tree-node')) return; // handled by pointerup
      const g = e.target.closest('.tree-node');
      if (g) return select({ kind: 'p', k: g.dataset.k });
      const l = e.target.closest('.tree-link');
      if (l && edit) return select({ kind: 'l', k: l.dataset.link });
      if (l) {
        const link = D.links.find((x) => x.k === l.dataset.link);
        return select({ kind: 'p', k: link.b });
      }
      if (!linking) select(null);
    });
    document.addEventListener('keydown', (e) => {
      if (e.key === 'Escape' && linking) { linking = null; render(); drawPanel(); }
    });

    // ----- the form (admin) -----
    if (form) {
      const f = form.elements;
      const nameBox = form.querySelector('.tree-add__name');
      const syncPick = () => { nameBox.hidden = !!f.pick.value; };
      f.pick.addEventListener('change', syncPick);
      syncPick();
      form.addEventListener('input', (e) => { if (e.target.name === 'title' || e.target.name === 'status') touch(); });
      form.querySelector('[data-act="add"]').addEventListener('click', async () => {
        const note = f.pick.value;
        if (note && noteBy.get(note)?.photo) await C.sign([noteBy.get(note).photo]);
        const name = note ? '' : f.newName.value.trim();
        if (!note && !name) { f.newName.focus(); return; }
        // a new card goes to the middle of what is in view
        let x = snap(vb.x + (canvas.scrollLeft + canvas.clientWidth / 2) / scale - W / 2);
        const y = snap(vb.y + (canvas.scrollTop + canvas.clientHeight / 2) / scale - H / 2);
        // not on top of another card
        while (D.people.some((q) => Math.abs(q.x - x) < W && Math.abs(q.y - y) < H)) x += W + 20;
        const p = { k: newKey('p'), note, name, sex: '', born: '', x, y };
        D.people.push(p);
        f.newName.value = '';
        touch();
        sel = { kind: 'p', k: p.k };
        draw();
        drawPanel();
      });
      const fail = (msg) => { const box = form.querySelector('.poem-edit__error'); box.textContent = msg; box.hidden = false; };
      form.addEventListener('submit', async (e) => {
        e.preventDefault();
        const titleV = f.title.value.trim();
        if (!titleV) return fail(t('poems.needTitle'));
        // keep a copy of every name, for readers who may not open the note
        const data = { people: D.people.map((p) => ({ ...p, name: p.name || shortName(noteBy.get(p.note)?.title || '') })), links: D.links };
        const status = form.querySelector('input[name=status]:checked')?.value || 'draft';
        let id = tree.id;
        let res;
        if (isNew) {
          const taken = new Set(C.trees.map((x) => x.id));
          const b = C.slugId(titleV);
          id = b;
          for (let k = 2; taken.has(id); k++) id = `${b}-${k}`;
          res = await C.db.from('pn_trees').insert({ id, title: titleV, status, data, num: C.trees.length + 1 });
        } else {
          res = await C.db.from('pn_trees').update({ title: titleV, status, data }).eq('id', id);
        }
        if (res.error) return fail(PN.failed(res.error));
        dirty = false;
        location.href = C.treeUrl(id);
        return null;
      });
      form.querySelector('[data-act="delete"]')?.addEventListener('click', async () => {
        if (!confirm(t('tree.deleteAsk', { title: tree.title }))) return;
        const { error } = await C.db.from('pn_trees').delete().eq('id', tree.id);
        if (error) return fail(PN.failed(error));
        dirty = false;
        location.href = C.loreUrl();
      });
      window.addEventListener('beforeunload', (e) => { if (dirty) { e.preventDefault(); e.returnValue = ''; } });
    }

    draw();
    if (!edit) fit();
    else if (D.people.length) {
      // start with the cards in view
      const b = bounds(D, 0);
      canvas.scrollLeft = (b.x - vb.x) * scale - 20;
      canvas.scrollTop = (b.y - vb.y) * scale - 20;
    }
  }

  window.PNTree = { show, relations, normalize };
})();
