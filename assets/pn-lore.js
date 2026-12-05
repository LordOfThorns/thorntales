/* pn-lore.js — "Notes on the universe" of Polar Night (polar-night.html?lore).

   ?lore                    the notes, grouped by folder
   ?lore=<id>               one note
   Admin:   ?lore=new · ?lore=<id>&edit · ?lore&import (load the Obsidian vault folder)
   Reviewers (and the admin): ?lore=<id>&history
   Family trees (pn-tree.js): ?lore&tree=<id> · admin: ?lore&tree=<id>&edit · ?lore&tree=new&edit
   Characters (kind 'character') are shown as cards: portrait (uploaded on the note's page),
   name, date of birth.

   Data: table pn_lore (+ pn_lore_revisions, bucket pn-lore for pictures), see schema.sql.
   status as for chapters: draft / reviewers / members / public. Uses window.PN from
   polar-night.js (header, editor form, history, ...), so it is loaded before it.

   Import: the admin picks the vault folder; the Markdown notes are turned into HTML here,
   in the browser, and saved to Supabase (nothing of the vault goes into the site's repo).
   Left out: the folder "Источники" (the dialogues and other sources) and the note
   "Предложения ИИ". A note already on the site keeps its visibility and order; its title,
   folder and text are replaced (the old text stays in the history).
*/
(function () {
  'use strict';

  const BUCKET = 'pn-lore';
  const SKIP_DIRS = ['Источники/', '.obsidian/', '.git/', '.trash/'];
  const SKIP_NOTES = ['Предложения ИИ'];
  const LIST_COLS = 'id,folder,num,title,status,kind,born,photo,updated_at,tr_en:tr->en->>title,tr_de:tr->de->>title';
  const KINDS = ['note', 'character', 'character-group'];
  const STATUSES = ['draft', 'reviewers', 'members', 'public'];

  const db = window.Auth ? Auth.client : null;
  const rich = (html) => RichEdit.sanitize(html, { rich: true }).trim();
  let PN = null;
  let t = (k) => k;
  let esc = (s) => String(s);
  let notes = [];
  let trees = [];

  // ---------- small helpers ----------

  const base = () => location.pathname;
  const loreUrl = (id, extra) => {
    let s = `${base()}?lore${id ? `=${encodeURIComponent(id)}` : ''}`;
    for (const [k, v] of Object.entries(extra || {})) s += `&${k}${v ? `=${encodeURIComponent(v)}` : ''}`;
    return s;
  };
  const treeUrl = (id, extra) => loreUrl('', { tree: id, ...(extra || {}) });
  // "3415-12-10" -> "10.12.3415", "3382-02" -> "02.3382"; anything else is shown as written
  const fmtBorn = (b) => {
    const s = String(b || '').trim();
    const m = s.match(/^(\d{1,5})-(\d{1,2})(?:-(\d{1,2}))?$/);
    if (!m) return s;
    return `${m[3] ? `${m[3].padStart(2, '0')}.` : ''}${m[2].padStart(2, '0')}.${m[1]}`;
  };
  // "01 Мир" -> "Мир", "01 Мир/Карты" -> "Мир · Карты"
  const folderLabel = (f) => (f ? f.split('/').map((p) => p.replace(/^\d+\s+/, '')).join(' · ') : t('lore.root'));

  const TR = {
    а: 'a', б: 'b', в: 'v', г: 'g', д: 'd', е: 'e', ё: 'e', ж: 'zh', з: 'z', и: 'i', й: 'y', к: 'k', л: 'l', м: 'm',
    н: 'n', о: 'o', п: 'p', р: 'r', с: 's', т: 't', у: 'u', ф: 'f', х: 'h', ц: 'ts', ч: 'ch', ш: 'sh', щ: 'sch',
    ъ: '', ы: 'y', ь: '', э: 'e', ю: 'yu', я: 'ya',
  };
  // an id for a note or a picture: latin letters, digits, dashes
  const slugId = (s) => String(s).toLowerCase().split('').map((c) => (c in TR ? TR[c] : c)).join('')
    .replace(/[^a-z0-9]+/g, '-').replace(/^-+|-+$/g, '').slice(0, 70) || 'note';
  // an anchor for a heading (kept in the reader's language)
  const anchor = (s) => String(s).toLowerCase().trim().replace(/[^\p{L}\p{N}]+/gu, '-').replace(/^-+|-+$/g, '');

  const version = (x) => PN.version(x);
  const byFolder = (a, b) => a.folder.localeCompare(b.folder, 'ru') || a.num - b.num || a.title.localeCompare(b.title, 'ru');
  const visible = () => notes.filter((x) => PN.isAdmin || x.status !== 'draft').sort(byFolder);

  async function loadList() {
    if (!db) return [];
    const { data, error } = await PN.soft(db.from('pn_lore').select(LIST_COLS).order('folder').order('num'), 'lore');
    if (error) throw new Error(error.message);
    return (data || []).map((r) => ({ ...r, tr: { en: { title: r.tr_en || '' }, de: { title: r.tr_de || '' } } }));
  }
  // family trees; no table yet (SQL not run) = no trees
  async function loadTrees() {
    if (!db) return [];
    const { data, error } = await PN.soft(db.from('pn_trees').select('*').order('num'), 'trees');
    if (error) { console.warn('trees', error); return []; }
    return data || [];
  }
  async function loadNote(id) {
    const { data, error } = await PN.soft(db.from('pn_lore').select('*').eq('id', id).maybeSingle(), 'note');
    if (error) throw new Error(error.message);
    return data;
  }

  // ---------- pictures: a private bucket, shown through signed links ----------

  const signed = new Map(); // path -> url
  // signed links for the given paths (cached); returns the cache
  async function sign(paths) {
    const need = [...new Set(paths.filter(Boolean))].filter((p) => !signed.has(p));
    if (need.length && db?.storage && window.Auth?.user) {
      const { data, error } = await db.storage.from(BUCKET).createSignedUrls(need, 3600);
      if (error) console.warn('lore pictures', error);
      for (const r of data || []) if (r.signedUrl) signed.set(r.path, r.signedUrl);
    }
    return signed;
  }
  async function showImages(box) {
    const imgs = [...box.querySelectorAll('img[data-img]')].filter((im) => !im.getAttribute('src'));
    if (!imgs.length) return;
    await sign(imgs.map((im) => im.dataset.img));
    for (const im of imgs) {
      const u = signed.get(im.dataset.img);
      if (u) im.src = u;
      else im.replaceWith(Object.assign(document.createElement('span'), { className: 'lore-noimg', textContent: `${t(window.Auth?.user ? 'lore.imgMissing' : 'lore.imgSignIn')}: ${im.alt || im.dataset.img}` }));
    }
  }
  // the editor re-draws its field: give new pictures their links as they appear
  function watchImages(box) {
    showImages(box);
    new MutationObserver(() => showImages(box)).observe(box, { childList: true, subtree: true });
  }

  // portraits of characters: <img data-photo="photo/..."> get their signed links
  async function showPhotos(box) {
    const imgs = [...box.querySelectorAll('img[data-photo]')];
    if (!imgs.length) return;
    await sign(imgs.map((im) => im.dataset.photo));
    for (const im of imgs) { const u = signed.get(im.dataset.photo); if (u) im.src = u; }
  }
  // a portrait is made smaller in the browser before it is uploaded
  async function shrink(file, max = 1000) {
    const bmp = await createImageBitmap(file).catch(() => null);
    if (!bmp) return file;
    const k = Math.min(1, max / Math.max(bmp.width, bmp.height));
    const c = document.createElement('canvas');
    c.width = Math.round(bmp.width * k);
    c.height = Math.round(bmp.height * k);
    c.getContext('2d').drawImage(bmp, 0, 0, c.width, c.height);
    const webp = await new Promise((ok) => c.toBlob(ok, 'image/webp', 0.9));
    if (webp && webp.type === 'image/webp') return webp;
    return (await new Promise((ok) => c.toBlob(ok, 'image/jpeg', 0.9))) || file;
  }
  const initial = (s) => esc(String(s || '?').trim().slice(0, 1).toUpperCase());

  const treeCtx = () => ({ PN, db, notes, trees, loreUrl, treeUrl, sign, fmtBorn, slugId, STATUSES });

  // ---------- routing ----------

  async function route(P) {
    PN = window.PN;
    ({ t, esc } = PN);
    const root = PN.root;
    const params = new URLSearchParams(location.search);
    root.innerHTML = `<p class="text-note">${esc(t('account.loading'))}</p>`;
    try {
      [notes, trees] = await Promise.all([loadList(), loadTrees()]);
    } catch (err) {
      root.innerHTML = `<p class="text-note">${esc(t('lore.loadFailed'))}: ${esc(err.message || err)}</p>`;
      return;
    }
    const id = P.lore;
    if (!id && params.has('tree') && window.PNTree) {
      const tid = params.get('tree');
      if (tid === 'new') return PN.isAdmin ? PNTree.show(treeCtx(), null, true) : list();
      const row = trees.find((x) => x.id === tid);
      if (!row) return list(PN.notFound());
      return PNTree.show(treeCtx(), row, params.has('edit') && PN.isAdmin);
    }
    if (!id) return params.has('import') && PN.isAdmin ? importer() : list();
    if (id === 'new') return PN.isAdmin ? editor(null) : list();
    let x;
    try { x = await loadNote(id); } catch (err) { x = null; }
    if (!x) return list(PN.notFound());
    if (P.edit && PN.isAdmin) return editor(x);
    if (P.history && PN.isReviewer) return history(x);
    return reader(x);
  }

  // ---------- the list ----------

  function list(note) {
    const root = PN.root;
    PN.header(t('pn.universe'), esc(t('lore.sub')));
    PN.crumbs([{ label: t('pn.universe') }]);
    const shown = visible();
    const groups = new Map();
    for (const x of shown) {
      if (!groups.has(x.folder)) groups.set(x.folder, []);
      groups.get(x.folder).push(x);
    }
    const signedIn = !!(window.Auth && Auth.user);
    const back = encodeURIComponent(location.pathname + location.search);
    const plainList = (items) => `<ul class="lore-list">${items.map((x) => `
      <li class="lore-list__item" data-title="${esc(version(x).title.toLowerCase())}"><a href="${esc(loreUrl(x.id))}">${esc(version(x).title)}</a>${PN.statusMark(x)}</li>`).join('')}
    </ul>`;
    // characters: cards with a portrait, the name and the date of birth
    const card = (x) => {
      const full = version(x).title;
      const m = full.match(/^(.*?)\s*\((.+)\)\s*$/);
      return `
      <li class="lore-card" data-title="${esc(full.toLowerCase())}">
        <a class="lore-card__link" href="${esc(loreUrl(x.id))}">
          <span class="lore-card__photo"><span class="lore-card__initial">${initial(full)}</span>${x.photo ? `<img data-photo="${esc(x.photo)}" alt="">` : ''}</span>
          <span class="lore-card__name">${esc(m ? m[1] : full)}</span>
          ${m ? `<span class="lore-card__also">${esc(m[2])}</span>` : ''}
          ${x.born ? `<span class="lore-card__born">${esc(fmtBorn(x.born))}</span>` : ''}
        </a>${PN.statusMark(x)}
      </li>`;
    };
    const shownTrees = trees.filter((x) => PN.isAdmin || x.status !== 'draft');
    const treesHtml = shownTrees.length || PN.isAdmin ? `
      <section class="lore-group lore-trees" data-folder="">
        <h2 class="pn-part__title">${esc(t('tree.section'))}</h2>
        ${shownTrees.length ? `<ul class="lore-list">${shownTrees.map((x) => `
          <li class="lore-list__item" data-title="${esc(x.title.toLowerCase())}"><a href="${esc(treeUrl(x.id))}">${esc(x.title)}</a>${PN.statusMark(x)}</li>`).join('')}
        </ul>` : `<p class="text-note">${esc(t('tree.none'))}</p>`}
        ${PN.isAdmin ? `<p><a class="btn" href="${esc(treeUrl('new', { edit: '' }))}">${esc(t('tree.new'))}</a></p>` : ''}
      </section>` : '';
    let body;
    if (shown.length) {
      let treesPlaced = false;
      body = [...groups].map(([f, items]) => {
        const people = items.filter((x) => x.kind === 'character');
        const rest = items.filter((x) => x.kind !== 'character');
        let html = `
        <section class="lore-group" data-folder="${esc(f)}">
          <h2 class="pn-part__title">${esc(folderLabel(f))}</h2>
          ${people.length ? `<ul class="lore-cards">${people.map(card).join('')}</ul>` : ''}
          ${people.length && rest.length ? `<h3 class="lore-group__sub">${esc(t('lore.others'))}</h3>` : ''}
          ${rest.length ? plainList(rest) : ''}
        </section>`;
        // the family trees go right after the characters
        if (people.length && !treesPlaced) { html += treesHtml; treesPlaced = true; }
        return html;
      }).join('') + (treesPlaced ? '' : treesHtml);
    } else if (!signedIn) {
      body = `<p class="text-note">${esc(t('lore.guest'))} <a href="/login.html?next=${back}">${esc(t('pn.signIn'))}</a></p>`;
    } else {
      body = `<p class="text-note">${esc(t('lore.empty'))}</p>`;
    }
    root.innerHTML = `
      ${note ? `<p class="text-note">${note}</p>` : ''}
      ${PN.isAdmin ? `<div class="text-admin">
        <a class="btn" href="${esc(loreUrl('new'))}">${esc(t('lore.new'))}</a>
        <a class="btn" href="${esc(loreUrl('', { import: '' }))}">${esc(t('lore.import'))}</a>
      </div>` : ''}
      ${shown.length > 8 ? `<label class="lore-filter"><input class="input" type="search" placeholder="${esc(t('lore.filter'))}"></label>` : ''}
      <div class="lore-groups">${body}</div>
      <p class="texts-back"><a href="${esc(base())}">${esc(t('pn.toCycle'))}</a></p>`;
    showPhotos(root);
    const filter = root.querySelector('.lore-filter input');
    filter?.addEventListener('input', () => {
      const q = filter.value.trim().toLowerCase();
      root.querySelectorAll('.lore-group').forEach((g) => {
        let any = false;
        g.querySelectorAll('[data-title]').forEach((li) => {
          const ok = !q || li.dataset.title.includes(q);
          li.hidden = !ok;
          any = any || ok;
        });
        g.hidden = !any;
      });
    });
  }

  // ---------- one note ----------

  function reader(x) {
    const root = PN.root;
    const known = new Set(notes.map((n) => n.id));
    let shown = PN.langsOf(x).includes(PN.siteLang) ? PN.siteLang : PN.ORIG;
    const siblings = visible().filter((n) => n.folder === x.folder);
    const i = siblings.findIndex((n) => n.id === x.id);
    const prev = siblings[i - 1];
    const next = siblings[i + 1];
    const draw = () => {
      const v = PN.version(x, shown);
      const langs = PN.langsOf(x);
      let langControl = '';
      if (langs.length > 1) {
        langControl = `<span class="text-langs" role="group">${langs.map((l) => `
          <button class="text-langs__btn" type="button" data-act="lang" data-lang="${l}" aria-pressed="${l === shown}">${esc(l.toUpperCase())}</button>`).join('')}</span>`;
      }
      const admin = `${PN.isAdmin ? ` <a class="poem__edit-btn" href="${esc(loreUrl(x.id, { edit: '' }))}">${esc(t('pn.edit'))}</a>` : ''}${PN.isReviewer ? ` <a class="poem__edit-btn" href="${esc(loreUrl(x.id, { history: '' }))}">${esc(t('pn.history'))}</a>` : ''}`;
      const born = x.born ? ` <span class="text-meta lore-born">${esc(t('lore.born'))}: ${esc(fmtBorn(x.born))}</span>` : '';
      PN.header(v.title, `<span class="text-meta">${esc(folderLabel(x.folder))}</span>${born}${PN.statusMark(x)} ${langControl}${admin}`);
      PN.crumbs([{ label: t('pn.universe'), href: loreUrl() }, { label: v.title }]);
      const isChar = x.kind === 'character';
      const inTrees = trees.filter((tr) => (tr.data?.people || []).some((p) => p.note === x.id));
      const portrait = isChar && (x.photo || PN.isAdmin) ? `
        <figure class="lore-portrait">
          <span class="lore-portrait__frame"><span class="lore-card__initial">${initial(v.title)}</span>${x.photo ? `<img data-photo="${esc(x.photo)}" alt="${esc(v.title)}">` : ''}</span>
          ${PN.isAdmin ? `<figcaption class="lore-portrait__admin">
            <label class="poem__edit-btn">${esc(t(x.photo ? 'lore.photoChange' : 'lore.photoUp'))}<input type="file" accept="image/*" hidden data-act="photo"></label>
            ${x.photo ? `<button class="poem__edit-btn" type="button" data-act="photoDel">${esc(t('lore.photoDel'))}</button>` : ''}
            <span class="lore-portrait__busy text-note" hidden>${esc(t('lore.photoBusy'))}</span>
          </figcaption>` : ''}
        </figure>` : '';
      root.innerHTML = `
        ${inTrees.length ? `<p class="lore-in-trees text-meta">${esc(t('tree.section'))}: ${inTrees.map((tr) => `<a href="${esc(treeUrl(tr.id))}">${esc(tr.title)}</a>`).join(', ')}</p>` : ''}
        <article class="text-body pn-text lore-text" lang="${v.lang}">${portrait}${rich(v.body)}</article>
        ${galleryHtml(x)}
        <nav class="catalog-pager">
          ${prev ? `<a class="catalog-pager__link catalog-pager__link--prev" href="${esc(loreUrl(prev.id))}">
            <span class="catalog-pager__hint">${esc(t('pn.prev'))}</span>
            <span class="catalog-pager__label">${esc(version(prev).title)}</span></a>` : '<span></span>'}
          <a class="catalog-pager__link catalog-pager__link--all" href="${esc(loreUrl())}">${esc(t('lore.toList'))}</a>
          ${next ? `<a class="catalog-pager__link catalog-pager__link--next" href="${esc(loreUrl(next.id))}">
            <span class="catalog-pager__hint">${esc(t('pn.next'))}</span>
            <span class="catalog-pager__label">${esc(version(next).title)}</span></a>` : '<span></span>'}
        </nav>`;
      const art = root.querySelector('.lore-text');
      // anchors for headings; links to notes the reader cannot open become plain text
      art.querySelectorAll('h2, h3, h4').forEach((h) => { h.id = anchor(h.textContent); });
      art.querySelectorAll('a[href^="?lore="]').forEach((a) => {
        const target = decodeURIComponent(a.getAttribute('href').slice(6).split(/[#&]/)[0]);
        if (!known.has(target)) a.replaceWith(Object.assign(document.createElement('span'), { className: 'lore-missing', textContent: a.textContent, title: t('lore.missingLink') }));
      });
      // pictures open in full size on click
      art.addEventListener('click', (e) => {
        const im = e.target.closest('img[src]');
        if (im) window.open(im.src, '_blank', 'noopener');
      });
      showImages(art);
      showPhotos(art);
      art.querySelector('[data-act="photo"]')?.addEventListener('change', async (e) => {
        const file = e.target.files[0];
        if (!file) return;
        const busy = art.querySelector('.lore-portrait__busy');
        busy.hidden = false;
        const blob = await shrink(file);
        const ext = blob.type === 'image/webp' ? 'webp' : blob.type === 'image/png' ? 'png' : 'jpg';
        const path = `photo/${x.id}-${Date.now().toString(36)}.${ext}`;
        const up = await db.storage.from(BUCKET).upload(path, blob, { upsert: true, contentType: blob.type || 'image/jpeg' });
        const res = up.error ? up : await db.from('pn_lore').update({ photo: path }).eq('id', x.id);
        if (res.error) { busy.textContent = PN.failed(res.error); return; }
        if (x.photo) db.storage.from(BUCKET).remove?.([x.photo]);
        x.photo = path;
        draw();
      });
      art.querySelector('[data-act="photoDel"]')?.addEventListener('click', async () => {
        const { error } = await db.from('pn_lore').update({ photo: '' }).eq('id', x.id);
        if (error) { alert(PN.failed(error)); return; }
        db.storage.from(BUCKET).remove?.([x.photo]);
        x.photo = '';
        draw();
      });
      galleryWire(x, root.querySelector('.lore-gallery'), draw);
      if (location.hash) document.getElementById(decodeURIComponent(location.hash.slice(1)))?.scrollIntoView();
    };
    draw();
    document.querySelector('.top').onclick = (e) => {
      const b = e.target.closest('[data-act="lang"]');
      if (b) { shown = b.dataset.lang; draw(); }
    };
  }

  // ---------- illustrations under a note (pn_lore.gallery) ----------
  // The author's own pictures with captions. They are kept apart from the body,
  // so a re-import from Obsidian never touches them.

  const artList = (x) => (Array.isArray(x.gallery) ? x.gallery : []).filter((a) => a && a.path);

  function galleryHtml(x) {
    const list = artList(x);
    if (!list.length && !PN.isAdmin) return '';
    const tiles = list.map((a, i) => `
      <figure class="lore-art" data-i="${i}">
        <button class="lore-art__pic" type="button" data-act="artOpen" aria-label="${esc(a.caption || t('lore.art'))}"><img data-photo="${esc(a.path)}" alt="${esc(a.caption || '')}"></button>
        ${PN.isAdmin ? `
          <textarea class="input lore-art__cap" rows="2" data-act="artCap" placeholder="${esc(t('lore.artCaption'))}">${esc(a.caption || '')}</textarea>
          <span class="lore-art__tools">
            <button class="poem__edit-btn" type="button" data-act="artMove" data-d="-1" title="${esc(t('lore.artLeft'))}" ${i ? '' : 'disabled'}>←</button>
            <button class="poem__edit-btn" type="button" data-act="artMove" data-d="1" title="${esc(t('lore.artRight'))}" ${i < list.length - 1 ? '' : 'disabled'}>→</button>
            <button class="poem__edit-btn" type="button" data-act="artDel">${esc(t('lore.artDel'))}</button>
          </span>` : (a.caption ? `<figcaption>${esc(a.caption)}</figcaption>` : '')}
      </figure>`).join('');
    return `
      <section class="lore-gallery">
        ${list.length ? `<h2 class="lore-gallery__title">${esc(t('lore.art'))}</h2><div class="lore-gallery__grid">${tiles}</div>` : ''}
        ${PN.isAdmin ? `<p class="lore-gallery__add">
          <label class="poem__edit-btn">${esc(t('lore.artAdd'))}<input type="file" accept="image/*" multiple hidden data-act="artAdd"></label>
          <span class="lore-gallery__busy text-note" hidden>${esc(t('lore.photoBusy'))}</span></p>` : ''}
      </section>`;
  }

  function galleryWire(x, box, redraw) {
    if (!box) return;
    showPhotos(box);
    const save = async (list) => {
      const { error } = await db.from('pn_lore').update({ gallery: list }).eq('id', x.id);
      if (error) { alert(PN.failed(error)); return false; }
      x.gallery = list;
      return true;
    };
    box.addEventListener('click', async (e) => {
      const b = e.target.closest('[data-act]');
      if (!b) return;
      const i = +b.closest('.lore-art')?.dataset.i;
      const list = artList(x).slice();
      if (b.dataset.act === 'artOpen') lightbox(list, i);
      else if (b.dataset.act === 'artMove') {
        const j = i + +b.dataset.d;
        if (j < 0 || j >= list.length) return;
        [list[i], list[j]] = [list[j], list[i]];
        if (await save(list)) redraw();
      } else if (b.dataset.act === 'artDel') {
        if (!confirm(t('lore.artDelAsk'))) return;
        const [gone] = list.splice(i, 1);
        if (await save(list)) { db.storage.from(BUCKET).remove?.([gone.path]); redraw(); }
      }
    });
    // captions are saved when the field loses focus
    box.addEventListener('change', async (e) => {
      if (e.target.dataset.act === 'artCap') {
        const i = +e.target.closest('.lore-art').dataset.i;
        const list = artList(x).map((a) => ({ ...a }));
        list[i].caption = e.target.value.trim().slice(0, 1000);
        await save(list);
      } else if (e.target.dataset.act === 'artAdd') {
        const files = [...e.target.files];
        if (!files.length) return;
        const busy = box.querySelector('.lore-gallery__busy');
        busy.hidden = false;
        const list = artList(x).slice();
        for (const [k, file] of files.entries()) {
          const blob = await shrink(file, 2000);
          const ext = blob.type === 'image/webp' ? 'webp' : blob.type === 'image/png' ? 'png' : 'jpg';
          const path = `art/${x.id}-${Date.now().toString(36)}${k}.${ext}`;
          const up = await db.storage.from(BUCKET).upload(path, blob, { upsert: true, contentType: blob.type || 'image/jpeg' });
          if (up.error) { busy.textContent = PN.failed(up.error); return; }
          list.push({ path, caption: '' });
        }
        if (await save(list)) redraw();
      }
    });
  }

  // a picture over the page: arrows / Esc, click outside closes
  function lightbox(list, start) {
    let i = start;
    const box = document.createElement('div');
    box.className = 'lore-lightbox';
    box.setAttribute('role', 'dialog');
    box.setAttribute('aria-modal', 'true');
    const show = () => {
      const a = list[i];
      box.innerHTML = `
        <figure class="lore-lightbox__fig">
          <img src="${esc(signed.get(a.path) || '')}" alt="${esc(a.caption || '')}">
          ${a.caption ? `<figcaption>${esc(a.caption)}</figcaption>` : ''}
        </figure>
        ${list.length > 1 ? `<button class="lore-lightbox__nav lore-lightbox__nav--prev" type="button" data-go="-1" aria-label="${esc(t('lore.artPrev'))}">‹</button>
        <button class="lore-lightbox__nav lore-lightbox__nav--next" type="button" data-go="1" aria-label="${esc(t('lore.artNext'))}">›</button>` : ''}
        <button class="lore-lightbox__close" type="button" data-close aria-label="${esc(t('lore.artClose'))}">×</button>`;
    };
    const go = (d) => { i = (i + d + list.length) % list.length; show(); };
    const close = () => { box.remove(); document.removeEventListener('keydown', key); };
    const key = (e) => {
      if (e.key === 'Escape') close();
      else if (e.key === 'ArrowLeft' && list.length > 1) go(-1);
      else if (e.key === 'ArrowRight' && list.length > 1) go(1);
    };
    box.addEventListener('click', (e) => {
      const nav = e.target.closest('[data-go]');
      if (nav) go(+nav.dataset.go);
      else if (e.target.closest('[data-close]') || !e.target.closest('img, figcaption')) close();
    });
    document.addEventListener('keydown', key);
    show();
    document.body.appendChild(box);
    box.querySelector('[data-close]').focus();
  }

  // ---------- editor (admin) ----------

  function editor(x) {
    const folders = [...new Set(notes.map((n) => n.folder))].sort((a, b) => a.localeCompare(b, 'ru'));
    const folder = x ? x.folder : (new URLSearchParams(location.search).get('folder') || '');
    PN.editorForm({
      title: x ? x.title : t('lore.newTitle'),
      crumbsList: [{ label: t('pn.universe'), href: loreUrl() }, { label: x ? x.title : t('lore.newTitle') }],
      item: x,
      bodyKey: 'body',
      bodyLabel: t('pn.fieldBody'),
      numLabel: t('lore.order'),
      numDefault: PN.nextNum(notes.filter((n) => n.folder === folder)),
      cancelHref: x ? loreUrl(x.id) : loreUrl(),
      statuses: STATUSES,
      rich: true,
      extraTop: `
        <label class="field">
          <span class="field__label">${esc(t('lore.folder'))}</span>
          <input class="input" name="folder" maxlength="100" list="loreFolders" value="${esc(folder)}" placeholder="${esc(t('lore.folderHint'))}">
          <datalist id="loreFolders">${folders.map((f) => `<option value="${esc(f)}">`).join('')}</datalist>
        </label>
        <label class="field">
          <span class="field__label">${esc(t('lore.kind'))}</span>
          <select class="input" name="kind">${KINDS.map((k) => `<option value="${k}"${k === (x?.kind || 'note') ? ' selected' : ''}>${esc(t(`lore.kind.${k}`))}</option>`).join('')}</select>
        </label>
        <label class="field">
          <span class="field__label">${esc(t('lore.born'))}</span>
          <input class="input" name="born" maxlength="60" value="${esc(x?.born || '')}" placeholder="${esc(t('lore.bornHint'))}">
        </label>`,
      async onSave(d, f) {
        let id = x?.id;
        if (!id) {
          const taken = new Set(notes.map((n) => n.id));
          const b = slugId(d.title);
          id = b;
          for (let k = 2; taken.has(id); k++) id = `${b}-${k}`;
        }
        const row = { id, folder: f.folder.value.trim(), num: d.num, title: d.title, body: d.body, tr: d.tr, status: d.status,
          kind: KINDS.includes(f.kind.value) ? f.kind.value : 'note', born: f.born.value.trim() };
        const { error } = x
          ? await db.from('pn_lore').update(row).eq('id', id)
          : await db.from('pn_lore').insert(row);
        if (error) return PN.failed(error);
        location.href = loreUrl(id);
        return null;
      },
      onDelete: x ? async () => {
        if (!confirm(t('lore.deleteAsk', { title: x.title }))) return null;
        const { error } = await db.from('pn_lore').delete().eq('id', x.id);
        if (error) return PN.failed(error);
        location.href = loreUrl();
        return null;
      } : null,
    });
    watchImages(PN.root);
  }

  function history(x) {
    return PN.historyOf({
      title: x.title,
      meta: `<span class="text-meta">${esc(folderLabel(x.folder))}</span>`,
      back: loreUrl(x.id),
      crumbsList: [{ label: t('pn.universe'), href: loreUrl() }, { label: x.title, href: loreUrl(x.id) }, { label: t('pn.history') }],
      table: 'pn_lore_revisions', key: 'note_id', id: x.id,
      restore: (r) => db.from('pn_lore').update({ title: r.title, body: r.body, tr: r.tr }).eq('id', x.id),
      afterRestore: loreUrl(x.id, { history: '' }),
    });
  }

  // ---------- Markdown (Obsidian) -> HTML ----------
  // Enough for the vault: front matter, headings, paragraphs, lists (nested), tables,
  // quotes and callouts (> [!kind] ...), bold / italic / code, links, [[wikilinks]],
  // ![[pictures]]. ctx: { link(target) -> id | null | false(left out), image(name) -> path }

  function mdToHtml(src, ctx) {
    let text = src.replace(/\r\n?/g, '\n');
    let title = '';
    const fm = text.match(/^---\n([\s\S]*?)\n---\n?/);
    if (fm) text = text.slice(fm[0].length);
    const lines = text.split('\n');
    // the first "# Title" is the note's title, not part of the text
    const firstText = lines.findIndex((l) => l.trim());
    if (firstText >= 0 && /^#\s+/.test(lines[firstText])) {
      title = lines[firstText].replace(/^#\s+/, '').trim();
      lines.splice(firstText, 1);
    }
    return { title, html: blocks(lines, ctx) };
  }

  function inline(s, ctx) {
    // escape first, then put the markup back
    let out = esc(s);
    const codes = [];
    out = out.replace(/`([^`]+)`/g, (m, c) => { codes.push(`<code>${c}</code>`); return `\u0000${codes.length - 1}\u0000`; });
    // [[target#heading|alias]]; a link to a left-out note keeps only its text, a bare
    // "(source)" pointing to one disappears
    out = out.replace(/\(\[\[([^\]]+?)\]\]\)/g, (m, inner) => {
      const [target] = inner.replace(/\\\|/g, '|').split('|');
      return ctx.link(target.split('#')[0].trim()) === false ? '' : m;
    });
    out = out.replace(/\[\[([^\]]+?)\]\]/g, (m, inner) => {
      const [targetFull, aliasRaw] = inner.replace(/\\\|/g, '|').split('|');
      const [target, heading] = targetFull.split('#');
      const alias = (aliasRaw || (heading && !target ? heading : target || heading)).trim();
      const id = ctx.link(target.trim() || ctx.self);
      if (!id) return alias;
      return `<a href="?lore=${id}${heading ? `#${anchor(heading)}` : ''}">${alias}</a>`;
    });
    out = out.replace(/\[([^\]]+)\]\((https?:[^)\s]+)\)/g, '<a href="$2">$1</a>');
    out = out.replace(/(^|[^\w"=/])(https?:\/\/[^\s<]+[^\s<.,;:)])/g, '$1<a href="$2">$2</a>');
    out = out.replace(/\*\*([^*]+?)\*\*/g, '<b>$1</b>').replace(/__([^_]+?)__/g, '<b>$1</b>');
    out = out.replace(/(^|[^*])\*([^*\s][^*]*?)\*(?!\*)/g, '$1<i>$2</i>').replace(/(^|[\s(])_([^_\s][^_]*?)_(?=[\s.,;:)!?]|$)/g, '$1<i>$2</i>');
    out = out.replace(/~~([^~]+)~~/g, '<s>$1</s>');
    out = out.replace(/\u0000(\d+)\u0000/g, (m, n) => codes[Number(n)]);
    return out;
  }

  // a table row: cells split on "|" that is not escaped ("\|" inside a wikilink)
  const cells = (line) => line.trim().replace(/^\||\|$/g, '').split(/(?<!\\)\|/).map((c) => c.trim());

  function blocks(lines, ctx) {
    let out = '';
    let i = 0;
    const isList = (l) => /^\s*([-*+]|\d+[.)])\s+/.test(l);
    while (i < lines.length) {
      const line = lines[i];
      if (!line.trim()) { i++; continue; }
      const h = line.match(/^(#{1,6})\s+(.*)$/);
      if (h) {
        const lv = h[1].length <= 2 ? 2 : h[1].length === 3 ? 3 : 4;
        out += `<h${lv}>${inline(h[2].trim(), ctx)}</h${lv}>`;
        i++; continue;
      }
      if (/^\s*([-*_])(\s*\1){2,}\s*$/.test(line)) { out += '<hr>'; i++; continue; }
      const emb = line.trim().match(/^!\[\[([^\]|]+)(\|[^\]]*)?\]\]$/);
      if (emb) {
        const path = ctx.image(emb[1].trim());
        if (path) out += `<p><img data-img="${esc(path)}" alt="${esc(emb[1].replace(/\.\w+$/, ''))}"></p>`;
        i++; continue;
      }
      if (/^\s*\|/.test(line)) {
        const rows = [];
        while (i < lines.length && /^\s*\|/.test(lines[i])) rows.push(lines[i++]);
        const sep = rows.length > 1 && /^\s*\|?\s*:?-{2,}/.test(rows[1]);
        const head = sep ? cells(rows[0]) : null;
        const bodyRows = (sep ? rows.slice(2) : rows).map(cells);
        out += `<table>${head ? `<thead><tr>${head.map((c) => `<th>${inline(c, ctx)}</th>`).join('')}</tr></thead>` : ''}<tbody>${bodyRows.map((r) => `<tr>${r.map((c) => `<td>${inline(c, ctx)}</td>`).join('')}</tr>`).join('')}</tbody></table>`;
        continue;
      }
      if (/^\s*>/.test(line)) {
        const q = [];
        while (i < lines.length && /^\s*>/.test(lines[i])) q.push(lines[i++].replace(/^\s*>\s?/, ''));
        const co = q[0].match(/^\[!(\w+)\][+-]?\s*(.*)$/);
        if (co) {
          const head = co[2] ? `<p><b>${inline(co[2], ctx)}</b></p>` : '';
          out += `<aside class="lore-callout" data-kind="${esc(co[1].toLowerCase())}">${head}${blocks(q.slice(1), ctx)}</aside>`;
        } else {
          out += `<blockquote>${blocks(q, ctx)}</blockquote>`;
        }
        continue;
      }
      if (isList(line)) {
        const items = [];
        while (i < lines.length && (isList(lines[i]) || (/^\s{2,}\S/.test(lines[i]) && items.length))) items.push(lines[i++]);
        out += mdList(items, ctx);
        continue;
      }
      // a paragraph: lines until an empty line or another block
      const para = [];
      while (i < lines.length && lines[i].trim() && !/^(#{1,6}\s|\s*\||\s*>|\s*!\[\[)/.test(lines[i]) && !(para.length && isList(lines[i]))) para.push(lines[i++].trim());
      out += `<p>${inline(para.join(' '), ctx)}</p>`;
    }
    return out;
  }

  // nested lists by indentation
  function mdList(items, ctx) {
    const indent = (l) => l.match(/^\s*/)[0].replace(/\t/g, '  ').length;
    const base0 = indent(items[0]);
    const ordered = /^\s*\d+[.)]/.test(items[0]);
    let out = '';
    let i = 0;
    while (i < items.length) {
      const m = items[i].match(/^\s*(?:[-*+]|\d+[.)])\s+(.*)$/);
      let text = m ? m[1] : items[i].trim();
      i++;
      const sub = [];
      while (i < items.length && indent(items[i]) > base0) {
        if (/^\s*([-*+]|\d+[.)])\s+/.test(items[i])) sub.push(items[i]);
        else text += ` ${items[i].trim()}`;
        i++;
      }
      out += `<li>${inline(text, ctx)}${sub.length ? mdList(sub, ctx) : ''}</li>`;
    }
    return ordered ? `<ol>${out}</ol>` : `<ul>${out}</ul>`;
  }

  // ---------- import from the vault folder (admin) ----------

  function importer() {
    const root = PN.root;
    PN.header(t('lore.importTitle'), '');
    PN.crumbs([{ label: t('pn.universe'), href: loreUrl() }, { label: t('lore.importTitle') }]);
    root.innerHTML = `
      <section class="panel lore-import">
        <p>${esc(t('lore.importHelp'))}</p>
        <p class="text-note">${esc(t('lore.importSkip'))}</p>
        <label class="btn lore-import__pick">${esc(t('lore.importPick'))}
          <input type="file" webkitdirectory directory multiple hidden>
        </label>
        <div class="lore-import__plan"></div>
      </section>`;
    root.querySelector('input[type=file]').addEventListener('change', (e) => plan([...e.target.files]));
  }

  // path inside the vault: without the vault folder itself
  const rel = (f) => (f.webkitRelativePath || f.name).split('/').slice(1).join('/') || f.name;
  const skipped = (p) => SKIP_DIRS.some((d) => p.startsWith(d)) || SKIP_NOTES.includes(p.split('/').pop().replace(/\.md$/i, ''));

  async function plan(files) {
    const box = PN.root.querySelector('.lore-import__plan');
    const mds = files.filter((f) => /\.md$/i.test(f.name));
    if (!mds.length) { box.innerHTML = `<p class="text-note">${esc(t('lore.importNoFiles'))}</p>`; return; }
    box.innerHTML = `<p class="text-note">${esc(t('account.loading'))}</p>`;

    // every note name (also left-out ones, so their links are recognised), with aliases
    const names = new Map(); // name (lower) -> { id } | false
    const taken = new Set();
    const existingBySource = new Map();
    const { data: existing, error } = await db.from('pn_lore').select('id,folder,num,title,body,status,source,kind,born');
    if (error) { box.innerHTML = `<p class="text-note">${esc(PN.failed(error))}</p>`; return; }
    for (const r of existing || []) { taken.add(r.id); if (r.source) existingBySource.set(r.source, r); }
    const items = [];
    for (const f of mds) {
      const path = rel(f);
      const name = path.split('/').pop().replace(/\.md$/i, '');
      if (skipped(path)) { names.set(name.toLowerCase(), false); continue; }
      const text = await f.text();
      const old = existingBySource.get(path);
      let id = old?.id;
      if (!id) {
        const b = slugId(name);
        id = b;
        for (let k = 2; taken.has(id); k++) id = `${b}-${k}`;
        taken.add(id);
      }
      const folder = path.includes('/') ? path.slice(0, path.lastIndexOf('/')) : '';
      // front matter: "type: character" makes a card, "born:" is the date of birth
      const fm = (text.replace(/\r\n?/g, '\n').match(/^---\n([\s\S]*?)\n---/) || [])[1] || '';
      const type = (fm.match(/^type:\s*(\S+)/m) || [])[1] || '';
      const kind = KINDS.includes(type) ? type : 'note';
      const bornM = fm.match(/^born:\s*["']?([^"'\n]+?)["']?\s*$/m);
      items.push({ path, name, text, id, folder, old, kind, born: bornM ? bornM[1].slice(0, 60) : null });
      names.set(name.toLowerCase(), id);
      const al = text.match(/^---\n[\s\S]*?\naliases:\s*\[([^\]]*)\]/);
      if (al) for (const a of al[1].split(',')) { const k = a.trim().replace(/^["']|["']$/g, '').toLowerCase(); if (k && !names.has(k)) names.set(k, id); }
    }
    // pictures used by the notes
    const imgFiles = new Map(files.filter((f) => /\.(png|jpe?g|webp|gif)$/i.test(f.name) && !skipped(rel(f))).map((f) => [f.name.toLowerCase(), f]));
    const imgPath = (name) => { const ext = name.split('.').pop().toLowerCase(); return `img/${slugId(name.replace(/\.\w+$/, ''))}.${ext === 'jpeg' ? 'jpg' : ext}`; };
    const usedImgs = new Map();
    for (const it of items) {
      const ctx = {
        self: it.name,
        link: (target) => { const v = names.get(String(target).toLowerCase()); return v === undefined ? null : v; },
        image: (name) => { const f = imgFiles.get(name.toLowerCase()); if (!f) return null; const p = imgPath(f.name); usedImgs.set(p, f); return p; },
      };
      const { title, html } = mdToHtml(it.text, ctx);
      it.title = (title || it.name).slice(0, 300);
      it.body = rich(html);
      const o = it.old;
      it.state = !o ? 'new' : (o.body === it.body && o.title === it.title && o.folder === it.folder && o.kind === it.kind
        && (it.born === null || o.born === it.born) ? 'same' : 'upd');
    }
    items.sort((a, b) => a.path.localeCompare(b.path, 'ru'));
    const inVault = new Set(items.map((it) => it.path));
    const gone = (existing || []).filter((r) => r.source && !inVault.has(r.source));
    const count = (s) => items.filter((it) => it.state === s).length;
    const label = { new: t('lore.importNew'), upd: t('lore.importUpd'), same: t('lore.importSame') };

    box.innerHTML = `
      <p><b>${esc(t('lore.importFound', { n: items.length, img: usedImgs.size }))}</b>
        ${esc(label.new)}: ${count('new')} · ${esc(label.upd)}: ${count('upd')} · ${esc(label.same)}: ${count('same')}</p>
      <fieldset class="pn-edit__who">
        <legend class="field__label">${esc(t('lore.importStatus'))}</legend>
        ${STATUSES.map((s) => `<label class="pn-edit__opt"><input type="radio" name="status" value="${s}"${s === 'members' ? ' checked' : ''}><span>${esc(t(`pn.status.${s}`))}</span></label>`).join('')}
        <p class="text-note">${esc(t('lore.statusKept'))}</p>
      </fieldset>
      <ul class="lore-import__list">${items.map((it) => `<li class="is-${it.state}"><span class="lore-import__state">${esc(label[it.state])}</span> ${esc(it.path)}</li>`).join('')}</ul>
      ${gone.length ? `<p class="text-note">${esc(t('lore.importGone'))}: ${gone.map((r) => esc(r.title)).join(', ')}</p>` : ''}
      <p class="poem-edit__error" hidden></p>
      <div class="poem-edit__actions">
        <button class="btn btn--primary" type="button" data-act="go">${esc(t('lore.importGo'))}</button>
        <span class="lore-import__progress text-note"></span>
      </div>`;
    box.querySelector('[data-act="go"]').addEventListener('click', async (e) => {
      const btn = e.currentTarget;
      btn.disabled = true;
      const status = box.querySelector('input[name=status]:checked').value;
      const prog = box.querySelector('.lore-import__progress');
      const fail = (msg) => { const p = box.querySelector('.poem-edit__error'); p.textContent = msg; p.hidden = false; btn.disabled = false; };
      let n = 0;
      for (const [path, f] of usedImgs) {
        prog.textContent = t('lore.importProgress', { n: ++n, all: usedImgs.size + items.length });
        const { error: err } = await db.storage.from(BUCKET).upload(path, f, { upsert: true, contentType: f.type || undefined });
        if (err) return fail(`${f.name}: ${err.message}`);
      }
      // order inside a folder: the vault's alphabetical order, for new notes only
      const numIn = new Map();
      for (const it of items) {
        prog.textContent = t('lore.importProgress', { n: ++n, all: usedImgs.size + items.length });
        const k = numIn.get(it.folder) || 0;
        numIn.set(it.folder, k + 1);
        if (it.state === 'same') continue;
        const { error: err } = it.old
          // the date of birth is replaced only when the vault has one (it may be set on the site)
          ? await db.from('pn_lore').update({ title: it.title, body: it.body, folder: it.folder, source: it.path, kind: it.kind, ...(it.born !== null ? { born: it.born } : {}) }).eq('id', it.id)
          : await db.from('pn_lore').insert({ id: it.id, folder: it.folder, num: k + 1, title: it.title, body: it.body, status, source: it.path, kind: it.kind, born: it.born || '' });
        if (err) return fail(`${it.path}: ${err.message}`);
      }
      prog.textContent = '';
      box.innerHTML = `<p>${esc(t('lore.importDone'))} <a href="${esc(loreUrl())}">${esc(t('lore.toList'))}</a></p>`;
    });
  }

  window.PNLore = { route, mdToHtml };
})();
