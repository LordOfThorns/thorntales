/* admin.js — the author's page: admin.html.

   "Download full backup" builds the site as it is now — files of the repository with all
   site edits from Supabase applied — and saves it as one zip:

     site/data/poetry/<cat>.txt, <cat>.<lang>.txt, catalogs.json, images/<cat>.<ext>
     site/data/texts/<section>.json
         what the public repository should contain: edits baked in, poems with a
         restricted tag (tag_access mode is not 'public') and hidden texts left out.
         tools/apply-backup.cmd copies this folder over data/ in the repository.
     full/data/...      the same with everything, hidden poems and texts included
     full/supabase/<table>.json   raw rows of every table (comments, profiles, ...)
     full/pn-lore/img/..., photo/..., art/...   maps, portraits and illustrations of the Polar Night notes
     full/site-images/<key>.<ext>, full/avatars/<user id>.<ext>   pictures from public buckets

   A poem saved on the site is HTML; in a txt file it gets "format: html" unless it is
   plain text (only line breaks). Poems with a restricted tag that exist only in a txt
   file are first saved to poem_edits, so they stay on the site once the file drops them.
   Rows of a renamed collection saved under one of its old ids ("aliases" in catalogs.json)
   go with the collection. Restoring one part of a backup: admin-restore.js.
*/
(async function () {
  'use strict';

  const t = (key, vars) => (window.I18n ? I18n.t(key, vars) : key);
  const sub = document.getElementById('adminSub');
  const page = document.getElementById('adminPage');
  const logHost = document.getElementById('backupLog');
  const button = document.getElementById('backupBtn');

  const SECTIONS = ['stories', 'tales', 'repatriate', 'dreams', 'chatter', 'other'];
  const LANGS = ['ru', 'en', 'de'];
  // Primary keys: rows are read page by page in this order, so no row is skipped or
  // read twice; the restore matches rows by them
  const KEYS = {
    profiles: ['id'], comments: ['id'], poem_edits: ['catalog', 'poem_id'], catalog_edits: ['catalog'],
    text_edits: ['section', 'text_id'], tag_access: ['tag'], tag_readers: ['tag', 'user_id'],
    site_images: ['key'], site_texts: ['key'], pn_volumes: ['id'], pn_entries: ['id'], pn_revisions: ['id'],
    pn_marks: ['id'], pn_lore: ['id'], pn_lore_revisions: ['id'], pn_trees: ['id'], pn_boards: ['id'], pn_lines: ['id'],
  };

  // Shared with admin-restore.js (function declarations are hoisted, so this runs before
  // the first await and the restore script finds it)
  window.AdminKit = {
    SECTIONS, LANGS, KEYS, selectAll, fetchText, fetchJson, fetchBytes, fromFile, toPoem, serializePoems,
    plain, escapeHtml, saveBlob,
  };

  if (!window.Auth) { sub.textContent = t('poems.loadFailed'); return; }
  const db = Auth.client;
  await Auth.ready;
  if (!Auth.profile?.is_admin) { sub.textContent = t('tags.adminOnly'); return; }
  sub.textContent = t('admin.sub');
  page.hidden = false;
  setupReviewers();

  // ---------- Reviewers ----------
  // Signed-in readers the admin picks: they see Polar Night marked "reviewers only" and the
  // history of edits. Saved at once through set_reviewer() (supabase/schema.sql): users
  // cannot change is_reviewer themselves.
  async function setupReviewers() {
    const host = document.getElementById('reviewers');
    if (!host) return;
    const { data, error } = await db.from('profiles')
      .select('id, display_name, avatar_url, is_admin, is_reviewer').order('display_name');
    if (error) {
      host.innerHTML = `<p class="admin__text admin__text--muted">${escapeHtml(t('admin.reviewersFailed'))} ${escapeHtml(error.message)}</p>`;
      return;
    }
    const users = data.filter((u) => !u.is_admin);
    if (!users.length) {
      host.innerHTML = `<p class="admin__text admin__text--muted">${escapeHtml(t('admin.noUsers'))}</p>`;
      return;
    }
    host.innerHTML = users.map((u) => `
      <label class="tag-reader">
        <input type="checkbox" data-user="${escapeHtml(u.id)}"${u.is_reviewer ? ' checked' : ''}>
        ${Auth.avatarHtml(u, 'tag-reader__avatar')}
        <span>${escapeHtml(u.display_name)}</span>
      </label>`).join('') + '<p class="form__msg" role="status"></p>';
    host.addEventListener('change', async (e) => {
      const box = e.target.closest('[data-user]');
      if (!box) return;
      const msg = host.querySelector('.form__msg');
      box.disabled = true;
      msg.classList.remove('is-error');
      msg.textContent = t('tags.saving');
      const { error: err } = await db.rpc('set_reviewer', { uid: box.dataset.user, on_off: box.checked });
      box.disabled = false;
      if (err) {
        box.checked = !box.checked;
        msg.textContent = t('poems.saveFailed') + err.message;
        msg.classList.add('is-error');
        return;
      }
      msg.textContent = t('tags.saved');
    });
  }

  button.addEventListener('click', async () => {
    button.disabled = true;
    logHost.textContent = '';
    try {
      const { zip, name } = await buildBackup(log);
      saveBlob(zip, name);
      log(t('admin.done', { name }));
    } catch (e) {
      console.error(e);
      log(t('admin.failed') + ' ' + (e.message || e));
    } finally {
      button.disabled = false;
    }
  });

  function log(line) {
    logHost.textContent += line + '\n';
    logHost.scrollTop = logHost.scrollHeight;
  }

  // ---------- Building ----------

  async function buildBackup(log) {
    const files = []; // { path, data: string | Uint8Array }
    const add = (path, data) => files.push({ path, data });

    log(t('admin.stepTables'));
    const tables = {};
    for (const name of ['poem_edits', 'catalog_edits', 'text_edits', 'tag_access', 'tag_readers', 'comments', 'profiles']) {
      tables[name] = await selectAll(name);
    }
    // newer tables: a missing one (SQL not run yet) does not stop the backup
    for (const name of ['site_images', 'site_texts', 'pn_volumes', 'pn_entries', 'pn_revisions', 'pn_marks', 'pn_lore', 'pn_lore_revisions', 'pn_trees', 'pn_boards', 'pn_lines']) {
      try { tables[name] = await selectAll(name); } catch (e) { log(`${name}: ${e.message}`); }
    }
    const restricted = new Set(tables.tag_access.filter((r) => r.mode !== 'public').map((r) => r.tag));
    const isHidden = (tags) => (tags || []).some((tag) => restricted.has(tag));

    // ----- poetry -----
    log(t('admin.stepPoetry'));
    const catalogsJson = await fetchJson('./data/poetry/catalogs.json');
    // a renamed collection: rows under an old id (rename_catalog() not run yet) go with it
    const canon = new Map();
    for (const c of catalogsJson.catalogs || []) for (const id of [...(c.aliases || []), c.id]) canon.set(id, c.id);
    const catEdits = new Map();
    for (const r of tables.catalog_edits) {
      const id = canon.get(r.catalog) || r.catalog;
      if (!catEdits.has(id) || r.catalog === id) catEdits.set(id, r);
    }
    const editsByCat = new Map();
    for (const r of tables.poem_edits) {
      const id = canon.get(r.catalog) || r.catalog;
      if (!editsByCat.has(id)) editsByCat.set(id, new Map());
      const m = editsByCat.get(id);
      if (!m.has(r.poem_id) || r.catalog === id) m.set(r.poem_id, r);
    }
    // rows of a collection or a book the site does not have: only the raw tables keep them
    for (const id of new Set([...tables.poem_edits, ...tables.catalog_edits].map((r) => r.catalog))) {
      if (!canon.has(id)) log(t('admin.orphans', { what: id }));
    }
    for (const s of new Set(tables.text_edits.map((r) => r.section))) {
      if (!SECTIONS.includes(s)) log(t('admin.orphans', { what: s }));
    }

    let saved = 0;
    for (const c of catalogsJson.catalogs || []) {
      const raw = (await fetchText(`./data/poetry/${encodeURIComponent(c.id)}.txt`)) || '';
      const edits = editsByCat.get(c.id) || new Map();
      const filePoems = PoetryData.parseTxt(raw).map(fromFile);

      // A restricted poem only in the file would disappear from the site: save it first
      for (const p of filePoems) {
        if (isHidden(p.tags) && !edits.has(p.id)) {
          const row = { catalog: c.id, poem_id: p.id, title: p.title || '…', date: p.date,
            body: p.format === 'html' ? p.text : escapeHtml(p.text), tags: p.tags };
          const { error } = await db.from('poem_edits').upsert(row);
          if (error) throw new Error(`${c.id}/${p.id}: ${error.message}`);
          edits.set(p.id, { ...row, tr: {} });
          tables.poem_edits.push(row);
          saved++;
        }
      }

      const poems = mergePoems(filePoems, edits, c.id);
      add(`full/data/poetry/${c.id}.txt`, serializePoems(poems));
      add(`site/data/poetry/${c.id}.txt`, serializePoems(poems.filter((p) => !isHidden(p.tags))));

      // Translations: <cat>.<lang>.txt from the file, site translations (tr) win — as on the
      // page, only one with a text: a title alone does not replace the file translation
      for (const l of LANGS) {
        const trRaw = await fetchText(`./data/poetry/${encodeURIComponent(c.id)}.${l}.txt`);
        const byId = new Map(PoetryData.parseTxt(trRaw || '').map(fromFile).map((p) => [p.id, p]));
        for (const p of poems) {
          const e = edits.get(p.id)?.tr?.[l];
          if (e && plain(e.body)) {
            byId.set(p.id, toPoem({ id: p.id, date: p.date, title: e.title || '', html: e.body, tags: [] }));
          }
        }
        if (!byId.size) continue;
        const order = new Map(poems.map((p, i) => [p.id, i]));
        const list = [...byId.values()].sort((a, b) => (order.get(a.id) ?? 1e9) - (order.get(b.id) ?? 1e9));
        const hiddenIds = new Set(poems.filter((p) => isHidden(p.tags)).map((p) => p.id));
        add(`full/data/poetry/${c.id}.${l}.txt`, serializePoems(list));
        add(`site/data/poetry/${c.id}.${l}.txt`, serializePoems(list.filter((p) => !hiddenIds.has(p.id))));
      }
    }
    if (saved) log(t('admin.savedHidden', { n: saved }));

    // Collection names, descriptions and pictures edited on the site
    const cats = [];
    for (const c of catalogsJson.catalogs || []) {
      const e = catEdits.get(c.id);
      if (!e) { cats.push(c); continue; }
      const out = { ...c, label: e.label, desc: e.descr.replace(/\r\n/g, '\n').split('\n').join('<br>') };
      if (e.image_url) {
        const img = await fetchBytes(e.image_url);
        if (img) {
          const ext = (e.image_url.match(/\.(webp|png|jpe?g)(\?|$)/i) || [0, 'webp'])[1].toLowerCase();
          const path = `data/poetry/images/${c.id}.${ext}`;
          add(`site/${path}`, img);
          add(`full/${path}`, img);
          out.image = `./${path}`;
        }
      } else {
        delete out.image;
      }
      cats.push(out);
    }
    const catsText = JSON.stringify({ ...catalogsJson, catalogs: cats }, null, 2) + '\n';
    add('site/data/poetry/catalogs.json', catsText);
    add('full/data/poetry/catalogs.json', catsText);

    // ----- texts -----
    log(t('admin.stepTexts'));
    const savedBefore = saved;
    for (const s of SECTIONS) {
      const file = (await fetchJson(`./data/texts/${s}.json`, true)) || { texts: [] };
      const byId = new Map((file.texts || []).map((x) => [x.id, { ...x }]));
      const rowIds = new Set(tables.text_edits.filter((r) => r.section === s).map((r) => r.text_id));
      // A text with a restricted tag only in the file would disappear from the site: save it first
      for (const x of file.texts || []) {
        if (isHidden(x.tags) && !rowIds.has(x.id)) {
          const tr = {};
          for (const [l, v] of Object.entries(x.i18n || {})) tr[l] = { title: v.title || '', body: v.html || '' };
          const row = { section: s, text_id: x.id, title: x.title || '…', date: x.date || '', lang: x.lang || 'ru',
            body: x.html || '', tr, tags: x.tags };
          const { error } = await db.from('text_edits').upsert(row);
          if (error) throw new Error(`${s}/${x.id}: ${error.message}`);
          tables.text_edits.push({ ...row, deleted: false });
          saved++;
        }
      }
      for (const r of tables.text_edits.filter((r) => r.section === s)) {
        const i18n = {};
        for (const [l, v] of Object.entries(r.tr || {})) {
          if (v && (v.title || plain(v.body))) i18n[l] = { title: v.title || '', html: v.body || '' };
        }
        const x = { id: r.text_id, title: r.title, date: r.date || '', lang: r.lang || 'ru', html: r.body || '' };
        if (r.tags && r.tags.length) x.tags = r.tags;
        if (Object.keys(i18n).length) x.i18n = i18n;
        if (r.deleted) x.hidden = true;
        byId.set(r.text_id, x);
      }
      const all = [...byId.values()].sort((a, b) => (a.date || '').localeCompare(b.date || ''));
      if (!all.length) continue;
      // the site copy leaves out hidden texts and texts with a restricted tag
      const pub = all.filter((x) => !x.hidden && !isHidden(x.tags));
      add(`full/data/texts/${s}.json`, JSON.stringify({ texts: all }, null, 2) + '\n');
      // written even when empty, so a text that became hidden leaves the public file
      if (pub.length || (file.texts || []).length) add(`site/data/texts/${s}.json`, JSON.stringify({ texts: pub }, null, 2) + '\n');
    }
    if (saved > savedBefore) log(t('admin.savedHiddenTexts', { n: saved - savedBefore }));

    // ----- Polar Night: the copy the page shows when Supabase does not answer -----
    if (tables.pn_volumes && tables.pn_entries) {
      const vols = [...tables.pn_volumes].sort((a, b) => a.num - b.num);
      const ents = [...tables.pn_entries].sort((a, b) => a.volume_id.localeCompare(b.volume_id) || a.kind.localeCompare(b.kind) || a.num - b.num);
      const book = (v, e) => JSON.stringify({ volumes: v, entries: e }, null, 2) + '\n';
      add('full/data/polar-night/book.json', book(vols, ents));
      // the site copy is a public file: only what everyone may see
      const pubVols = vols.filter((v) => v.status === 'public');
      const pubIds = new Set(pubVols.map((v) => v.id));
      add('site/data/polar-night/book.json', book(pubVols, ents.filter((e) => e.status === 'public' && pubIds.has(e.volume_id))));
    }

    // ----- pictures replaced on the site (home page windows, ...) -----
    for (const r of tables.site_images || []) {
      const img = await fetchBytes(r.url);
      if (!img) continue;
      const ext = (r.url.match(/\.(webp|png|jpe?g)(\?|$)/i) || [0, 'webp'])[1].toLowerCase();
      add(`full/site-images/${r.key.replace(/[^a-z0-9_-]+/gi, '-')}.${ext}`, img);
    }

    // ----- avatars of the readers (public bucket avatars) -----
    const withAvatar = tables.profiles.filter((r) => r.avatar_url);
    if (withAvatar.length) log(t('admin.stepAvatars', { n: withAvatar.length }));
    for (const r of withAvatar) {
      const img = await fetchBytes(r.avatar_url);
      if (!img) continue;
      const ext = (r.avatar_url.match(/\.(webp|png|gif|jpe?g)(\?|$)/i) || [0, 'webp'])[1].toLowerCase();
      add(`full/avatars/${r.id}.${ext}`, img);
    }

    // ----- Polar Night notes: maps in the texts and portraits (private bucket pn-lore) -----
    if (tables.pn_lore && db.storage) {
      const paths = new Set();
      for (const r of tables.pn_lore) {
        for (const body of [r.body, ...Object.values(r.tr || {}).map((v) => v?.body)]) {
          for (const m of String(body || '').matchAll(/data-img="([^"]+)"/g)) paths.add(m[1]);
        }
        if (r.photo) paths.add(r.photo);
        for (const a of Array.isArray(r.gallery) ? r.gallery : []) if (a?.path) paths.add(a.path);
      }
      if (paths.size) log(t('admin.stepLoreFiles', { n: paths.size }));
      for (const p of paths) {
        const { data, error } = await db.storage.from('pn-lore').download(p);
        if (error || !data) { log(`pn-lore/${p}: ${error?.message || 'no file'}`); continue; }
        add(`full/pn-lore/${p}`, new Uint8Array(await data.arrayBuffer()));
      }
    }

    // ----- raw tables -----
    for (const [name, rows] of Object.entries(tables)) {
      add(`full/supabase/${name}.json`, JSON.stringify(rows, null, 2) + '\n');
    }
    add('README.txt', readme());

    log(t('admin.stepZip', { n: files.length }));
    const stamp = new Date().toISOString().slice(0, 16).replace('T', '-').replace(':', '');
    return { zip: makeZip(files), name: `thorntales-backup-${stamp}.zip` };
  }

  // A poem from a txt block
  function fromFile({ meta, text }) {
    const tags = (meta.tags || '').split(/[,;]/).map((s) => s.trim().replace(/^#+/, '')).filter(Boolean);
    return { id: meta.id || '', date: meta.date || '', title: meta.title || '', tags,
      format: meta.format === 'html' ? 'html' : '', text, extra: extraMeta(meta) };
  }
  const KNOWN = new Set(['date', 'title', 'id', 'tags', 'format']);
  const extraMeta = (meta) => Object.entries(meta).filter(([k]) => !KNOWN.has(k));

  // A site row (HTML) as a txt poem: plain text when the HTML has nothing but line breaks
  function toPoem({ id, date, title, html, tags }) {
    const body = String(html || '').replace(/\r\n/g, '\n').replace(/\s+$/, '');
    const onlyBr = !/<(?!br\s*\/?>)[a-z\/!]/i.test(body);
    const text = onlyBr ? unescapeHtml(body.replace(/<br\s*\/?>/gi, '\n')) : body;
    return { id, date: date || '', title: title || '', tags: tags || [], format: onlyBr ? '' : 'html', text, extra: [] };
  }

  // File order with site edits applied, poems added on the site after the file ones;
  // the page sorts by date anyway, the file keeps its order for a readable diff
  function mergePoems(filePoems, edits, cat) {
    const seen = new Set();
    const list = filePoems.map((p) => {
      seen.add(p.id);
      const e = edits.get(p.id);
      return e ? { ...toPoem({ id: p.id, date: e.date, title: e.title, html: e.body, tags: e.tags }), extra: p.extra } : p;
    });
    const added = [...edits.values()].filter((e) => !seen.has(e.poem_id))
      .map((e) => toPoem({ id: e.poem_id, date: e.date, title: e.title, html: e.body, tags: e.tags }))
      .sort((a, b) => (a.date || '').localeCompare(b.date || ''));
    if (added.length) log(t('admin.added', { cat, n: added.length }));
    return list.concat(added);
  }

  function serializePoems(list) {
    return list.map((p) => {
      const head = [];
      if (p.date) head.push(`date: ${p.date}`);
      head.push(`title: ${p.title}`);
      if (p.id) head.push(`id: ${p.id}`);
      if (p.tags.length) head.push(`tags: ${p.tags.join(', ')}`);
      if (p.format) head.push(`format: ${p.format}`);
      for (const [k, v] of p.extra || []) head.push(`${k}: ${v}`);
      // an empty line inside the text would end the header early only before the text;
      // inside the text it is fine, the parser joins the rest back
      return `=== poem ===\n${head.join('\n')}\n\n${p.text.replace(/\s+$/, '')}\n`;
    }).join('\n');
  }

  function readme() {
    return [
      'Thorntales backup, ' + new Date().toISOString(),
      '',
      'site/  - the public data folder with all site edits applied, without hidden poems,',
      '         hidden texts and not public Polar Night. tools/apply-backup.cmd copies it over data/.',
      'full/  - everything: the same files with hidden poems and texts, pictures replaced on the',
      '         site (full/site-images), avatars (full/avatars), maps and portraits of the Polar',
      '         Night notes (full/pn-lore) and every Supabase table as JSON (full/supabase).',
      '         Keep it private. One part of it can be put back on the site on admin.html.',
      '',
    ].join('\n');
  }

  // ---------- Data helpers ----------

  // every row of a table, page by page in key order; where(query) narrows it down
  async function selectAll(table, where) {
    const rows = [];
    for (let from = 0; ; from += 1000) {
      let q = Auth.client.from(table).select('*');
      if (where) q = where(q);
      for (const k of KEYS[table] || []) q = q.order(k);
      const { data, error } = await q.range(from, from + 999);
      if (error) throw new Error(`${table}: ${error.message}`);
      rows.push(...(data || []));
      if (!data || data.length < 1000) return rows;
    }
  }

  async function fetchText(url) {
    const r = await fetch(url, { cache: 'no-store' });
    return r.ok ? r.text() : null;
  }

  async function fetchJson(url, optional) {
    const r = await fetch(url, { cache: 'no-store' });
    if (!r.ok) { if (optional) return null; throw new Error(`${url}: ${r.status}`); }
    return r.json();
  }

  async function fetchBytes(url) {
    try {
      const r = await fetch(url, { cache: 'no-store' });
      return r.ok ? new Uint8Array(await r.arrayBuffer()) : null;
    } catch (e) {
      return null;
    }
  }

  function plain(html) {
    return (window.RichEdit ? RichEdit.plain(html || '') : String(html || '')).trim();
  }

  function escapeHtml(s) {
    return String(s ?? '').replace(/[&<>"']/g, (ch) => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#039;' }[ch]));
  }

  function unescapeHtml(s) {
    const el = document.createElement('textarea');
    el.innerHTML = s;
    return el.value;
  }

  // ---------- Zip (stored, no compression) ----------

  const CRC_TABLE = (() => {
    const tbl = new Uint32Array(256);
    for (let n = 0; n < 256; n++) {
      let c = n;
      for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
      tbl[n] = c >>> 0;
    }
    return tbl;
  })();

  function crc32(bytes) {
    let c = 0xffffffff;
    for (let i = 0; i < bytes.length; i++) c = CRC_TABLE[(c ^ bytes[i]) & 0xff] ^ (c >>> 8);
    return (c ^ 0xffffffff) >>> 0;
  }

  function makeZip(files) {
    const enc = new TextEncoder();
    const now = new Date();
    const dosTime = (now.getHours() << 11) | (now.getMinutes() << 5) | (now.getSeconds() >> 1);
    const dosDate = ((now.getFullYear() - 1980) << 9) | ((now.getMonth() + 1) << 5) | now.getDate();
    const chunks = [];
    const central = [];
    let offset = 0;
    for (const f of files) {
      const name = enc.encode(f.path);
      const data = typeof f.data === 'string' ? enc.encode(f.data) : f.data;
      const crc = crc32(data);
      const local = new DataView(new ArrayBuffer(30));
      local.setUint32(0, 0x04034b50, true);
      local.setUint16(4, 20, true);
      local.setUint16(6, 0x0800, true); // UTF-8 names
      local.setUint16(8, 0, true);      // stored
      local.setUint16(10, dosTime, true);
      local.setUint16(12, dosDate, true);
      local.setUint32(14, crc, true);
      local.setUint32(18, data.length, true);
      local.setUint32(22, data.length, true);
      local.setUint16(26, name.length, true);
      local.setUint16(28, 0, true);
      chunks.push(new Uint8Array(local.buffer), name, data);

      const cd = new DataView(new ArrayBuffer(46));
      cd.setUint32(0, 0x02014b50, true);
      cd.setUint16(4, 20, true);
      cd.setUint16(6, 20, true);
      cd.setUint16(8, 0x0800, true);
      cd.setUint16(10, 0, true);
      cd.setUint16(12, dosTime, true);
      cd.setUint16(14, dosDate, true);
      cd.setUint32(16, crc, true);
      cd.setUint32(20, data.length, true);
      cd.setUint32(24, data.length, true);
      cd.setUint16(28, name.length, true);
      cd.setUint32(42, offset, true);
      central.push(new Uint8Array(cd.buffer), name);
      offset += 30 + name.length + data.length;
    }
    const cdSize = central.reduce((s, c) => s + c.length, 0);
    const end = new DataView(new ArrayBuffer(22));
    end.setUint32(0, 0x06054b50, true);
    end.setUint16(8, files.length, true);
    end.setUint16(10, files.length, true);
    end.setUint32(12, cdSize, true);
    end.setUint32(16, offset, true);
    return new Blob([...chunks, ...central, new Uint8Array(end.buffer)], { type: 'application/zip' });
  }

  function saveBlob(blob, name) {
    const url = URL.createObjectURL(blob);
    const a = document.createElement('a');
    a.href = url;
    a.download = name;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 10000);
  }
})();
