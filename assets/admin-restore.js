/* admin-restore.js — admin.html: put one part of a backup back on the site.

   Source: a backup zip made by "Download full backup" (admin.js), or the JSON copy this
   page saves before every restore, so a restore can be undone the same way.

   Parts:
     poetry:<cat>     one collection: its poems (poem_edits) and its name (catalog_edits)
     texts:<section>  one book of texts (text_edits)
     pn-book, pn-marks, pn-lore, pn-trees, pn-workshop, site-texts, tags, windows: whole tables

   The repository files are not touched: what the backup had is written as site edits.
   A collection or a book ends up as the backup's full copy (full/data/...): the backup's
   rows come back, and a poem or text that the file on the site has differently gets a row
   too. A text that is in the file but not in the backup is hidden; a poem cannot be hidden
   by an edit, so it is only named. Other parts: the rows become the backup's rows (missing
   ones added, changed ones overwritten, extra ones deleted). A table the backup does not
   have at all is left alone. Pictures a restored row points to are uploaded again if they
   are gone from storage. Comments, profiles and histories of edits are never restored.
*/
(async function () {
  'use strict';

  const t = (key, vars) => (window.I18n ? I18n.t(key, vars) : key);
  const host = document.getElementById('restore');
  if (!host || !window.Auth || !window.AdminKit) return;
  await Auth.ready;
  if (!Auth.profile?.is_admin) return;

  const db = Auth.client;
  const K = window.AdminKit;
  const fileInput = document.getElementById('restoreFile');
  const pick = document.getElementById('restorePick');
  const select = document.getElementById('restoreModule');
  const logHost = document.getElementById('restoreLog');
  const button = document.getElementById('restoreBtn');

  // Whole-table parts: [table, options] in the order rows are written (deleted backwards)
  const TABLE_PARTS = [
    { key: 'pn-book', label: 'restore.pnBook', tables: [['pn_volumes'], ['pn_entries']] },
    { key: 'pn-marks', label: 'restore.pnMarks', tables: [['pn_marks', { identity: true }]] },
    { key: 'pn-lore', label: 'restore.pnLore', tables: [['pn_lore']], files: lorePictures },
    { key: 'pn-trees', label: 'restore.pnTrees', tables: [['pn_trees']] },
    { key: 'pn-workshop', label: 'restore.pnWorkshop', tables: [['pn_lines'], ['pn_boards']] },
    { key: 'site-texts', label: 'restore.siteTexts', tables: [['site_texts']] },
    { key: 'tags', label: 'restore.tags', tables: [['tag_access'], ['tag_readers']] },
    { key: 'windows', label: 'restore.windows', tables: [['site_images']], files: windowPictures },
  ];
  // timestamps are not content: a row that differs only there is not "changed"
  const NOT_CONTENT = new Set(['updated_at', 'created_at']);

  let src = null;   // { name, tables, zip, prefix, only }
  let parts = [];
  let plan = null;  // what the chosen part would change

  fileInput.addEventListener('change', async () => {
    const file = fileInput.files[0];
    fileInput.value = '';
    if (!file) return;
    reset();
    try {
      src = await openSource(file);
      parts = await listParts(src);
      select.innerHTML = `<option value="">${esc(t('restore.choose'))}</option>`
        + parts.map((p) => `<option value="${esc(p.key)}">${esc(p.label)}</option>`).join('');
      pick.hidden = !parts.length;
      log(t('restore.loaded', { name: file.name, n: parts.length }));
    } catch (e) {
      console.error(e);
      src = null;
      log(t('admin.failed') + ' ' + (e.message || e));
    }
  });

  select.addEventListener('change', async () => {
    plan = null;
    button.hidden = true;
    logHost.textContent = '';
    const part = parts.find((p) => p.key === select.value);
    if (!part) return;
    log(t('restore.comparing'));
    try {
      plan = await makePlan(part);
      if (select.value !== part.key) return; // another part was chosen meanwhile
      logHost.textContent = '';
      showPlan(plan);
    } catch (e) {
      console.error(e);
      log(t('admin.failed') + ' ' + (e.message || e));
    }
  });

  button.addEventListener('click', async () => {
    if (!plan || !confirm(t('restore.confirm', { part: plan.part.label }))) return;
    button.disabled = true;
    select.disabled = true;
    try {
      await applyPlan(plan);
      // compare again: whatever is left is what could not be written
      const again = await makePlan(plan.part);
      plan = null;
      if (!hasChanges(again)) {
        button.hidden = true;
      } else {
        plan = again;
        log('');
        showPlan(again);
      }
    } catch (e) {
      console.error(e);
      log(t('admin.failed') + ' ' + (e.message || e));
    } finally {
      button.disabled = false;
      select.disabled = false;
    }
  });

  function reset() {
    src = null;
    parts = [];
    plan = null;
    pick.hidden = true;
    button.hidden = true;
    logHost.textContent = '';
  }

  function log(line) {
    logHost.textContent += line + '\n';
    logHost.scrollTop = logHost.scrollHeight;
  }

  // ---------- Source ----------

  async function openSource(file) {
    if (/\.json$/i.test(file.name)) {
      let j = null;
      try { j = JSON.parse(await file.text()); } catch (e) { /* not JSON */ }
      if (j?.format !== 'thorntales-restore-copy' || !j.tables) throw new Error(t('restore.badFile'));
      return { name: file.name, tables: j.tables, zip: null, prefix: '', only: j.part, also: j.also || [] };
    }
    const zip = await readZip(file);
    // a zip packed again by hand may have everything inside one more folder
    const mark = zip.names.find((n) => /(^|\/)full\/supabase\/[a-z_]+\.json$/.test(n));
    if (!mark) throw new Error(t('restore.badFile'));
    const prefix = mark.slice(0, mark.lastIndexOf('full/supabase/'));
    const tables = {};
    for (const n of zip.names) {
      const m = n.startsWith(prefix) && n.slice(prefix.length).match(/^full\/supabase\/([a-z_]+)\.json$/);
      if (m) tables[m[1]] = JSON.parse(await zip.text(n));
    }
    return { name: file.name, tables, zip, prefix, only: '' };
  }

  // a file of the backup (path inside full/...), null when the source has no files
  const srcBytes = (path) => (src.zip ? src.zip.bytes(src.prefix + path) : Promise.resolve(null));
  const srcText = async (path) => {
    const b = await srcBytes(path);
    return b ? new TextDecoder().decode(b) : null;
  };
  const srcJson = async (path) => {
    const s = await srcText(path);
    return s === null ? null : JSON.parse(s);
  };

  async function listParts(s) {
    const out = [];
    const current = await K.fetchJson('./data/poetry/catalogs.json');
    const canon = new Map(); // any id, old or new -> catalogs.json entry
    for (const c of current.catalogs || []) for (const id of [...(c.aliases || []), c.id]) canon.set(id, c);

    // Collections: those of the backup's catalogs.json and of its rows, under today's ids
    const bcats = (await srcJson('full/data/poetry/catalogs.json'))?.catalogs || [];
    const ids = new Set(bcats.map((c) => c.id));
    for (const r of [...(s.tables.poem_edits || []), ...(s.tables.catalog_edits || [])]) ids.add(r.catalog);
    if (s.only?.startsWith('poetry:')) ids.add(s.only.slice(7));
    const byCat = new Map();
    for (const id of ids) {
      const c = canon.get(id);
      if (!c) { log(t('restore.unknownCat', { id })); continue; }
      if (!byCat.has(c.id)) byCat.set(c.id, { cat: c, bids: new Set(), bcat: null });
      const x = byCat.get(c.id);
      x.bids.add(id);
      const bc = bcats.find((b) => b.id === id);
      if (bc && (!x.bcat || id === c.id)) x.bcat = bc;
    }
    for (const c of current.catalogs || []) {
      const x = byCat.get(c.id);
      if (!x) continue;
      out.push({ key: `poetry:${c.id}`, kind: 'poetry', ...x,
        label: t('restore.poetry', { name: x.bcat?.label || c.label || c.id }) });
    }

    // Books of texts
    for (const s2 of K.SECTIONS) {
      const has = (s.tables.text_edits || []).some((r) => r.section === s2)
        || s.only === `texts:${s2}` || src.zip?.has(`${src.prefix}full/data/texts/${s2}.json`);
      if (has) out.push({ key: `texts:${s2}`, kind: 'texts', section: s2,
        label: t('restore.texts', { name: t(`texts.${s2}`) }) });
    }

    // Whole tables
    for (const def of TABLE_PARTS) {
      if (def.tables.some(([tb]) => Array.isArray(s.tables[tb]))) {
        out.push({ key: def.key, kind: 'tables', def, label: t(def.label) });
      }
    }
    return s.only ? out.filter((p) => p.key === s.only || s.also.includes(p.key)) : out;
  }

  // ---------- Plan: what the restore would write ----------

  async function makePlan(part) {
    const p = { part, tables: [], files: [], stays: [] };
    if (part.kind === 'poetry') await planPoetry(part, p);
    else if (part.kind === 'texts') await planTexts(part, p);
    else await planTables(part, p);
    for (const tp of p.tables) await diffTable(tp);
    return p;
  }

  // One table: rows the part should have -> add / change / delete against the site
  async function diffTable(tp) {
    const keyOf = (r) => tp.keys.map((k) => String(r[k])).join('\u0001');
    const rows = await K.selectAll(tp.table, tp.where);
    tp.current = new Map(rows.map((r) => [keyOf(r), r]));
    tp.add = [];
    tp.change = [];
    tp.del = [];
    const want = new Map();
    for (const r of tp.desired) want.set(keyOf(r), r);
    // a row put back into an identity table gets a new id: such a row is found by its content
    const spare = tp.identity ? [...tp.current].filter(([k]) => !want.has(k)) : [];
    const used = new Set();
    for (const [k, r] of want) {
      const cur = tp.current.get(k);
      if (cur) {
        if (!sameContent(r, cur)) tp.change.push(r);
        continue;
      }
      const twin = spare.find(([k2, c]) => !used.has(k2) && sameContent(r, c, ['id']));
      if (twin) used.add(twin[0]);
      else tp.add.push(r);
    }
    for (const [k, r] of tp.current) if (!want.has(k) && !used.has(k)) tp.del.push(r);
  }

  // only the columns the backup row has: a column added to the table later is left as it is
  function sameContent(want, cur, skip = []) {
    for (const k of Object.keys(want)) {
      if (NOT_CONTENT.has(k) || skip.includes(k)) continue;
      if (stable(want[k] ?? null) !== stable(cur[k] ?? null)) return false;
    }
    return true;
  }

  // JSON with object keys sorted (jsonb comes back from the database in its own key order)
  function stable(v) {
    if (Array.isArray(v)) return `[${v.map(stable).join(',')}]`;
    if (v && typeof v === 'object') return `{${Object.keys(v).sort().map((k) => `${JSON.stringify(k)}:${stable(v[k])}`).join(',')}}`;
    return JSON.stringify(v);
  }

  async function planPoetry(part, p) {
    const c = part.cat;
    const cid = c.id;
    const ids = [cid, ...(c.aliases || [])];
    const pick1 = (rows, key) => { // a row saved under today's id wins over one under an old id
      const m = new Map();
      for (const r of rows) if (!m.has(r[key]) || r.catalog === cid) m.set(r[key], { ...r, catalog: cid });
      return m;
    };
    const desired = pick1((src.tables.poem_edits || []).filter((r) => part.bids.has(r.catalog)), 'poem_id');
    const catRows = (src.tables.catalog_edits || []).filter((r) => part.bids.has(r.catalog));
    const cr = catRows.find((r) => r.catalog === cid) || catRows[0];
    let catRow = cr ? { ...cr, catalog: cid } : null;

    const base = part.bcat && src.zip ? `full/data/poetry/${part.bcat.id}` : '';
    const target = base ? await srcText(`${base}.txt`) : null;
    if (target !== null) {
      // the collection as the backup had it, against the file on the site
      const curRaw = (await K.fetchText(`./data/poetry/${encodeURIComponent(cid)}.txt`)) || '';
      const curPoems = new Map(PoetryData.parseTxt(curRaw).map(K.fromFile).map((x) => [x.id, x]));
      const langs = K.LANGS.filter((l) => l !== (c.lang || 'ru'));
      const tTr = {};
      const cTr = {};
      for (const l of langs) {
        tTr[l] = withText(await srcText(`${base}.${l}.txt`));
        cTr[l] = withText(await K.fetchText(`./data/poetry/${encodeURIComponent(cid)}.${l}.txt`));
      }
      const inBackup = new Set();
      for (const x of PoetryData.parseTxt(target).map(K.fromFile)) {
        inBackup.add(x.id);
        if (!desired.has(x.id)) {
          const f = curPoems.get(x.id);
          if (!f || poemKey(f) !== poemKey(x)) desired.set(x.id, poemRow(cid, x));
        }
        for (const l of langs) {
          const want = tTr[l].get(x.id);
          if (!want) continue; // a translation only the file has cannot be taken away by an edit
          const e = desired.get(x.id)?.tr?.[l];
          const shown = e && K.plain(e.body)
            ? K.toPoem({ id: x.id, date: '', title: e.title || '', html: e.body, tags: [] })
            : cTr[l].get(x.id);
          if (shown && trKey(shown) === trKey(want)) continue;
          const r = desired.get(x.id) || poemRow(cid, x);
          r.tr = { ...(r.tr || {}), [l]: { title: want.title || '', body: htmlOf(want) } };
          desired.set(x.id, r);
        }
      }
      for (const [id, f] of curPoems) if (!inBackup.has(id) && !desired.has(id)) p.stays.push(f.title || id);

      // the name and description as the backup had them
      if (!catRow && part.bcat && (part.bcat.label !== c.label || (part.bcat.desc || '') !== (c.desc || ''))) {
        catRow = { catalog: cid, label: part.bcat.label, descr: PoetryData.descToText(part.bcat.desc || ''),
          image_url: part.bcat.image || null };
      }
    }
    if (catRow?.image_url && base) {
      const ext = (catRow.image_url.match(/\.(webp|png|jpe?g)(\?|$)/i) || [0, 'webp'])[1].toLowerCase();
      await wantPublicFile(p, 'catalog-images', catRow.image_url, `data/poetry/images/${part.bcat.id}.${ext}`);
    }

    p.tables.push({ table: 'catalog_edits', keys: K.KEYS.catalog_edits, where: (q) => q.in('catalog', ids),
      desired: catRow ? [catRow] : [], name: () => t('restore.catRow') });
    p.tables.push({ table: 'poem_edits', keys: K.KEYS.poem_edits, where: (q) => q.in('catalog', ids),
      desired: [...desired.values()], name: (r) => r.title || r.poem_id });
  }

  async function planTexts(part, p) {
    const s = part.section;
    const desired = new Map((src.tables.text_edits || []).filter((r) => r.section === s).map((r) => [r.text_id, { ...r }]));
    const target = src.zip ? await srcJson(`full/data/texts/${s}.json`) : null;
    if (target) {
      const cur = (await K.fetchJson(`./data/texts/${encodeURIComponent(s)}.json`, true)) || { texts: [] };
      const curById = new Map((cur.texts || []).map((x) => [x.id, x]));
      const inBackup = new Set();
      for (const x of target.texts || []) {
        inBackup.add(x.id);
        if (desired.has(x.id)) continue;
        const f = curById.get(x.id);
        if (!f || textKey(f) !== textKey(x)) desired.set(x.id, textRow(s, x));
      }
      // in the file on the site but not in the backup: hidden, as the delete button does
      for (const [id, f] of curById) if (!inBackup.has(id) && !desired.has(id)) desired.set(id, { ...textRow(s, f), deleted: true });
    }
    p.tables.push({ table: 'text_edits', keys: K.KEYS.text_edits, where: (q) => q.eq('section', s),
      desired: [...desired.values()], name: (r) => (r.deleted ? t('restore.hiddenMark', { name: r.title || r.text_id }) : r.title || r.text_id) });
  }

  async function planTables(part, p) {
    const people = new Map((src.tables.profiles || []).map((r) => [r.id, r.display_name]));
    for (const [table, opts = {}] of part.def.tables) {
      if (!Array.isArray(src.tables[table])) continue; // not in this backup: left alone
      p.tables.push({ table, keys: K.KEYS[table], identity: !!opts.identity, desired: src.tables[table].map((r) => ({ ...r })),
        name: (r) => (table === 'tag_readers' ? `${r.tag} · ${people.get(r.user_id) || r.user_id}`
          : r.title || r.name || r.label || (r.quote ? `«${String(r.quote).slice(0, 60)}»` : '') || r.key || r.tag || String(r.id)) });
    }
    if (part.def.files) await part.def.files(p);
  }

  // Maps, portraits and illustrations of the notes (private bucket pn-lore)
  async function lorePictures(p) {
    const rows = p.tables.find((x) => x.table === 'pn_lore')?.desired || [];
    const paths = new Set();
    for (const r of rows) {
      for (const body of [r.body, ...Object.values(r.tr || {}).map((v) => v?.body)]) {
        for (const m of String(body || '').matchAll(/data-img="([^"]+)"/g)) paths.add(m[1]);
      }
      if (r.photo) paths.add(r.photo);
      for (const a of Array.isArray(r.gallery) ? r.gallery : []) if (a?.path) paths.add(a.path);
    }
    if (!paths.size || !src.zip) return;
    const list = [...paths];
    const { data, error } = await db.storage.from('pn-lore').createSignedUrls(list, 60);
    if (error) throw error;
    const there = new Set((data || []).filter((x) => x.signedUrl).map((x) => x.path));
    for (const path of list) {
      if (there.has(path)) continue;
      const bytes = await srcBytes(`full/pn-lore/${path}`);
      if (bytes) p.files.push({ bucket: 'pn-lore', path, bytes });
    }
  }

  // Pictures of the home page windows (public bucket site-images)
  async function windowPictures(p) {
    for (const r of p.tables.find((x) => x.table === 'site_images')?.desired || []) {
      const ext = (String(r.url).match(/\.(webp|png|jpe?g)(\?|$)/i) || [0, 'webp'])[1].toLowerCase();
      await wantPublicFile(p, 'site-images', r.url, `site-images/${r.key.replace(/[^a-z0-9_-]+/gi, '-')}.${ext}`);
    }
  }

  // A picture in a public bucket that a restored row points to: uploaded again if it is gone
  async function wantPublicFile(p, bucket, url, backupPath) {
    const m = String(url || '').match(new RegExp(`/storage/v1/object/public/${bucket}/([^?#]+)`));
    if (!m || !src.zip) return;
    const res = await fetch(url, { method: 'HEAD', cache: 'no-store' }).catch(() => null);
    if (res?.ok) return;
    const bytes = await srcBytes(`full/${backupPath}`);
    if (bytes) p.files.push({ bucket, path: decodeURIComponent(m[1]), bytes });
  }

  function showPlan(p) {
    const lines = [];
    let total = 0;
    for (const tp of p.tables) {
      for (const [sign, rows] of [['+', tp.add], ['~', tp.change], ['−', tp.del]]) {
        for (const r of rows) lines.push(`${sign} ${tp.name(r)}`);
        total += rows.length;
      }
    }
    for (const f of p.files) lines.push(`+ ${t('restore.picture', { path: f.path })}`);
    total += p.files.length;
    const count = (key) => p.tables.reduce((s, tp) => s + tp[key].length, 0);
    if (!total) {
      log(t('restore.same'));
    } else {
      log(t('restore.summary', { add: count('add'), change: count('change'), del: count('del') }));
      for (const line of lines) log(line);
    }
    for (const name of p.stays) log(t('restore.stays', { name }));
    button.hidden = !total;
  }

  const hasChanges = (p) => p.files.length || p.tables.some((tp) => tp.add.length || tp.change.length || tp.del.length);

  // ---------- Writing ----------

  async function applyPlan(p) {
    // a copy of what gets replaced: open it here to put it back
    const copy = { format: 'thorntales-restore-copy', made: new Date().toISOString(), part: p.part.key,
      label: p.part.label, tables: {} };
    for (const tp of p.tables) copy.tables[tp.table] = [...tp.current.values()];
    // a deleted chapter takes its margin marks with it: keep them in the copy too
    if (p.tables.some((tp) => tp.table === 'pn_entries' && tp.del.length)) {
      try {
        copy.tables.pn_marks = await K.selectAll('pn_marks');
        copy.also = ['pn-marks'];
      } catch (e) { /* no marks table yet */ }
    }
    const stamp = new Date().toISOString().slice(0, 16).replace('T', '-').replace(':', '');
    const name = `thorntales-before-restore-${p.part.key.replace(/[^a-z0-9-]+/gi, '-')}-${stamp}.json`;
    K.saveBlob(new Blob([JSON.stringify(copy, null, 2) + '\n'], { type: 'application/json' }), name);
    log(t('restore.copy', { name }));
    log(t('restore.writing'));

    const failed = [];
    // pictures first: the rows point to them
    for (const f of p.files) {
      const { error } = await db.storage.from(f.bucket).upload(f.path, new Blob([f.bytes], { type: mime(f.path) }),
        { upsert: true, contentType: mime(f.path) });
      if (error) failed.push(`${f.path}: ${error.message}`);
    }
    for (const tp of p.tables) {
      if (tp.identity) {
        // an identity id cannot be written: an existing row is updated, a missing one gets a new id
        for (const r of tp.change) {
          const { id, ...rest } = r;
          const { error } = await db.from(tp.table).update(rest).eq('id', id);
          if (error) failed.push(`${tp.name(r)}: ${error.message}`);
        }
        for (const r of tp.add) {
          const { id, ...rest } = r;
          const { error } = await db.from(tp.table).insert(rest);
          if (error) failed.push(`${tp.name(r)}: ${error.message}`);
        }
      } else {
        await upsertRows(tp, [...tp.add, ...tp.change], failed);
      }
    }
    // deleted backwards: chapters before their volume, readers before their tag
    for (const tp of [...p.tables].reverse()) {
      for (const r of tp.del) {
        let q = db.from(tp.table).delete();
        for (const k of tp.keys) q = q.eq(k, r[k]);
        const { error } = await q;
        if (error) failed.push(`${tp.name(r)}: ${error.message}`);
      }
    }
    if (failed.length) {
      log(t('restore.failedRows', { n: failed.length }));
      for (const line of failed) log('  ' + line);
    } else {
      log(t('restore.done', { part: p.part.label }));
    }
  }

  // Rows with the same columns go together (a missing column keeps its value or default);
  // if a batch fails, its rows are tried one by one, so one bad row names itself
  async function upsertRows(tp, rows, failed) {
    const groups = new Map();
    for (const r of rows) {
      const sig = Object.keys(r).sort().join(',');
      if (!groups.has(sig)) groups.set(sig, []);
      groups.get(sig).push(r);
    }
    for (const list of groups.values()) {
      for (let i = 0; i < list.length; i += 100) {
        const chunk = list.slice(i, i + 100);
        const { error } = await db.from(tp.table).upsert(chunk, { defaultToNull: false });
        if (!error) continue;
        for (const r of chunk) {
          const { error: e } = await db.from(tp.table).upsert(r, { defaultToNull: false });
          if (e) failed.push(`${tp.name(r)}: ${e.message}`);
        }
      }
    }
  }

  // ---------- Poems and texts compared as the backup writes them ----------

  function withText(raw) {
    return new Map(PoetryData.parseTxt(raw || '').map(K.fromFile).filter((x) => x.text.trim()).map((x) => [x.id, x]));
  }
  const poemKey = (x) => [x.date || '', x.title || '', (x.tags || []).join(','), x.format || '', String(x.text || '').replace(/\s+$/, '')].join('\n');
  const trKey = (x) => [x.title || '', x.format || '', String(x.text || '').replace(/\s+$/, '')].join('\n');
  const htmlOf = (x) => (x.format === 'html' ? x.text : K.escapeHtml(x.text));
  const poemRow = (cat, x) => ({ catalog: cat, poem_id: x.id, title: x.title || '…', date: x.date || '',
    body: htmlOf(x).replace(/\s+$/, ''), tags: x.tags || [], tr: {} });

  function textKey(x) {
    const i18n = {};
    for (const [l, v] of Object.entries(x.i18n || {})) if (v && K.plain(v.html)) i18n[l] = { title: v.title || '', html: v.html || '' };
    return stable({ title: x.title || '', date: x.date || '', lang: x.lang || 'ru', html: x.html || '', tags: x.tags || [], i18n, hidden: !!x.hidden });
  }
  function textRow(section, x) {
    const tr = {};
    for (const [l, v] of Object.entries(x.i18n || {})) tr[l] = { title: v.title || '', body: v.html || '' };
    return { section, text_id: x.id, title: x.title || '…', date: x.date || '', lang: x.lang || 'ru',
      body: x.html || '', tr, tags: x.tags || [], deleted: !!x.hidden };
  }

  const mime = (path) => ({ webp: 'image/webp', png: 'image/png', jpg: 'image/jpeg', jpeg: 'image/jpeg', gif: 'image/gif' }[
    (path.match(/\.([a-z0-9]+)$/i) || [0, ''])[1].toLowerCase()] || 'application/octet-stream');
  const esc = (s) => K.escapeHtml(s);

  // ---------- Zip reading (stored, as admin.js writes it, or deflated, if packed again) ----------

  async function readZip(file) {
    const buf = new Uint8Array(await file.arrayBuffer());
    const dv = new DataView(buf.buffer, buf.byteOffset, buf.byteLength);
    let end = -1;
    for (let i = buf.length - 22; i >= Math.max(0, buf.length - 65557); i--) {
      if (dv.getUint32(i, true) === 0x06054b50) { end = i; break; }
    }
    if (end < 0) throw new Error(t('restore.badFile'));
    const count = dv.getUint16(end + 10, true);
    let at = dv.getUint32(end + 16, true);
    const utf8 = new TextDecoder();
    const entries = new Map();
    for (let n = 0; n < count; n++) {
      if (dv.getUint32(at, true) !== 0x02014b50) throw new Error(t('restore.badFile'));
      const method = dv.getUint16(at + 10, true);
      const size = dv.getUint32(at + 20, true);
      const nameLen = dv.getUint16(at + 28, true);
      const extraLen = dv.getUint16(at + 30, true);
      const commentLen = dv.getUint16(at + 32, true);
      const local = dv.getUint32(at + 42, true);
      const name = utf8.decode(buf.subarray(at + 46, at + 46 + nameLen)).replace(/\\/g, '/');
      entries.set(name, { method, size, local });
      at += 46 + nameLen + extraLen + commentLen;
    }
    async function bytes(name) {
      const e = entries.get(name);
      if (!e) return null;
      const start = e.local + 30 + dv.getUint16(e.local + 26, true) + dv.getUint16(e.local + 28, true);
      const data = buf.subarray(start, start + e.size);
      if (e.method === 0) return data;
      if (e.method === 8 && window.DecompressionStream) {
        const stream = new Blob([data]).stream().pipeThrough(new DecompressionStream('deflate-raw'));
        return new Uint8Array(await new Response(stream).arrayBuffer());
      }
      throw new Error(`${name}: zip method ${e.method}`);
    }
    return {
      names: [...entries.keys()],
      has: (name) => entries.has(name),
      bytes,
      text: async (name) => new TextDecoder().decode(await bytes(name)),
    };
  }
})();
