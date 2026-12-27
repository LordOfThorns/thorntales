/* contacts.js — the contacts page (contacts.html).

   Text: table public.site_texts, row key 'contacts' (html = Russian, tr.en.html / tr.de.html =
   translations; an empty translation shows the Russian text). No row or no Supabase = DEFAULT.
   The admin edits it on the page with RichEdit (bold, italic, HTML mode for links).
*/
(function () {
  'use strict';

  const KEY = 'contacts';
  const LANGS = ['en', 'de'];
  const t = (key, vars) => (window.I18n ? I18n.t(key, vars) : key);
  const lang = window.I18n ? I18n.lang : 'ru';
  const db = window.Auth ? Auth.client : null;

  const mail = '<a href="mailto:ranunculus.lavr@gmail.com">ranunculus.lavr@gmail.com</a>';
  const tg = '<a href="https://t.me/drazboy">@drazboy</a>';
  const DEFAULT = {
    html: `<p>Как связаться с владельцем Башни:</p><p>mail: ${mail}<br>telegram: ${tg}</p>`,
    tr: {
      en: { html: `<p>How to reach the master of the Tower:</p><p>mail: ${mail}<br>telegram: ${tg}</p>` },
      de: { html: `<p>So erreichen Sie den Herrn des Turms:</p><p>Mail: ${mail}<br>Telegram: ${tg}</p>` },
    },
  };

  const textEl = document.getElementById('contactsText');
  const toolsEl = document.getElementById('contactsTools');
  const editorEl = document.getElementById('contactsEditor');
  let row = DEFAULT;

  function render() {
    const tr = lang !== 'ru' && row.tr && row.tr[lang] && row.tr[lang].html;
    textEl.innerHTML = RichEdit.sanitize(tr || row.html);
    textEl.hidden = false;
  }

  async function load() {
    if (db) {
      try {
        const { data, error } = await db.from('site_texts').select('html, tr').eq('key', KEY).maybeSingle();
        if (error) throw error;
        if (data && data.html) row = { html: data.html, tr: data.tr || {} };
      } catch (e) { console.warn('contacts: site_texts', e.message || e); }
    }
    render();
  }

  // ---------- Admin editor ----------

  function openEditor() {
    const fields = [];
    editorEl.innerHTML = `
      <div class="contacts__field" data-l="ru"></div>
      ${LANGS.map((l) => `<p class="contacts__label">${RichEdit.esc(t('contacts.trLabel', { lang: l.toUpperCase() }))}</p>
      <div class="contacts__field" data-l="${l}"></div>`).join('')}
      <p class="contacts__err" role="alert" hidden></p>
      <div class="contacts__acts">
        <button class="btn btn--primary" type="button" data-act="save">${RichEdit.esc(t('contacts.save'))}</button>
        <button class="btn btn--ghost" type="button" data-act="cancel">${RichEdit.esc(t('contacts.cancel'))}</button>
      </div>`;
    editorEl.querySelectorAll('.contacts__field').forEach((box) => {
      const l = box.dataset.l;
      const html = l === 'ru' ? row.html : (row.tr && row.tr[l] && row.tr[l].html) || '';
      fields.push([l, RichEdit.field(box, html)]);
    });
    const err = editorEl.querySelector('.contacts__err');
    editorEl.onclick = async (e) => {
      const act = e.target.closest('[data-act]')?.dataset.act;
      if (act === 'cancel') return closeEditor();
      if (act !== 'save') return;
      const next = { key: KEY, html: '', tr: {} };
      for (const [l, f] of fields) {
        const html = f.get();
        if (l === 'ru') next.html = html;
        else if (RichEdit.plain(html).trim()) next.tr[l] = { html };
      }
      e.target.disabled = true;
      const { error } = await db.from('site_texts').upsert(next);
      e.target.disabled = false;
      if (error) { err.textContent = t('contacts.saveFailed') + error.message; err.hidden = false; return; }
      row = next;
      closeEditor();
    };
    textEl.hidden = true;
    toolsEl.hidden = true;
    editorEl.hidden = false;
  }

  function closeEditor() {
    editorEl.hidden = true;
    editorEl.innerHTML = '';
    toolsEl.hidden = !isAdmin;
    render();
  }

  let isAdmin = false;
  document.getElementById('contactsEdit').addEventListener('click', openEditor);
  if (window.Auth) {
    Auth.onChange(({ profile }) => {
      isAdmin = !!profile?.is_admin;
      if (editorEl.hidden) toolsEl.hidden = !isAdmin;
    });
  }

  render();
  load();
})();
