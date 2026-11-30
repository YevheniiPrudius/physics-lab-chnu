/* ============================================================
   СТОРІНКА ГЛОСАРІЮ
   Будує список термінів із window.LAB_GLOSSARY (js/glossary.js):
   пошук, фільтр за розділами, абетковий покажчик, формули KaTeX,
   посилання «див. також» і на моделі, де термін трапляється,
   схеми до ключових термінів (js/glossary-figs.js).
   ============================================================ */
(function () {
  'use strict';
  var G = window.LAB_GLOSSARY;
  if (!G) return;
  var $ = function (id) { return document.getElementById(id); };
  var list = $('glList'), cats = $('glCats'), letters = $('glLetters'), search = $('glSearch'), count = $('glCount'), empty = $('glEmpty');

  var FIGS = window.LAB_GLOSSARY_FIGS || {};   // схеми з js/glossary-figs.js (необов'язкові)
  function fig(id) { var F = FIGS[id]; return F && F.ref ? FIGS[F.ref] : F; }   // ref — та сама схема в кількох статтях
  var byId = {};
  G.terms.forEach(function (t) { byId[t.id] = t; });
  var catName = {};
  G.cats.forEach(function (c) { catName[c.id] = c.t; });
  var collator = new Intl.Collator('uk', { sensitivity: 'base' });
  var isLat = function (t) { return /^[A-Za-z]/.test(t.term); };
  var terms = G.terms.slice().sort(function (a, b) { return (isLat(a) - isLat(b)) || collator.compare(a.term, b.term); });

  function esc(s) { return String(s).replace(/[&<>"]/g, function (c) { return { '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]; }); }
  /* x_i, x_{ij}, x^2, x^{1/2}, k_BT → індекси. Текст спершу екранується. */
  function fmt(s) {
    return esc(s)
      .replace(/k_B(?=T|\b)/g, 'k<sub>B</sub>')
      .replace(/\^\{([^{}]*)\}/g, '<sup>$1</sup>')
      .replace(/_\{([^{}]*)\}/g, '<sub>$1</sub>')
      .replace(/\^([A-Za-z0-9α-ωΑ-Ω−+]+)/g, '<sup>$1</sup>')
      .replace(/_([A-Za-z0-9α-ωΑ-Ω]+)/g, '<sub>$1</sub>')
      .replace(/([A-Za-zα-ω])̃/g, '<span class="gl-tl">$1</span>')
      .replace(/([A-Za-zα-ω])̄/g, '<span class="gl-br">$1</span>');  // D̃, R̄: комбіновані знаки в Inter зсуваються — малюємо самі
  }
  // терміни з латинської літери (SKMF, XY-модель) — окрема група A–Z у кінці, щоб латинські S і X не змішувалися з кирилицею
  function firstLetter(t) { var c = t.term.charAt(0); return /[A-Za-z]/.test(c) ? 'A–Z' : c.toLocaleUpperCase('uk'); }
  function modelLink(n) {
    var m = G.models[n];
    return m ? '<a class="gl-chip gl-chip-model" href="' + m.href + '" title="' + esc(m.t) + '"><b>' + n + '</b> ' + esc(m.t) + '</a>' : '';
  }

  /* ---------- розмітка всіх термінів (один раз) ---------- */
  var html = '', lastL = '';
  terms.forEach(function (t) {
    var L = firstLetter(t);
    if (L !== lastL) { html += '<h2 class="gl-letter" id="letter-' + L + '" data-letter="' + L + '">' + L + '</h2>'; lastL = L; }
    html += '<article class="gl-entry" id="' + t.id + '" data-cat="' + t.cat + '" data-letter="' + L + '">' +
      '<header class="gl-head"><h3>' + esc(t.term) + '</h3>' +
      (t.en ? '<span class="gl-en">' + fmt(t.en) + '</span>' : '') +
      '<span class="gl-cat">' + esc(catName[t.cat] || '') + '</span>' +
      '<a class="gl-anchor" href="#' + t.id + '" aria-label="Посилання на термін">#</a></header>' +
      '<p class="gl-short">' + fmt(t.short) + '</p>' +
      (t.tex ? '<div class="gl-formula" data-tex="' + esc(t.tex) + '"></div>' : '') +
      (fig(t.id) ? '<figure class="gl-fig">' + fig(t.id).svg + '<figcaption>' + fmt(fig(t.id).cap) + '</figcaption></figure>' : '') +
      (t.body || []).map(function (p) { return '<p class="gl-text">' + fmt(p) + '</p>'; }).join('') +
      ((t.see && t.see.length) ? '<div class="gl-row"><span class="gl-row-label">Див. також</span>' +
        t.see.map(function (id) { var s = byId[id]; return s ? '<a class="gl-chip" href="#' + id + '">' + esc(s.term) + '</a>' : ''; }).join('') + '</div>' : '') +
      ((t.models && t.models.length) ? '<div class="gl-row"><span class="gl-row-label">У моделях</span>' + t.models.map(modelLink).join('') + '</div>' : '') +
      '</article>';
  });
  list.innerHTML = html;

  /* ---------- формули ---------- */
  function renderTex() {
    if (!window.katex) return;
    list.querySelectorAll('.gl-formula[data-tex]').forEach(function (el) {
      try { katex.render(el.getAttribute('data-tex'), el, { throwOnError: false, displayMode: true }); } catch (_) { el.textContent = el.getAttribute('data-tex'); }
    });
  }
  renderTex();

  /* ---------- розділи ---------- */
  var activeCat = 'all';
  cats.innerHTML = [{ id: 'all', t: 'Усі' }].concat(G.cats).map(function (c) {
    return '<button type="button" role="tab" data-cat="' + c.id + '" class="' + (c.id === 'all' ? 'active' : '') + '">' + esc(c.t) + '</button>';
  }).join('');
  cats.addEventListener('click', function (e) {
    var b = e.target.closest('button'); if (!b) return;
    activeCat = b.dataset.cat;
    cats.querySelectorAll('button').forEach(function (x) { x.classList.toggle('active', x === b); });
    apply();
  });

  /* ---------- абетка ---------- */
  var allLetters = [];
  terms.forEach(function (t) { var L = firstLetter(t); if (allLetters.indexOf(L) < 0) allLetters.push(L); });
  letters.innerHTML = allLetters.map(function (L) { return '<a href="#letter-' + L + '" data-letter="' + L + '">' + L + '</a>'; }).join('');

  /* ---------- пошук і фільтр ---------- */
  function norm(s) { return String(s).toLowerCase().replace(/[’ʼ`]/g, "'").replace(/ё/g, 'е'); }
  var hay = {};
  terms.forEach(function (t) { hay[t.id] = norm([t.term, t.en, t.short].concat(t.body || []).join(' ')); });
  function apply() {
    var q = norm(search.value.trim()), words = q ? q.split(/\s+/) : [];
    var shown = 0, visLetters = {};
    list.querySelectorAll('.gl-entry').forEach(function (el) {
      var t = byId[el.id];
      var ok = (activeCat === 'all' || t.cat === activeCat) && words.every(function (w) { return hay[t.id].indexOf(w) >= 0; });
      // збіг у назві терміна піднімаємо вгору не перестановкою, а підсвіткою
      el.hidden = !ok;
      el.classList.toggle('gl-hit', ok && words.length > 0 && words.every(function (w) { return norm(t.term + ' ' + (t.en || '')).indexOf(w) >= 0; }));
      if (ok) { shown++; visLetters[el.dataset.letter] = 1; }
    });
    list.querySelectorAll('.gl-letter').forEach(function (h) { h.hidden = !visLetters[h.dataset.letter]; });
    letters.querySelectorAll('a').forEach(function (a) { a.classList.toggle('off', !visLetters[a.dataset.letter]); });
    empty.hidden = shown > 0;
    count.textContent = (words.length || activeCat !== 'all') ? 'Знайдено: ' + shown : '';
  }
  search.addEventListener('input', apply);
  apply();

  /* ---------- перехід за посиланням на термін (#id): показати, навіть якщо фільтр його ховає ---------- */
  function reveal() {
    var id = decodeURIComponent(location.hash.slice(1)); if (!id || !byId[id]) return;
    var el = $(id);
    if (el.hidden) {
      search.value = ''; activeCat = 'all';
      cats.querySelectorAll('button').forEach(function (x) { x.classList.toggle('active', x.dataset.cat === 'all'); });
      apply();
    }
    list.querySelectorAll('.gl-entry.gl-target').forEach(function (x) { x.classList.remove('gl-target'); });
    el.classList.add('gl-target');
    requestAnimationFrame(function () { scrollToEl(el); });
  }
  /* відступ згори = висота шапки сайту + (якщо прилипає) панелі пошуку, щоб заголовок не ховався під ними */
  function topOffset() {
    var nav = document.querySelector('.navbar'), tools = $('glTools');
    var h = nav ? nav.getBoundingClientRect().height : 0;
    if (tools && getComputedStyle(tools).position === 'sticky') h += tools.getBoundingClientRect().height;
    return h + 14;
  }
  function scrollToEl(el) { window.scrollTo({ top: el.getBoundingClientRect().top + window.pageYOffset - topOffset(), behavior: 'instant' }); }
  letters.addEventListener('click', function (e) {
    var a = e.target.closest('a'); if (!a) return;
    var h = document.getElementById('letter-' + a.dataset.letter); if (!h || h.hidden) return;
    e.preventDefault(); scrollToEl(h);
  });
  window.addEventListener('hashchange', reveal);
  reveal();
  /* ---------- телефон: коротша підказка в пошуку, кнопка «до пошуку», збільшення схем ---------- */
  var narrow = window.matchMedia('(max-width: 700px)');
  function ph() { search.placeholder = narrow.matches ? 'Пошук: укр. або англ.' : 'Знайти термін — українською або англійською'; }
  ph(); if (narrow.addEventListener) narrow.addEventListener('change', ph);

  var fab = document.createElement('button');
  fab.type = 'button'; fab.className = 'gl-fab'; fab.setAttribute('aria-label', 'До пошуку й абетки');
  fab.innerHTML = '<svg viewBox="0 0 24 24" aria-hidden="true"><circle cx="11" cy="11" r="6.5"/><path d="M20 20l-4.2-4.2"/></svg><span>Пошук · А–Я</span>';
  document.body.appendChild(fab);
  var tools = $('glTools');
  fab.addEventListener('click', function () {
    window.scrollTo({ top: tools.getBoundingClientRect().top + window.pageYOffset - 80, behavior: 'smooth' });
    setTimeout(function () { search.focus({ preventScroll: true }); }, 450);
  });
  var fabT = 0;
  window.addEventListener('scroll', function () {
    if (fabT) return;
    fabT = requestAnimationFrame(function () { fabT = 0; fab.classList.toggle('show', tools.getBoundingClientRect().bottom < 0); });
  }, { passive: true });

  // на вузькому екрані схема дрібна: дотик відкриває її на весь екран (можна ще й збільшити пальцями)
  var zoom = document.createElement('div'); zoom.className = 'gl-zoom'; zoom.hidden = true;
  zoom.innerHTML = '<button type="button" class="gl-zoom-x" aria-label="Закрити">×</button><div class="gl-zoom-in"></div>';
  document.body.appendChild(zoom);
  list.addEventListener('click', function (e) {
    var fig = e.target.closest('.gl-fig'); if (!fig || !narrow.matches) return;
    zoom.querySelector('.gl-zoom-in').innerHTML = fig.querySelector('svg').outerHTML;
    zoom.hidden = false; document.documentElement.style.overflow = 'hidden';
  });
  function unzoom() { zoom.hidden = true; document.documentElement.style.overflow = ''; }
  zoom.addEventListener('click', function (e) { if (e.target === zoom || e.target.closest('.gl-zoom-x')) unzoom(); });
  document.addEventListener('keydown', function (e) { if (e.key === 'Escape' && !zoom.hidden) unzoom(); });
})();
