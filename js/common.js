/* ============================================================
   Спільний код сторінок моделей віртуальної лабораторії.
   Підключається ПІСЛЯ файлу самої моделі.

   Робить три речі:
     1) кнопка «нагору» в правому нижньому куті;
     2) параметри досліду в адресному рядку — посилання, яке
        відкриває модель із тими самими значеннями повзунків;
     3) терміни глосарію в документації (наприкінці файлу).

   Якщо в адресі немає параметрів, пункт 2 не змінює нічого.
   ============================================================ */
(function () {
  'use strict';

  /* ---------- 1. Кнопка «нагору» ---------- */
  function toTop() {
    if (document.querySelector('.to-top')) return;
    var btn = document.createElement('button');
    btn.type = 'button';
    btn.className = 'to-top';
    btn.setAttribute('aria-label', 'Нагору');
    btn.innerHTML = '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 19V5"/><path d="M5 12l7-7 7 7"/></svg>';
    document.body.appendChild(btn);
    btn.addEventListener('click', function () {
      window.scrollTo({ top: 0, behavior: 'smooth' });
    });
    var upd = function () { btn.classList.toggle('show', window.scrollY > 700); };
    window.addEventListener('scroll', upd, { passive: true });
    upd();
  }

  /* ---------- 2. Параметри досліду в адресі ---------- */

  /* Поля, які зберігаються: усі повзунки, числові поля, прапорці
     та списки, що мають власний id. Кнопки й поля для файлів — ні. */
  function fields() {
    var skip = { button: 1, submit: 1, reset: 1, file: 1, image: 1 };
    return Array.prototype.filter.call(
      document.querySelectorAll('input[id], select[id]'),
      function (el) { return !skip[el.type]; }
    );
  }

  function valueOf(el) {
    return el.type === 'checkbox' ? (el.checked ? '1' : '0') : el.value;
  }

  /* Користувацькі випадні списки (div.custom-select зі своїми
     _labGet/_labSet) не є input/select, тож зберігаються окремо.
     Ключ — порядковий номер списку в документі: однакові HTML і js
     дають однаковий порядок, тож посилання відтворюється точно. */
  function ddRoots() {
    return Array.prototype.filter.call(
      document.querySelectorAll('.custom-select'),
      function (el) { return el._labGet && el._labSet; }
    );
  }

  /* Збирає посилання на поточний стан усіх полів. */
  function currentLink() {
    var q = new URLSearchParams();
    fields().forEach(function (el) { q.set(el.id, valueOf(el)); });
    ddRoots().forEach(function (el, i) { q.set('dd' + i, el._labGet()); });
    return location.origin + location.pathname + '?' + q.toString();
  }

  /* Підставляє значення з адреси і повідомляє моделі,
     що поля змінилися — так само, якби їх рухав користувач. */
  function applyFromURL() {
    var q = new URLSearchParams(location.search);
    if (!Array.from(q.keys()).length) return 0;

    /* Спершу розставляємо всі значення, і тільки потім повідомляємо
       модель — інакше кожне поле окремо перезапускало б розрахунок. */
    var changed = [];
    fields().forEach(function (el) {
      if (!q.has(el.id)) return;
      var v = q.get(el.id);
      if (valueOf(el) === v) return;
      if (el.type === 'checkbox') el.checked = (v === '1');
      else el.value = v;
      /* Якщо браузер відкинув значення (поза межами повзунка або
         не кратне його кроку), поле лишиться старим — пропускаємо. */
      if (valueOf(el) !== v) return;
      changed.push(el);
    });

    changed.forEach(function (el) {
      if (el.disabled) return;          /* вимкнене поле лишаємо просто заповненим */
      el.dispatchEvent(new Event('input',  { bubbles: true }));
      el.dispatchEvent(new Event('change', { bubbles: true }));
    });

    /* Випадні списки — після полів: їхні обробники (зміна режиму,
       алгоритму, взаємодії) перечитують уже підставлені повзунки. */
    var applied = 0;
    ddRoots().forEach(function (el, i) {
      var k = 'dd' + i;
      if (!q.has(k)) return;
      try {
        if (el._labGet() !== q.get(k)) { el._labSet(q.get(k)); applied++; }
      } catch (e) {}
    });

    /* Другий прохід по полях: обробник одного поля міг переписати
       інше (наприклад, вибір режиму підставляє типову тривалість). */
    fields().forEach(function (el) {
      if (!q.has(el.id) || el.disabled) return;
      var v = q.get(el.id);
      if (valueOf(el) === v) return;
      if (el.type === 'checkbox') el.checked = (v === '1'); else el.value = v;
      if (valueOf(el) !== v) return;
      el.dispatchEvent(new Event('input',  { bubbles: true }));
      el.dispatchEvent(new Event('change', { bubbles: true }));
      applied++;
    });
    return changed.length + applied;
  }


  /* ---------- 3. Межі повзунків ---------- */
  /* Під доріжкою дрібним шрифтом показуємо, від чого й до чого
     її можна рухати. Робимо це лише там, де повзунок зберігає саме
     те число, що видно на екрані. У частині моделей повзунок зберігає
     номер у списку значень — там межі «0 … 5» лише заплутали б. */
  function sliderRanges() {
    document.querySelectorAll('.slider-block').forEach(function (block) {
      var inp = block.querySelector('input[type="range"]');
      var val = block.querySelector('.value');
      if (!inp || !val || block.querySelector('.slider-range')) return;
      if (inp.min === '' || inp.max === '') return;

      /* Модель може сама задати підписи меж (data-lo / data-hi) — для повзунків,
         що зберігають номер у списку значень або логарифм. */
      var lo0 = inp.getAttribute('data-lo'), hi0 = inp.getAttribute('data-hi');
      if (lo0 === null || hi0 === null) {
        /* Інакше підписуємо межі, лише якщо показане число дорівнює значенню
           повзунка (а не просто містить його цифру: «128» при значенні 2). */
        var shown = val.textContent.replace(/\s|\u00a0/g, '');
        var m = shown.match(/-?\d+(\.\d+)?/);
        if (!m || Math.abs(parseFloat(m[0]) - parseFloat(inp.value)) > 1e-9) return;
        lo0 = inp.min; hi0 = inp.max;
      }

      var row = document.createElement('div');
      row.className = 'slider-range';
      var lo = document.createElement('span'), hi = document.createElement('span');
      lo.textContent = lo0;
      hi.textContent = hi0;
      row.appendChild(lo); row.appendChild(hi);
      inp.insertAdjacentElement('afterend', row);
    });
  }

  /* ---------- Кнопка «Посилання» поруч із кнопкою CSV ---------- */
  function copy(text) {
    if (navigator.clipboard && window.isSecureContext) {
      return navigator.clipboard.writeText(text);
    }
    return new Promise(function (resolve, reject) {
      var ta = document.createElement('textarea');
      ta.value = text;
      ta.setAttribute('readonly', '');
      ta.style.position = 'fixed';
      ta.style.opacity = '0';
      document.body.appendChild(ta);
      ta.select();
      var ok = false;
      try { ok = document.execCommand('copy'); } catch (e) { ok = false; }
      document.body.removeChild(ta);
      ok ? resolve() : reject();
    });
  }

  /* ---------- PNG по контуру вмісту ----------
     labCropPNG(canvas[, margin]) — dataURL, обрізаний до прямокутника, де пікселі
     відрізняються від кольору тла (лівий верхній піксель), з невеликим полем. */
  window.labCropPNG = function (canvas, margin) {
    try {
      var W = canvas.width, H = canvas.height;
      if (!W || !H) return canvas.toDataURL();
      var d = canvas.getContext('2d').getImageData(0, 0, W, H).data;
      var bg = [d[0], d[1], d[2]], bgA = d[3], tol = 6;
      var transparentBg = bgA < 16; // WebGL-полотна можуть мати прозоре тло
      var minX = W, minY = H, maxX = -1, maxY = -1, i, x, y, fg;
      for (y = 0; y < H; y++) for (x = 0; x < W; x++) {
        i = 4 * (y * W + x);
        fg = transparentBg
          ? d[i + 3] >= 16
          : (Math.abs(d[i] - bg[0]) > tol || Math.abs(d[i + 1] - bg[1]) > tol || Math.abs(d[i + 2] - bg[2]) > tol);
        if (fg) {
          if (x < minX) minX = x; if (x > maxX) maxX = x;
          if (y < minY) minY = y; if (y > maxY) maxY = y;
        }
      }
      if (maxX < 0) return canvas.toDataURL();
      var m = margin == null ? Math.round(Math.min(W, H) * 0.02) + 4 : margin;
      minX = Math.max(0, minX - m); minY = Math.max(0, minY - m);
      maxX = Math.min(W - 1, maxX + m); maxY = Math.min(H - 1, maxY + m);
      var out = document.createElement('canvas');
      out.width = maxX - minX + 1; out.height = maxY - minY + 1;
      var octx = out.getContext('2d');
      octx.fillStyle = transparentBg ? '#ffffff' : 'rgb(' + bg[0] + ',' + bg[1] + ',' + bg[2] + ')';
      octx.fillRect(0, 0, out.width, out.height);
      octx.drawImage(canvas, minX, minY, out.width, out.height, 0, 0, out.width, out.height);
      return out.toDataURL();
    } catch (e) { return canvas.toDataURL(); }
  };

  /* ---------- Знімок без службових підписів ----------
     labExportShot(canvas, redrawFn): на час кадру вмикає window.LAB_EXPORT
     (малювальні функції пропускають примітки, підказки і статусні рядки),
     перемальовує, обрізає по контуру і повертає все як було. */
  window.labExportShot = function (canvas, redrawFn) {
    window.LAB_EXPORT = true;
    try {
      if (redrawFn) redrawFn();
      return window.labCropPNG ? labCropPNG(canvas) : canvas.toDataURL();
    } finally {
      window.LAB_EXPORT = false;
      try { if (redrawFn) redrawFn(); } catch (e) {}
    }
  };

  /* ---------- Червоний спливник-попередження (стиль rv-toast) ----------
     labToast(кнопка, текст[, мс]) — коротке повідомлення під елементом. */
  var toastEl = null, toastTimer = null, toastStyleDone = false;
  function ensureToastStyle() {
    if (toastStyleDone) return;
    toastStyleDone = true;
    var st = document.createElement('style');
    st.textContent = '.lab-toast{position:absolute;z-index:1001;padding:8px 12px;background:#fff;border:1px solid #d70015;border-radius:8px;box-shadow:0 8px 24px rgba(215,0,21,.16);font-family:var(--font-numeric,ui-monospace,Menlo,monospace);font-size:12px;color:#d70015;white-space:nowrap;pointer-events:none;opacity:0;transform:translateY(-4px);transition:opacity .15s ease,transform .15s ease}.lab-toast.lab-show{opacity:1;transform:none}';
    document.head.appendChild(st);
  }
  window.labToast = function (anchor, text, ms) {
    ensureToastStyle();
    if (toastEl) { toastEl.remove(); toastEl = null; }
    clearTimeout(toastTimer);
    var el = document.createElement('div');
    el.className = 'lab-toast';
    el.setAttribute('role', 'status');
    el.textContent = text;
    document.body.appendChild(el);
    var r = anchor.getBoundingClientRect();
    var left = Math.max(8, Math.min(window.innerWidth - el.offsetWidth - 8, r.left));
    el.style.left = (left + window.scrollX) + 'px';
    el.style.top = (r.bottom + 6 + window.scrollY) + 'px';
    toastEl = el;
    requestAnimationFrame(function () { el.classList.add('lab-show'); });
    toastTimer = setTimeout(function () {
      el.classList.remove('lab-show');
      setTimeout(function () { el.remove(); if (toastEl === el) toastEl = null; }, 200);
    }, ms || 1800);
  };

  function shareButton() {
    var csv = document.getElementById('csvBtn');
    if (!csv || document.getElementById('shareBtn')) return;
    var btn = document.createElement('button');
    btn.type = 'button';
    btn.id = 'shareBtn';
    btn.textContent = '↗ Посилання на цей дослід';
    btn.title = 'Скопіювати посилання на цей дослід із поточними значеннями параметрів';
    csv.insertAdjacentElement('afterend', btn);

    /* Напис повертаємо до фіксованого оригіналу, а не до запам'ятованого на момент
       кліку: інакше другий швидкий клік «запам'ятовує» вже «Скопійовано» і кнопка
       застрягає в ньому назавжди. Попередній таймер скасовуємо. */
    var LABEL = btn.textContent;
    var revert = null;
    btn.addEventListener('click', function () {
      copy(currentLink()).then(
        function () { btn.textContent = '✓ Скопійовано'; },
        function () { btn.textContent = '✗ Не вдалося'; }
      ).then(function () {
        clearTimeout(revert);
        revert = setTimeout(function () { btn.textContent = LABEL; }, 1800);
      });
    });
  }

  /* ---------- Запуск ---------- */
  function init() {
    try { toTop(); } catch (e) {}
    try { shareButton(); } catch (e) {}
    /* Параметри підставляємо після того, як модель себе налаштувала. */
    setTimeout(function () {
      try { applyFromURL(); } catch (e) {}
      try { sliderRanges(); } catch (e) {}
    }, 0);
  }

  if (document.readyState === 'complete') init();
  else window.addEventListener('load', init);
})();

/* ============================================================
   3. Терміни глосарію в документації моделі.
   Перше входження кожного терміна в тексті документації ледь
   помітно підкреслюється; наведення показує коротке визначення,
   клік відкриває повну статтю в бічній панелі поверх сторінки —
   симуляція й місце в документації лишаються (Ctrl/⌘-клік — глосарій у новій вкладці).
   Словник — js/glossary.js, той самий, що й для glossary.html.
   Заголовки, формули, посилання й розділ «Джерела» не чіпаються.
   ============================================================ */
(function () {
  'use strict';
  var me = document.currentScript && document.currentScript.src;
  if (!me) return;
  var ROOT = me.replace(/js\/common\.js(\?.*)?$/, '');

  function ready(fn) { if (document.readyState === 'complete') fn(); else window.addEventListener('load', fn); }

  ready(function () {
    var docs = document.querySelector('.docs-content');
    if (!docs) return;
    var s = document.createElement('script');
    s.src = ROOT + 'js/glossary.js?v=20261122b';
    s.onload = function () { try { link(docs); } catch (e) { if (window.console) console.warn('glossary', e); } };
    document.head.appendChild(s);
  });

  function currentModel(G) {
    var file = location.pathname.split('/').pop();
    for (var n in G.models) if (G.models[n].href.split('/').pop() === file) return n;
    return null;
  }

  var SKIP_SEL = 'h1,h2,h3,h4,a,code,pre,button,sub,sup,.formula-block,.katex,[data-tex],#sec-refs,.ref-list,.docs-toc,.gl-term';

  function link(docs) {
    var G = window.LAB_GLOSSARY; if (!G) return;
    var model = currentModel(G);
    var terms = [];
    G.terms.forEach(function (t) {
      if (model && ((t.home || []).indexOf(model) >= 0 || (t.skip || []).indexOf(model) >= 0)) return;
      // старі браузери без lookbehind / \p{L} кидають SyntaxError — тоді шаблон просто пропускаємо
      var rx = [];
      (t.match || []).forEach(function (p) {
        try { rx.push(new RegExp('(?<!\\p{L})(?:' + p.replace(/@/g, '\\p{L}*') + ')(?!\\p{L})', 'iu')); } catch (e) {}
      });
      if (rx.length) terms.push({ t: t, rx: rx, done: false });
    });
    if (!terms.length) return;

    var walker = document.createTreeWalker(docs, NodeFilter.SHOW_TEXT, {
      acceptNode: function (n) {
        if (!n.nodeValue || n.nodeValue.length < 3) return NodeFilter.FILTER_REJECT;
        var p = n.parentElement;
        return p && !p.closest(SKIP_SEL) ? NodeFilter.FILTER_ACCEPT : NodeFilter.FILTER_REJECT;
      }
    });
    var nodes = []; while (walker.nextNode()) nodes.push(walker.currentNode);

    nodes.forEach(function (node) {
      var guard = 0;
      while (node && guard++ < 40) {
        var text = node.nodeValue, best = null;
        terms.forEach(function (it) {
          if (it.done) return;
          it.rx.forEach(function (r) {
            var m = r.exec(text);
            if (m && (!best || m.index < best.i || (m.index === best.i && m[0].length > best.len))) best = { i: m.index, len: m[0].length, it: it };
          });
        });
        if (!best) break;
        best.it.done = true;
        var mid = node.splitText(best.i), rest = mid.splitText(best.len);
        var a = document.createElement('a');
        a.className = 'gl-term';
        a.href = ROOT + 'glossary.html#' + best.it.t.id;
        a.target = '_blank'; a.rel = 'noopener';
        a.dataset.gl = best.it.t.id;
        a.textContent = mid.nodeValue;
        mid.parentNode.replaceChild(a, mid);
        node = rest;
      }
    });
    tooltip(G);
  }

  /* ---------- спливне визначення ---------- */
  function tooltip(G) {
    var byId = {}; G.terms.forEach(function (t) { byId[t.id] = t; });
    var st = document.createElement('style');
    st.textContent =
      // !important — стилі посилань у CSS моделей (.docs-content a { color: accent }) не мають перефарбовувати терміни
      'a.gl-term,.docs-content a.gl-term{color:inherit!important;text-decoration:none!important;border-bottom:1px dotted rgba(0,102,204,.6)!important;cursor:help;transition:background .15s}' +
      'a.gl-term:hover,a.gl-term.gl-on,.docs-content a.gl-term:hover{color:inherit!important;background:rgba(0,102,204,.07);border-bottom:1px solid rgba(0,102,204,.6)!important}' +
      '.gl-tip{position:fixed;z-index:9999;max-width:340px;background:#fff;border:1px solid rgba(0,0,0,.08);border-radius:14px;' +
      'box-shadow:0 12px 34px rgba(0,0,0,.14);padding:13px 15px 11px;font:13px/1.55 Inter,-apple-system,system-ui,sans-serif;color:#1d1d1f;' +
      'opacity:0;transform:translateY(4px);transition:opacity .14s,transform .14s;pointer-events:none}' +
      '.gl-tip.show{opacity:1;transform:none;pointer-events:auto}' +
      '.gl-tip b{display:block;font:500 15px/1.3 Newsreader,Georgia,serif;margin-bottom:2px}' +
      '.gl-tip i{display:block;font:italic 12px Newsreader,Georgia,serif;color:#86868b;margin-bottom:6px}' +
      '.gl-tip p{margin:0 0 8px;color:#3a3a3c}' +
      '.gl-tip a{font-size:12px;font-weight:500;color:#0066cc;text-decoration:none}' +
      '.gl-tip a:hover{text-decoration:underline}' +
      ".gl-tl,.gl-br{position:relative;display:inline-block}.gl-tl::after{content:'~';position:absolute;left:0;right:0;top:-.4em;text-align:center;font-size:.78em;line-height:1}.gl-br::after{content:'';position:absolute;left:.08em;right:.08em;top:.02em;border-top:1px solid currentColor}";
    document.head.appendChild(st);
    var tip = document.createElement('div'); tip.className = 'gl-tip'; tip.setAttribute('role', 'tooltip');
    document.body.appendChild(tip);
    var hideT = null, cur = null;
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
    function show(a) {
      var t = byId[a.dataset.gl]; if (!t) return;
      clearTimeout(hideT);
      if (cur && cur !== a) cur.classList.remove('gl-on');
      cur = a; a.classList.add('gl-on');
      tip.innerHTML = '<b>' + esc(t.term) + '</b>' + (t.en ? '<i>' + fmt(t.en) + '</i>' : '') + '<p>' + fmt(t.short) + '</p>' +
        '<a href="' + esc(a.href) + '" data-gl-open="' + esc(t.id) + '">Детальніше →</a>';
      var r = a.getBoundingClientRect(), w = Math.min(340, window.innerWidth - 24);
      tip.style.maxWidth = w + 'px';
      tip.classList.add('show');
      var th = tip.offsetHeight, tw = tip.offsetWidth;
      var left = Math.max(12, Math.min(r.left, window.innerWidth - tw - 12));
      var top = r.bottom + 8; if (top + th > window.innerHeight - 8) top = Math.max(8, r.top - th - 8);
      tip.style.left = left + 'px'; tip.style.top = top + 'px';
    }
    function hide(delay) {
      clearTimeout(hideT);
      hideT = setTimeout(function () { tip.classList.remove('show'); if (cur) cur.classList.remove('gl-on'); cur = null; }, delay || 0);
    }
    var touchUI = window.matchMedia ? window.matchMedia('(hover: none)') : { matches: false };
    document.addEventListener('mouseover', function (e) {
      // на сенсорних екранах дотик теж породжує mouseover — тоді підказкою керує лише click нижче
      if (touchUI.matches) return;
      var a = e.target.closest && e.target.closest('.gl-term');
      if (a) show(a); else if (!tip.contains(e.target) && cur) hide(160);
    });
    tip.addEventListener('mouseenter', function () { clearTimeout(hideT); });
    tip.addEventListener('mouseleave', function () { hide(160); });
    // на сенсорному екрані перший дотик показує визначення, перехід — через посилання в ньому
    document.addEventListener('click', function (e) {
      if (e.ctrlKey || e.metaKey || e.shiftKey || e.button === 1) return;   // свідомо в новій вкладці — як звичайне посилання
      var open = e.target.closest && e.target.closest('[data-gl-open]');
      if (open) { e.preventDefault(); hide(0); panel.open(open.getAttribute('data-gl-open'), cur || open); return; }
      var a = e.target.closest && e.target.closest('.gl-term');
      if (a && touchUI.matches && cur !== a) { e.preventDefault(); show(a); return; }
      if (a) { e.preventDefault(); hide(0); panel.open(a.dataset.gl, a); return; }
      if (!tip.contains(e.target)) hide(0);
    });
    window.addEventListener('scroll', function () { if (cur) hide(0); }, { passive: true });
    // клавіатура: Tab на терміні показує визначення
    document.addEventListener('focusin', function (e) {
      if (touchUI.matches || Date.now() < quietUntil) return;   // дотик теж фокусує посилання; після закриття панелі фокус повертається без підказки
      var a = e.target.closest && e.target.closest('.gl-term');
      if (a) show(a); else if (cur && !tip.contains(e.target)) hide(0);
    });
    document.addEventListener('keydown', function (e) {
      if (e.key !== 'Escape') return;
      var z = document.querySelector('.gl-pz:not([hidden])');
      if (z) z.hidden = true; else if (panel.isOpen()) panel.close(); else if (cur) hide(0);
    });
    var quietUntil = 0;
    var panel = makePanel(G, byId, esc, fmt, function () { quietUntil = Date.now() + 400; });
  }

  /* ---------- повна стаття глосарія в бічній панелі — без переходу зі сторінки моделі ----------
     Симуляція й місце в документації лишаються як були. Схеми (js/glossary-figs.js)
     довантажуються лише при першому відкритті панелі. */
  function makePanel(G, byId, esc, fmt, quiet) {
    var catName = {}; G.cats.forEach(function (c) { catName[c.id] = c.t; });
    var st = document.createElement('style');
    st.textContent =
      '.gl-pan-bg{position:fixed;inset:0;z-index:9997;background:rgba(0,0,0,.18);opacity:0;transition:opacity .2s;pointer-events:none}' +
      '.gl-pan-bg.show{opacity:1;pointer-events:auto}' +
      '.gl-pan{position:fixed;top:0;right:0;bottom:0;z-index:9998;width:min(480px,100vw);background:#fff;box-shadow:-12px 0 40px rgba(0,0,0,.14);' +
      'transform:translateX(104%);transition:transform .26s cubic-bezier(.16,1,.3,1);display:flex;flex-direction:column;' +
      'font:15px/1.65 Inter,-apple-system,system-ui,sans-serif;color:#1d1d1f}' +
      '.gl-pan.show{transform:none}' +
      '.gl-pan-bar{display:flex;align-items:center;gap:8px;padding:12px 14px 10px 20px;border-bottom:1px solid #e8e8ed;flex-shrink:0}' +
      '.gl-pan-bar span{flex:1;min-width:0;white-space:nowrap;overflow:hidden;text-overflow:ellipsis;font-size:10.5px;letter-spacing:.12em;text-transform:uppercase;color:#86868b}' +
      '.gl-pan-bar button{border:0;background:#f5f5f7;color:#1d1d1f;width:34px;height:34px;border-radius:50%;font-size:18px;line-height:1;cursor:pointer}' +
      '.gl-pan-bar button:hover{background:#ebebef}.gl-pan-bar button[hidden]{display:none}' +
      '.gl-pan-body{overflow-y:auto;overscroll-behavior:contain;padding:18px 22px 28px;-webkit-overflow-scrolling:touch}' +
      '.gl-pan h2{font:500 26px/1.2 Newsreader,Georgia,serif;margin:0 0 2px;letter-spacing:-.01em}' +
      '.gl-pan .gl-p-en{font:italic 14px Newsreader,Georgia,serif;color:#86868b;margin-bottom:12px}' +
      '.gl-pan .gl-p-short{font-size:16px;margin:0 0 12px}' +
      '.gl-pan .gl-p-text{color:#6e6e73;margin:0 0 10px}' +
      '.gl-pan .gl-p-tex{background:#f5f5f7;border-radius:12px;padding:10px 12px;margin:0 0 14px;overflow-x:auto;font-size:14px}' +
      '.gl-pan .gl-p-tex .katex-display{margin:0}' +
      '.gl-pan figure{margin:0 0 14px;padding:10px 8px 8px;border:1px solid #e8e8ed;border-radius:12px}' +
      '.gl-pan figure svg{display:block;width:100%;height:auto}' +
      '.gl-pan figcaption{font-size:12.5px;line-height:1.5;color:#6e6e73;margin:6px 4px 0}' +
      '.gl-pan .gl-p-see{display:flex;flex-wrap:wrap;gap:6px;margin:14px 0 4px}' +
      '.gl-pan .gl-p-see b{width:100%;font-size:10.5px;font-weight:400;letter-spacing:.12em;text-transform:uppercase;color:#86868b}' +
      '.gl-pan .gl-p-see button{border:0;border-radius:980px;background:rgba(0,102,204,.07);color:#0066cc;font:500 12.5px Inter,system-ui,sans-serif;padding:6px 11px;cursor:pointer}' +
      '.gl-pan .gl-p-see button:hover{background:rgba(0,102,204,.14)}' +
      '.gl-pan .gl-p-full{display:inline-block;margin-top:16px;font-size:13px;font-weight:500;color:#0066cc;text-decoration:none}' +
      '.gl-pan .gl-p-full:hover{text-decoration:underline}' +
      '.gl-pz{position:fixed;inset:0;z-index:10000;background:#fff;overflow:auto;display:flex;align-items:center}.gl-pz[hidden]{display:none}' +
      '.gl-pz>div{min-width:640px;padding:56px 20px 24px;margin:auto}.gl-pz svg{display:block;width:100%;height:auto}' +
      '.gl-pz>button{position:fixed;top:12px;right:12px;width:40px;height:40px;border:0;border-radius:50%;background:#f5f5f7;font-size:22px;line-height:1;cursor:pointer;z-index:1}' +
      '@media (max-width:700px){.gl-pan figure{position:relative;cursor:zoom-in}.gl-pan figure:after{content:"⤢";position:absolute;top:6px;right:8px;width:26px;height:26px;border-radius:50%;background:#f5f5f7;color:#6e6e73;font-size:14px;line-height:26px;text-align:center}}' +
      '@media (max-width:700px){.gl-pan{top:auto;left:0;width:100vw;height:86vh;border-radius:18px 18px 0 0;transform:translateY(104%);box-shadow:0 -10px 40px rgba(0,0,0,.16)}' +
      '.gl-pan-body{padding:14px 18px 32px}}';
    document.head.appendChild(st);
    var bg = document.createElement('div'); bg.className = 'gl-pan-bg';
    var pan = document.createElement('aside'); pan.className = 'gl-pan';
    pan.setAttribute('role', 'dialog'); pan.setAttribute('aria-label', 'Глосарій'); pan.setAttribute('aria-hidden', 'true');
    pan.innerHTML = '<div class="gl-pan-bar"><button type="button" class="gl-p-back" aria-label="Назад" hidden>←</button>' +
      '<span>Глосарій</span><button type="button" class="gl-p-x" aria-label="Закрити">×</button></div><div class="gl-pan-body"></div>';
    document.body.appendChild(bg); document.body.appendChild(pan);
    var body = pan.querySelector('.gl-pan-body'), back = pan.querySelector('.gl-p-back');
    var stack = [], curId = null, opener = null, figsState = 0;   // 0 — не вантажили, 1 — вантажимо, 2 — є

    function loadFigs() {
      if (figsState) return; figsState = 1;
      var sc = document.createElement('script');
      sc.src = ROOT + 'js/glossary-figs.js?v=20261122b';
      sc.onload = function () { figsState = 2; if (curId) render(curId); };
      sc.onerror = function () { figsState = 2; };
      document.head.appendChild(sc);
    }
    function render(id) {
      var t = byId[id]; if (!t) return;
      curId = id;
      var FS = window.LAB_GLOSSARY_FIGS || {}, F = FS[id]; if (F && F.ref) F = FS[F.ref];
      body.innerHTML =
        '<h2>' + esc(t.term) + '</h2>' + (t.en ? '<div class="gl-p-en">' + fmt(t.en) + '</div>' : '') +
        '<p class="gl-p-short">' + fmt(t.short) + '</p>' +
        (t.tex ? '<div class="gl-p-tex" data-tex="' + esc(t.tex) + '"></div>' : '') +
        (F ? '<figure>' + F.svg + '<figcaption>' + fmt(F.cap) + '</figcaption></figure>' : '') +
        (t.body || []).map(function (p) { return '<p class="gl-p-text">' + fmt(p) + '</p>'; }).join('') +
        ((t.see && t.see.length) ? '<div class="gl-p-see"><b>Див. також</b>' + t.see.map(function (s) {
          return byId[s] ? '<button type="button" data-see="' + s + '">' + esc(byId[s].term) + '</button>' : ''; }).join('') + '</div>' : '') +
        '<a class="gl-p-full" href="' + ROOT + 'glossary.html#' + id + '" target="_blank" rel="noopener">Відкрити весь глосарій ↗</a>';
      pan.querySelector('.gl-pan-bar span').textContent = 'Глосарій · ' + (catName[t.cat] || '');
      var tx = body.querySelector('[data-tex]');
      if (tx) { try { window.katex.render(tx.getAttribute('data-tex'), tx, { throwOnError: false, displayMode: true }); } catch (e) { tx.textContent = tx.getAttribute('data-tex'); } }
      back.hidden = !stack.length;
      body.scrollTop = 0;
    }
    function open(id, from) {
      if (!byId[id]) return;
      if (!isOpen()) { stack = []; opener = from || null; }
      else if (curId && curId !== id) stack.push(curId);
      render(id); loadFigs();
      bg.classList.add('show'); pan.classList.add('show'); pan.setAttribute('aria-hidden', 'false');
      pan.querySelector('.gl-p-x').focus({ preventScroll: true });
    }
    function close() {
      bg.classList.remove('show'); pan.classList.remove('show'); pan.setAttribute('aria-hidden', 'true');
      if (opener && opener.focus) { quiet(); opener.focus({ preventScroll: true }); }
      curId = null;
    }
    function isOpen() { return pan.classList.contains('show'); }
    bg.addEventListener('click', close);
    pan.querySelector('.gl-p-x').addEventListener('click', close);
    back.addEventListener('click', function () { if (stack.length) render(stack.pop()); });
    // телефон: дотик до схеми відкриває її на весь екран (з горизонтальною прокруткою й збільшенням пальцями)
    var zoom = document.createElement('div'); zoom.className = 'gl-pz'; zoom.hidden = true;
    zoom.innerHTML = '<button type="button" aria-label="Закрити">×</button><div></div>';
    document.body.appendChild(zoom);
    zoom.addEventListener('click', function (e) { if (e.target === zoom || e.target.closest('button')) zoom.hidden = true; });
    body.addEventListener('click', function (e) {
      var fg = e.target.closest('figure');
      if (fg && window.matchMedia('(max-width: 700px)').matches) { zoom.querySelector('div').innerHTML = fg.querySelector('svg').outerHTML; zoom.hidden = false; return; }
      var b = e.target.closest('[data-see]'); if (!b) return;
      stack.push(curId); render(b.getAttribute('data-see'));
    });
    return { open: open, close: close, isOpen: isOpen };
  }
})();
