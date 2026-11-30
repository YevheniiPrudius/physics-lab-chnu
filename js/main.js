'use strict';

/* ============================================================
   SEARCH — фільтрація з урахуванням горизонтальних стопок карток
   ============================================================ */

const searchInput = document.getElementById('searchInput');
const searchWrap  = document.getElementById('searchWrap');
const searchClear = document.getElementById('searchClear');
const searchPanel = document.getElementById('searchPanel');
const chapters    = Array.from(document.querySelectorAll('.chapter'));
const emptyState  = document.getElementById('emptyState');

/* Нормалізація: регістр, ґ→г, апострофи, зайві пробіли.
   Завдяки цьому «гратка» і «ґратка», «п'ять» і «п’ять» шукаються однаково. */
function normalize(s) {
  return (s || '').toString().toLowerCase()
    .replace(/[’`´]/g, "'")
    .replace(/ґ/g, 'г')
    .replace(/\s+/g, ' ')
    .trim();
}
function tokens(q) { return normalize(q).split(' ').filter(Boolean); }
function esc(s) { return s.replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c])); }

/* Підсвічування збігів у заголовку */
function mark(text, ts) {
  let out = esc(text);
  for (const t of ts) {
    if (!t) continue;
    const re = new RegExp('(' + t.replace(/[.*+?^${}()|[\]\\]/g, '\\$&') + ')', 'gi');
    out = out.replace(re, '<mark class="hit">$1</mark>');
  }
  return out;
}

/* Текст для пошуку рахується ОДИН раз при завантаженні, а не на кожне натискання */
function buildHaystack(el, deep) {
  const parts = [
    el.dataset.search || '',
    el.querySelector('.deck-title')?.textContent || '',
    el.querySelector('.card-id')?.textContent || '',
    el.querySelector('.card-title')?.textContent || '',
    el.querySelector('.card-desc')?.textContent || '',
    ...Array.from(el.querySelectorAll('.tag')).map(t => t.textContent)
  ];
  if (deep) parts.push(...Array.from(el.querySelectorAll('.deck-card')).map(c => buildHaystack(c, false)));
  return normalize(parts.join(' '));
}

const ITEMS = Array.from(document.querySelectorAll('.filter-item')).map(item => ({
  el: item,
  chapter: item.closest('.chapter'),
  deck: item.querySelector('.horizontal-deck'),
  badge: item.querySelector('.deck-header .card-status, .deck-header .deck-status') || item.querySelector('.deck-header span:last-child'),
  hay: buildHaystack(item, true),
  cards: Array.from(item.querySelectorAll('.deck-card')).map(card => ({
    el: card,
    hay: buildHaystack(card, false),
    order: card.style.getPropertyValue('--order').trim() || '0'
  }))
}));

/* Плаский список моделей для випадайки */
const MODELS = Array.from(document.querySelectorAll('.card')).filter(c => c.querySelector('.card-title')).map(card => {
  const item = card.closest('.filter-item') || card;
  const topic = item.querySelector('.deck-title')?.textContent.replace(/\s+/g, ' ').trim()
    || card.closest('.chapter')?.querySelector('.chapter-title')?.textContent.trim() || '';
  return {
    el: card,
    href: card.getAttribute('href') || '',
    num: (card.querySelector('.card-id strong')?.textContent || '').trim(),
    title: (card.querySelector('.card-title')?.textContent || '').replace(/\s+/g, ' ').trim(),
    topic,
    available: card.classList.contains('available'),
    hay: buildHaystack(card, false) + ' ' + normalize(topic)
  };
});

const matches = (hay, ts) => ts.every(t => hay.includes(t));

/* Розкладання колоди: коли збігів мало, картки розсуваються так,
   щоб кожну було видно повністю, але не ширше за контейнер */
function markScrollable(deck) {
  if (!deck) return;
  const row = deck.closest('.deck-row');
  if (row) row.classList.remove('is-scrollable');
  deck.classList.toggle('fade-right', deck.scrollWidth - deck.clientWidth - deck.scrollLeft > 8);
}

function layoutDeck(deck, visible, filtering) {
  if (!deck) return;
  requestAnimationFrame(() => markScrollable(deck));
  if (!filtering) { deck.style.removeProperty('--shift'); deck.style.removeProperty('--shift-open'); return; }
  const cardW = parseFloat(getComputedStyle(deck).getPropertyValue('--card-w')) || 360;
  const room = deck.getBoundingClientRect().width || cardW;
  const n = Math.max(visible, 1);
  const wide = n > 1 ? Math.min(cardW + 12, (room - cardW) / (n - 1)) : cardW + 12;
  deck.style.setProperty('--shift', Math.max(wide, 0) + 'px');
  deck.style.setProperty('--shift-open', Math.max(wide, 0) + 'px');
}

/* ---------- випадаючий список ---------- */
let hits = [], active = -1;

function renderPanel(ts) {
  if (!ts.length) { closePanel(); return; }
  hits = MODELS.filter(m => matches(m.hay, ts)).sort((a, b) => (b.available - a.available) || a.num.localeCompare(b.num));
  active = hits.length ? 0 : -1;
  if (!hits.length) {
    searchPanel.innerHTML = '<div class="sp-empty">Нічого не знайдено. Спробуйте: Вольфф, коарсенінг, кумулянт, Ландау</div>';
  } else {
    searchPanel.innerHTML =
      `<div class="sp-head">${hits.length === 1 ? 'знайдено 1 модель' : 'знайдено ' + hits.length}</div>` +
      hits.map((m, i) => {
        const tag = m.available ? 'a' : 'div';
        const href = m.available ? ` href="${m.href}"` : '';
        return `<${tag}${href} class="sp-item${i === 0 ? ' active' : ''}${m.available ? '' : ' soon'}" role="option" data-i="${i}" aria-selected="${i === 0}">
          <span class="sp-num">${esc(m.num)}</span>
          <span class="sp-body">
            <span class="sp-title">${mark(m.title, ts)}</span>
            <span class="sp-sub">${esc(m.topic)}${m.available ? '' : ' · у розробці'}</span>
          </span>
          <span class="sp-go">${m.available ? 'Enter ↵' : ''}</span>
        </${tag}>`;
      }).join('');
  }
  searchPanel.classList.add('open');
  searchPanel.querySelectorAll('.sp-item').forEach(el => {
    el.addEventListener('mouseenter', () => setActive(+el.dataset.i));
    el.addEventListener('click', e => {
      if (!el.classList.contains('soon')) return;
      e.preventDefault();
      const m = hits[+el.dataset.i];          // беремо модель ДО closePanel(), бо він очищає hits
      closePanel();
      m?.el.scrollIntoView({ behavior: 'smooth', block: 'center' });
    });
  });
}
function setActive(i) {
  const els = searchPanel.querySelectorAll('.sp-item');
  if (!els.length) return;
  active = (i + els.length) % els.length;
  els.forEach((el, k) => { el.classList.toggle('active', k === active); el.setAttribute('aria-selected', k === active); });
  els[active].scrollIntoView({ block: 'nearest' });
}
function closePanel() { searchPanel.classList.remove('open'); searchPanel.innerHTML = ''; hits = []; active = -1; }
function openActive() {
  if (active < 0 || !hits[active]) return;
  const m = hits[active];
  if (m.available) window.location.href = m.href;
  else { closePanel(); m.el.scrollIntoView({ behavior: 'smooth', block: 'center' }); }
}

/* ---------- фільтрація сторінки ---------- */
function applyFilter() {
  const ts = tokens(searchInput.value);
  const filtering = ts.length > 0;
  searchWrap.classList.toggle('has-query', searchInput.value.length > 0);

  let anyVisible = false;

  for (const item of ITEMS) {
    const itemHit = !filtering || matches(item.hay, ts);
    let shown = 0;
    if (item.cards.length) {
      const anyCard = item.cards.some(c => matches(c.hay, ts));
      item.cards.forEach(c => {
        const hit = !filtering || !anyCard || matches(c.hay, ts);
        c.el.classList.toggle('is-hidden', !hit);
        if (hit) c.el.style.setProperty('--order', shown++);
      });
      layoutDeck(item.deck, shown, filtering && shown < item.cards.length);
      if (item.badge) {
        if (item.badge.dataset.orig === undefined) item.badge.dataset.orig = item.badge.innerHTML;
        item.badge.innerHTML = (filtering && shown < item.cards.length)
          ? `знайдено ${shown} з ${item.cards.length}`
          : item.badge.dataset.orig;
      }
    }
    const show = itemHit && (!item.cards.length || shown > 0);
    item.el.classList.toggle('is-hidden', !show);
    if (show) anyVisible = true;
  }

  chapters.forEach(ch => {
    const has = Array.from(ch.querySelectorAll('.filter-item')).some(i => !i.classList.contains('is-hidden'));
    ch.classList.toggle('no-results', !has);
  });

  emptyState.innerHTML = filtering
    ? 'Нічого не знайдено<div style="font-size:13px;font-style:normal;font-family:var(--font-sans);margin-top:10px;">Спробуйте: Вольфф, коарсенінг, кумулянт, Ландау</div>'
    : 'Нічого не знайдено';
  emptyState.classList.toggle('hidden', anyVisible);
  renderPanel(ts);
}

searchInput.addEventListener('input', applyFilter);
searchInput.addEventListener('focus', () => { if (tokens(searchInput.value).length) renderPanel(tokens(searchInput.value)); });
searchClear.addEventListener('click', () => { searchInput.value = ''; applyFilter(); closePanel(); searchInput.focus(); });
document.addEventListener('click', e => { if (!searchWrap.contains(e.target)) closePanel(); });

searchInput.addEventListener('keydown', (e) => {
  if (e.key === 'ArrowDown') { e.preventDefault(); setActive(active + 1); }
  else if (e.key === 'ArrowUp') { e.preventDefault(); setActive(active - 1); }
  else if (e.key === 'Enter') { e.preventDefault(); openActive(); }
  else if (e.key === 'Escape') {
    if (searchPanel.classList.contains('open')) closePanel();
    else { searchInput.value = ''; applyFilter(); searchInput.blur(); }
  }
});

/* «/» та Ctrl/Cmd+K — фокус у поле */
document.addEventListener('keydown', (e) => {
  const inField = document.activeElement === searchInput;
  if ((e.key === 'k' || e.key === 'л') && (e.ctrlKey || e.metaKey)) { e.preventDefault(); searchInput.focus(); searchInput.select(); }
  else if (e.key === '/' && !inField && !/^(input|textarea)$/i.test(document.activeElement.tagName)) { e.preventDefault(); searchInput.focus(); }
});

window.addEventListener('resize', () => {
  if (tokens(searchInput.value).length) applyFilter();
  ITEMS.forEach(i => markScrollable(i.deck));
});
ITEMS.forEach(i => { markScrollable(i.deck); if (i.deck) i.deck.addEventListener('scroll', () => markScrollable(i.deck), { passive: true }); });

if (navigator.platform && /mac/i.test(navigator.platform)) {
  document.querySelector('.search-hint').innerHTML = '<kbd>⌘</kbd><kbd>K</kbd>';
}
/* ============================================================ */
/* ЖИВИЙ ФОН HERO — поле директорів (нематичні ротатори)         */
/* Кожна рисочка — директор n(r). Вони орієнтуються за сусідами  */
/* й утворюють домени, між якими живуть дисклінації ±1/2.        */
/* ============================================================ */
(function heroField() {
  const canvas = document.getElementById('heroBg');
  if (!canvas) return;
  const ctx = canvas.getContext('2d');
  const reduced = window.matchMedia('(prefers-reduced-motion: reduce)').matches;

  const STEP = 30;                 // крок сітки на екрані, px
  const DT = 0.06;                 // крок релаксації
  let L = 0, M = 0, phi = null, dpr = 1;
  let t = 0, raf = 0, visible = true, running = false;

  let seed = (Date.now() ^ 0x9e3779b9) >>> 0;
  function rnd() { seed ^= seed << 13; seed >>>= 0; seed ^= seed >> 17; seed ^= seed << 5; seed >>>= 0; return seed / 4294967296; }
  function gauss() { return Math.sqrt(-2 * Math.log(1 - rnd())) * Math.cos(2 * Math.PI * rnd()); }

  function build() {
    const r = canvas.getBoundingClientRect();
    if (r.width < 2 || r.height < 2) return false;
    dpr = Math.min(window.devicePixelRatio || 1, 2);
    canvas.width = Math.round(r.width * dpr);
    canvas.height = Math.round(r.height * dpr);
    const nL = Math.max(8, Math.round(r.width / STEP)) + 1;
    const nM = Math.max(5, Math.round(r.height / STEP)) + 1;
    if (nL === L && nM === M && phi) return true;
    L = nL; M = nM;
    phi = new Float64Array(L * M);
    for (let i = 0; i < phi.length; i++) phi[i] = rnd() * Math.PI;
    for (let k = 0; k < 120; k++) relax(0.12);   // прогрів: з хаосу виростають перші домени
    return true;
  }

  /* Релаксація нематичного поля: момент сили ∝ Σ sin2(φ_сусід − φ) плюс тепловий шум */
  function relax(T) {
    const noise = Math.sqrt(2 * T * DT);
    for (let y = 0; y < M; y++) for (let x = 0; x < L; x++) {
      const i = y * L + x, p = phi[i];
      const r = phi[y * L + (x + 1) % L], l = phi[y * L + (x - 1 + L) % L];
      const d = phi[((y + 1) % M) * L + x], u = phi[((y - 1 + M) % M) * L + x];
      const torque = Math.sin(2 * (r - p)) + Math.sin(2 * (l - p)) + Math.sin(2 * (d - p)) + Math.sin(2 * (u - p));
      phi[i] = p + DT * torque + noise * gauss();
    }
  }

  function draw() {
    const w = canvas.width, h = canvas.height;
    ctx.clearRect(0, 0, w, h);
    const sx = w / (L - 1), sy = h / (M - 1);
    const len = Math.min(sx, sy) * 0.42;
    ctx.lineCap = 'round';
    ctx.lineWidth = Math.max(1.1, 1.6 * dpr);
    ctx.strokeStyle = 'rgba(0, 102, 204, 0.30)';
    ctx.beginPath();
    for (let y = 0; y < M; y++) for (let x = 0; x < L; x++) {
      const p = phi[y * L + x], cx = x * sx, cy = y * sy;
      const dx = Math.cos(p) * len, dy = Math.sin(p) * len;
      ctx.moveTo(cx - dx, cy - dy);
      ctx.lineTo(cx + dx, cy + dy);
    }
    ctx.stroke();

    // дисклінації ±1/2: сума зведених різниць по плакетці дорівнює ±π
    const red = a => { a = ((a + Math.PI / 2) % Math.PI + Math.PI) % Math.PI - Math.PI / 2; return a; };
    for (let y = 0; y < M - 1; y++) for (let x = 0; x < L - 1; x++) {
      const a = phi[y * L + x], bq = phi[y * L + x + 1], c = phi[(y + 1) * L + x + 1], d = phi[(y + 1) * L + x];
      const w = red(bq - a) + red(c - bq) + red(d - c) + red(a - d);
      if (Math.abs(w) < 1.5) continue;                       // |w| ≈ π лише на ядрі дефекту
      ctx.beginPath();
      ctx.arc((x + 0.5) * sx, (y + 0.5) * sy, Math.max(2.4, 3.2 * dpr), 0, Math.PI * 2);
      ctx.fillStyle = w > 0 ? 'rgba(0, 102, 204, 0.38)' : 'rgba(194, 65, 12, 0.34)';
      ctx.fill();
    }
  }

  function frame() {
    raf = 0;
    if (!running) return;
    t += 1 / 60;
    // температура повільно дихає: поле то впорядковується, то знову плавиться
    const T = 0.10 + 0.085 * (1 + Math.sin(t * 2 * Math.PI / 30)) / 2 * 2;
    relax(T);
    draw();
    raf = requestAnimationFrame(frame);
  }
  function start() { if (running || reduced) return; running = true; if (!raf) raf = requestAnimationFrame(frame); }
  function stop() { running = false; if (raf) { cancelAnimationFrame(raf); raf = 0; } }

  if (!build()) return;
  draw();
  canvas.classList.add('ready');
  if (reduced) return;

  new IntersectionObserver(es => { visible = es[0].isIntersecting; (visible && !document.hidden) ? start() : stop(); }, { threshold: 0 }).observe(canvas);
  document.addEventListener('visibilitychange', () => { (document.hidden || !visible) ? stop() : start(); });

  let rt = 0;
  window.addEventListener('resize', () => { clearTimeout(rt); rt = setTimeout(() => { if (build()) draw(); }, 200); });
})();

/* Повернення з моделі на те саме місце головної сторінки.
   Перед переходом у модель запам'ятовуємо прокрутку сторінки (і горизонтальних рядів карток);
   коли сюди повертаються зі сторінки моделі («← На головну» або «Назад» у браузері) — відновлюємо її. */
(function keepHomeScroll() {
  const KEY = 'lab-home-scroll';
  const decks = () => Array.from(document.querySelectorAll('.horizontal-deck'));
  const save = () => {
    try { sessionStorage.setItem(KEY, JSON.stringify({ y: window.scrollY, decks: decks().map(d => d.scrollLeft) })); } catch (_) {}
  };
  document.querySelectorAll('a[href*="models/"]').forEach(a => a.addEventListener('click', save));
  window.addEventListener('pagehide', save);

  let st = null;
  try { st = JSON.parse(sessionStorage.getItem(KEY) || 'null'); } catch (_) {}
  const nav = (performance.getEntriesByType && performance.getEntriesByType('navigation')[0]) || {};
  const fromModel = /\/models\//.test(document.referrer) || nav.type === 'back_forward';
  if (!st || !fromModel || location.hash) return;
  if ('scrollRestoration' in history) history.scrollRestoration = 'manual';
  const restore = () => {
    window.scrollTo({ top: st.y, left: 0, behavior: 'instant' });   // без плавної прокрутки сайту — одразу на місце
    decks().forEach((d, i) => { if (st.decks && st.decks[i] != null) d.scrollLeft = st.decks[i]; });
  };
  restore();
  requestAnimationFrame(restore);
  window.addEventListener('load', restore, { once: true });
  if (document.fonts && document.fonts.ready) document.fonts.ready.then(restore);
})();
