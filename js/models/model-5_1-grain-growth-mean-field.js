/* Середньопольові моделі нормального росту зерен (Хіллерт 1965; Гусак–Ту 2003), 2D і 3D.
   Одиниці: Mσ = 1 (рухливість × енергія межі), розміри — у довільних одиницях довжини.
   Змінна інтегрування — s = R² (у ній швидкість скінченна навіть для зерен, що зникають). */
let _mfs = 2463534242;
function mfRnd() { _mfs ^= _mfs << 13; _mfs ^= _mfs >>> 17; _mfs ^= _mfs << 5; _mfs >>>= 0; return (_mfs || 1) / 4294967296; }
function mfSeed(s) { _mfs = (s >>> 0) || 1; }
function gauss() { let u = 0; while (u === 0) u = mfRnd(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * mfRnd()); }

class MeanField {
  /* model: 'hillert' | 'gt';  dim: 2 | 3;  init: 'lognormal' | 'uniform' | 'rayleigh' | 'narrow' */
  constructor(model, dim, N, init, spread) {
    this.model = model; this.dim = dim; this.alpha = dim === 2 ? 0.5 : 1;
    this.N0 = N; this.s = new Float64Array(N); this.id = new Int32Array(N); this.n = N; this.t = 0;
    for (let i = 0; i < N; i++) {
      let r;
      if (init === 'uniform') r = 0.2 + 1.6 * mfRnd();                            // рівномірно 0.2…1.8
      else if (init === 'rayleigh') { let u; do u = mfRnd(); while (u === 0); r = Math.sqrt(-4 / Math.PI * Math.log(u)); }
      else if (init === 'narrow') r = Math.max(0.05, 1 + 0.08 * gauss());
      else if (init === 'wide') r = Math.exp(0.8 * gauss());                       // широкий логнормальний
      else r = Math.exp((spread ?? 0.35) * gauss());                               // логнормальний
      this.s[i] = r * r; this.id[i] = i;
    }
    this.hist0 = this.normHist();
    this.tot0 = this.total(); this.corr = 1; this.steps = 0;   // сума площ (2D) або об'ємів (3D) і накопичена поправка до неї
  }
  total() { const s = this.s; let x = 0; if (this.dim === 2) for (let i = 0; i < this.n; i++) x += s[i]; else for (let i = 0; i < this.n; i++) x += s[i] * Math.sqrt(s[i]); return x; }
  /* поточні середні */
  moments() {
    if (this._m) return this._m;                 // кеш: оновлюється в step()
    const s = this.s, n = this.n; let m1 = 0, m2 = 0, m3 = 0;
    for (let i = 0; i < n; i++) { const r = Math.sqrt(s[i]); m1 += r; m2 += s[i]; m3 += s[i] * r; }
    return (this._m = { m1: m1 / n, m2: m2 / n, m3: m3 / n });
  }
  /* критичний радіус (розмір, що не росте й не зменшується) з умови збереження площі / об'єму */
  rcr(m = this.moments()) {
    if (this.model === 'hillert') return this.dim === 2 ? m.m1 : m.m2 / m.m1;         // Σ R^(d−1)·dR/dt = 0
    return this.dim === 2 ? Math.sqrt(m.m2) : Math.sqrt(m.m3 / m.m1);                // Гусак–Ту: r² = ⟨r²⟩ (2D), r²⟨r⟩ = ⟨r³⟩ (3D)
  }
  /* d(R²)/dt для одного зерна */
  rate(s, rc, m) {
    if (this.model === 'hillert') return 2 * this.alpha * (Math.sqrt(s) / rc - 1);   // ф. (6): dR/dt = αMσ(1/Rcr − 1/R)
    return this.dim === 2 ? (s / m.m2 - 1) : 2 * (s * m.m1 / m.m3 - 1);              // ф. (24a), (14a): k₂ = Mσ, k₃ = 2Mσ
  }
  /* Один крок: 2 проходи масиву замість 6–7. Перший — Ейлер, вилучення зерен і сума ΣR^d;
     другий — поправка до точної сталої суми разом із моментами, R_max і позиціями відстежуваних зерен
     (усе це потрібне наступному кроку й запису історії). */
  step() {
    const m = this.moments(), rc = this.rcr(m), s = this.s, id = this.id, d3 = this.dim === 3;
    const dt = 0.002 * rc * rc;                    // R_cr² росте зі швидкістю ~ Mσ, тож крок ~ 0.2 % відносної зміни
    let k = 0, tot = 0;
    for (let i = 0; i < this.n; i++) {
      const v = s[i] + dt * this.rate(s[i], rc, m);
      if (v > 0) { s[k] = v; id[k] = id[i]; k++; tot += d3 ? v * Math.sqrt(v) : v; }
    }
    this.n = k; this.t += dt; this.steps++;
    // явний крок Ейлера і вилучення зерен через R² = 0 зберігають ΣR^d лише наближено (дрейф ~0.4 % за прогін при цьому кроці);
    // проєктуємо назад на точну сталу суму, домножуючи всі R на один множник, і запам'ятовуємо його
    const f = Math.pow(this.tot0 / tot, 2 / this.dim), tf = this.trackFlag, trk = [];
    let m1 = 0, m2 = 0, m3 = 0, smax = 0;
    for (let i = 0; i < k; i++) {
      const v = s[i] * f, r = Math.sqrt(v); s[i] = v;
      m1 += r; m2 += v; m3 += v * r; if (v > smax) smax = v;
      if (tf && tf[id[i]]) trk.push(i);
    }
    this.corr *= f;
    this._m = { m1: m1 / k, m2: m2 / k, m3: m3 / k }; this._smax = smax; this._trk = trk;
    return dt;
  }
  /* гістограма u = R/⟨R⟩ і v = R/R_cr */
  /* stride > 1 — гістограма з кожного stride-го зерна: для мільйонів зерен вибірки з ~10⁶ досить,
     а повний прохід на кожному перемальовуванні гальмував би анімацію */
  normHist(nb = 40, umax = 3, stride = 1) {
    const m = this.moments(), rc = this.rcr(m), h1 = new Float64Array(nb), h2 = new Float64Array(nb), s = this.s;
    const k1 = nb / (m.m1 * umax), k2 = nb / (rc * umax);
    let o1 = 0, o2 = 0, c = 0;
    for (let i = 0; i < this.n; i += stride) {
      const r = Math.sqrt(s[i]), a = Math.floor(r * k1), b = Math.floor(r * k2);
      if (a < nb) h1[a]++; else o1++; if (b < nb) h2[b]++; else o2++; c++;
    }
    const w = c * umax / nb; for (let k = 0; k < nb; k++) { h1[k] /= w; h2[k] /= w; }
    let sm = this._smax; if (sm === undefined) { sm = 0; for (let i = 0; i < this.n; i++) if (s[i] > sm) sm = s[i]; this._smax = sm; }
    return { byMean: h1, byCr: h2, nb, umax, outMean: o1 / c, outCr: o2 / c, rmax: Math.sqrt(sm) / rc };
  }
}
/* аналітичні розподіли */
/* Хіллерт, додаток, ф. (A12): P(u) за u = R/R_cr, β = 2 (2D) або 3 (3D) */
function hillertP(u, beta) { if (u <= 0 || u >= 2) return 0; return Math.pow(2 * Math.E, beta) * beta * u / Math.pow(2 - u, 2 + beta) * Math.exp(-2 * beta / (2 - u)); }
/* Релей (Гусак–Ту, ф. 25, 15a) за x = r/⟨r⟩ */
function rayleighP(x) { return x <= 0 ? 0 : Math.PI / 2 * x * Math.exp(-Math.PI * x * x / 4); }

if (typeof module !== 'undefined') module.exports = { MeanField, hillertP, rayleighP, mfSeed };

/* ============================================================
   Модель 5.1 · Ріст зерен: середньопольові теорії Хіллерта і Гусака–Ту
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = { h: '#0066cc', g: '#c2410c', p: '#7c5fb8', dim: '#86868b', th: '#1d8348', init: '#b9b9c0' };
const NS = [3000, 10000, 30000, 100000, 300000, 1000000, 3000000, 10000000];
const NBIG = 1000000;                     // від цього N₀ — попередження про тривалість
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];          // множник темпу показу
const SPEED_BASE = 30;                                // 1× = 30 кроків інтегрування на кадр
let speedAcc = 0;
function speedSteps() {                              // ціла кількість кроків на цей кадр
  speedAcc += SPEEDS[state.speedIdx] * SPEED_BASE;
  const k = Math.floor(speedAcc); speedAcc -= k; return k;
}

const NMIN = 300;                        // нижче — гістограма надто шумна, зупиняємось

function buildCustomDropdown({ options, value, onChange }) {
  const root = document.createElement('div'); root.className = 'custom-select';
  const trigger = document.createElement('button'); trigger.type = 'button'; trigger.className = 'cs-trigger';
  const cur = document.createElement('span'); cur.className = 'cs-current';
  const arrow = document.createElement('span'); arrow.className = 'cs-arrow'; arrow.textContent = '▾';
  trigger.append(cur, arrow);
  const panel = document.createElement('div'); panel.className = 'cs-panel'; panel.hidden = true;
  const list = document.createElement('div'); list.className = 'cs-options';
  const tip = document.createElement('div'); tip.className = 'cs-tooltip-pane';
  const tt = document.createElement('div'); tt.className = 'cs-tooltip-title';
  const tb = document.createElement('div'); tb.className = 'cs-tooltip-body';
  tip.append(tt, tb); panel.append(list, tip);
  let val = value; const items = [];
  const showTip = o => { tt.textContent = o.label; tb.textContent = o.description; };
  const sync = () => { const o = options.find(x => x.value === val); if (o) cur.textContent = o.label; items.forEach(el => el.classList.toggle('active', el.dataset.value === val)); };
  options.forEach(o => {
    const it = document.createElement('div'); it.className = 'cs-option'; it.dataset.value = o.value; it.textContent = o.label;
    it.addEventListener('mouseenter', () => { showTip(o); items.forEach(e => e.classList.remove('hovered')); it.classList.add('hovered'); });
    it.addEventListener('click', () => { val = o.value; sync(); close(); onChange && onChange(o.value); });
    items.push(it); list.appendChild(it);
  });
  function place() {
    const r = trigger.getBoundingClientRect();
    panel.style.top = (r.bottom + 4) + 'px'; panel.style.left = r.left + 'px';
    requestAnimationFrame(() => { const p = panel.getBoundingClientRect(); if (p.right > innerWidth - 12) panel.style.left = Math.max(12, innerWidth - p.width - 12) + 'px'; });
  }
  function open() { panel.hidden = false; root.classList.add('open'); place(); const o = options.find(x => x.value === val); if (o) showTip(o); }
  function close() { panel.hidden = true; root.classList.remove('open'); }
  trigger.addEventListener('click', () => panel.hidden ? open() : close());
  document.addEventListener('click', e => { if (!root.contains(e.target)) close(); });
  document.addEventListener('keydown', e => { if (e.key === 'Escape') close(); });
  addEventListener('scroll', () => { if (!panel.hidden) place(); }, { passive: true });
  root.append(trigger, panel); sync();
  /* «Посилання на цей дослід» (common.js): програмний вибір значення
     з тими самими наслідками, що й клік користувача. */
  root._labGet = () => String(val);
  root._labSet = v => {
    const o = options.find(x => String(x.value) === String(v));
    if (!o || o.value === val) return;
    val = o.value; sync();
    onChange && onChange(o.value);
  };
  return { element: root, setValue(v) { val = v; sync(); }, setDisabled(f) { root.classList.toggle('cs-disabled', !!f); if (f) close(); } };
}

const infoEl = document.createElement('div');
infoEl.className = 'info-tooltip';
infoEl.innerHTML = '<div class="it-title"></div><div class="it-desc"></div><div class="it-formula"></div><ul class="it-notes"></ul>';
document.body.appendChild(infoEl);
let infoShow = null, infoHide = null;
infoEl.addEventListener('mouseenter', () => clearTimeout(infoHide));
infoEl.addEventListener('mouseleave', hideInfo);
function showInfo(el) {
  let info = PARAM_INFO[el.dataset.info]; if (typeof info === 'function') info = info(); if (!info) return;
  clearTimeout(infoHide); clearTimeout(infoShow);
  infoShow = setTimeout(() => {
    infoEl.querySelector('.it-title').textContent = info.title;
    infoEl.querySelector('.it-desc').textContent = info.desc;
    const fEl = infoEl.querySelector('.it-formula');
    if (info.formula) { fEl.style.display = ''; if (typeof katex !== 'undefined') { try { katex.render(info.formula, fEl, { throwOnError: false, displayMode: true }); } catch (_) { fEl.textContent = info.formula; } } else fEl.textContent = info.formula; }
    else { fEl.style.display = 'none'; fEl.innerHTML = ''; }
    infoEl.querySelector('.it-notes').innerHTML = (info.notes || []).map(n => `<li>${n}</li>`).join('');
    const m = 12, r = el.getBoundingClientRect();
    infoEl.style.maxHeight = (innerHeight - 2 * m) + 'px'; infoEl.style.left = '0px'; infoEl.style.top = '0px';
    infoEl.classList.add('visible');
    const t = infoEl.getBoundingClientRect();
    const below = innerHeight - r.bottom - 8 - m >= t.height || innerHeight - r.bottom > r.top;
    let top = below ? r.bottom + 8 : r.top - 8 - t.height;
    let left = r.left + r.width / 2 - t.width / 2;
    left = Math.max(m, Math.min(left, innerWidth - m - t.width)); top = Math.max(m, Math.min(top, innerHeight - m - t.height));
    infoEl.style.left = left + 'px'; infoEl.style.top = top + 'px';
  }, 180);
}
function hideInfo() { clearTimeout(infoShow); infoHide = setTimeout(() => infoEl.classList.remove('visible'), 80); }
function bindInfoIn(root) { root.querySelectorAll('[data-info]').forEach(el => { if (el._ib) return; el._ib = 1; el.addEventListener('mouseenter', () => showInfo(el)); el.addEventListener('mouseleave', hideInfo); }); }
function attachInfo() { bindInfoIn(document); }

function resizeCanvas(c) {
  const dpr = window.devicePixelRatio || 1;
  const w = Math.round((c.offsetWidth || 500) * dpr), h = Math.round((c.offsetHeight || 300) * dpr);
  if (c.width !== w || c.height !== h) { c.width = w; c.height = h; }
}
function beginPlot(c) {
  resizeCanvas(c);
  const ctx = c.getContext('2d'), dpr = window.devicePixelRatio || 1;
  ctx.setLineDash([]); ctx.globalAlpha = 1;
  ctx.fillStyle = cssv('--surface') || '#f5f5f7'; ctx.fillRect(0, 0, c.width, c.height);
  return { ctx, W: c.width, H: c.height, dpr };
}
function niceTicks(lo, hi, count = 5) {
  const span = hi - lo; if (!(span > 0)) return [lo];
  const raw = span / count, mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 2.5, 5, 10].map(v => v * mag).find(v => v >= raw) || raw;
  const out = []; for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9 * step; v += step) out.push(Math.abs(v) < 1e-12 ? 0 : v);
  return out;
}
function fmtTick(v) {
  const a = Math.abs(v); if (a === 0) return '0';
  if (a >= 10) return v.toFixed(0);
  return (a < 0.1 ? v.toPrecision(2) : v.toFixed(2)).replace(/(\.\d*?)0+$/, '$1').replace(/\.$/, '');
}
function axes(P, o) {
  const { ctx, W, H, dpr } = P;
  const pL = (o.pL ?? 52) * dpr, pR = 16 * dpr, pT = 14 * dpr, pB = 32 * dpr;
  const iW = W - pL - pR, iH = H - pT - pB;
  const X = x => pL + iW * (x - o.xMin) / (o.xMax - o.xMin);
  const Y = y => H - pB - iH * (y - o.yMin) / (o.yMax - o.yMin);
  ctx.font = `${10 * dpr}px Inter,sans-serif`; ctx.lineWidth = 0.5 * dpr;
  ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
  for (const v of niceTicks(o.yMin, o.yMax)) { const y = Y(v); ctx.strokeStyle = cssv('--line'); ctx.beginPath(); ctx.moveTo(pL, y); ctx.lineTo(W - pR, y); ctx.stroke(); ctx.fillStyle = cssv('--text-mute'); ctx.fillText(fmtTick(v), pL - 5 * dpr, y); }
  ctx.textAlign = 'center'; ctx.textBaseline = 'top';
  for (const v of (o.xTicks || niceTicks(o.xMin, o.xMax, 6))) { const x = X(v); ctx.strokeStyle = cssv('--line'); ctx.beginPath(); ctx.moveTo(x, pT); ctx.lineTo(x, H - pB); ctx.stroke(); ctx.fillStyle = cssv('--text-mute'); ctx.fillText(fmtTick(v), x, H - pB + 5 * dpr); }
  ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 1 * dpr;
  ctx.beginPath(); ctx.moveTo(pL, pT); ctx.lineTo(pL, H - pB); ctx.lineTo(W - pR, H - pB); ctx.stroke();
  ctx.fillStyle = cssv('--text-dim'); ctx.font = `italic ${11.5 * dpr}px Newsreader,Georgia,serif`;
  ctx.textAlign = 'right'; ctx.textBaseline = 'bottom';
  if (o.xLabel) ctx.fillText(o.xLabel, W - pR, H - 2 * dpr);
  if (o.yLabel) { ctx.save(); ctx.translate(13 * dpr, (H - pB + pT) / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillText(o.yLabel, 0, 0); ctx.restore(); }
  return { X, Y, pL, pR, pT, pB, iW, iH, W, H, dpr, o };
}
function clip(P, A) { P.ctx.save(); P.ctx.beginPath(); P.ctx.rect(A.pL, A.pT, A.iW, A.iH); P.ctx.clip(); }
function line(ctx, xs, ys, X, Y, color, w, dash) {
  if (xs.length < 2) return;
  ctx.strokeStyle = color; ctx.lineWidth = w; ctx.setLineDash(dash || []);
  ctx.beginPath(); let st = false;
  for (let i = 0; i < xs.length; i++) {
    const y = ys[i]; if (!Number.isFinite(y) || !Number.isFinite(xs[i])) { st = false; continue; }
    const px = X(xs[i]), py = Y(y);
    if (!st) { ctx.moveTo(px, py); st = true; } else ctx.lineTo(px, py);
  }
  ctx.stroke(); ctx.setLineDash([]);
}
function vline(ctx, A, x, color, dash, alpha = 0.6) {
  ctx.strokeStyle = color; ctx.globalAlpha = alpha; ctx.lineWidth = 1.2 * A.dpr; ctx.setLineDash(dash);
  ctx.beginPath(); ctx.moveTo(A.X(x), A.pT); ctx.lineTo(A.X(x), A.H - A.pB); ctx.stroke(); ctx.setLineDash([]); ctx.globalAlpha = 1;
}
function hline(ctx, A, y, color, dash, alpha = 0.6) {
  ctx.strokeStyle = color; ctx.globalAlpha = alpha; ctx.lineWidth = 1.2 * A.dpr; ctx.setLineDash(dash);
  ctx.beginPath(); ctx.moveTo(A.pL, A.Y(y)); ctx.lineTo(A.W - A.pR, A.Y(y)); ctx.stroke(); ctx.setLineDash([]); ctx.globalAlpha = 1;
}
function dot(ctx, x, y, r, fill, stroke, lw) {
  ctx.beginPath(); ctx.arc(x, y, r, 0, Math.PI * 2);
  if (fill) { ctx.fillStyle = fill; ctx.fill(); }
  if (stroke) { ctx.strokeStyle = stroke; ctx.lineWidth = lw || 1.5; ctx.stroke(); }
}
function note(P, A, text) {
  if (window.LAB_EXPORT) return; // службові примітки не йдуть у PNG
  const { ctx, dpr } = P;
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${10.5 * dpr}px Inter,sans-serif`;
  ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  const maxW = A.iW - 16 * dpr, lh = 13 * dpr; let ln = '', y = A.pT + 6 * dpr;
  for (const w of String(text).split(' ')) {
    const t = ln ? ln + ' ' + w : w;
    if (ctx.measureText(t).width > maxW && ln) { ctx.fillText(ln, A.pL + 8 * dpr, y); y += lh; ln = w; } else ln = t;
  }
  if (ln) ctx.fillText(ln, A.pL + 8 * dpr, y);
}
const f3 = (v, d = 3) => Number.isFinite(v) ? v.toFixed(d) : '—';


const MODEL_OPTIONS = [
  { value: 'hillert', label: 'Хіллерт (1965)', description: 'dR/dt = αMσ(1/R_cr − 1/R): зерна, більші за R_cr, ростуть, менші — зменшуються. α = ½ у 2D, α ≈ 1 у 3D. Стаціонарний розподіл обрізаний при R = 2R_cr.' },
  { value: 'gt', label: 'Гусак–Ту (2003)', description: 'Розгляд у нормованому просторі розмірів: dr̃²/dt = −k/R²(t) однаково для всіх зерен. У реальному просторі dr²/dt = k(r²/⟨r²⟩ − 1) (2D). Розподіл — релеївський, без обрізання.' }
];
const DIM_OPTIONS = [
  { value: '2', label: '2D (плівка)', description: 'Збереження сумарної площі ΣR² = const. Хіллерт: α = ½, β = 2; Гусак–Ту: k₂ = Mσ.' },
  { value: '3', label: '3D (об\'єм)', description: 'Збереження сумарного об\'єму ΣR³ = const. Хіллерт: α ≈ 1, β = 3; Гусак–Ту: k₃ = 2Mσ.' }
];
const INIT_OPTIONS = [
  { value: 'narrow', label: 'Вузький (гаусів, 8 %)', description: 'Майже однакові зерна R ≈ R₀. Розподіл розпливається і виходить на стаціонарну форму.' },
  { value: 'lognormal', label: 'Логнормальний (σ = 0.35)', description: 'Типовий експериментальний розподіл. Хвіст важчий за гаусів.' },
  { value: 'wide', label: 'Широкий логнормальний (σ = 0.8)', description: 'Довгий хвіст великих зерен (до ~15 R_cr): стаціонар Хіллерта настає дуже пізно.' },
  { value: 'uniform', label: 'Рівномірний 0.2…1.8', description: 'Компактний розподіл без хвоста: стаціонарний стан досягається дуже повільно або не досягається (слабкий відбір, як у теорії коалесценції Ліфшиця–Сльозова–Вагнера).' }
];
const SCENARIOS = [
  { value: 'h2', label: 'Хіллерт 2D', model: 'hillert', dim: 2, init: 'narrow',
    description: 'П. 1.1 теми. Двовимірна модель Хіллерта з вузького старту. Розподіл R/R_cr виходить на криву Хіллерта з обрізанням при u = 2, R_cr² росте лінійно зі швидкістю αMσ/2 = 0.25, γ → 4.' },
  { value: 'h3', label: 'Хіллерт 3D', model: 'hillert', dim: 3, init: 'narrow',
    description: 'П. 1.2 теми. Тривимірна модель Хіллерта: ⟨R⟩ = (8/9)R_cr, R_cr² росте зі швидкістю 0.5, розподіл — крива Хіллерта з β = 3.' },
  { value: 'g2', label: 'Гусак–Ту 2D', model: 'gt', dim: 2, init: 'narrow',
    description: 'Друга теорія, 2D: в асимптотичному режимі всі зерна в нормованому просторі рухаються однаково (du²/dτ = −1), розподіл прямує до релеївського без обрізання, а dR_cr²/dt — до Mσ. Вихід на асимптотику повільний: при зупинці на 300 зернах швидкість ще на 10–15 % нижча за теоретичну.' },
  { value: 'g3', label: 'Гусак–Ту 3D', model: 'gt', dim: 3, init: 'narrow',
    description: 'Друга теорія, 3D: розподіл за r/⟨r⟩ прямує до того самого релеївського, ⟨r²⟩ → (2/3)k₃t, k₃ = 2Mσ. Як і в 2D, за прогін до 300 зерен асимптотика ще не встановлюється повністю.' },
  { value: 'wide', label: 'Широкий старт', model: 'hillert', dim: 2, init: 'wide',
    description: 'Хіллерт 2D із широкого логнормального старту (σ = 0.8): близько 9 % зерен більші за 2R_cr, найбільші — у 15–30 разів. Поки цей хвіст є, γ < 4 і всі зерна зменшуються відносно R_cr, хоча великі абсолютно ростуть і поглинають решту. Перехідний режим довгий: з N₀ = 30 000 видно лише шлях до стаціонару, щоб пройти далі — N₀ = 10 млн.' },
  { value: 'compact', label: 'Компактний старт', model: 'hillert', dim: 2, init: 'uniform',
    description: 'Хіллерт 2D з рівномірного старту 0.2…1.8 без хвоста великих зерен: максимальний розмір застрягає нижче 2R_cr, і крива Хіллерта за розумний час не досягається. Результат залежить від хвоста початкового розподілу.' },
  { value: 'custom', label: 'Власні параметри',
    description: 'Теорію, вимірність або початковий розподіл змінено вручну. Оберіть інший сценарій, щоб повернути готовий дослід.' }
];
const PARAM_INFO = {
  N: { title: 'N₀ · початкова кількість зерен', desc: 'Скільки зерен в ансамблі на старті. Більше зерен — гладша гістограма і довший шлях за τ: сума площ (об\'ємів) стала, тож кількість зерен спадає як R_cr в степені −d.',
    formula: 'N \\sim N_0\\,e^{-d\\,\\tau/2},\\qquad \\tau = \\ln\\frac{R_{cr}^2}{R_{cr,0}^2}',
    notes: ['Прогін зупиняється, коли лишається 300 зерен: далі гістограма надто шумна.', 'Від 1 млн зерен прогін помітно довший: на початку кожен крок обробляє всі зерна.', 'Змінюється лише до «Старт».'] },
  speed: { title: 'Швидкість часу', desc: 'Скільки кроків інтегрування рахується за кадр анімації: 1× — 30 кроків, якщо вони встигають за кадр. На фізику не впливає.',
    formula: '\\Delta t = 0.002\\,R_{cr}^2/M\\sigma',
    notes: ['За один крок R_cr² змінюється приблизно на 0.2 %.', 'Можна змінювати й під час прогону.'] }
};

/* Пояснення, що спливають при наведенні на підписи спостережень і пункти легенд
   (як у ротаторах). Функції — там, де текст залежить від теорії чи вимірності. */
const isH = () => state.model === 'hillert';
Object.assign(PARAM_INFO, {
  st_t: { title: 't · час', desc: 'Час в одиницях R₀²/Mσ: за одиницю часу квадрат розміру зерна змінюється на величину порядку R₀² (R₀ — початковий розмір).',
    notes: ['Крок Δt = 0.002·R_cr²/Mσ росте разом із зернами, тож пізні стадії проходять швидко.'] },
  st_N: { title: 'N · зерен лишилось', desc: 'Скільки зерен ще не зникло. Сума площ (у 3D — об\'ємів) стала, тож коли зерна ростуть, їх меншає.',
    formula: 'N \\sim N_0\\,e^{-d\\,\\tau/2}', notes: ['Прогін зупиняється, коли лишається 300 зерен.'] },
  st_rc: () => {
    const fR = (Math.sqrt(sim.corr) - 1) * 100;
    return { title: 'R_cr / R_cr(0) · критичний радіус', desc: 'Розмір, який не росте і не зменшується: більші зерна ростуть, менші — зникають. Показано відносно початкового значення.',
      formula: isH() ? (state.dim === 2 ? 'R_{cr}=\\langle R\\rangle' : 'R_{cr}=\\langle R^2\\rangle/\\langle R\\rangle') : (state.dim === 2 ? 'R_{cr}^2=\\langle r^2\\rangle' : 'R_{cr}^2=\\langle r^3\\rangle/\\langle r\\rangle'),
      notes: ['Випливає з умови сталої суми ' + (state.dim === 2 ? 'площ ΣR².' : 'об\'ємів ΣR³.'),
        `Явний крок Ейлера дає малий дрейф цієї суми, тож після кожного кроку всі R домножуються на спільний множник. Накопичена поправка до R зараз ${f3(fR, 3)} %.`] };
  },
  st_mean: () => ({ title: '⟨R⟩/R_cr · теорія', desc: 'Відношення середнього розміру до критичного. Після «·» — значення теорії в стаціонарному стані.',
    notes: [isH() ? 'Хіллерт: 1 у 2D і 8/9 у 3D (ф. A13–A14).' : 'Гусак–Ту (розподіл Релея): √π/2 ≈ 0.886 у 2D і ≈ 0.724 у 3D.', 'Експеримент вимірює саме ⟨R⟩, а не R_cr.'] }),
  st_max: () => ({ title: 'R_max/R_cr · теорія', desc: 'Найбільше зерно відносно критичного.',
    notes: isH() ? ['У стаціонарі Хіллерта зерен, більших за 2R_cr, немає: du²/dτ = −(u − 2)² ≤ 0, і точку u = 2 перетнути не можна.', 'Поки R_max > 2, стаціонарний стан ще не досягнуто.']
      : ['У Гусака–Ту обрізання немає (∞): хвіст релеївського розподілу тягнеться до великих розмірів.'] }),
  st_slope: () => ({ title: 'dR_cr²/dt · теорія', desc: 'Швидкість росту квадрата критичного радіуса: нахил прямої (метод найменших квадратів) у ковзному вікні Δτ = 0.25.',
    formula: isH() ? '\\frac{dR_{cr}^2}{dt}=\\tfrac12\\,\\alpha M\\sigma' : (state.dim === 2 ? '\\frac{dR_{cr}^2}{dt}=k_2=M\\sigma' : '\\frac{dR_{cr}^2}{dt}=k_3=2M\\sigma'),
    notes: [isH() ? 'Хіллерт, ф. 20: α = ½ у 2D і 1 у 3D.' : 'Гусак–Ту: ⟨r²⟩ = k₂t у 2D (ф. 26), ⟨r²⟩ = (2/3)k₃t у 3D (ф. 16).', 'Теоретичне значення встановлюється, лише коли розподіл вийшов на стаціонарну форму.'] }),
  st_L1: () => ({ title: 'L₁ · відхилення від теорії', desc: `Наскільки гістограма R/R_cr відрізняється від розподілу ${isH() ? 'Хіллерта' : 'Релея'}.`,
    formula: 'L_1=\\int_0^6\\bigl|P-P_{\\text{теор}}\\bigr|\\,du\\;+\\;\\text{частка за }u=6',
    notes: ['0 — повний збіг, 2 — розподіли зовсім не перекриваються.', 'Для кількох тисяч зерен статистичний шум дає L₁ ≈ 0.05–0.1.'] }),
  st_gamma: { title: 'γ · показник Хіллерта (ф. 18)', desc: 'Зв\'язує ріст окремого зерна зі швидкістю росту R_cr. Рахується лише для теорії Хіллерта.',
    formula: '\\gamma=2\\alpha M\\sigma\\,\\frac{dt}{dR_{cr}^2}',
    notes: ['Рівняння руху зерна (ф. 16): du²/dτ = γ(u − 1) − u², τ = ln(R_cr²/R_cr0²).', 'Стаціонар можливий лише при γ = 4: тоді du²/dτ = −(u − 2)².', 'γ < 4 — R_cr росте швидше за стаціонарний темп, усі зерна зменшуються відносно нього.', 'γ > 4 — повільніше: найбільші зерна ще ростуть відносно R_cr.'] },

  lg_model: { title: 'Гістограма моделі', desc: 'Поточний розподіл розмірів у нормованій змінній (u = R/R_cr або x = R/⟨R⟩), нормований на всі зерна. Вісь підлаштовується під найбільше зерно, але не далі 8: якщо частина зерен за межею, площа під видимою гістограмою дорівнює частці решти, а частку за межею показано в рядку «Зараз».' },
  lg_init: { title: 'Початковий розподіл', desc: 'Розподіл на старті прогону в тій самій змінній — щоб бачити, наскільки ансамбль від нього відійшов.' },
  lg_PH: () => ({ title: 'Стаціонарний розподіл Хіллерта', desc: 'Розподіл, на який виходить ансамбль у теорії Хіллерта. Обрізаний при u = 2: більших зерен у стаціонарі немає.',
    formula: 'P(u)=(2e)^{\\beta}\\,\\frac{\\beta u}{(2-u)^{2+\\beta}}\\,e^{-2\\beta/(2-u)}',
    notes: [`β = d = ${state.dim}; додаток статті Хіллерта, ф. A12.`, 'Експериментальні розподіли різкого краю зазвичай не мають.'] }),
  lg_PR: { title: 'Розподіл Релея', desc: 'Асимптотичний розподіл теорії Гусака–Ту, однаковий за формою у 2D і 3D. Не обрізаний: хвіст тягнеться до великих розмірів.',
    formula: 'f(x)=\\frac{\\pi}{2}\\,x\\,e^{-\\pi x^2/4}',
    notes: ['x = r/⟨r⟩; Гусак–Ту, ф. 15a і 25.', 'Виходить, лише якщо початковий розподіл має гаусів хвіст.'] },
  lg_u2: { title: 'u = 2', desc: 'Межа стаціонарного розподілу Хіллерта: зерно не може перетнути цю точку, бо при γ = 4 du²/dτ = −(u − 2)² ≤ 0.' },
  lg_u1: { title: 'u = 1', desc: 'Критичний розмір R = R_cr: зерна вище цієї лінії ростуть, нижче — зменшуються (в абсолютних одиницях).' },
  lg_dots: { title: 'Окремі зерна', desc: 'Вибірка зерен ансамблю: кожна точка — швидкість зміни u² для зерна з таким відносним розміром, порахована з виміряною швидкістю росту R_cr.' },
  lg_rateH: { title: 'Крива з виміряним γ', desc: 'Права частина рівняння руху Хіллерта з поточним γ, порахованим із виміряної швидкості росту R_cr².',
    formula: '\\frac{du^2}{d\\tau}=\\gamma\\,(u-1)-u^2', notes: ['Хіллерт, ф. 16–18, рис. 1. τ = ln(R_cr²/R_cr0²).'] },
  lg_rateH0: { title: 'Стаціонар, γ₀ = 4', desc: 'Єдине значення γ, за якого можливий стаціонарний стан: крива лише торкається нуля в u₀ = 2.',
    formula: '\\frac{du^2}{d\\tau}=-(u-2)^2\\le 0',
    notes: ['При γ < 4 права частина від\'ємна для всіх u — з часом зникли б усі зерна.', 'При γ > 4 є два корені u₁ < u₂ (1.38 і 3.62 при γ = 5), і зерна між ними прямували б до u₂ > 2.'] },
  lg_rateG: { title: 'Крива з виміряною швидкістю', desc: 'Рух зерна в нормованому просторі за Гусаком–Ту з поточною виміряною швидкістю росту R_cr².',
    formula: '\\frac{du^2}{d\\tau}=\\frac{k\\,(u^2-1)}{dR_{cr}^2/dt}-u^2' },
  lg_rateG0: { title: 'Крива з теоретичною швидкістю', desc: 'Коли dR_cr²/dt = k, права частина дорівнює −1 для всіх зерен: розподіл u² зсувається як ціле, і точки, яку зерна не можуть перетнути, немає.',
    formula: '\\frac{d\\tilde r^{2}}{dt}=-\\frac{k}{R^2(t)}', notes: ['«Розчеплення» в нормованому просторі розмірів, ф. 4–9.'] },
  lg_rc2: { title: 'R_cr²(t)', desc: 'Квадрат критичного радіуса з часом. Параболічний закон R² ∝ t на цьому графіку — пряма.' },
  lg_mean2: () => ({ title: '⟨R⟩²(t)', desc: 'Квадрат середнього розміру — величина, яку вимірює експеримент.',
    notes: [isH() && state.dim === 2 ? 'У 2D Хіллерта R_cr = ⟨R⟩, тож лінії збігаються.' : 'Тут ⟨R⟩ і R_cr — різні величини, тож лінії розходяться.'] }),
  lg_slope: () => ({ title: 'Теоретичний нахил', desc: 'Пряма з теоретичною швидкістю росту, проведена через останню точку моделі.',
    formula: isH() ? '\\frac{dR_{cr}^2}{dt}=\\tfrac12\\,\\alpha M\\sigma' : (state.dim === 2 ? '\\frac{dR_{cr}^2}{dt}=k_2=M\\sigma' : '\\frac{dR_{cr}^2}{dt}=k_3=2M\\sigma') }),
  lg_ratio: { title: 'Швидкість росту / теорія', desc: 'Нахил R_cr²(t) у ковзному вікні Δτ = 0.25, поділений на теоретичний. У малих ансамблях R_cr стрибає, коли зникає зерно, тож різниця двох точок надто шумна.',
    notes: ['Вісь — τ = ln(R_cr²/R_cr0²), природний «годинник» росту (Хіллерт, ф. 17): вихід на стаціонар іде за τ, а не за t.', 'Кожна одиниця τ зменшує кількість зерен приблизно в e^(d/2) разів.'] },
  lg_N: { title: 'N(t)', desc: 'Кількість зерен у подвійному логарифмічному масштабі. Плато на старті (N ще не змінюється) обрізано.' },
  lg_Nth: () => ({ title: 'Нахил −d/2', desc: 'Сума площ (у 3D — об\'ємів) стала: N⟨R^d⟩ = const. При ⟨R⟩² ∝ t звідси випливає степеневий закон.',
    formula: 'N\\propto t^{-d/2}', notes: ['Це асимптотика: на скінченному прогоні нахил може відхилятися в обидва боки.'].concat(isH() ? [] : ['У Гусака–Ту вихід на автомодельну форму залежить від початкового розподілу, тож відхилення більше, особливо в 3D.']) }),
  lg_fit: { title: 'Початок підгонки', desc: 'Виміряний нахил рахується методом найменших квадратів праворуч від цієї лінії, де lg N пройшов другу половину свого спаду.' },
  lg_traj: () => ({ title: '40 відстежуваних зерен', desc: 'Відносний розмір u = R/R_cr окремих зерен з часом. Їх вибрано так, щоб моменти зникнення рівномірно покривали весь прогін.',
    formula: isH() ? '\\frac{du^2}{d\\tau}=-(u-2)^2' : 'u(\\tau)=\\sqrt{u_0^2-\\tau}',
    notes: isH() ? ['У стаціонарі відносний розмір кожного зерна лише спадає: біля u = 2 дуже повільно (абсолютний R при цьому росте), нижче — дедалі швидше.', 'Поки γ ≠ 4, окремі зерна можуть рости й відносно R_cr.']
      : ['В асимптотичному режимі всі лінії однакові, лише зсунуті: це зсув, а не відбір.', 'Тому форму розподілу задає хвіст початкового розподілу.'] })
});
const state = { scen: 'h2', locked: false, model: 'hillert', dim: 2, init: 'narrow', Nidx: 3, speedIdx: 3, running: false, hist: 'cr', kin: 'r2', needs: true };

/* теоретичні величини для поточної моделі */
function theory() {
  const d = state.dim, h = state.model === 'hillert';
  return {
    rho: h ? (d === 2 ? 0.25 : 0.5) : (d === 2 ? 1 : 2),                       // dR_cr²/dt
    meanOverCr: h ? (d === 2 ? 1 : 8 / 9) : (d === 2 ? Math.sqrt(Math.PI) / 2 : Math.sqrt(Math.PI) / 2 / Math.sqrt(1.5)),
    maxOverCr: h ? 2 : Infinity,
    gamma0: 4
  };
}
/* розподіли в змінних u = R/R_cr і x = R/⟨R⟩ */
function hillU(u) { return hillertP(u, state.dim); }
function hillX(x) { const ub = state.dim === 2 ? 1 : 8 / 9; return ub * hillertP(ub * x, state.dim); }
function rayX(x) { return rayleighP(x); }
function rayU(u) { const k = state.dim === 2 ? Math.sqrt(Math.PI) / 2 : Math.sqrt(Math.PI) / 2 / Math.sqrt(1.5); return rayleighP(u / k) / k; }

let sim = null, rec = null, track = null;
function rebuild() {
  mfSeed(12345);
  sim = new MeanField(state.model, state.dim, NS[state.Nidx], state.init);
  const m = sim.moments();
  rec = { rc0: sim.rcr(m), t: [], rc2: [], n: [], rmax: [], mean: [], tau: [] };
  // 40 відстежуваних зерен з рівномірно розподіленим часом життя. Порядок розмірів у середньому полі зберігається,
  // тож зерно з верхньої частки f початкового розподілу зникає, коли N/N₀ ≈ f, а τ зникнення ∝ ln(1/f).
  // Частки f беремо рівномірно за ln f від 1 до NMIN/N₀ (кінець прогону) — лінії заповнюють увесь графік за будь-якого N₀.
  // для великих N сортуємо не весь масив, а випадкову вибірку ≤ 200 000 зерен (квантилі ті самі)
  const M = Math.min(sim.n, 200000), idx = new Array(M);
  for (let k = 0; k < M; k++) idx[k] = M === sim.n ? k : Math.floor(mfRnd() * sim.n);
  idx.sort((a, b) => sim.s[a] - sim.s[b]);
  const ids = [], fMin = Math.min(1, NMIN / sim.N0);
  for (let k = 0; k < 40; k++) { const f = Math.pow(fMin, (k + 0.5) / 40); ids.push(sim.id[idx[Math.min(idx.length - 1, Math.floor((1 - f) * idx.length))]]); }
  track = { ids: new Set(ids), flag: new Uint8Array(sim.N0), data: new Map() };
  for (const i of ids) { track.flag[i] = 1; track.data.set(i, []); }
  sim.trackFlag = track.flag;

  { const Mi = Math.min(sim.n, 200000), m0 = sim.moments(), rc0 = sim.rcr(m0), u0 = new Float32Array(Mi), x0 = new Float32Array(Mi);
    for (let i = 0; i < Mi; i++) { const r = Math.sqrt(sim.s[i]); u0[i] = r / rc0; x0[i] = r / m0.m1; }
    sim.init0 = { u: u0, x: x0, cache: {} }; }
  record();
  state.needs = true;
}
function record() {
  const m = sim.moments(), rc = sim.rcr(m), rc2 = rc * rc;
  let smax = sim._smax;
  if (smax === undefined) { smax = 0; for (let i = 0; i < sim.n; i++) if (sim.s[i] > smax) smax = sim.s[i]; }
  rec.t.push(sim.t); rec.rc2.push(rc2); rec.n.push(sim.n); rec.rmax.push(Math.sqrt(smax) / rc); rec.mean.push(m.m1 / rc);
  rec.tau.push(Math.log(rc2 / (rec.rc0 * rec.rc0)));
  // траєкторії: позиції відстежуваних зерен step() уже знайшов
  const tau = rec.tau[rec.tau.length - 1];
  if (sim._trk) for (const i of sim._trk) track.data.get(sim.id[i]).push([tau, Math.sqrt(sim.s[i]) / rc]);
  else for (let i = 0; i < sim.n; i++) { const id = sim.id[i]; if (track.flag[id]) track.data.get(id).push([tau, Math.sqrt(sim.s[i]) / rc]); }
  if (rec.t.length > 6000) {
    for (const key of ['t', 'rc2', 'n', 'rmax', 'mean', 'tau']) rec[key] = rec[key].filter((_, i) => i % 2 === 0);
    for (const [id, pts] of track.data) track.data.set(id, pts.filter((_, i) => i % 2 === 0 || i === pts.length - 1));   // траєкторії проріджуємо так само
  }
}
/* швидкість dR_cr²/dt: нахил прямої (метод найменших квадратів) у вікні τ ∈ [τ₁ − w, τ₁] —
   у малих ансамблях R_cr стрибає, коли зникає зерно, тож різниця двох точок надто шумна */
function rhoAt(tau1, w = 0.25) {
  let sx = 0, sy = 0, sxx = 0, sxy = 0, c = 0;
  for (let k = rec.tau.length - 1; k >= 0 && rec.tau[k] >= tau1 - w; k--) { if (rec.tau[k] > tau1) continue; const x = rec.t[k], y = rec.rc2[k]; sx += x; sy += y; sxx += x * x; sxy += x * y; c++; }
  return c > 4 ? (c * sxy - sx * sy) / (c * sxx - sx * sx) : NaN;
}
function rhoNow() { const r = rhoAt(rec.tau[rec.tau.length - 1]); return Number.isFinite(r) && r > 0 ? r : NaN; }
/* для кривих панелі ii: якщо швидкість ще не виміряна, крива з виміряною швидкістю не малюється */

/* ---------- відхилення гістограми від теорії ---------- */
/* L₁ = Σ|частка зерен у стовпчику − ∫ теорії по стовпчику| + частка зерен за u = 6
   (теоретична маса за u = 6 нехтовно мала: у Хіллерта 0, у Релея ~e^(−36)) */
function binMass(f, a, b) { const n = 8, hh = (b - a) / n; let s = f(a) + f(b); for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * f(a + i * hh); return s * hh / 3; }
function L1() {
  const h = sim.normHist(60, 6, hStride()), w = h.umax / h.nb, f = state.model === 'hillert' ? hillU : rayU; let d = h.outCr;
  for (let k = 0; k < h.nb; k++) d += Math.abs(h.byCr[k] * w - binMass(f, k * w, (k + 1) * w));
  return d;
}

/* ---------- підписи під графіками: легенда · «зараз» · згорнуте пояснення ----------
   Структура підпису будується один раз; при перемальовуванні оновлюються лише частини,
   що змінилися, тож розгорнутий блок «чому» не закривається посеред прогону. */
const capCache = {};
const RCR = 'R<sub>cr</sub>';
function capSwatch(k) {
  const c = k.color, w = k.thick ? 2.6 : 1.6;
  if (k.kind === 'bar') return `<i class="sw sw-bar" style="background:${c}"></i>`;
  if (k.kind === 'line') return `<i class="sw sw-line" style="border-top:${w}px solid ${c}"></i>`;
  if (k.kind === 'dash') return `<i class="sw sw-line" style="border-top:${w}px dashed ${c}"></i>`;
  if (k.kind === 'dot') return `<i class="sw sw-dot" style="background:${c}"></i>`;
  return `<i class="sw sw-vline" style="border-left:1.5px dotted ${c}"></i>`;
}
function setCaption(id, { legend = [], now = '' }) {
  const el = $(id); let c = capCache[id];
  if (!c || !el.contains(c.lg)) {
    el.innerHTML = '<div class="cap-legend"></div><div class="cap-now"></div>';
    c = capCache[id] = { lg: el.children[0], now: el.children[1], k: {} };
  }
  const lg = legend.map(k => `<span class="cap-key"${k.info ? ` data-info="${k.info}"` : ''}>${capSwatch(k)}<span>${k.label}</span></span>`).join('');
  if (c.k.lg !== lg) { c.lg.innerHTML = lg; c.k.lg = lg; bindInfoIn(c.lg); }
  if (c.k.now !== now) { c.now.innerHTML = now; c.now.style.display = now ? '' : 'none'; c.k.now = now; }
}
const near = (a, b, tol) => Number.isFinite(a) && Math.abs(a / b - 1) < tol;
let lastL1 = NaN;
const sgn = (v, d) => (v < 0 ? '−' : '') + f3(Math.abs(v), d);
/* ============================================================
   МАЛЮВАННЯ
   ============================================================ */
function bars(ctx, A, h, arr, col, alpha, dpr) {
  const w = h.umax / h.nb;
  ctx.fillStyle = col; ctx.globalAlpha = alpha;
  for (let k = 0; k < h.nb; k++) { const x0 = A.X(k * w), x1 = A.X((k + 1) * w), y = A.Y(arr[k]); ctx.fillRect(x0 + 0.5 * dpr, y, x1 - x0 - 1 * dpr, A.Y(0) - y); }
  ctx.globalAlpha = 1;
}
/* межа осі гістограми підлаштовується під найбільше зерно (3…8); початкова гістограма — з тієї самої сітки */
const hStride = () => Math.max(1, Math.ceil(sim.n / 1e6));
function grainWord(n) { const a = n % 10, b = n % 100; return a === 1 && b !== 11 ? 'зерно' : a >= 2 && a <= 4 && (b < 12 || b > 14) ? 'зерна' : 'зерен'; }
function smaxNow() { if (sim._smax === undefined) { let x = 0; for (let i = 0; i < sim.n; i++) if (sim.s[i] > x) x = sim.s[i]; sim._smax = x; } return sim._smax; }
function initHist(nb, U, byCr) {
  const key = `${nb}|${U}|${byCr}`, c = sim.init0.cache; if (c[key]) return c[key];
  const src = byCr ? sim.init0.u : sim.init0.x, h = new Float64Array(nb);
  for (let i = 0; i < src.length; i++) { const b = Math.floor(src[i] / U * nb); if (b < nb) h[b]++; }
  const w = src.length * U / nb; for (let k = 0; k < nb; k++) h[k] /= w;
  return (c[key] = { arr: h, nb, umax: U });
}
function drawHist() {
  const P = beginPlot($('histGraph')); const { ctx, dpr } = P;
  const byCr = state.hist === 'cr', mm = sim.moments(), rcN = sim.rcr(mm);
  const U = Math.min(8, Math.max(3, Math.ceil(1.05 * Math.sqrt(smaxNow()) / (byCr ? rcN : mm.m1))));
  const nbH = Math.max(20, Math.min(60, Math.round(1.3 * Math.sqrt(sim.n)))) * U / 3 | 0;
  const h = sim.normHist(nbH, U, hStride()), arr = byCr ? h.byCr : h.byMean, ih = initHist(nbH, U, byCr), a0 = ih.arr, outFrac = byCr ? h.outCr : h.outMean;
  const thr = U * (byCr ? rcN : mm.m1), thr2 = thr * thr; let outN = 0;
  if (smaxNow() > thr2) for (let i = 0; i < sim.n; i++) if (sim.s[i] > thr2) outN++;
  const xs = []; for (let k = 0; k <= 300; k++) xs.push(U * k / 300);
  const H = xs.map(x => byCr ? hillU(x) : hillX(x)), G = xs.map(x => byCr ? rayU(x) : rayX(x));
  const yMax = 1.1 * Math.max(...arr, ...H, ...G.slice(1), 0.5);
  const A = axes(P, { xMin: 0, xMax: U, yMin: 0, yMax, xLabel: byCr ? 'u = R/R_cr' : 'x = R/⟨R⟩', yLabel: 'густина ймовірності' });
  clip(P, A);
  bars(ctx, A, ih, a0, COL.init, 0.45, dpr);
  bars(ctx, A, h, arr, COL.p, 0.55, dpr);
  const hw = state.model === 'hillert' ? 2.6 : 1.4, gw = state.model === 'gt' ? 2.6 : 1.4;
  line(ctx, xs, H, A.X, A.Y, COL.h, hw * dpr, [7 * dpr, 4 * dpr]);
  line(ctx, xs, G, A.X, A.Y, COL.g, gw * dpr, [7 * dpr, 4 * dpr]);
  if (byCr && state.model === 'hillert') vline(ctx, A, 2, COL.dim, [2 * dpr, 3 * dpr], 0.8);
  ctx.restore();
  lastL1 = L1();
  const hill = state.model === 'hillert', rmx = h.rmax, d = state.dim;
  let now;
  if (hill) now = `Зараз: R<sub>max</sub> = ${f3(rmx, 2)} ${RCR}, відхилення від кривої Хіллерта L₁ = ${f3(lastL1, 2)}. ` +
    (rmx > 2.05 ? `Є зерна за межею 2${RCR} — стаціонарний стан ще не досягнуто.` : lastL1 < 0.1 ? 'Розподіл лежить на стаціонарній кривій.' : 'Розподіл ще наближається до стаціонарного.');
  else now = `Зараз: відхилення від розподілу Релея L₁ = ${f3(lastL1, 2)}. ` + (lastL1 < 0.1 ? 'Розподіл близький до релеївського.' : 'Розподіл ще відрізняється від релеївського.');
  const axisNote = byCr ? `Вісь u = R/${RCR} — природна змінна теорії.` : `Вісь x = R/⟨R⟩: так зручніше порівнювати з експериментом, бо ${RCR} прямо не вимірюється.`;
  setCaption('histCaption', {
    legend: [
      { info: 'lg_model', kind: 'bar', color: COL.p, label: 'модель' },
      { info: 'lg_init', kind: 'bar', color: COL.init, label: 'старт' },
      { info: 'lg_PH', kind: 'dash', color: COL.h, thick: hill, label: `Хіллерт P(u), β = ${d}${hill ? ' · поточна теорія' : ''}` },
      { info: 'lg_PR', kind: 'dash', color: COL.g, thick: !hill, label: `Релей${hill ? '' : ' · поточна теорія'}` },
      ...(byCr && hill ? [{ info: 'lg_u2', kind: 'vline', color: COL.dim, label: 'u = 2' }] : [])
    ],
    now: now + (outN > 0 ? ` За межею графіка (${byCr ? 'u' : 'x'} &gt; ${U}) — ${outN.toLocaleString('uk-UA')} ${grainWord(outN)} (${f3(100 * outN / sim.n, outN / sim.n < 1e-3 ? 3 : 1)} %).` : ''),
  });
}
/* панель ii: du²/dτ = (dR²/dt)/(dR_cr²/dt) − u² */
function drawRate() {
  const P = beginPlot($('rateGraph')); const { ctx, dpr } = P;
  const th = theory(), rho = rhoNow(), hasRho = Number.isFinite(rho);
  const rateU = u => state.model === 'hillert' ? 2 * sim.alpha * (u - 1) : (state.dim === 2 ? u * u - 1 : 2 * (u * u - 1));
  const xs = []; for (let k = 0; k <= 200; k++) xs.push(3 * k / 200);
  const yTh = xs.map(u => rateU(u) / th.rho - u * u), yMe = xs.map(u => rateU(u) / rho - u * u);
  const A = axes(P, { xMin: 0, xMax: 3, yMin: -4, yMax: 1.5, xLabel: 'u = R/R_cr', yLabel: 'du²/dτ', pL: 46 });
  clip(P, A);
  hline(ctx, A, 0, COL.dim, [], 0.7);
  line(ctx, xs, yTh, A.X, A.Y, COL.th, 2 * dpr, [7 * dpr, 4 * dpr]);
  if (hasRho) line(ctx, xs, yMe, A.X, A.Y, state.model === 'hillert' ? COL.h : COL.g, 2.2 * dpr);
  // вибірка зерен
  const step = Math.max(1, Math.floor(sim.n / 400)), rc = sim.rcr();
  ctx.globalAlpha = 0.5;
  if (hasRho) for (let i = 0; i < sim.n; i += step) { const u = Math.sqrt(sim.s[i]) / rc; if (u < 3) dot(ctx, A.X(u), A.Y(rateU(u) / rho - u * u), 2.2 * dpr, COL.p); }
  ctx.globalAlpha = 1;
  if (state.model === 'hillert') { vline(ctx, A, 2, COL.th, [2 * dpr, 3 * dpr], 0.5); }
  ctx.restore();
  const g = 2 * sim.alpha / rho;
  const kTh = state.dim === 2 ? 'k₂ = Mσ' : 'k₃ = 2Mσ';
  if (state.model === 'hillert') {
    const now = !hasRho ? `Швидкість росту ${RCR}² ще вимірюється — крива з'явиться за кілька кроків.`
      : `Зараз γ = ${f3(g, 2)}` + (near(g, 4, 0.04) ? ' ≈ 4: зерна рухаються так, як у стаціонарі.'
        : g < 4 ? ` &lt; 4: ${RCR} росте швидше за стаціонарний темп, du²/dτ &lt; 0 для всіх u — усі зерна зменшуються відносно ${RCR}.`
        : ` &gt; 4: ${RCR} росте повільніше за стаціонарний темп, і найбільші зерна ще ростуть відносно нього.`);
    setCaption('rateCaption', {
      legend: [
        { info: 'lg_rateH', kind: 'line', color: COL.h, thick: true, label: 'з виміряним γ' },
        { info: 'lg_rateH0', kind: 'dash', color: COL.th, label: 'стаціонар, γ₀ = 4' },
        { info: 'lg_dots', kind: 'dot', color: COL.p, label: 'окремі зерна' },
        { info: 'lg_u2', kind: 'vline', color: COL.th, label: 'u = 2' }
      ],
      now,
    });
  } else {
    const now = !hasRho ? `Швидкість росту ${RCR}² ще вимірюється — крива з'явиться за кілька кроків.`
      : `Зараз d${RCR}²/dt = ${f3(rho, 3)} · теорія ${f3(th.rho, 0)}` + (near(rho, th.rho, 0.05) ? ': швидкість вийшла на теоретичну — усі зерна зсуваються однаково, du²/dτ = −1.' : ': швидкість ще відрізняється від теоретичної — перехідна стадія.');
    setCaption('rateCaption', {
      legend: [
        { info: 'lg_rateG', kind: 'line', color: COL.g, thick: true, label: 'з виміряною швидкістю' },
        { info: 'lg_rateG0', kind: 'dash', color: COL.th, label: `з теоретичною, ${kTh}` },
        { info: 'lg_dots', kind: 'dot', color: COL.p, label: 'окремі зерна' }
      ],
      now,
    });
  }
}
function drawKin() {
  const P = beginPlot($('kinGraph')); const { ctx, dpr } = P;
  const v = state.kin, th = theory(), T = rec.t, tMax = Math.max(1, T[T.length - 1]);
  if (v === 'r2') {
    const ys = rec.rc2, yEnd = ys[ys.length - 1] + th.rho * (tMax - T[T.length - 1]), hi = Math.max(...ys, yEnd) * 1.08;
    const A = axes(P, { xMin: 0, xMax: tMax, yMin: 0, yMax: hi, xLabel: 't, R₀²/Mσ', yLabel: 'R_cr²' });
    clip(P, A);
    const tl = T[T.length - 1], yl = ys[ys.length - 1];
    line(ctx, [0, tMax], [yl - th.rho * tl, yl + th.rho * (tMax - tl)], A.X, A.Y, COL.th, 1.6 * dpr, [7 * dpr, 4 * dpr]);
    line(ctx, T, ys, A.X, A.Y, COL.p, 2 * dpr);
    line(ctx, T, rec.mean.map((x, k) => x * x * rec.rc2[k]), A.X, A.Y, COL.dim, 1.4 * dpr);
    ctx.restore();
    const rhoN = rhoNow(), same = state.model === 'hillert' && state.dim === 2;
    setCaption('kinCaption', {
      legend: [
        { info: 'lg_rc2', kind: 'line', color: COL.p, thick: true, label: `${RCR}²(t)` },
        { info: 'lg_mean2', kind: 'line', color: COL.dim, label: same ? '⟨R⟩²(t) — збігається' : '⟨R⟩²(t)' },
        { info: 'lg_slope', kind: 'dash', color: COL.th, label: `теоретичний нахил ${f3(th.rho, 2)}·Mσ` }
      ],
      now: Number.isFinite(rhoN) ? `Зараз нахил ${f3(rhoN, 3)} · теорія ${f3(th.rho, 2)}` + (near(rhoN, th.rho, 0.05) ? ' — вийшов на теоретичний.' : ' — ще не встановився.') : 'Нахил ще вимірюється.',
    });
  } else if (v === 'rate') {
    const tEnd = rec.tau[rec.tau.length - 1], xs = [], ys = [];
    for (let k = 1; k <= 60; k++) { const tau = Math.max(0.25, tEnd) * k / 60; if (tau > tEnd) break; xs.push(tau); ys.push(rhoAt(tau) / th.rho); }
    const A = axes(P, { xMin: 0, xMax: Math.max(0.5, tEnd), yMin: 0, yMax: Math.max(1.6, ...ys.filter(Number.isFinite)) * 1.05, xLabel: 'τ = ln(R_cr²/R_cr0²)', yLabel: '(dR_cr²/dt) / теорія' });
    clip(P, A);
    hline(ctx, A, 1, COL.th, [7 * dpr, 4 * dpr], 0.9);
    line(ctx, xs, ys, A.X, A.Y, COL.p, 2 * dpr);
    ctx.restore();
    const lastR = ys.filter(Number.isFinite).slice(-1)[0];
    setCaption('kinCaption', {
      legend: [
        { info: 'lg_ratio', kind: 'line', color: COL.p, thick: true, label: `(d${RCR}²/dt) / теорія · вікно Δτ = 0.25` },
        { kind: 'dash', color: COL.th, label: 'теорія = 1' }
      ],
      now: Number.isFinite(lastR) ? `Зараз ${f3(lastR, 2)} від теоретичної швидкості при τ = ${f3(tEnd, 2)}.` : 'Швидкість ще вимірюється.',
    });
  } else {
    // подвійна логарифмічна шкала: N ∝ t^(−d/2) — пряма з нахилом −d/2
    const pT = -state.dim / 2, lx = [], ly = [];
    for (let k = 0; k < T.length; k++) if (T[k] > 0) { lx.push(Math.log10(T[k])); ly.push(Math.log10(rec.n[k])); }
    if (lx.length < 3) { axes(P, { xMin: 0, xMax: 1, yMin: 0, yMax: 1, xLabel: 'lg t', yLabel: 'lg N' }); setCaption('kinCaption', { now: 'Даних ще замало.' }); return; }
    // плато на початку (N ще не змінюється) не показуємо: вісь t починається там, де N впала на 5 %
    const yN0 = ly[0], x1 = lx[lx.length - 1], y1 = ly[ly.length - 1];
    let k0 = ly.findIndex(y => y < yN0 - Math.log10(1 / 0.95)); if (k0 < 0) k0 = 0;
    const x0 = Math.min(lx[k0] - 0.3, x1 - 0.5);
    // виміряний нахил — МНК на точках, де lg N пройшов другу половину свого спаду
    const yMid = (yN0 + y1) / 2; let xm = x1, sx = 0, sy = 0, sxx = 0, sxy = 0, c = 0;
    for (let k = 0; k < lx.length; k++) if (ly[k] <= yMid) { if (lx[k] < xm) xm = lx[k]; sx += lx[k]; sy += ly[k]; sxx += lx[k] * lx[k]; sxy += lx[k] * ly[k]; c++; }
    const slope = c > 4 ? (c * sxy - sx * sy) / (c * sxx - sx * sx) : NaN;
    const A = axes(P, { xMin: x0, xMax: x1 + 0.05 * (x1 - x0), yMin: Math.floor(Math.min(...ly) * 2) / 2 - 0.1, yMax: Math.log10(rec.n[0]) + 0.15, xLabel: 'lg t,  t в R₀²/Mσ', yLabel: 'lg N' });
    clip(P, A);
    line(ctx, [x0, x1 + 0.05 * (x1 - x0)], [y1 + pT * (x0 - x1), y1 + pT * 0.05 * (x1 - x0)], A.X, A.Y, COL.th, 1.6 * dpr, [7 * dpr, 4 * dpr]);
    vline(ctx, A, xm, COL.dim, [2 * dpr, 3 * dpr], 0.5);
    line(ctx, lx, ly, A.X, A.Y, COL.p, 2 * dpr); ctx.restore();
    setCaption('kinCaption', {
      legend: [
        { info: 'lg_N', kind: 'line', color: COL.p, thick: true, label: 'N(t)' },
        { info: 'lg_Nth', kind: 'dash', color: COL.th, label: `нахил −d/2 = ${sgn(pT, 1)}` },
        { info: 'lg_fit', kind: 'vline', color: COL.dim, label: 'початок підгонки' }
      ],
      now: `Виміряний нахил ${Number.isFinite(slope) ? sgn(slope, 2) : '—'} · теорія ${sgn(pT, 1)}` + (Number.isFinite(slope) ? (near(slope, pT, 0.07) ? ' — збігаються.' : ' — асимптотика ще не встановилася.') : '.'),
    });
  }
}
function drawTraj() {
  const P = beginPlot($('trajGraph')); const { ctx, dpr } = P;
  const tauMax = Math.max(0.5, rec.tau[rec.tau.length - 1]);
  const A = axes(P, { xMin: 0, xMax: tauMax, yMin: 0, yMax: 3, xLabel: 'τ = ln(R_cr²/R_cr0²)', yLabel: 'u = R/R_cr', pL: 46 });
  clip(P, A);
  if (state.model === 'hillert') hline(ctx, A, 2, COL.h, [5 * dpr, 4 * dpr], 0.7);
  hline(ctx, A, 1, COL.dim, [2 * dpr, 3 * dpr], 0.6);
  let k = 0;
  for (const [id, pts] of track.data) {
    if (pts.length < 2) continue;
    const hue = 260 + 60 * (k++ / 40);
    line(ctx, pts.map(p => p[0]), pts.map(p => p[1]), A.X, A.Y, `hsl(${hue},45%,52%)`, 1.2 * dpr);
  }
  ctx.restore();
  const alive = sim._trk ? sim._trk.length : track.data.size;
  const hillT = state.model === 'hillert';
  setCaption('trajCaption', {
    legend: [
      { info: 'lg_traj', kind: 'line', color: 'hsl(290,45%,52%)', thick: true, label: '40 зерен з різним часом життя' },
      ...(hillT ? [{ info: 'lg_u2', kind: 'dash', color: COL.h, label: 'u = 2' }] : []),
      { info: 'lg_u1', kind: 'dash', color: COL.dim, label: `u = 1, тобто R = ${RCR}` }
    ],
    now: alive > 0 ? `Зараз живі ${alive} з ${track.data.size} відстежуваних зерен.` : 'Усі відстежувані зерна вже зникли — лишилися лише найбільші зерна ансамблю.',
  });
}
function updateStats() {
  const m = sim.moments(), rc = sim.rcr(m), th = theory(), rho = rhoNow();
  $('st_t').textContent = f3(sim.t, 2);
  $('st_N').textContent = sim.n;
  $('st_rc').textContent = f3(rc / rec.rc0, 2);
  $('st_mean').textContent = `${f3(m.m1 / rc)} · ${f3(th.meanOverCr)}`;
  $('st_max').textContent = `${f3(rec.rmax[rec.rmax.length - 1], 2)} · ${Number.isFinite(th.maxOverCr) ? '2' : '∞'}`;
  $('st_slope').textContent = `${Number.isFinite(rho) ? f3(rho, 3) : '—'} · ${f3(th.rho, 2)}`;
  $('st_L1').textContent = f3(Number.isFinite(lastL1) ? lastL1 : L1(), 3);
  $('st_gamma').textContent = state.model === 'hillert' && Number.isFinite(rho) ? `${f3(2 * sim.alpha / rho, 2)} · 4` : '—';
  $('progressLine').innerHTML = `τ = ln(R<sub>cr</sub>²/R<sub>cr0</sub>²) = <b>${f3(rec.tau[rec.tau.length - 1], 2)}</b> · зерен: ${sim.n} з ${sim.N0} · кроків: ${sim.steps.toLocaleString('uk-UA')}`;
}
function updatePill() { const p = $('statusPill'); p.classList.toggle('ready', state.running); $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE'; }
function redrawAll() { drawHist(); drawRate(); drawKin(); drawTraj(); updateStats(); }

/* підсвічування назв кольорів у підписах */
const CAP_IDS = ['histCaption', 'rateCaption', 'kinCaption', 'trajCaption'];
const CW = '[а-яіїєґ]*';
const CAP_RULES = [
  [new RegExp(`(?<![а-яіїєґ])[Сс]ин(?:ій|я|і|іх|ю|ього)(?![а-яіїєґ])`, 'g'), COL.h],
  [new RegExp(`(?<![а-яіїєґ])[Фф]іолетов${CW}`, 'g'), COL.p],
  [new RegExp(`(?<![а-яіїєґ])[Тт]еракотов${CW}`, 'g'), COL.g],
  [new RegExp(`(?<![а-яіїєґ])[Зз]елен${CW}`, 'g'), COL.th],
  [new RegExp(`(?<![а-яіїєґ])[Сс]ір(?:і|ий|а|е)(?![а-яіїєґ])`, 'g'), '#86868b']
];
const CAP_NOUN = ' (?:пунктир|точки|крива|кривою|лінії|лінія|стовпчики|вертикаль)';
function colorizeText(txt) { for (const [re, col] of CAP_RULES) txt = txt.replace(new RegExp(re.source + `(${CAP_NOUN})?`, 'g'), m => `<span class="cw" style="color:${col}">${m}</span>`); return txt; }
function colorizeCaps() { for (const id of CAP_IDS) { const el = $(id); if (!el || el.innerHTML === el._done) continue; el.innerHTML = el.innerHTML.replace(/(<[^>]+>)|([^<]+)/g, (m, tag, txt) => tag ? tag : colorizeText(txt)); el._done = el.innerHTML; } }

/* ============================================================
   КЕРУВАННЯ
   ============================================================ */
let scenDD, modelDD, dimDD, initDD;
function syncControls() {
  scenDD.setValue(state.scen); modelDD.setValue(state.model); dimDD.setValue(String(state.dim)); initDD.setValue(state.init);
  $('N_slider').value = state.Nidx; $('N_val').textContent = NS[state.Nidx].toLocaleString('uk-UA');
  $('speed_slider').value = state.speedIdx; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×';
  $('histSub').textContent = `· ${state.model === 'hillert' ? 'Хіллерт' : 'Гусак–Ту'}, ${state.dim}D`;
}
function stopAll() { state.running = false; updatePill(); }
function fullReset() { stopAll(); hideStopBar(); setLocked(false); rebuild(); syncControls(); }
/* Кінець прогону: смуга на всю ширину внизу екрана, видно з будь-якого місця сторінки;
   зникає після «Скинути» або хрестика. */
let stopBar = null;
function showStopBar() {
  if (!stopBar) {
    stopBar = document.createElement('div'); stopBar.className = 'stop-bar'; stopBar.setAttribute('role', 'status');
    stopBar.innerHTML = '<span class="sb-text"><b>Прогін завершено: лишилось 300 зерен.</b> Далі гістограма надто шумна. Щоб пройти далі за τ, натисніть «Скинути» і збільште N₀.</span><button type="button" class="sb-reset">↻ Скинути</button><button type="button" class="sb-close" aria-label="Закрити">×</button>';
    document.body.appendChild(stopBar);
    stopBar.querySelector('.sb-reset').addEventListener('click', fullReset);
    stopBar.querySelector('.sb-close').addEventListener('click', hideStopBar);
  }
  requestAnimationFrame(() => stopBar.classList.add('show'));
}
function hideStopBar() { if (stopBar) stopBar.classList.remove('show'); }
function matchScen() { const p = SCENARIOS.find(q => q.model === state.model && q.dim === state.dim && q.init === state.init); return p ? p.value : 'custom'; }
function applyScenario(v) {
  const p = SCENARIOS.find(q => q.value === v);
  if (!p || !p.model) { state.scen = 'custom'; return; }
  Object.assign(state, { scen: v, model: p.model, dim: p.dim, init: p.init }); fullReset();
}
/* Після «Старт» сценарій, теорія, вимірність, початок і N₀ заблоковані, щоб дослід не змінився посеред прогону;
   розблоковує їх лише «Скинути» (пауза — ні). Швидкість часу й перемикачі графіків лишаються доступними. */
const LOCK_REASON = 'Змінюється лише до старту. Натисніть «Скинути».';
function setLocked(L) {
  state.locked = L;
  for (const d of [scenDD, modelDD, dimDD, initDD]) if (d) { d.setDisabled(L); d.element.title = L ? LOCK_REASON : ''; }
  const sl = $('N_slider'), blk = sl.closest('.slider-block');
  sl.disabled = L; blk.classList.toggle('is-locked', L); blk.style.opacity = L ? 0.4 : ''; blk.title = L ? LOCK_REASON : '';
}
function bigNToast() {
  const N = NS[state.Nidx]; if (N < NBIG || !window.labToast) return;
  labToast($('N_slider'), `${N.toLocaleString('uk-UA')} зерен: прогін ${N >= 3e6 ? 'може тривати кілька хвилин' : 'триває до хвилини'}`, 3500);
}
function exportCSV() {
  let out = `# model 5.1 grain growth (mean field): theory=${state.model}, dim=${state.dim}, init=${state.init}, N0=${sim.N0}, units M*sigma=1, seed=12345, time_step=0.002*Rcr^2, steps=${sim.steps}, R_correction_factor=${Math.sqrt(sim.corr).toPrecision(8)}\n# kinetics\nt,tau,Rcr2,N,Rmax_over_Rcr,Rmean_over_Rcr,dRcr2dt\n`;
  for (let k = 0; k < rec.t.length; k++) out += [rec.t[k], rec.tau[k], rec.rc2[k], rec.n[k], rec.rmax[k], rec.mean[k], rhoAt(rec.tau[k])].map(v => Number.isFinite(+v) ? (+v).toPrecision(6) : '').join(',') + '\n';
  const mC = sim.moments(), rcC = sim.rcr(mC), rmC = Math.sqrt(smaxNow());
  const UC = Math.max(3, Math.ceil(1.02 * Math.max(rmC / rcC, rmC / mC.m1))), h = sim.normHist(20 * UC, UC);   // охоплює всі зерна
  out += `# histogram at t=${sim.t}, range 0..${UC} in both variables covers all grains\nu_center,P_sim_by_Rcr,P_Hillert,P_Rayleigh_by_Rcr,x_center,P_sim_by_mean,P_Hillert_by_mean,P_Rayleigh\n`;
  for (let k = 0; k < h.nb; k++) { const u = (k + 0.5) * h.umax / h.nb; out += [u, h.byCr[k], hillU(u), rayU(u), u, h.byMean[k], hillX(u), rayX(u)].map(v => Number.isFinite(+v) ? (+v).toPrecision(6) : '').join(',') + '\n'; }
  const url = URL.createObjectURL(new Blob([out], { type: 'text/csv' }));
  const a = document.createElement('a'); a.href = url; a.download = `grain_growth_${state.model}_${state.dim}D.csv`; a.click(); setTimeout(() => URL.revokeObjectURL(url), 1000);
}
function savePNG(id) { const a = document.createElement('a'); a.download = id + '.png'; a.href = window.labExportShot ? labExportShot($(id), redrawAll) : $(id).toDataURL('image/png'); a.click(); }

let docsRendered = false, katexTries = 0;
function renderDocsFormulas() {
  if (docsRendered) return;
  if (typeof katex === 'undefined') { if (katexTries++ < 15) setTimeout(renderDocsFormulas, 200); return; }
  document.querySelectorAll('.docs-content .formula-block[data-tex]').forEach(el => { try { katex.render(el.getAttribute('data-tex'), el, { throwOnError: false, displayMode: true }); } catch (_) {} });
  docsRendered = true;
}
function switchPage(id) {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b => b.classList.toggle('active', b.dataset.page === id));
  document.querySelectorAll('.page').forEach(p => p.classList.toggle('active', p.id === 'page-' + id));
  if (id === 'docs') { renderDocsFormulas(); window.scrollTo({ top: 0, behavior: 'instant' }); } else state.needs = true;
}
function setupDocsToc() {
  const sections = Array.from(document.querySelectorAll('.docs-content section[id]')), links = Array.from(document.querySelectorAll('#docsTocList a'));
  addEventListener('scroll', () => {
    if (!$('page-docs').classList.contains('active')) return;
    const sy = window.scrollY + 100; let act = sections[0].id;
    for (const s of sections) if (s.offsetTop <= sy) act = s.id;
    links.forEach(a => a.classList.toggle('active', a.getAttribute('href') === '#' + act));
  }, { passive: true });
  links.forEach(a => a.addEventListener('click', e => { e.preventDefault(); const t = document.querySelector(a.getAttribute('href')); if (t) t.scrollIntoView({ behavior: 'smooth', block: 'start' }); }));
}
function bindUI() {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b => b.addEventListener('click', () => switchPage(b.dataset.page)));
  modelDD = buildCustomDropdown({ options: MODEL_OPTIONS, value: state.model, onChange: v => { state.model = v; state.scen = matchScen(); fullReset(); } });
  dimDD = buildCustomDropdown({ options: DIM_OPTIONS, value: String(state.dim), onChange: v => { state.dim = +v; state.scen = matchScen(); fullReset(); } });
  initDD = buildCustomDropdown({ options: INIT_OPTIONS, value: state.init, onChange: v => { state.init = v; state.scen = matchScen(); fullReset(); } });
  scenDD = buildCustomDropdown({ options: SCENARIOS, value: state.scen, onChange: applyScenario });
  $('scenMount').appendChild(scenDD.element);
  $('modelMount').appendChild(modelDD.element); $('dimMount').appendChild(dimDD.element); $('initMount').appendChild(initDD.element);
  $('startBtn').addEventListener('click', () => {
    if (sim.n <= NMIN) { showStopBar(); return; }
    state.running = true; setLocked(true); updatePill();
  });
  $('pauseBtn').addEventListener('click', stopAll);
  $('resetBtn').addEventListener('click', fullReset);
  $('csvBtn').addEventListener('click', exportCSV);
  $('N_slider').addEventListener('input', () => { $('N_val').textContent = NS[+$('N_slider').value].toLocaleString('uk-UA'); });
  $('N_slider').addEventListener('change', () => { state.Nidx = +$('N_slider').value; fullReset(); bigNToast(); });
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×'; });
  for (const [id, key] of [['histToggle', 'hist'], ['kinToggle', 'kin']])
    document.querySelectorAll(`#${id} button`).forEach(b => b.addEventListener('click', () => { document.querySelectorAll(`#${id} button`).forEach(x => x.classList.toggle('active', x === b)); state[key] = b.dataset.view; state.needs = true; }));
  for (const [btn, cv] of [['pngHistBtn', 'histGraph'], ['pngRateBtn', 'rateGraph'], ['pngKinBtn', 'kinGraph'], ['pngTrajBtn', 'trajGraph']]) $(btn).addEventListener('click', () => savePNG(cv));
  attachInfo(); setupDocsToc();
  addEventListener('resize', () => { state.needs = true; });
}
let frame = 0, lastDraw = 0;
function loop() {
  requestAnimationFrame(loop);
  if (!$('page-sim').classList.contains('active')) return;
  if (state.running) {
    const t0 = performance.now(), n = speedSteps();
    for (let k = 0; k < n; k++) { sim.step(); record(); if (sim.n <= NMIN) { state.running = false; state.needs = true; updatePill(); showStopBar(); break; } if (performance.now() - t0 > 25) break; }
    { const tn = performance.now(); if (tn - lastDraw >= (sim.n > 1e6 ? 150 : 30)) { redrawAll(); lastDraw = tn; } }
  } else if (state.needs) { redrawAll(); state.needs = false; }
}
bindUI();
applyScenario('h2');
loop();

(function () {
  const btn = document.createElement('button');
  btn.type = 'button'; btn.className = 'to-top'; btn.setAttribute('aria-label', 'Нагору'); btn.innerHTML = '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 19V5"/><path d="M5 12l7-7 7 7"/></svg>';
  document.body.appendChild(btn);
  btn.addEventListener('click', () => window.scrollTo({ top: 0, behavior: 'smooth' }));
  const upd = () => btn.classList.toggle('show', window.scrollY > 700);
  window.addEventListener('scroll', upd, { passive: true }); upd();
})();
