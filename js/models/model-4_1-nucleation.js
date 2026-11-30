'use strict';
/* ============================================================
   ДВИГУН МОДЕЛІ 4.1 · СТОХАСТИЧНЕ ЗАРОДКОУТВОРЕННЯ
   Класична теорія зародження (CNT) як марковський процес
   народження–загибелі для розміру кластера n (кількість частинок).
   Одиниці: k_B T = 1, час у одиницях 1/k₀.
   ============================================================ */
let _s = 88172645;
function seedRNG(s) { _s = (s >>> 0) || 1; }
function rnd() { _s ^= _s << 13; _s >>>= 0; _s ^= _s >> 17; _s ^= _s << 5; _s >>>= 0; return _s / 4294967296; }

class Nucleation {
  /* o: {dmu, B, d, k0, walkers, seed} */
  init(o) {
    Object.assign(this, o);
    if (o.seed !== undefined) seedRNG(o.seed);
    this.p = (this.d - 1) / this.d;              // показник поверхневого доданка
    this.nStar = this.criticalSize();
    this.dG_star = this.dG(this.nStar);
    this.nAbs = Math.max(Math.ceil(3 * this.nStar), Math.ceil(this.nStar) + 25);  // поглинальна межа
    this.buildTables();
    this.reset();
  }

  /* --- термодинаміка --- */
  dG(n) { return -this.dmu * n + this.B * Math.pow(n, this.p); }
  criticalSize() {
    return this.d === 2 ? Math.pow(this.B / (2 * this.dmu), 2)
                        : Math.pow(2 * this.B / (3 * this.dmu), 3);
  }
  dG2(n) {                                        // друга похідна в критичній точці
    return this.d === 2 ? -0.25 * this.B * Math.pow(n, -1.5)
                        : -(2 / 9) * this.B * Math.pow(n, -4 / 3);
  }
  kPlus(n) { return this.k0 * Math.pow(n, this.p); }
  kMinus(n) { return n <= 1 ? 0 : this.kPlus(n - 1) * Math.exp(this.dG(n) - this.dG(n - 1)); }

  buildTables() {
    const M = this.nAbs;
    this.kp = new Float64Array(M + 2);
    this.km = new Float64Array(M + 2);
    this.Neq = new Float64Array(M + 2);
    for (let n = 1; n <= M + 1; n++) {
      this.kp[n] = this.kPlus(n);
      this.km[n] = this.kMinus(n);
      this.Neq[n] = Math.exp(-this.dG(n));
    }
    // точні величини для ланцюга народження–загибелі
    // середній час першого досягнення n_abs зі стану 1 (відбивна межа при n = 1):
    //   τ = Σ_{n=1}^{M-1} [1/(k₊(n)·N_eq(n))] · Σ_{m=1}^{n} N_eq(m)
    let cum = 0, tau = 0, denom = 0;
    this.pReach = new Float64Array(M + 2);
    for (let n = 1; n < M; n++) {
      cum += this.Neq[n];
      const w = 1 / (this.kp[n] * this.Neq[n]);
      tau += w * cum;
      denom += w;
    }
    this.tauTheory = tau;
    // ймовірність із n досягти n_abs раніше, ніж повернутись до 1
    let part = 0;
    for (let n = 1; n < M; n++) { this.pReach[n] = part / denom; part += 1 / (this.kp[n] * this.Neq[n]); }
    this.pReach[M] = 1;
    this.Jexact = 1 / denom;                       // стаціонарний потік (Беккер–Дерінг)
    // формула Зельдовича
    const Z = Math.sqrt(Math.abs(this.dG2(this.nStar)) / (2 * Math.PI));
    this.Z = Z;
    this.Jcnt = Z * this.kPlus(this.nStar) * Math.exp(-this.dG_star);
    this.Zsub = cum;                               // Σ N_eq по підкритичних
  }

  /* --- стохастичний ансамбль --- */
  reset() {
    const W = this.walkers;
    this.n = new Int32Array(W).fill(1);
    this.tw = new Float64Array(W);                 // власний годинник кожного блукача
    this.time = 0;
    this.events = 0;
    this.totalTime = 0;
    this.hist = new Float64Array(this.nAbs + 2);   // час перебування в кожному розмірі
    this.firstPassage = [];
    this.tStart = new Float64Array(W);
    this.traj = Array.from({ length: Math.min(W, 6) }, () => []);
    this.maxReached = 1;
  }

  /* Просування ансамблю до часу T (точний алгоритм Гіллеспі для кожного блукача) */
  advanceTo(T) {
    const W = this.walkers, M = this.nAbs;
    for (let i = 0; i < W; i++) {
      let n = this.n[i], t = this.tw[i];
      while (t < T) {
        const a = this.kp[n], b = this.km[n], R = a + b;
        const dt = -Math.log(1 - rnd()) / R;
        const tNext = Math.min(t + dt, T);
        this.hist[n] += tNext - t;                 // час перебування
        this.totalTime += tNext - t;
        if (t + dt > T) { t = T; break; }
        t += dt;
        n = rnd() < a / R ? n + 1 : Math.max(1, n - 1);
        if (n > this.maxReached) this.maxReached = n;
        if (i < this.traj.length) {                    // кільцевий буфер, щоб траєкторії лишались свіжими
          const tr = this.traj[i];
          tr.push([t, n]);
          if (tr.length > 4000) tr.splice(0, 1000);
        }
        if (n >= M) {                              // подія зародження
          this.events++;
          this.firstPassage.push(t - this.tStart[i]);
          this.tStart[i] = t;
          n = 1;                                   // новий кластер на тому самому «майданчику»
          if (i < this.traj.length) this.traj[i].push([t, 1]);
        }
      }
      this.n[i] = n; this.tw[i] = t;
    }
    this.time = T;
  }

  /* виміряні величини */
  rateSim() { return this.totalTime > 0 ? this.events / this.totalTime : 0; }   // подій на одиницю часу на один майданчик
  rateTheory() { return 1 / this.tauTheory; }
  // середній час очікування = сумарний модельний час / кількість подій.
  // Середнє лише за завершеними спробами було б зміщене вниз: довгі очікування
  // на момент зупинки ще не встигли завершитись (цензурування).
  meanFP() { return this.events > 0 ? this.totalTime / this.events : NaN; }
  distribution() {                                  // нормована частка часу за розмірами
    const out = [];
    let s = 0;
    for (let n = 1; n <= this.nAbs; n++) s += this.hist[n];
    for (let n = 1; n <= this.nAbs; n++) out.push(s > 0 ? this.hist[n] / s : 0);
    return out;
  }
}
if (typeof module !== 'undefined') module.exports = { Nucleation, seedRNG, rnd };
/* ============================================================
   buildCustomDropdown — як у rotators2D
   ============================================================ */
function buildCustomDropdown({ options, value, onChange }) {
  const root = document.createElement('div');
  root.className = 'custom-select';

  const trigger = document.createElement('button');
  trigger.type = 'button';
  trigger.className = 'cs-trigger';
  const currentLabel = document.createElement('span');
  currentLabel.className = 'cs-current';
  const arrow = document.createElement('span');
  arrow.className = 'cs-arrow';
  arrow.textContent = '▾';
  trigger.appendChild(currentLabel);
  trigger.appendChild(arrow);

  const panel = document.createElement('div');
  panel.className = 'cs-panel';
  panel.hidden = true;

  const optList = document.createElement('div');
  optList.className = 'cs-options';

  const tipPane = document.createElement('div');
  tipPane.className = 'cs-tooltip-pane';
  const tipTitle = document.createElement('div');
  tipTitle.className = 'cs-tooltip-title';
  const tipBody = document.createElement('div');
  tipBody.className = 'cs-tooltip-body';
  tipPane.appendChild(tipTitle);
  tipPane.appendChild(tipBody);

  panel.appendChild(optList);
  panel.appendChild(tipPane);

  let currentValue = value;
  let isDisabled = false;
  const items = [];

  function showTip(opt) { tipTitle.textContent = opt.label; tipBody.textContent = opt.description; }
  function setTrigger() {
    const opt = options.find(o => o.value === currentValue);
    if (opt) currentLabel.textContent = opt.label;
  }
  function markActive() {
    items.forEach(el => el.classList.toggle('active', el.dataset.value === currentValue));
  }

  options.forEach(opt => {
    const item = document.createElement('div');
    item.className = 'cs-option';
    item.dataset.value = opt.value;
    item.textContent = opt.label;
    item.addEventListener('mouseenter', () => {
      showTip(opt);
      items.forEach(el => el.classList.remove('hovered'));
      item.classList.add('hovered');
    });
    item.addEventListener('click', () => {
      currentValue = opt.value;
      setTrigger(); markActive(); closePanel();
      if (onChange) onChange(opt.value);
    });
    items.push(item);
    optList.appendChild(item);
  });

  function positionPanel() {
    const rect = trigger.getBoundingClientRect();
    panel.style.top = (rect.bottom + 4) + 'px';
    panel.style.left = rect.left + 'px';
    panel.style.minWidth = rect.width + 'px';
    requestAnimationFrame(() => {
      const pr = panel.getBoundingClientRect();
      if (pr.right > window.innerWidth - 12)
        panel.style.left = Math.max(12, window.innerWidth - pr.width - 12) + 'px';
    });
  }
  function openPanel() {
    if (isDisabled) return;
    document.querySelectorAll('.custom-select.open').forEach(el => {
      if (el !== root) { el.classList.remove('open'); el.querySelector('.cs-panel').hidden = true; }
    });
    panel.hidden = false; root.classList.add('open'); positionPanel();
    const opt = options.find(o => o.value === currentValue);
    if (opt) showTip(opt);
  }
  function closePanel() {
    panel.hidden = true; root.classList.remove('open');
    items.forEach(el => el.classList.remove('hovered'));
  }

  trigger.addEventListener('click', () => panel.hidden ? openPanel() : closePanel());
  document.addEventListener('click', e => { if (!root.contains(e.target) && !panel.contains(e.target)) closePanel(); });
  document.addEventListener('keydown', e => { if (e.key === 'Escape' && !panel.hidden) closePanel(); });
  window.addEventListener('scroll', () => { if (!panel.hidden) positionPanel(); }, {passive:true});
  window.addEventListener('resize', () => { if (!panel.hidden) positionPanel(); });

  root.appendChild(trigger);
  root.appendChild(panel);
  setTrigger(); markActive();

  /* «Посилання на цей дослід» (common.js): програмний вибір значення
     з тими самими наслідками, що й клік користувача. */
  root._labGet = () => String(currentValue);
  root._labSet = v => {
    if (isDisabled) return;
    const opt = options.find(o => String(o.value) === String(v));
    if (!opt || opt.value === currentValue) return;
    currentValue = opt.value; setTrigger(); markActive();
    if (onChange) onChange(opt.value);
  };

  return {
    element: root,
    setValue(v) { currentValue = v; setTrigger(); markActive(); },
    getValue() { return currentValue; },
    setDisabled(flag) {
      isDisabled = !!flag;
      root.classList.toggle('cs-disabled', isDisabled);
      if (isDisabled) closePanel();
    }
  };
}

/* ============================================================
   INFO TOOLTIP для слайдерів
   ============================================================ */
const infoTooltipEl = document.createElement('div');
infoTooltipEl.className = 'info-tooltip';
infoTooltipEl.innerHTML = '<div class="it-title"></div><div class="it-desc"></div><div class="it-formula"></div><ul class="it-notes"></ul>';
document.body.appendChild(infoTooltipEl);
// дозволяємо навести курсор на сам тултип (щоб прокрутити), не втрачаючи його
infoTooltipEl.addEventListener('mouseenter', () => { clearTimeout(infoHideTimer); });
infoTooltipEl.addEventListener('mouseleave', hideInfoTooltip);

let infoShowTimer = null, infoHideTimer = null;

function showInfoTooltip(targetEl) {
  const key = targetEl.dataset.info;
  const info = PARAM_INFO[key];
  if (!info) return;
  clearTimeout(infoHideTimer); clearTimeout(infoShowTimer);
  infoShowTimer = setTimeout(() => {
    infoTooltipEl.querySelector('.it-title').textContent = info.title;
    infoTooltipEl.querySelector('.it-desc').textContent = info.desc;
    // Формула через KaTeX (якщо є)
    const fEl = infoTooltipEl.querySelector('.it-formula');
    if (info.formula && typeof katex !== 'undefined') {
      fEl.style.display = '';
      try { katex.render(info.formula, fEl, {throwOnError:false, displayMode:true}); }
      catch(_) { fEl.textContent = info.formula; }
    } else if (info.formula) {
      fEl.style.display = '';
      fEl.textContent = info.formula;
    } else {
      fEl.style.display = 'none';
      fEl.innerHTML = '';
    }
    const ul = infoTooltipEl.querySelector('.it-notes');
    ul.innerHTML = (info.notes || []).map(n => `<li>${n}</li>`).join('');
    // === позиціонування (стійке до масштабу екрана) ===
    const margin = 12, gap = 8;
    const rect = targetEl.getBoundingClientRect();
    // спершу даємо максимум висоти й міряємо природні розміри
    infoTooltipEl.style.maxHeight = (window.innerHeight - 2 * margin) + 'px';
    infoTooltipEl.style.left = '0px';
    infoTooltipEl.style.top = '0px';
    infoTooltipEl.classList.add('visible');
    let tipR = infoTooltipEl.getBoundingClientRect();

    // обираємо сторону (низ/верх) — де більше місця
    const spaceBelow = window.innerHeight - rect.bottom - gap - margin;
    const spaceAbove = rect.top - gap - margin;
    const placeBelow = (tipR.height <= spaceBelow) || (spaceBelow >= spaceAbove);
    let maxH = Math.max(140, placeBelow ? spaceBelow : spaceAbove);
    infoTooltipEl.style.maxHeight = maxH + 'px';
    tipR = infoTooltipEl.getBoundingClientRect(); // переміряти з урахуванням обмеження

    let top = placeBelow ? (rect.bottom + gap) : (rect.top - gap - tipR.height);
    let left = rect.left + rect.width / 2 - tipR.width / 2;
    // жорстко тримаємо в межах вьюпорта (і верх, і низ видимі)
    left = Math.max(margin, Math.min(left, window.innerWidth - margin - tipR.width));
    top  = Math.max(margin, Math.min(top,  window.innerHeight - margin - tipR.height));
    infoTooltipEl.style.left = left + 'px';
    infoTooltipEl.style.top = top + 'px';
  }, 180);
}
function hideInfoTooltip() {
  clearTimeout(infoShowTimer);
  infoHideTimer = setTimeout(() => infoTooltipEl.classList.remove('visible'), 80);
}

function attachInfoTooltips() {
  const targets = document.querySelectorAll(
    '.slider-label .name[data-info], .legend-item[data-info]'
  );
  targets.forEach(el => {
    el.addEventListener('mouseenter', () => showInfoTooltip(el));
    el.addEventListener('mouseleave', hideInfoTooltip);
  });
}

/* ============================================================
   МАЛЮВАННЯ — утиліти
   ============================================================ */
function resizeCanvas(c) {
  const dpr = window.devicePixelRatio || 1;
  const w = Math.round((c.offsetWidth || 500) * dpr), h = Math.round((c.offsetHeight || 280) * dpr);
  if (c.width !== w || c.height !== h) { c.width = w; c.height = h; }
}
function beginPlot(c) {
  resizeCanvas(c);
  const ctx = c.getContext('2d'), dpr = window.devicePixelRatio || 1;
  ctx.setLineDash([]); ctx.globalAlpha = 1;
  ctx.fillStyle = cssv('--surface') || '#f5f5f7';
  ctx.fillRect(0, 0, c.width, c.height);
  return { ctx, W: c.width, H: c.height, dpr };
}
function niceTicks(lo, hi, count = 5) {
  const span = hi - lo; if (!(span > 0)) return [lo];
  const raw = span / count, mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 2.5, 5, 10].map(v => v * mag).find(v => v >= raw) || raw;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9 * step; v += step) out.push(Math.abs(v) < 1e-12 ? 0 : v);
  return out;
}
function fmtTick(v) {
  const a = Math.abs(v);
  if (a === 0) return '0';
  if (a >= 1000) return v.toFixed(0);
  if (a >= 10) return v.toFixed(0);
  return (a < 0.1 ? v.toPrecision(2) : v.toFixed(2)).replace(/(\.\d*?)0+$/, '$1').replace(/\.$/, '');
}
function axes(P, o) {
  const { ctx, W, H, dpr } = P;
  const pL = (o.pL ?? 52) * dpr, pR = (o.pR ?? 18) * dpr, pT = 14 * dpr, pB = 32 * dpr;
  const iW = W - pL - pR, iH = H - pT - pB;
  const lx = o.logX, ly = o.logY;
  const tx = v => lx ? Math.log10(v) : v, ty = v => ly ? Math.log10(v) : v;
  const x0 = tx(o.xMin), x1 = tx(o.xMax), y0 = ty(o.yMin), y1 = ty(o.yMax);
  const X = x => pL + iW * (tx(x) - x0) / (x1 - x0);
  const Y = y => H - pB - iH * (ty(y) - y0) / (y1 - y0);
  ctx.font = `${10 * dpr}px Inter,sans-serif`; ctx.lineWidth = 0.5 * dpr;
  const yt = o.yTicks || (ly ? decadeTicks(o.yMin, o.yMax) : niceTicks(o.yMin, o.yMax));
  const xt = o.xTicks || (lx ? decadeTicks(o.xMin, o.xMax) : niceTicks(o.xMin, o.xMax, 6));
  ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
  for (const v of yt) { const y = Y(v); ctx.strokeStyle = cssv('--line'); ctx.beginPath(); ctx.moveTo(pL, y); ctx.lineTo(W - pR, y); ctx.stroke(); ctx.fillStyle = cssv('--text-mute'); ctx.fillText(fmtTick(v), pL - 5 * dpr, y); }
  ctx.textAlign = 'center'; ctx.textBaseline = 'top';
  for (const v of xt) { const x = X(v); ctx.strokeStyle = cssv('--line'); ctx.beginPath(); ctx.moveTo(x, pT); ctx.lineTo(x, H - pB); ctx.stroke(); ctx.fillStyle = cssv('--text-mute'); ctx.fillText(fmtTick(v), x, H - pB + 5 * dpr); }
  ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 1 * dpr;
  ctx.beginPath(); ctx.moveTo(pL, pT); ctx.lineTo(pL, H - pB); ctx.lineTo(W - pR, H - pB); ctx.stroke();
  ctx.fillStyle = cssv('--text-dim'); ctx.font = `italic ${11 * dpr}px Newsreader,Georgia,serif`;
  ctx.textAlign = 'right'; ctx.textBaseline = 'bottom';
  if (o.xLabel) ctx.fillText(o.xLabel, W - pR, H - 2 * dpr);
  if (o.yLabel) { ctx.save(); ctx.translate(12 * dpr, (H - pB + pT) / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillText(o.yLabel, 0, 0); ctx.restore(); }
  return { X, Y, pL, pR, pT, pB, iW, iH, W, H, dpr };
}
function decadeTicks(lo, hi) {
  const out = [];
  for (let k = Math.floor(Math.log10(lo)); k <= Math.ceil(Math.log10(hi)); k++) { const v = 10 ** k; if (v >= lo * 0.999 && v <= hi * 1.001) out.push(v); }
  return out.length ? out : [lo, hi];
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
function hline(ctx, A, y, color, dash, alpha = 0.8) {
  ctx.strokeStyle = color; ctx.globalAlpha = alpha; ctx.lineWidth = 1.3 * A.dpr; ctx.setLineDash(dash);
  ctx.beginPath(); ctx.moveTo(A.pL, A.Y(y)); ctx.lineTo(A.W - A.pR, A.Y(y)); ctx.stroke();
  ctx.setLineDash([]); ctx.globalAlpha = 1;
}
function vline(ctx, A, x, color, dash, alpha = 0.6) {
  ctx.strokeStyle = color; ctx.globalAlpha = alpha; ctx.lineWidth = 1 * A.dpr; ctx.setLineDash(dash);
  ctx.beginPath(); ctx.moveTo(A.X(x), A.pT); ctx.lineTo(A.X(x), A.H - A.pB); ctx.stroke();
  ctx.setLineDash([]); ctx.globalAlpha = 1;
}
function dot(ctx, x, y, r, fill, stroke, lw) {
  ctx.beginPath(); ctx.arc(x, y, r, 0, Math.PI * 2);
  if (fill) { ctx.fillStyle = fill; ctx.fill(); }
  if (stroke) { ctx.strokeStyle = stroke; ctx.lineWidth = lw || 1.5; ctx.stroke(); }
}
function note(P, A, text, color) {
  if (window.LAB_EXPORT) return; // службові примітки не йдуть у PNG
  const { ctx, dpr } = P;
  ctx.fillStyle = color || cssv('--text-mute'); ctx.font = `${10.5 * dpr}px Inter,sans-serif`;
  ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText(text, A.pL + 8 * dpr, A.pT + 6 * dpr);
}


const DIM_OPTIONS = [
  { value: '2', label: 'Двовимірний зародок (d = 2)',
    description: 'Кластер — пляма на площині: об\'ємний доданок ∝ n, поверхневий ∝ периметру, тобто ∝ √n. Критичний розмір n* = (B/2Δμ)², бар\'єр ΔG* = B²/4Δμ.' },
  { value: '3', label: 'Тривимірний зародок (d = 3)',
    description: 'Кластер — крапля в об\'ємі: поверхневий доданок ∝ n^(2/3). Критичний розмір n* = (2B/3Δμ)³, бар\'єр ΔG* = 4B³/27Δμ². Бар\'єр падає як 1/Δμ², тому швидкість зародження ще різкіше залежить від переохолодження.' }
];
const MODE_NOTES = {
  '2': 'Кластер — пляма на площині: поверхневий доданок росте як периметр, тобто ∝ √n. Активні: Δμ, B, k₀.',
  '3': 'Кластер — крапля в об\'ємі: поверхневий доданок росте як площа, тобто ∝ n^(2/3). Бар\'єр падає з рушійною силою різкіше, як 1/Δμ². Активні: Δμ, B, k₀.'
};
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];          // множник темпу показу
const SPEED_BASE = 100;                              // 1× = 100 одиниць модельного часу за секунду

const PARAM_INFO = {
  dmu: { title: 'Δμ · рушійна сила', desc: 'Виграш вільної енергії на одну частинку при переході в нову фазу, в одиницях k_BT. Це міра переохолодження або пересичення: що більше Δμ, то нижчий бар\'єр і менший критичний зародок.',
    formula: '\\Delta G(n) = -\\Delta\\mu\\,n + B\\,n^{(d-1)/d}', notes: ['Швидкість зародження залежить від Δμ експоненційно', 'При Δμ → 0 бар\'єр прямує до нескінченності'] },
  B: { title: 'B · поверхневий доданок', desc: 'Коефіцієнт при поверхневій енергії: для 2D це 2σ√(πa), для 3D — (36π)^(1/3)σ a^(2/3). Саме він створює бар\'єр: малому зародку невигідно існувати, бо периметр коштує більше, ніж дає об\'єм.',
    formula: '\\Delta G^{*}_{2D} = \\frac{B^2}{4\\Delta\\mu},\\qquad \\Delta G^{*}_{3D} = \\frac{4B^3}{27\\Delta\\mu^2}', notes: [] },
  k0: { title: 'k₀ · частота приєднання', desc: 'Частота, з якою частинка приєднується до одиниці поверхні кластера: k₊(n) = k₀·n^((d−1)/d). Вона задає масштаб часу й лінійно входить у швидкість зародження, не змінюючи бар\'єра.',
    formula: 'k_{+}(n) = k_0\\,n^{(d-1)/d}', notes: ['Час вимірюється в одиницях 1/k₀'] },
  walkers: { title: 'Кількість майданчиків', desc: 'Скільки незалежних кластерів моделюється одночасно. Кожен — окремий марковський ланцюг: він росте, розчиняється, і коли дістається n_abs, це зараховується як подія зародження, після чого майданчик починає спочатку.',
    notes: ['Більше майданчиків — менша статистична похибка', 'Похибка швидкості ≈ 1/√(кількість подій)'] },
  speed: { title: 'Швидкість часу', desc: '1× — 100 одиниць модельного часу за секунду анімації. Скільки одиниць модельного часу минає за секунду анімації. При великому бар\'єрі події рідкісні, тому для статистики потрібен великий множник.',
    notes: ['Алгоритм точний (Гіллеспі), прискорення не впливає на фізику'] },
  obs_dG: { title: 'ΔG(n)', desc: 'Вільна енергія кластера з n частинок: програш на поверхні мінус виграш в об\'ємі. Максимум — критичний розмір.',
    formula: '\\Delta G(n) = -\\Delta\\mu\\, n + B\\, n^{(d-1)/d}', notes: [] },
  obs_walk: { title: 'Кластери', desc: 'Кожна точка — окремий кластер на своєму місці на кривій. Видно, що більшість товчеться біля n = 1, і лише зрідка якийсь випадково долає бар\'єр.', notes: [] },
  obs_nstar: { title: 'n* · критичний розмір', desc: 'Вершина бар\'єра. Кластер меншого розміру радше розчиниться, більшого — радше виросте. Саме тому ймовірність дорости з n* дорівнює приблизно 1/2.',
    formula: 'p(n^{*}) \\approx \\tfrac12', notes: [] },
  obs_dist: { title: 'Розподіл розмірів', desc: 'Частка часу, яку кластери проводять у кожному розмірі. Для підкритичних розмірів вона має збігтися з рівноважним больцманівським розподілом.',
    formula: 'N(n) \\propto e^{-\\Delta G(n)/k_BT}', notes: [] },
  obs_eq: { title: 'Рівноважний розподіл', desc: 'Крива exp(−ΔG(n)/k_BT), нормована на ту саму суму. Поблизу критичного розміру симуляція лежить нижче: там частина кластерів вибуває через поглинальну межу — це і є зміст множника Зельдовича.', notes: [] }
};


/* ============================================================
   СТАН
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = { g: '#0066cc', w: '#c2410c', th: '#1d8348', dim: '#86868b', fit: '#b7791f' };

const state = {
  dmu: 0.3, B: 3, d: 2, k0: 1, walkers: 300,
  speedIdx: 3, running: false, needsRedraw: true,
  sim: new Nucleation(), lastFrame: 0,
  scanView: 'J', points: []          // накопичені точки (Δμ, J_sim) з прогонів
};

function rebuild() {
  state.sim.init({ dmu: state.dmu, B: state.B, d: state.d, k0: state.k0, walkers: state.walkers,
                   seed: (Math.random() * 2 ** 31) | 0 });
  redraw();
}

/* ============================================================
   ПАНЕЛЬ i · ландшафт
   ============================================================ */
function drawMain() {
  const P = beginPlot($('mainCanvas')); const { ctx, dpr } = P;
  const s = state.sim;
  const nMax = s.nAbs;
  const gs = [];
  for (let n = 1; n <= nMax; n++) gs.push(s.dG(n));
  const yMin = Math.min(...gs, 0) - 1, yMax = Math.max(...gs, s.dG_star) + 1.5;
  const A = axes(P, { xMin: 0, xMax: nMax, yMin, yMax, xLabel: 'n · частинок у кластері', yLabel: 'ΔG(n), k_BT', pL: 58 });
  clip(P, A);
  const xs = [], ys = [];
  for (let n = 1; n <= nMax; n++) { xs.push(n); ys.push(s.dG(n)); }
  hline(ctx, A, 0, COL.dim, [3 * dpr, 3 * dpr], 0.4);
  vline(ctx, A, s.nStar, COL.th, [5 * dpr, 4 * dpr], 0.9);
  vline(ctx, A, s.nAbs, COL.dim, [3 * dpr, 4 * dpr], 0.5);
  line(ctx, xs, ys, A.X, A.Y, COL.g, 2.2 * dpr);
  // кластери
  const counts = new Map();
  for (let i = 0; i < s.n.length; i++) counts.set(s.n[i], (counts.get(s.n[i]) || 0) + 1);
  for (const [n, c] of counts) {
    const r = Math.min(7, 2.2 + Math.log2(c) * 1.1) * dpr;
    ctx.globalAlpha = 0.75;
    dot(ctx, A.X(n), A.Y(s.dG(n)), r, 'rgba(194,65,12,0.85)');
  }
  ctx.globalAlpha = 1;
  ctx.restore();
  ctx.fillStyle = COL.th; ctx.font = `italic ${11 * dpr}px Newsreader,Georgia,serif`;
  ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText(`n* = ${s.nStar.toFixed(1)}`, A.X(s.nStar) + 5 * dpr, A.pT + 4 * dpr);
  ctx.fillStyle = cssv('--text-dim');
  ctx.fillText('поглинальна межа', A.X(s.nAbs) - 110 * dpr, A.pT + 4 * dpr);
  note(P, A, `${s.walkers} кластерів · розмір точки ∝ кількості кластерів цього розміру`);
}

/* ============================================================
   ПАНЕЛЬ iv · траєкторії
   ============================================================ */
function drawTraj() {
  const P = beginPlot($('trajGraph')); const { ctx, dpr } = P;
  const s = state.sim;
  const tMax = Math.max(s.time, 1);
  const tMin = Math.max(0, Math.max(...s.traj.map(tr => tr.length ? tr[0][0] : 0), tMax - 4000));
  const A = axes(P, { xMin: tMin, xMax: tMax, yMin: 0, yMax: s.nAbs * 1.05, xLabel: 't', yLabel: 'n' });
  clip(P, A);
  hline(ctx, A, s.nStar, COL.th, [5 * dpr, 4 * dpr], 0.9);
  hline(ctx, A, s.nAbs, COL.dim, [3 * dpr, 4 * dpr], 0.5);
  s.traj.forEach((tr, i) => {
    const seg = tr.filter(p => p[0] >= tMin);
    if (seg.length < 2) return;
    line(ctx, seg.map(p => p[0]), seg.map(p => p[1]), A.X, A.Y,
      `hsl(${(i * 61) % 360} 55% 48% / 0.85)`, 1.3 * dpr);
  });
  ctx.restore();
  note(P, A, `${s.traj.length} прикладів траєкторій · зелена лінія — критичний розмір n*`);
}

/* ============================================================
   ПАНЕЛЬ v · розподіл розмірів
   ============================================================ */
function drawDist() {
  const P = beginPlot($('distGraph')); const { ctx, dpr } = P;
  const s = state.sim;
  const dist = s.distribution();
  const nShow = Math.min(s.nAbs, Math.ceil(s.nStar * 1.6) + 5);
  const eq = [];
  let sE = 0, sD = 0;
  for (let n = 1; n <= nShow; n++) { eq.push(Math.exp(-s.dG(n))); sE += eq[n - 1]; sD += dist[n - 1]; }
  const lo = Math.max(1e-8, Math.min(...eq.map(v => v / sE).filter(v => v > 0)) * 0.5);
  const A = axes(P, { xMin: 1, xMax: nShow, yMin: lo, yMax: 1.4, logY: true, xLabel: 'n', yLabel: 'частка', pL: 58 });
  clip(P, A);
  vline(ctx, A, s.nStar, COL.th, [4 * dpr, 4 * dpr], 0.8);
  const xs = [], ye = [], yd = [];
  for (let n = 1; n <= nShow; n++) { xs.push(n); ye.push(eq[n - 1] / sE); yd.push(sD > 0 ? dist[n - 1] / sD : NaN); }
  line(ctx, xs, ye, A.X, A.Y, COL.th, 1.8 * dpr, [6 * dpr, 4 * dpr]);
  line(ctx, xs, yd.map(v => v > 0 ? v : NaN), A.X, A.Y, COL.g, 1.8 * dpr);
  ctx.restore();
  note(P, A, 'логарифмічна шкала · біля n* симуляція нижча за рівновагу — вплив поглинальної межі');
}

/* ============================================================
   ПАНЕЛЬ vi · скан і перевірка
   ============================================================ */
/* Теоретичні криві залежать лише від (B, k0, d), тому рахуються один раз і кешуються:
   для 3D при малому Δμ критичний зародок сягає тисяч частинок, і перебудова щокадру була б надто дорогою. */
let theoryCache = { key: '', data: null };
function theoryCurve() {
  const key = `${state.B}|${state.k0}|${state.d}`;
  if (theoryCache.key === key) return theoryCache.data;
  const dmus = [], out = [];
  for (let i = 0; i <= 48; i++) dmus.push(0.1 + (1.2 - 0.1) * i / 48);
  for (const dmu of dmus) {
    const t = new Nucleation();
    t.init({ dmu, B: state.B, d: state.d, k0: state.k0, walkers: 1, seed: 1 });
    out.push({ dmu, Jbd: t.Jexact, Jcnt: t.Jcnt, rate: 1 / t.tauTheory });
  }
  theoryCache = { key, data: { dmus, th: out } };
  return theoryCache.data;
}
function drawScan() {
  const P = beginPlot($('scanGraph')); const { ctx, dpr } = P;
  const s = state.sim, v = state.scanView;
  if (v === 'p') {
    const nShow = Math.min(s.nAbs, Math.ceil(s.nStar * 2));
    const A = axes(P, { xMin: 1, xMax: nShow, yMin: 0, yMax: 1.05, xLabel: 'n', yLabel: 'p(n) — ймовірність дорости' });
    clip(P, A);
    vline(ctx, A, s.nStar, COL.th, [5 * dpr, 4 * dpr], 0.9);
    hline(ctx, A, 0.5, COL.dim, [3 * dpr, 3 * dpr], 0.5);
    const xs = [], ys = [];
    for (let n = 1; n <= nShow; n++) { xs.push(n); ys.push(s.pReach[n]); }
    line(ctx, xs, ys, A.X, A.Y, COL.g, 2 * dpr);
    dot(ctx, A.X(s.nStar), A.Y(s.pReach[Math.max(1, Math.round(s.nStar))]), 4.5 * dpr, COL.th, '#fff', 1.4 * dpr);
    ctx.restore();
    note(P, A, 'імовірність, що кластер розміру n досягне межі раніше, ніж повернеться до n = 1');
    $('scanCaption').innerHTML = `Класичне означення критичного зародка: p(n*) ≈ ½. Тут p(n*) = <b>${s.pReach[Math.max(1, Math.round(s.nStar))].toFixed(3)}</b>. Крива обчислена точно для ланцюга народження–загибелі, а не підігнана.`;
    return;
  }
  const { dmus, th } = theoryCurve();
  const arr = v === 'arr';
  const xOf = dmu => arr ? (state.d === 2 ? 1 / dmu : 1 / (dmu * dmu)) : dmu;
  const yLo = Math.max(1e-14, Math.min(...th.map(t => Math.min(t.Jcnt, t.rate))));
  const A = axes(P, {
    xMin: arr ? xOf(1.2) : 0.1, xMax: arr ? xOf(0.1) : 1.2,
    yMin: yLo, yMax: Math.max(...th.map(t => Math.max(t.rate, t.Jcnt))) * 3, logY: true,
    xLabel: arr ? (state.d === 2 ? '1/Δμ' : '1/Δμ²') : 'Δμ, k_BT', yLabel: 'J, подій за одиницю часу', pL: 62
  });
  clip(P, A);
  line(ctx, dmus.map(xOf), th.map(t => t.Jcnt), A.X, A.Y, COL.th, 1.8 * dpr, [6 * dpr, 4 * dpr]);
  line(ctx, dmus.map(xOf), th.map(t => t.rate), A.X, A.Y, COL.g, 2 * dpr);
  for (const p of state.points) {
    if (p.d !== state.d || Math.abs(p.B - state.B) > 1e-9 || Math.abs(p.k0 - state.k0) > 1e-9) continue;
    const x = A.X(xOf(p.dmu)), y = A.Y(p.J);
    const e = p.J / Math.sqrt(Math.max(p.events, 1));
    ctx.strokeStyle = COL.w; ctx.lineWidth = 1.2 * dpr;
    ctx.beginPath(); ctx.moveTo(x, A.Y(Math.max(p.J - e, 1e-15))); ctx.lineTo(x, A.Y(p.J + e)); ctx.stroke();
    dot(ctx, x, y, 3.4 * dpr, COL.w, '#fff', 1.2 * dpr);
  }
  // поточний прогін показуємо одразу, не чекаючи на зміну параметрів
  const s0 = state.sim;
  if (s0.events >= 3) {
    const J = s0.rateSim(), e = J / Math.sqrt(s0.events);
    const x = A.X(xOf(state.dmu));
    ctx.strokeStyle = COL.w; ctx.lineWidth = 1.4 * dpr;
    ctx.beginPath(); ctx.moveTo(x, A.Y(Math.max(J - e, 1e-15))); ctx.lineTo(x, A.Y(J + e)); ctx.stroke();
    dot(ctx, x, A.Y(J), 5 * dpr, COL.w, '#fff', 1.8 * dpr);
  }
  vline(ctx, A, xOf(state.dmu), cssv('--text'), [2 * dpr, 3 * dpr], 0.3);
  ctx.restore();
  const ev = state.sim.events;
  note(P, A, ev >= 3
    ? `синя — 1/τ (те, що вимірює симуляція), зелений пунктир — потік Зельдовича J, точки — прогони (${ev} подій зараз)`
    : `точка з'явиться після 3 подій, зараз ${ev} — підніміть швидкість часу або кількість майданчиків`);
  $('scanCaption').innerHTML = arr
    ? `У координатах ln J від 1/Δμ<sup>${state.d === 2 ? '' : '2'}</sup> класична теорія дає пряму: ln J ≈ ln(Z k₊) − ${state.d === 2 ? 'B²/4' : '4B³/27'}·(1/Δμ<sup>${state.d === 2 ? '' : '2'}</sup>). Саме так в експерименті визначають поверхневу енергію з нахилу.`
    : 'Швидкість зародження змінюється на порядки при невеликій зміні рушійної сили — головна практична риса зародкоутворення. Велика точка — поточний прогін, менші — збережені попередні: змініть Δμ, і результат лишиться на графіку. Дві криві відрізняються сталим множником: симуляція міряє частоту подій на один майданчик (1/τ), а стаціонарний потік J віднесений до одного мономера, тобто менший у Σ N_eq разів.';
}

/* ============================================================
   СТАТИСТИКА
   ============================================================ */
function fmtE(v, d = 3) { return Number.isFinite(v) && v > 0 ? v.toExponential(d) : '—'; }
function updateStats() {
  const s = state.sim;
  const Jsim = s.rateSim(), Jth = 1 / s.tauTheory;
  const relErr = s.events > 0 ? 1 / Math.sqrt(s.events) : NaN;
  $('st_t').textContent = s.time.toFixed(0);
  $('st_events').textContent = s.events;
  $('st_nstar').textContent = s.nStar.toFixed(1);
  $('st_barrier').textContent = s.dG_star.toFixed(2);
  $('st_nmax').textContent = s.maxReached;
  $('st_Z').textContent = fmtE(s.Z, 3);
  $('st_Jsim').innerHTML = s.events ? `${fmtE(Jsim)}<span class="err">± ${(100 * relErr).toFixed(0)}%</span>` : '—';
  $('st_Jth').textContent = fmtE(Jth);
  $('st_Jbd').textContent = fmtE(s.Jexact);
  $('st_Jcnt').textContent = fmtE(s.Jcnt);
  $('st_extra').innerHTML = `Поглинальна межа n<sub>abs</sub> = ${s.nAbs} · ⟨час очікування⟩ = ${Number.isFinite(s.meanFP()) ? s.meanFP().toExponential(3) : '—'} · частка часу при n = 1: ${(s.hist[1] / Math.max(s.totalTime, 1e-9)).toFixed(3)}`;
  // рядок стану: живі числа, за якими одразу видно, чи робочий режим обрано
  const tWait = s.tauTheory, ev = s.walkers / tWait;
  const readable = tWait < 1e6 ? tWait.toExponential(2) : tWait.toExponential(1);
  let verdict = '', color = 'var(--text-mute)';
  if (s.dG_star < 3) { verdict = 'бар\'єр дуже низький — зародження майже безбар\'єрне, статистика набереться миттєво'; color = '#b7791f'; }
  else if (s.dG_star > 20) { verdict = 'бар\'єр завеликий: подій практично не буде — зменште B або збільште Δμ'; color = '#c2410c'; }
  else { verdict = 'робочий діапазон: події трапляються достатньо часто для статистики'; color = '#1d8348'; }
  $('progressLine').innerHTML =
    `n* = <b>${s.nStar.toFixed(1)}</b> частинок · бар'єр ΔG* = <b>${s.dG_star.toFixed(2)} k<sub>B</sub>T</b> · e<sup>−ΔG*</sup> = ${Math.exp(-s.dG_star).toExponential(2)}<br>` +
    `очікуваний час однієї події: <b>${readable}</b> на майданчик, тобто ≈ <b>${ev.toExponential(2)}</b> подій за одиницю часу на всі ${s.walkers} · ` +
    `<span style="color:${color}">${verdict}</span>`;

  const cls = (a, b, tol) => (Number.isFinite(a) && Math.abs(a - b) / Math.abs(b) < tol) ? 'color:#1d8348'
    : (Number.isFinite(a) && Math.abs(a - b) / Math.abs(b) < 2.5 * tol) ? 'color:#b7791f' : 'color:#c2410c';
  const tol = s.events ? Math.max(3 * relErr, 0.02) : 1;
  const rows = [
    ['швидкість J', s.events ? `<span style="${cls(Jsim, Jth, tol)}">${fmtE(Jsim)}</span> ± ${(100 * relErr).toFixed(0)}%` : '—', fmtE(Jth),
     'точний результат для ланцюга: 1/⟨час першого досягнення⟩'],
    ['⟨час очікування⟩', Number.isFinite(s.meanFP()) ? `<span style="${cls(s.meanFP(), s.tauTheory, tol)}">${s.meanFP().toExponential(3)}</span>` : '—', s.tauTheory.toExponential(3),
     'аналітична формула для марковського ланцюга народження–загибелі'],
    ['J Зельдовича / J точне', `<span style="${cls(s.Jcnt / s.Jexact, 1, 0.05)}">${(s.Jcnt / s.Jexact).toFixed(3)}</span>`, '1.000',
     'наближення сідлової точки працює тим краще, чим вищий бар\'єр'],
    ['p(n*)', `<span style="${cls(s.pReach[Math.max(1, Math.round(s.nStar))], 0.5, 0.08)}">${s.pReach[Math.max(1, Math.round(s.nStar))].toFixed(3)}</span>`, '≈ 0.5',
     'імовірність, що критичний зародок виросте, а не розчиниться']
  ];
  $('checkBody').innerHTML = rows.map(r => `<tr><td class="plain">${r[0]}</td><td>${r[1]}</td><td>${r[2]}</td><td>${r[3]}</td></tr>`).join('');
}

function redraw() { drawMain(); drawTraj(); drawDist(); drawScan(); updateStats(); }

/* ============================================================
   ЦИКЛ І КЕРУВАННЯ
   ============================================================ */
function updateStatusPill() {
  $('statusPill').classList.toggle('running', state.running);
  $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE';
}
let frame = 0;
function loop(ts) {
  requestAnimationFrame(loop);
  const dtWall = state.lastFrame ? Math.min((ts - state.lastFrame) / 1000, 0.05) : 0;
  state.lastFrame = ts;
  if (state.running) {
    const t0 = performance.now();
    const target = state.sim.time + SPEEDS[state.speedIdx] * SPEED_BASE * dtWall;
    state.sim.advanceTo(target);
    if (performance.now() - t0 > 40 && state.speedIdx > 0) { /* захист від зависання */ }
    if (++frame % 2 === 0) redraw(); else updateStats();
  } else if (state.needsRedraw) { redraw(); state.needsRedraw = false; }
}

let dimDD;
function savePoint() {
  const s = state.sim;
  if (s.events < 5) return;
  // параметри беремо з самої симуляції, а не зі state: повзунок уже міг змінити state,
  // і точка потрапила б не на своє Δμ
  const pt = { dmu: s.dmu, B: s.B, k0: s.k0, d: s.d, J: s.rateSim(), events: s.events };
  const i = state.points.findIndex(p => p.d === pt.d && Math.abs(p.dmu - pt.dmu) < 1e-9 && Math.abs(p.B - pt.B) < 1e-9 && Math.abs(p.k0 - pt.k0) < 1e-9);
  if (i >= 0) state.points[i] = pt; else state.points.push(pt);
  if (state.points.length > 40) state.points.shift();
}
function mountDropdowns() {
  dimDD = buildCustomDropdown({ options: DIM_OPTIONS, value: String(state.d), onChange: v => {
    savePoint(); state.d = +v; $('modeNote').innerHTML = MODE_NOTES[v]; rebuild();
  }});
  $('dimMount').appendChild(dimDD.element);
  $('modeNote').innerHTML = MODE_NOTES[String(state.d)];
}
function download(href, name) { const a = document.createElement('a'); a.download = name; a.href = href; a.click(); }
function exportCSV() {
  const s = state.sim;
  const head = [`# nucleation: d=${state.d}, dmu=${state.dmu}, B=${state.B}, k0=${state.k0}, walkers=${state.walkers}`,
    `# n*=${s.nStar}, dG*=${s.dG_star}, Z=${s.Z}, J_exact=${s.Jexact}, J_CNT=${s.Jcnt}, rate_theory=${1 / s.tauTheory}`,
    `# sim: t=${s.time}, events=${s.events}, J_sim=${s.rateSim()}`];
  const dist = s.distribution();
  const rows = [];
  for (let n = 1; n <= s.nAbs; n++) rows.push([n, s.dG(n), dist[n - 1], Math.exp(-s.dG(n)), s.pReach[n]].join(','));
  const url = URL.createObjectURL(new Blob([head.join('\n') + '\nn,dG,frac_sim,exp(-dG),p_reach\n' + rows.join('\n')], { type: 'text/csv' }));
  download(url, `nucleation_d${state.d}_dmu${state.dmu}.csv`);
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}
let docsRendered = false, katexTries = 0;
function renderDocsFormulas() {
  if (docsRendered) return;
  if (typeof katex === 'undefined') { if (katexTries++ < 15) setTimeout(renderDocsFormulas, 200); return; }
  document.querySelectorAll('.docs-content .formula-block[data-tex]').forEach(el => {
    try { katex.render(el.getAttribute('data-tex'), el, { throwOnError: false, displayMode: true }); } catch (_) {}
  });
  docsRendered = true;
}
function switchPage(id) {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b => b.classList.toggle('active', b.dataset.page === id));
  document.querySelectorAll('.page').forEach(p => p.classList.toggle('active', p.id === 'page-' + id));
  if (id === 'docs') { renderDocsFormulas(); window.scrollTo({ top: 0, behavior: 'instant' }); } else state.needsRedraw = true;
}
function setupDocsToc() {
  const sections = Array.from(document.querySelectorAll('.docs-content section[id]'));
  const links = Array.from(document.querySelectorAll('#docsTocList a'));
  function onScroll() {
    if (!$('page-docs').classList.contains('active')) return;
    const sy = window.scrollY + 90; let active = sections[0].id;
    for (const s of sections) if (s.offsetTop <= sy) active = s.id;
    links.forEach(a => a.classList.toggle('active', a.getAttribute('href') === '#' + active));
  }
  window.addEventListener('scroll', onScroll, { passive: true });
  links.forEach(a => a.addEventListener('click', ev => { ev.preventDefault(); const t = document.querySelector(a.getAttribute('href')); if (t) t.scrollIntoView({ behavior: 'smooth', block: 'start' }); }));
  onScroll();
}
function bindUI() {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b => b.addEventListener('click', () => switchPage(b.dataset.page)));
  $('startBtn').addEventListener('click', () => { state.running = true; updateStatusPill(); });
  $('pauseBtn').addEventListener('click', () => { state.running = false; state.needsRedraw = true; updateStatusPill(); });
  $('resetBtn').addEventListener('click', () => { savePoint(); state.running = false; updateStatusPill(); rebuild(); });
  $('csvBtn').addEventListener('click', exportCSV);
  $('clearPtsBtn').addEventListener('click', () => { state.points = []; state.needsRedraw = true; });
  document.querySelectorAll('#scanToggle button').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('#scanToggle button').forEach(x => x.classList.toggle('active', x === b));
    state.scanView = b.dataset.view; state.needsRedraw = true; if (!state.running) redraw();
  }));
  const pngs = { pngMainBtn: 'mainCanvas', pngTrajBtn: 'trajGraph', pngDistBtn: 'distGraph', pngScanBtn: 'scanGraph' };
  for (const [b, c] of Object.entries(pngs)) $(b).addEventListener('click', () => download(window.labExportShot ? labExportShot($(c), redraw) : $(c).toDataURL(), `nucleation_${c}.png`));

  const sliders = [
    ['dmu', v => (+v).toFixed(2), v => { state.dmu = +v; }, true],
    ['B', v => (+v).toFixed(1), v => { state.B = +v; }, true],
    ['k0', v => (+v).toFixed(1), v => { state.k0 = +v; }, true],
    ['walkers', v => v, v => { state.walkers = +v; }, true],
    ['speed', v => SPEEDS[+v] + '×', v => { state.speedIdx = +v; }, false]
  ];
  for (const [k, fmtF, set, rebuilds] of sliders) {
    $(k + '_slider').addEventListener('input', () => { const v = $(k + '_slider').value; $(k + '_val').textContent = fmtF(v); set(v); if (!rebuilds) return; });
    if (rebuilds) $(k + '_slider').addEventListener('change', () => { savePoint(); rebuild(); });
  }
  attachInfoTooltips();
  window.addEventListener('resize', () => { state.needsRedraw = true; });
}

bindUI(); mountDropdowns(); rebuild(); setupDocsToc(); requestAnimationFrame(loop);
