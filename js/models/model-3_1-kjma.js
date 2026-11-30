'use strict';
/* ============================================================
   ДВИГУН МОДЕЛІ 3.1 · КОЛМОГОРОВ–ДЖОНСОН–МЕЛ–АВРАМІ
   Комірка [0,1)² з періодичними межами, растр M×M.
   Ключова ідея: замість покрокової динаміки один раз рахуємо
   ПОЛЕ ЧАСУ ПЕРЕТВОРЕННЯ τ(r) = min_k (t_k + час приходу від зародка k).
   Тоді X(t) — це точна частка комірок з τ ≤ t, а анімація зводиться
   до порогу по вже готовому полю.
   ============================================================ */
let _s = 123456789;
function seedRNG(s) { _s = (s >>> 0) || 1; }
function rnd() { _s ^= _s << 13; _s >>>= 0; _s ^= _s >> 17; _s ^= _s << 5; _s >>>= 0; return _s / 4294967296; }

class KJMA {
  /* o: {M, nucleation:'sat'|'cont', growth:'linear'|'diff', N, I, G, D, phantoms:false, seed} */
  init(o) {
    Object.assign(this, o);
    const M = this.M, C = M * M;
    this.C = C;
    this.tau = new Float32Array(C).fill(Infinity);
    this.gid = new Int32Array(C).fill(-1);
    if (o.seed !== undefined) seedRNG(o.seed);

    // теоретичні k і n (одиниці: площа комірки = 1, довжина = 1)
    const th = this.theory();
    this.n_th = th.n; this.k_th = th.k;
    // час, до якого доводимо перетворення: X = 1 − e^{−k t^n} = 0.9999
    this.tEnd = Math.pow(9.21 / Math.max(this.k_th, 1e-12), 1 / this.n_th);

    this.nuclei = this.makeNuclei();
    this.buildField();
    this.measure();
  }

  theory() {
    const { nucleation, growth, N, I, G, D } = this;
    if (growth === 'linear') {
      return nucleation === 'sat' ? { n: 2, k: Math.PI * N * G * G }
                                  : { n: 3, k: Math.PI * I * G * G / 3 };
    }
    return nucleation === 'sat' ? { n: 1, k: Math.PI * N * D }
                                : { n: 2, k: Math.PI * I * D / 2 };
  }

  makeNuclei() {
    const out = [];
    if (this.nucleation === 'sat') {
      for (let i = 0; i < this.N; i++) out.push({ x: rnd(), y: rnd(), t: 0 });
    } else {
      // пуассонівський потік з інтенсивністю I на одиницю площі й часу
      let t = 0;
      const tMax = this.tEnd;
      while (true) {
        t += -Math.log(1 - rnd()) / this.I;
        if (t > tMax || out.length > 20000) break;
        out.push({ x: rnd(), y: rnd(), t });
      }
    }
    out.sort((a, b) => a.t - b.t);
    return out;
  }

  // час приходу фронту зародка k у точку на відстані d
  arrival(t0, d) { return this.growth === 'linear' ? t0 + d / this.G : t0 + d * d / this.D; }
  // радіус, на який фронт зародка встигне до часу t
  radius(dt) { return this.growth === 'linear' ? this.G * dt : Math.sqrt(this.D * dt); }

  buildField() {
    const M = this.M, tau = this.tau, gid = this.gid, h = 1 / M;
    const tEnd = this.tEnd * 1.25;
    let real = 0, phantom = 0;
    this.nuclei.forEach((nuc, k) => {
      const cx = Math.min(M - 1, Math.floor(nuc.x * M)), cy = Math.min(M - 1, Math.floor(nuc.y * M));
      // фантом: зародок народився в уже перетвореній області.
      // У класичній моделі Колмогорова фантоми враховуються (бульова модель),
      // у «фізичному» варіанті — ні. Порівняння двох варіантів і є цікавим ефектом.
      if (!this.phantoms && tau[cy * M + cx] <= nuc.t) { phantom++; nuc.phantom = true; return; }
      real++;
      const rMax = this.radius(Math.max(tEnd - nuc.t, 0));
      const span = Math.min(M >> 1, Math.ceil(rMax * M) + 1);
      for (let dy = -span; dy <= span; dy++) {
        const yy = ((cy + dy) % M + M) % M;
        const py = (yy + 0.5) * h;
        let ddy = py - nuc.y; ddy -= Math.round(ddy);     // мінімальний образ
        const ddy2 = ddy * ddy;
        for (let dx = -span; dx <= span; dx++) {
          const xx = ((cx + dx) % M + M) % M;
          const px = (xx + 0.5) * h;
          let ddx = px - nuc.x; ddx -= Math.round(ddx);
          const d = Math.sqrt(ddx * ddx + ddy2);
          const cand = this.arrival(nuc.t, d);
          const idx = yy * M + xx;
          if (cand < tau[idx]) { tau[idx] = cand; gid[idx] = k; }
        }
      }
    });
    this.nReal = real; this.nPhantom = phantom;
  }

  measure() {
    const C = this.C;
    const sorted = Float64Array.from(this.tau);
    sorted.sort();
    this.sorted = sorted;
    this.tFull = sorted[C - 1];
    // площі зерен
    const areas = new Map();
    for (let i = 0; i < C; i++) {
      const g = this.gid[i];
      if (g < 0) continue;
      areas.set(g, (areas.get(g) || 0) + 1);
    }
    this.areas = [...areas.values()].map(v => v / C);   // частка площі комірки
    this.grains = this.areas.length;
  }

  X(t) {                       // точна частка перетвореного за растром
    const s = this.sorted, C = this.C;
    let lo = 0, hi = C;
    while (lo < hi) { const m = (lo + hi) >> 1; if (s[m] <= t) lo = m + 1; else hi = m; }
    return lo / C;
  }
  Xtheory(t) { return t <= 0 ? 0 : 1 - Math.exp(-this.k_th * Math.pow(t, this.n_th)); }

  /* Фіт Аврамі: ln(−ln(1−X)) = n ln t + ln k у вікні за X */
  avramiFit(xLo = 0.05, xHi = 0.95, pts = 120) {
    const out = [];
    for (let i = 0; i < pts; i++) {
      const X = xLo + (xHi - xLo) * i / (pts - 1);
      const idx = Math.min(this.C - 1, Math.max(0, Math.round(X * this.C) - 1));
      const t = this.sorted[idx];
      if (!(t > 0) || !isFinite(t)) continue;
      out.push([Math.log(t), Math.log(-Math.log(1 - X))]);
    }
    const n = out.length;
    if (n < 5) return null;
    let sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (const [x, y] of out) { sx += x; sy += y; sxx += x * x; sxy += x * y; }
    const slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
    const icpt = (sy - slope * sx) / n;
    let ss = 0; for (const [x, y] of out) ss += (y - slope * x - icpt) ** 2;
    const se = Math.sqrt(ss / Math.max(1, n - 2) / (sxx - sx * sx / n));
    return { n: slope, k: Math.exp(icpt), se, pts: out };
  }
}
if (typeof module !== 'undefined') module.exports = { KJMA, seedRNG, rnd };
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


const NUC_OPTIONS = [
  { value: 'sat', label: 'Миттєве (site saturation)',
    description: 'Усі N зародків з\'являються одночасно при t = 0 і далі лише ростуть. Так поводиться система з великою кількістю готових центрів кристалізації: домішок, стінок тигля, попередньо введених зародків. Показник Аврамі при лінійному рості n = 2 у площині.' },
  { value: 'cont', label: 'Безперервне з інтенсивністю I',
    description: 'Зародки виникають випадково в просторі й часі з постійною інтенсивністю I на одиницю площі за одиницю часу. Це однорідне зародження в переохолодженому розплаві. Показник зростає на одиницю: n = 3 при лінійному рості.' }
];
const GROW_OPTIONS = [
  { value: 'linear', label: 'Лінійний, R = G·t',
    description: 'Межа рухається з постійною швидкістю G. Типово для перетворень, що контролюються приєднанням атомів до фронту (interface-controlled): масивна кристалізація, поліморфні перетворення, рекристалізація.' },
  { value: 'diff', label: 'Дифузійний, R = √(D·t)',
    description: 'Ріст обмежений дифузією речовини до фронту, радіус росте як корінь з часу. Типово для виділення другої фази зі сплаву. Показник Аврамі падає вдвічі: n = 1 при миттєвому зародженні та n = 2 при безперервному.' }
];
const MODE_NOTES = {
  sat_linear: 'n = 2, k = πNG². Активні: N і G.',
  cont_linear: 'n = 3, k = πIG²/3. Активні: I і G.',
  sat_diff: 'n = 1, k = πND. Активні: N і D.',
  cont_diff: 'n = 2, k = πID/2. Активні: I і D.'
};
const M_VALUES = [224, 288, 352, 448];
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];

const PARAM_INFO = {
  N: { title: 'N · кількість зародків', desc: 'Число центрів кристалізації, що з\'являються одразу при t = 0 у комірці одиничної площі. Що більше N, то дрібніші зерна і то точніше виконується формула KJMA, яка виведена для нескінченної системи.',
       formula: 'X = 1 - e^{-\\pi N G^2 t^2}', notes: ['Лише режим «Миттєве»', 'Середня площа зерна дорівнює 1/N'] },
  I: { title: 'I · інтенсивність зародження', desc: 'Скільки зародків виникає на одиницю площі за одиницю часу. Зародки утворюються скрізь, зокрема і в уже перетвореній області — такі називають фантомними, і програма їх відкидає (див. документацію).',
       formula: 'X = 1 - e^{-\\pi I G^2 t^3/3}', notes: ['Лише режим «Безперервне»'] },
  G: { title: 'G · швидкість росту', desc: 'Стала швидкість руху міжфазної межі при лінійному законі росту. Радіус зерна R = G·(t − t_зародження).', formula: 'R(t) = G\\,(t - t_0)', notes: ['Лише при лінійному законі росту'] },
  D: { title: 'D · коефіцієнт дифузійного росту', desc: 'Стала параболічного закону: R = √(D·t). Такий ріст виникає, коли швидкість визначає дифузія речовини до фронту, а не сам фронт.', formula: 'R(t) = \\sqrt{D\\,(t - t_0)}', notes: ['Лише при дифузійному законі росту'] },
  M: { title: 'Роздільність растру', desc: 'Поле часу перетворення рахується на сітці M×M. Більша роздільність дає точніші площі зерен і гладші криві, але довший розрахунок.', notes: ['448² ≈ 200 тисяч комірок'] },
  reps: { title: 'Ансамбль реалізацій', desc: 'Скільки незалежних наборів зародків усереднюється для кривої X(t) і підгонки Аврамі. Формула KJMA точна лише в середньому по ансамблю та в нескінченній системі; одна реалізація з малим N дає показник, завищений на 0.05–0.15.',
       notes: ['Мікроструктура показує останню реалізацію', '8–20 реалізацій достатньо'] },
  phantom: { title: 'Фантомні зародки', desc: 'Зародок, що випав у вже перетворену область. У класичному виведенні Колмогорова їх враховують (це і робить формулу точною), фізично ж їх не існує. При лінійному рості різниці немає взагалі, при дифузійному — з\'являється.',
       notes: ['Порівняйте два режими при дифузійному рості'] },
  speed: { title: 'Швидкість часу', desc: 'Множник швидкості відтворення. Поле часу перетворення вже пораховане, тож анімація — це просто поріг по ньому, і її можна вільно перемотувати повзунком.', notes: [] },
  obs_X: { title: 'X(t) · частка перетвореного', desc: 'Частка комірок растру, для яких час перетворення менший за поточний. Усереднено за ансамблем реалізацій.', formula: 'X(t) = \\frac{\\#\\{\\tau(r) \\le t\\}}{M^2}', notes: [] },
  obs_Xth: { title: 'Крива KJMA', desc: 'Теоретична крива X = 1 − exp(−k tⁿ) з коефіцієнтами, обчисленими з параметрів, а не підігнаними.', formula: 'X = 1 - e^{-k t^n}', notes: [] },
  obs_rate: { title: 'dX/dt', desc: 'Швидкість перетворення. Максимум припадає на X ≈ 0.6 і є характерною ознакою S-подібної кінетики.', notes: [] },
  obs_av: { title: 'Графік Аврамі', desc: 'Координати ln t проти ln(−ln(1−X)). Степенева кінетика дає пряму, нахил якої дорівнює n, а перетин — ln k.', formula: '\\ln\\bigl(-\\ln(1-X)\\bigr) = n\\ln t + \\ln k', notes: [] },
  obs_fit: { title: 'Підгонка', desc: 'МНК у вікні 0.05 < X < 0.95. Хвости відкидаються: на початку заважає дискретність растру, наприкінці — скінченність комірки.', notes: [] },
  obs_avth: { title: 'Теоретична пряма', desc: 'Пряма з теоретичними n і k для поточних параметрів.', notes: [] }
};


/* ============================================================
   СТАН
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = { x: '#0066cc', th: '#1d8348', rate: '#b7791f', dim: '#86868b', fit: '#b7791f' };

const state = {
  Midx: 1, nucleation: 'sat', growth: 'linear',
  N: 80, I: 300, G: 0.25, D: 0.02,
  reps: 8, phantoms: false, speedIdx: 3,
  seed: 20260101,
  sim: null,            // остання реалізація (для картинки)
  ens: null,            // { t:[], X:[], fit, n_th, k_th, tEnd, areas:[], grains, phantom }
  t: 0, playing: false, lastFrame: 0,
  view: 'grains', showNuclei: true, busy: false
};
const Mval = () => M_VALUES[state.Midx];
const key = () => `${state.nucleation}_${state.growth}`;

/* ============================================================
   РОЗРАХУНОК АНСАМБЛЮ
   ============================================================ */
function baseOpts(seed) {
  return { M: Mval(), nucleation: state.nucleation, growth: state.growth,
           N: state.N, I: state.I, G: state.G, D: state.D, phantoms: state.phantoms, seed };
}
function compute(newSeeds) {
  if (state.busy) return;
  state.busy = true;
  if (newSeeds) state.seed = (Math.random() * 2 ** 31) | 0;

  const R = state.reps;
  const first = new KJMA(); first.init(baseOpts(state.seed));
  const tEnd = first.tEnd * 1.2;
  const grid = [];
  for (let i = 1; i <= 260; i++) grid.push(tEnd * i / 260);
  const acc = new Float64Array(grid.length);
  let grains = 0, phantom = 0, sims = 0;

  const addRun = sim => {
    for (let i = 0; i < grid.length; i++) acc[i] += sim.X(grid[i]);
    grains += sim.grains; phantom += sim.nPhantom; sims++;
    state.sim = sim;
    state.ens = { t: grid, X: [...acc].map(v => v / sims), tEnd,
      n_th: first.n_th, k_th: first.k_th, areas: sim.areas,
      grains: grains / sims, phantom: phantom / sims, sims };
    state.ens.fit = fitAvrami(grid, state.ens.X);
  };

  addRun(first);
  state.t = 0; $('time_slider').value = 0;
  state.playing = false; updateStatusPill();
  redraw();

  // решту реалізацій рахуємо порціями, щоб інтерфейс не завмирав
  let r = 1;
  const step = () => {
    const t0 = performance.now();
    while (r < R && performance.now() - t0 < 60) {
      const s = new KJMA(); s.init(baseOpts(state.seed + r * 7919));
      addRun(s); r++;
    }
    redraw();
    if (r < R) { $('progressLine').innerHTML = `Розрахунок ансамблю: <b>${r} / ${R}</b> реалізацій…`; setTimeout(step, 0); }
    else state.busy = false;
  };
  if (R > 1) setTimeout(step, 0); else state.busy = false;
}

function fitAvrami(ts, Xs, lo = 0.05, hi = 0.95) {
  const P = [];
  for (let i = 0; i < ts.length; i++) {
    const X = Xs[i];
    if (!(X > lo) || X > hi || !(ts[i] > 0)) continue;
    P.push([Math.log(ts[i]), Math.log(-Math.log(1 - X))]);
  }
  const n = P.length;
  if (n < 5) return null;
  let sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (const [x, y] of P) { sx += x; sy += y; sxx += x * x; sxy += x * y; }
  const slope = (n * sxy - sx * sy) / (n * sxx - sx * sx), icpt = (sy - slope * sx) / n;
  let ss = 0; for (const [x, y] of P) ss += (y - slope * x - icpt) ** 2;
  const se = Math.sqrt(ss / Math.max(1, n - 2) / (sxx - sx * sx / n));
  return { n: slope, k: Math.exp(icpt), se, pts: P };
}

/* ============================================================
   МАЛЮВАННЯ · мікроструктура
   ============================================================ */
const off = document.createElement('canvas');
function hsl(i) {                    // стабільний приємний колір для зерна i
  const h = (i * 137.508) % 360, s = 46 + (i % 3) * 7, l = 62 + (i % 5) * 4;
  return [h, s, l];
}
function hslToRgb(h, s, l) {
  s /= 100; l /= 100;
  const c = (1 - Math.abs(2 * l - 1)) * s, x = c * (1 - Math.abs((h / 60) % 2 - 1)), m = l - c / 2;
  let r, g, b;
  if (h < 60) [r, g, b] = [c, x, 0]; else if (h < 120) [r, g, b] = [x, c, 0];
  else if (h < 180) [r, g, b] = [0, c, x]; else if (h < 240) [r, g, b] = [0, x, c];
  else if (h < 300) [r, g, b] = [x, 0, c]; else [r, g, b] = [c, 0, x];
  return [(r + m) * 255, (g + m) * 255, (b + m) * 255];
}
const palette = [];
function colorOf(i) {
  if (!palette[i]) { const [h, s, l] = hsl(i); palette[i] = hslToRgb(h, s, l); }
  return palette[i];
}

function drawMain() {
  const P = beginPlot($('mainCanvas'));
  const { ctx, W, H, dpr } = P;
  const sim = state.sim;
  if (!sim) return;
  const M = sim.M, tau = sim.tau, gid = sim.gid, t = state.t;
  if (off.width !== M) { off.width = M; off.height = M; }
  const octx = off.getContext('2d');
  const img = octx.createImageData(M, M), d = img.data;
  const view = state.view;
  for (let i = 0; i < M * M; i++) {
    const done = tau[i] <= t;
    let r, g, b;
    if (view === 'phase') {
      if (done) { r = 0; g = 102; b = 204; } else { r = 240; g = 242; b = 246; }
    } else {
      const show = view === 'final' ? true : done;
      if (show) { [r, g, b] = colorOf(gid[i] < 0 ? 0 : gid[i]); }
      else { r = 243; g = 244; b = 247; }
    }
    const k = 4 * i; d[k] = r; d[k + 1] = g; d[k + 2] = b; d[k + 3] = 255;
  }
  octx.putImageData(img, 0, 0);
  const pad = 16 * dpr, size = Math.min(W, H) - 2 * pad, ox = (W - size) / 2, oy = (H - size) / 2;
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(off, ox, oy, size, size);
  // зародки
  if (state.showNuclei) {
    for (const nuc of sim.nuclei) {
      if (nuc.phantom) continue;
      const born = nuc.t <= t || view === 'final';
      ctx.beginPath();
      ctx.arc(ox + nuc.x * size, oy + nuc.y * size, (born ? 2.4 : 1.4) * dpr, 0, Math.PI * 2);
      ctx.fillStyle = born ? 'rgba(20,20,22,0.75)' : 'rgba(20,20,22,0.18)';
      ctx.fill();
    }
  }
  ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 1 * dpr;
  ctx.strokeRect(ox, oy, size, size);
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${11 * dpr}px Inter,sans-serif`;
  ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  const cap = view === 'final' ? `кінцева мозаїка · ${sim.grains} зерен`
    : `t = ${t.toFixed(3)} · X = ${sim.X(t).toFixed(3)}`;
  if (!window.LAB_EXPORT || view === 'final') ctx.fillText(cap, ox, Math.max(2 * dpr, oy - 14 * dpr));
}

/* ============================================================
   МАЛЮВАННЯ · графіки
   ============================================================ */
function drawX() {
  const P = beginPlot($('xGraph')); const { ctx, dpr } = P;
  const e = state.ens; if (!e) return;
  const A = axes(P, { xMin: 0, xMax: e.tEnd, yMin: 0, yMax: 1.05, xLabel: 't', yLabel: 'X' });
  clip(P, A);
  const th = e.t.map(t => 1 - Math.exp(-e.k_th * Math.pow(t, e.n_th)));
  const rate = e.X.map((v, i) => i === 0 ? 0 : (e.X[i] - e.X[i - 1]) / (e.t[i] - e.t[i - 1]));
  const rMax = Math.max(...rate, 1e-9);
  const rel = rate.map(v => v / rMax);
  // межа за поточним часом: пройдене малюємо на повну, майбутнє — приглушено
  let cut = e.t.findIndex(t => t > state.t);
  if (cut < 0) cut = e.t.length;
  const part = arr => arr.slice(0, Math.max(cut, 1));
  const tPart = part(e.t);

  ctx.globalAlpha = 0.22;
  line(ctx, e.t, th, A.X, A.Y, COL.th, 1.6 * dpr, [6 * dpr, 4 * dpr]);
  line(ctx, e.t, rel, A.X, A.Y, COL.rate, 1.1 * dpr);
  line(ctx, e.t, e.X, A.X, A.Y, COL.x, 1.8 * dpr);
  ctx.globalAlpha = 1;
  line(ctx, tPart, part(th), A.X, A.Y, COL.th, 1.8 * dpr, [6 * dpr, 4 * dpr]);
  line(ctx, tPart, part(rel), A.X, A.Y, COL.rate, 1.2 * dpr);
  line(ctx, tPart, part(e.X), A.X, A.Y, COL.x, 2.2 * dpr);
  // біжуча точка
  if (cut > 0 && cut <= e.X.length) {
    const i = Math.min(cut - 1, e.X.length - 1);
    dot(ctx, A.X(e.t[i]), A.Y(e.X[i]), 4 * dpr, COL.x, '#fff', 1.4 * dpr);
  }
  vline(ctx, A, state.t, cssv('--text'), [3 * dpr, 3 * dpr], 0.35);
  ctx.restore();
  note(P, A, `ансамбль ${e.sims} реаліз. · яскрава частина — вже пройдений час · охриста крива dX/dt (макс ${rMax.toFixed(2)})`);
}

function drawAvrami() {
  const P = beginPlot($('aGraph')); const { ctx, dpr } = P;
  const e = state.ens; if (!e || !e.fit) return;
  const pts = e.fit.pts;
  const xs = pts.map(p => p[0]), ys = pts.map(p => p[1]);
  const xMin = Math.min(...xs) - 0.25, xMax = Math.max(...xs) + 0.25;
  const yMin = Math.min(...ys) - 0.4, yMax = Math.max(...ys) + 0.4;
  const A = axes(P, { xMin, xMax, yMin, yMax, xLabel: 'ln t', yLabel: 'ln(−ln(1−X))', pL: 62 });
  clip(P, A);
  // теоретична пряма
  line(ctx, [xMin, xMax], [Math.log(e.k_th) + e.n_th * xMin, Math.log(e.k_th) + e.n_th * xMax],
       A.X, A.Y, COL.th, 1.8 * dpr, [6 * dpr, 4 * dpr]);
  // фіт
  line(ctx, [xMin, xMax], [Math.log(e.fit.k) + e.fit.n * xMin, Math.log(e.fit.k) + e.fit.n * xMax],
       A.X, A.Y, COL.fit, 1.6 * dpr, [3 * dpr, 3 * dpr]);
  const xNow = Math.log(Math.max(state.t, 1e-9));
  for (const [x, y] of pts) {
    const passed = x <= xNow;
    ctx.globalAlpha = passed ? 1 : 0.22;
    dot(ctx, A.X(x), A.Y(y), (passed ? 2.6 : 2.2) * dpr, COL.x);
  }
  ctx.globalAlpha = 1;
  if (xNow > pts[0][0] && xNow < pts[pts.length - 1][0]) vline(ctx, A, xNow, cssv('--text'), [3 * dpr, 3 * dpr], 0.3);
  ctx.restore();
  note(P, A, `нахил ${e.fit.n.toFixed(3)} ± ${e.fit.se.toFixed(3)} · теорія ${e.n_th}`);
}

function drawHist() {
  const P = beginPlot($('hGraph')); const { ctx, dpr } = P;
  const e = state.ens; if (!e || !e.areas.length) return;
  const mean = e.areas.reduce((a, b) => a + b, 0) / e.areas.length;
  const xs = e.areas.map(a => a / mean);
  const nb = 26, hi = Math.max(3.2, Math.min(6, Math.max(...xs)));
  const h = new Float64Array(nb);
  for (const v of xs) { const b = Math.min(nb - 1, Math.floor(v / hi * nb)); h[b]++; }
  const norm = xs.length * (hi / nb);
  const A = axes(P, { xMin: 0, xMax: hi, yMin: 0, yMax: Math.max(...h) / norm * 1.15 || 1,
                      xLabel: 'A / ⟨A⟩', yLabel: 'щільність' });
  clip(P, A);
  ctx.fillStyle = 'rgba(0,102,204,0.55)';
  for (let i = 0; i < nb; i++) {
    if (!h[i]) continue;
    const x0 = A.X(i * hi / nb), x1 = A.X((i + 1) * hi / nb), y = A.Y(h[i] / norm);
    ctx.fillRect(x0 + 0.5, y, Math.max(1, x1 - x0 - 1), A.Y(0) - y);
  }
  vline(ctx, A, 1, COL.th, [4 * dpr, 4 * dpr], 0.9);
  ctx.restore();
  note(P, A, `${e.areas.length} зерен останньої реалізації · зелена лінія — середнє`);
}

/* ============================================================
   ТАБЛИЦЯ ПЕРЕВІРКИ І СТАТИСТИКА
   ============================================================ */
function fmt(v, d = 4) { return Number.isFinite(v) ? v.toFixed(d) : '—'; }
function updateStats() {
  const e = state.ens, sim = state.sim;
  if (!e || !sim) return;
  const t = state.t;
  const X = sim.X(t);
  $('st_t').textContent = t.toFixed(3);
  $('st_X').textContent = fmt(X, 3);
  $('st_Xth').textContent = fmt(1 - Math.exp(-e.k_th * Math.pow(t, e.n_th)), 3);
  const i = Math.max(1, Math.round(t / e.tEnd * (e.t.length - 1)));
  const rate = (e.X[i] - e.X[i - 1]) / (e.t[i] - e.t[i - 1]);
  $('st_rate').textContent = fmt(rate, 2);
  $('st_grains').textContent = sim.grains;
  $('st_phantom').textContent = sim.nPhantom;
  const mean = sim.areas.reduce((a, b) => a + b, 0) / Math.max(sim.areas.length, 1);
  $('st_area').textContent = mean.toExponential(3);
  $('st_rad').textContent = Math.sqrt(mean / Math.PI).toFixed(4);
  $('st_n').innerHTML = e.fit ? `${e.fit.n.toFixed(3)}<span class="err">± ${e.fit.se.toFixed(3)}</span>` : '—';
  $('st_k').textContent = e.fit ? e.fit.k.toFixed(3) : '—';
  $('st_nth').textContent = e.n_th;
  $('st_kth').textContent = e.k_th.toFixed(3);

  const cls = (a, b, tol) => Math.abs(a - b) / Math.abs(b) < tol ? 'color:#1d8348' : Math.abs(a - b) / Math.abs(b) < 2.5 * tol ? 'color:#b7791f' : 'color:#c2410c';
  const rows = [];
  if (e.fit) {
    rows.push(['показник Аврамі n', `<span style="${cls(e.fit.n, e.n_th, 0.04)}">${e.fit.n.toFixed(3)} ± ${e.fit.se.toFixed(3)}</span>`, e.n_th,
      'нахил у координатах Аврамі; залежить лише від механізму'],
      ['константа k', `<span style="${cls(e.fit.k, e.k_th, 0.08)}">${e.fit.k.toFixed(3)}</span>`, e.k_th.toFixed(3),
       state.growth === 'linear' ? (state.nucleation === 'sat' ? 'πNG²' : 'πIG²/3') : (state.nucleation === 'sat' ? 'πND' : 'πID/2')]);
  }
  const meanTh = 1 / sim.grains;
  rows.push(['⟨A⟩ · N<sub>з</sub>', `<span style="${cls(mean * sim.grains, 1, 0.02)}">${(mean * sim.grains).toFixed(4)}</span>`, '1.0000',
    'зерна замощують площу без проміжків']);
  if (state.nucleation === 'sat') rows.push(['⟨A⟩', `<span style="${cls(mean, 1 / state.N, 0.05)}">${mean.toExponential(3)}</span>`, (1 / state.N).toExponential(3), 'при миттєвому зародженні 1/N']);
  rows.push(['зерен / фантомів', `${sim.grains} / ${sim.nPhantom}`, state.nucleation === 'sat' ? String(state.N) : '—',
    state.nucleation === 'sat' ? 'усі зародки стають зернами' : 'частина зародків потрапляє в уже перетворену область']);
  $('checkBody').innerHTML = rows.map(r => `<tr><td class="plain">${r[0]}</td><td>${r[1]}</td><td>${r[2]}</td><td>${r[3]}</td></tr>`).join('');
  $('hCaption').innerHTML = state.nucleation === 'sat'
    ? 'При миттєвому зародженні зерна утворюють мозаїку Вороного: усі фронти стартують одночасно, тож межа між двома зернами — серединний перпендикуляр. Розподіл площ вузький, з максимумом біля середнього.'
    : 'При безперервному зародженні виходить мозаїка Джонсона–Мела: ранні зародки виростають великими, пізні затиснуті між ними, тому розподіл площ значно ширший і асиметричний.';
  $('progressLine').innerHTML = `Растр <b>${Mval()}²</b> = ${(Mval() ** 2 / 1000).toFixed(0)} тис. комірок · ансамбль <b>${e.sims}</b> реалізацій · повне перетворення при t ≈ <b>${e.tEnd.toFixed(3)}</b>`;
  $('timeVal').textContent = `t = ${t.toFixed(3)} · X = ${X.toFixed(3)}`;
}

function redraw() { drawMain(); drawX(); drawAvrami(); drawHist(); updateStats(); }

/* ============================================================
   АНІМАЦІЯ, КЕРУВАННЯ, ДОКУМЕНТАЦІЯ
   ============================================================ */
function updateStatusPill() {
  $('statusPill').classList.toggle('running', state.playing);
  $('statusLabel').textContent = state.playing ? 'RUN' : 'PAUSE';

}
function loop(ts) {
  requestAnimationFrame(loop);
  const dt = state.lastFrame ? (ts - state.lastFrame) / 1000 : 0;
  state.lastFrame = ts;
  if (!state.playing || !state.ens) return;
  state.t += dt * SPEEDS[state.speedIdx] * state.ens.tEnd / 6;
  if (state.t >= state.ens.tEnd) { state.t = state.ens.tEnd; state.playing = false; updateStatusPill(); }
  $('time_slider').value = Math.round(state.t / state.ens.tEnd * 1000);
  redraw();
}

let nucDD, growDD;
function refreshControls() {
  const lin = state.growth === 'linear', sat = state.nucleation === 'sat';
  const on = { N: sat, I: !sat, G: lin, D: !lin };
  for (const [k, v] of Object.entries(on)) { $(k + '_slider').disabled = !v; $('blk_' + k).classList.toggle('off', !v); }
  $('modeNote').innerHTML = MODE_NOTES[key()];
  $('phantom_val').textContent = state.phantoms ? 'враховані' : 'вимкнені';
}
function mountDropdowns() {
  nucDD = buildCustomDropdown({ options: NUC_OPTIONS, value: state.nucleation, onChange: v => { state.nucleation = v; refreshControls(); compute(false); } });
  $('nucMount').appendChild(nucDD.element);
  growDD = buildCustomDropdown({ options: GROW_OPTIONS, value: state.growth, onChange: v => { state.growth = v; refreshControls(); compute(false); } });
  $('growMount').appendChild(growDD.element);
}
function download(href, name) { const a = document.createElement('a'); a.download = name; a.href = href; a.click(); }
function exportCSV() {
  const e = state.ens; if (!e) return;
  const head = [`# KJMA: ${state.nucleation}/${state.growth}, N=${state.N}, I=${state.I}, G=${state.G}, D=${state.D}, M=${Mval()}, реалізацій=${e.sims}, фантоми=${state.phantoms}`,
                `# теорія: n=${e.n_th}, k=${e.k_th}`,
                e.fit ? `# фіт: n=${e.fit.n.toFixed(4)}+-${e.fit.se.toFixed(4)}, k=${e.fit.k.toFixed(4)}` : '# фіт: —'];
  const rows = e.t.map((t, i) => `${t},${e.X[i]},${1 - Math.exp(-e.k_th * Math.pow(t, e.n_th))}`);
  const url = URL.createObjectURL(new Blob([head.join('\n') + '\nt,X_sim,X_kjma\n' + rows.join('\n')], { type: 'text/csv' }));
  download(url, `kjma_${state.nucleation}_${state.growth}.csv`);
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
  if (id === 'docs') { renderDocsFormulas(); window.scrollTo({ top: 0, behavior: 'instant' }); } else redraw();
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
  $('startBtn').addEventListener('click', () => {
    if (!state.ens || state.busy) return;
    if (state.t >= state.ens.tEnd - 1e-9) state.t = 0;      // з кінця — почати спочатку
    state.playing = true; updateStatusPill();
  });
  $('pauseBtn').addEventListener('click', () => { state.playing = false; updateStatusPill(); });
  $('resetBtn').addEventListener('click', () => { state.playing = false; updateStatusPill(); compute(true); });
  $('csvBtn').addEventListener('click', exportCSV);
  $('time_slider').addEventListener('input', () => {
    if (!state.ens) return;
    state.playing = false; updateStatusPill();
    state.t = state.ens.tEnd * (+$('time_slider').value) / 1000;
    redraw();
  });
  $('showNuclei').addEventListener('change', () => { state.showNuclei = $('showNuclei').checked; drawMain(); });
  document.querySelectorAll('#viewToggle button').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('#viewToggle button').forEach(x => x.classList.toggle('active', x === b));
    state.view = b.dataset.view; drawMain();
  }));
  const pngs = { pngMainBtn: 'mainCanvas', pngXBtn: 'xGraph', pngABtn: 'aGraph', pngHBtn: 'hGraph' };
  for (const [b, c] of Object.entries(pngs)) $(b).addEventListener('click', () => download(window.labExportShot ? labExportShot($(c), redraw) : $(c).toDataURL(), `kjma_${c}.png`));

  const sliders = [
    ['N', v => v, v => { state.N = +v; }, true],
    ['I', v => v, v => { state.I = +v; }, true],
    ['G', v => (+v).toFixed(2), v => { state.G = +v; }, true],
    ['D', v => (+v).toFixed(3), v => { state.D = +v; }, true],
    ['M', v => M_VALUES[+v], v => { state.Midx = +v; }, true],
    ['reps', v => v, v => { state.reps = +v; }, true],
    ['phantom', v => (+v ? 'враховані' : 'вимкнені'), v => { state.phantoms = !!+v; }, true],
    ['speed', v => SPEEDS[+v] + '×', v => { state.speedIdx = +v; }, false]
  ];
  for (const [k, fmtF, set, recompute] of sliders) {
    $(k + '_slider').addEventListener('input', () => { const v = $(k + '_slider').value; $(k + '_val').textContent = fmtF(v); set(v); });
    if (recompute) $(k + '_slider').addEventListener('change', () => compute(false));
  }
  attachInfoTooltips();
  window.addEventListener('resize', () => redraw());
}

bindUI(); mountDropdowns(); refreshControls(); compute(false); setupDocsToc(); requestAnimationFrame(loop);
