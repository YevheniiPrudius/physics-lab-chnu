'use strict';
'use strict';
/* ============================================================
   ЯДРО МОДЕЛІ 7.1 · РЕАКЦІЙНА ДИФУЗІЯ В ПЛОСКІЙ ПАРІ A|B
   Фази — лінійні сполуки (вузька область гомогенності) з
   концентраціями c_i (частка B), 0 < c_1 < c_2 < ... < 1.
   Потік B крізь шар i (в одиницях «частка × швидкість»):
       J_i = D_i / (L_i + λ_i),   λ_i = D_i / κ_i
   де D_i — інтегральний коефіцієнт Вагнера, κ_i — константа
   швидкості реакції на межі (бар'єр Гьозеле–Ту). κ = ∞ → чиста дифузія.
   Межа між шарами l | r рухається за балансом потоків:
       (c_r − c_l) dX/dt = J_l − J_r
   A і B потоку не мають (нульова розчинність). Якщо плівку A
   вичерпано, шар біля вільної поверхні теж не має потоку.
   ============================================================ */
function simulate(p) {
  // p: { phases:[{c,D,kappa}], hA (Infinity = масивний), tEnd, maxSteps }
  const n = p.phases.length;
  const c = p.phases.map(f => f.c), D = p.phases.map(f => f.D);
  const lam = p.phases.map(f => (Number.isFinite(f.kappa) ? f.D / f.kappa : 0));
  const kap = p.phases.map(f => f.kappa);
  const hA = p.hA, tEnd = p.tEnd;
  /* Інтегрується НЕ товщина, а змінна w_i = L_i² + 2λ_i L_i.
     Тоді dw_i/dt = 2a_iD_i − 2(L_i+λ_i)S_i — у правій частині немає 1/L,
     тож система не стає жорсткою для як завгодно тонкого шару.
     Для одного шару це точно dw/dt = 2aD, тобто закон Діла–Гроува. */
  const Lof = (i, wi) => -lam[i] + Math.sqrt(lam[i] * lam[i] + Math.max(wi, 0));
  const W0 = 1e-14;                 // числовий зародок у змінній w
  let t = 0, X0 = 0;
  const w = new Float64Array(n);
  const alive = new Array(n).fill(false);
  let Agone = Number.isFinite(hA) ? hA <= 0 : false;
  const out = { t: [], X0: [], L: [], alive: [], Agone: [], events: [] };
  const Larr = wv => { const r = new Float64Array(n); for (let i = 0; i < n; i++) r[i] = alive[i] ? Lof(i, wv[i]) : 0; return r; };

  // шари зліва направо: k = -1 для A, i для фази, n для B
  function layers(wv, al, ag) {
    const s = [];
    if (!ag) s.push({ k: -1, c: 0, J: 0, L: 0 });
    let first = true;
    for (let i = 0; i < n; i++) if (al[i]) {
      const Li = Lof(i, wv[i]);
      const J = (ag && first) ? 0 : D[i] / Math.sqrt(lam[i] * lam[i] + Math.max(wv[i], 0));
      s.push({ k: i, c: c[i], J, L: Li });
      first = false;
    }
    s.push({ k: n, c: 1, J: 0, L: 0 });
    return s;
  }
  function deriv(wv, al, ag) {
    const s = layers(wv, al, ag);
    const dw = new Float64Array(n);
    for (let j = 0; j < s.length; j++) {
      const i = s[j].k; if (i < 0 || i >= n) continue;
      const cr = s[j + 1].c, left = j > 0 ? s[j - 1] : null;   // left = null: вільна поверхня
      const a = 1 / (cr - c[i]) + (left ? 1 / (c[i] - left.c) : 0);
      const S = s[j + 1].J / (cr - c[i]) + (left ? left.J / (c[i] - left.c) : 0);
      const own = s[j].J === 0 ? 0 : 2 * a * D[i];      // = 2(L+λ)·a·J
      dw[i] = stiff[i] ? 0 : own - 2 * (s[j].L + lam[i]) * S;
    }
    let dX0 = 0;
    if (!ag) { const f = s[1]; dX0 = f.k < n ? -f.J / f.c : 0; }
    return { dX0, dw };
  }
  function birthRate(i, wv, al, ag) {
    const s = layers(wv, al, ag);
    for (let j = 0; j < s.length - 1; j++) {
      const l = s[j], r = s[j + 1];
      if (l.c < c[i] && c[i] < r.c) {
        if (!Number.isFinite(kap[i])) return Infinity;
        return kap[i] * (1 / (r.c - c[i]) + 1 / (c[i] - l.c)) - r.J / (r.c - c[i]) - l.J / (c[i] - l.c);
      }
    }
    return -Infinity;
  }
  /* Квазістаціонарне наближення для жорстких шарів.
     Якщо час релаксації шару τ_i = (L_i+λ_i)/S_i набагато менший за крок,
     шар весь час сидить у балансі a_iD_i = (L_i+λ_i)S_i (там dw/dt = 0).
     Для дуже тонкої фази член k²/2 у самоподібному рівнянні нехтовно малий,
     тож QSSA збігається з точним розв'язком; це знімає жорсткість. */
  const stiff = new Array(n).fill(false);
  function relax(wv, al, ag, dtWish) {
    for (let i = 0; i < n; i++) stiff[i] = false;
    const act = []; for (let i = 0; i < n; i++) if (al[i]) act.push(i);
    if (act.length < 2) return 0;
    const w0 = Float64Array.from(wv);     // вихідний стан: під час ітерацій не псуємо
    let dA = 0;
    let cur = Float64Array.from(w0);
    for (let pass = 0; pass < 6; pass++) {
      const s = layers(cur, al, ag);
      const tau = new Float64Array(n).fill(Infinity), Lq = new Float64Array(n).fill(NaN);
      for (let j = 0; j < s.length; j++) {
        const i = s[j].k; if (i < 0 || i >= n) continue;
        const cr = s[j + 1].c, left = j > 0 ? s[j - 1] : null;
        const aa = 1 / (cr - c[i]) + (left ? 1 / (c[i] - left.c) : 0);
        const S = s[j + 1].J / (cr - c[i]) + (left ? left.J / (c[i] - left.c) : 0);
        if (!(S > 0) || s[j].J === 0) continue;
        tau[i] = (s[j].L + lam[i]) / S;
        Lq[i] = Math.max(aa * D[i] / S - lam[i], 0);
      }
      let slow = act[0]; for (const i of act) if (tau[i] > tau[slow]) slow = i;
      const next = Float64Array.from(w0);
      let same = true;
      for (const i of act) {
        const st = i !== slow && tau[i] < 0.02 * dtWish && Number.isFinite(Lq[i]);
        if (st !== stiff[i]) same = false;
        stiff[i] = st;
        if (st) next[i] = Lq[i] * Lq[i] + 2 * lam[i] * Lq[i];
      }
      const conv = act.every(i => Math.abs(next[i] - cur[i]) <= 1e-12 * Math.max(next[i], cur[i], 1e-300));
      cur = next;
      if (same && conv) break;
    }
    for (const i of act) dA += (1 - c[i]) * (Lof(i, cur[i]) - Lof(i, w0[i]));
    wv.set(cur);
    return dA;      // стільки атомів A пішло в шари під час підлаштування
  }
  let nextRec = 0;
  function record(force) {
    if (!force && t < nextRec && t < tEnd) return;
    nextRec = Math.min(t * 1.02, t + tEnd / 2000);
    out.t.push(t); out.X0.push(X0); out.L.push(Array.from(Larr(w)));
    out.alive.push(alive.slice()); out.Agone.push(Agone);
  }
  function births() {
    for (let guard = 0; guard < n; guard++) {
      let best = -1, bestR = 0;
      for (let i = 0; i < n; i++) if (!alive[i]) {
        const r = birthRate(i, w, alive, Agone);
        if (r > 1e-14 && r > bestR) { bestR = r; best = i; }
      }
      if (best < 0) return;
      alive[best] = true; w[best] = W0;
      out.events.push({ type: 'birth', i: best, t, L: Array.from(Larr(w)) });
    }
  }
  births(); record(true);
  const maxSteps = p.maxSteps || 200000;
  const dtCap = tEnd / 1500;
  let steps = 0;
  while (t < tEnd && steps < maxSteps) {
    steps++;
    const evBefore = out.events.length;
    /* QSSA застосовуємо, поки є шар A: миттєва зміна товщин компенсується
       зсувом межі A, тож баланс атомів зберігається точно. Після вичерпання
       плівки компенсувати нічим, тому там інтегруємо явно. */
    const dA = relax(w, alive, Agone, Math.min(dtCap, 0.05 * Math.max(t, tEnd * 1e-9)));
    if (dA && !Agone) X0 -= dA;    // поки A є, миттєва зміна товщин компенсується зсувом його межі
    const d0 = deriv(w, alive, Agone);
    let dt = Math.min(dtCap, tEnd - t);
    for (let i = 0; i < n; i++) if (alive[i] && !stiff[i]) {
      const r = d0.dw[i];
      if (r > 0) dt = Math.min(dt, 0.01 * w[i] / r);
      else if (r < 0) dt = Math.min(dt, 0.08 * w[i] / -r);
    }
    if (!Agone && Number.isFinite(hA) && d0.dX0 < 0) {
      const room = X0 + hA;
      if (room / -d0.dX0 < dt) dt = Math.max(room / -d0.dX0, 1e-300);
    }
    if (!(dt > 0)) dt = 1e-12;
    const al = alive, ag = Agone;
    const add = (wv, dd, h) => { const r = new Float64Array(n); for (let i = 0; i < n; i++) r[i] = al[i] ? Math.max(wv[i] + h * dd.dw[i], 0) : 0; return r; };
    const rk = h => {
      const k1 = d0;
      const k2 = deriv(add(w, k1, h / 2), al, ag);
      const k3 = deriv(add(w, k2, h / 2), al, ag);
      const k4 = deriv(add(w, k3, h), al, ag);
      const wn = new Float64Array(n);
      for (let i = 0; i < n; i++) wn[i] = al[i] ? Math.max(w[i] + h / 6 * (k1.dw[i] + 2 * k2.dw[i] + 2 * k3.dw[i] + k4.dw[i]), 0) : 0;
      return { wn, Xn: X0 + h / 6 * (k1.dX0 + 2 * k2.dX0 + 2 * k3.dX0 + k4.dX0) };
    };
    // кандидати на народження: уточнюємо момент перетину порогу методом січних
    const cand = [];
    for (let i = 0; i < n; i++) if (!alive[i] && Number.isFinite(kap[i])) {
      const r0 = birthRate(i, w, alive, Agone);
      if (Number.isFinite(r0) && r0 <= 1e-12) cand.push({ i, r0 });
    }
    let st = rk(dt);
    for (let it = 0; it < 24 && cand.length; it++) {
      let f = 1;
      for (const q of cand) {
        const r1 = birthRate(q.i, st.wn, alive, Agone);
        if (r1 > 1e-14) f = Math.min(f, q.r0 / (q.r0 - r1));
      }
      if (f >= 1 || dt * f < 1e-15 * Math.max(t, 1)) break;
      dt *= Math.max(f * (1 + 1e-10), 1e-3);   // трохи ЗА поріг, щоб народження спрацювало
      st = rk(dt);
      if (Math.abs(1 - f) < 1e-11) break;
    }
    w.set(st.wn); X0 = st.Xn;
    t += dt;
    if (!Agone && Number.isFinite(hA) && X0 + hA <= 1e-12 * Math.max(1, hA)) {
      X0 = -hA; Agone = true; out.events.push({ type: 'Agone', t, L: Array.from(Larr(w)) });
    }
    const Lv = Larr(w);
    let total = 0; for (let i = 0; i < n; i++) total += Lv[i];
    const kill = Math.max(1e-7 * total, 1e-8);
    // шар із потоком при λ = 0 зникнути не може (J = D/L → ∞);
    // шар біля вільної поверхні після вичерпання A має J = 0 і зникає
    let surf = -1;
    if (Agone) for (let i = 0; i < n; i++) if (alive[i]) { surf = i; break; }
    for (let i = 0; i < n; i++) if (alive[i] && !stiff[i] && Lv[i] <= kill && (lam[i] > 0 || i === surf)) {
      if (deriv(w, alive, Agone).dw[i] <= 0) {
        alive[i] = false; w[i] = 0;
        out.events.push({ type: 'death', i, t, L: Array.from(Larr(w)) });
      }
    }
    births();
    record(out.events.length !== evBefore);
  }
  record(true);                 // останній обчислений стан завжди потрапляє в результат
  out.steps = steps;
  out.tReached = t;
  out.truncated = t < tEnd * (1 - 1e-12);
  return out;
}

/* Автомодельний параболічний розв'язок (чиста дифузія, масивні A і B):
   L_i = k_i √t. Підстановка в баланс меж дає для кожної фази квадратне рівняння
     k_i²/2 + S_i k_i − a_i D_i = 0,   a_i = 1/(c_{i+1}−c_i) + 1/(c_i−c_{i−1}),
     S_i = D_{i+1}/(k_{i+1}(c_{i+1}−c_i)) + D_{i−1}/(k_{i−1}(c_i−c_{i−1})),
   з єдиним додатним коренем k_i = −S_i + √(S_i² + 2 a_i D_i).
   Розв'язуємо ітераціями Гаусса–Зейделя з демпфуванням. */
function parabolicK(phases) {
  const n = phases.length, c = [0, ...phases.map(f => f.c), 1], D = phases.map(f => f.D);
  const k = phases.map((f, i) => Math.sqrt(2 * f.D / (c[i + 1] * (1 - c[i + 1]))));
  let res = 1;
  for (let it = 0; it < 20000 && res > 1e-15; it++) {
    res = 0;
    for (let i = 0; i < n; i++) {
      const ci = c[i + 1], cl = c[i], cr = c[i + 2];
      const a = 1 / (cr - ci) + 1 / (ci - cl);
      let S = 0;
      if (i + 1 < n) S += D[i + 1] / k[i + 1] / (cr - ci);
      if (i - 1 >= 0) S += D[i - 1] / k[i - 1] / (ci - cl);
      const kn = -S + Math.sqrt(S * S + 2 * a * D[i]);
      const upd = 0.5 * k[i] + 0.5 * kn;
      res = Math.max(res, Math.abs(upd - k[i]) / upd);
      k[i] = upd;
    }
  }
  return k;
}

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



/* ============================================================
   СТАН, СЦЕНАРІЇ, ТЕОРІЯ
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const PH_NAME = ['β', 'γ', 'δ'];
const PH_COL = ['#0066cc', '#b7791f', '#1d8348'];
const COL = { th: '#6e6e73', dim: '#86868b', lam: '#c2410c', A: '#d2d2d7', B: 'rgba(124,95,184,0.16)', Bline: '#7c5fb8' };
const INF = Infinity;
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];

const PRESETS = [
  { value: 'single_diff', label: 'Один шар · дифузійний контроль',
    description: 'Між масивними A і B росте одна фаза AB. Бар\'єру на межах немає, тож потік обмежений лише дифузією крізь шар, і товщина росте за законом L² = 2D_W t / (c(1 − c)). Простий еталон, з яким звіряється все інше.',
    nph: 1, hA: INF, tEnd: 10, phases: [{ c: 0.5, D: 1, kappa: INF }, { c: 2 / 3, D: 1, kappa: INF }, { c: 0.75, D: 1, kappa: INF }] },
  { value: 'single_dg', label: 'Один шар · бар\'єр на межі',
    description: 'Та сама фаза, але реакція на межі йде зі скінченною швидкістю κ. Поки шар тонший за λ = D_W/κ, лімітує реакція і ріст лінійний. Коли шар товщає, лімітує дифузія і ріст стає параболічним. Це закон Діла–Гроува, відомий з окиснення кремнію.',
    nph: 1, hA: INF, tEnd: 100, phases: [{ c: 0.5, D: 1, kappa: 0.25 }, { c: 2 / 3, D: 1, kappa: INF }, { c: 0.75, D: 1, kappa: INF }] },
  { value: 'kidson2', label: 'Дві фази · дифузійний контроль',
    description: 'Дві фази A₂B і AB₂ ростуть одночасно й параболічно, як у теорії Кідсона. Фаза з меншим D_W лишається тоншою, але не зникає: коли вона дуже тонка, потік крізь неї великий, і вона відновлюється.',
    nph: 2, hA: INF, tEnd: 10, phases: [{ c: 1 / 3, D: 1, kappa: INF }, { c: 2 / 3, D: 0.25, kappa: INF }, { c: 0.75, D: 1, kappa: INF }] },
  { value: 'gt2', label: 'Дві фази · послідовна поява',
    description: 'На межах є бар\'єри. Спершу росте лише A₂B, а фаза AB пригнічена: сусід забирає атоми швидше, ніж вона встигає їх перетворити. AB з\'являється, коли A₂B стає товстішою за критичну товщину. Це механізм Гьозеле–Ту для «відсутніх фаз» у тонких плівках.',
    nph: 2, hA: INF, tEnd: 20, phases: [{ c: 1 / 3, D: 1, kappa: 5 }, { c: 0.5, D: 1, kappa: 0.2 }, { c: 0.75, D: 1, kappa: INF }] },
  { value: 'film', label: 'Тонка плівка A на масивному B',
    description: 'Ті самі дві фази, але A — плівка товщиною 1.5. Вона вичерпується раніше, ніж A₂B досягає критичної товщини. Тоді AB з\'являється і поглинає A₂B, доки вся плівка не стане шаром AB. Так поводиться, наприклад, плівка Ni на кремнії: спершу Ni₂Si, після вичерпання Ni — NiSi.',
    nph: 2, hA: 1.5, tEnd: 5, phases: [{ c: 1 / 3, D: 1, kappa: 5 }, { c: 0.5, D: 1, kappa: 0.2 }, { c: 0.75, D: 1, kappa: INF }] },
  { value: 'three_delay', label: 'Три фази · запізніла середня',
    description: 'Крайні фази A₃B і AB₃ ростуть без бар\'єрів, середня AB має бар\'єр. На початку сусіди забирають потік, і AB немає. Коли їхні потоки D/L спадають нижче порогу, AB народжується і далі росте. Час появи передбачається аналітично.',
    nph: 3, hA: INF, tEnd: 20, phases: [{ c: 0.25, D: 1, kappa: INF }, { c: 0.5, D: 1, kappa: 0.3 }, { c: 0.75, D: 1, kappa: INF }] },
  { value: 'three_thin', label: 'Три фази · дуже тонка середня',
    description: 'Усі три фази без бар\'єрів, але середня має в 20 разів менший D_W. Вона присутня й росте параболічно, проте її товщина порівнянна з похибкою мікроскопа. Кідсон назвав це умовою, за якої фаза не росте до помітної ширини.',
    nph: 3, hA: INF, tEnd: 10, phases: [{ c: 0.25, D: 1, kappa: INF }, { c: 0.5, D: 0.05, kappa: INF }, { c: 0.75, D: 1, kappa: INF }] },
  { value: 'custom', label: 'Власні параметри',
    description: 'Змінені вручну параметри. Будь-який повзунок переводить модель у цей режим.', nph: 2, hA: INF, tEnd: 20, phases: null }
];

const PARAM_INFO = {
  nph: { title: 'Кількість проміжних фаз', desc: 'Скільки фаз між A і B є на рівноважній діаграмі стану. Фази впорядковані за вмістом B, тож фаза β завжди ближче до A, а δ — до B. Чи з\'явиться кожна з них у дифузійній зоні, вирішує кінетика.', notes: ['Діаграма стану каже, які фази можливі. Яка з них реально виросте, залежить від потоків.'] },
  hA: { title: 'h_A · товщина шару A', desc: 'Масивний A — нескінченне джерело. Скінченна плівка вичерпується, і після цього шар біля вільної поверхні вже не отримує атомів A. Тоді його поглинає наступна, багатша на B фаза.', formula: 'h_A = (1-c_i)\\,L_i^{\\text{фін}}', notes: ['Кінцевий стан: уся плівка A перетворюється на найбагатшу на B фазу.', 'Правий край повзунка — масивний A.'] },
  tEnd: { title: 't_max · тривалість відпалу', desc: 'До якого моменту інтегрується система рівнянь. Одиниці безрозмірні: довжина в ℓ, час у τ, D_W у ℓ²/τ, κ у ℓ/τ.', notes: ['Шкала повзунка логарифмічна: від 1 до 1000.'] },
  speed: { title: 'Швидкість часу', desc: 'Лише швидкість відтворення. Розрахунок уже виконано повністю, тож час можна вільно перемотувати повзунком під панеллю i.' },
  c: { title: 'c · склад фази', desc: 'Частка атомів B у проміжній фазі. Фаза вважається лінійною сполукою: її область гомогенності така вузька, що в шарі стоїть майже стала концентрація, а на межах — стрибки.', formula: 'A_2B:\\ c=\\tfrac13,\\quad AB:\\ c=\\tfrac12,\\quad AB_2:\\ c=\\tfrac23', notes: ['Склади фаз мають іти за зростанням: c_β < c_γ < c_δ. Повзунок не дає їх переставити.'] },
  D: { title: 'D_W · інтегральний коефіцієнт Вагнера', desc: 'Для фази з вузькою областю гомогенності окремо D і Δc невизначені, а їхній добуток скінченний. Саме він визначає потік крізь шар товщиною L.', formula: 'D_W = \\int_{\\Delta c} \\tilde D\\,dc,\\qquad J = \\frac{D_W}{L}', notes: ['Шкала логарифмічна: 0.01 – 10.', 'Фаза з малим D_W росте тонкою.'] },
  kappa: { title: 'κ · швидкість реакції на межі', desc: 'Скінченна швидкість перебудови ґратки на межах фази. Вона послідовна з дифузією, як два опори: 1/J = L/D_W + 1/κ. Правий край повзунка — κ = ∞, тобто чистий дифузійний контроль.', formula: 'J = \\frac{D_W}{L + \\lambda},\\qquad \\lambda = \\frac{D_W}{\\kappa}', notes: ['При L ≪ λ ріст лінійний, при L ≫ λ — параболічний.', 'Саме бар\'єри дають відсутні фази в тонких плівках (Гьозеле–Ту).'] },
  obs_L: { title: 'L(t) · товщини шарів', desc: 'Товщина кожної фази як функція часу. Пропуск на кривій означає, що фази в цей момент немає: вона ще не народилася або вже поглинута сусідом.' },
  obs_th: { title: 'Теоретична крива', desc: 'Там, де є точний аналітичний розв\'язок: L = k√t для чистої дифузії з масивними A і B (константи k з самоподібного розв\'язку) та закон Діла–Гроува для одного шару з бар\'єром.', formula: 'L^2 + 2\\lambda L = 2aD_W t' },
  obs_slopes: { title: 'Опорні нахили', desc: 'У подвійних логарифмах степеневий закон L ∝ tⁿ стає прямою з нахилом n. Пунктири показують n = 1 (реакційний контроль) і n = ½ (дифузійний контроль).' },
  obs_lambda: { title: 'λ = D_W/κ · перехідна товщина', desc: 'Горизонтальна лінія для кожної фази з бар\'єром. Коли товщина шару перетинає λ, лімітуюча стадія змінюється з реакції на дифузію.' },
  obs_n: { title: 'n(t) · локальний показник росту', desc: 'Нахил кривої в подвійних логарифмах, d ln L / d ln t. Значення 1 означає лінійний ріст, ½ — параболічний, від\'ємне — шар поглинається сусідом.' }
};

const state = {
  preset: 'gt2', nph: 2, hA: INF, tEnd: 20, sel: 0,
  phases: [{ c: 1 / 3, D: 1, kappa: 5 }, { c: 0.5, D: 1, kappa: 0.2 }, { c: 0.75, D: 1, kappa: INF }],
  run: null, th: null, t: 0, playing: false, lastFrame: 0, speedIdx: 3, view: 'auto'
};

/* хімічна формула за складом (лише для «гарних» дробів) */
function formula(c) {
  const sub = s => String(s).replace(/\d/g, d => '₀₁₂₃₄₅₆₇₈₉'[d]);
  for (const q of [2, 3, 4, 5]) {
    const p = Math.round(c * q);
    if (p > 0 && p < q && Math.abs(c - p / q) < 0.0035) {
      const g = (a, b) => b ? g(b, a % b) : a, d = g(p, q - p);
      const a = (q - p) / d, b = p / d;
      return 'A' + (a > 1 ? sub(a) : '') + 'B' + (b > 1 ? sub(b) : '');
    }
  }
  return '';
}
const phLabel = i => { const f = formula(state.phases[i].c); return f ? `${PH_NAME[i]} · ${f}` : PH_NAME[i]; };

/* ============================================================
   РОЗРАХУНОК І ТЕОРІЯ
   ============================================================ */
function curPhases() { return state.phases.slice(0, state.nph).map(f => ({ c: f.c, D: f.D, kappa: f.kappa })); }

function compute(keepT) {
  const ph = curPhases();
  const frac = state.run ? state.t / state.run.tEnd : 0;
  const run = simulate({ phases: ph, hA: state.hA, tEnd: state.tEnd });
  run.tEnd = state.tEnd; run.phases = ph; run.hA = state.hA;
  const N = run.t.length, n = ph.length;
  // геометрія кожного запису: межі та ширина зони
  run.bounds = []; run.W = new Float64Array(N); run.zoneL = new Float64Array(N); run.zoneR = new Float64Array(N);
  for (let j = 0; j < N; j++) {
    let x = run.X0[j]; const b = [x];
    for (let i = 0; i < n; i++) if (run.alive[j][i]) { x += run.L[j][i]; b.push(x); }
    run.bounds.push(b);
    run.zoneL[j] = run.Agone[j] ? -state.hA : run.X0[j]; run.zoneR[j] = x; run.W[j] = x - run.X0[j];
  }
  // локальний показник росту n = d ln L / d ln t: різниця у вікні t/1.15 … 1.15t,
  // біля кінця вікно зсувається вліво (одностороння оцінка)
  run.nexp = [];
  const tLast = run.t[N - 1];
  for (let i = 0; i < n; i++) {
    const arr = new Float64Array(N).fill(NaN);
    for (let j = 0; j < N; j++) {
      const t = run.t[j]; if (!(t > 0) || !run.alive[j][i]) continue;
      let t2 = Math.min(t * 1.15, tLast), t1 = t2 / 1.3225;
      const a = idxAt(run, t1), b = idxAt(run, t2);
      if (run.t[a] <= 0 || b <= a || run.t[b] / run.t[a] < 1.1) continue;
      let ok = true; for (let q = a; q <= b; q++) if (!run.alive[q][i] || !(run.L[q][i] > 1e-4 * run.W[q])) { ok = false; break; }
      if (!ok) continue;
      arr[j] = Math.log(run.L[b][i] / run.L[a][i]) / Math.log(run.t[b] / run.t[a]);
    }
    run.nexp.push(arr);
  }
  // правило адитивності ⟨x²⟩ = Σ Δc X² (лише масивна пара)
  run.add = new Float64Array(N).fill(NaN);
  const sumD = ph.reduce((s, f) => s + f.D, 0);
  if (!Number.isFinite(state.hA)) for (let j = 0; j < N; j++) {
    const cs = [0]; for (let i = 0; i < n; i++) if (run.alive[j][i]) cs.push(ph[i].c); cs.push(1);
    let m2 = 0; const b = run.bounds[j];
    for (let k = 0; k < b.length; k++) m2 += (cs[k + 1] - cs[k]) * b[k] * b[k];
    if (run.t[j] > 0) run.add[j] = m2 / (2 * sumD * run.t[j]);
  }
  run.tMax = run.truncated ? run.tReached : state.tEnd;   // доки реально пораховано
  state.run = run;
  state.th = theory(run);
  state.t = keepT ? Math.min(frac * state.tEnd, run.tMax) : 0;
  $('time_slider').value = Math.round(state.t / run.tMax * 1000);
  updateNotes();
  redraw();
}

function theory(run) {
  const ph = run.phases, n = ph.length, bulk = !Number.isFinite(run.hA);
  const allDiff = ph.every(f => !Number.isFinite(f.kappa));
  const th = { curves: [], rows: [], caption: '' };
  const N = run.t.length, last = N - 1, tE = run.t[last];
  const tol = (a, b) => Math.abs(a - b) / Math.max(Math.abs(b), 1e-300);
  // 1. самоподібний параболічний розв'язок
  if (bulk && allDiff && n > 1) {
    const k = parabolicK(ph);
    th.k = k;
    for (let i = 0; i < n; i++) {
      th.curves.push({ i, f: t => k[i] * Math.sqrt(t) });
      th.rows.push({ q: `k<sub>${PH_NAME[i]}</sub> = L/√t`, m: run.L[last][i] / Math.sqrt(tE), t: k[i], rel: tol(run.L[last][i] / Math.sqrt(tE), k[i]), d: 6,
        note: 'самоподібний розв\'язок L = k√t (Кідсон)' });
    }
  }
  // 2. один шар з бар'єром — закон Діла–Гроува
  if (bulk && n === 1) {
    const f = ph[0], a = 1 / (f.c * (1 - f.c)), lam = Number.isFinite(f.kappa) ? f.D / f.kappa : 0;
    const L = t => -lam + Math.sqrt(lam * lam + 2 * a * f.D * t);
    th.curves.push({ i: 0, f: L });
    for (const tt of [tE / 100, tE / 10, tE]) {
      const j = idxAt(run, tt), tm = run.t[j];
      th.rows.push({ q: `L(t = ${fmtG(tm)})`, m: run.L[j][0], t: L(tm), rel: tol(run.L[j][0], L(tm)), d: 6,
        note: lam > 0 ? 'L² + 2λL = 2aD<sub>W</sub>t (Діл–Гроув)' : 'L² = 2D<sub>W</sub>t / c(1 − c)' });
    }
  }
  // 3. правило адитивності і площина Матано
  if (bulk && N > 2) {
    th.rows.push({ q: '⟨x²⟩ / 2ΣD<sub>W</sub>t', m: run.add[last], t: allDiff ? 1 : NaN, rel: allDiff ? Math.abs(run.add[last] - 1) : NaN, d: 6,
      note: allDiff ? 'правило адитивності (Гусак–Сторожук)' : 'з бар\'єрами менше 1: частина рушійної сили йде на реакцію' });
    const cs = [0]; for (let i = 0; i < n; i++) if (run.alive[last][i]) cs.push(ph[i].c); cs.push(1);
    let m1 = 0; const b = run.bounds[last]; for (let k = 0; k < b.length; k++) m1 += (cs[k + 1] - cs[k]) * b[k];
    th.rows.push({ q: 'Σ Δc·X<sub>k</sub> / W', m: m1 / Math.max(run.W[last], 1e-300), t: 0, rel: Math.abs(m1 / Math.max(run.W[last], 1e-300)), abs: true, d: 2,
      note: 'площина Матано лишається в x = 0 (збереження B)' });
  }
  // 4. критична товщина для двох фаз (масивна пара)
  const births = run.events.filter(e => e.type === 'birth' && e.t > 0);
  if (bulk && n === 2 && births.length) {
    const e = births[0], i = e.i, o = 1 - i, [c1, c2] = [ph[0].c, ph[1].c];
    let Lc = NaN;
    if (i === 1 && Number.isFinite(ph[1].kappa)) Lc = ph[0].D * ((1 - c2) / (ph[1].kappa * (1 - c1)) - (Number.isFinite(ph[0].kappa) ? 1 / ph[0].kappa : 0));
    if (i === 0 && Number.isFinite(ph[0].kappa)) Lc = ph[1].D * (c1 / (ph[0].kappa * c2) - (Number.isFinite(ph[1].kappa) ? 1 / ph[1].kappa : 0));
    if (Number.isFinite(Lc)) {
      th.Lcrit = { i: o, L: Lc };
      th.rows.push({ q: `L<sub>${PH_NAME[o]}</sub> у мить появи ${PH_NAME[i]}`, m: e.L[o], t: Lc, rel: tol(e.L[o], Lc), d: 5,
        note: 'критична товщина сусіда (Гьозеле–Ту)' });
    }
  }
  // 5. запізніла поява середньої фази з трьох
  if (bulk && n === 3 && Number.isFinite(ph[1].kappa) && !Number.isFinite(ph[0].kappa) && !Number.isFinite(ph[2].kappa)) {
    const e = births.find(q => q.i === 1);
    const k = parabolicK([ph[0], ph[2]]);
    const [c1, c2, c3] = [ph[0].c, ph[1].c, ph[2].c], a = 1 / (c3 - c2) + 1 / (c2 - c1);
    const ts = ((ph[0].D / (k[0] * (c2 - c1)) + ph[2].D / (k[1] * (c3 - c2))) / (ph[1].kappa * a)) ** 2;
    th.tstar = ts;
    if (e) th.rows.push({ q: 't* появи фази γ', m: e.t, t: ts, rel: tol(e.t, ts), d: 5, note: 'потоки сусідів D/(k√t) спадають до порогу κa' });
    else th.rows.push({ q: 't* появи фази γ', m: NaN, t: ts, rel: NaN, d: 5, note: 'фаза ще не з\'явилася: збільште t<sub>max</sub>' });
  }
  // 6. тонка плівка
  if (!bulk) {
    const h = run.hA;
    let err = 0;
    for (let j = 0; j < N; j++) {
      const rest = run.Agone[j] ? 0 : run.X0[j] + h;
      let inv = rest; for (let i = 0; i < n; i++) inv += (1 - ph[i].c) * run.L[j][i];
      err = Math.max(err, Math.abs(inv - h) / h);
    }
    th.rows.push({ q: 'max |Σ(1 − c)L + h<sub>A</sub> − h<sub>0</sub>| / h<sub>0</sub>', m: err, t: 0, rel: err, abs: true, d: 2, note: 'кількість атомів A зберігається' });
    const eg = run.events.find(q => q.type === 'Agone');
    if (eg) {
      const al = run.alive[idxAt(run, eg.t * (1 - 1e-9))];
      const only = al.filter(Boolean).length === 1 ? al.indexOf(true) : -1;
      if (only >= 0) {
        const f = ph[only], a = 1 / f.c + 1 / (1 - f.c), lam = Number.isFinite(f.kappa) ? f.D / f.kappa : 0;
        const Lx = h / (1 - f.c), tx = (Lx * Lx / 2 + lam * Lx) / (a * f.D);
        th.rows.push({ q: 'момент вичерпання A', m: eg.t, t: tx, rel: tol(eg.t, tx), d: 5, note: `фаза ${PH_NAME[only]} доросла до h<sub>A</sub>/(1 − c) = ${fmtG(Lx)}` });
      }
    }
    const lastAl = run.alive[last].map((v, i) => v ? i : -1).filter(v => v >= 0);
    // лише коли A вичерпано І лишилась одна фаза: інакше перетворення ще триває
    if (lastAl.length === 1 && run.Agone[last] && !run.truncated) {
      const i = lastAl[0];
      th.rows.push({ q: `L<sub>${PH_NAME[i]}</sub> у кінцевому стані`, m: run.L[last][i], t: h / (1 - ph[i].c), rel: tol(run.L[last][i], h / (1 - ph[i].c)), d: 5, note: 'уся плівка A перетворена на одну фазу' });
    }
  }
  if (!th.rows.length) th.caption = 'Для цієї комбінації параметрів точного аналітичного розв\'язку немає. Перевірки з\'являються для масивної пари без бар\'єрів, для одного шару, для двох фаз з бар\'єрами та для плівки.';
  else th.caption = 'Зелений колір — відносна розбіжність менше 10⁻³, жовтий — до 10⁻², червоний — більше. Теорія рахується незалежно від інтегратора: самоподібні константи ітераціями Гаусса–Зейделя, решта — у замкненому вигляді.';
  return th;
}

/* ============================================================
   ДОПОМІЖНЕ
   ============================================================ */
function idxAt(run, t) {
  let lo = 0, hi = run.t.length - 1;
  if (t <= run.t[0]) return 0;
  if (t >= run.t[hi]) return hi;
  while (hi - lo > 1) { const m = (lo + hi) >> 1; if (run.t[m] <= t) lo = m; else hi = m; }
  return lo;
}
function snap(t) {        // стан у момент t (лінійна інтерполяція між записами з тим самим набором фаз)
  const run = state.run, j = idxAt(run, t), n = run.phases.length;
  const j2 = Math.min(j + 1, run.t.length - 1);
  const same = run.alive[j].every((v, i) => v === run.alive[j2][i]) && run.Agone[j] === run.Agone[j2];
  const w = (same && run.t[j2] > run.t[j]) ? Math.min(1, Math.max(0, (t - run.t[j]) / (run.t[j2] - run.t[j]))) : 0;
  const L = []; for (let i = 0; i < n; i++) L.push(run.L[j][i] + w * (run.L[j2][i] - run.L[j][i]));
  return { j, t, X0: run.X0[j] + w * (run.X0[j2] - run.X0[j]), L, alive: run.alive[j], Agone: run.Agone[j] };
}
function fmtG(v, p = 4) {
  if (!Number.isFinite(v)) return '—';
  const a = Math.abs(v);
  if (a === 0) return '0';
  if (a >= 1e4 || a < 1e-3) return v.toExponential(2).replace('e', '·10^').replace(/\^\+?(-?)(\d+)/, (m, s, d) => '<sup>' + (s ? '−' : '') + d + '</sup>');
  return (+v.toPrecision(p)).toString();
}
const fmtPlain = (v, p = 4) => fmtG(v, p).replace(/<\/?sup>/g, '');

/* ============================================================
   МАЛЮВАННЯ
   ============================================================ */
function xRange(sn) {
  const run = state.run;
  let l, r;
  if (state.view === 'fixed') {
    l = Infinity; r = -Infinity;
    for (let j = 0; j < run.t.length; j++) { l = Math.min(l, run.zoneL[j]); r = Math.max(r, run.zoneR[j]); }
  } else {
    l = sn.Agone ? -state.hA : sn.X0;
    r = sn.X0 + sn.L.reduce((s, v, i) => s + (sn.alive[i] ? v : 0), 0);
  }
  l = Math.min(l, 0); r = Math.max(r, 0);
  let fin = 0; const jl = run.t.length - 1;
  fin = run.zoneR[jl] - run.zoneL[jl];
  const span0 = r - l, span = Math.max(span0, 0.08 * fin, 1e-6);
  if (span > span0) { const mid = (l + r) / 2; l = mid - span / 2; r = mid + span / 2; }
  const film = Number.isFinite(state.hA);
  return { xMin: film ? Math.min(-state.hA - 0.12 * span, l - 0.3 * span) : l - 0.3 * span, xMax: r + 0.3 * span };
}
function segments(sn) {
  const run = state.run, n = run.phases.length, seg = [];
  const film = Number.isFinite(state.hA);
  let x = sn.X0;
  if (!sn.Agone) seg.push({ k: 'A', x0: film ? -state.hA : -Infinity, x1: sn.X0, c: 0 });
  for (let i = 0; i < n; i++) if (sn.alive[i]) { seg.push({ k: i, x0: x, x1: x + sn.L[i], c: run.phases[i].c }); x += sn.L[i]; }
  seg.push({ k: 'B', x0: x, x1: Infinity, c: 1 });
  return seg;
}
function drawProfile() {
  const c = $('profCanvas'), P = beginPlot(c), { ctx, dpr } = P;
  const sn = snap(state.t), R = xRange(sn);
  const A = axes(P, { xMin: R.xMin, xMax: R.xMax, yMin: 0, yMax: 1.05, yTicks: [0, 0.25, 0.5, 0.75, 1], xLabel: 'x', yLabel: 'c — частка B' });
  clip(P, A);
  const film = Number.isFinite(state.hA);
  // рівні складу фаз
  state.run.phases.forEach((f, i) => { hline(ctx, A, f.c, PH_COL[i], [2 * dpr, 4 * dpr], 0.35); });
  // сходинки
  const seg = segments(sn);
  ctx.lineCap = 'round';
  let prev = null;
  for (const s of seg) {
    const x0 = Math.max(A.X(Math.max(s.x0, R.xMin)), A.pL), x1 = Math.min(A.X(Math.min(s.x1, R.xMax)), A.W - A.pR);
    const col = s.k === 'A' ? cssv('--text-mute') : s.k === 'B' ? COL.Bline : PH_COL[s.k];
    if (prev !== null) { ctx.strokeStyle = cssv('--text-dim'); ctx.lineWidth = 1.2 * dpr; ctx.beginPath(); ctx.moveTo(x0, A.Y(prev)); ctx.lineTo(x0, A.Y(s.c)); ctx.stroke(); }
    if (x1 > x0) { ctx.strokeStyle = col; ctx.lineWidth = 3 * dpr; ctx.beginPath(); ctx.moveTo(x0, A.Y(s.c)); ctx.lineTo(x1, A.Y(s.c)); ctx.stroke(); }
    prev = s.c;
  }
  // площина Матано і поверхня
  vline(ctx, A, 0, cssv('--text-mute'), [5 * dpr, 4 * dpr], 0.8);
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${10 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText('x = 0, початкова межа', A.X(0) + 5 * dpr, A.pT + 4 * dpr);
  if (film) {
    const xs = A.X(-state.hA);
    ctx.fillStyle = 'rgba(255,255,255,0.7)'; ctx.fillRect(A.pL, A.pT, Math.max(0, xs - A.pL), A.iH);
    ctx.strokeStyle = cssv('--text'); ctx.lineWidth = 2 * dpr; ctx.beginPath(); ctx.moveTo(xs, A.pT); ctx.lineTo(xs, A.H - A.pB); ctx.stroke();
    ctx.fillStyle = cssv('--text-mute'); ctx.textAlign = 'right'; ctx.fillText('поверхня', xs - 5 * dpr, A.pT + 4 * dpr);
  }
  // підписи рівнів
  ctx.textAlign = 'right'; ctx.textBaseline = 'bottom'; ctx.font = `${10.5 * dpr}px Inter,sans-serif`;
  state.run.phases.forEach((f, i) => { ctx.fillStyle = PH_COL[i]; ctx.fillText(`${phLabel(i)} · c = ${(+f.c.toFixed(3))}`, A.W - A.pR - 6 * dpr, A.Y(f.c) - 3 * dpr); });
  ctx.restore();
  drawBand(sn, R);
}
function hatch(ctx, x, y, w, h, color, step) {
  ctx.save(); ctx.beginPath(); ctx.rect(x, y, w, h); ctx.clip();
  ctx.strokeStyle = color; ctx.lineWidth = 1;
  for (let s = -h; s < w + h; s += step) { ctx.beginPath(); ctx.moveTo(x + s, y + h); ctx.lineTo(x + s + h, y); ctx.stroke(); }
  ctx.restore();
}
function drawBand(sn, R) {
  const c = $('bandCanvas'); resizeCanvas(c);
  const ctx = c.getContext('2d'), dpr = window.devicePixelRatio || 1, W = c.width, H = c.height;
  ctx.fillStyle = cssv('--surface'); ctx.fillRect(0, 0, W, H);
  const pL = 52 * dpr, pR = 18 * dpr, y0 = 14 * dpr, bh = H - 40 * dpr;
  const X = x => pL + (W - pL - pR) * (x - R.xMin) / (R.xMax - R.xMin);
  const film = Number.isFinite(state.hA);
  ctx.save(); ctx.beginPath(); ctx.rect(pL, 0, W - pL - pR, H); ctx.clip();
  for (const s of segments(sn)) {
    const x0 = Math.max(X(s.x0), pL - 2), x1 = Math.min(X(s.x1), W - pR + 2);
    if (!(x1 > x0)) continue;
    if (s.k === 'A') { ctx.fillStyle = '#e4e4ea'; ctx.fillRect(x0, y0, x1 - x0, bh); hatch(ctx, x0, y0, x1 - x0, bh, '#c4c4cc', 7 * dpr); }
    else if (s.k === 'B') { ctx.fillStyle = COL.B; ctx.fillRect(x0, y0, x1 - x0, bh); }
    else { ctx.fillStyle = PH_COL[s.k]; ctx.globalAlpha = 0.82; ctx.fillRect(x0, y0, x1 - x0, bh); ctx.globalAlpha = 1; }
    // підпис
    ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    const mid = (Math.max(x0, pL) + Math.min(x1, W - pR)) / 2, w = Math.min(x1, W - pR) - Math.max(x0, pL);
    if (s.k === 'A' || s.k === 'B') {
      if (w > 30 * dpr) { ctx.fillStyle = cssv('--text'); ctx.font = `italic ${15 * dpr}px Newsreader,Georgia,serif`; ctx.fillText(s.k, mid, y0 + bh / 2); }
    } else if (w > 40 * dpr) {
      ctx.fillStyle = '#ffffff'; ctx.font = `italic ${14 * dpr}px Newsreader,Georgia,serif`;
      ctx.fillText(PH_NAME[s.k], mid, y0 + bh / 2 - (w > 70 * dpr ? 8 * dpr : 0));
      if (w > 70 * dpr) { ctx.font = `${10 * dpr}px Inter,sans-serif`; ctx.fillText(fmtPlain(s.x1 - s.x0, 3), mid, y0 + bh / 2 + 9 * dpr); }
    }
  }
  if (film) {
    const xs = X(-state.hA);
    ctx.fillStyle = cssv('--surface'); ctx.fillRect(pL, 0, Math.max(0, xs - pL), H);
    ctx.strokeStyle = cssv('--text'); ctx.lineWidth = 2 * dpr; ctx.beginPath(); ctx.moveTo(xs, y0 - 4 * dpr); ctx.lineTo(xs, y0 + bh + 4 * dpr); ctx.stroke();
  }
  // Матано
  ctx.strokeStyle = cssv('--text-mute'); ctx.setLineDash([5 * dpr, 4 * dpr]); ctx.lineWidth = 1 * dpr;
  ctx.beginPath(); ctx.moveTo(X(0), y0 - 4 * dpr); ctx.lineTo(X(0), y0 + bh + 4 * dpr); ctx.stroke(); ctx.setLineDash([]);
  ctx.restore();
  // масштабна лінійка
  const span = R.xMax - R.xMin, raw = span / 5, mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 5, 10].map(v => v * mag).find(v => v >= raw) || raw;
  const len = (W - pL - pR) * step / span, yb = H - 12 * dpr;
  ctx.strokeStyle = cssv('--text-mute'); ctx.lineWidth = 1.2 * dpr;
  ctx.beginPath(); ctx.moveTo(pL, yb); ctx.lineTo(pL + len, yb); ctx.moveTo(pL, yb - 4 * dpr); ctx.lineTo(pL, yb + 4 * dpr); ctx.moveTo(pL + len, yb - 4 * dpr); ctx.lineTo(pL + len, yb + 4 * dpr); ctx.stroke();
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${10 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
  ctx.fillText(fmtPlain(step, 3) + ' ℓ', pL + len + 6 * dpr, yb);
}

function drawL() {
  const run = state.run, c = $('lGraph'), P = beginPlot(c), { ctx, dpr } = P, n = run.phases.length;
  let yMax = 0;
  for (let j = 0; j < run.t.length; j++) for (let i = 0; i < n; i++) if (run.alive[j][i]) yMax = Math.max(yMax, run.L[j][i]);
  yMax = Math.max(yMax * 1.08, 1e-9);
  const A = axes(P, { xMin: 0, xMax: run.tMax, yMin: 0, yMax, xLabel: 't', yLabel: 'L' });
  clip(P, A);
  for (const cv of state.th.curves) {
    const xs = [], ys = [];
    for (let q = 0; q <= 300; q++) { const t = run.tMax * q / 300; xs.push(t); ys.push(cv.f(t)); }
    line(ctx, xs, ys, A.X, A.Y, PH_COL[cv.i], 1.4 * dpr, [5 * dpr, 4 * dpr]);
  }
  for (let i = 0; i < n; i++) {
    const ys = run.L.map((l, j) => run.alive[j][i] ? l[i] : NaN);
    line(ctx, run.t, ys, A.X, A.Y, PH_COL[i], 2 * dpr);
  }
  if (state.th.Lcrit) hline(ctx, A, state.th.Lcrit.L, COL.lam, [3 * dpr, 3 * dpr], 0.7);
  vline(ctx, A, state.t, cssv('--text-mute'), [2 * dpr, 3 * dpr], 0.7);
  ctx.restore();
  if (state.th.Lcrit) note(P, A, `пунктир: критична товщина L* = ${fmtPlain(state.th.Lcrit.L)} для фази ${PH_NAME[state.th.Lcrit.i]}`, COL.lam);
}
function drawLog() {
  const run = state.run, c = $('logGraph'), P = beginPlot(c), { ctx, dpr } = P, n = run.phases.length;
  const tMin = run.tMax * 1e-5, tMax = run.tMax;
  let lo = Infinity, hi = 0;
  for (let j = 0; j < run.t.length; j++) if (run.t[j] >= tMin) for (let i = 0; i < n; i++) if (run.alive[j][i] && run.L[j][i] > 0) { lo = Math.min(lo, run.L[j][i]); hi = Math.max(hi, run.L[j][i]); }
  if (!(hi > 0)) { lo = 1e-3; hi = 1; }
  lo = Math.max(lo, hi * 1e-5);
  const lams = run.phases.map(f => Number.isFinite(f.kappa) ? f.D / f.kappa : NaN);
  lams.forEach(l => { if (l > 0 && l < hi * 3) { lo = Math.min(lo, l); hi = Math.max(hi, l); } });
  const yMin = Math.pow(10, Math.floor(Math.log10(lo))), yMax = Math.pow(10, Math.ceil(Math.log10(hi)));
  const yCut = yMin * 1.0000001;   // нижче осі лінію не ведемо: це «хвіст» народження з нуля
  const A = axes(P, { xMin: tMin, xMax: tMax, yMin, yMax, logX: true, logY: true, xLabel: 'lg t', yLabel: 'lg L' });
  clip(P, A);
  // опорні нахили від лівого нижнього кута
  const anchorT = tMin, anchorL = yMin * 3;
  const g1 = [anchorT, tMax], g1y = [anchorL, anchorL * tMax / anchorT];
  const g2y = [anchorL, anchorL * Math.sqrt(tMax / anchorT)];
  line(ctx, g1, g1y, A.X, A.Y, COL.dim, 1 * dpr, [1.5 * dpr, 3 * dpr]);
  line(ctx, g1, g2y, A.X, A.Y, COL.dim, 1 * dpr, [1.5 * dpr, 3 * dpr]);
  ctx.fillStyle = COL.dim; ctx.font = `${10 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
  const tl = tMin * Math.pow(tMax / tMin, 0.15);
  if (anchorL * tl / anchorT < yMax) ctx.fillText('∝ t', A.X(tl) - 14 * dpr, A.Y(anchorL * tl / anchorT) - 2 * dpr);
  const t2 = tMin * Math.pow(tMax / tMin, 0.3);
  ctx.textBaseline = 'top';
  ctx.fillText('∝ √t', A.X(t2), A.Y(anchorL * Math.sqrt(t2 / anchorT)) + 3 * dpr);
  ctx.textBaseline = 'bottom';
  lams.forEach((l, i) => { if (l > yMin && l < yMax) { hline(ctx, A, l, PH_COL[i], [6 * dpr, 3 * dpr], 0.55); ctx.fillStyle = PH_COL[i]; ctx.textAlign = 'left'; ctx.fillText(`λ(${PH_NAME[i]}) = ${fmtPlain(l, 3)}`, A.pL + 6 * dpr, A.Y(l) - 2 * dpr); } });
  for (const cv of state.th.curves) {
    const xs = [], ys = [];
    for (let q = 0; q <= 200; q++) { const t = tMin * Math.pow(tMax / tMin, q / 200); xs.push(t); ys.push(cv.f(t)); }
    line(ctx, xs, ys, A.X, A.Y, PH_COL[cv.i], 1.4 * dpr, [5 * dpr, 4 * dpr]);
  }
  for (let i = 0; i < n; i++) {
    const xs = [], ys = [];
    for (let j = 0; j < run.t.length; j++) { if (run.t[j] < tMin) continue; xs.push(run.t[j]); ys.push(run.alive[j][i] && run.L[j][i] > yCut ? run.L[j][i] : NaN); }
    line(ctx, xs, ys, A.X, A.Y, PH_COL[i], 2 * dpr);
  }
  if (state.t > tMin) vline(ctx, A, state.t, cssv('--text-mute'), [2 * dpr, 3 * dpr], 0.7);
  ctx.restore();
}
function drawN() {
  const run = state.run, c = $('nGraph'), P = beginPlot(c), { ctx, dpr } = P, n = run.phases.length;
  const tMin = run.tMax * 1e-5, tMax = run.tMax;
  let yMin = 0, yMax = 1.2;
  for (let i = 0; i < n; i++) for (let j = 0; j < run.t.length; j++) { const v = run.nexp[i][j]; if (Number.isFinite(v) && run.t[j] >= tMin) { yMin = Math.min(yMin, v); yMax = Math.max(yMax, v); } }
  yMin = Math.max(yMin, -2); yMax = Math.min(yMax, 2);
  const A = axes(P, { xMin: tMin, xMax: tMax, yMin: yMin < 0 ? Math.floor(yMin * 2) / 2 : 0, yMax: Math.ceil(yMax * 5) / 5, logX: true, xLabel: 'lg t', yLabel: 'n = d ln L / d ln t' });
  clip(P, A);
  hline(ctx, A, 1, COL.dim, [4 * dpr, 4 * dpr], 0.8);
  hline(ctx, A, 0.5, COL.dim, [4 * dpr, 4 * dpr], 0.8);
  ctx.fillStyle = COL.dim; ctx.font = `${10 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
  ctx.fillText('n = 1 · реакція', A.pL + 6 * dpr, A.Y(1) - 2 * dpr);
  ctx.fillText('n = ½ · дифузія', A.pL + 6 * dpr, A.Y(0.5) - 2 * dpr);
  for (const e of run.events) if (e.type === 'birth' && e.t > tMin) vline(ctx, A, e.t, PH_COL[e.i], [3 * dpr, 3 * dpr], 0.45);
  for (let i = 0; i < n; i++) {
    const xs = [], ys = [];
    for (let j = 0; j < run.t.length; j++) { if (run.t[j] < tMin) continue; xs.push(run.t[j]); ys.push(run.nexp[i][j]); }
    line(ctx, xs, ys, A.X, A.Y, PH_COL[i], 2 * dpr);
  }
  if (state.t > tMin) vline(ctx, A, state.t, cssv('--text-mute'), [2 * dpr, 3 * dpr], 0.7);
  ctx.restore();
}

function updateStats() {
  const run = state.run, sn = snap(state.t), n = run.phases.length;
  $('st_t').innerHTML = fmtG(state.t);
  const W = sn.L.reduce((s, v, i) => s + (sn.alive[i] ? v : 0), 0);
  $('st_W').innerHTML = fmtG(W);
  const regimes = [];
  for (let i = 0; i < 3; i++) {
    const on = i < n;
    document.querySelectorAll('.stat.ph' + i).forEach(el => el.style.display = on ? '' : 'none');
    if (!on) continue;
    $('st_L' + i).innerHTML = sn.alive[i] ? fmtG(sn.L[i]) : '<span class="small">немає</span>';
    const nv = run.nexp[i][sn.j];
    $('st_n' + i).innerHTML = sn.alive[i] && Number.isFinite(nv) ? nv.toFixed(3) : '—';
    // МЕХАНІЗМ переносу визначається відношенням опорів L/λ, а не показником n:
    // n відчуває ще й конкуренцію сусідів та моменти появи фаз.
    let mech;
    if (!sn.alive[i]) mech = state.t === 0 ? 'ще не з\'явилася' : (run.events.some(e => e.type === 'death' && e.i === i && e.t <= state.t) ? 'поглинута сусідом' : 'пригнічена сусідами');
    else if (!Number.isFinite(run.phases[i].kappa)) mech = 'дифузійний контроль (бар\'єра немає)';
    else {
      const rat = sn.L[i] / (run.phases[i].D / run.phases[i].kappa);
      mech = rat < 0.3 ? `реакційний контроль (L/λ = ${rat.toFixed(2)})`
           : rat > 3 ? `дифузійний контроль (L/λ = ${rat.toFixed(2)})`
           : `змішаний опір (L/λ = ${rat.toFixed(2)})`;
    }
    let shape = '';
    if (sn.alive[i] && Number.isFinite(nv)) shape = nv < -0.02 ? `, товщина спадає (n = ${nv.toFixed(2)})` : `, n = ${nv.toFixed(2)}`;
    else if (sn.alive[i]) shape = ', щойно з\'явилася';
    regimes.push(`<span style="color:${PH_COL[i]};font-family:var(--font-display);font-style:italic;font-size:14px;">${PH_NAME[i]}</span> ${mech}${shape}`);
  }
  $('st_regime').innerHTML = regimes.join('<br>');
  const film = Number.isFinite(state.hA);
  $('st_hA').innerHTML = film ? (sn.Agone ? '0 · вичерпано' : fmtG(sn.X0 + state.hA)) : '∞';
  const a = run.add[sn.j];
  $('st_add').innerHTML = film ? '<span class="small">лише для масивної пари</span>' : (Number.isFinite(a) ? a.toFixed(5) : '—');
  $('timeVal').textContent = 't = ' + fmtPlain(state.t, 3);
  for (let i = 0; i < 3; i++) document.querySelectorAll('.lg-ph' + i).forEach(el => el.style.display = i < n ? '' : 'none');
  $('lgTheory').style.display = state.th.curves.length ? '' : 'none';
}
function updateChecks() {
  const th = state.th;
  const cls = r => !Number.isFinite(r) ? '' : r < 1e-3 ? 'color:#1d8348' : r < 1e-2 ? 'color:#b7791f' : 'color:#c2410c';
  $('checkBody').innerHTML = th.rows.length ? th.rows.map(r => {
    const m = r.abs ? fmtG(r.m, 2) : (Number.isFinite(r.m) ? (+r.m.toPrecision(r.d + 1)).toString() : '—');
    const t = Number.isFinite(r.t) ? (r.abs ? '0' : (+r.t.toPrecision(r.d + 1)).toString()) : '—';
    return `<tr><td>${r.q}</td><td style="${cls(r.rel)}">${m}</td><td>${t}</td><td class="muted">${r.note}</td></tr>`;
  }).join('') : '<tr><td colspan="4" class="muted">аналітичної перевірки для цього набору немає</td></tr>';
  $('checkCaption').textContent = th.caption;
}
function updateNotes() {
  const p = PRESETS.find(q => q.value === state.preset);
  const run = state.run;
  let extra = [];
  run.phases.forEach((f, i) => { if (Number.isFinite(f.kappa)) extra.push(`λ<sub>${PH_NAME[i]}</sub> = ${fmtG(f.D / f.kappa)}`); });
  const ev = run.events.filter(e => e.t > 0).map(e => e.type === 'birth' ? `t = ${fmtG(e.t)}: з'являється ${PH_NAME[e.i]}` : e.type === 'death' ? `t = ${fmtG(e.t)}: ${PH_NAME[e.i]} поглинута` : `t = ${fmtG(e.t)}: плівку A вичерпано`);
  $('modeNote').innerHTML = p.description + (extra.length ? '<br>Перехідні товщини λ = D<sub>W</sub>/κ: &nbsp;' + extra.join(', &nbsp;') : '');
  const trunc = run.truncated ? `<b style="color:#c2410c;">розрахунок обірвано на t = ${fmtPlain(run.tReached, 4)} з ${fmtPlain(state.tEnd, 4)}</b> — вичерпано ліміт кроків. ` : '';
  $('progressLine').innerHTML = trunc + `<b>${run.steps}</b> кроків RK4, ${run.t.length} збережених точок` + (ev.length ? '. Події: ' + ev.slice(0, 6).join('; ') + (ev.length > 6 ? '; …' : '') : '. Подій після старту немає: набір фаз не змінювався.');
}
function redraw() { if (!state.run) return; drawProfile(); drawL(); drawLog(); drawN(); updateStats(); updateChecks(); }

/* ============================================================
   КЕРУВАННЯ
   ============================================================ */
function updateStatusPill() {
  $('statusPill').classList.toggle('running', state.playing);
  $('statusLabel').textContent = state.playing ? 'RUN' : 'PAUSE';
}
function loop(ts) {
  requestAnimationFrame(loop);
  const dt = state.lastFrame ? (ts - state.lastFrame) / 1000 : 0;
  state.lastFrame = ts;
  if (!state.playing || !state.run) return;
  const tM = state.run.tMax;
  state.t += dt * SPEEDS[state.speedIdx] * tM / 8;
  if (state.t >= tM) { state.t = tM; state.playing = false; updateStatusPill(); }
  $('time_slider').value = Math.round(state.t / tM * 1000);
  redraw();
}
const fmtD = v => v >= 10 ? v.toFixed(1) : v >= 0.1 ? v.toFixed(2) : v.toFixed(3);
function syncControls() {
  $('nph_slider').value = state.nph; $('nph_val').textContent = state.nph;
  const film = Number.isFinite(state.hA);
  $('hA_slider').value = film ? Math.log10(state.hA) : 1.75; $('hA_val').textContent = film ? fmtPlain(state.hA, 3) : 'масивна';
  $('tEnd_slider').value = Math.log10(state.tEnd); $('tEnd_val').textContent = fmtPlain(state.tEnd, 3);
  document.querySelectorAll('#phaseTabs button').forEach(b => {
    const k = +b.dataset.ph; b.classList.toggle('active', k === state.sel); b.disabled = k >= state.nph;
    b.textContent = 'фаза ' + PH_NAME[k];
  });
  const f = state.phases[state.sel];
  $('c_slider').value = f.c; $('c_val').textContent = (+f.c.toFixed(3)).toString();
  $('D_slider').value = Math.log10(f.D); $('D_val').textContent = fmtD(f.D);
  $('k_slider').value = Number.isFinite(f.kappa) ? Math.log10(f.kappa) : 2.5; $('k_val').textContent = Number.isFinite(f.kappa) ? fmtD(f.kappa) : '∞';
  const fm = formula(f.c);
  $('phaseNote').innerHTML = `<span style="color:${PH_COL[state.sel]}">${PH_NAME[state.sel]}</span>` + (fm ? ` · склад ${fm}` : '') +
    (Number.isFinite(f.kappa) ? ` · λ = D<sub>W</sub>/κ = ${fmtG(f.D / f.kappa)}` : ' · без бар\'єру на межах');
}
function toCustom() {
  if (state.preset !== 'custom') { state.preset = 'custom'; presetDD.setValue('custom'); }
}
let presetDD;
function applyPreset(v) {
  const p = PRESETS.find(q => q.value === v);
  state.preset = v;
  if (presetDD) presetDD.setValue(v);
  if (p.phases) {
    state.nph = p.nph; state.hA = p.hA; state.tEnd = p.tEnd;
    state.phases = p.phases.map(f => ({ ...f }));
    state.sel = Math.min(state.sel, state.nph - 1);
  }
  state.playing = false; updateStatusPill();
  syncControls(); compute(false);
}
function download(href, name) { const a = document.createElement('a'); a.download = name; a.href = href; a.click(); }
function exportCSV() {
  const run = state.run; if (!run) return;
  const n = run.phases.length;
  const head = [`# Реакційна дифузія: сценарій ${state.preset}, h_A=${Number.isFinite(state.hA) ? state.hA : 'inf'}`,
    '# ' + run.phases.map((f, i) => `${PH_NAME[i]}: c=${f.c}, D_W=${f.D}, kappa=${Number.isFinite(f.kappa) ? f.kappa : 'inf'}`).join('; '),
    '# L=0 означає, що фази в цей момент немає; X0 — межа A|перший шар (або вільна поверхня)'];
  const cols = ['t', 'X0', ...run.phases.map((f, i) => 'L_' + ['beta', 'gamma', 'delta'][i]), ...run.phases.map((f, i) => 'n_' + ['beta', 'gamma', 'delta'][i])];
  const rows = run.t.map((t, j) => [t, run.X0[j], ...run.L[j], ...run.nexp.map(a => Number.isFinite(a[j]) ? a[j] : '')].join(','));
  const url = URL.createObjectURL(new Blob([head.join('\n') + '\n' + cols.join(',') + '\n' + rows.join('\n')], { type: 'text/csv' }));
  download(url, `reaction_diffusion_${state.preset}.csv`);
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}
function exportMainPNG() {
  window.LAB_EXPORT = true; redraw(); // кадр без службових приміток
  const a = $('profCanvas'), b = $('bandCanvas');
  const cv = document.createElement('canvas'); cv.width = a.width; cv.height = a.height + b.height;
  const ctx = cv.getContext('2d'); ctx.drawImage(a, 0, 0); ctx.drawImage(b, 0, a.height);
  window.LAB_EXPORT = false; redraw();
  download(window.labCropPNG ? labCropPNG(cv) : cv.toDataURL(), 'reaction_diffusion_zone.png');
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
    if (!state.run) return;
    if (state.t >= state.run.tMax - 1e-12) state.t = 0;
    state.playing = true; updateStatusPill();
  });
  $('pauseBtn').addEventListener('click', () => { state.playing = false; updateStatusPill(); });
  $('resetBtn').addEventListener('click', () => { state.playing = false; updateStatusPill(); state.t = 0; $('time_slider').value = 0; redraw(); });
  $('csvBtn').addEventListener('click', exportCSV);
  $('time_slider').addEventListener('input', () => {
    state.playing = false; updateStatusPill();
    state.t = state.run.tMax * (+$('time_slider').value) / 1000; redraw();
  });
  document.querySelectorAll('#viewToggle button').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('#viewToggle button').forEach(x => x.classList.toggle('active', x === b));
    state.view = b.dataset.view; drawProfile();
  }));
  document.querySelectorAll('#phaseTabs button').forEach(b => b.addEventListener('click', () => {
    if (b.disabled) return; state.sel = +b.dataset.ph; syncControls();
  }));
  $('pngMainBtn').addEventListener('click', exportMainPNG);
  const pngs = { pngLBtn: 'lGraph', pngLogBtn: 'logGraph', pngNBtn: 'nGraph' };
  for (const [b, c] of Object.entries(pngs)) $(b).addEventListener('click', () => download(window.labExportShot ? labExportShot($(c), redraw) : $(c).toDataURL(), `reaction_diffusion_${c}.png`));

  // повзунки: 'input' оновлює підпис, 'change' — перераховує
  const live = (id, fn) => { $(id).addEventListener('input', () => { fn(+$(id).value); syncControls(); }); $(id).addEventListener('change', () => { toCustom(); compute(true); }); };
  live('nph_slider', v => { state.nph = v; state.sel = Math.min(state.sel, v - 1); normaliseC(); });
  live('hA_slider', v => { state.hA = v >= 1.75 - 1e-9 ? INF : +Math.pow(10, v).toPrecision(3); });
  $('tEnd_slider').addEventListener('input', () => { state.tEnd = +Math.pow(10, +$('tEnd_slider').value).toPrecision(3); syncControls(); });
  $('tEnd_slider').addEventListener('change', () => compute(true));
  live('c_slider', v => { setC(state.sel, v); });
  live('D_slider', v => { state.phases[state.sel].D = +Math.pow(10, v).toPrecision(3); });
  live('k_slider', v => { state.phases[state.sel].kappa = v >= 2.5 - 1e-9 ? INF : +Math.pow(10, v).toPrecision(3); });
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×'; });
  attachInfoTooltips();
  window.addEventListener('resize', () => redraw());
}
/* склади мають іти за зростанням із зазором ≥ 0.02 */
function setC(i, v) {
  const lo = i > 0 ? state.phases[i - 1].c + 0.02 : 0.05;
  const hi = i < state.nph - 1 ? state.phases[i + 1].c - 0.02 : 0.95;
  state.phases[i].c = Math.min(Math.max(v, lo), hi);
}
function normaliseC() {
  for (let i = 1; i < state.nph; i++) if (state.phases[i].c < state.phases[i - 1].c + 0.02) state.phases[i].c = Math.min(0.95, state.phases[i - 1].c + 0.05);
  for (let i = state.nph - 2; i >= 0; i--) if (state.phases[i].c > state.phases[i + 1].c - 0.02) state.phases[i].c = Math.max(0.05, state.phases[i + 1].c - 0.05);
}
function mountDropdowns() {
  presetDD = buildCustomDropdown({ options: PRESETS, value: state.preset, onChange: v => { if (v !== 'custom') applyPreset(v); else { state.preset = 'custom'; updateNotes(); } } });
  $('presetMount').appendChild(presetDD.element);
}

bindUI(); mountDropdowns(); applyPreset('gt2'); setupDocsToc(); requestAnimationFrame(loop);
