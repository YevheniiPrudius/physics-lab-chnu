'use strict';

/* ============================================================
   КАСТОМНІ DROPDOWN — дані
   ============================================================ */
const MODE_OPTIONS = [
  {
    value: 'hold',
    label: 'Сталі T і h',
    description: 'Температура й поле фіксовані, їх можна змінювати повзунками під час прогону. Показує релаксацію до найближчого мінімуму f(m), метастабільні стани і флуктуації. Лише в цьому режимі накопичується оцінка сприйнятливості з флуктуацій χ_fl.'
  },
  {
    value: 'ramp',
    label: 'Рампа температури',
    description: 'Температура лінійно змінюється від T_поч до T_кін за τ MCS, далі лишається сталою. Охолодження через T_c при h = 0 демонструє спонтанне порушення симетрії: знак намагніченості обирають випадкові флуктуації. Нагрівання показує розмагнічування.'
  },
  {
    value: 'loop',
    label: 'Петля гістерезису',
    description: 'При сталій T поле змінюється трикутно: +h₀ → −h₀ → +h₀ з періодом P. Нижче T_c система затримується в метастабільному мінімумі, і m(h) описує петлю. Для N → ∞ напівширина квазістатичної петлі дорівнює коерцитивному полю h_c(T).'
  }
];

const INIT_OPTIONS = [
  {
    value: 'random',
    label: 'Хаотичний (m ≈ 0)',
    description: 'Кожен спін незалежно отримує ±1 з імовірністю ½. Намагніченість m ≈ 0 з розкидом порядку 1/√N. Відповідає зразку, щойно загартованому з дуже високої температури.'
  },
  {
    value: 'up',
    label: 'Усі вгору (m = +1)',
    description: 'Усі спіни +1. Повністю намагнічений зразок: зручно для петлі гістерезису та для перевірки, як довго живе метастабільний стан у протилежному полі.'
  },
  {
    value: 'down',
    label: 'Усі вниз (m = −1)',
    description: 'Усі спіни −1. Дзеркальний до попереднього старт.'
  }
];

const MODE_NOTES = {
  hold: 'Активні: T/T<sub>c</sub> і h. Їх можна змінювати під час прогону.',
  ramp: 'Активні: T<sub>поч</sub>, T<sub>кін</sub>, τ і стале поле h. Після t = τ температура дорівнює T<sub>кін</sub>.',
  loop: 'Активні: T/T<sub>c</sub>, h₀ і P. Поле змінюється трикутно, починаючи з +h₀.'
};

const PARAM_INFO = {
  L: {
    title: 'L · кількість спінів',
    desc: 'Скінченна модель Кюрі–Вейса містить N = L² спінів, кожен з яких взаємодіє з усіма іншими. Квадратна картинка лише зручний спосіб показати N спінів — геометрії в моделі немає. Малі N дають сильні флуктуації і рідкісні перескоки між ±m₀, великі N наближають поведінку до кривої m∞.',
    formula: 'N = L^2,\\qquad \\sigma_m \\sim 1/\\sqrt{N}',
    notes: ['Зміна L перезапускає розрахунок', 'L = 8–12: видно перескоки між ±m₀', 'L ≥ 64: майже детермінована поведінка']
  },
  t: {
    title: 'T/T_c · зведена температура',
    desc: 'Температура в одиницях критичної: T* = k_BT/J. При T* > 1 єдиний мінімум f(m) у нулі (парамагнетик), при T* < 1 два мінімуми ±m₀ (феромагнетик).',
    formula: 'T^{*} = \\frac{k_B T}{J} = \\frac{T}{T_c}',
    notes: ['Використовується в режимах «Сталі T і h» та «Петля»', 'T* = 1 — точка переходу']
  },
  h: {
    title: 'h · зовнішнє поле',
    desc: 'Зведене поле H/J. Порушує симетрію m → −m: один мінімум f стає глибшим. Навіть мале h визначає знак намагніченості при охолодженні і розмиває перехід.',
    formula: 'h = \\frac{H}{J}',
    notes: ['Використовується в режимах «Сталі T і h» та «Рампа»', 'При T* < 1 і |h| < h_c існує метастабільний мінімум']
  },
  tStart: {
    title: 'T_поч · початок рампи',
    desc: 'Температура на початку рампи (t = 0). Для охолодження через перехід оберіть T_поч > 1.',
    formula: 'T^{*}(0) = T_{\\text{поч}}',
    notes: ['Лише режим «Рампа температури»']
  },
  tEnd: {
    title: 'T_кін · кінець рампи',
    desc: 'Температура, якої досягає рампа при t = τ і на якій потім залишається.',
    formula: 'T^{*}(t\\ge\\tau) = T_{\\text{кін}}',
    notes: ['T_кін < T_поч — охолодження', 'T_кін > T_поч — нагрівання']
  },
  tau: {
    title: 'τ · тривалість рампи',
    desc: 'За τ MCS температура лінійно змінюється від T_поч до T_кін. Порівнюйте τ з часом релаксації, який розбігається біля T_c: мале τ — загартування (m∞ відстає від m_eq), велике — квазірівноважне охолодження.',
    formula: 'T^{*}(t) = T_{\\text{поч}} + (T_{\\text{кін}}-T_{\\text{поч}})\\,\\frac{t}{\\tau}',
    notes: ['Лише режим «Рампа температури»']
  },
  h0: {
    title: 'h₀ · амплітуда поля',
    desc: 'Найбільше за модулем поле в режимі гістерезису. Щоб петля замкнулася для N → ∞, потрібно h₀ > h_c(T).',
    formula: 'h_c = \\sqrt{1-T^{*}} - T^{*}\\operatorname{artanh}\\sqrt{1-T^{*}}',
    notes: ['h_c(0.7) ≈ 0.117, h_c(0.5) ≈ 0.266']
  },
  period: {
    title: 'P · період поля',
    desc: 'Тривалість повного циклу +h₀ → −h₀ → +h₀. Великий P — квазістатична петля, малий P — динамічний гістерезис, коли намагніченість не встигає за полем.',
    formula: 'h(t) = h_0\\,\\mathrm{tri}(t/P)',
    notes: ['Лише режим «Петля гістерезису»']
  },
  mcs: {
    title: 'Швидкість часу',
    desc: 'Темп показу: у скільки разів швидше за 1 MCS на кадр рахується модель. 1 MCS = N спроб перевороту, тобто в середньому одна спроба на кожен спін. На фізику не впливає — міняється лише те, як швидко модельний час біжить на екрані.',
    formula: '1\\ \\text{MCS} = N\\ \\text{спроб}',
    notes: ['0.15×–0.6× — роздивитися окремі перевороти', '1× — звичайний темп', '8×–32× — довгі протоколи й накопичення статистики']
  },
  obs_fMF: {
    title: 'f(m) · точна вільна енергія',
    desc: 'Вільна енергія Брегга–Вільямса на спін, зсунута на f(0). Мінімуми — стійкі й метастабільні стани, максимум — нестійкий. Синя точка — поточне m скінченної системи, кільце — m∞.',
    formula: 'f(m) = -\\tfrac12 m^2 - h m - T^{*}s^{*}(m)',
    notes: ['Енергія в одиницях k_BT_c', 'Бар\'єр для скінченного N дорівнює N·Δf']
  },
  obs_fL: {
    title: 'f_L(m) · розклад Ландау',
    desc: 'Розклад точної f(m) до m⁴. Добре працює поблизу T_c і при малих |m|; далеко від переходу відхиляється від точної кривої.',
    formula: 'f_L = \\tfrac12 (T^{*}-1)\\,m^2 + \\tfrac{T^{*}}{12}\\,m^4 - h m',
    notes: ['Коефіцієнт при m² змінює знак у T_c']
  },
  obs_sc: {
    title: 'Графічний розв\'язок',
    desc: 'Перетини прямої y = m з кривою y = tanh((m + h)/T*) — розв\'язки рівняння самоузгодження. Заповнені кружки — стійкі (мінімуми f), порожні — нестійкі.',
    formula: 'm = \\tanh\\!\\left(\\frac{m+h}{T^{*}}\\right)',
    notes: ['Нахил tanh у нулі при h = 0 дорівнює 1/T*', 'Три перетини ⇔ T* < 1 і |h| < h_c']
  },
  obs_m: {
    title: 'm · скінченна система',
    desc: 'Намагніченість M/N моделі Кюрі–Вейса з N спінів під динамікою Глаубера. Флуктуює навколо m∞ з амплітудою порядку 1/√N.',
    formula: 'm = \\frac{1}{N}\\sum_i s_i',
    notes: ['Для малих N можливі перескоки між ±m₀']
  },
  obs_mInf: {
    title: 'm∞ · граничне N → ∞',
    desc: 'Розв\'язок рівняння Судзукі–Кубо з того самого початкового m і з тим самим протоколом T(t), h(t). Детермінований, флуктуацій немає.',
    formula: '\\frac{dm}{dt} = -m + \\tanh\\!\\left(\\frac{m+h}{T^{*}}\\right)',
    notes: ['Показано чорним пунктиром на панелях vi і viii',
            'При h = 0 нижче T_c знак довільний — читайте модуль',
            'При h = 0 і m = 0 точно залишається в нестійкому нулі']
  },
  obs_mEq: {
    title: 'm_eq · рівноважне значення',
    desc: 'Глобальний мінімум f(m) при миттєвих T і h. Різниця між m∞ і m_eq показує, наскільки система відстає від рівноваги (запізнення, метастабільність).',
    formula: 'm_{\\text{eq}} = \\arg\\min_m f(m)',
    notes: ['При h = 0 і T < T_c показано мінімум зі знаком m∞']
  },
  obs_T: {
    title: 'T(t) · протокол температури',
    desc: 'Миттєва зведена температура. Пунктир — T = T_c.',
    notes: ['Ліва вісь']
  },
  obs_h: {
    title: 'h(t) · протокол поля',
    desc: 'Миттєве зведене поле. Права вісь.',
    notes: ['У режимі петлі — трикутний сигнал']
  }
};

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
   СТАН
   ============================================================ */
const MCS_STEPS = [0.15, 0.3, 0.6, 1, 2, 4, 8, 16, 32];   // множник темпу показу; 1× = 1 MCS на кадр при 30 кадр/с
const CHI_WIN = 2000;       // вимірювань у вікні; при CHI_DT = 1 це 2000 MCS
const CHI_DT = 1;          // інтервал між вимірюваннями, MCS — не залежить від швидкості показу
const CHI_MIN = 200;       // мінімум вимірювань, щоб показати χ_fl
const CHI_BLOCKS = 10;     // блоків для оцінки статистичної похибки
const HIST_MAX = 12000;
const LN2 = Math.log(2);

const state = {
  L: 48, N: 0,
  t: 0.8, h: 0,
  tStart: 1.5, tEnd: 0.3, tau: 400,
  h0: 0.35, period: 600,
  mode: 'ramp', init: 'random',
  mcsIdx: 3, fps: 30,
  running: false, needsRedraw: true, lastFrameTime: 0,
  spins: null, M: 0, mInf: 0, time: 0, flips: 0,
  T: 1.5, hNow: 0,
  hist: { t:[], m:[], mInf:[], mEq:[], T:[], h:[], f:[], s:[] },
  win: [], winT0: 0, winNext: 0,
  view: 'mT',
  curveCache: { key: null, data: null }
};

const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = { m:'#0066cc', mInf:'#1d1d1f', mEq:'#1d8348', T:'#b7791f', h:'#7c5fb8', grid:'#e8e8ed', mute:'#6e6e73', dim:'#86868b', down:'#d9e1ea' };
// підсвічування слів, що називають криву, її власним кольором із COL
const ck = (txt, col) => `<b style="color:${col};font-weight:500">${txt}</b>`;

/* ============================================================
   ГЕНЕРАТОР ВИПАДКОВИХ ЧИСЕЛ (Mulberry32)
   ============================================================ */
let _seed = (Date.now() ^ (Math.random() * 0x7fffffff)) >>> 0;
function rng() {
  let t = (_seed = (_seed + 0x6D2B79F5) >>> 0);
  t = Math.imul(t ^ (t >>> 15), t | 1);
  t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
  return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
}

/* ============================================================
   ТЕРМОДИНАМІКА СЕРЕДНЬОГО ПОЛЯ (одиниці J = k_B T_c = 1)
   ============================================================ */
// ентропія на спін, s/k_B
function entropy(m) {
  const a = 1 + m, b = 1 - m;
  let s = LN2;
  if (a > 0) s -= 0.5 * a * Math.log(a);
  if (b > 0) s -= 0.5 * b * Math.log(b);
  return s;
}
function fMF(m, T, h)     { return -0.5 * m * m - h * m - T * entropy(m); }
function fLandau(m, T, h) { return -T * LN2 + 0.5 * (T - 1) * m * m + (T / 12) * m * m * m * m - h * m; }

// Усі розв'язки m = tanh((m+h)/T). Шукаємо у змінній x = artanh(m):
//   G(x) = T·x − tanh(x) − h = 0;  стійкий корінь ⇔ G'(x) = T − sech²x ≥ 0.
// Усі розв'язки m = tanh((m+h)/T) у змінній x = artanh m: G(x) = T·x − tanh x − h = 0.
// G'(x) = T − sech²x міняє знак рівно в точках ±x_s, де sech²x_s = T (спінодаль, лише при T < 1).
// Розбиваємо вісь цими точками: на кожному відрізку G монотонна, тож бісекція ловить
// корінь гарантовано — зокрема й пару коренів, що майже злилася біля h = h_c.
function roots(T, h) {
  const X = (1 + Math.abs(h)) / Math.max(T, 1e-3) + 1.5;
  const G = x => T * x - Math.tanh(x) - h;
  const brk = [-X];
  if (T < 1) {
    const xs = Math.acosh(1 / Math.sqrt(T));
    if (xs > 0 && xs < X) brk.push(-xs, xs);
  }
  brk.push(X);

  const xs_found = [];
  const addX = x => {
    for (const v of xs_found) if (Math.abs(v - x) < 1e-9) return;
    xs_found.push(x);
  };
  for (let k = 0; k + 1 < brk.length; k++) {
    let a = brk[k], b = brk[k + 1];
    let ga = G(a), gb = G(b);
    if (ga === 0) { addX(a); continue; }
    if (gb === 0) { addX(b); continue; }
    if (ga * gb > 0) continue;
    for (let i = 0; i < 80; i++) {
      const mid = 0.5 * (a + b), gm = G(mid);
      if (gm === 0) { a = b = mid; break; }
      if (ga * gm < 0) { b = mid; gb = gm; } else { a = mid; ga = gm; }
    }
    addX(0.5 * (a + b));
  }
  xs_found.sort((p, q) => p - q);
  return xs_found.map(x => {
    const m = Math.tanh(x), c = 1 / Math.cosh(x);
    return { m, stable: (T - c * c) >= -1e-12, f: fMF(m, T, h) };
  });
}

function equilibrium(T, h, prefSign = 1) {
  const st = roots(T, h).filter(r => r.stable);
  if (!st.length) return 0;
  let best = st[0];
  for (const r of st) {
    if (r.f < best.f - 1e-12) best = r;
    else if (Math.abs(r.f - best.f) <= 1e-12 && Math.sign(r.m) === prefSign) best = r;
  }
  return best.m;
}

function chiEq(m, T) {
  const q = 1 - m * m, d = T - q;
  return d > 1e-9 ? q / d : Infinity;
}

function coercive(T) {
  if (T >= 1) return 0;
  const r = Math.sqrt(1 - T);
  return r - T * Math.atanh(r);
}

/* ============================================================
   ПРОТОКОЛ T(t), h(t)
   ============================================================ */
function protocol(tau) {
  let T = state.t, h = state.h;
  if (state.mode === 'ramp') {
    const a = Math.min(1, Math.max(0, tau / state.tau));
    T = state.tStart + (state.tEnd - state.tStart) * a;
  } else if (state.mode === 'loop') {
    const ph = ((tau / state.period) % 1 + 1) % 1;
    h = ph < 0.5 ? state.h0 * (1 - 4 * ph) : state.h0 * (-3 + 4 * ph);
  }
  return { T, h };
}

/* ============================================================
   ДИНАМІКА
   ============================================================ */
// N → ∞: рівняння Судзукі–Кубо, RK4
function mfRate(tt, m) {
  const p = protocol(tt);
  return -m + Math.tanh((m + p.h) / p.T);
}
function integrateMF(t0, dt) {
  const steps = Math.max(1, Math.ceil(dt / 0.05));
  const hh = dt / steps;
  let m = state.mInf, t = t0;
  for (let k = 0; k < steps; k++) {
    const k1 = mfRate(t, m);
    const k2 = mfRate(t + hh / 2, m + hh / 2 * k1);
    const k3 = mfRate(t + hh / 2, m + hh / 2 * k2);
    const k4 = mfRate(t + hh, m + hh * k3);
    m += hh / 6 * (k1 + 2 * k2 + 2 * k3 + k4);
    t += hh;
  }
  state.mInf = Math.max(-1, Math.min(1, m));
}

// Скінченна модель Кюрі–Вейса, динаміка Глаубера (heat bath)
function advance(mcs) {
  const N = state.N, sp = state.spins;
  const total = Math.max(1, Math.round(mcs * N));
  const chunk = Math.max(1, Math.floor(N / 20));  // протокол оновлюється кожні 0.05 MCS
  let done = 0, M = state.M, flips = 0;
  while (done < total) {
    const n = Math.min(chunk, total - done);
    const p = protocol(state.time + 0.5 * n / N);
    const T = p.T, h = p.h;
    for (let k = 0; k < n; k++) {
      const i = (rng() * N) | 0;
      const s = sp[i];
      const b = (M - s) / N + h;                    // поле від усіх інших спінів + зовнішнє
      const w = 1 / (1 + Math.exp(2 * s * b / T));  // імовірність Глаубера
      if (rng() < w) { sp[i] = -s; M -= 2 * s; flips++; }
    }
    state.M = M;
    integrateMF(state.time, n / N);
    state.time += n / N;
    sampleChi();          // крок вибірки заданий у MCS, а не в кадрах
    done += n;
  }
  state.flips += flips;
}

/* ============================================================
   ВИМІРЮВАННЯ
   ============================================================ */
function measure() {
  const m = state.M / state.N;
  const p = protocol(state.time);
  state.T = p.T; state.hNow = p.h;
  const pref = Math.sign(state.mInf) || Math.sign(m) || 1;
  const mEq = equilibrium(p.T, p.h, pref);
  const H = state.hist;
  H.t.push(state.time); H.m.push(m); H.mInf.push(state.mInf); H.mEq.push(mEq);
  H.T.push(p.T); H.h.push(p.h); H.f.push(fMF(m, p.T, p.h)); H.s.push(entropy(m) / LN2);
  if (H.t.length > HIST_MAX) {
    for (const k of Object.keys(H)) H[k] = H[k].filter((_, i) => i % 2 === 0);
  }
  if (state.mode !== 'hold' && state.win.length) resetChiWindow();
  updateStats(m, mEq);
}

// Перехідний режим, який треба відкинути: кілька часів релаксації.
// 1/τ = 1 − (1 − m²)/T; біля T_c τ розбігається, тому згори обмежуємо.
function chiBurn() {
  const m = state.mInf;
  const rate = Math.abs(1 - (1 - m * m) / state.T);
  const tau = rate > 1e-3 ? 1 / rate : 1e3;
  return Math.min(400, Math.max(20, 5 * tau));
}

// Вибірка для chi_fl. Викликається з advance() кожні ~0.05 MCS, тому крок
// дискретизації CHI_DT витримується незалежно від MCS/кадр і FPS.
function sampleChi() {
  if (state.mode !== 'hold') return;
  if (state.time < state.winT0 + chiBurn()) return;
  while (state.time >= state.winNext) {
    state.win.push(state.M / state.N);
    if (state.win.length > CHI_WIN) state.win.shift();
    state.winNext += CHI_DT;
  }
}

function resetChiWindow() {
  state.win = [];
  state.winT0 = state.time;
  state.winNext = state.time;
}

// χ з флуктуацій плюс статистична похибка методом блоків.
// Сусідні вимірювання корельовані (біля T_c особливо), тому похибку рахуємо
// не за окремими відліками, а за χ, обчисленими в незалежних блоках.
function chiOf(arr) {
  let s = 0, s2 = 0;
  for (const v of arr) { s += v; s2 += v * v; }
  const mean = s / arr.length;
  return state.N * Math.max(0, s2 / arr.length - mean * mean) / state.T;
}

function chiFluct() {
  const w = state.win;
  if (state.mode !== 'hold' || w.length < CHI_MIN) return null;
  const chi = chiOf(w);
  const len = Math.floor(w.length / CHI_BLOCKS);
  if (len < 20) return { chi, err: null, blocks: 0 };
  const b = [];
  for (let i = 0; i < CHI_BLOCKS; i++) b.push(chiOf(w.slice(i * len, (i + 1) * len)));
  const m = b.reduce((a, v) => a + v, 0) / b.length;
  const v = b.reduce((a, x) => a + (x - m) * (x - m), 0) / (b.length - 1);
  return { chi, err: Math.sqrt(v / b.length), blocks: b.length };
}

function fx(x, d = 4) {
  const v = Math.abs(x) < 0.5 * Math.pow(10, -d) ? 0 : x;
  return v.toFixed(d);
}

function fmtChi(x) {
  if (x === null || x === undefined) return '—';
  if (!Number.isFinite(x)) return '∞';
  return x >= 100 ? x.toFixed(0) : x >= 10 ? x.toFixed(1) : x.toFixed(3);
}

function updateStats(m, mEq) {
  const T = state.T, h = state.hNow;
  $('stat_time').textContent = state.time.toFixed(1);
  $('stat_T').textContent = T.toFixed(3);
  $('stat_h').textContent = (h >= 0 ? '+' : '−') + Math.abs(h).toFixed(3);
  $('stat_m').textContent = fx(m);
  $('stat_mInf').textContent = fx(state.mInf);
  const sym = (Math.abs(h) < 1e-12 && T < 1) ? '±' : '';
  $('stat_mEq').textContent = sym ? '±' + Math.abs(mEq).toFixed(4) : fx(mEq);
  $('stat_f').textContent = fx(fMF(m, T, h));
  $('stat_s').textContent = (entropy(m) / LN2).toFixed(4);
  $('stat_chi').textContent = fmtChi(chiEq(mEq, T));
  const cf = chiFluct();
  $('stat_chiFl').textContent = cf === null ? '—'
    : fmtChi(cf.chi) + (cf.err !== null ? ' ± ' + fmtChi(cf.err) : '');
  $('stat_chiFl_hint').textContent = state.mode !== 'hold'
    ? 'лише в режимі «Сталі T і h»'
    : (state.time < state.winT0 + chiBurn()
        ? `термалізація ${Math.max(0, state.winT0 + chiBurn() - state.time).toFixed(0)} MCS`
        : cf === null ? `накопичення ${state.win.length}/${CHI_MIN}`
                      : `вікно ${state.win.length} MCS` + (cf.blocks ? `, похибка по ${cf.blocks} блоках` : ''));
  $('stat_phase').textContent = T > 1 ? 'парамагнітна (T > T_c)' : (T < 1 ? 'феромагнітна (T < T_c)' : 'критична точка');
  $('stat_N').textContent = state.N;
  $('stat_flips').textContent = state.flips;
  $('gaugeVal').textContent = (m >= 0 ? '+' : '−') + Math.abs(m).toFixed(3);
}

/* ============================================================
   СКИДАННЯ
   ============================================================ */
function doReset() {
  state.N = state.L * state.L;
  const N = state.N;
  state.spins = new Int8Array(N);
  let M = 0;
  for (let i = 0; i < N; i++) {
    let s;
    if (state.init === 'up') s = 1;
    else if (state.init === 'down') s = -1;
    else s = rng() < 0.5 ? 1 : -1;
    state.spins[i] = s; M += s;
  }
  state.M = M;
  state.mInf = M / N;
  state.time = 0; state.flips = 0;
  for (const k of Object.keys(state.hist)) state.hist[k] = [];
  resetChiWindow();
  measure();
  redrawAll();
}

/* ============================================================
   МАЛЮВАННЯ — утиліти
   ============================================================ */
function resizeCanvas(canvas) {
  const dpr = window.devicePixelRatio || 1;
  const w = Math.round((canvas.offsetWidth  || 500) * dpr);
  const h = Math.round((canvas.offsetHeight || 280) * dpr);
  if (canvas.width !== w || canvas.height !== h) { canvas.width = w; canvas.height = h; }
}

function beginPlot(canvas) {
  resizeCanvas(canvas);
  const ctx = canvas.getContext('2d');
  const W = canvas.width, H = canvas.height, dpr = window.devicePixelRatio || 1;
  ctx.setLineDash([]); ctx.globalAlpha = 1;
  ctx.fillStyle = cssv('--surface') || '#f5f5f7';
  ctx.fillRect(0, 0, W, H);
  return { ctx, W, H, dpr };
}

function niceTicks(lo, hi, count = 5) {
  const span = hi - lo;
  if (span <= 0) return [lo];
  const raw = span / count, mag = Math.pow(10, Math.floor(Math.log10(raw)));
  const step = [1, 2, 2.5, 5, 10].map(v => v * mag).find(v => v >= raw) || raw;
  const out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9 * step; v += step) out.push(Math.abs(v) < 1e-12 ? 0 : v);
  return out;
}

function fmtTick(v) {
  const a = Math.abs(v);
  if (a >= 1000) return v.toFixed(0);
  if (a >= 10) return v.toFixed(0);
  if (a === 0) return '0';
  return (a < 0.1 ? v.toFixed(3) : v.toFixed(2)).replace(/0+$/, '').replace(/\.$/, '');
}

// Осі + сітка. Повертає функції перетворення координат.
function axes(P, o) {
  const { ctx, W, H, dpr } = P;
  const pL = (o.pL ?? 52) * dpr, pR = (o.pR ?? 18) * dpr, pT = 14 * dpr, pB = 32 * dpr;
  const iW = W - pL - pR, iH = H - pT - pB;
  const X = x => pL + iW * (x - o.xMin) / (o.xMax - o.xMin);
  const Y = y => H - pB - iH * (y - o.yMin) / (o.yMax - o.yMin);
  ctx.font = `${10 * dpr}px Inter,sans-serif`;
  ctx.lineWidth = 0.5 * dpr;
  // горизонтальна сітка
  ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
  for (const v of (o.yTicks || niceTicks(o.yMin, o.yMax))) {
    const y = Y(v);
    ctx.strokeStyle = cssv('--line'); ctx.beginPath(); ctx.moveTo(pL, y); ctx.lineTo(W - pR, y); ctx.stroke();
    ctx.fillStyle = cssv('--text-mute'); ctx.fillText(fmtTick(v), pL - 5 * dpr, y);
  }
  // вертикальні мітки
  ctx.textAlign = 'center'; ctx.textBaseline = 'top';
  for (const v of (o.xTicks || niceTicks(o.xMin, o.xMax, 6))) {
    const x = X(v);
    ctx.strokeStyle = cssv('--line'); ctx.beginPath(); ctx.moveTo(x, pT); ctx.lineTo(x, H - pB); ctx.stroke();
    ctx.fillStyle = cssv('--text-mute'); ctx.fillText(fmtTick(v), x, H - pB + 5 * dpr);
  }
  // рамка осей
  ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 1 * dpr;
  ctx.beginPath(); ctx.moveTo(pL, pT); ctx.lineTo(pL, H - pB); ctx.lineTo(W - pR, H - pB); ctx.stroke();
  // підписи
  ctx.fillStyle = cssv('--text-dim'); ctx.font = `italic ${11 * dpr}px Newsreader,Georgia,serif`;
  ctx.textAlign = 'right'; ctx.textBaseline = 'bottom';
  if (o.xLabel) ctx.fillText(o.xLabel, W - pR, H - 2 * dpr);
  if (o.yLabel) {
    ctx.save(); ctx.translate(12 * dpr, (H - pB + pT) / 2); ctx.rotate(-Math.PI / 2);
    ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillText(o.yLabel, 0, 0); ctx.restore();
  }
  return { X, Y, pL, pR, pT, pB, iW, iH, W, H, dpr };
}

function clipTo(P, A) {
  P.ctx.save();
  P.ctx.beginPath();
  P.ctx.rect(A.pL, A.pT, A.iW, A.iH);
  P.ctx.clip();
}

function polyline(ctx, xs, ys, X, Y, color, width, dash) {
  if (xs.length < 2) return;
  ctx.strokeStyle = color; ctx.lineWidth = width;
  ctx.setLineDash(dash || []);
  ctx.beginPath();
  let started = false;
  for (let i = 0; i < xs.length; i++) {
    const y = ys[i];
    if (!Number.isFinite(y)) { started = false; continue; }
    const px = X(xs[i]), py = Y(y);
    if (!started) { ctx.moveTo(px, py); started = true; } else ctx.lineTo(px, py);
  }
  ctx.stroke();
  ctx.setLineDash([]);
}

function dot(ctx, x, y, r, fill, stroke, lw) {
  ctx.beginPath(); ctx.arc(x, y, r, 0, Math.PI * 2);
  if (fill) { ctx.fillStyle = fill; ctx.fill(); }
  if (stroke) { ctx.strokeStyle = stroke; ctx.lineWidth = lw || 1.5; ctx.stroke(); }
}

/* ============================================================
   i. СПІНИ + ШКАЛА m
   ============================================================ */
const spinCanvas = $('spinCanvas');
const offCanvas = document.createElement('canvas');
function drawSpins() {
  const P = beginPlot(spinCanvas);
  const { ctx, W, H, dpr } = P;
  const L = state.L;
  if (offCanvas.width !== L) { offCanvas.width = L; offCanvas.height = L; }
  const octx = offCanvas.getContext('2d');
  const img = octx.createImageData(L, L);
  const d = img.data, sp = state.spins;
  for (let i = 0; i < L * L; i++) {
    const up = sp[i] > 0, k = 4 * i;
    d[k]   = up ? 0   : 217;
    d[k+1] = up ? 102 : 225;
    d[k+2] = up ? 204 : 234;
    d[k+3] = 255;
  }
  octx.putImageData(img, 0, 0);
  const pad = 18 * dpr;
  const size = Math.min(W, H) - 2 * pad;
  const ox = (W - size) / 2, oy = (H - size) / 2;
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(offCanvas, ox, oy, size, size);
  // тонка сітка між комірками, коли клітинки великі
  const cell = size / L;
  if (cell >= 7 * dpr) {
    ctx.strokeStyle = cssv('--surface'); ctx.lineWidth = Math.max(1, cell * 0.12);
    ctx.beginPath();
    for (let k = 0; k <= L; k++) {
      ctx.moveTo(ox + k * cell, oy); ctx.lineTo(ox + k * cell, oy + size);
      ctx.moveTo(ox, oy + k * cell); ctx.lineTo(ox + size, oy + k * cell);
    }
    ctx.stroke();
  }
  drawGauge();
}

function drawGauge() {
  const c = $('gaugeCanvas');
  resizeCanvas(c);
  const ctx = c.getContext('2d'), W = c.width, H = c.height, dpr = window.devicePixelRatio || 1;
  ctx.clearRect(0, 0, W, H);
  const pad = 10 * dpr, y = H * 0.42;
  const X = v => pad + (W - 2 * pad) * (v + 1) / 2;
  ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 3 * dpr; ctx.lineCap = 'round';
  ctx.beginPath(); ctx.moveTo(X(-1), y); ctx.lineTo(X(1), y); ctx.stroke();
  ctx.lineCap = 'butt';
  ctx.fillStyle = cssv('--text-dim'); ctx.font = `${9 * dpr}px Inter,sans-serif`;
  ctx.textAlign = 'center'; ctx.textBaseline = 'top';
  for (const v of [-1, -0.5, 0, 0.5, 1]) {
    ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 1 * dpr;
    ctx.beginPath(); ctx.moveTo(X(v), y - 5 * dpr); ctx.lineTo(X(v), y + 5 * dpr); ctx.stroke();
    ctx.fillText(v === 0 ? '0' : (v > 0 ? '+' : '−') + Math.abs(v), X(v), y + 7 * dpr);
  }
  if (state.hist.t.length === 0) return;
  // Шкала показує «зараз», тому m_eq рахуємо з поточних T і h, а не беремо
  // останній запис історії: на паузі історія не поповнюється й риска застрягає.
  const mEqNow = equilibrium(state.T, state.hNow, Math.sign(state.mInf) || 1);
  ctx.strokeStyle = COL.mEq; ctx.lineWidth = 2.5 * dpr;
  ctx.beginPath(); ctx.moveTo(X(mEqNow), y - 8 * dpr); ctx.lineTo(X(mEqNow), y + 8 * dpr); ctx.stroke();
  if (Math.abs(state.hNow) < 1e-12 && state.T < 1) {
    ctx.globalAlpha = 0.45;
    ctx.beginPath(); ctx.moveTo(X(-mEqNow), y - 8 * dpr); ctx.lineTo(X(-mEqNow), y + 8 * dpr); ctx.stroke();
    ctx.globalAlpha = 1;
  }
  dot(ctx, X(state.M / state.N), y, 4.5 * dpr, COL.m, '#fff', 1.2 * dpr);
}

/* ============================================================
   iv. ВІЛЬНА ЕНЕРГІЯ
   ============================================================ */
function drawFree() {
  const P = beginPlot($('freeGraph'));
  const T = state.T, h = state.hNow, f0 = fMF(0, T, h);
  const ms = [], fm = [], fl = [];
  for (let i = 0; i <= 400; i++) {
    const m = -1 + 2 * i / 400;
    ms.push(m); fm.push(fMF(m, T, h) - f0); fl.push(fLandau(m, T, h) - f0);
  }
  // діапазон задає точна крива; кривій Ландау дозволено розсунути його
  // не більше ніж на пів-розмаху з кожного боку, щоб вона не стискала головну
  let lo = Math.min(...fm), hi = Math.max(fm[0], fm[fm.length - 1], 0);
  const spanF = Math.max(hi - lo, 0.02);
  lo = Math.max(Math.min(lo, Math.min(...fl)), lo - 0.5 * spanF);
  hi = Math.min(Math.max(hi, Math.max(...fl)), hi + 0.5 * spanF);
  const span = Math.max(hi - lo, 0.02);
  lo -= 0.08 * span; hi += 0.08 * span;
  // поле ширше за дані: крива малюється від −1 до 1, але не впирається в рамку.
  // Підписуємо тільки до ±1 — ±1.2 фізичного змісту не має.
  const A = axes(P, { xMin: -1.2, xMax: 1.2, yMin: lo, yMax: hi, xLabel: 'm',
    yLabel: 'f(m) − f(0),  k_BT_c', pL: 56, xTicks: [-1, -0.5, 0, 0.5, 1] });
  const { ctx, dpr } = P;
  clipTo(P, A);
  polyline(ctx, ms, fl, A.X, A.Y, COL.T, 1.6 * dpr, [5 * dpr, 4 * dpr]);
  polyline(ctx, ms, fm, A.X, A.Y, COL.m, 2 * dpr);
  // екстремуми
  for (const r of roots(T, h)) {
    const x = A.X(r.m), y = A.Y(r.f - f0);
    ctx.strokeStyle = r.stable ? COL.mEq : COL.dim; ctx.lineWidth = 1 * dpr;
    ctx.setLineDash([2 * dpr, 3 * dpr]);
    ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(x, A.H - A.pB); ctx.stroke(); ctx.setLineDash([]);
    if (r.stable) {
      // витягнута риска, як на шкалі m: синя точка системи її не перекриває
      ctx.strokeStyle = COL.mEq; ctx.lineWidth = 2.5 * dpr;
      ctx.beginPath(); ctx.moveTo(x, y - 9 * dpr); ctx.lineTo(x, y + 9 * dpr); ctx.stroke();
    } else {
      dot(ctx, x, y, 3.5 * dpr, '#fff', COL.dim, 1.3 * dpr);
    }
  }
  // m∞ тут не позначаємо: майже завжди воно збігається з зеленою точкою,
  // а в метастабільному стані — з синьою. Порівняння скінченної та нескінченної
  // систем читається на панелі vi (m(t)), де є вісь часу.
  const n = state.hist.t.length - 1;
  if (n >= 0) {
    const m = state.hist.m[n];
    dot(ctx, A.X(m), A.Y(fMF(m, T, h) - f0), 5 * dpr, COL.m, '#fff', 1.5 * dpr);
  }
  ctx.restore();
  // підпис стану
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${10.5 * P.dpr}px Inter,sans-serif`;
  ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText(`T/Tc = ${T.toFixed(3)}   h = ${h.toFixed(3)}`, A.pL + 8 * dpr, A.pT + 6 * dpr);
}

/* ============================================================
   v. САМОУЗГОДЖЕННЯ
   ============================================================ */
function drawSC() {
  const P = beginPlot($('scGraph'));
  const T = state.T, h = state.hNow;
  const A = axes(P, { xMin: -1.05, xMax: 1.05, yMin: -1.1, yMax: 1.1, xLabel: 'm', yLabel: 'y',
    xTicks: [-1, -0.5, 0, 0.5, 1], yTicks: [-1, -0.5, 0, 0.5, 1] });
  const { ctx, dpr } = P;
  clipTo(P, A);
  polyline(ctx, [-1.05, 1.05], [-1.05, 1.05], A.X, A.Y, COL.dim, 1.4 * dpr);
  const xs = [], ys = [];
  for (let i = 0; i <= 300; i++) { const m = -1.05 + 2.1 * i / 300; xs.push(m); ys.push(Math.tanh((m + h) / T)); }
  polyline(ctx, xs, ys, A.X, A.Y, COL.m, 2 * dpr);
  for (const r of roots(T, h)) {
    dot(ctx, A.X(r.m), A.Y(r.m), 4.5 * dpr, r.stable ? COL.mEq : '#fff', r.stable ? '#fff' : COL.dim, 1.5 * dpr);
  }
  ctx.restore();
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${10.5 * dpr}px Inter,sans-serif`;
  ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  const nr = roots(T, h).length;
  // нахил tanh((m+h)/T) у m = 0 дорівнює sech²(h/T)/T; лише при h = 0 це 1/T
  const sech0 = 1 / Math.cosh(h / T);
  const slope0 = sech0 * sech0 / T;
  const slopeTxt = Math.abs(h) < 1e-12
    ? `1/T = ${slope0.toFixed(2)}`
    : `${slope0.toFixed(2)}`;
  ctx.fillText(`нахил у нулі ${slopeTxt}   ·   розв'язків: ${nr}`, A.pL + 8 * dpr, A.pT + 6 * dpr);
}

/* ============================================================
   vi. ЕВОЛЮЦІЯ m(t) і vii. ПРОТОКОЛ
   ============================================================ */
function drawTime() {
  const P = beginPlot($('timeGraph'));
  const H_ = state.hist;
  const xMax = Math.max(state.time, 1);
  const A = axes(P, { xMin: 0, xMax, yMin: -1.05, yMax: 1.05, xLabel: 't, MCS', yLabel: 'm',
    yTicks: [-1, -0.5, 0, 0.5, 1] });
  const { ctx, dpr } = P;
  clipTo(P, A);
  polyline(ctx, H_.t, H_.mEq, A.X, A.Y, COL.mEq, 1.4 * dpr);
  polyline(ctx, H_.t, H_.m, A.X, A.Y, COL.m, 1.6 * dpr);
  polyline(ctx, H_.t, H_.mInf, A.X, A.Y, COL.mInf, 1.6 * dpr, [5 * dpr, 3 * dpr]);
  ctx.restore();
}

function drawProto() {
  const P = beginPlot($('protoGraph'));
  const H_ = state.hist;
  const xMax = Math.max(state.time, 1);
  const hR = hRange();
  const A = axes(P, { xMin: 0, xMax, yMin: 0, yMax: 2.1, xLabel: 't, MCS', yLabel: 'T / Tc', pR: 46 });
  const { ctx, dpr } = P;
  // права вісь для h
  ctx.fillStyle = COL.h; ctx.font = `${10 * dpr}px Inter,sans-serif`;
  ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
  const Yh = v => A.Y((v + hR) / (2 * hR) * 2.1);
  for (const v of [-hR, -hR / 2, 0, hR / 2, hR]) ctx.fillText(fmtTick(v), A.W - A.pR + 6 * dpr, Yh(v));
  clipTo(P, A);
  ctx.strokeStyle = COL.T; ctx.globalAlpha = 0.6; ctx.lineWidth = 1 * dpr; ctx.setLineDash([4 * dpr, 4 * dpr]);
  ctx.beginPath(); ctx.moveTo(A.pL, A.Y(1)); ctx.lineTo(A.W - A.pR, A.Y(1)); ctx.stroke();
  ctx.setLineDash([]); ctx.globalAlpha = 1;
  polyline(ctx, H_.t, H_.h.map(v => (v + hR) / (2 * hR) * 2.1), A.X, A.Y, COL.h, 1.6 * dpr);
  polyline(ctx, H_.t, H_.T, A.X, A.Y, COL.T, 2 * dpr);
  ctx.restore();
  ctx.fillStyle = COL.T; ctx.font = `italic ${10.5 * dpr}px Newsreader,Georgia,serif`;
  ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
  ctx.fillText('Tc', A.pL + 6 * dpr, A.Y(1) - 2 * dpr);
}

function hRange() {
  return Math.max(0.6, state.h0 * 1.1, Math.abs(state.h) * 1.1);
}

/* ============================================================
   viii. РІВНОВАЖНІ КРИВІ
   ============================================================ */
// Кеш: корені для сітки температур при заданому h
function curvesForH(h) {
  const key = h.toFixed(4);
  if (state.curveCache.key === key) return state.curveCache.data;
  const Ts = [], branches = [];
  for (let i = 0; i <= 300; i++) {
    const T = 0.02 + (2.1 - 0.02) * i / 300;
    Ts.push(T);
    branches.push(roots(T, h));
  }
  const data = { Ts, branches };
  state.curveCache = { key, data };
  return data;
}

function drawEq() {
  const view = state.view;
  const P = beginPlot($('eqGraph'));
  const { ctx, dpr } = P;
  const H_ = state.hist, n = H_.t.length - 1;
  const cap = $('eqCaption');

  if (view === 'mT') {
    const h = state.mode === 'loop' ? state.hNow : state.h;
    const A = axes(P, { xMin: 0, xMax: 2.1, yMin: -1.05, yMax: 1.05, xLabel: 'T / Tc', yLabel: 'm',
      yTicks: [-1, -0.5, 0, 0.5, 1] });
    clipTo(P, A);
    ctx.strokeStyle = COL.T; ctx.globalAlpha = 0.5; ctx.lineWidth = 1 * dpr; ctx.setLineDash([4 * dpr, 4 * dpr]);
    ctx.beginPath(); ctx.moveTo(A.X(1), A.pT); ctx.lineTo(A.X(1), A.H - A.pB); ctx.stroke();
    ctx.setLineDash([]); ctx.globalAlpha = 1;
    const { Ts, branches } = curvesForH(h);
    for (let i = 0; i < Ts.length; i++) {
      for (const r of branches[i]) {
        ctx.fillStyle = r.stable ? COL.mEq : COL.dim;
        ctx.globalAlpha = r.stable ? 0.9 : 0.45;
        ctx.beginPath(); ctx.arc(A.X(Ts[i]), A.Y(r.m), (r.stable ? 1.5 : 1) * dpr, 0, Math.PI * 2); ctx.fill();
      }
    }
    ctx.globalAlpha = 1;
    polyline(ctx, H_.T, H_.m, A.X, A.Y, 'rgba(0,102,204,0.55)', 1.2 * dpr);
    polyline(ctx, H_.T, H_.mInf, A.X, A.Y, COL.mInf, 1.4 * dpr, [5 * dpr, 3 * dpr]);
    if (n >= 0) {
      dot(ctx, A.X(H_.T[n]), A.Y(state.mInf), 6 * dpr, null, COL.mInf, 1.6 * dpr);
      dot(ctx, A.X(H_.T[n]), A.Y(H_.m[n]), 4.5 * dpr, COL.m, '#fff', 1.4 * dpr);
    }
    ctx.restore();
    cap.innerHTML = `${ck('Зелені точки', COL.mEq)} — стійкі розв'язки m(T) при h = ${h.toFixed(3)}, ${ck('сірі', COL.dim)} — нестійкі. ${ck('Синя лінія', COL.m)} — траєкторія скінченної системи (T(t), m(t)), ${ck('чорний пунктир', COL.mInf)} — m<sub>∞</sub>. При h = 0 гілки ±m₀ відгалужуються від нуля в T<sub>c</sub> як √(1 − T/T<sub>c</sub>).`;
  }

  else if (view === 'mh') {
    const T = state.T, hR = hRange();
    const A = axes(P, { xMin: -hR, xMax: hR, yMin: -1.05, yMax: 1.05, xLabel: 'h', yLabel: 'm',
      yTicks: [-1, -0.5, 0, 0.5, 1] });
    clipTo(P, A);
    ctx.strokeStyle = COL.grid; ctx.lineWidth = 1 * dpr;
    ctx.beginPath(); ctx.moveTo(A.X(0), A.pT); ctx.lineTo(A.X(0), A.H - A.pB); ctx.stroke();
    // S-крива h(m) = T·artanh m − m
    const ms = [], hs = [], stab = [];
    for (let i = 0; i <= 800; i++) {
      const m = -0.99999 + 1.99998 * i / 800;
      ms.push(m); hs.push(T * Math.atanh(m) - m); stab.push(T / (1 - m * m) - 1 >= 0);
    }
    for (let i = 1; i < ms.length; i++) {
      ctx.strokeStyle = stab[i] ? COL.mEq : COL.dim;
      ctx.lineWidth = (stab[i] ? 2 : 1.2) * dpr;
      ctx.setLineDash(stab[i] ? [] : [3 * dpr, 3 * dpr]);
      ctx.beginPath(); ctx.moveTo(A.X(hs[i - 1]), A.Y(ms[i - 1])); ctx.lineTo(A.X(hs[i]), A.Y(ms[i])); ctx.stroke();
    }
    ctx.setLineDash([]);
    const hc = coercive(T);
    if (hc > 0) {
      ctx.strokeStyle = COL.h; ctx.globalAlpha = 0.55; ctx.lineWidth = 1 * dpr; ctx.setLineDash([4 * dpr, 4 * dpr]);
      for (const s of [-1, 1]) { ctx.beginPath(); ctx.moveTo(A.X(s * hc), A.pT); ctx.lineTo(A.X(s * hc), A.H - A.pB); ctx.stroke(); }
      ctx.setLineDash([]); ctx.globalAlpha = 1;
    }
    polyline(ctx, H_.h, H_.m, A.X, A.Y, 'rgba(0,102,204,0.6)', 1.2 * dpr);
    polyline(ctx, H_.h, H_.mInf, A.X, A.Y, COL.mInf, 1.5 * dpr, [5 * dpr, 3 * dpr]);
    if (n >= 0) {
      dot(ctx, A.X(H_.h[n]), A.Y(state.mInf), 6 * dpr, null, COL.mInf, 1.6 * dpr);
      dot(ctx, A.X(H_.h[n]), A.Y(H_.m[n]), 4.5 * dpr, COL.m, '#fff', 1.4 * dpr);
    }
    ctx.restore();
    cap.innerHTML = `Рівноважна крива m(h) при T/T<sub>c</sub> = ${T.toFixed(3)}: ${ck('суцільна', COL.mEq)} — стійкі та метастабільні стани, ${ck('пунктир', COL.dim)} — нестійка гілка. ` +
      (hc > 0 ? `${ck('Фіолетові лінії', COL.h)} — коерцитивне поле ±h<sub>c</sub> = ±${hc.toFixed(3)}; квазістатична петля ${ck('m<sub>∞</sub>', COL.mInf)} перемикається саме там.` : `При T ≥ T<sub>c</sub> крива однозначна, гістерезису немає.`);
  }

  else {
    const h = state.mode === 'loop' ? 0 : state.h;
    const { Ts, branches } = curvesForH(h);
    const pref = 1;
    const mB = branches.map((br, i) => {
      const st = br.filter(r => r.stable);
      if (!st.length) return 0;
      let b = st[0];
      for (const r of st) if (r.f < b.f - 1e-12 || (Math.abs(r.f - b.f) <= 1e-12 && Math.sign(r.m) === pref)) b = r;
      return b.m;
    });
    const chi = mB.map((m, i) => chiEq(m, Ts[i]));
    // c = du/dT на рівноважній гілці, аналітично.
    // u = −m²/2 − hm,  m = tanh((m+h)/T)  =>  artanh m = (m+h)/T
    // dm/dT = −(1−m²)·artanh m / (T − (1−m²)),   c = −(m+h)·dm/dT
    // Чисельне диференціювання по сітці ΔT ≈ 0.007 розмивало стрибок Δc = 3/2 в T_c.
    const c = mB.map((m, i) => {
      const T = Ts[i], q = 1 - m * m, d = T - q;
      if (Math.abs(d) < 1e-12) return NaN;
      return q * (m + h) * (m + h) / (T * d);
    });
    const chiMax = 10, cMax = 2;
    const A = axes(P, { xMin: 0, xMax: 2.1, yMin: 0, yMax: chiMax, xLabel: 'T / Tc', yLabel: 'χ', pR: 40 });
    ctx.fillStyle = COL.T; ctx.font = `${10 * dpr}px Inter,sans-serif`;
    ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
    for (const v of [0, 0.5, 1, 1.5, 2]) ctx.fillText(fmtTick(v), A.W - A.pR + 6 * dpr, A.Y(v / cMax * chiMax));
    clipTo(P, A);
    ctx.strokeStyle = COL.dim; ctx.globalAlpha = 0.5; ctx.lineWidth = 1 * dpr; ctx.setLineDash([4 * dpr, 4 * dpr]);
    ctx.beginPath(); ctx.moveTo(A.X(1), A.pT); ctx.lineTo(A.X(1), A.H - A.pB); ctx.stroke();
    ctx.setLineDash([]); ctx.globalAlpha = 1;
    polyline(ctx, Ts, chi.map(v => Math.min(v, chiMax * 1.5)), A.X, A.Y, COL.m, 2 * dpr);
    polyline(ctx, Ts, c.map(v => v / cMax * chiMax), A.X, A.Y, COL.T, 2 * dpr);
    // поточна температура
    ctx.strokeStyle = COL.mInf; ctx.globalAlpha = 0.35; ctx.lineWidth = 1 * dpr;
    ctx.beginPath(); ctx.moveTo(A.X(state.T), A.pT); ctx.lineTo(A.X(state.T), A.H - A.pB); ctx.stroke();
    ctx.globalAlpha = 1;
    const cf = chiFluct();
    if (cf !== null && Number.isFinite(cf.chi)) dot(ctx, A.X(state.T), A.Y(Math.min(cf.chi, chiMax)), 5 * dpr, '#fff', COL.m, 2 * dpr);
    ctx.restore();
    ctx.font = `italic ${11 * dpr}px Newsreader,Georgia,serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
    ctx.fillStyle = COL.m; ctx.fillText('χ(T)', A.pL + 8 * dpr, A.pT + 6 * dpr);
    ctx.fillStyle = COL.T; ctx.fillText('c(T)/k_B — права вісь', A.pL + 52 * dpr, A.pT + 6 * dpr);
    cap.innerHTML = `Сприйнятливість χ = ∂m/∂h (${ck('синя', COL.m)}, ліва вісь) і теплоємність c = ∂u/∂T (${ck('охриста', COL.T)}, права вісь) на рівноважній гілці при h = ${h.toFixed(3)}. ` +
      `При h = 0: χ = 1/(T/T<sub>c</sub> − 1) вище T<sub>c</sub> (закон Кюрі–Вейса) і стрибок c на 3/2 k<sub>B</sub> в T<sub>c</sub>. ${ck('Порожнє коло', COL.m)} — χ<sub>fl</sub> з флуктуацій скінченної системи (режим «Сталі T і h»).`;
  }
}

function redrawAll() {
  drawSpins();
  drawFree();
  drawSC();
  drawTime();
  drawProto();
  drawEq();
}

/* ============================================================
   СТАТУС
   ============================================================ */
function updateStatusPill() {
  $('statusPill').classList.toggle('running', state.running);
  $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE';
}

/* ============================================================
   ГОЛОВНИЙ ЦИКЛ
   ============================================================ */
function loop(now) {
  requestAnimationFrame(loop);
  const interval = 1000 / state.fps;
  if (now - state.lastFrameTime < interval) return;
  state.lastFrameTime = now;
  if (state.running) {
    advance(MCS_STEPS[state.mcsIdx]);
    measure();
    redrawAll();
  } else if (state.needsRedraw) {
    redrawAll();
    state.needsRedraw = false;
  }
}

/* ============================================================
   ДОКУМЕНТАЦІЯ
   ============================================================ */
let docsRendered = false, katexTries = 0;
function renderDocsFormulas() {
  if (docsRendered) return;
  if (typeof katex === 'undefined') {
    if (katexTries++ < 15) setTimeout(renderDocsFormulas, 200);
    return;
  }
  document.querySelectorAll('.docs-content .formula-block[data-tex]').forEach(el => {
    try { katex.render(el.getAttribute('data-tex'), el, { throwOnError: false, displayMode: true }); } catch (_) {}
  });
  docsRendered = true;
}

function switchPage(pageId) {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b =>
    b.classList.toggle('active', b.dataset.page === pageId));
  document.querySelectorAll('.page').forEach(p =>
    p.classList.toggle('active', p.id === 'page-' + pageId));
  if (pageId === 'docs') {
    renderDocsFormulas();
    window.scrollTo({ top: 0, behavior: 'instant' });
  } else {
    state.needsRedraw = true;
  }
}

function setupDocsToc() {
  const sections = Array.from(document.querySelectorAll('.docs-content section[id]'));
  const links = Array.from(document.querySelectorAll('#docsTocList a'));
  if (!sections.length) return;
  function onScroll() {
    if (!$('page-docs').classList.contains('active')) return;
    const sy = window.scrollY + 90;
    let active = sections[0].id;
    for (const s of sections) if (s.offsetTop <= sy) active = s.id;
    links.forEach(a => a.classList.toggle('active', a.getAttribute('href') === '#' + active));
  }
  window.addEventListener('scroll', onScroll, { passive: true });
  links.forEach(a => a.addEventListener('click', e => {
    e.preventDefault();
    const t = document.querySelector(a.getAttribute('href'));
    if (t) t.scrollIntoView({ behavior: 'smooth', block: 'start' });
  }));
  onScroll();
}

/* ============================================================
   ЕКСПОРТ
   ============================================================ */
function download(href, name) {
  const a = document.createElement('a');
  a.download = name; a.href = href; a.click();
}

function exportCSV() {
  const H_ = state.hist;
  const meta = [
    `# meanfield Curie-Weiss, N=${state.N}, mode=${state.mode}, init=${state.init}`,
    `# units: J = kB*Tc = 1; T = T/Tc; h = H/J`,
    `# t_star=${state.t}, h=${state.h}, T_start=${state.tStart}, T_end=${state.tEnd}, tau=${state.tau}, h0=${state.h0}, P=${state.period}`
  ];
  const rows = H_.t.map((t, i) => [t, H_.T[i], H_.h[i], H_.m[i], H_.mInf[i], H_.mEq[i], H_.f[i], H_.s[i]]
    .map(v => +v.toFixed(6)).join(','));
  const blob = new Blob([meta.join('\n') + '\nt_MCS,T,h,m,m_inf,m_eq,f,s_over_ln2\n' + rows.join('\n')], { type: 'text/csv' });
  const url = URL.createObjectURL(blob);
  download(url, `meanfield_N${state.N}_${state.mode}.csv`);
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

/* ============================================================
   КЕРУВАННЯ
   ============================================================ */
let modeDropdown, initDropdown;

function refreshControls() {
  const m = state.mode;
  const on = {
    t: m !== 'ramp', h: m !== 'loop',
    tStart: m === 'ramp', tEnd: m === 'ramp', tau: m === 'ramp',
    h0: m === 'loop', period: m === 'loop'
  };
  for (const [k, v] of Object.entries(on)) {
    $(k + '_slider').disabled = !v;
    $('blk_' + k).classList.toggle('off', !v);
  }
  $('modeNote').innerHTML = MODE_NOTES[m];
}

function mountDropdowns() {
  modeDropdown = buildCustomDropdown({
    options: MODE_OPTIONS, value: state.mode,
    onChange: v => {
      state.mode = v; resetChiWindow();
      if (v === 'loop') setView('mh'); else if (state.view === 'mh') setView('mT');
      refreshControls();
      if (!state.running) doReset(); else state.needsRedraw = true;
    }
  });
  $('modeMount').appendChild(modeDropdown.element);
  initDropdown = buildCustomDropdown({
    options: INIT_OPTIONS, value: state.init,
    onChange: v => { state.init = v; if (!state.running) doReset(); }
  });
  $('initMount').appendChild(initDropdown.element);
}

function setView(v) {
  state.view = v;
  document.querySelectorAll('#eqToggle button').forEach(b => b.classList.toggle('active', b.dataset.view === v));
  drawEq();
}

function bindUI() {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b =>
    b.addEventListener('click', () => switchPage(b.dataset.page)));

  $('startBtn').addEventListener('click', () => { state.running = true; updateStatusPill(); });
  $('pauseBtn').addEventListener('click', () => { state.running = false; state.needsRedraw = true; updateStatusPill(); });
  $('resetBtn').addEventListener('click', () => { state.running = false; updateStatusPill(); doReset(); });
  $('csvBtn').addEventListener('click', exportCSV);

  document.querySelectorAll('#eqToggle button').forEach(b =>
    b.addEventListener('click', () => setView(b.dataset.view)));

  const pngs = { pngSpinBtn: ['spinCanvas', 'spins'], pngFreeBtn: ['freeGraph', 'free_energy'],
    pngScBtn: ['scGraph', 'self_consistency'], pngTimeBtn: ['timeGraph', 'm_of_t'],
    pngProtoBtn: ['protoGraph', 'protocol'], pngEqBtn: ['eqGraph', 'equilibrium_' + 'curves'] };
  for (const [btn, [cv, name]] of Object.entries(pngs))
    $(btn).addEventListener('click', () => download(window.labExportShot ? labExportShot($(cv), redrawAll) : $(cv).toDataURL(), `meanfield_${name}_t${Math.round(state.time)}.png`));

  // живі фізичні параметри
  const live = [
    ['t', v => (+v).toFixed(2), v => { state.t = +v; resetChiWindow(); }],
    ['h', v => (+v).toFixed(3), v => { state.h = +v; resetChiWindow(); }],
    ['tStart', v => (+v).toFixed(2), v => { state.tStart = +v; }],
    ['tEnd', v => (+v).toFixed(2), v => { state.tEnd = +v; }],
    ['tau', v => v, v => { state.tau = +v; }],
    ['h0', v => (+v).toFixed(3), v => { state.h0 = +v; }],
    ['period', v => v, v => { state.period = +v; }],
    ['mcs', v => MCS_STEPS[+v] + '×', v => { state.mcsIdx = +v; }]
  ];
  for (const [k, fmt, set] of live) {
    $(k + '_slider').addEventListener('input', () => {
      const v = $(k + '_slider').value;
      $(k + '_val').textContent = fmt(v);
      set(v);
      if (!state.running && ['t', 'h', 'tStart', 'tEnd', 'tau', 'h0', 'period'].includes(k)) {
        // на паузі показуємо поточний стан у новому протоколі
        const p = protocol(state.time); state.T = p.T; state.hNow = p.h;
        updateStats(state.M / state.N, equilibrium(p.T, p.h, Math.sign(state.mInf) || 1));
        state.needsRedraw = true;
      }
    });
  }
  $('L_slider').addEventListener('input', () => {
    const L = +$('L_slider').value;
    $('L_val').textContent = `${L}² = ${L * L}`;
  });
  $('L_slider').addEventListener('change', () => {
    const L = +$('L_slider').value;
    if (L === state.L) return;
    state.L = L;
    // N змінився — це інша система, продовжити стару траєкторію не можна.
    // Скидаємо завжди, інакше масив спінів лишається старого розміру.
    doReset();
  });

  attachInfoTooltips();
  window.addEventListener('resize', () => { state.needsRedraw = true; });
}

/* ============================================================
   СТАРТ
   ============================================================ */
bindUI();
mountDropdowns();
refreshControls();
doReset();
setupDocsToc();
requestAnimationFrame(loop);
