'use strict';

/* ============================================================
   DROPDOWN — дані
   ============================================================ */
const MODE_OPTIONS = [
  { value: 'equil', label: 'Рівновага',
    description: 'Сталі T і h. Після термалізації кожен sweep додає вимірювання до середніх ⟨e⟩, ⟨|m|⟩, c, χ, U₄ з похибками і до розподілу P(m); кореляційна функція G(r) усереднюється за кожною десятою конфігурацією. Порівнюйте з точним розв\'язком Онзагера (зелені значення).' },
  { value: 'scan', label: 'Скан по T',
    description: 'Автоматична серія температур від T_поч до T_кін з кроком ΔT. Для кожної точки — термалізація n_eq і вимірювання n_meas sweeps. Результати з похибками накопичуються на панелі viii окремо для кожного L: так видно ефекти скінченного розміру і перетин кумулянтів Біндера.' },
  { value: 'quench', label: 'Загартування',
    description: 'Хаотичний старт (T = ∞) і миттєве охолодження до T. Локальна динаміка утворює домени, що укрупнюються; вимірюється характерна довжина ℓ(t) і показник росту n (теорія: 1/2). Доступні лише Метрополіс і Глаубер.' }
];
const ALGO_OPTIONS = [
  { value: 'metropolis', label: 'Метрополіс',
    description: 'Переворот випадкового спіна з імовірністю min(1, e^(−ΔE/T)). Локальна динаміка з фізичною кінетикою. Поблизу T_c сильне критичне сповільнення: τ ~ L^z, z ≈ 2.17.' },
  { value: 'heatbath', label: 'Глаубер (теплова ванна)',
    description: 'Спін отримує значення з локального больцманівського розподілу: імовірність перевороту 1/(1 + e^(ΔE/T)). Кінетика Глаубера, та сама універсальна поведінка, що й у Метрополіса.' },
  { value: 'wolff', label: 'Вольфф (кластери)',
    description: 'Росте кластер однакових спінів з імовірністю приєднання 1 − e^(−2J/T) і перевертається цілком. Майже не має критичного сповільнення (оцінки z малі, від ≈ 0 до ≈ 0.3, і залежать від означення часу) — найкращий вибір для рівноважних вимірювань біля T_c. Кінетика нефізична.' }
];
const INTER_OPTIONS = [
    { value: 'ferro', label: 'Феромагнітна · J > 0',
      description: 'Вигідні однакові сусіди. Нижче T_c виростають суцільні домени, параметр порядку — звичайна намагніченість m.' },
    { value: 'anti', label: 'Антиферомагнітна · J < 0 (шаховий порядок)',
      description: 'Вигідні протилежні сусіди, тож основний стан — шахівниця. На двочастковій ґратці це та сама задача: перевернувши спіни однієї підґратки, антиферомагнетик точно переводимо у феромагнетик. Тому T_c = 2.269 і всі значення Онзагера лишаються чинними, а параметр порядку стає шаховою намагніченістю. Зовнішнє поле вимикається: воно цим перетворенням не переноситься.' }
  ];

  const INIT_OPTIONS = [
  { value: 'random', label: 'Хаотичний (T = ∞)', description: 'Кожен спін ±1 з імовірністю ½. Відповідає нескінченній температурі.' },
  { value: 'up', label: 'Упорядкований (+1)', description: 'Усі внутрішні спіни +1: при J > 0 це всі фізичні спіни +1 (основний стан при h ≥ 0), при J < 0 — ідеальний шаховий порядок. Швидка термалізація при T < T_c.' }
];

const PARAM_INFO = {
  L: { title: 'L · розмір ґратки', desc: 'Квадратна ґратка L×L з періодичними межами, N = L² спінів. Більший L — ближче до термодинамічної границі, але довша термалізація (особливо біля T_c).',
       formula: 'N = L^2', notes: ['Змінюється до старту або після «Скинути»', 'Для сканів біля T_c: L = 16–64 з Вольффом'] },
  T: { title: 'T · температура', desc: 'Температура в одиницях J/k_B. Критична температура Онзагера T_c = 2/ln(1+√2) ≈ 2.269. У режимі загартування — температура, до якої миттєво охолоджується система.',
       formula: 'k_BT_c/J = \\frac{2}{\\ln(1+\\sqrt2)} \\approx 2.269', notes: ['T = 0: лише кроки з ΔE ≤ 0', 'Середнє поле дало б T_c = 4'] },
  h: { title: 'h · зовнішнє поле', desc: 'Поле в одиницях J. Порушує симетрію ±; фазовий перехід при h ≠ 0 зникає (перетворюється на плавний кросовер). Точний розв\'язок існує лише для h = 0.',
       formula: '\\mathcal H = -J\\sum s_is_j - h\\sum s_i', notes: ['При h ≠ 0 зелені точні значення не показуються'] },
  therm: { title: 'Термалізація', desc: 'Кількість перших sweeps, які відкидаються в режимі рівноваги перед початком усереднення. Має в кілька разів перевищувати час релаксації.',
       notes: ['Біля T_c з Метрополісом потрібні тисячі sweeps', 'Слідкуйте, щоб e(t) вийшла на плато'] },
  speed: { title: 'Швидкість часу', desc: 'Темп показу: 1× — дві розгортки (sweeps) на кадр, тобто близько 120 розгорток за секунду. За замовчуванням стоїть 0.2×: кадр здебільшого не містить жодної розгортки, тож зміни видно покроково. Для швидкого набору статистики ставте 4× і більше. Обчислення за кадр обмежені ~25 мс, тож для великих L фактичний темп може бути меншим за вибраний.',
       formula: '1\\ \\text{sweep} = N\\ \\text{спроб}', notes: ['Лише швидкість показу, фізику не змінює'] },
  T1: { title: 'T_поч · початок скану', desc: 'Перша температура серії. Скан з високої T до низької — повільний відпал, він термалізується швидше.', notes: ['Лише режим «Скан по T»'] },
  T2: { title: 'T_кін · кінець скану', desc: 'Остання температура серії (включно).', notes: ['Лише режим «Скан по T»'] },
  dT: { title: 'ΔT · крок скану', desc: 'Відстань між точками. Для перетину Біндера біля T_c зручно 0.02–0.05 у вузькому вікні.', notes: ['Лише режим «Скан по T»'] },
  neq: { title: 'n_eq · термалізація точки', desc: 'Sweeps після зміни температури, що відкидаються перед вимірюванням.', notes: ['Вольфф: достатньо сотень', 'Метрополіс біля T_c: тисячі'] },
  nmeas: { title: 'n_meas · вимірювання точки', desc: 'Кількість вимірювань для кожної точки. Похибка спадає як 1/√(n/2τ_int).', formula: '\\sigma \\propto \\sqrt{2\\tau_{\\text{int}}/n}', notes: ['Лише режим «Скан по T»'] },
  obs_e: { title: 'e · енергія на спін', desc: 'Повна енергія 𝓗/N поточної конфігурації (включно з внеском поля).', formula: 'e = -\\frac{J}{N}\\sum_{\\langle ij\\rangle}s_is_j - \\frac{h}{N}\\sum_i s_i', notes: ['Мінімум −2J (усі спіни однакові)', 'При T = T_c: u = −√2 J'] },
  obs_u: { title: 'u(T) · Онзагер', desc: 'Точна рівноважна енергія на спін у термодинамічній границі при h = 0.', formula: 'u = -\\coth 2K\\Bigl[1+\\tfrac{2}{\\pi}(2\\tanh^2 2K-1)\\mathbf K(\\kappa)\\Bigr]', notes: ['K = J/k_BT'] },
  obs_m: { title: 'm · намагніченість', desc: 'Середній спін Σsᵢ/N. У скінченній системі при T < T_c і h = 0 знак m зрідка змінюється цілком — справжнього порушення симетрії немає.', formula: 'm = \\frac1N\\sum_i s_i', notes: [] },
  obs_m0: { title: 'm₀ · Янг', desc: 'Точна спонтанна намагніченість при h = 0.', formula: 'm_0 = \\bigl[1-\\sinh^{-4}(2K)\\bigr]^{1/8}', notes: ['β = 1/8: дуже різке зникнення біля T_c'] },
  obs_G: { title: 'G(r) · кореляційна функція', desc: 'Кореляційна функція вздовж осей ґратки, усереднена за вузлами і за кожною десятою записаною конфігурацією. Логарифмічна шкала: експоненційний спад — пряма лінія. При J < 0 показується шахова кореляція G_s(r).', formula: 'G(r) = \\langle s_i s_{i+r}\\rangle - \\langle|m|\\rangle^2', notes: ['Лише режим рівноваги', 'r ≤ min(L/2, 64)'] },
  obs_xi: { title: 'e^(−r/ξ) · нахил', desc: 'Нахил, що відповідає точній кореляційній довжині при T > T_c, прив\'язаний до G(1).', formula: '\\xi^{-1} = \\ln\\coth K - 2K', notes: ['Асимптотично G ~ r^(−1/2) e^(−r/ξ)'] },
  obs_ell: { title: 'ℓ(t) · розмір доменів', desc: 'Характерна довжина з надлишкової енергії меж відносно рівноважної енергії Онзагера при T_q.', formula: '\\ell = \\frac{2J}{e(t)-u(T_q)}', notes: ['Мала ℓ на старті — дрібні домени'] },
  obs_fit: { title: 'Фіт A·t^n', desc: 'МНК у log-log за логарифмічними бінами часу, вікно від t = 10 до моменту, коли ℓ досягає L/8.', formula: '\\log\\ell = n\\log t + \\log A', notes: ['Теорія: n = 1/2 для неконсервативної динаміки'] }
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
   КОНСТАНТИ
   ============================================================ */
const TC = 2 / Math.log(1 + Math.SQRT2);         // 2.269185...
const SPEEDS = [0.1, 0.2, 0.4, 0.6, 1, 2, 4, 8, 16, 32];          // множник темпу показу
const BASE_SWEEPS = 2;                              // 1× = 2 sweeps на кадр
let sweepAcc = 0;                                   // накопичувач для темпів < 1 sweep/кадр
const NB = 20;                                    // блоків jackknife
const SAMPLE_CAP = 400000;
const HIST_BINS = 101;
const SERIES_COLORS = ['#0066cc', '#c2410c', '#7c5fb8', '#1d8348', '#b7791f'];
const COL = { e:'#0066cc', m:'#0066cc', ex:'#1d8348', mf:'#86868b', ell:'#7c5fb8', fit:'#b7791f', dim:'#86868b' };
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();

/* ============================================================
   ГЕНЕРАТОР: xoshiro128** + SplitMix32
   ============================================================ */
let rs0, rs1, rs2, rs3;
function seedRNG(seed) {
  let z = seed >>> 0;
  const sm = () => {
    z = (z + 0x9E3779B9) >>> 0;
    let t = z;
    t = Math.imul(t ^ (t >>> 16), 0x85EBCA6B);
    t = Math.imul(t ^ (t >>> 13), 0xC2B2AE35);
    return (t ^ (t >>> 16)) >>> 0;
  };
  rs0 = sm(); rs1 = sm(); rs2 = sm(); rs3 = sm();
}
function rnd() {
  const r = Math.imul(((Math.imul(rs1, 5) << 7) | (Math.imul(rs1, 5) >>> 25)), 9) >>> 0;
  const t = rs1 << 9;
  rs2 ^= rs0; rs3 ^= rs1; rs1 ^= rs2; rs0 ^= rs3;
  rs2 ^= t;
  rs3 = (rs3 << 11) | (rs3 >>> 21);
  return r / 4294967296;
}
seedRNG((Date.now() ^ (Math.random() * 0x7fffffff)) >>> 0);

/* ============================================================
   ТОЧНІ РЕЗУЛЬТАТИ (Онзагер, Янг), J = k_B = 1, h = 0
   ============================================================ */
function agm(a, b) { for (let i = 0; i < 60 && Math.abs(a - b) > 1e-15 * a; i++) { const an = (a + b) / 2; b = Math.sqrt(a * b); a = an; } return a; }
function ellK(k) { return Math.PI / (2 * agm(1, Math.sqrt(Math.max(0, 1 - k * k)))); }
function ellE(k) {
  let a = 1, b = Math.sqrt(Math.max(0, 1 - k * k)), s = k * k / 2, p = 1;
  for (let i = 0; i < 60 && Math.abs(a - b) > 1e-15; i++) { const c = (a - b) / 2; const an = (a + b) / 2; b = Math.sqrt(a * b); a = an; s += p * c * c; p *= 2; }
  return ellK(k) * (1 - s);
}
function exactU(T) {
  if (T <= 1e-6) return -2;
  const K = 1 / T, th = Math.tanh(2 * K), k = 2 * Math.sinh(2 * K) / Math.cosh(2 * K) ** 2;
  return -(1 / th) * (1 + (2 / Math.PI) * (2 * th * th - 1) * ellK(Math.min(k, 1 - 1e-16)));
}
function exactC(T) {
  if (Math.abs(T - TC) < 1e-12) return Infinity; // у термодинамічній границі c(T_c) розбігається
  if (T <= 1e-3) return 0;
  const K = 1 / T, th = Math.tanh(2 * K), k = Math.min(2 * Math.sinh(2 * K) / Math.cosh(2 * K) ** 2, 1 - 1e-16);
  const kk = ellK(k), ee = ellE(k);
  return (4 / Math.PI) * (K / th) ** 2 * (kk - ee - (1 - th * th) * (Math.PI / 2 + (2 * th * th - 1) * kk));
}
function exactM(T) {
  if (T >= TC) return 0;
  if (T <= 1e-6) return 1;
  const s = Math.sinh(2 / T);
  return Math.pow(1 - Math.pow(s, -4), 0.125);
}
function exactXi(T) {
  if (T <= TC) return Infinity;
  const K = 1 / T;
  return 1 / (Math.log(1 / Math.tanh(K)) - 2 * K);
}
function mfM(T) {                                  // середнє поле z = 4: додатний корінь m = tanh(4m/T)
  if (T >= 4) return 0;
  let lo = 1e-12, hi = 1;                          // бісекція: ітерація m → tanh(4m/T) біля T = 4 збігається надто повільно
  for (let i = 0; i < 80; i++) {
    const mid = 0.5 * (lo + hi);
    if (Math.tanh(4 * mid / T) - mid > 0) lo = mid; else hi = mid;
  }
  return 0.5 * (lo + hi);
}

/* ============================================================
   СТАН
   ============================================================ */
const state = {
  L: 144, N: 0, T: 2.0, h: 0, therm: 500,
  T1: 3.2, T2: 1.5, dT: 0.1, neq: 300, nmeas: 2000,
  mode: 'equil', algo: 'metropolis', init: 'random', inter: 'ferro',
  speedIdx: 1, running: false, needsRedraw: true,
  latView: 'spins', histView: 'P', scanView: 'm',
  s: null, nR: null, nL: null, nU: null, nD: null,
  M: 0, E: 0, sweeps: 0,
  acc: 0, att: 0, clusterSum: 0, clusterCnt: 0,
  mark: null, gen: 0, lastGen: -1, stack: null, wolffNc: null,
  // вимірювання
  samples: null,
  hist: null, histCount: 0,
  gAcc: null, gCount: 0,
  // історія для графіків
  tH: [], eH: [], mH: [], histStride: 1,
  // скан
  scan: null, series: [],
  // загартування
  qT: [], qEll: [], quenchFit: null,
  statsCache: null, statsFrame: 0
};

function newSamples() { return { e: new Float64Array(4096), m: new Float64Array(4096), n: 0, absSum: 0, sum: 0 }; }
function pushSample(S, e, m) {
  if (S.n >= SAMPLE_CAP) return;
  if (S.n === S.e.length) {
    const e2 = new Float64Array(S.e.length * 2); e2.set(S.e); S.e = e2;
    const m2 = new Float64Array(S.m.length * 2); m2.set(S.m); S.m = m2;
  }
  S.e[S.n] = e; S.m[S.n] = m; S.n++; S.absSum += Math.abs(m); S.sum += m;
}

/* ============================================================
   ҐРАТКА
   ============================================================ */
function buildLattice() {
  const L = state.L, N = L * L;
  state.N = N;
  state.s = new Int8Array(N);
  state.nR = new Int32Array(N); state.nL = new Int32Array(N);
  state.nU = new Int32Array(N); state.nD = new Int32Array(N);
  for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
    const i = y * L + x;
    state.nR[i] = y * L + (x + 1) % L;
    state.nL[i] = y * L + (x - 1 + L) % L;
    state.nD[i] = ((y + 1) % L) * L + x;
    state.nU[i] = ((y - 1 + L) % L) * L + x;
  }
  state.mark = new Int32Array(N);
  state.stack = new Int32Array(N);
  state.gen = 0; state.lastGen = -1;
}

function fillSpins(kind) {
  const s = state.s, N = state.N;
  for (let i = 0; i < N; i++) s[i] = kind === 'up' ? 1 : (rnd() < 0.5 ? 1 : -1);
  recompute();
}

function recompute() {
  const s = state.s, N = state.N, nR = state.nR, nD = state.nD;
  let M = 0, B = 0;
  for (let i = 0; i < N; i++) { const si = s[i]; M += si; B += si * (s[nR[i]] + s[nD[i]]); }
  state.M = M;
  state.E = -B - state.h * M;
}

/* ============================================================
   АЛГОРИТМИ
   ============================================================ */
function Teff() { return Math.max(curT(), 1e-6); }

function sweepLocal(heatbath) {
  const s = state.s, N = state.N, nR = state.nR, nL = state.nL, nU = state.nU, nD = state.nD;
  const T = Teff(), h = state.h;
  // таблиця: індекс = (s>0 ? 5 : 0) + (sumNb + 4)/2
  const tab = new Float64Array(10);
  for (let a = 0; a < 2; a++) for (let k = 0; k < 5; k++) {
    const si = a ? 1 : -1, nb = 2 * k - 4;
    const dE = 2 * si * (nb + h);
    tab[a * 5 + k] = heatbath ? 1 / (1 + Math.exp(dE / T)) : (dE <= 0 ? 1 : Math.exp(-dE / T));
  }
  let M = state.M, E = state.E, acc = 0;
  for (let n = 0; n < N; n++) {
    const i = (rnd() * N) | 0;
    const si = s[i];
    const nb = s[nR[i]] + s[nL[i]] + s[nU[i]] + s[nD[i]];
    const p = tab[(si > 0 ? 5 : 0) + ((nb + 4) >> 1)];
    if (p >= 1 || rnd() < p) {
      s[i] = -si; M -= 2 * si; E += 2 * si * (nb + h); acc++;
    }
  }
  state.M = M; state.E = E;
  state.acc += acc; state.att += N;
}

function sweepWolff() {
  const s = state.s, N = state.N, nR = state.nR, nL = state.nL, nU = state.nU, nD = state.nD;
  const T = Teff(), h = state.h;
  const pAdd = 1 - Math.exp(-2 / T);
  const mark = state.mark, stack = state.stack;
  // Кількість кластерів на sweep: під час термалізації — поки не перевернуто ≈N спінів;
  // під час вимірювань — ФІКСОВАНЕ число n_c. Зупинка «після ≥N перевернутих спінів» є
  // зупинкою за станом ланцюга: останній кластер зміщено до великих розмірів
  // (парадокс інспекції), і вибірка перестає бути больцманівською.
  const nc = state.wolffNc;
  let flipped = 0, done = 0;
  while (nc ? done < nc : flipped < N) {
    done++;
    const g = ++state.gen;
    const seed = (rnd() * N) | 0;
    const s0 = s[seed];
    // черга BFS одночасно є списком членів кластера
    let head = 0, size = 0;
    stack[size++] = seed; mark[seed] = g;
    while (head < size) {
      const i = stack[head++];
      let j = nR[i]; if (mark[j] !== g && s[j] === s0 && rnd() < pAdd) { mark[j] = g; stack[size++] = j; }
      j = nL[i];     if (mark[j] !== g && s[j] === s0 && rnd() < pAdd) { mark[j] = g; stack[size++] = j; }
      j = nU[i];     if (mark[j] !== g && s[j] === s0 && rnd() < pAdd) { mark[j] = g; stack[size++] = j; }
      j = nD[i];     if (mark[j] !== g && s[j] === s0 && rnd() < pAdd) { mark[j] = g; stack[size++] = j; }
    }
    // поле: окреме прийняття, що зберігає детальний баланс
    let accept = true;
    if (h !== 0) {
      const dEf = 2 * h * s0 * size;
      accept = dEf <= 0 || rnd() < Math.exp(-dEf / T);
    }
    if (accept) {
      for (let k = 0; k < size; k++) s[stack[k]] = -s0;
      state.M -= 2 * s0 * size;
      state.lastGen = g;
    }
    state.clusterSum += size; state.clusterCnt++;
    flipped += size;
    if (state.gen > 2e9) { state.mark.fill(0); state.gen = 0; state.lastGen = -1; }
  }
  recompute();
}

function doSweep() {
  if (state.algo === 'wolff' && state.mode !== 'quench') sweepWolff();
  else sweepLocal(state.algo === 'heatbath');
  state.sweeps++;
}

/* ============================================================
   ТЕМПЕРАТУРА ЗАРАЗ (з урахуванням скану)
   ============================================================ */
function curT() {
  if (state.mode === 'scan' && state.scan) return state.scan.T;
  return state.T;
}

/* ============================================================
   ВИМІРЮВАННЯ
   ============================================================ */
/* Антиферомагнітний режим. Обчислювальне ядро лишається феромагнітним:
   на двочастковій ґратці перевертання спінів однієї підґратки точно
   переводить одну задачу в іншу. Тому перетворення застосовується лише
   там, де спіни показуються або де рахується параметр порядку.
   Поле h ним не переноситься, тож у цьому режимі обнуляється. */
function applyInteraction() {
  const anti = state.inter === 'anti';
  const sl = $('h_slider'), blk = $('blk_h'), lbl = $('st_m_lbl'), avl = $('av_m_lbl');
  if (anti) {
    state.h = 0;
    if (sl) { sl.value = 0; sl.disabled = true; }
    if ($('h_val')) $('h_val').textContent = '0.000';
  } else if (sl) sl.disabled = !!state.paramsLocked; // заблоковане «Стартом» h не вмикаємо
  if (blk) blk.classList.toggle('off', anti || !!state.paramsLocked);
  if (lbl) lbl.innerHTML = anti ? '<span class="sym">m<sub>s</sub></span>шахова намагніченість'
                                : '<span class="sym">m</span>намагніченість';
  if (avl) avl.innerHTML = anti ? '<span class="sym">⟨|m<sub>s</sub>|⟩</span>'
                                : '<span class="sym">⟨|m|⟩</span>';
  const gl = document.querySelector('.gauge-label');
  if (gl) gl.innerHTML = anti ? 'm<sub>s</sub>' : 'm';
  const sub = anti ? '<sub>s</sub>' : '';
  const tM = $('ttl_m');    if (tM) tM.innerHTML = '· m' + sub + '(t)';
  const tP = $('ttl_hist'); if (tP) tP.innerHTML = '· P(m' + sub + ')';
  const tG = $('ttl_corr'); if (tG) tG.innerHTML = '· G' + sub + '(r)';
  const lM = $('leg_m');    if (lM) lM.innerHTML = 'm' + sub;
  const lG = $('leg_G');    if (lG) lG.innerHTML = 'G' + sub;
  const bP = document.querySelector('#histToggle button[data-view="P"]');
  if (bP) bP.textContent = anti ? 'P(mₛ)' : 'P(m)';
}

function measureCorr() {
  /* Кореляція ВНУТРІШНІХ спінів: для J > 0 це звичайна G(r), для J < 0 — шахова G_s(r)
     (кореляція параметра порядку). Фізична кореляція при J < 0 відрізняється множником (−1)^r
     і на лог-шкалі непридатна для показу. */
  const s = state.s, L = state.L;
  const R = Math.min(L >> 1, 64);
  const acc = state.gAcc;
  for (let y = 0; y < L; y++) {
    const row = y * L;
    for (let x = 0; x < L; x++) {
      const si = s[row + x];
      for (let r = 1; r <= R; r++) {
        acc[r] += si * (s[row + (x + r) % L] + s[((y + r) % L) * L + x]);
      }
    }
  }
  state.gCount++;
}

function freezeWolff() {
  if (state.algo === 'wolff' && state.wolffNc === null && state.clusterCnt > 0)
    state.wolffNc = Math.max(1, Math.round(state.N * state.clusterCnt / state.clusterSum));
}

function recordEquilSample() {
  freezeWolff();
  if (state.samples.n >= SAMPLE_CAP) return; // вибірку заповнено: гістограма і G(r) теж зупиняються
  const N = state.N, e = state.E / N, m = state.M / N;
  pushSample(state.samples, e, m);
  const b = Math.min(HIST_BINS - 1, Math.floor((m + 1) / 2 * HIST_BINS));
  state.hist[b]++; state.histCount++;
  if (state.samples.n % 10 === 0) measureCorr();
}

// Історія для графіків з РІВНОМІРНИМ кроком: коли буфер заповнюється, він проріджується
// вдвічі, а крок запису подвоюється. (Просте повторне проріджування без зміни кроку робило
// старі точки експоненційно рідшими за нові — ранні ділянки графіка ставали ламаною.)
function pushHistory() {
  const N = state.N;
  if (state.histStride > 1 && state.sweeps % state.histStride !== 0) return;
  state.tH.push(state.sweeps); state.eH.push(state.E / N); state.mH.push(state.M / N);
  if (state.tH.length > 20000) {
    state.tH = state.tH.filter((_, i) => i % 2 === 0);
    state.eH = state.eH.filter((_, i) => i % 2 === 0);
    state.mH = state.mH.filter((_, i) => i % 2 === 0);
    state.histStride *= 2;
  }
}

function resetStats() {
  if (!(state.mode === 'scan' && state.scan && state.scan.phase === 'meas')) state.wolffNc = null;
  state.samples = newSamples();
  state.hist = new Float64Array(HIST_BINS); state.histCount = 0;
  state.gAcc = new Float64Array(Math.min(state.L >> 1, 64) + 1); state.gCount = 0;
  state.statsCache = null;
  state.acc = 0; state.att = 0; state.clusterSum = 0; state.clusterCnt = 0;
}

/* ============================================================
   СТАТИСТИКА: блоки + jackknife
   ============================================================ */
function computeStats(S, T, N, h) {
  const n = S.n;
  if (n < 2 * NB) return null;
  const b = Math.floor(n / NB), used = b * NB;
  const useAbs = Math.abs(h) < 1e-12;
  const blk = [];
  const tot = { e: 0, e2: 0, ma: 0, m2: 0, m4: 0 };
  let varMa = 0, meanMaAll = 0;
  for (let i = 0; i < used; i++) meanMaAll += (useAbs ? Math.abs(S.m[i]) : S.m[i]);
  meanMaAll /= used;
  for (let j = 0; j < NB; j++) {
    const q = { e: 0, e2: 0, ma: 0, m2: 0, m4: 0 };
    for (let i = j * b; i < (j + 1) * b; i++) {
      const e = S.e[i], m = S.m[i], ma = useAbs ? Math.abs(m) : m, m2 = m * m;
      q.e += e; q.e2 += e * e; q.ma += ma; q.m2 += m2; q.m4 += m2 * m2;
      varMa += (ma - meanMaAll) ** 2;
    }
    blk.push(q);
    for (const k in tot) tot[k] += q[k];
  }
  varMa /= used;
  const obs = (q, cnt) => {
    const e = q.e / cnt, e2 = q.e2 / cnt, ma = q.ma / cnt, m2 = q.m2 / cnt, m4 = q.m4 / cnt;
    return {
      e, m: ma,
      c: N * (e2 - e * e) / (T * T),
      chi: N * (m2 - ma * ma) / T,
      chi2: useAbs ? N * m2 / T : N * (m2 - ma * ma) / T,
      U: m2 > 0 ? 1 - m4 / (3 * m2 * m2) : 0
    };
  };
  const full = obs(tot, used);
  const jk = blk.map(q => {
    const r = {}; for (const k in tot) r[k] = tot[k] - q[k];
    return obs(r, used - b);
  });
  const err = {};
  for (const k of ['e', 'm', 'c', 'chi', 'chi2', 'U']) {
    const mean = jk.reduce((a, o) => a + o[k], 0) / NB;
    err[k] = Math.sqrt((NB - 1) / NB * jk.reduce((a, o) => a + (o[k] - mean) ** 2, 0));
  }
  // τ_int з дисперсії середніх блоків
  let vb = 0;
  for (const q of blk) vb += (q.ma / b - meanMaAll) ** 2;
  vb /= NB;
  const tau = varMa > 0 ? 0.5 * b * vb / varMa : NaN;
  return { n: used, val: full, err, tau, blockLen: b, useAbs };
}

/* ============================================================
   РЕЖИМИ
   ============================================================ */
function startScan() {
  const dir = state.T2 >= state.T1 ? 1 : -1;
  const pts = [];
  const nPts = Math.floor(Math.abs(state.T2 - state.T1) / state.dT + 1e-9) + 1;
  for (let k = 0; k < nPts; k++) pts.push(+(state.T1 + dir * k * state.dT).toFixed(4));
  if (Math.abs(pts[pts.length - 1] - state.T2) > 1e-9) pts.push(+state.T2.toFixed(4)); // T_кін — завжди в серії
  state.scan = { pts, k: 0, T: pts[0], phase: 'eq', count: 0, done: false,
                 neq: state.neq, nmeas: state.nmeas }; // знімок: усі точки серії міряються однаково
  const used = state.series.map(s => s.color);
  const color = SERIES_COLORS.find(c => !used.includes(c)) || SERIES_COLORS[state.series.length % SERIES_COLORS.length];
  if (state.series.length && state.series[state.series.length - 1].pts.length === 0) state.series.pop();
  if (state.series.length >= 5) state.series.shift();
  state.series.push({ L: state.L, algo: state.algo, h: state.h, inter: state.inter,
                      neq: state.neq, nmeas: state.nmeas, color, pts: [] });
  resetStats();
}

function scanStep() {
  const sc = state.scan;
  if (!sc || sc.done) return;
  doSweep();
  pushHistory();
  sc.count++;
  if (sc.phase === 'eq') {
    if (sc.count >= sc.neq) { sc.phase = 'meas'; sc.count = 0; freezeWolff(); resetStats(); }
  } else {
    recordEquilSample();
    if (sc.count >= sc.nmeas) {
      const st = computeStats(state.samples, sc.T, state.N, state.h);
      const ser = state.series[state.series.length - 1];
      if (st) ser.pts.push({ T: sc.T, ...st.val, err: st.err, tau: st.tau });
      state.statsCache = st;
      sc.k++;
      if (sc.k >= sc.pts.length) {
        sc.done = true; state.running = false; updateStatusPill();
      } else {
        sc.T = sc.pts[sc.k]; sc.phase = 'eq'; sc.count = 0;
        state.wolffNc = null;
        resetStats(); // вибірка, гістограма, G(r), середні і кластерна статистика нової точки — з нуля
      }
    }
  }
}

function equilStep() {
  doSweep();
  pushHistory();
  if (state.sweeps > state.therm) recordEquilSample();
}

function quenchStep() {
  doSweep();
  pushHistory();
  const e = state.E / state.N;
  const u = exactU(Teff());
  const d = e - u;
  if (d > 1e-9 && Math.abs(state.h) < 1e-12 && state.T < TC) {
    state.qT.push(state.sweeps); state.qEll.push(2 / d);
  }
}

function fitQuench() {
  // 1) log-біни за часом (t ≥ 10) усереднюють log ℓ, щоб пізні часи не домінували;
  // 2) вікно обрізається ЗА ЧАСОМ: до першого біну, де середнє ℓ > L/8.
  //    Обрізати окремі точки за ℓ не можна: ℓ флуктуює, і такий відбір зміщує нахил донизу.
  const t = state.qT, l = state.qEll, L = state.L, lCut = L / 8;
  const bins = new Map();
  for (let i = 0; i < t.length; i++) {
    if (t[i] < 10 || !(l[i] > 0)) continue;
    const key = Math.floor(Math.log10(t[i]) / 0.05);
    const bb = bins.get(key) || { x: 0, y: 0, n: 0 };
    bb.x += Math.log10(t[i]); bb.y += Math.log10(l[i]); bb.n++;
    bins.set(key, bb);
  }
  const all = [...bins.entries()].sort((p, q) => p[0] - q[0]).map(([, bb]) => [bb.x / bb.n, bb.y / bb.n]);
  const pts = [];
  for (const p of all) { if (10 ** p[1] > lCut) break; pts.push(p); }
  if (pts.length < 5) return { pts, insufficient: true };
  let sx = 0, sy = 0, sxx = 0, sxy = 0; const n = pts.length;
  for (const [x, y] of pts) { sx += x; sy += y; sxx += x * x; sxy += x * y; }
  const den = n * sxx - sx * sx;
  const slope = (n * sxy - sx * sy) / den, icpt = (sy - slope * sx) / n;
  let ss = 0; for (const [x, y] of pts) ss += (y - slope * x - icpt) ** 2;
  const se = Math.sqrt(ss / Math.max(1, n - 2) / (sxx - sx * sx / n));
  return { pts, slope, icpt, se, tMin: 10 ** pts[0][0], tMax: 10 ** pts[n - 1][0] };
}

/* ============================================================
   СКИДАННЯ
   ============================================================ */
function doReset() {
  buildLattice();
  fillSpins(state.mode === 'quench' ? 'random' : state.init);
  state.sweeps = 0;
  state.tH = []; state.eH = []; state.mH = []; state.histStride = 1;
  state.qT = []; state.qEll = []; state.quenchFit = null;
  state.scan = null;
  resetStats();
  if (state.mode === 'scan') startScan();
  pushHistory();
  updateAll(true);
}

/* ============================================================
   ВІДОБРАЖЕННЯ СТАТИСТИКИ
   ============================================================ */
function fmtErr(v, e, d = 4) {
  if (!Number.isFinite(v)) return '—';
  if (!Number.isFinite(e) || e <= 0) return v.toFixed(d);
  const dd = Math.max(0, Math.min(6, 1 - Math.floor(Math.log10(e))));
  return `${v.toFixed(dd)}<span class="err">± ${e.toFixed(dd)}</span>`;
}

function updateStats(force) {
  const N = state.N, T = curT(), h = state.h;
  $('st_t').textContent = state.sweeps;
  $('st_Th').textContent = `${T.toFixed(3)} · ${h.toFixed(3)}`;
  $('st_e').textContent = (state.E / N).toFixed(4);
  $('st_m').textContent = (state.M / N).toFixed(4);
  if (state.algo === 'wolff' && state.mode !== 'quench') {
    $('st_acc_lbl').innerHTML = '<span class="sym">⟨|C|⟩</span>/N кластер';
    $('st_acc').textContent = state.clusterCnt ? (state.clusterSum / state.clusterCnt / N).toFixed(4) : '—';
  } else {
    $('st_acc_lbl').innerHTML = '<span class="sym">A</span>прийняття';
    $('st_acc').textContent = state.att ? (100 * state.acc / state.att).toFixed(1) + '%' : '—';
  }
  $('st_n').textContent = state.samples ? state.samples.n : 0;
    /* Поки жодного вимірювання немає, точні значення Онзагера приглушені:
       інакше вони суперечать картинці нетермалізованого початкового стану. */
    {
      const hasData = !!(state.samples && state.samples.n);
      document.querySelectorAll('.stat.exact, .exact-title')
        .forEach(el => el.classList.toggle('awaiting', !hasData));
    }
  $('gaugeVal').textContent = (state.M >= 0 ? '+' : '−') + Math.abs(state.M / N).toFixed(3);

  // середні — не кожен кадр
  if (state.mode !== 'quench' && (force || ++state.statsFrame % 8 === 0)) {
    if (state.mode === 'equil') state.statsCache = computeStats(state.samples, T, N, h);
    else if (state.mode === 'scan' && state.scan && state.scan.phase === 'meas') state.statsCache = computeStats(state.samples, T, N, h);
  }
  const st = state.mode === 'quench' ? null : state.statsCache;
  const antiL = state.inter === 'anti';
  $('av_m_lbl').innerHTML = Math.abs(h) < 1e-12
    ? (antiL ? '<span class="sym">⟨|m<sub>s</sub>|⟩</span>' : '<span class="sym">⟨|m|⟩</span>')
    : '<span class="sym">⟨m⟩</span>';
  const chiLbl = $('av_chi_lbl');
  if (chiLbl) chiLbl.innerHTML = Math.abs(h) < 1e-12
    ? '<span class="sym">χ′</span>сприйнятливість'
    : '<span class="sym">χ</span>сприйнятливість';
  if (st) {
    $('av_e').innerHTML = fmtErr(st.val.e, st.err.e);
    $('av_m').innerHTML = fmtErr(st.val.m, st.err.m);
    $('av_c').innerHTML = fmtErr(st.val.c, st.err.c);
    $('av_chi').innerHTML = fmtErr(st.val.chi, st.err.chi) +
      (st.useAbs ? `<div class="err" style="margin:2px 0 0;font-size:10.5px">N⟨m²⟩/T = ${fmtErr(st.val.chi2, st.err.chi2).replace(/<[^>]+>/g, ' ')}</div>` : '');
    $('av_U').innerHTML = fmtErr(st.val.U, st.err.U);
    const tauOk = st.blockLen > 5 * st.tau;
    $('av_tau').innerHTML = Number.isFinite(st.tau) ? (tauOk ? '' : '≳ ') + st.tau.toFixed(1) : '—';
  } else {
    for (const id of ['av_e', 'av_m', 'av_c', 'av_chi', 'av_U', 'av_tau']) $(id).textContent = '—';
  }
  const hz = Math.abs(h) < 1e-12;
  $('ex_u').textContent = hz ? exactU(Math.max(T, 1e-6)).toFixed(4) : '—';
  $('ex_m').textContent = hz ? exactM(T).toFixed(4) : '—';
  const cEx = exactC(T);
  $('ex_c').textContent = hz ? (Number.isFinite(cEx) ? cEx.toFixed(4) : '∞') : '—';
  const xi = exactXi(T);
  $('ex_xi').textContent = hz ? (T > TC ? xi.toFixed(2) : (T === TC ? '∞' : 'T < T꜀')) : '—';
  updateProgress();
}

function updateProgress() {
  const el = $('progressLine');
  if (state.mode === 'equil') {
    const th = state.sweeps <= state.therm;
    el.innerHTML = th
      ? `Термалізація: <b>${state.sweeps} / ${state.therm}</b> sweeps. Вимірювання ще не записуються.`
      : `Вимірювання: <b>${state.samples.n}</b> sweeps після термалізації.${state.samples.n >= SAMPLE_CAP ? ' <b>Вибірку заповнено — накопичення зупинено; «Скинути» для нового вимірювання.</b>' : ''} T<sub>c</sub> = ${TC.toFixed(4)} · T/T<sub>c</sub> = ${(state.T / TC).toFixed(3)}.`;
  } else if (state.mode === 'scan') {
    const sc = state.scan;
    if (!sc) { el.textContent = '—'; return; }
    if (sc.done) { el.innerHTML = `Скан завершено: <b>${sc.pts.length}</b> точок для L = ${state.L}. «Скинути» — новий скан (попередні криві зберігаються).`; return; }
    el.innerHTML = `Точка <b>${sc.k + 1} / ${sc.pts.length}</b>, T = <b>${sc.T.toFixed(3)}</b> · ${sc.phase === 'eq' ? 'термалізація' : 'вимірювання'} <b>${sc.count} / ${sc.phase === 'eq' ? sc.neq : sc.nmeas}</b> sweeps.`;
  } else {
    const q = state.T >= TC ? ' Температура вища за T<sub>c</sub>: доменів не буде, ℓ не вимірюється.' : (Math.abs(state.h) > 1e-12 ? ' При h ≠ 0 ℓ не вимірюється (немає точного u).' : '');
    el.innerHTML = `Загартування до T = <b>${state.T.toFixed(3)}</b> (T/T<sub>c</sub> = ${(state.T / TC).toFixed(3)}), t = <b>${state.sweeps}</b> sweeps.${q}`;
  }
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
   i. ҐРАТКА
   ============================================================ */
const latCanvas = $('latCanvas');
const off = document.createElement('canvas');
function drawLattice() {
  const P = beginPlot(latCanvas);
  const { ctx, W, H, dpr } = P;
  const L = state.L, s = state.s, N = state.N;
  if (off.width !== L) { off.width = L; off.height = L; }
  const octx = off.getContext('2d');
  const img = octx.createImageData(L, L), d = img.data;
  const view = state.latView;
  const nR = state.nR, nL = state.nL, nU = state.nU, nD = state.nD, mark = state.mark, lg = state.lastGen;
  const anti = state.inter === 'anti';
  for (let i = 0; i < N; i++) {
    const eps = anti && (((i & 1) ^ ((((i / L) | 0)) & 1))) ? -1 : 1;
    const up = s[i] * eps > 0, k = 4 * i;
    let r = up ? 0 : 217, g = up ? 102 : 225, b = up ? 204 : 234;
    if (view === 'walls') {
      /* Спіни зберігаються у внутрішньому ФМ-представленні (шахове перетворення переводить
         АФ-порядок у рівномірний), тож дефектний зв'язок для ОБОХ знаків J — різні внутрішні спіни. */
      const wall = s[nR[i]] !== s[i] || s[nL[i]] !== s[i] || s[nU[i]] !== s[i] || s[nD[i]] !== s[i];
      if (wall) { r = 29; g = 29; b = 31; }
      else if (up) { r = 153; g = 194; b = 235; } else { r = 245; g = 247; b = 250; }
    } else if (view === 'cluster' && lg >= 0 && mark[i] === lg) {
      r = 232; g = 138; b = 40;
    }
    d[k] = r; d[k + 1] = g; d[k + 2] = b; d[k + 3] = 255;
  }
  octx.putImageData(img, 0, 0);
  const pad = 16 * dpr, size = Math.min(W, H) - 2 * pad;
  const ox = (W - size) / 2, oy = (H - size) / 2;
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(off, ox, oy, size, size);
  drawGauge();
}
function drawGauge() {
  const c = $('gaugeCanvas'); resizeCanvas(c);
  const ctx = c.getContext('2d'), W = c.width, H = c.height, dpr = window.devicePixelRatio || 1;
  ctx.clearRect(0, 0, W, H);
  const pad = 10 * dpr, y = H * 0.42, X = v => pad + (W - 2 * pad) * (v + 1) / 2;
  ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 3 * dpr; ctx.lineCap = 'round';
  ctx.beginPath(); ctx.moveTo(X(-1), y); ctx.lineTo(X(1), y); ctx.stroke(); ctx.lineCap = 'butt';
  ctx.fillStyle = cssv('--text-dim'); ctx.font = `${9 * dpr}px Inter,sans-serif`; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
  for (const v of [-1, -0.5, 0, 0.5, 1]) {
    ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 1 * dpr;
    ctx.beginPath(); ctx.moveTo(X(v), y - 5 * dpr); ctx.lineTo(X(v), y + 5 * dpr); ctx.stroke();
    ctx.fillText(v === 0 ? '0' : (v > 0 ? '+' : '−') + Math.abs(v), X(v), y + 7 * dpr);
  }
  if (Math.abs(state.h) < 1e-12) {
    const m0 = exactM(curT());
    ctx.strokeStyle = COL.ex; ctx.lineWidth = 2.5 * dpr;
    for (const sgn of [-1, 1]) { ctx.beginPath(); ctx.moveTo(X(sgn * m0), y - 8 * dpr); ctx.lineTo(X(sgn * m0), y + 8 * dpr); ctx.stroke(); }
  }
  dot(ctx, X(state.M / state.N), y, 5 * dpr, COL.m, '#fff', 1.3 * dpr);
}

/* ============================================================
   iv, v. ЧАСОВІ РЯДИ
   ============================================================ */
function drawE() {
  const P = beginPlot($('eGraph'));
  const t = state.tH, e = state.eH;
  const xMax = Math.max(state.sweeps, 1);
  let lo = Math.min(...e.slice(-4000), -2), hi = Math.max(...e.slice(-4000), 0);
  lo = Math.max(lo, -2.05 - Math.abs(state.h)); hi = Math.min(hi + 0.05, 0.1 + Math.abs(state.h));
  const A = axes(P, { xMin: 0, xMax, yMin: lo, yMax: hi, xLabel: 'sweeps', yLabel: 'e, J' });
  const { ctx, dpr } = P;
  clip(P, A);
  if (Math.abs(state.h) < 1e-12) {
    if (state.mode === 'scan' && state.scan) {
      // пунктирна «сходинка» точних значень для кожної ділянки скану не відтворюється — лише поточна T
    }
    hline(ctx, A, exactU(Math.max(curT(), 1e-6)), COL.ex, [5 * dpr, 4 * dpr]);
  }
  if (state.mode === 'equil' && state.therm > 0) vline(ctx, A, state.therm, COL.dim, [3 * dpr, 3 * dpr]);
  line(ctx, t, e, A.X, A.Y, COL.e, 1.4 * dpr);
  ctx.restore();
}
function drawM() {
  const P = beginPlot($('mGraph'));
  const xMax = Math.max(state.sweeps, 1);
  const mSym = state.inter === 'anti' ? 'mₛ' : 'm';
  const A = axes(P, { xMin: 0, xMax, yMin: -1.05, yMax: 1.05, xLabel: 'sweeps', yLabel: mSym, yTicks: [-1, -0.5, 0, 0.5, 1] });
  const { ctx, dpr } = P;
  clip(P, A);
  if (Math.abs(state.h) < 1e-12) {
    const m0 = exactM(curT());
    hline(ctx, A, m0, COL.ex, [5 * dpr, 4 * dpr]); hline(ctx, A, -m0, COL.ex, [5 * dpr, 4 * dpr]);
  }
  if (state.mode === 'equil' && state.therm > 0) vline(ctx, A, state.therm, COL.dim, [3 * dpr, 3 * dpr]);
  line(ctx, state.tH, state.mH, A.X, A.Y, COL.m, 1.4 * dpr);
  ctx.restore();
}

/* ============================================================
   vi. P(m)
   ============================================================ */
function drawHist() {
  const P = beginPlot($('hGraph'));
  const { ctx, dpr } = P;
  const H = state.hist, tot = state.histCount;
  const bw = 2 / HIST_BINS;
  if (state.histView === 'P') {
    let mx = 0; for (let i = 0; i < HIST_BINS; i++) mx = Math.max(mx, H[i] / Math.max(tot, 1) / bw);
    const mS = state.inter === 'anti' ? 'mₛ' : 'm';
    const A = axes(P, { xMin: -1, xMax: 1, yMin: 0, yMax: Math.max(mx * 1.1, 0.5), xLabel: mS, yLabel: 'P(' + mS + ')' });
    clip(P, A);
    ctx.fillStyle = 'rgba(0,102,204,0.55)';
    for (let i = 0; i < HIST_BINS; i++) {
      if (!H[i]) continue;
      const p = H[i] / tot / bw, x0 = A.X(-1 + i * bw), x1 = A.X(-1 + (i + 1) * bw);
      ctx.fillRect(x0 + 0.5, A.Y(p), Math.max(1, x1 - x0 - 1), A.Y(0) - A.Y(p));
    }
    if (Math.abs(state.h) < 1e-12) { const m0 = exactM(curT()); for (const s of [-1, 1]) vline(ctx, A, s * m0, COL.ex, [5 * dpr, 4 * dpr], 0.9); }
    ctx.restore();
    note(P, A, tot ? `${tot} вимірювань` : 'розподіл накопичується після термалізації');
  } else {
    const xs = [], ys = [];
    for (let i = 0; i < HIST_BINS; i++) {
      if (H[i] > 0) { xs.push(-1 + (i + 0.5) * bw); ys.push(-Math.log(H[i] / tot / bw) / state.N); }
      else if (ys.length && Number.isFinite(ys[ys.length - 1])) { xs.push(-1 + (i + 0.5) * bw); ys.push(NaN); } // розрив: тут даних немає
    }
    const finiteYs = ys.filter(Number.isFinite); // NaN — розриви лінії, у масштаб осі не входять
    let lo = Math.min(0, ...finiteYs), hi = Math.max(0.001, ...finiteYs);
    const pad = (hi - lo) * 0.1 || 0.001;
    const A = axes(P, { xMin: -1, xMax: 1, yMin: lo - pad, yMax: hi + pad, xLabel: state.inter === 'anti' ? 'mₛ' : 'm', yLabel: '−ln P / N', pL: 58 });
    clip(P, A);
    line(ctx, xs, ys, A.X, A.Y, COL.m, 2 * dpr);
    for (let i = 0; i < xs.length; i++) if (Number.isFinite(ys[i])) dot(ctx, A.X(xs[i]), A.Y(ys[i]), 2 * dpr, COL.m);
    ctx.restore();
    note(P, A, 'ефективна вільна енергія f(m)/k_BT на спін');
  }
}

/* ============================================================
   vii. G(r)
   ============================================================ */
function drawG() {
  const P = beginPlot($('gGraph'));
  const { ctx, dpr } = P;
  const R = state.gAcc.length - 1;
  const S = state.samples;
  let mAbs = 0;
  if (S && S.n) mAbs = Math.abs(state.h) < 1e-12 ? S.absSum / S.n : S.sum / S.n;
  const rs = [], gs = [];
  if (state.gCount > 0) {
    for (let r = 1; r <= R; r++) {
      const g = state.gAcc[r] / (state.gCount * 2 * state.N) - mAbs * mAbs;
      rs.push(r); gs.push(g);
    }
  }
  const pos = gs.filter(v => v > 0);
  const yMin = Math.max(1e-4, pos.length ? Math.min(...pos) * 0.7 : 1e-3), yMax = 1.2;
  const A = axes(P, { xMin: 0, xMax: Math.max(R, 2), yMin, yMax, xLabel: 'r', yLabel: state.inter === 'anti' ? 'Gₛ(r)' : 'G(r)', logY: true, pL: 58 });
  clip(P, A);
  const T = curT();
  if (Math.abs(state.h) < 1e-12 && T > TC && gs.length && gs[0] > 0) {
    const xi = exactXi(T);
    const xs = [], ys = [];
    for (let r = 1; r <= R; r += 0.25) { xs.push(r); ys.push(gs[0] * Math.exp(-(r - 1) / xi)); }
    line(ctx, xs, ys, A.X, A.Y, COL.ex, 1.6 * dpr, [5 * dpr, 4 * dpr]);
  }
  line(ctx, rs, gs.map(v => v > 0 ? v : NaN), A.X, A.Y, COL.m, 1.6 * dpr);
  for (let i = 0; i < rs.length; i++) if (gs[i] > 0) dot(ctx, A.X(rs[i]), A.Y(gs[i]), 2.2 * dpr, COL.m);
  ctx.restore();
  note(P, A, state.gCount ? `усереднено ${state.gCount} конфігурацій` : (state.mode === 'quench' ? 'лише в рівноважних режимах' : 'накопичується після термалізації'));
}

/* ============================================================
   viii. СКАН
   ============================================================ */
function drawScan() {
  const P = beginPlot($('scanGraph'));
  const { ctx, dpr } = P;
  const v = state.scanView;
  const allPts = state.series.flatMap(s => s.pts);
  let tLo = Math.min(state.T1, state.T2, ...allPts.map(p => p.T));
  let tHi = Math.max(state.T1, state.T2, ...allPts.map(p => p.T));
  const tPad = Math.max(0.05, (tHi - tLo) * 0.06);
  tLo = Math.max(0.05, tLo - tPad); tHi += tPad;
  const ex = [];
  for (let i = 0; i <= 400; i++) ex.push(tLo + (tHi - tLo) * i / 400);
  let yMin = 0, yMax = 1.05, yLabel = '⟨|m|⟩', exY = null;
  const key = { m: 'm', e: 'e', c: 'c', chi: 'chi', U: 'U' }[v];
  if (v === 'm') { exY = ex.map(exactM); }
  if (v === 'e') { yMin = -2.05; yMax = 0; yLabel = '⟨e⟩, J'; exY = ex.map(exactU); }
  if (v === 'c') { exY = ex.map(t => Math.abs(t - TC) < 2e-3 ? NaN : exactC(t)); yLabel = 'c / k_B'; yMax = Math.max(2.5, ...allPts.map(p => p.c + p.err.c)) * 1.05; }
  if (v === 'chi') {
    yLabel = 'χ';
    yMax = Math.max(1, ...allPts.map(p => p.chi + p.err.chi),
      ...allPts.filter(p => p.T > TC + 0.15 && Number.isFinite(p.chi2)).map(p => p.chi2 + (p.err.chi2 || 0))) * 1.1;
  }
  if (v === 'U') { yLabel = 'U₄'; yMin = -0.05; yMax = 0.72; }
  const A = axes(P, { xMin: tLo, xMax: tHi, yMin, yMax, xLabel: 'T, J/k_B', yLabel, pL: 56 });
  clip(P, A);
  vline(ctx, A, TC, COL.ex, [4 * dpr, 4 * dpr], 0.7);
  if (v === 'm') line(ctx, ex, ex.map(mfM), A.X, A.Y, COL.mf, 1.4 * dpr, [2 * dpr, 3 * dpr]);
  if (v === 'U') { hline(ctx, A, 2 / 3, COL.dim, [2 * dpr, 3 * dpr], 0.6); hline(ctx, A, 0.6107, COL.ex, [2 * dpr, 3 * dpr], 0.6); }
  if (exY) line(ctx, ex, exY, A.X, A.Y, COL.ex, 1.8 * dpr, [6 * dpr, 4 * dpr]);
  if (v === 'chi') {
    // χ = N⟨m²⟩/T у парамагнітній фазі (де ⟨m⟩ = 0 точно) — порожні кружки
    for (const s of state.series) {
      const pts = s.pts.filter(p => p.T > TC && Number.isFinite(p.chi2)).sort((a, b) => a.T - b.T);
      line(ctx, pts.map(p => p.T), pts.map(p => p.chi2), A.X, A.Y, s.color, 1 * dpr, [4 * dpr, 3 * dpr]);
      for (const p of pts) dot(ctx, A.X(p.T), A.Y(p.chi2), 3 * dpr, '#fff', s.color, 1.3 * dpr);
    }
  }
  for (const s of state.series) {
    const pts = s.pts.slice().sort((a, b) => a.T - b.T);
    line(ctx, pts.map(p => p.T), pts.map(p => p[key]), A.X, A.Y, s.color, 1.2 * dpr);
    for (const p of pts) {
      const x = A.X(p.T), y = A.Y(p[key]), e = p.err[key] || 0;
      ctx.strokeStyle = s.color; ctx.lineWidth = 1.2 * dpr;
      ctx.beginPath(); ctx.moveTo(x, A.Y(p[key] - e)); ctx.lineTo(x, A.Y(p[key] + e)); ctx.stroke();
      dot(ctx, x, y, 3 * dpr, s.color, '#fff', 1 * dpr);
    }
  }
  if (state.mode === 'scan' && state.scan && !state.scan.done) vline(ctx, A, state.scan.T, cssv('--text'), [2 * dpr, 2 * dpr], 0.35);
  ctx.restore();
  ctx.fillStyle = COL.ex; ctx.font = `italic ${11 * dpr}px Newsreader,Georgia,serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText('T꜀ = 2.269', A.X(TC) + 4 * dpr, A.pT + 4 * dpr);
  // легенда серій
  $('seriesLegend').innerHTML = state.series.map(s =>
    `<span><span class="sw" style="background:${s.color}"></span>L = ${s.L}${s.algo === 'wolff' ? ' · W' : s.algo === 'heatbath' ? ' · G' : ' · M'}${s.inter === 'anti' ? ' · АФМ' : ''}${Math.abs(s.h) > 1e-12 ? ' · h=' + s.h : ''}</span>`).join('');
  const cap = {
    m: 'Точки з похибками — симуляція; зелений пунктир — точна m₀(T) Янга (L → ∞); сірий пунктир — середнє поле m = tanh(4m/T) з T<sub>c</sub><sup>MF</sup> = 4. Вище T<sub>c</sub> скінченна система має ⟨|m|⟩ ~ L<sup>−1</sup>·√χ ≠ 0.',
    e: 'Середня енергія на спін; зелений пунктир — точний результат Онзагера. Енергія неперервна при T<sub>c</sub> і має там найбільший нахил.',
    c: 'Теплоємність з флуктуацій енергії; зелений пунктир — точна c(T) з логарифмічною особливістю. Висота піку скінченної системи росте як ln L.',
    chi: 'Заповнені точки — χ′ = N(⟨m²⟩ − ⟨|m|⟩²)/T: зручна для пошуку піку, який росте як L<sup>7/4</sup> і зміщується до T<sub>c</sub> як 1/L. Порожні кружки при T &gt; T<sub>c</sub> — повна сприйнятливість χ = N⟨m²⟩/T: у парамагнітній фазі ⟨m⟩ = 0, і саме вона є термодинамічною χ (χ′ занижує її приблизно в 1/(1 − 2/π) ≈ 2.75 раза).',
    U: 'Кумулянт Біндера: 2/3 у впорядкованій фазі, 0 у безладній. Криві різних L перетинаються біля T<sub>c</sub> при U* ≈ 0.611 (зелений пунктир).'
  }[v];
  $('scanCaption').innerHTML = (state.series.length ? '' : 'Оберіть режим «Скан по T» і натисніть «Старт». ') + cap + ' Зелені пунктирні криві — точні результати для h = 0.';
}

/* ============================================================
   ix. КОАРСЕНІНГ
   ============================================================ */
function drawKin() {
  const P = beginPlot($('kGraph'));
  const { ctx, dpr } = P;
  const t = state.qT, l = state.qEll;
  const tMax = Math.max(100, ...(t.length ? [t[t.length - 1] * 1.5] : [100]));
  const lMax = Math.max(state.L, 10);
  const A = axes(P, { xMin: 1, xMax: tMax, yMin: 0.5, yMax: lMax, xLabel: 't, sweeps', yLabel: 'ℓ', logX: true, logY: true });
  clip(P, A);
  hline(ctx, A, state.L / 8, COL.dim, [2 * dpr, 3 * dpr], 0.6);
  vline(ctx, A, 10, COL.dim, [2 * dpr, 3 * dpr], 0.5);
  // орієнтир t^{1/2}
  if (l.length) {
    const i0 = Math.min(l.length - 1, Math.max(0, t.findIndex(v => v >= 10)));
    const c0 = l[i0] / Math.sqrt(t[i0]);
    const xs = [1, tMax], ys = xs.map(x => c0 * Math.sqrt(x));
    line(ctx, xs, ys, A.X, A.Y, COL.dim, 1 * dpr, [1 * dpr, 3 * dpr]);
  }
  ctx.fillStyle = 'rgba(124,95,184,0.35)';
  const step = Math.max(1, Math.floor(t.length / 3000));
  for (let i = 0; i < t.length; i += step) dot(ctx, A.X(t[i]), A.Y(l[i]), 1.5 * dpr, 'rgba(124,95,184,0.35)');
  const f = state.quenchFit;
  if (f && f.pts) for (const [x, y] of f.pts) dot(ctx, A.X(10 ** x), A.Y(10 ** y), 3 * dpr, COL.ell, '#fff', 1 * dpr);
  if (f && !f.insufficient) {
    const xs = [f.tMin, f.tMax], ys = xs.map(x => 10 ** (f.icpt + f.slope * Math.log10(x)));
    line(ctx, xs, ys, A.X, A.Y, COL.fit, 2 * dpr, [6 * dpr, 4 * dpr]);
  }
  ctx.restore();
  note(P, A, 'пунктир — ℓ = L/8 і t = 10 (межі фіту); точкова лінія — нахил 1/2');
}

function updateKinPanel() {
  const f = state.quenchFit;
  if (state.mode !== 'quench') { $('kin_n').textContent = '—'; $('kin_status').textContent = 'запустіть режим «Загартування»'; $('kin_status').className = 'kin-fit-status'; return; }
  if (!f || f.insufficient) {
    $('kin_n').textContent = '—'; $('kin_status').textContent = 'замало точок для фіту'; $('kin_status').className = 'kin-fit-status';
    $('kin_pts').textContent = f ? f.pts.length : 0; $('kin_win').textContent = '—'; return;
  }
  $('kin_n').innerHTML = `${f.slope.toFixed(3)}<span style="font-size:15px;color:var(--text-mute)"> ± ${f.se.toFixed(3)}</span>`;
  const dev = Math.abs(f.slope - 0.5);
  const st = $('kin_status');
  st.textContent = dev < 0.05 ? 'узгоджується з n = 1/2' : dev < 0.12 ? 'близько до 1/2 (перехідний режим?)' : 'відхиляється від 1/2';
  st.className = 'kin-fit-status ' + (dev < 0.05 ? 'ok' : dev < 0.12 ? 'warn' : 'bad');
  $('kin_pts').textContent = f.pts.length;
  $('kin_win').textContent = `${Math.round(f.tMin)} – ${Math.round(f.tMax)} sweeps`;
}

/* ============================================================
   ОНОВЛЕННЯ
   ============================================================ */
function updateAll(force) {
  if (state.mode === 'quench') state.quenchFit = fitQuench();
  updateStats(force);
  updateKinPanel();
  drawLattice(); drawE(); drawM(); drawHist(); drawG(); drawScan(); drawKin();
}

function updateStatusPill() {
  $('statusPill').classList.toggle('running', state.running);
  $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE';
}

/* ============================================================
   ЦИКЛ
   ============================================================ */
function loop() {
  requestAnimationFrame(loop);
  if (state.running) {
    sweepAcc += SPEEDS[state.speedIdx] * BASE_SWEEPS;
    const target = Math.floor(sweepAcc); sweepAcc -= target;
    const t0 = performance.now();
    for (let k = 0; k < target; k++) {
      if (state.mode === 'equil') equilStep();
      else if (state.mode === 'scan') { scanStep(); if (!state.running) break; }
      else quenchStep();
      if (performance.now() - t0 > 25) { sweepAcc = 0; break; }
    }
    updateAll(false);
  } else if (state.needsRedraw) {
    updateAll(true); state.needsRedraw = false;
  }
}

/* ============================================================
   ДОКУМЕНТАЦІЯ
   ============================================================ */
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
  if (id === 'docs') { renderDocsFormulas(); window.scrollTo({ top: 0, behavior: 'instant' }); }
  else state.needsRedraw = true;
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
  links.forEach(a => a.addEventListener('click', e => { e.preventDefault(); const t = document.querySelector(a.getAttribute('href')); if (t) t.scrollIntoView({ behavior: 'smooth', block: 'start' }); }));
  onScroll();
}

/* ============================================================
   ЕКСПОРТ
   ============================================================ */
function download(href, name) { const a = document.createElement('a'); a.download = name; a.href = href; a.click(); }
function exportCSV() {
  let text;
  if (state.mode === 'scan' || (state.series.length && state.mode !== 'equil' && state.mode !== 'quench')) {
    const rows = [];
    for (const s of state.series) for (const p of s.pts)
      rows.push([s.L, s.algo, s.inter || 'ferro', s.h, s.neq ?? '', s.nmeas ?? '', p.T, p.e, p.err.e, p.m, p.err.m, p.c, p.err.c, p.chi, p.err.chi, p.chi2, p.err.chi2, p.U, p.err.U, p.tau, exactU(p.T), exactM(p.T), exactC(p.T)].join(','));
    text = '# Ising 2D scan, J = kB = 1; для inter=anti колонка m — шахова намагніченість m_s; при h!=0 chi_prime — звичайна зв\'язна χ (chi_full її дублює)\nL,algo,inter,h,n_eq,n_meas,T,e,de,m,dm,c,dc,chi_prime,dchi_prime,chi_full,dchi_full,U4,dU4,tau_int,u_exact,m_exact,c_exact\n' + rows.join('\n');
  } else if (state.mode === 'quench') {
    text = `# Ising 2D quench, L=${state.L}, T=${state.T}, h=${state.h}, algo=${state.algo}, inter=${state.inter}\nt_sweeps,ell\n` + state.qT.map((t, i) => `${t},${state.qEll[i]}`).join('\n');
  } else {
    const S = state.samples, rows = [];
    for (let i = 0; i < S.n; i++) rows.push(`${state.therm + i + 1},${S.e[i]},${S.m[i]}`);
    text = `# Ising 2D equilibrium, L=${state.L}, T=${state.T}, h=${state.h}, algo=${state.algo}, inter=${state.inter}, therm=${state.therm}\nsweep,e,${state.inter === 'anti' ? 'm_s' : 'm'}\n` + rows.join('\n');
  }
  const url = URL.createObjectURL(new Blob([text], { type: 'text/csv' }));
  download(url, `ising2d_${state.mode}_L${state.L}.csv`);
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

/* ============================================================
   КЕРУВАННЯ
   ============================================================ */
let modeDD, algoDD, initDD, interDD;
const LOCKABLE = ['L', 'T', 'h', 'therm', 'T1', 'T2', 'dT', 'neq', 'nmeas'];
/* Після «Старт» фізичні параметри і режими заблоковані, щоб експеримент не можна було
   змінити посеред прогону; розблоковує їх лише «Скинути» (пауза — ні). Швидкість показу
   та перемикачі виглядів фізику не чіпають і лишаються доступними. */
function setParamsLocked(locked) {
  state.paramsLocked = locked;
  if (locked) {
    for (const k of LOCKABLE) {
      const sl = $(k + '_slider'), blk = $('blk_' + k);
      if (sl) sl.disabled = true;
      if (blk) blk.classList.add('off');
    }
    for (const d of [modeDD, algoDD, initDD, interDD]) d && d.setDisabled(true);
    const tcbL = $('tcBtn'); if (tcbL) tcbL.disabled = true;
  } else {
    /* Спершу вмикаємо все (refreshControls не керує L — він активний у всіх режимах),
       а тоді режим сам вимикає свої повзунки, applyInteraction — h при J < 0. */
    for (const k of LOCKABLE) {
      const sl = $(k + '_slider'), blk = $('blk_' + k);
      if (sl) sl.disabled = false;
      if (blk) blk.classList.remove('off');
    }
    for (const d of [modeDD, algoDD, initDD, interDD]) d && d.setDisabled(false);
    const tcbU = $('tcBtn'); if (tcbU) tcbU.disabled = false;
    refreshControls();
  }
}
function refreshControls() {
  const m = state.mode;
  const on = {
    T: m !== 'scan', h: true, therm: m === 'equil',
    T1: m === 'scan', T2: m === 'scan', dT: m === 'scan', neq: m === 'scan', nmeas: m === 'scan'
  };
  for (const [k, v] of Object.entries(on)) { $(k + '_slider').disabled = !v; $('blk_' + k).classList.toggle('off', !v); }
  initDD && initDD.setDisabled(m === 'quench');
  applyInteraction(); // блокування h при J < 0 діє в усіх режимах і після кожного перемикання
}
function softReset() { state.running = false; updateStatusPill(); setParamsLocked(false); doReset(); }

function leaveClusterView(def) {
  if (state.latView !== 'cluster') return;
  state.latView = def;
  document.querySelectorAll('#latToggle button').forEach(x => x.classList.toggle('active', x.dataset.view === def));
  state.needsRedraw = true;
}
function mountDropdowns() {
  modeDD = buildCustomDropdown({ options: MODE_OPTIONS, value: state.mode, onChange: v => {
    state.mode = v;
    if (v === 'quench' && state.algo === 'wolff') { state.algo = 'metropolis'; algoDD.setValue('metropolis'); }
    if (v === 'quench') leaveClusterView('spins');
    if (v === 'scan' && state.algo !== 'wolff') { state.algo = 'wolff'; algoDD.setValue('wolff'); }
    refreshControls(); softReset();
  }});
  $('modeMount').appendChild(modeDD.element);
  algoDD = buildCustomDropdown({ options: ALGO_OPTIONS, value: state.algo, onChange: v => {
    if (v === 'wolff' && state.mode === 'quench') { algoDD.setValue(state.algo); return; }
    state.algo = v;
    if (v !== 'wolff') leaveClusterView('spins');
    if (state.mode === 'equil') { state.sweeps = 0; state.tH = []; state.eH = []; state.mH = []; state.histStride = 1; resetStats(); state.needsRedraw = true; }
    else softReset(); // інша динаміка — інший експеримент: загартування чи скан наново
  }});
  $('algoMount').appendChild(algoDD.element);
  initDD = buildCustomDropdown({ options: INIT_OPTIONS, value: state.init, onChange: v => { state.init = v; if (!state.running) doReset(); } });
  interDD = buildCustomDropdown({ options: INTER_OPTIONS, value: state.inter, onChange: v => {
    state.inter = v; applyInteraction(); state.needsRedraw = true; restartMeasurement();
  } });
  applyInteraction();
  $('initMount').appendChild(initDD.element);
  $('interMount').appendChild(interDD.element);
}

function restartMeasurement() {
  // Зміна T або h: у рівновазі конфігурація зберігається, статистика і термалізація — наново.
  // У загартуванні та скані експеримент перезапускається повністю, щоб один ряд даних
  // не змішував різні температури, поля чи динаміки.
  if (state.mode === 'equil') {
    recompute();
    state.sweeps = 0; state.tH = []; state.eH = []; state.mH = []; state.histStride = 1; resetStats(); pushHistory();
    state.needsRedraw = true;
  } else {
    softReset();
  }
}

function bindUI() {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b => b.addEventListener('click', () => switchPage(b.dataset.page)));
  $('startBtn').addEventListener('click', () => {
    if (state.mode === 'scan' && state.scan && state.scan.done) doReset();
    state.running = true; updateStatusPill();
    setParamsLocked(true); // параметри заблоковано до «Скинути»
  });
  $('pauseBtn').addEventListener('click', () => { state.running = false; state.needsRedraw = true; updateStatusPill(); });
  $('resetBtn').addEventListener('click', softReset);
  $('csvBtn').addEventListener('click', exportCSV);
  /* Крок повзунка 0.01 не дає виставити точне T_c = 2.269185…;
     кнопка пише точне значення в state.T (повзунок стає поруч). */
  $('tcBtn').addEventListener('click', () => {
    if (state.paramsLocked || state.mode === 'scan') return;
    state.T = TC; $('T_slider').value = TC;
    $('T_val').textContent = TC.toFixed(4) + ' · T/T꜀ = 1.00';
    restartMeasurement();
  });
  $('clearScanBtn').addEventListener('click', () => {
    const cur = state.mode === 'scan' && state.scan && !state.scan.done ? state.series[state.series.length - 1] : null;
    state.series = cur ? [cur] : []; state.needsRedraw = true;
  });
  const toggles = [['latToggle', 'latView'], ['histToggle', 'histView'], ['scanToggle', 'scanView']];
  for (const [id, key] of toggles) document.querySelectorAll(`#${id} button`).forEach(b => b.addEventListener('click', () => {
    if (id === 'latToggle' && b.dataset.view === 'cluster' && (state.algo !== 'wolff' || state.mode === 'quench')) {
      if (window.labToast) labToast(b, 'Кластери будуються лише алгоритмом Вольффа');
      return;
    }
    document.querySelectorAll(`#${id} button`).forEach(x => x.classList.toggle('active', x === b));
    state[key] = b.dataset.view; state.needsRedraw = true; if (!state.running) updateAll(true);
  }));
  const pngs = { pngLatBtn: 'latCanvas', pngEBtn: 'eGraph', pngMBtn: 'mGraph', pngHBtn: 'hGraph', pngGBtn: 'gGraph', pngScanBtn: 'scanGraph', pngKBtn: 'kGraph' };
  for (const [b, c] of Object.entries(pngs)) $(b).addEventListener('click', () => {
    const cv = $(c);
    const url = window.labExportShot ? labExportShot(cv, () => updateAll(true)) : cv.toDataURL();
    download(url, `ising2d_${c}_L${state.L}.png`);
  });

  const sliders = [
    ['T', v => (+v).toFixed(2) + ' · T/T꜀ = ' + (+v / TC).toFixed(2), v => { state.T = +v; restartMeasurement(); }],
    ['h', v => (+v).toFixed(3), v => { state.h = +v; restartMeasurement(); }],
    ['therm', v => v, v => { state.therm = +v; if (state.mode === 'equil') restartMeasurement(); else state.needsRedraw = true; }],
    ['speed', v => SPEEDS[+v] + '×', v => { state.speedIdx = +v; sweepAcc = 0; }],
    ['T1', v => (+v).toFixed(2), v => { state.T1 = +v; }],
    ['T2', v => (+v).toFixed(2), v => { state.T2 = +v; }],
    ['dT', v => (+v).toFixed(2), v => { state.dT = +v; }],
    ['neq', v => v, v => { state.neq = +v; }],
    ['nmeas', v => v, v => { state.nmeas = +v; }]
  ];
  for (const [k, fmt, set] of sliders) $(k + '_slider').addEventListener('input', () => { const v = $(k + '_slider').value; $(k + '_val').textContent = fmt(v); set(v); });
  $('L_slider').addEventListener('input', () => { $('L_val').textContent = $('L_slider').value; });
  $('L_slider').addEventListener('change', () => { state.L = +$('L_slider').value; softReset(); });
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
