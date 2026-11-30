'use strict';
/* ============================================================
   ДВИГУН МОДЕЛІ 1.4 · 3D ІЗІНГ НА ПРОСТІЙ КУБІЧНІЙ ҐРАТЦІ
   ============================================================ */
let rs0, rs1, rs2, rs3;
function seedRNG(seed) {
  let z = seed >>> 0;
  const sm = () => { z = (z + 0x9E3779B9) >>> 0; let t = z;
    t = Math.imul(t ^ (t >>> 16), 0x85EBCA6B); t = Math.imul(t ^ (t >>> 13), 0xC2B2AE35); return (t ^ (t >>> 16)) >>> 0; };
  rs0 = sm(); rs1 = sm(); rs2 = sm(); rs3 = sm();
}
function rnd() {
  const a = Math.imul(rs1, 5);
  const r = Math.imul((a << 7) | (a >>> 25), 9) >>> 0;
  const t = rs1 << 9;
  rs2 ^= rs0; rs3 ^= rs1; rs1 ^= rs2; rs0 ^= rs3; rs2 ^= t;
  rs3 = (rs3 << 11) | (rs3 >>> 21);
  return r / 4294967296;
}
seedRNG((Date.now() ^ (Math.random() * 0x7fffffff)) >>> 0);

/* ---------- Довідкові величини 3D Ізінга (J = k_B = 1) ---------- */
const KC3 = 0.221654626;               // Ferrenberg, Xu, Landau (2018): 0.221654626(5)
const TC3 = 1 / KC3;                   // ≈ 4.511524
const EXPO = { nu: 0.629971, eta: 0.036298, beta: 0.326419, gamma: 1.237075, alpha: 0.110087, delta: 4.78984, omega: 0.8297 };
const U4_STAR = 0.46548;               // універсальне значення кумулянта Біндера, тор
const XIL_STAR = 0.6431;               // універсальне ξ₂/L, тор
const E_CRIT = -0.99063;               // енергія на вузол при T_c
// Низькотемпературний ряд, u = e^{-4K}: m = 1 − 2u³ − 12u⁵ + 14u⁶ …, e = −3 + 12u³ + 60u⁵ …
function lowT_m(T) { const u = Math.exp(-4 / T); return 1 - 2 * u ** 3 - 12 * u ** 5; }
function lowT_e(T) { const u = Math.exp(-4 / T); return -3 + 12 * u ** 3 + 60 * u ** 5; }
// Високотемпературний ряд, v = tanh K
const CHI_SERIES = [1, 6, 30, 150, 726, 3510, 16710, 79494, 375174];
function highT_chiT(T) { const v = Math.tanh(1 / T); let s = 0, p = 1; for (const c of CHI_SERIES) { s += c * p; p *= v; } return s; }  // = T·χ
function highT_e(T) { const v = Math.tanh(1 / T); return -(3 * v + (1 - v * v) * (12 * v ** 3 + 132 * v ** 5)); }
function mfM3(T) {                                 // додатний корінь m = tanh(6m/T); ітерація біля T = 6 збігається надто повільно
  if (T >= 6) return 0;
  let lo = 1e-12, hi = 1;
  for (let i = 0; i < 80; i++) {
    const mid = 0.5 * (lo + hi);
    if (Math.tanh(6 * mid / T) - mid > 0) lo = mid; else hi = mid;
  }
  return 0.5 * (lo + hi);
}

class Ising3D {
  init(L, kind) {
    this.L = L; const N = L * L * L; this.N = N;
    this.s = new Int8Array(N);
    this.nb = new Int32Array(6 * N);
    const L2 = L * L;
    for (let z = 0; z < L; z++) for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      const i = z * L2 + y * L + x, o = 6 * i;
      this.nb[o] = z * L2 + y * L + (x + 1) % L;
      this.nb[o + 1] = z * L2 + y * L + (x - 1 + L) % L;
      this.nb[o + 2] = z * L2 + ((y + 1) % L) * L + x;
      this.nb[o + 3] = z * L2 + ((y - 1 + L) % L) * L + x;
      this.nb[o + 4] = ((z + 1) % L) * L2 + y * L + x;
      this.nb[o + 5] = ((z - 1 + L) % L) * L2 + y * L + x;
    }
    for (let i = 0; i < N; i++) this.s[i] = kind === 'up' ? 1 : (rnd() < 0.5 ? 1 : -1);
    this.mark = new Int32Array(N); this.gen = 0; this.lastGen = -1; this.bestCluster = null;
    this.queue = new Int32Array(N);
    // таблиці для S(k_min): cos/sin(2πx/L)
    this.cs = new Float64Array(L); this.sn = new Float64Array(L);
    for (let x = 0; x < L; x++) { this.cs[x] = Math.cos(2 * Math.PI * x / L); this.sn[x] = Math.sin(2 * Math.PI * x / L); }
    this.h = 0; this.T = 4;
    this.wolffNc = null; this.clusterSum = 0; this.clusterCnt = 0; this.acc = 0; this.att = 0;
    this.recompute();
  }
  recompute() {
    const s = this.s, nb = this.nb, N = this.N; let M = 0, B = 0;
    for (let i = 0; i < N; i++) { const si = s[i]; M += si; B += si * (s[nb[6 * i]] + s[nb[6 * i + 2]] + s[nb[6 * i + 4]]); }
    this.M = M; this.E = -B - this.h * M;
  }
  sweepLocal(heatbath) {
    const s = this.s, nb = this.nb, N = this.N, T = Math.max(this.T, 1e-9), h = this.h;
    const tab = new Float64Array(14);             // індекс: (s>0?7:0) + (Σnb+6)/2
    for (let a = 0; a < 2; a++) for (let k = 0; k < 7; k++) {
      const si = a ? 1 : -1, dE = 2 * si * (2 * k - 6 + h);
      tab[a * 7 + k] = heatbath ? 1 / (1 + Math.exp(dE / T)) : (dE <= 0 ? 1 : Math.exp(-dE / T));
    }
    let M = this.M, E = this.E, acc = 0;
    for (let n = 0; n < N; n++) {
      const i = (rnd() * N) | 0, si = s[i], o = 6 * i;
      const sum = s[nb[o]] + s[nb[o + 1]] + s[nb[o + 2]] + s[nb[o + 3]] + s[nb[o + 4]] + s[nb[o + 5]];
      const p = tab[(si > 0 ? 7 : 0) + ((sum + 6) >> 1)];
      if (p >= 1 || rnd() < p) { s[i] = -si; M -= 2 * si; E += 2 * si * (sum + h); acc++; }
    }
    this.M = M; this.E = E; this.acc += acc; this.att += N;
  }
  // Вольфф: під час вимірювань — ФІКСОВАНА кількість кластерів на sweep (див. модель 1.2)
  sweepWolff() {
    const s = this.s, nb = this.nb, N = this.N, T = Math.max(this.T, 1e-9), h = this.h;
    const pAdd = 1 - Math.exp(-2 / T), mark = this.mark, q = this.queue, nc = this.wolffNc;
    let flipped = 0, done = 0, best = 0;
    while (nc ? done < nc : flipped < N) {
      done++;
      const g = ++this.gen, seed = (rnd() * N) | 0, s0 = s[seed];
      let head = 0, size = 0; q[size++] = seed; mark[seed] = g;
      while (head < size) {
        const i = q[head++], o = 6 * i;
        for (let d = 0; d < 6; d++) { const j = nb[o + d]; if (mark[j] !== g && s[j] === s0 && rnd() < pAdd) { mark[j] = g; q[size++] = j; } }
      }
      let accept = true;
      if (h !== 0) { const dEf = 2 * h * s0 * size; accept = dEf <= 0 || rnd() < Math.exp(-dEf / T); }
      if (accept) {
        for (let k = 0; k < size; k++) s[q[k]] = -s0; this.M -= 2 * s0 * size; this.lastGen = g;
        // для візуалізації зберігаємо НАЙБІЛЬШИЙ кластер цього sweep (останній часто складається з 1–2 спінів)
        if (size > best) { best = size; this.bestCluster = q.slice(0, size); }
      }
      this.clusterSum += size; this.clusterCnt++; flipped += size;
      if (this.gen > 2e9) { mark.fill(0); this.gen = 0; this.lastGen = -1; }
    }
    this.recompute();
  }
  freezeWolff() { if (this.wolffNc === null && this.clusterCnt > 0) this.wolffNc = Math.max(1, Math.round(this.N * this.clusterCnt / this.clusterSum)); }
  sweep(algo) { if (algo === 'wolff') this.sweepWolff(); else this.sweepLocal(algo === 'heatbath'); }
  // S(k_min) = (1/N)|Σ s e^{ik·x}|², усереднено по трьох осях, k = 2π/L
  skMin() {
    const L = this.L, L2 = L * L, s = this.s, cs = this.cs, sn = this.sn;
    let axr = 0, axi = 0, ayr = 0, ayi = 0, azr = 0, azi = 0;
    for (let z = 0; z < L; z++) for (let y = 0; y < L; y++) {
      const o = z * L2 + y * L; let rs = 0;
      for (let x = 0; x < L; x++) { const v = s[o + x]; axr += v * cs[x]; axi += v * sn[x]; rs += v; }
      ayr += rs * cs[y]; ayi += rs * sn[y]; azr += rs * cs[z]; azi += rs * sn[z];
    }
    return (axr * axr + axi * axi + ayr * ayr + ayi * ayi + azr * azr + azi * azi) / (3 * this.N);
  }
  // G(r) уздовж трьох осей, r = 1…R
  corrAccum(acc, R) {
    const L = this.L, L2 = L * L, s = this.s;
    for (let z = 0; z < L; z++) for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      const i = z * L2 + y * L + x, si = s[i];
      for (let r = 1; r <= R; r++)
        acc[r] += si * (s[z * L2 + y * L + (x + r) % L] + s[z * L2 + ((y + r) % L) * L + x] + s[((z + r) % L) * L2 + y * L + x]);
    }
  }
}
if (typeof module !== 'undefined') module.exports = { Ising3D, seedRNG, rnd, TC3, KC3, EXPO, U4_STAR, XIL_STAR, E_CRIT, lowT_m, lowT_e, highT_chiT, highT_e, mfM3 };

/* ============================================================
   DROPDOWN — дані
   ============================================================ */
const MODE_OPTIONS = [
  { value: 'equil', label: 'Рівновага',
    description: 'Сталі T і h. Після термалізації кожен sweep дає вимірювання для ⟨e⟩, ⟨|m|⟩, c, χ, U₄ і ξ₂/L з похибками jackknife, для P(m) і G(r). Точного розв\'язку в 3D немає: порівняння — з рядами та високоточними літературними значеннями.' },
  { value: 'scan', label: 'Скан по T',
    description: 'Серія температур від T_поч до T_кін. Для кожного L — окрема крива; перетини U₄(T) і ξ₂/L(T) різних розмірів локалізують T_c ≈ 4.5115.' },
  { value: 'fss', label: 'Скінченний скейлінг',
    description: 'При фіксованій T (типово T_c) послідовно моделюються L = 8, 12, 16, … до L_max. Залежності χ(L) ∝ L^(γ/ν), ⟨|m|⟩(L) ∝ L^(−β/ν) і e(L) дають критичні показники тривимірного класу Ізінга.' }
];
const ALGO_OPTIONS = [
  { value: 'metropolis', label: 'Метрополіс', description: 'Переворот випадкового спіна з імовірністю min(1, e^(−ΔE/T)); у 3D ΔE ∈ {−12, …, +12}J. Поблизу T_c сильне критичне сповільнення, z ≈ 2.02.' },
  { value: 'heatbath', label: 'Глаубер (теплова ванна)', description: 'Імовірність перевороту 1/(1 + e^(ΔE/T)). Та сама універсальна фізика, що й у Метрополіса.' },
  { value: 'wolff', label: 'Вольфф (кластери)', description: 'Кластер однакових спінів з імовірністю приєднання 1 − e^(−2J/T) перевертається цілком. Критичне сповільнення майже відсутнє. Обов\'язковий вибір для скейлінгу біля T_c.' }
];
const INTER_OPTIONS = [
  { value: 'ferro', label: 'Феромагнітна · J > 0',
    description: 'Вигідні однакові сусіди. Нижче T_c виростають суцільні домени, параметр порядку — звичайна намагніченість m.' },
  { value: 'anti', label: 'Антиферомагнітна · J < 0 (шаховий порядок)',
    description: 'Вигідні протилежні сусіди, основний стан — тривимірна шахівниця. Проста кубічна ґратка двочасткова, тож перевертання спінів однієї підґратки точно переводить цю задачу у феромагнітну: T_c = 4.5115 і всі довідкові значення лишаються чинними, а параметр порядку стає шаховою намагніченістю. Зовнішнє поле вимикається, бо воно цим перетворенням не переноситься.' }
];

const INIT_OPTIONS = [
  { value: 'random', label: 'Хаотичний (T = ∞)', description: 'Кожен спін ±1 з імовірністю ½.' },
  { value: 'up', label: 'Упорядкований (+1)', description: 'Усі спіни +1 — основний стан; швидка термалізація при T < T_c.' }
];
const L_VALUES = [8, 12, 16, 20, 24, 32, 40, 48];

const PARAM_INFO = {
  L: { title: 'L · розмір ґратки', desc: 'Проста кубічна ґратка L×L×L з періодичними межами, N = L³. Кожен спін має z = 6 сусідів.', formula: 'N = L^3', notes: ['L = 48: 110 592 спінів', 'Зміна L перезапускає симуляцію на паузі'] },
  T: { title: 'T · температура', desc: 'Температура в одиницях J/k_B. Для 3D Ізінга точного розв\'язку немає; найкращі МК-оцінки дають K_c = J/k_BT_c = 0.2216546, тобто T_c ≈ 4.5115. Середнє поле дає T_c = z = 6.', formula: 'k_BT_c/J \\approx 4.5115', notes: ['Кнопка «T = T_c» ставить точне значення'] },
  h: { title: 'h · поле', desc: 'Зовнішнє поле в одиницях J. При h ≠ 0 перехід розмивається: ряди на панелях iv–v і в довідкових значеннях зникають, а зелені еталони на скані відповідають h = 0.', formula: '\\mathcal H = -J\\sum s_is_j - h\\sum s_i', notes: [] },
  therm: { title: 'Термалізація', desc: 'Перші sweeps, що відкидаються в режимі рівноваги.', notes: ['Біля T_c з Метрополісом потрібні тисячі sweeps'] },
  speed: { title: 'Швидкість часу', desc: 'Темп показу: 1× — дві розгортки (sweeps) на кадр. За замовчуванням стоїть 0.2×: кадр здебільшого не містить жодної розгортки, тож зміни видно покроково. Для швидкого набору статистики ставте 4× і більше. Обчислення за кадр обмежені ~30 мс, тож для великих L фактичний темп може бути меншим за вибраний.', notes: [] },
  T1: { title: 'T_поч · скан', desc: 'Перша температура скану. Скан згори вниз — повільний відпал.', notes: [] },
  T2: { title: 'T_кін · скан', desc: 'Остання температура скану.', notes: [] },
  dT: { title: 'ΔT · крок', desc: 'Крок скану. Біля T_c для перетину Біндера — 0.02–0.05 у вікні 4.3–4.7.', notes: [] },
  neq: { title: 'n_eq', desc: 'Sweeps термалізації для кожної точки скану або кожного L у скейлінгу.', notes: [] },
  nmeas: { title: 'n_meas', desc: 'Sweeps вимірювання для кожної точки. Похибка ∝ √(2τ_int/n).', notes: ['У скейлінгу для L ≥ 32 кількість вимірювань автоматично зменшується пропорційно (16/L)³, але не нижче 2000'] },
  Lmax: { title: 'L_max · скейлінг', desc: 'Найбільший розмір серії скінченного скейлінгу. Більший L_max — менші поправки до скейлінгу (∝ L^(−ω), ω ≈ 0.83), але довший розрахунок.', notes: ['L_max = 24: ~1 хв', 'L_max = 48: кілька хвилин'] },
  obs_e: { title: 'e · енергія на спін', desc: 'Енергія 𝓗/N поточної конфігурації. Мінімум −3J (усі 3N зв\'язків задоволені).', formula: 'e = -\\frac{J}{N}\\sum_{\\langle ij\\rangle}s_is_j - \\frac{h}{N}\\sum s_i', notes: ['При T_c: e_c = −0.99063'] },
  obs_u: { title: 'Довідкова енергія', desc: 'При T ≤ 2.6 — низькотемпературний ряд (перевертання окремих спінів і пар), при T ≥ 8 — високотемпературний ряд за v = tanh K, біля T_c — значення e_c.', formula: 'e \\approx -3 + 12u^3 + 60u^5,\\; u=e^{-4K}', notes: [] },
  obs_m: { title: 'm · намагніченість', desc: 'Середній спін. У скінченній системі при h = 0 знак зрідка змінюється цілком.', formula: 'm = \\frac1N\\sum s_i', notes: [] },
  obs_m0: { title: 'm₀ · низькотемпературний ряд', desc: 'Перші доданки низькотемпературного розкладу. Показано лише при T ≤ 2.6, де відкинуті члени менші за 10⁻³.', formula: 'm_0 \\approx 1 - 2u^3 - 12u^5', notes: [] },
  obs_G: { title: 'G(r)', desc: 'Кореляційна функція вздовж трьох осей ґратки. При h = 0 віднімається ⟨|m|⟩², а не точно нульове ⟨m⟩² (симетрія скінченної ґратки — див. застереження в документації); при h ≠ 0 — звичайне ⟨m⟩².', formula: 'G(r) = \\langle s_i s_{i+r}\\rangle - \\langle|m|\\rangle^2', notes: [] },
  obs_xi: { title: 'e^(−r/ξ₂)', desc: 'Нахил, що відповідає виміряній кореляційній довжині другого моменту ξ₂ (лише при T > T_c). Чисельник χ₀ = N⟨m²⟩ при h = 0 і зв\'язний N(⟨m²⟩ − ⟨m⟩²) при h ≠ 0.', formula: '\\xi_2 = \\frac{1}{2\\sin(\\pi/L)}\\sqrt{\\frac{\\chi_0}{F}-1}', notes: [] }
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
   СТАН
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const SPEEDS = [0.1, 0.2, 0.4, 0.6, 1, 2, 4, 8, 16, 32];          // множник темпу показу
const BASE_SWEEPS = 2;                              // 1× = 2 sweeps на кадр
let sweepAcc = 0;                                   // накопичувач для темпів < 1 sweep/кадр
const NB = 20, SAMPLE_CAP = 300000, HIST_BINS = 101;
const SERIES_COLORS = ['#0066cc', '#c2410c', '#7c5fb8', '#1d8348', '#b7791f'];
const COL = { e: '#0066cc', m: '#0066cc', ex: '#1d8348', mf: '#86868b', dim: '#86868b', fit: '#b7791f' };

const state = {
  Lidx: 2, T: 4.0, h: 0, therm: 500,
  T1: 6, T2: 3, dT: 0.2, neq: 300, nmeas: 2000, LmaxIdx: 4,
  mode: 'equil', algo: 'metropolis', init: 'random', inter: 'ferro',
  speedIdx: 1, running: false, needsRedraw: true,
  latView: 'cube', histView: 'P', scanView: 'm', fssView: 'chi', cut: 16,
  sim: new Ising3D(), sweeps: 0,
  samples: null, hist: null, histCount: 0, gAcc: null, gCount: 0,
  tH: [], eH: [], mH: [], histStride: 1,
  scan: null, series: [], fss: null,
  statsCache: null, statsFrame: 0
};
const Lcur = () => L_VALUES[state.Lidx];
const curT = () => (state.mode === 'scan' && state.scan) ? state.scan.T : state.T;

function newSamples() { return { e: new Float64Array(4096), m: new Float64Array(4096), F: new Float64Array(4096), n: 0, absSum: 0, sum: 0 }; }
function pushSample(S, e, m, F) {
  if (S.n >= SAMPLE_CAP) return;
  if (S.n === S.e.length) for (const k of ['e', 'm', 'F']) { const a = new Float64Array(S[k].length * 2); a.set(S[k]); S[k] = a; }
  S.e[S.n] = e; S.m[S.n] = m; S.F[S.n] = F; S.n++; S.absSum += Math.abs(m); S.sum += m;
}
function resetStats() {
  const sim = state.sim;
  state.samples = newSamples();
  state.hist = new Float64Array(HIST_BINS); state.histCount = 0;
  state.gAcc = new Float64Array(Math.floor(sim.L / 2) + 1); state.gCount = 0;
  state.statsCache = null;
  sim.acc = 0; sim.att = 0;
  if (!(state.mode !== 'equil' && state.phaseMeas)) { sim.wolffNc = null; sim.clusterSum = 0; sim.clusterCnt = 0; }
}

/* ============================================================
   КРОКИ І ВИМІРЮВАННЯ
   ============================================================ */
function doSweep() { const s = state.sim; s.T = Math.max(curT(), 1e-6); s.h = state.h; s.sweep(state.algo); state.sweeps++; }
function recordSample() {
  const s = state.sim;
  if (state.algo === 'wolff') s.freezeWolff();
  if (state.samples.n >= SAMPLE_CAP) return; // вибірку заповнено: гістограма і G(r) теж зупиняються
  const e = s.E / s.N, m = s.M / s.N;
  pushSample(state.samples, e, m, s.skMin());
  const b = Math.min(HIST_BINS - 1, Math.floor((m + 1) / 2 * HIST_BINS)); state.hist[b]++; state.histCount++;
  if (state.samples.n % 10 === 0 && s.L <= 32) { s.corrAccum(state.gAcc, state.gAcc.length - 1); state.gCount++; }
}
function pushHistory() {
  const s = state.sim;
  if (state.histStride > 1 && state.sweeps % state.histStride !== 0) return;
  state.tH.push(state.sweeps); state.eH.push(s.E / s.N); state.mH.push(s.M / s.N);
  if (state.tH.length > 20000) {
    state.tH = state.tH.filter((_, i) => i % 2 === 0); state.eH = state.eH.filter((_, i) => i % 2 === 0); state.mH = state.mH.filter((_, i) => i % 2 === 0);
    state.histStride *= 2;
  }
}

/* ---------- статистика: блоки + jackknife ---------- */
function computeStats(S, T, N, L, h) {
  const n = S.n; if (n < 2 * NB) return null;
  const b = Math.floor(n / NB), used = b * NB, useAbs = Math.abs(h) < 1e-12;
  const tot = { e: 0, e2: 0, ma: 0, m2: 0, m4: 0, F: 0 }, blk = [];
  let meanMa = 0; for (let i = 0; i < used; i++) meanMa += useAbs ? Math.abs(S.m[i]) : S.m[i]; meanMa /= used;
  let varMa = 0;
  for (let j = 0; j < NB; j++) {
    const q = { e: 0, e2: 0, ma: 0, m2: 0, m4: 0, F: 0 };
    for (let i = j * b; i < (j + 1) * b; i++) {
      const e = S.e[i], m = S.m[i], ma = useAbs ? Math.abs(m) : m, m2 = m * m;
      q.e += e; q.e2 += e * e; q.ma += ma; q.m2 += m2; q.m4 += m2 * m2; q.F += S.F[i];
      varMa += (ma - meanMa) ** 2;
    }
    blk.push(q); for (const k in tot) tot[k] += q[k];
  }
  varMa /= used;
  const sinK = 2 * Math.sin(Math.PI / L);
  const obs = (q, c) => {
    const e = q.e / c, e2 = q.e2 / c, ma = q.ma / c, m2 = q.m2 / c, m4 = q.m4 / c, F = q.F / c;
    const chiFull = N * m2;                                         // χ·T
    /* ξ₂: при h = 0 чисельник — N⟨m²⟩ (означення, сумісне з еталоном (ξ₂/L)*);
       при h ≠ 0 — зв'язний N(⟨m²⟩ − ⟨m⟩²), бо ⟨m⟩ ≠ 0 і повний ⟨m²⟩ завищує довжину.
       F на k_min не залежить від ⟨m⟩, тож зв'язності потребує лише чисельник. */
    const chi0 = useAbs ? chiFull : N * (m2 - ma * ma);
    return { e, m: ma, c: N * (e2 - e * e) / (T * T), chi: N * (m2 - ma * ma) / T, chi2: useAbs ? chiFull / T : N * (m2 - ma * ma) / T,
      U: m2 > 0 ? 1 - m4 / (3 * m2 * m2) : 0, xi: F > 0 && chi0 / F > 1 ? Math.sqrt(chi0 / F - 1) / sinK / L : 0 };
  };
  const full = obs(tot, used);
  const jk = blk.map(q => { const r = {}; for (const k in tot) r[k] = tot[k] - q[k]; return obs(r, used - b); });
  const err = {};
  for (const k of Object.keys(full)) { const mu = jk.reduce((a, o) => a + o[k], 0) / NB; err[k] = Math.sqrt((NB - 1) / NB * jk.reduce((a, o) => a + (o[k] - mu) ** 2, 0)); }
  let vb = 0; for (const q of blk) vb += (q.ma / b - meanMa) ** 2; vb /= NB;
  return { n: used, val: full, err, tau: varMa > 0 ? 0.5 * b * vb / varMa : NaN, blockLen: b, useAbs };
}

/* ---------- режими ---------- */
function equilStep() { doSweep(); pushHistory(); if (state.sweeps > state.therm) recordSample(); }

function startScan() {
  const dir = state.T2 >= state.T1 ? 1 : -1, pts = [];
  const nPts = Math.floor(Math.abs(state.T2 - state.T1) / state.dT + 1e-9) + 1;
  for (let k = 0; k < nPts; k++) pts.push(+(state.T1 + dir * k * state.dT).toFixed(4));
  if (Math.abs(pts[pts.length - 1] - state.T2) > 1e-9) pts.push(+state.T2.toFixed(4)); // T_кін — завжди в серії
  state.scan = { pts, k: 0, T: pts[0], phase: 'eq', count: 0, done: false,
                 neq: state.neq, nmeas: state.nmeas }; // знімок: усі точки серії міряються однаково
  if (state.series.length && state.series[state.series.length - 1].pts.length === 0) state.series.pop();
  if (state.series.length >= 5) state.series.shift();
  const used = state.series.map(s => s.color);
  state.series.push({ L: Lcur(), algo: state.algo, h: state.h, inter: state.inter,
                      neq: state.neq, nmeas: state.nmeas,
                      color: SERIES_COLORS.find(c => !used.includes(c)) || SERIES_COLORS[0], pts: [] });
  state.phaseMeas = false; resetStats();
}
function scanStep() {
  const sc = state.scan; if (!sc || sc.done) return;
  doSweep(); pushHistory(); sc.count++;
  if (sc.phase === 'eq') {
    if (sc.count >= sc.neq) { sc.phase = 'meas'; sc.count = 0; if (state.algo === 'wolff') state.sim.freezeWolff(); state.phaseMeas = true; resetStats(); }
  } else {
    recordSample();
    if (sc.count >= sc.nmeas) {
      const st = computeStats(state.samples, sc.T, state.sim.N, state.sim.L, state.h);
      if (st) state.series[state.series.length - 1].pts.push({ T: sc.T, ...st.val, err: st.err });
      state.statsCache = st; sc.k++;
      state.phaseMeas = false; state.sim.wolffNc = null; state.sim.clusterSum = 0; state.sim.clusterCnt = 0;
      if (sc.k >= sc.pts.length) { sc.done = true; state.running = false; updateStatusPill(); }
      else { sc.T = sc.pts[sc.k]; sc.phase = 'eq'; sc.count = 0; resetStats(); } // нова точка: вибірка, гістограма, G(r) і середні — з нуля
    }
  }
}

function startFSS() {
  const Ls = L_VALUES.slice(0, state.LmaxIdx + 1);
  state.fss = { Ls, i: 0, phase: 'eq', count: 0, T: state.T,
                neq: state.neq, nmeas: state.nmeas, results: [], done: false }; // знімок на старті серії
  startFssSize();
}
function fssNmeas(L) { const base = (state.fss && state.fss.nmeas) || state.nmeas; return Math.max(2000, Math.round(base * Math.min(1, (16 / L) ** 3))); }
function startFssSize() {
  const F = state.fss, L = F.Ls[F.i];
  state.sim.init(L, 'random'); state.sweeps = 0; state.tH = []; state.eH = []; state.mH = []; state.histStride = 1;
  F.phase = 'eq'; F.count = 0; state.phaseMeas = false; resetStats(); setCut(L);
}
function fssStep() {
  const F = state.fss; if (!F || F.done) return;
  doSweep(); pushHistory(); F.count++;
  if (F.phase === 'eq') {
    if (F.count >= F.neq) { F.phase = 'meas'; F.count = 0; if (state.algo === 'wolff') state.sim.freezeWolff(); state.phaseMeas = true; resetStats(); }
  } else {
    recordSample();
    const L = F.Ls[F.i];
    if (F.count >= fssNmeas(L)) {
      const st = computeStats(state.samples, F.T, state.sim.N, L, state.h);
      if (st) F.results.push({ L, ...st.val, err: st.err, tau: st.tau });
      state.statsCache = st;
      F.i++;
      if (F.i >= F.Ls.length) { F.done = true; state.running = false; updateStatusPill(); }
      else startFssSize();
    }
  }
}

/* ============================================================
   СКИДАННЯ
   ============================================================ */
function doReset() {
  state.running = false; updateStatusPill();
  setParamsLocked(false);
  state.sim.init(Lcur(), state.init);
  state.sweeps = 0; state.tH = []; state.eH = []; state.mH = []; state.histStride = 1;
  state.scan = null; state.phaseMeas = false;
  resetStats();
  if (state.mode === 'scan') startScan();
  if (state.mode === 'fss') startFSS(); else setCut(Lcur());
  pushHistory(); updateAll(true);
}
function setCut(L) {
  const s = $('cut_slider'); s.max = L; s.value = L; state.cut = L; $('cut_val').textContent = `${L} / ${L}`;
}

/* ============================================================
   СТАТИСТИКА НА ЕКРАНІ
   ============================================================ */
function fmtErr(v, e, d = 4) {
  if (!Number.isFinite(v)) return '—';
  if (!Number.isFinite(e) || e <= 0) return v.toFixed(d);
  const dd = Math.max(0, Math.min(6, 1 - Math.floor(Math.log10(e))));
  return `${v.toFixed(dd)}<span class="err">± ${e.toFixed(dd)}</span>`;
}
function refE(T) {
  if (T <= 2.6) return lowT_e(T);
  if (T >= 8) return highT_e(T);
  if (Math.abs(T - TC3) < 0.02) return E_CRIT;
  return NaN;
}
function updateStats(force) {
  const s = state.sim, N = s.N, T = curT(), h = state.h;
  $('st_t').textContent = state.sweeps;
  $('st_Th').textContent = `${T.toFixed(3)} · ${h.toFixed(3)}`;
  $('st_e').textContent = (s.E / N).toFixed(4);
  $('st_m').textContent = (s.M / N).toFixed(4);
  if (state.algo === 'wolff') { $('st_acc_lbl').innerHTML = '<span class="sym">⟨|C|⟩</span>/N кластер'; $('st_acc').textContent = s.clusterCnt ? (s.clusterSum / s.clusterCnt / N).toFixed(4) : '—'; }
  else { $('st_acc_lbl').innerHTML = '<span class="sym">A</span>прийняття'; $('st_acc').textContent = s.att ? (100 * s.acc / s.att).toFixed(1) + '%' : '—'; }
  $('st_n').textContent = state.samples ? state.samples.n : 0;
    {
      const hasData = !!(state.samples && state.samples.n);
      document.querySelectorAll('.stat.exact, .exact-title')
        .forEach(el => el.classList.toggle('awaiting', !hasData));
    }
  if (force || ++state.statsFrame % 8 === 0) {
    if (state.mode === 'equil' || state.phaseMeas) state.statsCache = computeStats(state.samples, T, N, s.L, h);
  }
  const st = state.statsCache;
  $('av_m_lbl').innerHTML = Math.abs(h) < 1e-12 ? '<span class="sym">⟨|m|⟩</span>' : '<span class="sym">⟨m⟩</span>';
  if (st) {
    $('av_e').innerHTML = fmtErr(st.val.e, st.err.e); $('av_m').innerHTML = fmtErr(st.val.m, st.err.m);
    $('av_c').innerHTML = fmtErr(st.val.c, st.err.c);
    $('av_chi').innerHTML = fmtErr(st.val.chi, st.err.chi) + (st.useAbs ? `<div class="err" style="margin:2px 0 0;font-size:10.5px">N⟨m²⟩/T = ${fmtErr(st.val.chi2, st.err.chi2).replace(/<[^>]+>/g, ' ')}</div>` : '');
    $('av_U').innerHTML = fmtErr(st.val.U, st.err.U); $('av_xi').innerHTML = fmtErr(st.val.xi, st.err.xi) + (T < TC3 && Math.abs(h) < 1e-12 ? '<div class="err" style="margin:2px 0 0;font-size:10.5px">нижче T꜀ — не довжина, лише для перетину</div>' : '');
    $('av_tau').innerHTML = Number.isFinite(st.tau) ? (st.blockLen > 5 * st.tau ? '' : '≳ ') + st.tau.toFixed(1) : '—';
  } else for (const id of ['av_e', 'av_m', 'av_c', 'av_chi', 'av_U', 'av_xi', 'av_tau']) $(id).textContent = '—';
  $('av_imp').textContent = (state.algo === 'wolff' && Math.abs(h) < 1e-12 && s.clusterCnt) ? (s.clusterSum / s.clusterCnt / T).toFixed(2) : '—';
  const hz = Math.abs(h) < 1e-12, re = refE(T);
  $('ex_u').textContent = hz && Number.isFinite(re) ? re.toFixed(4) : '—';
  $('ex_m').textContent = hz ? (T <= 2.6 ? lowT_m(T).toFixed(4) : (T >= TC3 ? '0' : '—')) : '—';
  $('ex_c').textContent = hz && T >= 8 ? (highT_chiT(T) / T).toFixed(4) : '—';
  $('ex_xi').textContent = `${TC3.toFixed(4)} · T/T꜀ = ${(T / TC3).toFixed(3)}`;
  $('gaugeVal').textContent = (s.M >= 0 ? '+' : '−') + Math.abs(s.M / N).toFixed(3);
  updateProgress();
}
function updateProgress() {
  const el = $('progressLine'), s = state.sim;
  if (state.mode === 'equil') {
    el.innerHTML = state.sweeps <= state.therm ? `Термалізація: <b>${state.sweeps} / ${state.therm}</b> sweeps.` :
      `Вимірювання: <b>${state.samples.n}</b> sweeps.${state.samples.n >= SAMPLE_CAP ? ' <b>Вибірку заповнено — накопичення зупинено.</b>' : ''} N = ${s.N} · T/T<sub>c</sub> = ${(state.T / TC3).toFixed(4)}.`;
  } else if (state.mode === 'scan') {
    const sc = state.scan; if (!sc) { el.textContent = '—'; return; }
    el.innerHTML = sc.done ? `Скан завершено: <b>${sc.pts.length}</b> точок для L = ${s.L}.` :
      `Точка <b>${sc.k + 1} / ${sc.pts.length}</b>, T = <b>${sc.T.toFixed(3)}</b> · ${sc.phase === 'eq' ? 'термалізація' : 'вимірювання'} <b>${sc.count} / ${sc.phase === 'eq' ? sc.neq : sc.nmeas}</b>.`;
  } else {
    const F = state.fss; if (!F) { el.textContent = '—'; return; }
    el.innerHTML = F.done ? `Серію завершено: L = ${F.Ls.join(', ')} при T = ${F.T.toFixed(4)}.` :
      `L = <b>${F.Ls[F.i]}</b> (${F.i + 1} / ${F.Ls.length}) · ${F.phase === 'eq' ? 'термалізація' : 'вимірювання'} <b>${F.count} / ${F.phase === 'eq' ? F.neq : fssNmeas(F.Ls[F.i])}</b> · T = ${F.T.toFixed(4)}.`;
  }
}

/* ============================================================
   i. ПРОСТОРОВА КОНФІГУРАЦІЯ
   ============================================================ */
const C30 = Math.cos(Math.PI / 6), S30 = 0.5;
function isoSetup(W, H, c, dpr) {
  const s = Math.min(W * 0.86 / (2 * c * C30), H * 0.88 / (2 * c));
  const ox = W / 2, oy = H / 2;             // центр коробки (c/2, c/2, c/2) проєктується в центр полотна
  const P = (x, y, z) => [ox + (x - y) * C30 * s, oy + ((x + y) * S30 - z) * s];
  return { s, P };
}
function shade(rgb, f) { return `rgb(${Math.round(rgb[0] * f)},${Math.round(rgb[1] * f)},${Math.round(rgb[2] * f)})`; }
const UP_RGB = [0, 102, 204], DN_RGB = [217, 225, 234], CL_RGB = [232, 138, 40];

/* Антиферомагнітний режим. Ядро лишається феромагнітним: проста кубічна
   ґратка двочасткова, тож перевертання однієї підґратки точно переводить
   одну задачу в іншу. Перетворення застосовуємо лише для показу. */
let dispBuf = null;
function displaySpins() {
  const sim = state.sim, s = sim.s;
  if (state.inter !== 'anti') return s;
  const L = sim.L, L2 = L * L, N = s.length;
  if (!dispBuf || dispBuf.length !== N) dispBuf = new Int8Array(N);
  for (let i = 0; i < N; i++) {
    const x = i % L, y = ((i / L) | 0) % L, z = (i / L2) | 0;
    dispBuf[i] = ((x + y + z) & 1) ? -s[i] : s[i];
  }
  return dispBuf;
}

function applyInteraction() {
  const anti = state.inter === 'anti';
  const sl = $('h_slider'), blk = $('blk_h'), lbl = $('st_m_lbl'), avl = $('av_m_lbl');
  if (anti) {
    state.h = 0;
    if (sl) { sl.value = 0; sl.disabled = true; }
    if ($('h_val')) $('h_val').textContent = '0.000';
  } else if (sl) sl.disabled = state.mode === 'fss' || !!state.paramsLocked; // вимкнене режимом чи блокуванням h не вмикаємо
  if (blk) blk.classList.toggle('off', anti || state.mode === 'fss' || !!state.paramsLocked);
  if (lbl) lbl.innerHTML = anti ? '<span class="sym">m<sub>s</sub></span>шахова намагніченість'
                                : '<span class="sym">m</span>намагніченість';
  if (avl) avl.innerHTML = anti ? '<span class="sym">⟨|m<sub>s</sub>|⟩</span>'
                                : '<span class="sym">⟨|m|⟩</span>';
}

function drawLattice() {
  const P = beginPlot($('latCanvas')); const { ctx, W, H, dpr } = P;
  const sim = state.sim, L = sim.L, L2 = L * L, sp = displaySpins(), c = Math.min(state.cut, L);
  const view = state.latView;
  if (view === 'slices') { drawSlices(P); drawGauge(); return; }
  const { s, P: pr } = isoSetup(W, H, c, dpr);
  if (view === 'cube') {
    const faces = [
      { f: 1.0, cells: (add) => { for (let y = 0; y < c; y++) for (let x = 0; x < c; x++) add(sp[(c - 1) * L2 + y * L + x], [pr(x, y, c), pr(x + 1, y, c), pr(x + 1, y + 1, c), pr(x, y + 1, c)]); } },
      { f: 0.80, cells: (add) => { for (let z = 0; z < c; z++) for (let y = 0; y < c; y++) add(sp[z * L2 + y * L + (c - 1)], [pr(c, y, z), pr(c, y + 1, z), pr(c, y + 1, z + 1), pr(c, y, z + 1)]); } },
      { f: 0.64, cells: (add) => { for (let z = 0; z < c; z++) for (let x = 0; x < c; x++) add(sp[z * L2 + (c - 1) * L + x], [pr(x, c, z), pr(x + 1, c, z), pr(x + 1, c, z + 1), pr(x, c, z + 1)]); } }
    ];
    for (const face of faces) {
      const up = new Path2D(), dn = new Path2D();
      face.cells((v, q) => { const p = v > 0 ? up : dn; p.moveTo(q[0][0], q[0][1]); p.lineTo(q[1][0], q[1][1]); p.lineTo(q[2][0], q[2][1]); p.lineTo(q[3][0], q[3][1]); p.closePath(); });
      ctx.fillStyle = shade(UP_RGB, face.f); ctx.fill(up);
      ctx.fillStyle = shade(DN_RGB, face.f); ctx.fill(dn);
      if (s > 7 * dpr) { ctx.strokeStyle = 'rgba(255,255,255,0.35)'; ctx.lineWidth = 0.6 * dpr; ctx.stroke(up); ctx.stroke(dn); }
    }
    caption(P, `грані куба ${c}×${c}×${c}` + (c < L ? ` (вирізано з ${L}³)` : ''));
  } else {
    // хмара вокселів: меншість або останній кластер Вольффа, від далеких до близьких
    const want = view === 'cluster' ? null : (sim.M >= 0 ? -1 : 1);
    const buckets = Array.from({ length: 3 * c }, () => []);
    let count = 0;
    const put = i => { const x = i % L, y = Math.floor(i / L) % L, z = Math.floor(i / L2); if (x < c && y < c && z < c) { buckets[x + y + z].push(i); count++; } };
    if (view === 'cluster') { if (sim.bestCluster) for (const i of sim.bestCluster) put(i); }
    else { const sInt = sim.s; // меншість — відносно порядку: у внутрішньому ФМ-представленні (для J < 0 це дефекти шахового порядку)
      for (let z = 0; z < c; z++) for (let y = 0; y < c; y++) for (let x = 0; x < c; x++) { const i = z * L2 + y * L + x; if (sInt[i] === want) { buckets[x + y + z].push(i); count++; } } }
    // контур коробки
    ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 1 * dpr;
    const box = [[0, 0, 0], [c, 0, 0], [c, c, 0], [0, c, 0]];
    ctx.beginPath(); for (const [x, y] of box) { const q = pr(x, y, 0); ctx.lineTo(q[0], q[1]); } ctx.closePath(); ctx.stroke();
    for (const [x, y] of box) { const a = pr(x, y, 0), b = pr(x, y, c); ctx.beginPath(); ctx.moveTo(a[0], a[1]); ctx.lineTo(b[0], b[1]); ctx.stroke(); }
    const rgb = view === 'cluster' ? CL_RGB : (want > 0 ? UP_RGB : [120, 132, 150]);
    const sz = Math.max(1.2 * dpr, s * 0.95);
    for (let d = 0; d < buckets.length; d++) {
      if (!buckets[d].length) continue;
      ctx.fillStyle = shade(rgb, 0.55 + 0.45 * d / Math.max(1, 3 * c - 3));
      for (const i of buckets[d]) {
        const x = i % L, y = Math.floor(i / L) % L, z = Math.floor(i / L2);
        const q = pr(x + 0.5, y + 0.5, z + 0.5);
        ctx.fillRect(q[0] - sz / 2, q[1] - sz / 2, sz, sz);
      }
    }
    ctx.strokeStyle = cssv('--line-2');
    const top = [[0, 0, c], [c, 0, c], [c, c, c], [0, c, c]];
    ctx.beginPath(); for (const [x, y, z] of top) { const q = pr(x, y, z); ctx.lineTo(q[0], q[1]); } ctx.closePath(); ctx.stroke();
    const frac = (count / (c * c * c) * 100).toFixed(1);
    caption(P, view === 'cluster'
      ? (state.algo === 'wolff' && sim.bestCluster ? `найбільший кластер останнього sweep: ${sim.bestCluster.length} спінів (${(sim.bestCluster.length / sim.N * 100).toFixed(1)}% ґратки), у вирізі ${count}` : '')
      : (state.inter === 'anti'
        ? `дефекти шахового порядку: ${count} (${frac}% об'єму)`
        : `спіни меншості (${want > 0 ? '+1' : '−1'}): ${count} (${frac}% об'єму)`));
  }
  drawGauge();
}
function drawSlices(P) {
  const { ctx, W, H, dpr } = P;
  const sim = state.sim, L = sim.L, L2 = L * L, sp = displaySpins(), c = Math.min(state.cut, L) - 1;
  const gap = 18 * dpr, size = Math.min((W - 4 * gap) / 3, H - 60 * dpr), y0 = (H - size) / 2 + 8 * dpr;
  const planes = [
    { name: `xy, z = ${c}`, get: (a, b) => sp[c * L2 + b * L + a] },
    { name: `xz, y = ${c}`, get: (a, b) => sp[b * L2 + c * L + a] },
    { name: `yz, x = ${c}`, get: (a, b) => sp[b * L2 + a * L + c] }
  ];
  const off = document.createElement('canvas'); off.width = L; off.height = L;
  const octx = off.getContext('2d');
  planes.forEach((pl, k) => {
    const img = octx.createImageData(L, L), d = img.data;
    for (let b = 0; b < L; b++) for (let a = 0; a < L; a++) {
      const v = pl.get(a, b), q = 4 * ((L - 1 - b) * L + a), rgb = v > 0 ? UP_RGB : DN_RGB;
      d[q] = rgb[0]; d[q + 1] = rgb[1]; d[q + 2] = rgb[2]; d[q + 3] = 255;
    }
    octx.putImageData(img, 0, 0);
    const x0 = gap + k * (size + gap);
    ctx.imageSmoothingEnabled = false; ctx.drawImage(off, x0, y0, size, size);
    ctx.fillStyle = cssv('--text-mute'); ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
    ctx.fillText(pl.name, x0, y0 - 5 * dpr);
  });
}
function caption(P, text) {
  if (window.LAB_EXPORT) return; // підписи ґратки не йдуть у PNG
  const { ctx, dpr } = P;
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText(text, 14 * dpr, 12 * dpr);
}
function drawGauge() {
  const c = $('gaugeCanvas'); resizeCanvas(c);
  const ctx = c.getContext('2d'), W = c.width, H = c.height, dpr = window.devicePixelRatio || 1;
  ctx.clearRect(0, 0, W, H);
  const pad = 10 * dpr, y = H * 0.42, X = v => pad + (W - 2 * pad) * (v + 1) / 2;
  ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 3 * dpr; ctx.lineCap = 'round';
  ctx.beginPath(); ctx.moveTo(X(-1), y); ctx.lineTo(X(1), y); ctx.stroke(); ctx.lineCap = 'butt';
  ctx.fillStyle = cssv('--text-dim'); ctx.font = `${9 * dpr}px Inter,sans-serif`; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
  for (const v of [-1, -0.5, 0, 0.5, 1]) { ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 1 * dpr; ctx.beginPath(); ctx.moveTo(X(v), y - 5 * dpr); ctx.lineTo(X(v), y + 5 * dpr); ctx.stroke(); ctx.fillText(v === 0 ? '0' : (v > 0 ? '+' : '−') + Math.abs(v), X(v), y + 7 * dpr); }
  const T = curT();
  if (Math.abs(state.h) < 1e-12 && T <= 2.6) { const m0 = lowT_m(T); ctx.strokeStyle = COL.ex; ctx.lineWidth = 2.5 * dpr; for (const sg of [-1, 1]) { ctx.beginPath(); ctx.moveTo(X(sg * m0), y - 8 * dpr); ctx.lineTo(X(sg * m0), y + 8 * dpr); ctx.stroke(); } }
  dot(ctx, X(state.sim.M / state.sim.N), y, 5 * dpr, COL.m, '#fff', 1.3 * dpr);
}

/* ============================================================
   ЧАСОВІ РЯДИ, P(m), G(r)
   ============================================================ */
function drawE() {
  const P = beginPlot($('eGraph')); const { ctx, dpr } = P;
  const t = state.tH, e = state.eH, xMax = Math.max(state.sweeps, 1);
  const tail = e.slice(-4000);
  let lo = Math.min(...tail, -1), hi = Math.max(...tail, 0);
  lo = Math.max(lo - 0.05, -3.1 - Math.abs(state.h)); hi = Math.min(hi + 0.05, 0.1 + Math.abs(state.h));
  const A = axes(P, { xMin: 0, xMax, yMin: lo, yMax: hi, xLabel: 'sweeps', yLabel: 'e, J' });
  clip(P, A);
  const re = refE(curT()); if (Math.abs(state.h) < 1e-12 && Number.isFinite(re)) hline(ctx, A, re, COL.ex, [5 * dpr, 4 * dpr]);
  if (state.mode === 'equil' && state.therm > 0) vline(ctx, A, state.therm, COL.dim, [3 * dpr, 3 * dpr]);
  line(ctx, t, e, A.X, A.Y, COL.e, 1.4 * dpr);
  ctx.restore();
}
function drawM() {
  const P = beginPlot($('mGraph')); const { ctx, dpr } = P;
  const A = axes(P, { xMin: 0, xMax: Math.max(state.sweeps, 1), yMin: -1.05, yMax: 1.05, xLabel: 'sweeps', yLabel: 'm', yTicks: [-1, -0.5, 0, 0.5, 1] });
  clip(P, A);
  const T = curT();
  if (Math.abs(state.h) < 1e-12 && T <= 2.6) { const m0 = lowT_m(T); hline(ctx, A, m0, COL.ex, [5 * dpr, 4 * dpr]); hline(ctx, A, -m0, COL.ex, [5 * dpr, 4 * dpr]); }
  if (state.mode === 'equil' && state.therm > 0) vline(ctx, A, state.therm, COL.dim, [3 * dpr, 3 * dpr]);
  line(ctx, state.tH, state.mH, A.X, A.Y, COL.m, 1.4 * dpr);
  ctx.restore();
}
function drawHist() {
  const P = beginPlot($('hGraph')); const { ctx, dpr } = P;
  const Hh = state.hist, tot = state.histCount, bw = 2 / HIST_BINS;
  if (state.histView === 'P') {
    let mx = 0; for (let i = 0; i < HIST_BINS; i++) mx = Math.max(mx, Hh[i] / Math.max(tot, 1) / bw);
    const A = axes(P, { xMin: -1, xMax: 1, yMin: 0, yMax: Math.max(mx * 1.1, 0.5), xLabel: 'm', yLabel: 'P(m)' });
    clip(P, A); ctx.fillStyle = 'rgba(0,102,204,0.55)';
    for (let i = 0; i < HIST_BINS; i++) if (Hh[i]) { const p = Hh[i] / tot / bw, x0 = A.X(-1 + i * bw), x1 = A.X(-1 + (i + 1) * bw); ctx.fillRect(x0 + 0.5, A.Y(p), Math.max(1, x1 - x0 - 1), A.Y(0) - A.Y(p)); }
    ctx.restore(); note(P, A, tot ? `${tot} вимірювань` : 'накопичується після термалізації');
  } else {
    const xs = [], ys = [];
    for (let i = 0; i < HIST_BINS; i++) {
      if (Hh[i] > 0) { xs.push(-1 + (i + 0.5) * bw); ys.push(-Math.log(Hh[i] / tot / bw) / state.sim.N); }
      else if (ys.length && Number.isFinite(ys[ys.length - 1])) { xs.push(-1 + (i + 0.5) * bw); ys.push(NaN); } // розрив: тут даних немає
    }
    const finiteYs = ys.filter(Number.isFinite);
    const lo = Math.min(0, ...finiteYs), hi = Math.max(1e-4, ...finiteYs), pad = (hi - lo) * 0.1 || 1e-4;
    const A = axes(P, { xMin: -1, xMax: 1, yMin: lo - pad, yMax: hi + pad, xLabel: 'm', yLabel: '−ln P / N', pL: 64 });
    clip(P, A); line(ctx, xs, ys, A.X, A.Y, COL.m, 2 * dpr); for (let i = 0; i < xs.length; i++) if (Number.isFinite(ys[i])) dot(ctx, A.X(xs[i]), A.Y(ys[i]), 2 * dpr, COL.m);
    ctx.restore(); note(P, A, 'ефективна вільна енергія f(m)/k_BT на спін');
  }
}
function drawG() {
  const P = beginPlot($('gGraph')); const { ctx, dpr } = P;
  const R = state.gAcc.length - 1, S = state.samples, N = state.sim.N;
  const mref = S && S.n ? (Math.abs(state.h) < 1e-12 ? S.absSum / S.n : S.sum / S.n) : 0;
  const rs = [], gs = [];
  if (state.gCount > 0) for (let r = 1; r <= R; r++) { rs.push(r); gs.push(state.gAcc[r] / (state.gCount * 3 * N) - mref * mref); }
  const pos = gs.filter(v => v > 0);
  const A = axes(P, { xMin: 0, xMax: Math.max(R, 2), yMin: Math.max(1e-4, pos.length ? Math.min(...pos) * 0.7 : 1e-3), yMax: 1.2, xLabel: 'r', yLabel: 'G(r)', logY: true, pL: 58 });
  clip(P, A);
  const st = state.statsCache;
  if (st && curT() > TC3 && st.val.xi > 0 && gs[0] > 0) {
    const xi = st.val.xi * state.sim.L, xs = [], ys = [];
    for (let r = 1; r <= R; r += 0.25) { xs.push(r); ys.push(gs[0] * Math.exp(-(r - 1) / xi)); }
    line(ctx, xs, ys, A.X, A.Y, COL.ex, 1.5 * dpr, [5 * dpr, 4 * dpr]);
  }
  line(ctx, rs, gs.map(v => v > 0 ? v : NaN), A.X, A.Y, COL.m, 1.6 * dpr);
  for (let i = 0; i < rs.length; i++) if (gs[i] > 0) dot(ctx, A.X(rs[i]), A.Y(gs[i]), 2.2 * dpr, COL.m);
  ctx.restore();
  note(P, A, state.sim.L > 32 ? 'G(r) рахується лише для L ≤ 32 (вартість O(N·L))' : (state.gCount ? `усереднено ${state.gCount} конфігурацій` : 'накопичується після термалізації'));
}

/* ============================================================
   viii. СКАН
   ============================================================ */
function drawScan() {
  const P = beginPlot($('scanGraph')); const { ctx, dpr } = P;
  const v = state.scanView, all = state.series.flatMap(s => s.pts);
  let tLo = Math.min(2.5, ...all.map(p => p.T)) - 0.2, tHi = Math.max(8.5, ...all.map(p => p.T)) + 0.2;
  tLo = Math.max(0.5, tLo);
  const ex = []; for (let i = 0; i <= 400; i++) ex.push(tLo + (tHi - tLo) * i / 400);
  let yMin = 0, yMax = 1.05, yLabel = '⟨|m|⟩';
  if (v === 'e') { yMin = -3.05; yMax = 0; yLabel = '⟨e⟩, J'; }
  if (v === 'c') { yLabel = 'c / k_B'; yMax = Math.max(1, ...all.map(p => p.c + p.err.c)) * 1.1; }
  if (v === 'chi') { yLabel = 'χ'; yMax = Math.max(1, ...all.map(p => p.chi + p.err.chi), ...all.filter(p => p.T > TC3 + 0.3).map(p => p.chi2)) * 1.1; }
  if (v === 'U') { yLabel = 'U₄'; yMin = -0.05; yMax = 0.72; }
  if (v === 'xi') { yLabel = 'ξ₂ / L'; yMax = Math.min(3, Math.max(1, ...all.map(p => p.xi)) * 1.05); }   // нижче T꜀ ξ₂/L росте ∝ L^{d/2} і зривала б шкалу
  const A = axes(P, { xMin: tLo, xMax: tHi, yMin, yMax, xLabel: 'T, J/k_B', yLabel, pL: 56 });
  clip(P, A);
  vline(ctx, A, TC3, COL.ex, [4 * dpr, 4 * dpr], 0.7);
  const seg = (f, lo, hi) => { const xs = ex.filter(t => t >= lo && t <= hi); line(ctx, xs, xs.map(f), A.X, A.Y, COL.ex, 1.8 * dpr, [6 * dpr, 4 * dpr]); };
  if (v === 'm') { line(ctx, ex, ex.map(mfM3), A.X, A.Y, COL.mf, 1.4 * dpr, [2 * dpr, 3 * dpr]); seg(lowT_m, 0, 2.6); }
  if (v === 'e') { seg(lowT_e, 0, 2.6); seg(highT_e, 8, 99); dot(ctx, A.X(TC3), A.Y(E_CRIT), 4 * dpr, '#fff', COL.ex, 2 * dpr); }
  if (v === 'chi') seg(t => highT_chiT(t) / t, 8, 99);
  if (v === 'U') { hline(ctx, A, 2 / 3, COL.dim, [2 * dpr, 3 * dpr], 0.6); hline(ctx, A, U4_STAR, COL.ex, [2 * dpr, 3 * dpr], 0.8); }
  if (v === 'xi') hline(ctx, A, XIL_STAR, COL.ex, [2 * dpr, 3 * dpr], 0.8);
  const key = v === 'm' ? 'm' : v;
  if (v === 'chi') for (const s of state.series) {
    const pts = s.pts.filter(p => p.T > TC3).sort((a, b) => a.T - b.T);
    line(ctx, pts.map(p => p.T), pts.map(p => p.chi2), A.X, A.Y, s.color, 1 * dpr, [4 * dpr, 3 * dpr]);
    for (const p of pts) dot(ctx, A.X(p.T), A.Y(p.chi2), 3 * dpr, '#fff', s.color, 1.3 * dpr);
  }
  for (const s of state.series) {
    const pts = s.pts.slice().sort((a, b) => a.T - b.T);
    line(ctx, pts.map(p => p.T), pts.map(p => p[key]), A.X, A.Y, s.color, 1.2 * dpr);
    for (const p of pts) {
      const x = A.X(p.T), e = p.err[key] || 0;
      ctx.strokeStyle = s.color; ctx.lineWidth = 1.2 * dpr; ctx.beginPath(); ctx.moveTo(x, A.Y(p[key] - e)); ctx.lineTo(x, A.Y(p[key] + e)); ctx.stroke();
      dot(ctx, x, A.Y(p[key]), 3 * dpr, s.color, '#fff', 1 * dpr);
    }
  }
  if (state.mode === 'scan' && state.scan && !state.scan.done) vline(ctx, A, state.scan.T, cssv('--text'), [2 * dpr, 2 * dpr], 0.35);
  ctx.restore();
  ctx.fillStyle = COL.ex; ctx.font = `italic ${11 * dpr}px Newsreader,Georgia,serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText('T꜀ = 4.5115', A.X(TC3) + 4 * dpr, A.pT + 4 * dpr);
  $('seriesLegend').innerHTML = state.series.map(s => `<span><span class="sw" style="background:${s.color}"></span>L = ${s.L}${s.algo === 'wolff' ? ' · W' : s.algo === 'heatbath' ? ' · G' : ' · M'}${s.inter === 'anti' ? ' · АФМ' : ''}${Math.abs(s.h) > 1e-12 ? ' · h=' + s.h : ''}</span>`).join('');
  $('scanCaption').innerHTML = (state.series.length ? '' : 'Оберіть режим «Скан по T» і натисніть «Старт». ') + {
    m: 'Точки — симуляція. Зелений пунктир при T ≤ 2.6 — низькотемпературний ряд m ≈ 1 − 2u³ − 12u⁵. Сірий пунктир — середнє поле m = tanh(6m/T) з T<sub>c</sub><sup>MF</sup> = 6. У 3D середнє поле помиляється менше, ніж у 2D (6 проти 4.51, а в 2D 4 проти 2.27), але критичний показник усе одно інший: β = 0.326 проти 1/2.',
    e: 'Енергія на спін. Зелені пунктири — низько- і високотемпературні ряди; кружок — e<sub>c</sub> = −0.99063 при T<sub>c</sub>. Між 2.6 і 8 обрізані ряди не збігаються з точністю 10⁻³, і довідкою служать лише дані МК.',
    c: 'Теплоємність з флуктуацій енергії. У 3D Ізінга α = 0.110 &gt; 0: пік розбігається степенево, c<sub>max</sub> ∝ L<sup>α/ν</sup> = L<sup>0.175</sup>, повільно, майже як логарифм.',
    chi: 'Заповнені — χ′ = N(⟨m²⟩ − ⟨|m|⟩²)/T; порожні при T &gt; T<sub>c</sub> — повна χ = N⟨m²⟩/T. Зелений пунктир — високотемпературний ряд (9 членів), надійний лише при T ≥ 8.',
    U: 'Кумулянт Біндера: 2/3 — порядок, 0 — безлад. Криві різних L перетинаються при U* ≈ 0.4655 (зелений пунктир) біля T<sub>c</sub> = 4.5115. У 2D перетин був при 0.611 — U* залежить від класу універсальності.',
    xi: 'Кореляційна довжина другого моменту в одиницях L. У T<sub>c</sub> ξ₂/L не залежить від розміру: (ξ₂/L)* ≈ 0.6431 (зелений пунктир). Вище T<sub>c</sub> ξ₂ скінченна, і ξ₂/L спадає з ростом L; нижче T<sub>c</sub> формула другого моменту вже не дає довжини (вона росте ∝ L<sup>d/2</sup> через внесок m₀²), тому шкалу обмежено значенням 3 — точки нижче переходу виходять за неї.'
  }[v] + ' Зелені пунктирні криві та еталонні рівні U₄*, (ξ₂/L)* — для h = 0.';
}

/* ============================================================
   ix. СКІНЧЕННИЙ СКЕЙЛІНГ
   ============================================================ */
function logTicks125(lo, hi) {
  const out = [];
  for (let k = Math.floor(Math.log10(lo)) - 1; k <= Math.ceil(Math.log10(hi)); k++) for (const m of [1, 2, 5]) { const v = m * 10 ** k; if (v >= lo && v <= hi) out.push(v); }
  return out.length ? out : [lo, hi];
}
function olsXY(xs, ys, ws) {
  const n = xs.length; if (n < 2) return null;
  let W = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (let i = 0; i < n; i++) { const w = ws ? ws[i] : 1; W += w; sx += w * xs[i]; sy += w * ys[i]; sxx += w * xs[i] * xs[i]; sxy += w * xs[i] * ys[i]; }
  const den = W * sxx - sx * sx, b = (W * sxy - sx * sy) / den, a = (sy - b * sx) / W;
  return { a, b, se: Math.sqrt(W / den), seA: Math.sqrt(sxx / den) };   // se — похибка нахилу, seA — перетину
}
function fssAnalysis() {
  const F = state.fss; if (!F || F.results.length < 2) return null;
  const R = F.results, lnL = R.map(r => Math.log(r.L));
  // зважений МНК у log-log; вага = 1/σ²(ln y) = (y/σ_y)²
  const wfit = key => olsXY(lnL, R.map(r => Math.log(r[key])), R.map(r => (r[key] / Math.max(r.err[key], 1e-12)) ** 2));
  const chi = wfit('chi2'), m = wfit('m');
  // e(L) = e_c + a·L^{−(d − 1/ν)}: лінійний фіт за x = L^{−(3 − 1/ν)}
  const p = 3 - 1 / EXPO.nu, xs = R.map(r => Math.pow(r.L, -p));
  const ef = olsXY(xs, R.map(r => r.e), R.map(r => 1 / Math.max(r.err.e, 1e-9) ** 2));
  return { chi, m, ef, p };
}
function drawFSS() {
  const P = beginPlot($('fssGraph')); const { ctx, dpr } = P;
  const F = state.fss, v = state.fssView, cap = $('fssCaption');
  const R = F ? F.results : [];
  const an = fssAnalysis();
  // таблиця
  const body = $('fssBody');
  if (!F) body.innerHTML = '<tr><td colspan="4">оберіть режим «Скінченний скейлінг» і натисніть «Старт»</td></tr>';
  else if (!an) body.innerHTML = `<tr><td colspan="4">потрібно щонайменше два розміри · виконано: ${R.map(r => 'L=' + r.L).join(', ') || '—'}</td></tr>`;
  else {
    const nearTc = Math.abs(F.T - TC3) < 0.005;
    const U = R[R.length - 1], row = (a, b, c, d) => `<tr><td class="plain">${a}</td><td>${b}</td><td>${c}</td><td>${d}</td></tr>`;
    body.innerHTML =
      row('γ/ν з χ(L) ∝ L<sup>γ/ν</sup>', `${an.chi.b.toFixed(3)} ± ${an.chi.se.toFixed(3)}`, (EXPO.gamma / EXPO.nu).toFixed(4), nearTc ? '2 − η' : 'має сенс лише при T = T<sub>c</sub>') +
      row('β/ν з ⟨|m|⟩(L) ∝ L<sup>−β/ν</sup>', `${(-an.m.b).toFixed(3)} ± ${an.m.se.toFixed(3)}`, (EXPO.beta / EXPO.nu).toFixed(4), '(1 + η)/2') +
      row(`e<sub>c</sub> з e(L) = e<sub>c</sub> + a·L<sup>−${an.p.toFixed(2)}</sup>`, `${an.ef.a.toFixed(4)} ± ${an.ef.seA.toFixed(4)}`, E_CRIT.toFixed(5), 'енергія при T<sub>c</sub>, L → ∞') +
      row(`U₄ і ξ₂/L при L = ${U.L}`, `${U.U.toFixed(4)} ± ${U.err.U.toFixed(4)} · ${U.xi.toFixed(3)} ± ${U.err.xi.toFixed(3)}`, `${U4_STAR} · ${XIL_STAR}`, 'універсальні числа класу 3D Ізінга');
  }
  if (!R.length) { const A = axes(P, { xMin: 6, xMax: 50, yMin: 1, yMax: 1000, logX: true, logY: true, xLabel: 'L' }); note(P, A, 'немає даних'); cap.innerHTML = ''; return; }
  const Ls = R.map(r => r.L), xMin = Math.min(...Ls) * 0.85, xMax = Math.max(...Ls) * 1.15;
  const errbar = (A, x, y, e, col) => { ctx.strokeStyle = col; ctx.lineWidth = 1.2 * dpr; ctx.beginPath(); ctx.moveTo(A.X(x), A.Y(Math.max(y - e, 1e-9))); ctx.lineTo(A.X(x), A.Y(y + e)); ctx.stroke(); };
  if (v === 'chi' || v === 'm') {
    const key = v === 'chi' ? 'chi2' : 'm', ys = R.map(r => r[key]);
    const A = axes(P, { xMin, xMax, yMin: Math.min(...ys) * 0.7, yMax: Math.max(...ys) * 1.4, xLabel: 'L', yLabel: v === 'chi' ? 'χ = N⟨m²⟩/T' : '⟨|m|⟩', logX: true, logY: true, pL: 58, xTicks: Ls, yTicks: logTicks125(Math.min(...ys) * 0.7, Math.max(...ys) * 1.4) });
    clip(P, A);
    const th = v === 'chi' ? EXPO.gamma / EXPO.nu : -EXPO.beta / EXPO.nu;
    const x0 = Ls[Ls.length - 1], y0 = ys[ys.length - 1];
    line(ctx, [xMin, xMax], [y0 * Math.pow(xMin / x0, th), y0 * Math.pow(xMax / x0, th)], A.X, A.Y, COL.ex, 1.4 * dpr, [6 * dpr, 4 * dpr]);
    const f = v === 'chi' ? an && an.chi : an && an.m;
    if (f) line(ctx, [xMin, xMax], [Math.exp(f.a + f.b * Math.log(xMin)), Math.exp(f.a + f.b * Math.log(xMax))], A.X, A.Y, COL.fit, 1.6 * dpr, [3 * dpr, 3 * dpr]);
    R.forEach(r => { errbar(A, r.L, r[key], r.err[key], COL.m); dot(ctx, A.X(r.L), A.Y(r[key]), 4 * dpr, COL.m, '#fff', 1.2 * dpr); });
    ctx.restore();
    note(P, A, `зелений — теорія (нахил ${th.toFixed(3)}), охристий — фіт`);
    cap.innerHTML = v === 'chi' ? 'При T = T<sub>c</sub> кореляційна довжина обмежена лише розміром системи, і χ ∝ L<sup>γ/ν</sup> = L<sup>2−η</sup>. Невелике відхилення нахилу на малих L — поправки до скейлінгу ∝ L<sup>−ω</sup>, ω ≈ 0.83.'
      : 'Намагніченість у T<sub>c</sub> спадає як L<sup>−β/ν</sup>. Показник 0.518 для 3D проти 1/8 = 0.125 у 2D і 1 для середнього поля при d = 4.';
  } else if (v === 'U') {
    const A = axes(P, { xMin, xMax, yMin: 0.35, yMax: 0.75, xLabel: 'L', yLabel: 'U₄, ξ₂/L', logX: true, xTicks: Ls });
    clip(P, A);
    hline(ctx, A, U4_STAR, COL.ex, [6 * dpr, 4 * dpr], 0.9); hline(ctx, A, XIL_STAR, '#7c5fb8', [6 * dpr, 4 * dpr], 0.9);
    line(ctx, Ls, R.map(r => r.U), A.X, A.Y, COL.m, 1.2 * dpr); line(ctx, Ls, R.map(r => r.xi), A.X, A.Y, '#7c5fb8', 1.2 * dpr);
    R.forEach(r => { errbar(A, r.L, r.U, r.err.U, COL.m); dot(ctx, A.X(r.L), A.Y(r.U), 4 * dpr, COL.m, '#fff', 1.2 * dpr); errbar(A, r.L, r.xi, r.err.xi, '#7c5fb8'); dot(ctx, A.X(r.L), A.Y(r.xi), 4 * dpr, '#7c5fb8', '#fff', 1.2 * dpr); });
    ctx.restore();
    note(P, A, 'сині — U₄ (теорія 0.4655), фіолетові — ξ₂/L (теорія 0.6431)');
    cap.innerHTML = 'Безрозмірні величини при T<sub>c</sub> прямують до універсальних констант. Поправки ∝ L<sup>−ω</sup> помітні при L ≤ 12. Якщо T ≠ T<sub>c</sub>, обидві величини систематично дрейфують з L.';
  } else {
    const ys = R.map(r => r.e);
    const A = axes(P, { xMin: 0, xMax: Math.pow(Math.min(...Ls), -(an ? an.p : 1.41)) * 1.1, yMin: Math.min(...ys, E_CRIT) - 0.01, yMax: Math.max(...ys, E_CRIT) + 0.01, xLabel: 'L^−(3 − 1/ν)', yLabel: 'e(L)', pL: 58 });
    clip(P, A);
    hline(ctx, A, E_CRIT, COL.ex, [6 * dpr, 4 * dpr], 0.9);
    if (an) { const X1 = Math.pow(Math.min(...Ls), -an.p) * 1.1; line(ctx, [0, X1], [an.ef.a, an.ef.a + an.ef.b * X1], A.X, A.Y, COL.fit, 1.6 * dpr, [3 * dpr, 3 * dpr]); }
    R.forEach(r => { const x = Math.pow(r.L, -(an ? an.p : 1.41)); ctx.strokeStyle = COL.m; ctx.beginPath(); ctx.moveTo(A.X(x), A.Y(r.e - r.err.e)); ctx.lineTo(A.X(x), A.Y(r.e + r.err.e)); ctx.stroke(); dot(ctx, A.X(x), A.Y(r.e), 4 * dpr, COL.m, '#fff', 1.2 * dpr); });
    ctx.restore();
    note(P, A, 'пряма екстраполяція до L → ∞ (x = 0); зелений — e_c = −0.99063');
    cap.innerHTML = 'Енергія при T<sub>c</sub> прямує до e<sub>c</sub> як L<sup>−(d − 1/ν)</sup> = L<sup>−1.41</sup> (регулярна частина плюс сингулярна, що масштабується як L<sup>(α−1)/ν</sup>). Точки мають лягти на пряму, а її перетин з віссю — на e<sub>c</sub>.';
  }
}

/* ============================================================
   ОНОВЛЕННЯ, ЦИКЛ
   ============================================================ */
function updateAll(force) {
  updateStats(force);
  drawLattice(); drawE(); drawM(); drawHist(); drawG(); drawScan(); drawFSS();
}
function updateStatusPill() { $('statusPill').classList.toggle('running', state.running); $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE'; }
let frame = 0;
function loop() {
  requestAnimationFrame(loop);
  if (state.running) {
    sweepAcc += SPEEDS[state.speedIdx] * BASE_SWEEPS;
    const target = Math.floor(sweepAcc); sweepAcc -= target;
    const t0 = performance.now();
    for (let k = 0; k < target; k++) {
      if (state.mode === 'equil') equilStep();
      else if (state.mode === 'scan') { scanStep(); if (!state.running) break; }
      else { fssStep(); if (!state.running) break; }
      if (performance.now() - t0 > 30) { sweepAcc = 0; break; }
    }
    // важкі 3D-види малюємо рідше
    if (++frame % 2 === 0 || !state.running) updateAll(false); else updateStats(false);
  } else if (state.needsRedraw) { updateAll(true); state.needsRedraw = false; }
}

/* ============================================================
   ДОКУМЕНТАЦІЯ, ЕКСПОРТ, КЕРУВАННЯ
   ============================================================ */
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
  links.forEach(a => a.addEventListener('click', e => { e.preventDefault(); const t = document.querySelector(a.getAttribute('href')); if (t) t.scrollIntoView({ behavior: 'smooth', block: 'start' }); }));
  onScroll();
}
function download(href, name) { const a = document.createElement('a'); a.download = name; a.href = href; a.click(); }
function exportCSV() {
  let text;
  if (state.mode === 'fss' && state.fss) {
    text = `# 3D Ising FSS at T=${state.fss.T}, algo=${state.algo}, inter=${state.inter}, n_eq=${state.fss.neq ?? state.neq}, n_meas_base=${state.fss.nmeas ?? state.nmeas}\nL,e,de,m,dm,c,dc,chi_prime,dchi_prime,chi_full,dchi_full,U4,dU4,xi2_over_L,dxi2_over_L,tau_int\n` +
      state.fss.results.map(r => [r.L, r.e, r.err.e, r.m, r.err.m, r.c, r.err.c, r.chi, r.err.chi, r.chi2, r.err.chi2, r.U, r.err.U, r.xi, r.err.xi, r.tau].join(',')).join('\n');
  } else if (state.mode === 'scan') {
    const rows = []; for (const s of state.series) for (const p of s.pts) rows.push([s.L, s.algo, s.inter || 'ferro', s.h, s.neq ?? '', s.nmeas ?? '', p.T, p.e, p.err.e, p.m, p.err.m, p.c, p.err.c, p.chi, p.err.chi, p.chi2, p.err.chi2, p.U, p.err.U, p.xi, p.err.xi].join(','));
    text = '# 3D Ising scan, J = kB = 1; для inter=anti колонка m — шахова намагніченість m_s\nL,algo,inter,h,n_eq,n_meas,T,e,de,m,dm,c,dc,chi_prime,dchi_prime,chi_full,dchi_full,U4,dU4,xi2_over_L,dxi2_over_L\n' + rows.join('\n');
  } else {
    const S = state.samples, rows = []; for (let i = 0; i < S.n; i++) rows.push(`${state.therm + i + 1},${S.e[i]},${S.m[i]},${S.F[i]}`);
    text = `# 3D Ising equilibrium, L=${state.sim.L}, T=${state.T}, h=${state.h}, algo=${state.algo}, inter=${state.inter}, therm=${state.therm}\nsweep,e,${state.inter === 'anti' ? 'm_s' : 'm'},S_kmin\n` + rows.join('\n');
  }
  const url = URL.createObjectURL(new Blob([text], { type: 'text/csv' }));
  download(url, `ising3d_${state.mode}_L${state.sim.L}.csv`); setTimeout(() => URL.revokeObjectURL(url), 1000);
}
let modeDD, algoDD, initDD, interDD;
const LOCKABLE = ['L', 'T', 'h', 'therm', 'T1', 'T2', 'dT', 'neq', 'nmeas', 'Lmax'];
/* Після «Старт» фізичні параметри і режими заблоковані; розблоковує лише «Скинути»
   (пауза — ні). Швидкість показу, розріз і перемикачі виглядів лишаються доступними. */
function setParamsLocked(locked) {
  state.paramsLocked = locked;
  if (locked) {
    for (const k of LOCKABLE) {
      const sl = $(k + '_slider'), blk = $('blk_' + k);
      if (sl) sl.disabled = true;
      if (blk) blk.classList.add('off');
    }
    for (const d of [modeDD, algoDD, initDD, interDD]) d && d.setDisabled(true);
    const tc = $('tcBtn'); if (tc) tc.disabled = true; // кнопка «T = T_c» — теж параметр
  } else {
    for (const k of LOCKABLE) {
      const sl = $(k + '_slider'), blk = $('blk_' + k);
      if (sl) sl.disabled = false;
      if (blk) blk.classList.remove('off');
    }
    for (const d of [modeDD, algoDD, initDD, interDD]) d && d.setDisabled(false);
    const tc = $('tcBtn'); if (tc) tc.disabled = false;
    refreshControls(); // повертає доступність за режимом; applyInteraction знову блокує h при J < 0
  }
}
function refreshControls() {
  const m = state.mode;
  const on = { T: m !== 'scan', h: m !== 'fss', therm: m === 'equil', T1: m === 'scan', T2: m === 'scan', dT: m === 'scan', neq: m !== 'equil', nmeas: m !== 'equil', Lmax: m === 'fss', L: m !== 'fss' };
  for (const [k, v] of Object.entries(on)) { $(k + '_slider').disabled = !v; $('blk_' + k).classList.toggle('off', !v); }
  applyInteraction(); // блокування h при J < 0 діє в усіх режимах і після кожного перемикання
}
function leaveClusterView(def) {
  if (state.latView !== 'cluster') return;
  state.latView = def;
  document.querySelectorAll('#latToggle button').forEach(x => x.classList.toggle('active', x.dataset.view === def));
  state.needsRedraw = true;
}
function mountDropdowns() {
  modeDD = buildCustomDropdown({ options: MODE_OPTIONS, value: state.mode, onChange: v => {
    state.mode = v;
    if (v !== 'equil' && state.algo !== 'wolff') { state.algo = 'wolff'; algoDD.setValue('wolff'); }
    if (v === 'fss') { state.T = TC3; $('T_slider').value = TC3; $('T_val').textContent = TC3.toFixed(4); state.h = 0; $('h_slider').value = 0; $('h_val').textContent = '0.000'; }
    refreshControls(); doReset();
  }});
  $('modeMount').appendChild(modeDD.element);
  algoDD = buildCustomDropdown({ options: ALGO_OPTIONS, value: state.algo, onChange: v => { state.algo = v; if (v !== 'wolff') leaveClusterView('cube'); if (state.mode === 'equil') { state.sweeps = 0; state.tH = []; state.eH = []; state.mH = []; state.histStride = 1; resetStats(); } else doReset(); state.needsRedraw = true; } });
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
  // Рівновага: конфігурація зберігається, статистика — наново. Скан і скейлінг
  // перезапускаються повністю: інші T чи h — інший експеримент.
  if (state.mode === 'equil') {
    state.sim.h = state.h; state.sim.recompute();
    state.sweeps = 0; state.tH = []; state.eH = []; state.mH = []; state.histStride = 1; resetStats(); pushHistory();
    state.needsRedraw = true;
  } else doReset();
}
function bindUI() {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b => b.addEventListener('click', () => switchPage(b.dataset.page)));
  $('startBtn').addEventListener('click', () => {
    if ((state.mode === 'scan' && state.scan && state.scan.done) || (state.mode === 'fss' && state.fss && state.fss.done)) doReset();
    state.running = true; updateStatusPill();
    setParamsLocked(true); // параметри заблоковано до «Скинути»
  });
  $('pauseBtn').addEventListener('click', () => { state.running = false; state.needsRedraw = true; updateStatusPill(); });
  $('resetBtn').addEventListener('click', doReset);
  $('csvBtn').addEventListener('click', exportCSV);
  $('clearScanBtn').addEventListener('click', () => { const cur = state.mode === 'scan' && state.scan && !state.scan.done ? state.series[state.series.length - 1] : null; state.series = cur ? [cur] : []; state.needsRedraw = true; });
  $('tcBtn').addEventListener('click', () => { state.T = TC3; $('T_slider').value = TC3; $('T_val').textContent = TC3.toFixed(4); if (state.mode === 'fss' && state.fss) state.fss.T = TC3; restartMeasurement(); });
  $('cut_slider').addEventListener('input', () => { state.cut = +$('cut_slider').value; $('cut_val').textContent = `${state.cut} / ${state.sim.L}`; state.needsRedraw = true; });
  const toggles = [['latToggle', 'latView'], ['histToggle', 'histView'], ['scanToggle', 'scanView'], ['fssToggle', 'fssView']];
  for (const [id, key] of toggles) document.querySelectorAll(`#${id} button`).forEach(b => b.addEventListener('click', () => {
    if (id === 'latToggle' && b.dataset.view === 'cluster' && state.algo !== 'wolff') {
      if (window.labToast) labToast(b, 'Кластери будує лише алгоритм Вольффа');
      return;
    }
    document.querySelectorAll(`#${id} button`).forEach(x => x.classList.toggle('active', x === b)); state[key] = b.dataset.view; state.needsRedraw = true;
    if (!state.running) updateAll(true);
  }));
  const pngs = { pngLatBtn: 'latCanvas', pngEBtn: 'eGraph', pngMBtn: 'mGraph', pngHBtn: 'hGraph', pngGBtn: 'gGraph', pngScanBtn: 'scanGraph', pngFssBtn: 'fssGraph' };
  for (const [b, c] of Object.entries(pngs)) $(b).addEventListener('click', () => {
    const cv = $(c);
    const url = window.labExportShot ? labExportShot(cv, () => updateAll(true)) : cv.toDataURL();
    download(url, `ising3d_${c}_L${state.sim.L}.png`);
  });
  const sliders = [
    ['T', v => (+v).toFixed(2) + ' · T/T꜀ = ' + (+v / TC3).toFixed(2), v => { state.T = +v; if (state.mode === 'fss' && state.fss) state.fss.T = +v; restartMeasurement(); }],
    ['h', v => (+v).toFixed(3), v => { state.h = +v; restartMeasurement(); }],
    ['therm', v => v, v => { state.therm = +v; if (state.mode === 'equil') restartMeasurement(); else state.needsRedraw = true; }],
    ['speed', v => SPEEDS[+v] + '×', v => { state.speedIdx = +v; sweepAcc = 0; }],
    ['T1', v => (+v).toFixed(2), v => { state.T1 = +v; }], ['T2', v => (+v).toFixed(2), v => { state.T2 = +v; }], ['dT', v => (+v).toFixed(2), v => { state.dT = +v; }],
    ['neq', v => v, v => { state.neq = +v; }], ['nmeas', v => v, v => { state.nmeas = +v; }],
    ['Lmax', v => L_VALUES[+v], v => { state.LmaxIdx = +v; }]
  ];
  for (const [k, fmt, set] of sliders) $(k + '_slider').addEventListener('input', () => { const v = $(k + '_slider').value; $(k + '_val').textContent = fmt(v); set(v); });
  $('L_slider').addEventListener('input', () => { $('L_val').textContent = L_VALUES[+$('L_slider').value]; });
  $('L_slider').addEventListener('change', () => { state.Lidx = +$('L_slider').value; doReset(); });
  attachInfoTooltips();
  window.addEventListener('resize', () => { state.needsRedraw = true; });
}
bindUI(); mountDropdowns(); refreshControls(); doReset(); setupDocsToc(); requestAnimationFrame(loop);
