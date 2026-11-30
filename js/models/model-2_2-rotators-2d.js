'use strict';

/* ============================================================
   ФІЗИЧНА МОДЕЛЬ — порт з vpython
   ============================================================ */

const TWO_PI = 2 * Math.PI;
const HALF_PI = Math.PI / 2;
const SQRT3_2 = Math.sqrt(3) / 2;

/* ============================================================
   ТИПИ ҐРАТКИ
   ------------------------------------------------------------
   Обидві ґратки реалізовані як N×N масив індексів (x, y) з
   періодичними межами по обох індексах. Різниця — у тому, які
   пари індексів вважаються найближчими сусідами, і у тому, які
   реальні вектори трансляції відповідають крокам по x та по y.

   Квадратна:  a₁ = (1, 0),   a₂ = (0, 1)
     сусіди:   ±(1,0), ±(0,1)                      → z = 4
     зв'язки:  (1,0), (0,1)                        → 2N² зв'язків

   Трикутна:   a₁ = (1, 0),   a₂ = (1/2, √3/2)
     сусіди:   ±(1,0), ±(0,1), ±(1,−1)             → z = 6
     зв'язки:  (1,0), (0,1), (1,−1)                → 3N² зв'язків

   Для трикутної ґратки |a₁| = |a₂| = |a₁ − a₂| = 1, тобто всі
   шість сусідів рівновіддалені — це справжня трикутна ґратка,
   а не квадратна з доданими діагоналями. Комірка періодичності
   є ромбом N·a₁ × N·a₂, що коректно замикає ґратку на тор.
   ============================================================ */

const LATTICE_DEFS = {
  square: {
    key: 'square',
    label: 'Квадратна',
    shortLabel: 'квадратна',
    z: 4,
    // Незалежні напрямки зв'язків (кожен зв'язок рахується один раз)
    bondDirs: [[1, 0], [0, 1]],
    // Вектори трансляції у реальному просторі (одиниця = стала ґратки)
    a1: [1, 0],
    a2: [0, 1]
  },
  triangular: {
    key: 'triangular',
    label: 'Трикутна',
    shortLabel: 'трикутна',
    z: 6,
    bondDirs: [[1, 0], [0, 1], [1, -1]],
    a1: [1, 0],
    a2: [0.5, SQRT3_2]
  }
};

// --- стан симуляції -----------------------------------------

const state = {
  seed: 12345,             // зерно генератора випадкових чисел
  rng: null,
  thermostat: 'langevin',  // 'langevin' — тертя + тепловий шум; 'rescale' — демонстраційне масштабування
  gamma: 1.0,              // тертя ланжевенівського термостата
  energyUnreachable: false, // корекція енергії: цільова E нижча за U
  showVortices: false,     // маркери топологічних дефектів ±1/2 (вид «Площина»)
  N: 64,                    // лінійний розмір ґратки в індексному просторі; M = N²
  lattice: 'square',        // 'square' | 'triangular'
  topo: null,               // передобчислені таблиці сусідів і зв'язків
  dt: 0.01,
  T_high: 2.0,
  T_low: 0.005,
  T_const: 0.5,
  T_init: 1.0,
  quench_steps: 6000,
  slow_cooling_steps: 80000,
  steps_per_frame: 5, speedIdx: 3,
  measure_every: 10,
  GRAIN_EPS: 0.35,

  initial_state: 'gas',
  mode: 'slow',
  after: 'free',           // що робити після температурної рампи
  showBoundaries: false,

  running: false,
  step_counter: 0,
  sim_time: 0.0,
  E_target: null,

  phi: null,
  omega: null,

  history: {
    t: [], E: [], K: [], U: [], R: [], S: [], L: [], B: [], Tm: [],
    Vp: [], Vm: [],
    E_as: [], K_as: [], U_as: [], R_as: [], S_as: [], L_as: []
  },

  // Часовий скрабер: null = live-режим, інакше — індекс у history
  scrub_index: null,
  // Crosshair: null або індекс у history (для синхронної підказки)
  hover_index: null,

  // Параметри інтерактивного тора
  torusYaw: 0.72,
  torusPitch: -0.34,
  torusZoom: 1.08,
  torusDragging: false,
  torusLastX: 0,
  torusLastY: 0
};

function totalRotators() {
  return state.N * state.N;
}

function idx2D(x, y) {
  const N = state.N;
  return ((y + N) % N) * N + ((x + N) % N);
}

function latticeDef() {
  return LATTICE_DEFS[state.lattice] || LATTICE_DEFS.square;
}

/* ------------------------------------------------------------
   ПОБУДОВА ТОПОЛОГІЇ
   Один раз на зміну N або типу ґратки будуємо плоскі Int32Array:
     nbr  — всі z сусідів кожного вузла (для прискорення);
     bond — по одному партнеру на кожен незалежний напрямок
            зв'язку (для U, різниць, ентропії, аналізу зерен).
   Це прибирає модульну арифметику з внутрішніх циклів.
   ------------------------------------------------------------ */

function buildTopology() {
  const N = state.N;
  const M = N * N;
  const def = latticeDef();
  const dirs = def.bondDirs;
  const nb = dirs.length;      // 2 (квадратна) або 3 (трикутна)
  const z = def.z;             // 4 або 6; завжди z = 2·nb

  const nbr = new Int32Array(M * z);
  const bond = new Int32Array(M * nb);

  for (let y = 0; y < N; y++) {
    for (let x = 0; x < N; x++) {
      const c = y * N + x;
      for (let d = 0; d < nb; d++) {
        const dx = dirs[d][0], dy = dirs[d][1];
        const jPlus = idx2D(x + dx, y + dy);
        const jMinus = idx2D(x - dx, y - dy);
        bond[c * nb + d] = jPlus;
        nbr[c * z + 2 * d] = jPlus;
        nbr[c * z + 2 * d + 1] = jMinus;
      }
    }
  }

  state.topo = { nbr, bond, z, nb, M, N, dirs, def };
  return state.topo;
}

function topo() {
  if (!state.topo || state.topo.N !== state.N || state.topo.def.key !== state.lattice) {
    buildTopology();
  }
  return state.topo;
}

/* ---------- утиліти масивів ---------- */

function wrapAngle2Pi(arr) {
  for (let i = 0; i < arr.length; i++) {
    arr[i] = ((arr[i] % TWO_PI) + TWO_PI) % TWO_PI;
  }
}

function nematicDifference(a, b) {
  // a - b, зведено до [-pi/2, pi/2]
  return ((a - b + HALF_PI) % Math.PI + Math.PI) % Math.PI - HALF_PI;
}

/* Генератор випадкових чисел із зерном (mulberry32 + полярний метод),
   той самий, що в 1D і 3D моделях. Однакове зерно з тими самими
   параметрами відтворює прогін точно; зерно пишеться в CSV і JSON. */
class RNG {
  constructor(seed) { this.s = seed >>> 0; this.spare = undefined; }
  uniform() {
    let t = this.s = (this.s + 0x6D2B79F5) >>> 0;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  }
  normal() {
    if (this.spare !== undefined) { const v = this.spare; this.spare = undefined; return v; }
    let x, y, q;
    do { x = 2 * this.uniform() - 1; y = 2 * this.uniform() - 1; q = x * x + y * y; }
    while (q >= 1 || q === 0);
    const f = Math.sqrt(-2 * Math.log(q) / q);
    this.spare = y * f;
    return x * f;
  }
}

/* ---------- рівняння руху ---------- */

// a_i = -∂U/∂φ_i = Σ_{j ∈ сусіди(i)} sin(2(φ_j − φ_i))
// Формула однакова для будь-якої ґратки — змінюється лише
// список сусідів: z = 4 для квадратної, z = 6 для трикутної.
function acceleration(phi) {
  const tp = topo();
  const M = tp.M, z = tp.z, nbr = tp.nbr;
  const a = new Float64Array(M);
  for (let c = 0; c < M; c++) {
    const p = phi[c];
    const base = c * z;
    let s = 0;
    for (let k = 0; k < z; k++) {
      s += Math.sin(2 * (phi[nbr[base + k]] - p));
    }
    a[c] = s;
  }
  return a;
}

// U = Σ_⟨ij⟩ sin²(φ_j − φ_i) — сума по всіх зв'язках ґратки,
// кожен зв'язок рахується рівно один раз (2N² або 3N² доданків).
function potentialEnergy(phi) {
  ensureForces(phi);
  const tp = topo();
  const M = tp.M, nb = tp.nb, bond = tp.bond;
  const c = core.c, s = core.s;
  let U = 0;
  for (let i = 0; i < M; i++) {
    const ci = c[i], si = s[i];
    const base = i * nb;
    for (let k = 0; k < nb; k++) {
      const j = bond[base + k];
      U += 1 - (ci * c[j] + si * s[j]);     // = 2·sin²(φ_j − φ_i)
    }
  }
  return 0.5 * U;
}

function kineticEnergy(omega) {
  let K = 0;
  for (let i = 0; i < omega.length; i++) K += omega[i] * omega[i];
  return 0.5 * K;
}

function totalEnergy(phi, omega) {
  return kineticEnergy(omega) + potentialEnergy(phi);
}

/* ---------- швидке ядро сил ----------
   sin 2(φ_j − φ_i) = sin 2φ_j · cos 2φ_i − cos 2φ_j · sin 2φ_i,
   тому досить один раз на крок порахувати c_i = cos 2φ_i та
   s_i = sin 2φ_i (2M викликів замість z·M синусів), а далі
     a_i = c_i · Σ_j s_j − s_i · Σ_j c_j.
   Це тотожне перетворення тієї самої формули, що в acceleration().
   З тих самих масивів без нових тригонометричних викликів
   виходять U = ½ Σ_⟨ij⟩ (1 − c_i c_j − s_i s_j) та параметр порядку Q.

   Сили наприкінці кроку ті самі, що на початку наступного, тому
   вони запам'ятовуються. Кеш дійсний лише для того масиву кутів і
   тієї топології, для яких його пораховано: новий початковий стан,
   завантажена конфігурація, інше N чи інша ґратка дають інший
   масив або іншу топологію, і сили перераховуються. Масиви
   створюються один раз на розмір ґратки, а не на кожен крок. */
const core = { M: 0, c: null, s: null, a: null, phi: null, tp: null, valid: false };

function invalidateForces() { core.valid = false; }

function computeForces(phi) {
  const tp = topo();
  const M = tp.M, z = tp.z, nbr = tp.nbr;
  if (core.M !== M) {
    core.c = new Float64Array(M);
    core.s = new Float64Array(M);
    core.a = new Float64Array(M);
    core.M = M;
  }
  const c = core.c, s = core.s, a = core.a;
  for (let i = 0; i < M; i++) {
    const p = 2 * phi[i];
    c[i] = Math.cos(p);
    s[i] = Math.sin(p);
  }
  for (let i = 0; i < M; i++) {
    const base = i * z;
    let sc = 0, ss = 0;
    for (let k = 0; k < z; k++) {
      const j = nbr[base + k];
      sc += c[j];
      ss += s[j];
    }
    a[i] = ss * c[i] - sc * s[i];
  }
  core.phi = phi; core.tp = tp; core.valid = true;
  return a;
}

function ensureForces(phi) {
  if (core.valid && core.phi === phi && core.tp === topo()) return core.a;
  return computeForces(phi);
}

// Зведення кута до [0, 2π). За крок кут зсувається мало, тому ділення
// з остачею потрібне лише тим вузлам, що вийшли за межі.
function wrapOne(p) {
  return (p >= TWO_PI || p < 0) ? ((p % TWO_PI) + TWO_PI) % TWO_PI : p;
}

function verletStep(phi, omega, dt) {
  const M = phi.length;
  const a = ensureForces(phi);
  const h = 0.5 * dt;
  for (let i = 0; i < M; i++) {
    const w = omega[i] + h * a[i];
    omega[i] = w;
    phi[i] = wrapOne(phi[i] + dt * w);
  }
  computeForces(phi);
  for (let i = 0; i < M; i++) omega[i] += h * a[i];
}

/* Крок ланжевенівської динаміки (схема BAOAB, як в 1D і 3D):
   півкроку сили, півкроку повороту, точний крок тертя й шуму
   (процес Орнштейна–Уленбека), півкроку повороту, півкроку сили.
     ω ← a·ω + √(T(1 − a²))·ξ,  a = exp(−γ·dt),  ξ ~ N(0, 1)
   Такий термостат вибирає канонічний ансамбль: розподіл швидкостей
   максвеллівський з температурою T, і кінетична енергія флуктуює,
   як і має бути, а не притискається до заданого значення. */
function langevinStep(phi, omega, dt, T, gamma, rng) {
  const M = phi.length;
  const a = ensureForces(phi);
  const h = 0.5 * dt;
  const c1 = Math.exp(-gamma * dt);
  const c2 = Math.sqrt(Math.max(0, T * (1 - c1 * c1)));
  // Вузли незалежні в межах кроку, тому B, A, O, A для кожного вузла
  // виконуються підряд; порядок випадкових чисел той самий, що й раніше.
  for (let i = 0; i < M; i++) {
    let w = omega[i] + h * a[i];
    const p = phi[i] + h * w;
    w = c1 * w + c2 * rng.normal();
    omega[i] = w;
    phi[i] = wrapOne(p + h * w);
  }
  computeForces(phi);
  for (let i = 0; i < M; i++) omega[i] += h * a[i];
}

/* ---------- температура ---------- */

/* Кінетична температура за рівнорозподілом. Плоский ротатор має один
   обертальний ступінь вільності, тому T = 2K/M = (1/M)·Σω². Це єдине
   означення в моделі: його показує панель спостережень, його пишуть
   графіки й CSV. Середня швидкість не віднімається. Початкові стани й
   демонстраційний термостат обнуляють сумарний кутовий момент, вільна
   динаміка його зберігає; ланжевенівський шум його змінює, але внесок
   загального обертання в T має порядок T/M. */
function currentTemperature(omega) {
  return 2 * kineticEnergy(omega) / omega.length;
}

function rescaleTemperature(omega, T_target) {
  let mean = 0;
  for (let i = 0; i < omega.length; i++) mean += omega[i];
  mean /= omega.length;

  let var_ = 0;
  for (let i = 0; i < omega.length; i++) {
    omega[i] -= mean;
    var_ += omega[i] * omega[i];
  }
  var_ /= omega.length;

  if (var_ > 1e-14) {
    const s = Math.sqrt(T_target / var_);
    for (let i = 0; i < omega.length; i++) omega[i] *= s;
  }
}

function rescaleToEnergy(phi, omega, E_target) {
  let mean = 0;
  for (let i = 0; i < omega.length; i++) mean += omega[i];
  mean /= omega.length;
  for (let i = 0; i < omega.length; i++) omega[i] -= mean;

  const U = potentialEnergy(phi);
  const K_current = kineticEnergy(omega);
  const K_target = E_target - U;

  if (K_target > 1e-14 && K_current > 1e-14) {
    const s = Math.sqrt(K_target / K_current);
    for (let i = 0; i < omega.length; i++) omega[i] *= s;
    return true;
  }
  // Цільова енергія нижча за потенціальну: жодне масштабування
  // швидкостей її не дасть. Стан позначається, панель спостережень
  // показує попередження.
  return false;
}

function temperatureSchedule(step, total, T_start, T_finish) {
  if (step >= total) return T_finish;
  const alpha = step / total;
  return T_start * (1 - alpha) + T_finish * alpha;
}

/* ---------- спостережувані ---------- */

function orderParameter(phi) {
  let re = 0, im = 0;
  for (let i = 0; i < phi.length; i++) {
    re += Math.cos(2 * phi[i]);
    im += Math.sin(2 * phi[i]);
  }
  re /= phi.length;
  im /= phi.length;
  return Math.sqrt(re * re + im * im);
}

/* Кількість інтервалів гістограми прив'язана до кількості різниць
   (по одній на зв'язок ґратки): b ≈ √(число зв'язків), непарне,
   щонайменше 5. Непарність ставить центр середнього інтервалу на
   Δφ = 0, тож упорядкована ґратка дає S ≈ 0, а рівномірний безлад —
   S, близьку до 1, незалежно від M. */
function entropyBins(nDiffs) {
  return Math.max(5, 2 * Math.floor(Math.sqrt(nDiffs) / 2) + 1);
}

/* Аналіз структури за один прохід по зв'язках ґратки. Нематична
   різниця кутів рахується один раз на зв'язок і одразу йде в три
   величини: гістограму для «міри безладу» S, кількість порогових меж
   і об'єднання вузлів у області (система неперетинних множин зі
   стисненням шляхів і об'єднанням за розміром). Збережені різниці
   далі дають і кількість топологічних дефектів: обхід елементарної
   комірки складається з тих самих зв'язків, лише з потрібним знаком
   (нематична різниця антисиметрична). Робочі масиви живуть між
   вимірюваннями. */
const ana = { M: 0, nBonds: 0, parent: null, size: null, hist: null, d: null };

function analyzeStructure(phi, eps) {
  const tp = topo();
  const M = tp.M, nb = tp.nb, bond = tp.bond;
  const nBonds = M * nb;
  const bins = entropyBins(nBonds);
  if (ana.M !== M) {
    ana.parent = new Int32Array(M);
    ana.size = new Int32Array(M);
    ana.M = M;
  }
  if (!ana.hist || ana.hist.length !== bins) ana.hist = new Int32Array(bins);
  if (ana.nBonds !== nBonds) { ana.d = new Float64Array(nBonds); ana.nBonds = nBonds; }
  const parent = ana.parent, size = ana.size, hist = ana.hist, D = ana.d;
  hist.fill(0);
  for (let i = 0; i < M; i++) { parent[i] = i; size[i] = 1; }

  const lo = -HALF_PI;
  const step = Math.PI / bins;
  let boundaries = 0;
  for (let c = 0; c < M; c++) {
    const p = phi[c];
    const base = c * nb;
    for (let k = 0; k < nb; k++) {
      const j = bond[base + k];
      const d = ((phi[j] - p + HALF_PI) % Math.PI + Math.PI) % Math.PI - HALF_PI;
      D[base + k] = d;
      let idx = Math.floor((d - lo) / step);
      if (idx < 0) idx = 0;
      if (idx >= bins) idx = bins - 1;
      hist[idx]++;
      if (Math.abs(d) > eps) { boundaries++; continue; }
      // вузли c та j в одній області
      let ra = c, rb = j;
      while (parent[ra] !== ra) { parent[ra] = parent[parent[ra]]; ra = parent[ra]; }
      while (parent[rb] !== rb) { parent[rb] = parent[parent[rb]]; rb = parent[rb]; }
      if (ra === rb) continue;
      if (size[ra] < size[rb]) { const t = ra; ra = rb; rb = t; }
      parent[rb] = ra;
      size[ra] += size[rb];
    }
  }

  // «Міра безладу»: нормована ентропія гістограми різниць.
  let S = 0;
  for (let i = 0; i < bins; i++) {
    if (hist[i] > 0) {
      const q = hist[i] / nBonds;
      S -= q * Math.log(q);
    }
  }
  S /= Math.log(bins);

  // Середня площа області, зважена за площею: <A>_a = Σ A² / M.
  // На відміну від простого середнього M / k, вона надає більшу вагу
  // великим областям і майже не реагує на численні дрібні області при
  // високій температурі. L — лінійний розмір (сторона у клітинках).
  let sumA2 = 0;
  for (let i = 0; i < M; i++) if (parent[i] === i) sumA2 += size[i] * size[i];

  // Топологічні дефекти ±1/2: сума різниць уздовж контуру комірки,
  // q = Σ / 2π. D[c·nb + k] — різниця «сусід у напрямку k мінус вузол c».
  let plus = 0, minus = 0;
  if (nb === 2) {
    for (let c = 0; c < M; c++) {
      const c10 = bond[2 * c], c01 = bond[2 * c + 1];
      const q = (D[2 * c] + D[2 * c10 + 1] - D[2 * c01] - D[2 * c + 1]) / TWO_PI;
      if (q > 0.25) plus++; else if (q < -0.25) minus++;
    }
  } else {
    for (let c = 0; c < M; c++) {
      const c10 = bond[3 * c], c01 = bond[3 * c + 1];
      const diag = D[3 * c01 + 2];                 // φ(c10) − φ(c01)
      const q1 = (D[3 * c] - diag - D[3 * c + 1]) / TWO_PI;
      const q2 = (D[3 * c10 + 1] - D[3 * c01] + diag) / TWO_PI;
      if (q1 > 0.25) plus++; else if (q1 < -0.25) minus++;
      if (q2 > 0.25) plus++; else if (q2 < -0.25) minus++;
    }
  }

  return { S, boundaries, L: Math.sqrt(sumA2 / M), plus, minus };
}

/* ---------- топологічні дефекти ----------
   Нематичне поле обходиться навколо елементарної комірки; сума
   нематично зведених різниць кутів уздовж замкненого контуру кратна π,
   і заряд q = Σ/2π набуває значень 0, ±1/2 (±1 для квадратної комірки
   можливий, але нестійкий). Для квадратної ґратки контур — комірка з
   чотирьох вузлів, для трикутної — два елементарні трикутники на
   вузол. Повертає кількості додатних і від'ємних дефектів, а з
   collect=true — ще й їх позиції в координатах ґратки. */
function computeVortices(phi, collect = false) {
  const tp = topo();
  const N = tp.N, M = tp.M, nb = tp.nb, bond = tp.bond;
  const tri = state.lattice === 'triangular';
  let plus = 0, minus = 0;
  const pts = collect ? [] : null;
  const nd = nematicDifference;
  // Сусіди беруться з таблиці зв'язків: напрямок 0 — крок по x,
  // напрямок 1 — крок по y (періодичність уже врахована в таблиці).
  for (let c00 = 0; c00 < M; c00++) {
    const c10 = bond[c00 * nb], c01 = bond[c00 * nb + 1], c11 = bond[c10 * nb + 1];
    const p00 = phi[c00], p10 = phi[c10], p01 = phi[c01], p11 = phi[c11];
    if (!tri) {
      const q = (nd(p10, p00) + nd(p11, p10) + nd(p01, p11) + nd(p00, p01)) / TWO_PI;
      if (q > 0.25) plus++; else if (q < -0.25) minus++; else continue;
      if (pts) pts.push({ x: (c00 % N) + 0.5, y: ((c00 / N) | 0) + 0.5, q });
    } else {
      // трикутник (c00, c10, c01) і трикутник (c10, c11, c01)
      const d01_10 = nd(p01, p10);
      const q1 = (nd(p10, p00) + d01_10 + nd(p00, p01)) / TWO_PI;
      const q2 = (nd(p11, p10) + nd(p01, p11) + nd(p10, p01)) / TWO_PI;
      if (q1 > 0.25 || q1 < -0.25) {
        if (q1 > 0) plus++; else minus++;
        if (pts) pts.push({ x: (c00 % N) + 1 / 3, y: ((c00 / N) | 0) + 1 / 3, q: q1 });
      }
      if (q2 > 0.25 || q2 < -0.25) {
        if (q2 > 0) plus++; else minus++;
        if (pts) pts.push({ x: (c00 % N) + 2 / 3, y: ((c00 / N) | 0) + 2 / 3, q: q2 });
      }
    }
  }
  return { plus, minus, pts };
}

function asymptoticAverage(data, fraction = 0.2) {
  if (data.length === 0) return 0;
  const m = Math.max(1, Math.floor(data.length * fraction));
  let s = 0;
  for (let i = data.length - m; i < data.length; i++) s += data[i];
  return s / m;
}

/* ---------- ініціалізація ---------- */

function gaussian(mu, sigma) {
  return mu + sigma * state.rng.normal();
}

function initializeGas(N, T) {
  const M = N * N;
  const phi = new Float64Array(M);
  const omega = new Float64Array(M);
  for (let i = 0; i < M; i++) {
    phi[i] = state.rng.uniform() * Math.PI;
    omega[i] = gaussian(0, Math.sqrt(T));
  }
  rescaleTemperature(omega, T);
  return { phi, omega };
}

function initializeCrystal(N, T, noise = 0.03) {
  const M = N * N;
  const phi = new Float64Array(M);
  const omega = new Float64Array(M);
  for (let i = 0; i < M; i++) {
    phi[i] = noise * gaussian(0, 1);
    omega[i] = gaussian(0, Math.sqrt(T));
  }
  rescaleTemperature(omega, T);
  return { phi, omega };
}

function initializePolycrystal(N, T, grainsPerSide = 4, noise = 0.04) {
  const M = N * N;
  const phi = new Float64Array(M);
  const omega = new Float64Array(M);
  const G = Math.max(2, Math.min(grainsPerSide, Math.floor(N / 2)));
  const orientations = [];
  for (let g = 0; g < G * G; g++) orientations.push(state.rng.uniform() * Math.PI);

  for (let y = 0; y < N; y++) {
    for (let x = 0; x < N; x++) {
      const gx = Math.min(G - 1, Math.floor(x * G / N));
      const gy = Math.min(G - 1, Math.floor(y * G / N));
      phi[idx2D(x, y)] = orientations[gy * G + gx] + noise * gaussian(0, 1);
    }
  }
  for (let i = 0; i < M; i++) omega[i] = gaussian(0, Math.sqrt(T));
  rescaleTemperature(omega, T);
  return { phi, omega };
}

function makeInitialState() {
  // Топологію перебудовуємо ПЕРЕД створенням масивів: від неї залежать
  // потенціальна енергія і прискорення, які викликаються вже під час
  // ініціалізації (наприклад, при нормуванні на задану енергію).
  buildTopology();
  state.rng = new RNG(state.seed);

  // Початкова температура швидкостей залежить НЕ від типу стану,
  // а від режиму, який буде застосовано. Інакше виходить фізично некоректний старт:
  // наприклад, "кристал + загартовування" дав би швидкості при T_low, які на першому ж
  // кроці стрибнули б до T_high, бо загартовування починається саме звідти.
  let T_start;
  if (state.mode === 'heat' || state.mode === 'heat_quench') {
    // Режими нагрівання стартують при T_low
    T_start = state.T_low;
  } else if (state.mode === 'quench' || state.mode === 'slow') {
    // Режими охолодження стартують при T_high
    T_start = state.T_high;
  } else if (state.mode === 'const_T') {
    // У режимі сталої температури — одразу при T_const
    T_start = state.T_const;
  } else {
    // free, const_E: користувач явно задає початкову температуру через T_init
    T_start = state.T_init;
  }

  let r;
  if (state.initial_state === 'crystal') {
    r = initializeCrystal(state.N, T_start);
  } else if (state.initial_state === 'polycrystal') {
    r = initializePolycrystal(state.N, T_start);
  } else {
    r = initializeGas(state.N, T_start);
  }
  state.phi = r.phi;
  state.omega = r.omega;
  wrapAngle2Pi(state.phi);
  invalidateForces();
}

/* ============================================================
   ВІЗУАЛІЗАЦІЯ — ROTATORS CANVAS (площина ↔ тор)
   ============================================================ */

const rotorsCanvas = document.getElementById('rotorsCanvas');
const rotorsCtx = rotorsCanvas.getContext('2d');

// Стан режиму перегляду
let viewMode = 'plane';            // 'plane' | 'torus'

function hsv2rgb(h, s, v) {
  // h, s, v in [0, 1]
  const i = Math.floor(h * 6);
  const f = h * 6 - i;
  const p = v * (1 - s);
  const q = v * (1 - f * s);
  const t = v * (1 - (1 - f) * s);
  let r, g, b;
  switch (i % 6) {
    case 0: r = v; g = t; b = p; break;
    case 1: r = q; g = v; b = p; break;
    case 2: r = p; g = v; b = t; break;
    case 3: r = p; g = q; b = v; break;
    case 4: r = t; g = p; b = v; break;
    case 5: r = v; g = p; b = q; break;
  }
  return `rgb(${Math.round(r*255)},${Math.round(g*255)},${Math.round(b*255)})`;
}

function angleColor(phi) {
  const hue = ((phi % Math.PI) + Math.PI) % Math.PI / Math.PI;
  return hsv2rgb(hue, 0.78, 0.92);
}

/* ------------------------------------------------------------
   Пакетне малювання поля директорів.
   Замість save/beginPath/stroke на КОЖЕН вузол сегменти збираються
   у колірні біни, і на кожен бін іде одна операція stroke. На ґратці
   96×96 це знімає близько ста тисяч операцій канви.
   ------------------------------------------------------------ */
// Довжина риски у частках кроку ґратки. 1.0 — сусідні риски стикаються
// кінцями, більше — перекриваються й зливаються в суцільні лінії потоку.
let ARM_FRACTION = 1.15;

const FIELD_BINS = 72;
const FIELD_COLORS = Array.from({ length: FIELD_BINS },
  (_, b) => hsv2rgb((b + 0.5) / FIELD_BINS, 0.78, 0.92));

function drawRotorField(ctx, count, xOf, yOf, phiAt, armLen, lineW, alpha, nodeR) {
  const half = armLen * 0.5;
  const bins = new Array(FIELD_BINS);
  for (let b = 0; b < FIELD_BINS; b++) bins[b] = [];
  for (let i = 0; i < count; i++) {
    const p = phiAt(i);
    const u = (((p % Math.PI) + Math.PI) % Math.PI) / Math.PI;   // період π
    let b = (u * FIELD_BINS) | 0;
    if (b >= FIELD_BINS) b = FIELD_BINS - 1;
    const dx = half * Math.cos(p), dy = -half * Math.sin(p);
    const x = xOf(i), y = yOf(i);
    bins[b].push(x - dx, y - dy, x + dx, y + dy);
  }
  ctx.save();
  ctx.globalAlpha = alpha;
  ctx.lineWidth = lineW;
  ctx.lineCap = 'round';
  for (let b = 0; b < FIELD_BINS; b++) {
    const a = bins[b];
    if (a.length === 0) continue;
    ctx.strokeStyle = FIELD_COLORS[b];
    ctx.beginPath();
    for (let k = 0; k < a.length; k += 4) {
      ctx.moveTo(a[k], a[k + 1]);
      ctx.lineTo(a[k + 2], a[k + 3]);
    }
    ctx.stroke();
  }
  // Вузлові точки лишаються тільки на рідкій ґратці: при дрібному кроці
  // вони зливаються в чорний растр і забивають колір.
  if (nodeR > 0 && armLen > 10) {
    ctx.fillStyle = '#1d1d1f';
    ctx.beginPath();
    for (let i = 0; i < count; i++) {
      const x = xOf(i), y = yOf(i);
      ctx.moveTo(x + nodeR, y);
      ctx.arc(x, y, nodeR, 0, TWO_PI);
    }
    ctx.fill();
  }
  ctx.restore();
}

function setupCanvasHiDPI(canvas, ctx) {
  const dpr = window.devicePixelRatio || 1;
  const rect = canvas.getBoundingClientRect();
  canvas.width = Math.floor(rect.width * dpr);
  canvas.height = Math.floor(rect.height * dpr);
  ctx.setTransform(1, 0, 0, 1, 0, 0);
  ctx.scale(dpr, dpr);
  return { w: rect.width, h: rect.height };
}

/* ---------- знімки для скрабера: квантування і бюджет ----------
   Кожен знімок — Uint16Array: кут квантується кроком 2π/65536
   (≈ 10⁻⁴ рад, на око нерозрізненно), що вчетверо менше за Float64.
   Загальний обсяг кадрів обмежено SNAPSHOT_BUDGET; як саме вони
   проріджуються — див. «кадри історії» нижче. Числові ряди історії
   від цього не залежать. */
const SNAPSHOT_BUDGET = 96 * 1024 * 1024;   // байтів на всі знімки
const PHI_Q = 65536 / TWO_PI;
const PHI_DQ = TWO_PI / 65536;

function quantizeSnapshot(phi) {
  const q = new Uint16Array(phi.length);
  for (let i = 0; i < phi.length; i++) {
    q[i] = Math.round((((phi[i] % TWO_PI) + TWO_PI) % TWO_PI) * PHI_Q) & 65535;
  }
  return q;
}

/* ---------- кадри історії (повзунок часу, відео) ----------
   Кадри зберігаються окремо від числових рядів історії і завжди
   рівномірно за модельним часом. Спершу кадр пишеться на кожному
   вимірюванні. Коли вичерпано бюджет пам'яті або ліміт кількості,
   лишається кожен другий кадр, а інтервал між новими кадрами
   подвоюється — тож початок і кінець прогону зберігаються однаково
   густо. (Раніше рідшала лише стара частина, і відео та повзунок на
   початку «стояли», а в кінці йшли плавно.) Кути квантовані до
   Uint16, крок 2π/65536. */
const SNAPSHOT_MAX_FRAMES = 12000;
const snapStore = { t: [], q: [], bytes: 0, interval: 0, next: 0, override: null };

function resetSnapshots() {
  snapStore.t = []; snapStore.q = []; snapStore.bytes = 0;
  snapStore.interval = 0; snapStore.next = 0; snapStore.override = null;
}

function pushSnapshot() {
  const S = snapStore;
  const T = state.history.t;
  const t = T[T.length - 1];
  if (S.t.length > 0) {
    if (t <= S.t[S.t.length - 1]) return;
    if (S.interval > 0 && t < S.next - 1e-9 * Math.max(1, Math.abs(t))) return;
  }
  const q = quantizeSnapshot(state.phi);
  S.t.push(t); S.q.push(q); S.bytes += q.byteLength;
  S.next = t + S.interval;
  if (S.bytes <= SNAPSHOT_BUDGET && S.t.length <= SNAPSHOT_MAX_FRAMES) return;
  // Проріджування: лишаються кадри з парними номерами (0, 2, 4, …).
  const n = S.t.length;
  const step = (S.t[n - 1] - S.t[0]) / (n - 1);          // поточний крок
  const nt = [], nq = [];
  let bytes = 0;
  for (let i = 0; i < n; i += 2) { nt.push(S.t[i]); nq.push(S.q[i]); bytes += S.q[i].byteLength; }
  S.t = nt; S.q = nq; S.bytes = bytes;
  S.interval = Math.max(2 * S.interval, 2 * step);
  S.next = nt[nt.length - 1] + S.interval;
}

// Номер найближчого за часом елемента у зростаючому масиві.
function nearestIndex(arr, t) {
  let lo = 0, hi = arr.length - 1;
  if (hi < 0) return -1;
  while (lo < hi) { const m = (lo + hi) >> 1; if (arr[m] < t) lo = m + 1; else hi = m; }
  return (lo > 0 && Math.abs(arr[lo - 1] - t) <= Math.abs(arr[lo] - t)) ? lo - 1 : lo;
}

// Який збережений кадр показувати: заданий явно (запис відео) або
// найближчий до вибраної повзунком точки історії; null — поточний стан.
function snapshotForDisplay() {
  const S = snapStore;
  if (S.override !== null) return S.q[S.override] || null;
  if (state.scrub_index === null) return null;
  // остання точка історії — це поточний стан
  if (state.scrub_index >= state.history.t.length - 1) return null;
  const t = state.history.t[state.scrub_index];
  const k = t === undefined ? -1 : nearestIndex(S.t, t);
  return k < 0 ? null : S.q[k];
}

const _snapCache = { src: null, arr: null };

function renderPhi() {
  const q = snapshotForDisplay();
  if (!q) return state.phi;
  if (_snapCache.src === q) return _snapCache.arr;
  const arr = new Float64Array(q.length);
  for (let i = 0; i < q.length; i++) arr[i] = q[i] * PHI_DQ;
  _snapCache.src = q; _snapCache.arr = arr;
  return arr;
}

function drawRotorArrow(ctx, x, y, phi, armLen, arrowW, alpha = 1, nodeR = 2) {
  const dxArrow = armLen * Math.cos(phi);
  const dyArrow = -armLen * Math.sin(phi);
  const color = angleColor(phi);

  ctx.save();
  ctx.globalAlpha = alpha;

  // тінь під ротатором — як у 1D-версії.
  // nodeR масштабується зі щільністю ґратки: у 2D при N=22 вузлів
  // у 20+ разів більше, ніж у 1D, тож фіксовані 2.5 px перетворювали
  // вузли на суцільну чорну сітку, яка забивала кольорове поле.
  // nodeR = 0 повністю прибирає точки (використовується для примар).
  if (nodeR > 0) {
    ctx.fillStyle = 'rgba(0,0,0,0.4)';
    ctx.beginPath();
    ctx.arc(x, y, nodeR * 1.25, 0, TWO_PI);
    ctx.fill();
  }

  // Риска симетрична відносно вузла і БЕЗ наконечника.
  // Директор не має голови й хвоста: φ і φ+π — той самий фізичний стан.
  // Зі стрілкою вони малювались у протилежні боки, і в упорядкованому
  // домені половина стрілок дивилась назустріч іншій половині.
  ctx.strokeStyle = color;
  ctx.lineWidth = arrowW;
  ctx.lineCap = 'round';
  ctx.beginPath();
  ctx.moveTo(x - dxArrow * 0.5, y - dyArrow * 0.5);
  ctx.lineTo(x + dxArrow * 0.5, y + dyArrow * 0.5);
  ctx.stroke();

  // центральна точка
  if (nodeR > 0) {
    ctx.fillStyle = '#1d1d1f';
    ctx.beginPath();
    ctx.arc(x, y, nodeR, 0, TWO_PI);
    ctx.fill();
  }

  ctx.restore();
}

/* ------------------------------------------------------------
   ГЕОМЕТРІЯ ҐРАТКИ У ПЛОЩИНІ
   Позиція вузла (x, y) у реальному просторі: r = x·a₁ + y·a₂.
   Для квадратної це звичайна сітка; для трикутної — ромбічна
   комірка з рядками, зсунутими на пів сталої ґратки, і
   міжрядковою відстанню √3/2. Вісь y на канві спрямована вниз.
   ------------------------------------------------------------ */

function latticeGeometry() {
  const N = state.N;
  const def = latticeDef();
  const a1 = def.a1, a2 = def.a2;
  const M = N * N;

  const px = new Float64Array(M);
  const py = new Float64Array(M);
  let minX = Infinity, maxX = -Infinity, minY = Infinity, maxY = -Infinity;

  for (let y = 0; y < N; y++) {
    for (let x = 0; x < N; x++) {
      const c = y * N + x;
      const rx = x * a1[0] + y * a2[0];
      const ry = x * a1[1] + y * a2[1];
      px[c] = rx;
      py[c] = ry;
      if (rx < minX) minX = rx;
      if (rx > maxX) maxX = rx;
      if (ry < minY) minY = ry;
      if (ry > maxY) maxY = ry;
    }
  }

  // Пів сталої ґратки запасу з кожного боку — щоб стрілки та
  // маркери меж на краю комірки не обрізались.
  return {
    px, py, minX, minY,
    boxW: (maxX - minX) + 1,
    boxH: (maxY - minY) + 1,
    a1, a2, def
  };
}

/* ------------------------------------------------------------
   ПЕРІОДИЧНА ОБЛЯМІВКА (примарні образи сусідніх комірок)
   ------------------------------------------------------------
   Малювати лише саму комірку — навіть у правильній ромбічній
   геометрії — має один недолік: на екрані вона виглядає як
   довільна скошена фігура, що просто обривається на краю.
   Насправді ж ґратка нескінченно періодична: комірка стикується
   сама з собою через a₁ та a₂.

   Щоб це було видно ОКОМ, а не лише знати з документації, навколо
   основної комірки малюємо вузьку смугу (margin рядів) примарних
   образів сусідніх періодичних копій — по одному ряду з кожного
   боку та в кожному куті (8 напрямків трансляції). Це саме те,
   що означає «періодичні умови» на малюнку: візерунок помітно
   продовжується за межу, а не обривається.

   Свідомий компроміс: беремо тільки прикордонний шар (margin=1
   лінія), а не повні копії ґратки. Повні копії (як у «варіанті 4»
   з попереднього обговорення) коштують дорого — при N=22 стрілки
   зменшилися б у ~2 рази. Один прикордонний ряд коштує 4-15%
   розміру стрілок (менше для великих N, де це й непомітно) і
   вже достатньо демонструє неперервність — оцінка перевірена
   чисельно перед реалізацією.
   ------------------------------------------------------------ */

const GHOST_MARGIN = 1;   // один ряд примарних образів сусідніх періодичних копій

function buildGhostHalo(geo) {
  const N = state.N;
  const a1 = geo.a1, a2 = geo.a2;
  const margin = GHOST_MARGIN;
  const offsets = [
    [1, 0], [-1, 0], [0, 1], [0, -1],
    [1, 1], [-1, -1], [1, -1], [-1, 1]
  ];

  const cap = 4 * margin * N + 4 * margin * margin;
  const src = new Int32Array(cap);
  const gx = new Float64Array(cap);
  const gy = new Float64Array(cap);
  let n = 0;

  let minX = geo.minX, maxX = geo.minX + geo.boxW - 1;
  let minY = geo.minY, maxY = geo.minY + geo.boxH - 1;

  for (const [mx, my] of offsets) {
    const xLo = mx === 1 ? 0 : (mx === -1 ? N - margin : 0);
    const xHi = mx === 1 ? margin : N;
    const yLo = my === 1 ? 0 : (my === -1 ? N - margin : 0);
    const yHi = my === 1 ? margin : N;
    const dxN = mx * N * a1[0] + my * N * a2[0];
    const dyN = mx * N * a1[1] + my * N * a2[1];
    for (let y = yLo; y < yHi; y++) {
      for (let x = xLo; x < xHi; x++) {
        const c = y * N + x;
        const px = geo.px[c] + dxN, py = geo.py[c] + dyN;
        src[n] = c; gx[n] = px; gy[n] = py; n++;
        if (px < minX) minX = px; if (px > maxX) maxX = px;
        if (py < minY) minY = py; if (py > maxY) maxY = py;
      }
    }
  }

  return {
    src, x: gx, y: gy, count: n, margin,
    minX, minY, boxW: (maxX - minX) + 1, boxH: (maxY - minY) + 1
  };
}

function drawPlaneRotators(phiToRender, w, h) {
  const N = state.N;
  const tp = topo();
  const nb = tp.nb, bond = tp.bond, dirs = tp.dirs;
  const geo = latticeGeometry();
  const halo = buildGhostHalo(geo);
  const pad = 26;

  // Масштаб рахуємо по об'єднаній рамці "комірка + облямівка" —
  // тоді жоден примарний образ не обрізається краєм канви.
  const boxW = Math.max(geo.boxW, halo.boxW);
  const boxH = Math.max(geo.boxH, halo.boxH);
  const minX = Math.min(geo.minX, halo.minX);
  const minY = Math.min(geo.minY, halo.minY);

  const s = Math.max(
    1,
    Math.min((w - 2 * pad) / boxW, (h - 2 * pad) / boxH)
  );
  const ox = (w - boxW * s) / 2 + (0.5 - minX) * s;
  const oy = (h - boxH * s) / 2 + (0.5 - minY) * s;

  const cxOf = c => ox + geo.px[c] * s;
  const cyOf = c => oy + geo.py[c] * s;
  const gcxOf = i => ox + halo.x[i] * s;
  const gcyOf = i => oy + halo.y[i] * s;

  // Розмір вузлової точки масштабуємо зі щільністю ґратки.
  const nodeR = Math.max(0.6, Math.min(s * 0.06, 2));

  // --- Примарна облямівка -------------------------------------
  // Приглушені ротатори сусідніх періодичних копій. Малюємо їх
  // ПЕРШИМИ, під основною ґраткою, і БЕЗ вузлових точок — так
  // вони читаються як фон, що продовжується, а не як ще один
  // шар даних, що конкурує з реальними ротаторами.
  // Прозорість треба передавати САМЕ параметром: drawRotorArrow
  // всередині робить ctx.globalAlpha = alpha, а globalAlpha у canvas
  // абсолютна, а не множиться на зовнішню — тож зовнішнє значення
  // було б мовчки перезаписане на 1, і примари малювались би на
  // повній непрозорості, нічим не відрізняючись від реальних вузлів.
  const ghostArmLen = Math.min(s * ARM_FRACTION, 46) * 0.85;
  const ghostArrowW = Math.max(1, Math.min(s * 0.18, 4) * 0.75);
  drawRotorField(rotorsCtx, halo.count, gcxOf, gcyOf,
    i => phiToRender[halo.src[i]], ghostArmLen, ghostArrowW, 0.28, 0);

  // --- Зв'язки ґратки ---------------------------------------
  // Малюємо саме зв'язки, а не комірки: енергія взаємодії живе
  // на зв'язках, тож для трикутної ґратки одразу видно шість
  // напрямків, а для квадратної — чотири. Зв'язки, що виходять
  // за межу основної комірки, тепер НЕ пропускаються — вони
  // ведуть до примарного образу сусіда, тому періодичність видно
  // буквально: лінія тягнеться до "продовження" ґратки, а не в
  // порожнечу. Такі зв'язки малюємо окремим, приглушеним штрихом,
  // щоб основна ґратка лишалась візуально головною.
  // На щільній ґратці зв'язки зливаються в сірий растр і конкурують
  // з даними, тому нижче певного кроку їх не малюємо взагалі.
  const showBonds = s >= 9;
  if (showBonds) {
    rotorsCtx.save();
    rotorsCtx.globalAlpha = 0.55;
    rotorsCtx.strokeStyle = '#d2d2d7';
    rotorsCtx.lineWidth = 1;
    rotorsCtx.beginPath();
    for (let y = 0; y < N; y++) {
      for (let x = 0; x < N; x++) {
        const c = y * N + x;
        for (let k = 0; k < nb; k++) {
          const nx = x + dirs[k][0];
          const ny = y + dirs[k][1];
          if (nx < 0 || nx >= N || ny < 0 || ny >= N) continue; // це зв'язок через межу — окремо нижче
          const j = bond[c * nb + k];
          rotorsCtx.moveTo(cxOf(c), cyOf(c));
          rotorsCtx.lineTo(cxOf(j), cyOf(j));
        }
      }
    }
    rotorsCtx.stroke();
    rotorsCtx.restore();
  }

  // Зв'язки через періодичну межу: тягнуться до примарного образу
  // сусіда (незгорнутий напрямок), приглушеним штрихом.
  if (showBonds && GHOST_MARGIN > 0) {
    rotorsCtx.save();
    rotorsCtx.globalAlpha = 0.3;
    rotorsCtx.strokeStyle = '#d2d2d7';
    rotorsCtx.lineWidth = 1;
    rotorsCtx.setLineDash([3, 3]);
    rotorsCtx.beginPath();
    for (let y = 0; y < N; y++) {
      for (let x = 0; x < N; x++) {
        const c = y * N + x;
        for (let k = 0; k < nb; k++) {
          const dx = dirs[k][0], dy = dirs[k][1];
          const nx = x + dx, ny = y + dy;
          if (nx >= 0 && nx < N && ny >= 0 && ny < N) continue;
          const ex = (dx * geo.a1[0] + dy * geo.a2[0]) * s;
          const ey = (dx * geo.a1[1] + dy * geo.a2[1]) * s;
          rotorsCtx.moveTo(cxOf(c), cyOf(c));
          rotorsCtx.lineTo(cxOf(c) + ex, cyOf(c) + ey);
        }
      }
    }
    rotorsCtx.stroke();
    rotorsCtx.restore();
  }



  // --- Межі зерен -------------------------------------------
  // Маркер ставиться на СЕРЕДИНІ зв'язку. Для зв'язків через
  // періодичну межу середина обчислюється з незгорнутого
  // напрямку — вона потрапляє точно між реальним ротатором і
  // його примарним образом, де їй і місце.
  if (state.showBoundaries) {
    const eps = state.GRAIN_EPS;
    const boundaryR = Math.max(0.8, Math.min(s * 0.065, 2.2));
    rotorsCtx.save();
    rotorsCtx.globalAlpha = 0.7;
    rotorsCtx.fillStyle = '#d96f6f';
    for (let y = 0; y < N; y++) {
      for (let x = 0; x < N; x++) {
        const c = y * N + x;
        for (let k = 0; k < nb; k++) {
          const j = bond[c * nb + k];
          if (Math.abs(nematicDifference(phiToRender[j], phiToRender[c])) <= eps) continue;
          const dx = dirs[k][0], dy = dirs[k][1];
          const mx = cxOf(c) + 0.5 * (dx * geo.a1[0] + dy * geo.a2[0]) * s;
          const my = cyOf(c) + 0.5 * (dx * geo.a1[1] + dy * geo.a2[1]) * s;
          rotorsCtx.beginPath();
          rotorsCtx.arc(mx, my, boundaryR, 0, TWO_PI);
          rotorsCtx.fill();
        }
      }
    }
    rotorsCtx.restore();
  }

  // --- Топологічні дефекти ±1/2 ------------------------------
  // Маркер ставиться в центрі елементарної комірки (чи трикутника),
  // навколо якої нематичне поле набігає на ±π. Колір кодує знак
  // заряду. Позиція рахується в координатах ґратки (x + ox, y + oy)
  // і переводиться в екранні через базисні вектори, як і межі.
  if (state.showVortices) {
    const V = computeVortices(phiToRender, true);
    const a1 = geo.a1, a2 = geo.a2;
    const vr = Math.max(2.4, Math.min(s * 0.3, 7));
    rotorsCtx.save();
    rotorsCtx.lineWidth = Math.max(1.1, vr * 0.32);
    for (const p of V.pts) {
      const px = ox + (p.x * a1[0] + p.y * a2[0]) * s;
      const py = oy + (p.x * a1[1] + p.y * a2[1]) * s;
      const pos = p.q > 0;
      rotorsCtx.strokeStyle = pos ? 'rgba(196, 95, 61, 0.95)' : 'rgba(0, 102, 204, 0.95)';
      rotorsCtx.fillStyle = pos ? 'rgba(196, 95, 61, 0.18)' : 'rgba(0, 102, 204, 0.18)';
      rotorsCtx.beginPath();
      rotorsCtx.arc(px, py, vr, 0, TWO_PI);
      rotorsCtx.fill();
      rotorsCtx.stroke();
      // знак заряду: горизонтальна риска, для +1/2 ще вертикальна
      rotorsCtx.beginPath();
      rotorsCtx.moveTo(px - vr * 0.5, py);
      rotorsCtx.lineTo(px + vr * 0.5, py);
      if (pos) {
        rotorsCtx.moveTo(px, py - vr * 0.5);
        rotorsCtx.lineTo(px, py + vr * 0.5);
      }
      rotorsCtx.stroke();
    }
    rotorsCtx.restore();
  }

  // --- Ротатори основної комірки -----------------------------
  // 0.88 кроку ґратки: сусідні риски майже змикаються, і поле читається
  // як суцільна текстура, а не як розсип окремих штрихів.
  const armLen = Math.min(s * ARM_FRACTION, 46);
  const arrowW = Math.max(1.1, Math.min(s * 0.18, 4));
  drawRotorField(rotorsCtx, tp.M, cxOf, cyOf, c => phiToRender[c], armLen, arrowW, 1, nodeR);
}

function rotate3D(X, Y, Z) {
  const cy = Math.cos(state.torusYaw), sy = Math.sin(state.torusYaw);
  const cp = Math.cos(state.torusPitch), sp = Math.sin(state.torusPitch);

  // yaw навколо Z
  let x1 = X * cy - Y * sy;
  let y1 = X * sy + Y * cy;
  let z1 = Z;

  // pitch навколо X
  let x2 = x1;
  let y2 = y1 * cp - z1 * sp;
  let z2 = y1 * sp + z1 * cp;

  return { x: x2, y: y2, z: z2 };
}

function project3D(p, cx, cy, scale) {
  const camera = 620;
  const depth = camera / (camera - p.z * scale * 0.08);
  return {
    x: cx + p.x * scale * depth,
    y: cy - p.y * scale * depth,
    depth
  };
}

function drawTorusRotators(phiToRender, w, h) {
  const N = state.N;
  const cx = w / 2;
  const cy = h / 2;
  const R = 1.0;
  const r = 0.36;
  const scale = Math.min(w, h) * 0.245 * state.torusZoom;

  // Каркас тора — допоміжна сітка для розуміння періодичних меж.
  rotorsCtx.strokeStyle = '#d2d2d7';
  rotorsCtx.lineWidth = 1;
  for (let k = 0; k < 7; k++) {
    const vv = k / 7 * TWO_PI;
    rotorsCtx.beginPath();
    for (let s = 0; s <= 180; s++) {
      const u = s / 180 * TWO_PI;
      const X = (R + r * Math.cos(vv)) * Math.cos(u);
      const Y = (R + r * Math.cos(vv)) * Math.sin(u);
      const Z = r * Math.sin(vv);
      const q = project3D(rotate3D(X, Y, Z), cx, cy, scale);
      if (s === 0) rotorsCtx.moveTo(q.x, q.y);
      else rotorsCtx.lineTo(q.x, q.y);
    }
    rotorsCtx.stroke();
  }
  for (let k = 0; k < 5; k++) {
    const uu = k / 5 * TWO_PI;
    rotorsCtx.beginPath();
    for (let s = 0; s <= 120; s++) {
      const v = s / 120 * TWO_PI;
      const X = (R + r * Math.cos(v)) * Math.cos(uu);
      const Y = (R + r * Math.cos(v)) * Math.sin(uu);
      const Z = r * Math.sin(v);
      const q = project3D(rotate3D(X, Y, Z), cx, cy, scale);
      if (s === 0) rotorsCtx.moveTo(q.x, q.y);
      else rotorsCtx.lineTo(q.x, q.y);
    }
    rotorsCtx.stroke();
  }

  // Відображення (x, y) → (u, v) = (2πx/N, 2πy/N) точно відтворює
  // топологію періодичної комірки для ОБОХ ґраток: ототожнюються
  // саме ті вузли, які ототожнює періодичність. Для трикутної
  // ґратки ромбічна комірка при цьому «розпрямляється», тому
  // реальну трикутну геометрію треба дивитись у режимі «Площина»,
  // а тор показує зв'язність і відсутність країв.
  const pts = [];
  for (let y = 0; y < N; y++) {
    const v = y / N * TWO_PI;
    for (let x = 0; x < N; x++) {
      const u = x / N * TWO_PI;
      const X = (R + r * Math.cos(v)) * Math.cos(u);
      const Y = (R + r * Math.cos(v)) * Math.sin(u);
      const Z = r * Math.sin(v);
      const rot = rotate3D(X, Y, Z);
      const pr = project3D(rot, cx, cy, scale);
      pts.push({ x, y, px: pr.x, py: pr.y, z: rot.z, depth: pr.depth, phi: phiToRender[idx2D(x, y)] });
    }
  }
  pts.sort((a, b) => a.z - b.z);

  const eps = state.GRAIN_EPS;
  const tpT = topo();
  const tpNb = tpT.nb, tpBond = tpT.bond;
  const baseLen = Math.min(Math.min(w, h) * 0.032, 28);
  const baseW = Math.max(1.5, Math.min(Math.min(w, h) * 0.0052, 4));

  for (const p of pts) {
    const depthNorm = Math.max(0, Math.min(1, (p.depth - 0.55) / 0.9));
    const alpha = 0.36 + 0.64 * depthNorm;
    const armLen = baseLen * (0.74 + 0.50 * depthNorm);
    const arrowW = baseW * (0.78 + 0.55 * depthNorm);

    drawRotorArrow(rotorsCtx, p.px, p.py, p.phi, armLen, arrowW, alpha);

    const c = p.y * N + p.x;
    let bad = false;
    for (let k = 0; k < tpNb; k++) {
      if (Math.abs(nematicDifference(phiToRender[tpBond[c * tpNb + k]], phiToRender[c])) > eps) {
        bad = true;
        break;
      }
    }
    if (state.showBoundaries && bad && depthNorm > 0.35) {
      rotorsCtx.save();
      rotorsCtx.globalAlpha = alpha * 0.9;
      rotorsCtx.fillStyle = '#d96f6f';
      rotorsCtx.beginPath();
      rotorsCtx.arc(p.px, p.py, Math.max(1.2, arrowW * 0.38), 0, TWO_PI);
      rotorsCtx.fill();
      rotorsCtx.restore();
    }
  }

  rotorsCtx.fillStyle = 'rgba(110,110,115,0.88)';
  rotorsCtx.font = "12px 'Inter', system-ui, sans-serif";
  rotorsCtx.textAlign = 'center';
}

function drawRotators() {
  // Поки записується відео, поле ротаторів малює лише сам запис.
  // Звичайний цикл, повзунок, зміна розміру вікна та будь-які інші
  // виклики на цей час пропускаються, тож кадр не може змінитися між
  // малюванням і копіюванням у відео.
  if (state.videoExport && !state.videoOwnDraw) return;
  const { w, h } = setupCanvasHiDPI(rotorsCanvas, rotorsCtx);
  rotorsCtx.clearRect(0, 0, w, h);

  const phiToRender = renderPhi();
  if (!phiToRender) return;

  if (viewMode === 'torus') drawTorusRotators(phiToRender, w, h);
  else drawPlaneRotators(phiToRender, w, h);
}

function setViewMode(newMode) {
  if (newMode === viewMode) return;
  viewMode = newMode;

  document.querySelectorAll('#viewToggle button').forEach(btn => {
    btn.classList.toggle('active', btn.dataset.view === newMode);
  });

  rotorsCanvas.style.cursor = viewMode === 'torus' ? 'grab' : 'default';
  drawRotators();
}

function updateBoundaryToggleUI() {
  const btn = document.getElementById('toggleBoundariesBtn');
  const item = document.getElementById('boundaryLegendItem');
  if (!btn) return;

  // Пишемо текст лише при реальній зміні: заміна текстового вузла під
  // курсором посеред кліку ламає click у Safari.
  const label = state.showBoundaries ? 'межі: on' : 'межі: off';
  if (btn.textContent !== label) btn.textContent = label;
  btn.classList.toggle('active', state.showBoundaries);

  if (item) {
    item.style.opacity = state.showBoundaries ? '1' : '0.35';
  }
}

function updateVortexToggleUI() {
  const btn = document.getElementById('toggleVorticesBtn');
  const item = document.getElementById('vortexLegendItem');
  const label = 'вихори: ' + (state.showVortices ? 'on' : 'off');
  if (btn && btn.textContent !== label) btn.textContent = label;
  if (item) item.style.opacity = state.showVortices ? '1' : '0.35';
}

const toggleVorticesBtn = document.getElementById('toggleVorticesBtn');
if (toggleVorticesBtn) {
  toggleVorticesBtn.addEventListener('click', () => {
    state.showVortices = !state.showVortices;
    updateVortexToggleUI();
    drawRotators();
  });
}

const toggleBoundariesBtn = document.getElementById('toggleBoundariesBtn');
if (toggleBoundariesBtn) {
  toggleBoundariesBtn.addEventListener('click', () => {
    state.showBoundaries = !state.showBoundaries;
    updateBoundaryToggleUI();
    drawRotators();
  });
}


function beginTorusDrag(clientX, clientY) {
  if (viewMode !== 'torus') return;
  state.torusDragging = true;
  state.torusLastX = clientX;
  state.torusLastY = clientY;
  rotorsCanvas.style.cursor = 'grabbing';
}

function moveTorusDrag(clientX, clientY) {
  if (!state.torusDragging) return;
  const dx = clientX - state.torusLastX;
  const dy = clientY - state.torusLastY;
  state.torusLastX = clientX;
  state.torusLastY = clientY;
  state.torusYaw += dx * 0.010;
  state.torusPitch += dy * 0.010;
  state.torusPitch = Math.max(-1.35, Math.min(1.35, state.torusPitch));
  drawRotators();
}

function endTorusDrag() {
  state.torusDragging = false;
  rotorsCanvas.style.cursor = viewMode === 'torus' ? 'grab' : 'default';
  // Кнопки «межі»/«вихори» тут НЕ оновлюємо. endTorusDrag висить на
  // window 'mouseup', тобто спрацьовує і при кліку по самих кнопках —
  // між mouseup і click. Перезапис їхнього тексту в цей момент змушує
  // Safari губити click (текстовий вузол під курсором замінено), тому
  // кнопки реагували лише з 5–10-ї спроби. Chrome на це не зважає.
}

rotorsCanvas.addEventListener('mousedown', (e) => beginTorusDrag(e.clientX, e.clientY));
window.addEventListener('mousemove', (e) => moveTorusDrag(e.clientX, e.clientY));
window.addEventListener('mouseup', endTorusDrag);
rotorsCanvas.addEventListener('touchstart', (e) => {
  if (e.touches.length) beginTorusDrag(e.touches[0].clientX, e.touches[0].clientY);
}, { passive: true });
window.addEventListener('touchmove', (e) => {
  if (e.touches.length) moveTorusDrag(e.touches[0].clientX, e.touches[0].clientY);
}, { passive: true });
window.addEventListener('touchend', endTorusDrag);
rotorsCanvas.addEventListener('wheel', (e) => {
  if (viewMode !== 'torus') return;
  e.preventDefault();
  state.torusZoom *= e.deltaY < 0 ? 1.06 : 0.94;
  state.torusZoom = Math.max(0.72, Math.min(1.55, state.torusZoom));
  drawRotators();
}, { passive: false });

/* ============================================================
   ВІЗУАЛІЗАЦІЯ — ГРАФІКИ
   ============================================================ */

const energyCanvas = document.getElementById('energyGraph');
const energyCtx = energyCanvas.getContext('2d');
const obsCanvas = document.getElementById('observablesGraph');
const obsCtx = obsCanvas.getContext('2d');
const energyAsCanvas = document.getElementById('energyAsGraph');
const energyAsCtx = energyAsCanvas.getContext('2d');
const obsAsCanvas = document.getElementById('observablesAsGraph');
const obsAsCtx = obsAsCanvas.getContext('2d');

function drawAxes(ctx, w, h, padL, padR, padT, padB, xMin, xMax, yMin, yMax, yLabel) {
  // фон-сітка
  ctx.strokeStyle = '#e8e8ed';
  ctx.lineWidth = 1;
  ctx.font = "10px 'Inter', system-ui, sans-serif";
  ctx.fillStyle = '#86868b';

  const innerW = w - padL - padR;
  const innerH = h - padT - padB;

  // горизонтальні
  const yTicks = 5;
  for (let i = 0; i <= yTicks; i++) {
    const y = padT + i * innerH / yTicks;
    ctx.beginPath();
    ctx.moveTo(padL, y);
    ctx.lineTo(w - padR, y);
    ctx.stroke();
    const val = yMax - i * (yMax - yMin) / yTicks;
    ctx.textAlign = 'right';
    ctx.textBaseline = 'middle';
    ctx.fillText(val.toFixed(2), padL - 6, y);
  }

  // вертикальні
  const xTicks = 6;
  for (let i = 0; i <= xTicks; i++) {
    const x = padL + i * innerW / xTicks;
    ctx.strokeStyle = i === 0 ? '#d2d2d7' : '#e8e8ed';
    ctx.beginPath();
    ctx.moveTo(x, padT);
    ctx.lineTo(x, h - padB);
    ctx.stroke();
    const val = xMin + i * (xMax - xMin) / xTicks;
    ctx.textAlign = 'center';
    ctx.textBaseline = 'top';
    ctx.fillText(val.toFixed(1), x, h - padB + 6);
  }

  // вісьові підписи
  ctx.fillStyle = '#6e6e73';
  ctx.font = "italic 11px 'Newsreader', Georgia, serif";
  ctx.textAlign = 'center';
  ctx.textBaseline = 'bottom';
  ctx.fillText('t', w - padR + 12, h - padB + 14);

  ctx.save();
  ctx.translate(padL - 32, padT + innerH / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.textAlign = 'center';
  ctx.fillText(yLabel, 0, 0);
  ctx.restore();
}

function drawSeries(ctx, data, history_t, color_, xMin, xMax, yMin, yMax,
                    padL, padR, padT, padB, w, h, dash) {
  if (data.length < 2) return;
  const innerW = w - padL - padR;
  const innerH = h - padT - padB;

  ctx.save();
  if (dash) ctx.setLineDash(dash);
  ctx.strokeStyle = color_;
  ctx.lineWidth = 1.6;
  ctx.lineJoin = 'round';
  ctx.lineCap = 'round';
  ctx.beginPath();

  // downsample: малюємо щонайбільше ~ 800 точок
  const target = 800;
  const stride = Math.max(1, Math.floor(data.length / target));

  let first = true;
  for (let i = 0; i < data.length; i += stride) {
    const t = history_t[i];
    const v = data[i];
    const x = padL + ((t - xMin) / Math.max(xMax - xMin, 1e-9)) * innerW;
    const y = padT + (1 - (v - yMin) / Math.max(yMax - yMin, 1e-9)) * innerH;
    if (first) { ctx.moveTo(x, y); first = false; }
    else ctx.lineTo(x, y);
  }
  // остання точка
  if ((data.length - 1) % stride !== 0) {
    const i = data.length - 1;
    const t = history_t[i];
    const v = data[i];
    const x = padL + ((t - xMin) / Math.max(xMax - xMin, 1e-9)) * innerW;
    const y = padT + (1 - (v - yMin) / Math.max(yMax - yMin, 1e-9)) * innerH;
    ctx.lineTo(x, y);
  }
  ctx.stroke();
  ctx.restore();
}

function autoRange(arrays, padFrac = 0.08) {
  let lo = Infinity, hi = -Infinity;
  for (const a of arrays) {
    for (let i = 0; i < a.length; i++) {
      if (a[i] < lo) lo = a[i];
      if (a[i] > hi) hi = a[i];
    }
  }
  if (!isFinite(lo) || !isFinite(hi)) return [0, 1];
  if (hi - lo < 1e-9) { hi = lo + 1; }
  const pad = (hi - lo) * padFrac;
  return [lo - pad, hi + pad];
}

function drawEnergyGraph() {
  const { w, h } = setupCanvasHiDPI(energyCanvas, energyCtx);
  energyCtx.clearRect(0, 0, w, h);

  const padL = 50, padR = 22, padT = 16, padB = 28;

  const t = state.history.t;
  if (t.length < 2) {
    drawAxes(energyCtx, w, h, padL, padR, padT, padB, 0, 1, 0, 1, 'E/M · K/M · U/M');
    return;
  }

  const xMin = t[0];
  const xMax = t[t.length - 1];
  const [yMin, yMax] = autoRange([state.history.E, state.history.K, state.history.U], 0.1);

  drawAxes(energyCtx, w, h, padL, padR, padT, padB, xMin, xMax, yMin, yMax, 'E/M · K/M · U/M');


  // E загальна — найжирніша
  drawSeries(energyCtx, state.history.U, t, 'rgba(196, 95, 61, 0.9)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);
  drawSeries(energyCtx, state.history.K, t, 'rgba(0, 102, 204, 0.9)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);

  energyCtx.lineWidth = 2.2;
  drawSeries(energyCtx, state.history.E, t, 'rgba(29, 29, 31, 0.95)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);
  drawCrosshairLineForCanvas(energyCtx, w, h, t, xMin, xMax, padL, padR, padT, padB);
}

function drawObservablesGraph() {
  const { w, h } = setupCanvasHiDPI(obsCanvas, obsCtx);
  obsCtx.clearRect(0, 0, w, h);

  const padL = 50, padR = 22, padT = 16, padB = 28;

  const t = state.history.t;
  if (t.length < 2) {
    drawAxes(obsCtx, w, h, padL, padR, padT, padB, 0, 1, 0, 1, 'Q · S · L/√M');
    return;
  }

  const xMin = t[0];
  const xMax = t[t.length - 1];

  // L нормуємо на √M; всі три величини переважно в [0, 1]
  const yMin = 0;
  const yMax = 1.05;

  drawAxes(obsCtx, w, h, padL, padR, padT, padB, xMin, xMax, yMin, yMax, 'Q · S · L/√M');

  drawSeries(obsCtx, state.history.L, t, 'rgba(124, 95, 184, 0.9)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);
  drawSeries(obsCtx, state.history.S, t, 'rgba(183, 121, 31, 0.9)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);

  obsCtx.lineWidth = 2.0;
  drawSeries(obsCtx, state.history.R, t, 'rgba(29, 131, 72, 0.95)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);
  drawCrosshairLineForCanvas(obsCtx, w, h, t, xMin, xMax, padL, padR, padT, padB);
}

function drawEnergyAsGraph() {
  const { w, h } = setupCanvasHiDPI(energyAsCanvas, energyAsCtx);
  energyAsCtx.clearRect(0, 0, w, h);

  const padL = 50, padR = 22, padT = 16, padB = 28;

  const t = state.history.t;
  if (t.length < 2) {
    drawAxes(energyAsCtx, w, h, padL, padR, padT, padB, 0, 1, 0, 1, 'E_as/M · K_as/M · U_as/M');
    return;
  }

  const xMin = t[0];
  const xMax = t[t.length - 1];
  const [yMin, yMax] = autoRange([state.history.E_as, state.history.K_as, state.history.U_as], 0.1);

  drawAxes(energyAsCtx, w, h, padL, padR, padT, padB, xMin, xMax, yMin, yMax, 'E_as/M · K_as/M · U_as/M');

  energyAsCtx.lineWidth = 1.8;
  drawSeries(energyAsCtx, state.history.U_as, t, 'rgba(196, 95, 61, 0.95)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);
  drawSeries(energyAsCtx, state.history.K_as, t, 'rgba(0, 102, 204, 0.95)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);

  energyAsCtx.lineWidth = 2.4;
  drawSeries(energyAsCtx, state.history.E_as, t, 'rgba(29, 29, 31, 1.0)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);
  drawCrosshairLineForCanvas(energyAsCtx, w, h, t, xMin, xMax, padL, padR, padT, padB);
}

function drawObservablesAsGraph() {
  const { w, h } = setupCanvasHiDPI(obsAsCanvas, obsAsCtx);
  obsAsCtx.clearRect(0, 0, w, h);

  const padL = 50, padR = 22, padT = 16, padB = 28;

  const t = state.history.t;
  if (t.length < 2) {
    drawAxes(obsAsCtx, w, h, padL, padR, padT, padB, 0, 1, 0, 1, 'Q_as · S_as · L_as/√M');
    return;
  }

  const xMin = t[0];
  const xMax = t[t.length - 1];
  const yMin = 0;
  const yMax = 1.05;

  drawAxes(obsAsCtx, w, h, padL, padR, padT, padB, xMin, xMax, yMin, yMax, 'Q_as · S_as · L_as/√M');

  obsAsCtx.lineWidth = 1.8;
  drawSeries(obsAsCtx, state.history.L_as, t, 'rgba(124, 95, 184, 0.95)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);
  drawSeries(obsAsCtx, state.history.S_as, t, 'rgba(183, 121, 31, 0.95)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);

  obsAsCtx.lineWidth = 2.2;
  drawSeries(obsAsCtx, state.history.R_as, t, 'rgba(29, 131, 72, 1.0)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);
  drawCrosshairLineForCanvas(obsAsCtx, w, h, t, xMin, xMax, padL, padR, padT, padB);
}

/* ============================================================
   ВИМІРЮВАННЯ
   ============================================================ */

function measure() {
  const M = totalRotators();
  const U = potentialEnergy(state.phi);       // оновлює й масиви cos 2φ, sin 2φ
  const K = kineticEnergy(state.omega);
  const E = U + K;
  // Q = |⟨e^{2iφ}⟩| з уже порахованих cos 2φ та sin 2φ.
  let qre = 0, qim = 0;
  for (let i = 0; i < M; i++) { qre += core.c[i]; qim += core.s[i]; }
  const Q = Math.hypot(qre, qim) / M;
  const A = analyzeStructure(state.phi, state.GRAIN_EPS);
  const S = A.S;
  const L = A.L;
  const B = A.boundaries;
  const V = { plus: A.plus, minus: A.minus };

  state.history.t.push(state.sim_time);
  state.history.E.push(E / M);
  state.history.K.push(K / M);
  // Плоский ротатор має один обертальний ступінь вільності,
  // тож за рівнорозподілом ⟨K⟩/M = T/2, звідки T = 2K/M.
  state.history.Tm.push(2 * K / M);
  state.history.U.push(U / M);
  state.history.R.push(Q);
  state.history.S.push(S);
  state.history.L.push(L / Math.sqrt(M));  // нормований лінійний розмір області
  state.history.B.push(B);
  state.history.Vp.push(V.plus);
  state.history.Vm.push(V.minus);

  // Поточна оцінка асимптотики — середнє за останні ~20% точок.
  // На самому старті вікно дуже мале, тож значення близьке до миттєвого;
  // з часом крива згладжується і виявляє стійку тенденцію.
  state.history.E_as.push(asymptoticAverage(state.history.E));
  state.history.K_as.push(asymptoticAverage(state.history.K));
  state.history.U_as.push(asymptoticAverage(state.history.U));
  state.history.R_as.push(asymptoticAverage(state.history.R));
  state.history.S_as.push(asymptoticAverage(state.history.S));
  state.history.L_as.push(asymptoticAverage(state.history.L));

  // Кадр історії для повзунка часу й відео (рівномірно за часом).
  pushSnapshot();

  // Обмеження довжини історії. Відрізати початок не можна: саме там
  // відбувається перехід, і при довгому прогоні він просто зникав би
  // з графіка. Натомість проріджуємо вдвічі — повний діапазон часу
  // лишається від t = 0, грубшає лише роздільність старої частини.
  // Остання точка зберігається завжди, щоб права межа осі не стрибала.
  const MAX = 20000;
  if (state.history.t.length > MAX) {
    const n = state.history.t.length;
    const keep = [];
    for (let i = 0; i < n; i += 2) keep.push(i);
    if (keep[keep.length - 1] !== n - 1) keep.push(n - 1);
    for (const key of Object.keys(state.history)) {
      const a = state.history[key];
      if (!Array.isArray(a) || a.length !== n) continue;
      const out = new Array(keep.length);
      for (let j = 0; j < keep.length; j++) out[j] = a[keep[j]];
      state.history[key] = out;
    }
    const remap = i => Math.min(keep.length - 1, i >> 1);
    if (state.scrub_index !== null) state.scrub_index = remap(state.scrub_index);
    if (state.hover_index !== null) state.hover_index = remap(state.hover_index);
  }
}

/* ============================================================
   КРОК СИМУЛЯЦІЇ
   ============================================================ */

/* Яку температуру зараз задає протокол; null — термостат вимкнено.
   Після рампи: 'free' — вільна еволюція, 'const_E' — корекція енергії. */
function thermostatTarget(step) {
  switch (state.mode) {
    case 'quench':
      return step < state.quench_steps
        ? temperatureSchedule(step, state.quench_steps, state.T_high, state.T_low) : null;
    case 'slow':
      return step < state.slow_cooling_steps
        ? temperatureSchedule(step, state.slow_cooling_steps, state.T_high, state.T_low) : null;
    case 'heat':
      return step < state.slow_cooling_steps
        ? temperatureSchedule(step, state.slow_cooling_steps, state.T_low, state.T_high) : null;
    case 'heat_quench':
      return step < state.quench_steps
        ? temperatureSchedule(step, state.quench_steps, state.T_low, state.T_high) : null;
    case 'const_T':
      return state.T_const;
    default:
      return null;   // free, const_E
  }
}

function holdEnergy() {
  if (state.E_target === null) {
    state.E_target = totalEnergy(state.phi, state.omega);
    state.energyUnreachable = false;
  } else {
    state.energyUnreachable = !rescaleToEnergy(state.phi, state.omega, state.E_target);
  }
}

function simulationStep() {
  const step = state.step_counter;
  const T = thermostatTarget(step);

  if (T !== null && state.thermostat === 'langevin') {
    // Канонічний термостат: тертя й шум вбудовані в сам крок.
    langevinStep(state.phi, state.omega, state.dt, T, state.gamma, state.rng);
  } else {
    verletStep(state.phi, state.omega, state.dt);
    if (T !== null) rescaleTemperature(state.omega, T);   // демонстраційний режим
  }
  // Кути зводяться до [0, 2π) всередині самого кроку.

  // Рампа закінчилась — далі те, що вибрано в «Після рампи».
  if (T === null && RAMP_MODES.includes(state.mode)) applyAfterRamp();
  if (state.mode === 'const_E') holdEnergy();

  // Спершу час, потім вимір: точка історії має мітку часу того
  // стану, який у ній записано.
  state.step_counter++;
  state.sim_time = state.step_counter * state.dt;
  if (state.step_counter % state.measure_every === 0) measure();
}

/* ============================================================
   UI ОНОВЛЕННЯ
   ============================================================ */

const fmt = (v, d = 4) => (Number.isFinite(v) ? v.toFixed(d) : '—');

const MODE_LABELS = {
  free: 'вільна еволюція',
  quench: 'загартовування',
  slow: 'повільне охолодження',
  heat: 'повільне нагрівання',
  heat_quench: 'швидке нагрівання',
  const_T: 'стала температура',
  const_E: 'стала енергія',
};

function updateLatticeLabels() {
  const def = latticeDef();
  const sub = document.getElementById('subtitleLine');
  if (sub) {
    sub.textContent = `ІНТЕРАКТИВНА ЛАБОРАТОРІЯ · ${def.shortLabel.toUpperCase()} ҐРАТКА · ПЕРІОДИЧНІ МЕЖІ`;
  }
  const st = document.getElementById('stat_lattice');
  if (st) st.textContent = `${def.shortLabel} · z = ${def.z}`;
}

function updateStatus() {
  const warnEl = document.getElementById('stat_warn');
  if (warnEl) warnEl.hidden = !state.energyUnreachable;
  const seedEl = document.getElementById('stat_seed');
  if (seedEl) seedEl.textContent = state.seed;
  // Мемоізовано за (режим, чи почався прогін) — DOM чіпається лише
  // коли стан блокувань реально змінюється, а не щокадру.
  if (typeof refreshControlLocks === 'function') refreshControlLocks(false);
  document.getElementById('stat_t').textContent = state.sim_time.toFixed(2);
  document.getElementById('stat_step').textContent = state.step_counter;
  document.getElementById('stat_mode').textContent =
    MODE_LABELS[state.mode] +
    (RAMP_MODES.includes(state.mode) && state.after === 'const_E'
      ? ' → ' + AFTER_LABELS[state.after] : '');
  updateLatticeLabels();

  const T = state.omega ? currentTemperature(state.omega) : 0;
  document.getElementById('stat_T').textContent = T.toFixed(5);

  const h = state.history;
  if (h.t.length > 0) {
    const last = h.t.length - 1;
    document.getElementById('stat_E').textContent = fmt(h.E[last]);
    document.getElementById('stat_K').textContent = fmt(h.K[last]);
    document.getElementById('stat_U').textContent = fmt(h.U[last]);
    document.getElementById('stat_R').textContent = fmt(h.R[last]);
    const bEl = document.getElementById('stat_B');
    if (bEl) bEl.textContent = h.B[last] !== undefined ? h.B[last] : '—';
    const vpEl = document.getElementById('stat_Vp');
    if (vpEl) vpEl.textContent = h.Vp[last] !== undefined ? h.Vp[last] : '—';
    const vmEl = document.getElementById('stat_Vm');
    if (vmEl) vmEl.textContent = h.Vm[last] !== undefined ? h.Vm[last] : '—';
    document.getElementById('stat_S').textContent = fmt(h.S[last]);
    document.getElementById('stat_L').innerHTML = fmt(h.L[last], 4) + '<span class="small">/√M</span>';
  }

  const pill = document.getElementById('statusPill');
  const label = document.getElementById('statusLabel');
  if (state.running) {
    pill.classList.add('running');
    label.textContent = 'RUN';
  } else {
    pill.classList.remove('running');
    label.textContent = 'PAUSE';
  }
}

/* ============================================================
   ОБРОБНИКИ ІНТЕРФЕЙСУ
   ============================================================ */

const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];          // множник темпу показу
const SPEED_BASE = 5;                                // 1× = 5 фізичних кроків на кадр
let speedAcc = 0;
function speedSteps() {                              // ціла кількість кроків на цей кадр
  speedAcc += state.steps_per_frame;
  const k = Math.floor(speedAcc); speedAcc -= k; return k;
}

function bindSlider(id, valId, prop, parse, fmtFn, onChange) {
  const sl = document.getElementById(id);
  const v = document.getElementById(valId);
  sl.addEventListener('input', () => {
    state[prop] = parse(sl.value);
    v.textContent = fmtFn(state[prop]);
    if (onChange) onChange();
  });
}

bindSlider('N_slider', 'N_val', 'N', v => parseInt(v), v => v.toString(), () => {
  resetSim();
});
bindSlider('dt_slider', 'dt_val', 'dt', v => parseFloat(v), v => v.toFixed(3));
bindSlider('Thigh_slider', 'Thigh_val', 'T_high', v => parseFloat(v), v => v.toFixed(2));
bindSlider('Tlow_slider', 'Tlow_val', 'T_low', v => parseFloat(v), v => v.toFixed(4));
bindSlider('Tinit_slider', 'Tinit_val', 'T_init', v => parseFloat(v), v => v.toFixed(3));
bindSlider('Tconst_slider', 'Tconst_val', 'T_const', v => parseFloat(v), v => v.toFixed(2));
bindSlider('quench_slider', 'quench_val', 'quench_steps', v => parseInt(v), v => v.toString());
bindSlider('slow_slider', 'slow_val', 'slow_cooling_steps', v => parseInt(v), v => v.toString());
bindSlider('speed_slider', 'speed_val', 'speedIdx', v => parseInt(v), v => SPEEDS[v] + '×',
  () => { state.steps_per_frame = SPEEDS[state.speedIdx] * SPEED_BASE; speedAcc = 0; });
bindSlider('eps_slider', 'eps_val', 'GRAIN_EPS', v => parseFloat(v), v => v.toFixed(2));
bindSlider('gamma_slider', 'gamma_val', 'gamma', v => parseFloat(v), v => v.toFixed(2));


/* ============================================================
   КАСТОМНИЙ DROPDOWN З ТУЛТІПАМИ
   ============================================================ */

const LATTICE_OPTIONS = [
  {
    value: 'square',
    label: 'Квадратна · z = 4',
    description: 'Кожен ротатор взаємодіє з 4 найближчими сусідами: по горизонталі та вертикалі. Вектори трансляції a₁=(1,0), a₂=(0,1), комірка періодичності — квадрат N×N, 2N² зв\'язків. Точкова симетрія ґратки — чотирикратна.'
  },
  {
    value: 'triangular',
    label: 'Трикутна · z = 6',
    description: 'Кожен ротатор взаємодіє з 6 сусідами, усі на однаковій відстані. Вектори трансляції a₁=(1,0), a₂=(1/2,√3/2), комірка періодичності — ромб, 3N² зв\'язків. Точкова симетрія ґратки — шестикратна.'
  }
];

const INITIAL_STATE_OPTIONS = [
  {
    value: 'gas',
    label: 'Ізотропний стан',
    description: 'Кути ротаторів незалежні й рівномірні на [0, 2π). Орієнтаційного порядку немає зовсім. Початкову температуру швидкостей задає не цей вибір, а режим еволюції, тож для охолодження вони стартують гарячими, а для нагрівання — холодними. Звичайний старт, щоб побачити, як порядок виникає сам.'
  },
  {
    value: 'crystal',
    label: 'Упорядкований стан',
    description: 'Усі ротатори спрямовані однаково, з невеликим випадковим відхиленням. Повний орієнтаційний порядок. Звідси перевіряють стійкість упорядкованого стану або нагрівають систему й дивляться, як тепловий рух руйнує порядок.'
  },
  {
    value: 'polycrystal',
    label: 'Доменний стан',
    description: 'Ґратку поділено на сітку 4 × 4 однакових блоків, кожен зі своєю випадковою орієнтацією та невеликим шумом. Готова доменна структура: зручно стежити за рухом меж між доменами та їх укрупненням. Це приготований стан, а не результат зародкоутворення.'
  }
];

/* ============================================================
   ЩО РОБИТИ ПІСЛЯ РАМПИ
   ------------------------------------------------------------
   Раніше поведінка після температурної рампи була вшита в сам
   режим: «загартовування» означало рампу й далі вільний рух, а
   «загартовування + стала E» — рампу й далі фіксовану повну
   енергію. Через це один і той самий вибір доводилося дублювати
   в кожному режимі, і для повільного охолодження та нагрівання
   його взагалі не було. Тепер це окремий список, як у 3D.
   Діє лише для режимів із рампою; на сталу температуру, сталу
   енергію та вільну еволюцію не впливає.
   ============================================================ */
const AFTER_OPTIONS = [
  {
    value: 'free',
    label: 'Вільна еволюція без втручання',
    description: 'Щойно рампа закінчується, у швидкості більше ніхто не втручається: система рухається лише за рівняннями руху. Повна енергія E = K + U зберігається з точністю інтегратора, а температура встановлюється сама.'
  },
  {
    value: 'const_E',
    label: 'Тримати сталу повну енергію',
    description: 'Після рампи повна енергія фіксується на тому значенні, яке система мала на останньому кроці рампи, і підтримується ребалансом швидкостей. Зручно, щоб подальша еволюція доменної структури йшла за сталої енергії без дрейфу інтегратора.'
  }
];

const AFTER_LABELS = {
  free: 'вільна еволюція',
  const_E: 'стала E'
};

// Режими з температурною рампою — тільки для них має сенс вибір вище.
const RAMP_MODES = ['quench', 'slow', 'heat', 'heat_quench'];

/* Застосувати вибір «після рампи». Викликається з гілок режимів,
   коли рампа вже відпрацювала. */
function applyAfterRamp() {
  if (state.after !== 'const_E') return;          // 'free' — не втручаємось
  holdEnergy();
}

const MODE_OPTIONS = [
  {
    value: 'free',
    label: 'Вільна еволюція',
    description: 'Система рухається лише під дією взаємодії з найближчими сусідами — без термостату чи зовнішнього втручання. Цей режим використовується для перевірки природної гамільтонової динаміки та контролю збереження повної енергії E = K + U.'
  },
  {
    value: 'quench',
    label: 'Загартовування',
    description: 'Швидке лінійне охолодження від T_high до T_low за quench_steps кроків. Дозволяє спостерігати утворення областей із різною орієнтацією, коли система не встигає впорядкуватися й застрягає у стані з дефектами.'
  },
  {
    value: 'slow',
    label: 'Повільне охолодження',
    description: 'Плавне лінійне зменшення температури від T_high до T_low за slow_cooling_steps кроків. Завдяки повільному відпалу ротатори поступово впорядковуються, і система може дійти до стану з великими узгодженими областями й малою густиною дефектів.'
  },
  {
    value: 'heat',
    label: 'Повільне нагрівання',
    description: 'Дзеркало повільного охолодження: плавна лінійна рампа від T_low до T_high за slow_cooling_steps кроків. Старт — холодний упорядкований стан, тож температура проходить область переходу знизу вгору і видно, як тепловий рух поступово руйнує орієнтаційний порядок.'
  },
  {
    value: 'heat_quench',
    label: 'Швидке нагрівання',
    description: 'Аналог загартовування навпаки: різке лінійне нагрівання від T_low до T_high за quench_steps кроків. Система не встигає рівномірно розупорядкуватися, тож порядок падає із запізненням щодо температури — зручно для порівняння з повільним нагріванням.'
  },
  {
    value: 'const_T',
    label: 'Стала температура',
    description: 'Вибраний термостат тримає задану температуру T_const протягом усього розрахунку. З ланжевенівським термостатом система вибирає канонічний ансамбль, тож після термалізації величини мають сенс рівноважних. Вище переходу БКТ стан невпорядкований з вільними дефектами; нижче — квазідалекий порядок без справжнього далекого. На скінченній ґратці межа між ними розмита.'
  },
  {
    value: 'const_E',
    label: 'Стала енергія',
    description: 'Корекція енергії: повна енергія E = K + U фіксується на старті й підтримується масштабуванням швидкостей, щоб прибрати дрейф інтегратора. Це не чиста гамільтонова динаміка; еталон ізольованої системи — вільна еволюція. Якщо цільова E стане нижчою за U, панель спостережень покаже попередження.'
  }
];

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

  const optionsList = document.createElement('div');
  optionsList.className = 'cs-options';

  const tooltip = document.createElement('div');
  tooltip.className = 'cs-tooltip';

  const tooltipTitle = document.createElement('div');
  tooltipTitle.className = 'cs-tooltip-title';

  const tooltipBody = document.createElement('div');
  tooltipBody.className = 'cs-tooltip-body';

  tooltip.appendChild(tooltipTitle);
  tooltip.appendChild(tooltipBody);

  let currentValue = value;
  const optionElements = [];

  function showTooltip(opt) {
    tooltipTitle.textContent = opt.label;
    tooltipBody.textContent = opt.description;
  }

  function setTrigger() {
    const opt = options.find(o => o.value === currentValue);
    if (opt) currentLabel.textContent = opt.label;
  }

  function markActive() {
    optionElements.forEach(el => {
      el.classList.toggle('active', el.dataset.value === currentValue);
    });
  }

  options.forEach((opt) => {
    const item = document.createElement('div');
    item.className = 'cs-option';
    item.dataset.value = opt.value;
    item.textContent = opt.label;

    item.addEventListener('mouseenter', () => {
      showTooltip(opt);
      optionElements.forEach(el => el.classList.remove('hovered'));
      item.classList.add('hovered');
    });

    item.addEventListener('click', () => {
      currentValue = opt.value;
      setTrigger();
      markActive();
      closePanel();
      if (onChange) onChange(opt.value);
    });

    optionElements.push(item);
    optionsList.appendChild(item);
  });

  panel.appendChild(optionsList);
  panel.appendChild(tooltip);

  function positionPanel() {
    const rect = trigger.getBoundingClientRect();
    panel.style.top = (rect.bottom + 4) + 'px';
    panel.style.left = rect.left + 'px';
    panel.style.minWidth = rect.width + 'px';
    // Якщо панель виходить за правий край вікна — зсуваємо вліво
    requestAnimationFrame(() => {
      const pr = panel.getBoundingClientRect();
      if (pr.right > window.innerWidth - 12) {
        panel.style.left = Math.max(12, window.innerWidth - pr.width - 12) + 'px';
      }
    });
  }

  function openPanel() {
    // Закриваємо всі інші відкриті дропдауни
    document.querySelectorAll('.custom-select.open').forEach(el => {
      if (el !== root) el.classList.remove('open');
      const p = el.querySelector('.cs-panel');
      if (p && el !== root) p.hidden = true;
    });

    panel.hidden = false;
    root.classList.add('open');
    positionPanel();

    // Початковий тултіп — для активного значення
    const opt = options.find(o => o.value === currentValue);
    if (opt) showTooltip(opt);
  }

  function closePanel() {
    panel.hidden = true;
    root.classList.remove('open');
    optionElements.forEach(el => el.classList.remove('hovered'));
  }

  let isDisabled = false;

  trigger.addEventListener('click', () => {
    if (isDisabled) return;
    if (panel.hidden) openPanel();
    else closePanel();
  });

  // Закриття по кліку поза dropdown
  document.addEventListener('click', (e) => {
    if (!root.contains(e.target) && !panel.contains(e.target)) {
      closePanel();
    }
  });

  // Закриття по Escape
  document.addEventListener('keydown', (e) => {
    if (e.key === 'Escape' && !panel.hidden) closePanel();
  });

  // Перепозиціонування при скролі та ресайзі
  window.addEventListener('scroll', () => {
    if (!panel.hidden) positionPanel();
  }, { passive: true });
  window.addEventListener('resize', () => {
    if (!panel.hidden) positionPanel();
  });

  root.appendChild(trigger);
  root.appendChild(panel);

  setTrigger();
  markActive();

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
    setValue(v) {
      currentValue = v;
      setTrigger();
      markActive();
    },
    getValue() { return currentValue; },
    setDisabled(flag, reason) {
      isDisabled = !!flag;
      trigger.disabled = isDisabled;
      root.classList.toggle('is-locked', isDisabled);
      root.title = isDisabled && reason ? reason : '';
      if (isDisabled) closePanel();
    }
  };
}

const latticeDropdown = buildCustomDropdown({
  options: LATTICE_OPTIONS,
  value: state.lattice,
  onChange: (val) => {
    state.lattice = val;
    // Зміна типу ґратки змінює гамільтоніан (інший набір зв'язків),
    // тому продовжувати стару траєкторію фізично некоректно —
    // симуляція перезапускається з нуля.
    resetSim();
  }
});
document.getElementById('latticeMount').appendChild(latticeDropdown.element);

const initialStateDropdown = buildCustomDropdown({
  options: INITIAL_STATE_OPTIONS,
  value: state.initial_state,
  onChange: (val) => {
    state.initial_state = val;
    resetSim();
  }
});
document.getElementById('initialStateMount').appendChild(initialStateDropdown.element);

const modeDropdown = buildCustomDropdown({
  options: MODE_OPTIONS,
  value: state.mode,
  onChange: (val) => {
    state.mode = val;
    state.E_target = null;
    // Режим змінює, які параметри взагалі мають сенс, тому
    // перебудовуємо блокування примусово.
    refreshControlLocks(true);
    updateStatus();
  }
});
document.getElementById('modeMount').appendChild(modeDropdown.element);

const afterDropdown = buildCustomDropdown({
  options: AFTER_OPTIONS,
  value: state.after,
  onChange: (val) => {
    state.after = val;
    state.E_target = null;
    refreshControlLocks(true);
    updateStatus();
  }
});
document.getElementById('afterMount').appendChild(afterDropdown.element);

const THERMOSTAT_OPTIONS = [
  {
    value: 'langevin',
    label: 'Ланжевенівський (канонічний)',
    description: 'Тертя γ і тепловий шум, узгоджений з температурою резервуара. Розподіл швидкостей максвеллівський, кінетична енергія флуктуює, система вибирає канонічний ансамбль. Потрібен для рівноважних висновків.'
  },
  {
    value: 'rescale',
    label: 'Масштабування швидкостей (демонстраційний)',
    description: 'Після кожного кроку швидкості масштабуються так, щоб кінетична температура точно дорівнювала заданій. Наочно і плавно, але флуктуації кінетичної енергії придушені, тож це не канонічний ансамбль — лише для демонстрації протоколів.'
  }
];

const thermostatDropdown = buildCustomDropdown({
  options: THERMOSTAT_OPTIONS,
  value: state.thermostat,
  onChange: (val) => {
    state.thermostat = val;
    refreshControlLocks(true);
    updateStatus();
  }
});
document.getElementById('thermostatMount').appendChild(thermostatDropdown.element);

/* Зерно: числове поле + кнопка випадкового зерна. Зміна зерна
   перезапускає прогін, бо саме зерно визначає початковий стан. */
const seedInput = document.getElementById('seed_input');
function setSeed(v) {
  const n = Math.floor(Number(v));
  if (!Number.isFinite(n) || n < 0 || n > 4294967295) { seedInput.value = state.seed; return; }
  state.seed = n;
  seedInput.value = n;
  resetSim();
}
seedInput.addEventListener('change', () => setSeed(seedInput.value));
document.getElementById('seed_random').addEventListener('click', () => {
  if (state.step_counter > 0) return;
  setSeed(Math.floor(Math.random() * 4294967296));
});

/* ============================================================
   ПОЛІТИКА БЛОКУВАННЯ КЕРУВАННЯ
   ------------------------------------------------------------
   Не всі параметри однаково безпечно змінювати на ходу. Критерій
   тут суто фізичний — що саме параметр означає в моделі:

   'structural' — визначає САМУ СИСТЕМУ або її траєкторію.
       N, тип ґратки, початковий стан: змінюють число ступенів
       вільності або гамільтоніан. Продовжувати стару траєкторію
       після такої зміни безглуздо.
       Режим: протокол термостату прив'язаний до step_counter
       (наприклад, quench працює доки step < quench_steps). Якщо
       перемкнути режим на 50000-му кроці, фаза охолодження
       виявиться «вже минулою» — мовчки і непомітно.
       dt: у режимах NVE (free, const_E) саме крок інтегрування
       визначає дрейф енергії. Зміна dt посеред прогону робить
       твердження «енергія зберігається» неперевірним, а час
       state.sim_time — сумою кроків різної довжини.
       T_init: використовується ЛИШЕ в makeInitialState. Після
       старту він не робить нічого — тобто повзунок, який рухається,
       але ні на що не впливає. Це гірше за заблокований.

   'schedule' — задає розклад охолодження: T_high, T_low,
       quench_steps, slow_cooling_steps. Функція temperatureSchedule
       інтерполює між T_high і T_low за номером кроку. Зсув будь-якого
       з цих чисел посеред розкладу дає РОЗРИВ у T(t): протокол
       перестає бути тим, що описано в підписі до графіка.

   'live' — фізично законна ручка під час прогону. T_const у режимі
       сталої температури — це буквально уставка термостата, її
       кручення на ходу є справжнім експериментом, а не помилкою.

   'always' — не впливає на динаміку взагалі. ε — поріг
       ПОСТ-ОБРОБКИ для аналізу зерен, steps/frame — швидкість
       анімації. Рівняння руху їх не бачать.

   Критерій «прогін почався» — це step_counter > 0, а НЕ state.running.
   Пауза не робить зміну dt чи N коректною: після продовження вийшла б
   одна траєкторія, склеєна з двох різних систем. Розблоковує лише
   «Скинути».
   ============================================================ */

const LOCK_REASONS = {
  structural: 'Визначає систему та її траєкторію — змінюється лише до старту. Натисніть «Скинути».',
  schedule: 'Задає розклад охолодження — зміна на ходу розриває T(t). Натисніть «Скинути».'
};

const PARAM_CONTROLS = [
  { slider: 'N_slider',      lock: 'structural' },
  { slider: 'dt_slider',     lock: 'structural' },
  { dropdown: 'lattice',     lock: 'structural' },
  { dropdown: 'initial',     lock: 'structural' },
  { dropdown: 'mode',        lock: 'structural' },
  { dropdown: 'after',       lock: 'structural', modes: RAMP_MODES },
  { slider: 'Tinit_slider',  lock: 'structural', modes: ['free', 'const_E'] },
  { slider: 'Thigh_slider',  lock: 'schedule',   modes: ['quench', 'slow', 'heat', 'heat_quench'] },
  { slider: 'Tlow_slider',   lock: 'schedule',   modes: ['quench', 'slow', 'heat', 'heat_quench'] },
  { slider: 'quench_slider', lock: 'schedule',   modes: ['quench', 'heat_quench'] },
  { slider: 'slow_slider',   lock: 'schedule',   modes: ['slow', 'heat'] },
  { slider: 'Tconst_slider', lock: 'live',       modes: ['const_T'] },
  { dropdown: 'thermostat',  lock: 'structural', modes: [...RAMP_MODES, 'const_T'] },
  { slider: 'gamma_slider',  lock: 'structural', modes: [...RAMP_MODES, 'const_T'], thermostat: 'langevin' },
  { slider: 'eps_slider',    lock: 'always' },
  { input: 'seed_input',     lock: 'structural' },
  { input: 'seed_random',    lock: 'structural' },
  { slider: 'speed_slider',  lock: 'always' }
];

let _lockSignature = null;

function refreshControlLocks(force) {
  const started = state.step_counter > 0;
  const sig = `${state.mode}|${state.thermostat}|${started ? 1 : 0}`;
  if (!force && sig === _lockSignature) return;
  _lockSignature = sig;

  const dropdownRefs = {
    lattice: latticeDropdown,
    initial: initialStateDropdown,
    mode: modeDropdown,
    after: afterDropdown,
    thermostat: thermostatDropdown
  };

  for (const c of PARAM_CONTROLS) {
    let enabled = true;
    let reason = '';

    if (c.modes && !c.modes.includes(state.mode)) {
      enabled = false;
      reason = `Не використовується в режимі «${MODE_LABELS[state.mode]}».`;
    } else if (c.thermostat && c.thermostat !== state.thermostat) {
      enabled = false;
      reason = 'Діє лише з ланжевенівським термостатом.';
    } else if ((c.lock === 'structural' || c.lock === 'schedule') && started) {
      enabled = false;
      reason = LOCK_REASONS[c.lock];
    }

    if (c.slider) {
      const el = document.getElementById(c.slider);
      if (!el) continue;
      el.disabled = !enabled;
      const blk = el.closest('.slider-block');
      if (blk) {
        blk.classList.toggle('is-locked', !enabled);
        blk.title = reason;
      }
    } else if (c.dropdown) {
      const dd = dropdownRefs[c.dropdown];
      if (dd) dd.setDisabled(!enabled, reason);
    } else if (c.input) {
      const el = document.getElementById(c.input);
      if (el) { el.disabled = !enabled; el.title = reason; }
      const blk = el && el.closest('.slider-block');
      if (blk && c.input === 'seed_input') blk.classList.toggle('is-locked', !enabled);
    }
  }
}

/* ============================================================
   ІНФОРМАЦІЙНІ ТУЛТІПИ ДЛЯ ЛЕГЕНД
   ============================================================ */

const OBSERVABLE_INFO = {
  'E': {
    title: 'E/M · повна енергія',
    description: 'Сума кінетичної та потенціальної енергії на один ротатор. У вільній еволюції зберігається з похибкою порядку Δt² і слугує тестом інтегратора; з термостатом змінюється, бо система обмінюється енергією з резервуаром.',
    formula: 'E = K + U',
    notes: [
      'Вільна еволюція: практично стала',
      'Охолодження: спадає разом із температурою'
    ]
  },
  'Tm': {
    title: 'T · кінетична температура',
    description: 'Миттєва температура, обчислена з кінетичної енергії за рівнорозподілом. Плоский ротатор має один обертальний ступінь вільності, тож T = 2K/M. Може відрізнятися від температури, яку задає протокол.',
    formula: 'T = 2K/M \\quad (I = k_B = 1)',
    notes: [
      'Безрозмірна, в одиницях енергії взаємодії',
      'Під час рампи відстає від заданої температури',
      'З ланжевенівським термостатом флуктуює навколо заданої'
    ]
  },
  'K': {
    title: 'K/M · кінетична енергія',
    description: 'Енергія обертального руху на один ротатор; момент інерції прийнято рівним 1. Пов’язана з температурою рівнорозподілом: K/M = T/2.',
    formula: 'K = \\frac{1}{2}\\sum_{i=1}^{N}\\sum_{j=1}^{N} \\omega_{i,j}^2',
    notes: [
      'Падає під час охолодження разом з T',
      'K/M → 0 при T → 0'
    ]
  },
  'U': {
    title: 'U/M · потенціальна енергія',
    description: 'Енергія взаємодії найближчих сусідів на один ротатор; кожен зв’язок враховано один раз. Мінімальна, коли осі сусідів паралельні.',
    formula: 'U = \\sum_{\\langle i,j\\rangle} \\sin^2(\\varphi_j-\\varphi_i), \\qquad N_{\\text{bonds}} = \\tfrac{z}{2}M',
    notes: [
      'U/M → 0 — повний орієнтаційний порядок',
      'При повному безладі ⟨U/M⟩ → z/4: 1 (квадратна ґратка) і 1.5 (трикутна)'
    ]
  },
  'R': {
    title: 'Q · нематичний параметр порядку',
    description: 'Глобальна міра впорядкованості: модуль середнього від e^{2iφ}. Показує, наскільки всі ротатори мають спільну вісь. Множник 2 у показнику враховує нематичну симетрію (φ і φ+π — той самий стан). У 2D справжнього далекого порядку немає, але квазівпорядковані ділянки дають помітний Q на скінченній ґратці.',
    formula: 'Q = \\left|\\,\\frac{1}{M}\\sum_{i=1}^{M} e^{2i\\varphi_i}\\,\\right|',
    notes: [
      'Q ≈ 1 — ротатори майже паралельні',
      'Q ≈ 0 — безлад або компенсовані домени',
      'Навіть для повного безладу Q ~ 1/√M через скінченність ґратки'
    ]
  },
  'S': {
    title: 'S · гістограмна міра безладу',
    description: 'Ентропія Шеннона гістограми різниць кутів по всіх зв\'язках ґратки, нормована на ln b. Кількість інтервалів b ≈ √(число зв\'язків) прив\'язана до розміру системи, тож рівномірний безлад дає S, близьку до 1. Це конфігураційна міра безладу, а не термодинамічна ентропія.',
    formula: 'S = -\\frac{\\displaystyle\\sum_m p_m \\ln p_m}{\\ln b}, \\qquad b \\approx \\sqrt{N_{\\text{зв}}}',
    notes: [
      'S ≈ 1 — різниці кутів рівномірно розподілені',
      'S ≈ 0 — сусідні ротатори майже однаково орієнтовані',
      'Для скінченної ґратки рівномірний безлад дає S трохи меншу за 1'
    ]
  },
  'L': {
    title: 'L/√M · нормований розмір області',
    description: 'Характерний лінійний розмір орієнтаційного домену. Сусіди вважаються розділеними межею зерна, якщо |Δφ| перевищує налаштовуваний поріг ε. Домени визначаються як зв\'язані області без меж. Розмір рахується через середню площу, зважену за площею (area-weighted) — це надає більшу вагу великим областям і робить криву стійкою до численних дрібних доменів.',
    formula: 'L = \\sqrt{\\langle A\\rangle_a}, \\quad \\langle A\\rangle_a = \\frac{\\sum_i A_i^2}{\\sum_i A_i}, \\quad \\text{графік: } L/\\sqrt{M}',
    notes: [
      'L/√M ≈ 1 — майже вся ґратка є однією великою областю',
      'L/√M ≪ 1 — багато малих зерен або доменів',
      'Aᵢ — площа i-го домену (кількість клітинок)',
      'Зважування за площею надає більшу вагу великим областям',
      'Залежить від порогу ε — налаштовується повзунком'
    ]
  },
  'B': {
    title: 'n · кількість порогових меж',
    description: 'Скільки зв\'язків ґратки перевищують поріг ε. Разом із L показує, чи межі довгоживучі, чи це теплові флуктуації: справжня межа доменів переживає багато вимірів, флуктуаційна зникає за кілька.',
    formula: 'n = \\#\\{\\, \\text{зв\'язки} : |\\Delta\\varphi| > \\varepsilon \\,\\}',
    notes: [
      'n = 0 — уся ґратка є одним доменом',
      'Залежить від ε, як і L'
    ]
  },
  'V': {
    title: '±½ · топологічні дефекти',
    description: 'Точки, навколо яких нематичне поле набігає на півоберта. Заряд рахується обходом елементарної комірки: сума нематично зведених різниць кутів уздовж контуру кратна π, і q = Σ/2π = ±1/2. Півцілі заряди можливі лише завдяки нематичній симетрії φ ↔ φ+π. При низькій T дефекти тримаються парами +½ і −½; розв\'язування пар руйнує квазіпорядок (механізм БКТ).',
    formula: 'q = \\frac{1}{2\\pi}\\sum_{\\circlearrowleft} \\operatorname{wrap}_{(-\\pi/2,\\pi/2]}\\Delta\\varphi = \\pm\\tfrac12',
    notes: [
      'Сумарний заряд на торі дорівнює нулю: дефекти народжуються і зникають парами',
      'Маркери: помаранчевий + — заряд +½, синій − — заряд −½',
      'Показуються лише у виді «Площина»'
    ]
  },
  'seed': {
    title: 'seed · зерно випадкових чисел',
    description: 'Задає послідовність випадкових чисел для початкового стану. Однакове зерно з тими самими параметрами дає той самий прогін — його можна повторити точно. Записується в CSV і JSON.',
    formula: '\\text{seed} \\in [0,\\, 2^{32}-1]',
    notes: [
      'Інше зерно — інша незалежна реалізація того самого досліду',
      'Кнопка ⟳ підставляє випадкове зерно'
    ]
  }
};

const AS_SUFFIX = 'Цей графік — поточна оцінка асимптотики: ковзне середнє по останніх 20% накопичених точок. Згладжує миттєві флуктуації і виявляє стійку тенденцію в межах одного запуску.';

const PARAMETER_INFO = {
  'N': {
    title: 'N · розмір ґратки',
    description: 'Лінійний розмір 2D ґратки в індексному просторі. Модель містить N × N ротаторів, тобто M = N². Періодичні граничні умови замикають ґратку в обох напрямах. Для трикутної ґратки комірка періодичності є ромбом N·a₁ × N·a₂, а не квадратом.',
    formula: 'N \\in [8,\\, 128], \\qquad M=N^2',
    notes: [
      'Більше N — більша площина і плавніша статистика',
      'Зміна N автоматично перезапускає симуляцію',
      'Для наочної роботи достатньо N ≈ 18-30',
      'Кількість зв\'язків: 2N² (квадратна) або 3N² (трикутна)'
    ]
  },
  'dt': {
    title: 'Δt · крок інтегрування',
    description: 'Крок за безрозмірним часом у схемі інтегрування рівнянь руху. Менший крок точніше зберігає енергію у вільній еволюції, але той самий модельний час потребує більше обчислень.',
    formula: '\\Delta t \\in [0.002,\\, 0.05], \\qquad \\Delta E \\sim \\mathcal{O}(\\Delta t^2)',
    notes: [
      'Похибка енергії у вільній еволюції ~ O(Δt²)',
      'Типове значення: 0.005–0.02',
      'Для швидкості показу змінюйте «швидкість часу», а не Δt'
    ]
  },
  'T_high': {
    title: 'T_high · верхня температура',
    description: 'Верхня точка температурної рампи. Для протоколів охолодження ("Загартовування", "Повільне охолодження") це початок, для протоколів нагрівання ("Швидке нагрівання", "Повільне нагрівання") — кінець. При такій T система знаходиться в орієнтаційному газі.',
    formula: 'T_{\\text{high}} \\in [0.01,\\, 5.0]',
    notes: [
      'При T_high система невпорядкована (Q ≈ 0)',
      'Типове значення 1.0-2.0 — добре заплутана система',
      'Задає стан, з якого починається охолодження або яким завершується нагрівання',
      'Не впливає на режим "Стала температура"'
    ]
  },
  'T_low': {
    title: 'T_low · нижня температура',
    description: 'Нижня точка температурної рампи: кінець для протоколів охолодження і початок для протоколів нагрівання. Має бути близькою до нуля — тоді при охолодженні система встигає впорядкуватись, а нагрівання стартує з чистого порядку.',
    formula: 'T_{\\text{low}} \\in [0.001,\\, 1.0]',
    notes: [
      'При надто високій T_low впорядкування не відбувається, а нагрівання стартує вже з частковим безладом',
      'Типове значення 0.001-0.01',
      'Чим менше T_low, тим виразніше видно фінальний порядок'
    ]
  },
  'T_const': {
    title: 'T_const · стала температура',
    description: 'Температура, яка підтримується протягом усього розрахунку у режимі "Стала температура". Дозволяє дослідити поведінку системи при заданій T.',
    formula: 'T_{\\text{const}} \\in [0.01,\\, 5.0]',
    notes: [
      'Висока T_const → безлад з вільними дефектами ±½',
      'Низька T_const → квазідалекий порядок: дефекти зв\'язані в пари',
      'Орієнтир переходу БКТ для квадратної ґратки: T ≈ 0.45',
      'Строго канонічно — лише з ланжевенівським термостатом'
    ]
  },
  'T_init': {
    title: 'T_init · стартова температура',
    description: 'Температура, до якої нормуються кутові швидкості на початку, коли система НЕ нагрівається/охолоджується протоколом — тобто у режимах "Вільна еволюція" і "Стала енергія". Дозволяє явно вибрати стартовий рівень кінетичної енергії для будь-якого типу стану.',
    formula: 'T_{\\text{init}} \\in [0.001,\\, 5.0]',
    notes: [
      'Використовується лише у режимах "Вільна еволюція" та "Стала енергія"',
      'У інших режимах ігнорується (старт визначається протоколом)',
      'Типове значення 1.0 — система помітно ворушиться, але не у газоподібному стані',
      'Маленьке T_init → майже статичний старт (особливо для кристалу/полікристалу)'
    ]
  },
  'quench_steps': {
    title: 'quench steps · кроки швидкого протоколу',
    description: 'Тривалість швидкої рампи — у кроках. Використовується двома режимами: "Загартовування" веде температуру від T_high до T_low, "Швидке нагрівання" — від T_low до T_high. Чим менше кроків, тим різкіша рампа: при охолодженні система не встигає впорядкуватися і лишається дефектною, при нагріванні порядок падає із запізненням щодо температури.',
    formula: 'N_{\\text{quench}} \\in [500,\\, 30\\,000]',
    notes: [
      'Менше кроків → швидке загартовування → багато доменів',
      'Демонструє формування дефектної або полікристалічної структури',
      'Контраст з "slow steps" показує ефект швидкості рампи в обидва боки'
    ]
  },
  'slow_steps': {
    title: 'slow steps · кроки повільного протоколу',
    description: 'Тривалість повільної рампи — у кроках. Використовується двома режимами: "Повільне охолодження" веде температуру від T_high до T_low, "Повільне нагрівання" — у зворотному напрямку, від T_low до T_high. Чим більше кроків, тим плавніша рампа: при охолодженні це менше дефектів і більша ймовірність повного впорядкування, при нагріванні — порядок руйнується майже без запізнення щодо температури.',
    formula: 'N_{\\text{slow}} \\in [5\\,000,\\, 200\\,000]',
    notes: [
      'Більше кроків → ближче до квазірівноважного шляху, в обидва боки',
      'Типово 50 000 - 150 000',
      'Контраст з "quench steps" — ключове порівняння як при охолодженні, так і при нагріванні'
    ]
  },
  'steps_per_frame': {
    title: 'Швидкість часу',
    description: 'Темп показу. 1× — п’ять кроків інтегрування на кадр; нижче 1× кадр може не містити жодного кроку, і зміни видно покроково. На рівняння руху й крок інтегрування не впливає.',
    formula: '\\text{кроків/кадр} = 5 \\cdot \\text{множник}',
    notes: [
      'Менше — детальніше видно еволюцію',
      'Більше — швидше просувається модельний час',
      'Фізичний результат від швидкості показу не залежить'
    ]
  },
  'gamma': {
    title: 'γ · тертя ланжевенівського термостата',
    description: 'Наскільки сильно ротатори зв’язані з тепловим резервуаром: швидкість затухання кутової швидкості і разом з нею амплітуда теплового шуму. Рівноважний стан від γ не залежить, а швидкість його встановлення й кінетика областей — залежать.',
    formula: '\\omega \\leftarrow a\\,\\omega + \\sqrt{T(1-a^2)}\\,\\xi, \\qquad a = e^{-\\gamma\\,dt}',
    notes: [
      'Діє лише поки термостат увімкнений; у вільній еволюції не використовується',
      'Мале γ — слабкий зв’язок, система довго «пам’ятає» стару температуру',
      'Велике γ — сильне тертя, рух стає дифузійним'
    ]
  },
  'eps': {
    title: 'ε · поріг межі області',
    description: 'Сусідні ротатори належать одній орієнтаційній області, якщо кут між їхніми осями не перевищує ε; інакше між ними межа. Протилежні напрямки осі рівноцінні. Впливає лише на аналіз областей, а не на сили.',
    formula: '|\\Delta\\varphi| > \\varepsilon \\;\\Rightarrow\\; \\text{межа області}',
    notes: [
      'Менший ε → більше меж, менші області',
      'Більший ε → менше меж; надто великий зшиває поле в одну фіктивну область',
      'Задається в радіанах: 0.35 рад ≈ 20°',
      'Можна змінювати будь-коли — аналіз перерахується'
    ]
  }
};

function getObservableInfo(key) {
  // Спочатку шукаємо у параметрах (для повзунків)
  if (PARAMETER_INFO[key]) return PARAMETER_INFO[key];

  // Потім у спостережуваних (для легенд графіків)
  const isAsymptotic = key.endsWith('_as');
  const baseKey = key.replace('_as', '');
  const base = OBSERVABLE_INFO[baseKey];
  if (!base) return null;
  return isAsymptotic ? { ...base, suffix: AS_SUFFIX } : base;
}

// Створюємо один спільний DOM-елемент для тултіпа
const infoTooltip = document.createElement('div');
infoTooltip.className = 'info-tooltip';
document.body.appendChild(infoTooltip);

function renderInfoTooltip(info) {
  // Структуру збираємо вручну, бо innerHTML стирає KaTeX-ноди
  infoTooltip.innerHTML = '';

  const title = document.createElement('div');
  title.className = 'it-title';
  title.textContent = info.title;
  infoTooltip.appendChild(title);

  if (info.description) {
    const desc = document.createElement('div');
    desc.className = 'it-desc';
    desc.textContent = info.description;
    infoTooltip.appendChild(desc);
  }

  if (info.formula) {
    const formula = document.createElement('div');
    formula.className = 'it-formula';
    // Якщо KaTeX доступний — рендеримо як математику;
    // інакше — фолбек на текст
    if (typeof katex !== 'undefined' && katex.render) {
      try {
        katex.render(info.formula, formula, {
          throwOnError: false,
          displayMode: false,
          output: 'html'
        });
      } catch (e) {
        formula.textContent = info.formula;
      }
    } else {
      formula.textContent = info.formula;
    }
    infoTooltip.appendChild(formula);
  }

  if (info.notes && info.notes.length) {
    const ul = document.createElement('ul');
    ul.className = 'it-notes';
    for (const note of info.notes) {
      const li = document.createElement('li');
      li.textContent = note;
      ul.appendChild(li);
    }
    infoTooltip.appendChild(ul);
  }

  if (info.suffix) {
    const suffix = document.createElement('div');
    suffix.className = 'it-suffix';
    suffix.textContent = info.suffix;
    infoTooltip.appendChild(suffix);
  }
}

function positionInfoTooltip(targetEl) {
  const rect = targetEl.getBoundingClientRect();
  // Спочатку показуємо, щоб виміряти реальний розмір
  infoTooltip.style.left = '0px';
  infoTooltip.style.top = '0px';
  const tipRect = infoTooltip.getBoundingClientRect();

  // За замовчуванням — під елементом, центровано по горизонталі
  let left = rect.left + rect.width / 2 - tipRect.width / 2;
  let top = rect.bottom + 10;

  // Якщо вилазить вправо — зсуваємо вліво
  if (left + tipRect.width > window.innerWidth - 12) {
    left = window.innerWidth - tipRect.width - 12;
  }
  // Якщо вилазить вліво — притискаємо
  if (left < 12) left = 12;

  // Якщо вилазить вниз — показуємо над елементом
  if (top + tipRect.height > window.innerHeight - 12) {
    top = rect.top - tipRect.height - 10;
    // Якщо й зверху не влізає — просто притискаємо донизу
    if (top < 12) top = Math.max(12, window.innerHeight - tipRect.height - 12);
  }

  infoTooltip.style.left = left + 'px';
  infoTooltip.style.top = top + 'px';
}

let infoShowTimer = null;
let infoHideTimer = null;

function showInfoTooltip(targetEl) {
  const key = targetEl.dataset.info;
  const info = getObservableInfo(key);
  if (!info) return;

  clearTimeout(infoHideTimer);
  clearTimeout(infoShowTimer);

  infoShowTimer = setTimeout(() => {
    renderInfoTooltip(info);
    positionInfoTooltip(targetEl);
    infoTooltip.classList.add('visible');
  }, 180);
}

function hideInfoTooltip() {
  clearTimeout(infoShowTimer);
  clearTimeout(infoHideTimer);
  infoHideTimer = setTimeout(() => {
    infoTooltip.classList.remove('visible');
  }, 80);
}

function attachLegendTooltips() {
  // Селектор охоплює і легенди графіків, і підписи повзунків
  const items = document.querySelectorAll(
    '.legend-item[data-info], .slider-label .name[data-info]'
  );
  items.forEach(item => {
    item.addEventListener('mouseenter', () => showInfoTooltip(item));
    item.addEventListener('mouseleave', hideInfoTooltip);
    // Тач-підтримка: на тап показуємо ненадовго
    item.addEventListener('touchstart', (e) => {
      e.preventDefault();
      showInfoTooltip(item);
      setTimeout(hideInfoTooltip, 4500);
    }, { passive: false });
  });
}

attachLegendTooltips();

// Закриваємо тултіп при скролі сторінки
window.addEventListener('scroll', () => {
  if (infoTooltip.classList.contains('visible')) {
    infoTooltip.classList.remove('visible');
    clearTimeout(infoShowTimer);
  }
}, { passive: true });

document.getElementById('startBtn').addEventListener('click', () => {
  state.running = true;
  updateStatus();
});

document.getElementById('pauseBtn').addEventListener('click', () => {
  state.running = false;
  updateStatus();
});

document.getElementById('resetBtn').addEventListener('click', resetSim);


/* ============================================================
   ЕКСПОРТ ДАНИХ — CSV, PNG, JSON
   ============================================================ */

function timestampForFilename() {
  const d = new Date();
  const pad = n => String(n).padStart(2, '0');
  return `${d.getFullYear()}${pad(d.getMonth()+1)}${pad(d.getDate())}_${pad(d.getHours())}${pad(d.getMinutes())}${pad(d.getSeconds())}`;
}

function triggerDownload(blob, filename) {
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  setTimeout(() => URL.revokeObjectURL(url), 200);
}

function flashButton(btn) {
  const original = btn.style.borderColor;
  const originalColor = btn.style.color;
  btn.style.borderColor = 'var(--good)';
  btn.style.color = 'var(--good)';
  setTimeout(() => {
    btn.style.borderColor = original;
    btn.style.color = originalColor;
  }, 600);
}

/* ----- CSV ----- */

function exportCSV() {
  const h = state.history;
  if (h.t.length === 0) {
    alert('Історія порожня. Запусти симуляцію — і експортуй знову.');
    return;
  }

  const meta = [
    '# 2D ансамбль ротаторів — експорт історії',
    `# exported_at = ${new Date().toISOString()}`,
    `# N = ${state.N}` + `, M = ${totalRotators()}`,
    `# lattice = ${state.lattice}` + `, z = ${latticeDef().z}` + `, bonds = ${topo().nb * totalRotators()}`,
    `# dt = ${state.dt}`,
    `# initial_state = ${state.initial_state}`,
    `# mode = ${state.mode}`,
    `# T_high = ${state.T_high}`,
    `# T_low = ${state.T_low}`,
    `# T_const = ${state.T_const}`,
    `# T_init = ${state.T_init}`,
    `# quench_steps = ${state.quench_steps}`,
    `# slow_cooling_steps = ${state.slow_cooling_steps}`,
    `# GRAIN_EPS = ${state.GRAIN_EPS}`,
    `# after = ${state.after}`,
    `# seed = ${state.seed}`,
    `# thermostat = ${state.thermostat}`,
    `# gamma = ${state.gamma}`,
    `# entropy_bins = ${entropyBins(topo().nb * totalRotators())}`,
    `# T = 2K/M (один обертальний ступінь вільності на ротатор)`,
    `# Q = |<exp(2i*phi)>| — нематичний параметр порядку (раніше R2)`,
    `# step = ${state.step_counter}`,
    `# sim_time = ${state.sim_time.toFixed(6)}`,
  ];

  const lines = [...meta, 't,E_per_M,K_per_M,U_per_M,T,Q,S,L_per_sqrtM,n_boundaries,n_vortex_plus,n_vortex_minus,E_as_per_M,K_as_per_M,U_as_per_M,Q_as,S_as,L_as_per_sqrtM'];

  for (let i = 0; i < h.t.length; i++) {
    lines.push([
      h.t[i].toFixed(6),
      h.E[i].toFixed(8),
      h.K[i].toFixed(8),
      h.U[i].toFixed(8),
      h.Tm[i].toFixed(8),
      h.R[i].toFixed(8),
      h.S[i].toFixed(8),
      h.L[i].toFixed(8),
      (h.B[i] !== undefined ? h.B[i] : ''),
      (h.Vp[i] !== undefined ? h.Vp[i] : ''),
      (h.Vm[i] !== undefined ? h.Vm[i] : ''),
      h.E_as[i].toFixed(8),
      h.K_as[i].toFixed(8),
      h.U_as[i].toFixed(8),
      h.R_as[i].toFixed(8),
      h.S_as[i].toFixed(8),
      h.L_as[i].toFixed(8)
    ].join(','));
  }

  const blob = new Blob([lines.join('\n')], { type: 'text/csv;charset=utf-8;' });
  const filename = `rotators2D_${state.lattice}_${state.initial_state}_${state.mode}_N${state.N}_${timestampForFilename()}.csv`;
  triggerDownload(blob, filename);
  flashButton(document.getElementById('csvBtn'));
}

/* ----- JSON CONFIG ----- */

function exportConfig() {
  const config = {
    _meta: {
      exported_at: new Date().toISOString(),
      app: '2D-rotators-lab',
      version: '1.0'
    },
    N: state.N,
    lattice: state.lattice,
    dt: state.dt,
    T_high: state.T_high,
    T_low: state.T_low,
    T_const: state.T_const,
    T_init: state.T_init,
    quench_steps: state.quench_steps,
    slow_cooling_steps: state.slow_cooling_steps,
    speedIdx: state.speedIdx,
    GRAIN_EPS: state.GRAIN_EPS,
    initial_state: state.initial_state,
    mode: state.mode,
    after: state.after,
    seed: state.seed,
    thermostat: state.thermostat,
    gamma: state.gamma,
    showBoundaries: state.showBoundaries,
    view: viewMode,
    torusYaw: state.torusYaw,
    torusPitch: state.torusPitch,
    torusZoom: state.torusZoom
  };

  const blob = new Blob([JSON.stringify(config, null, 2)], { type: 'application/json;charset=utf-8;' });
  const filename = `rotators2D_config_${state.lattice}_${state.initial_state}_${state.mode}_${timestampForFilename()}.json`;
  triggerDownload(blob, filename);
}

function importConfig(file) {
  const reader = new FileReader();
  reader.onload = (e) => {
    try {
      const config = JSON.parse(e.target.result);
      const applied = applyConfig(config);
      if (applied > 0) {
      } else {
        alert('У файлі не знайдено валідних параметрів.');
      }
    } catch (err) {
      alert('Помилка читання JSON: ' + err.message);
    }
  };
  reader.onerror = () => alert('Не вдалось прочитати файл.');
  reader.readAsText(file);
}

/* Допустимі межі — ті самі, що й у повзунків. Значення поза межами
   не застосовується: краще відмовитись, ніж запустити N = 0 чи dt = 5. */
const CONFIG_LIMITS = {
  N: [8, 128, true], dt: [0.002, 0.05], T_high: [0.01, 5], T_low: [0.001, 1],
  T_const: [0.01, 5], T_init: [0.001, 5], quench_steps: [500, 30000, true],
  slow_cooling_steps: [5000, 200000, true], speedIdx: [0, 6, true],
  GRAIN_EPS: [0.05, 1.2], seed: [0, 4294967295, true], gamma: [0.01, 10],
  torusYaw: [-10, 10], torusPitch: [-10, 10], torusZoom: [0.2, 5]
};

function applyConfig(config) {
  let applied = 0;
  const rejected = [];

  for (const [key, [lo, hi, int]] of Object.entries(CONFIG_LIMITS)) {
    if (!(key in config)) continue;
    const v = config[key];
    if (typeof v !== 'number' || !Number.isFinite(v) || v < lo || v > hi || (int && !Number.isInteger(v))) {
      rejected.push(`${key} = ${JSON.stringify(v)} (допустимо ${lo}…${hi}${int ? ', ціле' : ''})`);
      continue;
    }
    state[key] = v;
    applied++;
  }
  if (Number.isInteger(config.speedIdx) && SPEEDS[config.speedIdx] !== undefined)
    state.steps_per_frame = SPEEDS[state.speedIdx] * SPEED_BASE;
  if (config.thermostat && ['langevin', 'rescale'].includes(config.thermostat)) {
    state.thermostat = config.thermostat;
    applied++;
  }
  if (rejected.length) alert('Ці параметри поза допустимими межами й не застосовані:\n' + rejected.join('\n'));

  if (config.lattice && Object.prototype.hasOwnProperty.call(LATTICE_DEFS, config.lattice)) {
    state.lattice = config.lattice;
    applied++;
  }
  if (config.initial_state && ['gas', 'crystal', 'polycrystal'].includes(config.initial_state)) {
    state.initial_state = config.initial_state;
    applied++;
  }
  // Старі файли могли містити об'єднаний режим: розкладаємо його
  // на пару «режим + після рампи».
  if (config.mode === 'quench_const_E') {
    state.mode = 'quench';
    state.after = 'const_E';
    applied++;
  } else if (config.mode && ['free', 'quench', 'slow', 'heat', 'heat_quench', 'const_T', 'const_E'].includes(config.mode)) {
    state.mode = config.mode;
    applied++;
  }
  if (config.after && ['free', 'const_E'].includes(config.after)) {
    state.after = config.after;
    applied++;
  }
  if (typeof config.showBoundaries === 'boolean') {
    state.showBoundaries = config.showBoundaries;
    applied++;
  }
  if (config.view && ['plane', 'torus'].includes(config.view)) {
    viewMode = config.view;
    applied++;
  }

  if (applied > 0) {
    syncUIFromState();
    resetSim();
  }
  return applied;
}

function syncUIFromState() {
  const map = [
    ['N_slider', 'N_val', 'N', v => v.toString()],
    ['dt_slider', 'dt_val', 'dt', v => v.toFixed(3)],
    ['Thigh_slider', 'Thigh_val', 'T_high', v => v.toFixed(2)],
    ['Tlow_slider', 'Tlow_val', 'T_low', v => v.toFixed(4)],
    ['Tinit_slider', 'Tinit_val', 'T_init', v => v.toFixed(3)],
    ['Tconst_slider', 'Tconst_val', 'T_const', v => v.toFixed(2)],
    ['quench_slider', 'quench_val', 'quench_steps', v => v.toString()],
    ['slow_slider', 'slow_val', 'slow_cooling_steps', v => v.toString()],
    ['speed_slider', 'speed_val', 'speedIdx', v => SPEEDS[v] + '×'],
    ['eps_slider', 'eps_val', 'GRAIN_EPS', v => v.toFixed(2)],
    ['gamma_slider', 'gamma_val', 'gamma', v => v.toFixed(2)],
  ];
  for (const [slId, valId, prop, fmt] of map) {
    const sl = document.getElementById(slId);
    const v = document.getElementById(valId);
    if (sl && v) {
      sl.value = state[prop];
      v.textContent = fmt(state[prop]);
    }
  }
  if (typeof refreshControlLocks === 'function') refreshControlLocks(true);
  latticeDropdown.setValue(state.lattice);
  initialStateDropdown.setValue(state.initial_state);
  modeDropdown.setValue(state.mode);
  afterDropdown.setValue(state.after);
  thermostatDropdown.setValue(state.thermostat);
  if (typeof seedInput !== 'undefined') seedInput.value = state.seed;
  updateLatticeLabels();
  document.querySelectorAll('#viewToggle button').forEach(btn => {
    btn.classList.toggle('active', btn.dataset.view === viewMode);
  });
  rotorsCanvas.style.cursor = viewMode === 'torus' ? 'grab' : 'default';
}

/* ----- PNG ----- */

/* Межі непрозорого вмісту канви.
   Канва ротаторів очищується в прозорість (clearRect), тому все,
   що намальовано, має alpha > 0, а поля навколо ґратки — alpha = 0.
   Повертаємо прямокутник вмісту з запасом pad у пікселях канви
   або null, якщо канва порожня чи піксели недоступні. */
function contentBounds(src, pad) {
  const w = src.width, h = src.height;
  let data;
  try {
    data = src.getContext('2d').getImageData(0, 0, w, h).data;
  } catch (e) {
    return null;              // канва без 2D-контексту або захищена
  }
  let minX = w, minY = h, maxX = -1, maxY = -1;
  for (let y = 0; y < h; y++) {
    const row = y * w * 4;
    for (let x = 0; x < w; x++) {
      if (data[row + x * 4 + 3] !== 0) {
        if (x < minX) minX = x;
        if (x > maxX) maxX = x;
        if (y < minY) minY = y;
        if (y > maxY) maxY = y;
      }
    }
  }
  if (maxX < 0) return null;  // нічого не намальовано — не обрізаємо
  const p = Math.max(0, pad | 0);
  const x0 = Math.max(0, minX - p), y0 = Math.max(0, minY - p);
  const x1 = Math.min(w - 1, maxX + p), y1 = Math.min(h - 1, maxY + p);
  return { x: x0, y: y0, w: x1 - x0 + 1, h: y1 - y0 + 1 };
}

/* opts.trim — обрізати порожні поля навколо вмісту.
   Застосовується до канви ротаторів: її пропорції задані версткою
   панелі, а ґратка завжди квадратна чи ромбічна, тож без обрізання
   у файл потрапляють широкі білі смуги з боків.
   Графіки не обрізаємо: їхні поля — це місце під підписи осей. */
function exportCanvasAsPNG(canvas, baseName, drawFn, opts) {
  // Переотримуємо свіжий кадр з потрібним фоном
  if (drawFn) drawFn();

  const o = opts || {};
  let box = null;
  if (o.trim) {
    const dpr = window.devicePixelRatio || 1;
    box = contentBounds(canvas, Math.round((o.pad != null ? o.pad : 8) * dpr));
  }
  if (!box) box = { x: 0, y: 0, w: canvas.width, h: canvas.height };

  const out = document.createElement('canvas');
  out.width = box.w;
  out.height = box.h;
  const ctx = out.getContext('2d');

  // Фон, що матчить світлу тему сайту
  ctx.fillStyle = '#ffffff';
  ctx.fillRect(0, 0, out.width, out.height);
  ctx.drawImage(canvas, box.x, box.y, box.w, box.h, 0, 0, box.w, box.h);

  out.toBlob(blob => {
    const filename = `${baseName}_${timestampForFilename()}.png`;
    triggerDownload(blob, filename);
  }, 'image/png');
}

/* ----- ПРИВ'ЯЗКИ ----- */

document.getElementById('csvBtn').addEventListener('click', exportCSV);


document.getElementById('pngRotors').addEventListener('click', () => {
  exportCanvasAsPNG(rotorsCanvas, `rotors2D_${viewMode}_N${state.N}`, drawRotators, { trim: true });
  flashButton(document.getElementById('pngRotors'));
});
document.getElementById('pngEnergy').addEventListener('click', () => {
  exportCanvasAsPNG(energyCanvas, `energy2D_${state.mode}_N${state.N}`, drawEnergyGraph);
  flashButton(document.getElementById('pngEnergy'));
});
document.getElementById('pngObs').addEventListener('click', () => {
  exportCanvasAsPNG(obsCanvas, `observables2D_${state.mode}_N${state.N}`, drawObservablesGraph);
  flashButton(document.getElementById('pngObs'));
});
document.getElementById('pngEnergyAs').addEventListener('click', () => {
  exportCanvasAsPNG(energyAsCanvas, `energy2D_asymptotic_${state.mode}_N${state.N}`, drawEnergyAsGraph);
  flashButton(document.getElementById('pngEnergyAs'));
});
document.getElementById('pngObsAs').addEventListener('click', () => {
  exportCanvasAsPNG(obsAsCanvas, `observables2D_asymptotic_${state.mode}_N${state.N}`, drawObservablesAsGraph);
  flashButton(document.getElementById('pngObsAs'));
});

/* ============================================================
   ЧАСОВИЙ СКРАБЕР
   ============================================================ */

const scrubberEl = document.getElementById('scrubber');
const scrubberTrack = document.getElementById('scrubberTrack');
const scrubberFill = document.getElementById('scrubberFill');
const scrubberThumb = document.getElementById('scrubberThumb');
const scrubberTime = document.getElementById('scrubberTime');
const scrubberBackBtn = document.getElementById('scrubberBackBtn');

let scrubberDragging = false;

function updateScrubberUI() {
  const len = state.history.t.length;
  if (len === 0) {
    scrubberFill.style.width = '0%';
    scrubberThumb.style.left = '0%';
    scrubberTime.innerHTML = '<span class="live">live</span>';
    scrubberBackBtn.hidden = true;
    return;
  }

  let idx;
  if (state.scrub_index !== null) {
    idx = state.scrub_index;
  } else {
    idx = len - 1;
  }
  idx = Math.max(0, Math.min(idx, len - 1));

  const pct = len > 1 ? (idx / (len - 1)) * 100 : 100;
  scrubberFill.style.width = pct + '%';
  scrubberThumb.style.left = pct + '%';

  if (state.scrub_index !== null) {
    const t = state.history.t[idx];
    scrubberTime.textContent = `t = ${t.toFixed(2)}`;
    scrubberBackBtn.hidden = false;
  } else {
    scrubberTime.innerHTML = '<span class="live">live</span>';
    scrubberBackBtn.hidden = true;
  }
}

function pointerXToIndex(clientX) {
  const rect = scrubberTrack.getBoundingClientRect();
  let frac = (clientX - rect.left) / rect.width;
  frac = Math.max(0, Math.min(1, frac));
  const len = state.history.t.length;
  if (len === 0) return 0;
  return Math.round(frac * (len - 1));
}

function startScrub(clientX) {
  if (state.history.t.length < 2) return;
  scrubberDragging = true;
  scrubberEl.classList.add('scrubbing');
  // Скраб = пауза, щоб симуляція не "тікала"
  if (state.running) {
    state.running = false;
    updateStatus();
  }
  doScrub(clientX);
}

function doScrub(clientX) {
  const idx = pointerXToIndex(clientX);
  state.scrub_index = idx;
  updateScrubberUI();
  drawRotators();
  // Перерендерюємо графіки, щоб синхронно показати crosshair (див. далі)
  state.hover_index = idx;
  drawEnergyGraph();
  drawObservablesGraph();
  drawEnergyAsGraph();
  drawObservablesAsGraph();
}

function endScrub() {
  scrubberDragging = false;
  scrubberEl.classList.remove('scrubbing');
}

scrubberTrack.addEventListener('mousedown', (e) => {
  e.preventDefault();
  startScrub(e.clientX);
});
scrubberTrack.addEventListener('touchstart', (e) => {
  e.preventDefault();
  if (e.touches.length > 0) startScrub(e.touches[0].clientX);
}, { passive: false });

window.addEventListener('mousemove', (e) => {
  if (scrubberDragging) doScrub(e.clientX);
});
window.addEventListener('touchmove', (e) => {
  if (scrubberDragging && e.touches.length > 0) doScrub(e.touches[0].clientX);
}, { passive: true });

window.addEventListener('mouseup', endScrub);
window.addEventListener('touchend', endScrub);
window.addEventListener('touchcancel', endScrub);

function exitScrubMode() {
  state.scrub_index = null;
  state.hover_index = null;
  updateScrubberUI();
  drawRotators();
  drawEnergyGraph();
  drawObservablesGraph();
  drawEnergyAsGraph();
  drawObservablesAsGraph();
}

scrubberBackBtn.addEventListener('click', exitScrubMode);

// Старт симуляції автоматично виходить зі скраба
document.getElementById('startBtn').addEventListener('click', () => {
  if (state.scrub_index !== null) exitScrubMode();
});

/* ----- ВІДЕО ІСТОРІЇ -----
   Програє збережені кадри історії від початку до останнього і кодує
   їх у відео (js/rotator-video.js). Розрахунок на цей час ставиться
   на паузу; перед записом меню питає швидкість відео (типово 1×).
   Повторне натискання кнопки, «Старт», «Скинути» або
   повзунок часу зупиняють запис. */
const videoState = { busy: false, cancel: false, external: false, resized: false };

function cancelVideoExternally() {
  if (videoState.busy) { videoState.cancel = true; videoState.external = true; }
}
for (const id of ['startBtn', 'resetBtn']) {
  document.getElementById(id).addEventListener('click', cancelVideoExternally);
}
// Зміна розміру вікна змінює розмір канви посеред запису — зупиняємо.
window.addEventListener('resize', () => {
  if (videoState.busy) { videoState.cancel = true; videoState.resized = true; }
});
scrubberTrack.addEventListener('mousedown', cancelVideoExternally);
scrubberTrack.addEventListener('touchstart', cancelVideoExternally, { passive: true });

// Safari губить click, якщо текст під курсором замінили між натисканням
// і відпусканням, а напис «відео NN% · стоп» під час запису оновлюється
// постійно. Тому зупинку ловимо вже на pointerdown, а click, що прийде
// слідом, ігноруємо (інакше він міг би запустити новий запис).
let videoStopPressed = false;
document.getElementById('videoRotors').addEventListener('pointerdown', (e) => {
  if (e.button !== 0 || !videoState.busy) return;
  videoState.cancel = true;
  videoStopPressed = true;
  setTimeout(() => { videoStopPressed = false; }, 700);
});

document.getElementById('videoRotors').addEventListener('click', async () => {
  const btn = document.getElementById('videoRotors');
  if (videoStopPressed) { videoStopPressed = false; return; }
  if (videoState.busy) { videoState.cancel = true; return; }
  const idle = '↓ відео';                     // напис кнопки у спокої
  const warn = text => { if (window.RotatorVideo) RotatorVideo.toast(btn, text); };

  const times = snapStore.t.slice();
  const valid = times;                         // кадри історії
  if (valid.length < 2 || !window.RotatorVideo) { warn('Замало історії: спершу запустіть розрахунок'); return; }

  // Швидкість відео: 1× — той самий темп, що на екрані при швидкості
  // часу 1× (SPEED_BASE кроків на кадр, 60 кадрів/с), незалежно від
  // того, на якій швидкості йшов сам розрахунок.
  const rate = SPEED_BASE * 60 * state.dt;
  const speed = await RotatorVideo.chooseSpeed(btn, { times, rate });
  if (speed === null || videoState.busy) return;
  const plan = speed === 'fit' ? RotatorVideo.plan(valid.length) : RotatorVideo.planBySpeed(times, rate, speed);
  if (plan.frames < 2) { warn('Замало історії для цієї швидкості'); return; }
  const speedTag = speed === 'fit' ? '' : `_x${speed}`;
  const speedMark = speed === 'fit' ? '' : '   ' + String(speed).replace('.', ',') + '×';
  let lastK = -1;
  const saved = { running: state.running, scrub: state.scrub_index, hover: state.hover_index };
  state.running = false;
  updateStatus();
  videoState.busy = true; videoState.cancel = false; videoState.external = false; videoState.resized = false;
  state.videoExport = true;                    // блокує стороннє малювання поля
  let message = null;
  try {
    const res = await RotatorVideo.export({
      canvas: rotorsCanvas,
      frames: plan.frames,
      fps: plan.fps,
      baseName: `rotors2D_${viewMode}_history_N${state.N}${speedTag}`,
      draw: i => {
        const k = plan.pick[i];
        if (!snapStore.q[k]) return '';
        snapStore.override = k;
        // повзунок часу на сторінці рухається разом із записом
        state.scrub_index = nearestIndex(state.history.t, snapStore.t[k]);
        if (k !== lastK) {                         // повторний кадр не перемальовуємо
          state.videoOwnDraw = true;
          try { drawRotators(); } finally { state.videoOwnDraw = false; }
          lastK = k;
        }
        return 't = ' + snapStore.t[k].toFixed(2) + speedMark;
      },
      onProgress: p => { const s = 'відео ' + Math.round(100 * p) + '% · стоп'; if (btn.textContent !== s) btn.textContent = s; },
      isCancelled: () => videoState.cancel,
    });
    if (res.ok) flashButton(btn);
  } catch (e) {
    console.error(e);
    message = 'Відео не вдалося записати';
  } finally {
    snapStore.override = null;
    state.videoExport = false;
    state.videoOwnDraw = false;
    videoState.busy = false;
    btn.textContent = idle;
    // Якщо запис зупинили «Старт», «Скинути» чи повзунок, стан уже
    // змінив користувач — не перезаписуємо його.
    if (!videoState.external) {
      state.scrub_index = saved.scrub;
      state.hover_index = saved.hover;
      state.running = saved.running;
      updateStatus();
    }
    updateScrubberUI();
    redrawAll();
  }
  if (videoState.resized) message = 'Запис зупинено: змінився розмір вікна';
  if (message) warn(message);
});

/* ============================================================
   CROSSHAIR — синхронний на 4 графіках
   ============================================================ */

const crosshairTooltip = document.createElement('div');
crosshairTooltip.className = 'crosshair-tooltip';
document.body.appendChild(crosshairTooltip);

// Метадані позицій графіків (mirror padL/padR/padT/padB з функцій малювання)
const GRAPH_PADS = { padL: 50, padR: 22, padT: 16, padB: 28 };

function graphCanvases() {
  return [energyCanvas, obsCanvas, energyAsCanvas, obsAsCanvas];
}

function getGraphMetrics(canvas) {
  const rect = canvas.getBoundingClientRect();
  return {
    rect,
    innerLeft: rect.left + GRAPH_PADS.padL,
    innerRight: rect.right - GRAPH_PADS.padR,
    innerTop: rect.top + GRAPH_PADS.padT,
    innerBottom: rect.bottom - GRAPH_PADS.padB
  };
}

function clientXToIndex(canvas, clientX) {
  const m = getGraphMetrics(canvas);
  const t = state.history.t;
  if (t.length < 2) return null;
  let frac = (clientX - m.innerLeft) / (m.innerRight - m.innerLeft);
  if (frac < 0 || frac > 1) return null;
  // Мапимо у час, далі шукаємо найближчий index у history.t.
  // У межах одного запуску time monotonic, тож робимо лінійне наближення:
  const tMin = t[0], tMax = t[t.length - 1];
  const targetT = tMin + frac * (tMax - tMin);
  // Бінарний пошук для швидкості
  let lo = 0, hi = t.length - 1;
  while (lo < hi) {
    const mid = (lo + hi) >> 1;
    if (t[mid] < targetT) lo = mid + 1;
    else hi = mid;
  }
  if (lo > 0 && Math.abs(t[lo - 1] - targetT) < Math.abs(t[lo] - targetT)) lo--;
  return lo;
}

function renderCrosshairTooltip(idx, clientX, clientY) {
  const h = state.history;
  if (idx < 0 || idx >= h.t.length) return;

  crosshairTooltip.innerHTML = '';

  const time = document.createElement('div');
  time.className = 'ct-time';
  time.textContent = `t = ${h.t[idx].toFixed(3)}`;
  crosshairTooltip.appendChild(time);

  const rows = [
    ['E/M', h.E[idx], 'var(--c-E)'],
    ['K/M', h.K[idx], 'var(--c-K)'],
    ['U/M', h.U[idx], 'var(--c-U)'],
    ['T',   h.Tm[idx], 'var(--c-T)'],
    ['Q',   h.R[idx], 'var(--c-R)'],
    ['±½',  (h.Vp[idx] !== undefined && h.Vm[idx] !== undefined) ? h.Vp[idx] + h.Vm[idx] : NaN, 'var(--text-mute)'],
    ['S',   h.S[idx], 'var(--c-S)'],
    ['L/√M', h.L[idx], 'var(--c-L)']
  ];

  for (const [key, val, color] of rows) {
    const row = document.createElement('div');
    row.className = 'ct-row';
    const k = document.createElement('span');
    k.className = 'ct-key';
    k.textContent = key;
    k.style.color = color;
    const v = document.createElement('span');
    v.className = 'ct-val';
    v.textContent = Number.isFinite(val) ? (key === '±½' ? String(val) : val.toFixed(4)) : '—';
    row.appendChild(k);
    row.appendChild(v);
    crosshairTooltip.appendChild(row);
  }

  // Позиціонування — біля курсора, з відступом і захистом від виходу за межі
  const offset = 16;
  let left = clientX + offset;
  let top  = clientY + offset;
  // Виміряти розмір
  crosshairTooltip.style.left = '-9999px';
  crosshairTooltip.style.top  = '-9999px';
  crosshairTooltip.classList.add('visible');
  const tipRect = crosshairTooltip.getBoundingClientRect();
  if (left + tipRect.width > window.innerWidth - 8) left = clientX - tipRect.width - offset;
  if (top + tipRect.height > window.innerHeight - 8) top = clientY - tipRect.height - offset;
  if (left < 8) left = 8;
  if (top < 8) top = 8;
  crosshairTooltip.style.left = left + 'px';
  crosshairTooltip.style.top  = top + 'px';
}

function hideCrosshair() {
  state.hover_index = null;
  crosshairTooltip.classList.remove('visible');
  drawEnergyGraph();
  drawObservablesGraph();
  drawEnergyAsGraph();
  drawObservablesAsGraph();
}

let crosshairRAF = null;
function attachCrosshairHandlers() {
  graphCanvases().forEach(canvas => {
    canvas.addEventListener('mousemove', (e) => {
      if (scrubberDragging) return; // не конфліктуємо зі скрабом
      if (crosshairRAF) return;
      crosshairRAF = requestAnimationFrame(() => {
        crosshairRAF = null;
        const idx = clientXToIndex(canvas, e.clientX);
        if (idx === null) {
          hideCrosshair();
          return;
        }
        state.hover_index = idx;
        renderCrosshairTooltip(idx, e.clientX, e.clientY);
        drawEnergyGraph();
        drawObservablesGraph();
        drawEnergyAsGraph();
        drawObservablesAsGraph();
      });
    });

    canvas.addEventListener('mouseleave', () => {
      if (scrubberDragging) return;
      hideCrosshair();
    });
  });
}
attachCrosshairHandlers();

/* ============================================================
   ПЕРЕМИКАЧ ВИДУ: ПЛОЩИНА ↔ ТОР
   ============================================================ */

document.querySelectorAll('#viewToggle button').forEach(btn => {
  btn.addEventListener('click', () => {
    setViewMode(btn.dataset.view);
  });
});

/* ============================================================
   ВЕРХНІ ТАБИ: СИМУЛЯЦІЯ ↔ ДОКУМЕНТАЦІЯ
   ============================================================ */

let docsRendered = false;

function renderDocsFormulas() {
  if (docsRendered) return;
  if (typeof katex === 'undefined' || !katex.render) {
    // KaTeX ще не завантажився — спробуємо через короткий час
    setTimeout(renderDocsFormulas, 200);
    return;
  }

  // Блочні формули
  document.querySelectorAll('.docs-content .formula-block[data-tex]').forEach(el => {
    try {
      katex.render(el.getAttribute('data-tex'), el, {
        throwOnError: false,
        displayMode: true,
        output: 'html'
      });
    } catch (e) {
      el.textContent = el.getAttribute('data-tex');
    }
  });

  // Інлайн-формули
  document.querySelectorAll('.docs-content .formula-inline[data-tex]').forEach(el => {
    try {
      katex.render(el.getAttribute('data-tex'), el, {
        throwOnError: false,
        displayMode: false,
        output: 'html'
      });
    } catch (e) {
      el.textContent = el.getAttribute('data-tex');
    }
  });

  docsRendered = true;
}

function switchPage(pageId) {
  document.querySelectorAll('.top-nav button').forEach(btn => {
    btn.classList.toggle('active', btn.dataset.page === pageId);
  });
  document.querySelectorAll('.page').forEach(page => {
    page.classList.toggle('active', page.id === `page-${pageId}`);
  });

  if (pageId === 'docs') {
    renderDocsFormulas();
    // При перемиканні скрол сторінки повертаємо догори
    window.scrollTo({ top: 0, behavior: 'instant' });
  }
}

document.querySelectorAll('.top-nav button').forEach(btn => {
  btn.addEventListener('click', () => switchPage(btn.dataset.page));
});

// Якщо у URL є якір документації — одразу відкриваємо доки
if (window.location.hash && window.location.hash.startsWith('#sec-')) {
  switchPage('docs');
  // після рендеру даємо браузеру стрибнути до якоря
  setTimeout(() => {
    const target = document.querySelector(window.location.hash);
    if (target) target.scrollIntoView({ behavior: 'smooth', block: 'start' });
  }, 350);
}

/* ============================================================
   ПІДСВІЧУВАННЯ АКТИВНОГО РОЗДІЛУ ДОК У TOC
   ============================================================ */

function setupDocsTocHighlighting() {
  const sections = Array.from(document.querySelectorAll('.docs-content section[id]'));
  const tocLinks = Array.from(document.querySelectorAll('#docsTocList a'));
  if (sections.length === 0 || tocLinks.length === 0) return;

  function onScroll() {
    if (!document.getElementById('page-docs').classList.contains('active')) return;

    const scrollY = window.scrollY + 80;
    let activeId = sections[0].id;
    for (const s of sections) {
      if (s.offsetTop <= scrollY) activeId = s.id;
    }
    tocLinks.forEach(a => {
      a.classList.toggle('active', a.getAttribute('href') === '#' + activeId);
    });
  }
  window.addEventListener('scroll', onScroll, { passive: true });
  onScroll();

  // Плавний скрол при кліку
  tocLinks.forEach(a => {
    a.addEventListener('click', (e) => {
      e.preventDefault();
      const target = document.querySelector(a.getAttribute('href'));
      if (target) target.scrollIntoView({ behavior: 'smooth', block: 'start' });
    });
  });
}
setupDocsTocHighlighting();

// Функція для малювання вертикальної лінії у поточному графіку.
// Використовує state.hover_index і автоматично перетворює його у x-координату.
function drawCrosshairLineForCanvas(ctx, w, h, t, xMin, xMax, padL, padR, padT, padB) {
  const idx = state.hover_index;
  if (idx === null || idx < 0 || idx >= t.length) return;

  const innerW = w - padL - padR;
  const innerH = h - padT - padB;
  const tx = t[idx];
  const x = padL + ((tx - xMin) / Math.max(xMax - xMin, 1e-9)) * innerW;

  // Тонка вертикальна лінія
  ctx.save();
  ctx.strokeStyle = 'rgba(217, 119, 87, 0.5)';
  ctx.lineWidth = 1;
  ctx.setLineDash([3, 3]);
  ctx.beginPath();
  ctx.moveTo(x, padT);
  ctx.lineTo(x, h - padB);
  ctx.stroke();
  ctx.setLineDash([]);

  // Точка маркер на верхній межі
  ctx.fillStyle = 'rgba(196, 95, 61, 0.9)';
  ctx.beginPath();
  ctx.arc(x, padT + 2, 3, 0, TWO_PI);
  ctx.fill();
  ctx.restore();
}



function redrawAll() {
  requestRedraw(30);
  drawRotators();
  drawEnergyGraph();
  drawObservablesGraph();
  drawEnergyAsGraph();
  drawObservablesAsGraph();
}

let resizeRAF = null;
window.addEventListener('resize', () => {
  if (resizeRAF) return;
  resizeRAF = requestAnimationFrame(() => {
    resizeRAF = null;
    redrawAll();
  });
});

/* ============================================================
   ПЕРЕЗАПУСК
   ============================================================ */

function resetSim() {
  state.running = false;
  state.step_counter = 0;
  state.sim_time = 0;
  state.E_target = null;
  state.energyUnreachable = false;
  resetSnapshots();
  state.history = {
    t: [], E: [], K: [], U: [], R: [], S: [], L: [], B: [], Tm: [],
    Vp: [], Vm: [],
    E_as: [], K_as: [], U_as: [], R_as: [], S_as: [], L_as: []
  };
  state.scrub_index = null;
  state.hover_index = null;
  makeInitialState();
  measure(); // одразу записуємо нульову точку
  // Скидання повертає step_counter у 0 — саме воно розблоковує
  // структурні параметри. Примусово, бо сигнатура могла не змінитись.
  if (typeof refreshControlLocks === 'function') refreshControlLocks(true);
  updateStatus();
  if (typeof updateScrubberUI === 'function') updateScrubberUI();
  if (typeof crosshairTooltip !== 'undefined') crosshairTooltip.classList.remove('visible');
  if (typeof updateBoundaryToggleUI === 'function') updateBoundaryToggleUI();
  if (typeof updateVortexToggleUI === 'function') updateVortexToggleUI();
  redrawAll();
}

/* ============================================================
   ГОЛОВНИЙ ЦИКЛ
   ============================================================ */

let lastFrameTime = 0;

/* Малювання за потребою. Поле ротаторів і графіки перемальовуються,
   коли модель зробила крок або користувач щось зробив (миша, клавіша,
   зміна поля, розмір вікна). На паузі без жодних дій сторінка нічого
   не малює й не навантажує процесор. Лічильник дає кілька кадрів
   запасу після події, щоб домалювались залежні від неї зміни. */
let redrawFrames = 120;
function requestRedraw(n = 30) { if (redrawFrames < n) redrawFrames = n; }
for (const ev of ['pointerdown', 'pointerup', 'pointercancel', 'click', 'keydown', 'keyup',
                  'input', 'change', 'wheel', 'touchstart', 'touchend']) {
  window.addEventListener(ev, () => requestRedraw(30), { capture: true, passive: true });
}
for (const ev of ['pointermove', 'touchmove']) {
  window.addEventListener(ev, () => requestRedraw(4), { capture: true, passive: true });
}
window.addEventListener('resize', () => requestRedraw(30));
document.addEventListener('visibilitychange', () => requestRedraw(30));
function loop(t) {
  requestAnimationFrame(loop);

  // Обмеження близько 60 кадрів/с. Поріг трохи нижчий за 16,7 мс:
  // інтервали між кадрами тремтять, і поріг 16 мс час від часу
  // пропускав кадр на звичайному 60-герцовому екрані.
  if (t - lastFrameTime < 14) return;
  lastFrameTime = t;

  let stepped = false;
  if (state.running) {
    const nSteps = speedSteps();
    for (let i = 0; i < nSteps; i++) {
      simulationStep();
    }
    stepped = nSteps > 0;
  }
  if (stepped) requestRedraw(2);
  if (redrawFrames <= 0) return;
  redrawFrames--;

  drawRotators();
  // Графіки під час розрахунку оновлюються кожен третій кадр.
  if (!loop._frameSkip) loop._frameSkip = 0;
  loop._frameSkip++;
  if (loop._frameSkip >= 3 || !state.running) {
    drawEnergyGraph();
    drawObservablesGraph();
    drawEnergyAsGraph();
    drawObservablesAsGraph();
    loop._frameSkip = 0;
  }

  updateStatus();
  updateScrubberUI();
}

// СТАРТ
resetSim();
requestAnimationFrame(loop);
