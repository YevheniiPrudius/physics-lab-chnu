'use strict';

/* ============================================================
   ФІЗИЧНА МОДЕЛЬ — порт з vpython
   ============================================================ */

const TWO_PI = 2 * Math.PI;
const HALF_PI = Math.PI / 2;

// --- стан симуляції -----------------------------------------

const state = {
  N: 40,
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
  thermostat: 'langevin',  // 'langevin' — тертя + тепловий шум; 'rescale' — демонстраційне масштабування
  gamma: 1.0,              // коефіцієнт тертя ланжевенівського термостата
  seed: 12345,             // зерно генератора випадкових чисел
  rng: null,
  energyUnreachable: false, // режим «стала E»: цільова енергія нижча за U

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
    t: [], E: [], K: [], U: [], R: [], S: [], L: [], B: [],
    E_as: [], K_as: [], U_as: [], R_as: [], S_as: [], L_as: [],
    Tcur: []   // поточна температура на момент виміру (для діаграми Q(T))
  },

  // Часовий скрабер: null = live-режим, інакше — індекс у history
  scrub_index: null,
  // Crosshair: null або індекс у history (для синхронної підказки)
  hover_index: null
};

/* ---------- генератор випадкових чисел із зерном ----------
   Той самий генератор (mulberry32), що й у 3D-моделі. Зерно
   записується в CSV і JSON, тож будь-який прогін можна повторити
   точно: однакове зерно дає однаковий початковий стан і однаковий
   тепловий шум термостата. */
class RNG {
  constructor(seed) { this.s = seed >>> 0; this.spare = undefined; }
  uniform() {
    let t = this.s = (this.s + 0x6D2B79F5) >>> 0;
    t = Math.imul(t ^ (t >>> 15), t | 1);
    t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  }
  // Полярний метод Марсальї: два нормальні числа за прохід.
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

/* ---------- утиліти масивів ---------- */

function wrapAngle2Pi(arr) {
  for (let i = 0; i < arr.length; i++) {
    arr[i] = ((arr[i] % TWO_PI) + TWO_PI) % TWO_PI;
  }
}

function wrappedDifferences(phi) {
  // dphi[i] = phi[i+1] - phi[i], зведено до [-pi/2, pi/2]
  const N = phi.length;
  const d = new Float64Array(N);
  for (let i = 0; i < N; i++) {
    let dphi = phi[(i + 1) % N] - phi[i];
    dphi = ((dphi + HALF_PI) % Math.PI + Math.PI) % Math.PI - HALF_PI;
    d[i] = dphi;
  }
  return d;
}

/* ---------- рівняння руху ---------- */

function acceleration(phi) {
  const N = phi.length;
  const a = new Float64Array(N);
  for (let i = 0; i < N; i++) {
    const right = phi[(i + 1) % N];
    const left = phi[(i - 1 + N) % N];
    a[i] = Math.sin(2 * (right - phi[i])) - Math.sin(2 * (phi[i] - left));
  }
  return a;
}

function potentialEnergy(phi) {
  const N = phi.length;
  let U = 0;
  for (let i = 0; i < N; i++) {
    const d = phi[(i + 1) % N] - phi[i];
    const s = Math.sin(d);
    U += s * s;
  }
  return U;
}

function kineticEnergy(omega) {
  let K = 0;
  for (let i = 0; i < omega.length; i++) K += omega[i] * omega[i];
  return 0.5 * K;
}

function totalEnergy(phi, omega) {
  return kineticEnergy(omega) + potentialEnergy(phi);
}

function verletStep(phi, omega, dt) {
  const N = phi.length;
  const a = acceleration(phi);
  for (let i = 0; i < N; i++) {
    omega[i] += 0.5 * dt * a[i];
    phi[i] += dt * omega[i];
  }
  const a2 = acceleration(phi);
  for (let i = 0; i < N; i++) {
    omega[i] += 0.5 * dt * a2[i];
  }
}

/* Крок ланжевенівської динаміки (схема BAOAB, як у 3D-моделі):
   півкроку сили, півкроку повороту, точний крок тертя й шуму
   (процес Орнштейна–Уленбека), півкроку повороту, півкроку сили.
     ω ← a·ω + √(T(1 − a²))·ξ,  a = exp(−γ·dt),  ξ ~ N(0, 1)
   Такий термостат вибирає канонічний ансамбль: розподіл швидкостей
   максвеллівський з температурою T, і кінетична енергія флуктуює,
   як і має бути, а не притискається до заданого значення. */
function langevinStep(phi, omega, dt, T, gamma, rng) {
  const N = phi.length;
  const a = acceleration(phi);
  for (let i = 0; i < N; i++) {
    omega[i] += 0.5 * dt * a[i];
    phi[i] += 0.5 * dt * omega[i];
  }
  const c1 = Math.exp(-gamma * dt);
  const c2 = Math.sqrt(Math.max(0, T * (1 - c1 * c1)));
  for (let i = 0; i < N; i++) omega[i] = c1 * omega[i] + c2 * rng.normal();
  for (let i = 0; i < N; i++) phi[i] += 0.5 * dt * omega[i];
  const a2 = acceleration(phi);
  for (let i = 0; i < N; i++) omega[i] += 0.5 * dt * a2[i];
}

/* ---------- температура ---------- */

/* Кінетична температура за рівнорозподілом. Плоский ротатор має один
   обертальний ступінь вільності, тому T = 2K/N = (1/N)·Σω². Це єдине
   означення в моделі: його показує панель спостережень, його пишуть
   графіки й CSV. Середня швидкість не віднімається. Початкові стани й
   демонстраційний термостат обнуляють сумарний кутовий момент, вільна
   динаміка його зберігає; ланжевенівський шум його змінює, але внесок
   загального обертання в T має порядок T/N і входить у ту саму
   канонічну статистику. */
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
  // швидкостей її не дасть. Не мовчимо — стан позначається, і
  // панель спостережень показує попередження.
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
   (їх N, по одній на зв'язок): b ≈ √N, непарне, щонайменше 5.
   Непарність ставить центр середнього інтервалу на Δφ = 0, тож
   упорядкований ланцюжок дає S ≈ 0, а не ln 2 / ln b. При b ≪ N
   рівномірний безлад дає S, близьку до 1; з фіксованими 50
   інтервалами при N = 40 це було неможливо. */
function entropyBins(n) {
  return Math.max(5, 2 * Math.floor(Math.sqrt(n) / 2) + 1);
}

function entropyFromDifferences(phi, bins = entropyBins(phi.length)) {
  const d = wrappedDifferences(phi);
  const hist = new Int32Array(bins);
  const lo = -HALF_PI;
  const step = Math.PI / bins;
  let total = 0;
  for (let i = 0; i < d.length; i++) {
    let idx = Math.floor((d[i] - lo) / step);
    if (idx < 0) idx = 0;
    if (idx >= bins) idx = bins - 1;
    hist[idx]++;
    total++;
  }
  let S = 0;
  for (let i = 0; i < bins; i++) {
    if (hist[i] > 0) {
      const p = hist[i] / total;
      S -= p * Math.log(p);
    }
  }
  return S / Math.log(bins);
}

function countBoundaries(phi, eps) {
  const d = wrappedDifferences(phi);
  let b = 0;
  for (let i = 0; i < d.length; i++) if (Math.abs(d[i]) > eps) b++;
  return b;
}

function averageGrainSize(phi, eps) {
  const N = phi.length;
  const d = wrappedDifferences(phi);

  // Знаходимо позиції меж: зв'язок i—(i+1) є межею, якщо |Δφ| > ε.
  // wrappedDifferences повертає різниці по колу (включно зі зв'язком N-1 → 0).
  const boundaryAfter = new Array(N).fill(false);
  let boundaries = 0;
  for (let i = 0; i < d.length; i++) {
    if (Math.abs(d[i]) > eps) {
      boundaryAfter[i] = true;   // межа між вузлом i та i+1 (по колу)
      boundaries++;
    }
  }

  // Якщо меж немає — увесь ланцюжок є однією областю завдовжки N.
  if (boundaries === 0) return { L: N };

  // Відновлюємо довжини всіх доменів (відрізків кільця між сусідніми межами).
  // Кільце розрізане у boundaries точках на boundaries доменів.
  const lengths = [];
  // Стартуємо з першої межі, щоб коректно врахувати замкнутість.
  let start = -1;
  for (let i = 0; i < N; i++) {
    if (boundaryAfter[i]) { start = i; break; }
  }
  // Обходимо кільце від першої межі, накопичуючи довжини відрізків.
  let len = 0;
  for (let k = 1; k <= N; k++) {
    const idx = (start + k) % N;
    len++;
    if (boundaryAfter[idx]) {
      lengths.push(len);
      len = 0;
    }
  }

  // Середня довжина зерна, зважена за довжиною (area-weighted, 1D-аналог):
  //   <ℓ>_a = Σ ℓᵢ² / Σ ℓᵢ = Σ ℓᵢ² / N
  // На відміну від простого середнього <ℓ>_n = N / boundaries, це зважування
  // надає більшу вагу великим доменам; це спосіб зважування, а не захист від
  // дрібних "паразитних" доменів при високій температурі.
  let sumL2 = 0, sumL = 0;
  for (const l of lengths) { sumL2 += l * l; sumL += l; }
  if (sumL === 0) return { L: N };
  return { L: sumL2 / sumL };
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
  const phi = new Float64Array(N);
  const omega = new Float64Array(N);
  for (let i = 0; i < N; i++) {
    phi[i] = state.rng.uniform() * Math.PI;
    omega[i] = gaussian(0, Math.sqrt(T));
  }
  rescaleTemperature(omega, T);
  return { phi, omega };
}

function initializeCrystal(N, T, noise = 0.03) {
  const phi = new Float64Array(N);
  const omega = new Float64Array(N);
  for (let i = 0; i < N; i++) {
    phi[i] = noise * gaussian(0, 1);
    omega[i] = gaussian(0, Math.sqrt(T));
  }
  rescaleTemperature(omega, T);
  return { phi, omega };
}

function initializePolycrystal(N, T, grains = 6, noise = 0.04) {
  const phi = new Float64Array(N);
  const omega = new Float64Array(N);
  const G = Math.max(2, Math.min(grains, N));
  const edges = [];
  for (let g = 0; g <= G; g++) edges.push(Math.floor(g * N / G));
  const orientations = [];
  for (let g = 0; g < G; g++) orientations.push(state.rng.uniform() * Math.PI);
  for (let g = 0; g < G; g++) {
    for (let i = edges[g]; i < edges[g + 1]; i++) {
      phi[i] = orientations[g] + noise * gaussian(0, 1);
    }
  }
  for (let i = 0; i < N; i++) omega[i] = gaussian(0, Math.sqrt(T));
  rescaleTemperature(omega, T);
  return { phi, omega };
}

function makeInitialState() {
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

  state.rng = new RNG(state.seed);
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
}

/* ============================================================
   ВІЗУАЛІЗАЦІЯ — ROTATORS CANVAS (ланцюжок ↔ кільце)
   ============================================================ */

const rotorsCanvas = document.getElementById('rotorsCanvas');
const rotorsCtx = rotorsCanvas.getContext('2d');

// Стан режиму перегляду
let viewMode = 'chain';            // 'chain' | 'ring'
let viewTransition = null;          // null або {from, to, startTime, duration}

const VIEW_TRANSITION_MS = 700;

function easeInOutCubic(t) {
  return t < 0.5 ? 4 * t * t * t : 1 - Math.pow(-2 * t + 2, 3) / 2;
}

// Геометрія "чистих" режимів
function chainGeometry(N, w, h) {
  const padX = 28;
  const yLine = h * 0.5;
  const usable = w - 2 * padX;
  const dx = usable / Math.max(1, N - 1);
  const positions = [];
  for (let i = 0; i < N; i++) {
    positions.push({ x: padX + i * dx, y: yLine });
  }
  return {
    positions,
    armLen: Math.min(dx * ARM_FRACTION, 30),
    arrowW: Math.max(1.5, Math.min(dx * 0.18, 4)),
    // Для меж областей — точка під центром відрізка між сусідами
    boundaryPoint: (i) => ({
      x: padX + (i + 0.5) * dx,
      y: yLine + 36
    }),
    isRing: false
  };
}

function ringGeometry(N, w, h) {
  const cx = w / 2;
  const cy = h / 2;
  const R = Math.min(w * 0.42, h * 0.42);
  const positions = [];
  for (let i = 0; i < N; i++) {
    // починаємо зверху (−π/2) і йдемо за годинниковою стрілкою
    const theta = (i / N) * TWO_PI - Math.PI / 2;
    positions.push({
      x: cx + R * Math.cos(theta),
      y: cy + R * Math.sin(theta),
      theta
    });
  }
  // Кут між сусідами по колу — для оптимального розміру стрілки
  const arcStep = (TWO_PI * R) / N;
  return {
    positions,
    armLen: Math.min(arcStep * ARM_FRACTION, 28),
    arrowW: Math.max(1.5, Math.min(arcStep * 0.2, 4)),
    // Межі зерен — поза колом, у напрямку від центру
    boundaryPoint: (i) => {
      const t1 = positions[i].theta;
      const t2 = positions[(i + 1) % N].theta;
      // Беремо середину сектора, обережно з переходом через 2π
      let mid = (t1 + t2) / 2;
      // Якщо різниця кутів велика (тобто проходить через -π/π), корегуємо
      if (Math.abs(t2 - t1) > Math.PI) mid += Math.PI;
      const Rb = R + 14;
      return { x: cx + Rb * Math.cos(mid), y: cy + Rb * Math.sin(mid) };
    },
    centerX: cx,
    centerY: cy,
    radius: R,
    isRing: true
  };
}

function getActiveGeometry(N, w, h) {
  if (viewTransition === null) {
    return viewMode === 'ring' ? ringGeometry(N, w, h) : chainGeometry(N, w, h);
  }
  // Інтерполяція між двома станами
  const now = performance.now();
  const elapsed = now - viewTransition.startTime;
  let progress = Math.min(1, elapsed / viewTransition.duration);
  const eased = easeInOutCubic(progress);

  const a = viewTransition.from === 'ring' ? ringGeometry(N, w, h) : chainGeometry(N, w, h);
  const b = viewTransition.to   === 'ring' ? ringGeometry(N, w, h) : chainGeometry(N, w, h);

  const positions = [];
  for (let i = 0; i < N; i++) {
    positions.push({
      x: a.positions[i].x + (b.positions[i].x - a.positions[i].x) * eased,
      y: a.positions[i].y + (b.positions[i].y - a.positions[i].y) * eased
    });
  }
  const lerp = (x, y) => x + (y - x) * eased;
  const result = {
    positions,
    armLen: lerp(a.armLen, b.armLen),
    arrowW: lerp(a.arrowW, b.arrowW),
    boundaryPoint: (i) => {
      const pa = a.boundaryPoint(i);
      const pb = b.boundaryPoint(i);
      return { x: lerp(pa.x, pb.x), y: lerp(pa.y, pb.y) };
    },
    isRing: viewTransition.to === 'ring',
    transitionProgress: progress
  };

  // Завершення переходу
  if (progress >= 1) viewTransition = null;
  return result;
}

function drawRotators() {
  // Поки записується відео, поле ротаторів малює лише сам запис.
  // Звичайний цикл, повзунок, зміна розміру вікна та будь-які інші
  // виклики на цей час пропускаються, тож кадр не може змінитися між
  // малюванням і копіюванням у відео.
  if (state.videoExport && !state.videoOwnDraw) return;
  const { w, h } = setupCanvasHiDPI(rotorsCanvas, rotorsCtx);
  rotorsCtx.clearRect(0, 0, w, h);

  // Що малювати: поточний phi або знімок зі скрабера
  let phiToRender = state.phi;
  const snapQ = snapshotForDisplay();
  if (snapQ) phiToRender = Float64Array.from(snapQ, v => v * (TWO_PI / 65536));

  if (!phiToRender) return;
  const N = phiToRender.length;

  const geom = getActiveGeometry(N, w, h);
  const positions = geom.positions;

  // ---- сполучна крива між ротаторами ----
  rotorsCtx.strokeStyle = '#2f2f3a';
  rotorsCtx.lineWidth = 1.5;
  rotorsCtx.beginPath();
  for (let i = 0; i < N; i++) {
    if (i === 0) rotorsCtx.moveTo(positions[i].x, positions[i].y);
    else rotorsCtx.lineTo(positions[i].x, positions[i].y);
  }
  // У кільці замикаємо контур (періодичні межі стають видимими!)
  if (geom.isRing || (viewTransition && viewTransition.to === 'ring')) {
    rotorsCtx.lineTo(positions[0].x, positions[0].y);
  }
  rotorsCtx.stroke();

  // ---- межі зерен ----
  if (state.showBoundaries) {
    const d = wrappedDifferences(phiToRender);
    const eps = state.GRAIN_EPS;
    rotorsCtx.fillStyle = '#d96f6f';
    // Скільки меж показуємо: у кільці — всі N (включно з періодичною);
    // у ланцюжку — тільки N-1 (без замикальної, бо вона візуально невидима)
    const showingRing = geom.isRing ||
      (viewTransition && (viewTransition.to === 'ring' || viewTransition.from === 'ring'));
    const maxBoundaries = showingRing ? N : N - 1;
    for (let i = 0; i < maxBoundaries; i++) {
      if (Math.abs(d[i]) > eps) {
        const p = geom.boundaryPoint(i);
        rotorsCtx.beginPath();
        rotorsCtx.arc(p.x, p.y, 3, 0, TWO_PI);
        rotorsCtx.fill();
      }
    }
  }

  // ---- ротатори — стрілки ----
  const armLen = geom.armLen;
  const arrowW = geom.arrowW;

  for (let i = 0; i < N; i++) {
    const x = positions[i].x;
    const y = positions[i].y;
    const phi = phiToRender[i];
    const dxArrow = armLen * Math.cos(phi);
    const dyArrow = -armLen * Math.sin(phi);

    const color = angleColor(phi);

    // тінь під ротатором
    rotorsCtx.fillStyle = 'rgba(0,0,0,0.4)';
    rotorsCtx.beginPath();
    rotorsCtx.arc(x, y, 2.5, 0, TWO_PI);
    rotorsCtx.fill();

    // Риска симетрична відносно вузла і БЕЗ наконечника.
    // Директор не має голови й хвоста: φ і φ+π — той самий фізичний стан,
    // а зі стрілкою вони малювались у протилежні боки.
    rotorsCtx.strokeStyle = color;
    rotorsCtx.lineWidth = arrowW;
    rotorsCtx.lineCap = 'round';
    rotorsCtx.beginPath();
    rotorsCtx.moveTo(x - dxArrow * 0.5, y - dyArrow * 0.5);
    rotorsCtx.lineTo(x + dxArrow * 0.5, y + dyArrow * 0.5);
    rotorsCtx.stroke();

    // центральна точка
    rotorsCtx.fillStyle = '#1d1d1f';
    rotorsCtx.beginPath();
    rotorsCtx.arc(x, y, 2, 0, TWO_PI);
    rotorsCtx.fill();
  }
}

// Запуск анімаційного переходу
function setViewMode(newMode) {
  if (newMode === viewMode && viewTransition === null) return;
  if (viewTransition && viewTransition.to === newMode) return;

  // Якщо вже триває перехід — стартуємо з поточної інтерпольованої позиції
  // (простіше: просто запускаємо новий перехід "звідки був тепер")
  const from = (viewTransition && viewTransition.from) ? viewTransition.to : viewMode;
  viewTransition = {
    from: from,
    to: newMode,
    startTime: performance.now(),
    duration: VIEW_TRANSITION_MS
  };
  viewMode = newMode;

  // Оновлюємо UI тоглу
  document.querySelectorAll('#viewToggle button').forEach(btn => {
    btn.classList.toggle('active', btn.dataset.view === newMode);
  });
}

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

// Довжина риски у частках кроку між вузлами. 1.0 — риски стикаються
// кінцями, більше — перекриваються й зливаються в лінію потоку.
const ARM_FRACTION = 1.15;

function angleColor(phi) {
  const hue = ((phi % Math.PI) + Math.PI) % Math.PI / Math.PI;
  return hsv2rgb(hue, 0.78, 0.92);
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

const r2vsTCanvas = document.getElementById('r2vsTGraph');
const r2vsTCtx = r2vsTCanvas.getContext('2d');

function drawAxes(ctx, w, h, padL, padR, padT, padB, xMin, xMax, yMin, yMax, yLabel, xLabel = 't', xDigits = 1) {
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
    ctx.fillText(val.toFixed(xDigits), x, h - padB + 6);
  }

  // вісьові підписи
  ctx.fillStyle = '#6e6e73';
  ctx.font = "italic 11px 'Newsreader', Georgia, serif";
  ctx.textAlign = 'center';
  ctx.textBaseline = 'bottom';
  if (xLabel) ctx.fillText(xLabel, w - padR + 12, h - padB + 14);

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
    drawAxes(energyCtx, w, h, padL, padR, padT, padB, 0, 1, 0, 1, 'E/N · K/N · U/N');
    return;
  }

  const xMin = t[0];
  const xMax = t[t.length - 1];
  const [yMin, yMax] = autoRange([state.history.E, state.history.K, state.history.U], 0.1);

  drawAxes(energyCtx, w, h, padL, padR, padT, padB, xMin, xMax, yMin, yMax, 'E/N · K/N · U/N');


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
    drawAxes(obsCtx, w, h, padL, padR, padT, padB, 0, 1, 0, 1, 'Q · S · L/N');
    return;
  }

  const xMin = t[0];
  const xMax = t[t.length - 1];

  // L нормуємо одразу при додаванні; всі три величини в [0, 1]
  const yMin = 0;
  const yMax = 1.05;

  drawAxes(obsCtx, w, h, padL, padR, padT, padB, xMin, xMax, yMin, yMax, 'Q · S · L/N');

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
    drawAxes(energyAsCtx, w, h, padL, padR, padT, padB, 0, 1, 0, 1, 'E_as/N · K_as/N · U_as/N');
    return;
  }

  const xMin = t[0];
  const xMax = t[t.length - 1];
  const [yMin, yMax] = autoRange([state.history.E_as, state.history.K_as, state.history.U_as], 0.1);

  drawAxes(energyAsCtx, w, h, padL, padR, padT, padB, xMin, xMax, yMin, yMax, 'E_as/N · K_as/N · U_as/N');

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
    drawAxes(obsAsCtx, w, h, padL, padR, padT, padB, 0, 1, 0, 1, 'Q_as · S_as · L_as/N');
    return;
  }

  const xMin = t[0];
  const xMax = t[t.length - 1];
  const yMin = 0;
  const yMax = 1.05;

  drawAxes(obsAsCtx, w, h, padL, padR, padT, padB, xMin, xMax, yMin, yMax, 'Q_as · S_as · L_as/N');

  obsAsCtx.lineWidth = 1.8;
  drawSeries(obsAsCtx, state.history.L_as, t, 'rgba(124, 95, 184, 0.95)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);
  drawSeries(obsAsCtx, state.history.S_as, t, 'rgba(183, 121, 31, 0.95)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);

  obsAsCtx.lineWidth = 2.2;
  drawSeries(obsAsCtx, state.history.R_as, t, 'rgba(29, 131, 72, 1.0)', xMin, xMax, yMin, yMax, padL, padR, padT, padB, w, h);
  drawCrosshairLineForCanvas(obsAsCtx, w, h, t, xMin, xMax, padL, padR, padT, padB);
}

/* ============================================================
   ГРАФІК viii — Q vs ТЕМПЕРАТУРА (наповнюється в реальному часі).
   Точки беруться з одного прогону під час протоколу, тож це крива
   процесу, а не рівноважна залежність Q(T): при рампі порядок
   відстає від температури, і нагрівання з охолодженням дають різні
   криві. Для рівноважної Q(T) потрібні окремі прогони сталої T.
   ============================================================ */

function drawR2vsTGraph() {
  const { w, h } = setupCanvasHiDPI(r2vsTCanvas, r2vsTCtx);
  r2vsTCtx.clearRect(0, 0, w, h);

  const padL = 50, padR = 22, padT = 16, padB = 32;

  const Tarr = state.history.Tcur;
  const Rarr = state.history.R;
  const n = Math.min(Tarr.length, Rarr.length);

  // Поки замало даних — малюємо порожні осі-заготовку
  if (n < 2) {
    drawAxes(r2vsTCtx, w, h, padL, padR, padT, padB, 0, 1, 0, 1, 'Q', '');
    drawR2vsTXLabel(w, h, padL, padR, padB);
    return;
  }

  // Діапазон T: від 0 до трохи більше за максимум (мінімум 0.5 щоб не схлопувалось)
  let Tmax = 0;
  for (let i = 0; i < n; i++) if (Tarr[i] > Tmax) Tmax = Tarr[i];
  Tmax = Math.max(Tmax * 1.08, 0.5);
  const Tmin = 0;
  const yMin = 0, yMax = 1.05;

  drawAxes(r2vsTCtx, w, h, padL, padR, padT, padB, Tmin, Tmax, yMin, yMax, 'Q', '', 2);
  drawR2vsTXLabel(w, h, padL, padR, padB);

  const innerW = w - padL - padR;
  const innerH = h - padT - padB;
  const xPx = T => padL + ((T - Tmin) / (Tmax - Tmin)) * innerW;
  const yPx = R => padT + (1 - (R - yMin) / (yMax - yMin)) * innerH;

  // --- 1. Точки розсіювання (T, Q), новіші — яскравіші ---
  for (let i = 0; i < n; i++) {
    const T = Tarr[i];
    const R = Rarr[i];
    if (!Number.isFinite(T) || !Number.isFinite(R)) continue;
    // прозорість: давні точки бліді, свіжі насичені
    const age = i / n;                 // 0 (старе) → 1 (свіже)
    const alpha = 0.12 + 0.55 * age;
    r2vsTCtx.fillStyle = `rgba(29, 131, 72, ${alpha.toFixed(3)})`;
    r2vsTCtx.beginPath();
    r2vsTCtx.arc(xPx(T), yPx(R), 2.2, 0, Math.PI * 2);
    r2vsTCtx.fill();
  }

  // --- 2. Усереднений тренд: біни по T, середнє Q у кожному ---
  const NB = 24;
  const binSum = new Float64Array(NB);
  const binCnt = new Int32Array(NB);
  for (let i = 0; i < n; i++) {
    const T = Tarr[i], R = Rarr[i];
    if (!Number.isFinite(T) || !Number.isFinite(R)) continue;
    let b = Math.floor(((T - Tmin) / (Tmax - Tmin)) * NB);
    if (b < 0) b = 0; if (b >= NB) b = NB - 1;
    binSum[b] += R;
    binCnt[b] += 1;
  }

  r2vsTCtx.strokeStyle = 'rgba(196, 95, 61, 0.9)';
  r2vsTCtx.lineWidth = 2.2;
  r2vsTCtx.beginPath();
  let started = false;
  const trendPts = [];
  for (let b = 0; b < NB; b++) {
    if (binCnt[b] === 0) continue;
    const Tc = Tmin + (b + 0.5) / NB * (Tmax - Tmin);
    const Rm = binSum[b] / binCnt[b];
    const px = xPx(Tc), py = yPx(Rm);
    trendPts.push([px, py]);
    if (!started) { r2vsTCtx.moveTo(px, py); started = true; }
    else r2vsTCtx.lineTo(px, py);
  }
  r2vsTCtx.stroke();

  // вузли тренду
  r2vsTCtx.fillStyle = 'rgba(196, 95, 61, 1.0)';
  for (const [px, py] of trendPts) {
    r2vsTCtx.beginPath();
    r2vsTCtx.arc(px, py, 3, 0, Math.PI * 2);
    r2vsTCtx.fill();
  }
}

// Підпис осі X для графіка Q(T)
function drawR2vsTXLabel(w, h, padL, padR, padB) {
  r2vsTCtx.fillStyle = '#86868b';
  r2vsTCtx.font = "italic 11px 'Newsreader', Georgia, serif";
  r2vsTCtx.textAlign = 'center';
  r2vsTCtx.textBaseline = 'alphabetic';
  r2vsTCtx.fillText('T  (миттєва температура)', padL + (w - padL - padR) / 2, h - 8);
}

/* ============================================================
   ВИМІРЮВАННЯ
   ============================================================ */

function measure() {
  const N = state.N;
  const U = potentialEnergy(state.phi);
  const K = kineticEnergy(state.omega);
  const E = U + K;
  const Q = orderParameter(state.phi);
  const S = entropyFromDifferences(state.phi);
  const G = averageGrainSize(state.phi, state.GRAIN_EPS);
  const L = G.L;
  const B = countBoundaries(state.phi, state.GRAIN_EPS);

  state.history.t.push(state.sim_time);
  state.history.E.push(E / N);
  state.history.K.push(K / N);
  state.history.U.push(U / N);
  state.history.R.push(Q);
  state.history.S.push(S);
  state.history.L.push(L / N);  // одразу нормоване
  state.history.B.push(B);

  // Поточна температура — те саме означення, що й на панелі: T = 2K/N.
  state.history.Tcur.push(currentTemperature(state.omega));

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

const SNAPSHOT_BUDGET = 32 * 1024 * 1024;   // байтів на всі кадри історії

function quantizeSnapshot(phi) {
  const q = new Uint16Array(phi.length);
  for (let i = 0; i < phi.length; i++) q[i] = Math.round((((phi[i] % TWO_PI) + TWO_PI) % TWO_PI) * (65536 / TWO_PI)) & 65535;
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

/* ============================================================
   КРОК СИМУЛЯЦІЇ
   ============================================================ */

/* Яку температуру зараз задає протокол; null — термостат вимкнено.
   Після рампи: 'free' — вільна еволюція, 'const_E' — стала енергія. */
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
  wrapAngle2Pi(state.phi);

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

function updateStatus() {
  // Мемоізовано за (режим, чи почався прогін) — DOM чіпається лише
  // коли стан блокувань реально змінюється, а не щокадру.
  if (typeof refreshControlLocks === 'function') refreshControlLocks(false);
  document.getElementById('stat_t').textContent = state.sim_time.toFixed(2);
  document.getElementById('stat_step').textContent = state.step_counter;
  document.getElementById('stat_mode').textContent =
    MODE_LABELS[state.mode] +
    (RAMP_MODES.includes(state.mode) && state.after === 'const_E'
      ? ' → ' + AFTER_LABELS[state.after] : '');

  const T = state.omega ? currentTemperature(state.omega) : 0;
  document.getElementById('stat_T').textContent = T.toFixed(5);
  document.getElementById('stat_seed').textContent = state.seed;
  const warn = document.getElementById('stat_warn');
  if (warn) warn.hidden = !state.energyUnreachable;

  const h = state.history;
  if (h.t.length > 0) {
    const last = h.t.length - 1;
    document.getElementById('stat_E').textContent = fmt(h.E[last]);
    document.getElementById('stat_K').textContent = fmt(h.K[last]);
    document.getElementById('stat_U').textContent = fmt(h.U[last]);
    document.getElementById('stat_R').textContent = fmt(h.R[last]);
    document.getElementById('stat_S').textContent = fmt(h.S[last]);
    document.getElementById('stat_L').innerHTML = fmt(h.L[last], 4) + '<span class="small">/N</span>';
    document.getElementById('stat_B').textContent = h.B[last];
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

const INITIAL_STATE_OPTIONS = [
  {
    value: 'gas',
    label: 'Ізотропний стан',
    description: 'Кути ротаторів незалежні й рівномірні на [0, 2π). Орієнтаційного порядку немає зовсім. Початкову температуру швидкостей задає не цей вибір, а режим еволюції, тож для охолодження вони стартують гарячими, а для нагрівання — холодними. Звичайний старт, щоб побачити, як порядок виникає сам.'
  },
  {
    value: 'crystal',
    label: 'Упорядкований стан',
    description: 'Усі ротатори спрямовані однаково, з невеликим випадковим відхиленням. Повний орієнтаційний порядок. Звідси перевіряють, як тепловий рух руйнує порядок, або нагрівають систему й порівнюють з охолодженням.'
  },
  {
    value: 'polycrystal',
    label: 'Доменний стан',
    description: 'Ланцюжок поділено на шість однакових відрізків, кожен зі своєю випадковою орієнтацією та невеликим шумом. Готова доменна структура: зручно стежити за рухом меж між доменами та їх укрупненням. Це приготований стан, а не результат зародкоутворення.'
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

function holdEnergy() {
  if (state.E_target === null) {
    state.E_target = totalEnergy(state.phi, state.omega);
    state.energyUnreachable = false;
  } else {
    state.energyUnreachable = !rescaleToEnergy(state.phi, state.omega, state.E_target);
  }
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
    description: 'Швидке лінійне охолодження від T_high до T_low за quench_steps кроків. Дозволяє спостерігати утворення доменів або полікристалічної структури, коли система не встигає перейти в ідеально впорядкований стан і застрягає у дефектному.'
  },
  {
    value: 'slow',
    label: 'Повільне охолодження',
    description: 'Плавне лінійне зменшення температури від T_high до T_low за slow_cooling_steps кроків. Завдяки повільному відпалу ротатори поступово впорядковуються, і система може перейти до орієнтаційного кристала з малою густиною дефектів.'
  },
  {
    value: 'heat',
    label: 'Повільне нагрівання',
    description: 'Дзеркало повільного охолодження: плавна лінійна рампа від T_low до T_high за slow_cooling_steps кроків. Старт — холодний упорядкований стан, тож видно, як тепловий рух поступово руйнує орієнтаційний порядок. Справжнього фазового переходу в 1D немає: порядок спадає плавно.'
  },
  {
    value: 'heat_quench',
    label: 'Швидке нагрівання',
    description: 'Аналог загартовування навпаки: різке лінійне нагрівання від T_low до T_high за quench_steps кроків. Система не встигає рівномірно розупорядкуватися, тож порядок падає із запізненням щодо температури — зручно для порівняння з повільним нагріванням.'
  },
  {
    value: 'const_T',
    label: 'Стала температура',
    description: 'Термостат тримає задану температуру T_const протягом усього розрахунку. З ланжевенівським термостатом система вибирає канонічний ансамбль, тож саме цей режим дає рівноважні величини.'
  },
  {
    value: 'const_E',
    label: 'Стала енергія',
    description: 'Повна енергія E = K + U фіксується на старті й підтримується масштабуванням швидкостей, щоб прибрати дрейф інтегратора. Якщо цільова E стане нижчою за потенціальну U, масштабування неможливе — панель спостережень покаже попередження. Для справді ізольованої системи краще вільна еволюція.'
  }
];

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
       N: змінює число ступенів вільності, тобто розмір фазового
       простору. Продовжувати стару траєкторію після цього
       безглуздо.
       Початковий стан: має сенс лише при t = 0.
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
       ПОСТ-ОБРОБКИ для аналізу доменів, steps/frame — швидкість
       анімації. Рівняння руху їх не бачать.

   Критерій «прогін почався» — це step_counter > 0, а НЕ state.running.
   Пауза не робить зміну dt чи N коректною: після продовження вийшла б
   одна траєкторія, склеєна з двох різних систем. Розблоковує лише
   «Скинути».

   Вибір «Ланцюжок / Кільце» тут не блокується: це лише спосіб
   намалювати ту саму систему (періодичні межі діють завжди),
   а не зміна фізики.
   ============================================================ */

const LOCK_REASONS = {
  structural: 'Визначає систему та її траєкторію — змінюється лише до старту. Натисніть «Скинути».',
  schedule: 'Задає розклад охолодження — зміна на ходу розриває T(t). Натисніть «Скинути».'
};

const PARAM_CONTROLS = [
  { slider: 'N_slider',      lock: 'structural' },
  { slider: 'dt_slider',     lock: 'structural' },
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
  { input: 'seed_input',     lock: 'structural' },
  { input: 'seed_random',    lock: 'structural' },
  { slider: 'eps_slider',    lock: 'always' },
  { slider: 'speed_slider',  lock: 'always' }
];

let _lockSignature = null;

function refreshControlLocks(force) {
  const started = state.step_counter > 0;
  const sig = `${state.mode}|${state.thermostat}|${started ? 1 : 0}`;
  if (!force && sig === _lockSignature) return;
  _lockSignature = sig;

  const dropdownRefs = {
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
    title: 'E/N · повна енергія',
    description: 'Сума кінетичної та потенціальної енергії на один ротатор. У вільній еволюції зберігається з похибкою порядку Δt² і слугує тестом інтегратора; з термостатом змінюється, бо система обмінюється енергією з резервуаром.',
    formula: 'E = K + U',
    notes: [
      'Вільна еволюція: практично стала',
      'Охолодження: спадає разом із температурою'
    ]
  },
  'Tm': {
    title: 'T · кінетична температура',
    description: 'Миттєва температура, обчислена з кінетичної енергії за рівнорозподілом. Плоский ротатор має один обертальний ступінь вільності, тож T = 2K/N. Може відрізнятися від температури, яку задає протокол.',
    formula: 'T = 2K/N \\quad (I = k_B = 1)',
    notes: [
      'Безрозмірна, в одиницях енергії взаємодії',
      'Під час рампи відстає від заданої температури',
      'З ланжевенівським термостатом флуктуює навколо заданої'
    ]
  },
  'K': {
    title: 'K/N · кінетична енергія',
    description: 'Енергія обертального руху на один ротатор; момент інерції прийнято рівним 1. Пов’язана з температурою рівнорозподілом: K/N = T/2.',
    formula: 'K = \\frac{1}{2}\\sum_{i=1}^{N} \\omega_i^2',
    notes: [
      'Падає під час охолодження разом з T',
      'K/N → 0 при T → 0'
    ]
  },
  'U': {
    title: 'U/N · потенціальна енергія',
    description: 'Енергія взаємодії найближчих сусідів на один ротатор; кожен зв’язок враховано один раз. Мінімальна, коли осі сусідів паралельні.',
    formula: 'U = \\sum_{i=1}^{N} \\sin^2(\\varphi_{i+1} - \\varphi_i)',
    notes: [
      'U/N → 0 — повний орієнтаційний порядок',
      'При повному безладі ⟨U/N⟩ → 0.5'
    ]
  },
  'R': {
    title: 'Q · нематичний параметр порядку',
    description: 'Глобальна міра впорядкованості: модуль середнього від e^{2iφ}. Показує, наскільки всі ротатори мають спільну вісь. Множник 2 у показнику враховує нематичну симетрію потенціалу (φ і φ+π — той самий стан).',
    formula: 'Q = \\left|\\,\\frac{1}{N}\\sum_{i=1}^{N} e^{2i\\varphi_i}\\,\\right|',
    notes: [
      'Q ≈ 1 — ротатори майже паралельні',
      'Q ≈ 0 — глобально невпорядкований стан',
      'Навіть для повного безладу Q ~ 1/√N через скінченність ланцюжка'
    ]
  },
  'S': {
    title: 'S · гістограмна міра безладу',
    description: 'Ентропія Шеннона гістограми різниць кутів між сусідами Δφᵢ, нормована на ln b. Кількість інтервалів b ≈ √N (непарна, щонайменше 5) прив\'язана до кількості різниць, тож рівномірний безлад дає S, близьку до 1. Це конфігураційна міра безладу, а не термодинамічна ентропія.',
    formula: 'S = -\\frac{\\displaystyle\\sum_m p_m \\ln p_m}{\\ln b}, \\qquad b \\approx \\sqrt{N}',
    notes: [
      'S ≈ 1 — різниці кутів рівномірно розподілені',
      'S ≈ 0 — сусідні ротатори майже однаково орієнтовані',
      'Для скінченного N рівномірний безлад дає S трохи меншу за 1'
    ]
  },
  'L': {
    title: 'L/N · нормований розмір області',
    description: 'Середній розмір орієнтаційного домену. Сусіди вважаються розділеними межею зерна, якщо |Δφᵢ| перевищує налаштовуваний поріг ε. Розмір рахується через середню довжину домену, зважену за довжиною (area-weighted) — це надає більшу вагу великим доменам і робить криву стійкою до численних дрібних доменів.',
    formula: 'L = \\frac{\\sum_i \\ell_i^2}{\\sum_i \\ell_i}, \\qquad \\text{графік: } L/N',
    notes: [
      'L/N ≈ 1 — майже вся система є однією великою областю',
      'L/N ≪ 1 — багато малих зерен або доменів',
      'ℓᵢ — довжина i-го домену (кількість ротаторів)',
      'Зважування за довжиною надає більшу вагу великим областям',
      'Залежить від порогу ε — налаштовується повзунком'
    ]
  },
  'B': {
    title: 'n · кількість меж',
    description: 'Скільки зв\'язків між сусідами перевищують поріг ε, тобто скільки меж розрізають кільце. Разом із L показує, чи межі довгоживучі, чи це теплові флуктуації: якщо при зміні ε кількість меж різко змінюється, більшість із них — флуктуації.',
    formula: 'n = \\#\\{\\, i : |\\Delta\\varphi_i| > \\varepsilon \\,\\}',
    notes: [
      'n = 0 — увесь ланцюжок є одним доменом',
      'Залежить від ε, як і L'
    ]
  }
};

const AS_SUFFIX = 'Цей графік — поточна оцінка асимптотики: ковзне середнє по останніх 20% накопичених точок. Згладжує миттєві флуктуації і виявляє стійку тенденцію в межах одного запуску.';

const PARAMETER_INFO = {
  'N': {
    title: 'N · кількість ротаторів',
    description: 'Розмір ланцюжка — скільки ротаторів моделюється. Періодичні граничні умови з\'єднують останній з першим.',
    formula: 'N \\in [10,\\, 120]',
    notes: [
      'Більше N — плавніша статистика, але дорожчі обчислення',
      'Зміна N автоматично перезапускає симуляцію',
      'Для якісних явищ достатньо N ≈ 40-60'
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
      'Чим менше T_low, тим виразніше видно фінальний кристал'
    ]
  },
  'T_const': {
    title: 'T_const · стала температура',
    description: 'Температура, яка підтримується протягом усього розрахунку у режимі "Стала температура". Дозволяє дослідити рівноважну поведінку при заданій T.',
    formula: 'T_{\\text{const}} \\in [0.01,\\, 5.0]',
    notes: [
      'Висока T_const → орієнтаційний безлад',
      'Низька T_const → довгі впорядковані ділянки',
      'Справжнього фазового переходу в 1D немає: порядок наростає плавно',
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
      'Демонструє формування скла та полікристала',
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
  'seed': {
    title: 'seed · зерно випадкових чисел',
    description: 'Задає послідовність випадкових чисел для початкового стану й теплового шуму. Однакове зерно з тими самими параметрами дає той самий прогін — його можна повторити точно. Записується в CSV і JSON.',
    formula: '\\text{seed} \\in [0,\\, 2^{32}-1]',
    notes: [
      'Інше зерно — інша незалежна реалізація того самого досліду',
      'Кнопка ⟳ підставляє випадкове зерно'
    ]
  },
  'eps': {
    title: 'ε · поріг межі області',
    description: 'Сусідні ротатори належать одній орієнтаційній області, якщо кут між їхніми осями не перевищує ε; інакше між ними межа. Протилежні напрямки осі рівноцінні. Впливає лише на аналіз областей, а не на сили.',
    formula: '|\\Delta\\varphi_i| > \\varepsilon \\;\\Rightarrow\\; \\text{межа області}',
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
    '# 1D ансамбль ротаторів — експорт історії',
    `# exported_at = ${new Date().toISOString()}`,
    `# N = ${state.N}`,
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
    `# thermostat = ${state.thermostat}`,
    `# gamma = ${state.gamma}`,
    `# seed = ${state.seed}`,
    `# entropy_bins = ${entropyBins(state.N)}`,
    `# T_current = 2K/N (один обертальний ступінь вільності на ротатор)`,
    `# Q = |<exp(2i*phi)>| — нематичний параметр порядку (раніше R2)`,
    `# step = ${state.step_counter}`,
    `# sim_time = ${state.sim_time.toFixed(6)}`,
  ];

  const lines = [...meta, 't,T_current,E_per_N,K_per_N,U_per_N,Q,S,L_per_N,n_boundaries,E_as_per_N,K_as_per_N,U_as_per_N,Q_as,S_as,L_as_per_N'];

  for (let i = 0; i < h.t.length; i++) {
    lines.push([
      h.t[i].toFixed(6),
      (h.Tcur[i] !== undefined ? h.Tcur[i] : NaN).toFixed(8),
      h.E[i].toFixed(8),
      h.K[i].toFixed(8),
      h.U[i].toFixed(8),
      h.R[i].toFixed(8),
      h.S[i].toFixed(8),
      h.L[i].toFixed(8),
      (h.B[i] !== undefined ? h.B[i] : ''),
      h.E_as[i].toFixed(8),
      h.K_as[i].toFixed(8),
      h.U_as[i].toFixed(8),
      h.R_as[i].toFixed(8),
      h.S_as[i].toFixed(8),
      h.L_as[i].toFixed(8)
    ].join(','));
  }

  const blob = new Blob([lines.join('\n')], { type: 'text/csv;charset=utf-8;' });
  const filename = `rotators_${state.initial_state}_${state.mode}_N${state.N}_${timestampForFilename()}.csv`;
  triggerDownload(blob, filename);
  flashButton(document.getElementById('csvBtn'));
}

/* ----- JSON CONFIG ----- */

function exportConfig() {
  const config = {
    _meta: {
      exported_at: new Date().toISOString(),
      app: '1D-rotators-lab',
      version: '1.1'
    },
    N: state.N,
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
    thermostat: state.thermostat,
    gamma: state.gamma,
    seed: state.seed,
    showBoundaries: state.showBoundaries
  };

  const blob = new Blob([JSON.stringify(config, null, 2)], { type: 'application/json;charset=utf-8;' });
  const filename = `rotators_config_${state.initial_state}_${state.mode}_${timestampForFilename()}.json`;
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
  N: [10, 120, true], dt: [0.002, 0.05], T_high: [0.01, 5], T_low: [0.001, 1],
  T_const: [0.01, 5], T_init: [0.001, 5], quench_steps: [500, 30000, true],
  slow_cooling_steps: [5000, 200000, true], speedIdx: [0, 6, true],
  GRAIN_EPS: [0.05, 1.2], gamma: [0.01, 10], seed: [0, 4294967295, true]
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
  initialStateDropdown.setValue(state.initial_state);
  modeDropdown.setValue(state.mode);
  afterDropdown.setValue(state.after);
  thermostatDropdown.setValue(state.thermostat);
  seedInput.value = state.seed;
  if (typeof updateBoundaryToggleUI === 'function') updateBoundaryToggleUI();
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
  exportCanvasAsPNG(rotorsCanvas, `rotors_chain_N${state.N}`, drawRotators, { trim: true });
  flashButton(document.getElementById('pngRotors'));
});
document.getElementById('pngEnergy').addEventListener('click', () => {
  exportCanvasAsPNG(energyCanvas, `energy_${state.mode}_N${state.N}`, drawEnergyGraph);
  flashButton(document.getElementById('pngEnergy'));
});
document.getElementById('pngObs').addEventListener('click', () => {
  exportCanvasAsPNG(obsCanvas, `observables_${state.mode}_N${state.N}`, drawObservablesGraph);
  flashButton(document.getElementById('pngObs'));
});
document.getElementById('pngEnergyAs').addEventListener('click', () => {
  exportCanvasAsPNG(energyAsCanvas, `energy_asymptotic_${state.mode}_N${state.N}`, drawEnergyAsGraph);
  flashButton(document.getElementById('pngEnergyAs'));
});
document.getElementById('pngObsAs').addEventListener('click', () => {
  exportCanvasAsPNG(obsAsCanvas, `observables_asymptotic_${state.mode}_N${state.N}`, drawObservablesAsGraph);
  flashButton(document.getElementById('pngObsAs'));
});
document.getElementById('pngR2vsT').addEventListener('click', () => {
  exportCanvasAsPNG(r2vsTCanvas, `Q_vs_T_${state.mode}_N${state.N}`, drawR2vsTGraph);
  flashButton(document.getElementById('pngR2vsT'));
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
  drawR2vsTGraph();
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
  drawR2vsTGraph();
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
      baseName: `rotors_chain_history_N${state.N}${speedTag}`,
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
    ['E/N', h.E[idx], 'var(--c-E)'],
    ['K/N', h.K[idx], 'var(--c-K)'],
    ['U/N', h.U[idx], 'var(--c-U)'],
    ['T',   h.Tcur[idx], 'var(--c-T)'],
    ['Q',   h.R[idx], 'var(--c-R)'],
    ['S',   h.S[idx], 'var(--c-S)'],
    ['L/N', h.L[idx], 'var(--c-L)'],
    ['n',   h.B[idx], 'var(--text-mute)']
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
    v.textContent = Number.isFinite(val) ? (key === 'n' ? String(val) : val.toFixed(4)) : '—';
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
   ПЕРЕМИКАЧ ВИДУ: ЛАНЦЮЖОК ↔ КІЛЬЦЕ
   ============================================================ */

document.querySelectorAll('#viewToggle button').forEach(btn => {
  btn.addEventListener('click', () => {
    setViewMode(btn.dataset.view);
  });
});

function updateBoundaryToggleUI() {
  const btn = document.getElementById('toggleBoundariesBtn');
  const item = document.getElementById('boundaryLegendItem');
  if (!btn) return;

  btn.textContent = state.showBoundaries ? 'межі: on' : 'межі: off';
  btn.classList.toggle('active', state.showBoundaries);

  if (item) {
    item.style.opacity = state.showBoundaries ? '1' : '0.35';
  }
}

const toggleBoundariesBtn = document.getElementById('toggleBoundariesBtn');
if (toggleBoundariesBtn) {
  toggleBoundariesBtn.addEventListener('click', () => {
    state.showBoundaries = !state.showBoundaries;
    updateBoundaryToggleUI();
    drawRotators();
  });
}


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
  drawRotators();
  drawEnergyGraph();
  drawObservablesGraph();
  drawEnergyAsGraph();
  drawObservablesAsGraph();
  drawR2vsTGraph();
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
  state.history = {
    t: [], E: [], K: [], U: [], R: [], S: [], L: [], B: [],
    E_as: [], K_as: [], U_as: [], R_as: [], S_as: [], L_as: [],
    Tcur: []
  };
  resetSnapshots();
  state.scrub_index = null;
  state.hover_index = null;
  makeInitialState();
  measure(); // одразу записуємо нульову точку
  // Скидання повертає step_counter у 0 — саме воно розблоковує
  // структурні параметри. Примусово, бо сигнатура могла не змінитись.
  if (typeof refreshControlLocks === 'function') refreshControlLocks(true);
  updateStatus();
  if (typeof updateScrubberUI === 'function') updateScrubberUI();
  if (typeof updateBoundaryToggleUI === 'function') updateBoundaryToggleUI();
  if (typeof crosshairTooltip !== 'undefined') crosshairTooltip.classList.remove('visible');
  redrawAll();
}

/* ============================================================
   ГОЛОВНИЙ ЦИКЛ
   ============================================================ */

let lastFrameTime = 0;
function loop(t) {
  requestAnimationFrame(loop);

  // обмеження ~60 fps
  if (t - lastFrameTime < 16) return;
  lastFrameTime = t;

  if (state.running) {
    const nSteps = speedSteps();
    for (let i = 0; i < nSteps; i++) {
      simulationStep();
    }
  }

  drawRotators();
  // Графіки оновлюємо не щокадру — досить рідше, щоб не вантажити
  if (!loop._frameSkip) loop._frameSkip = 0;
  loop._frameSkip++;
  if (loop._frameSkip >= 3 || !state.running) {
    drawEnergyGraph();
    drawObservablesGraph();
    drawEnergyAsGraph();
    drawObservablesAsGraph();
    drawR2vsTGraph();
    loop._frameSkip = 0;
  }

  updateStatus();
  updateScrubberUI();
}

// СТАРТ
resetSim();
requestAnimationFrame(loop);
