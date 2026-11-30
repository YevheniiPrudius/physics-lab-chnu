'use strict';
/* =====================================================================
   Модель 10.1 — пори в кристалі, пересиченому вакансіями.
   Двовимірна трикутна ґратка (z = 6), вузол — атом (1) або вакансія (0).
   Енергія — сума по парах сусідніх атомів: E = −ε·N_зв'язків.
   Стрибок атома i у сусідню вакансію j (схема Gusak, Zaporozhets, Tu, Gösele,
   Phil. Mag. 85, 4445 (2005), ф. 65–66):
       p(j) = exp(−ΔE_j/kT) / (Σ_k exp(−ΔE_k/kT) + 1),  p(лишитися) = 1/(Σ + 1),
       ΔE_j = ε·(n_i − n_j + 1),
   n_i — кількість сусідів-атомів у вузлі i, n_j — у вузлі j (включно з самим i).
   Стрибок у вузол, де в атома не лишиться жодного сусіда (n_j − 1 = 0), заборонено:
   атоми не відриваються в «пару» всередині пор чи у вакуумі.
   Час: у статті кандидат вибирається з усіх атомів, 1 МКК = N_атомів спроб. Спроби на атомах
   без сусідніх вакансій нічого не змінюють, тож вибираємо лише з «рухливих» атомів (є сусідня вакансія),
   а кожна спроба додає до часу 1/N_атомів МКК — розподіл подій і масштаб часу ті самі.
   Ґратка: L стовпців × H рядків (H парне), непарні рядки зсунуті на півкроку («odd-r»),
   періодичні межі в обох напрямках.
   ===================================================================== */

let _rs = 1;
function pSeed(s) { _rs = (s >>> 0) || 1; }
function pRnd() {           // xorshift32
  _rs ^= _rs << 13; _rs >>>= 0; _rs ^= _rs >>> 17; _rs ^= _rs << 5; _rs >>>= 0;
  return _rs / 4294967296;
}

/* точна рівноважна концентрація вакансій (розчинність) для трикутного ґраткового газу:
   ґратковий газ ↔ модель Ізінга з J = ε/4, c_V = (1 − m)/2,
   m = [1 − 16u³/((1 + 3u)(1 − u)³)]^(1/8), u = exp(−4J/kT) = exp(−ε/kT) (Potts 1952),
   T_c: u = 1/3 → kT_c = ε/ln 3 ≈ 0.910ε */
function cEqExact(T) {
  const u = Math.exp(-1 / T);
  if (u >= 1 / 3) return 0.5;
  const x = 1 - 16 * u * u * u / ((1 + 3 * u) * Math.pow(1 - u, 3));
  return (1 - Math.pow(Math.max(0, x), 1 / 8)) / 2;
}
const KT_C = 1 / Math.log(3);

class Pores {
  /* opts: L, H, T (kT/ε), cv (частка вакансій у кристалі), geom: 'periodic' | 'slab',
     vac (товщина шару вакууму для slab, рядків), init: 'random' | 'pore' (одна кругла пора з nPore вакансій) */
  constructor(o) {
    this.L = o.L; this.H = o.H; this.N = o.L * o.H; this.T = o.T; this.geom = o.geom || 'periodic';
    const N = this.N, L = this.L, H = this.H;
    this.occ = new Uint8Array(N);
    this.nAt = new Uint8Array(N);
    this.nb = new Int32Array(6 * N);
    for (let y = 0; y < H; y++) for (let x = 0; x < L; x++) {
      const i = y * L + x, odd = y & 1, yu = (y - 1 + H) % H, yd = (y + 1) % H;
      const xl = (x - 1 + L) % L, xr = (x + 1) % L;
      const k = 6 * i;
      this.nb[k] = y * L + xr; this.nb[k + 1] = y * L + xl;
      if (odd) { this.nb[k + 2] = yu * L + x; this.nb[k + 3] = yu * L + xr; this.nb[k + 4] = yd * L + x; this.nb[k + 5] = yd * L + xr; }
      else { this.nb[k + 2] = yu * L + xl; this.nb[k + 3] = yu * L + x; this.nb[k + 4] = yd * L + xl; this.nb[k + 5] = yd * L + x; }
    }
    // заповнення
    this.occ.fill(1);
    this.vacRows = 0;
    if (this.geom === 'slab') {
      this.vacRows = o.vac || Math.round(H * 0.1);
      for (let y = 0; y < H; y++) if (this.isVacuumRow(y)) for (let x = 0; x < L; x++) this.occ[y * L + x] = 0;
    }
    if (o.init === 'pore' || o.init === 'grid') {
      // круглі пори з ≈ nPore вакансій: одна в центрі або k×k на рівних відстанях
      const k = o.init === 'grid' ? o.k : 1, s3 = Math.sqrt(3) / 2, W = L, Hh = H * s3;
      this.centres = [];
      for (let a = 0; a < k; a++) for (let b = 0; b < k; b++) {
        const cx = (a + 0.5) * W / k, cy = (b + 0.5) * Hh / k, list = [];
        const r0 = Math.sqrt(o.nPore / s3 / Math.PI) * 1.6 + 3;
        for (let y = Math.floor((cy - r0) / s3); y <= Math.ceil((cy + r0) / s3); y++) for (let x = Math.floor(cx - r0); x <= Math.ceil(cx + r0); x++) {
          const yy = ((y % H) + H) % H, xx = ((x % L) + L) % L, X = x + ((yy & 1) ? 0.5 : 0), Y = y * s3;
          list.push([(X - cx) ** 2 + (Y - cy) ** 2, yy * L + xx]);
        }
        list.sort((p, q) => p[0] - q[0]);
        for (let m = 0; m < o.nPore; m++) this.occ[list[m][1]] = 0;
        this.centres.push(list[0][1]);
      }
    }
    if (o.cv > 0) {
      // випадкові вакансії лише в кристалі (не у вакуумі)
      const bulk = []; for (let i = 0; i < N; i++) if (this.occ[i] && !this.isVacuumRow((i / L) | 0)) bulk.push(i);
      const nv = Math.round(o.cv * bulk.length);
      for (let k = 0; k < nv; k++) { const r = k + Math.floor(pRnd() * (bulk.length - k)); const t = bulk[r]; bulk[r] = bulk[k]; bulk[k] = t; this.occ[t] = 0; }
    }
    this.nAtoms = 0; for (let i = 0; i < N; i++) this.nAtoms += this.occ[i];
    for (let i = 0; i < N; i++) { let c = 0; for (let k = 0; k < 6; k++) c += this.occ[this.nb[6 * i + k]]; this.nAt[i] = c; }
    // список рухливих атомів
    this.mob = new Int32Array(N); this.pos = new Int32Array(N).fill(-1); this.M = 0;
    for (let i = 0; i < N; i++) this.updMob(i);
    // список вакансій (для швидкого пошуку кластерів)
    this.vac = new Int32Array(N); this.vpos = new Int32Array(N).fill(-1); this.NV = 0;
    for (let i = 0; i < N; i++) if (!this.occ[i]) { this.vpos[i] = this.NV; this.vac[this.NV++] = i; }
    this._lab = new Int32Array(N).fill(-1); this._labbed = new Int32Array(N); this._nLab = 0; this._st = new Int32Array(N);
    this.setT(o.T);
    this.t = 0; this.attempts = 0; this.jumps = 0;
    this.dyn = o.dyn || 'metro'; this.noIso = o.noIso !== false;
  }
  isVacuumRow(y) { return this.geom === 'slab' && (y < this.vacRows / 2 || y >= this.H - this.vacRows / 2); }
  setT(T) {
    this.T = T;
    this.w = new Float64Array(16);                     // exp(−ΔE/kT), ΔE = ε·(d), d = n_i − n_j + 1 ∈ [−5, 7] → індекс d + 6
    for (let d = -6; d <= 9; d++) this.w[d + 6] = Math.exp(-d / T);
  }
  /* атом перейшов з i у j: вакансія переїхала з j у i */
  moveVac(i, j) { const p = this.vpos[j]; this.vac[p] = i; this.vpos[i] = p; this.vpos[j] = -1; }
  updMob(i) {
    const m = this.occ[i] === 1 && this.nAt[i] < 6;
    const p = this.pos[i];
    if (m && p < 0) { this.pos[i] = this.M; this.mob[this.M++] = i; }
    else if (!m && p >= 0) { const last = this.mob[--this.M]; this.mob[p] = last; this.pos[last] = p; this.pos[i] = -1; }
  }
  /* nSteps спроб; повертає кількість виконаних стрибків */
  run(nAttempts, tStop = Infinity) {
    if (this.dyn === 'metro') return this.runMetro(nAttempts, tStop);
    const occ = this.occ, nAt = this.nAt, nb = this.nb, w = this.w;
    const tj = new Int32Array(6), tw = new Float64Array(6);
    let jumps = 0;
    for (let a = 0; a < nAttempts && this.M > 0; a++) {
      const dt = this.dtStep();
      if (this.t + dt > tStop) { this.t = tStop; break; }   // спостереження точно в момент tStop (геометричний розподіл без пам'яті)
      this.t += dt;
      const i = this.mob[Math.floor(pRnd() * this.M)];
      const ni = nAt[i]; let m = 0, s = 1;
      for (let k = 0; k < 6; k++) {
        const j = nb[6 * i + k];
        if (occ[j]) continue;
        const nj = nAt[j];                       // включно з атомом i
        if (this.noIso && nj <= 1) continue;     // атом лишився б без сусідів (опція)
        const ww = w[ni - nj + 1 + 6];
        tj[m] = j; tw[m] = ww; s += ww; m++;
      }
      if (m === 0) continue;
      let r = pRnd() * s, sel = -1;
      for (let q = 0; q < m; q++) { r -= tw[q]; if (r < 0) { sel = q; break; } }
      if (sel < 0) continue;                     // лишився на місці
      const j = tj[sel];
      occ[i] = 0; occ[j] = 1; this.moveVac(i, j);
      for (let k = 0; k < 6; k++) { nAt[nb[6 * i + k]]--; nAt[nb[6 * j + k]]++; }
      // оновити рухливість i, j і їхніх сусідів
      this.updMob(i); this.updMob(j);
      for (let k = 0; k < 6; k++) { this.updMob(nb[6 * i + k]); this.updMob(nb[6 * j + k]); }
      jumps++;
    }
    this.attempts += nAttempts; this.jumps += jumps;
    return jumps;
  }
  /* Час до наступної спроби на рухливому атомі.
     Вихідний процес: спроби йдуть одна за одною, кожна — випадковий атом з усіх N_ат (1 МКК = N_ат спроб);
     спроба на атомі без сусідніх вакансій нічого не змінює. Пропускаємо такі спроби точно:
     кількість спроб до першого влучання в рухливий атом — геометрична з p = M/N_ат,
     тож Δt = k/N_ат, k ≥ 1, ⟨Δt⟩ = 1/M. Сам рухливий атом після цього — рівноймовірний з M.
     Так відтворюється саме вихідний процес (з його детальною рівновагою), лише без порожніх спроб. */
  dtStep() {
    const p = this.M / this.nAtoms;
    if (p >= 1) return 1 / this.nAtoms;
    const k = 1 + Math.floor(Math.log(1 - pRnd()) / Math.log(1 - p));
    return k / this.nAtoms;
  }
  /* Метрополіс: випадковий атом (з усіх), випадковий із 6 напрямків; якщо там вакансія —
     стрибок з імовірністю min(1, exp(−ΔE/kT)). Імовірність пропозиції 1/(6N_ат) однакова для прямого
     і зворотного стрибка → детальна рівновага. Порожні спроби пропускаються через dtStep(). */
  runMetro(nAttempts, tStop = Infinity) {
    const occ = this.occ, nAt = this.nAt, nb = this.nb, w = this.w, noIso = this.noIso;
    let jumps = 0;
    for (let a = 0; a < nAttempts && this.M > 0; a++) {
      const dt = this.dtStep();
      if (this.t + dt > tStop) { this.t = tStop; break; }
      this.t += dt;
      const i = this.mob[Math.floor(pRnd() * this.M)];
      const j = nb[6 * i + Math.floor(pRnd() * 6)];
      if (occ[j]) continue;
      const nj = nAt[j];
      if (noIso && nj <= 1) continue;
      const d = nAt[i] - nj + 1;
      if (d > 0 && pRnd() >= w[d + 6]) continue;
      occ[i] = 0; occ[j] = 1; this.moveVac(i, j);
      for (let k = 0; k < 6; k++) { nAt[nb[6 * i + k]]--; nAt[nb[6 * j + k]]++; }
      this.updMob(i); this.updMob(j);
      for (let k = 0; k < 6; k++) { this.updMob(nb[6 * i + k]); this.updMob(nb[6 * j + k]); }
      jumps++;
    }
    this.attempts += nAttempts; this.jumps += jumps;
    return jumps;
  }
  /* прогін на dt МКК */
  runMCS(dt) {
    const t1 = this.t + dt;
    while (this.t < t1 && this.M > 0) this.run(Math.max(1, Math.min(20000, Math.ceil((t1 - this.t) * this.M) + 10)), t1);
  }
  /* прогін не довше ніж ms мілісекунд або до часу tStop */
  runBudget(ms, tStop) {
    const t0 = (typeof performance !== 'undefined' ? performance : Date).now();
    while (this.M > 0 && this.t < tStop) {
      this.run(Math.max(1, Math.min(20000, Math.ceil((tStop - this.t) * this.M) + 10)), tStop);
      if ((typeof performance !== 'undefined' ? performance : Date).now() - t0 > ms) break;
    }
  }
  /* кластери вакансій (зв'язність по 6 сусідах) — обхід лише вакантних вузлів.
     Повертає {lab (−1 для атомів; масив перевикористовується між викликами), size[], start[]/sites (вузли кластера k —
     sites[start[k] … start[k+1]−1]), n, vacuum (мітка зовнішнього вакууму або −1)}.
     Центри мас (кругові середні для періодичних меж) — лише для кластерів з size ≥ centresMin. */
  clusters(centresMin = Infinity) {
    const L = this.L, H = this.H, occ = this.occ, nb = this.nb, lab = this._lab, st = this._st;
    for (let k = 0; k < this._nLab; k++) lab[this._labbed[k]] = -1;
    const sites = this._labbed; let ns = 0;
    const size = [], start = []; let nl = 0;
    for (let q = 0; q < this.NV; q++) {
      const s0 = this.vac[q]; if (lab[s0] >= 0) continue;
      start.push(ns); let top = 0; st[top++] = s0; lab[s0] = nl; let n = 0;
      while (top) {
        const i = st[--top]; sites[ns++] = i; n++;
        for (let k = 0; k < 6; k++) { const j = nb[6 * i + k]; if (!occ[j] && lab[j] < 0) { lab[j] = nl; st[top++] = j; } }
      }
      size.push(n); nl++;
    }
    start.push(ns); this._nLab = ns;
    const cx = new Float64Array(nl).fill(NaN), cy = new Float64Array(nl).fill(NaN), s3 = Math.sqrt(3) / 2;
    for (let k = 0; k < nl; k++) {
      if (size[k] < centresMin) continue;
      let ax = 0, bx = 0, ay = 0, by = 0;
      for (let m = start[k]; m < start[k + 1]; m++) {
        const i = sites[m], y = (i / L) | 0, x = i - y * L, X = x + ((y & 1) ? 0.5 : 0);
        const tx = 2 * Math.PI * X / L, ty = 2 * Math.PI * y / H;
        ax += Math.cos(tx); bx += Math.sin(tx); ay += Math.cos(ty); by += Math.sin(ty);
      }
      let mx = Math.atan2(bx, ax) / (2 * Math.PI) * L; if (mx < 0) mx += L;
      let my = Math.atan2(by, ay) / (2 * Math.PI) * H; if (my < 0) my += H;
      cx[k] = mx; cy[k] = my * s3;
    }
    let vacuum = -1;
    if (this.geom === 'slab') {
      // вакуум — найбільше скупчення серед вакантних вузлів рядка 0 (середина вакуумної смуги)
      for (let x = 0; x < L; x++) { const l = lab[x]; if (l >= 0 && (vacuum < 0 || size[l] > size[vacuum])) vacuum = l; }
    }
    return { lab, size, start, sites, cx, cy, n: nl, vacuum };
  }
  nVac() { return this.N - this.nAtoms; }
}

if (typeof module !== 'undefined') module.exports = { Pores, pSeed, pRnd, cEqExact, KT_C };

'use strict';
/* =====================================================================
   Модель 10.2 — порожниста наночастинка: утворення пори (ефект Френкеля/Кіркендала)
   і її схлопування (Гіббс–Томсон, обернений ефект Кіркендала).
   Двовимірна трикутна ґратка (z = 6); вузол: 0 — вакансія/вакуум, 1 — атом A, 2 — атом B.
   Енергія — сума по парах сусідніх атомів: E = Σ e(s_i, s_j), e(A,A) = −ε_AA, e(B,B) = −ε_BB, e(A,B) = −ε_AB.
   Динаміка (як у Gusak, Zaporozhets 2009: різна рухливість компонентів задається частотами ν_A, ν_B):
   випадковий атом з усіх, випадковий з 6 напрямків; якщо там вакансія — стрибок з імовірністю
       (ν_X/ν_max)·min(1, exp(−ΔE/kT)).
   Пропозиція симетрична, множник ν_X однаковий для прямого і зворотного стрибка того самого атома →
   детальна рівновага. 1 МКК = N_ат спроб, тобто одиниця часу — 1/ν_max.
   Порожні спроби (атом без сусідніх вакансій) пропускаються точно: кількість спроб до влучання в рухливий
   атом — геометрична з p = M/N_ат.
   ===================================================================== */
let _ns = 1;
function nSeed(s) { _ns = (s >>> 0) || 1; }
function nRnd() { _ns ^= _ns << 13; _ns >>>= 0; _ns ^= _ns >>> 17; _ns ^= _ns << 5; _ns >>>= 0; return _ns / 4294967296; }

class Particle {
  /* o: L (стовпців), H (рядків, парне), T (kT/ε_AA), eps: {AA, BB, AB} (у одиницях ε_AA), K = ν_B/ν_A,
        init: 'coreshell' (ядро B радіуса Rc, оболонка A до Re, центральна пора Ri0) |
              'hollow' (кільце Ri0…Re; склад cB — випадковий сплав; cB = 1 — чистий B) */
  constructor(o) {
    // власний генератор випадкових чисел: кожна симуляція відтворювана за своїм seed і не впливає на інші
    this.rs = ((o.seed !== undefined ? o.seed : _ns) >>> 0) || 1;
    this.L = o.L; this.H = o.H; this.N = o.L * o.H;
    const L = this.L, H = this.H, N = this.N, s3 = Math.sqrt(3) / 2;
    this.occ = new Uint8Array(N); this.nb = new Int32Array(6 * N);
    for (let y = 0; y < H; y++) for (let x = 0; x < L; x++) {
      const i = y * L + x, odd = y & 1, yu = (y - 1 + H) % H, yd = (y + 1) % H, xl = (x - 1 + L) % L, xr = (x + 1) % L, k = 6 * i;
      this.nb[k] = y * L + xr; this.nb[k + 1] = y * L + xl;
      if (odd) { this.nb[k + 2] = yu * L + x; this.nb[k + 3] = yu * L + xr; this.nb[k + 4] = yd * L + x; this.nb[k + 5] = yd * L + xr; }
      else { this.nb[k + 2] = yu * L + xl; this.nb[k + 3] = yu * L + x; this.nb[k + 4] = yd * L + xl; this.nb[k + 5] = yd * L + x; }
    }
    this.cx = L / 2; this.cy = H * s3 / 2;
    this.xy = (i) => { const y = (i / L) | 0, x = i - y * L; return [x + ((y & 1) ? 0.5 : 0), y * s3]; };
    for (let i = 0; i < N; i++) {
      const [X, Y] = this.xy(i), r = Math.hypot(X - this.cx, Y - this.cy);
      if (r > o.Re || r < (o.Ri0 || 0)) continue;
      if (o.init === 'coreshell') this.occ[i] = r < o.Rc ? 2 : 1;
      else this.occ[i] = this.rnd() < o.cB ? 2 : 1;
    }
    this.nVac = new Uint8Array(N);
    for (let i = 0; i < N; i++) { let c = 0; for (let k = 0; k < 6; k++) if (!this.occ[this.nb[6 * i + k]]) c++; this.nVac[i] = c; }
    this.nAtoms = 0; for (let i = 0; i < N; i++) if (this.occ[i]) this.nAtoms++;
    this.mob = new Int32Array(N); this.pos = new Int32Array(N).fill(-1); this.M = 0;
    for (let i = 0; i < N; i++) this.updMob(i);
    this.K = o.K || 1; this.eps = o.eps || { AA: 1, BB: 1, AB: 1 };
    this.setT(o.T);
    this.t = 0; this.jumps = 0; this.jA = 0; this.jB = 0;
    this._lab = new Int32Array(N).fill(-1); this._st = new Int32Array(N);
  }
  rnd() { let x = this.rs; x ^= x << 13; x >>>= 0; x ^= x >>> 17; x ^= x << 5; x >>>= 0; this.rs = x; return x / 4294967296; }
  setT(T) {
    this.T = T;
    const e = this.eps; this.e = [[0, 0, 0], [0, -e.AA, -e.AB], [0, -e.AB, -e.BB]];
    // множники частот: ν_A = 1/K·ν_B при K ≥ 1 (B швидший), ν_max = max(ν_A, ν_B)
    const nA = 1, nB = this.K, m = Math.max(nA, nB); this.pf = [0, nA / m, nB / m];
  }
  updMob(i) {
    const m = this.occ[i] !== 0 && this.nVac[i] > 0, p = this.pos[i];
    if (m && p < 0) { this.pos[i] = this.M; this.mob[this.M++] = i; }
    else if (!m && p >= 0) { const last = this.mob[--this.M]; this.mob[p] = last; this.pos[last] = p; this.pos[i] = -1; }
  }
  dtStep() {
    const p = this.M / this.nAtoms;
    if (p >= 1) return 1 / this.nAtoms;
    return (1 + Math.floor(Math.log(1 - this.rnd()) / Math.log(1 - p))) / this.nAtoms;
  }
  run(nAttempts, tStop = Infinity) {
    const occ = this.occ, nb = this.nb, nVac = this.nVac, e = this.e, pf = this.pf, T = this.T;
    for (let a = 0; a < nAttempts && this.M > 0; a++) {
      const dt = this.dtStep();
      if (this.t + dt > tStop) { this.t = tStop; break; }
      this.t += dt;
      const i = this.mob[Math.floor(this.rnd() * this.M)], X = occ[i];
      const j = nb[6 * i + Math.floor(this.rnd() * 6)];
      if (occ[j]) continue;
      if (pf[X] < 1 && this.rnd() >= pf[X]) continue;
      let Eb = 0, Ea = 0; const ex = e[X];
      for (let k = 0; k < 6; k++) { Eb += ex[occ[nb[6 * i + k]]]; const q = nb[6 * j + k]; if (q !== i) Ea += ex[occ[q]]; }
      const dE = Ea - Eb;
      if (dE > 0 && this.rnd() >= Math.exp(-dE / T)) continue;
      occ[j] = X; occ[i] = 0;
      for (let k = 0; k < 6; k++) { nVac[nb[6 * i + k]]++; nVac[nb[6 * j + k]]--; }
      this.updMob(i); this.updMob(j);
      for (let k = 0; k < 6; k++) { this.updMob(nb[6 * i + k]); this.updMob(nb[6 * j + k]); }
      this.jumps++; if (X === 1) this.jA++; else this.jB++;
    }
  }
  runMCS(dt) { const t1 = this.t + dt; while (this.t < t1 && this.M > 0) this.run(Math.max(1, Math.min(20000, Math.ceil((t1 - this.t) * this.M) + 10)), t1); }
  runBudget(ms, tStop) {
    const t0 = (typeof performance !== 'undefined' ? performance : Date).now();
    while (this.M > 0 && this.t < tStop) {
      this.run(Math.max(1, Math.min(20000, Math.ceil((tStop - this.t) * this.M) + 10)), tStop);
      if ((typeof performance !== 'undefined' ? performance : Date).now() - t0 > ms) break;
    }
  }
  /* кластери вакансій; зовнішній вакуум — найбільший кластер, що торкається першого рядка */
  analyze(nMin) {
    const N = this.N, occ = this.occ, nb = this.nb, lab = this._lab, st = this._st;
    lab.fill(-1);
    const size = []; let nl = 0;
    for (let s = 0; s < N; s++) {
      if (occ[s] || lab[s] >= 0) continue;
      let top = 0; st[top++] = s; lab[s] = nl; let n = 0;
      while (top) { const i = st[--top]; n++; for (let k = 0; k < 6; k++) { const j = nb[6 * i + k]; if (!occ[j] && lab[j] < 0) { lab[j] = nl; st[top++] = j; } } }
      size.push(n); nl++;
    }
    // зовнішній вакуум — найбільший кластер серед вакантних вузлів першого рядка (окремий атом «пари» в куті не заважає)
    let vac = -1; for (let x = 0; x < this.L; x++) { const l = lab[x]; if (l >= 0 && (vac < 0 || size[l] > size[vac])) vac = l; }
    let voidA = 0, nVoids = 0, free = 0, big = 0;
    for (let k = 0; k < nl; k++) { if (k === vac) continue; if (size[k] >= nMin) { voidA += size[k]; nVoids++; big = Math.max(big, size[k]); } else free += size[k]; }
    // центр частинки — центр мас атомів
    let sx = 0, sy = 0, nA = 0, nB = 0;
    for (let i = 0; i < N; i++) if (occ[i]) { const [X, Y] = this.xy(i); sx += X; sy += Y; if (occ[i] === 1) nA++; else nB++; }
    const n = nA + nB, s3 = Math.sqrt(3) / 2;
    return { lab, size, vac, voidA, nVoids, bigVoid: big, free, nA, nB, cx: sx / n, cy: sy / n,
      Ri: Math.sqrt(voidA * s3 / Math.PI), RiBig: Math.sqrt(big * s3 / Math.PI), Re: Math.sqrt((n + voidA + free) * s3 / Math.PI) };
  }
  /* склад біля фактичних поверхонь: атоми кристала на відстані 1–2 стрибки від вузлів пор (внутрішні кластери ≥ nMin)
     і від зовнішнього вакууму (багатоджерельний пошук у ширину по ґратці). Атоми «пари» не враховуються. */
  shells(an, nMin, depth = 2) {
    const N = this.N, occ = this.occ, nb = this.nb, lab = an.lab;
    const res = {};
    for (const which of ['pore', 'outer']) {
      const dist = new Int8Array(N).fill(-1); let q = [];
      for (let i = 0; i < N; i++) if (!occ[i] && lab[i] >= 0 && (which === 'outer' ? lab[i] === an.vac : (lab[i] !== an.vac && an.size[lab[i]] >= nMin))) { dist[i] = 0; q.push(i); }
      let nA = 0, nB = 0;
      for (let d = 1; d <= depth && q.length; d++) {
        const nq = [];
        for (const i of q) for (let k = 0; k < 6; k++) { const j = nb[6 * i + k]; if (dist[j] >= 0 || !occ[j] || this.nVac[j] === 6) continue; dist[j] = d; nq.push(j); if (occ[j] === 1) nA++; else nB++; }
        q = nq;
      }
      res[which] = { nA, nB, cB: nA + nB ? nB / (nA + nB) : NaN };
    }
    return res;
  }
  /* радіальні профілі навколо центру cx, cy: частка B серед атомів і частка вільних вакансій серед вузлів кристала */
  profiles(an, nMin, dr, nb) {
    const cB = new Float64Array(nb), at = new Float64Array(nb), fv = new Float64Array(nb), cr = new Float64Array(nb);
    for (let i = 0; i < this.N; i++) {
      const s = this.occ[i], l = an.lab[i];
      if (!s && (l === an.vac || an.size[l] >= nMin)) continue;     // вакуум і пори
      if (s && this.nVac[i] === 6) continue;                          // атоми «пари» (без сусідів-атомів) — не частина кристала
      const [X, Y] = this.xy(i), b = Math.floor(Math.hypot(X - an.cx, Y - an.cy) / dr); if (b >= nb) continue;
      cr[b]++; if (s) { at[b]++; if (s === 2) cB[b]++; } else fv[b]++;
    }
    return { cB: Array.from(cB, (v, k) => at[k] ? v / at[k] : NaN), cV: Array.from(fv, (v, k) => cr[k] ? v / cr[k] : NaN), cnt: Array.from(cr) };
  }
}
if (typeof module !== 'undefined') module.exports = { Particle, nSeed, nRnd };

'use strict';
/* Феноменологія схлопування порожнистого диска (циліндра) — двовимірний аналог моделі 1 з Gusak, Zaporozhets, Tu, Gösele (2005):
   квазістаціонарний потік вакансій від внутрішньої межі (радіус r_i) до зовнішньої (r_e), r·j = const,
   c(r) = c_i + (c_e − c_i)·ln(r/r_i)/ln(r_e/r_i); межі рухаються за потоком:
     dr_i/dt = D·(c_e − c_i)/(r_i·ln(r_e/r_i)),  dr_e/dt = D·(c_e − c_i)/(r_e·ln(r_e/r_i)),
   Гіббс–Томсон у 2D: c_i = c_eq·exp(λ/r_i), c_e = c_eq·exp(−λ/r_e), λ = γΩ/kT.
   Для чистого елемента D·c_eq = D_v·c_eq (D_v = a²/4 за МКК у моделі); для сплаву в наближенні Гусака та ін.
   (стаціонарність і для атомів) D·c_eq → D*_A·D*_B/(c_A·D*_B + c_B·D*_A). */
function collapseODE(ri0, re0, Dceq, lam, tmax) {
  const t = [0], ri = [ri0], re = [re0];
  let r = ri0, R = re0, time = 0;
  const f = (r, R) => { const g = Dceq * (Math.exp(-lam / R) - Math.exp(lam / r)) / Math.log(R / r); return [g / r, g / R]; };
  while (r > 0.3 && time < tmax) {
    const [a1, b1] = f(r, R); const h = Math.min(0.002 * r / Math.abs(a1), tmax / 2000);
    const [a2, b2] = f(r + h / 2 * a1, R + h / 2 * b1), [a3, b3] = f(r + h / 2 * a2, R + h / 2 * b2), [a4, b4] = f(r + h * a3, R + h * b3);
    r += h / 6 * (a1 + 2 * a2 + 2 * a3 + a4); R += h / 6 * (b1 + 2 * b2 + 2 * b3 + b4); time += h;
    t.push(time); ri.push(Math.max(0, r)); re.push(R);
  }
  return { t, ri, re, tc: time };
}
if (typeof module !== 'undefined') module.exports = { collapseODE };

/* ============================================================
   Модель 10.2 · Порожниста наночастинка: утворення пори і схлопування
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = { p: '#7c5fb8', th: '#1d8348', red: '#d9534f', b: '#c2410c', a: '#0066cc', dim: '#86868b' };
const TS = [0.40, 0.45, 0.50, 0.55, 0.60];
/* λ = γΩ/kT (ефект Гіббса–Томсона в 2D) — виміряно окремими прогонами моделі 10.1 (та сама ґратка й енергія):
   рівноважна концентрація вакансій навколо пори з ≈ 150 вакансій (R ≈ 5–6a), c(R) = c_eq·exp(λ/R).
   Виміряно 1.76 / 1.80 / 1.50 / 1.10 / 1.30 при kT/ε = 0.40 / 0.45 / 0.50 / 0.55 / 0.60 (розкид ±0.2);
   нижче — значення прямої МНК λ = 1.49 − 3.24·(kT/ε − 0.5). */
const LAM = { 0.40: 1.81, 0.45: 1.65, 0.50: 1.49, 0.55: 1.33, 0.60: 1.17 };
const KS = [1, 2, 4, 8, 16, 32, 64];
const ABS = [1.0, 1.15, 1.3];
const RES = [16, 20, 25, 30];
const RINF = [0.4, 0.5, 0.6, 0.7, 0.8];          // R_c/R_e (ядро) або R_i/R_e (порожнина)
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];          // множник темпу показу
const SPEED_BASE = 10000;                                // 1× = 10 000 МКК на кадр
function speedAmount() { return SPEEDS[state.speedIdx] * SPEED_BASE; }

const DT_A = 500;                                 // інтервал між аналізами, МКК
const S3 = Math.sqrt(3) / 2;
const NMIN = 5;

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
  return { element: root, setValue(v) { val = v; sync(); } };
}

const infoEl = document.createElement('div');
infoEl.className = 'info-tooltip';
infoEl.innerHTML = '<div class="it-title"></div><div class="it-desc"></div><div class="it-formula"></div><ul class="it-notes"></ul>';
document.body.appendChild(infoEl);
let infoShow = null, infoHide = null;
infoEl.addEventListener('mouseenter', () => clearTimeout(infoHide));
infoEl.addEventListener('mouseleave', hideInfo);
function showInfo(el) {
  const info = PARAM_INFO[el.dataset.info]; if (!info) return;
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
function attachInfo() { document.querySelectorAll('[data-info]').forEach(el => { el.addEventListener('mouseenter', () => showInfo(el)); el.addEventListener('mouseleave', hideInfo); }); }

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


const INIT_OPTIONS = [
  { value: 'coreshell', label: 'Ядро B — оболонка A', description: 'Ядро з швидкого компонента B у оболонці з повільного A. B дифундує назовні швидше, ніж A всередину, — назустріч іде потік вакансій, і в ядрі утворюється пора (ефект Френкеля).' },
  { value: 'pure', label: 'Порожнистий диск: чистий метал', description: 'Кільце з атомів одного сорту з порожниною в центрі. Порожниста форма енергетично невигідна: вакансії йдуть від внутрішньої поверхні до зовнішньої (Гіббс–Томсон), і пора заростає.' },
  { value: 'alloy', label: 'Порожнистий диск: сплав A₅₀B₅₀', description: 'Те саме кільце, але з випадкового сплаву. Потік вакансій назовні тягне за собою зустрічний потік атомів, і швидкий B збирається біля внутрішньої поверхні (обернений ефект Кіркендала), що гальмує схлопування.' }
];
const PRESETS = {
  form: { init: 'coreshell', T: 2, K: 5, AB: 2, Re: 1, Rin: 2, note: 'Ядро B (R_c = 0.6R_e) в оболонці A, B у 32 рази рухливіший, сплав схильний до змішування (ε_AB = 1.3ε). B виходить в оболонку швидше, ніж A заходить у ядро; назустріч іде потік вакансій, вони збираються в ядрі — з\'являється пора, що росте, доки є хімічна рушійна сила.' },
  cross: { init: 'coreshell', T: 2, K: 4, AB: 0, Re: 1, Rin: 3, note: 'Ідеальний сплав (ε_AB = ε), ядро B радіусом 0.7R_e, K = 16. Хімічна рушійна сила слабша: пора виростає, доки склад не вирівняється, а потім капілярні сили (Гіббс–Томсон) беруть гору і пора заростає — утворення і схлопування в одному прогоні, як у Gusak, Zaporozhets (2009), рис. 5 і 7. Процес стохастичний: у перевірці з 4 прогонів пора тричі виростала до 6–7a і схлопувалась за 0.9–1.6 млн МКК, а один раз так і не виросла.' },
  pure: { init: 'pure', T: 2, K: 0, AB: 0, Re: 1, Rin: 0, note: 'Порожнистий диск з чистого металу, R_i = 8a, R_e = 20a. Пора заростає за рахунок потоку вакансій назовні. Зелений пунктир на панелі ii — феноменологічна модель без підгінних параметрів: D_v·c_eq відомі з моделі, λ виміряно окремо.' },
  alloy: { init: 'alloy', T: 2, K: 3, AB: 0, Re: 1, Rin: 0, note: 'Те саме кільце зі сплаву A₅₀B₅₀, B у 8 разів рухливіший. Схлопування повільніше: швидкість обмежує повільний A, а B збирається біля пори (панель v). Пунктир — оцінка Гусака та ін. (2005) зі стаціонарністю для атомів: час ∝ c_A·K + c_B.' }
};
const PARAM_INFO = {
  T: { title: 'kT/ε', desc: 'Температура в одиницях енергії зв\'язку A–A. Від неї залежить рівноважна концентрація вакансій c_V^eq ≈ e^(−3ε/kT) і, отже, швидкість усіх процесів.' },
  K: { title: 'K = ν_B/ν_A', desc: 'У скільки разів частота спроб стрибка атома B більша, ніж атома A. Одиниця часу — 1/ν_B (атом B робить у середньому одну спробу за МКК).' },
  AB: { title: 'ε_AB/ε', desc: 'Енергія зв\'язку різних атомів. 1 — ідеальний сплав (рушійна сила змішування лише ентропійна), більше 1 — змішування енергетично вигідне, хімічна рушійна сила взаємної дифузії сильніша.' },
  Re: { title: 'R_e', desc: 'Зовнішній радіус частинки в сталих ґратки.' },
  Rin: { title: 'R_c або R_i', desc: 'Для «ядро–оболонка» — радіус ядра B, для порожнистого диска — радіус початкової порожнини (частка від R_e).' },
  speed: { title: 'Швидкість часу', desc: '1× — 10 000 МКК на кадр. Скільки кроків Монте-Карло виконується за кадр (обмежено часом кадру ~30 мс).' }
};

const state = { init: 'coreshell', Tidx: 2, Kidx: 5, ABidx: 2, Reidx: 1, Rinidx: 2, speedIdx: 3, running: false, col: 'comp', needs: true };
let seg = null, sim = null, rec = null, an = null, prof = null, nextA = 0, initDD, theo = null;

const ceq = () => cEqExact(TS[state.Tidx]);
/* Стан порожнини. Розрізняємо:
   — «пора є»: є замкнений (не з'єднаний з вакуумом) кластер вакансій з ≥ NMIN вузлів;
   — «нижче порогу»: таких кластерів немає, але ще не минуло CONFIRM МКК (пора могла лише тимчасово стати меншою за поріг);
   — «схлопнулась»: пора вперше зникла (немає замкнених кластерів ≥ NMIN) і протягом CONFIRM МКК замкнені пори не виросли
     знову до 2·NMIN; час схлопування — момент першого зникнення;
   — «розкрилась»: більшість вузлів якоїсь пори тепер належить зовнішньому вакууму (пору з'єднав із поверхнею канал); кожна пора
     відстежується окремо; якщо після цього замкнених пор не лишилося — «оболонка розкрилась», час схлопування не записується. */
const CONFIRM = 1e4;
class CavityState {
  constructor() { this.rMax = 0; this.zeroSince = NaN; this.tc = NaN; this.opened = false; this.tOpen = NaN; this.nOpen = 0; this.prev = []; }
  update(p, an, t) {
    // кожна замкнена пора окремо: список її вузлів
    const by = new Map();
    for (let i = 0; i < p.N; i++) { const l = an.lab[i]; if (l >= 0 && l !== an.vac && an.size[l] >= NMIN && !p.occ[i]) { let a = by.get(l); if (!a) by.set(l, a = []); a.push(i); } }
    const pores = [...by.values()];
    // пора попереднього аналізу, більшість вузлів якої тепер у зовнішньому вакуумі, — розкрилась (канал до поверхні)
    let openedNow = 0;
    for (const sites of this.prev) {
      let toVac = 0; for (const i of sites) if (!p.occ[i] && an.lab[i] === an.vac) toVac++;
      if (toVac >= 0.5 * sites.length) { openedNow++; if (!this.nOpen) this.tOpen = t; this.nOpen++; }
    }
    this.prev = pores;
    this.rMax = Math.max(this.rMax, an.Ri);
    if (this.opened || Number.isFinite(this.tc)) return;
    // «оболонка розкрилась» — розкриття, після якого замкнених пор з ≥ 2·NMIN вакансій не лишилося; розкриття меншої пори
    // при живій більшій лише рахується (nOpen), симуляція триває
    if (openedNow && an.voidA < 2 * NMIN) { this.opened = true; this.tOpen = t; return; }
    // «повернення» пори — лише якщо замкнені пори знову мають ≥ 2·NMIN вакансій: скупчення з 5–9 вакансій у частинці
    // виникають і як теплові флуктуації (вільних вакансій у ній кілька), тож вони не скасовують схлопування
    if (an.voidA >= 2 * NMIN) this.zeroSince = NaN;
    else if (this.rMax > 1.5 && an.voidA === 0 && !Number.isFinite(this.zeroSince)) this.zeroSince = t;
    if (Number.isFinite(this.zeroSince) && t - this.zeroSince >= CONFIRM) this.tc = this.zeroSince;
  }
  get done() { return this.opened || Number.isFinite(this.tc); }
  get below() { return !this.done && Number.isFinite(this.zeroSince); }
}
function rebuild() {
  const Re = RES[state.Reidx], frac = RINF[state.Rinidx], L = 2 * Math.ceil(Re * 1.25 + 8), H = 2 * Math.round(L / Math.sqrt(3)) + 2;
  const o = { seed: 2026, L, H, T: TS[state.Tidx], K: state.init === 'pure' ? 1 : KS[state.Kidx], eps: { AA: 1, BB: 1, AB: state.init === 'pure' ? 1 : ABS[state.ABidx] }, Re };
  if (state.init === 'coreshell') Object.assign(o, { init: 'coreshell', Rc: frac * Re, Ri0: 0 });
  else Object.assign(o, { init: 'hollow', Ri0: frac * Re, cB: state.init === 'pure' ? 1 : 0.5 });
  sim = new Particle(o);
  rec = { t: [], Ri: [], Re: [], nV: [], big: [], tc: NaN, Rmax: 0, tMax: 0, cav: new CavityState() }; prof = null;
  doAnalyze(); nextA = DT_A;
  // феноменологія для порожнистих дисків (від фактичних початкових радіусів)
  theo = null;
  if (state.init !== 'coreshell') {
    const fac = state.init === 'pure' ? 1 : 1 / (0.5 * KS[state.Kidx] + 0.5);   // D*_A·D*_B/(c_A·D*_B + c_B·D*_A) / D* = 1/(c_A·K + c_B)
    theo = collapseODE(rec.Ri[0], rec.Re[0], 0.25 * ceq() * fac, LAM[TS[state.Tidx]], 1e9);
    theo.fac = fac;
  }
  state.needs = true;
}
function doAnalyze() {
  an = sim.analyze(NMIN);
  // профілі згладжуються експоненційно за останніми ~10 аналізами (≈ 5000 МКК): миттєві надто шумні
  const pr = sim.profiles(an, NMIN, 1.5, Math.ceil(RES[state.Reidx] * 1.2 / 1.5) + 2), w = 0.1;
  if (!prof || prof.cB.length !== pr.cB.length || !rec.t.length) prof = pr;
  // кільце, де зараз немає атомів (наприклад, усередині пори), — NaN, а не застаріле середнє
  else for (const k of ['cB', 'cV']) for (let b = 0; b < pr[k].length; b++) { const v = pr[k][b]; prof[k][b] = !Number.isFinite(v) ? NaN : Number.isFinite(prof[k][b]) ? prof[k][b] + w * (v - prof[k][b]) : v; }
  rec.t.push(sim.t); rec.Ri.push(an.Ri); rec.Re.push(an.Re); rec.nV.push(an.nVoids); rec.big.push(an.RiBig);
  if (an.Ri > rec.Rmax) { rec.Rmax = an.Ri; rec.tMax = sim.t; }
  rec.cav.update(sim, an, sim.t); rec.tc = rec.cav.tc;
  seg = sim.shells(an, NMIN, 2);
  if (rec.t.length > 4000) for (const k of ['t', 'Ri', 'Re', 'nV', 'big']) rec[k] = rec[k].filter((_, i) => i % 2 === 0 || i === rec[k].length - 1);
}
function finished() { return rec.cav.done || sim.M === 0; }

/* ---------- частинка ---------- */
let img = null, off = null;
const C_A = [146, 170, 205], C_B = [232, 150, 72], C_VAC = [44, 44, 52], C_VOID = [16, 24, 70], C_FREE = [217, 83, 79], C_AT = [236, 233, 226];
function drawMicro() {
  const cv = $('microCanvas'), L = sim.L, H = sim.H;
  const W = Math.round(cv.offsetWidth * (window.devicePixelRatio || 1)) || 600, hPx = Math.round(W * (H * S3) / L);
  cv.style.aspectRatio = `${L} / ${(H * S3).toFixed(2)}`;
  if (cv.width !== W || cv.height !== hPx) { cv.width = W; cv.height = hPx; }
  if (!off || off.width !== 2 * L || off.height !== H) { off = document.createElement('canvas'); off.width = 2 * L; off.height = H; img = off.getContext('2d').createImageData(2 * L, H); }
  const d = img.data, lab = an.lab;
  for (let y = 0; y < H; y++) for (let x = 0; x < L; x++) {
    const i = y * L + x, s = sim.occ[i]; let c;
    if (s) c = state.col === 'comp' ? (s === 1 ? C_A : C_B) : C_AT;
    else { const l = lab[i]; c = (l < 0) ? C_FREE : l === an.vac ? C_VAC : an.size[l] >= NMIN ? C_VOID : C_FREE; }
    for (let k = 0; k < 2; k++) { const px = (2 * x + (y & 1) + k) % (2 * L), o = 4 * (y * 2 * L + px); d[o] = c[0]; d[o + 1] = c[1]; d[o + 2] = c[2]; d[o + 3] = 255; }
  }
  off.getContext('2d').putImageData(img, 0, 0);
  const ctx = cv.getContext('2d'); ctx.imageSmoothingEnabled = false; ctx.drawImage(off, 0, 0, W, hPx);
  const sw = c => `rgb(${c.join(',')})`;
  $('legend').innerHTML = (state.col === 'comp' ? `<span><i style="background:${sw(C_A)}"></i>A (повільний)</span><span><i style="background:${sw(C_B)}"></i>B (швидкий)</span>` : `<span><i style="background:${sw(C_AT)}"></i>атом</span>`)
    + `<span><i style="background:${sw(C_FREE)}"></i>вільна вакансія</span><span><i style="background:${sw(C_VOID)}"></i>пора (≥ ${NMIN} вакансій)</span><span><i style="background:${sw(C_VAC)}"></i>вакуум</span>`;
  $('microSub').textContent = `· диск R_e ≈ ${f3(an.Re, 1)}a, ${an.nA + an.nB} атомів, ${sim.L}×${sim.H}`;
  $('microCaption').innerHTML = 'Двовимірна частинка (переріз довгого дроту або плаский аналог наночастинки) на трикутній ґратці у вакуумі. Синюваті атоми — повільний компонент A, помаранчеві — швидкий B; червоні вузли — вільні вакансії в кристалі, темно-сині — пори, темне тло — вакуум. Вакансії народжуються і зникають лише на поверхнях (зовнішній і поверхні пор): дислокацій усередині наночастинки немає, тож кіркендалівського зсуву ґратки теж немає, і весь надлишок вакансій іде в пори.';
}

/* ---------- R_i(t) ---------- */
function drawR() {
  const P = beginPlot($('rGraph')), { ctx, dpr } = P;
  const tEnd = Math.max(rec.t[rec.t.length - 1], theo ? theo.tc * 1.1 : 0, 1);
  const rmax = Math.max(4, rec.Rmax * 1.15, theo ? theo.ri[0] * 1.15 : 0);
  const A = axes(P, { xMin: 0, xMax: tEnd, yMin: 0, yMax: rmax, xLabel: 't, МКК', yLabel: 'R_i, a' });
  clip(P, A);
  if (theo) line(ctx, theo.t, theo.ri, A.X, A.Y, COL.th, 1.8 * dpr, [7 * dpr, 4 * dpr]);
  line(ctx, rec.t, rec.big, A.X, A.Y, '#b9b9c0', 1.2 * dpr);
  line(ctx, rec.t, rec.Ri, A.X, A.Y, COL.p, 2 * dpr);
  if (Number.isFinite(rec.tc)) vline(ctx, A, rec.tc, COL.p, [2 * dpr, 3 * dpr], 0.8);
  ctx.restore();
  const cap = [];
  cap.push('Фіолетова — еквівалентний радіус усіх пор усередині частинки R_i = √(A_пор/π) (площа одного вузла (√3/2)a²); сіра — радіус найбільшої пори (якщо пор кілька, вона нижча за фіолетову).');
  const nonIdeal = state.init === 'alloy' && ABS[state.ABidx] !== 1;
  if (theo && nonIdeal) cap.push(`<b>Увага: ε<sub>AB</sub> = ${f3(ABS[state.ABidx], 2)}ε ≠ ε — зелений пунктир лише орієнтир для ідеального сплаву</b>: c<sub>eq</sub>, λ і множник 1/(c_A·K + c_B) у ньому ті самі, що й при ε<sub>AB</sub> = ε, а в неідеальному сплаві вони інші (окремо не визначалися).`);
  if (theo) cap.push(`Зелений пунктир — феноменологічна модель (двовимірний аналог моделі 1 з Gusak, Zaporozhets, Tu, Gösele 2005): квазістаціонарний потік вакансій від пори до зовнішньої поверхні, Гіббс–Томсон c(R) = c_eq·e<sup>±λ/R</sup>, D_v·c_eq = c_eq·a²/4 за МКК, λ(T) = ${f3(LAM[TS[state.Tidx]], 2)}a виміряно окремо${state.init === 'alloy' ? `, а для сплаву D_v·c_eq помножено на 1/(c_A·K + c_B) = ${f3(theo.fac, 3)} — наближення Гусака та ін. зі стаціонарністю і для атомів (без підгонки)` : ' (без підгонки)'}. Теорія: схлопування за ${f3(theo.tc, 0)} МКК.`);
  else cap.push('Для «ядра–оболонки» феноменологічна модель потребує розв\'язку задачі взаємної дифузії з рухомими межами (Gusak, Zaporozhets 2009, розд. 2.2) — тут показано лише Монте-Карло. Ріст пори зумовлений хімічною рушійною силою (B виходить швидше, ніж A заходить), спад — капілярною (Гіббс–Томсон).');
  if (Number.isFinite(rec.tc)) cap.push(`Пунктирна вертикаль — момент повного схлопування в Монте-Карло (перше зникнення пори, якщо за наступні 10 000 МКК вона не виросла знову до 10 вакансій): <b>${f3(rec.tc, 0)} МКК</b>${theo ? ` (теорія ${f3(theo.tc, 0)}, відношення ${f3(rec.tc / theo.tc, 2)})` : ''}. Окремий прогін шумить на 10–25 %; у середньому (по 4 прогони) Монте-Карло схлопується на 15–45 % повільніше за феноменологію — у межах того, що дають невизначеність λ (±15 %) і континуальне наближення для пор у кілька сталих ґратки.`);
  $('rCaption').innerHTML = cap.join(' ');
}

/* ---------- профілі ---------- */
function drawProf() {
  const P = beginPlot($('profGraph')), { ctx, dpr } = P;
  const dr = 1.5, n = Math.min(prof.cB.length, Math.ceil((an.Re + 1.5) / dr)), xs = [...Array(n)].map((_, k) => (k + 0.5) * dr);
  // атоми «пари» і вузли пор у профіль не входять (див. Particle.profiles), тож кільця, повністю зайняті порою, порожні самі собою
  const cBs = prof.cB.slice(0, n), cVs = prof.cV.slice(0, n);
  const cq = ceq(), cv = cVs.map(v => v / cq), vmax = Math.max(3, ...cv.filter(Number.isFinite)) * 1.1;
  const A = axes(P, { xMin: 0, xMax: n * dr, yMin: 0, yMax: 1.05, xLabel: 'r, a (від центру мас атомів)', yLabel: 'c_B серед атомів' });
  clip(P, A);
  vline(ctx, A, an.Re, COL.dim, [3 * dpr, 3 * dpr], 0.8);
  line(ctx, xs, cBs, A.X, A.Y, COL.b, 2 * dpr);
  line(ctx, xs, cv.map(v => v / vmax), A.X, A.Y, COL.red, 1.5 * dpr);
  hline(ctx, A, 1 / vmax, COL.th, [6 * dpr, 4 * dpr], 0.7);
  ctx.restore();
  ctx.fillStyle = COL.red; ctx.font = `${10 * dpr}px Inter,sans-serif`; ctx.textAlign = 'right'; ctx.textBaseline = 'top';
  ctx.fillText(`c_V/c_eq, шкала 0…${f3(vmax, 1)}`, A.W - A.pR - 4 * dpr, A.pT + 4 * dpr);
  $('profCaption').innerHTML = `Теракотова лінія — частка B серед атомів у кільцях завширшки 1.5a; червона — концентрація вільних вакансій у кристалі, віднесена до рівноважної c_eq (права шкала), зелений пунктир — c_V = c_eq. Сіра вертикаль — зовнішній радіус. Профіль рахується від центру мас атомів, тож показує склад біля пори лише тоді, коли пора одна й лежить у центрі; склад саме біля поверхні пор (якою б вона не була) — у спостереженнях, «c_B біля пори». На стадії утворення пори вакансій найбільше під межею ядра й оболонки — там, куди йде їхній потік (Gusak, Zaporozhets 2009, рис. 5d). На стадії схлопування потік вакансій іде назовні, а зустрічний потік атомів збагачений швидким B, тож B накопичується біля пори — обернений ефект Кіркендала; цей градієнт складу гальмує схлопування (Gusak, Zaporozhets, Tu, Gösele 2005). Профілі згладжено за останніми ~5000 МКК; у центрі вузлів мало, тож там шум найбільший.`;
}

/* ---------- сканування t(K) ---------- */
const SCAN_K = [1, 4, 16], SCAN_SEEDS = 4, SCAN_TMAX = 5e7;
let scan = { running: false, res: [], queue: [], cur: null };
function startScan() {
  const T = TS[state.Tidx], Re = 20, Ri = 8;
  scan = { running: true, paused: false, res: [], runs: [], queue: [], cur: null, T, Re, Ri };
  for (const K of SCAN_K) for (let s = 0; s < SCAN_SEEDS; s++) scan.queue.push({ K, seed: 100 + s });
  scan.pure = collapseODE(7.96, 20.01, 0.25 * cEqExact(T), LAM[T], 1e9).tc;
  $('scanBtn').disabled = true; nextScan(); state.needs = true;
}
function nextScan() {
  const job = scan.queue.shift();
  if (!job) { scan.running = false; scan.cur = null; $('scanBtn').disabled = false; state.needs = true; return; }
  const L = 2 * Math.ceil(scan.Re * 1.25 + 8);
  scan.cur = { job, tNext: 2000, cav: new CavityState(), p: new Particle({ seed: job.seed, L, H: 2 * Math.round(L / Math.sqrt(3)) + 2, T: scan.T, K: job.K, init: 'hollow', Ri0: scan.Ri, Re: scan.Re, cB: 0.5 }) };
}
function scanStep(ms) {
  const sc = scan.cur; if (!sc) return;
  const t0 = performance.now();
  while (performance.now() - t0 < ms) {
    const tNext = sc.tNext;
    sc.p.runBudget(ms, tNext); if (sc.p.t < tNext) continue;
    sc.tNext += 2000;
    sc.cav.update(sc.p, sc.p.analyze(NMIN), sc.p.t);
    if (sc.cav.done || sc.p.t >= SCAN_TMAX) {
      let r = scan.res.find(q => q.K === sc.job.K); if (!r) scan.res.push(r = { K: sc.job.K, ts: [], bad: [] });
      if (Number.isFinite(sc.cav.tc)) r.ts.push(sc.cav.tc); else r.bad.push({ t: sc.p.t, why: sc.cav.opened ? 'розкрилась' : 'не схлопнулась' });
      (scan.runs || (scan.runs = [])).push({ K: sc.job.K, seed: sc.job.seed, t: Number.isFinite(sc.cav.tc) ? sc.cav.tc : sc.p.t, status: Number.isFinite(sc.cav.tc) ? 'collapsed' : sc.cav.opened ? 'opened' : 'time_limit', poresOpened: sc.cav.nOpen });
      state.needs = true; nextScan(); return;
    }
  }
}
function drawScan() {
  const P = beginPlot($('scanGraph')), { ctx, dpr } = P;
  // середнє і його стандартна похибка лише за завершеними прогонами; незавершені (розкриття, ліміт часу) показано хрестиками
  const res = scan.res.filter(r => r.ts.length).map(r => { const n = r.ts.length, m = r.ts.reduce((a, b) => a + b, 0) / n; const se = n > 1 ? Math.sqrt(r.ts.reduce((a, b) => a + (b - m) ** 2, 0) / (n - 1) / n) : NaN; return { K: r.K, m, se, ts: r.ts }; });
  const tp = scan.pure || collapseODE(7.96, 20.01, 0.25 * ceq(), LAM[TS[state.Tidx]], 1e9).tc;
  const ymax = Math.max(tp * 9, ...scan.res.map(r => Math.max(0, ...r.ts, ...r.bad.map(q => q.t)))) * 1.1;
  const A = axes(P, { xMin: 0, xMax: 17, yMin: 0, yMax: ymax, xLabel: 'K = ν_B/ν_A', yLabel: 't_схлоп, МКК', xTicks: [1, 4, 8, 12, 16] });
  clip(P, A);
  line(ctx, [0, 17], [tp * 0.5, tp * (0.5 * 17 + 0.5)], A.X, A.Y, COL.th, 1.6 * dpr, [7 * dpr, 4 * dpr]);
  // зважений МНК t = m·K + b по середніх з вагами 1/SE²; похибки m, b і m/b (з коваріацією)
  let fit = null; const ok = res.filter(r => Number.isFinite(r.se) && r.se > 0);
  if (ok.length >= 2) {
    let S = 0, Sx = 0, Sy = 0, Sxx = 0, Sxy = 0;
    for (const r of ok) { const w = 1 / (r.se * r.se); S += w; Sx += w * r.K; Sy += w * r.m; Sxx += w * r.K * r.K; Sxy += w * r.K * r.m; }
    const det = S * Sxx - Sx * Sx, m = (S * Sxy - Sx * Sy) / det, b = (Sxx * Sy - Sx * Sxy) / det;
    const vm = S / det, vb = Sxx / det, cov = -Sx / det, q = m / b, vq = q * q * (vm / (m * m) + vb / (b * b) - 2 * cov / (m * b));
    fit = { m, b, sm: Math.sqrt(vm), sb: Math.sqrt(vb), q, sq: Math.sqrt(Math.max(0, vq)) };
    line(ctx, [0, 17], [b, b + 17 * m], A.X, A.Y, COL.p, 1 * dpr, [2 * dpr, 3 * dpr]);
  }
  for (const r of res) {
    for (const t of r.ts) dot(ctx, A.X(r.K), A.Y(t), 3 * dpr, null, COL.p, 1.2 * dpr);
    if (Number.isFinite(r.se)) { ctx.strokeStyle = COL.p; ctx.lineWidth = 1.5 * dpr; ctx.beginPath(); ctx.moveTo(A.X(r.K) + 7 * dpr, A.Y(r.m - r.se)); ctx.lineTo(A.X(r.K) + 7 * dpr, A.Y(r.m + r.se)); ctx.stroke(); }
    dot(ctx, A.X(r.K) + 7 * dpr, A.Y(r.m), 4.5 * dpr, COL.p);
  }
  for (const r of scan.res) for (const q of r.bad) { const x = A.X(r.K), y = A.Y(Math.min(q.t, ymax * 0.98)), d = 4 * dpr; ctx.strokeStyle = COL.red; ctx.lineWidth = 1.5 * dpr; ctx.beginPath(); ctx.moveTo(x - d, y - d); ctx.lineTo(x + d, y + d); ctx.moveTo(x + d, y - d); ctx.lineTo(x - d, y + d); ctx.stroke(); }
  ctx.restore();
  if (!res.length && !scan.running) note(P, A, 'Натисніть «Виміряти t(K)»: модель по черзі схлопне кільця зі сплаву A₅₀B₅₀ (R_i = 8a, R_e = 20a) при K = 1, 4 і 16, по 4 прогони, — близько двох хвилин.');
  $('scanInfo').textContent = scan.running ? `${scan.paused ? 'пауза · ' : ''}вимірювання: K = ${scan.cur ? scan.cur.job.K : '—'}, t = ${scan.cur ? f3(scan.cur.p.t, 0) : '—'} МКК` : res.length ? `kT/ε = ${f3(scan.T, 2)}` : `kT/ε = ${f3(TS[state.Tidx], 2)}`;
  $('scanCaption').innerHTML = `Фіолетові точки — час повного схлопування кільця зі сплаву A₅₀B₅₀ в Монте-Карло (порожні кружки — окремі прогони, зафарбовані — середні); середні зсунуто трохи праворуч, риски — ±1 стандартна похибка середнього; червоні хрестики — незавершені прогони (оболонка розкрилась або пора не схлопнулась до ${SCAN_TMAX.toExponential(0)} МКК), у підгонку вони не входять. Тонкий пунктир — зважений МНК t = m·K + b${fit ? ` (m = ${f3(fit.m, 0)} ± ${f3(fit.sm, 0)}, b = ${f3(fit.b, 0)} ± ${f3(fit.sb, 0)}, <b>m/b = ${f3(fit.q, 2)} ± ${f3(fit.sq, 2)}</b>)` : ''}. Зелений пунктир — оцінка Гусака та ін. (2005) зі стаціонарністю і для атомів: t = t<sub>чистий</sub>·(c_A·K + c_B), тобто m/b = c_A/c_B = 1 (Gusak, Zaporozhets 2009, ф. 26–27); t<sub>чистий</sub> = ${f3(tp, 0)} МКК — феноменологія для чистого металу. Головний висновок статей: швидкість схлопування сплаву визначає повільний компонент, і час росте лінійно з K. Наближення не враховує сегрегацію B біля пори і кореляцію стрибків, тож кількісного збігу чекати не варто; окремі прогони розкидаються на ±20–30 %, тож m/b з чотирьох прогонів на точку має велику похибку — дивіться на неї, а не лише на саме число. Перевірка поза сторінкою (по 4 прогони, критерій схлопування той самий): K = 1 / 4 / 16 → (1.64 ± 0.16)·10⁵ / (2.81 ± 0.19)·10⁵ / (1.02 ± 0.14)·10⁶ МКК проти оцінки 1.36·10⁵ / 3.40·10⁵ / 1.16·10⁶; при K = 16 одна з чотирьох оболонок розкрилась. Лінійність за K і роль повільного компонента підтверджуються, коефіцієнти — з точністю ~30 %.`;
}

/* ---------- спостереження ---------- */
function updateStats() {
  $('st_t').textContent = Math.round(sim.t).toLocaleString('uk-UA');
  $('st_R').textContent = `${f3(an.Ri, 2)} · ${f3(an.Re, 2)}`;
  $('st_tc').textContent = `${Number.isFinite(rec.tc) ? Math.round(rec.tc).toLocaleString('uk-UA') : '—'} · ${theo ? Math.round(theo.tc).toLocaleString('uk-UA') : '—'}`;
  $('st_voids').textContent = `${an.nVoids} · ${f3(an.RiBig, 2)}a`;
  $('st_ceq').textContent = `${ceq().toExponential(2)} · ${f3(LAM[TS[state.Tidx]], 2)}a`;
  $('st_jumps').textContent = sim.jA ? f3(sim.jB / sim.jA, 2) : '—';
  // склад біля пори (перші 2 кільця назовні від R_i) і біля поверхні (2 кільця всередину від R_e)
  $('st_seg').textContent = `${Number.isFinite(seg.pore.cB) ? f3(seg.pore.cB, 2) : '—'} · ${f3(seg.outer.cB, 2)}`;
  $('st_max').textContent = rec.Rmax > 0 ? `${f3(rec.Rmax, 2)}a · ${Math.round(rec.tMax).toLocaleString('uk-UA')}` : '—';
  const parts = [];
  parts.push(`Атомів: A — ${an.nA}, B — ${an.nB}; вільних вакансій у кристалі — ${an.free}. Рівноважна концентрація вакансій c<sub>V</sub><sup>eq</sup> — точна (Поттс 1952) для чистого металу; у сплаві з ε<sub>AB</sub> ≠ ε вона дещо інша.`);
  parts.push(`«Стрибки B : A» — відношення кількості виконаних стрибків; через кореляції і склад воно не дорівнює K.`);
  parts.push(`«c<sub>B</sub> біля пори» — частка B серед атомів на відстані 1–2 стрибки від вузлів будь-якої замкненої пори (${seg.pore.nA + seg.pore.nB} атомів), «біля поверхні» — так само від зовнішнього вакууму (${seg.outer.nA + seg.outer.nB} атомів); середній склад — ${f3(an.nB / (an.nA + an.nB), 2)}.`);
  if (rec.cav.nOpen && !rec.cav.opened) parts.push(`Розкрилось пор (канал до зовнішнього вакууму): ${rec.cav.nOpen}; замкнені пори ще є, тож симуляція триває.`);
  if (rec.cav.opened) parts.push(`<b>Оболонка розкрилась</b> при t ≈ ${Math.round(rec.cav.tOpen).toLocaleString('uk-UA')} МКК: пору з'єднав із зовнішнім вакуумом канал. Це не схлопування — час схлопування не записано, симуляцію зупинено.`);
  else if (Number.isFinite(rec.tc)) parts.push(`<b>Пора схлопнулась</b> при t = ${Math.round(rec.tc).toLocaleString('uk-UA')} МКК: пора зникла (менше ${NMIN} вакансій) і за ${CONFIRM.toLocaleString('uk-UA')} МКК не виросла знову до ${2 * NMIN} вакансій. Симуляцію зупинено.`);
  else if (rec.cav.below) parts.push(`Пора стала меншою за поріг розпізнавання (${NMIN} вакансій) при t ≈ ${Math.round(rec.cav.zeroSince).toLocaleString('uk-UA')} МКК. Схлопування буде зараховане, якщо за ${CONFIRM.toLocaleString('uk-UA')} МКК пора не виросте знову до ${2 * NMIN} вакансій (менші скупчення в частинці бувають і тепловими флуктуаціями).`);
  $('st_extra').innerHTML = parts.join('<br>');
  $('progressLine').innerHTML = `t = ${Math.round(sim.t).toLocaleString('uk-UA')} МКК · стрибків: ${sim.jumps.toLocaleString('uk-UA')} · рухливих атомів: ${sim.M}`;
}

/* ---------- службове ---------- */
function updatePill() { const p = $('statusPill'); p.classList.toggle('ready', state.running); $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE'; }
const CAP_IDS = ['microCaption', 'rCaption', 'profCaption', 'scanCaption'];
const CW = '[а-яіїєґ]*';
const CAP_RULES = [
  [new RegExp(`(?<![а-яіїєґ])[Фф]іолетов${CW}`, 'g'), COL.p],
  [new RegExp(`(?<![а-яіїєґ])[Тт]еракотов${CW}`, 'g'), COL.b],
  [new RegExp(`(?<![а-яіїєґ])[Зз]елен${CW}`, 'g'), COL.th],
  [new RegExp(`(?<![а-яіїєґ])[Чч]ервон${CW}`, 'g'), COL.red],
  [new RegExp(`(?<![а-яіїєґ])[Сс]ір${CW}`, 'g'), '#5f5f66']
];
const CAP_NOUN = ' (?:пунктир|точки|крива|лінії|лінія|вертикаль|вузли)';
function colorizeText(txt) { for (const [re, col] of CAP_RULES) txt = txt.replace(new RegExp(re.source + `(${CAP_NOUN})?`, 'g'), m => `<span class="cw" style="color:${col}">${m}</span>`); return txt; }
function colorizeCaps() { for (const id of CAP_IDS) { const el = $(id); if (!el || el.innerHTML === el._done) continue; el.innerHTML = el.innerHTML.replace(/(<[^>]+>)|([^<]+)/g, (m, tag, txt) => tag ? tag : colorizeText(txt)); el._done = el.innerHTML; } }
function redrawAll() { drawMicro(); drawR(); drawProf(); drawScan(); updateStats(); colorizeCaps(); }

function syncControls() {
  initDD.setValue(state.init);
  const pure = state.init === 'pure';
  $('T_slider').value = state.Tidx; $('T_val').textContent = `${f3(TS[state.Tidx], 2)} · c_eq = ${ceq().toExponential(1)}`;
  $('K_slider').value = state.Kidx; $('K_val').textContent = pure ? '— (один сорт)' : KS[state.Kidx];
  $('AB_slider').value = state.ABidx; $('AB_val').textContent = pure ? '—' : f3(ABS[state.ABidx], 2) + (state.ABidx ? ' (змішування вигідне)' : ' (ідеальний)');
  $('K_slider').disabled = pure; $('AB_slider').disabled = pure;
  $('Re_slider').value = state.Reidx; $('Re_val').textContent = RES[state.Reidx] + 'a';
  $('Rin_slider').value = state.Rinidx;
  $('Rin_name').innerHTML = state.init === 'coreshell' ? 'R<sub>c</sub> · радіус ядра B' : 'R<sub>i</sub> · радіус порожнини';
  $('Rin_val').textContent = `${f3(RINF[state.Rinidx], 1)}·R_e = ${f3(RINF[state.Rinidx] * RES[state.Reidx], 1)}a`;
  $('speed_slider').value = state.speedIdx; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×';
  document.querySelectorAll('#presetRow button').forEach(b => { const p = PRESETS[b.dataset.preset]; b.classList.toggle('active', p.init === state.init && p.T === state.Tidx && (pure || (p.K === state.Kidx && p.AB === state.ABidx)) && p.Re === state.Reidx && p.Rin === state.Rinidx); });
  document.querySelectorAll('#colToggle button').forEach(x => x.classList.toggle('active', x.dataset.view === state.col));
}
function stopAll() { state.running = false; if (scan.running) scan.paused = true; state.needs = true; updatePill(); }
function fullReset() {
  stopAll();
  if (scan.running) { scan.running = false; scan.paused = false; scan.cur = null; scan.queue = []; $('scanBtn').disabled = false; }   // скидання скасовує й вимірювання t(K)
  rebuild(); syncControls();
}
function applyPreset(k) {
  const p = PRESETS[k];
  Object.assign(state, { init: p.init, Tidx: p.T, Kidx: p.K, ABidx: p.AB, Reidx: p.Re, Rinidx: p.Rin });
  fullReset(); $('modeNote').textContent = p.note;
}
function exportCSV() {
  let out = `# model 10.2 hollow nanoparticle MC: init=${state.init}, kT/eps=${TS[state.Tidx]}, K=${KS[state.Kidx]}, eps_AB=${ABS[state.ABidx]}, Re=${RES[state.Reidx]}, inner/Re=${RINF[state.Rinidx]}, c_eq=${ceq()}, lambda=${LAM[TS[state.Tidx]]}\nt_MCS,R_i_all_pores,R_i_largest,R_e,n_pores\n`;
  for (let k = 0; k < rec.t.length; k++) out += [rec.t[k], rec.Ri[k], rec.big[k], rec.Re[k], rec.nV[k]].map(v => (+v).toPrecision(6)).join(',') + '\n';
  if (theo) { out += `# phenomenology (2D quasi-steady vacancy flux, Gibbs-Thomson), factor=${theo.fac}\nt_MCS,R_i,R_e\n`; for (let k = 0; k < theo.t.length; k += Math.max(1, Math.floor(theo.t.length / 400))) out += [theo.t[k], theo.ri[k], theo.re[k]].map(v => (+v).toPrecision(6)).join(',') + '\n'; }
  if (scan.runs && scan.runs.length) { out += `# collapse time vs K, alloy A50B50, Ri=8, Re=20, kT/eps=${scan.T}; status: collapsed (t = collapse time) | opened (shell opened to vacuum, t = stop time) | time_limit (t = ${SCAN_TMAX})\nK,seed,t_MCS,status,pores_opened\n`; for (const r of scan.runs) out += [r.K, r.seed, Math.round(r.t), r.status, r.poresOpened].join(',') + '\n'; }
  const url = URL.createObjectURL(new Blob([out], { type: 'text/csv' }));
  const a = document.createElement('a'); a.href = url; a.download = `hollow_${state.init}_T${TS[state.Tidx]}.csv`; a.click(); setTimeout(() => URL.revokeObjectURL(url), 1000);
}
function savePNG(id) { const a = document.createElement('a'); a.download = id + '.png'; a.href = window.labExportShot ? labExportShot($(id), redrawAll) : $(id).toDataURL('image/png'); a.click(); }
let docsRendered = false, katexTries = 0;
function renderDocsFormulas() {
  if (docsRendered) return;
  if (typeof katex === 'undefined') { if (katexTries++ < 50) setTimeout(renderDocsFormulas, 200); return; }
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
  initDD = buildCustomDropdown({ options: INIT_OPTIONS, value: state.init, onChange: v => { state.init = v; if (v !== 'coreshell' && state.Rinidx > 2) state.Rinidx = 1; fullReset(); } });
  $('initMount').appendChild(initDD.element);
  $('startBtn').addEventListener('click', () => { if (finished()) rebuild(); state.running = true; scan.paused = false; updatePill(); });
  $('pauseBtn').addEventListener('click', stopAll);
  $('resetBtn').addEventListener('click', fullReset);
  $('csvBtn').addEventListener('click', exportCSV);
  $('scanBtn').addEventListener('click', startScan);
  for (const [id, key] of [['T_slider', 'Tidx'], ['K_slider', 'Kidx'], ['AB_slider', 'ABidx'], ['Re_slider', 'Reidx'], ['Rin_slider', 'Rinidx']]) {
    $(id).addEventListener('input', () => { state[key] = +$(id).value; syncControls(); });
    $(id).addEventListener('change', () => { state[key] = +$(id).value; fullReset(); });
  }
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×'; });
  document.querySelectorAll('#colToggle button').forEach(b => b.addEventListener('click', () => { state.col = b.dataset.view; syncControls(); state.needs = true; }));
  document.querySelectorAll('#presetRow button').forEach(b => b.addEventListener('click', () => applyPreset(b.dataset.preset)));
  for (const [btn, cv] of [['pngMicroBtn', 'microCanvas'], ['pngRBtn', 'rGraph'], ['pngProfBtn', 'profGraph'], ['pngScanBtn', 'scanGraph']]) $(btn).addEventListener('click', () => savePNG(cv));
  attachInfo(); setupDocsToc();
  addEventListener('resize', () => { state.needs = true; });
}
let frame = 0;
function loop() {
  requestAnimationFrame(loop);
  if (!$('page-sim').classList.contains('active')) return;
  if (scan.running && !scan.paused) { scanStep(state.running ? 12 : 26); if (++frame % 6 === 0) { drawScan(); colorizeCaps(); } }
  if (state.running) {
    const t0 = performance.now(), tEnd = sim.t + speedAmount(), budget = scan.running ? 14 : 28;
    while (sim.t < tEnd && sim.M > 0) {
      const left = budget - (performance.now() - t0); if (left <= 0) break;
      sim.runBudget(left, Math.min(tEnd, nextA));
      if (sim.t >= nextA) { doAnalyze(); nextA += DT_A; if (finished()) { stopAll(); break; } }
    }
    redrawAll();
  } else if (state.needs) { redrawAll(); state.needs = false; }
}
bindUI();
applyPreset('cross');
loop();

(function () {
  const btn = document.createElement('button');
  btn.type = 'button'; btn.className = 'to-top'; btn.setAttribute('aria-label', 'Нагору'); btn.innerHTML = '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 19V5"/><path d="M5 12l7-7 7 7"/></svg>';
  document.body.appendChild(btn);
  btn.addEventListener('click', () => window.scrollTo({ top: 0, behavior: 'smooth' }));
  const upd = () => btn.classList.toggle('show', window.scrollY > 700);
  window.addEventListener('scroll', upd, { passive: true }); upd();
})();
