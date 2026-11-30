'use strict';
/* ============================================================
   ЯДРО МОДЕЛІ 6.1 · ҐРАТКОВИЙ ГАЗ: ВІД СТРИБКІВ ДО ЗАКОНУ ФІКА
   Проста кубічна ґратка розмірності d = 1, 2, 3, стала a = 1.
   Кожна частинка намагається стрибнути з частотою Γ (сумарно на
   всі 2d напрямки), тобто на кожен окремий сусідній вузол — з
   частотою ν = Γ/(2d). Звідси «голий» коефіцієнт дифузії
       D0 = ν a² = Γ a² / (2d).
   Режими:
     'free' — незалежні блукачі (кілька частинок на вузлі можна);
     'excl' — виключення: на вузлі не більше однієї частинки
              (симетричний процес простого виключення, SEP).
   Динаміка безперервного часу (точний алгоритм Ґіллеспі): спроби
   утворюють пуассонівський потік із сумарною частотою N_actor·Γ, тож
   інтервал між ними випадковий, Δt = −ln U/(N_actor·Γ), а спроба, що
   «перескочила» б момент спостереження, не виконується (потік без
   пам'яті, тож це точно). N_actor — число частинок або, для щільного
   газу, число вакансій (симетрія частинка–дірка дає ту саму
   динаміку: кожна пара «частинка–порожній сусід» обмінюється
   з частотою ν).
   ============================================================ */
/* Генератор sfc32 (Small Fast Chaotic, Doty-Humphrey; проходить PractRand).
   Простий xorshift32 тут не годиться: послідовні числа в ньому лінійно
   зв'язані, тож вибір частинки й напрямку стрибка стає ледь корельованим,
   і кожна частинка отримує «вморожений» дрейф. У 2D/3D це непомітно,
   а в одноканальній дифузії збільшувало ⟨x²⟩ у рази. */
let _a = 0x9E3779B9, _b = 0x243F6A88, _c = 0xB7E15162, _d = 1;
function seedRNG(s) {
  _a = 0x9E3779B9; _b = 0x243F6A88; _c = 0xB7E15162; _d = (s >>> 0) || 1;
  for (let i = 0; i < 15; i++) rnd();
}
function rnd() {
  const t = (((_a + _b) | 0) + _d) | 0;
  _d = (_d + 1) | 0;
  _a = _b ^ (_b >>> 9);
  _b = (_c + (_c << 3)) | 0;
  _c = (_c << 21) | (_c >>> 11);
  _c = (_c + t) | 0;
  return (t >>> 0) / 4294967296;
}

/* 2d напрямків: ±x, ±y, ±z; k^1 — протилежний напрямок */
const DIRS = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]];

class LatticeGas {
  /* o: { d, Lx, Ly, Lz, mode:'free'|'excl', init:'uniform'|'step'|'vacancy',
          c, cL, cR, nVac, Gamma, seed, nTrace } */
  init(o) {
    Object.assign(this, o);
    const d = this.d;
    this.Ly = d >= 2 ? this.Ly : 1;
    this.Lz = d >= 3 ? this.Lz : 1;
    const Lx = this.Lx, Ly = this.Ly, Lz = this.Lz, S = Lx * Ly * Lz;
    this.S = S;
    this.nd = 2 * d;
    this.nu = this.Gamma / this.nd;
    this.D0 = this.nu;                 // a = 1
    this.reflectX = this.init === 'step';
    // таблиця сусідів: nb[s·2d + k] — вузол у напрямку k, −1 для стінки
    this.nb = new Int32Array(S * 2 * d);
    for (let si = 0; si < S; si++) for (let k = 0; k < 2 * d; k++) this.nb[si * 2 * d + k] = this.nbr(si, k);
    if (o.seed !== undefined) seedRNG(o.seed);

    // заповнення
    const occ = [];
    if (this.init === 'step') {
      for (let z = 0; z < Lz; z++) for (let y = 0; y < Ly; y++) for (let x = 0; x < Lx; x++) {
        const c = x < Lx / 2 ? this.cL : this.cR;
        if (rnd() < c) occ.push(this.site(x, y, z));
      }
    } else if (this.init === 'vacancy') {
      // повна ґратка без кількох вакансій (вакансійний механізм)
      const nv = Math.max(1, Math.min(this.nVac | 0, S - 1));
      const all = new Int32Array(S); for (let i = 0; i < S; i++) all[i] = i;
      for (let i = S - 1; i > 0; i--) { const j = (rnd() * (i + 1)) | 0; const t = all[i]; all[i] = all[j]; all[j] = t; }
      for (let i = nv; i < S; i++) occ.push(all[i]);
    } else {
      // однорідно: точно N = round(cS) частинок (для 'free' — випадкові вузли з повтором)
      const N = Math.max(1, Math.round(this.c * S));
      if (this.mode === 'free') for (let i = 0; i < N; i++) occ.push((rnd() * S) | 0);
      else {
        const all = new Int32Array(S); for (let i = 0; i < S; i++) all[i] = i;
        for (let i = 0; i < N; i++) { const j = i + ((rnd() * (S - i)) | 0); const t = all[i]; all[i] = all[j]; all[j] = t; occ.push(all[i]); }
      }
    }
    const N = occ.length;
    this.N = N;
    this.pos = Int32Array.from(occ);                 // вузол частинки
    this.dx = new Int32Array(N); this.dy = new Int32Array(N); this.dz = new Int32Array(N);
    this.nj = new Int32Array(N);                     // число вдалих стрибків
    this.lab = new Uint8Array(N);                    // «ізотоп»: 1 — стартував у лівій половині
    for (let p = 0; p < N; p++) this.lab[p] = (occ[p] % this.Lx) < this.Lx / 2 ? 1 : 0;
    this.last = new Int8Array(N).fill(-1);           // напрямок попереднього стрибка
    this.cosSum = 0; this.cosN = 0;                  // ⟨cos θ⟩ між послідовними стрибками
    this.cnt = new Int32Array(S);                    // заповнення вузлів
    this.who = new Int32Array(S).fill(-1);           // частинка на вузлі (для excl)
    for (let p = 0; p < N; p++) { this.cnt[occ[p]]++; this.who[occ[p]] = p; }
    if (this.mode === 'excl') for (let i = 0; i < S; i++) if (this.cnt[i] > 1) throw new Error('excl overlap');
    // список вакансій для щільного газу
    this.vac = null;
    this.useVac = this.mode === 'excl' && (S - N) < N;
    if (this.useVac) {
      const v = []; for (let i = 0; i < S; i++) if (!this.cnt[i]) v.push(i);
      this.vac = Int32Array.from(v);
      this.vidx = new Int32Array(S).fill(-1);
      for (let k = 0; k < v.length; k++) this.vidx[v[k]] = k;
      this.vacTrail = v.length ? [this.xyz(v[0])] : null;     // шлях першої вакансії — для 3D-вигляду
    }
    this.Nv = S - N;
    this.c = this.mode === 'excl' ? N / S : this.c;
    this.cMean = N / S;
    this.t = 0; this.attempts = 0; this.success = 0;
    // мічені частинки для траєкторій
    this.tracers = []; this._picked = new Set();
    const nT = Math.min(this.nTrace || 0, N);
    for (let k = 0; k < nT; k++) {
      const p = this.init === 'step'
        ? this.pickNear(Lx / 2 + (k % 2 ? 6 : -6))
        : ((k * 2654435761) >>> 0) % N;
      (this._picked || (this._picked = new Set())).add(p);
      this.tracers.push({ p, pts: [this.xyz(this.pos[p])] });
    }
    this.trSet = new Map(this.tracers.map((tr, i) => [tr.p, i]));
  }
  pickNear(x0) {
    let best = 0, bd = Infinity;
    for (let p = 0; p < this.N; p++) {
      const [x, y] = this.xyz(this.pos[p]);
      const dd = Math.abs(x - x0) + 0.01 * Math.abs(y - this.Ly / 2) + rnd() * 3;
      if (dd < bd && !(this._picked && this._picked.has(p))) { bd = dd; best = p; }
    }
    return best;
  }
  site(x, y, z) { return (z * this.Ly + y) * this.Lx + x; }
  xyz(s) { const Lx = this.Lx, Ly = this.Ly; const x = s % Lx, r = (s - x) / Lx, y = r % Ly; return [x, y, (r - y) / Ly]; }
  /* сусід вузла s у напрямку k; -1 — стінка (відбиття) */
  nbr(s, k) {
    const Lx = this.Lx, Ly = this.Ly, Lz = this.Lz;
    let x = s % Lx, r = (s - x) / Lx, y = r % Ly, z = (r - y) / Ly;
    const D = DIRS[k];
    x += D[0]; y += D[1]; z += D[2];
    if (x < 0 || x >= Lx) { if (this.reflectX) return -1; x = (x + Lx) % Lx; }
    if (y < 0) y += Ly; else if (y >= Ly) y -= Ly;
    if (z < 0) z += Lz; else if (z >= Lz) z -= Lz;
    return (z * Ly + y) * Lx + x;
  }
  jump(p, s2, k) {
    const s1 = this.pos[p];
    this.cnt[s1]--; this.cnt[s2]++;
    if (this.mode === 'excl') { this.who[s1] = -1; this.who[s2] = p; }
    this.pos[p] = s2;
    const D = DIRS[k];
    this.dx[p] += D[0]; this.dy[p] += D[1]; this.dz[p] += D[2];
    this.nj[p]++;
    const lk = this.last[p];
    if (lk >= 0) { this.cosSum += lk === k ? 1 : (lk === (k ^ 1) ? -1 : 0); this.cosN++; }
    this.last[p] = k;
    this.success++;
    const ti = this.trSet.get(p);
    if (ti !== undefined) {
      const tr = this.tracers[ti];
      tr.pts.push(this.xyz(s2));
      if (tr.pts.length > 4000) tr.pts.splice(0, tr.pts.length - 4000);
    }
  }
  /* просунути час на dt (у середньому) */
  advance(dtTarget) {
    const tEnd = this.t + dtTarget, nd = this.nd;
    const nAct = this.useVac ? this.vac.length : this.N;
    if (nAct === 0 || !(this.Gamma > 0)) { this.t = tEnd; return; }      // порожня або повна ґратка: час іде, стрибків немає
    const R = nAct * this.Gamma;
    if (this.useVac) {
      const nv = nAct;
      for (;;) {
        const tau = -Math.log(1 - rnd()) / R;                            // 1 − U ∈ (0, 1]
        if (this.t + tau > tEnd) { this.t = tEnd; break; }
        this.t += tau;
        const vi = (rnd() * nv) | 0, sv = this.vac[vi], k = (rnd() * nd) | 0;
        const sa = this.nb[sv * nd + k];
        this.attempts++;
        if (sa < 0) continue;
        const p = this.who[sa];
        if (p < 0) continue;
        // атом стрибає з sa у sv, тобто в напрямку, протилежному k
        this.jump(p, sv, k ^ 1);
        this.vac[vi] = sa; this.vidx[sv] = -1; this.vidx[sa] = vi;
        if (vi === 0 && this.vacTrail) { this.vacTrail.push(this.xyz(sa)); if (this.vacTrail.length > 3000) this.vacTrail.splice(0, 1000); }
      }
    } else {
      const N = nAct, excl = this.mode === 'excl';
      for (;;) {
        const tau = -Math.log(1 - rnd()) / R;
        if (this.t + tau > tEnd) { this.t = tEnd; break; }
        this.t += tau;
        const p = (rnd() * N) | 0, k = (rnd() * nd) | 0;
        const s2 = this.nb[this.pos[p] * nd + k];
        this.attempts++;
        if (s2 < 0) continue;
        if (excl && this.cnt[s2]) continue;
        this.jump(p, s2, k);
      }
    }
  }
  /* --- вимірювання --- */
  msd() {              // моменти зміщень за всіма частинками; для N = 0 — NaN («не визначено»)
    const N = this.N;
    if (N === 0) return { r2: NaN, x1: NaN, x2: NaN, x3: NaN, x4: NaN, nj: NaN };
    let r2 = 0, x1 = 0, x2 = 0, x3 = 0, x4 = 0, nj = 0;
    for (let p = 0; p < N; p++) {
      const a = this.dx[p], b = this.dy[p], c = this.dz[p];
      r2 += a * a + b * b + c * c; x1 += a; x2 += a * a; x3 += a * a * a; x4 += a * a * a * a; nj += this.nj[p];
    }
    return { r2: r2 / N, x1: x1 / N, x2: x2 / N, x3: x3 / N, x4: x4 / N, nj: nj / N };
  }
  profile() {          // c(x), усереднена за поперечними вузлами
    const Lx = this.Lx, A = this.Ly * this.Lz, prof = new Float64Array(Lx);
    for (let s = 0; s < this.S; s++) prof[s % Lx] += Math.min(this.cnt[s], 1e9);
    for (let x = 0; x < Lx; x++) prof[x] /= A;
    return prof;
  }
  labProfile() {       // частка вузлів стовпця x, зайнятих міченими атомами
    const Lx = this.Lx, A = this.Ly * this.Lz, prof = new Float64Array(Lx);
    for (let p = 0; p < this.N; p++) if (this.lab[p]) prof[this.pos[p] % Lx]++;
    for (let x = 0; x < Lx; x++) prof[x] /= A;
    return prof;
  }
  histX(maxAbs) {      // гістограма зміщень Δx
    const h = new Float64Array(2 * maxAbs + 1);
    let out = 0;
    for (let p = 0; p < this.N; p++) { const v = this.dx[p]; if (v >= -maxAbs && v <= maxAbs) h[v + maxAbs]++; else out++; }
    return { h, out };
  }
}

/* ============================================================
   ТЕОРІЯ
   ============================================================ */
/* Точний кореляційний фактор вакансійного механізму (одна вакансія) */
const F0 = { 1: 0, 2: 1 / (Math.PI - 1), 3: 0.65311 };
/* Структурний фактор β наближення першого порядку (Pigeon et al. 2017):
   f(c) = 1 − 2c / [2c + (2 − c) β]; при c → 1 дає f0 = β/(2 + β). */
const BETA = { 1: 0, 2: 2 / (Math.PI - 2), 3: 3.7655 };
function fApprox(c, d) { const b = BETA[d]; return b === 0 ? (c > 0 ? 0 : 1) : 1 - 2 * c / (2 * c + (2 - c) * b); }

/* Розподіл Δx для незалежного блукача: різниця двох пуассонів зі
   спільним середнім μ = νt (розподіл Скеллама) = e^{−2μ} I_n(2μ). */
/* e^{−2μ} I_n(2μ) = Σ_k Pois(k+n; μ)·Pois(k; μ). Доданки мають гострий максимум біля k(k+n) = μ²,
   тож сумуємо лише в околі ±(12√μ + 40) навколо нього, а не від k = 0. Значення для поточного μ
   кешуються: гістограма й таблиця перевірок у тому самому кадрі беруть їх з кешу. */
let _skMu = -1; const _skMemo = new Map();
function skellam(n, mu) {
  if (mu <= 0) return n === 0 ? 1 : 0;
  n = Math.abs(n);
  if (mu !== _skMu) { _skMu = mu; _skMemo.clear(); }
  let v = _skMemo.get(n);
  if (v === undefined) { v = skellamSum(n, mu); _skMemo.set(n, v); }
  return v;
}
function skellamSum(n, mu) {
  const lmu = Math.log(mu), kc = (-n + Math.sqrt(n * n + 4 * mu * mu)) / 2, w = Math.ceil(12 * Math.sqrt(mu) + 40);
  const kLo = Math.max(0, Math.floor(kc - w)), kHi = Math.ceil(kc + w);
  const lgam = lgammaTable(kHi + n + 2);
  let s = 0;
  for (let k = kLo; k <= kHi; k++) s += Math.exp(-2 * mu + (2 * k + n) * lmu - lgam[k + n] - lgam[k]);
  return s;
}
let _lg = [0];
function lgammaTable(m) {      // _lg[k] = ln k!
  while (_lg.length <= m) { const k = _lg.length; _lg.push(_lg[k - 1] + Math.log(k)); }
  return _lg;
}

/* Точний середній профіль c(x,t) для сходинки на дискретному відрізку
   з відбивними стінками: dc_i/dt = ν (c_{i+1} + c_{i−1} − 2c_i).
   Для SEP і для незалежних блукачів це рівняння ТОЧНЕ для середнього.
   Розв'язок — розклад за косинусами (власні вектори Неймана). */
function exactStep(Lx, c0, nu, t) {
  // c0 — масив початкового профілю довжини Lx
  const out = new Float64Array(Lx);
  for (let k = 0; k < Lx; k++) {
    let a = 0;
    for (let i = 0; i < Lx; i++) a += c0[i] * Math.cos(Math.PI * k * (i + 0.5) / Lx);
    a *= (k === 0 ? 1 : 2) / Lx;
    const lam = 2 * nu * (1 - Math.cos(Math.PI * k / Lx));
    const e = a * Math.exp(-lam * t);
    if (Math.abs(e) < 1e-16) continue;
    for (let i = 0; i < Lx; i++) out[i] += e * Math.cos(Math.PI * k * (i + 0.5) / Lx);
  }
  return out;
}
/* Швидкий спектральний розв'язок для сходинки. Коефіцієнти a_k
   початкового профілю (косинусне перетворення DCT-II) рахуються один раз
   через ШПФ (алгоритм Блюстейна для довільної довжини), далі:
     • Q(t) — за замкненою формулою, O(L) на момент часу;
     • профіль у вибраних вузлах — лише моди, що ще не згасли;
     • повний профіль — оберненим перетворенням через ШПФ.
   Результат той самий, що й exactStep (до ~1e−12), але для L = 40 000
   замість секунд на виклик — мілісекунди. */
function _fft2(re, im, inv) {             // радикс-2, довжина — степінь двійки
  const n = re.length;
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1; for (; j & bit; bit >>= 1) j ^= bit; j ^= bit;
    if (i < j) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; }
  }
  for (let len = 2; len <= n; len <<= 1) {
    const ang = (inv ? 2 : -2) * Math.PI / len, wr = Math.cos(ang), wi = Math.sin(ang), h = len >> 1;
    for (let i = 0; i < n; i += len) {
      let cr = 1, ci = 0;
      for (let k = 0; k < h; k++) {
        const a = i + k, b = a + h, xr = re[b] * cr - im[b] * ci, xi = re[b] * ci + im[b] * cr;
        re[b] = re[a] - xr; im[b] = im[a] - xi; re[a] += xr; im[a] += xi;
        const t = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = t;
      }
    }
  }
}
function _dft(xr, xi, sign) {             // X_k = Σ x_n e^{sign·2πi nk/M}, довільна M (Блюстейн)
  const M = xr.length; let P = 1; while (P < 2 * M - 1) P <<= 1;
  const cr = new Float64Array(M), ci = new Float64Array(M);
  for (let n = 0; n < M; n++) { const a = sign * Math.PI * ((n * n) % (2 * M)) / M; cr[n] = Math.cos(a); ci[n] = Math.sin(a); }
  const ar = new Float64Array(P), ai = new Float64Array(P), br = new Float64Array(P), bi = new Float64Array(P);
  for (let n = 0; n < M; n++) { ar[n] = xr[n] * cr[n] - xi[n] * ci[n]; ai[n] = xr[n] * ci[n] + xi[n] * cr[n]; }
  br[0] = cr[0]; bi[0] = -ci[0];
  for (let n = 1; n < M; n++) { br[n] = br[P - n] = cr[n]; bi[n] = bi[P - n] = -ci[n]; }
  _fft2(ar, ai, false); _fft2(br, bi, false);
  for (let k = 0; k < P; k++) { const r = ar[k] * br[k] - ai[k] * bi[k]; ai[k] = ar[k] * bi[k] + ai[k] * br[k]; ar[k] = r; }
  _fft2(ar, ai, true);
  const Xr = new Float64Array(M), Xi = new Float64Array(M);
  for (let k = 0; k < M; k++) { const r = ar[k] / P, i = ai[k] / P; Xr[k] = r * cr[k] - i * ci[k]; Xi[k] = r * ci[k] + i * cr[k]; }
  return [Xr, Xi];
}
class StepSpectrum {
  constructor(c0) {
    const L = c0.length; this.L = L;
    const zr = new Float64Array(2 * L), zi = new Float64Array(2 * L);
    for (let i = 0; i < L; i++) zr[i] = c0[i];
    const [Xr, Xi] = _dft(zr, zi, -1);
    this.a = new Float64Array(L); this.lamU = new Float64Array(L); this.g = new Float64Array(L);
    for (let k = 0; k < L; k++) {
      const ph = -Math.PI * k / (2 * L);                       // Σ c0_i cos(πk(i+½)/L) = Re[e^{−iπk/2L} X_k]
      this.a[k] = (Xr[k] * Math.cos(ph) - Xi[k] * Math.sin(ph)) * (k === 0 ? 1 : 2) / L;
      this.lamU[k] = 2 * (1 - Math.cos(Math.PI * k / L));      // λ_k / ν
      this.g[k] = k === 0 ? L / 2 : -Math.sin(Math.PI * k / 2) / (2 * Math.sin(Math.PI * k / (2 * L)));
    }
  }
  modes(nu, t) {                          // скільки мод ще помітні (решта < 1e−17)
    const a = this.a, lu = this.lamU; let K = this.L;
    while (K > 1 && Math.abs(a[K - 1]) * Math.exp(-lu[K - 1] * nu * t) < 1e-17 * this.L) K--;
    return K;
  }
  Q(nu, t) {                              // Σ_{i ≥ L/2} (c_i(t) − c_i(0)), зі знаком
    let q = 0; const a = this.a, lu = this.lamU, g = this.g;
    for (let k = 1; k < this.L; k++) q += a[k] * g[k] * Math.expm1(-lu[k] * nu * t);
    return q;
  }
  at(nu, t, idx) {                        // профіль у вузлах idx
    const K = this.modes(nu, t), L = this.L, out = new Float64Array(idx.length);
    const e = new Float64Array(K); for (let k = 0; k < K; k++) e[k] = this.a[k] * Math.exp(-this.lamU[k] * nu * t);
    for (let j = 0; j < idx.length; j++) {
      const th = Math.PI * (idx[j] + 0.5) / L, c1 = 2 * Math.cos(th);
      let s = e[0], cm = 1, cc = Math.cos(th);              // рекурентно cos(kθ)
      for (let k = 1; k < K; k++) { s += e[k] * cc; const cn = c1 * cc - cm; cm = cc; cc = cn; }
      out[j] = s;
    }
    return out;
  }
  full(nu, t) {                           // весь профіль
    const L = this.L, K = this.modes(nu, t);
    if (K * L < 4e6) { const idx = new Int32Array(L); for (let i = 0; i < L; i++) idx[i] = i; return this.at(nu, t, idx); }
    const zr = new Float64Array(2 * L), zi = new Float64Array(2 * L);
    for (let k = 0; k < K; k++) { const b = this.a[k] * Math.exp(-this.lamU[k] * nu * t), ph = Math.PI * k / (2 * L); zr[k] = b * Math.cos(ph); zi[k] = b * Math.sin(ph); }
    const [Xr] = _dft(zr, zi, 1), out = new Float64Array(L);
    for (let i = 0; i < L; i++) out[i] = Xr[i];
    return out;
  }
}
/* Те саме на кільці (періодичні межі): власні значення 2ν(1 − cos 2πk/L) */
function exactRing(Lx, c0, nu, t) {
  const out = new Float64Array(Lx);
  let mean = 0; for (let i = 0; i < Lx; i++) mean += c0[i]; mean /= Lx;
  out.fill(mean);
  for (let k = 1; k <= Lx / 2; k++) {
    let a = 0, b = 0;
    for (let i = 0; i < Lx; i++) { const ph = 2 * Math.PI * k * i / Lx; a += c0[i] * Math.cos(ph); b += c0[i] * Math.sin(ph); }
    const w = (k === Lx / 2 ? 1 : 2) / Lx, e = Math.exp(-2 * nu * (1 - Math.cos(2 * Math.PI * k / Lx)) * t) * w;
    if (Math.abs(e * (Math.abs(a) + Math.abs(b))) < 1e-14) continue;
    for (let i = 0; i < Lx; i++) { const ph = 2 * Math.PI * k * i / Lx; out[i] += e * (a * Math.cos(ph) + b * Math.sin(ph)); }
  }
  return out;
}
/* Хімічний коефіцієнт дифузії з профілю. Підганяємо точний розв'язок
   дискретного рівняння c^exact(D) (з реальним початковим профілем c0)
   до виміряного профілю. Два проходи: (1) звичайні найменші квадрати —
   без зміщення від ваг; (2) ваги з МОДЕЛІ при знайденому D,
   σ_i² = c(1 − c)/A для виключення або c/A для вільних блукачів.
   Похибка — з кривизни χ²: σ_D² = 2 / χ''(D). Ваги з самих даних
   брати не можна: точки з випадково заниженою c отримали б завеликі
   ваги й систематично тягнули б D донизу. */
function fitDchem(prof, c0, A, excl, t, D0, spec) {
  const Lx = prof.length;
  spec = spec || new StepSpectrum(c0);
  const ref = spec.full(D0, t);
  // лише околиця межі (±8 дифузійних довжин): там уся інформація про D̃;
  // далеко від межі профіль змінюється тільки через згасання шуму початкового заповнення
  const win = 8 * Math.sqrt(2 * D0 * t) + 8;
  const use = []; for (let i = 0; i < Lx; i++) if (Math.abs(i + 0.5 - Lx / 2) <= win && Math.abs(ref[i] - c0[i]) > 1e-3) use.push(i);
  if (use.length < 4) return null;
  const golden = f => {
    let lo = Math.log(D0 / 5), hi = Math.log(D0 * 5);
    const gr = (Math.sqrt(5) - 1) / 2;
    let a = hi - gr * (hi - lo), b = lo + gr * (hi - lo), fa = f(Math.exp(a)), fb = f(Math.exp(b));
    for (let it = 0; it < 26; it++) {
      if (fa < fb) { hi = b; b = a; fb = fa; a = hi - gr * (hi - lo); fa = f(Math.exp(a)); }
      else { lo = a; a = b; fa = fb; b = lo + gr * (hi - lo); fb = f(Math.exp(b)); }
    }
    return Math.exp((lo + hi) / 2);
  };
  const ev = D => spec.at(D, t, use);
  const D1 = golden(D => { const e = ev(D); let s = 0; for (let j = 0; j < use.length; j++) s += (prof[use[j]] - e[j]) ** 2; return s; });
  const em = ev(D1), w = new Float64Array(use.length);
  for (let j = 0; j < use.length; j++) { const c = Math.min(Math.max(em[j], 0.5 / A), 1 - 0.5 / A); w[j] = A / (excl ? c * (1 - c) : c); }
  const chi = D => { const e = ev(D); let s = 0; for (let j = 0; j < use.length; j++) s += (prof[use[j]] - e[j]) ** 2 * w[j]; return s; };
  const D = golden(chi), h = D * 0.03;
  const c2 = (chi(D + h) - 2 * chi(D) + chi(D - h)) / (h * h);
  return { D, err: c2 > 0 ? Math.sqrt(2 / c2) : NaN, chi2: chi(D) / Math.max(use.length - 1, 1), n: use.length };
}
function erfc(x) {               // Numerical Recipes, відносна похибка < 1.2e-7
  const z = Math.abs(x), t = 1 / (1 + 0.5 * z);
  const r = t * Math.exp(-z * z - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (0.09678418 +
    t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))));
  return x >= 0 ? r : 2 - r;
}
/* Одноканальна дифузія (d = 1, виключення): для t ≫ 1/ν
   ⟨x²⟩ = (1 − c)/c · √(4 D0 t / π)   (Арратіа 1983, a = 1) */
function singleFile(c, D0, t) { return (1 - c) / c * Math.sqrt(4 * D0 * t / Math.PI); }

if (false) module.exports = { StepSpectrum, LatticeGas, seedRNG, rnd, F0, BETA, fApprox, skellam, exactStep, exactRing, fitDchem, erfc, singleFile };

/* ============================================================
   buildCustomDropdown — спільний для всіх моделей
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
  function setTrigger() { const opt = options.find(o => o.value === currentValue); if (opt) currentLabel.textContent = opt.label; }
  function markActive() { items.forEach(el => el.classList.toggle('active', el.dataset.value === currentValue)); }
  options.forEach(opt => {
    const item = document.createElement('div');
    item.className = 'cs-option';
    item.dataset.value = opt.value;
    item.textContent = opt.label;
    item.addEventListener('mouseenter', () => { showTip(opt); items.forEach(el => el.classList.remove('hovered')); item.classList.add('hovered'); });
    item.addEventListener('click', () => { currentValue = opt.value; setTrigger(); markActive(); closePanel(); if (onChange) onChange(opt.value); });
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
      if (pr.right > window.innerWidth - 12) panel.style.left = Math.max(12, window.innerWidth - pr.width - 12) + 'px';
      if (pr.bottom > window.innerHeight - 12) panel.style.top = Math.max(12, rect.top - pr.height - 4) + 'px';
    });
  }
  function openPanel() {
    if (isDisabled) return;
    document.querySelectorAll('.custom-select.open').forEach(el => { if (el !== root) { el.classList.remove('open'); el.querySelector('.cs-panel').hidden = true; } });
    panel.hidden = false; root.classList.add('open'); positionPanel();
    const opt = options.find(o => o.value === currentValue);
    if (opt) showTip(opt);
  }
  function closePanel() { panel.hidden = true; root.classList.remove('open'); items.forEach(el => el.classList.remove('hovered')); }
  trigger.addEventListener('click', () => panel.hidden ? openPanel() : closePanel());
  document.addEventListener('click', e => { if (!root.contains(e.target) && !panel.contains(e.target)) closePanel(); });
  document.addEventListener('keydown', e => { if (e.key === 'Escape' && !panel.hidden) closePanel(); });
  window.addEventListener('scroll', () => { if (!panel.hidden) positionPanel(); }, { passive: true });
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
    setDisabled(flag) { isDisabled = !!flag; root.classList.toggle('cs-disabled', isDisabled); if (isDisabled) closePanel(); }
  };
}

/* ============================================================
   INFO TOOLTIP для повзунків і легенд
   ============================================================ */
const infoTooltipEl = document.createElement('div');
infoTooltipEl.className = 'info-tooltip';
infoTooltipEl.innerHTML = '<div class="it-title"></div><div class="it-desc"></div><div class="it-formula"></div><ul class="it-notes"></ul>';
document.body.appendChild(infoTooltipEl);
infoTooltipEl.addEventListener('mouseenter', () => { clearTimeout(infoHideTimer); });
infoTooltipEl.addEventListener('mouseleave', hideInfoTooltip);
let infoShowTimer = null, infoHideTimer = null;
function showInfoTooltip(targetEl, key, ev) {
  const info = PARAM_INFO[key || targetEl.dataset.info];
  const pt = ev ? { x: ev.clientX, y: ev.clientY } : null;
  if (!info) return;
  clearTimeout(infoHideTimer); clearTimeout(infoShowTimer);
  infoShowTimer = setTimeout(() => {
    if (!pt && !targetEl.isConnected) return;     // елемент уже замінено — не показувати в кутку екрана
    infoTooltipEl.querySelector('.it-title').textContent = info.title;
    infoTooltipEl.querySelector('.it-desc').textContent = info.desc;
    const fEl = infoTooltipEl.querySelector('.it-formula');
    if (info.formula && typeof katex !== 'undefined') {
      fEl.style.display = '';
      try { katex.render(info.formula, fEl, { throwOnError: false, displayMode: true }); } catch (_) { fEl.textContent = info.formula; }
    } else if (info.formula) { fEl.style.display = ''; fEl.textContent = info.formula; }
    else { fEl.style.display = 'none'; fEl.innerHTML = ''; }
    infoTooltipEl.querySelector('.it-notes').innerHTML = (info.notes || []).map(n => `<li>${n}</li>`).join('');
    const margin = 12, gap = pt ? 18 : 8, rect = pt ? { left: pt.x, right: pt.x, top: pt.y, bottom: pt.y, width: 0, height: 0 } : targetEl.getBoundingClientRect();
    infoTooltipEl.style.maxHeight = (window.innerHeight - 2 * margin) + 'px';
    infoTooltipEl.style.left = '0px'; infoTooltipEl.style.top = '0px';
    infoTooltipEl.classList.add('visible');
    let tipR = infoTooltipEl.getBoundingClientRect();
    const spaceBelow = window.innerHeight - rect.bottom - gap - margin, spaceAbove = rect.top - gap - margin;
    const placeBelow = (tipR.height <= spaceBelow) || (spaceBelow >= spaceAbove);
    infoTooltipEl.style.maxHeight = Math.max(140, placeBelow ? spaceBelow : spaceAbove) + 'px';
    tipR = infoTooltipEl.getBoundingClientRect();
    let top = placeBelow ? (rect.bottom + gap) : (rect.top - gap - tipR.height);
    let left = rect.left + rect.width / 2 - tipR.width / 2;
    left = Math.max(margin, Math.min(left, window.innerWidth - margin - tipR.width));
    top = Math.max(margin, Math.min(top, window.innerHeight - margin - tipR.height));
    infoTooltipEl.style.left = left + 'px'; infoTooltipEl.style.top = top + 'px';
  }, 180);
}
function hideInfoTooltip() { clearTimeout(infoShowTimer); infoHideTimer = setTimeout(() => infoTooltipEl.classList.remove('visible'), 80); }
function attachInfoTooltips() {
  document.querySelectorAll('.slider-label .name[data-info], .legend-item[data-info]').forEach(el => {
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
  if (a >= 1e5 || a < 1e-3) { const e = Math.round(Math.log10(a)); return Math.abs(v / 10 ** e - Math.sign(v)) < 1e-9 ? (v < 0 ? '−' : '') + '10' + sup(e) : v.toExponential(0); }
  if (a >= 10) return v.toFixed(0);
  return (a < 0.1 ? v.toPrecision(2) : v.toFixed(2)).replace(/(\.\d*?)0+$/, '$1').replace(/\.$/, '');
}
function sup(e) { return String(e).replace(/-/g, '⁻').replace(/\d/g, d => '⁰¹²³⁴⁵⁶⁷⁸⁹'[d]); }
function axes(P, o) {
  const { ctx, W, H, dpr } = P;
  const pL = (o.pL ?? 54) * dpr, pR = (o.pR ?? 18) * dpr, pT = 14 * dpr, pB = 32 * dpr;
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
  ctx.fillStyle = cssv('--text-dim'); ctx.font = `italic ${11.5 * dpr}px Newsreader,Georgia,serif`;
  ctx.textAlign = 'right'; ctx.textBaseline = 'bottom';
  if (o.xLabel) ctx.fillText(o.xLabel, W - pR, H - 2 * dpr);
  if (o.yLabel) { ctx.save(); ctx.translate(12 * dpr, (H - pB + pT) / 2); ctx.rotate(-Math.PI / 2); ctx.textAlign = 'center'; ctx.textBaseline = 'middle'; ctx.fillText(o.yLabel, 0, 0); ctx.restore(); }
  return { X, Y, pL, pR, pT, pB, iW, iH, W, H, dpr };
}
function decadeTicks(lo, hi) {
  const out = [];
  for (let k = Math.floor(Math.log10(lo)); k <= Math.ceil(Math.log10(hi)); k++) { const v = 10 ** k; if (v >= lo * 0.999 && v <= hi * 1.001) out.push(v); }
  return out.length >= 2 ? out : [lo, hi];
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
function note(P, A, text, color, row = 0) {
  if (window.LAB_EXPORT) return; // службові примітки не йдуть у PNG
  const { ctx, dpr } = P;
  ctx.fillStyle = color || cssv('--text-mute'); ctx.font = `${10.5 * dpr}px Inter,sans-serif`;
  ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText(text, A.pL + 8 * dpr, A.pT + (6 + 15 * row) * dpr);
}

/* ============================================================
   ОБ'ЄМНИЙ ВИГЛЯД 3D-ҐРАТКИ · WebGL2
   Атоми — точкові спрайти з затіненням кулі; «привиди» — напівпрозорі
   атоми без запису глибини; траєкторії — відрізки ліній (розрив на
   періодичній межі); каркас куба; орбітальна камера (перетягування —
   обертання, колесо — масштаб, подвійне клацання — скидання).
   ============================================================ */
const Vol3D = (() => {
  let gl = null, cvs = null, ovl = null, ok = false;
  let progPts, progLin, bufPos, bufCol, bufKind, bufLin, bufLinCol, vao, vaoLin;
  const cam = { yaw: -0.62, pitch: 0.42, dist: 2.35, auto: false, drag: null };
  let onChange = () => {};

  const VS_PTS = `#version 300 es
  in vec3 aPos; in vec4 aCol; in float aKind;
  uniform mat4 uMVP; uniform mat4 uMV; uniform float uScale; uniform vec4 uSize;
  out vec4 vCol; flat out float vKind;
  void main() {
    vec4 mv = uMV * vec4(aPos, 1.0);
    gl_Position = uMVP * vec4(aPos, 1.0);
    float s = aKind < 0.5 ? uSize.x : (aKind < 1.5 ? uSize.y : (aKind < 2.5 ? uSize.z : uSize.w));
    gl_PointSize = max(1.5, s * uScale / max(-mv.z, 0.01));
    vCol = aCol; vKind = aKind;
  }`;
  const FS_PTS = `#version 300 es
  precision mediump float;
  in vec4 vCol; flat in float vKind; out vec4 o;
  void main() {
    vec2 p = gl_PointCoord * 2.0 - 1.0; p.y = -p.y;
    float r2 = dot(p, p);
    if (r2 > 1.0) discard;
    if (vKind > 2.5) {                       // вакансія — кільце
      if (r2 < 0.42) discard;
      o = vec4(vCol.rgb, vCol.a); return;
    }
    float z = sqrt(1.0 - r2);
    vec3 n = vec3(p, z);
    float lam = 0.38 + 0.62 * max(dot(n, normalize(vec3(-0.45, 0.55, 0.75))), 0.0);
    float spec = pow(max(dot(n, normalize(vec3(-0.25, 0.35, 1.0))), 0.0), 28.0) * 0.28;
    float rim = smoothstep(0.86, 1.0, r2) * 0.18;
    o = vec4(vCol.rgb * lam + spec - rim, vCol.a);
  }`;
  const VS_LIN = `#version 300 es
  in vec3 aPos; in vec4 aCol; uniform mat4 uMVP; out vec4 vCol;
  void main() { gl_Position = uMVP * vec4(aPos, 1.0); vCol = aCol; }`;
  const FS_LIN = `#version 300 es
  precision mediump float; in vec4 vCol; out vec4 o; void main() { o = vCol; }`;

  function compile(vs, fs) {
    const mk = (t, s) => { const sh = gl.createShader(t); gl.shaderSource(sh, s); gl.compileShader(sh); if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(sh)); return sh; };
    const p = gl.createProgram(); gl.attachShader(p, mk(gl.VERTEX_SHADER, vs)); gl.attachShader(p, mk(gl.FRAGMENT_SHADER, fs)); gl.linkProgram(p);
    if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
    return p;
  }
  /* --- матриці (стовпцеві, як у WebGL) --- */
  const mul = (a, b) => { const o = new Float32Array(16); for (let c = 0; c < 4; c++) for (let r = 0; r < 4; r++) { let s = 0; for (let k = 0; k < 4; k++) s += a[k * 4 + r] * b[c * 4 + k]; o[c * 4 + r] = s; } return o; };
  const persp = (fy, asp, n, f) => { const t = 1 / Math.tan(fy / 2), o = new Float32Array(16); o[0] = t / asp; o[5] = t; o[10] = (f + n) / (n - f); o[11] = -1; o[14] = 2 * f * n / (n - f); return o; };
  const trans = (x, y, z) => { const o = new Float32Array(16); o[0] = o[5] = o[10] = o[15] = 1; o[12] = x; o[13] = y; o[14] = z; return o; };
  const rotX = a => { const c = Math.cos(a), s = Math.sin(a), o = new Float32Array(16); o[0] = 1; o[5] = c; o[6] = s; o[9] = -s; o[10] = c; o[15] = 1; return o; };
  const rotY = a => { const c = Math.cos(a), s = Math.sin(a), o = new Float32Array(16); o[0] = c; o[2] = -s; o[8] = s; o[10] = c; o[5] = 1; o[15] = 1; return o; };
  const xf = (m, v) => [m[0] * v[0] + m[4] * v[1] + m[8] * v[2] + m[12], m[1] * v[0] + m[5] * v[1] + m[9] * v[2] + m[13], m[2] * v[0] + m[6] * v[1] + m[10] * v[2] + m[14], m[3] * v[0] + m[7] * v[1] + m[11] * v[2] + m[15]];

  function init(glCanvas, overlayCanvas, changed) {
    cvs = glCanvas; ovl = overlayCanvas; onChange = changed || onChange;
    try {
      gl = cvs.getContext('webgl2', { antialias: true, preserveDrawingBuffer: true, premultipliedAlpha: false });
      if (!gl) return (ok = false);
      progPts = compile(VS_PTS, FS_PTS); progLin = compile(VS_LIN, FS_LIN);
      bufPos = gl.createBuffer(); bufCol = gl.createBuffer(); bufKind = gl.createBuffer();
      bufLin = gl.createBuffer(); bufLinCol = gl.createBuffer();
      vao = gl.createVertexArray(); gl.bindVertexArray(vao);
      const bind = (prog, name, buf, n) => { const loc = gl.getAttribLocation(prog, name); gl.bindBuffer(gl.ARRAY_BUFFER, buf); gl.enableVertexAttribArray(loc); gl.vertexAttribPointer(loc, n, gl.FLOAT, false, 0, 0); };
      bind(progPts, 'aPos', bufPos, 3); bind(progPts, 'aCol', bufCol, 4); bind(progPts, 'aKind', bufKind, 1);
      vaoLin = gl.createVertexArray(); gl.bindVertexArray(vaoLin);
      bind(progLin, 'aPos', bufLin, 3); bind(progLin, 'aCol', bufLinCol, 4);
      gl.bindVertexArray(null);
    } catch (e) { console.warn('WebGL2 недоступний:', e.message); return (ok = false); }
    // керування камерою
    cvs.addEventListener('pointerdown', e => { cam.drag = { x: e.clientX, y: e.clientY, yaw: cam.yaw, pitch: cam.pitch }; cvs.setPointerCapture(e.pointerId); cvs.style.cursor = 'grabbing'; });
    cvs.addEventListener('pointermove', e => {
      if (!cam.drag) return;
      cam.yaw = cam.drag.yaw + (e.clientX - cam.drag.x) * 0.008;
      cam.pitch = Math.max(-1.45, Math.min(1.45, cam.drag.pitch + (e.clientY - cam.drag.y) * 0.008));
      onChange();
    });
    const end = e => { cam.drag = null; cvs.style.cursor = 'grab'; };
    cvs.addEventListener('pointerup', end); cvs.addEventListener('pointercancel', end);
    cvs.addEventListener('wheel', e => { e.preventDefault(); cam.dist = Math.max(1.1, Math.min(6, cam.dist * Math.exp(e.deltaY * 0.0012))); onChange(); }, { passive: false });
    cvs.addEventListener('dblclick', () => { cam.yaw = -0.62; cam.pitch = 0.42; cam.dist = 2.35; onChange(); });
    cvs.style.cursor = 'grab'; cvs.style.touchAction = 'none';
    return (ok = true);
  }
  function hexA(h, a) { const n = parseInt(h.slice(1), 16); return [((n >> 16) & 255) / 255, ((n >> 8) & 255) / 255, (n & 255) / 255, a]; }

  /* o: { show:'A'|'B'|'both'|'ghost', cA, cB, trail:[...], vac, bg, showTrails, step } */
  function draw(s, o) {
    if (!ok) return;
    const dpr = window.devicePixelRatio || 1;
    const W = Math.round(cvs.offsetWidth * dpr), H = Math.round(cvs.offsetHeight * dpr);
    if (cvs.width !== W || cvs.height !== H) { cvs.width = W; cvs.height = H; }
    if (ovl.width !== W || ovl.height !== H) { ovl.width = W; ovl.height = H; }
    const Lx = s.Lx, Ly = s.Ly, Lz = s.Lz, Lm = Math.max(Lx, Ly, Lz);
    // модель: центр куба в нулі, масштаб 1/L; z ґратки → вгору на екрані
    const sc = 1 / Lm;
    const toW = (x, y, z) => [(x + 0.5 - Lx / 2) * sc, (z + 0.5 - Lz / 2) * sc, (y + 0.5 - Ly / 2) * sc];
    const fov = 0.62, P = persp(fov, W / H, 0.05, 50);
    const MV = mul(trans(0, 0, -cam.dist), mul(rotX(cam.pitch), rotY(cam.yaw)));
    const MVP = mul(P, MV);
    const uScale = H / (2 * Math.tan(fov / 2));

    // --- атоми ---
    const N = s.N, pos = new Float32Array(N * 3), col = new Float32Array(N * 4), kind = new Float32Array(N);
    const show = o.show;
    const cA = hexA(o.cA, 1), cB = hexA(o.cB, 1);
    const ghostA = hexA(o.cA, 0.12), ghostB = hexA(o.cB, 0.2);
    const solidIdx = [], ghostIdx = [];
    const isTr = new Map(s.tracers.map((t, i) => [t.p, i]));
    const free = s.mode === 'free';
    for (let p = 0; p < N; p++) {
      const si = s.pos[p], x = si % Lx, r = (si - x) / Lx, y = r % Ly, z = (r - y) / Ly;
      let w = toW(x, y, z);
      if (free) { const h = (p * 2654435761) >>> 0; w = [w[0] + ((h & 255) / 255 - 0.5) * 0.35 * sc, w[1] + (((h >> 8) & 255) / 255 - 0.5) * 0.35 * sc, w[2] + (((h >> 16) & 255) / 255 - 0.5) * 0.35 * sc]; }
      pos.set(w, p * 3);
      const lab = s.lab[p];
      let solid = show === 'both' || (show === 'A' && lab) || (show === 'B' && !lab);
      if (isTr.has(p)) { col.set(hexA(o.trail[isTr.get(p) % o.trail.length], 1), p * 4); kind[p] = 2; solidIdx.push(p); continue; }   // мічені — завжди
      col.set(solid ? (lab ? cA : cB) : (lab ? ghostA : ghostB), p * 4);
      kind[p] = solid ? 0 : 1;
      (solid ? solidIdx : ghostIdx).push(p);
    }
    // вакансії
    const vac = s.kind === 'vac' && s.vac ? Array.from(s.vac) : [];
    const nV = vac.length, vPos = new Float32Array(nV * 3), vCol = new Float32Array(nV * 4), vKind = new Float32Array(nV).fill(3);
    vac.forEach((sv, i) => { const x = sv % Lx, r = (sv - x) / Lx, y = r % Ly, z = (r - y) / Ly; vPos.set(toW(x, y, z), i * 3); vCol.set(hexA(o.vac, 1), i * 4); });

    // --- лінії: каркас, межа пари, траєкторії ---
    const L = [], LC = [];
    const seg = (a, b, c) => { L.push(...a, ...b); LC.push(...c, ...c); };
    const h = 0.5;
    const C = [[-h, -h, -h], [h, -h, -h], [h, h, -h], [-h, h, -h], [-h, -h, h], [h, -h, h], [h, h, h], [-h, h, h]].map(v => [v[0] * Lx * sc, v[1] * Lz * sc, v[2] * Ly * sc]);
    const boxC = [0.45, 0.46, 0.5, 0.55];
    [[0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 7], [7, 4], [0, 4], [1, 5], [2, 6], [3, 7]].forEach(([a, b]) => seg(C[a], C[b], boxC));
    if (s.kind === 'step') {
      const xm = 0; const ec = [0.11, 0.11, 0.12, 0.6];
      const q = [[xm, -h * Lz * sc, -h * Ly * sc], [xm, h * Lz * sc, -h * Ly * sc], [xm, h * Lz * sc, h * Ly * sc], [xm, -h * Lz * sc, h * Ly * sc]];
      for (let k = 0; k < 4; k++) seg(q[k], q[(k + 1) % 4], ec);
      const wl = [0.11, 0.11, 0.12, 0.9];
      seg(C[0], C[3], wl); seg(C[4], C[7], wl); seg(C[1], C[2], wl); seg(C[5], C[6], wl);
    }
    const beadP = [], beadC = [];
    const path = (pts, c, nb) => {
      for (let k = 1; k < pts.length; k++) {
        const a = pts[k - 1], b = pts[k];
        if (Math.abs(a[0] - b[0]) > 1 || Math.abs(a[1] - b[1]) > 1 || Math.abs(a[2] - b[2]) > 1) continue;   // обгортання межею
        const wa = toW(a[0], a[1], a[2]), wb = toW(b[0], b[1], b[2]);
        seg(wa, wb, c);
        for (let q = 0; q < nb; q++) { const u = q / nb; beadP.push(wa[0] + (wb[0] - wa[0]) * u, wa[1] + (wb[1] - wa[1]) * u, wa[2] + (wb[2] - wa[2]) * u); beadC.push(...c); }
      }
    };
    if (o.showTrails) {
      s.tracers.forEach((tr, i) => path(tr.pts.length > 900 ? tr.pts.slice(-900) : tr.pts, hexA(o.trail[i % o.trail.length], 0.95), 4));
      if (s.vacTrail) path(s.vacTrail.length > 1500 ? s.vacTrail.slice(-1500) : s.vacTrail, hexA(o.vac, 0.32), 1);
    }

    // --- малювання ---
    const bg = hexA(o.bg, 1);
    gl.viewport(0, 0, W, H);
    gl.clearColor(bg[0], bg[1], bg[2], 1); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL);
    gl.enable(gl.BLEND); gl.blendFuncSeparate(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA, gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
    // лінії
    gl.useProgram(progLin); gl.bindVertexArray(vaoLin);
    gl.uniformMatrix4fv(gl.getUniformLocation(progLin, 'uMVP'), false, MVP);
    gl.bindBuffer(gl.ARRAY_BUFFER, bufLin); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(L), gl.DYNAMIC_DRAW);
    gl.bindBuffer(gl.ARRAY_BUFFER, bufLinCol); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(LC), gl.DYNAMIC_DRAW);
    gl.drawArrays(gl.LINES, 0, L.length / 3);
    // точки: спершу непрозорі (з глибиною), потім привиди (без запису глибини), потім вакансії поверх
    gl.useProgram(progPts); gl.bindVertexArray(vao);
    gl.uniformMatrix4fv(gl.getUniformLocation(progPts, 'uMVP'), false, MVP);
    gl.uniformMatrix4fv(gl.getUniformLocation(progPts, 'uMV'), false, MV);
    gl.uniform1f(gl.getUniformLocation(progPts, 'uScale'), uScale);
    // розміри у світових одиницях: атом, привид, мічений, вакансія
    gl.uniform4f(gl.getUniformLocation(progPts, 'uSize'), 0.62 * sc, 0.42 * sc, 0.95 * sc, 1.25 * sc);
    const upload = (idx) => {
      const n = idx.length, P3 = new Float32Array(n * 3), C4 = new Float32Array(n * 4), K = new Float32Array(n);
      idx.forEach((p, i) => { P3[3 * i] = pos[3 * p]; P3[3 * i + 1] = pos[3 * p + 1]; P3[3 * i + 2] = pos[3 * p + 2]; C4.set(col.subarray(4 * p, 4 * p + 4), 4 * i); K[i] = kind[p]; });
      gl.bindBuffer(gl.ARRAY_BUFFER, bufPos); gl.bufferData(gl.ARRAY_BUFFER, P3, gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufCol); gl.bufferData(gl.ARRAY_BUFFER, C4, gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufKind); gl.bufferData(gl.ARRAY_BUFFER, K, gl.DYNAMIC_DRAW);
      return n;
    };
    gl.depthMask(true); gl.drawArrays(gl.POINTS, 0, upload(solidIdx));
    // намистини траєкторій (kind 4 → розмір uSize.y·0.55 у шейдері нижче через окремий виклик)
    if (beadP.length) {
      gl.uniform4f(gl.getUniformLocation(progPts, 'uSize'), 0.62 * sc, 0.24 * sc, 0.95 * sc, 1.25 * sc);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufPos); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(beadP), gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufCol); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(beadC), gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufKind); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(beadP.length / 3).fill(1), gl.DYNAMIC_DRAW);
      gl.drawArrays(gl.POINTS, 0, beadP.length / 3);
      gl.uniform4f(gl.getUniformLocation(progPts, 'uSize'), 0.62 * sc, 0.42 * sc, 0.95 * sc, 1.25 * sc);
    }
    gl.depthMask(false); gl.drawArrays(gl.POINTS, 0, upload(ghostIdx));
    if (nV) {
      gl.disable(gl.DEPTH_TEST);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufPos); gl.bufferData(gl.ARRAY_BUFFER, vPos, gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufCol); gl.bufferData(gl.ARRAY_BUFFER, vCol, gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufKind); gl.bufferData(gl.ARRAY_BUFFER, vKind, gl.DYNAMIC_DRAW);
      gl.drawArrays(gl.POINTS, 0, nV);
      gl.enable(gl.DEPTH_TEST);
    }
    gl.depthMask(true);

    // --- накладка: підписи осей і підказка ---
    const ctx = ovl.getContext('2d');
    ctx.clearRect(0, 0, W, H);
    const proj = v => { const c = xf(MVP, v); return [(c[0] / c[3] * 0.5 + 0.5) * W, (1 - (c[1] / c[3] * 0.5 + 0.5)) * H, c[3]]; };
    ctx.font = `italic ${13 * dpr}px Newsreader,Georgia,serif`; ctx.fillStyle = '#6e6e73'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    const o0 = C[0];
    const axisEnd = [[C[1], 'x'], [C[4], 'y'], [C[3], 'z']];
    for (const [e, lbl] of axisEnd) { const a = proj(o0), b = proj(e); const dx = b[0] - a[0], dy = b[1] - a[1], l = Math.hypot(dx, dy) || 1; ctx.fillText(lbl, b[0] + dx / l * 14 * dpr, b[1] + dy / l * 14 * dpr); }
    if (s.kind === 'step') { const t = proj([0, h * Lz * sc, -h * Ly * sc]); ctx.font = `${10.5 * dpr}px Inter,sans-serif`; ctx.fillText('x₀', t[0], t[1] - 10 * dpr); }
    if (!window.LAB_EXPORT) {
      ctx.font = `${10.5 * dpr}px Inter,sans-serif`; ctx.textAlign = 'right'; ctx.textBaseline = 'bottom'; ctx.fillStyle = '#86868b';
      const hint = W / dpr > 560 ? 'перетягніть — обертання · колесо — масштаб · подвійне клацання — скинути' : 'перетягніть — обертання';
      ctx.fillText(hint, W - 12 * dpr, H - 8 * dpr);
    }
    return { W, H };
  }
  function spin(dt) { if (cam.auto && !cam.drag) { cam.yaw += dt * 0.18; return true; } return false; }
  function reset() { cam.yaw = -0.62; cam.pitch = 0.42; cam.dist = 2.35; }
  return { init, draw, spin, reset, cam, get ok() { return ok; } };
})();

/* ============================================================
   СТАН, СЦЕНАРІЇ, КЕРУВАННЯ
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = {
  labA: '#0066cc', labB: '#d4902a', free: '#0066cc', empty: '#ffffff', grid: '#e4e6eb',
  sim: '#0066cc', exact: '#1d8348', cont: '#c2410c', ref: '#86868b', approx: '#7c5fb8',
  vac: '#26262b'
};
// кольори мічених атомів — жоден не схожий на синій (ліві) чи охристий (праві)
const TRAIL = ['#1d8348', '#7c3aed', '#db2777', '#0e9f8e', '#dc2626'];
const trSw = () => `<span><span class="sw" style="background:conic-gradient(${TRAIL.map((c, i) => `${c} ${i * 72}deg ${(i + 1) * 72}deg`).join(',')})"></span>мічені (5)</span>`;
const SIZES = { 1: [400, 1000, 2000, 4000, 10000, 20000, 40000], 2: [24, 32, 40, 48, 64, 96, 128, 192], 3: [8, 10, 12, 14, 16, 20, 24] };
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];

/* Сценарії не прив'язані до вимірності: її обирають окремим списком.
   L і t_max задано для кожної вимірності, яку сценарій підтримує. 'auto' — t_max з defaultTmax(). */
const SCENARIOS = [
  { value: 'free', label: 'Вільні блукачі', dims: [1, 2, 3],
    description: 'Частинки не помічають одна одну, на вузлі їх може бути кілька. Кожна стрибає незалежно, тож середній квадрат зміщення зростає строго лінійно: ⟨R²⟩ = 2dD₀t, де D₀ = Γa²/2d. Розподіл зміщень відомий точно для будь-якого t (Скеллам), а з часом стає гаусовим. Це еталон, з яким порівнюється все інше.',
    mech: 'free', start: 'uniform', c: 0.2, L: { 1: 2000, 2: 96, 3: 16 }, tMax: { 1: 2000, 2: 2000, 3: 2000 } },
  { value: 'couple', label: 'Дифузійна пара', dims: [2, 3],
    description: 'Ліворуч густий газ, праворуч розріджений, на вузлі не більше одного атома. Середній профіль c(x,t) розпливається в erfc, а перенесена кількість зростає як √t. Найважливіше: хімічний коефіцієнт дифузії D̃, виміряний з профілю, дорівнює D₀ за будь-якої концентрації, хоча кожен окремий атом через блокування рухається повільніше.',
    mech: 'excl', start: 'step', cL: 0.85, cR: 0.1, L: { 2: 192, 3: 24 }, tMax: { 2: 900, 3: 40 } },
  { value: 'tracer', label: 'Мічені атоми · щільний газ', dims: [2, 3],
    description: 'Однорідний газ з виключенням. Хімічної дифузії тут немає, але атоми перемішуються: ліві «ізотопи» (сині) проникають у праву половину. Мічений атом стрибає рідше, бо сусідній вузол часто зайнятий, і до того ж часто повертається назад у щойно звільнений вузол. Тому D* = (1 − c) f(c) D₀ < D₀ = D̃. У 3D кореляційний фактор ближчий до одиниці: шість сусідів, і атом рідше натрапляє на «свою» щойно залишену вакансію.',
    mech: 'excl', start: 'uniform', c: 0.5, L: { 2: 96, 3: 24 }, tMax: { 2: 2000, 3: 1500 } },
  { value: 'vac', label: 'Вакансійний механізм', dims: [2, 3],
    description: 'Майже повна ґратка з однією вакансією, як у металі. Атом стрибає лише тоді, коли поруч вакансія, і після стрибка вакансія опиняється саме позаду нього, тож наступний стрибок назад дуже ймовірний. Частина стрибків «скасовується»: на квадратній ґратці f₀ = 1/(π − 1) = 0.4669, на простій кубічній — 0.6531 (вакансія частіше тікає в об\'єм і не повертається). У 3D об\'ємний вигляд показує весь куб: вакансія — темне кільце зі шляхом, мічені атоми з траєкторіями.',
    mech: 'vac', nVac: 1, L: { 2: 40, 3: 14 }, tMax: { 2: 'auto', 3: 'auto' } },
  { value: 'single', label: 'Одноканальна дифузія', dims: [1],
    description: 'Лише 1D. Атоми в одновимірному каналі не можуть обігнати одне одного, тож порядок частинок зберігається назавжди. Звичайна дифузія зникає: ⟨x²⟩ росте як √t, а не як t (Арратіа, 1983). На панелі i — просторово-часова діаграма: кожна світова лінія — один атом.',
    mech: 'excl', start: 'uniform', c: 0.5, L: { 1: 40000 }, tMax: { 1: 5000 } },
  { value: 'custom', label: 'Власні параметри',
    description: 'Змінені вручну параметри. Будь-який повзунок чи список, крім сценарію, переводить модель у цей режим.' }
];
const DIM_OPTIONS = [
  { value: '1', label: '1D · ланцюжок', description: 'Ланцюжок вузлів, 2 сусіди. З виключенням атоми не можуть обігнати один одного — одноканальна дифузія, ⟨x²⟩ ∝ √t. Панель i показує просторово-часову діаграму: час іде вниз, кожна лінія — один атом. Межі періодичні (кільце).' },
  { value: '2', label: '2D · квадратна', description: 'Квадратна ґратка L×L, 4 сусіди, періодичні межі. Кореляції сильні: для вакансійного механізму f₀ = 1/(π − 1) = 0.4669. Ґратку видно повністю, кожен вузол — окрема клітинка.' },
  { value: '3', label: '3D · проста кубічна', description: 'Проста кубічна ґратка L³, 6 сусідів, періодичні межі. Кореляції слабші: f₀ = 0.6531. Об\'ємний вигляд показує весь куб і траєкторії мічених атомів; вигляд «Шар» — переріз.' }
];
const START_OPTIONS = [
  { value: 'uniform', label: 'Однорідно', description: 'Частинки розставлені випадково з часткою зайнятих вузлів c, межі періодичні. Атоми, що стартували в лівій половині, позначені синім, у правій — охристим: так видно самодифузію без жодної хімічної дифузії.' },
  { value: 'step', label: 'Сходинка (дифузійна пара)', description: 'Ліворуч від межі частка зайнятих вузлів c_L, праворуч — c_R. Уздовж x стоять непроникні стінки, поперек — періодичні межі. Профіль c(x,t) розпливається, і з нього вимірюється хімічний коефіцієнт D̃. Для механізму «Вакансії в повній ґратці» недоступно.' }
];
const MECHS = [
  { value: 'free', label: 'Вільні блукачі', description: 'Частинки не взаємодіють, на одному вузлі може бути кілька. Кожна виконує незалежне випадкове блукання з частотою спроб Γ.' },
  { value: 'excl', label: 'Виключення (ґратковий газ)', description: 'На вузлі не більше однієї частинки: стрибок на зайнятий вузол відхиляється. Це симетричний процес простого виключення, найпростіша модель дифузії домішок по міжвузлях або атомів по вакансіях.' },
  { value: 'vac', label: 'Вакансії в повній ґратці', description: 'Ґратка заповнена атомами, вільні лише N_v вузлів. Атоми рухаються тільки обмінюючись з вакансіями. Граничний випадок c → 1 газу з виключенням, у якому найсильніше проявляється кореляція стрибків.' }
];

const PARAM_INFO = {
  // ---- підказки до графіків (наведення на полотно графіка або його заголовок) ----
  g_prof_x: { title: 'Профіль концентрації дифузійної пари',
    desc: 'Точки — частка зайнятих вузлів у шарі x, усереднена за всіма вузлами перерізу. Суцільна лінія — точний розв\'язок дискретного рівняння дифузії зі стінками, побудований з реального початкового заповнення; пунктир — розв\'язок Фіка erfc для нескінченного зразка. З цього графіка підгонкою визначається хімічний коефіцієнт D̃.',
    formula: '\\begin{gathered}\\frac{dc_i}{dt}=\\nu\\,(c_{i+1}+c_{i-1}-2c_i)\\\\ \\Rightarrow\\; c(x,t)\\simeq c_R+\\frac{c_L-c_R}{2}\\,\\operatorname{erfc}\\frac{x-x_0}{2\\sqrt{\\tilde D t}}\\end{gathered}',
    notes: ['Рівняння для середньої концентрації лінійне й точне: виключення не змінює потоку, тому D̃ = D₀ = Γa²/2d за будь-якої концентрації.'] },
  g_prof_lam: { title: 'Скейлінг Больцмана',
    desc: 'Ті самі профілі, але по горизонталі — змінна Больцмана λ. Якщо коефіцієнт дифузії не залежить від концентрації, профілі всіх моментів часу лягають на одну криву erfc λ. Розкид точок біля λ = 0 зменшується з часом, бо ширина профілю росте як √t.',
    formula: '\\begin{gathered}c(\\lambda)=c_R+\\frac{c_L-c_R}{2}\\operatorname{erfc}\\lambda,\\\\ \\lambda=\\frac{x-x_0}{2\\sqrt{D_0t}}\\end{gathered}' },
  g_prof_lab: { title: 'Перемішування ізотопів (самодифузія)',
    desc: 'Частка вузлів шару x, зайнятих мітками — атомами, що на початку були ліворуч від x₀. Загальна концентрація всюди однакова, тож хімічної дифузії немає: мітки розходяться лише через самодифузію. Суцільна лінія — розв\'язок рівняння дифузії на кільці з D*, виміряним із ⟨R²⟩ тих самих атомів; пунктир — те, що було б з D₀. Коли √(2D*t) порівнянне з L, мітки перемішуються повністю і профіль стає рівним c/2.',
    formula: '\\begin{gathered}\\frac{\\partial c^*}{\\partial t}=D^*\\frac{\\partial^2 c^*}{\\partial x^2},\\\\ D^*=\\frac{\\langle R^2\\rangle}{2dt}=(1-c)\\,f(c)\\,D_0\\end{gathered}',
    notes: ['Це довгочасове наближення: мічений атом у щільному газі — не незалежний блукач.'] },
  g_prof_lab1d: { title: 'Мітки в одноканальній дифузії',
    desc: 'Частка вузлів, зайнятих мітками, середня по бінах. В одновимірному каналі атоми не можуть обігнати один одного, тому межа ізотопів лишається різкою й лише зсувається разом з усім ланцюжком; пунктир показує, як вона розмилася б зі звичайним D* = (1 − c)D₀.',
    formula: '\\langle x^2\\rangle\\simeq\\frac{1-c}{c}\\sqrt{\\frac{4D_0t}{\\pi}}\\;\\propto\\;\\sqrt t' },
  g_kin_msd: { title: 'Середній квадрат зміщення',
    desc: 'Квадрат зміщення кожного атома від початкового положення (без «загортання» на періодичних межах), усереднений за всіма атомами. Подвійні логарифми: нахил 1 означає нормальну дифузію ⟨R²⟩ ∝ t, а зсув прямої по вертикалі дає коефіцієнт D*. Лінії-порівняння: без виключення (2dD₀t), лише блокування (множник 1 − c) і з кореляцією стрибків (ще множник f).',
    formula: '\\begin{gathered}\\langle R^2\\rangle(t)=\\frac1N\\sum_{p=1}^{N}\\bigl|\\mathbf r_p(t)-\\mathbf r_p(0)\\bigr|^2=2d\\,D^*t,\\\\ D^*=(1-c)\\,f(c)\\,D_0\\end{gathered}' },
  g_kin_msd1d: { title: 'Середній квадрат зміщення в одноканальній дифузії',
    desc: 'У каналі без обгону атом може зміститися лише тоді, коли зміщуються всі його сусіди, тому ⟨x²⟩ росте як √t (нахил ½ у подвійних логарифмах), а не як t. Асимптотика Арратіа досягається, коли атом багато разів «зіткнувся» із сусідами: D₀tc² ≫ 1.',
    formula: '\\begin{gathered}\\langle x^2\\rangle(t)=\\frac1N\\sum_{p}\\bigl(x_p(t)-x_p(0)\\bigr)^2\\\\ \\simeq\\frac{1-c}{c}\\sqrt{\\frac{4D_0t}{\\pi}}\\end{gathered}' },
  g_kin_Q: { title: 'Перенесена через межу кількість',
    desc: 'Скільки речовини (на вузол перерізу) перейшло через початкову межу x₀ праворуч. Для дифузії Q росте як √t — нахил ½ у подвійних логарифмах. Суцільна лінія — точний дискретний розв\'язок зі стінками, пунктир — результат для нескінченного зразка. Для c_L < c_R потік іде справа наліво, і графік показує −Q.',
    formula: '\\begin{gathered}Q(t)=\\sum_{x>x_0}\\bigl[c(x,t)-c(x,0)\\bigr]\\\\ \\simeq (c_L-c_R)\\sqrt{\\frac{\\tilde D t}{\\pi}}\\end{gathered}' },
  g_kin_f: { title: 'Кореляційний фактор',
    desc: 'Дві оцінки кореляційного фактора як функції часу. Перша — відношення реального квадрата зміщення до того, що дали б ⟨n⟩ некорельованих стрибків; друга — через середній косинус кута між послідовними стрибками одного атома. Обидві виходять на точне f₀ лише після десятків стрибків кожного атома.',
    formula: '\\begin{gathered}f(t)=\\frac{\\langle R^2\\rangle}{\\langle n\\rangle a^2},\\\\ f=\\frac{1+\\langle\\cos\\theta\\rangle}{1-\\langle\\cos\\theta\\rangle}\\end{gathered}' },
  g_hist: { title: 'Розподіл зміщень уздовж x',
    desc: 'Гістограма зміщень Δx усіх атомів від початкових положень. Пунктир — гаусіана з тими самими середнім і дисперсією; для вільних блукачів точки — точний розподіл Скеллама. Параметр α₂ вимірює відхилення від гаусового розподілу: для гаусіани він дорівнює нулю.',
    formula: '\\begin{gathered}P(\\Delta x=n)=e^{-2\\nu t}I_{|n|}(2\\nu t),\\\\ \\alpha_2=\\frac{\\mu_4}{3\\sigma^4}-1\\end{gathered}' },

  L: { title: 'L · розмір ґратки', desc: 'Кількість вузлів уздовж кожного напрямку (ґратка L×L у 2D, L³ у 3D, L у 1D). Межі періодичні, крім режиму «Сходинка», де вздовж x стоять непроникні стінки.', notes: ['Більша ґратка — краща статистика, але повільніший розрахунок.'] },
  Gamma: { title: 'Γ · частота спроб стрибка', desc: 'Скільки разів за одиницю часу частинка намагається стрибнути на один з 2d сусідніх вузлів. Одна спроба на кожен конкретний вузол відбувається з частотою ν = Γ/2d.', formula: 'D_0 = \\nu a^2 = \\frac{\\Gamma a^2}{2d}', notes: ['Γ задає лише масштаб часу: усі графіки в одиницях Γt виглядають однаково.', 'У кристалі Γ = z·ω, де z = 2d — кількість сусідніх вузлів, а ω = ν₀·exp(−E_m/kT) — частота стрибка в один конкретний вузол: частота коливань атома, помножена на ймовірність подолати бар\'єр міграції.'] },
  c: { title: 'c · концентрація', desc: 'Частка зайнятих вузлів у однорідному газі. Для вільних блукачів це просто кількість частинок на вузол.', formula: 'D^{*} = (1-c)\\,f(c)\\,D_0', notes: ['При c → 0 мічений атом рухається вільно: f → 1.', 'При c → 1 залишаються поодинокі вакансії: f → f₀.'] },
  cL: { title: 'c_L · концентрація ліворуч', desc: 'Концентрація в лівій половині дифузійної пари на початку.' },
  cR: { title: 'c_R · концентрація праворуч', desc: 'Концентрація в правій половині дифузійної пари на початку.', formula: 'c(x,t) = c_R + \\frac{c_L-c_R}{2}\\,\\mathrm{erfc}\\frac{x-x_0}{2\\sqrt{D t}}' },
  nVac: { title: 'N_v · кількість вакансій', desc: 'Скільки вузлів вільні в майже повній ґратці. Точне значення f₀ стосується однієї вакансії в нескінченній ґратці; кілька вакансій у великій ґратці майже не змінюють результат, бо рідко зустрічаються — але лише поки N_v ≪ S; у малій ґратці з багатьма вакансіями наступний стрибок атома часто робить уже інша вакансія, і f зростає до значення для ґраткового газу.', notes: ['Для збіжності ⟨cos θ⟩ кожен атом має зробити десятки стрибків, тому розрахунок довгий.'] },
  speed: { title: 'Швидкість часу', desc: 'Час іде рівномірно: за кадр додається сталий Δt = t_max/2400, тож за швидкості 1× масштаб досліду t_max проходиться приблизно за 40 с, а атоми стрибають з постійною видимою швидкістю. Швидкість змінює лише показ і доступна й під час розрахунку.', notes: ['У подвійних логарифмах пізні декади займають більшу частину прогону: від t_max/10 до t_max — 90 % часу.'] },
  obs_sim: { title: 'Симуляція', desc: 'Пряме усереднення за всіма частинками ґратки в поточний момент.' },
  obs_exact: { title: 'Точний розв\'язок', desc: 'Середня концентрація в ґратковому газі з виключенням (і для вільних блукачів) точно задовольняє дискретне рівняння дифузії dc_i/dt = ν(c_{i+1} + c_{i−1} − 2c_i) — без наближень. Його розв\'язок із реальним початковим профілем і є ця лінія.' },
  obs_erfc: { title: 'Неперервна межа', desc: 'Розв\'язок другого закону Фіка для сходинки на нескінченній прямій. Відрізняється від точного дискретного лише на перших кількох стрибках.' },
  obs_Dstar: { title: 'Дифузія мічених атомів', desc: 'Розв\'язок рівняння дифузії на кільці з коефіцієнтом D*, який отримано з ⟨R²⟩ тих самих атомів. Для порівняння пунктиром — те, що було б з D₀. Це довгочасове наближення: мічений атом у щільному газі — не незалежний блукач, тож на ранніх часах профіль міток описується ним лише приблизно.' },
  obs_f: { title: 'Кореляційний фактор', desc: 'Дві незалежні оцінки: f = ⟨R²⟩/(⟨n⟩a²) — відношення реального квадрата зміщення до того, що дали б n некорельованих стрибків; і f = (1 + ⟨cos θ⟩)/(1 − ⟨cos θ⟩) через кути між послідовними стрибками. Друга формула точна лише для однієї вакансії в кубічній ґратці (вакансійний механізм): там кореляція між стрибками i та i+k спадає як ⟨cos θ⟩ᵏ. У щільному ґратковому газі багато вакансій і цей зв\'язок порушується, тож (1 + ⟨cos θ⟩)/(1 − ⟨cos θ⟩) дає лише наближену (завищену) оцінку; правильне f — з ⟨R²⟩.', formula: 'f = \\frac{1+\\langle\\cos\\theta\\rangle}{1-\\langle\\cos\\theta\\rangle}' },
  obs_msd: { title: '⟨R²⟩(t)', desc: 'Середній квадрат зміщення від стартового вузла, без урахування періодичних меж (зміщення накопичується).' }
};

const state = {
  scen: 'tracer', d: 2, mech: 'excl', start: 'uniform', c: 0.5, cL: 0.85, cR: 0.1, nVac: 1,
  Lidx: 4, G: 1, speedIdx: 3, tMax: 2000, seed: 20261007,
  sim: null, rec: [], snaps: [], snapTargets: [], c0: null, lab0: null, kymo: null,
  playing: false, done: false, lastFrame: 0, profView: 'x', showTrails: true,
  fit: null, fitT: -1,
  latView: 'vol', volShow: 'both',        // 3D: «Об'єм» (WebGL2) або «Шар»; які атоми суцільні
  paramsLocked: false                      // після «Старт» параметри заблоковані до «Скинути»
};
/* межа осі часу: у режимі без зупинки вона росте разом з t */
/* Розрахунок не зупиняється: t_max — лише масштаб досліду (крок часу, знімки профілю, висота діаграми 1D),
   а вісь часу росте разом з t, щойно t його перейде. */
const tAx = () => state.sim ? Math.max(state.tMax, state.sim.t * 1.25) : state.tMax;
const Lval = () => SIZES[state.d][state.Lidx];

/* ============================================================
   ІНІЦІАЛІЗАЦІЯ РОЗРАХУНКУ
   ============================================================ */
function makeSim(newSeed) {
  if (newSeed) state.seed = (Math.random() * 2 ** 31) | 0;
  if (state.d === 3 && !newSeed) state.volShow = state.mech === 'vac' ? 'ghost' : 'both';
  const L = Lval(), d = state.d;
  const o = { d, Lx: L, Ly: L, Lz: L, Gamma: state.G, seed: state.seed, nTrace: d === 1 ? 0 : 5 };
  if (state.mech === 'vac') Object.assign(o, { mode: 'excl', init: 'vacancy', nVac: state.nVac });
  else if (state.start === 'step') Object.assign(o, { mode: state.mech, init: 'step', cL: state.cL, cR: state.cR });
  else Object.assign(o, { mode: state.mech, init: 'uniform', c: state.c });
  const s = new LatticeGas(); s.init(o);
  s.kind = state.mech === 'vac' ? 'vac' : (state.start === 'step' ? 'step' : 'uniform');
  state.sim = s;
  state.rec = []; state.snaps = [];
  state.c0 = s.profile(); state.lab0 = s.labProfile();
  state.spec = s.kind === 'step' ? new StepSpectrum(state.c0) : null;   // DCT початкового профілю — один раз
  state.snapTargets = state.tMax > 0 ? [0.01, 0.04, 0.15, 0.45, 1].map(q => q * state.tMax) : [];
  state.fit = null; state.fitT = -1; state.qex = null;
  state.wallWarned = false;
  if (d === 1) initKymo();
  record();
  updateNotes(); redraw();
}
function record() {
  const s = state.sim, m = s.msd();
  const cs = s.cosN ? s.cosSum / s.cosN : NaN;
  const r = { t: s.t, r2: m.r2, x1: m.x1, x2: m.x2, x3: m.x3, x4: m.x4, nj: m.nj, cos: cs, succ: s.success };
  if (s.kind === 'step') {
    const p = s.profile(); let Q = 0; const Lx = s.Lx;
    for (let i = Lx / 2; i < Lx; i++) Q += p[i] - state.c0[i];
    r.Q = Q;
  }
  state.rec.push(r);
  if (state.rec.length > 4000) state.rec = state.rec.filter((_, i) => i % 2 === 0 || i === state.rec.length - 1);
}

/* ============================================================
   ТЕОРІЯ ДЛЯ ПОТОЧНОГО НАБОРУ
   ============================================================ */
function theoryF() {          // теоретичний кореляційний фактор (або наближення)
  const s = state.sim;
  if (s.mode === 'free') return { f: 1, exact: true };
  if (s.kind === 'vac') return { f: F0[s.d], exact: true };
  if (s.d === 1) return { f: 0, exact: true };
  return { f: fApprox(s.cMean, s.d), exact: false };
}
function DstarTheory() {
  const s = state.sim, tf = theoryF();
  if (s.mode === 'free') return s.D0;
  if (s.kind === 'vac') return tf.f * (s.Nv / s.S) * s.D0;
  return (1 - s.cMean) * tf.f * s.D0;
}
function msdTheory(t) {
  const s = state.sim;
  if (s.mode === 'free') return 2 * s.d * s.D0 * t;
  if (s.d === 1 && s.kind !== 'vac') return singleFile(s.cMean, s.D0, t);
  return 2 * s.d * DstarTheory() * t;
}

/* ============================================================
   АНІМАЦІЯ
   ============================================================ */
function step(frameDt) {
  const s = state.sim;
  const actors = s.useVac ? s.vac.length : s.N;
  const sp = SPEEDS[state.speedIdx], fr = Math.min(frameDt * 60, 3);
  // час іде рівномірно: за кадр додається t_max/2400, тож за 1× дослід триває ~40 с за будь-якого сценарію
  let dt = sp * state.tMax / 2400 * fr;
  const cap = 420000;
  if (dt * actors * s.Gamma > cap) dt = cap / (actors * s.Gamma);
  // не перестрибувати через моменти знімків профілю
  const nextSnap = state.snapTargets.find(x => x > s.t);
  if (nextSnap !== undefined && s.t + dt > nextSnap) dt = nextSnap - s.t + 1e-9;
  if (s.d === 1 && state.kymo) {
    // 1D: зупиняємося точно в момент кожного рядка просторово-часової діаграми
    const tEnd = s.t + Math.max(dt, 1e-9);
    for (let nt = kymoNextT(), g = 0; nt <= tEnd && g < 2000; nt = kymoNextT(), g++) { if (nt > s.t) s.advance(nt - s.t); pushKymo(); }
    if (tEnd > s.t) s.advance(tEnd - s.t);
  } else s.advance(Math.max(dt, 1e-9));
  for (const q of state.snapTargets) if (q <= s.t && !state.snaps.some(z => z.target === q)) {
    if (s.kind === 'step') state.snaps.push({ target: q, t: s.t, prof: s.profile() });
  }
  record();
  if (s.kind === 'step' && !state.wallWarned && s.t >= tWall(s)) {
    state.wallWarned = true;
    if (window.labToast) labToast($('profTitle'), 'Фронт дійшов до стінок: профіль уже не erfc, але точний розв\'язок зі стінками лишається правильним', 7000);
  }
}
/* Момент, коли фронт дифузійної пари доходить до стінок: розв'язок erfc біля стінки
   відхиляється від початкової концентрації на 2 % від c_L − c_R, тобто erfc(z) = 0.04, z ≈ 1.45. */
function tWall(s) { const z = 1.45, half = s.Lx / 2; return half * half / (4 * s.D0 * z * z); }

function loop(ts) {
  requestAnimationFrame(loop);
  const fdt = state.lastFrame ? Math.min((ts - state.lastFrame) / 1000, 0.1) : 1 / 60;
  state.lastFrame = ts;
  if (!state.sim) return;
  const volOn = state.sim.d === 3 && state.latView === 'vol' && Vol3D.ok && $('page-sim').classList.contains('active');
  if (!state.playing) { if (volOn && Vol3D.spin(fdt)) drawLattice(); return; }
  if (volOn) Vol3D.spin(fdt);
  step(fdt);
  redraw();
}

/* ============================================================
   ПАНЕЛЬ i · ҐРАТКА
   ============================================================ */
const offLat = document.createElement('canvas');
function hexRgb(h) { const n = parseInt(h.slice(1), 16); return [(n >> 16) & 255, (n >> 8) & 255, n & 255]; }
const RGB = { A: hexRgb(COL.labA), B: hexRgb(COL.labB), E: [255, 255, 255], G: hexRgb(COL.grid) };
function drawLattice() {
  const c = $('latCanvas'); resizeCanvas(c);
  const ctx = c.getContext('2d'), dpr = window.devicePixelRatio || 1, W = c.width, H = c.height;
  ctx.fillStyle = cssv('--surface'); ctx.fillRect(0, 0, W, H);
  const s = state.sim; if (!s) return;
  const vol = s.d === 3 && state.latView === 'vol' && Vol3D.ok;
  $('latCanvas').hidden = vol; $('volCanvas').hidden = !vol; $('volOverlay').hidden = !vol; $('volBar').hidden = !vol;
  if (vol) { drawVolume(); return; }
  if (s.d === 1) { drawKymo(ctx, W, H, dpr); return; }
  const Lx = s.Lx, Ly = s.Ly;
  // шар для 3D: де зараз вакансія (вакансійний режим) або z = 0
  let z = 0;
  if (s.d === 3 && s.kind === 'vac' && s.vac && s.vac.length) z = s.xyz(s.vac[0])[2];
  const pad = 22 * dpr;
  let cell = Math.min((W - 2 * pad) / Lx, (H - 2 * pad) / Ly);
  if (cell >= 5 * dpr) cell = Math.floor(cell);        // великі клітинки — цілі пікселі для чіткої сітки
  const gw = cell * Lx, gh = cell * Ly, ox = Math.round((W - gw) / 2), oy = Math.round((H - gh) / 2);
  const z0 = z * Lx * Ly;
  if (cell >= 5 * dpr) {
    // крупні клітинки: окремі прямокутники з проміжками — видно саму ґратку
    ctx.fillStyle = COL.grid; ctx.fillRect(ox, oy, gw, gh);
    const g = Math.max(1, Math.round(cell * 0.12));
    for (let y = 0; y < Ly; y++) for (let x = 0; x < Lx; x++) {
      const si = z0 + y * Lx + x, n = s.cnt[si];
      let col = '#ffffff';
      if (n) {
        if (s.mode === 'free') { col = null; }
        else col = s.lab[s.who[si]] ? COL.labA : COL.labB;
      }
      if (col) { ctx.fillStyle = col; ctx.fillRect(ox + x * cell + g / 2, oy + y * cell + g / 2, cell - g, cell - g); }
      else { ctx.fillStyle = '#ffffff'; ctx.fillRect(ox + x * cell + g / 2, oy + y * cell + g / 2, cell - g, cell - g); }
    }
    if (s.mode === 'free') {
      // вільні блукачі — кружки; кілька на вузлі зміщені
      const seen = new Int32Array(s.S);
      for (let p = 0; p < s.N; p++) {
        const si = s.pos[p]; if (s.d === 3 && Math.floor(si / (Lx * Ly)) !== z) continue;
        const k = seen[si]++, [x, y] = s.xyz(si);
        const off = k === 0 ? [0, 0] : [Math.cos(k * 2.4) * cell * 0.22, Math.sin(k * 2.4) * cell * 0.22];
        dot(ctx, ox + (x + 0.5) * cell + off[0], oy + (y + 0.5) * cell + off[1], cell * 0.3, s.lab[p] ? COL.labA : COL.labB);
      }
    }
  } else {
    // дрібні клітинки — растр
    if (offLat.width !== Lx || offLat.height !== Ly) { offLat.width = Lx; offLat.height = Ly; }
    const octx = offLat.getContext('2d'), img = octx.createImageData(Lx, Ly), dd = img.data;
    for (let y = 0; y < Ly; y++) for (let x = 0; x < Lx; x++) {
      const si = z0 + y * Lx + x, n = s.cnt[si], k = 4 * (y * Lx + x);
      let rgb = RGB.E;
      if (n) {
        if (s.mode === 'free') rgb = n > 1 ? [0, 60, 140] : RGB.A;
        else rgb = s.lab[s.who[si]] ? RGB.A : RGB.B;
      }
      dd[k] = rgb[0]; dd[k + 1] = rgb[1]; dd[k + 2] = rgb[2]; dd[k + 3] = 255;
    }
    if (s.mode === 'free') {      // для вільних — колір за ізотопом найпершої частинки на вузлі
      for (let p = 0; p < s.N; p++) { const si = s.pos[p]; if (Math.floor(si / (Lx * Ly)) !== z) continue; const loc = si - z0, k = 4 * loc; const rgb = s.cnt[si] > 1 ? [0, 60, 140] : (s.lab[p] ? RGB.A : RGB.B); dd[k] = rgb[0]; dd[k + 1] = rgb[1]; dd[k + 2] = rgb[2]; }
    }
    octx.putImageData(img, 0, 0);
    ctx.imageSmoothingEnabled = false;
    ctx.drawImage(offLat, ox, oy, gw, gh);
  }
  // вакансії
  if (s.kind === 'vac' && s.vac) for (const sv of s.vac) {
    const [x, y, zz] = s.xyz(sv); if (zz !== z) continue;
    ctx.strokeStyle = COL.vac; ctx.lineWidth = Math.max(1.5 * dpr, cell * 0.12);
    ctx.beginPath(); ctx.arc(ox + (x + 0.5) * cell, oy + (y + 0.5) * cell, cell * 0.42, 0, Math.PI * 2); ctx.stroke();
  }
  // межа дифузійної пари
  if (s.kind === 'step') {
    ctx.strokeStyle = 'rgba(29,29,31,0.45)'; ctx.setLineDash([5 * dpr, 4 * dpr]); ctx.lineWidth = 1.2 * dpr;
    ctx.beginPath(); ctx.moveTo(ox + gw / 2, oy - 8 * dpr); ctx.lineTo(ox + gw / 2, oy + gh + 8 * dpr); ctx.stroke(); ctx.setLineDash([]);
    ctx.fillStyle = cssv('--text'); ctx.fillRect(ox - 3 * dpr, oy, 3 * dpr, gh); ctx.fillRect(ox + gw, oy, 3 * dpr, gh);
  }
  // мічені атоми видно завжди; галочка «траєкторії» вмикає лише їхні сліди
  if (s.tracers.length) {
    s.tracers.forEach((tr, i) => {
      const col = TRAIL[i % TRAIL.length];
      if (state.showTrails) {
      const pts = tr.pts.length > 700 ? tr.pts.slice(-700) : tr.pts;
      // у 3D траєкторія — проекція на площину xy, тому тонша й прозоріша
      ctx.strokeStyle = col; ctx.lineWidth = s.d === 3 ? Math.max(1.2 * dpr, cell * 0.07) : Math.max(1.6 * dpr, cell * 0.16); ctx.lineJoin = 'round'; ctx.lineCap = 'round';
      ctx.globalAlpha = s.d === 3 ? 0.55 : 0.9;
      ctx.beginPath(); let started = false;
      for (let k = 0; k < pts.length; k++) {
        const [x, y, zz] = pts[k];
        const px = ox + (x + 0.5) * cell, py = oy + (y + 0.5) * cell;
        const jumpWrap = k > 0 && (Math.abs(x - pts[k - 1][0]) > 1 || Math.abs(y - pts[k - 1][1]) > 1);
        if (!started || jumpWrap) { ctx.moveTo(px, py); started = true; } else ctx.lineTo(px, py);
      }
      ctx.stroke(); ctx.globalAlpha = 1;
      }
      const [x, y, zz] = s.xyz(s.pos[tr.p]);
      const r = Math.max(5.5 * dpr, cell * 0.5);   // не менше 5.5 px, щоб їх було видно навіть на 192×192
      if (s.d === 3 && zz !== z) dot(ctx, ox + (x + 0.5) * cell, oy + (y + 0.5) * cell, r * 0.8, '#ffffff', col, 2 * dpr);   // атом в іншому шарі — порожнистий
      else dot(ctx, ox + (x + 0.5) * cell, oy + (y + 0.5) * cell, r, col, "#ffffff", 2 * dpr);
    });
  }
  // підписи
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
  let cap = `t = ${fmtT(s.t)} · Γt = ${fmtT(s.t * s.Gamma)} · ⟨n⟩ = ${fmtN(state.rec.length ? state.rec[state.rec.length - 1].nj : 0)} стрибків на атом`;
  if (!window.LAB_EXPORT) ctx.fillText(cap, ox, oy - 6 * dpr);
  $('latSub').textContent = s.d === 3 ? `· шар z = ${z} з ${s.Lz}${s.kind === 'vac' ? ', у якому зараз вакансія' : ''} · траєкторії — проекції на xy` : '· квадратна ґратка';
  const sizeLbl = `${Lx}×${Ly}${s.d === 3 ? '×' + s.Lz : ''} вузлів`;
  if (!window.LAB_EXPORT && s.kind !== 'step' && s.d !== 3 && ctx.measureText(cap).width + ctx.measureText(sizeLbl).width + 16 * dpr < gw) {
    ctx.textAlign = 'right';
    ctx.fillText(sizeLbl, ox + gw, oy - 6 * dpr);
  }
}

/* 3D: об'єм — рендер на WebGL2 (vol3d.js) + підпис зверху */
function drawVolume() {
  const s = state.sim;
  Vol3D.draw(s, { show: state.volShow, cA: COL.labA, cB: COL.labB, trail: TRAIL, vac: COL.vac, bg: cssv('--surface') || '#f5f5f7', showTrails: state.showTrails });
  const ovl = $('volOverlay'), ctx = ovl.getContext('2d'), dpr = window.devicePixelRatio || 1;
  ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.fillStyle = cssv('--text-mute'); ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  const nj = state.rec.length ? state.rec[state.rec.length - 1].nj : 0;
  const full = `t = ${fmtT(s.t)} · Γt = ${fmtT(s.t * s.Gamma)} · ⟨n⟩ = ${fmtN(nj)} стрибків на атом · ${s.Lx}³ вузлів, ${s.N} атомів`;
  if (!window.LAB_EXPORT) ctx.fillText(ctx.measureText(full).width < ovl.width - 28 * dpr ? full : `t = ${fmtT(s.t)} · ⟨n⟩ = ${fmtN(nj)}`, 14 * dpr, 12 * dpr);
  const names = { A: 'сині (стартували ліворуч) — суцільні, охристі — напівпрозорі', B: 'охристі (стартували праворуч) — суцільні, сині — напівпрозорі', both: 'усі атоми суцільні — видно лише поверхню куба; мічені всередині сховані, їх показує «лише мічені»', ghost: s.kind === 'vac' ? 'усі атоми напівпрозорі — видно вакансію й мічені атоми всередині' : 'усі атоми напівпрозорі — видно мічені атоми та їхні траєкторії' };
  $('volNote').textContent = names[state.volShow];
  $('latSub').textContent = `· об'єм простої кубічної ґратки · ${state.showTrails ? 'сліди мічених атомів — справжні просторові' : 'сліди вимкнені'}`;
}

/* 1D: просторово-часова діаграма (кімограф).
   Вікно з 300 вузлів навколо початкової межі «ізотопів» x = L/2: видно, що
   сині й охристі атоми ніколи не змішуються. Рядки відповідають
   рівномірно розставленим моментам від 0 до t_max — уся історія. */
function initKymo() {
  const s = state.sim, Wv = Math.min(s.Lx, 300), H = 360;
  const x0 = Math.max(0, Math.min(s.Lx - Wv, Math.round(s.Lx / 2 - Wv / 2)));
  const dtRow = state.tMax / (H - 1);      // час іде вниз рівномірно: увесь дослід займає всю висоту
  const targets = []; for (let k = 0; k < H; k++) targets.push(k * dtRow);
  state.kymo = { Wv, H, x0, rows: [], times: [], targets, dtRow };
  // мічені: по одному атому біля чверті, половини й трьох чвертей вікна
  const tags = [];
  for (const f of [0.22, 0.5, 0.78]) { let x = x0 + Math.round(f * Wv); while (x < x0 + Wv && s.who[x] < 0) x++; if (x < x0 + Wv) tags.push(s.who[x]); }
  state.kymo.tags = tags;
  pushKymo();
}
function kymoRow() {
  const s = state.sim, k = state.kymo, row = new Uint8Array(k.Wv);
  if (s.mode === 'free') {
    // вільні блукачі: масив who для них не ведеться (на вузлі може бути кілька частинок),
    // тож рядок будуємо за поточними позиціями; 8 — кілька частинок на одному вузлі
    for (let p = 0; p < s.N; p++) { const x = s.pos[p] - k.x0; if (x >= 0 && x < k.Wv) row[x] = row[x] ? 8 : (s.lab[p] ? 1 : 2); }
  } else for (let x = 0; x < k.Wv; x++) { const p = s.who[k.x0 + x]; row[x] = p < 0 ? 0 : (s.lab[p] ? 1 : 2); }
  k.tags.forEach((p, i) => { const x = s.pos[p] - k.x0; if (x >= 0 && x < k.Wv) row[x] = 3 + i; });
  return row;
}
/* Момент наступного рядка: до заповнення — заздалегідь задані моменти, далі — крок dtRow від останнього. */
function kymoNextT() {
  const k = state.kymo;
  return (!k.scrolled && k.rows.length < k.H) ? k.targets[k.rows.length] : k.times[k.times.length - 1] + k.dtRow;
}
/* Додає рядок лише тоді, коли розрахунок дійшов до його моменту; step() зупиняється точно в ці моменти,
   тож кожен рядок — окремий справжній стан, а не копія попереднього. */
function pushKymo() {
  const s = state.sim, k = state.kymo;
  if (s.t + 1e-9 * Math.max(1, s.t) < kymoNextT()) return;
  k.rows.push(kymoRow()); k.times.push(s.t);
  if (k.rows.length > k.H) { k.rows.shift(); k.times.shift(); k.scrolled = true; }
}
function drawKymo(ctx, W, H, dpr) {
  const k = state.kymo; if (!k) return;
  const padL = 70 * dpr, padR = 20 * dpr, padT = 26 * dpr, padB = 26 * dpr;
  const gw = W - padL - padR, gh = H - padT - padB;
  if (offLat.width !== k.Wv || offLat.height !== k.H) { offLat.width = k.Wv; offLat.height = k.H; }
  const octx = offLat.getContext('2d'), img = octx.createImageData(k.Wv, k.H), d = img.data;
  const pal = [[255, 255, 255], RGB.A, RGB.B, ...TRAIL.map(hexRgb), [0, 60, 140]];   // 3…7 — мічені, 8 — кілька частинок на вузлі
  for (let r = 0; r < k.H; r++) {
    const row = k.rows[r];
    for (let x = 0; x < k.Wv; x++) { const q = 4 * (r * k.Wv + x), c = row ? pal[row[x]] : [236, 237, 241]; d[q] = c[0]; d[q + 1] = c[1]; d[q + 2] = c[2]; d[q + 3] = 255; }
  }
  octx.putImageData(img, 0, 0);
  ctx.imageSmoothingEnabled = false;
  const ox = padL, oy = padT;
  ctx.drawImage(offLat, ox, oy, gw, gh);
  ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 1 * dpr; ctx.strokeRect(ox, oy, gw, gh);
  // вісь часу
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${10.5 * dpr}px Inter,sans-serif`; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
  const G = state.sim.Gamma;
  if (!k.scrolled) {        // рівномірні мітки за наперед заданими моментами
    for (const f of [0, 0.25, 0.5, 0.75, 1]) {
      const r = Math.round(f * (k.H - 1)), y = oy + (r + 0.5) * gh / k.H;
      ctx.fillText(r === 0 ? '0' : 'Γt = ' + fmtT(k.targets[r] * G), ox - 6 * dpr, y);
      ctx.strokeStyle = 'rgba(0,0,0,0.12)'; ctx.beginPath(); ctx.moveTo(ox - 3 * dpr, y); ctx.lineTo(ox, y); ctx.stroke();
    }
  } else {                  // прокрутка: мітки за фактичними моментами рядків
    const n = k.times.length;
    for (const f of [0, 0.25, 0.5, 0.75, 1]) { const r = Math.min(n - 1, Math.round(f * (n - 1))); if (r < 0) continue; ctx.fillText('Γt = ' + fmtT(k.times[r] * G), ox - 6 * dpr, oy + (r + 0.5) * gh / k.H); }
  }
  // початкова межа ізотопів
  const xm = ox + (state.sim.Lx / 2 - k.x0) * gw / k.Wv;
  ctx.strokeStyle = 'rgba(29,29,31,0.35)'; ctx.setLineDash([4 * dpr, 4 * dpr]); ctx.beginPath(); ctx.moveTo(xm, oy - 6 * dpr); ctx.lineTo(xm, oy + gh + 6 * dpr); ctx.stroke(); ctx.setLineDash([]);
  ctx.textAlign = 'left'; ctx.textBaseline = 'bottom'; ctx.fillStyle = cssv('--text-mute');
  const tl = !k.scrolled ? 'час іде вниз рівномірно' : 'час іде вниз рівномірно, діаграма прокручується';
  if (!window.LAB_EXPORT) ctx.fillText(`вузли ${k.x0}–${k.x0 + k.Wv - 1} із ${state.sim.Lx} навколо межі ізотопів · ${tl}`, ox, oy - 6 * dpr);
  ctx.textBaseline = 'top'; ctx.textAlign = 'right';
  ctx.fillText('x →', ox + gw, oy + gh + 6 * dpr);
}

/* ============================================================
   ПАНЕЛЬ iv · ПРОФІЛЬ
   ============================================================ */
function legendHTML(items) {
  return items.map(it => `<span class="legend-item"${it.info ? ` data-info="${it.info}"` : ''}><span class="legend-swatch" style="${it.dot ? `width:8px;height:8px;border-radius:50%;background:${it.color};` : it.dash ? `background:transparent;border-top:2px ${it.dash} ${it.color};height:0;` : `background:${it.color};`}"></span>${it.text}</span>`).join('');
}
function drawProfile() {
  const s = state.sim, P = beginPlot($('profGraph')), { ctx, dpr } = P;
  const Lx = s.Lx;
  const xs = [...Array(Lx).keys()].map(i => i - Lx / 2 + 0.5);
  if (s.kind === 'step') {
    setGraphInfo('prof', state.profView === 'x' ? 'g_prof_x' : 'g_prof_lam');
    setTitle('profTitle', state.profView === 'x' ? 'профіль концентрації · c(x)' : 'скейлінг Больцмана · c від λ = x/2√(D₀t)');
    if (state.profView === 'x') {
      const p = s.profile();
      if (!state.exC || state.exC.t !== s.t || state.exC.spec !== state.spec) state.exC = { t: s.t, spec: state.spec, ex: state.spec.full(s.nu, s.t) };
      const ex = state.exC.ex;
      const A = axes(P, { xMin: xs[0] - 0.5, xMax: xs[Lx - 1] + 0.5, yMin: -0.02, yMax: 1.02, xLabel: 'x − x₀ (вузли)', yLabel: 'c', yTicks: [0, 0.25, 0.5, 0.75, 1] });
      clip(P, A);
      // початкова сходинка
      line(ctx, xs, Array.from(state.c0), A.X, A.Y, COL.ref, 1 * dpr, [2 * dpr, 3 * dpr]);
      const dc = state.cL - state.cR, sq = 2 * Math.sqrt(s.D0 * Math.max(s.t, 1e-9));
      const er = xs.map(x => state.cR + dc / 2 * erfc(x / sq));
      line(ctx, xs, er, A.X, A.Y, COL.cont, 1.6 * dpr, [6 * dpr, 4 * dpr]);
      line(ctx, xs, Array.from(ex), A.X, A.Y, COL.exact, 2 * dpr);
      if (Lx <= 2000) for (let i = 0; i < Lx; i++) dot(ctx, A.X(xs[i]), A.Y(p[i]), 1.9 * dpr, 'rgba(0,102,204,0.78)');
      else {                                   // довгий 1D-канал: точки — середні по блоках вузлів (та сама точна лінія видно під ними)
        const w = Math.ceil(Lx / 1000);
        for (let b0 = 0; b0 < Lx; b0 += w) { let m = 0, k = 0; for (let i = b0; i < Math.min(b0 + w, Lx); i++) { m += p[i]; k++; } dot(ctx, A.X(xs[b0] + (k - 1) / 2), A.Y(m / k), 1.9 * dpr, 'rgba(0,102,204,0.78)'); }
      }
      ctx.restore();
      if (Lx > 2000) note(P, A, `точки — середні по ${Math.ceil(Lx / 1000)} сусідніх вузлах`, cssv('--text-mute'), 1);
      note(P, A, `усереднено за ${s.Ly * s.Lz} вузлами поперек · шум одного стовпця ≈ ${(Math.sqrt(0.25 / (s.Ly * s.Lz))).toFixed(3)}`);
      setHTML('profLegend', legendHTML([
        { color: COL.sim, dot: true, text: 'симуляція', info: 'obs_sim' },
        { color: COL.exact, text: 'точний дискретний розв\'язок', info: 'obs_exact' },
        { color: COL.cont, dash: 'dashed', text: 'erfc (закон Фіка)', info: 'obs_erfc' },
        { color: COL.ref, dash: 'dotted', text: 'початок' }]));
    } else {
      const lam = 2.6;
      const A = axes(P, { xMin: -lam, xMax: lam, yMin: -0.02, yMax: 1.02, xLabel: 'λ = (x − x₀) / 2√(D₀t)', yLabel: 'c', yTicks: [0, 0.25, 0.5, 0.75, 1] });
      clip(P, A);
      const dc = state.cL - state.cR, lx = [], ly = [];
      for (let q = 0; q <= 200; q++) { const L = -lam + 2 * lam * q / 200; lx.push(L); ly.push(state.cR + dc / 2 * erfc(L)); }
      line(ctx, lx, ly, A.X, A.Y, COL.cont, 2 * dpr, [6 * dpr, 4 * dpr]);
      const snaps = state.snaps.slice();
      const shades = ['#9ec5ee', '#5d9fe0', '#2f7fd6', '#0a5fb5', '#06396d'];
      const all = snaps.concat(s.t > (snaps.length ? snaps[snaps.length - 1].t * 1.05 : 0) ? [{ t: s.t, prof: s.profile(), now: true }] : []);
      all.forEach((sn, k) => {
        const sq = 2 * Math.sqrt(s.D0 * sn.t);
        for (let i = 0; i < Lx; i++) { const L = xs[i] / sq; if (Math.abs(L) < lam) dot(ctx, A.X(L), A.Y(sn.prof[i]), (sn.now ? 2.3 : 1.8) * dpr, sn.now ? 'rgba(194,65,12,0.85)' : shades[k % shades.length]); }
      });
      ctx.restore();
      note(P, A, `${all.length} моментів часу лягають на одну криву: профіль залежить лише від x/√t`);
      setHTML('profLegend', legendHTML([
        ...state.snaps.map((sn, k) => ({ color: shades[k % shades.length], dot: true, text: 't = ' + fmtT(sn.t) })),
        { color: '#c2410c', dot: true, text: 'зараз' },
        { color: COL.cont, dash: 'dashed', text: 'erfc λ', info: 'obs_erfc' }]));
    }
    return;
  }
  // однорідний газ: профіль «ізотопу», що стартував ліворуч
  setGraphInfo('prof', s.d === 1 && s.mode === 'excl' ? 'g_prof_lab1d' : 'g_prof_lab');
  setTitle('profTitle', 'перемішування ізотопів · c<sub>*</sub>(x)');
  const lp = s.labProfile(), c = s.cMean;
  const rec = state.rec[state.rec.length - 1];
  const DsMeas = s.t > 0 ? rec.r2 / (2 * s.d * s.t) : 0;
  // у 1D кільце величезне — показуємо околицю межі x₀ = 0
  const win = s.d === 1 ? Math.min(Lx / 2, Math.max(40, Math.ceil(5 * Math.sqrt(Math.max(rec.x2, 1)) + 10 * Math.sqrt(s.D0 * Math.max(s.t, 1)) ** 0.5))) : Lx / 2;
  const A = axes(P, { xMin: -win, xMax: win, yMin: -0.02 * c, yMax: s.d === 1 ? 1.1 : Math.min(1.05, c * 1.3 + 0.02), xLabel: s.d === 1 ? 'x − x₀ (вузли)' : 'x − x₀ (вузли, кільце)', yLabel: 'c* — мічені атоми' });
  clip(P, A);
  // для великих кілець (1D) точний розв'язок O(L²) задорогий — біля межі x₀ = 0 він збігається з erfc
  const ring = Lx <= 1024 ? (D => Array.from(exactRing(Lx, state.lab0, D, s.t)))
    : (D => xs.map(x => Math.abs(x) > win * 1.2 ? NaN : c / 2 * erfc(x / (2 * Math.sqrt(Math.max(D * s.t, 1e-12))))));
  if (!(s.d === 1 && s.kind === 'uniform' && s.mode === 'excl')) {
    line(ctx, xs, ring(s.D0), A.X, A.Y, COL.ref, 1.3 * dpr, [5 * dpr, 4 * dpr]);
    line(ctx, xs, ring(DsMeas), A.X, A.Y, COL.exact, 2 * dpr);
  } else line(ctx, xs, ring(s.D0 * (1 - c)), A.X, A.Y, COL.ref, 1.3 * dpr, [5 * dpr, 4 * dpr]);
  // у 1D зайняття окремого вузла — 0 або 1, тому усереднюємо по бінах
  const span = 2 * win, step = s.d === 1 ? Math.max(4, Math.ceil(span / 50)) : (span > 300 ? Math.ceil(span / 300) : 1);
  const i0 = Math.max(0, Math.floor(Lx / 2 - win)), i1 = Math.min(Lx, Math.ceil(Lx / 2 + win));
  for (let i = i0; i < i1; i += step) {
    let v = 0, n = 0; for (let j = i; j < Math.min(i + step, i1); j++) { v += lp[j]; n++; }
    dot(ctx, A.X(xs[i] + (n - 1) / 2), A.Y(v / n), (s.d === 1 ? 2.4 : 1.9) * dpr, 'rgba(0,102,204,0.78)');
  }
  ctx.restore();
  if (s.d === 1 && s.mode === 'excl') {
    setHTML('profLegend', legendHTML([{ color: COL.sim, dot: true, text: 'мічені атоми, середнє по бінах' }, { color: COL.ref, dash: 'dashed', text: 'якби D* = (1 − c)D₀' }]) +
      '<span class="legend-item" style="flex-basis:100%;">Атоми не обганяють один одного: межа ізотопів лишається різкою й лише зсувається разом з ланцюжком.</span>');
  } else {
    note(P, A, `D* = ⟨R²⟩/2dt = ${fmtN(DsMeas)} · D₀ = ${fmtN(s.D0)} · D*/D₀ = ${fmtN(DsMeas / s.D0)}`);
    setHTML('profLegend', legendHTML([
      { color: COL.sim, dot: true, text: 'мічені атоми (сині на панелі i)', info: 'obs_sim' },
      { color: COL.exact, text: 'наближення: дифузія з виміряним D*', info: 'obs_Dstar' },
      { color: COL.ref, dash: 'dashed', text: 'з D₀ — без блокування й кореляцій', info: 'obs_Dstar' }]));
  }
}

/* ============================================================
   ПАНЕЛЬ v · КІНЕТИКА
   ============================================================ */
function drawKin() {
  const s = state.sim, P = beginPlot($('kinGraph')), { ctx, dpr } = P;
  const R = state.rec.filter(r => r.t > 0);
  let tMin = Math.max(Math.min(R.length ? R[0].t : 1, 0.05 / s.Gamma), 1e-6);
  if (s.kind === 'vac') { const r1 = R.find(r => r.nj >= 0.5); tMin = r1 ? r1.t : (s.N / Math.max(s.Nv, 1)) * 0.3 / s.Gamma; }
  const tMax = Math.max(tAx(), tMin * 10);
  if (s.kind === 'step') {
    const dc = state.cL - state.cR, sg = dc < 0 ? -1 : 1;     // для зворотної пари показуємо −Q > 0
    setGraphInfo('kin', 'g_kin_Q');
    setTitle('kinTitle', sg > 0 ? 'перенесена кількість · Q(t) = Σ<sub>x&gt;x₀</sub>[c − c<sub>R</sub>]'
      : 'перенесена кількість · −Q(t): речовина тече справа наліво (c<sub>L</sub> &lt; c<sub>R</sub>)');
    const T = qTable(), ts = T.ts, qe = T.qs.map(q => sg * q), qc = ts.map(t => Math.abs(dc) * Math.sqrt(s.D0 * t / Math.PI));
    const vals = qe.concat(R.map(r => sg * r.Q)).filter(v => v > 0);
    const yMin = vals.length ? Math.max(Math.min(...vals) * 0.6, 1e-4) : 1e-3, yMax = vals.length ? Math.max(...vals) * 1.6 : 1;
    const A = axes(P, { xMin: tMin, xMax: tMax, yMin, yMax, logX: true, logY: true, xLabel: 't', yLabel: sg > 0 ? 'Q' : '−Q' });
    clip(P, A);
    if (Math.abs(dc) > 0) line(ctx, ts, qc, A.X, A.Y, COL.cont, 1.6 * dpr, [6 * dpr, 4 * dpr]);
    line(ctx, ts, qe, A.X, A.Y, COL.exact, 2 * dpr);
    for (const r of R) if (sg * r.Q > 0) dot(ctx, A.X(r.t), A.Y(sg * r.Q), 1.8 * dpr, 'rgba(0,102,204,0.75)');
    vline(ctx, A, Math.max(s.t, tMin), cssv('--text'), [3 * dpr, 3 * dpr], 0.3);
    ctx.restore();
    note(P, A, noGradient() ? 'замалий контраст c_L − c_R: Q — переважно релаксація флуктуацій, а не хімічна дифузія' : 'Q ∝ √t: нахил ½ у подвійних логарифмах — ознака дифузії');
    setHTML('kinLegend', legendHTML([
      { color: COL.sim, dot: true, text: 'симуляція' }, { color: COL.exact, text: 'точний дискретний', info: 'obs_exact' },
      { color: COL.cont, dash: 'dashed', text: 'Δc·√(D₀t/π)', info: 'obs_erfc' }]));
    return;
  }
  if (s.kind === 'vac') {
    setGraphInfo('kin', 'g_kin_f');
    setTitle('kinTitle', 'збіжність кореляційного фактора · f(t)');
    const f0 = F0[s.d];
    const A = axes(P, { xMin: tMin, xMax: tMax, yMin: 0, yMax: 1.3, logX: true, xLabel: 't', yLabel: 'f', yTicks: [0, 0.25, 0.5, 0.75, 1] });
    clip(P, A);
    hline(ctx, A, f0, COL.exact, [6 * dpr, 4 * dpr], 0.9);
    hline(ctx, A, 1, COL.ref, [2 * dpr, 3 * dpr], 0.7);
    line(ctx, R.map(r => r.t), R.map(r => r.nj > 0.5 ? r.r2 / r.nj : NaN), A.X, A.Y, COL.sim, 2 * dpr);
    line(ctx, R.map(r => r.t), R.map(r => Number.isFinite(r.cos) && r.nj > 0.5 ? (1 + r.cos) / (1 - r.cos) : NaN), A.X, A.Y, COL.approx, 2 * dpr);
    ctx.restore();
    note(P, A, `точне f₀ = ${f0.toFixed(4)}${s.d === 2 ? ' = 1/(π − 1)' : ''}`);
    note(P, A, 'рання оцінка через cos θ занижена: спершу встигають лише швидкі повернення назад', null, 1);
    setHTML('kinLegend', legendHTML([
      { color: COL.sim, text: 'f = ⟨R²⟩/⟨n⟩a²', info: 'obs_f' }, { color: COL.approx, text: 'f = (1 + ⟨cos θ⟩)/(1 − ⟨cos θ⟩)', info: 'obs_f' },
      { color: COL.exact, dash: 'dashed', text: 'точне f₀' }, { color: COL.ref, dash: 'dotted', text: 'f = 1 — некорельовані стрибки' }]));
    return;
  }
  setGraphInfo('kin', s.d === 1 && s.mode === 'excl' ? 'g_kin_msd1d' : 'g_kin_msd');
  setTitle('kinTitle', 'середній квадрат зміщення · ⟨R²⟩(t)');
  const ts = [], th = [], free = [], nocorr = [];
  for (let q = 0; q <= 120; q++) {
    const t = tMin * Math.pow(tMax / tMin, q / 120); ts.push(t);
    th.push(msdTheory(t)); free.push(2 * s.d * s.D0 * t); nocorr.push(2 * s.d * s.D0 * (1 - (s.mode === 'free' ? 0 : s.cMean)) * t);
  }
  const vals = R.map(r => r.r2).concat(free).filter(v => v > 0);
  const yMin = Math.max(Math.min(...vals) * 0.5, 1e-4), yMax = Math.max(...vals) * 2;
  const A = axes(P, { xMin: tMin, xMax: tMax, yMin, yMax, logX: true, logY: true, xLabel: 't', yLabel: '⟨R²⟩' });
  clip(P, A);
  const leg = [{ color: COL.sim, dot: true, text: 'симуляція', info: 'obs_msd' }];
  if (s.mode === 'free') {
    line(ctx, ts, free, A.X, A.Y, COL.exact, 2 * dpr);
    leg.push({ color: COL.exact, text: '2dD₀t — точно' });
  } else {
    line(ctx, ts, free, A.X, A.Y, COL.ref, 1.2 * dpr, [2 * dpr, 3 * dpr]);
    line(ctx, ts, nocorr, A.X, A.Y, COL.cont, 1.4 * dpr, [6 * dpr, 4 * dpr]);
    line(ctx, ts, th, A.X, A.Y, COL.exact, 2 * dpr);
    leg.push({ color: COL.ref, dash: 'dotted', text: '2dD₀t — без виключення' }, { color: COL.cont, dash: 'dashed', text: '2dD₀(1 − c)t — лише блокування' });
    leg.push(s.d === 1 ? { color: COL.exact, text: '(1 − c)/c · √(4D₀t/π) — Арратіа' } : { color: COL.exact, text: '2dD₀(1 − c)f(c)t — з кореляцією' });
  }
  for (const r of R) dot(ctx, A.X(r.t), A.Y(r.r2), 1.8 * dpr, 'rgba(0,102,204,0.75)');
  ctx.restore();
  note(P, A, s.d === 1 && s.mode === 'excl' ? 'нахил ½ замість 1: одноканальна дифузія' : 'нахил 1 у подвійних логарифмах: ⟨R²⟩ ∝ t');
  setHTML('kinLegend', legendHTML(leg));
}

/* ============================================================
   ПАНЕЛЬ vi · РОЗПОДІЛ ЗМІЩЕНЬ
   ============================================================ */
/* підказка до графіка: лише при наведенні на позначення величини в заголовку
   (c*(x), ⟨R²⟩(t), Q(t) …); ключ залежить від режиму */
const GRAPH_EL = { prof: 'profTitle', kin: 'kinTitle' };
function setGraphInfo(which, key) { const el = $(GRAPH_EL[which]); if (el) el.dataset.ginfo = key; }
/* записати HTML лише якщо він змінився: легенди й заголовки перемальовуються щокадру,
   і без цього елемент під курсором замінюється новим — підказка губить свою прив'язку */
function setHTML(id, html) { const el = $(id); if (el && el.dataset.raw !== html) { el.dataset.raw = html; el.innerHTML = html; } }
let gTipFrom = null;
function setTitle(id, html) {          // заголовок графіка; частина після « · » — позначення з підказкою
  const el = $(id); if (!el) return;
  const i = html.indexOf(' · ');
  const h = i < 0 ? html : html.slice(0, i + 3) + '<span class="g-sym">' + html.slice(i + 3) + '</span>';
  if (el.dataset.raw !== h) { if (el.contains(gTipFrom)) { hideInfoTooltip(); gTipFrom = null; } el.dataset.raw = h; el.innerHTML = h; }   // не переписувати щокадру — інакше губиться наведення
}
function initGraphTips() {
  Object.values(GRAPH_EL).forEach(id => {
    const el = $(id); if (!el) return;
    el.addEventListener('mouseover', ev => { const sym = ev.target.closest('.g-sym'); if (sym && el.dataset.ginfo) { gTipFrom = sym; showInfoTooltip(sym, el.dataset.ginfo); } });
    el.addEventListener('mouseout', ev => { if (ev.target.closest('.g-sym') && !(ev.relatedTarget && ev.relatedTarget.closest && ev.relatedTarget.closest('.g-sym'))) hideInfoTooltip(); });
  });
}
function drawHist() {
  const s = state.sim, P = beginPlot($('histGraph')), { ctx, dpr } = P;
  const rec = state.rec[state.rec.length - 1];
  // центральні моменти: у дифузійній парі середнє зміщення ⟨Δx⟩ ≠ 0 (атоми зліва в середньому йдуть праворуч)
  const mu = rec.x1 || 0, v2 = rec.x2 - mu * mu, m4 = rec.x4 - 4 * mu * rec.x3 + 6 * mu * mu * rec.x2 - 3 * mu ** 4;
  const sd = Math.sqrt(Math.max(v2, 0.25));
  const half = Math.max(4, Math.ceil(4.2 * sd));
  const w = Math.max(1, Math.ceil(sd / 6));                    // ширина біна у вузлах
  const H = s.histX(half);
  const nb = Math.ceil((2 * half + 1) / w), bins = new Float64Array(nb), cen = new Float64Array(nb);
  for (let b = 0; b < nb; b++) { let v = 0, cc = 0, k = 0; for (let j = b * w; j < Math.min((b + 1) * w, 2 * half + 1); j++) { v += H.h[j]; cc += j - half; k++; } bins[b] = v / s.N / k; cen[b] = cc / k; }
  const gauss = x => Math.exp(-((x - mu) ** 2) / (2 * v2)) / Math.sqrt(2 * Math.PI * v2);
  const skel = s.mode === 'free' ? (n => skellam(n, s.nu * s.t)) : null;
  let yMax = 0; for (let b = 0; b < nb; b++) yMax = Math.max(yMax, bins[b]); yMax = Math.max(yMax, v2 > 0 ? gauss(mu) : 0) * 1.15 || 1;
  const A = axes(P, { xMin: -half - 0.5, xMax: half + 0.5, yMin: 0, yMax, xLabel: 'Δx (вузли)', yLabel: 'P(Δx)' });
  clip(P, A);
  ctx.fillStyle = 'rgba(0,102,204,0.45)';
  for (let b = 0; b < nb; b++) {
    const x0 = A.X(cen[b] - w / 2), x1 = A.X(cen[b] + w / 2), y = A.Y(bins[b]);
    ctx.fillRect(x0 + 0.5, y, Math.max(1, x1 - x0 - 1), A.Y(0) - y);
  }
  const gx = [], gy = [];
  if (v2 > 0) for (let q = 0; q <= 300; q++) { const x = -half + 2 * half * q / 300; gx.push(x); gy.push(gauss(x)); }
  if (gx.length) line(ctx, gx, gy, A.X, A.Y, COL.cont, 1.6 * dpr, [6 * dpr, 4 * dpr]);
  if (skel) {
    for (let n = -half; n <= half; n++) { const v = skel(n); dot(ctx, A.X(n), A.Y(v), Math.max(1.6 * dpr, Math.min(3 * dpr, 300 * dpr / half / 4)), COL.exact); }
  }
  ctx.restore();
  const a2 = v2 > 0 ? m4 / (3 * v2 * v2) - 1 : NaN;
  const meanTxt = Math.abs(mu) > 0.02 * sd ? `⟨Δx⟩ = ${fmtN(mu, 3)} · ` : '';
  note(P, A, s.N === 0 ? 'частинок немає — розподіл не визначений' : `${s.N} частинок · ${meanTxt}σ² = ⟨Δx²⟩ − ⟨Δx⟩² = ${fmtN(v2)} · α₂ = μ₄/3σ⁴ − 1 = ${fmtN(a2)}${H.out ? ` · поза вікном ${H.out}` : ''}`);
  if (s.N === 0) {}
  else if (s.kind === 'step') note(P, A, 'розподіл не гаусів: атоми в густій частині стрибають рідше, ніж у розрідженій, тож це суміш гаусіан різної ширини', cssv('--text-mute'), 1);
  else if (s.mode === 'excl' && s.d === 1) note(P, A, 'гаусів, але вузький: ширина росте як t^¼', cssv('--text-mute'), 1);
  const leg = [{ color: 'rgba(0,102,204,0.45)', text: 'симуляція' }, { color: COL.cont, dash: 'dashed', text: 'гаус з тим самим середнім і дисперсією' }];
  if (skel) leg.push({ color: COL.exact, dot: true, text: 'точно: e^{−2νt} Iₙ(2νt)' });
  setHTML('histLegend', legendHTML(leg));
}

/* ============================================================
   ПАНЕЛЬ iii · СТАТИСТИКА І ТАБЛИЦЯ ПЕРЕВІРОК
   ============================================================ */
function fmtT(v) { return !Number.isFinite(v) ? '—' : v < 1e-2 ? v.toExponential(1) : v < 100 ? (+v.toPrecision(3)).toString() : v < 1e5 ? Math.round(v).toString() : v.toExponential(2); }
function fmtN(v, p = 4) {
  if (!Number.isFinite(v)) return '—';
  const a = Math.abs(v);
  if (a !== 0 && (a < 1e-3 || a >= 1e5)) return v.toExponential(2);
  return (+v.toPrecision(p)).toString();
}
function stat(sym, label, val, cls = '') { return `<div class="stat ${cls}"><div class="label"><span class="sym">${sym}</span>${label}</div><div class="value${String(val).length > 9 ? ' sm' : ''}">${val}</div></div>`; }
/* За замалого контрасту c_L − c_R спрямований перепад тоне в шумі початкового заповнення,
   і підгонка «знайшла» б D̃ з флуктуацій — тоді D̃ надійно не визначається. */
const NO_GRAD = 0.05;
const noGradient = () => Math.abs(state.cL - state.cR) < NO_GRAD;
function maybeFit() {
  const s = state.sim;
  if (s.kind !== 'step' || s.t < 5 / s.Gamma) return;
  if (noGradient()) { state.fit = null; return; }
  if (state.fit && Math.abs(s.t / state.fitT - 1) < (state.playing ? (s.Lx > 4000 ? 0.4 : 0.15) : 1e-9)) return;
  state.fit = fitDchem(s.profile(), state.c0, s.Ly * s.Lz, s.mode === 'excl', s.t, s.D0, state.spec);
  state.fitT = s.t;
}
function updateStats() {
  const s = state.sim, r = state.rec[state.rec.length - 1], d = s.d;
  const html = [];
  html.push(stat('t', 'час', fmtT(s.t), 'accent'));
  html.push(stat('⟨n⟩', 'стрибків на атом', fmtN(r.nj, 4), 'accent'));
  html.push(stat('D', '<sub>0</sub> = Γa²/2d', fmtN(s.D0)));
  html.push(stat('c', s.kind === 'vac' ? 'частка зайнятих' : 'середня концентрація', s.kind === 'vac' ? `1 − ${s.Nv}/${s.S}` : fmtN(s.cMean, 3)));
  if (s.kind === 'step') {
    maybeFit();
    const F = state.fit;
    html.push(stat('D̃', noGradient() ? 'хімічний: замалий контраст' : 'хімічний, з профілю', F ? `${fmtN(F.D, 3)}<span class="err">± ${fmtN(F.err, 2)}</span>` : '—', 'exact'));
    html.push(stat('Q', 'перенесено через межу', fmtN(r.Q, 4)));
    html.push(stat('D̃', '/D₀', F ? fmtN(F.D / s.D0, 3) : '—'));
    html.push(stat('χ²', '/ступінь свободи', F ? fmtN(F.chi2, 3) : '—'));
  } else {
    const Ds = s.t > 0 ? r.r2 / (2 * d * s.t) : NaN;
    html.push(stat('D*(t)', '= ⟨R²⟩/2dt', fmtN(Ds), 'exact'));
    html.push(stat('D*', '/D₀', fmtN(Ds / s.D0, 4)));
    html.push(stat('f', '= ⟨R²⟩/⟨n⟩a²', r.nj > 0 ? fmtN(r.r2 / r.nj, 4) : '—'));
    html.push(stat('⟨cos θ⟩', 'послідовних стрибків', fmtN(r.cos, 4)));
  }
  const acc = s.t > 0 ? s.success / (s.N * s.Gamma * s.t) : NaN;
  html.push(stat('Γ', '<sub>ат</sub>/Γ — частота вдалих стрибків', fmtN(acc, 4)));
  html.push(stat('N', 'частинок · вузлів', `${s.N} · ${s.S}`));
  $('statGrid').innerHTML = html.join('');
}
function zcls(z) { return !Number.isFinite(z) ? 'color:var(--text-mute)' : z < 2 ? 'color:#1d8348' : z < 3.5 ? 'color:#b7791f' : 'color:#c2410c'; }
function updateChecks() {
  const s = state.sim, r = state.rec[state.rec.length - 1], d = s.d, rows = [];
  const add = (q, meas, th, z, note) => rows.push({ q, meas, th, z, note });
  if (!(s.t > 0)) { $('checkBody').innerHTML = '<tr><td colspan="4" class="muted">натисніть «Старт»</td></tr>'; return; }
  const tf = theoryF();
  // частка вдалих спроб: точна (біноміальний розкид)
  if (s.kind === 'uniform') {
    // на спробу АТОМА: у середньому за час t атоми роблять NΓt спроб, хоч алгоритм у щільному газі обирає вакансії
    const p = s.mode === 'free' ? 1 : (s.S - s.N) / Math.max(s.S - 1, 1), nAtt = s.N * s.Gamma * s.t, acc = s.success / Math.max(nAtt, 1);
    // розкид: біноміальний за спробами + флуктуації самої конфігурації (сусідні вузли корельовані в часі)
    const sg = Math.sqrt(Math.max(p, 1e-12) / Math.max(nAtt, 1)) * 1.5 + Math.sqrt(Math.max(p * (1 - p), 1e-12) / s.N) * 0.7 + 1e-12;
    add('частка вдалих спроб', fmtN(acc, 5), fmtN(p, 5), Math.abs(acc - p) / sg,
      s.mode === 'free' ? 'вільний стрибок вдалий завжди' : `(S − N)/(S − 1): імовірність, що випадковий сусід атома порожній, не залежить від кореляцій; у термодинамічній межі це 1 − c (тут різниця ${fmtN(p - (1 - s.cMean), 2)}) · спроби — пуассонівський потік, тому розкид √(p/NΓt)`);
  }
  if (s.kind === 'step') {
    const F = state.fit;
    if (noGradient()) add('D̃ з профілю', '<span class="muted">не визначається</span>', fmtN(s.D0, 3), NaN,
      `замалий контраст концентрацій: |c<sub>L</sub> − c<sub>R</sub>| &lt; ${NO_GRAD}. Перепад є, але він порівнянний з випадковими флуктуаціями початкового заповнення, тож надійно виміряти D̃ з профілю не вдасться`);
    else if (F) add('D̃ з профілю', `${fmtN(F.D, 3)} ± ${fmtN(F.err, 2)}`, fmtN(s.D0, 3), Math.abs(F.D - s.D0) / F.err,
      'точно D₀ за будь-яких c<sub>L</sub>, c<sub>R</sub>: середня концентрація підкоряється лінійному рівнянню дифузії без жодних поправок · ± — орієнтовна оцінка з кривизни χ²: сусідні точки профілю корельовані, тож це не строгий стандартний відхил');
    const Qe = qExactAt(s.t), sQ = Math.sqrt(2 * Math.max(Math.abs(Qe), 1e-6) / (s.Ly * s.Lz) * Math.max(state.cL, state.cR, 0.1)) + 1e-9;
    add('Q(t)', fmtN(r.Q, 4), fmtN(Qe, 4), Math.abs(r.Q - Qe) / sQ, noGradient()
      ? `замалий контраст: Q(t) тут — переважно релаксація випадкових флуктуацій початкового заповнення, а не спрямована хімічна дифузія; точний розв'язок описує й її · очікуваний розкид ≈ ${fmtN(sQ, 2)}`
      : `перенесена через межу кількість · очікуваний розкид ≈ ${fmtN(sQ, 2)}`);
    let m = 0, m0 = 0; const p = s.profile(); for (let i = 0; i < s.Lx; i++) { m += p[i]; m0 += state.c0[i]; }
    add('Σc(x) − Σc₀(x)', fmtN(m - m0, 2), '0', Math.abs(m - m0) / 1e-9, 'частинки зберігаються, стінки непроникні');
    if (F) add('χ²/ступінь свободи', fmtN(F.chi2, 3), '≲ 1', Math.max(0, F.chi2 - 1) / Math.sqrt(2 / F.n) / (d === 1 ? 2 : 1),
      `шум профілю біноміальний · ${F.n} точок · χ² &lt; 1 на ранніх часах нормальне: вузли ще «пам'ятають» початкову конфігурацію, з якої рахується теорія`);
  } else if (s.kind === 'vac') {
    const f0 = F0[d], cth = (f0 - 1) / (f0 + 1);
    // систематика: кілька вакансій (наступний стрибок атома може зробити інша вакансія) і скінченне кільце в 1D
    const sys = d === 1 ? 3 * s.Nv / s.Lx : 0.006 * Math.sqrt(Math.max(s.Nv - 1, 0));
    const sc = Math.sqrt(0.6 / Math.max(s.cosN, 1)) * 2 + sys + (1 - f0) * 2 / Math.max(r.nj, 0.1);
    add('⟨cos θ⟩', fmtN(r.cos, 4), fmtN(cth, 4), Math.abs(r.cos - cth) / sc,
      (d === 2 ? 'точно −(1 − 2/π): після стрибка вакансія стоїть позаду атома, і наступний обмін з ним найімовірніше — назад' : d === 3 ? 'Компаан і Гавен (1956), проста кубічна ґратка' : 'у 1D вакансія може повернутися лише з того самого боку — кожен стрибок скасовується; відхилення від −1 — обхід скінченного кільця')
      + (s.Nv > 1 ? ` · точне значення — для однієї вакансії; при N<sub>v</sub> = ${s.Nv} частину стрибків робить інша вакансія` : ''));
    if (r.nj > 0) {
      const fc = (1 + r.cos) / (1 - r.cos), fm = r.r2 / r.nj;
      add('f = (1 + ⟨cos θ⟩)/(1 − ⟨cos θ⟩)', fmtN(fc, 4), fmtN(f0, 4) + (d === 2 ? ' = 1/(π − 1)' : ''), Math.abs(fc - f0) / (sc * 2 / (1 - cth) ** 2 + (1 - f0) * 6 / Math.max(r.nj, 0.1) + 1e-9), 'формула Компаана–Гавена' + (r.nj < 30 ? ' · рання оцінка занижена, див. панель v' : ''));
      const trans = (1 - f0) * 3 / Math.max(r.nj, 0.1);
      add('f = ⟨R²⟩/⟨n⟩a²', fmtN(fm, 4), fmtN(f0, 4), d === 1 ? fm / (sys + 0.01 + trans) : Math.abs(fm / f0 - 1) / (3 * Math.sqrt(2 / (d * s.N)) + 0.01 + 2 * sys + trans), 'пряма оцінка шумніша: усі зміщення спричинені однією вакансією і тому корельовані');
    }
    add('стрибків на атом', fmtN(r.nj, 3), '≫ 10', r.nj >= 30 ? 0 : 2.5, 'оцінка через cos θ збігається лише після десятків стрибків кожного атома: спершу встигають тільки швидкі повернення назад');
  } else {
    const Ds = r.r2 / (2 * d * s.t), sigR = Math.sqrt(2 / (d * s.N));
    if (s.mode === 'free') {
      add('D*/D₀', fmtN(Ds / s.D0, 4), '1', Math.abs(Ds / s.D0 - 1) / sigR, 'незалежні стрибки: ⟨R²⟩ = Γta² точно');
      add('f = ⟨R²⟩/⟨n⟩a²', fmtN(r.r2 / r.nj, 4), '1', Math.abs(r.r2 / r.nj - 1) / sigR, 'кожен стрибок у випадковому напрямку, кореляцій немає');
      const a2 = (r.x4 - 4 * r.x1 * r.x3 + 6 * r.x1 ** 2 * r.x2 - 3 * r.x1 ** 4) / (3 * (r.x2 - r.x1 ** 2) ** 2) - 1, a2t = 1 / (6 * s.nu * s.t), sa = Math.sqrt(24 / s.N) / 3 * Math.sqrt(1 + 3 * a2t);
      add('α₂ — негаусовість', fmtN(a2, 3), fmtN(a2t, 3), Math.abs(a2 - a2t) / sa, 'для розподілу Скеллама α₂ = 1/(6νt) → 0: центральна гранична теорема в дії');
      let zmax = 0; const H = s.histX(40);
      for (let n = -40; n <= 40; n++) { const q = skellam(n, s.nu * s.t); if (q * s.N < 5) continue; zmax = Math.max(zmax, Math.abs(H.h[n + 40] - q * s.N) / Math.sqrt(q * (1 - q) * s.N)); }
      add('max |z| по бінах гістограми', fmtN(zmax, 3), '≲ 3.5', zmax > 4.2 ? 4 : zmax > 3.6 ? 2.5 : 0, 'відхилення від точного розподілу e<sup>−2νt</sup>I<sub>n</sub>(2νt) в одиницях статистичного шуму біна');
    } else if (d === 1) {
      const th = singleFile(s.cMean, s.D0, s.t), nt = s.nu * s.t;
      // розкид однієї реалізації (з прогонів 8 зерен): ≈ 18 % при L = 10⁴, t = 2·10⁴; масштаб ∝ L^{−1/2} t^{1/4}
      const sgSF = 0.18 * Math.sqrt(1e4 / s.Lx) * Math.pow(Math.max(s.t, 1) / 2e4, 0.25) + 0.02;
      // вихід на асимптотику керує безрозмірний час X = D₀tc² (скільки разів атом «зіткнувся» з сусідами):
      // наші прогони (4 зерна, c = 0.02…0.8) дають ⟨x²⟩/теорія ≈ 0.80 при X = 1, 0.94 при X = 10, 0.98 при X = 100
      const X = s.D0 * s.t * s.cMean * s.cMean, asym = X >= 30;
      add('⟨x²⟩ / теорія', fmtN(r.x2 / th, 4), '1' + (asym ? '' : ' (асимпт.)'), asym ? Math.abs(r.x2 / th - 1) / (sgSF + 0.15 / Math.sqrt(X)) : NaN,
        `Арратіа: ⟨x²⟩ = (1 − c)/c · √(4D₀t/π) — асимптотика нескінченного ланцюжка · D₀tc² = ${fmtN(X, 3)}` +
        (asym ? ' · розкид великий: сусідні атоми рухаються разом' : ' — <b>асимптотичний режим ще не досягнуто</b> (потрібно D₀tc² ≳ 30): атом ще не встиг багато разів зіткнутися із сусідами, тому ⟨x²⟩ менше за асимптотику, і це не помилка'));
      add('f ефективний = ⟨R²⟩/⟨n⟩a²', fmtN(r.r2 / r.nj, 3), '→ 0', 0, 'майже всі стрибки скасовуються: ⟨x²⟩ ∝ √t, а число стрибків ∝ t');
    } else {
      const fm = r.r2 / r.nj, sg = Math.hypot(1.5 * sigR, 0.025) + (1 - tf.f) * 3 / Math.max(r.nj, 1);
      add('f(c) = ⟨R²⟩/⟨n⟩a²', fmtN(fm, 4), fmtN(tf.f, 4) + ' (набл.)', Math.abs(fm / tf.f - 1) / sg,
        `асимптотичне наближення першого порядку f = 1 − 2c/[2c + (2 − c)β], β = ${d === 2 ? '2/(π − 2)' : '3.7655'} (Pigeon та ін., 2017). Воно правильно передає хід f(c). У симуляціях авторів (у досліджених ними режимах з іншими відношеннями частот) наближення систематично перевищувало виміряне f — це чисельне спостереження, а не доведена межа; тут симуляція теж зазвичай лежить трохи нижче, на кілька відсотків, залежно від c, вимірності й тривалості прогону` + (r.nj < 30 ? ` · ще встановлюється: лише ${fmtN(r.nj, 2)} стрибків на атом, кореляції не встигли накопичитися` : ''));
      add('D*/D₀', fmtN(Ds / s.D0, 4), fmtN((1 - s.cMean) * tf.f, 4), Math.abs(Ds / s.D0 / ((1 - s.cMean) * tf.f) - 1) / (sg / tf.f), 'мічений атом: блокування (1 − c) × кореляція f(c)');
      add('D̃/D₀ — хімічна дифузія', '<span class="muted">тут не вимірюється</span>', '1', NaN, 'в однорідному газі градієнта концентрації немає, тож D̃ виміряти нема з чого. Перемкніть «Початок» на «Сходинка» з тим самим c: профіль концентрації розпливається з D₀, а не з D*');
    }
  }
  $('checkBody').innerHTML = rows.map(q => `<tr><td>${q.q}</td><td style="${zcls(q.z)}">${q.meas}</td><td>${q.th}</td><td class="muted">${q.note}</td></tr>`).join('');
  $('checkCaption').textContent = 'Колір — орієнтовний індикатор, а не строгий статистичний тест: відхилення від теорії ділиться на наближену оцінку розкиду однієї реалізації (зелений < 2σ, жовтий < 3.5σ, червоний більше). Кореляції між атомами й між точками профілю в цій оцінці враховано лише приблизно; строгий тест — ансамбль незалежних прогонів (кнопка «Скинути» змінює зерно генератора, воно записується в CSV). Сірий — величина тут не перевіряється або ще не вийшла на асимптотику. Одиниці ґраткові: a = 1, час у тих самих одиницях, що й 1/Γ.';
}
/* точна Q(t) для поточного c0 — за замкненою спектральною формулою, зі знаком
   (для c_L < c_R речовина тече справа наліво і Q < 0) */
function qExactAt(t) { const s = state.sim; return state.spec.Q(s.nu, t); }
function qTable() {        // таблиця для графіка: 161 точка, перераховується лише коли вісь часу росте
  const s = state.sim, tMax = Math.max(state.tMax, tAx()) * 1.01;
  if (!state.qex || state.qex.tMax < tMax) {
    const tMin = 0.02 / s.Gamma, ts = [], qs = [];
    for (let q = 0; q <= 160; q++) { const tt = tMin * Math.pow(tMax / tMin, q / 160); ts.push(tt); qs.push(qExactAt(tt)); }
    state.qex = { ts, qs, tMax };
  }
  return state.qex;
}
function redraw() { if (!state.sim) return; drawLattice(); drawProfile(); drawKin(); drawHist(); updateStats(); updateChecks(); updateProgress(); attachLegendTips(); }
let tipsAttached = new WeakSet();
function attachLegendTips() {
  document.querySelectorAll('.graph-legend .legend-item[data-info]').forEach(el => {
    if (tipsAttached.has(el)) return; tipsAttached.add(el);
    el.addEventListener('mouseenter', () => showInfoTooltip(el)); el.addEventListener('mouseleave', hideInfoTooltip);
  });
}
function updateProgress() {
  const s = state.sim;
  const pct = Math.min(100, 100 * s.t / state.tMax);
  const span = s.t <= state.tMax ? `t = <b>${fmtT(s.t)}</b> з ${fmtT(state.tMax)} · ${pct.toFixed(0)} % масштабу досліду` : `t = <b>${fmtT(s.t)}</b> · за масштабом досліду t<sub>max</sub> = ${fmtT(state.tMax)}, розрахунок триває до «Пауза»`;
  let warn = '';
  if (s.t > state.tMax * 1.0001) warn = '<br><span style="color:#b7791f">' + beyondNote(s) + '</span>';
  $('progressLine').innerHTML = `${span} · <b>${fmtN(s.attempts, 3)}</b> спроб, ${fmtN(s.success, 3)} вдалих стрибків${warn}`;
}
/* що відбувається після рекомендованої межі часу */
function beyondNote(s) {
  if (s.kind === 'step' && s.t < tWall(s)) return `Фронт ще не дійшов до стінок (це станеться біля t ≈ ${fmtT(tWall(s))}): профіль лишається erfc, а Q ∝ √t.`;
  if (s.kind === 'step') return `Фронт дифузії дійшов до стінок: профіль уже не erfc, і Q(t) відходить від √t. Точний дискретний розв'язок зі стінками лишається точним — c(x) вирівнюється до середнього ${fmtN(s.cMean, 3)}, а D̃ далі дорівнює D₀.`;
  if (s.kind === 'vac') return 'Кореляційний фактор уже зійшовся; далі статистика лише уточнюється повільніше, ніж ∝ 1/√t.';
  if (s.d === 1 && s.mode === 'excl') return `Закон √t виведено для нескінченного ланцюжка. На кільці з ${s.Lx} вузлів він ламається, коли збурення обходить кільце (t ≳ L²/D₀ ≈ ${fmtT(s.Lx * s.Lx / s.D0)}); до того ще далеко.`;
  return 'Ізотопи на кільці вже майже перемішались: профіль c*(x) вирівнюється й нового не покаже. ⟨R²⟩ росте лінійно далі — зміщення рахуються без обгортання межами.';
}
function updateNotes() {
  const s = state.sim;
  const lg = [];
  const volOn = s && s.d === 3 && state.latView === 'vol' && Vol3D.ok;
  if (s && s.kind === 'vac' && volOn) lg.push(`<span><span class="sw" style="background:${COL.labA}"></span>атоми зліва</span>`, `<span><span class="sw" style="background:${COL.labB}"></span>справа</span>`, `<span><span class="sw" style="background:transparent;border:2px solid ${COL.vac}"></span>вакансія та її шлях</span>`);
  else if (volOn) lg.push(`<span><span class="sw" style="background:${COL.labA}"></span>стартували ліворуч</span>`, `<span><span class="sw" style="background:${COL.labB}"></span>праворуч</span>`, trSw());
  else if (s && s.kind === 'vac') lg.push(`<span><span class="sw" style="background:${COL.labA}"></span>атоми зліва</span>`, `<span><span class="sw" style="background:${COL.labB}"></span>атоми справа</span>`, `<span><span class="sw" style="background:transparent;border:2px solid ${COL.vac}"></span>вакансія</span>`);
  else if (s && s.d === 1) lg.push(`<span><span class="sw" style="background:${COL.labA}"></span>стартували ліворуч</span>`, `<span><span class="sw" style="background:${COL.labB}"></span>праворуч</span>`, ...(s.mode === 'free' ? ['<span><span class="sw" style="background:rgb(0,60,140)"></span>кілька на вузлі</span>'] : []), trSw());
  else lg.push(`<span><span class="sw" style="background:${COL.labA}"></span>стартували ліворуч</span>`, `<span><span class="sw" style="background:${COL.labB}"></span>праворуч</span>`, `<span><span class="sw" style="background:#fff;border:1px solid #d2d2d7"></span>порожній вузол</span>`);
  if (s && s.tracers && s.tracers.length && !lg.some(x => x.includes('мічені'))) lg.push(trSw());
  setHTML('latLegend', lg.join(''));
  $('latTitle').textContent = s && s.d === 1 ? 'одновимірний канал' : 'ґратка';
  $('latSub').textContent = s ? (s.d === 1 ? '· x(t)' : s.d === 3 ? '· шар простої кубічної ґратки' : '· квадратна ґратка') : '';
  $('showTrails').parentElement.style.display = s && s.d === 1 ? 'none' : '';
  $('profToggle').style.display = s && s.kind === 'step' ? '' : 'none';
  $('latView').hidden = !(s && s.d === 3 && Vol3D.ok);
  document.querySelectorAll('#latView button').forEach(b => b.classList.toggle('active', b.dataset.v === state.latView));
  document.querySelectorAll('#volShow button').forEach(b => b.classList.toggle('active', b.dataset.v === state.volShow));
}

/* ============================================================
   КЕРУВАННЯ
   ============================================================ */
function updateStatusPill() { $('statusPill').classList.toggle('running', state.playing); $('statusLabel').textContent = state.playing ? 'RUN' : 'PAUSE'; }
function syncControls() {
  dimDD && dimDD.setValue(String(state.d));
  startDD && startDD.setValue(state.mech === 'vac' ? 'uniform' : state.start);   // вакансійна ґратка завжди однорідна
  mechDD && mechDD.setValue(state.mech);
  $('L_slider').max = SIZES[state.d].length - 1; $('L_slider').value = state.Lidx;
  { const sz = SIZES[state.d], Ls = $('L_slider'); Ls.dataset.lo = sz[0]; Ls.dataset.hi = sz[sz.length - 1];
    const rr = Ls.parentElement.querySelector('.slider-range'); if (rr) { rr.children[0].textContent = sz[0]; rr.children[1].textContent = sz[sz.length - 1]; } }
  const L = Lval(); $('L_val').textContent = state.d === 1 ? L : state.d === 2 ? `${L}×${L}` : `${L}³`;
  $('G_slider').value = Math.log10(state.G); $('G_val').textContent = state.G.toFixed(2);
  $('c_slider').value = state.c; $('c_val').textContent = state.c.toFixed(2);
  $('cL_slider').value = state.cL; $('cL_val').textContent = state.cL.toFixed(2);
  $('cR_slider').value = state.cR; $('cR_val').textContent = state.cR.toFixed(2);
  $('nv_slider').value = state.nVac; $('nv_val').textContent = state.nVac;
  $('speed_slider').value = state.speedIdx;
  const spv = SPEEDS[state.speedIdx];
  $('speed_val').textContent = spv + '×';
  const vac = state.mech === 'vac', stepM = state.start === 'step' && !vac;
  const on = { c: !vac && !stepM, cL: stepM, cR: stepM, nv: vac };
  for (const [k, v] of Object.entries(on)) { $(k + '_slider').disabled = !v; $('blk_' + k).classList.toggle('off', !v); }
  if (startDD) { startDD.setDisabled(vac); startDD.element.title = vac ? 'Для механізму «Вакансії в повній ґратці» початок завжди однорідний.' : ''; }
  applyLocks();
}
/* Після «Старт» фізичні параметри, сценарій, вимірність, механізм і початковий стан заблоковані,
   щоб дослід не можна було змінити посеред прогону; розблоковує їх лише «Скинути»
   (пауза — ні). Швидкість часу і перемикачі виглядів лишаються доступними. */
const LOCKABLE = ['L', 'G', 'c', 'cL', 'cR', 'nv'];
const LOCK_REASON = 'Змінюється лише до старту. Натисніть «Скинути».';
function applyLocks() {
  if (!state.paramsLocked) return;
  for (const k of LOCKABLE) {
    const sl = $(k + '_slider'), blk = $('blk_' + k);
    if (sl) sl.disabled = true;
    if (blk) { blk.style.opacity = 0.4; blk.classList.add('is-locked'); blk.title = LOCK_REASON; }
  }
  for (const d of [scenDD, dimDD, mechDD, startDD]) if (d) { d.setDisabled(true); d.element.title = LOCK_REASON; }
}
function setParamsLocked(locked) {
  state.paramsLocked = locked;
  if (locked) { applyLocks(); return; }
  for (const k of LOCKABLE) {
    const sl = $(k + '_slider'), blk = $('blk_' + k);
    if (sl) sl.disabled = false;
    if (blk) { blk.style.opacity = ''; blk.classList.remove('is-locked'); blk.title = ''; }
  }
  for (const d of [scenDD, dimDD, mechDD, startDD]) if (d) { d.setDisabled(false); d.element.title = ''; }
  syncControls(); // повертає вимкнення повзунків, що не діють у поточному режимі
}
function defaultTmax() {
  const L = Lval(), d = state.d;
  if (state.mech === 'vac') { const N = Math.pow(L, d) - state.nVac; return +(150 * N / state.nVac / state.G).toPrecision(2); }
  if (state.start === 'step') { const D0 = state.G / (2 * d); return +((L / 2) ** 2 / (10 * D0)).toPrecision(2); }
  if (d === 1) return 5000 / state.G;
  return 2000 / state.G;
}
function toCustom() { if (state.scen !== 'custom') { state.scen = 'custom'; scenDD.setValue('custom'); } state.tMax = defaultTmax(); }
let scenDD, dimDD, mechDD, startDD;
function applyScenario(v) {
  const p = SCENARIOS.find(q => q.value === v);
  state.scen = v; scenDD && scenDD.setValue(v);
  if (p.dims) {
    if (!p.dims.includes(state.d)) state.d = p.dims.includes(2) ? 2 : p.dims[0];   // сценарій у поточній вимірності, якщо можна
    state.mech = p.mech; state.start = p.start || 'uniform';
    if (p.c !== undefined) state.c = p.c;
    if (p.cL !== undefined) { state.cL = p.cL; state.cR = p.cR; }
    if (p.nVac !== undefined) state.nVac = p.nVac;
    state.G = p.G || 1;
    state.Lidx = Math.max(0, SIZES[state.d].indexOf(p.L[state.d]));
    state.tMax = p.tMax[state.d] === 'auto' ? defaultTmax() : p.tMax[state.d];
  }
  state.playing = false; updateStatusPill();
  if (state.d === 3) { state.latView = 'vol'; Vol3D.reset(); }
  syncControls(); makeSim(false);
}
function download(href, name) { const a = document.createElement('a'); a.download = name; a.href = href; a.click(); }
function exportCSV() {
  const s = state.sim;
  const head = [`# Модель 6.1: d=${s.d}, механізм=${state.mech}, старт=${s.kind}, L=${s.Lx}, N=${s.N}, S=${s.S}, Gamma=${s.Gamma}, D0=${s.D0}`,
    s.kind === 'step' ? `# cL=${state.cL}, cR=${state.cR}` : `# c=${s.cMean}`,
    `# seed=${state.seed}, Nv=${s.kind === 'vac' ? s.Nv : 0}, алгоритм: Ґіллеспі (пуассонівські спроби) + генератор sfc32, версія моделі 6.1-r4`,
    '# одиниці ґраткові: a = 1, час у тих самих одиницях, що й 1/Γ; x1..x4 — сирі моменти Δx за всіма атомами'];
  const rows = state.rec.map(r => [r.t, r.r2, r.x1, r.x2, r.x3, r.x4, r.nj, Number.isFinite(r.cos) ? r.cos : '', r.Q ?? ''].join(','));
  const url = URL.createObjectURL(new Blob([head.join('\n') + '\nt,R2,x1,x2,x3,x4,n_jumps,cos_theta,Q\n' + rows.join('\n')], { type: 'text/csv' }));
  download(url, `diffusion_6_1_${state.scen}.csv`); setTimeout(() => URL.revokeObjectURL(url), 1000);
}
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
  $('startBtn').addEventListener('click', () => { state.playing = true; setParamsLocked(true); updateStatusPill(); });
  $('pauseBtn').addEventListener('click', () => { state.playing = false; updateStatusPill(); redraw(); });
  $('resetBtn').addEventListener('click', () => { state.playing = false; setParamsLocked(false); updateStatusPill(); makeSim(true); });
  $('csvBtn').addEventListener('click', exportCSV);
  initGraphTips();
  $('showTrails').addEventListener('change', () => { state.showTrails = $('showTrails').checked; drawLattice(); });
  document.querySelectorAll('#profToggle button').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('#profToggle button').forEach(x => x.classList.toggle('active', x === b)); state.profView = b.dataset.v; drawProfile();
  }));
  $('pngLatBtn').addEventListener('click', () => {
    if ($('volCanvas').hidden) { download(window.labExportShot ? labExportShot($('latCanvas'), redraw) : $('latCanvas').toDataURL(), 'diffusion_lattice.png'); return; }
    window.LAB_EXPORT = true; drawLattice(); // кадр без підказок і статусних рядків
    const a = $('volCanvas'), b = $('volOverlay'), cv = document.createElement('canvas'); cv.width = a.width; cv.height = a.height;
    const cx = cv.getContext('2d'); cx.drawImage(a, 0, 0); cx.drawImage(b, 0, 0);
    window.LAB_EXPORT = false; drawLattice();
    download(window.labCropPNG ? labCropPNG(cv) : cv.toDataURL(), 'diffusion_volume.png');
  });
  document.querySelectorAll('#latView button').forEach(b => b.addEventListener('click', () => { state.latView = b.dataset.v; updateNotes(); drawLattice(); updateNotes(); }));
  document.querySelectorAll('#volShow button').forEach(b => b.addEventListener('click', () => { state.volShow = b.dataset.v; updateNotes(); drawLattice(); }));
  $('volAuto').addEventListener('change', () => { Vol3D.cam.auto = $('volAuto').checked; });
  const pngs = { pngProfBtn: 'profGraph', pngKinBtn: 'kinGraph', pngHistBtn: 'histGraph' };
  for (const [b, c] of Object.entries(pngs)) $(b).addEventListener('click', () => download(window.labExportShot ? labExportShot($(c), redraw) : $(c).toDataURL(), `diffusion_${c}.png`));
  const live = (id, set) => {
    $(id).addEventListener('input', () => { set(+$(id).value); syncControls(); });
    $(id).addEventListener('change', () => { toCustom(); syncControls(); state.playing = false; updateStatusPill(); makeSim(false); });
  };
  live('L_slider', v => { state.Lidx = v; });
  live('G_slider', v => { state.G = +Math.pow(10, v).toPrecision(3); });
  live('c_slider', v => { state.c = v; });
  live('cL_slider', v => { state.cL = v; });
  live('cR_slider', v => { state.cR = v; });
  live('nv_slider', v => { state.nVac = v; });
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; syncControls(); });
  attachInfoTooltips();
  window.addEventListener('resize', () => redraw());
}
function mountDropdowns() {
  scenDD = buildCustomDropdown({ options: SCENARIOS, value: state.scen, onChange: v => { if (v !== 'custom') applyScenario(v); else { state.scen = 'custom'; updateNotes(); } } });
  $('scenMount').appendChild(scenDD.element);
  dimDD = buildCustomDropdown({ options: DIM_OPTIONS, value: String(state.d), onChange: v => {
    const nd = +v; if (nd === state.d) return;
    if (nd === 3) Vol3D.reset();
    if (state.scen !== 'custom') {
      // той самий сценарій у новій вимірності; щільний газ у 1D — це одноканальна дифузія, і навпаки
      const p = SCENARIOS.find(q => q.value === state.scen);
      const target = p.dims.includes(nd) ? state.scen : (nd === 1 && state.scen === 'tracer') ? 'single' : (state.scen === 'single') ? 'tracer' : null;
      if (target) { state.d = nd; applyScenario(target); return; }
    }
    const frac = state.Lidx / (SIZES[state.d].length - 1);
    state.d = nd; state.Lidx = Math.round(frac * (SIZES[nd].length - 1));
    toCustom(); syncControls(); state.playing = false; updateStatusPill(); makeSim(false);
  } });
  $('dimMount').appendChild(dimDD.element);
  mechDD = buildCustomDropdown({ options: MECHS, value: state.mech, onChange: v => { state.mech = v; toCustom(); syncControls(); state.playing = false; updateStatusPill(); makeSim(false); } });
  $('mechMount').appendChild(mechDD.element);
  startDD = buildCustomDropdown({ options: START_OPTIONS, value: state.start, onChange: v => {
    if (state.mech === 'vac' || v === state.start) return;
    state.start = v; toCustom(); syncControls(); state.playing = false; updateStatusPill(); makeSim(false);
  } });
  $('startMount').appendChild(startDD.element);
}

Vol3D.init($('volCanvas'), $('volOverlay'), () => { if (!state.playing) drawLattice(); });
bindUI(); mountDropdowns(); applyScenario('tracer'); setupDocsToc(); requestAnimationFrame(loop);

(function () {
  const btn = document.createElement('button');
  btn.type = 'button'; btn.className = 'to-top'; btn.setAttribute('aria-label', 'Нагору'); btn.innerHTML = '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 19V5"/><path d="M5 12l7-7 7 7"/></svg>';
  document.body.appendChild(btn);
  btn.addEventListener('click', () => window.scrollTo({ top: 0, behavior: 'smooth' }));
  const upd = () => btn.classList.toggle('show', window.scrollY > 700);
  window.addEventListener('scroll', upd, { passive: true }); upd();
})();
