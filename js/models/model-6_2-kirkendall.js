'use strict';
/* ============================================================
   ЯДРО МОДЕЛІ 6.2 · ЕФЕКТ КІРКЕНДАЛА
   Квадратна (d = 2) або проста кубічна (d = 3) ґратка, стала a = 1. Вузли зайняті атомами A, B
   або вакансіями V. Атом сорту i обмінюється з сусідньою вакансією
   з частотою ν_i (на кожну пару «атом – сусідня вакансія»), тож
   «голий» коефіцієнт дифузії без кореляцій D_i⁰ = c_V ν_i a².
   Ґратка складається з рядів r = (y, z) (періодично по y і z), уздовж
   x — непроникні стінки. Стоки й джерела вакансій моделюють
   переповзання крайових дислокацій: поглинута вакансія вилучає вузол
   із ряду, і решта ряду праворуч зсувається на один вузол ліворуч;
   народжена — вставляє вузол. Так ґратка рухається відносно
   лабораторної системи (лівої стінки), і маркери, прив'язані до
   вузлів, зсуваються — це і є ефект Кіркендала.
   Кінетика стоків першого порядку: у кожній площині x надлишок
   вакансій поглинається зі швидкістю k·(n_V − n_V^eq). Ряд для події
   обирається так, щоб довжини рядів не розходилися (поглинання — у
   найдовшому, народження — у найкоротшому): пружна енергія не дає
   сусіднім рядам розійтися на багато вузлів.
   Час стрибків — точний алгоритм Ґіллеспі (пуассонівські спроби); стоки
   обробляються окремо, детерміновано, кожні Δτ = 0.5/ν_max.
   ============================================================ */
let _a = 0x9E3779B9, _b = 0x243F6A88, _c = 0xB7E15162, _d = 1;
function seedRNG(s) { _a = 0x9E3779B9; _b = 0x243F6A88; _c = 0xB7E15162; _d = (s >>> 0) || 1; for (let i = 0; i < 15; i++) rnd(); }
function rnd() {            // sfc32
  const t = (((_a + _b) | 0) + _d) | 0;
  _d = (_d + 1) | 0; _a = _b ^ (_b >>> 9); _b = (_c + (_c << 3)) | 0;
  _c = (_c << 21) | (_c >>> 11); _c = (_c + t) | 0;
  return (t >>> 0) / 4294967296;
}
const F0_SQ = 1 / (Math.PI - 1);                    // квадратна ґратка, одна вакансія
const M0_SQ = 2 * F0_SQ / (1 - F0_SQ);              // M₀ = 2f₀/(1 − f₀) = 1.7519
const F0_SC = 0.65311;                              // проста кубічна (Компаан і Гавен)
const F0D = d => d === 3 ? F0_SC : F0_SQ;
const M0D = d => 2 * F0D(d) / (1 - F0D(d));         // 3D: 3.7655

class KirkLattice {
  /* o: { d, Lx, Ly, Lz, init:'couple'|'alloy', cA (для alloy), cV, nuA, nuB, k, seed, periodicX } */
  init(o) {
    seedRNG(o.seed || 1);
    this.d = o.d === 3 ? 3 : 2; this.nd = 2 * this.d;
    this.Lx = o.Lx; this.Ly = o.Ly; this.Lz = this.d === 3 ? (o.Lz || o.Ly) : 1; this.R = this.Ly * this.Lz;
    this.Lmax = o.Lx + Math.max(32, o.Lx >> 1);
    // сусідні ряди: (y±1, z), (y, z±1) з періодичними межами
    this.rowNb = new Int32Array(this.R * 4);
    for (let z = 0; z < this.Lz; z++) for (let y = 0; y < this.Ly; y++) {
      const r = y + this.Ly * z;
      this.rowNb[4 * r] = (y + 1) % this.Ly + this.Ly * z; this.rowNb[4 * r + 1] = (y - 1 + this.Ly) % this.Ly + this.Ly * z;
      this.rowNb[4 * r + 2] = y + this.Ly * ((z + 1) % this.Lz); this.rowNb[4 * r + 3] = y + this.Ly * ((z - 1 + this.Lz) % this.Lz);
    }
    this.nuA = o.nuA; this.nuB = o.nuB; this.nuMax = Math.max(o.nuA, o.nuB);
    this.k = o.k || 0; this.kind = o.init; this.periodicX = !!o.periodicX;
    const Lx = this.Lx, Ly = this.R, M = this.Lmax, S = Lx * Ly;          // Ly тут — кількість рядів
    this.grid = new Int32Array(Ly * M).fill(-2);     // id атома, −1 вакансія, −2 поза рядом
    this.vAt = new Int32Array(Ly * M).fill(-1);      // номер вакансії у списку
    this.len = new Int32Array(Ly).fill(Lx);
    // вакансії: точно round(cV·S) штук у випадкових вузлах
    const nV0 = Math.max(1, Math.round(o.cV * S));
    const isV = new Uint8Array(S); let placed = 0;
    while (placed < nV0) { const s = (rnd() * S) | 0; if (!isV[s]) { isV[s] = 1; placed++; } }
    const N = S - nV0; this.N = N;
    this.type = new Uint8Array(N); this.dx = new Int32Array(N); this.dy = new Int32Array(N); this.dz = new Int32Array(N); this.nj = new Int32Array(N);
    this.cap = S + Ly * (M - Lx);
    this.vx = new Int32Array(this.cap); this.vy = new Int32Array(this.cap); this.nV = 0;
    let id = 0;
    for (let y = 0; y < Ly; y++) for (let x = 0; x < Lx; x++) {
      const s = y * Lx + x, g = y * M + x;
      if (isV[s]) { this.grid[g] = -1; this.vAt[g] = this.nV; this.vx[this.nV] = x; this.vy[this.nV] = y; this.nV++; }
      else {
        this.grid[g] = id;
        this.type[id] = o.init === 'couple' ? (x < Lx / 2 ? 0 : 1) : (rnd() < o.cA ? 0 : 1);
        id++;
      }
    }
    this.nA = 0; for (let p = 0; p < N; p++) if (this.type[p] === 0) this.nA++;
    this.nB = N - this.nA;
    this.cVeq = this.nV / S;                          // рівноважна частка = початкова (тоді надлишку немає)
    this.bnd = new Float64Array(Ly).fill(Lx / 2);     // маркер у кожному ряду: межа між вузлами bnd−1 і bnd
    this.E = new Float64Array(this.Lmax);             // накопичувачі стоків по площинах
    this.dtau = (o.dtau || 0.5) / this.nuMax; this.tSink = this.dtau; this.Eclamp = o.Eclamp || 3;
    this.events = []; this.t = 0; this.attempts = 0; this.jumps = 0; this.annih = 0; this.created = 0; this.blocked = 0;
    return this;
  }
  /* ---- стрибки ---- */
  advance(dtTarget) {
    const tEnd = this.t + dtTarget, M = this.Lmax, g = this.grid, nuMax = this.nuMax, nd = this.nd, rNb = this.rowNb;
    const pA = this.nuA / nuMax, pB = this.nuB / nuMax;
    for (;;) {
      if (this.nV === 0) {
        // Вакансій немає: стрибати нікому, але стоки мусять працювати далі — за законом
        // −k(c_V − c_V^eq) при c_V = 0 вакансії знову народжуються.
        if (this.k > 0 && this.tSink <= tEnd) { this.t = this.tSink; this.sinkStep(); this.tSink += this.dtau; continue; }
        this.t = tEnd; break;
      }
      const R = this.nV * nd * nuMax;
      const tau = -Math.log(1 - rnd()) / R;
      const tNext = this.t + tau;
      if (this.k > 0 && this.tSink <= Math.min(tNext, tEnd)) {     // спершу дія стоків (потік без пам'яті — можна перервати)
        this.t = this.tSink; this.sinkStep(); this.tSink += this.dtau; continue;
      }
      if (tNext > tEnd) { this.t = tEnd; break; }
      this.t = tNext;
      this.attempts++;
      const v = (rnd() * this.nV) | 0, x = this.vx[v], y = this.vy[v], dir = (rnd() * nd) | 0;
      let x2 = x, y2 = y;
      if (dir === 0) x2 = x + 1; else if (dir === 1) x2 = x - 1; else y2 = rNb[4 * y + dir - 2];
      if (this.periodicX) { if (x2 < 0) x2 += this.Lx; else if (x2 >= this.Lx) x2 -= this.Lx; }
      if (x2 < 0 || x2 >= this.len[y2]) continue;                  // стінка або кінець ряду
      const gn = y2 * M + x2, a = g[gn];
      if (a < 0) continue;                                         // там теж вакансія
      if (rnd() >= (this.type[a] === 0 ? pA : pB)) continue;       // частота ν_A або ν_B
      // атом a стрибає у вакансію (x, y)
      const gv = y * M + x;
      g[gv] = a; g[gn] = -1; this.vAt[gn] = v; this.vAt[gv] = -1;
      this.vx[v] = x2; this.vy[v] = y2;
      if (dir === 0) this.dx[a]--; else if (dir === 1) this.dx[a]++; else if (dir === 2) this.dy[a]--; else if (dir === 3) this.dy[a]++; else if (dir === 4) this.dz[a]--; else this.dz[a]++;
      this.nj[a]++; this.jumps++;
    }
  }
  /* ---- стоки: кінетика першого порядку по площинах ---- */
  sinkStep() {
    const Lm = this.Lmax, nVp = new Int32Array(Lm), sp = new Int32Array(Lm);
    for (let v = 0; v < this.nV; v++) nVp[this.vx[v]]++;
    for (let y = 0; y < this.R; y++) sp[this.len[y] - 1]++;
    for (let i = Lm - 2; i >= 0; i--) sp[i] += sp[i + 1];             // кількість рядів, довших за i
    const kd = this.k * this.dtau;
    for (let i = 0; i < Lm; i++) {
      if (sp[i] === 0) { this.E[i] = 0; continue; }
      this.E[i] += kd * (nVp[i] - this.cVeq * sp[i]);
      if (this.E[i] > this.Eclamp) this.E[i] = this.Eclamp; else if (this.E[i] < -this.Eclamp) this.E[i] = -this.Eclamp;
      while (this.E[i] >= 1) { if (!this.annihilateIn(i)) break; this.E[i] -= 1; }
      while (this.E[i] <= -1) { if (!this.createIn(i)) break; this.E[i] += 1; }
    }
  }
  annihilateIn(i) {                       // вакансія площини i — у найдовшому ряду (ряди не розходяться)
    let pick = -1, best = -1, cnt = 0;
    for (let v = 0; v < this.nV; v++) {
      if (this.vx[v] !== i) continue;
      const L = this.len[this.vy[v]];
      if (L > best) { best = L; pick = v; cnt = 1; } else if (L === best && rnd() * (++cnt) < 1) pick = v;
    }
    if (pick < 0) return false;
    const y = this.vy[pick], M = this.Lmax, base = y * M, L = this.len[y];
    // вилучити вакансію зі списку (на її місце — остання)
    const last = this.nV - 1;
    if (pick !== last) { this.vx[pick] = this.vx[last]; this.vy[pick] = this.vy[last]; this.vAt[this.vy[pick] * M + this.vx[pick]] = pick; }
    this.nV--;
    // зсунути ряд ліворуч: вузли i+1…L−1 → i…L−2
    this.grid.copyWithin(base + i, base + i + 1, base + L); this.vAt.copyWithin(base + i, base + i + 1, base + L);
    this.grid[base + L - 1] = -2; this.vAt[base + L - 1] = -1;
    this.len[y] = L - 1;
    for (let j = i; j < L - 1; j++) { const q = this.vAt[base + j]; if (q >= 0) this.vx[q] = j; }
    if (i < this.bnd[y]) this.bnd[y] -= 1;
    this.annih++; this.logEvent(i, y, 1);
    return true;
  }
  createIn(i) {                           // новий вакантний вузол у площині i — у найкоротшому ряду з атомом на цьому місці
    const M = this.Lmax; let yy = -1, best = 1e9, cnt = 0;
    for (let y = 0; y < this.R; y++) {
      const L = this.len[y];
      if (!(L > i && L < M && this.grid[y * M + i] >= 0)) continue;
      if (L < best) { best = L; yy = y; cnt = 1; } else if (L === best && rnd() * (++cnt) < 1) yy = y;
    }
    if (yy < 0) return false;
    const base = yy * M, L = this.len[yy];
    this.grid.copyWithin(base + i + 1, base + i, base + L); this.vAt.copyWithin(base + i + 1, base + i, base + L);
    this.len[yy] = L + 1;
    for (let j = i + 1; j <= L; j++) { const q = this.vAt[base + j]; if (q >= 0) this.vx[q] = j; }
    this.grid[base + i] = -1; this.vAt[base + i] = this.nV; this.vx[this.nV] = i; this.vy[this.nV] = yy; this.nV++;
    if (i < this.bnd[yy]) this.bnd[yy] += 1;
    this.created++; this.logEvent(i, yy, 0);
    return true;
  }
  logEvent(x, y, ann) { this.events.push({ x, y, ann, t: this.t }); if (this.events.length > 600) this.events.splice(0, 200); }
  /* ---- вимірювання ---- */
  profile() {          // по площинах x: кількість A, B, V і вузлів
    const W = this.Lmax, nA = new Float64Array(W), nB = new Float64Array(W), nVv = new Float64Array(W), ns = new Float64Array(W), M = this.Lmax;
    for (let y = 0; y < this.R; y++) {
      const L = this.len[y], base = y * M;
      for (let x = 0; x < L; x++) { const a = this.grid[base + x]; ns[x]++; if (a < 0) nVv[x]++; else if (this.type[a] === 0) nA[x]++; else nB[x]++; }
    }
    let xm = 0; for (let x = 0; x < W; x++) if (ns[x] > 0) xm = x + 1;
    return { nA, nB, nV: nVv, ns, W: xm };
  }
  marker() {           // середній зсув маркерів відносно x₀ = L_x/2 і розкид по рядах
    let m = 0, m2 = 0; const Ly = this.R;
    for (let y = 0; y < Ly; y++) { const d = this.bnd[y] - this.Lx / 2; m += d; m2 += d * d; }
    m /= Ly; return { xK: m, sd: Math.sqrt(Math.max(m2 / Ly - m * m, 0)) };
  }
  tracer() {           // по сортах: ⟨R²⟩, ⟨n⟩
    const o = { r2: [0, 0], nj: [0, 0], n: [0, 0], x1: [0, 0] };
    for (let p = 0; p < this.N; p++) { const t = this.type[p]; o.r2[t] += this.dx[p] * this.dx[p] + this.dy[p] * this.dy[p] + this.dz[p] * this.dz[p]; o.nj[t] += this.nj[p]; o.n[t]++; o.x1[t] += this.dx[p]; }
    for (const t of [0, 1]) { const n = Math.max(o.n[t], 1); o.r2[t] /= n; o.nj[t] /= n; o.x1[t] /= n; }
    return o;
  }
}

/* ============================================================
   ТЕОРІЯ
   ============================================================ */
/* Кореляційні фактори Меннінга для випадкового сплаву (Manning 1971):
   f_i = H/(2ν_i + H), H = h + √(h² + 4ν_Aν_B f₀/(1 − f₀)),
   h = (x_Aν_A + x_Bν_B)/(1 − f₀) − (ν_A + ν_B).
   Те саме, що самоузгоджена умова Σ x_i ν_i/(2ν_i + H) = (1 − f₀)/2. */
function manningF(xA, nuA, nuB, f0 = F0_SQ) {
  const xB = 1 - xA, h = (xA * nuA + xB * nuB) / (1 - f0) - (nuA + nuB);
  const H = h + Math.sqrt(h * h + 4 * nuA * nuB * f0 / (1 - f0));
  return { fA: H / (2 * nuA + H), fB: H / (2 * nuB + H), H };
}
/* Коефіцієнт дифузії вакансії у сплаві (Меннінг): D_V = Σx_iν_if_i/f₀ · a² */
function vacancyD(xA, nuA, nuB, f0 = F0_SQ) { const F = manningF(xA, nuA, nuB, f0); return (xA * nuA * F.fA + (1 - xA) * nuB * F.fB) / f0; }
/* Коефіцієнти дифузії для частки атомів A x_A і частки вакансій cV.
   mode: 'mf' — середнє поле (f = 1, без вітру вакансій); 'manning' — з кореляціями */
function diffCoefs(xA, cV, nuA, nuB, mode, f0 = F0_SQ) {
  const xB = 1 - xA;
  const F = mode === 'manning' ? manningF(xA, nuA, nuB, f0) : { fA: 1, fB: 1 };
  const DA = cV * nuA * F.fA, DB = cV * nuB * F.fB;               // мічені D*
  const S = xA * DA + xB * DB;
  const M0 = 2 * f0 / (1 - f0);
  const rA = mode === 'manning' ? 1 + 2 * xA * (DA - DB) / (M0 * S) : 1;   // вітер вакансій
  const rB = mode === 'manning' ? 1 - 2 * xB * (DA - DB) / (M0 * S) : 1;
  const DAi = DA * rA, DBi = DB * rB;                              // власні (intrinsic) коефіцієнти
  const darken = xB * DAi + xA * DBi;                               // D̃ при ідеальних стоках
  // режим Нернста–Планка (без стоків, J_A + J_B = 0, c_V ≪ 1): з матриці Онзагера Меннінга вітер вакансій
  // скорочується, і D̃ виражається через мічені коефіцієнти (перевірено чисельно на тих самих потоках)
  const np = DA * DB / (xA * DA + xB * DB);
  return { DA, DB, DAi, DBi, darken, np, fA: F.fA, fB: F.fB, rA, rB };
}
/* Одновимірний розв'язок у лабораторній системі зі стоками (скінченні об'єми).
   Змінні — частки вузлів c_A, c_B (c_V = 1 − c_A − c_B) у комірках шириною a.
   Потоки відносно ґратки:
     'mf':      J_A = ν_A (c_A,j c_V,j+1 − c_V,j c_A,j+1)   — точне середнє поле;
     'manning': J_A = −[ℓ_AA (∇c_A − c_A∇c_V/c_V) + ℓ_AB (∇c_B − c_B∇c_V/c_V)]/c_…
                з коефіцієнтами Онзагера Меннінга.
   Ґратка рухається зі швидкістю v(x) = −∫₀ˣ k(c_V − c_V^eq)dx′ (ліва стінка нерухома);
   'ideal' — c_V ≡ c_V^eq, тоді v = −(J_A + J_B)/(1 − c_V^eq). Маркер: dx_K/dt = v(x_K). */
class KirkPDE {
  constructor(cA0, cB0, o) {
    this.L = cA0.length; this.cA = Float64Array.from(cA0); this.cB = Float64Array.from(cB0);
    this.nuA = o.nuA; this.nuB = o.nuB; this.k = o.k; this.ideal = !!o.ideal; this.model = o.model;
    this.f0 = o.f0 ?? F0_SQ; this.M0 = 2 * this.f0 / (1 - this.f0);
    let s = 0; for (let j = 0; j < this.L; j++) s += 1 - this.cA[j] - this.cB[j];
    this.ceq = o.ceq ?? s / this.L;
    if (this.ideal) for (let j = 0; j < this.L; j++) { const a = this.cA[j] + this.cB[j], sc = (1 - this.ceq) / a; this.cA[j] *= sc; this.cB[j] *= sc; }
    this.xm = o.x0 ?? this.L / 2; this.t = 0;
    const nm = Math.max(this.nuA, this.nuB);
    this._if0 = 1 / (1 - this.f0); this._q = 4 * this.nuA * this.nuB * this.f0 / (1 - this.f0);
    // явна схема: dt ≤ a²/2D_max. Без вакансійних градієнтів (ідеальні стоки) D_max ~ 2.5 c_V ν_max,
    // інакше вирішальна перерозподільна «дифузія» вакансій з коефіцієнтом ~ν_max
    this.dtMax = this.ideal ? Math.min(0.4 / (2.5 * this.ceq * nm), 20) : Math.min(0.35 / nm, this.k > 0 ? 0.3 / this.k : 1e9);
    this.FA = new Float64Array(this.L + 1); this.FB = new Float64Array(this.L + 1);
    this.JA = new Float64Array(this.L + 1); this.JB = new Float64Array(this.L + 1); this.v = new Float64Array(this.L + 1);
  }
  fluxes() {
    const L = this.L, cA = this.cA, cB = this.cB, nuA = this.nuA, nuB = this.nuB, JA = this.JA, JB = this.JB;
    JA[0] = JB[0] = JA[L] = JB[L] = 0;
    for (let j = 0; j < L - 1; j++) {
      const a1 = cA[j], a2 = cA[j + 1], b1 = cB[j], b2 = cB[j + 1];
      const v1 = this.ideal ? this.ceq : 1 - a1 - b1, v2 = this.ideal ? this.ceq : 1 - a2 - b2;
      if (this.model === 'mf') {
        JA[j + 1] = nuA * (a1 * v2 - v1 * a2);
        JB[j + 1] = nuB * (b1 * v2 - v1 * b2);
      } else {
        // Потоки Онзагера Меннінга: J_A = −[D_A*(1 + 2x_A D_A*/(M₀S)) X_A + 2x_A D_A* D_B*/(M₀S) X_B],
        // X_i = ∇c_i − c_i∇c_V/c_V. Оскільки c_V·X_i ≈ −Y_i з «обмінною» різницею
        // Y_i = c_i,j c_V,j+1 − c_V,j c_i,j+1 (та сама, що в точному середньому полі), пишемо
        // J_A = ν_A f_A (1 + 2x_A D_A*/(M₀S)) Y_A + x_A · (2D_A* D_B*/(M₀S c̄_V)) Y_B,
        // де x_A — склад на межі комірок (середнє). Upwind-вибір x_A тут давав зайву чисельну дифузію:
        // за ν_A = ν_B профіль відхилявся від точного дискретного розв'язку на ~1e-2, із середнім — на ~1e-5.
        // Невід'ємність c_A, c_B, c_V перевірено для c_V = 0.001–0.05, ν_A/ν_B до 100, k = 0–0.02.
        const a = (a1 + a2) / 2, b = (b1 + b2) / 2, cv = Math.max((v1 + v2) / 2, 1e-12);
        const xA = Math.min(Math.max(a / Math.max(a + b, 1e-12), 0), 1), xB = 1 - xA;
        const h = (xA * nuA + xB * nuB) * this._if0 - (nuA + nuB), H = h + Math.sqrt(h * h + this._q);
        const fA = H / (2 * nuA + H), fB = H / (2 * nuB + H), DA = cv * nuA * fA, DB = cv * nuB * fB;
        const S = xA * DA + xB * DB, M0S = this.M0 * S;
        const YA = a1 * v2 - v1 * a2, YB = b1 * v2 - v1 * b2;
        const wc = 2 * DA * DB / (M0S * cv);
        const crossA = wc * YB, crossB = wc * YA;
        JA[j + 1] = nuA * fA * (1 + 2 * xA * DA / M0S) * YA + xA * crossA;
        JB[j + 1] = nuB * fB * (1 + 2 * xB * DB / M0S) * YB + xB * crossB;
      }
    }
  }
  step(dt) {
    const L = this.L, cA = this.cA, cB = this.cB, JA = this.JA, JB = this.JB, v = this.v;
    this.fluxes();
    v[0] = 0;
    if (this.ideal) { for (let f = 1; f < L; f++) v[f] = -(JA[f] + JB[f]) / (1 - this.ceq); v[L] = 0; }   // c_V ≡ c_eq ⇒ сумарний потік атомів у лаб. системі нуль
    else { let s = 0; for (let j = 0; j < L; j++) { s += this.k * ((1 - cA[j] - cB[j]) - this.ceq); v[j + 1] = -s; } v[L] = 0; }
    // маркер
    const fx = Math.min(Math.max(this.xm, 0), L), f0 = Math.min(Math.floor(fx), L - 1), w = fx - f0;
    const vm = v[f0] * (1 - w) + v[f0 + 1] * w;
    // адвекція (проти потоку) + дифузійні потоки
    const FA = this.FA, FB = this.FB;
    for (let f = 1; f < L; f++) {
      const up = v[f] > 0 ? f - 1 : f;
      FA[f] = JA[f] + v[f] * cA[up]; FB[f] = JB[f] + v[f] * cB[up];
    }
    for (let j = 0; j < L; j++) { cA[j] -= dt * (FA[j + 1] - FA[j]); cB[j] -= dt * (FB[j + 1] - FB[j]); }
    this.xm += dt * vm; this.t += dt;
  }
  advanceTo(t) { while (this.t < t - 1e-12) this.step(Math.min(this.dtMax, t - this.t)); }
  atomFrac() { const o = new Float64Array(this.L); for (let j = 0; j < this.L; j++) o[j] = this.cA[j] / Math.max(this.cA[j] + this.cB[j], 1e-12); return o; }
}

if (false) module.exports = { F0D, M0D, F0_SC, vacancyD, KirkLattice, KirkPDE, manningF, diffCoefs, seedRNG, rnd, F0_SQ, M0_SQ };

const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
function legendHTML(items) {
  return items.map(it => `<span class="legend-item"${it.info ? ` data-info="${it.info}"` : ''}><span class="legend-swatch" style="${it.dot ? `width:8px;height:8px;border-radius:50%;background:${it.color};` : it.dash ? `background:transparent;border-top:2px ${it.dash} ${it.color};height:0;` : `background:${it.color};`}"></span>${it.text}</span>`).join('');
}
/* підказка до графіка: лише при наведенні на позначення величини в заголовку
   (c*(x), ⟨R²⟩(t), Q(t) …); ключ залежить від режиму */
const GRAPH_EL = { prof: 'profTitle', kin: 'kinTitle', d: 'dTitle' };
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
function fmtT(v) { return !Number.isFinite(v) ? '—' : v < 1e-2 ? v.toExponential(1) : v < 100 ? (+v.toPrecision(3)).toString() : v < 1e5 ? Math.round(v).toString() : v.toExponential(2); }
function fmtN(v, p = 4) {
  if (!Number.isFinite(v)) return '—';
  const a = Math.abs(v);
  if (a !== 0 && (a < 1e-3 || a >= 1e5)) return v.toExponential(2);
  return (+v.toPrecision(p)).toString();
}
function stat(sym, label, val, cls = '') { return `<div class="stat ${cls}"><div class="label"><span class="sym">${sym}</span>${label}</div><div class="value${String(val).length > 9 ? ' sm' : ''}">${val}</div></div>`; }
function zcls(z) { return !Number.isFinite(z) ? 'color:var(--text-mute)' : z < 2 ? 'color:#1d8348' : z < 3.5 ? 'color:#b7791f' : 'color:#c2410c'; }
let tipsAttached = new WeakSet();
function attachLegendTips() {
  document.querySelectorAll('.graph-legend .legend-item[data-info]').forEach(el => {
    if (tipsAttached.has(el)) return; tipsAttached.add(el);
    el.addEventListener('mouseenter', () => showInfoTooltip(el)); el.addEventListener('mouseleave', hideInfoTooltip);
  });
}
function updateStatusPill() { $('statusPill').classList.toggle('running', state.playing); $('statusLabel').textContent = state.playing ? 'RUN' : 'PAUSE'; }
/* підпис на графіку з перенесенням по « · », щоб не вилазив за межі на вузьких екранах */
function noteWrap(P, A, text, color, row = 0) {
  const { ctx, dpr } = P;
  ctx.font = `${10.5 * dpr}px Inter,sans-serif`;
  const maxW = A.iW - 16 * dpr, parts = text.split(' · '), lines = [];
  let cur = '';
  for (const p of parts) { const t = cur ? cur + ' · ' + p : p; if (ctx.measureText(t).width > maxW && cur) { lines.push(cur); cur = p; } else cur = t; }
  if (cur) lines.push(cur);
  lines.forEach((l, i) => note(P, A, l, color, row + i));
  return lines.length;
}
function noteLineCount(P, text, pL = 54, pR = 18) {
  const { ctx, dpr } = P; ctx.font = `${10.5 * dpr}px Inter,sans-serif`;
  const maxW = P.W - (pL + pR + 16) * dpr, parts = text.split(' · '); let n = 1, cur = '';
  for (const p of parts) { const t = cur ? cur + ' · ' + p : p; if (ctx.measureText(t).width > maxW && cur) { n++; cur = p; } else cur = t; }
  return n;
}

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
   ОБ'ЄМНИЙ ВИГЛЯД 3D-ЗРАЗКА · WebGL2 (модель 6.2)
   Атоми A і B — точкові спрайти з затіненням кулі (суцільні або
   напівпрозорі), вакансії — темні кулі, маркери — напівпрозора
   червона «плівка»: у кожному ряду (y, z) квадратик на x = x_K(y, z).
   Ряди мають різну довжину — видно нерівний правий торець.
   Орбітальна камера: перетягування — обертання, колесо — масштаб,
   подвійне клацання — скидання.
   ============================================================ */
const KVol = (() => {
  let gl = null, cvs = null, ovl = null, ok = false;
  let progPts, progLin, bufPos, bufCol, bufKind, bufLin, bufLinCol, vao, vaoLin;
  const cam = { yaw: -0.38, pitch: 0.34, dist: 1.42, auto: false, drag: null, userZoom: false };
  let onChange = () => {};
  const VS_PTS = `#version 300 es
  in vec3 aPos; in vec4 aCol; in float aKind;
  uniform mat4 uMVP; uniform mat4 uMV; uniform float uScale; uniform vec4 uSize;
  out vec4 vCol;
  void main() {
    vec4 mv = uMV * vec4(aPos, 1.0);
    gl_Position = uMVP * vec4(aPos, 1.0);
    float s = aKind < 0.5 ? uSize.x : (aKind < 1.5 ? uSize.y : uSize.z);
    gl_PointSize = max(1.5, s * uScale / max(-mv.z, 0.01));
    vCol = aCol;
  }`;
  const FS_PTS = `#version 300 es
  precision mediump float;
  in vec4 vCol; out vec4 o;
  void main() {
    vec2 p = gl_PointCoord * 2.0 - 1.0; p.y = -p.y;
    float r2 = dot(p, p);
    if (r2 > 1.0) discard;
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
  const mul = (a, b) => { const o = new Float32Array(16); for (let c = 0; c < 4; c++) for (let r = 0; r < 4; r++) { let s = 0; for (let k = 0; k < 4; k++) s += a[k * 4 + r] * b[c * 4 + k]; o[c * 4 + r] = s; } return o; };
  const persp = (fy, asp, n, f) => { const t = 1 / Math.tan(fy / 2), o = new Float32Array(16); o[0] = t / asp; o[5] = t; o[10] = (f + n) / (n - f); o[11] = -1; o[14] = 2 * f * n / (n - f); return o; };
  const trans = (x, y, z) => { const o = new Float32Array(16); o[0] = o[5] = o[10] = o[15] = 1; o[12] = x; o[13] = y; o[14] = z; return o; };
  const rotX = a => { const c = Math.cos(a), s = Math.sin(a), o = new Float32Array(16); o[0] = 1; o[5] = c; o[6] = s; o[9] = -s; o[10] = c; o[15] = 1; return o; };
  const rotY = a => { const c = Math.cos(a), s = Math.sin(a), o = new Float32Array(16); o[0] = c; o[2] = -s; o[8] = s; o[10] = c; o[5] = 1; o[15] = 1; return o; };
  const xf = (m, v) => [m[0] * v[0] + m[4] * v[1] + m[8] * v[2] + m[12], m[1] * v[0] + m[5] * v[1] + m[9] * v[2] + m[13], m[2] * v[0] + m[6] * v[1] + m[10] * v[2] + m[14], m[3] * v[0] + m[7] * v[1] + m[11] * v[2] + m[15]];
  function hexA(h, a) { const n = parseInt(h.slice(1), 16); return [((n >> 16) & 255) / 255, ((n >> 8) & 255) / 255, (n & 255) / 255, a]; }

  function init(glCanvas, overlayCanvas, changed) {
    cvs = glCanvas; ovl = overlayCanvas; onChange = changed || onChange;
    try {
      gl = cvs.getContext('webgl2', { antialias: true, preserveDrawingBuffer: true, premultipliedAlpha: false });
      if (!gl) return (ok = false);
      progPts = compile(VS_PTS, FS_PTS); progLin = compile(VS_LIN, FS_LIN);
      bufPos = gl.createBuffer(); bufCol = gl.createBuffer(); bufKind = gl.createBuffer(); bufLin = gl.createBuffer(); bufLinCol = gl.createBuffer();
      const bind = (prog, name, buf, n) => { const loc = gl.getAttribLocation(prog, name); gl.bindBuffer(gl.ARRAY_BUFFER, buf); gl.enableVertexAttribArray(loc); gl.vertexAttribPointer(loc, n, gl.FLOAT, false, 0, 0); };
      vao = gl.createVertexArray(); gl.bindVertexArray(vao);
      bind(progPts, 'aPos', bufPos, 3); bind(progPts, 'aCol', bufCol, 4); bind(progPts, 'aKind', bufKind, 1);
      vaoLin = gl.createVertexArray(); gl.bindVertexArray(vaoLin);
      bind(progLin, 'aPos', bufLin, 3); bind(progLin, 'aCol', bufLinCol, 4);
      gl.bindVertexArray(null);
    } catch (e) { console.warn('WebGL2 недоступний:', e.message); return (ok = false); }
    cvs.addEventListener('pointerdown', e => { cam.drag = { x: e.clientX, y: e.clientY, yaw: cam.yaw, pitch: cam.pitch }; cvs.setPointerCapture(e.pointerId); cvs.style.cursor = 'grabbing'; });
    cvs.addEventListener('pointermove', e => {
      if (!cam.drag) return;
      cam.yaw = cam.drag.yaw + (e.clientX - cam.drag.x) * 0.008;
      cam.pitch = Math.max(-1.45, Math.min(1.45, cam.drag.pitch + (e.clientY - cam.drag.y) * 0.008));
      onChange();
    });
    const end = () => { cam.drag = null; cvs.style.cursor = 'grab'; };
    cvs.addEventListener('pointerup', end); cvs.addEventListener('pointercancel', end);
    cvs.addEventListener('wheel', e => { e.preventDefault(); cam.userZoom = true; cam.dist = Math.max(0.5, Math.min(6, cam.dist * Math.exp(e.deltaY * 0.0012))); onChange(); }, { passive: false });
    cvs.addEventListener('dblclick', () => { reset(); onChange(); });
    cvs.style.cursor = 'grab'; cvs.style.touchAction = 'none';
    return (ok = true);
  }

  /* o: { show:'A'|'B'|'both'|'vac', cA, cB, cV, mk, bg, markers:bool, xTheory } */
  function draw(s, o) {
    if (!ok) return;
    const dpr = window.devicePixelRatio || 1;
    const W = Math.round(cvs.offsetWidth * dpr), H = Math.round(cvs.offsetHeight * dpr);
    if (cvs.width !== W || cvs.height !== H) { cvs.width = W; cvs.height = H; }
    if (ovl.width !== W || ovl.height !== H) { ovl.width = W; ovl.height = H; }
    let Wx = 0; for (let r = 0; r < s.R; r++) Wx = Math.max(Wx, s.len[r]);
    Wx = Math.max(Wx, s.Lx);
    const Ly = s.Ly, Lz = s.Lz, Lm = Math.max(Wx, Ly, Lz), sc = 1 / Lm;
    const toW = (x, y, z) => [(x - Wx / 2) * sc, (z + 0.5 - Lz / 2) * sc, (y + 0.5 - Ly / 2) * sc];   // x — центр вузла x+0.5 передається явно
    const fov = 0.62, P = persp(fov, W / H, 0.05, 50);
    if (!cam.userZoom) cam.dist = Math.max(1.05, Math.min(1.7, 2.3 / (W / H)));   // довгий брусок займає більшу частину ширини
    const MV = mul(trans(0, 0, -cam.dist), mul(rotX(cam.pitch), rotY(cam.yaw)));
    const MVP = mul(P, MV), uScale = H / (2 * Math.tan(fov / 2));
    const show = o.show;
    const cA = hexA(o.cA, 1), cB = hexA(o.cB, 1), gA = hexA(o.cA, show === 'vac' ? 0.05 : 0.10), gB = hexA(o.cB, show === 'vac' ? 0.07 : 0.16), cV = hexA(o.cV, 1);
    // збір точок у три групи (заздалегідь виділені буфери — без push із розгортанням)
    let nTot = 0; for (let r = 0; r < s.R; r++) nTot += s.len[r];
    if (!draw._buf || draw._buf.cap < nTot) draw._buf = { cap: nTot + 1024, SP: new Float32Array((nTot + 1024) * 3), SC: new Float32Array((nTot + 1024) * 4), GP: new Float32Array((nTot + 1024) * 3), GC: new Float32Array((nTot + 1024) * 4), VP: new Float32Array((nTot + 1024) * 3) };
    const B = draw._buf; let ns = 0, ng = 0, nv = 0;
    for (let z = 0; z < Lz; z++) for (let y = 0; y < Ly; y++) {
      const r = y + Ly * z, L = s.len[r], base = r * s.Lmax;
      const wy = (z + 0.5 - Lz / 2) * sc, wz = (y + 0.5 - Ly / 2) * sc;
      for (let x = 0; x < L; x++) {
        const a = s.grid[base + x], wx = (x + 0.5 - Wx / 2) * sc;
        if (a < 0) { B.VP[3 * nv] = wx; B.VP[3 * nv + 1] = wy; B.VP[3 * nv + 2] = wz; nv++; continue; }
        const isA = s.type[a] === 0, solid = show === 'both' || (show === 'A' && isA) || (show === 'B' && !isA);
        if (solid) { const c = isA ? cA : cB; B.SP[3 * ns] = wx; B.SP[3 * ns + 1] = wy; B.SP[3 * ns + 2] = wz; B.SC[4 * ns] = c[0]; B.SC[4 * ns + 1] = c[1]; B.SC[4 * ns + 2] = c[2]; B.SC[4 * ns + 3] = c[3]; ns++; }
        else { const c = isA ? gA : gB; B.GP[3 * ng] = wx; B.GP[3 * ng + 1] = wy; B.GP[3 * ng + 2] = wz; B.GC[4 * ng] = c[0]; B.GC[4 * ng + 1] = c[1]; B.GC[4 * ng + 2] = c[2]; B.GC[4 * ng + 3] = c[3]; ng++; }
      }
    }
    // лінії: каркас зразка, початкова межа, лабораторна стінка
    const Lp = [], LC = [], seg = (a, b, c) => { Lp.push(...a, ...b); LC.push(...c, ...c); };
    const x0 = 0, x1 = s.Lx, box = [0.45, 0.46, 0.5, 0.5];
    const corner = (x, yy, zz) => toW(x, yy - 0.5, zz - 0.5);
    const Cn = [corner(x0, 0, 0), corner(x1, 0, 0), corner(x1, Ly, 0), corner(x0, Ly, 0), corner(x0, 0, Lz), corner(x1, 0, Lz), corner(x1, Ly, Lz), corner(x0, Ly, Lz)];
    [[0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 7], [7, 4], [0, 4], [1, 5], [2, 6], [3, 7]].forEach(([a, b]) => seg(Cn[a], Cn[b], box));
    const wl = [0.11, 0.11, 0.12, 0.95];
    seg(Cn[0], Cn[3], wl); seg(Cn[3], Cn[7], wl); seg(Cn[7], Cn[4], wl); seg(Cn[4], Cn[0], wl);
    if (s.kind === 'couple') {
      const xm = s.Lx / 2, ec = [0.35, 0.35, 0.38, 0.75];
      const q = [corner(xm, 0, 0), corner(xm, Ly, 0), corner(xm, Ly, Lz), corner(xm, 0, Lz)];
      for (let k = 0; k < 4; k++) seg(q[k], q[(k + 1) % 4], ec);
      if (Number.isFinite(o.xTheory)) {
        const tc = [0.11, 0.51, 0.28, 0.95], qt = [corner(o.xTheory, 0, 0), corner(o.xTheory, Ly, 0), corner(o.xTheory, Ly, Lz), corner(o.xTheory, 0, Lz)];
        for (let k = 0; k < 4; k++) seg(qt[k], qt[(k + 1) % 4], tc);
      }
    }
    // плівка маркерів: два трикутники на ряд
    const T = [], TC = [];
    if (s.kind === 'couple' && o.markers) {
      const mc = hexA(o.mk, 0.62);
      for (let z = 0; z < Lz; z++) for (let y = 0; y < Ly; y++) {
        const xb = s.bnd[y + Ly * z];
        const p00 = toW(xb, y - 0.5, z - 0.5), p10 = toW(xb, y + 0.5, z - 0.5), p11 = toW(xb, y + 0.5, z + 0.5), p01 = toW(xb, y - 0.5, z + 0.5);
        T.push(...p00, ...p10, ...p11, ...p00, ...p11, ...p01); for (let k = 0; k < 6; k++) TC.push(...mc);
        // сходинки між сусідніми рядами — бічні грані, щоб плівка була суцільною
        if (y + 1 < Ly) { const xb2 = s.bnd[y + 1 + Ly * z]; if (xb2 !== xb) { const a = toW(xb, y + 0.5, z - 0.5), b = toW(xb2, y + 0.5, z - 0.5), c = toW(xb2, y + 0.5, z + 0.5), d = toW(xb, y + 0.5, z + 0.5); T.push(...a, ...b, ...c, ...a, ...c, ...d); for (let k = 0; k < 6; k++) TC.push(...mc); } }
        if (z + 1 < Lz) { const xb2 = s.bnd[y + Ly * (z + 1)]; if (xb2 !== xb) { const a = toW(xb, y - 0.5, z + 0.5), b = toW(xb2, y - 0.5, z + 0.5), c = toW(xb2, y + 0.5, z + 0.5), d = toW(xb, y + 0.5, z + 0.5); T.push(...a, ...b, ...c, ...a, ...c, ...d); for (let k = 0; k < 6; k++) TC.push(...mc); } }
      }
    }
    // ---- малювання ----
    const bg = hexA(o.bg, 1);
    gl.viewport(0, 0, W, H); gl.clearColor(bg[0], bg[1], bg[2], 1); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL);
    gl.enable(gl.BLEND); gl.blendFuncSeparate(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA, gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
    const lines = (P3, C4, mode) => {
      gl.useProgram(progLin); gl.bindVertexArray(vaoLin);
      gl.uniformMatrix4fv(gl.getUniformLocation(progLin, 'uMVP'), false, MVP);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufLin); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(P3), gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufLinCol); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(C4), gl.DYNAMIC_DRAW);
      gl.drawArrays(mode, 0, P3.length / 3);
    };
    lines(Lp, LC, gl.LINES);
    gl.useProgram(progPts); gl.bindVertexArray(vao);
    gl.uniformMatrix4fv(gl.getUniformLocation(progPts, 'uMVP'), false, MVP);
    gl.uniformMatrix4fv(gl.getUniformLocation(progPts, 'uMV'), false, MV);
    gl.uniform1f(gl.getUniformLocation(progPts, 'uScale'), uScale);
    gl.uniform4f(gl.getUniformLocation(progPts, 'uSize'), 0.66 * sc, 0.46 * sc, (show === 'vac' ? 0.95 : 0.72) * sc, 0);
    const pts = (P3, C4, n, kindV) => {
      if (!n) return;
      gl.useProgram(progPts); gl.bindVertexArray(vao);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufPos); gl.bufferData(gl.ARRAY_BUFFER, P3.subarray(0, 3 * n), gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufCol); gl.bufferData(gl.ARRAY_BUFFER, C4.subarray(0, 4 * n), gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufKind); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(n).fill(kindV), gl.DYNAMIC_DRAW);
      gl.drawArrays(gl.POINTS, 0, n);
    };
    gl.depthMask(true);
    pts(B.SP, B.SC, ns, 0);
    const vc = new Float32Array(nv * 4); for (let i = 0; i < nv; i++) vc.set(cV, 4 * i);
    pts(B.VP, vc, nv, 2);
    if (T.length) { gl.depthMask(false); lines(T, TC, gl.TRIANGLES); }
    gl.depthMask(false); pts(B.GP, B.GC, ng, 1); gl.depthMask(true);
    // події стоків: білі — поглинання вакансії, зелені — народження; згасають з віком
    if (o.events && o.events.length) {
      const n = o.events.length, EP = new Float32Array(3 * n), EC = new Float32Array(4 * n);
      o.events.forEach((e, i) => { const w = toW(e.x + 0.5, e.y, e.z); EP.set(w, 3 * i); EC.set(e.ann ? [1, 1, 1, 0.9 * (1 - e.age)] : [0.13, 0.77, 0.37, 0.9 * (1 - e.age)], 4 * i); });
      gl.disable(gl.DEPTH_TEST); pts(EP, EC, n, 2); gl.enable(gl.DEPTH_TEST);
    }
    // ---- накладка ----
    const ctx = ovl.getContext('2d'); ctx.clearRect(0, 0, W, H);
    const proj = v => { const c = xf(MVP, v); return [(c[0] / c[3] * 0.5 + 0.5) * W, (1 - (c[1] / c[3] * 0.5 + 0.5)) * H]; };
    ctx.font = `italic ${13 * dpr}px Newsreader,Georgia,serif`; ctx.fillStyle = '#6e6e73'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    for (const [e, lbl] of [[Cn[1], 'x'], [Cn[3], 'y'], [Cn[4], 'z']]) { const a = proj(Cn[0]), b = proj(e); const dx = b[0] - a[0], dy = b[1] - a[1], l = Math.hypot(dx, dy) || 1; ctx.fillText(lbl, b[0] + dx / l * 14 * dpr, b[1] + dy / l * 14 * dpr); }
    if (s.kind === 'couple') { const t = proj(corner(s.Lx / 2, 0, Lz)); ctx.font = `${10.5 * dpr}px Inter,sans-serif`; ctx.fillText('x₀', t[0], t[1] - 10 * dpr); }
    if (!window.LAB_EXPORT) {
      ctx.font = `${10.5 * dpr}px Inter,sans-serif`; ctx.textAlign = 'right'; ctx.textBaseline = 'bottom'; ctx.fillStyle = '#86868b';
      ctx.fillText(W / dpr > 560 ? 'перетягніть — обертання · колесо — масштаб · подвійне клацання — скинути' : 'перетягніть — обертання', W - 12 * dpr, H - 8 * dpr);
    }
    return { W, H, ctx, dpr };
  }
  function spin(dt) { if (cam.auto && !cam.drag) { cam.yaw += dt * 0.16; return true; } return false; }
  function reset() { cam.yaw = -0.38; cam.pitch = 0.34; cam.dist = 1.42; cam.userZoom = false; }
  return { init, draw, spin, reset, cam, get ok() { return ok; } };
})();

/* ============================================================
   МОДЕЛЬ 6.2 · СТАН, СЦЕНАРІЇ, КЕРУВАННЯ
   ============================================================ */
const COL = {
  A: '#0066cc', B: '#d4902a', V: '#26262b', mk: '#dc2626',
  sim: '#0066cc', simB: '#d4902a', man: '#1d8348', mf: '#7c5fb8', ideal: '#c2410c', ref: '#86868b', np: '#0e7490'
};
const RATIOS = [1, 2, 3, 5, 10, 20, 50, 100];
const KS = [0, 1e-4, 3e-4, 1e-3, 2e-3, 5e-3, 1e-2, 2e-2];
const SIZES_D = { 2: [64, 96, 128, 160, 192], 3: [48, 64, 96, 128] };
const SIZES = SIZES_D[2];   // (для 2D-сценаріїв)
const CROSS = { 2: [64, 1], 3: [16, 16] };          // поперечний переріз: L_y, L_z
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];

const SCENARIOS = [
  { value: 'kirk', label: 'Ефект Кіркендала · режим Даркена',
    description: 'Ліворуч чистий A, праворуч чистий B, атоми A обмінюються з вакансією значно частіше, ніж B. Через межу ліворуч→праворуч іде більше атомів, ніж назад, тож назустріч течуть вакансії. Стоки поглинають їх на боці A і народжують на боці B, ґратка зсувається — і маркери, вбудовані в ґратку на початковій межі, рухаються до швидкого компонента A, як x_K ∝ √t (режим Даркена).',
    start: 'couple', ratio: 10, k: 5e-3, cV: 0.02, L: { 2: 128, 3: 96 } },
  { value: 'weak', label: 'Слабкі стоки · проміжний режим',
    description: 'Стоки є, але слабкі: вакансія встигає пройти відстань ℓ = √(D_V/k) ≈ 30 вузлів, перш ніж поглинеться, — більше за ширину зони дифузії. Зсув маркерів і взаємна дифузія лежать між граничними випадками ідеальних стоків (Даркен) і їх відсутності (Нернст–Планк).',
    start: 'couple', ratio: 10, k: 3e-4, cV: 0.02, L: { 2: 128, 3: 96 } },
  { value: 'nosink', label: 'Без стоків вакансій · режим Нернста–Планка',
    description: 'Стоків немає (k = 0): вакансії не можуть ні зникнути, ні народитися, тож ґратка нерухома і маркери стоять. Спершу вакансії течуть, але, не маючи де зникнути, перерозподіляються, і їхній потік гасне: їх стає більше на боці швидкого A, менше на боці B. Взаємна дифузія сповільнюється і керується повільним компонентом. Перемкніть профіль на c_V(x).',
    start: 'couple', ratio: 10, k: 0, cV: 0.02, L: { 2: 128, 3: 96 } },
  { value: 'equal', label: 'Рівні частоти · маркери стоять',
    description: 'Контрольний дослід: ν_A = ν_B. Потоки A і B через межу рівні й протилежні, сумарного потоку вакансій немає, тож маркери лишаються на місці (з точністю до шуму стоків), а профіль — звичайний erfc.',
    start: 'couple', ratio: 1, k: 5e-3, cV: 0.02, L: { 2: 128, 3: 96 } },
  { value: 'alloy', label: 'Однорідний сплав · кореляційні фактори',
    description: 'Однорідний випадковий сплав 50/50 без стоків, періодичні межі. Вимірюються мічені коефіцієнти дифузії D_A* і D_B* і кореляційні фактори f_A, f_B. Швидкий атом A часто повертається назад, бо вакансія поруч з ним «застрягає» серед повільних B, тож f_A ≪ f₀. Порівняння з наближенням Меннінга; при x_A ≈ 0.03 сплав близький до розбавленої межі, де це наближення стає точним.',
    start: 'alloy', ratio: 10, k: 0, cV: 0.02, L: { 2: 64, 3: 48 }, xA: 0.5 },
  { value: 'custom', label: 'Власні параметри', description: 'Змінені вручну параметри. Будь-який повзунок чи зміна початкового стану переводить модель у цей режим.' }
];
const DIM_OPTIONS = [
  { value: '2', label: '2D · квадратна', description: 'Квадратна ґратка, 4 сусіди. Поперек — 64 ряди з періодичними межами. Кореляції сильні: f₀ = 1/(π − 1) = 0.4669. Ґратку видно повністю, кожен вузол — окрема клітинка.' },
  { value: '3', label: '3D · проста кубічна', description: 'Проста кубічна ґратка, 6 сусідів, поперечний переріз 16×16 = 256 рядів: площина маркерів визначається точніше, а кореляції слабші (f₀ = 0.6531). Об\'ємний вигляд показує весь зразок: червона «плівка» — маркери в кожному ряду, зелена рамка — положення маркерів за теорією Меннінга; режим «лише вакансії» показує їхній розподіл; вигляд «Шар» — переріз z = const.' }
];
const START_OPTIONS = [
  { value: 'couple', label: 'Дифузійна пара', description: 'Ліворуч чистий A, праворуч чистий B. Уздовж x — непроникні стінки, ліва нерухома й задає лабораторну систему відліку; стоки змінюють кількість вузлів, і маркери на початковій межі показують зсув ґратки.' },
  { value: 'alloy', label: 'Однорідний сплав', description: 'Атоми A і B розставлені випадково з часткою x_A, межі періодичні, стоків немає. Вимірюються мічені коефіцієнти дифузії D_A*, D_B* і кореляційні фактори f_A, f_B.' }
];

const PARAM_INFO = {
  ratio: { title: 'ν_A/ν_B · відношення частот обміну', desc: 'У скільки разів частіше атом A обмінюється з сусідньою вакансією, ніж атом B. Тут ν_A = 1 (одиниця часу — 1/ν_A), ν_B = ν_A/відношення. Саме різниця частот породжує ефект Кіркендала.', formula: 'D_i^0=c_V\\,\\nu_i a^2' ,
    notes: ['Наближення Меннінга надійне, поки ν_A/ν_B менше за координаційне число z: < 4 на квадратній і < 6 на простій кубічній ґратці. Уже при 10 воно завищує f у концентрованому сплаві на 10–16 %, при 100 — до ~30 %: тоді зелена теоретична крива — орієнтир, а не еталон, і саме симуляція показує межі теорії.'] },
  k: { title: 'k · потужність стоків вакансій', desc: 'Швидкість, з якою дислокації (стоки) поглинають надлишкові вакансії або народжують відсутні: у кожній площині x надлишок спадає як dn/dt = −k(n − n_eq). Довжина пробігу вакансії до поглинання ℓ = √(D_V/k). k = 0 — стоків немає (режим Нернста–Планка), ℓ ≪ ширини зони дифузії — стоки ідеальні (режим Даркена).', formula: '\\frac{\\partial c_V}{\\partial t}=-\\nabla\\!\\cdot\\! J_V-k\\,(c_V-c_V^{eq})',
    notes: ['k ≳ 0.01 тут не варто: кожна подія стоку зсуває весь ряд ґратки, і випадкові події від флуктуацій кількості вакансій почнуть помітно розмивати профіль.'] },
  L: { title: 'L_x · довжина зразка', desc: 'Кількість вузлів уздовж осі x між непроникними стінками. Поперек — 64 ряди (2D) або 16×16 рядів (3D) з періодичними межами. Ряди можуть дещо подовжуватися й коротшати: так стоки змінюють кількість вузлів.' },
  cV: { title: 'c_V · рівноважна частка вакансій', desc: 'Частка вакансій, яку стоки підтримують у кожній площині. Усі коефіцієнти дифузії пропорційні c_V, а час розрахунку обернено пропорційний йому, тож на результати в безрозмірній формі c_V майже не впливає, поки c_V ≪ 1.' },
  xA: { title: 'x_A · склад однорідного сплаву', desc: 'Частка атомів A серед усіх атомів (без вакансій) у режимі «Однорідний сплав». Атоми розставлені випадково, без ближнього порядку.' },
  speed: { title: 'Швидкість часу', desc: 'Час іде рівномірно: за секунду проходить однакова частка рекомендованого часу t_max (на 1× — приблизно 1/40). Швидкість показу на фізику не впливає і доступна під час розрахунку.' },
  // ---- спостереження
  obs_xk: { title: 'Зсув маркерів', desc: 'Маркер прив\'язаний до вузла ґратки, який на початку стояв на межі A|B. Коли стік поглинає вакансію ліворуч від маркера, ряд коротшає і маркер зсувається на вузол ліворуч; народження вакансії — навпаки. x_K — середнє по всіх рядах (64 у 2D, 256 у 3D).', formula: 'x_K(t)=\\int_0^t v(x_K,t\')\\,dt\',\\qquad v=(D_A-D_B)\\frac{\\partial x_A}{\\partial x}' },
  obs_man: { title: 'Теорія Меннінга (з кореляціями)', desc: 'Розв\'язок рівнянь дифузії в лабораторній системі з тими самими стоками k. Потоки — через коефіцієнти Онзагера Меннінга для випадкового сплаву: мічені D_i* з кореляційними факторами f_i і перехресний член L_AB («вітер вакансій»).' },
  obs_mf: { title: 'Середнє поле (без кореляцій)', desc: 'Те саме, але атоми стрибають як незалежні: f_A = f_B = 1, L_AB = 0. Помітно завищує і швидкість дифузії, і зсув маркерів — кореляції стрибків тут суттєві.' },
  obs_ideal: { title: 'Ідеальні стоки (межа Даркена)', desc: 'Теорія Меннінга, але стоки миттєві: c_V ≡ c_V^eq скрізь. Це граничний випадок, для якого виведено класичні рівняння Даркена; реальна модель з кінцевим k дає менший зсув.' },
  // ---- графіки
  g_prof_x: { title: 'Профіль складу в лабораторній системі', desc: 'Точки — частка атомів A серед атомів у кожній площині x (середнє по всіх рядах). Лінії — теорія з тими самими стоками: Меннінг (з кореляціями) і середнє поле, а також межа ідеальних стоків. Вертикальні лінії — положення маркерів у симуляції та в теорії Меннінга; пунктир — початкова межа.',
    formula: '\\begin{gathered}\\frac{\\partial c_A}{\\partial t}=-\\frac{\\partial}{\\partial x}\\bigl(J_A+v\\,c_A\\bigr),\\\\ J_A=-\\bigl[L_{AA}\\nabla(\\mu_A-\\mu_V)+L_{AB}\\nabla(\\mu_B-\\mu_V)\\bigr]\\end{gathered}' },
  g_prof_v: { title: 'Профіль вакансій', desc: 'Частка вакансій у площинах x, усереднена по сусідніх площинах і за останні ~15 % часу (у кожній площині лише ~1 вакансія, тож миттєвий профіль дуже шумний). Зі стоками c_V тримається біля рівноважної; без стоків вакансії перерозподіляються — їх більше там, де атоми рухливіші.',
    formula: '\\begin{gathered}\\frac{\\partial c_V}{\\partial t}=-\\frac{\\partial}{\\partial x}\\bigl(J_V+v\\,c_V\\bigr)-k\\,(c_V-c_V^{eq}),\\\\ J_V=-(J_A+J_B)\\end{gathered}' },
  g_kin_xk: { title: 'Параболічний закон зсуву маркерів', desc: 'Зсув маркерів як функція √t. За ідеальних стоків профіль автомодельний, тож x_K = κ√t — пряма лінія. За скінченних стоків спершу вакансії не встигають поглинатися (зсув менший), а коли зона дифузії ширшає за довжину пробігу вакансії ℓ = √(D_V/k), крива наближається до межі Даркена.',
    formula: 'x_K=\\int_0^t(D_A-D_B)\\left.\\frac{\\partial x_A}{\\partial x}\\right|_{x_K}dt\'\\;\\propto\\;\\sqrt t' },
  g_kin_msd: { title: 'Середній квадрат зміщення сортів A і B', desc: 'Зміщення відраховуються за стрибками (у системі ґратки), окремо для атомів A і B. Нахил 1 у подвійних логарифмах — нормальна дифузія; зсув по вертикалі дає мічені коефіцієнти D_A* і D_B*. Лінії — наближення Меннінга.',
    formula: '\\langle R_i^2\\rangle=2d\\,D_i^*t,\\qquad D_i^*=c_V\\,\\nu_i\\,f_i\\,a^2' },
  g_f_t: { title: 'Збіжність кореляційних факторів', desc: 'f_i = ⟨R_i²⟩/(⟨n_i⟩a²) — відношення реального квадрата зміщення до того, що дали б ⟨n_i⟩ некорельованих стрибків. Виходить на стале значення лише після десятків стрибків кожного атома.',
    formula: 'f_i(t)=\\frac{\\langle R_i^2\\rangle}{\\langle n_i\\rangle a^2}' },
  g_d_c: { title: 'Коефіцієнт взаємної дифузії від складу', desc: 'Точки — D̃, виміряний у симуляції прямо з потоку: скільки атомів A перейшло через площини за останні ~30 % часу, поділене на перепад складу всередині біна (профіль попередньо зроблено монотонним). Лінії — теорія: межа ідеальних стоків (Даркен–Меннінг), межа без стоків (Нернст–Планк) і те, що дає розв\'язок з тими самими k. Логарифмічна вісь: D̃ змінюється в рази вздовж профілю.',
    formula: '\\begin{gathered}\\tilde D_{\\text{Даркен}}=x_BD_A+x_AD_B\\quad(D_A,D_B\\text{ — власні, з вітром вакансій}),\\\\ \\tilde D_{\\text{НП}}\\approx\\frac{D_A^*D_B^*}{x_AD_A^*+x_BD_B^*}\\end{gathered}' },
  g_f_c: { title: 'Кореляційні фактори від складу', desc: 'Лінії — наближення Меннінга для випадкового сплаву за поточного відношення частот; точки — виміряні значення. Пунктир — f₀ чистої ґратки: 1/(π − 1) = 0.4669 для квадратної, 0.6531 для простої кубічної. Розбіжність у концентрованому сплаві — похибка самого наближення (у 2D вона помітніша, ніж у 3D); у розбавлених межах теорія стає точною.',
    formula: '\\begin{gathered}f_i=\\frac{H}{2\\nu_i+H},\\\\ \\sum_i\\frac{x_i\\nu_i}{2\\nu_i+H}=\\frac{1-f_0}{2}\\end{gathered}' }
};

const state = {
  scen: 'kirk', d: 2, start: 'couple', latView: 'vol', volShow: 'both', zSlice: 0, ratioIdx: 4, kIdx: 5, Lidx: 2, cV: 0.02, xA: 0.5,
  tMax: 5e4, speedIdx: 3, endless: false, seed: 20261008,
  playing: false, done: false, profView: 'x', showEvents: true, lastFrame: 0
};
const nuB = () => 1 / RATIOS[state.ratioIdx];
const F0 = () => F0D(state.d);
const curSizes = () => SIZES_D[state.d];
const Lcur = () => curSizes()[Math.min(state.Lidx, curSizes().length - 1)];
const kVal = () => KS[state.kIdx];

function defaultTmax() {
  const nb = nuB(), L = Lcur();
  if (state.start === 'alloy') { const F = manningF(state.xA, 1, nb, F0()); return +(150 / (4 * state.cV * nb * Math.max(F.fB, 0.2))).toPrecision(2); }
  const D = diffCoefs(0.5, state.cV, 1, nb, 'manning', F0()), Dm = Math.sqrt(D.darken * D.np);
  return +((L / 5) ** 2 / (4 * Dm)).toPrecision(2);
}

function makeSim(newSeed) {
  if (newSeed) state.seed = (Math.random() * 2 ** 31) | 0;
  const L = Lcur(), alloy = state.start === 'alloy', [cy, cz] = CROSS[state.d];
  const s = new KirkLattice().init({ d: state.d, Lx: L, Ly: cy, Lz: cz, init: alloy ? 'alloy' : 'couple', cA: state.xA, cV: state.cV, nuA: 1, nuB: nuB(), k: alloy ? 0 : kVal(), seed: state.seed, periodicX: alloy });
  state.sim = s; state.done = false; if ($('seedInput')) $('seedInput').value = state.seed; state.rec = []; state.snaps = []; state.snapsP = []; state.vEMA = null; state.emaT = 0;
  state.nA0 = s.nA; state.nB0 = s.nB; state.nV0 = s.nV;
  if (!alloy) {
    const p = s.profile(), a = [], b = [];
    for (let x = 0; x < L; x++) { a.push(p.nA[x] / p.ns[x]); b.push(p.nB[x] / p.ns[x]); }
    const k = kVal();
    state.P = {
      man: new KirkPDE(a, b, { nuA: 1, nuB: nuB(), k, model: 'manning', f0: F0() }),
      mf: new KirkPDE(a, b, { nuA: 1, nuB: nuB(), k, model: 'mf', f0: F0() }),
      ideal: new KirkPDE(a, b, { nuA: 1, nuB: nuB(), k: 0, ideal: true, model: 'manning', f0: F0() })
    };
  } else state.P = null;
  record(); updateNotes(); redraw();
}

function step(frameDt) {
  const s = state.sim;
  if (state.done) return;
  const sp = SPEEDS[state.speedIdx], fr = Math.min(frameDt * 60, 3);
  let dt = sp * state.tMax / 2400 * fr;
  const cap = 3.5e5;                                   // спроб за кадр
  if (dt * s.nV * s.nd * s.nuMax > cap) dt = cap / (s.nV * s.nd * s.nuMax);
  if (!state.endless && s.t + dt >= state.tMax) { dt = state.tMax - s.t; state.done = true; }
  s.advance(Math.max(dt, 1e-9));
  if (state.P) for (const P of Object.values(state.P)) P.advanceTo(s.t);
  record();
  if (state.done) { state.playing = false; updateStatusPill(); showDoneDialog(); }
}

/* Вікно «Розрахунок завершено»: з'являється, коли досягнуто рекомендованої межі t_max,
   пояснює, чому розрахунок зупинився, і дає змогу продовжити в режимі «Без зупинки». */
function showDoneDialog() {
  let ov = $('doneDialog');
  if (!ov) {
    ov = document.createElement('div'); ov.id = 'doneDialog'; ov.className = 'done-overlay';
    ov.innerHTML = `<div class="done-box" role="dialog" aria-modal="true" aria-labelledby="doneTitle">
      <div class="done-title" id="doneTitle">Розрахунок завершено</div>
      <div id="doneText"></div>
      <div class="done-actions"><button class="primary" id="doneClose">Зрозуміло</button><button id="doneContinue">▶ Продовжити без зупинки</button></div>
    </div>`;
    document.body.appendChild(ov);
    const close = () => ov.classList.remove('show');
    ov.addEventListener('click', e => { if (e.target === ov) close(); });
    document.addEventListener('keydown', e => { if (e.key === 'Escape') close(); });
    $('doneClose').addEventListener('click', close);
    $('doneContinue').addEventListener('click', () => {
      close(); state.endless = true; state.done = false; syncControls();
      state.playing = true; setParamsLocked(true); updateStatusPill(); updateProgress();
    });
  }
  const T = fmtT(state.tMax);
  $('doneText').innerHTML = state.start === 'couple'
    ? `<p class="done-text">Дослід дійшов до кінця: <b>t = ${T}</b>. Теорія, з якою порівнюється симуляція, написана для нескінченної дифузійної пари, де ліворуч завжди є чистий A, а праворуч — чистий B. Тривалість підібрано так, щоб зона дифузії зайняла приблизно 40 % зразка, але ще не торкнулася стінок, тож поки що зразок поводиться як нескінченний.</p>
      <p class="done-text">Якщо продовжити:</p>
      <ul class="done-list"><li>зона дифузії дійде до стінок, і чистих A та B більше не залишиться;</li><li>профіль вирівнюватиметься до однорідного сплаву, потоки затухатимуть, і маркери зупиняться;</li><li>закон x<sub>K</sub> ∝ √t перестане діяти — пряма на панелі v загнеться, а D̃ вже не буде з чого виміряти.</li></ul>
      <p class="done-text">Числовий розв'язок (зелена лінія) враховує стінки і лишається правильним — можна подивитися, як система приходить до рівноваги.</p>`
    : `<p class="done-text">Дослід дійшов до кінця: <b>t = ${T}</b>. За цей час навіть повільний атом B встиг зробити близько 150 стрибків, тож кореляційні фактори f<sub>A</sub> і f<sub>B</sub> вийшли на стале значення і їх можна порівнювати з наближенням Меннінга.</p>
      <p class="done-text">Якщо продовжити, нового не з'явиться: значення лишаться тими самими, лише шум стане меншим. Це корисно, якщо потрібна точніша оцінка f.</p>`;
  requestAnimationFrame(() => ov.classList.add('show'));
}
function record() {
  const s = state.sim, mk = s.marker(), tr = s.tracer();
  const r = { t: s.t, xK: mk.xK, sd: mk.sd, nV: s.nV, annih: s.annih, created: s.created,
    r2A: tr.r2[0], r2B: tr.r2[1], njA: tr.nj[0], njB: tr.nj[1], x1A: tr.x1[0], x1B: tr.x1[1] };
  if (state.P) { r.xKman = state.P.man.xm - s.Lx / 2; r.xKmf = state.P.mf.xm - s.Lx / 2; r.xKid = state.P.ideal.xm - s.Lx / 2; }
  state.rec.push(r);
  if (state.rec.length > 4000) state.rec = state.rec.filter((_, i) => i % 2 === 0 || i === state.rec.length - 1);
  if (s.kind === 'couple') {
    const p = s.profile(), W = s.Lmax;
    // ковзне середнє профілю вакансій за останні ~15 % часу
    const dtau = Math.max(s.t - state.emaT, 0), tc = 0.15 * s.t + 1, al = state.vEMA ? 1 - Math.exp(-dtau / tc) : 1;
    if (!state.vEMA) state.vEMA = new Float64Array(W);
    for (let x = 0; x < W; x++) { const c = p.ns[x] > 0 ? p.nV[x] / p.ns[x] : 0; state.vEMA[x] += al * (c - state.vEMA[x]); }
    state.emaT = s.t;
    // знімки для прямого вимірювання потоку
    const last = state.snaps[state.snaps.length - 1];
    if (!last || s.t >= last.t * 1.04 + 1) {
      const cum = new Float64Array(W + 1); for (let x = 0; x < W; x++) cum[x + 1] = cum[x] + p.nA[x];
      state.snaps.push({ t: s.t, cum, prof: p });
      if (state.snaps.length > 120) state.snaps.shift();
      // знімок розв'язку Меннінга в той самий момент — щоб обробити його тим самим методом
      const P = state.P.man, R = s.R, L = P.L, nA = new Float64Array(L), nB = new Float64Array(L), ns = new Float64Array(L).fill(R), cumP = new Float64Array(L + 1);
      for (let x = 0; x < L; x++) { nA[x] = P.cA[x] * R; nB[x] = P.cB[x] * R; cumP[x + 1] = cumP[x] + nA[x]; }
      state.snapsP.push({ t: s.t, cum: cumP, prof: { nA, nB, ns } });
      if (state.snapsP.length > 120) state.snapsP.shift();
    }
  }
}
function loop(ts) {
  requestAnimationFrame(loop);
  const fdt = state.lastFrame ? Math.min((ts - state.lastFrame) / 1000, 0.1) : 1 / 60;
  state.lastFrame = ts;
  if (!state.sim) return;
  const volOn = state.sim.d === 3 && state.latView === 'vol' && KVol.ok && $('page-sim').classList.contains('active');
  if (!state.playing) { if (volOn && KVol.spin(fdt)) drawLattice(); return; }
  if (volOn) KVol.spin(fdt);
  step(fdt); redraw();
}

/* ============================================================
   ПАНЕЛЬ i · ҐРАТКА
   ============================================================ */
const offLat = document.createElement('canvas');
function hexRgb(h) { const n = parseInt(h.slice(1), 16); return [(n >> 16) & 255, (n >> 8) & 255, n & 255]; }
function sliceRows() { const s = state.sim; if (s.d === 2) return [...Array(s.R).keys()]; const z = Math.min(state.zSlice, s.Lz - 1); return [...Array(s.Ly).keys()].map(y => y + s.Ly * z); }
function drawLattice() {
  const s = state.sim;
  const vol = s.d === 3 && state.latView === 'vol' && KVol.ok;
  $('latCanvas').hidden = vol; $('volCanvas').hidden = !vol; $('volOverlay').hidden = !vol;
  $('volBar').hidden = !vol; $('sliceBar').hidden = !(s.d === 3 && !vol); $('latView').hidden = s.d !== 3;
  if (vol) return drawVolume();
  drawSlice(sliceRows());
}
function drawVolume() {
  const s = state.sim, r = state.rec[state.rec.length - 1];
  const span = Math.max(0.03 * s.t, 200);
  const ev = state.showEvents && s.kind === 'couple' ? s.events.filter(e => s.t - e.t <= span).map(e => ({ x: e.x, y: e.y % s.Ly, z: Math.floor(e.y / s.Ly), ann: e.ann, age: (s.t - e.t) / span })) : [];
  const res = KVol.draw(s, { show: state.volShow, cA: COL.A, cB: COL.B, cV: COL.V, mk: COL.mk, bg: cssv('--surface') || '#f5f5f7', markers: s.kind === 'couple', xTheory: state.P ? state.P.man.xm : NaN, events: ev });
  if (!res) return;
  const { ctx, dpr } = res;
  ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  const L1 = [`t = ${fmtT(s.t)}`, `⟨n⟩ = ${fmtN((r.njA * s.nA + r.njB * s.nB) / s.N, 3)} стрибків на атом`, `${s.Lx}×${s.Ly}×${s.Lz}, N_V = ${s.nV}`];
  if (s.kind === 'couple') L1.push(`стоки: −${s.annih} / +${s.created}`);
  const maxW = ctx.canvas.width - 24 * dpr, lines = []; let cur = '';
  for (const p of L1) { const t = cur ? cur + ' · ' + p : p; if (ctx.measureText(t).width > maxW && cur) { lines.push(cur); cur = p; } else cur = t; }
  lines.push(cur);
  if (!window.LAB_EXPORT) { // статус і легенда не йдуть у PNG
    let yy = 10 * dpr; ctx.fillStyle = cssv('--text-mute');
    for (const l of lines) { ctx.fillText(l, 12 * dpr, yy); yy += 17 * dpr; }
    if (s.kind === 'couple') {
      ctx.fillStyle = COL.mk; ctx.fillText(`■ маркери: x_K = ${fmtN(r.xK, 3)} (σ_K = ${fmtN(r.sd, 2)})`, 12 * dpr, yy); yy += 17 * dpr;
      ctx.fillStyle = COL.man; ctx.fillText(`□ теорія Меннінга: x_K = ${fmtN(r.xKman, 3)}`, 12 * dpr, yy);
    }
  }
}
function drawSlice(rows) {
  const s = state.sim, c = $('latCanvas'), dpr = window.devicePixelRatio || 1, nR = rows.length, rowPos = new Map(rows.map((q, i) => [q, i]));
  let W = 0; for (let y = 0; y < s.R; y++) W = Math.max(W, s.len[y]);
  const Wd = Math.max(W, s.Lx) + 2;
  const cssW = c.offsetWidth || 1000, narrow = cssW < 760, padT = 24, padB = narrow ? 40 : 22;
  const cell = Math.max(2, Math.min(12, (cssW - 20) / Wd));
  const cssH = Math.round(nR * cell + padT + padB);
  if (Math.abs((parseFloat(c.style.height) || 0) - cssH) > 1) c.style.setProperty('height', cssH + 'px', 'important');
  resizeCanvas(c);
  const ctx = c.getContext('2d');
  ctx.fillStyle = cssv('--surface') || '#f5f5f7'; ctx.fillRect(0, 0, c.width, c.height);
  // піксель на вузол, потім масштаб
  offLat.width = Wd; offLat.height = nR;
  const oc = offLat.getContext('2d'), img = oc.createImageData(Wd, nR), d = img.data;
  const cA = hexRgb(COL.A), cB = hexRgb(COL.B), cVv = hexRgb(COL.V), bg = hexRgb('#ffffff');
  for (let y = 0; y < nR; y++) {
    const L = s.len[rows[y]], base = rows[y] * s.Lmax;
    for (let x = 0; x < Wd; x++) {
      const o = 4 * (y * Wd + x); let col, al = 255;
      if (x >= L) { col = bg; al = 0; }
      else { const a = s.grid[base + x]; col = a < 0 ? cVv : s.type[a] === 0 ? cA : cB; }
      d[o] = col[0]; d[o + 1] = col[1]; d[o + 2] = col[2]; d[o + 3] = al;
    }
  }
  oc.putImageData(img, 0, 0);
  const ox = Math.round((cssW - Wd * cell) / 2) * dpr, oy = padT * dpr, cw = cell * dpr;
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(offLat, ox, oy, Wd * cw, nR * cw);
  // стінка ліворуч
  if (s.kind === 'couple') { ctx.fillStyle = cssv('--text'); ctx.fillRect(ox - 3 * dpr, oy, 3 * dpr, nR * cw); }
  if (s.kind === 'couple') {
    // початкова межа
    const X = x => ox + x * cw;
    ctx.strokeStyle = cssv('--text-mute'); ctx.setLineDash([2 * dpr, 3 * dpr]); ctx.lineWidth = 1 * dpr;
    ctx.beginPath(); ctx.moveTo(X(s.Lx / 2), oy - 6 * dpr); ctx.lineTo(X(s.Lx / 2), oy + nR * cw + 4 * dpr); ctx.stroke(); ctx.setLineDash([]);
    // події стоків
    if (state.showEvents && s.events.length) {
      const span = Math.max(0.03 * s.t, 200);
      for (const e of s.events) {
        const age = (s.t - e.t) / span; if (age > 1 || !rowPos.has(e.y)) continue;
        ctx.globalAlpha = 0.85 * (1 - age);
        ctx.strokeStyle = e.ann ? '#ffffff' : '#22c55e'; ctx.lineWidth = 1.6 * dpr;
        ctx.beginPath(); ctx.arc(X(e.x + 0.5), oy + (rowPos.get(e.y) + 0.5) * cw, Math.max(2.5 * dpr, cw * 0.9), 0, 2 * Math.PI); ctx.stroke();
      }
      ctx.globalAlpha = 1;
    }
    // маркери по рядах: ламана «площина Кіркендала»
    ctx.strokeStyle = COL.mk; ctx.lineWidth = Math.max(1.5 * dpr, cw * 0.28);
    ctx.beginPath();
    for (let y = 0; y < nR; y++) { const xx = X(s.bnd[rows[y]]); ctx.moveTo(xx, oy + y * cw); ctx.lineTo(xx, oy + (y + 1) * cw); if (y + 1 < nR) ctx.lineTo(X(s.bnd[rows[y + 1]]), oy + (y + 1) * cw); }
    ctx.stroke();
    const mk = s.marker();
    ctx.fillStyle = COL.mk; ctx.beginPath(); const mx = X(s.Lx / 2 + mk.xK);
    ctx.moveTo(mx, oy - 2 * dpr); ctx.lineTo(mx - 5 * dpr, oy - 10 * dpr); ctx.lineTo(mx + 5 * dpr, oy - 10 * dpr); ctx.closePath(); ctx.fill();
    if (state.P) { const tx = X(state.P.man.xm); ctx.fillStyle = COL.man; ctx.beginPath(); ctx.moveTo(tx, oy + nR * cw + 2 * dpr); ctx.lineTo(tx - 5 * dpr, oy + nR * cw + 10 * dpr); ctx.lineTo(tx + 5 * dpr, oy + nR * cw + 10 * dpr); ctx.closePath(); ctx.fill(); }
  }
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
  const r = state.rec[state.rec.length - 1];
  let cap = `t = ${fmtT(s.t)} · ⟨n⟩ = ${fmtN((r.njA * s.nA + r.njB * s.nB) / s.N, 3)} стрибків на атом` + (narrow ? '' : ` · ${s.d === 3 ? `${s.Lx}×${s.Ly}×${s.Lz}, шар z = ${Math.min(state.zSlice, s.Lz - 1)}` : `${s.Lx}×${s.Ly} вузлів`}, N_V = ${s.nV}`);
  if (s.kind === 'couple' && !narrow) cap += ` · стоки: −${s.annih} / +${s.created}`;
  if (!window.LAB_EXPORT) ctx.fillText(cap, ox, oy - 8 * dpr);
  if (s.kind === 'couple' && !window.LAB_EXPORT) {
    const mkT = `▼ маркери: x_K = ${fmtN(r.xK, 3)}`, thT = `▲ теорія Меннінга: x_K = ${fmtN(r.xKman, 3)}`;
    ctx.textBaseline = 'top';
    if (narrow) {
      ctx.textAlign = 'left'; ctx.fillStyle = COL.mk; ctx.fillText(mkT, ox, oy + nR * cw + 6 * dpr);
      ctx.fillStyle = COL.man; ctx.fillText(thT, ox, oy + nR * cw + 21 * dpr);
    } else {
      ctx.textAlign = 'right'; ctx.textBaseline = 'bottom'; ctx.fillStyle = COL.mk; ctx.fillText(mkT, ox + Wd * cw, oy - 8 * dpr);
      ctx.textBaseline = 'top'; ctx.fillStyle = COL.man; ctx.fillText(thT, ox + Wd * cw, oy + nR * cw + 6 * dpr);
    }
  }
}

/* ============================================================
   ПАНЕЛЬ iv · ПРОФІЛЬ
   ============================================================ */
function tAx() { const s = state.sim; return Math.max(state.endless ? s.t * 1.15 : state.tMax, s.t, 1e-3); }
function drawProfile() {
  const s = state.sim, P = beginPlot($('profGraph')), { ctx, dpr } = P;
  if (s.kind === 'alloy') return drawFt(P);
  const p = s.profile(), L = s.Lx;
  let W = 0; for (let x = 0; x < s.Lmax; x++) if (p.ns[x] > 0) W = x + 1;
  const xsT = [...Array(L).keys()].map(j => j + 0.5);
  if (state.profView === 'x') {
    setGraphInfo('prof', 'g_prof_x'); setTitle('profTitle', 'профіль складу · x<sub>A</sub>(x)');
    const r = state.rec[state.rec.length - 1];
    const txt = `x_K: симуляція ${fmtN(r.xK, 3)} · Меннінг ${fmtN(r.xKman, 3)} · середнє поле ${fmtN(r.xKmf, 3)} · ідеальні стоки ${fmtN(r.xKid, 3)}`;
    const A = axes(P, { xMin: 0, xMax: Math.max(W, L), yMin: -0.02, yMax: 1.06 + 0.075 * noteLineCount(P, txt), xLabel: 'x (вузли, лабораторна система)', yLabel: 'x_A', yTicks: [0, 0.25, 0.5, 0.75, 1] });
    clip(P, A);
    vline(ctx, A, L / 2, cssv('--text-mute'), [2 * dpr, 3 * dpr], 0.7);
    line(ctx, xsT, Array.from(state.P.ideal.atomFrac()), A.X, A.Y, COL.ideal, 1.3 * dpr, [7 * dpr, 3 * dpr, 2 * dpr, 3 * dpr]);
    line(ctx, xsT, Array.from(state.P.mf.atomFrac()), A.X, A.Y, COL.mf, 1.4 * dpr, [5 * dpr, 4 * dpr]);
    line(ctx, xsT, Array.from(state.P.man.atomFrac()), A.X, A.Y, COL.man, 2 * dpr);
    for (let x = 0; x < W; x++) { const n = p.nA[x] + p.nB[x]; if (n > 0) dot(ctx, A.X(x + 0.5), A.Y(p.nA[x] / n), 1.9 * dpr, 'rgba(0,102,204,0.78)'); }
    vline(ctx, A, L / 2 + r.xK, COL.mk, [], 0.9);
    vline(ctx, A, state.P.man.xm, COL.man, [4 * dpr, 3 * dpr], 0.9);
    ctx.restore();
    noteWrap(P, A, txt);
    setHTML('profLegend', legendHTML([
      { color: COL.sim, dot: true, text: 'симуляція' }, { color: COL.man, text: 'Меннінг, те саме k', info: 'obs_man' },
      { color: COL.mf, dash: 'dashed', text: 'середнє поле', info: 'obs_mf' }, { color: COL.ideal, dash: 'dashed', text: 'ідеальні стоки', info: 'obs_ideal' },
      { color: COL.mk, text: 'маркери', info: 'obs_xk' }]));
  } else {
    setGraphInfo('prof', 'g_prof_v'); setTitle('profTitle', 'профіль вакансій · c<sub>V</sub>(x)');
    const ceq = s.cVeq, cvT = k => Array.from(state.P[k].cA, (a, j) => 1 - a - state.P[k].cB[j]);
    const th = cvT('man'), thm = cvT('mf');
    const bin = 4, pts = [];
    for (let x0 = 0; x0 < W; x0 += bin) { let m = 0, n = 0; for (let x = x0; x < Math.min(x0 + bin, W); x++) { m += state.vEMA[x]; n++; } pts.push([x0 + n / 2, m / n]); }
    const all = th.concat(thm, pts.map(q => q[1])).filter(Number.isFinite);
    const yMax = Math.max(...all, ceq * 1.6) * 1.15;
    const A = axes(P, { xMin: 0, xMax: Math.max(W, L), yMin: 0, yMax, xLabel: 'x (вузли, лабораторна система)', yLabel: 'c_V' });
    clip(P, A);
    hline(ctx, A, ceq, COL.ref, [2 * dpr, 3 * dpr], 0.8);
    vline(ctx, A, L / 2, cssv('--text-mute'), [2 * dpr, 3 * dpr], 0.6);
    line(ctx, xsT, thm, A.X, A.Y, COL.mf, 1.4 * dpr, [5 * dpr, 4 * dpr]);
    line(ctx, xsT, th, A.X, A.Y, COL.man, 2 * dpr);
    for (const [x, v] of pts) dot(ctx, A.X(x), A.Y(v), 2.4 * dpr, 'rgba(38,38,43,0.8)');
    ctx.restore();
    noteWrap(P, A, `точки — середнє по ${bin} площинах і за останні ~15 % часу · у площині в середньому ${fmtN(ceq * s.R, 2)} вакансії`);
    setHTML('profLegend', legendHTML([
      { color: COL.V, dot: true, text: 'симуляція' }, { color: COL.man, text: 'Меннінг, те саме k', info: 'obs_man' },
      { color: COL.mf, dash: 'dashed', text: 'середнє поле', info: 'obs_mf' }, { color: COL.ref, dash: 'dotted', text: 'рівноважна c_V' }]));
  }
}
function drawFt(P) {
  const { ctx, dpr } = P, s = state.sim, R = state.rec.filter(r => r.t > 0 && r.njB > 0.5);
  setGraphInfo('prof', 'g_f_t'); setTitle('profTitle', 'збіжність кореляційних факторів · f<sub>i</sub>(t)');
  const F = manningF(state.xA, 1, nuB(), F0());
  const tMin = R.length ? R[0].t : 1, tMax = Math.max(tAx(), tMin * 10);
  const A = axes(P, { xMin: tMin, xMax: tMax, yMin: 0, yMax: 1.05, logX: true, xLabel: 't', yLabel: 'f', yTicks: [0, 0.25, 0.5, 0.75, 1] });
  clip(P, A);
  hline(ctx, A, F0(), COL.ref, [2 * dpr, 3 * dpr], 0.8);
  hline(ctx, A, F.fA, COL.sim, [6 * dpr, 4 * dpr], 0.9); hline(ctx, A, F.fB, COL.simB, [6 * dpr, 4 * dpr], 0.9);
  line(ctx, R.map(r => r.t), R.map(r => r.r2A / r.njA), A.X, A.Y, COL.sim, 2 * dpr);
  line(ctx, R.map(r => r.t), R.map(r => r.r2B / r.njB), A.X, A.Y, COL.simB, 2 * dpr);
  ctx.restore();
  noteWrap(P, A, `Меннінг: f_A = ${fmtN(F.fA, 4)}, f_B = ${fmtN(F.fB, 4)} · чиста ґратка f₀ = ${fmtN(F0(), 4)}`);
  setHTML('profLegend', legendHTML([
    { color: COL.sim, text: 'f_A — симуляція' }, { color: COL.simB, text: 'f_B — симуляція' },
    { color: COL.ref, dash: 'dashed', text: 'наближення Меннінга' }, { color: COL.ref, dash: 'dotted', text: state.d === 3 ? 'f₀ = 0.6531 (проста кубічна)' : 'f₀ = 1/(π − 1)' }]));
}

/* ============================================================
   ПАНЕЛЬ v · КІНЕТИКА
   ============================================================ */
function drawKin() {
  const s = state.sim, P = beginPlot($('kinGraph')), { ctx, dpr } = P;
  const R = state.rec;
  if (s.kind === 'alloy') {
    setGraphInfo('kin', 'g_kin_msd'); setTitle('kinTitle', 'середній квадрат зміщення · ⟨R<sub>i</sub>²⟩(t)');
    const Rr = R.filter(r => r.t > 0 && r.r2B > 0);
    const F = manningF(state.xA, 1, nuB(), F0()), DA = s.cVeq * F.fA, DB = s.cVeq * nuB() * F.fB;
    const tMin = Rr.length ? Rr[0].t : 1, tMax = Math.max(tAx(), tMin * 10);
    const vals = Rr.flatMap(r => [r.r2A, r.r2B]).concat([2 * s.d * DA * tMax, 2 * s.d * DB * tMin]).filter(v => v > 0);
    const A = axes(P, { xMin: tMin, xMax: tMax, yMin: Math.max(Math.min(...vals) * 0.5, 1e-3), yMax: Math.max(...vals) * 2, logX: true, logY: true, xLabel: 't', yLabel: '⟨R²⟩' });
    clip(P, A);
    const ts = [tMin, tMax];
    line(ctx, ts, ts.map(t => 2 * s.d * DA * t), A.X, A.Y, COL.sim, 1.3 * dpr, [6 * dpr, 4 * dpr]);
    line(ctx, ts, ts.map(t => 2 * s.d * DB * t), A.X, A.Y, COL.simB, 1.3 * dpr, [6 * dpr, 4 * dpr]);
    for (const r of Rr) { dot(ctx, A.X(r.t), A.Y(r.r2A), 1.7 * dpr, 'rgba(0,102,204,0.75)'); dot(ctx, A.X(r.t), A.Y(r.r2B), 1.7 * dpr, 'rgba(212,144,42,0.85)'); }
    ctx.restore();
    noteWrap(P, A, 'нахил 1 у подвійних логарифмах: ⟨R²⟩ ∝ t');
    setHTML('kinLegend', legendHTML([{ color: COL.sim, dot: true, text: 'атоми A' }, { color: COL.simB, dot: true, text: 'атоми B' }, { color: COL.ref, dash: 'dashed', text: `${2 * s.d}D_i*t, Меннінг` }]));
    return;
  }
  setGraphInfo('kin', 'g_kin_xk'); setTitle('kinTitle', 'зсув маркерів · x<sub>K</sub>(√t)');
  const sq = Math.sqrt(tAx());
  const vals = R.flatMap(r => [r.xK, r.xKman, r.xKmf, r.xKid]).filter(Number.isFinite);
  const m = Math.max(1, ...vals.map(Math.abs)) * 1.12;
  const neg = vals.reduce((a, b) => a + b, 0) <= 0;
  const A = axes(P, { xMin: 0, xMax: sq, yMin: neg ? -m : -0.15 * m, yMax: neg ? 0.15 * m : m, xLabel: '√t', yLabel: 'x_K (вузли)' });
  clip(P, A);
  hline(ctx, A, 0, COL.ref, [2 * dpr, 3 * dpr], 0.7);
  const xs = R.map(r => Math.sqrt(r.t));
  line(ctx, xs, R.map(r => r.xKid), A.X, A.Y, COL.ideal, 1.3 * dpr, [7 * dpr, 3 * dpr, 2 * dpr, 3 * dpr]);
  line(ctx, xs, R.map(r => r.xKmf), A.X, A.Y, COL.mf, 1.4 * dpr, [5 * dpr, 4 * dpr]);
  line(ctx, xs, R.map(r => r.xKman), A.X, A.Y, COL.man, 2 * dpr);
  const stepR = Math.max(1, Math.floor(R.length / 400));
  for (let i = 0; i < R.length; i += stepR) dot(ctx, A.X(xs[i]), A.Y(R[i].xK), 1.8 * dpr, 'rgba(220,38,38,0.75)');
  ctx.restore();
  noteWrap(P, A, kVal() === 0 ? 'стоків немає: кількість вузлів у рядах стала, ґратка нерухома, маркери стоять · помаранчева — що дали б ідеальні стоки' : nuB() < 1 ? 'маркери рухаються до швидшого компонента A (ліворуч) · за ідеальних стоків x_K ∝ √t — пряма' : 'ν_A = ν_B: потоки атомів зрівноважені, маркери на місці');
  setHTML('kinLegend', legendHTML([
    { color: COL.mk, dot: true, text: 'симуляція', info: 'obs_xk' }, { color: COL.man, text: 'Меннінг, те саме k', info: 'obs_man' },
    { color: COL.mf, dash: 'dashed', text: 'середнє поле', info: 'obs_mf' }, { color: COL.ideal, dash: 'dashed', text: 'ідеальні стоки', info: 'obs_ideal' }]));
}

/* ============================================================
   ПАНЕЛЬ vi · КОЕФІЦІЄНТИ ДИФУЗІЇ
   ============================================================ */
function pava(y) {                    // ізотонічна регресія (незростаюча послідовність), «злиття сусідніх порушників»
  const v = [], w = [], n = []; 
  for (let i = 0; i < y.length; i++) {
    v.push(y[i]); w.push(1); n.push(1);
    while (v.length > 1 && v[v.length - 2] < v[v.length - 1]) {
      const a = v.pop(), wa = w.pop(), na = n.pop(), k = v.length - 1;
      v[k] = (v[k] * w[k] + a * wa) / (w[k] + wa); w[k] += wa; n[k] += na;
    }
  }
  const out = new Float64Array(y.length); let p = 0;
  for (let k = 0; k < v.length; k++) for (let j = 0; j < n[k]; j++) out[p++] = v[k];
  return out;
}
/* D̃ з прямого потоку за вікно [t₁ ≈ 0.7t, t]. Хордовий метод: профіль (середнє двох знімків)
   робиться монотонним (ізотонічна регресія), для кожного біна складу [x₁, x₂] беруться площини між
   точками перетину, і D̃ = −⟨J⟩·Δx/Δc. Так немає великого зміщення від ділення на шумний локальний градієнт
   (на теоретичному профілі метод дає 1 ± 0.03). Той самий метод застосовується до знімків розв'язку Меннінга. */
function measuredDtilde(S = state.snaps) {
  const s = state.sim; if (S.length < 3 || s.t <= 0) return [];
  const cur = S[S.length - 1]; let i1 = 0;
  for (let i = 0; i < S.length; i++) if (S[i].t <= 0.7 * cur.t) i1 = i;
  const old = S[i1], dt = cur.t - old.t; if (!(dt > 0) || old.t <= 0) return [];
  const W = Math.min(cur.cum.length, old.cum.length) - 1;
  const cA = new Float64Array(W), xa = new Float64Array(W);
  for (let x = 0; x < W; x++) {
    const f = p => p.ns[x] > 0 ? p.nA[x] / p.ns[x] : 0, g = p => (p.nA[x] + p.nB[x]) > 0 ? p.nA[x] / (p.nA[x] + p.nB[x]) : 0;
    cA[x] = 0.5 * (f(cur.prof) + f(old.prof)); xa[x] = 0.5 * (g(cur.prof) + g(old.prof));
  }
  const C = pava(Array.from(cA)), X = pava(Array.from(xa));
  // потік через грань між площинами x−1 і x (лаб. система, на один ряд)
  const J = x => -(cur.cum[x] - old.cum[x]) / (dt * s.R);
  const cross = lev => { for (let x = 1; x < W; x++) if (X[x - 1] >= lev && X[x] < lev) return x - 1 + (X[x - 1] - lev) / (X[x - 1] - X[x]); return NaN; };
  const edges = [0.06, 0.15, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 0.94], out = [];
  for (let b = 0; b + 1 < edges.length; b++) {
    const xL = cross(edges[b + 1]), xR = cross(edges[b]);           // профіль спадає: більший склад ліворуч
    if (!(xR - xL >= 2)) continue;
    const f0 = Math.ceil(xL + 0.5), f1 = Math.floor(xR + 0.5);      // грані між центрами площин
    if (f1 - f0 < 1) continue;
    let sj = 0, n = 0; for (let f = f0; f <= f1; f++) { sj += J(f); n++; }
    const iL = Math.max(0, f0 - 1), iR = Math.min(W - 1, f1);
    const dC = C[iR] - C[iL], dx = iR - iL;
    if (!(dC < 0)) continue;
    out.push([0.5 * (edges[b] + edges[b + 1]), -(sj / n) * dx / dC, n]);
  }
  return out;
}
function pdeDtilde(Pd) {               // ефективний D̃ з розв'язку (той самий спосіб: потік / градієнт)
  const L = Pd.L, out = [];
  Pd.fluxes();
  for (let f = 1; f < L; f++) {
    const g = Pd.cA[f] - Pd.cA[f - 1]; if (Math.abs(g) < 1e-3) continue;
    const xa = 0.5 * (Pd.cA[f] / (Pd.cA[f] + Pd.cB[f]) + Pd.cA[f - 1] / (Pd.cA[f - 1] + Pd.cB[f - 1]));
    let v = 0; if (Pd.ideal) v = -(Pd.JA[f] + Pd.JB[f]) / (1 - Pd.ceq); else { let sum = 0; for (let j = 0; j < f; j++) sum += Pd.k * ((1 - Pd.cA[j] - Pd.cB[j]) - Pd.ceq); v = -sum; }
    const up = v > 0 ? f - 1 : f, J = Pd.JA[f] + v * Pd.cA[up];
    const D = -J / g; if (D > 0 && xa > 0.02 && xa < 0.98) out.push([xa, D]);
  }
  return out.sort((a, b) => a[0] - b[0]);
}
function drawD() {
  const s = state.sim, P = beginPlot($('dGraph')), { ctx, dpr } = P;
  const nb = nuB(), cV = s.cVeq;
  const xs = [...Array(97).keys()].map(i => 0.02 + 0.96 * i / 96);
  if (s.kind === 'alloy') {
    setGraphInfo('d', 'g_f_c'); setTitle('dTitle', 'кореляційні фактори Меннінга · f<sub>i</sub>(x<sub>A</sub>)');
    const A = axes(P, { xMin: 0, xMax: 1, yMin: 0, yMax: 1.05, xLabel: 'x_A', yLabel: 'f', yTicks: [0, 0.25, 0.5, 0.75, 1] });
    clip(P, A);
    hline(ctx, A, F0(), COL.ref, [2 * dpr, 3 * dpr], 0.8);
    line(ctx, xs, xs.map(x => manningF(x, 1, nb, F0()).fA), A.X, A.Y, COL.sim, 2 * dpr);
    line(ctx, xs, xs.map(x => manningF(x, 1, nb, F0()).fB), A.X, A.Y, COL.simB, 2 * dpr);
    const r = state.rec[state.rec.length - 1];
    if (r.njA > 0.5) dot(ctx, A.X(state.xA), A.Y(r.r2A / r.njA), 5 * dpr, COL.sim, '#fff', 1.5 * dpr);
    if (r.njB > 0.5) dot(ctx, A.X(state.xA), A.Y(r.r2B / r.njB), 5 * dpr, COL.simB, '#fff', 1.5 * dpr);
    ctx.restore();
    noteWrap(P, A, `ν_A/ν_B = ${RATIOS[state.ratioIdx]} · лінії — Меннінг, кружки — симуляція при x_A = ${fmtN(state.xA, 2)}`);
    setHTML('dLegend', legendHTML([{ color: COL.sim, text: 'f_A (Меннінг)' }, { color: COL.simB, text: 'f_B (Меннінг)' }, { color: COL.ref, dash: 'dotted', text: 'f₀ чистої ґратки' }, { color: COL.sim, dot: true, text: 'виміряно' }]));
    return;
  }
  setGraphInfo('d', 'g_d_c'); setTitle('dTitle', 'коефіцієнт взаємної дифузії · D̃(x<sub>A</sub>)');
  const dk = xs.map(x => diffCoefs(x, cV, 1, nb, 'manning', F0()).darken), dmf = xs.map(x => diffCoefs(x, cV, 1, nb, 'mf', F0()).darken), dnp = xs.map(x => diffCoefs(x, cV, 1, nb, 'manning', F0()).np);
  const meas = measuredDtilde(), pd = pdeDtilde(state.P.man), pdS = measuredDtilde(state.snapsP);
  const all = dk.concat(dmf, dnp, meas.map(m => m[1]), pd.map(q => q[1])).filter(v => v > 0);
  const A = axes(P, { xMin: 0, xMax: 1, yMin: Math.min(...all) * 0.6, yMax: Math.max(...all) * 1.6, logY: true, xLabel: 'x_A', yLabel: 'D̃' });
  clip(P, A);
  line(ctx, xs, dmf, A.X, A.Y, COL.mf, 1.3 * dpr, [5 * dpr, 4 * dpr]);
  line(ctx, xs, dk, A.X, A.Y, COL.ideal, 1.6 * dpr, [7 * dpr, 3 * dpr, 2 * dpr, 3 * dpr]);
  line(ctx, xs, dnp, A.X, A.Y, COL.np, 1.6 * dpr, [2 * dpr, 3 * dpr]);
  line(ctx, pd.map(q => q[0]), pd.map(q => q[1]), A.X, A.Y, COL.man, 2 * dpr);
  for (const [c, D] of pdS) dot(ctx, A.X(c), A.Y(D), 4.2 * dpr, null, COL.man, 1.6 * dpr);
  for (const [c, D] of meas) dot(ctx, A.X(c), A.Y(D), 3.2 * dpr, 'rgba(0,102,204,0.85)', '#fff', 1 * dpr);
  ctx.restore();
  noteWrap(P, A, meas.length ? 'точки — потік атомів A через площини за останні ~30 % часу, поділений на перепад складу в біні' : 'точки з\'являться, коли зона дифузії стане ширшою за кілька площин');
  setHTML('dLegend', legendHTML([
    { color: COL.sim, dot: true, text: 'симуляція (потік / перепад складу)' }, { color: COL.man, text: 'Меннінг з тим самим k: миттєвий' }, { color: COL.man, dot: true, text: '… і оброблений так само, як симуляція' },
    { color: COL.ideal, dash: 'dashed', text: 'Даркен–Меннінг (ідеальні стоки)' }, { color: COL.np, dash: 'dotted', text: 'Нернст–Планк (без стоків, c_V = c_V^eq)' },
    { color: COL.mf, dash: 'dashed', text: 'Даркен, середнє поле' }]));
}

/* ============================================================
   СПОСТЕРЕЖЕННЯ І ПЕРЕВІРКИ
   ============================================================ */
function updateStats() {
  const s = state.sim, r = state.rec[state.rec.length - 1], html = [];
  html.push(stat('t', 'час, одиниці 1/ν_A', fmtT(s.t), 'exact'));
  if (s.kind === 'couple') {
    html.push(stat('x<sub>K</sub>', 'зсув маркерів', fmtN(r.xK, 3), 'exact'));
    html.push(stat('x<sub>K</sub>', 'Меннінг, те саме k', fmtN(r.xKman, 3)));
    html.push(stat('x<sub>K</sub>/√t', 'параболічна стала', s.t > 0 ? fmtN(r.xK / Math.sqrt(s.t), 3) : '—'));
    html.push(stat('σ<sub>K</sub>', 'шорсткість площини маркерів', fmtN(r.sd, 3)));
    html.push(stat('N<sub>V</sub>', 'вакансій зараз / на початку', `${s.nV} / ${state.nV0}`));
    html.push(stat('стоки', 'поглинуто / народжено', `${s.annih} / ${s.created}`));
    const L = kVal() > 0 ? Math.sqrt(vacancyD(0.5, 1, nuB(), F0()) / kVal()) : Infinity;
    html.push(stat('ℓ', '= √(D<sub>V</sub>/k), пробіг вакансії', Number.isFinite(L) ? fmtN(L, 2) : '∞'));
  } else {
    const F = manningF(state.xA, 1, nuB(), F0());
    html.push(stat('f<sub>A</sub>', '= ⟨R²⟩/⟨n⟩a²', r.njA > 0.5 ? fmtN(r.r2A / r.njA, 4) : '—', 'exact'));
    html.push(stat('f<sub>B</sub>', '= ⟨R²⟩/⟨n⟩a²', r.njB > 0.5 ? fmtN(r.r2B / r.njB, 4) : '—', 'exact'));
    html.push(stat('f<sub>A</sub>', 'Меннінг', fmtN(F.fA, 4)));
    html.push(stat('f<sub>B</sub>', 'Меннінг', fmtN(F.fB, 4)));
    html.push(stat('D<sub>A</sub>*', `= ⟨R²⟩/${2 * s.d}t`, s.t > 0 ? fmtN(r.r2A / (2 * s.d * s.t), 3) : '—'));
    html.push(stat('D<sub>B</sub>*', `= ⟨R²⟩/${2 * s.d}t`, s.t > 0 ? fmtN(r.r2B / (2 * s.d * s.t), 3) : '—'));
    html.push(stat('⟨n<sub>A</sub>⟩, ⟨n<sub>B</sub>⟩', 'стрибків на атом', `${fmtN(r.njA, 3)} · ${fmtN(r.njB, 3)}`));
  }
  setHTML('statGrid', html.join(''));
}
function updateChecks() {
  const s = state.sim, r = state.rec[state.rec.length - 1], rows = [];
  const add = (q, meas, th, z, note) => rows.push({ q, meas, th, z, note });
  if (!(s.t > 0)) { setHTML('checkBody', '<tr><td colspan="4" class="muted">натисніть «Старт»</td></tr>'); return; }
  // збереження атомів — точно
  let nA = 0, nB = 0; const p = s.profile(); for (let x = 0; x < s.Lmax; x++) { nA += p.nA[x]; nB += p.nB[x]; }
  add('N<sub>A</sub>, N<sub>B</sub>', `${nA}, ${nB}`, `${state.nA0}, ${state.nB0}`, nA === state.nA0 && nB === state.nB0 ? 0 : 9, 'атоми не народжуються й не зникають: стоки змінюють лише кількість вузлів');
  if (s.kind === 'couple') {
    const xm = r.xKman, sg = r.sd / Math.sqrt(s.R) * 1.6 + 0.15 + 0.08 * Math.abs(xm);
    add('x<sub>K</sub> — зсув маркерів', fmtN(r.xK, 3), fmtN(xm, 3) + ' (Меннінг)', Math.abs(r.xK - xm) / sg,
      `та сама потужність стоків k; допуск враховує шум стоків (σ<sub>K</sub>/√L<sub>y</sub>) і ~8 % похибки самого наближення Меннінга в 2D`);
    add('x<sub>K</sub>, середнє поле', fmtN(r.xK, 3), fmtN(r.xKmf, 3), NaN,
      Math.abs(r.xKmf) > 1 ? `без кореляцій зсув був би в ${fmtN(r.xKmf / (r.xK || 1e-9), 2)} раза більшим — кореляції стрибків суттєві` : 'без кореляцій');
    if (nuB() < 1 && kVal() > 0) add('напрям зсуву', r.xK < 0 ? 'ліворуч' : 'праворуч', 'ліворуч, до A', r.xK < 0 ? 0 : (Math.abs(r.xK) < 3 * r.sd / Math.sqrt(s.R) + 0.3 ? 1 : 5), 'маркери рухаються до швидшого компонента: з його боку атомів іде більше, ніж приходить, і там поглинаються вакансії');
    if (kVal() === 0) add('x<sub>K</sub> без стоків', fmtN(r.xK, 3), '0', r.xK === 0 ? 0 : 9, 'без стоків кількість вузлів у кожному ряду стала — ґратка нерухома');
    // профіль: rms відхилення від Меннінга в зоні дифузії
    const th = state.P.man.atomFrac(); let s2 = 0, n2 = 0, s2m = 0; const thm = state.P.mf.atomFrac();
    for (let x = 0; x < s.Lx; x++) { const n = p.nA[x] + p.nB[x]; if (n < 8) continue; const xa = p.nA[x] / n; if (th[x] < 0.02 || th[x] > 0.98) continue; const v = th[x] * (1 - th[x]) / n + 1e-9; s2 += (xa - th[x]) ** 2 / v; s2m += (xa - thm[x]) ** 2 / v; n2++; }
    if (n2 >= 4) {
      const chi = s2 / n2, chim = s2m / n2;
      add('χ²/точку, профіль x<sub>A</sub>', fmtN(chi, 3), '≈ 1 (Меннінг)', Math.max(0, chi - 1) / (Math.sqrt(2 / n2) + 0.25), `${n2} площин у зоні дифузії, біноміальний шум; для середнього поля χ² = ${fmtN(chim, 3)}`);
    }
    // D̃ з прямого потоку (хордовий метод) проти розв'язку Меннінга, обробленого тим самим способом
    const meas = measuredDtilde(), pd = measuredDtilde(state.snapsP);
    if (meas.length >= 3 && pd.length) {
      let sl = 0, n = 0; for (const [c, D] of meas) { const q = pd.find(z => Math.abs(z[0] - c) < 1e-9); if (q) { sl += Math.log(D / q[1]); n++; } }
      if (n >= 3) { const ratio = Math.exp(sl / n); add('D̃ з потоку / Меннінг', fmtN(ratio, 3), '1', Math.abs(Math.log(ratio)) / (0.35 / Math.sqrt(n) + 0.06 + (RATIOS[state.ratioIdx] >= 20 ? 0.25 : 0)),
        `ефективний D̃ поточного стану; симуляцію і знімки розв'язку Меннінга оброблено однаково (ті самі моменти, вікно часу й біни складу); середнє геометричне по ${n} бінах; в одному прогоні розкид ±15 %` + (RATIOS[state.ratioIdx] >= 20 ? '; при ν_A/ν_B ≥ 20 саме наближення Меннінга помітно неточне' : '')); }
    }
    const dv = s.nV - state.nV0;
    add('N<sub>V</sub> − N<sub>V</sub>(0)', String(dv), '≈ 0', Math.abs(dv) / (3 * Math.sqrt(state.nV0) + 2), 'сумарний надлишок вакансій спадає як e<sup>−kt</sup> і на початку нульовий');
  } else {
    const F = manningF(state.xA, 1, nuB(), F0());
    for (const [nm, r2, nj, fth, Nn] of [['A', r.r2A, r.njA, F.fA, s.nA], ['B', r.r2B, r.njB, F.fB, s.nB]]) {
      if (!(nj > 0.5) || Nn < 20) continue;
      const f = r2 / nj, stat_ = f * 1.8 / Math.sqrt(Nn) + (1 - f) * 3 / Math.max(nj, 1);
      const pure = RATIOS[state.ratioIdx] === 1, dil = state.xA <= 0.05 || state.xA >= 0.95;
      const minority = nm === 'A' ? state.xA <= 0.05 : state.xA >= 0.95;
      const big = RATIOS[state.ratioIdx] >= 20, sys = pure ? (state.d === 3 ? 0.015 : 0.005) * fth : dil ? (state.d === 3 ? 0.05 : 0.02) * fth : (big ? 0.3 : 0.15) * fth;
      add(`f<sub>${nm}</sub>`, fmtN(f, 4), fmtN(fth, 4) + (pure || dil ? '' : ' (набл.)'), Math.abs(f - fth) / (stat_ + sys),
        (pure ? (state.d === 3 ? 'ν_A = ν_B: чиста ґратка, f₀ = 0.6531; при c_V = 0.02 виміряне f на ~1 % вище — кілька вакансій біля атома послаблюють кореляції' : 'ν_A = ν_B: чиста ґратка, f₀ = 1/(π − 1) точно')
          : dil ? (minority ? (state.d === 2 ? 'розбавлена межа: для домішки формула Меннінга точна — усі стрибки вакансії довкола неї мають частоту розчинника' : 'розбавлена межа: для домішки на простій кубічній ґратці формула Меннінга майже точна (~5 %)') : 'розчинник у розбавленому сплаві: формула Меннінга майже точна')
          : (state.d === 3 ? `наближення Меннінга; у концентрованому сплаві на простій кубічній ґратці воно завищує f: f_A на ~14 %, f_B на ~8 % при ν_A/ν_B = 10` : `наближення Меннінга; у концентрованому 2D-сплаві воно завищує f: на 10–15 % при ν_A/ν_B = 10, до ~30 % при 100`)) + (nj < 30 ? ' · ще встановлюється' : ''));
    }
    add('N<sub>V</sub>', String(s.nV), String(state.nV0), s.nV === state.nV0 ? 0 : 9, 'стоків немає — кількість вакансій стала');
  }
  setHTML('checkBody', rows.map(q => `<tr><td>${q.q}</td><td style="${zcls(q.z)}">${q.meas}</td><td>${q.th}</td><td class="muted">${q.note}</td></tr>`).join(''));
  setHTML('checkCaption', 'Колір — орієнтовний індикатор, а не строгий статистичний тест: відхилення ділиться на наближену оцінку розкиду (зелений &lt; 2σ, жовтий &lt; 3.5σ, червоний більше); сірий — величина подана для порівняння, без оцінки. Наближення Меннінга не точне, тож його відомий систематичний внесок закладено в допуск. Одиниці: a = 1, час — 1/ν<sub>A</sub>.');
}
function updateProgress() {
  const s = state.sim;
  const pct = Math.min(100, 100 * s.t / state.tMax);
  const head = state.done ? '<b>Розрахунок завершено.</b> ' : '';
  const span = state.endless ? `t = <b>${fmtT(s.t)}</b> · без зупинки (кінець досліду t<sub>max</sub> = ${fmtT(state.tMax)})` : `t = <b>${fmtT(s.t)}</b> з ${fmtT(state.tMax)} · прогрес ${pct.toFixed(0)} %`;
  setHTML('progressLine', head + span + ` · ${fmtN(s.attempts, 3)} спроб, ${fmtN(s.jumps, 3)} стрибків`);
}
function updateNotes() {
  const lg = [`<span><span class="sw" style="background:${COL.A}"></span>A (швидкий)</span>`, `<span><span class="sw" style="background:${COL.B}"></span>B (повільний)</span>`, `<span><span class="sw" style="background:${COL.V}"></span>вакансія</span>`];
  if (state.start === 'couple') lg.push(`<span><span class="sw" style="background:${COL.mk}"></span>маркери</span>`);
  if (state.start === 'couple' && state.showEvents) lg.push(`<span><span class="sw" style="background:#fff;border:1.5px solid #9a9aa0"></span>вакансію поглинуто</span>`, `<span><span class="sw" style="background:#22c55e"></span>вакансію народжено</span>`);
  setHTML('latLegend', lg.join(''));
  $('latTitle').textContent = state.start === 'couple' ? 'дифузійна пара A | B' : 'однорідний сплав';
  $('latSub').textContent = state.start === 'couple' ? '· лабораторна система, ліва стінка нерухома' : '· періодичні межі';
  $('showEvents').parentElement.style.display = state.start === 'couple' ? '' : 'none';
  $('profToggle').style.display = state.start === 'couple' ? '' : 'none';
}
function redraw() { if (!state.sim) return; drawLattice(); drawProfile(); drawKin(); drawD(); updateStats(); updateChecks(); updateProgress(); attachLegendTips(); }

/* ============================================================
   КЕРУВАННЯ
   ============================================================ */
function syncControls() {
  startDD && startDD.setValue(state.start);
  document.querySelectorAll('#latView button').forEach(b => b.classList.toggle('active', b.dataset.v === state.latView));
  document.querySelectorAll('#volShow button').forEach(b => b.classList.toggle('active', b.dataset.v === state.volShow));
  $('z_slider').max = CROSS[3][1] - 1; $('z_slider').value = state.zSlice; $('sliceNote').textContent = `z = ${state.zSlice} з ${CROSS[3][1]} · ряди y = 0…${CROSS[3][0] - 1}; x_K — середнє по всьому зразку`;
  $('volNote').textContent = { A: 'атоми A суцільні, B — напівпрозорі', B: 'атоми B суцільні, A — напівпрозорі', both: 'усі атоми суцільні — видно лише поверхню', vac: 'атоми ледь видні — видно вакансії й плівку маркерів' }[state.volShow];
  $('ratio_slider').value = state.ratioIdx; $('ratio_val').textContent = RATIOS[state.ratioIdx];
  $('k_slider').value = state.kIdx; $('k_val').textContent = kVal() === 0 ? '0 (стоків немає)' : fmtN(kVal(), 2);
  $('L_slider').max = curSizes().length - 1; $('L_slider').value = Math.min(state.Lidx, curSizes().length - 1); $('L_val').textContent = Lcur();
  { const sz = curSizes(), Ls = $('L_slider'); Ls.dataset.lo = sz[0]; Ls.dataset.hi = sz[sz.length - 1];
    const rr = Ls.parentElement.querySelector('.slider-range'); if (rr) { rr.children[0].textContent = sz[0]; rr.children[1].textContent = sz[sz.length - 1]; } }
  dimDD && dimDD.setValue(String(state.d));
  $('endless').checked = state.endless; $('endlessCard').classList.toggle('on', state.endless);
  $('cV_slider').value = state.cV; $('cV_val').textContent = state.cV.toFixed(3);
  $('xA_slider').value = state.xA; $('xA_val').textContent = state.xA.toFixed(2);
  $('speed_slider').value = state.speedIdx; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×';
 
  const alloy = state.start === 'alloy';
  $('blk_k').style.opacity = alloy ? 0.4 : 1; $('k_slider').disabled = alloy;
  $('blk_xA').style.opacity = alloy ? 1 : 0.4; $('xA_slider').disabled = !alloy;
  applyLocks();
}
function toCustom() { if (state.scen !== 'custom') { state.scen = 'custom'; scenDD.setValue('custom'); } state.tMax = defaultTmax(); }
let scenDD, dimDD, startDD;
/* Після «Старт» фізичні параметри, сценарій, вимірність і початковий стан заблоковані,
   щоб дослід не можна було змінити посеред прогону; розблоковує їх лише «Скинути»
   (пауза — ні). Швидкість часу, режим часу і перемикачі виглядів лишаються доступними. */
const LOCKABLE = ['ratio', 'k', 'L', 'cV', 'xA'];
const LOCK_REASON = 'Змінюється лише до старту. Натисніть «Скинути».';
function applyLocks() {
  if (!state.paramsLocked) return;
  for (const k of LOCKABLE) {
    const sl = $(k + '_slider'), blk = $('blk_' + k);
    if (sl) sl.disabled = true;
    if (blk) { blk.style.opacity = 0.4; blk.classList.add('is-locked'); blk.title = LOCK_REASON; }
  }
  for (const d of [scenDD, dimDD, startDD]) if (d) { d.setDisabled(true); d.element.title = LOCK_REASON; }
}
function setParamsLocked(locked) {
  state.paramsLocked = locked;
  if (locked) { applyLocks(); return; }
  for (const k of LOCKABLE) {
    const sl = $(k + '_slider'), blk = $('blk_' + k);
    if (sl) sl.disabled = false;
    if (blk) { blk.style.opacity = ''; blk.classList.remove('is-locked'); blk.title = ''; }
  }
  for (const d of [scenDD, dimDD, startDD]) if (d) { d.setDisabled(false); d.element.title = ''; }
  syncControls(); // повертає вимкнення k (сплав) і x_A (пара)
}
function applyScenario(v) {
  const p = SCENARIOS.find(q => q.value === v);
  state.scen = v; scenDD && scenDD.setValue(v);
  if (p.start) {
    state.start = p.start; state.ratioIdx = RATIOS.indexOf(p.ratio); state.kIdx = KS.indexOf(p.k);
    state.cV = p.cV; state.Lidx = SIZES_D[state.d].indexOf(p.L[state.d]); if (p.xA !== undefined) state.xA = p.xA;
    state.tMax = defaultTmax();
  }
  state.playing = false; updateStatusPill();
  syncControls(); makeSim(false);
}
function download(href, name) { const a = document.createElement('a'); a.download = name; a.href = href; a.click(); }
function exportCSV() {
  const s = state.sim;
  const head = [`# Модель 6.2 (ефект Кіркендала): старт=${s.kind}, d=${s.d}, Lx=${s.Lx}, Ly=${s.Ly}, Lz=${s.Lz}, nuA=1, nuB=${nuB()}, k=${s.k}, cV=${fmtN(s.cVeq, 4)}, xA=${s.kind === 'alloy' ? state.xA : '-'}`,
    `# seed=${state.seed}, алгоритм: стрибки — Ґіллеспі + sfc32; стоки — детерміновано кожні 0.5/ν_max, зсув ряду, кінетика першого порядку по площинах; версія 6.2-r1`,
    '# одиниці: a = 1, час 1/ν_A; xK — зсув маркерів (вузли); xK_man, xK_mf, xK_ideal — теорія'];
  const rows = state.rec.map(r => [r.t, r.xK, r.sd, r.xKman ?? '', r.xKmf ?? '', r.xKid ?? '', r.nV, r.annih, r.created, r.r2A, r.njA, r.r2B, r.njB].join(','));
  const url = URL.createObjectURL(new Blob([head.join('\n') + '\nt,xK,sd_rows,xK_man,xK_mf,xK_ideal,NV,annihilated,created,R2_A,n_A,R2_B,n_B\n' + rows.join('\n')], { type: 'text/csv' }));
  download(url, `kirkendall_6_2_${state.scen}.csv`); setTimeout(() => URL.revokeObjectURL(url), 1000);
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
  if (!sections.length) return;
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
  $('startBtn').addEventListener('click', () => { if (state.done) makeSim(true); state.playing = true; setParamsLocked(true); updateStatusPill(); });
  $('pauseBtn').addEventListener('click', () => { state.playing = false; updateStatusPill(); redraw(); });
  $('resetBtn').addEventListener('click', () => { state.playing = false; setParamsLocked(false); updateStatusPill(); makeSim(true); });
  $('csvBtn').addEventListener('click', exportCSV);
  $('seedInput') && $('seedInput').addEventListener('change', () => { const v = Math.floor(+$('seedInput').value); if (v > 0) { state.seed = v; state.playing = false; updateStatusPill(); makeSim(false); } });
  $('endless').addEventListener('change', () => { state.endless = $('endless').checked; if (state.endless && state.done) state.done = false; syncControls(); updateProgress(); });
  $('showEvents').addEventListener('change', () => { state.showEvents = $('showEvents').checked; updateNotes(); drawLattice(); });
  document.querySelectorAll('#profToggle button').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('#profToggle button').forEach(x => x.classList.toggle('active', x === b)); state.profView = b.dataset.v; drawProfile();
  }));
  $('pngLatBtn').addEventListener('click', () => {
    if ($('volCanvas').hidden) { download(window.labExportShot ? labExportShot($('latCanvas'), redraw) : $('latCanvas').toDataURL(), 'kirkendall_lattice.png'); return; }
    window.LAB_EXPORT = true; drawLattice(); // кадр без підказок і статусних рядків
    const a = $('volCanvas'), b = $('volOverlay'), cv = document.createElement('canvas'); cv.width = a.width; cv.height = a.height;
    const cx = cv.getContext('2d'); cx.drawImage(a, 0, 0); cx.drawImage(b, 0, 0);
    window.LAB_EXPORT = false; drawLattice();
    download(window.labCropPNG ? labCropPNG(cv) : cv.toDataURL(), 'kirkendall_volume.png');
  });
  document.querySelectorAll('#latView button').forEach(b => b.addEventListener('click', () => { state.latView = b.dataset.v; syncControls(); drawLattice(); }));
  document.querySelectorAll('#volShow button').forEach(b => b.addEventListener('click', () => { state.volShow = b.dataset.v; syncControls(); drawLattice(); }));
  $('volAuto').addEventListener('change', () => { KVol.cam.auto = $('volAuto').checked; });
  $('z_slider').addEventListener('input', () => { state.zSlice = +$('z_slider').value; syncControls(); drawLattice(); });
  const pngs = { pngProfBtn: 'profGraph', pngKinBtn: 'kinGraph', pngDBtn: 'dGraph' };
  for (const [b, c] of Object.entries(pngs)) $(b).addEventListener('click', () => download(window.labExportShot ? labExportShot($(c), redraw) : $(c).toDataURL(), `kirkendall_${c}.png`));
  const live = (id, set) => {
    $(id).addEventListener('input', () => { set(+$(id).value); syncControls(); });
    $(id).addEventListener('change', () => { toCustom(); syncControls(); state.playing = false; updateStatusPill(); makeSim(false); });
  };
  live('ratio_slider', v => { state.ratioIdx = v; });
  live('k_slider', v => { state.kIdx = v; });
  live('L_slider', v => { state.Lidx = v; });
  live('cV_slider', v => { state.cV = v; });
  live('xA_slider', v => { state.xA = v; });
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; syncControls(); });
  initGraphTips();
  attachInfoTooltips();
  window.addEventListener('resize', () => redraw());
}
function mountDropdowns() {
  scenDD = buildCustomDropdown({ options: SCENARIOS, value: state.scen, onChange: v => { if (v !== 'custom') applyScenario(v); else { state.scen = 'custom'; updateNotes(); } } });
  $('scenMount').appendChild(scenDD.element);
  dimDD = buildCustomDropdown({ options: DIM_OPTIONS, value: String(state.d), onChange: v => {
    const nd = +v; if (nd === state.d) return;
    if (nd === 3) KVol.reset();
    if (state.scen !== 'custom') { state.d = nd; applyScenario(state.scen); return; }  // той самий сценарій у новій вимірності
    const frac = state.Lidx / (SIZES_D[state.d].length - 1);
    state.d = nd; state.Lidx = Math.round(frac * (SIZES_D[nd].length - 1));
    toCustom(); syncControls(); state.playing = false; updateStatusPill(); makeSim(false);
  } });
  $('dimMount').appendChild(dimDD.element);
  startDD = buildCustomDropdown({ options: START_OPTIONS, value: state.start, onChange: v => {
    if (v === state.start) return;
    state.start = v; if (state.start === 'alloy') state.Lidx = 0; toCustom(); syncControls(); state.playing = false; updateStatusPill(); makeSim(false);
  } });
  $('startMount').appendChild(startDD.element);
}

KVol.init($('volCanvas'), $('volOverlay'), () => { if (!state.playing) drawLattice(); });
bindUI(); mountDropdowns(); applyScenario('kirk'); setupDocsToc(); requestAnimationFrame(loop);

(function () {
  const btn = document.createElement('button');
  btn.type = 'button'; btn.className = 'to-top'; btn.setAttribute('aria-label', 'Нагору'); btn.innerHTML = '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 19V5"/><path d="M5 12l7-7 7 7"/></svg>';
  document.body.appendChild(btn);
  btn.addEventListener('click', () => window.scrollTo({ top: 0, behavior: 'smooth' }));
  const upd = () => btn.classList.toggle('show', window.scrollY > 700);
  window.addEventListener('scroll', upd, { passive: true }); upd();
})();
