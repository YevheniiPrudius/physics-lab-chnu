'use strict';
/* ============================================================
   ДВИГУН МОДЕЛІ 1.4 · КІНЕТИКА ДОМЕННОЇ СТРУКТУРИ
   ============================================================ */

/* ---------- ГВЧ: xoshiro128** + SplitMix32 ---------- */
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

/* ---------- Точні рівноважні величини 2D Ізінга (J = k_B = 1) ---------- */
const TC = 2 / Math.log(1 + Math.SQRT2);
function agm(a, b) { for (let i = 0; i < 60 && Math.abs(a - b) > 1e-15 * a; i++) { const an = (a + b) / 2; b = Math.sqrt(a * b); a = an; } return a; }
function ellK(k) { return Math.PI / (2 * agm(1, Math.sqrt(Math.max(0, 1 - k * k)))); }
function exactU(T) {
  if (T <= 1e-6) return -2;
  const K = 1 / T, th = Math.tanh(2 * K), k = Math.min(2 * Math.sinh(2 * K) / Math.cosh(2 * K) ** 2, 1 - 1e-16);
  return -(1 / th) * (1 + (2 / Math.PI) * (2 * th * th - 1) * ellK(k));
}
function exactM(T) {
  if (T >= TC) return 0;
  if (T <= 1e-6) return 1;
  return Math.pow(1 - Math.pow(Math.sinh(2 / T), -4), 0.125);
}

/* ---------- 2D FFT (radix-2, на місці) ---------- */
/* Змішано-основне ШПФ (Кулі–Тьюкі з довільними простими множниками) для будь-якого n:
   розмір сітки L не мусить бути степенем двійки (повзунок іде з кроком 2).
   Вхід переставляється за «обернутими» цифрами змішаної основи, далі етапи метелика
   з основою p для кожного простого множника n. Для n = 2^k це звичайне радикс-2 ШПФ. */
class FFT2 {
  constructor(n) {
    this.n = n;
    const f = []; let m = n;
    for (let p = 2; p * p <= m; p++) while (m % p === 0) { f.push(p); m /= p; }
    if (m > 1) f.push(m);
    this.fac = f;
    // перестановка: останній етап (основа f[K−1]) збирає f[K−1] підпослідовностей із кроком f[K−1]
    const perm = (idx, k) => {
      if (k === 0) return idx;
      const p = f[k - 1], out = [];
      for (let q = 0; q < p; q++) out.push(...perm(idx.filter((_, i) => i % p === q), k - 1));
      return out;
    };
    this.perm = Int32Array.from(perm([...Array(n).keys()], f.length));
    this.cos = new Float64Array(n); this.sin = new Float64Array(n);
    for (let i = 0; i < n; i++) { this.cos[i] = Math.cos(2 * Math.PI * i / n); this.sin[i] = Math.sin(2 * Math.PI * i / n); }
    const pm = Math.max(...f, 2);
    this.ar = new Float64Array(pm); this.ai = new Float64Array(pm);
    this.tr = new Float64Array(n); this.ti = new Float64Array(n);
    this.br = new Float64Array(n); this.bi = new Float64Array(n);
    this.pow2 = (n & (n - 1)) === 0;                 // для 2^k — швидший радикс-2 на місці
    // великий простий множник (наприклад, 298 = 2·149): алгоритм Блюстейна через згортку довжини 2^k
    if (!this.pow2 && Math.max(...f) > 13) {
      let M = 1; while (M < 2 * n - 1) M <<= 1;
      const sub = new FFT2(M); this.blu = sub;
      this.wr = new Float64Array(n); this.wi = new Float64Array(n);       // b_k = e^{iπk²/n}
      for (let k = 0; k < n; k++) { const a = Math.PI * ((k * k) % (2 * n)) / n; this.wr[k] = Math.cos(a); this.wi[k] = Math.sin(a); }
      const mk = sgn => { const r = new Float64Array(M), i = new Float64Array(M);
        for (let k = 0; k < n; k++) { r[k] = this.wr[k]; i[k] = sgn * this.wi[k]; if (k) { r[M - k] = r[k]; i[M - k] = i[k]; } }
        sub.fft1r2(r, i, false); return [r, i]; };
      this.Bf = mk(1); this.Bi = mk(-1);
      this.cr = new Float64Array(M); this.ci = new Float64Array(M);
    }
  }
  fft1blu(re, im, inverse) {
    const n = this.n, M = this.blu.n, cr = this.cr, ci = this.ci, wr = this.wr, sg = inverse ? 1 : -1;
    const wi = this.wi, [Br, Bi] = inverse ? this.Bi : this.Bf;
    cr.fill(0); ci.fill(0);
    for (let j = 0; j < n; j++) {                     // x_j · b̄_j (для оберненого — b_j)
      const c = wr[j], d = sg * wi[j];
      cr[j] = re[j] * c - im[j] * d; ci[j] = re[j] * d + im[j] * c;
    }
    this.blu.fft1r2(cr, ci, false);
    for (let k = 0; k < M; k++) { const a = cr[k] * Br[k] - ci[k] * Bi[k], b = cr[k] * Bi[k] + ci[k] * Br[k]; cr[k] = a; ci[k] = b; }
    this.blu.fft1r2(cr, ci, true);
    for (let k = 0; k < n; k++) {
      const c = wr[k], d = sg * wi[k], a = cr[k] / M, b = ci[k] / M;
      re[k] = a * c - b * d; im[k] = a * d + b * c;
    }
  }
  fft1(re, im, inverse) {
    if (this.pow2) return this.fft1r2(re, im, inverse);
    if (this.blu) return this.fft1blu(re, im, inverse);
    const n = this.n, perm = this.perm, C = this.cos, S = this.sin, sg = inverse ? 1 : -1;
    const xr = this.br, xi = this.bi, ar = this.ar, ai = this.ai;
    for (let i = 0; i < n; i++) { xr[i] = re[perm[i]]; xi[i] = im[perm[i]]; }
    let m = 1;
    for (const p of this.fac) {
      const g = m * p, tw = n / g, tp = n / p;
      for (let st = 0; st < n; st += g) {
        for (let k = 0; k < m; k++) {
          for (let q = 0; q < p; q++) {             // поворотні множники W_g^{qk}
            const idx = st + k + q * m, e = (q * k * tw) % n;
            const wr = C[e], wi = sg * S[e], vr = xr[idx], vi = xi[idx];
            ar[q] = vr * wr - vi * wi; ai[q] = vr * wi + vi * wr;
          }
          if (p === 2) {
            const o0 = st + k, o1 = o0 + m;
            xr[o0] = ar[0] + ar[1]; xi[o0] = ai[0] + ai[1]; xr[o1] = ar[0] - ar[1]; xi[o1] = ai[0] - ai[1];
          } else {
            for (let r = 0; r < p; r++) {           // p-точкове ДПФ
              let sr = 0, si = 0;
              for (let q = 0; q < p; q++) { const e = ((q * r) % p) * tp, wr = C[e], wi = sg * S[e]; sr += ar[q] * wr - ai[q] * wi; si += ar[q] * wi + ai[q] * wr; }
              xr[st + k + r * m] = sr; xi[st + k + r * m] = si;
            }
          }
        }
      }
      m = g;
    }
    for (let i = 0; i < n; i++) { re[i] = xr[i]; im[i] = xi[i]; }
  }
  fft1r2(re, im, inverse) {
    const n = this.n, perm = this.perm, C = this.cos, S = this.sin, sg = inverse ? 1 : -1;
    for (let i = 0; i < n; i++) { const j = perm[i]; if (j > i) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; } }
    for (let size = 2; size <= n; size <<= 1) {
      const half = size >> 1, step = n / size;
      for (let i = 0; i < n; i += size) {
        for (let j = 0, k = 0; j < half; j++, k += step) {
          const wr = C[k], wi = sg * S[k], a = i + j, b = a + half;
          const xr = re[b] * wr - im[b] * wi, xi = re[b] * wi + im[b] * wr;
          re[b] = re[a] - xr; im[b] = im[a] - xi; re[a] += xr; im[a] += xi;
        }
      }
    }
  }
  // 2D: рядки, потім стовпці. inverse ділить на n².
  run(re, im, inverse) {
    const n = this.n, tr = this.tr, ti = this.ti;
    for (let y = 0; y < n; y++) {
      const o = y * n;
      for (let x = 0; x < n; x++) { tr[x] = re[o + x]; ti[x] = im[o + x]; }
      this.fft1(tr, ti, inverse);
      for (let x = 0; x < n; x++) { re[o + x] = tr[x]; im[o + x] = ti[x]; }
    }
    for (let x = 0; x < n; x++) {
      for (let y = 0; y < n; y++) { tr[y] = re[y * n + x]; ti[y] = im[y * n + x]; }
      this.fft1(tr, ti, inverse);
      for (let y = 0; y < n; y++) { re[y * n + x] = tr[y]; im[y * n + x] = ti[y]; }
    }
    if (inverse) { const s = 1 / (n * n); for (let i = 0; i < n * n; i++) { re[i] *= s; im[i] *= s; } }
  }
}

/* ---------- СИМУЛЯЦІЯ ---------- */
const STAB_A_CH = 2;        // стабілізація для Кана–Хілларда (≥ max f''/2 = 1)
// Для Аллена–Кана стабілізацію НЕ застосовано: множник (1 + a·dt) сповільнює повільну
// динаміку меж у (1 + a·dt) разів (перевірено тестом краплі), а схема з a = 0 стійка при dt < 1.

class DomainSim {
  constructor() { this.L = 0; }

  init(o) {
    // o: {L, dyn, ic, T, m0, R0frac, dt, h}  (ic — початкова умова)
    Object.assign(this, o);
    const L = this.L, N = L * L;
    this.N = N;
    this.lattice = (this.dyn === 'glauber' || this.dyn === 'kawasaki');
    this.conserved = (this.dyn === 'kawasaki' || this.dyn === 'ch');
    this.time = 0; this.steps = 0;
    this.fft = new FFT2(L);
    this.bufRe = new Float64Array(N); this.bufIm = new Float64Array(N);
    // сусіди
    this.nR = new Int32Array(N); this.nL = new Int32Array(N); this.nU = new Int32Array(N); this.nD = new Int32Array(N);
    for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      const i = y * L + x;
      this.nR[i] = y * L + (x + 1) % L; this.nL[i] = y * L + (x - 1 + L) % L;
      this.nD[i] = ((y + 1) % L) * L + x; this.nU[i] = ((y - 1 + L) % L) * L + x;
    }
    // Спектральний лапласіан: −∇² → |k|² = kₓ² + k_y² (фізичні хвильові числа, k = 2πn/(L·h)).
    // Так похідні обчислюються точно для всіх гармонік сітки (Yoon et al. 2020, рівн. 11);
    // п'ятиточкова різниця 4 − 2cos kₓh − 2cos k_yh недооцінює великі k і «закріплює» межі
    // на грубій сітці (тест краплі при h = 1: 0.91 від −2π замість 0.96).
    this.h = this.lattice ? 1 : (this.h || 0.5);        // крок сітки поля в одиницях довжини φ⁴-теорії
    this.lap = new Float64Array(N);
    const kq = 2 * Math.PI / (L * this.h);
    for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      const kx = (x <= L / 2 ? x : x - L) * kq, ky = (y <= L / 2 ? y : y - L) * kq;
      this.lap[y * L + x] = kx * kx + ky * ky;
    }
    this.R0 = this.R0frac * L;
    const cx = L / 2 - 0.5, cy = L / 2 - 0.5;
    if (this.lattice) {
      this.s = new Int8Array(N);
      for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
        const i = y * L + x; let v;
        if (this.ic === 'droplet') v = ((x - cx) ** 2 + (y - cy) ** 2 < this.R0 ** 2) ? -1 : 1;
        else if (this.ic === 'stripe') v = (x >= L / 4 && x < 3 * L / 4) ? -1 : 1;
        else v = rnd() < (1 + this.m0) / 2 ? 1 : -1;
        this.s[i] = v;
      }
      this.recomputeE();
      if (this.dyn === 'kawasaki') this.buildActiveBonds();
    } else {
      this.phi = new Float64Array(N);
      this.phR = new Float64Array(N); this.phI = new Float64Array(N);
      const w = Math.SQRT2 / this.h;               // ширина стінки √2 у фізичних одиницях → у вузлах
      for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
        const i = y * L + x; let v;
        if (this.ic === 'droplet') v = Math.tanh((Math.hypot(x - cx, y - cy) - this.R0) / w);
        else if (this.ic === 'stripe') v = Math.tanh((x + 0.5 - L / 4) / w) * Math.tanh((x + 0.5 - 3 * L / 4) / w);   // усередині −1, як на ґратці
        else v = this.m0 + 0.1 * (2 * rnd() - 1);
        this.phi[i] = v;
      }
      this.phR.set(this.phi); this.phI.fill(0);
      this.fft.run(this.phR, this.phI, false);
    }
    this.hardBuf = new Int8Array(N); this.clSeen = new Uint8Array(N); this.clStack = new Int32Array(N);
    this.A0 = this.minorityArea();
    this.Ac0 = this.compositionArea();
    this.M0 = this.magnetization();
  }

  /* ---- ґратка ---- */
  recomputeE() {
    const s = this.s, N = this.N; let B = 0, M = 0;
    for (let i = 0; i < N; i++) { M += s[i]; B += s[i] * (s[this.nR[i]] + s[this.nD[i]]); }
    this.E = -B; this.M = M;
  }
  sweepGlauber() {
    const s = this.s, N = this.N, nR = this.nR, nL = this.nL, nU = this.nU, nD = this.nD;
    const T = Math.max(this.T, 1e-9);
    const tab = new Float64Array(10);
    for (let a = 0; a < 2; a++) for (let k = 0; k < 5; k++) {
      const si = a ? 1 : -1, dE = 2 * si * (2 * k - 4);
      tab[a * 5 + k] = 1 / (1 + Math.exp(dE / T));
    }
    let E = this.E, M = this.M;
    for (let n = 0; n < N; n++) {
      const i = (rnd() * N) | 0, si = s[i];
      const nb = s[nR[i]] + s[nL[i]] + s[nU[i]] + s[nD[i]];
      if (rnd() < tab[(si > 0 ? 5 : 0) + ((nb + 4) >> 1)]) { s[i] = -si; E += 2 * si * nb; M -= 2 * si; }
    }
    this.E = E; this.M = M;
  }
  /* ---- Кавасакі без холостих спроб (алгоритм n-кратного шляху, Bortz–Kalos–Lebowitz) ----
     У звичайному алгоритмі N разів за MCS обирається випадковий вузол i і випадковий сусід j;
     кожен зв'язок пробується з частотою 1/2 за MCS і приймається з імовірністю Метрополіса
     min(1, e^(−ΔE/T)). На пізніх стадіях майже всі спроби холості: спіни однакові або обмін
     відхилено. Тут зв'язки з протилежними спінами розкладено за класами ΔE = −12…+20 (крок 4J),
     і кожна подія — це ВЖЕ прийнятий обмін: клас обирається з імовірністю ∝ n_q·w_q, де
     w_q = ½·min(1, e^(−ΔE_q/T)), зв'язок — рівноймовірно в класі, а час до події експоненційний
     із середнім 1/Σ n_q·w_q MCS. Це та сама марковська динаміка (ті самі частоти переходів),
     лише без відхилених спроб. Після обміну перераховуються класи зв'язків у околі пари. */
  buildActiveBonds() {
    const N = this.N, s = this.s;
    this.hN = new Int8Array(N);                                // сума сусідніх спінів, оновлюється при обміні
    for (let k = 0; k < N; k++) this.hN[k] = s[this.nR[k]] + s[this.nL[k]] + s[this.nU[k]] + s[this.nD[k]];
    this.bStamp = new Int32Array(2 * N); this.stamp = 0;
    this.bCls = new Int8Array(2 * N).fill(-1); this.bPos = new Int32Array(2 * N);
    this.cList = []; this.cN = new Int32Array(9);
    for (let q = 0; q < 9; q++) this.cList.push(new Int32Array(2 * N));
    for (let b = 0; b < 2 * N; b++) this.bSet(b);
  }
  bClassOf(b) {
    const s = this.s, i = b >> 1, j = (b & 1) ? this.nD[i] : this.nR[i], si = s[i], sj = s[j];
    if (si === sj) return -1;
    return (2 * si * this.hN[i] + 2 * sj * this.hN[j] + 16) >> 2;   // ΔE = 2sᵢhᵢ + 2sⱼhⱼ + 4 = 4q − 12
  }
  bSet(b) {
    const q = this.bClassOf(b), old = this.bCls[b];
    if (q === old) return;
    if (old >= 0) {                                           // вилучити зі старого класу
      const L = this.cList[old], p = this.bPos[b], last = L[--this.cN[old]];
      L[p] = last; this.bPos[last] = p;
    }
    if (q >= 0) { this.bPos[b] = this.cN[q]; this.cList[q][this.cN[q]++] = b; }
    this.bCls[b] = q;
  }
  bTouch(b) { if (this.bStamp[b] !== this.stamp) { this.bStamp[b] = this.stamp; this.bSet(b); } }
  bSetSite(k) { this.bTouch(2 * k); this.bTouch(2 * k + 1); this.bTouch(2 * this.nL[k]); this.bTouch(2 * this.nU[k] + 1); }
  sweepKawasaki() {
    const s = this.s, nR = this.nR, nL = this.nL, nU = this.nU, nD = this.nD;
    const T = Math.max(this.T, 1e-9), w = new Float64Array(9);
    for (let q = 0; q < 9; q++) { const dE = 4 * q - 12; w[q] = 0.5 * (dE <= 0 ? 1 : Math.exp(-dE / T)); }
    let E = this.E, left = 1;                   // рівно 1 MCS; експоненційний розподіл без пам'яті
    for (;;) {
      let R = 0; for (let q = 0; q < 9; q++) R += this.cN[q] * w[q];
      if (!(R > 1e-300)) break;                 // жодного можливого обміну (наприклад, T = 0 і пастка)
      const tau = -Math.log(1 - rnd()) / R;
      if (tau > left) break;
      left -= tau;
      let x = rnd() * R, q = 0;
      for (; q < 8; q++) { x -= this.cN[q] * w[q]; if (x < 0) break; }
      while (this.cN[q] === 0) q--;            // захист від округлення
      const b = this.cList[q][(rnd() * this.cN[q]) | 0], i = b >> 1, j = (b & 1) ? nD[i] : nR[i];
      const si = s[i], sj = s[j]; s[i] = sj; s[j] = si; E += 4 * q - 12;
      // сума сусідів змінюється в сусідів i (крім j) і сусідів j (крім i)
      const hN = this.hN, di = 2 * sj, dj = 2 * si;           // i: si → sj, j: sj → si
      hN[nR[i]] += di; hN[nL[i]] += di; hN[nU[i]] += di; hN[nD[i]] += di;
      hN[nR[j]] += dj; hN[nL[j]] += dj; hN[nU[j]] += dj; hN[nD[j]] += dj;
      // класи змінюються в зв'язків, що торкаються i, j або їхніх сусідів (кожен — один раз)
      this.stamp++;
      this.bSetSite(i); this.bSetSite(j);
      this.bSetSite(nR[i]); this.bSetSite(nL[i]); this.bSetSite(nU[i]); this.bSetSite(nD[i]);
      this.bSetSite(nR[j]); this.bSetSite(nL[j]); this.bSetSite(nU[j]); this.bSetSite(nD[j]);
    }
    this.E = E;
  }

  /* ---- поле: стабілізована напівнеявна спектральна схема ---- */
  stepField() {
    const N = this.N, dt = this.dt, a = STAB_A_CH, phi = this.phi;
    const fr = this.bufRe, fi = this.bufIm, pr = this.phR, pi = this.phI, lap = this.lap;
    for (let i = 0; i < N; i++) { const p = phi[i]; fr[i] = p * p * p - p; fi[i] = 0; }   // f'(φ)
    this.fft.run(fr, fi, false);
    if (this.dyn === 'ac') {
      // (1 + dt λ) φ̂ⁿ⁺¹ = φ̂ⁿ − dt f̂'   (лапласіан неявно, нелінійність явно)
      for (let i = 0; i < N; i++) {
        const den = 1 + dt * lap[i];
        pr[i] = (pr[i] - dt * fr[i]) / den; pi[i] = (pi[i] - dt * fi[i]) / den;
      }
    } else {
      // Кан–Хілліард: (1 + a dt λ + dt λ²) φ̂ⁿ⁺¹ = (1 + a dt λ) φ̂ⁿ − dt λ f̂'
      for (let i = 0; i < N; i++) {
        const l = lap[i], den = 1 + a * dt * l + dt * l * l, num = 1 + a * dt * l;
        pr[i] = (num * pr[i] - dt * l * fr[i]) / den; pi[i] = (num * pi[i] - dt * l * fi[i]) / den;
      }
    }
    fr.set(pr); fi.set(pi);
    this.fft.run(fr, fi, true);
    phi.set(fr);
  }

  step() {
    if (this.dyn === 'glauber') { this.sweepGlauber(); this.time += 1; }
    else if (this.dyn === 'kawasaki') { this.sweepKawasaki(); this.time += 1; }
    else { this.stepField(); this.time += this.dt; }
    this.steps++;
  }

  /* ---- спостережувані ---- */
  sign(i) { return this.lattice ? this.s[i] : (this.phi[i] >= 0 ? 1 : -1); }
  magnetization() {
    if (this.lattice) return this.M / this.N;
    let m = 0; for (let i = 0; i < this.N; i++) m += this.phi[i]; return m / this.N;
  }
  // довжина з густини меж
  lengthI() {
    if (this.lattice) {
      const d = this.E / this.N - exactU(this.T);
      return d > 1e-9 ? 2 / d : Infinity;
    }
    let walls = 0; const N = this.N, p = this.phi;
    for (let i = 0; i < N; i++) {
      const si = p[i] >= 0;
      if ((p[this.nR[i]] >= 0) !== si) walls++;
      if ((p[this.nD[i]] >= 0) !== si) walls++;
    }
    return walls > 0 ? this.h * N / walls : Infinity;
  }
  // ГЕОМЕТРИЧНА площа краплі: найбільший зв'язний (4-зв'язність, тор) домен фази −1.
  // Для ґратки при T > 0 — на «загартованій» конфігурації (правило більшості за вузлом і чотирма сусідами),
  // щоб не рахувати поодинокі теплові перевороти. Для поля — вузли з φ < 0, площа · h².
  // Це НЕ те саме, що склад: при консервативній динаміці мала крапля може розчинитися
  // в матриці (Гіббс–Томсон), а склад лишиться незмінним.
  minorityArea() {
    const N = this.N, sg = this.hardened(), seen = this.clSeen, st = this.clStack;
    const nR = this.nR, nL = this.nL, nU = this.nU, nD = this.nD;
    seen.fill(0);
    let best = 0;
    for (let i0 = 0; i0 < N; i0++) {
      if (seen[i0] || sg[i0] !== -1) continue;
      let sp = 0, size = 0;
      st[sp++] = i0; seen[i0] = 1;
      while (sp > 0) {
        const i = st[--sp]; size++;
        let j = nR[i]; if (!seen[j] && sg[j] === -1) { seen[j] = 1; st[sp++] = j; }
        j = nL[i];     if (!seen[j] && sg[j] === -1) { seen[j] = 1; st[sp++] = j; }
        j = nU[i];     if (!seen[j] && sg[j] === -1) { seen[j] = 1; st[sp++] = j; }
        j = nD[i];     if (!seen[j] && sg[j] === -1) { seen[j] = 1; st[sp++] = j; }
      }
      if (size > best) best = size;
    }
    return best * this.h * this.h;
  }
  // Склад, виражений як «площа фази −1»: кількість спінів −1 (ґратка) або ∫(1−φ)/2 (поле).
  // Для Кавасакі і Кана–Хілліарда зберігається точно — тому НЕ є мірою розміру краплі.
  compositionArea() {
    if (this.lattice) return this.N * (1 - this.M / this.N) / 2;
    let A = 0; for (let i = 0; i < this.N; i++) A += (1 - this.phi[i]) / 2;
    return A * this.h * this.h;
  }
  // вільна енергія Гінзбурга–Ландау на вузол (функція Ляпунова для AC і CH)
  freeEnergy() {
    if (this.lattice) return this.E / this.N;
    // градієнтний доданок — спектрально, тим самим |k|², що й у схемі (теорема Парсеваля):
    // Σₓ|∇φ|² = (1/N) Σₖ |k|²|φ̂ₖ|²
    const p = this.phi, N = this.N, pr = this.phR, pi = this.phI, lap = this.lap;
    let Fb = 0, Fg = 0;
    for (let i = 0; i < N; i++) { Fb += 0.25 * (1 - p[i] * p[i]) ** 2; Fg += lap[i] * (pr[i] * pr[i] + pi[i] * pi[i]); }
    return (Fb + 0.5 * Fg / N) / N;
  }
  // кількість доменів (кластери одного знаку, 4-зв'язність, тор); для ґратки — лише ≥ minSize
  // Для ґратки при T > 0 домени рахуються на «загартованій» конфігурації: знак суми вузла й чотирьох сусідів
  // (правило більшості) прибирає поодинокі теплові перевороти всередині доменів.
  hardened() {
    const L = this.L, N = this.N, out = this.hardBuf;
    if (!this.lattice) { for (let i = 0; i < N; i++) out[i] = this.phi[i] >= 0 ? 1 : -1; return out; }
    if (this.T <= 0) { out.set(this.s); return out; }
    // правило більшості Majumder & Das: знак суми спіну вузла і чотирьох найближчих сусідів
    const s = this.s, nR = this.nR, nL = this.nL, nU = this.nU, nD = this.nD;
    for (let i = 0; i < N; i++) out[i] = (s[i] + s[nR[i]] + s[nL[i]] + s[nU[i]] + s[nD[i]]) > 0 ? 1 : -1;
    return out;
  }
  // ℓ_d — середня відстань між сусідніми межами вздовж рядків і стовпців «загартованої»
  // конфігурації (перший момент розподілу довжин доменів, Majumder & Das 2010, 2011).
  // Рядок без меж або з однією межею не дає жодного відрізка й пропускається.
  lengthD() {
    const L = this.L, sg = this.hardened();
    let sum = 0, cnt = 0;
    const scan = (base, stride) => {
      let first = -1, prev = -1;
      for (let k = 0; k < L; k++) {
        const a = sg[base + k * stride], b = sg[base + ((k + 1) % L) * stride];
        if (a !== b) { if (prev >= 0) { sum += k - prev; cnt++; } else first = k; prev = k; }
      }
      if (prev >= 0 && prev !== first) { sum += first + L - prev; cnt++; }   // відрізок через періодичну межу
    };
    for (let r = 0; r < L; r++) { scan(r * L, 1); scan(r, L); }
    return cnt ? this.h * sum / cnt : Infinity;
  }
  countDomains(minSize = 4) {
    const N = this.N, sg = this.hardened(), seen = new Uint8Array(N), st = new Int32Array(N);
    let count = 0;
    for (let i0 = 0; i0 < N; i0++) {
      if (seen[i0]) continue;
      const v = sg[i0]; let sp = 0, size = 0;
      st[sp++] = i0; seen[i0] = 1;
      while (sp > 0) {
        const i = st[--sp]; size++;
        let j = this.nR[i]; if (!seen[j] && sg[j] === v) { seen[j] = 1; st[sp++] = j; }
        j = this.nL[i];     if (!seen[j] && sg[j] === v) { seen[j] = 1; st[sp++] = j; }
        j = this.nU[i];     if (!seen[j] && sg[j] === v) { seen[j] = 1; st[sp++] = j; }
        j = this.nD[i];     if (!seen[j] && sg[j] === v) { seen[j] = 1; st[sp++] = j; }
      }
      if (size >= minSize) count++;
    }
    return count;
  }
  // S(k) і C(r) через FFT
  spectra() {
    const L = this.L, N = this.N, re = this.bufRe, im = this.bufIm;
    let mean = 0;
    for (let i = 0; i < N; i++) { re[i] = this.lattice ? this.s[i] : this.phi[i]; mean += re[i]; }
    mean /= N;
    let variance = 0;
    for (let i = 0; i < N; i++) { re[i] -= mean; im[i] = 0; variance += re[i] * re[i]; }
    variance /= N;
    if (!(variance > 1e-12)) {
      // однорідна конфігурація: нормована кореляція не визначена
      this.lastP = new Float64Array(N);
      return { k: [], S: [], r: [], C: [], lS: NaN, lC: NaN, bg: 0, plateau: NaN, variance, mean };
    }
    this.fft.run(re, im, false);
    // потужність
    const P = new Float64Array(N);
    for (let i = 0; i < N; i++) P[i] = (re[i] * re[i] + im[i] * im[i]) / N;
    this.lastP = P;
    // радіальне S(k), k у одиницях 2π/L
    const nk = Math.floor(L / 2);
    const Sk = new Float64Array(nk + 1), Sc = new Float64Array(nk + 1);
    for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      const kx = x <= L / 2 ? x : x - L, ky = y <= L / 2 ? y : y - L;
      const kb = Math.round(Math.hypot(kx, ky));
      if (kb === 0 || kb > nk) continue;
      Sk[kb] += P[y * L + x]; Sc[kb]++;
    }
    const kArr = [], SArr = [];
    for (let b = 1; b <= nk; b++) if (Sc[b]) { kArr.push(2 * Math.PI * b / (L * this.h)); SArr.push(Sk[b] / Sc[b] * this.h * this.h); }
    // фон теплового шуму (лише ґратка при T > 0): незалежні флуктуації дають пласке S ≈ 1 − m₀²
    const bg = (this.lattice && this.T > 0) ? Math.max(0, 1 - exactM(this.T) ** 2) : 0;
    // ⟨k⟩ — перший момент СФЕРИЧНО УСЕРЕДНЕНОГО S(k) з одновимірною мірою dk, k ≤ π/2 (фізичн.: π/2h).
    // Двовимірна міра d²k дала б ∫k·k⁻³·k dk — логарифмічну розбіжність через хвіст Порода,
    // і ефективний показник занижувався б (перевірено: 0.31 замість ≈0.45).
    let s0 = 0, s1 = 0;
    const kc = Math.PI / (2 * this.h);
    for (let b = 0; b < kArr.length; b++) {
      if (kArr[b] > kc) break;
      const v = Math.max(0, SArr[b] - bg * this.h * this.h);
      s0 += v; s1 += v * kArr[b];
    }
    const lS = s1 > 0 ? Math.PI * s0 / s1 : Infinity;     // ℓ_S = π/⟨k⟩ — півперіод, порівнянний з розміром домену
    // C(r) = IFFT(P) / variance, радіальне усереднення
    re.set(P); im.fill(0);
    this.fft.run(re, im, true);
    const nr = Math.floor(L / 2);
    const Cr = new Float64Array(nr + 1), Cc = new Float64Array(nr + 1);
    for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      const dx = x <= L / 2 ? x : L - x, dy = y <= L / 2 ? y : L - y;
      const rb = Math.round(Math.hypot(dx, dy));
      if (rb > nr) continue;
      Cr[rb] += re[y * L + x]; Cc[rb]++;              // IFFT(P) = ⟨φ(x)φ(x+r)⟩ (Вінер–Хінчин)
    }
    const rArr = [], CArr = [];
    const c0 = Cr[0] / Cc[0];
    for (let b = 0; b <= nr; b++) if (Cc[b]) { rArr.push(b * this.h); CArr.push((Cr[b] / Cc[b]) / c0); }
    // ℓ_C — відстань, на якій C(r) спадає до половини доменного плато.
    // Віднімається середнє, тож обчислюється ЗВ'ЯЗАНА кореляція G(r) = ⟨s s'⟩ − m², нормована на G(0).
    // Доменне плато для ґратки: (m_eq(T)² − m²)/(1 − m²); для поля — 1.
    // Якщо плато ≲ 0.05 (система майже однофазна), ℓ_C не визначена.
    // Перший нуль C(r) не використано: хвіст C біля нуля пологий і перетин дуже шумний.
    const plateau = this.lattice ? (exactM(this.T) ** 2 - mean * mean) / Math.max(1 - mean * mean, 1e-12) : 1;
    let lC = plateau > 0.05 ? Infinity : NaN;
    for (let b = 1; plateau > 0.05 && b < CArr.length; b++) {
      const c2 = CArr[b] / plateau;
      if (c2 <= 0.5) { const c1 = b === 1 ? 1 : CArr[b - 1] / plateau; lC = rArr[b - 1] + (rArr[b] - rArr[b - 1]) * (c1 - 0.5) / (c1 - c2); break; }
    }
    return { k: kArr, S: SArr, r: rArr, C: CArr, lS, lC, bg, plateau, variance, mean };
  }
}

if (typeof module !== 'undefined') module.exports = { DomainSim, FFT2, exactU, exactM, TC, seedRNG, rnd };

/* ============================================================
   ДАНІ ІНТЕРФЕЙСУ: динаміки, старти, сценарії, підказки
   ============================================================ */
const DYN_OPTIONS = [
  { value: 'glauber', label: 'Глаубер · ґратка, m не зберігається',
    description: 'Кінетична модель Ізінга: випадковий спін перевертається з імовірністю теплової ванни 1/(1 + e^(ΔE/T)). Параметр порядку не зберігається (модель A). Межі рухаються під дією кривини: ℓ ~ t^(1/2).' },
  { value: 'kawasaki', label: 'Кавасакі · ґратка, m зберігається',
    description: 'Обмін сусідніх протилежних спінів з імовірністю Метрополіса. Намагніченість (склад) зберігається точно (модель B) — ґраткова модель розшарування сплаву. Механізм Ліфшиця–Сльозова: ℓ ~ t^(1/3). Розраховується без холостих спроб (алгоритм n-кратного шляху).' },
  { value: 'ac', label: 'Аллен–Кан · неперервне поле',
    description: 'Рівняння Гінзбурга–Ландау ∂φ/∂t = ∇²φ + φ − φ³ (модель A) — континуальний аналог Глаубера при T = 0. Межа рухається зі швидкістю v = −κ, тож кругла крапля стискається з dA/dt = −2π. Фур\'є-спектральна схема.' },
  { value: 'ch', label: 'Кан–Хілліард · неперервне поле',
    description: 'Рівняння ∂φ/∂t = ∇²(φ³ − φ − ∇²φ) (модель B) — континуальний аналог Кавасакі. Середнє φ зберігається з машинною точністю. Укрупнення через дифузію речовини між доменами: ℓ ~ t^(1/3). Лінійно стабілізована Фур\'є-спектральна схема.' }
];
const IC_OPTIONS = [
  { value: 'quench', label: 'Загартування з хаосу', description: 'Випадкова конфігурація (T = ∞) з середнім m₀ і миттєве охолодження. Утворюється лабіринт доменів, що укрупнюються. Основний режим для вимірювання закону росту та скейлінгу.' },
  { value: 'droplet', label: 'Кругла крапля', description: 'Кругла область фази −1 радіуса R₀ у фазі +1. Для неконсервативної динаміки крапля стискається під дією кривини: площа спадає лінійно, для Аллена–Кана dA/dt = −2π. Для консервативної зберігається склад, а не площа: велика крапля лише округлюється, мала розчиняється в матриці.' },
  { value: 'stripe', label: 'Смуга з плоскими межами', description: 'Смуга фази −1 шириною L/2. Плоска межа не має кривини: при T = 0 вона не рухається — так виглядає застигання. При T > 0 межі ґратки флуктуюють і шорсткішають.' }
];
const L_VALUES = [64, 128, 256, 512];
const TMAX_VALUES = [100, 300, 1000, 3000, 10000, 30000, 100000, 300000];
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];          // множник темпу показу
const SPEED_BASE = 5;                                // 1× = 5 кроків на кадр

/* Сценарії — готові досліди; будь-яка зміна параметра перемикає на «Власні параметри».
   L — розмір сітки (парне число), tmaxIdx — номер у TMAX_VALUES. */
const SCENARIOS = [
  { value: 'g-quench', label: 'Глаубер · ріст доменів ℓ ~ t^1/2',
    description: 'Загартування ґратки Ізінга з хаосу до T = 1 (0.44 T_c). Межі рухаються під дією кривини, лабіринт укрупнюється. Три міри довжини мають дати показник 1/2; у вигляді C(r/ℓ) знімки лягають на одну криву.',
    p: { dyn: 'glauber', ic: 'quench', T: 1.0, m0: 0, L: 300, tmaxIdx: 6, reps: 1 } },
  { value: 'k-quench', label: 'Кавасакі · розшарування ℓ ~ t^1/3',
    description: 'Склад 50:50 при T = 1.8 (0.79 T_c). Укрупнення йде дифузією через об\'єм, ріст повільний: на доступних часах прямий фіт дає ≈ 0.2, а фіт із затравочною довжиною ℓ₀ і аналіз Хюза наближаються до 1/3. Порівняйте кілька прогонів — розкид показника для малої системи близько ±0.05.',
    p: { dyn: 'kawasaki', ic: 'quench', T: 1.8, m0: 0, L: 128, tmaxIdx: 7, reps: 1 } },
  { value: 'k-asym', label: 'Кавасакі · краплі меншості (Оствальд)',
    description: 'Несиметричний склад m₀ = 0.4: фаза меншості утворює окремі краплі. Великі краплі ростуть за рахунок малих через пересичену матрицю — дозрівання Оствальда, ℓ ~ t^(1/3).',
    p: { dyn: 'kawasaki', ic: 'quench', T: 1.8, m0: 0.4, L: 128, tmaxIdx: 7, reps: 1 } },
  { value: 'ac-quench', label: 'Аллен–Кан · лабіринт поля',
    description: 'Неперервне поле φ із випадкового старту біля нуля. Спершу нестійкі моди ростуть експоненційно, потім межі рухаються за кривиною: ℓ ~ t^(1/2), F(t) монотонно спадає.',
    p: { dyn: 'ac', ic: 'quench', m0: 0, L: 256, h: 1, dt: 0.1, tmaxIdx: 5, reps: 1 } },
  { value: 'ch-quench', label: 'Кан–Хілліард · спінодальний розпад',
    description: 'Консервативне поле з середнім 0: спінодальний розпад у взаємопроникний лабіринт, далі укрупнення дифузією ℓ ~ t^(1/3). Середнє φ зберігається точно.',
    p: { dyn: 'ch', ic: 'quench', m0: 0, L: 256, h: 1, dt: 0.5, tmaxIdx: 6, reps: 1 } },
  { value: 'ac-drop', label: 'Аллен–Кан · крапля, dA/dt = −2π',
    description: 'Точний тест руху межі: площа краплі спадає лінійно з універсальною швидкістю 2π, яка не залежить від R₀. Відхилення від 1 у таблиці перевірок — похибка кроку Δt (першого порядку).',
    p: { dyn: 'ac', ic: 'droplet', R0: 0.25, L: 128, h: 0.5, dt: 0.05, tmaxIdx: 3, reps: 1 } },
  { value: 'ch-drop', label: 'Кан–Хілліард · мала крапля розчиняється',
    description: 'Крапля радіуса ≈ 5 у зразку 64 × 64. Біля сильно викривленої межі хімічний потенціал вищий (Гіббс–Томсон), речовина переходить у матрицю, і крапля зникає, хоча склад зберігається точно.',
    p: { dyn: 'ch', ic: 'droplet', R0: 0.08, L: 64, h: 1, dt: 0.5, tmaxIdx: 4, reps: 1 } },
  { value: 'g-stripe', label: 'Глаубер · смуга при T = 0',
    description: 'Дві плоскі межі без кривини при T = 0: жоден спін не може перевернутися з виграшем енергії, і смуга не рухається. Так після загартування до T = 0 приблизно третина прогонів застигає в смугастому стані.',
    p: { dyn: 'glauber', ic: 'stripe', T: 0, L: 128, tmaxIdx: 2, reps: 1 } },
  { value: 'custom', label: 'Власні параметри', description: 'Параметри, змінені вручну. Оберіть динаміку, початковий стан і значення повзунків.' }
];

const PARAM_INFO = {
  L: { title: 'L · розмір сітки', desc: 'Кількість вузлів уздовж сторони. Для поля фізичний розмір дорівнює L·h. Періодичні межі. Закон росту вимірюється лише поки ℓ ≤ L/8 — далі домени відчувають скінченний розмір.', notes: ['512² — повільніше, але довше вікно скейлінгу', 'Будь-яке парне число: ШПФ змішаної основи'] },
  T: { title: 'T · температура (ґратка)', desc: 'Температура загартування в одиницях J/k_B, T_c = 2.269. Для поля не використовується: рівняння Гінзбурга–Ландау тут детерміновані (відповідає T = 0 у зведених одиницях).', formula: 'k_BT_c = 2.269\\,J', notes: ['Глаубер: найчистіший скейлінг при T ≈ 0.3–0.6 T_c', 'T = 0: можливе застигання в смугах', 'Кавасакі: T ≈ 1.4–2.0, нижче атоми майже не рухаються'] },
  m0: { title: 'm₀ · асиметрія старту', desc: 'Середнє значення стартової конфігурації. При m₀ ≠ 0 одна фаза переважає: для неконсервативної динаміки вона швидко захоплює все, для консервативної фаза меншості утворює краплі (механізм Ліфшиця–Сльозова).', formula: 'P(s=+1) = \\frac{1+m_0}{2}', notes: ['Лише старт «Загартування»'] },
  R0: { title: 'R₀ · радіус краплі', desc: 'Радіус початкової краплі як частка розміру системи. Швидкість межі v = −κ = −1/R, тому для Аллена–Кана R² = R₀² − 2t.', formula: 'A(t) = A_0 - 2\\pi t', notes: ['Лише старт «Кругла крапля»'] },
  h: { title: 'h · крок сітки поля', desc: 'Відстань між вузлами в одиницях довжини теорії φ⁴ (ширина стінки √2). Похідні обчислюються спектрально, тож уже h = 1 добре відтворює рух межі; менший h зменшує фізичний розмір L·h.', formula: '-\\nabla^2 \\to |\\mathbf k|^2', notes: ['Лише польові динаміки'] },
  dt: { title: 'Δt · крок часу поля', desc: 'Крок напівнеявної схеми, похибка першого порядку по Δt. Для краплі Аллена–Кана швидкість стискання при Δt = 0.1 становить ≈ 96 % точної, при 0.05 — 98–99 %, при 0.025 — ≈ 99.6 %. Великий крок лишається стійким, але сповільнює межі: при Δt = 0.5 — ≈ 83 %, при 0.9 — ≈ 74 % правильної швидкості. Кан–Хілліард стабілізовано, тому допустимий Δt ≈ 0.5.', notes: ['Аллен–Кан: Δt = 1 — межа лінійної стійкості фаз ±1, тому повзунок обмежено 0.9', 'Кан–Хілліард: стабілізаційний член 2Δt·|k|²'] },

  speed: { title: 'Швидкість часу', desc: '1× — 5 кроків на кадр (sweeps для ґратки, Δt-кроків для поля). Обчислення за кадр обмежені ~30 мс.', notes: ['Не впливає на фізику — лише на темп показу'] },
  obs_lI: { title: 'ℓ_I · з густини меж', desc: 'Ґратка: надлишкова енергія меж відносно рівноважної енергії Онзагера, кожен розірваний зв\'язок коштує 2J. Поле: частка зв\'язків, на яких φ змінює знак.', formula: '\\ell_I = \\frac{2J}{e(t)-u(T)}\\;\\;\\text{або}\\;\\; \\ell_I = \\frac{h}{\\rho_{\\text{меж}}}', notes: ['Найменш шумна міра'] },
  obs_lC: { title: 'ℓ_C · з кореляційної функції', desc: 'Відстань, на якій нормована зв\'язана кореляція C(r) спадає до половини доменного плато. Для ґратки плато (m_eq² − m²)/(1 − m²): тепловий шум усередині доменів і ненульова середня m.', formula: 'C(\\ell_C)/C_{\\text{плато}} = \\tfrac12' },
  obs_lS: { title: 'ℓ_S · зі структурного фактора', desc: 'Перший момент сферично усередненого S(k) з одновимірною мірою dk, k ≤ π/2h. Найчутливіша до скінченного розміру міра.', formula: '\\ell_S = \\frac{\\pi}{\\langle k\\rangle},\\;\\langle k\\rangle = \\frac{\\int kS\\,dk}{\\int S\\,dk}' },
  obs_ld: { title: 'ℓ_d · відстань між межами', desc: 'Середня відстань між сусідніми межами вздовж рядків і стовпців конфігурації без теплового шуму (правило більшості за вузлом і чотирма сусідами) — перший момент розподілу довжин доменів. Для смуги шириною w дає саме w; для лабіринту приблизно вдвічі більша за ℓ_I.', formula: '\\ell_d = \\int \\ell\\,P(\\ell)\\,d\\ell' },
  theory: { title: 'Теоретичний нахил', desc: 'Пряма з нахилом 1/2 (неконсервативна динаміка) або 1/3 (консервативна), проведена через першу точку вікна фіту.' },
  fitline: { title: 'Фіт у вікні', desc: 'Жирний пунктир — фіт ℓ₀ + A·tⁿ у вікні t ≥ 10, ℓ ≤ L/8 для кожної міри. Сірі риски — межі вікна.' },
  g_grow: { title: 'Закон росту ℓ(t)', desc: 'Три або чотири незалежні міри характерного розміру доменів у подвійному логарифмічному масштабі. Якщо скейлінг справджується, усі криві паралельні, а їхній нахил — показник росту n.', formula: '\\ell(t) \\sim t^{\\,n}' },
  g_huse: { title: 'Аналіз Хюза', desc: 'Локальний показник n_eff = d ln ℓ / d ln t як функція 1/ℓ. Поправки до скейлінгу мають вигляд n_eff ≈ n − c/ℓ, тож лінійна екстраполяція до 1/ℓ → 0 дає асимптотичний показник. У вигляді «ℓ − ℓ₀» спершу віднімається затравочна довжина з фіту ℓ₀ + A·tⁿ (Majumder & Das): тоді n_eff майже сталий від ранніх часів.', formula: 'n_{\\text{eff}} = \\frac{d\\ln(\\ell-\\ell_0)}{d\\ln t} \\approx n - \\frac{c}{\\ell-\\ell_0}' },
  g_C: { title: 'Кореляційна функція C(r, t)', desc: 'Зв\'язана кореляція, нормована на доменне плато, у кількох моментах часу. У вигляді C(r/ℓ_C) знімки з режиму скейлінгу лягають на одну криву — структура самоподібна.', formula: 'C(r,t) = f\\!\\left(r/\\ell(t)\\right)' },
  g_S: { title: 'Структурний фактор S(k, t)', desc: 'Сферично усереднений фур\'є-образ кореляцій. У скейлінгових координатах S/ℓ² від kℓ знімки збігаються, а хвіст спадає за законом Порода k⁻³ — наслідок різких меж.', formula: 'S(k,t) = \\ell^{d}\\,g(k\\ell),\\quad g \\sim (k\\ell)^{-3}' },
  g_Nd: { title: 'Кількість доменів', desc: 'Кластери однакового знаку після прибирання теплового шуму (правило більшості за вузлом і чотирма сусідами), розміром ≥ 4. При скейлінгу N_d ∝ (L/ℓ)² ∝ t^(−2n).', formula: 'N_d \\propto t^{-2n}' },
  g_A: { title: 'Площа краплі', desc: 'Синя — геометрична площа найбільшого домену фази −1; сірий пунктир — склад (кількість речовини фази −1). Для Аллена–Кана площа спадає лінійно з нахилом −2π.', formula: 'A(t) = A_0 - 2\\pi t' },
  g_F: { title: 'Надлишкова енергія', desc: 'Енергія меж на вузол: для ґратки e − u(T), для поля F (для однорідних фаз F = 0). Вона пропорційна довжині меж на одиницю площі, тобто 1/ℓ.', formula: 'e - u(T) \\propto 1/\\ell \\propto t^{-n}' }
};
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
function legendHTML(items) {
  return items.map(it => `<span class="legend-item"${it.info ? ` data-info="${it.info}"` : ''}><span class="legend-swatch" style="${it.dot ? `width:8px;height:8px;border-radius:50%;background:${it.color};` : it.dash ? `background:transparent;border-top:2px ${it.dash} ${it.color};height:0;` : `background:${it.color};`}"></span>${it.text}</span>`).join('');
}
/* підказка до графіка: лише при наведенні на позначення величини в заголовку
   (ℓ(t), C(r, t), S(k, t) …); ключ залежить від режиму */
const GRAPH_EL = { grow: 'growTitle', huse: 'huseTitle', c: 'cTitle', s: 'sTitle', morph: 'morphTitle' };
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
   СТАН
   ============================================================ */
const COL = { I: '#0066cc', C: '#c2410c', S: '#7c5fb8', d: '#0e9f8e', ex: '#1d8348', dim: '#86868b', fit: '#b7791f' };
const KEYS = ['I', 'C', 'S', 'd'];
const KEY_NAME = { I: 'ℓ<sub>I</sub>', C: 'ℓ<sub>C</sub>', S: 'ℓ<sub>S</sub>', d: 'ℓ<sub>d</sub>' };
const KEY_TXT = { I: 'ℓ_I', C: 'ℓ_C', S: 'ℓ_S', d: 'ℓ_d' };
const THEORY_N = { glauber: 0.5, ac: 0.5, kawasaki: 1 / 3, ch: 1 / 3 };
const Q_GRID = 1.15;

const state = {
  scen: 'g-quench', L: 300, dyn: 'glauber', ic: 'quench', T: 1.0, m0: 0, R0frac: 0.25,
  h: 1, dt: 0.1, tmaxIdx: 6, reps: 1, speedIdx: 1, endless: true,
  playing: false, paramsLocked: false, needsRedraw: true,
  sim: new DomainSim(),
  mainView: 'config', cView: 'raw', sView: 'raw', morphView: 'Nd', huseView: 'raw',
  grid: [], gridN: [], gridLimit: 0, kNext: 0, run: 0, stopReason: '',
  runMeas: [], ens: null, snaps: [], aSeries: { t: [], A: [], Ac: [] },
  lastSp: null, fits: null, Fmax: 0, Finc: 0
};

function Lval() { return state.L; }
function tmax() { return TMAX_VALUES[state.tmaxIdx]; }
function isLattice() { return state.dyn === 'glauber' || state.dyn === 'kawasaki'; }
function Lphys() { return Lval() * (isLattice() ? 1 : state.h); }
function fmtT(v) { return !Number.isFinite(v) ? '—' : isLattice() ? (v < 1e5 ? Math.round(v).toString() : v.toExponential(2)) : (v < 1e4 ? v.toFixed(1) : v.toExponential(2)); }
function f2(v, d = 2) { return Number.isFinite(v) ? v.toFixed(d) : '—'; }
let speedAcc = 0;
function speedSteps() { speedAcc += SPEEDS[state.speedIdx] * SPEED_BASE; const k = Math.floor(speedAcc); speedAcc -= k; return k; }

/* Сітка вимірювань рівномірна в log t і прив'язана до моментів, коли конфігурація реально
   існує: цілі MCS для ґратки, кратні Δt для поля; повтори відкидаються. Сітка будується
   до gridLimit і подовжується з ростом часу, не чіпаючи вже накопичених даних.
   Обмеження тривалості немає: прогін іде, доки не натиснуто «Пауза» або система не насититься. */
function extendGrid(limit) {
  const dt = isLattice() ? 1 : state.dt, nMax = Math.round(limit / dt);
  let prev = state.gridN.length ? state.gridN[state.gridN.length - 1] : 0;
  let t = state.grid.length ? state.grid[state.grid.length - 1] * Q_GRID : (isLattice() ? 1 : Math.max(dt, 0.5));
  for (; ; t *= Q_GRID) {
    const n = Math.max(prev + 1, Math.round(t / dt));
    if (n > nMax) break;
    state.grid.push(n * dt); state.gridN.push(n); prev = n;
  }
  state.gridLimit = limit;
  if (state.ens) for (const R of state.ens.runs) for (const key of RUN_KEYS) {
    if (R[key].length < state.grid.length) { const a = new Float64Array(state.grid.length).fill(NaN); a.set(R[key]); R[key] = a; }
  }
}
function buildGrid() { state.grid = []; state.gridN = []; extendGrid(isLattice() ? 1000 : 100); }

const RUN_KEYS = ['lnI', 'lnC', 'lnS', 'lnd', 'Nd', 'dF'];
function newRunRecord(n, seed) {
  const R = { stopK: null, seed };
  for (const key of RUN_KEYS) R[key] = new Float64Array(n).fill(NaN);
  return R;
}
function newEnsemble() {
  state.ens = { runs: [] }; state.run = 0;
  state.baseSeed = (Date.now() ^ (Math.random() * 0x7fffffff)) >>> 0;
}
function startRealization() {
  const seed = (state.baseSeed + Math.imul(state.run, 0x9E3779B9)) >>> 0;   // відтворюване зерно кожної реалізації
  seedRNG(seed); state.curSeed = seed;
  state.sim.init({ L: Lval(), dyn: state.dyn, ic: state.ic, T: state.T, m0: state.m0, R0frac: state.R0frac, dt: state.dt, h: state.h });
  state.kNext = 0; state.runMeas = []; state.snaps = []; state.stopReason = ''; state.curDone = false;
  state.aSeries = { t: [0], A: [state.sim.A0], Ac: [state.sim.Ac0] };
  state.Fprev = state.sim.lattice ? null : state.sim.freeEnergy(); state.Finc = 0; state.Fmax = 0;
  state.cur = null;
  if (state.ic === 'quench') { state.cur = newRunRecord(state.grid.length, seed); state.ens.runs.push(state.cur); }
  state.lastSp = state.sim.spectra();
}
function doReset() {
  state.playing = false; updateStatusPill();
  buildGrid(); newEnsemble(); startRealization(); state.fits = null;
  updateAll(true);
}

/* ============================================================
   ВИМІРЮВАННЯ І КРОК
   ============================================================ */
function excessEnergy() { const s = state.sim; return s.lattice ? s.E / s.N - exactU(s.T) : s.freeEnergy(); }
function measureAt(k) {
  const s = state.sim, sp = s.spectra();
  state.lastSp = sp;
  const rec = { k, t: s.time, lI: s.lengthI(), lC: sp.lC, lS: sp.lS, ld: s.lengthD(), Nd: s.countDomains(4), m: s.magnetization(), dF: excessEnergy() };
  state.runMeas.push(rec);
  if (state.cur) {
    const R = state.cur, ln = v => (v > 0 && Number.isFinite(v)) ? Math.log(v) : NaN;
    R.lnI[k] = ln(rec.lI); R.lnC[k] = ln(rec.lC); R.lnS[k] = ln(rec.lS); R.lnd[k] = ln(rec.ld); R.Nd[k] = rec.Nd; R.dF[k] = rec.dF;
  }
  if (k % 5 === 0 && sp.C.length) {                    // знімки C(r), S(k) приблизно через кожне подвоєння часу
    state.snaps.push({ t: s.time, r: sp.r, C: sp.C.map(c => c / sp.plateau), k: sp.k, S: sp.S, lC: sp.lC, lS: sp.lS, bg: sp.bg });
    if (state.snaps.length > 9) state.snaps.shift();
  }
}
const STOP_SAT = 'sat', STOP_FEW = 'few', STOP_STRIPE = 'stripe', STOP_DROP = 'drop';
function checkStop() {
  const s = state.sim, last = state.runMeas[state.runMeas.length - 1];
  if (state.ic === 'quench' && last) {
    if (last.lC > Lphys() / 4) return STOP_SAT;
    // ≤ 2 кластерів — ще не кінець: на торі лабіринт, що перетинає зразок, — це один зв'язний кластер
    // кожної фази, хоча на екрані видно багато «доменів». Кінець — лише коли лишилась одна фаза.
    if (last.Nd <= 1 && s.time > 20) return STOP_FEW;
    // застигання: кілька областей (зазвичай смуги, зокрема похилі), а довжина меж за останню
    // четверть часу майже не змінилась. У режимі скейлінгу ℓ за цей час зростає в 4ⁿ ≥ 1.4 раза.
    if (last.Nd <= 8 && s.time >= 400) {
      const early = state.runMeas.filter(r => r.t <= s.time / 4).pop();
      if (early && last.lI < 1.05 * early.lI) return STOP_STRIPE;
    }
  }
  if (state.ic === 'droplet' && s.A0 > 0) {
    const A = state.aSeries.A[state.aSeries.A.length - 1];
    if (A < 0.02 * s.A0) return STOP_DROP;
  }
  return '';
}
function finishRealization() {
  if (state.curDone) return;
  state.curDone = true;
  if (state.cur) { const last = state.runMeas[state.runMeas.length - 1]; state.cur.stopK = last ? last.k : -1; }
  state.run++;
}
function stepOnce() {
  const s = state.sim;
  s.step();
  if (!s.lattice) {                                     // функціонал Ляпунова: F не має зростати
    const F = s.freeEnergy();
    if (F > state.Fprev + 1e-12 * Math.max(1, Math.abs(F))) { state.Finc++; state.Fmax = Math.max(state.Fmax, F - state.Fprev); }
    state.Fprev = F;
  }
  if (state.ic !== 'quench') {
    const aS = state.aSeries;
    aS.t.push(s.time); aS.A.push(s.minorityArea()); aS.Ac.push(s.compositionArea());
    if (aS.t.length > 20000) for (const key of ['t', 'A', 'Ac']) aS[key] = aS[key].filter((_, i) => i % 2 === 0);
  }
  if (s.time > 0.7 * state.gridLimit) extendGrid(state.gridLimit * 3);
  while (state.kNext < state.gridN.length && s.steps >= state.gridN[state.kNext]) { measureAt(state.kNext); state.kNext++; }
  const reason = checkStop();
  if (reason) {
    state.stopReason = reason;
    finishRealization();
    if (state.ic === 'quench' && state.run < state.reps) { startRealization(); return 'restart'; }   // наступна реалізація ансамблю
    state.playing = false; updateStatusPill();
    return 'stop';
  }
  return '';
}

/* ============================================================
   АНАЛІЗ: фіт A·tⁿ, фіт ℓ₀ + A·tⁿ, екстраполяція Хюза, складаний ніж
   ============================================================ */
function usedRuns() {
  const runs = state.ens ? state.ens.runs : [];
  const done = runs.filter(R => R.stopK !== null);
  return done.length ? done : runs.slice(-1);
}
function seriesFrom(runs) {
  const g = state.grid, out = { t: [], I: [], C: [], S: [], d: [], Nd: [], dF: [], nRuns: runs.length };
  if (!runs.length) return out;
  // ансамбль обривається на зупинці НАЙРАНІШОЇ реалізації — інакше лишаються лише повільні (ефект вибірковості)
  const stops = runs.map(R => R.stopK).filter(k => k !== null);
  const kMax = stops.length ? Math.min(...stops) : g.length - 1;
  const mean = (key, k) => { let a = 0; for (const R of runs) a += R[key][k]; return a / runs.length; };
  const all = (key, k) => runs.every(R => Number.isFinite(R[key][k]));
  for (let k = 0; k <= kMax && k < g.length; k++) {
    // кожна міра довжини незалежна: якщо ℓ_C не визначена (плато зникло при сильній асиметрії
    // чи біля T_c), момент лишається для ℓ_I, ℓ_S і ℓ_d; у фіт кожної міри йдуть лише її точки
    if (!['lnI', 'lnC', 'lnS', 'lnd'].some(key => all(key, k))) continue;
    out.t.push(g[k]);
    out.I.push(all('lnI', k) ? Math.exp(mean('lnI', k)) : NaN); out.C.push(all('lnC', k) ? Math.exp(mean('lnC', k)) : NaN);
    out.S.push(all('lnS', k) ? Math.exp(mean('lnS', k)) : NaN);
    out.d.push(all('lnd', k) ? Math.exp(mean('lnd', k)) : NaN);
    out.Nd.push(mean('Nd', k)); out.dF.push(mean('dF', k));
  }
  return out;
}
function ensembleSeries() { return seriesFrom(usedRuns()); }
function fitWindow(ts, ls) {
  const tMin = 10, lMax = Lphys() / 8, P = [];
  for (let i = 0; i < ts.length; i++) {
    if (ts[i] < tMin || !(ls[i] > 0)) continue;
    if (ls[i] > lMax) break;
    P.push([Math.log(ts[i]), Math.log(ls[i]), ls[i]]);
  }
  return P;
}
function ols(P) {                                       // y = a + b·x; se — похибка b, seIc — похибка a
  const n = P.length; if (n < 3) return null;
  let sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (const [x, y] of P) { sx += x; sy += y; sxx += x * x; sxy += x * y; }
  const Sxx = sxx - sx * sx / n; if (!(Sxx > 0)) return null;
  const sl = (sxy - sx * sy / n) / Sxx, ic = (sy - sl * sx) / n;
  let ss = 0; for (const [x, y] of P) ss += (y - sl * x - ic) ** 2;
  const s2 = ss / Math.max(1, n - 2), xb = sx / n;
  return { slope: sl, icpt: ic, se: Math.sqrt(s2 / Sxx), seIc: Math.sqrt(s2 * (1 / n + xb * xb / Sxx)), n };
}
/* ℓ = ℓ₀ + A·tⁿ (Majumder & Das): ℓ₀ — затравочна довжина, з якої стартує степеневий ріст.
   Для кожного n лінійна задача на ℓ₀ і A (ваги 1/ℓ² ≈ помилки в ln ℓ); n — за мінімумом
   відхилень у ln ℓ на сітці з кроком 0.005 і уточненням. Обмеження: A > 0, 0 ≤ ℓ₀ < 0.95·min ℓ. */
function fit3(P) {
  if (P.length < 5) return null;
  const ts = P.map(p => Math.exp(p[0])), ls = P.map(p => p[2]), lmin = Math.min(...ls);
  const at = n => {
    let sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (let i = 0; i < ts.length; i++) { const w = 1 / (ls[i] * ls[i]), x = Math.pow(ts[i], n); sw += w; sx += w * x; sy += w * ls[i]; sxx += w * x * x; sxy += w * x * ls[i]; }
    const D = sw * sxx - sx * sx; if (!(D > 0)) return null;
    let A = (sw * sxy - sx * sy) / D, l0 = (sy - A * sx) / sw;
    if (l0 > 0.95 * lmin || l0 < 0) {            // ℓ₀ — фізичний розмір: 0 ≤ ℓ₀ < 0.95·min ℓ
      l0 = l0 < 0 ? 0 : 0.95 * lmin; let a = 0, b = 0;
      for (let i = 0; i < ts.length; i++) { const w = 1 / (ls[i] * ls[i]), x = Math.pow(ts[i], n); a += w * x * (ls[i] - l0); b += w * x * x; }
      A = a / b;
    }
    if (!(A > 0)) return null;
    let r = 0; for (let i = 0; i < ts.length; i++) { const m = l0 + A * Math.pow(ts[i], n); if (!(m > 0)) return null; r += (Math.log(ls[i]) - Math.log(m)) ** 2; }
    return { n, l0, A, r };
  };
  let best = null;
  for (let n = 0.05; n <= 0.9001; n += 0.005) { const f = at(n); if (f && (!best || f.r < best.r)) best = f; }
  if (!best) return null;
  for (let d = 0.0025; d > 1e-4; d /= 2) for (const n of [best.n - d, best.n + d]) { const f = at(n); if (f && f.r < best.r) best = f; }
  return best;
}
function huse(P) {
  const w = 3, pts = [];
  for (let i = w; i < P.length - w; i++) { const f = ols(P.slice(i - w, i + w + 1)); if (f) pts.push([1 / P[i][2], f.slope]); }
  if (pts.length < 4) return { pts, ext: null };
  const f = ols(pts);
  return { pts, ext: f ? f.icpt : null, extSe: f ? f.seIc : null, slope: f ? f.slope : null };
}
function shifted(P, l0) {                               // ℓ′ = ℓ − ℓ₀ для аналізу Хюза з затравочною довжиною
  const out = [];
  for (const [x, , l] of P) { const lp = l - l0; if (lp > 0) out.push([x, Math.log(lp), lp]); }
  return out;
}
function measureExponents(es) {
  const res = {};
  for (const key of KEYS) {
    const P = fitWindow(es.t, es[key]);
    const f3 = fit3(P);
    res[key] = { fit: ols(P), fit3: f3, huse: huse(P), huseS: f3 ? huse(shifted(P, f3.l0)) : { pts: [], ext: null },
      tMin: P.length ? Math.exp(P[0][0]) : null, tMax: P.length ? Math.exp(P[P.length - 1][0]) : null, npts: P.length };
  }
  return res;
}
function analyse() {
  if (state.ic !== 'quench') { state.fits = null; return; }
  const runs = usedRuns();
  const res = measureExponents(seriesFrom(runs));
  res.es = seriesFrom(runs);
  const R = runs.length; res.errKind = 'regr';
  if (R >= 3 && runs.every(r => r.stopK !== null)) {       // складаний ніж за завершеними реалізаціями
    const sub = runs.map((_, j) => measureExponents(seriesFrom(runs.filter((_, i) => i !== j))));
    const jk = get => {
      const v = sub.map(get);
      if (v.some(x => x === null || x === undefined || !Number.isFinite(x))) return null;
      const m = v.reduce((a, b) => a + b, 0) / R;
      return Math.sqrt((R - 1) / R * v.reduce((a, b) => a + (b - m) ** 2, 0));
    };
    for (const key of KEYS) {
      res[key].fitJk = jk(s => s[key].fit ? s[key].fit.slope : null);
      res[key].fit3Jk = jk(s => s[key].fit3 ? s[key].fit3.n : null);
      res[key].huseJk = jk(s => s[key].huse.ext);
      res[key].huseSJk = jk(s => s[key].huseS.ext);
    }
    res.errKind = 'jk';
  }
  state.fits = res;
}

/* ============================================================
   СПОСТЕРЕЖЕННЯ, ПРОГРЕС, ПІДСУМОК ПОКАЗНИКІВ, ПЕРЕВІРКИ
   ============================================================ */
function updateStats() {
  const s = state.sim, last = state.runMeas[state.runMeas.length - 1], sp = state.lastSp, html = [];
  html.push(stat('t', s.lattice ? 'час, MCS' : 'час, одиниці τ', fmtT(s.time), 'exact'));
  html.push(stat('N<sub>d</sub>', 'кількість доменів', last ? last.Nd : '—'));
  html.push(stat('ℓ<sub>I</sub>', 'з густини меж', f2(s.lengthI()), 'accent'));
  html.push(stat('ℓ<sub>C</sub>', 'з C(r) = ½ плато', f2(sp ? sp.lC : NaN)));
  html.push(stat('ℓ<sub>S</sub>', '= π/⟨k⟩', f2(sp ? sp.lS : NaN)));
  html.push(stat('ℓ<sub>d</sub>', 'відстань між межами', f2(last ? last.ld : NaN)));
  html.push(stat('m', s.conserved ? 'параметр порядку (зберігається)' : 'параметр порядку', s.magnetization().toFixed(s.conserved ? 6 : 4)));
  html.push(s.lattice ? stat('e − u', 'енергія меж / вузол, J', (s.E / s.N - exactU(s.T)).toFixed(4)) : stat('F', 'вільна енергія / вузол', s.freeEnergy().toExponential(3)));
  if (state.ic !== 'quench') html.push(stat('A', 'площа краплі (домен −1)', s.minorityArea().toFixed(state.ic === 'droplet' && !s.lattice ? 1 : 0)));
  if (s.lattice) html.push(stat('T/T<sub>c</sub>', 'відносна температура', (s.T / TC).toFixed(3)));
  setHTML('statGrid', html.join(''));
}
function updateProgress() {
  const s = state.sim;
  const runTxt = '';
  const span = `t = <b>${fmtT(s.time)}</b>${s.lattice ? ' MCS' : ''}`;
  const head = state.stopReason && !state.playing ? '<b>Розрахунок завершено.</b> ' : '';
  setHTML('progressLine', head + runTxt + span + ` · L<sub>фіз</sub> = ${Lphys().toFixed(0)} · вікно фіту ℓ ≤ L/8 = ${(Lphys() / 8).toFixed(0)}`);
}
function nCell(v, err, th, star) {
  if (v === null || v === undefined || !Number.isFinite(v)) return '<span class="muted">замало точок</span>';
  const z = Math.abs(v - th) / Math.max(err || 0, 0.02);
  const e = Number.isFinite(err) ? ` ± ${err.toFixed(3)}${star ? '<sup>*</sup>' : ''}` : (star ? '<sup>*</sup>' : '');
  return `<span style="${zcls(z)}">${v.toFixed(3)}</span>${e}`;
}
function updateFitTable() {
  const head = state.huseView === 'shift' ? 'Хюз, ℓ − ℓ₀ → n' : 'Хюз, 1/ℓ → 0';
  setHTML('fitHead', `<tr><th>міра довжини</th><th>фіт A·t<sup>n</sup></th><th>фіт ℓ₀ + A·t<sup>n</sup></th><th>${head}</th><th>теорія</th></tr>`);
  if (state.ic !== 'quench') {
    setHTML('fitBody', '<tr><td colspan="5" class="muted">показник росту вимірюється в режимі «Загартування з хаосу»; для краплі див. панель ix і таблицю перевірок</td></tr>');
    setHTML('fitCaption', ''); return;
  }
  const F = state.fits;
  if (!F || !F.es.t.length) { setHTML('fitBody', '<tr><td colspan="5" class="muted">натисніть «Старт»</td></tr>'); setHTML('fitCaption', ''); return; }
  const th = THEORY_N[state.dyn], jk = F.errKind === 'jk';
  const thTxt = th === 0.5 ? '1/2 (Аллен–Кан)' : '1/3 (Ліфшиць–Сльозов)';
  const rows = KEYS.map(k => {
    const r = F[k], f = r.fit, f3 = r.fit3, hu = state.huseView === 'shift' ? r.huseS : r.huse;
    const huJk = state.huseView === 'shift' ? r.huseSJk : r.huseJk;
    const c1 = f ? nCell(f.slope, jk ? r.fitJk : f.se, th, !jk) : nCell(null);
    const c2 = f3 ? nCell(f3.n, jk ? r.fit3Jk : NaN, th, !jk) + ` <span class="muted">· ℓ₀ = ${f3.l0.toFixed(2)}</span>` : nCell(null);
    const c3 = hu && hu.ext !== null ? nCell(hu.ext, jk ? huJk : hu.extSe, th, !jk) : nCell(null);
    return `<tr><td>${KEY_NAME[k]}</td><td>${c1}</td><td>${c2}</td><td>${c3}</td><td class="muted">${thTxt}</td></tr>`;
  });
  setHTML('fitBody', rows.join(''));
  const r = F.I, win = r.npts ? `${fmtT(r.tMin)} – ${fmtT(r.tMax)} (${r.npts} точок для ℓ<sub>I</sub>)` : '—';
  setHTML('fitCaption', `Вікно фіту: t ≥ 10 і ℓ ≤ L/8, для ℓ<sub>I</sub> це t = ${win}. `
    + '<sup>*</sup> Похибка регресійна й занижена (сусідні точки корельовані); для фіту ℓ₀ + A·tⁿ її немає. Реальний розкид показника краще оцінювати повторними прогонами («Скинути»).'
    + ' Колір — близькість до теорії: зелений &lt; 2σ, жовтий &lt; 3.5σ (σ ≥ 0.02). Він не доводить, що вікно фіту лежить у режимі скейлінгу.');
}
/* перевірки: величина, виміряно, теорія, z (відхилення в оцінках розкиду) і пояснення */
function scalingSpread() {
  const sn = state.snaps.filter(s => Number.isFinite(s.lC) && s.lC > 1.5 && s.lC < Lphys() / 8);
  if (sn.length < 3) return null;
  const a = sn[sn.length - 3], b = sn[sn.length - 1], xs = [];
  for (let x = 0.25; x <= 2.0001; x += 0.05) xs.push(x);
  const at = (s, x) => { const r = x * s.lC; for (let i = 1; i < s.r.length; i++) if (s.r[i] >= r) { const u = (r - s.r[i - 1]) / (s.r[i] - s.r[i - 1]); return s.C[i - 1] + u * (s.C[i] - s.C[i - 1]); } return NaN; };
  let ss = 0, n = 0; for (const x of xs) { const d = at(a, x) - at(b, x); if (Number.isFinite(d)) { ss += d * d; n++; } }
  return n ? { rms: Math.sqrt(ss / n), t1: a.t, t2: b.t } : null;
}
function porodSlope() {
  const s = state.snaps[state.snaps.length - 1];
  if (!s || !(s.lS > 3)) return null;
  const P = [], kc = Math.PI / (2 * (isLattice() ? 1 : state.h)), h2 = isLattice() ? 1 : state.h * state.h;
  for (let j = 0; j < s.k.length; j++) {
    const kl = s.k[j] * s.lS, v = s.S[j] - s.bg * h2;
    if (kl >= 4 && kl <= 12 && s.k[j] <= kc && v > 0) P.push([Math.log(s.k[j]), Math.log(v)]);
  }
  const f = ols(P);
  return f && P.length >= 5 ? { slope: f.slope, n: P.length } : null;
}
function updateChecks() {
  const s = state.sim, rows = [];
  const add = (q, meas, th, z, note) => rows.push({ q, meas, th, z, note });
  if (!(s.time > 0)) { setHTML('checkBody', '<tr><td colspan="4" class="muted">натисніть «Старт»</td></tr>'); return; }
  if (s.conserved) {
    const dm = s.magnetization() - s.M0;
    add('Δm — збереження складу', dm.toExponential(1), '0', Math.abs(dm) < 1e-9 ? 0 : 9, s.lattice ? 'обмін спінів зберігає Σs<sub>i</sub> точно' : 'мода k = 0 не змінюється схемою; лишається похибка округлення');
  }
  if (!s.lattice) add('зростань F за прогін', String(state.Finc), '0', state.Finc ? 9 : 0, 'обидва рівняння — градієнтні потоки: F(t) — функціонал Ляпунова; лінійно стабілізована схема зберігає це й у дискретному часі');
  if (state.ic === 'quench') {
    const F = state.fits, th = THEORY_N[state.dyn];
    if (F && F.I.fit3) {
      const jk = F.errKind === 'jk', e = jk ? F.I.fit3Jk : NaN, n = F.I.fit3.n;
      add('показник n, фіт ℓ<sub>I</sub> = ℓ₀ + A·t<sup>n</sup>', n.toFixed(3) + (Number.isFinite(e) ? ` ± ${e.toFixed(3)}` : ''), th === 0.5 ? '1/2' : '1/3', Math.abs(n - th) / Math.max(e || 0, 0.02),
        state.dyn === 'kawasaki' ? 'для Кавасакі показник наближається до 1/3 повільно: на 10⁴–10⁵ MCS прямий фіт A·tⁿ дає ≈ 0.19, фіт із затравочною довжиною ℓ₀ — ≈ 0.27–0.28' : 'затравочна довжина ℓ₀ враховує розмір доменів на початку степеневого росту');
    }
    const sc = scalingSpread();
    if (sc) add('колапс C(r/ℓ<sub>C</sub>)', sc.rms.toFixed(3), '≈ 0', sc.rms / 0.03, `середньоквадратична різниця знімків t = ${fmtT(sc.t1)} і ${fmtT(sc.t2)} на r/ℓ<sub>C</sub> ∈ [0.25, 2]; мала — структура самоподібна`);
    const po = porodSlope();
    if (po) add('хвіст S(k), закон Порода', po.slope.toFixed(2), '−3', Math.abs(po.slope + 3) / 0.35, `нахил ln S від ln k на kℓ<sub>S</sub> ∈ [4, 12] (${po.n} точок, останній знімок) — наслідок різких меж`);
    if (F && F.I.fit && F.C.fit) {
      const r = F.C.fit3 && F.I.fit3 ? Math.abs(F.C.fit3.n - F.I.fit3.n) : Math.abs(F.C.fit.slope - F.I.fit.slope);
      add('n(ℓ<sub>C</sub>) − n(ℓ<sub>I</sub>)', r.toFixed(3), '0', r / 0.04, 'якщо скейлінг справджується, усі міри довжини пропорційні й дають той самий показник');
    }
  }
  if (state.ic === 'droplet') {
    const aS = state.aSeries, A0 = s.A0 || 1, X = [];
    for (let i = 0; i < aS.t.length; i++) if (aS.A[i] < 0.8 * A0 && aS.A[i] > 0.2 * A0) X.push([aS.t[i], aS.A[i]]);
    if (!s.conserved && X.length > 5) {
      const f = ols(X), ratio = f.slope / (-2 * Math.PI);
      if (state.dyn === 'ac') add('dA/dt ÷ (−2π)', ratio.toFixed(3), '1', Math.abs(ratio - 1) / (0.6 * state.dt + 0.01), `точний закон руху межі v = −κ; похибка схеми першого порядку по Δt (Δt = ${state.dt})`);
      else add('dA/dt', f.slope.toFixed(3), 'лінійний спад', NaN, 'на ґратці швидкість залежить від T і анізотропії: при низьких T крапля квадратна');
    }
    if (s.conserved) {
      const Ac = aS.Ac[aS.Ac.length - 1], d = (Ac - s.Ac0) / Math.max(s.Ac0, 1e-12);
      add('склад фази −1', Ac.toFixed(1), s.Ac0.toFixed(1), Math.abs(d) < 1e-9 ? 0 : 9, 'зберігається точно, хоча геометрична площа краплі може зменшуватися (розчинення за Гіббсом–Томсоном)');
    }
  }
  if (state.ic === 'stripe') {
    const aS = state.aSeries, d = aS.A[aS.A.length - 1] - aS.A[0];
    add('зміна площі смуги', String(Math.round(d)), state.T === 0 || !s.lattice ? '0 (плоскі межі)' : 'флуктуює', (state.T === 0 || !s.lattice) ? (Math.abs(d) < 1e-6 * s.N ? 0 : Math.abs(d) / (0.002 * s.N)) : NaN,
      s.lattice ? (state.T === 0 ? 'при T = 0 жоден спін плоскої межі не може перевернутися без втрати енергії' : 'при T > 0 межі блукають, а площа флуктуює') : 'плоскі межі поля взаємодіють експоненційно слабко ~ e^(−√2·d) — на доступних часах нерухомі');
  }
  setHTML('checkBody', rows.length ? rows.map(q => `<tr><td>${q.q}</td><td style="${zcls(q.z)}">${q.meas}</td><td>${q.th}</td><td class="muted">${q.note}</td></tr>`).join('') : '<tr><td colspan="4" class="muted">—</td></tr>');
  setHTML('checkCaption', 'Колір — орієнтовний індикатор, а не строгий статистичний тест: відхилення ділиться на наближену оцінку розкиду (зелений &lt; 2σ, жовтий &lt; 3.5σ, червоний більше); сірий — величина без оцінки.');
}

/* ============================================================
   i. ГОЛОВНЕ ПОЛОТНО
   ============================================================ */
const offC = document.createElement('canvas');
function drawMain() {
  const P = beginPlot($('mainCanvas'));
  const { ctx, W, H, dpr } = P;
  const s = state.sim, L = s.L, N = s.N;
  if (offC.width !== L) { offC.width = L; offC.height = L; }
  const octx = offC.getContext('2d'), img = octx.createImageData(L, L), d = img.data;
  const view = state.mainView;
  {
    const hard = view === 'walls' ? s.hardened() : null;
    for (let i = 0; i < N; i++) {
      let r, g, b;
      if (view === 'walls') {
        const v = hard[i], wall = hard[s.nR[i]] !== v || hard[s.nD[i]] !== v || hard[s.nL[i]] !== v || hard[s.nU[i]] !== v;
        if (wall) { r = 29; g = 29; b = 31; } else if (v > 0) { r = 153; g = 194; b = 235; } else { r = 245; g = 247; b = 250; }
      } else {
        const v = s.lattice ? s.s[i] : Math.max(-1, Math.min(1, s.phi[i])), a = (v + 1) / 2;
        r = 217 * (1 - a); g = 225 * (1 - a) + 102 * a; b = 234 * (1 - a) + 204 * a;
      }
      const k = 4 * i; d[k] = r; d[k + 1] = g; d[k + 2] = b; d[k + 3] = 255;
    }
  }
  octx.putImageData(img, 0, 0);
  const top = 22 * dpr, pad = 10 * dpr, size = Math.min(W - 2 * pad, H - top - pad), ox = (W - size) / 2, oy = top;
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(offC, ox, oy, size, size);
  if (!window.LAB_EXPORT) {
    const last = state.runMeas[state.runMeas.length - 1];
    const parts = [`t = ${fmtT(s.time)}${s.lattice ? ' MCS' : ''}`, `${L}×${L}`, `ℓ_I = ${f2(s.lengthI(), 1)}`];
    if (last) parts.push(`доменів ${last.Nd}`);
    ctx.fillStyle = cssv('--text-mute'); ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
    ctx.fillText(parts.join(' · '), ox, 4 * dpr);
  }
}
function updateMainLegend() {
  const v = state.mainView;
  const lg = v === 'walls' ? ['<span><span class="sw" style="background:#1d1d1f"></span>межа</span>', '<span><span class="sw" style="background:#99c2eb"></span>фаза +1</span>', '<span><span class="sw" style="background:#f5f7fa;border:1px solid #d2d2d7"></span>фаза −1</span>']
    : ['<span><span class="sw" style="background:#0066cc"></span>+1</span>', '<span><span class="sw" style="background:#d9e1ea"></span>−1</span>'];
  setHTML('mainLegend', lg.join(''));
  $('latTitle').textContent = { quench: 'доменна структура', droplet: 'кругла крапля', stripe: 'смуга' }[state.ic];
  $('latSub').textContent = '· ' + { glauber: 'Глаубер', kawasaki: 'Кавасакі', ac: 'Аллен–Кан', ch: 'Кан–Хілліард' }[state.dyn] + (isLattice() ? `, T = ${state.T.toFixed(2)}` : `, h = ${state.h}, Δt = ${state.dt}`) + ', періодичні межі';
}

/* ============================================================
   iv. ℓ(t)  ·  v. АНАЛІЗ ХЮЗА
   ============================================================ */
function currentLengthSeries() {
  if (state.ic === 'quench' && state.fits) return state.fits.es;
  const m = state.runMeas;
  return { t: m.map(r => r.t), I: m.map(r => r.lI), C: m.map(r => r.lC), S: m.map(r => r.lS), d: m.map(r => r.ld), Nd: m.map(r => r.Nd), dF: m.map(r => r.dF) };
}
function tAxisMax(es) {
  let t = state.sim.time;
  if (es && es.t.length) t = Math.max(t, es.t[es.t.length - 1]);
  return Math.max(100, 2 * t);
}
function drawGrow() {
  setTitle('growTitle', 'закон росту · ℓ(t)'); setGraphInfo('grow', 'g_grow');
  const P = beginPlot($('growGraph')); const { ctx, dpr } = P;
  const es = currentLengthSeries();
  const tMaxP = tAxisMax(es), yMax = Math.max(Lphys() / 2, 4);
  const A = axes(P, { xMin: state.grid[0] || 1, xMax: tMaxP, yMin: 0.5, yMax, xLabel: isLattice() ? 't, MCS' : 't', yLabel: 'ℓ', logX: true, logY: true });
  clip(P, A);
  hline(ctx, A, Lphys() / 8, COL.dim, [2 * dpr, 3 * dpr], 0.6);
  vline(ctx, A, 10, COL.dim, [2 * dpr, 3 * dpr], 0.5);
  const n = THEORY_N[state.dyn], iRef = es.t.findIndex(t => t >= 10);
  if (iRef >= 0 && es.I[iRef] > 0) { const c0 = es.I[iRef] / Math.pow(es.t[iRef], n); line(ctx, [1, tMaxP], [c0, c0 * Math.pow(tMaxP, n)], A.X, A.Y, COL.ex, 1.2 * dpr, [5 * dpr, 4 * dpr]); }
  for (const key of KEYS) {
    const col = COL[key];
    line(ctx, es.t, es[key], A.X, A.Y, col, 1.6 * dpr);
    for (let i = 0; i < es.t.length; i++) if (es[key][i] > 0) dot(ctx, A.X(es.t[i]), A.Y(es[key][i]), 2 * dpr, col);
    const r = state.fits && state.fits[key];
    if (r && r.fit3) {
      const xs = []; for (let x = r.tMin; x <= r.tMax * 1.0001; x *= 1.1) xs.push(x);
      line(ctx, xs, xs.map(x => r.fit3.l0 + r.fit3.A * Math.pow(x, r.fit3.n)), A.X, A.Y, col, 2.6 * dpr, [7 * dpr, 4 * dpr]);
    }
  }
  ctx.restore();
  noteWrap(P, A, (es.t.length ? 'поточний прогін' : 'точки з\'являться після старту'));
  setHTML('growLegend', legendHTML([
    { color: COL.I, text: 'ℓ<sub>I</sub> · густина меж', info: 'obs_lI' }, { color: COL.C, text: 'ℓ<sub>C</sub> · кореляція', info: 'obs_lC' },
    { color: COL.S, text: 'ℓ<sub>S</sub> · структурний фактор', info: 'obs_lS' }, { color: COL.d, text: 'ℓ<sub>d</sub> · відстань між межами', info: 'obs_ld' },
    { color: COL.ex, dash: 'dashed', text: `нахил ${n === 0.5 ? '1/2' : '1/3'}`, info: 'theory' }, { color: COL.dim, dash: 'dashed', text: 'фіт ℓ₀ + A·tⁿ; межі вікна', info: 'fitline' }]));
}
function drawHuse() {
  const shift = state.huseView === 'shift';
  setTitle('huseTitle', shift ? 'аналіз Хюза · n_eff(1/(ℓ − ℓ₀))' : 'аналіз Хюза · n_eff(1/ℓ)'); setGraphInfo('huse', 'g_huse');
  const P = beginPlot($('huseGraph')); const { ctx, dpr } = P;
  const th = THEORY_N[state.dyn], F = state.fits;
  let xMax = 0.3;
  if (F) for (const k of KEYS) for (const [x] of (shift ? F[k].huseS : F[k].huse).pts) xMax = Math.max(xMax, x * 1.1);
  xMax = Math.min(xMax, 1.2);
  const A = axes(P, { xMin: 0, xMax, yMin: 0, yMax: 0.8, xLabel: shift ? '1/(ℓ − ℓ₀)' : '1/ℓ', yLabel: 'n_eff' });
  clip(P, A);
  hline(ctx, A, th, COL.ex, [6 * dpr, 4 * dpr], 0.9);
  if (F) for (const key of KEYS) {
    const hu = shift ? F[key].huseS : F[key].huse, col = COL[key];
    for (const [x, y] of hu.pts) dot(ctx, A.X(x), A.Y(y), 3 * dpr, col, '#fff', 0.8 * dpr);
    if (hu.ext !== null) line(ctx, [0, xMax], [hu.ext, hu.ext + hu.slope * xMax], A.X, A.Y, col, 1.3 * dpr, [4 * dpr, 3 * dpr]);
  }
  ctx.restore();
  noteWrap(P, A, state.ic !== 'quench' ? 'лише для загартування' : 'точки — локальний нахил у ковзному вікні з 7 точок · лінії — екстраполяція до нуля');
  setHTML('huseLegend', legendHTML([
    { color: COL.I, dot: true, text: 'ℓ<sub>I</sub>' }, { color: COL.C, dot: true, text: 'ℓ<sub>C</sub>' }, { color: COL.S, dot: true, text: 'ℓ<sub>S</sub>' }, { color: COL.d, dot: true, text: 'ℓ<sub>d</sub>' },
    { color: COL.ex, dash: 'dashed', text: `теорія ${th === 0.5 ? '1/2' : '1/3'}`, info: 'theory' }]));
}

/* ============================================================
   vii, viii. C(r) і S(k)
   ============================================================ */
function snapColor(i, n) { const a = n > 1 ? i / (n - 1) : 1; return `rgb(${Math.round(160 - 160 * a)},${Math.round(190 - 88 * a)},${Math.round(225 - 21 * a)})`; }
function snapLegend(id) {
  const sn = state.snaps;
  if (!sn.length) { setHTML(id, '<span class="legend-item muted">знімки з\'являться з часом</span>'); return; }
  const pick = sn.length > 4 ? [0, Math.floor(sn.length / 3), Math.floor(2 * sn.length / 3), sn.length - 1] : sn.map((_, i) => i);
  setHTML(id, legendHTML(pick.map(i => ({ color: snapColor(i, sn.length), text: `t = ${fmtT(sn[i].t)}` }))) + (id === 'sLegend' && state.sView === 'scaled' ? legendHTML([{ color: COL.ex, dash: 'dashed', text: 'закон Порода S ∝ k⁻³' }]) : ''));
}
function drawC() {
  const scaled = state.cView === 'scaled';
  setTitle('cTitle', scaled ? 'кореляції · C(r/ℓ_C)' : 'кореляції · C(r, t)'); setGraphInfo('c', 'g_C');
  const P = beginPlot($('cGraph')); const { ctx, dpr } = P;
  const sn = state.snaps;
  const xMax = scaled ? 4 : Math.min(Lphys() / 2, Math.max(10, ...sn.map(s => (s.lC || 0) * 4)));
  const A = axes(P, { xMin: 0, xMax, yMin: -0.3, yMax: 1.05, xLabel: scaled ? 'r / ℓ_C' : 'r', yLabel: 'C / C_плато' });
  clip(P, A);
  hline(ctx, A, 0, COL.dim, [], 0.4); hline(ctx, A, 0.5, COL.dim, [2 * dpr, 3 * dpr], 0.5);
  sn.forEach((s, i) => line(ctx, scaled ? s.r.map(r => r / s.lC) : s.r, s.C, A.X, A.Y, snapColor(i, sn.length), 1.8 * dpr));
  ctx.restore();
  noteWrap(P, A, scaled ? 'у режимі скейлінгу пізні знімки лягають на одну криву · пунктир — рівень ½ плато' : 'світліші — раніші знімки · пунктир — рівень ½ плато, звідси ℓ_C');
  snapLegend('cLegend');
}
function drawS() {
  const scaled = state.sView === 'scaled';
  setTitle('sTitle', scaled ? 'структурний фактор · S/ℓ²(kℓ)' : 'структурний фактор · S(k, t)'); setGraphInfo('s', 'g_S');
  const P = beginPlot($('sGraph')); const { ctx, dpr } = P;
  const sn = state.snaps, pts = [];
  sn.forEach(s => s.k.forEach((k, j) => { if (s.S[j] > 0) pts.push(scaled ? [k * s.lS, s.S[j] / (s.lS * s.lS)] : [k, s.S[j]]); }));
  if (!pts.length) { const A = axes(P, { xMin: 0.01, xMax: 3, yMin: 1e-3, yMax: 10, logX: true, logY: true }); noteWrap(P, A, 'знімки з\'являться з часом'); snapLegend('sLegend'); return; }
  const xs = pts.map(p => p[0]), ys = pts.map(p => p[1]);
  const xMin = Math.max(Math.min(...xs), 1e-3), xMax = Math.max(...xs);
  const yMax = Math.max(...ys) * 2, yMin = Math.max(yMax * 1e-7, Math.min(...ys.filter(v => v > 0)));
  const A = axes(P, { xMin, xMax, yMin, yMax, xLabel: scaled ? 'k·ℓ_S' : 'k', yLabel: scaled ? 'S / ℓ_S²' : 'S(k)', logX: true, logY: true, pL: 58 });
  clip(P, A);
  sn.forEach((s, i) => {
    const X = s.k.map(k => scaled ? k * s.lS : k), Y = s.S.map(v => scaled ? v / (s.lS * s.lS) : v);
    line(ctx, X, Y.map(v => v > 0 ? v : NaN), A.X, A.Y, snapColor(i, sn.length), 1.5 * dpr);
  });
  if (scaled) {
    const last = sn[sn.length - 1], x0 = Math.max(xMin, 3), j = last.k.findIndex(k => k * last.lS >= x0);
    if (j >= 0) { const y0 = last.S[j] / (last.lS * last.lS); line(ctx, [x0, xMax], [y0, y0 * Math.pow(xMax / x0, -3)], A.X, A.Y, COL.ex, 1.4 * dpr, [5 * dpr, 4 * dpr]); }
  }
  ctx.restore();
  noteWrap(P, A, scaled ? 'хвіст при kℓ ≫ 1 — закон Порода' + (isLattice() && state.T > 0 ? ' · пласке плато при великих k — тепловий шум' : '') : 'світліші — раніші знімки');
  snapLegend('sLegend');
}

/* ============================================================
   ix. МОРФОЛОГІЯ
   ============================================================ */
function drawMorph() {
  const v = state.morphView, n = THEORY_N[state.dyn];
  setTitle('morphTitle', { Nd: 'морфологія · N_d(t)', A: 'морфологія · A(t)', F: 'морфологія · надлишкова енергія' }[v]); setGraphInfo('morph', { Nd: 'g_Nd', A: 'g_A', F: 'g_F' }[v]);
  const P = beginPlot($('morphGraph')); const { ctx, dpr } = P;
  if (v === 'A') {
    const aS = state.aSeries, s = state.sim, tM = Math.max(1, aS.t[aS.t.length - 1] || 1), A0 = s.A0 || 1;
    const Ax = axes(P, { xMin: 0, xMax: tM, yMin: 0, yMax: Math.max(A0, aS.Ac[0] || 0, 1) * 1.1, xLabel: isLattice() ? 't, MCS' : 't', yLabel: 'A' });
    clip(P, Ax);
    line(ctx, aS.t, aS.Ac, Ax.X, Ax.Y, COL.dim, 1.3 * dpr, [4 * dpr, 3 * dpr]);
    line(ctx, aS.t, aS.A, Ax.X, Ax.Y, COL.I, 1.8 * dpr);
    const X = []; for (let i = 0; i < aS.t.length; i++) if (aS.A[i] < 0.8 * A0 && aS.A[i] > 0.2 * A0) X.push([aS.t[i], aS.A[i]]);
    let slope = null;
    if (X.length > 5 && !s.conserved) { const f = ols(X); slope = f.slope; line(ctx, [X[0][0], X[X.length - 1][0]], [f.icpt + f.slope * X[0][0], f.icpt + f.slope * X[X.length - 1][0]], Ax.X, Ax.Y, COL.fit, 2 * dpr, [6 * dpr, 3 * dpr]); }
    if (state.dyn === 'ac' && state.ic === 'droplet') line(ctx, [0, A0 / (2 * Math.PI)], [A0, 0], Ax.X, Ax.Y, COL.ex, 1.2 * dpr, [3 * dpr, 3 * dpr]);
    ctx.restore();
    if (state.ic === 'quench') noteWrap(P, Ax, 'площа краплі має зміст для старту «Кругла крапля» або «Смуга»');
    else if (slope !== null) noteWrap(P, Ax, `dA/dt = ${slope.toFixed(3)} у вікні 0.2–0.8 A₀` + (state.dyn === 'ac' && state.ic === 'droplet' ? ` · ÷ (−2π) = ${(slope / (-2 * Math.PI)).toFixed(3)}` : ''));
    setHTML('morphLegend', legendHTML([{ color: COL.I, text: 'геометрична площа домену −1' }, { color: COL.dim, dash: 'dashed', text: 'склад (речовина фази −1)' }, { color: COL.fit, dash: 'dashed', text: 'фіт у вікні 0.2–0.8 A₀' }]
      .concat(state.dyn === 'ac' && state.ic === 'droplet' ? [{ color: COL.ex, dash: 'dotted', text: 'теорія A₀ − 2πt' }] : [])));
    let txt = '';
    if (state.ic === 'droplet' && s.conserved) {
      const AN = aS.A[aS.A.length - 1];
      txt = `Консервативна динаміка: склад зберігається, геометрична площа змінилась на <b>${(((AN - A0) / A0) * 100).toFixed(1)} %</b>. Велика крапля лише округлюється. Мала розчиняється: її радіус менший за критичний R<sub>c</sub> теорії Ліфшиця–Сльозова–Вагнера, і за умовою Гіббса–Томсона речовина переходить у матрицю, пересичуючи її.`;
    } else if (state.ic === 'stripe') txt = 'Плоскі межі не мають кривини. При T = 0 смуга ґратки нерухома; при T &gt; 0 межі блукають. Межі поля взаємодіють через хвости профілю tanh експоненційно слабко, тож смуга поля теж практично нерухома.';
    setHTML('morphCaption', txt);
    return;
  }
  const es = currentLengthSeries(), key = v === 'Nd' ? 'Nd' : 'dF';
  const ys = es[key].map(y => y > 0 ? y : NaN), good = ys.filter(y => y > 0), tM = tAxisMax(es);
  const A = axes(P, { xMin: state.grid[0] || 1, xMax: tM, yMin: good.length ? Math.min(...good) / 2 : 0.1, yMax: good.length ? Math.max(...good) * 2 : 10,
    xLabel: isLattice() ? 't, MCS' : 't', yLabel: v === 'Nd' ? 'N_d' : (isLattice() ? 'e − u(T)' : 'F'), logX: true, logY: true });
  clip(P, A);
  const slope = v === 'Nd' ? -2 * n : -n, iRef = es.t.findIndex(t => t >= 10);
  if (iRef >= 0 && ys[iRef] > 0) { const c0 = ys[iRef] / Math.pow(es.t[iRef], slope); line(ctx, [1, tM], [c0, c0 * Math.pow(tM, slope)], A.X, A.Y, COL.ex, 1.2 * dpr, [5 * dpr, 4 * dpr]); }
  line(ctx, es.t, ys, A.X, A.Y, COL.I, 1.6 * dpr);
  for (let i = 0; i < es.t.length; i++) if (ys[i] > 0) dot(ctx, A.X(es.t[i]), A.Y(ys[i]), 2 * dpr, COL.I);
  ctx.restore();
  setHTML('morphLegend', legendHTML([{ color: COL.I, dot: true, text: v === 'Nd' ? 'N<sub>d</sub>, домени розміром ≥ 4' : (isLattice() ? 'e − u(T)' : 'F') }, { color: COL.ex, dash: 'dashed', text: `нахил ${slope.toFixed(2)}` }]));
  setHTML('morphCaption', v === 'Nd' ? 'При скейлінгу N<sub>d</sub> ∝ (L/ℓ)² ∝ t<sup>−2n</sup>. Межі періодичні: лабіринт, що перетинає весь зразок, рахується як один кластер, тому при m₀ ≈ 0 N<sub>d</sub> швидко падає до 2, хоча на екрані видно багато ділянок кожної фази.' : 'Енергія меж на одиницю площі пропорційна 1/ℓ, тож спадає як t<sup>−n</sup>.' + (isLattice() ? '' : ' Для поля F ще й монотонно спадає — функціонал Ляпунова.'));
}

/* ============================================================
   ОНОВЛЕННЯ, ЦИКЛ, ВІКНО ЗАВЕРШЕННЯ
   ============================================================ */
let analyseFrame = 0;
function updateAll(force) {
  if (force || ++analyseFrame % 6 === 0) analyse();
  updateStats(); updateProgress(); updateFitTable(); updateChecks(); updateMainLegend();
  drawMain(); drawGrow(); drawHuse(); drawC(); drawS(); drawMorph();
  attachLegendTips();
}
function redraw() { updateAll(true); }
function loop() {
  requestAnimationFrame(loop);
  if (state.playing) {
    const target = speedSteps(), t0 = performance.now();
    for (let k = 0; k < target; k++) {
      const r = stepOnce();
      if (r === 'stop') { updateAll(true); showDoneDialog(); return; }
      if (performance.now() - t0 > 30) break;
    }
    updateAll(false);
  } else if (state.needsRedraw) { updateAll(true); state.needsRedraw = false; }
}
function showDoneDialog() {
  let ov = $('doneDialog');
  if (!ov) {
    ov = document.createElement('div'); ov.id = 'doneDialog'; ov.className = 'done-overlay';
    ov.innerHTML = `<div class="done-box" role="dialog" aria-modal="true" aria-labelledby="doneTitle">
      <div class="done-title" id="doneTitle">Розрахунок завершено</div>
      <div id="doneText"></div>
      <div class="done-actions"><button class="primary" id="doneClose">Зрозуміло</button></div>
    </div>`;
    document.body.appendChild(ov);
    const close = () => ov.classList.remove('show');
    ov.addEventListener('click', e => { if (e.target === ov) close(); });
    document.addEventListener('keydown', e => { if (e.key === 'Escape') close(); });
    $('doneClose').addEventListener('click', close);
  }
  const s = state.sim, why = state.stopReason, q = state.ic === 'quench', R = state.ens ? state.ens.runs.filter(r => r.stopK !== null).length : 0;
  let html = '', more = '';
  if (why === STOP_STRIPE) {
    html = `<p class="done-text">Система <b>застигла</b> при t = ${fmtT(s.time)}: лишилося ${state.runMeas[state.runMeas.length - 1].Nd} області, і за останню чверть часу довжина меж майже не змінилась. Зазвичай це смуги через увесь зразок (бувають і похилі): їхні межі майже плоскі, кривини немає, тож рушійної сили для подальшого укрупнення теж немає.</p>`
      + '<ul class="done-list"><li>Так закінчується приблизно третина загартувань на квадратній ґратці; решта доходить до однієї фази.</li>'
      + (s.lattice && s.T > 0 ? '<li>При T &gt; 0 смуга колись зникне через теплові флуктуації межі, але цей час росте з розміром зразка дуже швидко.</li>' : '<li>При T = 0 смуга не зникне ніколи.</li>') + '</ul>';
  } else if (why === STOP_SAT || why === STOP_FEW) {
    html = `<p class="done-text">${why === STOP_SAT ? 'Домени стали порівнянними з розміром зразка: <b>ℓ<sub>C</sub> &gt; L/4</b>.' : 'Лишилася <b>одна фаза</b> — домени другої фази зникли.'} Далі ріст визначає скінченний розмір, а не скейлінг, тож прогін завершено.</p>`
      + '<ul class="done-list"><li>Довше вікно скейлінгу дає більший розмір L.</li><li>Розкид показника видно, якщо повторити дослід кілька разів кнопкою «Скинути».</li>'
      + '</ul>';
  } else if (why === STOP_DROP) {
    html = `<p class="done-text">Крапля зникла при <b>t = ${fmtT(s.time)}</b>.` + (s.conserved ? ' Склад при цьому не змінився: речовина краплі розчинилась у матриці.' : (state.dyn === 'ac' ? ' Швидкість спадання площі порівняно з −2π у таблиці перевірок.' : '')) + '</p>';
  }
  $('doneText').innerHTML = html;
  requestAnimationFrame(() => ov.classList.add('show'));
}

/* ============================================================
   ДОКУМЕНТАЦІЯ, ЕКСПОРТ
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
  if (!sections.length) return;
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
  const es = currentLengthSeries(), F = state.fits;
  const head = [`# Модель 1.4 (кінетика доменної структури): dyn=${state.dyn}, ic=${state.ic}, L=${Lval()}, h=${isLattice() ? 1 : state.h}, T=${state.T}, m0=${state.m0}, R0=${state.R0frac}, dt=${state.dt}, сценарій=${state.scen}, base_seed=${state.baseSeed}`,
    '# алгоритми: Глаубер — теплова ванна; Кавасакі — n-кратний шлях (BKL) з частотами Метрополіса; поле — Фур\'є-спектральна схема, спектральний лапласіан; версія 1.4-r2'];
  head.push(`# seed=${state.curSeed}`);
  if (F) for (const k of KEYS) {
    const r = F[k], jk = F.errKind === 'jk', e = (a, b) => (jk && a != null ? a : b);
    head.push(`# n_${k}: fit=${r.fit ? r.fit.slope.toFixed(4) + '+-' + e(r.fitJk, r.fit.se).toFixed(4) : 'NA'}, fit_l0=${r.fit3 ? r.fit3.n.toFixed(4) + (jk && r.fit3Jk != null ? '+-' + r.fit3Jk.toFixed(4) : '') + ' (l0=' + r.fit3.l0.toFixed(3) + ')' : 'NA'}, huse=${r.huse.ext !== null ? r.huse.ext.toFixed(4) : 'NA'}, huse_l0=${r.huseS.ext !== null ? r.huseS.ext.toFixed(4) : 'NA'}, errors=${jk ? 'jackknife' : 'regression'}`);
  }
  let body;
  if (state.ic === 'quench') body = 't,l_I,l_C,l_S,l_d,N_d,excess_energy\n' + es.t.map((t, i) => [t, es.I[i], es.C[i], es.S[i], es.d[i], es.Nd[i], es.dF[i]].join(',')).join('\n');
  else body = 't,A_geometric,A_composition\n' + state.aSeries.t.map((t, i) => `${t},${state.aSeries.A[i]},${state.aSeries.Ac[i]}`).join('\n');
  const url = URL.createObjectURL(new Blob([head.join('\n') + '\n' + body], { type: 'text/csv' }));
  download(url, `domains_1_4_${state.scen}_${state.dyn}_${state.ic}_L${Lval()}.csv`); setTimeout(() => URL.revokeObjectURL(url), 1000);
}

/* ============================================================
   КЕРУВАННЯ
   ============================================================ */
let scenDD, dynDD, icDD;
function setSlider(id, v, txt) { $(id + '_slider').value = v; $(id + '_val').textContent = txt; }
function syncControls() {
  scenDD && scenDD.setValue(state.scen); dynDD && dynDD.setValue(state.dyn); icDD && icDD.setValue(state.ic);
  setSlider('L', state.L, state.L); setSlider('T', state.T, state.T.toFixed(2)); setSlider('m0', state.m0, state.m0.toFixed(2));
  setSlider('R0', state.R0frac, state.R0frac.toFixed(2)); setSlider('h', state.h, state.h.toFixed(2)); setSlider('dt', state.dt, state.dt.toFixed(2));
  setSlider('speed', state.speedIdx, SPEEDS[state.speedIdx] + '×');
  document.querySelectorAll('#morphToggle button').forEach(b => b.classList.toggle('active', b.dataset.view === state.morphView));
  document.querySelectorAll('#huseToggle button').forEach(b => b.classList.toggle('active', b.dataset.view === state.huseView));
  const lat = isLattice(), q = state.ic === 'quench';
  for (const k of LOCKABLE) $(k + '_slider').disabled = false;
  const on = { T: lat, m0: q, R0: state.ic === 'droplet', h: !lat, dt: !lat };
  for (const [k, v] of Object.entries(on)) { $(k + '_slider').disabled = !v; $('blk_' + k).classList.toggle('off', !v); $('blk_' + k).title = v ? '' : NA_REASON[k]; }
  applyLocks();
}
const NA_REASON = { T: 'Лише для ґраткових динамік: поле розраховується при T = 0.', m0: 'Лише для старту «Загартування з хаосу».', R0: 'Лише для старту «Кругла крапля».', h: 'Лише для польових динамік.', dt: 'Лише для польових динамік: у ґратки час іде в MCS.', reps: 'Лише для старту «Загартування з хаосу».' };
/* Після «Старт» фізичні параметри, сценарій, динаміка і старт заблоковані; розблоковує їх
   лише «Скинути» (пауза — ні). Швидкість часу і перемикачі виглядів доступні. */
const LOCKABLE = ['L', 'T', 'm0', 'R0', 'h', 'dt'];
const LOCK_REASON = 'Змінюється лише до старту. Натисніть «Скинути».';
function applyLocks() {
  if (!state.paramsLocked) return;
  for (const k of LOCKABLE) {
    const sl = $(k + '_slider'), blk = $('blk_' + k);
    if (sl) sl.disabled = true;
    if (blk) { blk.classList.add('is-locked'); blk.title = LOCK_REASON; }
  }
  for (const d of [scenDD, dynDD, icDD]) if (d) { d.setDisabled(true); d.element.title = LOCK_REASON; }
}
function setParamsLocked(locked) {
  state.paramsLocked = locked;
  if (locked) { applyLocks(); return; }
  for (const k of LOCKABLE) { const blk = $('blk_' + k); if (blk) { blk.classList.remove('is-locked'); blk.title = ''; } }
  for (const d of [scenDD, dynDD, icDD]) if (d) { d.setDisabled(false); d.element.title = ''; }
  syncControls();
}
/* типові Δt і h для довільної комбінації динаміки й старту (режим «Власні параметри») */
function applyDefaults() {
  if (state.dyn === 'kawasaki') { if (state.T < 1.2) state.T = 1.8; state.tmaxIdx = 7; }
  else if (state.dyn === 'glauber') { if (state.T > 1.9) state.T = 1.0; state.tmaxIdx = 6; }
  if (state.dyn === 'ac') { state.dt = state.ic === 'droplet' ? 0.05 : 0.1; state.h = state.ic === 'droplet' ? 0.5 : 1; state.tmaxIdx = state.ic === 'quench' ? 5 : 3; }
  if (state.dyn === 'ch') { state.dt = 0.5; state.h = 1; state.tmaxIdx = state.ic === 'quench' ? 6 : 4; }
  if (state.ic !== 'quench' && isLattice()) state.tmaxIdx = 4;
  state.morphView = state.ic === 'quench' ? (state.morphView === 'A' ? 'Nd' : state.morphView) : 'A';
}
function applyScenario(v) {
  const sc = SCENARIOS.find(q => q.value === v);
  state.scen = v;
  if (sc && sc.p) {
    const p = sc.p;
    state.dyn = p.dyn; state.ic = p.ic;
    applyDefaults();
    for (const k of ['T', 'm0', 'L', 'h', 'dt', 'tmaxIdx']) if (p[k] !== undefined) state[k] = p[k];
    if (p.R0 !== undefined) state.R0frac = p.R0;
    if (p.m0 === undefined && p.ic === 'quench') state.m0 = 0;
  }
  syncControls(); doReset();
}
function toCustom() { if (state.scen !== 'custom') { state.scen = 'custom'; scenDD && scenDD.setValue('custom'); } }
function mountDropdowns() {
  scenDD = buildCustomDropdown({ options: SCENARIOS, value: state.scen, onChange: v => { if (v !== 'custom') applyScenario(v); else state.scen = 'custom'; } });
  $('scenMount').appendChild(scenDD.element);
  dynDD = buildCustomDropdown({ options: DYN_OPTIONS, value: state.dyn, onChange: v => { state.dyn = v; toCustom(); applyDefaults(); syncControls(); doReset(); } });
  $('dynMount').appendChild(dynDD.element);
  icDD = buildCustomDropdown({ options: IC_OPTIONS, value: state.ic, onChange: v => { state.ic = v; toCustom(); applyDefaults(); syncControls(); doReset(); } });
  $('icMount').appendChild(icDD.element);
}
function bindUI() {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b => b.addEventListener('click', () => switchPage(b.dataset.page)));
  $('startBtn').addEventListener('click', () => {
    if (state.stopReason) {                                  // після автозупинки продовжувати нема чого
      if (window.labToast) labToast($('startBtn'), state.stopReason === STOP_DROP ? 'Крапля вже зникла — натисніть «Скинути»' : 'Система наситилась — натисніть «Скинути»');
      return;
    }
    state.playing = true; setParamsLocked(true); updateStatusPill();
  });
  $('pauseBtn').addEventListener('click', () => { state.playing = false; state.needsRedraw = true; updateStatusPill(); });
  $('resetBtn').addEventListener('click', () => { setParamsLocked(false); doReset(); });
  $('csvBtn').addEventListener('click', exportCSV);
  const toggles = [['mainToggle', 'mainView'], ['cToggle', 'cView'], ['sToggle', 'sView'], ['morphToggle', 'morphView'], ['huseToggle', 'huseView']];
  for (const [id, key] of toggles) document.querySelectorAll(`#${id} button`).forEach(b => b.addEventListener('click', () => {
    if (key === 'morphView' && b.dataset.view === 'A' && state.ic === 'quench' && window.labToast) labToast(b, 'Площа краплі має зміст для старту «Кругла крапля» або «Смуга»');
    document.querySelectorAll(`#${id} button`).forEach(x => x.classList.toggle('active', x === b));
    state[key] = b.dataset.view; state.needsRedraw = true;
  }));
  const pngs = { pngMainBtn: 'mainCanvas', pngGrowBtn: 'growGraph', pngHuseBtn: 'huseGraph', pngCBtn: 'cGraph', pngSBtn: 'sGraph', pngMorphBtn: 'morphGraph' };
  for (const [b, c] of Object.entries(pngs)) $(b).addEventListener('click', () => download(window.labExportShot ? labExportShot($(c), () => updateAll(true)) : $(c).toDataURL(), `domains_1_4_${c}_${state.dyn}.png`));
  const sliders = [
    ['L', v => v, v => { state.L = +v; }],
    ['T', v => (+v).toFixed(2), v => { state.T = +v; }],
    ['m0', v => (+v).toFixed(2), v => { state.m0 = +v; }],
    ['R0', v => (+v).toFixed(2), v => { state.R0frac = +v; }],
    ['h', v => (+v).toFixed(2), v => { state.h = +v; }],
    ['dt', v => (+v).toFixed(2), v => { state.dt = +v; }]
  ];
  for (const [k, fmt, set] of sliders) {
    $(k + '_slider').addEventListener('input', () => { const v = $(k + '_slider').value; $(k + '_val').textContent = fmt(v); set(v); });
    $(k + '_slider').addEventListener('change', () => { toCustom(); doReset(); });
  }
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×'; });
  initGraphTips();
  attachInfoTooltips();
  window.addEventListener('resize', () => { state.needsRedraw = true; });
}

mountDropdowns(); bindUI(); applyScenario(state.scen); setupDocsToc(); requestAnimationFrame(loop);
