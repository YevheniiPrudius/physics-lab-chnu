'use strict';
/* ============================================================
   ЯДРО МОДЕЛІ 8.2 · РОЗПАД СПЛАВУ ЧЕРЕЗ ВАКАНСІЇ (3D)
   Проста кубічна ґратка L×L×L (довільне L), періодичні межі,
   Z = 6 найближчих сусідів. Вузол: A (0), B (1) або вакансія V (2).
       E = Σ ε_XY,  ε_AA = −2J(1 − a),  ε_BB = −2J(1 + a),  ε_AB = ε_XV = 0
   Без вакансій це модель Ізінга з J = (2ε_AB − ε_AA − ε_BB)/4 = 1
   (k_B T_c = 4.5115 J, чисельно); a дає поле Z·a на вузол, яке при
   сталому складі лише зсуває енергію, але змінює енергію утворення
   вакансії: E_f^X = −(Z/2) ε_XX = −3ε_XX.
   Механізми й частоти — як у моделі 8.1 (Метрополіс або розірвані
   зв'язки для стрибків у вакансію; прямий обмін Кавасакі).
   ============================================================ */
function makeRNG(seed) {                          // sfc32: окремий потік для кожної моделі
  let a = 0x9E3779B9, b = 0x243F6A88, c = 0xB7E15162, d = (seed >>> 0) || 1;
  const f = () => {
    const t = (((a + b) | 0) + d) | 0;
    d = (d + 1) | 0; a = b ^ (b >>> 9); b = (c + (c << 3)) | 0;
    c = (c << 21) | (c >>> 11); c = (c + t) | 0;
    return (t >>> 0) / 4294967296;
  };
  for (let i = 0; i < 15; i++) f();
  return f;
}
const ZN = 6;
const KC3 = 0.2216544, TC = 1 / KC3;              // k_B T_c / J = 4.5115 (Талапов, Бльоте 1996)

class Alloy3 {
  /* o: { L, c, T, nV, a, nuA, nuB, mech:'vac'|'kaw', rate:'bond'|'metro', seed, init:'random'|'slab', from } */
  init(o) {
    const rnd = this.rnd = makeRNG(o.seed || 1);
    const L = o.L, N = L * L * L; this.L = L; this.N = N;          // будь-яке L ≥ 4; вузол i = x + L·y + L²·z
    this.X = new Uint8Array(N); this.Y = new Uint8Array(N); this.Z = new Uint8Array(N);
    for (let z = 0, i = 0; z < L; z++) for (let y = 0; y < L; y++) for (let x = 0; x < L; x++, i++) { this.X[i] = x; this.Y[i] = y; this.Z[i] = z; }
    this.T = o.T; this.beta = 1 / o.T; this.a = o.a || 0; this.mech = o.mech; this.rate = o.rate || 'metro';
    this.nuA = o.nuA ?? 1; this.nuB = o.nuB ?? 1;
    this.NB = new Int32Array(N * ZN);              // таблиця сусідів (швидше за обчислення індексів щоразу)
    for (let i = 0; i < N; i++) for (let k = 0; k < ZN; k++) this.NB[i * ZN + k] = this.nbCalc(i, k);
    this.E = new Float64Array(9);
    this.E[0] = -2 * (1 - this.a); this.E[4] = -2 * (1 + this.a);
    this.s = new Uint8Array(N);
    const nV = this.mech === 'vac' ? (o.from ? o.from.reduce((q, x) => q + (x === 2), 0) : Math.max(1, o.nV | 0)) : 0;
    const nAt = N - nV, nA = Math.round(o.c * nAt);
    const idx = new Int32Array(N); for (let i = 0; i < N; i++) idx[i] = i;
    for (let i = N - 1; i > 0; i--) { const j = (rnd() * (i + 1)) | 0; const t = idx[i]; idx[i] = idx[j]; idx[j] = t; }
    if (o.from) {
      this.s.set(o.from);
      if (nV === 0) {                              // вакансії → атоми так, щоб частка A якнайточніше дорівнювала c
        let a = 0; for (let i = 0; i < N; i++) if (this.s[i] === 0) a++;
        const want = Math.round(o.c * N);
        for (let i = 0; i < N; i++) if (this.s[i] === 2) { if (a < want) { this.s[i] = 0; a++; } else this.s[i] = 1; }
      }
    } else if (o.init === 'slab') {                // пластина фази A (дві плоскі межі x = const), обидві фази з еталонним рівноважним складом
      const cm = o.T < TC ? (1 - m0Ref(o.T)) / 2 : 0;
      const w = Math.max(2, Math.min(L - 2, Math.round((nA / (L * L) - L * cm) / (1 - 2 * cm)))), x0 = Math.floor((L - w) / 2);
      for (let i = 0; i < N; i++) { const x = this.X[i], inA = x >= x0 && x < x0 + w; this.s[i] = (rnd() < cm) === inA ? 1 : 0; }
      let cntA = 0; for (let i = 0; i < N; i++) if (this.s[i] === 0) cntA++;
      for (let k = 0; k < N && cntA !== nA; k++) { const i = idx[k]; if (cntA < nA && this.s[i] === 1) { this.s[i] = 0; cntA++; } else if (cntA > nA && this.s[i] === 0) { this.s[i] = 1; cntA--; } }
      let q = 0; for (let k = 0; k < N && q < nV; k++) { const i = idx[N - 1 - k]; if (this.s[i] === 1) { this.s[i] = 2; q++; } }
    } else for (let k = 0; k < N; k++) this.s[idx[k]] = k < nV ? 2 : k < nV + nA ? 0 : 1;
    { let a = 0, b = 0; for (let i = 0; i < N; i++) { if (this.s[i] === 0) a++; else if (this.s[i] === 1) b++; } this.nA = a; this.nB = b; this.nV = N - a - b; }
    this.vac = new Int32Array(this.nV); { let q = 0; for (let i = 0; i < N; i++) if (this.s[i] === 2) this.vac[q++] = i; }
    this.vr = new Float64Array(ZN * this.nV); this.vsum = new Float64Array(this.nV); this.Rtot = 0;
    this.vph = new Int8Array(this.nV).fill(-1); this.nph = new Float64Array(3);
    this.t = 0; this.jumps = 0; this.attempts = 0;
    this.vPhase = new Float64Array(3);
    for (let v = 0; v < this.nV; v++) this.vacRates(v);
    this.trail = [];
    this.energy = this.totalEnergy();
    return this;
  }
  nb(i, k) { return this.NB[i * ZN + k]; }
  nbCalc(i, k) {
    const L = this.L, x = this.X[i], y = this.Y[i], z = this.Z[i], w = u => (u + L) % L, id = (a, b, d) => a + L * (b + L * d);
    switch (k) {
      case 0: return id(w(x + 1), y, z);
      case 1: return id(w(x - 1), y, z);
      case 2: return id(x, w(y + 1), z);
      case 3: return id(x, w(y - 1), z);
      case 4: return id(x, y, w(z + 1));
      default: return id(x, y, w(z - 1));
    }
  }
  bondE(i, X, skip) { const NB = this.NB, s = this.s, E = this.E, o = i * ZN, b = X * 3; let e = 0; for (let k = 0; k < ZN; k++) { const j = NB[o + k]; if (j !== skip) e += E[b + s[j]]; } return e; }
  isingU() {                                      // −3⟨s s'⟩ по парах атом–атом: енергія Ізінга на вузол (J = 1)
    let sum = 0, nb = 0;
    for (let i = 0; i < this.N; i++) { const X = this.s[i]; if (X === 2) continue; const si = X === 0 ? 1 : -1;
      for (const k of [0, 2, 4]) { const Y = this.s[this.nb(i, k)]; if (Y === 2) continue; sum += si * (Y === 0 ? 1 : -1); nb++; } }
    return -3 * sum / nb;
  }
  totalEnergy() { let e = 0; for (let i = 0; i < this.N; i++) { const X = this.s[i]; e += this.E[X * 3 + this.s[this.nb(i, 0)]] + this.E[X * 3 + this.s[this.nb(i, 2)]] + this.E[X * 3 + this.s[this.nb(i, 4)]]; } return e; }
  vacRates(v) {
    const iv = this.vac[v], b = this.beta; let sum = 0;
    for (let k = 0; k < ZN; k++) {
      const j = this.nb(iv, k), X = this.s[j]; let w = 0;
      if (X !== 2) {
        const nu = X === 0 ? this.nuA : this.nuB, Ei = this.bondE(j, X, iv), Ef = this.bondE(iv, X, j);
        w = this.rate === 'bond' ? nu * Math.exp(b * Ei) : nu * Math.min(1, Math.exp(-b * (Ef - Ei)));
      }
      this.vr[ZN * v + k] = w; sum += w;
    }
    this.Rtot += sum - this.vsum[v]; this.vsum[v] = sum;
    const p = this.phaseOfSite(iv), p0 = this.vph[v];
    if (p !== p0) { if (p0 >= 0) this.nph[p0]--; this.nph[p]++; this.vph[v] = p; }
  }
  phaseOfSite(i) {                                // 0 — шість сусідів A, 1 — шість B, 2 — змішане оточення
    const NB = this.NB, s = this.s, o = i * ZN; let a = 0, bb = 0; for (let k = 0; k < ZN; k++) { const X = s[NB[o + k]]; if (X === 0) a++; else if (X === 1) bb++; }
    return a === ZN ? 0 : bb === ZN ? 1 : 2;
  }
  envCounts() {
    let nA6 = 0, nB6 = 0;
    for (let i = 0; i < this.N; i++) { const X = this.s[i]; if (X === 2) continue; const p = this.phaseOfSite(i); if (p === 0 && X === 0) nA6++; else if (p === 1 && X === 1) nB6++; }
    return { nA6, nB6, nAt: this.nA + this.nB };
  }
  dist(p, q) {                                    // відстань «міського кварталу» з урахуванням періодичності
    const L = this.L, d1 = (u, w) => { const d = ((u - w) % L + L) % L; return Math.min(d, L - d); };
    return d1(this.X[p], this.X[q]) + d1(this.Y[p], this.Y[q]) + d1(this.Z[p], this.Z[q]);
  }
  advanceVac(tEnd, maxJumps) {
    const nV = this.nV, rnd = this.rnd; let done = 0;
    while (done < maxJumps) {
      if (!(this.Rtot > 1e-300)) { this.t = tEnd; break; }
      const tau = -Math.log(1 - rnd()) / this.Rtot, ph = this.vPhase, np = this.nph;
      if (this.t + tau > tEnd) { const r = tEnd - this.t; ph[0] += r * np[0]; ph[1] += r * np[1]; ph[2] += r * np[2]; this.t = tEnd; break; }
      ph[0] += tau * np[0]; ph[1] += tau * np[1]; ph[2] += tau * np[2];
      this.t += tau;
      let r = rnd() * this.Rtot, v = 0;
      for (; v < nV - 1; v++) { if (r < this.vsum[v]) break; r -= this.vsum[v]; }
      let k = 0; for (; k < ZN - 1; k++) { if (r < this.vr[ZN * v + k]) break; r -= this.vr[ZN * v + k]; }
      const iv = this.vac[v], j = this.nb(iv, k), X = this.s[j];
      if (X === 2) { this.vacRates(v); continue; }
      const dE = this.bondE(iv, X, j) - this.bondE(j, X, iv);
      this.s[iv] = X; this.s[j] = 2; this.vac[v] = j; this.energy += dE; this.jumps++; done++;
      if (v === 0) { this.trail.push(j); if (this.trail.length > 4000) this.trail.splice(0, 1000); }
      this.vacRates(v);
      if (nV > 1) for (let u = 0; u < nV; u++) if (u !== v) { const q = this.vac[u]; if (this.dist(q, j) <= 3 || this.dist(q, iv) <= 3) this.vacRates(u); }
      if ((this.jumps & 0xfffff) === 0) { this.Rtot = 0; for (let u = 0; u < nV; u++) this.Rtot += this.vsum[u]; }
    }
    return done;
  }
  advanceKaw(nAttempts) {
    const N = this.N, s = this.s, b = this.beta, rnd = this.rnd;
    for (let q = 0; q < nAttempts; q++) {
      const i = (rnd() * N) | 0, k = (rnd() * ZN) | 0, j = this.nb(i, k), X = s[i], Y = s[j];
      this.attempts++;
      if (X === Y) continue;
      const dE = this.bondE(i, Y, j) + this.bondE(j, X, i) - this.bondE(i, X, j) - this.bondE(j, Y, i);
      if (dE > 0 && rnd() >= Math.exp(-b * dE)) continue;
      s[i] = Y; s[j] = X; this.energy += dE; this.jumps += 2;
    }
    this.t = this.attempts / N;
  }
  /* ---- вимірювання ---- */
  clusters(minSize = 5) {                         // кластери меншості, 6-зв'язність
    const N = this.N, s = this.s, minor = this.nA <= this.nB ? 0 : 1, lab = new Int32Array(N).fill(-1), sizes = [];
    const stack = new Int32Array(N);
    for (let i = 0; i < N; i++) {
      if (s[i] !== minor || lab[i] >= 0) continue;
      const id = sizes.length; let sp = 0, n = 0; stack[sp++] = i; lab[i] = id;
      while (sp) { const p = stack[--sp]; n++; for (let k = 0; k < ZN; k++) { const q = this.nb(p, k); if (s[q] === minor && lab[q] < 0) { lab[q] = id; stack[sp++] = q; } } }
      sizes.push(n);
    }
    let inBig = 0, inSmall = 0, count = 0, Rs = 0, maxN = 0;
    for (const n of sizes) { if (n >= minSize) { inBig += n; count++; Rs += Math.cbrt(3 * n / (4 * Math.PI)); if (n > maxN) maxN = n; } else inSmall += n; }
    const atoms = this.nA + this.nB, other = atoms - (minor === 0 ? this.nA : this.nB);
    return { minor, count, R: count ? Rs / count : 0, inBig, maxFrac: inBig ? maxN / inBig : 0, cMatrix: inSmall / Math.max(inSmall + other, 1) };
  }
  /* ковзна сума вздовж осі ax (0 — x, 1 — y, 2 — z) з півшириною w, періодично */
  _box(src, dst, ax, w) {
    const L = this.L, st = ax === 0 ? 1 : ax === 1 ? L : L * L, wr = u => ((u % L) + L) % L;
    for (let a = 0; a < L; a++) for (let b = 0; b < L; b++) {
      const base = ax === 0 ? L * (a + L * b) : ax === 1 ? a + L * L * b : a + L * b;   // решта двох координат
      let acc = 0; for (let d = -w; d <= w; d++) acc += src[base + wr(d) * st];
      for (let u = 0; u < L; u++) { dst[base + u * st] = acc; acc += src[base + wr(u + w + 1) * st] - src[base + wr(u - w) * st]; }
    }
  }
  bulkCompositions(w = 2, r = 2) {
    const N = this.N, s = this.s;
    const v = new Float32Array(N), t1 = new Float32Array(N), t2 = new Float32Array(N);
    for (let i = 0; i < N; i++) v[i] = s[i] === 0 ? 1 : s[i] === 1 ? -1 : 0;
    this._box(v, t1, 0, w); this._box(t1, t2, 1, w); this._box(t2, t1, 2, w);
    for (let i = 0; i < N; i++) v[i] = t1[i] >= 0 ? 1 : -1;
    this._box(v, t1, 0, r); this._box(t1, t2, 1, r); this._box(t2, t1, 2, r);
    const full = (2 * r + 1) ** 3; let nA1 = 0, n1 = 0, nA2 = 0, n2 = 0;
    for (let i = 0; i < N; i++) {
      if (s[i] === 2) continue;
      if (t1[i] >= full - 0.5) { n1++; if (s[i] === 0) nA1++; } else if (t1[i] <= -full + 0.5) { n2++; if (s[i] === 0) nA2++; }
    }
    return { cA_Arich: n1 > 100 ? nA1 / n1 : NaN, cA_Brich: n2 > 100 ? nA2 / n2 : NaN, nArich: n1, nBrich: n2 };
  }
  structure() {
    const L = this.L, N = this.N, re = new Float64Array(N), im = new Float64Array(N);
    let mean = 0; for (let i = 0; i < N; i++) { re[i] = this.s[i] === 0 ? 1 : this.s[i] === 1 ? -1 : 0; mean += re[i]; } mean /= N;
    for (let i = 0; i < N; i++) re[i] -= mean;
    fft3d(re, im, L);
    const nb = L / 2, Sk = new Float64Array(nb), cnt = new Float64Array(nb), f = q => q <= L / 2 ? q : q - L;
    for (let kz = 0; kz < L; kz++) for (let ky = 0; ky < L; ky++) for (let kx = 0; kx < L; kx++) {
      const q = Math.hypot(f(kx), f(ky), f(kz)), b = Math.round(q); if (b < 1 || b >= nb) continue;
      const i = (kz * L + ky) * L + kx; Sk[b] += (re[i] * re[i] + im[i] * im[i]) / N; cnt[b]++;
    }
    for (let b = 1; b < nb; b++) Sk[b] /= Math.max(cnt[b], 1);
    let s0 = 0, s1 = 0; const bc = Math.floor(L / 4);
    for (let b = 1; b <= bc; b++) { const k = 2 * Math.PI * b / L; s0 += Sk[b]; s1 += k * Sk[b]; }
    return { Sk, ell: 2 * Math.PI / (s1 / Math.max(s0, 1e-30)) };
  }
}
function fft1(re, im, off, stride, n, tr, ti) {
  for (let i = 0; i < n; i++) { tr[i] = re[off + i * stride]; ti[i] = im[off + i * stride]; }
  for (let i = 1, j = 0; i < n; i++) { let bit = n >> 1; for (; j & bit; bit >>= 1) j ^= bit; j ^= bit; if (i < j) { let t = tr[i]; tr[i] = tr[j]; tr[j] = t; t = ti[i]; ti[i] = ti[j]; ti[j] = t; } }
  for (let len = 2; len <= n; len <<= 1) {
    const ang = -2 * Math.PI / len, wr = Math.cos(ang), wi = Math.sin(ang), h = len >> 1;
    for (let i = 0; i < n; i += len) { let cr = 1, ci = 0; for (let k = 0; k < h; k++) { const a = i + k, b = a + h, xr = tr[b] * cr - ti[b] * ci, xi = tr[b] * ci + ti[b] * cr; tr[b] = tr[a] - xr; ti[b] = ti[a] - xi; tr[a] += xr; ti[a] += xi; const t = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = t; } }
  }
  for (let i = 0; i < n; i++) { re[off + i * stride] = tr[i]; im[off + i * stride] = ti[i]; }
}
function dft1(re, im, off, stride, n, tr, ti) {      // пряме ДПФ для n, що не є степенем двійки (n ≤ 64 — швидко)
  if (!dft1.c || dft1.n !== n) { dft1.n = n; dft1.c = new Float64Array(n); dft1.s = new Float64Array(n); for (let k = 0; k < n; k++) { dft1.c[k] = Math.cos(2 * Math.PI * k / n); dft1.s[k] = -Math.sin(2 * Math.PI * k / n); } }
  const C = dft1.c, S = dft1.s;
  for (let i = 0; i < n; i++) { tr[i] = re[off + i * stride]; ti[i] = im[off + i * stride]; }
  for (let k = 0; k < n; k++) { let ar = 0, ai = 0, idx = 0; for (let j = 0; j < n; j++) { const cr = C[idx], ci = S[idx]; ar += tr[j] * cr - ti[j] * ci; ai += tr[j] * ci + ti[j] * cr; idx += k; if (idx >= n) idx -= n; } re[off + k * stride] = ar; im[off + k * stride] = ai; }
}
function fft3d(re, im, L) {
  const tr = new Float64Array(L), ti = new Float64Array(L), L2 = L * L, f = (L & (L - 1)) === 0 ? fft1 : dft1;
  for (let z = 0; z < L; z++) for (let y = 0; y < L; y++) f(re, im, z * L2 + y * L, 1, L, tr, ti);
  for (let z = 0; z < L; z++) for (let x = 0; x < L; x++) f(re, im, z * L2 + x, L, L, tr, ti);
  for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) f(re, im, y * L + x, L2, L, tr, ti);
}

/* ============================================================
   ЕТАЛОННА ТЕРМОДИНАМІКА ПРОСТОЇ КУБІЧНОЇ МОДЕЛІ ІЗІНГА
   Точного розв'язку немає. m₀(T):
   • 0.74 T_c < T < T_c — апроксимація Талапова–Бльоте (1996) їхніх даних
     Монте-Карло: m = t^β (a₀ − a₁ t^θ − a₂ t), t = 1 − K_c/K;
   • T ≤ 0.74 T_c — таблиця нашого кластерного Монте-Карло (Вольф,
     L = 48, 10 блоків; у перекритті 0.74–0.86 T_c збігається з апроксимацією в межах 2.5·10⁻⁴), див. документацію; між вузлами — лінійна інтерполяція.
   ============================================================ */
const M0_TABLE = [[0.20,0.999997,4.4e-07],[0.22,0.999988,6.8e-07],[0.24,0.999968,1.4e-06],[0.26,0.999926,1.3e-06],[0.28,0.999853,3.0e-06],[0.30,0.999713,4.2e-06],[0.32,0.999503,6.2e-06],[0.34,0.999169,4.7e-06],[0.36,0.998709,3.2e-06],[0.38,0.998062,1.2e-05],[0.40,0.997250,1.9e-05],[0.42,0.996119,1.9e-05],[0.44,0.994804,1.7e-05],[0.46,0.993068,1.6e-05],[0.48,0.991020,2.1e-05],[0.50,0.988548,2.6e-05],[0.52,0.985594,2.7e-05],[0.54,0.982157,4.0e-05],[0.56,0.978204,3.5e-05],[0.58,0.973698,4.0e-05],[0.60,0.968398,3.6e-05],[0.62,0.962325,3.9e-05],[0.64,0.955590,5.8e-05],[0.66,0.948073,6.8e-05],[0.68,0.939313,7.6e-05],[0.70,0.929661,9.0e-05],[0.72,0.918606,9.3e-05],[0.74,0.906297,1.7e-04]];   // [T/T_c, m₀, стандартна похибка за 10 блоками]
function m0TB(T) { const t = 1 - KC3 * T; return t > 0 ? Math.pow(t, 0.32694109) * (1.6919045 - 0.34357731 * Math.pow(t, 0.50842026) - 0.42572366 * t) : 0; }
function m0Ref(T) {
  const tr = T / TC; if (tr >= 1) return 0;
  if (tr >= 0.74 || !M0_TABLE.length) return m0TB(T);
  const tab = M0_TABLE; if (tr <= tab[0][0]) { const u = Math.exp(-4 / T); return 1 - 2 * u ** 3 - 12 * u ** 5; }   // низькотемпературний ряд (два перші члени)
  for (let i = 1; i < tab.length; i++) if (tr <= tab[i][0]) { const [x0, y0] = tab[i - 1], [x1, y1] = tab[i]; return y0 + (y1 - y0) * (tr - x0) / (x1 - x0); }
  return m0TB(T);
}
function binodal(T) { const m = m0Ref(T); return [(1 - m) / 2, (1 + m) / 2]; }
function spinodalMF(T) { const r = 1 - T / TC; if (r <= 0) return [0.5, 0.5]; const m = Math.sqrt(r); return [(1 - m) / 2, (1 + m) / 2]; }

if (false) module.exports = { Alloy3, TC, KC3, m0TB, m0Ref, binodal, spinodalMF, makeRNG, fft3d, M0_TABLE };

const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
function legendHTML(items) {
  return items.map(it => `<span class="legend-item"${it.info ? ` data-info="${it.info}"` : ''}><span class="legend-swatch" style="${it.dot ? `width:8px;height:8px;border-radius:50%;background:${it.color};` : it.dash ? `background:transparent;border-top:2px ${it.dash} ${it.color};height:0;` : `background:${it.color};`}"></span>${it.text}</span>`).join('');
}
/* підказка до графіка: лише при наведенні на позначення величини в заголовку
   (c*(x), ⟨R²⟩(t), Q(t) …); ключ залежить від режиму */
const GRAPH_EL = { pd: 'pdTitle', kin: 'kinTitle', v: 'vTitle' };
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
   ОБ'ЄМНИЙ ВИГЛЯД 3D-СПЛАВУ · WebGL2 (модель 8.2)
   Атоми вибраного сорту — точкові спрайти з затіненням кулі, решта
   прихована (або ледь видна в режимі «вакансії»), вакансії — темні порожні
   кільця, шлях вакансії №1 — червона ламана. «Розріз» ховає
   половину куба (x ≥ L/2), щоб було видно будову всередині.
   Орбітальна камера: перетягування — обертання, колесо — масштаб,
   подвійне клацання — скидання.
   ============================================================ */
const KVol = (() => {
  let gl = null, cvs = null, ovl = null, ok = false;
  let progPts, progLin, bufPos, bufCol, bufKind, bufLin, bufLinCol, vao, vaoLin;
  const cam = { yaw: -0.62, pitch: 0.42, dist: 2.25, auto: true, drag: null };
  let onChange = () => {};
  const VS_PTS = `#version 300 es
  in vec3 aPos; in vec4 aCol; in float aKind;
  uniform mat4 uMVP; uniform mat4 uMV; uniform float uScale; uniform vec4 uSize;
  out vec4 vCol; out float vKind;
  void main() {
    vec4 mv = uMV * vec4(aPos, 1.0);
    gl_Position = uMVP * vec4(aPos, 1.0);
    float s = aKind < 0.5 ? uSize.x : (aKind < 1.5 ? uSize.y : uSize.z);
    gl_PointSize = max(1.5, s * uScale / max(-mv.z, 0.01));
    vCol = aCol; vKind = aKind;
  }`;
  const FS_PTS = `#version 300 es
  precision mediump float;
  in vec4 vCol; in float vKind; out vec4 o;
  void main() {
    vec2 p = gl_PointCoord * 2.0 - 1.0; p.y = -p.y;
    float r2 = dot(p, p);
    if (r2 > 1.0) discard;
    if (vKind > 1.5) {                          // вакансія — порожнє кільце
      float r = sqrt(r2);
      if (r < 0.6) discard;
      float a = smoothstep(0.6, 0.65, r) * (1.0 - smoothstep(0.96, 1.0, r));
      o = vec4(vCol.rgb, vCol.a * a); return;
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
    cvs.addEventListener('wheel', e => { e.preventDefault(); cam.dist = Math.max(0.8, Math.min(6, cam.dist * Math.exp(e.deltaY * 0.0012))); onChange(); }, { passive: false });
    cvs.addEventListener('dblclick', () => { reset(); onChange(); });
    cvs.style.cursor = 'grab'; cvs.style.touchAction = 'none';
    return (ok = true);
  }

  /* o: { show:'A'|'B'|'both'|'vac', cut:bool, hideSolute:bool, cA, cB, cV, trail:[індекси], trailCol, bg } */
  function draw(s, o) {
    if (!ok) return;
    const dpr = window.devicePixelRatio || 1;
    const W = Math.round(cvs.offsetWidth * dpr), H = Math.round(cvs.offsetHeight * dpr);
    if (cvs.width !== W || cvs.height !== H) { cvs.width = W; cvs.height = H; }
    if (ovl.width !== W || ovl.height !== H) { ovl.width = W; ovl.height = H; }
    const L = s.L, SX = s.X, SY = s.Y, SZ = s.Z, sc = 1 / L, half = L / 2;
    const fov = 0.62, P = persp(fov, W / H, 0.05, 50);
    const MV = mul(trans(0, 0, -cam.dist), mul(rotX(cam.pitch), rotY(cam.yaw)));
    const MVP = mul(P, MV), uScale = H / (2 * Math.tan(fov / 2));
    const show = o.show, cut = o.cut;
    const toW = (x, y, z) => [(x + 0.5 - half) * sc, (z + 0.5 - half) * sc, (y + 0.5 - half) * sc];
    const cS = show === 'B' ? hexA(o.cB, 1) : hexA(o.cA, 1), faint = [hexA(o.cA, 0.05), hexA(o.cB, 0.06)];
    const want = show === 'B' ? 1 : 0, cAs = hexA(o.cA, 1), cBs = hexA(o.cB, 1);
    const N = s.N;
    if (!draw._buf || draw._buf.cap < N) draw._buf = { cap: N, SP: new Float32Array(N * 3), SC: new Float32Array(N * 4), GP: new Float32Array(N * 3), GC: new Float32Array(N * 4), VP: null };
    if (!draw._buf.VP || draw._buf.VP.length < 3 * Math.max(s.nV, 1)) draw._buf.VP = new Float32Array(3 * Math.max(s.nV, 1) + 3);   // місткість для вакансій — окремо: N_V може зрости за сталого L
    const B = draw._buf; let ns = 0, ng = 0;
    for (let i = 0; i < N; i++) {
      const X = s.s[i]; if (X === 2) continue;
      const x = SX[i]; if (cut && x >= half) continue;
      const y = SY[i], z = SZ[i];
      if (show !== 'vac') {
        if (show !== 'both' && X !== want) continue;
        if (o.hideSolute && show !== 'both') { let like = 0; const b6 = i * 6; for (let k = 0; k < 6; k++) if (s.s[s.NB[b6 + k]] === X) like++; if (like < 2) continue; }   // розчинені атоми й пари — не показувати
        const c = show === 'both' ? (X === 0 ? cAs : cBs) : cS;
        B.SP[3 * ns] = (x + 0.5 - half) * sc; B.SP[3 * ns + 1] = (z + 0.5 - half) * sc; B.SP[3 * ns + 2] = (y + 0.5 - half) * sc;
        B.SC[4 * ns] = c[0]; B.SC[4 * ns + 1] = c[1]; B.SC[4 * ns + 2] = c[2]; B.SC[4 * ns + 3] = 1; ns++;
      } else if (X === 0 || ((x + y + z) & 1) === 0) {   // у режимі «вакансії» — лише ледь видні атоми (B через один, щоб не засліплювали)
        const c = faint[X]; B.GP[3 * ng] = (x + 0.5 - half) * sc; B.GP[3 * ng + 1] = (z + 0.5 - half) * sc; B.GP[3 * ng + 2] = (y + 0.5 - half) * sc;
        B.GC[4 * ng] = c[0]; B.GC[4 * ng + 1] = c[1]; B.GC[4 * ng + 2] = c[2]; B.GC[4 * ng + 3] = c[3]; ng++;
      }
    }
    let nv = 0;
    for (let v = 0; v < s.nV; v++) { const q = s.vac[v], x = SX[q]; if (cut && x >= half) continue; const w = toW(x, SY[q], SZ[q]); B.VP.set(w, 3 * nv); nv++; }
    // лінії: каркас куба (або половини), шлях вакансії
    const Lp = [], LC = [], seg = (a, b, c) => { Lp.push(...a, ...b); LC.push(...c, ...c); };
    const xe = cut ? half : L, box = [0.45, 0.46, 0.5, 0.55];
    const cn = (x, y, z) => [(x - half) * sc, (z - half) * sc, (y - half) * sc];
    const Cn = [cn(0, 0, 0), cn(xe, 0, 0), cn(xe, L, 0), cn(0, L, 0), cn(0, 0, L), cn(xe, 0, L), cn(xe, L, L), cn(0, L, L)];
    [[0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 7], [7, 4], [0, 4], [1, 5], [2, 6], [3, 7]].forEach(([a, b]) => seg(Cn[a], Cn[b], box));
    if (o.trail && o.trail.length > 1) {
      const tc = hexA(o.trailCol, 0.85); let prev = null;
      for (const q of o.trail) {
        const x = SX[q], y = SY[q], z = SZ[q];
        if (prev && Math.abs(x - prev[0]) + Math.abs(y - prev[1]) + Math.abs(z - prev[2]) === 1 && !(cut && (x >= half || prev[0] >= half))) seg(toW(...prev), toW(x, y, z), tc);
        prev = [x, y, z];
      }
    }
    const bg = hexA(o.bg, 1);
    gl.viewport(0, 0, W, H); gl.clearColor(bg[0], bg[1], bg[2], 1); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL);
    gl.enable(gl.BLEND); gl.blendFuncSeparate(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA, gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
    const lines = (P3, C4) => {
      gl.useProgram(progLin); gl.bindVertexArray(vaoLin);
      gl.uniformMatrix4fv(gl.getUniformLocation(progLin, 'uMVP'), false, MVP);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufLin); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(P3), gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufLinCol); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(C4), gl.DYNAMIC_DRAW);
      gl.drawArrays(gl.LINES, 0, P3.length / 3);
    };
    gl.useProgram(progPts); gl.bindVertexArray(vao);
    gl.uniformMatrix4fv(gl.getUniformLocation(progPts, 'uMVP'), false, MVP);
    gl.uniformMatrix4fv(gl.getUniformLocation(progPts, 'uMV'), false, MV);
    gl.uniform1f(gl.getUniformLocation(progPts, 'uScale'), uScale);
    gl.uniform4f(gl.getUniformLocation(progPts, 'uSize'), 1.05 * sc, 0.8 * sc, Math.max(3, L / 14) * sc, 0);
    const pts = (P3, C4, n, kindV, col) => {
      if (!n) return;
      gl.useProgram(progPts); gl.bindVertexArray(vao);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufPos); gl.bufferData(gl.ARRAY_BUFFER, P3.subarray(0, 3 * n), gl.DYNAMIC_DRAW);
      let C = C4; if (!C) { C = new Float32Array(4 * n); for (let i = 0; i < n; i++) C.set(col, 4 * i); } else C = C.subarray(0, 4 * n);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufCol); gl.bufferData(gl.ARRAY_BUFFER, C, gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufKind); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(n).fill(kindV), gl.DYNAMIC_DRAW);
      gl.drawArrays(gl.POINTS, 0, n);
    };
    pts(B.SP, B.SC, ns, 0);
    lines(Lp, LC);
    // вакансії — поверх усього: біле кільце (більша світла куля) + темне ядро
    gl.disable(gl.DEPTH_TEST);
    pts(B.VP, null, nv, 2, hexA(o.cV, 0.95));
    gl.enable(gl.DEPTH_TEST);
    if (ng) { gl.depthMask(false); pts(B.GP, B.GC, ng, 1); gl.depthMask(true); }
    // ---- накладка ----
    const ctx = ovl.getContext('2d'); ctx.clearRect(0, 0, W, H);
    const proj = v => { const c = xf(MVP, v); return [(c[0] / c[3] * 0.5 + 0.5) * W, (1 - (c[1] / c[3] * 0.5 + 0.5)) * H]; };
    ctx.font = `italic ${13 * dpr}px Newsreader,Georgia,serif`; ctx.fillStyle = '#6e6e73'; ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    for (const [e, lbl] of [[Cn[1], 'x'], [Cn[3], 'y'], [Cn[4], 'z']]) { const a = proj(Cn[0]), b = proj(e); const dx = b[0] - a[0], dy = b[1] - a[1], l = Math.hypot(dx, dy) || 1; ctx.fillText(lbl, b[0] + dx / l * 14 * dpr, b[1] + dy / l * 14 * dpr); }
    // підказка — у правому верхньому куті, щоб не налазила на підписи осей біля нижніх ребер куба
    if (!window.LAB_EXPORT) {
      ctx.font = `${10.5 * dpr}px Inter,sans-serif`; ctx.textAlign = 'right'; ctx.textBaseline = 'top'; ctx.fillStyle = '#86868b';
      ctx.fillText(W / dpr > 900 ? 'перетягніть — обертання · колесо — масштаб · подвійне клацання — скинути' : 'перетягніть — обертання', W - 12 * dpr, (W / dpr > 900 ? 10 : 44) * dpr);
    }
    return { W, H, ctx, dpr };
  }
  function spin(dt) { if (cam.auto && !cam.drag) { cam.yaw += dt * 0.16; return true; } return false; }
  function reset() { cam.yaw = -0.62; cam.pitch = 0.42; cam.dist = 2.25; }
  return { init, draw, spin, reset, cam, get ok() { return ok; } };
})();

/* ============================================================
   МОДЕЛЬ 8.2 · СТАН, СЦЕНАРІЇ, КЕРУВАННЯ (3D)
   ============================================================ */
const COL = {
  A: '#0066cc', B: '#d4902a', V: '#111114', trail: '#dc2626',
  sim: '#0066cc', kaw: '#7c5fb8', th: '#1d8348', mf: '#c2410c', bw: '#7c5fb8', ref: '#86868b', np: '#0e7490', mix: '#26262b'
};
const L_MIN = 16, L_MAX = 64, L_DEF = 42;            // ребро куба: будь-яке парне від 16 до 64
const NVS = [1, 2, 4, 8, 16, 32];
const NUS = [0.1, 0.2, 0.5, 1, 2, 5, 10];
const nPace = L => Math.round(Math.min(4000, 1500 * (32 / L) ** 3));   // лише темп: стрибків на атом за 1500 кадрів на 1× (≈ 33 тис. стрибків за кадр)
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];
const ZC = 6, MINCL = 10;                           // сусідів; найменше «виділення» (атомів)
const Alloy = Alloy3;

const SCENARIOS = [
  { value: 'spin', label: 'Спінодальний розпад · c = 0.5',
    description: 'Сплав 50/50, загартований до 0.6 T_c, на кубі 42³ з вісьмома вакансіями. У 3D обидві фази лишаються суцільними й переплетеними (біконтинуальна структура): кожна пронизує весь куб. Масштаб ℓ росте, наближаючись до ℓ ∝ t¹ᐟ³. Увімкніть «розріз навпіл» або вигляд «Шар», щоб побачити будову всередині.',
    mech: 'vac', rate: 'metro', start: 'random', Tr: 0.6, c: 0.5, L: 42, nV: 8, a: 0, nu: 1 },
  { value: 'cmp', label: 'Вакансія проти прямого обміну',
    description: 'Той самий загартований сплав рахується двома способами: через вакансії і прямим обміном сусідніх A і B (Кавасакі). Рівноважні стани однакові (з точністю до впливу кількох вакансій), кінетика — ні. У вигляді «Шар» обидві моделі видно поруч в одному перерізі; порівняння — за однакової кількості стрибків на атом n.',
    mech: 'vac', rate: 'metro', start: 'random', Tr: 0.6, c: 0.5, L: 42, nV: 8, a: 0, nu: 1, cmp: true, view: 'slice' },
  { value: 'precip', label: 'Виділення в пересиченому розчині · c = 0.15',
    description: '15 % атомів A в матриці B при 0.7 T_c (бінодаль c ≈ 0.035). Утворюються тисячі дрібних виділень, далі великі ростуть за рахунок малих: за LSW R̄ ∝ t¹ᐟ³, а кількість виділень у 3D N_p ∝ t⁻¹ (у 2D було t⁻²ᐟ³). Виділенням тут вважається кластер з ≥ 10 атомів.',
    mech: 'vac', rate: 'metro', start: 'random', Tr: 0.7, c: 0.15, L: 42, nV: 8, a: 0, nu: 1 },
  { value: 'trap', label: 'Пастка для вакансій · a = +0.3',
    description: 'Зв\'язки A–A слабші за B–B; J і фазова діаграма ті самі, але утворити вакансію серед атомів A дешевше на 12a = 3.6 J (у 3D — шість сусідів). Вакансії збираються у виділеннях. У наших прогонах (64³) ефект на швидкість коалесценції помітно менший, ніж у 2D: при n = 200 кількість виділень 405 проти 458 при a = 0.',
    mech: 'vac', rate: 'metro', start: 'random', Tr: 0.7, c: 0.15, L: 42, nV: 8, a: 0.3, nu: 1 },
  { value: 'repel', label: 'Вакансії уникають виділень · a = −0.3',
    description: 'Вакансіям вигідніше в матриці B; атоми всередині виділень майже не рухаються, коалесценція йде через розчинення й осадження окремих атомів A.',
    mech: 'vac', rate: 'metro', start: 'random', Tr: 0.7, c: 0.15, L: 42, nV: 8, a: -0.3, nu: 1 },
  { value: 'bond', label: 'Частоти розірваних зв\'язків',
    description: 'Правило w = ν exp(βΣε): атом з повним набором сусідів стрибає рідко незалежно від того, куди. Рівновага та сама, що й за Метрополісом, кінетика — інша.',
    mech: 'vac', rate: 'bond', start: 'random', Tr: 0.7, c: 0.15, L: 42, nV: 8, a: 0, nu: 1 },
  { value: 'coex', label: 'Двофазна рівновага · бінодаль і сегрегація вакансій',
    description: 'Пластина фази A у фазі B з двома плоскими межами, 0.8 T_c, a = +0.2, куб 32³. Кривини меж немає, тож склад фаз далеко від меж має дорівнювати еталонній бінодалі (Монте-Карло, Талапов–Бльоте), а нормовані збагачення вакансій в оточеннях 6A і 6B відносяться як exp(12a/k_BT) — точний наслідок детального балансу. Пластина стартує з рівноважним складом фаз, але кореляції встановлюються під час прогону: для перевірок беруться лише останні 30–50 % прогону.',
    mech: 'vac', rate: 'metro', start: 'slab', Tr: 0.8, c: 0.5, L: 32, nV: 8, a: 0.2, nu: 1 },
  { value: 'mf', label: 'Де помиляється середнє поле · 1.15 T_c',
    description: 'За теорією середнього поля (Брегг–Вільямс, як у SKMF моделі 4.3) критична температура цієї самої моделі 6J ≈ 1.33 T_c, тож при 1.15 T_c сплав 50/50 мав би розпастися. Насправді флуктуації руйнують порядок: розчин стійкий, утворюються лише кластери-флуктуації, ℓ не росте. Порівняйте дві бінодалі на фазовій діаграмі.',
    mech: 'vac', rate: 'metro', start: 'random', Tr: 1.15, c: 0.5, L: 42, nV: 8, a: 0, nu: 1 },
  { value: 'custom', label: 'Власні параметри', description: 'Змінені вручну параметри. Будь-який повзунок, перемикач чи клік на фазовій діаграмі переводить модель у цей режим.' }
];

const PARAM_INFO = {
  T: { title: 'T/T_c · температура відпалу', desc: 'Температура в одиницях критичної температури простої кубічної моделі Ізінга. Точного розв\'язку в 3D немає; k_BT_c = J/K_c = 4.5115 J за високоточним Монте-Карло (K_c = 0.2216544, Талапов і Бльоте 1996; пізніші розрахунки дають ту саму величину до 7 знаків). Середнє поле дає k_BT_c = ZJ = 6J — на третину більше.', formula: 'k_BT_c=\\frac{J}{K_c}\\approx4.5115\\,J' },
  c: { title: 'c · склад сплаву', desc: 'Частка атомів A серед усіх атомів (вакансії не враховуються). Початкова конфігурація — випадковий розчин з рівно цією кількістю атомів A (загартування з нескінченної температури) або пластина фази A.' },
  L: { title: 'L · розмір ґратки', desc: 'Ребро простої кубічної ґратки L × L × L з періодичними межами — будь-яке парне від 16 (4 096 вузлів) до 64 (262 144 вузли); за замовчуванням 42 (74 088). Більший куб — довша стадія самоподібного росту, але час на один стрибок на атом росте як L³. Для L, що не є степенем двійки, структурний фактор рахується прямим ДПФ уздовж осей — результат той самий.' },
  nV: { title: 'N_V · кількість вакансій', desc: 'Вакансії не народжуються й не зникають; c_V = N_V/L³. Поки вакансії далекі одна від одної, від N_V залежить лише масштаб часу t ∝ 1/c_V.' },
  a: { title: 'a · асиметрія зв\'язків', desc: 'ε_AA = −2J(1 − a), ε_BB = −2J(1 + a), ε_AB = 0. J = (2ε_AB − ε_AA − ε_BB)/4 = 1 від a не залежить, тож у моделі без вакансій фазова діаграма та сама. Енергія утворення вакансії в чистій фазі X на простій кубічній ґратці −(Z/2)ε_XX = −3ε_XX, тож при a > 0 вакансії вигідніше серед A.', formula: 'E_f^A-E_f^B=-3(\\varepsilon_{AA}-\\varepsilon_{BB})=-12aJ' },
  nu: { title: 'ν_A/ν_B · частоти спроб', desc: 'Множник перед частотою стрибка атома A і атома B у вакансію (ν_A = 1, одиниця часу 1/ν_A). Не впливає на рівновагу, але змінює, хто рухливіший.' },
  speed: { title: 'Швидкість часу', desc: 'Скільки стрибків рахується за кадр. Розрахунок не має межі ні за часом, ні за кількістю стрибків — триває до «Паузи». На 1× рахується ≈ 33 тис. стрибків за кадр незалежно від L (для 42³ це ≈ 0.45 стрибка на атом); за кадр — не більше ~70 тис., щоб сторінка не зависала.' },
  obs_yang: { title: 'Еталонна бінодаль 3D-моделі Ізінга', desc: 'c = (1 ± m₀)/2, де m₀ — спонтанна намагніченість простої кубічної моделі Ізінга без вакансій. Точного виразу немає: для 0.74 T_c < T < T_c — апроксимація Талапова і Бльоте (1996) їхніх даних Монте-Карло; нижче — наш розрахунок кластерним алгоритмом Вольфа (L = 48; у перекритті 0.74–0.86 T_c збігається з апроксимацією в межах 2.5·10⁻⁴, при T ≤ 0.5 T_c — з низькотемпературним рядом 1 − 2u³ − 12u⁵, u = e^(−4J/k_BT)).', formula: 'm_0=t^{\\beta}\\bigl(a_0-a_1t^{\\theta}-a_2t\\bigr),\\quad t=1-K_c/K' },
  obs_bw: { title: 'Бінодаль середнього поля (Брегг–Вільямс)', desc: 'Те, що дала б для цієї самої моделі теорія середнього поля, яку використовують KMF і SKMF (модель 4.3): m = tanh(ZJm/k_BT), критична температура ZJ = 6J ≈ 1.33 T_c. Різниця з еталоном — внесок флуктуацій і кореляцій, яких середнє поле не враховує.', formula: 'm=\\tanh\\frac{ZJ\\,m}{k_BT}' },
  obs_spin: { title: 'Спінодаль середнього поля — лише орієнтир', desc: 'Межа абсолютної нестійкості однорідного розчину в наближенні Брегга–Вільямса, перемасштабована до справжнього T_c. У короткодійній моделі різкої спінодалі немає.', formula: 'c_s=\\tfrac12\\bigl(1\\pm\\sqrt{1-T/T_c}\\bigr)' },
  obs_bulk: { title: 'Виміряний склад фаз', desc: 'Частка атомів A у «глибинних» вузлах кожної фази: поле складу згладжено кубом 5×5×5, вузол глибинний, якщо в кубі 5×5×5 довкола нього згладжена мітка всюди однакова. Середнє за останні ~30 % прогону з вагою середнього часу перебування стану 1/R_tot.' },
  obs_kaw: { title: 'Прямий обмін (Кавасакі)', desc: 'Паралельний прогін із тим самим початковим станом, але атоми A і B сусідніх вузлів міняються місцями безпосередньо з імовірністю Метрополіса. Порівняння — за однакової кількості стрибків на атом n.' },
  obs_t: { title: 't — час', desc: 'Для вакансійного механізму — час кінетичного Монте-Карло в одиницях 1/ν_A; для прямого обміну — кроки Монте-Карло. Закони LSW сформульовано для t.' },
  obs_n: { title: 'n — стрибків на атом', desc: 'Повна кількість атомних переміщень на атом: спільна шкала для порівняння механізмів. Це не час: dn/dt змінюється під час розпаду.' },
  g_pd: { title: 'Фазова діаграма 3D-сплаву', desc: 'Суцільна лінія — еталонна бінодаль простої кубічної моделі Ізінга без вакансій (Монте-Карло), фіолетовий пунктир — бінодаль середнього поля для тієї самої моделі (T_c^MF = 6J), помаранчевий пунктир — спінодаль середнього поля, перемасштабована до справжнього T_c (лише орієнтир). Кільце — поточні (c, T); точки — виміряні склади фаз. Клік задає нові c і T.', formula: 'c_{\\pm}=\\tfrac12\\bigl(1\\pm m_0(T)\\bigr)' },
  g_ell: { title: 'Характерний масштаб структури', desc: 'ℓ = 2π/⟨k⟩, ⟨k⟩ — перший момент сферично усередненого структурного фактора S(k) (k ≤ π/2, 3D-ШПФ). На пізній стадії ℓ ∝ t¹ᐟ³. Пунктир — нахил 1/3.', formula: '\\ell=\\frac{2\\pi}{\\langle k\\rangle},\\quad \\langle k\\rangle=\\frac{\\sum_k k\\,S(k)}{\\sum_k S(k)}' },
  g_R: { title: 'Середній радіус і кількість виділень', desc: 'Виділення — 6-зв\'язні кластери атомів меншості з ≥ 10 атомів; R̄ = ⟨(3n/4π)^(1/3)⟩. LSW: R̄³ − R̄₀³ ∝ t; частка фази стала, тож у 3D N_p ∝ R̄⁻³ ∝ t⁻¹. Пунктири — нахили 1/3 і −1. На кубі 64³ виділення ще малі (R̄ ~ 2), тож це рання частина коалесценції.', formula: '\\bar R^3-\\bar R_0^3=K\\,t,\\qquad N_p\\propto t^{-1}\;(d=3)' },
  g_sat: { title: 'Склад матриці і пересичення', desc: 'c_m — частка атомів меншості поза кластерами з ≥ 10 атомів (наближено — склад матриці для розріджених виділень; при c ≈ ½ поділ умовний). Вище T_c — склад усього розчину. c_eq — еталонна бінодаль. За Гіббсом–Томсоном і LSW c_m − c_eq ∝ t⁻¹ᐟ³.', formula: 'c_m-c_{eq}\\propto\\frac{1}{\\bar R}\\propto t^{-1/3}' },
  g_vac: { title: 'Де проводять час вакансії', desc: 'Суцільні лінії — частка часу, яку вакансії провели в оточенні з шести атомів A, з шести B і в змішаному. Змішане оточення — не обов\'язково міжфазна межа: це може бути домішка чи звичайна флуктуація (у випадковому розчині 50/50 змішані майже всі оточення, 1 − 2·2⁻⁶ ≈ 97 %). Пунктир — частка таких оточень серед атомів. При рівноважному співіснуванні фаз відношення нормованих збагачень 6A : 6B дорівнює exp(2Za/k_BT) = exp(12a/k_BT) (у межі малих c_V).', formula: '\\frac{P(V\\,|\\,6A)/P(A\\,|\\,6A)}{P(V\\,|\\,6B)/P(B\\,|\\,6B)}=e^{12a\\,J/k_BT}' }
};

const state = {
  scen: 'spin', mech: 'vac', rate: 'metro', start: 'random', Tr: 0.6, c: 0.5, L: L_DEF, nVidx: 2, a: 0, nuIdx: 3, cmp: false,
  nMax: 1500, speedIdx: 3, endless: true,   // розрахунок без обмежень: nMax задає лише темп (стрибків на атом за кадр)
  xAxis: 't', seed: 20261008,
  playing: false, done: false, kinView: 'ell', vView: 'sat', showTrail: true, lastFrame: 0,
  latView: 'vol', volShow: 'A', volCut: false, volSol: false, zSlice: 32, lastRecWall: 0
};
const Lcur = () => state.L;
const Tabs = () => state.Tr * TC;
const nPerAtom = s => s.jumps / (s.nA + s.nB);

function makeSim(newSeed) {
  if (newSeed) state.seed = (Math.random() * 2 ** 31) | 0;
  const L = Lcur(), nuB = 1 / NUS[state.nuIdx];
  const o = { L, c: state.c, T: Tabs(), nV: NVS[state.nVidx], a: state.a, nuA: 1, nuB, mech: state.mech, rate: state.rate, seed: state.seed, init: state.start };
  const s = new Alloy().init(o);
  state.sim = s; state.done = false; state.pendRec = false; state.lag = false; state.rec = []; state.recC = []; state.vSum = new Float64Array(3);
  state.comp = (state.cmp && state.mech === 'vac') ? new Alloy().init({ ...o, mech: 'kaw', from: s.s, seed: state.seed + 1 }) : null;
  state.N0 = { A: s.nA, B: s.nB, V: s.nV };
  if ($('seedInput')) $('seedInput').value = state.seed;
  record(true); updateNotes(); redraw();
}

/* просунути модель до n* стрибків на атом (не більше бюджету) */
function advanceTo(s, nTarget, budget) {
  const NA = s.nA + s.nB, want = Math.ceil(nTarget * NA) - s.jumps;
  if (want <= 0) return true;
  if (s.mech === 'vac') { s.advanceVac(1e300, Math.min(want, budget)); return s.jumps >= nTarget * NA; }
  let att = 0; const ch = Math.max(256, s.N >> 3);
  while (s.jumps < nTarget * NA && att < budget * 6) { s.advanceKaw(ch); att += ch; }
  return s.jumps >= nTarget * NA;
}
function step(frameDt) {
  const s = state.sim, C = state.comp; if (state.done) return;
  const sp = SPEEDS[state.speedIdx], fr = Math.min(frameDt * 60, 3), n = nPerAtom(s);
  const NA = s.nA + s.nB, cap = 7e4;
  // паралельний прямий обмін: спершу він наздоганяє вакансійну модель; поки не наздогнав — вакансійна стоїть
  if (C) {
    if (!advanceTo(C, n, cap)) { state.lag = true; return; }
    state.lag = false;
    if (state.pendRec) { state.pendRec = false; record(false); }      // знімок обох моделей при однаковому n
    if (!state.endless && n >= state.nMax - 1e-9) { state.done = true; state.playing = false; updateStatusPill(); record(false); return; }
  }
  let dn = sp * state.nMax / 1500 * fr;
  if (dn * NA > cap) dn = cap / NA;
  let target = n + dn;
  if (!state.endless && target >= state.nMax) target = state.nMax;
  advanceTo(s, target, cap);
  const synced = !C || advanceTo(C, nPerAtom(s), cap);
  state.lag = !synced;
  if (!state.endless && synced && nPerAtom(s) >= state.nMax - 1e-9) { state.done = true; state.playing = false; updateStatusPill(); }
  if (synced) record(false); else state.pendRec = true;
}

/* вимірювання (дорогі — лише коли n помітно зросло) */
function measure(s) {
  const st = s.structure(), cl = s.clusters(MINCL);
  // вище T_c «матриця» — увесь розчин: склад меншості дорівнює складу сплаву
  const cm = state.Tr >= 1 ? Math.min(s.nA, s.nB) / (s.nA + s.nB) : cl.cMatrix;
  return { n: nPerAtom(s), t: s.mech === 'vac' ? s.t : s.attempts / s.N, ell: st.ell, Np: cl.count, R: cl.R, cm, minor: cl.minor };
}
function record(force) {
  const s = state.sim, n = nPerAtom(s), last = state.rec[state.rec.length - 1];
  const now = performance.now();
  if (!force && last && (!(n >= last.n * 1.015 + 0.02) || now - state.lastRecWall < (s.N > 1e5 ? 350 : 120))) return;
  state.lastRecWall = now;
  const r = measure(s);
  r.u = s.isingU(); r.E = s.energy; r.dt = last ? r.t - last.t : 0;
  // вага знімка для часового усереднення: знімки беруться після події, тож для KMC вага — середній час перебування 1/R_tot;
  // прямий обмін зупиняється після фіксованої кількості спроб (тобто в момент часу), тож вага 1
  r.w = s.mech === 'vac' ? 1 / Math.max(s.Rtot, 1e-300) : 1;
  { let nA = 0, nB = 0, nV = 0; for (let i = 0; i < s.N; i++) { const X = s.s[i]; if (X === 0) nA++; else if (X === 1) nB++; else nV++; }
    state.chk = { nA, nB, nV, Efull: s.totalEnergy(), Eacc: s.energy }; }
  const bc = s.bulkCompositions(2, 2); r.cAr = bc.cA_Arich; r.cBr = bc.cA_Brich; r.nAr = bc.nArich; r.nBr = bc.nBrich;
  if (s.mech === 'vac') {
    const e = s.envCounts(), dV = [0, 1, 2].map(k => s.vPhase[k] - state.vSum[k]);
    state.vSum.set(s.vPhase);
    r.dV = dV; r.nA4 = e.nA6; r.nB4 = e.nB6; r.nAt = e.nAt;   // (поля nA4/nB4 — оточення з Z = 6 однакових сусідів)
  }
  state.rec.push(r);
  if (state.comp) state.recC.push(measure(state.comp));
}
function loop(ts) {
  requestAnimationFrame(loop);
  const fdt = state.lastFrame ? Math.min((ts - state.lastFrame) / 1000, 0.1) : 1 / 60;
  state.lastFrame = ts;
  if (!state.sim) return;
  const vol = volOn() && $('page-sim').classList.contains('active');
  if (!state.playing) { if (vol && KVol.spin(fdt)) drawLattice(); return; }
  if (vol) KVol.spin(fdt);
  step(fdt); redraw();
}

/* ============================================================
   ПАНЕЛЬ i · ҐРАТКА (об'єм WebGL або шар z = const)
   ============================================================ */
const offLat = document.createElement('canvas');
function hexRgb(h) { const n = parseInt(h.slice(1), 16); return [(n >> 16) & 255, (n >> 8) & 255, n & 255]; }
function paintSlice(ctx, s, z, ox, oy, cell, dpr) {
  const L = s.L, base = z * L * L; offLat.width = L; offLat.height = L;
  const oc = offLat.getContext('2d'), img = oc.createImageData(L, L), d = img.data;
  const cA = hexRgb(COL.A), cB = hexRgb(COL.B), cV = hexRgb(COL.V);
  for (let q = 0; q < L * L; q++) { const X = s.s[base + q], col = X === 0 ? cA : X === 1 ? cB : cV, o = 4 * q; d[o] = col[0]; d[o + 1] = col[1]; d[o + 2] = col[2]; d[o + 3] = 255; }
  oc.putImageData(img, 0, 0);
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(offLat, ox, oy, L * cell * dpr, L * cell * dpr);
  const cw = cell * dpr;
  if (s.mech !== 'vac') return;
  if (state.showTrail && s.trail.length > 1) {      // частина шляху вакансії №1, що лежить у цьому шарі
    const tr = s.trail.slice(-1500); ctx.strokeStyle = COL.trail; ctx.lineWidth = Math.max(1 * dpr, cw * 0.32); ctx.globalAlpha = 0.75; ctx.lineJoin = 'round';
    ctx.beginPath(); let px = -9, py = -9, pin = false;
    for (const q of tr) { const x = s.X[q], y = s.Y[q], inZ = s.Z[q] === z; if (inZ && pin && Math.abs(x - px) + Math.abs(y - py) === 1) ctx.lineTo(ox + (x + 0.5) * cw, oy + (y + 0.5) * cw); else if (inZ) ctx.moveTo(ox + (x + 0.5) * cw, oy + (y + 0.5) * cw); px = x; py = y; pin = inZ; }
    ctx.stroke(); ctx.globalAlpha = 1;
  }
  for (let v = 0; v < s.nV; v++) {
    const q = s.vac[v], zz = s.Z[q], dz0 = Math.abs(zz - z), dz = Math.min(dz0, s.L - dz0); if (dz > 1) continue;
    const x = s.X[q], y = s.Y[q], cx = ox + (x + 0.5) * cw, cy = oy + (y + 0.5) * cw, r = Math.max(5 * dpr, cw * 1.3);
    ctx.globalAlpha = dz === 0 ? 1 : 0.4;          // вакансія в сусідньому шарі — блідіша
    ctx.beginPath(); ctx.arc(cx, cy, r, 0, 2 * Math.PI); ctx.lineWidth = Math.max(2 * dpr, r * 0.32); ctx.strokeStyle = COL.V; ctx.stroke();   // вакансія — порожнє кільце
    if (v === 0 && state.showTrail) { ctx.beginPath(); ctx.arc(cx, cy, r + 2.2 * dpr, 0, 2 * Math.PI); ctx.strokeStyle = COL.trail; ctx.lineWidth = 1.4 * dpr; ctx.stroke(); }
    ctx.globalAlpha = 1;
  }
}
function volOn() { return state.latView === 'vol' && KVol.ok; }
function drawLattice() {
  const vol = volOn();
  $('latCanvas').hidden = vol; $('volCanvas').hidden = !vol; $('volOverlay').hidden = !vol;
  $('volBar').hidden = !vol; $('sliceBar').hidden = vol;
  if (vol) return drawVolume();
  drawSliceView();
}
function capText(s, narrow) {
  if (window.LAB_EXPORT) return ''; // статусний рядок не йде у PNG
  const n = nPerAtom(s);
  return s.mech === 'vac'
    ? `n = ${fmtN(n, 3)} стрибків на атом · t = ${fmtT(s.t)}` + (narrow ? '' : ` · ${s.L}³, N_V = ${s.nV} (c_V = ${fmtN(s.nV / s.N, 2)})`)
    : `n = ${fmtN(n, 3)} стрибків на атом · ${fmtT(s.attempts / s.N)} кроків МК` + (narrow ? '' : ` · ${s.L}³, прямий обмін`);
}
function drawVolume() {
  const s = state.sim;
  const res = KVol.draw(s, { show: state.volShow, cut: state.volCut, hideSolute: state.volSol, cA: COL.A, cB: COL.B, cV: COL.V, bg: cssv('--surface') || '#f5f5f7', trail: s.mech === 'vac' && state.showTrail ? s.trail.slice(-1500) : null, trailCol: COL.trail });
  if (!res) return;
  const { ctx, dpr, W } = res;
  ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top'; ctx.fillStyle = cssv('--text-mute');
  if (!window.LAB_EXPORT) ctx.fillText(capText(s, W / dpr < 640), 12 * dpr, 10 * dpr);
  if (state.comp) ctx.fillText(`прямий обмін (паралельно): n = ${fmtN(nPerAtom(state.comp), 3)} — дивіться у вигляді «Шар»`, 12 * dpr, 27 * dpr);
}
function drawSliceView() {
  const s = state.sim, c = $('latCanvas'), dpr = window.devicePixelRatio || 1, two = !!state.comp, z = Math.min(state.zSlice, s.L - 1);
  const cssW = c.offsetWidth || 1000, narrow = cssW < 640, padT = two ? 40 : 26, padB = 14, gap = two ? (narrow ? 10 : 24) : 0;
  const avail = two ? (cssW - 24 - gap) / 2 : cssW - 24;
  const cell = Math.max(1, Math.min(9, avail / s.L, (two ? 520 : 560) / s.L));
  const cssH = Math.round(s.L * cell + padT + padB);
  if (Math.abs((parseFloat(c.style.height) || 0) - cssH) > 1) c.style.setProperty('height', cssH + 'px', 'important');
  resizeCanvas(c);
  const ctx = c.getContext('2d');
  ctx.fillStyle = cssv('--surface') || '#f5f5f7'; ctx.fillRect(0, 0, c.width, c.height);
  const side = s.L * cell, total = two ? 2 * side + gap : side, ox0 = Math.round((cssW - total) / 2);
  paintSlice(ctx, s, z, ox0 * dpr, padT * dpr, cell, dpr);
  if (two) paintSlice(ctx, state.comp, z, (ox0 + side + gap) * dpr, padT * dpr, cell, dpr);
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
  if (two) {
    ctx.fillStyle = cssv('--text'); ctx.font = `${11.5 * dpr}px Inter,sans-serif`;
    ctx.fillText(`через вакансії · шар z = ${z}`, ox0 * dpr, (padT - 20) * dpr);
    ctx.fillText(`прямий обмін A↔B · шар z = ${z}`, (ox0 + side + gap) * dpr, (padT - 20) * dpr);
    ctx.fillStyle = cssv('--text-mute'); ctx.font = `${10.5 * dpr}px Inter,sans-serif`;
    ctx.fillText(`n = ${fmtN(nPerAtom(s), 3)} · t = ${fmtT(s.t)}`, ox0 * dpr, (padT - 5) * dpr);
    ctx.fillText(`n = ${fmtN(nPerAtom(state.comp), 3)} · ${fmtT(state.comp.attempts / state.comp.N)} кроків МК`, (ox0 + side + gap) * dpr, (padT - 5) * dpr);
  } else if (!window.LAB_EXPORT) ctx.fillText(capText(s, narrow) + ` · шар z = ${z}`, ox0 * dpr, (padT - 6) * dpr);
}

/* ============================================================
   ПАНЕЛЬ iv · ФАЗОВА ДІАГРАМА
   ============================================================ */
let pdAxes = null;
function lastWindow(frac = 0.3) {             // записи з останніх ~30 % прогону (за n)
  const R = state.rec; if (R.length < 2) return [];
  const n1 = R[R.length - 1].n; return R.filter(r => r.n >= (1 - frac) * n1 && r.n > 0);
}
function bulkMeas() {
  const W = lastWindow(0.3).filter(r => Number.isFinite(r.cAr) && Number.isFinite(r.cBr) && r.nAr > 150 && r.nBr > 150);
  if (W.length < 3) return null;
  const ws = W.reduce((p, r) => p + r.w, 0), av = k => W.reduce((p, r) => p + r.w * r[k], 0) / ws;
  return { cAr: av('cAr'), cBr: av('cBr'), nAr: av('nAr'), nBr: av('nBr'), k: W.length };
}
function drawPD() {
  const P = beginPlot($('pdGraph')), { ctx, dpr } = P;
  setGraphInfo('pd', 'g_pd'); setTitle('pdTitle', 'фазова діаграма · T(c)');
  const A = axes(P, { xMin: 0, xMax: 1, yMin: 0, yMax: 1.5, xLabel: 'c (частка A)', yLabel: 'T / T_c', xTicks: [0, 0.2, 0.4, 0.6, 0.8, 1], yTicks: [0, 0.25, 0.5, 0.75, 1, 1.25, 1.5] });
  pdAxes = A;
  clip(P, A);
  const Ts = []; for (let i = 0; i <= 240; i++) Ts.push(0.02 + (TC - 0.02) * (1 - (1 - i / 240) ** 2));
  const left = Ts.map(T => binodal(T)[0]), right = Ts.map(T => binodal(T)[1]);
  // двофазна область
  ctx.fillStyle = 'rgba(0,102,204,0.07)'; ctx.beginPath();
  Ts.forEach((T, i) => { const x = A.X(left[i]), y = A.Y(T / TC); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); });
  for (let i = Ts.length - 1; i >= 0; i--) ctx.lineTo(A.X(right[i]), A.Y(Ts[i] / TC));
  ctx.closePath(); ctx.fill();
  hline(ctx, A, 1, COL.ref, [2 * dpr, 3 * dpr], 0.6);
  // бінодаль середнього поля (Брегг–Вільямс): m = tanh(Z m / T), T_c^MF = Z J
  const bwm = T => { if (T >= ZC) return 0; let m = 1; for (let k = 0; k < 200; k++) m = Math.tanh(ZC * m / T); return m; };
  const Tb = []; for (let i = 0; i <= 160; i++) Tb.push(0.3 * TC + (ZC - 0.3 * TC) * (1 - (1 - i / 160) ** 2));
  const bl = Tb.map(T => (1 - bwm(T)) / 2), br = Tb.map(T => (1 + bwm(T)) / 2);
  line(ctx, bl.concat(br.slice().reverse()), Tb.concat(Tb.slice().reverse()).map(T => T / TC), A.X, A.Y, COL.bw, 1.4 * dpr, [3 * dpr, 3 * dpr]);
  const sp = []; for (let i = 0; i <= 120; i++) { const tr = 0.3 + 0.7 * i / 120; sp.push([tr, spinodalMF(tr * TC)]); }
  line(ctx, sp.map(q => q[1][0]), sp.map(q => q[0]), A.X, A.Y, COL.mf, 1.3 * dpr, [5 * dpr, 4 * dpr]);
  line(ctx, sp.map(q => q[1][1]), sp.map(q => q[0]), A.X, A.Y, COL.mf, 1.3 * dpr, [5 * dpr, 4 * dpr]);
  line(ctx, left.concat(right.slice().reverse()), Ts.concat(Ts.slice().reverse()).map(T => T / TC), A.X, A.Y, COL.th, 2 * dpr);
  // виміряні склади
  const bm = bulkMeas();
  if (bm && state.Tr < 1) { dot(ctx, A.X(bm.cBr), A.Y(state.Tr), 4.5 * dpr, COL.B, '#fff', 1.4 * dpr); dot(ctx, A.X(bm.cAr), A.Y(state.Tr), 4.5 * dpr, COL.A, '#fff', 1.4 * dpr); }
  // поточна точка
  dot(ctx, A.X(state.c), A.Y(state.Tr), 6 * dpr, null, cssv('--text'), 2 * dpr);
  ctx.restore();
  const [b1, b2] = binodal(Tabs());
  noteWrap(P, A, state.Tr < 1 ? `T = ${fmtN(state.Tr, 3)} T_c: бінодаль c = ${fmtN(b1, 3)} і ${fmtN(b2, 3)}` + (bm ? ` · виміряно ${fmtN(bm.cBr, 3)} і ${fmtN(bm.cAr, 3)}` : '') + ' · клік — нові c і T' : (state.Tr < ZC / TC ? `T > T_c: розчин стійкий за будь-якого складу, хоча середнє поле (T_c^MF = 6J = ${fmtN(ZC / TC, 3)} T_c) передбачило б розпад` : 'T > T_c: розчин стійкий за будь-якого складу') + ' · клік — нові c і T');
  setHTML('pdLegend', legendHTML([
    { color: COL.th, text: 'бінодаль 3D Ізінга (Монте-Карло)', info: 'obs_yang' }, { color: COL.bw, dash: 'dashed', text: 'бінодаль середнього поля', info: 'obs_bw' }, { color: COL.mf, dash: 'dashed', text: 'спінодаль, середнє поле', info: 'obs_spin' },
    { color: COL.A, dot: true, text: 'склад фаз — виміряно', info: 'obs_bulk' }, { color: cssv('--text'), text: '○ поточні c, T' }]));
}

/* ============================================================
   ПАНЕЛЬ v · КІНЕТИКА
   ============================================================ */
function effExp(R, key, xk = xKey()) {          // ефективний показник d ln y / d ln x за останнє подвоєння x (x = t або n)
  const G = R.filter(r => r[key] > 0 && r[xk] > 0); if (G.length < 4) return NaN;
  const b = G[G.length - 1]; let a = null; for (const r of G) if (r[xk] <= b[xk] / 2) a = r;
  if (!a || !(b[xk] > a[xk] * 1.5)) return NaN;
  return Math.log(b[key] / a[key]) / Math.log(b[xk] / a[xk]);
}
function xKey() { return state.xAxis === 't' ? 't' : 'n'; }
function xLab() { return state.xAxis === 't' ? (state.mech === 'vac' ? 't, одиниці 1/ν_A' : 't, кроки МК') : 'n, стрибків на атом'; }
function xRange(R) {                          // межі осі x: від n ≈ 0.5 до прогнозованого кінця прогону
  if (state.xAxis === 'n') return [0.5, nAxis()];
  const G = R.filter(r => r.n >= 0.5 && r.t > 0); if (!G.length) return [1, 10];
  const a = G[0].t, b = G[G.length - 1], end = b.t * nAxis() / Math.max(b.n, 1e-9);
  return [a, Math.max(end, a * 10)];
}
function nAxis() { const n = nPerAtom(state.sim); return Math.max(n * 1.3, 4); }
function logTicks(lo, hi) { const out = []; for (let k = Math.floor(Math.log10(lo)); k <= Math.ceil(Math.log10(hi)); k++) for (const m of [1, 2, 5]) { const v = m * 10 ** k; if (v >= lo * 0.999 && v <= hi * 1.001) out.push(v); } return out.length >= 2 ? out : undefined; }
function guide(ctx, A, x0, y0, x1, slope, color, dpr) {
  line(ctx, [x0, x1], [y0, y0 * (x1 / x0) ** slope], A.X, A.Y, color, 1.2 * dpr, [3 * dpr, 4 * dpr]);
}
function drawKin() {
  const P = beginPlot($('kinGraph')), { ctx, dpr } = P, xk = xKey(), tAx = xk === 't';
  const R = state.rec.filter(r => r.n >= 0.5 && r[xk] > 0), C = tAx ? [] : state.recC.filter(r => r.n >= 0.5);
  const [xMin, xMax] = xRange(state.rec), X = r => r[xk], xs = q => q.map(X), sym = tAx ? 't' : 'n';
  const cmpNote = state.comp && tAx ? ' · прямий обмін — лише на осі n: його час у кроках МК, не в 1/ν_A' : '';
  if (state.kinView === 'ell') {
    setGraphInfo('kin', 'g_ell'); setTitle('kinTitle', `масштаб структури · ℓ(${sym})`);
    const vals = R.concat(C).map(r => r.ell).filter(v => v > 0);
    const yMin = Math.max(1, Math.min(2, ...vals) * 0.8), yMax = Math.max(10, ...vals) * 1.6;
    const A = axes(P, { xMin, xMax, yMin, yMax, logX: true, logY: true, xLabel: xLab(), yLabel: 'ℓ (вузли)', yTicks: logTicks(yMin, yMax) });
    clip(P, A);
    if (R.length > 2) { const b = R[R.length - 1]; guide(ctx, A, X(b) / 30, b.ell * 30 ** (-1 / 3) * 0.75, X(b) * 3, 1 / 3, COL.ref, dpr); }
    if (C.length) line(ctx, xs(C), C.map(r => r.ell), A.X, A.Y, COL.kaw, 2 * dpr);
    line(ctx, xs(R), R.map(r => r.ell), A.X, A.Y, COL.sim, 2 * dpr);
    for (const r of R) dot(ctx, A.X(X(r)), A.Y(r.ell), 1.8 * dpr, 'rgba(0,102,204,0.8)');
    ctx.restore();
    const a1 = effExp(R, 'ell'), a2 = effExp(C, 'ell');
    noteWrap(P, A, `пунктир — нахил 1/3 · ефективний показник d ln ℓ / d ln ${sym} за останнє подвоєння ${sym}: ${fmtN(a1, 2)}` + (C.length ? ` (прямий обмін ${fmtN(a2, 2)})` : '') + cmpNote);
    setHTML('kinLegend', legendHTML([{ color: COL.sim, text: state.mech === 'vac' ? 'через вакансії' : 'прямий обмін' }].concat(C.length ? [{ color: COL.kaw, text: 'прямий обмін (паралельно)', info: 'obs_kaw' }] : []).concat([{ color: COL.ref, dash: 'dotted', text: `нахил 1/3 (LSW: ℓ ∝ t<sup>1/3</sup>)` }, { color: COL.ref, text: tAx ? 'вісь t' : 'вісь n', info: tAx ? 'obs_t' : 'obs_n' }])));
    return;
  }
  setGraphInfo('kin', 'g_R'); setTitle('kinTitle', `виділення · R̄(${sym}), N<sub>p</sub>(${sym})`);
  const vals = R.concat(C).flatMap(r => [r.R, r.Np]).filter(v => v > 0);
  const yMax = Math.max(20, ...vals) * 1.8;
  const A = axes(P, { xMin, xMax, yMin: 0.8, yMax, logX: true, logY: true, xLabel: xLab(), yLabel: 'R̄ (вузли) · N_p', yTicks: logTicks(0.8, yMax) });
  clip(P, A);
  const Rp = R.filter(r => r.R > 0), Np = R.filter(r => r.Np > 0);
  if (Rp.length > 2) { const b = Rp[Rp.length - 1]; guide(ctx, A, X(b) / 30, b.R * 30 ** (-1 / 3) * 0.8, X(b) * 3, 1 / 3, COL.ref, dpr); }
  if (Np.length > 2) { const b = Np[Np.length - 1]; guide(ctx, A, X(b) / 30, b.Np * 30 * 1.3, X(b) * 3, -1, COL.ref, dpr); }
  if (C.length) { line(ctx, xs(C), C.map(r => r.R || NaN), A.X, A.Y, COL.kaw, 1.8 * dpr); line(ctx, xs(C), C.map(r => r.Np || NaN), A.X, A.Y, COL.kaw, 1.6 * dpr, [5 * dpr, 3 * dpr]); }
  line(ctx, xs(R), R.map(r => r.R || NaN), A.X, A.Y, COL.sim, 2 * dpr);
  line(ctx, xs(R), R.map(r => r.Np || NaN), A.X, A.Y, COL.np, 2 * dpr, [5 * dpr, 3 * dpr]);
  ctx.restore();
  const last = R[R.length - 1];
  noteWrap(P, A, (last && last.Np <= 2 && state.c > 0.25 && state.c < 0.75 ? 'при c ≈ ½ фази переплетені: «виділень» мало, дивіться ℓ · ' : '') + `пунктири — нахили 1/3 і −1 · показник за ${sym}: R̄ ${fmtN(effExp(R, 'R'), 2)}, N_p ${fmtN(effExp(R, 'Np'), 2)}` + cmpNote);
  setHTML('kinLegend', legendHTML([{ color: COL.sim, text: 'R̄ — середній радіус' }, { color: COL.np, dash: 'dashed', text: 'N<sub>p</sub> — кількість виділень' }]
    .concat(C.length ? [{ color: COL.kaw, text: 'прямий обмін', info: 'obs_kaw' }] : []).concat([{ color: COL.ref, dash: 'dotted', text: 'LSW: R̄ ∝ t<sup>1/3</sup>, N<sub>p</sub> ∝ t<sup>−1</sup>', info: 'g_R' }])));
}

/* ============================================================
   ПАНЕЛЬ vi · СКЛАД МАТРИЦІ, ВАКАНСІЇ
   ============================================================ */
function vacBins() {                            // частки часу вакансії й частки оточень у логарифмічних бінах за n
  const R = state.rec.filter(r => r.dV && r.dt > 0), out = []; let cur = null;
  for (const r of R) {
    if (!cur || r.n > cur.n0 * 1.3 + 1) { if (cur) out.push(cur); cur = { n0: r.n, t0: r.t, dV: [0, 0, 0], wA: 0, wB: 0, w: 0, n: r.n, t: r.t }; }
    for (let k = 0; k < 3; k++) cur.dV[k] += r.dV[k];
    cur.wA += r.nA4 / r.nAt * r.dt; cur.wB += r.nB4 / r.nAt * r.dt; cur.w += r.dt; cur.n = r.n; cur.t = r.t;
  }
  if (cur) out.push(cur);
  return out.map(b => { const T = b.dV[0] + b.dV[1] + b.dV[2]; return { n: Math.sqrt(b.n0 * b.n), t: Math.sqrt(b.t0 * b.t), fA: b.dV[0] / T, fB: b.dV[1] / T, fM: b.dV[2] / T, sA: b.wA / b.w, sB: b.wB / b.w }; });
}
function partition() {                          // відношення збагачень за останню половину прогону ± блокова похибка
  const W = lastWindow(0.5).filter(r => r.dV && r.dt > 0); if (W.length < 6) return null;
  const est = Q => { let v0 = 0, v1 = 0, wA = 0, wB = 0; for (const r of Q) { v0 += r.dV[0]; v1 += r.dV[1]; wA += r.nA4 * r.dt; wB += r.nB4 * r.dt; } return v0 > 0 && v1 > 0 && wA > 0 && wB > 0 ? (v0 / v1) / (wA / wB) : NaN; };
  const all = est(W), nb = 5, bl = [];
  for (let b = 0; b < nb; b++) { const q = est(W.slice(Math.floor(b * W.length / nb), Math.floor((b + 1) * W.length / nb))); if (Number.isFinite(q)) bl.push(Math.log(q)); }
  if (!Number.isFinite(all) || bl.length < 3) return null;
  const m = bl.reduce((a, b) => a + b, 0) / bl.length, sd = Math.sqrt(bl.reduce((a, b) => a + (b - m) ** 2, 0) / (bl.length - 1) / bl.length);
  return { r: all, sdLog: sd, k: W.length };
}
function drawV() {
  const s = state.sim, P = beginPlot($('vGraph')), { ctx, dpr } = P, xk = xKey(), tAx = xk === 't', sym = tAx ? 't' : 'n';
  const vac = s.mech === 'vac';
  $('vToggle').querySelector('[data-v="vac"]').disabled = !vac;
  const view = vac ? state.vView : 'sat';
  const [xMin, xMax] = xRange(state.rec), X = r => r[xk];
  if (view === 'sat') {
    setGraphInfo('v', 'g_sat'); setTitle('vTitle', `склад матриці · c<sub>m</sub>(${sym})`);
    const hot = state.Tr >= 1, ceq = hot ? NaN : Math.min(...binodal(Tabs()).map(x => Math.min(x, 1 - x)));
    const R = state.rec.filter(r => r.n >= 0.5 && r.cm > 0 && X(r) > 0), C = tAx ? [] : state.recC.filter(r => r.n >= 0.5 && r.cm > 0);
    const vals = R.concat(C).map(r => r.cm).concat(hot ? [] : [ceq]);
    const A = axes(P, { xMin, xMax, yMin: Math.max(1e-4, Math.min(...vals) * 0.5), yMax: Math.max(0.02, ...vals) * 2, logX: true, logY: true, xLabel: xLab(), yLabel: 'c_m' });
    clip(P, A);
    if (!hot) hline(ctx, A, ceq, COL.th, [6 * dpr, 4 * dpr], 0.9);
    if (C.length) line(ctx, C.map(X), C.map(r => r.cm), A.X, A.Y, COL.kaw, 1.8 * dpr);
    line(ctx, R.map(X), R.map(r => r.cm), A.X, A.Y, COL.sim, 2 * dpr);
    ctx.restore();
    noteWrap(P, A, hot ? 'вище T_c розчин однорідний: показано склад усього сплаву (частку меншості)'
      : `c_m — частка атомів меншості поза кластерами з ≥ 10 атомів · c_eq = ${fmtN(ceq, 3)} — еталонна бінодаль при ${fmtN(state.Tr, 3)} T_c · за LSW c_m − c_eq ∝ t⁻¹ᐟ³`
        + (state.c > 0.3 && state.c < 0.7 ? ' · при c ≈ ½ поділ на «матрицю» й «виділення» умовний — фази переплетені' : ''));
    setHTML('vLegend', legendHTML([{ color: COL.sim, text: hot ? 'склад розчину' : 'c<sub>m</sub> — меншість поза кластерами ≥ 10 атомів' }].concat(C.length ? [{ color: COL.kaw, text: 'прямий обмін', info: 'obs_kaw' }] : []).concat(hot ? [] : [{ color: COL.th, dash: 'dashed', text: 'c<sub>eq</sub>, еталонна бінодаль', info: 'g_sat' }])));
    return;
  }
  setGraphInfo('v', 'g_vac'); setTitle('vTitle', `де проводять час вакансії · P(оточення)`);
  const B = vacBins().filter(b => b[xk] > 0);
  const A = axes(P, { xMin, xMax, yMin: 0, yMax: 1.12, logX: true, xLabel: xLab(), yLabel: 'частка часу', yTicks: [0, 0.25, 0.5, 0.75, 1] });
  clip(P, A);
  const xs = B.map(b => b[xk]);
  line(ctx, xs, B.map(b => b.sA), A.X, A.Y, COL.A, 1.3 * dpr, [4 * dpr, 3 * dpr]);
  line(ctx, xs, B.map(b => b.sB), A.X, A.Y, COL.B, 1.3 * dpr, [4 * dpr, 3 * dpr]);
  line(ctx, xs, B.map(b => 1 - b.sA - b.sB), A.X, A.Y, COL.mix, 1.3 * dpr, [4 * dpr, 3 * dpr]);
  line(ctx, xs, B.map(b => b.fA), A.X, A.Y, COL.A, 2.2 * dpr);
  line(ctx, xs, B.map(b => b.fB), A.X, A.Y, COL.B, 2.2 * dpr);
  line(ctx, xs, B.map(b => b.fM), A.X, A.Y, COL.mix, 2.2 * dpr);
  ctx.restore();
  const pt = partition();
  noteWrap(P, A, `відношення нормованих збагачень 6A : 6B = ${pt ? fmtN(pt.r, 3) : '—'} · у рівновазі фаз exp(12a/k_BT) = ${fmtN(Math.exp(12 * state.a / Tabs()), 3)}`);
  setHTML('vLegend', legendHTML([
    { color: COL.A, text: 'вакансія серед 6 атомів A' }, { color: COL.B, text: '… серед 6 атомів B' }, { color: COL.mix, text: '… у змішаному оточенні (межа, домішка або флуктуація)' },
    { color: COL.ref, dash: 'dashed', text: 'частка таких оточень серед атомів', info: 'g_vac' }]));
}

/* ============================================================
   СПОСТЕРЕЖЕННЯ І ПЕРЕВІРКИ
   ============================================================ */
function updateStats() {
  const s = state.sim, r = state.rec[state.rec.length - 1], html = [];
  const vac = s.mech === 'vac';
  html.push(stat('n', 'стрибків на атом', fmtN(nPerAtom(s), 4), 'exact'));
  html.push(stat(vac ? 't' : 't<sub>МК</sub>', vac ? 'час, одиниці 1/ν<sub>A</sub>' : 'кроків Монте-Карло', fmtT(vac ? s.t : s.attempts / s.N)));
  html.push(stat('ℓ', 'масштаб структури, вузли', fmtN(r.ell, 3)));
  html.push(stat('N<sub>p</sub>', 'виділень (≥ 10 атомів)', String(r.Np)));
  html.push(stat('R̄', 'середній радіус виділення', state.c > 0.3 && state.c < 0.7 && r.Np <= 3 ? '— (фази суцільні)' : r.Np ? fmtN(r.R, 3) : '—'));
  const ceq = state.Tr < 1 ? Math.min(...binodal(Tabs()).map(x => Math.min(x, 1 - x))) : NaN;
  html.push(stat('c<sub>m</sub>', 'склад матриці (меншість)', fmtN(r.cm, 3)));
  html.push(stat('c<sub>eq</sub>', 'еталонна бінодаль', Number.isFinite(ceq) ? fmtN(ceq, 3) : '— (T > T<sub>c</sub>)'));
  html.push(stat('u', 'енергія Ізінга на вузол, J', fmtN(r.u, 4)));
  if (vac) {
    const T = s.vPhase[0] + s.vPhase[1] + s.vPhase[2];
    html.push(stat('V: 6A · 6B · змішане', 'частки часу вакансій', T > 0 ? `${fmtN(s.vPhase[0] / T, 2)} · ${fmtN(s.vPhase[1] / T, 2)} · ${fmtN(s.vPhase[2] / T, 2)}` : '—'));
    html.push(stat('c<sub>V</sub>', 'частка вакансій', fmtN(s.nV / s.N, 3)));
  }
  setHTML('statGrid', html.join(''));
}
function updateChecks() {
  const s = state.sim, rows = [];
  const add = (q, meas, th, z, note) => rows.push({ q, meas, th, z, note });
  if (!(nPerAtom(s) > 0)) { setHTML('checkBody', '<tr><td colspan="4" class="muted">натисніть «Старт»</td></tr>'); setHTML('checkCaption', ''); return; }
  const { nA, nB, nV, Efull: Ef, Eacc } = state.chk;      // пораховано під час останнього запису, а не щокадру
  const ok = nA === state.N0.A && nB === state.N0.B && nV === state.N0.V;
  add('N<sub>A</sub>, N<sub>B</sub>, N<sub>V</sub>', `${nA}, ${nB}, ${nV}`, `${state.N0.A}, ${state.N0.B}, ${state.N0.V}`, ok ? 0 : 9, 'стрибки лише переставляють атоми й вакансії: склад зберігається точно');
  const dE = Math.abs(Ef - Eacc);
  add('E: накопичена / повна', `${fmtN(Eacc, 7)}`, `${fmtN(Ef, 7)}`, dE < 1e-6 * Math.max(1, Math.abs(Ef)) ? 0 : 9, 'енергія, що накопичується зі стрибків (ΔE кожного), збігається з перерахованою з нуля — локальні ΔE пораховано правильно');
  const slab = state.start === 'slab', bm = bulkMeas();
  if (state.Tr < 1) {
    const [b1, b2] = binodal(Tabs());
    if (bm) {
      const sA = Math.sqrt(b1 * (1 - b1) / bm.nAr) * 3 + 0.002 + (state.Tr > 0.78 ? 0.008 : 0), sB = Math.sqrt(b1 * (1 - b1) / bm.nBr) * 3 + 0.002 + (state.Tr > 0.78 ? 0.008 : 0);
      const z = Math.max(Math.abs(bm.cAr - b2) / sA, Math.abs(bm.cBr - b1) / sB);
      add('склад фаз далеко від меж', `${fmtN(bm.cBr, 3)} · ${fmtN(bm.cAr, 3)}`, `${fmtN(b1, 3)} · ${fmtN(b2, 3)} (МК)`, slab ? z : NaN,
        slab ? 'плоскі межі без кривини: фази в рівновазі, склад має дорівнювати еталонній бінодалі (Монте-Карло моделі без вакансій, її власна похибка ~10⁻⁴); допуск — біноміальний шум (з запасом на кореляції) і похибка визначення «глибинних» вузлів' + (state.Tr > 0.78 ? '; ближче до T_c межі широкі, а «глибинних» вузлів на 32³ мало, тож допуск більший' : '') + '; середнє за останні 30 % прогону з вагою часу перебування; еталон — бінодаль моделі без вакансій, справедлива в межі малих c<sub>V</sub>'
          : 'для порівняння: поки триває коалесценція, кривина меж (Гіббс–Томсон) і незавершений розпад зсувають склади від бінодалі; перевірка — сценарій «Двофазна рівновага»');
    }
  }
  if (s.mech === 'vac') {
    const pt = partition(), th = Math.exp(12 * state.a / Tabs());
    if (pt) {
      const z = Math.abs(Math.log(pt.r / th)) / (2 * pt.sdLog + 0.04);
      add('нормовані збагачення вакансій, 6A : 6B', fmtN(pt.r, 3), `${fmtN(th, 3)} = e<sup>12a/k<sub>B</sub>T</sup>`, slab ? z : NaN,
        '[час вакансії в оточенні 6A / в оточенні 6B] : [кількість атомів A з 6 сусідами A / атомів B з 6 сусідами B] · ' + (slab ? 'у рівновазі фаз (μ<sub>A</sub> − μ<sub>B</sub> = 12a) — наслідок детального балансу в межі малих c<sub>V</sub>; не те саме, що відношення повних концентрацій вакансій у фазах (там є ще межі й домішки); допуск — блокова похибка за останню половину прогону, блоки можуть бути скорельовані' : 'під час розпаду μ<sub>A</sub> − μ<sub>B</sub> ≠ 12a, тож лише для порівняння'));
    }
  }
  const R = state.rec, a1 = effExp(R, 'ell', 't'), a2 = effExp(R, 'ell', 'n');
  if (state.Tr < 1 && Number.isFinite(a1) && state.start !== 'slab') add('показник росту ℓ ∝ t<sup>α</sup>', `${fmtN(a1, 3)} (за n: ${fmtN(a2, 3)})`, '→ 1/3 (LSW, Хьюз)', NaN, 'за останнє подвоєння часу; асимптотика наближається повільно, а на скінченній ґратці ріст зупиняється, коли ℓ ~ L/4. Показники за t і за n різняться, бо частота стрибків змінюється під час розпаду');
  // (точної енергії для 3D немає — порівняння з теорією вище T_c не подається)
  if (state.comp) {
    const C = state.recC[state.recC.length - 1], r = R[R.length - 1];
    add('ℓ: вакансії / прямий обмін', `${fmtN(r.ell, 3)} / ${fmtN(C.ell, 3)}`, '—', NaN, `виміряно при n = ${fmtN(r.n, 4)} і ${fmtN(C.n, 4)} (вакансійна модель чекає, доки прямий обмін її наздожене); склад відрізняється лише на ${state.N0.V} атомів (вакансії в прямому обміні замінено атомами); рівноважні стани однакові, відрізняється кінетика`);
  }
  setHTML('checkBody', rows.map(q => `<tr><td>${q.q}</td><td style="${zcls(q.z)}">${q.meas}</td><td>${q.th}</td><td class="muted">${q.note}</td></tr>`).join(''));
  setHTML('checkCaption', 'Колір — орієнтовний індикатор, а не строгий статистичний тест: відхилення ділиться на наближену оцінку розкиду (зелений &lt; 2σ, жовтий &lt; 3.5σ, червоний більше); сірий — величина для порівняння, без оцінки (теорія тут або асимптотична, або справедлива лише в рівновазі). Перевірки рівноваги не доводять її строго: кореляції враховано наближено, період встановлення лише відкидається (перші 50–70 % прогону). Одиниці: J = 1, k<sub>B</sub> = 1, a = 1 (стала ґратки), час — 1/ν<sub>A</sub>.');
}
function updateProgress() {
  const s = state.sim, n = nPerAtom(s), vac = s.mech === 'vac';
  const lag = state.comp && state.lag ? ` · <b>прямий обмін наздоганяє</b>: n = ${fmtN(nPerAtom(state.comp), 4)}` : '';
  setHTML('progressLine', `n = <b>${fmtN(n, 4)}</b> стрибків на атом · ${vac ? `t = ${fmtT(s.t)}` : `${fmtT(s.attempts / s.N)} кроків МК`} · ${fmtN(s.jumps, 3)} стрибків` + (state.comp ? ` (+ ${fmtN(state.comp.jumps, 3)} у прямому обміні)` : '') + ' · без обмежень — до «Паузи»' + lag);
}
function updateNotes() {
  const p = SCENARIOS.find(q => q.value === state.scen);
  const [b1, b2] = binodal(Tabs()), sp = spinodalMF(Tabs());
  const where = state.Tr >= 1 ? 'вище T_c — однорідний розчин стійкий'
    : (state.c > b1 && state.c < b2) ? ((state.c > sp[0] && state.c < sp[1]) ? 'усередині двофазної області; за орієнтиром середнього поля — всередині спінодалі, тож очікується спінодальний розпад' : 'усередині двофазної області; за орієнтиром середнього поля — між бінодаллю і спінодаллю, тож очікується розпад через зародження')
      : 'поза бінодаллю — однорідний розчин стійкий';
  setHTML('modeNote', p.description + `<br><span style="color:var(--text)">Точка (c = ${fmtN(state.c, 2)}, T = ${fmtN(state.Tr, 2)} T_c): ${where}.</span>`);
  const lg = [`<span><span class="sw" style="background:${COL.A}"></span>A</span>`, `<span><span class="sw" style="background:${COL.B}"></span>B</span>`];
  if (state.mech === 'vac') lg.push(`<span><span class="sw" style="background:transparent;border:2.5px solid ${COL.V};box-sizing:border-box"></span>вакансія</span>`);
  if (state.mech === 'vac' && state.showTrail) lg.push(`<span><span class="sw" style="background:${COL.trail};border-radius:2px;height:3px;width:14px"></span>шлях вакансії №1</span>`);
  setHTML('latLegend', lg.join(''));
  $('latTitle').textContent = state.comp ? 'два механізми, той самий початок' : state.mech === 'vac' ? 'сплав A–B з вакансіями' : 'сплав A–B, прямий обмін';
  $('latSub').textContent = '· проста кубічна ' + Lcur() + '³, періодичні межі';
  $('trailBox').style.display = state.mech === 'vac' ? '' : 'none';
}
function redraw() { if (!state.sim) return; drawLattice(); drawPD(); drawKin(); drawV(); updateStats(); updateChecks(); updateProgress(); attachLegendTips(); }

/* ============================================================
   КЕРУВАННЯ
   ============================================================ */
function syncControls() {
  const tg = (id, key, v) => document.querySelectorAll(`#${id} button`).forEach(b => b.classList.toggle('active', b.dataset[key] === v));
  tg('mechToggle', 'm', state.mech); tg('rateToggle', 'r', state.rate); tg('startToggle', 's', state.start);
  tg('kinToggle', 'v', state.kinView); tg('axisToggle', 'x', state.xAxis); tg('latView', 'v', state.latView); tg('volShow', 'v', state.volShow);
  $('volCut').checked = state.volCut; $('volSol').checked = state.volSol; $('volSol').disabled = state.volShow === 'both' || state.volShow === 'vac'; $('z_slider').max = Lcur() - 1; state.zSlice = Math.min(state.zSlice, Lcur() - 1); $('z_slider').value = state.zSlice; $('sliceNote').textContent = `z = ${state.zSlice} з ${Lcur()}`;
  $('volNote').textContent = state.volCut ? 'показано половину куба (x < L/2): видно переріз через середину зразка' : { both: 'усі атоми суцільні — грані куба є перерізами структури', A: 'суцільні атоми A, B приховані', B: 'суцільні атоми B, A приховані', vac: 'атоми ледь видні — видно вакансії (кільця) та шлях вакансії №1' }[state.volShow]; tg('vToggle', 'v', state.mech === 'vac' ? state.vView : 'sat');
  $('T_slider').value = state.Tr; $('T_val').textContent = state.Tr.toFixed(2);
  $('c_slider').value = state.c; $('c_val').textContent = state.c.toFixed(2);
  $('L_slider').value = state.L; $('L_val').textContent = `${state.L} (${(state.L ** 3).toLocaleString('uk-UA')} вузлів)`;
  $('nV_slider').value = state.nVidx; $('nV_val').textContent = NVS[state.nVidx];
  $('a_slider').value = state.a; $('a_val').textContent = (state.a > 0 ? '+' : '') + fmtN(state.a, 2);
  $('nu_slider').value = state.nuIdx; $('nu_val').textContent = NUS[state.nuIdx];
  $('speed_slider').value = state.speedIdx; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×';
  $('cmpBox').checked = state.cmp;
  const vac = state.mech === 'vac';
  for (const id of ['blk_nV', 'blk_a', 'blk_nu', 'rateGroup', 'cmpRow']) $(id).style.opacity = vac ? 1 : 0.4;
  for (const id of ['nV_slider', 'a_slider', 'nu_slider', 'cmpBox']) $(id).disabled = !vac;
  document.querySelectorAll('#rateToggle button').forEach(b => b.disabled = !vac);
}
function defaultNmax() { const p = SCENARIOS.find(q => q.value === state.scen); return (p && p.nMax && state.scen !== 'custom') ? p.nMax : (state.cmp ? Math.round(nPace(Lcur()) * 0.55) : nPace(Lcur())); }
function toCustom() { if (state.scen !== 'custom') { state.scen = 'custom'; scenDD.setValue('custom'); } state.nMax = defaultNmax(); }
let scenDD;
function applyScenario(v) {
  const p = SCENARIOS.find(q => q.value === v);
  state.scen = v; scenDD && scenDD.setValue(v);
  if (p.mech) {
    Object.assign(state, { mech: p.mech, rate: p.rate, start: p.start, Tr: p.Tr, c: p.c, L: p.L, nVidx: NVS.indexOf(p.nV), a: p.a, nuIdx: NUS.indexOf(p.nu), cmp: !!p.cmp });
    state.kinView = p.c < 0.3 || p.c > 0.7 ? 'R' : 'ell'; state.xAxis = p.cmp ? 'n' : 't';   // паралельний прямий обмін видно лише на осі n state.latView = p.view || 'vol'; { const mid = p.c > 0.3 && p.c < 0.7; state.volShow = mid ? 'both' : (p.c <= 0.5 ? 'A' : 'B'); state.volCut = false; state.volSol = !mid; } state.zSlice = Math.floor(p.L / 2);
    state.vView = p.start === 'slab' || Math.abs(p.a) > 0 ? 'vac' : 'sat';
    state.nMax = defaultNmax();
  }
  state.playing = false; updateStatusPill();
  syncControls(); makeSim(false);
}
function restart() { state.playing = false; updateStatusPill(); syncControls(); makeSim(false); }
function download(href, name) { const a = document.createElement('a'); a.download = name; a.href = href; a.click(); }
function exportCSV() {
  const s = state.sim;
  const head = [`# Модель 8.2 (розпад сплаву через вакансії, 3D, проста кубічна): механізм=${s.mech}, частоти=${s.rate}, старт=${state.start}, L=${s.L}, c=${state.c}, T/Tc=${state.Tr}, T=${fmtN(Tabs(), 6)}, NV=${s.nV}, a=${state.a}, nuA=1, nuB=${fmtN(1 / NUS[state.nuIdx], 4)}`,
    `# seed=${state.seed}, алгоритм: вакансії — KMC без відмов (BKL/Ґіллеспі) + sfc32; прямий обмін — Кавасакі, Метрополіс; версія 8.2-r1`,
    '# n — стрибків на атом; t — час (1/nu_A) або кроки МК; ell = 2pi/<k>; Np, R — кластери меншості >= 10 атомів; cm — склад матриці; cA_* — склад фаз у глибинних вузлах; fV_* — частки часу вакансій в оточенні 6A/6B/змішаному за інтервал' + (state.comp ? '; *_kaw — паралельний прямий обмін' : '')];
  const cols = ['n', 't', 'ell', 'Np', 'R', 'cm', 'u', 'cA_Brich', 'cA_Arich', 'fV_6A', 'fV_6B', 'fV_mix', 'site_6A', 'site_6B'].concat(state.comp ? ['n_kaw', 'ell_kaw', 'Np_kaw', 'R_kaw', 'cm_kaw'] : []);
  const rows = state.rec.map((r, i) => {
    const T = r.dV ? r.dV[0] + r.dV[1] + r.dV[2] : 0, f = k => T > 0 ? r.dV[k] / T : '';
    const base = [r.n, r.t, r.ell, r.Np, r.R, r.cm, r.u, r.cBr, r.cAr, f(0), f(1), f(2), r.nA4 !== undefined ? r.nA4 / r.nAt : '', r.nB4 !== undefined ? r.nB4 / r.nAt : ''];
    const C = state.recC[i]; return base.concat(C ? [C.n, C.ell, C.Np, C.R, C.cm] : []).map(v => Number.isFinite(v) ? +(+v).toPrecision(7) : v === '' ? '' : '').join(',');
  });
  const url = URL.createObjectURL(new Blob([head.join('\n') + '\n' + cols.join(',') + '\n' + rows.join('\n')], { type: 'text/csv' }));
  download(url, `decomposition_4_2_${state.scen}.csv`); setTimeout(() => URL.revokeObjectURL(url), 1000);
}
let docsRendered = false, katexTries = 0;
function renderDocsFormulas() {
  if (docsRendered) return;
  if (typeof katex === 'undefined') {
    if (katexTries++ < 15) { setTimeout(renderDocsFormulas, 200); return; }
    // KaTeX не завантажився (немає папки katex/ поруч зі сторінкою): показати формули як текст TeX
    document.querySelectorAll('.docs-content .formula-block[data-tex]').forEach(el => { if (!el.textContent.trim()) { el.textContent = el.getAttribute('data-tex'); el.style.fontFamily = 'var(--font-numeric)'; el.style.fontSize = '12px'; el.style.whiteSpace = 'pre-wrap'; } });
    docsRendered = true; return;
  }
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
  $('startBtn').addEventListener('click', () => { if (state.done) makeSim(true); state.playing = true; updateStatusPill(); });
  $('pauseBtn').addEventListener('click', () => { state.playing = false; updateStatusPill(); redraw(); });
  $('resetBtn').addEventListener('click', () => { state.playing = false; updateStatusPill(); makeSim(true); });
  $('csvBtn').addEventListener('click', exportCSV);
  $('seedInput') && $('seedInput').addEventListener('change', () => { const v = Math.floor(+$('seedInput').value); if (v > 0) { state.seed = v; restart(); } });
  const tog = (id, key, fn) => document.querySelectorAll(`#${id} button`).forEach(b => b.addEventListener('click', () => { if (b.disabled) return; fn(b.dataset[key]); }));
  tog('mechToggle', 'm', v => { if (v === state.mech) return; state.mech = v; if (v === 'kaw') state.cmp = false; toCustom(); restart(); });
  tog('rateToggle', 'r', v => { if (v === state.rate) return; state.rate = v; toCustom(); restart(); });
  tog('startToggle', 's', v => { if (v === state.start) return; state.start = v; toCustom(); restart(); });
  tog('latView', 'v', v => { state.latView = v; syncControls(); drawLattice(); });
  tog('volShow', 'v', v => { state.volShow = v; syncControls(); drawLattice(); });
  $('volCut').addEventListener('change', () => { state.volCut = $('volCut').checked; syncControls(); drawLattice(); });
  $('volSol').addEventListener('change', () => { state.volSol = $('volSol').checked; drawLattice(); });
  $('volAuto').addEventListener('change', () => { KVol.cam.auto = $('volAuto').checked; });
  $('z_slider').addEventListener('input', () => { state.zSlice = +$('z_slider').value; syncControls(); drawLattice(); });
  tog('axisToggle', 'x', v => { state.xAxis = v; syncControls(); drawKin(); drawV(); });
  tog('kinToggle', 'v', v => { state.kinView = v; syncControls(); drawKin(); });
  tog('vToggle', 'v', v => { state.vView = v; syncControls(); drawV(); });
  $('cmpBox').addEventListener('change', () => { state.cmp = $('cmpBox').checked; toCustom(); restart(); });
  $('showTrail').addEventListener('change', () => { state.showTrail = $('showTrail').checked; updateNotes(); drawLattice(); });
  $('pngLatBtn').addEventListener('click', () => {
    if (!volOn()) { download(window.labExportShot ? labExportShot($('latCanvas'), redraw) : $('latCanvas').toDataURL(), 'decomposition3d_slice.png'); return; }
    window.LAB_EXPORT = true; drawLattice(); // кадр без підказок і статусних рядків
    const a = $('volCanvas'), b = $('volOverlay'), cv = document.createElement('canvas'); cv.width = a.width; cv.height = a.height;
    const cx = cv.getContext('2d'); cx.drawImage(a, 0, 0); cx.drawImage(b, 0, 0);
    window.LAB_EXPORT = false; drawLattice();
    download(window.labCropPNG ? labCropPNG(cv) : cv.toDataURL(), 'decomposition3d_volume.png');
  });
  const pngs = { pngPdBtn: 'pdGraph', pngKinBtn: 'kinGraph', pngVBtn: 'vGraph' };
  for (const [b, c] of Object.entries(pngs)) $(b).addEventListener('click', () => download(window.labExportShot ? labExportShot($(c), redraw) : $(c).toDataURL(), `decomposition3d_${c}.png`));
  const live = (id, set) => {
    $(id).addEventListener('input', () => { set(+$(id).value); syncControls(); updateNotes(); });
    $(id).addEventListener('change', () => { toCustom(); restart(); });
  };
  live('T_slider', v => { state.Tr = v; });
  live('c_slider', v => { state.c = v; });
  live('L_slider', v => { state.L = v; });
  live('nV_slider', v => { state.nVidx = v; });
  live('a_slider', v => { state.a = Math.round(v * 100) / 100; });
  live('nu_slider', v => { state.nuIdx = v; });
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; syncControls(); });
  $('pdGraph').addEventListener('click', ev => {
    if (!pdAxes) return; const c = $('pdGraph'), r = c.getBoundingClientRect(), dpr = window.devicePixelRatio || 1;
    const px = (ev.clientX - r.left) * dpr, py = (ev.clientY - r.top) * dpr, A = pdAxes;
    if (px < A.pL || px > A.W - A.pR || py < A.pT || py > A.H - A.pB) return;
    const cc = (px - A.pL) / A.iW, tt = 1.5 * (A.H - A.pB - py) / A.iH;
    state.c = Math.min(0.98, Math.max(0.02, Math.round(cc * 100) / 100)); state.Tr = Math.min(1.5, Math.max(0.3, Math.round(tt * 100) / 100));
    toCustom(); restart();
  });
  initGraphTips();
  attachInfoTooltips();
  window.addEventListener('resize', () => redraw());
}
function mountDropdowns() {
  scenDD = buildCustomDropdown({ options: SCENARIOS, value: state.scen, onChange: v => { if (v !== 'custom') applyScenario(v); else { state.scen = 'custom'; updateNotes(); } } });
  $('scenMount').appendChild(scenDD.element);
}

KVol.init($('volCanvas'), $('volOverlay'), () => { if (!state.playing) drawLattice(); });
bindUI(); mountDropdowns(); applyScenario('spin'); setupDocsToc(); requestAnimationFrame(loop);

(function () {
  const btn = document.createElement('button');
  btn.type = 'button'; btn.className = 'to-top'; btn.setAttribute('aria-label', 'Нагору'); btn.innerHTML = '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 19V5"/><path d="M5 12l7-7 7 7"/></svg>';
  document.body.appendChild(btn);
  btn.addEventListener('click', () => window.scrollTo({ top: 0, behavior: 'smooth' }));
  const upd = () => btn.classList.toggle('show', window.scrollY > 700);
  window.addEventListener('scroll', upd, { passive: true }); upd();
})();
