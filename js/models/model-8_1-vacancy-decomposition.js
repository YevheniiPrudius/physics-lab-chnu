'use strict';
/* ============================================================
   ЯДРО МОДЕЛІ 8.1 · РОЗПАД СПЛАВУ ЧЕРЕЗ ВАКАНСІЇ (2D)
   Квадратна ґратка L×L, періодичні межі. Вузол: A (0), B (1) або
   вакансія V (2). Енергія — сума по парах найближчих сусідів:
       E = Σ ε_XY,   ε_AB = 0,  ε_AA = −2J(1 − a),  ε_BB = −2J(1 + a),
   вакансія не взаємодіє (ε_XV = 0). Для сплаву без вакансій це модель
   Ізінга з J (k_B T_c = 2.269 J); параметр a не змінює J, але робить
   зв'язки A слабшими за B, тож вакансії вигідніше в фазі A.
   Механізми:
     'vac'  — атом обмінюється з сусідньою вакансією (KMC без відхилень,
              час — точно, Δt = −ln U / Σ частот);
     'kaw'  — прямий обмін сусідніх A і B (Кавасакі, Метрополіс), для
              порівняння; час — у кроках Монте-Карло.
   Частоти вакансійних стрибків:
     'bond' — розірвані зв'язки: w = ν_X exp(β Σ ε_X,n) (сідлова енергія
              стала, тому що міцніше зв'язаний атом, то рідше стрибає);
     'metro'— Метрополіс: w = ν_X min(1, e^{−βΔE}).
   Обидва задовольняють детальний баланс із тим самим розподілом
   Больцмана, тож рівноважні стани однакові, а кінетика — різна.
   ============================================================ */
function makeRNG(seed) {                          // sfc32: окремий потік для кожної моделі (відтворюваність при паралельних прогонах)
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
const TC = 2 / Math.log(1 + Math.SQRT2);          // k_B T_c / J = 2.2692

class Alloy {
  /* o: { L, c (частка A серед атомів), T (у J/k_B), nV, a, nuA, nuB, mech:'vac'|'kaw', rate:'bond'|'metro', seed } */
  init(o) {
    const rnd = this.rnd = makeRNG(o.seed || 1);
    const L = o.L, N = L * L; this.L = L; this.N = N; this.mask = L - 1; this.sh = Math.log2(L);
    this.T = o.T; this.beta = 1 / o.T; this.a = o.a || 0; this.mech = o.mech; this.rate = o.rate || 'bond';
    this.nuA = o.nuA ?? 1; this.nuB = o.nuB ?? 1;
    this.eAA = -2 * (1 - this.a); this.eBB = -2 * (1 + this.a); this.eAB = 0;
    this.E = new Float64Array(9);                   // ε[X*3+Y], X,Y ∈ {A,B,V}
    this.E[0] = this.eAA; this.E[4] = this.eBB; this.E[1] = this.E[3] = this.eAB;
    this.s = new Uint8Array(N);
    const nV = this.mech === 'vac' ? (o.from ? o.from.reduce((q, x) => q + (x === 2), 0) : Math.max(1, o.nV | 0)) : 0;
    const nAt = N - nV, nA = Math.round(o.c * nAt);
    // точно nA атомів A, решта B; вакансії — у випадкових вузлах
    const idx = new Int32Array(N); for (let i = 0; i < N; i++) idx[i] = i;
    for (let i = N - 1; i > 0; i--) { const j = (rnd() * (i + 1)) | 0; const t = idx[i]; idx[i] = idx[j]; idx[j] = t; }
    if (o.from) {                                  // копія початкового стану іншої моделі (для порівняння механізмів)
      this.s.set(o.from);
      if (nV === 0) {                              // вакансії → атоми так, щоб частка A якнайближче відповідала c
        let a = 0; for (let i = 0; i < N; i++) if (this.s[i] === 0) a++;
        const want = Math.round(o.c * N);
        for (let i = 0; i < N; i++) if (this.s[i] === 2) { if (a < want) { this.s[i] = 0; a++; } else this.s[i] = 1; }
      }
    } else if (o.init === 'slab') {                // смуга фази A посередині (дві плоскі межі вздовж y); обидві фази — одразу з рівноважним складом (бінодаль Янга)
      const cm = o.T < TC ? (1 - m0Yang(o.T)) / 2 : 0;
      const w = Math.max(2, Math.min(L - 2, Math.round((nA / L - L * cm) / (1 - 2 * cm)))), x0 = Math.floor((L - w) / 2);
      for (let i = 0; i < N; i++) { const x = i & this.mask, inA = x >= x0 && x < x0 + w; this.s[i] = (rnd() < cm) === inA ? 1 : 0; }
      // точна кількість A: випадкові вузли змінюють сорт у бік потрібного числа (зсув складу ~1/N)
      let cntA = 0; for (let i = 0; i < N; i++) if (this.s[i] === 0) cntA++;
      for (let k = 0; k < N && cntA !== nA; k++) { const i = idx[k]; if (cntA < nA && this.s[i] === 1) { this.s[i] = 0; cntA++; } else if (cntA > nA && this.s[i] === 0) { this.s[i] = 1; cntA--; } }
      let q = 0; for (let k = 0; k < N && q < nV; k++) { const i = idx[N - 1 - k]; if (this.s[i] === 1) { this.s[i] = 2; q++; } }
    } else for (let k = 0; k < N; k++) this.s[idx[k]] = k < nV ? 2 : k < nV + nA ? 0 : 1;
    { let a = 0, b = 0; for (let i = 0; i < N; i++) { if (this.s[i] === 0) a++; else if (this.s[i] === 1) b++; } this.nA = a; this.nB = b; this.nV = N - a - b; }
    this.vac = new Int32Array(this.nV); { let q = 0; for (let i = 0; i < N; i++) if (this.s[i] === 2) this.vac[q++] = i; }
    this.vr = new Float64Array(4 * this.nV); this.vsum = new Float64Array(this.nV); this.Rtot = 0;
    this.vph = new Int8Array(this.nV).fill(-1); this.nph = new Float64Array(3);   // поточне оточення кожної вакансії і скільки їх у кожному
    for (let v = 0; v < this.nV; v++) this.vacRates(v);
    this.t = 0; this.jumps = 0; this.attempts = 0; this.mcs = 0;
    this.trail = [];                               // недавній шлях першої вакансії
    this.vPhase = new Float64Array(3);             // час перебування вакансій: оточення 4A, 4B, змішане
    this.vCount = new Float64Array(3);             // кількість стрибків, після яких вакансія опинилась у такому оточенні
    this.energy = this.totalEnergy();
    return this;
  }
  nb(i, k) { const L = this.L, m = this.mask, x = i & m, y = i >> this.sh;
    return k === 0 ? (y << this.sh) | ((x + 1) & m) : k === 1 ? (y << this.sh) | ((x - 1) & m) : k === 2 ? (((y + 1) & m) << this.sh) | x : (((y - 1) & m) << this.sh) | x; }
  bondE(i, X, skip) {                             // енергія зв'язків атома сорту X у вузлі i (без вузла skip)
    let e = 0; for (let k = 0; k < 4; k++) { const j = this.nb(i, k); if (j === skip) continue; e += this.E[X * 3 + this.s[j]]; } return e;
  }
  isingU() {                                      // −2⟨s s'⟩ по парах атом–атом (енергія Ізінга на вузол, J = 1)
    let sum = 0, nb = 0;
    for (let i = 0; i < this.N; i++) { const X = this.s[i]; if (X === 2) continue; const si = X === 0 ? 1 : -1;
      for (const k of [0, 2]) { const Y = this.s[this.nb(i, k)]; if (Y === 2) continue; sum += si * (Y === 0 ? 1 : -1); nb++; } }
    return -2 * sum / nb;
  }
  totalEnergy() { let e = 0; for (let i = 0; i < this.N; i++) { const X = this.s[i]; e += this.E[X * 3 + this.s[this.nb(i, 0)]] + this.E[X * 3 + this.s[this.nb(i, 2)]]; } return e; }
  /* частоти чотирьох можливих стрибків у вакансію v */
  vacRates(v) {
    const iv = this.vac[v], b = this.beta; let sum = 0;
    for (let k = 0; k < 4; k++) {
      const j = this.nb(iv, k), X = this.s[j]; let w = 0;
      if (X !== 2) {
        const nu = X === 0 ? this.nuA : this.nuB;
        const Ei = this.bondE(j, X, iv);             // зв'язки атома до стрибка (вакансія — не сусід)
        const Ef = this.bondE(iv, X, j);             // після стрибка у вузол iv (його старий вузол стане вакансією)
        w = this.rate === 'bond' ? nu * Math.exp(b * Ei) : nu * Math.min(1, Math.exp(-b * (Ef - Ei)));
      }
      this.vr[4 * v + k] = w; sum += w;
    }
    this.Rtot += sum - this.vsum[v]; this.vsum[v] = sum;
    const p = this.phaseOfSite(iv), p0 = this.vph[v];
    if (p !== p0) { if (p0 >= 0) this.nph[p0]--; this.nph[p]++; this.vph[v] = p; }
  }
  phaseOfSite(i) {                                // оточення вакансії: 0 — чотири сусіди A, 1 — чотири B, 2 — змішане (межа, домішка)
    let a = 0, bb = 0; for (let k = 0; k < 4; k++) { const X = this.s[this.nb(i, k)]; if (X === 0) a++; else if (X === 1) bb++; }
    return a === 4 ? 0 : bb === 4 ? 1 : 2;
  }
  envCounts() {                                   // скільки атомів A мають 4 сусіди A, атомів B — 4 сусіди B, усього атомів
    let nA4 = 0, nB4 = 0;
    for (let i = 0; i < this.N; i++) { const X = this.s[i]; if (X === 2) continue; const p = this.phaseOfSite(i); if (p === 0 && X === 0) nA4++; else if (p === 1 && X === 1) nB4++; }
    return { nA4, nB4, nAt: this.nA + this.nB };
  }
  /* вакансійний механізм: рівно n стрибків або до часу tEnd */
  advanceVac(tEnd, maxJumps) {
    const nV = this.nV, rnd = this.rnd; let done = 0;
    while (done < maxJumps) {
      if (!(this.Rtot > 1e-300)) { this.t = tEnd; break; }   // (сюди потрапляє лише вироджений стан без можливих стрибків)
      const tau = -Math.log(1 - rnd()) / this.Rtot;
      if (this.t + tau > tEnd) {                 // подія за горизонтом: дорахувати перебування до tEnd (безпам'ятність — наступну подію можна розіграти знову)
        const r = tEnd - this.t, ph = this.vPhase, np = this.nph; ph[0] += r * np[0]; ph[1] += r * np[1]; ph[2] += r * np[2];
        this.t = tEnd; break;
      }
      // перебування вакансій до стрибка
      const ph = this.vPhase, np = this.nph; ph[0] += tau * np[0]; ph[1] += tau * np[1]; ph[2] += tau * np[2];
      this.t += tau;
      let r = rnd() * this.Rtot, v = 0;
      for (; v < nV - 1; v++) { if (r < this.vsum[v]) break; r -= this.vsum[v]; }
      let k = 0; for (; k < 3; k++) { if (r < this.vr[4 * v + k]) break; r -= this.vr[4 * v + k]; }
      const iv = this.vac[v], j = this.nb(iv, k), X = this.s[j];
      if (X === 2) { this.vacRates(v); continue; }  // (захист від округлення)
      const dE = this.bondE(iv, X, j) - this.bondE(j, X, iv);
      this.s[iv] = X; this.s[j] = 2; this.vac[v] = j; this.energy += dE; this.jumps++; done++;
      this.vCount[this.phaseOfSite(j)]++;
      if (v === 0) { this.trail.push(j); if (this.trail.length > 4000) this.trail.splice(0, 1000); }
      // оновити частоти: ця вакансія і всі, що поруч зі змінами
      this.vacRates(v);
      if (nV > 1) for (let u = 0; u < nV; u++) if (u !== v) {
        const q = this.vac[u], m = this.mask, dx = Math.min((q - j) & m, (j - q) & m), dy0 = ((q >> this.sh) - (j >> this.sh)) & m, dy = Math.min(dy0, (-dy0) & m);
        const dx2 = Math.min((q - iv) & m, (iv - q) & m), dy2r = ((q >> this.sh) - (iv >> this.sh)) & m, dy2 = Math.min(dy2r, (-dy2r) & m);
        if (dx + dy <= 3 || dx2 + dy2 <= 3) this.vacRates(u);
      }
      if ((this.jumps & 0xfffff) === 0) { this.Rtot = 0; for (let u = 0; u < nV; u++) this.Rtot += this.vsum[u]; }   // від накопичення похибки
    }
    return done;
  }
  /* прямий обмін (Кавасакі): n спроб; t — у кроках МК (N спроб = 1) */
  advanceKaw(nAttempts) {
    const N = this.N, s = this.s, b = this.beta, rnd = this.rnd;
    for (let q = 0; q < nAttempts; q++) {
      const i = (rnd() * N) | 0, k = (rnd() * 4) | 0, j = this.nb(i, k), X = s[i], Y = s[j];
      this.attempts++;
      if (X === Y) continue;
      const dE = this.bondE(i, Y, j) + this.bondE(j, X, i) - this.bondE(i, X, j) - this.bondE(j, Y, i);
      if (dE > 0 && rnd() >= Math.exp(-b * dE)) continue;
      s[i] = Y; s[j] = X; this.energy += dE; this.jumps += 2;
    }
    this.t = this.attempts / N;
  }
  /* ---- вимірювання ---- */
  /* кластери меншості (4-зв'язність): мітки, розміри */
  clusters(minSize = 5) {
    const N = this.N, s = this.s, minor = this.nA <= this.nB ? 0 : 1, lab = new Int32Array(N).fill(-1), sizes = [];
    const stack = new Int32Array(N);
    for (let i = 0; i < N; i++) {
      if (s[i] !== minor || lab[i] >= 0) continue;
      const id = sizes.length; let sp = 0, n = 0; stack[sp++] = i; lab[i] = id;
      while (sp) { const p = stack[--sp]; n++; for (let k = 0; k < 4; k++) { const q = this.nb(p, k); if (s[q] === minor && lab[q] < 0) { lab[q] = id; stack[sp++] = q; } } }
      sizes.push(n);
    }
    const big = sizes.map((n, id) => [n, id]).filter(q => q[0] >= minSize);
    let inBig = 0, inSmall = 0; for (const n of sizes) { if (n >= minSize) inBig += n; else inSmall += n; }
    const atoms = this.nA + this.nB, other = atoms - (minor === 0 ? this.nA : this.nB);
    const R = big.length ? big.reduce((a, q) => a + Math.sqrt(q[0] / Math.PI), 0) / big.length : 0;
    const meanN = big.length ? inBig / big.length : 0;
    return { minor, count: big.length, R, meanN, inBig, cMatrix: inSmall / Math.max(inSmall + other, 1), fracBig: inBig / atoms, lab, sizes, minSize };
  }
  /* склад фаз далеко від меж: згладжене поле → мітка фази; «об'ємні» вузли — ті, довкола яких на відстані ≤ r усе в одній фазі */
  bulkCompositions(w = 3, r = 3) {
    const L = this.L, N = this.N, m = this.mask, s = this.s, sh = this.sh;
    const v = new Float32Array(N); for (let i = 0; i < N; i++) v[i] = s[i] === 0 ? 1 : s[i] === 1 ? -1 : 0;
    // ковзне середнє (2w+1)² через інтегральне зображення по рядках/стовпцях
    const tmp = new Float32Array(N), sm = new Float32Array(N);
    for (let y = 0; y < L; y++) { let acc = 0; for (let x = -w; x <= w; x++) acc += v[(y << sh) | (x & m)]; for (let x = 0; x < L; x++) { tmp[(y << sh) | x] = acc; acc += v[(y << sh) | ((x + w + 1) & m)] - v[(y << sh) | ((x - w) & m)]; } }
    for (let x = 0; x < L; x++) { let acc = 0; for (let y = -w; y <= w; y++) acc += tmp[((y & m) << sh) | x]; for (let y = 0; y < L; y++) { sm[(y << sh) | x] = acc; acc += tmp[(((y + w + 1) & m) << sh) | x] - tmp[(((y - w) & m) << sh) | x]; } }
    const ph = new Int8Array(N); for (let i = 0; i < N; i++) ph[i] = sm[i] >= 0 ? 1 : -1;
    // ерозія: вузол об'ємний, якщо в квадраті (2r+1)² усі мітки однакові
    const cnt = new Float32Array(N), t2 = new Float32Array(N);
    for (let y = 0; y < L; y++) { let acc = 0; for (let x = -r; x <= r; x++) acc += ph[(y << sh) | (x & m)]; for (let x = 0; x < L; x++) { t2[(y << sh) | x] = acc; acc += ph[(y << sh) | ((x + r + 1) & m)] - ph[(y << sh) | ((x - r) & m)]; } }
    for (let x = 0; x < L; x++) { let acc = 0; for (let y = -r; y <= r; y++) acc += t2[((y & m) << sh) | x]; for (let y = 0; y < L; y++) { cnt[(y << sh) | x] = acc; acc += t2[(((y + r + 1) & m) << sh) | x] - t2[(((y - r) & m) << sh) | x]; } }
    const full = (2 * r + 1) ** 2; let nA1 = 0, n1 = 0, nA2 = 0, n2 = 0;
    for (let i = 0; i < N; i++) {
      if (s[i] === 2) continue;
      if (cnt[i] >= full - 0.5) { n1++; if (s[i] === 0) nA1++; } else if (cnt[i] <= -full + 0.5) { n2++; if (s[i] === 0) nA2++; }
    }
    return { cA_Arich: n1 > 50 ? nA1 / n1 : NaN, cA_Brich: n2 > 50 ? nA2 / n2 : NaN, nArich: n1, nBrich: n2, phaseFracA: ph.reduce((a, q) => a + (q > 0 ? 1 : 0), 0) / N };
  }
  /* структурний фактор S(k), радіально усереднений, і масштаб ℓ = 2π/⟨k⟩ */
  structure() {
    const L = this.L, N = this.N, re = new Float64Array(N), im = new Float64Array(N);
    let mean = 0; for (let i = 0; i < N; i++) { re[i] = this.s[i] === 0 ? 1 : this.s[i] === 1 ? -1 : 0; mean += re[i]; } mean /= N;
    for (let i = 0; i < N; i++) re[i] -= mean;
    fft2d(re, im, L);
    const nb = L / 2, Sk = new Float64Array(nb), cnt = new Float64Array(nb);
    for (let ky = 0; ky < L; ky++) for (let kx = 0; kx < L; kx++) {
      const qx = kx <= L / 2 ? kx : kx - L, qy = ky <= L / 2 ? ky : ky - L, q = Math.hypot(qx, qy);
      const b = Math.round(q); if (b < 1 || b >= nb) continue;
      const i = ky * L + kx; Sk[b] += (re[i] * re[i] + im[i] * im[i]) / N; cnt[b]++;
    }
    for (let b = 1; b < nb; b++) Sk[b] /= Math.max(cnt[b], 1);
    let s0 = 0, s1 = 0; const bc = Math.floor(L / 4);      // k ≤ π/2
    for (let b = 1; b <= bc; b++) { const k = 2 * Math.PI * b / L; s0 += Sk[b]; s1 += k * Sk[b]; }
    const kMean = s1 / Math.max(s0, 1e-30);
    return { Sk, k: [...Array(nb).keys()].map(b => 2 * Math.PI * b / L), ell: 2 * Math.PI / kMean };
  }
}
/* 2D FFT (радикс-2, L — степінь двійки) */
function fft1(re, im, off, stride, n, tr, ti) {
  for (let i = 0; i < n; i++) { tr[i] = re[off + i * stride]; ti[i] = im[off + i * stride]; }
  for (let i = 1, j = 0; i < n; i++) { let bit = n >> 1; for (; j & bit; bit >>= 1) j ^= bit; j ^= bit; if (i < j) { let t = tr[i]; tr[i] = tr[j]; tr[j] = t; t = ti[i]; ti[i] = ti[j]; ti[j] = t; } }
  for (let len = 2; len <= n; len <<= 1) {
    const ang = -2 * Math.PI / len, wr = Math.cos(ang), wi = Math.sin(ang), h = len >> 1;
    for (let i = 0; i < n; i += len) { let cr = 1, ci = 0; for (let k = 0; k < h; k++) { const a = i + k, b = a + h, xr = tr[b] * cr - ti[b] * ci, xi = tr[b] * ci + ti[b] * cr; tr[b] = tr[a] - xr; ti[b] = ti[a] - xi; tr[a] += xr; ti[a] += xi; const t = cr * wr - ci * wi; ci = cr * wi + ci * wr; cr = t; } }
  }
  for (let i = 0; i < n; i++) { re[off + i * stride] = tr[i]; im[off + i * stride] = ti[i]; }
}
function fft2d(re, im, L) { const tr = new Float64Array(L), ti = new Float64Array(L); for (let y = 0; y < L; y++) fft1(re, im, y * L, 1, L, tr, ti); for (let x = 0; x < L; x++) fft1(re, im, x, L, L, tr, ti); }

/* ============================================================
   ТОЧНА ТЕРМОДИНАМІКА 2D ІЗІНГА
   ============================================================ */
/* спонтанна намагніченість (Онзагер, Янг 1952) → бінодаль c = (1 ± m₀)/2 */
function m0Yang(T) { if (T >= TC) return 0; const s = Math.sinh(2 / T); return Math.pow(1 - Math.pow(s, -4), 1 / 8); }
function binodal(T) { const m = m0Yang(T); return [(1 - m) / 2, (1 + m) / 2]; }
/* внутрішня енергія на вузол (Онзагер), J = 1, нуль поля: u = −coth(2K)[1 + (2/π)(2tanh²2K − 1)K(κ)] */
function ellipK(k) { let a = 1, b = Math.sqrt(1 - k * k); for (let i = 0; i < 40; i++) { const an = (a + b) / 2; b = Math.sqrt(a * b); a = an; } return Math.PI / (2 * a); }
function onsagerU(T) { if (Math.abs(T - TC) < 1e-9) return -Math.SQRT2;   // границя в T_c: u = −√2 J
  const K = 1 / T, kap = 2 * Math.sinh(2 * K) / Math.cosh(2 * K) ** 2; return -1 / Math.tanh(2 * K) * (1 + 2 / Math.PI * (2 * Math.tanh(2 * K) ** 2 - 1) * ellipK(kap)); }
/* спінодаль у середньому полі (Брегг–Вільямс), перемасштабована до T/T_c: c = (1 ± √(1 − T/T_c))/2 — лише орієнтир */
function spinodalMF(T) { const r = 1 - T / TC; if (r <= 0) return [0.5, 0.5]; const m = Math.sqrt(r); return [(1 - m) / 2, (1 + m) / 2]; }

if (false) module.exports = { Alloy, TC, m0Yang, binodal, onsagerU, spinodalMF, makeRNG, fft2d };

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
   МОДЕЛЬ 8.1 · СТАН, СЦЕНАРІЇ, КЕРУВАННЯ
   ============================================================ */
const COL = {
  A: '#0066cc', B: '#d4902a', V: '#111114', trail: '#dc2626',
  sim: '#0066cc', kaw: '#7c5fb8', th: '#1d8348', mf: '#c2410c', ref: '#86868b', np: '#0e7490', mix: '#26262b'
};
const SIZES = [64, 128, 256];
const NVS = [1, 2, 4, 8, 16, 32];
const NUS = [0.1, 0.2, 0.5, 1, 2, 5, 10];
const NMAX = { 64: 3000, 128: 1500, 256: 500 };
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];

const SCENARIOS = [
  { value: 'spin', label: 'Спінодальний розпад · c = 0.5',
    description: 'Сплав 50/50, загартований з високої температури до 0.6 T_c — глибоко під бінодаль. Атоми рухаються лише стрибками у вакансії (їх чотири на всю ґратку). Розчин одразу розпадається на переплетені області A і B, і далі вони лише грубішають: характерний масштаб ℓ росте, наближаючись до закону ℓ ∝ t¹ᐟ³. Червона лінія — шлях однієї вакансії: вона довго блукає вздовж міжфазних меж.',
    mech: 'vac', rate: 'metro', start: 'random', Tr: 0.6, c: 0.5, L: 128, nV: 4, a: 0, nu: 1 },
  { value: 'cmp', label: 'Вакансія проти прямого обміну',
    description: 'Той самий загартований сплав рахується двома способами одночасно: ліворуч — через вакансії, праворуч — прямим обміном сусідніх A і B (динаміка Кавасакі). Рівноважні стани в обох однакові (детальний баланс із тим самим розподілом Больцмана), а шлях до них — ні. Порівнюйте за однакової кількості стрибків на атом n.',
    mech: 'vac', rate: 'metro', start: 'random', Tr: 0.6, c: 0.5, L: 128, nV: 4, a: 0, nu: 1, cmp: true, nMax: 800 },
  { value: 'precip', label: 'Виділення в пересиченому розчині · c = 0.1',
    description: '10 % атомів A у матриці B при 0.6 T_c — між бінодаллю (c ≈ 0.004) і спінодаллю. Утворюються окремі виділення A; далі великі ростуть за рахунок малих (коалесценція Ліфшиця–Сльозова–Вагнера): R̄ ∝ t¹ᐟ³, кількість N_p ∝ t⁻²ᐟ³ (у 2D), пересичення матриці спадає як t⁻¹ᐟ³ до бінодалі Янга.',
    mech: 'vac', rate: 'metro', start: 'random', Tr: 0.6, c: 0.1, L: 128, nV: 4, a: 0, nu: 1 },
  { value: 'trap', label: 'Пастка для вакансій · a = +0.3',
    description: 'Зв\'язки A–A слабші за B–B (a = +0.3, взаємодія J та сама, тож фазова діаграма не змінюється). Утворити вакансію серед атомів A дешевше на 8a = 2.4 J, тож вакансія «прилипає» до виділень A і проводить там більшість часу. Можна очікувати, що виділення з вакансією всередині стають рухливими й зливаються; у наших прогонах коалесценція тут ішла швидше, ніж при a = 0 (порівняйте з попереднім сценарієм). Рухливість кластерів модель окремо не вимірює.',
    mech: 'vac', rate: 'metro', start: 'random', Tr: 0.6, c: 0.1, L: 128, nV: 4, a: 0.3, nu: 1 },
  { value: 'repel', label: 'Вакансії уникають виділень · a = −0.3',
    description: 'Навпаки: вакансії вигідніше в матриці B. Атоми A у виділеннях майже не рухаються, вакансія лише «облизує» виділення ззовні — коалесценція йде через розчинення й осадження окремих атомів A з матриці.',
    mech: 'vac', rate: 'metro', start: 'random', Tr: 0.6, c: 0.1, L: 128, nV: 4, a: -0.3, nu: 1 },
  { value: 'bond', label: 'Частоти розірваних зв\'язків',
    description: 'Інше правило для частот стрибків: w = ν exp(βΣε) — атом, міцніше зв\'язаний із сусідами, стрибає рідше незалежно від того, куди. Рівновага та сама, що й за Метрополісом (обидва правила задовольняють детальний баланс), а кінетика — повільніша: атоми всередині фаз майже нерухомі, вакансія переносить переважно атоми з меж. Порівняйте з «Виділеннями» за однакових n.',
    mech: 'vac', rate: 'bond', start: 'random', Tr: 0.6, c: 0.1, L: 128, nV: 4, a: 0, nu: 1 },
  { value: 'coex', label: 'Двофазна рівновага · бінодаль і сегрегація вакансій',
    description: 'Смуга фази A у фазі B з двома плоскими межами, 0.8 T_c, a = +0.2. Межі не мають кривини, тож за короткий час встановлюється рівновага: склад фаз далеко від меж має дорівнювати точній бінодалі Янга, а нормовані збагачення вакансій в оточеннях 4A і 4B відносяться як exp(8a/k_BT) — це перевірка детального балансу самого алгоритму. Смуга стартує з рівноважним складом фаз, але не з рівноважними кореляціями: їх установлення відкидається (усереднення лише за останні 30–50 % прогону).',
    mech: 'vac', rate: 'metro', start: 'slab', Tr: 0.8, c: 0.5, L: 128, nV: 16, a: 0.2, nu: 1, nMax: 1500 },
  { value: 'hot', label: 'Вище T_c · розпаду немає',
    description: 'При 1.3 T_c однорідний розчин стійкий: виникає лише ближній порядок (кластери A і B розміром у кілька вузлів), масштаб ℓ не росте. Точка на фазовій діаграмі — над бінодаллю.',
    mech: 'vac', rate: 'metro', start: 'random', Tr: 1.3, c: 0.5, L: 64, nV: 4, a: 0, nu: 1, nMax: 3000 },
  { value: 'custom', label: 'Власні параметри', description: 'Змінені вручну параметри. Будь-який повзунок, перемикач чи клік на фазовій діаграмі переводить модель у цей режим.' }
];

const PARAM_INFO = {
  T: { title: 'T/T_c · температура відпалу', desc: 'Температура в одиницях критичної температури двовимірної моделі Ізінга k_BT_c = 2J/ln(1 + √2) = 2.2692 J (Онзагер). Нижче T_c і всередині бінодалі розчин нестійкий або метастабільний і розпадається на фази A і B.', formula: 'k_BT_c=\\frac{2J}{\\ln(1+\\sqrt2)}\\approx2.2692\\,J' },
  c: { title: 'c · склад сплаву', desc: 'Частка атомів A серед усіх атомів (вакансії не враховуються). Початкова конфігурація — випадковий розчин з рівно цією кількістю атомів A (загартування з нескінченної температури) або смуга фази A.' },
  L: { title: 'L · розмір ґратки', desc: 'Квадратна ґратка L × L з періодичними межами. Більша ґратка — довша стадія самоподібного росту, але повільніший розрахунок.' },
  nV: { title: 'N_V · кількість вакансій', desc: 'Вакансії не народжуються й не зникають. Їхня частка c_V = N_V/L² тут набагато більша, ніж у реальних металах (~10⁻⁶–10⁻⁴), але поки вакансії далекі одна від одної, від N_V залежить лише масштаб часу t ∝ 1/c_V; кількість стрибків на атом n від цього не залежить.' },
  a: { title: 'a · асиметрія зв\'язків', desc: 'ε_AA = −2J(1 − a), ε_BB = −2J(1 + a), ε_AB = 0. Ефективна взаємодія J = (2ε_AB − ε_AA − ε_BB)/4 = 1 від a не залежить, тож у моделі без вакансій фазова діаграма та сама (з вакансіями — наближено, у межі малих c_V). Але енергія утворення вакансії в чистій фазі X дорівнює −2ε_XX, тож при a > 0 вакансії вигідніше серед атомів A, при a < 0 — серед B.', formula: 'E_f^A-E_f^B=-2(\\varepsilon_{AA}-\\varepsilon_{BB})=-8aJ' },
  nu: { title: 'ν_A/ν_B · частоти спроб', desc: 'Множник перед частотою стрибка атома A і атома B у вакансію (ν_A = 1, одиниця часу 1/ν_A). Як і будь-які кінетичні множники, не впливає на рівновагу, але змінює, хто рухливіший.' },
  speed: { title: 'Швидкість часу', desc: 'Скільки стрибків рахується за кадр. Розрахунок не має межі ні за часом, ні за кількістю стрибків — триває, доки не натиснуто «Пауза». Темп на 1× підібрано під розмір ґратки (≈ 1 стрибок на атом за кадр для 128²); за кадр — не більше ~70 тис. стрибків, щоб сторінка не зависала. Графіки побудовано в логарифмах, тож ранні стадії на них розтягнуті.' },
  // легенди та графіки
  obs_yang: { title: 'Точна бінодаль моделі без вакансій (Онзагер, Янг)', desc: 'Склади фаз, що співіснують у рівновазі в повністю заповненій моделі Ізінга (у моделі з вакансіями — наближено, у межі малих c_V): c = (1 ± m₀)/2, де m₀ — спонтанна намагніченість двовимірної моделі Ізінга, обчислена точно (Онзагер 1949, Янг 1952). Без підгінних параметрів.', formula: 'm_0=\\bigl[1-\\sinh^{-4}(2J/k_BT)\\bigr]^{1/8}' },
  obs_spin: { title: 'Спінодаль середнього поля — лише орієнтир', desc: 'Межа абсолютної нестійкості однорідного розчину (∂²f/∂c² = 0) у наближенні Брегга–Вільямса, перемасштабована до точного T_c. У короткодійній моделі на ґратці різкої спінодалі немає: перехід від зародження до спінодального розпаду плавний.', formula: 'c_s=\\tfrac12\\bigl(1\\pm\\sqrt{1-T/T_c}\\bigr)' },
  obs_bulk: { title: 'Виміряний склад фаз', desc: 'Частка атомів A у «глибинних» вузлах кожної фази: поле складу згладжено квадратом 7×7, вузол вважається глибинним, якщо в квадраті 7×7 довкола нього вся згладжена мітка однакова. Середнє за останні ~30 % прогону; кожен знімок зважено середнім часом перебування стану 1/R_tot (знімки беруться після подій, і без ваги стани з частими виходами були б переоцінені).' },
  obs_kaw: { title: 'Прямий обмін (Кавасакі)', desc: 'Паралельний прогін із тим самим початковим станом, але атоми A і B сусідніх вузлів міняються місцями безпосередньо з імовірністю Метрополіса. Нефізичний для металів механізм, проте стандартний у теорії. Порівняння — за однакової кількості стрибків на атом n (обмін = по стрибку кожного з двох атомів).' },
  obs_t: { title: 't — час', desc: 'Для вакансійного механізму — фізичний час кінетичного Монте-Карло в одиницях 1/ν_A (сума інтервалів −ln U/R_tot); для прямого обміну — кроки Монте-Карло (N спроб на крок). Саме за часом сформульовано закони LSW. Частота стрибків змінюється під час розпаду, тож n(t) не строго лінійне, і показники за t і за n трохи різні.' },
  obs_n: { title: 'n — стрибків на атом', desc: 'Повна кількість атомних переміщень, поділена на кількість атомів. Для вакансійного механізму кожен стрибок вакансії переміщує один атом; для прямого обміну кожен обмін — два атоми. Це спільна шкала для порівняння механізмів — скільки перебудови структури дає одне переміщення атома. Це не час: швидкість dn/dt = R_tot/N_атомів змінюється під час розпаду (за Метрополісом зростає приблизно на 14 %, за правилом розірваних зв\'язків спадає майже вдвічі), тож закони LSW слід перевіряти на осі t.' },
  g_pd: { title: 'Фазова діаграма 2D-сплаву', desc: 'Під кривою — двофазна область. Лінія — точна бінодаль моделі Ізінга (Онзагер–Янг), пунктир — спінодаль у середньому полі (лише орієнтир). Кільце — поточні (c, T); заповнені точки — виміряні склади фаз. Бінодаль — для моделі без вакансій; вакансії (до 0.8 % вузлів при L = 64, N_V = 32) її трохи зсувають. Клік на діаграмі задає нові c і T.', formula: 'c_{\\pm}=\\tfrac12\\bigl(1\\pm m_0(T)\\bigr)' },
  g_ell: { title: 'Характерний масштаб структури', desc: 'ℓ = 2π/⟨k⟩, де ⟨k⟩ — перший момент радіально усередненого структурного фактора S(k) поля складу (k ≤ π/2). На пізній стадії структура самоподібна і ℓ ∝ t¹ᐟ³ (Ліфшиць–Сльозов; Хьюз 1986 — повільний підхід з поправками). Пунктир — нахил 1/3.', formula: '\\ell=\\frac{2\\pi}{\\langle k\\rangle},\\quad \\langle k\\rangle=\\frac{\\sum_k k\\,S(k)}{\\sum_k S(k)}' },
  g_R: { title: 'Середній радіус і кількість виділень', desc: 'Виділення — 4-зв\'язні кластери атомів меншості з ≥ 5 атомів; R̄ = ⟨√(n/π)⟩. Теорія Ліфшиця–Сльозова–Вагнера: R̄³ − R̄₀³ ∝ t. Оскільки частка фази стала, у 2D кількість виділень N_p ∝ R̄⁻² ∝ t⁻²ᐟ³.', formula: '\\bar R^3-\\bar R_0^3=K\\,t,\\qquad N_p\\propto t^{-2/3}\\;(d=2)' },
  g_sat: { title: 'Склад матриці і пересичення', desc: 'c_m — геометрична характеристика: частка атомів меншості, що не входять у кластери з ≥ 5 атомів (наближено — склад матриці для розріджених виділень за низької T; тепловий кластер з 5 атомів теж буде виключено, а при c ≈ ½ поділ на матрицю й виділення умовний). Вище T_c показано склад усього розчину; c_eq — точна бінодаль. Через кривину меж (Гіббс–Томсон) рівновага з виділенням радіуса R настає при c_eq(1 + ℓ_c/R), тож під час коалесценції c_m − c_eq ∝ 1/R̄ ∝ t⁻¹ᐟ³.', formula: 'c_m-c_{eq}\\propto\\frac{1}{\\bar R}\\propto t^{-1/3}' },
  g_vac: { title: 'Де проводять час вакансії', desc: 'Суцільні лінії — частка часу, яку вакансії провели в оточенні з чотирьох атомів A, з чотирьох B і в змішаному (межа фаз або домішка поруч). Пунктир — частка таких оточень серед атомів: якби вакансія не мала переваг, лінії збігалися б з пунктиром. При рівноважному співіснуванні фаз відношення збагачень в оточеннях 4A і 4B дорівнює exp(8a/k_BT) (у межі малих c_V).', formula: '\\frac{P(V\\,|\\,4A)/P(A\\,|\\,4A)}{P(V\\,|\\,4B)/P(B\\,|\\,4B)}=e^{8a\\,J/k_BT}' }
};

const state = {
  scen: 'spin', mech: 'vac', rate: 'metro', start: 'random', Tr: 0.6, c: 0.5, Lidx: 1, nVidx: 2, a: 0, nuIdx: 3, cmp: false,
  nMax: 1500, speedIdx: 3, endless: true,   // розрахунок без обмежень: nMax задає лише темп (стрибків на атом за кадр)
  xAxis: 't', seed: 20261008,
  playing: false, done: false, kinView: 'ell', vView: 'sat', showTrail: true, lastFrame: 0
};
const Lcur = () => SIZES[state.Lidx];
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
  const st = s.structure(), cl = s.clusters(5);
  // вище T_c «матриця» — увесь розчин: склад меншості дорівнює складу сплаву
  const cm = state.Tr >= 1 ? Math.min(s.nA, s.nB) / (s.nA + s.nB) : cl.cMatrix;
  return { n: nPerAtom(s), t: s.mech === 'vac' ? s.t : s.attempts / s.N, ell: st.ell, Np: cl.count, R: cl.R, cm, minor: cl.minor };
}
function record(force) {
  const s = state.sim, n = nPerAtom(s), last = state.rec[state.rec.length - 1];
  if (!force && last && !(n >= last.n * 1.012 + 0.02) && !state.done) return;
  const r = measure(s);
  r.u = s.isingU(); r.E = s.energy; r.dt = last ? r.t - last.t : 0;
  // вага знімка для часового усереднення: знімки беруться після події, тож для KMC вага — середній час перебування 1/R_tot;
  // прямий обмін зупиняється після фіксованої кількості спроб (тобто в момент часу), тож вага 1
  r.w = s.mech === 'vac' ? 1 / Math.max(s.Rtot, 1e-300) : 1;
  { let nA = 0, nB = 0, nV = 0; for (let i = 0; i < s.N; i++) { const X = s.s[i]; if (X === 0) nA++; else if (X === 1) nB++; else nV++; }
    state.chk = { nA, nB, nV, Efull: s.totalEnergy(), Eacc: s.energy }; }
  const bc = s.bulkCompositions(3, 3); r.cAr = bc.cA_Arich; r.cBr = bc.cA_Brich; r.nAr = bc.nArich; r.nBr = bc.nBrich;
  if (s.mech === 'vac') {
    const e = s.envCounts(), dV = [0, 1, 2].map(k => s.vPhase[k] - state.vSum[k]);
    state.vSum.set(s.vPhase);
    r.dV = dV; r.nA4 = e.nA4; r.nB4 = e.nB4; r.nAt = e.nAt;
  }
  state.rec.push(r);
  if (state.comp) state.recC.push(measure(state.comp));
}
function loop(ts) {
  requestAnimationFrame(loop);
  const fdt = state.lastFrame ? Math.min((ts - state.lastFrame) / 1000, 0.1) : 1 / 60;
  state.lastFrame = ts;
  if (!state.sim || !state.playing) return;
  step(fdt); redraw();
}

/* ============================================================
   ПАНЕЛЬ i · ҐРАТКА
   ============================================================ */
const offLat = document.createElement('canvas');
function hexRgb(h) { const n = parseInt(h.slice(1), 16); return [(n >> 16) & 255, (n >> 8) & 255, n & 255]; }
function paintLattice(ctx, s, ox, oy, cell, dpr) {
  const L = s.L; offLat.width = L; offLat.height = L;
  const oc = offLat.getContext('2d'), img = oc.createImageData(L, L), d = img.data;
  const cA = hexRgb(COL.A), cB = hexRgb(COL.B), cV = hexRgb(COL.V);
  for (let i = 0; i < s.N; i++) { const X = s.s[i], col = X === 0 ? cA : X === 1 ? cB : cV, o = 4 * i; d[o] = col[0]; d[o + 1] = col[1]; d[o + 2] = col[2]; d[o + 3] = 255; }
  oc.putImageData(img, 0, 0);
  ctx.imageSmoothingEnabled = false;
  ctx.drawImage(offLat, ox, oy, L * cell * dpr, L * cell * dpr);
  const cw = cell * dpr;
  if (s.mech === 'vac') {
    if (state.showTrail && s.trail.length > 1) {
      const tr = s.trail.slice(-1500); ctx.strokeStyle = COL.trail; ctx.lineWidth = Math.max(1 * dpr, cw * 0.32); ctx.globalAlpha = 0.75; ctx.lineJoin = 'round';
      ctx.beginPath(); let px = -9, py = -9;
      for (const q of tr) { const x = q & s.mask, y = q >> s.sh; if (Math.abs(x - px) + Math.abs(y - py) === 1) ctx.lineTo(ox + (x + 0.5) * cw, oy + (y + 0.5) * cw); else ctx.moveTo(ox + (x + 0.5) * cw, oy + (y + 0.5) * cw); px = x; py = y; }
      ctx.stroke(); ctx.globalAlpha = 1;
    }
    for (let v = 0; v < s.nV; v++) {
      const q = s.vac[v], x = q & s.mask, y = q >> s.sh, cx = ox + (x + 0.5) * cw, cy = oy + (y + 0.5) * cw, r = Math.max(4 * dpr, cw * 1.1);
      ctx.beginPath(); ctx.arc(cx, cy, r, 0, 2 * Math.PI); ctx.fillStyle = COL.V; ctx.fill(); ctx.lineWidth = 1.6 * dpr; ctx.strokeStyle = '#ffffff'; ctx.stroke();
      if (v === 0 && state.showTrail) { ctx.beginPath(); ctx.arc(cx, cy, r + 2.2 * dpr, 0, 2 * Math.PI); ctx.strokeStyle = COL.trail; ctx.lineWidth = 1.4 * dpr; ctx.stroke(); }
    }
  }
}
function drawLattice() {
  const s = state.sim, c = $('latCanvas'), dpr = window.devicePixelRatio || 1, two = !!state.comp;
  const cssW = c.offsetWidth || 1000, narrow = cssW < 640, padT = two ? 40 : 26, padB = 14, gap = two ? (narrow ? 10 : 24) : 0;
  const avail = two ? (cssW - 24 - gap) / 2 : cssW - 24;
  const cell = Math.max(1, Math.min(7, avail / s.L, (two ? 560 : 600) / s.L));
  const cssH = Math.round(s.L * cell + padT + padB);
  if (Math.abs((parseFloat(c.style.height) || 0) - cssH) > 1) c.style.setProperty('height', cssH + 'px', 'important');
  resizeCanvas(c);
  const ctx = c.getContext('2d');
  ctx.fillStyle = cssv('--surface') || '#f5f5f7'; ctx.fillRect(0, 0, c.width, c.height);
  const side = s.L * cell, total = two ? 2 * side + gap : side, ox0 = Math.round((cssW - total) / 2);
  paintLattice(ctx, s, ox0 * dpr, padT * dpr, cell, dpr);
  if (two) paintLattice(ctx, state.comp, (ox0 + side + gap) * dpr, padT * dpr, cell, dpr);
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
  const n = nPerAtom(s);
  if (two) {
    ctx.fillStyle = cssv('--text'); ctx.font = `${11.5 * dpr}px Inter,sans-serif`;
    ctx.fillText('через вакансії', ox0 * dpr, (padT - 20) * dpr);
    ctx.fillText('прямий обмін A↔B', (ox0 + side + gap) * dpr, (padT - 20) * dpr);
    ctx.fillStyle = cssv('--text-mute'); ctx.font = `${10.5 * dpr}px Inter,sans-serif`;
    if (!window.LAB_EXPORT) ctx.fillText(`n = ${fmtN(n, 3)} · t = ${fmtT(s.t)}`, ox0 * dpr, (padT - 5) * dpr);
    if (!window.LAB_EXPORT) ctx.fillText(`n = ${fmtN(nPerAtom(state.comp), 3)} · ${fmtT(state.comp.attempts / state.comp.N)} кроків МК`, (ox0 + side + gap) * dpr, (padT - 5) * dpr);
  } else {
    const cap = s.mech === 'vac'
      ? `n = ${fmtN(n, 3)} стрибків на атом · t = ${fmtT(s.t)}` + (narrow ? '' : ` · ${s.L}×${s.L}, N_V = ${s.nV} (c_V = ${fmtN(s.nV / s.N, 2)})`)
      : `n = ${fmtN(n, 3)} стрибків на атом · ${fmtT(s.attempts / s.N)} кроків МК` + (narrow ? '' : ` · ${s.L}×${s.L}, прямий обмін`);
    if (!window.LAB_EXPORT) ctx.fillText(cap, ox0 * dpr, (padT - 6) * dpr);
  }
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
  noteWrap(P, A, state.Tr < 1 ? `T = ${fmtN(state.Tr, 3)} T_c: бінодаль c = ${fmtN(b1, 3)} і ${fmtN(b2, 3)}` + (bm ? ` · виміряно ${fmtN(bm.cBr, 3)} і ${fmtN(bm.cAr, 3)}` : '') + ' · клік — нові c і T' : `T > T_c: розчин стійкий за будь-якого складу · клік — нові c і T`);
  setHTML('pdLegend', legendHTML([
    { color: COL.th, text: 'бінодаль без вакансій, точно (Онзагер–Янг)', info: 'obs_yang' }, { color: COL.mf, dash: 'dashed', text: 'спінодаль, середнє поле', info: 'obs_spin' },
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
  if (Np.length > 2) { const b = Np[Np.length - 1]; guide(ctx, A, X(b) / 30, b.Np * 30 ** (2 / 3) * 1.3, X(b) * 3, -2 / 3, COL.ref, dpr); }
  if (C.length) { line(ctx, xs(C), C.map(r => r.R || NaN), A.X, A.Y, COL.kaw, 1.8 * dpr); line(ctx, xs(C), C.map(r => r.Np || NaN), A.X, A.Y, COL.kaw, 1.6 * dpr, [5 * dpr, 3 * dpr]); }
  line(ctx, xs(R), R.map(r => r.R || NaN), A.X, A.Y, COL.sim, 2 * dpr);
  line(ctx, xs(R), R.map(r => r.Np || NaN), A.X, A.Y, COL.np, 2 * dpr, [5 * dpr, 3 * dpr]);
  ctx.restore();
  const last = R[R.length - 1];
  noteWrap(P, A, (last && last.Np <= 2 && state.c > 0.25 && state.c < 0.75 ? 'при c ≈ ½ фази переплетені: «виділень» мало, дивіться ℓ · ' : '') + `пунктири — нахили 1/3 і −2/3 · показник за ${sym}: R̄ ${fmtN(effExp(R, 'R'), 2)}, N_p ${fmtN(effExp(R, 'Np'), 2)}` + cmpNote);
  setHTML('kinLegend', legendHTML([{ color: COL.sim, text: 'R̄ — середній радіус' }, { color: COL.np, dash: 'dashed', text: 'N<sub>p</sub> — кількість виділень' }]
    .concat(C.length ? [{ color: COL.kaw, text: 'прямий обмін', info: 'obs_kaw' }] : []).concat([{ color: COL.ref, dash: 'dotted', text: 'LSW: R̄ ∝ t<sup>1/3</sup>, N<sub>p</sub> ∝ t<sup>−2/3</sup>', info: 'g_R' }])));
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
      : `c_m — частка атомів меншості поза кластерами з ≥ 5 атомів · c_eq = ${fmtN(ceq, 3)} — бінодаль Янга при ${fmtN(state.Tr, 3)} T_c · за LSW c_m − c_eq ∝ t⁻¹ᐟ³`
        + (state.c > 0.3 && state.c < 0.7 ? ' · при c ≈ ½ поділ на «матрицю» й «виділення» умовний — фази переплетені' : ''));
    setHTML('vLegend', legendHTML([{ color: COL.sim, text: hot ? 'склад розчину' : 'c<sub>m</sub> — меншість поза кластерами ≥ 5 атомів' }].concat(C.length ? [{ color: COL.kaw, text: 'прямий обмін', info: 'obs_kaw' }] : []).concat(hot ? [] : [{ color: COL.th, dash: 'dashed', text: 'c<sub>eq</sub>, бінодаль Янга', info: 'g_sat' }])));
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
  noteWrap(P, A, `відношення нормованих збагачень 4A : 4B = ${pt ? fmtN(pt.r, 3) : '—'} · у рівновазі фаз exp(8a/k_BT) = ${fmtN(Math.exp(8 * state.a / Tabs()), 3)}`);
  setHTML('vLegend', legendHTML([
    { color: COL.A, text: 'вакансія серед 4 атомів A' }, { color: COL.B, text: '… серед 4 атомів B' }, { color: COL.mix, text: '… у змішаному оточенні (межа)' },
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
  html.push(stat('N<sub>p</sub>', 'виділень (≥ 5 атомів)', String(r.Np)));
  html.push(stat('R̄', 'середній радіус виділення', r.Np ? fmtN(r.R, 3) : '—'));
  const ceq = state.Tr < 1 ? Math.min(...binodal(Tabs()).map(x => Math.min(x, 1 - x))) : NaN;
  html.push(stat('c<sub>m</sub>', 'склад матриці (меншість)', fmtN(r.cm, 3)));
  html.push(stat('c<sub>eq</sub>', 'бінодаль Янга', Number.isFinite(ceq) ? fmtN(ceq, 3) : '— (T > T<sub>c</sub>)'));
  html.push(stat('u', 'енергія Ізінга на вузол, J', fmtN(r.u, 4)));
  if (vac) {
    const T = s.vPhase[0] + s.vPhase[1] + s.vPhase[2];
    html.push(stat('V: 4A · 4B · межа', 'частки часу вакансій', T > 0 ? `${fmtN(s.vPhase[0] / T, 2)} · ${fmtN(s.vPhase[1] / T, 2)} · ${fmtN(s.vPhase[2] / T, 2)}` : '—'));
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
      const sA = Math.sqrt(b1 * (1 - b1) / bm.nAr) * 3 + 0.002 + (state.Tr > 0.85 ? 0.01 : 0), sB = Math.sqrt(b1 * (1 - b1) / bm.nBr) * 3 + 0.002 + (state.Tr > 0.85 ? 0.01 : 0);
      const z = Math.max(Math.abs(bm.cAr - b2) / sA, Math.abs(bm.cBr - b1) / sB);
      add('склад фаз далеко від меж', `${fmtN(bm.cBr, 3)} · ${fmtN(bm.cAr, 3)}`, `${fmtN(b1, 3)} · ${fmtN(b2, 3)} (Янг)`, slab ? z : NaN,
        slab ? 'плоскі межі без кривини: фази в рівновазі, склад має дорівнювати точній бінодалі; допуск — біноміальний шум (з запасом на кореляції) і похибка визначення «глибинних» вузлів' + (state.Tr > 0.85 ? '; поблизу T_c межі широкі, тож допуск більший' : '') + '; середнє за останні 30 % прогону з вагою часу перебування; еталон — бінодаль моделі без вакансій, справедлива в межі малих c<sub>V</sub>'
          : 'для порівняння: поки триває коалесценція, кривина меж (Гіббс–Томсон) і незавершений розпад зсувають склади від бінодалі; точна перевірка — сценарій «Двофазна рівновага»');
    }
  }
  if (s.mech === 'vac') {
    const pt = partition(), th = Math.exp(8 * state.a / Tabs());
    if (pt) {
      const z = Math.abs(Math.log(pt.r / th)) / (2 * pt.sdLog + 0.04);
      add('нормовані збагачення вакансій, 4A : 4B', fmtN(pt.r, 3), `${fmtN(th, 3)} = e<sup>8a/k<sub>B</sub>T</sup>`, slab ? z : NaN,
        '[час вакансії в оточенні 4A / в оточенні 4B] : [кількість атомів A з 4 сусідами A / атомів B з 4 сусідами B] · ' + (slab ? 'у рівновазі фаз (μ<sub>A</sub> − μ<sub>B</sub> = 8a) — наслідок детального балансу в межі малих c<sub>V</sub>; не те саме, що відношення повних концентрацій вакансій у фазах (там є ще межі й домішки); допуск — блокова похибка за останню половину прогону, блоки можуть бути скорельовані' : 'під час розпаду μ<sub>A</sub> − μ<sub>B</sub> ≠ 8a, тож лише для порівняння'));
    }
  }
  const R = state.rec, a1 = effExp(R, 'ell', 't'), a2 = effExp(R, 'ell', 'n');
  if (state.Tr < 1 && Number.isFinite(a1) && state.start !== 'slab') add('показник росту ℓ ∝ t<sup>α</sup>', `${fmtN(a1, 3)} (за n: ${fmtN(a2, 3)})`, '→ 1/3 (LSW, Хьюз)', NaN, 'за останнє подвоєння часу; асимптотика наближається повільно, а на скінченній ґратці ріст зупиняється, коли ℓ ~ L/4. Показники за t і за n різняться, бо частота стрибків змінюється під час розпаду');
  if (state.Tr >= 1 && Math.abs(state.c - 0.5) <= 0.02) add('u при T ≥ T<sub>c</sub>', fmtN(R[R.length - 1].u, 4), fmtN(onsagerU(Tabs()), 4) + ' (Онзагер, L → ∞)', NaN, 'для порівняння: формула Онзагера — для c = ½ (нульове поле) без вакансій; одна конфігурація, розкид ~0.02; при збереженому складі енергія має довгі часові кореляції, а через вакансії ближній порядок встановлюється повільно — u ще дрейфує при n ~ 10³');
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
  if (state.mech === 'vac') lg.push(`<span><span class="sw" style="background:${COL.V};border:1.5px solid #fff;box-shadow:0 0 0 1px #9a9aa0"></span>вакансія</span>`);
  if (state.mech === 'vac' && state.showTrail) lg.push(`<span><span class="sw" style="background:${COL.trail};border-radius:2px;height:3px;width:14px"></span>шлях вакансії №1</span>`);
  setHTML('latLegend', lg.join(''));
  $('latTitle').textContent = state.comp ? 'два механізми, той самий початок' : state.mech === 'vac' ? 'сплав A–B з вакансіями' : 'сплав A–B, прямий обмін';
  $('latSub').textContent = '· ' + Lcur() + '×' + Lcur() + ', періодичні межі';
  $('trailBox').style.display = state.mech === 'vac' ? '' : 'none';
}
function redraw() { if (!state.sim) return; drawLattice(); drawPD(); drawKin(); drawV(); updateStats(); updateChecks(); updateProgress(); attachLegendTips(); }

/* ============================================================
   КЕРУВАННЯ
   ============================================================ */
function syncControls() {
  const tg = (id, key, v) => document.querySelectorAll(`#${id} button`).forEach(b => b.classList.toggle('active', b.dataset[key] === v));
  tg('mechToggle', 'm', state.mech); tg('rateToggle', 'r', state.rate); tg('startToggle', 's', state.start);
  tg('kinToggle', 'v', state.kinView); tg('axisToggle', 'x', state.xAxis); tg('vToggle', 'v', state.mech === 'vac' ? state.vView : 'sat');
  $('T_slider').value = state.Tr; $('T_val').textContent = state.Tr.toFixed(2);
  $('c_slider').value = state.c; $('c_val').textContent = state.c.toFixed(2);
  $('L_slider').value = state.Lidx; $('L_val').textContent = Lcur();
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
function defaultNmax() { const p = SCENARIOS.find(q => q.value === state.scen); return (p && p.nMax && state.scen !== 'custom') ? p.nMax : (state.cmp ? Math.round(NMAX[Lcur()] * 0.55) : NMAX[Lcur()]); }
function toCustom() { if (state.scen !== 'custom') { state.scen = 'custom'; scenDD.setValue('custom'); } state.nMax = defaultNmax(); }
let scenDD;
function applyScenario(v) {
  const p = SCENARIOS.find(q => q.value === v);
  state.scen = v; scenDD && scenDD.setValue(v);
  if (p.mech) {
    Object.assign(state, { mech: p.mech, rate: p.rate, start: p.start, Tr: p.Tr, c: p.c, Lidx: SIZES.indexOf(p.L), nVidx: NVS.indexOf(p.nV), a: p.a, nuIdx: NUS.indexOf(p.nu), cmp: !!p.cmp });
    state.kinView = p.c < 0.3 || p.c > 0.7 ? 'R' : 'ell';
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
  const head = [`# Модель 8.1 (розпад сплаву через вакансії): механізм=${s.mech}, частоти=${s.rate}, старт=${state.start}, L=${s.L}, c=${state.c}, T/Tc=${state.Tr}, T=${fmtN(Tabs(), 6)}, NV=${s.nV}, a=${state.a}, nuA=1, nuB=${fmtN(1 / NUS[state.nuIdx], 4)}`,
    `# seed=${state.seed}, алгоритм: вакансії — KMC без відмов (BKL/Ґіллеспі) + sfc32; прямий обмін — Кавасакі, Метрополіс; версія 8.1-r1`,
    '# n — стрибків на атом; t — час (1/nu_A) або кроки МК; ell = 2pi/<k>; Np, R — кластери меншості >= 5 атомів; cm — склад матриці; cA_* — склад фаз у глибинних вузлах; fV_* — частки часу вакансій в оточенні 4A/4B/змішаному за інтервал' + (state.comp ? '; *_kaw — паралельний прямий обмін' : '')];
  const cols = ['n', 't', 'ell', 'Np', 'R', 'cm', 'u', 'cA_Brich', 'cA_Arich', 'fV_4A', 'fV_4B', 'fV_mix', 'site_4A', 'site_4B'].concat(state.comp ? ['n_kaw', 'ell_kaw', 'Np_kaw', 'R_kaw', 'cm_kaw'] : []);
  const rows = state.rec.map((r, i) => {
    const T = r.dV ? r.dV[0] + r.dV[1] + r.dV[2] : 0, f = k => T > 0 ? r.dV[k] / T : '';
    const base = [r.n, r.t, r.ell, r.Np, r.R, r.cm, r.u, r.cBr, r.cAr, f(0), f(1), f(2), r.nA4 !== undefined ? r.nA4 / r.nAt : '', r.nB4 !== undefined ? r.nB4 / r.nAt : ''];
    const C = state.recC[i]; return base.concat(C ? [C.n, C.ell, C.Np, C.R, C.cm] : []).map(v => Number.isFinite(v) ? +(+v).toPrecision(7) : v === '' ? '' : '').join(',');
  });
  const url = URL.createObjectURL(new Blob([head.join('\n') + '\n' + cols.join(',') + '\n' + rows.join('\n')], { type: 'text/csv' }));
  download(url, `decomposition_4_1_${state.scen}.csv`); setTimeout(() => URL.revokeObjectURL(url), 1000);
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
  tog('axisToggle', 'x', v => { state.xAxis = v; syncControls(); drawKin(); drawV(); });
  tog('kinToggle', 'v', v => { state.kinView = v; syncControls(); drawKin(); });
  tog('vToggle', 'v', v => { state.vView = v; syncControls(); drawV(); });
  $('cmpBox').addEventListener('change', () => { state.cmp = $('cmpBox').checked; toCustom(); restart(); });
  $('showTrail').addEventListener('change', () => { state.showTrail = $('showTrail').checked; updateNotes(); drawLattice(); });
  $('pngLatBtn').addEventListener('click', () => download(window.labExportShot ? labExportShot($('latCanvas'), redraw) : $('latCanvas').toDataURL(), 'decomposition_lattice.png'));
  const pngs = { pngPdBtn: 'pdGraph', pngKinBtn: 'kinGraph', pngVBtn: 'vGraph' };
  for (const [b, c] of Object.entries(pngs)) $(b).addEventListener('click', () => download(window.labExportShot ? labExportShot($(c), redraw) : $(c).toDataURL(), `decomposition_${c}.png`));
  const live = (id, set) => {
    $(id).addEventListener('input', () => { set(+$(id).value); syncControls(); updateNotes(); });
    $(id).addEventListener('change', () => { toCustom(); restart(); });
  };
  live('T_slider', v => { state.Tr = v; });
  live('c_slider', v => { state.c = v; });
  live('L_slider', v => { state.Lidx = v; });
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

bindUI(); mountDropdowns(); applyScenario('spin'); setupDocsToc(); requestAnimationFrame(loop);

(function () {
  const btn = document.createElement('button');
  btn.type = 'button'; btn.className = 'to-top'; btn.setAttribute('aria-label', 'Нагору'); btn.innerHTML = '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 19V5"/><path d="M5 12l7-7 7 7"/></svg>';
  document.body.appendChild(btn);
  btn.addEventListener('click', () => window.scrollTo({ top: 0, behavior: 'smooth' }));
  const upd = () => btn.classList.toggle('show', window.scrollY > 700);
  window.addEventListener('scroll', upd, { passive: true }); upd();
})();
