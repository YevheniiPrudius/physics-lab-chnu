'use strict';
/* ============================================================
   ЯДРО МОДЕЛІ 9.1 · НАБЛИЖЕННЯ БРЕГГА–ВІЛЬЯМСА
   Бінарний сплав A–B, дві підґратки: частка вузлів першої — ν.
   p1 = c + (1 − ν)η,  p2 = c − νη   (Смирнов, ф. 23.6)
   Енергія — сума по групах зв'язків з енергіями змішування E_b:
     e = Σ_b E_b · ½ Σ_{L,L'} ν_L z^b_{LL'} [p_L(1 − p_L') + p_L'(1 − p_L)]
   Ентропія (без кореляцій): s = −[ν φ(p1) + (1 − ν) φ(p2)],  φ(p) = p ln p + (1 − p) ln(1 − p)
   f = e − T s.  Одиниці: |E_I| = 1 (E_I = −1), k_B = 1.
   ============================================================ */

/* z[b] = [[z11, z12], [z21, z22]] — скільки сусідів підґратки L' має вузол підґратки L у групі b.
   e: 'E1' — перша сфера, 'E1in' — перша сфера всередині базисної площини (ГЩП), 'E2' — друга сфера. */
const STRUCTURES = {
  chain: { label: '1D ланцюжок · AB', short: '1D', nu: 1 / 2, cs: [0.5],
    bonds: [{ e: 'E1', z: [[0, 2], [2, 0]] }, { e: 'E2', z: [[2, 0], [0, 2]] }] },
  square: { label: '2D квадратна · AB (шахова)', short: '2D □', nu: 1 / 2, cs: [0.5],
    bonds: [{ e: 'E1', z: [[0, 4], [4, 0]] }, { e: 'E2', z: [[4, 0], [0, 4]] }] },
  tri: { label: '2D трикутна · AB₂ (√3×√3)', short: '2D △', nu: 1 / 3, cs: [1 / 3, 2 / 3],
    bonds: [{ e: 'E1', z: [[0, 6], [3, 3]] }, { e: 'E2', z: [[6, 0], [0, 6]] }] },
  sc: { label: 'Проста кубічна · AB (NaCl)', short: 'ПК', nu: 1 / 2, cs: [0.5],
    bonds: [{ e: 'E1', z: [[0, 6], [6, 0]] }, { e: 'E2', z: [[12, 0], [0, 12]] }] },
  bcc: { label: 'ОЦК · B2 (β-латунь)', short: 'ОЦК', nu: 1 / 2, cs: [0.5],
    bonds: [{ e: 'E1', z: [[0, 8], [8, 0]] }, { e: 'E2', z: [[6, 0], [0, 6]] }] },
  fcc: { label: 'ГЦК · L1₂ + L1₀ (AB₃, AB, A₃B)', short: 'ГЦК', mix: ['fccL12', 'fccL10'], names: ['L1₂', 'L1₀'], cs: [0.25, 0.5, 0.75] },
  fccL12: { label: 'ГЦК · L1₂ (AB₃ / A₃B)', short: 'ГЦК L1₂', hidden: true, nu: 1 / 4, cs: [0.25, 0.75],
    bonds: [{ e: 'E1', z: [[0, 12], [4, 8]] }, { e: 'E2', z: [[6, 0], [0, 6]] }] },
  fccL10: { label: 'ГЦК · L1₀ (AB, шари)', short: 'ГЦК L1₀', hidden: true, nu: 1 / 2, cs: [0.5],
    bonds: [{ e: 'E1', z: [[4, 8], [8, 4]] }, { e: 'E2', z: [[6, 0], [0, 6]] }] },
  hcp: { label: 'ГЩП · AB (шари або ряди)', short: 'ГЩП', mix: ['hcpL', 'hcpR'], names: ['шари', 'ряди'], cs: [0.5] },
  /* шари A і B чергуються вздовж осі c (Смирнов § 28): 6 сусідів у сусідніх площинах — інша підґратка, 6 у своїй — та сама */
  hcpL: { label: 'ГЩП · шари', short: 'ГЩП шари', hidden: true, nu: 1 / 2, cs: [0.5],
    bonds: [{ e: 'E1', z: [[0, 6], [6, 0]] }, { e: 'E1in', z: [[6, 0], [0, 6]] }, { e: 'E2', z: [[0, 6], [6, 0]] }] },   // друга сфера (a√2): 6 вузлів у сусідніх площинах — інша підґратка
  /* ряди A і B чергуються в базисній площині (орторомбічна надструктура): і в площині, і між площинами 4 «чужі» з 6 */
  hcpR: { label: 'ГЩП · ряди', short: 'ГЩП ряди', hidden: true, nu: 1 / 2, cs: [0.5],
    bonds: [{ e: 'E1', z: [[2, 4], [4, 2]] }, { e: 'E1in', z: [[2, 4], [4, 2]] }, { e: 'E2', z: [[6, 0], [0, 6]] }] }   // друга сфера рядів — уся своя підґратка (перевірено на ґратці МК)
};

const EPS = 1e-12;
const phi = p => (p > EPS ? p * Math.log(p) : 0) + (p < 1 - EPS ? (1 - p) * Math.log(1 - p) : 0);

class BW {
  /* o: {key, E2, kappa}: E2 — енергія змішування другої сфери в одиницях |E_I|,
     kappa — відношення енергії зв'язку в площині до міжплощинної (лише ГЩП) */
  constructor(o) { this.set(o); }
  set(o) {
    Object.assign(this, o);
    const S = STRUCTURES[this.key];
    this.S = S; this.nu = S.nu;
    const E = { E1: -1, E1in: -1 * (this.kappa ?? 1), E2: this.E2 || 0 };
    // зводимо все до трьох коефіцієнтів: e = A11·U(p1,p1) + A12·U(p1,p2) + A22·U(p2,p2)
    const nu = [S.nu, 1 - S.nu];
    let A11 = 0, A12 = 0, A22 = 0;
    for (const b of S.bonds) {
      const Eb = E[b.e]; if (!Eb) continue;
      A11 += Eb * 0.5 * nu[0] * b.z[0][0];
      A22 += Eb * 0.5 * nu[1] * b.z[1][1];
      A12 += Eb * 0.5 * (nu[0] * b.z[0][1] + nu[1] * b.z[1][0]);
    }
    this.A11 = A11; this.A12 = A12; this.A22 = A22;
    // коефіцієнт при η² в енергії (не залежить від c): з U(p,q) = p + q − 2pq
    const a = 1 - S.nu, b = -S.nu;
    this.aE = -2 * (A11 * a * a + A12 * a * b + A22 * b * b);
    return this;
  }
  p(c, eta) { return [c + (1 - this.nu) * eta, c - this.nu * eta]; }
  energy(c, eta) {
    const [p1, p2] = this.p(c, eta);
    const U = (x, y) => x + y - 2 * x * y;
    return this.A11 * U(p1, p1) + this.A12 * U(p1, p2) + this.A22 * U(p2, p2);
  }
  entropy(c, eta) { const [p1, p2] = this.p(c, eta); return -(this.nu * phi(p1) + (1 - this.nu) * phi(p2)); }
  f(c, eta, T) { return this.energy(c, eta) - T * this.entropy(c, eta); }
  etaRange(c) {
    const nu = this.nu;
    const hi = Math.min((1 - c) / (1 - nu), c / nu);
    const lo = nu === 0.5 ? 0 : Math.max(-c / (1 - nu), -(1 - c) / nu);   // при ν = ½ η і −η еквівалентні
    return [lo, hi];
  }
  /* Рівноважний η: глобальний мінімум f по η при фіксованих c, T.
     Сітка + золотий переріз навколо найкращого вузла. */
  eqEta(c, T, n = 96) {
    const [lo, hi] = this.etaRange(c);
    const g = x => this.f(c, x, T);
    let best = 0, fb = g(0);
    const h = (hi - lo) / n;
    for (let k = 0; k <= n; k++) {
      const x = lo + k * h, v = g(x);
      if (v < fb - 1e-13) { fb = v; best = x; }
    }
    // сітка не бачить дуже малого мінімуму біля T₀ (η ~ √(T₀ − T)) — тоді шукаємо в околі нуля з обох боків
    const segs = best !== 0 ? [[Math.max(lo, best - h), Math.min(hi, best + h)]]
      : [[Math.max(lo, -h), 0], [0, Math.min(hi, h)]].filter(([a, b]) => b - a > 1e-12);
    const f0 = g(0);
    for (const [a0, b0] of segs) {
      let a = a0, b = b0;
      const r = (Math.sqrt(5) - 1) / 2;
      let x1 = b - r * (b - a), x2 = a + r * (b - a), f1 = g(x1), f2 = g(x2);
      for (let it = 0; it < 50; it++) {
        if (f1 < f2) { b = x2; x2 = x1; f2 = f1; x1 = b - r * (b - a); f1 = g(x1); }
        else { a = x1; x1 = x2; f1 = f2; x2 = a + r * (b - a); f2 = g(x2); }
      }
      const xm = (a + b) / 2, fm = g(xm);
      if (fm < fb) { best = xm; fb = fm; }
    }
    if (fb >= f0 - 1e-15 * Math.max(1, Math.abs(f0))) { best = 0; fb = f0; }
    return { eta: best, f: fb, v: 0 };
  }
  /* спільний інтерфейс з BWMix: енергія/ентропія рівноважного стану q = {eta, v} */
  energyOf(c, q) { return this.energy(c, q.eta); }
  entropyOf(c, q) { return this.entropy(c, q.eta); }
  variant() { return this; }
  variantName() { return ''; }
  /* Максимальний η за даного складу (для нормування η* = η/η_max, Смирнов 23.11) */
  etaMax(c) { const [lo, hi] = this.etaRange(c); return Math.max(hi, -lo); }
  etaMaxOf(c, v) { return this.etaMax(c); }
  /* Температура переходу порядок–безлад для однорідного сплаву складу c:
     найвища T, за якої глобальний мінімум f має η ≠ 0. */
  T0(c, Ttop) {
    Ttop = Ttop || this.Tguess();
    const ord = T => Math.abs(this.eqEta(c, T).eta) > 1e-4;
    if (!ord(1e-3)) return 0;
    let lo = 1e-3, hi = Ttop;
    while (ord(hi)) { hi *= 1.5; if (hi > 1e3) return Infinity; }
    for (let k = 0; k < 50; k++) { const m = (lo + hi) / 2; if (ord(m)) lo = m; else hi = m; }
    // нижче T* стан η = 0 нестійкий, тож завжди T₀ ≥ T*. Біля переходу другого роду η ~ √(T₀ − T) мале,
    // і поріг |η| > 10⁻⁴ трохи занижує бісекцію (3.99993 замість 4) — беремо max з точним T*.
    return Math.max((lo + hi) / 2, this.Tstar(c));
  }
  /* Межа стійкості невпорядкованої фази: коефіцієнт при η² у f дорівнює нулю.
     f₂ = a_E + T·ν(1−ν)/(2c(1−c))  →  T* = −2 a_E c(1−c) / (ν(1−ν)) */
  Tstar(c) { return Math.max(0, -2 * this.aE * c * (1 - c) / (this.nu * (1 - this.nu))); }
  Tguess() { return Math.max(0.5, 1.5 * Math.max(this.Tstar(0.5), this.Tstar(this.nu), 1e-3)); }
  /* g(c) = min_η f і η(c) на сітці складу */
  gCurve(T, nc = 241, cMin = 0.004, cMax = 0.996) {
    const c = new Float64Array(nc), g = new Float64Array(nc), eta = new Float64Array(nc), v = new Uint8Array(nc);
    for (let i = 0; i < nc; i++) {
      c[i] = cMin + (cMax - cMin) * i / (nc - 1);
      const r = this.eqEta(c[i], T); g[i] = r.f; eta[i] = r.eta; v[i] = r.v;
    }
    return { c, g, eta, v };
  }
}

/* Кілька конкурентних надструктур на одній ґратці (ГЦК: L1₂ і L1₀).
   У кожній точці (c, T) рівноважною вважається та, що дає меншу f (Shockley, 1938). */
class BWMix {
  constructor(o) { this.set(o); }
  set(o) {
    Object.assign(this, o);
    this.S = STRUCTURES[this.key];
    this.mix = true;
    this.subs = this.S.mix.map(k => new BW({ key: k, E2: this.E2 || 0, kappa: this.kappa ?? 1 }));
    const s0 = this.subs[0];
    this.A11 = s0.A11; this.A12 = s0.A12; this.A22 = s0.A22;   // для невпорядкованого стану однакові
    this.nu = null;
    return this;
  }
  variant(v) { return this.subs[v || 0]; }
  variantName(v) { return this.S.names[v || 0]; }
  eqEta(c, T, n) {
    let best = null;
    this.subs.forEach((m, v) => { const r = m.eqEta(c, T, n); if (!best || r.f < best.f - 1e-13) best = { ...r, v }; });
    if (Math.abs(best.eta) < 1e-12) best.v = 0;
    return best;
  }
  energyOf(c, q) { return this.subs[q.v || 0].energy(c, q.eta); }
  entropyOf(c, q) { return this.subs[q.v || 0].entropy(c, q.eta); }
  f(c, eta, T, v) { return this.subs[v || 0].f(c, eta, T); }
  etaMaxOf(c, v) { return this.subs[v || 0].etaMax(c); }
  etaMax(c) { return Math.max(...this.subs.map(m => m.etaMax(c))); }
  Tstar(c) { return Math.max(...this.subs.map(m => m.Tstar(c))); }
  Tguess() { return Math.max(...this.subs.map(m => m.Tguess())); }
}
BWMix.prototype.T0 = BW.prototype.T0;
BWMix.prototype.gCurve = BW.prototype.gCurve;
function makeBW(o) { return STRUCTURES[o.key].mix ? new BWMix(o) : new BW(o); }

/* Нижня опукла оболонка g(c): відрізки, що перескакують через вузли, — двофазні області (спільна дотична). */
function lowerHull(c, g) {
  const H = [];
  for (let i = 0; i < c.length; i++) {
    while (H.length >= 2) {
      const a = H[H.length - 2], b = H[H.length - 1];
      if ((c[b] - c[a]) * (g[i] - g[a]) - (g[b] - g[a]) * (c[i] - c[a]) <= 1e-15) H.pop(); else break;
    }
    H.push(i);
  }
  return H;
}
function twoPhase(c, g, minGap = 2) {
  const H = lowerHull(c, g), out = [];
  for (let k = 1; k < H.length; k++) if (H[k] - H[k - 1] >= minGap) out.push([H[k - 1], H[k]]);
  return out;
}

if (typeof module !== 'undefined') module.exports = { BW, BWMix, makeBW, STRUCTURES, lowerHull, twoPhase, phi };

/* ============================================================
   МОНТЕ-КАРЛО: ґратки, обмінний механізм, параметри порядку
   Заселеність s_i = 1 (атом A) або 0 (атом B). Енергія — сума по групах зв'язків b:
     E = Σ_b E_b · (кількість різнойменних пар групи b),
   та сама, що у вільній енергії Брегга–Вільямса, тож енергії порівнюються напряму.
   ============================================================ */
let _rs = (Date.now() ^ 0x5bd1e995) >>> 0 || 1;
function mcSeed(s) { _rs = (s >>> 0) || 1; }
/* xorshift32 (Марсалья). Усі зсуви вправо — беззнакові (>>>): знаковий >> поширює старший біт,
   і генератор може вироджуватися в нуль (виявлено рецензією, напр. для насіння 4227866623). */
function mcRnd() { _rs ^= _rs << 13; _rs ^= _rs >>> 17; _rs ^= _rs << 5; _rs >>>= 0; if (_rs === 0) _rs = 0x9E3779B9; return _rs / 4294967296; }

/* Кубічні ґратки будуються в «подвоєних» координатах (цілі числа):
   базис і вектори сусідів задаються з кроком a/2. */
function buildCubic(L, basis, shells) {
  const nb = basis.length, N = nb * L * L * L, L2 = 2 * L;
  const key = (dx, dy, dz) => ((dx & 1) << 2) | ((dy & 1) << 1) | (dz & 1);
  const bIdx = new Map(); basis.forEach((b, k) => bIdx.set(key(...b), k));
  const idxOf = (X, Y, Z) => {               // подвоєні координати → індекс вузла
    X = ((X % L2) + L2) % L2; Y = ((Y % L2) + L2) % L2; Z = ((Z % L2) + L2) % L2;
    const k = bIdx.get(key(X, Y, Z)); if (k === undefined) return -1;
    const x = X >> 1, y = Y >> 1, z = Z >> 1;
    return ((z * L + y) * L + x) * nb + k;
  };
  const pos = new Float32Array(3 * N), sub = new Uint8Array(N), layer = new Int16Array(N);
  const D = new Int32Array(3 * N);
  for (let z = 0; z < L; z++) for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) for (let k = 0; k < nb; k++) {
    const i = ((z * L + y) * L + x) * nb + k, b = basis[k];
    D[3 * i] = 2 * x + b[0]; D[3 * i + 1] = 2 * y + b[1]; D[3 * i + 2] = 2 * z + b[2];
    pos[3 * i] = D[3 * i] / 2; pos[3 * i + 1] = D[3 * i + 1] / 2; pos[3 * i + 2] = D[3 * i + 2] / 2;
    sub[i] = k; layer[i] = D[3 * i + 2];
  }
  const sh = shells.map(s => {
    const z = s.vec.length, arr = new Int32Array(N * z);
    for (let i = 0; i < N; i++) s.vec.forEach((v, m) => {
      const j = idxOf(D[3 * i] + v[0], D[3 * i + 1] + v[1], D[3 * i + 2] + v[2]);
      if (j < 0) throw new Error('bad neighbour'); arr[i * z + m] = j;
    });
    return { tag: s.tag, z, nb: arr };
  });
  return { N, pos, sub, layer, nLayers: L2, shells: sh, L, dim: 3, box: [L, L, L] };
}
function perms(v) {                         // усі перестановки і знаки вектора (без повторів)
  const out = new Set(), res = [];
  const P = [[0, 1, 2], [0, 2, 1], [1, 0, 2], [1, 2, 0], [2, 0, 1], [2, 1, 0]];
  for (const p of P) for (let sx = -1; sx <= 1; sx += 2) for (let sy = -1; sy <= 1; sy += 2) for (let sz = -1; sz <= 1; sz += 2) {
    const w = [v[p[0]] * sx, v[p[1]] * sy, v[p[2]] * sz], k = w.join(',');
    if (!out.has(k)) { out.add(k); res.push(w); }
  }
  return res;
}

const LATTICES = {
  chain(L) {
    const N = L, pos = new Float32Array(3 * N), sub = new Uint8Array(N), layer = new Int16Array(N);
    const n1 = new Int32Array(2 * N), n2 = new Int32Array(2 * N);
    for (let i = 0; i < N; i++) {
      pos[3 * i] = i; sub[i] = i & 1;
      n1[2 * i] = (i + 1) % N; n1[2 * i + 1] = (i - 1 + N) % N;
      n2[2 * i] = (i + 2) % N; n2[2 * i + 1] = (i - 2 + N) % N;
    }
    return { N, pos, sub, layer, nLayers: 1, L, dim: 1, box: [L, 1, 1],
      shells: [{ tag: 'E1', z: 2, nb: n1 }, { tag: 'E2', z: 2, nb: n2 }] };
  },
  square(L) {
    const N = L * L, pos = new Float32Array(3 * N), sub = new Uint8Array(N), layer = new Int16Array(N);
    const v1 = [[1, 0], [-1, 0], [0, 1], [0, -1]], v2 = [[1, 1], [1, -1], [-1, 1], [-1, -1]];
    const mk = V => { const a = new Int32Array(N * V.length); for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) V.forEach((v, m) => { a[(y * L + x) * V.length + m] = ((y + v[1] + L) % L) * L + (x + v[0] + L) % L; }); return a; };
    for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) { const i = y * L + x; pos[3 * i] = x; pos[3 * i + 1] = y; sub[i] = (x + y) & 1; }
    return { N, pos, sub, layer, nLayers: 1, L, dim: 2, box: [L, L, 1],
      shells: [{ tag: 'E1', z: 4, nb: mk(v1) }, { tag: 'E2', z: 4, nb: mk(v2) }] };
  },
  tri(L) {                                   // L кратне 3: підґратки √3×√3 = (x + 2y) mod 3
    const N = L * L, pos = new Float32Array(3 * N), sub = new Uint8Array(N), layer = new Int16Array(N);
    const v1 = [[1, 0], [-1, 0], [0, 1], [0, -1], [1, -1], [-1, 1]];
    const v2 = [[1, 1], [-1, -1], [2, -1], [-2, 1], [1, -2], [-1, 2]];
    const mk = V => { const a = new Int32Array(N * V.length); for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) V.forEach((v, m) => { a[(y * L + x) * V.length + m] = ((y + v[1] + L) % L) * L + (x + v[0] + L) % L; }); return a; };
    for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) { const i = y * L + x; pos[3 * i] = x + y / 2; pos[3 * i + 1] = y * Math.sqrt(3) / 2; sub[i] = (x + 2 * y) % 3; }
    return { N, pos, sub, layer, nLayers: 1, L, dim: 2, box: [L * 1.5, L * Math.sqrt(3) / 2, 1], tri: true,
      shells: [{ tag: 'E1', z: 6, nb: mk(v1) }, { tag: 'E2', z: 6, nb: mk(v2) }] };
  },
  sc(L) {
    const lat = buildCubic(L, [[0, 0, 0]], [
      { tag: 'E1', vec: perms([2, 0, 0]) }, { tag: 'E2', vec: perms([2, 2, 0]) }]);
    for (let i = 0; i < lat.N; i++) lat.sub[i] = (Math.round(lat.pos[3 * i] + lat.pos[3 * i + 1] + lat.pos[3 * i + 2])) & 1;
    return lat;
  },
  bcc(L) {
    return buildCubic(L, [[0, 0, 0], [1, 1, 1]], [
      { tag: 'E1', vec: perms([1, 1, 1]) }, { tag: 'E2', vec: perms([2, 0, 0]) }]);
  },
  fcc(L) {
    return buildCubic(L, [[0, 0, 0], [1, 1, 0], [1, 0, 1], [0, 1, 1]], [
      { tag: 'E1', vec: perms([1, 1, 0]) }, { tag: 'E2', vec: perms([2, 0, 0]) }]);
  },
  hcp(L) {                                   // L×L у площині, L шарів (парне), A/B укладання; підґратка = парність шару
    const N = L * L * L, pos = new Float32Array(3 * N), sub = new Uint8Array(N), layer = new Int16Array(N);
    const id = (x, y, z) => ((((z % L) + L) % L) * L + ((y % L) + L) % L) * L + ((x % L) + L) % L;
    const inP = new Int32Array(6 * N), out = new Int32Array(6 * N), sec = new Int32Array(6 * N);
    const rows = [new Uint8Array(N), new Uint8Array(N), new Uint8Array(N)];   // три орієнтації рядів
    const v1 = [[1, 0], [-1, 0], [0, 1], [0, -1], [1, -1], [-1, 1]];
    const c = Math.sqrt(8 / 3);
    for (let z = 0; z < L; z++) for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      const i = id(x, y, z), odd = z & 1;
      pos[3 * i] = x + y / 2 + (odd ? 0.5 : 0); pos[3 * i + 1] = y * Math.sqrt(3) / 2 + (odd ? Math.sqrt(3) / 6 : 0); pos[3 * i + 2] = z * c / 2;
      sub[i] = odd; layer[i] = z;
      rows[0][i] = (x + z) & 1; rows[1][i] = (y + z) & 1; rows[2][i] = (x + y) & 1;
      v1.forEach((v, m) => { inP[6 * i + m] = id(x + v[0], y + v[1], z); });
      const nbXY = odd ? [[0, 0], [1, 0], [0, 1]] : [[0, 0], [-1, 0], [0, -1]];
      let m = 0;
      for (const dz of [1, -1]) for (const v of nbXY) out[6 * i + m++] = id(x + v[0], y + v[1], z + dz);
      // друга сфера: 6 вузлів у сусідніх шарах на відстані √2
      const P = (X, Y, Z) => [X + Y / 2 + ((Z & 1) ? 0.5 : 0), Y * Math.sqrt(3) / 2 + ((Z & 1) ? Math.sqrt(3) / 6 : 0), Z * c / 2];
      const p0 = P(x, y, z); let k2 = 0;
      for (const dz of [1, -1]) for (let dy = -2; dy <= 2; dy++) for (let dx = -2; dx <= 2; dx++) { const q = P(x + dx, y + dy, z + dz); const d2 = (q[0]-p0[0])**2 + (q[1]-p0[1])**2 + (q[2]-p0[2])**2; if (Math.abs(d2 - 2) < 1e-6) sec[6 * i + k2++] = id(x + dx, y + dy, z + dz); }
      if (k2 !== 6) throw new Error('hcp 2nd shell ' + k2);
    }
    return { N, pos, sub, layer, nLayers: L, L, dim: 3, box: [L * 1.5, L * Math.sqrt(3) / 2, L * c / 2], hex: true, rows,
      shells: [{ tag: 'E1', z: 6, nb: out }, { tag: 'E1in', z: 6, nb: inP }, { tag: 'E2', z: 6, nb: sec }] };
  }
};
/* скільки підґраток для параметра порядку */
const NSUB = { chain: 2, square: 2, tri: 3, sc: 2, bcc: 2, fcc: 4, hcp: 2 };

class MC {
  constructor(key, L) {
    this.key = key; this.lat = LATTICES[key](L); this.N = this.lat.N; this.nSub = NSUB[key];
    const lat = this.lat;
    // сусіди для обміну: уся перша сфера (для ГЩП — і в площині, і між площинами)
    const ex = lat.shells.filter(s => s.tag !== 'E2');
    this.zEx = ex.reduce((a, s) => a + s.z, 0);
    this.nbEx = new Int32Array(this.N * this.zEx);
    for (let i = 0; i < this.N; i++) { let m = 0; for (const s of ex) for (let k = 0; k < s.z; k++) this.nbEx[i * this.zEx + m++] = s.nb[i * s.z + k]; }
    this.subSize = new Float64Array(this.nSub);
    for (let i = 0; i < this.N; i++) this.subSize[lat.sub[i]]++;
    this.s = new Uint8Array(this.N);
    this.acc = 0; this.tries = 0; this.time = 0;
  }
  setEnergies(E) {                           // E = {E1, E1in, E2}
    this.E = E;
    this.act = this.lat.shells.map(s => ({ E: E[s.tag] || 0, z: s.z, nb: s.nb })).filter(s => s.E !== 0);
  }
  /* старт: 'random' — гарт із T = ∞; 'ordered' — атоми A спершу на вузли з меншим рангом rankOf(i) */
  init(c, mode, rankOf) {
    const N = this.N, nA = Math.round(c * N), s = this.s;
    const order = Array.from({ length: N }, (_, i) => i);
    for (let i = N - 1; i > 0; i--) { const j = (mcRnd() * (i + 1)) | 0; const t = order[i]; order[i] = order[j]; order[j] = t; }
    if (Array.isArray(rankOf)) { const r = rankOf, sub = this.lat.sub; rankOf = i => r[sub[i]]; }   // ранги за підґратками
    if (mode === 'ordered' && rankOf) order.sort((a, b) => rankOf(a) - rankOf(b));
    s.fill(0); for (let k = 0; k < nA; k++) s[order[k]] = 1;
    this.nA = nA; this.c = nA / N; this.time = 0;
    this.Etot = this.totalEnergy();
  }
  /* зміна складу посеред прогону: |ΔN_A| випадково вибраних атомів одного сорту стають атомами іншого
     (миттєве «легування»); решта конфігурації, а з нею домени і час, зберігаються */
  setComposition(c) {
    const N = this.N, nA = Math.round(c * N), s = this.s, d = nA - this.nA;
    if (d === 0) return;
    const from = d > 0 ? 0 : 1, idx = [];
    for (let i = 0; i < N; i++) if (s[i] === from) idx.push(i);
    const k = Math.min(Math.abs(d), idx.length);
    for (let m = 0; m < k; m++) { const j = m + ((mcRnd() * (idx.length - m)) | 0); const t = idx[m]; idx[m] = idx[j]; idx[j] = t; s[idx[m]] ^= 1; }
    this.nA = nA; this.c = nA / N;
    this.Etot = this.totalEnergy();
  }
  local(i) {
    const s = this.s, si = s[i]; let e = 0;
    for (const sh of this.act) {
      const z = sh.z, nb = sh.nb, o = i * z; let u = 0;
      for (let k = 0; k < z; k++) u += s[nb[o + k]] ^ si;
      e += sh.E * u;
    }
    return e;
  }
  totalEnergy() { let e = 0; for (let i = 0; i < this.N; i++) e += this.local(i); return e / 2; }
  attempt(i, j, beta) {
    const s = this.s;
    if (s[i] === s[j]) return;
    this.tries++;
    const before = this.local(i) + this.local(j);
    s[i] ^= 1; s[j] ^= 1;
    const dE = this.local(i) + this.local(j) - before;
    if (dE <= 0 || mcRnd() < Math.exp(-dE * beta)) { this.Etot += dE; this.acc++; }
    else { s[i] ^= 1; s[j] ^= 1; }
  }
  /* один крок Монте-Карло (MCS) = N спроб обміну */
  sweep(T, global) {
    const N = this.N, beta = 1 / Math.max(T, 1e-9), z = this.zEx, nb = this.nbEx;
    if (global) for (let n = 0; n < N; n++) this.attempt((mcRnd() * N) | 0, (mcRnd() * N) | 0, beta);
    else for (let n = 0; n < N; n++) { const i = (mcRnd() * N) | 0; this.attempt(i, nb[i * z + ((mcRnd() * z) | 0)], beta); }
    this.time++;
  }
  /* частки атомів A на підґратках */
  subFractions() {
    const p = new Float64Array(this.nSub), sub = this.lat.sub, s = this.s;
    for (let i = 0; i < this.N; i++) p[sub[i]] += s[i];
    for (let k = 0; k < this.nSub; k++) p[k] /= this.subSize[k];
    return p;
  }
  /* параметр дальнього порядку в тих самих означеннях, що й у Брегга–Вільямса */
  /* частки A на двох класах вузлів, заданих масивом 0/1 */
  patternEta(P) {
    const s = this.s; let a0 = 0, n0 = 0, a1 = 0, n1 = 0;
    for (let i = 0; i < this.N; i++) if (P[i]) { a1 += s[i]; n1++; } else { a0 += s[i]; n0++; }
    return Math.abs(a0 / n0 - a1 / n1);
  }
  order() {
    const p = this.subFractions(), c = this.c;
    if (this.lat.rows) {                      // ГЩП: шари (уздовж c) і ряди (у площині, три орієнтації)
      const layers = Math.abs(p[0] - p[1]);
      let rows = 0, ri = 0;
      this.lat.rows.forEach((P, k) => { const v = this.patternEta(P); if (v > rows) { rows = v; ri = k; } });
      return { eta: Math.max(layers, rows), layers, rows, rowsIdx: ri, p };
    }
    if (this.nSub === 2) return { eta: Math.abs(p[0] - p[1]), p };
    if (this.nSub === 3) { let m = 0; for (const q of p) m = Math.max(m, Math.abs(q - c)); return { eta: m / (2 / 3), p }; }
    // ГЦК: ψ_z, ψ_y, ψ_x — три компоненти хвилі концентрації; L1₀ має одну ненульову, L1₂ — три однакові
    const ps = [(p[0] + p[1] - p[2] - p[3]) / 4, (p[0] + p[2] - p[1] - p[3]) / 4, (p[0] + p[3] - p[1] - p[2]) / 4].map(Math.abs).sort((a, b) => b - a);
    const L12 = (ps[0] + ps[1] + ps[2]) * 4 / 3, L10 = 2 * ps[0];
    // підпис лише коли картина однозначна: інакше — невпорядкований або багатодоменний стан
    const r = ps[0] > 0 ? ps[1] / ps[0] : 0;
    // одна хвиля при c далеко від ½ — це не L1₀; середні заселеності підґраток не визначають просторового періоду,
    // тому тип структури тут не називаємо (D0₂₂ чи довгоперіодну укладку можна було б підтвердити лише структурним фактором)
    const kind = ps[0] < 0.1 ? '—' : r > 0.75 ? 'L1₂' : r < 0.35 ? (Math.abs(c - 0.5) > 0.1 ? '1ψ' : 'L1₀') : '?';
    return { eta: Math.max(L12, L10), kind, L12, L10, p };
  }
  /* частка різнойменних пар найближчих сусідів і параметр ближнього порядку Каулі */
  sro() {
    const s = this.s, z = this.zEx, nb = this.nbEx; let u = 0;
    for (let i = 0; i < this.N; i++) for (let k = 0; k < z; k++) u += s[i] ^ s[nb[i * z + k]];
    const P = u / (this.N * z), c = this.c;
    return { P, alpha: 1 - P / (2 * c * (1 - c)) };
  }
}

if (typeof module !== 'undefined') module.exports = { MC, LATTICES, NSUB, mcSeed, mcRnd };


/* ============================================================
   ІНТЕРФЕЙС МОДЕЛІ 9.1 · МОНТЕ-КАРЛО + БРЕГГ–ВІЛЬЯМС
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = { a: '#0066cc', T0: '#1d1d1f', Ts: '#c2410c', th: '#1d8348', dim: '#86868b', sp: '#b7791f', p: '#7c5fb8', o: '#c2410c', alt: '#b7791f' };
const PD_COLORS = [[251, 251, 253], [188, 214, 240], [243, 217, 179], [230, 169, 120], [207, 194, 235]];

const LAT_L = { chain: [256, 512, 1024, 2048, 4096], square: [32, 48, 64, 96, 128], tri: [30, 48, 60, 90, 120], sc: [8, 10, 12, 16, 20], bcc: [6, 8, 10, 12, 14], fcc: [4, 6, 8, 10, 12], hcp: [8, 10, 12, 16, 20] };
const LAT_LDEF = { chain: 1, square: 2, tri: 2, sc: 2, bcc: 2, fcc: 2, hcp: 2 };
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];          // множник темпу показу
const SPEED_BASE = 5;                                // 1× = 5 кроків Монте-Карло на кадр
let speedAcc = 0;
function speedSteps() {                              // ціла кількість кроків на цей кадр
  speedAcc += SPEEDS[state.speedIdx] * SPEED_BASE;
  const k = Math.floor(speedAcc); speedAcc -= k; return k;
}

const PREC = [{ neq: 120, nme: 240 }, { neq: 300, nme: 600 }, { neq: 800, nme: 1600 }];
const SCAN_N = 24;

const STRUCT_INFO = {
  chain: 'Ланцюжок із періодичними межами (п. 3.1), z = 2. Брегг–Вільямс дає перехід при T₀ = |E_I|, але в 1D справжнього фазового переходу немає: Монте-Карло показує, що порядок руйнується антифазними межами за будь-якої T > 0. Картинка — просторово-часова діаграма: рядок за рядком, униз — час.',
  square: 'Квадратна ґратка (п. 3.2), z = 4, шахове впорядкування при c = ½. Задача точно розв\'язана Онзагером: k_BT_c = 1.135|E_I| проти 2|E_I| у Брегга–Вільямса. Друга сфера — 4 сусіди по діагоналі.',
  tri: 'Трикутна ґратка (п. 3.3), z = 6. Ґратка фрустрована: при c = ½ на трикутнику не можна зробити всі зв\'язки різнойменними. При c = ⅓ (⅔) атоми меншості займають одну з трьох підґраток (√3×√3). Кольори доменів — котра з трьох підґраток зайнята.',
  sc: 'Проста кубічна ґратка (п. 3.4), z = 6, впорядкування типу NaCl. Еталон: 3D Ізінг, k_BT_c ≈ 2.256|E_I|. Показано один шар куба.',
  bcc: 'ОЦК (п. 3.5), z = 8, надструктура B2 (β-латунь CuZn, NiAl, FeCo). Перехід другого роду; еталон 3D Ізінга k_BT_c ≈ 3.177|E_I|. Шари чергуються: вершини кубів і їхні центри.',
  fcc: 'ГЦК (п. 3.6), z = 12. Конкурують L1₂ (AuCu₃: c = ¼ і ¾) і L1₀ (AuCu: c = ½). Ґратка фрустрована, переходи першого роду; Брегг–Вільямс для L1₀ хибно дає другий рід і завищує T₀ більш ніж удвічі. Шари z = 0, ½, 1, …',
  hcp: 'ГЩП (п. 3.7), z = 12: 6 сусідів у базисній площині і 6 у сусідніх. Порівнюються два типи порядку AB: шари A і B уздовж осі c (Смирнов § 28) і ряди A і B у базисній площині (три орієнтації). При однакових зв\'язках (κ = 1) шаруватого порядку в середньому полі немає, але вигідніші ряди: T₀ = 1 + κ + 3E_II проти 3(1 − κ − E_II) для шарів. При E_II = 0 основний стан рядів вироджений; невелике E_II > 0 (п. 4) це знімає.'
};
const STRUCT_OPTIONS = Object.entries(STRUCTURES).filter(([, s]) => !s.hidden).map(([k, s]) => ({ value: k, label: s.label, description: STRUCT_INFO[k] }));
const DYN_OPTIONS = [
  { value: 'local', label: 'Обмін сусідів (кінетика)', description: 'Обмінний механізм: випадковий атом міняється місцями з випадковим найближчим сусідом іншого сорту, прийняття за Метрополісом. Склад зберігається, атоми рухаються лише локально — це справжня кінетика впорядкування: ростуть антифазні домени, біжать концентраційні хвилі.' },
  { value: 'global', label: 'Обмін будь-яких A–B (рівновага)', description: 'Міняються місцями два випадкові атоми з будь-яких вузлів. Рівновага (той самий розподіл Больцмана) така сама, але встановлюється набагато швидше, бо не треба чекати дифузії. Саме так працює сканування за температурою.' }
];
const INIT_OPTIONS = [
  { value: 'random', label: 'Хаос (гарт із T = ∞)', description: 'Атоми A розкладено по вузлах випадково, як у невпорядкованому сплаві. Після гарту нижче T₀ упорядкування починається одночасно в багатьох місцях — утворюються антифазні домени.' },
  { value: 'ordered', label: 'Ідеальний порядок', description: 'Атоми A спершу займають «свої» підґратки надструктури, яку дає Брегг–Вільямс для цього складу (B2, L1₂, L1₀, √3×√3), решта — випадково. Зручно для нагрівання: один домен, без антифазних меж.' }
];

const PRESETS = {
  brass: { key: 'bcc', c: 0.5, T: 2.4, E2: 0, kappa: 1, dyn: 'local', init: 'random', view: 'dom', note: 'β-латунь (п. 3.5): ОЦК, c = ½. Гарт до T = 2.4: з хаосу виростають антифазні домени B2 (колір «Домени»). Сканування «нагрівання» дає пік c_V при T ≈ 3.0 (L = 10) проти T₀ = 4 у Брегга–Вільямса; для нескінченної ґратки T_c ≈ 3.18.' },
  onsager: { key: 'square', c: 0.5, T: 1.0, E2: 0, kappa: 1, dyn: 'local', init: 'random', view: 'dom', note: 'Квадратна ґратка (п. 3.2), c = ½. Точний розв\'язок Онзагера дає T_c = 1.135 — зелена крива на панелях v і vi. Запустіть «нагрівання з порядку»: точки МК лягають на точну криву, а не на Брегга–Вільямса.' },
  chain: { key: 'chain', c: 0.5, T: 0.5, E2: 0, kappa: 1, dyn: 'global', init: 'ordered', view: 'dom', note: 'П. 3.1: старт з ідеального порядку, T = 0.5. Брегг–Вільямс обіцяє η = 0.96, але в 1D порядок розпадається на антифазні домени (смуги на просторово-часовій діаграмі), і η МК → 0. Спробуйте c = 0.4 — те саме.' },
  tri: { key: 'tri', c: 1 / 3, T: 0.55, E2: 0, kappa: 1, dyn: 'local', init: 'random', view: 'dom', note: 'Трикутна ґратка (п. 3.3), c = ⅓: три типи доменів √3×√3 (три кольори). Пік c_V у МК ≈ 0.70 (L = 48), у Брегга–Вільямса T₀ = 1.36. Для c = ⅔ — кнопка точного складу під повзунком.' },
  aucu3: { key: 'fcc', c: 0.25, T: 0.8, E2: 0, kappa: 1, dyn: 'local', init: 'random', view: 'dom', note: 'AuCu₃ (п. 3.6): ГЦК, c = ¼. Чотири варіанти домену L1₂ (атом меншості у вершині куба — одній з чотирьох). У МК η стрибає біля T ≈ 0.9, у Брегга–Вільямса — при 1.64. При E_II = 0 основний стан вироджений (L1₂ ≡ D0₂₂ за енергією), тож η при низьких T часто ⅔ або ½; E_II = 0.2 дає чистий L1₂.' },
  aucu: { key: 'fcc', c: 0.5, T: 0.8, E2: 0, kappa: 1, dyn: 'local', init: 'random', view: 'dom', note: 'AuCu (п. 3.6): ГЦК, c = ½, L1₀ — шари A і B уздовж однієї з трьох осей (три кольори, відтінок — зсув шарів). У МК пік c_V і стрибок η при T ≈ 0.93, у Брегга–Вільямса — неперервний перехід при 2.' },
  ag: { key: 'square', c: 0.35, T: 1.5, E2: 1.5, kappa: 1, dyn: 'local', init: 'random', view: 'atoms', note: 'Модель Абакумова–Гусака (п. 4) у 2D, як у статті: −E_I/E_II = ⅔, c = 0.35. Спершу утворюється впорядкована B2-фаза, потім з неї виділяються острівці невпорядкованої фази A2, збідненої на A, і укрупнюються.' },
  hcp: { key: 'hcp', c: 0.5, T: 0.6, E2: 0, kappa: 1, dyn: 'local', init: 'random', view: 'dom', note: 'ГЩП (п. 3.7), κ = 1 — усі 12 сусідів однакові. Шаруватий порядок за Смирновим тут неможливий, але ряди A і B у базисній площині дають енергію −4 проти −3 у шарів: саме вони й виникають. Зменшіть κ нижче ½ — вигіднішими стануть шари.' }
};

const SCEN_LABELS = { brass: 'β-латунь · ОЦК', onsager: '2D · Онзагер', chain: '1D · чи є перехід?', tri: 'Трикутна ⅓', aucu3: 'AuCu₃ · L1₂', aucu: 'AuCu · L1₀', ag: 'Абакумов–Гусак', hcp: 'ГЩП' };
const SCEN_OPTIONS = Object.keys(PRESETS).map(k => ({ value: k, label: SCEN_LABELS[k], description: PRESETS[k].note }))
  .concat([{ value: 'custom', label: 'Власні параметри', description: 'Ґратку, динаміку, початок, L, E_II, κ або склад змінено вручну. Оберіть інший сценарій, щоб повернутися до готового досліду.' }]);

const PARAM_INFO = {
  c: { title: 'c · склад', desc: 'Частка атомів A. Під час обміну зберігається точно: атоми лише міняються місцями. До «Старт» зміна c створює новий початковий стан. Під час прогону (повзунок або клік на фазовій діаграмі) випадково вибрані атоми одного сорту замінюються атомами іншого, як при миттєвому легуванні: домени і час зберігаються, а система далі релаксує до нового складу.', formula: '\\eta_{\\max} = \\min\\Bigl(\\frac{c}{\\nu},\\ \\frac{1-c}{1-\\nu}\\Bigr)', notes: ['Стехіометрія: ½ (B2, NaCl, L1₀), ¼ і ¾ (L1₂), ⅓ і ⅔ (трикутна)'] },
  T: { title: 'T · температура', desc: 'В одиницях |E_I|/k_B. Можна змінювати під час прогону (повзунок або клік на фазовій діаграмі) — так роблять гарт і відпал. Імовірність обміну за Метрополісом — min(1, e^(−ΔE/k_BT)).', formula: 'W = \\min\\bigl(1,\\ e^{-\\Delta E/k_BT}\\bigr)', notes: [] },
  L: { title: 'L · розмір', desc: 'Кількість елементарних комірок уздовж ребра (періодичні межі). Число вузлів: 1D — L, 2D — L², ПК — L³, ОЦК — 2L³, ГЦК — 4L³, ГЩП — L³ (L шарів). Змінюється лише до «Старт».', notes: ['Для трикутної ґратки L кратне 3', 'Великі 3D-ґратки — повільніше'] },
  E2: { title: 'E_II · друга координаційна сфера', desc: 'Енергія змішування для других сусідів у одиницях |E_I|. Другі сусіди (крім шарів ГЩП) лежать на тій самій підґратці, тому E_II > 0 підсилює порядок і водночас схильність до розпаду (модель Абакумова–Гусака, п. 4). Змінюється лише до «Старт».', formula: 'E = E_{\\rm I}N^{\\rm I}_{AB} + E_{\\rm II}N^{\\rm II}_{AB}', notes: ['Стаття Li et al. (2026): E_II/|E_I| = 1.5', 'ГЩП: друга сфера — 6 вузлів на відстані a√2 у сусідніх площинах; для рядів вони всі на своїй підґратці (E_II > 0 підсилює ряди і знімає їхнє виродження), для шарів — на чужій (послаблює шари)'] },
  kappa: { title: 'κ · анізотропія ГЩП', desc: 'Відношення енергії змішування в базисній площині до міжплощинної (обидві — перша координаційна сфера; другу сферу задає окремо E_II). Для шаруватого порядку зв\'язки в площині працюють проти нього, для рядів — допомагають.', formula: 'T_0^{\\text{шари}} = 12(1-\\kappa)c(1-c),\\quad T_0^{\\text{ряди}} = 4(1+\\kappa)c(1-c)', notes: ['κ > ½: вигідніші ряди, κ < ½: шари', 'Одиниці |E_I|/k_B'] },
  speed: { title: 'Швидкість часу', desc: '1× — 5 кроків Монте-Карло на кадр. Скільки кроків Монте-Карло (MCS, N спроб обміну кожен) виконується між оновленнями екрана. Розрахунок за кадр обмежено ~30 мс.', notes: [] },
  leg_T0: { title: 'T₀(c) · Брегг–Вільямс', desc: 'Найвища температура, за якої однорідний сплав складу c має мінімум вільної енергії при η ≠ 0 (без кореляцій).', notes: [] },
  leg_Ts: { title: 'T*(c) · межа стійкості безладу', desc: 'Нижче T* стан η = 0 стає максимумом f. Для переходу другого роду збігається з T₀.', formula: 'T^* = -\\frac{2a_E\\,c(1-c)}{\\nu(1-\\nu)}', notes: [] },
  leg_MC: { title: 'T_peak · пік c_V у Монте-Карло', desc: 'Положення максимуму теплоємності в останньому скануванні. Це оцінка температури переходу для скінченної ґратки, а не сама T_c: справжній перехід підтверджує лише те, що пік загострюється і стабілізується зі зростанням L. У 1D пік є, а переходу немає.', notes: ['Для 1D не наноситься'] }
};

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
  let val = value, isDisabled = false; const items = [];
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
  trigger.addEventListener('click', () => { if (isDisabled) return; panel.hidden ? open() : close(); });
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
  return { element: root, setValue(v) { val = v; sync(); }, setDisabled(f) { isDisabled = !!f; root.classList.toggle('cs-disabled', isDisabled); if (isDisabled) close(); } };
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


/* ============================================================
   СТАН
   ============================================================ */
const state = {
  key: 'bcc', scen: 'brass', paramsLocked: false, c: 0.5, T: 2.4, E2: 0, kappa: 1, Lidx: 2, dyn: 'local', init: 'random', speedIdx: 3,
  view: 'dom', dim3: '3d', show3d: 'edge', gView: 'f', thView: 'cv', kinView: 'eta', prec: 1, layerIdx: 0,
  running: false, needs: true, model: null, Ttop: 5, pd: null, th: null,
  sim: null, series: null, live: null, kymo: null, layers: [], scan: null, scans: []
};
const Lval = () => LAT_L[state.key][state.Lidx];

/* ============================================================
   ТЕОРІЯ БРЕГГА–ВІЛЬЯМСА (фазова діаграма, f(η), g(c), η(T))
   ============================================================ */
function makeModel() {
  return makeBW({ key: state.key, E2: state.E2, kappa: state.key === 'hcp' ? state.kappa : 1 });
}
function computeTtop(m) {
  let t = 0;
  for (const c of [0.5, 0.35, 0.65, ...m.S.cs]) t = Math.max(t, m.T0(c));
  t = Math.max(t, m.A11 + m.A12 + m.A22);
  if (!(t > 0.05)) t = 2;
  const raw = 1.15 * t, step = Math.pow(10, Math.floor(Math.log10(raw))) / 10;
  return Math.ceil(raw / step) * step;
}
function rebuildTheory() {
  const m = makeModel();
  state.model = m; state.Ttop = computeTtop(m);
  const sl = $('T_slider'); sl.max = state.Ttop; sl.step = (state.Ttop / 500).toPrecision(2);
  if (state.T > state.Ttop) state.T = 0.75 * state.Ttop;
  const nT = 100, nc = 161, cs = new Float64Array(nc);
  for (let i = 0; i < nc; i++) cs[i] = 0.005 + 0.99 * i / (nc - 1);
  const T0line = { c: [], T: [] };
  for (let k = 0; k <= 60; k++) { const c = 0.01 + 0.98 * k / 60; T0line.c.push(c); T0line.T.push(m.T0(c, state.Ttop)); }
  state.pd = { nT, nc, cs, cls: new Uint8Array(nT * nc).fill(255), row: 0, done: false, T0line, Ttop: state.Ttop };
  computeTheory();
}
function pdRow(k) {
  const pd = state.pd, m = state.model, nc = pd.nc, T = pd.Ttop * (k + 0.5) / pd.nT;
  const g = new Float64Array(nc), eta = new Float64Array(nc), vv = new Uint8Array(nc);
  for (let i = 0; i < nc; i++) { const r = m.eqEta(pd.cs[i], T, 64); g[i] = r.f; eta[i] = r.eta; vv[i] = r.v; }
  const row = pd.cls.subarray(k * nc, (k + 1) * nc);
  for (let i = 0; i < nc; i++) row[i] = Math.abs(eta[i]) > 1e-3 ? (vv[i] ? 4 : 1) : 0;
  for (const [a, b] of twoPhase(pd.cs, g)) for (let i = a + 1; i < b; i++) {
    const same = i > 0 && i < nc - 1 && vv[i - 1] === vv[i] && vv[i + 1] === vv[i];
    row[i] = (same && g[i + 1] - 2 * g[i] + g[i - 1] < 0) ? 3 : 2;
  }
}
function pdStep(budget) {
  const pd = state.pd; if (!pd || pd.done) return false;
  const t0 = performance.now();
  while (pd.row < pd.nT && performance.now() - t0 < budget) pdRow(pd.row++);
  if (pd.row >= pd.nT) pd.done = true;
  return true;
}
/* усе теоретичне, що залежить від c (криві за T) */
function computeTheory() {
  const m = state.model, c = state.c;
  const T0 = m.T0(c, state.Ttop), Ts = m.Tstar(c);
  let order = 'none', jump = null, vT0 = 0;
  if (T0 > 0 && Number.isFinite(T0)) {
    const qb = m.eqEta(c, T0 * (1 - 1e-6)); vT0 = qb.v;
    if (Math.abs(qb.eta) > 0.02) { order = 'I'; jump = { deta: qb.eta, q: m.energyOf(c, { eta: 0, v: 0 }) - m.energyOf(c, qb) }; }
    else { order = 'II'; const h = T0 * 2e-4, E = t => m.energyOf(c, m.eqEta(c, t)); jump = { dcv: (E(T0 - h) - E(T0 - 2 * h)) / h }; }
  }
  const nT = 300, T = [], eta = [], e = [], vArr = [];
  for (let k = 0; k < nT; k++) { const t = state.Ttop * (k + 0.5) / nT, q = m.eqEta(c, t); T.push(t); eta.push(q.eta); e.push(m.energyOf(c, q)); vArr.push(Math.abs(q.eta) > 1e-3 ? (q.v || 0) : -1); }
  // для ГЦК/ГЩП — окремі криві η(T) кожної надструктури: МК-показник з фіксованою назвою порівнюється з теорією тієї ж надструктури
  const sub = m.mix ? m.subs.map(sm => T.map(t => Math.abs(sm.eqEta(c, t).eta))) : null;
  const cv = e.map((v, k) => k === 0 ? NaN : (v - e[k - 1]) / (T[k] - T[k - 1]));
  // точний розв'язок Онзагера (квадратна ґратка, c = ½, лише перша сфера): Ізінг з J = |E_I|/2
  let exact = null;
  if (state.key === 'square' && Math.abs(c - 0.5) < 1e-9 && state.E2 === 0) {
    const eEx = T.map(t => -(1 + (-exactU(2 * t) / 2)));        // e = −2·P_AB, P_AB = (1 + ⟨ss'⟩_F)/2
    exact = { eta: T.map(t => exactM(2 * t)), e: eEx, cv: eEx.map((v, k) => k === 0 ? NaN : (v - eEx[k - 1]) / (T[k] - T[k - 1])), Tc: TC_ISING / 2, name: 'Онзагера', short: 'Онзагер' };
  }
  // точний розв'язок для ланцюжка (1D Ізінг, J = |E_I|/2): e = −(1 + th x)/2, c_V = x²/ch²x, x = 1/(2T); η = 0 при будь-якій T > 0
  if (state.key === 'chain' && Math.abs(c - 0.5) < 1e-9 && state.E2 === 0) {
    const x = T.map(t => 1 / (2 * t));
    // скінченне кільце з L вузлів: ⟨s₀s_r⟩ = (t^r + t^(L−r))/(1 + t^L), t = th(|E_I|/2T)  ⇒  √⟨η²⟩ = √((1/L)·Σ_r ⟨s₀s_r⟩)
    const L = Lval();
    // сума в замкненій формі: Σ_r ⟨s₀s_r⟩ = (1 + t)/(1 − t) · (1 − t^L)/(1 + t^L); 1 − t і t^L рахуємо стійко (без втрати точності при t → 1 і великих L)
    const rms = T.map(tt => { const x = 1 / (2 * tt), t = Math.tanh(x), omt = 2 / (Math.exp(2 * x) + 1), lt = L * Math.log1p(-omt), tL = Math.exp(lt), omtL = -Math.expm1(lt);
      const ratio = omt > 0 ? omtL / omt : L;   // (1 − t^L)/(1 − t) → L при t → 1
      return Math.min(1, Math.sqrt((1 + t) * ratio / (1 + tL) / L)); });
    const xi = tt => -1 / Math.log(Math.tanh(1 / (2 * tt)));
    exact = { rms, xi, L, eta: T.map(() => 0), e: x.map(q => -(1 + Math.tanh(q)) / 2), cv: x.map(q => q * q / Math.cosh(q) ** 2), Tc: null, name: 'для ланцюжка (1D модель Ізінга, Ising 1925, трансфер-матриця; виведення — у документації, розд. vii.5; максимум c<sub>V</sub> ≈ 0.44 при T ≈ 0.42 — не перехід)', short: 'точний 1D розв\'язок' };
  }
  state.th = { T0, Ts, order, jump, vT0, curve: { T, eta, e, cv, vArr, sub }, exact };
  computeTheoryT();
}
/* те, що залежить і від T: g(c), f(η) */
function computeTheoryT() {
  const m = state.model, c = state.c, T = state.T, th = state.th;
  th.r = m.eqEta(c, T);
  th.vShow = Math.abs(th.r.eta) > 1e-3 ? th.r.v : th.vT0;
  const gc = m.gCurve(T, 201);
  th.gc = gc; th.tp = twoPhase(gc.c, gc.g);
  th.g0 = Array.from(gc.c, x => m.variant(0).f(x, 0, T));
  let ph = { kind: Math.abs(th.r.eta) > 1e-3 ? 'ord' : 'dis' };
  for (const [a, b] of th.tp) if (c > gc.c[a] && c < gc.c[b]) {
    ph = { kind: 'two', c1: gc.c[a], c2: gc.c[b], e1: gc.eta[a], e2: gc.eta[b], v1: gc.v[a], v2: gc.v[b] };
    const i = Math.round((c - gc.c[0]) / (gc.c[1] - gc.c[0]));
    if (i > 0 && i < gc.c.length - 1 && gc.v[i - 1] === gc.v[i] && gc.v[i + 1] === gc.v[i]) ph.unstable = gc.g[i + 1] - 2 * gc.g[i] + gc.g[i - 1] < 0;
  }
  th.phase = ph;
}
/* рівноважна енергія Брегга–Вільямса при поточних c, T: для двофазного стану — правило важеля */
function eqEnergyBW() {
  const m = state.model, th = state.th, ph = th.phase, c = state.c;
  if (ph.kind !== 'two') return { e: m.energyOf(c, th.r), two: false };
  const q1 = m.eqEta(ph.c1, state.T), q2 = m.eqEta(ph.c2, state.T), w2 = (c - ph.c1) / (ph.c2 - ph.c1);
  return { e: (1 - w2) * m.energyOf(ph.c1, q1) + w2 * m.energyOf(ph.c2, q2), two: true, w2 };
}
/* точні величини 2D Ізінга (J = k_B = 1), як у моделях 1.2–1.3 */
const TC_ISING = 2 / Math.log(1 + Math.SQRT2);
function agm(a, b) { for (let i = 0; i < 60 && Math.abs(a - b) > 1e-15 * a; i++) { const an = (a + b) / 2; b = Math.sqrt(a * b); a = an; } return a; }
function ellK(k) { return Math.PI / (2 * agm(1, Math.sqrt(Math.max(0, 1 - k * k)))); }
function exactU(T) {
  if (T <= 1e-6) return -2;
  const K = 1 / T, th = Math.tanh(2 * K), k = Math.min(2 * Math.sinh(2 * K) / Math.cosh(2 * K) ** 2, 1 - 1e-16);
  return -(1 / th) * (1 + (2 / Math.PI) * (2 * th * th - 1) * ellK(k));
}
function exactM(T) { if (T >= TC_ISING) return 0; if (T <= 1e-6) return 1; return Math.pow(1 - Math.pow(Math.sinh(2 / T), -4), 0.125); }

/* ============================================================
   МОНТЕ-КАРЛО
   ============================================================ */
function energiesMC() {
  return { E1: -1, E1in: state.key === 'hcp' ? -state.kappa : 0, E2: state.E2 };
}
/* надструктура, яку Брегг–Вільямс дає для цього складу при низькій T (варіант v і знак η) */
function expected() { const q = state.model.eqEta(state.c, 0.02 * state.Ttop); return { v: q.v || 0, sign: q.eta >= 0 ? 1 : -1, ord: Math.abs(q.eta) > 1e-3 }; }
/* ранг вузла для «ідеального порядку»: атоми A спершу займають вузли з меншим рангом */
function orderRank() {
  const ex = expected(), lat = state.sim.lat, sub = lat.sub;
  if (!ex.ord) return null;
  let r;
  if (state.key === 'tri') r = ex.sign > 0 ? [0, 1, 1] : [1, 0, 0];
  else if (state.key === 'fcc') r = ex.v === 1 ? [0, 0, 1, 1] : (ex.sign > 0 ? [0, 1, 1, 1] : [1, 0, 0, 0]);
  else if (state.key === 'hcp' && ex.v === 1) return i => lat.rows[2][i];
  else r = [0, 1];
  return i => r[sub[i]];
}
/* параметр порядку МК, який порівнюється з теорією: та сама надструктура, що в Брегга–Вільямса.
   Вибір фіксований для складу, а не за поточною конфігурацією, — тож показник не «перескакує» між формулами. */
function etaOf(o) {
  if (state.key === 'fcc') return expected().v === 1 ? o.L10 : o.L12;
  if (state.key === 'hcp') return expected().v === 1 ? o.rows : o.layers;
  return o.eta;
}
/* МК-параметр конкуруючої надструктури (ГЦК: L1₂ ↔ L1₀; ГЩП: шари ↔ ряди) — показуємо поруч, щоб не прогавити «чужий» порядок */
function eta2Of(o) {
  if (state.key === 'fcc') return expected().v === 1 ? o.L12 : o.L10;
  if (state.key === 'hcp') return expected().v === 1 ? o.layers : o.rows;
  return null;
}
/* виродження: T₀ двох надструктур при поточному c майже однакові (напр. ГЩП при κ ≈ ½) */
let _degKey = '', _deg = null;
function degeneracy() {
  const M = state.model; if (!M.mix) return null;
  const k = [state.key, state.c, state.E2, state.kappa].join('|');
  if (k === _degKey) return _deg;
  // критерій — енергії основних станів (T → 0); самі T₀ можуть збігатися й без виродження (ГЦК при c = ½ у БВ)
  // енергії ідеальних надструктур (η = η_max): точне виродження — рівність, «близькі» — різниця < 3 %
  const E = M.subs.map(m => { const [lo, hi] = m.etaRange(state.c); const es = [lo, hi].filter(x => Math.abs(x) > 1e-6).map(x => m.energy(state.c, x)); return es.length ? Math.min(...es) : NaN; });   // краї допустимого діапазону η зі знаком
  const T = M.subs.map(m => m.T0(state.c, state.Ttop));
  const d = Math.abs(E[0] - E[1]), sc = Math.max(Math.abs(E[0]), Math.abs(E[1]));
  _degKey = k; _deg = E.every(Number.isFinite) && d < 0.03 * sc ? { T, E, exact: d < 1e-9 * Math.max(1, sc) } : null;
  return _deg;
}
function rebuildSim() {
  const L = Lval();
  state.sim = new MC(state.key, L);
  state.sim.setEnergies(energiesMC());
  restartSim(state.init);
  // шари для 3D-перерізів
  const lat = state.sim.lat;
  state.layers = lat.dim === 3 ? Array.from(new Set(lat.layer)).sort((a, b) => a - b) : [0];
  state.layerIdx = Math.min(state.layerIdx, state.layers.length - 1);
  const sl = $('layer_slider'); sl.max = state.layers.length - 1; sl.value = state.layerIdx;
  $('layer_val').textContent = `${state.layerIdx + 1} / ${state.layers.length}`;
  syncDim3();
  $('L_val').textContent = `${L} · N = ${state.sim.N}`;
  updatePrecHint();
}
/* перемикачі «Шар | 3D» і «що показувати» — лише для об'ємних ґраток */
function syncDim3() {
  const is3 = state.sim && state.sim.lat.dim === 3, vol = is3 && state.dim3 === '3d';
  $('vbDim').hidden = !is3;
  $('vbLayer').hidden = !(is3 && state.dim3 === 'layer');
  $('vbShow').hidden = !vol;
  $('reset3dBtn').hidden = !vol;
  $('latCanvas').classList.toggle('rot3d', vol);
  document.querySelectorAll('#dimToggle button').forEach(b => b.classList.toggle('active', b.dataset.view === state.dim3));
  document.querySelectorAll('#showToggle button').forEach(b => b.classList.toggle('active', b.dataset.view === state.show3d));
  document.querySelectorAll('#viewToggle button').forEach(b => b.classList.toggle('active', b.dataset.view === state.view));
  renderLegend();
}
/* легенда під ґраткою: що означають кольори і що саме зараз показано */
function renderLegend() {
  const box = $('latLegend'); if (!box || !state.sim) return;
  const rgb = c => `rgb(${c[0]},${c[1]},${c[2]})`, sw = (c, t, ring) => `<span class="lg"><i style="background:${rgb(c)}${ring ? ';box-shadow:inset 0 0 0 1px #c7ced8' : ''}"></i>${t}</span>`;
  const k = state.key, nSub = state.sim.nSub, minor = state.c <= 0.5 ? 'A' : 'B';
  const is3 = state.sim.lat.dim === 3, vol = is3 && state.dim3 === '3d';
  let items = [], note = '';
  if (state.view === 'atoms') {
    items = vol && state.show3d === 'minor' ? [sw(minor === 'A' ? HUES[0] : [190, 198, 210], `атом ${minor} (меншість)`)]
      : [sw(HUES[0], 'атом A'), sw([214, 220, 230], 'атом B', true)];
  } else {
    if (nSub === 2 || k === 'hcp') { items = [sw(HUES[0], 'домен 1'), sw(HUES[1], 'домен 2 (антифазний)')]; if (k === 'hcp') note = 'шари або ряди — що зараз сильніше'; }
    else if (k === 'tri') items = [0, 1, 2].map(b => sw(HUES[b], `підґратка ${b + 1}`));
    else if (expected().v === 1) { items = ['x', 'y', 'z'].map((a, b) => sw(HUES[b], `шари A/B уздовж ${a}`)); note = 'блідий відтінок — зсунутий варіант'; }
    else items = [0, 1, 2, 3].map(b => sw(HUES[b], `варіант ${b + 1}`));
    items.push(sw(BG, 'межа / безлад', true));
    note = (note ? note + ' · ' : '') + 'яскравість — ступінь порядку';
  }
  const what = vol ? { edge: 'показано лише вузли на межах доменів', minor: `показано лише атоми меншості (${minor})`, all: 'показано всі вузли' }[state.show3d] : '';
  const hint = vol ? 'перетягніть — обертання, коліщатко — масштаб' : '';
  box.innerHTML = items.join('') + (note || what || hint ? `<span class="lg-note">${[what, note, hint].filter(Boolean).join(' · ')}</span>` : '');
}
function restartSim(mode) {
  const s = state.sim;
  s.init(state.c, mode, mode === 'ordered' ? orderRank() : null);
  s.acc = 0; s.tries = 0;
  state.series = { t: [], T: [], c: [], eta: [], eta2: [], e: [], sro: [], E2: [], kappa: [] };
  state.kymo = state.key === 'chain' ? { rows: [], cap: 260 } : null;
  resetLive();
  record();
  state.needs = true;
}
function resetLive() { if (state.sim) { state.sim.acc = 0; state.sim.tries = 0; } state.live = { n: 0, skip: 20, se: 0, sn: 0, sn2: 0, ss: 0, T: state.T }; }
function record() {
  const s = state.sim, o = s.order(), sr = s.sro(), S = state.series, eta = etaOf(o), eta2 = eta2Of(o);
  S.t.push(s.time); S.T.push(state.T); S.c.push(s.c); S.eta.push(eta); S.eta2.push(eta2 ?? NaN); S.e.push(s.Etot / s.N); S.sro.push(sr.alpha);
  S.E2.push(state.E2); S.kappa.push(state.key === 'hcp' ? state.kappa : 1);
  if (S.t.length > 3000) for (const k of Object.keys(S)) S[k] = S[k].filter((_, i) => i % 2 === 0);
  state.lastOrder = o; state.lastSro = sr;
  const lv = state.live;
  if (lv.skip > 0) lv.skip--; else { if (lv.n === 0) lv.t0 = s.time; lv.n++; lv.se += s.Etot / s.N; lv.sn += eta; lv.sn2 += eta2 ?? 0; lv.ss += sr.alpha; }
  if (state.kymo) { state.kymo.rows.push(Uint8Array.from(s.s)); if (state.kymo.rows.length > state.kymo.cap) state.kymo.rows.shift(); }
}

/* сканування за температурою: при кожній T — врівноваження і вимірювання ⟨η⟩, ⟨e⟩, c_V = N·var(e)/T².
   Вимірювання ділиться на NB блоків: розкид блокових середніх дає похибку (±1 стандартна похибка).
   Один монотонний прохід з адаптивним кроком: де енергія між сусідніми точками змінюється сильно
   (тобто велика c_V — біля переходу), крок зменшується до ¼ базового, і там же подвоюється врівноваження.
   Повернень назад немає: кінетика лишається неперервною історією одного нагрівання чи охолодження. */
const NB = 5;
function scanRange() {
  const T0 = state.th.T0;
  const Tmax = Math.min(state.Ttop, 1.12 * (T0 > 0 && Number.isFinite(T0) ? T0 : state.Ttop / 1.15));
  return { Tmin: 0.12 * Tmax, Tmax };
}
/* характерний масштаб енергії переходу: різниця між упорядкованим і невпорядкованим станом БВ */
function scanEnergyScale() {
  const M = state.model, c = state.c, q = M.eqEta(c, 0.02 * state.Ttop);
  const d = Math.abs(M.energyOf(c, q) - M.energyOf(c, { eta: 0, v: q.v || 0 }));
  return d > 0.05 ? d : 0.5;
}
function startScan(dir) {
  const { Tmin, Tmax } = scanRange(), h0 = (Tmax - Tmin) / (SCAN_N - 1);
  restartSim(dir === 'heat' ? 'ordered' : 'random');
  const P = PREC[state.prec];
  state.scan = { dir, Tmin, Tmax, h0, h: h0, T: dir === 'heat' ? Tmin : Tmax, de: scanEnergyScale() / 24, k: 0, n: 0, neq0: P.neq, neq: P.neq, nme: P.nme, pass: 1, pts: [], blk: newBlocks(), L: Lval(), N: state.sim.N };
  state.T = state.scan.T; syncControls(); computeTheoryT(); resetLive();
  state.running = true; state.paramsLocked = true; updatePill();
}
function newBlocks() { return Array.from({ length: NB }, () => ({ n: 0, se: 0, se2: 0, sn: 0, sn2: 0, ss: 0, ns: 0 })); }
/* c_V = N·Var(e)/T² з УСІЄЇ вибірки (дисперсія всередині блоків + розкид блокових середніх);
   похибка — блоковий jackknife: перерахунок без кожного з блоків по черзі */
function cvJackknife(B, N, T) {
  const cvOf = bs => { let n = 0, s1 = 0, s2 = 0; for (const b of bs) { n += b.n; s1 += b.se; s2 += b.se2; } const m = s1 / n; return N * Math.max(0, s2 / n - m * m) / (T * T); };
  const full = cvOf(B), k = B.length;
  if (k < 2) return [full, 0];
  const jk = B.map((_, i) => cvOf(B.filter((__, j) => j !== i))), m = jk.reduce((a, b) => a + b, 0) / k;
  return [full, Math.sqrt((k - 1) / k * jk.reduce((a, b) => a + (b - m) ** 2, 0))];
}
function meanErr(v) { const n = v.length, m = v.reduce((a, b) => a + b, 0) / n; const sd = Math.sqrt(v.reduce((a, b) => a + (b - m) ** 2, 0) / Math.max(1, n - 1)); return [m, sd / Math.sqrt(n)]; }
function setScanT(T) { state.T = T; $('T_slider').value = T; $('T_val').textContent = T.toFixed(2); computeTheoryT(); resetLive(); }
/* наступна температура: крок обернено пропорційний зміні енергії на попередньому кроці */
function nextScanT(sc) {
  const p = sc.pts, n = p.length;
  let h = sc.h0;
  if (n >= 2) {
    const de = Math.abs(p[n - 1].e - p[n - 2].e), dT = Math.abs(p[n - 1].T - p[n - 2].T);
    const hWant = de > 1e-12 ? sc.de * dT / de : sc.h0;           // крок, на якому енергія зміниться на sc.de
    h = Math.max(sc.h0 / 4, Math.min(sc.h0, hWant, 1.6 * sc.h));     // не зростає різко: після піку виходимо плавно
  }
  sc.h = h; sc.pass = h < 0.7 * sc.h0 ? 2 : 1;
  sc.neq = sc.pass === 2 ? 2 * sc.neq0 : sc.neq0;                    // біля переходу релаксація повільніша
  return sc.dir === 'heat' ? sc.T + h : sc.T - h;
}
function scanStep(budget) {
  const sc = state.scan, s = state.sim, t0 = performance.now();
  while (performance.now() - t0 < budget) {
    const T = sc.T;
    s.sweep(T, sc.n % 2 === 0); sc.n++;   // чергуємо обмін будь-яких A–B і сусідів: перший швидко міняє склад ділянок, другий рухає межі доменів
    if (sc.n > sc.neq) {
      const b = sc.blk[Math.min(NB - 1, Math.floor((sc.n - sc.neq - 1) * NB / sc.nme))];
      const e = s.Etot / s.N; b.n++; b.se += e; b.se2 += e * e; const oo = s.order(); b.sn += etaOf(oo); b.sn2 += eta2Of(oo) ?? 0;
      if (sc.n % 4 === 0) { b.ss += s.sro().alpha; b.ns++; }
    }
    if (sc.n % 5 === 0) record();
    if (sc.n >= sc.neq + sc.nme) {
      const B = sc.blk.filter(b => b.n > 1);
      const [eta, deta] = meanErr(B.map(b => b.sn / b.n));
      const [eta2, deta2] = meanErr(B.map(b => b.sn2 / b.n));
      const [e, de] = meanErr(B.map(b => b.se / b.n));
      const [cv, dcv] = cvJackknife(B, s.N, T);
      const sro = B.reduce((a, b) => a + (b.ns ? b.ss / b.ns : 0), 0) / B.length;
      sc.pts.push({ T, eta, deta, eta2: state.model.mix ? eta2 : null, deta2, e, de, cv, dcv, sro, pass: sc.pass });
      sc.k++; sc.n = 0; sc.blk = newBlocks();
      const Tn = nextScanT(sc);
      if (Tn > sc.Tmax + 1e-9 || Tn < sc.Tmin - 1e-9) { finishScan(); return; }
      sc.T = Tn; setScanT(Tn);
    }
  }
}
/* пік c_V: гаусове згладжування з шириною, рівною найменшому кроку сітки (сітка нерівномірна, тож ваги — за відстанню по T) */
function smoothedPeak(pts) {
  const p = pts.slice().sort((a, b) => a.T - b.T);
  let h = Infinity; for (let k = 1; k < p.length; k++) h = Math.min(h, p[k].T - p[k - 1].T);
  if (!(h > 0 && Number.isFinite(h))) h = 0.05;
  const sm = p.map(q => { let w = 0, v = 0; for (const r of p) { const x = Math.exp(-0.5 * ((r.T - q.T) / h) ** 2); w += x; v += x * r.cv; } return v / w; });
  const k = sm.indexOf(Math.max(...sm));
  return { T: p[k].T };
}
function finishScan() {
  const sc = state.scan, pts = sc.pts.slice().sort((a, b) => a.T - b.T);
  const pk = smoothedPeak(pts);
  // зберігаємо до 4 сканувань: різні напрямки і різні L, щоб було видно залежність від розміру
  state.scans = state.scans.filter(x => !(x.dir === sc.dir && x.L === sc.L));
  state.scans.push({ dir: sc.dir, pts, Tpeak: pk.T, L: sc.L, N: sc.N, c: state.c });
  if (state.scans.length > 4) state.scans.shift();
  state.scan = null; state.running = false; updatePill(); state.needs = true;
}
/* T_peak останнього сканування нагріванням (або будь-якого) */
function mcPeakScan() { return state.scans.filter(x => x.dir === 'heat').pop() || state.scans[state.scans.length - 1] || null; }
function mcPeak() { const h = mcPeakScan(); return h ? h.Tpeak : null; }

/* ============================================================
   МАЛЮВАННЯ ҐРАТКИ
   ============================================================ */
const latOff = document.createElement('canvas');
const HUES = [[0, 102, 204], [194, 65, 12], [29, 131, 72], [124, 95, 184]];
const BG = [236, 239, 244];
const mix = (a, b, t) => [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t];
/* колір вузла: «Атоми» — сорт; «Домени» — локальний параметр порядку за сусідством (як LLRO у монографії § 6.3.1) */
/* домен вузла: мітка (який із варіантів надструктури) і сила локального порядку 0…1 */
function siteDomain(i, kindL10) {
  const sim = state.sim, s = sim.s, lat = sim.lat, sh = lat.shells[0], z = sh.z, nb = sh.nb, o = i * z;
  if (lat.rows) {                                        // ГЩП: клас вузла за сильнішим типом порядку (шари або ряди)
    const o2 = state.lastOrder || sim.order(), useRows = o2.rows > o2.layers;
    const P = useRows ? lat.rows[o2.rowsIdx] : lat.sub, zE = sim.zEx, nbE = sim.nbEx;
    let a = 0, n = 0;
    for (let k = 0; k < zE; k++) { const j = nbE[i * zE + k]; if (P[j] !== P[i]) { a += s[j]; n++; } }
    const d = (s[i] - a / n) * (P[i] ? -1 : 1);
    return { lab: d > 0 ? 0 : 1, str: Math.min(1, Math.abs(d)), col: d > 0 ? HUES[0] : HUES[1] };
  }
  if (sim.nSub === 2) {                                   // дві підґратки: η(i) = c(i) − ⟨c⟩_сусідів зі знаком підґратки
    let a = 0; for (let k = 0; k < z; k++) a += s[nb[o + k]];
    const d = (s[i] - a / z) * (lat.sub[i] ? -1 : 1);
    return { lab: d > 0 ? 0 : 1, str: Math.min(1, Math.abs(d)), col: d > 0 ? HUES[0] : HUES[1] };
  }
  // кілька підґраток: частки A на кожній у межах вузла і його першої сфери
  const n = sim.nSub, p = new Float64Array(n), cnt = new Float64Array(n), sub = lat.sub;
  p[sub[i]] += s[i]; cnt[sub[i]]++;
  for (let k = 0; k < z; k++) { const j = nb[o + k]; p[sub[j]] += s[j]; cnt[sub[j]]++; }
  for (let k = 0; k < n; k++) p[k] = cnt[k] ? p[k] / cnt[k] : 0;
  if (n === 4 && kindL10) {                               // L1₀: орієнтація шарів (3 кольори) і зсув (відтінок)
    const ps = [(p[0] + p[1] - p[2] - p[3]) / 4, (p[0] + p[2] - p[1] - p[3]) / 4, (p[0] + p[3] - p[1] - p[2]) / 4];
    let b = 0; for (let k = 1; k < 3; k++) if (Math.abs(ps[k]) > Math.abs(ps[b])) b = k;
    return { lab: 2 * b + (ps[b] > 0 ? 0 : 1), str: Math.min(1, 2.4 * Math.abs(ps[b])), col: ps[b] > 0 ? HUES[b] : mix(HUES[b], [255, 255, 255], 0.45) };
  }
  const minorA = state.c <= 0.5;
  let b = 0; for (let k = 1; k < n; k++) if (minorA ? p[k] > p[b] : p[k] < p[b]) b = k;
  let rest = 0; for (let k = 0; k < n; k++) if (k !== b) rest += p[k]; rest /= (n - 1);
  return { lab: b, str: Math.min(1, Math.abs(p[b] - rest) * 1.2), col: HUES[b % 4] };
}
/* колір вузла: «Атоми» — сорт; «Домени» — локальний параметр порядку за сусідством (як LLRO у монографії § 6.3.1) */
function siteColor(i, kindL10) {
  if (state.view === 'atoms') return state.sim.s[i] ? HUES[0] : [226, 232, 240];
  const d = siteDomain(i, kindL10);
  return mix(BG, d.col, d.str);
}

/* ============================================================
   ОБ'ЄМНИЙ ВИГЛЯД 3D-ҐРАТОК (Canvas 2D: кульки з сортуванням за глибиною)
   Що показувати: атоми меншості, вузли на межах доменів або всі вузли.
   ============================================================ */
const cam = { yaw: 0.65, pitch: 0.42, zoom: 1 };
let v3cache = null;            // кадр 3D малюється не частіше ніж раз на кілька кадрів анімації
function sitesToShow(kindL10) {
  const sim = state.sim, s = sim.s, N = sim.N, mode = state.show3d, out = [];
  if (mode === 'minor') {
    const minorA = state.c <= 0.5;
    for (let i = 0; i < N; i++) if ((s[i] === 1) === minorA) out.push(i);
    return { idx: out, dom: null };
  }
  if (mode === 'all') { for (let i = 0; i < N; i++) out.push(i); return { idx: out, dom: null }; }
  // межі доменів: слабкий локальний порядок або сусід з іншого домену
  const lab = new Int8Array(N), str = new Float32Array(N);
  for (let i = 0; i < N; i++) { const d = siteDomain(i, kindL10); lab[i] = d.lab; str[i] = d.str; }
  const z = sim.zEx, nb = sim.nbEx, TH = 0.4;
  for (let i = 0; i < N; i++) {
    let edge = str[i] < TH;
    if (!edge) for (let k = 0; k < z; k++) { const j = nb[i * z + k]; if (str[j] >= TH && lab[j] !== lab[i]) { edge = true; break; } }
    if (edge) out.push(i);
  }
  return { idx: out, dom: { lab, str } };
}
function draw3D(P) {
  const { ctx, W, H, dpr } = P;
  const sim = state.sim, lat = sim.lat, pos = lat.pos, N = sim.N;
  const kindL10 = state.key === 'fcc' && expected().v === 1;
  const sel = sitesToShow(kindL10), idx = sel.idx;
  // центр і масштаб
  let mn = [Infinity, Infinity, Infinity], mxv = [-Infinity, -Infinity, -Infinity];
  for (let i = 0; i < N; i++) for (let q = 0; q < 3; q++) { const v = pos[3 * i + q]; if (v < mn[q]) mn[q] = v; if (v > mxv[q]) mxv[q] = v; }
  const cx = (mn[0] + mxv[0]) / 2, cy = (mn[1] + mxv[1]) / 2, cz = (mn[2] + mxv[2]) / 2;
  const span = Math.max(mxv[0] - mn[0], mxv[1] - mn[1], mxv[2] - mn[2]) || 1;
  const cyw = Math.cos(cam.yaw), syw = Math.sin(cam.yaw), cp = Math.cos(cam.pitch), sp = Math.sin(cam.pitch);
  const scale = 0.58 * Math.min(W, H) / span * cam.zoom, ox = W / 2, oy = H / 2 + 6 * dpr;
  const proj = (x, y, z) => {                      // z — вгору; обертання навколо вертикалі, потім нахил
    x -= cx; y -= cy; z -= cz;
    const x1 = x * cyw - y * syw, y1 = x * syw + y * cyw;
    const y2 = y1 * cp - z * sp, z2 = y1 * sp + z * cp;   // y2 — глибина (від глядача)
    return [ox + x1 * scale, oy - z2 * scale, y2];
  };
  // ребра коробки (позаду)
  const corners = []; for (const X of [mn[0], mxv[0]]) for (const Y of [mn[1], mxv[1]]) for (const Z of [mn[2], mxv[2]]) corners.push(proj(X, Y, Z));
  const edges = [[0, 1], [0, 2], [0, 4], [1, 3], [1, 5], [2, 3], [2, 6], [3, 7], [4, 5], [4, 6], [5, 7], [6, 7]];
  ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 1 * dpr;
  for (const [a, b] of edges) { ctx.beginPath(); ctx.moveTo(corners[a][0], corners[a][1]); ctx.lineTo(corners[b][0], corners[b][1]); ctx.stroke(); }
  // проєкція і сортування від дальніх до ближніх
  const n = idx.length, px = new Float32Array(n), py = new Float32Array(n), dz = new Float32Array(n), order = new Uint32Array(n);
  let dmin = Infinity, dmax = -Infinity;
  for (let k = 0; k < n; k++) {
    const i = idx[k], r = proj(pos[3 * i], pos[3 * i + 1], pos[3 * i + 2]);
    px[k] = r[0]; py[k] = r[1]; dz[k] = r[2]; order[k] = k;
    if (r[2] < dmin) dmin = r[2]; if (r[2] > dmax) dmax = r[2];
  }
  order.sort((a, b) => dz[b] - dz[a]);
  const dnn = { sc: 1, bcc: 0.866, fcc: 0.707, hcp: 1 }[state.key] || 1;
  const rad = Math.max(1.2 * dpr, (state.show3d === 'all' ? 0.36 : 0.46) * dnn * scale);
  const alpha = state.show3d === 'all' ? 0.55 : 0.95;
  for (let q = 0; q < n; q++) {
    const k = order[q], i = idx[k];
    let col;
    if (state.view === 'atoms') col = sim.s[i] ? HUES[0] : [190, 198, 210];
    else if (sel.dom) col = mix(BG, siteDomain(i, kindL10).col, Math.max(0.25, sel.dom.str[i]));
    else col = siteColor(i, kindL10);
    const t = dmax > dmin ? (dz[k] - dmin) / (dmax - dmin) : 0;       // 0 — найближчі, 1 — найдальші
    const c = mix(col, [245, 245, 247], 0.45 * t);                    // туман углибину
    ctx.globalAlpha = alpha;
    ctx.fillStyle = `rgb(${c[0] | 0},${c[1] | 0},${c[2] | 0})`;
    ctx.beginPath(); ctx.arc(px[k], py[k], rad, 0, 2 * Math.PI); ctx.fill();
    if (rad > 3 * dpr) {                                             // відблиск — щоб кульки читались як об'єм
      ctx.globalAlpha = alpha * 0.35; ctx.fillStyle = '#fff';
      ctx.beginPath(); ctx.arc(px[k] - rad * 0.3, py[k] - rad * 0.3, rad * 0.35, 0, 2 * Math.PI); ctx.fill();
    }
  }
  ctx.globalAlpha = 1;
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  const what = { minor: `меншість (${state.c <= 0.5 ? 'A' : 'B'})`, edge: 'межі доменів', all: 'усі вузли' }[state.show3d];
  if (!window.LAB_EXPORT) ctx.fillText(`t = ${sim.time} MCS · ${what}: ${n} з ${N}`, 14 * dpr, 10 * dpr);
  if (state.show3d === 'edge' && n === 0) {                            // монодомен: показувати нічого — це і є результат
    ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
    ctx.fillStyle = cssv('--text'); ctx.font = `600 ${14 * dpr}px Inter,sans-serif`;
    ctx.fillText('Меж доменів немає — монодомен', W / 2, H / 2 - 10 * dpr);
    ctx.fillStyle = cssv('--text-mute'); ctx.font = `${12 * dpr}px Inter,sans-serif`;
    ctx.fillText('увесь кристал — один домен надструктури;', W / 2, H / 2 + 12 * dpr);
    ctx.fillText('атоми видно в режимі «Усі»', W / 2, H / 2 + 30 * dpr);
  }
}
function drawLattice() {
  const P = beginPlot($('latCanvas')); const { ctx, W, H, dpr } = P;
  const sim = state.sim, lat = sim.lat, s = sim.s;
  if (lat.dim === 3 && state.dim3 === '3d') { draw3D(P); return; }
  const kindL10 = state.key === 'fcc' && expected().v === 1;
  let ow, oh, aspect = 1, put;
  if (lat.dim === 1) {
    const rows = state.kymo.rows, R = state.kymo.cap, L = lat.N;
    ow = L; oh = R;
    if (latOff.width !== ow || latOff.height !== oh) { latOff.width = ow; latOff.height = oh; }
    const oc = latOff.getContext('2d'), img = oc.createImageData(ow, oh), d = img.data;
    const off = R - rows.length;
    for (let r = 0; r < R; r++) for (let x = 0; x < L; x++) {
      const k = 4 * (r * L + x); let col = [245, 245, 247];
      const row = rows[r - off];
      if (row) {
        if (state.view === 'atoms') col = row[x] ? HUES[0] : [226, 232, 240];
        else { const dd = (row[x] - (row[(x + 1) % L] + row[(x - 1 + L) % L]) / 2) * (x & 1 ? -1 : 1); col = mix(BG, dd > 0 ? HUES[0] : HUES[1], Math.min(1, Math.abs(dd))); }
      }
      d[k] = col[0]; d[k + 1] = col[1]; d[k + 2] = col[2]; d[k + 3] = 255;
    }
    oc.putImageData(img, 0, 0);
    const pad = 12 * dpr, w = W - 2 * pad, h = H - 2 * pad - 14 * dpr;
    ctx.imageSmoothingEnabled = false; ctx.drawImage(latOff, pad, pad + 14 * dpr, w, h);
    ctx.fillStyle = cssv('--text-mute'); ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
    ctx.fillText(`вузли 0…${L - 1} → · час ↓ (останні ${rows.length} знімків) · t = ${sim.time} MCS`, pad, pad - 2 * dpr);
    return;
  }
  // 2D і шари 3D
  const lv = state.layers[state.layerIdx] ?? 0;
  const tri = lat.tri || lat.hex, L = lat.L;
  if (tri) { ow = 3 * L + 2; oh = 2 * L; aspect = (Math.sqrt(3) / 2) * oh / ow * (ow / oh); }
  else { ow = lat.dim === 3 ? 2 * L + 1 : L; oh = ow; }
  if (latOff.width !== ow || latOff.height !== oh) { latOff.width = ow; latOff.height = oh; }
  const oc = latOff.getContext('2d'); oc.clearRect(0, 0, ow, oh);
  const img = oc.createImageData(ow, oh), d = img.data;
  const fill = (x, y, bs, col) => { for (let dy = 0; dy < bs; dy++) for (let dx = 0; dx < bs; dx++) { const X = x + dx, Y = y + dy; if (X < 0 || Y < 0 || X >= ow || Y >= oh) continue; const k = 4 * (Y * ow + X); d[k] = col[0]; d[k + 1] = col[1]; d[k + 2] = col[2]; d[k + 3] = 255; } };
  const bs3 = state.key === 'fcc' ? 1 : 2;
  for (let i = 0; i < sim.N; i++) {
    if (lat.dim === 3 && lat.layer[i] !== lv) continue;
    const col = siteColor(i, kindL10);
    if (tri) {
      // ґратка в косокутних координатах: i = (z·L + y)·L + x
      const x = i % L, y = ((i / L) | 0) % L, odd = lat.hex && (lat.layer[i] & 1);
      fill(2 * x + y + (odd ? 1 : 0), 2 * (L - 1 - y), 2, col);
    } else if (lat.dim === 3) {
      const X = Math.round(2 * lat.pos[3 * i]), Y = Math.round(2 * lat.pos[3 * i + 1]);
      fill(X, ow - 1 - Y - (bs3 - 1), bs3, col);
    } else fill(i % L, L - 1 - ((i / L) | 0), 1, col);
  }
  oc.putImageData(img, 0, 0);
  const pad = 14 * dpr, availW = W - 2 * pad, availH = H - 2 * pad - 12 * dpr;
  const ratio = tri ? (oh * Math.sqrt(3) / 2) / ow : 1;
  let w = availW, h = w * ratio; if (h > availH) { h = availH; w = h / ratio; }
  const ox = (W - w) / 2, oy = pad + 12 * dpr + (availH - h) / 2;
  ctx.imageSmoothingEnabled = false; ctx.drawImage(latOff, ox, oy, w, h);
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  const lvTxt = lat.dim === 3 ? ` · шар z = ${(state.key === 'hcp' ? lv : lv / 2)}${state.key === 'hcp' ? '' : ' a'}` : '';
  if (!window.LAB_EXPORT) ctx.fillText(`t = ${sim.time} MCS${lvTxt}`, ox, pad - 2 * dpr);
}
function latCaption() {
  const k = state.key, v = state.view;
  let t;
  if (v === 'atoms') t = 'Колір — сорт атома. Перемкніть «Колір → Домени», щоб побачити антифазні домени надструктури.';
  else if (k === 'hcp') { const o = state.lastOrder || state.sim.order(); t = `колір — знак локального порядку для того типу, що зараз сильніший (${o.rows > o.layers ? 'ряди в базисній площині' : 'шари вздовж осі c'}): два кольори — два антифазні варіанти. У перерізі «шар» ряди видно як смуги, шари — як однотонний шар.`; }
  else if (state.sim.nSub === 2) t = 'Домен вузла визначено за локальним параметром порядку η(i) = c(i) − ⟨c⟩ сусідів зі знаком підґратки (як у монографії, ф. 6.3.3). Світлі смуги між доменами — антифазні межі та невпорядковані ділянки.';
  else if (k === 'tri') t = 'Домен вузла — котру з трьох підґраток √3×√3 займають атоми меншості в його околі.';
  else t = (expected().v === 1) ? 'L1₀: домен вузла — вісь, уздовж якої в його околі чергуються шари A і B.' : 'L1₂: домен вузла — котру з чотирьох підґраток ГЦК займають атоми меншості в його околі.';
  if (k === 'chain') t += ' Ланцюжок показано як просторово-часову діаграму: кожен рядок — стан після чергового кроку МК.';
  $('latCaption').innerHTML = t;
}

/* ============================================================
   ГРАФІКИ
   ============================================================ */
const pdOff = document.createElement('canvas');
let phaseAxes = null;
function drawPhase() {
  const P = beginPlot($('phaseGraph')); const { ctx, dpr } = P;
  const pd = state.pd, m = state.model;
  const A = axes(P, { xMin: 0, xMax: 1, yMin: 0, yMax: pd.Ttop, xLabel: 'c — частка A', yLabel: 'T, |E_I|/k_B' });
  phaseAxes = A;
  if (pdOff.width !== pd.nc || pdOff.height !== pd.nT) { pdOff.width = pd.nc; pdOff.height = pd.nT; }
  const oc = pdOff.getContext('2d'), img = oc.createImageData(pd.nc, pd.nT), d = img.data;
  for (let k = 0; k < pd.nT; k++) for (let i = 0; i < pd.nc; i++) {
    const v = pd.cls[k * pd.nc + i], o = 4 * ((pd.nT - 1 - k) * pd.nc + i);
    if (v === 255) { d[o + 3] = 0; continue; }
    const col = PD_COLORS[v]; d[o] = col[0]; d[o + 1] = col[1]; d[o + 2] = col[2]; d[o + 3] = 255;
  }
  oc.putImageData(img, 0, 0);
  const x0 = A.X(0.005 - 0.99 / (pd.nc - 1) / 2), x1 = A.X(0.995 + 0.99 / (pd.nc - 1) / 2);
  ctx.save(); ctx.imageSmoothingEnabled = true; ctx.drawImage(pdOff, x0, A.Y(pd.Ttop), x1 - x0, A.Y(0) - A.Y(pd.Ttop)); ctx.restore();
  clip(P, A);
  for (const cs of m.S.cs) vline(ctx, A, cs, COL.dim, [2 * dpr, 4 * dpr], 0.45);
  const cc = [], ts = []; for (let k = 0; k <= 200; k++) { const c = 0.005 + 0.99 * k / 200; cc.push(c); ts.push(m.Tstar(c)); }
  line(ctx, cc, ts.map(t => t > 0 ? t : NaN), A.X, A.Y, COL.Ts, 1.4 * dpr, [5 * dpr, 4 * dpr]);
  line(ctx, pd.T0line.c, pd.T0line.T.map(t => t > 0 ? t : NaN), A.X, A.Y, COL.T0, 1.8 * dpr);
  const tc = state.key === 'chain' ? null : mcPeak();
  if (tc) { ctx.strokeStyle = COL.p; ctx.lineWidth = 3 * dpr; ctx.beginPath(); ctx.moveTo(A.X(state.c) - 12 * dpr, A.Y(tc)); ctx.lineTo(A.X(state.c) + 12 * dpr, A.Y(tc)); ctx.stroke(); }
  dot(ctx, A.X(state.c), A.Y(state.T), 6 * dpr, cssv('--accent'), '#fff', 2 * dpr);
  ctx.restore();
  if (!pd.done) note(P, A, `рахую фазову діаграму: ${Math.round(100 * pd.row / pd.nT)} %`);
}
function phaseText() {
  const th = state.th, ph = th.phase, m = state.model;
  if (ph.kind === 'two') {
    const nm = (e, v) => Math.abs(e) > 1e-3 ? 'впорядковану' + (m.mix ? ' ' + m.variantName(v) : '') : 'невпорядковану';
    return `<span class="region-badge" style="background:#e6a97833;color:#9a4a12">БВ: двофазна${ph.unstable ? ' · g″ &lt; 0' : ''}</span> вигідніше розшарування на ${nm(ph.e1, ph.v1)} фазу з c = ${f3(ph.c1)} і ${nm(ph.e2, ph.v2)} з c = ${f3(ph.c2)}` +
      (ph.unstable ? '; однорідний сплав абсолютно нестійкий (спінодаль).' : '; однорідний сплав метастабільний.');
  }
  if (ph.kind === 'ord') return `<span class="region-badge" style="background:#0066cc1f;color:#0066cc">БВ: впорядкована${m.mix ? ' ' + m.variantName(th.r.v) : ''}</span> η = ${f3(th.r.eta)}`;
  return '<span class="region-badge" style="background:#86868b1f;color:#6e6e73">БВ: невпорядкована</span> η = 0';
}

function errbar(ctx, A, x, y, dy, dpr) {
  if (!(dy > 0)) return;
  const ga = ctx.globalAlpha; ctx.strokeStyle = COL.p; ctx.globalAlpha = 0.6 * ga; ctx.lineWidth = 1 * dpr;
  ctx.beginPath(); ctx.moveTo(A.X(x), A.Y(y - dy)); ctx.lineTo(A.X(x), A.Y(y + dy)); ctx.stroke(); ctx.globalAlpha = ga;
}
function drawEta() {
  const P = beginPlot($('etaGraph')); const { ctx, dpr } = P;
  const th = state.th, cv = th.curve;
  const A = axes(P, { xMin: 0, xMax: state.Ttop, yMin: 0, yMax: 1.05, xLabel: 'T, |E_I|/k_B', yLabel: '|η|' });
  clip(P, A);
  if (cv.sub) {
    // кожна надструктура — своя крива; товста там, де вона рівноважна (менша f), тонка — метастабільна гілка
    const v = expected().v;
    [[v, COL.a], [1 - v, COL.alt]].forEach(([w, col]) => {
      line(ctx, cv.T, cv.sub[w], A.X, A.Y, col, 1 * dpr, [5 * dpr, 4 * dpr]);
      line(ctx, cv.T, cv.sub[w].map((y, k) => cv.vArr[k] === w ? y : NaN), A.X, A.Y, col, 2.2 * dpr, [7 * dpr, 4 * dpr]);
    });
    line(ctx, cv.T, cv.eta.map((y, k) => cv.vArr[k] < 0 ? 0 : NaN), A.X, A.Y, COL.a, 2 * dpr, [7 * dpr, 4 * dpr]);
  } else line(ctx, cv.T, cv.eta.map(Math.abs), A.X, A.Y, COL.a, 2 * dpr, [7 * dpr, 4 * dpr]);
  if (th.exact) line(ctx, cv.T, th.exact.eta, A.X, A.Y, COL.th, 2 * dpr);
  if (th.exact && th.exact.rms) line(ctx, cv.T, th.exact.rms, A.X, A.Y, COL.th, 1.4 * dpr, [5 * dpr, 4 * dpr]);
  for (const sc of state.scans) for (const p of sc.pts) { ctx.globalAlpha = sc === state.scans[state.scans.length - 1] || sc.L === Lval() ? 1 : 0.4; errbar(ctx, A, p.T, p.eta, p.deta, dpr); dot(ctx, A.X(p.T), A.Y(p.eta), 4 * dpr, sc.dir === 'heat' ? COL.p : '#fff', COL.p, 1.6 * dpr); ctx.globalAlpha = 1; }
  if (state.scan) for (const p of state.scan.pts) dot(ctx, A.X(p.T), A.Y(p.eta), 4 * dpr, COL.p, null);
  const mix = !!state.model.mix;
  if (mix) {   // конкуруюча надструктура — охристі квадратики
    const sq = (x, y, fill) => { const r = 3.4 * dpr; ctx.fillStyle = fill; ctx.strokeStyle = COL.alt; ctx.lineWidth = 1.4 * dpr; ctx.fillRect(x - r, y - r, 2 * r, 2 * r); ctx.strokeRect(x - r, y - r, 2 * r, 2 * r); };
    for (const sc of state.scans) for (const p of sc.pts) if (p.eta2 != null) { ctx.globalAlpha = sc === state.scans[state.scans.length - 1] || sc.L === Lval() ? 1 : 0.4; sq(A.X(p.T), A.Y(p.eta2), sc.dir === 'heat' ? COL.alt : '#fff'); ctx.globalAlpha = 1; }
    if (state.scan) for (const p of state.scan.pts) if (p.eta2 != null) sq(A.X(p.T), A.Y(p.eta2), COL.alt);
  }
  vline(ctx, A, state.T, COL.dim, [2 * dpr, 3 * dpr], 0.6);
  const lv = state.live;
  if (lv && lv.n > 0) { const y = lv.sn / lv.n; ctx.save(); ctx.translate(A.X(state.T), A.Y(y)); ctx.rotate(Math.PI / 4); ctx.fillStyle = COL.o; ctx.fillRect(-4.5 * dpr, -4.5 * dpr, 9 * dpr, 9 * dpr); ctx.restore(); }
  ctx.restore();
  let t = 'синій пунктир — Брегг–Вільямс (однорідний сплав); фіолетові точки — сканування МК з похибками ±1σ за 5 блоками (заповнені — нагрівання, порожні — охолодження; густіші точки — дрібніший крок біля переходу); теракотовий ромб — середнє поточного прогону.';
  if (mix) { const v = expected().v, nm = STRUCTURES[state.key].names; t += ` Назви фіксовані: <b>синій пунктир і фіолетові точки — η<sub>${nm[v]}</sub></b> (БВ і МК), <span style="color:${COL.alt}"><b>охристий пунктир і квадрати — η<sub>${nm[1 - v]}</sub></b></span>. Кожна крива — мінімум f у своєму сімействі надструктур; товста там, де це сімейство має меншу f за інше, тонка — де вигідніше інше сімейство. Тонка крива не є метастабільною гілкою: локальні мінімуми f (наприклад, упорядкований мінімум трохи вище T₀ при переході першого роду) окремо не шукаються. Ці два показники не є частками фаз: ідеальна L1₀ дає η<sub>L1₂</sub> = ⅔, ідеальна L1₂ — η<sub>L1₀</sub> = ½, тож ненульовий другий показник сам по собі не означає співіснування структур.`; }
  if (state.key === 'fcc' && Math.abs(state.c - 0.5) > 0.1 && Math.abs(state.E2) < 0.05) t += ' <b>При E<sub>II</sub> = 0 основний стан ГЦК при c = ¼ вироджений</b> (L1₂, D0₂₂, довгоперіодні — однакова енергія): тому плато η<sub>L1₂</sub> ≈ ⅔ або ½ при низьких T найімовірніше означає L1₂ з безкоштовними антифазними межами, а не недовпорядкування (перевірте в 3D: «Межі доменів»). Після охолодження з хаосу η буває ще меншим (≈ 0.2) — можливо, через звичайні антифазні домени, які при T &lt; 0.5 майже не рухаються (e трохи вище −3). Тому нагрівання з порядку і охолодження тут розходяться найсильніше. Поставте E<sub>II</sub> = 0.2, щоб отримати η → 1.';
  const hcpRows = state.key === 'hcp' && expected().v === 1 && Math.abs(state.E2) < 0.05;
  if (hcpRows) t += ' <b>ГЩП, ряди: основний стан вироджений.</b> Перевірено повільним охолодженням (L = 12, κ = 0.8, 1, 1.5): МК щоразу доходить до енергії ідеальних рядів e = −2(1 + κ), але η<sub>ряди</sub> = ⅙…⅔. Отже, існує багато різних упорядкувань з тією самою енергією (найімовірніше, базисні площини можуть по-різному обирати орієнтацію чи зсув рядів) — так само, як безкоштовні антифазні межі в ГЦК при c = ¼. Тому охолодження з хаосу дає малий глобальний η, а нагрівання з ідеальних рядів — чистий перехід. Невелика додатна друга сфера (E<sub>II</sub> ≈ 0.2) знімає виродження: вона не змінює енергії ідеальних рядів (уся друга сфера — своя підґратка), але штрафує конкурентні стани. Фрустрація (трикутні площини) пояснює й те, що T<sub>peak</sub> МК (≈ 0.9) більш ніж удвічі нижча за T₀ = 2 середнього поля.';
  const dg = degeneracy();
  if (dg) t += dg.exact
    ? ` <b>Виродження:</b> енергії ідеальних надструктур рівні (${f3(dg.E[0])} = ${f3(dg.E[1])}), T₀ = ${f3(dg.T[0], 2)} і ${f3(dg.T[1], 2)}${state.key === 'hcp' ? ' — при κ = ½ шари і ряди рівноцінні' : ''}. При охолодженні МК може утворити домени обох типів, і тоді обидва глобальні η малі; чи так сталося в конкретному прогоні, видно у кольорі «Домени».`
    : ` <b>Близькі енергії конкурентних станів</b> (${f3(dg.E[0])} і ${f3(dg.E[1])}, різниця ${(100 * Math.abs(dg.E[0] - dg.E[1]) / Math.max(Math.abs(dg.E[0]), Math.abs(dg.E[1]))).toFixed(1)} %) — це не виродження, але перемикання між ними може бути повільним.`;
  const last = state.scans[state.scans.length - 1];
  if (last && last.dir === 'cool' && state.key !== 'chain' && !hcpRows && !(state.key === 'fcc' && Math.abs(state.c - 0.5) > 0.1 && Math.abs(state.E2) < 0.05)) {
    const lo = last.pts.filter(p => p.T < 0.6 * (th.T0 || 1));
    const mx = lo.length ? Math.max(...lo.map(p => Math.max(p.eta, p.eta2 ?? 0))) : 1;
    if (mx < 0.5) t += ' <b>Охолодження з хаосу дало малий глобальний η навіть при низьких T.</b> Мале глобальне η саме по собі не каже чому: це можуть бути антифазні домени (тоді |α₁| великий, а у кольорі «Домени» видно межі), нерівноважність, виродження або інша структура. Для рівноважних чисел надійніше нагрівання з упорядкованого стану.';
  }
  if (th.exact) t += ` Зелена — точний розв'язок ${th.exact.name}.`;
  if (state.key === 'chain') {
    t += ' У 1D точне |η| при будь-якій T > 0 дорівнює нулю для нескінченного ланцюжка (суцільна зелена); ненульові значення МК при малих T — ефект скінченної довжини.';
    if (th.exact && th.exact.rms) { const xi = th.exact.xi(state.T); t += ` Зелений пунктир — √⟨η²⟩ для кільця з L = ${th.exact.L} вузлів у 1D Ізінгу <b>без фіксованого складу</b> (великий канонічний ансамбль); МК зберігає склад точно, тож для малих L пунктир — орієнтир, а не еталон (при L = 8, T = 1: 0.58 проти 0.66 з фіксованим складом), з ростом L різниця ансамблів зменшується. МК-точки показують ⟨|η|⟩, яке трохи менше за √⟨η²⟩ (для гаусового розподілу ≈ 0.8·√⟨η²⟩). Кореляційна довжина ξ = −1/ln th(|E<sub>I</sub>|/2T) при T = ${state.T.toFixed(2)}: ξ ≈ ${xi < 1e4 ? xi.toFixed(xi < 10 ? 1 : 0) : '> 10⁴'} вузлів. Коли ξ ≳ L, увесь ланцюжок стає одним доменом і η → 1, хоча нескінченний ланцюжок упорядкованим не буває. Збільште L — і та сама картина зсунеться до нижчих T.`; }
  }
  $('etaCaption').innerHTML = t;
}

function drawTh() {
  const P = beginPlot($('thGraph')); const { ctx, dpr } = P;
  const th = state.th, cv = th.curve, v = state.thView;
  const ys = v === 'cv' ? cv.cv : cv.e;
  const pts = state.scans.flatMap(s => s.pts).concat(state.scan ? state.scan.pts : []);
  const all = ys.filter(Number.isFinite).concat(pts.map(p => v === 'cv' ? p.cv : p.e));
  if (th.exact) all.push(...(v === 'cv' ? th.exact.cv : th.exact.e).filter(Number.isFinite));
  let lo = Math.min(...all), hi = Math.max(...all);
  if (v === 'cv') {
    // вісь — за точками МК і точною кривою; крива БВ біля стрибка першого роду може бути дуже високою, її обрізаємо
    const mc = pts.map(p => p.cv + (p.dcv || 0));
    if (th.exact) mc.push(...th.exact.cv.filter(Number.isFinite).map(x => Math.min(x, 4)));
    const bw = Math.max(...ys.filter(Number.isFinite));
    lo = 0; hi = mc.length ? Math.max(0.5, 1.15 * Math.max(...mc), Math.min(bw, 1.6)) : Math.max(0.5, Math.min(bw, 4));
  }
  const p = 0.08 * (hi - lo || 1);
  const A = axes(P, { xMin: 0, xMax: state.Ttop, yMin: lo - (v === 'cv' ? 0 : p), yMax: hi + p, xLabel: 'T, |E_I|/k_B', yLabel: v === 'cv' ? 'c_V, k_B на атом' : 'e, |E_I| на атом', pL: 56 });
  clip(P, A);
  const ys2 = ys.slice();
  if (v === 'cv' && th.order === 'I') for (let k = 1; k < ys2.length; k++) if (Math.abs(cv.T[k] - th.T0) < 1.5 * (cv.T[1] - cv.T[0])) ys2[k] = NaN;
  line(ctx, cv.T, ys2, A.X, A.Y, COL.a, 2 * dpr, [7 * dpr, 4 * dpr]);
  if (th.exact) line(ctx, cv.T, v === 'cv' ? th.exact.cv : th.exact.e, A.X, A.Y, COL.th, 2 * dpr);
  for (const sc of state.scans) { const xs = sc.pts.map(q => q.T), yy = sc.pts.map(q => v === 'cv' ? q.cv : q.e); line(ctx, xs, yy, A.X, A.Y, COL.p, 1 * dpr); sc.pts.forEach(q => { errbar(ctx, A, q.T, v === 'cv' ? q.cv : q.e, v === 'cv' ? q.dcv : q.de, dpr); dot(ctx, A.X(q.T), A.Y(v === 'cv' ? q.cv : q.e), 3.5 * dpr, sc.dir === 'heat' ? COL.p : '#fff', COL.p, 1.5 * dpr); }); }
  if (state.scan) state.scan.pts.forEach(q => dot(ctx, A.X(q.T), A.Y(v === 'cv' ? q.cv : q.e), 3.5 * dpr, COL.p));
  if (v === 'e' && state.live && state.live.n > 0) { const y = state.live.se / state.live.n; ctx.save(); ctx.translate(A.X(state.T), A.Y(y)); ctx.rotate(Math.PI / 4); ctx.fillStyle = COL.o; ctx.fillRect(-4.5 * dpr, -4.5 * dpr, 9 * dpr, 9 * dpr); ctx.restore(); }
  if (th.T0 > 0 && Number.isFinite(th.T0)) vline(ctx, A, th.T0, COL.a, [3 * dpr, 3 * dpr], 0.5);
  const tc = state.key === 'chain' ? null : mcPeak(); if (tc) vline(ctx, A, tc, COL.p, [3 * dpr, 3 * dpr], 0.7);
  ctx.restore();
  let t = v === 'cv'
    ? 'конфігураційна теплоємність. Синій пунктир — Брегг–Вільямс (c<sub>V</sub> = de/dT, нуль вище T₀), фіолетові точки — МК з флуктуацій енергії c<sub>V</sub> = N·⟨(δe)²⟩/T². Пік T<sub>peak</sub> — лише оцінка T<sub>c</sub> для скінченної ґратки: перехід підтверджує загострення піку зі зростанням L (зробіть сканування при двох L). Вище піку МК дає ненульову c<sub>V</sub> через ближній порядок, якого середнє поле не бачить.' + (state.key === 'chain' ? ' <b>У 1D пік c<sub>V</sub> є, але фазового переходу при T &gt; 0 немає</b>: це плавний максимум, що з ростом L не загострюється.' : '')
    : 'енергія на атом. Синій пунктир — Брегг–Вільямс для однорідного сплаву, фіолетові точки — МК. Вище T₀ МК-енергія нижча за середньопольову: атоми й без дальнього порядку частіше оточені «чужими» сусідами (ближній порядок).';
  if (th.exact) t += ` Зелена — ${th.exact.short}${state.key === 'chain' ? ' (e = −(1 + th x)/2, c<sub>V</sub> = x²/ch²x, x = |E<sub>I</sub>|/2T)' : ''}.`;
  $('thCaption').innerHTML = t;
}

function drawKin() {
  const P = beginPlot($('kinGraph')); const { ctx, dpr } = P;
  const S = state.series, v = state.kinView;
  const ys = v === 'eta' ? S.eta : v === 'e' ? S.e : S.sro;
  const tMax = Math.max(10, S.t[S.t.length - 1] || 10);
  let lo, hi;
  if (v === 'eta') { lo = 0; hi = 1.05; }
  else { lo = Math.min(...ys); hi = Math.max(...ys); if (v === 'e' && state.th) { const eb = eqEnergyBW().e; lo = Math.min(lo, eb); hi = Math.max(hi, eb); } const p = 0.1 * (hi - lo || 0.1); lo -= p; hi += p; }
  const A = axes(P, { xMin: 0, xMax: tMax, yMin: lo, yMax: hi, xLabel: 't, MCS', yLabel: v === 'eta' ? '|η|' : v === 'e' ? 'e, |E_I| на атом' : 'α₁', pL: 56 });
  clip(P, A);
  if (v === 'eta') {
    // однойменне порівняння: синій пунктир — η БВ тієї самої надструктури, що й суцільна МК-крива
    const M = state.model, vv = M.mix ? expected().v : 0, m = M.mix ? M.subs[vv] : M;
    const eb = Math.abs(m.eqEta(state.c, state.T).eta);
    line(ctx, [0, tMax], [eb, eb], A.X, A.Y, COL.a, 1.4 * dpr, [7 * dpr, 4 * dpr]);
    if (M.mix) { const e2 = Math.abs(M.subs[1 - vv].eqEta(state.c, state.T).eta); line(ctx, [0, tMax], [e2, e2], A.X, A.Y, COL.alt, 1 * dpr, [3 * dpr, 4 * dpr]); }
  }
  if (v === 'e') { const eb = eqEnergyBW().e; line(ctx, [0, tMax], [eb, eb], A.X, A.Y, COL.a, 1.4 * dpr, [7 * dpr, 4 * dpr]); }
  // моменти, коли змінювалась температура або енергії (відпал, гарт)
  for (let k = 1; k < S.t.length; k++) if (S.T[k] !== S.T[k - 1] || S.E2[k] !== S.E2[k - 1] || S.kappa[k] !== S.kappa[k - 1]) vline(ctx, A, S.t[k], COL.dim, [2 * dpr, 3 * dpr], 0.5);
  if (v === 'sro') line(ctx, [0, tMax], [0, 0], A.X, A.Y, COL.dim, 1 * dpr);
  if (v === 'eta' && state.model.mix) line(ctx, S.t, S.eta2, A.X, A.Y, COL.alt, 1.2 * dpr, [4 * dpr, 3 * dpr]);
  line(ctx, S.t, ys, A.X, A.Y, COL.o, 1.6 * dpr);
  ctx.restore();
  const histNote = ' Сірі вертикалі — моменти зміни T або енергій (історія не скидається; параметри кожної точки є в CSV).';
  $('kinCaption').innerHTML = (v === 'eta'
    ? 'теракотова крива — глобальний параметр порядку поточного прогону' + (state.model.mix ? ` (суцільна — ${STRUCTURES[state.key].names[expected().v]}, охристий пунктир — ${STRUCTURES[state.key].names[1 - expected().v]})` : '') + '; синій пунктир — η Брегга–Вільямса при поточних T і c' + (state.model.mix ? ' для тієї самої надструктури, що й суцільна крива (охристий короткий пунктир — для іншої)' : '') + '. Після гарту з хаосу глобальне η росте повільно: доки є кілька антифазних доменів, їхні внески частково компенсуються, хоча локально сплав уже впорядкований.'
    : v === 'e' ? `теракотова крива — енергія на атом; синій пунктир — рівноважна енергія Брегга–Вільямса при поточній T${eqEnergyBW().two ? ' — для двофазного стану за правилом важеля (суміш двох фаз зі спільної дотичної), а не однорідного сплаву' : ''}. Енергія спадає швидше за ріст η: вона чутлива до локального порядку, а не до розміру доменів.`
    : 'теракотова крива — параметр ближнього порядку Каулі α₁ = 1 − P<sub>AB</sub>/2c(1 − c) для найближчих сусідів: 0 — хаос, від\'ємний — сусіди переважно різнойменні. На відміну від η, він не залежить від доменів.') + histNote;
}

function drawTheory() {
  const P = beginPlot($('gGraph')); const { ctx, dpr } = P;
  const th = state.th, v = state.gView, M = state.model, c = state.c;
  if (v === 'f') {
    const m = M.variant(th.vShow);
    let [lo, hi] = m.etaRange(c); if (m.nu === 0.5) lo = -hi;
    const xs = []; for (let k = 0; k <= 300; k++) xs.push(lo + (hi - lo) * k / 300);
    const curve = T => { const f0 = m.f(c, 0, T); return xs.map(x => m.f(c, x, T) - f0); };
    const sets = [];
    if (th.T0 > 0 && Number.isFinite(th.T0)) { sets.push({ T: 0.6 * th.T0, col: '#9fb8d6', w: 1.1, d: [] }, { T: th.T0, col: COL.th, w: 1.5, d: [6, 4] }, { T: 1.3 * th.T0, col: '#c9a37b', w: 1.1, d: [] }); }
    sets.push({ T: state.T, col: COL.a, w: 2.4, d: [] });
    sets.forEach(s => s.y = curve(s.T));
    const bold = sets[sets.length - 1].y;
    let yMin = Math.min(...sets.flatMap(s => s.y));
    const span = Math.max(Math.max(...bold) - Math.min(...bold), Math.abs(yMin), 1e-3);
    let yMax = Math.min(Math.max(...sets.flatMap(s => s.y)), Math.max(Math.max(...bold), 0) + 0.25 * span);
    yMax = Math.max(yMax, 0.15 * span); yMin = Math.min(yMin, -0.15 * span);
    const pad = 0.06 * (yMax - yMin);
    const A = axes(P, { xMin: lo, xMax: hi, yMin: yMin - pad, yMax: yMax + pad, xLabel: 'η', yLabel: 'f(η) − f(0)', pL: 58 });
    clip(P, A);
    hline(ctx, A, 0, COL.dim, [], 0.5); vline(ctx, A, 0, COL.dim, [], 0.4);
    for (const s of sets) line(ctx, xs, s.y, A.X, A.Y, s.col, s.w * dpr, s.d.map(q => q * dpr));
    const e0 = th.r.v === th.vShow ? th.r.eta : 0;
    dot(ctx, A.X(e0), A.Y(m.f(c, e0, state.T) - m.f(c, 0, state.T)), 5 * dpr, COL.a, '#fff', 1.5 * dpr);
    ctx.restore();
    $('gCaption').innerHTML = (M.mix ? `надструктура ${M.variantName(th.vShow)}; ` : '') + `вільна енергія як функція η при c = ${c.toFixed(3)}: синя — поточна T, зелений пунктир — T₀ = ${f3(th.T0)}, блідо-синя — 0.6 T₀, охриста — 1.3 T₀ (рис. 57 і 62 Смирнова).` + (th.order === 'I' ? ' Біля T₀ видно два мінімуми — перехід першого роду.' : '');
    return;
  }
  const gc = th.gc, xs = Array.from(gc.c);
  let A;
  const shade = () => { ctx.fillStyle = 'rgba(230,169,120,0.18)'; for (const [a, b] of th.tp) ctx.fillRect(A.X(gc.c[a]), A.pT, A.X(gc.c[b]) - A.X(gc.c[a]), A.iH); };
  if (v === 'g') {
    const ys = Array.from(gc.g), all = ys.concat(th.g0);
    const lo = Math.min(...all), hi = Math.max(...all), p = 0.06 * (hi - lo || 1);
    A = axes(P, { xMin: 0, xMax: 1, yMin: lo - p, yMax: hi + p, xLabel: 'c', yLabel: 'g, |E_I| на атом', pL: 58 });
    clip(P, A); shade();
    line(ctx, xs, th.g0, A.X, A.Y, COL.dim, 1.3 * dpr, [5 * dpr, 4 * dpr]);
    line(ctx, xs, ys, A.X, A.Y, COL.a, 2.2 * dpr);
    for (const [a, b] of th.tp) { line(ctx, [gc.c[a], gc.c[b]], [gc.g[a], gc.g[b]], A.X, A.Y, COL.th, 2 * dpr); dot(ctx, A.X(gc.c[a]), A.Y(gc.g[a]), 3.5 * dpr, COL.th); dot(ctx, A.X(gc.c[b]), A.Y(gc.g[b]), 3.5 * dpr, COL.th); }
    vline(ctx, A, c, COL.a, [2 * dpr, 3 * dpr], 0.5); ctx.restore();
    $('gCaption').innerHTML = 'g(c) = min<sub>η</sub> f при поточній T; сірий пунктир — невпорядкований стан; зелені відрізки — спільні дотичні (двофазні області). Аналог рис. 6.3.4 монографії і рис. 11a статті Li et al.';
  } else if (v === 'eta') {
    A = axes(P, { xMin: 0, xMax: 1, yMin: 0, yMax: 1.05, xLabel: 'c', yLabel: '|η|' });
    clip(P, A); shade();
    line(ctx, xs, xs.map((x, i) => M.etaMaxOf(x, gc.v[i])), A.X, A.Y, COL.dim, 1.2 * dpr, [3 * dpr, 3 * dpr]);
    line(ctx, xs, Array.from(gc.eta).map(Math.abs), A.X, A.Y, COL.a, 2.2 * dpr);
    vline(ctx, A, c, COL.a, [2 * dpr, 3 * dpr], 0.5); ctx.restore();
    $('gCaption').innerHTML = 'рівноважний |η| однорідного сплаву при поточній T (рис. 11b статті); пунктир — η<sub>max</sub>(c), трикутник рис. 55 Смирнова.';
  } else {
    const d2 = xs.map((x, i) => (i > 0 && i < xs.length - 1 && gc.v[i - 1] === gc.v[i] && gc.v[i + 1] === gc.v[i]) ? (gc.g[i + 1] - 2 * gc.g[i] + gc.g[i - 1]) / ((xs[1] - xs[0]) ** 2) : NaN);
    const fin = d2.filter(Number.isFinite).map(Math.abs).sort((a, b) => a - b);
    const q = fin.length ? fin[Math.floor(0.6 * fin.length)] * 2.5 : 10;
    const lo = Math.max(Math.min(...d2.filter(Number.isFinite)), -q);
    A = axes(P, { xMin: 0, xMax: 1, yMin: Math.min(lo * 1.1, -0.1 * q), yMax: q, xLabel: 'c', yLabel: 'g″(c)', pL: 58 });
    clip(P, A);
    ctx.fillStyle = 'rgba(230,169,120,0.22)'; ctx.fillRect(A.pL, A.Y(0), A.iW, A.Y(A.o.yMin) - A.Y(0));
    hline(ctx, A, 0, COL.dim, [], 0.7);
    line(ctx, xs, d2, A.X, A.Y, COL.a, 2 * dpr);
    vline(ctx, A, c, COL.a, [2 * dpr, 3 * dpr], 0.5); ctx.restore();
    $('gCaption').innerHTML = 'друга похідна g(c) (рис. 11c статті): де вона від\'ємна, однорідний сплав нестійкий навіть щодо малих хвиль складу — спінодальний розпад.';
  }
}

/* частка локального порядку за енергією: 0 — як у хаосі, 1 — як в ідеальній надструктурі БВ при T → 0 */
function locFrac() {
  const M = state.model, c = state.c, lv = state.live, sim = state.sim;
  const e = lv.n > 0 ? lv.se / lv.n : sim.Etot / sim.N;
  const q = M.eqEta(c, 0.02 * state.Ttop), eo = M.energyOf(c, q), ed = M.energyOf(c, { eta: 0, v: 0 });
  return Math.abs(ed - eo) > 1e-6 ? Math.max(0, Math.min(1, (ed - e) / (ed - eo))) : 0;
}
function updateStats() {
  const sim = state.sim, th = state.th, lv = state.live, o = state.lastOrder || sim.order(), sr = state.lastSro || sim.sro(), eb = eqEnergyBW();
  $('st_t').textContent = sim.time;
  const etaMC = lv.n > 0 ? lv.sn / lv.n : etaOf(o);
  $('st_eta').textContent = f3(etaMC) + (state.model.mix ? ' ' + state.model.variantName(expected().v) : '');
  $('st_etaBW').textContent = f3(Math.abs(th.r.eta)) + (state.model.mix && Math.abs(th.r.eta) > 1e-3 ? ' ' + state.model.variantName(th.r.v) : '');
  $('st_e').textContent = `${f3(lv.n > 0 ? lv.se / lv.n : sim.Etot / sim.N)} / ${f3(eb.e)}${eb.two ? '*' : ''}`;
  $('st_sro').textContent = f3(lv.n > 0 ? lv.ss / lv.n : sr.alpha);
  $('st_T0').textContent = th.T0 > 0 ? `${f3(th.T0)} · ${th.order === 'I' ? 'I' : 'II'}` : 'немає';
  $('st_acc').textContent = sim.tries ? (100 * sim.acc / sim.tries).toFixed(1) + ' %' : '—';
  $('st_N').textContent = `${sim.N}`;
  const tc = mcPeak(), tcScan = mcPeakScan(), parts = [phaseText()];
  if (eb.two) parts.push('* енергія БВ — суміш двох фаз за правилом важеля.');
  if (state.key === 'fcc') parts.push(`МК, обидві компоненти: η<sub>L1₂</sub> = ${f3(o.L12)}, η<sub>L1₀</sub> = ${f3(o.L10)}; картина: ${o.kind === '—' ? (locFrac() > 0.5 ? `глобального порядку немає, але енергетичний показник локального порядку Q<sub>E</sub> = ${f3(locFrac(), 2)} (це не частка впорядкованої фази); можлива причина — домени кількох варіантів, перевірте у кольорі «Домени»` : 'безлад') : o.kind === '?' ? 'невизначена (кілька доменів або змішаний стан)' : o.kind === '1ψ' ? 'переважає одна компонента концентраційної хвилі; структура за заселеностями підґраток не визначається' : o.kind}.`);
  if (state.key === 'fcc' && Math.abs(state.c - 0.5) > 0.1 && Math.abs(state.E2) < 0.05) parts.push('<b>Виродження ГЦК при c ≈ ¼, ¾ і E<sub>II</sub> = 0:</b> з лише першою сферою L1₂, D0₂₂ і довгоперіодні структури мають однакову енергію (антифазна межа по площині {100} нічого не коштує). Тому при охолодженні МК часто приходить до e = −3 (як L1₂), але з η<sub>L1₂</sub> = ⅔ або ½, а після охолодження з хаосу — ще менше через заморожені домени. Невелике E<sub>II</sub> &gt; 0 (0.1–0.2) знімає виродження на користь L1₂.');
  if (state.key === 'hcp') parts.push(`МК, обидва типи порядку: шари η = ${f3(o.layers)}, ряди η = ${f3(o.rows)}.`);
  if (state.key === 'hcp' && expected().v === 1 && Math.abs(state.E2) < 0.05) parts.push('<b>Виродження рядів у ГЩП:</b> багато різних упорядкувань мають ту саму енергію, що й ідеальні ряди, тож при e = −2(1 + κ) глобальне η<sub>ряди</sub> буває ⅙…⅔. Для чистого порядку — нагрівання з ідеальних рядів або E<sub>II</sub> ≈ 0.2.');
  const dg = degeneracy();
  if (dg) parts.push(dg.exact
    ? `<b>Виродження:</b> енергії ідеальних надструктур рівні (e = ${f3(dg.E[0])})${state.key === 'hcp' ? ', κ = ½: шари і ряди рівноцінні' : ''}; T₀ = ${f3(dg.T[0], 2)} і ${f3(dg.T[1], 2)}. МК може утворити домени обох типів.`
    : `<b>Близькі енергії конкурентних станів:</b> ${f3(dg.E[0])} і ${f3(dg.E[1])} (не точне виродження).`);
  if (state.key !== 'fcc' && state.key !== 'chain' && etaMC < 0.15 && locFrac() > 0.5) parts.push(`Глобальне η мале, але енергетичний показник локального порядку Q<sub>E</sub> = ${f3(locFrac(), 2)} (Q<sub>E</sub> = (e<sub>хаос</sub> − e)/(e<sub>хаос</sub> − e<sub>ідеал</sub>); це не частка впорядкованої фази). Можлива причина — антифазні домени: перевірте у кольорі «Домени».`);
  if (state.dyn === 'local' && sim.tries > 1000 && sim.acc / sim.tries < 0.01 && etaMC < 0.8) parts.push(`Прийнято лише ${(100 * sim.acc / sim.tries).toFixed(1)} % обмінів: при T = ${state.T.toFixed(2)} обмін сусідів майже заморожений, межі доменів практично не рухаються. Щоб домени укрупнились — відпал при вищій T (ближче до T<sub>peak</sub>), потім повільне охолодження.`);
  if (tc) parts.push(state.key === 'chain'
    ? `МК: максимум c<sub>V</sub> при T ≈ ${f3(tc, 2)} — <b>не фазовий перехід</b>: в 1D з короткодійною взаємодією дальнього порядку при T &gt; 0 немає.`
    : `МК: пік c<sub>V</sub> при T<sub>peak</sub> ≈ ${f3(tc, 2)} (${tcScan.dir === 'heat' ? 'нагрівання' : 'охолодження'}, оцінка T<sub>c</sub> для N = ${tcScan.N}) проти T₀ = ${f3(th.T0, 2)} у Брегга–Вільямса${th.exact ? `; точна T<sub>c</sub> = ${f3(th.exact.Tc)}` : ''}.`);
  parts.push(`усереднення за ${lv.n > 0 ? sim.time - lv.t0 : 0} MCS (${lv.n} вимірювань) при T = ${state.T.toFixed(2)} · фазова діаграма БВ: ${state.pd.done ? 'готова' : Math.round(100 * state.pd.row / state.pd.nT) + ' %'}`);
  $('st_extra').innerHTML = parts.join('<br>');
  $('phaseCaption').innerHTML = phaseText();
  const pl = $('progressLine'), sc = state.scan;
  if (sc) pl.innerHTML = `${state.running ? '' : '<b>пауза</b> — «Старт» продовжить, «Скинути» скасує · '}<b>${sc.dir === 'heat' ? 'нагрівання' : 'охолодження'}</b>: точка ${sc.k + 1}, T = ${f3(sc.T, 2)}, крок ${f3(sc.h, 3)}${sc.pass === 2 ? ' <b>(зменшений — біля переходу)</b>' : ''} · ${sc.n < sc.neq ? 'врівноваження' : 'вимірювання'} ${sc.n} / ${sc.neq + sc.nme} MCS (чергуються обмін будь-яких A–B і обмін сусідів)`;
  else if (state.scans.length) pl.innerHTML = state.scans.map(s => `${s.dir === 'heat' ? 'нагрівання' : 'охолодження'}, L = ${s.L} (N = ${s.N}): T<sub>peak</sub> ≈ <b>${f3(s.Tpeak, 2)}</b>`).join(' · ') + (state.key === 'chain' ? ' · у 1D це не температура переходу.' : ' · порівняйте T<sub>peak</sub> при різних L: справжній перехід дає пік, що загострюється і зсувається все менше.');
  else pl.innerHTML = 'Один прохід 0.12 → 1.12 T₀ (≈ 24 точки); біля переходу крок дрібнішає вчетверо. У кожній точці — ⟨η⟩, ⟨e⟩, c<sub>V</sub> з похибками; результати — на панелях v і vi. Зберігаються до 4 сканувань, щоб порівнювати L і напрям.';
}
/* коротке пояснення до режимів точності сканування з оцінкою тривалості для поточної ґратки */
const PREC_TXT = [
  '<b>швидко</b> — 120 MCS врівноваження + 240 вимірювання на кожну температуру. Видно форму кривих і грубе положення піку; біля переходів першого роду можливі перегрів і переохолодження, тож T<sub>peak</sub> «гуляє» від запуску до запуску.',
  '<b>звичайно</b> — 300 + 600 MCS. Баланс швидкості й точності для більшості дослідів.',
  '<b>довго</b> — 800 + 1600 MCS. Більше статистики: менші похибки й ближче до рівноваги біля переходу, приблизно втричі довше за «звичайно». Це довший прогін, а не гарантована точність: час автокореляції не оцінюється, тож для чисел повторіть сканування при кількох L і стартах.'
];
function updatePrecHint() {
  const P = PREC[state.prec], N = state.sim ? state.sim.N : 0;
  const sweeps = SCAN_N * (P.neq + P.nme) + 14 * (2 * P.neq + P.nme);   // базові кроки + додаткові дрібні біля переходу (оцінка)
  const sec = sweeps * N / 4e6;                                         // ≈ 4·10⁶ спроб обміну за секунду (заміряно в Chromium)
  const t = sec < 60 ? `≈ ${Math.max(1, Math.round(sec))} с` : `≈ ${(sec / 60).toFixed(1)} хв`;
  const P2 = PREC[state.prec];
  $('precHint').innerHTML = `${P2.neq} + ${P2.nme} MCS на точку · ${t} для N = ${N}`;
  $('precHint').title = PREC_TXT[state.prec].replace(/<[^>]+>/g, '');
  document.querySelectorAll('#precToggle button').forEach(b => { b.title = PREC_TXT[+b.dataset.view].replace(/<[^>]+>/g, ''); });
}
function updatePill() {
  const p = $('statusPill');
  p.classList.toggle('busy', !!state.scan && state.running); p.classList.toggle('ready', state.running && !state.scan);
  $('statusLabel').textContent = state.scan ? (state.running ? 'СКАНУВАННЯ' : 'СКАНУВАННЯ · ПАУЗА') : state.running ? 'RUN' : 'PAUSE';
  applyLocks();
}
/* підсвічування назв кольорів у підписах тим самим кольором, що на графіку */
const CAP_IDS = ['etaCaption', 'thCaption', 'kinCaption', 'gCaption', 'latCaption', 'phaseCaption'];
const CW = '[а-яіїєґ]*';
const CAP_RULES = [
  [new RegExp(`блідо-син${CW}`, 'g'), '#6f8fba'],
  [new RegExp(`(?<![а-яіїєґ])[Сс]ин(?:ій|я|і|іх|ю|ього)(?![а-яіїєґ])`, 'g'), '#0066cc'],
  [new RegExp(`(?<![а-яіїєґ])[Фф]іолетов${CW}`, 'g'), '#7c5fb8'],
  [new RegExp(`(?<![а-яіїєґ])[Тт]еракотов${CW}`, 'g'), '#c2410c'],
  [new RegExp(`(?<![а-яіїєґ])[Зз]елен${CW}`, 'g'), '#1d8348'],
  [new RegExp(`(?<![а-яіїєґ])[Оо]христ${CW}`, 'g'), '#b7791f'],
  [new RegExp(`(?<![а-яіїєґ])[Сс]ір(?:і|ий|а|е)(?![а-яіїєґ])`, 'g'), '#86868b'],
  [new RegExp(`(?<![а-яіїєґ])[Сс]вітл(?:ий|і)(?![а-яіїєґ])`, 'g'), '#8a96a8']
];
const CAP_NOUN = ' (?:короткий |суцільний )?(?:пунктир|точки|крива|кривою|ромб|квадрати|квадратики|вертикалі|відрізки|лінія|смуги)';
function colorizeText(txt, gView) {
  for (const [re, col0] of CAP_RULES) {
    const col = gView && col0 === '#b7791f' ? '#a8865a' : col0;
    txt = txt.replace(new RegExp(re.source + `(${CAP_NOUN})?`, 'g'), m => `<span class="cw" style="color:${col}">${m}</span>`);
  }
  return txt;
}
/* обробляємо лише текст поза тегами, щоб не зачепити атрибути */
function colorizeCaps() {
  for (const id of CAP_IDS) {
    const el = $(id); if (!el || el.innerHTML === el._done) continue;
    const html = el.innerHTML.replace(/(<[^>]+>)|([^<]+)/g, (m, tag, txt) => tag ? tag : colorizeText(txt, id === 'gCaption'));
    el.innerHTML = html; el._done = el.innerHTML;
  }
}
function redrawAll() { drawLattice(); latCaption(); drawPhase(); drawEta(); drawTh(); drawKin(); drawTheory(); updateStats(); colorizeCaps(); }

/* ============================================================
   КЕРУВАННЯ
   ============================================================ */
let structDD, dynDD, initDD, scenDD;
/* Після «Старт» (або сканування) ґратка, динаміка, початок, L, E_II і κ заблоковані до «Скинути»
   (пауза не розблоковує). Склад c і температура T лишаються доступними й під час прогону —
   повзунками або кліком на фазовій діаграмі; їх блокує лише сканування, яке саме задає T. */
const LOCKABLE = ['L', 'E2', 'kappa'];
const LOCK_REASON = 'Змінюється лише до старту. Натисніть «Скинути».';
const SCAN_REASON = 'Під час сканування температуру і склад задає саме сканування.';
function applyLocks() {
  if (!scenDD) return;
  const L = state.paramsLocked, sc = !!state.scan;
  for (const k of LOCKABLE) {
    const sl = $(k + '_slider'), blk = $('blk_' + k);
    sl.disabled = L || (k === 'kappa' && state.key !== 'hcp');
    blk.classList.toggle('is-locked', L); blk.title = L ? LOCK_REASON : '';
  }
  for (const d of [scenDD, structDD, dynDD, initDD]) { d.setDisabled(L); d.element.title = L ? LOCK_REASON : ''; }
  for (const id of ['scanHeatBtn', 'scanCoolBtn']) { $(id).disabled = L; $(id).title = L ? LOCK_REASON : ''; }
  document.querySelectorAll('#precToggle button').forEach(b => { b.disabled = L; });
  $('c_slider').disabled = sc; $('T_slider').disabled = sc;
  document.querySelectorAll('#stoichRow button').forEach(b => { b.disabled = sc; });
  for (const k of ['c', 'T']) { const blk = $('blk_' + k); blk.classList.toggle('is-locked', sc); blk.title = sc ? SCAN_REASON : ''; }
  $('phaseGraph').classList.toggle('scan-lock', sc);
}
function setParamsLocked(f) { state.paramsLocked = f; applyLocks(); }
function markCustom() { if (state.scen !== 'custom') { state.scen = 'custom'; scenDD && scenDD.setValue('custom'); } }
/* нова точка (c, T) на фазовій діаграмі. До старту — новий початковий стан; під час прогону — заміна атомів */
function snapC(v) {
  for (const f of STRUCTURES[state.key].cs) if (Math.abs(v - f) <= 0.0026) return f;
  return v;
}
function setPoint(c, T) {
  if (state.scan) return;
  if (T !== undefined) { state.T = T; computeTheoryT(); resetLive(); }
  if (c !== undefined && Math.abs(c - state.c) > 1e-9) {
    state.c = c; state.scans = []; computeTheory();
    if (state.paramsLocked) { state.sim.setComposition(c); resetLive(); record(); }
    else restartSim(state.init);
    markCustom();
  }
  syncControls(); state.needs = true;
}
function syncControls() {
  const hcp = state.key === 'hcp';
  $('kappa_slider').disabled = !hcp; $('blk_kappa').classList.toggle('off', !hcp);
  const mx = STRUCTURES[state.key].mix ? STRUCTURES[state.key].names : null;
  $('legOrd').textContent = mx ? mx[0] : 'впорядкована';
  $('legL10').style.display = mx ? '' : 'none'; if (mx) $('legL10').lastChild.textContent = mx[1];
  renderStoich();
  $('c_slider').value = state.c; $('c_val').textContent = state.c.toFixed(3);
  $('E2_slider').value = state.E2; $('E2_val').textContent = state.E2.toFixed(2);
  $('kappa_slider').value = state.kappa; $('kappa_val').textContent = state.kappa.toFixed(2);
  $('T_slider').value = state.T; $('T_val').textContent = state.T.toFixed(2);
  $('L_slider').max = LAT_L[state.key].length - 1; $('L_slider').value = state.Lidx;
  $('speed_slider').value = state.speedIdx; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×';
  structDD.setValue(state.key); dynDD.setValue(state.dyn); initDD.setValue(state.init);
  document.querySelectorAll('#viewToggle button').forEach(b => b.classList.toggle('active', b.dataset.view === state.view));
  scenDD && scenDD.setValue(state.scen);
  renderLegend();
  $('latSub').textContent = `· ${STRUCTURES[state.key].short}`;
  applyLocks();
}
/* кнопки точних стехіометричних складів (повзунок має крок 0.005 і не дає рівно ⅓, ⅔) */
const FRAC = { 0.25: '¼', 0.5: '½', 0.75: '¾', 0.4: '0.4' };
function fracLabel(c) { if (Math.abs(c - 1 / 3) < 1e-9) return '⅓'; if (Math.abs(c - 2 / 3) < 1e-9) return '⅔'; return FRAC[c] || c.toFixed(3); }
function renderStoich() {
  const box = $('stoichRow'); if (!box) return;
  const list = Array.from(new Set([...STRUCTURES[state.key].cs, 0.5]));
  if (state.key === 'chain') list.push(0.4);
  box.innerHTML = '<span class="stoich-label">точний склад:</span>' + list.map(c => `<button data-c="${c}" class="${Math.abs(c - state.c) < 1e-9 ? 'active' : ''}">${fracLabel(c)}</button>`).join('');
  box.querySelectorAll('button').forEach(b => b.addEventListener('click', () => setPoint(+b.dataset.c)));
}
function stopAll() { state.running = false; state.scan = null; updatePill(); }
/* повна перебудова: ґратка, склад або енергії змінились */
function fullRebuild() { stopAll(); state.scans = []; rebuildTheory(); rebuildSim(); syncControls(); state.needs = true; }
function applyPreset(k) {
  const p = PRESETS[k];
  Object.assign(state, { key: p.key, c: p.c, E2: p.E2, kappa: p.kappa, dyn: p.dyn, init: p.init, view: p.view, Lidx: LAT_LDEF[p.key] });
  state.T = p.T;
  fullRebuild();
  state.T = Math.min(p.T, state.Ttop); computeTheoryT(); resetLive();
  state.scen = k;
  syncControls();
}
function download(href, name) { const a = document.createElement('a'); a.download = name; a.href = href; a.click(); }
/* назви стовпців CSV: для ГЦК/ГЩП кожен параметр порядку підписаний своєю надструктурою, теорія — окремо для обох */
const CSV_NAMES = { fcc: ['L12', 'L10'], hcp: ['layers', 'rows'] };
function csvNames() { const nm = CSV_NAMES[state.key]; if (!nm) return null; const v = expected().v; return [nm[v], nm[1 - v]]; }
function csvHead() {
  const n = csvNames();
  return n ? `T,pass,eta_MC_${n[0]},d_eta_MC_${n[0]},eta_MC_${n[1]},e_MC,d_e,cV_MC,d_cV,alpha1_MC,eta_BW_${n[0]},eta_BW_${n[1]},BW_equilibrium_variant,eta_BW_equilibrium,e_BW_equilibrium`
           : 'T,pass,eta_MC,d_eta,e_MC,d_e,cV_MC,d_cV,alpha1_MC,eta_BW,e_BW';
}
function csvRow(p) {
  const M = state.model, c = state.c, q = M.eqEta(c, p.T), f = v => (+v).toPrecision(6), n = csvNames();
  if (!n) return [p.T, p.pass, p.eta, p.deta, p.e, p.de, p.cv, p.dcv, p.sro, Math.abs(q.eta), M.energyOf(c, q)].map(f).join(',');
  const v = expected().v, a = Math.abs(M.subs[v].eqEta(c, p.T).eta), b = Math.abs(M.subs[1 - v].eqEta(c, p.T).eta);
  const eqName = Math.abs(q.eta) > 1e-3 ? CSV_NAMES[state.key][q.v || 0] : 'disordered';
  return [p.T, p.pass, p.eta, p.deta, p.eta2 ?? NaN].map(f).concat([p.e, p.de, p.cv, p.dcv, p.sro, a, b].map(f), [eqName, f(Math.abs(q.eta)), f(M.energyOf(c, q))]).join(',');
}
function exportCSV() {
  const th = state.th, S = state.series;
  let out = `# model 9.1 ordering: lattice=${state.key}, L=${Lval()}, N=${state.sim.N}, c=${state.c}, E_I=-1, E_II=${state.E2}, kappa=${state.key === 'hcp' ? state.kappa : 1}, T0_BW=${th.T0}\n`;
  for (const sc of state.scans) {
    out += `# MC scan (${sc.dir}), L=${sc.L}, N=${sc.N}, T_peak(cV, smoothed)=${sc.Tpeak}; errors = 1 standard error over ${NB} blocks; pass 2 = reduced step near the transition (single monotonic pass)\n${csvHead()}\n`;
    for (const p of sc.pts) out += csvRow(p) + '\n';
  }
  out += `# current run history, dynamics=${state.dyn} (T, c, E_II, kappa recorded per point; c may change mid-run by random substitution)\nt_MCS,T,c,E_II,kappa,${csvNames() ? `eta_${csvNames()[0]},eta_${csvNames()[1]}` : 'eta,eta_alt'},e,alpha1\n` + S.t.map((t, k) => [t, S.T[k].toPrecision(5), S.c[k].toPrecision(5), S.E2[k], S.kappa[k], S.eta[k].toPrecision(5), (+S.eta2[k]).toPrecision(5), S.e[k].toPrecision(6), S.sro[k].toPrecision(5)].join(',')).join('\n');
  const url = URL.createObjectURL(new Blob([out], { type: 'text/csv' }));
  download(url, `ordering_${state.key}_c${state.c.toFixed(3)}.csv`); setTimeout(() => URL.revokeObjectURL(url), 1000);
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
  if (id === 'docs') { renderDocsFormulas(); window.scrollTo({ top: 0, behavior: 'instant' }); } else state.needs = true;
}
function setupDocsToc() {
  const sections = Array.from(document.querySelectorAll('.docs-content section[id]'));
  const links = Array.from(document.querySelectorAll('#docsTocList a'));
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
  structDD = buildCustomDropdown({ options: STRUCT_OPTIONS, value: state.key, onChange: v => {
    state.key = v; state.c = STRUCTURES[v].cs[0]; state.Lidx = LAT_LDEF[v];
    markCustom(); fullRebuild();
  } });
  $('structMount').appendChild(structDD.element);
  dynDD = buildCustomDropdown({ options: DYN_OPTIONS, value: state.dyn, onChange: v => { state.dyn = v; markCustom(); } });
  $('dynMount').appendChild(dynDD.element);
  initDD = buildCustomDropdown({ options: INIT_OPTIONS, value: state.init, onChange: v => { state.init = v; markCustom(); stopAll(); restartSim(v); } });
  $('initMount').appendChild(initDD.element);
  scenDD = buildCustomDropdown({ options: SCEN_OPTIONS, value: state.scen, onChange: v => { if (v !== 'custom') applyPreset(v); } });
  $('scenMount').appendChild(scenDD.element);
  // «Старт» після паузи продовжує і звичайний прогін, і сканування з того самого місця
  $('startBtn').addEventListener('click', () => { state.running = true; setParamsLocked(true); updatePill(); });
  // «Пауза» лише зупиняє: сканування не скасовується (скасовує його «Скинути»)
  $('pauseBtn').addEventListener('click', () => { state.running = false; updatePill(); state.needs = true; });
  // «Скинути» розблоковує дослід; виміряні сканування лишаються — щоб порівнювати T_peak при різних L
  $('resetBtn').addEventListener('click', () => { stopAll(); setParamsLocked(false); restartSim(state.init); state.needs = true; });
  $('csvBtn').addEventListener('click', exportCSV);
  $('scanHeatBtn').addEventListener('click', () => startScan('heat'));
  $('scanCoolBtn').addEventListener('click', () => startScan('cool'));
  $('c_slider').addEventListener('input', () => { $('c_val').textContent = (+$('c_slider').value).toFixed(3); });
  // повзунок має крок 0.005 і не містить рівно ⅓ і ⅔: значення поруч зі стехіометрією ґратки підтягуємо до точного дробу
  // (зокрема коли дослід відновлюється з посилання, де збережено значення повзунка)
  $('c_slider').addEventListener('change', () => setPoint(snapC(+$('c_slider').value)));
  $('T_slider').addEventListener('input', () => { if (state.scan) return; state.T = +$('T_slider').value; $('T_val').textContent = state.T.toFixed(2); computeTheoryT(); resetLive(); state.needs = true; });
  $('L_slider').addEventListener('input', () => { const L = LAT_L[state.key][+$('L_slider').value]; $('L_val').textContent = L; });
  // сканування при інших L не стираються — щоб порівнювати положення піку c_V для різних розмірів
  $('L_slider').addEventListener('change', () => { state.Lidx = +$('L_slider').value; markCustom(); stopAll(); rebuildSim(); if (state.key === 'chain') computeTheory(); state.needs = true; });
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×'; });
  $('layer_slider').addEventListener('input', () => { state.layerIdx = +$('layer_slider').value; $('layer_val').textContent = `${state.layerIdx + 1} / ${state.layers.length}`; state.needs = true; });
  for (const k of ['E2', 'kappa']) {
    $(k + '_slider').addEventListener('input', () => { $(k + '_val').textContent = (+$(k + '_slider').value).toFixed(2); });
    $(k + '_slider').addEventListener('change', () => {
      state[k] = +$(k + '_slider').value; state.scan = null; state.scans = []; markCustom();
      rebuildTheory(); state.sim.setEnergies(energiesMC()); state.sim.Etot = state.sim.totalEnergy(); resetLive(); syncControls(); updatePill(); state.needs = true;
    });
  }
  for (const [id, key] of [['dimToggle', 'dim3'], ['showToggle', 'show3d']])
    document.querySelectorAll(`#${id} button`).forEach(b => b.addEventListener('click', () => { state[key] = b.dataset.view; syncDim3(); state.needs = true; }));
  $('reset3dBtn').addEventListener('click', () => { Object.assign(cam, { yaw: 0.65, pitch: 0.42, zoom: 1 }); state.needs = true; });
  {
    const cv = $('latCanvas'); let drag = null;
    const on3d = () => state.sim.lat.dim === 3 && state.dim3 === '3d';
    cv.addEventListener('pointerdown', e => { if (!on3d()) return; drag = { x: e.clientX, y: e.clientY }; cv.setPointerCapture(e.pointerId); });
    cv.addEventListener('pointermove', e => {
      if (!drag) return;
      cam.yaw += (e.clientX - drag.x) * 0.008;
      cam.pitch = Math.max(-1.45, Math.min(1.45, cam.pitch + (e.clientY - drag.y) * 0.008));
      drag = { x: e.clientX, y: e.clientY }; if (!state.running) drawLattice();
    });
    const up = () => { drag = null; };
    cv.addEventListener('pointerup', up); cv.addEventListener('pointercancel', up);
    cv.addEventListener('wheel', e => { if (!on3d()) return; e.preventDefault(); cam.zoom = Math.max(0.4, Math.min(4, cam.zoom * Math.exp(-e.deltaY * 0.0012))); if (!state.running) drawLattice(); }, { passive: false });
  }
  for (const [id, key] of [['viewToggle', 'view'], ['gToggle', 'gView'], ['thToggle', 'thView'], ['kinToggle', 'kinView'], ['precToggle', 'prec']])
    document.querySelectorAll(`#${id} button`).forEach(b => b.addEventListener('click', () => {
      document.querySelectorAll(`#${id} button`).forEach(x => x.classList.toggle('active', x === b));
      state[key] = key === 'prec' ? +b.dataset.view : b.dataset.view; state.needs = true;
      if (key === 'prec') updatePrecHint();
      if (key === 'view') syncDim3();
    }));
  $('phaseGraph').addEventListener('click', ev => {
    const A = phaseAxes; if (!A || state.scan) return;
    const r = $('phaseGraph').getBoundingClientRect(), dpr = window.devicePixelRatio || 1;
    const px = (ev.clientX - r.left) * dpr, py = (ev.clientY - r.top) * dpr;
    const c = (px - A.pL) / A.iW, T = (A.H - A.pB - py) / A.iH * state.Ttop;
    if (c < 0.02 || c > 0.98 || T <= 0 || T > state.Ttop) return;
    setPoint(Math.round(c * 200) / 200, T);
  });
  const pngs = { pngLatBtn: 'latCanvas', pngPhaseBtn: 'phaseGraph', pngEtaBtn: 'etaGraph', pngThBtn: 'thGraph', pngKinBtn: 'kinGraph', pngGBtn: 'gGraph' };
  for (const [b, c] of Object.entries(pngs)) $(b).addEventListener('click', () => download(window.labExportShot ? labExportShot($(c), redrawAll) : $(c).toDataURL(), `ordering_${state.key}_${c}.png`));
  attachInfo();
  addEventListener('resize', () => { state.needs = true; });
}

let frame = 0;
function loop() {
  requestAnimationFrame(loop);
  const onSim = $('page-sim').classList.contains('active');
  if (!onSim) { pdStep(10); return; }
  let progressed = pdStep(state.running ? 5 : 14);
  if (state.running) {
    const t0 = performance.now();
    if (state.scan) scanStep(26);
    else {
      const n = speedSteps();
      for (let k = 0; k < n; k++) { state.sim.sweep(state.T, state.dyn === 'global'); record(); if (performance.now() - t0 > 28) break; }
    }
    if (!(state.sim.lat.dim === 3 && state.dim3 === '3d') || frame % 3 === 0) drawLattice();
    if (++frame % 3 === 0) { drawEta(); drawTh(); drawKin(); updateStats(); if (progressed || frame % 30 === 0) drawPhase(); latCaption(); colorizeCaps(); }
    else if (progressed) drawPhase();
  } else if (state.needs) { redrawAll(); state.needs = false; }
  else if (progressed) { drawPhase(); updateStats(); }
}

bindUI();
applyPreset('brass');
setupDocsToc();
requestAnimationFrame(loop);
