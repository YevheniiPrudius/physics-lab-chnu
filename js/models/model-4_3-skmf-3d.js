'use strict';
/* ============================================================
   ДВИГУН МОДЕЛІ 4.3 · SKMF у трьох вимірах
   Кубічні ґратки з періодичними межами: проста кубічна (Z = 6),
   ОЦК (Z = 8) і ГЦК (Z = 12), куб із L×L×L елементарних комірок.
   Крок записано у формі «gather»: кожен вузол сам підсумовує потоки
   з усіма Z сусідами. Так само працює GPU-версія, тому
   обидві гілки рахують ту саму формулу.
   Шум — хеш від (менший і більший номер вузлів зв'язку, крок), а не генератор
   зі станом: тоді обидва кінці зв'язку дістають однакові числа, потік виходить
   точно антисиметричним і маса зберігається без спеціальних заходів.
   ============================================================ */
/* Три типи ґратки задаються однаково: базисом (положення вузлів усередині
   кубічної комірки) і набором векторів до найближчих сусідів. Таблиця сусідів
   будується з цього автоматично, тому додати нову ґратку — це два рядки.
     sc  — один вузол у комірці, Z = 6 (вектори ±e)
     bcc — кут і центр, Z = 8 (вектори (±½,±½,±½))
     fcc — кут і три центри граней, Z = 12 (вектори (±½,±½,0) та перестановки) */
function perms(v) {                                   // усі знакові комбінації й перестановки
  const out = new Set();
  const idx = [[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]];
  for (const p of idx) for (const sx of [1,-1]) for (const sy of [1,-1]) for (const sz of [1,-1]) {
    const w = [v[p[0]]*sx, v[p[1]]*sy, v[p[2]]*sz];
    out.add(w.map(x => (x === 0 ? 0 : x)).join(','));
  }
  return [...out].map(s => s.split(',').map(Number));
}
const LATTICES = {
  sc:  { Z: 6,  label: 'проста кубічна', basis: [[0,0,0]], vecs: perms([1,0,0]) },
  bcc: { Z: 8,  label: 'ОЦК',  basis: [[0,0,0],[.5,.5,.5]], vecs: perms([.5,.5,.5]) },
  fcc: { Z: 12, label: 'ГЦК',  basis: [[0,0,0],[.5,.5,0],[.5,0,.5],[0,.5,.5]], vecs: perms([.5,.5,0]) }
};

/* Хеш (вузол, вузол, крок) → рівномірне число з [0, 1).
   Три раунди перемішування типу murmur3/splitmix: кожен біт результату залежить
   від усіх бітів ключа. Незалежність це не доводить, але перевірка дисперсії складу
   не виявила помітних кореляцій ні між сусідніми зв'язками, ні між сусідніми кроками. Попередній однораундовий хеш давав кореляції,
   через які дисперсія складу була в 2.5–7 разів меншою за теоретичну. */
function mix32(h) {
  h ^= h >>> 16; h = Math.imul(h, 0x7feb352d);
  h ^= h >>> 15; h = Math.imul(h, 0x846ca68b);
  h ^= h >>> 16; return h >>> 0;
}
// key — ключ прогону, виведений із зерна: без нього кожен запуск з тими самими
// параметрами повторював би ту саму реалізацію шуму.
function hash01(a, b, c, key) {
  const h = mix32(mix32(mix32((a ^ key) >>> 0) ^ b) ^ Math.imul(c, 0x85ebca6b));
  return h / 4294967296;
}
function seedKey(seed) { return (mix32((seed >>> 0) || 1) ^ 0x9e3779b9) >>> 0; }
function binodal3(Tstar) {                       // T* = T/T_c, T_c = ZV/2k_B
  if (Tstar >= 1) return 0.5;
  const a = 2 / Tstar;
  let lo = 1e-12, hi = 0.5 - 1e-12;
  for (let k = 0; k < 200; k++) {
    const m = 0.5 * (lo + hi);
    if (Math.log(m / (1 - m)) - a * (2 * m - 1) > 0) hi = m; else lo = m;
  }
  return 0.5 * (lo + hi);
}
function spinodal3(Tstar) { const d = 1 - Tstar; return d <= 0 ? 0.5 : 0.5 * (1 - Math.sqrt(d)); }

class SKMF3D {
  /* o: {L, Tstar, c0, M, An, seed, init_, lattice:'sc'|'bcc'|'fcc'} */
  init(o) {
    Object.assign(this, o);
    this.lattice = o.lattice || 'sc';
    const spec = LATTICES[this.lattice];
    this.Z = spec.Z; this.basis = spec.basis; this.vecs = spec.vecs;
    this.nSub = spec.basis.length;
    const L = this.L, L2 = L * L, cells = L * L2;
    const N = this.nSub * cells;
    this.N = N; this.L2 = L2; this.cells = cells;
    this.kT = this.Tstar * this.Z / 2;             // V = 1, k_BT_c = ZV/2
    this.c = new Float64Array(N);
    this.cNew = new Float64Array(N);
    this.S = new Float64Array(N);
    this.E1 = new Float64Array(N);
    this.E2 = new Float64Array(N);
    this.nb = new Int32Array(this.Z * N);
    this.nbTable = this.buildNeighbourTable();      // [підґратка][напрям] = {d:[dx,dy,dz], t:підґратка}
    const idx = (x, y, z, s) => s * cells + ((z % L + L) % L) * L2 + ((y % L + L) % L) * L + ((x % L + L) % L);
    for (let s = 0; s < this.nSub; s++) for (let z = 0; z < L; z++) for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      const i = idx(x, y, z, s), o = this.Z * i;
      for (let k = 0; k < this.Z; k++) {
        const e = this.nbTable[s][k];
        this.nb[o + k] = idx(x + e.d[0], y + e.d[1], z + e.d[2], e.t);
      }
    }
    let sd = (this.seed || 1) >>> 0;
    const rnd = () => { sd ^= sd << 13; sd >>>= 0; sd ^= sd >> 17; sd ^= sd << 5; sd >>>= 0; return sd / 4294967296; };
    if (this.init_ === 'slab') {
      const cb = binodal3(this.Tstar);
      for (let i = 0; i < N; i++) this.c[i] = this.pos(i)[0] < L / 2 ? 1 - cb : cb;
    } else {
      for (let i = 0; i < N; i++) this.c[i] = this.c0 + 1e-4 * (2 * rnd() - 1);
    }
    this.key = seedKey(this.seed || 1);
    this.chooseDt();
    this.mass0 = this.meanC();
    this.time = 0; this.steps = 0;
  }

  /* Для кожної підґратки шукаємо, у яку підґратку веде кожен вектор сусіда
     і на скільки комірок при цьому треба зсунутись. */
  buildNeighbourTable() {
    const table = [];
    for (let s = 0; s < this.nSub; s++) {
      const row = [];
      for (const v of this.vecs) {
        const target = [0, 1, 2].map(a => this.basis[s][a] + v[a]);
        let found = null;
        for (let t = 0; t < this.nSub && !found; t++) {
          const d = [0, 1, 2].map(a => target[a] - this.basis[t][a]);
          if (d.every(x => Math.abs(x - Math.round(x)) < 1e-9)) found = { d: d.map(Math.round), t };
        }
        if (!found) throw new Error('вектор сусіда не потрапляє в жоден вузол базису');
        row.push(found);
      }
      table.push(row);
    }
    return table;
  }

  /* справжні координати вузла — для малювання */
  pos(i) {
    const L = this.L, s = Math.floor(i / this.cells), j = i - s * this.cells;
    const b = this.basis[s];
    return [(j % L) + b[0], (Math.floor(j / L) % L) + b[1], Math.floor(j / this.L2) + b[2]];
  }

  chooseDt() {
    const V = 1, M = this.M, kT = this.kT, Z = this.Z;
    const Gmax = Math.exp(Z * (Math.max(0, M - V) + Math.max(0, M + V)) / kT);
    // Крок з умови позитивності для частот разом із шумом: Γ' ≤ Γ_max + √3·A_n/√dt,
    // і dt·Z·Γ' ≤ κ  →  Z·Γ_max·dt + Z·√3·A_n·√dt ≤ κ (квадратне рівняння на √dt).
    // Тоді обмежувач потоку спрацьовує рідко — лише коли шум робить зворотну частоту від'ємною.
    // Для ОЦК і ГЦК запас κ зменшено як 6/Z: обмежувач на зв'язок там жорсткіший (1/Z наявного),
    // і без цього він частіше зрізав би великі флуктуації, занижуючи дисперсію складу.
    const kappa = 0.9 * Math.min(1, 6 / Z);
    const a = Z * Gmax, b = Z * Math.sqrt(3) * (this.An || 0);
    const x = (-b + Math.sqrt(b * b + 4 * kappa * a)) / (2 * a);
    this.dtMax = Math.min(0.02, x * x);
    this.dt = this.dtMax;
  }
  meanC() { let s = 0; for (let i = 0; i < this.N; i++) s += this.c[i]; return s / this.N; }
  variance() { const m = this.meanC(); let s = 0; for (let i = 0; i < this.N; i++) s += (this.c[i] - m) ** 2; return s / this.N; }

  step() {
    const N = this.N, c = this.c, cNew = this.cNew, S = this.S, E1 = this.E1, E2 = this.E2, nb = this.nb, Z = this.Z;
    const V = 1, kT = this.kT, dt = this.dt, M = this.M;
    const a = (M - V) / kT, b = (M + V) / kT;
    const noise = this.An > 0 ? this.An / Math.sqrt(dt) * Math.sqrt(3) : 0;
    const st = this.steps + 1, key = this.key;
    for (let i = 0; i < N; i++) {
      const o = Z * i; let s = 0;
      for (let k = 0; k < Z; k++) s += c[nb[o + k]];
      S[i] = s;
    }
    for (let i = 0; i < N; i++) { E1[i] = Math.exp(a * S[i]); E2[i] = Math.exp(b * S[i]); }
    for (let i = 0; i < N; i++) {
      const ci = c[i], e1 = E1[i], e2 = E2[i], o = Z * i;
      let acc = 0;
      for (let k = 0; k < Z; k++) {
        const j = nb[o + k], cj = c[j];
        // Ключ зв'язку не залежить від того, з якого кінця ми дивимось: беремо
        // саму пару індексів. Номер напрямку для цього не годиться — у ОЦК
        // діагональний зв'язок має різні номери з боку кута і з боку центру,
        // через що шум ставав несиметричним і маса пливла.
        const lo = i < j ? i : j, hi = i < j ? j : i;
        const r1 = hash01(lo, hi, st, key), r2 = hash01(hi, lo, st, key);
        // r1 завжди належить потоку «від меншого індексу», r2 — зворотному
        const fwd = i < j;
        const Gij = e1 * E2[j] + noise * (2 * (fwd ? r1 : r2) - 1);
        const Gji = E1[j] * e2 + noise * (2 * (fwd ? r2 : r1) - 1);
        let q = dt * (ci * (1 - cj) * Gij - cj * (1 - ci) * Gji);
        const cap = q > 0 ? Math.min(ci, 1 - cj) / Z : Math.min(cj, 1 - ci) / Z;
        if (q > cap) q = cap; else if (q < -cap) q = -cap;
        acc -= q;
      }
      let v = ci + acc;
      cNew[i] = v < 0 ? 0 : v > 1 ? 1 : v;
    }
    this.c.set(cNew);
    this.time += dt; this.steps++;
  }

  precipitates(threshold = 0.5, minSize = 8, aRich = true) {
    const N = this.N, c = this.c, nb = this.nb, seen = new Uint8Array(N), st = new Int32Array(N);
    const inPhase = i => aRich ? c[i] > threshold : c[i] < threshold;
    const sizes = [];
    for (let i0 = 0; i0 < N; i0++) {
      if (seen[i0] || !inPhase(i0)) continue;
      let sp = 0, size = 0; st[sp++] = i0; seen[i0] = 1;
      while (sp) {
        const i = st[--sp]; size++;
        for (let k = 0; k < this.Z; k++) { const j = nb[this.Z * i + k]; if (!seen[j] && inPhase(j)) { seen[j] = 1; st[sp++] = j; } }
      }
      if (size >= minSize) sizes.push(size);
    }
    return sizes;
  }
  histogram(bins = 50) {
    const h = new Float64Array(bins);
    for (let i = 0; i < this.N; i++) h[Math.min(bins - 1, Math.floor(this.c[i] * bins))]++;
    return h;
  }
}


/* ============================================================
   GPU-ГІЛКА (WebGL2): той самий крок SKMF, але на відеокарті.
   Куб L×L×L зберігається як атлас зрізів у текстурі R32F.
   Прохід 1: P(r) = (c, exp(aS), exp(bS)), S — сума концентрацій по Z сусідах (текстура RGBA32F).
   Прохід 2: нова концентрація за формулою «gather» з готових множників.
   Шум — той самий хеш, що на процесорі, від (номери вузлів зв'язку, крок), тож
   обидва кінці зв'язку бачать те саме число і маса зберігається.
   ============================================================ */
const GPU_VS = `#version 300 es
in vec2 p; void main(){ gl_Position = vec4(p, 0.0, 1.0); }`;

const GPU_COMMON = `#version 300 es
precision highp float; precision highp int; precision highp sampler2D;
uniform sampler2D uC; uniform sampler2D uS;
uniform int uL, uTiles, uStep, uNsub;
uniform uint uKey;
uniform ivec4 uNb[48];      // [підґратка*12 + напрям] = (dx, dy, dz, підґратка сусіда)
uniform float uA, uB, uDt, uNoise;
uniform float uZ;

/* Для ОЦК зрізів удвічі більше: перші L — кути, наступні L — центри,
   тобто «шар» = s*L + z. */
ivec3 decode(ivec2 t) {                       // координата в атласі → (x, y, шар)
  int tile = (t.y / uL) * uTiles + (t.x / uL);
  return ivec3(t.x % uL, t.y % uL, tile);
}
/* Цілочисельні ділення й остачі на відеокарті дорогі (емулюються десятками інструкцій),
   а саме вони, а не exp, з'їдали більшу частину кроку. Тому: періодичне замикання
   через порівняння (зсув сусіда завжди −1, 0 або +1), а номер плитки атласу —
   через ділення чисел з рухомою комою (точне для цілих до 2²⁰). */
int wrapS(int a) { return a < 0 ? a + uL : (a >= uL ? a - uL : a); }
ivec2 encodeF(int layer, int x, int y) {      // (шар, x, y) → координата в атласі
  int ty = int((float(layer) + 0.5) / float(uTiles));
  int tx = layer - ty * uTiles;
  return ivec2(tx * uL + x, ty * uL + y);
}
int siteIndex(ivec3 v) { return (v.z * uL + v.y) * uL + v.x; }   // шар уже містить підґратку

uint mix32(uint h) {
  h ^= h >> 16u; h *= 0x7feb352du;
  h ^= h >> 15u; h *= 0x846ca68bu;
  h ^= h >> 16u; return h;
}
float hash01(int a, int b, int c) {           // те саме, що hash01 у JS, але 24 біти (точність float)
  uint h = mix32(mix32(mix32(uint(a) ^ uKey) ^ uint(b)) ^ (uint(c) * 0x85ebca6bu));
  return float(h >> 8u) / 16777216.0;
}`;

/* Прохід 1: для кожного вузла P = (c, exp(aS), exp(bS)), S — сума c по Z сусідах.
   Експоненти рахуються один раз на вузол, а не для кожного зв'язку з обох кінців. */
const GPU_FS_S = GPU_COMMON + `
out vec4 outP;
void main(){
  ivec2 t = ivec2(gl_FragCoord.xy);
  ivec3 v = decode(t);                       // v.z — «шар» = підґратка*L + z
  int sub = v.z / uL, z = v.z - sub * uL;
  float s = 0.0;
  int nZ = int(uZ);
  for (int k = 0; k < 12; k++) {
    if (k >= nZ) break;
    ivec4 e = uNb[sub * 12 + k];
    s += texelFetch(uC, encodeF(e.w * uL + wrapS(z + e.z), wrapS(v.x + e.x), wrapS(v.y + e.y)), 0).r;
  }
  outP = vec4(texelFetch(uC, t, 0).r, exp(uA * s), exp(uB * s), 0.0);
}`;

/* Прохід 2: нова концентрація у формі «gather». Γ_ij = exp(aS_i)·exp(bS_j),
   Γ_ji = exp(aS_j)·exp(bS_i) — ті самі формули, що на процесорі. */
const GPU_FS_STEP = GPU_COMMON + `
out float outC;
void main(){
  ivec2 t = ivec2(gl_FragCoord.xy);
  ivec3 v = decode(t);
  vec4 Pi = texelFetch(uS, t, 0);
  float ci = Pi.x, e1 = Pi.y, e2 = Pi.z;
  int idx = siteIndex(v);
  float acc = 0.0;
  int nZ = int(uZ);
  int sub = v.z / uL, z = v.z - sub * uL;
  for (int k = 0; k < 12; k++) {
    if (k >= nZ) break;
    ivec4 e = uNb[sub * 12 + k];
    int wx = wrapS(v.x + e.x), wy = wrapS(v.y + e.y), wl = e.w * uL + wrapS(z + e.z);
    vec4 Pj = texelFetch(uS, encodeF(wl, wx, wy), 0);
    float cj = Pj.x;
    int jdx = (wl * uL + wy) * uL + wx;
    int lo = min(idx, jdx), hi = max(idx, jdx);
    float r1 = hash01(lo, hi, uStep);
    float r2 = hash01(hi, lo, uStep);
    bool fwd = idx < jdx;
    float Gij = e1 * Pj.z + uNoise * (2.0 * (fwd ? r1 : r2) - 1.0);
    float Gji = Pj.y * e2 + uNoise * (2.0 * (fwd ? r2 : r1) - 1.0);
    float q = uDt * (ci * (1.0 - cj) * Gij - cj * (1.0 - ci) * Gji);
    float cap = (q > 0.0) ? min(ci, 1.0 - cj) / uZ : min(cj, 1.0 - ci) / uZ;
    q = clamp(q, -cap, cap);
    acc -= q;
  }
  outC = clamp(ci + acc, 0.0, 1.0);
}`;

/* Хмара точок прямо з текстури поля. Вершина № i — вузол i: шейдер сам читає c,
   відбирає вузли фази меншості (для «Поверхні» — з сусідом іншої фази), проріджує тим
   самим відбором за номером вузла, що й процесорне малювання, і проектує вузол так само.
   Усі точки одного кольору, тож змішування «over» не залежить від порядку малювання —
   сортування за глибиною не потрібне, а результат той самий, що й у відсортованої хмари. */
const GPU_VS_PTS = `#version 300 es
precision highp float; precision highp int; precision highp sampler2D;
uniform sampler2D uC;
uniform int uL, uTiles, uZi, uCells;
uniform ivec4 uNb[48];
uniform vec3 uBasis[4];
uniform vec2 uCenter, uView;
uniform float uScale, uR, uCyw, uSyw, uCp, uSp;
uniform bool uMinA, uSurf;
uniform uint uStride;
out float vA;
int wrapS(int a) { return a < 0 ? a + uL : (a >= uL ? a - uL : a); }
ivec2 encodeF(int layer, int x, int y) {
  int ty = int((float(layer) + 0.5) / float(uTiles));
  int tx = layer - ty * uTiles;
  return ivec2(tx * uL + x, ty * uL + y);
}
void hide() { gl_Position = vec4(2.0, 2.0, 2.0, 1.0); gl_PointSize = 1.0; vA = 0.0; }
void main(){
  int i = gl_VertexID;
  int sb = i / uCells, j = i - sb * uCells, L2 = uL * uL;
  int z = j / L2, rem = j - z * L2, y = rem / uL, x = rem - y * uL;
  float v = texelFetch(uC, encodeF(sb * uL + z, x, y), 0).r;
  if (!(uMinA ? v > 0.5 : v < 0.5)) { hide(); return; }
  if (uStride > 1u && ((uint(i) * 0x9E3779B1u) % uStride) != 0u) { hide(); return; }
  if (uSurf) {
    bool interior = true;
    for (int k = 0; k < 12; k++) {
      if (k >= uZi) break;
      ivec4 e = uNb[sb * 12 + k];
      float vj = texelFetch(uC, encodeF(e.w * uL + wrapS(z + e.z), wrapS(x + e.x), wrapS(y + e.y)), 0).r;
      if (!(uMinA ? vj > 0.5 : vj < 0.5)) { interior = false; break; }
    }
    if (interior) { hide(); return; }
  }
  vec3 b = uBasis[sb];
  float h = float(uL) * 0.5;
  float X = float(x) + b.x - h, Y = float(y) + b.y - h, Zc = float(z) + b.z - h;
  float x1 = X * uCyw + Zc * uSyw, z1 = -X * uSyw + Zc * uCyw;
  float y1 = Y * uCp - z1 * uSp, d = Y * uSp + z1 * uCp;
  vec2 p = uCenter + vec2(x1, y1) * uScale;            // пікселі, початок угорі зліва
  gl_Position = vec4(p.x / uView.x * 2.0 - 1.0, 1.0 - p.y / uView.y * 2.0, 0.0, 1.0);
  gl_PointSize = uR;
  float vv = uMinA ? v : 1.0 - v;
  float fade = 0.35 + 0.65 * (1.0 - (d / float(uL) + 0.5));
  vA = clamp(0.9 * (2.0 * vv - 1.0) * fade, 0.0, 1.0);   // однорідний стан (c ≈ 0.5) прозорий
}`;
const GPU_FS_PTS = `#version 300 es
precision highp float;
in float vA;
out vec4 o;
void main(){ o = vec4(vec3(0.0, 102.0 / 255.0, 204.0 / 255.0) * vA, vA); }   // premultiplied alpha
`;

class SKMFGpu {
  /* перевіряємо один раз і запам'ятовуємо: інакше кожен перезапуск (клік по діаграмі,
     зміна L чи ґратки) створював би новий пробний контекст, а браузер тримає їх обмежену кількість */
  static available() {
    if (SKMFGpu._avail !== undefined) return SKMFGpu._avail;
    let ok = false;
    try {
      const gl = document.createElement('canvas').getContext('webgl2');
      ok = !!(gl && gl.getExtension('EXT_color_buffer_float'));
      const lc = gl && gl.getExtension('WEBGL_lose_context');
      if (lc) lc.loseContext();                    // пробний контекст одразу звільняємо
    } catch (e) { ok = false; }
    return (SKMFGpu._avail = ok);
  }
  init(cpu) {                                   // cpu — екземпляр SKMF3D (джерело параметрів і поля)
    this.cpu = cpu;
    const L = cpu.L;
    this.L = L;
    this.layers = cpu.nSub * L;                          // підґратки йдуть шарами
    this.tiles = Math.ceil(Math.sqrt(this.layers));
    this.W = this.tiles * L;
    this.H = Math.ceil(this.layers / this.tiles) * L;
    const canvas = document.createElement('canvas');
    canvas.width = this.W; canvas.height = this.H;
    this.canvas = canvas;                              // на ньому ж малюється хмара точок
    const gl = canvas.getContext('webgl2', { antialias: false, preserveDrawingBuffer: false, premultipliedAlpha: true });
    if (!gl || !gl.getExtension('EXT_color_buffer_float')) throw new Error('WebGL2 з float-текстурами недоступний');
    this.gl = gl;
    const mk = (type, src) => { const s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s);
      if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s)); return s; };
    const prog = (fsSrc) => { const p = gl.createProgram();
      gl.attachShader(p, mk(gl.VERTEX_SHADER, GPU_VS)); gl.attachShader(p, mk(gl.FRAGMENT_SHADER, fsSrc));
      gl.linkProgram(p); if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p)); return p; };
    this.pS = prog(GPU_FS_S); this.pStep = prog(GPU_FS_STEP);
    this.pPts = gl.createProgram();
    gl.attachShader(this.pPts, mk(gl.VERTEX_SHADER, GPU_VS_PTS)); gl.attachShader(this.pPts, mk(gl.FRAGMENT_SHADER, GPU_FS_PTS));
    gl.linkProgram(this.pPts); if (!gl.getProgramParameter(this.pPts, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(this.pPts));
    this.vaoPts = gl.createVertexArray();             // точки без атрибутів: усе з gl_VertexID
    const vao = gl.createVertexArray(); gl.bindVertexArray(vao); this.vao = vao;
    const buf = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, buf);
    gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1,-1, 3,-1, -1,3]), gl.STATIC_DRAW);
    gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);
    const tex = () => { const t = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, t);
      gl.texStorage2D(gl.TEXTURE_2D, 1, gl.R32F, this.W, this.H);
      for (const p of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, p, gl.NEAREST);
      for (const p of [gl.TEXTURE_WRAP_S, gl.TEXTURE_WRAP_T]) gl.texParameteri(gl.TEXTURE_2D, p, gl.CLAMP_TO_EDGE);
      return t; };
    this.texC = [tex(), tex()];
    this.texS = gl.createTexture();                  // (c, exp(aS), exp(bS), —) для кроку
    gl.bindTexture(gl.TEXTURE_2D, this.texS);
    gl.texStorage2D(gl.TEXTURE_2D, 1, gl.RGBA32F, this.W, this.H);
    for (const p of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, p, gl.NEAREST);
    for (const p of [gl.TEXTURE_WRAP_S, gl.TEXTURE_WRAP_T]) gl.texParameteri(gl.TEXTURE_2D, p, gl.CLAMP_TO_EDGE);
    this.fbo = gl.createFramebuffer();
    // таблиця сусідів у вигляді, зручному для шейдера
    this.nbFlat = new Int32Array(48 * 4);
    for (let s = 0; s < cpu.nSub; s++) for (let k = 0; k < cpu.Z; k++) {
      const e = cpu.nbTable[s][k], o = 4 * (s * 12 + k);
      this.nbFlat[o] = e.d[0]; this.nbFlat[o + 1] = e.d[1]; this.nbFlat[o + 2] = e.d[2]; this.nbFlat[o + 3] = e.t;
    }
    this.cur = 0;
    this.upload(cpu.c);
    this.readBuf = new Float32Array(this.W * this.H);
  }
  atlasFromField(field) {
    const L = this.L, out = new Float32Array(this.W * this.H);
    for (let z = 0; z < this.layers; z++) {
      const tx = (z % this.tiles) * L, ty = Math.floor(z / this.tiles) * L;
      for (let y = 0; y < L; y++) for (let x = 0; x < L; x++)
        out[(ty + y) * this.W + tx + x] = field[(z * L + y) * L + x];
    }
    return out;
  }
  fieldFromAtlas(atlas, out) {
    const L = this.L;
    for (let z = 0; z < this.layers; z++) {
      const tx = (z % this.tiles) * L, ty = Math.floor(z / this.tiles) * L;
      for (let y = 0; y < L; y++) for (let x = 0; x < L; x++)
        out[(z * L + y) * L + x] = atlas[(ty + y) * this.W + tx + x];
    }
    return out;
  }
  upload(field) {
    const gl = this.gl;
    gl.bindTexture(gl.TEXTURE_2D, this.texC[this.cur]);
    gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, 0, this.W, this.H, gl.RED, gl.FLOAT, this.atlasFromField(field));
  }
  download(out) {
    const gl = this.gl;
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.fbo);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, this.texC[this.cur], 0);
    gl.readPixels(0, 0, this.W, this.H, gl.RED, gl.FLOAT, this.readBuf);
    return this.fieldFromAtlas(this.readBuf, out);
  }
  pass(prog, target, uniforms) {
    const gl = this.gl;
    if (!prog._loc) {                                // розташування uniform-ів шукаємо один раз
      const cache = {};
      prog._loc = n => (n in cache ? cache[n] : (cache[n] = gl.getUniformLocation(prog, n)));
    }
    const U = prog._loc;
    gl.useProgram(prog);
    gl.bindVertexArray(this.vao);
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.fbo);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, target, 0);
    gl.viewport(0, 0, this.W, this.H);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, this.texC[this.cur]);
    gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, this.texS);
    // незмінні uniform-и (розмір, ґратка, таблиця сусідів, номери текстурних блоків) програма
    // пам'ятає сама, тож задаємо їх один раз, а не на кожному з двох проходів кожного кроку
    if (!prog._static) {
      gl.uniform1i(U('uC'), 0);
      gl.uniform1i(U('uS'), 1);
      gl.uniform1i(U('uL'), this.L);
      gl.uniform1i(U('uTiles'), this.tiles);
      gl.uniform1i(U('uNsub'), this.cpu.nSub);
      gl.uniform1f(U('uZ'), this.cpu.Z);
      gl.uniform4iv(U('uNb[0]'), this.nbFlat);
      prog._static = true;
    }
    const locKey = U('uKey'); if (locKey) gl.uniform1ui(locKey, this.cpu.key >>> 0);
    for (const [k, v] of Object.entries(uniforms)) {
      const loc = U(k);
      if (loc) (Number.isInteger(v) && k === 'uStep') ? gl.uniform1i(loc, v) : gl.uniform1f(loc, v);
    }
    gl.drawArrays(gl.TRIANGLES, 0, 3);
  }
  /* Намалювати хмару точок поточного поля на власній канві (розміром w×h) і повернути її —
     далі вона копіюється на головну канву звичайним drawImage, без читання поля. */
  renderPoints(o) {
    const gl = this.gl, P = this.pPts, cpu = this.cpu;
    if (this.canvas.width !== o.w || this.canvas.height !== o.h) { this.canvas.width = o.w; this.canvas.height = o.h; }
    if (!P._loc) { const cache = {}; P._loc = n => (n in cache ? cache[n] : (cache[n] = gl.getUniformLocation(P, n))); }
    const U = P._loc;
    gl.bindFramebuffer(gl.FRAMEBUFFER, null);
    gl.viewport(0, 0, o.w, o.h);
    gl.clearColor(0, 0, 0, 0); gl.clear(gl.COLOR_BUFFER_BIT);
    gl.enable(gl.BLEND); gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
    gl.useProgram(P);
    gl.bindVertexArray(this.vaoPts);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, this.texC[this.cur]);
    gl.uniform1i(U('uC'), 0);
    gl.uniform1i(U('uL'), this.L); gl.uniform1i(U('uTiles'), this.tiles);
    gl.uniform1i(U('uZi'), cpu.Z); gl.uniform1i(U('uCells'), cpu.cells);
    gl.uniform4iv(U('uNb[0]'), this.nbFlat);
    const bas = new Float32Array(12); cpu.basis.forEach((b, k) => { bas[3 * k] = b[0]; bas[3 * k + 1] = b[1]; bas[3 * k + 2] = b[2]; });
    gl.uniform3fv(U('uBasis[0]'), bas);
    gl.uniform2f(U('uCenter'), o.cx, o.cy); gl.uniform2f(U('uView'), o.w, o.h);
    gl.uniform1f(U('uScale'), o.scale); gl.uniform1f(U('uR'), o.r);
    gl.uniform1f(U('uCyw'), Math.cos(o.yaw)); gl.uniform1f(U('uSyw'), Math.sin(o.yaw));
    gl.uniform1f(U('uCp'), Math.cos(o.pitch)); gl.uniform1f(U('uSp'), Math.sin(o.pitch));
    gl.uniform1i(U('uMinA'), o.minA ? 1 : 0); gl.uniform1i(U('uSurf'), o.surface ? 1 : 0);
    gl.uniform1ui(U('uStride'), o.stride >>> 0);
    gl.drawArrays(gl.POINTS, 0, cpu.N);
    gl.disable(gl.BLEND);
    gl.bindVertexArray(this.vao);
    return this.canvas;
  }
  /* Відкладене читання поля: readPixels у буфер PIXEL_PACK_BUFFER і fenceSync. Розрахунок
     іде далі, а дані забираються, коли відеокарта їх справді записала, — без зупинки
     конвеєра. Повертає false, якщо всі буфери ще зайняті (тоді читаємо звичайним способом). */
  requestRead(tag) {
    const gl = this.gl;
    if (!this.pbo) { this.pbo = [0, 1, 2, 3, 4, 5].map(() => { const b = gl.createBuffer(); gl.bindBuffer(gl.PIXEL_PACK_BUFFER, b); gl.bufferData(gl.PIXEL_PACK_BUFFER, this.W * this.H * 4, gl.STREAM_READ); return b; }); this.pboFree = this.pbo.slice(); this.pending = []; gl.bindBuffer(gl.PIXEL_PACK_BUFFER, null); }
    if (!this.pboFree.length) return false;
    const buf = this.pboFree.pop();
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.fbo);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, this.texC[this.cur], 0);
    gl.bindBuffer(gl.PIXEL_PACK_BUFFER, buf);
    gl.readPixels(0, 0, this.W, this.H, gl.RED, gl.FLOAT, 0);
    gl.bindBuffer(gl.PIXEL_PACK_BUFFER, null);
    const fence = gl.fenceSync(gl.SYNC_GPU_COMMANDS_COMPLETE, 0);
    gl.flush();
    this.pending.push({ buf, fence, tag, t: this.cpu.time, steps: this.cpu.steps });
    return true;
  }
  /* Забрати готові читання по черзі; cb(запис, поле) отримує поле в порядку вузлів. */
  pollReads(cb, out) {
    const gl = this.gl;
    while (this.pending && this.pending.length) {
      const e = this.pending[0];
      const st = gl.clientWaitSync(e.fence, 0, 0);
      if (st === gl.TIMEOUT_EXPIRED) break;
      gl.deleteSync(e.fence);
      gl.bindBuffer(gl.PIXEL_PACK_BUFFER, e.buf);
      gl.getBufferSubData(gl.PIXEL_PACK_BUFFER, 0, this.readBuf);
      gl.bindBuffer(gl.PIXEL_PACK_BUFFER, null);
      this.pending.shift(); this.pboFree.push(e.buf);
      cb(e, this.fieldFromAtlas(this.readBuf, out));
    }
  }
  dispose() {                                     // звільняємо контекст: браузер тримає лише обмежену кількість
    if (this.pending && this.gl) for (const e of this.pending) this.gl.deleteSync(e.fence);
    this.pending = [];
    const ext = this.gl && this.gl.getExtension('WEBGL_lose_context');
    if (ext) ext.loseContext();
    this.gl = null;
  }
  step(n = 1) {
    const cpu = this.cpu, V = 1;
    const a = (cpu.M - V) / cpu.kT, b = (cpu.M + V) / cpu.kT;
    const noise = cpu.An > 0 ? cpu.An / Math.sqrt(cpu.dt) * Math.sqrt(3) : 0;
    for (let k = 0; k < n; k++) {
      const u = { uA: a, uB: b, uDt: cpu.dt, uNoise: noise, uStep: cpu.steps + 1 };
      this.pass(this.pS, this.texS, u);
      this.pass(this.pStep, this.texC[1 - this.cur], u);
      this.cur = 1 - this.cur;
      cpu.time += cpu.dt; cpu.steps++;
    }
  }
}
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
  // переносимо підпис по словах: на вузькій панелі довгий рядок інакше їде за правий край
  const maxW = A.iW - 16 * dpr, lh = 13 * dpr;
  const words = String(text).split(' ');
  let line = '', y = A.pT + 6 * dpr;
  for (const w of words) {
    const test = line ? line + ' ' + w : w;
    if (ctx.measureText(test).width > maxW && line) {
      ctx.fillText(line, A.pL + 8 * dpr, y); y += lh; line = w;
    } else line = test;
  }
  if (line) ctx.fillText(line, A.pL + 8 * dpr, y);
}


// L задається повзунком напряму, з кроком 1 (межі — в атрибутах min/max повзунка)
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];          // множник темпу показу
const SPEED_BASE = 30;                               // 1× = 30 кроків схеми на кадр
function speedCap() { return Math.max(1, Math.round(SPEEDS[state.speedIdx] * SPEED_BASE)); }
const PRESETS = {
  meta:   { T: 0.6, c0: 0.165, An: 0.45, label: 'метастабільна область, шум увімкнений — зародження після інкубації' },
  kmf:    { T: 0.6, c0: 0.165, An: 0,    label: 'метастабільна область без шуму — детермінована модель KMF нічого не зародить' },
  spin:   { T: 0.4, c0: 0.5, An: 0.2,  label: 'усередині спінодалі — розпад іде одразу по всьому об\'єму, без інкубації' },
  stable: { T: 0.6, c0: 0.03, An: 0.45, label: 'стабільна область — флуктуації є, але виділення не виживають' }
};

const LATTICE_OPTIONS = [
  { value: 'sc', label: 'Проста кубічна · Z = 6',
    description: 'Один вузол у кубічній комірці, шість найближчих сусідів уздовж осей. На той самий розмір L вузлів найменше, тож рахується найшвидше. Критична температура середнього поля k_BT_c = 3V.' },
  { value: 'bcc', label: 'ОЦК · Z = 8',
    description: 'Об\'ємноцентрована кубічна ґратка: вузли в кутах і в центрі куба, вісім найближчих сусідів уздовж просторових діагоналей. Вузлів удвічі більше за L³. Критична температура середнього поля k_BT_c = 4V.' },
  { value: 'fcc', label: 'ГЦК · Z = 12',
    description: 'Гранецентрована кубічна ґратка: вузли в кутах і в центрах граней, дванадцять найближчих сусідів. Саме цю ґратку використовує оригінальна робота про SKMF. Вузлів учетверо більше за L³, а крок часу менший, тож розрахунок найповільніший. Критична температура середнього поля k_BT_c = 6V.' }
];
const MODE_NAMES = {
  meta: 'Метастабільна: зародження',
  kmf: 'Метастабільна без шуму (KMF)',
  spin: 'Нестабільна: спінодальний розпад',
  stable: 'Стабільна'
};
const MODE_DESC = {
  meta: 'Склад між бінодаллю і спінодаллю, шум увімкнений. Однорідний сплав стійкий щодо малих збурень, тож розпад починається не одразу: шум створює докритичні скупчення, вони з\'являються й розчиняються, аж поки одне не подолає бар\'єр зародження і не почне рости. Між стартом і появою першого зародка, що почав рости, минає час інкубації.',
  kmf: 'Склад між бінодаллю і спінодаллю, але шум вимкнений (A_n = 0) — це детермінована кінетична модель середнього поля Мартіна. Флуктуацій скінченного розміру немає, тож бар\'єр зародження подолати нічим: сплав лишається однорідним, хоч скільки чекайте.',
  spin: 'Склад усередині спінодалі: однорідний стан нестійкий щодо нескінченно малих збурень, бар\'єра зародження немає. Розпад іде одразу по всьому об\'єму і дає взаємопроникну структуру двох фаз, яка далі укрупнюється.',
  stable: 'Склад поза бінодаллю: однорідний сплав рівноважний. Шум створює флуктуації складу, але будь-яке скупчення атомів A розчиняється назад, і виділення не виживають.'
};
const MODE_OPTIONS = Object.keys(PRESETS).map(k => ({
  value: k, label: MODE_NAMES[k],
  description: MODE_DESC[k] + ` Ставить T/T_c = ${PRESETS[k].T.toFixed(2)}, c₀ = ${PRESETS[k].c0}, A_n = ${PRESETS[k].An.toFixed(2)}.`
}));
let modeDropdown = null, latticeDropdown = null;


const PARAM_INFO = {
  T: { title: 'T / T_c · температура', desc: 'Температура відносно критичної температури розшарування середнього поля. Вона залежить від числа найближчих сусідів Z: для простої кубічної ґратки k_BT_c = 3V, для ОЦК — 4V, для ГЦК — 6V.',
    formula: 'k_BT_c = \\tfrac{Z V}{2}', notes: ['Z = 6, 8 або 12 — залежно від ґратки'] },
  c0: { title: 'c₀ · склад', desc: 'Середня частка атомів A в об\'ємі. Разом із температурою визначає, у якій області фазової діаграми перебуває сплав.', notes: ['Маса зберігається до 10⁻¹⁵ на CPU і до 10⁻⁸ на GPU (float32)'] },
  An: { title: 'A_n · амплітуда шуму Ланжевена', desc: 'До кожної частоти обміну додається випадкова величина з нульовим середнім. Без шуму модель стає детермінованою KMF і не здатна подолати бар\'єр зародження.',
    formula: '\\delta\\Gamma^{\\text{Lang}} = \\frac{A_n}{\\sqrt{dt}}\\sqrt3\\,(2\\xi-1)', notes: ['ξ — рівномірне випадкове число з [0, 1)', 'A_n не пов\'язана з T автоматично — це окремий параметр моделі'] },
  M: { title: 'M · асиметрія дифузії', desc: 'M = (V_AA − V_BB)/2. На рівновагу не впливає, лише на швидкість: при M ≠ 0 рухливість у A-багатих і B-багатих областях різна.', notes: [] },
  lattice: { title: 'Тип ґратки', desc: 'Проста кубічна (Z = 6), об\'ємноцентрована (Z = 8) або гранецентрована (Z = 12). ГЦК — та сама ґратка, що в оригінальній роботі про SKMF. Рівняння ті самі, змінюється лише набір сусідів; Z входить у T_c = ZV/2k_B, у вибір кроку часу та в обмежувач потоку.', notes: ['ОЦК зберігається як дві підґратки, ГЦК — як чотири', 'вузлів у 2 (ОЦК) або 4 (ГЦК) рази більше за L³', 'на ГЦК крок часу менший, тож розрахунок повільніший'] },
  L: { title: 'L · розмір куба', desc: 'Куб із L×L×L елементарних комірок з періодичними межами. Для простої кубічної ґратки при L = 48 це 110 тисяч вузлів, при L = 64 — 262 тисячі; для ОЦК і ГЦК — у 2 і 4 рази більше. На відеокарті великі розміри рахуються майже так само швидко, як малі; на процесорі час росте як L³.',
    notes: ['Зміна L перезапускає розрахунок'] },
  speed: { title: 'Швидкість часу', desc: '1× — 30 кроків схеми на кадр. Скільки кроків явної схеми виконується між оновленнями екрана. Крок часу dt вибирається автоматично з умови стійкості dt·Z·Γ_max ≤ 0.9.', notes: [] }
};


/* ============================================================
   СТАН
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = { a: '#0066cc', th: '#1d8348', dim: '#86868b', w: '#c2410c', sp: '#b7791f' };
/* Кадри історії (повзунок часу, відео) — завжди рівномірно за модельним часом:
   кадр пишеться кожні FRAME_K·frameStride кроків. Коли вичерпано бюджет пам'яті
   або ліміт кількості, лишається кожен другий кадр, а інтервал подвоюється — тож
   початок і кінець прогону зберігаються однаково густо. Поле квантоване до
   Uint8Array (крок 1/255): для показу й відео цього досить, а статистика
   рахується з повного поля моделі. */
const FRAME_K = 60;
/* 250, а не 255: тоді в кожен із 50 бінів гістограми P(c) потрапляє рівно 5 рівнів,
   і при перемотці історії не з'являється «гребінка» (при 255 частина бінів мала 5 рівнів, частина 6). */
const FRAME_QMAX = 250;
const FRAME_BUDGET = ((navigator.deviceMemory && navigator.deviceMemory <= 4) ? 24 : 64) * 1024 * 1024;
const FRAME_MAX = 4000;

const state = {
  T: 0.4, c0: 0.5, An: 0.2, M: 0, L: 32, speedIdx: 3,   // типово — середина спінодальної області
  running: false, needsRedraw: true, view: 'vol', kinView: 'n',
  sim: new SKMF3D(), gpu: null, useGpu: false, backend: 'auto', bench: null, lattice: 'sc',
  hist: [], tInc: null, frames: [], frameStride: 1, frameIdx: -1, live: true,
  yaw: 0.6, pitch: 0.5, dragging: false, slice: [0.5, 0.5, 0.5]
};
const Lval = () => state.L;

function region(T, c) {
  if (T >= 1) return { key: 'stable', name: 'однофазна область (вище T_c)', color: '#1d8348' };
  const cb = binodal3(T), cs = spinodal3(T), x = Math.min(c, 1 - c);
  if (x < cb) return { key: 'stable', name: 'стабільна область', color: '#1d8348' };
  if (x < cs) return { key: 'meta', name: 'метастабільна область', color: '#b7791f' };
  return { key: 'unstable', name: 'нестабільна (спінодальна) область', color: '#c2410c' };
}
function currentMode() {
  const r = region(state.T, state.c0).key;
  if (r === 'unstable') return 'spin';
  if (r === 'stable') return 'stable';
  return state.An > 0 ? 'meta' : 'kmf';
}
const minorityIsA = () => state.c0 <= 0.5;

function rebuild() {
  state.sim.init({ L: Lval(), Tstar: state.T, c0: state.c0, M: state.M, An: state.An,
                   lattice: state.lattice, init_: 'uniform', seed: (Math.random() * 2 ** 31) | 0 });
  if (state.gpu) state.gpu.dispose();
  state.gpu = null; fieldDirty = false;
  const wantGpu = state.backend === 'gpu' || (state.backend === 'auto' && SKMFGpu.available());
  if (wantGpu) {
    try { const g = new SKMFGpu(); g.init(state.sim); state.gpu = g; }
    catch (e) { state.gpu = null; console.warn('GPU недоступний:', e.message); }
  }
  // замір «Авто» повторюємо лише для нового розміру ґратки: інакше кожен клік по
  // фазовій діаграмі чи зміна параметра чекали б на новий замір (відчутна затримка)
  if (state.backend === 'auto' && state.gpu) {
    const key = `${state.lattice}_${Math.round(Math.log2(state.sim.N) * 2)}`;   // клас розміру (крок ×√2), а не кожне L
    if (!state.bench || state.bench.key !== key) { benchmarkBackends(); if (state.bench) state.bench.key = key; }
    else if (state.bench.gpuMs > state.bench.cpuMs) { state.gpu.dispose(); state.gpu = null; }
  }
  cachedP = { sizes: [], frac: 0, maxSize: 0 };
  state.hist = []; state.tInc = null;
  state.frames = []; state.frameBytes = 0; state.frameStride = 1; state.frameIdx = -1; state.live = true;
  syncField(); captureFrom(state.sim.c, state.sim.time); measureFrom(state.sim.c, state.sim.time);
  state.hist = [[0, 0, 0, cachedStats.variance, 0]];
  updateBackendBadge();
  state.needsRedraw = true;
  redraw();
}

/* Короткий замір: на слабкій або програмній відеокарті WebGL2 буває повільнішим
   за процесор, тому в режимі «Авто» міряємо обидві гілки й лишаємо швидшу. */
function benchmarkBackends() {
  const probe = new SKMF3D();
  probe.init({ L: state.sim.L, Tstar: state.T, c0: state.c0, M: state.M, An: state.An, lattice: state.lattice, init_: 'uniform', seed: 1 });
  // для ГЦК L = 64 процесорний крок триває пів секунди, тож 6 кроків — це 3 с зависання;
  // міряємо до 6 кроків, але не довше ~200 мс
  let nCpu = 0; const t0 = performance.now();
  do { probe.step(); nCpu++; } while (nCpu < 6 && performance.now() - t0 < 200);
  const cpuMs = (performance.now() - t0) / nCpu;

  state.gpu.step(2); state.gpu.download(probe.c);  // прогрів: компіляція шейдерів і перший запуск
  const nGpu = 20, t1 = performance.now();
  state.gpu.step(nGpu);
  state.gpu.download(probe.c);                     // примусова синхронізація, інакше час буде занижений
  const gpuMs = (performance.now() - t1) / nGpu;
  state.bench = { cpuMs, gpuMs };
  state.gpu.dispose();
  if (gpuMs > cpuMs) state.gpu = null;              // процесор виявився швидшим
  // повертаємо поле, зіпсоване заміром
  state.sim.init({ L: Lval(), Tstar: state.T, c0: state.c0, M: state.M, An: state.An,
                   lattice: state.lattice, init_: 'uniform', seed: (Math.random() * 2 ** 31) | 0 });
  if (state.gpu) { state.gpu = new SKMFGpu(); state.gpu.init(state.sim); }
}
function updateBackendBadge() {
  const el = $('backendBadge');
  el.className = 'backend-badge ' + (state.gpu ? 'gpu' : 'cpu');
  // напис завжди короткий і однакової ширини, щоб перемикач поруч не зсувався;
  // результат заміру — у підказці
  el.textContent = state.gpu ? 'відеокарта (WebGL2)' : 'процесор';
  el.title = state.bench
    ? `Замір одного кроку: відеокарта ${state.bench.gpuMs.toFixed(2)} мс, процесор ${state.bench.cpuMs.toFixed(2)} мс`
    : '';
}
/* поле з GPU забирається лише тоді, коли воно потрібне для малювання чи статистики */
let fieldDirty = false;
function syncField() { if (state.gpu && fieldDirty) { state.gpu.download(state.sim.c); fieldDirty = false; } }
function advance(n) {
  if (state.gpu) { state.gpu.step(n); fieldDirty = true; }
  else for (let k = 0; k < n; k++) state.sim.step();
}

/* ============================================================
   ВИМІРЮВАННЯ ТА ІСТОРІЯ КАДРІВ
   ============================================================ */
let cachedP = { sizes: [], frac: 0, maxSize: 0 };
const N_COUNT = 12, N_SUPER = 25;
/* Статистика для карток і гістограми «live» — з останнього виміру, а не з поля на кожне
   перемальовування: так на відеокарті поле не доводиться забирати щокадру. */
let cachedStats = { mean: 0, variance: 0, hist: null, nVol: 0, nSurf: 0 };
function measure() {
  if (state.gpu && state.gpu.requestRead('m')) return;   // результат прийде в pollReads
  syncField();
  measureFrom(state.sim.c, state.sim.time);
}
function measureFrom(field, t) {
  const s = state.sim;
  if (field !== s.c) s.c.set(field);               // останнє відоме поле
  const all = s.precipitates(0.5, 4, minorityIsA());
  const sizes = all.filter(v => v >= N_COUNT);
  const maxSize = all.length ? Math.max(...all) : 0;
  const mA = minorityIsA(), N = s.N, Zn = s.Z, nb = s.nb, c = s.c, bins = 50, h = new Float64Array(bins);
  let n = 0, nSurf = 0, sum = 0, sum2 = 0;
  for (let i = 0; i < N; i++) {
    const v = c[i];
    sum += v; sum2 += v * v;
    h[Math.min(bins - 1, Math.max(0, Math.floor(v * bins)))]++;
    if (!(mA ? v > 0.5 : v < 0.5)) continue;
    n++;
    const o = Zn * i;
    for (let k = 0; k < Zn; k++) { const vj = c[nb[o + k]]; if (!(mA ? vj > 0.5 : vj < 0.5)) { nSurf++; break; } }
  }
  const mean = sum / N, variance = Math.max(0, sum2 / N - mean * mean);
  cachedStats = { mean, variance, hist: h, nVol: n, nSurf };
  cachedP = { sizes, frac: n / N, maxSize };
  if (maxSize >= N_SUPER && state.tInc === null) state.tInc = t;
  state.hist.push([t, sizes.length, cachedP.frac, variance, maxSize]);
  if (state.hist.length > 2000) state.hist = state.hist.filter((_, i) => i % 2 === 0);
}
/* Забрати готові відкладені читання (викликається щокадру). */
let readBuf64 = null;
function pollGpuReads() {
  const g = state.gpu;
  if (!g || !g.pending || !g.pending.length) return;
  if (!readBuf64 || readBuf64.length !== state.sim.N) readBuf64 = new Float64Array(state.sim.N);
  g.pollReads((e, field) => {
    if (g !== state.gpu) return;                     // розрахунок уже перезапущено
    if (e.tag === 'm') measureFrom(field, e.t);
    else if (e.tag === 'f' && e.steps % (FRAME_K * state.frameStride) === 0) captureFrom(field, e.t);
  }, readBuf64);
}
function captureFrame() {
  if (state.gpu && state.gpu.requestRead('f')) return;   // кадр прийде в pollReads з часом запиту
  syncField();
  captureFrom(state.sim.c, state.sim.time);
}
function captureFrom(field, t) {
  const N = state.sim.N, q = new Uint8Array(N);
  for (let i = 0; i < N; i++) q[i] = Math.round(field[i] * FRAME_QMAX);
  state.frames.push({ t, q });
  state.frameBytes += q.byteLength;
  if (state.frameBytes > FRAME_BUDGET || state.frames.length > FRAME_MAX) {
    state.frames = state.frames.filter((_, i) => i % 2 === 0);
    state.frameBytes = state.frames.reduce((acc, f) => acc + f.q.byteLength, 0);
    state.frameStride *= 2;
  }
  if (state.live) state.frameIdx = state.frames.length - 1;
  updateFrameLabel();
}
function updateFrameLabel() {
  const f = state.frames[state.frameIdx], n = state.frames.length;
  const pct = n > 1 ? (state.frameIdx / (n - 1)) * 100 : 100;
  $('scrubberFill').style.width = pct + '%';
  $('scrubberThumb').style.left = pct + '%';
  $('scrubberTime').innerHTML = state.live ? '<span class="live">live</span>' : `t = ${f ? f.t.toFixed(1) : '0'}`;
  $('scrubberBackBtn').hidden = state.live;
}
/* Поле для показу: кадр історії, вибраний повзунком або записом відео, чи поточний стан. */
const _frameDec = { src: null, arr: null };
function shownField() {
  const k = state.videoFrame != null ? state.videoFrame : (!state.live ? state.frameIdx : -1);
  const f = state.frames[k];
  if (!f) { syncField(); return state.sim.c; }
  if (_frameDec.src !== f) {
    const arr = (_frameDec.arr && _frameDec.arr.length === f.q.length) ? _frameDec.arr : new Float32Array(f.q.length);
    // +1e-6: щоб рівень k/250 на межі біна не падав у сусідній бін через округлення float32
    for (let i = 0; i < f.q.length; i++) arr[i] = f.q[i] / FRAME_QMAX + 1e-6;
    _frameDec.src = f; _frameDec.arr = arr;
  }
  return _frameDec.arr;
}

/* ============================================================
   ПАНЕЛЬ i · тривимірна мікроструктура
   Три вигляди: об'ємна хмара вузлів нової фази, три ортогональні
   зрізи та поверхня куба. Проєкція ізометрична, обертання мишею.
   ============================================================ */
function project(x, y, z, L, cx, cy, scale) {
  const cy_ = Math.cos(state.yaw), sy = Math.sin(state.yaw);
  const cp = Math.cos(state.pitch), sp = Math.sin(state.pitch);
  const X = x - L / 2, Y = y - L / 2, Zc = z - L / 2;
  const x1 = X * cy_ + Zc * sy, z1 = -X * sy + Zc * cy_;
  const y1 = Y * cp - z1 * sp, depth = Y * sp + z1 * cp;
  return [cx + x1 * scale, cy + y1 * scale, depth];
}
/* буфери й готові кольори для хмари точок (див. drawMain) */
let drawBufs = null;
const DEPTH_BINS = 512;
const POINT_STYLES = Array.from({ length: 65 }, (_, q) => `rgba(0,102,204,${(q / 64).toFixed(3)})`);
function drawMain() {
  const P = beginPlot($('mainCanvas')); const { ctx, W, H, dpr } = P;
  const s = state.sim, L = s.L, bcc = s.lattice === 'bcc';
  const gpuDraw = state.gpu && state.gpu.gl && state.live && state.videoFrame == null && state.view !== 'slices';
  const field = gpuDraw ? null : shownField();      // для малювання на відеокарті поле не забираємо
  const mA = minorityIsA();
  const cx = W / 2, cy = H / 2, scale = Math.min(W, H) / (L * 1.9);

  if (state.view === 'slices') {
    // Зрізи беруться по підґратці «кутів»: для ОЦК і ГЦК інші підґратки
    // зсунуті на півкомірки, тож у площині вони дали б інший візерунок.
    const ix = Math.min(L - 1, Math.round(state.slice[0] * (L - 1)));
    const iy = Math.min(L - 1, Math.round(state.slice[1] * (L - 1)));
    const iz = Math.min(L - 1, Math.round(state.slice[2] * (L - 1)));
    const cell = Math.min(W / (3 * L + 8), H / (L + 6));
    const pad = (W - 3 * cell * L - 2 * cell * 2) / 2;
    const at = (x, y, z) => field[(z * L + y) * L + x];
    const planes = [
      [`XY, z = ${iz}`, (i, j) => at(i, j, iz)],
      [`XZ, y = ${iy}`, (i, j) => at(i, iy, j)],
      [`YZ, x = ${ix}`, (i, j) => at(ix, i, j)]
    ];
    planes.forEach((pl, n) => {
      const ox = pad + n * (cell * L + 2 * cell), oy = (H - cell * L) / 2;
      for (let j = 0; j < L; j++) for (let i = 0; i < L; i++) {
        const v = Math.max(0, Math.min(1, pl[1](i, j))), g = Math.pow(mA ? v : 1 - v, 0.6);
        ctx.fillStyle = `rgb(${243 * (1 - g)},${244 * (1 - g) + 102 * g},${247 * (1 - g) + 204 * g})`;
        ctx.fillRect(ox + i * cell, oy + j * cell, cell + 0.6, cell + 0.6);
      }
      ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = dpr; ctx.strokeRect(ox, oy, cell * L, cell * L);
      ctx.fillStyle = cssv('--text-mute'); ctx.font = `${10.5 * dpr}px Inter,sans-serif`;
      ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
      ctx.fillText(pl[0], ox, oy - 5 * dpr);
    });
    return;
  }

  // ребра куба
  const corners = [[0,0,0],[L,0,0],[L,L,0],[0,L,0],[0,0,L],[L,0,L],[L,L,L],[0,L,L]].map(p => project(p[0],p[1],p[2],L,cx,cy,scale));
  const edges = [[0,1],[1,2],[2,3],[3,0],[4,5],[5,6],[6,7],[7,4],[0,4],[1,5],[2,6],[3,7]];
  ctx.strokeStyle = 'rgba(0,0,0,0.13)'; ctx.lineWidth = dpr;
  for (const [a, b] of edges) { ctx.beginPath(); ctx.moveTo(corners[a][0], corners[a][1]); ctx.lineTo(corners[b][0], corners[b][1]); ctx.stroke(); }

  /* Хмара точок без виділення пам'яті на кожну точку:
     1) відбираємо вузли фази меншості (для «Поверхні» — лише ті, що мають сусіда іншої фази);
     2) проріджуємо ДО сортування — стабільним псевдовипадковим відбором за номером вузла,
        тож на великих ґратках не сортуємо зайві сотні тисяч точок і картинка не мерехтить;
     3) сортуємо за глибиною кошиками (дальні першими) замість загального sort;
     4) колір беремо з готових рядків (64 рівні прозорості). */
  const surfaceOnly = state.view === 'iso';
  // Відеокарта малює хмару сама, якщо показується поточний стан (не кадр історії й не запис відео)
  if (state.gpu && state.gpu.gl && state.live && state.videoFrame == null) {
    const nSel = surfaceOnly ? cachedStats.nSurf : cachedStats.nVol;
    const stride = nSel > 30000 ? Math.ceil(nSel / 30000) : 1;
    const r = Math.max(1.2 * dpr, scale * 0.62 * Math.sqrt(stride));
    const img = state.gpu.renderPoints({ w: W, h: H, cx, cy, scale, r, yaw: state.yaw, pitch: state.pitch,
      minA: mA, surface: surfaceOnly, stride });
    ctx.drawImage(img, 0, 0);
    state.drawnPts = [Math.ceil(nSel / stride), nSel];
  } else {
    drawPointsCpu(ctx, s, field, L, cx, cy, scale, dpr, mA, surfaceOnly);
  }
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${10.5 * dpr}px Inter,sans-serif`;
  ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  if (!window.LAB_EXPORT) ctx.fillText('перетягніть, щоб обертати куб', 8 * dpr, 6 * dpr);
}
function drawPointsCpu(ctx, s, field, L, cx, cy, scale, dpr, mA, surfaceOnly) {
  const N = s.N, Zn = s.Z, nb = s.nb;
  if (!drawBufs || drawBufs.n < N) drawBufs = { n: N, idx: new Uint32Array(N), dep: new Float32Array(N), px: new Float32Array(N), py: new Float32Array(N), ord: new Uint32Array(N), cnt: new Uint32Array(DEPTH_BINS + 1) };
  const { idx, dep, px, py, ord, cnt } = drawBufs;
  let nSel = 0;
  for (let i = 0; i < N; i++) {
    const v = field[i];
    if (!(mA ? v > 0.5 : v < 0.5)) continue;
    if (surfaceOnly) {                                   // лишаємо лише межу виділення
      let interior = true;
      const o = Zn * i;
      for (let k = 0; k < Zn; k++) {
        const vj = field[nb[o + k]];
        if (!(mA ? vj > 0.5 : vj < 0.5)) { interior = false; break; }
      }
      if (interior) continue;
    }
    idx[nSel++] = i;
  }
  // на великих ґратках малюємо не всі точки: 30 тисяч прямокутників за кадр
  // вистачає, щоб з'їсти бюджет, а на вигляд різниці майже немає
  const stride = nSel > 30000 ? Math.ceil(nSel / 30000) : 1;
  let m = nSel;
  if (stride > 1) {
    m = 0;
    for (let k = 0; k < nSel; k++) { const i = idx[k]; if (((Math.imul(i, 0x9E3779B1) >>> 0) % stride) === 0) idx[m++] = i; }
  }
  const cyw = Math.cos(state.yaw), syw = Math.sin(state.yaw), cp = Math.cos(state.pitch), sp = Math.sin(state.pitch);
  const half = L / 2, cells = s.cells, L2 = s.L2, basis = s.basis;
  let dmin = Infinity, dmax = -Infinity;
  for (let k = 0; k < m; k++) {
    const i = idx[k], sb = (i / cells) | 0, j = i - sb * cells, b = basis[sb];
    const X = (j % L) + b[0] - half, Y = ((j / L) | 0) % L + b[1] - half, Zc = ((j / L2) | 0) + b[2] - half;
    const x1 = X * cyw + Zc * syw, z1 = -X * syw + Zc * cyw, y1 = Y * cp - z1 * sp, d = Y * sp + z1 * cp;
    px[k] = cx + x1 * scale; py[k] = cy + y1 * scale; dep[k] = d;
    if (d < dmin) dmin = d; if (d > dmax) dmax = d;
  }
  cnt.fill(0);
  const span = (dmax - dmin) || 1, kb = DEPTH_BINS / span;
  for (let k = 0; k < m; k++) cnt[Math.min(DEPTH_BINS - 1, ((dmax - dep[k]) * kb) | 0) + 1]++;
  for (let q = 0; q < DEPTH_BINS; q++) cnt[q + 1] += cnt[q];
  for (let k = 0; k < m; k++) ord[cnt[Math.min(DEPTH_BINS - 1, ((dmax - dep[k]) * kb) | 0)]++] = k;
  const r = Math.max(1.2 * dpr, scale * 0.62 * Math.sqrt(stride)), r2 = r / 2;
  let lastStyle = -1;
  for (let t = 0; t < m; t++) {
    const k = ord[t], v = mA ? field[idx[k]] : 1 - field[idx[k]];
    const fade = 0.35 + 0.65 * (1 - (dep[k] / L + 0.5));
    const q = Math.max(0, Math.min(64, Math.round(0.9 * (2 * v - 1) * fade * 64)));
    if (q !== lastStyle) { ctx.fillStyle = POINT_STYLES[q]; lastStyle = q; }
    ctx.fillRect(px[k] - r2, py[k] - r2, r, r);
  }
  state.drawnPts = [m, nSel];
}

/* ============================================================
   ПАНЕЛЬ ii · фазова діаграма
   ============================================================ */
let phaseAxes = null;
function drawPhase() {
  const P = beginPlot($('phaseGraph')); const { ctx, dpr } = P;
  const A = axes(P, { xMin: 0, xMax: 1, yMin: 0.3, yMax: 1.12, xLabel: 'c — частка A', yLabel: 'T / T_c' });
  phaseAxes = A; clip(P, A);
  const Ts = [], bl = [], br = [], sl = [], sr = [];
  for (let T = 0.3; T <= 1.0001; T += 0.005) { Ts.push(T); const b = binodal3(T), sp = spinodal3(T); bl.push(b); br.push(1 - b); sl.push(sp); sr.push(1 - sp); }
  ctx.fillStyle = 'rgba(183,121,31,0.10)';
  ctx.beginPath(); Ts.forEach((T, i) => { const x = A.X(bl[i]), y = A.Y(T); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); });
  for (let i = Ts.length - 1; i >= 0; i--) ctx.lineTo(A.X(br[i]), A.Y(Ts[i])); ctx.closePath(); ctx.fill();
  ctx.fillStyle = 'rgba(194,65,12,0.12)';
  ctx.beginPath(); Ts.forEach((T, i) => { const x = A.X(sl[i]), y = A.Y(T); i ? ctx.lineTo(x, y) : ctx.moveTo(x, y); });
  for (let i = Ts.length - 1; i >= 0; i--) ctx.lineTo(A.X(sr[i]), A.Y(Ts[i])); ctx.closePath(); ctx.fill();
  line(ctx, bl, Ts, A.X, A.Y, COL.th, 2 * dpr); line(ctx, br, Ts, A.X, A.Y, COL.th, 2 * dpr);
  line(ctx, sl, Ts, A.X, A.Y, COL.w, 1.6 * dpr, [5 * dpr, 4 * dpr]); line(ctx, sr, Ts, A.X, A.Y, COL.w, 1.6 * dpr, [5 * dpr, 4 * dpr]);
  hline(ctx, A, 1, COL.dim, [3 * dpr, 3 * dpr], 0.5);
  dot(ctx, A.X(state.c0), A.Y(state.T), 6 * dpr, cssv('--text'), '#fff', 2 * dpr);
  ctx.restore();
  ctx.font = `italic ${11 * dpr}px Newsreader,Georgia,serif`; ctx.textBaseline = 'top'; ctx.textAlign = 'left';
  ctx.fillStyle = COL.th; ctx.fillText('бінодаль', A.X(0.03), A.Y(0.42));
  ctx.fillStyle = COL.w; ctx.fillText('спінодаль', A.X(0.24), A.Y(0.66));
  const r = region(state.T, state.c0);
  $('phaseCaption').innerHTML = `Поточний стан: <span class="region-badge" style="background:${r.color}1f;color:${r.color}">${r.name}</span> · межі середнього поля для Z = ${state.sim.Z}; у одиницях T/T<sub>c</sub> діаграма така сама, як для двовимірної ґратки, бо вся залежність від Z сидить у T<sub>c</sub> = ZV/2k<sub>B</sub>.`;
}

/* ============================================================
   ПАНЕЛІ v, vi
   ============================================================ */
function drawHist() {
  const P = beginPlot($('histGraph')); const { ctx, dpr } = P;
  const bins = 50, live = state.live && state.videoFrame == null && cachedStats.hist;
  let h, tot;
  if (live) { h = cachedStats.hist; tot = state.sim.N; }
  else {
    const field = shownField(); h = new Float64Array(bins); tot = field.length;
    for (let i = 0; i < field.length; i++) h[Math.min(bins - 1, Math.max(0, Math.floor(field[i] * bins)))]++;
  }
  const dens = [...h].map(v => v / tot * bins);
  const A = axes(P, { xMin: 0, xMax: 1, yMin: 0, yMax: Math.max(...dens, 1) * 1.1, xLabel: 'c', yLabel: 'P(c)' });
  clip(P, A);
  ctx.fillStyle = 'rgba(0,102,204,0.55)';
  for (let b = 0; b < bins; b++) if (dens[b] > 0) {
    const x0 = A.X(b / bins), x1 = A.X((b + 1) / bins), y = A.Y(dens[b]);
    ctx.fillRect(x0 + 0.5, y, Math.max(1, x1 - x0 - 1), A.Y(0) - y);
  }
  if (state.T < 1) { const cb = binodal3(state.T); vline(ctx, A, cb, COL.th, [5 * dpr, 4 * dpr], 0.9); vline(ctx, A, 1 - cb, COL.th, [5 * dpr, 4 * dpr], 0.9); }
  vline(ctx, A, state.c0, COL.dim, [2 * dpr, 3 * dpr], 0.6);
  ctx.restore();
  note(P, A, 'після розпаду два піки мають стати біля рівноважних складів (зелений пунктир)');
}
function drawKin() {
  const P = beginPlot($('kinGraph')); const { ctx, dpr } = P;
  const hs = state.hist, tMax = Math.max(state.sim.time, 1);
  if (state.kinView === 'v') {
    const vs = hs.map(h => h[3]).filter(v => v > 0);
    const A = axes(P, { xMin: 0, xMax: tMax, yMin: Math.max(1e-12, Math.min(...vs, 1e-8) / 2), yMax: 0.3, logY: true, xLabel: 't', yLabel: 'σ²' });
    clip(P, A);
    line(ctx, hs.map(h => h[0]), hs.map(h => h[3] > 0 ? h[3] : NaN), A.X, A.Y, COL.a, 1.8 * dpr);
    if (state.tInc !== null) vline(ctx, A, state.tInc, COL.w, [4 * dpr, 4 * dpr], 0.8);
    ctx.restore();
    note(P, A, 'у нестабільній області дисперсія росте експоненційно з самого початку, у метастабільній — стрибком після зародження');
    return;
  }
  if (state.kinView === 's') {
    const sMax = Math.max(N_SUPER * 2, ...hs.map(h => h[4] || 0));
    const A = axes(P, { xMin: 0, xMax: tMax, yMin: 0, yMax: sMax * 1.1, xLabel: 't', yLabel: 'найбільше скупчення, вузлів' });
    clip(P, A);
    hline(ctx, A, N_SUPER, COL.th, [5 * dpr, 4 * dpr], 0.9);
    line(ctx, hs.map(h => h[0]), hs.map(h => h[4] || 0), A.X, A.Y, COL.a, 1.6 * dpr);
    if (state.tInc !== null) vline(ctx, A, state.tInc, COL.w, [4 * dpr, 4 * dpr], 0.8);
    ctx.restore();
    note(P, A, 'зубці нижче зеленої лінії — докритичні скупчення, що розчиняються; вище неї зародок уже росте');
    return;
  }
  const nMax = Math.max(4, ...hs.map(h => h[1]));
  const A = axes(P, { xMin: 0, xMax: tMax, yMin: 0, yMax: nMax * 1.15, xLabel: 't', yLabel: 'N виділень' });
  clip(P, A);
  line(ctx, hs.map(h => h[0]), hs.map(h => h[1]), A.X, A.Y, COL.a, 1.8 * dpr);
  line(ctx, hs.map(h => h[0]), hs.map(h => h[2] / 0.5 * nMax), A.X, A.Y, COL.sp, 1.4 * dpr);
  if (state.tInc !== null) vline(ctx, A, state.tInc, COL.w, [4 * dpr, 4 * dpr], 0.8);
  ctx.restore();
  note(P, A, 'синя — кількість виділень, охриста — частка нової фази (верх осі = 0.5)');
}

/* ============================================================
   СТАТИСТИКА
   ============================================================ */
function updateStats() {
  const s = state.sim, r = region(state.T, state.c0);
  $('st_t').textContent = s.time.toFixed(1);
  $('st_np').textContent = cachedP.sizes.length;
  $('st_frac').textContent = cachedP.frac.toFixed(3);
  $('st_tinc').textContent = state.tInc === null ? '—' : state.tInc.toFixed(1);
  $('st_nmax').textContent = cachedP.maxSize + (cachedP.maxSize >= N_SUPER ? ' · вище порогу' : cachedP.maxSize ? ' · нижче порогу' : '');
  $('st_var').textContent = cachedStats.variance.toExponential(2);
  if (state.T < 1) {
    const cb = binodal3(state.T);
    $('st_bin').textContent = `${cb.toFixed(4)} / ${(1 - cb).toFixed(4)}`;
    $('st_sp').textContent = `${spinodal3(state.T).toFixed(4)} / ${(1 - spinodal3(state.T)).toFixed(4)}`;
  } else { $('st_bin').textContent = '—'; $('st_sp').textContent = '—'; }
  $('st_extra').innerHTML = (state.live ? '' : '<b>картки показують поточний стан (live), а не вибраний кадр історії</b><br>') + `${LATTICES[s.lattice].label}, Z = ${s.Z} · ${s.L}³${s.nSub > 1 ? ' × ' + s.nSub : ''} = ${(s.N / 1000).toFixed(0)} тис. вузлів · ⟨c⟩ = ${cachedStats.mean.toFixed(6)} (зміна ${(cachedStats.mean - s.mass0).toExponential(1)}) · крок dt = ${s.dt.toExponential(2)}<br>виділення — скупчення ≥ ${N_COUNT} вузлів; поріг виявлення зародка — ≥ ${N_SUPER} вузлів`;
  $('progressLine').innerHTML = `<span class="region-badge" style="background:${r.color}1f;color:${r.color}">${r.name}</span> · ` +
    (state.running ? `${state.stepsPerFrame || 0} кроків за кадр · ` : '') +
    (state.An > 0 ? `шум A<sub>n</sub> = ${state.An.toFixed(2)} (SKMF)` : 'шум вимкнено: детермінована модель Мартіна (KMF)');
}
function redraw() { drawMain(); drawPhase(); drawHist(); drawKin(); updateStats(); }

/* ============================================================
   ЦИКЛ І КЕРУВАННЯ
   ============================================================ */
function updateStatusPill() { $('statusPill').classList.toggle('running', state.running); $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE'; }
function goLive() { state.frameIdx = state.frames.length - 1; state.live = true; updateFrameLabel(); state.needsRedraw = true; }
/* Цикл із бюджетами часу: крок, вимірювання, запис кадру і перемалювання
   мають різну ціну, тому кожне має власний інтервал. Інакше на слабкій
   відеокарті читання поля (readPixels) і хмара з десятків тисяч точок
   з'їдають кадр і сторінка перестає відповідати. */
let tLastMeasure = 0, tLastFrame = 0, tLastDraw = 0, tPrev = 0, stepsSinceFrame = 0, budget = 12;
/* Цикл із саморегулюванням. Виклики до відеокарти асинхронні: їхня справжня
   ціна спливає пізніше, тому просто міряти час усередині кадру недостатньо.
   Тому дивимось на тривалість усього кадру й підлаштовуємо кількість кроків. */
function loop(ts) {
  requestAnimationFrame(loop);
  pollGpuReads();
  const now = ts || performance.now();
  const frameMs = tPrev ? now - tPrev : 16; tPrev = now;
  if (state.running) {
    if (frameMs > 60) budget = Math.max(1, Math.floor(budget * 0.6));
    else if (frameMs < 28) budget = Math.min(speedCap(), Math.ceil(budget * 1.25) + 1);
    const n = Math.min(speedCap(), budget);
    // кроки йдуть порціями до найближчого кратного FRAME_K·frameStride, щоб кадри
    // історії лягали рівно на ті самі кроки, тобто рівномірно за модельним часом
    let done = 0;
    while (done < n) {
      const per = FRAME_K * state.frameStride;
      const k = Math.min(n - done, per - (state.sim.steps % per));
      advance(k); done += k;
      if (state.sim.steps % (FRAME_K * state.frameStride) === 0) captureFrame();
    }
    state.stepsPerFrame = n;
    if (now - tLastMeasure > 300) { measure(); tLastMeasure = now; }
    // коли хмару малює відеокарта, перемальовування дешеве — оновлюємо частіше
    if (now - tLastDraw > (state.gpu ? 33 : 100)) { redraw(); tLastDraw = now; }
  } else if (state.needsRedraw) { redraw(); state.needsRedraw = false; }
}
function syncPresetHighlight() {
  if (modeDropdown) modeDropdown.setValue(currentMode());
}
function setSlider(id, v, txt) { $(id + '_slider').value = v; $(id + '_val').textContent = txt; }
function applyPreset(key) {
  const p = PRESETS[key];
  state.T = p.T; state.c0 = p.c0; state.An = p.An;
  setSlider('T', p.T, p.T.toFixed(2)); setSlider('c0', p.c0, p.c0.toFixed(3)); setSlider('An', p.An, p.An.toFixed(2));
  state.running = false; updateStatusPill(); rebuild(); syncPresetHighlight();
}
function download(href, name) { const a = document.createElement('a'); a.download = name; a.href = href; a.click(); }
function exportCSV() {
  const s = state.sim;
  const head = `# SKMF 3D lattice=${s.lattice} L=${s.L}, Z=${s.Z}, N=${s.N}, T/Tc=${state.T}, c0=${state.c0}, An=${state.An}, M=${state.M}, dt=${s.dt}, seed=${s.seed}, backend=${state.gpu ? 'webgl2' : 'cpu'}\n# binodal=${state.T < 1 ? binodal3(state.T) : ''}, spinodal=${state.T < 1 ? spinodal3(state.T) : ''}, t_incubation=${state.tInc}\n`;
  const url = URL.createObjectURL(new Blob([head + 't,N_precipitates,fraction,variance,max_cluster\n' + state.hist.map(h => h.join(',')).join('\n')], { type: 'text/csv' }));
  download(url, `skmf3d_T${state.T}_c${state.c0}_An${state.An}.csv`);
  setTimeout(() => URL.revokeObjectURL(url), 1000);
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
  links.forEach(a => a.addEventListener('click', ev => { ev.preventDefault(); const t = document.querySelector(a.getAttribute('href')); if (t) t.scrollIntoView({ behavior: 'smooth', block: 'start' }); }));
  onScroll();
}

/* Після «Старт» фізичні параметри, ґратка, режим і обчислювач заблоковані, щоб експеримент
   не можна було змінити посеред прогону; розблоковує їх лише «Скинути» (пауза — ні).
   Швидкість показу, перемикачі виглядів, зрізи й перемотка фізику не чіпають і лишаються доступними. */
const LOCKABLE = ['T', 'c0', 'An', 'M', 'L'];
function setParamsLocked(locked) {
  state.paramsLocked = locked;
  for (const k of LOCKABLE) {
    const sl = $(k + '_slider'), blk = $('blk_' + k);
    if (sl) sl.disabled = locked;
    if (blk) blk.classList.toggle('off', locked);
  }
  for (const d of [latticeDropdown, modeDropdown]) d && d.setDisabled(locked);
  document.querySelectorAll('#backendToggle button').forEach(b => { b.disabled = locked; });
}

/* ----- ВІДЕО ІСТОРІЇ -----
   Програє збережені кадри історії від початку до останнього і кодує їх у відео
   (js/rotator-video.js, спільний з моделями ротаторів). Розрахунок на цей час
   стоїть на паузі; меню питає швидкість відео (типово 1× — темп екрана при
   швидкості часу 1×). Повторне натискання, «Старт», «Скинути» або повзунок часу
   зупиняють запис. У 3D зрізи у відео не пишуться: якщо вибрано вигляд «Зрізи», запис іде в об'ємі. */
const videoState = { busy: false, cancel: false, external: false, resized: false };
function setupVideo() {
  const btn = $('videoMainBtn'), idle = btn.textContent;
  const warn = text => { if (window.RotatorVideo) RotatorVideo.toast(btn, text); };
  const stopExternally = () => { if (videoState.busy) { videoState.cancel = true; videoState.external = true; } };
  for (const id of ['startBtn', 'resetBtn']) $(id).addEventListener('click', stopExternally);
  $('scrubberTrack').addEventListener('pointerdown', stopExternally);
  window.addEventListener('resize', () => { if (videoState.busy) { videoState.cancel = true; videoState.resized = true; } });
  // Safari губить click, якщо напис кнопки замінили між натисканням і
  // відпусканням, а «відео NN% · стоп» під час запису оновлюється постійно.
  // Зупинку ловимо на pointerdown, а наступний click ігноруємо.
  let stopPressed = false;
  btn.addEventListener('pointerdown', e => {
    if (e.button !== 0 || !videoState.busy) return;
    videoState.cancel = true; stopPressed = true;
    setTimeout(() => { stopPressed = false; }, 700);
  });
  btn.addEventListener('click', async () => {
    if (stopPressed) { stopPressed = false; return; }
    if (videoState.busy) { videoState.cancel = true; return; }
    const times = state.frames.map(f => f.t);
    if (times.length < 2 || !window.RotatorVideo) { warn('Замало історії: спершу запустіть розрахунок'); return; }
    const rate = SPEED_BASE * 60 * state.sim.dt;          // модельний час за секунду екрана при 1×
    const speed = await RotatorVideo.chooseSpeed(btn, { times, rate });
    if (speed === null || videoState.busy) return;
    const plan = speed === 'fit' ? RotatorVideo.plan(times.length) : RotatorVideo.planBySpeed(times, rate, speed);
    if (plan.frames < 2) { warn('Замало історії для цієї швидкості'); return; }
    const speedTag = speed === 'fit' ? '' : `_x${speed}`;
    const speedMark = speed === 'fit' ? '' : '   ' + String(speed).replace('.', ',') + '×';
    const saved = { running: state.running, frameIdx: state.frameIdx, live: state.live, view: state.view };
    state.running = false; updateStatusPill();
    if (state.view === 'slices') state.view = 'vol';   // зрізи у відео не записуються: лише об'єм або поверхня
    videoState.busy = true; videoState.cancel = false; videoState.external = false; videoState.resized = false;
    let lastK = -1, message = null;
    try {
      const res = await RotatorVideo.export({
        canvas: $('mainCanvas'), frames: plan.frames, fps: plan.fps,
        baseName: `skmf3D_${state.lattice}_L${state.sim.L}_T${state.T}_c${state.c0}${speedTag}`,
        draw: i => {
          const k = plan.pick[i];
          if (k !== lastK) {                        // повторний кадр не перемальовуємо
            state.videoFrame = k; state.frameIdx = k; state.live = false; updateFrameLabel();
            window.LAB_EXPORT = true;                // без службових написів на канві
            try { drawMain(); } finally { window.LAB_EXPORT = false; }
            lastK = k;
          }
          return 't = ' + state.frames[k].t.toFixed(1) + speedMark;
        },
        onProgress: p => { const s = 'відео ' + Math.round(100 * p) + '% · стоп'; if (btn.textContent !== s) btn.textContent = s; },
        isCancelled: () => videoState.cancel
      });
      if (res && res.ok) { btn.classList.add('flash-ok'); setTimeout(() => btn.classList.remove('flash-ok'), 900); }
    } catch (e) {
      console.error(e);
      message = 'Відео не вдалося записати';
    } finally {
      state.videoFrame = null;
      videoState.busy = false;
      btn.textContent = idle;
      state.view = saved.view;
      // якщо запис зупинили «Старт», «Скинути» чи повзунок — стан уже змінив користувач
      if (!videoState.external) {
        state.frameIdx = saved.frameIdx; state.live = saved.live; state.running = saved.running; updateStatusPill();
      }
      updateFrameLabel(); state.needsRedraw = true; redraw();
    }
    if (videoState.resized) message = 'Запис зупинено: змінився розмір вікна';
    if (message) warn(message);
  });
}
function bindUI() {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b => b.addEventListener('click', () => switchPage(b.dataset.page)));
  $('startBtn').addEventListener('click', () => {
    goLive(); state.running = true; updateStatusPill();
    setParamsLocked(true);          // параметри заблоковано до «Скинути»
  });
  $('pauseBtn').addEventListener('click', () => { state.running = false; state.needsRedraw = true; updateStatusPill(); });
  $('resetBtn').addEventListener('click', () => { state.running = false; updateStatusPill(); setParamsLocked(false); rebuild(); });
  $('csvBtn').addEventListener('click', exportCSV);
  modeDropdown = buildCustomDropdown({ options: MODE_OPTIONS, value: currentMode(), onChange: applyPreset });
  // Режим визначається самими T, c₀ і A_n, тож у «Посилання на цей дослід» він не потрапляє окремо
  delete modeDropdown.element._labGet; delete modeDropdown.element._labSet;
  $('modeMount').appendChild(modeDropdown.element);
  latticeDropdown = buildCustomDropdown({
    options: LATTICE_OPTIONS, value: state.lattice,
    onChange: val => {
      // інша ґратка — інший набір сусідів і інша T_c, тож розрахунок починається з нуля
      state.lattice = val; state.bench = null;
      state.running = false; updateStatusPill(); rebuild();
    }
  });
  $('latticeMount').appendChild(latticeDropdown.element);
  document.querySelectorAll('#backendToggle button').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('#backendToggle button').forEach(x => x.classList.toggle('active', x === b));
    state.backend = b.dataset.backend; state.bench = null;
    state.running = false; updateStatusPill(); rebuild();
  }));
  for (const [id, key] of [['viewToggle', 'view'], ['kinToggle', 'kinView']])
    document.querySelectorAll(`#${id} button`).forEach(b => b.addEventListener('click', () => {
      document.querySelectorAll(`#${id} button`).forEach(x => x.classList.toggle('active', x === b));
      state[key] = b.dataset.view;
      if (key === 'view') syncSliceRow();
      state.needsRedraw = true; if (!state.running) redraw();
    }));

  // положення зрізів
  window.syncSliceRow = function syncSliceRow() {
    const on = state.view === 'slices';
    $('sliceRow').hidden = !on;
    const L = state.sim.L;
    for (const [k, ax] of [['sx', 0], ['sy', 1], ['sz', 2]])
      $(k + '_val').textContent = Math.round(state.slice[ax] * (L - 1));
  }
  for (const [k, ax] of [['sx', 0], ['sy', 1], ['sz', 2]])
    $(k + '_slider').addEventListener('input', () => {
      state.slice[ax] = (+$(k + '_slider').value) / 100;
      syncSliceRow(); state.needsRedraw = true; if (!state.running) drawMain();
    });

  // обертання куба
  const mc = $('mainCanvas');
  let last = null;
  const down = ev => { if (state.view === 'slices') return; last = [ev.clientX, ev.clientY]; state.dragging = true; };
  const move = ev => {
    if (!state.dragging || !last) return;
    state.yaw += (ev.clientX - last[0]) * 0.008;
    state.pitch = Math.max(-1.3, Math.min(1.3, state.pitch + (ev.clientY - last[1]) * 0.008));
    last = [ev.clientX, ev.clientY]; state.needsRedraw = true; if (!state.running) drawMain();
  };
  const up = () => { state.dragging = false; last = null; };
  mc.addEventListener('pointerdown', down); window.addEventListener('pointermove', move); window.addEventListener('pointerup', up);

  // перемотка історії
  const track = $('scrubberTrack'), scrub = $('scrubber');
  let trackRect = null;
  const pauseForScrub = () => { if (state.running) { state.running = false; updateStatusPill(); } };
  function seekFromEvent(ev) {
    const r = trackRect || track.getBoundingClientRect();
    const x = ((ev.touches ? ev.touches[0].clientX : ev.clientX) - r.left) / r.width;
    const n = state.frames.length;
    state.frameIdx = Math.max(0, Math.min(n - 1, Math.round(x * (n - 1))));
    state.live = state.frameIdx >= n - 1;
    updateFrameLabel(); state.needsRedraw = true; if (!state.running) redraw();
  }
  track.addEventListener('pointerdown', ev => {
    ev.preventDefault(); pauseForScrub(); trackRect = track.getBoundingClientRect();
    scrub.classList.add('scrubbing'); seekFromEvent(ev);
    const mv = e => seekFromEvent(e);
    const fin = () => { trackRect = null; scrub.classList.remove('scrubbing'); window.removeEventListener('pointermove', mv); window.removeEventListener('pointerup', fin); };
    window.addEventListener('pointermove', mv); window.addEventListener('pointerup', fin);
  });
  track.addEventListener('touchstart', ev => {
    if (trackRect) return;
    ev.preventDefault(); pauseForScrub(); trackRect = track.getBoundingClientRect();
    scrub.classList.add('scrubbing'); seekFromEvent(ev);
  }, { passive: false });
  track.addEventListener('touchmove', ev => { ev.preventDefault(); seekFromEvent(ev); }, { passive: false });
  track.addEventListener('touchend', () => { trackRect = null; scrub.classList.remove('scrubbing'); });
  $('scrubberBackBtn').addEventListener('click', () => { goLive(); if (!state.running) redraw(); });

  $('phaseGraph').addEventListener('click', ev => {
    if (!phaseAxes) return;
    if (state.paramsLocked) { if (window.labToast) labToast($('phaseGraph'), 'Параметри заблоковано до «Скинути»'); return; }
    const r = $('phaseGraph').getBoundingClientRect(), dpr = window.devicePixelRatio || 1;
    const px = (ev.clientX - r.left) * dpr, py = (ev.clientY - r.top) * dpr, A = phaseAxes;
    let c = (px - A.pL) / A.iW, T = 1.12 - (py - A.pT) / A.iH * (1.12 - 0.3);
    // клік поза полем графіка ігноруємо, а всередині притискаємо до меж повзунків:
    // нижня смуга графіка (T/T_c від 0.30 до 0.35) раніше просто не реагувала
    if (px < A.pL || px > A.pL + A.iW || py < A.pT || py > A.pT + A.iH) return;
    c = Math.min(0.99, Math.max(0.01, c)); T = Math.min(1.1, Math.max(0.35, T));
    state.c0 = Math.round(c * 200) / 200; state.T = Math.round(T * 100) / 100;
    setSlider('c0', state.c0, state.c0.toFixed(3)); setSlider('T', state.T, state.T.toFixed(2));
    state.running = false; updateStatusPill(); rebuild(); syncPresetHighlight();
  });
  const pngs = { pngMainBtn: 'mainCanvas', pngPhaseBtn: 'phaseGraph', pngHistBtn: 'histGraph', pngKinBtn: 'kinGraph' };
  for (const [b, c] of Object.entries(pngs)) $(b).addEventListener('click', () => download(window.labExportShot ? labExportShot($(c), redraw) : $(c).toDataURL(), `skmf3d_${c}.png`));
  const sliders = [
    ['T', v => (+v).toFixed(2), v => { state.T = +v; }, true],
    ['c0', v => (+v).toFixed(3), v => { state.c0 = +v; }, true],
    ['An', v => (+v).toFixed(2), v => { state.An = +v; state.sim.An = +v; state.sim.chooseDt(); syncPresetHighlight(); }, false],
    ['M', v => (+v).toFixed(2), v => { state.M = +v; }, true],
    ['L', v => String(+v), v => { state.L = +v; }, true],
    ['speed', v => SPEEDS[+v] + '×', v => { state.speedIdx = +v; }, false]
  ];
  for (const [k, fmt, set, rebuilds] of sliders) {
    $(k + '_slider').addEventListener('input', () => { const v = $(k + '_slider').value; $(k + '_val').textContent = fmt(v); set(v); if (!rebuilds) state.needsRedraw = true; });
    if (rebuilds) $(k + '_slider').addEventListener('change', () => {
      state.running = false; updateStatusPill(); rebuild(); syncPresetHighlight();
    });
  }
  attachInfoTooltips();
  setupVideo();
  window.addEventListener('resize', () => { state.needsRedraw = true; });
}
bindUI(); rebuild(); syncPresetHighlight(); syncSliceRow(); setupDocsToc();
requestAnimationFrame(loop);
