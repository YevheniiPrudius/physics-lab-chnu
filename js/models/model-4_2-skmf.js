'use strict';
/* ============================================================
   ДВИГУН МОДЕЛІ 4.2 · SKMF
   Стохастична кінетична модель середнього поля
   (Erdélyi, Pasichnyy, Bezpalchuk, Tomán, Gajdics, Gusak, CPC 204, 31, 2016)
   Бінарний сплав A–B, квадратна ґратка L×L, тор, Z = 4.
   c_i — імовірність, що вузол i зайнятий атомом A.
   Одиниці: V = 1 (параметр регулярного розчину), k_B = 1, Γ₀ = 1.
   ============================================================ */
let _s = 20240917;
function seedRNG(s) { _s = (s >>> 0) || 1; }
function rnd() { _s ^= _s << 13; _s >>>= 0; _s ^= _s >> 17; _s ^= _s << 5; _s >>>= 0; return _s / 4294967296; }

const Z = 4;

/* Рівноважна (бінодальна) концентрація середнього поля для регулярного розчину:
   ln[c/(1−c)] = (ZV/kT)(2c − 1),  T_c = ZV/2k_B. Повертає меншу з двох симетричних гілок. */
function binodal(Tstar) {                    // Tstar = T/T_c
  if (Tstar >= 1) return 0.5;
  const a = 2 / Tstar;                       // ZV/kT = 2/T* (бо T_c = ZV/2)
  let lo = 1e-12, hi = 0.5 - 1e-12;
  for (let k = 0; k < 200; k++) {
    const m = 0.5 * (lo + hi);
    const f = Math.log(m / (1 - m)) - a * (2 * m - 1);
    if (f > 0) hi = m; else lo = m;          // f(0+) = −∞, f(0.5) = 0, рівноважний корінь між ними
  }
  return 0.5 * (lo + hi);
}
// спінодаль: d²f/dc² = 0  →  c(1 − c) = kT/(2ZV) = T*/4
function spinodal(Tstar) {
  const d = 1 - Tstar;
  return d <= 0 ? 0.5 : 0.5 * (1 - Math.sqrt(d));
}

class SKMF {
  /* o: {L, Tstar, c0, M, An, dt, init:'uniform'|'slab', seed} */
  init(o) {
    Object.assign(this, o);
    if (o.seed !== undefined) seedRNG(o.seed);
    const L = this.L, N = L * L;
    this.N = N;
    this.kT = this.Tstar * Z / 2;               // T_c = ZV/2 при V = 1
    this.c = new Float64Array(N);
    this.S = new Float64Array(N);               // Σ c по сусідах
    this.dc = new Float64Array(N);
    this.nb = new Int32Array(4 * N);
    for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      const i = y * L + x, o4 = 4 * i;
      this.nb[o4] = y * L + (x + 1) % L;          // праворуч
      this.nb[o4 + 1] = ((y + 1) % L) * L + x;    // униз
      this.nb[o4 + 2] = y * L + (x - 1 + L) % L;
      this.nb[o4 + 3] = ((y - 1 + L) % L) * L + x;
    }
    if (this.init_ === 'slab') {                  // дві фази, для перевірки рівноваги
      const cb = binodal(this.Tstar);
      for (let y = 0; y < L; y++) for (let x = 0; x < L; x++)
        this.c[y * L + x] = (x < L / 2) ? 1 - cb : cb;
    } else {
      for (let i = 0; i < N; i++) this.c[i] = this.c0 + 1e-4 * (2 * rnd() - 1);
    }
    this.chooseDt();
    this.mass0 = this.meanC();
    this.time = 0; this.steps = 0;
    this.history = [];                            // [t, кількість виділень, дисперсія]
  }

  chooseDt() {
    const V = 1, M = this.M, kT = this.kT;
    const Gmax = Math.exp(Z * (Math.max(0, M - V) + Math.max(0, M + V)) / kT);
    // Крок з умови позитивності для частот разом із шумом: Γ' ≤ Γ_max + √3·A_n/√dt,
    // і dt·Z·Γ' ≤ 0.9  →  Z·Γ_max·dt + Z·√3·A_n·√dt ≤ 0.9 (квадратне рівняння на √dt).
    // Тоді обмежувач потоку спрацьовує рідко — лише коли шум робить зворотну частоту від'ємною.
    const a = Z * Gmax, b = Z * Math.sqrt(3) * (this.An || 0);
    const x = (-b + Math.sqrt(b * b + 3.6 * a)) / (2 * a);
    this.dtMax = Math.min(0.02, x * x);
    this.dt = this.dtMax;
  }

  meanC() { let s = 0; for (let i = 0; i < this.N; i++) s += this.c[i]; return s / this.N; }

  /* Частота обміну A(i) ↔ B(j) у середньому полі.
     Енергія зв'язку атомів, що стрибають, обчислюється за поточним середнім оточенням:
       Γ_ij = Γ₀ exp{[(V_AA − V_AB)·S_i + (V_AB − V_BB)·S_j] / kT}
            = Γ₀ exp{[(M − V)·S_i + (M + V)·S_j] / kT},
     де S_i, S_j — суми c по сусідах вузлів i та j, V_αβ < 0 — енергії зв'язку.
     Звідси детальний баланс дає рівновагу регулярного розчину, а M впливає лише на кінетику. */
  step() {
    const N = this.N, c = this.c, S = this.S, dc = this.dc, nb = this.nb;
    const V = 1, M = this.M, kT = this.kT, dt = this.dt;
    const a = (M - V) / kT, b = (M + V) / kT;
    const noiseAmp = this.An > 0 ? this.An / Math.sqrt(dt) * Math.sqrt(3) : 0;
    let limited = 0;
    for (let i = 0; i < N; i++) {
      const o4 = 4 * i;
      S[i] = c[nb[o4]] + c[nb[o4 + 1]] + c[nb[o4 + 2]] + c[nb[o4 + 3]];
      dc[i] = 0;
    }
    // кожен зв'язок обробляємо один раз (праворуч і вниз) — потік антисиметричний, маса зберігається точно
    for (let i = 0; i < N; i++) {
      const ci = c[i], Si = S[i];
      for (let k = 0; k < 2; k++) {
        const j = nb[4 * i + k], cj = c[j], Sj = S[j];
        let Gij = Math.exp(a * Si + b * Sj);      // A: i → j
        let Gji = Math.exp(a * Sj + b * Si);      // A: j → i
        if (noiseAmp) {                           // ланжевенівський шум до частот (SKMF)
          Gij += noiseAmp * (2 * rnd() - 1);
          Gji += noiseAmp * (2 * rnd() - 1);
        }
        const J = ci * (1 - cj) * Gij - cj * (1 - ci) * Gji;   // потік A від i до j
        // Обмежувач: один зв'язок не може перенести більше чверті наявного
        // (атомів A з джерела або вільних місць у приймачі). Тоді після суми по 4 зв'язках
        // c лишається в [0, 1], маса зберігається точно.
        let q = dt * J;
        if (q > 0) { const cap = Math.min(ci, 1 - cj) / Z; if (q > cap) { q = cap; limited++; } }
        else if (q < 0) { const cap = Math.min(cj, 1 - ci) / Z; if (-q > cap) { q = -cap; limited++; } }
        dc[i] -= q; dc[j] += q;
      }
    }
    let clipped = 0;
    for (let i = 0; i < N; i++) {
      let v = c[i] + dc[i];
      if (v < 0) { clipped -= v; v = 0; } else if (v > 1) { clipped += v - 1; v = 1; }
      c[i] = v;
    }
    this.clipped = clipped;
    this.limited = limited;
    this.time += dt; this.steps++;
  }

  /* Спостережувані */
  variance() { const m = this.meanC(); let s = 0; for (let i = 0; i < this.N; i++) s += (this.c[i] - m) ** 2; return s / this.N; }
  // виділення: зв'язні області з c > 0.5 (4-зв'язність)
  /* aRich = true — шукаємо скупчення з c > поріг (фаза, багата на A),
     false — з c < поріг (фаза, багата на B) */
  precipitates(threshold = 0.5, minSize = 3, aRich = true) {
    const N = this.N, c = this.c, nb = this.nb, seen = new Uint8Array(N), st = new Int32Array(N);
    const inPhase = i => aRich ? c[i] > threshold : c[i] < threshold;
    const sizes = [];
    for (let i0 = 0; i0 < N; i0++) {
      if (seen[i0] || !inPhase(i0)) continue;
      let sp = 0, size = 0; st[sp++] = i0; seen[i0] = 1;
      while (sp) {
        const i = st[--sp]; size++;
        for (let k = 0; k < 4; k++) { const j = nb[4 * i + k]; if (!seen[j] && inPhase(j)) { seen[j] = 1; st[sp++] = j; } }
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
if (typeof module !== 'undefined') module.exports = { SKMF, binodal, spinodal, seedRNG, rnd, Z };


/* ============================================================
   GPU-ГІЛКА (WebGL2): той самий крок SKMF на відеокарті.
   Поле L×L — текстура R32F. Прохід 1: S(r) — сума концентрацій по
   чотирьох сусідах. Прохід 2: нова концентрація у формі «gather»:
   кожен вузол сам підсумовує потоки з усіма сусідами й записує лише
   власне значення. Шум — хеш від (номери вузлів зв'язку, крок, ключ
   прогону), тож обидва кінці зв'язку бачать однакові числа, потік
   антисиметричний і маса зберігається без спеціальних заходів.
   ============================================================ */
function mix32(h) {
  h ^= h >>> 16; h = Math.imul(h, 0x7feb352d);
  h ^= h >>> 15; h = Math.imul(h, 0x846ca68b);
  h ^= h >>> 16; return h >>> 0;
}
function seedKey(seed) { return (mix32((seed >>> 0) || 1) ^ 0x9e3779b9) >>> 0; }

const GPU_VS = `#version 300 es
in vec2 p; void main(){ gl_Position = vec4(p, 0.0, 1.0); }`;

const GPU_COMMON = `#version 300 es
precision highp float; precision highp int; precision highp sampler2D;
uniform sampler2D uC; uniform sampler2D uS;
uniform int uL, uStep;
uniform uint uKey;
uniform float uA, uB, uDt, uNoise;
const ivec2 NB[4] = ivec2[4](ivec2(1, 0), ivec2(0, 1), ivec2(-1, 0), ivec2(0, -1));
// періодичне замикання порівнянням: цілочисельна остача на відеокарті дорога
int wr(int a) { return a < 0 ? a + uL : (a >= uL ? a - uL : a); }
ivec2 wrap2(ivec2 v) { return ivec2(wr(v.x), wr(v.y)); }
uint mix32(uint h) {
  h ^= h >> 16u; h *= 0x7feb352du;
  h ^= h >> 15u; h *= 0x846ca68bu;
  h ^= h >> 16u; return h;
}
float hash01(int a, int b, int c) {           // 24 біти — у межах точності float
  uint h = mix32(mix32(mix32(uint(a) ^ uKey) ^ uint(b)) ^ (uint(c) * 0x85ebca6bu));
  return float(h >> 8u) / 16777216.0;
}`;

/* Прохід 1: P = (c, exp(aS), exp(bS)) — експоненти один раз на вузол, а не для кожного зв'язку. */
const GPU_FS_S = GPU_COMMON + `
out vec4 outP;
void main(){
  ivec2 t = ivec2(gl_FragCoord.xy);
  float s = 0.0;
  for (int k = 0; k < 4; k++) s += texelFetch(uC, wrap2(t + NB[k]), 0).r;
  outP = vec4(texelFetch(uC, t, 0).r, exp(uA * s), exp(uB * s), 0.0);
}`;

/* Прохід 2: Γ_ij = exp(aS_i)·exp(bS_j), Γ_ji = exp(aS_j)·exp(bS_i) — ті самі формули, що на процесорі. */
const GPU_FS_STEP = GPU_COMMON + `
out float outC;
void main(){
  ivec2 t = ivec2(gl_FragCoord.xy);
  vec4 Pi = texelFetch(uS, t, 0);
  float ci = Pi.x, e1 = Pi.y, e2 = Pi.z;
  int idx = t.y * uL + t.x;
  float acc = 0.0;
  for (int k = 0; k < 4; k++) {
    ivec2 tj = wrap2(t + NB[k]);
    vec4 Pj = texelFetch(uS, tj, 0);
    float cj = Pj.x;
    int jdx = tj.y * uL + tj.x;
    int lo = min(idx, jdx), hi = max(idx, jdx);
    float r1 = hash01(lo, hi, uStep), r2 = hash01(hi, lo, uStep);
    bool fwd = idx < jdx;
    float Gij = e1 * Pj.z + uNoise * (2.0 * (fwd ? r1 : r2) - 1.0);
    float Gji = Pj.y * e2 + uNoise * (2.0 * (fwd ? r2 : r1) - 1.0);
    float q = uDt * (ci * (1.0 - cj) * Gij - cj * (1.0 - ci) * Gji);
    float cap = (q > 0.0) ? min(ci, 1.0 - cj) * 0.25 : min(cj, 1.0 - ci) * 0.25;
    acc -= clamp(q, -cap, cap);
  }
  outC = clamp(ci + acc, 0.0, 1.0);
}`;

class SKMFGpu {
  /* перевіряємо один раз і запам'ятовуємо: інакше кожен перезапуск (клік по діаграмі,
     зміна L) створював би новий пробний контекст, а браузер тримає їх обмежену кількість */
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
  init(cpu) {                                    // cpu — екземпляр SKMF: параметри й початкове поле
    this.cpu = cpu; this.L = cpu.L;
    this.key = seedKey(cpu.seed || 1);
    const canvas = document.createElement('canvas');
    canvas.width = this.L; canvas.height = this.L;
    const gl = canvas.getContext('webgl2', { antialias: false, preserveDrawingBuffer: false });
    if (!gl || !gl.getExtension('EXT_color_buffer_float')) throw new Error('WebGL2 з float-текстурами недоступний');
    this.gl = gl;
    const mk = (type, src) => { const sh = gl.createShader(type); gl.shaderSource(sh, src); gl.compileShader(sh);
      if (!gl.getShaderParameter(sh, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(sh)); return sh; };
    const prog = fs => { const pr = gl.createProgram();
      gl.attachShader(pr, mk(gl.VERTEX_SHADER, GPU_VS)); gl.attachShader(pr, mk(gl.FRAGMENT_SHADER, fs));
      gl.bindAttribLocation(pr, 0, 'p'); gl.linkProgram(pr);
      if (!gl.getProgramParameter(pr, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(pr));
      const u = {}; for (const n of ['uC', 'uS', 'uL', 'uStep', 'uKey', 'uA', 'uB', 'uDt', 'uNoise']) u[n] = gl.getUniformLocation(pr, n);
      return { pr, u }; };
    this.pS = prog(GPU_FS_S); this.pStep = prog(GPU_FS_STEP);
    const vao = gl.createVertexArray(); gl.bindVertexArray(vao);
    gl.bindBuffer(gl.ARRAY_BUFFER, gl.createBuffer());
    gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([-1, -1, 3, -1, -1, 3]), gl.STATIC_DRAW);
    gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 2, gl.FLOAT, false, 0, 0);
    const tex = () => { const t = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, t);
      gl.texStorage2D(gl.TEXTURE_2D, 1, gl.R32F, this.L, this.L);
      for (const q of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, q, gl.NEAREST);
      for (const q of [gl.TEXTURE_WRAP_S, gl.TEXTURE_WRAP_T]) gl.texParameteri(gl.TEXTURE_2D, q, gl.CLAMP_TO_EDGE);
      return t; };
    this.texC = [tex(), tex()];
    this.texS = gl.createTexture();                  // (c, exp(aS), exp(bS), —) для кроку
    gl.bindTexture(gl.TEXTURE_2D, this.texS);
    gl.texStorage2D(gl.TEXTURE_2D, 1, gl.RGBA32F, this.L, this.L);
    for (const q of [gl.TEXTURE_MIN_FILTER, gl.TEXTURE_MAG_FILTER]) gl.texParameteri(gl.TEXTURE_2D, q, gl.NEAREST);
    for (const q of [gl.TEXTURE_WRAP_S, gl.TEXTURE_WRAP_T]) gl.texParameteri(gl.TEXTURE_2D, q, gl.CLAMP_TO_EDGE);
    this.fbo = gl.createFramebuffer();
    this.cur = 0;
    this.readBuf = new Float32Array(this.L * this.L);
    this.upload(cpu.c);
  }
  upload(field) {
    const gl = this.gl;
    gl.bindTexture(gl.TEXTURE_2D, this.texC[this.cur]);
    gl.texSubImage2D(gl.TEXTURE_2D, 0, 0, 0, this.L, this.L, gl.RED, gl.FLOAT, Float32Array.from(field));
  }
  download(out) {                                // поле з відеокарти → out (Float64Array поля процесорної моделі)
    const gl = this.gl;
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.fbo);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, this.texC[this.cur], 0);
    gl.readPixels(0, 0, this.L, this.L, gl.RED, gl.FLOAT, this.readBuf);
    out.set(this.readBuf);
    return out;
  }
  pass(P, target, u) {
    const gl = this.gl;
    gl.useProgram(P.pr);
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.fbo);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, target, 0);
    gl.viewport(0, 0, this.L, this.L);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, this.texC[this.cur]); gl.uniform1i(P.u.uC, 0);
    gl.activeTexture(gl.TEXTURE1); gl.bindTexture(gl.TEXTURE_2D, this.texS); gl.uniform1i(P.u.uS, 1);
    gl.uniform1i(P.u.uL, this.L); gl.uniform1i(P.u.uStep, u.step);
    if (P.u.uKey) gl.uniform1ui(P.u.uKey, this.key);
    gl.uniform1f(P.u.uA, u.a); gl.uniform1f(P.u.uB, u.b); gl.uniform1f(P.u.uDt, u.dt); gl.uniform1f(P.u.uNoise, u.noise);
    gl.drawArrays(gl.TRIANGLES, 0, 3);
  }
  /* Відкладене читання поля: readPixels у буфер PIXEL_PACK_BUFFER і fenceSync. Розрахунок
     іде далі, а дані забираються, коли відеокарта їх справді записала, — без зупинки
     конвеєра. Повертає false, якщо всі буфери ще зайняті (тоді читаємо звичайним способом). */
  requestRead(tag) {
    const gl = this.gl, bytes = this.L * this.L * 4;
    if (!this.pbo) {
      this.pbo = []; for (let k = 0; k < 64; k++) { const b = gl.createBuffer(); gl.bindBuffer(gl.PIXEL_PACK_BUFFER, b); gl.bufferData(gl.PIXEL_PACK_BUFFER, bytes, gl.STREAM_READ); this.pbo.push(b); }
      gl.bindBuffer(gl.PIXEL_PACK_BUFFER, null); this.pboFree = this.pbo.slice(); this.pending = [];
    }
    if (!this.pboFree.length) return false;
    const buf = this.pboFree.pop();
    gl.bindFramebuffer(gl.FRAMEBUFFER, this.fbo);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, this.texC[this.cur], 0);
    gl.bindBuffer(gl.PIXEL_PACK_BUFFER, buf);
    gl.readPixels(0, 0, this.L, this.L, gl.RED, gl.FLOAT, 0);
    gl.bindBuffer(gl.PIXEL_PACK_BUFFER, null);
    const fence = gl.fenceSync(gl.SYNC_GPU_COMMANDS_COMPLETE, 0);
    gl.flush();
    this.pending.push({ buf, fence, tag, t: this.cpu.time, steps: this.cpu.steps });
    return true;
  }
  /* Забрати готові читання по черзі; cb(запис, поле). */
  pollReads(cb, out) {
    const gl = this.gl;
    while (this.pending && this.pending.length) {
      const e = this.pending[0];
      if (gl.clientWaitSync(e.fence, 0, 0) === gl.TIMEOUT_EXPIRED) break;
      gl.deleteSync(e.fence);
      gl.bindBuffer(gl.PIXEL_PACK_BUFFER, e.buf);
      gl.getBufferSubData(gl.PIXEL_PACK_BUFFER, 0, this.readBuf);
      gl.bindBuffer(gl.PIXEL_PACK_BUFFER, null);
      this.pending.shift(); this.pboFree.push(e.buf);
      out.set(this.readBuf);
      cb(e, out);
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
      const u = { a, b, dt: cpu.dt, noise, step: cpu.steps + 1 };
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
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8, 16];          // множник темпу показу
const SPEED_BASE = 60;                                // 1× = 60 кроків схеми Ейлера на кадр
let speedAcc = 0;
function speedSteps() {                              // ціла кількість кроків на цей кадр
  speedAcc += SPEEDS[state.speedIdx] * SPEED_BASE;
  const k = Math.floor(speedAcc); speedAcc -= k; return k;
}

const PRESETS = {
  meta:   { T: 0.6, c0: 0.15, An: 0.45, label: 'метастабільна область, шум увімкнений — зародження після інкубації. Кнопка підсвічується щоразу, коли точка на діаграмі потрапляє в цю область.' },
  kmf:    { T: 0.6, c0: 0.15, An: 0,    label: 'метастабільна область без шуму — детермінована модель KMF нічого не зародить, хоч скільки чекайте' },
  spin:   { T: 0.4, c0: 0.5, An: 0.2,  label: 'усередині спінодалі — розпад іде одразу по всьому об\'єму, без інкубації' },
  stable: { T: 0.6, c0: 0.035, An: 0.45, label: 'стабільна область — флуктуації є, але виділення не виживають' }
};

const MODE_NAMES = {
  meta: 'Метастабільна: зародження',
  kmf: 'Метастабільна без шуму (KMF)',
  spin: 'Нестабільна: спінодальний розпад',
  stable: 'Стабільна'
};
const MODE_DESC = {
  meta: 'Склад між бінодаллю і спінодаллю, шум увімкнений. Однорідний сплав стійкий щодо малих збурень, тож розпад починається не одразу: шум створює докритичні скупчення, вони з\'являються й розчиняються, аж поки одне не подолає бар\'єр зародження і не почне рости. Між стартом і появою першого зародка, що почав рости, минає час інкубації.',
  kmf: 'Склад між бінодаллю і спінодаллю, але шум вимкнений (A_n = 0) — це детермінована кінетична модель середнього поля Мартіна. Флуктуацій скінченного розміру немає, тож бар\'єр зародження подолати нічим: сплав лишається однорідним, хоч скільки чекайте.',
  spin: 'Склад усередині спінодалі: однорідний стан нестійкий щодо нескінченно малих збурень, бар\'єра зародження немає. Розпад іде одразу по всій площі і дає взаємопроникну структуру двох фаз, яка далі укрупнюється.',
  stable: 'Склад поза бінодаллю: однорідний сплав рівноважний. Шум створює флуктуації складу, але будь-яке скупчення атомів A розчиняється назад, і виділення не виживають.'
};
const MODE_OPTIONS = Object.keys(PRESETS).map(k => ({
  value: k, label: MODE_NAMES[k],
  description: MODE_DESC[k] + ` Ставить T/T_c = ${PRESETS[k].T.toFixed(2)}, c₀ = ${PRESETS[k].c0}, A_n = ${PRESETS[k].An.toFixed(2)}.`
}));
let modeDropdown = null;


const PARAM_INFO = {
  T: { title: 'T / T_c · температура', desc: 'Температура відносно критичної температури розшарування середнього поля T_c = ZV/2k_B. Вище T_c сплав змішується за будь-якого складу, нижче з\'являється двофазна область.',
    formula: 'k_BT_c = \\tfrac{Z V}{2}', notes: ['Z = 4 для квадратної ґратки'] },
  c0: { title: 'c₀ · склад', desc: 'Середня частка атомів A. Разом із температурою визначає, у якій області фазової діаграми перебуває сплав: стабільній, метастабільній чи нестабільній.', notes: ['Маса зберігається з машинною точністю на процесорі і до 10⁻⁷ на відеокарті (float32)'] },
  An: { title: 'A_n · амплітуда шуму Ланжевена', desc: 'Головна ідея SKMF: до частот обміну додається випадкова величина з нульовим середнім. Без шуму (A_n = 0) модель стає детермінованою моделлю Мартіна (KMF) і не здатна подолати бар\'єр зародження.',
    formula: '\\delta\\Gamma^{\\text{Lang}} = \\frac{A_n}{\\sqrt{dt}}\\sqrt3\\,(2\\,\\xi - 1)', notes: ['ξ — рівномірне випадкове число з [0, 1)', 'A_n не пов\'язана з T автоматично — це окремий параметр моделі'] },
  M: { title: 'M · асиметрія дифузії', desc: 'M = (V_AA − V_BB)/2 визначає, наскільки рухливість атомів залежить від оточення. На рівновагу M не впливає, лише на швидкість: при M ≠ 0 дифузія в A-багатих і B-багатих областях різна.',
    formula: 'M = \\tfrac{V_{AA} - V_{BB}}{2}', notes: [] },
  L: { title: 'L · розмір ґратки', desc: 'Квадратна ґратка L×L з періодичними межами, Z = 4 найближчі сусіди. В оригінальній роботі SKMF рахує тривимірні ґратки: ГЦК (Z = 12) і ОЦК (Z = 8). Рівняння ті самі, змінюється лише число сусідів, від якого залежать T_c = ZV/2k_B і межі двофазної області.', notes: ['Зміна L перезапускає розрахунок', 'Для 2D квадратної ґратки Z = 4'] },
  speed: { title: 'Швидкість часу', desc: '1× — 60 кроків схеми Ейлера на кадр. Скільки кроків явної схеми Ейлера виконується між оновленнями екрана. Крок часу dt вибирається автоматично з умови стійкості.', notes: [] },
  obs_bin: { title: 'Рівноважні склади', desc: 'Бінодаль середнього поля для регулярного розчину. Після розпаду гістограма має зібратися в два піки саме біля цих значень.',
    formula: '\\ln\\frac{c}{1-c} = \\frac{ZV}{k_BT}\\,(2c-1)', notes: [] }
};


/* ============================================================
   СТАН
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = { a: '#0066cc', th: '#1d8348', dim: '#86868b', w: '#c2410c', sp: '#b7791f' };

const state = {
  T: 0.4, c0: 0.5, An: 0.2, M: 0, L: 64, speedIdx: 3,   // типово — середина спінодальної області
  running: false, needsRedraw: true, view: 'c', kinView: 'n',
  sim: new SKMF(), hist: [], tInc: null,
  gpu: null, backend: 'auto', bench: null, paramsLocked: false,
  frames: [], frameStride: 1, frameIdx: -1, live: true     // історія поля для перемотки
};
/* Кадри історії (повзунок часу, відео) — завжди рівномірно за модельним часом:
   кадр пишеться кожні FRAME_K·frameStride кроків. Коли вичерпано бюджет пам'яті
   або ліміт кількості, лишається кожен другий кадр, а інтервал подвоюється — тож
   початок і кінець прогону зберігаються однаково густо. Поле квантоване до
   Uint16Array (крок 1/65535): для показу й відео цього досить, а статистика
   рахується з повного поля моделі. */
const FRAME_K = 25;
const FRAME_QMAX = 65535;
const FRAME_BUDGET = ((navigator.deviceMemory && navigator.deviceMemory <= 4) ? 24 : 64) * 1024 * 1024;
const FRAME_MAX = 4000;
const Lval = () => state.L;

function region(T, c) {
  if (T >= 1) return { key: 'stable', name: 'однофазна область (вище T_c)', color: '#1d8348' };
  const cb = binodal(T), cs = spinodal(T), x = Math.min(c, 1 - c);
  if (x < cb) return { key: 'stable', name: 'стабільна область', color: '#1d8348' };
  if (x < cs) return { key: 'meta', name: 'метастабільна область', color: '#b7791f' };
  return { key: 'unstable', name: 'нестабільна (спінодальна) область', color: '#c2410c' };
}

function newSeed() { return (Math.random() * 2 ** 31) | 0; }
function rebuild() {
  state.sim.init({ L: Lval(), Tstar: state.T, c0: state.c0, M: state.M, An: state.An,
                   init_: 'uniform', seed: newSeed() });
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
    const key = `${Math.round(Math.log2(state.sim.N) * 2)}`;   // клас розміру (крок ×√2), а не кожне L
    if (!state.bench || state.bench.key !== key) { benchmarkBackends(); if (state.bench) state.bench.key = key; }
    else if (state.bench.gpuMs > state.bench.cpuMs) { state.gpu.dispose(); state.gpu = null; }
  }
  updateBackendBadge();
  state.hist = [[0, 0, 0, state.sim.variance(), 0]];
  state.tInc = null;
  state.frames = []; state.frameBytes = 0; state.frameStride = 1; state.frameIdx = -1; state.live = true;
  cachedP = { sizes: [], frac: 0, maxSize: 0 };   // інакше в таблиці лишалися б числа попереднього прогону
  syncField(); captureFrom(state.sim.c, state.sim.time); measureFrom(state.sim.c, state.sim.time);
  state.hist = [[0, 0, 0, state.sim.variance(), 0]];
  state.needsRedraw = true;
  redraw();
}

/* ============================================================
   ВИМІРЮВАННЯ ПІД ЧАС РОЗРАХУНКУ
   ============================================================ */
/* Історія поля концентрації: кадри зберігаються як Float32, а коли буфер заповнюється,
   кожен другий викидається й крок запису подвоюється — так уся історія лишається
   рівномірною за часом, а пам'ять обмеженою (200 кадрів × L² × 4 байти). */
/* Короткий замір: на слабкій або програмній відеокарті та на малій ґратці WebGL2 буває
   повільнішим за процесор, тому в режимі «Авто» міряємо обидві гілки й лишаємо швидшу. */
function benchmarkBackends() {
  const probe = new SKMF();
  probe.init({ L: state.sim.L, Tstar: state.T, c0: state.c0, M: state.M, An: state.An, init_: 'uniform', seed: 1 });
  const g = new SKMFGpu(); g.init(probe);
  g.step(3); g.download(probe.c);                 // прогрів: компіляція шейдерів і перший запуск
  const nGpu = 50, t1 = performance.now();
  g.step(nGpu); g.download(probe.c);              // примусова синхронізація, інакше час буде занижений
  const gpuMs = (performance.now() - t1) / nGpu;
  const nCpu = 20, t0 = performance.now();
  for (let i = 0; i < nCpu; i++) probe.step();
  const cpuMs = (performance.now() - t0) / nCpu;
  state.bench = { cpuMs, gpuMs };
  g.dispose();
  if (gpuMs > cpuMs) { state.gpu.dispose(); state.gpu = null; }   // процесор виявився швидшим
  seedRNG(state.sim.seed);                         // замір зсунув спільний генератор процесорної гілки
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
  if (n <= 0) return;
  if (state.gpu) { state.gpu.step(n); fieldDirty = true; }
  else for (let k = 0; k < n; k++) state.sim.step();
}
function captureFrame() { sampleField(false, true); }
function captureFrom(field, t) {
  const N = state.sim.N, q = new Uint16Array(N);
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
  // під час прогону на відеокарті показуємо поле з останнього відкладеного виміру (не старше 25 кроків);
  // на паузі забираємо точний поточний стан
  if (!f) { if (!state.running) syncField(); return state.sim.c; }
  if (_frameDec.src !== f) {
    const arr = (_frameDec.arr && _frameDec.arr.length === f.q.length) ? _frameDec.arr : new Float32Array(f.q.length);
    for (let i = 0; i < f.q.length; i++) arr[i] = f.q[i] / FRAME_QMAX;
    _frameDec.src = f; _frameDec.arr = arr;
  }
  return _frameDec.arr;
}

let cachedP = { sizes: [], frac: 0, maxSize: 0 };
/* Скупчення до ~10–14 вузлів — докритичні флуктуації: вони з'являються й розчиняються.
   Поріг 15 вузлів — робочий критерій виявлення зародка, а не критичний розмір теорії
   зародження: у перевірочних прогонах скупчення, що його перетнули, далі росли. Виділенням рахуємо скупчення ≥ 8 вузлів. */
const N_COUNT = 8, N_SUPER = 15;
/* Виділеннями вважаємо скупчення фази МЕНШОСТІ: при c₀ < 0.5 це області, багаті на A,
   при c₀ > 0.5 — навпаки, багаті на B. Модель симетрична відносно заміни c → 1 − c. */
function minorityIsA() { return state.c0 <= 0.5; }
function measure() { sampleField(true, false); }
function measureFrom(field, t) {
  const s = state.sim;
  if (field !== s.c) s.c.set(field);               // останнє відоме поле
  const all = s.precipitates(0.5, 3, minorityIsA());
  const sizes = all.filter(v => v >= N_COUNT);
  const maxSize = all.length ? Math.max(...all) : 0;
  let n = 0; const mA = minorityIsA();
  for (let i = 0; i < s.N; i++) if (mA ? s.c[i] > 0.5 : s.c[i] < 0.5) n++;
  cachedP = { sizes, frac: n / s.N, maxSize };
  if (maxSize >= N_SUPER && state.tInc === null) state.tInc = t;
  state.hist.push([t, sizes.length, cachedP.frac, s.variance(), maxSize]);
  if (state.hist.length > 3000) state.hist = state.hist.filter((_, i) => i % 2 === 0);
}
/* Вимір і/або кадр історії: на відеокарті — відкладеним читанням (без зупинки розрахунку),
   на процесорі — одразу. Час і номер кроку беруться на момент запиту. */
function sampleField(doMeasure, doCapture) {
  if (state.gpu && state.gpu.requestRead((doMeasure ? 'm' : '') + (doCapture ? 'f' : ''))) return;
  syncField();
  const s = state.sim;
  if (doCapture) captureFrom(s.c, s.time);
  if (doMeasure) measureFrom(s.c, s.time);
}
let readBuf64 = null;
function pollGpuReads() {
  const g = state.gpu;
  if (!g || !g.pending || !g.pending.length) return;
  if (!readBuf64 || readBuf64.length !== state.sim.N) readBuf64 = new Float64Array(state.sim.N);
  g.pollReads((e, field) => {
    if (g !== state.gpu) return;                     // розрахунок уже перезапущено
    if (e.tag.includes('f') && e.steps % (FRAME_K * state.frameStride) === 0) captureFrom(field, e.t);
    if (e.tag.includes('m')) measureFrom(field, e.t);
  }, readBuf64);
}

/* ============================================================
   ПАНЕЛЬ i · поле концентрації
   ============================================================ */
const off = document.createElement('canvas');
function drawMain() {
  const P = beginPlot($('mainCanvas')); const { ctx, W, H, dpr } = P;
  const s = state.sim, L = s.L, N = s.N, field = shownField();
  if (off.width !== L) { off.width = L; off.height = L; }
  const octx = off.getContext('2d'), img = octx.createImageData(L, L), d = img.data;
  for (let i = 0; i < N; i++) {
    const v = field[i], k = 4 * i;
    if (state.view === 'p') {
      const on = minorityIsA() ? v > 0.5 : v < 0.5;
      d[k] = on ? 0 : 243; d[k + 1] = on ? 102 : 244; d[k + 2] = on ? 204 : 247;
    } else {
      // 0 → світлий B, 1 → насичений синій A (гамма, щоб розрізнити малі концентрації)
      const g = Math.pow(Math.max(0, Math.min(1, v)), 0.6);
      d[k] = 243 * (1 - g); d[k + 1] = 244 * (1 - g) + 102 * g; d[k + 2] = 247 * (1 - g) + 204 * g;
    }
    d[k + 3] = 255;
  }
  octx.putImageData(img, 0, 0);
  const pad = 14 * dpr, size = Math.min(W, H) - 2 * pad, ox = (W - size) / 2, oy = (H - size) / 2;
  ctx.imageSmoothingEnabled = state.view === 'c';
  ctx.drawImage(off, ox, oy, size, size);
  ctx.strokeStyle = cssv('--line-2'); ctx.lineWidth = 1 * dpr; ctx.strokeRect(ox, oy, size, size);
  const fr = state.frames[state.frameIdx];
  $('mainCaption').innerHTML = (state.live ? '' : `<b>історія:</b> кадр t = ${fr ? fr.t.toFixed(1) : '—'} з ${state.frames.length}; поверніть повзунок праворуч, щоб знову бачити поточний стан · `) +
    (state.view === 'c'
    ? `колір — частка атомів A у вузлі: світлий — B, синій — A · ${L}×${L} вузлів`
    : `синім — вузли фази меншості (c ${minorityIsA() ? '&gt;' : '&lt;'} 0.5) · виділень ≥ ${N_COUNT} вузлів: ${cachedP.sizes.length} · найбільше скупчення ${cachedP.maxSize}`);
}

/* ============================================================
   ПАНЕЛЬ ii · фазова діаграма
   ============================================================ */
let phaseAxes = null;
function drawPhase() {
  const P = beginPlot($('phaseGraph')); const { ctx, dpr } = P;
  const A = axes(P, { xMin: 0, xMax: 1, yMin: 0.3, yMax: 1.12, xLabel: 'c — частка A', yLabel: 'T / T_c' });
  phaseAxes = A;
  clip(P, A);
  const Ts = [], bl = [], br = [], sl = [], sr = [];
  for (let T = 0.3; T <= 1.0001; T += 0.005) { Ts.push(T); const b = binodal(T), sp = spinodal(T); bl.push(b); br.push(1 - b); sl.push(sp); sr.push(1 - sp); }
  // заливка метастабільних і нестабільних областей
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
  $('phaseCaption').innerHTML = `Поточний стан: <span class="region-badge" style="background:${r.color}1f;color:${r.color}">${r.name}</span> · зелена — бінодаль (межа двофазної області), пунктир — спінодаль (межа абсолютної нестійкості). Жовта смуга між ними — метастабільна область: тут розпад можливий лише через зародження.`;
}

/* ============================================================
   ПАНЕЛЬ v · гістограма складу
   ============================================================ */
function drawHist() {
  const P = beginPlot($('histGraph')); const { ctx, dpr } = P;
  const s = state.sim, bins = 50, field = shownField(), h = new Float64Array(bins);   // гістограма показаного кадру
  for (let i = 0; i < field.length; i++) h[Math.min(bins - 1, Math.floor(field[i] * bins))]++;
  const tot = s.N, dens = [...h].map(v => v / tot * bins);
  const yMax = Math.max(...dens, 1);
  const A = axes(P, { xMin: 0, xMax: 1, yMin: 0, yMax: yMax * 1.1, xLabel: 'c', yLabel: 'P(c)' });
  clip(P, A);
  ctx.fillStyle = 'rgba(0,102,204,0.55)';
  for (let b = 0; b < bins; b++) if (dens[b] > 0) {
    const x0 = A.X(b / bins), x1 = A.X((b + 1) / bins), y = A.Y(dens[b]);
    ctx.fillRect(x0 + 0.5, y, Math.max(1, x1 - x0 - 1), A.Y(0) - y);
  }
  if (state.T < 1) { const cb = binodal(state.T); vline(ctx, A, cb, COL.th, [5 * dpr, 4 * dpr], 0.9); vline(ctx, A, 1 - cb, COL.th, [5 * dpr, 4 * dpr], 0.9); }
  vline(ctx, A, state.c0, COL.dim, [2 * dpr, 3 * dpr], 0.6);
  ctx.restore();
  note(P, A, 'після розпаду два піки мають стати біля рівноважних складів (зелений пунктир)');
}

/* ============================================================
   ПАНЕЛЬ vi · кінетика
   ============================================================ */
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
    note(P, A, 'дисперсія складу: у нестабільній області росте експоненційно з самого початку, у метастабільній — стрибком після зародження');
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
  // частка нової фази на тій самій осі, в масштабі nMax
  line(ctx, hs.map(h => h[0]), hs.map(h => h[2] / 0.5 * nMax), A.X, A.Y, COL.sp, 1.4 * dpr);
  if (state.tInc !== null) vline(ctx, A, state.tInc, COL.w, [4 * dpr, 4 * dpr], 0.8);
  ctx.restore();
  note(P, A, `синя — кількість виділень, охриста — частка нової фази (верх осі = 0.5)${state.tInc !== null ? ' · теракотова — перше виділення' : ''}`);
}

/* ============================================================
   СТАТИСТИКА
   ============================================================ */
function updateStats() {
  if (!state.running) syncField();
  const s = state.sim, r = region(state.T, state.c0);
  $('st_t').textContent = s.time.toFixed(1);
  $('st_np').textContent = cachedP.sizes.length;
  $('st_frac').textContent = cachedP.frac.toFixed(3);
  $('st_tinc').textContent = state.tInc === null ? '—' : state.tInc.toFixed(1);
  $('st_mean').textContent = cachedP.maxSize + (cachedP.maxSize >= N_SUPER ? ' · вище порогу' : cachedP.maxSize ? ' · нижче порогу' : '');
  $('st_var').textContent = s.variance().toExponential(2);
  if (state.T < 1) {
    const cb = binodal(state.T);
    $('st_bin').textContent = `${cb.toFixed(4)} / ${(1 - cb).toFixed(4)}`;
    $('st_sp').textContent = `${spinodal(state.T).toFixed(4)} / ${(1 - spinodal(state.T)).toFixed(4)}`;
  } else { $('st_bin').textContent = '—'; $('st_sp').textContent = '—'; }
  $('st_extra').innerHTML = (state.live ? '' : '<b>картки показують поточний стан (live), а не вибраний кадр історії</b><br>') + `⟨c⟩ = ${s.meanC().toFixed(6)} (зміна ${(s.meanC() - s.mass0).toExponential(1)}) · крок dt = ${s.dt.toExponential(2)} · обмежено потоків на кроці: ${state.gpu ? '— (GPU)' : (s.limited || 0)}<br>виділення — скупчення ≥ ${N_COUNT} вузлів; поріг виявлення зародка — ≥ ${N_SUPER} вузлів`;
  $('progressLine').innerHTML = `<span class="region-badge" style="background:${r.color}1f;color:${r.color}">${r.name}</span> · ` +
    (state.An > 0 ? `шум A<sub>n</sub> = ${state.An.toFixed(2)} (SKMF)` : 'шум вимкнено: детермінована модель Мартіна (KMF)');
}

function redraw() { if (!state.running) syncField(); drawMain(); drawPhase(); drawHist(); drawKin(); updateStats(); }

/* ============================================================
   ЦИКЛ І КЕРУВАННЯ
   ============================================================ */
function goLive() {
  state.frameIdx = state.frames.length - 1;
  state.live = true;
  updateFrameLabel();
  state.needsRedraw = true;
}
function updateStatusPill() { $('statusPill').classList.toggle('running', state.running); $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE'; }
let frame = 0;
function loop() {
  requestAnimationFrame(loop);
  pollGpuReads();
  if (state.running) {
    const n = speedSteps(), t0 = performance.now();
    // кроки йдуть порціями до найближчого кратного 25: тоді вимір і кадр історії
    // припадають на ті самі кроки, що й раніше, а GPU рахує порцію без зупинок
    let done = 0;
    while (done < n) {
      const k = Math.min(n - done, 25 - (state.sim.steps % 25));
      advance(k); done += k;
      const st = state.sim.steps;
      if (st % 25 === 0) sampleField(true, st % (FRAME_K * state.frameStride) === 0);
      if (performance.now() - t0 > 30) break;
    }
    if (++frame % 2 === 0) redraw(); else updateStats();
  } else if (state.needsRedraw) { redraw(); state.needsRedraw = false; }
}
function setSlider(id, v, txt) { $(id + '_slider').value = v; $(id + '_val').textContent = txt; }
/* Підсвічуємо режим за ФАКТИЧНИМ станом, а не за точним збігом чисел:
   де опинилася точка на фазовій діаграмі й чи ввімкнений шум. Тому після кліку
   по діаграмі кнопка потрібного режиму лишається виділеною. */
function currentMode() {
  const r = region(state.T, state.c0).key;
  if (r === 'unstable') return 'spin';
  if (r === 'stable') return 'stable';
  return state.An > 0 ? 'meta' : 'kmf';     // метастабільна область: із шумом або без нього
}
function syncPresetHighlight() {
  if (modeDropdown) modeDropdown.setValue(currentMode());
}
function applyPreset(key) {
  const p = PRESETS[key];
  state.T = p.T; state.c0 = p.c0; state.An = p.An;
  setSlider('T', p.T, p.T.toFixed(2)); setSlider('c0', p.c0, p.c0.toFixed(3)); setSlider('An', p.An, p.An.toFixed(2));
  state.running = false; updateStatusPill(); rebuild();
  syncPresetHighlight();
}
function download(href, name) { const a = document.createElement('a'); a.download = name; a.href = href; a.click(); }
function exportCSV() {
  const s = state.sim;
  const head = `# SKMF 2D square lattice L=${s.L}, T/Tc=${state.T}, c0=${state.c0}, An=${state.An}, M=${state.M}, dt=${s.dt}, seed=${s.seed}, backend=${state.gpu ? 'webgl2' : 'cpu'}\n# binodal=${state.T < 1 ? binodal(state.T) : ''}, spinodal=${state.T < 1 ? spinodal(state.T) : ''}, t_incubation=${state.tInc}\n`;
  const rows = state.hist.map(h => h.join(',')).join('\n');
  const url = URL.createObjectURL(new Blob([head + 't,N_precipitates,fraction,variance,max_cluster\n' + rows], { type: 'text/csv' }));
  download(url, `skmf_T${state.T}_c${state.c0}_An${state.An}.csv`);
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

/* Після «Старт» фізичні параметри, режим і обчислювач заблоковані, щоб експеримент
   не можна було змінити посеред прогону; розблоковує їх лише «Скинути» (пауза — ні).
   Швидкість показу, перемикачі виглядів і перемотка фізику не чіпають і лишаються доступними. */
const LOCKABLE = ['T', 'c0', 'An', 'M', 'L'];
function setParamsLocked(locked) {
  state.paramsLocked = locked;
  for (const k of LOCKABLE) {
    const sl = $(k + '_slider'), blk = $('blk_' + k);
    if (sl) sl.disabled = locked;
    if (blk) blk.classList.toggle('off', locked);
  }
  for (const d of [modeDropdown]) d && d.setDisabled(locked);
  document.querySelectorAll('#backendToggle button').forEach(b => { b.disabled = locked; });
}

/* ----- ВІДЕО ІСТОРІЇ -----
   Програє збережені кадри історії від початку до останнього і кодує їх у відео
   (js/rotator-video.js, спільний з моделями ротаторів). Розрахунок на цей час
   стоїть на паузі; меню питає швидкість відео (типово 1× — темп екрана при
   швидкості часу 1×). Повторне натискання, «Старт», «Скинути» або повзунок часу
   зупиняють запис. */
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
    videoState.busy = true; videoState.cancel = false; videoState.external = false; videoState.resized = false;
    let lastK = -1, message = null;
    try {
      const res = await RotatorVideo.export({
        canvas: $('mainCanvas'), frames: plan.frames, fps: plan.fps,
        baseName: `skmf2D_${state.view}_L${state.sim.L}_T${state.T}_c${state.c0}${speedTag}`,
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
    goLive();                       // старт завжди повертає до поточного стану
    state.running = true; updateStatusPill();
    setParamsLocked(true);          // параметри заблоковано до «Скинути»
  });
  $('pauseBtn').addEventListener('click', () => { state.running = false; state.needsRedraw = true; updateStatusPill(); });
  $('resetBtn').addEventListener('click', () => { state.running = false; updateStatusPill(); setParamsLocked(false); rebuild(); });
  document.querySelectorAll('#backendToggle button').forEach(b => b.addEventListener('click', () => {
    document.querySelectorAll('#backendToggle button').forEach(x => x.classList.toggle('active', x === b));
    state.backend = b.dataset.backend; state.bench = null;
    state.running = false; updateStatusPill(); rebuild();
  }));
  $('csvBtn').addEventListener('click', exportCSV);
  // перемотка історії: доріжка в стилі моделей 2.x
  const track = $('scrubberTrack'), scrub = $('scrubber');
  const pauseForScrub = () => { if (state.running) { state.running = false; updateStatusPill(); } };
  let trackRect = null;
  function seekFromEvent(ev) {
    const r = trackRect || track.getBoundingClientRect();   // розміри фіксуємо на початку жесту
    const x = ((ev.touches ? ev.touches[0].clientX : ev.clientX) - r.left) / r.width;
    const n = state.frames.length;
    state.frameIdx = Math.max(0, Math.min(n - 1, Math.round(x * (n - 1))));
    state.live = state.frameIdx >= n - 1;
    updateFrameLabel(); state.needsRedraw = true; if (!state.running) redraw();
  }
  function startScrub(ev) {
    ev.preventDefault(); pauseForScrub(); trackRect = track.getBoundingClientRect(); scrub.classList.add('scrubbing'); seekFromEvent(ev);
    const move = e => seekFromEvent(e);
    const up = () => { trackRect = null; scrub.classList.remove('scrubbing'); window.removeEventListener('pointermove', move); window.removeEventListener('pointerup', up); };
    window.addEventListener('pointermove', move); window.addEventListener('pointerup', up);
  }
  track.addEventListener('pointerdown', startScrub);
  // запасний шлях для браузерів, що надсилають лише сенсорні події
  track.addEventListener('touchstart', ev => {
    if (trackRect) return;            // жест уже почався через pointerdown — не переміряємо доріжку
    ev.preventDefault(); pauseForScrub(); trackRect = track.getBoundingClientRect();
    scrub.classList.add('scrubbing'); seekFromEvent(ev);
  }, { passive: false });
  track.addEventListener('touchmove', ev => { ev.preventDefault(); seekFromEvent(ev); }, { passive: false });
  track.addEventListener('touchend', () => { trackRect = null; scrub.classList.remove('scrubbing'); });
  $('scrubberBackBtn').addEventListener('click', () => { goLive(); if (!state.running) redraw(); });
  modeDropdown = buildCustomDropdown({ options: MODE_OPTIONS, value: currentMode(), onChange: applyPreset });
  // Режим визначається самими T, c₀ і A_n, тож у «Посилання на цей дослід» він не потрапляє окремо
  delete modeDropdown.element._labGet; delete modeDropdown.element._labSet;
  $('modeMount').appendChild(modeDropdown.element);
  for (const [id, key] of [['viewToggle', 'view'], ['kinToggle', 'kinView']])
    document.querySelectorAll(`#${id} button`).forEach(b => b.addEventListener('click', () => {
      document.querySelectorAll(`#${id} button`).forEach(x => x.classList.toggle('active', x === b));
      state[key] = b.dataset.view; state.needsRedraw = true; if (!state.running) redraw();
    }));
  // клік по фазовій діаграмі вибирає стан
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
  for (const [b, c] of Object.entries(pngs)) $(b).addEventListener('click', () => download(window.labExportShot ? labExportShot($(c), redraw) : $(c).toDataURL(), `skmf_${c}.png`));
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
bindUI(); rebuild(); syncPresetHighlight(); setupDocsToc(); requestAnimationFrame(loop);
