'use strict';
/* =====================================================================
   Модель 11.1 — розпад і сегрегація в малій частинці бінарного сплаву A–B.
   Ґратка: 2D — трикутна (z = 6), 3D — проста кубічна (z = 6). Частинка — диск/куля радіуса R,
   усі вузли зайняті атомами A (0) або B (1); поза частинкою — вакуум (зв'язків немає).
   Енергія: E = Σ по парах сусідів усередині частинки e(s_i, s_j), e = {AA, BB, AB}.
   Обмін (Кавасакі): сусідня пара A–B (локальний, «дифузійний») або будь-які A і B у частинці
   (глобальний, лише для швидкого виходу на рівновагу); прийняття — Метрополіс min(1, e^(−ΔE/kT)).
   Обидві пропозиції симетричні → детальна рівновага; склад частинки зберігається.
   ===================================================================== */
class NanoAlloy {
  /* o: dim (2|3), R, C (частка B), T (kT в одиницях E), e: {AA, BB, AB}, seed */
  constructor(o) {
    this.dim = o.dim; this.R = o.R; this.rs = (o.seed >>> 0) || 1;
    const R = o.R, s3 = Math.sqrt(3) / 2;
    // вузли частинки
    const pos = [], key = new Map();
    if (o.dim === 2) {
      const H = Math.ceil(R / s3) + 2, W = Math.ceil(R) + 2;
      for (let y = -H; y <= H; y++) for (let x = -W - 1; x <= W + 1; x++) {
        const X = x + ((y & 1) ? 0.5 : 0), Y = y * s3;
        if (X * X + Y * Y <= R * R) { key.set(x + ',' + y, pos.length); pos.push([X, Y, 0, x, y, 0]); }
      }
    } else {
      const W = Math.ceil(R) + 1;
      for (let z = -W; z <= W; z++) for (let y = -W; y <= W; y++) for (let x = -W; x <= W; x++)
        if (x * x + y * y + z * z <= R * R) { key.set(x + ',' + y + ',' + z, pos.length); pos.push([x, y, z, x, y, z]); }
    }
    const N = pos.length; this.N = N; this.pos = pos;
    // сусіди (лише всередині частинки); −1 — вакуум
    this.nb = new Int32Array(6 * N).fill(-1); this.z = new Uint8Array(N);
    for (let i = 0; i < N; i++) {
      const [, , , x, y, z] = pos[i]; let d;
      if (o.dim === 2) { const odd = y & 1; d = odd ? [[1, 0], [-1, 0], [0, -1], [1, -1], [0, 1], [1, 1]] : [[1, 0], [-1, 0], [-1, -1], [0, -1], [-1, 1], [0, 1]]; }
      else d = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]];
      for (let k = 0; k < 6; k++) {
        const kk = o.dim === 2 ? (x + d[k][0]) + ',' + (y + d[k][1]) : (x + d[k][0]) + ',' + (y + d[k][1]) + ',' + (z + d[k][2]);
        const j = key.get(kk); if (j !== undefined) { this.nb[6 * i + k] = j; this.z[i]++; }
      }
    }
    // відстань від центру і «глибина» (кількість кроків до поверхні: поверхня — вузли з z < 6)
    this.r = new Float64Array(N); for (let i = 0; i < N; i++) this.r[i] = Math.hypot(pos[i][0], pos[i][1], pos[i][2]);
    this.depth = new Int32Array(N).fill(-1); let q = [];
    for (let i = 0; i < N; i++) if (this.z[i] < 6) { this.depth[i] = 0; q.push(i); }
    for (let d = 1; q.length; d++) { const nq = []; for (const i of q) for (let k = 0; k < 6; k++) { const j = this.nb[6 * i + k]; if (j >= 0 && this.depth[j] < 0) { this.depth[j] = d; nq.push(j); } } q = nq; }
    // склад: випадковий розподіл рівно round(C·N) атомів B
    this.occ = new Uint8Array(N); const nB = Math.round(o.C * N); this.nB = nB;
    const idx = [...Array(N).keys()];
    for (let k = 0; k < nB; k++) { const r = k + Math.floor(this.rnd() * (N - k)); [idx[k], idx[r]] = [idx[r], idx[k]]; this.occ[idx[k]] = 1; }
    // списки A і B для глобального обміну
    this.lst = [new Int32Array(N - nB), new Int32Array(nB)]; this.lp = new Int32Array(N); const c = [0, 0];
    for (let i = 0; i < N; i++) { const s = this.occ[i]; this.lp[i] = c[s]; this.lst[s][c[s]++] = i; }
    this.setE(o.e); this.setT(o.T);
    this.t = 0; this.acc = 0;
  }
  /* початковий стан «уже розпався»: усі атоми B — компактною групою біля точки на поверхні (для перевірки рівноваги з двох боків) */
  setClustered() {
    const R = this.R, d = i => Math.hypot(this.pos[i][0] - R, this.pos[i][1], this.pos[i][2]);
    const idx = [...Array(this.N).keys()].sort((a, b) => d(a) - d(b));
    this.occ.fill(0); for (let k = 0; k < this.nB; k++) this.occ[idx[k]] = 1;
    const c = [0, 0]; for (let i = 0; i < this.N; i++) { const s = this.occ[i]; this.lp[i] = c[s]; this.lst[s][c[s]++] = i; }
  }
  rnd() { let x = this.rs; x ^= x << 13; x >>>= 0; x ^= x >>> 17; x ^= x << 5; x >>>= 0; this.rs = x; return x / 4294967296; }
  setE(e) { this.e = e; this.E = [[e.AA, e.AB], [e.AB, e.BB]]; }
  setT(T) { this.T = T; }
  siteE(i, s) { let E = 0; const ee = this.E[s]; for (let k = 0; k < 6; k++) { const j = this.nb[6 * i + k]; if (j >= 0) E += ee[this.occ[j]]; } return E; }
  /* спроба обміну атомів у вузлах i (A або B) і j (протилежний сорт) */
  trySwap(i, j) {
    const si = this.occ[i], sj = this.occ[j];
    const before = this.siteE(i, si) + this.siteE(j, sj);
    this.occ[i] = sj; this.occ[j] = si;
    const after = this.siteE(i, sj) + this.siteE(j, si);
    const dE = after - before;
    if (dE > 0 && this.rnd() >= Math.exp(-dE / this.T)) { this.occ[i] = si; this.occ[j] = sj; return false; }
    // оновити списки
    const pi = this.lp[i], pj = this.lp[j]; this.lst[si][pi] = j; this.lp[j] = pi; this.lst[sj][pj] = i; this.lp[i] = pj;
    this.acc++; return true;
  }
  /* 1 МКК = N спроб. local: випадковий вузол і випадковий сусід; global: випадкові A і B */
  run(nAttempts, global) {
    const N = this.N, nb = this.nb;
    for (let a = 0; a < nAttempts; a++) {
      if (global) {
        if (!this.nB || this.nB === N) return;
        this.trySwap(this.lst[0][Math.floor(this.rnd() * (N - this.nB))], this.lst[1][Math.floor(this.rnd() * this.nB)]);
      } else {
        const i = Math.floor(this.rnd() * N), j = nb[6 * i + Math.floor(this.rnd() * 6)];
        if (j < 0 || this.occ[i] === this.occ[j]) continue;
        this.trySwap(i, j);
      }
    }
    this.t += nAttempts / N;
  }
  /* спостережувані:
     — поверхня: вузли з depth = 0; ядро: depth ≥ dCore;
     — преципітат (B-фаза): атоми B з ≥ 4 сусідами B, зв'язні між собою; найбільший такий кластер разом з атомами B,
       що його торкаються; «матриця» — вузли ядра, що не належать преципітату і не сусідять з ним */
  measure(dCore = 2, nbMin = 4) {
    const N = this.N, occ = this.occ, nb = this.nb;
    let sB = 0, sN = 0, cB = 0, cN = 0;
    for (let i = 0; i < N; i++) { if (this.depth[i] === 0) { sN++; sB += occ[i]; } else if (this.depth[i] >= dCore) { cN++; cB += occ[i]; } }
    // ядра B-фази
    const rich = new Uint8Array(N);
    for (let i = 0; i < N; i++) if (occ[i]) { let n = 0; for (let k = 0; k < 6; k++) { const j = nb[6 * i + k]; if (j >= 0 && occ[j]) n++; } if (n >= nbMin) rich[i] = 1; }
    const lab = new Int32Array(N).fill(-1); let best = -1, bestN = 0, nl = 0; const st = [];
    for (let s = 0; s < N; s++) {
      if (!rich[s] || lab[s] >= 0) continue;
      let n = 0; st.push(s); lab[s] = nl;
      while (st.length) { const i = st.pop(); n++; for (let k = 0; k < 6; k++) { const j = nb[6 * i + k]; if (j >= 0 && rich[j] && lab[j] < 0) { lab[j] = nl; st.push(j); } } }
      if (n > bestN) { bestN = n; best = nl; } nl++;
    }
    // преципітат = найбільший кластер + атоми B, що його торкаються; зона = преципітат + сусідні вузли
    const inP = new Uint8Array(N), zone = new Uint8Array(N); let nP = 0;
    if (best >= 0) {
      for (let i = 0; i < N; i++) if (lab[i] === best) { inP[i] = 1; }
      for (let i = 0; i < N; i++) if (inP[i] === 1) for (let k = 0; k < 6; k++) { const j = nb[6 * i + k]; if (j >= 0 && occ[j] && !inP[j]) inP[j] = 2; }
      for (let i = 0; i < N; i++) if (inP[i]) { nP++; zone[i] = 1; for (let k = 0; k < 6; k++) { const j = nb[6 * i + k]; if (j >= 0) zone[j] = 1; } }
    }
    let mB = 0, mN = 0;
    for (let i = 0; i < N; i++) if (this.depth[i] >= dCore && !zone[i]) { mN++; mB += occ[i]; }
    return { cSurf: sB / sN, cCore: cB / cN, nSurf: sN, nCore: cN, nP, fP: this.nB ? nP / this.nB : 0, cMat: (mN && nP >= 20) ? mB / mN : NaN, nMat: mN, inP };
  }
}
/* точна бінодаль: 2D трикутна ґратка (Поттс 1952); ґратковий газ → Ізінг з J = V/2, V = e_AB − (e_AA + e_BB)/2 */
function cBin2D(T, V) {
  const u = Math.exp(-2 * V / T);
  if (u >= 1 / 3) return 0.5;
  const x = 1 - 16 * u * u * u / ((1 + 3 * u) * Math.pow(1 - u, 3));
  return (1 - Math.pow(Math.max(0, x), 1 / 8)) / 2;
}
/* 3D проста кубічна: T_c з K_c = J/kT_c = 0.2216544, намагніченість — апроксимація Talapov, Blöte (1996), 0.0005 < t < 0.26 */
const KC_SC = 0.2216544;
function cBin3D(T, V) {
  const Tc = V / 2 / KC_SC, t = 1 - T / Tc;
  if (t <= 0) return 0.5;
  const m = (1.6919045 - 0.34357731 * Math.pow(t, 0.50842026) - 0.42572366 * t) * Math.pow(t, 0.32694109);
  return (1 - Math.min(1, m)) / 2;
}
function Tc2D(V) { return 2 * V / Math.log(3); }
function Tc3D(V) { return V / 2 / KC_SC; }
if (typeof module !== 'undefined') module.exports = { NanoAlloy, cBin2D, cBin3D, Tc2D, Tc3D };

'use strict';
/* Найбільший зв'язний кластер атомів B (сусідство по ґратці); повертає розмір і мітки вузлів найбільшого кластера */
function bigCluster(p, wantMask) {
  const N = p.N, occ = p.occ, nb = p.nb, lab = new Int32Array(N).fill(-1), st = [];
  let best = 0, bl = -1, nl = 0;
  for (let s = 0; s < N; s++) {
    if (!occ[s] || lab[s] >= 0) continue;
    let n = 0; st.push(s); lab[s] = nl;
    while (st.length) { const i = st.pop(); n++; for (let k = 0; k < 6; k++) { const j = nb[6 * i + k]; if (j >= 0 && occ[j] && lab[j] < 0) { lab[j] = nl; st.push(j); } } }
    if (n > best) { best = n; bl = nl; } nl++;
  }
  if (!wantMask) return { n: best };
  const mask = new Uint8Array(N); for (let i = 0; i < N; i++) if (lab[i] === bl) mask[i] = 1;
  return { n: best, mask };
}
/* Капілярна оцінка ΔG(n)/kT у дусі Shirinyan, Gusak (2004), ф. 4, для ґратки з парними енергіями:
   кластер з n атомів B (чиста B-фаза, компактний, лежить на поверхні частинки), решта N_B − n атомів B — ідеальний розчин у N − n вузлах.
   Енергія: кожен атом, що перейшов з розчину в кластер, дає −Z·V; межа кластера коштує V на зв'язок A–B, вільна поверхня B — V_s = (ε_AA − ε_BB)/2 на розірваний зв'язок.
   Форма — прямокутний брусок a×a×h гранню a×a на поверхні, оптимальний за Вульфом: площа·енергія = g·n^(2/3). Ентропія — ln C(N − n, N_B − n). */
function capG(o) {
  const { N, NB, T, V, Vs, Z } = o;
  // мінімум (V + Vs)·a² + 4V·a·h при a²h = n: h/a = (V + Vs)/(2V)
  const q = (V + Vs) / (2 * V), g = (V + Vs) * Math.pow(q, -2 / 3) + 4 * V * Math.pow(q, 1 / 3);
  const lg = capG._lg && capG._lg.length > N ? capG._lg : (capG._lg = (() => { const a = new Float64Array(N + 2); for (let i = 1; i < a.length; i++) a[i] = a[i - 1] + Math.log(i); return a; })());
  const lc = (a, b) => lg[a] - lg[b] - lg[a - b], s0 = lc(N, NB), out = new Float64Array(NB + 1);
  for (let n = 1; n <= NB; n++) out[n] = (-n * Z * V + g * Math.pow(n, 2 / 3)) / T - lc(N - n, NB - n) + s0;
  return { G: out, g };
}
/* температура розділення за критерієм Shirinyan–Gusak: другий мінімум ΔG(n) дорівнює нулю (бісекція за T) */
function capTsep(o) {
  const minG = T => { const G = capG(Object.assign({}, o, { T })).G; let m = Infinity; for (let n = 2; n <= o.NB; n++) if (G[n] < m) m = G[n]; return m; };
  let lo = 0.05 * o.V, hi = 6 * o.V; for (let it = 0; it < 50; it++) { const mid = (lo + hi) / 2; if (minG(mid) < 0) lo = mid; else hi = mid; }
  return (lo + hi) / 2;
}
if (typeof module !== 'undefined') module.exports = { bigCluster, capG, capTsep };

/* ============================================================
   Модель 11.2 · Два стани наночастинки і температурний гістерезис
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = { p: '#7c5fb8', th: '#1d8348', red: '#d9534f', b: '#c2410c', a: '#0066cc', dim: '#86868b' };
const RS = [8, 10, 12], CS = [0.02, 0.03, 0.04];
const TF = []; for (let k = 0; k <= 30; k++) TF.push(+(0.34 + 0.01 * k).toFixed(2));   // T/T_c
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];          // множник темпу показу
const SPEED_BASE = 200;                                // 1× = 200 МКК на кадр
function speedAmount() { return SPEEDS[state.speedIdx] * SPEED_BASE; }

const Z = 6, E = { AA: 0, BB: -2 / Z, AB: 1 / Z }, V = E.AB - (E.AA + E.BB) / 2, VS = (E.AA - E.BB) / 2, TC = Tc3D(V);
const RECENT = 1200, DT_A = 5, BURN = 500, X_LO = 0.2, X_HI = 0.4, X_MID = 0.3;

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


const PRESETS = {
  two: { R: 1, C: 1, T: 14, move: 'global', note: 'Куля R = 10a (4169 атомів, з них 125 атомів B), kT = 0.48·kT_c — біля температури, де однофазний і двофазний стани однаково ймовірні. Частинка раз у раз перескакує між «усе B розчинене» і «половина B у виділенні»: графік x(t) схожий на телеграфний сигнал, а гістограма має два горби. Це два мінімуми енергії Гіббса, розділені бар\'єром, — головна думка Ширинян і Гусака (2004).' },
  one: { R: 1, C: 1, T: 22, move: 'global', note: 'Та сама частинка при 0.56·T_c. Об\'ємний сплав такого складу при цій температурі вже розпався б (його межа розчинності проходить приблизно при 0.68·T_c), а частинка лишається однофазною: гістограма має один горб біля нуля.' },
  dec: { R: 1, C: 1, T: 6, move: 'global', note: 'Та сама частинка при 0.40·T_c: двофазний стан. У найбільшому кластері близько 80 % атомів B, матриця збіднена. Гістограма — один горб праворуч.' },
  kin: { R: 1, C: 1, T: 14, move: 'local', note: 'Ті самі R, C і T, що й у «Двох станах», але атоми міняються лише із сусідами (дифузія). Стани ті самі, а перескоки між ними значно рідші: час життя стану — порядку 10⁴ МКК проти сотень при обміні будь-яких атомів. Саме тому при зміні температури зі скінченною швидкістю виникає гістерезис (панель vii).' }
};
const PARAM_INFO = {
  R: { title: 'R', desc: 'Радіус кулі в сталих ґратки a (проста кубічна ґратка, Z = 6). Атомів: 2109, 4169, 7153.' },
  C: { title: 'C', desc: 'Частка атомів B. Сплав розбавлений: саме в розбавленому сплаві виділення мусить зібрати помітну частку всіх атомів B, і з\'являються два окремі стани.' },
  T: { title: 'T/T_c', desc: 'Температура у частках критичної температури об\'ємного сплаву, kT_c = V/(2·0.2216544) = 0.752E. Зміна T не скидає частинку.' },
  speed: { title: 'Швидкість часу', desc: '1× — 200 МКК на кадр. Крок Монте-Карло (МКК) — N спроб обміну, N — кількість атомів. Обмежено часом кадру ~30 мс.' },
  move: { title: 'Обмін атомів', desc: '«Будь-які A і B» — швидка рівновага (нефізична кінетика). «Сусідні» — обмін Кавасакі, модель дифузії. Рівноважний розподіл в обох випадках той самий; різниться лише час перескоку між станами.' }
};

const state = { Ridx: 1, Cidx: 1, Tidx: 14, move: 'global', speedIdx: 3, running: false, needs: true };
let sim = null, cur = null, rec = null, hist = null, tele = null, capCache = null;

/* межа розчинності об'єму: T, при якій c_bin(T) = C (бісекція; апроксимація Talapov–Blöte) */
function Tsolvus(C) { let lo = 0.2, hi = 1; for (let i = 0; i < 50; i++) { const mid = (lo + hi) / 2; if (cBin3D(mid * TC, V) < C) lo = mid; else hi = mid; } return (lo + hi) / 2; }

function rebuild() {
  sim = new NanoAlloy({ dim: 3, R: RS[state.Ridx], C: CS[state.Cidx], T: TF[state.Tidx] * TC, e: E, seed: 4000 + 10 * state.Ridx + state.Cidx });
  capCache = null; resetStats(); state.needs = true;
}
/* нова серія вимірювань (після зміни T або способу обміну): атоми лишаються, гістограма і лічильники — з нуля */
function resetStats() {
  sim.acc = 0; cur = bigCluster(sim, true);
  rec = { t: [sim.t], x: [cur.n / sim.nB], rt: [sim.t], rx: [cur.n / sim.nB] }; hist = new Float64Array(sim.nB + 1);
  tele = { t0: sim.t, st: -1, sw: 0, n: 0, n2: 0, tNext: sim.t + DT_A };
}
function sample() {
  const n = bigCluster(sim).n, x = n / sim.nB;
  rec.t.push(sim.t); rec.x.push(x); rec.rt.push(sim.t); rec.rx.push(x); if (rec.rt.length > RECENT) { rec.rt.shift(); rec.rx.shift(); }
  if (rec.t.length > 6000) { rec.t = rec.t.filter((_, i) => i % 2 === 0); rec.x = rec.x.filter((_, i) => i % 2 === 0); }
  if (sim.t - tele.t0 < BURN) return;
  hist[n]++;
  // стан із «защіпкою»: двофазний, коли x > 0.4, однофазний, коли x < 0.2 — щоб дрібні коливання біля межі не рахувалися як перемикання
  if (x < X_LO && tele.st !== 0) { if (tele.st === 1) tele.sw++; tele.st = 0; }
  if (x > X_HI && tele.st !== 1) { if (tele.st === 0) tele.sw++; tele.st = 1; }
  tele.n++; if (tele.st === 1) tele.n2++;
}

/* ---------- гістограма і ландшафт ---------- */
function binned() {
  const nB = sim.nB, w = Math.max(1, Math.round(nB / 40)), nb = Math.ceil((nB + 1) / w), P = new Float64Array(nb); let tot = 0;
  for (let n = 0; n <= nB; n++) { P[Math.floor(n / w)] += hist[n]; tot += hist[n]; }
  return { w, nb, P, tot, xs: Array.from({ length: nb }, (_, k) => (k + 0.5) * w) };
}
/* два горби: головний максимум і другий, відділений долиною; бар'єри — ln(P_горба/P_долини) */
function wells(B) {
  if (B.tot < 3000) return null;
  const s = Array.from(B.P, (v, k) => (v + (B.P[k - 1] ?? v) + (B.P[k + 1] ?? v)) / 3);
  let i1 = 0; for (let k = 1; k < B.nb; k++) if (s[k] > s[i1]) i1 = k;
  let best = null;
  for (let j = 0; j < B.nb; j++) {
    if (Math.abs(j - i1) < 4 || s[j] <= 0) continue;
    if ((s[j - 1] ?? 0) > s[j] || (s[j + 1] ?? 0) > s[j]) continue;
    let v = Infinity, iv = -1; for (let k = Math.min(i1, j) + 1; k < Math.max(i1, j); k++) if (s[k] < v) { v = s[k]; iv = k; }
    if (!(v > 0) || Math.log(s[j] / v) < 0.3) continue;
    if (!best || s[j] > s[best.j]) best = { j, iv, bLow: Math.log(s[j] / v), bHigh: Math.log(s[i1] / v) };
  }
  if (!best) return null;
  const lo = Math.min(i1, best.j), hi = Math.max(i1, best.j);
  return { n1: B.xs[lo], n2: B.xs[hi], nv: B.xs[best.iv], bLow: best.bLow, bHigh: best.bHigh };
}
function drawHist() {
  const B = binned(), W = wells(B), nB = sim.nB;
  {
    const P = beginPlot($('pGraph')), { ctx, dpr } = P, pm = Math.max(1e-9, ...B.P) / Math.max(1, B.tot);
    const A = axes(P, { xMin: 0, xMax: nB, yMin: 0, yMax: pm * 1.1, xLabel: '', yLabel: 'P(n)' });
    clip(P, A); ctx.fillStyle = COL.p; ctx.globalAlpha = 0.75;
    for (let k = 0; k < B.nb; k++) if (B.P[k]) { const x0 = A.X(k * B.w), x1 = A.X(Math.min(nB, (k + 1) * B.w)), y = A.Y(B.P[k] / B.tot); ctx.fillRect(x0 + 0.5, y, Math.max(1, x1 - x0 - 1), A.Y(0) - y); }
    ctx.globalAlpha = 1; ctx.restore();
    if (!B.tot) note(P, A, `Гістограма почне наповнюватися через ${BURN} МКК після старту (перші ${BURN} МКК — вихід на рівновагу).`);
  }
  {
    const P = beginPlot($('gGraph')), { ctx, dpr } = P, pm = Math.max(...B.P), xs = [], ys = [];
    for (let k = 0; k < B.nb; k++) if (B.P[k] > 0) { xs.push(B.xs[k]); ys.push(-Math.log(B.P[k] / pm)); }
    const A = axes(P, { xMin: 0, xMax: nB, yMin: 0, yMax: Math.max(4, Math.min(12, Math.max(0, ...ys) * 1.05)), xLabel: 'n — атомів B у найбільшому кластері', yLabel: '−ln[P/P_max], kT' });
    clip(P, A);
    line(ctx, xs, ys, A.X, A.Y, COL.p, 1.6 * dpr); for (let k = 0; k < xs.length; k++) dot(ctx, A.X(xs[k]), A.Y(ys[k]), 2.4 * dpr, COL.p);
    if (W) for (const n of [W.n1, W.n2]) vline(ctx, A, n, COL.th, [3 * dpr, 3 * dpr], 0.7);
    ctx.restore();
  }
  const ca = n => (sim.nB - n) / (sim.N - n), dx = W ? ca(W.n1) - ca(W.n2) : NaN;
  $('histCaption').innerHTML = `Угорі — частка часу, яку частинка провела з найбільшим кластером з n атомів B (${B.tot.toLocaleString('uk-UA')} вимірів через ${DT_A} МКК; після зміни T чи способу обміну — заново). Унизу — та сама гістограма як ландшафт: −ln P(n) — це вільна енергія частинки в одиницях kT як функція розміру найбільшого кластера (з точністю до сталої). Два мінімуми — це однофазний і двофазний стани з міркувань Ширинян і Гусака (2004, рис. 3), лише отримані прямим підрахунком, а не з моделі зародка. ${W ? `Зараз мінімуми при n ≈ ${f3(W.n1, 0)} і ${f3(W.n2, 0)} (зелений пунктир), бар'єр між ними ${f3(W.bLow, 1)} kT з боку мілкішого і ${f3(W.bHigh, 1)} kT з боку глибшого. Різниця складу матриці між двома станами, Δc<sub>α</sub> = (N<sub>B</sub> − n₁)/(N − n₁) − (N<sub>B</sub> − n₂)/(N − n₂): з ${f3(ca(W.n1), 4)} до ${f3(ca(W.n2), 4)}, тобто ${f3(dx, 4)} (середній склад частинки C = ${f3(sim.nB / sim.N, 4)}). Це аналог «критичного пересичення» зі статті: частинка не може перейти у двофазний стан потроху, виділення мусить одразу забрати помітну частку B.` : B.tot < 3000 ? 'Двох мінімумів шукаємо після 3000 вимірів.' : 'У накопиченій гістограмі другого мінімуму не виявлено.'} ${tele.sw < 10 ? `<b>Перескоків між станами за цю серію: ${tele.sw}</b> — цього замало, щоб вважати гістограму рівноважною: вона ще може залежати від початкового стану (перші ${BURN} МКК відкинуто, але при обміні сусідів час життя стану сягає 10⁴ МКК). Надійні ваги станів і бар'єри — після кількох десятків перескоків; найшвидше їх дає обмін будь-яких атомів.` : `Перескоків між станами за серію: ${tele.sw}, тож обидва стани відвідано багато разів.`} Бар'єр невисокий (кілька kT), як і передбачали автори («this barrier… may not be high (less than 50kT)»), тому окрема частинка самочинно перескакує між станами. Координата n — не єдина можлива; висота бар'єра залежить від її вибору.`;
  return W;
}

/* ---------- капілярна оцінка ---------- */
function capData() {
  if (capCache) return capCache;
  const o = { N: sim.N, NB: sim.nB, V, Vs: VS, Z };
  return (capCache = { o, Ts: capTsep(o), Tinf: Tsolvus(sim.nB / sim.N) });
}
function drawCap() {
  const cd = capData(), nB = sim.nB, P = beginPlot($('capGraph')), { ctx, dpr } = P;
  const A = axes(P, { xMin: 0, xMax: nB, yMin: -12, yMax: 22, xLabel: 'n — атомів B у виділенні', yLabel: 'ΔG(n)/kT' });
  clip(P, A); hline(ctx, A, 0, COL.dim, [], 0.5);
  const xs = Array.from({ length: nB + 1 }, (_, n) => n), curve = (T, c, w, dash) => { const G = capG(Object.assign({}, cd.o, { T })).G; line(ctx, xs, Array.from(G), A.X, A.Y, c, w * dpr, dash); };
  curve(cd.Ts * 1.08, COL.b, 1.4); curve(cd.Ts, COL.p, 1.8); curve(cd.Ts * 0.92, COL.a, 1.4);
  // чи має крива на 8 % вище T_розд другий (локальний) мінімум
  const Gh = capG(Object.assign({}, cd.o, { T: cd.Ts * 1.08 })).G; let hasMin = false; for (let n = 3; n < nB; n++) if (Gh[n] < Gh[n - 1] && Gh[n] <= Gh[n + 1]) hasMin = true;
  curve(TF[state.Tidx] * TC, '#1d1d1f', 1.4, [5 * dpr, 4 * dpr]);
  ctx.restore();
  const q = (V + VS) / (2 * V), g = capG(Object.assign({}, cd.o, { T: 1 })).g;
  $('capCaption').innerHTML = `Та сама побудова, що у Ширинян і Гусака (2004, ф. 4), але для ґратки з парними енергіями і без жодного підгінного параметра: ΔG(n) = −n·Z·V + g·n<sup>2/3</sup> − kT·ln[C(N − n, N<sub>B</sub> − n)/C(N, N<sub>B</sub>)]. Перший доданок — виграш від переходу n атомів B з розчину в чисту B-фазу; другий — межа компактного виділення, що лежить на поверхні частинки (брусок оптимальної форми, g = ${f3(g, 2)}E); третій — втрата ентропії розчину, з якого забрано n атомів: це і є збіднення. Фіолетова — температура розділення за критерієм статті (другий мінімум ΔG = 0): <b>${f3(cd.Ts / TC, 3)}·T<sub>c</sub></b>; теракотова — на 8 % вище (${hasMin ? 'другий мінімум є, але лежить вище нуля: двофазний стан метастабільний, вигідніший однофазний' : 'другого мінімуму немає: двофазного стану не існує'}), синя — на 8 % нижче (другий мінімум нижче нуля: вигідний двофазний стан, однофазний метастабільний), чорний пунктир — поточна T. Оцінка не враховує ентропії межі виділення і кластерів у розчині, тому завищує температуру розділення приблизно на 10 % і бар'єр у кілька разів (у Монте-Карло для R = 10a, C = 0.03 перехід при ≈ 0.49·T<sub>c</sub>, бар'єр 1–2 kT). Якісно ж картина та сама: два мінімуми, і температура розділення частинки значно нижча за об'ємну (≈ ${f3(cd.Tinf, 2)}·T<sub>c</sub> для цього складу).`;
}

/* ---------- частинка ---------- */
const C_A = [214, 220, 232], C_B = [232, 150, 72], C_P = [150, 52, 30];
const rgb = c => `rgb(${c.join(',')})`;

/* ---------- справжній 3D-вид: атоми B у кулі, обертання мишею або пальцем ---------- */
const view3 = { mode: '3d', yaw: 0.7, pitch: 0.38, auto: true, drag: null };
function draw3D(cv, sim, inCluster) {
  const dpr = window.devicePixelRatio || 1, W = Math.round(cv.offsetWidth * dpr) || 600, H = Math.round(W * 0.66);
  cv.style.aspectRatio = `${W} / ${H}`; if (cv.width !== W || cv.height !== H) { cv.width = W; cv.height = H; }
  const ctx = cv.getContext('2d'), bg = cssv('--surface') || '#f5f5f7'; ctx.fillStyle = bg; ctx.fillRect(0, 0, W, H);
  const R = sim.R, s = Math.min(W, H) / (2 * R + 3), cx = W / 2, cy = H / 2, D = 7 * R;
  const cyw = Math.cos(view3.yaw), syw = Math.sin(view3.yaw), cp = Math.cos(view3.pitch), sp = Math.sin(view3.pitch);
  // поворот довкола вертикальної осі z, потім нахил; глядач дивиться вздовж +depth; слабка перспектива
  const proj = (x, y, z) => { const x1 = x * cyw - y * syw, y1 = x * syw + y * cyw, dep = y1 * cp + z * sp, up = -y1 * sp + z * cp, f = D / (D + dep); return [cx + x1 * s * f, cy - up * s * f, dep, f]; };
  // куля: напівпрозорий диск і три великі кола — щоб було видно обертання
  const g = ctx.createRadialGradient(cx - R * s * 0.35, cy - R * s * 0.4, R * s * 0.1, cx, cy, R * s * 1.05);
  g.addColorStop(0, 'rgba(226,231,241,0.75)'); g.addColorStop(1, 'rgba(196,204,220,0.55)');
  ctx.fillStyle = g; ctx.beginPath(); ctx.arc(cx, cy, (R + 0.5) * s, 0, 2 * Math.PI); ctx.fill();
  const ring = (fn, front) => { ctx.beginPath(); let pen = false; for (let k = 0; k <= 96; k++) { const a = 2 * Math.PI * k / 96, q = fn(a), p = proj(q[0], q[1], q[2]); if ((p[2] <= 0) !== front) { pen = false; continue; } if (pen) ctx.lineTo(p[0], p[1]); else { ctx.moveTo(p[0], p[1]); pen = true; } } ctx.stroke(); };
  const Rr = R + 0.5, rings = [a => [Rr * Math.cos(a), Rr * Math.sin(a), 0], a => [Rr * Math.cos(a), 0, Rr * Math.sin(a)], a => [0, Rr * Math.cos(a), Rr * Math.sin(a)]];
  ctx.lineWidth = 1 * dpr; ctx.strokeStyle = 'rgba(120,130,150,0.22)'; for (const r of rings) ring(r, false);
  // атоми B, від далеких до близьких
  const pts = [], occ = sim.occ, pos = sim.pos;
  for (let i = 0; i < sim.N; i++) if (occ[i]) { const q = pos[i], p = proj(q[0], q[1], q[2]); pts.push([p[2], p[0], p[1], p[3], inCluster[i] ? 1 : 0]); }
  pts.sort((a, b) => b[0] - a[0]);
  const bgc = [226, 230, 238], mix = (c, t) => `rgb(${c.map((v, j) => Math.round(v + (bgc[j] - v) * t)).join(',')})`;
  for (const p of pts) {
    const fog = 0.45 * (p[0] + R) / (2 * R), c = p[4] ? C_P : C_B, r = 0.46 * s * p[3];
    ctx.fillStyle = mix(c, fog); ctx.beginPath(); ctx.arc(p[1], p[2], r, 0, 2 * Math.PI); ctx.fill();
    ctx.fillStyle = `rgba(255,255,255,${0.32 * (1 - fog)})`; ctx.beginPath(); ctx.arc(p[1] - r * 0.3, p[2] - r * 0.32, r * 0.36, 0, 2 * Math.PI); ctx.fill();
  }
  ctx.strokeStyle = 'rgba(90,100,125,0.38)'; for (const r of rings) ring(r, true);
  ctx.strokeStyle = 'rgba(90,100,125,0.5)'; ctx.lineWidth = 1.2 * dpr; ctx.beginPath(); ctx.arc(cx, cy, (R + 0.5) * s, 0, 2 * Math.PI); ctx.stroke();
  return pts.length;
}
function setup3D(redraw) {
  const cv = $('microCanvas'); cv.style.touchAction = 'none'; cv.style.cursor = 'grab';
  cv.addEventListener('pointerdown', e => { if (!is3D()) return; view3.drag = { x: e.clientX, y: e.clientY }; cv.setPointerCapture(e.pointerId); cv.style.cursor = 'grabbing'; });
  cv.addEventListener('pointermove', e => { if (!view3.drag) return; view3.yaw += (e.clientX - view3.drag.x) * 0.01; view3.pitch = Math.max(-1.5, Math.min(1.5, view3.pitch + (e.clientY - view3.drag.y) * 0.01)); view3.drag = { x: e.clientX, y: e.clientY }; redraw(); });
  const end = () => { view3.drag = null; cv.style.cursor = 'grab'; };
  cv.addEventListener('pointerup', end); cv.addEventListener('pointercancel', end);
  document.querySelectorAll('#viewToggle button').forEach(b => b.addEventListener('click', () => {
    if (b.dataset.view === 'rot') view3.auto = !view3.auto; else view3.mode = b.dataset.view;
    sync3D(); redraw();
  }));
  sync3D();
}
function sync3D() { document.querySelectorAll('#viewToggle button').forEach(b => b.classList.toggle('active', b.dataset.view === 'rot' ? view3.auto && view3.mode === '3d' : b.dataset.view === view3.mode)); }
/* повільне обертання: перемальовується лише панель частинки */
function spin3D(redraw) { if (is3D() && view3.auto && !view3.drag) { view3.yaw += 0.004; redraw(); } }
const is3D = () => view3.mode === '3d';
function drawMicro() {
  const cv = $('microCanvas'), dpr = window.devicePixelRatio || 1, W = Math.round(cv.offsetWidth * dpr) || 600;
  const R = sim.R, occ = sim.occ, mask = cur.mask;
  if (is3D()) {
    draw3D(cv, sim, mask);
    $('microSub').textContent = `· куля R = ${R}a, ${sim.nB} атомів B`;
    $('legend').innerHTML = `<span><i style="background:${rgb(C_B)}"></i>B поза найбільшим кластером</span><span><i style="background:${rgb(C_P)}"></i>B у найбільшому кластері</span><span>атоми A не показано; далекі атоми блідіші</span>`;
    $('microCaption').innerHTML = `Тривимірний вид: усі ${sim.nB} атомів B у кулі (атоми A сховано, інакше нічого не видно). Тягніть мишею або пальцем, щоб обертати; «⟳» вмикає й вимикає повільне обертання, «Переріз» показує центральний шар і проєкцію. Частинка та сама, що в моделі 11.1: проста кубічна ґратка, усі вузли зайняті, енергії Z·ε<sub>AA</sub> = 0, Z·ε<sub>BB</sub> = −2E, Z·ε<sub>AB</sub> = +1E. Параметр порядку — <b>n</b>, кількість атомів B у найбільшому зв'язному кластері (сусіди по ґратці), і x = n/N<sub>B</sub>. Обертаючи кулю, можна побачити, де лежить виділення відносно поверхні.`;
    return;
  }
  const n = 2 * Math.ceil(R) + 3, gap = Math.round(W * 0.04), s = (W - gap) / (2 * n), H = Math.round(n * s);
  cv.style.aspectRatio = `${W} / ${H}`; if (cv.width !== W || cv.height !== H) { cv.width = W; cv.height = H; }
  const ctx = cv.getContext('2d'); ctx.fillStyle = cssv('--surface') || '#f5f5f7'; ctx.fillRect(0, 0, W, H);
  const h = Math.floor(n / 2), colB = new Float64Array(n * n), colN = new Float64Array(n * n);
  for (let i = 0; i < sim.N; i++) {
    const q = sim.pos[i], X = q[0] + h, Y = h - q[1];
    if (q[2] === 0) { ctx.fillStyle = rgb(occ[i] ? (mask[i] ? C_P : C_B) : C_A); ctx.fillRect(X * s + 0.5, Y * s + 0.5, s - 1, s - 1); }
    colB[Y * n + X] += occ[i]; colN[Y * n + X]++;
  }
  const x0 = n * s + gap;
  for (let k = 0; k < n * n; k++) if (colN[k]) {
    const f = colB[k] / colN[k], c = C_A.map((v, j) => Math.round(v + (C_P[j] - v) * Math.min(1, f * 2.5)));
    ctx.fillStyle = rgb(c); ctx.fillRect(x0 + (k % n) * s + 0.5, Math.floor(k / n) * s + 0.5, s - 1, s - 1);
  }
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${10 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
  ctx.fillText('переріз z = 0', 4 * dpr, 4 * dpr); ctx.fillText('проєкція: частка B уздовж z', x0 + 4 * dpr, 4 * dpr);
  $('microSub').textContent = `· куля R = ${R}a, ${sim.N} атомів, з них ${sim.nB} — B`;
  $('legend').innerHTML = `<span><i style="background:${rgb(C_A)}"></i>A</span><span><i style="background:${rgb(C_B)}"></i>B поза найбільшим кластером</span><span><i style="background:${rgb(C_P)}"></i>B у найбільшому кластері</span><span>проєкція: від світлого (немає B) до темного (≥ 40 % B у стовпчику)</span>`;
  $('microCaption').innerHTML = `Та сама частинка, що в моделі 11.1: проста кубічна ґратка, усі вузли зайняті, енергії Z·ε<sub>AA</sub> = 0, Z·ε<sub>BB</sub> = −2E, Z·ε<sub>AB</sub> = +1E. Сплав розбавлений, тож у перерізі видно лише кілька атомів B; виділення краще видно на проєкції. Параметр порядку — <b>n</b>, кількість атомів B у найбільшому зв'язному кластері (сусіди по ґратці), і x = n/N<sub>B</sub>.`;
}

/* ---------- x(t) ---------- */
function drawX() {
  // обмін будь-яких атомів: перескоки часті, показуємо останні 6000 МКК без проріджування; дифузія: перескоки рідкі, показуємо весь запис
  const recent = state.move === 'global', ts = recent ? rec.rt : rec.t, xs = recent ? rec.rx : rec.x;
  const P = beginPlot($('xGraph')), { ctx, dpr } = P, t0 = ts[0], tEnd = Math.max(ts[ts.length - 1], t0 + 1);
  const A = axes(P, { xMin: t0, xMax: tEnd, yMin: 0, yMax: 1, xLabel: 't, МКК', yLabel: 'x = n / N_B' });
  clip(P, A);
  hline(ctx, A, X_LO, COL.dim, [2 * dpr, 3 * dpr], 0.6); hline(ctx, A, X_HI, COL.dim, [2 * dpr, 3 * dpr], 0.6);
  line(ctx, ts, xs, A.X, A.Y, COL.p, 1.2 * dpr);
  ctx.restore();
  $('tCaption').innerHTML = `Фіолетова лінія — частка атомів B у найбільшому кластері${recent ? ` (останні ${RECENT * DT_A} МКК)` : ' (увесь запис серії)'}. Сірий пунктир — пороги, за якими рахуємо стан: двофазний, коли x піднявся вище ${X_HI}, однофазний, коли впав нижче ${X_LO} (між порогами стан не змінюється). Біля температури рівноваги станів лінія стрибає між двома рівнями — частинка бістабільна. Запис починається заново після зміни температури чи способу обміну.`;
}

/* ---------- температурний цикл ---------- */
const CYC_T = []; for (let f = 0.64; f > 0.339; f -= 0.02) CYC_T.push(+f.toFixed(2));
const CYC = { eq: { tau: 1000, glob: true, M: 4, col: COL.th, name: 'рівновага' }, 500: { tau: 500, glob: false, M: 8, col: COL.b, name: '500 МКК на крок' }, 2000: { tau: 2000, glob: false, M: 8, col: COL.p, name: '2000 МКК на крок' }, 8000: { tau: 8000, glob: false, M: 8, col: COL.a, name: '8000 МКК на крок' } };
let cyc = { runs: [], job: null, key: null, paused: false, R: null, C: null };
function* cycleJob(key) {
  const c = CYC[key], R = RS[state.Ridx], C = CS[state.Cidx], ps = [];
  // кожен запуск — окремий запис; повтор того самого режиму бере інші випадкові числа (перший запуск — ті самі зерна, що в перевірці)
  const nrep = cyc.runs.filter(r => r.key === key).length, res = { key, rep: nrep, cool: [], heat: [], done: false, nB: 0, N: 0 };
  cyc.runs.push(res);
  const chunked = function* (p, mcs, glob) { let left = Math.round(mcs * p.N); while (left > 0) { const k = Math.min(left, 20000); p.run(k, glob); left -= k; yield; } };
  for (let m = 0; m < c.M; m++) { const p = new NanoAlloy({ dim: 3, R, C, T: CYC_T[0] * TC, e: E, seed: 100 + m + (c.glob ? 50 : 0) + c.tau + 1000 * nrep }); yield* chunked(p, 2000, true); ps.push(p); }
  res.nB = ps[0].nB; res.N = ps[0].N;
  const stepT = function* (f) {
    const xp = [];   // середнє кожної частинки окремо — для похибки
    for (const p of ps) { let s = 0; p.setT(f * TC); for (let j = 0; j < 10; j++) { yield* chunked(p, c.tau / 10, c.glob); if (j >= 5) s += bigCluster(p).n / p.nB; } xp.push(s / 5); }
    return { x: xp.reduce((a, b) => a + b, 0) / xp.length, xp };
  };
  for (const f of CYC_T) { cyc.at = `охолодження, ${f}·T_c`; res.cool.push(Object.assign({ T: f }, yield* stepT(f))); }
  res.heat.push(res.cool[res.cool.length - 1]);
  for (const f of [...CYC_T].reverse().slice(1)) { cyc.at = `нагрівання, ${f}·T_c`; res.heat.push(Object.assign({ T: f }, yield* stepT(f))); }
  res.done = true;
}
function startCycle(key) {
  if (cyc.job) return;
  if (cyc.R !== state.Ridx || cyc.C !== state.Cidx) { cyc.runs = []; cyc.R = state.Ridx; cyc.C = state.Cidx; }
  cyc.key = key; cyc.job = cycleJob(key); cyc.paused = false; state.needs = true;
}
function cycStep(ms) { const t0 = performance.now(); while (cyc.job && performance.now() - t0 < ms) { if (cyc.job.next().done) { cyc.job = null; state.needs = true; } } }
function cancelCycle() { if (cyc.job) { cyc.runs.pop(); cyc.job = null; } cyc.paused = false; }
/* температура, при якій гілка перетинає x = 0.3 (лінійна інтерполяція) */
function crossT(pts) { for (let k = 1; k < pts.length; k++) { const a = pts[k - 1], b = pts[k]; if ((a.x - X_MID) * (b.x - X_MID) <= 0 && a.x !== b.x) return a.T + (X_MID - a.x) * (b.T - a.T) / (b.x - a.x); } return NaN; }
/* температури перетину і ширина петлі з похибкою: складаний ніж (jackknife) за частинками —
   криву усереднюємо без однієї частинки, шукаємо перетин, і так для кожної */
function loopStat(r) {
  const M = r.cool[0].xp.length, tc = crossT(r.cool), th = crossT(r.heat);
  const without = (pts, k) => pts.map(v => ({ T: v.T, x: (v.x * M - v.xp[k]) / (M - 1) }));
  const jc = [], jh = [], jw = [];
  for (let k = 0; k < M; k++) { const a = crossT(without(r.cool, k)), b = crossT(without(r.heat, k)); jc.push(a); jh.push(b); jw.push(b - a); }
  const se = a => { if (a.some(v => !Number.isFinite(v))) return NaN; const mu = a.reduce((p, q) => p + q, 0) / M; return Math.sqrt((M - 1) / M * a.reduce((p, q) => p + (q - mu) ** 2, 0)); };
  return { tc, th, w: th - tc, seC: se(jc), seH: se(jh), seW: se(jw) };
}
const pm = (v, e, d = 3) => Number.isFinite(v) ? f3(Math.abs(v) < 5e-4 ? 0 : v, d) + (Number.isFinite(e) ? ' ± ' + f3(e, d) : '') : '—';
const KEY_ORDER = ['eq', '500', '2000', '8000'];
const runsSorted = () => [...cyc.runs].sort((a, b) => KEY_ORDER.indexOf(a.key) - KEY_ORDER.indexOf(b.key) || a.rep - b.rep);
const runName = r => CYC[r.key].name + (cyc.runs.filter(q => q.key === r.key).length > 1 ? ` · №${r.rep + 1}` : '');
function drawCyc() {
  const P = beginPlot($('cycGraph')), { ctx, dpr } = P;
  const A = axes(P, { xMin: 0.33, xMax: 0.65, yMin: 0, yMax: 1, xLabel: 'T/T_c', yLabel: '⟨x⟩ — середня частка B у найбільшому кластері' });
  clip(P, A); hline(ctx, A, X_MID, COL.dim, [2 * dpr, 3 * dpr], 0.5);
  const keys = runsSorted();
  for (const r of keys) {
    const c = CYC[r.key].col;
    line(ctx, r.cool.map(v => v.T), r.cool.map(v => v.x), A.X, A.Y, c, 1.6 * dpr);
    ctx.strokeStyle = c; ctx.lineWidth = 1 * dpr;
    for (const v of [...r.cool, ...r.heat.slice(1)]) if (v.xp) { const M = v.xp.length, se = Math.sqrt(v.xp.reduce((p, q) => p + (q - v.x) ** 2, 0) / (M - 1) / M); ctx.beginPath(); ctx.moveTo(A.X(v.T), A.Y(v.x - se)); ctx.lineTo(A.X(v.T), A.Y(v.x + se)); ctx.stroke(); }
    for (const v of r.cool) dot(ctx, A.X(v.T), A.Y(v.x), 3.2 * dpr, c);
    line(ctx, r.heat.map(v => v.T), r.heat.map(v => v.x), A.X, A.Y, c, 1.4 * dpr, [5 * dpr, 4 * dpr]);
    for (const v of r.heat.slice(1)) dot(ctx, A.X(v.T), A.Y(v.x), 3.4 * dpr, '#fff', c, 1.4 * dpr);
  }
  ctx.restore();
  ctx.font = `${10.5 * dpr}px Inter,sans-serif`; ctx.textAlign = 'right'; ctx.textBaseline = 'top';
  KEY_ORDER.filter(k => keys.some(r => r.key === k)).forEach((k, j) => { const n = keys.filter(r => r.key === k).length; ctx.fillStyle = CYC[k].col; ctx.fillText(CYC[k].name + (n > 1 ? ` × ${n}` : ''), A.W - A.pR - 6 * dpr, A.pT + (6 + 14 * j) * dpr); });
  if (!keys.length) note(P, A, 'Спершу виміряйте «Рівновагу» (обмін будь-яких атомів, близько хвилини), потім цикли з дифузійним обміном: 500 МКК на крок — чверть хвилини, 2000 — близько хвилини, 8000 — близько трьох хвилин. Беруться поточні R і C.');
  $('cycInfo').textContent = cyc.job ? `${cyc.paused ? 'пауза · ' : ''}${CYC[cyc.key].name}: ${cyc.at || 'підготовка'}` : keys.length ? `R = ${RS[cyc.R]}a, C = ${CS[cyc.C]}` : '';
  for (const [id, k] of [['cycEq', 'eq'], ['cyc500', '500'], ['cyc2000', '2000'], ['cyc8000', '8000']]) $(id).disabled = !!cyc.job;
  $('cycClear').disabled = !cyc.job && !keys.length;
  $('cycCaption').innerHTML = `Ансамбль незалежних частинок (4 для рівноваги, 8 для циклів) охолоджують від ${CYC_T[0]} до ${CYC_T[CYC_T.length - 1]}·T<sub>c</sub> кроками 0.02 і так само нагрівають; на кожній температурі — задана кількість МКК, ⟨x⟩ усереднено за другою половиною кроку і за частинками; вертикальні риски — похибка середнього за розкидом частинок. Повторний запуск того самого режиму бере інші випадкові числа і додається окремою кривою та окремим рядком таблиці. Суцільні лінії з повними точками — охолодження, пунктир з порожніми — нагрівання. Зелені криві — обмін будь-яких атомів: охолодження і нагрівання збігаються, це рівноважна крива. Теракотова, фіолетова і синя — дифузійний обмін сусідів при дедалі повільнішій зміні температури: при охолодженні частинки «запізнюються» розпастися, при нагріванні — розчинитися, і виходить петля гістерезису. Що повільніше змінюється температура, то вужча петля — як і сказано в статті: такий гістерезис зникає при нескінченно повільному процесі, на відміну від стрибка складу матриці (панель v), який є рівноважною властивістю. Частина запізнення при охолодженні — не лише бар'єр зародження, а й повільне злиття кількох дрібних виділень в одне.`;
}
function drawCycTable() {
  const keys = runsSorted().filter(r => r.done);
  if (!keys.length) return;
  const stats = keys.map(r => ({ r, q: loopStat(r) }));
  let rows = stats.map(({ r, q }) => `<tr><td style="color:${CYC[r.key].col}">${runName(r)}</td><td>${pm(q.tc, q.seC)}</td><td>${pm(q.th, q.seH)}</td><td>${pm(q.w, q.seW)}</td></tr>`).join('');
  // для режимів з кількома запусками — середнє і похибка середнього за запусками (незалежна оцінка)
  const ms = a => { const n = a.length, mu = a.reduce((p, q) => p + q, 0) / n; return [mu, Math.sqrt(a.reduce((p, q) => p + (q - mu) ** 2, 0) / (n - 1) / n)]; };
  for (const k of KEY_ORDER) {
    const g = stats.filter(v => v.r.key === k && Number.isFinite(v.q.w)); if (g.length < 2) continue;
    const c = ms(g.map(v => v.q.tc)), h = ms(g.map(v => v.q.th)), w = ms(g.map(v => v.q.w));
    rows += `<tr style="font-weight:600"><td style="color:${CYC[k].col}">${CYC[k].name} · середнє за ${g.length}</td><td>${pm(c[0], c[1])}</td><td>${pm(h[0], h[1])}</td><td>${pm(w[0], w[1])}</td></tr>`;
  }
  const cd = capData();
  $('cycTable').innerHTML = `<table style="width:100%;border-collapse:collapse;font-size:12px;"><tr style="text-align:left;color:var(--text-mute)"><th>режим</th><th>T/T<sub>c</sub>, охолодження</th><th>T/T<sub>c</sub>, нагрівання</th><th>ширина петлі</th></tr>${rows}</table><p style="margin-top:8px">R = ${RS[cyc.R]}a, C = ${CS[cyc.C]}. Температури — там, де гілка перетинає ⟨x⟩ = ${X_MID} (лінійна інтерполяція між кроками 0.02). Похибка — складаний ніж за частинками ансамблю: вона показує розкид між частинками, але не похибку інтерполяції, тож петлю, вужчу за крок 0.02, не слід вважати виміряною точно. Якщо той самий режим запущено кілька разів, жирний рядок дає середнє за запусками і похибку середнього за їхнім розкидом — незалежну оцінку. Для порівняння: капілярна оцінка температури розділення ${f3(capTsep({ N: keys[0].N, NB: keys[0].nB, V, Vs: VS, Z }) / TC, 3)}·T<sub>c</sub>, межа розчинності об'ємного сплаву такого складу ≈ ${f3(Tsolvus(CS[cyc.C]), 2)}·T<sub>c</sub> (апроксимація Talapov–Blöte поза перевіреною областю, орієнтовно). Повні криві — у CSV.</p>`;
}

/* ---------- спостереження ---------- */
function updateStats(W) {
  const x = cur.n / sim.nB, life = tele.sw ? (sim.t - tele.t0 - BURN) / tele.sw : NaN, cd = capData();
  $('st_t').textContent = Math.round(sim.t).toLocaleString('uk-UA');
  $('st_x').textContent = `${f3(x, 2)} · ${tele.st === 1 ? 'двофазний' : tele.st === 0 ? 'однофазний' : '—'}`;
  $('st_p2').textContent = tele.n ? f3(tele.n2 / tele.n, 2) : '—';
  $('st_sw').textContent = `${tele.sw} · ${Number.isFinite(life) ? Math.round(life).toLocaleString('uk-UA') : '—'}`;
  $('st_mat').textContent = `${f3((sim.nB - cur.n) / (sim.N - cur.n), 4)} · ${f3(sim.nB / sim.N, 4)}`;
  $('st_N').textContent = `${sim.N} · ${sim.nB}`;
  $('st_Ts').textContent = `${f3(cd.Ts / TC, 3)} · ≈${f3(cd.Tinf, 2)}`;
  $('st_bar').textContent = W ? `${f3(W.bLow, 1)} / ${f3(W.bHigh, 1)} kT` : '—';
  $('st_extra').innerHTML = `Енергії: Z·ε<sub>AA</sub> = 0, Z·ε<sub>BB</sub> = −2E, Z·ε<sub>AB</sub> = +1E; V = E/3, kT<sub>c</sub> = ${f3(TC, 3)}E, зараз kT = ${f3(TF[state.Tidx] * TC, 3)}E. «Склад матриці» — частка B серед вузлів поза найбільшим кластером, (N<sub>B</sub> − n)/(N − n). «T<sub>розд</sub>: оцінка» — капілярна оцінка (панель vi), «об'єм» — температура, при якій об'ємний сплав цього складу перетинає бінодаль (апроксимація Talapov–Blöte, тут поза перевіреною областю — орієнтовно). Лічильники і гістограма рахуються через ${BURN} МКК після початку серії.`;
  $('progressLine').innerHTML = `t = ${Math.round(sim.t).toLocaleString('uk-UA')} МКК · обмін: ${state.move === 'global' ? 'будь-які A і B' : 'сусідні (Кавасакі)'} · прийнято ${sim.t > rec.t[0] ? f3(100 * sim.acc / ((sim.t - tele.t0) * sim.N), 1) + ' %' : '—'}`;
}

/* ---------- службове ---------- */
function updatePill() { const p = $('statusPill'); p.classList.toggle('ready', state.running); $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE'; }
const CAP_IDS = ['tCaption', 'histCaption', 'capCaption', 'cycCaption'];
const CW = '[а-яіїєґ]*';
const CAP_RULES = [
  [new RegExp(`(?<![а-яіїєґ])[Фф]іолетов${CW}`, 'g'), COL.p],
  [new RegExp(`(?<![а-яіїєґ])[Тт]еракотов${CW}`, 'g'), COL.b],
  [new RegExp(`(?<![а-яіїєґ])[Зз]елен${CW}`, 'g'), COL.th],
  [new RegExp(`(?<![а-яіїєґ])[Сс]ин${CW}`, 'g'), COL.a],
  [new RegExp(`(?<![а-яіїєґ])[Сс]ір${CW}`, 'g'), '#5f5f66']
];
const CAP_NOUN = ' (?:пунктир|точки|крива|криві|лінії|лінія)';
function colorizeText(txt) { for (const [re, col] of CAP_RULES) txt = txt.replace(new RegExp(re.source + `(${CAP_NOUN})?`, 'g'), m => `<span class="cw" style="color:${col}">${m}</span>`); return txt; }
function colorizeCaps() { for (const id of CAP_IDS) { const el = $(id); if (!el || el.innerHTML === el._done) continue; el.innerHTML = el.innerHTML.replace(/(<[^>]+>)|([^<]+)/g, (m, tag, txt) => tag ? tag : colorizeText(txt)); el._done = el.innerHTML; } }
function redrawAll() { drawMicro(); drawX(); const W = drawHist(); drawCap(); drawCyc(); drawCycTable(); updateStats(W); colorizeCaps(); }

function syncControls() {
  $('R_slider').value = state.Ridx; $('R_val').textContent = RS[state.Ridx] + 'a';
  $('C_slider').value = state.Cidx; $('C_val').textContent = f3(CS[state.Cidx], 2);
  $('T_slider').value = state.Tidx; $('T_val').textContent = `${f3(TF[state.Tidx], 2)} · kT = ${f3(TF[state.Tidx] * TC, 3)}E`;
  $('speed_slider').value = state.speedIdx; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×';
  document.querySelectorAll('#moveToggle button').forEach(x => x.classList.toggle('active', x.dataset.move === state.move));
  document.querySelectorAll('#presetRow button').forEach(b => { const p = PRESETS[b.dataset.preset]; b.classList.toggle('active', p.R === state.Ridx && p.C === state.Cidx && p.T === state.Tidx && p.move === state.move); });
}
function stopAll() { state.running = false; if (cyc.job) cyc.paused = true; state.needs = true; updatePill(); }
function applyPreset(k) {
  const p = PRESETS[k]; stopAll();
  Object.assign(state, { Ridx: p.R, Cidx: p.C, Tidx: p.T, move: p.move });
  rebuild(); syncControls(); $('modeNote').textContent = p.note;
}
function exportCSV() {
  let out = `# model 11.2 nanoparticle bistability and hysteresis: 3D simple cubic, R=${sim.R}, N=${sim.N}, nB=${sim.nB}, T/Tc=${TF[state.Tidx]}, kTc/E=${TC}, Z*e_AA=0, Z*e_BB=-2, Z*e_AB=+1 (E units), move=${state.move}\nt_MCS,x_largest_cluster_fraction\n`;
  for (let k = 0; k < rec.t.length; k++) out += rec.t[k].toPrecision(8) + ',' + rec.x[k].toPrecision(5) + '\n';
  out += `# histogram of the largest B cluster size n (samples every ${DT_A} MCS after ${BURN} MCS burn-in)\nn,count\n`;
  for (let n = 0; n <= sim.nB; n++) out += n + ',' + hist[n] + '\n';
  for (const r of runsSorted()) {
    if (!r.done) continue; const k = r.key;
    out += `# temperature cycle (run ${r.rep + 1} of this mode): R=${RS[cyc.R]}, C=${CS[cyc.C]}, ${CYC[k].glob ? 'global swaps (equilibrium)' : 'nearest-neighbour (Kawasaki) swaps'}, ${CYC[k].tau} MCS per step, ${CYC[k].M} particles; x averaged over the second half of each step; x_se = standard error over particles\nbranch,T_over_Tc,x_mean,x_se,x_per_particle\n`;
    const seX = v => Math.sqrt(v.xp.reduce((a, b) => a + (b - v.x) ** 2, 0) / (v.xp.length - 1) / v.xp.length), row = (b, v) => `${b},${v.T},${v.x.toPrecision(5)},${seX(v).toPrecision(3)},${v.xp.map(q => q.toFixed(3)).join(' ')}\n`;
    for (const v of r.cool) out += row('cooling', v); for (const v of r.heat) out += row('heating', v);
    const q = loopStat(r); out += `# crossing x=${X_MID}: cooling ${pm(q.tc, q.seC)}, heating ${pm(q.th, q.seH)}, width ${pm(q.w, q.seW)} (jackknife over particles)\n`;
  }
  const url = URL.createObjectURL(new Blob([out], { type: 'text/csv' }));
  const a = document.createElement('a'); a.href = url; a.download = `nano_hysteresis_R${sim.R}.csv`; a.click(); setTimeout(() => URL.revokeObjectURL(url), 1000);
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
  $('startBtn').addEventListener('click', () => { state.running = true; cyc.paused = false; updatePill(); });
  $('pauseBtn').addEventListener('click', stopAll);
  $('resetBtn').addEventListener('click', () => { cancelCycle(); stopAll(); rebuild(); syncControls(); });
  $('csvBtn').addEventListener('click', exportCSV);
  for (const [id, key] of [['R_slider', 'Ridx'], ['C_slider', 'Cidx']]) {
    $(id).addEventListener('input', () => { state[key] = +$(id).value; syncControls(); });
    $(id).addEventListener('change', () => { state[key] = +$(id).value; stopAll(); rebuild(); syncControls(); });
  }
  // зміна температури і способу обміну не скидає атоми, але починає нову серію вимірювань
  $('T_slider').addEventListener('input', () => { state.Tidx = +$('T_slider').value; syncControls(); });
  $('T_slider').addEventListener('change', () => { state.Tidx = +$('T_slider').value; sim.setT(TF[state.Tidx] * TC); resetStats(); syncControls(); state.needs = true; });
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×'; });
  document.querySelectorAll('#moveToggle button').forEach(b => b.addEventListener('click', () => { if (b.dataset.move === state.move) return; state.move = b.dataset.move; resetStats(); syncControls(); state.needs = true; }));
  document.querySelectorAll('#presetRow button').forEach(b => b.addEventListener('click', () => applyPreset(b.dataset.preset)));
  for (const [id, k] of [['cycEq', 'eq'], ['cyc500', '500'], ['cyc2000', '2000'], ['cyc8000', '8000']]) $(id).addEventListener('click', () => startCycle(k));
  // стерти всі виміряні криві й таблицю; якщо вимірювання ще триває — зупинити його
  $('cycClear').addEventListener('click', () => { cancelCycle(); cyc.runs = []; cyc.at = ''; $('cycTable').textContent = "Тут з'явиться таблиця після вимірювань на панелі vii."; state.needs = true; });
  for (const [btn, cv] of [['pngMicroBtn', 'microCanvas'], ['pngTBtn', 'xGraph'], ['pngHistBtn', 'gGraph'], ['pngCapBtn', 'capGraph'], ['pngCycBtn', 'cycGraph']]) $(btn).addEventListener('click', () => savePNG(cv));
  setup3D(drawMicro);
  attachInfo(); setupDocsToc();
  addEventListener('resize', () => { state.needs = true; });
}
let frame = 0;
function loop() {
  requestAnimationFrame(loop);
  if (!$('page-sim').classList.contains('active')) return;
  const cycOn = cyc.job && !cyc.paused;
  if (!state.running) spin3D(drawMicro);
  if (cycOn) { cycStep(state.running ? 12 : 26); if (++frame % 8 === 0 && !state.running) { drawCyc(); drawCycTable(); colorizeCaps(); } }
  if (state.running) {
    const t0 = performance.now(), budget = cycOn ? 14 : 28, tEnd = sim.t + speedAmount(), glob = state.move === 'global';
    while (sim.t < tEnd - 1e-9 && performance.now() - t0 < budget) {
      sim.run(Math.max(1, Math.round(Math.min(tele.tNext, tEnd) * sim.N - sim.t * sim.N)), glob);
      if (sim.t >= tele.tNext - 1e-9) { sample(); tele.tNext += DT_A; }
    }
    cur = bigCluster(sim, true);
    if (is3D() && view3.auto && !view3.drag) view3.yaw += 0.004;
    redrawAll();
  } else if (state.needs) { redrawAll(); state.needs = false; }
}
bindUI();
applyPreset('two');
loop();

(function () {
  const btn = document.createElement('button');
  btn.type = 'button'; btn.className = 'to-top'; btn.setAttribute('aria-label', 'Нагору'); btn.innerHTML = '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 19V5"/><path d="M5 12l7-7 7 7"/></svg>';
  document.body.appendChild(btn);
  btn.addEventListener('click', () => window.scrollTo({ top: 0, behavior: 'smooth' }));
  const upd = () => btn.classList.toggle('show', window.scrollY > 700);
  window.addEventListener('scroll', upd, { passive: true }); upd();
})();
