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

/* ============================================================
   Модель 11.1 · Розпад і сегрегація в наночастинці
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = { p: '#7c5fb8', th: '#1d8348', red: '#d9534f', b: '#c2410c', a: '#0066cc', dim: '#86868b' };
const R2 = [6, 10, 16, 24, 32], R3 = [4, 6, 8, 10, 12];
const CS = [0.02, 0.03, 0.05, 0.07, 0.10, 0.15, 0.20, 0.30, 0.50];
const TF = [0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.1, 'G'];     // T/T_c; 'G' — kT = E (приклад Гусака)
const EBB = [-3, -2, -1, 0], EAB = [0.5, 1, 1.5, 2];               // Z·ε/E, Z = 6, ε_AA = 0
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];          // множник темпу показу
const SPEED_BASE = 30;                                // 1× = 30 МКК на кадр
function speedAmount() { return SPEEDS[state.speedIdx] * SPEED_BASE; }

const Z = 6;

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


const DIM_OPTIONS = [
  { value: 2, label: '2D · трикутна ґратка (Z = 6)', description: 'Диск на трикутній ґратці. Для об\'ємної трикутної ґратки бінодаль відома точно (Поттс 1952), тож розмірний ефект видно на тлі точного значення.' },
  { value: 3, label: '3D · проста кубічна (Z = 6)', description: 'Куля на простій кубічній ґратці — те саме Z = 6, що й у прикладі Гусака. Бінодаль об\'ємного кристала — з високоточного Монте-Карло (Talapov, Blöte 1996).' }
];
const PRESETS = {
  gusak: { dim: 2, R: 2, C: 4, T: 8, eBB: 1, eAB: 1, move: 'global', note: 'Рівно параметри з листа Гусака: Z·ε_AA/kT = 0, Z·ε_BB/kT = −2, Z·ε_AB/kT = +1. Енергія змішування V = ε_AB − (ε_AA + ε_BB)/2 = kT/3, і в наближенні середнього поля kT_c = Z·V/2 = kT — тобто це сама критична точка середнього поля. Справжня T_c ґраткового сплаву нижча (2D: kT_c = 2V/ln 3 = 0.61·kT; 3D: 0.75·kT), тож при цій температурі розпаду немає зовсім — лише ближній порядок і сегрегація. Звідси «параметри уточніть»: співвідношення енергій лишаємо, а температуру знижуємо (наступні приклади).' },
  dec2: { dim: 2, R: 2, C: 4, T: 2, eBB: 1, eAB: 1, move: 'global', note: 'Енергії Гусака, але kT = 0.75·kT_c (2D). Диск R = 16a, C = 0.10. В об\'ємному сплаві за правилом важеля у виділенні було б 83 % атомів B; у частинці — менше: виділення збіднює матрицю, а частину атомів B забирає поверхня, тож мала частинка розпадається «неохоче» (Shirinyan, Gusak, Wautelet 2005; Gusak, Kovalchuk, Straumal 2013).' },
  small: { dim: 2, R: 0, C: 3, T: 2, eBB: 1, eAB: 1, move: 'global', note: 'Той самий сплав (C = 0.07, kT = 0.75·kT_c), що й у великій частинці розпадається (правило важеля: 75 % B у виділенні), але диск лише R = 6a (≈ 130 атомів). Виділення з\'являється і розсмоктується: стабільного розпаду немає, бо для виділення забракло б атомів B — вони потрібні ще й для рівноважного складу матриці. Порівняйте з R = 24a (повзунок R).' },
  dec3: { dim: 3, R: 3, C: 6, T: 3, eBB: 1, eAB: 1, move: 'global', note: 'Куля R = 10a (≈ 4200 атомів) на простій кубічній ґратці, енергії Гусака, kT = 0.8·kT_c, C = 0.20. Ліворуч — центральний переріз, праворуч — проєкція (частка B уздовж осі z). У 3D при тому самому радіусі C½ зсувається сильніше, ніж у 2D (панель vi).' },
  seg: { dim: 3, R: 2, C: 1, T: 5, eBB: 1, eAB: 1, move: 'global', note: 'Однофазний розчин (C = 0.03, kT = 0.9·kT_c, бінодаль 0.137): розпаду немає, лише сегрегація. Атом B на поверхні має менше сусідів A, а зв\'язок A–B відштовхувальний (ε_AB > ε_AA), тож B збирається на поверхні, а ядро збіднюється на ∝ 1/R (Gusak, Kovalchuk, Straumal 2013). Зелений пунктир на панелі v — ізотерма Макліна для кожного вузла без жодної підгонки.' },
  kin: { dim: 2, R: 3, C: 5, T: 2, eBB: 1, eAB: 1, move: 'local', note: 'Кінетика: обмінюються лише сусідні атоми (обмін Кавасакі — модель дифузії без вакансій). Диск R = 24a, C = 0.15, kT = 0.75·kT_c. Спершу з\'являється багато дрібних виділень, потім вони коалесціюють і дозрівають (Оствальд), доки не лишиться одне; поки виділень кілька, «частка у виділенні» (лише найбільше) нижча за рівноважну. Рівноважний стан той самий, що й при обміні будь-яких атомів, — лише шлях до нього довший.' }
};
const PARAM_INFO = {
  R: { title: 'R', desc: 'Радіус частинки в сталих ґратки a. Атоми — усі вузли ґратки в колі (2D) або кулі (3D) радіуса R.' },
  C: { title: 'C', desc: 'Частка атомів B у частинці. Склад частинки зберігається: атоми лише міняються місцями.' },
  T: { title: 'T/T_c', desc: 'Температура у частках критичної температури об\'ємного сплаву з тими самими енергіями (2D трикутна: kT_c = 2V/ln 3; 3D проста кубічна: kT_c = V/(2·0.2216544), K_c — з високоточного Монте-Карло). «Гусак» — kT = E, тобто Z·ε/kT дорівнюють значенням повзунків.' },
  eBB: { title: 'Z·ε_BB/E', desc: 'Енергія пари B–B, помножена на Z = 6 (ε_AA = 0 — адитивна стала: при зайнятих усіх вузлах важать лише дві комбінації, V і ε_AA − ε_BB). Від\'ємна — притягання.' },
  eAB: { title: 'Z·ε_AB/E', desc: 'Енергія пари A–B, помножена на Z. Енергія змішування V = ε_AB − (ε_AA + ε_BB)/2 > 0 — сплав схильний до розпаду. Від ε_AA − ε_BB і ε_AB − ε_AA залежить, який компонент сегрегує на поверхню.' },
  speed: { title: 'Швидкість часу', desc: '1× — 30 МКК на кадр. Крок Монте-Карло (МКК) — N спроб обміну, N — кількість атомів. Обмежено часом кадру ~30 мс.' },
  nb: { title: 'Критерій виділення', desc: 'Атом B належить ядру виділення, якщо щонайменше стільки з його 6 сусідів теж B. Після зміни критерію атоми лишаються на місцях, а запис графіків панелі ii починається заново (щоб не змішувати різні означення). Від критерію залежать абсолютні значення частки у виділенні і C½, а також нахил δC½(R) — тому його можна змінювати: висновок, що не змінюється при зміні критерію, надійніший.' },
  move: { title: 'Обмін атомів', desc: '«Будь-які A і B» — пропонується обмін двох випадкових атомів різного сорту в усій частинці: рівновага за секунди, але це не кінетика. «Сусідні» — обмін сусідніх A і B (Кавасакі), тобто модель дифузії. Обидва способи мають детальну рівновагу і ведуть до того самого рівноважного стану.' }
};

const state = { nbMin: 4, dim: 2, Ridx: 2, Cidx: 4, Tidx: 2, eBBidx: 1, eABidx: 1, move: 'global', speedIdx: 3, running: false, needs: true };
let sim = null, m = null, rec = null, prof = null, ml = null, dimDD;

const energies = () => ({ AA: 0, BB: EBB[state.eBBidx] / Z, AB: EAB[state.eABidx] / Z });
const Vmix = e => e.AB - (e.AA + e.BB) / 2;
const TcOf = (dim, V) => dim === 2 ? Tc2D(V) : Tc3D(V);
const cBin = (dim, T, V) => dim === 2 ? cBin2D(T, V) : cBin3D(T, V);
function curT(dim = state.dim) { const f = TF[state.Tidx], V = Vmix(energies()); return f === 'G' ? 1 : f * TcOf(dim, V); }
const Rs = (dim = state.dim) => dim === 2 ? R2 : R3;

/* Ізотерма Макліна для кожного вузла (розбавлений розчин B в A, без взаємодії B–B):
   c_i/(1 − c_i) = K_i·c/(1 − c), K_i = exp(−(z_i − Z)(ε_AB − ε_AA)/kT) — енергія обміну атома B з об'єму (Z сусідів A)
   з атомом A у вузлі з z_i сусідами; c — склад «об'єму» знаходимо з балансу атомів B у частинці. Без підгінних параметрів. */
function mcLean(p, e, T) {
  const K = Array.from(p.z, z => Math.exp(-(z - Z) * (e.AB - e.AA) / T)), N = p.N;
  let lo = 0, hi = 1;
  for (let it = 0; it < 60; it++) { const c = (lo + hi) / 2, x = c / (1 - c); let s = 0; for (const k of K) s += k * x / (1 + k * x); if (s > p.nB) hi = c; else lo = c; }
  const c = (lo + hi) / 2, x = c / (1 - c), L = layersOf(p), lay = new Float64Array(L.n);
  K.forEach((k, i) => { lay[p.depth[i]] += k * x / (1 + k * x); });
  for (let d = 0; d < L.n; d++) lay[d] /= L.cnt[d];
  let cc = 0, nc = 0; K.forEach((k, i) => { if (p.depth[i] >= 2) { cc += k * x / (1 + k * x); nc++; } });
  return { lay: Array.from(lay), surf: lay[0], core: cc / nc };
}
function layersOf(p) {
  if (p._lay) return p._lay;
  let n = 0; for (let i = 0; i < p.N; i++) n = Math.max(n, p.depth[i] + 1);
  const cnt = new Int32Array(n); for (let i = 0; i < p.N; i++) cnt[p.depth[i]]++;
  return (p._lay = { n, cnt });
}
function layerProfile(p) {
  const L = layersOf(p), s = new Float64Array(L.n);
  for (let i = 0; i < p.N; i++) s[p.depth[i]] += p.occ[i];
  return Array.from(s, (v, d) => v / L.cnt[d]);
}

function rebuild() {
  const e = energies(), T = curT();
  sim = new NanoAlloy({ dim: state.dim, R: Rs()[state.Ridx], C: CS[state.Cidx], T, e, seed: 2026 + state.dim * 100 + state.Ridx });
  rec = { t: [], f: [], cs: [], cc: [], cm: [] }; prof = null;
  ml = mcLean(sim, e, T);
  sim.acc = 0; m = sim.measure(2, state.nbMin); record();
  state.needs = true;
}
function record() {
  rec.t.push(sim.t); rec.f.push(m.fP); rec.cs.push(m.cSurf); rec.cc.push(m.cCore); rec.cm.push(m.cMat);
  if (rec.t.length > 4000) for (const k of ['t', 'f', 'cs', 'cc', 'cm']) rec[k] = rec[k].filter((_, i) => i % 2 === 0 || i === rec[k].length - 1);
  // профіль за шарами: експоненційне згладжування (вага 0.02, ~50 аналізів)
  const pr = layerProfile(sim);
  if (!prof) prof = pr; else for (let d = 0; d < pr.length; d++) prof[d] += 0.02 * (pr[d] - prof[d]);
}
/* усереднення спостережуваних за останню третину запису */
function tailMean(a) { const n = a.length, k0 = Math.floor(n * 2 / 3); let s = 0, c = 0; for (let k = k0; k < n; k++) if (Number.isFinite(a[k])) { s += a[k]; c++; } return c ? s / c : NaN; }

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
const is3D = () => sim && sim.dim === 3 && view3.mode === '3d';
function drawMicro() {
  const cv = $('microCanvas'), dpr = window.devicePixelRatio || 1, W = Math.round(cv.offsetWidth * dpr) || 600;
  const R = sim.R, occ = sim.occ, inP = m.inP;
  $('viewToggle').style.display = sim.dim === 3 ? '' : 'none';
  cv.style.cursor = is3D() ? 'grab' : 'default';
  if (is3D()) {
    draw3D(cv, sim, inP);
    $('microSub').textContent = `· куля R = ${R}a, ${sim.nB} атомів B`;
    $('legend').innerHTML = `<span><i style="background:${rgb(C_B)}"></i>B поза найбільшим виділенням</span><span><i style="background:${rgb(C_P)}"></i>B у найбільшому виділенні</span><span>атоми A не показано; далекі атоми блідіші</span>`;
    $('microCaption').innerHTML = `Тривимірний вид: усі ${sim.nB} атомів B у кулі (атоми A сховано). Тягніть мишею або пальцем, щоб обертати; «⟳» вмикає й вимикає повільне обертання, «Переріз» показує центральний шар і проєкцію. «Виділення» — найбільший зв'язний кластер атомів B, у яких щонайменше ${state.nbMin} з 6 сусідів теж B (критерій можна змінити), разом з атомами B, що до нього прилягають.`;
    return;
  }
  if (sim.dim === 2) {
    const H = W; cv.style.aspectRatio = '1 / 1'; if (cv.width !== W || cv.height !== H) { cv.width = W; cv.height = H; }
    const ctx = cv.getContext('2d'); ctx.fillStyle = cssv('--surface') || '#f5f5f7'; ctx.fillRect(0, 0, W, H);
    const s = W / (2 * R + 2.5), cx = W / 2, cy = H / 2, r = 0.5 * s * 0.98;
    for (let i = 0; i < sim.N; i++) {
      const c = occ[i] ? (inP[i] ? C_P : C_B) : C_A, q = sim.pos[i];
      ctx.fillStyle = rgb(c); ctx.beginPath(); ctx.arc(cx + q[0] * s, cy - q[1] * s, r, 0, 2 * Math.PI); ctx.fill();
    }
    $('microSub').textContent = `· диск R = ${R}a, ${sim.N} атомів`;
  } else {
    // ліворуч — переріз z = 0, праворуч — проєкція: частка B уздовж z
    const n = 2 * Math.ceil(R) + 3, gap = Math.round(W * 0.04), s = (W - gap) / (2 * n), H = Math.round(n * s);
    cv.style.aspectRatio = `${W} / ${H}`; if (cv.width !== W || cv.height !== H) { cv.width = W; cv.height = H; }
    const ctx = cv.getContext('2d'); ctx.fillStyle = cssv('--surface') || '#f5f5f7'; ctx.fillRect(0, 0, W, H);
    const h = Math.floor(n / 2), colB = new Float64Array(n * n), colN = new Float64Array(n * n);
    for (let i = 0; i < sim.N; i++) {
      const q = sim.pos[i], X = q[0] + h, Y = h - q[1];
      if (q[2] === 0) { ctx.fillStyle = rgb(occ[i] ? (inP[i] ? C_P : C_B) : C_A); ctx.fillRect(X * s + 0.5, Y * s + 0.5, s - 1, s - 1); }
      colB[Y * n + X] += occ[i]; colN[Y * n + X]++;
    }
    const x0 = n * s + gap;
    for (let k = 0; k < n * n; k++) if (colN[k]) {
      const f = colB[k] / colN[k], c = C_A.map((v, j) => Math.round(v + (C_P[j] - v) * Math.min(1, f * 1.4)));
      ctx.fillStyle = rgb(c); ctx.fillRect(x0 + (k % n) * s + 0.5, Math.floor(k / n) * s + 0.5, s - 1, s - 1);
    }
    ctx.fillStyle = cssv('--text-mute'); ctx.font = `${10 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top';
    ctx.fillText('переріз z = 0', 4 * dpr, 4 * dpr); ctx.fillText('проєкція: частка B уздовж z', x0 + 4 * dpr, 4 * dpr);
    $('microSub').textContent = `· куля R = ${R}a, ${sim.N} атомів`;
  }
  $('legend').innerHTML = `<span><i style="background:${rgb(C_A)}"></i>A</span><span><i style="background:${rgb(C_B)}"></i>B поза найбільшим виділенням</span><span><i style="background:${rgb(C_P)}"></i>B у найбільшому виділенні</span>` + (sim.dim === 3 ? `<span>проєкція: від світлого (немає B) до темного (≥ 70 % B у стовпчику)</span>` : '');
  $('microCaption').innerHTML = `Усі вузли зайняті атомами A або B; поза частинкою — вакуум (зв'язків немає). «Виділення» — найбільший зв'язний кластер атомів B, у яких щонайменше ${state.nbMin} з 6 сусідів теж B (критерій можна змінити), разом з атомами B, що до нього прилягають; решта B (розчин і менші виділення) — помаранчеві. Енергії несиметричні (ε<sub>BB</sub> ≠ ε<sub>AA</sub>), тож поверхня «бачить» компоненти по-різному: для атома B вигідніше мати менше сусідів A, ніж для атома A.`;
}

/* ---------- еволюція ---------- */
function drawT() {
  const tEnd = Math.max(rec.t[rec.t.length - 1], rec.t[0] + 1), V = Vmix(energies()), T = curT(), cb = cBin(state.dim, T, V);
  {
    const P = beginPlot($('fGraph')), { ctx, dpr } = P;
    const A = axes(P, { xMin: rec.t[0], xMax: tEnd, yMin: 0, yMax: 1, xLabel: '', yLabel: 'частка B у виділенні' });
    clip(P, A);
    const lev = lever(sim.nB / sim.N, cb);
    if (Number.isFinite(lev)) hline(ctx, A, lev, COL.th, [6 * dpr, 4 * dpr], 0.8);
    line(ctx, rec.t, rec.f, A.X, A.Y, COL.p, 1.6 * dpr);
    ctx.restore();
  }
  {
    const P = beginPlot($('cGraph')), { ctx, dpr } = P;
    const all = [...rec.cs, ...rec.cc, ...rec.cm.filter(Number.isFinite), cb < 0.5 ? cb : 0, sim.nB / sim.N];
    const ymax = Math.min(1, Math.max(0.02, ...all) * 1.15);
    const A = axes(P, { xMin: rec.t[0], xMax: tEnd, yMin: 0, yMax: ymax, xLabel: 't, МКК', yLabel: 'c_B' });
    clip(P, A);
    if (cb < 0.5) hline(ctx, A, cb, COL.th, [6 * dpr, 4 * dpr], 0.8);
    hline(ctx, A, sim.nB / sim.N, COL.dim, [2 * dpr, 3 * dpr], 0.8);
    line(ctx, rec.t, rec.cs, A.X, A.Y, COL.b, 1.4 * dpr);
    line(ctx, rec.t, rec.cc, A.X, A.Y, COL.a, 1.4 * dpr);
    line(ctx, rec.t, rec.cm, A.X, A.Y, COL.p, 1.4 * dpr);
    ctx.restore();
  }
  const lev = lever(sim.nB / sim.N, cb);
  $('tCaption').innerHTML = `Угорі фіолетова — частка атомів B у виділенні; зелений пунктир — те саме для об'ємного сплаву того самого складу за правилом важеля, ${Number.isFinite(lev) ? f3(lev, 2) : '— (вище T_c або C нижче бінодалі розпаду немає)'}. Унизу — склад: теракотова — поверхневий шар (вузли, яким бракує сусідів), синя — ядро (≥ 2 шари від поверхні), фіолетова — матриця c<sub>α</sub> (ядро без виділення і вузлів, що до нього прилягають; показано, коли у виділенні ≥ 20 атомів), зелений пунктир — бінодаль об'ємного сплаву c<sub>bin</sub> (${state.dim === 2 ? 'точна, Поттс' : 'апроксимація Talapov–Blöte' + (TF[state.Tidx] !== 'G' && TF[state.Tidx] < 0.74 ? ', тут поза перевіреною областю — орієнтовно' : '')})${cb < 0.5 ? ` = ${f3(cb, 4)}` : ' (вище T_c — немає)'}, сірий пунктир — середній склад C.`;
}
/* правило важеля для об'єму: частка атомів B у β-фазі (склад β — 1 − c_bin: об'ємна бінодаль ґраткового газу симетрична) */
function lever(C, cb) { if (cb >= 0.5 || C <= cb || C >= 1 - cb) return NaN; const cbt = 1 - cb; return cbt * (C - cb) / (C * (cbt - cb)); }

/* ---------- профіль сегрегації ---------- */
function drawProf() {
  const P = beginPlot($('profGraph')), { ctx, dpr } = P;
  const n = Math.min(prof.length, 8), xs = [...Array(n).keys()], ys = prof.slice(0, n), mc = ml.lay.slice(0, n), C = sim.nB / sim.N;
  const ymax = Math.min(1, Math.max(...ys, ...mc, C) * 1.25);
  const A = axes(P, { xMin: -0.4, xMax: n - 0.6, yMin: 0, yMax: ymax, xLabel: 'шар від поверхні (0 — поверхня)', yLabel: 'c_B у шарі', xTicks: xs });
  clip(P, A);
  hline(ctx, A, C, COL.dim, [2 * dpr, 3 * dpr], 0.8);
  line(ctx, xs, mc, A.X, A.Y, COL.th, 1.6 * dpr, [6 * dpr, 4 * dpr]);
  line(ctx, xs, ys, A.X, A.Y, COL.b, 1.2 * dpr);
  for (let k = 0; k < n; k++) dot(ctx, A.X(k), A.Y(ys[k]), 4 * dpr, COL.b);
  ctx.restore();
  const dec = Number.isFinite(m.cMat);
  $('profCaption').innerHTML = `Теракотові точки — частка B у шарах вузлів за відстанню (у стрибках) від поверхні, згладжена за останніми ~50 вимірами; сірий пунктир — середній склад C = ${f3(C, 4)}. Зелений пунктир — ізотерма Макліна для кожного вузла окремо: c<sub>i</sub>/(1 − c<sub>i</sub>) = K<sub>i</sub>·c/(1 − c), K<sub>i</sub> = exp[−(z<sub>i</sub> − Z)(ε<sub>AB</sub> − ε<sub>AA</sub>)/kT], z<sub>i</sub> — кількість сусідів вузла в частинці, c — з балансу атомів B; підгінних параметрів немає. Вона враховує лише розірвані зв'язки A–B розбавленого розчину, тож правильна для малих C без розпаду${dec ? ' — <b>зараз у частинці є виділення, і профіль показує вже не сегрегацію, а те, де лежить виділення</b>' : ''}. Перевірка поза сторінкою (без розпаду, 1000 вимірів): 3D, C = 0.03, kT = 0.9·kT_c — c<sub>B</sub> поверхні і ядра в Монте-Карло й за Макліном збігаються в межах 3 % для R = 4…10a; (C − c<sub>ядра</sub>)·R ≈ 0.034–0.037 = const, тобто збіднення ядра ∝ 1/R, як у Gusak, Kovalchuk, Straumal (2013, ф. 22).`;
}

/* ---------- вимірювання C½(R) ---------- */
const MULT = [0.75, 1, 1.25, 1.5, 1.75, 2, 2.5, 3, 3.5, 4, 5], SCAN_EQ = 2000, SCAN_NS = 100, SCAN_DT = 20, NREP = 3;
const SR2 = [6, 10, 16, 24], SR3 = [4, 6, 8, 10];
let scan = { running: false, res: [] };
function scanParams() {
  const e = energies(), V = Vmix(e), T = curT(), cb = cBin(state.dim, T, V);
  return { dim: state.dim, e, V, T, cb, Cb: 2 * cb * (1 - cb), nbMin: state.nbMin, tf: TF[state.Tidx], eBB: EBB[state.eBBidx], eAB: EAB[state.eABidx] };
}
function startScan() {
  const sp = scanParams(); if (!(sp.cb < 0.5)) return;
  scan = Object.assign({ running: true, paused: false, res: [], queue: [], cur: null }, sp);
  for (const R of (sp.dim === 2 ? SR2 : SR3)) {
    const Cs = [...new Set(MULT.map(k => Math.min(0.5, k * sp.Cb)))];
    for (const C of Cs) for (let rep = 0; rep < NREP; rep++) scan.queue.push({ R, C, rep });
  }
  scan.total = scan.queue.length;
  $('scanBtn').disabled = true; nextScan(); state.needs = true;
}
function nextScan() {
  const job = scan.queue.shift();
  if (!job) { scan.running = false; scan.cur = null; $('scanBtn').disabled = false; state.needs = true; return; }
  // незалежні копії: різні зерна генератора й різні випадкові початкові стани
  const p = new NanoAlloy({ dim: scan.dim, R: job.R, C: job.C, T: scan.T, e: scan.e, seed: 7 + 31 * job.R + Math.round(job.C * 1000) + 1009 * job.rep });
  scan.cur = { job, p, left: SCAN_EQ * p.N, phase: 'eq', ns: 0, sf: 0 };
}
function scanStep(ms) {
  const t0 = performance.now();
  while (scan.cur && performance.now() - t0 < ms) {
    const sc = scan.cur, k = Math.min(sc.left, 20000);
    sc.p.run(k, true); sc.left -= k;
    if (sc.left > 0) continue;
    if (sc.phase === 'eq') { sc.phase = 'samp'; sc.left = SCAN_DT * sc.p.N; continue; }
    sc.sf += sc.p.measure(2, scan.nbMin).fP; sc.ns++;
    if (sc.ns < SCAN_NS) { sc.left = SCAN_DT * sc.p.N; continue; }
    let r = scan.res.find(q => q.R === sc.job.R); if (!r) scan.res.push(r = { R: sc.job.R, N: sc.p.N, pts: [] });
    const C = sc.p.nB / sc.p.N; let pt = r.pts.find(v => v.nB === sc.p.nB);
    if (!pt) r.pts.push(pt = { C, nB: sc.p.nB, fr: [] });
    pt.fr[sc.job.rep] = sc.sf / sc.ns;
    const fr = pt.fr.filter(Number.isFinite); pt.f = fr.reduce((a, b) => a + b, 0) / fr.length;
    pt.se = fr.length > 1 ? Math.sqrt(fr.reduce((a, b) => a + (b - pt.f) ** 2, 0) / (fr.length - 1) / fr.length) : NaN;
    state.needs = true; nextScan();
  }
}
/* C½ — склад, при якому половина атомів B у найбільшому виділенні (лінійна інтерполяція між сусідніми точками сітки) */
function cHalfOf(q, key) {
  for (let k = 1; k < q.length; k++) { const f0 = key(q[k - 1]), f1 = key(q[k]); if (f0 < 0.5 && f1 >= 0.5) return { c: q[k - 1].C + (0.5 - f0) * (q[k].C - q[k - 1].C) / (f1 - f0), k }; }
  return null;
}
function cHalf(pts) { const h = cHalfOf([...pts].sort((a, b) => a.C - b.C), v => v.f); return h ? h.c : NaN; }
/* C½ і його похибка: середнє за незалежними копіями та похибка середнього (σ/√n); якщо копії випадково близькі, беремо
   більшу з двох оцінок — розкид копій або перенесену похибку середньої кривої f(C) у точці перетину ½ */
function cHalfStat(r) {
  const q = [...r.pts].sort((a, b) => a.C - b.C);
  if (!q.length || q.some(v => v.fr.filter(Number.isFinite).length < NREP)) return { c: cHalf(q), se: NaN, reps: [] };
  const reps = []; for (let j = 0; j < NREP; j++) { const h = cHalfOf(q, v => v.fr[j]); reps.push(h ? h.c : NaN); }
  const ok = reps.filter(Number.isFinite), h = cHalfOf(q, v => v.f);
  if (!h || ok.length < NREP) return { c: h ? h.c : NaN, se: NaN, reps };
  const mu = ok.reduce((a, b) => a + b, 0) / ok.length, seR = Math.sqrt(ok.reduce((a, b) => a + (b - mu) ** 2, 0) / (ok.length - 1) / ok.length);
  const a = q[h.k - 1], b = q[h.k], slopeF = (b.f - a.f) / (b.C - a.C), seP = ((a.se + b.se) / 2) / slopeF;
  return { c: mu, se: Math.max(seR, Number.isFinite(seP) ? seP : 0), reps };
}
const RCOL = ['#0066cc', '#1d8348', '#c2410c', '#7c5fb8'];
function drawScan() {
  const P = beginPlot($('scanGraph')), { ctx, dpr } = P;
  const sp = scan.res.length || scan.running ? scan : scanParams();
  const cmax = Math.min(0.5, Math.max(5 * sp.Cb, 0.05)) * 1.04;
  const A = axes(P, { xMin: 0, xMax: cmax, yMin: 0, yMax: 1, xLabel: 'C — частка B у частинці', yLabel: 'частка B у виділенні' });
  clip(P, A);
  if (sp.cb < 0.5) {
    const xs = [], ys = []; for (let k = 0; k <= 200; k++) { const C = sp.cb + (cmax - sp.cb) * k / 200; xs.push(C); ys.push(lever(C, sp.cb)); }
    line(ctx, [0, sp.cb], [0, 0], A.X, A.Y, COL.th, 1.8 * dpr, [7 * dpr, 4 * dpr]); line(ctx, xs, ys, A.X, A.Y, COL.th, 1.8 * dpr, [7 * dpr, 4 * dpr]);
    vline(ctx, A, sp.Cb, COL.th, [2 * dpr, 3 * dpr], 0.6);
  }
  hline(ctx, A, 0.5, COL.dim, [2 * dpr, 3 * dpr], 0.5);
  scan.res.forEach((r, j) => {
    const q = [...r.pts].sort((a, b) => a.C - b.C), c = RCOL[j % 4];
    line(ctx, q.map(v => v.C), q.map(v => v.f), A.X, A.Y, c, 1.4 * dpr);
    ctx.strokeStyle = c; ctx.lineWidth = 1.2 * dpr;
    for (const v of q) { dot(ctx, A.X(v.C), A.Y(v.f), 3.2 * dpr, c); if (v.se > 0) { ctx.beginPath(); ctx.moveTo(A.X(v.C), A.Y(v.f - 2 * v.se)); ctx.lineTo(A.X(v.C), A.Y(v.f + 2 * v.se)); ctx.stroke(); } }
    const st = cHalfStat(r); if (Number.isFinite(st.c)) dot(ctx, A.X(st.c), A.Y(0.5), 5 * dpr, null, c, 1.6 * dpr);
  });
  ctx.restore();
  ctx.font = `${10.5 * dpr}px Inter,sans-serif`; ctx.textAlign = 'right'; ctx.textBaseline = 'top';
  scan.res.forEach((r, j) => { ctx.fillStyle = RCOL[j % 4]; ctx.fillText(`R = ${r.R}a (${r.N} ат.)`, A.W - A.pR - 6 * dpr, A.pT + (6 + 14 * j) * dpr); });
  if (!scan.res.length && !scan.running) note(P, A, sp.cb < 0.5 ? `Натисніть «Виміряти»: для чотирьох розмірів (${(sp.dim === 2 ? SR2 : SR3).join(', ')}a), ${MULT.length} складів і ${NREP} незалежних копій на кожну точку модель виведе сплав у рівновагу і виміряє середню частку B у виділенні — ${sp.dim === 2 ? 'близько хвилини' : '2–4 хвилини'}. Беруться поточні ґратка, T і енергії.` : 'Вище T_c об\'ємного сплаву розпаду немає — знизьте температуру, щоб виміряти C½.');
  const done = scan.total ? scan.total - scan.queue.length - (scan.cur ? 1 : 0) : 0;
  $('scanInfo').textContent = scan.running ? `${scan.paused ? 'пауза · ' : ''}R = ${scan.cur.job.R}a, C = ${f3(scan.cur.job.C, 3)}, копія ${scan.cur.job.rep + 1} · ${done}/${scan.total}` : scan.res.length ? `${scan.dim}D · kT = ${f3(scan.T, 3)}E` : '';
  $('scanBtn').disabled = scan.running || !(scanParams().cb < 0.5);
  const binName = (sp.dim || state.dim) === 2 ? 'точною бінодаллю (Поттс)' : 'бінодаллю за апроксимацією Talapov–Blöte' + (scan.tf !== 'G' && (sp.tf ?? TF[state.Tidx]) < 0.74 ? ' (тут поза перевіреною областю T > 0.74·T_c — орієнтовно)' : '');
  $('scanCaption').innerHTML = `Кольорові криві — рівноважна частка атомів B у найбільшому виділенні в Монте-Карло для чотирьох розмірів. Кожна точка — середнє ${NREP} незалежних копій (різні початкові стани і зерна генератора; у кожній ${SCAN_EQ} МКК рівноваги, потім ${SCAN_NS} вимірів через ${SCAN_DT} МКК, обмін будь-яких атомів); вертикальні риски — ±2 похибки середнього за розкидом копій. Зелений пунктир — правило важеля для об'ємного сплаву з ${binName}${sp.cb < 0.5 ? `, c<sub>bin</sub> = ${f3(sp.cb, 4)}` : ''}. Порожні кружки — <b>C<sub>½</sub>(R)</b>: склад, при якому половина атомів B у найбільшому виділенні; тонка зелена вертикаль — те саме для об'єму, C<sub>½</sub><sup>∞</sup> = 2c<sub>bin</sub>(1 − c<sub>bin</sub>)${sp.cb < 0.5 ? ` = ${f3(sp.Cb, 4)}` : ''}. <b>C<sub>½</sub> — не межа розчинності</b>: навіть в об'ємі він удвічі більший за c<sub>bin</sub>. Це зручний показник того, наскільки «неохоче» розпадається частинка: чим менша частинка, тим правіше крива і тим більше атомів B треба, щоб половина з них зібралася у виділенні. Якісно це те саме явище, яке Ширинян, Гусак і Ваутле (2005) описують як відмінність діаграми розчинності наносистеми від фазової діаграми, але C<sub>½</sub> вимірює його іншим критерієм, ніж їхня теорія. У малих частинках перехід розмитий: стан флуктуює між «є виділення» і «немає», і крива показує середнє.`;
}
function shiftData() {
  return scan.res.map(r => ({ R: r.R, st: cHalfStat(r) })).filter(q => Number.isFinite(q.st.c)).map(q => ({ R: q.R, ch: q.st.c, se: q.st.se, d: q.st.c - scan.Cb })).filter(q => q.d > 0);
}
/* зважений МНК δC = a·R^(−p) + b/R — форма ф. 33 Gusak, Kovalchuk, Straumal (2013); лише для порівняння форми, не як перевірка доданків */
function fitShift(q, p) {
  if (q.length < 3) return null;
  let s11 = 0, s12 = 0, s22 = 0, y1 = 0, y2 = 0;
  for (const v of q) { const u = v.R ** -p, w = 1 / v.R, g = v.se > 0 ? 1 / (v.se * v.se) : 1; s11 += g * u * u; s12 += g * u * w; s22 += g * w * w; y1 += g * u * v.d; y2 += g * w * v.d; }
  const det = s11 * s22 - s12 * s12; if (!(Math.abs(det) > 0)) return null;
  return { a: (y1 * s22 - y2 * s12) / det, b: (s11 * y2 - s12 * y1) / det };
}
function slope(q) { const n = q.length; if (n < 2) return NaN; let sx = 0, sy = 0, sxx = 0, sxy = 0; for (const v of q) { const x = Math.log(v.R), y = Math.log(v.d); sx += x; sy += y; sxx += x * x; sxy += x * y; } return (n * sxy - sx * sy) / (n * sxx - sx * sx); }
function drawShift() {
  const P = beginPlot($('shiftGraph')), { ctx, dpr } = P;
  const q = scan.res.length ? shiftData() : [], p = (scan.dim || state.dim) === 2 ? 2 / 3 : 3 / 4;
  const lx0 = Math.log10(3), lx1 = Math.log10(40);
  let ly0 = -2.5, ly1 = -0.5;
  if (q.length) { const ls = q.map(v => Math.log10(v.d)); ly0 = Math.min(...ls) - 0.35; ly1 = Math.max(...ls) + 0.35; }
  const A = axes(P, { xMin: lx0, xMax: lx1, yMin: ly0, yMax: ly1, xLabel: 'lg R (R в a)', yLabel: 'lg δC½' });
  clip(P, A);
  let fit = null;
  if (q.length) {
    fit = fitShift(q, p);
    const R0 = q[0].R, d0 = q[0].d;
    const xs = [], y1 = [], y2 = [], yf = [];
    for (let k = 0; k <= 60; k++) { const lr = lx0 + (lx1 - lx0) * k / 60, R = 10 ** lr; xs.push(lr); y1.push(Math.log10(d0 * (R / R0) ** -p)); y2.push(Math.log10(d0 * R0 / R)); if (fit) { const v = fit.a * R ** -p + fit.b / R; yf.push(v > 0 ? Math.log10(v) : NaN); } }
    line(ctx, xs, y1, A.X, A.Y, COL.th, 1.2 * dpr, [6 * dpr, 4 * dpr]);
    line(ctx, xs, y2, A.X, A.Y, COL.dim, 1.2 * dpr, [2 * dpr, 3 * dpr]);
    if (fit) line(ctx, xs, yf, A.X, A.Y, COL.p, 1.6 * dpr);
    ctx.strokeStyle = COL.p; ctx.lineWidth = 1.3 * dpr;
    for (const v of q) { const x = A.X(Math.log10(v.R)); if (v.se > 0) { ctx.beginPath(); ctx.moveTo(x, A.Y(Math.log10(Math.max(v.d - 2 * v.se, v.d * 0.05)))); ctx.lineTo(x, A.Y(Math.log10(v.d + 2 * v.se))); ctx.stroke(); } dot(ctx, x, A.Y(Math.log10(v.d)), 4.5 * dpr, COL.p); }
  }
  ctx.restore();
  if (!q.length) note(P, A, scan.running ? 'Вимірювання триває…' : 'Тут з\'явиться зсув δC½ = C½(R) − C½∞ після вимірювання на панелі vi.');
  const sl = slope(q);
  const p34 = p === 0.75 ? '3/4' : '2/3';
  $('shiftCaption').innerHTML = `Фіолетові точки — δC<sub>½</sub> = C<sub>½</sub>(R) − C<sub>½</sub><sup>∞</sup> з панелі vi, риски — ±2 похибки (розкид ${NREP} незалежних копій або похибка середньої кривої в точці перетину ½, більша з двох; похибку лінійної інтерполяції між точками сітки сюди не включено). Для орієнтиру — форма залежності з аналітики Gusak, Kovalchuk, Straumal (2013, ф. 33), де межу розчинності зсувають збіднення (∝ R<sup>−3/4</sup>) і сегрегація (∝ 1/R). Зелений пунктир — нахил −${p34}${p === 0.75 ? '' : ' (2D-аналог тієї самої оцінки — наш перенос, у статтях його немає)'}, сірий — нахил −1, обидва через першу точку; фіолетова лінія — зважений МНК a·R<sup>−${p34}</sup> + b/R${fit ? `: a = ${f3(fit.a, 3)}, b = ${f3(fit.b, 3)}` : ''}${Number.isFinite(sl) ? `; ефективний нахил — <b>${f3(sl, 2)}</b>` : ''}. <b>Це не перевірка формули 33.</b> Вона виведена для іншого критерію (термодинамічна вигідність гомогенного зародка), а тут — C<sub>½</sub> і зародження на поверхні; чотири точки і два коефіцієнти не дозволяють розділити внески збіднення і сегрегації. Надійно лише те, що δC<sub>½</sub> &gt; 0 і монотонно спадає з R. Ефективний нахил залежить від того, що вважати виділенням: при критерії ядра «3, 4, 5 з 6 сусідів B» він дорівнює −0.67, −0.81, −1.04 у 2D (0.75·T<sub>c</sub>, R = 6…24a) і −0.47, −0.73, −1.09 у 3D (0.8·T<sub>c</sub>, R = 4…8a); перемикач — на панелі iii. Тож числове значення показника з цих розмірів не визначається.`;
}
function drawTable() {
  if (!scan.res.length) return;
  const rows = scan.res.map(r => { const st = cHalfStat(r), ok = Number.isFinite(st.c); return `<tr><td>${r.R}a</td><td>${r.N}</td><td>${st.reps.length ? st.reps.map(x => f3(x, 4)).join(' · ') : '…'}</td><td>${ok ? f3(st.c, 4) + (st.se > 0 ? ' ± ' + f3(st.se, 4) : '') : '—'}</td><td>${ok ? f3(st.c - scan.Cb, 4) : '—'}</td><td>${ok ? f3(st.c / scan.Cb, 2) : '—'}</td></tr>`; }).join('');
  $('scanTable').innerHTML = `<table style="width:100%;border-collapse:collapse;font-size:12px;"><tr style="text-align:left;color:var(--text-mute)"><th>R</th><th>атомів</th><th>C<sub>½</sub> у копіях</th><th>C<sub>½</sub> ± похибка</th><th>δC<sub>½</sub></th><th>C<sub>½</sub>/C<sub>½</sub><sup>∞</sup></th></tr>${rows}</table><p style="margin-top:8px">${scan.dim}D, kT = ${f3(scan.T, 4)}E (${scan.tf === 'G' ? 'kT = E' : scan.tf + '·T_c'}), Z·ε<sub>BB</sub> = ${scan.eBB}E, Z·ε<sub>AB</sub> = +${scan.eAB}E; об'ємна бінодаль c<sub>bin</sub> = ${f3(scan.cb, 4)}${scan.dim === 3 ? ' (апроксимація Talapov–Blöte)' : ' (точна)'}, C<sub>½</sub><sup>∞</sup> = ${f3(scan.Cb, 4)}; ядро виділення — атоми B з ≥ ${scan.nbMin} сусідами B. «—» — половини атомів B у виділенні не досягнуто до C = 0.5. Похибка — похибка середнього за ${NREP} незалежними копіями. Останній стовпчик показує, у скільки разів більше B потрібно малій частинці, ніж об'ємному сплаву, щоб половина B була у виділенні. Повні дані, зокрема значення кожної копії, — у CSV.</p>`;
}

/* ---------- спостереження ---------- */
function updateStats() {
  const e = energies(), V = Vmix(e), T = curT(), Tc = TcOf(state.dim, V), cb = cBin(state.dim, T, V);
  $('st_t').textContent = Math.round(sim.t).toLocaleString('uk-UA');
  $('st_f').textContent = f3(m.fP, 2);
  $('st_mat').textContent = `${Number.isFinite(m.cMat) ? f3(m.cMat, 4) : '—'} · ${cb < 0.5 ? f3(cb, 4) : 'вище T_c'}`;
  $('st_seg').textContent = `${f3(m.cSurf, 3)} · ${f3(m.cCore, 3)}`;
  $('st_N').textContent = `${sim.N} · ${m.nSurf}`;
  $('st_T').textContent = `${f3(T, 3)} · ${f3(Tc, 3)}`;
  $('st_V').textContent = `${f3(V, 3)} · ${f3(Z * V / 2 / T, 2)}`;
  $('st_acc').textContent = sim.t > 0 ? `${f3(100 * sim.acc / (sim.t * sim.N), 1)} %` : '—';
  const parts = [];
  const avg = rec.t.length > 30 ? `середнє за останню третину запису: частка у виділенні ${f3(tailMean(rec.f), 2)}, поверхня ${f3(tailMean(rec.cs), 3)}, ядро ${f3(tailMean(rec.cc), 3)}` : '';
  parts.push(`Склад частинки C = ${f3(sim.nB / sim.N, 4)} (${sim.nB} атомів B з ${sim.N}). Енергія змішування V = ε<sub>AB</sub> − (ε<sub>AA</sub> + ε<sub>BB</sub>)/2 = ${f3(V, 3)}E; критична температура об'ємного сплаву (${state.dim === 2 ? 'точна' : 'з K_c = 0.2216544, високоточне Монте-Карло'}): kT<sub>c</sub> = ${f3(Tc, 3)}E, у середньому полі було б Z·V/2 = ${f3(Z * V / 2, 3)}E. «Z·V/(2kT)» = 1 — критична точка середнього поля.`);
  parts.push(`Ізотерма Макліна для цих T і енергій: поверхня ${f3(ml.surf, 3)}, ядро ${f3(ml.core, 3)} (розбавлений розчин, без розпаду).${avg ? ' ' + avg + '.' : ''}`);
  if (state.dim === 3 && TF[state.Tidx] !== 'G' && TF[state.Tidx] < 0.74) parts.push('Об\'ємна бінодаль 3D при T < 0.74·T_c — апроксимація Talapov, Blöte за межами її області (0.0005 < t < 0.26); порівняння з низькотемпературним розкладом дає розбіжність c<sub>bin</sub> ~0.001–0.002, тож бінодаль тут орієнтовна.');
  $('st_extra').innerHTML = parts.join('<br>');
  $('progressLine').innerHTML = `t = ${Math.round(sim.t).toLocaleString('uk-UA')} МКК · обмін: ${state.move === 'global' ? 'будь-які A і B' : 'сусідні (Кавасакі)'} · ${sim.dim}D`;
}

/* ---------- службове ---------- */
function updatePill() { const p = $('statusPill'); p.classList.toggle('ready', state.running); $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE'; }
const CAP_IDS = ['tCaption', 'profCaption', 'scanCaption', 'shiftCaption'];
const CW = '[а-яіїєґ]*';
const CAP_RULES = [
  [new RegExp(`(?<![а-яіїєґ])[Фф]іолетов${CW}`, 'g'), COL.p],
  [new RegExp(`(?<![а-яіїєґ])[Тт]еракотов${CW}`, 'g'), COL.b],
  [new RegExp(`(?<![а-яіїєґ])[Зз]елен${CW}`, 'g'), COL.th],
  [new RegExp(`(?<![а-яіїєґ])[Сс]ин${CW}`, 'g'), COL.a],
  [new RegExp(`(?<![а-яіїєґ])[Сс]ір${CW}`, 'g'), '#5f5f66']
];
const CAP_NOUN = ' (?:пунктир|точки|крива|лінії|лінія|вертикаль|кружки)';
function colorizeText(txt) { for (const [re, col] of CAP_RULES) txt = txt.replace(new RegExp(re.source + `(${CAP_NOUN})?`, 'g'), m => `<span class="cw" style="color:${col}">${m}</span>`); return txt; }
function colorizeCaps() { for (const id of CAP_IDS) { const el = $(id); if (!el || el.innerHTML === el._done) continue; el.innerHTML = el.innerHTML.replace(/(<[^>]+>)|([^<]+)/g, (m, tag, txt) => tag ? tag : colorizeText(txt)); el._done = el.innerHTML; } }
function redrawAll() { drawMicro(); drawT(); drawProf(); drawScan(); drawShift(); drawTable(); updateStats(); colorizeCaps(); }

function syncControls() {
  dimDD.setValue(state.dim);
  const e = energies(), V = Vmix(e), T = curT();
  $('R_slider').value = state.Ridx; $('R_val').textContent = Rs()[state.Ridx] + 'a';
  $('C_slider').value = state.Cidx; $('C_val').textContent = f3(CS[state.Cidx], 2);
  const f = TF[state.Tidx];
  $('T_slider').value = state.Tidx; $('T_val').textContent = f === 'G' ? `Гусак: kT = E (${f3(1 / TcOf(state.dim, V), 2)}·T_c)` : `${f} · kT = ${f3(T, 3)}E`;
  $('eBB_slider').value = state.eBBidx; $('eBB_val').textContent = EBB[state.eBBidx];
  $('eAB_slider').value = state.eABidx; $('eAB_val').textContent = '+' + EAB[state.eABidx] + ` · V = ${f3(V, 3)}E`;
  $('speed_slider').value = state.speedIdx; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×';
  document.querySelectorAll('#moveToggle button').forEach(x => x.classList.toggle('active', x.dataset.move === state.move));
  document.querySelectorAll('#nbToggle button').forEach(x => x.classList.toggle('active', +x.dataset.nb === state.nbMin));
  document.querySelectorAll('#presetRow button').forEach(b => { const p = PRESETS[b.dataset.preset]; b.classList.toggle('active', p.dim === state.dim && p.R === state.Ridx && p.C === state.Cidx && p.T === state.Tidx && p.eBB === state.eBBidx && p.eAB === state.eABidx && p.move === state.move); });
}
function stopAll() { state.running = false; if (scan.running) scan.paused = true; state.needs = true; updatePill(); }
function fullReset() { stopAll(); rebuild(); syncControls(); }
function cancelScan() { if (scan.running) { scan.running = false; scan.paused = false; scan.cur = null; scan.queue = []; } }
function applyPreset(k) {
  const p = PRESETS[k];
  if (p.dim !== state.dim) cancelScan();
  Object.assign(state, { dim: p.dim, Ridx: p.R, Cidx: p.C, Tidx: p.T, eBBidx: p.eBB, eABidx: p.eAB, move: p.move });
  fullReset(); $('modeNote').textContent = p.note;
}
function exportCSV() {
  const e = energies();
  let out = `# model 11.1 nanoparticle decomposition MC: dim=${state.dim}, R=${sim.R}, N=${sim.N}, nB=${sim.nB}, kT/E=${curT()}, e_AA=0, e_BB=${e.BB}, e_AB=${e.AB} (E units), move=${state.move}, precipitate core >= ${state.nbMin} B neighbours\nt_MCS,f_precip,c_surface,c_core,c_matrix\n`;
  for (let k = 0; k < rec.t.length; k++) out += [rec.t[k], rec.f[k], rec.cs[k], rec.cc[k], rec.cm[k]].map(v => Number.isFinite(v) ? (+v).toPrecision(6) : '').join(',') + '\n';
  out += `# layer profile (0 = surface): MC (smoothed), McLean dilute isotherm\nlayer,c_B_MC,c_B_McLean\n`;
  for (let d = 0; d < prof.length; d++) out += [d, prof[d].toPrecision(6), ml.lay[d].toPrecision(6)].join(',') + '\n';
  if (scan.res.length) {
    out += `# C_half scan: dim=${scan.dim}, precipitate core = B with >= ${scan.nbMin} B neighbours, kT/E=${scan.T}, c_bin=${scan.cb}, C_half_bulk=${scan.Cb}; ${NREP} independent replicas per point, each ${SCAN_EQ} MCS equilibration + ${SCAN_NS} samples every ${SCAN_DT} MCS, global swaps; f = fraction of B in the largest precipitate\nR,N,C,` + [...Array(NREP).keys()].map(j => `f_rep${j + 1}`).join(',') + `,f_mean,f_se\n`;
    for (const r of scan.res) for (const v of [...r.pts].sort((a, b) => a.C - b.C)) out += [r.R, r.N, v.C.toPrecision(6), ...[...Array(NREP).keys()].map(j => Number.isFinite(v.fr[j]) ? v.fr[j].toPrecision(6) : ''), v.f.toPrecision(6), Number.isFinite(v.se) ? v.se.toPrecision(4) : ''].join(',') + '\n';
    out += `R,` + [...Array(NREP).keys()].map(j => `C_half_rep${j + 1}`).join(',') + `,C_half_mean,C_half_se,dC_half\n`;
    for (const r of scan.res) { const st = cHalfStat(r); out += [r.R, ...[...Array(NREP).keys()].map(j => Number.isFinite(st.reps[j]) ? st.reps[j].toPrecision(6) : ''), Number.isFinite(st.c) ? st.c.toPrecision(6) : '', Number.isFinite(st.se) ? st.se.toPrecision(4) : '', Number.isFinite(st.c) ? (st.c - scan.Cb).toPrecision(6) : ''].join(',') + '\n'; }
  }
  const url = URL.createObjectURL(new Blob([out], { type: 'text/csv' }));
  const a = document.createElement('a'); a.href = url; a.download = `nano_decomp_${state.dim}D_R${sim.R}.csv`; a.click(); setTimeout(() => URL.revokeObjectURL(url), 1000);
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
  dimDD = buildCustomDropdown({ options: DIM_OPTIONS, value: state.dim, onChange: v => { state.dim = +v; cancelScan(); scan.res = []; fullReset(); } });
  $('dimMount').appendChild(dimDD.element);
  $('startBtn').addEventListener('click', () => { state.running = true; scan.paused = false; updatePill(); });
  $('pauseBtn').addEventListener('click', stopAll);
  $('resetBtn').addEventListener('click', () => { cancelScan(); fullReset(); });
  $('csvBtn').addEventListener('click', exportCSV);
  $('scanBtn').addEventListener('click', startScan);
  for (const [id, key] of [['R_slider', 'Ridx'], ['C_slider', 'Cidx'], ['T_slider', 'Tidx'], ['eBB_slider', 'eBBidx'], ['eAB_slider', 'eABidx']]) {
    $(id).addEventListener('input', () => { state[key] = +$(id).value; syncControls(); });
    $(id).addEventListener('change', () => { state[key] = +$(id).value; fullReset(); });
  }
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×'; });
  // зміна способу обміну не скидає частинку: рівноважний стан той самий, змінюється лише кінетика
  document.querySelectorAll('#moveToggle button').forEach(b => b.addEventListener('click', () => { state.move = b.dataset.move; syncControls(); state.needs = true; }));
  // зміна критерію виділення: атоми лишаються, але запис вимірювань починається заново, щоб в одному ряді не змішувалися різні означення
  document.querySelectorAll('#nbToggle button').forEach(b => b.addEventListener('click', () => {
    const v = +b.dataset.nb; if (v === state.nbMin) return;
    state.nbMin = v; rec = { t: [], f: [], cs: [], cc: [], cm: [] };
    m = sim.measure(2, state.nbMin); record(); syncControls(); state.needs = true;
  }));
  document.querySelectorAll('#presetRow button').forEach(b => b.addEventListener('click', () => applyPreset(b.dataset.preset)));
  for (const [btn, cv] of [['pngMicroBtn', 'microCanvas'], ['pngTBtn', 'cGraph'], ['pngProfBtn', 'profGraph'], ['pngScanBtn', 'scanGraph'], ['pngShiftBtn', 'shiftGraph']]) $(btn).addEventListener('click', () => savePNG(cv));
  setup3D(drawMicro);
  attachInfo(); setupDocsToc();
  addEventListener('resize', () => { state.needs = true; });
}
let frame = 0;
function loop() {
  requestAnimationFrame(loop);
  if (!$('page-sim').classList.contains('active')) return;
  if (!state.running) spin3D(drawMicro);
  if (scan.running && !scan.paused) { scanStep(state.running ? 12 : 26); if (++frame % 6 === 0) { drawScan(); drawShift(); drawTable(); colorizeCaps(); } }
  if (state.running) {
    const t0 = performance.now(), budget = scan.running && !scan.paused ? 14 : 28, tEnd = sim.t + speedAmount();
    const chunk = Math.max(2000, sim.N);
    while (sim.t < tEnd - 1e-9 && performance.now() - t0 < budget) sim.run(Math.min(chunk, Math.ceil((tEnd - sim.t) * sim.N)), state.move === 'global');
    m = sim.measure(2, state.nbMin); record();
    if (is3D() && view3.auto && !view3.drag) view3.yaw += 0.004;
    redrawAll();
  } else if (state.needs) { redrawAll(); state.needs = false; }
}
bindUI();
applyPreset('dec2');
loop();

(function () {
  const btn = document.createElement('button');
  btn.type = 'button'; btn.className = 'to-top'; btn.setAttribute('aria-label', 'Нагору'); btn.innerHTML = '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 19V5"/><path d="M5 12l7-7 7 7"/></svg>';
  document.body.appendChild(btn);
  btn.addEventListener('click', () => window.scrollTo({ top: 0, behavior: 'smooth' }));
  const upd = () => btn.classList.toggle('show', window.scrollY > 700);
  window.addEventListener('scroll', upd, { passive: true }); upd();
})();
