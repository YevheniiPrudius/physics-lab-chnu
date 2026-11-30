'use strict';
/* =====================================================================
   Модель 10.1 — пори в кристалі, пересиченому вакансіями.
   Двовимірна трикутна ґратка (z = 6), вузол — атом (1) або вакансія (0).
   Енергія — сума по парах сусідніх атомів: E = −ε·N_зв'язків.
   Стрибок атома i у сусідню вакансію j (схема Gusak, Zaporozhets, Tu, Gösele,
   Phil. Mag. 85, 4445 (2005), ф. 65–66):
       p(j) = exp(−ΔE_j/kT) / (Σ_k exp(−ΔE_k/kT) + 1),  p(лишитися) = 1/(Σ + 1),
       ΔE_j = ε·(n_i − n_j + 1),
   n_i — кількість сусідів-атомів у вузлі i, n_j — у вузлі j (включно з самим i).
   Стрибок у вузол, де в атома не лишиться жодного сусіда (n_j − 1 = 0), заборонено:
   атоми не відриваються в «пару» всередині пор чи у вакуумі.
   Час: у статті кандидат вибирається з усіх атомів, 1 МКК = N_атомів спроб. Спроби на атомах
   без сусідніх вакансій нічого не змінюють, тож вибираємо лише з «рухливих» атомів (є сусідня вакансія),
   а кожна спроба додає до часу 1/N_атомів МКК — розподіл подій і масштаб часу ті самі.
   Ґратка: L стовпців × H рядків (H парне), непарні рядки зсунуті на півкроку («odd-r»),
   періодичні межі в обох напрямках.
   ===================================================================== */

let _rs = 1;
function pSeed(s) { _rs = (s >>> 0) || 1; }
function pRnd() {           // xorshift32
  _rs ^= _rs << 13; _rs >>>= 0; _rs ^= _rs >>> 17; _rs ^= _rs << 5; _rs >>>= 0;
  return _rs / 4294967296;
}

/* точна рівноважна концентрація вакансій (розчинність) для трикутного ґраткового газу:
   ґратковий газ ↔ модель Ізінга з J = ε/4, c_V = (1 − m)/2,
   m = [1 − 16u³/((1 + 3u)(1 − u)³)]^(1/8), u = exp(−4J/kT) = exp(−ε/kT) (Potts 1952),
   T_c: u = 1/3 → kT_c = ε/ln 3 ≈ 0.910ε */
function cEqExact(T) {
  const u = Math.exp(-1 / T);
  if (u >= 1 / 3) return 0.5;
  const x = 1 - 16 * u * u * u / ((1 + 3 * u) * Math.pow(1 - u, 3));
  return (1 - Math.pow(Math.max(0, x), 1 / 8)) / 2;
}
const KT_C = 1 / Math.log(3);

class Pores {
  /* opts: L, H, T (kT/ε), cv (частка вакансій у кристалі), geom: 'periodic' | 'slab',
     vac (товщина шару вакууму для slab, рядків), init: 'random' | 'pore' (одна кругла пора з nPore вакансій) */
  constructor(o) {
    this.L = o.L; this.H = o.H; this.N = o.L * o.H; this.T = o.T; this.geom = o.geom || 'periodic';
    const N = this.N, L = this.L, H = this.H;
    this.occ = new Uint8Array(N);
    this.nAt = new Uint8Array(N);
    this.nb = new Int32Array(6 * N);
    for (let y = 0; y < H; y++) for (let x = 0; x < L; x++) {
      const i = y * L + x, odd = y & 1, yu = (y - 1 + H) % H, yd = (y + 1) % H;
      const xl = (x - 1 + L) % L, xr = (x + 1) % L;
      const k = 6 * i;
      this.nb[k] = y * L + xr; this.nb[k + 1] = y * L + xl;
      if (odd) { this.nb[k + 2] = yu * L + x; this.nb[k + 3] = yu * L + xr; this.nb[k + 4] = yd * L + x; this.nb[k + 5] = yd * L + xr; }
      else { this.nb[k + 2] = yu * L + xl; this.nb[k + 3] = yu * L + x; this.nb[k + 4] = yd * L + xl; this.nb[k + 5] = yd * L + x; }
    }
    // заповнення
    this.occ.fill(1);
    this.vacRows = 0;
    if (this.geom === 'slab') {
      this.vacRows = o.vac || Math.round(H * 0.1);
      for (let y = 0; y < H; y++) if (this.isVacuumRow(y)) for (let x = 0; x < L; x++) this.occ[y * L + x] = 0;
    }
    if (o.init === 'pore' || o.init === 'grid') {
      // круглі пори з ≈ nPore вакансій: одна в центрі або k×k на рівних відстанях
      const k = o.init === 'grid' ? o.k : 1, s3 = Math.sqrt(3) / 2, W = L, Hh = H * s3;
      this.centres = [];
      for (let a = 0; a < k; a++) for (let b = 0; b < k; b++) {
        const cx = (a + 0.5) * W / k, cy = (b + 0.5) * Hh / k, list = [];
        const r0 = Math.sqrt(o.nPore / s3 / Math.PI) * 1.6 + 3;
        for (let y = Math.floor((cy - r0) / s3); y <= Math.ceil((cy + r0) / s3); y++) for (let x = Math.floor(cx - r0); x <= Math.ceil(cx + r0); x++) {
          const yy = ((y % H) + H) % H, xx = ((x % L) + L) % L, X = x + ((yy & 1) ? 0.5 : 0), Y = y * s3;
          list.push([(X - cx) ** 2 + (Y - cy) ** 2, yy * L + xx]);
        }
        list.sort((p, q) => p[0] - q[0]);
        for (let m = 0; m < o.nPore; m++) this.occ[list[m][1]] = 0;
        this.centres.push(list[0][1]);
      }
    }
    if (o.cv > 0) {
      // випадкові вакансії лише в кристалі (не у вакуумі)
      const bulk = []; for (let i = 0; i < N; i++) if (this.occ[i] && !this.isVacuumRow((i / L) | 0)) bulk.push(i);
      const nv = Math.round(o.cv * bulk.length);
      for (let k = 0; k < nv; k++) { const r = k + Math.floor(pRnd() * (bulk.length - k)); const t = bulk[r]; bulk[r] = bulk[k]; bulk[k] = t; this.occ[t] = 0; }
    }
    this.nAtoms = 0; for (let i = 0; i < N; i++) this.nAtoms += this.occ[i];
    for (let i = 0; i < N; i++) { let c = 0; for (let k = 0; k < 6; k++) c += this.occ[this.nb[6 * i + k]]; this.nAt[i] = c; }
    // список рухливих атомів
    this.mob = new Int32Array(N); this.pos = new Int32Array(N).fill(-1); this.M = 0;
    for (let i = 0; i < N; i++) this.updMob(i);
    // список вакансій (для швидкого пошуку кластерів)
    this.vac = new Int32Array(N); this.vpos = new Int32Array(N).fill(-1); this.NV = 0;
    for (let i = 0; i < N; i++) if (!this.occ[i]) { this.vpos[i] = this.NV; this.vac[this.NV++] = i; }
    this._lab = new Int32Array(N).fill(-1); this._labbed = new Int32Array(N); this._nLab = 0; this._st = new Int32Array(N);
    this.setT(o.T);
    this.t = 0; this.attempts = 0; this.jumps = 0;
    this.dyn = o.dyn || 'metro'; this.noIso = o.noIso !== false;
  }
  isVacuumRow(y) { return this.geom === 'slab' && (y < this.vacRows / 2 || y >= this.H - this.vacRows / 2); }
  setT(T) {
    this.T = T;
    this.w = new Float64Array(16);                     // exp(−ΔE/kT), ΔE = ε·(d), d = n_i − n_j + 1 ∈ [−5, 7] → індекс d + 6
    for (let d = -6; d <= 9; d++) this.w[d + 6] = Math.exp(-d / T);
  }
  /* атом перейшов з i у j: вакансія переїхала з j у i */
  moveVac(i, j) { const p = this.vpos[j]; this.vac[p] = i; this.vpos[i] = p; this.vpos[j] = -1; }
  updMob(i) {
    const m = this.occ[i] === 1 && this.nAt[i] < 6;
    const p = this.pos[i];
    if (m && p < 0) { this.pos[i] = this.M; this.mob[this.M++] = i; }
    else if (!m && p >= 0) { const last = this.mob[--this.M]; this.mob[p] = last; this.pos[last] = p; this.pos[i] = -1; }
  }
  /* nSteps спроб; повертає кількість виконаних стрибків */
  run(nAttempts, tStop = Infinity) {
    if (this.dyn === 'metro') return this.runMetro(nAttempts, tStop);
    const occ = this.occ, nAt = this.nAt, nb = this.nb, w = this.w;
    const tj = new Int32Array(6), tw = new Float64Array(6);
    let jumps = 0;
    for (let a = 0; a < nAttempts && this.M > 0; a++) {
      const dt = this.dtStep();
      if (this.t + dt > tStop) { this.t = tStop; break; }   // спостереження точно в момент tStop (геометричний розподіл без пам'яті)
      this.t += dt;
      const i = this.mob[Math.floor(pRnd() * this.M)];
      const ni = nAt[i]; let m = 0, s = 1;
      for (let k = 0; k < 6; k++) {
        const j = nb[6 * i + k];
        if (occ[j]) continue;
        const nj = nAt[j];                       // включно з атомом i
        if (this.noIso && nj <= 1) continue;     // атом лишився б без сусідів (опція)
        const ww = w[ni - nj + 1 + 6];
        tj[m] = j; tw[m] = ww; s += ww; m++;
      }
      if (m === 0) continue;
      let r = pRnd() * s, sel = -1;
      for (let q = 0; q < m; q++) { r -= tw[q]; if (r < 0) { sel = q; break; } }
      if (sel < 0) continue;                     // лишився на місці
      const j = tj[sel];
      occ[i] = 0; occ[j] = 1; this.moveVac(i, j);
      for (let k = 0; k < 6; k++) { nAt[nb[6 * i + k]]--; nAt[nb[6 * j + k]]++; }
      // оновити рухливість i, j і їхніх сусідів
      this.updMob(i); this.updMob(j);
      for (let k = 0; k < 6; k++) { this.updMob(nb[6 * i + k]); this.updMob(nb[6 * j + k]); }
      jumps++;
    }
    this.attempts += nAttempts; this.jumps += jumps;
    return jumps;
  }
  /* Час до наступної спроби на рухливому атомі.
     Вихідний процес: спроби йдуть одна за одною, кожна — випадковий атом з усіх N_ат (1 МКК = N_ат спроб);
     спроба на атомі без сусідніх вакансій нічого не змінює. Пропускаємо такі спроби точно:
     кількість спроб до першого влучання в рухливий атом — геометрична з p = M/N_ат,
     тож Δt = k/N_ат, k ≥ 1, ⟨Δt⟩ = 1/M. Сам рухливий атом після цього — рівноймовірний з M.
     Так відтворюється саме вихідний процес (з його детальною рівновагою), лише без порожніх спроб. */
  dtStep() {
    const p = this.M / this.nAtoms;
    if (p >= 1) return 1 / this.nAtoms;
    const k = 1 + Math.floor(Math.log(1 - pRnd()) / Math.log(1 - p));
    return k / this.nAtoms;
  }
  /* Метрополіс: випадковий атом (з усіх), випадковий із 6 напрямків; якщо там вакансія —
     стрибок з імовірністю min(1, exp(−ΔE/kT)). Імовірність пропозиції 1/(6N_ат) однакова для прямого
     і зворотного стрибка → детальна рівновага. Порожні спроби пропускаються через dtStep(). */
  runMetro(nAttempts, tStop = Infinity) {
    const occ = this.occ, nAt = this.nAt, nb = this.nb, w = this.w, noIso = this.noIso;
    let jumps = 0;
    for (let a = 0; a < nAttempts && this.M > 0; a++) {
      const dt = this.dtStep();
      if (this.t + dt > tStop) { this.t = tStop; break; }
      this.t += dt;
      const i = this.mob[Math.floor(pRnd() * this.M)];
      const j = nb[6 * i + Math.floor(pRnd() * 6)];
      if (occ[j]) continue;
      const nj = nAt[j];
      if (noIso && nj <= 1) continue;
      const d = nAt[i] - nj + 1;
      if (d > 0 && pRnd() >= w[d + 6]) continue;
      occ[i] = 0; occ[j] = 1; this.moveVac(i, j);
      for (let k = 0; k < 6; k++) { nAt[nb[6 * i + k]]--; nAt[nb[6 * j + k]]++; }
      this.updMob(i); this.updMob(j);
      for (let k = 0; k < 6; k++) { this.updMob(nb[6 * i + k]); this.updMob(nb[6 * j + k]); }
      jumps++;
    }
    this.attempts += nAttempts; this.jumps += jumps;
    return jumps;
  }
  /* прогін на dt МКК */
  runMCS(dt) {
    const t1 = this.t + dt;
    while (this.t < t1 && this.M > 0) this.run(Math.max(1, Math.min(20000, Math.ceil((t1 - this.t) * this.M) + 10)), t1);
  }
  /* прогін не довше ніж ms мілісекунд або до часу tStop */
  runBudget(ms, tStop) {
    const t0 = (typeof performance !== 'undefined' ? performance : Date).now();
    while (this.M > 0 && this.t < tStop) {
      this.run(Math.max(1, Math.min(20000, Math.ceil((tStop - this.t) * this.M) + 10)), tStop);
      if ((typeof performance !== 'undefined' ? performance : Date).now() - t0 > ms) break;
    }
  }
  /* кластери вакансій (зв'язність по 6 сусідах) — обхід лише вакантних вузлів.
     Повертає {lab (−1 для атомів; масив перевикористовується між викликами), size[], start[]/sites (вузли кластера k —
     sites[start[k] … start[k+1]−1]), n, vacuum (мітка зовнішнього вакууму або −1)}.
     Центри мас (кругові середні для періодичних меж) — лише для кластерів з size ≥ centresMin. */
  clusters(centresMin = Infinity) {
    const L = this.L, H = this.H, occ = this.occ, nb = this.nb, lab = this._lab, st = this._st;
    for (let k = 0; k < this._nLab; k++) lab[this._labbed[k]] = -1;
    const sites = this._labbed; let ns = 0;
    const size = [], start = []; let nl = 0;
    for (let q = 0; q < this.NV; q++) {
      const s0 = this.vac[q]; if (lab[s0] >= 0) continue;
      start.push(ns); let top = 0; st[top++] = s0; lab[s0] = nl; let n = 0;
      while (top) {
        const i = st[--top]; sites[ns++] = i; n++;
        for (let k = 0; k < 6; k++) { const j = nb[6 * i + k]; if (!occ[j] && lab[j] < 0) { lab[j] = nl; st[top++] = j; } }
      }
      size.push(n); nl++;
    }
    start.push(ns); this._nLab = ns;
    const cx = new Float64Array(nl).fill(NaN), cy = new Float64Array(nl).fill(NaN), s3 = Math.sqrt(3) / 2;
    for (let k = 0; k < nl; k++) {
      if (size[k] < centresMin) continue;
      let ax = 0, bx = 0, ay = 0, by = 0;
      for (let m = start[k]; m < start[k + 1]; m++) {
        const i = sites[m], y = (i / L) | 0, x = i - y * L, X = x + ((y & 1) ? 0.5 : 0);
        const tx = 2 * Math.PI * X / L, ty = 2 * Math.PI * y / H;
        ax += Math.cos(tx); bx += Math.sin(tx); ay += Math.cos(ty); by += Math.sin(ty);
      }
      let mx = Math.atan2(bx, ax) / (2 * Math.PI) * L; if (mx < 0) mx += L;
      let my = Math.atan2(by, ay) / (2 * Math.PI) * H; if (my < 0) my += H;
      cx[k] = mx; cy[k] = my * s3;
    }
    let vacuum = -1;
    if (this.geom === 'slab') {
      // вакуум — найбільше скупчення серед вакантних вузлів рядка 0 (середина вакуумної смуги)
      for (let x = 0; x < L; x++) { const l = lab[x]; if (l >= 0 && (vacuum < 0 || size[l] > size[vacuum])) vacuum = l; }
    }
    return { lab, size, start, sites, cx, cy, n: nl, vacuum };
  }
  nVac() { return this.N - this.nAtoms; }
}

if (typeof module !== 'undefined') module.exports = { Pores, pSeed, pRnd, cEqExact, KT_C };

'use strict';
/* Аналіз пор: кластери вакансій розміром ≥ nMin — пори; менші — «вільні» вакансії.
   Між двома аналізами (через сталий інтервал часу, задається інтерфейсом) пори зіставляються за спільними вузлами.
   Події (евристика, залежить від інтервалу між аналізами):
   — злиття: поточна пора перекривається з m ≥ 2 «справжніми» порами попереднього аналізу (такими, що колись
     мали ≥ 2·n_min вакансій) — m − 1 подій; скупчення біля порогу, що зростаються й розпадаються, не рахуються;
   — розсмоктування: «справжня» пора попереднього аналізу не перекривається з жодною поточною порою і не злилася
     з вакуумом (розчинилась у матриці або зменшилась нижче n_min);
   — поглинання поверхнею (пластина): пора з'єдналась із зовнішнім вакуумом. */
class Tracker {
  constructor(N, nMin) {
    this.N = N; this.nMin = nMin;
    this.at = new Int32Array(N).fill(-1); this.prevAt = new Int32Array(N).fill(-1);
    this.atSites = []; this.prevSites = [];
    this.prev = null; this.par = null; this.rmax = null; this.nextRep = 0; this.merges = 0; this.dissolved = 0; this.absorbed = 0; this.born = 0;
  }
  analyze(p) {
    const c = p.clusters(this.nMin), nMin = this.nMin;
    // поміняти буфери: старе «поточне» стає «попереднім»
    for (const i of this.prevSites) this.prevAt[i] = -1;
    [this.at, this.prevAt] = [this.prevAt, this.at]; this.prevSites = this.atSites;
    const at = this.at, prevAt = this.prevAt, sitesNow = [];
    const pores = []; let free = 0, poreSites = 0;
    for (let k = 0; k < c.n; k++) {
      if (k === c.vacuum) continue;
      if (c.size[k] >= nMin) {
        const id = pores.length; pores.push({ size: c.size[k], x: c.cx[k], y: c.cy[k], maxSize: c.size[k] });
        for (let m = c.start[k]; m < c.start[k + 1]; m++) { const i = c.sites[m]; at[i] = id; sitesNow.push(i); }
        poreSites += c.size[k];
      } else free += c.size[k];
    }
    this.atSites = sitesNow;
    const ev = { merges: 0, dissolved: 0, absorbed: 0, born: 0 };
    // «Родовід» пори — клас об'єднання (union–find) ідентифікаторів. Пора, що зустрілась із порою іншого класу, — злиття;
    // класи об'єднуються глобально, тож фрагменти тієї самої пори, де б вони не були, мають спільного представника,
    // і результат не залежить від порядку обходу кластерів.
    const par = this.par || (this.par = new Map()), rmax = this.rmax || (this.rmax = new Map());
    const find = r => { let q = r; while (par.get(q) !== q) q = par.get(q); while (par.get(r) !== q) { const nx = par.get(r); par.set(r, q); r = nx; } return q; };
    const newRep = size => { const r = this.nextRep++; par.set(r, r); rmax.set(r, size); return r; };
    const repNow = new Int32Array(pores.length).fill(-1);
    if (this.prev) {
      const prevRep = this.prev.rep, prevRoots = new Set(); for (const r of prevRep) prevRoots.add(find(r));
      const vacHit = new Set(); const links = pores.map(() => new Set());
      for (const i of this.prevSites) {
        const b = prevAt[i]; if (b < 0) continue;
        const a = at[i];
        if (a >= 0) links[a].add(find(prevRep[b]));
        else if (c.vacuum >= 0 && c.lab[i] === c.vacuum) vacHit.add(find(prevRep[b]));
      }
      // 1) об'єднання класів: усі корені, що потрапили в одну поточну пору, — один клас
      for (let a = 0; a < pores.length; a++) {
        if (!links[a].size) { repNow[a] = newRep(pores[a].size); ev.born++; continue; }
        let root = -1;
        for (const r0 of links[a]) {
          const r = find(r0); if (root < 0) { root = r; continue; }
          if (r === root) continue;
          // злиття двох різних класів; рахуємо, лише якщо обидва «справжні» (колись мали ≥ 2·n_min вакансій)
          if (rmax.get(r) >= 2 * nMin && rmax.get(root) >= 2 * nMin) ev.merges++;
          const keep = Math.min(r, root), drop = Math.max(r, root);
          par.set(drop, keep); rmax.set(keep, Math.max(rmax.get(keep), rmax.get(drop))); rmax.delete(drop); root = keep;
        }
        repNow[a] = root;
      }
      // 2) розміри — після всіх об'єднань
      for (let a = 0; a < pores.length; a++) { const r = find(repNow[a]); repNow[a] = r; rmax.set(r, Math.max(rmax.get(r) || 0, pores[a].size)); }
      // 3) класи, що зникли повністю
      const alive = new Set(repNow);
      for (const r0 of prevRoots) {
        const r = find(r0); if (alive.has(r)) continue;
        if ((rmax.get(r) || 0) >= 2 * nMin) { if (vacHit.has(r0) || vacHit.has(r)) ev.absorbed++; else ev.dissolved++; }
        rmax.delete(r);
      }
    } else { this.nextRep = 0; for (let a = 0; a < pores.length; a++) repNow[a] = newRep(pores[a].size); ev.born = pores.length; }
    for (let a = 0; a < pores.length; a++) pores[a].maxSize = rmax.get(repNow[a]);
    this.merges += ev.merges; this.dissolved += ev.dissolved; this.absorbed += ev.absorbed; this.born += ev.born;
    this.prev = { n: pores.length, rep: repNow };
    const vacuumSites = c.vacuum >= 0 ? c.size[c.vacuum] : 0;
    const crystal = p.N - vacuumSites;                       // вузли кристала разом з порами
    return { c, pores, at, free, cFree: free / Math.max(1, crystal - poreSites), crystal, poreSites, ev };
  }
}
if (typeof module !== 'undefined') module.exports = { Tracker };

/* ============================================================
   Модель 10.1 · Зародження, ріст і коалесценція пор у кристалі, пересиченому вакансіями
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = { p: '#7c5fb8', ost: '#0066cc', mc: '#c2410c', th: '#1d8348', dim: '#86868b', red: '#d9534f', init: '#b9b9c0' };
const CVS = [0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.16];
const LS = [128, 192, 256, 384];
const NMINS = [2, 3, 5, 8, 12];
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];          // множник темпу показу
const SPEED_BASE = 100;                                // 1× = 100 МКК на кадр
function speedAmount() { return SPEEDS[state.speedIdx] * SPEED_BASE; }

const DT_A = 5;   // інтервал між аналізами пор, МКК (сталий: від нього залежить облік злиттів і розсмоктувань)
const S3 = Math.sqrt(3) / 2;
const NFIRST = 20;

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


const GEOM_OPTIONS = [
  { value: 'periodic', label: 'Замкнений об\'єм (періодичні межі)', description: 'Вакансіям нікуди дітися: усе пересичення зрештою переходить у пори, а пори укрупнюються.' },
  { value: 'slab', label: 'Пластина з двома вільними поверхнями', description: 'Верх і низ — вакуум. Вільна поверхня — стік вакансій: біля неї пересичення падає, і пори не зароджуються або розсмоктуються — утворюється зона без пор.' }
];
const DYN_OPTIONS = [
  { value: 'metro', label: 'Метрополіс (детальна рівновага)', description: 'Випадковий атом, випадковий із 6 напрямків; стрибок у вакансію з імовірністю min(1, e^(−ΔE/kT)). Рівноважна концентрація вакансій збігається з точним розв\'язком.' },
  { value: 'gusak', label: 'Гусак та ін. (2005), ф. 65–66', description: 'Атом вибирає одну з Z + 1 подій (стрибок в одну з сусідніх вакансій або лишитися) з імовірностями p(i) = e^(−ΔEᵢ/kT)/(Σe^(−ΔEⱼ/kT) + 1). Швидша, але не задовольняє детальну рівновагу: рівноважна концентрація вакансій нижча за точну (див. документацію, розд. viii).' }
];
const PRESETS = {
  nuc: { T: 0.5, cv: 2, L: 2, geom: 'periodic', dyn: 'metro', dist: 'hist', note: 'Мале пересичення S₀ ≈ 7: спершу вакансії блукають поодинці, дрібні скупчення виникають і розпадаються, і лише згодом з\'являються стійкі пори. Час появи першої пори з n ≥ 20 — у спостереженнях. Порівняйте з «Ріст і коалесценція», де S₀ ≈ 29 і пори виникають одразу.' },
  coarse: { T: 0.5, cv: 5, L: 2, geom: 'periodic', dyn: 'metro', dist: 'hist', note: 'Велике пересичення: пори зароджуються одразу по всьому об\'єму, ростуть, поки вільних вакансій більше рівноважних, а потім укрупнюються — дрібні розсмоктуються, великі ростуть (оствальдівське дозрівання), часом сусідні пори зливаються.' },
  cold: { T: 0.38, cv: 5, L: 2, geom: 'periodic', dyn: 'metro', dist: 'hist', note: 'Низька температура: рівноважна концентрація вакансій мала (≈ 10⁻⁴), обмін вакансіями між порами через матрицю повільний, пори компактні й огранені. Порівняйте частку злиттів і нахил ⟨n⟩(t) з пресетом «Ріст і коалесценція».' },
  slab: { T: 0.5, cv: 4, L: 2, geom: 'slab', dyn: 'metro', dist: 'hist', note: 'Пластина з вільними поверхнями зверху і знизу. Поверхня — стік вакансій: біля неї пересичення швидко падає, пори там не встигають зародитися, а ті, що виникли, розсмоктуються. Профіль за глибиною (панель vi) показує зону без пор, що розширюється з часом.' },
  one: { T: 0.35, cv: 0, L: 0, geom: 'periodic', dyn: 'metro', dist: 'D', pore: 200, note: 'Одна пора без пересичення. Пора блукає: атоми переходять з одного її краю на інший, і центр пори зміщується. Кнопка «Виміряти D(R)» на панелі ii вимірює коефіцієнт дифузії пор різного розміру. Теорія: D ∝ R⁻³, коли атоми переходять уздовж краю пори, і D ∝ R⁻², коли переносяться через пору чи кристал. Вимірювання займає кілька хвилин.' }
};
const PARAM_INFO = {
  T: { title: 'kT/ε · температура', desc: 'ε — енергія зв\'язку пари сусідніх атомів. Критична температура трикутного ґраткового газу kT_c = ε/ln 3 ≈ 0.910ε; нижче неї кристал і «вакансійна фаза» (пори) співіснують. Рівноважна концентрація вакансій c_V^eq ≈ e^(−3ε/kT) при низьких T.' },
  cv: { title: 'c_V · частка вакансій на старті', desc: 'Вакансії розкидані випадково. Пересичення S₀ = c_V/c_V^eq. Надлишок понад c_V^eq має перейти в пори (у пластині — частково піти на поверхню).' },
  L: { title: 'L · розмір ґратки', desc: 'L вузлів у рядку; рядків стільки, щоб область була квадратною (крок між рядками √3/2). Більша ґратка — більше пор і менший шум, але повільніше.' },
  nmin: { title: 'n_min · поріг «пори»', desc: 'Скупчення з меншої кількості вакансій вважаються вільними вакансіями (димери, тримери…), з n ≥ n_min — порою. На динаміку не впливає, лише на статистику.' },
  speed: { title: 'Швидкість часу', desc: '1× — 100 МКК на кадр. 1 крок Монте-Карло (МКК) — у середньому одна спроба стрибка на кожен атом. Насправді кадр обмежено часом (~30 мс), тож на великих ґратках МКК за кадр може бути менше.' }
};

const state = { T: 0.5, cvIdx: 5, Lidx: 2, nminIdx: 2, speedIdx: 3, geom: 'periodic', dyn: 'metro', running: false, col: 'size', dist: 'hist', kin: 'size', needs: true, pore: 0 };
let sim = null, tracker = null, rec = null, last = null, nextA = 0, geomDD, dynDD, depthAcc = null, snaps = [];

function boxH(L) { return 2 * Math.round(L / Math.sqrt(3)); }
function rebuild() {
  pSeed(2026);
  const L = LS[state.Lidx], H = boxH(L);
  const o = { L, H, T: state.T, cv: CVS[state.cvIdx], geom: state.geom, vac: state.geom === 'slab' ? 2 * Math.round(H * 0.11) : 0, dyn: state.dyn, noIso: false };
  if (state.pore) { o.init = 'pore'; o.nPore = state.pore; o.cv = 0; }
  sim = new Pores(o);
  tracker = new Tracker(sim.N, NMINS[state.nminIdx]);
  rec = { t: [], N: [], mean: [], max: [], S: [], merges: [], diss: [], abs: [], por: [], cv0: o.cv, tFirst: NaN };
  snaps = []; depthAcc = null;
  analyze(); nextA = DT_A;
  state.needs = true;
}
function analyze() {
  last = tracker.analyze(sim);
  const ps = last.pores; let mx = 0; for (const q of ps) if (q.size > mx) mx = q.size;
  rec.t.push(sim.t); rec.N.push(ps.length); rec.mean.push(ps.length ? last.poreSites / ps.length : NaN); rec.max.push(mx);
  rec.S.push(last.cFree / cEqExact(state.T)); rec.merges.push(tracker.merges); rec.diss.push(tracker.dissolved); rec.abs.push(tracker.absorbed);
  rec.por.push(last.poreSites / Math.max(1, last.crystal));
  if (!Number.isFinite(rec.tFirst) && mx >= NFIRST) rec.tFirst = sim.t;
  if (rec.t.length > 6000) for (const k of ['t', 'N', 'mean', 'max', 'S', 'merges', 'diss', 'abs', 'por']) rec[k] = rec[k].filter((_, i) => i % 2 === 0 || i === rec[k].length - 1);
  // знімки розподілу при кожному подвоєнні часу — для перевірки автомодельності
  if (ps.length >= 8 && (!snaps.length || sim.t >= 2 * snaps[snaps.length - 1].t)) snaps.push({ t: sim.t, h: radHist(ps) });
  if (state.geom === 'slab') accDepth();
}
/* гістограма R/⟨R⟩ поточних пор, R = √(n·(√3/2)/π) — радіус круга тієї ж площі */
const HB = 30, HX = 3;
function radHist(ps) {
  const R = ps.map(q => Math.sqrt(q.size * S3 / Math.PI)), m = R.reduce((a, b) => a + b, 0) / R.length;
  const h = new Float64Array(HB); for (const r of R) { const b = Math.floor(r / m / HX * HB); if (b < HB) h[b]++; }
  for (let b = 0; b < HB; b++) h[b] /= R.length * HX / HB;
  return h;
}
/* профіль за глибиною (пластина). Глибина — від поточної поверхні в кожному стовпчику: верхня поверхня — перший
   вузол під вакуумною смугою, що не належить зовнішньому вакууму, нижня — так само знизу.
   Частка пор = вузли пор / вузли кристала в шарі (без вакууму); концентрація вільних вакансій =
   вільні вакансії / вузли матриці в шарі (без вакууму і без пор) — те саме визначення, що й для S(t). */
const DB = 3;   // ширина шару, рядків
function accDepth() {
  const L = sim.L, H = sim.H, v2 = sim.vacRows / 2, n = Math.ceil((H / 2 - v2) / DB) + 2;
  const lab = last.c.lab, vac = last.c.vacuum, at = last.at;
  const pore = new Float64Array(n), free = new Float64Array(n), crys = new Float64Array(n), matr = new Float64Array(n);
  for (let x = 0; x < L; x++) {
    let yt = v2; while (yt < H - v2 && !sim.occ[yt * L + x] && lab[yt * L + x] === vac) yt++;
    let yb = H - v2 - 1; while (yb > yt && !sim.occ[yb * L + x] && lab[yb * L + x] === vac) yb--;
    for (let y = yt; y <= yb; y++) {
      const i = y * L + x; if (!sim.occ[i] && lab[i] === vac) continue;   // вакуумна «кишеня» під навислим краєм
      const b = Math.min(n - 1, Math.floor(Math.min(y - yt, yb - y) / DB));
      crys[b]++;
      if (at[i] >= 0) { pore[b]++; continue; }
      matr[b]++; if (!sim.occ[i]) free[b]++;
    }
  }
  const P = Array.from(pore, (v, k) => crys[k] ? v / crys[k] : NaN), F = Array.from(free, (v, k) => matr[k] ? v / matr[k] : NaN);
  const a = 0.1;   // експоненційне згладжування за останніми аналізами (≈ 10 аналізів = 50 МКК)
  if (!depthAcc || depthAcc.pore.length !== n) depthAcc = { pore: P, free: F };
  else for (let k = 0; k < n; k++) {
    if (Number.isFinite(P[k])) depthAcc.pore[k] = Number.isFinite(depthAcc.pore[k]) ? depthAcc.pore[k] + a * (P[k] - depthAcc.pore[k]) : P[k];
    if (Number.isFinite(F[k])) depthAcc.free[k] = Number.isFinite(depthAcc.free[k]) ? depthAcc.free[k] + a * (F[k] - depthAcc.free[k]) : F[k];
  }
}

/* ---------- мікроструктура ---------- */
let img = null, off = null;
const C_AT = [239, 236, 230], C_FREE = [217, 83, 79], C_VAC = [52, 52, 60], C_BW = [29, 29, 31];
const P_LO = [150, 190, 235], P_HI = [40, 45, 120];
function drawMicro() {
  const cv = $('microCanvas'), L = sim.L, H = sim.H;
  const W = Math.round(cv.offsetWidth * (window.devicePixelRatio || 1)) || 600;
  const hPx = Math.round(W * (H * S3) / L);
  cv.style.aspectRatio = `${L} / ${(H * S3).toFixed(2)}`;
  if (cv.width !== W || cv.height !== hPx) { cv.width = W; cv.height = hPx; }
  if (!off || off.width !== 2 * L || off.height !== H) { off = document.createElement('canvas'); off.width = 2 * L; off.height = H; img = off.getContext('2d').createImageData(2 * L, H); }
  const d = img.data, lab = last.c.lab, at = last.at, vac = last.c.vacuum, ps = last.pores;
  let nmax = 1; for (const q of ps) nmax = Math.max(nmax, q.size);
  const n0 = tracker.nMin, lmx = Math.log(Math.max(nmax, 4 * n0) / n0);
  const pc = ps.map(q => { const f = Math.min(1, Math.log(q.size / n0) / lmx); return P_LO.map((v, k) => Math.round(v + (P_HI[k] - v) * f)); });
  for (let y = 0; y < H; y++) {
    const sh = y & 1;
    for (let x = 0; x < L; x++) {
      const i = y * L + x; let c;
      if (sim.occ[i]) c = C_AT;
      else if (lab[i] < 0) c = sim.isVacuumRow(y) ? C_VAC : (state.col === 'bw' ? C_BW : C_FREE);   // вузол звільнився після останнього аналізу
      else if (state.col === 'bw') c = lab[i] === vac ? C_VAC : C_BW;
      else if (lab[i] === vac) c = C_VAC;
      else if (at[i] >= 0) c = pc[at[i]];
      else c = C_FREE;
      for (let s = 0; s < 2; s++) { const px = (2 * x + sh + s) % (2 * L), o = 4 * (y * 2 * L + px); d[o] = c[0]; d[o + 1] = c[1]; d[o + 2] = c[2]; d[o + 3] = 255; }
    }
  }
  off.getContext('2d').putImageData(img, 0, 0);
  const ctx = cv.getContext('2d'); ctx.imageSmoothingEnabled = false; ctx.drawImage(off, 0, 0, W, hPx);
  const sw = c => `rgb(${c.join(',')})`;
  $('legend').innerHTML = state.col === 'bw'
    ? `<span><i style="background:${sw(C_AT)}"></i>атом</span><span><i style="background:${sw(C_BW)}"></i>вакансія</span>${state.geom === 'slab' ? `<span><i style="background:${sw(C_VAC)}"></i>вакуум</span>` : ''}`
    : `<span><i style="background:${sw(C_AT)}"></i>атом</span><span><i style="background:${sw(C_FREE)}"></i>вільна вакансія (скупчення &lt; ${n0})</span><span><i class="grad" style="background:linear-gradient(90deg,${sw(P_LO)},${sw(P_HI)})"></i>пора: ${n0} … ${Math.max(nmax, 4 * n0)} вакансій</span>${state.geom === 'slab' ? `<span><i style="background:${sw(C_VAC)}"></i>вакуум</span>` : ''}`;
  $('microSub').textContent = state.geom === 'slab' ? `· пластина ${L}×${H}, вільні поверхні вгорі й унизу` : `· ${L}×${H} вузлів, періодичні межі`;
  $('microCaption').innerHTML = (state.col === 'bw'
    ? 'Кожен вузол трикутної ґратки (6 сусідів) — атом або вакансія. Пора — зв\'язне скупчення вакансій.'
    : `Червоні вузли — вільні вакансії та дрібні скупчення (до ${n0 - 1} вакансій), сині — пори (зв\'язні скупчення з n ≥ ${n0} вакансій), що темніші, то більші.`)
    + (state.geom === 'slab' ? ' Темні смуги вгорі й унизу — вакуум; межа кристала з ним — вільна поверхня, що поглинає вакансії.' : ' Межі періодичні: пора, що виходить за край, продовжується з протилежного боку.');
}

/* ---------- панель ii: розподіл або D(R) ---------- */
let scan = { running: false, list: [], cur: null, res: [] };
const SCAN_N = [100, 200, 400], SCAN_K = 3, SCAN_TOT = 1e6, SCAN_DT = 1000, SCAN_WARM = 5000;
function startScan() {
  scan = { running: true, list: SCAN_N.slice(), cur: null, res: [], T: state.T, dyn: state.dyn, noIso: $('scanNoIso').checked };
  $('scanBtn').disabled = true; nextScan();
}
/* k×k пор однакового розміру на відстані ~7R одна від одної: усереднення по 9 порах зменшує шум D у 3 рази */
function nextScan() {
  if (!scan.list.length) { scan.running = false; scan.cur = null; $('scanBtn').disabled = false; state.needs = true; return; }
  const n = scan.list.shift(), R = Math.sqrt(n * S3 / Math.PI), sp = Math.max(40, Math.round(7 * R)), L = SCAN_K * sp, H = boxH(L);
  pSeed(77 + n);
  const p = new Pores({ L, H, T: scan.T, cv: 0, init: 'grid', k: SCAN_K, nPore: n, dyn: scan.dyn, noIso: scan.noIso });
  const tr = p.centres.map(i => ({ sites: [i], prev: null, pos: [0, 0], pts: [], alive: true, sz: 0 }));
  scan.cur = { n, p, L, H, tr, t0: NaN, k: 0 };
}
/* для кожної відстежуваної пори — скупчення, що найбільше перекривається з її попередніми вузлами */
function trackPores(sc) {
  const c = sc.p.clusters(5), lab = c.lab, owner = new Map();
  const res = sc.tr.map(q => {
    if (!q.alive) return -1;
    const cnt = new Map(); for (const i of q.sites) { const l = lab[i]; if (l >= 0) cnt.set(l, (cnt.get(l) || 0) + 1); }
    let best = -1, bs = 0; for (const [l, v] of cnt) if (v > bs) { bs = v; best = l; }
    return best;
  });
  res.forEach((l, j) => { if (l >= 0) owner.set(l, (owner.get(l) || 0) + 1); });
  const sitesOf = new Map(); for (const l of res) if (l >= 0) sitesOf.set(l, []);
  for (let i = 0; i < sc.p.N; i++) { const a = sitesOf.get(lab[i]); if (a) a.push(i); }
  sc.tr.forEach((q, j) => {
    const l = res[j];
    if (l < 0 || owner.get(l) > 1 || c.size[l] < sc.n / 3) { q.alive = false; return; }   // злилася з іншою або розчинилась
    q.sites = sitesOf.get(l); q.now = [c.cx[l], c.cy[l]]; q.size = c.size[l];
  });
}
function scanStep(budgetMs) {
  const sc = scan.cur; if (!sc) return;
  const t0 = performance.now();
  while (performance.now() - t0 < budgetMs) {
    if (sc.p.t < SCAN_WARM) { sc.p.runBudget(budgetMs, SCAN_WARM); if (sc.p.t >= SCAN_WARM) { trackPores(sc); for (const q of sc.tr) if (q.alive) q.prev = q.now; sc.t0 = sc.p.t; } continue; }
    const tNext = sc.t0 + (sc.k + 1) * SCAN_DT;
    sc.p.runBudget(budgetMs, tNext);
    if (sc.p.t < tNext) continue;
    sc.k++; trackPores(sc);
    const Wx = sc.L, Wy = sc.H * S3;
    for (const q of sc.tr) {
      if (!q.alive) continue;
      let dx = q.now[0] - q.prev[0], dy = q.now[1] - q.prev[1];
      dx -= Wx * Math.round(dx / Wx); dy -= Wy * Math.round(dy / Wy);
      q.pos = [q.pos[0] + dx, q.pos[1] + dy]; q.prev = q.now; q.pts.push(q.pos.slice()); q.sz += q.size;
    }
    if (sc.k * SCAN_DT >= SCAN_TOT) { finishScan(sc); nextScan(); return; }
  }
}
/* D з MSD(τ) = 4Dτ (нахил через нуль для τ ≤ 1/5 прогону): спільний — по всіх порах, і окремо для кожної пори.
   Похибка — розкид D окремих пор / √(кількість пор). Пори, що злилися з іншою або розчинились, дають свою траєкторію
   лише до цього моменту. */
function msdD(trs, maxLag) {
  let sxy = 0, sxx = 0;
  for (let lag = 1; lag <= maxLag; lag++) {
    let s2 = 0, c = 0;
    for (const P of trs) for (let k = 0; k + lag < P.length; k++) { s2 += (P[k + lag][0] - P[k][0]) ** 2 + (P[k + lag][1] - P[k][1]) ** 2; c++; }
    if (!c) continue; const tau = lag * SCAN_DT; sxy += tau * s2 / c; sxx += tau * tau;
  }
  return sxx ? sxy / sxx / 4 : NaN;
}
function finishScan(sc) {
  // R, D і похибка — з одного й того самого набору траєкторій (достатньо довгих); розмір — середній по тих самих знімках
  const maxLag = Math.floor(SCAN_TOT / SCAN_DT / 5);
  const use = sc.tr.filter(q => q.pts.length > maxLag + 1);
  if (!use.length) return;
  const trs = use.map(q => q.pts);
  const D = msdD(trs, maxLag);
  let err = NaN;
  if (use.length >= 2) {
    const Ds = trs.map(P => msdD([P], maxLag)), m = Ds.reduce((a, b) => a + b, 0) / Ds.length;
    err = Math.sqrt(Ds.reduce((a, b) => a + (b - m) ** 2, 0) / (Ds.length - 1)) / Math.sqrt(Ds.length);
  }
  let sz = 0, nSz = 0; for (const q of use) { sz += q.sz; nSz += q.pts.length; }
  const nm = sz / nSz;
  scan.res.push({ n: sc.n, nMean: nm, R: Math.sqrt(nm * S3 / Math.PI), D, err, pores: use.length, full: sc.tr.filter(q => q.alive).length });
  state.needs = true;
}
/* зважений МНК для lg D від lg R з похибками σ(ln D) = err/D: нахил і його стандартна похибка */
function fitLogLogW(res) {
  if (res.length < 2) return null;
  let S = 0, Sx = 0, Sy = 0, Sxx = 0, Sxy = 0;
  const ok = res.filter(r => Number.isFinite(r.err) && r.err > 0); if (ok.length < 2) return null;
  for (const r of ok) { const x = Math.log(r.R), y = Math.log(r.D), s = Math.max(0.03, r.err / r.D), w = 1 / (s * s); S += w; Sx += w * x; Sy += w * y; Sxx += w * x * x; Sxy += w * x * y; }
  const det = S * Sxx - Sx * Sx; if (!(det > 0)) return null;
  return { b: (S * Sxy - Sx * Sy) / det, a: (Sxx * Sy - Sx * Sxy) / det, sb: Math.sqrt(S / det) };
}
function fitLogLog(xs, ys) {
  const n = xs.length; if (n < 2) return null;
  let sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (let k = 0; k < n; k++) { const x = Math.log(xs[k]), y = Math.log(ys[k]); sx += x; sy += y; sxx += x * x; sxy += x * y; }
  const b = (n * sxy - sx * sy) / (n * sxx - sx * sx); return { b, a: (sy - b * sx) / n };
}
function drawDist() {
  const P = beginPlot($('distGraph')), { ctx, dpr } = P;
  $('scanRow').style.display = state.dist === 'D' ? '' : 'none';
  if (state.dist === 'D') {
    $('distTitle').textContent = 'дифузія однієї пори'; $('distSub').textContent = '· D від радіуса R, подвійний логарифм';
    const res = scan.res;
    const ly = res.map(r => Math.log10(r.D)), yc = ly.length ? (Math.max(...ly) + Math.min(...ly)) / 2 : -5.5;
    const A = axes(P, { xMin: Math.log10(4), xMax: Math.log10(14), yMin: Math.floor((yc - 1.25) * 4) / 4, yMax: Math.ceil((yc + 1.25) * 4) / 4, xTicks: [0.6, 0.8, 1, 1.2], xLabel: 'lg R (R у сталих ґратки)', yLabel: 'lg D, a²/МКК' });
    clip(P, A);
    const fit = fitLogLogW(res);
    if (res.length) {
      // теоретичний нахил −3 через середню точку
      const xm = res.reduce((s, r) => s + Math.log10(r.R), 0) / res.length, ym = res.reduce((s, r) => s + Math.log10(r.D), 0) / res.length;
      line(ctx, [A.o.xMin, A.o.xMax], [ym - 2 * (A.o.xMin - xm), ym - 2 * (A.o.xMax - xm)], A.X, A.Y, COL.th, 1.6 * dpr, [7 * dpr, 4 * dpr]);
      line(ctx, [A.o.xMin, A.o.xMax], [ym - 3 * (A.o.xMin - xm), ym - 3 * (A.o.xMax - xm)], A.X, A.Y, COL.mc, 1.6 * dpr, [7 * dpr, 4 * dpr]);
    }
    if (fit) { const f = x => (fit.a + fit.b * x * Math.LN10) / Math.LN10; line(ctx, [A.o.xMin, A.o.xMax], [f(A.o.xMin), f(A.o.xMax)], A.X, A.Y, COL.p, 1 * dpr, [2 * dpr, 3 * dpr]); }
    for (const r of res) {
      const x = A.X(Math.log10(r.R));
      if (Number.isFinite(r.err)) { const lo = Math.log10(Math.max(1e-12, r.D - r.err)), hi = Math.log10(r.D + r.err); ctx.strokeStyle = COL.p; ctx.lineWidth = 1.5 * dpr; ctx.beginPath(); ctx.moveTo(x, A.Y(lo)); ctx.lineTo(x, A.Y(hi)); ctx.stroke(); dot(ctx, x, A.Y(Math.log10(r.D)), 4.5 * dpr, COL.p); }
      else dot(ctx, x, A.Y(Math.log10(r.D)), 4.5 * dpr, null, COL.p, 1.5 * dpr);   // похибку не оцінити (одна траєкторія)
    }
    ctx.restore();
    if (!res.length && !scan.running) note(P, A, 'Натисніть «Виміряти D(R)»: модель по черзі запустить по 9 пор з 100, 200 і 400 вакансій (по 10⁶ МКК, разом кілька хвилин) і виміряє середній квадрат зміщення їхніх центрів.');
    const cur = scan.cur ? ` · зараз ${SCAN_K * SCAN_K} пор по ${scan.cur.n} вакансій: ${Math.min(100, Math.round(100 * scan.cur.k * SCAN_DT / SCAN_TOT))} %` : '';
    $('scanInfo').textContent = (scan.running ? 'вимірювання триває' + cur : res.length ? `виміряно ${res.length} розміри пор при kT/ε = ${f3(scan.T, 2)}` : `kT/ε = ${f3(state.T, 2)}`);
    $('distCaption').innerHTML = `Фіолетові точки — коефіцієнт дифузії центру пори D = ⟨Δr²⟩/4τ (нахил середнього квадрата зміщення за τ до 1/5 прогону, по 9 порах однакового розміру, розставлених на відстані ~7R; у розрахунок D, R і похибки йдуть ті самі траєкторії — лише довші за 1/5 прогону (траєкторія пори, що злилася чи розчинилась, обривається в цей момент): ${res.length ? res.map(r => r.pores).join(' / ') : '—'} з 9; риски — ±1σ, розкид D окремих траєкторій, поділений на √(їх кількість); порожній кружок — лише одна траєкторія, похибку не оцінити, у підгонку такі точки не входять) від радіуса R = √(n·(√3/2)/π). Пунктири проведено через середню точку з двома теоретичними нахилами (Khare, Bartelt, Einstein 1995): теракотовий пунктир — нахил −3, коли атоми переходять з одного боку пори на інший уздовж її краю; зелений пунктир — нахил −2, коли атом відривається від краю і перетинає пору або вакансія йде крізь кристал. Виміряний нахил (зважений МНК): <b>${fit ? f3(fit.b, 2) + ' ± ' + f3(fit.sb, 2) : '—'}</b>${scan.res.length ? (scan.noIso ? ' (відрив атомів у пору заборонено; вакансії в кристалі лишаються, тож це не чистий рух краєм)' : ' (відрив атомів дозволено)') : ''}. Перевірка поза сторінкою (по 9 пор, 2·10⁶ МКК, kT/ε = 0.35): з відривом нахил ≈ −2.7, без відриву ≈ −3.2 — переважає рух краєм, перенос через пору додає трохи.`
    return;
  }
  $('distTitle').textContent = 'розподіл розмірів пор'; $('distSub').textContent = '· R/⟨R⟩';
  const ps = last.pores, h = ps.length ? radHist(ps) : null;
  let ymax = 1.6; if (h) for (const v of h) ymax = Math.max(ymax, v * 1.1);
  const A = axes(P, { xMin: 0, xMax: HX, yMin: 0, yMax: ymax, xLabel: 'x = R/⟨R⟩', yLabel: 'густина ймовірності' });
  clip(P, A);
  const bw = HX / HB;
  const ref = snaps.filter(s => s.t <= sim.t / 3.5).pop();
  if (h) for (let b = 0; b < HB; b++) { if (!h[b]) continue; ctx.fillStyle = COL.p; ctx.globalAlpha = 0.55; ctx.fillRect(A.X(b * bw) + 1, A.Y(h[b]), A.X(bw) - A.X(0) - 2, A.Y(0) - A.Y(h[b])); }
  ctx.globalAlpha = 1;
  if (ref) { const xs = [], ys = []; for (let b = 0; b < HB; b++) { xs.push(b * bw, (b + 1) * bw); ys.push(ref.h[b], ref.h[b]); } line(ctx, xs, ys, A.X, A.Y, '#5f5f66', 1.4 * dpr); }
  ctx.restore();
  if (!h || ps.length < 8) note(P, A, 'Пор поки замало для гістограми.');
  $('distCaption').innerHTML = `Фіолетові стовпчики — розподіл ${ps.length} пор за радіусом R = √(n·(√3/2)/π) (круг тієї ж площі), віднесеним до середнього. ${ref ? `Сіра лінія — той самий розподіл у момент t = ${ref.t.toFixed(0)} МКК, коли пори були в ${f3(Math.sqrt(meanAt(ref.t) ? (rec.mean[rec.mean.length - 1] / meanAt(ref.t)) : NaN), 1)} раза меншими. ` : ''}Якщо укрупнення автомодельне, розподіл R/⟨R⟩ з часом не змінюється, хоча самі пори ростуть. Для оствальдівського дозрівання в 2D його форма залежить від частки пор і лише за малої частки наближається до кривої Ліфшиця–Сльозова–Вагнера, тож тут теоретичну криву не накладено.`;
}
function meanAt(t) { let k = rec.t.findIndex(x => x >= t); if (k < 0) k = rec.t.length - 1; return rec.mean[k]; }

/* ---------- панель v: кінетика ---------- */
function slopeLast(xs, ys, frac) {
  // нахил lg y від lg x на останньому відрізку, де x ≥ x_last/frac
  const n = xs.length; if (n < 5) return NaN; const x1 = xs[n - 1] / frac;
  let sx = 0, sy = 0, sxx = 0, sxy = 0, c = 0;
  for (let k = 0; k < n; k++) { if (!(xs[k] >= x1) || !(ys[k] > 0)) continue; const x = Math.log(xs[k]), y = Math.log(ys[k]); sx += x; sy += y; sxx += x * x; sxy += x * y; c++; }
  return c >= 5 ? (c * sxy - sx * sy) / (c * sxx - sx * sx) : NaN;
}
function drawKin() {
  const P = beginPlot($('kinGraph')), { ctx, dpr } = P;
  const T = [], M = [], Sv = [], Mg = [], Ds = [], Nn = [];
  for (let k = 0; k < rec.t.length; k++) if (rec.t[k] > 0) { T.push(rec.t[k]); M.push(rec.mean[k]); Sv.push(rec.S[k]); Mg.push(rec.merges[k]); Ds.push(rec.diss[k]); Nn.push(rec.N[k]); }
  if (T.length < 2) { axes(P, { xMin: 0, xMax: 1, yMin: 0, yMax: 1 }); $('kinCaption').textContent = 'Запустіть симуляцію.'; return; }
  const lx = T.map(Math.log10), x0 = Math.min(0, lx[0]), x1 = Math.max(lx[lx.length - 1], 1);
  if (state.kin === 'size') {
    $('kinSub').textContent = '· середній розмір пори ⟨n⟩, подвійний логарифм';
    const ly = M.map(v => v > 0 ? Math.log10(v) : NaN), fy = ly.filter(Number.isFinite);
    const A = axes(P, { xMin: x0, xMax: x1, yMin: Math.floor((Math.min(...fy, 1)) * 2) / 2, yMax: Math.ceil((Math.max(...fy, 1.5) + 0.2) * 2) / 2, xLabel: 'lg t, МКК', yLabel: 'lg ⟨n⟩' });
    clip(P, A);
    const xe = lx[lx.length - 1], ye = ly[ly.length - 1];
    if (Number.isFinite(ye)) {
      line(ctx, [xe - 3, xe], [ye - 3 * 2 / 3, ye], A.X, A.Y, COL.ost, 1.5 * dpr, [7 * dpr, 4 * dpr]);
      line(ctx, [xe - 3, xe], [ye - 3 * 2 / 5, ye], A.X, A.Y, COL.mc, 1.5 * dpr, [7 * dpr, 4 * dpr]);
    }
    line(ctx, lx, ly, A.X, A.Y, COL.p, 2 * dpr); ctx.restore();
    const sl = slopeLast(T, M, 4);
    $('kinCaption').innerHTML = `Фіолетова — середня кількість вакансій у порі ⟨n⟩ ∝ ⟨R²⟩. Сині пунктир — нахил 2/3: оствальдівське дозрівання в 2D (R ∝ t<sup>1/3</sup>, дрібні пори розчиняються, вакансії дифундують до великих). Теракотовий пунктир — нахил 2/5: укрупнення злиттям пор, що блукають з D ∝ R⁻³ (так приблизно рухаються пори в цій моделі, див. D(R) на панелі ii; оцінка за розмірністю: R ∝ t<sup>1/(α+2)</sup> при D ∝ R<sup>−α</sup>, тобто ⟨n⟩ ∝ t<sup>2/(α+2)</sup>). Обидві прямі проведено через останню точку. Виміряний нахил за останню чверть прогону за часом: <b>${f3(sl, 2)}</b>. На початку (зародження й ріст за рахунок пересичення) ⟨n⟩ росте інакше. Асимптотичні показники встановлюються повільно: у перевірці на ґратці 192×222 до 1.6·10⁵ МКК нахил ≈ 0.42–0.49, хоча розсмоктувань у 3–4 рази більше, ніж злиттів (панель «події»), тобто за цим (евристичним) лічильником переважає розсмоктування. Чи вийде нахил згодом на оствальдівські 2/3, на доступних часах перевірити не вдалося; у 2D за скінченної частки пор до асимптотики далеко.`;
  } else if (state.kin === 'S') {
    $('kinSub').textContent = '· пересичення вільними вакансіями';
    const ys = Sv, ymax = Math.max(2, ...ys.filter(Number.isFinite)) * 1.08;
    const A = axes(P, { xMin: x0, xMax: x1, yMin: 0, yMax: ymax, xLabel: 'lg t, МКК', yLabel: 'S = c_вільн / c_V^eq' });
    clip(P, A); hline(ctx, A, 1, COL.th, [7 * dpr, 4 * dpr], 0.9);
    line(ctx, lx, ys, A.X, A.Y, COL.p, 2 * dpr); ctx.restore();
    $('kinCaption').innerHTML = `Фіолетова — концентрація вільних вакансій (поодинокі вакансії та скупчення менші за n<sub>min</sub>, на вузол матриці без пор), віднесена до точної рівноважної c<sub>V</sub><sup>eq</sup>(T). Точна c<sub>V</sub><sup>eq</sup> — повна частка вакансій у кристалічній фазі при співіснуванні фаз у нескінченній системі (разом з дивакансіями тощо); «вільні» вакансії з порогом n<sub>min</sub> близькі до неї, бо великі скупчення в рівноважному кристалі дуже рідкісні, але не тотожні. Зелений пунктир — S = 1 (рівновага з плоскою поверхнею). На старті S₀ = ${f3(rec.cv0 / cEqExact(state.T), 1)}; вакансії йдуть у пори, і S падає. Над порами скінченного радіуса рівноважна концентрація вища (ефект Гіббса–Томсона, c(R) = c<sub>V</sub><sup>eq</sup>·exp(γΩ/kTR) у 2D), тож S наближається до 1 згори, тим ближче, що більші пори. Різниця концентрацій над малими і великими порами і є рушійною силою оствальдівського дозрівання.`;
  } else {
    $('kinSub').textContent = '· зникнення пор: злиття проти розсмоктування';
    const Ab = rec.abs.filter((_, k) => rec.t[k] > 0), ymax = Math.max(5, ...Mg, ...Ds, ...Ab) * 1.08;
    const A = axes(P, { xMin: x0, xMax: x1, yMin: 0, yMax: ymax, xLabel: 'lg t, МКК', yLabel: 'кількість подій' });
    clip(P, A); line(ctx, lx, Ds, A.X, A.Y, COL.ost, 2 * dpr); line(ctx, lx, Mg, A.X, A.Y, COL.mc, 2 * dpr); if (state.geom === 'slab') line(ctx, lx, Ab, A.X, A.Y, COL.th, 2 * dpr); ctx.restore();
    const m = Mg[Mg.length - 1], d = Ds[Ds.length - 1];
    $('kinCaption').innerHTML = `Синя лінія — наростаюча кількість пор, що розсмокталися (розчинились у матриці або зменшилися нижче порогу n<sub>min</sub>): механізм оствальдівського дозрівання. Теракотова — кількість злиттів: механізм коалесценції (сюди потрапляють і пори, що доросли одна до одної, і ті, що зустрілися, блукаючи, — модель їх не розрізняє).${state.geom === 'slab' ? ' Зелена — пори, поглинуті вільною поверхнею (з\'єдналися з вакуумом).' : ''} Зараз: ${d} розсмоктувань, ${m} злиттів (${f3(100 * m / Math.max(1, m + d), 0)} % злиттів)${state.geom === 'slab' ? `, ${Ab[Ab.length - 1] || 0} поглинуто поверхнею` : ''}. Як рахується: пори зіставляються між аналізами (кожні ${DT_A} МКК) за спільними вузлами; кожна пора несе «родовід» — клас об'єднання (union–find) ідентифікаторів, глобальний для всіх фрагментів, тож результат не залежить від порядку обходу кластерів; пора, що на мить розпалась і знову зрослася, злиттям не рахується, а зникнення шматка, поки решта пори жива, — розсмоктуванням. Враховуються лише пори, що хоч раз мали ≥ 2n<sub>min</sub> вакансій. Це евристика: при аналізі кожні 1 / 2 / 5 / 20 МКК (128×148, kT/ε = 0.5, 3000 МКК) отримано 14 / 12 / 10 / 12 злиттів і 56 / 40 / 48 / 31 розсмоктування (прогони трохи різняться й самі по собі, бо спостереження в інші моменти змінює послідовність випадкових чисел).`;
  }
}

/* ---------- панель vi: профіль за глибиною ---------- */
function drawDepth() {
  const P = beginPlot($('depthGraph')), { ctx, dpr } = P;
  if (state.geom !== 'slab' || !depthAcc) {
    // у замкненому об'ємі профілю немає — показуємо кількість пор N(t)
    $('depthTitle').textContent = 'кількість пор'; $('depthSub').textContent = '· N(t), подвійний логарифм';
    const T = [], Nn = []; for (let k = 0; k < rec.t.length; k++) if (rec.t[k] > 0 && rec.N[k] > 0) { T.push(rec.t[k]); Nn.push(rec.N[k]); }
    if (T.length < 2) { axes(P, { xMin: 0, xMax: 1, yMin: 0, yMax: 1 }); $('depthCaption').textContent = 'Запустіть симуляцію.'; return; }
    const lx = T.map(Math.log10), ly = Nn.map(Math.log10);
    const A = axes(P, { xMin: Math.min(0, lx[0]), xMax: Math.max(1, lx[lx.length - 1]), yMin: Math.floor(Math.min(...ly) * 2) / 2 - 0.25, yMax: Math.ceil(Math.max(...ly) * 2) / 2 + 0.25, xLabel: 'lg t, МКК', yLabel: 'lg N' });
    clip(P, A);
    const xe = lx[lx.length - 1], ye = ly[ly.length - 1];
    line(ctx, [xe - 3, xe], [ye + 3 * 2 / 3, ye], A.X, A.Y, COL.ost, 1.5 * dpr, [7 * dpr, 4 * dpr]);
    line(ctx, [xe - 3, xe], [ye + 3 * 2 / 5, ye], A.X, A.Y, COL.mc, 1.5 * dpr, [7 * dpr, 4 * dpr]);
    line(ctx, lx, ly, A.X, A.Y, COL.p, 2 * dpr); ctx.restore();
    const sl = slopeLast(T, Nn, 4);
    $('depthCaption').innerHTML = `Фіолетова — кількість пор N(t). Коли пересичення вичерпано, вакансій у порах майже стільки ж, скільки на старті, тож N ≈ (усі вакансії)/⟨n⟩ і спадає з тим самим показником, з яким росте ⟨n⟩. Сині пунктир — нахил −2/3 (оствальдівське дозрівання), теракотовий — −2/5 (злиття пор, що блукають з D ∝ R⁻³). Виміряний нахил за останню чверть прогону: <b>${f3(sl, 2)}</b>. У пластині з вільними поверхнями тут показано профіль пор за глибиною.`;
    return;
  }
  $('depthTitle').textContent = 'профіль за глибиною'; $('depthSub').textContent = '· відстань від поверхні';
  // шари, що є в обох поверхонь (останній — центр пластини, буває неповним) — лише з даними
  let n = depthAcc.pore.length; while (n > 1 && !Number.isFinite(depthAcc.pore[n - 1])) n--; n = Math.max(1, n - 1);
  const xs = [...Array(n)].map((_, k) => (k + 0.5) * DB * S3);
  const cq = cEqExact(state.T), fr = depthAcc.free.slice(0, n).map(v => v / cq), por = depthAcc.pore.slice(0, n).map(v => Number.isFinite(v) ? v : 0);
  const pm = Math.max(0.02, ...por) * 1.15, fm = Math.max(2, ...fr.filter(Number.isFinite)) * 1.1;
  const A = axes(P, { xMin: 0, xMax: xs[n - 1] + DB * S3 / 2, yMin: 0, yMax: pm, xLabel: 'відстань від поточної поверхні, a', yLabel: 'частка вузлів у порах' });
  clip(P, A);
  for (let k = 0; k < n; k++) { const x = (k) * DB * S3; ctx.fillStyle = COL.p; ctx.globalAlpha = 0.5; ctx.fillRect(A.X(x) + 1, A.Y(por[k]), A.X(DB * S3) - A.X(0) - 2, A.Y(0) - A.Y(por[k])); }
  ctx.globalAlpha = 1;
  // вільні вакансії — на правій шкалі (у тих самих пікселях: y' = S·pm/fm)
  line(ctx, xs, fr.map(v => v * pm / fm), A.X, A.Y, COL.red, 2 * dpr);
  hline(ctx, A, pm / fm, COL.th, [6 * dpr, 4 * dpr], 0.8);
  ctx.restore();
  // підпис правої шкали
  ctx.fillStyle = COL.red; ctx.font = `${10 * dpr}px Inter,sans-serif`; ctx.textAlign = 'right'; ctx.textBaseline = 'top';
  ctx.fillText(`S = c/c_eq, шкала 0…${f3(fm, 1)}`, A.W - A.pR - 4 * dpr, A.pT + 4 * dpr);
  // ширина зони без пор: перший шар, де частка в порах > 10 % від середньої в глибині
  const deep = por.slice(Math.floor(n / 2)), avg = deep.reduce((a, b) => a + b, 0) / Math.max(1, deep.length);
  let dz = NaN; if (avg > 0) { const k = por.findIndex(v => v > 0.1 * avg); dz = k >= 0 ? k * DB * S3 : NaN; }
  rec.dz = dz;
  $('depthCaption').innerHTML = `Фіолетові стовпчики — частка вузлів, що належать порам, у шарах завтовшки ${f3(DB * S3, 1)}a на різній відстані від поточної вільної поверхні (у кожному стовпчику ґратки — від першого вузла під вакуумом; поверхня відступає, бо поглинає вакансії), усереднено по обох поверхнях і останніх ~10 аналізах; частка рахується від вузлів кристала в шарі. Червона лінія — пересичення вільними вакансіями S = c/c<sub>V</sub><sup>eq</sup> (права шкала), де c — частка вільних вакансій серед вузлів матриці шару (без пор і вакууму), як і в S(t), зелений пунктир — S = 1. Поверхня поглинає вакансії, тому біля неї S ≈ 1 і пори не зароджуються, а ті, що виникли, розчиняються — утворюється <b>зона без пор</b>. Зараз її ширина ≈ <b>${Number.isFinite(dz) ? f3(dz, 0) + 'a' : '—'}</b> (до першого шару, де частка пор перевищує 10 % від середньої в глибині); з часом вона росте, бо поверхня продовжує «висмоктувати» вакансії з дедалі глибших пор.`;
}

/* ---------- спостереження ---------- */
function updateStats() {
  const cq = cEqExact(state.T), ps = last.pores;
  let mx = 0; for (const q of ps) mx = Math.max(mx, q.size);
  $('st_t').textContent = sim.t < 100 ? sim.t.toFixed(1) : Math.round(sim.t).toLocaleString('uk-UA');
  $('st_N').textContent = ps.length;
  $('st_ceq').textContent = cq.toExponential(2);
  $('st_S').textContent = `${f3(rec.cv0 / cq, 1)} → ${f3(last.cFree / cq, 2)}`;
  $('st_n').textContent = ps.length ? `${f3(last.poreSites / ps.length, 1)} · ${mx}` : '—';
  $('st_por').textContent = `${f3(100 * last.poreSites / Math.max(1, last.crystal), 2)} % · ${f3(100 * last.poreSites / Math.max(1, last.poreSites + last.free), 0)} %`;
  $('st_ev').textContent = `${tracker.merges} · ${tracker.dissolved}`;
  $('st_first').textContent = Number.isFinite(rec.tFirst) ? (rec.tFirst < 100 ? rec.tFirst.toFixed(1) : Math.round(rec.tFirst)) : '—';
  const parts = [];
  parts.push(`T/T<sub>c</sub> = ${f3(state.T / KT_C, 3)} (kT<sub>c</sub> = ε/ln 3 ≈ 0.910ε). Точна рівноважна концентрація вакансій — з розв\'язку Поттса (1952) для трикутної моделі Ізінга; вона ж визначає пересичення S.`);
  parts.push(`Вакансій усього ${sim.nVac() - (last.c.vacuum >= 0 ? last.c.size[last.c.vacuum] : 0)}: у порах — ${last.poreSites}, вільних (скупчення &lt; ${tracker.nMin}) — ${last.free}. «Пористість» — частка вузлів кристала, зайнятих порами; другий відсоток — частка вакансій, що вже зібралися в пори.`);
  if (state.dyn === 'gusak') parts.push('<b>Схема Гусака та ін. (2005):</b> не задовольняє детальну рівновагу, тож фактична рівноважна концентрація вакансій нижча за c<sub>V</sub><sup>eq</sup> (на 14 % при kT/ε = 0.5 і на 44 % при 0.8, див. розд. viii документації); S(t) тоді прямує не до 1, а до меншого значення.');
  if (state.T > 0.75) parts.push('Близько до T<sub>c</sub>: межі пор розмиті, «пори» і флуктуації важко розрізнити.');
  if (state.geom === 'slab' && Number.isFinite(rec.dz)) parts.push(`Ширина зони без пор ≈ ${f3(rec.dz, 0)}a.`);
  $('st_extra').innerHTML = parts.join('<br>');
  $('progressLine').innerHTML = `t = ${sim.t.toFixed(1)} МКК · стрибків: ${sim.jumps.toLocaleString('uk-UA')} · рухливих атомів: ${sim.M}`;
}

/* ---------- службове ---------- */
function updatePill() { const p = $('statusPill'); p.classList.toggle('ready', state.running); $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE'; }
const CAP_IDS = ['microCaption', 'distCaption', 'kinCaption', 'depthCaption'];
const CW = '[а-яіїєґ]*';
const CAP_RULES = [
  [new RegExp(`(?<![а-яіїєґ])[Сс]ин(?:ій|я|і|іх|ю|ього)(?![а-яіїєґ])`, 'g'), COL.ost],
  [new RegExp(`(?<![а-яіїєґ])[Фф]іолетов${CW}`, 'g'), COL.p],
  [new RegExp(`(?<![а-яіїєґ])[Тт]еракотов${CW}`, 'g'), COL.mc],
  [new RegExp(`(?<![а-яіїєґ])[Зз]елен${CW}`, 'g'), COL.th],
  [new RegExp(`(?<![а-яіїєґ])[Чч]ервон${CW}`, 'g'), COL.red],
  [new RegExp(`(?<![а-яіїєґ])[Сс]ір${CW}`, 'g'), '#5f5f66']
];
const CAP_NOUN = ' (?:пунктир|точки|крива|лінії|лінія|стовпчики|вертикаль|прямі|пряма|вузли)';
function colorizeText(txt) { for (const [re, col] of CAP_RULES) txt = txt.replace(new RegExp(re.source + `(${CAP_NOUN})?`, 'g'), m => `<span class="cw" style="color:${col}">${m}</span>`); return txt; }
function colorizeCaps() { for (const id of CAP_IDS) { const el = $(id); if (!el || el.innerHTML === el._done) continue; el.innerHTML = el.innerHTML.replace(/(<[^>]+>)|([^<]+)/g, (m, tag, txt) => tag ? tag : colorizeText(txt)); el._done = el.innerHTML; } }
function redrawAll() { drawMicro(); drawDist(); drawKin(); drawDepth(); updateStats(); colorizeCaps(); }

function syncControls() {
  geomDD.setValue(state.geom); dynDD.setValue(state.dyn);
  $('T_slider').value = state.T; $('T_val').textContent = `${f3(state.T, 2)} · T/T_c = ${f3(state.T / KT_C, 2)}`;
  $('cv_slider').value = state.cvIdx;
  $('cv_val').textContent = state.pore ? `0 (одна пора, ${state.pore})` : `${f3(100 * CVS[state.cvIdx], 1)} % · S₀ = ${f3(CVS[state.cvIdx] / cEqExact(state.T), 1)}`;
  $('L_slider').value = state.Lidx; $('L_val').textContent = `${LS[state.Lidx]} × ${boxH(LS[state.Lidx])}`;
  $('nmin_slider').value = state.nminIdx; $('nmin_val').textContent = NMINS[state.nminIdx];
  $('speed_slider').value = state.speedIdx; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×';
  document.querySelectorAll('#presetRow button').forEach(b => { const p = PRESETS[b.dataset.preset]; b.classList.toggle('active', p.T === state.T && p.cv === state.cvIdx && p.L === state.Lidx && p.geom === state.geom && (p.pore || 0) === state.pore && p.dyn === state.dyn); });
  for (const [id, key] of [['colToggle', 'col'], ['distToggle', 'dist'], ['kinToggle', 'kin']]) document.querySelectorAll(`#${id} button`).forEach(x => x.classList.toggle('active', x.dataset.view === state[key]));
}
function stopAll() { state.running = false; state.needs = true; updatePill(); }
function fullReset() {
  stopAll();
  if (scan.running) { scan.running = false; scan.cur = null; scan.list = []; $('scanBtn').disabled = false; }   // скидання зупиняє і вимірювання D(R)
  rebuild(); syncControls();
}
function applyPreset(k) {
  const p = PRESETS[k];
  Object.assign(state, { T: p.T, cvIdx: p.cv, Lidx: p.L, geom: p.geom, dyn: p.dyn, dist: p.dist, pore: p.pore || 0 });
  if (k === 'one') state.kin = 'size';
  fullReset(); $('modeNote').textContent = p.note;
}
function exportCSV() {
  let out = `# model 10.1 pores MC: triangular lattice ${sim.L}x${sim.H}, kT/eps=${state.T}, cV0=${rec.cv0}, geometry=${state.geom}, dynamics=${state.dyn}, n_min=${tracker.nMin}, cV_eq_exact=${cEqExact(state.T)}\nt_MCS,N_pores,mean_n,max_n,S_free,merges,dissolved,absorbed_by_surface,porosity\n`;
  for (let k = 0; k < rec.t.length; k++) out += [rec.t[k], rec.N[k], rec.mean[k], rec.max[k], rec.S[k], rec.merges[k], rec.diss[k], rec.abs[k], rec.por[k]].map(v => Number.isFinite(+v) ? (+v).toPrecision(6) : '').join(',') + '\n';
  if (scan.res.length) { out += `# pore diffusion at kT/eps=${scan.T}, dynamics=${scan.dyn}, no_detachment_into_pore=${scan.noIso}, ${SCAN_K * SCAN_K} pores per size, ${SCAN_TOT} MCS\nn_start,n_mean,R,D_a2_per_MCS,D_err,trajectories_used\n`; for (const r of scan.res) out += [r.n, r.nMean, r.R, r.D, r.err, r.pores].map(v => Number.isFinite(+v) ? (+v).toPrecision(6) : '').join(',') + '\n'; }
  if (depthAcc) { out += `# depth profile (slab): depth_a,pore_fraction,S_free\n`; depthAcc.pore.forEach((v, k) => { out += [((k + 0.5) * DB * S3).toFixed(2), v.toPrecision(5), (depthAcc.free[k] / cEqExact(state.T)).toPrecision(5)].join(',') + '\n'; }); }
  const url = URL.createObjectURL(new Blob([out], { type: 'text/csv' }));
  const a = document.createElement('a'); a.href = url; a.download = `pores_${state.geom}_T${state.T}.csv`; a.click(); setTimeout(() => URL.revokeObjectURL(url), 1000);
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
  geomDD = buildCustomDropdown({ options: GEOM_OPTIONS, value: state.geom, onChange: v => { state.geom = v; state.pore = 0; fullReset(); } });
  $('geomMount').appendChild(geomDD.element);
  dynDD = buildCustomDropdown({ options: DYN_OPTIONS, value: state.dyn, onChange: v => { state.dyn = v; fullReset(); } });
  $('dynMount').appendChild(dynDD.element);
  $('startBtn').addEventListener('click', () => { state.running = true; updatePill(); });
  $('pauseBtn').addEventListener('click', stopAll);
  $('resetBtn').addEventListener('click', fullReset);
  $('csvBtn').addEventListener('click', exportCSV);
  $('scanBtn').addEventListener('click', startScan);
  $('T_slider').addEventListener('input', () => { state.T = +$('T_slider').value; syncControls(); });
  $('T_slider').addEventListener('change', () => { state.T = +$('T_slider').value; fullReset(); });
  $('cv_slider').addEventListener('input', () => { state.cvIdx = +$('cv_slider').value; state.pore = 0; syncControls(); });
  $('cv_slider').addEventListener('change', () => { state.cvIdx = +$('cv_slider').value; state.pore = 0; fullReset(); });
  $('L_slider').addEventListener('input', () => { $('L_val').textContent = `${LS[+$('L_slider').value]} × ${boxH(LS[+$('L_slider').value])}`; });
  $('L_slider').addEventListener('change', () => { state.Lidx = +$('L_slider').value; fullReset(); });
  $('nmin_slider').addEventListener('input', () => { state.nminIdx = +$('nmin_slider').value; $('nmin_val').textContent = NMINS[state.nminIdx]; });
  $('nmin_slider').addEventListener('change', () => { state.nminIdx = +$('nmin_slider').value; fullReset(); });
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×'; });
  for (const [id, key] of [['colToggle', 'col'], ['distToggle', 'dist'], ['kinToggle', 'kin']])
    document.querySelectorAll(`#${id} button`).forEach(b => b.addEventListener('click', () => { document.querySelectorAll(`#${id} button`).forEach(x => x.classList.toggle('active', x === b)); state[key] = b.dataset.view; state.needs = true; }));
  document.querySelectorAll('#presetRow button').forEach(b => b.addEventListener('click', () => applyPreset(b.dataset.preset)));
  for (const [btn, cv] of [['pngMicroBtn', 'microCanvas'], ['pngDistBtn', 'distGraph'], ['pngKinBtn', 'kinGraph'], ['pngDepthBtn', 'depthGraph']]) $(btn).addEventListener('click', () => savePNG(cv));
  attachInfo(); setupDocsToc();
  addEventListener('resize', () => { state.needs = true; });
}
let frame = 0;
function loop() {
  requestAnimationFrame(loop);
  if (!$('page-sim').classList.contains('active')) return;
  if (scan.running) { scanStep(state.running ? 14 : 26); if (++frame % 4 === 0) { drawDist(); colorizeCaps(); } }
  if (state.running) {
    const t0 = performance.now(), tEnd = sim.t + speedAmount(), budget = scan.running ? 14 : 28;
    while (sim.t < tEnd && sim.M > 0) {
      const left = budget - (performance.now() - t0); if (left <= 0) break;
      sim.runBudget(left, Math.min(tEnd, nextA));
      if (sim.t >= nextA) { analyze(); nextA += DT_A; }
    }
    if (sim.M === 0) stopAll();
    redrawAll();
  } else if (state.needs) { redrawAll(); state.needs = false; }
}
bindUI();
applyPreset('coarse');
loop();

(function () {
  const btn = document.createElement('button');
  btn.type = 'button'; btn.className = 'to-top'; btn.setAttribute('aria-label', 'Нагору'); btn.innerHTML = '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 19V5"/><path d="M5 12l7-7 7 7"/></svg>';
  document.body.appendChild(btn);
  btn.addEventListener('click', () => window.scrollTo({ top: 0, behavior: 'smooth' }));
  const upd = () => btn.classList.toggle('show', window.scrollY > 700);
  window.addEventListener('scroll', upd, { passive: true }); upd();
})();
