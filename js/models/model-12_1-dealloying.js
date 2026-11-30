'use strict';
/* ============================================================
   ЯДРО МОДЕЛІ 12.1 · СЕЛЕКТИВНЕ РОЗЧИНЕННЯ (DEALLOYING) Ag–Au
   Модель Ерлебахера (Erlebacher et al. 2001; Erlebacher 2004;
   McCue et al. 2012): ГЦК-ґратка, кожен вузол — Ag, Au або порожній
   (електроліт). Події кінетичного Монте-Карло без відмов:
     • дифузія (Ag і Au): атом з n зайнятими сусідами стрибає в
       порожній сусідній вузол з частотою k_D(n) = ν_D exp(−n E_B / k_BT)
       (на кожен дозволений напрямок; дозволено лише вузли, що мають
       ще хоча б одного сусіда, — атом не відривається в розчин);
     • розчинення (лише Ag): k_E(n) = ν_E exp(−(n E_B − φ) / k_BT).
   Параметри за замовчуванням (McCue et al., PRL 108, 225503, 2012):
   ν_D = 10¹³ с⁻¹, ν_E = 10⁴ с⁻¹, E_B = 0.15 еВ, T = 300 K.
   Ґратка: кубічна сітка M³ у одиницях a/2, вузли ГЦК — (x+y+z) парне.
   ============================================================ */
function makeRNG(seed) {
  let a = 0x9E3779B9, b = 0x243F6A88, c = 0xB7E15162, d = (seed >>> 0) || 1;
  const f = () => { const t = (((a + b) | 0) + d) | 0; d = (d + 1) | 0; a = b ^ (b >>> 9); b = (c + (c << 3)) | 0; c = (c << 21) | (c >>> 11); c = (c + t) | 0; return (t >>> 0) / 4294967296; };
  for (let i = 0; i < 15; i++) f();
  return f;
}
const KB = 8.617333262e-5;                          // еВ/К
const NB12 = [[1, 1, 0], [1, -1, 0], [-1, 1, 0], [-1, -1, 0], [1, 0, 1], [1, 0, -1], [-1, 0, 1], [-1, 0, -1], [0, 1, 1], [0, 1, -1], [0, -1, 1], [0, -1, -1]];
const EMPTY = 0, AG = 1, AU = 2, FIX = 3;            // FIX — нерухома основа плівки

class Dealloy {
  /* o: { geom:'particle'|'film', R (радіус у міжатомних відстанях), Lf, Hf (плівка, у a), cAg, phi (еВ), EB, T, nuD, nuE, seed } */
  init(o) {
    const rnd = this.rnd = makeRNG(o.seed || 1);
    this.geom = o.geom; this.EB = o.EB ?? 0.15; this.T = o.T ?? 300; this.nuD = o.nuD ?? 1e13; this.nuE = o.nuE ?? 1e4;
    this.kT = KB * this.T; this.phi = o.phi ?? 0.975; this.maxDissN = o.maxDissN ?? 11;   // розчинення дозволено при n ≤ maxDissN
    this.openOnly = o.openOnly ?? true;                 // розчиняється лише Ag, що має порожнього сусіда, з'єднаного з електролітом
    this.meta = { ...o };                               // параметри цього прогону (для експорту)
    // грань вільної поверхні плівки: (001) — кубічна сітка з кроком a/2 (вузли ГЦК — парна сума координат);
    // (111) — шари щільного пакування ABC, по одному вузлу на клітинку (col, row, l)
    this.orient = o.geom === 'film' && o.orient === '111' ? '111' : '001';
    this.odd = this.orient === '111' ? 0 : 1;          // маска парності: у (111) кожна клітинка — вузол
    if (this.orient === '111') return this._init111(o, rnd);
    let Mx, My, Mz;
    if (o.geom === 'film') { Mx = My = 2 * o.Lf; Mz = 2 * o.Hf + 8; this.perXY = true; }
    else { const Rh = o.R * Math.SQRT2; Mx = My = Mz = 2 * Math.ceil(Rh) + 8; this.perXY = false; }
    this.Mx = Mx; this.My = My; this.Mz = Mz; this.M = Mx * My * Mz; this.R0h = (o.R || 0) * Math.SQRT2;
    this.ext = [Mx, My, Mz]; this.layerA = 0.5; this.surf0 = o.geom === 'film' ? o.Hf : 0; this.surfTop = o.geom === 'film' ? o.Hf - 0.5 : 0;   // розміри комірки (у a/2), товщина шару z (у a), початкова висота поверхні плівки (у a)
    const M = this.M; this.s = new Uint8Array(M); this.cnt = new Uint8Array(M);
    // список сусідів кожної клітинки (−1 — за межею)
    this.NB = new Int32Array(M * 12).fill(-1);
    for (let z = 0; z < Mz; z++) for (let y = 0; y < My; y++) for (let x = 0; x < Mx; x++) {
      const i = x + Mx * (y + My * z); if ((x + y + z) & 1) continue;
      for (let k = 0; k < 12; k++) {
        let X = x + NB12[k][0], Y = y + NB12[k][1], Z = z + NB12[k][2];
        if (this.perXY) { X = (X + Mx) % Mx; Y = (Y + My) % My; } else if (X < 0 || Y < 0 || X >= Mx || Y >= My) continue;
        if (Z < 0 || Z >= Mz) continue;
        this.NB[i * 12 + k] = X + Mx * (Y + My * Z);
      }
    }
    // заповнення
    let nAg = 0, nAu = 0;
    const cx = Mx / 2, cy = My / 2, cz = Mz / 2, Rh2 = (o.R * Math.SQRT2) ** 2;
    for (let z = 0; z < Mz; z++) for (let y = 0; y < My; y++) for (let x = 0; x < Mx; x++) {
      if ((x + y + z) & 1) continue; const i = x + Mx * (y + My * z); let inside;
      if (o.geom === 'film') inside = z < 2 * o.Hf; else inside = (x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2 <= Rh2;
      if (!inside) continue;
      if (o.geom === 'film' && z < 2) { this.s[i] = FIX; continue; }
      if (rnd() < o.cAg) { this.s[i] = AG; nAg++; } else { this.s[i] = AU; nAu++; }
    }
    this.nAg0 = nAg; this.nAu0 = nAu; this.nAg = nAg; this.nAu = nAu;
    for (let i = 0; i < M; i++) if (this.s[i]) for (let k = 0; k < 12; k++) { const j = this.NB[i * 12 + k]; if (j >= 0) this.cnt[j]++; }
    // n-кратний шлях (BKL): клас події = (сорт, координація n, кількість дозволених напрямків m);
    // частота класу — точна, тож сума частот не накопичує похибки
    // відкриті порожні вузли (з'єднані з «резервуаром» — межею комірки або простором над плівкою); підтримуються точно після кожної події
    this.resv = new Uint8Array(M); this.openE = new Uint8Array(M);
    for (let z = 0, i = 0; z < Mz; z++) for (let y = 0; y < My; y++) for (let x = 0; x < Mx; x++, i++) { if ((x + y + z) & 1) continue;
      this.resv[i] = o.geom === 'film' ? (z >= Mz - 2 ? 1 : 0) : (x < 2 || y < 2 || z < 2 || x >= Mx - 2 || y >= My - 2 || z >= Mz - 2 ? 1 : 0); }
    this.computeOpen();
    return this._initTail();
  }
  /* Плівка з вільною гранню (111). Вузол ГЦК у кубічних координатах (у a/2, парна сума) r = l·(1,1,0) + i·(1,−1,0) + j·(1,0,−1):
     l = (x+y+z)/2 — номер шару (111), i, j — координати в шарі (трикутна ґратка). Періодичність уздовж A = Na·(1,−1,0) ∥ [1̄10]
     і B = Nb·(1,1,−2) ∥ [11̄2] (B = −Nb·a₁ + 2Nb·a₂, тож (i, j) ≡ (i − Nb, j + 2Nb)); клітинка (col, row, l), row = j mod 2Nb,
     col = (i + ⌊row/2⌋) mod Na. Сусіди — ті самі 12 векторів NB12 у тому самому порядку, тож shellAdj лишається чинним. */
  _init111(o, rnd) {
    const Lf = o.Lf, Na = Math.max(6, Math.round(Math.SQRT2 * Lf)), Nb = Math.max(3, Math.round(Lf * Math.sqrt(2 / 3))), H = Math.max(6, Math.round(Math.sqrt(3) * o.Hf));
    const Mx = Na, My = 2 * Nb, Mz = H + 7;
    this.perXY = true; this.Mx = Mx; this.My = My; this.Mz = Mz; this.M = Mx * My * Mz; this.R0h = 0;
    this.ext = [Na * Math.SQRT2, Nb * Math.sqrt(6), Mz * 2 / Math.sqrt(3)]; this.layerA = 1 / Math.sqrt(3); this.surf0 = H / Math.sqrt(3); this.surfTop = (H - 1) / Math.sqrt(3);   // висота центру верхнього шару сплаву, у a
    const M = this.M; this.s = new Uint8Array(M); this.cnt = new Uint8Array(M);
    this.NB = new Int32Array(M * 12).fill(-1);
    const md = (a, n) => ((a % n) + n) % n;
    const idx = (x, y, z) => {                        // кубічні координати → номер клітинки (або −1 поза шарами)
      const l = (x + y + z) / 2; if (l < 0 || l >= Mz) return -1;
      let i = l - y; const j = -z, row = md(j, My); i += ((j - row) / My) * Nb;
      return md(i + (row >> 1), Mx) + Mx * (row + My * l);
    };
    for (let l = 0; l < Mz; l++) for (let row = 0; row < My; row++) for (let col = 0; col < Mx; col++) {
      const i = col - (row >> 1), j = row, x = l + i + j, y = l - i, z = -j, c = col + Mx * (row + My * l);
      for (let k = 0; k < 12; k++) this.NB[c * 12 + k] = idx(x + NB12[k][0], y + NB12[k][1], z + NB12[k][2]);
    }
    let nAg = 0, nAu = 0;
    for (let l = 0, c = 0; l < Mz; l++) for (let q = 0; q < Mx * My; q++, c++) {
      if (l >= H) continue;
      if (l < 2) { this.s[c] = FIX; continue; }        // два нижні шари — нерухома основа
      if (rnd() < o.cAg) { this.s[c] = AG; nAg++; } else { this.s[c] = AU; nAu++; }
    }
    this.nAg0 = nAg; this.nAu0 = nAu; this.nAg = nAg; this.nAu = nAu;
    for (let i = 0; i < M; i++) if (this.s[i]) for (let k = 0; k < 12; k++) { const j = this.NB[i * 12 + k]; if (j >= 0) this.cnt[j]++; }
    this.resv = new Uint8Array(M); this.openE = new Uint8Array(M);
    for (let c = (Mz - 2) * Mx * My; c < M; c++) this.resv[c] = 1;   // два верхні шари — електроліт
    this.computeOpen();
    return this._initTail();
  }
  /* координати вузла (клітинка x, y, z) у декартовій системі комірки, в одиницях a/2: (001) — самі клітинки; (111) — x ∥ [1̄10], y ∥ [11̄2], z ∥ [111] */
  xyz(x, y, z, out) {
    if (this.odd) { out[0] = x; out[1] = y; out[2] = z; return out; }
    const My = this.My, yy = (y + 2 * z / 3) % My;
    out[0] = Math.SQRT2 * (x + (y & 1) / 2); out[1] = Math.sqrt(6) / 2 * yy; out[2] = 2 * z / Math.sqrt(3); return out;
  }
  _initTail() {
    const M = this.M;
    this.shellAdj = new Uint16Array(12);                // які вузли першої координаційної сфери — сусіди між собою
    for (let a = 0; a < 12; a++) for (let b = 0; b < 12; b++) { const d = [0, 1, 2].map(q => NB12[a][q] - NB12[b][q]); if (NB12.some(v => v[0] === d[0] && v[1] === d[1] && v[2] === d[2])) this.shellAdj[a] |= 1 << b; }
    this.vis = new Uint32Array(M); this.visC = new Int8Array(M); this.vtag = 0; this._flips = [];
    // сорт класу: 0 — Ag, що може розчинитися; 1 — Au; 2 — Ag без контакту з відкритим електролітом (лише стрибки)
    this.NC = 3 * 13 * 13; this.cls = new Int16Array(M).fill(-1); this.pos = new Int32Array(M);
    this.lists = Array.from({ length: this.NC }, () => []); this.crate = new Float64Array(this.NC); this.ccount = new Int32Array(this.NC);
    this.stamp = new Uint32Array(M); this.tag = 1; this._changed = [];
    this.t = 0; this.events = 0; this.nDiss = 0; this.nHop = 0;
    this.rateTables(); this.rebuildRates();
    return this;
  }
  rateTables() {
    this.kD = new Float64Array(13); this.kE = new Float64Array(13);
    for (let n = 0; n <= 12; n++) { this.kD[n] = this.nuD * Math.exp(-n * this.EB / this.kT); this.kE[n] = n <= this.maxDissN ? this.nuE * Math.exp(-(n * this.EB - this.phi) / this.kT) : 0; }
    for (let sp = 0; sp < 3; sp++) for (let n = 0; n <= 12; n++) for (let m = 0; m <= 12; m++) this.crate[sp * 169 + n * 13 + m] = m * this.kD[n] + (sp === 0 ? this.kE[n] : 0);
  }
  setPhi(phi) { this.phi = phi; this.rateTables(); }
  validTarget(j) { return j >= 0 && this.s[j] === EMPTY && this.cnt[j] >= 2; }   // ≥ 1 сусід, крім самого атома
  siteClass(i) {
    const X = this.s[i]; if (X !== AG && X !== AU) return -1;
    const n = this.cnt[i]; if (n === 12) return -1;
    let m = 0, op = false; const o = i * 12;
    for (let k = 0; k < 12; k++) { const j = this.NB[o + k]; if (j < 0 || this.s[j] !== EMPTY) continue; if (this.cnt[j] >= 2) m++; if (this.openE[j]) op = true; }
    const sp = X === AU ? 1 : (op || !this.openOnly ? 0 : 2);
    if (sp !== 0 && m === 0) return -1;
    return sp * 169 + n * 13 + m;
  }
  /* ---- зв'язність порожнин ---- */
  computeOpen() {                                   // повний перерахунок (лише на старті)
    const M = this.M, s = this.s, NB = this.NB, op = this.openE, st = new Int32Array(M); let sp = 0; op.fill(0);
    for (let i = 0; i < M; i++) if (this.resv[i] && s[i] === EMPTY) { op[i] = 1; st[sp++] = i; }
    while (sp) { const p = st[--sp], o = p * 12; for (let k = 0; k < 12; k++) { const q = NB[o + k]; if (q >= 0 && s[q] === EMPTY && !op[q]) { op[q] = 1; st[sp++] = q; } } }
  }
  _vacate(v, via) {                                 // вузол v щойно звільнився; via — колишня ціль стрибка, якщо вона була відкритою
    const s = this.s, NB = this.NB, op = this.openE, o = v * 12; let open = this.resv[v] === 1;
    if (!open) for (let k = 0; k < 12; k++) { const q = NB[o + k]; if (q < 0) continue; if (q === via || (s[q] === EMPTY && op[q])) { open = true; break; } }
    if (!open) { op[v] = 0; return; }
    op[v] = 1; const st = [v], fl = this._flips;      // злиття: закриті порожнини, що торкаються v, стають відкритими
    while (st.length) { const p = st.pop(), b = p * 12; for (let k = 0; k < 12; k++) { const q = NB[b + k]; if (q >= 0 && s[q] === EMPTY && !op[q]) { op[q] = 1; fl.push(q); st.push(q); } } }
  }
  _fill(f) {                                        // вузол f щойно зайнято: чи не відрізало це частину порожнин від електроліту
    const op = this.openE; if (!op[f]) return; op[f] = 0;
    const s = this.s, NB = this.NB, o = f * 12; let mask = 0;
    for (let k = 0; k < 12; k++) { const q = NB[o + k]; if (q >= 0 && s[q] === EMPTY) mask |= 1 << k; }
    if (!mask) return;
    // компоненти порожніх сусідів у межах першої сфери (швидка перевірка)
    const comp = [], left0 = mask; let left = mask;
    while (left) { const b0 = left & -left; let cm = b0, fr = b0; left &= ~b0;
      while (fr) { const b = fr & -fr; fr &= ~b; const k = 31 - Math.clz32(b), nb = this.shellAdj[k] & left; cm |= nb; fr |= nb; left &= ~nb; }
      comp.push(cm); }
    if (comp.length === 1) return;
    // кілька компонент: пошук у ширину з усіх одночасно, доки не стане ясно, які з них закриті
    const vis = this.vis, vc = this.visC, tag = ++this.vtag, resv = this.resv;
    const C = comp.map((cm, id) => { const fr = []; for (let k = 0; k < 12; k++) if (cm & (1 << k)) { const q = NB[o + k]; vis[q] = tag; vc[q] = id; fr.push(q); } return { par: id, st: 0, all: fr.slice(), fr, h: 0 }; });   // st: 0 — шукаємо, 1 — відкрита, 2 — закрита
    const find = c => { while (C[c].par !== c) c = C[c].par = C[C[c].par].par; return c; };
    for (const c of C) for (const q of c.fr) if (resv[q]) c.st = 1;
    for (;;) {
      let active = 0, anyOpen = false;
      for (let id = 0; id < C.length; id++) { if (find(id) !== id) continue; if (C[id].st === 0) active++; else if (C[id].st === 1) anyOpen = true; }
      if (active === 0) break;
      if (active === 1 && !anyOpen) { for (let id = 0; id < C.length; id++) if (find(id) === id && C[id].st === 0) C[id].st = 1; break; }   // одна з компонент обов'язково з'єднана з електролітом
      for (let id = 0; id < C.length; id++) {
        if (find(id) !== id || C[id].st !== 0) continue;
        const c = C[id];
        for (let step = 0; step < 64 && c.st === 0 && find(id) === id; step++) {
          if (c.h >= c.fr.length) { c.st = 2; break; }   // вичерпано, до електроліту не дійшли — закрита
          const p = c.fr[c.h++], b = p * 12;
          for (let k = 0; k < 12; k++) { const q = NB[b + k]; if (q < 0 || s[q] !== EMPTY || q === f) continue;
            if (vis[q] === tag) { const r = find(vc[q]); if (r !== id) { const d = C[r]; d.par = id; c.all = c.all.concat(d.all); c.fr = c.fr.slice(c.h).concat(d.fr.slice(d.h)); c.h = 0; if (d.st === 1) c.st = 1; } continue; }
            vis[q] = tag; vc[q] = id; c.fr.push(q); c.all.push(q); if (resv[q]) c.st = 1; }
        }
      }
    }
    const fl = this._flips;
    for (let id = 0; id < C.length; id++) if (find(id) === id && C[id].st === 2) for (const q of C[id].all) { if (op[q]) { op[q] = 0; fl.push(q); } }
  }
  siteRate(i) { const c = this.siteClass(i); return c < 0 ? 0 : this.crate[c]; }
  setClass(i, c) {
    const c0 = this.cls[i]; if (c0 === c) return;
    if (c0 >= 0) { const L = this.lists[c0], p = this.pos[i], last = L.pop(); if (last !== i) { L[p] = last; this.pos[last] = p; } this.ccount[c0]--; }
    if (c >= 0) { const L = this.lists[c]; this.pos[i] = L.length; L.push(i); this.ccount[c]++; }
    this.cls[i] = c;
  }
  rebuildRates() { for (let i = 0; i < this.M; i++) this.setClass(i, this.siteClass(i)); }
  totalRate() { let R = 0; const cc = this.ccount, cr = this.crate; for (let c = 0; c < this.NC; c++) R += cc[c] * cr[c]; return R; }
  /* оновити частоти всіх атомів у межах двох стрибків від вузлів, що змінилися */
  touch(i) {                                       // атоми на відстані ≤ 2 стрибки від i (без повторів у межах однієї події)
    const NB = this.NB, st = this.stamp, tag = this.tag, s = this.s, o = i * 12;
    if (st[i] !== tag) { st[i] = tag; this.setClass(i, this.siteClass(i)); }
    for (let k = 0; k < 12; k++) {
      const j = NB[o + k]; if (j < 0) continue;
      if (st[j] !== tag) { st[j] = tag; if (s[j] !== EMPTY || this.cls[j] >= 0) this.setClass(j, this.siteClass(j)); }
      if (s[j] !== EMPTY) continue;                  // другий шар зачіпає лише порожній j: від cnt[j] залежить, чи можна в нього стрибнути
      const p = j * 12;
      for (let q = 0; q < 12; q++) { const l = NB[p + q]; if (l >= 0 && st[l] !== tag) { st[l] = tag; if (s[l] !== EMPTY) this.setClass(l, this.siteClass(l)); } }
    }
  }
  removeAt(i) { this.s[i] = EMPTY; const o = i * 12; for (let k = 0; k < 12; k++) { const j = this.NB[o + k]; if (j >= 0) this.cnt[j]--; } }
  placeAt(i, X) { this.s[i] = X; const o = i * 12; for (let k = 0; k < 12; k++) { const j = this.NB[o + k]; if (j >= 0) this.cnt[j]++; } }
  /* класи для перевірки частоти розчинення: кількість поверхневих Ag за координацією */
  classCounts() { const c = new Float64Array(13); for (let i = 0; i < this.M; i++) if (this.s[i] === AG && this.cnt[i] < 12) c[this.cnt[i]]++; return c; }
  /* інтеграли для перевірки частот: ∫N_n dt (експозиція) і ∫N_n k_E(n, φ(t)) dt (очікувана кількість подій — правильна й при змінному φ) */
  advance(tEnd, maxEv) {
    const rnd = this.rnd, L = this.lists, cr = this.crate, cc = this.ccount, NC = this.NC; let done = 0;
    while (done < maxEv) {
      const R = this.totalRate(); this.Rtot = R;
      if (!(R > 0)) { this.t = tEnd; break; }
      const tau = -Math.log(1 - rnd()) / R;
      if (this.t + tau > tEnd) { this.t = tEnd; break; }
      this.t += tau; done++; this.events++;
      // вибір класу, потім рівноймовірно — вузла в класі
      let r = rnd() * R, c = 0;
      for (; c < NC - 1; c++) { const w = cc[c] * cr[c]; if (r < w) break; r -= w; }
      while (!cc[c]) c--;                    // (захист від округлення на останньому класі)
      const Lc = L[c], i = Lc[Math.min(Lc.length - 1, Math.floor(r / cr[c]))];
      const sp = (c / 169) | 0, n = Math.floor((c - sp * 169) / 13), m = c - sp * 169 - n * 13;
      const X = this.s[i];
      if (X !== AG && X !== AU) { this.setClass(i, -1); continue; }   // (захист: у списку не має бути порожніх вузлів)
      const ch = this._changed; ch.length = 0; let tgtOpen = -1, filled = -1;
      if (sp === 0 && rnd() * cr[c] < this.kE[n]) {  // розчинення Ag
        this.removeAt(i); this.nAg--; this.nDiss++; ch.push(i);
      } else {
        let pick = Math.floor(rnd() * m), tgt = -1; const o = i * 12;   // стрибок у випадковий дозволений сусідній вузол
        for (let k = 0; k < 12; k++) { const j = this.NB[o + k]; if (this.validTarget(j)) { if (pick === 0) { tgt = j; break; } pick--; } }
        if (tgt < 0) { this.tag++; this.touch(i); continue; }
        this.removeAt(i); this.placeAt(tgt, X); this.nHop++; ch.push(i, tgt); filled = tgt; if (this.openE[tgt]) tgtOpen = tgt;
      }
      // спершу — усі видалення (атоми, що лишилися без сусідів, і далі каскадом), і лише потім — оновлення класів
      for (let q = 0; q < ch.length; q++) {
        const o = ch[q] * 12;
        for (let k = 0; k < 12; k++) { const j = this.NB[o + k]; if (j < 0) continue; const Y = this.s[j];
          if ((Y === AG || Y === AU) && this.cnt[j] === 0) { this.removeAt(j); if (Y === AG) { this.nAg--; this.nDiss++; } else this.nAu--; ch.push(j); } }
      }
      // зв'язність порожнин: спершу звільнені вузли (злиття), потім зайнятий (можливе відокремлення)
      const fl = this._flips; fl.length = 0;
      for (let q = 0; q < ch.length; q++) if (this.s[ch[q]] === EMPTY) this._vacate(ch[q], tgtOpen);
      if (filled >= 0) this._fill(filled);
      this.tag++;
      for (let q = 0; q < ch.length; q++) this.touch(ch[q]);
      for (let q = 0; q < fl.length; q++) { const b = fl[q] * 12; for (let k = 0; k < 12; k++) { const a = this.NB[b + k]; if (a >= 0 && this.s[a] !== EMPTY) this.setClass(a, this.siteClass(a)); } }   // атоми біля вузлів, що змінили статус
    }
    return done;
  }
  /* геометрія: найбільший зв'язний кластер атомів і закриті порожнини (порожні вузли, не з'єднані з межею комірки / електролітом над плівкою) */
  geometry() {
    const M = this.M, s = this.s, NB = this.NB, lab = new Int32Array(M), st = new Int32Array(M);
    let maxC = 0, nAt = 0;
    // зв'язність шукаємо й через нерухому основу плівки (лігаменти, що тримаються лише за неї, — не уламки), але рахуємо тільки атоми Ag і Au
    for (let i = 0; i < M; i++) { if (!(s[i] === AG || s[i] === AU || s[i] === FIX) || lab[i]) continue; let sp = 0, n = 0; st[sp++] = i; lab[i] = 1;
      while (sp) { const p = st[--sp]; if (s[p] !== FIX) n++; const o = p * 12; for (let k = 0; k < 12; k++) { const q = NB[o + k]; if (q >= 0 && !lab[q] && s[q] !== EMPTY) { lab[q] = 1; st[sp++] = q; } } }
      nAt += n; if (n > maxC) maxC = n; }
    // порожні вузли, досяжні від «резервуара»: межі комірки (частинка) або верхнього шару (плівка)
    const Mx = this.Mx, My = this.My, Mz = this.Mz; let sp = 0, open = 0, empty = 0;
    for (let z = 0, i = 0; z < Mz; z++) for (let y = 0; y < My; y++) for (let x = 0; x < Mx; x++, i++) {
      if ((x + y + z) & this.odd) continue; if (s[i] === EMPTY) empty++;
      const edge = this.geom === 'film' ? z >= Mz - 2 : (x < 2 || y < 2 || z < 2 || x >= Mx - 2 || y >= My - 2 || z >= Mz - 2);
      if (edge && s[i] === EMPTY && lab[i] !== 2) { lab[i] = 2; st[sp++] = i; }
    }
    while (sp) { const p = st[--sp]; open++; const o = p * 12; for (let k = 0; k < 12; k++) { const q = NB[o + k]; if (q >= 0 && s[q] === EMPTY && lab[q] !== 2) { lab[q] = 2; st[sp++] = q; } } }
    // наскільки важливе наближення «розчиняється кожен поверхневий Ag»: атоми Ag, усі порожні сусіди яких — закриті порожнини,
    // і їхня частка в повній поточній частоті розчинення Σ k_E(n)
    let agClosed = 0, rAll = 0, rClosed = 0; const kE = this.kE, cnt = this.cnt;
    for (let i = 0; i < M; i++) { if (s[i] !== AG || cnt[i] === 12) continue; const r = kE[cnt[i]]; rAll += r;
      let op = false; const o = i * 12; for (let k = 0; k < 12; k++) { const q = NB[o + k]; if (q >= 0 && s[q] === EMPTY && lab[q] === 2) { op = true; break; } }
      if (!op) { agClosed++; rClosed += r; } }
    return { largestFrac: nAt ? maxC / nAt : 0, closed: empty - open, agClosed, closedRateFrac: rAll > 0 ? rClosed / rAll : 0 };
  }
  /* ---- вимірювання ---- */
  surface() {                                       // поверхневі атоми (мають порожнього сусіда): кількість і частка Au
    let nS = 0, nSAu = 0; for (let i = 0; i < this.M; i++) { const X = this.s[i]; if ((X === AG || X === AU) && this.cnt[i] < 12) { nS++; if (X === AU) nSAu++; } }
    return { nS, auFrac: nS ? nSAu / nS : 0 };
  }
  radial(nb = 20) {                                 // радіальні профілі (частинка): кількість Ag, Au у сферичних шарах
    const Mx = this.Mx, My = this.My, cx = Mx / 2, cy = My / 2, cz = this.Mz / 2, Rmax = (this.Mx / 2), ag = new Float64Array(nb), au = new Float64Array(nb), all = new Float64Array(nb);
    for (let z = 0; z < this.Mz; z++) for (let y = 0; y < My; y++) for (let x = 0; x < Mx; x++) {
      if ((x + y + z) & 1) continue; const r = Math.hypot(x - cx, y - cy, z - cz) / Rmax, b = Math.min(nb - 1, Math.floor(r * nb)); all[b]++;
      const X = this.s[x + Mx * (y + My * z)]; if (X === AG) ag[b]++; else if (X === AU) au[b]++;
    }
    return { ag, au, all, Rmax };
  }
  depth(nb) {                                       // профілі вздовж z (плівка)
    const Mx = this.Mx, My = this.My, ag = new Float64Array(this.Mz), au = new Float64Array(this.Mz), all = new Float64Array(this.Mz);
    for (let z = 0; z < this.Mz; z++) for (let y = 0; y < My; y++) for (let x = 0; x < Mx; x++) { if ((x + y + z) & this.odd) continue; all[z]++; const X = this.s[x + Mx * (y + My * z)]; if (X === AG) ag[z]++; else if (X === AU || X === FIX) au[z]++; }
    return { ag, au, all };
  }
  /* пористість частинки: 1 − (атомів)/(вузлів) у межах еквівалентної сфери навколо центру мас,
     радіус якої R_e = √(5/3)·R_g (для суцільної кулі R_g² = 3R²/5); для суцільної частинки ≈ 0 (крім шорсткості поверхні) */
  porosity() {
    const Mx = this.Mx, My = this.My, Mz = this.Mz; let n = 0, sx = 0, sy = 0, sz = 0;
    for (let z = 0, i = 0; z < Mz; z++) for (let y = 0; y < My; y++) for (let x = 0; x < Mx; x++, i++) { const X = this.s[i]; if (X === AG || X === AU) { n++; sx += x; sy += y; sz += z; } }
    if (n < 10) return { por: NaN, Re: 0 };
    const cx = sx / n, cy = sy / n, cz = sz / n; let r2 = 0;
    for (let z = 0, i = 0; z < Mz; z++) for (let y = 0; y < My; y++) for (let x = 0; x < Mx; x++, i++) { const X = this.s[i]; if (X === AG || X === AU) r2 += (x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2; }
    const Re2 = (5 / 3) * r2 / n; let sites = 0, occ = 0;
    for (let z = 0, i = 0; z < Mz; z++) for (let y = 0; y < My; y++) for (let x = 0; x < Mx; x++, i++) { if ((x + y + z) & 1) continue; if ((x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2 > Re2) continue; sites++; const X = this.s[i]; if (X === AG || X === AU) occ++; }
    return { por: sites ? 1 - occ / sites : NaN, Re: Math.sqrt(Re2) / Math.SQRT2 };   // R_e — у міжатомних відстанях
  }
  /* пористість плівки: частка порожніх вузлів під профілем поверхні — у кожному стовпчику (x, y) від основи до найвищого атома */
  porosityFilm() {
    if (!this.odd) return this._porosityFilm111();
    const Mx = this.Mx, My = this.My, Mz = this.Mz, s = this.s; let sites = 0, occ = 0, hs = 0, nc = 0;
    for (let y = 0; y < My; y++) for (let x = 0; x < Mx; x++) {
      let top = -1; for (let z = Mz - 1; z >= 2; z--) { if ((x + y + z) & 1) continue; const X = s[x + Mx * (y + My * z)]; if (X === AG || X === AU) { top = z; break; } }
      if (top < 0) continue; nc++; hs += top;
      for (let z = 2; z <= top; z++) { if ((x + y + z) & 1) continue; sites++; const X = s[x + Mx * (y + My * z)]; if (X === AG || X === AU) occ++; }
    }
    return { por: sites ? 1 - occ / sites : NaN, h: nc ? (hs / nc - 1) / 2 : 0 };   // h — середня висота профілю над основою, у a
  }
  /* те саме для грані (111): шари зсунуті вбік (укладання ABC), тож «стовпчик» — комірка Na × 2Nb у площині шару
     (≈ одна позиція атома на шар), до якої вузол потрапляє за своїми декартовими x, y */
  _porosityFilm111() {
    const Mx = this.Mx, My = this.My, Mz = this.Mz, s = this.s, A = Mx * My, P = [0, 0, 0];
    if (!this._bin) {                                 // номер стовпчика для кожної клітинки шару з урахуванням зсуву шару (період — 3 шари)
      this._bin = new Int32Array(3 * A); const bx = Math.SQRT2, by = Math.sqrt(6) / 2;
      for (let m = 0; m < 3; m++) for (let q = 0; q < A; q++) { this.xyz(q % Mx, (q / Mx) | 0, m, P); this._bin[m * A + q] = Math.min(Mx - 1, Math.floor(P[0] / bx + 1e-9)) + Mx * Math.min(My - 1, Math.floor(P[1] / by + 1e-9)); }
    }
    const bin = this._bin, top = new Int32Array(A).fill(-1);
    for (let z = 2, c = 2 * A; z < Mz; z++) { const off = (z % 3) * A; for (let q = 0; q < A; q++, c++) { const X = s[c]; if (X === AG || X === AU) top[bin[off + q]] = z; } }
    let sites = 0, occ = 0, hs = 0, nc = 0;
    for (let b = 0; b < A; b++) if (top[b] >= 0) { nc++; hs += top[b]; }
    for (let z = 2, c = 2 * A; z < Mz; z++) { const off = (z % 3) * A; for (let q = 0; q < A; q++, c++) { if (z > top[bin[off + q]]) continue; sites++; const X = s[c]; if (X === AG || X === AU) occ++; } }
    return { por: sites ? 1 - occ / sites : NaN, h: nc ? (hs / nc - 1) * this.layerA : 0 };
  }
  /* найбільший зв'язний кластер порожніх вузлів, що досягає центру — чи утворилися пори всередині */
  emptyInside() {                                   // частка порожніх вузлів усередині початкової сфери (частинка)
    let e = 0, n = 0; const Mx = this.Mx, My = this.My, cx = Mx / 2, cy = My / 2, cz = this.Mz / 2, R2 = (this.R0h * 0.7) ** 2;
    for (let z = 0; z < this.Mz; z++) for (let y = 0; y < My; y++) for (let x = 0; x < Mx; x++) { if ((x + y + z) & 1) continue; if ((x - cx) ** 2 + (y - cy) ** 2 + (z - cz) ** 2 > R2) continue; n++; if (this.s[x + Mx * (y + My * z)] === EMPTY) e++; }
    return n ? e / n : 0;
  }
}

if (false) module.exports = { Dealloy, KB, EMPTY, AG, AU, FIX, makeRNG };

const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
function legendHTML(items) {
  return items.map(it => `<span class="legend-item"${it.info ? ` data-info="${it.info}"` : ''}><span class="legend-swatch" style="${it.dot ? `width:8px;height:8px;border-radius:50%;background:${it.color};` : it.dash ? `background:transparent;border-top:2px ${it.dash} ${it.color};height:0;` : `background:${it.color};`}"></span>${it.text}</span>`).join('');
}
/* підказка до графіка: лише при наведенні на позначення величини в заголовку
   (c*(x), ⟨R²⟩(t), Q(t) …); ключ залежить від режиму */
const GRAPH_EL = { kin: 'kinTitle', prof: 'profTitle' };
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
   ОБ'ЄМНИЙ ВИГЛЯД ЧАСТИНКИ / ПЛІВКИ · WebGL2 (модель 12.1)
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
  const cam = { yaw: -0.62, pitch: 0.42, dist: 1.4, home: 1.4, auto: false, drag: null };   // home — відстань «за замовчуванням» для поточного зразка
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

  /* o: { show:'both'|'Au'|'Ag', cut:bool, cAg, cAu, bg } — атоми ГЦК-ґратки (клітинки a/2) */
  function draw(s, o) {
    if (!ok) return;
    const dpr = window.devicePixelRatio || 1;
    const W = Math.round(cvs.offsetWidth * dpr), H = Math.round(cvs.offsetHeight * dpr);
    if (cvs.width !== W || cvs.height !== H) { cvs.width = W; cvs.height = H; }
    if (ovl.width !== W || ovl.height !== H) { ovl.width = W; ovl.height = H; }
    const Mx = s.Mx, My = s.My, Mz = s.Mz, E = s.ext, Lm = Math.max(E[0], E[1], E[2]), sc = 1 / Lm, hx = E[0] / 2, hy = E[1] / 2, hz = E[2] / 2;   // декартові розміри комірки (у a/2)
    const fov = 0.62, P = persp(fov, W / H, 0.05, 50);
    const MV = mul(trans(0, 0, -cam.dist), mul(rotX(cam.pitch), rotY(cam.yaw)));
    const MVP = mul(P, MV), uScale = H / (2 * Math.tan(fov / 2));
    const show = o.show, cut = o.cut, cG = hexA(o.cAg, 1), cU = hexA(o.cAu, 1), cF = [0.55, 0.55, 0.58, 1];
    // видимі лише атоми, що мають хоча б одного «невидимого» сусіда (порожній вузол, прихований сорт, вузол за розрізом,
    // межа ґратки), і атоми на бічних гранях періодичної комірки; повністю оточені атоми закриті іншими й не малюються
    const key = `${s.events}|${s.nAg}|${show}|${cut}|${o.cAg}|${o.cAu}`, C = draw._c;
    if (!C || C.sim !== s || (C.key !== key && o.fresh !== false)) {
      const N = s.M;
      if (!draw._buf || draw._buf.cap < N) draw._buf = { cap: N, SP: new Float32Array(N * 3), SC: new Float32Array(N * 4) };
      const B = draw._buf, S = s.s, NB = s.NB, cnt = s.cnt, per = s.perXY; let ns = 0;
      const hid = Y => !Y || (show === 'Au' && Y === 1) || (show === 'Ag' && Y !== 1);
      const P = [0, 0, 0], Q = [0, 0, 0], A = Mx * My;
      const cutX = j => s.xyz(j % Mx, ((j / Mx) | 0) % My, (j / A) | 0, Q)[0] >= hx;   // вузол j — за площиною розрізу
      for (let z = 0, i = 0; z < Mz; z++) for (let y = 0; y < My; y++) for (let x = 0; x < Mx; x++, i++) {
        const X = S[i]; if (!X) continue;
        s.xyz(x, y, z, P);
        if (cut && P[0] >= hx) continue;
        if (hid(X)) continue;
        let vis = cnt[i] < 12 || (per && (P[0] < 2 || P[1] < 2 || P[0] >= E[0] - 2 || P[1] >= E[1] - 2));   // бічні грані періодичної комірки
        if (!vis && (show !== 'both' || cut)) { const b = i * 12;
          for (let k = 0; k < 12; k++) { const j = NB[b + k]; if (j < 0 || hid(S[j]) || (cut && cutX(j))) { vis = true; break; } } }
        if (!vis) continue;
        const c = X === 1 ? cG : X === 2 ? cU : cF;
        B.SP[3 * ns] = (P[0] - hx) * sc; B.SP[3 * ns + 1] = (P[2] - hz) * sc; B.SP[3 * ns + 2] = (P[1] - hy) * sc;
        B.SC[4 * ns] = c[0]; B.SC[4 * ns + 1] = c[1]; B.SC[4 * ns + 2] = c[2]; B.SC[4 * ns + 3] = 1; ns++;
      }
      gl.bindBuffer(gl.ARRAY_BUFFER, bufPos); gl.bufferData(gl.ARRAY_BUFFER, B.SP.subarray(0, 3 * ns), gl.DYNAMIC_DRAW);
      gl.bindBuffer(gl.ARRAY_BUFFER, bufCol); gl.bufferData(gl.ARRAY_BUFFER, B.SC.subarray(0, 4 * ns), gl.DYNAMIC_DRAW);
      if (!draw._kind || draw._kind.length < ns) draw._kind = new Float32Array(Math.max(ns, 1024));
      gl.bindBuffer(gl.ARRAY_BUFFER, bufKind); gl.bufferData(gl.ARRAY_BUFFER, draw._kind.subarray(0, ns), gl.DYNAMIC_DRAW);
      draw._c = { sim: s, key, ns };
    }
    const ns = draw._c.ns;
    // каркас комірки моделювання
    const Lp = [], LC = [], seg = (a, b, c) => { Lp.push(...a, ...b); LC.push(...c, ...c); };
    const xe = cut ? hx : E[0], box = [0.6, 0.6, 0.65, 0.45];
    const cn = (x, y, z) => [(x - hx) * sc, (z - hz) * sc, (y - hy) * sc];
    const Ye = E[1], Ze = E[2], Cn = [cn(0, 0, 0), cn(xe, 0, 0), cn(xe, Ye, 0), cn(0, Ye, 0), cn(0, 0, Ze), cn(xe, 0, Ze), cn(xe, Ye, Ze), cn(0, Ye, Ze)];
    [[0, 1], [1, 2], [2, 3], [3, 0], [4, 5], [5, 6], [6, 7], [7, 4], [0, 4], [1, 5], [2, 6], [3, 7]].forEach(([a, b]) => seg(Cn[a], Cn[b], box));
    const bg = hexA(o.bg, 1);
    gl.viewport(0, 0, W, H); gl.clearColor(bg[0], bg[1], bg[2], 1); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT);
    gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL);
    gl.enable(gl.BLEND); gl.blendFuncSeparate(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA, gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
    gl.useProgram(progLin); gl.bindVertexArray(vaoLin);
    gl.uniformMatrix4fv(gl.getUniformLocation(progLin, 'uMVP'), false, MVP);
    gl.bindBuffer(gl.ARRAY_BUFFER, bufLin); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(Lp), gl.DYNAMIC_DRAW);
    gl.bindBuffer(gl.ARRAY_BUFFER, bufLinCol); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array(LC), gl.DYNAMIC_DRAW);
    gl.drawArrays(gl.LINES, 0, Lp.length / 3);
    if (ns) {
      gl.useProgram(progPts); gl.bindVertexArray(vao);
      gl.uniformMatrix4fv(gl.getUniformLocation(progPts, 'uMVP'), false, MVP);
      gl.uniformMatrix4fv(gl.getUniformLocation(progPts, 'uMV'), false, MV);
      gl.uniform1f(gl.getUniformLocation(progPts, 'uScale'), uScale);
      gl.uniform4f(gl.getUniformLocation(progPts, 'uSize'), 1.45 * sc, 1.45 * sc, 1.45 * sc, 0);   // діаметр кулі ≈ міжатомна відстань √2·(a/2)
      gl.drawArrays(gl.POINTS, 0, ns);
    }
    const ctx = ovl.getContext('2d'); ctx.clearRect(0, 0, W, H);
    if (!window.LAB_EXPORT) {
      ctx.font = `${10.5 * dpr}px Inter,sans-serif`; ctx.textAlign = 'right'; ctx.textBaseline = 'top'; ctx.fillStyle = '#86868b';
      ctx.fillText(W / dpr > 900 ? 'перетягніть — обертання · колесо — масштаб · подвійне клацання — скинути' : 'перетягніть — обертання', W - 12 * dpr, (W / dpr > 900 ? 10 : 44) * dpr);
    }
    return { W, H, ctx, dpr };
  }
  function spin(dt) { if (cam.auto && !cam.drag) { cam.yaw += dt * 0.16; return true; } return false; }
  function reset() { cam.yaw = -0.62; cam.pitch = 0.42; cam.dist = cam.home; }
  function frame(s) {                               // відстань камери: частинка — як раніше; плівка — вся комірка в кадрі
    let h = 1.4;
    if (s.geom === 'film') { const e = s.ext, Lm = Math.max(e[0], e[1], e[2]); h = 0.5 * Math.hypot(e[0] / Lm, e[1] / Lm, e[2] / Lm) / Math.sin(0.31); }
    const changed = Math.abs(h - cam.home) > 1e-6; cam.home = h; if (changed) cam.dist = h;
  }
  return { init, draw, spin, reset, frame, cam, get ok() { return ok; } };
})();

/* ============================================================
   МОДЕЛЬ 12.1 · СТАН, СЦЕНАРІЇ, КЕРУВАННЯ
   ============================================================ */
const COL = { Ag: '#9aa3ad', Au: '#d4a017', fix: '#6e6e73', el: '#e8f1fb', sim: '#0066cc', au: '#c28a0a', th: '#1d8348', ref: '#86868b', cur: '#c2410c', por: '#c2410c', pas: '#0e7490' };
const RATES = [2e-5, 5e-5, 1e-4, 2e-4, 5e-4];        // еВ/с — швидкість розгортки
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];
const EV_FRAME = 20000;
const FINE_T0 = 1e-10, FINE_DEC = 10, FINE_CAP = 12, FINE_DPHI = 0.001;   // дрібні записи: 10 на декаду часу від 1e-10 с (у розгортці ще й кожен 1 меВ), ≤ 12 за кадр                               // подій за кадр на 1×
const PHI0 = 0.90, PHI1 = 1.25;                       // межі розгортки

const SCENARIOS = [
  { value: 'porous', label: 'Пориста частинка · φ = 1.10 еВ',
    description: 'Частинка Ag₇₅Au₂₅ радіусом 12 міжатомних відстаней (≈ 7 нм у діаметрі, близько 10 тис. атомів) при потенціалі вище критичного. Срібло розчиняється з поверхні, золото дифундує поверхнею й збирається в острівці, але не встигає закрити всю поверхню: розчинення проникає всередину, і частинка стає пористою — каркас із золота, пронизаний порами (пористість сягає ~50 % за ~100 с). Далі пори поступово заростають: золото дифундує поверхнею, і частинка ущільнюється — до моменту оцінювання 3000 с пористість може впасти нижче робочого порогу 15 %, і тоді в журналі точка жовта. Подивіться переріз.',
    geom: 'particle', R: 12, c: 0.75, phi: 1.10, mode: 'const' },
  { value: 'passive', label: 'Пасивація · ядро–оболонка · φ = 1.00 еВ',
    description: 'Та сама частинка при нижчому потенціалі. Розчиняються лише найслабше зв\'язані атоми Ag на поверхні; золото, що лишилося, встигає вкрити поверхню суцільним шаром — і розчинення зупиняється (пасивація). Виходить структура «ядро зі сплаву — оболонка із золота», без пор.',
    geom: 'particle', R: 12, c: 0.75, phi: 1.00, mode: 'const' },
  { value: 'small', label: 'Мала частинка · R = 6',
    description: 'Частинка радіусом 6 відстаней (≈ 3.5 нм, ~1300 атомів) при φ = 1.05 еВ. У малій частинці золото на поверхні рухливіше, оболонка закривається швидше — частинка пасивується, хоча масивний сплав при цьому потенціалі розчиняється наскрізь. Порівняйте з наступним сценарієм.',
    geom: 'particle', R: 6, c: 0.75, phi: 1.05, mode: 'const' },
  { value: 'big', label: 'Більша частинка · R = 16',
    description: 'Частинка радіусом 16 відстаней (≈ 9 нм, ~24 тис. атомів) при майже тому самому потенціалі 1.04 еВ: тут розчинення встигає прорватися всередину й частинка стає пористою. Критичний потенціал зростає зі зменшенням розміру — «обернений ефект Гіббса–Томсона» (McCue et al., 2012).',
    geom: 'particle', R: 16, c: 0.75, phi: 1.04, mode: 'const' },
  { value: 'film', label: 'Масивний сплав (плівка)',
    description: 'Шар сплаву Ag₇₅Au₂₅ товщиною 14 сталих ґратки на нерухомій основі, з періодичними межами вбік — модель масивного зразка. Фронт розчинення йде вглиб, залишаючи пористе золото (нанопористе золото, NPG).',
    geom: 'film', R: 14, c: 0.75, phi: 1.05, mode: 'const' },
  { value: 'bigcube', label: 'Великий кубик сплаву · за постановкою Li et al. (2022)',
    description: 'Кубик сплаву Ag₇₅Au₂₅ з ребром 50 сталих ґратки (≈ 20 нм, близько 0.5 млн атомів) з вільною гранню (111) при φ = 1.15 еВ — та сама постановка, що на рис. 2 статті Li et al. (2022), лише в кілька разів менший об\'єм. Видно три стадії: шорстка поверхня з острівцями золота; фронт корозії, що йде вглиб і лишає за собою губчастий каркас; після того як сплав скінчився — повільне огрублення каркаса. Первинна стадія — кілька секунд модельного часу (одна-дві хвилини розрахунку), вторинна триває тисячі секунд.',
    geom: 'film', orient: '111', R: 50, c: 0.75, phi: 1.15, mode: 'const' },
  { value: 'sweep', label: 'Розгортка потенціалу · критичний потенціал',
    description: 'Потенціал лінійно зростає від 0.90 еВ зі швидкістю 10⁻⁴ еВ/с, як у вольтамперометрії. Поки φ нижче критичного, струм розчинення малий (лише поверхневі атоми Ag, пасивація); вище — різко зростає, бо розчинення йде вглиб. Різкий підйом на кривій I(φ) — критичний потенціал. Для частинки після підйому струм знову падає: срібло просто закінчується.',
    geom: 'particle', R: 10, c: 0.75, phi: 0.90, mode: 'sweep', rate: 1e-4 },
  { value: 'parting', label: 'Поблизу межі розділення · x_Ag = 0.60',
    description: 'Менше срібла: 60 %. Золото, що лишається, швидше пасивує поверхню, і розчинення сповільнюється — навіть при високому потенціалі 1.12 еВ воно йде довго. Нижче певного складу («parting limit», для Ag–Au ~55–60 % Ag в експерименті) пористість узагалі не розвивається. Тут результат сильно залежить від зерна: спробуйте кілька.',
    geom: 'particle', R: 10, c: 0.60, phi: 1.12, mode: 'const' },
  { value: 'custom', label: 'Власні параметри', description: 'Змінені вручну параметри. Будь-який повзунок чи перемикач переводить модель у цей режим.' }
];

const GEOM_OPTIONS = [
  { value: 'particle', label: 'Наночастинка', description: 'Куля сплаву Ag–Au в електроліті з усіх боків. Радіус R задається в міжатомних відстанях. Розмір частинки впливає на результат: у малій частинці золото швидше закриває поверхню, і для пористості потрібен вищий потенціал.' },
  { value: 'film', label: 'Масивний сплав (плівка)', description: 'Шар сплаву на нерухомій основі з періодичними межами вбік — модель великого (масивного) зразка. Розчин лише зверху, тож фронт розчинення йде вглиб. Розмір L — бічний розмір і товщина в сталих ґратки, до 60 a (≈ 24 нм).' }
];
const ORIENT_OPTIONS = [
  { value: '001', label: '(001)', description: 'Вільна поверхня плівки — грань куба (001). Атом на рівній терасі має 8 сусідів, тож срібло з неї розчиняється легше. Ґратка — кубічна сітка з кроком a/2.' },
  { value: '111', label: '(111)', description: 'Вільна поверхня — найщільніша грань (111), як у Li et al. (2022). Атом на рівній терасі має 9 сусідів. Плівка складена з шарів щільного пакування ABC; бічні сторони комірки — уздовж [1̄10] і [11̄2], тож у плані вона трохи не квадратна.' }
];
const MODE_OPTIONS = [
  { value: 'const', label: 'Сталий потенціал', description: 'Потенціал φ не змінюється протягом прогону. Залежно від φ поверхня або пасивується, або розчинення йде вглиб і утворює пори.' },
  { value: 'sweep', label: 'Розгортка потенціалу', description: 'Потенціал лінійно зростає від 0.90 до 1.25 еВ з вибраною швидкістю, як у вольтамперометрії. На кривій I(φ) струм різко зростає біля критичного потенціалу.' }
];

const PARAM_INFO = {
  R: { title: 'R · розмір зразка', desc: 'Для частинки — радіус кулі в міжатомних відстанях d = a/√2 ≈ 0.288 нм (для Au), тож діаметр ≈ 0.58·R нм. Для плівки (кубика) — бічний розмір і товщина в сталих ґратки a ≈ 0.408 нм, до 60 a ≈ 24 нм (близько 860 тис. атомів). Час розрахунку зростає приблизно як кількість атомів; для великих зразків графіки й вимірювання оновлюються рідше, щоб не гальмувати розрахунок.' },
  c: { title: 'x_Ag · склад сплаву', desc: 'Частка атомів срібла; решта — золото. Атоми розставлено випадково (невпорядкований твердий розчин, як у реальних сплавах Ag–Au).' },
  phi: { title: 'φ · потенціал (енергія)', desc: 'Енергетичний член e·(E − E₀) у частоті розчинення: чим він більший, тим легше атому Ag перейти в розчин. Атом з n сусідами розчиняється з частотою ν_E·exp(−(n E_B − φ)/k_BT). При φ ≈ 9E_B = 1.35 еВ розчинялися б навіть атоми терас (111); реальна межа нижча — визначається конкуренцією з пасивацією.', formula: 'k_E(n)=\\nu_E\\,e^{-(nE_B-\\varphi)/k_BT}' },
  rate: { title: 'dφ/dt · швидкість розгортки', desc: 'У режимі «Розгортка» потенціал зростає лінійно від 0.90 до 1.25 еВ (потім лишається сталим). Повільніша розгортка — ближче до квазістаціонарної кривої.' },
  speed: { title: 'Швидкість часу', desc: 'Кількість подій КМК за кадр (на 1× — до 20 тис.; щоб сторінка не зависала, розрахунок за кадр обмежено ~28 мс, тож на повільному комп\'ютері великі множники впираються в цю межу). Модельний час t при цьому йде нерівномірно: коли на поверхні є адатоми, події дуже часті (стрибки адатома ~10¹⁰ с⁻¹), і час просувається повільно; на пасивованій поверхні — навпаки.' },
  obs_por: { title: 'Пористість', desc: 'Частинка: частка порожніх вузлів у межах «еквівалентної сфери» навколо центру мас атомів, радіус якої R_e = √(5/3)·R_g (R_g — радіус інерції; для суцільної кулі R_e = R). Для суцільної частинки — кілька відсотків через шорсткість поверхні; для пористої — десятки відсотків. Якщо частинка з часом ущільнюється (пори заростають через дифузію золота), пористість спадає. Це наближена геометрична оцінка: для витягнутої частинки чи кількох уламків у сферу потрапляє й зовнішній простір, тож поруч показано частку атомів у найбільшому кластері. Плівка: частка порожніх вузлів під профілем поверхні — у кожному стовпчику (x, y) від основи до найвищого атома; для суцільної плівки з рівною поверхнею — 0, нависання над западинами теж рахуються як пори. Обидва показники — робочі геометричні оцінки, а не аналіз відкритої мережі пор.', formula: 'P=1-\\frac{N_{атомів}}{N_{вузлів}(r<R_e)},\\quad R_e=\\sqrt{5/3}\\,R_g' },
  obs_ag: { title: 'Частка срібла, що лишилася', desc: 'N_Ag(t)/N_Ag(0). Пасивація — вихід на плато; розчинення вглиб (пористість) — спад майже до нуля.' },
  g_ag: { title: 'Кінетика розчинення', desc: 'Частка срібла, що лишилася в зразку, і частка золота серед поверхневих атомів. Пасивація — коли поверхня майже повністю золота, а срібло всередині лишається.', formula: '\\frac{N_{Ag}(t)}{N_{Ag}(0)},\\qquad \\theta_{Au}=\\frac{N^{пов}_{Au}}{N^{пов}}' },
  g_cur: { title: 'Струм розчинення', desc: 'Кількість атомів Ag, що розчиняються за одиницю часу, — аналог анодного струму. Рахується як ΔN/Δt у ковзному вікні, що охоплює щонайменше 20 подій розчинення, але не ширше пів декади часу (у розгортці — не ширше 10 меВ); записи йдуть по 10 на декаду часу, починаючи з 10⁻¹⁰ с. Якщо за пів декади не розчинився жоден атом, I = 0 і лінія на логарифмічній шкалі переривається. Пасивація — спад струму; розвиток пористості — струм тримається або зростає.', formula: 'I=-\\frac{dN_{Ag}}{dt}' },
  g_pol: { title: 'Поляризаційна крива', desc: 'Струм розчинення від потенціалу в режимі розгортки. Нижче критичного потенціалу струм малий і спадає (пасивація), вище — різко зростає. Критичний потенціал залежить від складу і, для частинок, від розміру. При сталому потенціалі ця крива вироджується у вертикаль φ = const, тому не малюється.', formula: 'I(\\varphi),\\quad \\varphi=\\varphi_0+\\dot\\varphi\\,t' },
  g_prof_p: { title: 'Радіальний профіль', desc: 'Для сферичних шарів навколо центру: частка зайнятих вузлів (густина; < 1 — пори) і частка Ag серед атомів. Ядро–оболонка: золота оболонка й багате на Ag ядро; пориста частинка: густина всередині падає, Ag майже немає.' },
  g_prof_f: { title: 'Профіль за глибиною', desc: 'Для шарів плівки на висоті z: частка зайнятих вузлів і частка Ag серед атомів. Фронт розчинення рухається від поверхні вглиб.' },
};

const state = {
  scen: 'porous', geom: 'particle', R: 12, c: 0.75, phi: 1.10, mode: 'const', rateIdx: 2, speedIdx: 3, xAxis: 'log', seed: 20261009,
  orient: '001', playing: false, kinView: 'ag', latView: 'vol', volShow: 'both', volCut: false, zSlice: 20, lastFrame: 0, lastRecWall: 0, dissAll: true, openOnly: true
};

function simOpts() {
  const o = { geom: state.geom, cAg: state.c, phi: state.mode === 'sweep' ? PHI0 : state.phi, seed: state.seed, EB: 0.15, T: 300, nuD: 1e13, nuE: 1e4, maxDissN: state.dissAll ? 11 : 9, openOnly: state.openOnly, mode: state.mode, rate: RATES[state.rateIdx], R: state.R };
  if (state.geom === 'film') { o.Lf = state.R; o.Hf = state.R; o.orient = state.orient; } else o.R = state.R;
  return o;
}
function makeSim(newSeed) {
  if (newSeed) state.seed = (Math.random() * 2 ** 31) | 0;
  const s = new Dealloy().init(simOpts());
  KVol.frame(s);
  state.sim = s; state.rec = []; state.fine = []; state.tFine = FINE_T0; state.evWall = { t0: performance.now(), ev0: 0 };
  state.zSlice = Math.floor(s.Mz / 2);
  if ($('seedInput')) $('seedInput').value = state.seed;
  fineRec(); state.tFine = FINE_T0;
  record(true); updateNotes(); syncControls(); redraw();
}
function porNow(s) { if (s.geom === 'particle') return s.porosity(); const q = s.porosityFilm(); return { por: q.por, Re: NaN, h: q.h }; }   // частинка — еквівалентна сфера; плівка — під профілем поверхні
function fineRec() {                                     // легкий запис (без пористості) на логарифмічній сітці часу — щоб ранні стадії не випадали з графіків
  const s = state.sim, sc = surfaceAndCounts(s);
  const f = { t: s.t, phi: s.phi, ag: s.nAg / s.nAg0, nDiss: s.nDiss, surfAu: sc.auFrac, voidIn: NaN };
  if (state.fine.length % 5 === 0) f.voidIn = porNow(s).por;   // пористість дорожча — двічі на декаду
  state.fine.push(f);
  if (state.fine.length > 6000) state.fine = state.fine.filter((_, i) => i % 2 === 0 || i === state.fine.length - 1);
  let tn = Math.max(FINE_T0, s.t * 10 ** (1 / FINE_DEC));
  if (state.mode === 'sweep' && s.phi < PHI1) tn = Math.min(tn, s.t + FINE_DPHI / RATES[state.rateIdx]);
  state.tFine = tn;
}
function step(frameDt) {
  const s = state.sim, budget = Math.round(SPEEDS[state.speedIdx] * EV_FRAME * Math.min(frameDt * 60, 2));
  let left = budget, nf = 0; const tWall = performance.now() + 28;   // не більше ~28 мс розрахунку за кадр
  const go = tLim => {                                   // просування до найближчої з меж: tLim або наступного дрібного запису
    const n = s.advance(Math.min(tLim, state.tFine), Math.min(left, 4000)); left -= Math.max(n, 1);
    if (s.t >= state.tFine) { fineRec(); nf++; }
  };
  if (state.mode === 'sweep') {
    const v = RATES[state.rateIdx];
    while (left > 0) {
      const phiNow = Math.min(PHI1, PHI0 + v * s.t);
      if (Math.abs(phiNow - s.phi) > 1e-12) s.setPhi(phiNow);
      go(phiNow < PHI1 ? s.t + 0.0005 / v : 1e300);     // крок потенціалу ≤ 0.5 меВ (зміна k_E ≤ 2 %)
      if (nf >= FINE_CAP || performance.now() > tWall) break;
    }
  } else while (left > 0) { go(1e300); if (nf >= FINE_CAP || performance.now() > tWall) break; }
  record(false);
}
function surfaceAndCounts(s) {
  let nS = 0, nSAu = 0, nAg = 0, nAu = 0;
  for (let i = 0; i < s.M; i++) { const X = s.s[i]; if (X === AG || X === AU) { if (X === AG) nAg++; else nAu++; if (s.cnt[i] < 12) { nS++; if (X === AU) nSAu++; } } }
  return { nS, auFrac: nS ? nSAu / nS : 0, nAg, nAu };
}
function heavyMs() { const M = state.sim ? state.sim.M : 0; return M < 4e5 ? 0 : M / 2500; }   // великі комірки: важкі вимірювання й перемальовування — не частіше ніж раз на стільки мс
function record(force) {
  const s = state.sim, last = state.rec[state.rec.length - 1], now = performance.now();
  if (!force && last && (!(s.t >= last.t * 1.02 + 0.02) || now - state.lastRecWall < Math.max(150, heavyMs()))) return;
  state.lastRecWall = now;
  const sc = surfaceAndCounts(s);
  const r = { t: s.t, phi: s.phi, ag: s.nAg / s.nAg0, nDiss: s.nDiss, surfAu: sc.auFrac, nS: sc.nS, events: s.events, voidIn: NaN, Re: NaN, cnt: sc };
  { const q = porNow(s); r.voidIn = q.por; r.Re = q.Re; r.h = q.h; }
  const H = heavyMs();
  if (force || !last || !H || now - (state.lastGeomWall || 0) >= 3 * H) {   // зв'язність (кластер, закриті порожнини) — повний обхід комірки; для великих зразків рідше
    const g = s.geometry(); state.lastGeomWall = now; r.largest = g.largestFrac; r.closed = g.closed; r.agClosed = g.agClosed; r.closedRate = g.closedRateFrac;
  } else { r.largest = last.largest; r.closed = last.closed; r.agClosed = last.agClosed; r.closedRate = last.closedRate; }
  r.I = last && r.t > last.t ? (r.nDiss - last.nDiss) / (r.t - last.t) : NaN;
  state.rec.push(r);
  if (state.rec.length > 3000) state.rec = state.rec.filter((_, i) => i % 2 === 0 || i === state.rec.length - 1);
}
function loop(ts) {
  requestAnimationFrame(loop);
  const fdt = state.lastFrame ? Math.min((ts - state.lastFrame) / 1000, 0.1) : 1 / 60;
  state.lastFrame = ts;
  if (!state.sim) return;
  const vol = volOn() && $('page-sim').classList.contains('active');
  if (!state.playing) { if (vol && KVol.spin(fdt)) drawLattice(); return; }
  if (vol) KVol.spin(fdt);
  step(fdt);
  const H = heavyMs();
  if (!H || ts - (state.lastHeavy || 0) >= H) { state.lastHeavy = ts; redraw(); }   // великий зразок: панелі — рідше, між ними лише обертання і рядок прогресу
  else { if (vol) drawLattice(false); updateProgress(); }
}

/* ============================================================
   ПАНЕЛЬ i · ЧАСТИНКА
   ============================================================ */
function volOn() { return state.latView === 'vol' && KVol.ok; }
function drawLattice(fresh = true) {
  const vol = volOn();
  $('latCanvas').hidden = vol; $('volCanvas').hidden = !vol; $('volOverlay').hidden = !vol;
  $('volBar').hidden = !vol; $('sliceBar').hidden = vol;
  if (vol) return drawVolume(fresh);
  drawSlice();
}
function capText(s, narrow) {
  return `t = ${fmtT(s.t)} с · φ = ${s.phi.toFixed(3)} еВ · Ag: ${fmtN(100 * s.nAg / s.nAg0, 3)} %` + (narrow ? '' : ` · ${s.nAg0 + s.nAu0} атомів спочатку, розчинено ${s.nDiss}`);
}
function drawVolume(fresh = true) {
  const s = state.sim;
  const res = KVol.draw(s, { fresh, show: state.volShow, cut: state.volCut, cAg: COL.Ag, cAu: COL.Au, bg: cssv('--surface') || '#f5f5f7' });
  if (!res) return;
  const { ctx, dpr, W } = res;
  ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'top'; ctx.fillStyle = cssv('--text-mute');
  if (!window.LAB_EXPORT) ctx.fillText(capText(s, W / dpr < 700), 12 * dpr, 10 * dpr);
}
function drawSlice() {                                 // площина z: (001) — квадратна сітка клітинок a/2; (111) — шар щільного пакування
  const s = state.sim, c = $('latCanvas'), dpr = window.devicePixelRatio || 1, z = Math.min(state.zSlice, s.Mz - 1);
  const cssW = c.offsetWidth || 1000, padT = 26, padB = 12, E = s.ext;
  const cell = Math.max(2, Math.min(14, (cssW - 24) / E[0], 520 / E[1]));   // пікселів на a/2
  const cssH = Math.round(E[1] * cell + padT + padB);
  if (Math.abs((parseFloat(c.style.height) || 0) - cssH) > 1) c.style.setProperty('height', cssH + 'px', 'important');
  resizeCanvas(c);
  const ctx = c.getContext('2d');
  ctx.fillStyle = cssv('--surface') || '#f5f5f7'; ctx.fillRect(0, 0, c.width, c.height);
  const ox = Math.round((cssW - E[0] * cell) / 2) * dpr, oy = padT * dpr, cw = cell * dpr, half = s.odd ? 0.5 : 0, P = [0, 0, 0];
  ctx.fillStyle = COL.el; ctx.fillRect(ox, oy, E[0] * cw, E[1] * cw);                 // електроліт
  const r = cw * 0.72;
  for (let y = 0; y < s.My; y++) for (let x = 0; x < s.Mx; x++) {
    if ((x + y + z) & s.odd) continue; const X = s.s[x + s.Mx * (y + s.My * z)]; if (!X) continue;
    s.xyz(x, y, z, P);
    ctx.fillStyle = X === AG ? COL.Ag : X === AU ? COL.Au : COL.fix;
    ctx.beginPath(); ctx.arc(ox + (P[0] + half) * cw, oy + (P[1] + half) * cw, r, 0, 2 * Math.PI); ctx.fill();
  }
  ctx.fillStyle = cssv('--text-mute'); ctx.font = `${11 * dpr}px Inter,sans-serif`; ctx.textAlign = 'left'; ctx.textBaseline = 'bottom';
  if (!window.LAB_EXPORT) ctx.fillText(capText(s, cssW < 700) + (s.odd ? ` · площина z = ${z} (у a/2)` : ` · шар (111) № ${z}`), ox, oy - 6 * dpr);
}

/* ============================================================
   ПАНЕЛЬ iv · КІНЕТИКА
   ============================================================ */
function fineSeries() {                                // дрібні записи + поточний стан
  const F = state.fine.slice(), s = state.sim, L = F[F.length - 1];
  if (s && (!L || s.t > L.t)) F.push({ t: s.t, phi: s.phi, ag: s.nAg / s.nAg0, nDiss: s.nDiss, surfAu: (state.rec[state.rec.length - 1] || L || {}).surfAu });
  return F;
}
function tRange(F) {
  const G = F.filter(r => r.t > 0); if (!G.length) return [FINE_T0, 1];
  let a = 0;
  if (state.xAxis === 'log') {                           // починаємо за декаду до першого розчинення, щоб було видно вихідне Ag = 1
    const k = G.findIndex(r => r.nDiss > 0), t0 = k > 0 ? G[k - 1].t : G[0].t;
    a = 10 ** Math.floor(Math.log10(Math.max(t0, FINE_T0)) + 1e-9);
  }
  const b = Math.max(G[G.length - 1].t * 1.15, state.xAxis === 'log' ? a * 10 : 1e-9);
  return [a, b];
}
function curI(F) {                                       // струм: ΔN/Δt у вікні, що набирає ≥ 20 подій, але не ширше пів декади часу (і 10 меВ у розгортці)
  const out = [], sw = state.mode === 'sweep';
  for (let i = 0; i < F.length; i++) {
    const B = F[i]; let j = i - 1;
    if (j < 0) { out.push(NaN); continue; }
    while (j > 0 && B.nDiss - F[j].nDiss < 20) { const A = F[j - 1]; if (A.t < B.t / Math.sqrt(10) || (sw && B.phi - A.phi > 0.01)) break; j--; }
    const A = F[j]; out.push(B.t > A.t ? (B.nDiss - A.nDiss) / (B.t - A.t) : NaN);
  }
  return out;
}
function drawKin() {
  const P = beginPlot($('kinGraph')), { ctx, dpr } = P, s = state.sim, lg = state.xAxis === 'log', F = fineSeries();
  if (state.kinView === 'pol') {
    setGraphInfo('kin', 'g_pol'); setTitle('kinTitle', 'поляризаційна крива · I(φ)');
    const sw = state.mode === 'sweep', I = sw ? curI(F) : [], pts = sw ? F.map((r, k) => [r.phi, I[k]]).filter((q, k, a) => q[1] > 0 && q[0] > PHI0 && (q[0] < PHI1 - 1e-9 || !(a[k - 1] && a[k - 1][0] >= PHI1 - 1e-9))) : [];   // після досягнення φ_max — лише одна точка
    const vals = pts.map(q => q[1]);
    const A = axes(P, { xMin: PHI0, xMax: PHI1, yMin: Math.max(1e-4, Math.min(1, ...vals) * 0.5), yMax: Math.max(10, ...vals) * 2, logY: true, xLabel: 'φ, еВ', yLabel: 'I, атомів Ag/с' });
    if (sw) { clip(P, A); line(ctx, pts.map(q => q[0]), pts.map(q => q[1]), A.X, A.Y, COL.cur, 2 * dpr); ctx.restore(); }
    else {                                               // при сталому потенціалі вся крива — одна вертикаль φ = const, тож не малюємо
      ctx.fillStyle = cssv('--text-mute'); ctx.font = `${13 * dpr}px Inter,sans-serif`; ctx.textAlign = 'center'; ctx.textBaseline = 'middle';
      const cx = A.pL + A.iW / 2, cy = A.pT + A.iH / 2;
      ctx.fillText(`потенціал сталий: φ = ${s.phi.toFixed(3)} еВ`, cx, cy - 10 * dpr);
      ctx.fillText('криву I(φ) будує лише режим «Розгортка»', cx, cy + 10 * dpr);
    }
    noteWrap(P, A, sw ? `розгортка ${fmtN(RATES[state.rateIdx], 2)} еВ/с від ${PHI0} еВ · струм різко зростає вище критичного потенціалу · у частинці далі спадає, бо Ag вичерпується` : 'для сталого потенціалу дивіться I(t)');
    setHTML('kinLegend', sw ? legendHTML([{ color: COL.cur, text: 'струм розчинення Ag', info: 'g_pol' }]) : '');
    return;
  }
  const [x0, x1] = tRange(F), X = F.map(r => lg && r.t <= 0 ? x0 : r.t);
  if (state.kinView === 'cur') {
    setGraphInfo('kin', 'g_cur'); setTitle('kinTitle', 'струм розчинення · I(t)');
    const I = curI(F), ok = I.map(v => v > 0 ? v : NaN), vals = ok.filter(Number.isFinite), k1 = F.findIndex(r => r.nDiss > 0), gaps = k1 > 0 && I.some((v, k) => k > k1 && k < I.length - 1 && v === 0);
    const A = axes(P, { xMin: x0, xMax: x1, yMin: Math.max(1e-4, Math.min(1, ...vals) * 0.5), yMax: Math.max(10, ...vals) * 2, logX: lg, logY: true, xLabel: 't, с', yLabel: 'I, атомів Ag/с' });
    clip(P, A); line(ctx, X, ok, A.X, A.Y, COL.cur, 2 * dpr); ctx.restore();
    noteWrap(P, A, 'спад струму — пасивація поверхні золотом · стійкий або зростаючий струм — розчинення вглиб' + (gaps ? ' · розрив лінії — за пів декади часу не розчинився жоден атом (I = 0 на лог-шкалі не показати)' : ''));
    setHTML('kinLegend', legendHTML([{ color: COL.cur, text: '−dN_Ag/dt', info: 'g_cur' }]));
    return;
  }
  setGraphInfo('kin', 'g_ag'); setTitle('kinTitle', 'кінетика розчинення · N<sub>Ag</sub>(t)/N<sub>Ag</sub>(0)');
  const A = axes(P, { xMin: x0, xMax: x1, yMin: 0, yMax: 1.08, logX: lg, xLabel: 't, с', yLabel: 'частка', yTicks: [0, 0.25, 0.5, 0.75, 1] });
  clip(P, A);
  line(ctx, X, F.map(r => r.surfAu), A.X, A.Y, COL.au, 1.6 * dpr, [5 * dpr, 3 * dpr]);
  line(ctx, X, F.map(r => r.ag), A.X, A.Y, COL.sim, 2.2 * dpr);
  {                                                      // пористість — з дрібних і повних записів; початкове значення (t = 0) ставимо на лівий край
    const Q = state.fine.filter(r => Number.isFinite(r.voidIn)).concat(state.rec.filter(r => r.t > 0)).sort((a, b) => a.t - b.t);
    line(ctx, Q.map(r => lg && r.t <= 0 ? x0 : r.t), Q.map(r => r.voidIn), A.X, A.Y, COL.por, 1.4 * dpr, [2 * dpr, 3 * dpr]);
  }
  ctx.restore();
  const last = state.rec[state.rec.length - 1];
  noteWrap(P, A, last ? `зараз: Ag ${fmtN(100 * last.ag, 3)} % · поверхня — Au на ${fmtN(100 * last.surfAu, 3)} %` + ` · пористість ${fmtN(100 * last.voidIn, 2)} %` : '');
  setHTML('kinLegend', legendHTML([{ color: COL.sim, text: 'частка Ag, що лишилася', info: 'obs_ag' }, { color: COL.au, dash: 'dashed', text: 'частка Au серед поверхневих атомів' }].concat([{ color: COL.por, dash: 'dotted', text: s.geom === 'particle' ? 'пористість у межах еквівалентної сфери' : 'пористість під профілем поверхні', info: 'obs_por' }])));
}

/* ============================================================
   ПАНЕЛЬ v · ПРОФІЛЬ
   ============================================================ */
function drawProf() {
  const P = beginPlot($('profGraph')), { ctx, dpr } = P, s = state.sim;
  let xs = [], occ = [], agf = [], xl, xMax, note;
  if (s.geom === 'particle') {
    setGraphInfo('prof', 'g_prof_p'); setTitle('profTitle', 'радіальний профіль · ρ(r), x<sub>Ag</sub>(r)');
    const R0 = s.R0h, nb = Math.max(8, Math.min(24, Math.round(state.R * 1.2))), rmax = 1.3 * R0, ag = new Float64Array(nb), au = new Float64Array(nb), all = new Float64Array(nb);
    const cx = s.Mx / 2, cy = s.My / 2, cz = s.Mz / 2;
    for (let z = 0, i = 0; z < s.Mz; z++) for (let y = 0; y < s.My; y++) for (let x = 0; x < s.Mx; x++, i++) {
      if ((x + y + z) & 1) continue; const r = Math.hypot(x - cx, y - cy, z - cz) / rmax; if (r >= 1) continue; const b = Math.floor(r * nb); all[b]++;
      const X = s.s[i]; if (X === AG) ag[b]++; else if (X === AU) au[b]++;
    }
    for (let b = 0; b < nb; b++) { if (!all[b]) continue; xs.push((b + 0.5) / nb * 1.3); occ.push((ag[b] + au[b]) / all[b]); agf.push(ag[b] + au[b] > 0 ? ag[b] / (ag[b] + au[b]) : NaN); }
    xl = 'r / R₀'; xMax = 1.3; note = `R₀ = ${state.R} міжатомних відстаней · пунктир — початковий склад x_Ag = ${state.c}`;
  } else {
    setGraphInfo('prof', 'g_prof_f'); setTitle('profTitle', 'профіль за глибиною · ρ(z), x<sub>Ag</sub>(z)');
    const ag = new Float64Array(s.Mz), au = new Float64Array(s.Mz), all = new Float64Array(s.Mz);
    for (let z = 0, i = 0; z < s.Mz; z++) for (let y = 0; y < s.My; y++) for (let x = 0; x < s.Mx; x++, i++) { if ((x + y + z) & s.odd) continue; all[z]++; const X = s.s[i]; if (X === AG) ag[z]++; else if (X === AU) au[z]++; }
    const g = s.odd ? 2 : 1;                             // (001): дві атомні площини на a; (111): кожен шар окремо, крок a/√3
    for (let z = 2; z + g <= s.Mz; z += g) { let a = 0, u = 0, n = 0;   // z < 2 — нерухома основа, не сплав: у профіль не входить
      for (let q = z; q < z + g; q++) { a += ag[q]; u += au[q]; n += all[q]; } xs.push((z + (g - 1) / 2) * s.layerA); occ.push((a + u) / n); agf.push(a + u > 0 ? a / (a + u) : NaN); }   // xs — центр шару (для (001) — середина пари площин)
    xl = 'z, сталих ґратки a (від низу основи)'; xMax = s.Mz * s.layerA; note = `початкова поверхня — верхній шар, z ≈ ${fmtN(s.surfTop, 3)} a · пунктир — початковий склад x_Ag = ${state.c}`;
  }
  const A = axes(P, { xMin: 0, xMax, yMin: 0, yMax: 1.1, xLabel: xl, yLabel: 'частка', yTicks: [0, 0.25, 0.5, 0.75, 1] });
  clip(P, A);
  hline(ctx, A, state.c, COL.ref, [3 * dpr, 3 * dpr], 0.7);
  if (s.geom === 'particle') vline(ctx, A, 1, COL.ref, [2 * dpr, 3 * dpr], 0.6); else vline(ctx, A, s.surfTop, COL.ref, [2 * dpr, 3 * dpr], 0.6);
  line(ctx, xs, occ, A.X, A.Y, cssv('--text'), 1.8 * dpr);
  line(ctx, xs, agf, A.X, A.Y, COL.sim, 2.2 * dpr);
  for (let k = 0; k < xs.length; k++) if (Number.isFinite(agf[k])) dot(ctx, A.X(xs[k]), A.Y(agf[k]), 2.4 * dpr, COL.sim);
  ctx.restore();
  noteWrap(P, A, note);
  setHTML('profLegend', legendHTML([{ color: cssv('--text'), text: 'густина ρ — частка зайнятих вузлів' }, { color: COL.sim, dot: true, text: 'x_Ag — частка Ag серед атомів' }, { color: COL.ref, dash: 'dashed', text: 'початковий склад' }]));
}

function updateStats() {
  const s = state.sim, r = state.rec[state.rec.length - 1], html = [];
  const wall = (performance.now() - state.evWall.t0) / 1000;
  html.push(stat('t', 'модельний час, с', fmtT(s.t), 'exact'));
  html.push(stat('φ', 'потенціал, еВ', s.phi.toFixed(3)));
  html.push(stat('N<sub>Ag</sub>/N<sub>Ag</sub>(0)', 'срібла лишилося від початкового', fmtN(100 * s.nAg / s.nAg0, 3) + ' %'));
  html.push(stat('x<sub>Ag</sub>', 'атомна частка Ag у зразку', fmtN(s.nAg + s.nAu > 0 ? s.nAg / (s.nAg + s.nAu) : NaN, 3)));   // N_Ag/(N_Ag + N_Au) — саме цю величину наводять Li et al. (2022)
  html.push(stat('N<sub>розч</sub>', 'розчинено атомів Ag', String(s.nDiss)));
  html.push(stat('θ<sub>Au</sub>', 'частка Au на поверхні', fmtN(100 * r.surfAu, 3) + ' %'));
  html.push(stat('N<sub>пов</sub>', 'поверхневих атомів', String(r.nS)));
  html.push(stat('пористість', s.geom === 'particle' ? `у сфері R<sub>e</sub> = ${fmtN(r.Re, 3)} d` : `під профілем поверхні (висота ≈ ${fmtN(r.h, 2)} a)`, fmtN(100 * r.voidIn, 3) + ' %'));
  html.push(stat('кластер', 'частка атомів у найбільшому', fmtN(100 * r.largest, 4) + ' %'));
  html.push(stat('закриті порожнини', 'вузлів, не з\'єднаних з електролітом', String(r.closed)));
  html.push(stat('Ag лише біля них', s.openOnly ? 'атомів · їхня частка в Σk<sub>E</sub> (заблоковано)' : 'атомів · частка швидкості розчинення', `${r.agClosed} · ${fmtN(100 * r.closedRate, 2)} %`));
  html.push(stat('подій', 'стрибків · розчинень', `${fmtN(s.nHop, 3)} · ${s.nDiss}`));
  setHTML('statGrid', html.join(''));
}
function updateProgress() {
  const s = state.sim, wall = (performance.now() - state.evWall.t0) / 1000;
  setHTML('progressLine', `t = <b>${fmtT(s.t)} с</b> модельного часу · ${fmtN(s.events, 3)} подій` + (state.playing && wall > 1 ? ` · ≈ ${fmtN((s.events - state.evWall.ev0) / wall, 2)} подій/с` : '') + ' · без обмежень — до «Паузи»');
}
function updateNotes() {
  setHTML('latLegend', [`<span><span class="sw" style="background:${COL.Ag}"></span>Ag</span>`, `<span><span class="sw" style="background:${COL.Au}"></span>Au</span>`].concat(state.geom === 'film' ? [`<span><span class="sw" style="background:${COL.fix}"></span>основа</span>`] : []).join(''));
  $('latTitle').textContent = state.geom === 'film' ? `плівка сплаву Ag–Au, грань (${state.orient})` : 'наночастинка Ag–Au';
  const s = state.sim;
  $('latSub').textContent = s ? (state.geom === 'film' ? `· ${fmtN(s.ext[0] / 2, 3)} × ${fmtN(s.ext[1] / 2, 3)} a, товщина ${fmtN(s.surf0, 3)} a (ребро ≈ ${fmtN(0.408 * state.R, 2)} нм), ${s.nAg0 + s.nAu0} атомів` : `· R = ${state.R} d ≈ ${fmtN(0.577 * state.R, 2)} нм у діаметрі, ${s.nAg0 + s.nAu0} атомів`) : '';
}
function redraw() { if (!state.sim) return; drawLattice(); drawKin(); drawProf(); updateStats(); updateProgress(); attachLegendTips(); }

/* ============================================================
   КЕРУВАННЯ
   ============================================================ */
function syncControls() {
  const tg = (id, key, v) => document.querySelectorAll(`#${id} button`).forEach(b => b.classList.toggle('active', b.dataset[key] === v));
  geomDD && geomDD.setValue(state.geom); modeDD && modeDD.setValue(state.mode); orientDD && orientDD.setValue(state.orient); $('orientGroup').hidden = state.geom !== 'film'; tg('axisToggle', 'x', state.xAxis); tg('kinToggle', 'v', state.kinView); tg('latView', 'v', state.latView); tg('volShow', 'v', state.volShow);
  $('volCut').checked = state.volCut; $('dissAll').checked = state.dissAll; $('openOnly').checked = state.openOnly;
  $('dissAllCard').classList.toggle('on', state.dissAll); $('openOnlyCard').classList.toggle('on', state.openOnly);
  const film = state.geom === 'film';
  $('R_slider').min = film ? 8 : 4; $('R_slider').max = film ? 60 : 20; $('R_slider').value = state.R;
  { const Rs = $('R_slider'), lo = film ? '8 a' : '4 d', hi = film ? '60 a' : '20 d'; Rs.dataset.lo = lo; Rs.dataset.hi = hi;   // підписи меж повзунка — для поточного зразка
    const rr = Rs.parentElement.querySelector('.slider-range'); if (rr) { rr.children[0].textContent = lo; rr.children[1].textContent = hi; } }
  $('R_name').innerHTML = film ? 'L · розмір плівки (у сталих ґратки)' : 'R · радіус частинки';
  $('R_val').textContent = film ? `${state.R} a ≈ ${fmtN(0.408 * state.R, 2)} нм` : `${state.R} d ≈ ${fmtN(0.577 * state.R, 2)} нм`;
  $('c_slider').value = state.c; $('c_val').textContent = state.c.toFixed(2);
  $('phi_slider').value = state.phi; $('phi_val').textContent = state.mode === 'sweep' ? `розгортка ${PHI0}–${PHI1}` : state.phi.toFixed(3) + ' еВ';
  $('phi_slider').disabled = state.mode === 'sweep';
  $('rate_slider').value = state.rateIdx; $('rate_val').textContent = fmtN(RATES[state.rateIdx], 2) + ' еВ/с';
  $('blk_rate').style.opacity = state.mode === 'sweep' ? 1 : 0.4; $('rate_slider').disabled = state.mode !== 'sweep';
  $('blk_phi').style.opacity = state.mode === 'sweep' ? 0.4 : '';
  $('speed_slider').value = state.speedIdx; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×';
  if (state.sim) { $('z_slider').max = state.sim.Mz - 1; $('z_slider').value = state.zSlice; $('sliceNote').textContent = state.sim.odd ? `z = ${state.zSlice} з ${state.sim.Mz} (площини через a/2)` : `шар ${state.zSlice} з ${state.sim.Mz} (шари (111) через a/√3)`; }
  $('volNote').textContent = state.volCut ? 'показано половину зразка — видно внутрішню будову' : 'показано весь зразок';
  applyLocks();
}
/* Після «Старт» фізичні параметри, сценарій, вибір зразка й режиму потенціалу та правила розчинення
   заблоковані, щоб дослід не змінювався посеред прогону; розблоковує їх лише «Скинути» (пауза — ні).
   Швидкість часу, вісь графіків і перемикачі вигляду лишаються доступними. */
const LOCKABLE = ['R', 'c', 'phi', 'rate'];
const LOCK_SWITCHES = ['openOnly', 'dissAll'];
const LOCK_REASON = 'Змінюється лише до старту. Натисніть «Скинути».';
function applyLocks() {
  if (!state.paramsLocked) return;
  for (const k of LOCKABLE) {
    const sl = $(k + '_slider'), blk = $('blk_' + k);
    if (sl) sl.disabled = true;
    if (blk) { blk.style.opacity = 0.4; blk.classList.add('is-locked'); blk.title = LOCK_REASON; }
  }
  for (const k of LOCK_SWITCHES) { $(k).disabled = true; $(k + 'Card').classList.add('is-locked'); $(k + 'Card').title = LOCK_REASON; }
  for (const d of [scenDD, geomDD, modeDD, orientDD]) if (d) { d.setDisabled(true); d.element.title = LOCK_REASON; }
}
function setParamsLocked(locked) {
  state.paramsLocked = locked;
  if (locked) { applyLocks(); return; }
  for (const k of LOCKABLE) {
    const sl = $(k + '_slider'), blk = $('blk_' + k);
    if (sl) sl.disabled = false;
    if (blk) { blk.style.opacity = ''; blk.classList.remove('is-locked'); blk.title = ''; }
  }
  for (const k of LOCK_SWITCHES) { $(k).disabled = false; $(k + 'Card').classList.remove('is-locked'); $(k + 'Card').title = ''; }
  for (const d of [scenDD, geomDD, modeDD, orientDD]) if (d) { d.setDisabled(false); d.element.title = ''; }
  syncControls();                                      // повертає вимкнення φ і dφ/dt залежно від режиму потенціалу
}
function toCustom() { if (state.scen !== 'custom') { state.scen = 'custom'; scenDD.setValue('custom'); } }
let scenDD, geomDD, modeDD, orientDD;
function applyScenario(v) {
  const p = SCENARIOS.find(q => q.value === v);
  state.scen = v; scenDD && scenDD.setValue(v);
  if (p.geom) {
    Object.assign(state, { geom: p.geom, R: p.R, c: p.c, phi: p.phi, mode: p.mode, orient: p.orient || '001' });
    if (p.rate) state.rateIdx = RATES.indexOf(p.rate);
    state.kinView = p.mode === 'sweep' ? 'pol' : 'ag';
  }
  state.playing = false; updateStatusPill();
  makeSim(false);
}
function restart() { state.playing = false; updateStatusPill(); makeSim(false); }
function download(href, name) { const a = document.createElement('a'); a.download = name; a.href = href; a.click(); }
function exportCSV() {
  const s = state.sim;
  const head = [`# Модель 12.1 (dealloying Ag–Au, модель Ерлебахера): зразок=${s.geom}, ${s.geom === 'film' ? 'L=' + state.R + ' a, грань (' + s.orient + ')' : 'R=' + state.R + ' d'}, xAg=${state.c}, режим=${state.mode}, ${state.mode === 'sweep' ? 'dphi/dt=' + RATES[state.rateIdx] + ' eV/s' : 'phi=' + state.phi + ' eV'}`,
    `# EB=0.15 eV, T=300 K, nu_D=1e13 1/s, nu_E=1e4 1/s, розчинення при n<=${state.sim.maxDissN}, seed=${state.seed}; КМК n-кратного шляху (BKL); версія 12.1-r4, розчинення ${state.sim.openOnly ? 'лише з відкритої поверхні' : 'й у закриті порожнини'}`,
    '# t — модельний час (с); phi — потенціал (еВ); Ag_left — N_Ag/N_Ag(0); I — струм розчинення (атомів/с) між записами; surfAu — частка Au серед поверхневих атомів; void — пористість (частинка: у межах еквівалентної сфери R_e = sqrt(5/3) R_g; плівка: під профілем поверхні); largest — частка атомів у найбільшому кластері; closed — закритих порожніх вузлів; Ag_closed — атомів Ag, усі порожні сусіди яких закриті; closed_rate — їхня частка в сумарній частоті розчинення'];
  const rows = state.rec.map(r => [r.t, r.phi, r.ag, r.I, r.surfAu, r.nS, r.voidIn, r.largest, r.closed, r.agClosed, r.closedRate, r.events].map(v => Number.isFinite(v) ? +(+v).toPrecision(7) : '').join(','));
  const url = URL.createObjectURL(new Blob([head.join('\n') + '\nt,phi,Ag_left,I,surfAu,N_surf,void,largest,closed,Ag_closed,closed_rate,events\n' + rows.join('\n')], { type: 'text/csv' }));
  download(url, `dealloying_12_1_${state.scen}.csv`); setTimeout(() => URL.revokeObjectURL(url), 1000);
}
let docsRendered = false, katexTries = 0;
function renderDocsFormulas() {
  if (docsRendered) return;
  if (typeof katex === 'undefined') {
    if (katexTries++ < 15) { setTimeout(renderDocsFormulas, 200); return; }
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
  $('startBtn').addEventListener('click', () => { state.playing = true; setParamsLocked(true); state.evWall = { t0: performance.now(), ev0: state.sim.events }; updateStatusPill(); });
  $('pauseBtn').addEventListener('click', () => { state.playing = false; updateStatusPill(); redraw(); });
  $('resetBtn').addEventListener('click', () => { state.playing = false; setParamsLocked(false); updateStatusPill(); makeSim(true); });
  $('csvBtn').addEventListener('click', exportCSV);
  $('seedInput') && $('seedInput').addEventListener('change', () => { const v = Math.floor(+$('seedInput').value); if (v > 0) { state.seed = v; restart(); } });
  const tog = (id, key, fn) => document.querySelectorAll(`#${id} button`).forEach(b => b.addEventListener('click', () => { if (!b.disabled) fn(b.dataset[key]); }));
  tog('axisToggle', 'x', v => { state.xAxis = v; syncControls(); drawKin(); });
  tog('kinToggle', 'v', v => { state.kinView = v; syncControls(); drawKin(); });
  tog('latView', 'v', v => { state.latView = v; syncControls(); drawLattice(); });
  tog('volShow', 'v', v => { state.volShow = v; syncControls(); drawLattice(); });
  $('volCut').addEventListener('change', () => { state.volCut = $('volCut').checked; syncControls(); drawLattice(); });
  $('volAuto').addEventListener('change', () => { KVol.cam.auto = $('volAuto').checked; });
  $('z_slider').addEventListener('input', () => { state.zSlice = +$('z_slider').value; syncControls(); drawLattice(); });
  const live = (id, set) => {
    $(id).addEventListener('input', () => { set(+$(id).value); syncControls(); });
    $(id).addEventListener('change', () => { toCustom(); restart(); });
  };
  live('R_slider', v => { state.R = v; });
  live('c_slider', v => { state.c = Math.round(v * 100) / 100; });
  live('phi_slider', v => { state.phi = Math.round(v * 1000) / 1000; });
  live('rate_slider', v => { state.rateIdx = v; });
  $('dissAll').addEventListener('change', () => { state.dissAll = $('dissAll').checked; toCustom(); restart(); });
  $('openOnly').addEventListener('change', () => { state.openOnly = $('openOnly').checked; toCustom(); restart(); });
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; syncControls(); });
  $('pngLatBtn').addEventListener('click', () => {
    if (!volOn()) { download(window.labExportShot ? labExportShot($('latCanvas'), redraw) : $('latCanvas').toDataURL(), 'dealloying_slice.png'); return; }
    window.LAB_EXPORT = true; drawLattice(); // кадр без підказок і статусних рядків
    const a = $('volCanvas'), b = $('volOverlay'), cv = document.createElement('canvas'); cv.width = a.width; cv.height = a.height;
    const cx = cv.getContext('2d'); cx.drawImage(a, 0, 0); cx.drawImage(b, 0, 0);
    window.LAB_EXPORT = false; drawLattice();
    download(window.labCropPNG ? labCropPNG(cv) : cv.toDataURL(), 'dealloying_volume.png');
  });
  for (const [b, c] of Object.entries({ pngKinBtn: 'kinGraph', pngProfBtn: 'profGraph' })) $(b).addEventListener('click', () => download(window.labExportShot ? labExportShot($(c), redraw) : $(c).toDataURL(), `dealloying_${c}.png`));
  initGraphTips();
  attachInfoTooltips();
  window.addEventListener('resize', () => redraw());
}
function mountDropdowns() {
  scenDD = buildCustomDropdown({ options: SCENARIOS, value: state.scen, onChange: v => { if (v !== 'custom') applyScenario(v); else { state.scen = 'custom'; updateNotes(); } } });
  $('scenMount').appendChild(scenDD.element);
  geomDD = buildCustomDropdown({ options: GEOM_OPTIONS, value: state.geom, onChange: v => { if (v === state.geom) return; state.geom = v; state.R = v === 'film' ? 14 : 12; toCustom(); restart(); } });
  $('geomMount').appendChild(geomDD.element);
  orientDD = buildCustomDropdown({ options: ORIENT_OPTIONS, value: state.orient, onChange: v => { if (v === state.orient) return; state.orient = v; toCustom(); restart(); } });
  $('orientMount').appendChild(orientDD.element);
  modeDD = buildCustomDropdown({ options: MODE_OPTIONS, value: state.mode, onChange: v => { if (v === state.mode) return; state.mode = v; state.kinView = v === 'sweep' ? 'pol' : 'ag'; toCustom(); restart(); } });
  $('modeMount').appendChild(modeDD.element);
}

KVol.init($('volCanvas'), $('volOverlay'), () => { if (!state.playing) drawLattice(); });
bindUI(); mountDropdowns(); applyScenario('porous'); setupDocsToc(); requestAnimationFrame(loop);

(function () {
  const btn = document.createElement('button');
  btn.type = 'button'; btn.className = 'to-top'; btn.setAttribute('aria-label', 'Нагору'); btn.innerHTML = '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 19V5"/><path d="M5 12l7-7 7 7"/></svg>';
  document.body.appendChild(btn);
  btn.addEventListener('click', () => window.scrollTo({ top: 0, behavior: 'smooth' }));
  const upd = () => btn.classList.toggle('show', window.scrollY > 700);
  window.addEventListener('scroll', upd, { passive: true }); upd();
})();
