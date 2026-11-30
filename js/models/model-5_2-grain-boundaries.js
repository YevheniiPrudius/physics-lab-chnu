/* Пряме моделювання 2D-полікристала: мережа границь зерен з проміжними вузлами (front tracking / vertex dynamics).
   Межа рухається за кривиною: v = M σ κ (Мулінз, 1956). Потрійний стик має власну рухливість m: його тертя
   ζ = 1/m + Σl/(2M) (власне тертя стику + тертя прилеглих половинок сегментів), сила — сума натягів σ Σ t_i.
   m → ∞ — контроль кривиною (кути → 120°); m мале — контроль стиками (Gottstein, Shvindlerman).
   Періодичний квадрат L×L; різниці координат — за мінімальним образом.
   Топологічні події: T1 (перемикання сусідів на короткій межі), T2 (зникнення тристороннього зерна). */
let _ns = 88172645;
function nRnd() { _ns ^= _ns << 13; _ns ^= _ns >>> 17; _ns ^= _ns << 5; _ns >>>= 0; return (_ns || 1) / 4294967296; }
function nSeed(s) { _ns = (s >>> 0) || 1; }

class Net {
  constructor(N, opt = {}) {
    this.L = 1; this.M = 1; this.sigma = 1; this.mj = opt.mj ?? Infinity;
    this.hf = opt.hf ?? 0.35;  this.t = 0; this.nstep = 0; this.events = { T1: 0, T2: 0 };
    this.layout = opt.layout || 'random'; this.hexK = opt.hexK || 10; this.hfix = opt.hfix || 0; this.special = -1; this.triR = opt.triR ?? 0.45;
    this.build(N, opt.lloyd ?? 2);
  }
  /* мінімальний образ */
  dx(a) { const L = this.L; return a - L * Math.round(a / L); }
  wrap(a) { const L = this.L; a %= L; return a < 0 ? a + L : a; }

  /* ---------- початкова структура: періодична діаграма Вороного ---------- */
  build(N, lloyd) {
    const L = this.L;
    let S = [];
    if (this.layout === 'triangle') {
      // гексагональна ґратка k×k (злегка стиснута до квадрата) + одне зерно в стику трьох шестикутників → тристороннє зерно (тест Гусака–Ту, дод. A)
      const k = 14, m = 16;                                   // 16/14 ≈ 2/√3: майже правильні шестикутники; парне m — ряди замикаються періодично
      for (let j = 0; j < m; j++) for (let i = 0; i < k; i++) S.push([(i + 0.5 * (j & 1) + 0.25) * L / k, (j + 0.5) * L / m]);
      S = S.map(q => [this.wrap(q[0] + 2e-4 * (nRnd() - 0.5)), this.wrap(q[1] + 2e-4 * (nRnd() - 0.5))]);   // зняти точне виродження ґратки
      lloyd = 0; N = S.length;
    } else for (let i = 0; i < N; i++) S.push([nRnd() * L, nRnd() * L]);
    let cells;
    for (let it = 0; it <= lloyd; it++) {
      cells = this.voronoi(S);
      if (it < lloyd) S = cells.map((c, i) => { let ax = 0, ay = 0, A = 0; const p = c.poly; for (let k = 0; k < p.length; k++) { const q = p[(k + 1) % p.length], cr = p[k][0] * q[1] - q[0] * p[k][1]; A += cr; ax += (p[k][0] + q[0]) * cr; ay += (p[k][1] + q[1]) * cr; } return [this.wrap(S[i][0] + ax / (3 * A)), this.wrap(S[i][1] + ay / (3 * A))]; });
    }
    // вершини: ключ за округленими координатами
    const key = (x, y) => Math.round(this.wrap(x) * 1e6) % 1e6 + ',' + Math.round(this.wrap(y) * 1e6) % 1e6;
    const J = [], jmap = new Map();
    const getJ = (x, y) => { const k = key(x, y); let id = jmap.get(k); if (id === undefined) { id = J.length; J.push({ x: this.wrap(x), y: this.wrap(y), b: [], alive: true }); jmap.set(k, id); } return id; };
    const B = [], bmap = new Map();
    cells.forEach((c, gi) => {
      const p = c.poly, sx = S[gi][0], sy = S[gi][1];
      const ids = p.map(q => getJ(sx + q[0], sy + q[1]));
      for (let k = 0; k < ids.length; k++) {
        const a = ids[k], b = ids[(k + 1) % ids.length], kk = a < b ? a + '_' + b : b + '_' + a;
        let e = bmap.get(kk);
        if (e === undefined) { e = B.length; B.push({ j0: a, j1: b, pts: [], gL: gi, gR: -1, alive: true }); bmap.set(kk, e); J[a].b.push(e); J[b].b.push(e); }
        else { if (B[e].j0 === a) throw new Error('orientation'); B[e].gR = gi; }
      }
    });
    for (const j of J) if (j.b.length !== 3) throw new Error('vertex degree ' + j.b.length);
    for (const e of B) if (e.gR < 0) throw new Error('open boundary');
    this.J = J; this.B = B; this.nG = N; this.gAlive = new Uint8Array(N).fill(1); this.gEv = new Uint32Array(N);
    this.h = this.hfix || this.hf * L / Math.sqrt(N);                 // цільова довжина сегмента
    if (this.layout === 'triangle') {
      // стик, найближчий до центру квадрата, замінюємо малим тристороннім зерном
      let best = -1, bd = 1e9; this.J.forEach((j, id) => { const d = Math.hypot(this.dx(j.x - 0.5 * L), this.dx(j.y - 0.5 * L)); if (d < bd) { bd = d; best = id; } });
      this.special = this.insertTriangle(best, this.triR * L / 14);
    }
    this.resampleAll();
  }
  /* комірки Вороного: перетин півплощин з найближчими сусідами (з урахуванням періодичних образів) */
  voronoi(S) {
    const L = this.L, N = S.length, out = [];
    // сітка для пошуку сусідів
    const G = Math.max(1, Math.floor(Math.sqrt(N / 2))), cell = L / G, grid = Array.from({ length: G * G }, () => []);
    S.forEach((s, i) => grid[Math.min(G - 1, Math.floor(s[1] / cell)) * G + Math.min(G - 1, Math.floor(s[0] / cell))].push(i));
    for (let i = 0; i < N; i++) {
      const [sx, sy] = S[i], cx = Math.floor(sx / cell), cy = Math.floor(sy / cell);
      const nb = [];
      for (let dy = -3; dy <= 3; dy++) for (let dx = -3; dx <= 3; dx++) {
        const gx = ((cx + dx) % G + G) % G, gy = ((cy + dy) % G + G) % G;
        for (const j of grid[gy * G + gx]) { if (j === i) continue; const ex = this.dx(S[j][0] - sx), ey = this.dx(S[j][1] - sy); nb.push([ex, ey, ex * ex + ey * ey]); }
      }
      nb.sort((a, b) => a[2] - b[2]);
      const R = 3 * cell;
      let poly = [[-R, -R], [R, -R], [R, R], [-R, R]];
      for (const [ex, ey, d2] of nb) {
        // півплощина: p·e ≤ |e|²/2
        let maxd = 0; for (const q of poly) maxd = Math.max(maxd, q[0] * q[0] + q[1] * q[1]);
        if (d2 / 4 > maxd) break;                                    // далі сусіди вже не ріжуть
        const c = d2 / 2, np = [];
        for (let k = 0; k < poly.length; k++) {
          const p = poly[k], q = poly[(k + 1) % poly.length];
          const fp = p[0] * ex + p[1] * ey - c, fq = q[0] * ex + q[1] * ey - c;
          if (fp <= 0) np.push(p);
          if ((fp < 0) !== (fq < 0) && fp !== 0 && fq !== 0) { const s = fp / (fp - fq); np.push([p[0] + s * (q[0] - p[0]), p[1] + s * (q[1] - p[1])]); }
        }
        poly = np;
      }
      poly = poly.filter((q, k) => { const r = poly[(k + 1) % poly.length]; return Math.hypot(q[0] - r[0], q[1] - r[1]) > 1e-9; });
      out.push({ poly });
    }
    return out;
  }
  /* точки межі від j0 до j1 у розгорнутих координатах (починаючи з j0) */
  chain(e) {
    const b = this.B[e], J0 = this.J[b.j0], J1 = this.J[b.j1], P = [[J0.x, J0.y]];
    let px = J0.x, py = J0.y;
    for (const q of b.pts) { px += this.dx(q[0] - px); py += this.dx(q[1] - py); P.push([px, py]); }
    px += this.dx(J1.x - px); py += this.dx(J1.y - py); P.push([px, py]);
    return P;
  }
  length(e) { const P = this.chain(e); let s = 0; for (let k = 1; k < P.length; k++) s += Math.hypot(P[k][0] - P[k - 1][0], P[k][1] - P[k - 1][1]); return s; }
  /* перерозбиття: сегменти в межах [0.5h, 1.5h] */
  resample(e) {
    const P = this.chain(e), h = this.h, out = [];
    // сумарна довжина і рівномірне перерозбиття вздовж ламаної, якщо сегменти вийшли за межі
    const seg = []; let Ltot = 0; for (let k = 1; k < P.length; k++) { const l = Math.hypot(P[k][0] - P[k - 1][0], P[k][1] - P[k - 1][1]); seg.push(l); Ltot += l; }
    let ok = true; for (const l of seg) if (l > 1.6 * h || (l < 0.4 * h && P.length > 2)) { ok = false; break; }
    if (ok) return;
    const n = Math.max(1, Math.round(Ltot / h));
    let k = 0, acc = 0;
    for (let m = 1; m < n; m++) {
      const target = Ltot * m / n;
      while (k < seg.length - 1 && acc + seg[k] < target) { acc += seg[k]; k++; }
      const f = seg[k] > 0 ? (target - acc) / seg[k] : 0;
      out.push([this.wrap(P[k][0] + f * (P[k + 1][0] - P[k][0])), this.wrap(P[k][1] + f * (P[k + 1][1] - P[k][1]))]);
    }
    this.B[e].pts = out;
  }
  resampleAll() { this.B.forEach((b, e) => { if (b.alive) this.resample(e); }); }

  /* ---------- динаміка ---------- */
  step() {
    const B = this.B, J = this.J, M = this.M, sg = this.sigma;
        for (const j of J) if (j.alive) { j.fx = 0; j.fy = 0; j.zl = 0; j.zxx = 0; j.zxy = 0; j.zyy = 0; }
    let hmin = Infinity;
    const moves = [];
    for (let e = 0; e < B.length; e++) {
      const b = B[e]; if (!b.alive) continue;
      const P = this.chain(e), n = P.length;
      const T = [], l = [];
      for (let k = 1; k < n; k++) { const ex = P[k][0] - P[k - 1][0], ey = P[k][1] - P[k - 1][1], d = Math.hypot(ex, ey) || 1e-12; T.push([ex / d, ey / d]); l.push(d); if (d < hmin) hmin = d; }
      // внутрішні вузли: v = Mσ·2(t₊ − t₋)/(l₋ + l₊)
      const v = [];
      for (let k = 1; k < n - 1; k++) { const c = 2 * M * sg / (l[k - 1] + l[k]); v.push([c * (T[k][0] - T[k - 1][0]), c * (T[k][1] - T[k - 1][1])]); }
      moves.push([e, v]);
      // стики: натяг уздовж межі від стику і тензор тертя від першого сегмента
      const a = J[b.j0], z = J[b.j1];
      a.fx += sg * T[0][0]; a.fy += sg * T[0][1]; a.zl += l[0]; a.zxx += l[0] * T[0][1] * T[0][1]; a.zyy += l[0] * T[0][0] * T[0][0]; a.zxy -= l[0] * T[0][0] * T[0][1];
      z.fx -= sg * T[n - 2][0]; z.fy -= sg * T[n - 2][1]; z.zl += l[n - 2]; z.zxx += l[n - 2] * T[n - 2][1] * T[n - 2][1]; z.zyy += l[n - 2] * T[n - 2][0] * T[n - 2][0]; z.zxy -= l[n - 2] * T[n - 2][0] * T[n - 2][1];
    }
    // крок за стійкістю явної схеми
    const dt = 0.12 * hmin * hmin / (M * sg);
    for (const [e, v] of moves) { const p = B[e].pts; for (let k = 0; k < p.length; k++) { p[k][0] = this.wrap(p[k][0] + dt * v[k][0]); p[k][1] = this.wrap(p[k][1] + dt * v[k][1]); } }
    // стики: тертя лише від нормального руху кожної гілки, Z = I/m + Σ (l_i/2M) n_i n_iᵀ (ковзання стику вздовж гілки нічого не коштує);
    // швидкість v = Z⁻¹·σ Σ t_i. При m → ∞ кути прямують до 120° (контроль кривиною), при малому m стик гальмує межі.
    const im = Number.isFinite(this.mj) ? 1 / this.mj : 0;
    for (const j of J) if (j.alive) {
      const zxx = im + j.zxx / (2 * M), zyy = im + j.zyy / (2 * M), zxy = j.zxy / (2 * M), det = zxx * zyy - zxy * zxy;
      j.x = this.wrap(j.x + dt * (zyy * j.fx - zxy * j.fy) / det); j.y = this.wrap(j.y + dt * (zxx * j.fy - zxy * j.fx) / det);
    }
    this.t += dt;
    if (++this.nstep % 50 === 0 && !this.hfix) this.h = this.hf * this.L / Math.sqrt(Math.max(4, this.alive()));   // крок сітки росте разом із зернами
    this.resampleAll();
    this.topology();
    return dt;
  }

  /* ---------- зерна: сторони і площі ---------- */
  grainSides() {
    const n = new Int32Array(this.nG);
    for (const b of this.B) if (b.alive) { n[b.gL]++; n[b.gR]++; }
    return n;
  }
  /* площа за формулою Гріна відносно опорної точки зерна (без потреби впорядковувати межі) */
  areasGreen() {
    const A = new Float64Array(this.nG), ref = new Float64Array(2 * this.nG).fill(NaN);
    for (let e = 0; e < this.B.length; e++) {
      const b = this.B[e]; if (!b.alive) continue;
      const P = this.chain(e);
      for (const [g, sgn] of [[b.gL, 1], [b.gR, -1]]) {
        if (Number.isNaN(ref[2 * g])) { ref[2 * g] = P[0][0]; ref[2 * g + 1] = P[0][1]; }
        const ox = P[0][0] - this.dx(P[0][0] - ref[2 * g]), oy = P[0][1] - this.dx(P[0][1] - ref[2 * g + 1]);   // зсув, що ставить межу поруч з опорною точкою
        let s = 0;
        for (let k = 1; k < P.length; k++) { const x0 = P[k - 1][0] - ox, y0 = P[k - 1][1] - oy, x1 = P[k][0] - ox, y1 = P[k][1] - oy; s += x0 * y1 - x1 * y0; }
        A[g] += sgn * s / 2;
      }
    }
    return A;
  }

  /* площі за замкненими контурами зерен (обхід, зшитий з меж послідовно, тож періодичність ураховано узгоджено навіть
     для великих зерен); якщо контур зібрати не вдалось — запасний розрахунок формулою Гріна відносно опорної точки */
  areas() {
    // площа кожного живого зерна — лише з замкненого контуру; якщо контур не склався, площа = NaN
    // і зерно рахується в this.loopFail (інтерфейс зупиняє симуляцію з повідомленням), без тихого запасного методу
    const A = new Float64Array(this.nG).fill(0), loops = this.grainLoops(); let fail = 0;
    for (let g = 0; g < this.nG; g++) if (this.gAlive[g] && !loops.has(g)) { A[g] = NaN; fail++; }
    for (const [g, p] of loops) { let s = 0; for (let k = 0; k < p.length - 1; k++) s += p[k][0] * p[k + 1][1] - p[k + 1][0] * p[k][1]; A[g] = s / 2; if (!(A[g] > 0)) fail++; }
    this.loopFail = fail;
    return A;
  }
  /* сума площ живих зерен — контроль геометрії (має дорівнювати L²) */
  totalArea() { const A = this.areas(); let s = 0; for (let g = 0; g < this.nG; g++) if (this.gAlive[g]) s += A[g]; return s; }
  /* ---------- топологія ---------- */
  topology() {
    const eps = 0.25 * this.h;
    for (let guard = 0; guard < 50; guard++) {
      let did = false;
      const nS = this.grainSides();
      for (let e = 0; e < this.B.length; e++) {
        const b = this.B[e]; if (!b.alive || b.pts.length > 0) continue;
        if (this.length(e) >= eps) continue;
        if (nS[b.gL] <= 3 || nS[b.gR] <= 3) { const g = nS[b.gL] <= 3 ? b.gL : b.gR; if (this.T2(g)) { did = true; break; } }
        else if (this.T1(e)) { did = true; break; }
      }
      if (!did) {
        // тристоронні зерна з дуже малою площею
        const A = this.areasGreen(), nS2 = this.grainSides();   // для малих тристоронніх зерен точно й дешевше
        for (let g = 0; g < this.nG; g++) if (this.gAlive[g] && nS2[g] === 3 && A[g] < 0.6 * eps * eps * 3) { if (this.T2(g)) { did = true; break; } }
      }
      if (!did) {
        for (let g = 0; g < this.nG; g++) if (this.gAlive[g] && nS[g] <= 2) { if (this.T2small(g)) { did = true; break; } }
      }
      if (!did) break;
    }
  }
  /* межа між стиками A і B: інші межі при стиках */
  others(j, e) { return this.J[j].b.filter(x => x !== e); }
  /* яке зерно, крім g, прилягає до межі x */
  otherGrain(x, g) { const b = this.B[x]; return b.gL === g ? b.gR : b.gL; }
  touches(x, g) { const b = this.B[x]; return b.gL === g || b.gR === g; }
  setEnd(x, jOld, jNew) { const b = this.B[x]; if (b.j0 === jOld) b.j0 = jNew; else if (b.j1 === jOld) b.j1 = jNew; else throw new Error('setEnd'); }

  /* обернена до T2 операція: стик j замінюється тристороннім зерном з вершинами на відстані r уздовж трьох гілок */
  insertTriangle(j, r) {
    const J0 = this.J[j], br = J0.b.slice();
    const info = br.map(e => { const P = this.chain(e), b = this.B[e], fromStart = b.j0 === j; const q = fromStart ? P[1] : P[P.length - 2], p = fromStart ? P[0] : P[P.length - 1]; const ang = Math.atan2(q[1] - p[1], q[0] - p[0]); return { e, ang, ux: Math.cos(ang), uy: Math.sin(ang), fromStart }; });
    info.sort((a, b) => a.ang - b.ang);                      // проти годинникової стрілки
    const g = this.nG++; const ga = new Uint8Array(this.nG); ga.set(this.gAlive); ga[g] = 1; this.gAlive = ga; const ge = new Uint32Array(this.nG); ge.set(this.gEv); this.gEv = ge;
    const nj = info.map(o => { const id = this.J.length; this.J.push({ x: this.wrap(J0.x + r * o.ux), y: this.wrap(J0.y + r * o.uy), b: [o.e], alive: true }); this.setEnd(o.e, j, id); return id; });
    // зрізаємо точки гілок, що опинились ближче за r до старого стику
    for (const o of info) { const b = this.B[o.e]; b.pts = b.pts.filter(q => Math.hypot(this.dx(q[0] - J0.x), this.dx(q[1] - J0.y)) > 1.05 * r); }
    for (let k = 0; k < 3; k++) {
      const a = info[k], c = info[(k + 1) % 3];
      // клин між гілками a і c (CCW) — спільне для них зерно
      const ba = this.B[a.e], bc = this.B[c.e];
      const wedge = [ba.gL, ba.gR].find(x => x === bc.gL || x === bc.gR);
      const id = this.B.length; this.B.push({ j0: nj[k], j1: nj[(k + 1) % 3], pts: [], gL: g, gR: wedge, alive: true });
      this.J[nj[k]].b.push(id); this.J[nj[(k + 1) % 3]].b.push(id);
    }
    J0.alive = false;
    return g;
  }
  T1(e) {
    const b = this.B[e], A = b.j0, Bj = b.j1, GL = b.gL, GR = b.gR;
    const oa = this.others(A, e), ob = this.others(Bj, e);
    if (oa.length !== 2 || ob.length !== 2) return false;
    const aL = oa.find(x => this.touches(x, GL)), aR = oa.find(x => this.touches(x, GR));
    const bL = ob.find(x => this.touches(x, GL)), bR = ob.find(x => this.touches(x, GR));
    if (aL === undefined || aR === undefined || bL === undefined || bR === undefined || aL === aR || bL === bR) return false;
    const G3 = this.otherGrain(aL, GL), G4 = this.otherGrain(bL, GL);
    if (G3 === G4 || G3 === GL || G3 === GR || G4 === GL || G4 === GR) return false;
    // геометрія: середина і нормаль до старої межі
    const Ja = this.J[A], Jb = this.J[Bj];
    let tx = this.dx(Jb.x - Ja.x), ty = this.dx(Jb.y - Ja.y); const d = Math.hypot(tx, ty) || 1e-12; tx /= d; ty /= d;
    if (d < 1e-9) { tx = 1; ty = 0; }
    const mx = Ja.x + this.dx(Jb.x - Ja.x) / 2, my = Ja.y + this.dx(Jb.y - Ja.y) / 2;
    const nx = -ty, ny = tx, s = 0.3 * this.h;            // ліва нормаль — у бік GL
    // A' (на боці GL): GL, G3, G4;  B' (на боці GR): GR, G3, G4
    Ja.x = this.wrap(mx + s * nx); Ja.y = this.wrap(my + s * ny);
    Jb.x = this.wrap(mx - s * nx); Jb.y = this.wrap(my - s * ny);
    // переносимо кінці: aR → B', bL → A'
    this.setEnd(aR, A, Bj); this.setEnd(bL, Bj, A);
    Ja.b = [e, aL, bL]; Jb.b = [e, aR, bR];
    // нова межа A' → B' розділяє G3 і G4: ліворуч від напрямку (−n) лежить напрям t, тобто G4
    b.j0 = A; b.j1 = Bj; b.gL = G4; b.gR = G3; b.pts = [];
    this.gEv[GL]++; this.gEv[GR]++; this.gEv[G3]++; this.gEv[G4]++;   // мітки топологічних подій для чистих вимірювань dA/dt
    this.events.T1++;
    return true;
  }
  /* зникнення тристороннього зерна: три стики зливаються в один */
  T2(g) {
    const inner = []; this.B.forEach((b, e) => { if (b.alive && (b.gL === g || b.gR === g)) inner.push(e); });
    if (inner.length !== 3) return false;
    const js = new Set(); for (const e of inner) { js.add(this.B[e].j0); js.add(this.B[e].j1); }
    if (js.size !== 3) return false;
    const outer = []; for (const j of js) for (const x of this.J[j].b) if (!inner.includes(x)) outer.push([x, j]);
    if (outer.length !== 3) return false;
    // центр — середнє стиків (з мінімальним образом)
    const arr = [...js].map(j => this.J[j]); let cx = arr[0].x, cy = arr[0].y, sx = 0, sy = 0;
    for (const q of arr) { sx += this.dx(q.x - cx); sy += this.dx(q.y - cy); }
    const nj = [...js][0];
    for (const j of js) if (j !== nj) this.J[j].alive = false;
    this.J[nj].x = this.wrap(cx + sx / 3); this.J[nj].y = this.wrap(cy + sy / 3); this.J[nj].b = outer.map(o => o[0]);
    for (const [x, j] of outer) if (j !== nj) this.setEnd(x, j, nj);
    for (const e of inner) this.B[e].alive = false;
    for (const [x] of outer) { const b = this.B[x]; this.gEv[b.gL]++; this.gEv[b.gR]++; }
    this.gAlive[g] = 0; this.events.T2++;
    return true;
  }
  /* двостороннє зерно (може виникнути з вироджених випадків): прибираємо, зшиваючи межі */
  T2small(g) {
    const inner = []; this.B.forEach((b, e) => { if (b.alive && (b.gL === g || b.gR === g)) inner.push(e); });
    if (inner.length !== 2) return false;
    const [e1, e2] = inner, b1 = this.B[e1];
    const ja = b1.j0, jb = b1.j1;
    const xa = this.J[ja].b.find(x => x !== e1 && x !== e2), xb = this.J[jb].b.find(x => x !== e1 && x !== e2);
    if (xa === undefined || xb === undefined || xa === xb) return false;
    // межу xb приєднуємо до стику ja замість jb; xa і xb зливаємо в одну межу через стик — простіше: лишаємо стик ja з двома межами неможливо,
    // тому зводимо до однієї межі: xa продовжується в xb
    const A1 = this.B[xa], B1 = this.B[xb];
    // орієнтуємо xa так, щоб закінчувалась у ja, xb — щоб починалась у jb
    const flip = b => { [b.j0, b.j1] = [b.j1, b.j0]; [b.gL, b.gR] = [b.gR, b.gL]; b.pts.reverse(); };
    if (A1.j1 !== ja) flip(A1); if (B1.j0 !== jb) flip(B1);
    if (A1.gL !== B1.gL || A1.gR !== B1.gR) return false;
    A1.pts = A1.pts.concat([[this.J[ja].x, this.J[ja].y]], B1.pts); A1.j1 = B1.j1;
    const jEnd = this.J[B1.j1]; jEnd.b = jEnd.b.map(x => x === xb ? xa : x);
    B1.alive = false; this.B[e1].alive = false; this.B[e2].alive = false; this.J[ja].alive = false; this.J[jb].alive = false;
    this.gEv[A1.gL]++; this.gEv[A1.gR]++;
    this.gAlive[g] = 0; this.events.T2++;
    return true;
  }
  /* кути при стиках: середнє |θ − 120°| за трьома парами напрямків */
  junctionAngles() {
    let s = 0, n = 0;
    for (let j = 0; j < this.J.length; j++) {
      const J = this.J[j]; if (!J.alive) continue;
      const dirs = J.b.map(e => { const b = this.B[e]; const P = this.chain(e); const [p, q] = b.j0 === j ? [P[0], P[1]] : [P[P.length - 1], P[P.length - 2]]; return Math.atan2(q[1] - p[1], q[0] - p[0]); }).sort((a, b) => a - b);
      const a = [dirs[1] - dirs[0], dirs[2] - dirs[1], 2 * Math.PI - (dirs[2] - dirs[0])];
      for (const x of a) { s += Math.abs(x * 180 / Math.PI - 120); n++; }
    }
    return n ? s / n : 0;
  }
  /* контури зерен для малювання: розгорнуті багатокутники (обхід проти годинникової стрілки) */
  grainLoops() {
    const lists = new Map();
    for (let e = 0; e < this.B.length; e++) {
      const b = this.B[e]; if (!b.alive) continue;
      const P = this.chain(e);
      (lists.get(b.gL) || lists.set(b.gL, []).get(b.gL)).push({ s: b.j0, t: b.j1, P });
      (lists.get(b.gR) || lists.set(b.gR, []).get(b.gR)).push({ s: b.j1, t: b.j0, P: P.slice().reverse() });
    }
    const out = new Map();
    for (const [g, L] of lists) {
      if (!this.gAlive[g]) continue;
      const bySt = new Map(); for (const x of L) bySt.set(x.s, x);
      let cur = L[0], poly = [], guard = 0, ox = 0, oy = 0, ok = true;
      const start = cur.s;
      do {
        // зсуваємо ланку, щоб вона продовжувала попередню (мінімальний образ)
        if (poly.length) { const last = poly[poly.length - 1]; ox = last[0] - cur.P[0][0]; oy = last[1] - cur.P[0][1]; ox = Math.round(ox / this.L) * this.L; oy = Math.round(oy / this.L) * this.L; }
        for (let k = poly.length ? 1 : 0; k < cur.P.length; k++) poly.push([cur.P[k][0] + ox, cur.P[k][1] + oy]);
        cur = bySt.get(cur.t); if (!cur) { ok = false; break; }
      } while (cur.s !== start && ++guard < 200);
      // контур має замкнутися в ту саму точку (а не в її періодичний образ)
      if (ok && (cur.s !== start || Math.hypot(poly[poly.length - 1][0] - poly[0][0], poly[poly.length - 1][1] - poly[0][1]) > 1e-9 * this.L)) ok = false;
      if (ok) out.set(g, poly);
    }
    return out;
  }
  alive() { let n = 0; for (let g = 0; g < this.nG; g++) n += this.gAlive[g]; return n; }
  check() {
    // цілісність: кожен живий стик має 3 живі межі, які на нього посилаються
    for (let j = 0; j < this.J.length; j++) { const J = this.J[j]; if (!J.alive) continue; if (J.b.length !== 3) return 'deg ' + j; for (const e of J.b) { const b = this.B[e]; if (!b.alive || (b.j0 !== j && b.j1 !== j)) return 'link ' + j + '-' + e; } }
    for (let e = 0; e < this.B.length; e++) { const b = this.B[e]; if (!b.alive) continue; if (!this.J[b.j0].alive || !this.J[b.j1].alive) return 'dead end ' + e; if (!this.J[b.j0].b.includes(e) || !this.J[b.j1].b.includes(e)) return 'back ' + e; if (!this.gAlive[b.gL] || !this.gAlive[b.gR]) return 'dead grain ' + e; }
    return null;
  }
}
if (typeof module !== 'undefined') module.exports = { Net, nSeed };

/* ============================================================
   Модель 5.2 · Пряме моделювання руху меж зерен і потрійних стиків (2D)
   ============================================================ */
const $ = id => document.getElementById(id);
const cssv = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim();
const COL = { nm: '#0066cc', gt: '#c2410c', p: '#7c5fb8', dim: '#86868b', th: '#1d8348', h: '#0066cc' };
const N_MIN = 200, N_MAX = 2000;            // N₀ — з кроком 2
const LAMS = [0.03, 0.1, 0.3, 1, 3, 10, 30, Infinity];
const HF = [0.35, 0.25, 0.18], HF_LBL = ['груба', 'середня', 'тонка'];
const SPEEDS = [0.15, 0.3, 0.6, 1, 2, 4, 8];          // множник темпу показу
const SPEED_BASE = 30;                                // 1× = 30 кроків за часом на кадр
let speedAcc = 0;
function speedSteps() {                              // ціла кількість кроків на цей кадр
  speedAcc += SPEEDS[state.speedIdx] * SPEED_BASE;
  const k = Math.floor(speedAcc); speedAcc -= k; return k;
}

const NSTOP = 20;                       // далі зерна порівнянні з коробкою — зупиняємось
const TRI_H = 0.004;                    // крок сітки в тесті з тристороннім зерном
const NM_K = Math.PI / 3;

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
  return { element: root, setValue(v) { val = v; sync(); }, setDisabled(f) { root.classList.toggle('cs-disabled', !!f); if (f) close(); } };
}

const infoEl = document.createElement('div');
infoEl.className = 'info-tooltip';
infoEl.innerHTML = '<div class="it-title"></div><div class="it-desc"></div><div class="it-formula"></div><ul class="it-notes"></ul>';
document.body.appendChild(infoEl);
let infoShow = null, infoHide = null;
infoEl.addEventListener('mouseenter', () => clearTimeout(infoHide));
infoEl.addEventListener('mouseleave', hideInfo);
function showInfo(el) {
  let info = PARAM_INFO[el.dataset.info]; if (typeof info === 'function') info = info(); if (!info) return;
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
function bindInfoIn(root) { root.querySelectorAll('[data-info]').forEach(el => { if (el._ib) return; el._ib = 1; el.addEventListener('mouseenter', () => showInfo(el)); el.addEventListener('mouseleave', hideInfo); }); }
function attachInfo() { bindInfoIn(document); }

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


const LAYOUT_OPTIONS = [
  { value: 'random', label: 'Діаграма Вороного', description: 'Випадкові зародки, згладжені двома ітераціями Ллойда, у періодичному квадраті. Межі спершу прямі, кути при стиках — не 120°; вони релаксують за перші кроки.' },
  { value: 'triangle', label: 'Тристороннє зерно в шестикутниках', description: 'Майже правильна гексагональна мережа (14×16), у якій один потрійний стик замінено малим тристороннім зерном. Тест закону dA/dt = −πMσ для n = 3 (приклад з дод. A Гусака–Ту).' }
];
const SCENARIOS = [
  { value: 'curv', label: 'Контроль кривиною', layout: 'random', lamIdx: 7,
    description: 'П. 2.1 і 2.3 теми. Стики вільні (Λ = ∞), кути при них ≈ 120°: ріст визначає рух викривлених меж. Медіани dA/dt мають лягти на пряму фон Неймана–Маллінза (π/3)Mσ(n − 6), а ⟨A⟩ — рости лінійно з часом.' },
  { value: 'mixed', label: 'Змішаний, Λ₀ = 1', layout: 'random', lamIdx: 3,
    description: 'Λ₀ = m⟨D₀⟩/M = 1: стики помітно гальмують межі, кути відхиляються від 120°, швидкість зміни площі менша за фон Неймана–Маллінза. Зерна ростуть, Λ ∝ ⟨D⟩ росте разом із ними, і система поступово переходить до контролю кривиною.' },
  { value: 'junc', label: 'Контроль стиками', layout: 'random', lamIdx: 1,
    description: 'П. 2.2 теми, Λ₀ = 0.1. Межі майже прямі, ріст визначає повільний рух стиків: нахил dA/dt від n у рази менший за фон Неймана–Маллінза, кути далекі від 120°, а лінійно росте вже не ⟨A⟩, а √⟨A⟩.' },
  { value: 'tri', label: 'Тристороннє зерно', layout: 'triangle', lamIdx: 7,
    description: 'Тест з додатку A статті Гусака–Ту: мале симетричне тристороннє зерно в гексагональній мережі. Фон Нейман–Маллінз дає dA/dt = −πMσ, оцінка через дуги кіл — −0.897πMσ. Вкладка «трикутник» на панелі v показує, яке значення дає пряме моделювання.' },
  { value: 'custom', label: 'Власні параметри', description: 'Початок або Λ₀ змінено вручну. Оберіть інший сценарій, щоб повернути готовий дослід.' }
];
const PARAM_INFO = {
  lam: { title: 'Λ₀ · безрозмірна рухливість стиків', desc: 'Λ = m⟨D⟩/M — відношення рухливості потрійного стику m до рухливості межі M, помножене на розмір зерна (критерій Готтштайна–Швіндлермана). Λ ≫ 1 — контроль кривиною меж (кути 120°), Λ ≲ 1 — контроль стиками. Повзунок задає Λ₀ на старті; m стала, тож Λ росте разом із зернами. Можна змінювати й під час прогону: структура зберігається, скидається лише статистика панелі ii, а підгонка кінетики починається з моменту зміни.', formula: '\\Lambda = \\frac{m\\,\\langle D\\rangle}{M}' },
  N: { title: 'N₀ · кількість зерен', desc: 'Скільки зерен у періодичному квадраті на старті. Симуляція зупиняється, коли лишається 20 зерен: далі зерна порівнянні з розміром квадрата.', notes: ['Змінюється лише до «Старт».'] },
  h: { title: 'дрібність сітки меж', desc: 'Цільова довжина сегмента межі h у частках середнього розміру зерна: 0.35, 0.25 або 0.18·√⟨A⟩. Дрібніша сітка точніша, але крок за часом ∝ h², тож повільніша.', notes: ['Змінюється лише до «Старт».'] },
  speed: { title: 'Швидкість часу', desc: '1× — 30 кроків за часом на кадр. Скільки кроків за часом на кадр анімації (обмежено часом кадру).' }
};

/* виноски до спостережень і легенд */
Object.assign(PARAM_INFO, {
  st_t: { title: 't · час', desc: 'Час в одиницях ⟨A₀⟩/Mσ, де ⟨A₀⟩ — початкова середня площа зерна. За одиницю такого часу площа зерна змінюється на величину порядку ⟨A₀⟩.' },
  st_N: () => ({ title: 'N · зерен', desc: 'Скільки зерен лишилося. Сума площ усіх зерен дорівнює площі квадрата (1), тож ⟨A⟩ = 1/N.',
    notes: [meas && meas.loopFail ? 'Контроль геометрії: контур зерна не замкнувся — симуляцію зупинено.' : `Контроль геометрії: усі контури замкнені, сума площ = 1 з точністю ${Math.max((meas && meas.areaErr) || 0, 1e-16).toExponential(0)}.`, `Прогін зупиняється на ${NSTOP} зернах: далі зерна порівнянні з розміром квадрата.`] }),
  st_slope: { title: 'Нахил dA/dt від n · НМ', desc: 'Нахил прямої через медіани dA/dt для 4 ≤ n ≤ 9 (панель ii), у частках від π/3·Mσ. Після «·» — значення закону фон Неймана–Маллінза.',
    formula: '\\frac{dA}{dt}=\\frac{\\pi}{3}\\,M\\sigma\\,(n-6)', notes: ['При гальмуванні стиками нахил менший за 1.'] },
  st_n0: { title: 'n₀ · де dA/dt = 0', desc: 'Число сторін, при якому пряма через медіани перетинає нуль: такі зерна в середньому не ростуть і не зменшуються. За фон Нейманом–Маллінзом n₀ = 6.' },
  st_ang: { title: '⟨|θ − 120°|⟩ · кути при стиках', desc: 'Середнє відхилення кутів між межами в потрійних стиках від рівноважних 120°, виміряне по першому сегменту кожної межі.',
    notes: ['При рухливих стиках (Λ ≫ 1) кути близькі до 120°; залишок на грубій сітці ≈ 6° — чисельний.', 'При контролі стиками кути відхиляються сильніше: стики не встигають за межами.'] },
  st_lam: () => ({ title: 'Λ = m⟨D⟩/M · зараз', desc: 'Безрозмірна рухливість стиків на поточному розмірі зерна D = √⟨A⟩. m стала, тож Λ росте разом із зернами.',
    formula: '\\Lambda=\\frac{m\\,\\langle D\\rangle}{M}',
    notes: Number.isFinite(LAMS[state.lamIdx]) ? [curLam() < 1 ? 'Зараз Λ < 1 — ріст контролюють стики.' : 'Зараз Λ ≥ 1 — вплив стиків слабшає, при Λ ≫ 1 керують межі.'] : ['Стики вільні (Λ = ∞): ріст контролюють межі.'] }),
  st_A: { title: '⟨A⟩/⟨A₀⟩', desc: 'Середня площа зерна відносно початкової. При контролі межами росте лінійно з часом, при контролі стиками — як (a + bt)².' },
  st_ev: { title: 'Події T1 / T2', desc: 'T1 — дуже коротка межа зникає, і сусіди перемикаються: два зерна втрачають по стороні, два інші отримують. T2 — тристороннє зерно зникає і стягується в один стик.' },

  lg_bound: { title: 'Межі зерен', desc: 'Кожна межа — ламана з проміжними вузлами; вузли рухаються за кривиною, v = Mσκ. Потрійні стики мають власну рухливість m.', notes: ['Квадрат періодичний: зерно, що виходить за край, з\'являється з протилежного боку.'] },
  lg_test: { title: 'Тестове тристороннє зерно', desc: 'Мале зерно з трьома сторонами в майже правильній гексагональній мережі. За фон Нейманом–Маллінзом dA/dt = −πMσ — незалежно від форми меж.' },
  lg_med: { title: 'Медіана dA/dt за n', desc: 'Для кожного зерна швидкість зміни площі між двома знімками; знімки, між якими зерно брало участь у T1 чи T2, відкидаються. Точка — медіана для зерен з n сторонами, риска — від першого до третього квартиля.' },
  lg_fit: { title: 'Пряма через медіани', desc: 'Підгонка методом найменших квадратів за медіанами для 4 ≤ n ≤ 9 (лише n, де ≥ 30 вимірювань). Її нахил і перетин з нулем — у спостереженнях.' },
  lg_nm: { title: 'Закон фон Неймана–Маллінза', desc: 'Точний наслідок закону руху межі v = Mσκ і рівноважних кутів 120° при стиках: інтеграл кривини по межі зерна залежить лише від числа стиків.',
    formula: '\\frac{dA}{dt}=\\frac{\\pi}{3}\\,M\\sigma\\,(n-6)', notes: ['Форма меж (дуги кіл чи ні) на результат не впливає.'] },
  lg_gt28: { title: 'Оцінка Гусака–Ту (ф. 28)', desc: 'Отримана з середньопольової моделі з напівемпіричним зв\'язком n ≈ 3(1 + r/R) (ф. 27). Зберігає роль n − 6, але дає інший нахил.',
    formula: '\\frac{dA}{dt}=\\frac{\\pi}{9}\\,M\\sigma\\,n\\,(n-6)' },
  lg_triA: { title: 'Площа тестового зерна', desc: 'A/A₀ тристороннього зерна з часом. Нахил вимірюється між 80 % і 20 % початкової площі, де зерно вже вийшло з початкової форми, але ще описане достатньою кількістю вузлів.' },
  lg_triNM: { title: 'Фон Нейман–Маллінз, n = 3', desc: 'Для тристороннього зерна з кутами 120° закон дає dA/dt = −πMσ — для будь-якої форми меж.' },
  lg_triGT: { title: 'Оцінка Гусака–Ту (дод. A)', desc: 'Якщо межі лишаються дугами кіл радіуса a (сторона трикутника), A = ½(π − √3)a² і da/dt = −2Mσ/a.',
    formula: '\\frac{dA}{dt}=-2(\\pi-\\sqrt3)\\,M\\sigma\\approx-0.897\\,\\pi M\\sigma', notes: ['У моделі межі під час стискання не лишаються дугами кіл: кривина біля стиків приблизно на 20 % більша, ніж посередині.'] },
  lg_A: { title: '⟨A⟩(t)', desc: 'Середня площа зерна. При контролі межами (фон Нейман–Маллінз) площа росте лінійно: ⟨A⟩ = a + bt, тобто параболічний ріст розміру.' },
  lg_sqA: { title: '√⟨A⟩(t)', desc: 'Характерний розмір зерна за середньою площею. При контролі стиками швидкість межі обмежена рухливістю стиків, тож розмір росте лінійно: √⟨A⟩ ≈ a + bt.' },
  lg_kfit: { title: 'Пряма на ділянці після t₁', desc: 'Лінійна підгонка праворуч від t₁. Відхилення від прямої (rms залишку, поділене на розмах) показує, який закон краще описує ріст.',
    notes: ['Показник p у ⟨A⟩ = (a + bt)^p з вільним a — це p, при якому ⟨A⟩^(1/p) найлінійніше залежить від t: 1 — контроль межами, 2 — контроль стиками.'] },
  lg_t1: { title: 't₁ · початок підгонки', desc: 'Чверть прогону або останній момент, коли змінювали Λ₀ (що пізніше): до цього мережа ще виходить з початкового стану.' },
  lg_dR: { title: 'Розподіл R/⟨R⟩ мережі', desc: 'R = √(A/π) — радіус круга тієї самої площі. Накопичується з усіх знімків після того, як кількість зерен упала вдвічі.' },
  lg_dH: { title: 'Стаціонарний розподіл Хіллерта, 2D', desc: 'Середньопольова теорія (модель 5.1). У 2D ⟨R⟩ = R_cr, тож R/⟨R⟩ = R/R_cr. Обрізаний при 2⟨R⟩.',
    formula: 'P(u)=(2e)^{2}\\,\\frac{2u}{(2-u)^{4}}\\,e^{-4/(2-u)}' },
  lg_dG: { title: 'Розподіл Релея (Гусак–Ту)', desc: 'Асимптотичний розподіл теорії Гусака–Ту, без обрізання.', formula: 'f(x)=\\frac{\\pi}{2}\\,x\\,e^{-\\pi x^2/4}' },
  lg_pn: { title: 'Розподіл числа сторін p(n)', desc: 'Частка зерен з n сторонами, накопичена після того, як кількість зерен упала вдвічі. Колір стовпчика — той самий, що на мікроструктурі.' },
  lg_gA: { title: 'Площа вибраного зерна', desc: 'A(t) одного зерна в одиницях початкової середньої площі. Колір відрізка — число сторін n на ньому; між подіями T1/T2 n стале.',
    notes: ['Зерна з n < 6 зменшуються, з n > 6 ростуть, шестикутники в середньому стоять.'] },
  lg_gNM: { title: 'Нахил фон Неймана–Маллінза', desc: 'Пряма з початку кожного відрізка з нахилом, який дає закон для поточного n. При рухливих стиках площа зерна йде вздовж неї.',
    formula: '\\frac{dA}{dt}=\\frac{\\pi}{3}\\,M\\sigma\\,(n-6)', notes: ['При гальмуванні стиками (скінченне Λ) реальний нахил менший.'] },
  lg_gEv: { title: 'Подія T1/T2', desc: 'Сусід зерна зник (T2) або перемкнулися сусіди (T1): число сторін змінюється, і нахил A(t) стрибає до нового значення.' },
  lg_n6: { title: 'n = 6', desc: 'Для періодичної 2D-мережі з потрійними стиками теорема Ейлера дає середнє ⟨n⟩ рівно 6.' }
});
const state = { scen: 'curv', locked: false, sel: -1, layout: 'random', N0: 1000, lamIdx: 7, hIdx: 1, speedIdx: 3, running: false, col: 'n', kin: 'A', dist: 'R', needs: true, seed: 7 };

let net = null, meas = null, rec = null;
function rebuild() {
  const tri = state.layout === 'triangle';
  const N0 = tri ? 0 : state.N0;
  // рідко (≈ 2–3 % зародків) періодична діаграма Вороного має вироджену вершину; тоді беремо наступне зерно генератора
  for (let sd = state.seed, tries = 0; ; sd++, tries++) {
    try { nSeed(sd); net = new Net(N0, { hf: HF[state.hIdx], layout: state.layout, hfix: tri ? TRI_H : 0 }); net.seedUsed = sd; break; }
    catch (e) { if (tries >= 20) throw e; }
  }
  const A0 = 1 / net.alive();
  rec = { A0, D0: Math.sqrt(A0), tLam: 0, t: [], A: [], N: [], ang: [], tri: [], triA0: tri ? net.areas()[net.special] : 0 };
  state.sel = -1; rec.sel = null;
  setLam();
  resetStats();
  record();
  state.needs = true;
}
function setLam() { const L = LAMS[state.lamIdx]; net.mj = Number.isFinite(L) ? L / rec.D0 : Infinity; }   // M = 1
function resetStats() {
  meas = { prevA: net.areas(), prevN: net.grainSides(), prevEv: net.gEv.slice(), prevT: net.t, acc: new Map(), poolR: [], poolN: new Float64Array(20), poolCount: 0, medCache: null };
}
/* вимірювання: dA/dt кожного зерна між двома знімками з однаковим n */
function measure() {
  const A = net.areas(), n = net.grainSides(), dt = net.t - meas.prevT;
  if (dt <= 0) return;
  for (let g = 0; g < net.nG; g++) if (net.gAlive[g] && n[g] === meas.prevN[g] && net.gEv[g] === meas.prevEv[g] && n[g] >= 3) {   // між знімками не було жодної T1/T2 за участі зерна
    let a = meas.acc.get(n[g]); if (!a) meas.acc.set(n[g], a = []);
    a.push((A[g] - meas.prevA[g]) / dt);
    if (a.length > 40000) a.splice(0, 20000);
  }
  // розподіли — після перехідного етапу (кількість зерен упала вдвічі)
  if (state.layout === 'random' && net.alive() < 0.5 / rec.A0) {
    let sR = 0, c = 0; const R = [];
    for (let g = 0; g < net.nG; g++) if (net.gAlive[g] && A[g] > 0) { const r = Math.sqrt(A[g] / Math.PI); R.push(r); sR += r; c++; meas.poolN[Math.min(19, n[g])]++; }
    for (const r of R) meas.poolR.push(r / (sR / c));
    if (meas.poolR.length > 200000) meas.poolR.splice(0, 100000);
    meas.poolCount++;
  }
  meas.prevA = A; meas.prevN = n; meas.prevEv = net.gEv.slice(); meas.prevT = net.t; meas.medCache = null;
  meas.loopFail = net.loopFail || 0;
  meas.areaErr = meas.loopFail ? Infinity : Math.abs(A.reduce((s, a, g) => s + (net.gAlive[g] ? a : 0), 0) - 1);
}
function record() {
  const A = net.areas(); let s = 0, c = 0; for (let g = 0; g < net.nG; g++) if (net.gAlive[g]) { s += A[g]; c++; }
  rec.t.push(net.t / rec.A0); rec.A.push(s / c / rec.A0); rec.N.push(c); rec.ang.push(net.junctionAngles());
  rec.tri.push(state.layout === 'triangle' && net.special >= 0 && net.gAlive[net.special] ? A[net.special] : NaN);
  if (rec.t.length > 4000) for (const k of ['t', 'A', 'N', 'ang', 'tri']) rec[k] = rec[k].filter((_, i) => i % 2 === 0);
}
/* медіани й квартилі dA/dt за n */
function nmStats() {
  if (meas.medCache) return meas.medCache;
  const out = [];
  for (const [n, a] of [...meas.acc.entries()].sort((x, y) => x[0] - y[0])) {
    if (a.length < 10) continue;
    const v = a.slice().sort((x, y) => x - y), q = f => v[Math.min(v.length - 1, Math.floor(f * v.length))];
    out.push({ n, med: q(0.5), q1: q(0.25), q3: q(0.75), count: v.length });
  }
  // пряма за медіанами 4 ≤ n ≤ 9 з достатньою статистикою
  let sx = 0, sy = 0, sxx = 0, sxy = 0, c = 0;
  for (const o of out) if (o.n >= 4 && o.n <= 9 && o.count >= 30) { sx += o.n; sy += o.med; sxx += o.n * o.n; sxy += o.n * o.med; c++; }
  const slope = c >= 3 ? (c * sxy - sx * sy) / (c * sxx - sx * sx) : NaN, icpt = (sy - slope * sx) / c;
  meas.medCache = { rows: out, slope, n0: -icpt / slope };
  return meas.medCache;
}
/* нахил A(t) тристороннього зерна між 80 % і 20 % початкової площі */
function triSlope() {
  const A0 = rec.triA0; let sx = 0, sy = 0, sxx = 0, sxy = 0, c = 0;
  for (let k = 0; k < rec.t.length; k++) { const a = rec.tri[k]; if (!(a < 0.8 * A0 && a > 0.2 * A0)) continue; const x = rec.t[k] * rec.A0; sx += x; sy += a; sxx += x * x; sxy += x * a; c++; }
  return c > 5 ? (c * sxy - sx * sy) / (c * sxx - sx * sx) : NaN;
}

/* ---------- підписи під графіками: легенда з виносками + рядок «Зараз» (як у 5.1) ---------- */
const capCache = {};
function capSwatch(k) {
  const c = k.color, w = k.thick ? 2.6 : 1.6;
  if (k.kind === 'bar') return `<i class="sw sw-bar" style="background:${c}"></i>`;
  if (k.kind === 'line') return `<i class="sw sw-line" style="border-top:${w}px solid ${c}"></i>`;
  if (k.kind === 'dash') return `<i class="sw sw-line" style="border-top:${w}px dashed ${c}"></i>`;
  if (k.kind === 'dotline') return `<i class="sw sw-line" style="border-top:${w}px dotted ${c}"></i>`;
  if (k.kind === 'dot') return `<i class="sw sw-dot" style="background:${c}"></i>`;
  return `<i class="sw sw-vline" style="border-left:1.5px dotted ${c}"></i>`;
}
function setCaption(id, { legend = [], now = '' }) {
  const el = $(id); let c = capCache[id];
  if (!c || !el.contains(c.lg)) {
    el.innerHTML = '<div class="cap-legend"></div><div class="cap-now"></div>';
    c = capCache[id] = { lg: el.children[0], now: el.children[1], k: {} };
  }
  const lg = legend.map(k => `<span class="cap-key"${k.info ? ` data-info="${k.info}"` : ''}>${capSwatch(k)}<span>${k.label}</span></span>`).join('');
  if (c.k.lg !== lg) { c.lg.innerHTML = lg; c.lg.style.display = lg ? '' : 'none'; c.k.lg = lg; bindInfoIn(c.lg); }
  if (c.k.now !== now) { c.now.innerHTML = now; c.now.style.display = now ? '' : 'none'; c.k.now = now; }
}
const near = (a, b, tol) => Number.isFinite(a) && Math.abs(a / b - 1) < tol;
const curLam = () => net.mj * Math.sqrt(rec.A[rec.A.length - 1] * rec.A0);
/* ---------- кривина меж кольором ----------
   κ у внутрішньому вузлі ламаної ≈ |t₊ − t₋| / ((l₋ + l₊)/2), обезрозмірена на √⟨A⟩. */
const KMAX = 3;
function kColor(k) {
  const t = Math.max(0, Math.min(1, k / KMAX)), a = [205, 205, 212], b = [194, 65, 12];
  return `rgb(${a.map((v, i) => Math.round(v + (b[i] - v) * Math.sqrt(t))).join(',')})`;
}
function drawCurv(ctx, S, dpr, c, mA) {
  const D = Math.sqrt(mA), lw = Math.max(1.4, 2.6 * dpr * Math.min(1, 14 / Math.sqrt(c)));
  ctx.lineCap = 'round'; ctx.lineWidth = lw;
  for (let e = 0; e < net.B.length; e++) {
    const b = net.B[e]; if (!b.alive) continue;
    const P = net.chain(e), m = P.length; if (m < 2) continue;
    const K = new Float64Array(m);
    for (let k = 1; k < m - 1; k++) {
      const ax = P[k][0] - P[k - 1][0], ay = P[k][1] - P[k - 1][1], bx = P[k + 1][0] - P[k][0], by = P[k + 1][1] - P[k][1];
      const la = Math.hypot(ax, ay) || 1e-12, lb = Math.hypot(bx, by) || 1e-12;
      K[k] = Math.hypot(bx / lb - ax / la, by / lb - ay / la) / ((la + lb) / 2) * D;
    }
    if (m > 2) { K[0] = K[1]; K[m - 1] = K[m - 2]; }
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const q of P) { if (q[0] < x0) x0 = q[0]; if (q[0] > x1) x1 = q[0]; if (q[1] < y0) y0 = q[1]; if (q[1] > y1) y1 = q[1]; }
    for (let ox = -1; ox <= 1; ox++) for (let oy = -1; oy <= 1; oy++) {
      if (x1 + ox < 0 || x0 + ox > 1 || y1 + oy < 0 || y0 + oy > 1) continue;
      for (let k = 1; k < m; k++) {
        ctx.strokeStyle = kColor((K[k - 1] + K[k]) / 2);
        ctx.beginPath(); ctx.moveTo((P[k - 1][0] + ox) * S, (1 - (P[k - 1][1] + oy)) * S); ctx.lineTo((P[k][0] + ox) * S, (1 - (P[k][1] + oy)) * S); ctx.stroke();
      }
    }
  }
  ctx.lineCap = 'butt';
}
/* ---------- вибране зерно ---------- */
function drawSelLoop(ctx, S, dpr, p) {
  let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
  for (const q of p) { if (q[0] < x0) x0 = q[0]; if (q[0] > x1) x1 = q[0]; if (q[1] < y0) y0 = q[1]; if (q[1] > y1) y1 = q[1]; }
  for (let ox = -1; ox <= 1; ox++) for (let oy = -1; oy <= 1; oy++) {
    if (x1 + ox < 0 || x0 + ox > 1 || y1 + oy < 0 || y0 + oy > 1) continue;
    ctx.beginPath(); p.forEach((q, k) => { const X = (q[0] + ox) * S, Y = (1 - (q[1] + oy)) * S; k ? ctx.lineTo(X, Y) : ctx.moveTo(X, Y); }); ctx.closePath();
    ctx.strokeStyle = '#1d1d1f'; ctx.lineWidth = 5 * dpr; ctx.stroke();
    ctx.strokeStyle = '#ffcc00'; ctx.lineWidth = 2.4 * dpr; ctx.stroke();
  }
}
function pointInPoly(x, y, p) {
  let inside = false;
  for (let i = 0, j = p.length - 1; i < p.length; j = i++) {
    const xi = p[i][0], yi = p[i][1], xj = p[j][0], yj = p[j][1];
    if ((yi > y) !== (yj > y) && x < (xj - xi) * (y - yi) / (yj - yi) + xi) inside = !inside;
  }
  return inside;
}
function pickGrain(ev) {
  const cv = $('microCanvas'), r = cv.getBoundingClientRect(), S = Math.min(cv.width, cv.height);
  const px = (ev.clientX - r.left) * cv.width / r.width, py = (ev.clientY - r.top) * cv.height / r.height;
  if (px > S || py > S) return;
  const x = px / S, y = 1 - py / S;
  for (const [g, p] of net.grainLoops()) for (let ox = -1; ox <= 1; ox++) for (let oy = -1; oy <= 1; oy++)
    if (pointInPoly(x - ox, y - oy, p)) { selectGrain(g); return; }
}
function selectGrain(g) {
  state.sel = g; rec.sel = { g, t: [], A: [], n: [], ev: [], dead: NaN };
  recordSel();
  state.kin = 'grain';
  document.querySelectorAll('#kinToggle button').forEach(x => x.classList.toggle('active', x.dataset.view === 'grain'));
  state.needs = true;
}
function recordSel() {
  const s = rec.sel; if (!s || Number.isFinite(s.dead)) return;
  const t = net.t / rec.A0;
  if (!net.gAlive[s.g]) { s.dead = t; s.t.push(t); s.A.push(0); s.n.push(s.n.length ? s.n[s.n.length - 1] : 0); s.ev.push(-1); return; }
  const A = net.areas(), n = net.grainSides();
  s.t.push(t); s.A.push(A[s.g] / rec.A0); s.n.push(n[s.g]); s.ev.push(net.gEv[s.g]);
  if (s.t.length > 4000) for (const k of ['t', 'A', 'n', 'ev']) s[k] = s[k].filter((_, i) => i % 2 === 0 || i === s[k].length - 1);
}
const NPLOT = { 3: '#9f1d1d', 4: '#d9534f', 5: '#e07b5f', 6: '#6e6e73', 7: '#5b9bd9', 8: '#2c6fb5', 9: '#1b4f8a', 10: '#12355e' };
const nPlot = n => NPLOT[Math.max(3, Math.min(10, n))];
/* відрізки між подіями T1/T2: на кожному число сторін стале */
function selSegments() {
  const s = rec.sel, out = []; if (!s || !s.t.length) return out;
  let i0 = 0;
  for (let i = 1; i <= s.t.length; i++) if (i === s.t.length || s.n[i] !== s.n[i0] || s.ev[i] !== s.ev[i0]) { out.push([i0, i - 1]); i0 = i; }
  return out;
}
function drawGrain(P) {
  const { ctx, dpr } = P, s = rec.sel;
  const legend = [
    { info: 'lg_gA', kind: 'line', color: '#2c6fb5', thick: true, label: 'A(t) зерна, колір — число сторін n' },
    { info: 'lg_gNM', kind: 'dash', color: COL.dim, label: 'нахил (π/3)Mσ(n − 6)' },
    { info: 'lg_gEv', kind: 'vline', color: COL.dim, label: 'подія T1/T2' }
  ];
  if (!s || s.t.length < 2) {
    axes(P, { xMin: 0, xMax: 1, yMin: 0, yMax: 1, xLabel: 't, ⟨A₀⟩/Mσ', yLabel: 'A/⟨A₀⟩' });
    setCaption('kinCaption', { legend, now: s ? 'Зерно вибрано — дані з\'являться після «Старт».' : 'Клацніть на будь-яке зерно на мікроструктурі (панель i), щоб стежити за його площею і числом сторін.' });
    return;
  }
  const t0 = s.t[0], tE = Math.max(s.t[s.t.length - 1], t0 + 1e-6), yMax = Math.max(0.05, ...s.A) * 1.18;
  const A = axes(P, { xMin: t0, xMax: tE, yMin: 0, yMax, xLabel: 't, ⟨A₀⟩/Mσ', yLabel: 'A/⟨A₀⟩' });
  clip(P, A);
  const segs = selSegments();
  ctx.font = `${10.5 * dpr}px Inter,sans-serif`; ctx.textAlign = 'center'; ctx.textBaseline = 'bottom';
  segs.forEach(([i0, i1], q) => {
    const n = s.n[i0], col = nPlot(n);
    if (q > 0) vline(ctx, A, s.t[i0], COL.dim, [2 * dpr, 3 * dpr], 0.6);
    if (n >= 3 && s.ev[i0] >= 0) {
      const ta = s.t[i0], tb = Math.max(s.t[i1], ta + 0.02 * (tE - t0)), sl = NM_K * (n - 6);
      line(ctx, [ta, tb], [s.A[i0], s.A[i0] + sl * (tb - ta)], A.X, A.Y, COL.dim, 1.3 * dpr, [6 * dpr, 4 * dpr]);
    }
    line(ctx, s.t.slice(i0, i1 + 1), s.A.slice(i0, i1 + 1), A.X, A.Y, col, 2.6 * dpr);
    if (s.ev[i0] >= 0 && A.X(s.t[i1]) - A.X(s.t[i0]) > 18 * dpr) {
      const im = (i0 + i1) >> 1; ctx.fillStyle = col; ctx.fillText(`n = ${n}`, A.X(s.t[im]), A.Y(s.A[im]) - 6 * dpr);
    }
  });
  ctx.restore();
  // нахил на поточному (останньому живому) відрізку
  const live = segs.filter(([i0]) => s.ev[i0] >= 0), cur = live[live.length - 1];
  let now;
  if (Number.isFinite(s.dead)) now = `Зерно зникло при t = ${f3(s.dead, 3)}. Клацніть на інше зерно.`;
  else {
    const [i0, i1] = cur, n = s.n[i1];
    let sl = NaN; if (i1 - i0 >= 4) { const f = linFit(s.t.slice(i0, i1 + 1), s.A.slice(i0, i1 + 1)); sl = f.b; }
    now = `Зараз: n = ${n}, A = ${f3(s.A[i1], 3)}⟨A₀⟩. ` + (Number.isFinite(sl) ? `На поточному відрізку dA/dt = ${f3(sl, 2)}Mσ, фон Нейман–Маллінз — ${f3(NM_K * (n - 6), 2)}Mσ.` : 'Нахил з\'явиться за кілька кроків.')
      + (Number.isFinite(LAMS[state.lamIdx]) ? ' Стики гальмують межі, тож нахил менший за закон.' : '');
  }
  setCaption('kinCaption', { legend, now });
}
/* ============================================================
   МАЛЮВАННЯ
   ============================================================ */
const NCOL = { 3: '#9f1d1d', 4: '#d9534f', 5: '#f0a58f', 6: '#ececf0', 7: '#a9c8ec', 8: '#5b9bd9', 9: '#2c6fb5', 10: '#1b4f8a' };
const nCol = n => NCOL[Math.max(3, Math.min(10, n))];
function sizeCol(r) { const t = Math.max(0, Math.min(1, (Math.log(r) + 1.2) / 2.4)); const a = [253, 231, 37], b = [33, 145, 140], c = [68, 1, 84]; const m = t < 0.5 ? [c, b, t * 2] : [b, a, t * 2 - 1]; return `rgb(${m[0].map((v, i) => Math.round(v + (m[1][i] - v) * m[2])).join(',')})`; }
function drawMicro() {
  const cv = $('microCanvas'); resizeCanvas(cv);
  const ctx = cv.getContext('2d'), W = cv.width, H = cv.height, dpr = window.devicePixelRatio || 1, S = Math.min(W, H);
  ctx.fillStyle = cssv('--surface') || '#f5f5f7'; ctx.fillRect(0, 0, W, H);
  const loops = net.grainLoops(), A = net.areas(), n = net.grainSides();
  let mA = 0, c = 0; for (let g = 0; g < net.nG; g++) if (net.gAlive[g]) { mA += A[g]; c++; } mA /= c;
  ctx.save(); ctx.beginPath(); ctx.rect(0, 0, S, S); ctx.clip();
  ctx.lineJoin = 'round';
  for (const [g, p] of loops) {
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (const q of p) { if (q[0] < x0) x0 = q[0]; if (q[0] > x1) x1 = q[0]; if (q[1] < y0) y0 = q[1]; if (q[1] > y1) y1 = q[1]; }
    for (let ox = -1; ox <= 1; ox++) for (let oy = -1; oy <= 1; oy++) {
      if (x1 + ox < 0 || x0 + ox > 1 || y1 + oy < 0 || y0 + oy > 1) continue;
      ctx.beginPath();
      p.forEach((q, k) => { const X = (q[0] + ox) * S, Y = (1 - (q[1] + oy)) * S; k ? ctx.lineTo(X, Y) : ctx.moveTo(X, Y); });
      ctx.closePath();
      if (state.col !== 'none') { ctx.fillStyle = g === net.special ? '#7c5fb8' : state.col === 'n' ? nCol(n[g]) : state.col === 'k' ? '#f7f7f9' : sizeCol(Math.sqrt(A[g] / mA)); ctx.fill(); }
      if (state.col === 'k') continue;
      ctx.strokeStyle = '#1d1d1f'; ctx.lineWidth = Math.max(0.7, 1.1 * dpr * Math.min(1, 14 / Math.sqrt(c))); ctx.stroke();
    }
  }
  if (state.col === 'k') drawCurv(ctx, S, dpr, c, mA);
  if (state.sel >= 0 && loops.has(state.sel)) drawSelLoop(ctx, S, dpr, loops.get(state.sel));
  ctx.restore();
  const tri = state.layout === 'triangle';
  $('nLegend').innerHTML = state.col === 'n' ? [3, 4, 5, 6, 7, 8, 9, 10].map(k => `<span><i style="background:${NCOL[k]};border:1px solid #d2d2d7"></i>${k === 10 ? '≥10' : k}</span>`).join('') + (tri ? '<span><i style="background:#7c5fb8"></i>тестове зерно</span>' : '') : state.col === 'a' ? '<span>колір — √(A/⟨A⟩): фіолетовий — дрібні, жовтий — великі</span>' : state.col === 'k' ? `<span>кривина межі κ·√⟨A⟩:</span><span class="kgrad"></span><span>0 — пряма · ${KMAX} і більше</span>` : '';
  setCaption('microCaption', {
    legend: [
      { info: 'lg_bound', kind: 'line', color: '#1d1d1f', label: 'межі зерен' },
      ...(tri ? [{ info: 'lg_test', kind: 'bar', color: '#7c5fb8', label: 'тестове тристороннє зерно' }] : [])
    ],
    now: (state.col === 'n' ? 'Колір — число сторін n: червоні зерна (n &lt; 6) за фон Нейманом–Маллінзом зменшуються, сині (n &gt; 6) ростуть, шестикутники в середньому стоять.'
      : state.col === 'a' ? 'Колір — розмір зерна відносно середнього: фіолетові — дрібні, жовті — великі.'
      : state.col === 'k' ? 'Колір межі — її кривина: при контролі кривиною межі вигнуті, найсильніше біля малих зерен; при контролі стиками майже прямі.' : 'Показано лише мережу меж.')
      + (state.sel >= 0 ? ' Виділене зерно — на панелі v, вкладка «зерно».' : ' Клацніть на зерно, щоб стежити за ним окремо.')
  });
}
function drawNM() {
  const P = beginPlot($('nmGraph')); const { ctx, dpr } = P;
  const st = nmStats();
  const A = axes(P, { xMin: 2.5, xMax: 12.5, yMin: -6, yMax: 9, xLabel: 'n — число сторін', yLabel: 'dA/dt, Mσ', xTicks: [3, 4, 5, 6, 7, 8, 9, 10, 11, 12], pL: 46 });
  clip(P, A);
  hline(ctx, A, 0, COL.dim, [], 0.7);
  const xs = []; for (let k = 0; k <= 100; k++) xs.push(2.5 + 10 * k / 100);
  line(ctx, xs, xs.map(n => NM_K * (n - 6)), A.X, A.Y, COL.nm, 2 * dpr, [7 * dpr, 4 * dpr]);
  line(ctx, xs, xs.map(n => Math.PI / 9 * n * (n - 6)), A.X, A.Y, COL.gt, 1.6 * dpr, [7 * dpr, 4 * dpr]);
  if (Number.isFinite(st.slope)) line(ctx, [2.5, 12.5], [st.slope * (2.5 - st.n0), st.slope * (12.5 - st.n0)], A.X, A.Y, COL.p, 1 * dpr, [2 * dpr, 3 * dpr]);
  for (const o of st.rows) {
    ctx.strokeStyle = COL.p; ctx.lineWidth = 1.4 * dpr; ctx.beginPath(); ctx.moveTo(A.X(o.n), A.Y(o.q1)); ctx.lineTo(A.X(o.n), A.Y(o.q3)); ctx.stroke();
    dot(ctx, A.X(o.n), A.Y(o.med), 5 * dpr, COL.p, '#fff', 1.5 * dpr);
  }
  ctx.restore();
  const tot = st.rows.reduce((a, o) => a + o.count, 0);
  const slR = st.slope / NM_K, Lf = Number.isFinite(LAMS[state.lamIdx]);
  setCaption('nmCaption', {
    legend: [
      { info: 'lg_med', kind: 'dot', color: COL.p, label: 'медіана dA/dt за n' },
      { info: 'lg_fit', kind: 'dotline', color: COL.p, label: 'пряма через медіани' },
      { info: 'lg_nm', kind: 'dash', color: COL.nm, thick: true, label: 'фон Нейман–Маллінз' },
      { info: 'lg_gt28', kind: 'dash', color: COL.gt, label: 'Гусак–Ту, ф. 28' }
    ],
    now: !Number.isFinite(st.slope) ? `Зараз: ${tot.toLocaleString('uk-UA')} вимірювань — для прямої ще замало (потрібно ≥ 30 на кожне n від 4 до 9 хоча б для трьох n).`
      : `Зараз: ${tot.toLocaleString('uk-UA')} вимірювань, нахил ${f3(slR, 3)} від (π/3)Mσ, n₀ = ${f3(st.n0, 2)}. ` + (near(slR, 1, 0.05) ? 'Точки лягають на пряму фон Неймана–Маллінза.' : Lf && slR < 0.95 ? 'Нахил менший за закон фон Неймана–Маллінза: стики гальмують межі, кути відхиляються від 120°.' : 'Нахил ще відрізняється від закону фон Неймана–Маллінза — статистики мало або йде перехідний етап.')
  });
}
function drawKin() {
  const P = beginPlot($('kinGraph')); const { ctx, dpr } = P;
  const v = state.kin, T = rec.t, tMax = Math.max(1e-6, T[T.length - 1]);
  if (v === 'grain') { drawGrain(P); return; }
  if (v === 'tri') {
    if (state.layout !== 'triangle') { axes(P, { xMin: 0, xMax: 1, yMin: 0, yMax: 1 }); setCaption('kinCaption', { now: 'Ця вкладка — для тесту з тристороннім зерном: оберіть сценарій «Тристороннє зерно».' }); return; }
    const A0 = rec.triA0, xs = [], ys = [];
    for (let k = 0; k < T.length; k++) if (Number.isFinite(rec.tri[k])) { xs.push(T[k] * rec.A0 / A0); ys.push(rec.tri[k] / A0); }
    const xMax = Math.max(0.35, xs[xs.length - 1] || 0.35);
    const A = axes(P, { xMin: 0, xMax, yMin: 0, yMax: 1.05, xLabel: 't·Mσ/A₀ (A₀ — початкова площа зерна)', yLabel: 'A/A₀' });
    clip(P, A);
    // прямі з нахилами −π і −2(π − √3), що проходять через точку A = 0.8A₀ моделі
    let k8 = ys.findIndex(y => y < 0.8);
    const x8 = k8 > 0 ? xs[k8] : 0, y8 = k8 > 0 ? ys[k8] : 1;
    line(ctx, [x8 - 0.4, x8 + 0.6], [y8 + 0.4 * Math.PI, y8 - 0.6 * Math.PI], A.X, A.Y, COL.nm, 1.8 * dpr, [7 * dpr, 4 * dpr]);
    const g = 2 * (Math.PI - Math.sqrt(3));
    line(ctx, [x8 - 0.4, x8 + 0.6], [y8 + 0.4 * g, y8 - 0.6 * g], A.X, A.Y, COL.gt, 1.8 * dpr, [7 * dpr, 4 * dpr]);
    line(ctx, xs, ys, A.X, A.Y, COL.p, 2.4 * dpr);
    ctx.restore();
    const s = triSlope();
    setCaption('kinCaption', {
      legend: [
        { info: 'lg_triA', kind: 'line', color: COL.p, thick: true, label: 'площа тестового зерна' },
        { info: 'lg_triNM', kind: 'dash', color: COL.nm, label: '−πMσ, фон Нейман–Маллінз' },
        { info: 'lg_triGT', kind: 'dash', color: COL.gt, label: '−0.897πMσ, Гусак–Ту' }
      ],
      now: Number.isFinite(s) ? `Нахил моделі між 80 % і 20 % початкової площі: dA/dt = ${f3(-s / Math.PI, 3)}·(−πMσ). Фон Нейман–Маллінз — 1.000, оцінка Гусака–Ту — 0.897.` : 'Нахил з\'явиться, коли площа тестового зерна впаде нижче 20 % початкової.'
    });
    return;
  }
  const gf = growthFit(), sq = v === 'sqrt';
  const ys = sq ? rec.A.map(Math.sqrt) : rec.A, fit = sq ? gf.f2 : gf.f1;
  const A = axes(P, { xMin: 0, xMax: tMax, yMin: 0, yMax: Math.max(...ys) * 1.08, xLabel: 't, ⟨A₀⟩/Mσ', yLabel: sq ? '√(⟨A⟩/⟨A₀⟩)' : '⟨A⟩/⟨A₀⟩' });
  clip(P, A);
  if (fit) {
    const t1 = T[gf.k1];
    vline(ctx, A, t1, COL.dim, [2 * dpr, 3 * dpr], 0.6);
    line(ctx, [t1, tMax], [fit.a + fit.b * t1, fit.a + fit.b * tMax], A.X, A.Y, sq ? COL.gt : COL.nm, 1.6 * dpr, [7 * dpr, 4 * dpr]);
  }
  line(ctx, T, ys, A.X, A.Y, COL.p, 2 * dpr);
  ctx.restore();
  const sl = growthSlope(), uu = hillU2(), pc = x => x ? f3(100 * x.dev, 1) + ' %' : '—';
  const pTxt = Number.isFinite(gf.p) ? (gf.p < 0.8 ? ' — оцінка ненадійна: зерен мало, і наприкінці ⟨A⟩ росте сходинками (збільште N₀)' : gf.p < 1.35 ? ' — ближче до контролю межами' : gf.p > 1.65 ? ' — ближче до контролю стиками' : ' — проміжний режим') : '';
  setCaption('kinCaption', {
    legend: [
      { info: sq ? 'lg_sqA' : 'lg_A', kind: 'line', color: COL.p, thick: true, label: sq ? '√(⟨A⟩/⟨A₀⟩)' : '⟨A⟩/⟨A₀⟩' },
      { info: 'lg_kfit', kind: 'dash', color: sq ? COL.gt : COL.nm, label: 'пряма на ділянці після t₁' },
      { info: 'lg_t1', kind: 'vline', color: COL.dim, label: 't₁' }
    ],
    now: gf.f1 ? `Зараз: p = ${f3(gf.p, 2)}${pTxt}. Відхилення від прямої: ⟨A⟩(t) — ${pc(gf.f1)}, √⟨A⟩(t) — ${pc(gf.f2)}. d⟨A⟩/dt = ${f3(sl, 2)}Mσ (середнє поле: Хіллерт ${f3(Math.PI * uu / 4, 2)}, Гусак–Ту ${f3(Math.PI, 2)}).` : 'Даних для підгонки ще замало.'
  });
}
/* ⟨u²⟩ розподілу Хіллерта (β = 2) — для переведення його швидкості у d⟨A⟩/dt */
let _hu2 = null;
function hillU2() { if (_hu2) return _hu2; let s = 0; const n = 4000; for (let k = 0; k < n; k++) { const u = 2 * (k + 0.5) / n; s += u * u * hillertP2(u) * 2 / n; } return (_hu2 = s); }
function hillertP2(u) { if (u <= 0 || u >= 2) return 0; return Math.pow(2 * Math.E, 2) * 2 * u / Math.pow(2 - u, 4) * Math.exp(-4 / (2 - u)); }
function rayleighP(x) { return x <= 0 ? 0 : Math.PI / 2 * x * Math.exp(-Math.PI * x * x / 4); }
/* початок ділянки для кінетики: чверть прогону, але не раніше останньої зміни Λ.
   Зміну Λ зберігаємо як момент часу (rec.tLam), бо історія періодично проріджується і індекси зсуваються. */
function kStart() {
  let kL = rec.t.findIndex(t => t >= rec.tLam); if (kL < 0) kL = rec.t.length - 1;
  return Math.min(rec.t.length - 1, Math.max(kL, Math.floor(rec.t.length / 4)));
}
/* лінійна регресія y(x) на k1…кінець: нахил, зсув, R² і відносне rms-відхилення (rms залишку / розмах y) */
function linFit(xs, ys) {
  const n = xs.length; let sx = 0, sy = 0, sxx = 0, sxy = 0, syy = 0;
  for (let k = 0; k < n; k++) { sx += xs[k]; sy += ys[k]; sxx += xs[k] * xs[k]; sxy += xs[k] * ys[k]; syy += ys[k] * ys[k]; }
  const b = (n * sxy - sx * sy) / (n * sxx - sx * sx), a = (sy - b * sx) / n;
  let ss = 0, yMin = Infinity, yMax = -Infinity; for (let k = 0; k < n; k++) { const r = ys[k] - a - b * xs[k]; ss += r * r; yMin = Math.min(yMin, ys[k]); yMax = Math.max(yMax, ys[k]); }
  const st = syy - sy * sy / n;
  return { a, b, r2: st > 0 ? 1 - ss / st : NaN, dev: Math.sqrt(ss / n) / Math.max(1e-12, yMax - yMin) };
}
/* кінетика: при контролі межами ⟨A⟩ = a + bt (лінійна площа), при контролі стиками ⟨R⟩ = a + bt, тобто √⟨A⟩ лінійне.
   Обидва закони — частинні випадки ⟨A⟩ = (a + bt)^p з вільним початковим значенням; p шукаємо як показник, при якому
   ⟨A⟩^(1/p) найлінійніше залежить від t (максимум R² на сітці p = 0.5…3). На відміну від підгонки lg(⟨A⟩ − ⟨A⟩(t₁)) від lg(t − t₁),
   це дає точно 1 для ⟨A⟩ = a + bt і точно 2 для ⟨A⟩ = (a + bt)² при будь-якому a. */
let _gfCache = null;
function growthFit() {
  const n = rec.t.length; if (_gfCache && _gfCache.n === n && _gfCache.rec === rec && _gfCache.tLam === rec.tLam) return _gfCache;   // кеш скидається і при зміні Λ, і при перебудові
  const k1 = kStart(), xs = rec.t.slice(k1), As = rec.A.slice(k1);
  if (xs.length < 8 || xs[xs.length - 1] - xs[0] <= 0) return (_gfCache = { n, rec, tLam: rec.tLam, k1, p: NaN, f1: null, f2: null });
  let best = { r2: -Infinity, p: NaN };
  for (let p = 0.5; p <= 3.0001; p += 0.01) { const f = linFit(xs, As.map(a => Math.pow(a, 1 / p))); if (f.r2 > best.r2) best = { r2: f.r2, p }; }
  const f1 = linFit(xs, As), f2 = linFit(xs, As.map(Math.sqrt));
  return (_gfCache = { n, rec, tLam: rec.tLam, k1, p: best.p, f1, f2 });
}
function growthExp() { return growthFit().p; }
function growthSlope() { const g = growthFit(); return g.f1 ? g.f1.b : NaN; }
function drawDist() {
  const P = beginPlot($('distGraph')); const { ctx, dpr } = P;
  if (state.dist === 'R') {
    const nb = 30, xmax = 3, h = new Float64Array(nb), R = meas.poolR;
    for (const x of R) { const b = Math.floor(x / xmax * nb); if (b < nb) h[b]++; }
    const w = xmax / nb; for (let k = 0; k < nb; k++) h[k] /= Math.max(1, R.length) * w;
    const xs = []; for (let k = 0; k <= 300; k++) xs.push(3 * k / 300);
    const Hh = xs.map(hillertP2), Gr = xs.map(rayleighP);
    const A = axes(P, { xMin: 0, xMax: 3, yMin: 0, yMax: Math.max(1.3, ...h) * 1.1, xLabel: 'x = R/⟨R⟩', yLabel: 'густина ймовірності' });
    clip(P, A);
    ctx.fillStyle = COL.p; ctx.globalAlpha = 0.55;
    for (let k = 0; k < nb; k++) { const x0 = A.X(k * w), x1 = A.X((k + 1) * w), y = A.Y(h[k]); ctx.fillRect(x0 + 0.5 * dpr, y, x1 - x0 - dpr, A.Y(0) - y); }
    ctx.globalAlpha = 1;
    line(ctx, xs, Hh, A.X, A.Y, COL.h, 2 * dpr, [7 * dpr, 4 * dpr]);
    line(ctx, xs, Gr, A.X, A.Y, COL.gt, 2 * dpr, [7 * dpr, 4 * dpr]);
    ctx.restore();
    setCaption('distCaption', {
      legend: [
        { info: 'lg_dR', kind: 'bar', color: COL.p, label: 'R/⟨R⟩ мережі' },
        { info: 'lg_dH', kind: 'dash', color: COL.h, label: 'Хіллерт 2D' },
        { info: 'lg_dG', kind: 'dash', color: COL.gt, label: 'Релей (Гусак–Ту)' }
      ],
      now: R.length ? `Зараз: ${R.length.toLocaleString('uk-UA')} значень за ${meas.poolCount} знімків. Порівнюйте форму: обрізання при 2⟨R⟩, як у Хіллерта, чи довгий хвіст, як у Релея.` : 'Розподіл почне накопичуватись, коли кількість зерен упаде вдвічі: до того йде перехідний етап від початкової мережі Вороного.'
    });
  } else {
    const pn = meas.poolN, tot = pn.reduce((a, b) => a + b, 0);
    const A = axes(P, { xMin: 1.5, xMax: 13.5, yMin: 0, yMax: Math.max(0.35, ...Array.from(pn).map(x => x / Math.max(1, tot))) * 1.1, xLabel: 'n', yLabel: 'p(n)', xTicks: [2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13] });
    clip(P, A);
    let mean = 0;
    for (let n = 2; n < 20; n++) { const p = pn[n] / Math.max(1, tot); mean += n * p; if (!p) continue; ctx.fillStyle = nCol(n); ctx.fillRect(A.X(n - 0.4), A.Y(p), A.X(n + 0.4) - A.X(n - 0.4), A.Y(0) - A.Y(p)); ctx.strokeStyle = '#86868b'; ctx.lineWidth = 0.6 * dpr; ctx.strokeRect(A.X(n - 0.4), A.Y(p), A.X(n + 0.4) - A.X(n - 0.4), A.Y(0) - A.Y(p)); }
    vline(ctx, A, 6, COL.th, [5 * dpr, 4 * dpr], 0.8);
    ctx.restore();
    setCaption('distCaption', {
      legend: [
        { info: 'lg_pn', kind: 'bar', color: '#a9c8ec', label: 'частка зерен з n сторонами' },
        { info: 'lg_n6', kind: 'dash', color: COL.th, label: 'n = 6' }
      ],
      now: tot ? `Зараз: накопичено ${tot.toLocaleString('uk-UA')} зерен, ⟨n⟩ = ${f3(mean, 3)}.` : 'Розподіл почне накопичуватись, коли кількість зерен упаде вдвічі.'
    });
  }
}
function updateStats() {
  const st = nmStats(), N = net.alive();
  $('st_t').textContent = f3(net.t / rec.A0, 3);
  $('st_N').textContent = N;
  $('st_slope').textContent = Number.isFinite(st.slope) ? `${f3(st.slope / NM_K, 3)}·π/3 · 1` : '—';
  $('st_n0').textContent = Number.isFinite(st.n0) ? `${f3(st.n0, 2)} · 6` : '—';
  $('st_ang').textContent = f3(rec.ang[rec.ang.length - 1], 1) + '°';
  const L = LAMS[state.lamIdx];
  $('st_lam').textContent = Number.isFinite(L) ? f3(net.mj * Math.sqrt(rec.A[rec.A.length - 1] * rec.A0), 2) : '∞';
  $('st_A').textContent = f3(rec.A[rec.A.length - 1], 2);
  $('st_ev').textContent = `${net.events.T1} / ${net.events.T2}`;
  $('progressLine').innerHTML = `зерен: <b>${N}</b> з ${Math.round(1 / rec.A0)} · вимірювань dA/dt: ${st.rows.reduce((a, o) => a + o.count, 0).toLocaleString('uk-UA')} · крок сітки h = ${f3(net.h / Math.sqrt(rec.A[rec.A.length - 1] * rec.A0), 2)}·√⟨A⟩`;
}
function updatePill() { const p = $('statusPill'); p.classList.toggle('ready', state.running); $('statusLabel').textContent = state.running ? 'RUN' : 'PAUSE'; }
function redrawAll() { drawMicro(); drawNM(); drawKin(); drawDist(); updateStats(); }

const CAP_IDS = ['microCaption', 'nmCaption', 'kinCaption', 'distCaption'];
const CW = '[а-яіїєґ]*';
const CAP_RULES = [
  [new RegExp(`(?<![а-яіїєґ])[Сс]ин(?:ій|я|і|іх|ю|ього)(?![а-яіїєґ])`, 'g'), COL.nm],
  [new RegExp(`(?<![а-яіїєґ])[Фф]іолетов${CW}`, 'g'), COL.p],
  [new RegExp(`(?<![а-яіїєґ])[Тт]еракотов${CW}`, 'g'), COL.gt],
  [new RegExp(`(?<![а-яіїєґ])[Зз]елен${CW}`, 'g'), COL.th],
  [new RegExp(`(?<![а-яіїєґ])[Чч]ервон${CW}`, 'g'), '#d9534f']
];
const CAP_NOUN = ' (?:пунктир|точки|крива|лінії|лінія|стовпчики|вертикаль|прямі|пряма)';
function colorizeText(txt) { for (const [re, col] of CAP_RULES) txt = txt.replace(new RegExp(re.source + `(${CAP_NOUN})?`, 'g'), m => `<span class="cw" style="color:${col}">${m}</span>`); return txt; }
function colorizeCaps() { for (const id of CAP_IDS) { const el = $(id); if (!el || el.innerHTML === el._done) continue; el.innerHTML = el.innerHTML.replace(/(<[^>]+>)|([^<]+)/g, (m, tag, txt) => tag ? tag : colorizeText(txt)); el._done = el.innerHTML; } }

/* ============================================================
   КЕРУВАННЯ
   ============================================================ */
let layoutDD, scenDD;
const lamTxt = i => Number.isFinite(LAMS[i]) ? String(LAMS[i]) : '∞';
function syncControls() {
  scenDD.setValue(state.scen); layoutDD.setValue(state.layout);
  $('lam_slider').value = state.lamIdx; $('lam_val').textContent = lamTxt(state.lamIdx);
  $('N_slider').value = state.N0; $('N_val').textContent = state.layout === 'triangle' ? '225 (тест)' : state.N0.toLocaleString('uk-UA');
  $('h_slider').value = state.hIdx; $('h_val').textContent = state.layout === 'triangle' ? `h = ${TRI_H}` : `${HF_LBL[state.hIdx]} (${HF[state.hIdx]}·√⟨A⟩)`;
  $('speed_slider').value = state.speedIdx; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×';
  applyLocks();
  $('microSub').textContent = state.layout === 'triangle' ? '· тест: тристороннє зерно' : '· періодичний квадрат';
}
function stopAll() { state.running = false; state.needs = true; updatePill(); }
function fullReset() { stopAll(); hideStopBar(); state.locked = false; rebuild(); syncControls(); }
function matchScen() { const p = SCENARIOS.find(q => q.layout === state.layout && q.lamIdx === state.lamIdx); return p ? p.value : 'custom'; }
function syncKinTab() {
  if (state.layout === 'triangle') state.kin = 'tri'; else if (state.kin === 'tri' || state.kin === 'grain') state.kin = 'A';
  document.querySelectorAll('#kinToggle button').forEach(x => x.classList.toggle('active', x.dataset.view === state.kin));
}
function applyScenario(v) {
  const p = SCENARIOS.find(q => q.value === v);
  if (!p || !p.layout) { state.scen = 'custom'; return; }
  Object.assign(state, { scen: v, layout: p.layout, lamIdx: p.lamIdx }); syncKinTab(); fullReset();
}
/* Після «Старт» сценарій, початок, N₀ і дрібність сітки заблоковані; розблоковує їх лише «Скинути» (пауза — ні).
   Λ₀ навмисно лишається доступним: зміна посеред прогону — окремий дослід (розд. vii документації). */
const LOCK_REASON = 'Змінюється лише до старту. Натисніть «Скинути».';
function applyLocks() {
  const L = state.locked, tri = state.layout === 'triangle';
  for (const d of [scenDD, layoutDD]) if (d) { d.setDisabled(L); d.element.title = L ? LOCK_REASON : ''; }
  for (const id of ['N_slider', 'h_slider']) {
    const sl = $(id), blk = sl.closest('.slider-block'), off = L || tri;
    sl.disabled = off; blk.classList.toggle('is-locked', L); blk.style.opacity = off ? 0.4 : ''; blk.title = L ? LOCK_REASON : '';
  }
}
/* завершення прогону: смуга на всю ширину внизу екрана */
let stopBar = null;
function stopReason() {
  if (meas && meas.loopFail) return '<b>Зупинено контролем геометрії:</b> контур зерна не замкнувся, площу не можна обчислити. Натисніть «Скинути».';
  if (meas && meas.areaErr > 1e-6) return `<b>Зупинено контролем геометрії:</b> сума площ відхилилась від 1 на ${meas.areaErr.toExponential(1)}. Натисніть «Скинути».`;
  if (state.layout === 'triangle' && !net.gAlive[net.special]) return '<b>Тестове зерно зникло.</b> Результат — нахил dA/dt на панелі v (вкладка «трикутник»). Щоб повторити, натисніть «Скинути».';
  return `<b>Прогін завершено: лишилось ${net.alive()} зерен.</b> Далі зерна порівнянні з розміром квадрата. Щоб пройти довше, натисніть «Скинути» і збільште N₀.`;
}
function showStopBar() {
  if (!stopBar) {
    stopBar = document.createElement('div'); stopBar.className = 'stop-bar'; stopBar.setAttribute('role', 'status');
    stopBar.innerHTML = '<span class="sb-text"></span><button type="button" class="sb-reset">↻ Скинути</button><button type="button" class="sb-close" aria-label="Закрити">×</button>';
    document.body.appendChild(stopBar);
    stopBar.querySelector('.sb-reset').addEventListener('click', fullReset);
    stopBar.querySelector('.sb-close').addEventListener('click', hideStopBar);
  }
  stopBar.querySelector('.sb-text').innerHTML = stopReason();
  requestAnimationFrame(() => stopBar.classList.add('show'));
}
function hideStopBar() { if (stopBar) stopBar.classList.remove('show'); }
function exportCSV() {
  const st = nmStats();
  let out = `# model 5.2 grain boundaries (front tracking): layout=${state.layout}, N0=${Math.round(1 / rec.A0)}, Lambda0=${lamTxt(state.lamIdx)}, h_factor=${HF[state.hIdx]}, seed=${net.seedUsed}, steps=${net.nstep}, units M=sigma=1, L=1\n# von Neumann-Mullins: dA/dt by number of sides\nn,count,median,q1,q3,NM_theory,GusakTu_eq28\n`;
  for (const o of st.rows) out += [o.n, o.count, o.med, o.q1, o.q3, NM_K * (o.n - 6), Math.PI / 9 * o.n * (o.n - 6)].map(v => Number.isFinite(+v) ? (+v).toPrecision(6) : '').join(',') + '\n';
  out += `# kinetics (t and <A> in units of initial mean area)\nt,meanA,N,mean_abs_angle_dev_deg,triangle_area\n`;
  for (let k = 0; k < rec.t.length; k++) out += [rec.t[k], rec.A[k], rec.N[k], rec.ang[k], rec.tri[k]].map(v => Number.isFinite(+v) ? (+v).toPrecision(6) : '').join(',') + '\n';
  if (rec.sel && rec.sel.t.length) { out += `# selected grain ${rec.sel.g}: t, area / <A0>, number of sides\nt,A,n\n`; for (let k = 0; k < rec.sel.t.length; k++) out += [rec.sel.t[k], rec.sel.A[k], rec.sel.n[k]].map(v => Number.isFinite(+v) ? (+v).toPrecision(6) : '').join(',') + '\n'; }
  const url = URL.createObjectURL(new Blob([out], { type: 'text/csv' }));
  const a = document.createElement('a'); a.href = url; a.download = `grain_boundaries_${state.layout}.csv`; a.click(); setTimeout(() => URL.revokeObjectURL(url), 1000);
}
function savePNG(id) { const a = document.createElement('a'); a.download = id + '.png'; a.href = window.labExportShot ? labExportShot($(id), redrawAll) : $(id).toDataURL('image/png'); a.click(); }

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
  const sections = Array.from(document.querySelectorAll('.docs-content section[id]')), links = Array.from(document.querySelectorAll('#docsTocList a'));
  addEventListener('scroll', () => {
    if (!$('page-docs').classList.contains('active')) return;
    const sy = window.scrollY + 100; let act = sections[0].id;
    for (const s of sections) if (s.offsetTop <= sy) act = s.id;
    links.forEach(a => a.classList.toggle('active', a.getAttribute('href') === '#' + act));
  }, { passive: true });
  links.forEach(a => a.addEventListener('click', e => { e.preventDefault(); const t = document.querySelector(a.getAttribute('href')); if (t) t.scrollIntoView({ behavior: 'smooth', block: 'start' }); }));
}
function finished() { return net.alive() <= NSTOP || (meas && meas.areaErr > 1e-6) || (state.layout === 'triangle' && !net.gAlive[net.special]); }
function bindUI() {
  document.querySelectorAll('.top-nav button[data-page]').forEach(b => b.addEventListener('click', () => switchPage(b.dataset.page)));
  scenDD = buildCustomDropdown({ options: SCENARIOS, value: state.scen, onChange: applyScenario });
  $('scenMount').appendChild(scenDD.element);
  layoutDD = buildCustomDropdown({ options: LAYOUT_OPTIONS, value: state.layout, onChange: v => { state.layout = v; state.scen = matchScen(); syncKinTab(); fullReset(); } });
  $('layoutMount').appendChild(layoutDD.element);
  $('startBtn').addEventListener('click', () => { if (finished()) { showStopBar(); return; } state.running = true; state.locked = true; applyLocks(); updatePill(); });
  $('pauseBtn').addEventListener('click', stopAll);
  $('resetBtn').addEventListener('click', fullReset);
  $('csvBtn').addEventListener('click', exportCSV);
  $('lam_slider').addEventListener('input', () => { state.lamIdx = +$('lam_slider').value; $('lam_val').textContent = lamTxt(state.lamIdx); setLam(); resetStats(); rec.tLam = net.t / rec.A0; state.scen = matchScen(); syncControls(); state.needs = true; });
  $('N_slider').addEventListener('input', () => { $('N_val').textContent = (+$('N_slider').value).toLocaleString('uk-UA'); });
  $('N_slider').addEventListener('change', () => { state.N0 = Math.max(N_MIN, Math.min(N_MAX, 2 * Math.round(+$('N_slider').value / 2))); fullReset(); });
  $('h_slider').addEventListener('change', () => { state.hIdx = +$('h_slider').value; fullReset(); });
  $('speed_slider').addEventListener('input', () => { state.speedIdx = +$('speed_slider').value; $('speed_val').textContent = SPEEDS[state.speedIdx] + '×'; });
  for (const [id, key] of [['colToggle', 'col'], ['kinToggle', 'kin'], ['distToggle', 'dist']])
    document.querySelectorAll(`#${id} button`).forEach(b => b.addEventListener('click', () => { document.querySelectorAll(`#${id} button`).forEach(x => x.classList.toggle('active', x === b)); state[key] = b.dataset.view; state.needs = true; }));
  $('microCanvas').addEventListener('click', pickGrain);
  for (const [btn, cv] of [['pngMicroBtn', 'microCanvas'], ['pngNMBtn', 'nmGraph'], ['pngKinBtn', 'kinGraph'], ['pngDistBtn', 'distGraph']]) $(btn).addEventListener('click', () => savePNG(cv));
  attachInfo(); setupDocsToc();
  addEventListener('resize', () => { state.needs = true; });
}
let frame = 0;
function loop() {
  requestAnimationFrame(loop);
  if (!$('page-sim').classList.contains('active')) return;
  if (state.running) {
    const t0 = performance.now(), n = speedSteps();
    for (let k = 0; k < n; k++) {
      net.step();
      const mA = 1 / Math.max(1, net.alive());
      if (net.t - meas.prevT >= 0.02 * mA) { measure(); record(); recordSel(); }
      else if (state.sel >= 0 && net.nstep % 5 === 0) recordSel();
      else if (state.layout === 'triangle' && net.nstep % 4 === 0) record();   // у тесті площу тестового зерна пишемо часто
      if (finished()) { measure(); record(); state.running = false; state.needs = true; updatePill(); showStopBar(); break; }
      if (performance.now() - t0 > 28) break;
    }
    if (++frame % 2 === 0) redrawAll();
  } else if (state.needs) { redrawAll(); state.needs = false; }
}
bindUI();
applyScenario('curv');
loop();

(function () {
  const btn = document.createElement('button');
  btn.type = 'button'; btn.className = 'to-top'; btn.setAttribute('aria-label', 'Нагору'); btn.innerHTML = '<svg viewBox="0 0 24 24" width="18" height="18" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true"><path d="M12 19V5"/><path d="M5 12l7-7 7 7"/></svg>';
  document.body.appendChild(btn);
  btn.addEventListener('click', () => window.scrollTo({ top: 0, behavior: 'smooth' }));
  const upd = () => btn.classList.toggle('show', window.scrollY > 700);
  window.addEventListener('scroll', upd, { passive: true }); upd();
})();
