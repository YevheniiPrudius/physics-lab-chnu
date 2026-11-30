# -*- coding: utf-8 -*-
"""Друга серія схем (дефекти, мікроструктура, методи, дифузія). Імпортується з build_figs.py."""
import math
import numpy as np
from build_figs import Fig, Plot, BLUE, OCHRE, INK, MUTE, DIM, LINE, SOFT, RED, GREEN, LIGHT, legend

PALE = '#e6eef8'; PALEO = '#f6e8d3'


def grid_atoms(f, nx, ny, s, ox, oy, skip=(), col=BLUE, r=None, special=None):
    r = r or s * 0.3
    for j in range(ny):
        for i in range(nx):
            if (i, j) in skip: continue
            c = (special or {}).get((i, j), col)
            f.circle(ox + i * s, oy + j * s, r, c)


def dots(f, pts, r, col):
    f.add('<g fill="%s">' % col + ''.join('<circle cx="%.1f" cy="%.1f" r="%g"/>' % (x, y, r) for x, y in pts) + '</g>')


def segs(f, lst, col, w, dash=None, op=None):
    d = ''.join('M%.1f %.1fL%.1f %.1f' % t for t in lst)
    f.add('<path d="%s" stroke="%s" stroke-width="%s" stroke-linecap="round" fill="none"%s%s/>' % (d, col, w, ' stroke-dasharray="%s"' % dash if dash else '', ' stroke-opacity="%s"' % op if op else ''))


def hole(f, x, y, r):
    f.add('<circle cx="%.1f" cy="%.1f" r="%.1f" fill="#fff" stroke="%s" stroke-width="1.3" stroke-dasharray="3 3"/>' % (x, y, r, DIM))


def curved(f, x1, y1, x2, y2, bend, col, w=1.6):
    mx, my = (x1 + x2) / 2, (y1 + y2) / 2
    dx, dy = x2 - x1, y2 - y1; L = math.hypot(dx, dy)
    cx, cy = mx - dy / L * bend, my + dx / L * bend
    f.path('M%.1f %.1fQ%.1f %.1f %.1f %.1f' % (x1, y1, cx, cy, x2, y2), col, w)
    a = math.atan2(y2 - cy, x2 - cx); h = 6
    f.add('<path d="M%.1f %.1fL%.1f %.1fL%.1f %.1fZ" fill="%s"/>' % (x2, y2, x2 - h * math.cos(a - .45), y2 - h * math.sin(a - .45),
                                                                    x2 - h * math.cos(a + .45), y2 - h * math.sin(a + .45), col))


# ---------------------------------------------------------------- дефекти
def fig_vacancy():
    f = Fig(600, 250); s = 46; ox, oy = 70, 30; nx, ny = 11, 4
    v = (6, 1); a = (5, 1)
    grid_atoms(f, nx, ny, s, ox, oy, skip={v}, special={a: OCHRE}, r=11)
    hole(f, ox + v[0] * s, oy + v[1] * s, 11)
    xa, xv, y = ox + a[0] * s, ox + v[0] * s, oy + v[1] * s
    curved(f, xa + 4, y - 15, xv - 4, y - 15, 20, OCHRE, 2)
    curved(f, xv - 4, y + 15, xa + 4, y + 15, 20, MUTE, 1.6)
    yl = oy + (ny - 1) * s + 42
    f.circle(70, yl - 4, 7, BLUE); f.text(82, yl, 'атом', 11, MUTE)
    hole(f, 140, yl - 4, 7); f.text(152, yl, 'вакансія', 11, MUTE)
    f.arrow(240, yl - 4, 268, yl - 4, OCHRE, 2, 6); f.text(276, yl, 'стрибок атома', 11, '#8a5512')
    f.arrow(400, yl - 4, 428, yl - 4, MUTE, 1.6, 6); f.text(436, yl, 'рух вакансії (навпаки)', 11, MUTE)
    return f.svg('Вакансійний механізм: атом стрибає в сусідній порожній вузол'), \
        'Атом (охристий) обмінюється місцем із сусідньою вакансією. Атоми переміщуються лише так, тож потік атомів в один бік завжди супроводжується потоком вакансій у протилежний.'


def fig_sinks():
    rng = np.random.default_rng(11)
    f = Fig(600, 280); x0, y0, W, H = 40, 30, 520, 200; gb = x0 + 330
    f.add('<rect x="%d" y="%d" width="%d" height="%d" fill="%s"/>' % (x0, y0, W, H, SOFT))
    f.line(x0, y0, x0, y0 + H, INK, 4, cap='butt'); f.line(gb, y0, gb, y0 + H, INK, 2.2, '7 4')
    dz = 62
    f.add('<rect x="%d" y="%d" width="%d" height="%d" fill="%s"/>' % (x0, y0, dz, H, PALE))
    f.add('<rect x="%d" y="%d" width="%d" height="%d" fill="%s"/>' % (gb - int(dz * 0.8), y0, int(dz * 1.6), H, PALE))
    def far(x): return x - x0 > dz and abs(x - gb) > dz * 0.8
    pores = []
    for _ in range(400):
        x, y = rng.uniform(x0 + 10, x0 + W - 12), rng.uniform(y0 + 14, y0 + H - 14)
        r = rng.uniform(5, 11)
        if far(x) and all(math.hypot(x - a, y - b) > r + c + 10 for a, b, c in pores): pores.append((x, y, r))
        if len(pores) > 24: break
    for x, y, r in pores: f.circle(x, y, r, '#fff', DIM, 1.2)
    for _ in range(170):
        x, y = rng.uniform(x0 + 4, x0 + W - 4), rng.uniform(y0 + 4, y0 + H - 4)
        d = min(x - x0, abs(x - gb))
        if rng.uniform() < min(1, d / 70): f.add('<rect x="%.1f" y="%.1f" width="3" height="3" fill="%s"/>' % (x - 1.5, y - 1.5, MUTE))
    for y in (70, 130, 190):
        f.arrow(x0 + 40, y, x0 + 10, y, BLUE, 1.6, 5); f.arrow(gb + 36, y + 12, gb + 8, y + 12, BLUE, 1.6, 5); f.arrow(gb - 36, y - 12, gb - 8, y - 12, BLUE, 1.6, 5)
    f.text(x0, y0 + H + 22, 'вільна поверхня', 12, INK); f.text(gb, y0 + H + 22, 'межа зерна', 12, INK, 'middle')
    f.text(x0 + 31, y0 - 10, 'зона без пор', 11, BLUE, 'middle'); f.text(gb, y0 - 10, 'зона без пор', 11, BLUE, 'middle')
    f.add('<rect x="%d" y="%d" width="3" height="3" fill="%s"/>' % (430, 266, MUTE)); f.text(440, 271, 'вакансії', 11, MUTE)
    f.circle(512, 268, 6, '#fff', DIM, 1.2); f.text(522, 272, 'пори', 11, MUTE)
    return f.svg('Стоки вакансій — поверхня і межа зерна — і зони без пор біля них'), \
        'Поверхня й межа зерна поглинають вакансії (стрілки), тому поблизу них вакансій мало, а пори не зароджуються — виникає зона без пор. Далі від стоків пересичення лишається, і вакансії збираються в пори.'


def fig_pore():
    f = Fig(600, 270); s = 30; ox, oy = 75, 30; nx, ny = 16, 7
    void = {(7, 2), (8, 2), (6, 3), (7, 3), (8, 3), (9, 3), (7, 4), (8, 4), (6, 4), (8, 5) if False else (7, 5)}
    singles = {(2, 1), (13, 5), (12, 1), (3, 5)}
    grid_atoms(f, nx, ny, s, ox, oy, skip=void | singles, r=9)
    cx = np.mean([ox + i * s for i, j in void]); cy = np.mean([oy + j * s for i, j in void])
    f.add('<ellipse cx="%.1f" cy="%.1f" rx="%.1f" ry="%.1f" fill="%s" stroke="%s" stroke-width="1.4" stroke-dasharray="4 3"/>' % (cx, cy, 2.6 * s / 1.3 + 8, 2.1 * s / 1.3 + 6, '#fff', BLUE))
    for i, j in singles: hole(f, ox + i * s, oy + j * s, 9)
    for i, j in singles:
        x, y = ox + i * s, oy + j * s; a = math.atan2(cy - y, cx - x)
        f.arrow(x + 14 * math.cos(a), y + 14 * math.sin(a), x + 44 * math.cos(a), y + 44 * math.sin(a), BLUE, 1.4, 5)
    f.text(cx, cy + 4, 'пора', 13, BLUE, 'middle', weight=500)
    f.text(300, oy + (ny - 1) * s + 32, 'окремі вакансії дифундують до пори й збільшують її', 12, MUTE, 'middle')
    return f.svg('Пора як скупчення вакансій у кристалі'), \
        'Пора — це порожнина з багатьох вакансій. У пересиченому кристалі окремі вакансії приєднуються до неї, і вона росте; біля малих пор вакансій рівноважно більше, тому малі пори розчиняються на користь великих.'


def fig_grain_boundary():
    f = Fig(600, 290); x0, y0, W, H = 30, 20, 540, 210; xb = 300
    def lattice(ang, clip, col):
        a = math.radians(ang); s = 22
        f.add('<g clip-path="url(#%s)">' % clip); pts = []
        for i in range(-16, 17):
            for j in range(-16, 17):
                x = 300 + s * (i * math.cos(a) - j * math.sin(a)); y = 125 + s * (i * math.sin(a) + j * math.cos(a))
                if x0 - 10 < x < x0 + W + 10 and y0 - 10 < y < y0 + H + 10: pts.append((x, y))
        dots(f, pts, 6.5, col)
        f.add('</g>')
    f.add('<defs><clipPath id="gbL"><path d="M%d %dL%d %dQ%d %d %d %dL%d %dZ"/></clipPath>'
          '<clipPath id="gbR"><path d="M%d %dL%d %dQ%d %d %d %dL%d %dZ"/></clipPath></defs>'
          % (x0, y0, xb - 4, y0, xb + 24, 125, xb - 4, y0 + H, x0, y0 + H,
             x0 + W, y0, xb + 4, y0, xb + 32, 125, xb + 4, y0 + H, x0 + W, y0 + H))
    lattice(14, 'gbL', BLUE); lattice(-12, 'gbR', OCHRE)
    f.path('M%d %dQ%d %d %d %d' % (xb, y0, xb + 28, 125, xb, y0 + H), INK, 1.6, dash='5 4')
    f.text(150, y0 + H + 26, 'зерно 1', 12, INK, 'middle', weight=500); f.text(560, y0 + H + 26, 'зерно 2', 12, INK, 'end', weight=500)
    f.text(xb + 4, y0 + H + 26, 'межа', 12, MUTE, 'middle')
    f.arrow(xb + 22, 125, xb - 18, 125, RED, 2.2, 7)
    f.text(300, y0 + H + 46, 'червона стрілка: викривлена межа рухається до свого центра кривини', 11, RED, 'middle')
    return f.svg('Межа між двома зернами з різною орієнтацією ґратки'), \
        'Дві ґратки однакові, але повернуті одна відносно одної. На межі атоми не можуть бути «правильними» сусідами для обох зерен — звідси енергія межі. Викривлена межа рухається до свого центра кривини.'


def ising_snapshot(nx, ny, seed, sigma=2.6):
    from scipy.ndimage import gaussian_filter
    rng = np.random.default_rng(seed)
    g = gaussian_filter(rng.normal(size=(ny, nx)), sigma, mode='wrap')
    return np.where(g > np.median(g), 1, -1)


def fig_domain():
    s = ising_snapshot(44, 20, 5); c = 12; ox, oy = 36, 20
    f = Fig(600, 290); ny, nx = s.shape
    f.add('<rect x="%d" y="%d" width="%d" height="%d" fill="#f6e3c6"/>' % (ox, oy, nx * c, ny * c))
    d = ''.join('M%d %dh%dv%dh-%dz' % (ox + i * c, oy + j * c, c, c, c) for j in range(ny) for i in range(nx) if s[j, i] > 0)
    f.add('<path d="%s" fill="#cfe0f4" stroke="#cfe0f4" stroke-width="0.6"/>' % d)
    L = []
    for j in range(ny):
        for i in range(nx):
            if i + 1 < nx and s[j, i] != s[j, i + 1]: L.append((ox + (i + 1) * c, oy + j * c, ox + (i + 1) * c, oy + (j + 1) * c))
            if j + 1 < ny and s[j, i] != s[j + 1, i]: L.append((ox + i * c, oy + (j + 1) * c, ox + (i + 1) * c, oy + (j + 1) * c))
    segs(f, L, INK, 1.6)
    f.add('<rect x="%d" y="%d" width="%d" height="%d" fill="none" stroke="%s"/>' % (ox, oy, nx * c, ny * c, LINE))
    yy = oy + ny * c + 26
    for k, (fill, t) in enumerate((('#cfe0f4', 'домен s = +1'), ('#f6e3c6', 'домен s = −1'))):
        f.add('<rect x="%d" y="%d" width="16" height="12" rx="3" fill="%s" stroke="%s"/>' % (60 + 170 * k, yy - 10, fill, DIM)); f.text(82 + 170 * k, yy, t, 12, INK)
    f.line(400, yy - 4, 424, yy - 4, INK, 1.8); f.text(430, yy, 'межі доменів', 12, INK)
    return f.svg('Домени двох знаків після охолодження моделі Ізінга'), \
        'Після загартування нижче T_c кожна ділянка обирає один зі станів. Межі між доменами коштують енергії, тому з часом дрібні домени зникають, а великі ростуть.'


def ordered_snapshot(n, T, seed, sweeps=200):
    """Обмін атомів A/B (c = ½) з упорядковуючою взаємодією на квадратній ґратці; T у одиницях |J|."""
    rng = np.random.default_rng(seed); s = np.array([1] * (n * n // 2) + [-1] * (n * n // 2)); rng.shuffle(s); s = s.reshape(n, n)
    def nb(i, j): return s[(i + 1) % n, j] + s[(i - 1) % n, j] + s[i, (j + 1) % n] + s[i, (j - 1) % n]
    for _ in range(sweeps * n * n):
        i1, j1, i2, j2 = rng.integers(0, n, 4)
        if s[i1, j1] == s[i2, j2]: continue
        e0 = s[i1, j1] * nb(i1, j1) + s[i2, j2] * nb(i2, j2)
        s[i1, j1], s[i2, j2] = s[i2, j2], s[i1, j1]
        e1 = s[i1, j1] * nb(i1, j1) + s[i2, j2] * nb(i2, j2)
        dE = e1 - e0   # E = +Σ s_i s_j (антиферо: різнойменні сусіди вигідні)
        if dE > 0 and rng.uniform() > math.exp(-dE / T): s[i1, j1], s[i2, j2] = s[i2, j2], s[i1, j1]
    return s


def alpha1(s):
    n = s.shape[0]; ab = (s != np.roll(s, 1, 0)).sum() + (s != np.roll(s, 1, 1)).sum()
    return 1 - (ab / (2 * n * n)) / 0.5


def fig_sro():
    n = 12
    rng = np.random.default_rng(2); r = np.array([1] * 72 + [-1] * 72); rng.shuffle(r); r = r.reshape(n, n)
    o = ordered_snapshot(n, 3.0, 4, 120)
    f = Fig(600, 300); s = 19
    for k, (g, title) in enumerate(((r, 'випадковий розчин'), (o, 'ближній порядок'))):
        ox = 50 + k * 290; oy = 30
        L = []
        for j in range(n):
            for i in range(n):
                if i + 1 < n and g[j, i] == g[j, i + 1]: L.append((ox + i * s, oy + j * s, ox + (i + 1) * s, oy + j * s))
                if j + 1 < n and g[j, i] == g[j + 1, i]: L.append((ox + i * s, oy + j * s, ox + i * s, oy + (j + 1) * s))
        segs(f, L, RED, 4, op='0.75')
        dots(f, [(ox + i * s, oy + j * s) for j in range(n) for i in range(n) if g[j, i] > 0], 5.6, BLUE)
        dots(f, [(ox + i * s, oy + j * s) for j in range(n) for i in range(n) if g[j, i] < 0], 5.6, OCHRE)
        f.text(ox + (n - 1) * s / 2, oy + n * s + 14, title, 12, INK, 'middle', weight=500)
        f.text(ox + (n - 1) * s / 2, oy + n * s + 32, 'α₁ ≈ %.2f' % alpha1(g), 12, MUTE, 'middle')
    return f.svg('Випадковий розчин і розчин із ближнім порядком'), \
        'Склад однаковий (половина A, половина B). Червоним позначено пари однакових сусідів (A–A, B–B). Праворуч їх помітно менше (α₁ < 0): локально атоми чергуються, але шахові ділянки не узгоджені між собою — дальнього порядку немає.'


def spin(f, x, y, up, col=BLUE, L=26):
    if up is None:
        f.circle(x, y, 18, '#fff', RED, 1.8); f.text(x, y + 7, '?', 20, RED, 'middle', weight=600); return
    d = -1 if up else 1
    f.circle(x, y, 18, '#fff', LINE, 1.2)
    f.arrow(x, y - d * L / 2 * -1 + 0, x, y + d * L / 2 * -1 * -1, col, 2.2, 7) if False else f.arrow(x, y - d * -L / 2, x, y + d * -L / 2, col, 2.2, 7)


def fig_frustration():
    f = Fig(600, 280)
    sq = [(110, 70), (230, 70), (230, 190), (110, 190)]; up = [True, False, True, False]
    for k in range(4):
        (x1, y1), (x2, y2) = sq[k], sq[(k + 1) % 4]; f.line(x1, y1, x2, y2, GREEN, 3, op='0.7')
    for (x, y), u in zip(sq, up): spin(f, x, y, u)
    tri = [(400, 190), (520, 190), (460, 86)]
    f.line(400, 190, 520, 190, GREEN, 3, op='0.7'); f.line(400, 190, 460, 86, GREEN, 3, op='0.7'); f.line(520, 190, 460, 86, RED, 3, '6 4', op='0.85')
    spin(f, 400, 190, True); spin(f, 520, 190, False); spin(f, 460, 86, None)
    f.text(170, 240, 'квадрат: усі зв\'язки задоволені', 12, INK, 'middle', weight=500)
    f.text(460, 240, 'трикутник: один зв\'язок — завжди ні', 12, INK, 'middle', weight=500)
    f.line(205, 262, 229, 262, GREEN, 3, op='0.7'); f.text(235, 266, 'сусіди протилежні — вигідно', 11, MUTE)
    f.line(420, 262, 444, 262, RED, 3, '6 4'); f.text(450, 266, 'невигідно', 11, MUTE)
    return f.svg('Фрустрація на трикутнику при взаємодії, що віддає перевагу протилежним сусідам'), \
        'Взаємодія віддає перевагу протилежним сусідам (як для впорядкування сплаву). На квадраті це можна задовольнити для всіх пар, а на трикутнику третій вузол «не знає», куди дивитися: одна пара завжди невигідна.'


def rods(f, P, th, x, y, L, col, w=2.4, arrow=False):
    dx, dy = L / 2 * math.cos(th), -L / 2 * math.sin(th)
    if arrow: f.arrow(x - dx, y - dy, x + dx, y + dy, col, w, 6)
    else: f.line(x - dx, y - dy, x + dx, y + dy, col, w + 0.6)


def fig_topological_defect():
    f = Fig(600, 320); nx, ny, s = 22, 11, 24; ox, oy = 48, 28
    d1, d2 = (ox + 6.5 * s, oy + 5 * s), (ox + 14.5 * s, oy + 5 * s)
    R = []
    for j in range(ny):
        for i in range(nx):
            x, y = ox + i * s, oy + j * s
            th = 0.5 * math.atan2(-(y - d1[1]), x - d1[0]) - 0.5 * math.atan2(-(y - d2[1]), x - d2[0])
            dx, dy = 7.5 * math.cos(th), -7.5 * math.sin(th); R.append((x - dx, y - dy, x + dx, y + dy))
    segs(f, R, BLUE, 2.6)
    for (x, y), t, c in ((d1, '+½', OCHRE), (d2, '−½', RED)):
        f.circle(x, y, 9, c, '#fff', 2)
        f.add('<rect x="%.1f" y="%.1f" width="30" height="20" rx="6" fill="#fff"/>' % (x - 15, y - 36)); f.text(x, y - 21, t, 14, c, 'middle', weight=600)
    f.text(300, oy + ny * s + 16, 'обхід навколо дефекту повертає паличку на ±180°', 12, MUTE, 'middle')
    return f.svg('Поле орієнтацій нематика з дефектами +½ і −½'), \
        'Палички-директори навколо двох дефектів. Обійшовши дефект +½ (охристий) чи −½ (червоний), паличка повертається на пів оберту — для нематика це той самий стан, тому дефект стійкий. Протилежні дефекти притягуються й анігілюють.'


def fig_nematic():
    rng = np.random.default_rng(9)
    f = Fig(600, 270); nx, ny, s = 9, 6, 28
    th = rng.normal(0.25, 0.16, (ny, nx)); flip = rng.uniform(size=(ny, nx)) < 0.5
    for k, title in enumerate(('стрілки (полярний порядок, XY)', 'палички (нематичний порядок)')):
        ox = 58 + k * 290; oy = 40
        for j in range(ny):
            for i in range(nx):
                t = th[j, i] + (math.pi if flip[j, i] else 0)
                rods(f, None, t, ox + i * s, oy + j * s, 20, BLUE if k == 0 else OCHRE, 2, arrow=(k == 0))
        f.text(ox + (nx - 1) * s / 2, oy + ny * s + 12, title, 12, INK, 'middle', weight=500)
    f.text(58 + 4 * s, 40 + ny * s + 32, 'm ≈ 0: стрілки скасовують одна одну', 12, MUTE, 'middle')
    f.text(348 + 4 * s, 40 + ny * s + 32, 'Q ≈ 1: осі майже паралельні', 12, MUTE, 'middle')
    return f.svg('Однакові орієнтації як стрілки і як палички: полярний і нематичний порядок'), \
        'Ліворуч і праворуч ті самі кути, але половина з них повернута на 180°. Для стрілок (XY) це безлад — намагніченість m ≈ 0. Для паличок φ і φ + π однакові, тому порядок майже повний: Q = |⟨e^{2iφ}⟩| ≈ 1.'


def fig_coordination():
    f = Fig(600, 290); s = 46; cx, cy = 300, 125
    cols = {1: BLUE, 2: '#5b93d1', 4: '#9fc0e6'}
    for i in range(-5, 6):
        for j in range(-2, 3):
            d2 = i * i + j * j
            f.circle(cx + i * s, cy + j * s, 11 if d2 == 0 else 9, OCHRE if d2 == 0 else cols.get(d2, '#e2e2e7'))
    for r, lab in ((1, '1'), (math.sqrt(2), '2'), (2, '3')):
        f.add('<circle cx="%d" cy="%d" r="%.1f" fill="none" stroke="%s" stroke-width="1" stroke-dasharray="4 4"/>' % (cx, cy, r * s, DIM))
    rows = [(BLUE, 'перша сфера: 4 сусіди на відстані a'), ('#5b93d1', 'друга: 4 на a√2'), ('#9fc0e6', 'третя: 4 на 2a')]
    xs = [70, 330, 460]
    for x, (c, t) in zip(xs, rows):
        f.circle(x, 266, 7, c); f.text(x + 12, 270, t, 11.5, MUTE)
    return f.svg('Координаційні сфери вузла квадратної ґратки'), \
        'Центральний вузол (охристий) і три його координаційні сфери на квадратній ґратці: z = 4 найближчих сусіди, потім 4 на діагоналях і 4 через вузол. В інших ґратках числа інші (ОЦК — 8 + 6, ГЦК — 12 + 6).'


def fig_glauber_kawasaki():
    f = Fig(600, 270); s = 34
    pat = [[1, 1, -1, -1, 1], [1, 1, 1, -1, -1], [-1, 1, 1, 1, -1], [-1, -1, 1, 1, 1]]
    def grid(ox, oy, mark):
        for j, row in enumerate(pat):
            for i, v in enumerate(row):
                c = BLUE if v > 0 else OCHRE
                if (i, j) in mark: f.add('<circle cx="%.1f" cy="%.1f" r="16" fill="none" stroke="%s" stroke-width="1.6"/>' % (ox + i * s, oy + j * s, INK))
                f.circle(ox + i * s, oy + j * s, 11, c)
                f.text(ox + i * s, oy + j * s + 4.5, '+' if v > 0 else '−', 13, '#fff', 'middle', weight=700)
    grid(70, 50, {(2, 1)}); grid(360, 50, {(1, 2), (0, 2)})
    curved(f, 70 + 2 * s + 18, 50 + s - 12, 70 + 2 * s + 18, 50 + s + 14, -22, INK, 1.5)
    curved(f, 360 + 0 * s, 50 + 2 * s + 18, 360 + 1 * s, 50 + 2 * s + 18, -14, INK, 1.5)
    curved(f, 360 + 1 * s, 50 + 2 * s - 18, 360 + 0 * s, 50 + 2 * s - 18, -14, INK, 1.5)
    f.text(70 + 2 * s, 210, 'Глаубер: один спін змінює знак', 12, INK, 'middle', weight=500)
    f.text(70 + 2 * s, 228, 'm змінюється (модель A)', 11, MUTE, 'middle')
    f.text(360 + 2 * s, 210, 'Кавасакі: сусіди міняються місцями', 12, INK, 'middle', weight=500)
    f.text(360 + 2 * s, 228, 'склад зберігається (модель B)', 11, MUTE, 'middle')
    return f.svg('Елементарні кроки динаміки Глаубера і обміну Кавасакі'), \
        'Глаубер (і Метрополіс) перевертає один спін — середнє m змінюється. Кавасакі міняє місцями двох різних сусідів — кількість «+» і «−» (склад сплаву) лишається точною.'


def fig_fick():
    from math import erf
    f = Fig(600, 280); P = Plot(f, 70, 30, 450, 190, (-5, 5), (0, 1.1))
    P.axes('x', 'c', [(0, '0')], [(1, '1'), (0.5, '0.5')])
    P.curve([-5, 0, 0, 5], [1, 1, 0, 0], color=DIM, w=1.3, dash='4 4')
    x = np.linspace(-5, 5, 300)
    for Dt, col, w in ((0.15, '#9fc0e6', 1.6), (0.7, '#5b93d1', 1.9), (2.6, BLUE, 2.4)):
        c = np.array([0.5 * (1 - erf(v / (2 * math.sqrt(Dt)))) for v in x]); P.curve(x, c, color=col, w=w)
    legend(f, 405, 50, [(DIM, '4 4', 't = 0'), ('#9fc0e6', None, 't₁'), ('#5b93d1', None, 't₂ > t₁'), (BLUE, None, 't₃ > t₂')])
    f.text(P.X(0) + 8, P.Y(0.5) + 4, '', 11)
    return f.svg('Профілі концентрації в дифузійній парі в різні моменти часу'), \
        'Розв\'язок другого закону Фіка для сходинки: c = ½·erfc(x/2√(Dt)). Профіль розпливається, ширина росте як √(Dt), а в точці x = 0 концентрація весь час ½.'


def fig_matano():
    from math import erf
    def c(x): return 0.5 * (1 - erf(x / (1.7 + 0.75 * math.tanh(x / 1.2))))   # D̃ росте з x — профіль плавно несиметричний
    xs = np.linspace(-6, 8, 1400); cs = np.array([c(v) for v in xs]); dx = xs[1] - xs[0]
    best = None
    for xm in np.linspace(-1, 2, 601):
        L = ((1 - cs) * (xs < xm)).sum() * dx; R = (cs * (xs >= xm)).sum() * dx
        if best is None or abs(L - R) < best[1]: best = (xm, abs(L - R))
    xm = best[0]
    f = Fig(600, 280); P = Plot(f, 60, 30, 470, 190, (-6, 8), (0, 1.1))
    P.axes('x', 'c', [(xm, 'x_M')], [(1, '1')])
    mL = xs <= xm; mR = xs >= xm
    f.path(P.d(xs[mL], cs[mL]) + 'L%.1f %.1fL%.1f %.1fZ' % (P.X(xm), P.Y(1), P.X(-6), P.Y(1)), 'none', 0, fill=BLUE, fop='0.18')
    f.path(P.d(xs[mR], cs[mR]) + 'L%.1f %.1fL%.1f %.1fZ' % (P.X(8), P.Y(0), P.X(xm), P.Y(0)), 'none', 0, fill=OCHRE, fop='0.25')
    f.line(P.X(-6), P.Y(1), P.X(8), P.Y(1), LINE, 1, '3 3')
    P.curve(xs, cs, color=INK, w=2.2)
    f.line(P.X(xm), P.Y(0), P.X(xm), P.Y(1.06), RED, 1.6, '5 4')
    f.text(P.X(xm) + 6, P.Y(1.05), 'площина Матано', 11, RED)
    f.text(P.X(xm - 0.45), P.Y(0.9), 'S_1', 13, '#1f5a9a', 'middle', italic=True)
    f.text(P.X(xm + 1.0), P.Y(0.07), 'S_2', 13, '#8a5512', 'middle', italic=True)
    f.text(P.X(4.5), P.Y(0.62), 'S_1 = S_2', 12, INK, 'middle', italic=True)
    return f.svg('Площина Матано на несиметричному профілі концентрації'), \
        'Коли D̃ залежить від складу, профіль несиметричний. Площина Матано x_M проводиться так, щоб заштриховані площі S₁ і S₂ були рівні: скільки речовини пішло вправо, стільки прийшло зліва. Від неї відраховують x у формулі для D̃(c).'


def fig_reactive():
    f = Fig(600, 300); x0, W = 70, 460; xa, xb = x0 + 190, x0 + 270
    f.add('<rect x="%d" y="30" width="%d" height="46" rx="8" fill="#cfe0f4"/>' % (x0, xa - x0 + 8))
    f.add('<rect x="%d" y="30" width="%d" height="46" rx="8" fill="#f6e3c6"/>' % (xb - 8, x0 + W - xb + 8))
    f.add('<rect x="%d" y="30" width="%d" height="46" fill="#e3d6ee"/>' % (xa, xb - xa))
    f.text(x0 + 16, 58, 'A', 15, BLUE, weight=600); f.text(x0 + W - 16, 58, 'B', 15, '#8a5512', 'end', weight=600)
    f.text((xa + xb) / 2, 58, 'фаза β', 12, '#5b3f7a', 'middle', weight=500)
    f.arrow((xa + xb) / 2, 90, xa + 2, 90, INK, 1.1, 5); f.arrow((xa + xb) / 2, 90, xb - 2, 90, INK, 1.1, 5)
    f.text((xa + xb) / 2, 106, 'L', 13, INK, 'middle', italic=True)
    P = Plot(f, x0, 130, W, 120, (0, 1), (0, 1.05))
    P.axes('x', 'c_B', [], [(1, '1')])
    ua = (xa - x0) / W; ub = (xb - x0) / W
    xs = [0, ua - 0.002, ua, ub, ub + 0.002, 1]; ys = [0.02, 0.04, 0.42, 0.56, 0.96, 0.98]
    P.curve([0, ua], [0.02, 0.05], color=INK, w=2.2); P.curve([ua, ua], [0.05, 0.42], color=INK, w=2.2, dash='3 3')
    P.curve([ua, ub], [0.42, 0.56], color='#7a52a8', w=2.6); P.curve([ub, ub], [0.56, 0.95], color=INK, w=2.2, dash='3 3')
    P.curve([ub, 1], [0.95, 0.98], color=INK, w=2.2)
    f.line(P.X(ub) + 10, P.Y(0.42), P.X(ub) + 10, P.Y(0.56), '#7a52a8', 1.2)
    f.text(P.X(ub) + 16, P.Y(0.49) + 4, 'Δc — область гомогенності β', 11, '#5b3f7a')
    return f.svg('Шар проміжної фази між A і B та профіль складу через нього'), \
        'Між A і B виростає шар проміжної фази β товщини L. Склад змінюється стрибками на межах фаз, а всередині β — лише в межах вузької області гомогенності Δc; потік крізь шар ~ D_W/L, тому шар росте параболічно.'


FIGS2 = {
    'vacancy': fig_vacancy, 'vacancy-sinks': fig_sinks, 'pore': fig_pore, 'grain-boundary': fig_grain_boundary,
    'domain': fig_domain, 'sro': fig_sro, 'frustration': fig_frustration, 'topological-defect': fig_topological_defect,
    'nematic': fig_nematic, 'coordination': fig_coordination, 'kawasaki': fig_glauber_kawasaki,
    'fick': fig_fick, 'boltzmann-matano': fig_matano, 'reactive-diffusion': fig_reactive,
}
