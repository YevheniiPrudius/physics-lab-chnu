# -*- coding: utf-8 -*-
"""Схеми для глосарію: SVG, обчислені з тих самих формул, що й у документації.
Запуск з кореня проекту:  python3 tools/glossary/build_figs.py  →  js/glossary-figs.js
Потрібні numpy і scipy."""
import json, math, os, re
import numpy as np

BLUE = '#0066cc'; OCHRE = '#c27c1e'; INK = '#1d1d1f'; MUTE = '#6e6e73'; DIM = '#86868b'; LINE = '#d2d2d7'; SOFT = '#f5f5f7'
RED = '#c8402f'; GREEN = '#1d8348'
SANS = "Inter,-apple-system,system-ui,sans-serif"; SERIF = "Newsreader,Georgia,serif"


def esc(s):
    return s.replace('&', '&amp;').replace('<', '&lt;').replace('>', '&gt;')


def rich(s):
    """'T_c', 'x^2', 'Δ*G*' → tspan. _x / _{..} — нижній індекс, ^x / ^{..} — верхній."""
    out = []; i = 0; shift = 0
    toks = re.split(r'(_\{[^}]*\}|\^\{[^}]*\}|_[A-Za-zα-ω0-9*]|\^[A-Za-zα-ω0-9*−+])', s)
    for t in toks:
        if not t: continue
        if t[0] in '_^':
            body = t[2:-1] if t[1] == '{' else t[1:]
            dy = 4 if t[0] == '_' else -6
            out.append('<tspan dy="%d" font-size="72%%">%s</tspan>' % (dy - shift, esc(body))); shift = dy
        else:
            if shift:
                out.append('<tspan dy="%d">%s</tspan>' % (-shift, esc(t))); shift = 0
            else:
                out.append(esc(t))
    return ''.join(out)


class Fig:
    def __init__(self, w, h):
        self.w, self.h, self.el = w, h, []

    def add(self, s): self.el.append(s)

    def text(self, x, y, s, size=12, color=MUTE, anchor='start', italic=False, weight=None, serif=False):
        fam = SERIF if (serif or italic) else SANS
        st = ' font-style="italic"' if italic else ''
        wt = ' font-weight="%s"' % weight if weight else ''
        self.add('<text x="%.1f" y="%.1f" font-family="%s" font-size="%s" fill="%s" text-anchor="%s"%s%s>%s</text>'
                 % (x, y, fam, size, color, anchor, st, wt, rich(s)))

    def line(self, x1, y1, x2, y2, color=INK, w=1.2, dash=None, cap='round', op=None):
        d = ' stroke-dasharray="%s"' % dash if dash else ''
        o = ' stroke-opacity="%s"' % op if op else ''
        self.add('<line x1="%.1f" y1="%.1f" x2="%.1f" y2="%.1f" stroke="%s" stroke-width="%s" stroke-linecap="%s"%s%s/>'
                 % (x1, y1, x2, y2, color, w, cap, d, o))

    def path(self, d, color=INK, w=1.6, fill='none', dash=None, op=None, fop=None):
        ds = ' stroke-dasharray="%s"' % dash if dash else ''
        o = ' stroke-opacity="%s"' % op if op else ''
        fo = ' fill-opacity="%s"' % fop if fop else ''
        self.add('<path d="%s" fill="%s" stroke="%s" stroke-width="%s" stroke-linejoin="round" stroke-linecap="round"%s%s%s/>'
                 % (d, fill, color, w, ds, o, fo))

    def circle(self, x, y, r, fill=INK, stroke='none', sw=1):
        self.add('<circle cx="%.1f" cy="%.1f" r="%s" fill="%s" stroke="%s" stroke-width="%s"/>' % (x, y, r, fill, stroke, sw))

    def arrow(self, x1, y1, x2, y2, color=INK, w=1.3, head=6):
        self.line(x1, y1, x2, y2, color, w)
        a = math.atan2(y2 - y1, x2 - x1)
        p1 = (x2 - head * math.cos(a - 0.45), y2 - head * math.sin(a - 0.45))
        p2 = (x2 - head * math.cos(a + 0.45), y2 - head * math.sin(a + 0.45))
        self.add('<path d="M%.1f %.1fL%.1f %.1fL%.1f %.1fZ" fill="%s"/>' % (x2, y2, p1[0], p1[1], p2[0], p2[1], color))

    def svg(self, label):
        return ('<svg viewBox="0 0 %d %d" role="img" aria-label="%s" xmlns="http://www.w3.org/2000/svg">' % (self.w, self.h, esc(label))
                + ''.join(self.el) + '</svg>')


class Plot:
    """Прямокутна область графіка з відображенням даних у пікселі."""
    def __init__(self, fig, x0, y0, w, h, xr, yr):
        self.f, self.x0, self.y0, self.w, self.h, self.xr, self.yr = fig, x0, y0, w, h, xr, yr

    def X(self, x): return self.x0 + (x - self.xr[0]) / (self.xr[1] - self.xr[0]) * self.w
    def Y(self, y): return self.y0 + self.h - (y - self.yr[0]) / (self.yr[1] - self.yr[0]) * self.h

    def d(self, xs, ys, close=False, eps=0.3):
        # проріджування Рамера–Дугласа–Пекера: відхилення від справжньої кривої < eps px
        P = [(self.X(x), self.Y(y)) for x, y in zip(xs, ys)]
        def rdp(a, b):
            ax, ay = P[a]; bx, by = P[b]; L = math.hypot(bx - ax, by - ay) or 1e-9
            best, k = -1, -1
            for i in range(a + 1, b):
                px, py = P[i]
                dd = abs((bx - ax) * (ay - py) - (ax - px) * (by - ay)) / L
                if dd > best: best, k = dd, i
            if best > eps: return rdp(a, k)[:-1] + rdp(k, b)
            return [a, b]
        idx = rdp(0, len(P) - 1) if len(P) > 2 else list(range(len(P)))
        return 'M' + 'L'.join('%.1f %.1f' % P[i] for i in idx) + ('Z' if close else '')

    def curve(self, xs, ys, **kw):
        # обрізаємо частини кривої за межами області (по краях графіка)
        xs = np.asarray(xs, float); ys = np.asarray(ys, float)
        ok = (ys <= self.yr[1] + 1e-9) & (ys >= self.yr[0] - 1e-9) & (xs >= self.xr[0] - 1e-9) & (xs <= self.xr[1] + 1e-9)
        if ok.all(): self.f.path(self.d(xs, ys), **kw); return
        idx = np.where(ok)[0]
        if not len(idx): return
        runs = np.split(idx, np.where(np.diff(idx) > 1)[0] + 1)
        for r in runs:
            if len(r) > 1: self.f.path(self.d(xs[r], ys[r]), **kw)

    def axes(self, xl=None, yl=None, xticks=(), yticks=()):
        f = self.f; bx, by = self.x0, self.y0 + self.h
        f.arrow(bx, by, bx + self.w + 10, by, INK, 1.1, 5)
        f.arrow(bx, by, bx, self.y0 - 10, INK, 1.1, 5)
        if xl: f.text(bx + self.w + 12, by + 4, xl, 13, INK, 'start', italic=True)
        if yl: f.text(bx, self.y0 - 16, yl, 13, INK, 'middle', italic=True)
        for v, s in xticks:
            f.line(self.X(v), by, self.X(v), by + 4, INK, 1)
            f.text(self.X(v), by + 17, s, 11, DIM, 'middle')
        for v, s in yticks:
            f.line(bx - 4, self.Y(v), bx, self.Y(v), INK, 1)
            f.text(bx - 8, self.Y(v) + 4, s, 11, DIM, 'end')


# ------------------------------------------------------------------ регулярний розчин (зведені одиниці)
# f/(k_B T_c) = 2c(1−c) + τ[c ln c + (1−c) ln(1−c)],  τ = T/T_c
def f_rs(c, tau): return 2 * c * (1 - c) + tau * (c * np.log(c) + (1 - c) * np.log(1 - c))
def tau_bin(c): return 2 * (1 - 2 * c) / np.log((1 - c) / c)
def tau_sp(c): return 4 * c * (1 - c)
def c_bin(tau):  # ліва гілка бінодалі
    lo, hi = 1e-9, 0.5 - 1e-9
    for _ in range(80):
        m = (lo + hi) / 2
        if tau_bin(m) < tau: lo = m
        else: hi = m
    return lo
def c_sp(tau): return 0.5 - 0.5 * math.sqrt(1 - tau)


def td_panel(f, P, emph=None, tie=None, labels=True):
    cs = np.linspace(0.002, 0.498, 300)
    cl = np.concatenate([cs, [0.5], 1 - cs[::-1]])
    tb = np.concatenate([tau_bin(cs), [1.0], tau_bin(cs)[::-1]])
    ts = tau_sp(cl)
    # заливки: метастабільна (між кривими) і нестійка (під спінодаллю)
    f.path(P.d(cl, tb) + 'L%.1f %.1fL%.1f %.1fZ' % (P.X(1), P.Y(0), P.X(0), P.Y(0)), 'none', 0, fill=BLUE, fop='0.07')
    f.path(P.d(cl, ts) + 'L%.1f %.1fL%.1f %.1fZ' % (P.X(1), P.Y(0), P.X(0), P.Y(0)), 'none', 0, fill=OCHRE, fop='0.13')
    wb, ws = (3, 1.4) if emph == 'binodal' else ((1.4, 3) if emph == 'spinodal' else (2.2, 2))
    ob, os_ = ('0.45' if emph == 'spinodal' else None), ('0.45' if emph == 'binodal' else None)
    P.curve(cl, tb, color=BLUE, w=wb, op=ob)
    P.curve(cl, ts, color=OCHRE, w=ws, dash='6 5', op=os_)
    f.circle(P.X(0.5), P.Y(1), 3.6, INK)
    f.text(P.X(0.5) + 8, P.Y(1) - 7, 'критична точка', 11, MUTE)
    if labels:
        f.text(P.X(0.5), P.Y(1.1), 'однорідний розчин', 12, INK, 'middle')
        f.text(P.X(0.5), P.Y(0.36), 'нестійкий', 12, '#8a5512', 'middle', weight=500)
        f.text(P.X(0.5), P.Y(0.36) + 15, 'спінодальний розпад', 11, '#8a5512', 'middle')
        f.text(P.X(0.155), P.Y(0.5), 'метастабільний', 11, '#2a5f9e', 'middle')
        f.text(P.X(0.155), P.Y(0.5) + 14, 'зародження', 11, '#2a5f9e', 'middle')
    if tie is not None:
        t0 = tie; a = c_bin(t0)
        P.curve([a, 1 - a], [t0, t0], color=INK, w=1.3)
        for c in (a, 1 - a): f.circle(P.X(c), P.Y(t0), 3.4, BLUE)


def legend(f, x, y, items):
    for i, (col, dash, s) in enumerate(items):
        yy = y + 18 * i
        f.line(x, yy, x + 26, yy, col, 2.2, dash)
        f.text(x + 34, yy + 4, s, 12, INK)


def fig_phase_diagram():
    f = Fig(600, 330); P = Plot(f, 70, 40, 440, 240, (0, 1), (0, 1.2))
    P.axes('c', 'T / T_c', [(0, '0'), (0.5, '0.5'), (1, '1')], [(0.5, '0.5'), (1, '1')])
    td_panel(f, P)
    legend(f, 410, 52, [(BLUE, None, 'бінодаль'), (OCHRE, '6 5', 'спінодаль')])
    return f.svg('Фазова діаграма розчину з розшаруванням: бінодаль, спінодаль і три області'), \
        'Розчин, схильний до розшарування (регулярний розчин у середньому полі). Над бінодаллю однорідний стан стійкий; між бінодаллю і спінодаллю — метастабільний, розпад іде через зародження; під спінодаллю — нестійкий.'


def f_panel(f, P, tau, a_lin=0.06, mark='binodal'):
    cs = np.linspace(0.004, 0.996, 400)
    fs = f_rs(cs, tau) + a_lin * cs
    P.curve(cs, fs, color=INK, w=2)
    cb = c_bin(tau); fb = f_rs(cb, tau) + a_lin * cb
    if mark == 'binodal':
        xs = np.array([0.0, 1.0]); P.curve(xs, fb + a_lin * (xs - cb), color=BLUE, w=1.6, dash='5 4')
        for c in (cb, 1 - cb):
            f.circle(P.X(c), P.Y(f_rs(c, tau) + a_lin * c), 4, BLUE)
    else:
        cp = c_sp(tau)
        seg = np.linspace(cp, 1 - cp, 120)
        P.curve(seg, f_rs(seg, tau) + a_lin * seg, color=OCHRE, w=3.2)
        for c in (cp, 1 - cp):
            f.circle(P.X(c), P.Y(f_rs(c, tau) + a_lin * c), 4, OCHRE)
    return cb


def fig_two_panel(kind):
    tau = 0.6
    f = Fig(600, 470)
    P = Plot(f, 70, 36, 440, 210, (0, 1), (0, 1.2))
    P.axes(None, 'T / T_c', [], [(0.5, '0.5'), (1, '1')])
    td_panel(f, P, emph=kind, labels=False)
    P.curve([0, 1], [tau, tau], color=DIM, w=1, dash='2 4')
    f.text(P.X(1) + 6, P.Y(tau) + 4, 'T', 12, MUTE, italic=True)
    cs_ = np.linspace(0.004, 0.996, 400); fv = f_rs(cs_, tau) + 0.06 * cs_
    Q = Plot(f, 70, 300, 440, 130, (0, 1), (fv.min() - 0.02, fv.max() + 0.03))
    Q.axes('c', 'f(c)', [(0, '0'), (0.5, '0.5'), (1, '1')], [])
    cb = f_panel(f, Q, tau, mark=kind)
    pts = (cb, 1 - cb) if kind == 'binodal' else (c_sp(tau), 1 - c_sp(tau))
    col = BLUE if kind == 'binodal' else OCHRE
    for c in pts:
        f.line(P.X(c), P.Y(tau), Q.X(c), Q.Y(f_rs(c, tau) + 0.06 * c), col, 1, '2 3')
        f.circle(P.X(c), P.Y(tau), 4, col)
    if kind == 'binodal':
        f.text(P.X(0.5), P.Y(0.88), 'бінодаль', 13, BLUE, 'middle', weight=500)
        f.text(Q.X(0.5), Q.y0 - 4, 'спільна дотична торкається f(c) у складах фаз', 11, MUTE, 'middle')
        cap = ('Бінодаль (вгорі) — геометричне місце складів рівноважних фаз. Кожну її пару точок дає спільна дотична до кривої вільної енергії '
               'при цій температурі (внизу); між ними однорідний сплав має вищу енергію, ніж суміш двох фаз.')
        lab = 'Бінодаль на фазовій діаграмі і спільна дотична до f(c)'
    else:
        f.text(P.X(0.5), P.Y(0.88), 'спінодаль', 13, '#8a5512', 'middle', weight=500)
        f.text(Q.X(0.5), Q.y0 - 4, 'між точками перегину f″ < 0 — однорідний стан нестійкий', 11, MUTE, 'middle')
        cap = ('Спінодаль (вгорі) проходить через точки перегину кривої f(c) (внизу). Між ними крива опукла вгору (f″ < 0), '
               'і будь-яка мала хвиля складу знижує енергію — розпад іде без бар\'єра.')
        lab = 'Спінодаль на фазовій діаграмі і точки перегину f(c)'
    return f.svg(lab), cap


def fig_common_tangent():
    tau = 0.6; a = 0.06
    cs = np.linspace(0.004, 0.996, 400); fv = f_rs(cs, tau) + a * cs
    f = Fig(600, 300); P = Plot(f, 70, 36, 440, 210, (0, 1), (fv.min() - 0.03, fv.max() + 0.03))
    P.axes('c', 'f(c)', [], [])
    P.curve(cs, fv, color=INK, w=2)
    cb = c_bin(tau); fb = f_rs(cb, tau) + a * cb
    xs = np.array([0.02, 0.98]); P.curve(xs, fb + a * (xs - cb), color=BLUE, w=1.8)
    c0 = 0.42; y_h = f_rs(c0, tau) + a * c0; y_m = fb + a * (c0 - cb)
    f.line(P.X(c0), P.Y(y_m), P.X(c0), P.Y(y_h), OCHRE, 1.8)
    f.circle(P.X(c0), P.Y(y_h), 3.6, INK); f.circle(P.X(c0), P.Y(y_m), 3.6, OCHRE)
    f.text(P.X(c0) + 8, (P.Y(y_m) + P.Y(y_h)) / 2 + 4, 'виграш від розшарування', 11, '#8a5512')
    for c, s in ((cb, 'c_1'), (1 - cb, 'c_2')):
        f.circle(P.X(c), P.Y(fb + a * (c - cb)), 4.2, BLUE)
        f.line(P.X(c), P.Y(fb + a * (c - cb)), P.X(c), P.Y(P.yr[0]), BLUE, 1, '2 3')
        f.text(P.X(c), P.Y(P.yr[0]) + 17, s, 13, BLUE, 'middle', italic=True)
    f.text(P.X(c0), P.Y(P.yr[0]) + 17, 'c', 13, INK, 'middle', italic=True)
    f.line(P.X(c0), P.Y(y_m), P.X(c0), P.Y(P.yr[0]), DIM, 1, '2 3')
    f.text(P.X(0.78), P.Y(fb + a * (0.78 - cb)) + 20, 'спільна дотична', 12, BLUE, 'middle')
    return f.svg('Правило спільної дотичної до кривої вільної енергії'), \
        'Дотична торкається f(c) у двох точках — це склади фаз c₁ і c₂. Сплав середнього складу c між ними має енергію на дотичній, нижчу за енергію однорідного стану.'


def fig_lever():
    tau = 0.6; a = c_bin(tau); c = 0.62
    f = Fig(600, 300); P = Plot(f, 70, 36, 440, 210, (0, 1), (0, 1.2))
    P.axes('c', 'T / T_c', [], [(1, '1')])
    cs = np.linspace(0.002, 0.498, 300)
    cl = np.concatenate([cs, [0.5], 1 - cs[::-1]]); tb = np.concatenate([tau_bin(cs), [1.0], tau_bin(cs)[::-1]])
    f.path(P.d(cl, tb) + 'L%.1f %.1fL%.1f %.1fZ' % (P.X(1), P.Y(0), P.X(0), P.Y(0)), 'none', 0, fill=BLUE, fop='0.07')
    P.curve(cl, tb, color=BLUE, w=2.2)
    y = P.Y(tau)
    f.line(P.X(a), y, P.X(1 - a), y, INK, 1.6)
    for x, s in ((a, 'c_1'), (1 - a, 'c_2')):
        f.circle(P.X(x), y, 4.2, BLUE); f.text(P.X(x), P.Y(0) + 17, s, 13, BLUE, 'middle', italic=True)
        f.line(P.X(x), y, P.X(x), P.Y(0), BLUE, 1, '2 3')
    f.circle(P.X(c), y, 4.6, OCHRE); f.text(P.X(c), P.Y(0) + 17, 'c', 13, '#8a5512', 'middle', italic=True)
    f.line(P.X(c), y, P.X(c), P.Y(0), OCHRE, 1, '2 3')
    f.text((P.X(a) + P.X(c)) / 2, y - 9, 'c − c_1', 12, INK, 'middle', italic=True)
    f.text((P.X(c) + P.X(1 - a)) / 2, y - 9, 'c_2 − c', 12, INK, 'middle', italic=True)
    f.text(P.X(0.5), P.Y(0.25), 'частка фази 2:  x_2 = (c − c_1)/(c_2 − c_1)', 12, INK, 'middle')
    return f.svg('Правило важеля на конноді двофазної області'), \
        'Горизонтальний відрізок (коннода) між складами фаз c₁ і c₂. Точка c ділить його, як важіль: що ближче c до c₂, то більше фази 2.'


def fig_metastable():
    x = np.linspace(-1.55, 1.6, 400); g = 0.25 * x ** 4 - 0.5 * x ** 2 - 0.12 * x
    f = Fig(600, 280); P = Plot(f, 70, 30, 440, 200, (-1.6, 1.65), (g.min() - 0.08, 0.75))
    P.axes('η', 'f', [], [])
    P.curve(x, g, color=INK, w=2.2)
    r = np.roots([1, 0, -1, -0.12]).real; r.sort()  # f' = x³ − x − 0.12
    m1, mx, m2 = r
    gf = lambda t: 0.25 * t ** 4 - 0.5 * t ** 2 - 0.12 * t
    f.circle(P.X(m1), P.Y(gf(m1)), 7, OCHRE, '#fff', 2); f.circle(P.X(m2), P.Y(gf(m2)), 7, BLUE, '#fff', 2)
    f.text(P.X(m1), P.Y(gf(m1)) + 26, 'метастабільний', 12, '#8a5512', 'middle', weight=500)
    f.text(P.X(m2), P.Y(gf(m2)) + 26, 'стійкий', 12, BLUE, 'middle', weight=500)
    x1, x2, y1, y2 = P.X(m1), P.X(mx), P.Y(gf(m1)), P.Y(gf(mx))
    f.line(x1, y1, x2 + 14, y1, DIM, 1, '2 3'); f.line(x2 - 8, y2, x2 + 14, y2, DIM, 1, '2 3')
    f.arrow(x2 + 8, y1, x2 + 8, y2 + 1, OCHRE, 1.3, 5); f.arrow(x2 + 8, y2, x2 + 8, y1 - 1, OCHRE, 1.3, 5)
    f.text(x2 + 8, y2 - 12, 'бар\'єр', 12, '#8a5512', 'middle')
    return f.svg('Метастабільний і стійкий мінімуми вільної енергії'), \
        'Метастабільний стан — локальний мінімум f. Малі збурення повертають систему назад; перейти до глобального мінімуму вона може, лише подолавши бар\'єр.'


def fig_order_parameter():
    f = Fig(600, 250)
    P = Plot(f, 60, 40, 210, 150, (0, 1.3), (0, 1.1)); Q = Plot(f, 350, 40, 210, 150, (0, 1.3), (0, 1.1))
    for R, t in ((P, 'другого роду'), (Q, 'першого роду')):
        R.axes('T', 'η', [(1, 'T_c' if R is P else 'T_0')], [(1, '1')])
        f.text(R.x0 + R.w / 2, R.y0 + R.h + 40, 'перехід ' + t, 12, INK, 'middle', weight=500)
    ts = np.linspace(0.001, 0.999, 200); et = []
    for tau in ts:
        e = 1.0
        for _ in range(200): e = math.tanh(e / tau)
        et.append(e)
    P.curve(np.concatenate([ts, [1, 1.3]]), np.concatenate([et, [0, 0]]), color=BLUE, w=2.4)
    t2 = np.linspace(0, 1, 120); e2 = 1 - 0.38 * t2 ** 3
    Q.curve(t2, e2, color=BLUE, w=2.4); Q.curve([1, 1.3], [0, 0], color=BLUE, w=2.4)
    f.line(Q.X(1), Q.Y(e2[-1]), Q.X(1), Q.Y(0), BLUE, 1.2, '3 3')
    f.text(Q.X(1) + 7, Q.Y(0.35), 'стрибок', 11, MUTE)
    return f.svg('Параметр порядку при переходах першого і другого роду'), \
        'Ліворуч η плавно спадає до нуля в T_c (середнє поле, η ∝ (T_c − T)^{1/2} біля переходу). Праворуч η стрибком падає до нуля в T₀.'


def landau_fig(kind):
    f = Fig(600, 280); P = Plot(f, 70, 30, 440, 200, (-1.45, 1.45), (-0.24, 0.42))
    P.axes('η', 'f(η)', [], [])
    x = np.linspace(-1.45, 1.45, 400)
    if kind == 'second':
        cur = [(0.35, DIM, 'T > T_c'), (0.0, INK, 'T = T_c'), (-0.35, BLUE, 'T < T_c')]
        for a, col, s in cur:
            P.curve(x, a * x ** 2 + 0.25 * x ** 4, color=col, w=2.2 if col != DIM else 1.8)
        e = math.sqrt(0.7); P.curve([e, e], [-0.24, 0.35 * -e * e + 0.25 * e ** 4], color=BLUE, w=1, dash='2 3')
        f.circle(P.X(e), P.Y(-0.35 * e * e + 0.25 * e ** 4), 3.6, BLUE); f.circle(P.X(-e), P.Y(-0.35 * e * e + 0.25 * e ** 4), 3.6, BLUE)
        lab = 'Вільна енергія Ландау при переході другого роду'
        cap = 'Вище T_c єдиний мінімум при η = 0; у T_c він стає пласким і нижче розщеплюється на два симетричні мінімуми ±η, що неперервно розходяться від нуля.'
    else:
        g = lambda t, a: a * t ** 2 - 0.9 * t ** 4 + 0.62 * t ** 6
        a0 = 0.9 ** 2 / (4 * 0.62)  # рівні мінімуми
        cur = [(a0 + 0.12, DIM, 'T > T_0'), (a0, INK, 'T = T_0'), (a0 - 0.1, BLUE, 'T < T_0')]
        for a, col, s in cur:
            P.curve(x, g(x, a), color=col, w=2.2 if col != DIM else 1.8)
        e = math.sqrt(0.9 / (2 * 0.62))
        for s in (1, -1): f.circle(P.X(s * e), P.Y(g(e, a0)), 3.6, INK)
        f.circle(P.X(0), P.Y(0), 3.6, INK)
        f.text(P.X(0.5), P.Y(0.12), 'бар\'єр між мінімумами', 11, MUTE, 'middle')
        lab = 'Вільна енергія при переході першого роду'
        cap = 'Біля T₀ є мінімуми і при η = 0, і при скінченному η, розділені бар\'єром. У T₀ вони однаково глибокі; тому η змінюється стрибком, можливі метастабільність і гістерезис.'
    legend(f, 255, 44, [(c, None, s) for a, c, s in cur])
    return f.svg(lab), cap


def fig_hysteresis():
    T = 0.6
    m = np.linspace(-0.995, 0.995, 600); h = T * np.arctanh(m) - m
    ms = math.sqrt(1 - T); hc = abs(T * math.atanh(ms) - ms)
    f = Fig(600, 300); P = Plot(f, 90, 30, 420, 220, (-0.62, 0.62), (-1.1, 1.1))
    P.axes('h', 'm', [(-hc, '−h_c'), (hc, 'h_c')], [(1, '1'), (-1, '−1')])
    up = m > ms; dn = m < -ms; mid = (~up) & (~dn)
    P.curve(h[up], m[up], color=BLUE, w=2.4); P.curve(h[dn], m[dn], color=BLUE, w=2.4)
    P.curve(h[mid], m[mid], color=DIM, w=1.4, dash='4 4')
    m_lo = -ms; m_after = [x for x in m if x > 0.5 and abs((T * math.atanh(x) - x) - hc) < 0.01][0]
    f.arrow(P.X(hc), P.Y(-ms), P.X(hc), P.Y(m_after) + 6, OCHRE, 1.6)
    f.arrow(P.X(-hc), P.Y(ms), P.X(-hc), P.Y(-m_after) - 6, OCHRE, 1.6)
    f.text(P.X(0.06), P.Y(0.5), 'нестійка гілка', 11, DIM, 'start')
    f.text(P.X(hc) + 6, P.Y(0.1), 'стрибок', 11, '#8a5512')
    return f.svg('Петля гістерезису намагніченості в середньому полі'), \
        'Середнє поле, T = 0.6 T_c. Намагніченість тримається на «своїй» гілці, доки поле не досягне спінодалі ±h_c, і лише тоді перескакує. Без флуктуацій петля не звужується.'


def fig_critical_nucleus():
    B = 3.0; n = np.linspace(0, 30, 300); G = -n + B * n ** (2 / 3)
    ns = (2 * B / 3) ** 3; Gs = -ns + B * ns ** (2 / 3)
    f = Fig(600, 290); P = Plot(f, 80, 30, 430, 210, (0, 30), (-4.2, 5.4))
    P.axes('n', 'ΔG(n)', [(ns, 'n*')], [(Gs, 'ΔG*')])
    f.line(P.X(0), P.Y(0), P.X(30), P.Y(0), LINE, 1)
    P.curve(n, B * n ** (2 / 3), color=DIM, w=1.2, dash='4 4'); P.curve(n, -n, color=DIM, w=1.2, dash='4 4')
    P.curve(n, G, color=INK, w=2.4)
    f.line(P.X(ns), P.Y(Gs), P.X(ns), P.Y(-4.2), BLUE, 1, '2 3'); f.line(P.X(0), P.Y(Gs), P.X(ns), P.Y(Gs), BLUE, 1, '2 3')
    f.circle(P.X(ns), P.Y(Gs), 4.4, BLUE)
    f.arrow(P.X(ns) - 10, P.Y(Gs) + 14, P.X(4.6), P.Y(2.3), OCHRE, 1.5)
    f.arrow(P.X(ns) + 10, P.Y(Gs) + 14, P.X(13.5), P.Y(2.3), GREEN, 1.5)
    f.text(P.X(3.2), P.Y(1.4), 'менші розчиняються', 11, '#8a5512', 'start')
    f.text(P.X(12.5), P.Y(1.4), 'більші ростуть', 11, GREEN, 'start')
    f.text(P.X(4.2), P.Y(-3.8), 'об\'єм: −Δμ·n', 11, DIM)
    return f.svg('Енергія зародка залежно від його розміру'), \
        'ΔG(n) = −Δμ·n + B·n^{2/3}: виграш об\'єму проти програшу поверхні. Максимум у критичному розмірі n*; його висота ΔG* — бар\'єр зародження.'


def fig_kjma():
    f = Fig(600, 280); P = Plot(f, 70, 30, 440, 200, (0, 2.6), (0, 1.12))
    P.axes('t', 'X', [(1, '1')], [(1, '1'), (0.5, '0.5')])
    f.line(P.X(0), P.Y(1), P.X(2.6), P.Y(1), LINE, 1, '3 3')
    t = np.linspace(0, 2.6, 300)
    for nn, col in ((2, DIM), (3, BLUE), (4, INK)):
        P.curve(t, 1 - np.exp(-t ** nn), color=col, w=2.2 if col == BLUE else 1.7)

    te = t[t ** 3 < 1.1]; P.curve(te, te ** 3, color=BLUE, w=1.3, dash='4 4')
    f.text(P.X(te[-1]) - 6, P.Y(1.06), 'X_{ext} = t^3', 11, BLUE, 'end')
    legend(f, 420, 150, [(DIM, None, 'n = 2'), (BLUE, None, 'n = 3'), (INK, None, 'n = 4')])
    return f.svg('Кінетика перетворення Колмогорова–Аврамі'), \
        'X(t) = 1 − exp(−tⁿ) для кількох показників Аврамі (час у одиницях характерного). Пунктир — розширений об\'єм без урахування зіткнень, який необмежено росте; справжня частка насичується до 1.'


def cube(f, ox, oy, s, atoms):
    """Косокутна проєкція куба; atoms — список (x,y,z, колір)."""
    kx, ky = 0.42 * s, -0.3 * s
    P = lambda x, y, z: (ox + x * s + z * kx, oy - y * s + z * ky)
    E = [((0,0,0),(1,0,0)),((0,0,0),(0,1,0)),((0,0,0),(0,0,1)),((1,0,0),(1,1,0)),((1,0,0),(1,0,1)),((0,1,0),(1,1,0)),
         ((0,1,0),(0,1,1)),((0,0,1),(1,0,1)),((0,0,1),(0,1,1)),((1,1,0),(1,1,1)),((1,0,1),(1,1,1)),((0,1,1),(1,1,1))]
    for a, b in E:
        hid = (a == (0, 0, 1) and b in ((1, 0, 1), (0, 1, 1))) or (a == (0, 0, 0) and b == (0, 0, 1))
        p, q = P(*a), P(*b); f.line(p[0], p[1], q[0], q[1], DIM, 1, '3 3' if hid else None)
    for x, y, z, col, r in sorted(atoms, key=lambda a: -a[2]):
        p = P(x, y, z); f.circle(p[0], p[1], r, col, '#fff', 1.4)


def fig_superstructure():
    f = Fig(600, 260)
    corners = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
    cube(f, 70, 190, 130, [(x, y, z, BLUE, 9) for x, y, z in corners] + [(0.5, 0.5, 0.5, OCHRE, 11)])
    faces = [(0.5, 0.5, 0), (0.5, 0.5, 1), (0.5, 0, 0.5), (0.5, 1, 0.5), (0, 0.5, 0.5), (1, 0.5, 0.5)]
    cube(f, 345, 190, 130, [(x, y, z, OCHRE, 9) for x, y, z in corners] + [(x, y, z, BLUE, 9) for x, y, z in faces])
    f.text(150, 238, 'B2 (CuZn) — на основі ОЦК', 12, INK, 'middle', weight=500)
    f.text(425, 238, 'L1_2 (Cu_3Au) — на основі ГЦК', 12, INK, 'middle', weight=500)
    f.circle(272, 96, 6, BLUE); f.text(282, 100, 'атом A', 11, MUTE)
    f.circle(272, 118, 6, OCHRE); f.text(282, 122, 'атом B', 11, MUTE)
    return f.svg('Комірки надструктур B2 і L1₂'), \
        'У B2 вершини і центри кубів займають атоми різних сортів (дві підґратки ОЦК). У L1₂ атоми B (Au) — у вершинах, атоми A (Cu) — у центрах граней (одна з чотирьох підґраток ГЦК проти трьох).'


def fig_apb():
    f = Fig(600, 310); nx, ny, s = 16, 9, 30; ox, oy = 75, 20
    bx = lambda j: 7 + (1 if j in (2, 3, 4) else 0) + (-1 if j in (7, 8) else 0)   # межа зі сходинкою
    def sort_(i, j): return ((i + j) % 2) ^ (1 if i >= bx(j) else 0)
    for j in range(ny):
        for i in range(nx):
            if i + 1 < nx and sort_(i, j) == sort_(i + 1, j):
                f.line(ox + i * s, oy + j * s, ox + (i + 1) * s, oy + j * s, RED, 3.2)
            if j + 1 < ny and sort_(i, j) == sort_(i, j + 1):
                f.line(ox + i * s, oy + j * s, ox + i * s, oy + (j + 1) * s, RED, 3.2)
    for j in range(ny):
        for i in range(nx):
            f.circle(ox + i * s, oy + j * s, 9, BLUE if sort_(i, j) == 0 else OCHRE)
    yl = oy + (ny - 1) * s + 34
    f.text(ox + 3 * s, yl, 'домен 1', 12, INK, 'middle', weight=500)
    f.text(ox + 11.5 * s, yl, 'домен 2', 12, INK, 'middle', weight=500)
    f.line(ox + 5.6 * s, yl - 4, ox + 6.4 * s, yl - 4, RED, 3.2)
    f.text(ox + 6.6 * s, yl, 'однакові сусіди', 11, RED)
    return f.svg('Два антифазні домени надструктури B2 і межа між ними'), \
        'В обох доменах однаковий шаховий порядок, але підґратки помінялися місцями. На антифазній межі сусідами стають однакові атоми (червоні зв\'язки) — звідси енергія межі.'


def fig_triple():
    f = Fig(600, 260); cx, cy = 300, 135
    for k, ang in enumerate((90, 210, 330)):
        a = math.radians(ang); f.line(cx, cy, cx + 118 * math.cos(a), cy - 118 * math.sin(a), INK, 2.4)
    for ang in (150, 270, 30):
        a = math.radians(ang)
    labels = [(150, 'зерно 1'), (30, 'зерно 2'), (270, 'зерно 3')]
    for ang, s in labels:
        a = math.radians(ang); f.text(cx + 90 * math.cos(a), cy - 90 * math.sin(a) + 4, s, 12, MUTE, 'middle')
    for a0 in (90, 210, 330):
        a1, a2 = math.radians(a0 + 10), math.radians(a0 + 110); r = 28
        f.path('M%.1f %.1fA%d %d 0 0 0 %.1f %.1f' % (cx + r * math.cos(a1), cy - r * math.sin(a1), r, r, cx + r * math.cos(a2), cy - r * math.sin(a2)), BLUE, 1.4)
        am = math.radians(a0 + 60); f.text(cx + 44 * math.cos(am), cy - 44 * math.sin(am) + 4, '120°', 11, BLUE, 'middle')
    f.circle(cx, cy, 4.5, OCHRE)
    return f.svg('Потрійний стик трьох зерен'), \
        'Три межі однакової енергії сходяться під кутами 120° — так зрівноважуються їхні натяги.'


def fig_von_neumann():
    from scipy.spatial import Voronoi
    rng = np.random.default_rng(7)
    W, H = 560, 250
    pts = rng.uniform([0, 0], [W, H], (34, 2))
    for _ in range(3):  # трохи вирівнюємо (Ллойд), щоб зерна були схожі на справжні
        allp = np.vstack([pts + [dx, dy] for dx in (-W, 0, W) for dy in (-H, 0, H)])
        vor = Voronoi(allp); newp = []
        for i in range(len(pts)):
            reg = vor.regions[vor.point_region[i]]; poly = vor.vertices[reg]; newp.append(poly.mean(0))
        pts = np.mod(np.array(newp), [W, H])
    allp = np.vstack([pts + [dx, dy] for dx in (-W, 0, W) for dy in (-H, 0, H)])
    vor = Voronoi(allp)
    f = Fig(600, 300); ox, oy = 20, 14
    f.add('<defs><clipPath id="vnclip"><rect x="%d" y="%d" width="%d" height="%d" rx="10"/></clipPath></defs><g clip-path="url(#vnclip)">' % (ox, oy, W, H))
    cols = {True: '#f3e3cc', False: '#d9e7f7'}
    for i in range(len(allp)):
        reg = vor.regions[vor.point_region[i]]
        if -1 in reg or not reg: continue
        poly = vor.vertices[reg]
        if poly[:, 0].max() < -5 or poly[:, 0].min() > W + 5 or poly[:, 1].max() < -5 or poly[:, 1].min() > H + 5: continue
        n = len(reg)
        fill = '#ffffff' if n == 6 else (cols[True] if n < 6 else cols[False])
        d = 'M' + 'L'.join('%.1f %.1f' % (x + ox, y + oy) for x, y in poly) + 'Z'
        f.path(d, INK, 1.4, fill=fill)
        c = poly.mean(0)
        if 8 < c[0] < W - 8 and 10 < c[1] < H - 4:
            f.text(c[0] + ox, c[1] + oy + 4, str(n), 12, '#8a5512' if n < 6 else (BLUE if n > 6 else DIM), 'middle', weight=600 if n != 6 else None)
    f.add('</g>')
    f.add('<rect x="%d" y="%d" width="%d" height="%d" rx="10" fill="none" stroke="%s"/>' % (ox, oy, W, H, LINE))
    yy = oy + H + 22
    for k, (fill, s) in enumerate((('#f3e3cc', 'n < 6: зменшуються'), ('#ffffff', 'n = 6: площа стала'), ('#d9e7f7', 'n > 6: ростуть'))):
        x = 60 + k * 180
        f.add('<rect x="%d" y="%d" width="16" height="12" rx="3" fill="%s" stroke="%s"/>' % (x, yy - 10, fill, DIM))
        f.text(x + 22, yy, s, 12, INK)
    return f.svg('Двовимірна зеренна структура: зерна, пофарбовані за кількістю сторін'), \
        'Цифра в зерні — кількість його сторін n. За законом фон Неймана–Маллінза зерна з n < 6 зменшуються, з n > 6 ростуть, шестикутні не змінюють площі.'


def fig_arrhenius():
    f = Fig(600, 280); P = Plot(f, 80, 30, 420, 200, (0.6, 1.6), (-9, -1))
    P.axes('1/T', 'ln D', [], [])
    x = np.array([0.65, 1.55]); y = -1.5 - 6.0 * (x - 0.65) / 0.9
    P.curve(x, y, color=BLUE, w=2.2)
    rng = np.random.default_rng(3)
    for xi in np.linspace(0.72, 1.48, 7):
        yi = -1.5 - 6.0 * (xi - 0.65) / 0.9 + rng.normal(0, 0.18); f.circle(P.X(xi), P.Y(yi), 4.2, INK)
    xa, xb = 0.95, 1.3; ya = -1.5 - 6.0 * (xa - 0.65) / 0.9; yb = -1.5 - 6.0 * (xb - 0.65) / 0.9
    f.line(P.X(xa), P.Y(ya), P.X(xb), P.Y(ya), OCHRE, 1.4); f.line(P.X(xb), P.Y(ya), P.X(xb), P.Y(yb), OCHRE, 1.4)
    f.text(P.X(xb) + 8, (P.Y(ya) + P.Y(yb)) / 2 + 4, 'нахил = −Q/k_B', 12, '#8a5512')
    f.text(P.X(0.66), P.Y(-1.2), 'висока T', 11, DIM); f.text(P.X(1.55), P.Y(-8.6), 'низька T', 11, DIM, 'end')
    return f.svg('Графік Арреніуса: логарифм коефіцієнта дифузії від оберненої температури'), \
        'У координатах ln D — 1/T термоактивований процес дає пряму; її нахил дорівнює −Q/k_B, звідки знаходять енергію активації Q.'


def fig_kirkendall():
    f = Fig(600, 300)
    def bar(y, shift, title):
        x0, w, h = 70, 460, 46; mid = x0 + w / 2
        f.add('<defs><linearGradient id="kg%d" x1="0" x2="1"><stop offset="0" stop-color="#bcd6f2"/><stop offset="%.2f" stop-color="#bcd6f2"/>'
              '<stop offset="%.2f" stop-color="#f0d6ae"/><stop offset="1" stop-color="#f0d6ae"/></linearGradient></defs>'
              % (y, 0.5 if not shift else 0.36, 0.5 if not shift else 0.64))
        f.add('<rect x="%d" y="%d" width="%d" height="%d" rx="8" fill="url(#kg%d)" stroke="%s"/>' % (x0, y, w, h, y, LINE))
        f.text(x0 + 16, y + h / 2 + 5, 'A', 15, BLUE, weight=600); f.text(x0 + w - 16, y + h / 2 + 5, 'B', 15, '#8a5512', 'end', weight=600)
        mx = mid - shift
        for k in range(3):
            yy = y + 10 + k * 13; f.line(mx - 4, yy - 4, mx + 4, yy + 4, INK, 1.8); f.line(mx - 4, yy + 4, mx + 4, yy - 4, INK, 1.8)
        f.text(x0 - 10, y + h / 2 + 4, title, 12, MUTE, 'end')
        return mid, mx
    mid, _ = bar(34, 0, 'до')
    mid2, mx = bar(190, 46, 'після')
    f.line(mid, 80, mid, 190 + 46, DIM, 1, '3 3')
    f.arrow(mid, 250, mx + 3, 250, INK, 1.4); f.text((mid + mx) / 2, 268, 'зсув маркерів', 11, INK, 'middle')
    yA = 120
    f.arrow(mid - 70, yA, mid + 90, yA, BLUE, 2.2); f.text(mid + 96, yA + 4, 'J_A (швидкий)', 12, BLUE)
    f.arrow(mid + 30, yA + 22, mid - 30, yA + 22, OCHRE, 2.2); f.text(mid - 36, yA + 26, 'J_B (повільний)', 12, '#8a5512', 'end')
    f.arrow(mid + 40, yA + 44, mid - 40, yA + 44, DIM, 1.6); f.text(mid - 46, yA + 48, 'потік вакансій J_V', 11, MUTE, 'end')
    return f.svg('Ефект Кіркендала: зсув маркерів у дифузійній парі'), \
        'A дифундує в B швидше, ніж B в A, тому назустріч іде потік вакансій. Коли стоки їх поглинають, ґратка разом з маркерами (×) зсувається в бік швидшого компонента A.'


def fig_spinodal_vs_nucleation():
    f = Fig(600, 290)
    P = Plot(f, 60, 40, 220, 150, (0, 1), (0, 1)); Q = Plot(f, 340, 40, 220, 150, (0, 1), (0, 1))
    x = np.linspace(0, 1, 300)
    for R, t in ((P, 'спінодальний розпад'), (Q, 'зародкоутворення')):
        R.axes('x', 'c', [], [(0.5 if R is P else 0.25, 'c_0')])
        f.text(R.x0 + R.w / 2, R.y0 + R.h + 34, t, 12, INK, 'middle', weight=500)
    for amp, col, w in ((0.06, DIM, 1.3), (0.18, '#7aa7d8', 1.6), (0.36, BLUE, 2.2)):
        P.curve(x, 0.5 + amp * np.sin(2 * math.pi * 4 * x), color=col, w=w)
    for wd, col, w in ((0.05, DIM, 1.3), (0.09, '#7aa7d8', 1.6), (0.14, BLUE, 2.2)):
        y = 0.25 + 0.65 * (1 / (1 + np.exp(-(wd - np.abs(x - 0.5)) / 0.012)))
        Q.curve(x, y, color=col, w=w)
    f.line(Q.X(0), Q.Y(0.25), Q.X(1), Q.Y(0.25), LINE, 1, '2 3')
    return f.svg('Профілі складу при спінодальному розпаді і при зародкоутворенні'), \
        'Ліворуч: хвиля складу з малою амплітудою охоплює весь об\'єм і поступово наростає. Праворуч: зародок одразу має склад нової фази, а розчин навколо майже не змінюється; зародок росте вшир.'



# ------------------------------------------------------------------ кристалічні ґратки
LIGHT = '#8fb6e3'

def proj_cube(ox, oy, s):
    kx, ky = 0.42 * s, -0.3 * s
    return lambda x, y, z: (ox + x * s + z * kx, oy - y * s + z * ky)

def cube_frame(f, P):
    E = [((0,0,0),(1,0,0)),((0,0,0),(0,1,0)),((0,0,0),(0,0,1)),((1,0,0),(1,1,0)),((1,0,0),(1,0,1)),((0,1,0),(1,1,0)),
         ((0,1,0),(0,1,1)),((0,0,1),(1,0,1)),((0,0,1),(0,1,1)),((1,1,0),(1,1,1)),((1,0,1),(1,1,1)),((0,1,1),(1,1,1))]
    for a, b in E:
        hid = (a == (0, 0, 1) and b in ((1, 0, 1), (0, 1, 1))) or (a == (0, 0, 0) and b == (0, 0, 1))
        p, q = P(*a), P(*b); f.line(p[0], p[1], q[0], q[1], DIM, 1.1, '3 3' if hid else None)

def atoms3d(f, P, atoms):
    # дальші (більше z) малюємо першими; ближчі трохи більші
    for x, y, z, col, r in sorted(atoms, key=lambda a: -a[2]):
        p = P(x, y, z); f.circle(p[0], p[1], r * (1.06 - 0.12 * z), col, '#fff', 1.6)

def edge_label(f, P, a=(0, 0, 0), b=(1, 0, 0), txt='a', off=(0, 22)):
    p, q = P(*a), P(*b); f.text((p[0] + q[0]) / 2 + off[0], (p[1] + q[1]) / 2 + off[1], txt, 14, INK, 'middle', italic=True)

CORN = [(x, y, z) for x in (0, 1) for y in (0, 1) for z in (0, 1)]
FACES = [(0.5, 0.5, 0), (0.5, 0.5, 1), (0.5, 0, 0.5), (0.5, 1, 0.5), (0, 0.5, 0.5), (1, 0.5, 0.5)]

def info(f, x, y, rows):
    for k, (a, b) in enumerate(rows):
        f.text(x, y + 24 * k, a, 12, DIM)
        f.text(x + 140, y + 24 * k, b, 13, INK, weight=500)

def fig_sc():
    f = Fig(600, 300); P = proj_cube(80, 240, 170)
    cube_frame(f, P)
    o = P(1, 0, 0)
    for nb in ((0, 0, 0), (1, 1, 0), (1, 0, 1)):  # три сусіди вершини всередині комірки
        q = P(*nb); f.line(o[0], o[1], q[0], q[1], BLUE, 3, op='0.35')
    atoms3d(f, P, [(x, y, z, BLUE, 11) for x, y, z in CORN])
    edge_label(f, P)
    info(f, 350, 110, [('найближчі сусіди', 'z = 6'), ('відстань до них', 'a'), ('вузлів на комірку', '1'), ('заповнення', '52 %')])
    return f.svg('Елементарна комірка простої кубічної ґратки'), \
        'Вузли лише у вершинах куба. Найближчі сусіди йдуть уздовж ребер: шість на відстані a (у межах однієї комірки видно три з них).'

def fig_bcc():
    f = Fig(600, 300); P = proj_cube(80, 240, 170)
    cube_frame(f, P)
    c = P(0.5, 0.5, 0.5)
    for v in CORN:
        q = P(*v); f.line(c[0], c[1], q[0], q[1], OCHRE, 1.4, '4 3')
    atoms3d(f, P, [(x, y, z, BLUE, 11) for x, y, z in CORN] + [(0.5, 0.5, 0.5, OCHRE, 12)])
    edge_label(f, P)
    info(f, 350, 110, [('найближчі сусіди', 'z = 8'), ('відстань до них', 'a√3/2'), ('вузлів на комірку', '2'), ('заповнення', '68 %')])
    return f.svg('Елементарна комірка ОЦК-ґратки'), \
        'Центральний вузол (охристий) і його вісім найближчих сусідів у вершинах куба. Вершини й центри утворюють дві прості кубічні підґратки — на цьому ґрунтується надструктура B2.'

def fig_fcc():
    f = Fig(600, 300); P = proj_cube(80, 240, 170)
    cube_frame(f, P)
    tri = [P(1, 1, 0), P(1, 0, 1), P(0, 1, 1)]
    f.path('M%.1f %.1fL%.1f %.1fL%.1f %.1fZ' % (tri[0] + tri[1] + tri[2]), BLUE, 1.2, fill=BLUE, fop='0.13', op='0.6')
    plane = {(1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 0.5, 0.5), (0.5, 1, 0.5), (0.5, 0.5, 1)}
    at = [(x, y, z, BLUE if (x, y, z) in plane else LIGHT, 10) for x, y, z in CORN + FACES]
    atoms3d(f, P, at)
    edge_label(f, P)
    info(f, 350, 98, [('найближчі сусіди', 'z = 12'), ('відстань до них', 'a/√2'), ('вузлів на комірку', '4'), ('заповнення', '74 %'), ('укладання шарів', 'ABCABC…')])
    return f.svg('Елементарна комірка ГЦК-ґратки з виділеною площиною (111)'), \
        'Вузли у вершинах і центрах граней. Виділено площину (111): шість її вузлів утворюють фрагмент щільноупакованого шару з трикутним розміщенням атомів.'

def fig_hcp():
    f = Fig(600, 330); s = 98; ox, oy = 175, 262; cc = 1.633
    P = lambda x, y, z: (ox + x * s, oy - y * s + z * s * 0.28)
    hexv = [(math.cos(math.radians(60 * k + 12)), math.sin(math.radians(60 * k + 12))) for k in range(6)]
    for yl in (0, cc):
        for k in range(6):
            (x1, z1), (x2, z2) = hexv[k], hexv[(k + 1) % 6]
            back = z1 < -0.1 and z2 < -0.1 and yl == 0
            p, q = P(x1, yl, z1), P(x2, yl, z2); f.line(p[0], p[1], q[0], q[1], DIM, 1.1, '3 3' if back else None)
    for x, z in hexv:
        p, q = P(x, 0, z), P(x, cc, z); f.line(p[0], p[1], q[0], q[1], DIM, 1.1, '3 3' if z < -0.1 else None)
    # середній шар B: три центри трикутників
    mid = [(math.cos(math.radians(a + 12)) / math.sqrt(3), math.sin(math.radians(a + 12)) / math.sqrt(3)) for a in (30, 150, 270)]
    mp = [P(x, cc / 2, z) for x, z in mid]
    f.path('M%.1f %.1fL%.1f %.1fL%.1f %.1fZ' % (mp[0] + mp[1] + mp[2]), OCHRE, 1, fill=OCHRE, fop='0.12', op='0.5')
    at = []
    for yl in (0, cc):
        at += [(x, yl, z, BLUE) for x, z in hexv] + [(0, yl, 0, BLUE)]
    at += [(x, cc / 2, z, OCHRE) for x, z in mid]
    for x, y, z, col in sorted(at, key=lambda a: (a[2], -a[1])):
        p = P(x, y, z); f.circle(p[0], p[1], 10.5 * (1 + 0.06 * z), col, '#fff', 1.6)
    p, q = P(-1.0, 0, 0), P(-1.0, cc, 0)
    f.text(p[0] - 26, (p[1] + q[1]) / 2 + 4, 'c', 14, INK, italic=True)
    f.text(P(1.25, cc, 0)[0] + 6, P(0, cc, 0)[1] + 4, 'шар A', 12, BLUE, weight=500)
    f.text(P(1.25, cc / 2, 0)[0] + 6, P(0, cc / 2, 0)[1] + 4, 'шар B', 12, '#8a5512', weight=500)
    f.text(P(1.25, 0, 0)[0] + 6, P(0, 0, 0)[1] + 4, 'шар A', 12, BLUE, weight=500)
    info(f, 380, 120, [('найближчі сусіди', 'z = 12'), ('з них у шарі', '6 + 3 + 3'), ('c/a (ідеальне)', '≈ 1.633'), ('заповнення', '74 %'), ('укладання шарів', 'ABAB…')])
    return f.svg('Шестигранна призма ГЩП-ґратки з шарами A і B'), \
        'Шари A (сині) — у основах призми, шар B (охристий) — посередині, над «ямками» шару A. Наступний шар знову A, тому послідовність ABAB…; у ГЦК третій шар займав би інші ямки (C).'


FIGS = {
    'phase-diagram': fig_phase_diagram,
    'binodal': lambda: fig_two_panel('binodal'),
    'spinodal': lambda: fig_two_panel('spinodal'),
    'common-tangent': fig_common_tangent,
    'lever-rule': fig_lever,
    'metastable': fig_metastable,
    'order-parameter': fig_order_parameter,
    'second-order': lambda: landau_fig('second'),
    'first-order': lambda: landau_fig('first'),
    'hysteresis': fig_hysteresis,
    'critical-nucleus': fig_critical_nucleus,
    'kjma': fig_kjma,
    'superstructure': fig_superstructure,
    'apb': fig_apb,
    'triple-junction': fig_triple,
    'von-neumann': fig_von_neumann,
    'arrhenius': fig_arrhenius,
    'kirkendall': fig_kirkendall,
    'spinodal-decomposition': fig_spinodal_vs_nucleation,
    'sc': fig_sc,
    'bcc': fig_bcc,
    'fcc': fig_fcc,
    'hcp': fig_hcp,
}

if __name__ == '__main__':
    import sys
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from figs2 import FIGS2
    FIGS.update(FIGS2)
    root = sys.argv[1] if len(sys.argv) > 1 else '.'
    out = {}
    for k, fn in FIGS.items():
        svg, cap = fn(); out[k] = {'svg': svg, 'cap': cap}
    out['glauber'] = {'ref': 'kawasaki'}   # та сама схема «Глаубер проти Кавасакі»
    js = ('/* Схеми глосарію (SVG). Згенеровано tools/glossary/build_figs.py — не редагуйте вручну. */\n'
          'window.LAB_GLOSSARY_FIGS = ' + json.dumps(out, ensure_ascii=False) + ';\n')
    p = os.path.join(root, 'js', 'glossary-figs.js'); open(p, 'w', encoding='utf-8').write(js)
    print(p, len(out), 'схем,', len(js.encode()) // 1024, 'КБ')
