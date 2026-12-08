#!/usr/bin/env python3
"""
Step 27 demo: the Wigner flux form on extended phase space, its field lines,
and identity rules for signed worlds.

Companion to docs/analysis/flux_lines_and_identity.md (prefix FL).

Part A  (SymPy, exact)   the coordinate-free statements FL1-FL6: the flux
        form Omega = i_X vol_E and its closure; the classical case
        Omega = W (-d theta)^n / n!; the chord-mean current and its agreement
        with the Moyal series; the second-order (S) condition and
        theta(X) = W L; the fold normal form.
Part B  (numerical)      exact Schroedinger runs on three cases (harmonic cat,
        Poeschl-Teller well packet of step 24, Eckart summit packet of
        step 16): the negative mass M(t) of W, the birth and annihilation
        fluxes B(t), A(t) across the nodal set, the check dM/dt = B - A, and
        WPMW's gross event rate Gamma(t) at three reaches.
Part C  (numerical)      field lines of Omega traced in (t, x, p) through
        birth points of the well run; figure.
Part D  (SymPy, exact)   FL-SP1 (section 11): candidate momentum currents in
        two dimensions and the conditions that single out the chord mean;
        a polynomial ansatz solved under continuity and symmetry. The same
        checks in Sage are src/flux_lines_candidates.sage; the general
        statements are proved in lean/Wpmw/FluxLines.lean.

Run:
    WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_flux_lines.py
    (about five minutes; --parts A or --parts D to run the exact checks alone)
"""
from __future__ import annotations

import argparse
import csv
import time

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from wpmwlib.wpmw_utils import output_path, docs_path

HBAR = 1.0
MU = 1.0


def banner(title: str) -> None:
    print("\n" + "=" * 72 + f"\n{title}\n" + "=" * 72, flush=True)


def save_fig(fig, name: str) -> None:
    fig.savefig(output_path(name), dpi=150, bbox_inches="tight")
    dp = docs_path(name)
    if dp:
        fig.savefig(dp, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  figure: {name}")


def write_csv(name, header, rows):
    with open(output_path(name), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)
    print(f"  csv: {name}")


# ======================================================================
# Part A: exact statements (SymPy)
# ======================================================================
def part_a():
    import itertools
    import sympy as sp

    banner("Part A: coordinate-free statements, exact (SymPy)")

    # --- a minimal exterior algebra: forms as {sorted index tuple: coeff} --
    def wedge(a, b):
        out = {}
        for ia, ca in a.items():
            for ib, cb in b.items():
                if set(ia) & set(ib):
                    continue
                idx = ia + ib
                perm = sorted(range(len(idx)), key=lambda k: idx[k])
                sign = 1
                for i, j in itertools.combinations(range(len(perm)), 2):
                    if perm[i] > perm[j]:
                        sign = -sign
                key = tuple(sorted(idx))
                out[key] = out.get(key, 0) + sign * ca * cb
        return {k: v for k, v in out.items() if v != 0}

    def add(*fs):
        out = {}
        for f in fs:
            for k, v in f.items():
                out[k] = out.get(k, 0) + v
        return {k: sp.simplify(v) for k, v in out.items()
                if sp.simplify(v) != 0}

    def scale(c, f):
        return {k: c * v for k, v in f.items()}

    def d(f, coords):
        out = {}
        for idx, c in f.items():
            for i, x in enumerate(coords):
                if i in idx:
                    continue
                term = wedge({(i,): sp.diff(c, x)}, {idx: 1})
                for k, v in term.items():
                    out[k] = out.get(k, 0) + v
        return add(out)

    def interior(X, f):
        out = {}
        for idx, c in f.items():
            for pos, i in enumerate(idx):
                key = idx[:pos] + idx[pos + 1:]
                out[key] = out.get(key, 0) + (-1) ** pos * X[i] * c
        return add(out)

    def one(i):
        return {(i,): 1}

    for n in (1, 2):
        t = sp.Symbol("t")
        qs = sp.symbols(f"q1:{n + 1}")
        ps = sp.symbols(f"p1:{n + 1}")
        coords = (t,) + qs + ps                  # index 0 = t
        iq = list(range(1, n + 1))
        ip = list(range(n + 1, 2 * n + 1))

        # Liouville volume mu = omega^n / n!, omega = sum dq_i ^ dp_i
        omega = add(*[wedge(one(iq[i]), one(ip[i])) for i in range(n)])
        mu = {(): 1}
        for _ in range(n):
            mu = wedge(mu, omega)
        mu = scale(sp.Rational(1, sp.factorial(n)), mu)
        vol = wedge(one(0), mu)

        # FL1: Omega = i_X vol, d Omega = div_E(X) vol
        Wf = sp.Function("W")(*coords)
        Js = [sp.Function(f"J{k}")(*coords) for k in range(2 * n)]
        X = [Wf] + Js
        Om = interior(X, vol)
        dOm = d(Om, coords)
        div = sp.diff(Wf, t) + sum(sp.diff(Js[k], coords[k + 1])
                                  for k in range(2 * n))
        key = tuple(range(2 * n + 1))
        print(f"  n = {n}: d(i_X vol) - div_E(X) vol = "
              f"{sp.simplify(dOm.get(key, 0) - div * vol[key])}")
        ker = interior(X, Om)
        print(f"  n = {n}: i_X Omega = {ker if ker else 0}   (X spans the kernel)")

        # FL2: classical case, i_{X_H} vol = (-d theta)^n / n!
        H = sp.Function("H")(*coords)
        theta = add(*[{(iq[i],): ps[i]} for i in range(n)], {(0,): -H})
        mdth = scale(-1, d(theta, coords))
        pw = {(): 1}
        for _ in range(n):
            pw = wedge(pw, mdth)
        pw = scale(sp.Rational(1, sp.factorial(n)), pw)
        XH = [1] + [sp.diff(H, ps[i]) for i in range(n)] \
                 + [-sp.diff(H, qs[i]) for i in range(n)]
        diff = add(interior(XH, vol), scale(-1, pw))
        print(f"  n = {n}: i_(X_H) vol - (-d theta)^n/n! = {diff if diff else 0}")

        # Liouville: d(W (-d theta)^n/n!) = X_H(W) vol
        dl = d(scale(Wf, pw), coords)
        xw = sum(XH[k] * sp.diff(Wf, coords[k]) for k in range(2 * n + 1))
        print(f"  n = {n}: d(W (-d theta)^n/n!) - X_H(W) vol = "
              f"{sp.simplify(dl.get(key, 0) - xw * vol[key])}")

        # FL5: second-order condition dq_i(X) = (p_i/m) dt(X) gives
        #      theta(X) = W L for H = p^2/2m + V
        m = sp.Symbol("m", positive=True)
        V = sp.Function("V")(*qs)
        Hs = sum(pi ** 2 for pi in ps) / (2 * m) + V
        Ls = sum(pi ** 2 for pi in ps) / (2 * m) - V
        Jp = [sp.Function(f"Jp{k}")(*coords) for k in range(n)]
        Xs = [Wf] + [ps[i] * Wf / m for i in range(n)] + Jp
        th = {(iq[i],): ps[i] for i in range(n)}
        th[(0,)] = -Hs
        thX = sum(th[(i,)] * Xs[i] for i in [0] + iq)
        print(f"  n = {n}: theta(X_W) - W L = {sp.simplify(thX - Wf * Ls)}")

    # FL3: chord-mean current = Moyal series current, term by term
    Y, x = sp.symbols("Y x")
    cs = sp.symbols("c0:12")
    Vp = sum(c * x ** k for k, c in enumerate(cs))
    chord = -(Vp.subs(x, x + Y) - Vp.subs(x, x - Y)) / (2 * Y)
    chord = sp.expand(sp.simplify(chord))
    # Y^(2l) rho~  <->  (-hbar^2/4)^l d_P^(2l) W ; collect the operator
    hb = sp.Symbol("hbar", positive=True)
    D = sp.Symbol("D")                     # stands for d/dP acting on W
    op_chord = sum(chord.coeff(Y, 2 * l) * (-hb ** 2 / 4) ** l * D ** (2 * l)
                   for l in range(6))
    op_moyal = -sum((sp.I * hb / 2) ** (2 * l) / sp.factorial(2 * l + 1)
                    * D ** (2 * l) * sp.diff(Vp, x, 2 * l + 1)
                    for l in range(6))
    print("  chord-mean current - Moyal-series current (degree-11 V): "
          f"{sp.simplify(sp.expand(op_chord - op_moyal))}")
    print(f"  odd powers of Y in the chord mean: "
          f"{[chord.coeff(Y, 2 * l + 1) for l in range(5)]}")

    # Fourier rule used above: FT of Y^2 rho~ is (-hbar^2/4) W''
    P, a = sp.symbols("P a", positive=True)
    rt = sp.exp(-a * Y ** 2)
    ft = lambda f: sp.integrate(f * sp.exp(-2 * sp.I * P * Y / hb),
                                (Y, -sp.oo, sp.oo)) / (sp.pi * hb)
    lhs = sp.simplify(ft(Y ** 2 * rt))
    rhs = sp.simplify(-hb ** 2 / 4 * sp.diff(ft(rt), P, 2))
    print(f"  FT[Y^2 rho~] + (hbar^2/4) d_P^2 FT[rho~] = {sp.simplify(lhs - rhs)}")

    # continuity: -d_P J_P reproduces the potential part of the generator
    # (multipliers in Y-space: d_P <-> -2iY/hbar)
    Vq = sp.Function("V")
    dV = Vq(x + Y) - Vq(x - Y)
    jmult = -dV / (2 * Y)
    gen = -(-2 * sp.I * Y / hb) * jmult           # -d_P J_P
    print(f"  -d_P J_P - [-(i/hbar)(V(x+Y)-V(x-Y))] = "
          f"{sp.simplify(gen - (-sp.I / hb) * dV)}")

    # FL4: in n dimensions, straight momentum segments carry the chord-mean
    # current.  Multiplier of the segment current: -(1/4) int_{-1}^{1}
    # grad_Y R(sY) ds; of the chord-mean residual current:
    # -(1/2) int_{-1}^{1} [grad V(X + sY) - grad V(X)] ds.
    x1, x2, y1, y2, sv = sp.symbols("x1 x2 y1 y2 s")
    cc = sp.symbols("a0:15")
    mons = [x1 ** i * x2 ** j for i in range(5) for j in range(5 - i)]
    V2 = sum(c * mm for c, mm in zip(cc, mons))
    gV = [sp.diff(V2, v) for v in (x1, x2)]
    R2 = (V2.subs({x1: x1 + y1, x2: x2 + y2}, simultaneous=True)
          - V2.subs({x1: x1 - y1, x2: x2 - y2}, simultaneous=True)
          - 2 * (y1 * gV[0] + y2 * gV[1]))
    okk = []
    for k, yv in enumerate((y1, y2)):
        gR = sp.diff(R2, yv).subs({y1: sv * y1, y2: sv * y2}, simultaneous=True)
        seg = -sp.Rational(1, 4) * sp.integrate(sp.expand(gR), (sv, -1, 1))
        shifted = gV[k].subs({x1: x1 + sv * y1, x2: x2 + sv * y2},
                             simultaneous=True)
        cm = -sp.Rational(1, 2) * sp.integrate(sp.expand(shifted - gV[k]),
                                               (sv, -1, 1))
        okk.append(sp.expand(seg - cm))
    print(f"  n = 2, quartic V: segment current - chord-mean current = {okk}")

    # FL6: fold normal form.  Near a node W = alpha (p - p*) + beta (t - t*),
    # with J_p = J0 there: the line through (t*, p*) has t - t* = alpha J0 s^2/2
    s, al, be, J0 = sp.symbols("s alpha beta J0")
    tt = sp.Function("tt")(s)
    pp = J0 * s
    sol = sp.dsolve(sp.Eq(tt.diff(s), al * pp + be * tt), tt, ics={tt.subs(s, 0): 0})
    ser = sp.series(sol.rhs, s, 0, 3).removeO()
    print(f"  fold: t(s) - t* = {sp.simplify(ser)} + O(s^3)"
          "  (a minimum, i.e. a birth, iff alpha J0 > 0)")
    return True


# ======================================================================
# Part B: exact runs
# ======================================================================
def eckart(v0=1.0, a=1.0):
    return lambda r: v0 / np.cosh(r / a) ** 2


def well(v0=4.0, a=2.0):
    return lambda r: -v0 / np.cosh(r / a) ** 2


def harmonic(omega=1.0):
    return lambda r: 0.5 * omega ** 2 * r ** 2


class Run:
    """Split-step Schroedinger on a grid, with the Wigner function, the
    chord-mean momentum current and the nodal fluxes at each frame."""

    def __init__(self, V, psi0, x_half, n_x, n_y=None, absorb=4.0):
        self.V = V
        self.n = n_x
        self.x = -x_half + 2 * x_half * np.arange(n_x) / n_x
        self.dx = self.x[1] - self.x[0]
        self.k = 2 * np.pi * np.fft.fftfreq(n_x, d=self.dx)
        self.psi = psi0(self.x).astype(complex)
        self.psi /= np.sqrt(np.sum(np.abs(self.psi) ** 2) * self.dx)
        K = n_y or n_x
        self.K = K
        kk = np.fft.fftfreq(K, d=1.0 / K).astype(int)       # k in FFT order
        self.kk = kk
        self.y = kk * self.dx
        self.dp = np.pi * HBAR / (K * self.dx)
        self.p = np.fft.fftshift(np.fft.fftfreq(K, d=1.0 / K)) * self.dp
        xx, yy = self.x[:, None], self.y[None, :]
        dv = V(xx + yy) - V(xx - yy)
        dV0 = (V(self.x + 1e-5) - V(self.x - 1e-5)) / 2e-5
        with np.errstate(invalid="ignore", divide="ignore"):
            full = np.where(kk[None, :] == 0, dV0[:, None],
                            dv / (2 * np.where(yy == 0, 1, yy)))
        self.m_full = -full                      # chord-mean force
        self.m_cls = -np.broadcast_to(dV0[:, None], full.shape)
        self.m_res = self.m_full - self.m_cls    # quantum part, O(y^2)
        self.m_dp = -2j * self.y[None, :] / HBAR  # d/dp
        self.dV0 = dV0
        self.area = self.dx * self.dp
        # absorbing edges: the unbound part leaves instead of wrapping round
        if absorb > 0:
            edge = np.clip((np.abs(self.x) - (x_half - absorb)) / absorb, 0, 1)
            self.mask = np.cos(0.5 * np.pi * edge) ** 0.125
        else:
            self.mask = np.ones_like(self.x)

    def step(self, dt):
        self.psi *= np.exp(-0.5j * self.V(self.x) * dt / HBAR)
        self.psi = np.fft.ifft(np.exp(-0.5j * HBAR * self.k ** 2 * dt / MU)
                               * np.fft.fft(self.psi))
        self.psi *= np.exp(-0.5j * self.V(self.x) * dt / HBAR)
        self.psi *= self.mask

    def _rho(self):
        n, K = self.n, self.K
        pad = np.zeros(n + 2 * K, complex)
        pad[K:K + n] = self.psi
        j = np.arange(n)[:, None] + K
        return pad[j + self.kk[None, :]] * np.conj(pad[j - self.kk[None, :]])

    def _ft(self, f):
        g = np.fft.fft(f, axis=1) * self.dx / (np.pi * HBAR)
        return np.real(np.fft.fftshift(g, axes=1))

    def fields(self):
        r = self._rho()
        W = self._ft(r)
        Wp = self._ft(self.m_dp * r)
        Jres = self._ft(self.m_res * r)
        Jp = self._ft(self.m_full * r)
        return W, Wp, Jres, Jp


def nodal_fluxes(run, W, Wp, Jres):
    """B, A: line flux of births and annihilations across the nodal set,
    by line integrals along the contours W = 0.  At a node J_q = pW/m and the
    classical part -V'W of J_p both vanish, so J.n = J_p^Q d_pW / |grad W|."""
    import contourpy
    from scipy.interpolate import RegularGridInterpolator as RGI
    x, p = run.x, run.p
    Wx = np.gradient(W, run.dx, axis=0)
    gen = contourpy.contour_generator(p, x, W)       # z[x, p] -> (p, x)
    lines = gen.lines(0.0)
    if not lines:
        return 0.0, 0.0
    fJ = RGI((x, p), Jres, bounds_error=False, fill_value=0.0)
    fWp = RGI((x, p), Wp, bounds_error=False, fill_value=0.0)
    fWx = RGI((x, p), Wx, bounds_error=False, fill_value=0.0)
    B = A = 0.0
    for ln in lines:
        if len(ln) < 2:
            continue
        mid = 0.5 * (ln[1:] + ln[:-1])
        seg = np.hypot(np.diff(ln[:, 0]), np.diff(ln[:, 1]))
        pts = np.column_stack([mid[:, 1], mid[:, 0]])
        jn = fJ(pts) * fWp(pts) / np.maximum(np.hypot(fWp(pts), fWx(pts)), 1e-300)
        B += float(np.sum(np.clip(jn, 0, None) * seg))
        A += float(np.sum(np.clip(-jn, 0, None) * seg))
    return B, A


def gamma_table(V, x, reaches, n_y=512, dy=None):
    """WPMW's gross event rate per world, sum_q |K_q(x)|, for the compensated
    kernel with the raised-cosine horizon cos^2(pi y / 2 y_h) on |y| <= y_h
    (step 16's Horizon), channels at spacing dq.  Same construction:
    window first, then the discrete first moment removed."""
    out = {}
    for yh in reaches:
        dq = np.pi * HBAR / (2 * yh) / 4            # 4 channels per pi hbar/2y_h
        n_p = int(2 ** np.ceil(np.log2(4 * yh / (np.pi * HBAR / (2 * dq)) * 64)))
        n_p = max(n_p, 256)
        s = 2 * np.pi * np.fft.fftfreq(n_p, d=dq)
        y = HBAR * s / 2
        xi = np.round(np.fft.fftfreq(n_p, d=1.0) * n_p) * dq
        nyq = n_p // 2
        rr, yy = x[:, None], y[None, :]
        m_full = (1j / HBAR) * (V(rr + yy) - V(rr - yy))
        s_sym = np.broadcast_to(s, m_full.shape).copy()
        m_full[:, nyq] = 0.0
        s_sym[:, nyq] = 0.0
        w = np.where(np.abs(y) <= yh, np.cos(np.pi * y / (2 * yh)) ** 2, 0.0)
        m_full, s_sym = m_full * w, s_sym * w

        def fm(sym):
            return np.real((xi * np.fft.ifft(sym, axis=-1)).sum(axis=-1))

        dv_eff = fm(m_full) / fm(1j * s_sym)
        m_res = m_full - 1j * dv_eff[:, None] * s_sym
        kq = np.real(np.fft.ifft(m_res, axis=1))
        out[yh] = np.abs(kq).sum(axis=1)
    return out


def run_case(name, V, psi0, x_half, n_x, t_max, dt=0.005, every=10,
             reaches=(np.pi, 2 * np.pi, 4 * np.pi), store=False, p_crop=4.0,
             x_crop=8.0, t_store=12.0, absorb=4.0, pad=4):
    run = Run(V, psi0, x_half, n_x, n_y=pad * n_x, absorb=absorb)
    gam = gamma_table(V, run.x, reaches)
    rows, frames = [], []
    nsteps = int(round(t_max / dt))
    pc = np.where(np.abs(run.p) <= p_crop)[0][::2]
    xc = np.abs(run.x) <= x_crop
    for it in range(nsteps + 1):
        if it % every == 0:
            t = it * dt
            W, Wp, Jres, Jp = run.fields()
            M = float(np.sum(np.clip(-W, 0, None)) * run.area)
            norm = float(np.sum(W) * run.area)
            B, A = nodal_fluxes(run, W, Wp, Jres)
            absW = np.abs(W).sum(axis=1) * run.area
            G = [float(np.sum(absW * gam[yh])) for yh in reaches]
            rows.append([t, norm, M, B, A] + G)
            if store and t <= t_store + 1e-9:
                frames.append((W[xc][:, pc].astype(np.float32),
                               Jp[xc][:, pc].astype(np.float32)))
        if it < nsteps:
            run.step(dt)
    rows = np.array(rows)
    run.xc = run.x[xc]
    return run, rows, frames, run.p[pc]


def check_rates(rows, t_check):
    t, M, B, A = rows[:, 0], rows[:, 2], rows[:, 3], rows[:, 4]
    dM = np.gradient(M, t)
    sl = (t > t[1]) & (t < min(t_check, t[-2]))
    net = B - A
    scale = np.sqrt(np.mean(net[sl] ** 2))
    if scale == 0:
        return float("nan")
    return float(np.sqrt(np.mean((dM[sl] - net[sl]) ** 2)) / scale)


def part_b():
    banner("Part B: negative mass, nodal fluxes and WPMW's event rate (exact runs)")
    cases = []

    def gauss(x0, p0, sig):
        return lambda x: np.exp(-(x - x0) ** 2 / (4 * sig ** 2)
                                + 1j * p0 * x / HBAR)

    def cat(x0, sig):
        return lambda x: gauss(x0, 0, sig)(x) + gauss(-x0, 0, sig)(x)

    # name, V, psi0, x_half, n_x, t_max, store frames, absorbing width,
    # window for the check of dM/dt = B - A (before much reaches the edges)
    specs = [
        ("harmonic cat", harmonic(), cat(3.0, 0.6), 16.0, 256, 12.0, False,
         0.0, 12.0),
        ("PT well packet", well(), gauss(2.0, 0.0, 0.6), 32.0, 512, 24.0, True,
         4.0, 12.0),
        ("Eckart summit packet", eckart(), gauss(0.0, 1.0, 1.0), 32.0, 512, 8.0,
         False, 4.0, 8.0),
    ]
    reaches = (np.pi, 2 * np.pi, 4 * np.pi)
    out = {}
    for name, V, psi0, xh, nx, tm, store, absorb, tchk in specs:
        t0 = time.time()
        run, rows, frames, pcrop = run_case(name, V, psi0, xh, nx, tm,
                                            reaches=reaches, store=store,
                                            absorb=absorb)
        err = check_rates(rows, tchk)
        t = rows[:, 0]
        Bint = np.trapezoid(rows[:, 3], t)
        Aint = np.trapezoid(rows[:, 4], t)
        Gint = [np.trapezoid(rows[:, 5 + i], t) for i in range(len(reaches))]
        print(f"\n  {name}  (grid {nx} x {run.K}, dx = {run.dx:.4f}, "
              f"dp = {run.dp:.4f}; {time.time() - t0:.1f} s)")
        print(f"    norm at t = {t[-1]:g}: {rows[-1, 1]:.4f}"
              f"{'' if absorb else ' (no absorbing edge)'}")
        print(f"    negative mass M: t=0 {rows[0, 2]:.4f}, "
              f"max {rows[:, 2].max():.4f}, t={t[-1]:g} {rows[-1, 2]:.4f}")
        print(f"    integrated births B {Bint:.4f}, annihilations A {Aint:.4f}, "
              f"B - A {Bint - Aint:+.4f} vs M(T) - M(0) "
              f"{rows[-1, 2] - rows[0, 2]:+.4f}")
        if np.isfinite(err) and Bint > 1e-6:
            print(f"    rms |dM/dt - (B - A)| / rms (B - A), t < {tchk:g}: "
                  f"{err:.3f}")
        else:
            print(f"    max B, max A: {rows[:, 3].max():.1e}, "
                  f"{rows[:, 4].max():.1e}  (no folds)")
        for yh, g in zip(reaches, Gint):
            tail = (f"   (x{g / Bint:.3g} the births of the line rule)"
                    if Bint > 1e-6 else "")
            print(f"    WPMW events, reach {yh / np.pi:.0f} pi: {g:10.3f}{tail}")
        write_csv(f"flux_lines_{name.split()[0].lower()}.csv",
                  ["t", "norm", "M", "B", "A"] +
                  [f"Gamma_reach{yh / np.pi:.0f}pi" for yh in reaches], rows)
        out[name] = (run, rows, frames, pcrop)
    fig_rates(out, reaches)
    return out


def fig_rates(out, reaches):
    names = [n for n in out if n != "harmonic cat"]
    fig, ax = plt.subplots(2, len(names), figsize=(5.2 * len(names), 6.4),
                           sharex="col")
    for c, name in enumerate(names):
        rows = out[name][1]
        t = rows[:, 0]
        a = ax[0, c]
        a.plot(t, rows[:, 3], label="births B", color="#1f77b4")
        a.plot(t, rows[:, 4], label="annihilations A", color="#d62728")
        a.plot(t, rows[:, 3] - rows[:, 4], "k", lw=1, label="B − A")
        a.plot(t, np.gradient(rows[:, 2], t), color="0.5", ls=":", lw=1.5,
               label="dM/dt")
        a.set_title(name)
        a.set_ylabel("line flux per unit time")
        a.legend(fontsize=8)
        b = ax[1, c]
        b.plot(t, np.cumsum(rows[:, 3]) * (t[1] - t[0]), color="#1f77b4",
               label="line rule: cumulative births")
        for i, yh in enumerate(reaches):
            b.plot(t, np.cumsum(rows[:, 5 + i]) * (t[1] - t[0]), lw=1,
                   label=f"WPMW events, reach {yh / np.pi:.0f}π")
        b.plot(t, rows[:, 2], "k--", lw=1, label="negative mass M")
        b.set_yscale("log")
        b.set_ylim(1e-2, None)
        b.set_xlabel("t")
        b.legend(fontsize=7)
    fig.tight_layout()
    save_fig(fig, "flux_lines_rates.png")


# ======================================================================
# Part C: field lines
# ======================================================================
def part_c(case):
    from scipy.interpolate import RegularGridInterpolator as RGI
    banner("Part C: field lines of Omega through birth points (PT well)")
    run, rows, frames, pc = case
    t_frames = rows[:, 0]
    Wt = np.stack([f[0] for f in frames])           # (t, x, p)
    Jt = np.stack([f[1] for f in frames])
    t_frames = t_frames[:len(frames)]
    fW = RGI((t_frames, run.xc, pc), Wt, bounds_error=False, fill_value=0.0)
    fJ = RGI((t_frames, run.xc, pc), Jt, bounds_error=False, fill_value=0.0)
    # scales for a unit-speed parametrisation in (t, x, p)
    st, sx, sp_ = 1.0, 1.0, 1.0

    def field(z):
        w = fW(z[None])[0]
        jp = fJ(z[None])[0]
        v = np.array([w / st, z[2] * w / MU / sx, jp / sp_])
        nv = np.linalg.norm(v)
        return v / nv if nv > 0 else v

    def trace(z0, h=0.01, nmax=4000):
        out = [z0]
        for direction in (1.0, -1.0):
            z = z0.copy()
            seg = []
            for _ in range(nmax):
                k1 = field(z)
                k2 = field(z + 0.5 * h * direction * k1)
                k3 = field(z + 0.5 * h * direction * k2)
                k4 = field(z + h * direction * k3)
                z = z + h * direction * (k1 + 2 * k2 + 2 * k3 + k4) / 6
                if not (t_frames[0] <= z[0] <= t_frames[-1]) or \
                        np.linalg.norm(k1) == 0:
                    break
                seg.append(z.copy())
            out = (seg[::-1] + out) if direction < 0 else out + seg
        return np.array(out)

    # birth points: on W = 0 with J_p d_pW > 0, at a few times
    seeds = []
    for tf in (3.0, 6.0, 9.0):
        i = int(np.argmin(np.abs(t_frames - tf)))
        W, J = Wt[i], Jt[i]
        Wp = np.gradient(W, pc, axis=1)
        sgn = np.sign(W)
        cross = (sgn[:, :-1] * sgn[:, 1:] < 0)
        cand = np.argwhere(cross)
        if len(cand) == 0:
            continue
        val = np.array([J[a, b] * Wp[a, b] for a, b in cand])
        good = cand[val > 0]
        if len(good) == 0:
            continue
        mag = np.array([abs(J[a, b] * Wp[a, b]) for a, b in good])
        a, b = good[int(np.argmax(mag))]
        w0, w1 = W[a, b], W[a, b + 1]
        p0 = pc[b] - w0 * (pc[b + 1] - pc[b]) / (w1 - w0)
        seeds.append(np.array([t_frames[i], run.xc[a], p0]))
    lines = [trace(z) for z in seeds]
    Wpt = np.gradient(Wt, pc, axis=2)
    fWp = RGI((t_frames, run.xc, pc), Wpt, bounds_error=False, fill_value=0.0)
    wmax = float(np.abs(Wt).max())
    n_ok = n_all = 0
    for z, L in zip(seeds, lines):
        tl = L[:, 0]
        ext = np.where(np.diff(np.sign(np.diff(tl))) != 0)[0] + 1
        mins = [i for i in ext if tl[i] < tl[i - 1]]
        maxs = [i for i in ext if tl[i] > tl[i - 1]]
        wabs = [abs(fW(L[i][None])[0]) / wmax for i in ext]
        sg = [np.sign(fJ(L[i][None])[0] * fWp(L[i][None])[0]) for i in ext]
        ok = sum(1 for i, g in zip(ext, sg)
                 if (g > 0) == (i in mins))
        n_ok += ok
        n_all += len(ext)
        print(f"  seed t={z[0]:.2f} x={z[1]:+.3f} p={z[2]:+.3f}: "
              f"t from {tl.min():.2f} to {tl.max():.2f}; {len(mins)} births "
              f"(t minima), {len(maxs)} annihilations (t maxima); "
              f"max |W|/max|W| at turns {max(wabs) if wabs else 0:.1e}")
    print(f"  turns where sign(J_p d_pW) matches birth/annihilation: "
          f"{n_ok} of {n_all}")
    fig_portrait(run, Wt, t_frames, pc, lines, seeds)

    # lines from the initial packet (W(0) > 0): its centre and points one width out,
    # and how all of them cross one slice
    seeds0 = [np.array([0.0, x, p]) for x, p in
              [(2.0, 0.0), (1.4, 0.0), (2.6, 0.0), (2.0, 0.83), (2.0, -0.83),
               (1.4, 0.83), (2.6, -0.83)]]
    lines0 = [trace(z, nmax=40000) for z in seeds0]
    named = [("2b", lines[1])] + [(f"0.{k}", L) for k, L in enumerate(lines0)]
    print("  signed crossings of the slices t = 3, 6, 9, 11.5 by each line:")
    for name, L in named:
        tl = L[:, 0]
        ext = np.where(np.diff(np.sign(np.diff(tl))) != 0)[0] + 1
        nb = sum(1 for k in ext if tl[k] < tl[k - 1])
        cnt = []
        for ts in (3.0, 6.0, 9.0, 11.5):
            sg = np.sign(tl - ts)
            idx = np.where(sg[:-1] * sg[1:] < 0)[0]
            cnt.append(int(sum(np.sign(tl[j + 1] - tl[j]) for j in idx)))
        label = "the line of fig. 2b" if name == "2b" else f"from t = 0, line {name}"
        print(f"    {label:24s} t in [{tl.min():5.2f}, {tl.max():5.2f}], births {nb}, "
              f"annihilations {len(ext) - nb}, net {cnt}")
    fig_slice(run, Wt, t_frames, pc, named, seeds[1], fW, ts=9.0)
    return lines


def fig_slice(run, Wt, t_frames, pc, named, seed, fW, ts=9.0):
    """Left: the line of fig. 2b and lines from t = 0 in (t, p), with the slice
    t = ts; right: W(ts) with the numbered crossings of that slice."""
    cross = []
    for name, L in named:
        tl = L[:, 0]
        sg = np.sign(tl - ts)
        for j in np.where(sg[:-1] * sg[1:] < 0)[0]:
            f = (ts - tl[j]) / (tl[j + 1] - tl[j])
            z = L[j] + f * (L[j + 1] - L[j])
            cross.append((z[2], z[1], tl[j + 1] > tl[j], name))
    cross.sort(key=lambda c: -c[0])                  # numbered from the top in p
    print(f"  crossings of the slice t = {ts:g}, numbered from the top in p:")
    for n, (p, x, fwd, name) in enumerate(cross, 1):
        print(f"    {n}: line {name:4s} x = {x:+.3f}, p = {p:+.3f}, "
              f"{'forward (+)' if fwd else 'backward (-)'}, "
              f"W there = {fW(np.array([[ts, x, p]]))[0]:+.4f}")
    fig, ax = plt.subplots(1, 2, figsize=(13, 5.2))
    for name, L in named:
        tl = L[:, 0]
        w = np.sign(np.gradient(tl))
        lw = 1.6 if name == "2b" else 0.9
        for sgn, col in ((1, "#b2182b"), (-1, "#2166ac")):
            ax[0].plot(tl, np.ma.masked_where(w != sgn, L[:, 2]), color=col, lw=lw)
        ext = np.where(np.diff(np.sign(np.diff(tl))) != 0)[0] + 1
        for k in ext:
            birth = tl[k] < tl[k - 1]
            ax[0].plot(tl[k], L[k, 2], "^" if birth else "v",
                       ms=6 if name == "2b" else 4, color="k" if birth else "0.5")
    ax[0].plot(seed[0], seed[2], "ko", ms=4)
    ax[0].annotate("2b seed", (seed[0], seed[2]), xytext=(seed[0] - 1.3, seed[2] + 1.7),
                   fontsize=8, arrowprops=dict(arrowstyle="-", lw=0.6, color="0.3"),
                   bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none"))
    ax[0].axvline(ts, color="0.3", lw=0.8, ls="--")
    ylab = [c[0] for c in cross]
    for k in range(1, len(ylab)):
        ylab[k] = min(ylab[k], ylab[k - 1] - 0.3)
    shift = np.mean([c[0] for c in cross]) - np.mean(ylab)
    for n, ((p, x, fwd, name), yl) in enumerate(zip(cross, ylab), 1):
        col = "#b2182b" if fwd else "#2166ac"
        ax[0].plot(ts, p, "o" if fwd else "s", ms=6 if name == "2b" else 4, mfc=col,
                   mec="k" if name == "2b" else col, zorder=5)
        ax[0].annotate(str(n), (ts, p), xytext=(ts + 0.55, yl + shift), textcoords="data",
                       fontsize=9, fontweight="bold", va="center", ha="left", color=col,
                       arrowprops=dict(arrowstyle="-", lw=0.6, color="0.3"),
                       bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="0.6", lw=0.5),
                       zorder=6)
    ax[0].set_xlabel("t")
    ax[0].set_ylabel("p")
    ax[0].set_xlim(0, t_frames[-1])
    ax[0].set_title("Field lines of Ω: the line of figure 2b (thick) and seven lines from the\n"
                    "initial packet at t = 0; red forward (W > 0), blue backward (W < 0);\n"
                    f"▲ birth, ▼ annihilation; dashed: the slice t = {ts:g}", fontsize=9)
    i = int(np.argmin(np.abs(t_frames - ts)))
    W = Wt[i]
    vm = np.abs(W).max()
    ax[1].pcolormesh(run.xc, pc, W.T, cmap="RdBu_r", vmin=-vm, vmax=vm, shading="auto")
    for n, (p, x, fwd, name) in enumerate(cross, 1):
        col = "#b2182b" if fwd else "#2166ac"
        ax[1].plot(x, p, "o" if fwd else "s", ms=6 if name == "2b" else 4, mfc=col,
                   mec="k" if name == "2b" else "none")
        ax[1].annotate(str(n), (x, p), xytext=(5, 4), textcoords="offset points",
                       fontsize=9, fontweight="bold", color="k",
                       bbox=dict(boxstyle="round,pad=0.1", fc="white", ec="none", alpha=0.7))
    ax[1].set_xlim(-6, 6)
    ax[1].set_xlabel("x")
    ax[1].set_ylabel("p")
    ax[1].set_title(f"W at t = {ts:g} and where these lines cross that slice:\n"
                    "red forward (+), blue backward (−); outlined: the 2b line", fontsize=9)
    fig.tight_layout()
    save_fig(fig, "flux_lines_slice.png")


def fig_portrait(run, Wt, t_frames, pc, lines, seeds):
    fig = plt.figure(figsize=(12, 4.8))
    a = fig.add_subplot(1, 2, 1)
    i = int(np.argmin(np.abs(t_frames - (seeds[1][0] if len(seeds) > 1
                                            else seeds[0][0]))))
    W = Wt[i]
    vm = np.abs(W).max()
    a.pcolormesh(run.xc, pc, W.T, cmap="RdBu_r", vmin=-vm, vmax=vm,
                 shading="auto")
    from scipy.ndimage import maximum_filter
    live = maximum_filter(np.abs(W), size=9) > 1e-3 * vm   # hide noise nodes
    a.contour(run.xc, pc, np.where(live, W, np.nan).T, levels=[0.0],
              colors="k", linewidths=0.5)
    a.set_xlim(-6, 6)
    a.set_xlabel("x")
    a.set_ylabel("p")
    a.set_title(f"W at t = {t_frames[i]:.2f}; W = 0 in black")
    b = fig.add_subplot(1, 2, 2)
    for L in lines[1:2]:
        w = np.sign(np.gradient(L[:, 0]))
        for sgn, col in ((1, "#b2182b"), (-1, "#2166ac")):
            m = np.ma.masked_where(w != sgn, L[:, 2])
            b.plot(L[:, 0], m, color=col, lw=1.2)
    for L in lines[1:2]:
        tl = L[:, 0]
        ext = np.where(np.diff(np.sign(np.diff(tl))) != 0)[0] + 1
        for i in ext:
            birth = tl[i] < tl[i - 1]
            b.plot(tl[i], L[i, 2], "^" if birth else "v", ms=6,
                   color="k" if birth else "0.5")
    z = seeds[1]
    b.plot(z[0], z[2], "ko", ms=3)
    a.plot(z[1], z[2], "ko", ms=4)
    b.set_xlabel("t")
    b.set_ylabel("p")
    b.set_title("one field line of Ω in (t, p): red forward (W > 0), blue "
                "backward (W < 0);\n▲ birth (t minimum), ▼ annihilation "
                "(t maximum)", fontsize=9)
    fig.tight_layout()
    save_fig(fig, "flux_lines_portrait.png")


# ======================================================================
# Part D: FL-SP1, candidate currents in two dimensions (SymPy, exact)
# ======================================================================
def part_d():
    import random
    import sympy as sp

    banner("Part D: FL-SP1, which conditions single out the chord mean (SymPy)")
    y1, y2, s = sp.symbols("y1 y2 s")
    u1, u2 = sp.symbols("u1 u2")
    Y = sp.Matrix([y1, y2])
    random.seed(1)

    def at(f, pt):
        return f.subs({u1: pt[0], u2: pt[1]}, simultaneous=True)

    def setup(deg):
        V = sum(sp.Rational(random.randint(-9, 9), random.randint(1, 5)) * u1 ** i * u2 ** j
                for i in range(deg + 1) for j in range(deg + 1 - i))
        X = (sp.Rational(3, 7), sp.Rational(-2, 5))
        g = sp.Matrix([sp.diff(V, u1), sp.diff(V, u2)])
        dV = sp.expand(at(V, (X[0] + y1, X[1] + y2)) - at(V, (X[0] - y1, X[1] - y2)))
        gX = at(g, X)
        chord = -sp.Rational(1, 2) * sp.Matrix(
            [sp.integrate(sp.expand(at(g[k], (X[0] + s * y1, X[1] + s * y2))), (s, -1, 1))
             for k in range(2)])
        R = dV - 2 * (Y.T * gX)[0]
        seg = -gX - sp.Rational(1, 4) * sp.Matrix(
            [sp.integrate(sp.expand(sp.diff(R, v).subs({y1: s * y1, y2: s * y2},
                                                         simultaneous=True)), (s, -1, 1))
             for v in (y1, y2)])
        radial = -sp.Rational(1, 2) * dV * Y / (y1 ** 2 + y2 ** 2)
        trap = -sp.Rational(1, 2) * (at(g, (X[0] + y1, X[1] + y2)) + at(g, (X[0] - y1, X[1] - y2)))
        T3 = lambda a, b, c: sum(at(sp.diff(V, (u1, u2)[i], (u1, u2)[j], (u1, u2)[k]), X)
                                 * a[i] * b[j] * c[k]
                                 for i in range(2) for j in range(2) for k in range(2))
        TY = sp.Matrix([T3((1, 0), Y, Y), T3((0, 1), Y, Y)])
        tangent = chord + (y1 ** 2 + y2 ** 2) * TY - T3(Y, Y, Y) * Y
        return dict(chord=chord, segment=seg, radial=radial, trapezoid=trap,
                    tangential=tangent), dV, gX

    def conds(m, dV, gX, chord):
        poly = all(sp.simplify(e).is_polynomial(y1, y2) for e in m)
        return {
            "continuity": sp.simplify((Y.T * m)[0] + dV / 2) == 0,
            "smooth, m(0) = -grad V": poly and all(
                sp.simplify(m[k].subs({y1: 0, y2: 0}) + gX[k]) == 0 for k in range(2)),
            "symmetric": sp.simplify(sp.diff(m[1], y1) - sp.diff(m[0], y2)) == 0,
            "P-curl-free": sp.simplify(y1 * m[1] - y2 * m[0]) == 0,
            "= chord mean": all(sp.simplify(m[k] - chord[k]) == 0 for k in range(2)),
        }

    for deg in (3, 4):
        cands, dV, gX = setup(deg)
        print(f"  generic V of degree {deg}:")
        names = list(conds(cands["chord"], dV, gX, cands["chord"]))
        print("    " + f"{'candidate':12s}" + "".join(f"{n:>24s}" for n in names))
        for name, m in cands.items():
            c = conds(m, dV, gX, cands["chord"])
            print("    " + f"{name:12s}" + "".join(f"{str(v):>24s}" for v in c.values()))

    print("  polynomial ansatz m_i = sum a Y^alpha, |alpha| < deg (generic V):")
    for deg in (3, 4, 5):
        cands, dV, gX = setup(deg)
        mons = [y1 ** i * y2 ** (d - i) for d in range(deg) for i in range(d + 1)]
        A = [[sp.Symbol(f"a{k}_{n}") for n in range(len(mons))] for k in range(2)]
        m = sp.Matrix([sum(a * mm for a, mm in zip(A[k], mons)) for k in range(2)])
        unknowns = A[0] + A[1]
        coeffs = lambda e: sp.Poly(sp.expand(e), y1, y2).coeffs()
        E1 = coeffs((Y.T * m)[0] + dV / 2)
        E3 = coeffs(sp.diff(m[1], y1) - sp.diff(m[0], y2))
        E4 = [A[k][n] for k in range(2) for n, mm in enumerate(mons)
              if sp.Poly(mm, y1, y2).total_degree() % 2 == 1]
        for label, E in (("continuity", E1), ("continuity, even", E1 + E4),
                         ("continuity, symmetric", E1 + E3)):
            M, _ = sp.linear_eq_to_matrix(E, unknowns)
            print(f"    deg {deg}: {label:22s} free parameters {len(unknowns) - M.rank()}")
        sol = sp.solve(E1 + E3, unknowns, dict=True)[0]
        diff = [sp.simplify(m.subs(sol)[k] - cands["chord"][k]) for k in range(2)]
        print(f"    deg {deg}: continuity + symmetry solution - chord mean = {diff}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default="ABCD")
    args = ap.parse_args()
    if "A" in args.parts:
        part_a()
    if "B" in args.parts or "C" in args.parts:
        out = part_b()
        if "C" in args.parts:
            part_c(out["PT well packet"])
    if "D" in args.parts:
        part_d()


if __name__ == "__main__":
    main()
