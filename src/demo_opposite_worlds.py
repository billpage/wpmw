#!/usr/bin/env python3
r"""
Worlds with clocks: parity as a relation between opposite worlds.

Companion to step 32, docs/analysis/opposite_worlds.md (labels OW1 to OW11). hbar = m = 1.
The engine is wpmwlib/opposite_worlds.py. It never solves Schroedinger's equation; the exact
solutions used for comparison come from other code (demo_signs_as_parities.py, study_double_well.py).

Parts
  A  (exact, SymPy)  the system and its partner; the split into Newton, clock and exchange; a cosine
     potential; equation (21) of Rios and Ozorio de Almeida; the rate of parity; no flow carries it.
  B  Royer's parity from opposite worlds: two worlds, a pure state, a mixed state; the rate along a path.
  C  no exchange: the zero-gap state in free flight, and a harmonic well.
  D  step 30's barrier and anharmonic well.
  E  a double well over two tunnelling periods, with controls, by partner and by reach of the exchange.
  F  (sampling)  single worlds, by pushes and by jumps.
  G  (seeds)  whole numbers of worlds only: by number, step and lattice.
  H  two particles that become entangled (uses a GPU if there is one).
  I  figures.

Run:  WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_opposite_worlds.py --parts ABC
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import os
import time
import warnings

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import study_double_well as dw
from demo_signs_as_parities import (BAR, GRID, INK, MUTED, NO, WELL, YES, banner, barrier_exact, save_fig,
                                    schroedinger, style)
from wpmwlib.wpmw_utils import output_path
from wpmwlib.opposite_worlds import Clocks, counts_only, follow

DW_V, DW_dV = dw.full, lambda x: dw.OM ** 2 * x + dw.dV(x)
DW_PSI = lambda x: np.exp(-(x - dw.X0) ** 2 / (4 * dw.S ** 2))
T8 = np.arange(15.0, 121.0, 15.0)
rms = lambda a, b: np.sqrt(((np.asarray(a) - np.asarray(b)) ** 2).mean())


# ---------------------------------------------------------------- Part A
def part_a():
    import sympy as sp
    banner("Part A: exact checks (SymPy)")
    q, p, h, m, ka = sp.symbols("q p hbar m kappa", real=True)
    k, v0 = sp.symbols("k V_0", real=True)
    I, F = sp.I, sp.Function("F")(q, p)
    qs, ps = lambda f: q * f + I * h * sp.diff(f, p), lambda f: -I * h * sp.diff(f, q)        # system
    qp, pp = lambda f: I * h * sp.diff(f, p), lambda f: p * f + I * h * sp.diff(f, q)         # partner
    com = lambda a, b: sp.simplify(sp.expand(a(b(F)) - b(a(F))) / F)
    print("  A1 [q^, p^] =", com(qs, ps), "; partner [s^, r^] =", com(qp, pp), "; system with partner:",
          [com(a, b) for a in (qs, ps) for b in (qp, pp)])
    c = sp.symbols("c0:7")
    V = lambda x: sum(c[j] * x ** j for j in range(7))

    def power_sum(coef, op, f):
        out, g = 0, f
        for j, cj in enumerate(coef):
            out, g = out + cj * g, op(g)
        return out
    G = ps(ps(F)) / (2 * m) + power_sum(c, qs, F) - pp(pp(F)) / (2 * m) - ka / 2 * qp(qp(F))
    taylor = [sp.diff(V(q), q, j) / sp.factorial(j) if j >= 2 else 0 for j in range(7)]
    taylor[2] -= ka / 2
    L = p ** 2 / (2 * m) - V(q)
    split = I * h * (-(p / m) * sp.diff(F, q) + sp.diff(V(q), q) * sp.diff(F, p)) - L * F + power_sum(taylor, qp, F)
    print("  A2 H(system) - K(partner) against Newton, clock and exchange, V of degree 6:", sp.expand(G - split))
    # a cosine: V(q + i hbar d_p) moves p by one full quantum hbar k; checked on e^{i a p} b(q)
    a, b = sp.symbols("a", real=True), sp.Function("b")(q)
    wave = sp.exp(I * a * p) * b                                      # i hbar d_p has the value -hbar a on it
    lhs = v0 * sp.cos(k * (q - h * a)) * wave
    rhs = v0 / 2 * (sp.exp(I * k * q) * wave.subs(p, p - h * k) + sp.exp(-I * k * q) * wave.subs(p, p + h * k))
    print("  A3 V = V0 cos kq joins a world at p to those at p - hbar k and p + hbar k, same q:",
          sp.simplify((lhs - rhs).rewrite(sp.exp) / wave))
    rp, rm, al, be, t = sp.symbols("r_p r_m alpha beta t", positive=True)
    clock = lambda r: t * (r ** 2 * r ** 2 / 2 - r ** 4 / 4)          # int (p dq - q dp)/2 - H dt on a circle
    ang = (rp ** 2 - rm ** 2) * t - (al + be)
    triangle = rp * rm * (sp.sin(ang) - sp.sin(-(al + be))) / 2
    e21 = t * (rp ** 4 - rm ** 4) / 4 + rp * rm * sp.sin(t * (rp ** 2 - rm ** 2) / 2) * sp.cos(t * (rp ** 2 - rm ** 2) / 2 - al - be)
    print("  A4 Rios and Ozorio (21) against two clocks and a triangle, H = (q^2 + p^2)^2/4:",
          sp.simplify(sp.expand((clock(rp) - clock(rm) + triangle - e21).rewrite(sp.exp))))
    X, P, Y, P0 = sp.symbols("X P Y P_0", real=True)
    rem = sp.expand((V(X + Y) - V(X - Y)) / 2 - sp.diff(V(X), X) * Y)
    W = sp.exp(2 * I * P * Y / h)                                     # what multiplies e^{2iPY/hbar} in W
    moyal = sum((-1) ** j * (h / 2) ** (2 * j) / sp.factorial(2 * j + 1) * sp.diff(V(X), X, 2 * j + 1)
                * sp.diff(W, P, 2 * j + 1) for j in (1, 2))
    print("  A5 quantum term of the QLE against (2i/hbar) R(Y), degree 6:", sp.simplify(sp.expand(moyal / W - 2 * I / h * rem)))
    test = (P - P0) ** 3
    q3 = -(h / 2) ** 2 / 6 * sp.diff(V(X), X, 3) * sp.diff(test, P, 3)
    print("  A6 on (P - P0)^3, at P = P0: any first-order operator gives 0, the QLE gives",
          sp.factor(q3.subs(P, P0)))


# ---------------------------------------------------------------- Part B
def royer(psi, x, X, P):
    """<Pi> straight from the wave function on a grid: Royer's half turn, by Fourier interpolation."""
    n, dx = len(x), x[1] - x[0]
    k = 2 * np.pi * np.fft.fftfreq(n, dx)
    c = np.fft.fft(psi) / n
    turned = np.exp(1j * np.outer(2 * X - x - x[0], k)) @ c * (abs(2 * X - x) < -x[0])
    return (np.conj(psi) * np.exp(2j * P * (x - X)) * turned).sum().real / (abs(psi) ** 2).sum()


POINTS = ((0.0, 0.0), (0.0, 0.4), (0.0, 0.8), (-1.35, 0.0), (1.35, 0.4), (0.6, 0.4))


def part_b():
    banner("Part B: Royer's parity from opposite worlds")
    free = lambda x: 0.0 * x
    print("  B1 two equal groups of worlds at -d and +d (d = 3), nothing between; clocks apart by phi:")
    S = Clocks(free, free, kappa=1.0, dt=0.02)
    for phi in (0.0, np.pi / 3, np.pi / 2, np.pi):
        f = S.start(lambda x: np.exp(-(x - 3) ** 2 / 2) * np.exp(1j * phi) + np.exp(-(x + 3) ** 2 / 2))
        F = abs(S.to_p(f)) ** 2
        print(f"       phi {phi:.4f}: parity half way {S.parity(f, 0, 0):+.5f}, cos phi {np.cos(phi):+.5f}; "
              f"worlds within 1 of the middle {F[abs(S.q) < 1].sum() / F.sum():.4f}")
    S = Clocks(DW_V, DW_dV)
    f = S.run(S.start(DW_PSI), 15.0)
    x, ex = schroedinger(DW_V, DW_PSI, 10.0, 1024, (15.0,), dt=0.001)
    print("  B2 double well at t = 15, parity by the rule and opposite worlds | by Schroedinger and Royer:")
    for X, P in POINTS:
        print(f"       ({X:+.2f}, {P:.1f}): {S.parity(f, X, P):+.4f} | {royer(ex[15.0], x, X, P):+.4f}")
    other = lambda x: np.exp(-(x - 0.5) ** 2 / 2 + 1j * x)
    a, b = S.start(DW_PSI, 0), S.start(other, 2)
    f = S.run(np.sqrt(0.7) * a + np.sqrt(0.3) * b, 5.0)
    _, e1 = schroedinger(DW_V, DW_PSI, 10.0, 1024, (5.0,), dt=0.001)
    _, e2 = schroedinger(DW_V, other, 10.0, 1024, (5.0,), dt=0.001)
    print(f"  B3 a mixture 0.7/0.3 (two even partner states), t = 5; purity by the rule {S.purity(f):.4f}, exact "
          f"{0.49 + 0.09 + 0.42 * abs((np.conj(e1[5.0]) * e2[5.0]).sum() * (x[1] - x[0])) ** 2:.4f}")
    for X, P in POINTS[:4]:
        print(f"       ({X:+.2f}, {P:.1f}): {S.parity(f, X, P):+.4f} | {0.7 * royer(e1[5.0], x, X, P) + 0.3 * royer(e2[5.0], x, X, P):+.4f}")
    print("  B4 parity along Newton's path, double well at t = 5: rate measured | (2i/hbar)<R Pi>")
    h = 0.001
    n, dx = len(x), x[1] - x[0]
    k = 2 * np.pi * np.fft.fftfreq(n, dx)

    def step(g, h):
        v = np.exp(-0.5j * h * DW_V(x))
        return v * np.fft.ifft(np.exp(-0.5j * h * k * k) * np.fft.fft(v * g))
    g = e1[5.0]
    c = np.fft.fft(g) / n
    for X, P in ((-1.2, 0.4), (0.3, 1.0), (1.0, -0.5), (-0.4, 2.0)):
        r = []
        for u in (h, -h):
            p1 = P - 0.5 * u * DW_dV(X)
            X1 = X + u * p1
            r.append(royer(step(g, u), x, X1, p1 - 0.5 * u * DW_dV(X1)))
        Y = x
        at = lambda z: (np.exp(1j * np.outer(z - x[0], k)) @ c) * (abs(z) < 10)
        R = 0.5 * (DW_V(X + Y) - DW_V(X - Y)) - DW_dV(X) * Y
        rate = (2j * (np.conj(at(X + Y)) * R * np.exp(2j * P * Y) * at(X - Y)).sum() * dx).real
        print(f"       ({X:+.1f}, {P:+.1f}): {(r[0] - r[1]) / (2 * h):+.5f} | {rate:+.5f}")


# ---------------------------------------------------------------- Part C
def part_c():
    from demo_zero_gap_superposition import psi_init
    banner("Part C: no exchange")
    zero = lambda x: 0.0 * x
    x, ex = schroedinger(zero, lambda x: psi_init(x), 40.0, 4096, (0.5, 1.0, 2.0), dt=0.01)
    S = Clocks(zero, zero, kappa=0.0, width=0.7, half=40.0, nq=4096, dp=0.1, n_p=400, dt=0.5)
    print(f"  C1 zero-gap state in free flight, kappa = 0: largest |R| {abs(S.R).max():.1e}")
    f = S.start(psi_init)
    n0 = np.sort(abs(S.to_p(f)).ravel())
    for t in (0.5, 1.0, 2.0):
        f = S.run(f, t - (0.0 if t == 0.5 else t / 2))
        g = S.system(f)
        rho = (abs(g) ** 2).sum(1)
        rho /= rho.sum() * S.dq
        e = abs(ex[t]) ** 2
        n1 = np.sort(abs(S.to_p(f)).ravel())
        print(f"       t = {t}: largest error of the density {abs(rho - e).max():.1e} (density at the centre {e[2048]:.4f}); "
              f"parity at (0, 0) {S.parity(f, 0, 0):+.4f} | {royer(ex[t], x, 0, 0):+.4f}")
    V, dV = lambda x: 0.32 * x * x, lambda x: 0.64 * x
    S = Clocks(V, dV, kappa=0.64)
    print(f"  C2 harmonic well, omega = 0.8, kappa = omega^2: largest |R| {abs(S.R).max():.1e}")
    f = S.run(S.start(lambda x: np.exp(-(x + 1.5) ** 2) + np.exp(-(x - 1.0) ** 2 + 1j * x)), 10.0)
    x, ex = schroedinger(V, lambda x: np.exp(-(x + 1.5) ** 2) + np.exp(-(x - 1.0) ** 2 + 1j * x), 10.0, 1024, (10.0,), dt=0.002)
    print("       parities at t = 10:", " ".join(f"{S.parity(f, X, P):+.4f}|{royer(ex[10.0], x, X, P):+.4f}" for X, P in POINTS))


# ---------------------------------------------------------------- Part D
def bar_lattice(dt=1 / 16):
    b0, w = BAR["b0"], BAR["w"]
    V = lambda x: b0 * np.exp(-x * x / (2 * w * w))
    psi = lambda x: np.exp(-(x - BAR["x0"]) ** 2 / (4 * BAR["s"] ** 2) + 1j * BAR["p0"] * x)
    return Clocks(V, lambda x: -x / w ** 2 * V(x), kappa=1.0, half=BAR["L"], nq=2080, dp=0.4, n_p=32, dt=dt), psi


def well_lattice(dt=1 / 16):
    V = lambda x: 0.5 * WELL["om"] ** 2 * x * x + WELL["v1"] * np.sin(WELL["k"] * x)
    dV = lambda x: WELL["om"] ** 2 * x + WELL["v1"] * WELL["k"] * np.cos(WELL["k"] * x)
    psi = lambda x: np.exp(-(x - WELL["x0"]) ** 2 / (4 * WELL["s"] ** 2))
    return Clocks(V, dV, kappa=0.5, half=12.8, nq=1024, dp=0.4, n_p=32, dt=dt), psi, V


def part_d():
    banner("Part D: step 30's barrier and anharmonic well")
    T0 = barrier_exact()[0]
    S, psi = bar_lattice()
    f = S.run(S.start(psi), 14.0)
    g = S.run(S.start(psi), 14.0, exchange=False)
    print(f"  D1 barrier, t = 14: transmitted {S.right(f):.4f} (worlds counted {S.count_right(f):.4f}); without the exchange "
          f"{S.right(g):.4f}; exact {T0:.4f}")
    for n in (1e4, 1e5, 1e6, 1e7):
        r = [counts_only(S, S.start(psi), 14.0, n, s, 14.0, S.right)[0][0] for s in range(4)]
        print(f"       only worlds, {n:.0e}: {np.mean(r):.4f} +- {np.std(r, ddof=1) / 2:.4f} (4 runs)")
    S, psi, V = well_lattice()
    x, ex = schroedinger(V, psi, 12.8, 1024, (6.0, 12.0, 24.0, 48.0), dt=0.002)
    look = lambda f: (S.purity(f), 0.0)
    print("  D2 anharmonic well: purity and overlap with the exact state at t = 6, 12, 24, 48")
    show = lambda o: "purity " + " ".join(f"{v:.4f}" for v in o[:, 0]) + "; overlap " + " ".join(f"{v:.4f}" for v in o[:, 1])

    def keep(run):
        it = iter((6.0, 12.0, 18.0, 24.0, 30.0, 36.0, 42.0, 48.0))
        out = run(lambda f: (lambda t: (S.purity(f), S.fidelity(f, ex[t]) if t in ex else 0.0))(next(it)))
        return np.array(out)[[0, 1, 3, 7]]
    print("       the rule:               ", show(keep(lambda look: S.run(S.start(psi), 48.0, every=6.0, look=look)[1])))
    for n in (1e6, 1e7, 1e8):
        print(f"       only worlds, {n:.0e}:    ", show(keep(lambda look: counts_only(S, S.start(psi), 48.0, n, 1, 6.0, look)[0])))


# ---------------------------------------------------------------- Part E
def short_reach(S, J):
    """The kernel with |p_i - p_j| <= J dp that is best where the partner packet lives."""
    w = np.exp(-S.s ** 2 / (4 * S.width ** 2))
    B = np.exp(1j * np.outer(S.s, S.dp * np.arange(-J, J + 1)))
    c = np.linalg.lstsq(B * w[:, None], (S.R * w[None]).T.astype(complex), rcond=1e-10)[0]
    return (B @ (0.5 * (c + c[::-1].conj()))).T.real


def dw_case(a):
    kind, kw = a
    S = Clocks(DW_V, DW_dV, **{k: v for k, v in kw.items() if k not in ("J", "off")})
    R = short_reach(S, kw["J"]) if "J" in kw else None
    f, o = S.run(S.start(DW_PSI), 120.0, exchange="off" not in kw, R=R, every=15.0, look=lambda f: (S.right(f), S.count_right(f), S.purity(f)))
    return kind, o, S.jump_rate(f, np.fft.fft(R, axis=1) / len(S.p))[0] if "J" in kw else None


def part_e(jobs):
    banner("Part E: the double well over two tunnelling periods")
    right, _, _, _ = dw.exact()
    ref = right[np.rint(T8 / 0.5).astype(int) - 1]
    print("  exact P(x > 0) at t = 15, 30, ... 120:", " ".join(f"{v:.4f}" for v in ref))
    cases = [("kappa 4", {}), ("kappa 4, half the step", dict(dt=0.01)), ("kappa 4, no exchange", dict(off=1)),
             ("kappa 1", dict(kappa=1.0)), ("kappa 13.2", dict(kappa=13.2, nq=1280))]
    cases += [(f"exchange within {0.4 * J:.1f} in p, dp 0.4", dict(J=J)) for J in (1, 2, 3, 4, 5)]
    cases += [(f"exchange within {0.2 * J:.1f} in p, dp 0.2", dict(J=J, dp=0.2, n_p=128)) for J in (2, 3, 4, 5)]
    with mp.get_context("spawn").Pool(jobs) as pool:
        for kind, o, jumps in pool.imap(dw_case, cases):
            print(f"  {kind:36s} rms error {rms(o[:, 0], ref):.4f}; purity at the end {o[-1, 2]:.4f}; at 30 and 60: "
                  f"P {o[1, 0]:.4f} {o[3, 0]:.4f}, worlds with q > 0 {o[1, 1]:.4f} {o[3, 1]:.4f}" + (f"; jumps per world and unit time at the end {jumps:.3g}" if jumps else ""))


# ---------------------------------------------------------------- Part F
def rate_case(a):
    ka, dp, cut = a
    S = Clocks(DW_V, DW_dV, kappa=ka, dp=dp, n_p=round(25.6 / dp), cut=cut, nq=640 if ka < 10 else 1280)
    c = S.kernel()
    _, o = S.run(S.start(DW_PSI), 60.0, every=5.0, look=lambda f: (*S.jump_rate(f, c), S.right(f)))
    k = S.dp * ((np.arange(len(S.p)) + len(S.p) // 2) % len(S.p) - len(S.p) // 2)
    w = abs(c[abs(S.q) < 2.5]).mean(0)
    w[0] = 0
    return a, o[:, 0].mean(), o[:, 1].mean(), np.sqrt((w * k ** 2).sum() / w.sum()), o[[2, 5, 8, 11], 2]


def follow_case(a):
    reading, n, dt, t = a
    kw = dict(dp=0.1, n_p=256) if reading == "push" else dict(dp=0.2, n_p=128, cut=5.0)
    S = Clocks(DW_V, DW_dV, nq=800, dt=dt, **kw)
    return a, *follow(S, S.start(DW_PSI), t, n, reading, seed=1)[:2]


def part_f(jobs):
    banner("Part F: single worlds in the double well")
    ref = dw.exact()[0][np.rint(T8[:4] / 0.5).astype(int) - 1]
    print("  F1 jumps per world per unit time (every flow between two groups by jumps one way), mean over t = 5 ... 60")
    print("       kappa  dp   cut | jumps  net exchange  rms reach in p | rms error of P")
    with mp.get_context("spawn").Pool(jobs) as pool:
        for (ka, dp, cut), g, n, r, P in pool.imap(rate_case, [(4., .4, 5.), (4., .2, 5.), (4., .1, 5.), (4., .4, 6.), (.64, .4, 5.), (1., .4, 5.), (2., .4, 5.), (8., .4, 5.), (13.2, .4, 5.), (30., .4, 5.)]):
            print(f"       {ka:5.2f}  {dp:.1f}  {cut:.0f}   | {g:5.2f}  {n:5.2f}        {r:.2f}           | {rms(P, ref):.4f}")
        for (reading, n, dt, t), rows, info in pool.imap(follow_case, [("push", 20000, .02, 60.), ("push", 20000, .01, 30.), ("jump", 20000, .02, 60.), ("jump", 20000, .01, 30.)]):
            print(f"  F2 {reading}, {n} worlds, dt {dt}:", ", ".join(f"{k} " + (f"{v:.2f}" if np.ndim(v) == 0 else "median %.2f, 95%% %.2f" % v) for k, v in info.items()))
            print("       t     right: worlds  |Phi|^2   true x | q histogram off by (sampling) | p histogram off by (sampling)")
            for r in rows[1::2] if t > 30 else rows[2::3]:
                print(f"       {r[0]:4.0f}       {r[1]:.4f}   {r[2]:.4f}   {r[7]:.4f} | {r[3]:.4f} ({r[4]:.4f})               | {r[5]:.4f} ({r[6]:.4f})")


# ---------------------------------------------------------------- Part G
def count_case(a):
    n, seed, nq, dt = a
    S = Clocks(DW_V, DW_dV, nq=nq, dt=dt)
    o, sites = counts_only(S, S.start(DW_PSI), 120.0, n, seed, 15.0, lambda f: (S.right(f), S.purity(f)))
    return a, o, sites


def part_g(jobs, quick):
    banner("Part G: whole numbers of worlds only, double well, two periods")
    ref = dw.exact()[0][np.rint(T8 / 0.5).astype(int) - 1]
    seeds = range(2 if quick else 4)
    ns = (1e5, 3e5, 1e6, 3e6, 1e7, 1e8)
    lat = [(640, 1 / 16)] + ([] if quick else [(1280, 1 / 32), (640, 1 / 8)])
    cases = [(n, s, nq, dt) for nq, dt in lat for n in ns for s in seeds] + [(0, 0, nq, dt) for nq, dt in lat]
    with mp.get_context("spawn").Pool(jobs) as pool:
        res = pool.map(count_case, cases, chunksize=1)
    print("     dq      dt     worlds | rms error of P(x > 0) | purity at t = 15 and 120")
    save = []
    for nq, dt in lat:
        for n in (0,) + ns:
            r = [(o, k) for a, o, k in res if a[0] == n and a[2:] == (nq, dt)]
            e = [rms(o[:, 0], ref) for o, _ in r]
            pu = np.array([o[[0, -1], 1] for o, _ in r])
            sd = np.std(e, ddof=1) / len(e) ** 0.5 if len(e) > 1 else 0.0
            save.append((nq, dt, n, np.mean(e), sd))
            print(f"     {16 / nq:.4f}  {dt:.4f}  " + (f"{n:.0e}" if n else "no rounding") + f" | {np.mean(e):.4f} +- {sd:.4f}      | "
                  f"{pu[:, 0].mean():.3f}  {pu[:, 1].mean():.3f}   ({r[0][1]} sites in use)")
    np.savez(output_path("opposite_worlds_counts.npz"), rows=np.array(save))


# ---------------------------------------------------------------- Part H
def part_h():
    banner("Part H: two particles on a line, trap omega = 1, repulsion 1.5 exp(-(x1 - x2)^2/2w^2), w = 0.6")
    warnings.filterwarnings("ignore", message=".*nvmath.*")
    try:
        import cupy as xp
        xp.zeros(1).sum()
    except Exception:
        xp = np
    v0, w = 1.5, 0.6
    U, dU = lambda r: v0 * xp.exp(-r * r / (2 * w * w)), lambda r: -r / w ** 2 * v0 * xp.exp(-r * r / (2 * w * w))
    start = lambda a, b: xp.exp(-(a + 1.6) ** 2 / 2 - (b - 1.6) ** 2 / 2 + 0.5j * a - 0.5j * b)
    # exact, 512 x 512
    n, half = 512, 8.0
    x = -half + 2 * half / n * xp.arange(n)
    k = 2 * np.pi * xp.fft.fftfreq(n, 2 * half / n)
    A, B = xp.meshgrid(x, x, indexing="ij")
    KA, KB = xp.meshgrid(k, k, indexing="ij")
    psi = start(A, B)
    psi /= xp.sqrt((abs(psi) ** 2).sum())
    dt, T = 0.01, 6.0
    ev = xp.exp(-0.5j * dt * (0.5 * A * A + 0.5 * B * B + U(A - B)))
    ek = xp.exp(-0.5j * dt * (KA ** 2 + KB ** 2))
    for _ in range(round(T / dt)):
        psi = ev * xp.fft.ifft2(ek * xp.fft.fft2(ev * psi))
    one = lambda m: float((abs(m @ m.conj().T) ** 2).sum())
    # worlds: f(q1, q2, s1, s2)
    nq, n_p, dp = 64, 48, 0.3
    q = -half + 2 * half / nq * xp.arange(nq)
    dq = 2 * half / nq
    s = 2 * np.pi * xp.fft.fftfreq(n_p, dp)
    p = dp * (xp.arange(n_p) - n_p // 2)
    kq = 2 * np.pi * xp.fft.fftfreq(nq, dq)
    c = xp.complex64
    q1, q2, s1, s2 = q[:, None, None, None], q[None, :, None, None], s[None, None, :, None], s[None, None, None, :]
    trap = 0.5 * (q1 ** 2 + q2 ** 2) + q1 * s1 + q2 * s2                      # clock and Newton; the rest is zero for kappa = 1
    pair = U(q1 - q2 + s1 - s2)                                               # clock, Newton and exchange together
    pair0 = U(q1 - q2) + dU(q1 - q2) * (s1 - s2)                              # without the exchange
    kin = xp.exp(-1j * dt * (kq[:, None, None, None] * p[None, None, :, None] + kq[None, :, None, None] * p[None, None, None, :]
                             - 0.5 * p[None, None, :, None] ** 2 - 0.5 * p[None, None, None, :] ** 2)).astype(c)
    g0 = xp.exp(-s * s / 2)
    g0 = g0 / xp.sqrt((g0 * g0).sum())
    pts = ((0., 0., 0., 0.), (0.5, 0., -0.5, 0.), (1., 0.3, -1., -0.3), (-0.5, 0.6, 1., 0.))

    def exact_parity(X1, P1, X2, P2):
        cc = xp.fft.fft2(psi) / n ** 2
        t = lambda X: xp.exp(1j * xp.outer(2 * X - x - x[0], k)) * (abs(2 * X - x) < half)[:, None]
        r = t(X1) @ cc @ t(X2).T
        return float((xp.conj(psi) * xp.exp(2j * P1 * (A - X1) + 2j * P2 * (B - X2)) * r).sum().real)
    ex = [exact_parity(*z) for z in pts]
    print(f"  exact, t = {T}: purity of one particle {one(psi):.4f} (1 at the start); joint parities " + " ".join(f"{v:+.4f}" for v in ex))
    for name, v in (("the rule", pair), ("no exchange", pair0)):
        t0 = time.time()
        f = (start(q1 + s1, q2 + s2) * g0[None, None, :, None] * g0[None, None, None, :]).astype(c)
        f /= xp.sqrt((abs(f) ** 2).sum())
        e = xp.exp(-0.5j * dt * (trap + v)).astype(c)
        for _ in range(round(T / dt)):
            F = xp.fft.fftshift(xp.fft.fft2(e * f, axes=(2, 3)), axes=(2, 3))
            F = xp.fft.ifft2(kin * xp.fft.fft2(F, axes=(0, 1)), axes=(0, 1))
            f = e * xp.fft.ifft2(xp.fft.ifftshift(F, axes=(2, 3)), axes=(2, 3))
        F = xp.fft.fftshift(xp.fft.fft2(f, axes=(2, 3)), axes=(2, 3))
        norm = float((abs(F) ** 2).sum())
        par = []
        for X1, P1, X2, P2 in pts:
            i = [(int(round(2 * (X + half) / dq)) - np.arange(nq)) % nq for X in (X1, X2)]
            l = [int(round(2 * (P / dp + n_p // 2))) - np.arange(n_p) for P in (P1, P2)]
            ok = [np.nonzero((a >= 0) & (a < n_p))[0] for a in l]
            pick = lambda a, b, c_, d: F[xp.ix_(*(xp.asarray(z) for z in (a, b, c_, d)))]
            ph = xp.exp(2j * P1 * (q - X1))[:, None, None, None] * xp.exp(2j * P2 * (q - X2))[None, :, None, None]
            par.append(float((xp.conj(pick(np.arange(nq), np.arange(nq), ok[0], ok[1])) * ph * pick(i[0], i[1], l[0][ok[0]], l[1][ok[1]])).sum().real) / norm)
        # the pair's own state: remove the partner packets, on the grid q
        g = xp.fft.ifft2(xp.exp(-1j * (kq[:, None, None, None] * s1 + kq[None, :, None, None] * s2)) * xp.fft.fft2(f, axes=(0, 1)), axes=(0, 1))
        m = xp.einsum("abcd,c,d->ab", g, g0.astype(c), g0.astype(c))
        stay = float((abs(m) ** 2).sum()) / norm * n_p ** 2
        m /= xp.sqrt((abs(m) ** 2).sum())
        ref = psi[::n // nq, ::n // nq]
        ov = float(abs((xp.conj(ref) * m).sum()) ** 2 / (abs(ref) ** 2).sum())
        print(f"  {name:12s}: partner still in its packet {stay:.4f}; overlap with the exact state {ov:.4f}; purity of one particle {one(m):.4f}; joint parities "
              + " ".join(f"{v:+.4f}" for v in par) + f"   [{time.time() - t0:.0f} s, {'GPU' if xp is not np else 'CPU'}, {f.size} sites]", flush=True)


# ---------------------------------------------------------------- Part I
def clock_face(a, x, y, th, r=0.42, fc="white", ec=INK, hand=NO):
    from matplotlib.patches import Circle
    a.add_patch(Circle((x, y), r, fc=fc, ec=ec, lw=1.3, zorder=4))
    a.plot([x, x + 0.8 * r * np.sin(th)], [y, y + 0.8 * r * np.cos(th)], color=hand, lw=2.4, solid_capstyle="round", zorder=5)


def fig_idea():
    from matplotlib.patches import Circle, Ellipse, FancyArrowPatch
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9), constrained_layout=True)
    for a, title in zip(ax, ("(a) Royer: turn the state half a turn about $Z$\nand compare", "(b) Step 31: a world at $Z$ holds the answer",
                             "(c) This step: two opposite worlds hold it together")):
        a.set(xlim=(0, 8), ylim=(0, 6), xticks=[], yticks=[], xlabel="position", ylabel="momentum", title=title)
        a.set_aspect("equal")
    a = ax[0]
    a.add_patch(Ellipse((2, 4.1), 2.6, 1.2, angle=25, fc=YES, alpha=0.5))
    a.add_patch(Ellipse((6, 1.9), 2.6, 1.2, angle=25, fc="none", ec=INK, ls="--", lw=1.4))
    a.plot(4, 3, "o", color=INK, ms=6)
    a.text(4.15, 3.2, "$Z$")
    a.add_patch(FancyArrowPatch((2.9, 4.7), (6.9, 2.6), connectionstyle="arc3,rad=-.5", arrowstyle="-|>", mutation_scale=13, color=MUTED, lw=1.3))
    a.text(4, 0.35, "same: yes      reversed: no", ha="center", color=MUTED)
    a = ax[1]
    rng = np.random.default_rng(3)
    for x in np.arange(0.6, 7.6, 0.55):
        for y in np.arange(1.1, 5.7, 0.55):
            u = (-1) ** round(((x - 0.6) + (y - 1.1)) / 1.7) if abs(x - 4) < 1.6 and abs(y - 3.2) < 1.5 else rng.choice([-1, 1])
            a.plot(x, y, "s", ms=6.5, color=YES if u > 0 else NO, alpha=0.75, mew=0)
    a.add_patch(Circle((3.9, 3.3), 0.42, fc="none", ec=INK, lw=1.8))
    a.text(4, 0.35, "every place is filled, and each world says yes or no", ha="center", color=MUTED)
    a = ax[2]
    a.plot([2.45, 3.85], [4.0, 3.12], ls=(0, (4, 3)), color=MUTED, lw=1.2)
    a.plot([4.15, 5.55], [2.88, 2.0], ls=(0, (4, 3)), color=MUTED, lw=1.2)
    a.add_patch(Circle((4, 3), 0.14, fc="none", ec=INK, lw=1.6))
    a.text(4.25, 3.2, "$Z$: no world need be here")
    clock_face(a, 2.1, 4.2, 0.0)
    clock_face(a, 5.9, 1.8, np.pi / 3)
    for x0, y0, x1, y1 in ((2.6, 4.45, 3.5, 4.75), (5.4, 1.55, 4.5, 1.25)):
        a.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=12, color=YES, lw=1.4))
    a.text(4, 0.35, "yes less no = cosine of the angle between the clocks", ha="center", color=MUTED)
    save_fig(fig, "opposite_worlds_idea.png")


def fig_gap():
    from demo_zero_gap_superposition import psi_init
    zero = lambda x: 0.0 * x
    S = Clocks(zero, zero, kappa=0.0, width=0.7, half=40.0, nq=4096, dp=0.1, n_p=400, dt=0.5)
    x, ex = schroedinger(zero, lambda x: psi_init(x), 40.0, 4096, (1.0,), dt=0.01)
    f0 = S.start(psi_init)
    f1 = S.run(f0, 1.0)
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.7), constrained_layout=True)
    from matplotlib.colors import LinearSegmentedColormap
    blue = LinearSegmentedColormap.from_list("b", ["#ffffff", "#cde2fb", YES, "#0d366b"])
    for a, f, t in ((ax[0], f0, 0), (ax[1], f1, 1)):
        G = abs(S.to_p(f)) ** 2
        a.imshow(G.T, origin="lower", aspect="auto", extent=(-40, 40, S.p[0] - 0.05, S.p[-1] + 0.05), cmap=blue, vmin=0, vmax=G.max())
        a.set(xlim=(-6, 6), ylim=(-6, 6), xlabel="position $q$ of a world", ylabel="momentum $p$" if t == 0 else "",
              title=f"({'ab'[t]}) Number of worlds, t = {t}" + ("" if t == 0 else ": each moved in a straight line"))
    g = S.system(f1)
    rho = (abs(g) ** 2).sum(1)
    n = (abs(f1) ** 2).sum(1)
    a = ax[2]
    a.plot(x, abs(ex[1.0]) ** 2, color=INK, lw=4, alpha=0.25, label="Schrödinger")
    a.plot(S.q, rho / rho.sum() / S.dq, color=YES, lw=1.6, label="worlds, with their clocks")
    a.plot(S.q, n / n.sum() / S.dq, color=NO, lw=1.6, ls="--", label="worlds, only counted")
    a.set(xlim=(-6, 6), ylim=(0, 0.33), xlabel="position $x$", ylabel="density", title="(c) The gap fills, t = 1")
    a.legend(frameon=False, fontsize=8.5, loc="upper right")
    save_fig(fig, "opposite_worlds_gap.png")


def fig_exchange():
    S = Clocks(DW_V, DW_dV, dp=0.4)
    f = S.run(S.start(DW_PSI), 7.0)
    F = S.to_p(f)
    F = F / np.sqrt((abs(F) ** 2).sum())
    i = int(np.argmin(abs(S.q + 0.6)))
    k = np.nonzero(abs(S.p) < 3.0)[0]
    n = abs(F[i]) ** 2
    gain = 2 * np.imag(np.conj(F[i]) * S.to_p(S.R * S.to_s(F))[i])
    th = np.angle(F[i])
    m = k[np.argmax(n[k])]
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.1), constrained_layout=True, width_ratios=(1.35, 1))
    a = ax[0]
    unit = n[k].max()
    a.bar(S.p[k], n[k] / unit, width=0.3, color="#9ec5f4", zorder=2)
    for j in k:
        a.plot(S.p[j], 1.28, "o", ms=17, mfc="white", mec=INK, mew=1.1)
        u = th[j] - th[m]
        a.annotate("", xytext=(S.p[j], 1.28), xy=(S.p[j] + 0.13 * np.sin(u), 1.28 + 0.066 * np.cos(u)), arrowprops=dict(arrowstyle="-", color=NO, lw=2.2))
        g = 0.25 * gain[j] / abs(gain[k]).max()
        if abs(g) > 0.02:
            y = n[j] / unit
            a.annotate("", xytext=(S.p[j], y + 0.02), xy=(S.p[j], y + 0.02 + g), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.4), zorder=4)
    a.set(ylim=(0, 1.45), xlabel="momentum $p$", ylabel="number of worlds (largest = 1)", yticks=(0, 0.5, 1),
          title=f"(a) The worlds at one position, q = {S.q[i]:.2f}: numbers, clocks, and\n     what each group gains or loses by exchange")
    a = ax[1]
    s = np.linspace(-2.2, 2.2, 400)
    R = DW_V(S.q[i] + s) - DW_V(S.q[i]) - DW_dV(S.q[i]) * s - 0.5 * S.kappa * s * s
    a.axhline(0, color=GRID, lw=1)
    a.fill_between(s, 0, 6 * np.exp(-s * s / (2 * S.width ** 2)), color="#cde2fb", lw=0)
    a.plot(s, R, color=INK, lw=1.8)
    a.set(ylim=(-14, 8), xlabel="distance $s$ from $q$", ylabel="energy", title="(b) The exchange $R(q, s)$: the potential at $q + s$, less its\n     value, slope and a curvature at $q$; shaded, the partner packet")
    save_fig(fig, "opposite_worlds_exchange.png")


def fig_double_well(jobs):
    S = Clocks(DW_V, DW_dV, nq=800, dp=0.1, n_p=256)
    _, _, path = follow(S, S.start(DW_PSI), 30.0, 400, "push", seed=2, keep=400)
    q, p = np.array([a[0] for a in path]), np.array([a[1] for a in path])
    E = p ** 2 / 2 + DW_V(q)
    ok = [i for i in range(400) if ((q[1:, i] > 0) != (q[:-1, i] > 0)).sum() == 1 and q[0, i] < 0]
    best = min(ok, key=lambda i: (lambda k: E[max(0, k - 250):k - 100, i].min() + E[k + 100:k + 250, i].min() if 250 < k < len(q) - 250 else 99)(np.argmax(q[:, i] > 0)))
    k = np.argmax(q[:, best] > 0)
    w = slice(k - 230, k + 230)
    print(f"  the world drawn: lowest energy before {E[k - 230:k, best].min():.2f}, at the top of the barrier {E[k, best]:.2f} (barrier 3), lowest after {E[k:k + 230, best].min():.2f}")
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.3), constrained_layout=True)
    a = ax[0]
    X, P = np.meshgrid(np.linspace(-3.2, 3.2, 300), np.linspace(-3.6, 3.6, 300))
    H = P ** 2 / 2 + DW_V(X)
    a.contour(X, P, H, [1.6, 2.2, 4, 5.5], colors="#d5d4cf", linewidths=0.8)
    a.contour(X, P, H, [3.0], colors=MUTED, linewidths=1.2, linestyles="--")
    a.plot(q[w, best], p[w, best], color=YES, lw=1.7)
    a.plot(q[w, best][0], p[w, best][0], "o", color=YES, ms=8)
    a.plot(q[w, best][-1], p[w, best][-1], "s", color=YES, ms=8)
    a.text(0, -3.45, "dashed: the energy of the top of the barrier", ha="center", color=MUTED, fontsize=9)
    a.set(xlabel="position $q$", ylabel="momentum $p$", title="(a) One world crossing, from the dot to the square (pushes)")
    a = ax[1]
    a.plot(dw.TIMES, dw.exact()[0], color=INK, lw=4, alpha=0.25, label="Schrödinger")
    for n, c, m in ((1e7, YES, "o"), (1e6, NO, "s")):
        L = Clocks(DW_V, DW_dV, dt=1 / 16)
        o, _ = counts_only(L, L.start(DW_PSI), 120.0, n, 1, 5.0, L.right)
        a.plot(np.arange(5, 121, 5), o, m, color=c, ms=6, mec="white", mew=1, label=f"only worlds, {n / 1e6:.0f} million")
    a.set(xlabel="time", ylabel="chance of being on the right", ylim=(-0.03, 1.15), title="(b) Two tunnelling periods")
    a.legend(frameon=False, fontsize=8.5, ncol=3, loc="upper center")
    save_fig(fig, "opposite_worlds_double_well.png")


def fig_counts():
    z = np.load(output_path("opposite_worlds_counts.npz"))["rows"]
    fig, a = plt.subplots(figsize=(6.6, 4.1), constrained_layout=True)
    for (nq, dt, name), c, m in zip(((640, 0.125, "step 1/8"), (640, 0.0625, "step 1/16"), (1280, 0.03125, "step 1/32, twice the sites")), ("#1baf7a", YES, NO), "^os"):
        r = z[(z[:, 0] == nq) & (z[:, 1] == dt)]
        g = r[r[:, 2] > 0]
        a.loglog(g[:, 2], g[:, 3], m + "-", color=c, lw=1.5, ms=7, mec="white", mew=1, label=name)
    n = np.array([2.5e5, 4e6])
    a.loglog(n, 0.009 * 1e6 / n, color=MUTED, lw=1, ls=":")
    a.text(2.3e5, 0.019, "$1/N$", color=MUTED)
    a.set(xlabel="number of worlds $N$", ylabel="rms error of the chance on the right", title="Double well, two periods, only whole worlds")
    a.legend(frameon=False, fontsize=9)
    save_fig(fig, "opposite_worlds_counts.png")


def part_i(jobs):
    banner("Part I: figures")
    fig_idea()
    fig_gap()
    fig_exchange()
    fig_double_well(jobs)
    if os.path.exists(output_path("opposite_worlds_counts.npz")):
        fig_counts()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default="ABCDEFGHI")
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    style()
    for c in a.parts:
        t0 = time.time()
        {"A": part_a, "B": part_b, "C": part_c, "D": part_d, "E": lambda: part_e(a.jobs), "F": lambda: part_f(a.jobs),
         "G": lambda: part_g(a.jobs, a.quick), "H": part_h, "I": lambda: part_i(a.jobs)}[c]()
        print(f"  [Part {c}: {time.time() - t0:.0f} s]", flush=True)


if __name__ == "__main__":
    main()
