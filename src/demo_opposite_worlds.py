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
  G  (seeds)  whole numbers of worlds only: by number, step and lattice; what the rounding costs.
  H  two particles that become entangled (uses a GPU if there is one).
  I  figures.

Run:  WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_opposite_worlds.py --parts ABC
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import time

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import study_double_well as dw
from demo_signs_as_parities import (BAR, GRID, INK, MUTED, NO, WELL, YES, banner, barrier_exact, save_fig,
                                    schroedinger, style)
from wpmwlib.opposite_worlds import Clocks, counts_only, follow, rounding_loss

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
    return kind, o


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
        for kind, o in pool.imap(dw_case, cases):
            print(f"  {kind:36s} rms error {rms(o[:, 0], ref):.4f}; purity at the end {o[-1, 2]:.4f}; at 30 and 60: "
                  f"P {o[1, 0]:.4f} {o[3, 0]:.4f}, worlds with q > 0 {o[1, 1]:.4f} {o[3, 1]:.4f}")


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


def loss_case(a):
    """What rounding takes from the amplitude along itself, summed over the steps of the exact run."""
    n, nq, dt = a
    S = Clocks(DW_V, DW_dV, nq=nq, dt=dt)
    log = []

    def look(f):
        F = abs(S.to_p(f)) ** 2
        log.append(rounding_loss(F * n / F.sum()).sum() / n)
        return 0.0
    S.run(S.start(DW_PSI), 60.0, every=1.0, look=look)
    return a, np.mean(log) / dt


def part_g(jobs, quick):
    banner("Part G: whole numbers of worlds only, double well, two periods")
    ref = dw.exact()[0][np.rint(T8 / 0.5).astype(int) - 1]
    seeds = range(2 if quick else 4)
    ns = (1e5, 3e5, 1e6, 3e6, 1e7, 1e8)
    lat = [(640, 1 / 16)] + ([] if quick else [(1280, 1 / 32), (640, 1 / 8)])
    cases = [(n, s, nq, dt) for nq, dt in lat for n in ns for s in seeds] + [(0, 0, nq, dt) for nq, dt in lat]
    with mp.get_context("spawn").Pool(jobs) as pool:
        res = pool.map(count_case, cases, chunksize=1)
        loss = dict(pool.map(loss_case, [(n, nq, dt) for nq, dt in lat for n in ns]))
    print("     dq      dt     worlds | rms error of P(x > 0) | purity at t = 15 and 120 | loss of amplitude per unit time")
    save = []
    for nq, dt in lat:
        for n in (0,) + ns:
            r = [(o, k) for a, o, k in res if a[0] == n and a[2:] == (nq, dt)]
            e = [rms(o[:, 0], ref) for o, _ in r]
            pu = np.array([o[[0, -1], 1] for o, _ in r])
            sd = np.std(e, ddof=1) / len(e) ** 0.5 if len(e) > 1 else 0.0
            save.append((nq, dt, n, np.mean(e), sd))
            print(f"     {16 / nq:.4f}  {dt:.4f}  " + (f"{n:.0e}" if n else "no rounding") + f" | {np.mean(e):.4f} +- {sd:.4f}      | "
                  f"{pu[:, 0].mean():.3f}  {pu[:, 1].mean():.3f}             | " + (f"{loss[(n, nq, dt)]:.2e}" if n else "-") + f"   ({r[0][1]} sites in use)")
    from wpmwlib.wpmw_utils import output_path
    np.savez(output_path("opposite_worlds_counts.npz"), rows=np.array(save))


# ---------------------------------------------------------------- Part H
def part_h():
    banner("Part H: two particles on a line, trap omega = 1, repulsion 1.5 exp(-(x1 - x2)^2/2w^2), w = 0.6")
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
def part_i(jobs):
    banner("Part I: figures")
    import demo_opposite_worlds_figures as fg
    fg.all_figures()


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
