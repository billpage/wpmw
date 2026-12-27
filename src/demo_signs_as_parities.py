#!/usr/bin/env python3
r"""
Signs as parities: Royer's reading of the Wigner function, and worlds that answer yes or no.

Companion to docs/supplement/signs_as_parities.md (labels RP; Parts A and I) and to step 31,
docs/analysis/leaning_worlds.md, sections 2, 6.2 and 7 (labels LW; Part A4, A5 and Parts B to H).
hbar = m = 1. Needs numba.

Parts
  A  (SymPy, quadrature)  Royer's identity W = (2/h)(p_+ - p_-) at random points; the
     zero-gap state turned about points of the gap; the same for two momenta a step Q
     apart (the half-step Q/2); the two-fluid split; the Bell combination of displaced
     joint parities (Banaszek and Wodkiewicz 1998) read as fractions of yes worlds.
  B  (sampling)  D. Cyganski's zero-gap state: worlds in straight lines with fixed signs.
  C  (sampling)  a Gaussian barrier, readings A and B, two shares of the classical force.
  D  (sampling)  the anharmonic well of step 28 to t = 24: purity and overlap.
  E  (sampling)  the barrier with few worlds: the bias of reading B.
  F  (sampling)  4000 worlds followed through the barrier in both readings.
  H  reading B at the barrier without noise: a weighted lattice of worlds, by cell size.
  I  (quadrature, matrices)  Royer's 1985 experiment on the zero-gap state: the levels of
     three symmetric wells; the half period; two slits; pairs of opposite worlds.
  G  figures (reads the .npz files that B, C, D and F wrote).

Parts A, B, I and G take seconds; F a minute; C, D, E and H ten to thirty-five minutes each on
two cores.

Run:
    WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_signs_as_parities.py --parts AB
    (--jobs N runs N seeds at a time; --quick uses few seeds)
"""
from __future__ import annotations

import argparse
import os
import time
from multiprocessing import get_context

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Ellipse, FancyArrowPatch, Rectangle

from wpmwlib.wpmw_utils import docs_path, output_path
from wpmwlib.parity_worlds import ParityWorlds, fill, flux_kernel, lattice
from demo_zero_gap_superposition import (A_HALF, D, THETA, phi0_sq, psi0, psi_exact, psi_init,
                                         wigner, wigner0)

INK, MUTED, GRID, YES, NO = "#1a1a19", "#5f5e5a", "#e4e3df", "#2a78d6", "#eb6834"
CMAP = LinearSegmentedColormap.from_list(
    "yesno", ["#b8430f", NO, "#f4b79b", "#f3f2ee", "#a9c9f0", YES, "#0f4b94"])


def banner(t):
    print(f"\n=== {t} ===", flush=True)


def save_fig(fig, name):
    fig.savefig(output_path(name), dpi=150, bbox_inches="tight", facecolor="white")
    dp = docs_path(name)
    if dp:
        fig.savefig(dp, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("  wrote", name)


# ---------------------------------------------------------------- Part A
def half_turn(psi, X, P):
    return lambda x: np.exp(2j * P * (x - X)) * psi(2 * X - x)


def parity(psi, X, P, x):
    """p_+, p_-, <Pi> by splitting psi into even and odd parts on the grid x."""
    dx = x[1] - x[0]
    f, r = psi(x), half_turn(psi, X, P)(x)
    even, odd = 0.5 * (f + r), 0.5 * (f - r)
    return ((abs(even) ** 2).sum() * dx, (abs(odd) ** 2).sum() * dx,
            (np.conj(f) * r).sum().real * dx)


def part_a():
    import sympy as sp
    banner("Part A: exact checks")
    x = np.linspace(-16, 16, 64001)
    rng = np.random.default_rng(1)
    worst = 0.0
    for _ in range(20):
        X, P = rng.uniform(-3, 3), rng.uniform(-6, 6)
        yes, no, mean = parity(psi_init, X, P, x)
        worst = max(worst, abs(yes - no - np.pi * wigner(X, P)), abs(yes + no - 1), abs(yes - no - mean))
    print(f"  A1 p+ - p- against (h/2) W, and p+ + p- = 1, zero-gap state, 20 points: {worst:.1e}")
    print("  A2 zero-gap state (d = 2.2 a, phase theta) turned about a point:")
    for th, P, lab in ((0.0, 0.0, "theta = 0,    centre of the gap, P = 0       "),
                       (np.pi, 0.0, "theta = pi,   centre of the gap, P = 0       "),
                       (np.pi / 2, 0.0, "theta = pi/2, centre of the gap, P = 0       "),
                       (np.pi / 2, np.pi / (4 * D), "theta = pi/2, centre of the gap, P = pi hbar/4d")):
        yes, no, _ = parity(lambda u: psi_init(u, th), 0.0, P, x)
        print(f"       {lab}: p+ = {yes:.4f}, p- = {no:.4f}")
    yes, no, _ = parity(psi_init, D, 0.0, x)
    print(f"       theta = pi/2, centre of one pulse            : p+ = {yes:.4f}, p- = {no:.4f}")
    yes, no, _ = parity(psi_init, 5.0, 0.0, x)
    print(f"       theta = pi/2, X = 5 a (nothing on either side): p+ = {yes:.4f}, p- = {no:.4f}")

    # two momenta 0 and Q: the half turn about Q/2 exchanges them
    Q, sg, c = 6.0, 1.5, 0.1
    raw = lambda u: np.exp(-u ** 2 / (4 * sg ** 2)) * (1 + c * np.exp(1j * Q * u))
    nrm = np.sqrt((abs(raw(x)) ** 2).sum() * (x[1] - x[0]))
    kick = lambda u: raw(u) / nrm
    print(f"  A3 packet plus a copy of amplitude {c} kicked by Q = {Q:g}, turned about (X, Q/2):")
    for X in (0.0, np.pi / (2 * Q), np.pi / Q):
        yes, no, mean = parity(kick, X, Q / 2, x)
        first = 2 * c * np.exp(-X ** 2 / (2 * sg ** 2)) * np.cos(Q * X) / nrm ** 2 * np.sqrt(2 * np.pi) * sg
        print(f"       Q X/pi = {Q * X / np.pi:3.1f}: p+ - p- = {mean:+.4f}, first order in c "
              f"2c exp(-X^2/2s^2) cos(QX) = {first:+.4f}")
    k = 2 * np.pi * np.fft.fftfreq(x.size, x[1] - x[0])
    amp = abs(np.fft.fft(kick(x))) ** 2
    amp /= amp.sum()
    print(f"       probability of a momentum near 0, Q/2, Q (+-0.6): "
          f"{amp[abs(k) < .6].sum():.4f}, {amp[abs(k - Q / 2) < .6].sum():.1e}, {amp[abs(k - Q) < .6].sum():.4f}")

    B, W, Vp, Jq = sp.symbols("B W Vp J_q")
    np_, nm = (B + W) / 2, (B - W) / 2
    jp, jm = -Vp * np_ + Jq / 2, -Vp * nm - Jq / 2
    print("  A4 two fluids: current difference - (-V'W + Jq), current sum + V'B =",
          sp.simplify(jp - jm - (-Vp * W + Jq)), sp.simplify(jp + jm + Vp * B))
    print("     force on a yes world - [-V' + Jq/(B + W)], on a no world - [-V' - Jq/(B - W)] =",
          sp.simplify(jp / np_ - (-Vp + Jq / (B + W))), sp.simplify(jm / nm - (-Vp - Jq / (B - W))))
    change = {"d": {1: -1, -1: 1}, "r": {1: 1, -1: -1}}
    print("  A5 one exchange of signs: net change (donor, receiver) =",
          tuple(sum(s * n for s, n in change[c_].items()) for c_ in "dr"),
          ", change in the number of worlds =", tuple(sum(change[c_].values()) for c_ in "dr"))

    # Banaszek and Wodkiewicz 1998: joint displaced parity of the two-mode squeezed state
    r = 3.0
    J = np.log(2) / 3 * np.exp(-2 * r)
    f = lambda a, b: np.exp(-2 * np.cosh(2 * r) * (a * a + b * b) + 4 * np.sinh(2 * r) * a * b)
    a, b = np.sqrt(J), -np.sqrt(J)
    E = [f(0, 0), f(a, 0), f(0, b), f(a, b)]
    print(f"  A6 squeezed pair (r = {r:g}), W > 0 everywhere: fractions of yes at the four joint settings "
          + ", ".join(f"{(1 + e) / 2:.4f}" for e in E))
    print(f"     E1 + E2 + E3 - E4 = {E[0] + E[1] + E[2] - E[3]:.4f}  (local bound 2; "
          f"1 + 3/2^(4/3) = {1 + 3 * 2 ** (-4 / 3):.4f})")


# ---------------------------------------------------------------- Part B
T_FREE, X_VIEW, P_CUT = 1.5, 8.0, 6.0


def part_b(n0=1e5, seed=3):
    banner("Part B: the zero-gap state, straight lines and fixed signs")
    rng = np.random.default_rng(seed)
    X0 = X_VIEW + P_CUT * T_FREE
    x = rng.uniform(-X0, X0, rng.poisson(n0 / np.pi * 4 * X0 * P_CUT))
    p = rng.uniform(-P_CUT, P_CUT, x.size)
    keep = (abs(x) < X_VIEW) | (abs(x + p * T_FREE) < X_VIEW)
    x, p = x[keep], p[keep]
    u = rng.random(x.size)
    sg, mix = np.empty(x.size, np.int8), np.empty(x.size, np.int8)
    for s in range(0, x.size, 1_000_000):
        q = slice(s, s + 1_000_000)
        lobes = 0.5 * np.pi * (wigner0(x[q] - D, p[q]) + wigner0(x[q] + D, p[q]))
        sg[q] = np.where(u[q] < 0.5 * (1 + np.pi * wigner(x[q], p[q])), 1, -1)
        mix[q] = np.where(u[q] < 0.5 * (1 + lobes), 1, -1)
    pg = np.linspace(P_CUT, 400, 400001)
    lost = 2 * phi0_sq(pg).sum() * (pg[1] - pg[0])
    print(f"  {x.size:,} worlds, N0 = {n0:g}, |p| < {P_CUT:g} (probability beyond: {lost:.1e})")
    be = np.linspace(-X_VIEW, X_VIEW, 81)
    xc, db = 0.5 * (be[1:] + be[:-1]), be[1] - be[0]
    out = {"be": be}
    bx, bp = np.arange(-6, 6.01, 0.1), np.arange(-5, 5.01, 0.1)
    out.update(bx=bx, bp=bp)
    for t in (0.0, T_FREE):
        X = x + p * t
        yes, no = (np.histogram(X[sg == s], be)[0] / n0 / db for s in (1, -1))
        mixed = np.histogram(X, be, weights=mix.astype(float))[0] / n0 / db
        fine = np.linspace(-X_VIEW, X_VIEW, 80 * 20 + 1)
        rho = (abs(psi_exact(fine, t)) ** 2)
        cell = np.array([rho[20 * i:20 * i + 21].mean() for i in range(80)])
        l1 = abs(yes - no - cell).sum() * db
        exp_l1 = np.sqrt(2 / np.pi * (yes + no) * db / n0).sum()
        print(f"  t = {t:3.1f}: L1 distance of (yes - no) from |psi|^2 = {l1:.3f} "
              f"(counting noise alone: {exp_l1:.3f}); at X = 0: {yes[40] * n0 * db:.0f} yes, "
              f"{no[40] * n0 * db:.0f} no; largest |psi|^2 in the gap: {cell[abs(xc) < 1.1].max():.3f}, "
              f"counted {(yes - no)[abs(xc) < 1.1].max():.3f}")
        tot = np.histogram2d(X, p, (bx, bp))[0]
        frac = np.histogram2d(X[sg > 0], p[sg > 0], (bx, bp))[0] / tot
        out[f"yes{t:g}"], out[f"no{t:g}"], out[f"mix{t:g}"], out[f"frac{t:g}"] = yes, no, mixed, frac
    np.savez(output_path("signs_as_parities_free.npz"), **out)


# ---------------------------------------------------------------- the two test problems
BAR = dict(b0=0.75, w=0.5, p0=1.0, x0=-7.0, s=1.5, t=14.0, L=26.0)
WELL = dict(om=0.4, v1=0.5, k=1.0, x0=6.0, s=0.7, e=8.0)
SEEDS = {"C": 1000, "D": 2000, "E": 3000, "F": 7}


def schroedinger(V, psi, x_half, n, times, dt=0.005):
    x = -x_half + 2 * x_half / n * np.arange(n)
    k = 2 * np.pi * np.fft.fftfreq(n, x[1] - x[0])
    f = psi(x).astype(complex)
    f /= np.sqrt((abs(f) ** 2).sum() * (x[1] - x[0]))
    v, kin = np.exp(-0.5j * dt * V(x)), np.exp(-0.5j * dt * k * k)
    out, it = {}, 0
    for t in times:
        while it < round(t / dt):
            f = v * np.fft.ifft(kin * np.fft.fft(f * v))
            it += 1
        out[t] = f.copy()
    return x, out


def wigner_cells(x, f, be, pe, p_max=8.0):
    """int W over the cells be x pe, W by FFT over half-chords."""
    n, dx = len(x), x[1] - x[0]
    m = np.arange(-n // 2, n // 2)
    a = np.pad(f, n)
    p = np.pi / (n * dx) * m
    keep = abs(p) <= p_max
    W = np.array([np.fft.fftshift(np.fft.fft(np.fft.ifftshift(np.conj(a[n + i - m]) * a[n + i + m]))).real[keep]
                  for i in range(n)]) * dx / np.pi
    p = p[keep]
    dp = p[1] - p[0]
    F = np.zeros((n + 1, len(p) + 1))
    F[1:, 1:] = np.cumsum(np.cumsum(W, 0), 1) * dx * dp
    ex, ep = np.append(x - dx / 2, x[-1] + dx / 2), np.append(p - dp / 2, p[-1] + dp / 2)
    F = np.array([np.interp(pe, ep, r) for r in F])
    F = np.array([np.interp(be, ex, c) for c in F.T]).T
    return np.diff(np.diff(F, axis=0), axis=1)


def barrier_run(args):
    reading, in_flight, n0, seed, track = args
    b0, w, L = BAR["b0"], BAR["w"], BAR["L"]
    V = lambda x: b0 * np.exp(-x * x / (2 * w * w))
    dV = lambda x: -x / (w * w) * V(x)
    cell, dt = (0.25, 0.0625), 0.02
    box = ((-L, L), (-3.0, 3.0))
    xe, pe = (np.arange(b[0], b[1] + 1e-9, h) for b, h in zip(box, cell))
    G = flux_kernel(V, dV, 0.5 * (xe[1:] + xe[:-1]), len(pe) - 1, cell[1], 20.0 if in_flight else 0.0,
                    in_flight, dt if reading == "A" else 0.0)
    piW = lambda x, p: np.exp(-(x - BAR["x0"]) ** 2 / (2 * BAR["s"] ** 2) - 2 * BAR["s"] ** 2 * (p - BAR["p0"]) ** 2)
    x, p, sg = fill(np.random.default_rng(seed), piW, lambda x, p: abs(p) < 2.5, xe, pe, n0)
    if track:                                   # the followed worlds go first, the same in A and B
        r = np.random.default_rng(5)
        sel = np.flatnonzero((abs(x - BAR["x0"]) < 3.2) & (abs(p - BAR["p0"]) < 0.5))
        sel = r.permutation(sel)[:track]
        o = np.r_[sel, np.delete(np.arange(x.size), sel)]
        x, p, sg = x[o], p[o], sg[o]
    start = (x[:track].copy(), p[:track].copy(), sg[:track].copy())
    run = ParityWorlds(x, p, sg, n0, (0, 0, 1, b0 if in_flight else 0, w), G, box, cell, reading,
                       period=L, seed=seed + 500_000)
    rec = run.run(BAR["t"], dt, track)
    be = np.linspace(-L, L, 105)
    h = np.histogram(run.x, be, weights=run.sg.astype(float))[0] / n0
    return run.sg[run.x > 0].sum() / n0, h, run.count / n0, x.size / n0, start, rec


def well_run(args):
    reading, in_flight, n0, seed, times = args
    om, v1, k = WELL["om"], WELL["v1"], WELL["k"]
    cell, dt = (0.25, 0.125), 0.02
    box = ((-12.0, 12.0), (-5.0, 5.0))
    xe, pe = (np.arange(b[0], b[1] + 1e-9, h) for b, h in zip(box, cell))
    G = flux_kernel(lambda x: v1 * np.sin(k * x), lambda x: v1 * k * np.cos(k * x),
                    0.5 * (xe[1:] + xe[:-1]), len(pe) - 1, cell[1], 10.0, in_flight,
                    dt if reading == "A" else 0.0)
    s = WELL["s"]
    piW = lambda x, p: np.exp(-(x - WELL["x0"]) ** 2 / (2 * s * s) - 2 * s * s * p * p)
    energy = lambda x, p: 0.5 * p * p + 0.5 * om ** 2 * x * x + (v1 * np.sin(k * x) if in_flight else 0)
    x, p, sg = fill(np.random.default_rng(seed), piW, lambda x, p: energy(x, p) < WELL["e"], xe, pe, n0)
    run = ParityWorlds(x, p, sg, n0, (om ** 2, v1 if in_flight else 0, k, 0, 1), G, box, cell, reading,
                       seed=seed + 500_000)
    out, t0 = [], 0.0
    for t in times:
        run.run(t - t0, dt)
        t0 = t
        out.append(np.histogram2d(run.x, run.p, (xe, pe), weights=run.sg.astype(float))[0] / n0)
    inner = np.histogram2d(run.x, run.p, (np.linspace(-5, 5, 21), np.linspace(-2, 2, 17)))[0]
    return np.array(out), run.count / n0, x.size / n0, inner


def pool_map(fn, jobs, n):
    if n <= 1:
        return [fn(j) for j in jobs]
    with get_context("spawn").Pool(n) as pool:
        return pool.map(fn, jobs, chunksize=1)


VERSIONS = (("B", True, "B, classical force in flight  "), ("B", False, "B, whole force by push        "),
            ("A", True, "A, classical force in flight  "), ("A", False, "A, whole force by exchange    "))


def barrier_exact():
    b0, w, s = BAR["b0"], BAR["w"], BAR["s"]
    x, f = schroedinger(lambda x: b0 * np.exp(-x * x / (2 * w * w)),
                        lambda x: np.exp(-(x - BAR["x0"]) ** 2 / (4 * s * s) + 1j * BAR["p0"] * x),
                        60.0, 2048, (BAR["t"],))
    rho, dx = abs(f[BAR["t"]]) ** 2, x[1] - x[0]
    T = rho[x > 0].sum() * dx + 0.5 * rho[1024] * dx
    be = np.linspace(-BAR["L"], BAR["L"], 105)
    return T, be, np.diff(np.interp(be, np.append(x - dx / 2, x[-1] + dx / 2), np.append(0, np.cumsum(rho) * dx)))


def newton_barrier(be, n=400_000):
    rng = np.random.default_rng(0)
    x, p = rng.normal(BAR["x0"], BAR["s"], n), rng.normal(BAR["p0"], 0.5 / BAR["s"], n)
    w = BAR["w"]
    for _ in range(1400):
        x += 0.005 * p
        p += 0.01 * x / w ** 2 * BAR["b0"] * np.exp(-x * x / (2 * w * w))
        x += 0.005 * p
    return (x > 0).mean(), np.histogram(x, be)[0] / n


def part_c(jobs, quick):
    banner("Part C: a Gaussian barrier (height 0.75, width 0.5; t = 14)")
    T0, be, R = barrier_exact()
    Tn, Hn = newton_barrier(be)
    print(f"  exact transmission {T0:.4f}; Newton alone {Tn:.4f}")
    n0, out = 1e4, {"be": be, "R": R, "newton": Hn}
    for q, (reading, fl, lab) in enumerate(VERSIONS):
        S = 2 if quick else (16 if reading == "B" else 8)
        t0 = time.time()
        res = pool_map(barrier_run, [(reading, fl, n0, SEEDS["C"] + 100 * q + i, 0) for i in range(S)], jobs)
        T = np.array([r[0] for r in res])
        H = np.array([r[1] for r in res])
        c = np.mean([r[2] for r in res], 0)
        print(f"  {lab}: T = {T.mean():.4f} +- {T.std(ddof=1) / S ** .5:.4f} ({S} runs, spread of one "
              f"{T.std(ddof=1):.3f}); worlds {res[0][3]:.0f} N0; L1 of the mean density {abs(H.mean(0) - R).sum():.3f}; "
              + (f"exchanges {c[0]:.1f} N0, blocked {c[1] / (c[0] + c[1]):.1%}" if reading == "A"
                 else f"floored {c[1] / c[0]:.0e} of the kicks") + f" [{time.time() - t0:.0f} s]", flush=True)
        out[f"H_{reading}{int(fl)}"], out[f"T_{reading}{int(fl)}"] = H, T
    np.savez(output_path("signs_as_parities_barrier.npz"), **out)


def well_exact(times):
    om, v1, k, s = WELL["om"], WELL["v1"], WELL["k"], WELL["s"]
    x, f = schroedinger(lambda x: 0.5 * om ** 2 * x * x + v1 * np.sin(k * x),
                        lambda x: np.exp(-(x - WELL["x0"]) ** 2 / (4 * s * s)), 20.0, 640, times)
    xe, pe = np.arange(-12, 12.001, 0.25), np.arange(-5, 5.001, 0.125)
    return xe, pe, np.array([wigner_cells(x, f[t], xe, pe) for t in times])


def part_d(jobs, quick):
    banner("Part D: the anharmonic well (omega = 0.4, V1 = 0.5, k = 1), N0 = 2e4")
    times = (6.0, 12.0, 24.0)
    xe, pe, R = well_exact(times)
    n2 = (R ** 2).sum((1, 2))
    n0, out = 2e4, {"xe": xe, "pe": pe, "R": R, "times": np.array(times)}
    print("  at t = 6, 12, 24")
    for q, (reading, fl, lab) in enumerate(VERSIONS):
        S = 2 if quick else (8 if reading == "B" else 4)
        t0 = time.time()
        res = pool_map(well_run, [(reading, fl, n0, SEEDS["D"] + 100 * q + i, times) for i in range(S)], jobs)
        H = np.array([r[0] for r in res])
        pur, err = [], []
        for k in range(3):
            g = np.einsum("aij,bij->ab", H[:, k], H[:, k]) / n2[k]
            off = lambda idx: (g[np.ix_(idx, idx)].sum() - np.trace(g[np.ix_(idx, idx)])) / (len(idx) * (len(idx) - 1))
            allidx = np.arange(S)
            pur.append(off(allidx))
            jk = np.array([off(np.delete(allidx, i)) for i in range(S)]) if S > 2 else np.zeros(1)
            err.append(np.sqrt((S - 1) / S * ((jk - jk.mean()) ** 2).sum()))
        ov = (H * R).sum((2, 3)) / n2
        print(f"  {lab}: purity/exact " + ", ".join(f"{a:.3f} +- {b:.3f}" for a, b in zip(pur, err))
              + "; overlap with exact " + ", ".join(f"{a:.3f}" for a in ov.mean(0))
              + f" ({S} runs, {res[0][2]:.0f} N0 worlds) [{time.time() - t0:.0f} s]", flush=True)
        out[f"H_{reading}{int(fl)}"], out[f"pur_{reading}{int(fl)}"] = H.mean(0), np.array(pur)
        if reading == "B":
            c = np.concatenate([r[3].ravel() for r in res])
            m = n0 / np.pi * 0.5 * 0.25
            print(f"      worlds per 0.5 x 0.25 patch at t = 24: mean {c.mean() / m:.4f} of the start, "
                  f"spread {c.std() / m:.1%} (independent throws {m ** -.5:.1%})")
    np.savez(output_path("signs_as_parities_well.npz"), **out)


def part_e(jobs, quick):
    banner("Part E: the barrier with few worlds, reading B")
    T0 = barrier_exact()[0]
    print(f"  cells 0.25 x 0.0625; exact {T0:.4f}")
    for q, (fl, lab) in enumerate(((True, "classical force in flight"), (False, "whole force by push      "))):
        for k, (n0, S) in enumerate(((1e3, 60), (3e3, 40), (4e4, 12))):
            if quick:
                S = 2
            if n0 > 1e4 and quick:
                continue
            t0 = time.time()
            res = pool_map(barrier_run, [("B", fl, n0, SEEDS["E"] + 1000 * q + 100 * k + i, 0) for i in range(S)], jobs)
            T = np.array([r[0] for r in res])
            print(f"  {lab}: {n0 * 0.25 * 0.0625 / np.pi:5.0f} worlds per cell, {S} runs: "
                  f"T = {T.mean():.4f} +- {T.std(ddof=1) / S ** .5:.4f} [{time.time() - t0:.0f} s]", flush=True)


def part_f(jobs):
    banner("Part F: 4000 worlds followed through the barrier (N0 = 2e4, classical force in flight)")
    res = pool_map(barrier_run, [(r, True, 2e4, SEEDS["F"], 4000) for r in "AB"], jobs)
    (x0, p0, s0), A, B = res[0][4], res[0][5], res[1][5]
    newton, quantum = A[:, -1, 0] > 0, B[:, -1, 0] > 0
    for s, lab in ((1, "yes"), (-1, "no ")):
        k = s0 == s
        print(f"  {lab} worlds ({k.sum()}): cross under Newton {newton[k].mean():.1%}, with permanent signs "
              f"{quantum[k].mean():.1%}; cross only then: {(quantum & ~newton)[k].sum()}, "
              f"only under Newton: {(newton & ~quantum)[k].sum()}")
    flips = (np.diff(A[:, :, 2], axis=1) != 0).sum(1)
    print(f"  reading A: exchanges per followed world, mean {flips.mean():.1f}")
    np.savez(output_path("signs_as_parities_tracks.npz"), x0=x0, p0=p0, s0=s0,
             A=A.astype(np.float32), B=B.astype(np.float32))


def smooth_run(args):
    in_flight, cell, m = args
    t0 = time.time()
    b0, w, L, s = BAR["b0"], BAR["w"], BAR["L"], BAR["s"]
    V = lambda x: b0 * np.exp(-x * x / (2 * w * w))
    dV = lambda x: -x / (w * w) * V(x)
    box = ((-L, L), (-3.0, 3.0))
    xe, pe = (np.arange(b[0], b[1] + 1e-9, h) for b, h in zip(box, cell))
    G = flux_kernel(V, dV, 0.5 * (xe[1:] + xe[:-1]), len(pe) - 1, cell[1], 20.0 if in_flight else 0.0, in_flight)
    piW = lambda x, p: np.exp(-(x - BAR["x0"]) ** 2 / (2 * s * s) - 2 * s * s * (p - BAR["p0"]) ** 2)
    x, p, sg, wt, n0 = lattice(piW, L, 2.5, 0.25 / m, 0.0625 / m)
    run = ParityWorlds(x, p, sg, n0, (0, 0, 1, b0 if in_flight else 0, w), G, box, cell, "B", period=L, weight=wt)
    run.run(BAR["t"], 0.02)
    return wt[run.x > 0].sum() / n0, time.time() - t0


def part_h(jobs, quick):
    banner("Part H: reading B at the barrier without noise (weighted lattice)")
    print(f"  exact {barrier_exact()[0]:.4f}; points per 0.25 x 0.0625 in brackets")
    todo = [(fl, (0.25 / k, 0.0625 / k), m) for fl in (False, True) for k in (1, 2, 4) for m in ((6,) if quick else (6, 12))]
    for (fl, cell, m), (T, sec) in zip(todo, pool_map(smooth_run, todo, jobs)):
        print(f"  {'classical force in flight' if fl else 'whole force by push      '}: cells {cell[0]:g} x {cell[1]:g} "
              f"({m} x {m}): T = {T:.4f} [{sec:.0f} s]")


# ---------------------------------------------------------------- Part G: figures
# ---------------------------------------------------------------- Part I
def well_levels(V, half=16.0, n=1601):
    """Levels of p^2/2 + V on a grid (sinc functions, dense diagonalisation)."""
    x = np.linspace(-half, half, n)
    dx = x[1] - x[0]
    d = np.arange(n)[:, None] - np.arange(n)[None, :]
    with np.errstate(divide="ignore", invalid="ignore"):
        T = np.where(d == 0, np.pi ** 2 / 3, 2.0 * (-1.0) ** d / d ** 2.0) / (2 * dx * dx)
    e, v = np.linalg.eigh(T + np.diag(V(x)))
    return x, e, v


def level_chances(well, psi, X, P):
    """Royer's method 2: kick by -P, switch on the well with its bottom at X, read the level."""
    x, _, v = well
    return abs(v.T @ (np.exp(-1j * P * x) * psi(x + X) * np.sqrt(x[1] - x[0]))) ** 2


def slit_pairs(psi, X, P, Y):
    """Chances per half-separation Y >= 0 of the two-slit counts, plain and with a half-wave plate."""
    a, b = np.exp(-1j * P * Y) * psi(X + Y), np.exp(1j * P * Y) * psi(X - Y)
    return 0.5 * abs(a + b) ** 2, 0.5 * abs(a - b) ** 2


def part_i():
    banner("Part I: Royer's experiment on the zero-gap state")
    wells = {"harmonic, omega = 1": well_levels(lambda x: 0.5 * x * x),
             "harmonic, omega = 2": well_levels(lambda x: 2.0 * x * x),
             "quartic, x^4/4": well_levels(lambda x: 0.25 * x ** 4)}
    cases = (("theta = 0,    middle of the gap, P = 0       ", 0.0, 0.0, 0.0),
             ("theta = pi/2, middle of the gap, P = pi hbar/4d", 0.0, np.pi / (4 * D), np.pi / 2),
             ("theta = pi/2, centre of one pulse, P = 0      ", D, 0.0, np.pi / 2),
             ("theta = pi/2, X = 0.4 a, P = 1.1 hbar/a       ", 0.4, 1.1, np.pi / 2))
    print("  I1 chance of level 0, of an even level, of an odd level:")
    for lab, X, P, th in cases:
        print(f"     {lab}: (h/2) W = {np.pi * float(wigner(X, P, th)):+.4f}")
        for name, w in wells.items():
            q = level_chances(w, lambda u: psi_init(u, th), X, P)
            print(f"         {name:20s}: {q[0]:.4f}, {q[::2].sum():.4f}, {q[1::2].sum():.4f}; "
                  f"even - odd = {q[::2].sum() - q[1::2].sum():+.4f}")
    x, e, v = wells["harmonic, omega = 1"]
    f = psi_init(x) * np.sqrt(x[1] - x[0])
    g = v @ (np.exp(-1j * np.pi * e) * (v.T @ f))
    print(f"  I2 half a period of the harmonic well against -i times the half turn: {abs(g + 1j * f[::-1]).max():.0e}"
          " (grid edge)")
    Y = np.linspace(0, 8, 80001)
    wt = np.full(Y.size, Y[1] - Y[0])
    wt[[0, -1]] *= 0.5
    err = 0.0
    for lab, X, P, th in cases:
        yes, no = (float((c * wt).sum()) for c in slit_pairs(lambda u: psi_init(u, th), X, P, Y))
        W = np.pi * float(wigner(X, P, th))
        err = max(err, abs(yes - (1 + W) / 2), abs(no - (1 - W) / 2))
    print(f"  I3 two slits at X -+ Y seen at momentum P, summed over Y: distance from p+ and p- {err:.0e}")

    X_, P_ = np.linspace(-4, 4, 801), np.linspace(-60, 60, 12001)
    XX, PP = np.meshgrid(X_, P_, indexing="ij")
    dA = (X_[1] - X_[0]) * (P_[1] - P_[0])
    mixture = lambda x, p: 0.5 * (wigner0(x - D, p) + wigner0(x + D, p))
    print("  I4 strength of the vote (p+ - p-)^2 at a point, and h int W(z) W(opposite z) dz about it:")
    for name, W in (("superposition", wigner), ("mixture of the two pulses", mixture)):
        A = W(XX, PP)
        row = [((np.pi * float(W(a, b))) ** 2, 2 * np.pi * (A * W(2 * a - XX, 2 * b - PP)).sum() * dA)
               for a, b in ((0.0, np.pi / (4 * D)), (D, 0.0), (0.4, 1.1))]
        print(f"     {name:26s}: " + "; ".join(f"{u:.4f}, {w:.4f}" for u, w in row))

    rng, n0, b, lx, lp = np.random.default_rng(2), 1e6, np.pi / (4 * D), 3.6, 10.0
    left, pairs, net = rng.poisson(n0 / np.pi * 2 * lx * lp), 0, 0
    while left > 0:                               # one world of each pair in x > 0, its partner opposite
        m = min(left, 2_000_000)
        u, w = rng.uniform(0, lx, m), rng.uniform(-lp, lp, m)
        s1 = np.where(rng.random(m) < 0.5 * (1 + np.pi * wigner(u, b + w)), 1, -1)
        s2 = np.where(rng.random(m) < 0.5 * (1 + np.pi * wigner(-u, b - w)), 1, -1)
        net, pairs, left = net + int((s1 * s2).sum()), pairs + m, left - m
    print(f"  I5 superposition, {pairs:,} pairs of worlds opposite about (0, pi hbar/4d), N0 = {n0:g}: "
          f"4 (agree - disagree)/N0 = {4 * net / n0:.3f} +- {4 * pairs ** 0.5 / n0:.3f}; "
          f"(p+ - p-)^2 = {(np.pi * float(wigner(0.0, b))) ** 2:.3f}")


def style():
    plt.rcParams.update({
        "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlesize": 10.5, "axes.titlelocation": "left", "axes.axisbelow": True})


def fig_mirror():
    fig, ax = plt.subplots(1, 4, figsize=(13.5, 3.5), constrained_layout=True)
    a = ax[0]
    a.set(xlim=(-1, 9), ylim=(-1, 7), xlabel="position", ylabel="momentum",
          title="(a) Turn the state half a turn\nabout the point $(X,P)$", xticks=[], yticks=[])
    a.add_patch(Ellipse((2, 4.6), 2.6, 1.3, angle=25, fc=YES, alpha=0.55))
    a.add_patch(Ellipse((6, 1.4), 2.6, 1.3, angle=25, fc="none", ec=INK, ls="--", lw=1.5))
    a.plot([4], [3], "o", color=INK, ms=7)
    a.text(4.3, 3.15, "$(X,P)$")
    a.add_patch(FancyArrowPatch((2.9, 5.0), (6.9, 2.0), connectionstyle="arc3,rad=-.55",
                                arrowstyle="-|>", mutation_scale=14, color=MUTED, lw=1.4))
    a.text(1.0, 3.35, r"$\psi$", color=YES, fontsize=12)
    a.text(6.4, 0.1, r"turned $\psi$")
    x = np.linspace(-5, 5, 2001)

    def pan(a, f, X, title, label):
        r = f(2 * X - x)
        a.axhline(0, color=GRID, lw=1)
        a.axvline(X, color=MUTED, lw=1, ls=":")
        a.plot(x, f(x), color=YES, lw=2.4, label=r"$\psi$")
        a.plot(x, r, color=INK, lw=1.6, ls="--", label=r"turned $\psi$")
        a.plot([X], [0], "o", color=INK, ms=6)
        a.set(title=title, xlabel="position $x/a$", ylim=(-1.5, 1.25), xlim=(-5, 5), yticks=[])
        a.spines["left"].set_visible(False)
        a.text(0, -1.45, label, ha="center", va="bottom", bbox=dict(fc="white", ec="none", pad=1.5))

    two = lambda s: (lambda u: (psi0(u + D) + s * psi0(u - D)) / np.sqrt(2))
    pan(ax[1], two(1), 0, "(b) Middle of the gap, pulses in phase:\nthe same", "all yes: $p_+=1$, $W=+2/h$")
    pan(ax[2], two(-1), 0, "(c) Middle of the gap, opposite phase:\nreversed", "all no: $p_-=1$, $W=-2/h$")
    pan(ax[3], lambda u: psi0(u + 3), 0, "(d) A point with something on one\nside only: no overlap",
        r"half and half: $p_\pm=1/2$, $W=0$")
    ax[1].legend(frameon=False, fontsize=9, loc="upper center", ncol=2, bbox_to_anchor=(0.5, 1.03))
    save_fig(fig, "signs_as_parities_mirror.png")


def fig_well():
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.0), constrained_layout=True, width_ratios=(1, 1.1, 1.1))
    a = ax[0]
    u = np.linspace(-3.9, 3.9, 400)
    a.plot(u, 0.5 * u * u, color=INK, lw=1.8)
    for n in range(7):
        r = np.sqrt(2 * n + 1)
        c = NO if n % 2 else YES
        a.plot([-r, r], [n + 0.5] * 2, color=c, lw=2.4, ls="--" if n % 2 else "-")
        a.text(r + 0.25, n + 0.5, f"{n}  {'no' if n % 2 else 'yes'}", va="center", fontsize=9.5)
    a.set(xlim=(-4.6, 5.4), ylim=(-0.6, 7.9), yticks=[], xticks=[0], xticklabels=["$X$"],
          title="(a) Kick by $-P$, switch on a well at $X$,\nread the level")
    a.spines["left"].set_visible(False)

    a = ax[1]
    w = well_levels(lambda x: 0.5 * x * x)
    n = np.arange(24)
    for th, sgn, col, lab in ((0.0, 1, YES, "pulses in phase: even levels only"),
                              (np.pi, -1, NO, "opposite phase: odd levels only")):
        q = level_chances(w, lambda z: psi_init(z, th), 0.0, 0.0)[:24]
        a.bar(n, sgn * q, color=col, width=0.7)
        a.text(23.5, sgn * 0.5, lab, ha="right", va="center", fontsize=9.5)
    a.axhline(0, color=INK, lw=0.8)
    a.set(xlabel="level $n$", ylabel="chance of the level", ylim=(-0.75, 0.75),
          title="(b) The zero-gap state,\nabout the middle of the gap")
    a.yaxis.set_major_formatter(lambda y, _: f"{abs(y):.1f}")

    a = ax[2]
    P = np.linspace(-5, 5, 401)
    husimi = np.array([level_chances(w, lambda z: psi_init(z, 0.0), 0.0, p)[0] for p in P])
    a.axhline(0, color=GRID, lw=1)
    a.plot(P, np.pi * wigner(0.0, P, 0.0), color=YES, lw=2.2)
    a.plot(P, husimi, color=INK, lw=1.8, ls="--")
    a.text(1.0, 0.86, "all levels, even minus odd:\n$p_+-p_-=(h/2)\\,W$", color=INK, fontsize=9.5, va="center")
    a.annotate("level 0 only:\nblurred, never negative", (-2.6, 0.0), (-4.9, -0.72), fontsize=9.5, va="center",
               arrowprops=dict(arrowstyle="-", color=MUTED))
    a.set(xlabel=r"momentum $P\,a/\hbar$, at the middle of the gap", ylim=(-1.05, 1.1),
          title="(c) What the well records\nacross the gap")
    save_fig(fig, "signs_as_parities_well.png")


def fig_slits():
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.0), constrained_layout=True, width_ratios=(1.25, 1))
    a = ax[0]
    a.set(xlim=(0, 14), ylim=(-4.2, 4.4))
    a.axis("off")
    a.set_title("(a) Two slits, the same distance $Y$ either side of $X$")
    a.text(0.1, 0, "state $\\psi$", va="center", fontsize=11)
    for y in (-0.5, 0, 0.5):
        a.add_patch(FancyArrowPatch((1.7, y), (3.0, y), arrowstyle="-|>", mutation_scale=11, color=INK, lw=1.3))
    for lo, hi in ((-3.6, -2.0), (-1.6, 1.6), (2.0, 3.6)):
        a.add_patch(Rectangle((4.0, lo), 0.22, hi - lo, fc=INK, ec="none"))
    a.plot([3.4, 5.0], [0, 0], color=MUTED, ls=":", lw=1.2)
    a.text(3.3, 0, "$X$", va="center", ha="right")
    for y, t in ((1.8, "$X+Y$"), (-1.8, "$X-Y$")):
        a.text(3.75, y, t, va="center", ha="right")
        a.add_patch(FancyArrowPatch((4.35, y), (9.6, 0.12 * np.sign(y)), arrowstyle="-", color=MUTED, lw=1.4))
    a.add_patch(Rectangle((4.55, -2.15), 0.3, 0.75, fc=NO, ec=INK, lw=0.8, alpha=0.85))
    a.text(4.75, -2.95, "nothing, or a\nhalf-wave plate", ha="left", va="center", fontsize=9.5)
    a.plot([9.9], [0], "s", color=INK, ms=11)
    a.text(10.3, 0, "far detector in the\ndirection of momentum $P$", va="center", fontsize=9.5)
    a.text(8.2, 2.7, "nothing in the way:  yes", color=INK, fontsize=10.5)
    a.plot([7.7], [2.8], "o", color=YES, ms=9)
    a.text(8.2, 1.9, "with the plate:  no", color=INK, fontsize=10.5)
    a.plot([7.7], [2.0], "o", color=NO, ms=9)

    a = ax[1]
    Y = np.linspace(0, 6.2, 1500)
    yes, no = slit_pairs(psi_init, D, 0.0, Y)
    a.plot(Y, yes, color=YES, lw=2.4)
    a.plot(Y, no, color=NO, lw=2.2, ls="--")
    a.annotate("both slits on the same pulse:\nall yes", (0.4, 0.57), (1.2, 0.95), fontsize=9.5, va="center",
               arrowprops=dict(arrowstyle="-", color=MUTED))
    a.annotate("one slit on the far pulse,\nthe other on nothing:\nyes and no alike", (2 * D, 0.33), (3.1, 0.68),
               fontsize=9.5, va="center", arrowprops=dict(arrowstyle="-", color=MUTED))
    a.set(xlabel="half the distance between the slits, $Y/a$", ylabel="chance per unit $Y$", xlim=(0, 6.2), ylim=(-0.03, 1.4),
          title="(b) About the centre of one pulse, $P=0$:\nyes 0.75, no 0.25 in all")
    save_fig(fig, "signs_as_parities_slits.png")


def fig_midpoints():
    fig, ax = plt.subplots(1, 2, figsize=(11.5, 4.3), constrained_layout=True)
    x, p = np.linspace(-3.6, 3.6, 500), np.linspace(-7, 7, 500)
    a = ax[0]
    im = a.pcolormesh(x, p, 0.5 * (1 + np.pi * wigner(x[None, :], p[:, None])), cmap=CMAP, vmin=0, vmax=1,
                      shading="auto", rasterized=True)
    a.set(xlabel="position $X/a$", ylabel=r"momentum $P\,a/\hbar$",
          title="(a) Two positions $2d$ apart (the zero-gap state):\nstripes at the midpoint, one after another in momentum")
    a.annotate("", (-D, -5.6), (D, -5.6), arrowprops=dict(arrowstyle="<->", color=INK))
    a.text(0, -6.5, "$2d$", ha="center")
    Q, sg, c = 6.0, 1.5, 1.0
    x, p = np.linspace(-4.5, 4.5, 700), np.linspace(-2.2, 8.2, 500)
    X, P = np.meshgrid(x, p)
    env = np.exp(-X ** 2 / (2 * sg ** 2))
    W = env * (np.exp(-2 * sg ** 2 * P ** 2) + c * c * np.exp(-2 * sg ** 2 * (P - Q) ** 2)
               + 2 * c * np.exp(-2 * sg ** 2 * (P - Q / 2) ** 2) * np.cos(Q * X)) / (1 + c * c)
    a = ax[1]
    a.pcolormesh(x, p, 0.5 * (1 + W), cmap=CMAP, vmin=0, vmax=1, shading="auto", rasterized=True)
    a.set(xlabel="position $X$", ylabel="momentum $P$",
          title="(b) Two momenta $Q$ apart: stripes at the midpoint $Q/2$,\none after another in position")
    a.annotate("", (3.9, 0), (3.9, Q), arrowprops=dict(arrowstyle="<->", color=INK))
    a.text(4.05, Q / 2, "$Q$", va="center")
    a.text(-4.4, Q / 2, "$Q/2$", va="center")
    cb = fig.colorbar(im, ax=ax, pad=0.015, shrink=0.9)
    cb.set_label("$p_+$, the chance of 'yes'")
    cb.outline.set_visible(False)
    save_fig(fig, "signs_as_parities_midpoints.png")


def fig_sorter():
    fig, a = plt.subplots(figsize=(10.5, 3.5), constrained_layout=True)
    a.set(xlim=(0, 21), ylim=(0, 7))
    a.axis("off")
    arrow = lambda p, q, c=INK, **k: a.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=14, color=c, lw=1.6, **k))

    def box(x, y, w, h, t):
        a.add_patch(Rectangle((x, y), w, h, fc="white", ec=INK, lw=1.3))
        a.text(x + w / 2, y + h / 2, t, ha="center", va="center", fontsize=9.5)
    a.text(0.1, 3.5, "light in\nstate $\\psi$", va="center")
    arrow((2.0, 3.5), (2.8, 3.5))
    box(2.8, 2.6, 3.2, 1.8, "shift and tilt:\nputs $(X,P)$\nat the origin")
    arrow((6.0, 3.5), (6.9, 3.5))
    box(6.9, 2.6, 1.7, 1.8, "split\nin two")
    arrow((8.6, 4.1), (9.7, 5.2))
    arrow((8.6, 2.9), (9.7, 1.8))
    box(9.7, 4.6, 2.7, 1.3, "left alone")
    box(9.7, 1.1, 2.7, 1.3, "turned over")
    arrow((12.4, 5.2), (13.5, 4.1))
    arrow((12.4, 1.8), (13.5, 2.9))
    box(13.5, 2.6, 1.9, 1.8, "recombine")
    arrow((15.4, 4.0), (16.5, 5.2), YES)
    arrow((15.4, 3.0), (16.5, 1.8), NO)
    a.text(16.7, 5.2, "even part: 'yes' counter\n$N_+ \\propto \\|\\psi^+\\|^2$", va="center", color=INK)
    a.text(16.7, 1.8, "odd part: 'no' counter\n$N_- \\propto \\|\\psi^-\\|^2$", va="center", color=INK)
    a.text(16.7, 3.5, "$W=\\frac{2}{h}\\,\\frac{N_+-N_-}{N_++N_-}$", va="center", fontsize=12)
    save_fig(fig, "signs_as_parities_sorter.png")


def fig_model():
    rng = np.random.default_rng(4)
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9), constrained_layout=True, gridspec_kw=dict(width_ratios=[1.35, 1, 1.35]))
    a = ax[0]
    for c, (p, t) in enumerate(((0.5, "W = 0"), (0.88, "W > 0"), (0.12, "W < 0"))):
        n = 64
        q = (np.stack(np.meshgrid(np.arange(8), np.arange(8)), -1).reshape(-1, 2) + 0.5 + 0.64 * (rng.random((n, 2)) - 0.5)) / 8
        s = np.zeros(n, bool)
        s[rng.permutation(n)[:round(p * n)]] = True
        a.add_patch(Rectangle((c * 1.12, 0), 1, 1, fc="none", ec=GRID))
        a.plot(q[s, 0] + c * 1.12, q[s, 1], "o", color=YES, ms=5.2)
        a.plot(q[~s, 0] + c * 1.12, q[~s, 1], "o", mfc="white", mec=NO, mew=1.6, ms=5)
        a.text(c * 1.12 + 0.5, -0.05, f"${t}$\n{s.sum()} yes, {n - s.sum()} no", ha="center", va="top")
    a.set(xlim=(-0.03, 3.28), ylim=(-0.3, 1.05), title="(a) Three small regions of phase space:\nthe same number of worlds in each")
    a.set_aspect("equal")
    a.axis("off")

    def column(a, x, top, bottom):
        for y, s in ((1.0, top), (0.0, bottom)):
            a.add_patch(Rectangle((x - 0.42, y + 0.04), 0.84, 0.92, fc="none", ec=GRID, lw=1.2))
            for k, v in enumerate(s):
                a.plot([x - 0.24 + 0.24 * (k % 3)], [y + 0.28 + 0.44 * (k // 3)], "o", color=YES if v else "white",
                       mec=YES if v else NO, mew=1.7, ms=9)
    a = ax[1]
    column(a, 0, [1, 0, 1, 0, 0, 1], [1, 1, 0, 1, 1, 0])
    column(a, 1.5, [1, 1, 1, 0, 0, 1], [1, 0, 0, 1, 1, 0])
    a.add_patch(FancyArrowPatch((0.52, 1), (0.98, 1), arrowstyle="-|>", mutation_scale=16, color=INK))
    a.text(-0.62, 1.5, "receiver", rotation=90, va="center", ha="center", color=MUTED)
    a.text(-0.62, 0.5, "donor", rotation=90, va="center", ha="center", color=MUTED)
    for x, y in ((0, 1.28), (0, 0.28), (1.5, 1.28), (1.5, 0.28)):
        a.plot([x], [y], "o", ms=17, mfc="none", mec=INK, mew=1.1)
    a.text(0.75, -0.1, "donor: 4 yes, then 3;  receiver: 3 yes, then 4", ha="center", va="top", fontsize=9.5)
    a.set(xlim=(-0.8, 2.1), ylim=(-0.3, 2.1), title="(b) The push: two neighbours in momentum,\nat one position, exchange signs")
    a.axis("off")
    a = ax[2]
    t = np.linspace(0, 1, 200)
    dash = (0, (2, 1))
    for y0, s in ((1.55, (1, 0)), (0.45, (0, 1))):
        for h, v in ((t < 0.5, s[0]), (t >= 0.5, s[1])):
            a.plot(t[h], np.full(h.sum(), y0), color=YES if v else NO, lw=3, ls="-" if v else dash)
    a.plot([0.5, 0.5], [0.52, 1.48], color=INK, lw=1, ls=":")
    a.text(0.5, 0.13, "Reading A: paths classical,\nsigns change", ha="center", va="top")
    a.plot(1.3 + t, 0.45 + t ** 1.5, color=YES, lw=3, label="yes (positon)")
    a.plot(1.3 + t, 1.55 - t ** 1.5, color=NO, lw=3, ls=dash, label="no (negaton)")
    a.text(1.8, 0.13, "Reading B: signs permanent,\npaths bend", ha="center", va="top")
    a.text(0, 1.72, "momentum against time", color=MUTED, fontsize=9.5)
    a.legend(frameon=False, loc="upper right", fontsize=9.5, bbox_to_anchor=(1.02, 1.06))
    a.set(xlim=(-0.05, 2.4), ylim=(-0.4, 1.95), title="(c) The same change of $W$, read in two ways")
    a.axis("off")
    save_fig(fig, "signs_as_parities_model.png")


def fig_free():
    z = np.load(output_path("signs_as_parities_free.npz"))
    be = z["be"]
    fine = np.linspace(-X_VIEW, X_VIEW, 1601)
    fig, ax = plt.subplots(2, 3, figsize=(13.2, 7), constrained_layout=True, gridspec_kw=dict(width_ratios=[1.15, 1, 1]))
    for r, t in enumerate((0.0, T_FREE)):
        a = ax[r, 0]
        im = a.pcolormesh(z["bx"], z["bp"], z[f"frac{t:g}"].T, cmap=CMAP, vmin=0, vmax=1, rasterized=True)
        cb = fig.colorbar(im, ax=a, pad=0.015, shrink=0.9)
        cb.set_label("fraction of worlds saying yes")
        cb.outline.set_visible(False)
        a.set(xlabel="position $X/a$", ylabel=r"momentum $P\,a/\hbar$",
              title="(a) t = 0: the signs as dealt" if r == 0 else f"(d) t = {t:g}: every world has moved by $Pt$, same sign")
        yes, no = z[f"yes{t:g}"], z[f"no{t:g}"]
        a = ax[r, 1]
        a.stairs(baseline=None, values=yes, edges=be, color=YES, lw=1.8, label="yes")
        a.stairs(baseline=None, values=no, edges=be, color=NO, lw=1.8, label="no")
        a.set(ylim=(0, 2.6), xlim=(-X_VIEW, X_VIEW), xlabel="position $X/a$", ylabel="worlds per $N_0$, per unit $X$",
              title=("(b)" if r == 0 else "(e)") + " The two counts")
        a.grid(color=GRID, lw=0.7)
        a.legend(frameon=False, loc="lower right")
        a = ax[r, 2]
        a.plot(fine, abs(psi_exact(fine, t)) ** 2, color=INK, lw=1.3, label=r"exact $|\psi|^2$")
        a.stairs(baseline=None, values=yes - no, edges=be, color=YES, lw=2, label="yes minus no")
        if r:
            a.stairs(baseline=None, values=z[f"mix{t:g}"], edges=be, color=MUTED, lw=1.3, ls=":", label="worlds of the gap\ndealt half and half")
        a.set(xlim=(-X_VIEW, X_VIEW), ylim=(-0.06, 0.95) if r == 0 else (-0.04, 0.42), xlabel="position $X/a$",
              title=("(c)" if r == 0 else "(f)") + " The excess is the probability")
        a.grid(color=GRID, lw=0.7)
        a.legend(frameon=False, fontsize=8.5, loc="upper right")
    save_fig(fig, "signs_as_parities_free.png")


def fig_tracks():
    z = np.load(output_path("signs_as_parities_tracks.npz"))
    x0, s0, A, Bt = z["x0"], z["s0"], z["A"], z["B"]
    t = 0.02 * np.arange(1, A.shape[1] + 1)
    newton, quantum = A[:, -1, 0] > 0, Bt[:, -1, 0] > 0
    flips = (np.diff(A[:, :, 2], axis=1) != 0).sum(1)
    ok = (flips >= 2) & (flips <= 4) & (abs(np.diff(Bt[:, :, 1], axis=1)).max(1) < 0.05)
    up = np.flatnonzero((s0 == 1) & quantum & ~newton & ok)
    dn = np.flatnonzero((s0 == -1) & ~quantum & newton & ok)
    up, dn = up[np.argsort(x0[up])], dn[np.argsort(x0[dn])]
    pick = [up[len(up) // 5], up[-1 - len(up) // 5], dn[len(dn) // 5], dn[-1 - len(dn) // 5]]
    dash = (0, (2.2, 1))
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.4), constrained_layout=True, sharey=True)
    for a in ax:
        a.axhspan(-1, 1, color=GRID, alpha=0.75, lw=0, zorder=0)
        a.text(0.25, 0, "barrier", va="center", color=MUTED, fontsize=9.5)
        a.set(xlim=(0, 14), ylim=(-11, 11), xlabel="time $t$")
        a.grid(color=GRID, lw=0.6)
    for i in pick:
        s, X = A[i, :, 2], A[i, :, 0]
        c = np.r_[0, np.flatnonzero(np.diff(s)) + 1, len(s)]
        for u, v in zip(c[:-1], c[1:]):
            w = slice(u, min(v + 1, len(s)))
            ax[0].plot(t[w], X[w], color=YES if s[u] > 0 else NO, lw=2.2, ls="-" if s[u] > 0 else dash)
        ax[0].plot(t[c[1:-1]], X[c[1:-1]], "o", color=INK, ms=4.5, zorder=5)
        ax[1].plot(t, X, color=MUTED, lw=1, ls=":")
        ax[1].plot(t, Bt[i, :, 0], color=YES if s0[i] > 0 else NO, lw=2.2, ls="-" if s0[i] > 0 else dash)
    ax[0].set(ylabel="position $X$", title="(a) Reading A: Newton's paths; signs are exchanged at the dots")
    ax[1].set(title="(b) Reading B: the same four worlds, permanent signs, bent paths")
    ax[1].plot([], [], color=YES, lw=2.2, label="yes (positon)")
    ax[1].plot([], [], color=NO, lw=2.2, ls=dash, label="no (negaton)")
    ax[1].plot([], [], color=MUTED, lw=1, ls=":", label="Newton's path")
    ax[1].legend(frameon=False, fontsize=9, loc="upper left")
    save_fig(fig, "signs_as_parities_tracks.png")


def fig_results():
    b, w = (np.load(output_path(f"signs_as_parities_{n}.npz")) for n in ("barrier", "well"))
    be, R = b["be"], b["R"]
    h = be[1] - be[0]
    half = np.searchsorted(be, 0)
    fig = plt.figure(figsize=(13, 7.4), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.1])
    a = fig.add_subplot(gs[0, 0])
    a.axvspan(-1, 1, color=GRID, alpha=0.75, lw=0, zorder=0)
    H = b["H_B0"]
    a.stairs(baseline=None, values=b["newton"] / h, edges=be, color=MUTED, lw=1.2, ls=":",
             label=f"Newton only: {b['newton'][half:].sum():.3f} transmitted")
    a.stairs(baseline=None, values=H.mean(0) / h, edges=be, color=YES, lw=2,
             label=f"yes minus no, mean of {len(H)} runs: {b['T_B0'].mean():.3f}")
    a.plot(0.5 * (be[1:] + be[:-1]), R / h, color=INK, lw=1.3, label=f"Schrödinger: {R[half:].sum():.3f}")
    a.set(xlim=(-24, 24), ylim=(-0.01, 0.155), xlabel="position $X$", ylabel=r"$|\psi|^2$", title="(a) Barrier at t = 14, reading B")
    a.grid(color=GRID, lw=0.6)
    a.legend(frameon=False, fontsize=9, loc="upper left")
    a = fig.add_subplot(gs[0, 1])
    tt = [0, 6, 12, 24]
    for y, c, l, mk, lab in ((np.r_[1, w["pur_B0"]], YES, "-", "o", "reading B, permanent signs"),
                             ([1, 0.995, 0.904, 0.821], INK, "--", "s", "step 30's rule"),
                             (np.r_[1, w["pur_A1"]], NO, "-", "^", "reading A, exchange"),
                             ([1, 0.966, 0.857, 0.735], MUTED, ":", "v", "parent events")):
        a.plot(tt, y, color=c, ls=l, marker=mk, lw=2, ms=6)
        a.text(24.6, y[-1], lab, va="center", fontsize=9.5)
    a.set(xlim=(0, 35), ylim=(0.7, 1.03), xlabel="time $t$", ylabel="purity / exact", xticks=tt,
          title="(b) Anharmonic well: is the interference kept?")
    a.grid(color=GRID, lw=0.6)
    sub = gs[1, :].subgridspec(1, 2)
    axs = [fig.add_subplot(sub[0, i]) for i in (0, 1)]
    cell = (w["xe"][1] - w["xe"][0]) * (w["pe"][1] - w["pe"][0]) / np.pi
    for a, M, title in zip(axs, (w["R"][2], w["H_B0"][2]), ("(c) The well at t = 24: exact", "(d) Reading B, mean of the runs")):
        im = a.pcolormesh(w["xe"], w["pe"], (M / cell).T, cmap=CMAP, vmin=-0.6, vmax=0.6, rasterized=True)
        a.set(xlim=(-10, 10), ylim=(-4, 4), xlabel="position $X$", ylabel="momentum $P$", title=title)
    cb = fig.colorbar(im, ax=axs, pad=0.01, shrink=0.9)
    cb.set_label("$p_+-p_-$")
    cb.outline.set_visible(False)
    save_fig(fig, "signs_as_parities_results.png")


def part_g():
    banner("Part G: figures")
    style()
    for f in (fig_mirror, fig_well, fig_slits, fig_midpoints, fig_sorter, fig_model):
        f()
    for f, need in ((fig_free, ["free"]), (fig_tracks, ["tracks"]), (fig_results, ["barrier", "well"])):
        if all(os.path.exists(output_path(f"signs_as_parities_{n}.npz")) for n in need):
            f()
        else:
            print(f"  {f.__name__}: skipped, run the part that writes {need} first")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--parts", default="ABCDEFHIG")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    t0 = time.time()
    if "A" in a.parts: part_a()
    if "B" in a.parts: part_b(1e4 if a.quick else 1e5)
    if "C" in a.parts: part_c(a.jobs, a.quick)
    if "D" in a.parts: part_d(a.jobs, a.quick)
    if "E" in a.parts: part_e(a.jobs, a.quick)
    if "F" in a.parts: part_f(a.jobs)
    if "H" in a.parts: part_h(a.jobs, a.quick)
    if "I" in a.parts: part_i()
    if "G" in a.parts: part_g()
    print(f"\n[{time.time() - t0:.0f} s]")


if __name__ == "__main__":
    main()
