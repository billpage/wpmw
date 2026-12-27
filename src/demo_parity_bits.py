#!/usr/bin/env python3
r"""
Worlds as bits: the parity model with one bit per world, and what it says about reading A.

Companion to section 13 of docs/supplement/signs_as_parities.md (labels RP11 to RP16).
hbar = m = 1. Needs numba; Part G needs CuPy and a CUDA GPU, and is skipped without them;
Part I is faster with them.

Parts
  A  (exact to rounding)  the push against the exact propagator of the potential term; the
     conserved integer; the remainder against 1/2; the drift.
  B  one column of the barrier run, step by step: votes, flow, gain, remainder, flips.
  C  (seeds)  step 30's barrier: transmission, by step; without the remainder; by the way the first bits are dealt.
  D  (seeds)  the anharmonic well to t = 48: purity and overlap by lattice, with bits and with a
     real number at each site.
  E  (sampling)  a control: reading A with worlds at free positions, engine of parity_worlds.py unchanged, by cell size.
  F  (seeds)  the double well of study_double_well.py over two tunnelling periods.
  G  the same step on a GPU: equality of the bits, and speed.
  H  figures (reads the .npz files that B, D, E and F wrote).
  I  (seeds)  what the remainder is: whether it makes the flow, and whether it stays with the place or
     drifts with the worlds. Four rules on the barrier, the well and the double well. Uses a GPU if there is one.
  J  (seeds)  two bits for each world, a large and a small answer, in place of a shared remainder: by the size
     of the small answer, by the moment of the trade, and on a ladder where each world counts for itself.

Run:
    WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_parity_bits.py --parts AB
    (--jobs N runs N seeds at a time; --quick uses few seeds and coarse lattices)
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
from matplotlib.colors import ListedColormap
from numba import njit, set_num_threads

import study_double_well as dw
from demo_signs_as_parities import (BAR, CMAP, GRID, INK, MUTED, NO, WELL, YES, banner, barrier_exact,
                                    save_fig, schroedinger, style, wigner_cells)
from wpmwlib.parity_bits import FP, ParityBits, TwoBits, weights
from wpmwlib.parity_worlds import ParityWorlds, fill, flux_kernel
from wpmwlib.wpmw_utils import output_path

V_BAR = lambda x: BAR["b0"] * np.exp(-x * x / (2 * BAR["w"] ** 2))
W_BAR = lambda x, p: np.exp(-(x - BAR["x0"]) ** 2 / (2 * BAR["s"] ** 2) - 2 * BAR["s"] ** 2 * (p - BAR["p0"]) ** 2)
V_WELL = lambda x: 0.5 * WELL["om"] ** 2 * x * x + WELL["v1"] * np.sin(WELL["k"] * x)
W_WELL = lambda x, p: np.exp(-(x - WELL["x0"]) ** 2 / (2 * WELL["s"] ** 2) - 2 * WELL["s"] ** 2 * p * p)
XE = np.arange(-12, 12.001, 0.25)                           # comparison cells 0.25 x 0.125 in the well
T_WELL = (6.0, 12.0, 24.0, 48.0)
barrier = lambda hp=0.0625, dt=0.02, **k: ParityBits(V_BAR, W_BAR, hp, dt, round(6 / hp), BAR["L"], **k)
well = lambda hp, dt, **k: ParityBits(V_WELL, W_WELL, hp, dt, round(10 / hp), 12.0, **k)


def pool_map(fn, jobs, n):
    if n <= 1:
        return [fn(j) for j in jobs]
    with get_context("spawn").Pool(n, set_num_threads, (1,)) as pool:
        return pool.map(fn, jobs, chunksize=1)


def mean_err(a):
    a = np.asarray(a, float)
    return a.mean(0), a.std(0, ddof=1) / len(a) ** 0.5


def size(s):
    return f"hp {s.hp:g}, dt {s.dt:g}: {s.n_p} x {s.n_w} words, {s.B.nbytes / 1e6:.2f} MB of bits, N0 {s.n0:.0f}"


# ---------------------------------------------------------------- Parts A and B
def part_a():
    banner("Part A: exact checks")
    n_p, hp, dt, X = 96, 0.0625, 0.02, np.array([-0.52, 0.3, 4.0])
    g = weights(V_BAR, X, n_p, hp, dt)
    k = np.fft.fftfreq(n_p, 1 / n_p)
    N = np.random.default_rng(0).normal(size=n_p)
    c = np.fft.fft(N)
    c[n_p // 2] = 0                                         # the one half-chord the ring cannot place
    N = np.fft.ifft(c).real
    err = []
    for i, x in enumerate(X):
        z = np.array([sum(g[i, (f - j) % n_p] * N[j] for j in range(n_p)) for f in range(n_p)])
        Y = np.pi * k / (n_p * hp)
        exact = np.fft.ifft(np.fft.fft(N) * np.exp(1j * dt * (V_BAR(x + Y) - V_BAR(x - Y)))).real
        new = N + 2 * (z - np.roll(z, -1))
        err.append(abs(new - exact).max())
    print(f"  A1 votes after one push against the exact propagator in the half-chord: {max(err):.1e}")
    s = weights(V_BAR, X, n_p, hp, dt, small_step=True)
    print(f"     weights against their small-step formula: {abs(s - g).max() / abs(g).max():.1e} of the largest")
    F, n0 = 0.9, np.exp(-0.5 * ((np.arange(n_p) - 48) * hp / 0.4) ** 2)
    gl = weights(lambda x: F * x, np.array([0.0]), n_p, hp, dt)[0]
    z = np.array([sum(gl[(f - j) % n_p] * n0[j] for j in range(n_p)) for f in range(n_p)])
    shifted = np.exp(-0.5 * (((np.arange(n_p) - 48) * hp + F * dt) / 0.4) ** 2)
    print(f"  A2 straight-line potential: the push moves a smooth profile by -V' dt, to {abs(n0 + 2 * (z - np.roll(z, -1)) - shifted).max():.1e}")
    b = barrier()
    a, sites = b.total(), b.signs().size
    b.run(700)
    print(f"  A3 barrier run, 700 steps: 2^{FP} (yes - no) + 2 (remainders) = {a} before, {b.total()} after")
    print(f"     yes - no alone: {b.votes().sum()}; worlds {sites}, one per site; largest remainder "
          f"{abs(b.r).max() / 2 ** FP:.4f} flips; flips refused because a word was full: {b.tally[:, 1].sum()} of {b.tally[:, 0].sum()}")
    b.r[:] = 0
    b.h = b.h * 0
    s0 = b.signs()
    b.run(100)
    print("  A4 100 steps of drift alone: row j moved by 100 j sites:",
          all((np.roll(s0[j], 100 * (j - b.n_p // 2)) == s).all() for j, s in enumerate(b.signs())))


def part_b(show=1.0, at=-0.52):
    banner("Part B: one column of the barrier run at t = 7")
    s = barrier()
    s.run(350)
    w, j = int(abs(s.xc - at).argmin()), int(abs(s.p - show).argmin())
    bits = (1 - s.signs()[j - 8:j + 9, 64 * (w - 1):64 * (w + 2)]) // 2
    N, r, B0 = s.votes()[:, w], s.r[:, w] / 2 ** FP, s.B[:, w].copy()
    G = np.rint(s.g[w] * 2 ** FP) / 2 ** FP
    z = np.array([sum(G[(f - i) % s.n_p] * N[i] for i in range(s.n_p)) for f in range(s.n_p)])
    e = np.floor(r + z - np.roll(z, -1) + 0.5).astype(int)
    print(f"  column at x = {s.xc[w]:.2f}, V = {V_BAR(s.xc[w]):.3f}")
    print("       p     N   z below   z above      gain   r before    sum  flips   r after")
    for i in range(j - 5, j + 7):
        up, q = z[(i + 1) % s.n_p], r[i] + z[i] - z[(i + 1) % s.n_p]
        print(f"  {s.p[i]:6.3f}  {N[i]:4d}  {z[i]:8.3f}  {up:8.3f}  {z[i] - up:8.3f}  {r[i]:9.3f} {q:6.3f}  {e[i]:5d}  {q - e[i]:8.3f}")
    print(f"  gains of the column add up to {(z - np.roll(z, -1)).sum():.0e}; largest gain in any one word {abs(z - np.roll(z, -1)).max():.3f}")
    trace = []
    for _ in range(60):
        s.run(1)
        trace.append(s.r[j, w] / 2 ** FP)
    u = np.arange(-30, 31)
    line = weights(lambda x: x, np.array([0.0]), s.n_p, s.hp, s.dt)[0]
    np.savez(output_path("parity_bits_push.npz"), bits=bits, trace=trace, u=u, g=G[u % s.n_p], line=line[u % s.n_p])


# ---------------------------------------------------------------- Part C
def barrier_run(a):
    hp, dt, deal, rule, seed = a
    s = barrier(hp, dt, seed=seed, deal=deal, rule=rule)
    s.run(round(BAR["t"] / dt))
    return s.right(), s.tally.sum(0) / s.n0, size(s)


def part_c(jobs, quick):
    banner("Part C: the barrier of section 8 (t = 14)")
    print(f"  exact transmission {barrier_exact()[0]:.4f}")
    S = 3 if quick else 16
    cases = [(0.0625, 0.02, "halftone", "remainder"), (0.0625, 0.01, "halftone", "remainder"),
             (0.0625, 0.02, "independent", "remainder"), (0.0625, 0.02, "halftone", "random"),
             (0.0625, 0.02, "halftone", "dropped")]
    for c in cases:
        res = pool_map(barrier_run, [(*c, i) for i in range(S)], jobs)
        T = np.array([r[0] for r in res])
        m, e = mean_err(T)
        print(f"  {c[2]:11s} start, {c[3]:9s}: T = {m:.4f} +- {e:.4f} ({S} runs, one scatters by {T.std(ddof=1):.4f}); "
              f"flips {np.mean([r[1][0] for r in res]):.2f} N0; {res[0][2]}", flush=True)


# ---------------------------------------------------------------- Part D
@njit(cache=True, fastmath=True)
def _real_push(A, h):
    n_p, n = A.shape
    for w in range(n // 64):
        N = np.array([A[j, 64 * w:64 * w + 64].sum() for j in range(n_p)])
        z = np.zeros(n_p + 1)
        for f in range(n_p):
            row = h[w, n_p - f:2 * n_p - f]
            for j in range(n_p):
                z[f] += row[j] * N[j]
        z[n_p] = z[0]
        for j in range(n_p):
            A[j, 64 * w:64 * w + 64] += (z[j] - z[j + 1]) / 32


def real_run(s, piW, steps_at):
    """The same lattice and push with a real number, pi W, at each site in place of a sign."""
    A = np.array([piW(s.x - 0.5 * p * s.dt, p) for p in s.p])
    h = np.ascontiguousarray(s.g[:, (-np.arange(2 * s.n_p)) % s.n_p])
    out, t = [], 0
    for n in steps_at:
        while t < n:
            _real_push(A, h)
            A = np.array([np.roll(a, j - s.n_p // 2) for j, a in enumerate(A)])
            t += 1
        out.append(np.array([np.histogram(s.x - 0.5 * p * s.dt, XE, weights=a)[0] for p, a in zip(s.p, A)]).T / s.n0)
    return out


def pair_rows(h, hp):
    m = round(0.125 / hp)
    return h.reshape(len(h), -1, m).sum(2)


def well_edges(hp):
    return np.arange(-5, 5.001, 0.125) - hp / 2


def well_run(a):
    hp, dt, kind, seed = a
    s = well(hp, dt, seed=seed, deal="independent" if kind == "independent" else "halftone")
    n = [round(t / dt) for t in T_WELL]
    if kind == "real":
        return np.array([pair_rows(h, hp) for h in real_run(s, W_WELL, n)]), size(s)
    out = []
    for m in n:
        s.run(m - s.t)
        out.append(pair_rows(s.hist(XE), hp))
    return np.array(out), size(s)


def purity(H, R):
    """Overlap of different runs over the exact sum of squares, and its jackknife error."""
    g, n = np.einsum("aij,bij->ab", H, H) / (R ** 2).sum(), len(H)
    f = lambda k: (g[np.ix_(k, k)].sum() - np.trace(g[np.ix_(k, k)])) / (len(k) * (len(k) - 1))
    jk = np.array([f(np.delete(np.arange(n), i)) for i in range(n)]) if n > 2 else np.zeros(1)
    return f(np.arange(n)), np.sqrt((n - 1) * jk.var())


def well_psi():
    return schroedinger(V_WELL, lambda x: np.exp(-(x - WELL["x0"]) ** 2 / (4 * WELL["s"] ** 2)), 20.0, 640, T_WELL)


def report(H, R):
    q = [purity(H[:, i], R[i]) for i in range(len(R))]
    o = [mean_err((H[:, i] * R[i]).sum((1, 2)) / (R[i] ** 2).sum()) for i in range(len(R))]
    print("     purity / exact  ", "  ".join("%.3f +- %.3f" % a for a in q))
    print("     overlap / exact ", "  ".join("%.3f +- %.3f" % a for a in o), flush=True)
    return np.array(q)


def part_d(jobs, quick):
    banner("Part D: the anharmonic well of section 8, at t = 6, 12, 24, 48")
    x, f = well_psi()
    out = {}
    lattices = [(0.125, 0.02), (0.125, 0.01), (0.0625, 0.02), (0.0625, 0.01)]
    for hp, dt in lattices[:2] if quick else lattices:
        R = np.array([wigner_cells(x, f[t], XE, well_edges(hp)) for t in T_WELL])
        for kind in ("halftone", "independent", "real"):
            if kind == "independent" and (hp, dt) != (0.125, 0.01):
                continue
            t0 = time.time()
            S = 1 if kind == "real" else 3 if quick else 8
            res = pool_map(well_run, [(hp, dt, kind, i) for i in range(S)], jobs if S > 1 else 1)
            H = np.array([r[0] for r in res])
            print(f"  {'a real number per site' if kind == 'real' else 'bits, ' + kind + ' start'}: {res[0][1]}; "
                  f"word {64 * hp * dt:g} wide; {S} runs [{time.time() - t0:.0f} s]")
            if kind == "real":
                n2 = (R ** 2).sum((1, 2))
                print("     purity / exact  ", "  ".join("%.3f" % a for a in (H[0] ** 2).sum((1, 2)) / n2))
                print("     overlap / exact ", "  ".join("%.3f" % a for a in (H[0] * R).sum((1, 2)) / n2), flush=True)
            else:
                out[f"pur_{kind}_{hp}_{dt}"] = report(H, R)
    s = well(*(lattices[1] if quick else lattices[3]), seed=0)
    s.run(round(24 / s.dt))
    out.update(H=pair_rows(s.hist(XE), s.hp), R=wigner_cells(x, f[24.0], XE, well_edges(s.hp)), hp=s.hp,
               hx=s.hx, p=s.p, B=s.B)
    np.savez(output_path("parity_bits_well.npz"), **out)


# ---------------------------------------------------------------- Part E
def free_run(a):
    """Reading A of parity_worlds.py in the well, sine force by exchange, as in Part D of
    demo_signs_as_parities.py but for the size of the cells."""
    hx, hp, n0, seed = a
    om, v1, k, dt = WELL["om"], WELL["v1"], WELL["k"], 0.02
    xe, pe = np.arange(-12, 12 + 1e-9, hx), np.arange(-5, 5 + 1e-9, hp)
    G = flux_kernel(lambda x: v1 * np.sin(k * x), lambda x: v1 * k * np.cos(k * x), 0.5 * (xe[1:] + xe[:-1]),
                    len(pe) - 1, hp, 10.0, False, dt)
    x, p, sg = fill(np.random.default_rng(seed), W_WELL, lambda x, p: 0.5 * p * p + 0.5 * om ** 2 * x * x < WELL["e"],
                    xe, pe, n0)
    run = ParityWorlds(x, p, sg, n0, (om ** 2, 0, k, 0, 1), G, ((-12.0, 12.0), (-5.0, 5.0)), (hx, hp), "A",
                       seed=seed + 500_000)
    out, t0 = [], 0.0
    for t in T_WELL[:3]:
        run.run(t - t0, dt)
        t0 = t
        out.append(np.histogram2d(run.x, run.p, (XE, np.arange(-5, 5.001, 0.125)), weights=run.sg.astype(float))[0] / n0)
    return np.array(out), run.count / n0


def part_e(jobs, quick):
    banner("Part E: reading A with worlds at free positions in the same well, by size of cell (t = 6, 12, 24)")
    x, f = well_psi()
    R = np.array([wigner_cells(x, f[t], XE, np.arange(-5, 5.001, 0.125)) for t in T_WELL[:3]])
    out = {}
    cases = [(0.25, 0.125, 2e4), (0.25, 0.125, 8e4), (0.125, 0.0625, 8e4), (0.0625, 0.03125, 3.2e5)]
    for hx, hp, n0 in cases[:1] if quick else cases:
        t0 = time.time()
        res = pool_map(free_run, [(hx, hp, n0, 4000 + i) for i in range(3 if quick else 4)], jobs)
        c = np.mean([r[1] for r in res], 0)
        print(f"  cells {hx:g} x {hp:g}, N0 = {n0:.0f}, {n0 / np.pi * hx * hp:.0f} worlds per cell; exchanges {c[0]:.0f} N0, "
              f"blocked {c[1] / c.sum():.1%} [{time.time() - t0:.0f} s]")
        out[f"pur_{hx}_{n0:.0f}"] = report(np.array([r[0] for r in res]), R)
    np.savez(output_path("parity_bits_control.npz"), **out)


# ---------------------------------------------------------------- Part F
def double_run(a):
    hp, dt, seed = a
    s = ParityBits(dw.full, dw.piW, hp, dt, round(12 / hp), dw.XM, seed=seed)
    P = []
    for _ in dw.TIMES:
        s.run(round(0.5 / dt))
        P.append(s.right())
    return np.array(P), s.tally.sum(0) / s.n0, size(s)


def part_f(jobs, quick):
    banner("Part F: the double well of section 8, two tunnelling periods, background 2/h")
    right = dw.exact()[0]
    out = {"t": dw.TIMES, "exact": right}
    cases = [(0.125, 0.02), (0.125, 0.01), (0.0625, 0.02), (0.0625, 0.01), (0.0625, 0.005)]
    print(f"  chance on the right: exact between {right.min():.3f} and {right.max():.3f}")
    for hp, dt in cases[:1] if quick else cases:
        t0 = time.time()
        res = pool_map(double_run, [(hp, dt, i) for i in range(3 if quick else 4)], jobs)
        P = np.array([r[0] for r in res])
        e = np.sqrt(((P - right) ** 2).mean(1))
        c = np.mean([r[1] for r in res], 0)
        print(f"  {res[0][2]}; word {64 * hp * dt:g} wide: rms error {e.mean():.4f} (runs {e.min():.4f} to {e.max():.4f}), "
              f"to t = 60 {np.sqrt(((P - right)[:, :120] ** 2).mean(1)).mean():.4f}; refused {c[1] / c.sum():.1e} of the flips [{time.time() - t0:.0f} s]", flush=True)
        out[f"P_{hp}_{dt}"] = P
    np.savez(output_path("parity_bits_double_well.npz"), **out)


# ---------------------------------------------------------------- Part G
def gpu():
    """The function that puts states on a GPU, or None without CuPy or a device."""
    try:
        import cupy as cp
        cp.cuda.runtime.getDeviceProperties(0)
        from wpmwlib.parity_bits_gpu import gpu_runs
        return gpu_runs
    except Exception as e:
        print(f"  no GPU: {type(e).__name__}")


def part_g():
    banner("Part G: the same step on a GPU")
    Runs = gpu()
    if Runs is None:
        return
    import cupy as cp
    print(" ", cp.cuda.runtime.getDeviceProperties(0)["name"].decode(), "against", os.cpu_count(), "threads")
    barrier().run(20)                                       # compiles
    Runs([barrier()]).run(20)
    fine = lambda seed=0, **k: ParityBits(dw.full, dw.piW, 0.0625, 0.005, 192, dw.XM, seed=seed, **k)
    cases = (("barrier", barrier, 700, 1), ("well, fine", lambda seed=0: well(0.0625, 0.01, seed=seed), 2400, 1),
             ("double well, finest", fine, 2400, 1), ("64 barriers", barrier, 700, 64),
             ("barrier, r acts", lambda seed=0: barrier(seed=seed, acts=True), 700, 1),
             ("barrier, r acts and is carried", lambda seed=0: barrier(seed=seed, acts=True, carried=True), 700, 1),
             *((f"well, two bits, {lab}", lambda seed=0, k=k: TwoBits(V_WELL, W_WELL, 0.125, 0.01, 80, 12.0, seed=seed, **k), 1200, 1)
               for lab, k in LADDER[2:]))
    for lab, make, steps, n in cases:
        a, b = [make(seed=i) for i in range(n)], [make(seed=i) for i in range(n)]
        runs = Runs(a)
        sec = runs.run(steps)
        runs.fetch()
        t0 = time.time()
        for q in b:
            q.run(steps)
        cpu = time.time() - t0
        same = [all(np.array_equal(getattr(x, k), getattr(y, k)) for x, y in zip(a, b)) for k in ("BD" if hasattr(b[0], "D") else "Br")]
        print(f"  {lab}: {steps} steps, GPU {sec:.3f} s ({n * a[0].B.size * 64 * steps / sec:.1e} worlds x steps per s), "
              f"CPU {cpu:.2f} s, {cpu / sec:.0f} times; bits equal {same[0]}, {'small answers' if hasattr(b[0], 'D') else 'remainders'} equal {same[1]}", flush=True)


# ---------------------------------------------------------------- Part I
RULES_R = (("silent, stays (the model)", {}), ("acts, stays", dict(acts=True)),
           ("silent, carried", dict(carried=True)), ("acts, carried", dict(acts=True, carried=True)))


def advance(make, seeds, stops, read, Runs):
    """read(state) for every seed (first axis) at every number of steps in stops."""
    states = [make(seed=i) for i in range(seeds)]
    if Runs is None:
        out = []
        for s in states:
            out.append([(s.run(n - s.t), read(s))[1] for n in stops])
        return np.array(out)
    runs, out = Runs(states), []
    for n in stops:
        runs.run(n - runs.t)
        out.append([read(s) for s in runs.fetch()])
    return np.array(out).swapaxes(0, 1)


def real_right(s, piW, steps):
    """The chance of x > 0 with a real number at each site, same lattice and push."""
    A = np.array([piW(s.x - 0.5 * p * s.dt, p) for p in s.p])
    h = np.ascontiguousarray(s.g[:, (-np.arange(2 * s.n_p)) % s.n_p])
    for _ in range(steps):
        _real_push(A, h)
        A = np.array([np.roll(a, j - s.n_p // 2) for j, a in enumerate(A)])
    return sum(a[s.x - 0.5 * p * s.dt > 0].sum() for p, a in zip(s.p, A)) / s.n0


def part_i(quick):
    banner("Part I: does the remainder act, and does it travel?")
    Runs = gpu()
    S = 3 if quick else 16
    for hp, dt in ((0.0625, 0.02),) if quick else ((0.125, 0.02), (0.0625, 0.02), (0.0625, 0.01)):
        s = barrier(hp, dt)
        print(f"  barrier, {size(s)}, {S} runs; exact 0.4997, with real numbers on this lattice {real_right(s, W_BAR, round(BAR['t'] / dt)):.4f}")
        for lab, k in RULES_R:
            T = advance(lambda seed: barrier(hp, dt, seed=seed, **k), S, [round(BAR["t"] / dt)], lambda q: q.right(), Runs)[:, 0]
            print(f"     {lab:26s} T = {T.mean():.4f} +- {T.std(ddof=1) / S ** 0.5:.4f}, one run scatters by {T.std(ddof=1):.4f}", flush=True)
    x, f = well_psi()
    for hp, dt in ((0.125, 0.02),) if quick else ((0.125, 0.02), (0.125, 0.01), (0.0625, 0.01)):
        R = np.array([wigner_cells(x, f[t], XE, well_edges(hp)) for t in T_WELL])
        print(f"  well, {size(well(hp, dt))}, {S} runs, t = 6, 12, 24, 48")
        for lab, k in RULES_R:
            print(f"     {lab}")
            report(advance(lambda seed: well(hp, dt, seed=seed, **k), S, [round(t / dt) for t in T_WELL],
                           lambda q: pair_rows(q.hist(XE), hp), Runs), R)
    right = dw.exact()[0]
    for hp, dt in ((0.125, 0.02),) if quick else ((0.125, 0.02), (0.125, 0.01), (0.0625, 0.01), (0.0625, 0.005)):
        make = lambda seed, **k: ParityBits(dw.full, dw.piW, hp, dt, round(12 / hp), dw.XM, seed=seed, **k)
        print(f"  double well, {size(make(0))}, {S} runs")
        for lab, k in RULES_R:
            P = advance(lambda seed: make(seed, **k), S, [round(t / dt) for t in dw.TIMES], lambda q: q.right(), Runs)
            m, e = mean_err(np.sqrt(((P - right) ** 2).mean(1)))
            print(f"     {lab:26s} rms error {m:.4f} +- {e:.4f}, of the mean of the runs {np.sqrt(((P.mean(0) - right) ** 2).mean()):.4f}", flush=True)


# ---------------------------------------------------------------- figures
def fig_bits():
    d = np.load(output_path("parity_bits_well.npz"))
    hp, hx, p, B, R = float(d["hp"]), float(d["hx"]), d["p"], d["B"], d["R"] * 32 * np.pi
    s = 1 - 2 * np.unpackbits(B.view(np.uint8), axis=1, bitorder="little").astype(np.int8)
    i, j = np.unravel_index(abs(R).argmax(), R.shape)
    cx, q, half = XE[i] + 0.125, int(abs(p - (-5 + 0.125 * j)).argmin()), 160
    a = round(cx / hx) + s.shape[1] // 2
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.1), constrained_layout=True)
    for k, (M, t) in enumerate(((d["H"] * 32 * np.pi, f"(a) Counted from {s.size / 1e6:.1f} million bits"), (R, "(b) Exact"))):
        im = ax[k].imshow(M.T, origin="lower", extent=(-12, 12, -5 - hp / 2, 5 - hp / 2), aspect="auto", cmap=CMAP, vmin=-1, vmax=1)
        ax[k].set(xlim=(-9, 9), ylim=(-4, 4), title=t, xlabel="position $X$", ylabel="momentum $P$")
    fig.colorbar(im, ax=ax[:2], label="yes minus no, per world", shrink=0.85)
    ax[0].add_patch(plt.Rectangle((cx - half * hx, p[q - 20] - hp / 2), 2 * half * hx, 40 * hp, fill=False, ec=INK, lw=1.3))
    ax[2].imshow(s[q - 20:q + 20, a - half:a + half], origin="lower", interpolation="nearest", aspect="auto", cmap=ListedColormap([NO, YES]),
                 extent=(cx - half * hx, cx + half * hx, p[q - 20] - hp / 2, p[q + 19] + hp / 2))
    ax[2].set(title="(c) The bits in the box: blue 0 (yes), orange 1 (no)", xlabel="position $X$", ylabel="momentum $P$")
    ax[2].locator_params(axis="x", nbins=5)
    save_fig(fig, "parity_bits_well.png")


def fig_push():
    d = np.load(output_path("parity_bits_push.npz"))
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.3), constrained_layout=True, width_ratios=(1.15, 1, 1))
    a = ax[0]
    a.imshow(d["bits"], origin="lower", aspect="auto", cmap=ListedColormap(["#a9c9f0", "#f4b79b"]), interpolation="nearest",
             extent=(-64, 128, -8.5, 8.5))
    for q in np.arange(-7.5, 8):
        a.axhline(q, color="white", lw=1)
    for v in (0, 64):
        a.axvline(v, color=INK, lw=1.6)
    a.add_patch(plt.Rectangle((0, -0.5), 64, 1, fill=False, ec=INK, lw=2.2))
    a.annotate("one word", (32, 0.5), (76, 4), arrowprops=dict(arrowstyle="->", color=INK), bbox=dict(fc="white", ec=INK, lw=0.8))
    a.set(title="(a) A column of words at the barrier.\nEach bit is a world: blue yes, orange no", xticks=[-64, 0, 64, 128],
          xlabel="site, from the left edge of the column", ylabel="row of momentum, from the marked word")
    a = ax[1]
    a.axhline(0, color=GRID, lw=1)
    a.plot(d["u"] - 0.5, d["line"] / abs(d["line"]).max(), color=MUTED, lw=1.2, marker="o", ms=3)
    a.plot(d["u"] - 0.5, d["g"] / abs(d["g"]).max(), color=YES, lw=2.2)
    a.text(0, 0.6, "straight-line potential: the two rows at the\nface dominate, the rest alternate and cancel", color=MUTED, ha="center", fontsize=9)
    a.text(30, -0.85, "the barrier: rows\nfar away count", color=YES, ha="right", fontsize=9)
    a.set(ylim=(-1.1, 0.9), title="(b) How much each row counts for the flow\nthrough a face (largest = 1)",
          xlabel="rows between the face and the row counted", ylabel="weight $g_w$")
    a = ax[2]
    a.axhspan(-0.5, 0.5, color="#f3f2ee")
    a.axhline(-0.5, color=INK, lw=0.9, ls="--")
    a.plot(np.arange(1, 1 + len(d["trace"])), d["trace"], color=YES, lw=1.6, marker="o", ms=3)
    a.text(30, 0.6, "at each jump one yes world becomes a no", color="#b8430f", ha="center", fontsize=9)
    a.text(60, -0.56, "below this line a flip is due", ha="right", va="top", fontsize=9)
    a.set(ylim=(-0.75, 0.75), title="(c) The remainder of the marked word", xlabel="time step", ylabel="remainder $r$, in flips")
    save_fig(fig, "parity_bits_push.png")


def fig_results():
    w, c, f = (np.load(output_path(f"parity_bits_{n}.npz")) for n in ("well", "control", "double_well"))
    fig, ax = plt.subplots(1, 2, figsize=(13.5, 4.2), constrained_layout=True, width_ratios=(1, 1.45))
    a, t = ax[0], (6, 12, 24)
    a.axhline(1, color=INK, lw=1)
    for key, col, mk, ls, lab in (("pur_halftone_0.0625_0.01", YES, "o", "-", "bits, words 0.04 wide"),
                                  ("pur_halftone_0.125_0.02", YES, "s", "--", "bits, words 0.16 wide"),
                                  ("pur_0.0625_320000", NO, "^", "-", r"free positions, cells $0.0625\times0.03125$"),
                                  ("pur_0.125_80000", NO, "D", "--", r"free positions, cells $0.125\times0.0625$"),
                                  ("pur_0.25_80000", NO, "v", ":", r"free positions, cells $0.25\times0.125$")):
        d = w if key in w.files else c
        if key in d.files:
            q = d[key][:3]
            a.errorbar((0,) + t, np.r_[1, q[:, 0]], np.r_[0, q[:, 1]], color=col, marker=mk, ls=ls, ms=5, lw=1.7, capsize=2, label=lab)
    a.set(ylim=(0.55, 1.05), xticks=(0,) + t, xlabel="time", ylabel="purity / exact", title="(a) Reading A in the anharmonic well:\nthe loss is an error of the cells")
    a.legend(frameon=False, fontsize=8.5, loc="lower left")
    a = ax[1]
    a.plot(f["t"], f["exact"], color=INK, lw=3.2, alpha=0.35, label="exact")
    for key, col, ls, lab in (("P_0.125_0.02", NO, "--", "bits, words 0.16 wide"), ("P_0.0625_0.005", YES, "-", "bits, words 0.02 wide")):
        if key in f.files:
            a.plot(f["t"], f[key][0], color=col, lw=1.5, ls=ls, label=lab + " (one run)")
    a.set(ylim=(0, 1.22), yticks=np.arange(0, 1.01, 0.25), xlabel="time", ylabel="chance on the right",
          title="(b) The double well: two tunnelling periods with one world per site")
    a.legend(frameon=False, fontsize=8.5, ncol=3, loc="upper center")
    save_fig(fig, "parity_bits_results.png")


LADDER = (("one bit, shared remainder", None), ("1/32, traded late", dict(K=32, trade="late", first="any")),
          ("1/8, traded late", dict(K=8, trade="late", first="any")), ("1/8, traded when paid", dict(K=8, trade="paid", first="any")),
          ("1/8, paid, leaning first", dict(K=8, trade="paid", first="leaning")),
          ("ladder, any world", dict(K=2, trade="ladder", first="any")), ("ladder, leaning first", dict(K=2, trade="ladder", first="leaning")))


def outer(s):
    """The share of worlds whose large and small answers agree."""
    return np.bitwise_count(~(s.B ^ s.D)).sum() / (64 * s.B.size)


def part_j(quick):
    banner("Part J: a large and a small answer for each world")
    Runs = gpu()
    S, out = 3 if quick else 16, {}
    x, f = well_psi()
    right = dw.exact()[0]
    for hp, dt in ((0.125, 0.02),) if quick else ((0.125, 0.01), (0.0625, 0.01), (0.0625, 0.005)):
        print(f"  hp {hp:g}, dt {dt:g}, word {64 * hp * dt:g} wide, {S} runs.  Barrier: T (one run scatters by).  Well: purity / exact at t = 24, 48;"
              " overlap / exact at 48.  Double well: rms error; share of worlds whose two answers agree at t = 120")
        R = np.array([wigner_cells(x, f[t], XE, well_edges(hp)) for t in T_WELL])
        for lab, k in LADDER:
            t0 = time.time()
            kind = (lambda *a, **q: ParityBits(*a, acts=True, carried=True, **q)) if k is None else (lambda *a, **q: TwoBits(*a, **k, **q))
            T = advance(lambda seed: kind(V_BAR, W_BAR, hp, dt, round(6 / hp), BAR["L"], seed=seed), S, [round(BAR["t"] / dt)],
                        lambda q: q.right(), Runs)[:, 0]
            H = advance(lambda seed: kind(V_WELL, W_WELL, hp, dt, round(10 / hp), 12.0, seed=seed), S, [round(t / dt) for t in T_WELL],
                        lambda q: pair_rows(q.hist(XE), hp), Runs)
            share = []
            def read(q):
                if k is not None and q.t == round(dw.TIMES[-1] / dt):
                    share.append(outer(q))
                return q.right()
            P = advance(lambda seed: kind(dw.full, dw.piW, hp, dt, round(12 / hp), dw.XM, seed=seed), S,
                        [round(t / dt) for t in dw.TIMES], read, Runs)
            p24, p48 = purity(H[:, 2], R[2]), purity(H[:, 3], R[3])
            o, eo = mean_err((H[:, 3] * R[3]).sum((1, 2)) / (R[3] ** 2).sum())
            m, e = mean_err(np.sqrt(((P - right) ** 2).mean(1)))
            out[f"{lab}|{hp}|{dt}"] = (m, e)
            print(f"     {lab:26s} T {T.mean():.4f} +- {T.std(ddof=1) / S ** 0.5:.4f} ({T.std(ddof=1):.4f});  {p24[0]:.3f} +- {p24[1]:.3f}  "
                  f"{p48[0]:.3f} +- {p48[1]:.3f};  {o:.3f} +- {eo:.3f};  {m:.4f} +- {e:.4f}"
                  + (f";  {np.mean(share):.2f}" if share else "") + f"  [{time.time() - t0:.0f} s]", flush=True)
    np.savez(output_path("parity_bits_two.npz"), **out)


def fig_two():
    d = np.load(output_path("parity_bits_two.npz"))
    fig, ax = plt.subplots(1, 2, figsize=(13.5, 4.4), constrained_layout=True, width_ratios=(1, 1.25))
    a = ax[0]
    rungs = ((-1.5, "no, leaning no"), (-0.5, "no, leaning yes"), (0.5, "yes, leaning no"), (1.5, "yes, leaning yes"))
    for v, lab in rungs:
        a.plot((0, 1), (v, v), color=YES if v > 0 else NO, lw=5, solid_capstyle="round")
        a.text(-0.08, v, f"{v:+.1f}".replace("-", "\u2212"), ha="right", va="center", color=INK, fontsize=12)
        a.text(1.08, v, lab, va="center", color=INK, fontsize=11)
    for v in (-1, 0, 1):
        big = v == 0
        a.annotate("", (0.5, v + 0.4), (0.5, v - 0.4), arrowprops=dict(arrowstyle="<->", color=INK, lw=2.6 if big else 1.1))
    a.text(0.56, 0, "here the answer changes", va="center", color=INK, fontsize=10)
    a.set(xlim=(-0.5, 2.1), ylim=(-2, 2), title="(a) The ladder: four values of one world")
    a.axis("off")
    a = ax[1]
    looks = {"one bit, shared remainder": (MUTED, "s", "--"), "1/8, traded late": (MUTED, "o", "-"),
             "ladder, any world": (NO, "D", "-"), "ladder, leaning first": (YES, "o", "-")}
    for lab, (col, mk, ls) in looks.items():
        q = np.array([(64 * float(k.split("|")[1]) * float(k.split("|")[2]), *d[k]) for k in d.files if k.startswith(lab + "|")])
        q = q[np.argsort(q[:, 0])]
        a.errorbar(q[:, 0], q[:, 1], q[:, 2], color=col, marker=mk, ls=ls, ms=6, lw=1.8, capsize=3, label=lab)
    a.set(xscale="log", ylim=(0, None), xlabel="width of a word", ylabel="rms error of the chance on the right",
          title="(b) The double well over two tunnelling periods")
    a.set_xticks([0.02, 0.04, 0.08], ["0.02", "0.04", "0.08"])
    a.minorticks_off()
    a.legend(frameon=False, fontsize=9.5)
    save_fig(fig, "parity_bits_two.png")


def part_h():
    banner("Part H: figures")
    style()
    for f, need in ((fig_push, ["push"]), (fig_bits, ["well"]), (fig_results, ["well", "control", "double_well"]), (fig_two, ["two"])):
        if all(os.path.exists(output_path(f"parity_bits_{n}.npz")) for n in need):
            f()
        else:
            print(f"  {f.__name__}: skipped, run the part that writes {need} first")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    ap.add_argument("--parts", default="ABCDEFGIJH")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 1)
    ap.add_argument("--quick", action="store_true")
    a = ap.parse_args()
    t0 = time.time()
    if "A" in a.parts: part_a()
    if "B" in a.parts: part_b()
    if "C" in a.parts: part_c(a.jobs, a.quick)
    if "D" in a.parts: part_d(a.jobs, a.quick)
    if "E" in a.parts: part_e(a.jobs, a.quick)
    if "F" in a.parts: part_f(a.jobs, a.quick)
    if "G" in a.parts: part_g()
    if "I" in a.parts: part_i(a.quick)
    if "J" in a.parts: part_j(a.quick)
    if "H" in a.parts: part_h()
    print(f"\n[{time.time() - t0:.0f} s]")


if __name__ == "__main__":
    main()
