#!/usr/bin/env python3
r"""
Interacting lines: worlds that push each other in momentum.

Companion to docs/analysis/interacting_lines.md (step 30, prefix IL). hbar = m = 1.

Parts
  A  (SymPy, exact)  the push strength Theta_V of a sine wave, its sign and its
     total push -V'; the straddle form of the current (IL1) and its classical
     limit; the parabola of a fold; the window identity on the lattice; the four
     realisations of a crossing (IL4); the four-action flux.
  B  (stochastic)  step 29's model, dW_j/dt = gamma (W_{j+1} - W_{j-1}), with no
     sea: error, births and unsigned population against the exact values.
  C  (stochastic)  step 28's run, V = omega^2 x^2/2 + V1 sin(k x): births against
     the exact nodal flux of step 27 (FL8, computed by src/demo_flux_lines.py)
     and against parent events (src/wpmwlib/event_branching.py); where the births
     fall; the join into directed worlds; bias and spread over seeds; the
     classical force in flight instead of by pushes.
  D  (stochastic)  a Gaussian barrier: transmission against Schroedinger's and the
     classical one, births against the nodal flux and the compensated kernel's
     gross event count, two cells, two reaches, a small population.
  E  (stochastic)  long times: overlap of two independent ensembles against the
     exact purity, by cell.
  F  figures (needs B, C, D).

The lattice statements of part A are proved in lean/Wpmw/InteractingLines.lean;
Theta_V of the Gaussian is checked in src/interacting_lines_theta.mpl (Maple).

Run:
    WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_interacting_lines.py
    (--parts A for the exact checks alone; --parts BCDEF is the default rest)
"""
from __future__ import annotations

import argparse
import time

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from wpmwlib.wpmw_utils import output_path, docs_path
from wpmwlib.interacting_lines import InteractingLines

# step 28's run
OM, V1, K, X0, SX = 0.4, 0.5, 1.0, 6.0, 0.7
A = 0.5 * K
BOX = ((-28.0, 28.0), (-8.0, 8.0))
BX, BP = np.linspace(-28, 28, 225), np.linspace(-8, 8, 129)      # 0.25 x 0.125
# the barrier
B0, BW, BP0, BX0, BS, BT = 0.75, 0.5, 1.0, -7.0, 1.5, 14.0
BBOX = ((-48.0, 48.0), (-8.0, 8.0))
GX = np.linspace(-48, 48, 385)

INK, MUTED, GRID = "#1a1a19", "#5f5e5a", "#e4e3df"
C1, C2 = "#2a78d6", "#eb6834"


def banner(title: str) -> None:
    print("\n" + "=" * 72 + f"\n{title}\n" + "=" * 72, flush=True)


def save_fig(fig, name: str) -> None:
    fig.savefig(output_path(name), dpi=150, bbox_inches="tight")
    dp = docs_path(name)
    if dp:
        fig.savefig(dp, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  figure: {name}")


# ======================================================================
# Part A
# ======================================================================
def part_a():
    import sympy as sp
    banner("Part A: exact statements (SymPy)")
    X, Y, k, h, v1, m, P, u, xi, th, J0, al = sp.symbols(
        "X Y k hbar V1 m P u xi Theta J0 alpha", positive=True)
    V = v1 * sp.sin(k * X)
    D = V.subs(X, X + Y) - V.subs(X, X - Y)
    x0, t0 = h * k / 2, -v1 * sp.cos(k * X) / h
    tr = t0 * (sp.exp(-2 * sp.I * x0 * Y / h) - sp.exp(2 * sp.I * x0 * Y / h)) - sp.I * D / h
    print("  A1 V = V1 sin kX: one half-width xi = hbar k/2, strength -(V1/hbar) cos kX;\n"
          "     its transform minus (i/hbar)[V(X+Y) - V(X-Y)] =",
          sp.simplify(sp.expand(tr.rewrite(sp.cos), trig=True)))
    print("  A2 total push of one world, 2 xi Theta_V, plus V'(X) =",
          sp.simplify(2 * x0 * t0 + sp.diff(V, X)))
    W = sp.Function("W")
    J = th * sp.Integral(W(u), (u, P - xi, P + xi))
    print("  A3 (IL1) -dJ/dP - Theta [W(P - xi) - W(P + xi)] =",
          sp.simplify(-J.diff(P) - th * (W(P - xi) - W(P + xi))))
    w = sp.symbols("W0:4")
    ser = sum(w[i] * u ** i / sp.factorial(i) for i in range(4))
    Jc = t0 * sp.integrate(ser, (u, -x0, x0))
    print("  A4 slowly varying W: J - [-V' W + (hbar^2/24) V''' W_PP] =",
          sp.simplify(Jc + sp.diff(V, X) * w[0] - h ** 2 / 24 * sp.diff(V, X, 3) * w[2]))
    s = sp.symbols("s", real=True)
    print("  A5 fold: dt/ds = alpha (P - P*), dP/ds = J0: t - t* - alpha (P - P*)^2/(2 J0) =",
          sp.simplify(sp.integrate(al * J0 * s, (s, 0, s)) - al * (J0 * s) ** 2 / (2 * J0)))
    for r in (1, 2, 4):
        n = sp.symbols(f"n0:{4 * r + 3}")
        c = 2 * r + 1
        flux = lambda f: th * sum(n[f - r:f + r])
        print(f"  A6 lattice, half-width {r}: J_c - J_(c+1) - Theta (n_(c-r) - n_(c+r)) =",
              sp.expand(flux(c) - flux(c + 1) - th * (n[c - r] - n[c + r])))
    cases = {"positon steps d -> r": [("d", 1, -1), ("r", 1, 1)],
             "negaton steps r -> d": [("r", -1, -1), ("d", -1, 1)],
             "both vanish": [("d", 1, -1), ("r", -1, -1)],
             "pair born": [("r", 1, 1), ("d", -1, 1)]}
    for name, ch in cases.items():
        net = {"d": 0, "r": 0}
        for cell, sign, dn in ch:
            net[cell] += sign * dn
        print(f"  A7 {name:21s}: net change (donor, receiver) = ({net['d']}, {net['r']})")
    kap = sp.Symbol("kappa")
    a, b, c, d = sp.symbols("W_a W_b W_c W_d")          # k-1, k, k+1, k+2
    four = (-kap / 2 * (a + c) - kap / 2 * (b + d)
            - kap / 2 * (c - a) + kap / 2 * (d - b))
    print("  A8 four actions: flux across k | k+1 plus kappa (W_k + W_(k+1)) =",
          sp.expand(four + kap * (b + c)))
    # IL-SP7: signs as parities, densities n+- = (B +- W)/2 with B = 2/h, and an
    # exchange of a positon in d with a negaton in r
    B, w0 = sp.symbols("B W")
    plus, minus = (B + w0) / 2, (B - w0) / 2
    print("  A9 parity filling: n+ - n- - W, n+ + n- - B, dJ/dP for a constant =",
          sp.simplify(plus - minus - w0), sp.simplify(plus + minus - B),
          sp.simplify((th * sp.integrate(B, (u, P - xi, P + xi))).diff(P)))
    change = {"d": {1: -1, -1: 1}, "r": {1: 1, -1: -1}}
    net = tuple(sum(sg * dn for sg, dn in change[c].items()) for c in "dr")
    tot = tuple(sum(change[c].values()) for c in "dr")
    print(f"     one exchange: net change (donor, receiver) = {net}, change of the number {tot}")


# ======================================================================
# Part B: step 29's model without a sea
# ======================================================================
G29, T29, M29, N29 = 0.5, 3.0, 25, 100_000


def lattice_run(rng, rule, dt=1e-3):
    n = np.zeros(2 * M29 + 1, np.int64)
    n[M29] = N29
    births = 0
    for _ in range(int(round(T29 / dt))):
        r = G29 * (n[:-1] + n[1:]) * dt          # units crossing j + 1 -> j
        mu, sg = np.abs(r), np.sign(r).astype(np.int64)
        k = rng.poisson(mu) if rule == "poisson" else \
            np.floor(mu + rng.random(mu.size)).astype(np.int64)
        donor = np.where(sg > 0, n[1:], n[:-1])
        recv = np.where(sg > 0, n[:-1], n[1:])
        births += int(np.maximum(0, k - np.maximum(donor, 0) - np.maximum(-recv, 0)).sum())
        n[:-1] += sg * k
        n[1:] -= sg * k
    return n / N29, births / N29


def part_b(seed):
    from scipy.special import jv
    banner("Part B: step 29's model with no sea (stochastic)")
    j = np.arange(-M29, M29 + 1)
    ex = jv(-j, 2 * G29 * T29)
    nst = 30000
    dt = T29 / nst
    b = a = 0.0
    for i in range(nst):
        w = jv(-j, 2 * G29 * (i + 0.5) * dt)
        r = G29 * (w[:-1] + w[1:])
        d, rc = np.where(r > 0, w[1:], w[:-1]), np.where(r > 0, w[:-1], w[1:])
        b += np.abs(r)[(d <= 0) & (rc >= 0)].sum() * dt
        a += np.abs(r)[(d >= 0) & (rc <= 0)].sum() * dt
    mneg = -np.minimum(ex, 0).sum()
    print(f"  exact: norm L1 {np.abs(ex).sum():.4f}; births {b:.4f}, annihilations {a:.4f},"
          f"\n    births - annihilations {b - a:.4f}, negative mass {mneg:.4f}")
    print(f"  one event per parent (step 29): (e^(2 gamma T) - 1)/2 = "
          f"{(np.exp(2 * G29 * T29) - 1) / 2:.3f} births")
    out = {}
    for rule in ("round", "poisson"):
        res = [lattice_run(np.random.default_rng(seed + s), rule) for s in range(16)]
        W = np.array([r[0] for r in res])
        print(f"  rule {rule:7s}: N0 = {N29}, 16 seeds: L1 of the mean "
              f"{np.abs(W.mean(0) - ex).sum():.4f}, per seed "
              f"{np.mean(np.abs(W - ex).sum(1)):.4f}, births "
              f"{np.mean([r[1] for r in res]):.3f}, unsigned population "
              f"{np.mean(np.abs(W).sum(1)):.3f}")
        out[rule] = W[0]
        if rule == "round":
            lin = float(np.mean([r[1] for r in res]))
    return dict(j=j, ex=ex, W=out["round"], B=b, lin=lin)


# ======================================================================
# Part C: step 28's run
# ======================================================================
def rotate(x, p, dt):
    c, s = np.cos(OM * dt), np.sin(OM * dt)
    return x * c + p * s / OM, -x * OM * s + p * c


def full_flight(x, p, dt):
    """Leapfrog under the whole classical force."""
    x, p = rotate(x, p, 0.5 * dt)
    return rotate(x, p - dt * V1 * K * np.cos(K * x), 0.5 * dt)


def start(rng, n0):
    return rng.normal(X0, SX, n0), rng.normal(0.0, 1 / (2 * SX), n0)


def lines_run(rng, n0, t_end, cell, dt, track=False, comp=False):
    r = int(round(A / cell[1]))
    e = InteractingLines(*start(rng, n0), n0, full_flight if comp else rotate, [r],
                         lambda x: -V1 * np.cos(K * x)[:, None], BOX, cell, rng,
                         per_world=True, track=track,
                         minus_force=(lambda x: V1 * K * np.cos(K * x)) if comp else None)
    return e.run(t_end, dt)


def parents_run(rng, n0, t_end, cell, sync=0.05):
    from wpmwlib.event_branching import EventBranching
    eb = EventBranching(OM, V1, K, cell=cell, rng=rng)
    x, p = start(rng, n0)
    sg = np.ones(n0, np.int8)
    for i in range(int(round(t_end / sync))):
        x, p, sg = eb.advance(x, p, sg, i * sync, (i + 1) * sync)
        x, p, sg = eb.annihilate(x, p, sg)[:3]
    return x, p, sg, eb.n_events


def hist(x, p, sg, n0, bx=BX, bp=BP):
    return np.histogram2d(x, p, (bx, bp), weights=np.asarray(sg, float))[0] / n0


def to_cells(run, W, bx, bp):
    """Integrate W on the run's grid over the cells (bx, bp), by its cumulative."""
    F = np.zeros((run.x.size + 1, run.p.size + 1))
    F[1:, 1:] = np.cumsum(np.cumsum(W, 0), 1) * run.area
    ex = np.append(run.x - run.dx / 2, run.x[-1] + run.dx / 2)
    ep = np.append(run.p - run.dp / 2, run.p[-1] + run.dp / 2)
    g = np.array([np.interp(bp, ep, row) for row in F])
    g = np.array([np.interp(bx, ex, col) for col in g.T]).T
    return np.diff(np.diff(g, axis=0), axis=1)


def exact_run(V, psi0, x_half, n_x, t_end, every, keep=(), dt=0.005, p_crop=6.0,
              reaches=()):
    """Schroedinger with step 27's Run and nodal_fluxes: B, A, M against t."""
    from demo_flux_lines import Run, nodal_fluxes, gamma_table
    run = Run(V, psi0, x_half, n_x, n_y=2 * n_x, absorb=0)
    pc = np.abs(run.p) <= p_crop
    crop = type("Crop", (), {})()
    crop.x, crop.dx, crop.dp, crop.area, crop.p = run.x, run.dx, run.dp, run.area, run.p[pc]
    gam = gamma_table(V, run.x, reaches) if reaches else {}
    rows, frames = [], {}
    for it in range(int(round(t_end / dt)) + 1):
        if it % every == 0:
            W, Wp, Jr, _ = run.fields()
            W, Wp, Jr = W[:, pc], Wp[:, pc], Jr[:, pc]
            B, Ann = nodal_fluxes(crop, W, Wp, Jr)
            absW = np.abs(W).sum(1) * run.area
            rows.append([it * dt, B, Ann, -np.minimum(W, 0).sum() * run.area]
                        + [float((absW * gam[y]).sum()) for y in reaches])
            frames[round(it * dt, 6)] = W.astype(np.float32)
        for t in keep:
            if it == int(round(t / dt)) and round(t, 6) not in frames:
                frames[round(t, 6)] = run.fields()[0][:, pc].astype(np.float32)
        run.step(dt)
    return crop, np.array(rows), frames


def integral(rows, col):
    return float(np.trapezoid(rows[:, col], rows[:, 0]))


def moments(H):
    xc, pc = 0.5 * (BX[1:] + BX[:-1]), 0.5 * (BP[1:] + BP[:-1])
    hx, hp = H.sum(1), H.sum(0)
    return np.array([hx @ xc, hp @ pc, hx @ xc ** 2, hp @ pc ** 2])


def summarise(name, Hs, R, births, nneg, secs):
    Hs = np.array(Hs)
    S = len(Hs)
    mean = Hs.mean(0)
    l1 = lambda a, b: float(np.abs(a - b).sum())
    single = np.mean([[l1(h.sum(1), R.sum(1)), l1(h.sum(0), R.sum(0))] for h in Hs], 0)
    nr = np.sqrt((R ** 2).sum())
    var = Hs.var(0, ddof=1).sum() if S > 1 else np.nan
    bias = np.sqrt(max(((mean - R) ** 2).sum() - var / S, 0)) / nr if S > 1 else np.nan
    mo = np.array([moments(h) for h in Hs])
    sd = mo.std(0, ddof=1) if S > 1 else np.full(4, np.nan)
    print(f"  {name}: births {np.mean(births):.3f}, negatons at T {np.mean(nneg):.4f}; L1 of the"
          f" x, p marginals {single[0]:.3f}, {single[1]:.3f};\n    W on cells, relative L2: bias"
          f" {bias:.3f}, noise {np.sqrt(var) / nr:.3f}; seed-to-seed spread of <x>, <x^2>:"
          f" {sd[0]:.4f}, {sd[2]:.3f}"
          + (f" (+- {100 / np.sqrt(2 * (S - 1)):.0f} per cent)" if S > 1 else "")
          + f"  ({S} seeds, {secs:.0f} s)", flush=True)


def part_c(seed, quick):
    banner("Part C: step 28's run, with motion in position (stochastic)")
    V = lambda x: 0.5 * OM ** 2 * x ** 2 + V1 * np.sin(K * x)
    psi0 = lambda x: np.exp(-(x - X0) ** 2 / (4 * SX ** 2))
    t0 = time.time()
    run, rows, frames = exact_run(V, psi0, 20.0, 640, 6.0, 20)
    B, Ann = integral(rows, 1), integral(rows, 2)
    print(f"  exact (step 27's nodal fluxes): births int B dt = {B:.4f}, annihilations"
          f" {Ann:.4f},\n    difference {B - Ann:.4f}, negative mass at t = 6: "
          f"{rows[-1, 3]:.4f}  ({time.time() - t0:.0f} s)")
    R = to_cells(run, frames[6.0], BX, BP)
    cell = (0.25, 0.125)

    def many(fn, seeds):
        Hs, b, nn, t = [], [], [], time.time()
        for s in range(seeds):
            H, bb, ng = fn(np.random.default_rng(seed + 100 + s))
            Hs.append(H); b.append(bb); nn.append(ng)
        return Hs, b, nn, time.time() - t

    def lin(n0, c, dt, comp=False):
        def f(rng):
            e = lines_run(rng, n0, 6.0, c, dt, comp=comp)
            return hist(e.x, e.p, e.sg, n0), e.births / n0, (e.sg < 0).sum() / n0
        return f

    def par(n0):
        def f(rng):
            x, p, sg, ev = parents_run(rng, n0, 6.0, cell)
            return hist(x, p, sg, n0), ev / n0, (sg < 0).sum() / n0
        return f

    S = 4 if quick else 100
    print("  cell 0.25 x 0.125 unless marked; births per initial world")
    o = many(par(40000), S); summarise("parent events,     N0 = 4e4", o[0], R, *o[1:])
    par_b = np.mean(o[1])
    o = many(lin(40000, cell, 0.02), S); summarise("interacting lines, N0 = 4e4", o[0], R, *o[1:])
    big = 2 if quick else 4
    o = many(par(400000), big); summarise("parent events,     N0 = 4e5", o[0], R, *o[1:])
    o = many(lin(400000, cell, 0.02), big)
    summarise("interacting lines, N0 = 4e5", o[0], R, *o[1:])
    lin_b = np.mean(o[1])
    o = many(lin(400000, (0.125, 0.0625), 0.01), 1 if quick else 2)
    summarise("interacting lines, N0 = 4e5, cell 0.125 x 0.0625", o[0], R, *o[1:])
    o = many(lin(400000, cell, 0.02, comp=True), 2)
    summarise("the same, cell 0.25 x 0.125, sine force in flight", o[0], R, *o[1:])

    # identity: join one run, and where its folds fall
    n0 = 40000
    e = lines_run(np.random.default_rng(seed), n0, 6.0, cell, 0.02, track=True)
    car, fut, past, closed, folds = e.join()
    nneg = int((e.sg < 0).sum())
    print(f"  one run joined (N0 = {n0}): {e.births} pairs born, {e.annihilated} vanish at a face,"
          f" {e.cancelled} cancel in a cell;\n    directed worlds: {car} carriers (= N0: "
          f"{car == n0}), {fut} loops from the future (= negatons at T: {fut == nneg}),"
          f"\n    {past} loops from t = 0, {closed} closed; folds per carrier: mean "
          f"{folds.mean():.2f}, max {folds.max()}, with none {np.mean(folds == 0):.3f}")
    e = lines_run(np.random.default_rng(seed), 400000, 6.0, cell, 0.02, track=True)
    pts = np.concatenate(e.fold_at)
    from demo_directed_worlds import run as run28
    led = run28(np.random.default_rng(20261209))[0]
    par_pts = np.array([[b[0], b[1], b[2]] for b in led.births])
    print(f"  where pairs are born: |W| there over max |W| at that time (exact W)")
    typical = []
    for t, W in frames.items():
        if t >= 2.0:
            a = np.abs(W).ravel()
            o = np.sort(a)[::-1]
            typical.append(o[np.searchsorted(np.cumsum(o), 0.5 * o.sum())] / o[0])
    from scipy.interpolate import RegularGridInterpolator as RGI
    med = {}
    for name, q in (("interacting lines, N0 = 4e5", pts), ("parents (step 28's run)", par_pts)):
        val = []
        ft = np.array(sorted(frames))
        near = ft[np.argmin(np.abs(q[:, :1] - ft[None, :]), axis=1)]
        for t in ft[ft >= 2.0]:
            s = near == t
            if s.any():
                W = frames[t]
                val.append(np.abs(RGI((run.x, run.p), W, bounds_error=False, fill_value=0.0)(
                    q[s][:, 1:])) / np.abs(W).max())
        val = np.concatenate(val)
        med[name] = np.median(val)
        print(f"    {name}: median {np.median(val):.3f}, 90th percentile "
              f"{np.percentile(val, 90):.3f}")
    print(f"    for comparison, half of the unsigned density lies above {np.mean(typical):.3f}")
    return dict(B=B, par=par_b, lin=lin_b, pts=pts, par_pts=par_pts, frames=frames, run=run)


# ======================================================================
# Part D: the barrier
# ======================================================================
def barrier_strength(hp, width=BW):
    """Theta_V(X, xi) d(xi) of a Gaussian barrier at xi = q hp (closed form, Maple)."""
    nq = int(np.ceil(3.0 / (width * hp)))
    q = np.arange(1, nq + 1)
    xi = q * hp
    amp = 2 * np.sqrt(2 / np.pi) * B0 * width * np.exp(-2 * width ** 2 * xi ** 2) * hp
    return q, lambda x: amp[None, :] * np.sin(2 * np.outer(x, xi))


def barrier_run(rng, n0, cell, dt):
    q, st = barrier_strength(cell[1])
    x, p = rng.normal(BX0, BS, n0), rng.normal(BP0, 1 / (2 * BS), n0)
    e = InteractingLines(x, p, n0, lambda x, p, dt: (x + p * dt, p), list(q), st,
                         BBOX, cell, rng)
    return e.run(BT, dt)


def part_d(seed, quick):
    banner("Part D: a Gaussian barrier, every force by pushes (stochastic)")
    V = lambda x: B0 * np.exp(-x ** 2 / (2 * BW ** 2))
    psi0 = lambda x: np.exp(-(x - BX0) ** 2 / (4 * BS ** 2) + 1j * BP0 * x)
    t0 = time.time()
    reaches = (np.pi, 2 * np.pi, 4 * np.pi)
    run, rows, frames = exact_run(V, psi0, 48.0, 1152, BT, 100, p_crop=4.0, reaches=reaches)
    WT = frames[BT]
    rho = WT.sum(1) * run.dp
    Tq = float((rho[run.x > 1e-9].sum() + 0.5 * rho[np.abs(run.x) < 1e-9].sum()) * run.dx)
    rng = np.random.default_rng(seed)
    x, p = rng.normal(BX0, BS, 1_000_000), rng.normal(BP0, 1 / (2 * BS), 1_000_000)
    h = 0.01
    for _ in range(int(round(BT / h))):
        x += 0.5 * h * p
        p += h * x / BW ** 2 * V(x)
        x += 0.5 * h * p
    Tc = float((x > 0).mean())
    B = integral(rows, 1)
    print(f"  height {B0}, width {BW}, p0 = {BP0}, t = {BT:g}: transmission exact {Tq:.4f},"
          f" classical {Tc:.4f}\n  exact births int B dt = {B:.3f}, annihilations "
          f"{integral(rows, 2):.3f}, negative mass {rows[-1, 3]:.4f}, so |W| has L1 norm "
          f"{1 + 2 * rows[-1, 3]:.3f}\n  parent events of the compensated kernel per initial"
          f" world, at reach pi, 2 pi, 4 pi: "
          + ", ".join(f"{integral(rows, 4 + i):.1f}" for i in range(3))
          + f"\n    (minimal ensemble, step 27's count)  ({time.time() - t0:.0f} s)")
    bp = np.linspace(-8, 8, 129)
    R = to_cells(run, WT, GX, bp)
    out = None
    cases = [(100000, (0.25, 0.125), 0.02, 4), (400000, (0.25, 0.125), 0.02, 1),
             (400000, (0.125, 0.0625), 0.01, 1), (200000, (0.25, 0.125), 0.02, 1),
             (400000, (0.25, 0.0625), 0.02, 1), (2000, (0.5, 0.25), 0.05, 16)]
    if quick:
        cases = cases[:1] + cases[-1:]
    for n0, cell, dt, S in cases:
        t0 = time.time()
        T, b, mx, l1, aw = [], [], [], [], []
        for s in range(S):
            e = barrier_run(np.random.default_rng(seed + 300 + s), n0, cell, dt)
            H = np.histogram(e.x, GX, weights=e.sg.astype(float))[0] / n0
            T.append(float(e.sg[e.x > 0].sum()) / n0)
            b.append(e.births / n0); mx.append(e.x.size / n0); aw.append(e.n_away / n0)
            l1.append(np.abs(H - R.sum(1)).sum())
            if (n0 == 400000 and cell == (0.25, 0.125)) or out is None:
                out = (H, T[-1], b[-1])
        err = f" +- {np.std(T, ddof=1) / np.sqrt(S):.4f}" if S > 1 else ""
        print(f"  N0 = {n0:6d}, cell {cell[0]:g} x {cell[1]:g} (reach {np.pi / (2 * cell[1]):.1f}),"
              f" {S} seed(s): T = {np.mean(T):.4f}{err}; births {np.mean(b):.2f},"
              f" population at T {np.mean(mx):.2f};\n    L1 of the x marginal"
              f" {np.mean(l1):.3f}; left the box {np.mean(aw):.1e}  ({time.time() - t0:.0f} s)",
              flush=True)
    return dict(B=B, rows=rows, Tq=Tq, Tc=Tc, xcl=x, run=run, rho=rho, H=out[0], T=out[1], lin=out[2],
                gross=[integral(rows, 4 + i) for i in range(3)])


# ======================================================================
# Part E: long times
# ======================================================================
def part_e(seed, quick):
    banner("Part E: long times, the cell's decoherence (stochastic)")
    V = lambda x: 0.5 * OM ** 2 * x ** 2 + V1 * np.sin(K * x)
    psi0 = lambda x: np.exp(-(x - X0) ** 2 / (4 * SX ** 2))
    times = (6.0, 12.0) if quick else (6.0, 12.0, 24.0)
    run, rows, frames = exact_run(V, psi0, 20.0, 640, times[-1], 10 ** 9, keep=times)
    print("  overlap of two independent ensembles over the exact sum of W^2 on 0.25 x 0.125 cells"
          "\n  (1 = purity kept)")
    for T in times:
        R = to_cells(run, frames[T], BX, BP)
        r2 = (R ** 2).sum()
        res = []
        for name, fn in (
            ("parent events, N0 = 2e5, cell 0.25 x 0.125", lambda g: hist(
                *parents_run(g, 200000, T, (0.25, 0.125))[:3], 200000)),
            ("lines, N0 = 2e5, cell 0.25 x 0.125", lambda g: (lambda e: hist(
                e.x, e.p, e.sg, 200000))(lines_run(g, 200000, T, (0.25, 0.125), 0.02))),
            ("lines, N0 = 2e5, cell 0.125 x 0.0625", lambda g: (lambda e: hist(
                e.x, e.p, e.sg, 200000))(lines_run(g, 200000, T, (0.125, 0.0625), 0.01)))):
            H = [fn(np.random.default_rng(seed + 500 + s)) for s in range(2)]
            res.append((name, float((H[0] * H[1]).sum() / r2)))
        print(f"  t = {T:4g}: " + "; ".join(f"{n}: {v:.3f}" for n, v in res), flush=True)


# ======================================================================
# Part F: figures
# ======================================================================
def style():
    plt.rcParams.update({
        "font.size": 10, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
        "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False,
        "axes.spines.right": False, "axes.titlesize": 10.5, "axes.titlelocation": "left"})


def fig_line():
    """One line of step 28's toy density, against t, s and tau."""
    from scipy.integrate import solve_ivp
    from scipy.stats import norm
    S = 0.6
    a = lambda t: 0.75 * np.sin(np.pi * t / 10)
    da = lambda t: 0.075 * np.pi * np.cos(np.pi * t / 10)
    u = lambda t, p: (p - (-0.6 + 0.12 * t)) / S
    W = lambda t, p: norm.pdf(p) - a(t) * (1 - u(t, p) ** 2) * np.exp(-u(t, p) ** 2 / 2)
    F = lambda t, p: norm.cdf(p) - a(t) * S * u(t, p) * np.exp(-u(t, p) ** 2 / 2)
    J = lambda t, p: (da(t) * S * u(t, p)
                      - a(t) * 0.12 * (1 - u(t, p) ** 2)) * np.exp(-u(t, p) ** 2 / 2)
    lev = 0.40
    rhs = lambda s, y: [W(y[0], y[1]), J(y[0], y[1]), abs(W(y[0], y[1]))]
    node = lambda s, y: W(y[0], y[1])
    end = lambda s, y: y[0] - 10
    end.terminal = True
    r = solve_ivp(rhs, (0, 400), [0, norm.ppf(lev), 0], events=(node, end), rtol=1e-10,
                  atol=1e-12, max_step=0.05)
    t, p, tau = r.y
    fs, fy = r.t_events[0], r.y_events[0]
    print(f"  the line F = {lev}: max |F - {lev}| along it {np.abs(F(t, p) - lev).max():.1e};"
          f" ends at t = {t[-1]:.2f}, s = {r.t[-1]:.2f}, tau = {tau[-1]:.2f}")
    for s_, y in zip(fs, fy):
        print(f"    fold at t = {y[0]:.4f}, P = {y[1]:.4f}, s = {s_:.2f}, tau = {y[2]:.2f},"
              f" |W| = {abs(W(y[0], y[1])):.0e}")
    fig, ax = plt.subplots(1, 3, figsize=(12, 4.3), constrained_layout=True)
    k = np.searchsorted(r.t, fs)
    seg = [(0, k[0], C1), (k[0], k[1] + 1, C2), (k[1], t.size, C1)]
    for i, xx in enumerate((None, r.t, tau)):
        for i0, i1, col in seg:
            X, Yv = (t[i0:i1], p[i0:i1]) if i == 0 else (xx[i0:i1], t[i0:i1])
            ax[i].plot(X, Yv, color=col, lw=2.4, solid_capstyle="round")
        for j, mk in ((0, "v"), (1, "^")):
            y = fy[j]
            X, Yv = [(y[0], y[1]), (fs[j], y[0]), (y[2], y[0])][i]
            ax[i].plot(X, Yv, mk, color=INK, ms=9, mec="white", zorder=5)
        ax[i].grid(color=GRID, lw=0.7)
        ax[i].set_axisbelow(True)
    ta, tb = fy[0][0], fy[1][0]
    lo, hi = p.min() - 0.22, p.max() + 0.42
    ax[0].set(xlim=(0, 10), ylim=(lo, hi), xlabel="laboratory time $t$", ylabel="momentum $P$",
              title="(a) One world's line, seen in $(t, P)$")
    for x, n in zip((tb / 2, (ta + tb) / 2, (ta + 10) / 2),
                    ("1 crossing", "3 crossings\n(2 - 1)", "1 crossing")):
        ax[0].axvline(x, color=MUTED, lw=1, ls="--")
        ax[0].text(x + 0.1, hi - 0.03, n, va="top", fontsize=9)
    ax[0].text(fy[1][0] - 0.2, fy[1][1] - 0.02, "birth", ha="right", fontsize=9.5)
    ax[0].text(ta + 0.25, fy[0][1] + 0.03, "annihilation", fontsize=9.5)
    ax[1].set(xlabel="flux parameter $s$  ($dt/ds = W$)", ylabel="laboratory time $t$",
              title="(b) Against $s$: smooth, flat at a fold")
    ax[2].set(xlabel=r"path time $\tau$  ($dt/d\tau = \sigma = \pm1$)",
              ylabel="laboratory time $t$",
              title=r"(c) Against $\tau$: slope $\pm1$, a corner at a fold")
    ax[1].plot([], [], color=C1, lw=2.4, label=r"$W > 0$, $\sigma = +1$: a positon")
    ax[1].plot([], [], color=C2, lw=2.4, label=r"$W < 0$, $\sigma = -1$: a negaton")
    ax[1].legend(frameon=False, fontsize=9, loc="upper left")
    save_fig(fig, "interacting_lines_parameters.png")


def fig_main(b, c, d):
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.2), constrained_layout=True)
    a = axs[0, 0]
    for y, p, cov in ((5, .55, 1), (4, -.35, 1), (3, .2, 1), (2, 1.55, 0), (1, -1.7, 0)):
        col = C1 if cov else "#b4b3ad"
        a.plot([p - 1, p + 1], [y, y], color=col, lw=2.5, solid_capstyle="round")
        a.plot(p, y, "o", color=col, ms=9, mec="white", mew=1.5)
    a.axvline(0, color=INK, lw=1.2, ls="--")
    a.text(0.05, 5.55, "$P$: the momentum a world is pushed across", fontsize=9.5)
    a.text(2.72, 4, "straddle $P$:\nthey push", va="center", ha="right")
    a.text(2.72, 1.35, "do not reach $P$:\nno push", va="center", ha="right", color=MUTED)
    a.annotate("", (0.55, 0.25), (0, 0.25), arrowprops=dict(arrowstyle="-|>", color=C2, lw=2.5))
    a.text(0.66, 0.25, r"flux $= \Theta_V\times$ (net number that straddle)", va="center",
           fontsize=9.5)
    a.set(xlim=(-2.8, 2.8), ylim=(-0.1, 6), yticks=[],
          xlabel="momentum, for worlds at one position $X$",
          title="(a) The rule: a world is pushed by those whose chord covers it")
    a.set_xticks([-1, 0, 1], [r"$P-\xi$", "$P$", r"$P+\xi$"])
    a.spines["left"].set_visible(False)

    j, ex, W = b["j"], b["ex"], b["W"]
    m = (j >= -10) & (j <= 4)
    a = axs[0, 1]
    a.bar(j[m], ex[m], width=0.7, color="#b9d3f2", label=r"exact, $J_{-j}(2\gamma t)$")
    a.plot(j[m], W[m], "o", color=C1, ms=7, mec="white",
           label="interacting lines, $10^5$ worlds, no sea")
    a.axhline(0, color=MUTED, lw=0.8)
    a.grid(axis="y", color=GRID, lw=0.8)
    a.set_axisbelow(True)
    a.legend(frameon=False, loc="lower left", fontsize=9)
    a.set(xlabel="momentum site $j$", ylabel="$W_j$ at $t = 3$", ylim=(-0.62, 0.55),
          xticks=range(-10, 5, 2), title="(b) Step 29's model, without a sea")

    a = axs[1, 0]
    gc = 0.5 * (GX[1:] + GX[:-1])
    hx = GX[1] - GX[0]
    hc = np.histogram(d["xcl"], GX)[0] / d["xcl"].size
    a.plot(gc, hc / hx, color="#8f8e88", lw=1.6, ls="--",
           label=f"classical, $T = {d['Tc']:.3f}$")
    a.plot(d["run"].x, d["rho"], color=C2, lw=2, label=f"Schrödinger, $T = {d['Tq']:.3f}$")
    a.plot(gc, d["H"] / hx, "o", color=C1, ms=3.6,
           label=f"interacting lines, $T = {d['T']:.3f}$")
    a.axvspan(-BW, BW, color=GRID, zorder=0)
    a.set(xlim=(-22, 17), ylim=(0, 0.16), xlabel="$x$", ylabel=f"density at $t = {BT:g}$",
          title="(c) Tunnelling through a Gaussian barrier (grey)")
    a.legend(frameon=False, fontsize=9, loc="upper left")

    a = axs[1, 1]
    rows = [("Step 29's model, $t = 3$", (np.exp(2 * G29 * T29) - 1) / 2, b["lin"], b["B"]),
            ("Step 28's run, $t = 6$", c["par"], c["lin"], c["B"]),
             (f"Barrier, $t = {BT:g}$\n(parents: compensated\nkernel, reach $2\\pi$)",
              d["gross"][1], d["lin"], d["B"])]
    for i, (lab, e, li, xct) in enumerate(rows):
        y = 2 - i
        a.plot([li, e], [y, y], color=GRID, lw=3, zorder=1)
        a.plot(e, y, "s", color=C2, ms=9, label="one event per parent" if i == 0 else None)
        a.plot(li, y, "o", color=C1, ms=10, label="interacting lines" if i == 0 else None)
        a.plot(xct, y, "|", color=INK, ms=24, mew=2)
        a.text(e * 1.18, y, f"{e:.3g}", va="center")
        a.text(li, y + 0.2, f"{li:.3g}", ha="center")
    a.plot([], [], "|", color=INK, ms=11, mew=2, label="exact flux of folds through $W = 0$")
    a.set_xscale("log")
    a.set(xlim=(0.12, 100), ylim=(-0.5, 3.7), xlabel="pairs born per initial world (log scale)",
          title="(d) Pairs born: interacting lines against parent events")
    a.set_yticks([2, 1, 0], [r[0] for r in rows], color=INK)
    a.grid(axis="x", color=GRID, lw=0.8)
    a.set_axisbelow(True)
    a.legend(frameon=False, fontsize=9, loc="upper right")
    save_fig(fig, "interacting_lines.png")


def fig_where(c, t=5.0):
    run, W = c["run"], c["frames"][t]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.6), constrained_layout=True, sharey=True)
    v = np.abs(W).max()
    sel_x = np.abs(run.x) < 10
    for a, q, lab in ((axs[0], c["pts"], "(a) Interacting lines: pairs born"),
                      (axs[1], c["par_pts"], "(b) Parent events: the parents")):
        im = a.pcolormesh(run.x[sel_x], run.p, W[sel_x].T, cmap="RdBu_r", vmin=-v, vmax=v,
                          shading="nearest", rasterized=True, alpha=0.55)
        a.contour(run.x[sel_x], run.p, W[sel_x].T, [0.0], colors=INK, linewidths=0.6)
        s = np.abs(q[:, 0] - t) < 0.1
        z = q[s]
        z = z[np.random.default_rng(0).permutation(len(z))[:500]]
        a.plot(z[:, 1], z[:, 2], ".", color="k", ms=3.5)
        a.set(xlabel="$x$", title=f"{lab}, $|t - {t:g}| < 0.1$ ({min(500, int(s.sum()))} shown)",
              xlim=(-6, 8), ylim=(-3.2, 2.6))
    axs[0].set_ylabel("$p$")
    fig.colorbar(im, ax=axs, label="$W$ (exact); black line: $W = 0$", shrink=0.9)
    save_fig(fig, "interacting_lines_folds.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default="ABCDEF")
    ap.add_argument("--seed", type=int, default=20261223)
    ap.add_argument("--quick", action="store_true", help="fewer seeds and cases")
    args = ap.parse_args()
    t0 = time.time()
    b = c = d = None
    if "A" in args.parts:
        part_a()
    if "B" in args.parts:
        b = part_b(args.seed)
    if "C" in args.parts:
        c = part_c(args.seed, args.quick)
    if "D" in args.parts:
        d = part_d(args.seed, args.quick)
    if "E" in args.parts:
        part_e(args.seed, args.quick)
    if "F" in args.parts:
        banner("Part F: figures")
        style()
        fig_line()
        if c:
            fig_where(c)
        if b and c and d:
            fig_main(b, c, d)
    print(f"\ndone in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
