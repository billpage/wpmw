#!/usr/bin/env python3
r"""
Directed worlds: the events of a signed-particle run joined into worlds that
carry a direction in time, sigma = dt/dtau = +-1, as in Stueckelberg's picture.

Companion to docs/analysis/lines_that_turn_in_time.md (step 28), section 8 (prefix LT).

Model (as in src/demo_event_driven_branching.py and the supplement
poisson_kicks_and_pair_branching.md):  V(x) = omega^2 x^2/2 + V1 sin(k x),
hbar = m = 1, omega = 0.4, V1 = 0.5, k = 1, initial Gaussian at rest at
x0 = 6, sigma_x = 0.7.  The quadratic part is the exact classical flow; the
sine acts by events on a Poisson clock (thinning): a parent at (x, p) persists
and two children are born at p - k/2 with sign s sgn(Gamma) and at p + k/2
with sign -s sgn(Gamma), Gamma = V1 cos(k x) (Takabayasi's single mode, the
exact QLE generator).  Opposite signs in one phase-space cell are cancelled at
synchronisation times (contact recombination: no parent).

Parts
  A  (SymPy, exact)  Stueckelberg's Hamiltonian with lapse sigma,
     K = sigma (H + p_t) on K = 0: its flow, laboratory-time motion the same
     for either sigma, and the two maps that flip sigma (reversing tau, and
     time reversal (t, p, sigma) -> (-t, -p, -sigma)), both keeping K = 0; a
     fold P -> 2P' - P, sigma -> -sigma keeps sigma (P - P') unchanged.
  B  (numerical)  the run, every event and cancellation logged with the
     worlds it joins; the ensemble against the exact Schroedinger marginals.
  C  (numerical)  the join: each birth joins its two children at their start,
     each cancellation joins the two worlds at their end.  Every chain is a
     directed world.  Counts by kind (carriers from t = 0 to T, loops from the
     future, closed loops), turns, the reflection law at births, contact
     jumps, and the slice counts of the directed worlds against the signed
     ensemble on six slices.
  D  figure.

The statements about chains that hold for any run (the net crossing of a
directed world depends only on its ends; the four readings of a turn change W
in the same way) are proved in lean/Wpmw/DirectedWorlds.lean.

Run:
    WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_directed_worlds.py
    (about a minute; --parts A for the exact checks alone)
"""
from __future__ import annotations

import argparse
import time

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from wpmwlib.wpmw_utils import output_path, docs_path

OM, V1, K = 0.4, 0.5, 1.0
A = 0.5 * K                         # hbar k / 2
X0, SX = 6.0, 0.7
SP = 1.0 / (2 * SX)
T_END, T_SYNC = 6.0, 0.05
CELL = (0.25, 0.125)
N0 = 40000
SLICES = (1.0, 2.0, 3.0, 4.0, 5.0, 6.0)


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
    banner("Part A: Stueckelberg's Hamiltonian with lapse sigma (SymPy, exact)")
    t, x, p, pt, m, sg = sp.symbols("t x p p_t m sigma", real=True)
    V = sp.Function("V")(x)
    H = p ** 2 / (2 * m) + V
    Kh = sg * (H + pt)

    def flow(Kf):        # canonical pairs (t, p_t), (x, p)
        return [sp.diff(Kf, pt), -sp.diff(Kf, t), sp.diff(Kf, p), -sp.diff(Kf, x)]

    f = [sp.simplify(e.subs(pt, -H)) for e in flow(Kh)]
    print(f"  on K = 0: dt/dtau, dp_t/dtau, dx/dtau, dp/dtau =\n    {f}")
    print("  (a world with sigma = -1 runs Hamilton's equations backward in t)")
    print(f"  in laboratory time: dx/dt = {sp.simplify(f[2] / f[0])}, "
          f"dp/dt = {sp.simplify(f[3] / f[0])}  (either sigma)")
    # two maps that flip sigma; a solution's derivatives at (t, x, p) are
    # a = dt/dtau, b = dx/dtau, c = dp/dtau, given by f with sign sigma
    a, b, c = f[0], f[2], f[3]
    eqs = lambda s_, x_, p_: (s_, s_ * p_ / m, -s_ * sp.diff(V, x).subs(x, x_))
    # (i) reverse tau: same point, all derivatives negated, sigma -> -sigma
    lhs = (-a, -b, -c)
    rhs = eqs(-sg, x, p)
    print("  reverse tau, sigma -> -sigma: residuals "
          f"{[sp.simplify(l - r) for l, r in zip(lhs, rhs)]}")
    # (ii) time reversal: point (-t, x, -p), derivatives (-a, b, -c)
    lhs = (-a, b, -c)
    rhs = eqs(-sg, x, -p)
    print("  time reversal (t, p, sigma) -> (-t, -p, -sigma): residuals "
          f"{[sp.simplify(l - r) for l, r in zip(lhs, rhs)]}")
    KT = Kh.subs({sg: -sg, p: -p}, simultaneous=True)
    print(f"  and K -> {sp.factor(KT)}\n    (= -K, so K = 0 is kept)")
    # the lapse taken from the field instead: K = W p_t + Phi, on its zero set
    W = sp.Function("W")(t, x, p)
    Phi = sp.Function("Phi")(t, x, p)
    K2 = W * pt + Phi
    f2 = [sp.simplify(e.subs(pt, sp.solve(K2, pt)[0])) for e in flow(K2)]
    h = Phi / W
    print("  lapse W(t, x, p) instead: K = W p_t + Phi on K = 0 gives\n    dx/dtau - W d_p(Phi/W)"
          f" = {sp.simplify(f2[2] - W * sp.diff(h, p))}, dp/dtau + W d_x(Phi/W) ="
          f" {sp.simplify(f2[3] + W * sp.diff(h, x))}")
    print("  (W times a Hamiltonian flow: it stops where W = 0, so it cannot fold)")
    Pp = sp.Symbol("P'", real=True)
    before = sg * (p - Pp)
    after = (-sg) * ((2 * Pp - p) - Pp)
    print(f"  fold P -> 2P' - P, sigma -> -sigma: sigma (P - P') after - before"
          f" = {sp.simplify(after - before)}")
    # relativistic form of the turn: point reflection of the 4-velocity X through
    # the parent's Y in velocity space, 2 gamma_XY Y - X (Oziewicz project, MC1(3))
    c, u, v = sp.symbols("c u v", positive=True)
    g = lambda a, b: -a[0] * b[0] + a[1] * b[1]
    gu, gv = 1 / sp.sqrt(1 - u ** 2 / c ** 2), 1 / sp.sqrt(1 - v ** 2 / c ** 2)
    Xv = [gv * c, gv * v]
    Yv = [gu * c, gu * u]
    gam = -g(Xv, Yv) / c ** 2
    R = [2 * gam * Yv[k] - Xv[k] for k in range(2)]
    ser = sp.expand(sp.series(c * R[1] / R[0], c, sp.oo, 3).removeO())
    lead = ser.coeff(c, 0)
    corr = sp.factor(ser.coeff(c, -2))
    print(f"  4-velocity X through Y: g(R, R) + c^2 = {sp.simplify(g(R, R) + c ** 2)};"
          f"\n    velocity of R = {lead} + ({corr})/c^2 + O(1/c^4)")
    print("  lab frame: dx/dtau jumps by "
          f"{sp.simplify((-sg) * (2 * Pp - p) / m - sg * p / m)}"
          "  (zero in the parent's frame, P' = 0)")


# ======================================================================
# Part B: the run, with every world tracked
# ======================================================================
def flow(x, p, dt):
    c, s = np.cos(OM * dt), np.sin(OM * dt)
    return x * c + p * s / OM, -x * OM * s + p * c


class Ledger:
    """Segments (one per signed world of the run) and the events joining them."""

    def __init__(self):
        self.sign, self.t0, self.x0, self.p0 = [], [], [], []
        self.t1, self.x1, self.p1 = {}, {}, {}
        self.start = []                 # ("init", None) or ("birth", event index)
        self.end = {}                   # id -> ("final"/"cancel", index)
        self.births = []                # (t, x, p_parent, parent, lo_child, hi_child)
        self.cancels = []               # (t, pos_id, neg_id)

    def new(self, sign, t, x, p, kind, ref):
        i = len(self.sign)
        self.sign.append(int(sign)); self.t0.append(t); self.x0.append(x)
        self.p0.append(p); self.start.append((kind, ref))
        return i

    def close(self, i, t, x, p, kind, ref):
        self.t1[i], self.x1[i], self.p1[i] = t, x, p
        self.end[i] = (kind, ref)


def run(rng):
    led = Ledger()
    x = rng.normal(X0, SX, N0)
    p = rng.normal(0.0, SP, N0)
    sg = np.ones(N0, np.int64)
    ids = np.array([led.new(1, 0.0, xi, pi, "init", None) for xi, pi in zip(x, p)])
    snaps = {}
    t = 0.0
    n_sync = int(round(T_END / T_SYNC))
    for js in range(1, n_sync + 1):
        t1 = js * T_SYNC
        tcur = np.full(x.size, t)
        out = []
        while x.size:
            tau = rng.exponential(1.0 / V1, x.size)
            tn = tcur + tau
            fin = tn >= t1
            if fin.any():
                xf, pf = flow(x[fin], p[fin], t1 - tcur[fin])
                out.append((xf, pf, sg[fin], ids[fin]))
            keep = ~fin
            x, p, sg, ids, tcur, tn = x[keep], p[keep], sg[keep], ids[keep], tcur[keep], tn[keep]
            if not x.size:
                break
            x, p = flow(x, p, tn - tcur)
            tcur = tn
            acc = rng.random(x.size) * V1 < V1 * np.abs(np.cos(K * x))
            if not acc.any():
                continue
            sgam = np.sign(np.cos(K * x[acc])).astype(np.int64)
            xa, pa, sa, ta, ia = x[acc], p[acc], sg[acc], tcur[acc], ids[acc]
            lo_s, hi_s = sa * sgam, -sa * sgam
            lo_id = np.empty(xa.size, np.int64)
            hi_id = np.empty(xa.size, np.int64)
            for j in range(xa.size):
                e = len(led.births)
                lo_id[j] = led.new(lo_s[j], ta[j], xa[j], pa[j] - A, "birth", e)
                hi_id[j] = led.new(hi_s[j], ta[j], xa[j], pa[j] + A, "birth", e)
                led.births.append((ta[j], xa[j], pa[j], int(ia[j]),
                                   int(lo_id[j]), int(hi_id[j])))
            x = np.concatenate([x, xa, xa])
            p = np.concatenate([p, pa - A, pa + A])
            sg = np.concatenate([sg, lo_s, hi_s])
            ids = np.concatenate([ids, lo_id, hi_id])
            tcur = np.concatenate([tcur, ta, ta])
        x = np.concatenate([o[0] for o in out])
        p = np.concatenate([o[1] for o in out])
        sg = np.concatenate([o[2] for o in out])
        ids = np.concatenate([o[3] for o in out])
        t = t1
        # contact cancellation, cell by cell, partners at random
        ix = np.floor(x / CELL[0]).astype(np.int64)
        ip = np.floor(p / CELL[1]).astype(np.int64)
        cid = ix * 1_000_003 + ip
        order = np.lexsort((rng.random(x.size), sg, cid))
        dead = np.zeros(x.size, bool)
        cs, ss = cid[order], sg[order]
        bounds = np.flatnonzero(np.diff(cs)) + 1
        for grp in np.split(order, bounds):
            g_s = sg[grp]
            neg, pos = grp[g_s < 0], grp[g_s > 0]
            n = min(neg.size, pos.size)
            for a_, b_ in zip(pos[:n], neg[:n]):
                c = len(led.cancels)
                led.cancels.append((t, int(ids[a_]), int(ids[b_])))
                led.close(int(ids[a_]), t, x[a_], p[a_], "cancel", c)
                led.close(int(ids[b_]), t, x[b_], p[b_], "cancel", c)
                dead[a_] = dead[b_] = True
        x, p, sg, ids = x[~dead], p[~dead], sg[~dead], ids[~dead]
        for s in SLICES:
            if abs(s - t) < 1e-9:
                snaps[s] = (x.copy(), p.copy(), sg.copy())
    for i, xi, pi in zip(ids, x, p):
        led.close(int(i), T_END, xi, pi, "final", None)
    return led, snaps, (x, p, sg)


def reference(times):
    """Split-step Schroedinger: x and p marginals at the given times."""
    ns, ls = 4096, 80.0
    xs = (np.arange(ns) - ns // 2) * (ls / ns)
    dx = ls / ns
    ks = 2 * np.pi * np.fft.fftfreq(ns, d=dx)
    Vx = 0.5 * OM ** 2 * xs ** 2 + V1 * np.sin(K * xs)
    psi = ((2 * np.pi * SX ** 2) ** -0.25
           * np.exp(-(xs - X0) ** 2 / (4 * SX ** 2))).astype(complex)
    dt = 0.0025
    hv, kin = np.exp(-0.5j * Vx * dt), np.exp(-0.5j * ks ** 2 * dt)
    out = {}
    for i in range(1, int(round(max(times) / dt)) + 1):
        psi = hv * np.fft.ifft(kin * np.fft.fft(hv * psi))
        for tt in times:
            if i == int(round(tt / dt)):
                phik = np.fft.fftshift(np.fft.fft(psi)) * dx / np.sqrt(2 * np.pi)
                kk = np.fft.fftshift(ks)
                out[tt] = (xs, np.abs(psi) ** 2, kk, np.abs(phik) ** 2)
    return out


def part_b(rng):
    banner("Part B: the run (numerical)")
    t0 = time.time()
    led, snaps, fin = run(rng)
    n_seg = len(led.sign)
    xT, pT, sT = fin
    print(f"  N0 = {N0}, T = {T_END}, sync every {T_SYNC}, cell {CELL}; "
          f"{time.time() - t0:.0f} s")
    print(f"  births (events at parents): {len(led.births)}; contact "
          f"cancellations: {len(led.cancels)}; signed worlds in all: {n_seg}")
    print(f"  at T: {int((sT > 0).sum())} positons, {int((sT < 0).sum())} negatons,"
          f" net {int(sT.sum())}")
    ref = reference([T_END])[T_END]
    xs, rx, ks, rk = ref
    bx = np.linspace(-6, 14, 81)
    bp = np.linspace(-4, 4, 65)
    hx = np.histogram(xT, bx, weights=sT)[0] / (N0 * np.diff(bx))
    hp = np.histogram(pT, bp, weights=sT)[0] / (N0 * np.diff(bp))
    cx = 0.5 * (bx[1:] + bx[:-1]); cp = 0.5 * (bp[1:] + bp[:-1])
    ex = np.interp(cx, xs, rx); ep = np.interp(cp, ks, rk)
    print(f"  x marginal at T against Schroedinger: L1 = "
          f"{np.sum(np.abs(hx - ex)) * np.diff(bx)[0]:.3f}; "
          f"p marginal: L1 = {np.sum(np.abs(hp - ep)) * np.diff(bp)[0]:.3f}")
    # the same distance for N0 samples of the exact marginals: the noise floor
    jit = lambda g: (rng.random(N0) - 0.5) * (g[1] - g[0])     # spread over a grid cell
    nx = np.histogram(rng.choice(xs, N0, p=rx / rx.sum()) + jit(xs), bx)[0] / (N0 * np.diff(bx))
    nk = np.histogram(rng.choice(ks, N0, p=rk / rk.sum()) + jit(ks), bp)[0] / (N0 * np.diff(bp))
    print(f"  noise floor, {N0} exact samples in the same bins: x "
          f"{np.sum(np.abs(nx - ex)) * np.diff(bx)[0]:.3f}, p "
          f"{np.sum(np.abs(nk - ep)) * np.diff(bp)[0]:.3f}\n    (the signed ensemble has "
          f"{len(sT)} members, and cell cancellation biases it: supplement X, X5)")
    return led, snaps, (cx, hx, ex, cp, hp, ep)


# ======================================================================
# Part C: the join
# ======================================================================
def join(led):
    n = len(led.sign)
    partner = {}                       # endpoint (i, 0 start / 1 end) -> endpoint
    for (_, _, _, _, lo, hi) in led.births:
        partner[(lo, 0)] = (hi, 0); partner[(hi, 0)] = (lo, 0)
    for (_, a, b) in led.cancels:
        partner[(a, 1)] = (b, 1); partner[(b, 1)] = (a, 1)
    free = [(i, 0) for i in range(n) if led.start[i][0] == "init"] + \
           [(i, 1) for i in range(n) if led.end[i][0] == "final"]
    seen = np.zeros(n, bool)
    worlds = []
    for ep in free:
        if seen[ep[0]]:
            continue
        chain, cur = [], ep
        while True:
            i, side = cur
            seen[i] = True
            chain.append((i, side))            # entered segment i at `side`
            other = (i, 1 - side)
            if other not in partner:
                break
            cur = partner[other]
        worlds.append(("chain", chain))
    for i in range(n):
        if seen[i]:
            continue
        chain, cur = [], (i, 0)
        while not seen[cur[0]]:
            seen[cur[0]] = True
            chain.append(cur)
            cur = partner[(cur[0], 1 - cur[1])]
        worlds.append(("cycle", chain))
    return worlds


def orient(led, chain):
    """Direction of each piece, sigma = +1 if run from its start to its end.
    A consistent directed world runs every positon forward and every negaton
    backward (or the reverse throughout, which is the same world read from its
    other end)."""
    sig = np.array([1 if side == 0 else -1 for (_, side) in chain])
    sgn = np.array([led.sign[i] for (i, _) in chain])
    if np.all(sig == sgn):
        return chain, sig, True
    if np.all(sig == -sgn):
        rev = [(i, 1 - side) for (i, side) in reversed(chain)]
        return rev, -sig[::-1], True
    return chain, sig, False


def turn_times(led, chain):
    """Times t_0, ..., t_N at the ends of the pieces, in tau order."""
    ts = []
    for k, (i, side) in enumerate(chain):
        a, b = (led.t0[i], led.t1[i]) if side == 0 else (led.t1[i], led.t0[i])
        if k == 0:
            ts.append(a)
        ts.append(b)
    return np.array(ts)


def part_c(led, snaps):
    banner("Part C: joining the run into directed worlds (numerical)")
    worlds = join(led)
    kinds = {"carrier": [], "future loop": [], "start loop": [], "closed": []}
    bad = 0
    oriented = []
    for kind, ch in worlds:
        ch, sig, ok = orient(led, ch)
        bad += not ok
        ts = turn_times(led, ch)
        if kind == "cycle":
            k = "closed"
        else:
            e0 = 0.0 if abs(ts[0]) < 1e-12 else T_END
            e1 = 0.0 if abs(ts[-1]) < 1e-12 else T_END
            k = {(0.0, T_END): "carrier", (T_END, T_END): "future loop",
                 (0.0, 0.0): "start loop", (T_END, 0.0): "carrier"}[(e0, e1)]
        kinds[k].append((ch, sig, ts))
        oriented.append((k, ch, sig, ts))
    print(f"  directed worlds: {len(worlds)}; inconsistent orientations: {bad}")
    for k, v in kinds.items():
        print(f"    {k:12s} {len(v):6d}")
    nneg_T = sum(1 for i, e in led.end.items() if e[0] == "final" and led.sign[i] < 0)
    npos_T = sum(1 for i, e in led.end.items() if e[0] == "final" and led.sign[i] > 0)
    print(f"  carriers = N0: {len(kinds['carrier']) == N0}; loops from the future"
          f" = negatons at T: {len(kinds['future loop']) == nneg_T};\n    positons at T ="
          f" N0 + loops: {npos_T == N0 + len(kinds['future loop'])}")
    # turns
    turns = np.array([len(s) - 1 for (_, s, _) in kinds["carrier"]])
    print(f"  turns per carrier: mean {turns.mean():.2f}, max {turns.max()}, "
          f"with at least one turn {np.mean(turns > 0):.3f}")
    back = []
    for (ch, sig, ts) in kinds["carrier"]:
        dur = np.abs(np.diff(ts))
        back.append(dur[sig < 0].sum() / dur.sum())
    short = long_ = 0
    for (ch, sig, ts) in kinds["carrier"]:
        dur = np.abs(np.diff(ts))[sig < 0]
        short += int((dur < T_SYNC).sum()); long_ += int((dur >= T_SYNC).sum())
    print(f"  backward pieces of carriers: {short} shorter than one sync interval"
          f"\n    (a contact turn then a birth: from outside, a kink), {long_} longer")
    print(f"  share of a carrier's tau spent running backward: mean "
          f"{np.mean(back):.3f}, max {np.max(back):.3f}")
    fl = [len(s) for (_, s, _) in kinds["future loop"]]
    if fl:
        print(f"  pieces per loop from the future: mean {np.mean(fl):.2f}, max {max(fl)}")
    # reflection law at births, in tau order: in at the negative child, out at
    # the positive one, P_in + P_out = 2 P_parent
    res, dsm = 0.0, 0.0
    for (tb, xb, pb, par, lo, hi) in led.births:
        res = max(res, abs(led.p0[lo] + led.p0[hi] - 2 * pb))
        neg, pos = (lo, hi) if led.sign[lo] < 0 else (hi, lo)
        # parent frame: sigma (P - P') before (sigma = -1) and after (+1)
        dsm = max(dsm, abs(-1 * (led.p0[neg] - pb) - (+1) * (led.p0[pos] - pb)))
    print(f"  births: max |P_in + P_out - 2 P_parent| = {res:.1e};\n    max change of "
          f"sigma (P - P') across the fold = {dsm:.1e}")
    dxs = [abs(led.x1[a] - led.x1[b]) for (_, a, b) in led.cancels]
    dps = [abs(led.p1[a] - led.p1[b]) for (_, a, b) in led.cancels]
    print(f"  contact turns (no parent): mean |dx| {np.mean(dxs):.3f}, mean |dp| "
          f"{np.mean(dps):.3f} (cell {CELL})")
    # slice counts: directed worlds against the signed ensemble
    print("  slice counts, directed worlds against the signed ensemble "
          "(on a 0.5 x 0.5 mesh):")
    for s in SLICES:
        xs_, ps_, ss_ = snaps[s]
        key_e = {}
        for xi, pi, si in zip(xs_, ps_, ss_):
            c = (int(np.floor(xi / 0.5)), int(np.floor(pi / 0.5)))
            key_e[c] = key_e.get(c, 0) + int(si)
        key_w, net = {}, {"carrier": set(), "future loop": set(), "closed": set(),
                          "start loop": set()}
        for (k, ch, sig, ts) in oriented:
            tot = 0
            for (i, side), sgm in zip(ch, sig):
                a, b = led.t0[i], led.t1[i]
                if a < s <= b - 1e-12 or (a < s and abs(b - T_END) < 1e-12
                                          and abs(s - T_END) < 1e-12):
                    xi, pi = flow(led.x0[i], led.p0[i], s - a)
                    c = (int(np.floor(xi / 0.5)), int(np.floor(pi / 0.5)))
                    key_w[c] = key_w.get(c, 0) + int(sgm)
                    tot += int(sgm)
            net[k].add(tot)
        cells = set(key_e) | set(key_w)
        diff = max(abs(key_e.get(c, 0) - key_w.get(c, 0)) for c in cells)
        print(f"    t = {s:g}: max cell difference {diff}; net count per world: "
              + ", ".join(f"{k} {sorted(v)}" for k, v in net.items() if v))
    return kinds


# ======================================================================
# Part D: figure
# ======================================================================
RED, BLUE = "#c0392b", "#2c6fbb"


def draw_world(ax_p, ax_x, led, ch, sig, lw=1.6):
    for n, ((i, side), sgm) in enumerate(zip(ch, sig)):
        tt = np.linspace(led.t0[i], led.t1[i], 60)
        xx, pp = flow(led.x0[i], led.p0[i], tt - led.t0[i])
        col = RED if sgm > 0 else BLUE
        ax_p.plot(tt, pp, color=col, lw=lw)
        if tt[-1] - tt[0] > 0.3:                  # number the pieces in tau order
            ax_p.text(tt[30], pp[30], f" {n + 1}", color=col, fontsize=9,
                      va="bottom", fontweight="bold")
        if ax_x is not None:
            ax_x.plot(tt, xx, color=col, lw=lw)
    for k in range(len(ch) - 1):
        (i, _), (j, sj) = ch[k], ch[k + 1]
        if sj == 0 and led.start[j][0] == "birth":
            tb, xb, pb = led.births[led.start[j][1]][:3]
            ax_p.plot([tb, tb], [led.p0[i], led.p0[j]], color="0.4", lw=0.8, ls=":")
            ax_p.plot(tb, pb, "o", color="k", ms=4, zorder=5)
            if ax_x is not None:
                ax_x.plot(tb, xb, "o", color="k", ms=4, zorder=5)
        else:
            ax_p.plot([led.t1[i], led.t1[j]], [led.p1[i], led.p1[j]], color="0.4",
                      lw=0.8, ls=":")
            ax_p.plot(led.t1[j], led.p1[j], "x", color="k", ms=5, zorder=5)
            if ax_x is not None:
                ax_x.plot(led.t1[j], led.x1[j], "x", color="k", ms=5, zorder=5)


def part_d(led, kinds, marg):
    banner("Part D: figure")
    car = [w for w in kinds["carrier"] if len(w[1]) - 1 == 6]
    car = sorted(car, key=lambda w: -np.abs(np.diff(w[2]))[w[1] < 0].sum())
    floops = sorted(kinds["future loop"], key=lambda w: -len(w[1]))
    fl = [w for w in floops if len(w[1]) == 4] or floops
    fig, axs = plt.subplots(2, 2, figsize=(12, 8.2))
    ch, sig, ts = car[0]
    draw_world(axs[0, 0], axs[0, 1], led, ch, sig)
    axs[0, 0].set_title("(a) a carrier with six turns, in (t, p); pieces numbered in tau order", fontsize=10)
    axs[0, 1].set_title("(b) the same world in (t, x)", fontsize=10)
    ch, sig, ts = fl[0]
    draw_world(axs[1, 0], None, led, ch, sig)
    axs[1, 0].set_title("(c) a loop from the future, in (t, p)", fontsize=10)
    for a in (axs[0, 0], axs[1, 0]):
        a.set_xlabel("t"); a.set_ylabel("p")
        a.plot([], [], color=RED, lw=2, label="sigma = +1")
        a.plot([], [], color=BLUE, lw=2, label="sigma = -1")
        a.plot([], [], "o", color="k", ms=4, label="parent at a birth")
        a.plot([], [], "x", color="k", ms=5, label="contact turn")
        a.legend(fontsize=8, loc="best")
    axs[0, 1].set_xlabel("t"); axs[0, 1].set_ylabel("x")
    cx, hx, ex, cp, hp, ep = marg
    axs[1, 1].step(cp, hp, where="mid", color="k", lw=1, label="signed ensemble")
    axs[1, 1].plot(cp, ep, color=RED, lw=1.2, label="Schroedinger")
    axs[1, 1].set_xlabel("p")
    axs[1, 1].set_title(f"(d) momentum marginal at t = {T_END:g}", fontsize=10)
    axs[1, 1].legend(fontsize=8)
    fig.tight_layout()
    save_fig(fig, "directed_worlds.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default="ABCD")
    ap.add_argument("--seed", type=int, default=20261209)
    args = ap.parse_args()
    t0 = time.time()
    if "A" in args.parts:
        part_a()
    if any(c in args.parts for c in "BCD"):
        rng = np.random.default_rng(args.seed)
        led, snaps, marg = part_b(rng)
        kinds = part_c(led, snaps)
        if "D" in args.parts:
            part_d(led, kinds, marg)
    print(f"\ndone in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
