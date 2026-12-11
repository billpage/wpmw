#!/usr/bin/env python3
"""
Companion demo to the addendum of step 28, docs/analysis/lines_that_turn_in_time.md §13,
"a turn as a moving mirror" (Propositions LT5 to LT7): the energy and momentum of a turn.

Part A  (SymPy, exact)   A1 the reflection P_out = 2P' - P_in in three dimensions: elastic in
        the parent's frame, Delta T = (P'/m).Delta P, for kinks and folds alike;
        A2 per unit parent weight, the full Wigner generator (Moyal series to order
        hbar^6, any V) moves the mean momentum at -V'(X) and the mean kinetic energy at
        -(P'/m) V'(X), and the compensated (residual) part moves neither; A4 along a line of
        step 27, dH/ds = (P/m) J^Q, and a straight segment carries (P'/m) 2Q; A3 two worlds with
        a pair potential V(x1 - x2): every term of the generator conserves P1 + P2, and the
        kinetic energy moves at -V'(r)(v1 - v2); a single mode's dipole has
        Delta T = Delta P1 (v1' - v2').
Part B  (numerical)      the cosine basin of David Cyganski's runs, V0 (1 - cos kx), full
        kernel, signed-particle events with exact flight: the kinetic energy the events
        deliver against the potential energy the parents lose in flight.
Part C  (numerical)      two worlds with V0 (1 - cos k(x1 - x2)): every event conserves
        P1 + P2 exactly; the events' kinetic energy against the pair potential's change.
Part D  (figure)         a turn in the laboratory and in the parent's frame; the energy split
        of Part B against time.

Run:
    WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_moving_mirror.py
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
# Part A: exact statements (SymPy)
# ======================================================================
def part_a() -> None:
    import sympy as sp
    banner("Part A: a turn as a moving mirror (SymPy)")
    m = sp.Symbol("m", positive=True)
    Pp = sp.Matrix(sp.symbols("Pp1:4", real=True))
    Pin = sp.Matrix(sp.symbols("Pin1:4", real=True))
    Pout = 2 * Pp - Pin
    dP = Pout - Pin
    T = lambda v: (v.dot(v)) / (2 * m)
    print("  A1 |P_out - P'|^2 - |P_in - P'|^2 =",
          sp.simplify((Pout - Pp).dot(Pout - Pp) - (Pin - Pp).dot(Pin - Pp)))
    print("     T(P_out) - T(P_in) - (P'/m).Delta P =", sp.simplify(T(Pout) - T(Pin) - Pp.dot(dP) / m))
    print("     Delta P = 2 (P' - P_in):", sp.simplify(dP - 2 * (Pp - Pin)) == sp.zeros(3, 1),
          "; the law does not involve sigma, so kinks and folds alike")

    # A2: per unit parent weight at (X, P'), the generator acting on W = delta(P - P') moves
    # the moment <f> at sum_l c_l V^(2l+1)(X) (-1)^(2l+1) f^(2l+1)(P'), with the Moyal series
    # d_t W = sum_l (-1)^l (hbar/2)^(2l) / (2l+1)! V^(2l+1) d_P^(2l+1) W  (n = 1).
    hb, P = sp.symbols("hbar P", real=True)
    Vd = sp.symbols("V1 V3 V5 V7", real=True)          # V', V''', V^(5), V^(7) at X
    coef = [(-1) ** l * (hb / 2) ** (2 * l) / sp.factorial(2 * l + 1) for l in range(4)]

    def rate(f, terms):
        return sp.simplify(sum(coef[l] * Vd[l] * (-1) ** (2 * l + 1) * sp.diff(f, P, 2 * l + 1)
                               for l in terms).subs(P, Pp[0]))
    full, resid = range(4), range(1, 4)
    print("  A2 full generator, per unit weight at P':  d<P>/dt =", rate(P, full),
          ";  d<T>/dt =", rate(P ** 2 / (2 * m), full))
    print("     residual (compensated) part:           d<P>/dt =", rate(P, resid),
          ";  d<T>/dt =", rate(P ** 2 / (2 * m), resid))
    print("     (V1 = V'(X); so the mean kinetic power is -(P'/m) V'(X) = -dV/dt along the "
          "parent's flight)")

    # A3: pair potential: d_t W = sum_l c_l V^(2l+1)(r) (d_P1 - d_P2)^(2l+1) W
    P1, P2, m1, m2 = sp.symbols("P1 P2 m1 m2", real=True)
    p1, p2 = sp.symbols("p1 p2", real=True)

    def rate2(f):
        tot = 0
        for l in range(4):
            g = f
            for _ in range(2 * l + 1):
                g = sp.diff(g, P1) - sp.diff(g, P2)
            tot += coef[l] * Vd[l] * (-1) ** (2 * l + 1) * g
        return sp.simplify(tot.subs({P1: p1, P2: p2}))
    print("  A3 pair potential, per unit weight at (p1, p2): d<P1 + P2>/dt =", rate2(P1 + P2))
    print("     d<T1 + T2>/dt =", rate2(P1 ** 2 / (2 * m1) + P2 ** 2 / (2 * m2)),
          " = -V'(r)(v1 - v2)")
    a = sp.Symbol("a", real=True)
    dT2 = (((p1 + a) ** 2 - (p1 - a) ** 2) / (2 * m1) + ((p2 - a) ** 2 - (p2 + a) ** 2) / (2 * m2))
    print("     single-mode dipole (p1 +- a, p2 -+ a): Delta T - Delta P1 (v1' - v2') =",
          sp.simplify(dT2 - 2 * a * (p1 / m1 - p2 / m2)))
    # A4: along a line of Omega_W (step 27), X_W = W X_H + J^Q d_P, so dH/ds = (P/m) J^Q
    x, W, JQ = sp.symbols("x W JQ", real=True)
    V = sp.Function("V")
    H = P ** 2 / (2 * m) + V(x)
    dHds = sp.diff(H, x) * (P / m * W) + sp.diff(H, P) * (-sp.diff(V(x), x) * W + JQ)
    print("  A4 along a line of Omega_W: dH/ds - (P/m) J^Q =", sp.simplify(dHds - P / m * JQ),
          "; over a straight segment P' -+ Q: int (P/m) dP =",
          sp.simplify(sp.integrate(P / m, (P, Pp[0] - sp.Symbol("Q"), Pp[0] + sp.Symbol("Q")))))


# ======================================================================
# Part B: the cosine basin, where the events' energy comes from
# ======================================================================
def run_one_body(N0=200_000, T=0.3, dt=5e-4, seed=7):
    m = hbar = k = 1.0
    V0, x0, sx = 3.0, 1.8, 0.55
    a = hbar * k / 2
    V = lambda x: V0 * (1 - np.cos(k * x))
    kap = lambda x: V0 / hbar * np.sin(k * x)
    rng = np.random.default_rng(seed)
    x = rng.normal(x0, sx, N0)
    p = rng.normal(0.0, hbar / (2 * sx), N0)
    e = np.ones(N0)
    H0 = np.sum(e * (p ** 2 / (2 * m) + V(x))) / N0
    dT_ev = dV_fl = 0.0
    nev = 0
    dTs, refl = [], 0.0
    hist = [(0.0, 0.0, 0.0)]
    for n in range(round(T / dt)):
        xn = x + p / m * dt
        dV_fl += np.sum(e * (V(xn) - V(x)))
        x = xn
        kx = kap(x)
        hit = rng.random(x.size) < np.abs(kx) * dt
        if hit.any():
            Pp, X = p[hit], x[hit]
            d = e[hit] * np.sign(kx[hit])        # sign at P' - a; -d at P' + a
            Pin, Pout = Pp + a, Pp - a          # read as a turn: -1 at P_in, +1 at P_out
            refl = max(refl, np.max(np.abs(Pin + Pout - 2 * Pp)))
            dT = d * (Pout ** 2 - Pin ** 2) / (2 * m)
            dT_ev += dT.sum()
            nev += hit.sum()
            dTs.append(dT)
            x = np.concatenate([x, X, X])
            p = np.concatenate([p, Pp - a, Pp + a])
            e = np.concatenate([e, d, -d])
        hist.append(((n + 1) * dt, dT_ev / N0, dV_fl / N0))
    H1 = np.sum(e * (p ** 2 / (2 * m) + V(x))) / N0
    dTs = np.concatenate(dTs)
    return dict(N0=N0, T=T, nev=nev, size=x.size, H0=H0, H1=H1, dT_ev=dT_ev / N0,
                dV_fl=dV_fl / N0, dT_mean=dTs.mean(), dT_std=dTs.std(),
                err=dTs.std() * np.sqrt(nev) / N0, refl=refl, hist=np.array(hist))


def part_b():
    banner("Part B: the cosine basin, events' kinetic energy against flight (numerical)")
    t0 = time.perf_counter()
    R = run_one_body()
    print(f"  V0 = 3, k = hbar = m = 1, Gaussian at x0 = 1.8 of width 0.55, N0 = {R['N0']}, "
          f"t = {R['T']}, dt = 5e-4")
    print(f"  events {R['nev']}, final unsigned population {R['size']} "
          f"({R['size'] / R['N0']:.2f} N0), {time.perf_counter() - t0:.1f} s")
    print(f"  max |P_in + P_out - 2P'| over all events: {R['refl']:.1e}")
    print(f"  signed <H>: {R['H0']:.5f} -> {R['H1']:.5f}  (change {R['H1'] - R['H0']:+.5f})")
    print(f"  kinetic energy delivered by events  / N0: {R['dT_ev']:+.5f}")
    print(f"  potential energy change in flight   / N0: {R['dV_fl']:+.5f}")
    print(f"  sum                                     : {R['dT_ev'] + R['dV_fl']:+.5f}"
          f"   (statistical error of the event sum ~ {R['err']:.4f})")
    print(f"  per event, signed Delta T: mean {R['dT_mean']:+.4f}, standard deviation "
          f"{R['dT_std']:.4f}")
    return R


# ======================================================================
# Part C: two worlds with a pair potential
# ======================================================================
def part_c():
    banner("Part C: two bodies, V0 (1 - cos k(x1 - x2)), full kernel (numerical)")
    m1 = m2 = hbar = k = 1.0
    V0, a = 1.0, 0.5
    N0, T, dt = 100_000, 0.5, 5e-4
    V = lambda r: V0 * (1 - np.cos(k * r))
    kap = lambda r: V0 / hbar * np.sin(k * r)
    rng = np.random.default_rng(11)
    x1 = rng.normal(-1.0, 0.5, N0); p1 = rng.normal(1.0, 1.0, N0)
    x2 = rng.normal(1.0, 0.5, N0); p2 = rng.normal(-0.5, 1.0, N0)
    e = np.ones(N0)
    P0 = np.sum(e * (p1 + p2)) / N0
    dT_ev = dV_fl = 0.0
    nev, worst = 0, 0.0
    dTs = []
    t0 = time.perf_counter()
    for _ in range(round(T / dt)):
        r_old = x1 - x2
        x1 = x1 + p1 / m1 * dt; x2 = x2 + p2 / m2 * dt
        r = x1 - x2
        dV_fl += np.sum(e * (V(r) - V(r_old)))
        kr = kap(r)
        hit = rng.random(r.size) < np.abs(kr) * dt
        if hit.any():
            d = e[hit] * np.sign(kr[hit])
            q1, q2 = p1[hit], p2[hit]
            a1, b1 = q1 - a, q2 + a                    # sign +d
            a2, b2 = q1 + a, q2 - a                    # sign -d
            worst = max(worst, np.max(np.abs((a1 + b1) - (a2 + b2))))
            dT = d * ((a1 ** 2 - a2 ** 2) / (2 * m1) + (b1 ** 2 - b2 ** 2) / (2 * m2))
            dT_ev += dT.sum(); nev += hit.sum(); dTs.append(dT)
            X1, X2 = x1[hit], x2[hit]
            x1 = np.concatenate([x1, X1, X1]); x2 = np.concatenate([x2, X2, X2])
            p1 = np.concatenate([p1, a1, a2]); p2 = np.concatenate([p2, b1, b2])
            e = np.concatenate([e, d, -d])
    P1 = np.sum(e * (p1 + p2)) / N0
    print(f"  N0 = {N0}, two Gaussians approaching, t = {T}: events {nev}, population "
          f"{e.size} ({e.size / N0:.2f} N0), {time.perf_counter() - t0:.1f} s")
    print(f"  max over events of |(P1 + P2) at one end - at the other|: {worst:.1e}")
    print(f"  signed <P1 + P2>: {P0:.12f} -> {P1:.12f}")
    print(f"  kinetic energy delivered by events / N0: {dT_ev / N0:+.5f}")
    print(f"  pair potential change in flight    / N0: {dV_fl / N0:+.5f}")
    dTs = np.concatenate(dTs)
    print(f"  sum                                    : {(dT_ev + dV_fl) / N0:+.5f}"
          f"   (statistical error of the event sum ~ {dTs.std() * np.sqrt(nev) / N0:.4f})")


# ======================================================================
# Part D: figure
# ======================================================================
def part_d(R) -> None:
    banner("Part D: figure")
    FWD, BWD, PAR = "#b31b34", "#225ea8", "0.45"
    fig, ax = plt.subplots(1, 3, figsize=(14.5, 4.3))

    # (a) laboratory frame: parent at P' moving, world in at P_in, out at 2P' - P_in
    Pp, te, Pin = 1.0, 1.0, 0.3
    Pout = 2 * Pp - Pin
    a0 = ax[0]
    a0.plot([0.2, 1.8], [Pp, Pp], color=PAR, lw=2.0)
    a0.text(1.82, Pp, "parent  $P'$", va="center", fontsize=9, color="0.25")
    a0.plot([0.2, te], [Pin, Pin], color=FWD, lw=2.0)
    a0.plot([te, 1.8], [Pout, Pout], color=FWD, lw=2.0)
    a0.plot([te, 0.35], [Pout, Pout], color=BWD, lw=2.0, ls="--")
    a0.annotate("", xy=(te, Pout), xytext=(te, Pin),
                arrowprops=dict(arrowstyle="->", color="0.2", lw=1.2))
    a0.text(te + 0.04, 0.5 * (Pin + Pout) - 0.25,
            "$\\Delta P = 2(P' - P_{\\rm in})$\n$\\Delta T = v'\\,\\Delta P$", fontsize=9)
    a0.text(0.22, Pin + 0.06, "$P_{\\rm in}$", fontsize=9, color=FWD)
    a0.text(1.45, Pout + 0.06, "kink: $\\sigma$ kept", fontsize=9, color=FWD)
    a0.text(0.37, Pout + 0.06, "fold: $\\sigma$ flipped", fontsize=9, color=BWD)
    a0.set(xlim=(0.15, 2.35), ylim=(0.0, 2.1), xlabel="laboratory time $t$",
           ylabel="momentum $P$", title="(a) a turn in the laboratory")
    a0.set_xticks([]); a0.set_yticks([])

    # (b) the same turn in (t, x): the parent's line bisects the incoming and outgoing
    #     velocities, as a mirror moving with the parent's velocity would
    a1 = ax[1]
    vp, vin = 0.5, -0.6
    vout = 2 * vp - vin
    tt = np.array([0.2, 1.8])
    a1.plot(tt, vp * (tt - te), color=PAR, lw=2.0)
    a1.text(1.82, vp * (1.8 - te), "parent, $v'$", va="center", fontsize=9, color="0.25")
    a1.plot([0.2, te], [vin * (0.2 - te), 0], color=FWD, lw=2.0)
    a1.plot([te, 1.8], [0, vout * (1.8 - te)], color=FWD, lw=2.0)
    a1.plot([te, 0.55], [0, vout * (0.55 - te)], color=BWD, lw=2.0, ls="--")
    a1.plot([te], [0], "o", color="0.2", ms=4)
    a1.text(0.22, vin * (0.2 - te) - 0.17, "$v_{\\rm in}$", fontsize=9, color=FWD)
    a1.text(0.55, 1.2, "kink: $v_{\\rm out} = 2v' - v_{\\rm in}$", fontsize=9, color=FWD)
    a1.text(0.95, -0.8, "fold: the same line,\nrun back in $t$", fontsize=9, color=BWD)
    a1.set(xlim=(0.15, 2.35), ylim=(-1.0, 1.45), xlabel="laboratory time $t$",
           ylabel="position $x$", title="(b) the same turn in $(t, x)$: a moving mirror")
    a1.set_xticks([]); a1.set_yticks([])

    # (c) energy split against time (Part B)
    h = R["hist"]
    a2 = ax[2]
    a2.plot(h[:, 0], h[:, 1], color="#257de0", lw=2, label="kinetic, from events")
    a2.plot(h[:, 0], h[:, 2], color="#f47230", lw=2, label="potential, in flight")
    a2.plot(h[:, 0], h[:, 1] + h[:, 2], color="0.2", lw=2, label="sum")
    a2.axhline(0, color="0.8", lw=0.8, zorder=0)
    for y, c in ((h[-1, 1], "#257de0"), (h[-1, 2], "#f47230"), (h[-1, 1] + h[-1, 2], "0.2")):
        a2.text(h[-1, 0] + 0.004, y, f"{y:+.3f}", va="center", fontsize=9, color="0.2")
    a2.set(xlim=(0, h[-1, 0] * 1.18), xlabel="time $t$", ylabel="signed energy per $N_0$",
           title="(c) cosine basin: events against flight")
    a2.legend(frameon=False, fontsize=9, loc="upper left")
    for s in ("top", "right"):
        a2.spines[s].set_visible(False)
    fig.tight_layout()
    save_fig(fig, "moving_mirror.png")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default="ABCD")
    args = ap.parse_args()
    R = None
    if "A" in args.parts:
        part_a()
    if "B" in args.parts or "D" in args.parts:
        R = part_b()
    if "C" in args.parts:
        part_c()
    if "D" in args.parts:
        part_d(R)


if __name__ == "__main__":
    main()
