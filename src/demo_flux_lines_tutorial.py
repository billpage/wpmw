#!/usr/bin/env python3
"""
Companion demo to docs/analysis/lines_that_turn_in_time.md (step 28), §1-§7, a tutorial on
the fold of step 27 (docs/analysis/flux_lines_and_identity.md, prefix FL):
why a line of the Wigner flux form can run backward in time, read against
Stueckelberg (1941), Feynman (1949) and David Cyganski's slides.

Part A  (SymPy, exact)   A1 the slice lemma: on a slice t = const the form
        i_X vol_E restricts to dt(X) mu, for n = 1, 2 and a general X;
        A2 the classical form (-d theta)^n/n! restricts to mu, never zero;
        the Wigner form Omega_W restricts to W mu but is not zero on W = 0;
        A3 the toy of section 4: a signed density on (t, p) and its
        cumulative F, continuity and normalisation; A4 the fold of a level
        line of F, t - t* = (d_p W / 2J) (p - p*)^2; A5 the first excited
        state of the oscillator with a cubic term: the quantum current on
        its node circle, the birth and annihilation arcs and the fluxes.
Part B  (numerical)      the toy: lines as level sets of F, their folds, the
        signed count of crossings on slices, the balance dM/dt = B - A, the
        square-root opening of a fold. Values are printed before figures.
Part C  (figures)        a Stueckelberg line; the toy's lines and one slice;
        the node circle of A5.
Part D  (SymPy, numerical, figure)  the anatomy of a fold (section 4): an exact
        local model near a point of W = 0, W = alpha (P - f t) with a constant
        quantum current J0, whose lines are parabolas with their vertices on
        the node; the classical model (J0 = 0) beside it.

Run:
    WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_flux_lines_tutorial.py
    (about a minute; --parts A for the exact checks alone)
"""
from __future__ import annotations

import argparse
import itertools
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
def part_a():
    import sympy as sp

    banner("Part A: exact statements (SymPy)")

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
        return clean(out)

    def clean(f):
        out = {}
        for k, v in f.items():
            v = sp.simplify(v)
            if v != 0:
                out[k] = v
        return out

    def add(*fs):
        out = {}
        for f in fs:
            for k, v in f.items():
                out[k] = out.get(k, 0) + v
        return clean(out)

    def scale(c, f):
        return clean({k: c * v for k, v in f.items()})

    def d(f, coords):
        out = {}
        for idx, c in f.items():
            for i, x in enumerate(coords):
                if i in idx:
                    continue
                for k, v in wedge({(i,): sp.diff(c, x)}, {idx: 1}).items():
                    out[k] = out.get(k, 0) + v
        return clean(out)

    def interior(X, f):
        out = {}
        for idx, c in f.items():
            for pos, i in enumerate(idx):
                key = idx[:pos] + idx[pos + 1:]
                out[key] = out.get(key, 0) + (-1) ** pos * X[i] * c
        return clean(out)

    def to_slice(f):
        """Pull back to a slice t = const: drop every term containing dt."""
        return {k: v for k, v in f.items() if 0 not in k}

    def one(i):
        return {(i,): 1}

    print("A1-A2: the slice lemma, and why classical lines never turn")
    for n in (1, 2):
        t = sp.Symbol("t")
        qs = sp.symbols(f"q1:{n + 1}")
        ps = sp.symbols(f"p1:{n + 1}")
        coords = (t,) + qs + ps                   # index 0 = t
        iq = list(range(1, n + 1))
        ip = list(range(n + 1, 2 * n + 1))
        omega = add(*[wedge(one(iq[i]), one(ip[i])) for i in range(n)])
        mu = {(): 1}
        for _ in range(n):
            mu = wedge(mu, omega)
        mu = scale(sp.Rational(1, sp.factorial(n)), mu)
        vol = wedge(one(0), mu)

        # A1: (i_X vol)|slice = dt(X) mu for a general X
        Xc = [sp.Function(f"X{k}")(*coords) for k in range(2 * n + 1)]
        res = add(to_slice(interior(Xc, vol)), scale(-Xc[0], mu))
        print(f"  n = {n}: (i_X vol)|slice - dt(X) mu = {res if res else 0}")

        # A2: classical, ((-d theta)^n/n!)|slice = mu for a general H
        H = sp.Function("H")(*coords)
        theta = add(*[{(iq[i],): ps[i]} for i in range(n)], {(0,): -H})
        mdth = scale(-1, d(theta, coords))
        pw = {(): 1}
        for _ in range(n):
            pw = wedge(pw, mdth)
        pw = scale(sp.Rational(1, sp.factorial(n)), pw)
        res = add(to_slice(pw), scale(-1, mu))
        print(f"  n = {n}: ((-d theta)^n/n!)|slice - mu = {res if res else 0}"
              "   (never zero)")

        # A2: Wigner, Omega_W = W(-d theta)^n/n! + i_(J dp) vol
        Wf = sp.Function("W")(*coords)
        JQ = [sp.Function(f"JQ{k}")(*coords) for k in range(n)]
        XJ = [0] * (n + 1) + JQ
        Om = add(scale(Wf, pw), interior(XJ, vol))
        res = add(to_slice(Om), scale(-Wf, mu))
        print(f"  n = {n}: (Omega_W)|slice - W mu = {res if res else 0}")
        Om0 = {k: v.subs(Wf, 0) for k, v in Om.items()}
        Om0 = clean(Om0)
        ker = clean(interior(XJ, Om0))
        print(f"  n = {n}: on W = 0, Omega_W = i_(J^Q.d_p) vol: "
              f"{len(Om0)} nonzero components, all with dt: "
              f"{all(0 in k for k in Om0)}")
        print(f"         i_(J^Q.d_p) Omega_W = {ker if ker else 0}"
              "   (the line lies in the slice)")

    # A3: the toy of section 4
    print("\nA3: the toy, a signed density on (t, p) and its cumulative F")
    t, p = sp.symbols("t p", real=True)
    a = sp.Function("a")(t)
    p0 = sp.Function("p0")(t)
    s = sp.Symbol("s", positive=True)
    u = (p - p0) / s
    g = sp.exp(-p ** 2 / 2) / sp.sqrt(2 * sp.pi)
    F = (1 + sp.erf(p / sp.sqrt(2))) / 2 - a * (p - p0) * sp.exp(-u ** 2 / 2)
    W = g - a * (1 - u ** 2) * sp.exp(-u ** 2 / 2)
    J = -sp.diff(F, t)
    print(f"  d_p F - W = {sp.simplify(sp.diff(F, p) - W)}")
    print(f"  d_t W + d_p J = {sp.simplify(sp.diff(W, t) + sp.diff(J, p))}")
    print(f"  F(-oo) = {sp.limit(F, p, -sp.oo)}, F(+oo) = "
          f"{sp.limit(F, p, sp.oo)}   (so int W dp = 1 at every t)")
    print(f"  J at p -> +-oo: {sp.limit(J, p, sp.oo)}, "
          f"{sp.limit(J, p, -sp.oo)}")

    # A4: the fold of a level line
    print("\nA4: the fold of a level line of F at a point of W = 0")
    dt_, dp_ = sp.symbols("delta_t delta_p")
    Ft, Fpp = sp.symbols("F_t F_pp")
    # F = c + F_t dt + (1/2) F_pp dp^2 + ... with F_p = W = 0 at the point
    sol = sp.solve(sp.Eq(Ft * dt_ + Fpp * dp_ ** 2 / 2, 0), dt_)[0]
    Jsym, Wp = sp.symbols("J W_p")          # J = -F_t, W_p = d_p W = F_pp
    sol = sol.subs({Ft: -Jsym, Fpp: Wp})
    print(f"  t - t* = {sol}   (a minimum, a birth, iff J W_p > 0; FL7(c))")

    # A5: first excited oscillator state, cubic term kappa x^3/6
    print("\nA5: the first excited state, V = x^2/2 + kappa x^3/6, "
          "hbar = m = 1, at t = 0")
    x, kap, phi = sp.symbols("x kappa phi", real=True)
    r2 = x ** 2 + p ** 2
    W1 = (2 * r2 - 1) * sp.exp(-r2) / sp.pi
    V = x ** 2 / 2 + kap * x ** 3 / 6
    rr, th = sp.symbols("r theta", positive=True)
    norm = sp.integrate(sp.integrate(((2 * rr ** 2 - 1) * sp.exp(-rr ** 2)
                                      / sp.pi) * rr, (rr, 0, sp.oo)),
                        (th, 0, 2 * sp.pi))
    print(f"  int W1 dx dp = {norm}; node: 2(x^2 + p^2) = 1")
    # Moyal current, J_P = -sum (i hbar/2)^(2l)/(2l+1)! V^(2l+1) d_P^(2l) W
    JP = -sum((sp.I / 2) ** (2 * l) / sp.factorial(2 * l + 1)
              * sp.diff(V, x, 2 * l + 1) * sp.diff(W1, p, 2 * l)
              for l in range(4))
    JQ = sp.simplify(JP + sp.diff(V, x) * W1)
    print(f"  J^Q_P - (kappa/24) d_p^2 W1 = "
          f"{sp.simplify(JQ - kap / 24 * sp.diff(W1, p, 2))}"
          "   (the series stops: V''''' = 0)")
    node = {x: sp.cos(phi) / sp.sqrt(2), p: sp.sin(phi) / sp.sqrt(2)}
    JQn = sp.simplify(JQ.subs(node))
    crit = sp.simplify((JQ * sp.diff(W1, p)).subs(node))
    print(f"  on the node, J^Q_P = {JQn}")
    print(f"  on the node, J^Q_P d_p W1 = {sp.factor(crit)}")
    pn = sp.Symbol("p_n", real=True)
    crit_p = sp.simplify(crit.subs(sp.sin(phi), sp.sqrt(2) * pn)
                         .subs(sp.cos(2 * phi), 1 - 4 * pn ** 2))
    print(f"    = {sp.factor(crit_p)}")
    print("    in the node's momentum p_n; for kappa > 0, births for p_n in"
          " (0, 1/2)\n    and (-1/sqrt 2, -1/2), annihilations for p_n in"
          " (-1/2, 0) and (1/2, 1/sqrt 2)")
    # fluxes: n points into W > 0 (outward), J.n = J^Q_P sin(phi), ds = dphi/sqrt2
    Jn = JQn * sp.sin(phi) / sp.sqrt(2)
    tot = sp.integrate(Jn, (phi, 0, 2 * sp.pi))
    absint = sp.integrate(sp.Abs(sp.cos(2 * phi) * sp.sin(phi)),
                          (phi, 0, 2 * sp.pi))
    pref = sp.simplify(Jn / (sp.cos(2 * phi) * sp.sin(phi)))
    B = sp.nsimplify(sp.simplify(pref * absint / 2))
    print(f"  B - A = int J.n ds = {sp.simplify(tot)}  (dM/dt = 0 at t = 0)")
    print(f"  B = A = {sp.simplify(B)} = {sp.N(B.subs(kap, 1), 6)} kappa")
    return {"B_fock": float(B.subs(kap, 1))}


# ======================================================================
# The toy (sections 4 and 5 of the tutorial)
# ======================================================================
T_END, A_MAX, S_W = 10.0, 0.75, 0.6


def toy_fields(t, p):
    from scipy.special import erf
    a = A_MAX * np.sin(np.pi * t / T_END)
    da = A_MAX * np.pi / T_END * np.cos(np.pi * t / T_END)
    p0, dp0 = -0.6 + 0.12 * t, 0.12
    u = (p - p0) / S_W
    e = np.exp(-u ** 2 / 2)
    g = np.exp(-p ** 2 / 2) / np.sqrt(2 * np.pi)
    F = 0.5 * (1 + erf(p / np.sqrt(2))) - a * (p - p0) * e
    W = g - a * (1 - u ** 2) * e
    # J = -d_t F
    dG = -dp0 * e + (p - p0) * e * u * dp0 / S_W      # d_t [(p - p0) e]
    J = da * (p - p0) * e + a * dG
    Wp = -p * g - a * (u ** 3 - 3 * u) * e / S_W      # d_p W
    return F, W, J, Wp


def part_b():
    from scipy.optimize import brentq, fsolve

    banner("Part B: the toy, numerical (values before figures)")
    t = np.linspace(0, T_END, 2001)
    p = np.linspace(-5, 5, 4001)
    TT, PP = np.meshgrid(t, p, indexing="ij")
    F, W, J, Wp = toy_fields(TT, PP)
    dpg = p[1] - p[0]
    print(f"  grid {len(t)} x {len(p)}; min W = {W.min():+.4f}; "
          f"norm at t = 0, 5, 10: "
          + ", ".join(f"{np.trapezoid(W[i], p):.6f}" for i in (0, 1000, 2000)))
    # check d_t W + d_p J = 0 on the grid
    res = np.gradient(W, t, axis=0) + np.gradient(J, p, axis=1)
    print(f"  max |d_t W + d_p J| (finite differences) = {np.abs(res).max():.2e}")

    # lines: level sets of F at the quantiles c_k = (k - 1/2)/K
    K = 40
    levels = (np.arange(K) + 0.5) / K
    fig = plt.figure()
    cs = plt.contour(TT, PP, F, levels=levels)
    plt.close(fig)
    lines = []
    for k, segs in enumerate(cs.allsegs):
        for sg in segs:
            if sg[0, 0] > sg[-1, 0]:          # orient along the flux: forward
                sg = sg[::-1]                 # at t = 0, where W > 0
            lines.append((levels[k], sg))
    nb = na = 0
    worst = 0.0
    agree = 0
    turns = []
    for c, sg in lines:
        tt = sg[:, 0]
        dtt = np.diff(tt)
        idx = np.where(np.sign(dtt[1:]) * np.sign(dtt[:-1]) < 0)[0] + 1
        for i in idx:
            t_s, p_s = sg[i]
            _, Wv, Jv, Wpv = toy_fields(t_s, p_s)
            worst = max(worst, abs(Wv) / np.abs(W).max())
            is_min = dtt[i - 1] < 0 < dtt[i]
            nb += is_min
            na += not is_min
            agree += (Jv * Wpv > 0) == is_min
            turns.append((c, t_s, p_s, is_min))
    print(f"  {len(lines)} lines at quantiles (k - 1/2)/{K}; "
          f"{sum(1 for c, sg in lines if np.ptp(sg[:, 0]) < T_END - 1e-6)}"
          " do not span 0 <= t <= 10")
    print(f"  folds: {nb} births (t minima), {na} annihilations (t maxima); "
          f"max |W|/max|W| at a fold {worst:.1e}")
    print(f"  folds where sign(J d_p W) matches birth/annihilation (A4): "
          f"{agree} of {nb + na}")

    # signed count of crossings on slices
    slices = [1.0, 3.0, 5.0, 7.0, 9.0]
    print("  crossings of each quantile level on slices t = "
          + ", ".join(f"{s:g}" for s in slices) + ":")
    for ts in slices:
        _, Wl, _, _ = toy_fields(ts, p)
        Fl = toy_fields(ts, p)[0]
        nets, threes = set(), 0
        for c in levels:
            sgn = np.sign(Fl - c)
            ic = np.where(sgn[1:] != sgn[:-1])[0]
            dirs = np.sign(Wl[ic] + Wl[ic + 1])
            nets.add(int(dirs.sum()))
            threes += len(ic) == 3
        print(f"    t = {ts:g}: net count over all {K} levels {sorted(nets)}; "
              f"levels crossed three times: {threes}")

    # FL8 balance: dM/dt = B - A, nodes of W(t, .)
    M = np.trapezoid(np.maximum(-W, 0), p, axis=1)
    BA = np.zeros_like(t)
    Bt = np.zeros_like(t)
    for i in range(len(t)):
        sgn = np.sign(W[i])
        ic = np.where(sgn[1:] != sgn[:-1])[0]
        for j in ic:
            w0, w1 = W[i, j], W[i, j + 1]
            f = w0 / (w0 - w1)
            Jn = (J[i, j] * (1 - f) + J[i, j + 1] * f) * np.sign(w1 - w0)
            BA[i] += Jn
            Bt[i] += max(Jn, 0.0)
    dM = np.gradient(M, t)
    mask = (t > 0.5) & (t < 9.5)
    rel = np.sqrt(np.mean((dM - BA)[mask] ** 2) / np.mean(BA[mask] ** 2))
    print(f"  negative mass M: max {M.max():.4f} at t = {t[M.argmax()]:.2f}; "
          f"W < 0 for {t[M > 0][0]:.2f} < t < {t[M > 0][-1]:.2f}")
    print(f"  rms |dM/dt - (B - A)| / rms (B - A) = {rel:.1e}; "
          f"int B dt = {np.trapezoid(Bt, t):.4f}, int (B - A) dt = "
          f"{np.trapezoid(BA, t):+.4f}")

    # square-root opening at one birth
    c_b, t_b, p_b, _ = next(tr for tr in turns if tr[3])

    def eqs(v):
        Fv, Wv, _, _ = toy_fields(v[0], v[1])
        return [Fv - c_b, Wv]
    t_s, p_s = fsolve(eqs, [t_b, p_b], xtol=1e-14)
    _, _, Jv, Wpv = toy_fields(t_s, p_s)
    dts = np.logspace(-6, -2, 9)
    seps = []
    for d_t in dts:
        f = lambda q: toy_fields(t_s + d_t, q)[0] - c_b
        h = 4 * np.sqrt(2 * Jv * d_t / Wpv)
        seps.append(brentq(f, p_s, p_s + h) - brentq(f, p_s - h, p_s))
    seps = np.array(seps)
    slope = np.polyfit(np.log(dts), np.log(seps), 1)[0]
    pred = 2 * np.sqrt(2 * Jv * dts / Wpv)
    print(f"  birth of the line c = {c_b:.4f} at t* = {t_s:.4f}, "
          f"p* = {p_s:+.4f}: J = {Jv:+.4f}, d_p W = {Wpv:+.4f}")
    print(f"    separation of the two halves ~ (t - t*)^{slope:.4f}; "
          f"ratio to\n    2 sqrt(2 J (t - t*)/d_p W) at t - t* = 1e-6, 1e-2: "
          f"{seps[0] / pred[0]:.5f}, {seps[-1] / pred[-1]:.5f}")
    return dict(t=t, p=p, TT=TT, PP=PP, F=F, W=W, lines=lines, turns=turns,
                levels=levels)


# ======================================================================
# Part C: figures
# ======================================================================
RED, BLUE = "#c0392b", "#2c6fbb"


def colour_line(ax, xs, ys, forward, lw=1.2, alpha=1.0):
    """Draw a polyline, red where forward is True, blue where False."""
    for i in range(len(xs) - 1):
        ax.plot(xs[i:i + 2], ys[i:i + 2], color=RED if forward[i] else BLUE,
                lw=lw, alpha=alpha, solid_capstyle="round")


def part_c(toy, B_fock):
    banner("Part C: figures")

    # Figure 1: a Stueckelberg line in (t, x)
    tau = np.linspace(-3, 3, 1201)
    tl = tau - 1.5 * tau * np.exp(-tau ** 2 / 1.5)
    xl = 0.45 * tau + 0.35 * np.sin(1.3 * tau)
    fwd = np.diff(tl) > 0
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    colour_line(ax, tl, xl, fwd, lw=2.2)
    ext = np.where(np.diff(np.sign(np.diff(tl))) != 0)[0] + 1
    for i in ext:
        is_min = tl[i - 1] > tl[i] < tl[i + 1]
        ax.plot(tl[i], xl[i], "^" if is_min else "v", ms=9,
                color="k", zorder=5)
        ax.annotate("birth (t minimum)" if is_min else
                    "annihilation (t maximum)", (tl[i], xl[i]),
                    xytext=(-10 if is_min else 10, -22 if is_min else 14),
                    textcoords="offset points",
                    ha="right" if is_min else "left", fontsize=8)
    for ts in (-1.8, 0.03, 1.8):
        ax.axvline(ts, color="0.5", ls="--", lw=0.8)
        nf = nb_ = 0
        for i in range(len(tl) - 1):
            if (tl[i] - ts) * (tl[i + 1] - ts) < 0:
                if fwd[i]:
                    nf += 1
                else:
                    nb_ += 1
        lab = f"{nf}" if nb_ == 0 else f"{nf} - {nb_} = {nf - nb_}"
        ax.text(ts, 1.95, lab, ha="center", fontsize=9)
    ax.set_xlabel("t (laboratory time)")
    ax.set_ylabel("x")
    ax.set_ylim(-1.9, 2.2)
    ax.set_title("One line, three particles on the middle slice", fontsize=10)
    ax.plot([], [], color=RED, lw=2, label="dt/dtau > 0: forward")
    ax.plot([], [], color=BLUE, lw=2, label="dt/dtau < 0: backward")
    ax.legend(loc="lower right", fontsize=8)
    save_fig(fig, "tutorial_stueckelberg_line.png")

    # Figure 2: the toy's lines, and one slice
    TT, PP, W, F = toy["TT"], toy["PP"], toy["W"], toy["F"]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.6),
                                 gridspec_kw={"width_ratios": [1.5, 1]})
    vm = np.abs(W).max()
    a1.pcolormesh(TT, PP, W, cmap="RdBu_r", vmin=-vm, vmax=vm,
                  shading="auto", rasterized=True)
    a1.contour(TT, PP, W, levels=[0], colors="k", linewidths=1.2)
    for c, sg in toy["lines"]:
        tt, pp = sg[:, 0], sg[:, 1]
        f = np.diff(tt) > 0
        if f.all():
            a1.plot(tt, pp, color=RED, lw=0.6, alpha=0.7)
        else:
            colour_line(a1, tt, pp, f, lw=1.1)
    for c, ts, ps, is_min in toy["turns"]:
        a1.plot(ts, ps, "^" if is_min else "v", color="k", ms=5)
    t_sl = 5.0
    a1.axvline(t_sl, color="0.3", ls="--", lw=0.9)
    a1.set_ylim(-2.6, 2.6)
    a1.set_xlabel("t")
    a1.set_ylabel("p")
    a1.set_title("(a) W(t, p), W = 0 in black, the lines F = c", fontsize=10)
    pl = toy["p"]
    Fl = toy_fields(t_sl, pl)[0]
    Wl = toy_fields(t_sl, pl)[1]
    a2.plot(pl, Fl, color="k", lw=1.4, label="F(5, p)")
    for c in (0.3375, 0.4875, 0.7125):
        a2.axhline(c, color="0.5", lw=0.7, ls="--")
        sgn = np.sign(Fl - c)
        for j in np.where(sgn[1:] != sgn[:-1])[0]:
            fw = Wl[j] > 0
            a2.plot(pl[j], c, "o" if fw else "s", ms=6,
                    color=RED if fw else BLUE, zorder=5)
    a2.set_xlim(-2.6, 2.6)
    a2.set_xlabel("p")
    a2.set_ylabel("F(t, p) = integral of W up to p")
    a2.set_title("(b) the slice t = 5: one road or three", fontsize=10)
    a2.legend(loc="upper left", fontsize=8)
    save_fig(fig, "tutorial_quantile_lines.png")

    # Figure 3: the node circle of A5
    g = np.linspace(-2.2, 2.2, 441)
    X, P = np.meshgrid(g, g, indexing="xy")
    r2 = X ** 2 + P ** 2
    W1 = (2 * r2 - 1) * np.exp(-r2) / np.pi
    fig, ax = plt.subplots(figsize=(5.6, 5.2))
    vm = np.abs(W1).max()
    ax.pcolormesh(X, P, W1, cmap="RdBu_r", vmin=-vm, vmax=vm,
                  shading="auto", rasterized=True)
    phi = np.linspace(0, 2 * np.pi, 721)
    xn, pn = np.cos(phi) / np.sqrt(2), np.sin(phi) / np.sqrt(2)
    crit = pn * (1 - 4 * pn ** 2)            # sign of J^Q d_p W, kappa > 0
    for i in range(len(phi) - 1):
        ax.plot(xn[i:i + 2], pn[i:i + 2], lw=4,
                color="#1a9850" if crit[i] > 0 else "#7b3294")
    for ph in np.linspace(0, 2 * np.pi, 24, endpoint=False):
        xq, pq = np.cos(ph) / np.sqrt(2), np.sin(ph) / np.sqrt(2)
        jq = np.cos(2 * ph) * np.exp(-0.5) / (6 * np.pi)
        ax.annotate("", xy=(xq, pq + 6 * jq), xytext=(xq, pq),
                    arrowprops=dict(arrowstyle="->", color="k", lw=1.0))
    ax.plot([], [], color="#1a9850", lw=4, label="births: J^Q d_pW > 0")
    ax.plot([], [], color="#7b3294", lw=4, label="annihilations")
    ax.set_aspect("equal")
    ax.set_xlim(-1.6, 1.6)
    ax.set_ylim(-1.6, 1.6)
    ax.set_xlabel("x")
    ax.set_ylabel("p")
    ax.legend(loc="lower right", fontsize=8)
    ax.set_title("First excited state, V = x^2/2 + x^3/6: "
                 f"B = A = {B_fock:.4f}", fontsize=9)
    save_fig(fig, "tutorial_fock_cubic.png")



# ======================================================================
# Part D: the anatomy of a fold, an exact local model (section 4)
# ======================================================================
FD_ALPHA, FD_F, FD_J0 = 1.0, 0.6, 0.25       # d_P W, classical force, J^Q


def part_d():
    """Near a point of N, at fixed X, take W = alpha u with u = P - f t (the
    node moves with the classical force f) and X_W = W (d_t + f d_P) + J0 d_P.
    This is an exact solution of the continuity equation, and every line is a
    parabola t - t_c = alpha u^2 / (2 J0) with its vertex on N."""
    import sympy as sp
    from scipy.integrate import solve_ivp

    banner("Part D: the anatomy of a fold (exact local model, then figure)")
    t, P, al, f, J0 = sp.symbols("t P alpha f J_0", real=True)
    u = P - f * t
    W = al * u
    Xt, XP = W, W * f + J0                    # X_W = W X_H + J0 d_P
    print(f"  continuity d_t W + d_P (W f + J0) = "
          f"{sp.simplify(sp.diff(W, t) + sp.diff(XP, P))}")
    inv = t - al * u ** 2 / (2 * J0)
    print(f"  X_W(t - alpha u^2/(2 J0)) = "
          f"{sp.simplify(Xt * sp.diff(inv, t) + XP * sp.diff(inv, P))}"
          "  (every line is a parabola with its vertex on N)")
    print(f"  on N (u = 0): W X_H = ({sp.simplify(Xt.subs(P, f * t))}, "
          f"{sp.simplify((W * f).subs(P, f * t))}), X_W = "
          f"({sp.simplify(Xt.subs(P, f * t))}, {sp.simplify(XP.subs(P, f * t))})")
    print("  classical (J0 = 0): X_W(u) = "
          f"{sp.simplify((Xt * sp.diff(u, t) + XP * sp.diff(u, P)).subs(J0, 0))}"
          "  (lines parallel to N, never meeting it)")
    # numerical: integrate one line in s and find its turn
    a, fc, j0 = FD_ALPHA, FD_F, FD_J0
    rhs = lambda s, y: [a * (y[1] - fc * y[0]), a * (y[1] - fc * y[0]) * fc + j0]
    sol = solve_ivp(rhs, [0, 6], [0.9, fc * 0.9 - 0.5], max_step=1e-3,
                    rtol=1e-10, atol=1e-12)
    k = np.argmin(sol.y[0])
    tt, pp = sol.y[0][k], sol.y[1][k]
    print(f"  numerical line from (t, P) = (0.9, {fc * 0.9 - 0.5:+.2f}): turns at t ="
          f" {tt:.5f},\n    W there = {a * (pp - fc * tt):+.1e}; predicted t ="
          f" {0.9 - a * 0.25 / (2 * j0):.5f}")

    fig, axs = plt.subplots(1, 2, figsize=(12.5, 5.2), sharey=True)
    tg = np.linspace(-1.5, 1.5, 301)
    pg = np.linspace(-1.3, 1.3, 261)
    TT, PP = np.meshgrid(tg, pg, indexing="xy")
    WW = a * (PP - fc * TT)
    t_sl = 0.5
    for ax, quantum in zip(axs, (False, True)):
        ax.pcolormesh(TT, PP, WW, cmap="RdBu_r", vmin=-2, vmax=2,
                      shading="auto", alpha=0.35, rasterized=True)
        ax.plot(tg, fc * tg, color="k", lw=1.6)
        ax.text(1.45, fc * 1.45 - 0.14, "N: W = 0", ha="right", fontsize=9,
                bbox=dict(fc="white", ec="none", alpha=0.8))
        ax.text(-1.4, 1.15, "W > 0", color=RED, fontsize=10)
        ax.text(1.0, -1.15, "W < 0", color=BLUE, fontsize=10)
        if quantum:
            for tc in np.arange(-1.5, 1.6, 0.4):       # one vertex on the slice
                uu = np.linspace(-1.6, 1.6, 400)
                tl = tc + a * uu ** 2 / (2 * j0)
                pl = uu + fc * tl
                ok = (tl >= -1.5) & (tl <= 1.5) & (np.abs(pl) <= 1.3)
                fw = uu > 0
                for msk, col in ((ok & fw, RED), (ok & ~fw, BLUE)):
                    ax.plot(np.where(msk, tl, np.nan), np.where(msk, pl, np.nan),
                            color=col, lw=2.2 if abs(tc - t_sl) < 1e-9 else 1.0)
        else:
            for u0 in np.arange(-1.2, 1.3, 0.25):
                if abs(u0) < 1e-9:
                    continue
                pl = u0 + fc * tg
                ax.plot(tg, pl, color=RED if u0 > 0 else BLUE, lw=1.0)
        # the slice and what it sees
        ax.axvline(t_sl, color="0.3", ls="--", lw=1)
        prof = a * (pg - fc * t_sl)
        ax.fill_betweenx(pg, t_sl, t_sl + 0.15 * prof, where=prof > 0,
                         color=RED, alpha=0.5, lw=0)
        ax.fill_betweenx(pg, t_sl, t_sl + 0.15 * prof, where=prof < 0,
                         color=BLUE, alpha=0.5, lw=0)
        ax.text(t_sl + 0.03, -1.25, "slice t = const\nsees W mu", fontsize=8.5,
                bbox=dict(fc="white", ec="none", alpha=0.8))
        # arrows: W X_H (grey), J^Q d_P (green), X_W (black)
        sc = 0.55
        for (tq, du) in ((-0.9, 0.45), (-0.9, -0.45), (t_sl, 0.0), (1.05, -0.45)):
            pq = fc * tq + du
            w = a * du
            cl = np.array([w, w * fc]) * sc
            qu = np.array([0.0, j0 if quantum else 0.0]) * sc * 2
            tot = cl + qu
            if np.hypot(*cl) > 1e-9:
                ax.annotate("", xy=(tq + cl[0], pq + cl[1]), xytext=(tq, pq),
                            arrowprops=dict(arrowstyle="-|>", color="0.45", lw=1.6))
            if quantum:
                ax.annotate("", xy=(tq + cl[0] + qu[0], pq + cl[1] + qu[1]),
                            xytext=(tq + cl[0], pq + cl[1]),
                            arrowprops=dict(arrowstyle="-|>", color="#1a9850", lw=1.6))
            if np.hypot(*tot) > 1e-9:
                ax.annotate("", xy=(tq + tot[0], pq + tot[1]), xytext=(tq, pq),
                            arrowprops=dict(arrowstyle="-|>", color="k", lw=1.2,
                                            ls="--"))
            ax.plot(tq, pq, "o", color="k", ms=3.5, zorder=6)
        ax.set_xlim(-1.5, 1.5)
        ax.set_ylim(-1.3, 1.3)
        ax.set_xlabel("t")
        if quantum:
            ax.set_title("(b) Wigner: X_W = W X_H + J^Q d_P", fontsize=10)
            ax.annotate("on N: W X_H = 0, X_W = J^Q d_P\nthe line lies in the slice"
                        " and turns", xy=(t_sl, fc * t_sl), xytext=(-1.4, -0.72),
                        fontsize=8.5, arrowprops=dict(arrowstyle="->", lw=0.8),
                        bbox=dict(fc="white", ec="none", alpha=0.85))
        else:
            ax.set_title("(a) classical: X = W X_H", fontsize=10)
            ax.annotate("on N: X = 0, no line", xy=(t_sl, fc * t_sl),
                        xytext=(-1.4, -0.72), fontsize=8.5,
                        arrowprops=dict(arrowstyle="->", lw=0.8),
                        bbox=dict(fc="white", ec="none", alpha=0.85))
    axs[0].set_ylabel("P (at fixed X)")
    axs[1].plot([], [], color="0.45", lw=2, label="W X_H")
    axs[1].plot([], [], color="#1a9850", lw=2, label="J^Q d_P")
    axs[1].plot([], [], color="k", lw=1.2, ls="--", label="X_W")
    axs[1].plot([], [], color=RED, lw=1.5, label="line, forward (W > 0)")
    axs[1].plot([], [], color=BLUE, lw=1.5, label="line, backward (W < 0)")
    axs[1].legend(loc="upper left", fontsize=8, framealpha=0.9)
    fig.tight_layout()
    save_fig(fig, "tutorial_fold_anatomy.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default="ABCD")
    args = ap.parse_args()
    t0 = time.time()
    B_fock = 1.0
    if "A" in args.parts:
        B_fock = part_a()["B_fock"]
    if "B" in args.parts or "C" in args.parts:
        toy = part_b()
        if "C" in args.parts:
            part_c(toy, B_fock)
    if "D" in args.parts:
        part_d()
    print(f"\ndone in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
