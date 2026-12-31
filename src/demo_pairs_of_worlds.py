#!/usr/bin/env python3
r"""
Companion to docs/supplement/pairs_of_worlds.md (PW1 to PW3): what a pair of worlds is in step 32, and how
W is read from all of them.  hbar = m = 1.

  A  exact checks (SymPy): the pair formula for a Gaussian packet; the turning of a pair; its kicks
  B  four worlds, ten entries: every pair written out
  C  how many worlds it takes: W in the middle of an empty gap, from pairs
  D  one pair in motion: harmonic well, double well
  E  the minimal program: W by pairs at t = 10, against the exact W
  F  four figures

  WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_pairs_of_worlds.py [--parts ABCDEF]    (three minutes)
"""
from __future__ import annotations

import argparse

import numpy as np

import opposite_worlds_minimal as mini

SG = 0.5                                       # width of the partner packet: |g|^2 has variance SG^2
A0 = 3.0                                       # the two pulses sit at -A0 and +A0


def part_a():
    import sympy as sp
    x, y = sp.symbols("x y", real=True)
    qj, pj, qk, pk, X, P, s = sp.symbols("q_j p_j q_k p_k X P sigma", real=True)
    s = sp.symbols("sigma", positive=True)
    # <g_j| Pi_Z |g_k>: the exponent of g(x - q_j) e^{-i p_j (x - q_j)} e^{2iP(x - X)} g(2X - x - q_k) e^{i p_k (2X - x - q_k)}
    e = -(x - qj) ** 2 / (4 * s ** 2) - (2 * X - x - qk) ** 2 / (4 * s ** 2) - sp.I * pj * (x - qj) \
        + 2 * sp.I * P * (x - X) + sp.I * pk * (2 * X - x - qk)
    a, b, c = sp.Poly(sp.expand(e), x).all_coeffs()                      # Gaussian integral: exp(c - b^2/4a), and
    pref = sp.simplify(sp.sqrt(sp.pi / -a) / sp.sqrt(2 * sp.pi * s ** 2))      # its prefactor times (2 pi s^2)^(-1/2)
    u, v = X - (qj + qk) / 2, P - (pj + pk) / 2
    want = -u ** 2 / (2 * s ** 2) - 2 * s ** 2 * v ** 2 + sp.I * (-(pj + pk) / 2 * (qk - qj) + u * (pk - pj) - v * (qk - qj))
    print("  A1 pair formula for a Gaussian packet: prefactor", pref, "; exponent minus formula:", sp.simplify(sp.expand(c - b ** 2 / (4 * a) - want)))
    V = sp.Function("V")
    dVj, dVk = V(y).diff(y).subs(y, qj), V(y).diff(y).subs(y, qk)
    # Newton and the clock at the rate L, for each of the two
    rate = (pk ** 2 / 2 - V(qk)) - (pj ** 2 / 2 - V(qj)) - ((-dVj - dVk) / 2 * (qk - qj) + (pj + pk) / 2 * (pk - pj))
    print("  A2 turning of a pair + [V_k - V_j - (q_k - q_j)(V'_j + V'_k)/2]:", sp.simplify(rate + V(qk) - V(qj) - (qk - qj) * (dVj + dVk) / 2))
    d, c2, c3, c4 = sp.symbols("d c2 c3 c4")
    U = lambda z: c2 * z ** 2 / 2 + c3 * z ** 3 / 6 + c4 * z ** 4 / 24
    dU = lambda z: c2 * z + c3 * z ** 2 / 2 + c4 * z ** 3 / 6
    print("  A3 the turning about the midpoint, V to fourth order:", sp.factor(-(U(y + d) - U(y - d) - d * (dU(y + d) + dU(y - d)))), " (d: half the distance)")


    # A4: the rate of the phase of a pair in Dittrich, Gomez and Pachon (2010), eq. (11), with r = (p, q)
    m = sp.symbols("m", positive=True)
    H = lambda q, p: p ** 2 / (2 * m) + V(q)
    area = (pj + pk) / (2 * m) * (pk - pj) + (dVj + dVk) / 2 * (qk - qj)     # d(middle)/dt ^ (r_k - r_j)
    print("  A4 their rate (area of middle and chord, less H_k - H_j) minus the rate of PW2:",
          sp.simplify(area - H(qk, pk) + H(qj, pj) + V(qk) - V(qj) - (qk - qj) * (dVj + dVk) / 2))
    # A5: one world of a pair kicked by a wave e^{ikx}: the whole entry of the pair, Gaussian packet
    k = sp.symbols("k", real=True)
    def entry(qj, pj, qk, pk, X, P):
        u, v = X - (qj + qk) / 2, P - (pj + pk) / 2
        return -u ** 2 / (2 * s ** 2) - 2 * s ** 2 * v ** 2 + sp.I * (-(pj + pk) / 2 * (qk - qj) + u * (pk - pj) - v * (qk - qj))
    a = sp.I * k * qk + entry(qj, pj, qk, pk + k, X, P) - sp.I * k * X - entry(qj, pj, qk, pk, X, P - k / 2)
    b = -sp.I * k * qj + entry(qj, pj + k, qk, pk, X, P) + sp.I * k * X - entry(qj, pj, qk, pk, X, P - k / 2)
    print("  A5 pair with one world kicked by k, minus e^{+-ikX} times the old pair moved by k/2:", sp.simplify(sp.expand(a)), sp.simplify(sp.expand(b)))
    # A6 (numerical): the whole rule for a cosine against the Schroedinger equation, for two pulses
    z, V0, kk = np.linspace(-12, 12, 4801), 0.7, 1.3
    f = np.exp(-(z + 1.1) ** 2 + 0.6j * z) + 0.8j * np.exp(-1.5 * (z - 1.3) ** 2 - 0.9j * z)
    y_ = np.arange(-1500, 1501)
    def wig(f, h, i, P):
        return (np.conj(f[i - y_]) * h[i + y_] * np.exp(-2j * P * 0.005 * y_)).sum() * 0.005 / np.pi
    d_, worst = -1j * V0 * np.cos(kk * z) * f, 0.0
    for i in (2100, 2300, 2400, 2550, 2700):
        for P in (-1.0, 0.2, 0.9):
            lhs = (wig(f, d_, i, P) + wig(d_, f, i, P)).real
            worst = max(worst, abs(lhs - V0 * np.sin(kk * z[i]) * (wig(f, f, i, P - kk / 2) - wig(f, f, i, P + kk / 2)).real))
    print(f"  A6 (numerical) kicks of k/2 against the potential term of the Schroedinger equation, 15 points: largest difference {worst:.0e}")


# two pulses with the width of the packet, relative phase ph: worlds, clocks and W in closed form
def two_pulses(ph):
    one = lambda q, p, a: np.exp(-(q - a) ** 2 / (8 * SG ** 2) - (SG * p) ** 2 / 2 + 0.5j * p * (q - a))
    Phi = lambda q, p: (one(q, p, -A0) + np.exp(1j * ph) * one(q, p, A0)) / np.sqrt(2)
    G = lambda u, v: np.exp(-u * u / (2 * SG ** 2) - 2 * (SG * v) ** 2)         # (h/2) times the W of the packet
    W = lambda X, P: 0.5 * (G(X + A0, P) + G(X - A0, P)) + G(X, P) * np.cos(ph - 2 * A0 * P)
    return Phi, G, W


def draw(N, ph, rng):
    """Worlds from n = |Phi|^2 (by rejection), each with its clock."""
    Phi, _, _ = two_pulses(ph)
    q, p = np.empty(0), np.empty(0)
    while len(q) < N:
        a = np.where(rng.random(2 * N + 20) < 0.5, -A0, A0) + np.sqrt(2) * SG * rng.normal(size=2 * N + 20)
        b = rng.normal(size=2 * N + 20) / (np.sqrt(2) * SG)
        prop = 0.5 * (np.exp(-(a + A0) ** 2 / (4 * SG ** 2)) + np.exp(-(a - A0) ** 2 / (4 * SG ** 2))) * np.exp(-(SG * b) ** 2)
        keep = rng.random(len(a)) < abs(Phi(a, b)) ** 2 / (2 * prop)
        q, p = np.append(q, a[keep]), np.append(p, b[keep])
    q, p = q[:N], p[:N]
    f = Phi(q, p)
    return q, p, np.angle(f), abs(f) ** 2


def pair_terms(q, p, th, n, X, P, G):
    """The N x N table of contributions to (h/2) W(Z); entry (j, k) + (k, j) is the pair, (j, j) a world with itself."""
    dq, dp = q[None] - q[:, None], p[None] - p[:, None]
    mq, mp = (q[None] + q[:, None]) / 2, (p[None] + p[:, None]) / 2
    phi = th[None] - th[:, None] - mp * dq
    u, v = X - mq, P - mp
    return G(u, v) * np.cos(phi + u * dp - v * dq) / np.sqrt(n[None] * n[:, None])


def norm(q, p, th, n):
    """N^2 <psi^|psi^>, from the overlaps of the packets."""
    dq, dp = q[None] - q[:, None], p[None] - p[:, None]
    phi = th[None] - th[:, None] - (p[None] + p[:, None]) / 2 * dq
    return (np.exp(-dq ** 2 / (8 * SG ** 2) - (SG * dp) ** 2 / 2) * np.cos(phi) / np.sqrt(n[None] * n[:, None])).sum()


def part_b():
    Phi, G, W = two_pulses(np.pi)
    q, p = np.array([-3.3, -2.8, 2.7, 3.2]), np.array([0.4, -0.5, 0.3, -0.2])
    f = Phi(q, p)
    th, n = np.angle(f), abs(f) ** 2
    print("  two pulses at -3 and +3 in opposite phase; four worlds:")
    for k in range(4):
        print(f"    world {k + 1}: q = {q[k]:+.1f}, p = {p[k]:+.1f}, clock {th[k] / np.pi:+.3f} pi, n = {n[k]:.3f}")
    print("    pair   midpoint (X, P)   phi / pi   sign cos phi   weight 1/sqrt(n n')   adds to (h/2)W at (0, 0)")
    T, nn = pair_terms(q, p, th, n, 0.0, 0.0, G), norm(q, p, th, n)
    for j in range(4):
        for k in range(j, 4):
            phi = (th[k] - th[j] - (p[j] + p[k]) / 2 * (q[k] - q[j])) / np.pi
            phi = (phi + 1 + 1e-9) % 2 - 1
            print(f"    {j + 1} {k + 1}    ({(q[j] + q[k]) / 2:+.2f}, {(p[j] + p[k]) / 2:+.2f})      {phi:+.3f}     {np.cos(np.pi * phi):+.3f}         {1 / np.sqrt(n[j] * n[k]):.3f}"
                  f"                 {(1 if j == k else 2) * T[j, k] / nn:+.4f}")
    print(f"    sum of the ten: {T.sum() / nn:+.4f}; exact {W(0, 0):+.4f}")
    a, b = 4, 9
    print(f"  {a} worlds at z, {b} at z', clocks in step: {a * b} pairs, each with the weight 1/sqrt({a} x {b}) = {1 / np.sqrt(a * b):.4f}, make {a * b / np.sqrt(a * b):.1f}"
          f" = sqrt({a} x {b}); bright {(a ** 0.5 + b ** 0.5) ** 2 / 4:.2f}, dark {(a ** 0.5 - b ** 0.5) ** 2 / 4:.2f}, together {(a + b) / 2}")


def part_c(seeds=200):
    for ph, name in ((np.pi, "opposite phase"), (np.pi / 2, "a quarter turn apart")):
        Phi, G, W = two_pulses(ph)
        print(f"  two pulses, {name}: (h/2) W at (0, 0), exact {W(0, 0):+.3f}, and at (0, pi/12), exact {W(0, np.pi / 12):+.3f}")
        for N in (4, 10, 100, 1000):
            m = seeds if N < 1000 else 40
            r = []
            for s in range(m):
                w = draw(N, ph, np.random.default_rng(s))
                nn = norm(*w)
                T = pair_terms(*w, 0.0, 0.0, G)
                r.append((T.sum() / nn, pair_terms(*w, 0.0, np.pi / 12, G).sum() / nn, np.trace(T) / nn, (abs(w[0]) < 1).sum()))
            r = np.array(r)
            print(f"    {N:5d} worlds, {N * (N - 1) // 2:6d} pairs: {r[:, 0].mean():+.3f} (scatter {r[:, 0].std():.3f}), {r[:, 1].mean():+.3f} (scatter {r[:, 1].std():.3f});"
                  f" worlds with |q| < 1: {r[:, 3].mean():.2f}")


def fly(z, V, dV, T, dt=0.002):
    """Newton (leapfrog) and the clock at the rate L for worlds z = (q, p, th); rows of q, p, th."""
    q, p, th = (np.array(a, float) for a in z)
    out = [(q, p, th)]
    for _ in range(round(T / dt)):
        q, th = q + 0.5 * dt * p, th + 0.25 * dt * p * p
        p, th = p - dt * dV(q), th - dt * V(q)
        q, th = q + 0.5 * dt * p, th + 0.25 * dt * p * p
        out.append((q, p, th))
    return np.array(out)


ANGLE = lambda o: o[:, 2, 1] - o[:, 2, 0] - (o[:, 1, 0] + o[:, 1, 1]) / 2 * (o[:, 0, 1] - o[:, 0, 0])
WELLS = (("harmonic well, omega = 0.8", lambda x: 0.32 * x * x, lambda x: 0.64 * x),
         ("double well", mini.V, mini.dV))
PAIR = ((-2.4, -0.9), (0.6, 2.2), (0.0, 0.9))


def part_d(T=6.0):
    for name, V, dV in WELLS:
        o = fly(PAIR, V, dV, T)
        mid = o[:, :2].mean(2)
        one = fly([[a] for a in (mid[0, 0], mid[0, 1], 0.0)], V, dV, T)
        q = o[:, 0]
        r = -(V(q[:, 1]) - V(q[:, 0]) - (q[:, 1] - q[:, 0]) * (dV(q[:, 0]) + dV(q[:, 1])) / 2)
        phi, inte = ANGLE(o), np.append(0, np.cumsum((r[1:] + r[:-1]) / 2) * 0.002)
        d = np.hypot(*(mid - one[:, :2, 0]).T)
        print(f"  {name}: phi goes from {phi[0]:+.3f} to {phi[-1]:+.3f}; by the formula {phi[0] + inte[-1]:+.3f}; "
              f"largest distance of the midpoint from a Newton path that starts there {d.max():.3f}")


def part_e(N=5000, quiet=False):
    q, p, th, n = mini.start(N, np.random.default_rng(1))
    rows = []
    for i in range(500):
        q, p, th, n = mini.step(q, p, th, n)
        if (i + 1) % 25 == 0:
            a, b = mini.company(q, p, th, n), mini.exact((i + 1) * mini.DT)
            r = lambda f: (abs(f[mini.x > 0]) ** 2).sum() / (abs(f) ** 2).sum()
            rows.append(((i + 1) * mini.DT, r(a), r(b), (q > 0).mean()))
    if quiet:
        return np.array(rows)
    b, x = mini.exact(10.0), mini.x
    G = lambda u, v: np.exp(-u * u / (2 * SG ** 2) - 2 * (SG * v) ** 2)
    nn = norm(q, p, th, np.maximum(n, 1e-3 * n.max()))
    print(f"  minimal program, {N} worlds, t = 10: {N * (N - 1) // 2} pairs")
    for X, P in ((-1.5, 0.0), (1.5, 0.0), (0.0, 0.4), (0.0, -0.4), (0.25, -0.4), (0.0, 0.0), (3.5, 2.0)):
        s = 0.0
        for k in np.array_split(np.arange(N), 10):                          # the table in strips
            dq, dp, mq, mp = q[None] - q[k, None], p[None] - p[k, None], (q[None] + q[k, None]) / 2, (p[None] + p[k, None]) / 2
            m = np.maximum(n, 1e-3 * n.max())
            s += (G(X - mq, P - mp) * np.cos(th[None] - th[k, None] - mp * dq + (X - mq) * dp - (P - mp) * dq) / np.sqrt(m[None] * m[k, None])).sum()
        X_ = round((X + 8) / 0.125)
        y = np.arange(-min(X_, 127 - X_), min(X_, 127 - X_) + 1)
        ex = (np.conj(b[X_ - y]) * b[X_ + y] * np.exp(-2j * P * 0.125 * y)).sum().real / (abs(b) ** 2).sum()
        near = (np.hypot(q - X, p - P) < 0.5).sum()
        print(f"    (h/2) W({X:+.2f}, {P:+.2f}): by pairs {s / nn:+.3f}, exact {ex:+.3f}; worlds within 0.5 of the point: {near}")


def part_f():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, FancyArrowPatch
    from demo_opposite_worlds import clock_face
    from demo_signs_as_parities import GRID, INK, MUTED, NO, YES, save_fig, style
    style()
    box = lambda a, title, x=(-5, 5), y=(-2.6, 2.6): (a.set(xlim=x, ylim=y, title=title, xlabel="position", ylabel="momentum"), a.set_aspect("equal"))

    # 1: from a signed world to a pair
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.7), constrained_layout=True)
    a = ax[0]
    box(a, "(a) One signed world, at Z")
    a.set(xticks=[], yticks=[])
    a.add_patch(Circle((0, 0), 0.32, fc=NO, ec=INK, lw=1.5, zorder=3))
    a.text(0, -0.03, "–", ha="center", va="center", color="white", fontsize=17, zorder=4)
    a.text(0, -0.85, "it is at Z, and it has the sign of W there", ha="center", color=MUTED, fontsize=9.5)
    a = ax[1]
    box(a, "(b) One pair: two worlds, and Z half way between")
    a.set(xticks=[], yticks=[])
    zj, zk = np.array([-3.2, -0.9]), np.array([3.2, 0.9])
    a.plot([zj[0], zk[0]], [zj[1], zk[1]], color=MUTED, lw=1.2, ls="--", zorder=1)
    clock_face(a, *zj, 1.3, r=0.45)
    clock_face(a, *zk, -1.6, r=0.45)
    a.plot(0, 0, "x", color=INK, ms=9, mew=2)
    a.text(0.15, -0.55, "Z, the middle", color=INK, fontsize=9.5)
    a.text(zj[0], zj[1] - 0.95, r"$q_j,\ p_j,\ \theta_j$", ha="center", color=INK)
    a.text(zk[0], zk[1] + 0.65, r"$q_k,\ p_k,\ \theta_k$", ha="center", color=INK)
    a.text(-4.7, 1.75, "the sign at Z is $\\cos\\varphi$, with\n$\\varphi=\\theta_k-\\theta_j-\\bar p\\,(q_k-q_j)/\\hbar$", color=INK, fontsize=10.5)
    save_fig(fig, "pairs_of_worlds_idea.png")

    # 2: the same state as signed worlds, as worlds with clocks, and as midpoints of pairs
    rng = np.random.default_rng(4)
    ph = np.pi
    Phi, G, W = two_pulses(ph)
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.1), constrained_layout=True)
    X, P = rng.uniform(-5, 5, 400_000), rng.uniform(-3, 3, 400_000)
    w = W(X, P)
    k = rng.random(len(X)) < abs(w)
    X, P, w = X[k][:3000], P[k][:3000], w[k][:3000]
    for a, t in zip(ax, ("(a) 3000 signed worlds, drawn from W", "(b) 100 worlds with clocks", "(c) The middles of their 4950 pairs")):
        a.set(xlim=(-5, 5), ylim=(-3, 3), title=t, xlabel="position", ylabel="momentum")
    for sgn, c, lab in ((1, YES, "sign +"), (-1, NO, "sign –")):
        m = np.sign(w) == sgn
        ax[0].plot(X[m], P[m], ".", ms=3, color=c, label=lab)
    q, p, th, n = draw(100, ph, rng)
    for i in range(len(q)):
        ax[1].plot([q[i], q[i] + 0.28 * np.sin(th[i])], [p[i], p[i] + 0.28 * np.cos(th[i])], color=NO, lw=1.2)
    ax[1].plot(q, p, "o", ms=3.5, color=INK)
    j, k = np.triu_indices(len(q), 1)
    c = np.cos(th[k] - th[j] - (p[j] + p[k]) / 2 * (q[k] - q[j]))
    for sgn, col, lab in ((1, YES, "cos > 0"), (-1, NO, "cos < 0")):
        m = np.sign(c) == sgn
        ax[2].scatter((q[j] + q[k])[m] / 2, (p[j] + p[k])[m] / 2, s=9 * abs(c[m]), color=col, lw=0, label=lab)
    for a in (ax[0], ax[2]):
        a.legend(loc="upper right", frameon=True, facecolor="white", edgecolor=GRID, fontsize=8.5, markerscale=2)
    save_fig(fig, "pairs_of_worlds_count.png")

    # 3: one pair in motion
    fig, ax = plt.subplots(1, 3, figsize=(13.5, 4.1), constrained_layout=True)
    for a, (name, V, dV), t in zip(ax, WELLS, ("(a) Harmonic well", "(b) Double well")):
        o = fly(PAIR, V, dV, 2.5)
        mid = o[:, :2].mean(2)
        one = fly([[b] for b in (mid[0, 0], mid[0, 1], 0.0)], V, dV, 2.5)
        for i in (0, 1):
            a.plot(o[:, 0, i], o[:, 1, i], color=YES, lw=1.8, label="the two worlds" if i == 0 else None)
        a.plot(*one[:, :2, 0].T, color=MUTED, lw=4, alpha=0.35, label="Newton from the middle")
        a.plot(*mid.T, color=NO, lw=1.6, ls="--", label="the middle of the pair")
        for m in (0, 450, 900):
            a.plot(o[m, 0], o[m, 1], "o-", color=INK, lw=0.7, ms=4)
            a.plot(*mid[m], "x", color=NO, ms=7, mew=2)
        a.set(title=t, xlabel="position", ylabel="momentum", ylim=(-4.4, 3.6))
        a.legend(frameon=False, fontsize=8.5, loc="lower left")
        t_ = 0.002 * np.arange(len(o))
        ax[2].plot(t_, ANGLE(o) / np.pi, color=MUTED if V is not mini.V else YES, lw=2, label=t[4:].lower())
    ax[2].set(title=r"(c) The angle $\varphi$ of the pair", xlabel="time", ylabel=r"$\varphi/\pi$")
    ax[2].legend(frameon=False)
    save_fig(fig, "pairs_of_worlds_motion.png")

    # 4: what one step does, and the result
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.0), constrained_layout=True)
    q, p, th, n = mini.start(5000, np.random.default_rng(1))
    for _ in range(200):
        q, p, th, n = mini.step(q, p, th, n)
    F0 = mini.amplitude(mini.company(q, p, th, n))
    F1 = np.fft.fftshift(np.fft.fft(np.exp(-0.2j * mini.R) * np.fft.ifft(np.fft.ifftshift(F0, axes=1), axis=1), axis=1), axes=1)
    i = round((0.0 + 8) / 0.125)
    e = mini.p_[0] - 0.1 + 0.2 * np.arange(129)
    c0, c1 = (np.insert(np.cumsum(abs(F[i]) ** 2) / (abs(F[i]) ** 2).sum(), 0, 0) for F in (F0, F1))
    a = ax[0]
    a.plot(e, c0, color=MUTED, lw=2, label="before contact")
    a.plot(e, c1, color=YES, lw=2, label="after contact")
    for r in (0.12, 0.3, 0.5, 0.7, 0.88):
        u, w = np.interp(r, c0, e), np.interp(r, c1, e)
        a.add_patch(FancyArrowPatch((u, r), (w, r), arrowstyle="-|>", mutation_scale=11, color=NO, lw=1.6, shrinkA=0, shrinkB=0, zorder=4))
        a.plot(u, r, "o", color=INK, ms=5, zorder=5)
    a.set(xlim=(-4, 4.5), xlabel="momentum", ylabel="fraction of the worlds below", title="(a) The push at q = 0: each world keeps its rank")
    a.legend(frameon=False, loc="upper left")
    o = part_e(quiet=True)
    a = ax[1]
    a.plot(o[:, 0], o[:, 2], color=MUTED, lw=4, alpha=0.4, label="exact")
    a.plot(o[:, 0], o[:, 1], color=YES, lw=2, label="from the company of 5000 worlds")
    a.plot(o[:, 0], o[:, 3], color=NO, lw=1.6, ls="--", label="counting the worlds")
    a.set(xlabel="time", ylabel="chance of being on the right", title="(b) The minimal program, double well", ylim=(0, None))
    a.legend(frameon=False)
    save_fig(fig, "pairs_of_worlds_algorithm.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default="ABCDEF")
    parts = ap.parse_args().parts
    for k, f, title in (("A", part_a, "exact checks (SymPy)"), ("B", part_b, "four worlds, ten entries"), ("C", part_c, "W in an empty gap, from pairs"),
                        ("D", part_d, "one pair in motion, without exchange"), ("E", part_e, "W by pairs after a run of the minimal program"), ("F", part_f, "figures")):
        if k in parts:
            print(f"=== Part {k}: {title} ===", flush=True)
            f()


if __name__ == "__main__":
    main()
