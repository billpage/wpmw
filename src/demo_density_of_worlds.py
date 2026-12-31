#!/usr/bin/env python3
r"""
The density of worlds is Husimi's function: W smoothed over one cell.  hbar = m = 1.

Companion to section 17 of docs/analysis/opposite_worlds.md (OW15 to OW18).

  A  (SymPy) the clock from the numbers (OW17), for a state with complex coefficients and packets of any width.
  B  (exact amplitude, double well of step 31) n = h (W smoothed by the packet's Wigner function), the density and the
     current of worlds against blurred rho and blurred j (OW15), the clock from the numbers (OW17); a mixture written
     as one amplitude, for which OW15 fails.
  C  (the same) Royer's well: the chance of its lowest level, and all levels with alternating signs (OW16).
  D  (20 000 worlds with their own clocks, opposite_worlds_minimal.py) counting worlds, and adding them with clocks.
  E  (random numbers) counting worlds by the place of a pointer (OW18).
  F  figure: two packets that meet in free flight, 200 000 worlds on straight lines.

  WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_density_of_worlds.py [--parts ABCDEF]      (five minutes)
"""
import argparse

import numpy as np

import opposite_worlds_minimal as M

x, dx, p_, dp = M.x, M.dx, M.p_, M.dp
S2 = 0.25                                            # variance of |g|^2 for kappa = 4
k_ = 2 * np.pi * np.fft.fftfreq(len(x), dx)
blur = lambda f: np.fft.ifft(np.fft.fft(f) * np.exp(-k_ ** 2 * S2 / 2)).real


def exact(t):
    """the state, rho and the current j"""
    f = M.exact(t); f = f / np.sqrt((abs(f) ** 2).sum() * dx)
    return f, abs(f) ** 2, (np.conj(f) * np.fft.ifft(1j * k_ * np.fft.fft(f))).imag


def wigner(f, P):
    """(h/2) W on the grid x, by the half turn"""
    y = np.arange(-64, 65); pad = np.pad(f, 64); i = np.arange(len(x))[:, None] + 64
    return ((np.conj(pad[i + y]) * pad[i - y]) @ np.exp(2j * np.outer(y * dx, P))).real * dx


# ---------------------------------------------------------------- A
def part_A():
    import sympy as sp
    print("=== Part A: the clock from the numbers (SymPy) ===")
    X, q, p = sp.symbols("X q p", real=True); s, hb = sp.symbols("sigma hbar", positive=True)
    psi = (1 + (1 + 2 * sp.I) * X + (sp.Rational(1, 3) - sp.I) * X ** 2) * sp.exp(-X ** 2 / 3)
    e = sp.expand(psi / sp.exp(-X ** 2 / 3))
    Phi = sp.integrate(e * sp.exp(-X ** 2 / 3 - (X - q) ** 2 / (4 * s ** 2) - sp.I * p * (X - q) / hb),
                       (X, -sp.oo, sp.oo), conds="none")
    L = lambda v: sp.simplify(sp.diff(Phi, v) / Phi)
    print("  (d_q - i p/hbar - (i hbar/2 sigma^2) d_p) ln Phi =",
          sp.simplify(L(q) - sp.I * p / hb - sp.I * hb / (2 * s ** 2) * L(p)))


# ---------------------------------------------------------------- B
def part_B():
    print("=== Part B: the exact amplitude, double well, kappa = 4: largest errors ===")
    s, g = M.s, M.g(M.s); PP = np.arange(-12, 12, .1)
    Gx = np.exp(-(x[:, None] - x) ** 2 / (2 * S2)) / np.sqrt(2 * np.pi * S2) * dx
    v = 1 / (4 * S2); Gp = np.exp(-(p_[:, None] - PP) ** 2 / (2 * v)) / np.sqrt(2 * np.pi * v) * .1

    def amp(fun, w=1):
        A = g * w * np.fft.ifft(np.exp(1j * k_[:, None] * s) * np.fft.fft(fun)[:, None], axis=0)
        return np.fft.fftshift(np.fft.fft(A, axis=1), axes=1)
    for t in (0., 2., 6., 10.):
        f, rho, j = exact(t); n = abs(M.amplitude(f)) ** 2; m = n * dp / (2 * np.pi)
        H = 2 * Gx @ wigner(f, PP) @ Gp.T
        A = amp(f); ok = abs(A) ** 2 > 1e-4 * (abs(A) ** 2).max()
        Lq = (amp(np.fft.ifft(1j * k_ * np.fft.fft(f))) / A)[ok]; Lp = (amp(f, -1j * s) / A)[ok]
        P = np.broadcast_to(p_, A.shape)[ok]
        print(f"  t = {t:4.1f}: n - h W*G {abs(n - H).max():.0e} | density - blurred rho {abs(m.sum(1) - blur(rho)).max():.0e}"
              f" (- rho {abs(m.sum(1) - rho).max():.2f}) | current - blurred j {abs((m * p_).sum(1) - blur(j)).max():.0e}"
              f" | clock from n {max(abs(Lp.imag + 2 * S2 * Lq.real).max(), abs(Lq.imag - P - Lp.real / (2 * S2)).max()):.0e}")
    X = np.linspace(-8, 8, 801); d = X[1] - X[0]; N = lambda f: f / np.sqrt((abs(f) ** 2).sum() * d)
    a = N(np.exp(-(X - 1) ** 2)); b = N(np.exp(-(X + 1) ** 2)); b = N(b - (a @ b * d) * a)
    g0 = lambda s: (2 / np.pi) ** .25 * np.exp(-s * s); g2 = lambda s: g0(s) * (4 * s * s - 1) / np.sqrt(2)
    P = np.linspace(-6, 6, 121); q = X[::10]
    F = lambda g, f: (g(X - q[:, None]) * f) @ np.exp(-1j * np.outer(X, P)) * np.exp(1j * np.outer(q, P)) * d
    n = abs(np.sqrt(.7) * F(g0, a) + np.sqrt(.3) * F(g2, b)) ** 2
    H = .7 * abs(F(g0, a)) ** 2 + .3 * abs(F(g0, b)) ** 2
    print(f"  a mixture 0.7/0.3 as one amplitude, two partner states: n differs from Husimi's function by up to {abs(n - H).max():.2f}")


# ---------------------------------------------------------------- C
def part_C(K=100, w=2.):
    print("=== Part C: Royer's well of stiffness kappa = 4, double well at t = 10 ===")
    f = M.exact(10.); X = np.arange(-512, 512) / 64; h = 1 / 64
    f = np.exp(1j * np.outer(X - x[0], k_)) @ np.fft.fft(f) / len(x) * (abs(X) < 7.9) / np.sqrt((abs(f) ** 2).sum() * dx)
    for (a, b) in ((0, 0), (0, .4), (0, -.4), (-1.35, 0), (1.35, .4)):
        u = X - a; L = [(w / np.pi) ** .25 * np.exp(-w * u * u / 2)]; L.append(np.sqrt(2 * w) * u * L[0])
        for k in range(2, K):
            L.append(np.sqrt(2 * w / k) * u * L[-1] - np.sqrt((k - 1) / k) * L[-2])
        c = abs((np.array(L) * f * np.exp(-1j * b * X)).sum(1) * h) ** 2
        n = abs((M.g(u) * f * np.exp(-1j * b * u)).sum() * h) ** 2
        g = np.interp(2 * a - X, X, f.real) + 1j * np.interp(2 * a - X, X, f.imag)
        W = (np.conj(f) * np.exp(2j * b * u) * g).sum().real * h
        print(f"  ({a:+.2f}, {b:+.1f}): n {n:.4f}, lowest level {c[0]:.4f} | signs of {K} levels {(c * (-1.) ** np.arange(K)).sum():+.4f},"
              f" (h/2) W {W:+.4f} | 2n - 1 = {2 * n - 1:+.4f}")
    gap, most = 9, 0
    for t in range(1, 22):
        f = exact(t)[0]; n = abs(M.amplitude(f)) ** 2; W = wigner(f, p_); ins = slice(24, 104)
        gap = min(gap, (W - 2 * n + 1)[:, ins].min()); most = max(most, n[:, ins][W[:, ins] < -1e-6].max())
    print(f"  t = 1, 2, ... 21, all places: smallest (h/2) W - (2n - 1) {gap:+.4f}; largest n where W < 0: {most:.3f}")


# ---------------------------------------------------------------- D
def part_D(N=20000):
    print(f"=== Part D: {N} worlds with their own clocks, double well; bins of 0.25 ===")
    w = M.start(N, np.random.default_rng(1)); lost = 0
    E = np.arange(-4, 4.01, .25); u = np.linspace(-4, 4, 3201)
    binned = lambda f: np.interp(u, x, f)[:-1].reshape(32, -1).mean(1)
    L1 = lambda a, b: abs(a - b).sum() * .25
    for i in range(1, 501):
        far = abs(w[0]) > 7.5; lost += far.sum(); w = [a[~far] for a in w]      # the lookup grid ends at 8
        w = M.step(*w)
        if i in (100, 300, 500):
            q, p, th, n = w; _, rho, j = exact(i * M.DT); b, r = binned(blur(rho)), binned(rho)
            h = np.histogram(q, E)[0] / (len(q) * .25); c = abs(M.company(q, p, th, n)) ** 2; c = binned(c / (c.sum() * dx))
            var = lambda d: (d * x * x).sum() * dx - ((d * x).sum() * dx) ** 2
            print(f"  t = {i * M.DT:4.1f}: count - blurred rho {L1(h, b):.3f} (sampling {np.sqrt(2 / np.pi * b / (len(q) * .25)).sum() * .25:.3f}),"
                  f" count - rho {L1(h, r):.3f}, with clocks - rho {L1(c, r):.3f} | var q - var x {q.var() - var(rho):+.3f} (0.250)")
    print(f"  worlds dropped at the edge of the lookup grid: {lost}")


# ---------------------------------------------------------------- E
def part_E(N=400000):
    print("=== Part E: stripes cos(6x) in rho, by counting worlds ===")
    rng = np.random.default_rng(3); X = np.linspace(-5, 5, 20001); r = np.exp(-X ** 2 / 2.5) * np.cos(3 * X) ** 2
    X = rng.choice(X, N, p=r / r.sum()); st = lambda u: 2 * abs(np.exp(-6j * u).mean()); ns = lambda: rng.normal(0, .5, N)
    print(f"  strength in rho {st(X):.3f}; in the count of worlds by their own place {st(X + ns()):.3f} (law {np.exp(-36 / 8):.3f})")
    for G in (1, 3, 10, 30, 100):
        print(f"  by the place of a pointer moved by {G:3d} x: {st((G * X + ns() + ns()) / G):.3f} (law {np.exp(-36 * .5 / 2 / G ** 2):.3f})")


# ---------------------------------------------------------------- F
def part_F(d=3., k=3., T=1., s0=.5, N=200000):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from wpmwlib.wpmw_utils import docs_path, output_path
    print("=== Part F: two packets that meet in free flight, kappa = 0 ===")
    z = 1 + .5j * T / s0 ** 2
    G = lambda X, c, v: np.exp(-(X - c - v * T) ** 2 / (4 * s0 ** 2 * z) + 1j * v * (X - c) - .5j * v * v * T)
    Phi0 = lambda q, p: sum(np.exp(-(q - c) ** 2 / (8 * s0 ** 2) - (p - v) ** 2 * s0 ** 2 / 2 + .5j * (p + v) * (q - c))
                            for c, v in ((-d, k), (d, -k)))
    rng = np.random.default_rng(2); left = rng.random(N) < .5
    q = np.where(left, -d, d) + rng.normal(0, np.sqrt(2) * s0, N); p = np.where(left, k, -k) + rng.normal(0, 1 / (np.sqrt(2) * s0), N)
    F = Phi0(q, p); th, a = np.angle(F) + .5 * p * p * T, abs(F); q = q + p * T
    X = np.linspace(-5, 5, 501); h = X[1] - X[0]; unit = lambda r: r / (r.sum() * h)
    rho = unit(abs(G(X, -d, k) + G(X, d, -k)) ** 2); s2 = s0 ** 2 * abs(z) ** 2
    ker = np.exp(-(X[:, None] - X) ** 2 / (2 * s2)) / np.sqrt(2 * np.pi * s2); nb = ker @ rho * h
    amp = np.zeros(len(X), complex)
    for i in np.array_split(np.flatnonzero(a > 1e-3), 200):
        u = X[:, None] - q[i]; amp += (np.exp(1j * th[i]) / a[i] * np.exp(-u * u / (4 * s0 ** 2 * z) + 1j * p[i] * u)).sum(1)
    rc = unit(abs(amp) ** 2); e = np.arange(-5, 5.01, .2); m = (e[1:] + e[:-1]) / 2; hc = np.histogram(q, e)[0] / (N * .2)
    st = lambda f: 2 * abs((f * np.exp(-2j * k * X)).sum()) * h
    print(f"  largest error (peak {rho.max():.2f}): count - blurred rho {abs(hc - np.interp(m, X, nb)).max():.4f},"
          f" with clocks - rho {abs(rc - rho).max():.4f}; stripes: rho {st(rho):.4f}, with clocks {st(rc):.4f},"
          f" count {2 * abs(np.exp(-2j * k * q).mean()):.4f} (sampling about {2 / np.sqrt(N):.3f})")
    BL, OR, INK, MUT = "#257de0", "#f47230", "#1f1f1e", "#6b6a66"
    plt.rcParams.update({"font.size": 11, "axes.edgecolor": "#b9b8b2", "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT})
    fig = plt.figure(figsize=(12, 5.4)); g = fig.add_gridspec(2, 3, height_ratios=[1, 3], width_ratios=[2.6, .9, 4.2], hspace=.1,
                                                              wspace=.08, left=.055, right=.985, top=.9, bottom=.11)
    mid = fig.add_subplot(g[1, 0]); top = fig.add_subplot(g[0, 0], sharex=mid); side = fig.add_subplot(g[1, 1], sharey=mid)
    g2 = g[:, 2].subgridspec(1, 2, width_ratios=[.02, 1]); big = fig.add_subplot(g2[1])
    mid.imshow(ker.T * rho, origin="lower", extent=(-5, 5, -5, 5), aspect="auto", cmap="Greys")
    mid.plot([-5, 5], [-5, 5], color=MUT, lw=1, ls=":"); mid.set(xlabel="$x$, place of the particle", ylabel="$q$, place of the world")
    top.fill_between(X, rho, color=BL, alpha=.15, lw=0); top.plot(X, rho, color=BL, lw=2); top.tick_params(labelbottom=False); top.set_yticks([])
    top.set_title("(a) one joint density, two marginals", loc="left", fontsize=11, color=INK)
    top.text(.02, .72, r"$\rho = \int W\,dP$", transform=top.transAxes, color=INK)
    side.fill_betweenx(X, nb, color=OR, alpha=.15, lw=0); side.plot(nb, X, color=OR, lw=2); side.set_xticks([]); side.tick_params(labelleft=False)
    side.set_title("density\nof worlds", loc="left", fontsize=11, color=INK)
    big.bar(m, hc, .18, color=OR, alpha=.45, label="200 000 worlds, counted"); big.plot(X, nb, color=OR, lw=2, label=r"$\rho$ blurred by $|g|^2$")
    big.plot(X, rho, color=BL, lw=2, label=r"$\rho$, exact"); big.plot(X[::6], rc[::6], "o", ms=5, mfc="white", mec=BL, mew=1.4, label="same worlds, with clocks")
    big.set(xlabel="position", xlim=(-5, 5), ylim=(0, 1.38 * rho.max())); big.set_yticks([]); big.legend(frameon=False, ncol=2, loc="upper center", fontsize=10)
    big.set_title("(b) counted, and added with clocks", loc="left", fontsize=11, color=INK)
    for A in (mid, top, side, big):
        A.spines[["top", "right"]].set_visible(False)
    name = "opposite_worlds_husimi.png"
    fig.savefig(output_path(name), dpi=150)
    if docs_path(name):
        fig.savefig(docs_path(name), dpi=150)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--parts", default="ABCDEF")
    for P in ap.parse_args().parts:
        globals()["part_" + P]()
