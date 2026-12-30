#!/usr/bin/env python3
r"""
Royer's parity for several particles, and which pairs of worlds answer for it.  hbar = m = 1.

Companion to section 9 of docs/supplement/signs_as_parities.md (RP17 to RP19) and to section 10 of
docs/analysis/opposite_worlds.md (OW14).

  A  (quadrature) half turns of one, two and three particles: joint and single parities and the chances of joint
     answers (RP17, RP18); a particle's own W as an integral of the joint W; exchange as a parity (RP19).
  B  (3000 worlds) the two particles of docs/supplement/worlds_benchmarks.md, section 3, after they have met: parities
     from the wave function of the worlds, and from pairs of worlds (OW14). Needs gcc (src/worlds.c).
  F  figure: two particles, two worlds, one parity.

  WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_several_particles.py [--parts ABF]      (two minutes)
"""
import argparse
import itertools

import numpy as np

SIGNS = (1, -1)


# ---------------------------------------------------------------- half turns on a grid that is symmetric about 0
def axis(L, n): return (np.arange(n) - (n - 1) / 2) * (2 * L / n)


def turn(psi, x, places):
    """half turn of the particles in places = {particle: (X, P)}; X must be a multiple of half the grid step"""
    out = psi; dx = x[1] - x[0]
    for i, (X, P) in places.items():
        k = round(2 * X / dx); assert abs(k * dx - 2 * X) < 1e-9
        out = np.flip(out, axis=i); out = np.roll(out, k, axis=i)
        sh = [1] * psi.ndim; sh[i] = -1; out = out * np.exp(2j * P * (x - X)).reshape(sh)
    return out


norm = lambda f: f / np.sqrt((abs(f) ** 2).sum())
mean = lambda f, x, places: np.vdot(f, turn(f, x, places)).real


def chances(f, x, Z):
    """chances of the joint answers, from the projections themselves"""
    out = {}
    for s in itertools.product(SIGNS, repeat=f.ndim):
        g = f
        for i, si in enumerate(s): g = (g + si * turn(g, x, {i: Z[i]})) / 2
        out[s] = (abs(g) ** 2).sum()
    return out


def from_parities(f, x, Z):
    """the same from RP18: all joint parities of some of the particles"""
    N = f.ndim; E = {A: mean(f, x, {i: Z[i] for i in A}) for r in range(N + 1) for A in itertools.combinations(range(N), r)}
    return {s: sum(np.prod([s[i] for i in A]) * e for A, e in E.items()) / 2 ** N for s in itertools.product(SIGNS, repeat=N)}


def product(*fs):
    out = fs[0]
    for g in fs[1:]: out = np.multiply.outer(out, g)
    return out


def part_A():
    print("=== Part A: several particles, by quadrature ===")
    x = axis(4, 160); d = 2.0; pulse = lambda c: np.where(abs(x - c) < 1, 1 + np.cos(np.pi * (x - c)), 0.0)
    L, R = pulse(-d), pulse(d); Z = ((0., 0.),) * 2; worst = 0
    print("  A1 two particles, |left, right> + e^{i theta} |right, left>, raised cosines with an empty gap; turned about the middle")
    for name, th in (("0", 0), ("pi/3", np.pi / 3), ("pi/2", np.pi / 2), ("pi", np.pi)):
        f = norm(product(L, R) + np.exp(1j * th) * product(R, L)); c, q = chances(f, x, Z), from_parities(f, x, Z); worst = max(worst, *(abs(c[s] - q[s]) for s in c))
        print(f"       theta = {name:5s} parity of particle 1 alone {mean(f, x, {0: Z[0]}):+.4f}, of 2 alone {mean(f, x, {1: Z[1]}):+.4f}, joint {mean(f, x, {0: Z[0], 1: Z[1]}):+.4f};"
              f" chances ++ +- -+ -- {' '.join(f'{c[s]:.4f}' for s in c)}")
    a, b = norm(product(L, R).astype(complex)), norm(product(R, L).astype(complex)); print(f"       mixture of the two   joint {(mean(a, x, {0: Z[0], 1: Z[1]}) + mean(b, x, {0: Z[0], 1: Z[1]})) / 2:+.4f}")
    y = axis(4, 56); L3, R3 = (np.where(abs(y - c) < 1, 1 + np.cos(np.pi * (y - c)), 0.0) for c in (-d, d)); g = norm(product(L3, L3, L3) - product(R3, R3, R3)).astype(complex); O = (0., 0.)
    c, q = chances(g, y, (O,) * 3), from_parities(g, y, (O,) * 3); worst = max(worst, *(abs(c[s] - q[s]) for s in c))
    print(f"  A2 three particles, |left, left, left> - |right, right, right>: parity of one {mean(g, y, {0: O}):+.4f}, of two {mean(g, y, {0: O, 1: O}):+.4f}, of all three {mean(g, y, {0: O, 1: O, 2: O}):+.4f}")
    rng = np.random.default_rng(3); dx = x[1] - x[0]; ga = lambda q0, p0: np.exp(-(x - q0) ** 2 + 1j * p0 * x)
    f = norm(product(ga(-.8, .7), ga(.5, -.4)) + .8j * product(ga(.6, 0), ga(-.9, 1.1)) + .5 * product(ga(0, -1), ga(.2, .3))); W = [(dx / 2 * rng.integers(-20, 20), rng.normal()) for _ in range(2)]
    c, q = chances(f, x, W), from_parities(f, x, W); worst = max(worst, *(abs(c[s] - q[s]) for s in c)); print(f"  A3 chances from the projections and from RP18, these states and a random one: largest difference {worst:.1e}")
    E1, E2, E12 = (mean(f, x, p) for p in ({0: W[0]}, {1: W[1]}, {0: W[0], 1: W[1]})); print(f"       random state: |E1 + E2| = {abs(E1 + E2):.4f} <= 1 + E12 = {1 + E12:.4f};  |E1 - E2| = {abs(E1 - E2):.4f} <= 1 - E12 = {1 - E12:.4f}")
    # W_1(Z1) = int W(Z1, Z2) dZ2, i.e. E1 = (2/h) int E12 dZ2 with h = 2 pi
    ks = range(-160, 161); Ps = np.arange(-12, 12, .25); s = 0
    t1 = turn(f, x, {0: W[0]})
    for k in ks:
        X = k * dx / 2; g = np.conj(f) * np.roll(np.flip(t1, 1), k, axis=1); s += (g.sum(0) @ np.exp(2j * np.outer(x - X, Ps))).sum().real
    print(f"  A4 particle 1 alone, (2/h) int (joint parity) dZ2 against its own parity: {s * (dx / 2) * .25 / np.pi:.6f}, {E1:.6f}")
    n = 128; x = axis(6, n); dx = x[1] - x[0]; ga = lambda q0, p0: np.exp(-(x - q0) ** 2 / 2 + 1j * p0 * x); u, v = ga(-1.2, .5), ga(.7, -.3)
    print("  A5 exchange as a parity (RP19): mean of the exchange; h int W(z, z) dz")
    for name, f in (("symmetric", product(u, v) + product(v, u)), ("antisymmetric", product(u, v) - product(v, u)), ("neither, u(x1) v(x2)", product(u, v))):
        f = norm(f); s = 0; Ps = np.arange(-8, 8, .1)
        for k in range(-n, n + 1):
            X = k * dx / 2; g = np.conj(f) * np.roll(np.flip(f, (0, 1)), (k, k), (0, 1)); e = np.exp(2j * np.outer(x - X, Ps)); s += np.einsum("ap,ab,bp->", e, g, e, optimize=True).real
        print(f"       {name:22s} {np.vdot(f, f.T).real:+.6f}; {2 * np.pi * (2 / (2 * np.pi)) ** 2 * s * dx / 2 * .1:+.6f}")


# ---------------------------------------------------------------- pairs of worlds
def part_B(N=3000):
    import study_worlds_benchmarks as sb
    print(f"=== Part B: {N} worlds, two particles that have met (t = pi) ===")
    M = sb.TWO(); w = M.start(N, sb.CS2, np.random.default_rng(1)); f = sb.nrm(M.run(w, np.pi / 192, 192)); q, p, th, n = w; x = M.x
    a = np.exp(1j * th) / np.sqrt(np.maximum(n, 1e-3 * n.max()))
    br = lambda Q, P, q2, p2: np.exp(-((Q[:, None] - q2[None]) ** 2 + (P[:, None] - p2[None]) ** 2) / 4 + .5j * (P[:, None] + p2[None]) * (Q[:, None] - q2[None]))
    same = [br(q[:, i], p[:, i], q[:, i], p[:, i]) for i in (0, 1)]                      # world-particles i of two worlds, at the same place
    opp = lambda i, Z: br(q[:, i], p[:, i], 2 * Z[0] - q[:, i], 2 * Z[1] - p[:, i]) * np.exp(2j * Z[1] * (Z[0] - q[:, i]))[None]     # opposite about Z
    low = np.vdot(a, (same[0] * same[1]) @ a).real; r = -np.arange(len(x)); k = 2 * np.pi * np.fft.fftfreq(len(x), M.dx)

    def wave(Z):
        g = np.fft.ifft2(np.fft.fft2(f) * np.exp(1j * (k[:, None] * (Z[0][0] if Z[0] else 0) + k[None] * (Z[1][0] if Z[1] else 0)))); h = g
        if Z[0]: h = h[r] * np.exp(2j * Z[0][1] * x)[:, None]
        if Z[1]: h = h[:, r] * np.exp(2j * Z[1][1] * x)[None]
        return np.vdot(g, h).real
    a1, b1 = (.267, .277), (-.264, -.279); print("       question                                            wave function of the worlds | pairs of worlds")
    for name, Z in (("both, about a = (0.267, 0.277) and b = (-0.264, -0.279)", (a1, b1)), ("particle 1 alone, about a", (a1, None)), ("particle 2 alone, about b", (None, b1)),
                    ("particle 1 alone, about (0, 0)", ((0., 0.), None)), ("particle 1 alone, about (2, 0)", ((2., 0.), None))):
        K = (opp(0, Z[0]) if Z[0] else same[0]) * (opp(1, Z[1]) if Z[1] else same[1]); print(f"       {name:55s} {wave(Z):+.4f} | {(np.vdot(a, K @ a) / low).real:+.4f}", flush=True)
    E1, E2, E = wave((a1, None)), wave((None, b1)), wave((a1, b1)); print("       chances of the joint answers about a and b, ++ +- -+ --:", " ".join(f"{(1 + s * E1 + t * E2 + s * t * E) / 4:.3f}" for s in SIGNS for t in SIGNS))


# ---------------------------------------------------------------- figure
def part_F():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from matplotlib.patches import ConnectionPatch, Circle
    from demo_signs_as_parities import style, save_fig, INK, MUTED, YES, NO
    style(); TEAL = "#0b8a6b"
    A, B = np.array([[1.5, 1.3], [-1.3, 1.0]]), np.array([[-1.7, -.9], [1.7, -1.2]]); Z = (A + B) / 2     # (q1, p1), (q2, p2) of worlds A and B
    phi, thA = np.radians(150), np.radians(60); thB = thA + phi + ((A[:, 1] + B[:, 1]) * (B[:, 0] - A[:, 0])).sum() / 2      # OW14
    fig, ax = plt.subplots(1, 2, figsize=(12, 5.4)); fig.subplots_adjust(left=.05, right=.985, top=.91, bottom=.17, wspace=.42)
    for i, a in enumerate(ax):
        a.set(xlim=(-2.5, 2.5), ylim=(-2, 2), xticks=[], yticks=[], zorder=2); a.patch.set_alpha(0); a.set_title(f"phase plane of particle {i + 1}", fontsize=13)
        a.set_xlabel(f"position $q_{i + 1}$ of world-particle {i + 1}"); a.set_ylabel(f"momentum $p_{i + 1}$", loc="bottom", fontsize=9)
        a.plot([A[i, 0], B[i, 0]], [A[i, 1], B[i, 1]], color=MUTED, lw=1.2, ls=":"); a.plot(*Z[i], "o", ms=13, mfc="white", mec=TEAL, mew=2.2, zorder=5)
        for P, c, n, dy, va in ((A, YES, "A", .24, "bottom"), (B, NO, "B", -.24, "top")):
            a.plot(*P[i], "o", ms=15, color=c, zorder=5); a.text(P[i, 0], P[i, 1] + dy, f"world-particle {i + 1}\nof world {n}", ha="center", va=va, fontsize=10, color=INK)
        a.text(Z[i, 0] + (-.18, .18)[i], Z[i, 1] + .12, f"$Z_{i + 1}$", ha=("right", "left")[i], va="bottom", fontsize=13, color=INK)
    for P, c, ls in ((A, YES, "-"), (B, NO, "-"), (Z, TEAL, "--")):
        ax[0].add_artist(ConnectionPatch(P[0], P[1], "data", "data", axesA=ax[0], axesB=ax[1], color=c, lw=2.2, ls=ls, shrinkA=8, shrinkB=8, zorder=1, clip_on=False))
    fig.canvas.draw(); inv, x, (w, h), r = fig.transFigure.inverted(), .51, fig.get_size_inches(), .034

    def y_at(P):
        (x0, y0), (x1, y1) = (inv.transform(ax[i].transData.transform(P[i])) for i in (0, 1)); return y0 + (x - x0) / (x1 - x0) * (y1 - y0)
    for P, th, c, n, s in ((A, thA, YES, "A", 1), (B, thB, NO, "B", -1)):
        y = y_at(P); a = fig.add_axes([x - r, y - r * w / h, 2 * r, 2 * r * w / h]); a.set(xlim=(-1.12, 1.12), ylim=(-1.12, 1.12), aspect="equal", zorder=9); a.axis("off")
        a.add_patch(Circle((0, 0), 1, fc="white", ec=c, lw=2.4)); a.plot([0, .8 * np.cos(th)], [0, .8 * np.sin(th)], color=INK, lw=2.4, solid_capstyle="round"); a.plot(0, 0, "o", color=INK, ms=4)
        fig.text(x, y + s * .075, f"world {n}\none clock", ha="center", va="bottom" if s > 0 else "top", fontsize=11)
    fig.text(x, y_at(Z) + .015, "the centre $Z=(Z_1,Z_2)$", ha="center", va="bottom", fontsize=11)
    fig.text(.5, .04, rf"One pair of worlds, one angle between two clocks, one sign:  $\cos\varphi = {np.cos(phi):.2f}$, so this pair counts for odd parity at $Z$.", ha="center", fontsize=12)
    save_fig(fig, "two_particles_one_pair_of_worlds.png")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--parts", default="ABF")
    for part in ap.parse_args().parts: globals()["part_" + part]()
