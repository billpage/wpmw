#!/usr/bin/env python3
r"""
Husimi's function in the literature and in step 32: checks.  hbar = m = 1 in the numerical parts.

Companion to docs/supplement/husimi_literature.md (HL1 to HL3).

  A  (SymPy) the quadratic part of the exchange is a push by the slope of the clock (HL1); for a Gaussian packet it is
     the traceless diffusion of the Q-function literature (HL2); two flows that differ by a swirl (HL3).
  B  (exact amplitude) free particle, two oscillators, double well: how much of the rate of change of the number of
     worlds is Newton's, the quadratic part of the exchange, and the rest.
  C  (exact amplitude) an inverted well as an amplifier of x + p, and a superposition of two values of it. Worlds follow the push forward in
     time, with nothing fixed in the future; the fraction found on each side.
  D  (Gaussian states) two coupled oscillators: entanglement while Wigner's residual is zero.
  E  (Gaussian state) the parabolic barrier of Garcia de Polavieja (1996), his figure 2, by the push of HL1; his equations
     (7), (8) and (12c) against OW17 and HL1 (SymPy).
  F  figure for part C.

  WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_husimi_literature.py [--parts ABCDEF]      (a minute)
"""
import argparse

import numpy as np


# ---------------------------------------------------------------- A
def part_A():
    import sympy as sp
    print("=== Part A: exact identities (SymPy) ===")
    q, p, a, b = sp.symbols("q p a b", real=True); hb, m, K, c = sp.symbols("hbar m kappa c", positive=True)
    r, th = sp.Function("r")(q, p), sp.Function("theta")(q, p)
    F, Fc = r * sp.exp(sp.I * th), r * sp.exp(-sp.I * th); n = r ** 2
    dF = -sp.I / hb * c / 2 * (-hb ** 2) * sp.diff(F, p, 2)                       # -(i/hbar) (c/2) s^2, s = i hbar d_p
    rate = sp.simplify(Fc * dF + F * (sp.I / hb * c / 2 * (-hb ** 2) * sp.diff(Fc, p, 2)))
    print("  HL1  d_t n + d_p(hbar c n d_p theta) =", sp.simplify(rate + sp.diff(hb * c * n * sp.diff(th, p), p)))
    N = sp.Function("n")(q, p); s2 = hb / (2 * sp.sqrt(m * K))
    print("  HL2  -d_p(hbar c n d_p theta) - c sigma^2 d_q d_p n, with OW17 =",
          sp.simplify(-sp.diff(hb * c * N * (-(s2 / hb) * sp.diff(sp.log(N), q)), p) - c * s2 * sp.diff(N, q, p)))
    chi = sp.Function("chi")(a, b); V2 = sp.symbols("V2", real=True); v = hb ** 2 / (4 * s2)
    G = sp.exp(-s2 * a ** 2 / 2 - v * b ** 2 / 2); L = lambda f: a / m * sp.diff(f, b) - V2 * b * sp.diff(f, a)
    print("  HL2  the same from Liouville's equation for W, smoothed (Fourier side) =",
          sp.simplify((L(chi) * G - L(chi * G)) / (chi * G) + (V2 - K) * s2 * a * b))
    print("  HL3  smoothed Wigner flow minus that of step 32: d_q(kappa sigma^2 d_p n) + d_p(-kappa sigma^2 d_q n) =",
          sp.simplify(sp.diff(K * s2 * sp.diff(N, p), q) + sp.diff(-K * s2 * sp.diff(N, q), p)))


# ---------------------------------------------------------------- B
def part_B(kap=4.):
    print("=== Part B: rate of change of the number of worlds at t = 0.4, kappa = 4; rms over phase space, share of the whole ===")
    x = np.linspace(-12, 12, 1200, endpoint=False); d = x[1] - x[0]; k = 2 * np.pi * np.fft.fftfreq(len(x), d)
    psi = np.exp(-(x + 1.35) ** 2 + 1.2j * x) + np.exp(-(x - 1.2) ** 2 - .8j * x); psi = psi / np.sqrt((abs(psi) ** 2).sum() * d)
    Q, P = np.linspace(-5, 5, 161), np.linspace(-8, 8, 257); w = np.sqrt(kap); dP = P[1] - P[0]; dQ = Q[1] - Q[0]
    g = (w / np.pi) ** .25 * np.exp(-w * (x - Q[:, None]) ** 2 / 2); E = np.exp(-1j * np.outer(x, P)); ph = np.exp(1j * np.outer(Q, P))
    amp = lambda f, wt=1.: (g * wt * f) @ E * ph * d
    s = x - Q[:, None]
    cases = {"free": (0 * x, 0 * Q, 0 * Q, 0 * Q), "oscillator, V'' = 1": (x ** 2 / 2, Q ** 2 / 2, Q, 0 * Q + 1),
             "oscillator, V'' = 4": (2 * x ** 2, 2 * Q ** 2, 4 * Q, 0 * Q + 4),
             "double well": (x ** 4 / 4 * .8 - 1.6 * x ** 2, .2 * Q ** 4 - 1.6 * Q ** 2, .8 * Q ** 3 - 3.2 * Q, 2.4 * Q ** 2 - 3.2)}
    for name, (V, Vq, V1, V2) in cases.items():
        f = psi.astype(complex); dt = .4 / 800
        for _ in range(800):
            f = f * np.exp(-.5j * V * dt); f = np.fft.ifft(np.exp(-.5j * k ** 2 * dt) * np.fft.fft(f)); f = f * np.exp(-.5j * V * dt)
        F = amp(f); Hf = np.fft.ifft(.5 * k ** 2 * np.fft.fft(f)) + V * f
        S = lambda W: 2 * (np.conj(F) * -1j * amp(f, W)).real                       # d_t n from a function W(q, s) in the exchange
        whole = 2 * (np.conj(F) * -1j * amp(Hf)).real
        Fq = amp(np.fft.ifft(1j * k * np.fft.fft(f))); Fp = amp(f, -1j * s)
        nq, np_ = 2 * (np.conj(F) * Fq).real, 2 * (np.conj(F) * Fp).real
        newton = -P * nq + V1[:, None] * np_
        even2 = S(.5 * (V2[:, None] - kap) * s ** 2)
        R = V - Vq[:, None] - V1[:, None] * s - .5 * kap * s ** 2; Rm = np.interp(2 * Q[:, None] - x, x, V) - Vq[:, None] + V1[:, None] * s - .5 * kap * s ** 2
        odd = S((R - Rm) / 2); more = S((R + Rm) / 2 - .5 * (V2[:, None] - kap) * s ** 2)
        diff = (V2[:, None] - kap) / (2 * w) * 2 * (np.conj(Fq) * Fp + np.conj(F) * amp(np.fft.ifft(1j * k * np.fft.fft(f)), -1j * s)).real
        rms = lambda a: np.sqrt((a ** 2).mean()); T = rms(whole)
        print(f"  {name:20s} Newton {rms(newton) / T:.3f} | exchange: s^2 {rms(even2) / T:.3f}, higher even {rms(more) / T:.3f}, odd {rms(odd) / T:.3f}"
              f" | sum - whole {rms(newton + even2 + more + odd - whole) / T:.0e} | s^2 part - diffusion {rms(even2 - diff) / T:.0e}")


# ---------------------------------------------------------------- C
class Amplifier:
    """sum of Gaussians exp(-A x^2 + B x + C) in V = -k x^2/2, and its amplitude for a packet of stiffness kappa"""
    def __init__(self, values, weights, var, k=1., kap=4.):
        # each part has x + p = u with variance var, centred at x = p = u/2; x + p grows like e^t for k = 1
        self.k, self.w = k, np.sqrt(kap); self.kap = kap; c = np.array(values) / 2; A = var + .5j
        self.y = np.concatenate([[A], 2 * A * c + 1j * c, -A * c * c - 1j * c * c + .5 * np.log(weights)]).astype(complex)

    def rhs(self, y):
        n = (len(y) - 1) // 2; A, B = y[0], y[1:n + 1]
        return np.concatenate([[-1j * (2 * A * A + self.k / 2)], -2j * A * B, .5j * B * B - 1j * A])

    def step(self, dt):
        f, y = self.rhs, self.y; a = f(y); b = f(y + dt / 2 * a); c = f(y + dt / 2 * b); d = f(y + dt * c)
        self.y = y + dt / 6 * (a + 2 * b + 2 * c + d)

    def log_slope(self, q, p):
        """n (not normalised) and d theta/dp at (q, p)"""
        n = (len(self.y) - 1) // 2; A, B, C = self.y[0], self.y[1:n + 1, None], self.y[n + 1:, None]
        a = A + self.w / 2; b = B + self.w * q - 1j * p                           # exponent -a x^2 + b x + const, with e^{ipq}
        e = b * b / (4 * a) + C - self.w * q * q / 2 + 1j * p * q; m = e.real.max(0); e = np.exp(e - m)
        F = e.sum(0); D = (e * (1j * q - 1j * b / (2 * a))).sum(0)
        return abs(F) ** 2 * np.exp(2 * m), (D / F).imag

    def density(self, x):
        n = (len(self.y) - 1) // 2; A, B, C = self.y[0], self.y[1:n + 1, None], self.y[n + 1:, None]
        r = abs(np.exp(-A * x * x + B * x + C).sum(0)) ** 2; return r / (r.sum() * (x[1] - x[0]))


def run_amplifier(N=20000, T=4., steps=4000, seed=1, push=True, keep=0):
    S = Amplifier((-2., 2.), (.3, .7), .06); rng = np.random.default_rng(seed)
    q = rng.uniform(-9, 9, 60 * N); p = rng.uniform(-9, 9, 60 * N); n, _ = S.log_slope(q, p)
    ok = rng.random(len(q)) < n / n.max(); q, p = q[ok][:N], p[ok][:N]; q0, p0 = q.copy(), p.copy(); path = [q[:keep].copy()]; dt = T / steps
    v = lambda q, p: S.k * q + (push * (-S.k - S.kap) * S.log_slope(q, p)[1])
    for i in range(steps):                                                       # midpoint rule
        qm, pm = q + dt / 2 * p, p + dt / 2 * v(q, p); S.step(dt / 2); q, p = q + dt * pm, p + dt * v(qm, pm); S.step(dt / 2)
        if keep and (i + 1) % 20 == 0:
            path.append(q[:keep].copy())
    return S, q0, p0, q, p, np.array(path)


def part_C():
    from math import erf
    print("=== Part C: an amplifier, V = -x^2/2; x + p = -2 or +2 with weights 0.3 and 0.7; worlds move forward only ===")
    X = np.linspace(-400, 400, 160001); d = X[1] - X[0]; E = np.linspace(-120, 120, 49)
    for push in (True, False):
        S, q0, p0, q, p, _ = run_amplifier(push=push); r = S.density(X); sig = np.sqrt(1 / (2 * S.w))
        h = np.histogram(q, E)[0] / len(q); ex = np.diff(np.interp(E, X, np.cumsum(r) * d))
        print(f"  {'Newton and push' if push else 'Newton alone   '}: {len(q)} worlds; found on the right at the start {np.mean(q0 > 0):.3f}, at t = 4 {np.mean(q > 0):.3f}"
              f" (exact {r[X > 0].sum() * d:.3f}, sampling {np.sqrt(.21 / len(q)):.3f});")
        print(f"      count - rho at t = 4: {abs(h - ex).sum():.3f} (sampling {np.sqrt(2 / np.pi * ex / len(q)).sum():.3f});"
              f" sign of x + p at the start differs from the result for {np.mean((q0 + p0) * q < 0):.3f}")


# ---------------------------------------------------------------- D
def part_D():
    from scipy.linalg import expm
    print("=== Part D: two oscillators V = (x1^2 + x2^2)/2 + 0.6 x1 x2, product ground state at the start ===")
    K = np.array([[1., .6], [.6, 1.]]); A = np.block([[np.zeros((2, 2)), np.eye(2)], [-K, np.zeros((2, 2))]])
    out = []
    for t in (0, 1, 2, 3):
        U = expm(A * t); C = U @ U.T / 2; i = np.ix_([0, 2], [0, 2]); out.append(f"t = {t}: {1 / (2 * np.sqrt(np.linalg.det(C[i]))):.4f}")
    print("  purity of one particle  " + ", ".join(out) + "  (W moves by Newton throughout)")


# ---------------------------------------------------------------- E
def part_E():
    import sympy as sp
    print("=== Part E: Garcia de Polavieja 1996 ===")
    hb, m, K = sp.symbols("hbar m kappa", positive=True); q, p, V2, Sp = sp.symbols("q p V2 S_p", real=True); R = sp.Function("R", positive=True)(q, p)
    lam = sp.sqrt(m * K); s2 = hb / (2 * lam); n = R ** 2
    print("  (7) - OW17:", sp.simplify((p + lam * hb * sp.diff(R, p) / R) - (p + hb ** 2 / (4 * s2) * sp.diff(sp.log(n), p))),
          "| (8) - OW17:", sp.simplify((-hb / lam * sp.diff(R, q) / R) + s2 * sp.diff(sp.log(n), q)),
          "| r = 2 term of (12b) + (12c) - HL1:", sp.simplify(V2 * Sp - lam ** 2 / m * Sp - (V2 - K) * Sp))
    S = Amplifier((0.,), (1.,), .5, kap=1.); S.y = np.array([.5, 0, 0], complex)       # exp(-x^2/2), hbar = m = omega = lambda = 1
    z = np.array([[.1, .1], [.01, .01], [1., 1.]]); c = z.copy(); N = 5000; dt = 5 / N; out = {}
    v = lambda z: np.stack([z[:, 1], z[:, 0] - 2 * S.log_slope(z[:, 0], z[:, 1])[1]], 1)
    for i in range(N + 1):
        if i % (N // 5) == 0:
            out[i // (N // 5)] = np.log(z[:, 0])
        h = z + dt / 2 * v(z); S.step(dt / 2); z = z + dt * v(h); S.step(dt / 2)
    print("  parabolic barrier, start (0.1, 0.1): ln q at t = 0 ... 5, Newton " + " ".join(f"{np.log(.1) + t:+.2f}" for t in range(6)))
    print("                                                    with the push " + " ".join(f"{out[t][0]:+.2f}" for t in range(6)))
    print(f"  the same from (0.01, 0.01): at t = 0 {out[0][1]:+.2f}, at t = 5 {out[5][1]:+.2f}; growth rate at the end {out[5][0] - out[4][0]:.3f}")


# ---------------------------------------------------------------- F
def part_F():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from wpmwlib.wpmw_utils import docs_path, output_path
    print("=== Part F: figure ===")
    S, q0, p0, q, p, path = run_amplifier(N=20000, keep=60); t = np.linspace(0, 4, len(path)); G = np.exp(t) / 2
    BL, OR, INK, MUT = "#257de0", "#f47230", "#1f1f1e", "#6b6a66"
    plt.rcParams.update({"font.size": 11, "axes.edgecolor": "#b9b8b2", "axes.labelcolor": INK, "xtick.color": MUT, "ytick.color": MUT})
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 4.8), gridspec_kw=dict(width_ratios=[1.5, 1], wspace=.08), sharey=True)
    for j in range(path.shape[1]):
        a.plot(t, path[:, j] / G, color=BL if path[-1, j] > 0 else OR, lw=1, alpha=.75)
    a.axhline(2, color=MUT, lw=.8, ls=":"); a.axhline(-2, color=MUT, lw=.8, ls=":")
    a.set(xlabel="time", ylabel=r"place of the world / gain, $2q\,e^{-t}$", ylim=(-5, 5), xlim=(0, 4))
    a.set_title("(a) 60 worlds, followed forward in time", loc="left", fontsize=11, color=INK)
    E = np.linspace(-5, 5, 61); m = (E[1:] + E[:-1]) / 2; h0 = np.histogram(q0 * 2, E)[0] / len(q0) / (E[1] - E[0]); h = np.histogram(q / G[-1], E)[0] / len(q) / (E[1] - E[0])
    X = np.linspace(-5, 5, 801); r = S.density(np.linspace(-400, 400, 160001)); r = np.interp(X * G[-1], np.linspace(-400, 400, 160001), r) * G[-1]
    b.barh(m, h, .14, color=BL, alpha=.35, label="counted at $t = 4$"); b.plot(r, X, color=BL, lw=2, label=r"$\rho$ at $t = 4$"); b.plot(h0, m, color=OR, lw=2, label="counted at $t = 0$")
    b.set_xticks([]); b.set_xlabel("density of worlds"); b.legend(frameon=False, loc="lower right"); b.set_title("(b) counts, before and after", loc="left", fontsize=11, color=INK)
    for A in (a, b):
        A.spines[["top", "right"]].set_visible(False)
    fig.subplots_adjust(left=.07, right=.985, top=.92, bottom=.12); name = "husimi_amplifier.png"
    fig.savefig(output_path(name), dpi=150)
    if docs_path(name):
        fig.savefig(docs_path(name), dpi=150)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--parts", default="ABCDEF")
    for P in ap.parse_args().parts:
        globals()["part_" + P]()
