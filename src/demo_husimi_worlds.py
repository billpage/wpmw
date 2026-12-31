#!/usr/bin/env python3
r"""
Step 33, Husimi worlds: free motion and oscillators, checks.  hbar = m = 1 in the numerical parts.

Companion to docs/analysis/husimi_worlds.md (HW2 to HW8).

  A  (SymPy) a Husimi ensemble stays one (HW2); inter-world force and clock for a quadratic potential, also for two
     coordinates (HW3); the effective pressure (HW4); the frequency in a ground state (HW5); the far field (HW7).
  B  (self-consistent) free flight of two pulses: 20000 worlds with clocks of their own, nothing else stored; fringes in the
     distribution of worlds.
  C  (force from the exact amplitude) the same flight for long times, kappa = 4 and kappa = 0: distribution of worlds against
     |psi|^2, clocks.
  D  (as C) does the result of one world converge? q/t in free flight, against Newton's motion in the logarithm of time (HW7); q e^{-t} in an
     inverted well.
  E  (as C) worlds of a ground state for four stiffnesses of the partner (HW5).
  F  (as C) two entangled particles without forces between them: what is done to 2 changes the trajectories of 1, not their distribution (HW8).
  G  figure.

  WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_husimi_worlds.py [--parts ABCDEFG]      (about four minutes)
"""
import argparse

import numpy as np


# ---------------------------------------------------------------- A
def part_A():
    import sympy as sp
    print("=== Part A: exact identities (SymPy) ===")
    q, p, t = sp.symbols("q p t", real=True); hb, m, K, w = sp.symbols("hbar m kappa omega", positive=True)
    s2 = hb / (2 * sp.sqrt(m * K)); Om = sp.sqrt(K / m); F = sp.Function("F")(q, p); v = sp.symbols("v2:6", real=True)

    def sh(f, n=1):
        for _ in range(n):
            f = sp.I * hb * sp.diff(f, p)
        return f
    V = sum(v[i] * q ** (i + 2) for i in range(4))

    def L(f):                                                                      # OW4 as d_t Phi = L Phi
        R = sum(sp.diff(V, q, n) / sp.factorial(n) * sh(f, n) for n in range(2, 6)) - K / 2 * sh(f, 2)
        return -p / m * sp.diff(f, q) + sp.diff(V, q) * sp.diff(f, p) + sp.I / hb * ((p ** 2 / (2 * m) - V) * f - R)
    D = lambda f: sp.diff(f, q) - sp.I * p / hb * f - sp.I * hb / (2 * s2) * sp.diff(f, p)
    print("  HW2  L D - D L + i Omega D, for V of degree 5 =", sp.simplify(sp.expand(L(D(F)) - D(L(F)) + sp.I * Om * D(F))))

    a, b = sp.symbols("p1 p2", real=True); r, th = sp.Function("r")(a, b), sp.Function("theta")(a, b); P = (a, b)
    c = sp.Matrix(2, 2, sp.symbols("c11 c12 c12 c22", real=True)); Ph = r * sp.exp(sp.I * th)
    rate = sp.simplify(sum(-sp.I / hb * c[i, j] / 2 * (-hb ** 2) * sp.diff(Ph, P[i], P[j]) for i in range(2) for j in range(2)) / Ph)
    con = rate.subs(sp.I, -sp.I); re, im = sp.expand((rate + con) / 2), sp.expand((rate - con) / (2 * sp.I))
    force = [hb * sum(c[i, j] * sp.diff(th, P[j]) for j in range(2)) for i in range(2)]
    print("  HW3  two coordinates: d_t n + div(n force) =",
          sp.simplify(2 * r ** 2 * re + sum(sp.diff(r ** 2 * force[i], P[i]) for i in range(2))))
    law = hb / 2 * sum(c[i, j] * (sp.diff(th, P[i]) * sp.diff(th, P[j]) + sp.diff(r, P[i], P[j]) / r) for i in range(2) for j in range(2))
    print("  HW3  two coordinates: clock along the path - L/hbar - (hbar/2) c (theta' theta' + r''/r) =",
          sp.simplify(im + sum(force[i] * sp.diff(th, P[i]) for i in range(2)) - law))
    U, tf = sp.Function("V")(q), sp.Function("theta")(q, p, t); al, be = hb * sp.diff(tf, q) - p, hb * sp.diff(tf, p)   # beta = al dq + be dp
    rate = (p ** 2 / (2 * m) - U) / hb - p / m * sp.diff(tf, q) + sp.diff(U, q) * sp.diff(tf, p)                    # d_t theta, clocks at L/hbar
    al_t, be_t = hb * sp.diff(rate, q), hb * sp.diff(rate, p); fl = lambda f: p / m * sp.diff(f, q) - sp.diff(U, q) * sp.diff(f, p)
    print("  sec. 3  hbar dtheta - p dq along Newton's flow, any V, changes by",
          (sp.simplify(al_t + fl(al) - be * sp.diff(U, q, 2)), sp.simplify(be_t + fl(be) + al / m)))
    print("  HW4  effective pressure per density, (V'' - kappa) sigma^2 for V = 0, plus hbar Omega/2 =", sp.simplify(-K * s2 + hb * Om / 2))
    print("  HW5  ground state: omega^2 - (c/m) sigma^2/(<x^2> + sigma^2) - omega Omega =",
          sp.simplify(w ** 2 - (m * w ** 2 - K) / m * s2 / (hb / (2 * m * w) + s2) - w * Om))
    y, u = sp.symbols("y u", real=True); lnA = sp.Function("lnA"); T = sp.symbols("T", positive=True); s = hb ** 2 / (4 * s2)
    Fo = K * s2 * sp.diff(lnA(m * q / T) - (p - m * q / T) ** 2 / (2 * s), q)          # HW4 with the far-field n
    back = {q: y * T / m, p: u + y}
    dy = (sp.diff(m * q / T, q) * p / m + sp.diff(m * q / T, T)).subs(back)
    du = (Fo.doit().subs(back) - dy)
    print("  HW7  T dy/dT - u =", sp.simplify(T * dy - u), "| T du/dT - s^2 (ln A)'(y) =",
          sp.simplify((T * du).subs(T, 1).doit() - s * sp.diff(lnA(y), y)))


# ---------------------------------------------------------------- amplitudes
class Pulses:
    """sum of Gaussians exp(-A x^2 + B x + C) in V = k x^2/2, exact at any time; its amplitude for a partner of stiffness kap"""
    def __init__(self, centres, k=0., kap=4., width=1.):
        c = np.asarray(centres, float); self.y0 = (width + 0j, 2 * width * c + 0j, -width * c * c + 0j); self.k, self.kap, self.w = k, kap, np.sqrt(kap)

    def at(self, t):
        A, B, C = self.y0; k = self.k + 0j; o = np.sqrt(k)                          # x(t) = c x + s p, p(t) = ...
        c, s = (np.cos(o * t), np.sin(o * t) / o) if k != 0 else (1., t)
        D = c + 2j * A * s; ck = c
        return (2 * A * ck + 1j * k * s) / (2 * D), B / D, C + .5j * B * B * s / D - .5 * np.log(D)

    def look(self, t, q, p):
        """log of Phi, d_p Phi / Phi, d_p^2 Phi / Phi at (q, p)"""
        A, B, C = self.at(t); a = A + self.w / 2; b = B[:, None] + self.w * q - 1j * p
        e = b * b / (4 * a) + C[:, None] - self.w * q * q / 2 + 1j * p * q; mx = e.real.max(0); f = np.exp(e - mx)
        d = 1j * q - 1j * b / (2 * a); S = f.sum(0)
        return np.log(S) + mx - .5 * np.log(a), (f * d).sum(0) / S, (f * (d * d - 1 / (2 * a))).sum(0) / S

    def psi(self, t, x):
        A, B, C = self.at(t); return np.exp(-A * x * x + B[:, None] * x + C[:, None]).sum(0)

    def draw(self, N, rng, box=(6., 6.)):
        q, p = rng.uniform(-box[0], box[0], 80 * N), rng.uniform(-box[1], box[1], 80 * N); n = np.exp(2 * self.look(0, q, p)[0].real)
        ok = rng.random(len(q)) < n / n.max(); assert ok.sum() >= N; return q[ok][:N], p[ok][:N]


def rk4(f, t, z, dt):
    a = f(t, z); b = f(t + dt / 2, z + dt / 2 * a); c = f(t + dt / 2, z + dt / 2 * b); d = f(t + dt, z + dt * c)
    return z + dt / 6 * (a + 2 * b + 2 * c + d)


def motion(S):
    """HW3: q' = p, p' = -k q + c theta', clock' = L + (c/2)(theta'^2 + r''/r)"""
    def f(t, z):
        q, p, _ = z; _, d1, d2 = S.look(t, q, p); tp = d1.imag; c = S.k - S.kap
        return np.array([p, -S.k * q + c * tp, p * p / 2 - S.k * q * q / 2 + c / 2 * (2 * tp * tp + d2.real)])
    return f


def times(T, first=.004, ratio=.004):
    """steps `first` at the start, then a fixed fraction of the time"""
    t = [0.]
    while t[-1] < T - 1e-12:
        t.append(min(T, t[-1] + max(first, ratio * t[-1])))
    return np.array(t)


def follow(S, z, marks, keep=0):
    f = motion(S); out, path, t0 = {0.: z.copy()}, [], 0.
    for T in marks:
        ts = times(T); ts = np.concatenate([[t0], ts[ts > t0 + 1e-12]])
        for a, b in zip(ts[:-1], ts[1:]):
            z = rk4(f, a, z, b - a)
            if keep: path.append((b, *z[0][:keep]))
        out[T], t0 = z.copy(), T
    return (out, np.array(path)) if keep else out


def misfit(q, S, t, blur, bins=60):
    """relative rms error of a histogram of q against |psi|^2 convolved with a Gaussian of variance `blur` (0: none); sampling noise"""
    R = np.quantile(abs(q), .999); x = np.linspace(-1.6 * R, 1.6 * R, 6401); d = x[1] - x[0]; r = abs(S.psi(t, x)) ** 2; r /= r.sum() * d
    if blur:
        k = 2 * np.pi * np.fft.fftfreq(len(x), d); r = np.fft.ifft(np.fft.fft(r) * np.exp(-blur * k * k / 2)).real
    e = np.linspace(-R, R, bins + 1); h = np.histogram(q, e)[0] / len(q) / (e[1] - e[0])
    cum = np.interp(e, x, np.cumsum(r) * d); m = np.diff(cum) / (e[1] - e[0]); rms = lambda a: np.sqrt((a * a).mean())
    return rms(h - m) / rms(m), np.sqrt((m / len(q) / (e[1] - e[0])).mean()) / rms(m)


# ---------------------------------------------------------------- B
def part_B():
    print("=== Part B: self-consistent simulation of free flight, kappa = 4; 20000 worlds, nothing else stored ===")
    import opposite_worlds_minimal as M
    M.x = -16 + M.dx * np.arange(256); zero = lambda x: 0 * x; M.V, M.dV, M.psi0 = zero, zero, lambda x: np.exp(-(x - 1.5) ** 2) + np.exp(-(x + 1.5) ** 2)
    M.R = (-.5 * M.KAPPA * M.s ** 2)[None, :] * np.ones((256, 1)); S = Pulses((-1.5, 1.5)); z = M.start(20000, np.random.default_rng(1))
    for i in range(1, 151):
        z = M.step(*z)
        if i % 50 == 0:
            t = i * M.DT; a, b = M.company(*z), S.psi(t, M.x); o = abs(np.vdot(b, a)) ** 2 / np.vdot(a, a).real / np.vdot(b, b).real
            c, n = misfit(z[0], S, t, .25, 30); print(f"  t = {t:.0f}: overlap with the exact state {o:.4f}; relative rms error against the smoothed |psi|^2 {c:.3f} (sampling noise {n:.3f})")


# ---------------------------------------------------------------- C, D
def long_flight(N=20000, seed=1, keep=0):
    S = Pulses((-2., 2.)); q, p = S.draw(N, np.random.default_rng(seed)); z = np.array([q, p, S.look(0, q, p)[0].imag])
    return S, q, p, follow(S, z, (1., 5., 20., 100., 500.), keep=keep)


def part_C(run):
    print("=== Part C: free flight of two pulses at -2 and 2; 20000 worlds; relative rms error of the distribution of worlds ===")
    S, q0, p0, (out, _) = run
    for t in (0., 1., 5., 20., 100., 500.):
        z = out[t]; a, n = misfit(z[0], S, t, 0); b, _ = misfit(z[0], S, t, .25); c, _ = misfit(q0 + p0 * t, S, t, 0)
        err = np.angle(np.exp(1j * (z[2] - S.w * t / 2 - S.look(t, z[0], z[1])[0].imag)))   # the partner alone turns every clock by Omega t/2
        print(f"  t = {t:5.0f}: kappa = 4: against |psi|^2 {a:.3f}, against the smoothed {b:.3f} (sampling noise {n:.3f}); clock error {np.median(abs(err)):.0e} (median)"
              f" | kappa = 0: against |psi|^2 {c:.3f}")


def part_D(run):
    print("=== Part D: does the result of one world converge? ===")
    S, _, _, (out, _) = run; Y = {t: out[t][0] / t for t in out if t}; U = {t: out[t][1] - Y[t] for t in Y}; fr = lambda y: np.floor((y - np.pi / 4) / (np.pi / 2))
    for a, b in ((5., 20.), (20., 100.), (100., 500.)):
        print(f"  free, kappa = 4: from t = {a:.0f} to {b:.0f}: rms change of q/t {np.sqrt(((Y[b] - Y[a]) ** 2).mean()):.3f}; worlds in another fringe {(fr(Y[b]) != fr(Y[a])).mean():.4f}")
    print(f"  far field at t = 500: variance of u = p - q/t {U[500.].var():.3f} (HW7: 1), correlation of u and q/t {np.corrcoef(U[500.], Y[500.])[0, 1]:+.3f}")
    y, u = Y[20.].copy(), U[20.].copy(); h = 2e-4; tau = np.log(500 / 20); K = int(np.ceil(tau / h)); h = tau / K
    f = lambda t, z: np.array([z[1], -z[0] - 4 * np.tan(2 * z[0])]); z = np.array([y, u])            # A = e^{-y^2/2} cos^2 2y, s = 1
    for _ in range(K):
        z = rk4(f, 0, z, h)
    d = abs(z[0] - Y[500.]); print(f"  Newton in ln t from t = 20 to 500 against the full motion: median difference of q/t {np.median(d):.3f}, within 0.1 for {(d < .1).mean():.2f} of the worlds")
    S = Pulses((-2., 2.), k=-1.); q, p = S.draw(20000, np.random.default_rng(2)); o = follow(S, np.array([q, p, 0 * q]), (2., 4., 6., 8.)); s = lambda t: o[t][0] * np.exp(-t)
    print("  inverted well, V'' = -1: rms change of q e^{-t}: " + ", ".join(f"t = {a:.0f} to {a + 2:.0f}: {np.sqrt(((s(a + 2) - s(a)) ** 2).mean()):.3f}" for a in (2., 4., 6.)))


# ---------------------------------------------------------------- E
def part_E():
    print("=== Part E: worlds of the ground state of an oscillator, omega = 1 ===")
    for kap in (.25, 1., 4., 16.):
        S = Pulses((0.,), k=1., kap=kap, width=.5); f = motion(S); z = np.array([[1.], [0.], [0.]]); t, dt, T = 0., .002, None
        while T is None:                                                              # time to turn once round
            new = rk4(f, t, z, dt)
            if z[1, 0] > 0 >= new[1, 0] and t > .1: T = t + dt * z[1, 0] / (z[1, 0] - new[1, 0])
            z, t = new, t + dt
        print(f"  kappa = {kap:5.2f}: frequency {2 * np.pi / T:.4f}, sqrt(omega Omega) = {kap ** .25:.4f}")


# ---------------------------------------------------------------- F
class Pair:
    """phi_L(x1) phi_R(x2) + phi_R(x1) phi_L(x2), no force between the particles; stiffness k2 of the potential on particle 2"""
    def __init__(self, d, k2):
        self.f = [[Pulses((c,)), Pulses((-c,), k=k2)] for c in (-d, d)]; self.k2 = k2; self.kap = 4.

    def look(self, t, z):
        L = [(a.look(t, z[0], z[1]), b.look(t, z[2], z[3])) for a, b in self.f]
        l = np.array([a[0] + b[0] for a, b in L]); mx = l.real.max(0); e = np.exp(l - mx); S = e.sum(0)
        return np.log(abs(S)) + mx, ((e * [a[1] for a, _ in L]).sum(0) / S).imag, ((e * [b[1] for _, b in L]).sum(0) / S).imag

    def rhs(self, t, z):
        _, t1, t2 = self.look(t, z); return np.array([z[1], -self.kap * t1, z[3], -self.k2 * z[2] + (self.k2 - self.kap) * t2])


def part_F(N=20000, T=1.5, d=1.):
    print("=== Part F: two entangled particles, no force between them, kappa = 4 ===")
    rng = np.random.default_rng(3); S = Pair(d, 0.); z = np.concatenate([rng.uniform(-4, 4, (4, 60 * N))]); n = np.exp(2 * S.look(0, z)[0])
    z0 = z[:, rng.random(z.shape[1]) < n / n.max()][:, :N]; N = z0.shape[1]; end = {}
    w = np.array([[.5, .3, a, 0.] for a in (-1.5, 0., 1.5)]).T
    print("  inter-world force on world-particle 1 at q1 = 0.5, p1 = 0.3, t = 0, when world-particle 2 is at rest at -1.5, 0, 1.5:", " ".join(f"{v:+.3f}" for v in S.rhs(0, w)[1]))
    for name, k2 in (("free", 0.), ("in a well", 4.)):
        S = Pair(d, k2); z = z0.copy(); M = 1500
        for i in range(M):
            z = rk4(S.rhs, i * T / M, z, T / M)
        end[name] = z
    a, b = end["free"][0], end["in a well"][0]; e = np.linspace(-4, 4, 41); h = lambda q: np.histogram(q, e)[0] / N / (e[1] - e[0])
    x = np.linspace(-12, 12, 4801); L, R = Pulses((-d,)).psi(T, x), Pulses((d,)).psi(T, x); ov = np.exp(-2 * d * d)      # <phi_L|phi_R>
    r = abs(L) ** 2 + abs(R) ** 2 + 2 * ov * (L * R.conj()).real; dx = x[1] - x[0]; r /= r.sum() * dx
    k = 2 * np.pi * np.fft.fftfreq(len(x), dx); r = np.fft.ifft(np.fft.fft(r) * np.exp(-.125 * k * k)).real; m = np.diff(np.interp(e, x, np.cumsum(r) * dx)) / (e[1] - e[0])
    rms = lambda v: np.sqrt((v * v).mean()); print(f"  {N} worlds at t = {T}: rms change of q1 when particle 2 is in a well instead of free {rms(a - b):.3f}")
    print(f"  relative rms error of the marginal of world-particle 1: free {rms(h(a) - m) / rms(m):.3f}, in a well {rms(h(b) - m) / rms(m):.3f} (sampling noise {np.sqrt((m / N / (e[1] - e[0])).mean()) / rms(m):.3f})")


# ---------------------------------------------------------------- G
def part_G(run):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from wpmwlib.wpmw_utils import output_path, docs_path
    print("=== Part G: figure ===")
    S, q0, p0, (out, path) = run; blue, orange, ink, mute = "#2a78d6", "#eb6834", "#222222", "#8a8a86"
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.1), constrained_layout=True)
    t = 5.; y = np.linspace(-3.5, 3.5, 1401); r = abs(S.psi(t, y * t)) ** 2; r /= r.sum() * (y[1] - y[0]); e = np.linspace(-3.5, 3.5, 71)
    for a, v, c, name in ((ax[0], out[t][0] / t, blue, "(a) Husimi ensemble ($\\kappa=4$), $t=5$"), (ax[1], (q0 + p0 * t) / t, orange, "(b) Non-interacting worlds ($\\kappa=0$), $t=5$")):
        a.hist(v, e, density=True, color=c, alpha=.55, label="distribution of worlds"); a.plot(y, r, color=ink, lw=1.4, label=r"$|\psi|^2$"); a.set_title(name, fontsize=10.5, loc="left")
        a.set_xlabel("$q/t$"); a.set_ylim(0, .95); a.legend(frameon=False, fontsize=9)
    ax[0].set_ylabel("probability density of $q/t$"); T = path[:, 0]; ok = T > 1
    for j in range(1, 41):
        ax[2].plot(T[ok], path[ok, j] / T[ok], color=blue, lw=.8, alpha=.6)
    for k in range(-2, 2):
        ax[2].axhline(np.pi / 4 + k * np.pi / 2, color=ink, lw=.8, ls=(0, (4, 3)))
    ax[2].set_xscale("log"); ax[2].set_ylim(-3.2, 3.2); ax[2].set_xlabel("$t$"); ax[2].set_ylabel("$q/t$"); ax[2].set_title("(c) Forty trajectories of (a); dashed: zeros of $|\\tilde\\psi|^2$", fontsize=10.5, loc="left")
    for a in ax:
        a.spines[["top", "right"]].set_visible(False); a.tick_params(colors=mute, labelcolor=ink)
    for f in (output_path("husimi_worlds_free_flight.png"), docs_path("husimi_worlds_free_flight.png")):
        if f: fig.savefig(f, dpi=150)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--parts", default="ABCDEFG"); P = ap.parse_args().parts; run = None
    if "A" in P: part_A()
    if "B" in P: part_B()
    if set("CDG") & set(P): run = long_flight(keep=40)
    if "C" in P: part_C(run)
    if "D" in P: part_D(run)
    if "E" in P: part_E()
    if "F" in P: part_F()
    if "G" in P: part_G(run)
