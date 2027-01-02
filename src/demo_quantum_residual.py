#!/usr/bin/env python3
r"""
Step 34, the quantum residual in a Husimi ensemble: checks.

Companion to docs/analysis/quantum_residual.md (QR1 to QR8).

  A  (SymPy) orders of the QLE and of the rule (QR1); the exchange forced by the Husimi condition (QR2), each order repaired by
     the next (QR3); the residual of a pair split four ways (QR4, QR5); force of the cubic term (QR6); the clock exists where M_2[n] = 0 (QR8).
  B  (amplitude on a lattice) a Morse bond with the parameters of H2: parts of the exchange removed, or the odd part rescaled.
  C  (quadrature, exact state) direct shares of the four contributions in the rate of parity, for five stiffnesses.
  D  (lattice, exact state) inter-world force on a world by part, and the force at the displaced place (QR6).
  E  (self-consistent; worlds.c, needs gcc) worlds with clocks of their own: the bond alone, and two nuclei in a trap. About half an hour on
     12 threads.
  F  figures (the second one runs 3000 worlds).

Units: hbar = m = 1 for the relative coordinate u = (q1 - q2)/sqrt 2 of the nuclei, time 1/omega.

  WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_quantum_residual.py [--parts ABCDEF]
"""
import argparse
import time

import numpy as np
from numpy.fft import fft, fftfreq, fftshift, ifft, ifftshift

from wpmwlib.wpmw_utils import docs_path, output_path

# ---------------------------------------------------------------- the bond: H2, hartree atomic units
DE, A_M, R_E, MU = 0.1745, 1.0282, 1.4011, 918.076          # depth, inverse width, equilibrium distance, reduced mass
OM = A_M * np.sqrt(2 * DE / MU)
LEN, FS = 1 / np.sqrt(MU * OM), 0.02418884 / OM             # units of length (bohr) and time (femtoseconds)
D, AL, DISP = DE / OM, A_M * LEN, 2.5                       # depth, inverse width, displacement at the start
U = lambda q: D * (1 - np.exp(-AL * q)) ** 2


def dU(q, r):
    e = np.exp(-AL * q)
    return D * (-2 * (-AL) ** r * e + (-2 * AL) ** r * e * e)


DX, NX, NP = 0.14, 256, 128
X = -7 + DX * np.arange(NX)
SAFE = U(X) < 400                                           # the wall is cut off at 400, far above every energy met here
I = np.arange(NX)[:, None] + np.arange(NP) - NP // 2        # x = q + s on the lattice
OK = (I >= 0) & (I < NX)


def exact(psi0, x=X):
    dx = x[1] - x[0]; k = 2 * np.pi * fftfreq(len(x), dx)
    T = ifft(.5 * k[:, None] ** 2 * fft(np.eye(len(x)), axis=0), axis=0).real
    e, v = np.linalg.eigh(T + np.diag(np.minimum(U(x), 400.)))
    return lambda t: (v * np.exp(-1j * e * t)) @ (v.T @ psi0)


gauss = lambda x, a=0.: np.pi ** -.25 * np.exp(-.5 * (x - a) ** 2)
STATE = exact(gauss(X, DISP))


class Lattice:
    """Phi as f(q, s) on a lattice: the rule OW4 with chosen parts of the exchange"""
    def __init__(L, kap, **weight):
        s = L.s = DX * (np.arange(NP) - NP // 2); q = X[:, None]; cut = lambda z: np.minimum(U(z), 400.); d = lambda r: np.where(SAFE[:, None], dU(q, r), 0)
        rest = lambda s: cut(q + s) - cut(q) - d(1) * s
        L.g = (np.sqrt(kap) / np.pi) ** .25 * np.exp(-.5 * np.sqrt(kap) * s * s)
        ev, od = (rest(s) + rest(-s)) / 2, (rest(s) - rest(-s)) / 2; two = d(2) * s * s / 2
        L.part = {"second order": two - .5 * kap * s * s, "higher even": ev - two, "odd": od}
        L.R = sum(weight.get(k.split()[0], 1.) * v for k, v in L.part.items())
        L.V = cut(q) + d(1) * s; L.newton = d(1); L.p, L.k, L.kap = 2 * np.pi * fftfreq(NP, DX), 2 * np.pi * fftfreq(NX, DX), kap

    toP = staticmethod(lambda f: fft(ifftshift(f, axes=1), axis=1) * DX)
    toS = staticmethod(lambda F: fftshift(ifft(F, axis=1), axes=1) / DX)
    start = lambda L, psi: np.where(OK, psi[np.clip(I, 0, NX - 1)], 0) * L.g

    def run(L, f, t, dt=.01):
        h = np.exp(-.5j * dt * (L.V + L.R)); a, b = np.exp(-1j * dt * L.k[:, None] * L.p), np.exp(.5j * dt * L.p ** 2)
        for _ in range(round(t / dt)):
            f = h * L.toS(ifft(fft(L.toP(h * f), axis=0) * a, axis=0) * b)
        return f

    def compare(L, f, psi):
        """overlap of the system's state with psi, and the weight of the partner in g"""
        P = np.where(OK, psi[np.clip(I, 0, NX - 1)], 0); A = np.zeros(NX, complex)
        np.add.at(A, np.clip(I, 0, NX - 1).ravel(), (np.where(OK, f, 0) * L.g * DX).ravel())
        return (abs((P.conj() * f).sum(0) * DX) ** 2).sum() * DX, (abs(A) ** 2).sum() * DX


def second_minor(L, f):
    """M_2[n] = n^2 + sigma^2 (n n_qq - n_q^2) + varsigma^2 (n n_pp - n_p^2) of Van Herstraeten and Chabaud: 0 for a pure state, >= 0 for a state"""
    s2 = .5 / np.sqrt(L.kap); dq = lambda F, j: ifft((1j * L.k[:, None]) ** j * fft(F, axis=0), axis=0); dp = lambda j: L.toP((-1j * L.s) ** j * f)
    F = L.toP(f); n = abs(F) ** 2; d1 = lambda A: 2 * (F.conj() * A).real; d2 = lambda A, B: 2 * (F.conj() * B).real + 2 * abs(A) ** 2
    Fq, Fp = dq(F, 1), dp(1); return n * n + s2 * (n * d2(Fq, dq(F, 2)) - d1(Fq) ** 2) + .25 / s2 * (n * d2(Fp, dp(2)) - d1(Fp) ** 2)


# ---------------------------------------------------------------- A
def part_A():
    import sympy as sp
    print("=== Part A: exact identities (SymPy) ===")
    q, p, s, x, y, Y, XX = sp.symbols("q p s x y Y X", real=True); hb, m, K = sp.symbols("hbar m kappa", positive=True); N = 7
    S2 = hb / (2 * sp.sqrt(m * K)); v = sp.symbols("v0:%d" % N, real=True); V = lambda z: sum(v[i] * z ** i for i in range(N)); dV = lambda r, z: sp.diff(V(x), x, r).subs(x, z); fac = sp.factorial
    sh = lambda f, n: f if n == 0 else sh(sp.I * hb * sp.diff(f, p), n - 1)
    # QR1
    e = sp.exp(p); w = [sp.simplify((-sp.I / hb * ((1 - (-1) ** r) * (sp.I * hb / 2) ** r / fac(r))).expand()) for r in range(6)]      # d_t W = -(i/hbar)[V(X+y)-V(X-y)] W, y = i hbar/2 d_P
    f = [sp.simplify((-sp.I / hb * sh(e, r) / e / fac(r)).expand()) for r in range(6)]
    print("  QR1  coefficient of V^(r) d^r, r = 0..5, in the QLE:", w); print("  QR1  the same in the rule for Phi:          ", f)
    # QR2
    psi, g, UU = sp.Function("psi"), sp.Function("g"), sp.Function("U"); c = hb ** 2 / (2 * m)
    f = psi(q + s) * g(s); F = UU(q + s) - c * sp.diff(g(s), s, 2) / g(s); z = sp.Symbol("z")
    lhs = -2 * c * sp.diff(f, q, s) + c * sp.diff(f, s, 2) + F * f; rhs = (-c * sp.diff(psi(z), z, 2) + UU(z) * psi(z)).subs(z, q + s).doit() * g(s)
    print("  QR2  any packet g: rule applied to psi(q+s) g(s), minus (H psi)(q+s) g(s) =", sp.simplify((lhs - rhs).doit()))
    ga = sp.exp(-s * s / (4 * S2)); print("  QR2  Gaussian packet: hbar^2 g''/(2 m g) =", sp.factor(sp.simplify(c * sp.diff(ga, s, 2) / ga)))
    # QR3
    Ph = sp.Function("Phi")(q, p); DD = lambda f: sp.diff(f, q) - sp.I * p / hb * f - sp.I * hb / (2 * S2) * sp.diff(f, p); T = lambda r, f: dV(r, q) / fac(r) * sh(f, r)
    ok = [sp.simplify(sp.expand(DD(T(r, Ph)) - T(r, DD(Ph)) - dV(r + 1, q) / fac(r) * sh(Ph, r) + (dV(r, q) / fac(r - 1) * sh(Ph, r - 1) if r else 0))) for r in range(N)]
    print("  QR3  [D, V^(r) s^r/r!] - V^(r+1) s^r/r! + V^(r) s^(r-1)/(r-1)!, r = 0..%d:" % (N - 1), ok)
    # QR4, QR5
    a, b = XX + Y, XX - Y; DV = lambda z: V(XX + z) - V(XX - z) - 2 * dV(1, XX) * z
    def parts():
        yield "clocks", V(a) - V(b) - 2 * dV(1, XX) * Y
        yield "Newton", (dV(1, a) + dV(1, b) - 2 * dV(1, XX)) * s
        yield "second order", (dV(2, a) - dV(2, b)) * s ** 2 / 2
        yield "higher even", sum((dV(r, a) - dV(r, b)) * s ** r / fac(r) for r in range(4, N, 2))
        yield "odd", sum((dV(r, a) + dV(r, b)) * s ** r / fac(r) for r in range(3, N, 2))
    print("  QR4  clocks + Newton + even + odd - Delta V(Y + s) =", sp.expand(sum(t for _, t in parts()) - DV(Y + s)))
    sg = sp.Symbol("sigma", positive=True); mom = lambda n: 0 if n % 2 else sp.factorial2(n - 1) * sg ** n if n else 1
    d2, d4 = dV(2, XX + y) - dV(2, XX - y), dV(4, XX + y) - dV(4, XX - y); lead = {"clocks": sg ** 2 * d2 / 2, "Newton": -sg ** 2 * d2, "second order": sg ** 2 * d2 / 2, "higher even": 0, "odd": -sg ** 4 * d4 / 2}
    for name, t in parts():
        av = sum(co * mom(mo[0]) for mo, co in sp.Poly(sp.expand(t.subs(Y, y - s)), s).terms()); rest = sp.expand(av - (DV(y) if name == "clocks" else 0) - lead[name])
        cub = sp.factor(av.subs({v[i]: 0 for i in range(N) if i != 3}))
        print(f"  QR5  mean over g^2, {name:12s}: V = v3 x^3 gives {cub}; remainder after the leading term is of order sigma^{min((mo[0] for mo, co in sp.Poly(rest, sg).terms()), default=0) if rest != 0 else 'infinity (none)'}")
    # QR6
    r, th, V3 = sp.Function("r")(p), sp.Function("theta")(p), sp.Symbol("V3", real=True); P3 = sp.expand(sp.simplify(-sp.I / hb * V3 / 6 * sh(r * sp.exp(sp.I * th), 3) / (r * sp.exp(sp.I * th))))
    re = (P3 + P3.subs(sp.I, -sp.I)) / 2; sb = -hb * sp.diff(th, p); f3 = -V3 / 2 * (sb ** 2 + hb ** 2 * (sp.diff(r, p) / r) ** 2 / 3 - sp.Rational(2, 3) * hb ** 2 * sp.diff(r, p, 2) / r)
    n = sp.Function("n")(q, p); ln = sp.log(n); S, W2 = sp.symbols("sigma2 hbar2"); tq, tp = p + W2 / (4 * S) * sp.diff(ln, p), -S * sp.diff(ln, q)          # hbar times the gradient of the clock, OW17
    M2 = n ** 2 + S * (n * sp.diff(n, q, 2) - sp.diff(n, q) ** 2) + W2 / (4 * S) * (n * sp.diff(n, p, 2) - sp.diff(n, p) ** 2)
    print("  QR8  n^2 [d_p(hbar theta_q) - d_q(hbar theta_p)] - M_2[n] =", sp.simplify(n ** 2 * (sp.diff(tq, p) - sp.diff(tp, q)) - M2))
    print("  QR6  cubic term: d_t n + d_p(n f3) =", sp.simplify(2 * r ** 2 * re + sp.diff(r ** 2 * f3, p)))


# ---------------------------------------------------------------- B
def part_B():
    print("=== Part B: Morse bond, H2; parts of the exchange removed or rescaled (lattice) ===")
    print(f"  omega = {OM:.5f} hartree = {OM * 219474.63:.0f} cm^-1, period {2 * np.pi * FS:.2f} fs, unit of length {LEN:.4f} bohr, D = {D:.3f}, a = {AL:.4f}, {int(np.sqrt(2 * MU * DE) / A_M + .5)} bound states")
    ts = (np.pi, 2 * np.pi, 4 * np.pi); psi0 = gauss(X, DISP)
    print("  overlap with the exact state / weight of the partner in its packet, after 1/2, 1 and 2 periods")
    for kap in (.25, 1., 4., 16.):
        for name, w in (("all", {}), ("no odd", dict(odd=0)), ("no exchange", dict(odd=0, second=0, higher=0))):
            L = Lattice(kap, **w); f, t, out = L.start(psi0).astype(complex), 0, []
            for T in ts: f = L.run(f, T - t); t = T; out.append("%.4f/%.4f" % L.compare(f, STATE(round(T, 2))))
            print(f"    kappa = {kap:5g}  {name:12s}", "  ".join(out), flush=True)
    print("  odd part multiplied by a factor, kappa = 1, one period:", end=" ")
    for lam in (0, .5, .9, 1, 1.1, 1.5):
        L = Lattice(1., odd=lam); print(f"{lam}: %.4f/%.4f" % L.compare(L.run(L.start(psi0).astype(complex), 2 * np.pi), STATE(6.28)), end="; ", flush=True)
    print("\n  is the density of worlds still a Husimi function? M_2[n] is 0 for a pure state and never negative for any state (QR8); kappa = 1")
    for name, w in (("all", {}), ("no odd", dict(odd=0)), ("no exchange", dict(odd=0, second=0, higher=0))):
        L = Lattice(1., **w); f, out = L.start(psi0).astype(complex), []
        for T, step in ((.125, .125), (.25, .125), (.5, .25)):
            f = L.run(f, 2 * np.pi * step); m2, n = second_minor(L, f), abs(L.toP(f)) ** 2
            out.append(f"{T:g} periods: smallest M_2 {m2.min():+.3f}, {100 * n[m2 < -.01].sum() / n.sum():.0f} % of the worlds where M_2 < -0.01")
        print(f"    {name:12s} " + "; ".join(out), flush=True)


# ---------------------------------------------------------------- C
def shares(t, kaps):
    i, P, J = np.arange(20, 90)[:, None], np.linspace(-4, 4, 41), np.arange(-64, 65); y = J * DX; psi = STATE(t); get = lambda k: np.where((k >= 0) & (k < NX), psi[np.clip(k, 0, NX - 1)], 0)
    A, x0 = get(i + J).conj() * get(i - J), X[i]; cap = lambda z: np.clip(z, -1e6, 1e6); E = np.exp(2j * np.outer(y, P)); rate = lambda w: ((1j * A * w) @ E * DX).real; rms = lambda a: np.sqrt((a * a).mean())
    tot = rate(cap(U(x0 + y) - U(x0 - y) - 2 * dU(x0, 1) * y)); out = []
    for kap in kaps:
        h, w = np.polynomial.hermite_e.hermegauss(40); w = w / w.sum(); h = h * np.sqrt(.5 / np.sqrt(kap)); mean = lambda fn: sum(c * cap(fn(s)) for c, s in zip(w, h))
        rest = lambda q, s: U(q + s) - U(q) - dU(q, 1) * s; a, b = lambda s: x0 + y - s, lambda s: x0 - y + s
        r = [rate(mean(fn)) for fn in (lambda s: U(a(s)) - U(b(s)) - 2 * dU(x0, 1) * (y - s), lambda s: (dU(a(s), 1) + dU(b(s), 1) - 2 * dU(x0, 1)) * s,
                                       lambda s: (rest(a(s), s) + rest(a(s), -s) - rest(b(s), s) - rest(b(s), -s)) / 2, lambda s: (rest(a(s), s) - rest(a(s), -s) + rest(b(s), s) - rest(b(s), -s)) / 2)]
        out.append([rms(z) / rms(tot) for z in r] + [rms(sum(r) - tot) / rms(tot)])
    return np.array(out)


def part_C():
    print("=== Part C: direct shares in the rate of parity along Newton's path; rms over the phase plane, relative to the whole ===")
    for t in (5., 27.36):
        for kap, r in zip((.25, 1., 4., 16., 64.), shares(t, (.25, 1., 4., 16., 64.))):
            print(f"  t = {t:5.2f}  kappa = {kap:5g}: clocks {r[0]:.3f}  Newton {r[1]:.3f}  even {r[2]:.3f}  odd {r[3]:.3f}   (sum minus whole {r[4]:.0e})", flush=True)


# ---------------------------------------------------------------- D
def part_D():
    print("=== Part D: force on a world, rms over the worlds ===")
    for kap in (1., 4.):
        L = Lattice(kap); p = fftshift(L.p); q = X[:, None]
        for t in (1.57, 5., 27.36):
            f = L.start(STATE(t)); F = fftshift(L.toP(f), axes=1); n = abs(F) ** 2; w = np.where((n > 1e-4 * n.max()) & SAFE[:, None], n, 0); w = w / w.sum(); rms = lambda a: np.sqrt((w * a * a).sum())
            def force(R):
                dn = 2 * (F.conj() * (-1j) * fftshift(L.toP(f * R), axes=1)).real; return -(np.cumsum(dn, axis=1) - dn / 2) * (p[1] - p[0]) / np.maximum(n, 1e-12)
            parts = {k: force(R) for k, R in L.part.items()}; tot = sum(parts.values()); sb = (F.conj() * fftshift(L.toP(f * L.s), axes=1)).real / np.maximum(n, 1e-12)
            loc = -dU(np.clip(q + sb, -6, 40), 1) + kap * sb + L.newton; one = lambda a: np.sqrt((w * a).sum())
            print(f"  kappa = {kap:g}, t = {t:5.2f}: Newton {rms(L.newton * np.ones_like(n)):.3f}; " + "; ".join(f"{k} {rms(v):.3f}" for k, v in parts.items()) + f"; whole exchange {rms(tot):.3f}; force at the displaced place: error {rms(loc - tot):.3f}, correlation {(w * loc * tot).sum() / rms(loc) / rms(tot):.3f}", flush=True)


# ---------------------------------------------------------------- E
def bond_model(d, kap):
    import study_worlds_benchmarks as W
    return W.Model(d, 2, (D, AL), 1., kap, -5.5, 13., 128)


def purity(M, f):
    """of one nucleus: u = (q1 - q2)/sqrt 2, v = (q1 + q2)/sqrt 2"""
    from scipy.ndimage import map_coordinates
    Q = np.linspace(-6, 6, 97); a, b = Q[:, None] + 1, Q[None] - 1; at = [((a - b) / 2 ** .5 - M.x[0]) / M.dx, ((a + b) / 2 ** .5 - M.x[0]) / M.dx]
    h = map_coordinates(f.real, at, order=5, mode="constant") + 1j * map_coordinates(f.imag, at, order=5, mode="constant"); s = np.linalg.svd(h, compute_uv=False) ** 2; return (s * s).sum() / s.sum() ** 2


def lowest_parity(M, f):
    """of the relative motion: the lowest expected value of parity on a grid of places"""
    J, n = np.arange(-45, 46), len(M.x); f = f.reshape(n, -1); f = f / np.sqrt((abs(f) ** 2).sum()); best = 0
    for i in range(20, 100):
        j = J[(i + J >= 0) & (i + J < n) & (i - J >= 0) & (i - J < n)]; c = (f[i + j].conj() * f[i - j]).sum(1); best = min(best, (np.exp(2j * np.outer(np.linspace(-4, 4, 81), j * M.dx)) @ c).real.min())
    return best


def worlds(d, N, kap, seed, exchange=1, marks=(3.14, 6.28, 12.56, 27.36), dt=.02):
    import study_worlds_benchmarks as W
    M = bond_model(d, kap); st = exact(gauss(M.x, DISP), M.x); ground = gauss(M.x); t, t0, out = 0, time.time(), []
    w = M.start(N, [(DISP, 0.) if d == 1 else ((DISP, 0.), (0., 0.))], np.random.default_rng(seed))
    for T in marks:
        f = M.run(w, dt, round((T - t) / dt), exchange); t = T; E = st(t) if d == 1 else np.outer(st(t), ground)
        out.append(f"t = {t}: overlap {W.overlap(E, f):.4f}, lowest parity {lowest_parity(M, f):+.3f} ({lowest_parity(M, E):+.3f})" + (f", purity {purity(M, f):.3f} ({purity(M, E):.3f})" if d == 2 else ""))
    print(f"  {'bond alone ' if d == 1 else 'two nuclei '} N = {N:5d} kappa = {kap:g} seed {seed} dt = {dt}{'' if exchange else ' NO EXCHANGE'} [{time.time() - t0:.0f} s]\n      " + "\n      ".join(out), flush=True)


def part_E():
    print("=== Part E: worlds with clocks of their own, nothing else stored; exact values in brackets ===")
    for d, marks in ((1, (3.14, 6.28, 12.56, 27.36, 54.7)), (2, (3.14, 6.28, 12.56, 27.36))):
        for kap in (1., 4.):
            for seed in (1, 2, 3): worlds(d, 10000, kap, seed, marks=marks)
            worlds(d, 10000, kap, 1, 0, marks)
            if d == 1 or kap == 1: worlds(d, 50000, kap, 1, marks=marks)
    worlds(2, 10000, 1., 1, dt=.01)


# ---------------------------------------------------------------- F
def save(fig, name):
    for path in (output_path(name), docs_path(name)):
        if path: fig.savefig(path, dpi=150, bbox_inches="tight")


def part_F():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False}); blue, orange, green, grey = "#2a78d6", "#c8501e", "#2f8f5b", "#8a939c"
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9), constrained_layout=True); z = np.linspace(-2.6, 5.5, 300)
    for a in ax[:2]: a.plot(z, U(z), color=grey, lw=1.8); a.set_ylim(-1.3, 6); a.set_yticks([]); a.set_xticks([]); a.spines[["left", "bottom"]].set_visible(False)
    x0, h = 1.1, 2.3
    ax[0].plot([x0 - h, x0 + h], [U(x0 - h), U(x0 + h)], "o", color=blue, ms=7); ax[0].plot([x0], [U(x0)], "o", mfc="w", mec=blue, ms=8)
    for k, l in ((-h, "$X-y$"), (0, "$X$"), (h, "$X+y$")): ax[0].plot([x0 + k] * 2, [-.35, U(x0 + k)], color=blue, lw=.7, ls=":"); ax[0].text(x0 + k, -.9, l, ha="center")
    ax[0].set_title("(a) QLE: both sides of X are compared;\n      only odd orders remain", loc="left")
    q0, s0 = -.9, 1.5
    ax[1].plot([q0], [U(q0)], "o", color=orange, ms=7); ax[1].plot([q0 + s0], [U(q0 + s0)], "o", mfc="w", mec=orange, ms=8); ax[1].annotate("", (q0 + s0, 1.9), (q0, 1.9), arrowprops=dict(arrowstyle="->", color=orange)); ax[1].text(q0 + s0 / 2, 2.05, "$s$", ha="center")
    for k, l in ((q0, "$q$"), (q0 + s0, "$q+s$")): ax[1].plot([k] * 2, [-.35, max(1.9, U(k))], color=orange, lw=.7, ls=":"); ax[1].text(k, -.9, l, ha="center")
    ax[1].set_title("(b) Rule for a world: one side only;\n      all orders remain", loc="left")
    ks = np.array([.25, 1, 4, 16, 64]); r = shares(27.36, ks)
    for j, (n, c, m) in enumerate((("clocks", blue, "o"), ("Newton", orange, "s"), ("even part", green, "^"), ("odd part", "k", "D"))): ax[2].loglog(ks, r[:, j], color=c, marker=m, lw=1.8, ms=5); ax[2].text(74, r[-1, j], n, va="center")
    ax[2].hlines(1, .2, 64, color=grey, lw=.8, ls="--"); ax[2].set_xlim(.2, 260); ax[2].set_xticks(ks, ["1/4", "1", "4", "16", "64"]); ax[2].minorticks_off(); ax[2].set_xlabel("stiffness of the partner, $\\kappa$"); ax[2].set_ylabel("share in the rate of parity (rms)"); ax[2].set_title("(c) Where the residual is carried,\n      Morse bond at 33 fs", loc="left")
    save(fig, "quantum_residual_orders.png")

    M = bond_model(1, 1.); st = exact(gauss(M.x, DISP), M.x); w = M.start(3000, [(DISP, 0.)], np.random.default_rng(1)); ev, t1 = 8, 27.36; path = [w[0][:, 0].copy()]
    for _ in range(round(t1 / .02 / ev)): M.run(w, .02, ev); path.append(w[0][:, 0].copy())
    path = np.array(path); T = np.arange(len(path)) * .02 * ev; mean = [(M.x * abs(st(t)) ** 2).sum() * M.dx for t in T]; r = lambda u: R_E + LEN * u
    psi = STATE(t1); m = np.arange(-60, 61); i = np.arange(NX)[:, None]; get = lambda k: np.where((k >= 0) & (k < NX), psi[np.clip(k, 0, NX - 1)], 0); P = np.linspace(-4, 4, 161)
    W = ((get(i + m) * get(i - m).conj()) @ np.exp(-2j * np.outer(m * DX, P))).real * DX
    s = DX * np.arange(-40, 41); g = gauss(s); Q = abs(np.array([(get(np.arange(NX) + k) * v * np.exp(-1j * P[:, None] * k * DX)) for k, v in zip(range(-40, 41), g)]).sum(0) * DX) ** 2
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9), constrained_layout=True)
    im = ax[0].pcolormesh(r(X), P, W.T, cmap="RdBu_r", vmin=-1, vmax=1, shading="gouraud", rasterized=True); fig.colorbar(im, ax=ax[0], label="expected value of parity"); im = ax[1].pcolormesh(r(X), P, Q, cmap="Blues", vmin=0, shading="gouraud", rasterized=True); fig.colorbar(im, ax=ax[1], label="worlds per cell $h$")
    for a in ax[:2]: a.set_xlim(.6, 3.2); a.set_xlabel("distance between the nuclei (bohr)"); a.set_ylabel("relative momentum")
    ax[0].set_title(f"(a) $(h/2)W$ at {t1 * FS:.0f} fs", loc="left"); ax[1].set_title("(b) Density of worlds, same time", loc="left")
    ax[2].plot(T * FS, r(path[:, :30]), color="#b9c1c8", lw=.5)
    for j, c in ((1, blue), (4, orange)): ax[2].plot(T * FS, r(path[:, j]), color=c, lw=1.4)
    ax[2].plot(T * FS, r(np.array(mean)), "k--", lw=1.8, label="quantum mean"); ax[2].plot([], [], color="#b9c1c8", label="single worlds"); ax[2].set_ylim(.6, 3.6); ax[2].legend(frameon=False, loc="upper right"); ax[2].set_xlabel("time (fs)"); ax[2].set_ylabel("distance between the nuclei (bohr)"); ax[2].set_title("(c) Individual worlds", loc="left")
    save(fig, "quantum_residual_bond.png"); print("=== Part F: figures written ===")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--parts", default="ABCDEF"); a = ap.parse_args()
    for c in a.parts: globals()[f"part_{c}"]()
