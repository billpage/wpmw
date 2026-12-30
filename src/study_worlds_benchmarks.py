"""Worlds that own their clocks: benchmarks, two particles, and the cost of more dimensions.

Companion of docs/supplement/worlds_benchmarks.md. The rule is that of docs/analysis/opposite_worlds.md, section 16:
Newton and clock for every world, then pushes by the company. The engine is worlds.c, compiled here on first use.
Units: hbar = 1 (the benchmarks of Dittrich, Gomez and Pachon, arXiv:0911.3871, are rescaled).

    WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/study_worlds_benchmarks.py --part check|benchmarks|collision|least|cost|controls|figures

check       one minute: the two engines against each other, and against the exact state
benchmarks  the five cases of the 2010 paper
collision   two particles that meet and become entangled, with a Bell test by parities
least       the bound WB2 against direct sampling
cost        2, 3 and 4 particles without a grid
controls    time step and floor for 3 and 4 particles
figures     from the saved results (.npz) of the other parts
"""
import argparse, ctypes as C, itertools, math, os, subprocess, tempfile, time
import numpy as np
from wpmwlib.wpmw_utils import output_path, docs_path

HERE = os.path.dirname(os.path.abspath(__file__))
_lib = None


def lib():
    global _lib
    if _lib is None:
        so = os.path.join(tempfile.mkdtemp(), "libworlds.so")
        subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-fopenmp", "-shared", "-fPIC",
                        os.path.join(HERE, "worlds.c"), "-o", so, "-lm"], check=True)
        _lib = C.CDLL(so)
        _lib.fsteps.restype = C.c_double
    return _lib


def floor(v=None):
    """reads, or sets, the floor of the weights in the engine"""
    c = C.c_double.in_dll(lib(), "worlds_floor")
    if v is not None: c.value = v
    return c.value


ptr = lambda a: a.ctypes.data_as(C.c_void_p)
nrm = lambda f: f / np.sqrt((abs(f) ** 2).sum())
overlap = lambda a, b: abs(np.vdot(nrm(a), nrm(b))) ** 2
D3, D2 = C.c_double * 3, C.c_double * 2


class Sys(C.Structure):
    _fields_ = [("d", C.c_int), ("type", C.c_int), ("nx", C.c_int), ("x0", C.c_double), ("dx", C.c_double),
                ("m", C.c_double), ("par", D2), ("c", C.c_double), ("K", D3), ("A", D3), ("S", C.c_double),
                ("w0", C.c_double), ("b", C.c_double), ("single", C.c_int)]


class Free(C.Structure):
    _fields_ = [("d", C.c_int), ("kap", C.c_double), ("al", C.c_double), ("m", C.c_double), ("w0", C.c_double),
                ("b", C.c_double), ("dr", C.c_double), ("M", C.c_int)]


# ---------------------------------------------------------------- one or two degrees of freedom, on a grid
class Model:
    """k: stiffness that sets the packet; single = 0 when the one-particle potentials are harmonic with this k."""
    def __init__(M, d, typ, par, m, k, x0, x1, nx, c=0.0, wide=6.0, w0=0.0, b=1.0, single=1):
        K = np.array([[k, c], [c, k]]); w, v = np.linalg.eigh(K); A = np.sqrt(m) * (v * np.sqrt(w)) @ v.T
        S = wide / np.sqrt(np.sqrt(m * w.min()))
        M.d, M.A, M.x, M.dx, M.m = d, A, np.linspace(x0, x1, nx, endpoint=False), (x1 - x0) / nx, m
        M.typ, M.par, M.c, M.w0, M.b = typ, par, c, w0, b
        M.s = Sys(d, typ, nx, x0, M.dx, m, D2(*par), c, D3(K[0, 0], K[0, 1], K[1, 1]), D3(A[0, 0], A[0, 1], A[1, 1]),
                  S, w0, b, single)

    def U(M, q):
        return M.par[0] * (1 - np.exp(-M.par[1] * q)) ** 2 if M.typ == 0 else M.par[0] * q * q + M.par[1] * q ** 4

    def V(M):
        if M.d == 1: return M.U(M.x)
        a, b = np.meshgrid(M.x, M.x, indexing="ij")
        return M.U(a) + M.U(b) + M.c * a * b + M.w0 * np.exp(-(a - b) ** 2 / 2 / M.b ** 2)

    def psi0(M, cs, gam=1.0):
        f = 0
        for q0, p0 in cs:
            g = [np.exp(-gam / 2 * (M.x - a) ** 2 + 1j * b * (M.x - a)) for a, b in zip(np.atleast_1d(q0), np.atleast_1d(p0))]
            f = f + (g[0] if M.d == 1 else np.outer(*g))
        return nrm(f).astype(complex) / M.dx ** (M.d / 2)

    def start(M, N, cs, rng, gam=1.0):
        """N worlds drawn from n = |Phi|^2 of the starting state; each takes its clock from Phi, once"""
        d, A = M.d, M.A[:M.d, :M.d]; G = gam * np.eye(d); cq = (np.linalg.inv(A) + np.linalg.inv(G)) / 2; cp = (A + G) / 2
        psi, got, n = M.psi0(cs, gam), [], 0
        while n < N:
            B = 2 * N; j = rng.integers(len(cs), size=B)
            c = np.array([np.r_[np.atleast_1d(a), np.atleast_1d(b)] for a, b in cs], float)[j]
            q = np.ascontiguousarray(c[:, :d] + rng.multivariate_normal(np.zeros(d), cq, B))
            p = np.ascontiguousarray(c[:, d:] + rng.multivariate_normal(np.zeros(d), cp, B))
            th, nn, prop = np.zeros(B), np.zeros(B), 0
            lib().contact(C.byref(M.s), C.c_long(B), ptr(q), ptr(p), ptr(th), ptr(nn), ptr(psi), C.c_double(0), C.c_double(0), 0)
            for a, b in cs:
                u, v = q - np.atleast_1d(a), p - np.atleast_1d(b)
                prop = prop + np.exp(-.5 * np.einsum("ki,ij,kj->k", u, np.linalg.inv(cq), u) - .5 * np.einsum("ki,ij,kj->k", v, np.linalg.inv(cp), v))
            r = nn / prop; k = rng.random(B) < r / r.max() if len(cs) > 1 else np.ones(B, bool)
            got.append((q[k], p[k], th[k], nn[k])); n += k.sum()
        return [np.ascontiguousarray(np.concatenate(a)[:N]) for a in zip(*got)]

    def run(M, w, dt, ns, exchange=1):
        """moves the worlds w = [q, p, theta, n] in place; returns the company"""
        psi = np.zeros((len(M.x),) * M.d, complex)
        lib().steps(C.byref(M.s), C.c_long(len(w[2])), *map(ptr, w), C.c_double(dt), C.c_int(ns), ptr(psi), C.c_int(exchange))
        return psi


def split_op(psi, V, x, m, T, dt, every):
    """exact reference in any dimension"""
    dx = x[1] - x[0]; k2 = (2 * np.pi * np.fft.fftfreq(len(x), dx)) ** 2 / 2 / m; T2 = 0
    for a in range(psi.ndim): T2 = np.add.outer(T2, k2) if a else k2
    a, b, out = np.exp(-.5j * dt * np.minimum(V, 2000.)), np.exp(-1j * dt * T2), [psi.copy()]
    for i in range(round(T / dt)):
        psi = a * np.fft.ifftn(b * np.fft.fftn(a * psi))
        if (i + 1) % every == 0: out.append(psi.copy())
    return out


# ---------------------------------------------------------------- the benchmarks of Dittrich, Gomez and Pachon (2010)
H = .005; R = H ** .5; H4 = .125; R4 = H4 ** .5
CASES = {
    "morse":  dict(mod=lambda: Model(1, 0, (1 / H, 1.25 * R), .5, 3.125, -11, 24, 256), cs=[(-.1 / R, 0.)], T=10, every=.1),
    "above":  dict(mod=lambda: Model(1, 1, (-.25, 1 / 384), 1., 1., -17, 17, 256), cs=[(4., 7.)], T=20, every=.2),
    "tunnel": dict(mod=lambda: Model(1, 1, (-.25, 1 / 384), 1., 1., -17, 17, 192), cs=[(2., 0.)], T=20, every=.2),
    "cat":    dict(mod=lambda: Model(1, 0, (1 / H, .25 * R), .5, .5, -18, 44, 384), cs=[(.1 / R, 0.), (.5 / R, 0.)], T=12, every=.3),
    "chaos":  dict(mod=lambda: Model(2, 0, (1 / H4, 1.25 * R4), 1., 3.125, -3.2, 8.8, 80, c=.3, wide=5.0),
                   cs=[((.5 / R4, .4322 / R4), (-.3 / R4, 0.))], T=5, every=.1)}


def newton_only(M, cs, ts, N=400000, dt=.01):
    """return probability when the starting Wigner function moves by Newton alone"""
    r = np.random.default_rng(5); q0, p0 = map(np.atleast_1d, cs[0]); s = .5 ** .5
    q, p = q0 + s * r.normal(size=(N, M.d)), p0 + s * r.normal(size=(N, M.d)); out, side, t = [], [], 0
    dU = (lambda q: 2 * M.par[0] * M.par[1] * np.exp(-M.par[1] * q) * (1 - np.exp(-M.par[1] * q))) if M.typ == 0 else (lambda q: 2 * M.par[0] * q + 4 * M.par[1] * q ** 3)
    for T in ts:
        for _ in range(round((T - t) / dt)):
            q += .5 * dt * p / M.m; p -= dt * (dU(q) + (M.c * q[:, ::-1] if M.d == 2 else 0)); q += .5 * dt * p / M.m
        t = T; out.append((2 ** M.d * np.exp(-((q - q0) ** 2 + (p - p0) ** 2).sum(1))).mean()); side.append((q[:, 0] < 0).mean())
    return np.array(out), np.array(side)


rms = lambda a, b: np.sqrt(np.mean((a - b) ** 2))


def bench(name, N, seed, ref=None, dt=.01, exchange=1):
    c = CASES[name]; M = c["mod"](); t0 = time.time(); w = M.start(N, c["cs"], np.random.default_rng(seed))
    p0 = M.psi0(c["cs"]); E = ref or split_op(p0, M.V(), M.x, M.m, c["T"], .001, round(c["every"] / .001)); rows = []
    for i in range(1, round(c["T"] / c["every"]) + 1):
        f = M.run(w, dt, round(c["every"] / dt), exchange); g, e = nrm(f), nrm(E[i])
        left = lambda f: (abs(f[M.x < 0]) ** 2).sum()
        rows.append((i * c["every"], overlap(e, g), overlap(p0, g), overlap(p0, e), left(g), left(e)))
    r = np.array(rows)
    print(f"  {name:7s} N={N:6d} seed {seed} dt={dt}{'' if exchange else ' NO EXCHANGE'}: overlap at end {r[-1, 1]:.4f}, least {r[:, 1].min():.4f};"
          f" return prob. rms err {rms(r[:, 2], r[:, 3]):.4f}" + (f"; other side rms {rms(r[:, 4], r[:, 5]):.4f}" if M.d == 1 else "") + f" [{time.time() - t0:.0f} s]", flush=True)
    return r, E


def part_benchmarks():
    out = {}
    print("=== benchmarks of Dittrich, Gomez and Pachon (2010) ===")
    for name, c in CASES.items():
        E = None; M = c["mod"]()
        for N, seeds in ((1000, (1, 2, 3)), (10000, (1, 2, 3)), (50000, (1,))):
            for s in seeds: out[f"{name}_{N}_{s}"], E = bench(name, N, s, E)
        out[f"{name}_10000_noexch"], E = bench(name, 10000, 1, E, exchange=0)
        if name != "cat":
            ts = out[f"{name}_1000_1"][:, 0]; cl, side = newton_only(M, c["cs"], ts); out[f"{name}_newton"] = np.c_[ts, cl, side]
            e = out[f"{name}_1000_1"]; print(f"  {name:7s} Newton only (starting Wigner function): return prob. rms err {rms(cl, e[:, 3]):.4f}; other side rms {rms(side, e[:, 5]):.4f}", flush=True)
        np.savez(output_path("worlds_benchmarks.npz"), **out)


# ---------------------------------------------------------------- two particles that meet
A0, W0, B0 = 2.5, 7.0, .5
TWO = lambda n=96: Model(2, 1, (.5, 0.), 1., 1., -8, 8, n, wide=5.5, w0=W0, b=B0, single=0)
CS2 = [((-A0, A0), (0., 0.))]


def look(M, f):
    """chance that the particles have passed each other, and the purity of one of them"""
    f = nrm(f); s = np.linalg.svd(f, compute_uv=False) ** 2
    return (abs(f) ** 2)[M.x[:, None] > M.x[None]].sum(), (s ** 2).sum()


def parity(M, f, z1, z2):
    """mean product of the two parities about the places z = (X, P), one for each particle: <Pi_1 Pi_2> = pi^2 W"""
    k = 2 * np.pi * np.fft.fftfreq(len(M.x), M.dx); r = -np.arange(len(M.x))
    g = np.fft.ifft2(np.fft.fft2(nrm(f)) * np.exp(1j * np.add.outer(k * z1[0], k * z2[0])))     # f(x1 + X1, x2 + X2)
    return (np.exp(2j * z1[1] * M.x) @ (np.conj(g) * g[np.ix_(r, r)]) @ np.exp(2j * z2[1] * M.x)).real


four = lambda E, s: np.array([E(a, b) for a, b in itertools.product(s[:2], s[2:])])     # ab, ab', a'b, a'b'
chsh = lambda e: e[0] + e[1] + e[2] - e[3]


def parity_pairs(w, z1, z2):
    """the same from the worlds alone: a sum over all pairs of worlds (PW1), no grid"""
    q, p, th, n = w; a = np.exp(1j * th) / np.sqrt(np.maximum(n, floor() * n.max())); X, Z = np.array([z1, z2]).T; top = low = 0
    qk, pk, ak = 2 * X - q, 2 * Z - p, a * np.exp(2j * ((X - q) @ Z))
    br = lambda Q, P, q2, p2: np.exp(-((Q[:, None] - q2[None]) ** 2).sum(2) / 4 - ((P[:, None] - p2[None]) ** 2).sum(2) / 4
                                     + .5j * ((P[:, None] + p2[None]) * (Q[:, None] - q2[None])).sum(2))
    for i in range(0, len(th), 500):
        j = slice(i, i + 500); top += np.conj(a[j]) @ (br(q[j], p[j], qk, pk) @ ak); low += np.conj(a[j]) @ (br(q[j], p[j], q, p) @ a)
    return (top / low).real


def settings(M, e):
    """the two places for each particle that give the exact state the largest CHSH sum"""
    from scipy.optimize import minimize
    rng = np.random.default_rng(0); g = lambda v: -chsh(four(lambda a, b: parity(M, e, a, b), v.reshape(4, 2)))
    return min((minimize(g, rng.normal(size=8) * .3, method="Powell") for _ in range(8)), key=lambda r: r.fun).x.reshape(4, 2)


def part_collision():
    print("=== two particles that meet ==="); M = TWO(); every, dt, nt = np.pi / 16, np.pi / 192, 32; out = {}
    p0 = M.psi0(CS2); E = split_op(p0, M.V(), M.x, 1., 2 * np.pi, np.pi / 3200, 200)
    fine = TWO(192); F = split_op(fine.psi0(CS2), fine.V(), fine.x, 1., 2 * np.pi, np.pi / 6400, 400)
    print("  exact, grid 96 against 192:", *(f"passed {look(M, E[i])[0]:.4f}/{look(fine, F[i])[0]:.4f} purity {look(M, E[i])[1]:.4f}/{look(fine, F[i])[1]:.4f};" for i in (16, 32)))
    ex = np.array([look(M, e) for e in E]); ts = np.arange(nt + 1) * every; out["exact"] = np.c_[ts, ex]
    s = settings(M, E[16]); Ee = four(lambda a, b: parity(M, E[16], a, b), s)
    print("  Bell test at t = pi, places (X, P): particle 1", *map(tuple, np.round(s[:2], 3).tolist()), "particle 2", *map(tuple, np.round(s[2:], 3).tolist())); print(f"  exact: four parities {np.round(Ee, 4)}, S = {chsh(Ee):+.4f}", flush=True)
    out["settings"], out["psi_exact"], out["bell_exact"] = s, E[16], np.array(Ee)
    for N, seed, X in [(1000, i, 1) for i in (1, 2, 3)] + [(10000, i, 1) for i in (1, 2, 3)] + [(50000, 1, 1), (10000, 1, 0)]:
        t0 = time.time(); w = M.start(N, CS2, np.random.default_rng(seed)); rows, path = [], [w[0][:400].copy()]
        for i in range(1, nt + 1):
            f = M.run(w, dt, round(every / dt), X); rows.append((i * every, overlap(E[i], f), *look(M, f), (w[0][:, 0] > w[0][:, 1]).mean())); path.append(w[0][:400].copy())
            if i == 16:
                Ew = four(lambda a, b: parity(M, f, a, b), s); S = chsh(Ew); Sp = ""
                if N == 10000 and seed == 1: Pp = four(lambda a, b: parity_pairs(w, a, b), s); Sp = f"; the same by pairs of worlds {np.round(Pp, 4)}"
                if N == 10000 and seed == 1: out[f"psi_{X}"] = f
                bell = f"    t = pi: parities {np.round(Ew, 4)}, S = {S:+.4f}{Sp}"
        r = np.array(rows); tag = f"{N}_{seed}" + ("" if X else "_noexch"); out[tag], out["path_" + tag], out["bell_" + tag] = r, np.array(path), np.r_[Ew, S]
        print(f"  N={N:6d} seed {seed}{'' if X else ' NO EXCHANGE'}: " + "; ".join(f"t={n}: overlap {r[i, 1]:.4f} passed {r[i, 2]:.4f} ({ex[i + 1, 0]:.4f}) purity {r[i, 3]:.4f} ({ex[i + 1, 1]:.4f})" for n, i in (("pi", 15), ("2pi", 31))) + f" [{time.time() - t0:.0f} s]\n" + bell, flush=True)
        np.savez(output_path("worlds_collision.npz"), **out)


# ---------------------------------------------------------------- d particles without a grid
def ring(d): a = 2 * np.pi * np.arange(d) / d; return A0 * np.cos(a), A0 * np.sin(a)


def free_start(d, N, rng):
    """coherent states on a ring in phase space; Phi and its phase are known exactly"""
    q0, p0 = ring(d); q, p = q0 + rng.normal(size=(N, d)), p0 + rng.normal(size=(N, d))
    return [q, p, .5 * ((p + p0) * (q - q0)).sum(1), np.exp(-.5 * ((q - q0) ** 2 + (p - p0) ** 2).sum(1))]


def free_run(w, dt, ns, w0, b, exchange=1, dr=.25, M=22):
    s = Free(w[0].shape[1], 1., 1., 1., w0, b, dr, M)
    return lib().fsteps(C.byref(s), C.c_long(len(w[2])), *map(ptr, w), C.c_double(dt), C.c_int(ns), C.c_int(exchange))


def free_company(w, x):
    """the company on a grid, only to compare with the exact state"""
    q, p, th, n = w; d = q.shape[1]; f = np.zeros((len(x),) * d, complex); a = np.exp(1j * th) / np.sqrt(np.maximum(n, floor() * n.max())); h = d // 2
    for i in range(0, len(th), 2000):
        g = [np.exp(-.5 * (x - q[i:i + 2000, j, None]) ** 2 + 1j * p[i:i + 2000, j, None] * (x - q[i:i + 2000, j, None])) for j in range(d)]
        def kr(gs):
            o = np.ones((len(gs[0]), 1), complex)
            for y in gs: o = (o[:, :, None] * y[:, None, :]).reshape(len(y), -1)
            return o
        f += ((kr(g[:h]) * a[i:i + 2000, None]).T @ kr(g[h:])).reshape(f.shape) if h else a[i:i + 2000] @ g[0]
    return f


def cost_K(d, L=math.log(1000), n=4_000_000):
    """N (1 - overlap) for one coherent state (n = e^-x, x ~ Gamma(d)): weights 1/sqrt(n) with the floor e^-L"""
    x = np.random.default_rng(2).gamma(d, size=n); w = np.exp(np.minimum(x, L) / 2)
    return (w * w * (1 - np.exp(-x))).mean() / (w * np.exp(-x / 2)).mean() ** 2


least_K = lambda d: 1 / sum(k ** -float(d) for k in range(2, 100000)) if d > 1 else 0.     # 1 / (zeta(d) - 1), WB2


def part_least():
    """WB2 against direct sampling of one coherent state in d dimensions; every overlap of packets is known, no grid"""
    print("=== the least number of worlds (WB2): N (1 - overlap) for a coherent state ===")
    print("  expected, our weights / least possible: " + ", ".join(f"d={d}: {cost_K(d):.0f}/{least_K(d):.3g}" for d in (1, 2, 3, 4, 6, 8, 10, 15, 20)))
    rng = np.random.default_rng(1); N, runs = 8000, 24; W = {"ours": lambda x: np.exp(np.minimum(x, math.log(1000)) / 2), "best": lambda x: np.exp(-x / 2) / (1 - np.exp(-x)), "all equal": np.ones_like}
    for d in (2, 3, 4, 6):
        got = {k: [] for k in W}
        for _ in range(runs):
            q, p = rng.normal(size=(2, N, d)); x = ((q * q + p * p).sum(1)) / 2; ws = np.array([f(x) for f in W.values()]); low = 0
            for i in range(0, N, 1000):
                Q, P = q[i:i + 1000], p[i:i + 1000]; D = x[i:i + 1000, None] + x[None] - Q @ q.T - P @ p.T
                low = low + np.einsum("ab,abc,ac->a", ws[:, i:i + 1000], (np.exp(-D / 2) * np.cos((Q @ p.T - P @ q.T) / 2))[None], ws, optimize=True)
            for k, w, l in zip(W, ws, low): got[k].append(N * (1 - (w * np.exp(-x / 2)).sum() ** 2 / l))
        print(f"  d={d}, {N} worlds, {runs} runs: " + "; ".join(f"{k} {np.mean(v):.3g} +- {np.std(v, ddof=1) / runs ** .5:.2g}" for k, v in got.items()) + f"; expected: ours {cost_K(d):.3g}, least {least_K(d):.3g}", flush=True)


def cost_case(d, w0=2.0, b=1.0):
    x = np.linspace(-8, 8, 32, endpoint=False); q0, p0 = ring(d); V = 0; psi = np.ones(())
    for i in range(d):
        s = [1] * d; s[i] = -1; xi = x.reshape(s); V = V + xi ** 2 / 2; psi = np.multiply.outer(psi, np.exp(-.5 * (x - q0[i]) ** 2 + 1j * p0[i] * (x - q0[i])))
        for j in range(i): s = [1] * d; s[j] = -1; V = V + w0 * np.exp(-(xi - x.reshape(s)) ** 2 / 2 / b ** 2)
    return x, V, psi


def part_cost(ds=(2, 3, 4), Ns=(1000, 3000, 10000)):
    print("=== d particles, no grid: trap, and a repulsion between every two ==="); w0, b, dt, k = 2., 1., np.pi / 100, 50; res = []
    for d in ds:
        x, V, p0 = cost_case(d, w0, b); E = split_op(p0, V, x, 1., np.pi, np.pi / 400, 200)
        pur = lambda f: (np.linalg.svd(nrm(f).reshape(32, -1), compute_uv=False) ** 4).sum(); r2 = np.subtract.outer(x, x) ** 2
        dist = lambda f: (r2.reshape((32, 32) + (1,) * (d - 2)) * abs(nrm(f)) ** 2).sum()
        for N in Ns:
            for seed in (1, 2, 3) if N < 10000 else (1,):
                for X in (1, 0):
                    if not X and (N < 10000 or seed > 1): continue
                    w = free_start(d, N, np.random.default_rng(seed)); t0 = time.time(); ov = [overlap(p0, free_company(w, x))]
                    for i in (1, 2): nb = free_run(w, dt, k, w0, b, X); f = free_company(w, x); ov.append(overlap(E[i], f))
                    wd = ((w[0][:, 0] - w[0][:, 1]) ** 2).mean() - 1
                    res.append((d, N, seed, X, *ov, pur(f), pur(E[2]), wd, dist(E[2]), time.time() - t0))
                    print(f"  d={d} N={N:6d} seed {seed}{'' if X else ' NO EXCHANGE'}: 1 - overlap at 0, pi/2, pi: {1 - ov[0]:.4f} {1 - ov[1]:.4f} {1 - ov[2]:.4f}; purity {res[-1][7]:.4f} ({res[-1][8]:.4f});"
                          f" mean (q1-q2)^2 of the worlds {wd:.3f} ({res[-1][10]:.3f}); neighbours {nb:.0f}; {res[-1][11]:.0f} s", flush=True)
                    np.savez(output_path("worlds_cost.npz"), res=np.array(res))


FLOORS = (1e-1, 1e-2, 1e-3, 1e-4)


def part_controls(runs=((3, 3000, [(200, 1e-3)]), (3, 1000, [(100, f) for f in FLOORS]), (4, 1000, [(100, f) for f in FLOORS]), (3, 3000, [(100, f) for f in FLOORS]),
                        (4, 3000, [(100, f) for f in FLOORS]), (3, 10000, [(100, f) for f in (1e-1, 1e-2, 1e-4)]), (4, 10000, [(100, 1e-2)]))):
    """what the error at t = pi is made of: time step, floor of the weights, number of worlds"""
    print("=== controls: d particles, no grid, seed 1, t = pi ===")
    for d, N, cases in runs:
        x, V, p0 = cost_case(d); e = split_op(p0, V, x, 1., np.pi, np.pi / 400, 400)[-1]
        for steps, fl in cases:
            floor(fl); t0 = time.time(); w = free_start(d, N, np.random.default_rng(1)); s = 1 - overlap(p0, free_company(w, x)); free_run(w, np.pi / steps, steps, 2., 1.)
            print(f"  d={d} N={N:6d} {steps} steps, floor {fl:.0e}: 1 - overlap at the start {s:.4f}, at pi {1 - overlap(e, free_company(w, x)):.4f}; {time.time() - t0:.0f} s", flush=True)
    floor(1e-3)


def part_check():
    print("=== check: two engines, two particles ==="); M = TWO(); w = M.start(1000, CS2, np.random.default_rng(1)); v = [a.copy() for a in w]
    e = split_op(M.psi0(CS2), M.V(), M.x, 1., np.pi / 2, np.pi / 2000, 1000)[-1]
    f = M.run(w, np.pi / 100, 50); free_run(v, np.pi / 100, 50, W0, B0, M=34); g = free_company(v, M.x)
    print(f"  overlap with the exact state: on the grid {overlap(e, f):.4f}, without {overlap(e, g):.4f}; with each other {overlap(f, g):.6f}")
    print("  largest difference of a momentum:", f"{abs(w[1] - v[1]).max():.1e}", "median", f"{np.median(abs(w[1] - v[1])):.1e}")


# ---------------------------------------------------------------- figures
# The semiclassical curves of Dittrich, Gomez and Pachon (2010), read off figures 16 and 18 of arXiv:0911.3871v2:
# 1000 t/T and 1000 |C|^2. Reading error: their exact curves, read the same way, are within 0.003 and 0.006 (rms) of ours.
READ = {"tunnel": ("11 25 41 58 75 93 108 124 140 156 176 190 227 245 297 307 328 342 359 375 391 407 426 442 460 475 492 506 523 542 558 574 589 605 632 644 659 674 690 712 725 742 760 775 792 811 826 843 859 875 892 908 924 941 958 974 990",
                   "964 848 661 470 303 202 142 98 69 49 33 22 5 4 5 14 63 129 255 402 535 632 673 660 601 543 464 394 326 250 197 155 120 91 67 45 34 25 29 60 92 134 184 233 301 394 472 533 554 541 505 464 419 368 314 275 244"),
        "chaos": ("98 106 182 193 210 227 240 255 512 524 543 559 577 592 611 626 641 658 675 691 708 725 742 759 775 791 808 825 841 859 874 891 905 924 941 956 972",
                  "396 338 42 33 22 14 10 8 4 4 7 13 24 38 64 91 131 192 259 335 409 473 545 598 624 611 570 508 427 336 259 188 135 80 46 26 13")}


def part_figures():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    from demo_signs_as_parities import style, save_fig, INK, MUTED, YES, NO
    style(); leg = dict(frameon=False, fontsize=8.5); AMB = "#d99a00"
    # 1. two particles
    z = np.load(output_path("worlds_collision.npz")); ex, w4, nx = z["exact"], z["10000_1"], z["10000_1_noexch"]; ts = ex[:, 0] / np.pi
    fig, ax = plt.subplots(1, 3, figsize=(14, 4.3), constrained_layout=True)
    a = ax[0]; r = z["path_10000_1"]; r = r[:, :, 0] - r[:, :, 1]; end = r[16] > 0
    for k in range(70): a.plot(ts[:17], r[:17, k], color=YES if end[k] else NO, lw=.8, alpha=.75)
    a.plot([], [], color=YES, label="passes"); a.plot([], [], color=NO, label="bounces"); a.legend(loc="upper left", **leg)
    a.set(title="(a) 70 of 10 000 worlds: each does one or the other", xlabel=r"time / $\pi$", ylabel=r"$q_1 - q_2$ in that world", xlim=(0, 1))
    a = ax[1]; a.plot(ts, ex[:, 2], color=MUTED, lw=5, alpha=.4, label="exact"); a.plot(ts, np.r_[1, w4[:, 3]], color=YES, lw=1.7, label="10 000 worlds"); a.plot(ts, np.r_[1, nx[:, 3]], color=INK, lw=1.3, ls=":", label="the same without the exchange")
    a.set(title="(b) Purity of one particle", xlabel=r"time / $\pi$", ylabel=r"purity (1: not entangled)", ylim=(0, 1.05), xlim=(0, 2)); a.legend(loc="lower left", **leg)
    a = ax[2]; S = lambda t: z["bell_" + t][4]; names = ["exact", "1000 worlds\n(3 runs)", "10 000\n(3 runs)", "50 000", "10 000, no\nexchange"]
    vals = [[chsh(z["bell_exact"])], [S(f"1000_{i}") for i in (1, 2, 3)], [S(f"10000_{i}") for i in (1, 2, 3)], [S("50000_1")], [S("10000_1_noexch")]]
    for i, v in enumerate(vals): a.plot([i] * len(v), v, "o", ms=8, color=[MUTED, YES, YES, YES, INK][i], alpha=.85)
    a.axhline(2, color=NO, lw=1.3); a.text(4.45, 2.03, "most that local answers allow", ha="right", va="bottom", fontsize=8.5); a.axhline(8 ** .5, color=MUTED, lw=1, ls="--"); a.text(4.45, 8 ** .5 + .03, "most that quantum mechanics allows", ha="right", va="bottom", fontsize=8.5)
    a.set(title=r"(c) Bell test with parities, at $t = \pi$", ylabel="CHSH sum $S$", xlim=(-.5, 4.5), ylim=(min(0, min(map(min, vals)) - .1), 3.1)); a.set_xticks(range(5), names, fontsize=8.5)
    save_fig(fig, "worlds_two_particles.png")
    # 2. benchmarks
    b = np.load(output_path("worlds_benchmarks.npz")); fig, ax = plt.subplots(1, 3, figsize=(14, 4.1), constrained_layout=True)
    def pan(a, n, title):
        c = CASES[n]; M = c["mod"](); p0 = M.psi0(c["cs"]); E = split_op(p0, M.V(), M.x, M.m, c["T"], .005, 20); tc = np.linspace(0, c["T"], 101)
        a.plot(np.arange(len(E)) * .1, [overlap(p0, e) for e in E], color=MUTED, lw=5, alpha=.4, label="exact")
        a.plot(tc, np.r_[1, newton_only(M, c["cs"], tc[1:], 100000)[0]], color=INK, lw=1.3, ls=":", label="Newton only")
        t, y = (np.array(v.split(), float) / 1000 for v in READ[n]); a.plot(t * c["T"], y, color=NO, lw=1.7, ls="--", label="semiclassical (read from their figure)")
        r = b[n + "_10000_1"]; a.plot(np.r_[0, r[:, 0]], np.r_[1, r[:, 2]], color=YES, lw=1.7, label="10 000 worlds, own clocks")
        a.set(title=title, xlabel="time", ylabel=r"return probability $|C(t)|^2$", ylim=(0, 1.25 if n == "tunnel" else 1.02), xlim=(0, c["T"]), yticks=[0, .2, .4, .6, .8, 1])
    pan(ax[0], "tunnel", "(a) Double well, below the barrier"); ax[0].legend(loc="upper right", bbox_to_anchor=(1.02, 1.03), **leg)
    a = ax[1]; r, c = b["tunnel_10000_1"], b["tunnel_newton"]; a.plot(r[:, 0], r[:, 5], color=MUTED, lw=5, alpha=.4, label="exact"); a.plot(c[:, 0], c[:, 2], color=INK, lw=1.3, ls=":", label="Newton only"); a.plot(r[:, 0], r[:, 4], color=YES, lw=1.7, label="10 000 worlds, own clocks")
    a.set(title="(b) The same: chance of the other well", xlabel="time", ylabel="chance of being in the other well", ylim=(0, .18), xlim=(0, 20)); a.legend(loc="upper left", **leg)
    pan(ax[2], "chaos", "(c) Two coupled Morse oscillators, chaotic"); save_fig(fig, "worlds_benchmarks.png")
    # 3. the cost
    r = np.load(output_path("worlds_cost.npz"))["res"]; fig, ax = plt.subplots(1, 2, figsize=(11, 4.3), constrained_layout=True); a = ax[0]
    for d, col, mk in ((2, YES, "o"), (3, AMB, "s"), (4, NO, "^")):
        q = r[(r[:, 0] == d) & (r[:, 3] == 1)]; a.loglog(q[:, 1], 1 - q[:, 6], mk, color=col, ms=6, label=f"{d} particles, $t=\\pi$"); a.loglog(q[:, 1], 1 - q[:, 4], mk, color=col, ms=6, mfc="none", alpha=.6)
        n = np.array([800, 13000]); a.loglog(n, cost_K(d) / n, color=col, lw=1, ls=":")
    a.plot([], [], "o", color=MUTED, mfc="none", label="at the start"); a.plot([], [], ":", color=MUTED, label="start, expected ($K/N$)")
    a.set(title="(a) Particles that repel in a trap", xlabel="number of worlds $N$", ylabel="1 − overlap with the exact state"); a.legend(loc="lower left", **leg)
    a = ax[1]; d = np.arange(1, 13); a.semilogy(d, [100 * cost_K(int(i)) for i in d], "o-", color=YES, lw=1.7, label="our weights"); a.semilogy(d[1:], [100 * least_K(int(i)) for i in d[1:]], "--", color=MUTED, lw=1.7, label="least possible (WB2)"); a.semilogy(d, 32. ** d, ":", color=INK, lw=1.3, label="a grid of 32 points a side")
    a.set(title="(b) Worlds for an overlap of 0.99, simplest state", xlabel="degrees of freedom $d$", ylabel="worlds (or grid points)", ylim=(10, 1e14)); a.legend(loc="upper left", **leg)
    save_fig(fig, "worlds_cost.png")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--part", default="check"); a = ap.parse_args()
    for p in a.part.split(","): globals()["part_" + p]()
