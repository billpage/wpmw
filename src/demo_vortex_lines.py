#!/usr/bin/env python3
"""
Companion demo to the second addendum of step 27, docs/analysis/flux_lines_and_identity.md
§12 (Propositions FL13, FL14): for one degree of freedom the Wigner flux form has the
primitive alpha_W = G dt - F dx, with F and G the cumulative integrals of W and of (p/m) W in
momentum, so the lines of Omega_W are the vortex lines of a 1-form and the extremals of
S_W = int alpha_W.

Part A  (SymPy, exact)   A1 d(G dt - F dx) = Omega_W, given F_p = W, G_p = p W/m and
        F_t + G_x + J_p = 0 (the QLE integrated from p = -infinity), and the QLE back
        from the primitive; A2 the Euler-Lagrange equations of L = alpha_i(q) qdot^i are
        i_qdot d alpha = 0; A3 alpha_W(X_W) = -(W/m) int F, so the clock alpha(X) = 1 fails
        on W = 0 too; A4 with streaming switched off (G = 0) the lines lie in the level sets
        of F at fixed x (step 28 section 5); A5 the cosine basin: J_p = -kappa [F(p+a) - F(p-a)].
Part B  (numerical)      the cosine basin of David Cyganski's runs (V0 = 3, k = 1, a packet at
        x0 = 1.8), evolved on the momentum lattice p in (a/4) Z, on which its QLE is exact.
        B1 alpha_W built from the run: the one component of d alpha_W - Omega_W that is not
        zero by construction, -F_t - G_x - J_p; B2 the line through a birth traced from
        Omega_W's field and from the kernel of d alpha_W, and their distance.

Run:
    WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_vortex_lines.py
    (about a minute; --parts A for the exact checks alone)
"""
from __future__ import annotations

import argparse
import time

import numpy as np

from wpmwlib.wpmw_utils import output_path  # noqa: F401  (convention; this demo prints only)


def banner(title: str) -> None:
    print("\n" + "=" * 72 + f"\n{title}\n" + "=" * 72, flush=True)


# ======================================================================
# Part A: exact statements (SymPy)
# ======================================================================
def part_a() -> None:
    import sympy as sp
    banner("Part A: the primitive alpha_W = G dt - F dx (SymPy)")
    t, x, p, m = sp.symbols("t x p m", real=True)
    F = sp.Function("F")(t, x, p)
    G = sp.Function("G")(t, x, p)
    W = sp.diff(F, p)
    Jp = -(sp.diff(F, t) + sp.diff(G, x))
    alpha = {"t": G, "x": -F, "p": sp.Integer(0)}
    c = {"t": t, "x": x, "p": p}

    def d(i, j):
        return sp.diff(alpha[j], c[i]) - sp.diff(alpha[i], c[j])

    # Omega_W = i_X(dt^dx^dp), X = (W, pW/m, J_p):
    #   Omega_xp = W, Omega_tp = -(p/m) W, Omega_tx = J_p
    Gp = p * W / m
    r_xp = sp.simplify(d("x", "p") - W)
    r_tp = sp.simplify(d("t", "p").subs(sp.Derivative(G, p), Gp) + p * W / m)
    r_tx = sp.simplify(d("t", "x") - Jp)
    print(f"  A1 (d alpha - Omega_W) components xp, tp, tx: {r_xp}, {r_tp}, {r_tx}")
    qle = sp.diff(W, t) + sp.diff(p * W / m, x) + sp.diff(Jp, p)
    qle = sp.simplify(qle.subs(sp.Derivative(G, x, p), sp.diff(Gp, x)))
    print(f"     QLE residual d_t W + d_x(pW/m) + d_p J_p from the primitive: {qle}")

    tau = sp.Symbol("tau")
    q = [sp.Function(n)(tau) for n in ("T", "Xc", "Pc")]
    a = [sp.Function(f"a{i}")(*q) for i in range(3)]
    L = sum(a[i] * sp.diff(q[i], tau) for i in range(3))
    EL = [sp.diff(sp.diff(L, sp.diff(q[i], tau)), tau) - sp.diff(L, q[i]) for i in range(3)]
    dal = [[sp.diff(a[j], q[i]) - sp.diff(a[i], q[j]) for j in range(3)] for i in range(3)]
    iq = [sum(dal[j][i] * sp.diff(q[j], tau) for j in range(3)) for i in range(3)]
    print("  A2 Euler-Lagrange of L = a_i(q) qdot^i minus (i_qdot d alpha)_i:",
          [sp.simplify(EL[i] - iq[i]) for i in range(3)])

    u = sp.Symbol("u", real=True)
    Ff = sp.Function("Fh")
    G_int = (p * Ff(p) - sp.Integral(Ff(u), (u, -sp.oo, p))) / m
    print("  A3 G = (p F - int_{-inf}^p F)/m has G_p = p F_p/m:",
          sp.simplify(sp.diff(G_int, p).doit() - p * sp.diff(Ff(p), p) / m))
    Wh = sp.diff(Ff(p), p)
    alphaX = sp.simplify(G_int * Wh - F.subs(F, Ff(p)) * p * Wh / m)
    print(f"     alpha_W(X_W) = W (G - p F/m) = {alphaX}")

    # A4: G = 0 (no streaming): d alpha = -dF ^ dx; a vector v with dx(v) = 0 and dF(v) = 0
    # is in the kernel.
    vt, vp = sp.symbols("v_t v_p")
    Fx = sp.Function("F0")(t, x, p)
    da = {"tx": -sp.diff(Fx, t), "tp": 0, "xp": sp.diff(Fx, p)}  # components of d(-F dx)
    v = {"t": vt, "x": 0, "p": vp}
    iv = [  # (i_v d alpha) components along dt, dx, dp
        -da["tx"] * v["x"] - da["tp"] * v["p"],
        da["tx"] * v["t"] - da["xp"] * v["p"],
        da["tp"] * v["t"] + da["xp"] * v["x"],
    ]
    sol = sp.solve([iv[1]], [vp], dict=True)
    print("  A4 G = 0: i_v d alpha = 0 with dx(v) = 0 gives v_p =", sol[0][vp],
          "; then dF(v) =", sp.simplify((sp.diff(Fx, t) * vt + sp.diff(Fx, p) * vp).subs(sol[0])))

    kap, aa = sp.symbols("kappa a", real=True)
    Wc = sp.Function("W")
    Fc = sp.Integral(Wc(u), (u, -sp.oo, p))
    Jc = -kap * (Fc.subs(p, p + aa) - Fc.subs(p, p - aa))
    rhs = sp.simplify(-sp.diff(Jc, p).doit())
    print(f"  A5 cosine basin: -d_p J_p with J_p = -kappa[F(p+a) - F(p-a)] = {rhs}")


# ======================================================================
# Part B: the cosine basin, a traced line and the action along it
# ======================================================================
def evolve(t_lo: float, t_hi: float, save_dt: float):
    m = hbar = k = 1.0
    V0, x0, p0, sg = 3.0, 1.8, 0.0, 0.55
    L = 32 * np.pi / k
    NX, r = 1024, 4
    a = hbar * k / 2
    dp = a / r
    NP = 161
    x = np.arange(NX) * L / NX - L / 2
    dx = L / NX
    p = (np.arange(NP) - NP // 2) * dp
    kap = (V0 / hbar * np.sin(k * x))[:, None]
    kx = 2j * np.pi * np.fft.fftfreq(NX, dx)[:, None]
    W = np.exp(-(x[:, None] - x0) ** 2 / (2 * sg ** 2)
               - 2 * sg ** 2 * (p[None, :] - p0) ** 2 / hbar ** 2) / (np.pi * hbar)

    def rhs(W):
        Wp = np.zeros_like(W)
        Wm = np.zeros_like(W)
        Wp[:, :-r] = W[:, r:]
        Wm[:, r:] = W[:, :-r]
        stream = np.fft.ifft(kx * np.fft.fft(p[None, :] / m * W, axis=0), axis=0).real
        return -stream + kap * (Wp - Wm)

    DT = 0.005
    stride = round(save_dt / DT)
    frames, ts = [], []
    n_end = round(t_hi / DT)
    for n in range(n_end + 1):
        if n * DT >= t_lo - 1e-12 and n % stride == 0:
            frames.append(W.copy())
            ts.append(n * DT)
        if n == n_end:
            break
        K1 = rhs(W); K2 = rhs(W + DT / 2 * K1); K3 = rhs(W + DT / 2 * K2); K4 = rhs(W + DT * K3)
        W = W + DT * (K1 + 2 * K2 + 2 * K3 + K4) / 6
    return dict(m=m, a=a, r=r, dp=dp, dx=dx, x=x, p=p, kap=kap[:, 0], ts=np.array(ts),
                W=np.array(frames))


def part_b() -> None:
    from scipy.integrate import solve_ivp
    from scipy.interpolate import RegularGridInterpolator
    banner("Part B: the cosine basin, the primitive built from a run, and its lines (numerical)")
    t0 = time.perf_counter()
    S = evolve(1.9, 2.3, 0.005)
    m, r, dp, x, p, kap = S["m"], S["r"], S["dp"], S["x"], S["p"], S["kap"]
    ts, Wf = S["ts"], S["W"]
    print(f"  lattice QLE (exact in p on p in (a/{r}) Z, spectral in x, RK4 dt = 0.005) to "
          f"t = {ts[-1]:.3f}; {len(ts)} frames kept; {time.perf_counter() - t0:.1f} s")

    # F and G at the cell centres (midpoint rule), J from the cosine kernel (A5)
    F = np.cumsum(Wf, axis=2) * dp - Wf * dp / 2
    G = np.cumsum(Wf * p / m, axis=2) * dp - Wf * p / m * dp / 2
    J = np.zeros_like(F)
    J[:, :, r:-r] = -kap[None, :, None] * (F[:, :, 2 * r:] - F[:, :, :-2 * r])

    # B1: alpha_W = G dt - F dx built from the run; its tx component -F_t - G_x against J_p
    dt = ts[1] - ts[0]
    Ft = (F[:-4] - 8 * F[1:-3] + 8 * F[3:-1] - F[4:]) / (12 * dt)        # 4th order, centre
    kx = 2j * np.pi * np.fft.fftfreq(len(x), x[1] - x[0])[None, :, None]
    Gx = np.fft.ifft(kx * np.fft.fft(G, axis=1), axis=1).real[2:-2]
    Jc = J[2:-2]
    inner = (slice(None), slice(None), slice(2 * r, -2 * r))
    res = (-Ft - Gx - Jc)[inner]
    print(f"  B1 (d alpha_W)_tx - (Omega_W)_tx = -F_t - G_x - J_p over the run, t in "
          f"[{ts[2]:.3f}, {ts[-3]:.3f}]: max {np.max(np.abs(res)):.2e} against max|J_p| "
          f"{np.max(np.abs(Jc[inner])):.2e}")
    print("     ((d alpha_W)_xp = W and (d alpha_W)_tp = -(p/m) W hold by construction)")

    # B2: the line through a birth, traced from Omega_W's field (W, pW/m, J_p) and from the
    #     kernel of d alpha_W, (W, pW/m, -F_t - G_x)
    tsc = ts[2:-2]
    ix = np.where((x > -0.5) & (x < 3.0))[0]
    jp = np.where((p > -2.0) & (p < 3.5))[0]
    sl = (slice(None), ix[:, None], jp[None, :])
    Wc = Wf[2:-2][sl]
    grid = (tsc, x[ix], p[jp])
    iW = RegularGridInterpolator(grid, Wc, method="cubic")
    iJ = RegularGridInterpolator(grid, Jc[sl], method="cubic")
    iJa = RegularGridInterpolator(grid, (-Ft - Gx)[sl], method="cubic")
    it = int(np.argmin(np.abs(tsc - 2.0)))
    w, j = Wc[it], Jc[sl][it]
    best = None
    for i in range(2, len(ix) - 2):
        for l in np.where(w[i, :-1] * w[i, 1:] < 0)[0]:
            f = -w[i, l] / (w[i, l + 1] - w[i, l])
            jj = (1 - f) * j[i, l] + f * j[i, l + 1]
            slope = (w[i, l + 1] - w[i, l]) / dp
            xi = x[ix][i]
            if jj * slope > 0 and 0.5 < xi < 2.0 and (best is None or jj * slope > best[0]):
                best = (jj * slope, xi, p[jp][l] + f * dp)
    seed = np.array([tsc[it], best[1], best[2]])
    print(f"  B2 seed on W = 0 at (t, x, p) = ({seed[0]:.3f}, {seed[1]:.4f}, {seed[2]:.4f}), "
          f"J_p dW/dp = {best[0]:.4f} > 0: a birth")

    def field(iJx):
        def vel(_s, z):
            w = iW(z)[0]
            v = np.array([w, z[2] * w / m, iJx(z)[0]])
            return v / max(np.linalg.norm(v), 1e-14)
        return vel

    sg = np.linspace(-0.25, 0.25, 501)
    curves = {}
    for name, iJx in (("Omega_W", iJ), ("ker d alpha_W", iJa)):
        pts = []
        for sgn in (-1, 1):
            sol = solve_ivp(field(iJx), (0, sgn * 0.25), seed, max_step=0.002,
                            rtol=1e-10, atol=1e-12, dense_output=True)
            ss = sg[sg < 0] if sgn < 0 else sg[sg >= 0]
            pts.append(sol.sol(np.abs(ss) * sgn if sgn > 0 else ss).T)
        curves[name] = np.vstack(pts)
    c1, c2 = curves["Omega_W"], curves["ker d alpha_W"]
    print(f"     line of Omega_W: t runs {c1[0, 0]:.4f} -> {c1[:, 0].min():.4f} (the fold) -> "
          f"{c1[-1, 0]:.4f}; p from {c1[0, 2]:.4f} to {c1[-1, 2]:.4f}")
    print(f"     max distance to the vortex line of alpha_W over arc length 0.5: "
          f"{np.max(np.linalg.norm(c1 - c2, axis=1)):.2e}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default="AB")
    args = ap.parse_args()
    if "A" in args.parts:
        part_a()
    if "B" in args.parts:
        part_b()


if __name__ == "__main__":
    main()
