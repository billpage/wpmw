#!/usr/bin/env python3
r"""
A rate law in tau: why local turns need a sea.

Companion to docs/analysis/rate_law_in_tau.md (step 29, prefix RL), which takes
up open item LT-SP1 of step 28.

Model: the single-mode QLE term at a fixed position (the Raman-Nath limit), on
the momentum lattice p = j a, a = hbar k / 2:

    dW_j/dt = gamma (W_{j+1} - W_{j-1}),    gamma = V1 cos(k x) / hbar,

whose exact solution from W(0) = delta_{j,0} is W_j(t) = J_{-j}(2 gamma t).
gamma = 0.5, t in [0, 3], sites j = -25..25.

Parts
  A  (SymPy, exact)  the flux identity (chord transfers Phi = gamma W(mid)
     reproduce the lattice term); the Bessel solution; the Raman-Nath
     expansion (Jacobi-Anger); the lab-time birth process for the positon and
     negaton densities n+, n- closes on W; the Kolmogorov hazard of a
     backward piece; the mass-action expansion of the sea rule.
  B  (exact expectation)  rule (0): one rate per world, a local one-body
     rule (each positon reflected about an imagined parent at rate gamma).
  C  (Monte Carlo)  rule (a): directed worlds followed in tau, backward
     pieces turning with the Kolmogorov hazard computed from the solved
     forward fields (mean-field).
  D  (stochastic, tau-leaping on counts)  rule (c): a sea of hairpins of
     depth s = d N0 per site; an unpaired world and a hairpin at its own site
     interact at the mass-action rate gamma / s (a local two-body rule);
     contact recombination returns pairs to the sea. Error in W against d.
  E  (stochastic)  rule (c'): the same sea with catalyst-initiated events
     (rate gamma per unpaired world, a hairpin taken if one is present): the
     ladder's (S') kinetics. Error against d, and the fraction of events
     blocked by an empty sea.
  F  figure.

The finite statements (a rule with one rate per world moves a flux
proportional to the density at the departure point; the chord matrix, odd
with zero diagonal, is not the generator of a jump process; no pair of
one-body generators reproduces it) are proved in lean/Wpmw/RateLaw.lean.

Run:
    WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/demo_rate_law_in_tau.py
    (about a quarter of a minute; --parts A for the exact checks alone)
"""
from __future__ import annotations

import argparse
import time

import numpy as np

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from wpmwlib.wpmw_utils import output_path, docs_path

GAMMA, T_END, KMAX = 0.5, 3.0, 25
SITES = np.arange(-KMAX, KMAX + 1)
NS = SITES.size
J0 = KMAX                       # index of site 0
DEPTHS = (0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0, 100.0)
N0, SEEDS, DT = 100_000, 16, 1e-3


def banner(title: str) -> None:
    print("\n" + "=" * 72 + f"\n{title}\n" + "=" * 72, flush=True)


def save_fig(fig, name: str) -> None:
    fig.savefig(output_path(name), dpi=150, bbox_inches="tight")
    dp = docs_path(name)
    if dp:
        fig.savefig(dp, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  figure: {name}")


def exact_W(t: float, w0=None) -> np.ndarray:
    from scipy.special import jv
    if w0 is None:
        return np.array([jv(-j, 2 * GAMMA * t) for j in SITES])
    out = np.zeros(NS)
    for i, j in enumerate(SITES):
        out[i] = sum(jv(n, 2 * GAMMA * t) * w0[i + n]
                     for n in range(-NS, NS) if 0 <= i + n < NS)
    return out


def l1(a, b) -> float:
    return float(np.abs(a - b).sum())


# ======================================================================
# Part A
# ======================================================================
def part_a():
    import sympy as sp
    banner("Part A: exact statements (SymPy)")
    g, t = sp.symbols("gamma t", real=True)
    j = sp.Symbol("j", integer=True)
    Wb = sp.IndexedBase("W")
    # A1: flux identity. A transfer from j'+1 to j'-1 of flux gamma W_{j'}:
    # site j gains it when j = j'-1 (j' = j+1) and loses it when j = j'+1.
    Phi = lambda jp: g * Wb[jp]
    div = Phi(j + 1) - Phi(j - 1)
    print(f"  A1 chord transfers: gain - loss at j = {div};\n     minus the "
          f"lattice term: {sp.simplify(div - g * (Wb[j + 1] - Wb[j - 1]))}")
    # A2: Bessel solution
    Wj = lambda m: sp.besselj(-m, 2 * g * t)
    res = sp.simplify(sp.diff(Wj(j), t) - g * (Wj(j + 1) - Wj(j - 1)))
    print(f"  A2 W_j = J_(-j)(2 gamma t):\n     dW_j/dt - gamma (W_(j+1) - W_(j-1)) = {res}")
    # A3: Raman-Nath, Jacobi-Anger: exp(i z sin u) = sum_n J_n(z) exp(i n u)
    import mpmath as mp
    z, u = mp.mpf("1.7"), mp.mpf("0.6")
    lhs = mp.e ** (1j * z * mp.sin(u))
    rhs = mp.nsum(lambda n: mp.besselj(n, z) * mp.e ** (1j * n * u), [-60, 60])
    print(f"  A3 Jacobi-Anger at z = 1.7, u = 0.6: |difference| = {float(abs(lhs - rhs)):.1e}"
          "\n     (so W(x,p,t) = sum_n J_n(2 Gamma t) W0(x, p + n a) for V1 sin kx)")
    # A4: lab-time births close on W
    npl, nmi = sp.IndexedBase("n_p"), sp.IndexedBase("n_m")
    dnp = g * (npl[j + 1] + nmi[j - 1])
    dnm = g * (npl[j - 1] + nmi[j + 1])
    Wn = lambda m: npl[m] - nmi[m]
    print(f"  A4 births: d(n+ - n-)/dt - gamma (W_(j+1) - W_(j-1)) = "
          f"{sp.simplify(dnp - dnm - g * (Wn(j + 1) - Wn(j - 1)))}")
    print("     total unsigned d(sum n)/dt = 2 gamma sum n, so the negatons at T"
          f" number\n     (e^(2 gamma T) - 1)/2 = {(np.exp(2 * GAMMA * T_END) - 1) / 2:.4f}"
          " per initial world")
    # A5: Kolmogorov hazard of a backward piece (negaton) at site j
    print("  A5 hazard of a negaton at j being met (going back in t) by its birth:")
    print(f"     h = {dnm} / n_m[j]\n     (births of negatons at j over negatons at j)")
    # A6: mass-action sea rule
    s, dlt, Wm = sp.symbols("s delta W", real=True)
    flux = g / s * (s + dlt) * Wm
    print(f"  A6 mass-action flux (gamma/s) (s + delta) W = {sp.expand(flux)}:"
          "\n     exact when the sea at the site has depth s, bias delta/s otherwise")


# ======================================================================
# Part B: rule (0)
# ======================================================================
def part_b():
    from scipy.stats import poisson
    banner("Part B: rule (0), one rate per world (exact expectation)")
    ex = exact_W(T_END)
    m = np.zeros(NS)
    for n in range(0, KMAX // 2 + 1):
        m[J0 - 2 * n] += poisson.pmf(n, GAMMA * T_END)
    e0 = l1(m, ex)
    print(f"  each positon at j moves to j - 2 at rate gamma: mean W at t = {T_END:g}")
    print(f"  L1 error against the exact W = {e0:.4f} (the exact W has L1 norm "
          f"{np.abs(ex).sum():.4f},\n    minimum {ex.min():+.4f}; rule (0) never goes "
          "negative)")
    return m, e0


# ======================================================================
# Part C: rule (a), directed worlds in tau with the Kolmogorov hazard
# ======================================================================
def forward_fields(w0p, tgrid):
    """n+ and n- of the lab-time birth process (no recombination)."""
    from scipy.linalg import expm
    L = np.zeros((2 * NS, 2 * NS))
    for i in range(NS):
        if i + 1 < NS:
            L[i, i + 1] += GAMMA            # n+_j <- n+_{j+1}
            L[NS + i, NS + i + 1] += GAMMA  # n-_j <- n-_{j+1}
        if i - 1 >= 0:
            L[i, NS + i - 1] += GAMMA       # n+_j <- n-_{j-1}
            L[NS + i, i - 1] += GAMMA       # n-_j <- n+_{j-1}
    v0 = np.concatenate([w0p, np.zeros(NS)])
    out = np.array([expm(L * tt) @ v0 for tt in tgrid])
    return out[:, :NS], out[:, NS:]


def hazard(npl, nmi):
    num = np.zeros_like(nmi)
    num[:, 1:] += npl[:, :-1]               # n+_{j-1}
    num[:, :-1] += nmi[:, 1:]               # n-_{j+1}
    with np.errstate(divide="ignore", invalid="ignore"):
        h = np.where(nmi > 1e-300, GAMMA * num / nmi, 0.0)
    return h


def part_c(rng):
    from scipy.integrate import cumulative_trapezoid
    banner("Part C: rule (a), directed worlds in tau with the Kolmogorov hazard")
    tg = np.concatenate([[0.0], np.geomspace(1e-9, 1e-2, 800),
                         np.linspace(1e-2, T_END, 4000)[1:]])
    w0 = (SITES == 0).astype(float)
    npl, nmi = forward_fields(w0, tg)
    h = hazard(npl, nmi)
    Mneg = nmi[-1].sum()
    print(f"  negatons at T per initial world: {Mneg:.4f}")
    # cumulative hazard from T backward: Lam(t) = int_t^T h
    Lam = np.zeros_like(h)
    for i in range(NS):
        c = cumulative_trapezoid(h[1:, i], tg[1:], initial=0.0)
        Lam[1:, i] = c[-1] - c
        Lam[0, i] = np.inf
    print(f"  cumulative hazard at t = 1e-9 (must diverge, so every negaton was born):"
          f"\n    min over occupied sites {Lam[1, nmi[-1] > 1e-12].min():.1f}")
    # mean-field marker: the same site and time, another initial state
    w0b = np.zeros(NS); w0b[J0] = 0.5; w0b[J0 + 2] = 0.5
    npb, nmb = forward_fields(w0b, tg)
    hb = hazard(npb, nmb)
    it = np.searchsorted(tg, 0.5)
    print(f"  hazard at t = 0.5, j = 1: {h[it, J0 + 1]:.4f} for W0 = delta_0; "
          f"{hb[it, J0 + 1]:.4f} for W0 = (delta_0 + delta_2)/2\n    (same V, same "
          "point, different rate: the hazard is a functional of the state)")
    pk = nmi[-1] / Mneg
    results = {}
    for L in (10_000, 100_000, 1_000_000):
        ks = rng.choice(NS, size=L, p=pk)
        E = rng.exponential(1.0, L)
        tt = np.empty(L)
        for i in np.unique(ks):
            sel = ks == i
            lam = Lam[1:, i][::-1]               # increasing as t decreases
            tr = tg[1:][::-1]
            tt[sel] = np.interp(E[sel], lam, tr)
        # branch: positon parent at j-1 (out j-2) or negaton parent at j+1 (out j+2)
        ii = np.clip(np.searchsorted(tg, tt), 1, len(tg) - 1)
        a_ = npl[ii, np.clip(ks - 1, 0, NS - 1)] * (ks - 1 >= 0)
        b_ = nmi[ii, np.clip(ks + 1, 0, NS - 1)] * (ks + 1 < NS)
        ppos = a_ / (a_ + b_)
        out = np.where(rng.random(L) < ppos, ks - 2, ks + 2)
        est = {}
        for te in (1.0, 2.0, T_END):
            on = tt < te
            w = w0.copy()
            np.add.at(w, out[on & (out >= 0) & (out < NS)], Mneg / L)
            np.add.at(w, ks[on], -Mneg / L)
            est[te] = w
        errs = {te: l1(est[te], exact_W(te)) for te in est}
        results[L] = (est, errs, tt)
        print(f"  L = {L:>9,d} loops: L1 error at t = 1, 2, 3: "
              + ", ".join(f"{errs[te]:.4f}" for te in (1.0, 2.0, T_END))
              + f";\n    turn time: median {np.median(tt):.3f}, min {tt.min():.1e}")
    # bias check: the mean of independent runs of 10^6 loops
    reps = []
    for _ in range(6):
        ks = rng.choice(NS, size=1_000_000, p=pk)
        E = rng.exponential(1.0, ks.size)
        tt = np.empty(ks.size)
        for i in np.unique(ks):
            sel = ks == i
            tt[sel] = np.interp(E[sel], Lam[1:, i][::-1], tg[1:][::-1])
        ii = np.clip(np.searchsorted(tg, tt), 1, len(tg) - 1)
        a_ = npl[ii, np.clip(ks - 1, 0, NS - 1)] * (ks - 1 >= 0)
        b_ = nmi[ii, np.clip(ks + 1, 0, NS - 1)] * (ks + 1 < NS)
        out = np.where(rng.random(ks.size) < a_ / (a_ + b_), ks - 2, ks + 2)
        w = w0.copy()
        np.add.at(w, out[(out >= 0) & (out < NS)], Mneg / ks.size)
        np.add.at(w, ks, -Mneg / ks.size)
        reps.append(w)
    ex = exact_W(T_END)
    single = np.mean([l1(w, ex) for w in reps])
    pooled = l1(np.mean(reps, 0), ex)
    print(f"  6 more runs of 10^6 loops at t = 3: mean single-run L1 {single:.4f},"
          f" L1 of their mean {pooled:.4f};\n    ratio {single / pooled:.2f} "
          "(pure noise gives about 6^(1/2) = 2.45)")
    return results, (tg, h, nmi)


# ======================================================================
# Parts D and E: the sea
# ======================================================================
def run_sea(d, rng, kinetics="mass", infinite=False):
    s = float(d * N0)
    Up = np.zeros((SEEDS, NS)); Um = np.zeros((SEEDS, NS))
    H = np.full((SEEDS, NS), s)
    Up[:, J0] = N0
    dev, blocked, requested, deficit = 0.0, 0.0, 0.0, 0.0
    for _ in range(int(round(T_END / DT))):
        if kinetics == "mass":
            f = 1.0 if infinite else H / s
        else:
            f = 1.0
        Ep = rng.poisson(GAMMA * f * Up * DT).astype(float)
        Em = rng.poisson(GAMMA * f * Um * DT).astype(float)
        if not infinite:
            tot = Ep + Em
            requested += tot.sum()
            over = tot > H
            if over.any():
                blocked += float((tot - H)[over].sum())
                sc = np.where(over, H / np.maximum(tot, 1.0), 1.0)
                Ep, Em = np.floor(Ep * sc), np.floor(Em * sc)
            H -= Ep + Em
        # catalyst positon at j: + at j-1, - at j+1; negaton: - at j-1, + at j+1
        Up[:, :-1] += Ep[:, 1:]; Um[:, 1:] += Ep[:, :-1]
        Um[:, :-1] += Em[:, 1:]; Up[:, 1:] += Em[:, :-1]
        R = np.minimum(Up, Um); Up -= R; Um -= R
        if not infinite:
            deficit = max(deficit, float((s - H).max()))
            H += R
            dev = max(dev, float(np.abs(H / s - 1.0).max()))
    W = (Up - Um) / N0
    run_sea.deficit = deficit / N0
    return W, dev, blocked / max(requested, 1.0)


def part_de(rng):
    banner("Part D: rule (c), a sea of hairpins with a mass-action two-body rule")
    ex = exact_W(T_END)
    print(f"  N0 = {N0:,d} initial worlds, {SEEDS} seeds, tau-leaping dt = {DT:g};"
          "\n    depth s = d N0 hairpins per site")
    W, _, _ = run_sea(1.0, rng, infinite=True)
    floor_bias, floor_seed = l1(W.mean(0), ex), float(np.mean([l1(w, ex) for w in W]))
    print(f"  d = infinity (rate gamma W exactly): bias {floor_bias:.4f}, "
          f"per-seed {floor_seed:.4f}  (step size and noise)")
    mass = []
    for d in DEPTHS:
        W, dev, _ = run_sea(d, rng)
        b, ps = l1(W.mean(0), ex), float(np.mean([l1(w, ex) for w in W]))
        mass.append((d, b, ps, dev, W.mean(0)))
        print(f"  d = {d:>6g}: bias L1 {b:.4f}, per-seed L1 {ps:.4f}, "
              f"max |H/s - 1| {dev:.4f}")
    ds = np.array([m[0] for m in mass]); bs = np.array([m[1] for m in mass])
    sel = (ds >= 1) & (ds <= 30)
    slope = np.polyfit(np.log(ds[sel]), np.log(bs[sel] - floor_bias), 1)[0]
    print(f"  slope of log(bias - floor) against log d for 1 <= d <= 30: {slope:.3f}")
    banner("Part E: rule (c'), the same sea with catalyst-initiated events")
    run_sea(1000.0, rng, kinetics="catalyst")
    dstar = run_sea.deficit
    print(f"  depth the run needs: deepest deficit of any site, any seed, at d = 1000:"
          f"\n    d* = {dstar:.3f}")
    cat = []
    for d in DEPTHS:
        W, _, fb = run_sea(d, rng, kinetics="catalyst")
        b = l1(W.mean(0), ex)
        cat.append((d, b, fb))
        print(f"  d = {d:>6g}: bias L1 {b:.4f}, events blocked by an empty sea "
              f"{fb:.2e}")
    return dict(floor=(floor_bias, floor_seed), mass=mass, cat=cat, slope=slope,
                dstar=dstar)


# ======================================================================
# Part F: figure
# ======================================================================
def part_f(m0, e0, resa, fields, sea):
    banner("Part F: figure")
    ex = exact_W(T_END)
    fig, axs = plt.subplots(1, 3, figsize=(16, 4.6),
                            gridspec_kw={"width_ratios": [1.2, 1.1, 1.0]})
    ax = axs[0]
    js = SITES
    ax.bar(js, ex, width=0.8, color="0.8", label="exact, J_(-j)(2 gamma t)")
    ax.plot(js, m0, "s", color="0.3", ms=4, label="rule (0), one rate per world")
    est = resa[1_000_000][0][T_END]
    ax.plot(js, est, "o", color="#c0392b", ms=4, mfc="none",
            label="rule (a), tau with the Kolmogorov hazard")
    for d, col in ((1.0, "#7fb3e6"), (30.0, "#2c6fbb")):
        Wm = [m[4] for m in sea["mass"] if m[0] == d][0]
        ax.plot(js, Wm, "^", color=col, ms=4, label=f"rule (c), sea depth d = {d:g}")
    ax.set_xlim(-10, 10)
    ax.set_xlabel("momentum site j (p = j a)")
    ax.set_ylabel(f"W_j at t = {T_END:g}")
    ax.set_title("(a) the three rules against the exact W", fontsize=10)
    ax.legend(fontsize=7.5, loc="lower left")
    ax = axs[1]
    ds = np.array([m[0] for m in sea["mass"]])
    ax.loglog(ds, [m[1] for m in sea["mass"]], "o-", color="#2c6fbb",
              label="rule (c), mass action: bias")
    ax.loglog(ds, [m[2] for m in sea["mass"]], "o:", color="#2c6fbb", mfc="none",
              label="rule (c): one seed")
    cb = np.array([max(c[1], 1e-4) for c in sea["cat"]])
    ax.loglog(ds, cb, "s-", color="#1a9850", label="rule (c'), catalyst-initiated: bias")
    ax.axhline(sea["floor"][0], color="0.5", ls="--", lw=0.8,
               label="d = infinity (step size)")
    ax.axhline(e0, color="0.3", ls="-.", lw=0.8, label="rule (0)")
    ax.axhline(resa[1_000_000][1][T_END], color="#c0392b", ls=":", lw=1,
               label="rule (a), 10^6 loops")
    gx = np.array([1, 100.0])
    ax.loglog(gx, 0.9 * gx ** -1.0, color="k", lw=0.6)
    ax.text(10, 0.12, "slope -1", fontsize=8)
    ax.set_xlabel("sea depth d = s / N0 (hairpins per site per world)")
    ax.set_ylabel(f"L1 error in W at t = {T_END:g}")
    ax.set_title("(b) error against the depth of the sea", fontsize=10)
    ax.axvline(sea["dstar"], color="#1a9850", ls=":", lw=0.8)
    ax.text(sea["dstar"] * 1.1, 2e-3 * 4, "d*", color="#1a9850", fontsize=8)
    ax.legend(fontsize=7, loc="upper right", bbox_to_anchor=(1.0, 0.92))
    ax = axs[2]
    tg, h, nmi = fields
    occ = nmi[-1] > 1e-8
    jj = SITES[occ]
    hh = np.where(nmi[1:, occ] > 1e-12, h[1:, occ], np.nan)
    pc = ax.pcolormesh(jj, tg[1:], np.log10(hh), shading="nearest", cmap="viridis",
                       vmin=-1.5, vmax=2.5, rasterized=True)
    ax.set_yscale("log")
    ax.set_ylim(1e-3, T_END)
    ax.set_xlim(-8, 8)
    ax.set_xlabel("site j")
    ax.set_ylabel("t")
    fig.colorbar(pc, ax=ax, label="log10 h(t, j)")
    ax.set_title("(c) the hazard a backward world needs, rule (a)", fontsize=10)
    fig.tight_layout()
    save_fig(fig, "rate_law_in_tau.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default="ABCDEF")
    ap.add_argument("--seed", type=int, default=20261210)
    args = ap.parse_args()
    t0 = time.time()
    rng = np.random.default_rng(args.seed)
    if "A" in args.parts:
        part_a()
    if any(c in args.parts for c in "BCDEF"):
        m0, e0 = part_b()
        resa, fields = part_c(rng)
        sea = part_de(rng)
        if "F" in args.parts:
            part_f(m0, e0, resa, fields, sea)
    print(f"\ndone in {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
