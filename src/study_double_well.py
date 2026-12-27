r"""
Readings A and B in a double well (step 31, docs/analysis/leaning_worlds.md, sections 6.2 and 7.2).
hbar = m = 1. V(x) = om^2 x^2/2 + b0 exp(-x^2/2w^2): a trap with a barrier in the middle. A
packet starts in the left well and tunnels to and fro. The trap force acts in flight (it has no
quantum part); the whole force of the barrier is carried by the push, counted from the worlds.

One .npz per run, written when it is done; runs already there are skipped.

  WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/study_double_well.py --sets N1S --jobs 12
  X: exact solution and Newton; D: no noise (weighted lattice), by depth of the background and
  rule for the density; N: no noise, by cell, step and lattice; T: timing; 1: random worlds,
  reading B; 2: random worlds, reading A; 3: reading A by size of cell; 4: the same
  with smaller steps; S: summary; M: errors of P(x > 0) over all times;
  G: three runs of each kind for the figure (minutes); F: the figure
"""
from __future__ import annotations

import argparse
import multiprocessing as mp
import os
import time

import numpy as np

from demo_signs_as_parities import well_levels, wigner_cells
from wpmwlib.parity_worlds import ParityWorlds, _flight, fill, flux_kernel, lattice
from wpmwlib.wpmw_utils import output_path

OM, B0, W, E_FILL = 0.8, 3.0, 0.6, 14.0
XM, PM = 7.0, 6.0                                       # box of cells
BE, PE = np.linspace(-XM, XM, 113), np.linspace(-PM, PM, 97)   # 0.125 x 0.125, for the comparison
T_END, SNAP = 120.0, np.arange(15.0, 121.0, 15.0)       # two periods; when W is compared
TIMES = np.arange(1, 241) * 0.5
V = lambda x: B0 * np.exp(-x * x / (2 * W * W))
dV = lambda x: -x / (W * W) * V(x)
full = lambda x: 0.5 * OM ** 2 * x * x + V(x)


def packet():
    """Centre and width of the start: the bottom of the left well, and its harmonic ground state."""
    g = np.linspace(0, 5, 500001)
    x0 = g[full(g).argmin()]
    h = 1e-3
    k2 = (full(x0 + h) + full(x0 - h) - 2 * full(x0)) / h ** 2
    return -x0, (1 / (4 * np.sqrt(k2))) ** 0.5


X0, S = packet()
piW = lambda x, p: np.exp(-(x - X0) ** 2 / (2 * S * S) - 2 * S * S * p * p)
inside = lambda x, p: 0.5 * p * p + 0.5 * OM ** 2 * x * x < E_FILL


def exact():
    """P(x > 0) at TIMES, int W over the comparison cells at SNAP, and the levels."""
    x, e, v = well_levels(full, 12.0, 1024)
    dx = x[1] - x[0]
    c = v.T @ np.exp(-(x - X0) ** 2 / (4 * S * S))
    c /= np.sqrt((c ** 2).sum())
    keep = c ** 2 > 1e-14
    e, v, c = e[keep], v[:, keep], c[keep]
    psi = lambda t: v @ (c * np.exp(-1j * e * t))
    right = np.array([(abs(psi(t)) ** 2)[x > 1e-9].sum() for t in TIMES])
    R = np.array([wigner_cells(x, psi(t) / np.sqrt(dx), BE, PE, 10.0) for t in SNAP])
    return right, R, e, c ** 2


def one(case):
    """case = (kind, reading, density, depth, hx, hp, dt, size, seed). kind "lattice": size points per
    side of a cell of 0.125 x 0.1; kind "worlds": size = number of worlds per unit area times pi / depth
    (N0). depth: density of the background in units of N0 2/h. The equations are linear in W, so a
    background of that depth is the engine at depth 1 with W/depth. Returns the time taken."""
    kind, reading, density, depth, hx, hp, dt, size, seed = case
    t0 = time.time()
    nx, n_p = 2 * round(XM / hx), 2 * round(PM / hp)
    xe, pe = np.linspace(-XM, XM, nx + 1), np.linspace(-PM, PM, n_p + 1)
    hx, hp = xe[1] - xe[0], pe[1] - pe[0]
    G = flux_kernel(V, dV, 0.5 * (xe[1:] + xe[:-1]), n_p, hp, 0.0, False, dt if reading == "A" else 0.0)
    start = lambda x, p: piW(x, p) / depth
    if kind == "lattice":
        x, p, sg, wt, n0 = lattice(start, XM, PM, 0.125 / size, 0.1 / size)
        k = inside(x, p)
        x, p, sg, wt = x[k], p[k], sg[k], wt[k]
    else:
        n0, wt = float(size * depth), None
        x, p, sg = fill(np.random.default_rng([seed, int(size), nx]), start, inside, xe, pe, n0)
    run = ParityWorlds(x, p, sg, n0, (OM ** 2, 0, 1, 0, 1), G, ((-XM, XM), (-PM, PM)), (hx, hp), reading,
                       seed=seed + 500_000, weight=wt, density=density)
    s = lambda: run.sg.astype(float) if wt is None else wt
    n1 = n0 / depth                                     # yes minus no = N0
    right, H, U, t = [], [], [], 0.0
    for u in TIMES:
        run.run(u - t, dt)
        t = u
        right.append(s()[run.x > 0].sum() / n1)
        if (abs(SNAP - u) < 1e-9).any():
            H.append(np.histogram2d(run.x, run.p, (BE, PE), weights=s())[0] / n1)
            A = np.histogram2d(run.x, run.p, (np.linspace(-3, 3, 25), np.linspace(-2, 2, 17)), weights=abs(s()))[0]
            U.append(A / (n0 / np.pi * 0.0625))         # filling, 1 = even, in patches of 0.25 x 0.25
    np.savez_compressed(name(case), right=right, H=np.array(H, np.float32), U=np.array(U), worlds=x.size / n1,
                        count=run.count / n1, sec=time.time() - t0)
    return time.time() - t0


def name(c):
    return str(output_path("double_well_%s_%s_%s_%g_%g_%g_%g_%g_%d.npz" % c))


def sweep(cases, jobs):
    todo = [c for c in cases if not os.path.exists(name(c))]
    print(f"  {len(cases)} cases, {len(cases) - len(todo)} already done", flush=True)
    t0 = last = time.time()
    with mp.get_context("spawn").Pool(jobs) as pool:
        for k, sec in enumerate(pool.imap_unordered(one, todo), 1):
            if time.time() - last > 60 or k == len(todo):
                last = time.time()
                print(f"  {k}/{len(todo)} [{last - t0:.0f} s; last run {sec:.0f} s]", flush=True)


C, F = (0.125, 0.1), (0.0625, 0.05)


def set_d():
    c = [("lattice", "B", "even", nu, *C, 0.02, 6, 0) for nu in (1, 1.5, 2, 4, 8)]
    c += [("lattice", "B", "counted", nu, *C, 0.02, 6, 0) for nu in (1, 2, 4)]
    return c + [("lattice", "B", "even", nu, *C, 0.02, 12, 0) for nu in (1, 2, 4)]


def set_n():
    """Step, cells and worlds per cell at depth 2 and 4. Cells F with lattice 12 have as many points
    per cell as cells C with lattice 6."""
    c = [("lattice", "B", r, 2, *C, 0.05, 6, 0) for r in ("even", "counted")]
    c += [("lattice", "B", r, 2, *F, 0.05, m, 0) for r in ("even", "counted") for m in (6, 12)]
    c += [("lattice", "B", "counted", 2, *C, 0.05, 12, 0), ("lattice", "B", "counted", 2, *F, 0.05, 18, 0)]
    return c + [("lattice", "B", "counted", 4, *F, 0.05, 12, 0)]


def set_1():
    c = []
    for rule, nu, sizes in (("even", 1, ((20000, 12),)), ("even", 2, ((10000, 24), (20000, 24), (40000, 16))),
                            ("counted", 2, ((10000, 24), (20000, 24), (40000, 16))), ("counted", 4, ((10000, 24), (20000, 16)))):
        c += [("worlds", "B", rule, nu, *C, 0.05, n0, s) for n0, k in sizes for s in range(k)]
    return c


def set_2():
    return [("worlds", "A", "even", 1, *C, 0.02, 20000, s) for s in range(8)]


def set_3():
    """Reading A by size of cell, 80 worlds per cell; then more worlds, and a smaller step."""
    c = [("worlds", "A", "even", 1, 0.125 * k, 0.1 * k, 0.02, round(20000 / k ** 2), s) for k in (0.25, 0.5, 2) for s in range(4)]
    c += [("worlds", "A", "even", 1, *F, 0.01, 80000, s) for s in range(4)]
    return c + [("worlds", "A", "even", 1, *C, 0.02, 80000, s) for s in range(4)] + set_2()[:4]


def set_4():
    """Added after set 3: steps small enough for the finer cells. The steepest force, 3.03, must move
    less than about half a cell of momentum per step, because a cell cannot exchange more worlds than
    it holds. At step 0.02 it moves 0.6, 1.2 and 2.4 cells of 0.1, 0.05 and 0.025."""
    c = [("worlds", "A", "even", 1, 0.03125, 0.025, dt, 320000, s) for dt in (0.005, 0.01) for s in range(3)]
    c += [("worlds", "A", "even", 1, *F, 0.005, 80000, s) for s in range(4)]
    return c + [("worlds", "A", "even", 1, *C, dt, 20000, s) for dt in (0.005, 0.01) for s in range(4)]


def newton(n=400_000):
    r = np.random.default_rng(1)
    x, p = X0 + S * r.normal(size=n), r.normal(size=n) / (2 * S)
    out, t = [], 0.0
    for u in TIMES:
        for _ in range(round((u - t) / 0.01)):
            _flight(x, p, 0.01, OM ** 2, 0.0, 1.0, B0, W, 0.0)
        t = u
        out.append((x > 0).mean())
    return np.array(out)


def part_x():
    right, R, e, c2 = exact()
    N = newton()
    print(f"  wells at x = -+{-X0:.3f}, barrier {B0 - full(X0):.3f} above them; packet width {S:.3f}")
    print(f"  levels above the bottom {np.round(e[:4] - full(X0), 4)}, weights {np.round(c2[:4], 4)}; "
          f"tunnelling period {2 * np.pi / (e[1] - e[0]):.2f}")
    print(f"  P(x > 0): exact between {right.min():.3f} and {right.max():.3f}; Newton between {N.min():.3f} and {N.max():.3f}")
    print(f"  inside the comparison box at the times of SNAP: {np.round(R.sum((1, 2)), 5)}")
    np.savez(output_path("double_well_exact.npz"), right=right, R=R, newton=N, times=TIMES, snap=SNAP)


def load(c):
    with np.load(name(c)) as z:
        return z["right"], z["H"].astype(float), float(z["worlds"]), z["count"], float(z["sec"])


def summary():
    if not os.path.exists(output_path("double_well_exact.npz")):
        part_x()
    z = np.load(output_path("double_well_exact.npz"))
    right, R, n2 = z["right"], z["R"], (z["R"] ** 2).sum((1, 2))
    idx = [np.flatnonzero(abs(TIMES - t) < 1e-9)[0] for t in SNAP]
    print("  at t =                              " + " ".join(f"{t:7.0f}" for t in SNAP))
    print("  P(x > 0) exact                      " + " ".join(f"{right[i]:7.4f}" for i in idx))
    print("  Newton                              " + " ".join(f"{z['newton'][i]:7.4f}" for i in idx))
    print("  no noise: P(x > 0) - exact; overlap with the exact W; largest h|W|/2 in a cell; unevenness of the filling (rms)")
    for c in set_d() + set_n():
        if os.path.exists(name(c)):
            r, H, wd, cnt, sec = load(c)
            U = np.load(name(c))["U"]
            print(f"    {c[2]}, depth {c[3]:g}, cells {c[4]:g} x {c[5]:g}, dt {c[6]:g}, lattice {c[7]} x {c[7]}: rms error of P "
                  f"{np.sqrt(((r - right) ** 2).mean()):.4f}, to t = 60 {np.sqrt(((r - right)[:120] ** 2).mean()):.4f}; "
                  f"floored {cnt[1] / cnt[0]:.0e} [{sec:.0f} s]")
            A = (BE[1] - BE[0]) * (PE[1] - PE[0])
            for row in (r[idx] - right[idx], (H * R).sum((1, 2)) / n2, np.pi * abs(H).max((1, 2)) / A, U.std((1, 2))):
                print(" " * 38 + " ".join(f"{a:+7.4f}" for a in row))
    print("  random worlds: mean P(x > 0) - exact, its standard error; overlap with the exact W; purity/exact, its error")
    done = [c for c in dict.fromkeys(set_1() + set_2() + set_3() + set_4()) if os.path.exists(name(c))]
    for g in sorted({c[:8] for c in done}):
        rr, HH = zip(*(load(c)[:2] for c in done if c[:8] == g))
        rr, HH = np.array(rr), np.array(HH)
        k = len(rr)
        m, er = rr.mean(0) - right, rr.std(0, ddof=1) / k ** 0.5
        print(f"    {g[1]}, {g[2]}, depth {g[3]:g}, {g[4]:g} x {g[5]:g}, dt {g[6]:g}, N0 {g[7]}, {g[3] * g[7] / np.pi * g[4] * g[5]:.0f} per cell, {k} runs   "
              f"spread of one run {rr.std(0, ddof=1)[idx].mean():.4f}")
        for row in (m[idx], er[idx], (HH * R).sum((2, 3)).mean(0) / n2):
            print(" " * 38 + " ".join(f"{a:+7.4f}" for a in row))
        gram = np.einsum("atij,btij->tab", HH, HH) / n2[:, None, None]
        off = lambda q: ((gram[np.ix_(range(len(n2)), q, q)].sum((1, 2)) - gram[:, q, q].sum(1)) / (len(q) * (len(q) - 1)))
        jk = np.array([off(np.delete(np.arange(k), i)) for i in range(k)])
        print(" " * 38 + " ".join(f"{a:+7.4f}" for a in off(np.arange(k))))
        print(" " * 38 + " ".join(f"{a:+7.4f}" for a in np.sqrt((k - 1) / k * ((jk - jk.mean(0)) ** 2).sum(0))), flush=True)


SHOWN = (("B1", ("worlds", "B", "even", 1, *C, 0.05, 20000)), ("B2", ("worlds", "B", "even", 2, *C, 0.05, 20000)),
         ("A", ("worlds", "A", "even", 1, *C, 0.02, 20000)))


def part_m():
    """Error of the mean of P(x > 0) over all 240 times."""
    right = np.load(output_path("double_well_exact.npz"))["right"]
    groups = {}
    for c in dict.fromkeys(set_1() + set_2() + set_3() + set_4()):
        if os.path.exists(name(c)):
            groups.setdefault(c[:8], []).append(load(c)[0])
    for g, R in groups.items():
        d = np.mean(R, 0) - right
        print(f"  {g[1]}, {g[2]}, depth {g[3]:g}, N0 {g[7]}, N0 x depth {g[3] * g[7]:g}, "
              f"cells {g[4]:g} x {g[5]:g}, dt {g[6]:g}, {len(R)} runs: "
              f"error of the mean of P: rms {np.sqrt((d ** 2).mean()):.4f}, largest {abs(d).max():.4f}")


def part_f():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from demo_signs_as_parities import GRID, INK, MUTED, NO, YES, save_fig, style
    style()
    z = np.load(output_path("double_well_exact.npz"))
    run = {lab: [load((*g, s))[0] for s in range(3)] for lab, g in SHOWN}
    d = dict(t=TIMES, exact=z["right"], newton=z["newton"], A=np.mean(run["A"], 0))
    fig, ax = plt.subplots(1, 2, figsize=(13.0, 4.2), constrained_layout=True, sharey=True)
    for a in ax:
        a.axhline(0, color=GRID, lw=1)
        a.axhline(1, color=GRID, lw=1)
        a.plot(d["t"], d["exact"], color=INK, lw=3.4, alpha=0.28)
        a.set(xlabel="time", xlim=(0, 120), ylim=(-0.5, 1.75))
    a = ax[0]
    for k in range(3):
        a.plot(TIMES, run["B1"][k], color=NO, lw=1.2, alpha=0.85, ls=("-", "--", ":")[k])
        a.plot(TIMES, run["B2"][k], color=YES, lw=1.3)
    a.set(ylabel="chance of being in the right well", title="(a) Reading B: permanent signs, bent paths")
    for x, c, w, al, lab in ((3, NO, 1.6, 1, "depth 1, three runs"), (45, YES, 2, 1, "depth 2, three runs"), (87, INK, 3.4, 0.28, "exact")):
        a.plot([x, x + 6], [1.6] * 2, color=c, lw=w, alpha=al)
        a.text(x + 8, 1.6, lab, color=INK, fontsize=9.5, va="center")
    a = ax[1]
    a.plot(d["t"], d["A"], color=NO, lw=1.8)
    a.plot(d["t"], d["newton"], color=MUTED, lw=1.5, ls="--")
    a.set_title("(b) Reading A: Newton's paths, signs exchanged")
    a.text(48, 0.6, "reading A, mean of 3", color=INK, fontsize=9.5)
    a.text(3, -0.14, "Newton alone", color=INK, fontsize=9.5)
    save_fig(fig, "signs_as_parities_double_well.png")


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--sets", default="XD")
    a.add_argument("--jobs", type=int, default=os.cpu_count())
    a = a.parse_args()
    t0 = time.time()
    if "X" in a.sets:
        part_x()
    if "T" in a.sets:
        c = ("worlds", "B", "even", 1, *C, 0.02, 5000, 999)
        print(f"  one run, N0 = 5000: {one(c):.0f} s")
        os.remove(name(c))
    if "D" in a.sets:
        sweep(set_d(), a.jobs)
    if "N" in a.sets:
        sweep(set_n(), min(a.jobs, 6))
    if "1" in a.sets:
        sweep(set_1(), a.jobs)
    if "2" in a.sets:
        sweep(set_2(), a.jobs)
    if "3" in a.sets:
        sweep(set_3(), a.jobs)
    if "4" in a.sets:
        sweep(set_4(), a.jobs)
    if "S" in a.sets:
        summary()
    if "G" in a.sets:
        sweep([(*g, s) for _, g in SHOWN for s in range(3)], a.jobs)
    if "M" in a.sets:
        part_m()
    if "F" in a.sets:
        part_f()
    print(f"[{time.time() - t0:.0f} s]")
