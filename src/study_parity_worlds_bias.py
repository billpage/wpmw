r"""
Where the bias of reading B comes from (docs/supplement/signs_as_parities.md, open item
RP-SP2). Transmission of step 30's Gaussian barrier, hbar = m = 1.

  Set 1  no noise: a weighted lattice in place of random worlds. Varies, one at a time, the
         time step, the cell in position, the cell in momentum, and the lattice.
  Set 2  random worlds: many seeds, by number of worlds and size of cell. The bias is taken
         against the noise-free value for the same cells and step.

The cell is also the smoothing width, because the worlds are spread linearly over it.
One CSV row per case, written when it is done; cases already in the file are skipped, so a
stopped run can be started again.

  WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/study_parity_worlds_bias.py --sets T
  (T: timing; 1, 2: the sets; 3: smaller steps, an extension of set 1; S: summary; --jobs N)
"""
from __future__ import annotations

import argparse
import csv
import multiprocessing as mp
import os
import time

import numpy as np

from demo_signs_as_parities import BAR, barrier_exact
from wpmwlib.parity_worlds import ParityWorlds, fill, flux_kernel, lattice
from wpmwlib.wpmw_utils import output_path

FIELDS = ["set", "push", "hx", "hp", "dt", "reach", "size", "seed", "T", "worlds_per_n0",
          "floored", "sec"]
PUSH, FLIGHT = "whole", "remainder"        # what the push carries: the whole force or the rest


def one(case):
    """case = (set, push, hx, hp, dt, reach, size, seed). size: lattice points per 0.25 along x
    and per 0.0625 along p in set 1, N0 in set 2."""
    which, push, hx, hp, dt, reach, size, seed = case
    t0 = time.time()
    b0, w, L, s = BAR["b0"], BAR["w"], BAR["L"], BAR["s"]
    V = lambda x: b0 * np.exp(-x * x / (2 * w * w))
    dV = lambda x: -x / (w * w) * V(x)
    fl = push == FLIGHT
    box = ((-L, L), (-3.0, 3.0))
    xe = -L + hx * np.arange(round(2 * L / hx) + 1)
    pe = -3.0 + hp * np.arange(round(6.0 / hp) + 1)
    G = flux_kernel(V, dV, 0.5 * (xe[1:] + xe[:-1]), len(pe) - 1, hp, reach, fl)
    piW = lambda x, p: np.exp(-(x - BAR["x0"]) ** 2 / (2 * s * s) - 2 * s * s * (p - BAR["p0"]) ** 2)
    if which == 1:
        x, p, sg, wt, n0 = lattice(piW, L, 2.5, 0.25 / size, 0.0625 / size)
    else:
        n0, wt = float(size), None
        x, p, sg = fill(np.random.default_rng([seed, int(size), round(1e4 * hx), round(1e4 * hp)]),
                        piW, lambda x, p: abs(p) < 2.5, xe, pe, n0)
    run = ParityWorlds(x, p, sg, n0, (0, 0, 1, b0 if fl else 0, w), G, box, (hx, hp), "B",
                       period=L, weight=wt)
    run.run(BAR["t"], dt)
    T = (sg if wt is None else wt)[run.x > 0].sum() / n0
    return dict(zip(FIELDS, (*case, T, x.size / n0, run.count[1] / max(run.count[0], 1),
                             round(time.time() - t0, 1))))


def key(r):
    return tuple(str(r[f]) for f in FIELDS[:8])


def read(path):
    if not os.path.exists(path):
        return []
    with open(path) as f:
        return list(csv.DictReader(f))


def sweep(cases, jobs, path):
    done = {key(r) for r in read(path)}
    todo = [c for c in cases if tuple(map(str, c)) not in done]
    print(f"  {len(cases)} cases, {len(cases) - len(todo)} already done", flush=True)
    new = not os.path.exists(path)
    t0 = last = time.time()
    with open(path, "a", newline="") as f, mp.get_context("spawn").Pool(jobs) as pool:
        out = csv.DictWriter(f, FIELDS)
        if new:
            out.writeheader()
        for k, r in enumerate(pool.imap_unordered(one, todo), 1):
            out.writerow(r)
            f.flush()
            if r["set"] == 1 or time.time() - last > 60:
                last = time.time()
                print(f"  {k}/{len(todo)} [{last - t0:.0f} s] " + " ".join(f"{a}={r[a]}" for a in FIELDS), flush=True)


HX, HP, DT = 0.25, 0.0625, 0.02


def set1():
    c = []
    for push, reach in ((PUSH, 0.0), (FLIGHT, 20.0)):
        add = lambda hx=HX, hp=HP, dt=DT, r=reach, m=12: c.append((1, push, hx, hp, dt, r, m, 0))
        for dt in (0.04, 0.02, 0.01, 0.005):
            add(dt=dt)
        for hx in (0.125, 0.0625):
            add(hx=hx)
        for hp in (0.03125, 0.015625):
            add(hp=hp)
        for k in (2, 4):
            add(hx=HX / k, hp=HP / k)
        add(hx=HX / 4, hp=HP / 4, dt=0.01)
        add(m=6)
        add(m=24)
        add(hx=HX / 2, hp=HP / 2, m=24)
    for r in (10.0, 40.0):
        c.append((1, FLIGHT, HX, HP, DT, r, 12, 0))
        c.append((1, FLIGHT, HX / 2, HP / 2, DT, r, 12, 0))
    c.append((1, FLIGHT, HX / 4, HP / 4, 0.005, 20.0, 12, 0))
    return c


def set2():
    c = []
    for n0, seeds in ((1000, 960), (2000, 480), (4000, 240), (8000, 120), (16000, 60), (32000, 36)):
        c += [(2, PUSH, HX, HP, DT, 0.0, n0, s) for s in range(seeds)]
    for n0, seeds in ((4000, 240), (8000, 120), (16000, 60), (32000, 36)):
        c += [(2, PUSH, HX / 2, HP / 2, DT, 0.0, n0, s) for s in range(seeds)]
    return c


def set3():
    """Added after set 1: smaller steps with the classical force in flight, and a shorter reach."""
    m, f = (HX / 2, HP / 2), (HX / 4, HP / 4)
    return ([(1, FLIGHT, *f, 0.0025, 20.0, 12, 0), (1, FLIGHT, *m, 0.005, 20.0, 24, 0)]
            + [(1, FLIGHT, *m, dt, 20.0, 12, 0) for dt in (0.0025, 0.005, 0.01)]
            + [(1, FLIGHT, *f, dt, 10.0, 12, 0) for dt in (0.01, 0.02)])


def timing(jobs):
    for c in ((1, PUSH, HX, HP, DT, 0.0, 6, 0), (1, PUSH, HX, HP, DT, 0.0, 6, 0), (2, PUSH, HX, HP, DT, 0.0, 10000, 1),
              (2, PUSH, HX, HP, DT, 0.0, 10000, 1), (2, PUSH, HX / 2, HP / 2, DT, 0.0, 10000, 1)):
        r = one(c)
        print("  " + " ".join(f"{a}={r[a]}" for a in FIELDS), flush=True)
    for n in (6, 12):
        cases = [(2, PUSH, HX, HP, DT, 0.0, 10000, s) for s in range(10, 10 + 2 * n)]
        with mp.get_context("spawn").Pool(n) as pool:
            pool.map(one, cases[:n])
            t0 = time.time()
            pool.map(one, cases, chunksize=1)
            print(f"  {n} workers: {(time.time() - t0) / len(cases):.2f} s per run (N0 = 10000)", flush=True)


def summary(path):
    T0 = barrier_exact()[0]
    rows = read(path)
    print(f"  exact {T0:.4f}")
    ref = {}
    print("  Set 1, no noise: push, hx, hp, dt, reach, lattice: T, T - exact")
    for r in sorted((r for r in rows if r["set"] == "1"), key=lambda r: (r["push"], *(-float(r[a]) for a in ("hx", "hp", "dt")), float(r["reach"]), float(r["size"]))):
        T = float(r["T"])
        if r["push"] == PUSH and float(r["dt"]) == DT:
            k = (r["hx"], r["hp"])
            if k not in ref or int(r["size"]) > ref[k][0]:
                ref[k] = (int(r["size"]), T)
        print(f"    {r['push']:9s} {float(r['hx']):<7g} {float(r['hp']):<9g} {float(r['dt']):<6g} {float(r['reach']):<4g} {r['size']:>3s}: "
              f"{T:.4f} {T - T0:+.4f}")
    print("  Set 2, random worlds: hx, hp, N0, worlds per cell, runs: mean T, minus the noise-free value; spread of one run")
    groups = {}
    for r in rows:
        if r["set"] == "2":
            groups.setdefault((r["hx"], r["hp"], int(r["size"])), []).append(float(r["T"]))
    for (hx, hp, n0), T in sorted(groups.items(), key=lambda g: (-float(g[0][0]), g[0][2])):
        T = np.array(T)
        base = ref.get((hx, hp), (0, np.nan))[1]
        print(f"    {float(hx):<6g} {float(hp):<8g} {n0:6d} {n0 / np.pi * float(hx) * float(hp):7.1f} {T.size:4d}: {T.mean():.4f} +- "
              f"{T.std(ddof=1) / T.size ** .5:.4f}, {T.mean() - base:+.4f}; {T.std(ddof=1):.4f}")
    if len(groups) < 6:
        return
    K = sorted(groups)
    m = np.array([np.mean(groups[k]) for k in K])
    e = np.array([np.std(groups[k], ddof=1) / len(groups[k]) ** .5 for k in K])
    s = np.array([float(k[0]) * float(k[1]) / (HX * HP) for k in K])
    n = np.array([k[2] / np.pi * float(k[0]) * float(k[1]) for k in K])
    A = np.column_stack([np.ones_like(m), s, 1 / n]) / e[:, None]
    C = np.linalg.inv(A.T @ A)
    c = C @ A.T @ (m / e)
    d = [f"{a:.4f} +- {b:.4f}" for a, b in zip(c, np.sqrt(np.diag(C)))]
    print(f"  fit to set 2, T = T0 + a s + c/n (s: cell area, coarse = 1; n: worlds per cell): T0 = {d[0]}, a = {d[1]}, "
          f"c = {d[2]}; chi2 = {((A @ c - m / e) ** 2).sum():.1f} for {len(m) - 3}")
    x = np.array([m[i] - ref[(k[0], k[1])][1] for i, k in enumerate(K)])
    from scipy.optimize import curve_fit
    p, Cp = curve_fit(lambda n, c, a: c * n ** -a, n, x, p0=(0.13, 1.0), sigma=e, absolute_sigma=True)
    print(f"  excess over the noise-free value = c n^-a: c = {p[0]:.3f} +- {Cp[0, 0] ** .5:.3f}, a = {p[1]:.2f} +- {Cp[1, 1] ** .5:.2f}")
    f = lambda k: ref[(str(HX / k), str(HP / k))][1]
    print(f"  noise-free, cells to zero as the square of the width: {(4 * f(4) - f(2)) / 3:.4f} from the two finest")


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("--sets", default="123S")
    a.add_argument("--jobs", type=int, default=os.cpu_count())
    a = a.parse_args()
    path = str(output_path("parity_worlds_bias.csv"))
    t0 = time.time()
    if "T" in a.sets:
        timing(a.jobs)
    if "1" in a.sets:
        sweep(set1(), min(a.jobs, 6), path)
    if "2" in a.sets:
        sweep(set2(), a.jobs, path)
    if "3" in a.sets:
        sweep(set3(), min(a.jobs, 7), path)
    if "S" in a.sets:
        summary(path)
    print(f"[{time.time() - t0:.0f} s]")
