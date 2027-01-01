#!/usr/bin/env python3
"""
How the stiffness kappa of the partner affects the accuracy of a finite population of worlds (step 33, section 2).

The program is src/opposite_worlds_minimal.py (worlds with clocks of their own, nothing else stored) with the
partner packet made to depend on kappa.  The error is 1 - overlap of the company (OW11) with the exact state.
hbar = m = 1.

  A  at the start: N worlds drawn from the density, each with the right clock; three Gaussian states, each matched
     by a different kappa.
  B  after a run to t = 5 in the double well of step 32.

  PYTHONPATH=src python3 -u src/study_company_stiffness.py [--parts AB]
"""
import argparse

import numpy as np

import opposite_worlds_minimal as M

KAPPAS, SIZES, SEEDS = (0.25, 1.0, 4.0, 16.0), (1000, 4000, 16000), (1, 2, 3)


def set_stiffness(kap):
    """the partner packet (variance 1 / (2 sqrt(kappa))) and the exchange R_kappa"""
    var = 0.5 / np.sqrt(kap)
    M.KAPPA, M.C = kap, 0.25 * kap * M.DT
    M.g = lambda s, c=0.0: (2 * np.pi * var) ** -0.25 * np.exp(-s * s / (4 * var) - 1j * c * s * s)
    M.R = M.V(M.x[:, None] + M.s) - M.V(M.x)[:, None] - M.dV(M.x)[:, None] * M.s - 0.5 * kap * M.s * M.s


def error(psi, exact):
    return 1 - abs(np.vdot(exact, psi)) ** 2 / np.vdot(psi, psi).real / np.vdot(exact, exact).real


def table(title, one):
    print(title)
    print("    N      " + "".join(f"kappa = {k:<11g}" for k in KAPPAS))
    for N in SIZES:
        row = []
        for kap in KAPPAS:
            set_stiffness(kap)
            e = [one(N, seed) for seed in SEEDS]
            row.append(f"{np.mean(e):.4f} +- {np.std(e) / np.sqrt(len(e) - 1):.4f}   ")
        print(f"    {N:<7d}" + "".join(row))


def part_A():
    for a, best in ((0.5, 1), (1.0, 4), (2.0, 16)):
        psi = np.exp(-a * M.x ** 2).astype(complex)

        def one(N, seed):
            M.psi0 = lambda x: np.exp(-a * x * x)
            return error(M.company(*M.start(N, np.random.default_rng(seed))), psi)

        table(f"=== A: at the start, psi = exp(-{a:g} x^2), matched by kappa = {best} ===", one)


def part_B():
    M.psi0 = lambda x: np.exp(-(x + 1.5) ** 2)
    end = M.exact(5.0)                       # on -8 <= x < 8
    M.x = -12 + M.dx * np.arange(192)        # a wider grid: a soft partner spreads the worlds further

    def one(N, seed):
        z = M.start(N, np.random.default_rng(seed))
        for _ in range(250):
            z = M.step(*z)
        return error(M.company(*z)[32:160], end)

    table("=== B: double well, t = 5 ===", one)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", default="AB")
    ap.add_argument("--sizes", type=int, nargs="+", default=SIZES)
    args = ap.parse_args()
    parts, SIZES = args.parts, args.sizes
    if "A" in parts:
        part_A()
    if "B" in parts:
        part_B()
