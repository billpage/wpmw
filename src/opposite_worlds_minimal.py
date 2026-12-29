#!/usr/bin/env python3
"""
Step 32 in short: worlds that own their clocks, moved by Newton and by pushes, in a double well.
This program is printed in full in docs/supplement/pairs_of_worlds.md, section 6; change both together.
It does what src/study_own_clocks.py does (rule "own"), slower and shorter. NumPy only; half a minute.

  PYTHONPATH=src python3 -u src/opposite_worlds_minimal.py
"""
import numpy as np
from numpy.fft import fft, ifft, fftfreq, fftshift, ifftshift

# the potential, its slope, and the wave function at the start (hbar = m = 1)
V    = lambda x: 0.32 * x * x + 3 * np.exp(-x * x / 0.72)
dV   = lambda x: 0.64 * x - 3 * x / 0.36 * np.exp(-x * x / 0.72)
psi0 = lambda x: np.exp(-(x + 1.5) ** 2)

# grids for looking things up (no world sits on them)
KAPPA, DT, dx, dp = 4.0, 0.02, 0.125, 0.2
x, p_ = -8 + dx * np.arange(128), dp * np.arange(-64, 64)
s = 2 * np.pi * fftfreq(128, dp)                      # the distance s = x - q, conjugate to p
C = 0.25 * KAPPA * DT                                 # chirp of the packet in mid-step
# the partner packet, and the exchange R_kappa(q, s) of OW4
g = lambda s, c=0.0: (2 / np.pi) ** 0.25 * np.exp(-s * s - 1j * c * s * s)
R = V(x[:, None] + s) - V(x)[:, None] - dV(x)[:, None] * s - 0.5 * KAPPA * s * s


def amplitude(psi, c=0.0):
    """OW3: Phi(q, p) = int g(s) psi(q + s) e^{-ips} ds, with sum |Phi|^2 dx dp / 2 pi = 1."""
    k = 2 * np.pi * fftfreq(len(x), dx)
    f = g(s, c) * ifft(np.exp(1j * k[:, None] * s) * fft(psi)[:, None], axis=0)
    F = fftshift(fft(f, axis=1), axes=1)
    return F / np.sqrt((abs(F) ** 2).sum() * dx * dp / (2 * np.pi))


def at(F, q, p, p0=p_[0]):
    """The value of a grid F at the places (q, p) of the worlds (linear interpolation)."""
    a, b = (q - x[0]) / dx, np.clip((p - p0) / dp, 0, F.shape[1] - 1.001)
    i, j = a.astype(int), b.astype(int)
    a, b = a - i, b - j
    return ((1 - a) * ((1 - b) * F[i, j] + b * F[i, j + 1])
            + a * ((1 - b) * F[i + 1, j] + b * F[i + 1, j + 1]))


def company(q, p, th, n, c=0.0):
    """OW11: the wave function of all worlds, one packet each, turned by its clock."""
    a = np.exp(1j * th) / np.sqrt(np.maximum(n, 1e-3 * n.max()))
    psi = np.zeros(len(x), complex)
    for k in np.array_split(np.arange(len(q)), len(q) // 2000 + 1):   # in portions
        u = x[:, None] - q[k]
        psi += (a[k] * np.conj(g(u, c)) * np.exp(1j * p[k] * u)).sum(1)
    return psi


def start(N, rng):
    """N worlds, drawn one by one from n = |Phi|^2, each with its clock set to arg Phi."""
    F = amplitude(psi0(x))
    w = (abs(F) ** 2).ravel()
    i, j = np.unravel_index(rng.choice(w.size, N, p=w / w.sum()), F.shape)
    q, p = x[i] + dx * (rng.random(N) - 0.5), p_[j] + dp * (rng.random(N) - 0.5)
    f = at(F, q, p)
    return q, p, np.angle(f), abs(f) ** 2


def step(q, p, th, n):
    # 1. every world for itself: Newton, and the clock at the rate L
    q, th = q + 0.5 * DT * p, th + 0.25 * DT * p * p
    p, th = p - 0.5 * DT * dV(q), th - 0.5 * DT * V(q)
    # 2. look at the company
    F0 = amplitude(company(q, p, th, n, C), C)
    # 3. contact: what the exchange makes of the amplitude in one step
    f = np.exp(-1j * DT * R) * ifft(ifftshift(F0, axes=1), axis=1)
    F1 = fftshift(fft(f, axis=1), axes=1)
    # 4. pushes: at each q the worlds keep their order in momentum
    #    while the numbers go from |F0|^2 to |F1|^2
    cum = lambda n: np.insert(np.cumsum(n, axis=1) / n.sum(1)[:, None], 0, 0, axis=1)
    C0, C1, edges = cum(abs(F0) ** 2), cum(abs(F1) ** 2), dp * (np.arange(129) - 64.5)
    rank, a = at(C0, q, p, edges[0]), (q - x[0]) / dx
    i, a = a.astype(int), a % 1
    new = np.array([np.interp(r, (1 - b) * C1[k] + b * C1[k + 1], edges)
                    for r, k, b in zip(rank, i, a)])
    # 5. the clock turns with the phase of the company, from the old place to the new
    f0, f1 = at(F0, q, p), at(F1, q, new)
    th, n, p = th + np.angle(f1 * np.conj(f0)), abs(f1) ** 2, new
    # 6. the second half of 1, backwards
    p, th = p - 0.5 * DT * dV(q), th - 0.5 * DT * V(q)
    q, th = q + 0.5 * DT * p, th + 0.25 * DT * p * p
    return q, p, th, n


def exact(t):
    """Schroedinger's equation by diagonalisation, for the comparison only."""
    X, k = -8 + 0.03125 * np.arange(512), 2 * np.pi * fftfreq(512, 0.03125)
    T = ifft(0.5 * k[:, None] ** 2 * fft(np.eye(512), axis=0), axis=0).real
    e, v = np.linalg.eigh(T + np.diag(V(X)))
    return ((v * np.exp(-1j * e * t)) @ (v.T @ psi0(X)))[::4]


if __name__ == "__main__":
    right = lambda f: (abs(f[x > 0]) ** 2).sum() / (abs(f) ** 2).sum()
    norm2 = lambda f: np.vdot(f, f).real
    q, p, th, n = start(5000, np.random.default_rng(1))
    for i in range(1, 501):
        q, p, th, n = step(q, p, th, n)
        if i % 100 == 0:
            a, b = company(q, p, th, n), exact(i * DT)
            overlap = abs(np.vdot(b, a)) ** 2 / norm2(a) / norm2(b)
            print(f"t = {i * DT:4.1f}: overlap with the exact state {overlap:.4f}; "
                  f"chance on the right {right(a):.4f}, exact {right(b):.4f}; "
                  f"worlds there {(q > 0).mean():.4f}")
