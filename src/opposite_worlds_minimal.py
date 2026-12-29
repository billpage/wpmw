#!/usr/bin/env python3
"""
Step 32 in one page: worlds that own their clocks, moved by Newton and by pushes, in a double well.
The program of docs/supplement/pairs_of_worlds.md, section 6. It does what src/study_own_clocks.py does
(rule "own"), slower and shorter. NumPy only; hbar = m = 1; about a minute.

  PYTHONPATH=src python3 -u src/opposite_worlds_minimal.py
"""
import numpy as np

# the potential, and the wave function at the start
V  = lambda x: 0.32 * x * x + 3 * np.exp(-x * x / 0.72)
dV = lambda x: 0.64 * x - 3 * x / 0.36 * np.exp(-x * x / 0.72)
psi0 = lambda x: np.exp(-(x + 1.5) ** 2)

# lattices for looking up fields (no world sits on them), the partner packet, the exchange
KAPPA, DT = 4.0, 0.02
x  = -8 + 0.125 * np.arange(128);  dx = 0.125
p_ = 0.2 * np.arange(-64, 64);     dp = 0.2
s  = 2 * np.pi * np.fft.fftfreq(128, dp)
g  = lambda s, c=0.0: (2 / np.pi) ** 0.25 * np.exp(-s * s - 1j * c * s * s)      # width for KAPPA = 4
R  = V(x[:, None] + s) - V(x)[:, None] - dV(x)[:, None] * s - 0.5 * KAPPA * s * s
C  = 0.25 * KAPPA * DT             # chirp of the packet in the middle of a step


def amplitude(psi, c=0.0):
    """Phi(q, p) = int g(s) psi(q + s) e^{-ips} ds on the lattice, so that sum |Phi|^2 dx dp / 2 pi = 1."""
    k = 2 * np.pi * np.fft.fftfreq(len(x), dx)
    f = g(s, c) * np.fft.ifft(np.exp(1j * k[:, None] * s) * np.fft.fft(psi)[:, None], axis=0)
    F = np.fft.fftshift(np.fft.fft(f, axis=1), axes=1)
    return F / np.sqrt((abs(F) ** 2).sum() * dx * dp / (2 * np.pi))


def at(F, q, p, p0=p_[0]):
    """The value of a lattice field at the places (q, p) of the worlds."""
    a, b = (q - x[0]) / dx, np.clip((p - p0) / dp, 0, F.shape[1] - 1.001)
    i, j = a.astype(int), b.astype(int)
    a, b = a - i, b - j
    return (1 - a) * ((1 - b) * F[i, j] + b * F[i, j + 1]) + a * ((1 - b) * F[i + 1, j] + b * F[i + 1, j + 1])


def company(q, p, th, n, c=0.0):
    """The wave function that all worlds make together: one packet each, turned by its clock."""
    psi = np.zeros(len(x), complex)
    for k in np.array_split(np.arange(len(q)), len(q) // 2000 + 1):
        u = x[:, None] - q[k]
        psi += (np.exp(1j * th[k]) / np.sqrt(np.maximum(n[k], 1e-3 * n.max())) * np.conj(g(u, c)) * np.exp(1j * p[k] * u)).sum(1)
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
    F1 = np.fft.fftshift(np.fft.fft(np.exp(-1j * DT * R) * np.fft.ifft(np.fft.ifftshift(F0, axes=1), axis=1), axis=1), axes=1)
    # 4. pushes: at each q the worlds keep their order in momentum while the numbers go from |F0|^2 to |F1|^2
    cum = lambda F: np.insert(np.cumsum(abs(F) ** 2, axis=1) / (abs(F) ** 2).sum(1)[:, None], 0, 0, axis=1)
    edges, C0, C1 = p_[0] - dp / 2 + dp * np.arange(129), cum(F0), cum(F1)
    rank, i, a = at(C0, q, p, edges[0]), ((q - x[0]) / dx).astype(int), (q - x[0]) / dx % 1
    new = np.array([np.interp(r, (1 - b) * C1[k] + b * C1[k + 1], edges) for r, k, b in zip(rank, i, a)])
    # 5. the clock turns with the phase of the company, from the old place to the new one
    f0, f1 = at(F0, q, p), at(F1, q, new)
    th, n, p = th + np.angle(f1 * np.conj(f0)), abs(f1) ** 2, new
    # 6. the second half of 1, backwards
    p, th = p - 0.5 * DT * dV(q), th - 0.5 * DT * V(q)
    q, th = q + 0.5 * DT * p, th + 0.25 * DT * p * p
    return q, p, th, n


def exact(t):
    """Schroedinger's equation by diagonalisation, for the comparison only."""
    X = -8 + 0.03125 * np.arange(512)
    k = 2 * np.pi * np.fft.fftfreq(512, 0.03125)
    H = np.fft.ifft(0.5 * k[:, None] ** 2 * np.fft.fft(np.eye(512), axis=0), axis=0).real + np.diag(V(X))
    e, v = np.linalg.eigh(H)
    return ((v * np.exp(-1j * e * t)) @ (v.T @ psi0(X)))[::4]


if __name__ == "__main__":
    q, p, th, n = start(5000, np.random.default_rng(1))
    for i in range(1, 501):
        q, p, th, n = step(q, p, th, n)
        if i % 100 == 0:
            a, b = company(q, p, th, n), exact(i * DT)
            on_right = lambda f: (abs(f[x > 0]) ** 2).sum() / (abs(f) ** 2).sum()
            print(f"t = {i * DT:4.1f}: overlap with the exact state {abs(np.vdot(b, a)) ** 2 / np.vdot(a, a).real / np.vdot(b, b).real:.4f}; "
                  f"chance on the right {on_right(a):.4f}, exact {on_right(b):.4f}; worlds on the right {(q > 0).mean():.4f}")
