r"""
Worlds with clocks: the engine of step 32 (docs/analysis/opposite_worlds.md, labels OW).
hbar = m = 1. One particle on a line, potential V.

The amplitude Phi(q, p) of the worlds at position q and momentum p: |Phi|^2 is their density and
arg Phi their clock. Rule (Proposition OW4)

    (d_t + p d_q - V'(q) d_p) Phi = i [L - R_kappa(q, i d_p)] Phi ,   L = p^2/2 - V(q),
    R_kappa(q, s) = V(q + s) - V(q) - V'(q) s - kappa s^2/2 .

The state is kept as f(q, s), the Fourier transform of Phi in p: Phi(q, p) = int f(q, s) e^{-ips} ds.
For a pure state f(q, s) = g(s) psi(q + s), with g the partner packet, but nothing in the step uses
that. No Schroedinger equation is solved here.
"""
from __future__ import annotations

import numpy as np


class Clocks:
    """Worlds on a lattice q x p. kappa sets the partner; its packet has width (1/4 kappa)^(1/4)."""

    def __init__(self, V, dV, kappa=4.0, half=8.0, nq=640, dp=0.4, n_p=64, dt=0.02, width=None, cut=None):
        self.V, self.dV, self.kappa, self.dt, self.dp = V, dV, kappa, dt, dp
        self.dq = 2 * half / nq
        self.q = -half + self.dq * np.arange(nq)
        self.p = dp * (np.arange(n_p) - n_p // 2)
        self.s = 2 * np.pi * np.fft.fftfreq(n_p, dp)
        self.ds = 2 * np.pi / (n_p * dp)
        self.kq = 2 * np.pi * np.fft.fftfreq(nq, self.dq)
        self.width = (0.25 / kappa) ** 0.25 if width is None else width
        Q, s = self.q[:, None], self.s[None]
        self.newton = V(Q) + dV(Q) * s                     # the clock -V and Newton's shift of momentum
        self.R = V(Q + s) - V(Q) - dV(Q) * s - 0.5 * kappa * s * s
        if cut:                                            # a smooth cut where the partner packet is negligible
            self.R = self.R * np.exp(-(s / (cut * self.width)) ** 8)
        self.drift = np.exp(-1j * dt * (self.kq[:, None] * self.p[None] - 0.5 * self.p[None] ** 2))

    # between the two forms
    def to_p(self, f):
        return np.fft.fftshift(np.fft.fft(f, axis=1), axes=1)

    def to_s(self, F):
        return np.fft.ifft(np.fft.ifftshift(F, axes=1), axis=1)

    def norm2(self, f):
        return (abs(f) ** 2).sum() * self.dq * self.ds

    def packet(self, n=0):
        """Partner state number n (a level of p^2/2 + kappa s^2/2 when width is the default)."""
        u = self.s / (np.sqrt(2) * self.width)
        h = [np.ones_like(u), 2 * u, 4 * u * u - 2][n]
        g = h * np.exp(-u * u / 2)
        return g / np.sqrt((g * g).sum() * self.ds)

    def start(self, psi, n=0):
        f = self.packet(n)[None] * psi(self.q[:, None] + self.s[None]).astype(complex)
        return f / np.sqrt(self.norm2(f))

    def run(self, f, t, exchange=True, R=None, every=None, look=None):
        """Half exchange and Newton push, drift, half again. look(f) is called every `every`."""
        R = self.R if R is None else R
        e = np.exp(-0.5j * self.dt * (self.newton + (R if exchange else 0.0)))
        out, n = [], round(t / self.dt)
        for i in range(n):
            F = self.to_p(e * f)
            f = e * self.to_s(np.fft.ifft(self.drift * np.fft.fft(F, axis=0), axis=0))
            if look and (i + 1) % round(every / self.dt) == 0:
                out.append(look(f))
        return (f, np.array(out)) if look else f

    # what the state says
    def system(self, f):
        """g(x, s) = f(x - s, s), with x the true position: the sum over s of g g* is the density matrix."""
        return np.fft.ifft(np.exp(-1j * self.kq[:, None] * self.s[None]) * np.fft.fft(f, axis=0), axis=0)

    def right(self, f):
        """P(x > 0) for the true position x = q + s."""
        x = self.q[:, None] + self.s[None]
        return ((abs(f) ** 2) * ((x > 1e-9) + 0.5 * (abs(x) <= 1e-9))).sum() / (abs(f) ** 2).sum()

    def count_right(self, f):
        """Fraction of the worlds with q > 0."""
        a = (abs(f) ** 2).sum(1)
        return (a[self.q > 1e-9].sum() + 0.5 * a[abs(self.q) <= 1e-9].sum()) / a.sum()

    def purity(self, f):
        g = self.system(f)
        g = g / np.sqrt((abs(g) ** 2).sum())
        m = g.conj().T @ g
        return (abs(m) ** 2).sum()

    def fidelity(self, f, psi):
        """<psi| rho |psi> for psi given on the points q."""
        g = self.system(f)
        return (abs(psi.conj() @ g) ** 2).sum() / ((abs(psi) ** 2).sum() * (abs(g) ** 2).sum())

    def parity(self, f, X, P):
        """<Pi> about (X, P) from exactly opposite worlds only (Proposition OW6). X on the points q or
        half way between, P on the points p or half way between."""
        F = self.to_p(f)
        nq, n_p = F.shape
        j = (round(2 * (X - self.q[0]) / self.dq) - np.arange(nq)) % nq
        l = round(2 * (P - self.p[0]) / self.dp) - np.arange(n_p)
        ok = (l >= 0) & (l < n_p)
        turned = np.exp(2j * P * (self.q[:, None] - X)) * F[j][:, l[ok]]
        return (np.conj(F[:, ok]) * turned).sum().real / (abs(F) ** 2).sum()

    # exchange between groups of worlds
    def kernel(self):
        """c[q, k]: (R Phi)(p) = sum_k c_k(q) Phi(p - k dp)."""
        return np.fft.fft(self.R, axis=1) / len(self.p)

    def jump_rate(self, f, c=None):
        """Jumps per world per unit time, sum of max(J_ij, 0) over all pairs, and the net exchange."""
        F, c = self.to_p(f), self.kernel() if c is None else c
        gross, net = 0.0, 0.0
        for k in range(1, len(self.p)):
            J = 2 * np.imag(np.conj(F) * c[:, k][:, None] * np.roll(F, k, axis=1))
            gross += np.maximum(J, 0).sum()
            net = net + J
        n = (abs(F) ** 2).sum()
        return gross / n, np.maximum(net, 0).sum() / n


def counts_only(S, f, t, n_worlds, seed, every, look):
    """The rule with whole numbers of worlds: each site holds a count and one clock, nothing else. The
    count is rounded at random, without bias, after every step; the number in a column is kept to 1.
    dt dp / dq must be a whole number, so that the drift is a shift of the rows."""
    rng = np.random.default_rng(seed)
    a = S.dt * S.dp / S.dq
    assert abs(a - round(a)) < 1e-9
    row = np.rint(S.p / S.dp).astype(int) * round(a)
    idx = (np.arange(len(S.q))[:, None] - row[None]) % len(S.q)
    tick = np.exp(0.5j * S.dt * S.p ** 2)
    e, h = np.exp(-1j * S.dt * (S.newton + S.R)), np.exp(-0.5j * S.dt * (S.newton + S.R))
    F = S.to_p(f)
    F = F * np.sqrt((n_worlds or 1.0) / (abs(F) ** 2).sum())

    def whole(F):
        if not n_worlds:
            return F
        u = rng.random((len(F), 1))
        c = np.floor(np.cumsum(abs(F) ** 2, axis=1) + u)
        m = np.diff(np.concatenate([np.zeros_like(u), c], axis=1), axis=1)
        return np.sqrt(m) * np.exp(1j * np.angle(F))

    F = whole(S.to_p(h * S.to_s(whole(F))))
    out = []
    for i in range(round(t / S.dt)):
        F = np.take_along_axis(F, idx, axis=0) * tick
        if (i + 1) % round(every / S.dt) == 0:
            out.append(look(h * S.to_s(F)))
        F = whole(S.to_p(e * S.to_s(F)))
    return np.array(out), int((abs(F) > 0).sum())


def rounding_loss(n):
    """n - E sqrt(m n) for a count m = n rounded at random without bias: what one rounding takes from
    the amplitude along itself."""
    lo = np.floor(n)
    fr = n - lo
    return n - np.sqrt(n) * ((1 - fr) * np.sqrt(lo) + fr * np.sqrt(lo + 1))


def follow(S, f, t, n_worlds, reading, seed=0, every=5.0, keep=0, reach=8.0):
    """Follow single worlds while the amplitude runs. reading "push": a continuous push that keeps the
    order in momentum at each q; "jump": jumps p -> p + k dp at the rate max(J, 0)/|Phi|^2.
    Between exchanges a world moves by Newton. Returns rows (t, worlds right, |Phi|^2 right, distance of
    the q histograms, of the p histograms, each with its size from sampling alone, true P(x > 0)),
    a dictionary of measurements, and the kept paths."""
    rng = np.random.default_rng(seed)
    dt, dq, dp, nq, n_p, N = S.dt, S.dq, S.dp, len(S.q), len(S.p), n_worlds
    a = (abs(S.to_p(f)) ** 2).ravel()
    iq, ip = np.unravel_index(rng.choice(a.size, N, p=a / a.sum()), (nq, n_p))
    q, p = S.q[iq] + dq * (rng.random(N) - 0.5), S.p[ip] + dp * (rng.random(N) - 0.5)
    hN, hR = np.exp(-0.5j * dt * S.newton), np.exp(-0.5j * dt * S.R)
    edge = np.append(S.p - dp / 2, S.p[-1] + dp / 2)
    rows, paths, forces, cross, jumps = [], [], [], [], 0
    if reading == "jump":
        ks = np.array([k for k in range(-round(reach / dp), round(reach / dp) + 1) if k])
        c = S.kernel()[:, ks % n_p].T

    def cdf(F):
        n = np.cumsum(abs(F) ** 2, axis=1)
        n = np.concatenate([np.zeros((nq, 1)), n], axis=1)
        return n / n[:, -1:]

    def column(q):
        i = np.clip(np.floor((q - S.q[0]) / dq).astype(int), 0, nq - 2)
        return i, np.clip((q - S.q[0]) / dq - i, 0, 1)

    def value(F, q, p):
        i, u = column(q)
        w = np.clip((p - S.p[0]) / dp, 0, n_p - 1.001)
        j = w.astype(int)
        w = w - j
        return (1 - u) * ((1 - w) * F[i, j] + w * F[i, j + 1]) + u * ((1 - w) * F[i + 1, j] + w * F[i + 1, j + 1])

    for m in range(round(t / dt)):
        f = hN * f
        p = p - 0.5 * dt * S.dV(q)
        if reading == "push":
            C0 = cdf(S.to_p(f))
            f = hR * (hR * f)
            C1 = cdf(S.to_p(f))
            i, u = column(q)
            w = np.clip((p - edge[0]) / dp, 0, n_p - 0.001)
            j = w.astype(int)
            w = w - j
            r = (1 - u) * ((1 - w) * C0[i, j] + w * C0[i, j + 1]) + u * ((1 - w) * C0[i + 1, j] + w * C0[i + 1, j + 1])
            col = lambda j: (1 - u) * C1[i, j] + u * C1[i + 1, j]
            lo, hi = np.zeros(N, int), np.full(N, n_p)
            while (hi - lo > 1).any():
                mid = (lo + hi) // 2
                g = col(mid) <= r
                lo, hi = np.where(g, mid, lo), np.where(g, hi, mid)
            a, b = col(lo), col(lo + 1)
            new = edge[lo] + dp * np.clip((r - a) / np.maximum(b - a, 1e-300), 0, 1)
            forces.append((new - p) / dt)
            p = new
        else:
            f = hR * f
            F = S.to_p(f)
            F0 = value(F, q, p)
            i = np.clip(np.rint((q - S.q[0]) / dq).astype(int), 0, nq - 1)
            T = np.array([np.maximum(2 * np.imag(np.conj(value(F, q, p + k * dp)) * c[a][i] * F0), 0)
                          for a, k in enumerate(ks)])
            T /= np.maximum(abs(F0) ** 2, 1e-14 * abs(F).max() ** 2)
            total = T.sum(0)
            hit = rng.random(N) < 1 - np.exp(-total * dt)
            jumps += hit.sum()
            if hit.any():
                cs = np.cumsum(T[:, hit], axis=0)
                pick = (cs < (rng.random(hit.sum()) * cs[-1])[None]).sum(0)
                p[hit] += ks[np.minimum(pick, len(ks) - 1)] * dp
            f = hR * f
        f = hN * f
        p = p - 0.5 * dt * S.dV(q)
        f = S.to_s(np.fft.ifft(S.drift * np.fft.fft(S.to_p(f), axis=0), axis=0))
        old, q = q, q + dt * p
        up = (old < 0) != (q < 0)
        cross.extend(0.5 * p[up] ** 2 + S.V(0.0))
        if keep:
            paths.append((q[:keep].copy(), p[:keep].copy()))
        if (m + 1) % round(every / dt) == 0:
            G = abs(S.to_p(f)) ** 2
            G = G / G.sum()
            bq, bp = round(0.25 / dq), max(1, round(0.4 / dp))
            eq = S.q[0] - dq / 2 + dq * np.arange(0, nq + 1, bq)
            ep = S.p[0] - dp / 2 + dp * np.arange(0, n_p + 1, bp)
            row = [(m + 1) * dt, (q > 0).mean(), S.count_right(f)]
            for v, e, g in ((q, eq, G.sum(1)), (p, ep, G.sum(0))):
                g = g[:(len(e) - 1) * (bq if v is q else bp)].reshape(len(e) - 1, -1).sum(1)
                row += [abs(np.histogram(v, e)[0] / N - g).sum() / 2, np.sqrt(g * (1 - g) / N).sum() * 0.4]
            rows.append(row + [S.right(f)])
    info = dict(jumps=jumps / N / t, cross_min=min(cross, default=np.nan), cross_mean=np.mean(cross) if cross else np.nan)
    if forces:
        F = abs(np.array(forces))
        info["force"] = (np.median(F), np.quantile(F, 0.95))
    return np.array(rows), info, paths
