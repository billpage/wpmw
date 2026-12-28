#!/usr/bin/env python3
r"""
Who owns the clock? (step 32, docs/analysis/opposite_worlds.md, section 16, OW11 to OW14.)  hbar = m = 1.

Every world is alone: it has its own position q, momentum p and clock th, and shares nothing. The only
wave is the one that the worlds make together, and it is made afresh from them at every step,

    psi^(x) = sum_k w_k e^{i th_k} g(x - q_k) e^{i p_k (x - q_k)} ,   w_k = 1/|Phi(q_k, p_k)| ,

where g is the partner packet and Phi the amplitude of psi^ itself: each world adds a packet of the size of
a cell h, turned by its clock. That is what a world "sees" of its company. psi^ is never evolved from one
step to the next. The exact solution is used only for the start and for the comparison.

Rules for the exchange (Proposition OW9 of step 32) and for the clock:
  own     pushes; each clock follows its own path and is never reset
  adopt   jumps; a world that has jumped takes the reading of its new company
  keep    jumps; it keeps its own reading
  kick    jumps; it keeps its own reading plus the phase of the exchange, arg r - pi/2
  gam     (with any rule) clocks also fall into step with their company, d' = -gam sin d; inf: at once
The double well of step 31 (src/study_double_well.py).

  WPMW_OUTPUT=<dir> PYTHONPATH=src python3 -u src/study_own_clocks.py --sets CSNJ --threads 12
  C: convergence in the number of worlds and the step, two tunnelling periods; S: seeds;
  N: clocks that start with errors; E: the same against fewer worlds with right clocks (OW13);
  J: jumps, and how fast clocks must fall into step; A: how far out of step those who jump arrive;
  R: a particle on a ring, with whom one has to be in step; F: figures (about ten minutes on two threads)
"""
from __future__ import annotations

import argparse
import time

import numpy as np
from numba import njit, prange, set_num_threads

import study_double_well as dw
from demo_signs_as_parities import schroedinger
from wpmwlib.opposite_worlds import Clocks
from wpmwlib.wpmw_utils import output_path

V, dV = dw.full, lambda x: dw.OM ** 2 * x + dw.dV(x)
PSI = lambda x: np.exp(-(x - dw.X0) ** 2 / (4 * dw.S ** 2))


@njit(parallel=True, fastmath=True)
def deposit(q, p, a, x0, dx, nx, sg, chirp, nt):
    """sum_k a_k conj(g(x - q_k)) e^{i p_k (x - q_k)} on the points x, g = exp(-s^2/4 sg^2 - i chirp s^2)."""
    H = int(4.6 * sg / dx) + 1
    out = np.zeros((nt, nx), np.complex128)
    N = len(q)
    for t in prange(nt):
        for k in range(t * N // nt, (t + 1) * N // nt):
            i0 = int(np.floor((q[k] - x0) / dx)) - H
            u = x0 + i0 * dx - q[k]
            e, st = a[k] * np.exp(1j * p[k] * u), np.exp(1j * p[k] * dx)
            for m in range(2 * H + 2):
                if 0 <= i0 + m < nx:
                    out[t, i0 + m] += e * np.exp(-u * u / (4 * sg * sg) + 1j * chirp * u * u)
                e *= st
                u += dx
    return out


@njit
def _cell(y, y0, h, n):
    a = min(max((y - y0) / h, 0.0), n - 1.001)
    return int(a), a - int(a)


@njit
def _at(F, i, a, j, b):
    return (1 - a) * ((1 - b) * F[i, j] + b * F[i, j + 1]) + a * ((1 - b) * F[i + 1, j] + b * F[i + 1, j + 1])


@njit(parallel=True)
def value(F, q, p, q0, dq, p0, dp):
    out = np.empty(len(q), F.dtype)
    for k in prange(len(q)):
        i, a = _cell(q[k], q0, dq, F.shape[0])
        j, b = _cell(p[k], p0, dp, F.shape[1])
        out[k] = _at(F, i, a, j, b)
    return out


@njit(parallel=True)
def push(C0, C1, q, p, q0, dq, e0, dp):
    """New momenta: the worlds at one q keep their order while the column goes from C0 to C1 (cumulative)."""
    out = np.empty(len(q))
    for k in prange(len(q)):
        i, a = _cell(q[k], q0, dq, C0.shape[0])
        j, b = _cell(p[k], e0, dp, C0.shape[1])
        r = _at(C0, i, a, j, b)
        lo, hi = 0, C0.shape[1] - 1
        while hi - lo > 1:
            m = (lo + hi) // 2
            if (1 - a) * C1[i, m] + a * C1[i + 1, m] <= r:
                lo = m
            else:
                hi = m
        A, B = (1 - a) * C1[i, lo] + a * C1[i + 1, lo], (1 - a) * C1[i, lo + 1] + a * C1[i + 1, lo + 1]
        out[k] = e0 + dp * (lo + min(max((r - A) / max(B - A, 1e-300), 0.0), 1.0))
    return out


@njit(parallel=True)
def jump(F, c, ks, q, p, q0, dq, p0, dp, dt, u1, u2):
    """Jumps p -> p + k dp at the rate max(J, 0)/|Phi|^2, and the phase arg r - pi/2 of each jump."""
    new, ph, K = p.copy(), np.zeros(len(q)), len(ks)
    top = (F.real ** 2 + F.imag ** 2).max()
    for k in prange(len(q)):
        i, a = _cell(q[k], q0, dq, F.shape[0])
        ic, w, tot = i + (a > 0.5), np.empty(K), 0.0
        j, b = _cell(p[k], p0, dp, F.shape[1])
        f0 = _at(F, i, a, j, b)
        m = max(abs(f0) ** 2, 1e-12 * top)
        for l in range(K):
            j, b = _cell(p[k] + ks[l] * dp, p0, dp, F.shape[1])
            tot += max(2 * (np.conj(_at(F, i, a, j, b)) * c[ic, l] * f0).imag, 0.0) / m
            w[l] = tot
        if u1[k] < 1 - np.exp(-tot * dt):
            l = 0
            while l < K - 1 and w[l] < u2[k] * tot:
                l += 1
            new[k] = p[k] + ks[l] * dp
            ph[k] = np.angle(c[ic, l]) - np.pi / 2
    return new, ph


def run(N, T=60.0, dt=0.01, rule="own", gam=0.0, noise=0.0, seed=1, every=5.0, kappa=4.0, nq=256, dp=0.2, floor=1e-3, nt=2):
    """Rows (t, overlap with the exact state, P(x > 0), exact, |<exp i(own clock - company's reading)>|, jumps)."""
    set_num_threads(nt)
    S = Clocks(V, dV, kappa=kappa, nq=nq, dp=dp, n_p=round(25.6 / dp), dt=dt, cut=None if rule == "own" else 5.0)
    rng, x, dx, p0 = np.random.default_rng(seed), S.q, S.dq, S.p[0]
    kx, g = 2 * np.pi * np.fft.fftfreq(nq, dx), S.packet()
    shift = np.exp(1j * kx[:, None] * S.s[None])
    eR, hR = np.exp(-1j * dt * S.R), np.exp(-0.5j * dt * S.R)
    ks = np.array([k for k in range(-round(8 / dp), round(8 / dp) + 1) if k])
    C = S.kernel()[:, ks % len(S.p)].copy()
    # in the middle of a step the partner packet has a slight chirp: before the exchange +, after it -
    chirp = 0.25 * kappa * dt

    def amplitude(psi, ch=0.0):
        return S.to_p((g * np.exp(-1j * ch * S.s ** 2))[None] * np.fft.ifft(shift * np.fft.fft(psi)[:, None], axis=0))

    def column(F):
        c = np.concatenate([np.zeros((nq, 1)), np.cumsum(abs(F) ** 2, axis=1)], axis=1)
        return c / np.maximum(c[:, -1:], 1e-300)
    at = lambda F, p: value(F, q, p, x[0], dx, p0, dp)

    def company(n, ch=0.0):
        psi = deposit(q, p, np.exp(1j * th) / np.sqrt(np.maximum(n, floor * n.max())), x[0], dx, nq, S.width, ch, nt).sum(0)
        F = amplitude(psi, ch)
        F /= np.sqrt((abs(F) ** 2).sum() * dx * dp / (2 * np.pi))
        return psi, F, abs(at(F, p)) ** 2

    F = amplitude(PSI(x).astype(complex))
    a = (abs(F) ** 2).ravel()
    iq, ip = np.unravel_index(rng.choice(a.size, N, p=a / a.sum()), F.shape)
    q, p = x[iq] + dx * (rng.random(N) - 0.5), S.p[ip] + dp * (rng.random(N) - 0.5)
    f = at(F, p)
    th, n = np.angle(f) + noise * rng.standard_normal(N), abs(f) ** 2
    ts = tuple(np.arange(every, T + 1e-9, every))
    exact = schroedinger(V, PSI, 8.0, 1024, ts, dt=0.002)[1]
    out, jumps = [], 0
    for m in range(round(T / dt)):
        q, th = q + 0.5 * dt * p, th + 0.25 * dt * p * p                           # Newton and L, half a step
        th, p = th - 0.5 * dt * V(q), p - 0.5 * dt * dV(q)
        _, F0, n = company(n, chirp)
        F1 = S.to_p(eR * S.to_s(F0))                                               # what contact makes of the company
        if rule == "own":
            new = push(column(F0), column(F1), q, p, x[0], dx, p0 - dp / 2, dp)
            b = at(F1, new)
            th, p, n = th + np.angle(b * np.conj(at(F0, p))), new, abs(b) ** 2
        else:
            th = th + np.angle(at(F1, p) * np.conj(at(F0, p)))
            new, ph = jump(S.to_p(hR * S.to_s(F0)), C, ks, q, p, x[0], dx, p0, dp, dt, rng.random(N), rng.random(N))
            hit, p = new != p, new
            jumps += hit.sum()
            b = at(F1, p)
            n = abs(b) ** 2
            if rule == "kick":
                th = th + ph
            if rule == "adopt":
                th = np.where(hit, np.angle(b), th)
        if gam:
            c = np.angle(at(company(n, -chirp)[1], p))
            d = np.angle(np.exp(1j * (th - c)))
            th = c + (2 * np.arctan(np.tan(d / 2) * np.exp(-gam * dt)) if np.isfinite(gam) else 0.0)
        th, p = th - 0.5 * dt * V(q), p - 0.5 * dt * dV(q)
        q, th = q + 0.5 * dt * p, th + 0.25 * dt * p * p
        if (m + 1) % round(every / dt) == 0:
            psi, F, _ = company(n)
            e = exact[ts[len(out)]][::1024 // nq]
            r = lambda f: (abs(f[x > 1e-9]) ** 2).sum() / (abs(f) ** 2).sum()
            ov = abs(np.vdot(e, psi)) ** 2 / (np.vdot(e, e).real * np.vdot(psi, psi).real)
            out.append(((m + 1) * dt, ov, r(psi), r(e), abs(np.exp(1j * (th - np.angle(at(F, p)))).mean()), jumps / N / ((m + 1) * dt)))
    return np.array(out)


def show(tag, **k):
    t0 = time.time()
    o = run(**k)
    i = [j for j, t in enumerate(o[:, 0]) if round(t) in (5, 15, 30, 60, 90, 120)]
    f = lambda v: " ".join(f"{a:.3f}" for a in v)
    print(f"  {tag:34s} overlap {f(o[i, 1])} | rms error of P(x > 0) {np.sqrt(((o[:, 2] - o[:, 3]) ** 2).mean()):.4f} | in step {f(o[i, 4])}"
          + (f" | jumps {o[-1, 5]:.2f}" if o[-1, 5] else "") + f" [{time.time() - t0:.0f} s]", flush=True)


def arrivals():
    """Every flow of the exact amplitude as a stream of jumps: how far is a newcomer out of step?"""
    S = Clocks(V, dV, nq=800, dp=0.2, n_p=128, cut=5.0)
    f, c, t = S.start(PSI), S.kernel(), 0.0
    for t1 in (5.0, 10.0, 20.0, 30.0):
        f, t = S.run(f, t1 - t), t1
        F, W, own, kick = S.to_p(f), 0.0, 0.0, 0.0
        for k in range(1, len(S.p)):
            old, g = np.roll(F, k, axis=1), c[:, k][:, None]
            w = np.maximum(2 * np.imag(np.conj(F) * g * old), 0)
            W += w.sum()
            own += (w * np.exp(1j * np.angle(old * np.conj(F)))).sum()
            kick += (w * np.exp(1j * np.angle(-1j * g * old * np.conj(F)))).sum()
        print(f"  t = {t:4.0f}: mean of exp(i error) on arrival, own reading kept {own.real / W:+.3f} {own.imag / W:+.3f} i; "
              f"with the phase of the exchange {kick.real / W:+.3f} {kick.imag / W:+.3f} i")


def ring(rule, company, T=6.4, V0=2.0, sub=2, nq=256, P=16):
    """A particle on a circle, V = V0 cos x. Worlds sit at (q, p), p a whole number, go round at speed p and
    jump by one quantum, p -> p +- 1, at the same q (kappa = 0, the whole force by exchange). There are very many
    worlds: each place holds a number n and the mean reading. rule: adopt, keep or kick for those who jump. Then
    all fall into step at once, with those at the same place (company "place"), or with the field that the
    worlds within a partner packet make together ("packet"). Returns the overlaps with the exact amplitude."""
    dt, q, p = 2 * np.pi / nq, 2 * np.pi * np.arange(nq) / nq, np.arange(-P, P)
    m_ = 2 * P
    up = V0 / 2 * np.exp(1j * q)[:, None]
    H = np.zeros((nq, m_, m_), complex)
    i = np.arange(m_ - 1)
    H[:, i + 1, i], H[:, i, i + 1] = up, up.conj()
    w, v = np.linalg.eigh(H)
    U = lambda t: np.einsum("qab,qb,qcb->qac", v, np.exp(-1j * w * t), v.conj())
    tick, idx = np.exp(0.5j * dt * p ** 2), (np.arange(nq)[:, None] - p[None]) % nq
    drift = lambda X: np.take_along_axis(X, idx, axis=0)
    # the partner: a packet on the circle, running freely and backwards
    s = 2 * np.pi * np.fft.fftfreq(m_)
    j = np.rint(s / dt).astype(int)
    G, pp = np.fft.fft(np.exp((np.cos(s) - 1) / (2 * 0.7 ** 2))), np.fft.fftfreq(m_, 1 / m_)
    to_s = lambda F: np.fft.ifft(np.fft.ifftshift(F, axes=1), axis=1)
    to_p = lambda f: np.fft.fftshift(np.fft.fft(f, axis=1), axes=1)
    back, forth = (np.arange(nq)[:, None] - j[None]) % nq, (np.arange(nq)[:, None] + j[None]) % nq

    def packet(t):
        g = np.fft.ifft(G * np.exp(0.5j * pp ** 2 * t))
        return g / np.sqrt((abs(g) ** 2).sum())

    def field(A, t):
        g = packet(t)
        return to_p((np.take_along_axis(to_s(A), back, 0) * g.conj()).sum(1)[forth] * g)
    E = to_p(np.exp((np.cos(q - 2.0) - 1) / (2 * 0.45 ** 2))[forth] * packet(0.0))
    E = E / np.sqrt((abs(E) ** 2).sum())
    n, th, h, out = abs(E) ** 2, np.angle(E), dt / sub, []
    U1, Um = U(dt), U(h / 2)
    for step in range(round(T / dt)):
        E = np.einsum("qab,qb->qa", U1, E)
        for _ in range(sub):
            z = np.exp(1j * th)
            M = np.einsum("qab,qb->qa", Um, np.sqrt(n) * z)
            J = 2 * np.imag(np.conj(M[:, 1:]) * up * M[:, :-1]) * h
            fu, fd, lost = np.maximum(J, 0), np.maximum(-J, 0), np.zeros_like(n)
            lost[:, :-1] += fu
            lost[:, 1:] += fd
            k = np.minimum(1, n / np.maximum(lost, 1e-300))
            fu, fd, lost = fu * k[:, :-1], fd * k[:, 1:], lost * k
            turn = (np.conj(M) * np.einsum("qab,qb->qa", H, M)).real / np.maximum(abs(M) ** 2, 1e-300)
            c = (n - lost) * z * np.exp(-1j * h * np.clip(turn, -50, 50))
            n = n - lost
            n[:, 1:] += fu
            n[:, :-1] += fd
            n = np.maximum(n, 0)
            if rule != "adopt":
                ku, kd = (-1j * np.exp(1j * q)[:, None], -1j * np.exp(-1j * q)[:, None]) if rule == "kick" else (1.0, 1.0)
                c[:, 1:] += fu * z[:, :-1] * ku
                c[:, :-1] += fd * z[:, 1:] * kd
            th = np.angle(c)
        E, n, th = drift(E) * tick, drift(n), np.angle(drift(np.exp(1j * th)) * tick)
        if company == "packet":
            th = np.angle(field(np.sqrt(n) * np.exp(1j * th), (step + 1) * dt))
        if (step + 1) % 32 == 0:
            out.append(abs(np.vdot(E, np.sqrt(n) * np.exp(1j * th))) ** 2 / n.sum())
    return np.array(out)


def figures(nt):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle, FancyArrowPatch
    from demo_opposite_worlds import clock_face
    from demo_signs_as_parities import INK, MUTED, NO, YES, save_fig, style
    style()
    fig, ax = plt.subplots(1, 3, figsize=(13, 4.0), constrained_layout=True)
    for a, title in ((ax[0], "(a) Pushes: neighbours stay neighbours"), (ax[1], "(b) Jumps: a stranger arrives")):
        a.set(xlim=(0, 8), ylim=(0, 6), xticks=[], yticks=[], xlabel="position", ylabel="momentum", title=title)
        a.set_aspect("equal")
    x = np.linspace(0.6, 7.4, 200)
    for y0, t0 in ((1.2, 0.2), (2.2, 0.35), (3.2, 0.5)):
        y = lambda x: y0 + 0.9 * np.sin(0.75 * (x - 0.6)) + 0.12 * (y0 - 2.2) * (x - 0.6) / 3 + 0.5
        ax[0].plot(x, y(x), color=YES, lw=1.4, alpha=0.6)
        for xc, dth in ((1.4, 0.0), (6.3, 1.9)):
            clock_face(ax[0], xc, y(xc), t0 + dth, r=0.36)
    a = ax[1]
    for xc, yc, th in ((3.4, 4.4, 0.35), (4.3, 4.75, 0.45), (4.35, 3.85, 0.3), (5.2, 4.3, 0.4)):
        clock_face(a, xc, yc, th, r=0.36)
    for xc, yc, th in ((3.2, 1.3, 2.3), (4.95, 1.2, 2.45)):
        clock_face(a, xc, yc, th, r=0.36)
    clock_face(a, 4.05, 1.55, 2.4, r=0.36, fc="#fbe3d8")
    a.add_patch(FancyArrowPatch((4.05, 2.0), (3.95, 3.45), arrowstyle="-|>", mutation_scale=13, color=NO, lw=1.6))
    a.text(4.35, 2.55, "same position,\nother company", color=MUTED, fontsize=9)
    a = ax[2]
    kw = dict(N=20_000, dt=0.01, T=30.0, every=2.0, nt=nt)
    for rule, gam, c, ls, lab in (("own", 0, YES, "-", "pushes, own clock"), ("adopt", 0, "#1baf7a", "-", "jumps, takes the reading"),
                                  ("keep", np.inf, "#eda100", "-", "jumps, into step at once"), ("keep", 0, NO, "-", "jumps, own clock")):
        o = run(rule=rule, gam=gam, **kw)
        a.plot(np.append(0, o[:, 0]), np.append(1, o[:, 1]), color=c, lw=2, ls=ls, label=lab)
    a.set(ylim=(0, 1.03), xlabel="time", ylabel="overlap with the exact state", title="(c) Double well, 20 000 worlds, each alone")
    a.legend(frameon=False, fontsize=8.5, loc="center right", bbox_to_anchor=(1, 0.42))
    save_fig(fig, "own_clocks_readings.png")
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.9), constrained_layout=True)
    a = ax[0]
    z = np.array([0, 0.5, 1.0, 1.5, 2.0, 2.5])
    N = 20_000
    e1 = [run(N, T=15.0, noise=v, seed=3, nt=nt)[-1, 1] for v in z]
    e2 = [np.mean([run(max(20, round(N * np.exp(-v * v))), T=15.0, seed=sd, nt=nt)[-1, 1] for sd in (4, 5, 6)]) for v in z]
    a.plot(z, e1, "o-", color=YES, lw=2, ms=7, mec="white", label="20 000 worlds, clocks with errors")
    a.plot(z, e2, "s--", color=MUTED, lw=1.5, ms=6, mec="white", label=r"$20\,000\,e^{-\sigma^2}$ worlds, right clocks")
    a.set(ylim=(0, 1.03), xlabel=r"error of the clocks at the start, $\sigma$ (radian)", ylabel="overlap at t = 15", title="(a) Errors of clocks cost worlds")
    a.legend(frameon=False, fontsize=9, loc="lower left")
    a = ax[1]
    t = 2 * np.pi / 256 * 32 * np.arange(0, 9)
    for comp, c, lab in (("packet", YES, "with all worlds within a packet"), ("place", NO, "with those at the same place")):
        a.plot(t[:len(ring("keep", comp)) + 1], np.append(1, ring("keep", comp)), "o-", color=c, lw=2, ms=6, mec="white", label=lab)
    a.set(ylim=(0, 1.03), xlabel="time", ylabel="overlap with the exact state", title="(b) Ring, jumps: in step with whom?")
    a.legend(frameon=False, fontsize=9, loc="center right", bbox_to_anchor=(1, 0.62))
    save_fig(fig, "own_clocks_company.png")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sets", default="CSNJ")
    ap.add_argument("--threads", type=int, default=2)
    a = ap.parse_args()
    kw = dict(nt=a.threads)
    if "A" in a.sets:
        print("=== A: those who jump, in the exact amplitude of the double well ===")
        arrivals()
    if "R" in a.sets:
        print("=== R: a ring, V = 2 cos x, jumps of one quantum; overlap with the exact amplitude at t = 0.8, 1.6, 3.1, 6.3 ===")
        for company in ("place", "packet"):
            for rule in ("adopt", "keep", "kick"):
                print(f"  {rule:5s}, then into step at once with the {company:6s}: " + " ".join(f"{v:.3f}" for v in ring(rule, company)[[0, 1, 3, 7]]), flush=True)
    if "F" in a.sets:
        figures(a.threads)
    if not set(a.sets) & set("CSNEJ"):
        return
    print("  overlap with the exact state, and how far own clocks agree with their company, at t = 5, 15, 30 (60, 90, 120)")
    if "C" in a.sets:
        print("=== C: pushes, own clocks, two tunnelling periods ===")
        for dt in (0.02, 0.01, 0.005):
            for N in (1000, 10_000, 100_000):
                show(f"{N} worlds, step {dt}", N=N, dt=dt, T=120.0, **kw)
        show("1000000 worlds, step 0.01", N=1_000_000, dt=0.01, T=60.0, **kw)
        show("100000 worlds, step 0.0025", N=100_000, dt=0.0025, T=60.0, **kw)
    if "S" in a.sets:
        print("=== S: seeds, 10000 worlds, step 0.01 ===")
        for s in range(1, 6):
            show(f"seed {s}", N=10_000, seed=s, **kw)
    if "N" in a.sets:
        print("=== N: clocks that start with random errors, 100000 worlds, step 0.01 ===")
        for z in (0.0, 0.5, 1.0, 1.5, 2.0, 2.5):
            show(f"rms error {z} radian", N=100_000, T=30.0, noise=z, **kw)
    if "E" in a.sets:
        print("=== E: clocks with errors, against exp(-sigma^2) times as many worlds with right clocks, step 0.01, 3 seeds each ===")
        for N in (20_000, 100_000):
            for z in (1.0, 1.5, 2.0, 2.5):
                m = round(N * np.exp(-z * z))
                u = [np.array([run(b, T=30.0, noise=y, seed=s, **kw)[[2, 5], 1] for s in (1, 2, 3)]) for b, y in ((N, z), (m, 0.0))]
                f = lambda v: " ".join(f"{x:.3f} +- {e:.3f}" for x, e in zip(v.mean(0), v.std(0, ddof=1) / 3 ** 0.5))
                print(f"  {N} worlds, error {z}: overlap at 15, 30: {f(u[0])} | {m} worlds, no error: {f(u[1])}", flush=True)
    if "J" in a.sets:
        print("=== J: jumps, 20000 worlds, step 0.01 ===")
        for rule, gam in (("own", 0), ("adopt", 0), ("keep", 0), ("kick", 0), ("keep", np.inf), ("kick", np.inf), ("keep", 1.), ("keep", 3.), ("keep", 10.), ("keep", 30.), ("keep", 100.)):
            show(f"{rule}, into step at rate {gam:g}", N=20_000, T=30.0, rule=rule, gam=gam, **kw)


if __name__ == "__main__":
    main()
