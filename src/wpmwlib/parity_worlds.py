r"""
Worlds that fill phase space evenly at free positions, each with a sign (step 31,
docs/analysis/leaning_worlds.md, sections 6.2 and 7). One particle on a line, hbar = m = 1.

The worlds have density N0 (2/h) = N0/pi everywhere. A world's sign is +1 ("yes") with
probability p_+ = (1 + pi W)/2, so that (number of yes - number of no)/N0 is W.
The potential term of the quantum Liouville equation is split into a classical force,
applied to every world in flight, and a remainder Jq, a current of net sign in momentum
that is counted from the worlds. The remainder is carried in one of two ways:

  reading "A"  worlds keep their classical paths; neighbours in momentum exchange signs;
  reading "B"  signs are permanent; a world of sign s feels the extra force
               s Jq / (2 n_s), with n_s = (1/pi + s W)/2.

The inner loops are compiled with numba (the only module of wpmwlib that needs it).
"""
from __future__ import annotations

import numpy as np

try:
    from numba import njit
except ImportError as exc:                                  # pragma: no cover
    raise ImportError("wpmwlib.parity_worlds needs numba (pip install numba)") from exc

B = 1.0 / np.pi                                             # 2/h


def flux_kernel(V, dV, xc, n_p, hp, reach, classical_out, step=0.0, n_y=4096):
    """G[ix, u + n_p]: flux of net count through the lower face of momentum cell f, per
    unit net count of cell j = f - u, at cell centre xc[ix].

    In the half-chord Y the potential term multiplies W^ by -i m, where
    m = V(X+Y) - V(X-Y), minus 2 Y V'(X) if the classical force acts in flight
    (classical_out). Half-chords beyond `reach` are tapered off (0: no taper). With
    step > 0 the multiplier is the exact propagator over one step, divided by it.
    """
    y_max = np.pi / (2 * hp)
    Y = (np.arange(n_y) + 0.5) / n_y * 2 * y_max - y_max
    taper = np.ones_like(Y)
    if reach:
        taper = np.cos(0.5 * np.pi * np.clip((np.abs(Y) - reach) / (0.2 * reach), 0, 1)) ** 2
    u = np.arange(-n_p, n_p)
    M = np.exp(-2j * np.outer(u - 0.5, Y * hp)) / n_y
    G = np.zeros((len(xc), 2 * n_p))
    for k, X in enumerate(xc):
        m = V(X + Y) - V(X - Y) - (2 * Y * dV(X) if classical_out else 0.0)
        if step:
            m = 1j * (np.exp(-1j * m * step) - 1) / step
        G[k] = -(M @ (m * taper / (2 * np.sin(Y * hp)))).real
    G[:, 0] = 0.0
    G[np.abs(G).max(1) < 1e-9] = 0.0
    return G


@njit(cache=True, fastmath=True)
def _flight(x, p, dt, om2, v1, k, b0, w, box):
    """Leapfrog in om2 x^2/2 + v1 sin(k x) + b0 exp(-x^2/2w^2); periodic if box > 0."""
    for i in range(x.size):
        a = x[i] + 0.5 * dt * p[i]
        f = -om2 * a
        if v1 != 0.0:
            f -= v1 * k * np.cos(k * a)
        if b0 != 0.0 and abs(a) < 8 * w:
            f += a / (w * w) * b0 * np.exp(-a * a / (2 * w * w))
        p[i] += dt * f
        a += 0.5 * dt * p[i]
        if box > 0.0:
            if a >= box:
                a -= 2 * box
            elif a < -box:
                a += 2 * box
        x[i] = a


@njit(cache=True, fastmath=True)
def _fluxes(net, G, J):
    nx, n_p = net.shape
    for i in range(nx):
        busy = False
        for q in range(2 * n_p):
            if G[i, q] != 0.0:
                busy = True
                break
        for f in range(n_p):
            z = 0.0
            if busy and f > 0:
                for j in range(n_p):
                    z += G[i, f - j + n_p] * net[i, j]
            J[i, f] = z


@njit(cache=True, fastmath=True)
def _deposit(x, p, sg, net, xl, pl, hx, hp):
    nx, n_p = net.shape
    net[:] = 0.0
    for i in range(x.size):
        a = (x[i] - xl) / hx - 0.5
        b = (p[i] - pl) / hp - 0.5
        ia = int(np.floor(a))
        ib = int(np.floor(b))
        if ia < 0 or ia + 1 >= nx or ib < 0 or ib + 1 >= n_p:
            continue
        u = a - ia
        v = b - ib
        net[ia, ib] += sg[i] * (1 - u) * (1 - v)
        net[ia, ib + 1] += sg[i] * (1 - u) * v
        net[ia + 1, ib] += sg[i] * u * (1 - v)
        net[ia + 1, ib + 1] += sg[i] * u * v


@njit(cache=True, fastmath=True)
def _deposit_weighted(x, p, wt, net, xl, pl, hx, hp):
    """As _deposit, with a signed weight per world instead of its sign."""
    nx, n_p = net.shape
    net[:] = 0.0
    for i in range(x.size):
        a = (x[i] - xl) / hx - 0.5
        b = (p[i] - pl) / hp - 0.5
        ia = int(np.floor(a))
        ib = int(np.floor(b))
        if ia < 0 or ia + 1 >= nx or ib < 0 or ib + 1 >= n_p:
            continue
        u = a - ia
        v = b - ib
        net[ia, ib] += wt[i] * (1 - u) * (1 - v)
        net[ia, ib + 1] += wt[i] * (1 - u) * v
        net[ia + 1, ib] += wt[i] * u * (1 - v)
        net[ia + 1, ib + 1] += wt[i] * u * v


@njit(cache=True, fastmath=True)
def _kick(x, p0, pe, out, sg, tau, net, J, n0, xl, pl, hx, hp, floor):
    """out = p0 + tau s Jq/(2 n_s), fields interpolated at (x, pe). Returns the number of
    kicks and of those where n_s was raised to `floor` of its largest value."""
    nx, n_p = net.shape
    cell = n0 * hx * hp
    kicks = floored = 0
    for i in range(x.size):
        out[i] = p0[i]
        a = (x[i] - xl) / hx - 0.5
        c = (pe[i] - pl) / hp
        b = c - 0.5
        ia = int(np.floor(a))
        ib = int(np.floor(b))
        kf = int(np.floor(c))
        if ia < 0 or ia + 1 >= nx or ib < 0 or ib + 1 >= n_p or kf + 1 >= n_p:
            continue
        u = a - ia
        v = b - ib
        r = c - kf
        jq = ((1 - u) * ((1 - r) * J[ia, kf] + r * J[ia, kf + 1])
              + u * ((1 - r) * J[ia + 1, kf] + r * J[ia + 1, kf + 1])) / (n0 * hx)
        if jq == 0.0:
            continue
        W = ((1 - u) * ((1 - v) * net[ia, ib] + v * net[ia, ib + 1])
             + u * ((1 - v) * net[ia + 1, ib] + v * net[ia + 1, ib + 1])) / cell
        two_n = 1.0 / np.pi + sg[i] * W
        kicks += 1
        if two_n < floor / np.pi:
            two_n = floor / np.pi
            floored += 1
        out[i] = p0[i] + tau * sg[i] * jq / two_n
    return kicks, floored


@njit(cache=True, fastmath=True)
def _deposit_both(x, p, sg, wt, yes, no, xl, pl, hx, hp):
    """Yes and no worlds counted apart (weights |wt| if wt is not empty)."""
    nx, n_p = yes.shape
    yes[:] = 0.0
    no[:] = 0.0
    weighted = wt.size > 0
    for i in range(x.size):
        a = (x[i] - xl) / hx - 0.5
        b = (p[i] - pl) / hp - 0.5
        ia = int(np.floor(a))
        ib = int(np.floor(b))
        if ia < 0 or ia + 1 >= nx or ib < 0 or ib + 1 >= n_p:
            continue
        u = a - ia
        v = b - ib
        g = abs(wt[i]) if weighted else 1.0
        A = yes if sg[i] > 0 else no
        A[ia, ib] += g * (1 - u) * (1 - v)
        A[ia, ib + 1] += g * (1 - u) * v
        A[ia + 1, ib] += g * u * (1 - v)
        A[ia + 1, ib + 1] += g * u * v


@njit(cache=True, fastmath=True)
def _kick_counted(x, p0, pe, out, sg, tau, yes, no, J, n0, xl, pl, hx, hp, floor):
    """As _kick, with n_s counted from the worlds of sign s instead of (1/pi + s W)/2."""
    nx, n_p = yes.shape
    cell = n0 * hx * hp
    kicks = floored = 0
    for i in range(x.size):
        out[i] = p0[i]
        a = (x[i] - xl) / hx - 0.5
        c = (pe[i] - pl) / hp
        b = c - 0.5
        ia = int(np.floor(a))
        ib = int(np.floor(b))
        kf = int(np.floor(c))
        if ia < 0 or ia + 1 >= nx or ib < 0 or ib + 1 >= n_p or kf + 1 >= n_p:
            continue
        u = a - ia
        v = b - ib
        r = c - kf
        jq = ((1 - u) * ((1 - r) * J[ia, kf] + r * J[ia, kf + 1])
              + u * ((1 - r) * J[ia + 1, kf] + r * J[ia + 1, kf + 1])) / (n0 * hx)
        if jq == 0.0:
            continue
        A = yes if sg[i] > 0 else no
        two_n = 2 * ((1 - u) * ((1 - v) * A[ia, ib] + v * A[ia, ib + 1])
                     + u * ((1 - v) * A[ia + 1, ib] + v * A[ia + 1, ib + 1])) / cell
        kicks += 1
        if two_n < floor / np.pi:
            two_n = floor / np.pi
            floored += 1
        out[i] = p0[i] + tau * sg[i] * jq / two_n
    return kicks, floored


@njit(cache=True)
def _seed(s):
    np.random.seed(s)


@njit(cache=True)
def _exchange(x, p, sg, dt, G, J, xl, pl, hx, hp):
    """Reading A: across each face, floor(|Jq| dt/2 + U) exchanges of a yes world of the
    donor cell with a no world of the receiver cell, each chosen at random."""
    nx = G.shape[0]
    n_p = G.shape[1] // 2
    m = nx * n_p
    n = x.size
    c = np.empty(n, np.int64)
    st = np.zeros(m + 1, np.int64)
    yes = np.zeros(m, np.int64)
    for i in range(n):
        a = int(np.floor((x[i] - xl) / hx))
        b = int(np.floor((p[i] - pl) / hp))
        if a < 0 or a >= nx or b < 0 or b >= n_p:
            c[i] = -1
            continue
        q = a * n_p + b
        c[i] = q
        st[q + 1] += 1
        if sg[i] > 0:
            yes[q] += 1
    net = np.empty((nx, n_p))
    for q in range(m):
        net[q // n_p, q % n_p] = 2 * yes[q] - st[q + 1]
    for q in range(m):
        st[q + 1] += st[q]
    pos = st[:-1].copy()
    order = np.empty(n, np.int64)
    for i in range(n):
        if c[i] >= 0:
            order[pos[c[i]]] = i
            pos[c[i]] += 1
    _fluxes(net, G, J)
    first = np.random.randint(0, 2)
    done = blocked = 0
    for i in range(nx):
        for ph in range(2):
            for f in range(1 + ((ph + first) % 2), n_p, 2):
                z = 0.5 * J[i, f] * dt
                want = int(np.floor(abs(z) + np.random.random()))
                if z == 0.0 or want == 0:
                    continue
                d, r = i * n_p + f - 1, i * n_p + f
                if z < 0:
                    d, r = r, d
                nd = st[d + 1] - st[d]
                nr = st[r + 1] - st[r]
                e = min(want, yes[d], nr - yes[r])
                done += e
                blocked += want - e
                for _ in range(e):
                    while True:
                        a = order[st[d] + int(np.random.random() * nd)]
                        if sg[a] > 0:
                            break
                    while True:
                        b = order[st[r] + int(np.random.random() * nr)]
                        if sg[b] < 0:
                            break
                    sg[a] = -1
                    sg[b] = 1
                yes[d] -= e
                yes[r] += e
    return done, blocked


def lattice(piW, x_max, p_max, dx, dp):
    """A start without noise for reading B: at each point of a regular lattice a yes world of
    weight p_+ and a no world of weight p_-. Returns x, p, sign, signed weight, n0."""
    gx = np.arange(-x_max + dx / 2, x_max, dx)
    gp = np.arange(-p_max + dp / 2, p_max, dp)
    x, p = (a.ravel() for a in np.meshgrid(gx, gp, indexing="ij"))
    yes = np.clip(0.5 * (1 + piW(x, p)), 0, 1)
    one = np.ones(x.size, np.int8)
    return (np.r_[x, x], np.r_[p, p], np.r_[one, -one], np.r_[yes, yes - 1], np.pi / (dx * dp))


def fill(rng, piW, inside, xe, pe, n0):
    """Worlds at density n0/pi over the cells (xe, pe) where inside(x, p); signs with
    p_+ = (1 + piW(x, p))/2. The number per cell is its mean rounded at random, and the
    signs are dealt by systematic sampling, so the start is quieter than independent
    draws. Returns x, p, sign."""
    hx, hp = xe[1] - xe[0], pe[1] - pe[0]
    nx, n_p = len(xe) - 1, len(pe) - 1
    cnt = np.floor(n0 / np.pi * hx * hp + rng.random(nx * n_p)).astype(np.int64)
    c = np.repeat(np.arange(nx * n_p), cnt)
    x = xe[0] + hx * (c // n_p + rng.random(c.size))
    p = pe[0] + hp * (c % n_p + rng.random(c.size))
    k = inside(x, p)
    x, p = x[k], p[k]
    pr = np.clip(0.5 * (1 + piW(x, p)), 0, 1)
    F = np.cumsum(pr) + rng.random()
    return x, p, np.where(np.floor(F) > np.floor(F - pr), 1, -1).astype(np.int8)


class ParityWorlds:
    """Evolve worlds (x, p, sign). `flight` = (om2, v1, k, b0, w) is the classical force
    applied in flight; `kernel` is flux_kernel(...) of what is left. In reading B the force
    needs n_s: density = "even" takes (1/pi + s W)/2, which assumes that the worlds still fill
    phase space evenly; "counted" counts the worlds of sign s, so that the yes and the no flux
    cancel in the sum whether they do or not."""

    def __init__(self, x, p, sg, n0, flight, kernel, box, cell, reading, period=0.0,
                 floor=0.02, seed=0, weight=None, density="even"):
        self.x, self.p, self.sg = x.copy(), p.copy(), sg.astype(np.int8).copy()
        self.n0, self.flight, self.G, self.reading = n0, tuple(map(float, flight)), kernel, reading
        self.xl, self.pl = box[0][0], box[1][0]
        self.hx, self.hp = cell
        self.shape = (round((box[0][1] - self.xl) / self.hx), round((box[1][1] - self.pl) / self.hp))
        assert kernel.shape == (self.shape[0], 2 * self.shape[1])
        self.period, self.floor, self.weight = period, floor, weight
        assert weight is None or reading == "B"
        assert density in ("even", "counted")
        self.density = density
        self.count = np.zeros(2)            # A: exchanges, blocked;  B: kicks, floored
        _seed(seed)

    def run(self, t, dt, track=0):
        """Advance by t. Returns the first `track` worlds at every step (x, p, sign)."""
        n = round(t / dt)
        rec = np.zeros((track, n, 3))
        net, J = np.zeros(self.shape), np.zeros(self.shape)
        half, new = np.empty_like(self.p), np.empty_like(self.p)
        geo = (self.xl, self.pl, self.hx, self.hp)
        counted = self.density == "counted"
        yes, no = np.zeros(self.shape), np.zeros(self.shape)
        wt = np.empty(0) if self.weight is None else self.weight
        for it in range(n):
            _flight(self.x, self.p, 0.5 * dt, *self.flight, self.period)
            if self.reading == "A":
                self.count += _exchange(self.x, self.p, self.sg, dt, self.G, J, *geo)
            else:                                            # midpoint rule
                pe = self.p
                for tau, out in ((0.5 * dt, half), (dt, new)):
                    if counted:
                        _deposit_both(self.x, pe, self.sg, wt, yes, no, *geo)
                        net[:] = yes - no
                    elif self.weight is None:
                        _deposit(self.x, pe, self.sg, net, *geo)
                    else:
                        _deposit_weighted(self.x, pe, self.weight, net, *geo)
                    _fluxes(net, self.G, J)
                    if counted:
                        cnt = _kick_counted(self.x, self.p, pe, out, self.sg, tau, yes, no, J, self.n0,
                                            *geo, self.floor)
                    else:
                        cnt = _kick(self.x, self.p, pe, out, self.sg, tau, net, J, self.n0, *geo,
                                    self.floor)
                    pe = half
                self.count += cnt
                self.p[:] = new
            _flight(self.x, self.p, 0.5 * dt, *self.flight, self.period)
            if track:
                rec[:, it] = np.stack([self.x[:track], self.p[:track], self.sg[:track]], 1)
        return rec
