r"""
The parity model of docs/supplement/signs_as_parities.md as an array of bits (section 13,
labels RP11 to RP16). One particle on a line, hbar = m = 1.

Every site of a lattice in phase space holds one world, and one bit holds its answer:
0 = yes (even, sign +1), 1 = no (odd, sign -1). A row has one momentum p_j = j hp. Along a row
the sites are hx = hp dt apart, so that in one step row j moves by exactly j sites. Rows are
stored in words of 64 bits. Words at the same position form a column.

One step:
  push   each word gains z[j] - z[j+1], where z[f] = sum_j' g(f - j') N[j'] is the flow of
         yes through the lower face of row f and N is yes minus no in a word. Whole flips are
         carried out on bits of the word; the part of a flip left over is kept as a remainder;
  drift  row j is shifted by j sites.

Everything after the start is integer arithmetic. Momentum is a ring of n_p rows and position a
ring of 64 n_w sites. The inner loops are compiled with numba.
"""
from __future__ import annotations

import numpy as np

try:
    from numba import njit, prange
except ImportError as exc:                                  # pragma: no cover
    raise ImportError("wpmwlib.parity_bits needs numba (pip install numba)") from exc

FP = 20                                                     # flips are counted in units of 2^-FP
RULES = {"remainder": 0, "random": 1, "dropped": 2}
TRADES = {"late": 0, "paid": 1, "ladder": 2}


def weights(V, xc, n_p, hp, dt, small_step=False):
    """g[w, u], u = 0 .. n_p - 1 (period n_p): flips through the lower face of row f per step and per
    unit of N in row j = f - u, in the column centred at xc[w]. Exact for one step of the potential
    term on a ring of n_p rows: the half-chords are Y_k = pi k/(n_p hp), 0 < |k| < n_p/2."""
    k = np.r_[np.arange(1, n_p // 2), -np.arange(1, n_p // 2)]
    Y, u = np.pi * k / (n_p * hp), np.arange(n_p)
    E = np.exp(-1j * np.pi * np.outer(2 * u - 1, k) / n_p) / (2 * n_p)
    xc = np.asarray(xc)[:, None]
    m = V(xc + Y) - V(xc - Y)
    q = m * dt if small_step else 1j * (np.exp(-1j * m * dt) - 1)
    return -((q / (2 * np.sin(np.pi * k / n_p))) @ E.T).real


@njit(cache=True, inline="always")
def _popcount(v):
    v = v - ((v >> np.uint64(1)) & np.uint64(0x5555555555555555))
    v = (v & np.uint64(0x3333333333333333)) + ((v >> np.uint64(2)) & np.uint64(0x3333333333333333))
    v = (v + (v >> np.uint64(4))) & np.uint64(0x0F0F0F0F0F0F0F0F)
    return np.int64((v * np.uint64(0x0101010101010101)) >> np.uint64(56))


@njit(cache=True, inline="always")
def _mix(seed, t, w, j):
    """64 pseudo-random bits from the step and the word (splitmix64)."""
    z = seed ^ (np.uint64(t) << np.uint64(40)) ^ (np.uint64(w) << np.uint64(16)) ^ (np.uint64(j) << np.uint64(4))
    z = z + np.uint64(0x9E3779B97F4A7C15)
    z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return z ^ (z >> np.uint64(31))


@njit(cache=True, parallel=True)
def _push(B, r, h, rule, acts, seed, t, tally):
    n_p, n_w = B.shape
    one = np.uint64(1)
    full = ~np.uint64(0)
    half = np.int64(1) << np.int64(FP - 1)
    for w in prange(n_w):
        N = np.empty(n_p, np.int64)
        z = np.empty(n_p + 1, np.int64)
        for j in range(n_p):
            N[j] = 64 - 2 * _popcount(B[j, w])
        hw = h[w]
        for f in range(n_p):
            s = np.int64(0)
            row = hw[n_p - f:2 * n_p - f]
            for j in range(n_p):
                s += np.int64(row[j]) * N[j]
            if acts:                                        # the remainders count as votes too: N + 2 r
                q = np.int64(0)
                for j in range(n_p):
                    q += np.int64(row[j]) * r[j, w]
                s += q >> (FP - 1)
            if rule == 1:                                   # whole flips through each face, at random
                s = ((s + np.int64(_mix(seed, t, w, f + n_p) >> np.uint64(64 - FP))) >> FP) << FP
            z[f] = s
        z[n_p] = z[0]
        done = left = 0
        for j in range(n_p):
            a = np.int64(r[j, w]) + z[j] - z[j + 1]
            e = (a + half) >> FP                            # > 0: e no worlds become yes
            if e != 0:
                v = B[j, w]
                c = v if e > 0 else ~v
                k = _mix(seed, t, w, j) & np.uint64(63)
                n, g = abs(e), 0
                m = np.uint64(0)
                while g < n and c != 0:                     # next candidate from place k, then 27 on
                    x = c & (full << k)
                    if x == 0:
                        x = c
                    x = x & (~x + one)
                    m |= x
                    c ^= x
                    g += 1
                    k = (k + np.uint64(27)) & np.uint64(63)
                B[j, w] = v ^ m
                a -= (g if e > 0 else -g) << FP
                done += g
                left += n - g
            r[j, w] = 0 if rule == 2 else a
        tally[w, 0] += done
        tally[w, 1] += left


@njit(cache=True, parallel=True)
def _drift(B, C):
    n_p, n_w = B.shape
    for j in prange(n_p):
        s = (j - n_p // 2) % (64 * n_w)
        q, b = s // 64, np.uint64(s % 64)
        for w in range(n_w):
            a = w - q
            if a < 0:
                a += n_w
            v = B[j, a]
            if b != 0:
                v = (v << b) | (B[j, a - 1 if a else n_w - 1] >> (np.uint64(64) - b))
            C[j, w] = v


@njit(cache=True)
def _carry(r, R):
    """Drift of remainders that travel with the worlds: each of the 64 worlds of a word takes an equal
    share along, and what leaves one word enters the next, so that the sum is kept exactly."""
    n_p, n_w = r.shape
    for j in range(n_p):
        s = (j - n_p // 2) % (64 * n_w)
        q, b = s // 64, s % 64
        for w in range(n_w):
            a = (w - q) % n_w
            c = (a - 1) % n_w
            R[j, w] = r[j, a] - ((r[j, a] * b) >> 6) + ((r[j, c] * b) >> 6)


@njit(cache=True)
def _right(B, r, first, words):
    """Yes minus no from site first[j] on in each row; remainders from word words[j] on."""
    n = q = 0
    for j in range(B.shape[0]):
        w0, b = first[j] // 64, np.uint64(first[j] % 64)
        if w0 < B.shape[1]:
            n += (64 - np.int64(b)) - 2 * _popcount(B[j, w0] >> b)
        for w in range(w0 + 1, B.shape[1]):
            n += 64 - 2 * _popcount(B[j, w])
        for w in range(words[j], B.shape[1]):
            q += r[j, w]
    return n, q


@njit(cache=True)
def _halftone(odd, u, eta, out):
    """Error diffusion along each row: the running error carries what has not been dealt yet."""
    for j in range(odd.shape[0]):
        a = u[j] - 0.5
        for i in range(odd.shape[1]):
            a += odd[j, i]
            b = a + eta[j, i] - 0.5 > 0.5
            out[j, i] = b
            a -= b


class ParityBits:
    """V potential, piW(x, p) = pi W at the start (its value is yes minus no per world).
    Sites fill |x| < about half, p_j = (j - n_p/2) hp. deal: "halftone" or "independent".
    rule: "remainder" (the model), "random" (no remainder: the flow through each face is rounded to
    whole flips at random), "dropped" (rounded to the nearest and the rest forgotten).
    acts: the flow is made by N + 2 r in place of N. carried: remainders drift with the worlds in place of
    staying with the place. Both are False in the model of section 13.1 and are tested in 13.7.
    The stored bits are half a drift ahead: the world at site x has position x - p dt/2."""

    def __init__(self, V, piW, hp, dt, n_p, half, seed=0, deal="halftone", rule="remainder",
                 acts=False, carried=False):
        assert n_p % 2 == 0
        self.hp, self.dt, self.hx = hp, dt, hp * dt
        self.n_p, self.n_w = n_p, 2 * round(half / (64 * self.hx))
        self.p = (np.arange(n_p) - n_p // 2) * hp
        self.x = (np.arange(64 * self.n_w) + 0.5 - 32 * self.n_w) * self.hx
        self.xc = (np.arange(self.n_w) + 0.5 - 0.5 * self.n_w) * 64 * self.hx
        self.n0 = np.pi / (self.hx * hp)                    # one world is worth 1/n0
        self.g = weights(V, self.xc, n_p, hp, dt)
        G = np.rint(self.g * 2 ** FP).astype(np.int32)      # h[w, q], q = j - f + n_p
        self.h = np.ascontiguousarray(G[:, (-np.arange(2 * n_p)) % n_p])
        rng = np.random.default_rng(seed)
        odd = np.empty((n_p, self.x.size))
        for j, p in enumerate(self.p):
            odd[j] = 0.5 * (1 - np.clip(piW(self.x - 0.5 * p * dt, p), -1, 1))
        if deal == "halftone":
            b = np.empty(odd.shape, np.uint8)
            _halftone(odd, rng.random(n_p), rng.random(odd.shape), b)
        else:
            b = (rng.random(odd.shape) < odd).astype(np.uint8)
        self.B = np.packbits(b, axis=1, bitorder="little").view(np.uint64).copy()
        self.r = np.zeros(self.B.shape, np.int64)
        self.C = np.empty_like(self.B)
        self.acts, self.carried = acts, carried
        self.rule, self.seed, self.t = RULES[rule], np.uint64(seed + 1), 0
        self.tally = np.zeros((self.n_w, 2), np.int64)      # flips made; flips refused (word full)

    def run(self, steps):
        for _ in range(steps):
            _push(self.B, self.r, self.h, self.rule, self.acts, self.seed, self.t, self.tally)
            _drift(self.B, self.C)
            self.B, self.C = self.C, self.B
            if self.carried:
                R = np.empty_like(self.r)
                _carry(self.r, R)
                self.r = R
            self.t += 1

    def signs(self):
        return 1 - 2 * np.unpackbits(self.B.view(np.uint8), axis=1, bitorder="little").astype(np.int8)

    def votes(self):
        """Yes minus no in every word."""
        return self.signs().reshape(self.n_p, self.n_w, 64).sum(2, dtype=np.int64)

    def total(self):
        """The conserved integer, 2^FP (yes - no) + 2 (sum of the remainders)."""
        return (int(self.votes().sum()) << FP) + 2 * int(self.r.sum())

    def hist(self, xe):
        """int W over the cells xe x (row): signs counted at the true positions, remainders at the
        centres of their words."""
        out = np.empty((len(xe) - 1, self.n_p))
        s = self.signs()
        for j, p in enumerate(self.p):
            d = 0.5 * p * self.dt
            c = np.r_[0, np.cumsum(s[j], dtype=np.int64)]
            k = np.searchsorted(self.x - d, xe)
            out[:, j] = np.diff(c[k]) + 2 * np.histogram(self.xc - d, xe, weights=self.r[j] / 2 ** FP)[0]
        return out / self.n0

    def right(self):
        """The chance of x > 0."""
        d = 0.5 * self.p * self.dt
        n, q = _right(self.B, self.r, np.searchsorted(self.x, d), np.searchsorted(self.xc, d, side="right"))
        return (n + 2 * q / 2 ** FP) / self.n0


# ---------------------------------------------------------------- two bits for each world
@njit(cache=True, inline="always")
def _pick(c, first, k):
    """One set bit of c, from place k on; bits that are also in first come first."""
    x = c & first
    if x == 0:
        x = c
    y = x & (~np.uint64(0) << k)
    if y == 0:
        y = x
    return y & (~y + np.uint64(1))


@njit(cache=True, parallel=True)
def _push_two(B, D, h, lk, trade, lean, seed, t, tally):
    n_p, n_w = B.shape
    full, zero, on = ~np.uint64(0), np.uint64(0), np.uint64(27)
    K, Q = 1 << lk, FP - lk
    top, low = (32 + K, 32 - K) if trade == 1 else (65, -1)
    for w in prange(n_w):
        a = np.empty(n_p, np.int64)                         # votes in units of a small answer
        E = np.empty(n_p + 1, np.int64)
        for j in range(n_p):
            a[j] = K * (64 - 2 * _popcount(B[j, w])) + 64 - 2 * _popcount(D[j, w])
        hw = h[w]
        for f in range(n_p):
            s = np.int64(0)
            row = hw[n_p - f:2 * n_p - f]
            for j in range(n_p):
                s += np.int64(row[j]) * a[j]
            E[f] = ((s >> lk) + np.int64(_mix(seed, t, w, f + n_p) >> np.uint64(64 - Q))) >> Q
        E[n_p] = E[0]
        big = lost = 0
        for j in range(n_p):
            if E[j] == E[j + 1]:
                continue
            b, d = B[j, w], D[j, w]
            m = 64 - _popcount(d)                           # small yeses now, and wanted
            M = m + E[j] - E[j + 1]
            k = _mix(seed, t, w, j) & np.uint64(63)
            i = k
            if trade == 2:                                  # steps on the ladder: each world counts for itself
                for _ in range(abs(M - m)):
                    c = (b | d) if M > m else ~(b & d)      # not yet on the last rung
                    if c == 0:
                        lost += 1
                        continue
                    x = _pick(c, (b & ~d if M > m else ~b & d) if lean else full, i)
                    b ^= x & (~d if M > m else d)           # the carry: a world that leans the new way changes its answer
                    d ^= x
                    i = (i + on) & np.uint64(63)
                    big += 1
                B[j, w], D[j, w] = b, d
                continue
            while M >= top and b != 0:                      # a no becomes a yes, paid with K small ones
                b ^= _pick(b, ~d if lean else full, i)
                M -= K
                big += 1
                i = (i + on) & np.uint64(63)
            while M <= low and b != full:
                b ^= _pick(~b, d if lean else full, i)
                M += K
                big += 1
                i = (i + on) & np.uint64(63)
            if M > 64:
                lost += M - 64
                M = 64
            elif M < 0:
                lost -= M
                M = 0
            i = (k + np.uint64(11)) & np.uint64(63)
            for _ in range(abs(M - m)):
                d ^= _pick(d if M > m else ~d, full, i)
                i = (i + on) & np.uint64(63)
            B[j, w], D[j, w] = b, d
        tally[w, 0] += big
        tally[w, 1] += lost


class TwoBits(ParityBits):
    """Every world has a large answer (B, worth 1) and a small one (D, worth 1/K, its leaning). Both drift
    with it and both make the flow (section 13.8). The flow through each face is rounded at random to whole
    small flips. K small flips are traded for a large one: trade = "paid", as soon as the small answers of a word
    are K flips away from balance, or "late", when they are used up. With K = 2 the four values of a world
    are evenly spaced, and trade = "ladder" lets a world step up or down for itself, without a trade in the
    word (the tally then counts steps). first = "leaning": the worlds that already lean the new way
    change their answers first, or "any". K is a power of 2, at most 32."""

    def __init__(self, V, piW, hp, dt, n_p, half, seed=0, deal="halftone", K=8, trade="paid", first="leaning"):
        super().__init__(V, piW, hp, dt, n_p, half, seed=seed, deal=deal)
        self.K, self.lk, self.trade, self.lean = K, int(np.log2(K)), TRADES[trade], first == "leaning"
        assert 1 << self.lk == K and 1 <= K <= 32 and (K == 2 or trade != "ladder")
        side = np.random.default_rng([seed, 1]).integers(0, 2, n_p)
        self.D = np.empty_like(self.B)                      # balanced: every other world leans to yes
        self.D[:] = np.array([0x5555555555555555, 0xAAAAAAAAAAAAAAAA], np.uint64)[side][:, None]

    def run(self, steps):
        for _ in range(steps):
            _push_two(self.B, self.D, self.h, self.lk, self.trade, self.lean, self.seed, self.t, self.tally)
            _drift(self.B, self.C)
            self.B, self.C = self.C, self.B
            _drift(self.D, self.C)
            self.D, self.C = self.C, self.D
            self.t += 1

    def _of(self, read):
        """read() for the large answers plus 1/K of read() for the small ones."""
        big = read()
        self.B, self.D = self.D, self.B
        small = read()
        self.B, self.D = self.D, self.B
        return big + small / self.K

    def total(self):
        """The conserved integer, in units of a small answer (if nothing was lost)."""
        return int(round(self.K * self._of(lambda: int(self.votes().sum()))))

    def hist(self, xe):
        return self._of(lambda: ParityBits.hist(self, xe))

    def right(self):
        return self._of(lambda: ParityBits.right(self))
