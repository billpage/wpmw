"""
Interacting lines (step 30, docs/analysis/interacting_lines.md, Definition IL4).

Worlds (x, p, sign) in one degree of freedom, hbar = m = 1. Between pushes they
move under a given flow. At one position the worlds push each other in
momentum: across the face f between momentum cells f - 1 and f the net count
moves at the rate

    J_f = sum_q Theta_q(x) * (net number of worlds with momentum within
                              r_q cells of the face),

which is read off by counting (Proposition IL1). A unit crossing from the donor
cell d to the receiver cell r is realised by what is there:

    a positon in d and a negaton in r   both vanish      (fold, a maximum of t)
    a positon in d                      it steps to r    (kink)
    a negaton in r                      it steps to d    (kink run backward)
    neither                             + in r, - in d   (fold, a minimum of t)

The number of units crossing in a step is the mean count rounded up or down at
random without bias (rule "round"), or a Poisson number (rule "poisson").
Faces of one parity touch disjoint pairs of cells, so a step does the even and
the odd faces in turn, in random order.

Worlds that leave the box fly on without interacting.

After the flight, worlds of opposite sign in one cell are cancelled (contact
recombination); this is the only step that is not exact in the mean.

Every world has an identity. Births, face annihilations and cancellations are
logged as pairs of identities, so a run can be joined into directed worlds.
"""

from __future__ import annotations

import numpy as np


class InteractingLines:
    """One ensemble.

    flight(x, p, dt) -> (x, p)      motion between pushes
    channels                        list of half-widths r_q in momentum cells
    strength(x) -> (len(x), n_q)    Theta_q at positions x
    per_world                       True: each world pushes with Theta at its own
                                    position; False: at its cell's centre
    minus_force(x)                  optional: V'(x) of a classical force that the
                                    flight already applies and the channels
                                    contain; its flux -V' W is then taken out
    """

    def __init__(self, x, p, n0, flight, channels, strength, box, cell,
                 rng, per_world=False, minus_force=None, rule="round", track=False):
        self.x, self.p = np.array(x, float), np.array(p, float)
        self.sg = np.ones(self.x.size, np.int8)
        self.n0, self.flight, self.rng, self.rule = n0, flight, rng, rule
        (self.xl, xh), (self.pl, ph) = box
        self.hx, self.hp = cell
        self.nx = int(round((xh - self.xl) / self.hx))
        self.np = int(round((ph - self.pl) / self.hp))
        self.births = self.annihilated = self.cancelled = self.steps = 0
        self.max_pop = self.x.size
        self.n_away = 0
        self.minus_force, self.per_world, self.strength = minus_force, per_world, strength
        # Toeplitz kernels: cell j contributes to face f if f - r <= j < f + r
        n = 2 * self.np
        box_q = np.zeros((len(channels), n))
        for q, r in enumerate(channels):
            for u in range(-r + 1, r + 1):          # u = f - j
                box_q[q, u % n] = 1.0
        self._nfft = n
        self._bq = np.fft.rfft(box_q, axis=1)
        if not per_world:
            xc = self.xl + self.hx * (np.arange(self.nx) + 0.5)
            self._kern = strength(xc) @ self._bq    # (nx, nfreq)
            self._vp = None if minus_force is None else minus_force(xc)
        self.track = track
        if track:
            self.ids = np.arange(self.x.size)
            self.next_id = self.x.size
            self.start_pairs, self.end_pairs, self.fold_at = [], [], []
        self.t = 0.0
        self.away = ([], [], [], [])                 # x, p, sign, id of worlds outside

    # ------------------------------------------------------------------
    def _cells(self):
        i = np.floor((self.x - self.xl) / self.hx).astype(np.int64)
        j = np.floor((self.p - self.pl) / self.hp).astype(np.int64)
        return i, j, i * self.np + j

    def _set_aside(self):
        """Worlds that leave the box fly on without interacting."""
        i, j, c = self._cells()
        out = (i < 0) | (i >= self.nx) | (j < 0) | (j >= self.np)
        if out.any():
            ids = self.ids[out] if self.track else np.zeros(int(out.sum()), np.int64)
            for a, b in zip(self.away, (self.x[out], self.p[out], self.sg[out], ids)):
                a.append(b)
            self._keep(~out)
            c = c[~out]
        return c

    def _keep(self, keep):
        self.x, self.p, self.sg = self.x[keep], self.p[keep], self.sg[keep]
        if self.track:
            self.ids = self.ids[keep]

    def _sorted(self, key):
        """Indices sorted by key, random within equal keys."""
        o = self.rng.permutation(key.size)
        k = key[o]                                   # radix sort, 16 bits at a time
        o = o[np.argsort((k & 0xFFFF).astype(np.uint16), kind="stable")]
        if key.size and key.max() >= 1 << 16:
            o = o[np.argsort((key[o] >> 16).astype(np.uint16), kind="stable")]
        return o

    @staticmethod
    def _ranges(start, count):
        """Concatenate start[i], ..., start[i] + count[i] - 1."""
        count = np.asarray(count)
        tot = int(count.sum())
        if tot == 0:
            return np.zeros(0, np.int64)
        off = np.repeat(np.cumsum(count) - count, count)
        return np.arange(tot) - off + np.repeat(start, count)

    def cancel(self):
        """Contact recombination: opposite signs in one cell, partners at random."""
        c = self._set_aside()
        m = self.nx * self.np
        npos = np.bincount(c[self.sg > 0], minlength=m)
        nneg = np.bincount(c[self.sg < 0], minlength=m)
        k = np.minimum(npos, nneg)
        if not k.any():
            return
        o = self._sorted(2 * c + (self.sg < 0))
        st = np.cumsum(npos + nneg) - (npos + nneg)
        a, b = o[self._ranges(st, k)], o[self._ranges(st + npos, k)]
        self.cancelled += a.size
        if self.track:
            self.end_pairs.append(np.c_[self.ids[a], self.ids[b]])
        keep = np.ones(self.x.size, bool)
        keep[a] = keep[b] = False
        self._keep(keep)

    # ------------------------------------------------------------------
    def flux(self):
        """J_f at every face f = 0..np of every column, in worlds per unit time."""
        c = self._cells()[2]
        m = self.nx * self.np
        cnt = np.bincount(c, weights=self.sg, minlength=m).reshape(self.nx, self.np)
        if self.per_world:
            # every channel separately: worlds weighted by their own Theta_q
            w = self.strength(self.x)
            jhat = 0.0
            for q in range(w.shape[1]):
                g = np.bincount(c, weights=self.sg * w[:, q], minlength=m).reshape(self.nx, self.np)
                jhat = jhat + np.fft.rfft(g, self._nfft, axis=1) * self._bq[q]
        else:
            jhat = np.fft.rfft(cnt, self._nfft, axis=1) * self._kern
        j = np.fft.irfft(jhat, self._nfft, axis=1)[:, :self.np + 1]
        if self.minus_force is not None:
            if self.per_world:
                f = np.bincount(c, weights=self.sg * self.minus_force(self.x),
                                minlength=m).reshape(self.nx, self.np)
            else:
                f = cnt * self._vp[:, None]
            j[:, 1:-1] += 0.5 * (f[:, :-1] + f[:, 1:]) / self.hp
        j[:, 0] = j[:, -1] = 0.0
        return j

    def push(self, dt):
        """One step of pushes: every cell holds worlds of one sign on entry."""
        j = self.flux()
        mean = np.abs(j) * dt
        mean[mean < 1e-9] = 0.0                      # FFT round-off
        if self.rule == "poisson":
            k = self.rng.poisson(mean)
        else:
            k = np.floor(mean + self.rng.random(mean.shape)).astype(np.int64)
        par = self.rng.integers(2)
        for parity in (par, 1 - par):
            f = np.arange(1, self.np)
            f = f[f % 2 == parity]
            col, fi = np.nonzero(k[:, f])
            if col.size == 0:
                continue
            face = f[fi]
            kk, up = k[col, face], j[col, face] > 0
            lo, hi = col * self.np + face - 1, col * self.np + face
            self._cross(np.where(up, lo, hi), np.where(up, hi, lo),
                        np.where(up, 1, -1), kk)

    def _cross(self, d, r, direc, k):
        """k units cross from cell d to cell r (disjoint pairs)."""
        c = self._cells()[2]
        m = self.nx * self.np
        cnt = np.bincount(c, weights=self.sg, minlength=m).astype(np.int64)
        o = self._sorted(c)
        size = np.bincount(c, minlength=m)
        st = np.cumsum(size) - size
        dp, rm = np.maximum(cnt[d], 0), np.maximum(-cnt[r], 0)
        ann = np.minimum(k, np.minimum(dp, rm))
        left = k - ann
        sp = np.minimum(left, dp - ann)
        sn = np.minimum(left - sp, rm - ann)
        born = left - sp - sn
        keep = np.ones(self.x.size, bool)
        if ann.any():
            a, b = o[self._ranges(st[d], ann)], o[self._ranges(st[r], ann)]
            keep[a] = keep[b] = False
            self.annihilated += a.size
            if self.track:
                self.end_pairs.append(np.c_[self.ids[a], self.ids[b]])
        i = o[self._ranges(st[d] + ann, sp)]
        self.p[i] += np.repeat(direc, sp) * self.hp
        i = o[self._ranges(st[r] + ann, sn)]
        self.p[i] -= np.repeat(direc, sn) * self.hp
        nb = int(born.sum())
        if nb:
            dc, rc = np.repeat(d, born), np.repeat(r, born)
            u, v = self.rng.random(nb), self.rng.random(nb)
            xb = self.xl + self.hx * (dc // self.np + u)
            pr = self.pl + self.hp * (rc % self.np + v)
            pd = self.pl + self.hp * (dc % self.np + v)
            self.x = np.concatenate([self.x, xb, xb])
            self.p = np.concatenate([self.p, pr, pd])
            self.sg = np.concatenate([self.sg, np.ones(nb, np.int8), -np.ones(nb, np.int8)])
            keep = np.concatenate([keep, np.ones(2 * nb, bool)])
            self.births += nb
            if self.track:
                new = np.arange(self.next_id, self.next_id + 2 * nb)
                self.next_id += 2 * nb
                self.ids = np.concatenate([self.ids, new])
                self.start_pairs.append(np.c_[new[:nb], new[nb:]])
                self.fold_at.append(np.c_[np.full(nb, self.t), xb, 0.5 * (pr + pd)])
        self._keep(keep)

    # ------------------------------------------------------------------
    def _fly(self, dt):
        self.x, self.p = self.flight(self.x, self.p, dt)
        for i in range(len(self.away[0])):
            self.away[0][i], self.away[1][i] = self.flight(self.away[0][i], self.away[1][i], dt)
        self.t += dt

    def run(self, t_end, dt, each=None):
        for _ in range(int(round(t_end / dt))):
            self._fly(0.5 * dt)
            self.cancel()
            self.push(dt)
            self._fly(0.5 * dt)
            self.max_pop = max(self.max_pop, self.x.size)
            self.steps += 1
            if each is not None:
                each(self)
        self.cancel()
        if self.away[0]:                             # bring the set-aside worlds back
            x, p, sg, ids = (np.concatenate(a) for a in self.away)
            self.n_away = x.size
            self.x, self.p = np.concatenate([self.x, x]), np.concatenate([self.p, p])
            self.sg = np.concatenate([self.sg, sg])
            if self.track:
                self.ids = np.concatenate([self.ids, ids])
            self.away = ([], [], [], [])
        return self

    def join(self):
        """Join the tracked run into directed worlds.

        Returns (carriers, loops from the future, loops from t = 0, closed, folds
        per carrier). Every world of the run is a piece with a start (t = 0 or a
        birth) and an end (t = T, a face annihilation or a cancellation).
        """
        n = self.next_id
        ps, pe = np.full(n, -1), np.full(n, -1)
        for part, arr in ((ps, self.start_pairs), (pe, self.end_pairs)):
            if arr:
                q = np.concatenate(arr)
                part[q[:, 0]], part[q[:, 1]] = q[:, 1], q[:, 0]
        seen = np.zeros(n, bool)
        carriers, future, past, folds = 0, 0, 0, []
        free_start, free_end = np.flatnonzero(ps < 0), np.flatnonzero(pe < 0)
        for i in free_start:                    # from t = 0
            if seen[i]:
                continue
            cur, side, nf = i, 0, 0
            while True:
                seen[cur] = True
                nxt = pe[cur] if side == 0 else ps[cur]
                if nxt < 0:
                    break
                cur, side, nf = nxt, 1 - side, nf + 1
            if side == 0:
                carriers += 1
                folds.append(nf)
            else:
                past += 1
        for i in free_end:                      # both ends at t = T
            if seen[i]:
                continue
            cur, side = i, 1
            while True:
                seen[cur] = True
                nxt = pe[cur] if side == 0 else ps[cur]
                if nxt < 0:
                    break
                cur, side = nxt, 1 - side
            future += 1
        closed = 0
        for i in np.flatnonzero(~seen):
            if seen[i]:
                continue
            closed += 1
            cur, side = i, 0
            while not seen[cur]:
                seen[cur] = True
                cur = pe[cur] if side == 0 else ps[cur]
                side = 1 - side
        return carriers, future, past, closed, np.array(folds)
