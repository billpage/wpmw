"""
The step of wpmwlib/parity_bits.py on a GPU (CUDA through CuPy). All numbers are integers, so
the result is the same bit for bit; Part G of src/demo_parity_bits.py checks that.

One block of threads does the push of one column. It loads the column and its weights into the
block's shared memory once, and each thread then serves one word. A second kernel does the drift.
Note that CuPy, unlike OpenCL, is given the number of blocks and not of threads.
"""
from __future__ import annotations

import time

import numpy as np

HEAD = r"""
typedef unsigned long long u64; typedef long long i64;
#define FP 20
__device__ inline u64 mix(u64 seed, u64 t, u64 w, u64 j) {
  u64 z = (seed ^ (t << 40) ^ (w << 16) ^ (j << 4)) + 0x9E3779B97F4A7C15ull;
  z = (z ^ (z >> 30))*0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27))*0x94D049BB133111EBull;
  return z ^ (z >> 31);
}
"""

PUSH = r"""extern "C" __global__ void push(const u64* B, u64* C, i64* r, const int* h, const u64* seed, int t) {
  __shared__ short N[NP]; __shared__ short2 g[2*NP]; __shared__ i64 z[NP];
#if ACTS
  __shared__ i64 rest[NP];
#endif
  const int w = blockIdx.x % NW, run = blockIdx.x / NW, j = threadIdx.x;
  const i64 i = ((i64)run*NP + j)*NW + w;
  const u64 v = B[i]; const i64 r0 = r[i];
  N[j] = 64 - 2*__popcll(v);
#if ACTS
  rest[j] = r0;
#endif
  for (int q = j; q < 2*NP; q += NP) {                 // a weight as 4096 x + y, so that sums fit an int
    int a = h[(i64)w*2*NP + q]; g[q] = make_short2(a >> 12, a & 4095);
  }
  __syncthreads();
  int hi = 0, lo = 0;
  #pragma unroll 8
  for (int k = 0; k < NP; k++) { short2 a = g[NP - j + k]; int n = N[k]; hi += (int)a.x*n; lo += (int)a.y*n; }
  i64 me = (i64)hi*4096 + lo;
#if ACTS
  i64 q = 0;
  for (int k = 0; k < NP; k++) { short2 a = g[NP - j + k]; q += (i64)((int)a.x*4096 + a.y)*rest[k]; }
  me += q >> (FP - 1);
#endif
  z[j] = me;
  __syncthreads();
  i64 a = r0 + me - z[j + 1 == NP ? 0 : j + 1];
  const i64 e = (a + (1LL << (FP - 1))) >> FP; u64 m = 0;
  if (e) {
    u64 c = e > 0 ? v : ~v; i64 want = e > 0 ? e : -e, got = 0; int k = (int)(mix(seed[run], t, w, j) & 63);
    while (got < want && c) {
      u64 x = c & (~0ull << k); if (!x) x = c;
      x &= ~x + 1; m |= x; c ^= x; got++; k = (k + 27) & 63;
    }
    a -= (e > 0 ? got : -got)*(1LL << FP);
  }
  r[i] = a; C[i] = v ^ m;
}
"""

PUSH_TWO = r"""__device__ inline u64 pick(u64 c, u64 first, int k) {
  u64 x = c & first; if (!x) x = c;
  u64 y = x & (~0ull << k); if (!y) y = x;
  return y & (~y + 1);
}
extern "C" __global__ void push(const u64* B, u64* C, const u64* D, u64* F, const int* h, const u64* seed, int t) {
  __shared__ short N[NP]; __shared__ short2 g[2*NP]; __shared__ i64 E[NP];
  const int w = blockIdx.x % NW, run = blockIdx.x / NW, j = threadIdx.x, K = 1 << LK, Q = FP - LK;
  const i64 i = ((i64)run*NP + j)*NW + w;
  u64 b = B[i], d = D[i];
  N[j] = K*(64 - 2*__popcll(b)) + 64 - 2*__popcll(d);
  for (int q = j; q < 2*NP; q += NP) { int a = h[(i64)w*2*NP + q]; g[q] = make_short2(a >> 12, a & 4095); }
  __syncthreads();
  int hi = 0, lo = 0;
  #pragma unroll 8
  for (int k = 0; k < NP; k++) { short2 a = g[NP - j + k]; int n = N[k]; hi += (int)a.x*n; lo += (int)a.y*n; }
  const i64 me = ((((i64)hi*4096 + lo) >> LK) + (i64)(mix(seed[run], t, w, j + NP) >> (64 - Q))) >> Q;
  E[j] = me;
  __syncthreads();
  const i64 e = me - E[j + 1 == NP ? 0 : j + 1];
  if (e) {
    const int top = TRADE == 1 ? 32 + K : 65, low = TRADE == 1 ? 32 - K : -1, k = (int)(mix(seed[run], t, w, j) & 63);
    const int m = 64 - __popcll(d); i64 M = m + e; int p = k;
#if TRADE == 2
    const int up = e > 0;
    for (i64 n = up ? e : -e; n; n--) {
      const u64 c = up ? b | d : ~(b & d); if (!c) break;
      const u64 x = pick(c, LEAN ? (up ? b & ~d : ~b & d) : ~0ull, p);
      b ^= x & (up ? ~d : d); d ^= x; p = (p + 27) & 63;
    }
#else
    while (M >= top && b) { b ^= pick(b, LEAN ? ~d : ~0ull, p); M -= K; p = (p + 27) & 63; }
    while (M <= low && ~b) { b ^= pick(~b, LEAN ? d : ~0ull, p); M += K; p = (p + 27) & 63; }
    if (M > 64) M = 64; else if (M < 0) M = 0;
    const int up = M > m; int n = up ? (int)M - m : m - (int)M; p = (k + 11) & 63;
    for (; n; n--) { d ^= pick(up ? d : ~d, ~0ull, p); p = (p + 27) & 63; }
#endif
  }
  C[i] = b; F[i] = d;
}
"""

DRIFT = r"""extern "C" __global__ void drift(const u64* C, u64* B, const i64* r, i64* R, i64 n) {
  const i64 i = (i64)blockIdx.x*blockDim.x + threadIdx.x; if (i >= n) return;
  const int w = i % NW; const i64 row = i / NW; const int j = row % NP;
  int s = (j - NP/2) % (64*NW); if (s < 0) s += 64*NW;
  int a = w - s/64, b = s % 64; if (a < 0) a += NW;
  const int p = a ? a - 1 : NW - 1; const u64* D = C + row*NW;
  B[i] = b ? (D[a] << b) | (D[p] >> (64 - b)) : D[a];
#if CARRIED
  const i64* q = r + row*NW; R[i] = q[a] - ((q[a]*b) >> 6) + ((q[p]*b) >> 6);
#endif
}
"""


class GpuRuns:
    """One or more ParityBits of the same lattice, potential and rule (they may differ in seed and start),
    advanced together. run(steps) returns the seconds taken; fetch() copies the state back to them."""

    def __init__(self, states):
        import cupy as cp
        self.cp, self.states = cp, list(states)
        s = self.states[0]
        assert s.rule == 0 and s.n_p <= 1024 and abs(s.h).max() < 2 ** 27
        assert all(np.array_equal(q.h, s.h) and (q.t, q.acts, q.carried) == (s.t, s.acts, s.carried) for q in self.states)
        mod = cp.RawModule(code=HEAD + PUSH + DRIFT, options=(f"-DNP={s.n_p}", f"-DNW={s.n_w}", f"-DACTS={int(s.acts)}",
                                                  f"-DCARRIED={int(s.carried)}"))
        self.push, self.drift = mod.get_function("push"), mod.get_function("drift")
        self.B = cp.asarray(np.concatenate([q.B for q in self.states]))
        self.r = cp.asarray(np.concatenate([q.r for q in self.states]))
        self.C, self.R = cp.empty_like(self.B), cp.empty_like(self.r)
        self.h, self.seed, self.t = cp.asarray(s.h), cp.asarray(np.array([q.seed for q in self.states], np.uint64)), s.t

    def run(self, steps):
        s, n = self.states[0], self.B.size
        wait = self.cp.cuda.Device().synchronize
        columns, words = ((len(self.states) * s.n_w,), (s.n_p,)), (((n + 255) // 256,), (256,))
        wait()
        t0 = time.time()
        for t in range(self.t, self.t + steps):
            self.push(*columns, (self.B, self.C, self.r, self.h, self.seed, np.int32(t)))
            self.drift(*words, (self.C, self.B, self.r, self.R, np.int64(n)))
            if s.carried:
                self.r, self.R = self.R, self.r
        wait()
        self.t += steps
        return time.time() - t0

    def fetch(self):
        B, r = self.cp.asnumpy(self.B), self.cp.asnumpy(self.r)
        for i, s in enumerate(self.states):
            rows = slice(i * s.n_p, (i + 1) * s.n_p)
            s.B, s.r, s.t = B[rows].copy(), r[rows].copy(), self.t
        return self.states


class GpuTwoBits:
    """The same for states of the class TwoBits."""

    def __init__(self, states):
        import cupy as cp
        self.cp, self.states = cp, list(states)
        s = self.states[0]
        like = lambda q: (q.t, q.K, q.trade, q.lean)
        assert s.n_p <= 192 and abs(s.h).max() < 2 ** 23    # so that the sums fit an int
        assert all(np.array_equal(q.h, s.h) and like(q) == like(s) for q in self.states)
        mod = cp.RawModule(code=HEAD + PUSH_TWO + DRIFT, options=(
            f"-DNP={s.n_p}", f"-DNW={s.n_w}", f"-DLK={s.lk}", f"-DTRADE={s.trade}", f"-DLEAN={int(s.lean)}", "-DCARRIED=0"))
        self.push, self.drift = mod.get_function("push"), mod.get_function("drift")
        self.B, self.D = (cp.asarray(np.concatenate([getattr(q, k) for q in self.states])) for k in "BD")
        self.C, self.F, self.none = cp.empty_like(self.B), cp.empty_like(self.B), cp.zeros(1, cp.int64)
        self.h, self.seed, self.t = cp.asarray(s.h), cp.asarray(np.array([q.seed for q in self.states], np.uint64)), s.t

    def run(self, steps):
        s, n = self.states[0], self.B.size
        wait = self.cp.cuda.Device().synchronize
        columns, words = ((len(self.states) * s.n_w,), (s.n_p,)), (((n + 255) // 256,), (256,))
        wait()
        t0 = time.time()
        for t in range(self.t, self.t + steps):
            self.push(*columns, (self.B, self.C, self.D, self.F, self.h, self.seed, np.int32(t)))
            self.drift(*words, (self.C, self.B, self.none, self.none, np.int64(n)))
            self.drift(*words, (self.F, self.D, self.none, self.none, np.int64(n)))
        wait()
        self.t += steps
        return time.time() - t0

    def fetch(self):
        B, D = self.cp.asnumpy(self.B), self.cp.asnumpy(self.D)
        for i, s in enumerate(self.states):
            rows = slice(i * s.n_p, (i + 1) * s.n_p)
            s.B, s.D, s.t = B[rows].copy(), D[rows].copy(), self.t
        return self.states


def gpu_runs(states):
    """GpuRuns or GpuTwoBits, whichever the states need."""
    return (GpuTwoBits if hasattr(states[0], "D") else GpuRuns)(states)
