"""
The step of wpmwlib/parity_bits.py on a GPU (CUDA through CuPy). All numbers are integers, so
the result is the same bit for bit; Part G of src/demo_parity_bits.py checks that.
"""
from __future__ import annotations

import numpy as np

KERNELS = r"""
typedef unsigned long long u64; typedef long long i64;
#define FP 20
#define HERE int i = blockIdx.x*blockDim.x + threadIdx.x; if (i >= n) return; \
             int w = i % NW, row = i / NW, j = row % NP, top = row - j;
__device__ inline u64 mix(u64 seed, u64 t, u64 w, u64 j) {
  u64 z = (seed ^ (t << 40) ^ (w << 16) ^ (j << 4)) + 0x9E3779B97F4A7C15ull;
  z = (z ^ (z >> 30))*0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27))*0x94D049BB133111EBull;
  return z ^ (z >> 31);
}
extern "C" __global__ void count(const u64* B, int* N, int NP, int NW, int n) {
  HERE N[i] = 64 - 2*__popcll(B[i]);
}
extern "C" __global__ void flow(const int* N, const int* h, i64* z, int NP, int NW, int n) {
  HERE const int* g = h + (i64)w*2*NP + NP - j; i64 s = 0;
  for (int k = 0; k < NP; k++) s += (i64)g[k]*N[(top + k)*NW + w];
  z[i] = s;
}
extern "C" __global__ void flip(const u64* B, u64* C, i64* r, const i64* z, u64 seed, int t,
                                int NP, int NW, int n) {
  HERE i64 a = r[i] + z[i] - z[(top + (j + 1 == NP ? 0 : j + 1))*NW + w];
  i64 e = (a + (1LL << (FP - 1))) >> FP; u64 v = B[i], m = 0;
  if (e) {
    u64 c = e > 0 ? v : ~v; i64 want = e > 0 ? e : -e, g = 0; int k = (int)(mix(seed, t, w, j) & 63);
    while (g < want && c) { u64 x = c & (~0ull << k); if (!x) x = c; x &= ~x + 1; m |= x; c ^= x; g++; k = (k + 27) & 63; }
    a -= (e > 0 ? g : -g)*(1LL << FP);
  }
  r[i] = a; C[i] = v ^ m;
}
extern "C" __global__ void drift(const u64* C, u64* B, int NP, int NW, int n) {
  HERE int s = (j - NP/2) % (64*NW); if (s < 0) s += 64*NW;
  int a = w - s/64, b = s % 64; if (a < 0) a += NW;
  const u64* R = C + (i64)row*NW;
  B[i] = b ? (R[a] << b) | (R[a ? a - 1 : NW - 1] >> (64 - b)) : R[a];
}
"""


def run_gpu(state, steps, copies=1):
    """Advance a ParityBits (rule "remainder") by `steps` on the GPU, in place. With copies > 1 as many
    equal states are advanced together, to time a larger array. Returns the seconds taken."""
    import time

    import cupy as cp
    assert state.rule == 0
    mod = cp.RawModule(code=KERNELS)
    count, flow, flip, drift = (mod.get_function(f) for f in ("count", "flow", "flip", "drift"))
    B = cp.asarray(np.tile(state.B, (copies, 1)))
    r = cp.asarray(np.tile(state.r, (copies, 1)))
    h, C = cp.asarray(state.h), cp.empty_like(B)
    N, z = cp.empty(B.shape, cp.int32), cp.empty(B.shape, cp.int64)
    i = np.int32
    dims, size = (i(state.n_p), i(state.n_w), i(B.size)), ((B.size,), (256,))
    cp.cuda.Device().synchronize()
    t0 = time.time()
    for t in range(state.t, state.t + steps):
        count(*size, (B, N, *dims))
        flow(*size, (N, h, z, *dims))
        flip(*size, (B, C, r, z, state.seed, i(t), *dims))
        drift(*size, (C, B, *dims))
    cp.cuda.Device().synchronize()
    sec = time.time() - t0
    state.B, state.r = cp.asnumpy(B[:state.n_p]).copy(), cp.asnumpy(r[:state.n_p]).copy()
    state.t += steps
    return sec
