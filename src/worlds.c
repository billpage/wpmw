/* Worlds that own their clocks (step 32, section 16): Newton, clock, and pushes by the company. hbar = 1.
   Compiled and called by study_worlds_benchmarks.py:
     gcc -O3 -march=native -ffast-math -fopenmp -shared -fPIC worlds.c -o libworlds.so -lm

   Two engines, same rule:
   1. steps():  d = 1 or 2, the company is added up on a grid.
        V = sum_a U_a(q_a) + c q1 q2 + W(q1 - q2),  W(r) = w0 exp(-r^2 / 2 b^2)
        U: type 0 Morse D (1 - exp(-a q))^2, par = {D, a};  type 1 quartic c2 q^2 + c4 q^4, par = {c2, c4}
        type 2 (step 34): U_1 is the Morse bond, U_2 a harmonic trap of stiffness worlds_trap
        partner packet g = exp(-s'As/2 - i ch s'Ks); K holds c, so the exchange term is R1(q1,s1) + R2(q2,s2).
   2. fsteps(): any d <= 16, no grid: a trap for each of d particles and W between every two.

   A push along a direction a (one momentum, or p_i + l, p_j - l) keeps the worlds' rank in l; the
   distribution over l is a Fourier series, integrated exactly and inverted by Newton's method. */
#include <complex.h>
#include <math.h>
#include <omp.h>
#include <stdlib.h>
#include <string.h>
typedef double complex cd;
#define NS 128
double worlds_trap = 1.0;  /* type 2 only */
double worlds_floor = 1e-3; /* weights 1/sqrt(n): n is never taken smaller than this times its largest value */
typedef struct {
  int d, type, nx;
  double x0, dx, m, par[2], c, K[3], A[3], S, w0, b;
  int single;
} Sys; /* K,A: 11,12,22; S: reach of the packet */
static inline double U(const Sys *s, double q) {
  if (s->type != 1) {
    double e = 1 - exp(-s->par[1] * q);
    return s->par[0] * e * e;
  }
  double q2 = q * q;
  return s->par[0] * q2 + s->par[1] * q2 * q2;
}
static inline double dU(const Sys *s, double q) {
  if (s->type != 1) {
    double e = exp(-s->par[1] * q);
    return 2 * s->par[0] * s->par[1] * e * (1 - e);
  }
  return 2 * s->par[0] * q + 4 * s->par[1] * q * q * q;
}
/* the second coordinate */
static inline double U2(const Sys *s, double q) { return s->type == 2 ? 0.5 * worlds_trap * q * q : U(s, q); }
static inline double dU2(const Sys *s, double q) { return s->type == 2 ? worlds_trap * q : dU(s, q); }
static inline double Wp(const Sys *s, double r) { return s->w0 * exp(-r * r / (2 * s->b * s->b)); }
static inline double dWp(const Sys *s, double r) { return -r / (s->b * s->b) * Wp(s, r); }
static double Vt(const Sys *s, const double *q) {
  double v = U(s, q[0]);
  if (s->d == 2) {
    v += U2(s, q[1]) + s->c * q[0] * q[1];
    if (s->w0 != 0) v += Wp(s, q[0] - q[1]);
  }
  return v;
}
static void force(const Sys *s, const double *q, double *f) {
  f[0] = -dU(s, q[0]);
  if (s->d == 2) {
    f[0] -= s->c * q[1];
    f[1] = -dU2(s, q[1]) - s->c * q[0];
    if (s->w0 != 0) {
      double e = dWp(s, q[0] - q[1]);
      f[0] -= e;
      f[1] += e;
    }
  }
}
static inline void range(const Sys *s, double q, int *i0, int *n) {
  int a = (int)ceil((q - s->S - s->x0) / s->dx), b = (int)floor((q + s->S - s->x0) / s->dx);
  if (a < 0) a = 0;
  if (b > s->nx - 1) b = s->nx - 1;
  *i0 = a;
  *n = b - a + 1;
  if (*n < 0) *n = 0;
  if (*n > NS) *n = NS;
}
static inline cd gg(const Sys *s, double u, double v, double ch) {
  double a = s->A[0] * u * u, k = s->K[0] * u * u;
  if (s->d == 2) {
    a += 2 * s->A[1] * u * v + s->A[2] * v * v;
    k += 2 * s->K[1] * u * v + s->K[2] * v * v;
  }
  return exp(-0.5 * a) * cexp(-I * ch * k);
}
static inline void ph(cd *e, int n, double p, double u0, double dx, double sgn) {
  cd z = cexp(I * sgn * p * u0), w = cexp(I * sgn * p * dx);
  for (int i = 0; i < n; i++) {
    e[i] = z;
    z *= w;
  }
}

void company(const Sys *s, long N, const double *q, const double *p, const double *th, const double *n, double ch,
             cd *psi) {
  long G = s->d == 2 ? (long)s->nx * s->nx : s->nx;
  double mx = 0;
  for (long k = 0; k < N; k++)
    if (n[k] > mx) mx = n[k];
  memset(psi, 0, G * sizeof(cd));
#pragma omp parallel
  {
    cd *loc = calloc(G, sizeof(cd)), e1[NS], e2[NS];
#pragma omp for schedule(static)
    for (long k = 0; k < N; k++) {
      const double *Q = q + s->d * k, *P = p + s->d * k;
      cd a = cexp(I * th[k]) / sqrt(fmax(n[k], worlds_floor * mx));
      int i0, n0, j0 = 0, m0 = 1;
      range(s, Q[0], &i0, &n0);
      double u0 = s->x0 + i0 * s->dx - Q[0];
      ph(e1, n0, P[0], u0, s->dx, 1);
      if (s->d == 1) {
        for (int i = 0; i < n0; i++) loc[i0 + i] += a * conj(gg(s, u0 + i * s->dx, 0, ch)) * e1[i];
      } else {
        range(s, Q[1], &j0, &m0);
        double v0 = s->x0 + j0 * s->dx - Q[1];
        ph(e2, m0, P[1], v0, s->dx, 1);
        for (int i = 0; i < n0; i++) {
          cd b = a * e1[i];
          double u = u0 + i * s->dx;
          cd *r = loc + (long)(i0 + i) * s->nx + j0;
          /* gaussian in v by recurrence */
          cd c0 = gg(s, u, v0, ch), c1 = gg(s, u, v0 + s->dx, ch) / c0,
             c2 = cexp(-(s->A[2] + 2 * I * ch * s->K[2]) * s->dx * s->dx);
          for (int j = 0; j < m0; j++) {
            r[j] += b * conj(c0) * e2[j];
            c0 *= c1;
            c1 *= c2;
          }
        }
      }
    }
#pragma omp critical
    for (long i = 0; i < G; i++) psi[i] += loc[i];
    free(loc);
  }
}

/* push along one momentum: h(s) at u0 + i dx; returns new p, turns the clock */
static double push(const cd *h0, const cd *h1, int n, double u0, double dx, double p, double *th, double *dens) {
  static const double PI = 3.14159265358979323846;
  cd r0[2 * NS], r1[2 * NS];
  double lim = PI / dx;
  for (int m = 0; m < n; m++) {
    cd a = 0, b = 0;
    for (int i = m; i < n; i++) {
      a += h0[i] * conj(h0[i - m]);
      b += h1[i] * conj(h1[i - m]);
    }
    r0[m] = a;
    r1[m] = b;
  }
  /* n(p) = r0 + 2 Re sum r_m e^{-ipm dx}; C(p) from -lim */
  double t0 = creal(r0[0]), t1 = creal(r1[0]);
  if (t0 <= 0 || t1 <= 0) return p;
#define CDF(r, P, C, D)                                                                                              \
  {                                                                                                                  \
    C = creal(r[0]) * ((P) + lim);                                                                                   \
    D = creal(r[0]);                                                                                                 \
    cd w = cexp(-I * (P) * dx), z = 1;                                                                               \
    double sg = 1;                                                                                                   \
    for (int m = 1; m < n; m++) {                                                                                    \
      z *= w;                                                                                                        \
      sg = -sg;                                                                                                      \
      cd y = r[m] * z;                                                                                               \
      D += 2 * creal(y);                                                                                             \
      C += 2 * creal((y - r[m] * sg) * I / (m * dx));                                                                \
    }                                                                                                                \
  }
  double C0, D0, C, D, x = p;
  CDF(r0, p, C0, D0);
  C0 *= t1 / t0;
  double lo = -lim, hi = lim;
  CDF(r1, x, C, D);
  for (int it = 0; it < 40; it++) {
    double e = C - C0;
    if (e > 0)
      hi = x;
    else
      lo = x;
    if (fabs(e) < 1e-10 * t1 * lim) break;
    double y = D > 0 ? x - e / D : 0;
    if (!(D > 0) || y <= lo || y >= hi || fabs(y - x) > 0.5)
      y = (fabs(hi - lo) > 1.0) ? (e > 0 ? fmax(x - 0.5, 0.5 * (x + lo)) : fmin(x + 0.5, 0.5 * (x + hi)))
                                : 0.5 * (lo + hi);
    if (fabs(y - x) < 1e-11) break;
    x = y;
    CDF(r1, x, C, D);
  }
  cd f0 = 0, f1 = 0, w0 = cexp(-I * p * dx), w1 = cexp(-I * x * dx), z0 = cexp(-I * p * u0), z1 = cexp(-I * x * u0);
  for (int i = 0; i < n; i++) {
    f0 += h0[i] * z0;
    f1 += h1[i] * z1;
    z0 *= w0;
    z1 *= w1;
  }
  *th += carg(f1 * conj(f0));
  *dens = creal(f1 * conj(f1));
  return x;
}

/* mode 0: only read Phi at the worlds (clock and n); mode 1: contact for a time dt */
void contact(const Sys *s, long N, double *q, double *p, double *th, double *n, const cd *psi, double ch, double dt,
             int mode) {
#pragma omp parallel for schedule(dynamic, 256)
  for (long k = 0; k < N; k++) {
    double *Q = q + s->d * k, *P = p + s->d * k;
    int i0, n0;
    range(s, Q[0], &i0, &n0);
    double u0 = s->x0 + i0 * s->dx - Q[0];
    cd h0[NS], h1[NS], t1[NS];
    double V1 = U(s, Q[0]), d1 = dU(s, Q[0]);
    for (int i = 0; i < n0; i++) {
      double u = u0 + i * s->dx;
      t1[i] = cexp(-I * dt * (U(s, Q[0] + u) - V1 - d1 * u - 0.5 * s->K[0] * u * u));
    }
    if (s->d == 1) {
      for (int i = 0; i < n0; i++) h0[i] = gg(s, u0 + i * s->dx, 0, ch) * psi[i0 + i];
    } else {
      int j0, m0;
      range(s, Q[1], &j0, &m0);
      double v0 = s->x0 + j0 * s->dx - Q[1];
      cd e2[NS], e1[NS], t2[NS], f[NS][NS];
      ph(e2, m0, P[1], v0, s->dx, -1);
      cd c2 = cexp(-(s->A[2] + 2 * I * ch * s->K[2]) * s->dx * s->dx);
      for (int i = 0; i < n0; i++) {
        double u = u0 + i * s->dx;
        cd c0 = gg(s, u, v0, ch), c1 = gg(s, u, v0 + s->dx, ch) / c0, a = 0;
        const cd *r = psi + (long)(i0 + i) * s->nx + j0;
        for (int j = 0; j < m0; j++) {
          f[i][j] = c0 * r[j];
          a += f[i][j] * e2[j];
          c0 *= c1;
          c1 *= c2;
        }
        h0[i] = a;
      }
      if (mode) {
        if (s->single) {
          for (int i = 0; i < n0; i++) h1[i] = h0[i] * t1[i];
          P[0] = push(h0, h1, n0, u0, s->dx, P[0], &th[k], &n[k]);
        }
        double V2 = U2(s, Q[1]), d2 = dU2(s, Q[1]);
        ph(e1, n0, P[0], u0, s->dx, -1);
        for (int j = 0; j < m0; j++) {
          double v = v0 + j * s->dx;
          t2[j] = cexp(-I * dt * (U2(s, Q[1] + v) - V2 - d2 * v - 0.5 * s->K[2] * v * v));
          h0[j] = 0;
        }
        for (int i = 0; i < n0; i++) {
          cd a = t1[i] * e1[i];
          for (int j = 0; j < m0; j++) h0[j] += a * f[i][j];
        }
        for (int j = 0; j < m0; j++) h1[j] = h0[j] * t2[j];
        if (s->single) P[1] = push(h0, h1, m0, v0, s->dx, P[1], &th[k], &n[k]);
        if (s->w0 != 0) { /* contact of the two particles: a push of the relative momentum, p1 + l, p2 - l; conjugate
                             to r = s1 - s2 */
          int M = n0 + m0 - 1;
          cd a0[2 * NS], a1[2 * NS];
          double r0 = Q[0] - Q[1], W0 = Wp(s, r0), W1 = dWp(s, r0), rr = u0 - v0 - (m0 - 1) * s->dx;
          ph(e1, n0, P[0], u0, s->dx, -1);
          ph(e2, m0, P[1], v0, s->dx, -1);
          for (int m = 0; m < M; m++) a0[m] = 0;
          for (int i = 0; i < n0; i++) {
            cd a = e1[i] * (s->single ? t1[i] : 1);
            for (int j = 0; j < m0; j++) a0[i - j + m0 - 1] += a * f[i][j] * e2[j] * (s->single ? t2[j] : 1);
          }
          for (int m = 0; m < M; m++) {
            double y = rr + m * s->dx;
            a1[m] = a0[m] * cexp(-I * dt * (Wp(s, r0 + y) - W0 - W1 * y));
          }
          double l = push(a0, a1, M, rr, s->dx, 0.0, &th[k], &n[k]);
          P[0] += l;
          P[1] -= l;
        }
        continue;
      }
    }
    if (mode) {
      for (int i = 0; i < n0; i++) h1[i] = h0[i] * t1[i];
      P[0] = push(h0, h1, n0, u0, s->dx, P[0], &th[k], &n[k]);
    } else {
      cd a = 0;
      for (int i = 0; i < n0; i++) a += h0[i] * cexp(-I * P[0] * (u0 + i * s->dx));
      th[k] = carg(a);
      n[k] = creal(a * conj(a));
    }
  }
}

void newton(const Sys *s, long N, double *q, double *p, double *th, double dt, int first) {
#pragma omp parallel for schedule(static)
  for (long k = 0; k < N; k++) {
    double *Q = q + s->d * k, *P = p + s->d * k, f[2];
    for (int o = 0; o < 2; o++) {
      if ((o == 0) == (first != 0)) {
        double e = 0;
        for (int a = 0; a < s->d; a++) {
          Q[a] += 0.5 * dt * P[a] / s->m;
          e += P[a] * P[a];
        }
        th[k] += 0.25 * dt * e / s->m;
      } else {
        force(s, Q, f);
        for (int a = 0; a < s->d; a++) P[a] += 0.5 * dt * f[a];
        th[k] -= 0.5 * dt * Vt(s, Q);
      }
    }
  }
}

/* ns steps of length dt; psi returns the company at the end; exchange = 0: Newton and clock only */
void steps(const Sys *s, long N, double *q, double *p, double *th, double *n, double dt, int ns, cd *psi,
           int exchange) {
  for (int t = 0; t < ns; t++) {
    newton(s, N, q, p, th, dt, 1);
    if (exchange) {
      company(s, N, q, p, th, n, 0.25 * dt, psi);
      contact(s, N, q, p, th, n, psi, 0.25 * dt, dt, 1);
    }
    newton(s, N, q, p, th, dt, 0);
  }
  company(s, N, q, p, th, n, 0, psi);
}

/* No grid: D particles on a line in a trap U with stiffness kap (packet width al = sqrt(m kap)), every two repelling
   by Wp. The company is the list of worlds; the amplitude along one relative momentum is a sum of Gaussians in r =
   s_i - s_j. */
typedef struct {
  int d;
  double kap, al, m, w0, b, dr;
  int M;
} Free;
static void fforce(const Free *s, const double *q, double *f, double *V) {
  double v = 0, b2 = s->b * s->b;
  for (int i = 0; i < s->d; i++) {
    f[i] = -s->kap * q[i];
    v += 0.5 * s->kap * q[i] * q[i];
  }
  for (int i = 0; i < s->d; i++)
    for (int j = 0; j < i; j++) {
      double r = q[i] - q[j], w = s->w0 * exp(-r * r / 2 / b2);
      v += w;
      f[i] += r / b2 * w;
      f[j] -= r / b2 * w;
    }
  *V = v;
}
static void fnewton(const Free *s, long N, double *q, double *p, double *th, double dt, int first) {
  int d = s->d;
#pragma omp parallel for schedule(static)
  for (long k = 0; k < N; k++) {
    double f[16], V, *Q = q + d * k, *P = p + d * k;
    for (int o = 0; o < 2; o++)
      if ((o == 0) == (first != 0)) {
        double e = 0;
        for (int a = 0; a < d; a++) {
          Q[a] += 0.5 * dt * P[a] / s->m;
          e += P[a] * P[a];
        }
        th[k] += 0.25 * dt * e / s->m;
      } else {
        fforce(s, Q, f, &V);
        for (int a = 0; a < d; a++) P[a] += 0.5 * dt * f[a];
        th[k] -= 0.5 * dt * V;
      }
  }
}
/* contact of particles ia, ja in every world; returns the mean number of neighbours used */
static double fpair(const Free *s, long N, double *q, double *p, double *th, double *n, double ch, double dt, int ia,
                    int ja) {
  int d = s->d, M = s->M;
  double al = s->al, mx = 0;
  cd Bc = al - 2 * I * ch * s->kap;
  for (long k = 0; k < N; k++)
    if (n[k] > mx) mx = n[k];
  cd *a = malloc(N * sizeof(cd));
  for (long k = 0; k < N; k++) a[k] = cexp(I * th[k]) / sqrt(fmax(n[k], worlds_floor * mx));
  double *np = malloc(N * sizeof(double)), *nt = malloc(N * sizeof(double)), *nn = malloc(N * sizeof(double)),
         cnt = 0;
  memcpy(nt, th, N * sizeof(double));
  memcpy(nn, n, N * sizeof(double));
#pragma omp parallel for schedule(dynamic, 32) reduction(+ : cnt)
  for (long w = 0; w < N; w++) {
    const double *Q = q + d * w, *P = p + d * w;
    cd h0[2 * NS], h1[2 * NS];
    for (int m = 0; m <= 2 * M; m++) h0[m] = 0;
    double r0 = Q[ia] - Q[ja], b2 = s->b * s->b, W0 = s->w0 * exp(-r0 * r0 / 2 / b2), W1 = -r0 / b2 * W0;
    for (long k = 0; k < N; k++) {
      const double *Qk = q + d * k, *Pk = p + d * k;
      double e = 0;
      int t;
      for (t = 0; t < d; t++) {
        double x = Q[t] - Qk[t], y = P[t] - Pk[t];
        e += 0.25 * (al * x * x + y * y / al);
        if (e > 16) break;
      }
      if (t < d) continue;
      cnt += 1;
      cd E = 0, bi = 0, bj = 0;
      for (t = 0; t < d; t++) {
        double x = Q[t] - Qk[t];
        cd b = -Bc * x + I * (Pk[t] - P[t]);
        E += -0.5 * Bc * x * x + I * Pk[t] * x;
        if (t == ia)
          bi = b;
        else if (t == ja)
          bj = b;
        else
          E += b * b / (4 * al);
      }
      E += (bi + bj) * (bi + bj) / (8 * al);
      cd z = cexp(0.5 * (bi - bj) * s->dr), y = a[k] * cexp(E - 0.5 * (bi - bj) * s->dr * M);
      double G = exp(-0.5 * al * s->dr * s->dr * M * M), g1 = exp(0.5 * al * s->dr * s->dr * (2 * M - 1)),
             g2 = exp(-al * s->dr * s->dr);
      for (int m = 0; m <= 2 * M; m++) {
        h0[m] += y * G;
        y *= z;
        G *= g1;
        g1 *= g2;
      }
    }
    for (int m = 0; m <= 2 * M; m++) {
      double y = (m - M) * s->dr, r = r0 + y;
      h1[m] = h0[m] * cexp(-I * dt * (s->w0 * exp(-r * r / 2 / b2) - W0 - W1 * y));
    }
    np[w] = push(h0, h1, 2 * M + 1, -M * s->dr, s->dr, 0.0, &nt[w], &nn[w]);
  }
  for (long w = 0; w < N; w++) {
    p[d * w + ia] += np[w];
    p[d * w + ja] -= np[w];
    th[w] = nt[w];
    n[w] = nn[w];
  }
  free(a);
  free(np);
  free(nt);
  free(nn);
  return cnt / N;
}
double fsteps(const Free *s, long N, double *q, double *p, double *th, double *n, double dt, int ns, int exchange) {
  double c = 0;
  for (int t = 0; t < ns; t++) {
    fnewton(s, N, q, p, th, dt, 1);
    if (exchange)
      for (int i = 1; i < s->d; i++)
        for (int j = 0; j < i; j++) c = fpair(s, N, q, p, th, n, 0.25 * dt, dt, i, j);
    fnewton(s, N, q, p, th, dt, 0);
  }
  return c;
}
