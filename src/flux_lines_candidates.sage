# FL-SP1 (step 27, docs/analysis/flux_lines_and_identity.md §11): candidate momentum
# currents in chord variables, checked in SageMath over QQ, independently of the SymPy
# checks in demo_flux_lines.py (Part D) and of the Lean proofs in lean/Wpmw/FluxLines.lean.
#
# A P-translation-covariant linear current is a multiplier m(Y) acting on rho~(X, Y).
# Continuity fixes Y.m(Y) = -1/2 (V(X+Y) - V(X-Y)). Candidates:
#   chord    -1/2 int_{-1}^{1} grad V(X + sY) ds                (the chord mean, FL5)
#   segment  -grad V(X) - 1/4 int_{-1}^{1} grad_Y R(X, sY) ds    (straight segments, FL5(d))
#   radial   -1/2 (V(X+Y) - V(X-Y)) Y / |Y|^2                  (the momentum-curl-free current)
#   tangent  chord + |Y|^2 T(., Y, Y) - Y T(Y, Y, Y), T = V'''(X) (rotation covariant)
# Run: sage src/flux_lines_candidates.sage   (or run_sage). Prints CHECKS n, FAILURES [].

from sage.version import version as SAGE_VERSION

set_random_seed(27)
CHECKS = 0
FAILURES = []

def check(label, ok):
    global CHECKS
    CHECKS += 1
    if not ok:
        FAILURES.append(label)
    print(("ok   " if ok else "FAIL ") + label)

def generic_V(n, deg):
    U = PolynomialRing(QQ, ['u%d' % i for i in range(n)])
    us = U.gens()
    V = sum(QQ.random_element(num_bound=9, den_bound=5) * prod(u^e for u, e in zip(us, ex))
            for d in range(deg + 1) for ex in WeightedIntegerVectors(d, [1] * n))
    X = vector(QQ, [QQ.random_element(num_bound=5, den_bound=7) for _ in range(n)])
    return U, V, X

def setup(n, deg):
    U, V, X = generic_V(n, deg)
    P = PolynomialRing(QQ, ['y%d' % i for i in range(n)])
    ys = vector(P, P.gens())
    S = PolynomialRing(P, 's'); s = S.gen()
    grad = [V.derivative(u) for u in U.gens()]
    def at(f, pt):          # evaluate a polynomial of U at a point given as a list in some ring
        return f(*pt)
    dV = at(V, list(X + ys)) - at(V, list(X - ys))
    gX = vector(QQ, [at(g, list(X)) for g in grad])
    def int11(f):           # int_{-1}^{1} f ds for f in S
        F = f.integral()
        return F(1) - F(-1)
    chord = vector(P, [-int11(at(g, [x + s * y for x, y in zip(X, ys)])) / 2 for g in grad])
    R = dV - 2 * gX.dot_product(ys)
    gR = [R.derivative(y) for y in P.gens()]
    seg = vector(P, [-gX[k] - int11(gR[k](*[s * y for y in P.gens()])) / 4 for k in range(n)])
    T = lambda a, b, c: sum(V.derivative(U.gens()[i]).derivative(U.gens()[j]).derivative(U.gens()[k])(*X)
                            * a[i] * b[j] * c[k]
                            for i in range(n) for j in range(n) for k in range(n))
    TY = vector(P, [T([1 if l == i else 0 for l in range(n)], ys, ys) for i in range(n)])
    tangent = chord + ys.dot_product(ys) * TY - T(ys, ys, ys) * ys
    return dict(U=U, V=V, X=X, P=P, ys=ys, dV=dV, gX=gX, chord=chord, seg=seg,
                tangent=tangent)

def symmetric(m, P):
    g = P.gens()
    return all(m[j].derivative(g[i]) == m[i].derivative(g[j])
               for i in range(len(g)) for j in range(len(g)))

def continuity(m, d):
    return d['ys'].dot_product(m) + d['dV'] / 2 == 0

for n in (2, 3):
    for deg in (3, 4, 5):
        d = setup(n, deg)
        P, ys = d['P'], d['ys']
        tag = 'n=%d deg=%d' % (n, deg)
        check(tag + ': chord mean satisfies continuity', continuity(d['chord'], d))
        check(tag + ': chord mean has a symmetric derivative', symmetric(d['chord'], P))
        check(tag + ': chord mean at Y = 0 is -grad V(X)',
              vector(QQ, [c.constant_coefficient() for c in d['chord']]) == -d['gX'])
        check(tag + ': straight segments give the chord mean', d['seg'] == d['chord'])
        check(tag + ': tangential addition keeps continuity', continuity(d['tangent'], d))
        check(tag + ': tangential addition is not symmetric', not symmetric(d['tangent'], P))
        # the radial (momentum-curl-free) current is not polynomial: not smooth at Y = 0
        Fr = P.fraction_field()
        rad = [Fr(-d['dV'] * y / 2) / Fr(ys.dot_product(ys)) for y in P.gens()]
        check(tag + ': radial current is not smooth at Y = 0',
              any(r.denominator().degree() > 0 for r in rad))
        # uniqueness in a polynomial ansatz: continuity + symmetry leave one solution
        mons = [P.monomial(*e) for k in range(deg) for e in WeightedIntegerVectors(k, [1] * n)]
        A = PolynomialRing(P.base_ring(), ['a%d' % i for i in range(n * len(mons))])
        PA = PolynomialRing(A, P.variable_names())
        yA = vector(PA, PA.gens())
        mA = vector(PA, [sum(A.gen(k * len(mons) + j) * PA(mons[j]) for j in range(len(mons)))
                         for k in range(n)])
        eqs = list((yA.dot_product(mA) + PA(d['dV']) / 2).coefficients())
        for i in range(n):
            for j in range(i + 1, n):
                eqs += list((mA[j].derivative(PA.gen(i)) - mA[i].derivative(PA.gen(j))).coefficients())
        M = matrix(QQ, [[e.monomial_coefficient(a) for a in A.gens()] for e in eqs])
        b = vector(QQ, [-e.constant_coefficient() for e in eqs])
        check(tag + ': continuity and symmetry fix the polynomial multiplier',
              M.rank() == A.ngens())
        sol = M.solve_right(b)
        msol = vector(P, [sum(sol[k * len(mons) + j] * mons[j] for j in range(len(mons)))
                          for k in range(n)])
        check(tag + ': ... and it is the chord mean', msol == d['chord'])

# rotation covariance (n = 2): both the chord mean and the tangential addition are covariant,
# so covariance does not single out the chord mean
Q = matrix(QQ, [[3/5, -4/5], [4/5, 3/5]])
for deg in (3, 4):
    d = setup(2, deg)
    U, V, X, P, ys = d['U'], d['V'], d['X'], d['P'], d['ys']
    Vrot = V(*(Q.transpose() * vector(U, U.gens())))
    # chord mean of Vrot at (QX, QY), compared with Q times the chord mean of V at (X, Y)
    S = PolynomialRing(P, 's'); s = S.gen()
    QY = Q * ys
    grad = [Vrot.derivative(u) for u in U.gens()]
    def int11(f):
        F = f.integral()
        return F(1) - F(-1)
    chord_rot = vector(P, [-int11(g(*[x + s * y for x, y in zip(Q * X, QY)])) / 2 for g in grad])
    check('deg=%d: chord mean is rotation covariant' % deg, chord_rot == Q * d['chord'])
    def tangent_of(W, Xp, Yv):
        def T3(a, b, c):
            return sum(W.derivative(U.gens()[i]).derivative(U.gens()[j]).derivative(U.gens()[k])(*Xp)
                       * a[i] * b[j] * c[k] for i in range(2) for j in range(2) for k in range(2))
        TY = vector(P, [T3([1 if l == i else 0 for l in range(2)], Yv, Yv) for i in range(2)])
        return Yv.dot_product(Yv) * TY - T3(Yv, Yv, Yv) * Yv
    check('deg=%d: tangential addition is rotation covariant' % deg,
          tangent_of(Vrot, Q * X, QY) == Q * tangent_of(V, X, ys))

print('Sage', SAGE_VERSION)
print('CHECKS', CHECKS)
print('FAILURES', FAILURES)
