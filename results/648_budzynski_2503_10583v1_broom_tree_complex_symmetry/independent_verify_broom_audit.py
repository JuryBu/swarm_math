"""Independent rational graph, phase, Fourier and boundary-form audit (no external packages).
Finite deficient domain models are graph sections, not densely defined operators in finite dimension.
The polar and tail identities they test are not numerical proofs of an infinite-dimensional assertion.
"""
import sys
from fractions import Fraction as F
from itertools import product
from math import comb

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
counts = {}


def ck(label, pred):
    if not pred:
        raise ValueError(label)
    counts[label] = counts.get(label, 0) + 1


def dot(x, y):
    if len(x) != len(y):
        raise ValueError("dimension")
    return sum(a * b for a, b in zip(x, y))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def sc(a, x):
    return tuple(a * b for b in x)


def unit(n, j):
    return tuple(int(i == j) for i in range(n))


def zero(n):
    return unit(n, -1)


def basis(n):
    return [unit(n, j) for j in range(n)]


def tr(M):
    return tuple(zip(*M))


def mv(M, x):
    return tuple(dot(row, x) for row in M)


def mm(A, B):
    return tr([mv(A, col) for col in tr(B)])


def calc_cols(fun, n):
    return tr([fun(v) for v in basis(n)])


def mat_inner(x, y):
    # First-linear Hermitian pairing of pairs of real vectors.
    return dot(x[0], y[0]) + dot(x[1], y[1]), dot(x[1], y[0]) - dot(x[0], y[1])


def zprod(x, y):
    return x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def conj(x):
    return x[0], -x[1]


def anti(C, x):
    return C(x[0]), sc(-1, C(x[1]))


def cz_checks(C, n):
    for j in range(n):
        x = (unit(n, j), sc(2, unit(n, (j + 1) % n)))
        y = (unit(n, (j + 1) % n), unit(n, j))
        ix = (sc(-1, x[1]), x[0])
        cx = anti(C, x)
        ck("antilinear involution", anti(C, cx) == x and anti(C, ix) == (cx[1], sc(-1, cx[0])))
        ck("antiunitarity", mat_inner(cx, anti(C, y)) == mat_inner(y, x))


def square_polar():
    # Genuine square SPD matrices and a nonreducing F=Re2; finite polar is only partial.
    B = ((3, 4), (4, 8))
    D = ((1, F(-1, 2)), (F(-1, 2), F(3, 8)))
    P = ((1, 0), (0, 0))
    V = ((F(3, 5), F(4, 5)), (0, 0))
    A = mm(P, B)
    L = mm(tr(V), A)
    ck("square inverse noninvariance", mm(B, D) == tuple(basis(2)) and mv(B, (0, 1))[0] != 0)
    ck("square modulus", mm(L, L) == mm(tr(A), A) and L == tr(L) and L[0][0] > 0)
    ck("square polar", mm(V, L) == A and mm(V, tr(V)) == P and mm(tr(V), V) != tuple(basis(2)))
    ck("square adjoint", tr(A) == mm(B, P) and mm(B, V) == L)
    ck("square symmetric product", mm(V, D) == tr(mm(V, D)))
    ck("lost finite hypothesis", mv(A, (-4, 3)) == (0, 0) and mv(B, (-4, 3)) == (0, 8))


def positive_defect(m):
    # M = R^m (+) R^2 in an orthogonal frame. Columns of B tilt through all m missing axes.
    # On projecting B:E_in -> M, the polar is V=(0;I), |PB|=L, nonscalar and not diagonal.
    k = 2
    n = m + k
    L = ((2, 1), (1, 3))
    Li = ((F(3, 5), F(-1, 5)), (F(-1, 5), F(2, 5)))
    ck("positive modulus", 2 > 0 and 2 * 3 - 1 > 0 and mm(L, Li) == tuple(basis(k)))
    Z = tuple((i + 1, 1 - i) for i in range(m))
    B = Z + L
    V = lambda x: zero(m) + tuple(x)
    P = lambda x: zero(m) + tuple(x[m:])
    A = calc_cols(lambda x: P(mv(B, x)), k)
    ck("tilted range", any(any(x) for x in Z) and P(mv(B, (1, 0))) != mv(B, (1, 0)))
    for x in basis(k):
        ck("polar and adjoint", mv(A, x) == V(mv(L, x)) and mv(tr(B), V(x)) == mv(L, x))
    for w in basis(n):
        ck("rectangular adjoint", mv(tr(A), w) == mv(tr(B), P(w)))

    def d_ext(x):
        return mv(Li, x[m:])

    def in_E(x):
        return mv(B, d_ext(x)) == x

    # Positive-length a aligned with first F direction; other F coordinates are fixed (real form).
    a = sc(7, unit(n, 0))
    Ndim = 1 + n + k

    def C(p):
        return (p[1], p[0]) + p[2:1 + m] + p[1 + n:] + p[1 + m:1 + n]

    def N(p):
        return (0,) + sc(p[0], a) + d_ext(p[1:1 + n])

    cz_checks(C, Ndim)
    Nm = calc_cols(N, Ndim)
    for w in basis(Ndim):
        ck("square-zero extension", N(N(w)) == zero(Ndim) and C(mv(tr(Nm), C(w))) == N(w))
    ck("strict extra graph vector", not in_E(unit(n, 0)) and N(unit(Ndim, 1)) == zero(Ndim))
    for f in basis(m):
        ck("defect not accidental", not in_E(f + zero(k)))
    dom = [(1,) + zero(n + k)] + [(0,) + mv(B, e) + zero(k) for e in basis(k)]
    dom += [(0,) + zero(n) + y for y in basis(k)]
    for p, q in product(dom, repeat=2):
        x, u = p[1:1 + n], q[1:1 + n]
        rhs = 7 * p[0] * q[0] + dot(V(d_ext(x)), u)
        ck("positive bilinear", dot(N(p), C(q)) == rhs == dot(N(q), C(p)))
    for e in basis(k):
        ck("restricted inverse", d_ext(mv(B, e)) == e)
    ck("leaf defect count", n + 1 - 1 - k == m)
    if m == 1:
        # Extra g completes middle domain; N maps root and V(R^2) bijectively to g plus leaves.
        for v in basis(n):
            x = mv(B, d_ext(v))
            ck("one new graph column", add(v, sc(-1, x))[1:] == zero(k))


def zero_defect():
    # E=span(e1,e3) in R^3; D is SPD. Intrinsic E coordinates follow the basis (e1,e3).
    # Restricting D to E models loss of ambient density; its finite adjoint is a relation.
    h = (0, 0, 1)
    g = (0, F(3, 5), F(4, 5))
    a = sc(5, g)
    D = ((2, 0, 0), (0, 6, 3), (0, 3, 4))
    ins = lambda v: (v[0], 0, v[1])
    Q = lambda x: (x[0], x[1], 0)
    U = ((1, 0), (0, 1), (0, 0))
    V = ((1, 0), (0, F(-4, 5)), (0, F(3, 5)))
    L = ((2, 0), (0, 3))
    W = mm(V, tr(U))
    ck("zero datum", mv(D, h) == a and dot(h, h) == dot(g, g) == 1)
    ck("range misses h", dot((0, 4, -3), h) != 0 and all(dot((0, 4, -3), mv(D, ins(e))) == 0
                                                          for e in basis(2)))
    ck("zero polar isometries", mm(tr(U), U) == mm(tr(V), V) == tuple(basis(2)))
    for w in basis(3):
        ck("U*Q and finals", mv(tr(U), Q(w)) == mv(tr(U), w) and mv(U, mv(tr(U), w)) == Q(w))
        ck("W final", mv(W, mv(tr(W), w)) == add(w, sc(-dot(w, g), g)))
    for e in basis(2):
        d = mv(D, ins(e))
        ck("QD=UL and WD=VL", Q(d) == mv(U, mv(L, e)) and mv(W, d) == mv(V, mv(L, e)))
    for e, v in product(basis(2), repeat=2):
        ck("VL symmetric", dot(mv(V, mv(L, e)), ins(v)) == dot(ins(e), mv(V, mv(L, v))))

    def C(p):
        r, x, y = p[0], p[1:4], p[4:]
        return (dot(y, h),) + add(sc(dot(x, g), g), mv(W, y)) + add(sc(r, h), mv(tr(W), x))

    def S(p):
        return (0,) + sc(p[0], a) + mv(D, p[1:4])

    Sm = calc_cols(S, 7)
    cz_checks(C, 7)
    graph = [unit(7, j) for j in (0, 1, 3, 4, 5, 6)]
    for p, q in product(graph, repeat=2):
        r, x = p[0], p[1:4]
        s, u = q[0], q[1:4]
        a1, a2, a3 = r * dot(u, a), s * dot(x, a), dot(mv(W, mv(D, x)), u)
        pair = dot(S(p), C(q))
        ck("zero three terms", dot(S(p)[1:4], C(q)[1:4]) == a1 and dot(S(p)[4:], C(q)[4:]) == a2 + a3)
        ck("zero form symmetric", pair == a1 + a2 + a3 == dot(S(q), C(p)))
    # Independent complex first-linear evaluation; bilinear coefficients do not conjugate r or s.
    for j, p in enumerate(graph):
        for i, q in enumerate(graph):
            pp, qq = (p, sc(2, graph[(j + 1) % len(graph)])), (q, sc(-3, graph[(i + 2) % len(graph)]))
            rr, ss = (p[0], pp[1][0]), (q[0], qq[1][0])
            xx, uu = (p[1:4], pp[1][1:4]), (q[1:4], qq[1][1:4])
            part1 = zprod(rr, mat_inner(uu, (a, zero(3))))
            part2 = zprod(ss, mat_inner(xx, (a, zero(3))))
            wdx = tuple(mv(W, mv(D, z)) for z in xx)
            part3 = mat_inner(wdx, (uu[0], sc(-1, uu[1])))
            raw = mat_inner((S(pp[0]), S(pp[1])), anti(C, qq))
            ck("complex bilinear coefficients", raw == add(add(part1, part2), part3))
    world_g = (0,) + g + zero(3)
    ck("strict formal witness", g[1] != 0 and C(world_g) == world_g)
    ck("witness adjoint action", mv(tr(Sm), C(world_g)) == sc(5, unit(7, 0)))
    # Orthogonal projection onto C(leaf) equals the projection onto ker of the full stencil transpose.
    # D is invertible (det=30); the latter kernel is root plus middle g-perp, exactly as for injective D.
    for p in basis(7):
        image = C(zero(4) + C(p)[4:])
        pred = (p[0],) + add(p[1:4], sc(-dot(p[1:4], g), g)) + zero(3)
        ck("image kernel projection", image == pred and mv(tr(Sm), image) == zero(7))
    # A wrong U^*=I (or sign in W) is not invisible in this test fixture.
    ck("distinct h,g", Q(a) != a and mv(W, (0, 1, 0)) != (0, 1, 0))


def phases():
    units = [(F(3, 5), F(4, 5)), (F(-5, 13), F(12, 13)), (0, 1), (0, -1)]
    for p0, first, second in product(units, repeat=3):
        u = p0
        for ph, size in ((first, 2), (second, 7)):
            v = zprod(u, conj(ph))
            edge = sc(size, ph)
            ck("complex phase gauge", zprod(zprod(v, edge), conj(u)) == (size, 0))
            ck("unitary phase norm", zprod(v, conj(v)) == (1, 0))
            u = v


def tail():
    for m in range(1, 6):
        # Interleaved disjoint index sets, d_n*a_n=1. Named real/imaginary coefficients.
        for c in product((-1, 0, 1), repeat=m):
            if not any(c):
                continue
            for blocks in (1, 3, 11):
                norm = sum(c[k % m] ** 2 for k in range(m * blocks))
                ck("disjoint divergent tails", norm == blocks * dot(c, c) and norm >= blocks)
    for n in range(1, 151):
        # Scale b=1; positive rescaling preserves the two divergence certificates.
        h = (F(1, n ** 2), F(1, n))
        a = (F(1, n), F(1, n ** 2))
        ck("alternating divergence", n * a[0] == n * h[1] == 1)
        ck("alternating summability", dot(a, a) == dot(h, h) == F(1, n ** 2) + F(1, n ** 4))
        ck("Dh=a", (n * h[0], F(1, n) * h[1]) == a)


def sgn(n):
    return (-1, 1)[n % 2 == 0]


def mix(n, m):
    # pi times integral of sqrt(2)sin(n*pi*t) * sqrt(2)cos(m*pi*t).
    return sum(F(1 - sgn(j), j) for j in (n + m, n - m) if j)


def modes():
    for n, m in product(range(1, 12), repeat=2):
        for c in (1, F(2, 7), 3):
            # Reflection changes sin by -(-1)^n and cos by (-1)^n.
            tn_sm = sgn(n) * (n * mix(m, n) - c * int(n == m))
            tm_sn = sgn(m) * (m * mix(n, m) - c * int(n == m))
            ck("reflected derivative symmetric", tn_sm == tm_sn)
            ck("mixed Gram cancellation", n * mix(m, n) + m * mix(n, m) == 0)
            # Pi^2 and the constant are independent polynomial coefficients.
            gram = (n * m * int(n == m), c * c * int(n == m))
            ck("orthonormal scaled images", gram == (int(n == m) * n ** 2, int(n == m) * c ** 2))
    for n, c, p in product(range(1, 9), (F(1, 3), 1, 5), (1, 2, 5, 7)):
        w = n * p
        den = w * w + c * c
        # Differentiate candidate antiderivatives for exp(-ct)*sin(wt), resp. cos(wt).
        # At t=1, sin(n*pi)=0, cos(n*pi)=sgn(n): keep 1 and exp(-c) as formal coordinates.
        for A, B, expect in ((-c, -w, (den, 0)), (w, -c, (0, den))):
            ck("primitive differential", (-c * A - w * B, w * A - c * B) == expect)
        i_s, i_c = (w, -w * sgn(n)), (c, -c * sgn(n))
        ck("sine endpoints", i_s == add((w, 0), (0, -w * sgn(n))))
        ck("reflected image orthogonal to exponential", sc(w, i_c) == sc(c, i_s))


def fourier_integral():
    # Independent product-to-exponentials route. Keep exp(-c) as a formal endpoint monomial.
    def trig(n, co, si):
        return [(n, (F(co, 2), F(-si, 2))), (-n, (F(co, 2), F(si, 2)))]

    def t_mode(n, c, p):
        # Apply differentiation at frequency k, then reflect exp(i*k*pi*t) by parity.
        return [(-k, sc(sgn(k), zprod(z, (c, k * p)))) for k, z in trig(n, 0, 1)]

    def gram(f, g, p):
        ans = (0, 0)
        for (k, z), (l, w) in product(f, g):
            j = k - l
            integral = (1, 0) if not j else (0, F(1 - sgn(j), j * p))
            ans = add(ans, zprod(zprod(z, conj(w)), integral))
        return sc(2, ans)

    def exp_pair(f, c, p):
        ans = [(0, 0), (0, 0)]
        for k, z in f:
            inv = sc(F(1, c * c + k * k * p * p), (-c, -k * p))
            ans[0] = add(ans[0], sc(-1, zprod(z, inv)))
            ans[1] = add(ans[1], sc(sgn(k), zprod(z, inv)))
        return ans

    for n, c, p in product(range(1, 9), (1, 3), (1, 2, 5)):
        s = trig(n, 0, 1)
        t = t_mode(n, c, p)
        w = n * p
        f = F(w, w * w + c * c)
        ck("Fourier coefficient by characters", exp_pair(s, c, p) == [(f, 0), (-sgn(n) * f, 0)])
        ck("range orthogonality by characters", exp_pair(t, c, p) == [(0, 0), (0, 0)])
        for m in range(1, 9):
            sm, tm = trig(m, 0, 1), t_mode(m, c, p)
            ck("trig Gram by characters", gram(t, tm, p) == (int(n == m) * (w * w + c * c), 0))
            ck("trig symmetry by characters", gram(t, sm, p) == gram(s, tm, p))


def poly_add(a, b):
    return tuple((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)
                 for i in range(max(len(a), len(b))))


def poly_mul(a, b):
    z = [0] * (len(a) + len(b) - 1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            z[i + j] += v * w
    return tuple(z)


def refl(a):
    return tuple(sgn(k) * sum(a[j] * comb(j, k) for j in range(k, len(a))) for k in range(len(a)))


def integrate(a, q, off):
    # Integrate exp(q*t+off)*a(t), returning the Laurent polynomial in the formal variable e.
    if not q:
        return {off: sum(F(z, i + 1) for i, z in enumerate(a))}
    u = [0] * (len(a) + 1)
    for i in reversed(range(len(a))):
        u[i] = F(a[i] - (i + 1) * u[i + 1], q)
    return {off + q: sum(u), off: -u[0]}


def test_exp():
    def deriv(p, q):
        return poly_add(tuple(i * p[i] for i in range(1, len(p))), sc(q, p))

    def both(a, b):
        p, q, r = a
        v, w, s = b
        return integrate(poly_mul(p, v), q + w, r + s)

    def eq_sum(a, b, c, z):
        return all(a.get(i, 0) == b.get(i, 0) + z * c.get(i, 0) for i in set(a) | set(b) | set(c))

    polys = ((0, 1, -1), (0, 1, 0, -1), (0, 0, -2, 3, -1))
    for p, v, q, w, c in product(polys, polys, (-2, 1), (0, 2), (1, 3)):
        a, b = (p, q, 0), (v, w, 0)
        ta = (refl(deriv(p, q + c)), -q, q)
        tb = (refl(deriv(v, w + c)), -w, w)
        ck("exponential boundary symmetry", eq_sum(both(ta, b), both(a, tb), {}, 0))
        ck("exponential norm Gram", eq_sum(both(ta, tb), both((deriv(p, q), q, 0), (deriv(v, w), w, 0)),
                                          both(a, b), c * c))


if __name__ == "__main__":
    for deficit in (1, 2, 3, 5):
        positive_defect(deficit)
    square_polar()
    zero_defect()
    phases()
    tail()
    modes()
    fourier_integral()
    test_exp()
    for key in sorted(counts):
        print("%s: %d" % (key, counts[key]))
    print("PASS %d exact checks; finite graph sections are not dense-domain examples." % sum(counts.values()))
