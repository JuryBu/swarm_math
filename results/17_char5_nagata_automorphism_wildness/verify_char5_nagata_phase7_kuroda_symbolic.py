"""Exact finite models and destructive checks, not a universal wildness proof."""
from hashlib import sha256
from itertools import permutations, product
from fractions import Fraction
import json
import sys

O = (0, 0, 0)
I = {O: 1}
XYZ = tuple({tuple(int(i == j) for j in range(3)): 1} for i in range(3))
P5 = range(5)
P25 = range(25)


def check(test, label):
    if not test:
        raise ValueError(label)


def fa(x, y):
    return (x % 5 + y % 5) % 5 + 5 * ((x // 5 + y // 5) % 5)


def fm(x, y):
    a, b = x % 5, x // 5
    c, d = y % 5, y // 5
    return (a * c + 2 * b * d) % 5 + 5 * ((a * d + b * c) % 5)


def fn(x):
    return fm(4, x)


def lift(k):
    return k % 5


def pn(p, k):
    return {e: d for e, c in p.items() if (d := fm(c, k))}


def pa(p, q):
    r = p.copy()
    for e, c in q.items():
        z = fa(r.get(e, 0), c)
        if z:
            r[e] = z
        else:
            r.pop(e, None)
    return r


def ps(p, q):
    return pa(p, pn(q, 4))


def pm(p, q):
    r = {}
    for (i, j, k), u in p.items():
        for (a, b, c), v in q.items():
            e = (i + a, j + b, k + c)
            z = fa(r.get(e, 0), fm(u, v))
            if z:
                r[e] = z
            else:
                r.pop(e, None)
    return r


def pp(p, n):
    r = I
    while n:
        if n % 2:
            r = pm(r, p)
        n //= 2
        if n:
            p = pm(p, p)
    return r


def ev(p, v):
    r = {}
    for (i, j, k), c in p.items():
        q = pm(pp(v[0], i), pm(pp(v[1], j), pp(v[2], k)))
        r = pa(r, pn(q, c))
    return r


def cp(a, b):
    return tuple(ev(p, b) for p in a)


def invariant(v):
    x, y, z = v
    return pa(pm(x, z), pm(y, y))


def sigma(v, t):
    x, y, z = v
    d = invariant(v)
    r = pn(pm(y, d), fn(fm(2, t)))
    s = pn(pm(z, pp(d, 2)), fn(fm(t, t)))
    return pa(pa(x, r), s), pa(y, pn(pm(z, d), t)), z


def derivative(p, i):
    q = {}
    for e, c in p.items():
        if e[i]:
            a = list(e)
            a[i] -= 1
            z = fm(c, lift(e[i]))
            if z:
                q[tuple(a)] = z
    return q


def orientation(i, j, k):
    return 4 if ((i > j) + (i > k) + (j > k)) % 2 else 1


def jac(triple):
    r = {}
    for i, j, k in permutations(range(3)):
        a = pm(derivative(triple[0], i), pm(derivative(triple[1], j), derivative(triple[2], k)))
        r = pa(r, pn(a, orientation(i, j, k)))
    return r


def minor(p, q, k):
    i, j = ((1, 2), (0, 2), (0, 1))[k]
    return ps(pm(derivative(p, i), derivative(q, j)), pm(derivative(p, j), derivative(q, i)))


def wt(e, w):
    return sum(a * b for a, b in zip(e, w))


def deg(p, w):
    return max((wt(e, w) for e in p), default=None)


def initial(p, w):
    k = deg(p, w)
    return {e: c for e, c in p.items() if wt(e, w) == k}


def wedge(p, q, w):
    return max((wt(e, w) + sum(w) - w[k] for k in range(3) for e in minor(p, q, k)), default=None)



def columns():
    return ((1, 2), (0, 2), (0, 1))


def shifted(e, k):
    return tuple(a + int(i != k) for i, a in enumerate(e))


def direct_rows(p):
    return tuple(tuple(minor(p[a], p[b], k) for k in range(3)) for a, b in columns())


def entries(row):
    return [(shifted(e, k), c, k, e) for k, pol in enumerate(row) for e, c in pol.items() if c]


def compare_key(e, rows):
    return tuple(wt(e, r) for r in rows)


def select(row, weights):
    data = entries(row)
    top = max(compare_key(e, weights) for e, _, _, _ in data)
    return top, sorted((k, e, c) for j, c, k, e in data if compare_key(j, weights) == top)


def field_shear(p, a):
    return tuple(pn(q, a) for q in p)


def vweight(e):
    return 5*e[0]+2*e[1]


def layer(p):
    d = max(map(vweight, p))
    return d, {e: c for e, c in p.items() if vweight(e) == d}


def divide_x(q, k):
    # Divide by X^2-k*Y^5 monic in X, not a test for pointwise vanishing.
    work = q.copy()
    out = {}
    while work and max(e[0] for e in work) >= 2:
        e = max(work)
        i, j, z = e
        c = work.pop(e)
        out[i-2, j, z] = c
        work = pa(work, {(i-2, j+5, z): fm(c, k)})
    return out, work


def order_x(p, k):
    m = 0
    q = p
    while q:
        r, residual = divide_x(q, k)
        if residual:
            return m, q
        q = r
        m += 1
    raise ValueError("zero polynomial has no finite cusp order")


def inverse_parameter(k, a):
    return next(x for x in P25 if fm(k, pp_scalar(x, a)) == 1)


def pp_scalar(a, n):
    v = 1
    for _ in range(n):
        v = fm(v, a)
    return v


def torus(p, t):
    # Independent direct parametrization (X,Y)=(A*T^5,B*T^2) checks nonzero residual.
    a, b = t
    x, _, _ = XYZ
    return ev(p, (pn(pp(x, 5), a), pn(pp(x, 2), b), {}))


def correction(v, d, e):
    x, y, z = v
    q2 = pa(pa(pp(z, d-e), pm(x, pp(z, e))), y)
    q1 = pa(pp(z, 3*d), pn(pm(pp(z, d), q2), 4))
    q1 = pa(q1, pn(pa(pp(z, d-2*e), pn(x, 2)), 1))
    return pa(pp(z, 5*d), q1), pa(pp(z, 2*d), q2), z


def phi(x, y):
    return ps(ps(ps(pp(x, 2), pp(y, 5)), pn(pp(y, 4), 2)), pp(y, 3))


def reparam(q, psi):
    x, y, z = XYZ
    return pn(ev(q, (pa(x, psi), y, z)), 4)


def one_degree(p, w):
    vals = [wt(e, w) + w[i] for i in range(3) for e in derivative(p, i)]
    return max(vals) if vals else None


def cutoff(m, n, rho, D, H):
    floor = 10*m <= n
    sharp = (n-7*m)*rho+m*D <= H
    residual = n-10*m
    semigroup = any(5*i <= residual and (residual-5*i) % 2 == 0 for i in range(n+1))
    return floor and sharp and semigroup


def head_loss(f, g, c, w, b=2):
    f0, g0 = initial(f, w), initial(g, w)
    actual = ps(pp(f, b), pn(pp(g, 5), c))
    diff = ps(pp(f0, b), pn(pp(g0, 5), c))
    return not diff and (not actual or deg(actual, w) < b*deg(f, w))


def orientation_window(b, rho, H, W, D, m, n):
    geometry = (b == 2 and 3*H == 10*rho and 3*W <= rho) or (b == 3 and 2*H == 15*rho and 2*W <= rho)
    return geometry and 5*b*m <= n and n*rho >= H and (n-(5+b)*m)*rho + m*D <= H


def normalized(u, s, g, z, psi, c):
    theta = phi(XYZ[0], XYZ[1])
    h = pa(z, ev(theta, (u, s, {})))
    f = ps(u, pn(h, c))
    old = pn(ev(theta, (ps(XYZ[0], psi), XYZ[1], {})), 4)
    return f, h, old, reparam(old, psi)


def weak_data(d, e, a, l):
    v = (pn(XYZ[0], a), XYZ[1], XYZ[2])
    u, s, z = correction(v, d, e)
    w = (1, 1, 1)
    psi = pn(pp(XYZ[1], 2), l)
    spsi = ev(psi, (u, s, z))
    g = pa(u, spsi)
    f, h, p, theta = normalized(u, s, g, z, psi, l)
    dd = ev(derivative(theta, 0), (u, s, z))
    de = ev(derivative(theta, 1), (u, s, z))
    N, tr = layer(theta)
    checks = [
        (deg(u, w), deg(s, w), deg(h, w), deg(spsi, w)),
        (one_degree(u, w), one_degree(s, w), deg(dd, w), deg(de, w)),
        (wedge(u, s, w), wedge(g, s, w), wedge(f, h, w)),
    ]
    return (u, s, z, g, f, h, p, theta, N, tr, checks)


# Independent, literal reference taken by expanding the integer Nagata map and reducing mod 5.
ROWREF = (
    (((0, 0, 0, 1), (0, 1, 1, 2)), ((0, 0, 2, 1),), ()),
    (((0, 2, 0, 4), (0, 3, 1, 1), (1, 0, 1, 3), (1, 1, 2, 1)),
     ((0, 0, 0, 1), (0, 1, 1, 3), (0, 2, 2, 3), (1, 0, 3, 3)), ()),
    (((0, 5, 1, 3), (1, 1, 0, 2), (1, 2, 1, 4), (1, 3, 2, 1), (2, 0, 2, 4), (2, 1, 3, 3)),
     ((0, 2, 0, 1), (0, 3, 1, 3), (0, 4, 2, 4), (1, 0, 1, 2), (1, 1, 2, 3), (1, 2, 3, 3), (2, 0, 4, 4)), ((0, 0, 0, 1),)),
)


def fixtures():
    x, y, z = XYZ
    check(fm(5, 5) == 2 and fm(5, 1) == 5 and fa(22, 8) == 0, "F25 basis")
    for a in P25:
        check(fa(a, fn(a)) == 0, "inverse sign")
        check((sum(fm(a, b) == 1 for b in P25) == 1) == bool(a), "field unit")
    im = sigma(XYZ, 1)
    rows = direct_rows(im)
    ref = tuple(tuple({r[:3]: r[3] for r in col} for col in row) for row in ROWREF)
    check(rows == ref and jac(im) == I, "all nine coefficient tables")
    scaled = field_shear(im, 5)
    check(direct_rows(scaled) == tuple(tuple(pn(col, 2) for col in row) for row in ref), "non-prime scaling squared")
    degvec = ((1, 1, 1), (1, 0, 0), (0, 1, 0))
    totals = (4, 6, 8)
    for r, want, lead in zip(rows, totals, ((1, 0, 3), (2, 0, 4), (3, 0, 5))):
        (s, i, j), chosen = select(r, degvec)
        check((s, i, j) == (want, lead[0], lead[1]) and len(chosen) == 1, "lex exact head")
    weights = [((a, b, c),) for a, b, c in product(range(1, 5), repeat=3)]
    weights += [degvec, ((Fraction(1, 2), Fraction(3, 7), Fraction(5, 3)),), ((1, 2, 1), (-1, 4, 3))]
    for w in weights:
        for i, row in enumerate(ref):
            v, tied = select(rows[i], w)
            allterms = [(tuple(sum((e[t]+int(k != t))*z[t] for t in range(3)) for z in w), (k, e, c))
                        for k, col in enumerate(row) for e, c in col.items()]
            big = max(q for q, _ in allterms)
            check(v == big and sorted(t for q, t in allterms if q == big) == tied, "all tied weights")
    # Different extension coefficients per trial; compare division against a separate parametric substitution.
    for a, b in ((1, 1), (5, 7), (3, 11), (17, 24)):
        k = fm(pp_scalar(a, 2), inverse_parameter(b, 5))
        curve = ps(pp(x, 2), pn(pp(y, 5), k))
        for count in range(1, 4):
            res = pa(pn(x, b), I)
            p = pm(pp(curve, count), res)
            m, r = order_x(p, k)
            check((m, r) == (count, res) and torus(p, (a, b)) == {} and torus(r, (a, b)), "maximal cusp division")
    # Independently enumerate all legal residual weights by polynomial support.
    for m, n, rho, D, H in product(range(1, 4), range(9, 33), (1, 3), (1, 2), (3, 5, 12, 15, 20, 70)):
        residues = {10*m+5*i+2*j for i in range(7) for j in range(17)}
        refcut = n in residues and n*rho + m*D <= H+7*m*rho
        check(cutoff(m, n, rho, D, H) == refcut, "outer multiplicity window")
        if refcut and H <= 5*rho:
            check((n, m) == (10, 1), "simple peak")
    for b in (2, 3):
        f = pa(pn(pp(z, 5), 7), x)
        g = pa(pn(pp(z, b), 8), y)
        c = fm(pp_scalar(7, b), inverse_parameter(8, 5))
        check(head_loss(f, g, c, (1, 1, 1), b) and not head_loss(f, g, fa(c, 1), (1, 1, 1), b), "oriented cusp roots")
    wins = []
    for b, rho, m, n in product((2, 3), (6, 12), range(5), range(33)):
        H = 10*rho//3 if b == 2 else 15*rho//2
        for W in (0, rho//b, rho//(5-b), rho+1):
            for D in (1, 2, rho):
                got = orientation_window(b, rho, H, W, D, m, n)
                # Scale arithmetic to a common denominator independently.
                refw = W*(5-b) <= rho and n >= 5*b*m and H <= n*rho and n*rho+m*D <= H+m*(5+b)*rho
                check(got == refw, "oriented Cartier and determinant degree window")
                if got:
                    check((m, n) == (1, 5*b), "unique oriented peak")
                    wins.append((b, rho, W, D))
    check(wins, "nonvacuous oriented peaks")
    values = []
    for d, e, a, l in ((7, 2, 5, 8), (8, 2, 7, 4)):
        u, s, z0, g, f, h, p, theta, N, tr, nums = weak_data(d, e, a, l)
        w = (1, 1, 1)
        check(nums[0] == (5*d, 2*d, 5*d-e+1, 4*d), "real weak degrees")
        U, V, X, Y = nums[1]
        W, G, T = nums[2]
        check(U > 0 and V == 2*d and X == 5*d and Y == X+U-V, "two differentiated orders")
        check(W == G and T == Y+W and T > 3*d, "strict two-form domination")
        check(jac((g, s, z)) == pn(I, fm(2, a)) and jac((f, s, h)) == jac((g, s, z)), "triangular Jacobian")
        check(head_loss(u, s, 1, w) and not head_loss(u, s, 2, w), "common power vs actual loss")
        check(initial(g, w) == initial(u, w) and not head_loss(pa(u, pp(z, 5*d+1)), s, 1, w), "low shear only")
        check(theta == phi(x, y) and ev(p, (g, s, z)) == ps(z, h) and pa(f, pn(h, l)) == u, "normal substitution")
        check(N == 10 and order_x(tr, 1)[0] == 1 and (5*d-e+1) % d, "SU4 nongenerated degree")
        check(z == z0 and deg(z, w) < deg(h, w) and deg(z, w) < 3*d+W, "SU5 and SU6")
        check(all(minor(g, s, i) == minor(u, s, i) and minor(f, h, i) == minor(u, h, i) for i in range(3)), "two exact shears")
        values.append(nums)
    return values


# MUTATION_MATRIX
MUTATIONS = (
    ('x % 5 + y % 5', 'x % 5 - y % 5'),
    ('x // 5 + y // 5', 'x // 5 - y // 5'),
    ('a * c + 2 * b * d', 'a * c + b * d'),
    ('a * d + b * c', 'a * d - b * c'),
    ('return fm(4, x)', 'return fm(1, x)'),
    ('(d := fm(c, k))', '(d := fm(c, fa(k, 1)))'),
    ('return pa(p, pn(q, 4))', 'return pa(p, pn(q, 1))'),
    ('e = (i + a, j + b, k + c)', 'e = (i + a, j + b, k + c+1)'),
    ('fn(fm(2, t))', 'fm(2, t)'),
    ('fn(fm(t, t))', 'fm(t, t)'),
    ('a[i] -= 1', 'a[i] += 1'),
    ('z = fm(c, lift(e[i]))', 'z = fm(c, lift(e[i]+1))'),
    ('return ps(pm(derivative(p, i)', 'return pa(pm(derivative(p, i)'),
    ('return ((1, 2), (0, 2), (0, 1))', 'return ((2, 1), (0, 2), (0, 1))'),
    ('a + int(i != k)', 'a + int(i == k)'),
    ('for e, c in pol.items() if c', 'for e, c in pol.items() if c != 1'),
    ('return tuple(wt(e, r) for r in rows)', 'return tuple(wt(e, r) for r in rows[::-1])'),
    ('top = max(compare_key', 'top = min(compare_key'),
    ('if compare_key(j, weights) == top', 'if compare_key(j, weights) != top'),
    ('tuple(pn(q, a) for q in p)', 'tuple(pn(q, fm(a, a)) for q in p)'),
    ('return 5*e[0]+2*e[1]', 'return 2*e[0]+5*e[1]'),
    ('if vweight(e) == d}', 'if vweight(e) <= d}'),
    ('out[i-2, j, z] = c', 'out[i-2, j+1, z] = c'),
    ('(i-2, j+5, z): fm(c, k)', '(i-2, j+4, z): fm(c, k)'),
    ('return m, q', 'return m+1, q'),
    ('q = r\n        m += 1', 'q = r\n        m += 2'),
    ('return ev(p, (pn(pp(x, 5), a), pn(pp(x, 2), b), {}))', 'return ev(p, (pn(pp(x, 2), a), pn(pp(x, 5), b), {}))'),
    ('pn(pm(pp(z, d), q2), 4)', 'pn(pm(pp(z, d), q2), 3)'),
    ('pp(z, d-2*e), pn(x, 2)', 'pp(z, d-2*e), pn(x, 3)'),
    ('pa(pp(z, 5*d), q1)', 'pa(pp(z, 5*d+1), q1)'),
    ('pn(pp(y, 4), 2)), pp(y, 3)', 'pn(pp(y, 4), 2)), pp(y, 2)'),
    ('pn(ev(q, (pa(x, psi), y, z)), 4)', 'pn(ev(q, (ps(x, psi), y, z)), 4)'),
    ('wt(e, w) + w[i]', 'wt(e, w) - w[i]'),
    ('return max(vals) if vals else None', 'return min(vals) if vals else None'),
    ('(n-7*m)*rho+m*D', '(n-6*m)*rho+m*D'),
    ('residual = n-10*m', 'residual = n-9*m'),
    ('(residual-5*i) % 2 == 0', '(residual-5*i) % 3 == 0'),
    ('diff = ps(pp(f0, b),', 'diff = pa(pp(f0, b),'),
    ('deg(actual, w) < b*deg(f, w)', 'deg(actual, w) < b*deg(g, w)'),
    ('3*W <= rho', '3*W < rho'),
    ('2*W <= rho', '2*W < rho'),
    ('5*b*m <= n', '5*b*m < n'),
    ('(n-(5+b)*m)*rho + m*D', '(n-(4+b)*m)*rho + m*D'),
    ('f = ps(u, pn(h, c))', 'f = pa(u, pn(h, c))'),
    ('old = pn(ev(theta, (ps(XYZ[0], psi)', 'old = pn(ev(theta, (pa(XYZ[0], psi)'),
    ('dd = ev(derivative(theta, 0)', 'dd = ev(derivative(theta, 1)'),
    ('wedge(f, h, w)),', 'wedge(f, s, w)),'),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    vals = fixtures()
    with open(__file__, encoding="utf-8", errors="replace") as f:
        source = f.read().split("# MUTATION_MATRIX\n", 1)[0]
    prod, tests = source.split("# Independent, literal reference", 1)
    check(len(set(a for a, _ in MUTATIONS)) == len(MUTATIONS), "duplicate anchor")
    for a, b in MUTATIONS:
        check(prod.count(a) == 1 and source.count(a) == 1, ("mutation site not unique", a))
        ns = {}
        exec(compile(prod.replace(a, b) + "# Independent, literal reference" + tests, "<production-mutant>", "exec"), ns)
        try:
            ns["fixtures"]()
        except ValueError:
            continue
        raise ValueError(("survived production mutation", a))
    print(json.dumps(dict(extension="F25", wedge_columns=9, weight_systems=67, weak_cases=vals, mutants_rejected=len(MUTATIONS)), sort_keys=True))


if __name__ == "__main__":
    main()
