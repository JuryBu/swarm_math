"""Exact polynomial identities; no equality is inferred from point samples."""
import itertools
import math
import sys
from pathlib import Path


class CheckError(RuntimeError):
    pass


def need(ok, msg):
    if not ok:
        raise CheckError(msg)


# Coefficients a+p*b. Only F25 uses the second component, with its square equal to 2.
def ka(a, b, p):
    return (a % p + b % p) % p + p * ((a // p + b // p) % p)


def km(a, b, p):
    s, t = a % p, a // p
    v, w = b % p, b // p
    return (s * v + 2 * t * w) % p + p * ((s * w + t * v) % p)


def atom(n, slot, c=1):
    return {tuple(int(i == slot) for i in range(n)): c} if c else {}


def add(a, b, p, scalar=1):
    r = dict(a)
    for e, c in b.items():
        r[e] = ka(r.get(e, 0), km(c, scalar, p), p)
    return {e: v for e, v in r.items() if v}


def mul(a, b, p):
    r = {}
    for e, c in a.items():
        for f, d in b.items():
            g = tuple(i + j for i, j in zip(e, f))
            r[g] = ka(r.get(g, 0), km(c, d, p), p)
    return {g: v for g, v in r.items() if v}


def power(a, j, p, n):
    r = atom(n, -1)
    for _ in range(j):
        r = mul(r, a, p)
    return r


def deriv(a, i, p):
    r = {}
    for e, c in a.items():
        v = km(c, e[i] % p, p)
        if v:
            f = list(e)
            f[i] -= 1
            r[tuple(f)] = v
    return r


def minors(f, g, n, p):
    df = [deriv(f, i, p) for i in range(n)]
    dg = [deriv(g, i, p) for i in range(n)]
    return {(i, j): add(mul(df[i], dg[j], p), mul(df[j], dg[i], p), p, p - 1)
            for i, j in itertools.combinations(range(n), 2)}


def deg(a, wt):
    return max((sum(i * v for i, v in zip(e, wt)) for e in a), default=-1)


def profile(f, g, wt, p):
    mm = minors(f, g, len(wt), p)
    nonzero = [(deg(v, wt), wt[i] + wt[j]) for (i, j), v in mm.items() if v]
    return len(nonzero), max((d for d, _ in nonzero), default=-1), max((d + h for d, h in nonzero), default=-1)


def flow(state, h, t, r, p):
    # Parameters h and t are already evaluated at the current point.
    x, y = state[:2]
    n = len(state)
    for j in range(1, r + 1):
        a = mul(power(y, r - j, p, n), power(h, j - 1, p, n), p)
        a = mul(a, power(t, j, p, n), p)
        x = add(x, a, p, (-math.comb(r, j)) % p)
    return (x, add(y, mul(h, t, p), p)) + state[2:]


def invpoly(s, h, r, p):
    return add(mul(h, s[0], p), power(s[1], r, p, len(s)), p)


def difference(b, t, d, p, n):
    # b is a tuple of source polynomials independent of the moving t,x,y.
    r = {}
    for i, c in enumerate(b):
        v = add(power(add(t, d, p), i, p, n), power(t, i, p, n), p, p - 1)
        r = add(r, mul(c, v, p), p)
    return r


def bufferword(s, h, r, b, p):
    n = len(s)
    zero = {}
    t = s[3]
    start = difference(b, zero, t, p, n)
    s = flow(s, h, add(zero, start, p, p - 1), r, p)
    d = invpoly(s, h, r, p)
    now = add(s[3], d, p)
    s = s[:3] + (now,) + s[4:]
    end = difference(b, zero, now, p, n)
    s = flow(s, h, end, r, p)
    return s[:3] + (add(s[3], invpoly(s, h, r, p), p, p - 1),) + s[4:]


def smith(s, p):
    x, y, z, t = s
    states = [s]
    x = add(add(x, mul(y, t, p), p, 2), mul(z, mul(t, t, p), p), p, p - 1)
    states.append((x, y, z, t))
    y = add(y, mul(z, t, p), p, p - 1)
    states.append((x, y, z, t))
    t = add(t, add(mul(z, x, p), mul(y, y, p), p), p)
    states.append((x, y, z, t))
    x = add(add(x, mul(y, t, p), p, p - 2), mul(z, mul(t, t, p), p), p, p - 1)
    states.append((x, y, z, t))
    y = add(y, mul(z, t, p), p)
    states.append((x, y, z, t))
    t = add(t, add(mul(z, x, p), mul(y, y, p), p), p, p - 1)
    states.append((x, y, z, t))
    return states


def trace(a, q, p, ext):
    # Coefficient of dx1...dxn; q^{-1}-Frobenius on F25 is conjugation for odd e.
    r = {}
    for v, b in a.items():
        if all((i + 1) % q == 0 for i in v):
            j = tuple((i + 1) // q - 1 for i in v)
            conjugate = ext and q % (p * p - 1) == p
            r[j] = b % p + p * ((-(b // p)) % p) if conjugate else b
    return r


def diagonal(a, terms, d, p):
    # Arbitrarily many cusp components. Return (V, multi-index): coefficient after grouping.
    out = {}
    for ii, c in terms.items():
        v = sum(i * h for i, h in zip(ii, a))
        for jj in itertools.product(*(range(i + 1) for i in ii)):
            mult = math.prod(math.comb(i, j) for i, j in zip(ii, jj))
            key = (v, jj)
            out[key] = ka(out.get(key, 0), km(c, mult % p, p), p)
    return max((v * d - sum(jj) for (v, jj), c in out.items() if c), default=-1)


def plane_top(f):
    d = max(e[0] + e[1] for e in f)
    return d, {e: c for e, c in f.items() if e[0] + e[1] == d}


def test_core():
    p = 5
    x, y = (atom(2, i) for i in range(2))
    need(atom(2, -1) == {(0, 0): 1} and x == {(1, 0): 1} and not atom(2, 1, 0), 'atom')
    need(ka(24, 11, p) == 5 and ka(19, 19, p) == 8, 'field sum')
    need(km(5, 5, p) == 2 and km(6, 11, p) == 15 and km(7, 1, p) == 7, 'field product')
    need(add(x, x, p, 4) == {} and add(x, y, p, 2) == {(1, 0): 1, (0, 1): 2}, 'sum')
    need(mul(x, y, p) == {(1, 1): 1} and power(x, 3, p, 2) == {(3, 0): 1}, 'product')
    need(power({}, 0, p, 2) == {(0, 0): 1}, 'power zero')
    need(deriv({(2, 1): 5}, 0, p) == {(1, 1): 10} and not deriv({(5, 0): 1}, 0, p), 'derivative')
    need(minors(y, x, 2, p) == {(0, 1): {(0, 0): 4}} and minors(x, y, 2, p) == {(0, 1): {(0, 0): 1}}, 'orientation')
    need(deg({(2, 1): 1}, (4, 1)) == 9 and deg({}, (1,)) == -1, 'weight')
    need(profile(y, x, (2, 3), p) == (1, 0, 5) and profile(y, y, (2, 3), p) == (0, -1, -1), 'profile')
    for q, rr in [(5, 21), (25, 6), (125, 21)]:
        keep = (2 * q - 1, q - 1, q - 1, 3 * q - 1)
        bad = (q - 1, q - 1, q - 2, q - 1)
        need(trace({keep: 6, bad: 1}, q, 5, True) == {(1, 0, 0, 2): rr}, 'Cartier exponent and root')


def test_maps(p, ext, n, r):
    s = tuple(atom(n, i) for i in range(n))
    one = atom(n, -1)
    x, y, z, t = s[:4]
    h = add(z, t, p) if n == 4 else add(z, s[4], p)
    d = invpoly(s, h, r, p)
    need(d == add(mul(h, x, p), power(y, r, p, n), p), 'invariant formula')
    c = add(atom(n, -1, p if ext else 1), t, p)
    q = add(d, mul(t, t, p), p)
    arg = mul(c, q, p)
    fw = flow(s, h, arg, r, p)
    need(fw[1] == add(y, mul(h, arg, p), p) and fw[2:] == s[2:], 'flow y')
    need(invpoly(fw, h, r, p) == d, 'flow integral invariant')
    for sign in (1, p - 1):
        w = flow(s, h, add({}, arg, p, sign), r, p)
        aq = mul(c, add(invpoly(w, h, r, p), mul(w[3], w[3], p), p), p)
        need(flow(w, h, add({}, aq, p, (-sign) % p), r, p) == s, 'both inverse identities')
    dx, tx = plane_top(fw[0])
    dy, ty = plane_top(fw[1])
    need((dx, dy) == (r * r, r), 'relative x,y degrees')
    need(ty == mul(mul(h, c, p), power(y, r, p, n), p) and tx != {}, 'relative heads')
    need(mul(h, tx, p) == add({}, power(ty, r, p, n), p, p - 1), 'unique relative coefficient -1/h')
    # The independent buffer test uses h independent of t (required by its theorem).
    h = z
    d = invpoly(s, h, r, p)
    c = s[4] if n > 4 else atom(n, -1, p if ext else 1)
    b = ({}, one, c)
    exp = add(d, mul(c, add(mul(t, d, p), mul(d, d, p), p, 1), p), p)
    exp = add(exp, mul(c, mul(t, d, p), p), p)
    need(difference(b, t, d, p, n) == exp, 'binomial secant')
    need(bufferword(s, z, r, b, p) == flow(s, z, exp, r, p), 'same-dimensional buffer word')
    e = x
    lhs = add(difference(b, t, d, p, n), difference(b, add(t, d, p), e, p, n), p)
    need(lhs == difference(b, t, add(d, e, p), p, n), 'two shifts cocycle')
    bad = add(add(mul(t, d, p), mul(add(t, d, p), e, p), p), mul(t, add(d, e, p), p), p, p - 1)
    need(bad != {} and bad == mul(d, e, p), 'noncocycle defect of t*d')
    if r == 2:
        classic = add(invpoly(s, z, 2, p), mul(t, t, p), p)
        v = flow(s, z, classic, 2, p)
        back = add({}, add(invpoly(v, z, 2, p), mul(v[3], v[3], p), p), p, p - 1)
        need(flow(v, z, back, 2, p) == s, 'Route 4B coupled map')


def test_smith():
    s = tuple(atom(4, i) for i in range(4))
    st = smith(s, 5)
    pr = [profile(v[0], v[2], (1,) * 4, 5)[1:] for v in st]
    need(pr == [(0, 2), (2, 4), (2, 4), (2, 4), (4, 6), (4, 6), (4, 6)], 'six shear profiles')
    need(st[-1] == flow(s, s[2], invpoly(s, s[2], 2, 5), 2, 5), 'Smith exact product')
    triples = [tuple(profile(w[i], w[j], (1,) * 4, 5)[1] for i, j in ((0, 1), (0, 2), (1, 2))) for w in st]
    need(triples == [(0, 0, 0), (2, 2, 0), (3, 2, 1), (3, 2, 1), (5, 4, 1), (6, 4, 2), (6, 4, 2)], 'all three raw traces')
    need(st[2][3] == s[3] and st[3][3] == add(s[3], invpoly(s, s[2], 2, 5), 5), 'buffer departure')


def test_barriers():
    s = tuple(atom(4, i) for i in range(4))
    x, y, z, t = s
    p = 5
    wt = (1,) * 4
    u, v = add(x, y, p, 5), add(z, t, p)
    f = add(power(x, 2, p, 4), t, p, 5)
    theta = add(power(u, 6, p, 4), mul(power(u, 4, p, 4), v, p), p)
    g = add(add(power(z, 2, p, 4), mul(y, t, p), p), theta, p)
    need(profile(f, g, wt, p) == (5, 6, 8), 'F25_EX raw versus differential degree')
    need(all((0,) * 4 not in deriv(g, i, p) for i in range(4)), 'not a coordinate at the origin')
    h = add(u, add(mul(z, z, p), mul(t, t, p), p), p)
    for a, b in [(power(x, 5, p, 4), power(y, 5, p, 4)),
                 (add(h, power(x, 5, p, 4), p), add(mul(h, h, p), power(z, 5, p, 4), p, 5))]:
        need(profile(a, b, wt, p) == (0, -1, -1), 'spectral_collapse_barrier')
    f = add(power(x, 2, p, 4), y, p)
    g = add(power(x, 3, p, 4), z, p)
    c = add(power(g, 2, p, 4), power(f, 3, p, 4), p, p - 1)
    third = add(c, t, p)
    need(deg(c, wt) == 5 and deg(add(c, third, p, p - 1), wt) == 1, 'moving third coordinate')
    p = 3
    a = add(y, add(power(x, 18, p, 4), power(x, 9, p, 4), p), p)
    b = add(z, power(x, 12, p, 4), p)
    u = add(mul(a, a, p), power(b, 3, p, 4), p, 2)
    f = add(x, u, p)
    need(u.get((27, 0, 0, 0)) == 2 and deg(u, wt) == 27, 'char3_counterexample leading coefficient')
    need(profile(f, a, wt, p)[2] == 2 and deg(add(f, u, p, 2), wt) == 1, 'char3_counterexample violates >21')


def test_cusps(p, ext):
    for av in ((2, 3), (p, p + 1), (2, 3, p)):
        n = len(av) + 2
        s = tuple(atom(n, i) for i in range(n))
        h = mul(s[0], s[1], p)
        d = 2
        wt = (1, 1) + tuple(a * d - 1 for a in av)
        f = tuple(add(power(h, a, p, n), u, p) for a, u in zip(av, s[2:]))
        i, j = av[:2]
        w = profile(f[0], f[1], wt, p)[2]
        need(w == (i + j) * d - 1, 'sharp positive wedge')
        c = add(power(f[1], i, p, n), power(f[0], j, p, n), p, p - 1)
        for m in (1, 2, p):
            need(deg(power(c, m, p, n), wt) == m * (i * j * d - 1), 'arbitrary multiplicity sharp')
        ij = (j, 0) + (0,) * (len(av) - 2)
        ji = (0, i) + (0,) * (len(av) - 2)
        terms = {ij: p - 1, ji: 1, (0,) * len(av): 2, (1,) * len(av): p if ext else 1}
        value = {}
        for ex, coeff in terms.items():
            term = atom(n, -1, coeff)
            for index, base in zip(ex, f):
                term = mul(term, power(base, index, p, n), p)
            value = add(value, term, p)
        need(deg(value, wt) == diagonal(av, terms, d, p), 'multivariate Hasse layers')
    # Same top multiplicity p: the lower virtual layer destroys equality.
    n = 4
    x, y, u, v = (atom(n, i) for i in range(n))
    h = mul(x, y, p)
    f = add(power(h, 2, p, n), u, p)
    g = add(power(h, 3, p, n), v, p)
    c = add(power(g, 2, p, n), power(f, 3, p, n), p, p - 1)
    late = mul(power(f, 3 * p - 2, p, n), g, p)
    need(deg(add(power(c, p, p, n), late, p), (1, 1, 3, 5)) == 12 * p - 2 > 12 * p - p, 'strict bound')
    # (X^3-Y^2)(XY-Z) has two distinct relations on the (2,3,5) curve.
    rel = {(4, 1, 0): 1, (3, 0, 1): p - 1, (1, 3, 0): p - 1, (0, 2, 1): 1}
    need(diagonal((2, 3, 5), rel, 2, p) == 20, 'codimension two product order')
    need(diagonal((2, 3), {(3, 0): 1, (0, 2): p - 1}, 2, p) == 11, 'primitive canceled layer')
    need(diagonal((1, 2), {(2, 0): 1, (0, 1): p - 1}, 3, p) == 5, 'heterogeneous binomial layer')
    need(diagonal((1,), {(1,): 1}, 4, p) == 4, 'no cancellation')


def test_trace(p, ext):
    # Actual toric chart of f=H^2+y, g=H^3+z. Here s=f/g and v=f^3/g^2-1.
    # Trace in chart with Q=-v*(1+v)^2 (C=Y^2-X^3), m=1.
    for n in (4, 5):
        s = tuple(atom(n, i) for i in range(n))
        x, u = s[:2]
        v = add(atom(n, -1), u, p)
        qpoly = mul(u, power(v, 2, p, n), p)
        qpoly = add({}, qpoly, p, p - 1)
        for m in (1, 2, p):
            q = p if m < p else p * p
            k, j = divmod(q - 1, m)
            exponent = j + m * k
            # Factor monomial's exponents directly, keep unit polynomial sparse.
            a = {(q - 1, exponent) + (q - 1,) * (n - 2): pow(p - 1, m * k, p)}
            a = mul(a, power(v, 2 * m * k, p, n), p)
            if m == 1:
                base = {(q - 1, 0) + (q - 1,) * (n - 2): 1}
                need(a == mul(base, power(qpoly, k, p, n), p), 'Cartier chart input')
            tr = trace(a, q, p, ext)
            need(tr.get((0,) * n) == pow(p - 1, m * k, p), 'Cartier boundary unit')
    # Independently verify basis compatibility on nonlinear coordinate change y0=x0+x1^2.
    n = 4
    s = tuple(atom(n, i) for i in range(n))
    y = (add(s[0], mul(s[1], s[1], p), p),) + s[1:]
    src = atom(n, -1, p if ext else 1)
    for b, tail in zip(y, (1, 0, 0, 0)):
        src = mul(src, power(b, p - 1 + p * tail, p, n), p)
    root = p * (p - 1) if ext else 1
    need(trace(src, p, p, ext) == mul(atom(n, -1, root), y[0], p), 'intrinsic trace in two bases')


def samples():
    test_core()
    test_smith()
    test_barriers()
    for p, ext in ((5, False), (5, True), (7, False)):
        test_trace(p, ext)
        test_cusps(p, ext)
        for n, r in ((4, 2), (5, 2), (5, 3)):
            test_maps(p, ext, n, r)
        test_maps(p, ext, 4, p)


# Unique source anchors; neither checks nor fixtures are rewritten.
MUT = (
    ('a % p ~+ b % p', 'a % p ~- b % p', 'test_core()'),
    ('a // p ~+ b // p', 'a // p ~- b // p', 'test_core()'),
    ('s * v + ~2 * t * w', 's * v ~+ t * w', 'test_core()'),
    ('s * w ~+ t * v', 's * w ~- t * v', 'test_core()'),
    ('int(i =~= slot)', 'int(i !~= slot)', 'test_core()'),
    ('if c e~lse {}', 'if not c~ else {}', 'test_core()'),
    ('km(c, sc~alar, p)', 'km(c,~ 1, p)', 'test_core()'),
    ('r.get(e~, 0), km', '0,~ km', 'test_core()'),
    ('i + j for i, ~j in zip(e, f)', 'i + 2*j for i,~ j in zip(e, f)', 'test_core()'),
    ('km(c, d~, p), p)', 'ka(c, d~, p), p)', 'test_core()'),
    ('for _ in ~range(j):', 'for _ in ra~nge(j + 1):', 'test_core()'),
    ('r = atom~(n, -1)\n', 'r = ato~m(n, 0)\n', 'test_core()'),
    ('e[i] %~ p, p)', '(e[i] + 1~) % p, p)', 'test_core()'),
    ('f[i]~ -= 1', 'f[i]~ += 1', 'test_core()'),
    ('mul(df[j], dg[i~], p), p, p - 1)', 'mul(df[j], dg~[i], p), p, 1)', 'test_core()'),
    ('mul(df[i],~ dg[j], p)', 'mul(df[i],~ dg[i], p)', 'test_core()'),
    ('i * v f~or i, v', 'i + v f~or i, v', 'test_core()'),
    ('in zip(e, wt)) for ~e in a), default=-1)', 'in zip(e, wt)) for ~e in a), default=0)', 'test_core()'),
    ('wt[i] ~+ wt[j]', 'wt[i] ~- wt[j]', 'test_core()'),
    ('d + h f~or d, h', 'd - h f~or d, h', 'test_core()'),
    ('(-math.comb~(r, j)) % p', 'math.comb~(r, j) % p', 'test_maps(5, False, 4, 2)'),
    ('power(h, j~ - 1, p, n)', 'power(h,~ j, p, n)', 'test_maps(5, False, 4, 2)'),
    ('mul(h, ~s[0], p)', 'mul(h, ~s[1], p)', 'test_maps(5, False, 4, 2)'),
    ('power(s[1], ~r, p, len(s))', 'power(s[1], r ~+ 1, p, len(s))', 'test_maps(5, False, 4, 2)'),
    ('power(add(t, d~, p), i, p, n)', 'power(add(t, d, p~, p - 1), i, p, n)', 'test_maps(5, False, 4, 2)'),
    ('power(t, i, p,~ n), p, p - 1)', 'power(t, i, ~p, n), p, 1)', 'test_maps(5, False, 4, 2)'),
    ('add(zero, sta~rt, p, p - 1)', 'add(zero, s~tart, p, 1)', 'test_maps(5, False, 4, 2)'),
    ('now = add(~s[3], d, p)', 'now = add(s[3]~, d, p, p - 1)', 'test_maps(5, False, 4, 2)'),
    ('mul(y, t,~ p), p, 2)', 'mul(y, t,~ p), p, 3)', 'test_smith()'),
    ('y = add(y, mul(z,~ t, p), p, p - 1)', 'y = add(y, mul(~z, t, p), p, 1)', 'test_smith()'),
    ('(i + 1) ~% q == 0', 'i % q~ == 0', 'test_core()'),
    ('(i + 1) // q ~- 1 for i in v', '(i + 1) // ~q for i in v', 'test_core()'),
    ('(-(b //~ p)) % p', '(b // ~p) % p', 'test_core()'),
    ('sum(i * h~ for i, h', 'sum(i + h~ for i, h', 'test_cusps(5, False)'),
    ('math.comb(i, j) for~ i, j in zip(ii, jj)', 'int(j == 0) for i~, j in zip(ii, jj)', 'test_cusps(5, False)'),
    ('d = max(e[0] + ~e[1] for e in f)', 'd = max(e[0]~ for e in f)', 'test_maps(5, False, 4, 2)'),
    ('if e[0] +~ e[1] == d', 'if e[0~] == d', 'test_maps(5, False, 4, 2)'),
    ('v * d -~ sum(jj)', 'v * d +~ sum(jj)', 'test_cusps(5, False)'),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    samples()
    raw = Path(__file__).read_bytes()
    src = raw.decode('utf-8')
    need(not raw.startswith(b'\xef\xbb\xbf') and b'\r' not in raw and raw.endswith(b'\n'), 'encoding')
    need(max(map(len, raw.splitlines())) <= 240, 'line width')
    body = src.split('# Unique source anchors;')[0]
    for tag, replacement, probe in MUT:
        old, new = tag.replace('~', ''), replacement.replace('~', '')
        need(src.count(old) == 1 and body.count(old) == 1 and old != new, 'anchor ' + old)
        ns = {}
        exec(compile(body.replace(old, new), '<mutated>', 'exec'), ns)
        ns['CheckError'] = CheckError
        try:
            exec(probe, ns)
        except CheckError:
            continue
        raise CheckError('surviving mutation: ' + old)
    print('F5,F25,F7: 4D/5D inverse identities, coupled cocycles and same-dimension factorizations PASS')
    print('F5 Smith pair (raw,form): 0/2 2/4 2/4 2/4 4/6 4/6 4/6; reverse crosses raw threshold at move 3, form threshold at move 6')
    print('F25 toy: 5/6 minors, raw=6, form=8, not a coordinate pair; spectral_collapse_barrier and F3 char3_counterexample PASS')
    print('Cartier nonzero boundary unit, nonlinear basis change and exact multi-cusp layers PASS')
    print('unique semantic mutations killed: %d/%d' % (len(MUT), len(MUT)))


if __name__ == '__main__':
    main()
