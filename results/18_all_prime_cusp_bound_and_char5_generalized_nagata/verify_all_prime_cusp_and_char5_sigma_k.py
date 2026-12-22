# -*- coding: utf-8 -*-
"""Finite algebraic witnesses, not a machine proof of the SU existence theorem."""
import ast
import itertools
import math
import sys
from pathlib import Path


class Wrong(ValueError):
    pass


def ck(test, label):
    if not test:
        raise Wrong(label)


O = (0, 0, 0)
X, Y, Z = ({e: 1} for e in ((1, 0, 0), (0, 1, 0), (0, 0, 1)))
ONE = {O: 1}


def term(i, j, k, a=1):
    return {(i, j, k): a} if a else {}


def add(p, *args):
    out = {}
    for poly in args:
        for e, a in poly.items():
            out[e] = (out.get(e, 0) + a) % p
    return {e: a for e, a in out.items() if a}


def scale(p, a, f):
    return {e: a * b % p for e, b in f.items() if a * b % p}


def mul(p, f, g):
    out = {}
    for (i, j, k), a in f.items():
        for (u, v, w), b in g.items():
            e = i + u, j + v, k + w
            out[e] = (out.get(e, 0) + a * b) % p
    return {e: a for e, a in out.items() if a}


def prod(p, *args):
    ans = ONE
    for g in args:
        ans = mul(p, ans, g)
    return ans


def power(p, f, n):
    ck(n >= 0, "polynomial power")
    ans = ONE
    while n:
        if n % 2:
            ans = mul(p, ans, f)
        n //= 2
        if n:
            f = mul(p, f, f)
    return ans


def subst(p, poly, xyz):
    memo, ans = {}, {}
    for ex, a in poly.items():
        f = term(0, 0, 0, a)
        for j, n in enumerate(ex):
            if (j, n) not in memo:
                memo[j, n] = power(p, xyz[j], n)
            f = mul(p, f, memo[j, n])
        ans = add(p, ans, f)
    return ans


def deriv(p, f, j):
    out = {}
    for e, a in f.items():
        b = a * e[j] % p
        if b:
            u = list(e)
            u[j] -= 1
            out[tuple(u)] = b
    return out


def minor(p, f, g, i, j):
    a = mul(p, deriv(p, f, i), deriv(p, g, j))
    b = mul(p, deriv(p, f, j), deriv(p, g, i))
    return add(p, a, scale(p, -1, b))


def nag(p, t, c):
    delta = add(p, mul(p, X, t), mul(p, Y, Y))
    u = mul(p, c, delta)
    f = add(p, X, scale(p, -2, mul(p, Y, u)), scale(p, -1, prod(p, t, u, u)))
    g = add(p, Y, mul(p, t, u))
    return f, g, Z


def lex_key(e):
    return sum(e), e[0], e[1]


def lcmon(f):
    e = max(f, key=lex_key)
    return e, f[e]


def area(a, b):
    return a[0] * b[1] - a[1] * b[0]


def in_cone(a, b, c):
    # a = u*b + v*c for nonnegative INTEGERS (not just nonnegative rationals).
    det = area(b, c)
    u, v = area(a, c), area(b, a)
    return u % det == 0 and v % det == 0 and u * det >= 0 and v * det >= 0


def case_family(n, d, simple):
    p = 5
    if simple:
        t, c = term(0, 0, n), ONE
    else:
        t, c = add(p, term(0, 0, n, 2), ONE), add(p, term(0, 0, d, 3), ONE) if d else term(0, 0, 0, 3)
    a, b = lcmon(t)[1], lcmon(c)[1]
    f, g, z = memo = nag(p, t, c)
    inv = nag(p, t, scale(p, -1, c))
    base = X, Y, Z
    for inner, outer in ((memo, inv), (inv, memo)):
        ck(tuple(subst(p, h, inner) for h in outer) == base, "two-sided composition")
    de = add(p, mul(p, X, t), mul(p, Y, Y))
    ck(subst(p, de, memo) == de, "invariant")
    ck(minor(p, f, g, 0, 1) == ONE and z == Z, "Jacobian and wedge")
    h = (lcmon(f), lcmon(g), lcmon(z))
    expected = (((2, 0, 3 * n + 2 * d), -a**3 * b**2 % p), ((1, 0, 2 * n + d), a**2 * b % p), ((0, 0, 1), 1))
    ck(h == expected, "parameterized heads")
    v = [(e[0], e[2]) for e, unused in h]
    ck([area(v[i], v[j]) for i, j in ((0, 1), (0, 2), (1, 2))] == [n, 2, 1], "integer areas")
    ck(sum(sum(x) for x in v) == 5 * n + 3 * d + 4, "degree test")
    for i, j, l in itertools.permutations(range(3)):
        u, w, h = v[i], v[j], v[l]
        ck(not in_cone(u, w, h), "semigroup")
        twice = tuple(2 * x for x in h)
        ck(all(area(e, w) for e in (u, h, twice)) and len(set((u, h, twice))) == 3, "standard SU")
        for t0 in range(6):
            for t1 in range(6):
                head = tuple(t0 * x + t1 * y for x, y in zip(w, h))
                ck((area(head, w) == 0) == (t1 == 0), "weak SU branch j")
                ck((area(head, h) == 0) == (t0 == 0), "weak SU branch l")


def eg(r, s):
    b = next(i for i in range(1, r) if (i * s) % r == 1)
    a = (b * s - 1) // r
    return a, b


def wedge_degree(p, f, g):
    keep = [minor(p, f, g, i, j) for i, j in ((0, 1), (0, 2), (1, 2))]
    return max(sum(e) + 2 for h in keep for e in h)


def ord_bin(p, f, r, s, lam):
    # Monic division by Y^r - lambda X^s; return exact order for nonzero f.
    m = 0
    while f:
        h, out = dict(f), {}
        while h:
            i, j, k = max(h, key=lambda e: (e[1], e[0], e[2]))
            if j < r:
                return m
            a = h.pop((i, j, k))
            u = i, j - r, k
            out[u] = a
            v = i + s, j - r, k
            h = add(p, h, {v: lam * a})
        m += 1
        f = out
    raise Wrong("undefined order for zero")


def chartpoly(p, poly, r, s, a, b, c):
    n = max(r * i + s * j for i, j, k in poly)
    cu = add(p, term(0, 0, 0, c), Y)
    ans = {}
    for (i, j, k), v in poly.items():
        h = prod(p, term(n - r * i - s * j, 0, 0, v), power(p, cu, b * i + a * j))
        ans = add(p, ans, h)
    return n, ans


def cusp_case(p, r, s, m, tail):
    a, b = eg(r, s)
    ck(b * s - a * r == 1, "Bezout")
    aa, bb = p - 1, 2 if p > 2 else 1
    lam = pow(bb, r, p) * pow(pow(aa, s, p), p - 2, p) % p
    c = pow(lam, p - 2, p)
    cusp = add(p, power(p, Y, r), scale(p, -lam, power(p, X, s)))
    poly = prod(p, X, Y, power(p, cusp, m))
    if tail:
        poly = add(p, poly, X)
    n, qpoly = chartpoly(p, poly, r, s, a, b, c)
    top = {e: v for e, v in poly.items() if r * e[0] + s * e[1] == n}
    ord_u = min(j for i, j, k in qpoly if i == 0)
    ck(ord_u == ord_bin(p, top, r, s, lam) == m, "independent multiplicities")
    f, g = power(p, X, r), power(p, X, s)
    if r % p:
        g = add(p, g, Y)
    else:
        f = add(p, f, Y)
    f, g = scale(p, aa, f), scale(p, bb, g)
    d = wedge_degree(p, f, g)
    real = subst(p, poly, (f, g, Z))
    low = n - (r + s) * m + m * d
    ck(max(sum(e) for e in real) == low, "sharp cusp bound")
    ck(low >= m * (r * s - r - s + d), "second bound")


def ctr(p, q, f):
    out = {}
    for e, a in f.items():
        if all((v + 1) % q == 0 for v in e):
            h = tuple((v + 1) // q - 1 for v in e)
            out[h] = a % p
    return out


def pull(p, r, s, a, b, c, f):
    # S=x^A/y^B, U=x^s/y^r-c; multiply by the Jacobian of the full top form.
    out = {}
    for (i, j, k), cf in f.items():
        for l in range(j + 1):
            w = cf * math.comb(j, l) * pow(-c, j - l, p)
            h = (a * i + s * l + a + s - 1, -b * i - r * l - b - r - 1, k)
            out[h] = (out.get(h, 0) + w) % p
    return {e: v for e, v in out.items() if v}


def tracecase(p, r, s, m, e):
    q = p**e
    n, rem = divmod(q - 1, m)
    a, b = eg(r, s)
    c = p - 1
    aq = p - 1
    # Generic boundary polynomial with unit A(0) and genuine transverse error.
    Q = add(p, mul(p, power(p, Y, m), add(p, term(0, 0, 0, aq), Y)), X, mul(p, X, Y))
    eta = mul(p, term(q - 1, rem, q - 1), power(p, Q, n))
    boundary = ctr(p, q, eta)
    ck(boundary.get(O) == pow(aq, n, p), "boundary unit")
    src = pull(p, r, s, a, b, c, eta)
    val = ctr(p, q, src)
    ck(val and val == pull(p, r, s, a, b, c, boundary), "base-independent Cartier")
    if e > 1:
        t = src
        for unused in range(e):
            t = ctr(p, p, t)
        ck(t == val, "iteration")
    for wt in ((1, 1, 1), (7, 4, 2), (2, 7, 3)):
        def deg(u):
            return max(sum(w * (v + 1) for w, v in zip(wt, z)) for z in u)
        ck(q * deg(val) <= deg(src), "Cartier contraction")


def cusp_trace(p, r, s, m, e):
    # Actual cusp C^m, c=1. Perform the source computation on POLYNOMIAL top
    # forms after clearing Laurent poles by a common q-th power, then shear.
    q = p**e
    n, rem = divmod(q - 1, m)
    a, b = eg(r, s)
    L = a * r * m * n
    sign = pow(-1, m * n, p)
    # Q(0,U)=(-U)^m(1+U)^(A*r*m) and Q has no S terms in this example.
    eta = mul(p, term(q - 1, rem + m * n, q - 1, sign), power(p, add(p, ONE, Y), L))
    boundary = ctr(p, q, eta)
    ck(boundary == scale(p, sign, power(p, add(p, ONE, Y), L // q)), "actual cusp boundary")
    ck(boundary.get(O) == sign, "actual cusp unit")

    def in_xvz(i, j, k, cf):
        if r % p:
            return term(r * i + r - 1, j, k, cf * r % p)
        return term(s * j + s - 1, i, k, -cf * s % p)

    def lift(P, T, zexp, cf):
        # S^P t^T z^zexp dS dt dz -> f,g -> x,v. This uses t not U.
        i = a * (P + 1) + s * (T + 1) - 1
        j = -b * (P + 1) - r * (T + 1) - 1
        return in_xvz(i, j, zexp, cf)

    src = {}
    for j in range(q):
        cf = sign * math.comb(q - 1, j) * pow(-1, q - 1 - j, p)
        src = add(p, src, lift(q - 1, L + j, q - 1, cf))
    img = lift(0, L // q, 0, sign)
    def clear(axis):
        t = min(h[axis] for h in src)
        return max(0, -(t // q), -min(h[axis] for h in img))
    hx, hv = clear(0), clear(1)
    src = mul(p, src, term(q * hx, q * hv, 0))
    img = mul(p, img, term(hx, hv, 0))
    j = s if r % p else r
    xyz = X, add(p, Y, power(p, X, j)), Z
    old, new = subst(p, src, xyz), subst(p, img, xyz)
    ck(ctr(p, q, old) == new and new, "actual two-frame rational cusp")
    ck(q * max(sum(x) + 3 for x in new) <= max(sum(x) + 3 for x in old), "actual cusp trace contraction")


def weak_num(d, v):
    g = math.gcd(d, v)
    r, s = d // g, v // g
    return g * (r * s - r - s)


def weak_tests():
    num = 0
    for d in range(2, 24):
        for v in range(d + 1, 64):
            if v % d:
                ck(weak_num(d, v) >= 1, "primitive weak obstruction")
                num += 1
    # Sharp configuration: primitive 2,3 with gcd=3; the coefficient cannot be 1.
    ck(weak_num(6, 9) == 3, "nonprimitive scaling")
    return num


def char3_counterexample():
    p = 3
    a, b = add(p, power(p, X, 18), power(p, X, 9), Y), add(p, power(p, X, 12), Z)
    u = add(p, power(p, a, 2), scale(p, -1, power(p, b, 3)))
    ck(max(sum(e) for e in u) == 27, "char3_counterexample degree")
    f = add(p, X, u)
    ck(add(p, f, scale(p, -1, u)) == X and not deriv(p, power(p, Y, 3), 1), "char3_counterexample zero derivative")
    ck(minor(p, f, a, 0, 1) == ONE and minor(p, a, b, 1, 2) == ONE, "char3_counterexample minors")


def controls(src):
    # Edit mathematical function bodies, compile each changed module, run the same
    # independent witnesses. Only a semantic discrepancy (Wrong) counts as a kill.
    mutations = [
        ("scale(p, -2, mul(p, Y, u))", "scale(p, 2, mul(p, Y, u))", "family"),
        ("scale(p, -1, prod(p, t, u, u))", "prod(p, t, u, u)", "family"),
        ("g = add(p, Y, mul(p, t, u))", "g = add(p, Y, u)", "family"),
        ("u = mul(p, c, delta)", "u = delta", "family"),
        ("u[j] -= 1", "u[j] += 1", "family"),
        ("3 * n + 2 * d", "3 * n + d", "family"),
        ("u % det == 0 and v % det == 0 and", "", "family"),
        ("- a[1] * b[0]", "+ a[1] * b[0]", "family"),
        ("(b * s - 1) // r", "(b * r - 1) // s", "cusp"),
        ("b * i + a * j", "a * i + b * j", "cusp"),
        ("{v: lam * a}", "{v: -lam * a}", "cusp"),
        ("sum(e) + 2", "sum(e) + 1", "cusp"),
        ("n - (r + s) * m", "n - (r + s - 1) * m", "cusp"),
        ("all((v + 1) % q == 0 for v in e)", "all(v % q == 0 for v in e)", "trace"),
        ("(v + 1) // q - 1", "(v + 1) // q", "trace"),
        ("term(q - 1, rem, q - 1)", "term(q - 1, 0, q - 1)", "trace"),
        ("+ a + s - 1", "+ a + s", "trace"),
        ("- b - r - 1", "- b - r", "trace"),
        ("img = lift(0, L // q, 0, sign)", "img = lift(0, L // q + 1, 0, sign)", "actual"),
        ("rem + m * n, q - 1, sign", "rem + m * n - 1, q - 1, sign", "actual"),
        ("return g * (r * s - r - s)", "return r * s - r - s", "weak"),
    ]
    body = src.split("\ndef controls(")[0]
    for old, new, what in mutations:
        ck(body.count(old) == 1, "mutant target: " + old)
        ns = {"__name__": "mutated"}
        exec(compile(body.replace(old, new, 1), "<mutant>", "exec"), ns)
        try:
            if what == "family":
                ns["case_family"](5, 2, False)
            elif what == "cusp":
                ns["cusp_case"](5, 3, 2, 5, True)
            elif what == "trace":
                ns["tracecase"](5, 3, 2, 5, 2)
                ns["tracecase"](5, 3, 2, 7, 2)
            elif what == "actual":
                ns["cusp_trace"](5, 2, 3, 5, 2)
            else:
                ns["weak_tests"]()
        except ns["Wrong"]:
            continue
        raise Wrong("survived mutation: " + old)
    return len(mutations)


def hygiene(raw):
    src = raw.decode("utf-8")
    ck(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and raw.endswith(b"\n"), "LF and BOM")
    ck(max(map(len, raw.splitlines())) <= 240, "physical line width")
    tree = ast.parse(src, feature_version=(3, 9))
    for t in ast.walk(tree):
        ck(type(t).__name__ not in ("Match", "Assert"), "syntax")
        ck(not (isinstance(t, ast.Constant) and isinstance(t.value, float)), "integer constants")
        ck(not (isinstance(t, ast.Attribute) and t.attr == "bit_count"), "3.9 attributes")
        ck(not (isinstance(t, ast.BinOp) and isinstance(t.op, ast.Pow) and isinstance(t.right, ast.UnaryOp)), "power")
    return src


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src = hygiene(Path(__file__).read_bytes())
    cs = ts = fs = ct = 0
    for p in (2, 3, 5, 7):
        z = 3 if p == 2 else 2
        for r, s in sorted({(2, 3), (3, 2), (p, z), (z, p)}):
            for m in (0, 1, p, 2 * p):
                for tail in (False, True):
                    cusp_case(p, r, s, m, tail)
                    cs += 1
            for m, e in ((1, 1), (p, 2), (p + 1, 2)):
                tracecase(p, r, s, m, e)
                ts += 1
            for m, e in ((1, 1), (p, 2)):
                cusp_trace(p, r, s, m, e)
                ct += 1
    for n in range(1, 9):
        for d, pure in ((0, True), (0, False), (2, False)):
            case_family(n, d, pure)
            fs += 1
    char3_counterexample()
    ws, nc = weak_tests(), controls(src)
    print("PASS | sharp cusp evaluations: %d | two-frame Cartier traces: %d" % (cs, ts))
    print("PASS | rational traces on actual cusp pairs after clearing q-th power denominators: %d" % ct)
    print("PASS | polynomial family cases: %d | ordered triples: %d | weak exponent pairs: %d" % (fs, 6 * fs, ws))
    print("PASS | char3_counterexample barrier | semantic source mutants killed: %d/%d | Python 3.9 grammar" % (nc, nc))


if __name__ == "__main__":
    main()
