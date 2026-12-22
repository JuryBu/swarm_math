"""Independent finite computations for nagata_p9; includes frozen Phase 8 comparison oracles. Stdlib only; no Lean oracle."""
import base64
import hashlib
import itertools
import json
import math
import sys
import zlib
from fractions import Fraction
from pathlib import Path


def need(ok, label):
    if not ok:
        raise ValueError(label)


def dot(row, point):
    return sum(a * b for a, b in zip(row, point))


def radix(rows, points):
    base = 1 + max([0] + [dot(row, p) for row in rows[1:] for p in points])
    return tuple((a * base + b) * base + c for a, b, c in zip(*rows))


def project_rows(rows):
    pos = [(v, t) for v, t in rows if v[0] > 0]
    neg = [(v, t) for v, t in rows if v[0] < 0]
    out = [(v[1:], t) for v, t in rows if v[0] == 0]
    for a, e in pos:
        for b, f in neg:
            out.append((tuple(a[0] * y - b[0] * x for x, y in zip(a[1:], b[1:])), e or f))
    return out


def recover(rows, tail):
    lower, upper = [], []
    for v, strict in rows:
        if v[0]:
            (lower if v[0] > 0 else upper).append((Fraction(-dot(v[1:], tail), v[0]), strict))
    lo = max((x for x, _ in lower), default=None)
    hi = min((x for x, _ in upper), default=None)
    if lo is None:
        return Fraction(0) if hi is None else hi - 1
    if hi is None:
        return lo + 1
    return (lo + hi) / 2


def solve(rows, n):
    if not n:
        return None if any(strict for _, strict in rows) else ()
    tail = solve(project_rows(rows), n - 1)
    if tail is None:
        return None
    return (recover(rows, tail),) + tail


def realize(points, source):
    rows = [(tuple(int(i == j) for j in range(3)), True) for i in range(3)]
    for i, a in enumerate(points):
        for b in points[i + 1:]:
            d = tuple(y - x for x, y in zip(a, b))
            sa, sb = source(a), source(b)
            if sa <= sb:
                rows.append((d, sa < sb))
            if sb <= sa:
                rows.append((tuple(-x for x in d), sb < sa))
    q = solve(rows, 3)
    if q is None:
        return None
    den = math.lcm(*(t.denominator for t in q))
    return tuple(int(t * den) for t in q)


# F25 = F5[T]/(T^2-2). Each encoded scalar is a+5b.
def add(a, b):
    return (a % 5 + b % 5) % 5 + 5 * ((a // 5 + b // 5) % 5)


def mul(a, b):
    x, y = a % 5, a // 5
    z, t = b % 5, b // 5
    return (x * z + 2 * y * t) % 5 + 5 * ((x * t + y * z) % 5)


def power(a, n):
    v = 1
    for _ in range(n):
        v = mul(v, a)
    return v


def chart(b, c):
    return power(c, 3 if b == 2 else 2), c, power(c, 23)


ZERO = (0, 0, 0)
X, Y, Z = tuple({tuple(int(i == j) for j in range(3)): 1} for i in range(3))


def scalar(c):
    return {ZERO: c} if c else {}


def plus(a, b):
    out = dict(a)
    for p, c in b.items():
        out[p] = add(out.get(p, 0), c)
        if not out[p]:
            del out[p]
    return out


def times(a, b):
    out = {}
    for p, c in a.items():
        for q, d in b.items():
            e = tuple(x + y for x, y in zip(p, q))
            out[e] = add(out.get(e, 0), mul(c, d))
    return {e: c for e, c in out.items() if c}


def ppow(p, n):
    out = scalar(1)
    for _ in range(n):
        out = times(out, p)
    return out


def minus(a, b):
    return plus(a, times(scalar(4), b))


def top(p, w):
    if not p:
        return None, {}
    high = max(dot(w, e) for e in p)
    return high, {e: c for e, c in p.items() if dot(w, e) == high}


def cusp_loss(f, g, b, c):
    return minus(ppow(f, b), times(scalar(c), ppow(g, 5)))


def evaluate(p, args):
    out = {}
    for e, c in p.items():
        term = scalar(c)
        for n, t in zip(e, args):
            term = times(term, ppow(t, n))
        out = plus(out, term)
    return out


def shear_split(p, shift):
    c = p.get((0, 1, 0), 0)
    quad = {i: v for i, v in p.items() if i[1] == 0}
    return c, evaluate(quad, (minus(X, scalar(shift)), {}, {}))


def real_peak(p):
    n, layer = top(p, (5, 2, 0))
    return n, tuple(sorted(layer))


def erase_term(p, k):
    return minus(p, {k: p[k]})


def normal(psi, p):
    correction = evaluate(psi, (Y, {}, {}))
    return minus({}, evaluate(p, (plus(X, correction), Y, {})))


def step(v, axis, correction):
    args = tuple(x for i, x in enumerate(v) if i != axis) + ({},)
    new = plus(v[axis], evaluate(correction, args))
    return tuple(new if j == axis else x for j, x in enumerate(v))


def two(v, psi, e):
    first = step(v, 0, minus({}, psi))
    return first, step(first, 1, minus({}, scalar(e)))


def test_radix():
    count = 0
    pts = list(itertools.product(range(3), repeat=3))
    for rows in (((1, 1, 1), (1, 0, 0), (0, 1, 0)), ((0, 0, 1), (2, 2, 0), (1, 1, 0)), ((0, 0, 0), (1, 1, 0), (0, 0, 1))):
        r = radix(rows, pts)
        need(min(r) > 0, "radix")
        for a, b in itertools.product(pts, repeat=2):
            need((tuple(dot(t, a) for t in rows) <= tuple(dot(t, b) for t in rows)) == (dot(r, a) <= dot(r, b)), "radix")
            count += 1
    return count


def test_fm():
    systems = [([((2, -1), True), ((-3, 2), False), ((0, 1), True)], True),
               ([((1, -1), False), ((-1, 1), True)], False), ([((0, 0), True)], False),
               ([((1, -1), False), ((-1, 1), False), ((0, 1), True)], True),
               ([((-2, -1), True), ((0, 1), True)], True), ([((2, -1), True)], True)]
    for rows, possible in systems:
        point = solve(rows, 2)
        need((point is not None) == possible, "elimination")
        if possible:
            need(all(dot(a, point) > 0 if e else dot(a, point) >= 0 for a, e in rows), "elimination")
    pts = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (0, 2, 0), (1, 0, 1))
    for rows in (((1, 1, 1), (-7, 2, -3)), ((0, 0, 1), (1, 1, -2)), ((1, 1, 1),)):
        def source(x):
            return tuple(dot(r, x) for r in rows)
        out = realize(pts, source)
        need(out is not None and min(out) > 0, "elimination")
        for a, b in itertools.product(pts, repeat=2):
            need((source(a) <= source(b)) == (dot(out, a) <= dot(out, b)), "elimination")
    return len(systems) + 3


def test_field():
    count = 0
    for c in range(1, 25):
        for b in (2, 3):
            x, y, k = chart(b, c)
            need(x and y and mul(k, c) == 1 and power(y, 5) == mul(k, power(x, b)), "field chart")
            count += 1
    need(power(5, 5) != 5 and mul(5, 5) == 2, "field chart")
    return count


def test_cut():
    count = 0
    for b, a, weight in itertools.product((2, 3), (5, 8, 17), ((1, 1, 1), (2, 2, 1))):
        base = plus(X, Y)
        f = plus(times(scalar(a), ppow(base, 5)), Z)
        g = plus(ppow(base, b), scalar(3))
        h, A = top(f, weight)
        t, B = top(g, weight)
        c = power(a, b)
        need(h * b == 5 * t and A == times(scalar(a), ppow(base, 5)) and B == ppow(base, b), "filtered power")
        need(cusp_loss(A, B, b, c) == {}, "filtered power")
        gap, _ = top(cusp_loss(f, g, b, c), weight)
        need(gap is not None and gap < h * b, "filtered power")
        count += 1
    return count


def test_shear():
    count = 0
    for shift, rho in itertools.product((0, 1, 4), (1, 2, 5)):
        for h in range(3 * rho + 1, 5 * rho + 1):
            grid = {(i, j, 0) for i, j in itertools.product(range(7), repeat=2) if 2 * rho * i + h * j <= 5 * rho}
            need(grid == {(0, 1, 0), (2, 0, 0), (1, 0, 0), ZERO}, "normal shear")
            p = {idx: k + 1 for k, idx in enumerate(sorted(grid))}
            c, psi = shear_split(p, shift)
            back = plus(times(scalar(c), Y), evaluate(psi, (plus(X, scalar(shift)), {}, {})))
            need(back == p and psi and max(i[0] * 2 for i in psi) == 4, "normal shear")
            count += 1
    return count


def test_small():
    count = 0
    for n in range(14):
        keys = [(i, j, 0) for i, j in itertools.product(range(4), range(9)) if 5 * i + 2 * j == n]
        if not keys:
            continue
        p = {k: 2 for k in keys}
        if n:
            p[ZERO] = 1
        eq, layer = real_peak(p)
        need(eq == n and layer == tuple(sorted(keys)), "virtual peak")
        if n < 10:
            need(len(layer) == 1 and all(5 * i + 2 * j < n for i, j, _ in erase_term(p, layer[0])), "virtual peak")
        count += 1
    return count


def test_glue():
    psi = plus(ppow(X, 2), scalar(3))
    p = minus(ppow(X, 2), ppow(Y, 5))
    theta = normal(psi, p)
    need(real_peak(theta) == (10, ((0, 5, 0), (2, 0, 0))), "same witness")
    u, s = plus(ppow(X, 5), Y), ppow(X, 2)
    g = plus(u, evaluate(psi, (s, {}, {})))
    need(evaluate(theta, (u, s, {})) == minus({}, evaluate(p, (g, s, {}))), "same witness")
    deg, _ = top(evaluate(theta, (u, s, {})), (1, 1, 1))
    need(deg == 9, "same witness")
    return 3


def test_steps():
    xyz = (X, Y, Z)
    checks = 0
    for k, corr in itertools.product(range(3), (plus(X, ppow(Y, 2)), scalar(3), minus(Y, X))):
        forward = step(xyz, k, corr)
        need(forward[k] != xyz[k] and step(forward, k, minus({}, corr)) == xyz, "elementary")
        checks += 1
    psi = plus(ppow(X, 2), scalar(1))
    old = (plus(X, evaluate(psi, (Y, {}, {}))), Y, Z)
    mid, end = two(old, psi, 2)
    need(mid == xyz and end == (X, minus(Y, scalar(2)), Z), "elementary")
    return checks + 1



def axis_projection(p):
    return {idx: c for idx, c in p.items() if idx[1] == 0 and idx[2] == 0}


def virtual_first(p, d, h):
    return max((d * t[0] + h * t[1] for t in p), default=None)


def common_monomial(i, j):
    if any(2 * a != 5 * b for a, b in zip(i, j)):
        return None
    return tuple(x // 2 for x in j)


def test_claims():
    cases = 0
    for d, h in itertools.product((2, 4, 6), (7, 9)):
        f = plus(ppow(X, h), ppow(Y, h))
        for n in range(4):
            p = plus(plus(times(scalar(3), ppow(X, n)), scalar(1)), times(Y, ppow(X, 7)))
            uni = axis_projection(p)
            ev = evaluate(p, (f, {}, {}))
            need(uni and min(t[1] + t[2] for t in uni) == 0 and all(t[1:] == (0, 0) for t in uni), "Claim 2")
            need(evaluate(uni, (f, Y, Z)) == ev and max(t[0] for t in uni) == n, "Claim 2")
            need(top(ev, (1, 1, 1))[0] == n * h and (n == 0 or n * h > d), "Claim 2")
            v = virtual_first(p, d, h)
            need(v == 7 * d + h and top(evaluate(p, (ppow(X, d), ppow(Y, h), {})), (1, 1, 1))[0] == v, "gap budget")
            cases += 1
    for t in itertools.product(range(3), repeat=3):
        i, j = tuple(5 * x for x in t), tuple(2 * x for x in t)
        need(common_monomial(i, j) == t, "power head")
        need(common_monomial(i, tuple(x + 1 for x in j)) is None, "power head")
        cases += 1
    return cases


def p9project(rows):
    dead = [(r[1:], s) for r, s in rows if r[0] == 0]
    pos = [(r, s) for r, s in rows if r[0] > 0]
    neg = [(r, s) for r, s in rows if r[0] < 0]
    for l, a in pos:
        for u, b in neg:
            c = tuple(l[0] * v - u[0] * t for t, v in zip(l[1:], u[1:]))
            dead.append((c, a or b))
    return dead


def p9recover(rows, x):
    den = math.prod(max(1, abs(r[0])) for r, _ in rows)
    lo = [-((den // r[0]) * dot(r[1:], x)) for r, _ in rows if r[0] > 0]
    hi = [(den // (-r[0])) * dot(r[1:], x) for r, _ in rows if r[0] < 0]
    if lo and hi:
        y = max(lo) + min(hi)
    elif lo:
        y = 2 * max(lo) + 1
    elif hi:
        y = 2 * min(hi) - 1
    else:
        y = 0
    return (y,) + tuple(2 * den * xi for xi in x)


def p9solve(rows, n):
    if n == 0:
        return None if any(s for r, s in rows) else ()
    t = p9solve(p9project(rows), n - 1)
    return None if t is None else p9recover(rows, t)


def p9rows(points, source):
    cons = [(tuple(int(i == j) for j in range(3)), True) for i in range(3)]
    for a in points:
        for b in points:
            diff = tuple(y - x for x, y in zip(a, b))
            if source(a) <= source(b):
                cons.append((diff, False))
            else:
                cons.append((tuple(-c for c in diff), True))
    return cons


def p9eval(ts, f, g):
    result = {}
    for i, j, c in ts:
        xi = ppow(f, i)
        yj = ppow(g, j)
        term = times(times(xi, yj), scalar(c))
        result = plus(result, term)
    return result


def p9layer(ts, w, f, g, cap):
    a, fh = top(f, w)
    b, gh = top(g, w)
    part = [(i, j, c) for i, j, c in ts if i * a + j * b == cap]
    return p9eval(part, fh, gh)


def p9raw(p, r):
    out = {}
    for e, c in p.items():
        residue = tuple(x % 5 for x in e)
        if residue == r:
            q = tuple(x // 5 for x in e)
            out[q] = c
    return out


def p9unslice(raw):
    out = {}
    for r, component in raw:
        for q, c in component.items():
            a = tuple(5 * x + y for x, y in zip(q, r))
            out[a] = c
    return out


def p9apply(a, b):
    return tuple(evaluate(g, b) for g in a)


def p9word(letters):
    a = (X, Y, Z)
    for b in letters:
        a = p9apply(a, b)
    return a


def p9second(f, g):
    return minus(g[1], f[1])


def p9third(f, g):
    return minus(g[2], f[2])


def p9tests():
    vec = list(itertools.product(range(-2, 3), repeat=2))
    candidates = [(v, s) for v in vec for s in (False, True)]
    witness = list(itertools.product(range(-6, 7), repeat=2))
    count = 0
    for rs in itertools.combinations_with_replacement(candidates, 2):
        rs = list(rs)
        q = p9solve(rs, 2)
        def fits(a):
            return all(dot(r, a) > 0 if s else dot(r, a) >= 0 for r, s in rs)
        exists = any(fits(a) for a in witness)
        need((q is not None) == exists and (fits(q) if q is not None else True), "integer projection/recovery")
        count += 1
    for source in (lambda a: (2 * a[0] + a[1], a[2], a[0]), lambda a: (a[1] + 3 * a[2], a[0] + a[2])):
        points = [ZERO, (1, 0, 0), (0, 2, 0), (0, 0, 3), (0, 0, 0)]
        q = p9solve(p9rows(points, source), 3)
        need(q is not None and min(q) > 0, "order window")
        need(all((source(a) <= source(b)) == (dot(q, a) <= dot(q, b)) for a in points for b in points), "order window")
    f = plus(plus(ppow(X, 2), ppow(Y, 2)), Z)
    g = plus(ppow(Z, 3), X)
    ts = [(3, 0, 7), (0, 2, 13), (1, 1, 11), (3, 0, 10)]
    actual = p9eval(ts, f, g)
    oracle = plus(plus(times(scalar(add(7, 10)), ppow(f, 3)), times(scalar(13), ppow(g, 2))), times(scalar(11), times(f, g)))
    need(actual == oracle, "actual virtual layer")
    w = (1, 1, 1)
    layer = p9layer(ts, w, f, g, 6)
    need(layer == {e: c for e, c in oracle.items() if sum(e) == 6}, "actual virtual layer")
    p = {(5, 2, 10): 11, (4, 9, 13): 10, (10, 2, 5): 16, (0, 0, 0): 24}
    raw = [(r, p9raw(p, r)) for r in itertools.product(range(5), repeat=3)]
    need(p9unslice(raw) == p, "raw coefficient reconstruction")
    need(p9raw(p, (0, 2, 0)) == {(1, 0, 2): 11, (2, 0, 1): 16}, "raw coefficient reconstruction")
    f = (X, Y, Z)
    trans = [step(f, 0, Y), step(f, 1, plus(X, Y)), step(f, 2, X)]
    word = p9word(trans)
    manual = tuple(evaluate(evaluate(a, trans[1]), trans[2]) for a in trans[0])
    need(word == manual and word != p9word(list(reversed(trans))), "composition orientation")
    for k, fn in ((1, p9second), (2, p9third)):
        F = p9apply(trans[0], trans[2])
        G = word
        M = step(F, k, plus(X, Y))
        others = tuple(v for j, v in enumerate(F) if j != k)
        need(minus(fn(F, G), fn(M, G)) == plus(*others), "shear correction necessity")
    return count + 2 + 2 + len(raw) + 1 + 2



MUTATIONS = (
    "eJyVVs1yozAMfhVtTqalbUKaS6c97Ut0h8nsOGCCtwRY2yTpdvLuK9kQftJCeshE/iR9liVLOAxnjMMNbLgWcAsbr5WjmQ8ztmkBPlQaoc1vxWN5pJUT1j6Es6RQoIoDyJz+dLh4WpPFEA4c/CUND+dr3PId7mDj"
    "RGtxhm97sKVJdiSKTO5kzo0scsckALdOrAp4HjtxzEEmsCfulxeY2yAb4EcDjG6XYZJSiXEvnN4tb91yzFMJU6kcsqIxboG7q72ZdU+lBw8Q9EgmCbAs97wsRR4zFvugOTyD3nieZekqTVVmgt0dgYp6pJLG3sD+"
    "mkiViIq9UIy4fTBcZp7vYfAkdSKnJaKfm0/ttQQs3oZKGYAthc1JMESXLY8UWWwvLAkQpVwZRxX5UBYHDACFYGl37kGBdwXJEW/sPzxNYC/xDRiyasAzMEFSJwZPWmlWYgQs8bF9/U7SyuxSZVmjyjjOzAglYhe/"
    "o7XmWx9Wnqths370OjUd8Y8Lww4+CI8Sm8ptSoYt+HzGpojqM5C5Dx+dUxFCzVGjUzwRvEB5vxWGsblPXnOPfrZyPdW8q7KsOhVc0Sov1I5n4NbNeJDhwo2HUz0eZDMvTtcwiD3PKm4E+1txbDTmCvmKLRTxjCum"
    "U5kYl/Ohqa3rp5ZTm5qiZCUyrPCq0lGdUw0ismpBy4Tutgv3UpkKqUrB33rlybEJ7SDQhTIiZhl/F6qeFmMW4dNi/Z196muONX97gjJ8W5+8i4s+VH6L+uOE97PJc9lJclQoHDo0TPBy/MI9Tl7vfFc7nUPaZpWg"
    "heY7AQdpcqF1fVfPbngzW2ItkdqytExjpq9904lNc3GgPqDI9yE/Sr3uZKLdxgeuttoxOheXuGt9XDWMKLWb0WIncsPVuwuCFGxvm7CtB57G+Xa0hE3T1bVJpNIG+4Tca3nR3aBuINGv6Cde8xGv8UhkfGzmhH14"
    "0Dpwazs2cDn/Wu2GW8blzpL/JAm/Xm7S0oeCnPFLb8WFfZakLRx34AHTlpewqWKcfY6MPkWc3jYreuKRxfICGVDYGQs4W+J6ttguP8IDvjnaR8Efl6NWt7zQfU27/g8gXjrH"
)


NEW_MUTATIONS = (
    "eNqlVsFy2jAQ/ZUNM52RG7sJmeSQTOixx556c5mOkGUQYyRHksHu13clARaBgkkutvV29+3Teld2no9MAqXSoFMwICRotcF7CTq/n8JkAvej9KzLTXCpny031uCTkJbPuYZaqyVnVih5pzlTa6670T"
    "TNR5WL+gpryKAJjxaj9uhtjA5nLTgtvtG65rIghKVAAQXPkgRDj01UFlvbFbIVTCDPCCm4dHr9crcaTkMyV7UkwQ0WyhKdj1+mKbT7Av85KvAr3E+ROAok2UHo5djh8jrc1Yq2pFIJvomVkGQhXJ1i"
    "PIvw4cwPKLxnHmNEjGQeuZItqNjGxsjtlWy2qStOHAO+Try2AoMCGAHD+X4qyd07oLIj5mh0EuCV4UBc/faeVXXBc3h2pDOq0YwTmsDrZLeYJS8uODZ+f2fscyhdYIaNkIXaeFKmpNkPUSHKMoUfFM"
    "X5KTph/KUb/m7CznOGcmfMF4G5CjiiJGI64X7G+0zeVmA317XaEBTq27hH5lukD6fMNrSCtdD+XtGO6zAryyho6adkGREvB9JYseKGhGsrUuiWuA3DaEU1YX4r5zzGycA0mpumsk5f1RgSVilYrleO"
    "YG/FETphHsCPjSVwUigO3xLvM/ftYLQOLSc8Eiy0twygrZ/5mlakphrllIsU5osgKIZ79EN8v+URozPs8Mtv0PdiC1/gyfdj6/qRJ/szxFke31l6Wk03wBQvS8EElxbcLEtjdeNHe1dbfCOiaLirnd"
    "7O8Q662UJXUe6U3d39VzSaPqVaNTZ/w38IYG4Id4vxx5Q+uVMYO6gLinAInKi/oiZvKeik1/142fHqXdB4F/QTu3At1lDL3YkxC9/tuZNHe/2xC41cZofKmVrVygjHj386Livd56Juyp/xpKw6QtMQ"
    "GWOzNCQcxqa5bbTcHgzzfIz/HCVew6kRmUpvmm9NPbdZcIpntNI6fKxAcsYNJutO0T94+odj+sPMw+in/wCzsH25"
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    tests = [test_radix, test_fm, test_field, test_cut, test_shear, test_small, test_glue, test_steps, test_claims, p9tests]
    counts = {f.__name__: f() for f in tests}
    src = Path(__file__).read_text(encoding="utf-8", errors="replace")
    rows = json.loads(zlib.decompress(base64.b64decode(MUTATIONS)))
    old_count = len(rows)
    rows += json.loads(zlib.decompress(base64.b64decode(NEW_MUTATIONS)))
    for a, b, target, label in rows:
        need(src.count(a) == 1, "nonunique anchor " + a)
        changed = src.replace(a, b)
        env = {"__name__": "isolated_mutant"}
        exec(compile(changed, "<source mutant>", "exec"), env)
        try:
            env[target]()
        except ValueError as err:
            need(str(err) == label, "unexpected rejection " + a + ": " + str(err))
        else:
            raise ValueError("survived: " + a)
    print(json.dumps({"cases": counts, "mutants": len(rows), "new_mutants": len(rows) - old_count, "status": "FINITE_EXACT_ONLY"}, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
