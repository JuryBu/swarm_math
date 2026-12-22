#!/usr/bin/env python3
"""Finite arithmetic witnesses, independent oracles and executable source mutations; not a proof assistant."""
import hashlib
import itertools
import math
import sys
from fractions import Fraction as Q
from pathlib import Path


LEDGER = []


def ck(ok, why):
    if not ok:
        raise ValueError(why)
    LEDGER.append(why)


# Exponent dictionaries over F5. General ambient arity.
def mon(e, c=1):
    return {tuple(e): c % 5} if c % 5 else {}


def add(*ps):
    s = {}
    for p in ps:
        for e, a in p.items():
            s[e] = (s.get(e, 0) + a) % 5
    return {e: a for e, a in s.items() if a}


def sc(a, p):
    return {e: (a * c) % 5 for e, c in p.items() if a * c % 5}


def mul(p, q):
    t = {}
    for a, c in p.items():
        for b, d in q.items():
            e = tuple(i + j for i, j in zip(a, b))
            t[e] = (t.get(e, 0) + c * d) % 5
    return {e: c for e, c in t.items() if c}


def pw(p, n, ar):
    r = mon((0,) * ar)
    while n:
        if n % 2:
            r = mul(r, p)
        n //= 2
        if n:
            p = mul(p, p)
    return r


def diff(p, j):
    out = {}
    for e, c in p.items():
        if e[j] % 5:
            a = list(e)
            a[j] -= 1
            out[tuple(a)] = c * e[j] % 5
    return out


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


def top(p, w):
    v = max(dot(e, w) for e in p)
    return v, {e: c for e, c in p.items() if dot(e, w) == v}


def sub(p, vs, ar):
    z = {}
    for e, a in p.items():
        s = mon((0,) * ar, a)
        for v, n in zip(vs, e):
            if n:
                s = mul(s, pw(v, n, ar))
        z = add(z, s)
    return z


def pos(n, i):
    return mon(tuple(int(i == j) for j in range(n)))


def d2(p, q, j, k):
    return add(mul(diff(p, j), diff(q, k)), sc(-1, mul(diff(p, k), diff(q, j))))


def d3(f, g, h):
    return add(*(mul(diff(f, i), d2(g, h, (i + 1) % 3, (i + 2) % 3)) for i in range(3)))


def sign(perm):
    return (-1) ** sum(i > j for k, i in enumerate(perm) for j in perm[k + 1:])


def det(m):
    return sum(sign(p) * math.prod(row[j] for row, j in zip(m, p)) for p in itertools.permutations(range(len(m))))


def minors(m):
    return [(-1) ** j * det([r[:j] + r[j + 1:] for r in m]) for j in range(len(m) + 1)]


def sparse_det(m, ar):
    r = {}
    for p in itertools.permutations(range(len(m))):
        t = mon([0] * ar, sign(p))
        for i, j in enumerate(p):
            t = mul(t, m[i][j])
        r = add(r, t)
    return r


def dsum(m):
    s = 0
    while m:
        m, r = divmod(m, 5)
        s += r
    return s


def vp(m):
    t = 0
    while m:
        m //= 5
        t += m
    return t


def support(b, depressed):
    pts = []
    for i in range(b):
        for j in range(1, 5):
            n = 5 * i + b * j
            if 5 * (b - 1) < n < 5 * b and (not depressed or i != b - 1):
                pts.append((n - 5 * (b - 1), i, j, n - b))
    return sorted(pts)


def radices(ds):
    es = [ds[0]]
    hs = []
    for v in ds[1:]:
        e = math.gcd(es[-1], v)
        hs.append(es[-1] // e)
        es.append(e)
    return es, hs


def carry(ds, u):
    es, hs = radices(ds)
    acc = []
    for i in range(len(ds) - 1, 0, -1):
        h = hs[i - 1]
        a = (u // es[i]) * pow(ds[i] // es[i], -1, h) % h if h > 1 else 0
        u -= a * ds[i]
        acc.append(a)
    ck(u % ds[0] == 0, 'not in group')
    return [u // ds[0]] + acc[::-1]


def matrix(ds):
    es, hs = radices(ds)
    rows = []
    for i, h in enumerate(hs, 1):
        a = carry(ds[:i], h * ds[i])
        rows.append([-v for v in a] + [h] + [0] * (len(ds) - i - 1))
    return rows


def bound(ds, D):
    _, hs = radices(ds)
    return D - ds[0] + sum((h - 1) * x for h, x in zip(hs, ds[1:]))


def digits(s, hs):
    a = []
    for h in hs:
        s, r = divmod(s, h)
        a.append(r)
    return tuple(a + [s])


def dtest():
    coeff = [1, 4, 0, 1, 3, 0, 0, 2]
    q = {tuple([i, 0]): a for i, a in enumerate(coeff) if a}
    ck(diff(q, 0) == {(0, 0): 4, (2, 0): 3, (3, 0): 2, (6, 0): 4}, 'formal derivative')
    ck(diff(pw(q, 5, 2), 0) == {}, 'Frobenius')
    x, y, z = (pos(3, j) for j in range(3))
    x2, y2 = pw(x, 2, 3), pw(y, 2, 3)
    f, g, h = add(x2, y), add(mul(x, y), z), add(y2, z, x)
    T = d3(f, g, h)
    ck(T == add(mon((2, 0, 0), 2), mon((1, 1, 0), -4), mon((0, 1, 0), -1), mon((0, 0, 0))), 'volume')
    data = []
    for b in (2, 3):
        expect = [[(1, 0, 3, 4), (2, 1, 1, 5), (3, 0, 4, 6), (4, 1, 2, 7)],
                  [(1, 1, 2, 8), (2, 0, 4, 9), (3, 2, 1, 10), (4, 1, 3, 11)]][b - 2]
        ck(support(b, False) == expect, 'raw exponents')
        keep = (1, 3) if b == 2 else (1, 2, 4)
        ck(tuple(r for r, i, j, v in support(b, True)) == keep, 'depressed exponents')
        H, W = (Q(10, 3), Q(1, 3)) if b == 2 else (Q(15, 2), Q(1, 2))
        ck(min(t[3] for t in expect) >= H + W, 'triple contradiction')
        for r, i, j, J in support(b, False):
            P = add(mon((b, 0)), mon((0, 5), -1), mon((i, j), 2), mon((0, 1), 1))
            phi = sub(P, [f, g], 3)
            co = sub(diff(P, 1), [f, g], 3)
            ck(top(diff(P, 1), [5, b])[0] == J, 'derivative grid')
            ck(d3(add(h, sc(-1, phi)), f, h) == mul(T, co), 'third exterior')
            data.append((b, r, J, len(phi), len(mul(T, co))))
    return data


def wtest():
    records = []
    x, y, z = (pos(3, i) for i in range(3))
    for v in (1, 2, 3, 4, 6, 11):
        f = add(pw(x, 10 * v, 3), y)
        g = add(pw(x, 15 * v, 3), pw(x, 9 * v, 3), z)
        U = add(pw(g, 2, 3), sc(-1, pw(f, 3, 3)))
        V = add(pw(U, 5, 3), sc(-2, pw(f, 12, 3)))
        W = [(d2(f, g, i, j), i, j) for i, j in itertools.combinations(range(3), 2)]
        D = max(top(t, (1, 1, 1))[0] + 2 for t, _, _ in W if t)
        a, u = top(U, (1, 1, 1))
        b, vstar = top(V, (1, 1, 1))
        ck(a == 24 * v and u == mon((24 * v, 0, 0), 2), 'wild U top')
        ck(b == 110 * v + 1 and vstar == mon((110 * v, 1, 0), -24), 'wild V top')
        residue = add(U, sc(-1, u))
        ck(top(residue, (1, 1, 1))[0] == 20 * v + 1, 'wild U tail')
        ck(D == 9 * v + 1 and D > 0, 'wild D')
        ds = [10 * v, 15 * v, a]
        ck(bound(ds, D) == b and b >= 5 * (5 * v + D), 'sharp bound')
        ck(d3(f, g, x) == mon((0, 0, 0)), 'genuine coordinate volume')
        # Explicit oriented jacobian cofactor in the surviving U column, abstract base (F,G).
        F, G = pos(2, 0), pos(2, 1)
        U0 = add(pw(G, 2, 2), sc(-1, pw(F, 3, 2)))
        V0 = add(pw(U0, 5, 2), sc(-2, pw(F, 12, 2)))
        br = d2(V0, U0, 0, 1)
        ck(br == mon((11, 1), -48), 'surviving wild minor')
        for w, i, j in W:
            ck(d2(V, U, i, j) == mul(sub(br, [f, g], 3), w), 'real minor')
        ck(radices(ds)[1] == [2, 5], 'wild index')
        records.append((a, b, D, len(U), len(V), len(br)))
    return records


def ltest():
    data = []
    # Three or more nested wild indices, index-one steps, and varying primitive columns.
    series = [[10, 15, 24], [60, 90, 138, 631], [250, 375, 650, 3035, 14999], [24, 36, 60, 54, 102, 97]]
    for ds in series:
        es, hs = radices(ds)
        L = matrix(ds)
        nums = minors(L)
        ck(nums == [i // es[-1] for i in ds] and any(i % 5 for i in nums), 'primitive minors')
        ck(math.prod(hs) == nums[0], 'integer index')
        ck(all(dot(r, ds) == 0 and all(a <= 0 for a in r[:i]) for i, r in enumerate(L, 1)), 'relation representation')
        for n in range(1, len(ds) + 1):
            d, e = ds[:n], es[n - 1]
            top_not = bound(d, 0)
            for u in range(max(0, top_not - 3 * e), top_not + 40 * e + 1, e):
                if u % e:
                    continue
                a = carry(d, u)
                ck(dot(a, d) == u, 'carry equality')
                ck(all(0 <= q < h for q, h in zip(a[1:], hs)), 'carry digits')
                ck(a[0] >= 0 or u <= top_not, 'conductor')
            ck(carry(d, top_not)[0] == -1, 'conductor endpoint')
        for n in range(300):
            a = digits(n, hs[1:])
            M = [math.prod(hs[1:j]) for j in range(1, len(hs) + 1)]
            ck(dot(a, M) == n and all(z < h for z, h in zip(a, hs[1:])), 'outer radix')
        data.append((ds, hs, nums, [i for i, a in enumerate(nums) if a % 5]))
    return data


def gtest():
    # Identity of signed graph-Jacobian maximal minors vs actual bracket, symbolically as F5[X,Y].
    F, G = pos(2, 0), pos(2, 1)
    vals = [F, G]
    R = [add(mon((0, 2, 0, 0)), mon((3, 0, 0, 0), -1)),
         add(mon((0, 0, 3, 0)), mon((1, 1, 0, 0), -2)),
         add(mon((0, 0, 0, 2)), mon((2, 0, 1, 0), -3))]
    for s in R:
        vals.append(sub(s, vals, 2))
    graph = [add(R[0], sc(-1, pos(4, 2))), add(R[1], sc(-1, pos(4, 3))), R[2]]
    data = []
    for j in range(4):
        m = [[sub(diff(s, l), vals, 2) for l in range(4) if l != j] for s in graph]
        a = sparse_det(m, 2)
        b = d2(vals[4], vals[j], 0, 1)
        ck(a == sc((-1) ** (j + 1), b) and b, 'triangular identity')
        data.append((len(a), sum(sum(e) * c for e, c in a.items())))
    return data


def ntest():
    # Full numeric obstruction for (r2), old digit/denominator filter, and Nagata leading forms.
    data = []
    for c in (1, 3):
        for m in range(5, 300):
            t = dsum(m)
            ck(4 * vp(m) == m - t, 'Legendre')
            b = 25 * m - 5 * t + 4 * c
            hmax = (b - 1) // 24
            ck(24 * hmax < b <= 24 * (hmax + 1), 'denominator strict')
            # Direct 5.11 positivity, exact admissible h grid, test c and cutoff independently.
            maxN = (4 * c + 20 * (m + vp(m)) - 1) // 4
            ck(maxN // 6 == hmax, 'denominator independent')
            if m < 25 and m + 4 * c - 5 * t > 0:
                data.append((c, m))
            if m >= 25:
                ck(m + 4 * c - 5 * t > 0, 'tail')
    ck([m for c, m in data if c == 1] == [5, 10, 15, 20], 'one cutoff')
    ck([m for c, m in data if c == 3] == [5, 6, 7, 10, 11, 12, 15, 16, 17, 20, 21, 22], 'three cutoff')
    x, y, z = (pos(3, i) for i in range(3))
    de = add(mul(x, z), mul(y, y))
    a = add(x, sc(-2, mul(de, y)), sc(-1, mul(mul(de, de), z)))
    b = add(y, mul(de, z))
    ex = []
    for f in (a, b, z):
        exp = max(f, key=lambda e: (sum(e), e[0], e[1]))
        ex.append(exp)
    ck(ex == [(2, 0, 3), (1, 0, 2), (0, 0, 1)], 'Nagata initials')
    for p, q, r in itertools.permutations(ex):
        ck(p[0] * q[2] != p[2] * q[0], 'paired independence')
        ck(not any(tuple(i * a + j * b for a, b in zip(q, r)) == p for i in range(4) for j in range(4)), 'nonmembership')
        ck(all(s != q and s[0] * q[2] != s[2] * q[0] for s in (p, r, tuple(2 * a for a in r))), 'SU obstruction')
    return data, ex


def run():
    LEDGER.clear()
    return [dtest(), wtest(), ltest(), gtest(), ntest(), ftest()]


def cusp_order(p):
    # In F5[X,Y], divide the VIRTUAL top by Y^2-X^3, not by its evaluated image.
    n, a = top(p, (2, 3))
    m = 0
    while True:
        q, rem = {}, dict(a)
        while rem:
            i, j = max(rem, key=lambda t: (t[1], t[0]))
            if j < 2:
                break
            c = rem.pop((i, j))
            q = add(q, mon((i, j - 2), c))
            rem = add(rem, mon((i + 3, j - 2), c))
        if rem:
            return n, m
        a, m = q, m + 1


def ftest():
    X, Y = pos(2, 0), pos(2, 1)
    U = add(pw(Y, 2, 2), sc(-1, pw(X, 3, 2)))
    V = add(pw(U, 5, 2), sc(-2, pw(X, 12, 2)))
    x, y, z = (pos(3, j) for j in range(3))
    f, g = add(pw(x, 10, 3), y), add(pw(x, 15, 3), pw(x, 9, 3), z)
    # Includes two same virtual-weight contributions, unequal true degrees at a single order,
    # equal true degrees across independent terminal exponents, and a Frobenius virtual top.
    fixtures = [[(3, 0, 1, 0, 2), (0, 0, 2, 0, 1)], [(0, 1, 0, 1, 3), (3, 1, 4, 0, 1), (1, 1, 0, 0, 2)],
                [(0, 0, 2, 1, 1), (5, 0, 0, 1, 2)], [(0, 0, 0, 2, 3), (0, 0, 0, 1, 2)],
                [(0, 0, 4, 0, 4), (0, 1, 0, 0, 3)], [(0, 1, 4, 0, 1), (0, 0, 0, 1, 1)]]
    ledger = []
    for row in fixtures:
        p = {}
        ln = []
        for a, b, c, d, t in row:
            sm = mul(mon((a, b), t), mul(pw(U, c, 2), pw(V, d, 2)))
            p = add(p, sm)
            ln.append((2 * a + 3 * b + 6 * (c + 5 * d), c + 5 * d, 10 * a + 15 * b + 24 * c + 111 * d))
        n, m = cusp_order(p)
        ck(n == max(v for v, s, r in ln) and m == min(s for v, s, r in ln if v == n), 'outer multiplicity')
        ev = sub(p, (f, g), 3)
        real, leading = top(ev, (1, 1, 1))
        ck(real == max(r for v, s, r in ln) and real >= m * 15, 'actual normal form')
        ledger.append((n, m, real, len(leading)))
    ck(len(ledger) == 6 and ledger[-1][-1] == 2, 'independent tied top')
    return ledger


def receipt():
    p = repr(run()).encode('ascii')
    q = ('\n'.join(LEDGER) + '\n').encode('utf-8')
    return len(LEDGER), hashlib.sha256(p).hexdigest(), hashlib.sha256(q).hexdigest()


# SOURCE-CONTROLS
GOLD = (6775, '2eb81fb6e69b6e25ee224ab0e954b8812bad1011c21da9ad30a2c4d4d3f37168',
        'c09f3ba8a34f6dcc926a52996a656288739ec62af3cf537139a061128c48a57a')

MUT = [
    ('add-collision', 's.get(e, 0) + a', 'a'),
    ('multiply-collision', 't.get(e, 0) + c * d', 'c * d'),
    ('scale-wrong-sign', '(a * c) % 5 for e', '(-a * c) % 5 for e'),
    ('ordinary-vs-divided', 'c * e[j] % 5', 'c % 5'),
    ('derivative-shift', 'a[j] -= 1', 'a[j] -= 0'),
    ('poisson-sign', 'sc(-1, mul(diff(p, k)', 'sc(1, mul(diff(p, k)'),
    ('oriented-wedge', '(i + 2) % 3))', '(i + 1) % 3))'),
    ('wedge-column-skipped', 'for i in range(3)))', 'for i in range(2)))'),
    ('wrong-weight', 'sum(i * j for i, j', 'sum(i + j for i, j'),
    ('lower-forms', 'if dot(e, w) == v', 'if dot(e, w) <= v'),
    ('raw-support-last-i', 'for i in range(b):', 'for i in range(b - 1):'),
    ('raw-support-last-j', 'for j in range(1, 5):', 'for j in range(1, 4):'),
    ('allow-dropped-column', 'not depressed or i != b - 1', 'True'),
    ('wrong-cofactor-degree', 'i, j, n - b))', 'i, j, n - 5))'),
    ('residual-diagonal', '5 * (b - 1) < n < 5 * b', '5 * (b - 1) + 1 < n < 5 * b'),
    ('modular-indices', 'es[-1] // e)', 'v // e)'),
    ('h-one-corruption', 'if h > 1 else 0', 'if h > 1 else 1'),
    ('remainder-reversed', '[u // ds[0]] + acc[::-1]', '[u // ds[0]] + acc'),
    ('lattice-gcd', 'math.gcd(es[-1], v)', 'es[-1]'),
    ('lattice-double-row', 'rows.append([-v for v in a] + [h]', 'rows.append([-2 * v for v in a] + [2 * h]'),
    ('unsigned-minors', '(-1) ** j * det(', 'det('),
    ('transposed-signs', 'sum(i > j for k, i', 'sum(i < j for k, i'),
    ('conductor-shift', 'return D - ds[0] + sum', 'return D - ds[0] + 1 + sum'),
    ('conductor-upper', '(h - 1) * x for h, x', 'h * x for h, x'),
    ('radix-lost-tail', 'tuple(a + [s])', 'tuple(a + [0])'),
    ('wild-term-loss', '9 * v, 3), z)', '8 * v, 3), z)'),
    ('wild-constant', 'sc(-2, pw(f, 12, 3))', 'sc(-1, pw(f, 12, 3))'),
    ('inseparable-key', 'pw(U, 5, 3)', 'pw(U, 4, 3)'),
    ('volume-degree', '1, 1, 1))[0] + 2 for t', '1, 1, 1))[0] + 1 for t'),
    ('graph-identity-tail', 'sc(-1, pos(4, 3))', 'sc(1, pos(4, 3))'),
    ('graph-removed-correction', 'mon((1, 1, 0, 0), -2)', 'mon((1, 1, 0, 0), 0)'),
    ('wild-minor-test-omitted', 'for w, i, j in W:', 'for w, i, j in W[:0]:'),
    ('skip-final-index', 'range(300):', 'range(299):'),
    ('replace-cusp-by-monomial', 'rem, mon((i + 3, j - 2), c)', 'rem, mon((i + 3, j - 2), 0)'),
    ('wrong-cusp-sign', 'rem, mon((i + 3, j - 2), c)', 'rem, mon((i + 3, j - 2), -c)'),
    ('fake-multiplicity', 'return n, m\n', 'return n, 1\n'),
    ('lost-terminal-exponent', 'c + 5 * d, 10 * a', 'c + 4 * d, 10 * a'),
    ('virtual-weight-change', '6 * (c + 5 * d)', '5 * (c + 5 * d)'),
    ('false-divided-inequality', '(b - 1) // 24', 'b // 24'),
    ('floor-zero-digit', 's += r\n', 's += int(bool(r))\n'),
    ('legendre-drop', 't += m\n', 't += m % 5\n'),
    ('wrong-Nagata-order', '(sum(e), e[0], e[1])', '(sum(e), e[1], e[0])'),
    ('miss-an-independent-pair', 'in itertools.permutations(ex):', 'in list(itertools.permutations(ex))[:-1]:')
]


def negative():
    body = Path(__file__).read_text(encoding='utf-8').split('# SOURCE-CONTROLS\n', 1)[0]
    out = []
    for name, old, new in MUT:
        ck(body.count(old) == 1 and old != new, 'bad mutation: ' + name)
        ns = {'__name__': 'isolated_mutant'}
        exec(compile(body.replace(old, new, 1), '<' + name + '>', 'exec'), ns)
        try:
            got = ns['receipt']()
        except (ArithmeticError, ValueError) as err:
            out.append((name, type(err).__name__))
        else:
            ck(got != GOLD, 'escaped mutation: ' + name)
            out.append((name, 'receipt mismatch'))
    return out


def anchors(path):
    by = Path(path).read_bytes()
    h = hashlib.sha256(by).hexdigest()
    ck(h == '0b2d5e0682d6c9b80d9648d79c9aeaa1e72e32be0e2fcdcfeadcafb6ce08e8b6' and len(by) == 197249, 'v2 source required')
    lines = by.decode('utf-8').splitlines()
    ref = {668: 'label{thm:mainSU}', 4577: 'unless otherwise stated', 5289: 'ex:ineq1} (i)', 5304: 'ex:ineq1} (iii)',
           5640: 'claimm:ineq1}', 5704: 'assumption that', 7006: 'label{note:prop:key2}', 7130: 'prop:Exc27,28} (ii)',
           7190: 'prop:Exc27,28} (i)', 7288: 'thm:mainSU}'}
    ck(len(lines) == 7571 and all(t in lines[n - 1] for n, t in ref.items()), 'line anchors')
    ck([i for i, t in enumerate(lines, 1) if r'\ref{claimm:ineq1}' in t] == [5640], 'unique corollary call')
    print('v2 TeX: exact digest, 7571 lines, 10 anchors; unique Cor 5.24 call at L5640.')


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', newline='\n')
    rec = receipt()
    ck(rec == GOLD, 'baseline receipt')
    nc = negative()
    print('char5_nagata_proof1 finite verifier | F5 sparse arithmetic; exact fractions and integer lattices')
    print('baseline checks=%s; data=%s; execution=%s' % rec)
    print('raw supports: 4+4; depressed: 2+3; 8 nonzero symbolic three-form identities')
    print('wild denominator 5: six exact equality cases; nested lattice indices [2,5,5,5]')
    print('graph: four signed symbolic minors; six normal forms, including tied independent top')
    print('mutants rejected: %d/%d; receipt=%s' % (len(nc), len(MUT), hashlib.sha256(repr(nc).encode('ascii')).hexdigest()))
    if len(sys.argv) == 2:
        anchors(sys.argv[1])
    else:
        ck(len(sys.argv) == 1, 'usage: verifier [pSU2025.TEX]')
    print('PASS finite checks. Universal claims use the written proof.')


if __name__ == '__main__':
    main()
