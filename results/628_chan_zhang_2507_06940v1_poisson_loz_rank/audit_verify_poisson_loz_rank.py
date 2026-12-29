"""Independent exact checks for the shared-t quadratic Poisson bracket. No network."""
import itertools
import json
import os
import subprocess
import sys
import tempfile


class Disagreement(Exception):
    pass


def ck(test, label):
    if not test:
        raise Disagreement(label)


def unit(n, i):
    return tuple(int(j == i) for j in range(n))


def shift(a, i, delta):
    return tuple(e + (delta if j == i else 0) for j, e in enumerate(a))


def term(e, c=1):
    return {tuple(e): c} if c else {}


def put(f, e, c, p):
    v = (f.get(e, 0) + c) % p  # M01
    if v:
        f[e] = v
    elif e in f:
        del f[e]


def add(f, g, p, s=1):
    out = f.copy()
    for e, c in g.items():
        put(out, e, s * c, p)  # M02
    return out


def mul(f, g, p):
    out = {}
    for a, b in itertools.product(f, g):
        e = tuple(i + j for i, j in zip(a, b))  # M03
        put(out, e, f[a] * g[b], p)  # M04
    return out


def deriv(f, i, p):
    out = {}
    for e, c in f.items():
        if e[i] % p:
            put(out, shift(e, i, -1), c * e[i], p)  # M05
    return out


def drift(f, p):
    out = {}
    for e, c in f.items():
        for i in range(1, len(e)):  # M06
            put(out, shift(e, i, 1), c * e[i], p)  # M07
    return out


def br(f, g, p):
    pos = mul(deriv(f, 0, p), drift(g, p), p)  # M08
    neg = mul(deriv(g, 0, p), drift(f, p), p)  # M09
    return add(pos, neg, p, -1)  # M10


def wedge(f, g, p):
    # Independent monomial expansion, valid also for negative Laurent exponents.
    out = {}
    for a, b in itertools.product(f, g):
        base = tuple(s + t for s, t in zip(a, b))
        for i in range(1, len(a)):
            c = a[0] * b[i] - b[0] * a[i]  # M11
            e = shift(shift(base, 0, -1), i, 1)  # M12
            put(out, e, c * f[a] * g[b], p)
    return out


def exactdiv(f, g, p):
    # Lexicographic leading-term division by one divisor; None = not divisible.
    lead = max(g)
    inv = pow(g[lead], -1, p)
    q = {}
    r = f.copy()
    while r:
        e = max(r)
        h = tuple(a - b for a, b in zip(e, lead))  # M13
        if min(h) < 0:
            return None
        v = (r[e] * inv) % p  # M14
        put(q, h, v, p)
        for d, c in g.items():
            target = tuple(a + b for a, b in zip(h, d))
            put(r, target, -v * c, p)
        ck(not r or max(r) < e, 'long division failed to lower the leading monomial')
    return q


def normal(f, gens, p):
    weights = []
    for z in gens:
        q = exactdiv(wedge(z, f, p), f, p)  # M15
        if q is None:
            return None
        weights.append(q)
    return weights


def predicted(f, n, p):
    h = {}
    for i in range(1, n):
        ci = max(e[i] for e in f) % p  # M16
        put(h, unit(n, i), ci, p)
    return [h] + [{} for i in range(n - 1)]


def reciprocal_checks(p, n):
    gens = [term(unit(n, i)) for i in range(n)]
    t = gens[0]
    one = term((0,) * n)
    us = [term(tuple(-j for j in unit(n, i))) for i in range(1, n)]  # M17
    for i, u in enumerate(us):
        ck(mul(gens[i + 1], u, p) == one, 'inverse coordinate')
        ck(br(t, u, p) == term((0,) * n, p - 1), 'left reciprocal bracket')
        ck(br(u, t, p) == one, 'right reciprocal bracket')
    for i in range(1, n - 1):
        v = add(us[i], us[0], p, -1)  # M18
        ck(add(v, us[0], p) == us[i], 'birational inverse')
        ck(not any(br(z, v, p) for z in gens), 'reciprocal difference central')
    for i, z in enumerate(gens):
        fp = term(tuple(p * j for j in unit(n, i)))  # M19
        ck(not any(br(y, fp, p) for y in gens), 'Frobenius constants')
        b = add(z, one, p)
        power = one
        for _ in range(p - 1):
            power = mul(power, b, p)
        ck(mul(power, b, p) == add(fp, one, p), 'central denominator clearing')


def normal_checks(p):
    n = 4
    gens = [term(unit(n, i)) for i in range(n)]
    t, x, y, z = gens
    one = term((0, 0, 0, 0))
    ck(br(t, y, p) == term((0, 0, 2, 0)), 'positive generator sign')
    ck(br(z, t, p) == term((0, 0, 0, 2), p - 1), 'negative generator sign')
    f = add(add(t, x, p), mul(y, t, p), p)
    g = add(add(x, y, p), mul(t, z, p), p)
    a = add(z, mul(x, t, p), p)
    for u, v in itertools.product([f, g, a] + gens, repeat=2):
        ck(br(u, v, p) == wedge(u, v, p), 'two bracket engines disagree')
        ck(not br(u, u, p), 'alternating, not only skew')
        ck(br(mul(u, a, p), v, p) == add(mul(u, br(a, v, p), p), mul(a, br(u, v, p), p), p), 'Leibniz')
    for u, v, w in itertools.product([t, x, y, z, f, g], repeat=3):
        j = br(u, br(v, w, p), p)
        j = add(j, br(v, br(w, u, p), p), p)
        ck(not add(j, br(w, br(u, v, p), p), p), 'Jacobi')
    tp = term((p, 0, 0, 0))
    mon = term((0, 1, 2, p))
    f = mul(mon, add(one, add(tp, term((0, p, 0, 0)), p), p), p)
    ck(normal(f, gens, p) == predicted(f, n, p), 'inhomogeneous t^p-normal leading degree')
    ck(not deriv(f, 0, p) and any(e[0] == p for e in f), 'nontrivial t^p slot')
    bad = add(mul(tp, x, p), y, p)
    ck(normal(bad, gens, p) is None, 't^p x+y is not normal')
    ck(normal(t, gens, p) is None, 't is not normal')
    a = term((0, p, p - 1, 0))  # M20
    b = term((0, p - 1, p, 0))  # M21
    c = add(a, b, p, -1)  # M22
    wa = [term((0, 0, 1, 0), p - 1), {}, {}, {}]
    wb = [term((0, 1, 0, 0), p - 1), {}, {}, {}]
    ck(normal(a, gens, p) == wa and normal(b, gens, p) == wb, 'normal cofactor witnesses')
    ck(c and normal(c, gens, p) == [{}, {}, {}, {}], 'central third weight relation')
    ck(add(c, b, p) == a and wa != wb, 'non-direct relation')
    vals = set()
    for i, j, k in itertools.product(range(p), repeat=3):
        e = term((0, i, j, k))
        w = normal(e, gens, p)
        ck(w == predicted(e, 4, p), 'realized monomial weight')
        vals.add(tuple(sorted(w[0].items())))
    ck(len(vals) == p ** 3, 'number of distinct realized weights')


def sparse_rank(cols, p):
    # Column elimination. Coefficients here lie in the prime field of the generic base.
    pivots = {}
    for col in cols:
        r = col.copy()
        while r:
            i = min(r)
            c = r[i]
            if i not in pivots:
                d = pow(c, -1, p)  # M23
                pivots[i] = {j: (a * d) % p for j, a in r.items()}
                ck(pivots[i][i] == 1, 'unit pivot')
                break
            for j, a in pivots[i].items():
                put(r, j, -c * a, p)  # M24
            ck(not r or min(r) > i, 'pivot elimination')
    return len(pivots)


def field_matrix(p, m):
    # Over K0=k(t^p,u_1^p,...,u_m^p), basis t^b prod u_i^a_i (all exponents < p).
    # Central iff d_t=0 and sum_i d_ui=0. Stack those two operators on this basis.
    n = m + 1
    cols = []
    linear = {}
    for e in itertools.product(range(p), repeat=n):
        c = {}
        if e[0]:
            put(c, (0, shift(e, 0, -1)), e[0], p)  # M25
        for i in range(1, n):  # M26
            if e[i]:
                put(c, (1, shift(e, i, -1)), -e[i], p)  # M27
        cols.append(c)
        if sum(e) == 1:
            linear[e.index(1)] = c
    for i in range(1, n):
        ck(linear[i] == {(1, (0,) * n): p - 1}, 'all reciprocal coordinate slopes')
    rank = sparse_rank(cols, p)
    constants = len(cols) - rank  # M28
    ck(constants == p ** (m - 1), 'joint central nullity')
    ck(len(cols) == constants * p * p, 'tower-law central rank')
    return [p, m, len(cols), rank, constants]


def quotient_mul(a, b, p):
    # Two coordinates over L(U,T), where U=u^p and T=t^p are symbolic, not zero.
    i, j = a
    k, h = b
    return ((i + k) % p, (j + h) % p, (i + k) // p, (j + h) // p)  # M29


def center_basis(p):
    basis = list(itertools.product(range(p), repeat=2))
    cols = []
    for i, j in basis:
        c = {}
        if i:
            put(c, (0, i - 1, j), -i, p)  # M30
        if j:
            put(c, (1, i, j - 1), j, p)  # M31
        cols.append(c)
        for a, b in basis:
            h, s, u, t = quotient_mul((i, j), (a, b), p)
            ck((h + p * u, s + p * t) == (i + a, j + b), 'symbolic central carry')
            ck(0 <= h < p and 0 <= s < p, 'residue basis bounds')
    ck(sparse_rank(cols, p) == p * p - 1, 'canonical common kernel')
    return p * p


def explore(p):
    # Every nonzero coefficient vector of total degree <=2 in three variables.
    # Do not filter by d_t or by predicted cofactor; direct divisibility first.
    n = 3
    gens = [term(unit(n, i)) for i in range(n)]
    mon = [e for e in itertools.product(range(3), repeat=n) if sum(e) <= 2]
    total = good = 0
    totals = {}
    for coeff in itertools.product(range(p), repeat=len(mon)):
        f = {e: z for e, z in zip(mon, coeff) if z}
        if not f:
            continue
        total += 1
        w = normal(f, gens, p)
        if w is not None:
            ck(w == predicted(f, n, p), 'extra normal cofactor in complete search')
            key = tuple(w[0].get(unit(n, j), 0) for j in (1, 2))
            totals[key] = totals.get(key, 0) + 1
            good += 1
    ck(total == p ** 10 - 1, 'finite-degree census size')
    # Independent list: span of 1,t^2,x^2,y^2 is central at p=2;
    # the p=3 weight (1,1) has representatives x-y and xy.
    expect = {(i, j): (3 if p == 2 else 2) for i, j in itertools.product(range(p), repeat=2)}
    if p == 2:
        expect[0, 0] = 15
    else:
        expect[1, 1] = 8
    ck(totals == expect and good == 24, 'independent complete cofactor histogram')
    return [p, total, good, sorted([list(k) + [v] for k, v in totals.items()])]


def run():
    for p in (2, 3, 5):
        normal_checks(p)
        reciprocal_checks(p, 4)
    dims = [center_basis(p) for p in (2, 3, 5, 7)]
    matrices = [field_matrix(p, m) for p, m in [(2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (5, 2), (7, 2)]]
    census = [explore(p) for p in (2, 3)]
    print(json.dumps(dict(census=census, canonical=dims, generic_matrices=matrices), sort_keys=True))


# A marker selects exactly one physical implementation line, never an expected result.
EDITS = [
    ('+ c) %', '- c) %'),
    ('s * c', 's + c'),
    ('i + j', 'i - j'),
    ('f[a] * g[b]', 'f[a] + g[b]'),
    ('i, -1', 'i, 1'),
    ('range(1, len(e))', 'range(2, len(e))'),
    ('c * e[i]', 'c * (e[i] + 1)'),
    ('deriv(f, 0', 'deriv(f, 1'),
    ('drift(f, p)', 'drift(g, p)'),
    ('p, -1', 'p, 1'),
    ('- b[0]', '+ b[0]'),
    ('i, 1', 'i, 0'),
    ('a - b', 'b - a'),
    ('r[e] * inv', 'r[e] + inv'),
    ('wedge(z, f', 'wedge(f, z'),
    ('max(e[i]', 'min(e[i]'),
    ('-j for', 'j for'),
    ('p, -1', 'p, 1'),
    ('p * j', '(p + 1) * j'),
    ('p, p - 1', 'p, p + 1'),
    ('p - 1, p', 'p + 1, p'),
    ('p, -1', 'p, 1'),
    ('pow(c, -1, p)', 'c'),
    ('-c * a', 'c * a'),
    ('e[0], p', '0, p'),
    ('range(1, n)', 'range(1, 2)'),
    ('-e[i], p', '1, p'),
    ('- rank', '+ rank'),
    ('(j + h) // p', '(i + k) // p'),
    ('(0, i - 1, j)', '(0, 0, j)'),
    ('(1, i, j - 1)', '(1, i, 0)'),
]


def mode():
    return (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def mutate():
    with open(__file__, 'rb') as inp:
        lines = inp.read().decode('ascii').splitlines(keepends=True)
    hashes = __import__('hashlib')
    results = []
    flag = mode()
    flags = (['-B'] if flag[0] else []) + (['-S'] if flag[1] else []) + ['-O'] * flag[2]
    with tempfile.TemporaryDirectory() as td:
        for ix, (old, new) in enumerate(EDITS, 1):
            marker = '# M%02d' % ix
            ids = [k for k, v in enumerate(lines) if v.rstrip().endswith(marker)]
            ck(len(ids) == 1, 'missing unique mutation marker')
            k = ids[0]
            ck(lines[k].count(old) == 1, 'ambiguous mutation: ' + marker)
            altered = list(lines)
            altered[k] = lines[k].replace(old, new)
            source = ''.join(altered)
            compile(source, 'mutant', 'exec')
            dest = os.path.join(td, 'mutant_%02d.py' % ix)
            with open(dest, 'wb') as out:
                out.write(source.encode('ascii'))
            args = [sys.executable] + flags + [dest, '--child'] + [str(int(s)) for s in flag]
            r = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
            ck(r.returncode == 7 and r.stdout.startswith(b'MATH-FAIL ') and not r.stderr,
               'not a mathematical kill: %s %r %r' % (marker, r.stdout, r.stderr))
            results.append([ix, k + 1, hashes.sha256(source.encode('ascii')).hexdigest(),
                            r.stdout.decode('ascii').strip()])
    print(json.dumps(dict(kills=len(results), mutants=results), sort_keys=True))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    if sys.argv[1:2] == ['--child']:
        if tuple(map(int, sys.argv[2:])) != mode():
            print('wrong inherited child flags', file=sys.stderr)
            return 8
        try:
            run()
        except Disagreement as e:
            print('MATH-FAIL ' + str(e))
            return 7
    elif sys.argv[1:] == ['--mutate']:
        mutate()
    elif not sys.argv[1:]:
        run()
    else:
        raise SystemExit('usage: python FILE [--mutate]')
    return 0


if __name__ == '__main__':
    sys.exit(main())
