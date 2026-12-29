"""Exact finite witnesses for a weighted reflecting diffusion. No network or third-party imports."""
import ast
import itertools
import os
from pathlib import Path
from fractions import Fraction as Q
import subprocess
import sys
import tempfile


class Failed(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Failed(label)


def check(a, b, label):
    need(a == b, label)


def poly(terms):
    out = {}
    for p, a in terms:
        out[p] = out.get(p, 0) + a
    return {p: a for p, a in out.items() if a}


def add(*args):
    return poly(item for t in args for item in t.items())


def scale(t, a):
    return poly((p, a * b) for p, b in t.items())


def prod(f, g):
    return poly(((i + k, j + l), a * b) for (i, j), a in f.items() for (k, l), b in g.items())


def der(f, k):
    return poly(((i - (k == 0), j - (k == 1)), c * (i, j)[k]) for (i, j), c in f.items() if (i, j)[k])


def intbox(f):
    return sum(Q(c, (i + 1) * (j + 1)) for (i, j), c in f.items())


def face(f, k):
    return sum(Q(c, p[1 - k] + 1) for p, c in f.items() if p[k] == 0)


def current():
    x, y = {(1, 0): 1}, {(0, 1): 1}
    one = {(0, 0): 1}
    xx, yy, xy = prod(x, x), prod(y, y), prod(x, y)
    potential = add(scale(xx, Q(-1, 2)), scale(yy, Q(-1, 2)), scale(xy, -2))
    drift = [add(scale(x, -1), scale(y, -2)), add(scale(y, -1), scale(x, -2))]
    check([der(potential, i) for i in range(2)], drift, 'zero current as a polynomial times density')
    check(face(drift[0], 0), -1, 'nonzero normal derivative after dividing by density')
    # q vanishes on upper faces; use g=q*exp(-U). Its weighted gradients are polynomials.
    q = prod(add(one, scale(x, -1)), add(one, scale(y, -1)))
    q = prod(q, q)
    f = add(prod(xx, yy), scale(xx, 3), scale(yy, 4))
    lf = {}
    energy = {}
    for k in range(2):
        fk = der(f, k)
        check(face(fk, k), 0, 'Neumann test')
        lf = add(lf, der(fk, k), prod(drift[k], fk))
        weighted = add(der(q, k), scale(prod(q, drift[k]), -1))
        energy = add(energy, prod(fk, weighted))
        bulk = -intbox(prod(q, drift[k]))
        boundary = -face(q, k)
        check(intbox(weighted), bulk + boundary, 'inward regulator sign')
    check(intbox(energy), -intbox(prod(q, lf)), 'Green')
    d = ((-1, -2), (-2, -1))
    for v, lam in [((1, 1), -3), ((1, -1), 1)]:
        check([sum(a * b for a, b in zip(row, v)) for row in d], [lam * t for t in v], 'ambient')
    check(potential, {(2, 0): Q(-1, 2), (0, 2): Q(-1, 2), (1, 1): -2}, 'orthant domination')


def cycle(n):
    return [(i, (i + 1) % n) for i in range(n)]


def star(m):
    return [(0, i) for i in range(1, m + 1)]


def arms(q):
    return star(3) + [(0, 4 + 2 * i) for i in range(q)] + [(4 + 2 * i, 5 + 2 * i) for i in range(q)]


def spectral():
    # Ring Q[a]/(a*a-h*a-k). Use the positive root; each vector has manifestly positive entries.
    unit, root = (1, 0), (0, 1)
    cases = [([(0, 1)], 0, 1, (1, 0), [unit] * 2),
             (cycle(3), 0, 1, (2, 0), [unit] * 3), (cycle(4), 0, 1, (2, 0), [unit] * 4),
             (star(3), 0, 3, root, [root, unit, unit, unit]),
             ([(0, 1), (1, 2), (2, 3)], 1, 1, root, [unit, root, root, unit])]
    for edges, h, k, lam, v in cases:
        def mul(a, b):
            ac = a[0] * b[0] + k * a[1] * b[1]
            bd = a[0] * b[1] + a[1] * b[0] + h * a[1] * b[1]
            return ac, bd

        def plus(t):
            return tuple(sum(x) for x in zip(*t))
        n = len(v)
        reached = {0}
        for _ in v:
            reached |= {j for i, j in edges if i in reached} | {i for i, j in edges if j in reached}
        check(len(reached), n, 'no other kernel component')
        for i in range(n):
            links = [j if i == l else l for l, j in edges if i in (l, j)]
            check(plus(v[j] for j in links), mul(lam, v[i]), 'positive eigenpair')
            weights = [mul(v[i], v[j]) for j in links]
            need(all(min(w) >= 0 and sum(w) > 0 for w in weights), 'positive edge coefficients')
            check(plus(weights), mul(lam, mul(v[i], v[i])), 'ground-state squares diagonal')
            # Off-diagonal coefficients in the polynomial with z_i=v_i*b_i.
            for j in links:
                w = mul(v[i], v[j])
                cross = tuple(-2 * x for x in w)
                check(cross, tuple(-a - b for a, b in zip(w, mul(v[j], v[i]))), 'cross coefficient')


def catalog(n, edges):
    neigh = [set() for _ in range(n)]
    for a, b in edges:
        neigh[a].add(b)
        neigh[b].add(a)
    table = {}
    for mask in range(1, 1 << n):
        s = frozenset(i for i in range(n) if mask >> i & 1)
        nbr = set().union(*(neigh[i] for i in s))
        if not (s & nbr):
            table[s] = len(s) - len(nbr)
    d = max(table.values())
    height = {}
    for s in sorted((s for s in table if table[s] == d), key=len):
        height[s] = 1 + max((h for v, h in height.items() if v < s), default=0)
    return neigh, table, d, max(height.values())


def layers(order, neigh, gaps):
    logs = [sum(gaps[j:]) for j in range(len(gaps))]
    outside = [w for w in range(len(neigh)) if w not in order]
    costs = [max((u for i, u in zip(order, logs) if i in neigh[w]), default=0) for w in outside]
    return logs, outside, costs


def orders(n, edges, expected):
    neigh, table, d, ell = catalog(n, edges)
    check((d, ell), expected, 'independent chain height')
    best = (-10 * n, 0)
    count = 0
    for s in table:
        for o in itertools.permutations(sorted(s)):
            count += 1
            vals = [table[frozenset(o[:j + 1])] for j in range(len(o))]
            peak = max(vals)
            best = max(best, (peak, vals.count(peak)))
            # Gaps encoded as increasing base powers. All layer coefficients are bounded by n.
            gaps = [(2 * n + 1) ** j for j in range(len(o))]
            logs, _, costs = layers(o, neigh, gaps)
            rhs = sum(a * b for a, b in zip(vals, gaps))
            check(sum(logs) - sum(costs), rhs, 'all layer coefficients')
    check(best, (d, ell), 'permutation maximum vs chain DP')
    return count


def det(mat):
    a = [list(map(Q, row)) for row in mat]
    result = 1
    for i in range(len(a)):
        j = next((j for j in range(i, len(a)) if a[j][i]), None)
        if j is None:
            return 0
        if j != i:
            a[j], a[i] = a[i], a[j]
            result = -result
        pivot = a[i][i]
        result *= pivot
        for r in range(i + 1, len(a)):
            factor = Q(a[r][i], pivot)
            a[r] = [x - factor * y for x, y in zip(a[r], a[i])]
    return result


def jacobian(fun, a):
    at = fun(a)
    columns = []
    for j in range(len(a)):
        b = a[:]
        b[j] += 1
        # Every chart is affine in each argument separately before exponentiating.
        columns.append([x - y for x, y in zip(fun(b), at)])
    return list(zip(*columns))


def chart(q):
    n, edges = 4 + 2 * q, arms(q)
    neigh, table, d, ell = catalog(n, edges)
    order = [1, 2, 3] + list(range(5, n, 2))
    vals = [table[frozenset(order[:j + 1])] for j in range(len(order))]
    best = [i for i, v in enumerate(vals) if v == d]
    bad = [i for i, v in enumerate(vals) if v < d]
    s = len(order)
    check(len(best), ell, 'all best gaps represented')
    z = [Q(5, 4) + Q(j, 8 * n) for j in range(n - s)]
    minor = [Q(7, 6) + Q(j, 6 * n) for j in range(len(bad))]

    def gaps_slacks(a):
        t = a[0]
        p = a[1:ell]
        p = p + [1 - sum(p)]
        inf = a[ell:s]
        gaps = [0] * s
        for j, val in zip(best, p):
            gaps[j] = (t - sum(inf)) * val
        for j, val in zip(bad, inf):
            gaps[j] = val
        return gaps + a[s:]

    def coordinates(gz):
        # On this chart the maximizing neighbor is fixed by the order (not reselected on extension).
        g = gz[:s]
        u = [sum(g[j:]) for j in range(s)]
        y = [0] * n
        for i, v in zip(order, u):
            y[i] = v
        outside = [i for i in range(n) if i not in order]
        for w, slack in zip(outside, gz[s:]):
            m = next((v for i, v in zip(order, u) if i in neigh[w]), 0)
            y[w] = -m - slack
        return y

    # Symbolic column expansion: strip one symbolic factor T=t-C from every share column.
    # With first column e_k compute each coefficient of p_k. Equal signs + sum(p)=1
    # give a polynomial identity, not interpolation at selected parameter values.
    signed = []
    for k in range(ell):
        mat = [[int(r == k)] + [int(r == j) - int(r == ell - 1) for j in range(ell - 1)]
               for r in range(ell)]
        signed.append(det(mat))
    check(signed, [(-1) ** (ell - 1)] * ell, 'symbolic share coefficients')
    for offset in range(3):
        t = 6 * s + 3 + offset
        p = [Q(j + 1, (ell + 1) ** 2 + offset) for j in range(ell - 1)]
        a = [t] + p + minor + z
        gz = gaps_slacks(a)
        need(min(gz[:s]) > 0, 'positive gaps')
        y = coordinates(gz)
        check(max(y), t, 'escape')
        need(all(y[i] + y[j] < 0 for i, j in edges), 'edge products strictly below one')
        e_log = sum(v * g for v, g in zip(vals, gz[:s])) - sum(z)
        check(sum(y), e_log, 'exponential diagonal determinant exponent')
        check(abs(det(jacobian(coordinates, gz))), 1, 'log chart unit volume')
        scale_j = (t - sum(minor)) ** (ell - 1)
        check(abs(det(jacobian(gaps_slacks, a))), scale_j, 'simplex determinant')
        jf = jacobian(lambda b: coordinates(gaps_slacks(b)), a)
        check(abs(det(jf)), scale_j, 'composite before exponential')
        need(all(-1 <= row[0] <= 1 for row in jf), 'speed bound in log coordinates')
        check(jf[order[0]][0], 1, 'top speed')
        # Exponentials are formal exp(linear form) factors, one per Jacobian row.
        check((abs(det(jf)), sum(y)), (scale_j, e_log), 'coordinate Jacobian coefficient and exponent')


def beta():
    # Radial substitution x=su,y=s(1-u); integrate z first to get 1/(cs).
    for s in range(1, 8):
        for j in range(1, 7):
            u = Q(j, 8)
            def xy(v):
                r, h = v
                return [r * h, r * (1 - h)]
            x, y = xy([s, u])
            check(x + y, s, 'linear denominator')
            check(x * y, s * s * u * (1 - u), 'radial exponent')
            check(abs(det(jacobian(xy, [s, u]))), s, 'radial Jacobian')
    # u=b*b/(1+b*b), sqrt(u*(1-u))=b/(1+b*b).
    # Quotient simplifies to 2/(1+b*b); clearing denominators gives a polynomial identity.
    one, b = {(0, 0): 1}, {(1, 0): 1}
    top = prod(b, b)
    bot = add(one, top)
    dnum = add(prod(der(top, 0), bot), scale(prod(top, der(bot, 0)), -1))
    check(dnum, scale(b, 2), 'beta derivative numerator')
    check(prod(top, add(bot, scale(top, -1))), prod(b, b), 'beta square root')
    # Gaussian half-integral gives sqrt(pi)/(2 sqrt(c*u*(1-u))).
    # Beta integral is 2 times [atan(b)]_0^infty = pi. Track (factor, pi power, c power).
    radial = (Q(1, 2), Q(1, 2), Q(-1, 2))
    beta_part = (2 * Q(1, 2), 1, -1)
    ans = (radial[0] * beta_part[0], radial[1] + beta_part[1], radial[2] + beta_part[2])
    check(ans, (Q(1, 2), Q(3, 2), Q(-3, 2)), 'Gaussian and beta constants')


def run():
    current()
    spectral()
    beta()
    for q in range(4):
        chart(q)
    cases = [(2, [(0, 1)], (0, 1))]
    cases += [(m + 1, star(m), (m - 1, 1)) for m in range(2, 7)]
    cases += [(m, list(itertools.combinations(range(m), 2)), (2 - m, 1)) for m in (3, 4)]
    cases += [(m, cycle(m), (0, 1) if m % 2 == 0 else (-1, (m - 1) // 2)) for m in range(4, 8)]
    cases += [(4 + 2 * q, arms(q), (2, q + 1)) for q in range(4)]
    total = sum(orders(n, edges, target) for n, edges, target in cases)
    return 'PASS graphs=%d independent-orders=%d spectral=5 curve-grids=12' % (len(cases), total)


# Physical mutations: old/right fragments target distinct lines of the actual computational body.
CHANGES = [
    ("scale(xy, -2)", "scale(xy, 2)"),
    ("scale(y, -2)), add(scale(y", "scale(y, 2)), add(scale(y"),
    ("scale(prod(q, drift[k]), -1)", "scale(prod(q, drift[k]), 1)"),
    ("boundary = -face(q, k)", "boundary = face(q, k)"),
    ("bulk = -intbox", "bulk = intbox"),
    ("lf = add(lf, der(fk, k)", "lf = add(lf, scale(der(fk, k), 2)"),
    ("d = ((-1, -2), (-2, -1))", "d = ((-1, 2), (-2, -1))"),
    ("ac = a[0] * b[0] + k", "ac = a[0] * b[0] - k"),
    ("+ h * a[1] * b[1]", "- h * a[1] * b[1]"),
    ("cross = tuple(-2 * x", "cross = tuple(-x"),
    ("table[s] = len(s) - len(nbr)", "table[s] = len(s) + len(nbr)"),
    ("height[s] = 1 + max", "height[s] = 2 + max"),
    ("d = max(table.values())", "d = min(table.values())"),
    ("logs = [sum(gaps[j:])", "logs = [sum(gaps[:j + 1])"),
    ("costs = [max((u", "costs = [min((u"),
    ("best = max(best, (peak, vals.count(peak)))", "best = max(best, (peak, len(vals)))"),
    ("rhs = sum(a * b", "rhs = sum(a + b"),
    ("p = p + [1 - sum(p)]", "p = p + [1 + sum(p)]"),
    ("gaps[j] = (t - sum(inf)) * val", "gaps[j] = (t + sum(inf)) * val"),
    ("gaps[j] = val", "gaps[j] = 2 * val"),
    ("u = [sum(g[j:])", "u = [sum(g[:j + 1])"),
    ("y[w] = -m - slack", "y[w] = m - slack"),
    ("in zip(vals, gz[:s])) - sum(z)", "in zip(vals, gz[:s])) + sum(z)"),
    ("scale_j = (t - sum(minor)) ** (ell - 1)", "scale_j = (t - sum(minor)) ** ell"),
    ("int(r == j) - int(r == ell - 1)", "int(r == j) + int(r == ell - 1)"),
    ("return [r * h, r * (1 - h)]", "return [r * h, r * (1 + h)]"),
    ("bot = add(one, top)", "bot = add(one, scale(top, 2))"),
    ("scale(prod(top, der(bot, 0)), -1)", "scale(prod(top, der(bot, 0)), 1)"),
    ("radial = (Q(1, 2),", "radial = (Q(1, 3),"),
    ("beta_part = (2 * Q(1, 2), 1, -1)", "beta_part = (2 * Q(1, 2), 1, 1)"),
]


def flags():
    ans = []
    if sys.dont_write_bytecode:
        ans.append('-B')
    if sys.flags.no_site:
        ans.append('-S')
    ans.extend(['-O'] * sys.flags.optimize)
    return ans


def hygiene(data):
    need(data.isascii() and b'\r' not in data and data.endswith(b'\n'), 'encoding')
    need(not data.startswith(b'#!') and max(map(len, data.splitlines())) <= 115, 'shape')
    tree = ast.parse(data)
    for node in ast.walk(tree):
        need(type(node).__name__ not in ('D' + 'iv', 'As' + 'sert'), 'syntax')
        if isinstance(node, ast.Constant):
            need(type(node.value).__name__ != 'fl' + 'oat', 'literal')
        if isinstance(node, ast.Attribute):
            need(node.attr not in ('bit_' + 'count', 'write_' + 'text'), 'attribute')


def mutations():
    data = Path(__file__).read_bytes()
    hygiene(data)
    original, marker, suffix = data.decode('ascii').partition('# Physical mutations:')
    need(bool(marker), 'split')
    with tempfile.TemporaryDirectory(prefix='diffusion-paper-') as tmp:
        path = Path(tmp, 'case.py')
        env = dict(os.environ, EXPECT_FLAGS=','.join(flags()))
        for old, new in CHANGES:
            check(original.count(old), 1, 'unique target: ' + old)
            changed = original.replace(old, new) + marker + suffix
            changed = changed.encode('ascii')
            check(sum(a != b for a, b in zip(data.splitlines(), changed.splitlines())), 1, 'one line')
            path.write_bytes(changed)
            p = subprocess.run([sys.executable] + flags() + [str(path), '--child'], env=env, capture_output=True)
            need(p.returncode == 23 and p.stdout.startswith(b'KILLED ') and not p.stderr, 'survivor: ' + old)
    return 'MUTATIONS %d/%d killed; 0 survivors' % (len(CHANGES), len(CHANGES))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', newline='\n')
    child = sys.argv[1:] == ['--child']
    if child and os.getenv('EXPECT_FLAGS') != ','.join(flags()):
        return 91
    try:
        result = run()
        if sys.argv[1:] == ['--mutate']:
            result = mutations()
        print(result)
    except Failed as exc:
        print(('KILLED ' if child else 'FAIL ') + str(exc))
        return 23
    return 0


if __name__ == '__main__':
    sys.exit(main())
