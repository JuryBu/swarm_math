"""Exact matrix-jet certificates. Run without arguments, with or without -O."""
import ast
import hashlib
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


class Failure(Exception):
    pass


def need(value, label):
    if not value:
        raise Failure(label)


def scale(n, a):
    return {k: n * x for k, x in a.items() if n * x}


def add(a, b):
    c = dict(a)
    for k, x in b.items():
        c[k] = c.get(k, 0) + x
        if not c[k]:
            del c[k]
    return c


def plus(*args):
    out = {}
    for a in args:
        out = add(out, a)
    return out


def mul(a, b):
    c = {}
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            if j == k:
                c[i, l] = c.get((i, l), 0) + x * y
    return {k: v for k, v in c.items() if v}


def unit(i, j):
    return {(i, j): 1}


def trace(a):
    return sum(a.get((i, i), 0) for i in range(4))


def det(a):
    total = 0
    for p in itertools.permutations(range(4)):
        inv = sum(p[i] > p[j] for i in range(4) for j in range(i + 1, 4))
        total += (-1) ** inv * math.prod(a.get((i, p[i]), 0) for i in range(4))
    return total


I = {(i, i): 1 for i in range(4)}
OFF = [(i, j) for i in range(4) for j in range(4) if i != j]
S = [add(unit(i, i), scale(-1, unit(i + 1, i + 1))) for i in range(3)] + [unit(*k) for k in OFF]


def coords(a):
    need(trace(a) == 0, "trace")
    return [sum(a.get((i, i), 0) for i in range(j + 1)) for j in range(3)] + [a.get(k, 0) for k in OFF]


def matrix(v):
    return plus(*(scale(x, a) for x, a in zip(v, S) if x))


def cochain(v):
    return [matrix(v[n:n + 15]) for n in range(0, len(v), 15)]


def flatten(c):
    return [x for a in c for x in coords(a)]


def tr(a):
    return [list(v) for v in zip(*a)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b) if x and y)


def rref(rows, n):
    a = [list(r) for r in rows]
    piv = []
    for j in range(n):
        i = len(piv)
        k = next((k for k in range(i, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[i], a[k] = a[k], a[i]
        inv = F(1, a[i][j])
        a[i] = [x * inv if x else 0 for x in a[i]]
        for k, row in enumerate(a):
            if k != i and row[j]:
                c = row[j]
                a[k] = [x - c * y if y else x for x, y in zip(row, a[i])]
        piv.append(j)
    return a, piv


def kernel(a, n):
    rr, pp = rref(a, n)
    return [[1 if j == f else -rr[pp.index(j)][f] if j in pp else 0 for j in range(n)]
            for f in range(n) if f not in pp]


def solve(a, b):
    n = len(a[0])
    rr, pp = rref([row + [y] for row, y in zip(a, b)], n)
    need(not any(row[-1] for row in rr[len(pp):]), "linear.lift")
    return [rr[pp.index(i)][-1] if i in pp else 0 for i in range(n)]


def rank(a, n):
    return len(rref(a, n)[1])


def word_inv(word):
    return [-k for k in reversed(word)]


def schubert(p, q):
    w = [(1 + (j + 1) % 2) * (-1) ** ((j * q) // p) for j in range(1, p)]
    return w + [1] + word_inv(w) + [-2]


def reduce_word(w):
    out = []
    for k in w:
        if out and out[-1] == -k:
            out.pop()
        else:
            out.append(k)
    return out


def braid():
    x = [[1], [2], [3]]
    for _ in range(3):
        a, b, c = x
        x = [reduce_word(a + b + word_inv(a)), c, reduce_word(word_inv(c) + a + c)]
    return [reduce_word(x[i] + [-i - 1]) for i in (0, 1)]


def pretzel():
    # Join right top of box j to left top of j+1 by a cup; do the same at the bottom.
    # Consecutive local endpoints have opposite disk meridians on a cap.
    top = [[-1], [2], [3]]
    bottom = []
    for j, turns in enumerate((3, -3, 2)):
        a, b = word_inv(top[j - 1]), top[j]
        for _ in range(abs(turns)):
            if turns > 0:
                a, b = reduce_word(a + b + word_inv(a)), a
            else:
                a, b = b, reduce_word(word_inv(b) + a + b)
        bottom.append((a, b))
    # Third cap relation follows since the product of all three box products is 1.
    return [reduce_word(bottom[j][1] + bottom[j + 1][0]) for j in range(2)]


def jetmul(a, b, d):
    return [plus(*(mul(a[j], b[k - j]) for j in range(k + 1))) for k in range(d + 1)]


def ex(u, w, s, d):
    a = scale(s, u)
    b = scale(s, w)
    jet = [I, a]
    if d >= 2:
        aa = mul(a, a)
        jet.append(add(b, scale(F(1, 2), aa)))
    if d >= 3:
        cross = add(mul(a, b), mul(b, a))
        jet.append(add(scale(F(1, 2), cross), scale(F(1, 6), mul(aa, a))))
    return jet


def scaled30(u, w5, s):
    a = scale(s, u)
    b = scale(s, w5)
    aa = mul(a, a)
    return [I, scale(30, a), add(scale(180, b), scale(450, aa)),
            add(scale(2700, add(mul(a, b), mul(b, a))), scale(4500, mul(aa, a)))]


def rel(base, words, u, w, d, integral=False):
    m, mi = base
    tt = {}
    for i, (a, b) in enumerate(zip(u, w), 1):
        for s in (1, -1):
            e = scaled30(a, b, s) if integral else ex(a, b, s, d)
            tt[s * i] = [mul(v, m) if s > 0 else mul(mi, v) for v in e]
    result = []
    for word in words:
        t = [I] + [{} for _ in range(d)]
        for k in word:
            t = jetmul(t, tt[k], d)
        need(t[0] == I, "rel.base")
        result.append(t)
    return result


def components(t, d):
    return flatten([q[d] for q in t])


def column(n, j):
    return [int(i == j) for i in range(n)]


def vadd(a, b):
    return [x + y for x, y in zip(a, b)]


def polar(q, u, v):
    return [t - x - y for t, x, y in zip(q(vadd(u, v)), q(u), q(v))]


def jordan(a, b, c, d):
    return plus(scale(a, unit(0, 0)), scale(b, unit(0, 1)), scale(c, unit(1, 0)), scale(d, unit(1, 1)),
                unit(2, 2), unit(2, 3), unit(3, 3))


def base_pair(pars):
    a, b, c, d = pars
    return jordan(a, b, c, d), add(jordan(d, -b, -c, a), scale(-2, unit(2, 3)))


def compute(case):
    if case == 1:
        base = base_pair((0, -1, 1, 3))
        words, g = [schubert(5, 3)], 2
    elif case == 2:
        base = base_pair((2, 0, 0, F(1, 2)))
        words, g = [schubert(9, 7)], 2
    elif case == 3:
        base, words, g = base_pair((0, -1, 1, 1)), pretzel(), 3
    else:
        base, words, g = (I, I), braid(), 3
    m, mi = base
    need(mul(m, mi) == I and det(m) == 1, "base.inv")
    n = g * 15
    zero = [{} for _ in range(g)]
    d0c = [flatten([add(x, scale(-1, mul(mul(m, x), mi)))] * g) for x in S]
    d0 = tr(d0c)
    def get(v, d, w=None):
        return components(rel(base, words, cochain(v), zero if w is None else cochain(w), d), d)
    d1c = [get(column(n, j), 1) for j in range(n)]
    d1 = tr(d1c)
    need(all(not dot(row, col) for row in d1 for col in d0c), "chain")
    z = kernel(d1, n)
    dual = kernel(d1c, len(d1))
    h0 = kernel(d0, 15)
    bb = [d0c[i] for i in rref(d0, 15)[1]]
    dims = (len(h0), len(bb), len(z), len(z) - len(bb), len(dual))
    want = (3, 12, 19, 7, 4) if case < 3 else (3, 12, 23, 11, 8) if case == 3 else (15, 0, 45, 45, 30)
    need(dims == want, "dimensions")
    gram = [[trace(mul(matrix(x), matrix(y))) for y in h0] for x in h0]
    need(len(kernel(gram, len(h0))) == (1 if case < 4 else 0), "radical")
    if case == 1:
        h = [plus(S[0], scale(2, S[1]), S[2]), plus(scale(F(-3, 2), S[0]), scale(-1, S[3]), S[6]), S[11]]
        need(all(mul(x, m) == mul(m, x) for x in h), "centralizer")
        need([[trace(mul(x, y)) for y in h] for x in h] == [[4, 0, 0], [0, F(5, 2), 0], [0, 0, 0]], "gram")
    if case == 3:
        ix = [j for j in range(n) if j % 15 in (4, 5, 7, 8, 9, 10, 12, 13)]
        zz = kernel([[row[j] for j in ix] for row in d1], len(ix))
        sl = []
        for y in zz:
            a = [y[ix.index(j)] if j in ix else 0 for j in range(n)]
            if rank(bb + sl + [a], n) > len(bb) + len(sl):
                sl.append(a)
        tang = cochain(vadd(sl[4], sl[6]))
    elif case < 4:
        tang = [add(S[1], S[5]), S[1]]
        if case == 2:
            tang[0] = add(tang[0], S[8])
    else:
        tang = [S[3], S[7], S[11]]
    u = flatten(tang)
    need(not any(get(u, 1)) and rank(bb + [u], n) == len(bb) + 1, "nonboundary")
    qcache = {}
    def q(v):
        key = tuple(v)
        if key not in qcache:
            qcache[key] = get(v, 2)
        return qcache[key]
    qu = q(u)
    w = solve(d1, [-x for x in qu])
    residue = get(u, 3, w)
    inds = [polar(q, u, zz) for zz in z]
    obs = kernel(d1c + inds, len(d1))
    vals = [dot(v, residue) for v in obs]
    need(any(vals), "massey")
    if case == 1:
        psi = vadd([2 * x for x in column(15, 4)], [3 * x for x in column(15, 7)])
        need(all(not dot(psi, v) for v in d1c + inds), "dual.ind")
        need(not any(row for row in d0[1]) and u[1] == 1, "phi")
        need(dot(psi, residue) == -6 and qu == [-x for x in column(15, 8)], "primary")
        w5 = [scale(5, a) for a in cochain(w)]
        need(w5 == [add(scale(-2, S[4]), scale(3, S[7])), {}], "lift")
        w5 = [{key: int(x) for key, x in a.items()} for a in w5]
        j = rel(base, words, tang, w5, 3, True)
        need(all(not j[0][i] for i in (1, 2)) and dot(psi, components(j, 3)) == -162000, "integer")
        need(all(type(k) is int for mat in j[0] for k in mat.values()), "integral")
        need(j[0][3] == plus(scale(16200, S[4]), scale(-16200, S[5]), scale(-64800, S[7]),
                             scale(72900, S[8])), "integer.matrix")
        need(all(dot(v, t) == 0 for b in bb for a in z for t in [polar(q, a, b)] for v in dual), "gauge")
    if case == 2:
        need([dot(t, residue) for t in dual] == [0, 6, 0, 0], "stevedore.cubic")
    if case == 3:
        p = vadd(column(30, 4), [2 * x for x in column(30, 7)])
        need(all(not dot(p, a) for a in d1c + inds) and dot(p, residue) == F(-2, 3), "pretzel.cubic")
    if case == 4:
        need(residue == [-x for x in column(30, 5)], "borromean.cubic")
    if case < 4:
        cyc = [column(n, i) for i in (5, 8, 9, 10)]
        cyc += [flatten([S[i]] * g) for i in (0, 1, 14)]
        if case == 3:
            cyc = sl[:]
            for vv in z:
                if rank(bb + cyc + [vv], n) > len(bb) + len(cyc):
                    cyc.append(vv)
        need(len(cyc) == dims[3] and rank(bb + cyc, n) == len(z), "slice")
        need(all(not dot(row, vv) for row in d1 for vv in cyc), "slice.closed")
        quartic(case, cyc, dual, q, get, d1, u)
    else:
        # Every quadratic polynomial coefficient: pure squares and all mixed monomials.
        # Using a homogeneous braid relator, first confirm zero degree-two Magnus coefficients.
        for word in words:
            lin = [0] * 3
            quad = [[0] * 3 for _ in range(3)]
            for letter in word:
                idx, sgn = abs(letter) - 1, 1 if letter > 0 else -1
                for i in range(3):
                    quad[i][idx] += lin[i] * sgn
                if sgn < 0:
                    quad[idx][idx] += 1
                lin[idx] += sgn
            need(not any(lin) and not any(map(any, quad)), "magnus")
    return dims, [dot(v, residue) for v in dual], vals, w, base, words, tang, dual, z, d0, d1


def quartic(case, h, dual, q, get, d1, u):
    # Polynomials as monomial-index maps; determine the full quadratic map by polarization.
    d, m = len(h), len(dual)
    qq = []
    for i, a in enumerate(h):
        for j in range(i, d):
            p = q(a) if j == i else polar(q, a, h[j])
            qq.append((i, j, [dot(t, p) for t in dual]))
    if case in (1, 2):
        linear = [[-3, -2, 0, 0], [2, 3, 0, 0], [0, 0, -3, 2], [0, 0, -2, 3]]
        if case == 2:
            linear = [[3, 0, 0, 0], [0, -3, 0, 0], [0, 0, 3, 0], [0, 0, 0, -3]]
        for i, j, row in qq:
            expected = [r[i] for r in linear] if i < 4 and j == 6 else [0] * m
            need(row == expected, "quadratic.polynomial")
    cubic = list(itertools.combinations_with_replacement(range(d), 3))
    syz = {key: [0] * (d * m) for key in cubic}
    for i, j, row in qq:
        for l in range(d):
            coeff = syz[tuple(sorted((i, j, l)))]
            for t in range(m):
                coeff[t * d + l] += row[t]
    ks = kernel(list(syz.values()), m * d)
    uv = solve(tr(h), u)
    w = solve(d1, [-x for x in q(u)])
    res = get(u, 3, w)
    out = [dot(psi, res) for psi in dual]
    def pairing(s):
        return sum(dot(s[t * d:t * d + d], uv) * out[t] for t in range(m))
    lead = next((pairing(s) for s in ks if pairing(s)), 0)
    need(lead, "quartic.leading")
    if case == 1:
        x = (0, 0, 1, 0, 0, 1, 1)
        vv = [sum(a * b for a, b in zip(x, row)) for row in zip(*h)]
        proj = list(q(vv))
        for j in (4, 7, 12, 13):
            proj[j] = 0
        ww = solve(d1, [-a for a in proj])
        oo = get(vv, 3, ww)
        _, _, s, t = [dot(psi, oo) for psi in dual]
        need(2 * s - 3 * t == -12, "quartic.outside-chart")
        # Values on |alpha|=4 form a unisolvent simplex for homogeneous quartics in 6 variables.
        # Restrict to sum x_i=4; the Newton simplex basis is triangular on its lattice points.
        seen_simplex = set()
        for idx in itertools.combinations_with_replacement(range(6), 4):
            seen_simplex.add(idx)
            x = [idx.count(i) for i in range(6)]
            a, b, c, e, f, g = x
            vv = [sum(x[i] * h[i][j] for i in range(6)) for j in range(len(u))]
            ww = solve(d1, [-y for y in q(vv)])
            oo = get(vv, 3, ww)
            p, r, s, t = [dot(psi, oo) for psi in dual]
            fac = 6 * g * (2 * f - g)
            need((2 * a + 3 * b) * p + (3 * a + 2 * b) * r == fac * (a * a + 3 * a * b + b * b),
                 "quartic.upper")
            need((2 * c - 3 * e) * s - (3 * c - 2 * e) * t == fac * (c * c - 3 * c * e + e * e),
                 "quartic.lower")
        need(len(seen_simplex) == 126, "quartic.simplex.count")


def verify():
    h = S[0]
    need(ex(h, {}, 1, 3)[3] == scale(F(1, 6), h), "exp.cubic.normalization")
    need(scaled30(h, {}, 1)[3] == scale(4500, h), "scaled.cubic.normalization")
    def square(x):
        return [a * a for a in x]
    need(polar(square, [2, 1], [3, -2]) == [12, -4], "polar.normalization")
    out = []
    for case in (1, 2, 3, 4):
        dims, k, vals = compute(case)[:3]
        out.append("W%d %s %s dual %s" % (
            case, dims, ",".join(map(str, k)), ",".join(map(str, vals))))
    out.append("W1: 19/19 polar cycles; 0/912 gauge; two quartics on x6=0; exact 126-node simplex.")
    out.append("W1-W3: syzygies of entire homogeneous quadratic map; W4: quadratic Magnus tensor zero.")
    print("\n".join(out))


# Physical implementation mutations: no expected-value or failure-gate replacements.
EXPECTED_MUTANT_COUNT = 41


def controls():
    return [
        ('M01', 'scale', 'n * x for k, x', '-n * x for k, x', 'exp.cubic.normalization'),
        ('M02', 'add', 'c.get(k, 0) + x', 'c.get(k, 0) - x', 'exp.cubic.normalization'),
        ('M03', 'mul', 'if j == k:', 'if j != k:', 'exp.cubic.normalization'),
        ('M04', 'mul', '0) + x * y', '0) - x * y', 'base.inv'),
        ('M05', 'coords', 'range(j + 1)) for j', 'range(j)) for j', 'dimensions'),
        ('M06', 'matrix', 'for x, a in zip(v, S)', 'for x, a in zip(v, reversed(S))', 'massey'),
        ('M07', 'det', '(-1) ** inv * math.prod', '(-1) ** (1 + inv) * math.prod', 'base.inv'),
        ('M08', '__stmt_20__', 'if i != j]', 'if i == j]', 'trace'),
        ('M09', 'rref', 'x - c * y if y else x', 'x + c * y if y else x', 'dimensions'),
        ('M10', 'kernel', 'else -rr[pp.index(j)][f]', 'else rr[pp.index(j)][f]', 'trace'),
        ('M11', 'word_inv', '[-k for k in reversed(word)]', '[-k for k in word]', 'dimensions'),
        ('M12', 'schubert', '(j * q) // p', '(j * p) // q', 'dimensions'),
        ('M13', 'schubert', '(1 + (j + 1) % 2)', '(1 + j % 2)', 'dimensions'),
        (
            'M14',
            'schubert',
            'return w + [1] + word_inv(w) + [-2]',
            'return w + [2] + word_inv(w) + [-1]',
            'dimensions',
        ),
        (
            'M15',
            'braid',
            'reduce_word(a + b + word_inv(a)), c,',
            'reduce_word(a + word_inv(b) + word_inv(a)), c,',
            'dimensions',
        ),
        ('M16', 'pretzel', 'enumerate((3, -3, 2))', 'enumerate((3, -3, 4))', 'pretzel.cubic'),
        ('M17', 'jetmul', 'b[k - j]) for j', 'b[j]) for j', 'trace'),
        (
            'M18',
            'ex',
            'a = scale(s, u)\n    b = scale(s, w)',
            'a = scale(-s, u)\n    b = scale(s, w)',
            'exp.cubic.normalization',
        ),
        (
            'M19',
            'ex',
            'jet.append(add(b, scale(F(1, 2), aa)))',
            'jet.append(add(b, scale(F(1, 3), aa)))',
            'trace',
        ),
        (
            'M20',
            'ex',
            'cross = add(mul(a, b), mul(b, a))',
            'cross = add(mul(a, b), mul(a, b))',
            'primary',
        ),
        (
            'M21',
            'ex',
            'scale(F(1, 6), mul(aa, a))',
            'scale(F(1, 5), mul(aa, a))',
            'exp.cubic.normalization',
        ),
        ('M22', 'scaled30', 'scale(30, a), add', 'scale(31, a), add', 'integer'),
        ('M23', 'scaled30', 'scale(180, b), scale', 'scale(181, b), scale', 'integer'),
        ('M24', 'scaled30', 'scale(450, aa)', 'scale(451, aa)', 'integer'),
        ('M25', 'scaled30', 'scale(2700, add', 'scale(2701, add', 'integer'),
        ('M26', 'scaled30', 'scale(4500, mul', 'scale(4501, mul', 'scaled.cubic.normalization'),
        ('M27', 'rel', 'else mul(mi, v) for v in e', 'else mul(v, mi) for v in e', 'chain'),
        ('M28', 'rel', 't = jetmul(t, tt[k], d)', 't = jetmul(tt[k], t, d)', 'dual.ind'),
        ('M29', 'polar', 't - x - y for t', 't + x - y for t', 'polar.normalization'),
        ('M30', 'base_pair', 'scale(-2, unit(2, 3))', 'scale(-1, unit(2, 3))', 'base.inv'),
        ('M31', 'compute', 'base_pair((0, -1, 1, 3))', 'base_pair((0, -1, 1, 2))', 'dimensions'),
        (
            'M32',
            'compute',
            'base_pair((2, 0, 0, F(1, 2)))',
            'base_pair((3, 0, 0, F(1, 3)))',
            'dimensions',
        ),
        ('M33', 'compute', 'scale(-1, mul(mul(m, x), mi))', 'scale(1, mul(mul(m, x), mi))', 'dimensions'),
        ('M34', 'compute', 'cochain(vadd(sl[4], sl[6]))', 'cochain(vadd(sl[0], sl[6]))', 'massey'),
        ('M35', 'compute', '[add(S[1], S[5]), S[1]]', '[add(S[0], S[5]), S[1]]', 'nonboundary'),
        ('M36', 'compute', 'tang[0] = add(tang[0], S[8])', 'tang[0] = add(tang[0], S[9])', 'massey'),
        ('M37', 'compute', '[S[3], S[7], S[11]]', '[S[3], S[8], S[11]]', 'massey'),
        (
            'M38',
            'compute',
            'w = solve(d1, [-x for x in qu])',
            'w = solve(d1, [x for x in qu])',
            'primary',
        ),
        ('M39', 'compute', 'qcache[key] = get(v, 2)', 'qcache[key] = get(v, 1)', 'massey'),
        (
            'M40',
            'quartic',
            '            oo = get(vv, 3, ww)',
            '            oo = get(vv, 3)',
            'quartic.upper',
        ),
        ('M41', 'compute', 'quad[i][idx] += lin[i] * sgn', 'quad[i][idx] -= lin[i] * sgn', 'magnus'),
    ]


def ast_fingerprint(src_text):
    tree = ast.parse(src_text)
    dumped = ast.dump(tree, include_attributes=False).encode("utf-8")
    return hashlib.sha256(dumped).hexdigest()


def top_def_map(src_text):
    tree = ast.parse(src_text)
    out = {}
    for i, node in enumerate(tree.body):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            key = node.name
        else:
            key = "__stmt_%d__" % i
        out[key] = ast.dump(node, include_attributes=False)
    return out


def mutants():
    source = Path(__file__).read_text(encoding="ascii")
    payload, tail_part = source.split("# Physical implementation mutations:", 1)
    base_ast = ast_fingerprint(source)
    base_defs = top_def_map(payload)
    items = controls()
    need(len(items) == EXPECTED_MUTANT_COUNT, "mutation.count")
    seen_ids = set()
    seen_old = set()
    seen_sha = set()
    seen_ast = {base_ast}
    opt = ["-O"] if sys.flags.optimize else []
    with tempfile.TemporaryDirectory() as fresh:
        for n, (cid, target_fn, old, new, expected_label) in enumerate(items, 1):
            need(cid == ("M%02d" % n) and cid not in seen_ids, "mutation.id.%d" % n)
            seen_ids.add(cid)
            need(old != new and old not in seen_old and payload.count(old) == 1,
                 "mutation.anchor.%d" % n)
            seen_old.add(old)
            mut_payload = payload.replace(old, new)
            mut_defs = top_def_map(mut_payload)
            changed = [k for k in base_defs if base_defs[k] != mut_defs.get(k)]
            need(changed == [target_fn], "mutation.target.%d" % n)
            mutant = mut_payload + "# Physical implementation mutations:" + tail_part
            f = Path(fresh).joinpath("mutant_%02d.py" % n)
            f.write_bytes(mutant.encode("ascii"))
            raw = f.read_bytes()
            digest = hashlib.sha256(raw).hexdigest()
            need(digest == hashlib.sha256(mutant.encode("ascii")).hexdigest(), "mutation.write")
            need(digest not in seen_sha, "mutation.unique.sha.%d" % n)
            seen_sha.add(digest)
            mast = ast_fingerprint(mutant)
            need(mast not in seen_ast, "mutation.unique.ast.%d" % n)
            seen_ast.add(mast)
            launch = (
                "import runpy,sys;v=sys.argv[1:];"
                "sys.stdout.reconfigure(encoding='utf-8',newline='\\n');"
                "sys.stderr.reconfigure(encoding='utf-8',newline='\\n');"
                "mode=(sys.flags.optimize,sys.flags.no_site,sys.flags.dont_write_bytecode);"
                "sys.exit(97) if mode!=(%d,1,1) else None;"
                "ns=runpy.run_path(v[0],run_name='__mutant__')\n"
                "try:\n ns['verify']()\n"
                "except ns['Failure'] as exc:\n print('REJECT:'+str(exc));sys.exit(1)"
            ) % sys.flags.optimize
            cmd = [sys.executable, "-B", "-S"] + opt + ["-c", launch, str(f)]
            proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            want = ("REJECT:" + expected_label + "\n").encode("ascii")
            need(proc.returncode == 1 and proc.stdout == want and not proc.stderr,
                 "mutation.label-or-crash.%d" % n)
            print("KILL", cid, digest, proc.stdout.decode("ascii").strip())
    need(len(seen_sha) == EXPECTED_MUTANT_COUNT, "mutation.final.sha")
    need(len(seen_ast) == EXPECTED_MUTANT_COUNT + 1, "mutation.final.ast")
    print("PHYSICAL", len(seen_sha))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:]:
        print("CLI_USAGE")
        sys.exit(2)
    try:
        verify()
        mutants()
    except Failure as exc:
        print("REJECT:" + str(exc))
        sys.exit(1)
