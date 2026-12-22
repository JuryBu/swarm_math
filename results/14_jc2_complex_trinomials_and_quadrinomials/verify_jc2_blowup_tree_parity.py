# -*- coding: utf-8 -*-
"""Exact arithmetic companion for the direction-pencil and branch ledgers."""
import sys
from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd


class Invalid(ValueError):
    pass


def need(cond, message):
    if not cond:
        raise Invalid(message)


def vdot(a, b):
    need(len(a) == len(b), 'dimension')
    return sum(x * y for x, y in zip(a, b))


def times(a, v):
    return [vdot(x, v) for x in a]


def sub(a, b):
    need(len(a) == len(b), 'subtract dimension')
    return [x - y for x, y in zip(a, b)]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def inverse(a):
    n = len(a)
    z = [list(map(Fraction, row + erow)) for row, erow in zip(a, identity(n))]
    for j in range(n):
        p = next((i for i in range(j, n) if z[i][j]), None)
        need(p is not None, 'singular matrix')
        z[j], z[p] = z[p], z[j]
        piv = z[j][j]
        z[j] = [v / piv for v in z[j]]
        for i in range(n):
            if i != j:
                f = z[i][j]
                z[i] = [v - f * w for v, w in zip(z[i], z[j])]
    need([row[:n] for row in z] == identity(n), 'Gauss-Jordan residual')
    return [row[n:] for row in z]


def form(a, b):
    return a[0] * b[0] - vdot(a[1:], b[1:])


H15 = [(0,), (1,), (2, 1), (3, 1), (4,), (5, 4), (6, 4), (7, 6), (8,), (9,), (0,), (11,), (12,), (13,), (13,)]
H16 = [(0,), (1,), (2, 1), (3, 1), (4, 1), (5, 4), (6,), (7,), (8, 7), (9, 8), (10,), (11,), (0,), (13,), (14,), (15,)]
N15 = [21, 6, 1, 2, 3, 1, 2, 4, 5, 4, 3, 15, 9, 3, 0, 0]
N16 = [28, 7, 1, 2, 3, 7, 7, 4, 2, 5, 6, 5, 4, 21, 14, 7, 0]
Z15 = [14, 4, 1, 2, 2, 1, 1, 2, 2, 1, 0, 10, 6, 2, 0, 0]
Z16 = [16, 4, 1, 2, 2, 4, 4, 2, 1, 2, 2, 1, 0, 12, 8, 4, 0]


class Tree:
    def __init__(self, history, n):
        length = len(n)
        need(length == len(history) + 1 and min(n) >= 0, 'pole data')
        self.h = history
        self.n = list(n)
        self.w, self.adj, self.k, self.d = [1], [set()], [-3], [1]
        B = identity(length)
        for j, center in enumerate(history, 1):
            need(len(center) in (1, 2) and len(set(center)) == len(center), 'center arity')
            need(all(0 <= i < j for i in center), 'center time')
            if len(center) == 2:
                a, b = center
                need(b in self.adj[a], 'not a corner')
                self.adj[a].remove(b)
                self.adj[b].remove(a)
            self.adj.append(set(center))
            self.w.append(-1)
            self.k.append(1 + sum(self.k[i] for i in center))
            self.d.append(sum(self.d[i] for i in center))
            for i in center:
                self.w[i] -= 1
                self.adj[i].add(j)
                B[i][j] = -1
        M = [[(self.w[i] if i == j else int(j in self.adj[i])) for j in range(length)] for i in range(length)]
        need(M == [[form(a, b) for b in B] for a in B], 'independent intersection forms')
        self.M = M
        self.q = times(M, self.n)
        need(min(self.q) >= 0, 'nef on boundary')
        self.N = vdot(n, self.q)
        self.KD = vdot(self.k, self.q)
        self.R = [k + 3 * v for k, v in zip(self.k, n)]
        self.classD = times(list(zip(*B)), self.n)
        self.classK = times(list(zip(*B)), self.k)
        mults = [sum(n[i] for i in c) - n[j] for j, c in enumerate(history, 1)]
        need(self.classD == [n[0]] + [-v for v in mults], 'total transforms')
        need(self.classK == [-3] + [1] * (length - 1), 'canonical class')
        need(form(self.classD, self.classD) == self.N, 'self intersection')
        need(form(self.classK, self.classD) == self.KD, 'canonical intersection')
        need(times(M, self.d) == [1] + [0] * (length - 1), 'source infinity class')
        self.I = [i for i in range(length) if n[i] and self.q[i]]
        self.C = [i for i in range(length) if n[i] and not self.q[i]]
        self.A = [i for i in range(length) if not n[i] and self.q[i]]
        self.U = [i for i in range(length) if not n[i] and not self.q[i]]
        self.arithmetic = self.N + self.KD + 2, self.N - self.KD + 2


def check_simple(t):
    need(not t.U and t.C and 0 in t.C and len(t.I) == 1, 'simple scope')
    i = t.I[0]
    need(t.q[i] == 1 and t.adj[i].intersection(t.C), 'anchor')
    todo, seen = [0], {0}
    while todo:
        j = todo.pop()
        nxt = (t.adj[j].intersection(t.C)) - seen
        todo.extend(nxt)
        seen.update(nxt)
    need(seen == set(t.C), 'one connected contracted polar cluster')
    for a in t.A:
        need(len(t.adj[a]) == 1 and next(iter(t.adj[a])) in t.C, 'single puncture and disjoint affine ends')


def fundamental(t):
    v = [int(i in t.C) for i in range(len(t.n))]
    while True:
        prod = times(t.M, v)
        j = next((i for i in t.C if prod[i] > 0), None)
        if j is None:
            return v
        v[j] += 1
        need(v[j] <= t.n[j], 'positive upper bound')


def profiles(weights, total, at=0):
    if at == len(weights):
        if not total:
            yield []
        return
    d = weights[at]
    need(d > 0, 'positive weights')
    for k in range(total // d + 1):
        for z in profiles(weights, total - k * d, at + 1):
            yield [k] + z


def enumerate_mu(t):
    check_simple(t)
    C = t.C
    weights = [t.n[i] for i in C]
    rows = list(profiles(weights, t.N))
    # Independent representation as sorted multisets of tokens.
    via = set()
    for k in range(t.N // min(weights) + 1):
        for ids in combinations_with_replacement([j for j, w in enumerate(weights) if w <= t.N], k):
            if sum(weights[i] for i in ids) == t.N:
                via.add(tuple(ids.count(j) for j in range(len(C))))
    need(via == set(map(tuple, rows)) and len(rows) == len(via), 'primitive enumeration coverage')
    B = [[-t.M[i][j] for j in C] for i in C]
    invB = inverse(B)
    ans = []
    for row in rows:
        mu = times(invB, row)
        need(times(B, mu) == row, 'exact solution')
        if not all(x.denominator == 1 and 1 <= x <= t.n[i] for i, x in zip(C, mu)):
            continue
        fixed = [0] * len(t.n)
        for i, x in zip(C, mu):
            fixed[i] = int(x)
        v = sub(t.q, times(t.M, fixed))
        if min(v) < 0 or v[t.I[0]] != 0:
            continue
        need([v[i] for i in C] == row and vdot(t.n, v) == t.N, 'projection formula')
        ans.append((fixed, v))
    return ans, len(rows)


def profile(t, mu, v):
    check_simple(t)
    need(v == sub(t.q, times(t.M, mu)) and min(v) >= 0 and vdot(t.n, v) == t.N, 'residual class')
    need(all(1 <= mu[j] <= t.n[j] if j in t.C else mu[j] == 0 for j in range(len(t.n))), 'fixed support')
    pos = [i for i in t.C + t.I if v[i]]
    for i in pos:
        need(v[i] == 1 and all(not v[j] for j in t.adj[i]), 'transverse isolated pole only')
    for i in t.A:
        need(all(not v[j] for j in t.adj[i]), 'affine contact not at pole node')
    poles = [t.n[i] for i in pos]
    need(sum(poles) == t.N, 'full polar fiber')
    finite = sum(v[i] * t.R[i] for i in t.A)
    need(all(t.R[i] >= 0 for i in t.A), 'negative finite defect')
    infinity = sum(r - 1 for r in poles)
    H = sub(t.n, mu)
    return poles, finite, infinity, vdot(H, v), vdot(t.k, v), H[0]


def is_even_cover(N, fibers):
    need(N >= 1, 'cover degree')
    for f in fibers:
        need(min(f) > 0 and sum(f) == N, 'not a fiber partition')
    return not (sum(sum(k - 1 for k in f) for f in fibers) % 2)


def check_gcd(N, a, b):
    need(N >= 1 and a >= 1 and b >= 1, 'degree scope')
    return N == 1 or gcd(a, b) >= 16


def num_affine(N, aff_chi, e, extra):
    need(all(x >= 1 for x in e) and all(x >= 0 for x in extra), 'local finite multiplicities')
    return N == aff_chi + sum(e) + sum(extra)


def cremona(tree, a, b, c):
    m = [-v for v in tree.classD[1:]]
    # Two distinct proper centers on L and a free successor of the second, not on L.
    need(tree.h[a - 1] == (0,) and tree.h[b - 1] == (0,) and tree.h[c - 1] == (b,), 'unproved legal quadratic center')
    need(a != b and b != c and a != c, 'repeated center')
    v = list(tree.classD)
    delta = v[0] - sum(m[i - 1] for i in (a, b, c))
    v[0] += delta
    for j in (a, b, c):
        v[j] -= delta
    need(form(v, v) == tree.N and form(tree.classK, v) == tree.KD, 'Cremona invariant')
    return v


def profile15():
    return [(3, 1), (5, 1), (14, 1), (15, 1)]


def profile16():
    return [(3, 1), (8, 1), (16, 3)]


def audit_one(tag, history, n, z, inds, ends, basic, tail, cv, counts, sparse, expected):
    t = Tree(history, n)
    need((t.N, t.KD) == basic and t.I == inds and t.A == ends, 'designated poles or invariants')
    need(t.arithmetic[0] == 4 and t.arithmetic[1] == (6 if tag == 'P15s' else 8), 'genus/CW Riemann-Roch')
    need(t.classD[1:] == [-a for a in tail], 'degree multiplicities')
    need(all(t.k[a] == 1 and t.R[a] == 1 for a in t.A), 'generic affine inertia')
    need(all(t.q[a] % f for a in t.A for f in range(2, (t.N - 1) // 2 + 1)), 'normalization degree forced one')
    need(all(1 + t.R[a] + 1 <= t.N for a in t.A), 'A1 at f=1')
    need(t.R[t.I[0]] == t.n[t.I[0]] - 1 and min(t.R) >= 0, 'infinity ramification')
    need(fundamental(t) == z, 'fixed lower bound')
    need(cremona(t, *cv)[0] == (15 if tag == 'P15s' else 21), 'legal transform degree')
    result, size = enumerate_mu(t)
    need(len(result) == 1 and size == counts, 'all finite profiles, unique solution')
    mu, v = result[0]
    need(mu == z and [(i, x) for i, x in enumerate(v) if x] == sparse, 'identified pencil')
    p = profile(t, mu, v)
    need(p == expected and (p[1] + p[2]) % 2 == 1, 'special direction odd')
    need(not is_even_cover(t.N, [p[0]] + [[2] + [1] * (t.N - 2) for _ in range(p[1])]), 'sign witness')
    gen_fin = sum(t.R[a] * t.q[a] for a in t.A)
    gen_inf = sum(t.q[i] * (t.n[i] - 1) for i in t.I)
    need(gen_fin + gen_inf == 2 * t.N + t.arithmetic[0] - 2, 'generic slice is admissible')
    need(not check_gcd(t.N, t.n[0], p[-1]), 'source degree filter')
    for j in t.A:
        residual_sheet = t.N - (t.R[j] + 1)
        d = t.q[j]
        need(d * t.N - (t.R[j] + 1) * t.q[j] == d * residual_sheet, 'curve pullback intersection')
    return t, mu, v, p


class Controls:
    def __init__(self):
        self.positive = []
        self.negative = []

    def yes(self, name, cond):
        need(cond, 'positive: ' + name)
        self.positive.append(name)

    def no(self, name, fn):
        try:
            result = fn()
        except Invalid:
            self.negative.append(name)
            return
        need(result is False, 'negative escaped: ' + name)
        self.negative.append(name)


def compose(p, q):
    return tuple(p[k] for k in q)


def perm_sign(p):
    need(sorted(p) == list(range(len(p))), 'not a permutation')
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1:])


def other_checks(t15, t16, mu15, v15):
    r = Controls()
    # Genuine triangular maps and regular levels T=x; changes only affine
    # coefficients, with all blow-up centers following the chosen coefficients.
    for a, b, c in [(1, 0, 0), (-1, 2, 3), (2, 3, -2), (7, -5, 11), (-3, 0, 1)]:
        # [aX^2+bXZ+cZ^2+YZ : XZ : Z^2]; third center in w=Z/X^2 is -a.
        # Evaluate at X=u, Z=u^2*(-a+u*s) before cancellation of u^3.
        for u, s in [(2, 3), (-1, 5), (3, -4)]:
            w = -a + u * s
            raw = (a*u*u + b*u**3*w + c*u**4*w*w + u*u*w, u**3*w, u**4*w*w)
            val = (s + b*w + c*u*w*w, w, u*w*w)
            need(raw == tuple(u**3*x for x in val), 'lift of actual polynomial')
        t = Tree([(0,), (1, 0), (2,)], [2, 1, 2, 1])
        pairs, cnt = enumerate_mu(t)
        need(cnt == 1 and len(pairs) == 1, 'triangular pencil')
        mu, v = pairs[0]
        p = profile(t, mu, v)
        r.yes('triangular ' + str(a), p == ([1], 0, 0, 0, -2, 1) and check_gcd(t.N, 2, 1)
              and num_affine(1, 1, [], []) and is_even_cover(1, [[1]]))
    for d in [1, 2, 3, 4, 5, 7, 9]:
        r.yes('z-power ' + str(d), is_even_cover(d, [[d], [d]]))
    r.yes('ordinary fold', num_affine(2, 0, [2], []))
    r.yes('ordinary cusp', num_affine(3, 0, [2], [1]))
    r.yes('general seam 3', is_even_cover(3, [[3]] + [[2, 1]] * 6))
    r.yes('general seam 4', is_even_cover(4, [[4]] + [[2, 1, 1]] * 7))
    r.yes('P16 Euler survives', num_affine(4, 1, [2], [1]))
    r.yes('gcd lower bound not sufficient', check_gcd(5, 64, 48))
    r.yes('one sheet exception', check_gcd(1, 3, 1))
    # A concrete general-secant Nielsen word (right-to-left composition).
    a, b = (1, 0, 2), (0, 2, 1)
    ab = compose(a, b)
    inv = tuple(ab.index(i) for i in range(3))
    p = (0, 1, 2)
    for e in [a] * 3 + [b] * 3 + [inv]:
        p = compose(p, e)
    r.yes('slice tuple', p == (0, 1, 2) and perm_sign(ab) == 1 and ab in [(1, 2, 0), (2, 0, 1)])
    for t in [t15, t16]:
        h, n = list(t.h), list(t.n)
        for j in range(4):
            center = t.I[0]
            h.append((center,))
            n.append(n[center])
            t1 = Tree(h, n)
            r.yes('neutral ' + str((t.N, j)), t1.N == t.N and t1.KD == t.KD
                  and t1.q[:-1] == t.q + [0] * j and t1.q[-1] == 0 and t1.classD[-1] == 0)
    r.no('P15 Euler deficit', lambda: num_affine(3, 1, [2, 2], []))
    r.no('P15 Euler even with excess', lambda: num_affine(3, 1, [2, 2], [1]))
    r.no('P16 missing isolated jump', lambda: num_affine(4, 1, [2], []))
    r.no('P16 too many jumps', lambda: num_affine(4, 1, [2], [1, 1]))
    r.no('negative excess', lambda: num_affine(3, 1, [2, 2], [-2]))
    r.no('fake generic degree zero', lambda: num_affine(1, 1, [0], []))
    for aa, bb in [(21, 7), (28, 12), (21, 6), (28, 10)]:
        r.no('small degree gcd ' + str((aa, bb)), lambda: check_gcd(3, aa, bb))
    r.no('zero target coordinate', lambda: check_gcd(3, 21, 0))
    for f in [[[2, 1], [1, 1, 1]], [[3], [2, 1]], [[0, 3]], [[1, 1]]]:
        r.no('bad passport ' + str(f), lambda: is_even_cover(3, f))
    r.no('duplicate permutation', lambda: perm_sign((0, 1, 1)))
    r.no('zero total degree', lambda: is_even_cover(0, []))
    r.no('imaginary corner', lambda: Tree([(0,), (0,), (1, 2)], [1, 1, 1, 1]))
    r.no('same parent twice', lambda: Tree([(0, 0)], [1, 1]))
    r.no('wrong vector dimension', lambda: Tree(H16, N15))
    r.no('negative pole', lambda: Tree([(0,)], [1, -1]))
    r.no('singular cycle matrix', lambda: inverse([[1, 2], [2, 4]]))
    r.no('illegal choice of quadratic centers', lambda: cremona(t15, 1, 12, 13))
    r.no('one center twice', lambda: cremona(t15, 11, 11, 12))
    for j in [0, 1, 3, 5, 9, 13, 14, 15]:
        bad = list(mu15)
        bad[j] += 1
        r.no('bad fixed cycle at ' + str(j), lambda: profile(t15, bad, v15))
    bad = list(v15)
    bad[3], bad[5] = bad[5] + 1, 0
    r.no('merge distinct poles', lambda: profile(t15, mu15, bad))
    return r


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    t15, z15, v15, p15 = audit_one('P15s', H15, N15, Z15, [10], [14, 15], (3, -1),
                                     [15, 5, 5, 5, 2, 2, 1, 1, 1, 1, 6, 6, 6, 3, 3], (1, 11, 12), 10, profile15(), ([2, 1], 2, 1, 0, -2, 7))
    t16, z16, v16, p16 = audit_one('P16', H16, N16, Z16, [12], [16], (4, -2),
                                     [21, 6, 6, 6, 3, 3, 3, 2, 1, 1, 1, 1, 7, 7, 7, 7], (1, 13, 14), 8, profile16(), ([2, 2], 3, 2, 1, -3, 12))
    checks = other_checks(t15, t16, z15, v15)
    need(len(checks.positive) >= 20 and len(checks.negative) >= 20, 'control coverage')
    print('P15s | profiles 10 -> 1 | degree pair 21:7 | poles 2+1 | finite/infinity defects 2+1=3 | REJECT')
    print('P16  | profiles 8 -> 1 | degree pair 28:12 | poles 2+2 | finite/infinity defects 3+2=5 | REJECT')
    print('Euler excess: P15s=-2 impossible; P16=1 required. Ordinary secants have even defect 8,10.')
    print('PASS: %d positive and %d negative fixtures; paper geometric hypotheses are not inferred from fixtures.' % (len(checks.positive), len(checks.negative)))


if __name__ == '__main__':
    main()
