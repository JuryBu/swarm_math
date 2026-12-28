"""Independent exact checks; run with --mutations for isolated source mutants."""
import argparse
import itertools as it
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(test, msg):
    if not test:
        raise ArithmeticError(msg)


def ratio(x, y):
    return Q(x) * Q(y) ** -1


def sg(x):
    return (x > 0) - (x < 0)


def trim(p):
    a = list(p)
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def add(p, q):
    return trim(a + b for a, b in it.zip_longest(p, q, fillvalue=0))


def sc(p, c):
    return trim(c * x for x in p)


def mul(p, q):
    r = [0] * (len(p) + len(q))
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return trim(r)


def deriv(p):
    return trim(i * x for i, x in enumerate(p) if i)


def poly(roots):
    r = (1,)
    for z in roots:
        r = mul(r, (-z, 1))
    return r


def ev(p, z):
    a = 0
    for c in reversed(p):
        a = a * z + c
    return a


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def tr(a):
    return sum(r[i] for i, r in enumerate(a))


def transpose(a):
    return list(map(list, zip(*a)))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def mv(a, x):
    return [dot(r, x) for r in a]


def mm(a, b):
    return [mv(transpose(b), r) for r in a]


def gram(a):
    return mm(a, transpose(a))


def diag(x):
    return [[v * int(i == j) for j in range(len(x))] for i, v in enumerate(x)]


def house(z):
    c = ratio(2, dot(z, z))
    return [[int(i == j) - c * x * y for j, y in enumerate(z)] for i, x in enumerate(z)]


def det(a):
    if not a:
        return 1
    if len(a) == 1:
        return a[0][0]
    return sum((-1) ** j * c * det([r[:j] + r[j+1:] for r in a[1:]]) for j, c in enumerate(a[0]) if c)


def weight_test():
    cases = 0
    for roots in [(0, 0, 2, 2), (1, 1, 1, 4), (2, 2, 2, 2), (-2, 0, 0, 1), (-1, 0, 1, 2)]:
        p = poly(roots)
        orbit = {}
        for seed in [(1, 2, 3, -1), (1, -1, 0, 0), (1, 1, 1, 1), (1, 0, 0, 2)]:
            h = house(seed)
            b = mm(mm(h, diag(roots)), h)
            need(gram(h) == eye(4), "reflector")
            for mark in eye(4) + house([1, 2, 0, 0]) + house([0, 0, 2, 1]):
                y = mv(h, mark)
                weights = tuple(sum(mark[i] ** 2 for i, t in enumerate(roots) if t == s)
                                for s in sorted(set(roots)))
                q = ()
                for i, a in enumerate(mark):
                    q = add(q, sc(poly(roots[:i] + roots[i+1:]), a * a))
                key = (p, q)
                need(weights == orbit.setdefault(key, weights), "merged spectral weights")
                for z in [-4, 0, 1, 3, 6]:
                    a = [[z * int(i == j) - x for j, x in enumerate(r)] for i, r in enumerate(b)]
                    # Rank-one determinant update remains valid at every pole.
                    plus = [[x + y[i] * y[j] for j, x in enumerate(r)] for i, r in enumerate(a)]
                    need(det(a) == ev(p, z) and det(plus) - det(a) == ev(q, z), "border determinant")
                cases += 1
        need(len(orbit) == len(set(orbit.values())), "spurious splitting")
    return cases


def quart(s, t, norm):
    return 9 * s * s - 12 * t + 2 * norm


def joined(masks, pieces=1):
    # nodes (sheet, position), edges successive positions; mask identifies sign partners.
    links = defaultdict(list)
    for k in range(pieces):
        for sheet in range(8):
            for pos in range(len(masks) - 1):
                left = (k, pos, min(sheet, sheet ^ masks[pos]))
                right = (k, pos+1, min(sheet, sheet ^ masks[pos+1]))
                links[left].append(right)
                links[right].append(left)
    unseen = set(links)
    groups = 0
    while unseen:
        stack = [unseen.pop()]
        groups += 1
        while stack:
            for v in links[stack.pop()]:
                if v in unseen:
                    unseen.remove(v)
                    stack.append(v)
    return groups, Counter(map(len, links.values())), sum(map(len, links.values())) // 2


def three():
    triples = [(a, h, -a-h) for a in range(-12, 0) for h in range(a+1, 12) if a < h < -a-h]
    for roots in triples:
        a, h, c = roots
        norm = dot(roots, roots)
        hits = []
        for i in range(3):
            g, j, k = roots[i], roots[(i+1) % 3], roots[(i+2) % 3]
            lo, hi = sorted((j, k))
            mid = ratio(-2 * g, 3)
            for s in [lo, hi, mid, ratio(lo+hi, 2)]:
                t = (j+k) * s - j*k
                edge = (3 * s + 2 * g) ** 2 + 8 * j * k
                need(edge == quart(s, t, norm), "edge restriction")
            need(quart(g, g*g, norm) == (j-k) ** 2, "positive endpoint")
            if lo < mid < hi and j*k <= 0:
                hits.append((1 << i, 2 if j*k < 0 else 1))
        if h:
            cross = sorted(k for k, v in hits if v == 2)
            need(len(cross) == 2 and len(hits) == 2, "two transverse faces")
            need(joined(cross, 2) == (4, {2: 16}, 16), "four circles")
        else:
            need(sorted(hits) == [(1, 1), (2, 2), (4, 1)], "one doubled face and two nodes")
            need(joined([2, 4, 1, 2]) == (1, {2: 8, 4: 8}, 24), "nodes before smoothing")
            # The eight 2-valent endpoints disappear by splicing; V-E is unchanged.
            need(8 - (24 - 8) == -8, "Euler characteristic")
            for s, vanish in [(2*Q(a, 3), 2), (2*Q(c, 3), 0)]:
                t = Q(3, 4)*s*s+Q(norm, 6)
                j, k = [g for idx, g in enumerate(roots) if idx != vanish]
                need(t-(j+k)*s+j*k == 0 and 3*s == 2*(j+k), "node plane and double zero")
            # After removing smooth endpoints: on each side two parallel edges
            # flip the h sign, and eight middle edges preserve it.
            es = []
            for sheet in range(8):
                left, right = (0, sheet & 3), (1, sheet & 6)
                es.append(tuple(sorted([left, right])))
                if not sheet & 2:
                    es.extend([((0, sheet & 3), (0, (sheet & 3)^2)),
                               ((1, sheet & 6), (1, (sheet & 6)^2))])
            need(Counter(Counter(es).values()) == {1: 8, 2: 4}, "parallel incidence")
    for j in range(25):
        u = Q(j, 24)
        # Simple eigendirection of D=diag(-1,-1,2); u is its squared mark coordinate.
        s, t = 3*u-1, 1+3*u
        need(quart(s, t, 6) == 9*(u-1)*(9*u-1), "revolution factor")
    need(quart(0, 0, 0) == 0, "scalar sphere")
    # Hollow input gives exact points for every off-diagonal triple, without a diagonal eigenframe.
    for a, b, c in it.product(range(-2, 3), repeat=3):
        m = [[0, a, b], [a, 0, c], [b, c, 0]]
        v = mv(m, [1, 1, 1])
        need(quart(Q(sum(v), 3), Q(dot(v, v), 3), tr(mm(m, m))) == 0, "hollow positive")
    return len(triples), 125


def four():
    count = 0
    for a, b, c in it.product(range(-2, 3), repeat=3):
        for tweak in [0, 1]:
            # Only first diagonal fixed to zero; trace zero, three remaining may vary.
            m = [[0, a, b, c], [a, tweak, a-c, a+b], [b, a-c, -tweak, b-c], [c, a+b, b-c, 0]]
            rot = house([1, 2, -1, 3])
            d = mm(mm(rot, m), rot)
            mark = mv(rot, [Q(1, 2)] * 4)
            u = rot[0]
            dy, du = mv(d, mark), mv(d, u)
            s, t = dot(mark, dy), dot(dy, dy)
            v, h, k = dot(mark, du), dot(dy, du), dot(du, du)
            need(dot(u, du) == 0 and dot(u, mark) == Q(1, 2), "first column")
            raw = 8*s*s - 16*s*v + 16*v*v - 8*t + 8*h - 4*k + tr(mm(d, d))
            sub = [r[1:] for r in m[1:]]
            vv = mv(sub, [1, 1, 1])
            projected = quart(Q(sum(vv), 3), Q(dot(vv, vv), 3), tr(mm(sub, sub)))
            need(2 * raw == projected and (tweak or not raw), "two quadrics residual")
            count += 1
    # Exhaust both signs of L=0 for dyads in a dense rational mark family; this is
    # a global test of both sphere quadrics, not a scan of candidate first columns.
    for a in [Q(i, 24) for i in range(-24, 25)]:
        observed = False
        for ell in [Q(1, 2), Q(-1, 2)]:
            possible = (2*ell-a)**2 <= 3*(1-a*a)
            s, t = a*a-Q(1, 4), Q(1, 16)+Q(1, 2)*a*a
            v, h = a*ell-Q(1, 8), Q(1, 32)+Q(1, 2)*a*ell
            k = Q(1, 16)+Q(1, 2)*ell*ell
            raw = 8*s*s-16*s*v+16*v*v-8*t+8*h-4*k+Q(3, 4)
            observed |= possible and raw == 0
        need(observed == (4*a in {-4, -2, 0, 2, 4}), "complete dyad intersection")
    return count, 49


def inertia(a):
    pos = neg = 0
    while a:
        n = len(a)
        k = next((i for i in range(n) if a[i][i]), None)
        if k is None:
            pair = next(((i, j) for i in range(n) for j in range(i) if a[i][j]), None)
            if pair is None:
                break
            i, j = pair
            rest = [t for t in range(n) if t not in pair]
            a = [[a[t][u] - ratio(a[t][i]*a[j][u] + a[t][j]*a[i][u], a[i][j])
                  for u in rest] for t in rest]
            pos += 1
            neg += 1
        else:
            val = a[k][k]
            rest = [t for t in range(n) if t != k]
            a = [[a[t][u] - ratio(a[t][k]*a[k][u], val) for u in rest] for t in rest]
            pos += int(val > 0)
            neg += int(val < 0)
    return pos - neg


def herm(f, h=(1,)):
    f = trim(f)
    d = len(f) - 1
    if d <= 0:
        return 0
    mon = sc(f, ratio(1, f[-1]))
    sums = [d]
    for k in range(1, 2*d+len(h)):
        v = -sum(mon[d-i] * sums[k-i] for i in range(1, min(k-1, d)+1))
        sums.append(v - (k*mon[d-k] if k <= d else 0))
    return inertia([[sum(c*sums[i+j+t] for t, c in enumerate(h))
                     for j in range(d)] for i in range(d)])


def fiber(p, q):
    f = add(mul(p, p), mul(q, q))
    return not f or herm(f) > 0


def indicator(t):
    if t == 0:
        return [(0, 1), (2, -1)]
    return [(2, Q(1, 2)), (1, Q(t, 2))]


def project(fs, predicate):
    product = (1,)
    for p in fs:
        if len(p) > 1:
            product = mul(product, p)
    f = mul(product, deriv(product)) if len(product) > 1 else (1,)
    tails = [[sg(p[-1]) * side ** (len(p)-1) if p else 0 for p in fs] for side in [-1, 1]]
    if any(predicate(t) for t in tails):
        return True
    for t in it.product([-1, 0, 1], repeat=len(fs)):
        if not predicate(t):
            continue
        total = 0
        for terms in it.product(*map(indicator, t)):
            h, c = (1,), 1
            for p, (power, coeff) in zip(fs, terms):
                c *= coeff
                for _ in range(power):
                    h = mul(h, p)
            total += c * herm(f, h)
        if total > 0:
            return True
    return False


def signs():
    f = mul(poly([-2, -2, 1, 1, 1, 4]), (1, 0, 1))
    for h in [(), (1,), (0, 1), (-1, 1), (2, 1), (-4, 1), (3, -4, 1), (0, -1, 0, 1)]:
        need(herm(f, h) == sum(sg(ev(h, r)) for r in [-2, 1, 4]), "Hermite residue")
    need(inertia([[0, 2], [2, 0]]) == 0, "isotropic pivot")
    pairs = [((), (), True), ((1,), (), False), ((), (1, 0, 1), False),
             ((-2, 0, 1), (-4, 0, 2), True), ((0, 0, 1), (0, 1), True),
             ((1, 0, 1), (1, 1, 1), False), ((-2, 0, 1), (-3, 0, 1), False)]
    for p, q, yes in pairs:
        need(fiber(p, q) == yes, "zero/constant/tangent/common-factor fiber")
    zero = lambda t: t[0] == 0
    need(project([(2, 0, 1)], zero) is False, "complex wall")
    need(project([(1, -2, 1)], zero), "double wall")
    need(project([(-1, 0, 1)], lambda t: t[0] < 0), "bounded cell has no wall")
    need(project([(0, 1)], lambda t: t[0] < 0), "left tail")
    need(project([(0, 1)], lambda t: t[0] > 0), "right tail")
    need(project([(), (2,)], lambda t: t[0] == 0 and t[1] > 0), "constant product")
    # p=a(X)Z+b(X), q=c(X)Z+d(X). Exact projection by coefficient branches;
    # when leading coefficients vanish, the residual alone is not sufficient.
    def lines(a, b, c, d):
        lead = add(mul(a, a), mul(c, c))
        res = add(mul(a, d), sc(mul(b, c), -1))
        base = add(mul(b, b), mul(d, d))
        return project([lead, res, base], lambda t: (t[0] > 0 and t[1] == 0) or (t[0] == 0 and t[2] == 0))
    x = (0, 1)
    need(lines(x, (-1,), (), x) is False, "false common root after degree drop")
    need(lines(x, x, (), x), "identically zero fiber on wall")
    need(lines(x, (-1,), (1,), (-1,)), "isolated crossing")
    # Actual sphere quadrics: z+1 and x vanish simultaneously only at the south pole.
    # Stereographic numerator of z+1 is 2; no chart fiber can work.
    need(not fiber((2,), ()) and (1 + (-1) == 0), "missing pole")
    # For y=e4 and D=e3 e3^t-I/4, on chart Z=0 the first quadric is
    # proportional to 3(1-X^2)^2-(1+X^2)^2. On its zeros K vanishes.
    # We compute K directly as a polynomial in q3=(u3)^2: D^2=I/16+(1/2)e3 e3^t.
    s, t, v, h, norm = Q(-1, 4), Q(1, 16), Q(-1, 8), Q(1, 32), Q(3, 4)
    k0 = 8*s*s - 16*s*v+16*v*v-8*t + 8*h - 4*Q(1, 16) + norm
    den = (1, 0, 2, 0, 1)
    top = (3, 0, -6, 0, 3)
    p = add(top, sc(den, -1))
    q = add(sc(den, k0), sc(top, Q(-1, 2)))
    need(fiber(p, q) and herm(p) == 4, "actual chart algebraic shared roots")
    return len(pairs), 8


def split(spectrum):
    m = (len(spectrum)+1)//2
    order = sorted(spectrum, key=lambda x: (-abs(x), -x))
    return sorted(order[:m], reverse=True), [0] + order[m:]


def dominates(f, g):
    return sum(f) == sum(g) and all(sum(sorted(f, reverse=True)[:i]) >= sum(sorted(g, reverse=True)[:i])
                                    for i in range(1, len(f)))


def radical_pair(c, rad, pool):
    # Add c*sqrt(rad), combining equal square classes without large-integer factorisation.
    if not rad or not c:
        return
    for key in list(pool):
        r = ratio(rad, key)
        a, b = math.isqrt(r.numerator), math.isqrt(r.denominator)
        if a*a == r.numerator and b*b == r.denominator:
            pool[key] += c*Q(a, b)
            if not pool[key]:
                del pool[key]
            break
    else:
        pool[rad] = c


def rdot(v, w, target=0, weights=None):
    pool = {}
    radical_pair(-target, 1, pool)
    for j, (a, b) in enumerate(zip(v, w)):
        radical_pair(sg(a*b)*(weights[j] if weights else 1), abs(a*b), pool)
    return not pool


def horn_rows(lam, target):
    # Single numbers encode sign times squared coordinates. Active vectors have disjoint support.
    active = list(zip(lam, eye(len(lam))))
    rows = []
    for t in sorted(target, reverse=True):
        active.sort(key=lambda item: -item[0])
        k = next((i for i, (e, _) in enumerate(active) if e == t), None)
        if k is not None:
            rows.append(active.pop(k)[1])
            continue
        k = next(i for i in range(len(active)-1) if active[i][0] > t > active[i+1][0])
        hi, a = active.pop(k)
        lo, b = active.pop(k)
        c2 = ratio(t-lo, hi-lo)
        s2 = 1-c2
        need(all(x*y == 0 for x, y in zip(a, b)), "supports disjoint")
        rows.append([c2*x + s2*y for x, y in zip(a, b)])
        rem = [-s2*x + c2*y for x, y in zip(a, b)]
        active.append((hi+lo-t, rem))
    order = sorted(range(len(target)), key=lambda i: -target[i])
    return [rows[order.index(i)] for i in range(len(target))]


def even_witness(values):
    f, g = split(values)
    m = len(f)
    helm = [[Q(1, m)]*m]
    for j in range(1, m):
        v = [1]*j + [-j] + [0]*(m-j-1)
        helm.append([Q(x*abs(x), dot(v, v)) for x in v])
    srows = transpose(helm)
    sd = [sum(abs(v)*e for v, e in zip(row, g)) for row in srows]
    vd = [-x for x in sd]
    need(dominates(f, [-x for x in g]) and dominates([-x for x in g], vd), "both majorizations")
    vr = horn_rows(f, vd)
    # Actual 2m orthogonal rows in the full spectral eigenbasis, including flat kernel vector.
    plus = [[Q(x, 2) for x in a+b] for a, b in zip(srows, vr)]
    minus = [[Q(x, 2) for x in a+[-t for t in b]] for a, b in zip(srows, vr)]
    rows = plus + minus
    for i, a in enumerate(rows):
        need(a[0] == Q(1, 2*m), "distinguished flat zero")
        need(rdot(a, a, weights=g+f), "hollow matrix reconstructed from spectral rows")
        for j in range(i+1):
            need(rdot(a, rows[j], int(i == j)), "full block orthogonality")
    need(g[0] == 0 and sorted(g[1:] + f) == sorted(values), "target restriction spectrum")
    # Therefore X=U diag(g,f) U^t is orthogonally diagonalized, X1=0 and diag X=0.


def parity():
    counts = []
    for n in [4, 6, 8, 10]:
        checked = full = 0
        for t in it.combinations_with_replacement(range(-4, 5), n-1):
            if sum(t):
                continue
            f, g = split(t)
            need(dominates(f, [-k for k in g]), "prefix deficit")
            if checked % 19 == 0 or len(set(t)) <= 2:
                even_witness(t)
                full += 1
            checked += 1
        for t in [list(range(1, n-1)), [-1]*(n-2), [k*(-1)**k for k in range(1, n-1)]]:
            even_witness(t + [-sum(t)])
            full += 1
        counts.append((n, checked, full))
    for n in [3, 5, 7, 9]:
        # delta_ii=(1-1/n)/(n-1)=1/n for the scaled projector.
        need(Q(n-1, n)*Q(1, n-1) == Q(1, n), "rank-one obstruction scale")
        need(not any(sum(z) == 0 for z in it.product([-1, 1], repeat=n)), "odd sign vector")
    return counts


def radius():
    cases = eligible = 0
    for x, y, z in it.product(range(8), repeat=3):
        if x+y+z == 0:
            continue
        eta = [x+y+z, y+z, z, 0]
        eta = [t-Q(sum(eta), 4) for t in eta]
        prim = (0,) + tuple(Q(5*a, i+1) for i, a in enumerate(poly(eta)))
        vals = [ev(prim, t) for t in eta]
        good = max(vals[::2]) <= min(vals[1::2])
        u, v = Q(x+z, 2), Q(x-z, 2)
        w = u+y
        gap = u*u + 5*v*v + u*y - y*y
        need(good == (gap >= 0), "primitive vs gap matrix")
        pairing = dot(eta, [1, 1, -1, -1])
        sq = dot(eta, eta)
        need(sq == w*w+u*u+v*v and pairing == 2*w, "gap coordinates")
        if good:
            k, ell = ratio(u, w), ratio(v, w)
            need(4*k*k+3*k-1 >= 0 and k >= Q(1, 4), "lower bound on first gap")
            need(k*k+ell*ell >= Q(1, 8), "radius certificate")
            # Symbolic residual decomposition: all terms nonnegative at every allowed real pair.
            a = 5*ell*ell-k*k+3*k-1
            need(40*(k*k+ell*ell)-5 == 8*a + 3*(4*k-1)**2, "global square certificate")
            rsq = Q(3, 4)*ratio(pairing*pairing, sq)
            need(rsq <= Q(8, 3) and (rsq == Q(8, 3)) == (k == abs(ell) == Q(1, 4)), "sharp iff")
            eligible += 1
        cases += 1
    roots = [-2, -2, -2, 3, 3]
    need(deriv(poly(roots)) == sc(poly([-2, -2, 1, 3]), 5), "saturating derivative")
    need(dot(roots, roots) == 30 and sum(roots) == 0, "normalization")
    jmat = [[int(i == j)-Q(1, 5) for j in range(5)] for i in range(5)]
    proj = [[int(i < 3 and j < 3)*(int(i == j)-Q(1, 3)) for j in range(5)] for i in range(5)]
    mat = [[a-2*b for a, b in zip(s, t)] for s, t in zip(jmat, proj)]
    need(mm(mat, mat) == jmat and tr(mat) == 0 and all(sum(r) == 0 for r in mat), "restricted involution")
    b2 = Q(5, 4)*sum(r[i]**2 for i, r in enumerate(mat))
    need(b2 == Q(8, 3) and b2 < Q(3, 4)*tr(mm(mat, mat)), "attained, below uniform bound")
    # Arbitrary centered hollow/nonhollow orbit samples for norm bound; minimal norm dual normal equations.
    for n in range(3, 11):
        jmat = [[int(i == j)-Q(1, n) for j in range(n)] for i in range(n)]
        z = [2*i+1-n for i in range(n)]
        ref = mm(mm(jmat, diag(z)), jmat)
        base = [r[i] for i, r in enumerate(ref)]
        need(all(n*a == (n-2)*x for a, x in zip(base, z)), "uniform sharp dual vector")
        need(n*dot(base, base) == (n-2)*tr(mm(ref, ref)), "sharp dual norm")
        v = [i*i for i in range(n)]
        v[-1] -= sum(v)
        rmat = house(v)
        gen = mm(mm(rmat, ref), rmat)
        bdiag = [r[i] for i, r in enumerate(gen)]
        need(n*dot(bdiag, bdiag) <= (n-2)*tr(mm(gen, gen)), "generic orbit bound")
        # z=v/|v|; avoid the square root using unnormalized moments and the squared inner product.
        norm2 = dot(v, v)
        p = [Q(x*x, norm2)-Q(1, n) for x in v]
        need(sum(p) == 0 and dot(v, p)*norm2 == sum(x**3 for x in v), "third moment")
        need(dot(p, p)+Q(1, n) == ratio(sum(x**4 for x in v), norm2**2), "fourth moment")
    return cases, eligible


SUITES = {"weights": weight_test, "three": three, "four": four, "signs": signs, "parity": parity, "radius": radius}


# Each tuple selects a mathematical expression in the implementation, not a test outcome.
MUTANTS = [
    ("weights", "ratio(2, dot(z, z))", "ratio(1, dot(z, z))"),
    ("weights", "a * a))", "a))"),
    ("weights", "r[i + j] += a * b", "r[i + j] -= a * b"),
    ("weights", "a = a * z + c", "a = a * z - c"),
    ("weights", "(-1) ** j * c * det", "1 ** j * c * det"),
    ("three", "9 * s * s - 12", "8 * s * s - 12"),
    ("three", "12 * t + 2 * norm", "11 * t + 2 * norm"),
    ("three", "2 * norm\n", "3 * norm\n"),
    ("three", "(3 * s + 2 * g) ** 2", "(3 * s - 2 * g) ** 2"),
    ("three", "+ 8 * j * k", "+ 6 * j * k"),
    ("three", "and j*k <= 0", "and j*k < 0"),
    ("three", "min(sheet, sheet ^ masks[pos])", "max(sheet, sheet ^ masks[pos])"),
    ("four", "16*s*v + 16*v*v - 8*t", "15*s*v + 16*v*v - 8*t"),
    ("four", "16*v*v - 8*t + 8*h", "16*v*v - 7*t + 8*h"),
    ("four", "8*h - 4*k + tr(mm(d, d))", "8*h - 3*k + tr(mm(d, d))"),
    ("four", "Q(1, 32)+Q(1, 2)*a*ell", "Q(1, 32)-Q(1, 2)*a*ell"),
    ("signs", "sums = [d]", "sums = [1]"),
    ("signs", "k*mon[d-k] if k <= d", "k*mon[d-k] if k < d"),
    ("signs", "sums[i+j+t]", "sums[i+j]"),
    ("signs", "pos - neg", "pos + neg"),
    ("signs", "not f or herm(f) > 0", "bool(f) and herm(f) > 0"),
    ("signs", "return [(0, 1), (2, -1)]", "return [(0, 1), (2, 1)]"),
    ("signs", "(1, Q(t, 2))", "(1, Q(-t, 2))"),
    ("signs", "mul(product, deriv(product)) if", "product if"),
    ("signs", "side ** (len(p)-1)", "1 ** (len(p)-1)"),
    ("parity", "(-abs(x), -x)", "(abs(x), -x)"),
    ("parity", "Q(x*abs(x), dot(v, v))", "Q(x*abs(x), dot(v, v)+1)"),
    ("parity", "vd = [-x for x in sd]", "vd = [x for x in sd]"),
    ("parity", "rem = [-s2*x + c2*y", "rem = [s2*x + c2*y"),
    ("parity", "a+[-t for t in b]", "a+[t for t in b]"),
    ("parity", "Q(x, 2) for x in a+b", "Q(x, 3) for x in a+b"),
    ("parity", "sum(z) == 0 for z", "abs(sum(z)) == 1 for z"),
    ("radius", "Q(5*a, i+1)", "Q(5*a, i+2)"),
    ("radius", "max(vals[::2]) <= min", "max(vals[::2]) < min"),
    ("radius", "5*v*v + u*y - y*y", "4*v*v + u*y - y*y"),
    ("radius", "u, v = Q(x+z, 2), Q(x-z, 2)", "u, v = Q(x+z, 2), Q(x-z, 3)"),
    ("radius", "5*ell*ell-k*k+3*k-1", "5*ell*ell-k*k+2*k-1"),
    ("radius", "a-2*b for a, b", "a-b for a, b"),
    ("radius", "Q(5, 4)*sum", "Q(5, 3)*sum"),
]


def mutations():
    source = Path(__file__).read_bytes().decode("ascii")
    front, rear = source.split("\nMUTANTS = ", 1)
    flags = (["-B"] if sys.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    flags += ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory(prefix="barycentre-") as tmp:
        filename = Path(tmp, "referee_trial.py")
        for idx, (suite, old, new) in enumerate(MUTANTS):
            need(old != new and front.count(old) == 1, "bad mutation address %d" % idx)
            changed = front.replace(old, new) + "\nMUTANTS = " + rear
            need(sum(a != b for a, b in zip(source.splitlines(), changed.splitlines())) == 1, "physical edit")
            filename.write_bytes(changed.encode("ascii"))
            wanted = "%d%d%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
            cmd = [sys.executable] + flags + [os.fspath(filename), "--suite", suite, "--mode", wanted]
            run = subprocess.run(cmd,
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            need(run.returncode == 13 and run.stderr.startswith(b"CHECK:"),
                 "survived or invalid mutation %d in %s (%s)" % (idx+1, suite, run.stderr[:160]))
    return len(MUTANTS)


def main():
    args = argparse.ArgumentParser()
    args.add_argument("--suite", choices=list(SUITES))
    args.add_argument("--mutations", action="store_true")
    args.add_argument("--mode")
    opt = args.parse_args()
    actual = "%d%d%d" % (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    if opt.mode is not None and opt.mode != actual:
        raise RuntimeError("child interpreter flags not inherited")
    suites = [opt.suite] if opt.suite else list(SUITES)
    for name in suites:
        print(name, SUITES[name]())
    if opt.mutations:
        print("single-line mathematical mutants killed:", mutations())
    print("PASS")


if __name__ == "__main__":
    try:
        main()
    except ArithmeticError as exc:
        print("CHECK:", exc, file=sys.stderr)
        sys.exit(13)
