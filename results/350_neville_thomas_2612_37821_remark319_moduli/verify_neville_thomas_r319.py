"""Exact integer verifier for Neville-Thomas Remark 3.19 (arXiv:2612.37821v1).
Python 3.9+ stdlib only. Zero floats, zero bare assert, pure ASCII, LF.
Verifies exact Leibniz determinants, companion polynomials, weighted FZ
mutations, integral and modular signed braid congruences, rank-3 and rank-4
exhaustive boxes (125 + 729 initial states, 19,746 FZ moves, 29,160 proper
endpoints), witnesses for weights 1..21, heterogeneous pairwise-coprime D
tuples, and 14 directed true-source physical mutants at intended check gates.
"""
import collections
import functools
import itertools
from fractions import Fraction
import math
import os
import subprocess
import sys
import tempfile


def check(ok, tag):
    if not ok:
        raise ValueError("CHECK:" + tag)


def eq(x, y, tag):
    check(x == y, tag)


def idiv(a, b):
    return divmod(a, b)[0]


def pack(a):
    return tuple(tuple(row) for row in a)


def mat(n, fn):
    return tuple(tuple(fn(i, j) for j in range(n)) for i in range(n))


def skew(n, upper_vals):
    u = dict(zip(itertools.combinations(range(n), 2), upper_vals))
    return mat(n, lambda i, j: u[i, j] if i < j else (-u[j, i] if i > j else 0))


def upper(a):
    return tuple(a[i][j] for i, j in itertools.combinations(range(len(a)), 2))


def ordmat(a, p):
    return tuple(tuple(a[i][j] for j in p) for i in p)


def comp(c):
    return mat(len(c), lambda i, j: -c[i][j] if i < j else int(i == j))


def sym(c):
    return mat(len(c), lambda i, j: 2 if i == j else c[min(i, j)][max(i, j)])


def dot(a, b):
    return pack([[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a])


def con(p, a):
    return dot(dot(p, a), tuple(zip(*p)))


def red(a, m):
    return a if not m else pack([[x % m for x in row] for row in a])


def weight(c, D):
    return mat(len(c), lambda i, j: c[i][j] * D[j])


def fz(B, k):
    def val(i, j):
        if k in (i, j):
            return -B[i][j]
        x, y = B[i][k], B[k][j]
        return B[i][j] + max(x, 0) * max(y, 0) - max(-x, 0) * max(-y, 0)

    return mat(len(B), val)


def qmut(c, k, d):
    def val(i, j):
        if k in (i, j):
            return -c[i][j]
        x, y = c[i][k], c[k][j]
        return c[i][j] + d * ((x > 0) - (x < 0)) * max(x * y, 0)

    return mat(len(c), val)


@functools.lru_cache(None)
def perms(n):
    return [
        (p, pow(-1, sum(p[i] > p[j] for i in range(n) for j in range(i + 1, n))))
        for p in itertools.permutations(range(n))
    ]


def det(a):
    return sum(s * math.prod(a[i][j] for i, j in enumerate(p)) for p, s in perms(len(a)))


@functools.lru_cache(None)
def terms(n):
    out = []
    for p, s in perms(n):
        fac = []
        fixed = up = 0
        for i, j in enumerate(p):
            if i == j:
                fixed += 1
            elif i < j:
                up += 1
                fac.append((i, j))
            else:
                s = -s
                fac.append((j, i))
        out.append(
            (fac, [(up + h, s * math.comb(fixed, h) * pow(-1, fixed - h)) for h in range(fixed + 1)])
        )
    return out


@functools.lru_cache(maxsize=65536)
def poly(u):
    n = len(u)
    z = [0] * (n + 1)
    for fac, ex in terms(n):
        a = math.prod(u[i][j] for i, j in fac)
        for f, b in ex:
            z[f] += a * b
    return tuple(z)


def ev(f, t):
    return sum(a * pow(t, i) for i, a in enumerate(f))


def diff(g, f):
    return tuple(b - a for a, b in zip(f, g))


def atmat(u, t):
    return det(mat(len(u), lambda i, j: t * u[i][j] - u[j][i]))


def endpoints(c, k):
    n = len(c)
    row = c[k]
    for j in range(k, n):
        if all((v >= 0 if k < h <= j else v <= 0) for h, v in enumerate(row)):
            yield ("+", j)
    for j in range(0, k + 1):
        if all((v <= 0 if j <= h < k else v >= 0) for h, v in enumerate(row)):
            yield ("-", j)


def moved(n, k, j):
    o = list(range(n))
    o.insert(j, o.pop(k))
    return tuple(o)


def signs(a, e):
    return mat(len(a), lambda i, j: e[i] * e[j] * a[i][j])


def word(u, k, j, sgn, m):
    a = red(u, m)
    n = len(u)
    for r in (range(k, j) if sgn == "+" else range(k - 1, j - 1, -1)):
        v = a[r][r + 1]
        block = ((-v, 1), (1, 0)) if sgn == "+" else ((0, 1), (1, -v))
        p = mat(
            n,
            lambda i, h: block[i - r][h - r] if r <= i <= r + 1 and r <= h <= r + 1 else int(i == h),
        )
        a = red(con(p, a), m)
    return red(signs(a, [-1 if h == j else 1 for h in range(n)]), m)


def cubic(x, z, y):
    return x * x + z * z + y * y + x * y * z


def predicted_def(d, h, z):
    return (d - 1) * h * (d * h + 2 * z)


def sharp3(d):
    return (d - 1) * math.gcd(d, 2)


def mrow(S, c, k):
    n = len(c)
    p = mat(n, lambda i, j: -1 if i == j == k else (int(i == j) if j != k else max(c[i][k], 0)))
    return con(p, S)


def residues(f):
    return tuple(ev(f, t) % 4 for t in (0, 1, -1, 2))


def frozen_tests():
    E = skew(4, (1, 1, 0, 0, 1, 1))
    k = 1
    u = comp(E)
    a = qmut(E, k, 2)
    eq(upper(u), (-1, -1, 0, 0, -1, -1), "comp-sign")
    eq(weight(a, (1, 2, 3, 5)), fz(weight(E, (1, 2, 3, 5)), k), "weighted")
    ep = list(endpoints(E, k))
    eq(ep, [("+", 3), ("-", 0)], "direction")
    lp, rm = moved(4, k, 0), moved(4, k, 3)
    eq(upper(comp(ordmat(a, lp))), (-1, 0, 1, -1, -2, -1), "left")
    eq(upper(comp(ordmat(a, rm))), (-1, -2, 1, -1, 0, -1), "right")
    eq(poly(u), (1, 0, -2, 0, 1), "poly-diamond")
    eq(poly(comp(ordmat(a, rm))), (1, 3, -8, 3, 1), "poly-post")
    wrong = skew(4, tuple(-v for v in (-1, -2, 1, -1, 0, 1)))
    check(poly(comp(wrong)) != poly(comp(ordmat(a, rm))), "detect-printed-tuple")
    tri = skew(3, (1, 1, 1))
    path = skew(3, (1, 0, 1))
    eq((det(sym(tri)), det(sym(skew(3, (-1, -1, -1))))), (4, 0), "HM-sign")
    R = mrow(sym(tri), tri, 1)
    eq(R[0][1], -3, "M-ik")
    eq((cubic(1, 1, 1), cubic(1, 1, 1) + predicted_def(2, 1, 1)), (4, 8), "transitive")
    eq(sharp3(4), 6, "even-index")
    eq(residues(poly(u)), (1, 0, 0, 1), "residue")
    eq(ev(poly(comp(ordmat(E, lp))), 2), 7, "perm-point")
    frozen = ev(poly(comp(qmut(E, k, 1))), 2)
    eq(frozen, 15, "frozen-point")
    b = weight(path, (1, 2, 3))
    bp = fz(b, k)

    def ds(x):
        return det(mat(3, lambda i, j: x[i][j] + x[j][i]))

    eq((ds(b), ds(bp)), (0, 8), "false-congruence")
    for m in (0, 2, 3, 4, 6, 8, 9):
        for s, j in ep:
            got = word(u, k, j, s, m)
            want = red(comp(ordmat(qmut(E, k, 1), moved(4, k, j))), m)
            eq(got, want, "braid")
    half = Fraction(1, 2)
    r = skew(3, (half, 0, half))
    eq((det(sym(r)), det(sym(qmut(r, 1, 2)))), (7, Fraction(27, 4)), "nonintegral-domain")
    eq(word(comp(path), 0, 0, "-", 0), comp(qmut(path, 0, 1)), "final-flip")


def witnesses():
    frozen_tests()
    diamond = skew(4, (1, 1, 0, 0, 1, 1))
    f0 = poly(comp(diamond))
    for d in range(1, 22):
        x = qmut(diamond, 1, d)
        for s, j in endpoints(diamond, 1):
            g = poly(comp(ordmat(x, moved(4, 1, j))))
            eq(diff(g, f0), (0, d * d - 1, -2 * (d * d - 1), d * d - 1, 0), "diamond-def")
            eq(ev(g, 2) - ev(f0, 2), 2 * (d * d - 1), "point-diamond")
        for z in (-5, -1, 0, 1, 4):
            for a, b in ((1, 1), (2, 3), (3, 2)):
                c = skew(3, (a, z, b))
                u = comp(c)
                p = poly(u)
                mm = cubic(a, z, b)
                eq(p, (-1, 3 - mm, mm - 3, 1), "cubic-full")
                for s, j in endpoints(c, 1):
                    g = poly(comp(ordmat(qmut(c, 1, d), moved(3, 1, j))))
                    h = predicted_def(d, a * b, z)
                    eq(diff(g, p), (0, -h, h, 0), "cubic-def")
        c = skew(3, (1, 0, 1))
        cp = qmut(c, 1, d)
        eq(math.gcd(d * (d - 1), d * d - 1), d - 1, "g4")
        eq(math.gcd(d * (d - 1), (d + 2) * (d - 1)), sharp3(d), "g3")
        for A, expected in ((c, [2]), (cp, [2 + d * d - d, 2 + d * d + d])):
            vals = collections.Counter()
            for p, _ in perms(3):
                for e in itertools.product((-1, 1), repeat=3):
                    vals[poly(comp(ordmat(signs(A, e), p)))[2] + 3] += 1
            eq(set(vals), set(expected), "signed-perms")
            eq(set(vals.values()), {idiv(48, len(set(expected)))}, "signed-multiplicity")
    nd = {3: 0, 4: 0}
    for n in (3, 4):
        for D in itertools.product(range(1, 11), repeat=n):
            if any(math.gcd(a, b) > 1 for a, b in itertools.combinations(D, 2)):
                continue
            g = math.gcd(*(d - 1 for d in D))
            gcds = [math.gcd(d * (d - 1), (d + 2) * (d - 1) if n == 3 else d * d - 1) for d in D]
            goal = g * (2 if n == 3 and any(d % 2 == 0 for d in D) else 1)
            eq(math.gcd(*gcds), goal, "fixed-D-gcd")
            base = skew(n, (1, 0, 1) if n == 3 else (1, 1, 0, 0, 1, 1))
            for k in range(n):
                eq(fz(weight(base, D), k), weight(qmut(base, k, D[k]), D), "heterogeneous-D")
            nd[n] += 1
    print("HETEROGENEOUS_COPRIME_D", sorted(nd.items()))


def box(n, limit):
    weights = (1, 2, 3, 4, 5, 7)
    moduli = (2, 3, 4, 6)
    stat = collections.Counter()
    gs = {d: 0 for d in weights}
    for vec in itertools.product(range(-limit, limit + 1), repeat=idiv(n * (n - 1), 2)):
        c = skew(n, vec)
        u = comp(c)
        f = poly(u)
        S = sym(c)
        ds = det(S)
        r = residues(f)
        for t in (-1, 0, 1, 2, n + 1):
            eq(ev(f, t), atmat(u, t), "scalar-vs-coeff")
        eq(r[2], (pow(-1, n) * ds) % 4, "HM-eval")
        eq(ev(f, 1), det(c), "pf-eval")
        eq((ev(f, 1) % 2 - 2 * sum(i * v for i, v in enumerate(f))) % 4, r[2], "mod2-recovery")
        stat["C"] += 1
        for p, _ in perms(n):
            oo = ordmat(c, p)
            s = residues(poly(comp(oo)))
            eq(s[:3], r[:3], "reorder")
            if n == 3:
                eq(s[3], r[3], "reorder3")
            stat["all-reorder"] += 1
        for k in range(n):
            ep = list(endpoints(c, k))
            cs = qmut(c, k, 1)
            ms = mrow(S, c, k)
            for i in range(n):
                if i != k:
                    eq(ms[i][k], -S[i][k] - 2 * max(0, c[i][k]), "M-ik")
                    for j in range(n):
                        if j != i and j != k:
                            x, y = c[i][k], c[k][j]
                            a = max(x, 0) * y + max(-y, 0) * x
                            b = x * y if min(x, y) > 0 else (-x * y if max(x, y) < 0 else 0)
                            eq(a, b, "integer-signs")
            for s, j in ep:
                o = moved(n, k, j)
                ordinary = comp(ordmat(cs, o))
                eq(word(u, k, j, s, 0), ordinary, "word-Z")
                for m in moduli:
                    eq(word(u, k, j, s, m), red(ordinary, m), "word-mod")
                    stat["ring-words"] += 1
            for d in weights:
                D = [1] * n
                D[k] = d
                cp = qmut(c, k, d)
                sp = sym(cp)
                bp = fz(weight(c, D), k)
                eq(weight(cp, D), bp, "FZ-quotient")
                eq(det(sp) % 4, ds % 4, "det-mod4")
                if d % 2:
                    check(
                        all(
                            (ms[i][j] - sp[i][j]) % (4 if i == j else 2) == 0
                            for i in range(n) for j in range(n)
                        ),
                        "mod-four-lemma",
                    )
                fixed = poly(comp(cp))
                rr = residues(fixed)
                eq(ev(fixed, 1), ev(f, 1), "det-exact")
                eq(rr[:3], r[:3], "arbitrary-point")
                if n == 3:
                    eq(rr[3], r[3], "n3-arbitrary2")
                stat["FZ-moves"] += 1
                for s, j in ep:
                    o = moved(n, k, j)
                    v = comp(ordmat(cp, o))
                    g = poly(v)
                    delta = diff(g, f)
                    gs[d] = math.gcd(gs[d], *delta)
                    if d == 1:
                        eq(v, comp(ordmat(cs, o)), "unweighted")
                    else:
                        eq(red(v, d - 1), red(comp(ordmat(cs, o)), d - 1), "weighted-braid-red")
                    if d % 2 or n == 3:
                        eq(ev(g, 2) % 4, ev(f, 2) % 4, "proper2")
                    if n == 3:
                        ins = [i for i in range(n) if c[i][k] > 0]
                        outs = [h for h in range(n) if c[k][h] > 0]
                        h = z = 0
                        if ins and outs:
                            i, ell = ins[0], outs[0]
                            h = c[i][k] * c[k][ell]
                            z = c[i][ell]
                        v0 = predicted_def(d, h, z)
                        eq(delta, (0, -v0, v0, 0), "all-proper-rank3")
                    stat["proper-endpoints"] += 1
    for d, x in gs.items():
        eq(x, sharp3(d) if n == 3 else d - 1, "observed-gcd")
    print("BOX", n, limit, sorted(stat.items()), sorted(gs.items()))


MUTANTS = (
    ("comp-sign", "-c[i][j] if i < j", "c[i][j] if i < j"),
    ("weighted", "c[i][j] + d * ((x > 0)", "c[i][j] + 1 * ((x > 0)"),
    ("direction", 'yield ("+", j)', 'yield ("-", j)'),
    ("right", "(-1, -2, 1, -1, 0, -1)", "(-1, -2, 1, -1, 0, 1)"),
    ("poly-diamond", "fixed += 1", "fixed += 0"),
    ("poly-post", "(1, 3, -8, 3, 1)", "(1, 3, -2, 3, 1)"),
    ("HM-sign", "2 if i == j else c[min(i, j)]", "2 if i == j else -c[min(i, j)]"),
    ("M-ik", "else max(c[i][k], 0)", "else max(-c[i][k], 0)"),
    ("transitive", "d * h + 2 * z", "d * h - 2 * z"),
    ("even-index", "(d - 1) * math.gcd(d, 2)", "(d - 1)"),
    ("perm-point", "ev(poly(comp(ordmat(E, lp))), 2)", "ev(poly(comp(E)), 2)"),
    ("false-congruence", "(ds(b), ds(bp))", "(ds(b), ds(b))"),
    ("braid", "((-v, 1), (1, 0))", "((v, 1), (1, 0))"),
    ("braid", "-1 if h == j else 1", "1 if h == j else 1"),
)


def run_mutants():
    src = open(__file__, "r", encoding="ascii").read()
    sep = chr(10) + "MUTANTS = ("
    head, tail = src.split(sep, 1)
    killed = 0
    for tag, old, new in MUTANTS:
        eq(head.count(old), 1, "mutation-unique:" + tag)
        patched = head.replace(old, new, 1) + sep + tail
        fd, path = tempfile.mkstemp(prefix="nt_mut_", suffix=".py")
        os.close(fd)
        try:
            with open(path, "w", encoding="ascii", newline=chr(10)) as fh:
                fh.write(patched)
            flags = ["-B", "-S", "-O"] if not __debug__ else ["-B", "-S"]
            proc = subprocess.run(
                [sys.executable] + flags + [path, "--probe"],
                capture_output=True,
                text=True,
                timeout=30,
            )
            check(
                proc.returncode != 0
                and proc.stderr.rstrip().endswith("ValueError: CHECK:" + tag),
                "wrong-rejection:" + tag,
            )
            killed += 1
        finally:
            if os.path.exists(path):
                os.remove(path)
    print("PHYSICAL_MUTANTS_KILLED", killed, "OF", len(MUTANTS))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--probe" in sys.argv[1:]:
        frozen_tests()
        return
    witnesses()
    box(3, 2)
    box(4, 1)
    run_mutants()
    print("PASS: NEVILLE_THOMAS_REMARK_3_19_VERIFIED")


if __name__ == "__main__":
    main()
