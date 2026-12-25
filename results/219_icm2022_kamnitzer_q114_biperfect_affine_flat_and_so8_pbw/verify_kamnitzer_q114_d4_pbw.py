"""Independent exact verifier for ICM 2022 Kamnitzer Q1.14 D_4 hyperbolic PBW certificate."""
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def rootsys():
    v = ((1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1))
    names = ("1", "2", "3", "4", "12", "23", "24", "123", "124", "234", "1234", "12234")
    wt = [tuple(w.count(str(j)) for j in range(1, 5)) for w in names]
    mats = []
    for coeff in wt:
        val = tuple(sum(a * r[i] for a, r in zip(coeff, v)) for i in range(4))
        i, j = [k for k, a in enumerate(val) if a]
        if val[j] == -1:
            mat = {(i, j): 1, (4 + j, 4 + i): -1}
        else:
            mat = {(i, 4 + j): 1, (j, 4 + i): -1}
        mats.append(mat)
    return wt, mats


WT, MAT = rootsys()
ORDER = (0, 2, 3, 1, 9, 5, 6, 7, 8, 4, 10, 11)
POS = {t: j for j, t in enumerate(ORDER)}


def mult(a, b):
    c = Counter()
    for (i, k), x in a.items():
        for (h, j), y in b.items():
            if k == h:
                c[i, j] += x * y
    return c


def bracket(a, b):
    c = mult(a, b)
    c.subtract(mult(b, a))
    return {p: x for p, x in c.items() if x}


@lru_cache(None)
def structure(i, j):
    c = bracket(MAT[i], MAT[j])
    if not c:
        return -1, 0
    w = tuple(x + y for x, y in zip(WT[i], WT[j]))
    k = WT.index(w)
    h = next(p for p, x in MAT[k].items() if x == 1)
    sign = c[h]
    ck(c == {p: sign * v for p, v in MAT[k].items()}, "Root bracket")
    return k, sign


@lru_cache(None)
def words(w, low=0):
    if not any(w):
        return ((),)
    terms = []
    for i in range(low, len(WT)):
        d = tuple(a - b for a, b in zip(w, WT[i]))
        if min(d) >= 0:
            terms.extend((i,) + t for t in words(d, i))
    return tuple(tuple(sorted(t, key=POS.get)) for t in terms)


@lru_cache(None)
def normal(word):
    for k in range(len(word) - 1):
        a, b = word[k:k + 2]
        if POS[a] > POS[b]:
            h, s = structure(a, b)
            pre, post = word[:k], word[k + 2:]
            d = Counter(dict(normal(pre + (b, a) + post)))
            if s:
                for u, c in normal(pre + (h,) + post):
                    d[u] += s * c
            return tuple((u, c) for u, c in d.items() if c)
    return ((word, 1),)


def insertword(w, ops, right):
    return w + ops if right else ops + w


def rows(w, ops, right):
    ww = words(w)
    d = tuple(a - sum(WT[i][k] for i in ops) for k, a in enumerate(w))
    idx = {u: i for i, u in enumerate(ww)}
    return [{idx[u]: v for u, v in normal(insertword(t, ops, right))} for t in words(d)]


def rank(rr):
    basis = {}
    for z in rr:
        a = {k: v for k, v in z.items() if v}
        while a:
            k = min(a)
            if k not in basis:
                basis[k] = a
                break
            b = basis[k]
            x, y = a[k], b[k]
            a = {i: y * a.get(i, 0) - x * b.get(i, 0) for i in set(a) | set(b)}
            g = math.gcd(*a.values())
            a = {i: divmod(c, g)[0] for i, c in a.items() if c}
    return len(basis)


def expterms():
    b = [(1, (1, 1, 10, 10)), (-2, (1, 4, 9, 10)), (2, (1, 5, 8, 10)),
         (2, (1, 6, 7, 10)), (-4, (1, 7, 8, 9)), (1, (4, 4, 9, 9)),
         (-4, (4, 5, 6, 10)), (2, (4, 5, 8, 9)), (2, (4, 6, 7, 9)),
         (1, (5, 5, 8, 8)), (-2, (5, 6, 7, 8)), (1, (6, 6, 7, 7))]
    v = [(1, (1, 4, 9, 10)), (1, (1, 7, 8, 9)), (1, (1, 10, 11)),
         (1, (4, 5, 6, 10)), (1, (4, 9, 11)), (1, (5, 6, 7, 8)),
         (1, (5, 8, 11)), (1, (6, 7, 11)), (1, (11, 11))]
    return b, v


def convert(coeff):
    return {
        tuple(sorted(u, key=POS.get)): c * math.prod(math.factorial(m) for m in Counter(u).values())
        for c, u in coeff
    }


def polyeval(mat, w, vec):
    ww = words(w)
    return [sum(c * vec.get(ww[k], 0) for k, c in row.items()) for row in mat]


def verify_core():
    w = (2, 4, 2, 2)
    dim = len(words(w))
    ck(dim == 108, "Weight dimension")
    for i, j in itertools.permutations(range(4), 2):
        first = bracket(MAT[i], MAT[j])
        adjacent = 1 in (i, j)
        ck(bool(first) == adjacent and not bracket(MAT[i], first), "Serre")
    for a in range(4):
        for b in range(4):
            for u in words((1, 2, 1, 1)):
                l, r = Counter(), Counter()
                for t, c in normal((a,) + u):
                    for h, e in normal(t + (b,)):
                        l[h] += c * e
                for t, c in normal(u + (b,)):
                    for h, e in normal((a,) + t):
                        r[h] += c * e
                ck({k: v for k, v in l.items() if v} == {k: v for k, v in r.items() if v}, "Biaction")
    a, b = (rows(w, (1, 1), t) for t in (False, True))
    outer = [row for i in (0, 2, 3) for t in (False, True) for row in rows(w, (i,), t)]
    out = [dim - rank(v) for v in (a, b, a + b, outer)]
    ck(out == [71, 71, 35, 2], "PBW rational kernel ranks")
    ck(dim - out[0] - out[1] + out[2] == 1, "Unique high-order label")
    ck(dict(normal((1, 0))).get((4,)) == -1, "PBW commutator sign")
    b_terms, v_terms = expterms()
    for coeff, depth in zip((b_terms, v_terms), (2, 1)):
        vec = convert(coeff)
        ck(not any(polyeval(outer, w, vec)), "Outer derivatives vanish")
        for right in (False, True):
            ck(any(polyeval(rows(w, (1,) * depth, right), w, vec)), "Nonzero central derivative")
            ck(not any(polyeval(rows(w, (1,) * (depth + 1), right), w, vec)), "Higher derivative vanishes")
    lin = [(2, (11,)), (1, (1, 10)), (1, (4, 9)), (1, (5, 8)), (1, (6, 7))]
    sq = Counter()
    for c1, m1 in lin:
        for c2, m2 in lin:
            sq[tuple(sorted(m1 + m2))] += c1 * c2
    lhs = Counter()
    for c, m in b_terms:
        lhs[tuple(sorted(m))] += c
    for c, m in v_terms:
        lhs[tuple(sorted(m))] += 4 * c
    ck({k: v for k, v in lhs.items() if v} == {k: v for k, v in sq.items() if v}, "Square identity b0+4v")
    return out


def mutations():
    return [
        ("if val[j] == -1:", "if val[j] == 1:"),
        ("c.subtract(mult(b, a))", "c.update(mult(b, a))"),
        ("d[u] += s * c", "d[u] += 2 * s * c"),
        ("w + ops if right", "ops + w if right"),
        ("dim - rank(v)", "dim + rank(v)"),
        ("lhs[tuple(sorted(m))] += 4 * c", "lhs[tuple(sorted(m))] += 3 * c"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--probe" in sys.argv:
        try:
            verify_core()
        except Bad:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    out = verify_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    front, tail = src.split("def mutations():", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(os.path.join(tmp, "mut.py"))
        for old, new in mutations():
            ck(front.count(old) == 1, "Mutation site " + old)
            path.write_bytes((front.replace(old, new) + "def mutations():" + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if not __debug__ else []) + [str(path), "--probe"]
            r = subprocess.run(args, capture_output=True, timeout=60)
            ck((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""), "Mutant " + old)
            killed += 1
    print("Kamnitzer Q1.14 D4 kernels:", out, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
