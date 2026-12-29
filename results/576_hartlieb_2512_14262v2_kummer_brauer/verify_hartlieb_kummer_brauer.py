"""Exact finite certificates. See the accompanying proof for the infinite family and the disk filling."""
import ast
import itertools
import math
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def need(ok, tag):
    if not ok:
        raise Bad(tag)


def unit(n, k):
    return [int(i == k) for i in range(n)]


def sub(x, y):
    return [a - b for a, b in zip(x, y)]


def right(v, i):
    w = v[:]
    w[i], w[i + 1] = w[i + 1], w[i]
    return w


def snf(rows):
    # Elementary row and column operations. Forced strict remainders shrink the pivot.
    a = [r[:] for r in rows]
    if not a:
        return []
    h, w = len(a), len(a[0])
    diag = []
    for k in range(min(h, w)):
        f = next(((i, j) for i in range(k, h) for j in range(k, w) if a[i][j]), None)
        if f is None:
            break
        i, j = f
        a[k], a[i] = a[i], a[k]
        for row in a:
            row[k], row[j] = row[j], row[k]
        while True:
            p = a[k][k]
            i = next((s for s in range(k + 1, h) if a[s][k]), None)
            if i is not None:
                q = a[i][k] // p
                a[i] = [x - q * y for x, y in zip(a[i], a[k])]
                if a[i][k]:
                    a[k], a[i] = a[i], a[k]
                continue
            j = next((s for s in range(k + 1, w) if a[k][s]), None)
            if j is not None:
                q = a[k][j] // p
                for row in a:
                    row[j] -= q * row[k]
                if a[k][j]:
                    for row in a:
                        row[k], row[j] = row[j], row[k]
                continue
            i = next((r for r in range(k + 1, h) if any(x % p for x in a[r][k + 1:])), None)
            if i is None:
                break
            a[k] = [x + y for x, y in zip(a[k], a[i])]
        diag.append(abs(a[k][k]))
    need(all(b % a == 0 for a, b in zip(diag, diag[1:])), "Smith chain")
    return diag


def coxeter_words(n):
    r = n - 1
    for i in range(r):
        yield [i, i]
    for i, j in itertools.combinations(range(r), 2):
        yield [i, j] * (3 if j == i + 1 else 2)


def roots(n):
    return [sub(unit(n, j), unit(n, n - 1)) for j in range(n - 1)]


def foxrow(vec, word, n):
    r = n - 1
    c = [0] * (r * r)
    v = vec[:]
    for i in word:
        for k in range(r):
            c[i * r + k] += v[k]
        v = right(v, i)
    need(v == vec, "relator closes")
    return c


def boundary(row, n):
    r = n - 1
    d = [0] * n
    for i in range(r):
        v = row[i * r:(i + 1) * r]
        v = v + [-sum(v)]
        w = sub(right(v, i), v)
        d = [x + y for x, y in zip(d, w)]
    return d


def twisted(n):
    r = n - 1
    b = roots(n)
    one = [sub(right(v, i), v)[:-1] for i in range(r) for v in b]
    d1 = snf(one)
    need(d1 == [1] * r, "augmentation coinvariants")
    rel = [foxrow(v, word, n) for word in coxeter_words(n) for v in b]
    need(all(not any(boundary(c, n)) for c in rel), "d1 d2")
    d2 = snf(rel)
    need(len(d2) == r * r - r, "mixed free rank")
    tors = [x for x in d2 if x != 1]
    need(tors == ([2] if n == 4 else []), "mixed Smith")
    if n == 4:
        # Lift the torus of two commuting transpositions with coefficient e_3.
        a = unit(4, 2)
        tpart = sub(a, right(a, 2))
        upart = sub(right(a, 0), a)
        need(tpart == [0, 0, 1, -1] and not any(upart), "connecting bar chain")
        tor = tpart[:-1] + [0] * (r * (r - 1))
        need(not any(boundary(tor, n)), "torus is a cycle")
        filled = snf(rel + [tor])
        need(filled == [1] * (r * r - r), "mixed torus generates")
    return tors


def multiply_clifford(a, b):
    # Positive Euclidean generators. A mask denotes an increasing Clifford monomial.
    c = {}
    for i, x in a.items():
        for j, y in b.items():
            flips = sum(1 for s in range(6) for t in range(s) if (i >> s) & (j >> t) & 1)
            k = i ^ j
            c[k] = c.get(k, 0) + (-1 if flips % 2 else 1) * x * y
    return {k: v for k, v in c.items() if v}


def spin_cert():
    ts = [{1 << i: 1, 1 << (i + 1): -1} for i in range(5)]
    mul = multiply_clifford
    for i, x in enumerate(ts):
        need(mul(x, x) == {0: 2}, "spin square")
        for j in range(i + 1, len(ts)):
            y = ts[j]
            lhs, rhs = mul(x, y), mul(y, x)
            if j == i + 1:
                need(mul(lhs, x) == mul(rhs, y), "spin braid")
            else:
                need(lhs and lhs == {k: -v for k, v in rhs.items()}, "disjoint spin lifts")


def afprod(x, y):
    # (a,p)(b,q)=(a+p.b,pq) for permutations represented by images.
    a, p = x
    b, q = y
    c = list(a)
    for i in range(len(p)):
        c[p[i]] += b[i]
    return tuple(c), tuple(p[q[i]] for i in range(len(p)))


def affine_check(n):
    ident = tuple(range(n))
    zero = (0,) * n
    t = zero, tuple(right(list(ident), 0))
    u = zero, tuple(right(list(ident), 2))
    bv = tuple(sub(unit(n, 2), unit(n, 3))), ident
    x = tuple(sub(unit(n, 0), unit(n, 2))), ident
    need(afprod(t, t) == (zero, ident), "reflection order")
    need(afprod(u, t) == afprod(t, u), "commuting disjoint swaps")
    need(afprod(bv, t) == afprod(t, bv), "fixed translation")
    need(afprod(x, t) != afprod(t, x), "noncentral translation control")
    need(afprod(afprod(t, x), t)[0] == tuple(sub(unit(n, 1), unit(n, 2))), "root conjugation")


def supports(m):
    indices = list(itertools.product(range(1, m), range(4)))
    hist = [0, 0, 0, 0]
    for (i, a), (j, b) in itertools.combinations(indices, 2):
        support = sorted({0, i, j})
        hist[len(support)] += 1
        tr = support + [s for s in range(m) if s not in support]
        need(tr.index(i) in (1, 2) and tr.index(j) in (1, 2), "three-point support")
        need((tr.index(i), a) != (tr.index(j), b), "wedge basis")
    need(hist[2] == (m - 1) * 6, "two-point count")
    need(hist[3] == math.comb(m - 1, 2) * 16, "three-point count")


def lattice(m):
    mat = [[0] * 7 for _ in range(7)]
    for k in (0, 2, 4):
        mat[k][k + 1] = mat[k + 1][k] = 1
    mat[6][6] = -2 * m
    need(snf(mat) == [1] * 6 + [2 * m], "Beauville discriminant")


def validate():
    need(snf([[2, 0], [0, 3]]) == [1, 6], "coprime Smith")
    need(snf([[4, 2], [6, 4]]) == [2, 2], "Smith remainder")
    need(snf([[0, -8], [0, 0]]) == [8], "rectangular sign")
    need(snf([[0], [0]]) == [], "all-zero Smith")
    spin_cert()
    for m in range(3, 7):
        twisted(m)
    for m in range(3, 25):
        supports(m)
        lattice(m)
        if m >= 4:
            affine_check(m)
    hist = [6 if m == 6 else math.gcd(8, m) for m in range(3, 17)]
    need(hist == [1, 4, 1, 6, 1, 8, 1, 2, 1, 4, 1, 2, 1, 8], "published bounds")
    return "OK: Fox/Smith m=3..6; mixed S4 generator; spin S6; support and lattice m=3..24"


# Mutation specifications are isolated from the executable core.
MUTATIONS = [
    ("int(i == k)", "int(i != k)"),
    ("w[i + 1], w[i]", "w[i], w[i + 1]"),
    ("c[p[i]] += b[i]", "c[i] += b[i]"),
    ("tuple(p[q[i]] for i", "tuple(p[i] for i"),
    ("[i, i]", "[i]"),
    ("3 if j == i + 1 else 2", "2 if j == i + 1 else 3"),
    ("v = vec[:]", "v = [0] * len(vec)"),
    ("c[i * r + k] += v[k]", "c[i * r + k] += 2 * v[k]"),
    ("unit(n, n - 1)) for j", "unit(n, 0)) for j"),
    ("v = v + [-sum(v)]", "v = v + [sum(v)]"),
    ("if n == 4 else []", "if n == 5 else []"),
    ("a = unit(4, 2)", "a = unit(4, 0)"),
    ("tpart = sub(a, right(a, 2))", "tpart = sub(right(a, 2), a)"),
    ("upart = sub(right(a, 0), a)", "upart = sub(right(a, 2), a)"),
    ("rel + [tor]", "rel + [[2 * x for x in tor]]"),
    ("r * r - r, \"mixed free", "r * r + r, \"mixed free"),
    ("k = i ^ j", "k = i | j"),
    ("if flips % 2 else 1", "if not flips % 2 else 1"),
    ("(i >> s) & (j >> t)", "(i >> t) & (j >> t)"),
    ("1 << (i + 1): -1", "1 << (i + 1): -2"),
    ("lhs == {k: -v", "lhs == {k: v"),
    ("range(1, m), range(4)", "range(1, m), range(3)"),
    ("sorted({0, i, j})", "sorted({i, j})"),
    ("(m - 1) * 6", "(m - 1) * 5"),
    ("2) * 16", "2) * 15"),
    ("mat[6][6] = -2 * m", "mat[6][6] = -m"),
    ("for k in (0, 2, 4)", "for k in (0, 2)"),
    ("6 if m == 6 else math.gcd", "2 if m == 6 else math.gcd"),
    ("math.gcd(8, m)", "math.gcd(4, m)"),
    ("diag.append(abs(a[k][k]))", "diag.append(a[k][k])"),
    ("if any(x % p for x", "if any(False for x"),
    ("== [2, 2], \"Smith remainder", "== [1, 4], \"Smith remainder"),
]


def mutate():
    data = Path(__file__).read_bytes()
    need(data.isascii() and b"\r" not in data and b"\x00" not in data, "source encoding")
    need(max(map(len, data.splitlines())) <= 115, "width")
    tree = ast.parse(data)
    need(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "integer code")
    need(not any(isinstance(n, ast.Constant) and type(n.value) in (float, complex) for n in ast.walk(tree)),
         "no inexact constants")
    src = data.decode("ascii")
    split = "\n# Mutation specifications"
    head, tail = src.split(split, 1)
    need(len(MUTATIONS) >= 25, "mutation count")
    with tempfile.TemporaryDirectory() as d:
        for i, (a, b) in enumerate(MUTATIONS, 1):
            need(head.count(a) == 1 and "\n" not in a + b, "mutation locator " + str(i))
            physical = Path(d, "mutant_%02d.py" % i)
            physical.write_bytes((head.replace(a, b, 1) + split + tail).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            res = subprocess.run(cmd + [str(physical)], capture_output=True, timeout=35, check=False)
            need(res.returncode == 47 and not res.stderr and res.stdout.startswith(b"FAIL: "), "mutant " + str(i))
    return "OK: %d/%d physical one-line mutants killed (exit 47; stderr empty)" % ((len(MUTATIONS),) * 2)


def main():
    try:
        print(validate())
        if sys.argv[1:] == ["--mutate"]:
            print(mutate())
        else:
            need(not sys.argv[1:], "arguments")
    except Bad as e:
        print("FAIL: " + str(e))
        return 47
    return 0


if __name__ == "__main__":
    sys.exit(main())
