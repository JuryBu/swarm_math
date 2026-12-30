"""Offline certificates for the projected nilpotent planes over C."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from pathlib import Path
import ast
import os
import subprocess
import sys
import tempfile


class CertificateFailure(ValueError):
    pass


def ck(condition, label):
    if not condition:
        raise CertificateFailure(label)


def clean(m):
    return {k: v for k, v in m.items() if v}


def plus(*ms):
    a = {}
    for m in ms:
        for k, v in m.items():
            a[k] = a.get(k, 0) + v
    return clean(a)


def sc(s, m):
    return clean({k: s * v for k, v in m.items()})


def mul(a, b):
    c = {}
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            if j == k:
                c[i, l] = c.get((i, l), 0) + x * y
    return clean(c)


def comm(a, b):
    return plus(mul(a, b), sc(-1, mul(b, a)))


def tr(a):
    return {(j, i): v for (i, j), v in a.items()}


def dot(a, b):
    return sum(v * b.get(k, 0) for k, v in a.items())


PAIR = (4, 5, 6, 7, 0, 1, 2, 3, 8)


def wedge(i, j):
    return plus({(i, PAIR[j]): 1}, {(j, PAIR[i]): -1})


def conj(u, m):
    eye = {(i, i): 1 for i in range(9)}
    h = sc(Q(1, 2), mul(u, u))
    ck(not mul(u, h), "exponential degree")
    return mul(mul(plus(eye, u, h), m), plus(eye, sc(-1, u), h))


def elim(vectors):
    basis = {}
    for row in vectors:
        v = row.copy()
        for lead in sorted(basis):
            v = plus(v, sc(-v.get(lead, 0), basis[lead]))
        if v:
            i = min(v)
            basis[i] = sc(Q(1, v[i]), v)
    return basis


def rank(m):
    keys = {i for i, _ in m}
    return len(elim([{j: v for (k, j), v in m.items() if k == i} for i in sorted(keys)]))


def partition(m, n):
    ranks = [n]
    p = m
    while p:
        ranks.append(rank(p))
        ck(ranks[-1] < ranks[-2], "nilpotence")
        p = mul(p, m)
    ranks.extend([0, 0])
    return tuple(k for k in reversed(range(1, len(ranks) - 1))
                 for _ in range(ranks[k - 1] - 2 * ranks[k] + ranks[k + 1]))


def positive(simples):
    # Close under successive simple brackets; quotient linearly dependent columns.
    found = []
    todo = list(simples)
    while todo:
        m = todo.pop()
        if m and len(elim(found + [m])) > len(found):
            found.append(m)
            todo += [comm(g, m) for g in simples]
    return found


def fixed_projection(e, gen, listed, d, size):
    basis = positive(gen)
    ck(len(basis) == size, "positive root count")
    ck(len(elim(basis + [listed])) == size, "image membership")
    residual = plus(sc(d, e), sc(-1, listed))
    # Trace pairing with negative generators=Frobenius with positive generators.
    # Positive-positive and positive-Cartan vanish individually (also checked).
    for x in basis:
        ck(dot(residual, x) == dot(residual, tr(x)) == 0, "trace orthogonality")
    for x in gen:
        ck(dot(residual, comm(x, tr(x))) == 0, "Cartan orthogonality")
    ck(not comm(listed, e), "commuting pencil")


def trim(p):
    p = list(p)
    while p and not p[-1]:
        p.pop()
    return tuple(p)


def padd(p, q):
    return trim((p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0)
                for i in range(max(len(p), len(q))))


def pmul(p, q):
    v = [0] * (len(p) + len(q))
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            v[i + j] += a * b
    return trim(v)


def pneg(p):
    return tuple(-x for x in p)


def compound(y, n):
    # ALL n by n minors, via exterior column products, without rational-function division.
    result = {}
    for cols in combinations(range(9), n):
        curr = {(): (1,)}
        for j in cols:
            nxt = {}
            for rows, p in curr.items():
                for (i, k), q in y.items():
                    if k != j or i in rows:
                        continue
                    w = pmul(p, q)
                    if sum(r > i for r in rows) % 2:
                        w = pneg(w)
                    key = tuple(sorted(rows + (i,)))
                    nxt[key] = padd(nxt.get(key, ()), w)
            curr = clean(nxt)
        result.update({(r, cols): p for r, p in curr.items()})
    return result


def digits(s):
    return tuple(map(int, s))


def key(s):
    return tuple(map(digits, s.split(":")))


def coeffmat(*mats):
    return clean({ij: trim(m.get(ij, 0) for m in mats) for ij in set().union(*mats)})


def pstr(p):
    return ",".join(map(str, p)) if p else "0"


def slparts(ws):
    c = Counter(ws)
    ck(all(c[j] == c[-j] for j in c), "self dual weight spectrum")
    m = max(c)
    ck(all(c[j] >= c[j + 2] for j in range(m + 1)), "sl2 strings")
    return tuple(k + 1 for k in range(m, -1, -1) for _ in range(c[k] - c[k + 2]))


def brief(t):
    return " ".join("%sx%s" % (k, v) for k, v in Counter(t).items())


def folded():
    x, h, y, w = wedge(0, 5), wedge(1, 6), wedge(2, 7), wedge(2, 3)
    r, z = wedge(0, 6), wedge(3, 8)
    s = plus(x, y, w)
    t = plus(s, wedge(0, 3), wedge(0, 7), wedge(1, 2))
    # Independent long A2 positive simple basis: central and height four (sum of all simples).
    high = comm(x, comm(y, comm(w, h)))
    g = [s, h]
    cases = [
        (x, 3, s, g, 6, (2, 2, 1, 1, 1), (3, 2, 2)),
        (conj(z, y), 2, plus(x, y, sc(-1, w)), [plus(x, y), w, h], 9,
         (2, 2, 1, 1, 1, 1, 1), (3, 2, 2, 1, 1)),
        (conj(s, h), 1, plus(h, sc(-1, wedge(0, 2))), [h, high], 3, (2, 2, 1, 1, 1), (3, 3, 1)),
        (conj(r, y), 3, t, g, 6, (2, 2, 1, 1, 1, 1), (3, 3, 1, 1)),
        (conj(r, plus(y, w)), 3, sc(2, t), g, 6, (3, 1, 1, 1, 1), (3, 3, 1)),
    ]
    # Positional certificates, constant factors unrestricted but nonzero.
    minors = [
        [("0235:1346", (1, 6, 9))],
        [("0235:1467", (1, 2, 1)), ("0258:1468", (0, 0, 1))],
        [("0123:2345", (0, 0, 1)), ("0126:2456", (1, 4, 4))],
        [("0123:1456", (1,))],
        [("0125:1456", (1,))],
    ]
    square = [
        ("2:6", (-2,), None),
        ("2:6", (2, 6), None),
        ("01:45", (0, 2), (1, 2)),
        ("02:46", (-2, -6), (-1, -6)),
        ("02:46", (-8, -24, -18), (-4, -24, -18)),
    ]
    determinants = [(1,), (1, 3), (1, 4), (1, 4), (1, 4, 3)]
    roots = [[Q(-1, 3)], [Q(-1, 3)], [Q(-1, 4)], [Q(-1, 4)], [-1, Q(-1, 3)]]
    exps = [(3, 1, 1, 1, 1), (2, 2, 2, 2, 1), (3, 2, 2), (3, 2, 2, 1), (3, 2, 2)]
    fullform = {(i, p): 1 for i, p in enumerate(PAIR)}
    for i, (e, d, a, generators, npos, ein, ag) in enumerate(cases):
        n = sum(ein)
        pad = (1,) * (9 - n)
        ck(not plus(mul(tr(e), fullform), mul(fullform, e)), "orthogonal Lie algebra")
        if i in (0, 2, 4):
            for b in (e, a):
                ck(all(b.get((j, 3), 0) == b.get((j, 7), 0) for j in range(9)), "fixed line")
        fixed_projection(e, generators, a, d, npos)
        ck(partition(e, 9) == ein + pad and partition(a, 9) == ag + pad, "input and image partitions")
        de = sc(d, e)
        ymat = coeffmat(a, de)
        all4 = compound(ymat, 4)
        ck(not compound(ymat, 5), "global rank <= 4")
        details = []
        for name, expect in minors[i]:
            val = all4.get(key(name), ())
            ck(bool(val) and pmul(val, (expect[-1],)) == pmul(expect, (val[-1],)), "indexed minor")
            details.append(name + "=" + pstr(val))
        if i == 1:
            ck(partition(plus(y, w, sc(-1, x)), 9) == (3, 2, 2, 1, 1), "spin triality back to vector")
        coef = [mul(a, a), plus(mul(a, de), mul(de, a)), mul(de, de)]
        yy = coeffmat(*coef)
        ck(not any([mul(coef[0], a), plus(mul(coef[0], de), mul(coef[1], a)),
                    plus(mul(coef[1], de), mul(coef[2], a)), mul(coef[2], de)]), "cube zero")
        loc, diag, off = square[i]
        rows, cols = key(loc)
        block = {(u, v): (diag if j == k else off) for j, u in enumerate(rows) for k, v in enumerate(cols)}
        ck(yy == block, "entire square polynomial block")
        det = diag if off is None else padd(pmul(diag, diag), pneg(pmul(off, off)))
        target = determinants[i]
        ck(det and pmul(det, (target[-1],)) == pmul(target, (det[-1],)), "square-block determinant")
        for root in roots[i]:
            ck(partition(plus(a, sc(root, de)), 9) == exps[i] + pad, "exception partition")
        print("row", i + 1, "nonzero4", len(all4), "nonzero5 0;", ";".join(details),
              "square", loc, pstr(diag), pstr(off or ()), "det", pstr(det))


def vector(v, w, a=1):
    return tuple(x + a * y for x, y in zip(v, w))


def inner(x, y):
    return sum(a * b for a, b in zip(x, y))


def f4():
    # Coordinates doubled, so all roots and coroot evaluations stay integral.
    roots = set(product((-1, 1), repeat=4))
    for v in set(permutations((2, 0, 0, 0))) | set(permutations((2, 2, 0, 0))):
        for signs in product((-1, 1), repeat=4):
            roots.add(tuple(x * y for x, y in zip(v, signs)))
    short = {x for x in roots if inner(x, x) == 4}
    long = {x for x in roots if inner(x, x) == 8}
    ls = [(1, 1, 0, 0), (1, -1, 0, 0), (0, 0, 1, 1)]
    c3 = {x for x in roots if x[2] == x[3]}
    want = {tuple(s * 2 * j for j in x) for x in ls for s in (-1, 1)}
    for x, y in combinations(ls, 2):
        for s, t in product((-1, 1), repeat=2):
            want.add(tuple(s * j + t * k for j, k in zip(x, y)))
    ck(len(roots) == 48 and len(c3) == 18 and want == c3, "closed root slice")
    ck(len(c3 & long) == 6 and len(c3 & short) == 12, "C3 lengths")
    ck(all(vector(x, y) in c3 for x in c3 for y in c3 if vector(x, y) in roots), "closure")
    matrices = [wedge(0, 1), wedge(0, 5), wedge(2, 3)]
    ck(partition(plus(*matrices), 8) == (3, 2, 2, 1), "D4 long diagonal")
    for r in (1, 2, 3):
        h = tuple(map(sum, zip(*ls[:r])))
        ck(all(inner(x, h) % 2 == 0 for x in roots), "integral sl2 weight")
        ap = slparts([inner(x, h) // 2 for x in roots] + [0] * 4)
        vp = slparts([inner(x, h) // 2 for x in short] + [0] * 2)
        orbit_dim = 52 - len(ap)
        ck(orbit_dim == (16, 22, 28)[r - 1], "F4 orbit dimensions")
        print("F4 rank", r, "dim", orbit_dim, "ad", brief(ap), "26", brief(vp))


def orbit_weights(start, cartan):
    todo = [start]
    seen = set()
    while todo:
        w = todo.pop()
        if w not in seen:
            seen.add(w)
            for i, row in enumerate(cartan):
                todo.append(vector(w, row, -w[i]))
    return seen


def e6():
    # Bourbaki edges: 1-3-4-5-6 with node 2 on 4; labels stored as fundamental coordinates.
    edges = {(0, 2), (2, 3), (3, 4), (4, 5), (1, 3)}
    c = [tuple(2 if i == j else -int((min(i, j), max(i, j)) in edges) for j in range(6))
         for i in range(6)]
    wt = orbit_weights((1, 0, 0, 0, 0, 0), c)
    rt = orbit_weights(c[0], c)
    ck(len(wt) == 27 and len(rt) == 72, "E6 Weyl orbits")
    # The two extremal simple roots are orthogonal and interchanged by the outer involution.
    for r in (0, 1):
        parts = slparts([w[0] + r * w[5] for w in wt])
        adj = slparts([w[0] + r * w[5] for w in rt] + [0] * 6)
        dim = 78 - len(adj)
        ck(dim == (22, 32)[r], "E6 orbit dimension")
        print("E6 summands", 1 + r, "dim", dim, "ad", brief(adj), "27", brief(parts))


def weight_list(p):
    return [k for s in p for k in range(1 - s, s, 2)]


def spinweights(h, parity=None):
    ans = []
    for signs in product((-1, 1), repeat=len(h)):
        if parity is not None and signs.count(-1) % 2 != parity:
            continue
        val = inner(h, signs)
        ck(val % 2 == 0, "spin integrality")
        ans.append(val // 2)
    return ans


def spin():
    # Partitions by independent Cartan spectra for both half-spin modules.
    signatures = []
    for h in [(2, 0, 0, 0), (1, 1, 1, 1), (1, 1, 1, -1), (2, 1, 1, 0), (2, 2, 0, 0)]:
        v = slparts(list(h) + [-x for x in h])
        t = (v, slparts(spinweights(h, 0)), slparts(spinweights(h, 1)))
        signatures.append(t)
        print("D4 h", h, "V,S+,S-", tuple(brief(s) for s in t))
    trip = (3, 1, 1, 1, 1, 1)
    sq = (2, 2, 2, 2)
    ck(signatures[:3] == [(trip, sq, sq), (sq, trip, sq), (sq, sq, trip)], "triality special classes")
    ck(all(len(set(t)) == 1 for t in signatures[3:]), "triality stable classes")
    ck(slparts(spinweights((2, 1, 1))) == (3, 2, 2, 1), "B3 projection spin restriction")
    for p, dim in [((2, 2, 1, 1, 1), 6), ((3, 2, 2), 8), ((3, 3, 1), 10)]:
        w = weight_list(p)
        av = Counter(x + y for x, y in combinations(w, 2))
        av.subtract(w)
        ck(min(av.values()) >= 0, "exterior square contains V7")
        ap = slparts(list(av.elements()))
        ck(14 - len(ap) == dim, "G2 centralizer and orbit")
        print("G2 vector", brief(p), "ad", brief(ap), "dim", dim)


def classical():
    # W: u,v,g have (u,g)=1, (v,v)=-1, A:g->v->u; add hyperbolic rank-two blocks.
    checks = 0
    for k, m in product(range(1, 5), range(4)):
        n = 4 * k + m
        a = {(0, 1): 1, (1, 2): 1}
        b = {(0, n - 1): 1, (n - 1, 2): -1}
        gram = {(0, 2): 1, (2, 0): 1, (1, 1): -1, (n - 1, n - 1): 1}
        for j in range(3, 4 * k - 1, 4):
            a[j, j + 3], a[j + 1, j + 2] = 1, -1
            for i in range(2):
                gram[j + i, j + i + 2] = gram[j + i + 2, j + i] = 1
        for j in range(4 * k - 1, n - 1):
            gram[j, j] = 1
        ck(rank(gram) == n, "quadratic space")
        ck(not plus(mul(gram, a), mul(tr(a), gram), mul(gram, b), mul(tr(b), gram)), "skew model")
        ck(mul(a, a) == {(0, 2): 1} and not comm(a, b), "A square and commutation")
        for l, u in product(range(-2, 3), repeat=2):
            if not (l or u):
                continue
            bmat = plus(sc(l, a), sc(u, b))
            ck(rank(bmat) == (2 * k if l else 2), "orthogonal rank")
            ck(mul(bmat, bmat) == clean({(0, 2): l * l - u * u}), "orthogonal square")
            checks += 1
    for k in range(2, 10):
        for l, u in [(1, 1), (1, 0), (1 - k, 1), (0, 1), (2, 3)]:
            m = clean({(i, j): (l - u) * int(i == j) + u for i, j in product(range(k), repeat=2)})
            expect = (k - 1) * int(l != u) + int(l + (k - 1) * u != 0)
            ck(rank(m) == expect, "symplectic coefficient matrix")
            checks += 1
    print("classical explicit tests", checks)


def audit():
    folded()
    f4()
    e6()
    spin()
    classical()
    print("CERTIFIED")


MUTATIONS = [
    ("(3, 2, 2, 1, 1)),", "(3, 3, 1, 1, 1)),"),
    ("(1, 6, 9))", "(1, 5, 9))"),
    ('"0258:1468"', '"0258:1467"'),
    ('"0126:2456"', '"0127:2456"'),
    ('"0123:1456"', '"0123:1457"'),
    ('"0125:1456"', '"0125:1457"'),
    ("(2, 6), None", "(2, 5), None"),
    ("(0, 2), (1, 2)", "(0, 2), (1, 1)"),
    ("(-1, -6)),", "(-1, -5)),"),
    ("(-4, -24, -18)", "(-4, -12, -18)"),
    ("(1, 4, 3)]", "(1, 3, 4)]"),
    ("wedge(3, 8)", "wedge(7, 8)"),
    ("plus(x, y, sc(-1, w))", "plus(x, y, w)"),
    ("sc(-1, wedge(0, 2))", "sc(1, wedge(0, 2))"),
    ("wedge(1, 2))\n", "wedge(1, 3))\n"),
    ("sc(2, t), g", "sc(3, t), g"),
    ("(1, -1, 0, 0), (0, 0, 1, 1)", "(1, -1, 0, 0), (0, 1, 0, 1)"),
    ("52 - len(ap)", "51 - len(ap)"),
    ("(22, 32)[r]", "(22, 31)[r]"),
    ("(1, 3)}", "(1, 2)}"),
    ("[(trip, sq, sq)", "[(sq, trip, sq)"),
    ("(2, 1, 1)))", "(2, 2, 0)))"),
    ("14 - len(ap)", "13 - len(ap)"),
    ("(n - 1, 2): -1", "(n - 1, 2): 1"),
    ("(2 * k if l else 2)", "(2 * k - 1 if l else 2)"),
    ("l * l - u * u", "l * l + u * u"),
    ("l + (k - 1) * u != 0", "l - (k - 1) * u != 0"),
]


def source_gate(src):
    ck(src.isascii() and not src.startswith("#!") and "\r" not in src, "source encoding")
    ck(max(map(len, src.splitlines())) <= 115, "source width")
    ts = list(ast.walk(ast.parse(src)))
    ck(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ts), "source syntax")
    ok = (bool, int, str, bytes, type(None))
    ck(all(type(n.value) in ok for n in ts if isinstance(n, ast.Constant)), "literal type")


def mode():
    return (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)


def mutations():
    src = Path(__file__).read_bytes().decode("ascii")
    source_gate(src)
    head, sep, tail = src.partition("\nMUTATIONS = [")
    flags = ["-B"] * mode()[0] + ["-S"] * mode()[1] + ["-O"] * mode()[2]
    count = 0
    with tempfile.TemporaryDirectory(prefix="nilpotent-referee-") as tmp:
        for j, (old, new) in enumerate(MUTATIONS, 1):
            ck(head.count(old) == 1, "unique mutation anchor " + str(j))
            path = Path(tmp, "variant_%02d.py" % j)
            path.write_bytes((head.replace(old, new) + sep + tail).encode("ascii"))
            env = dict(os.environ, REFEREE_FLAGS=str(mode()))
            cp = subprocess.run([sys.executable] + flags + [str(path), "--child"], capture_output=True, env=env)
            ck(cp.returncode == 17 and cp.stdout.endswith(b"ALGEBRAIC_CHECK_FAILED\n") and not cp.stderr,
               "mutation not mathematically killed: " + str(j))
            count += 1
    print("physical mathematical mutants killed", count, "of", len(MUTATIONS))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--child"]:
        if os.getenv("REFEREE_FLAGS") != str(mode()):
            raise SystemExit(18)
        try:
            audit()
        except CertificateFailure:
            print("ALGEBRAIC_CHECK_FAILED")
            raise SystemExit(17)
    elif sys.argv[1:] in ([], ["--mutate"]):
        source_gate(Path(__file__).read_bytes().decode("ascii"))
        audit()
        if sys.argv[1:]:
            mutations()
    else:
        raise SystemExit("valid option: --mutate")
