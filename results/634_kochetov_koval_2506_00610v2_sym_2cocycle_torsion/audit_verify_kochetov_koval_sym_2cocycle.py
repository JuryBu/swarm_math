"""Independent integral audit. Run with no arguments, or --mutate. No external packages."""
import ast
import hashlib
import itertools as it
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Refusal(Exception):
    pass


def need(condition, label):
    if not condition:
        raise Refusal(label)


def flip(cell):
    return tuple(-v for v in cell)


def canon(cell):
    t = tuple(sorted(cell, key=abs))
    return t if t[0] > 0 else flip(t)


def pair(x, y):
    return (x, y) if x <= y else (y, x)


def add(x, y):
    return x ^ y


def slots(x, y, z):
    return pair(x, y), pair(add(x, y), z), pair(y, z), pair(x, add(y, z))


def reduced(s):
    a, b, c, d = s
    v = Counter((a, b))
    v.subtract((c, d))
    return {k: t for k, t in v.items() if t}


def shape_audit(n):
    # Images of the first independent vectors, in encounter order, determine a unique
    # embedding of each abstract triple into its span. Identities and pair equalities
    # are invariant under that injection. Only nonzero reduced partially cancelled
    # relators could evade the four-slot support join.
    sample = {}
    for t in it.product(range(8), repeat=3):
        basis = {0: 0}
        for v in t:
            if v not in basis:
                size = len(basis)
                basis.update({w ^ v: i + size for w, i in list(basis.items())})
        code = tuple(basis[v] for v in t)
        sample[code] = len(basis).bit_length() - 1
    shapes = Counter(sample.values())
    need(shapes == {0: 1, 1: 7, 2: 7, 3: 1}, "GL orbit classification")
    count = 0
    partial = 0
    for t, r in sample.items():
        multiplicity = 1
        for j in range(r):
            multiplicity *= n - (1 << j)
        count += multiplicity
        a, b, c, d = slots(*t)
        f = reduced((a, b, c, d))
        if {a, b} & {c, d} and f:
            need(all(0 in p for p in f), "partial cancellation left nonidentity")
            partial += multiplicity
    need(count == n ** 3, "orbit multiplicities")
    return len(sample), count, partial


def smith(matrix):
    # Unimodular swaps, signs, Euclidean row/column additions only. Before each
    # pivot is frozen it divides the entire remaining block, not just its cross.
    a = [r[:] for r in matrix]
    m, n = len(a), len(a[0])
    diag = []
    for k in range(min(m, n)):
        hits = ((abs(a[i][j]), i, j) for i in range(k, m) for j in range(k, n) if a[i][j])
        first = min(hits, default=None)
        if first is None:
            break
        _, i, j = first
        a[k], a[i] = a[i], a[k]
        for row in a:
            row[k], row[j] = row[j], row[k]
        while True:
            if a[k][k] < 0:
                a[k] = [-t for t in a[k]]
            p = a[k][k]
            need(p > 0, "positive pivot")
            for i in range(k + 1, m):
                if a[i][k]:
                    q = a[i][k] // p
                    a[i] = [x - q * y for x, y in zip(a[i], a[k])]
                    if a[i][k]:
                        a[k], a[i] = a[i], a[k]
                    break
            else:
                for j in range(k + 1, n):
                    if a[k][j]:
                        q = a[k][j] // p
                        for row in a:
                            row[j] -= q * row[k]
                        if a[k][j]:
                            for row in a:
                                row[k], row[j] = row[j], row[k]
                        break
                else:
                    bad = next((i for i in range(k + 1, m) if any(t % p for t in a[i][k + 1:])), None)
                    if bad is None:
                        break
                    a[k] = [x + y for x, y in zip(a[k], a[bad])]
        diag.append(a[k][k])
    need(all(v == (diag[i] if i == j and i < len(diag) else 0)
             for i, row in enumerate(a) for j, v in enumerate(row)), "not diagonal")
    need(all(y % x == 0 for x, y in zip(diag, diag[1:])), "invariant factors")
    return diag


def entries(v):
    return tuple(sorted((g, c) for g, c in v.items() if c))


def ray(v):
    t = entries(v)
    return t if t[0][1] > 0 else tuple((g, -c) for g, c in t)


def prod2(a, b):
    return tuple(sum(a[2 * i + k] * b[2 * k + j] for k in range(2))
                 for i in range(2) for j in range(2))


def bracket(a, b):
    return tuple(x - y for x, y in zip(prod2(a, b), prod2(b, a)))


def audit():
    base = {canon(t) for k in (1, 2, 3) for axes in it.combinations((1, 2, 3), k)
            for s in it.product((1, -1), repeat=k) for t in [tuple(a * b for a, b in zip(axes, s))]}
    cells = sorted(base, key=lambda c: (len(c), c))
    need([sum(len(c) == k for c in cells) for k in (1, 2, 3)] == [3, 6, 4], "base cells")
    need(all(c[0] > 0 for c in cells), "normalized representatives")
    A, B = len(cells), len(cells) + 1
    n = 1 << (B + 1)
    need(n == 32768, "group cardinality")
    orbits, triples, partial = shape_audit(n)

    def lt(i, j):
        if j >= A:
            return i < A
        s, t = set(cells[i]), set(cells[j])
        return s < t or set(flip(cells[i])) < t

    def chains(k):
        return [q for q in it.combinations(range(B + 1), k) if all(lt(x, y) for x, y in zip(q, q[1:]))]

    tri, tet = chains(3), chains(4)
    need((len(tri), len(tet)) == (96, 48), "chain counts")
    need(len(chains(2)) == 62, "comparable pairs")

    def arc(i, j):
        return (1 << i) | (1 << j)

    T = {(i, j, k): pair(arc(i, j), arc(j, k)) for i, j, k in tri}
    L, D, predicted = {}, {}, set()
    for q in tet:
        i, j, k, l = q
        a, b, c = arc(i, j), arc(j, k), arc(k, l)
        L[q] = pair(a, c)
        D[q] = pair(b, a ^ c)
        predicted.update(it.permutations((a, b, c)))
    S = set(T.values()) | set(L.values()) | set(D.values())
    need(len(S) == 192 and all(0 < x < y < n for x, y in S), "support size/range/diagonals")
    nbr = defaultdict(set)
    for x, y in S:
        nbr[x].add(y)
        nbr[y].add(x)
    # Relational joins on all nonzero first products. Both predicates are false off
    # their independently generated union, regardless of how large G is.
    left = {(x, y, z) for x in nbr for y in nbr[x] for z in nbr.get(add(x, y), ())}
    right = {(x, y, z) for y in nbr for z in nbr[y] for x in nbr.get(add(y, z), ())}
    need(left == right == predicted and len(left) == 288, "support join")
    need(all(add(add(x, y), z) == add(x, add(y, z)) for x, y, z in left), "algebra output")
    need(all(pair(y, x) == pair(x, y) for x, y in S), "unordered product")

    # Rational trace-zero 2x2 matrices e,f,h. Test every active ordered triple
    # with all 27 choices; all cyclic prefactors are zero elsewhere by the join.
    E = (0, 1, 0, 0)
    F = (0, 0, 1, 0)
    H = (1, 0, 0, -1)
    need(bracket(E, F) == H and bracket(H, E) == tuple(2 * x for x in E), "sl2 brackets")
    need(bracket(H, F) == tuple(-2 * x for x in F), "sl2 negative root")
    tests = 0
    parts = []
    for e, f, h in it.product((E, F, H), repeat=3):
        parts.append((bracket(bracket(e, f), h), bracket(bracket(f, h), e), bracket(bracket(h, e), f)))
    for x, y, z in left:
        deg = [(x, y, z), (y, z, x), (z, x, y)]
        coeffs = [int(pair(i, j) in S and pair(add(i, j), k) in S) for i, j, k in deg]
        need(coeffs == [1, 1, 1], "cyclic supports")
        for mats in parts:
            need(all(sum(v * M[j] for v, M in zip(coeffs, mats)) == 0 for j in range(4)), "rational Jacobi")
            tests += 1
    columns = sorted(S)
    rows = {ray(reduced(slots(*t))) for t in left}
    need(len(rows) == 144, "number of relators up to sign")
    need(all(len(r) == 4 and all(p in S and abs(v) == 1 for p, v in r) for r in rows), "raw rows")
    matrix = [[dict(r).get(k, 0) for k in columns] for r in sorted(rows)]
    need(smith([[6, 0], [0, 10]]) == [2, 30], "gcd repair control")
    need(smith([[-6, 8, 10], [9, -12, -15]]) == [1], "rank/sign/Euclidean control")
    diagonal = smith(matrix)
    need(diagonal == [1] * 95 + [2], "integral Smith form")

    def index(t):
        return cells.index(canon(t))

    x, y = index((1,)), index((2,))
    pos, neg = index((1, 2)), index((1, -2))
    zchain = {(x, pos): 1, (y, pos): -1, (y, neg): 1, (x, neg): -1}
    flags = Counter()
    for s, t in it.product((1, -1), repeat=2):
        face = (s, 2 * t, 3)
        for p in it.permutations(range(3)):
            inversions = sum(i > j for i, j in it.combinations(p, 2))
            v = tuple(face[i] for i in p)
            flag = tuple(index(v[:k]) for k in (1, 2, 3))
            flags[flag] += s * t * (-1) ** inversions
    need(len(flags) == 24 and set(map(abs, flags.values())) == {1}, "hemisphere flags")
    boundary, twice, w = Counter(), Counter(), Counter()
    for (i, j, k), c in flags.items():
        boundary[j, k] += c
        boundary[i, k] -= c
        boundary[i, j] += c
        for apex, sign in ((A, 1), (B, -1)):
            # Reconstruct boundary and verify it is literally a defining row up to sign.
            row = {T[j, k, apex]: 1, T[i, k, apex]: -1, T[i, j, apex]: 1, T[i, j, k]: -1}
            need(ray(row) in rows, "tetrahedron not a raw row")
            for g, value in row.items():
                twice[g] += sign * c * value
    need(entries(boundary) == entries({g: 2 * v for g, v in zchain.items()}), "signed disk boundary")
    for (i, j), v in zchain.items():
        w[T[i, j, A]] += v
        w[T[i, j, B]] -= v
    need(len(w) == 8 and entries(twice) == entries({g: 2 * v for g, v in w.items()}), "integral certificate")
    lam = dict.fromkeys(S, 0)
    for i, j, k in tri:
        if k == A:
            h = int(not set(cells[i]).issubset(cells[j]))
            need(h == int(set(flip(cells[i])).issubset(cells[j])), "unique lift")
            lam[T[i, j, k]] = h
    for q in tet:
        i, j, k, l = q
        lam[D[q]] = (lam[T[i, j, k]] + lam[T[i, k, l]]) % 2
    need(all(sum(lam[g] * v for g, v in r) % 2 == 0 for r in rows), "lambda on relators")
    need(sum(lam[g] * v for g, v in w.items()) % 2 == 1, "lambda detects w")
    print("cells=3,6,4; apices=2; ordinary pairs=192; identity=diagonal=0")
    print("GL shapes=%d; G^3=%d; nonzero partial triples=%d (identity only)" % (orbits, triples, partial))
    print("ordered products=384; left=right=288; other triples=%d; Jacobi active=%d" % (triples - 288, tests))
    print("raw rows up to sign=144; columns=192; SNF nonzero=1^95,2; zeros=48; free=96")
    print("24 signed flags; d(c)=2z; d(c*A-c*B)=2w; |w|_1=8; lambda(M)=0; lambda(w)=1")


# BEFORE / AFTER fragments select one executable line in the checker, not an
# expectation or its message. Each changed file is launched as a separate process.
EDITS = [
    ("tuple(-v for v in cell)", "tuple(v for v in cell)"),
    ("if t[0] > 0 else flip(t)", "if t[0] < 0 else flip(t)"),
    ("if x <= y else (y, x)", "if x >= y else (y, x)"),
    ("return x ^ y", "return x | y"),
    ("pair(x, add(y, z))", "pair(x, add(x, z))"),
    ("v.subtract((c, d))", "v.subtract((c, c))"),
    ("multiplicity *= n - (1 << j)", "multiplicity *= n - (2 << j)"),
    ("for axes in it.combinations((1, 2, 3), k)", "for axes in it.combinations((1, 2, 2), k)"),
    ("in it.product((1, -1), repeat=k)", "in it.product((1, 1), repeat=k)"),
    ("A, B = len(cells), len(cells) + 1", "A, B = len(cells), len(cells) + 2"),
    ("return i < A", "return i < A - 1"),
    ("or set(flip(cells[i])) < t", "and set(flip(cells[i])) < t"),
    ("return (1 << i) | (1 << j)", "return (1 << i) & (1 << j)"),
    ("pair(arc(i, j), arc(j, k)) for", "pair(arc(i, j), arc(i, k)) for"),
    ("L[q] = pair(a, c)", "L[q] = pair(a, b)"),
    ("D[q] = pair(b, a ^ c)", "D[q] = pair(b, a ^ b)"),
    ("predicted.update(it.permutations((a, b, c)))", "predicted.update(it.permutations((a, b, b)))"),
    ("nbr[y].add(x)", "nbr[y].add(y)"),
    ("for z in nbr.get(add(x, y), ())", "for z in nbr.get(x, ())"),
    ("for x in nbr.get(add(y, z), ())", "for x in nbr.get(z, ())"),
    ("E = (0, 1, 0, 0)", "E = (0, 0, 1, 0)"),
    ("F = (0, 0, 1, 0)", "F = (0, 1, 0, 0)"),
    ("H = (1, 0, 0, -1)", "H = (1, 0, 0, 1)"),
    ("bracket(bracket(h, e), f)))", "bracket(bracket(e, h), f)))"),
    ("face = (s, 2 * t, 3)", "face = (s, 2, 3)"),
    ("sum(i > j for i, j in it.combinations(p, 2))", "sum(i < j for i, j in it.combinations(p, 2))"),
    ("flags[flag] += s * t *", "flags[flag] += s * s *"),
    ("boundary[j, k] += c", "boundary[j, k] += abs(c)"),
    ("boundary[i, k] -= c", "boundary[i, k] -= abs(c)"),
    ("boundary[i, j] += c", "boundary[i, j] -= c"),
    ("for apex, sign in ((A, 1), (B, -1))", "for apex, sign in ((A, 1), (B, 1))"),
    ("T[i, j, apex]: 1, T[i, j, k]: -1", "T[i, j, apex]: -1, T[i, j, k]: -1"),
    ("w[T[i, j, B]] -= v", "w[T[i, j, B]] += v"),
    ("if k == A:", "if k < A:"),
    ("lam[D[q]] = (lam[T[i, j, k]] + lam[T[i, k, l]])", "lam[D[q]] = (lam[T[i, j, k]] + lam[T[i, j, k]])"),
    ("diag.append(a[k][k])", "diag.append(2 * a[k][k])"),
]


def mutate():
    source = Path(__file__).read_bytes()
    text = source.decode("ascii")
    need(b"\r" not in source and max(map(len, text.splitlines())) <= 115, "source format")
    tree = ast.parse(text)
    need(not any(isinstance(k, (ast.Assert, ast.Div)) for k in ast.walk(tree)), "source operations")
    head, tail = text.split("\nEDITS = ", 1)
    variants = set()
    with tempfile.TemporaryDirectory() as directory:
        for idx, (a, b) in enumerate(EDITS, 1):
            need(head.count(a) == 1, "nonunique edit %d" % idx)
            change = head.replace(a, b) + "\nEDITS = " + tail
            need(sum(x != y for x, y in zip(text.splitlines(), change.splitlines())) == 1, "physical line")
            sha = hashlib.sha256(change.encode("ascii")).digest()
            need(sha not in variants, "duplicate edit")
            variants.add(sha)
            target = Path(directory).joinpath("case_%02d.py" % idx)
            target.write_bytes(change.encode("ascii"))
            need(hashlib.sha256(target.read_bytes()).digest() == sha, "disk readback")
            out = []
            for options in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S", *options, str(target)],
                                   cwd=directory, capture_output=True, timeout=60)
                need(r.returncode == 2 and not r.stderr and r.stdout.startswith(b"REFUSED: "),
                     "mutant %02d survived or unclean: %r %r" % (idx, r.stdout[:130], r.stderr[-180:]))
                out.append(r.stdout)
            need(out[0] == out[1], "optimization discrepancy")
            print("%02d %s" % (idx, out[0].decode("ascii").strip()))
    print("physical changes=%d; paired clean rejections=%d" % (len(variants), 2 * len(variants)))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        else:
            need(not sys.argv[1:], "arguments")
            audit()
    except Refusal as failure:
        print("REFUSED: %s" % failure)
        sys.exit(2)
