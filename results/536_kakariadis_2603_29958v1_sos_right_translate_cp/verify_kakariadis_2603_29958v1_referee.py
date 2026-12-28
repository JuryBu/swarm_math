"""Exact finite checks for Toeplitz tests on labelled finite group supports."""
import argparse
import ast
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import subprocess
import sys
import tempfile


def check(ok, what):
    if not ok:
        raise ValueError(what)


def matrix(n, m, entry):
    return [[entry(i, j) for j in range(m)] for i in range(n)]


def tr(a):
    return [list(col) for col in zip(*a)]


def dot(x, y):
    return sum(p * q for p, q in zip(x, y))


def mm(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def mv(a, x):
    return [dot(row, x) for row in a]


def psd(a):
    """Fraction-free Schur complements, with zero rows checked, common factors harmless."""
    n = len(a)
    if a != tr(a):
        return False
    while n:
        u = a[0][0]
        if u < 0:
            return False
        if u == 0:
            if any(a[0][1:]):
                return False
            a = [row[1:] for row in a[1:]]
        else:
            b = matrix(n - 1, n - 1, lambda i, j: u * a[i + 1][j + 1] - a[i + 1][0] * a[0][j + 1])
            a = b
        n -= 1
    return True


def even(p):
    return sum(x > y for i, x in enumerate(p) for y in p[i + 1:]) % 2 == 0


def quaternion(a, b):
    x, s = divmod(a, 2)
    y, t = divmod(b, 2)
    neg = x and y and (x == y or (x, y) in ((2, 1), (3, 2), (1, 3)))
    return 2 * (x ^ y) + ((s + t + bool(neg)) % 2)


def groups():
    def dio(n):
        return [(x, j) for x in range(n) for j in range(2)], (
            lambda a, b: ((a[0] + (-1) ** a[1] * b[0]) % n, (a[1] + b[1]) % 2))
    out = [("C" + str(n), list(range(n)), lambda a, b, n=n: (a + b) % n) for n in (4, 5, 6, 7)]
    out += [(tag,) + dio(n) for tag, n in (("S3", 3), ("D4", 4))]
    out += [("Q8", list(range(8)), quaternion)]
    out += [("A4", [p for p in permutations(range(4)) if even(p)], lambda a, b: tuple(a[i] for i in b))]
    return {tag: Group(vals, op) for tag, vals, op in out}


class Group:
    def __init__(self, vals, op):
        self.el = tuple(range(len(vals)))
        self.mul = [[vals.index(op(x, y)) for y in vals] for x in vals]
        self.inv = [row.index(0) for row in self.mul]
        for i, j, k in product(self.el, repeat=3):
            check(self.mul[self.mul[i][j]][k] == self.mul[i][self.mul[j][k]], "associativity")
        for i in self.el:
            check(self.mul[0][i] == self.mul[i][0] == i, "identity")
            check(self.mul[self.inv[i]][i] == 0, "inverse")

    def diff(self, x, y):
        return self.mul[x][self.inv[y]]

    def fiber(self, s, b):
        return self.mul[self.inv[s]][b]

    def overlap(self, a, b):
        return [sum(self.mul[s][t] in b for s in a) for t in self.el]

    def domain(self, a):
        return {self.diff(x, y) for x in a for y in a}


def fmatrix(g, a, b, c):
    pairs = list(product(b, a))
    return [[c * (x == y) - int(g.diff(x[0], y[0]) == g.diff(x[1], y[1])) for y in pairs] for x in pairs]


def inspect(g, a, b):
    f = Counter(g.fiber(s, p) for p in b for s in a)
    overlap = g.overlap(a, b)
    check([f[t] for t in g.el] == overlap, "fiber cardinality")
    r = max(overlap)
    n = len(a)
    for c, pos in ((r, True), (r - 1, False)):
        m = fmatrix(g, a, b, c)
        check(psd(m) == pos, "exact source threshold")
        keys = [g.fiber(s, p) for p in b for s in a]
        reconstructed = matrix(len(keys), len(keys), lambda i, j: c * (i == j) - int(keys[i] == keys[j]))
        check(m == reconstructed, "permuted blocks")
    t = fmatrix(g, a, a, r)
    v = [int(x == y) for x in a for y in a]
    expectation = dot(v, mv(t, v))
    check(expectation == n * (r - n), "entangled witness")
    check((expectation < 0) == (not any(x == n for x in overlap)), "strict separation")
    if r < n:
        h = next(k for k in range(1, n + 1) if any(max(g.overlap(s, b)) < k for s in combinations(a, k)))
        check(h <= r + 1 <= min(n, len(b) + 1), "first obstruction bound")
    return r


def common(g, a, family):
    n = len(a)
    c = n - 1
    sources = [fmatrix(g, a, b, c) for b in family]
    check(all(psd(m) for m in sources), "simultaneous separator")
    v = [int(x == y) for x in a for y in a]
    check(dot(v, mv(fmatrix(g, a, a, c), v)) == -n, "common target")
    return len(sources)


def census(g):
    noncommuting = set()
    canonical = set()
    sample = None
    for n in (3, 4):
        for a in combinations(g.el, n):
            rights = {frozenset(g.mul[s][t] for s in a) for t in g.el}
            lefts = {frozenset(g.mul[t][s] for s in a) for t in g.el}
            for b in lefts - rights:
                noncommuting.add((a, tuple(sorted(b))))
                if g.domain(a) <= g.domain(b):
                    canonical.add((a, tuple(sorted(b))))
                    if sample is None:
                        sample = (a, tuple(sorted(b)))
    if sample is not None:
        inspect(g, *sample)
    return len(noncommuting), len(canonical)


def labels(a):
    return [[x - y for y in a] for x in a]


def lift(a, sym):
    k = len(next(iter(sym.values())))
    return matrix(len(a) * k, len(a) * k,
                  lambda i, j: sym[a[i // k] - a[j // k]][i % k][j % k])


def choi_side(b, rows, g, k):
    return matrix(k, k, lambda i, j: sum(rows[p][i] * rows[q][j] for p in range(len(b))
                                         for q in range(len(b)) if b[p] - b[q] == g))


def compress(a, w, g):
    p = [[int(x - y == g) for y in a] for x in a]
    return mm(tr(w), mm(p, w))


def feasible(a, b, shift, w):
    k = len(w[0])
    rows = [w[a.index(p - shift)] if p - shift in a else [0] * k for p in b]
    col = [x for row in rows for x in row]
    choi = matrix(len(col), len(col), lambda i, j: col[i] * col[j])
    check(psd(choi), "Choi rank one")
    check(mm(tr(w), w) == matrix(k, k, lambda i, j: int(i == j)), "isometry")
    for g in {p - q for p in b for q in b}:
        check(choi_side(b, rows, g, k) == compress(a, w, g), "labelled Choi sums")
    return len(choi)


def integer_examples():
    a, b = [0, 1, 3], [3, 2, 0]
    la, lb = labels(a), labels(b)
    check(la == [[0, -1, -3], [1, 0, -2], [3, 2, 0]], "integer labels")
    check(la == tr(lb), "reflection")
    check(not any({x + t for x in a} <= set(b) for t in b), "no integer shift")
    check(len({v for row in lb for v in row}) == 7, "distinct signed differences")
    # Realification of one complex scalar Gram, for both signs of its imaginary part.
    xr, xi = [1, 0, -2], [2, -1, 1]
    for sign in (-1, 1):
        re = matrix(3, 3, lambda i, j: xr[i] * xr[j] + xi[i] * xi[j] + int(i == j) * (5 - xr[i]**2 - xi[i]**2))
        im = matrix(3, 3, lambda i, j: sign * (xi[i] * xr[j] - xr[i] * xi[j]))
        def realify(r, t):
            return matrix(6, 6, lambda i, j: r[i % 3][j % 3] if i // 3 == j // 3
                          else (-1 if i < 3 else 1) * t[i % 3][j % 3])
        check(psd(realify(re, im)) and psd(realify(tr(re), tr(im))), "complex scalar transpose")
    units = [[[1, 0], [0, 1]], [[0, 1], [1, 0]], [[1, 0], [0, -1]]]
    sym = {}
    for i, j in product(range(3), repeat=2):
        block = mm(tr(units[i]), units[j])
        check(sym.setdefault(lb[i][j], block) == block, "Pauli consistency")
    source, target = lift(b, sym), lift(a, sym)
    cols = [row for u in units for row in tr(u)]
    check(source == mm(cols, tr(cols)) and psd(source), "Pauli Gram")
    v = [-1, 0, 0, 1, 1, 0]
    check(mv(target, v) == [-x for x in v] and dot(v, mv(target, v)) == -3, "Pauli eigenpair")
    check(not psd(target), "Pauli PSD rejection")
    # A real full-column-rank basis U for the testing vector's support.
    # Replacing U by U(U^*U)^(-1/2) preserves feasibility by invertible congruence.
    u = [[-1, 0], [0, 1], [1, 0]]
    check(mm(tr(u), u) == [[2, 0], [0, 1]], "compression basis")
    compressed = matrix(4, 4, lambda i, j: sum(compress(a, u, g)[i // 2][j // 2]
                                               * sym[g][i % 2][j % 2] for g in sym))
    ent = [1, 0, 0, 1]
    check(dot(ent, mv(compressed, ent)) == -3, "infeasible compressed Choi constraints")
    # Scalar Choi for every real w has rows of reflected w; test both Hermitian
    # orientations separately below. The symbolic complex formula uses conjugated w.
    w1 = [[F(1, 3)], [F(2, 3)], [F(2, 3)]]
    for g in sym:
        check(choi_side(b, w1, g, 1) == compress(a, w1, g), "scalar reflection Choi")
    a, b = [0, 1, 2], [0, 1, 3]
    signs = {g: [[1 if abs(g) <= 1 else -1]] for g in range(-3, 4)}
    col = [[1], [1], [-1]]
    check(lift(b, signs) == mm(col, tr(col)) and psd(lift(b, signs)), "repeat source Gram")
    z = [1, -1, 1]
    check(dot(z, mv(lift(a, signs), z)) == -3, "repeat target")
    b = [5, 6, 7, 9]
    feasible(a, b, 5, w1)
    feasible(a, b, 5, [[F(3, 5), 0], [F(4, 5), 0], [0, 1]])
    feasible(a, b, 5, [[1, 0, 0], [0, 1, 0], [0, 0, 1]])



def algebra_checks(g, a, h, l):
    # Two columns with different group support, integral numerator of a coisometric row.
    # Their common denominator 5 clears to the factor 25 in every coefficient equation.
    rows = [[(g.mul[s][h], 3), (g.mul[s][l], 4)] for s in a]
    b = sorted({x for row in rows for x, _ in row})
    common_rows = [[(g.mul[g.inv[s]][x], k) for x, k in row] for s, row in zip(a, rows)]
    check(all(row == [(h, 3), (l, 4)] for row in common_rows), "normalized rows")
    for i, j in product(range(len(a)), repeat=2):
        coeff = Counter()
        for (x, p), (y, q) in zip(rows[i], rows[j]):
            coeff[g.diff(x, y)] += p * q
        check(coeff == {g.diff(a[i], a[j]): 25}, "rectangular group-algebra Gram")
        label = g.diff(a[i], a[j])
        # The same two coefficients give a dilation in ell^2(B) tensor a two-dimensional space.
        moved = [(g.mul[label][y], q) for y, q in rows[j]]
        inner = sum(p * q * (x == y) for (x, p), (y, q) in zip(rows[i], moved))
        check(inner == 25, "regular-representation saturation")
        for t in g.el:
            inner = sum(p * q * (x == g.mul[t][y]) for (x, p), (y, q) in zip(rows[i], rows[j]))
            check(inner == 25 * (t == label), "Stinespring labelled compression")
    check(max(g.overlap(a, b)) == len(a), "factor support recovered")


def complex_scalar_choi():
    # Multiply complex numbers by integer-pair arithmetic with common denominator 3.
    a, b = [0, 1, 3], [3, 2, 0]
    w = [(1, 1), (2, 1), (1, -1)]
    def conjprod(x, y):
        return x[0] * y[0] + x[1] * y[1], x[0] * y[1] - x[1] * y[0]
    def sum_pairs(seq):
        v = list(seq)
        return sum(x for x, _ in v), sum(y for _, y in v)
    reflected = [(x, -y) for x, y in w]
    c = [[conjprod(x, y) for y in reflected] for x in reflected]
    for t in range(-3, 4):
        lhs = sum_pairs(c[i][j] for i, j in product(range(3), repeat=2) if b[i] - b[j] == t)
        rhs = sum_pairs(conjprod(w[i], w[j]) for i, j in product(range(3), repeat=2) if a[i] - a[j] == t)
        check(lhs == rhs and (t != 0 or rhs == (9, 0)), "complex scalar Choi orientation")

def probes():
    check(not psd([[0, 1], [1, 0]]) and not psd([[1, 2], [2, 1]]), "indefinite controls")
    check(psd([[2, -2], [-2, 2]]) and not psd([[0, 1], [0, 0]]), "singular controls")
    g = groups()
    check(g["Q8"].mul[2][4] == 6 and g["Q8"].mul[4][2] == 7, "oriented quaternion product")
    a, b = (0, 1, 2, 3), (0, 1, 4, 5)
    s = g["S3"]
    check(s.domain(a) == s.domain(b) == set(s.el), "S3 domains")
    check(s.overlap(a, b) == [2, 2, 3, 3, 3, 3], "S3 not right")
    check({s.mul[1][x] for x in a} == set(b), "S3 left inclusion")
    algebra_checks(s, a, 1, 2)
    complex_scalar_choi()
    check(inspect(s, a, b) == 3, "nonabelian threshold")
    check(inspect(s, a, tuple(s.mul[x][2] for x in a)) == 4, "right inclusion")
    check(common(s, a, [b, (0, 2, 4), (0, 5), (2,)]) == 4, "several supports")
    q = g["C4"]
    check(inspect(q, q.el, (0, 1, 2)) == 3, "C4 fiber")
    check(all(max(q.overlap(x, (0, 1, 2))) == 3 for x in combinations(q.el, 3)), "proper triples fit")
    check(not psd(matrix(4, 4, lambda i, j: 3 * (i == j) - 1)), "C4 scalar failure")
    integer_examples()
    return g


def main_checks():
    g = probes()
    for name, group in g.items():
        l, d = census(group)
        check((l > 0 and d > 0) == (name in ("S3", "D4", "Q8", "A4")), "nonabelian census")
        tests = 0
        for i, b in enumerate(combinations(group.el, 3)):
            if i % 7 == 0:
                inspect(group, group.el[:3], b)
                tests += 1
        print(name, "left-only pairs", l, "with domain inclusion", d, "sampled threshold pairs", tests)
    print("Exact fiber, common cone separator, Pauli, repeated label, and Choi tests passed.")


# Physical mutation catalogue. Change the first matching executable line in each fresh copy.
MUTANTS = (
    ("x ^ y", "x | y"),
    ("(2, 1), (3, 2), (1, 3)", "(1, 2), (3, 2), (1, 3)"),
    ("(-1) ** a[1]", "1 ** a[1]"),
    ("self.mul[x][self.inv[y]]", "self.mul[self.inv[y]][x]"),
    ("self.mul[self.inv[s]][b]", "self.mul[b][self.inv[s]]"),
    ("self.mul[s][t] in b", "self.mul[t][s] in b"),
    ("c * (x == y) - int", "c * (x == y) + int"),
    ("g.diff(x[1], y[1])", "g.diff(y[1], x[1])"),
    ("c * (i == j) - int(keys", "c * (i == j) + int(keys"),
    ("r = max(overlap)", "r = min(overlap)"),
    ("(r - 1, False)", "(r + 1, False)"),
    ("(r, True)", "(r - 1, True)"),
    ("v = [int(x == y) for x in a for y in a]", "v = [int(x != y) for x in a for y in a]"),
    ("n * (r - n)", "n * (r + n)"),
    ("c = n - 1", "c = n"),
    ("== -n,", "== n,"),
    ("if u < 0:", "if u > 0:"),
    ("if any(a[0][1:]):", "if not any(a[0][1:]):"),
    ("- a[i + 1][0] * a[0][j + 1]", "+ a[i + 1][0] * a[0][j + 1]"),
    ("return [[x - y for y in a]", "return [[y - x for y in a]"),
    ("sym[a[i // k] - a[j // k]]", "sym[a[j // k] - a[i // k]]"),
    ("[i % k][j % k])", "[j % k][i % k])"),
    ("b[p] - b[q] == g", "b[q] - b[p] == g"),
    ("int(x - y == g)", "int(y - x == g)"),
    ("col[i] * col[j]", "-col[i] * col[j]"),
    ("int(i == j)), \"isometry\"", "int(i != j)), \"isometry\""),
    ("mm(tr(units[i]), units[j])", "mm(tr(units[j]), units[i])"),
    ("[[1, 0], [0, -1]]]", "[[1, 0], [0, 1]]]"),
    ("v = [-1, 0, 0, 1, 1, 0]", "v = [1, 0, 0, 1, 1, 0]"),
    ("ent = [1, 0, 0, 1]", "ent = [0, 1, 1, 0]"),
    ("u = [[-1, 0], [0, 1], [1, 0]]", "u = [[1, 0], [0, 1], [1, 0]]"),
    ("abs(g) <= 1", "abs(g) < 1"),
    ("z = [1, -1, 1]", "z = [1, 1, 1]"),
    ("s.mul[1][x] for x in a", "s.mul[x][1] for x in a"),
    ("3 * (i == j) - 1", "4 * (i == j) - 1"),
    ("g.mul[g.inv[s]][x]", "g.mul[x][g.inv[s]]"),
    ("coeff[g.diff(x, y)]", "coeff[g.diff(y, x)]"),
    ("(g.mul[label][y], q)", "(g.mul[y][label], q)"),
    ("x == g.mul[t][y]", "x == g.mul[y][t]"),
    ("reflected = [(x, -y)", "reflected = [(x, y)"),
)


def mutations():
    raw = Path(__file__).read_bytes()
    text = raw.decode("ascii")
    body, marker, tail = text.partition("# Physical mutation catalogue.")
    check(bool(marker), "mutation boundary")
    with tempfile.TemporaryDirectory() as td:
        path = Path(td, "altered.py")
        for i, (old, new) in enumerate(MUTANTS, 1):
            matches = [n for n, s in enumerate(body.splitlines()) if old in s]
            check(bool(matches), "missing edit %d" % i)
            lines = body.splitlines(keepends=True)
            n = matches[0]
            lines[n] = lines[n].replace(old, new, 1)
            changed = "".join(lines) + marker + tail
            check(sum(x != y for x, y in zip(text.splitlines(), changed.splitlines())) == 1, "one physical line")
            ast.parse(changed)
            path.write_bytes(changed.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            run = subprocess.run(cmd + [str(path), "--probe"], capture_output=True, timeout=60)
            check(run.returncode == 1 and run.stderr.startswith(b"Rejected: "), "surviving edit %d" % i)
    print("Physical single-line mathematical mutants rejected:", len(MUTANTS))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutations", action="store_true")
    parser.add_argument("--probe", action="store_true", help=argparse.SUPPRESS)
    args = parser.parse_args()
    try:
        if args.probe:
            probes()
        else:
            main_checks()
            if args.mutations:
                mutations()
    except (ValueError, IndexError, KeyError, StopIteration) as err:
        print("Rejected:", err, file=sys.stderr)
        sys.exit(1)
