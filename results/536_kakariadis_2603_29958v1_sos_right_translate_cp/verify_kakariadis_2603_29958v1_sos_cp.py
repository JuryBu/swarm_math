"""Exact finite certificates for translate containment and Toeplitz positivity."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def check(value, label):
    if not value:
        raise Mismatch(label)


def subsets(items):
    return [s for n in range(1, len(items) + 1) for s in combinations(items, n)]


def cycadd(x, y):
    return (x + y) % 5


def cycneg(x):
    return (-x) % 5


def compose(x, y):
    return ((x[0] + (-1) ** x[1] * y[0]) % 3, (x[1] + y[1]) % 2)


def inverse(x):
    return ((-((-1) ** x[1]) * x[0]) % 3, x[1])


def labels(s, mul, inv):
    return {mul(x, inv(y)) for x in s for y in s}


def placements(a, b, mul, inv):
    candidates = [mul(inv(a[0]), t) for t in b]
    return {h for h in candidates if all(mul(s, h) in b for s in a)}


def occupancy(a, b, mul, inv):
    return Counter(mul(inv(s), t) for s in a for t in b)


def coordinate(x, a, i, j, cap, mul, inv):
    d = mul(x, inv(a))
    matched = (d == mul(i, inv(j)))
    diagonal = (x == a and i == j)
    return cap * int(diagonal) - int(matched)


def separator(test, seed, cap, mul, inv):
    ix = list(product(test, seed))
    return [[coordinate(s, t, i, j, cap, mul, inv) for t, j in ix] for s, i in ix]


def gram_rows(v):
    return [[sum(x * y for x, y in zip(a, b)) for b in v] for a in v]


def transpose(a):
    return [list(row) for row in zip(*a)]


def dot(a, x):
    return [sum(p * q for p, q in zip(row, x)) for row in a]


def quad(a, x):
    return sum(p * q for p, q in zip(x, dot(a, x)))


def psd(a):
    if transpose(a) != a:
        return False
    x = [[Fraction(v) for v in row] for row in a]
    while x:
        d = x[0][0]
        if d < 0:
            return False
        if d == 0 and any(x[0]):
            return False
        if d:
            x = [[x[i][j] - x[i][0] * x[0][j] * Fraction(1, d)
                  for j in range(1, len(x))] for i in range(1, len(x))]
        else:
            x = [row[1:] for row in x[1:]]
    return True


def determinant(a):
    if not a:
        return 1
    if len(a) == 1:
        return a[0][0]
    out = 0
    for j, u in enumerate(a[0]):
        minor = [row[:j] + row[j + 1:] for row in a[1:]]
        out += (-1) ** j * u * determinant(minor)
    return out


def minors(a):
    acc = []
    for sub in subsets(tuple(range(len(a)))):
        acc.append(determinant([[a[i][j] for j in sub] for i in sub]))
    return acc


def add(x, y):
    return x + y


def neg(x):
    return -x


def bag(a, b, cap, mul, inv):
    d = occupancy(a, b, mul, inv)
    chosen = max(d.values())
    check(chosen == cap, "overlap")
    m = separator(b, a, cap, mul, inv)
    ix = list(product(b, a))
    for u, (b0, a0) in enumerate(ix):
        for v, (b1, a1) in enumerate(ix):
            same = mul(inv(a0), b0) == mul(inv(a1), b1)
            expected = cap * int(u == v) - int(same)
            check(m[u][v] == expected, "fiber entry")
    check(psd(m), "positive source")
    if cap > 0:
        check(not psd(separator(b, a, cap - 1, mul, inv)), "best overlap constant")
    target = separator(a, a, cap, mul, inv)
    omega = [int(s == t) for s in a for t in a]
    check(quad(target, omega) == len(a) * (cap - len(a)), "negative expectation")
    check(psd(target) == (cap == len(a)), "exact full test")
    check(bool(placements(a, b, mul, inv)) == (cap == len(a)), "placement equivalence")


def blocks(s, vals, k):
    return [[vals[x - y][i][j] for y in s for j in range(k)] for x in s for i in range(k)]


def multiply(a, b):
    return [[sum(x * y for x, y in zip(r, c)) for c in transpose(b)] for r in a]


def signed_gram(points, unitaries):
    vals = {}
    for i, x in enumerate(points):
        for j, y in enumerate(points):
            value = multiply(transpose(unitaries[i]), unitaries[j])
            if x - y in vals:
                check(vals[x - y] == value, "function on labels")
            vals[x - y] = value
    return vals


def reflection():
    a = (0, 1, 3)
    b = (3, 2, 0)
    u = [[[1, 0], [0, 1]], [[0, 1], [1, 0]], [[1, 0], [0, -1]]]
    vals = signed_gram(b, u)
    m = blocks(b, vals, 2)
    n = blocks(a, vals, 2)
    rows = [v for pair in u for v in transpose(pair)]
    check(m == gram_rows(rows) and psd(m), "two-level source Gram")
    check(min(minors(m)) == 0 and max(minors(m)) == 1, "source determinants")
    w = [-1, 0, 0, 1, 1, 0]
    check(dot(n, w) == [-x for x in w] and quad(n, w) == -3, "two-level separator")
    check(min(minors(n)) < 0 and not psd(n), "target determinants")
    for i, j in product(range(3), repeat=2):
        check(b[i] - b[j] == a[j] - a[i], "scalar transpose identity")
    check(len(labels(a, add, neg)) == 7 and labels(a, add, neg) == labels(b, add, neg), "Golomb")
    bag(a, b, 2, add, neg)
    cover = list(combinations(a, 2))
    check(set.union(*(labels(t, add, neg) for t in cover)) == labels(a, add, neg), "cover labels")
    for t in cover:
        check(psd(separator(t, a, 2, add, neg)), "common positive source symbol")
    vdiag = [int(i == j) for i in a for j in a]
    check(quad(separator(a, a, 2, add, neg), vdiag) == -3, "common cover separation")
    # Translation of an interval, repeated labels and a strict containing shape.
    bag((0, 1, 2), (5, 6, 7, 9), 3, add, neg)
    v = {0: [[1]], 1: [[1]], 2: [[-1]], 3: [[-1]]}
    v.update({-i: x for i, x in list(v.items())})
    m, n = blocks((0, 1, 3), v, 1), blocks((0, 1, 2), v, 1)
    check(m == gram_rows([[1], [1], [-1]]) and psd(m), "scalar source")
    check(quad(n, [1, -1, 1]) == -3 and not psd(n), "scalar obstruction")
    bag((0, 1, 2), (0, 1, 3), 2, add, neg)


def exhaust(g, mul, inv):
    n = a_count = b_count = 0
    for a in subsets(g):
        for b in subsets(g):
            if not labels(a, mul, inv) <= labels(b, mul, inv):
                continue
            n += 1
            brute = {z for z in g if {mul(a0, z) for a0 in a} <= set(b)}
            check(placements(a, b, mul, inv) == brute, "all right placements")
            c = occupancy(a, b, mul, inv)
            expected = [sum(mul(s, z) in b for s in a) for z in g]
            check([c[z] for z in g] == expected, "all fiber sizes")
            check(bool(brute) == (max(c.values()) == len(a)), "finite equivalence")
            if brute:
                a_count += 1
            else:
                b_count += 1
    return n, a_count, b_count


def choi_example():
    a, b, shift = (0, 1, 2), (5, 6, 7, 9), 5
    w = [[Fraction(3, 5), 0], [Fraction(4, 5), 0], [0, 1]]
    check(multiply(transpose(w), w) == [[1, 0], [0, 1]], "rational isometry")
    inc = {s + shift: w[i] for i, s in enumerate(a)}
    amp = [inc.get(t, [0, 0]) for t in b]
    coeff = [[amp[i][k] * amp[j][l] for j in range(len(b)) for l in range(2)]
             for i in range(len(b)) for k in range(2)]
    check(psd(coeff), "Choi certificate")
    for g in labels(b, add, neg):
        left = [[sum(coeff[2 * i + k][2 * j + l] for i, x in enumerate(b)
                     for j, y in enumerate(b) if x - y == g) for l in range(2)] for k in range(2)]
        p = [[int(x - y == g) for y in a] for x in a]
        check(left == multiply(transpose(w), multiply(p, w)), "compressed interpolation")


def first_obstruction(a, b, mul, inv):
    return min(len(s) for s in subsets(a) if not placements(s, b, mul, inv))


def examples():
    group = tuple(product(range(3), range(2)))
    e = (0, 0)
    for p in group:
        check(compose(p, inverse(p)) == compose(inverse(p), p) == e, "group inverse")
    for a, b, c in product(group, repeat=3):
        check(compose(a, compose(b, c)) == compose(compose(a, b), c), "associative action")
    check(compose((0, 1), (1, 0)) == (2, 1), "reflection times rotation")
    check(compose((1, 0), (0, 1)) == (1, 1), "rotation times reflection")
    a = ((0, 0), (0, 1), (1, 0), (1, 1))
    for a0 in combinations(group, 2):
        check(labels(a0, compose, inverse) == {compose(x, inverse(y)) for x in a0 for y in a0}, "ordered labels")
        for k in group:
            b0 = [compose(x, k) for x in a0]
            check(k in placements(a0, b0, compose, inverse), "right anchor")
    h = (0, 1)
    b = tuple(compose(h, x) for x in a)
    check(labels(a, compose, inverse) == labels(b, compose, inverse) == set(group), "left-translate labels")
    bag(a, b, 3, compose, inverse)
    h2 = (1, 0)
    b2 = tuple(compose(x, h2) for x in a)
    bag(a, b2, 4, compose, inverse)
    # Cyclic wraparound: full group vs the omission of one point.
    z4 = lambda x, y: (x + y) % 4
    n4 = lambda x: (-x) % 4
    bag(tuple(range(4)), (0, 1, 2), 3, z4, n4)
    check(psd([[3 * int(i == j) - 1 for j in range(3)] for i in range(3)]), "cyclic scalar input")
    m = [[3 * int(i == j) - 1 for j in range(4)] for i in range(4)]
    check(quad(m, [1] * 4) == -4 and not psd(m), "cyclic scalar output")
    for a0, b0 in product(combinations(range(4), 3), repeat=2):
        check(bool(placements(a0, b0, z4, n4)), "three of four")
    x = [[2, 1, 3], [1, 2, 4], [0, 2, 1]]
    check(determinant(x) == -7, "signed determinant")
    check(not psd([[1, 1], [0, 1]]), "Hermitian gate")
    check(not psd([[0, 1], [1, 0]]), "zero pivot")
    check(psd([[0, 0], [0, 2]]), "zero row")
    check(psd([[2, 1], [1, 1]]) and not psd([[2, 3], [3, 4]]), "rational complement")
    check(transpose([[2, 3, 5], [7, 11, 13]]) == [[2, 7], [3, 11], [5, 13]], "rectangular transpose")
    check(multiply([[1, 2], [3, 4]], [[0, 1], [2, 3]]) == [[4, 7], [8, 15]], "ordered product")
    check(dot([[1, 2], [2, 1]], [3, -2]) == [-1, 4], "dot products")
    check(len(subsets((0, 1, 2))) == 7, "nonempty subsets")
    check(minors([[2, 1], [1, 2]]) == [2, 2, 3], "all principal minors")
    check(cycadd(4, 3) == 2 and cycneg(3) == 2, "cyclic law")
    reflection()
    choi_example()
    check(first_obstruction((0, 1, 3), (0, 2, 3), add, neg) == 3, "three-point obstruction")
    check(first_obstruction(tuple(range(4)), (0, 1, 2), z4, n4) == 4, "all four required")


def suite(full):
    examples()
    if full:
        z = exhaust(tuple(range(5)), cycadd, cycneg)
        s = exhaust(tuple(product(range(3), range(2))), compose, inverse)
        print("C5 admissible/yes/no:", *z)
        print("S3 admissible/yes/no:", *s)
    print("all exact certificate checks passed")


# Mutation specifications: each pair changes a core calculation, not an expected test result.
CHANGES = [
    ("range(1, len(items) + 1)", "range(1, len(items))"),
    ("(x + y) % 5", "(x - y) % 5"),
    ("(-x) % 5", "x % 5"),
    ("(-1) ** x[1] * y[0]", "(-1) ** y[1] * y[0]"),
    ("(x[1] + y[1]) % 2", "(x[1] + y[1]) % 3"),
    ("-((-1) ** x[1]) * x[0]", "((-1) ** x[1]) * x[0]"),
    ("{mul(x, inv(y)) for x", "{mul(inv(y), x) for x"),
    ("mul(inv(a[0]), t)", "mul(t, inv(a[0]))"),
    ("all(mul(s, h) in b", "all(mul(h, s) in b"),
    ("Counter(mul(inv(s), t)", "Counter(mul(t, inv(s))"),
    ("d = mul(x, inv(a))", "d = mul(inv(x), a)"),
    ("d == mul(i, inv(j))", "d == mul(j, inv(i))"),
    ("(x == a and i == j)", "(x == a or i == j)"),
    ("int(diagonal) - int(matched)", "int(diagonal) + int(matched)"),
    ("ix = list(product(test, seed))", "ix = list(product(seed, test))"),
    ("for x, y in zip(a, b)", "for x, y in zip(a, reversed(b))"),
    ("for row in zip(*a)", "for row in reversed(list(zip(*a)))"),
    ("in zip(row, x)", "in zip(row, reversed(x))"),
    ("in zip(x, dot(a, x))", "in zip(reversed(x), dot(a, x))"),
    ("if transpose(a) != a:", "if transpose(a) == a:"),
    ("if d < 0:", "if d > 0:"),
    ("d == 0 and any(x[0])", "d == 0 and not any(x[0])"),
    ("x[i][j] - x[i][0]", "x[i][j] + x[i][0]"),
    ("Fraction(1, d)", "Fraction(2, d)"),
    ("x = [row[1:] for row in x[1:]]", "x = [[-v for v in row[1:]] for row in x[1:]]"),
    ("return a[0][0]", "return -a[0][0]"),
    ("out += (-1) ** j", "out += 1 ** j"),
    ("a[i][j] for j in sub", "a[i][i] for j in sub"),
    ("return x + y", "return x - y"),
    ("    return -x\n", "    return x\n"),
    ("vals[x - y][i][j]", "vals[y - x][i][j]"),
    ("for c in transpose(b)] for r in a]", "for c in transpose(b)] for r in reversed(a)]"),
    ("multiply(transpose(unitaries[i]), unitaries[j])", "multiply(unitaries[j], transpose(unitaries[i]))"),
    ("vals[x - y] = value", "vals[y - x] = value"),
    ("chosen = max(d.values())", "chosen = min(d.values())"),
    ("coeff[2 * i + k][2 * j + l]", "coeff[2 * i + l][2 * j + k]"),
    ("return min(len(s) for s in subsets(a)", "return min(len(s) - 1 for s in subsets(a)"),
]


def mutate():
    core, rest = Path(__file__).read_bytes().decode("ascii").split("# Mutation specifications:", 1)
    with tempfile.TemporaryDirectory(prefix="toeplitz-") as root:
        for i, (target, replacement) in enumerate(CHANGES):
            lines = core.splitlines(True)
            ids = [j for j, line in enumerate(lines) if target in line]
            if len(ids) != 1:
                raise RuntimeError("nonunique target: " + target)
            j = ids[0]
            lines[j] = lines[j].replace(target, replacement, 1)
            body = ("".join(lines) + "# Mutation specifications:" + rest).encode("ascii")
            p = Path(root, "mutant_%03d.py" % i)
            p.write_bytes(body)
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            r = subprocess.run(cmd + [str(p), "--child"], capture_output=True, timeout=20)
            if r.returncode != 23 or not r.stdout.startswith(b"witness: "):
                raise RuntimeError("survivor or nonmathematical failure: %d %s %r" % (i + 1, target, r.stderr))
    print("one-line physical mutations rejected:", len(CHANGES))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--mutations", action="store_true")
    p.add_argument("--child", action="store_true")
    opts = p.parse_args()
    try:
        suite(not opts.child)
    except Mismatch as ex:
        print("witness:", ex)
        return 23
    if opts.mutations:
        mutate()
    return 0


if __name__ == "__main__":
    sys.exit(main())
