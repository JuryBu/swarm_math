"""Integer checks for the trigonal section-incidence calculation."""
import ast
import itertools
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path


def demand(test, label):
    if not test:
        raise ValueError(label)


class Poly:
    """Sparse polynomials with integer coefficients. A sorted tuple names a monomial."""

    def __init__(self, data):
        self.data = {k: v for k, v in data.items() if v}

    @staticmethod
    def lift(value):
        if isinstance(value, Poly):
            return value
        return Poly({(): value})

    def __add__(self, other):
        out = Counter(self.data)
        out.update(self.lift(other).data)
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.data.items()})

    def __sub__(self, other):
        return self + (-self.lift(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        out = Counter()
        for m, a in self.data.items():
            for n, b in self.lift(other).data.items():
                out[tuple(sorted(m + n))] += a * b
        return Poly(out)

    __rmul__ = __mul__

    def __eq__(self, other):
        return self.data == self.lift(other).data


def var(*names):
    return tuple(Poly({(n,): 1}) for n in names)


def det(a, b, c, d):
    return a * d - b * c


def matrix_product(left, right):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*right)] for row in left]


def scroll():
    # e is bounded a priori by the nonnegative intersection (8-3e)/2.
    allowed = []
    for e in range(9):
        twice_b = 8 + 3 * e
        if twice_b % 2:
            continue
        b = twice_b // 2
        intersection = b - 3 * e
        if intersection < 0:
            continue
        canonical = 4 * b - 6 * e - 6
        demand(canonical == 10, "adjunction")
        # Trace-free summands have degrees -(8-e)/2 and -(8+e)/2.
        a = (8 - e) // 2
        g = 8 - a
        h = [i + 1 + max(i - a + 1, 0) + max(i - g + 1, 0) for i in (2, 3)]
        allowed.append((e, b, intersection, h[0], h[1]))
    demand(allowed == [(0, 4, 4, 3, 4), (2, 7, 1, 3, 5)], "scroll")
    demand([10 - j * 3 for j in (2, 3)] == [4, 1], "residual degrees")


def sieve():
    actual = set()
    for d in range(6):
        for h in range(1, (2 if d >= 3 else 1) + 1):
            for k in range((0 if d == 0 else (2 if d >= 4 else 1)) + 1):
                n = 6 - d + k
                m = 5 - d + h
                for rank in range(max(0, m + k - 4), min(m, n) + 1):
                    r = m + k - rank
                    actual.add((d, h, k, n, m, rank, r))
    expected = set()
    for d, h, k, n, m, rank, r in itertools.product(
            range(6), (1, 2), range(3), range(1, 8), range(1, 7), range(7), range(5)):
        if (h > 1 and d < 3) or (k and d == 0) or (k > 1 and d < 4):
            continue
        if h - m != d - 5 or n - k != 6 - d:
            continue
        if rank <= min(n, m) and r == m - rank + k and r + 1 == h + n - rank:
            expected.add((d, h, k, n, m, rank, r))
    demand(actual == expected, "sieve")
    demand(Counter(row[2] for row in actual) == {0: 33, 1: 28, 2: 11}, "counts")
    for d, h, k, n, m, _, _ in actual:
        if k == 2:
            demand(n > m and d >= 4, "no zero row")
            for e in (0, 2):
                for exceptional_point in (False, True):
                    ker = 2 if d == 4 or (e == 2 and exceptional_point) else 1
                    span = 2 * n - ker
                    demand(span - m >= 3 or (d, h, e, exceptional_point) == (5, 2, 2, True),
                           "minor dimensions")
    return len(actual)


def scroll_tensors():
    # A pair labels the scroll summand and the exponent in a pullback binary form.
    # A chosen nonbranch or branch point can be placed at zero on the base:
    # a single point condition only uses evaluation, not a derivative.
    sets = [
        ([(0, 0), (0, 1), (1, 0), (1, 1)], 6, 2),
        ([(0, 0), (0, 1), (0, 2), (1, 0)], 6, 2),
        ([(0, 1), (1, 0), (1, 1)], 5, 1),
        ([(0, 1), (0, 2), (1, 0)], 5, 1),
        ([(0, 0), (0, 1), (0, 2)], 4, 2),
    ]
    for cols, image, kernel in sets:
        products = [(summand, i + j) for summand, i in cols for j in (0, 1)]
        demand(len(set(products)) == image and len(products) - image == kernel, "scroll tensor")
    independent = [(summand, i) for summand in (0, 1) for i in (0, 1, 2)]
    demand(len(set(independent)) == 6, "other ruling")
    demand([t for t in range(3) if 1 + 3 * t >= 5] == [2], "cubic gcd")
    for fiber in ((1, 1, 1), (2, 1), (3,)):
        demand(sum(fiber) == 3 and sum(2 * i for i in fiber) + 1 == 7, "fiber multiplicities")


def tensors():
    a, b, c, d, t, w = var("a", "b", "c", "d", "t", "w")
    # On the chart a != 0 two invertible fraction-free base changes work for ALL tensors.
    # Permuting to any nonzero pivot covers every nonzero tensor. Then swap columns.
    m = [[a, b], [c, d]]
    left = [[1, 0], [-c, a]]
    right = [[a, -b], [0, a]]
    diagonal = matrix_product(matrix_product(left, m), right)
    disc = det(a, b, c, d)
    demand(diagonal == [[a * a, 0], [0, a * disc]], "tensor pivots")
    anti = matrix_product(diagonal, [[0, 1], [1, 0]])
    demand(anti == [[0, a * a], [a * disc, 0]], "off diagonal")
    for m0 in ([[1, 0], [0, 0]], [[1, 0], [0, 1]], [[0, 0], [0, 0]]):
        flip = matrix_product(m0, [[0, 1], [1, 0]])
        demand(flip[0][0] == flip[1][1] == 0, "normal forms")
    # Rank-one projected relation: matrix [[0,a],[b,c]] on both direction charts.
    for direction, want in (([[1], [t]], [[a * t], [b + c * t]]), ([[t], [1]], [[a], [b * t + c]])):
        value = matrix_product([[0, a], [b, c]], direction)
        demand(value == want, "rank-one charts")
    # Rank-two projected relation: rank-one evaluations cannot equal its antidiagonal.
    demand(det(0, 1, 1, 0) == -1 and det(t, w, t * a, w * a) == 0, "projected rank two")


def general_charts():
    tau, z, p = var("tau", "z", "p")
    q = list(var("x", "y", "v", "w"))
    # Independent coefficients, including terms involving tau after substitution.
    for n in (2, 3, 4):
        for pivot in range(n):
            direction = q[:n]
            direction[pivot] = Poly.lift(1)
            cols = [tau * x for x in direction]
            for i in range(2):
                coeff = [p + (j + i + 1) * z + sum(cols) * (j + 1) for j in range(n)]
                total = sum(a * x for a, x in zip(coeff, cols))
                divided = sum(a * x for a, x in zip(coeff, direction))
                demand(total == tau * divided, "simultaneous division")
                central = sum((p + (j + i + 1) * z) * x for j, x in enumerate(direction))
                demand(divided - central == sum(cols) * sum((j + 1) * x for j, x in enumerate(direction)),
                       "exceptional restriction")
    # Cauchy-Binet for two covectors and a 2 by 3 target projection.
    a, b, c, d, e, f = var("a", "b", "c", "d", "e", "f")
    u, v, w, x, y, zz = var("u", "v", "w", "x", "y", "zz")
    out = matrix_product([[a, b, c], [d, e, f]], [[u, x], [v, y], [w, zz]])
    lhs = det(out[0][0], out[0][1], out[1][0], out[1][1])
    minors = det(a, b, d, e) * det(u, x, v, y) + det(a, c, d, f) * det(u, x, w, zz)
    minors += det(b, c, e, f) * det(v, y, w, zz)
    demand(lhs == minors, "minor combination")


def resultant():
    a, b, c, z, w, u, v, t = var("a", "b", "c", "z", "w", "u", "v", "t")
    # Norm mod w^2+u*w+v of the remainder a+b*w.
    norm = det(a, -v * b, b, a - u * b)
    demand(norm == a * a - u * a * b + v * b * b, "norm")
    # Norm of a quadratic after subtracting its leading coefficient times the modulus.
    rem0 = a - c * v
    rem1 = b - c * u
    shifted = det(rem0, -v * rem1, rem1, rem0 - u * rem1)
    sylvester = [[1, u, v, 0], [0, 1, u, v], [c, b, a, 0], [0, c, b, a]]
    full = Poly.lift(0)
    for perm in itertools.permutations(range(4)):
        sign = (-1) ** sum(perm[i] > perm[j] for i in range(4) for j in range(i + 1, 4))
        term = sign
        for i in range(4):
            term = term * sylvester[i][perm[i]]
        full += term
    demand(full == shifted, "resultant")
    disc = u * u - 4 * v
    demand(4 * norm == (2 * a - u * b) * (2 * a - u * b) - disc * b * b, "completed square")
    # A projective line through w^2 has coefficients (1+z*c,z*b,z*a).
    linear = -4 * a
    quadratic = b * b - 4 * c * a
    demand((z * b) * (z * b) - 4 * (1 + z * c) * z * a == z * linear + z * z * quadratic,
           "contact with conic")
    for order in (1, 2):
        delta = z if order == 1 else z * z
        for aa, bb, eq in ((t * w, t, w * w - delta), (t, t * w, 1 - delta * w * w)):
            demand(aa * aa - delta * bb * bb == t * t * eq, "collision charts")
    demand((a - z * b) * (a + z * b) == a * a - z * z * b * b, "double contact")


def centers():
    for d, bound in ((3, 2), (4, 1), (5, 0)):
        demand(11 - 2 * d == {3: 5, 4: 3, 5: 1}[d], "tangent degrees")
        for t in range(bound + 1):
            demand(6 - d - t >= 1, "quot margin")
            for a in range(-2, 5):
                exceptional = 1 + t + (a - 1)
                demand(exceptional == a + t, "selected divisor")
    demand(11 - 3 == 8 and 5 - (8 - 5) == 2, "three evaluations")


def format_checks(raw):
    demand(raw.endswith(b"\n") and b"\r" not in raw and not raw.startswith(b"#!"), "line endings")
    data = raw.decode("ascii")
    demand(max(map(len, data.splitlines())) <= 115, "line width")
    tree = ast.parse(data, feature_version=(3, 9))
    forbidden = (ast.Div, ast.Assert)
    for node in ast.walk(tree):
        demand(not isinstance(node, forbidden), "syntax")
        if isinstance(node, ast.Constant):
            demand(type(node.value).__name__ not in ("fl" + "oat", "complex"), "numeric literal")
    demand(".bit_" + "count(" not in data and ("fl" + "oat") not in data, "source words")


def mutations(raw):
    cases = (
        ("8 + 3 * e", "8 + 2 * e", "adjunction"),
        ("intersection < 0", "intersection < 2", "scroll"),
        ("r = m + k - rank", "r = m - k - rank", "sieve"),
        ("m + k - 4),", "m + k - 3),", "sieve"),
        ("else 1) + 1):", "else 0) + 1):", "sieve"),
        ("(2 if d >= 4 else 1)", "(2 if d >= 5 else 1)", "sieve"),
        ("i + j) for summand", "i * j) for summand", "scroll tensor"),
        ("1 + 3 * t >= 5", "1 + 3 * t >= 4", "cubic gcd"),
        ("span = 2 * n - ker", "span = n - ker", "minor dimensions"),
        ("[-c, a]]", "[c, a]]", "tensor pivots"),
        ("[[a, -b]", "[[a, b]", "tensor pivots"),
        ("[[a * t],", "[[a + t],", "rank-one charts"),
        ("tau * divided,", "tau + divided,", "simultaneous division"),
        ("sum(cols) * (j + 1)", "sum(cols) * (j + 2)", "exceptional restriction"),
        ("minors += det", "minors -= det", "minor combination"),
        ("norm = det(a, -v", "norm = det(a, v", "norm"),
        ("rem1 = b - c * u", "rem1 = b + c * u", "resultant"),
        ("disc = u * u - 4", "disc = u * u + 4", "completed square"),
        ("linear = -4 * a", "linear = -3 * a", "contact with conic"),
        ("1 - delta * w * w", "1 + delta * w * w", "collision charts"),
        ("(a + z * b) ==", "(a - z * b) ==", "double contact"),
        ("((3, 2), (4, 1), (5, 0))", "((3, 2), (4, 2), (5, 0))", "quot margin"),
        ("1 + t + (a - 1)", "1 + t + (a - 2)", "selected divisor"),
    )
    text = raw.decode("ascii")
    body, marker, rest = text.partition("\ndef mutations(")
    demand(marker != "", "mutation split")
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (before, after, error) in enumerate(cases):
            demand(body.count(before) == 1, "mutation anchor " + str(idx))
            changed = body.replace(before, after) + marker + rest
            dst = Path(tmp).joinpath("variant_" + str(idx) + ".py")
            dst.write_bytes(changed.encode("ascii"))
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(dst)]
                run = subprocess.run(cmd, capture_output=True, timeout=30)
                demand(run.returncode != 0 and run.stderr.rstrip().endswith(("ValueError: " + error).encode()),
                       "survived or misdiagnosed: " + str(idx) + " " + repr(run.stderr[-120:]))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    path = Path(__file__)
    raw = path.read_bytes()
    format_checks(raw)
    scroll()
    count = sieve()
    scroll_tensors()
    tensors()
    general_charts()
    resultant()
    centers()
    demand(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    if sys.argv[1:]:
        mutations(raw)
    print("OK | Maroni 0,2 | arithmetic tuples " + str(count) + " (33,28,11)")
    print("OK | polynomial identities | projected ranks 0,1,2 | moving resultant | Quot margins 1,1,1")


if __name__ == "__main__":
    main()
