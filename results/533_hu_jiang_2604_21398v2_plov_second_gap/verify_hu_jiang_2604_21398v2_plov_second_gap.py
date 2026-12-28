"""Exact checks for polynomial growth bounds and mixed index obstructions."""
import itertools
import math
import hashlib
import subprocess
import sys
import tempfile
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(truth, name):
    if not truth:
        raise ValueError(name)


def compositions(d, r):
    for gaps in itertools.combinations(range(1, d), r):
        yield tuple(b - a for a, b in zip((0,) + gaps, gaps + (d,)))


def parts(n, k):
    if not n:
        yield ()
    for i in range(1, min(n, k) + 1):
        for tail in parts(n - i, i):
            yield (i,) + tail


def spectrum(d, r):
    return {sum(x * x for x in a) for a in parts(d, r + 1) if a[0] == r + 1}


def atoms(k, d, n):
    return [a for a in itertools.combinations_with_replacement(range(k + 1), d) if sum(a) == n]


def moved(a, i, step):
    b = list(a)
    b.remove(i)
    b.append(i + step)
    return tuple(sorted(b))


def weights(k, a, step):
    out = {}
    for i in set(a):
        coef = (k - i) if step == 1 else i
        if coef:
            out[moved(a, i, step)] = a.count(i) * coef
    return out


def action(k, vec, step):
    out = {}
    for a, v in vec.items():
        for b, w in weights(k, a, step).items():
            out[b] = out.get(b, 0) + v * w
    return out


def rank(rows):
    a = [list(map(Fraction, row)) for row in rows]
    p = 0
    for j in range(len(a[0])):
        i = next((h for h in range(p, len(a)) if a[h][j]), None)
        if i is None:
            continue
        a[p], a[i] = a[i], a[p]
        for h in range(p + 1, len(a)):
            c = Fraction(a[h][j], a[p][j])
            a[h] = [y - c * x for x, y in zip(a[p], a[h])]
        p += 1
    return p


def incidence(k, d, n):
    low, high = atoms(k, d, n - 1), atoms(k, d, n)
    rows = []
    for a in low:
        w = {moved(a, i, 1): a.count(i) for i in set(a) if i < k}
        rows.append([w.get(b, 0) for b in high])
    return rows


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1) ** j * x * det([b[:j] + b[j + 1:] for b in a[1:]]) for j, x in enumerate(a[0]))


def kernel(x):
    f = 0
    for i, j in itertools.combinations(range(5), 2):
        s = [h for h in range(5) if h not in (i, j)]
        v = math.prod((x[h] - x[l]) ** 2 for h, l in itertools.combinations(s, 2))
        f += (x[i] - x[j]) ** 4 * v
    return f


def seven_kernel(x):
    total = 0
    for i, j in itertools.combinations(range(7), 2):
        other = tuple(x[h] for h in range(7) if h not in (i, j))
        total += (x[i] - x[j]) ** 4 * kernel(other)
    return total


def ab_top(x, blocks):
    if not blocks:
        return 1
    b = blocks[0]
    value = 0
    for group in itertools.combinations(range(len(x)), b):
        others = tuple(x[i] for i in range(len(x)) if i not in group)
        factor = math.prod((x[i] - x[j]) ** 2 for i, j in itertools.combinations(group, 2))
        value += factor * ab_top(others, blocks[1:])
    return value


@lru_cache(None)
def cap(t):
    r = len(t) - 1
    if not r:
        return 0
    d = sum(t)
    child = cap(t[:-1])
    if child < 0:
        return -1
    end = sum(2 * i * v for i, v in enumerate(t))
    branches = [2 * r * h + (r - 1) * (d - h) for h in range(t[-1])]
    branches.append(2 * r * t[-1] + child)
    b = min(r * d, max(branches))
    b -= b % 2
    if (d, r) == (5, 2):
        b = min(b, 8)
    if (d, r) == (7, 2):
        b = min(b, 12)
    return b if b >= end else -1


def bound(d, r):
    return max(cap(t) for t in compositions(d, r))


def orbit(n, t):
    j = [[0 if b < a else math.prod(t - z for z in range(b - a)) // math.factorial(b - a)
          for b in range(n)] for a in range(n)]
    return [[sum(j[h][a] * j[h][b] for h in range(n)) for b in range(n)] for a in range(n)]


def joined(mats, n):
    return [[sum(a[i][j] for a in mats) for j in range(n)] for i in range(n)]


def mixed(xs):
    n = len(xs)
    mats = [orbit(n, x) for x in xs]
    return sum((-1) ** (n - h) * det(joined(a, n)) for h in range(n + 1)
               for a in itertools.combinations(mats, h))


def difference(values):
    while len(values) > 1:
        values = [b - a for a, b in zip(values, values[1:])]
    return values[0]


def geometry():
    xs = (-1, 0, 2)
    check(mixed((-3, 2)) == 27, "quadratic orbit pairing")
    check(mixed(xs) == mixed(tuple(i + 4 for i in xs)) > 0, "projection formula")
    top = difference([mixed(tuple(i * t for i in xs)) for t in range(7)])
    vand = math.prod((i - j) ** 2 for i, j in itertools.combinations(xs, 2))
    check(4 * top == math.factorial(6) * vand, "leading dynamical polynomial")
    for n in (2, 3):
        vals = [det(joined([orbit(n, u) for u in range(t)], n)) for t in range(n * n + 2)]
        lead = difference(vals[:-1])
        check(difference(vals) == 0 and lead > 0, "orbit-sum degree")
        if n == 3:
            check(Fraction(lead, math.factorial(9)) == Fraction(1, 8640), "moment determinant")
        for t in (2, 3):
            check(sum(mixed(z) for z in itertools.product(range(t), repeat=n)) == math.factorial(n) * vals[t],
                  "polarized grid sum")


def checks():
    geometry()
    check(action(3, {(0, 0): 1}, 1) == {(0, 1): 6}, "raising orientation")
    check(rank([[1, 2], [2, 4]]) == 1, "dependent rows")
    for k in range(1, 6):
        for d in range(1, 5):
            for a in itertools.combinations_with_replacement(range(k + 1), d):
                v = {a: 1}
                dr = action(k, action(k, v, 1), -1)
                rd = action(k, action(k, v, -1), 1)
                for b in set(dr) | set(rd) | {a}:
                    expected = d * k - 2 * sum(a) if a == b else 0
                    check(dr.get(b, 0) - rd.get(b, 0) == expected, "commutator")
            for n in range(1, k * d + 1):
                rows = incidence(k, d, n)
                check(rank(rows) == min(len(rows), len(rows[0])), "rectangular rank")
    rows = incidence(4, 5, 10)
    check((len(rows), len(rows[0]), rank(rows)) == (11, 12, 11), "middle nullity")
    a = ((0, 1, 3), (0, 2, 2), (1, 1, 2))
    b = ((0, 2, 3), (1, 2, 2), (1, 1, 3))
    w = incidence(3, 3, 5)
    cyc = [[w[atoms(3, 3, 4).index(x)][atoms(3, 3, 5).index(y)] for y in b] for x in a]
    check(cyc == [[1, 0, 1], [2, 1, 0], [0, 2, 1]], "cycle weights")
    pts = (-2, -1, 0, 1)
    m = [[kernel((-1, 0, 1, a, b)) for b in pts] for a in pts]
    check(m == [[1872, 208, 208, 1872], [208, 0, 16, 256], [208, 16, 0, 16], [1872, 256, 16, 0]], "gram")
    check(det(m) == 245366784 and det([x[:2] for x in m[:2]]) == -43264, "mixed index")
    rows = incidence(4, 7, 14)
    check((len(rows), len(rows[0]), rank(rows)) == (23, 24, 23), "sevenfold nullity")
    w = [[seven_kernel((-1, -1, 0, 0, 1, i, j)) for j in pts] for i in pts]
    check(det(w) == 1424863789056 and det([x[:2] for x in w[:2]]) == -4260096, "sevenfold inertia")
    check(spectrum(7, 2) == {13, 15, 17, 19} and bound(7, 2) == 12, "sevenfold spectrum")
    for a in [(-1, 2, 0, 3, 4), (0, 0, 1, 1, 2)]:
        check(kernel(tuple(3 * x + 7 for x in a)) == 3 ** 10 * kernel(a) > 0, "homogeneous shift")
        check(kernel(a[::-1]) == kernel(a), "symmetric")
    check(ab_top((0, 1, 3), (2, 1)) == 14, "complement factors")
    for t, p in [((3, 1, 1), 6), ((3, 2), 8)]:
        xs = (0, 1, 2, 3, 4)
        f = ab_top(xs, t)
        check(ab_top(tuple(2 * v - 1 for v in xs), t) == 2 ** p * f > 0, "abelian degree")
        g = [[ab_top((-1, 0, 1, i, j), t) for j in pts] for i in pts]
        check(det(g) <= 0, "abelian Hodge control")
        check(all(g[i][j] ** 2 >= g[i][i] * g[j][j] for i in range(4) for j in range(4)), "KT")
    check([spectrum(5, r) for r in range(5)] == [{5}, {7, 9}, {11, 13}, {17}, {25}], "fivefold")
    for d in range(3, 66):
        r = d - 2
        check(bound(d, r) == r * (r + 1), "submaximal degree")
        check(cap((2,) + (1,) * r) == r * (r + 1), "attainment")
        for j in range(1, r + 1):
            t = (1,) * j + (2,) + (1,) * (r - j)
            check(cap(t) < 0, "positive endpoint contradiction")
    for d in range(2, 14):
        for r in range(d):
            s = spectrum(d, r)
            check(max(s) <= d + bound(d, r), "no abelian false exclusion")
            check(min(s) == d + r * (r + 1), "sharp lower bound")
            check((max(s) == (r + 1) * d) == (d % (r + 1) == 0), "abelian divisibility")
    check((bound(8, 4), bound(9, 5)) == (30, 42), "additional bounds")
    check(bound(8, 2) == 16 and max(spectrum(8, 2)) == 22, "unresolved center")
    print("PASS: center, ranks, mixed index, fivefold, prefix sieve, geometric controls")


# Mutation specifications apply only to the mathematical source above.
def mutations():
    changes = [
        ("tuple(b - a for a, b", "tuple(b - a + 1 for a, b"),
        ("range(1, min(n, k) + 1)", "range(1, min(n, k))"),
        ("parts(n - i, i)", "parts(n - i, i - 1)"),
        ("sum(x * x for x in a)", "sum(x * (x + 1) for x in a)"),
        ("if a[0] == r + 1", "if a[0] <= r + 1"),
        ("if sum(a) == n", "if sum(a) == n + 1"),
        ("b.append(i + step)", "b.append(i - step)"),
        ("(k - i) if step", "(k - i + 1) if step"),
        ("step == 1 else i", "step == 1 else i + 1"),
        ("a.count(i) * coef", "coef"),
        ("out.get(b, 0) + v * w", "out.get(b, 0) - v * w"),
        ("y - c * x", "y + c * x"),
        ("p += 1", "p += 2"),
        ("moved(a, i, 1): a.count(i)", "moved(a, i, 1): 1"),
        ("if i < k}", "if i < k - 1}"),
        ("(-1) ** j * x", "1 ** j * x"),
        ("range(5), 2", "range(4), 2"),
        ("range(5) if h not in (i, j)", "range(5) if h != i"),
        ("(x[h] - x[l]) ** 2", "(x[h] - x[l]) ** 4"),
        ("(x[i] - x[j]) ** 4 * v", "(x[i] - x[j]) ** 2 * v"),
        ("(x[i] - x[j]) ** 2 for i, j", "(x[i] - x[j]) ** 4 for i, j"),
        ("if i not in group", "if i in group"),
        ("r = len(t) - 1", "r = len(t)"),
        ("d = sum(t)", "d = sum(t) + 1"),
        ("2 * i * v for i, v", "2 * (i + 1) * v for i, v"),
        ("(r - 1) * (d - h)", "r * (d - h)"),
        ("in range(t[-1])]", "in range(t[-1] + 1)]"),
        ("2 * r * t[-1] + child", "2 * r * t[-1] - child"),
        ("min(r * d, max(branches))", "min(r * d - 1, max(branches))"),
        ("b -= b % 2", "b += b % 2"),
        ("b = min(b, 8)", "b = min(b, 10)"),
        ("if b >= end else -1", "if b > end else -1"),
        ("d * k - 2 * sum(a)", "d * k - sum(a)"),
        ("b = min(b, 12)", "b = min(b, 14)"),
        ("** 4 * kernel(other)", "** 2 * kernel(other)"),
        ("j[h][a] * j[h][b]", "j[a][h] * j[h][b]"),
        ("(-1) ** (n - h) * det", "1 ** (n - h) * det"),
        ("3 ** 10 * kernel(a)", "3 ** 9 * kernel(a)"),
    ]
    source = Path(__file__).read_bytes().decode("ascii")
    prefix = source.split("# Mutation specifications", 1)[0]
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    child_arg = "--child=" + str(sys.flags.optimize)
    killed = []
    reasons = hashlib.sha256()
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(changes, 1):
            check(prefix.count(old) == 1 and "\n" not in old + new, "mutation patch")
            path = Path(tmp, "mutant.py")
            path.write_bytes(source.replace(old, new, 1).encode("ascii"))
            result = subprocess.run([sys.executable] + flags + [str(path), child_arg], capture_output=True)
            check(result.returncode == 1 and b"REJECT " in result.stderr, "survived " + str(i))
            killed.append(str(i))
            reasons.update(str(i).encode("ascii") + b":" + result.stderr)
    print("KILLED " + ",".join(killed))
    print("REJECTION-DIGEST " + reasons.hexdigest())


if __name__ == "__main__":
    try:
        for arg in sys.argv[1:]:
            if arg.startswith("--child="):
                same = arg == "--child=" + str(sys.flags.optimize)
                if not (sys.flags.no_site and sys.dont_write_bytecode and same):
                    sys.exit(3)
        checks()
        if "--mutations" in sys.argv:
            mutations()
    except (ValueError, IndexError, RecursionError, ZeroDivisionError) as error:
        print("REJECT " + str(error), file=sys.stderr)
        sys.exit(1)
