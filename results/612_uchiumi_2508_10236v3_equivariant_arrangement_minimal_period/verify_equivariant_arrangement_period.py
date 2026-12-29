"""Exact finite certificates for equivariant arrangement periods. All mathematics is integral."""

import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
if not sys.version_info >= (3, 9):
    raise RuntimeError("Python 3.9 or newer is required")

combs = itertools.combinations
prod = math.prod
gcd = math.gcd
lcm = math.lcm


def eq(actual, expected):
    if actual != expected:
        raise ValueError("certificate mismatch: %r vs %r" % (actual, expected))


def divs(n):
    return [e for e in range(1, n + 1) if n % e == 0]  # m01


def determinant(a):
    if not a:
        return 1  # m02
    if len(a) == 1:
        return a[0][0]  # m03
    return sum((-1) ** i * x * determinant(tuple(b[:i] + b[i + 1:] for b in a[1:]))
               for i, x in enumerate(a[0]))  # m04


def smith(rows, n):
    """Complete nonzero Smith diagonal via consecutive determinantal divisors."""
    previous = 1  # m05
    result = []
    for k in range(1, min(n, len(rows)) + 1):  # m06
        g = 0  # m07
        for rr in combs(rows, k):
            for cc in combs(range(n), k):
                m = tuple(tuple(r[c] for c in cc) for r in rr)
                g = gcd(g, abs(determinant(m)))  # m08
        if not g:
            break
        result.append(g // previous)  # m09
        previous = g  # m10
    return tuple(result)


def exact_orders(inv):
    n = inv[-1] if inv else 1  # m11
    out = {}
    for e in divs(n):
        killed = prod(gcd(e, s) for s in inv)  # m12
        out[e] = killed - sum(v for d, v in out.items() if e % d == 0)  # m13
    return out


def eye(n):
    return tuple(tuple(int(i == j) for j in range(n)) for i in range(n))  # m14


def mm(a, b):
    return tuple(tuple(sum(x * y for x, y in zip(row, col)) for col in zip(*b)) for row in a)  # m15


def cyclic(g):
    i = eye(len(g))
    a = [i]
    x = mm(g, i)
    while x != i:
        if len(a) >= 12:
            raise ValueError("not a short cyclic action")
        a.append(x)
        x = mm(g, x)  # m16
    return a


def difference(g):
    return tuple(tuple(x - int(i == j) for j, x in enumerate(r)) for i, r in enumerate(g))  # m17


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))  # m18


def direct(mats, h, q):
    good = {x for x in itertools.product(range(q), repeat=len(mats[0])) if all(dot(a, x) % q for a in h)}  # m19
    counts = [0] * len(mats)
    orbs = set()
    for x in good:
        images = []
        for j, g in enumerate(mats):
            y = tuple(dot(row, x) % q for row in g)  # m20
            if y not in good:
                raise ValueError("image outside complement")
            counts[j] += int(y == x)  # m21
            images.append(y)
        orbs.add(min(images))  # m22
    return counts, len(orbs)


def table(g, h):
    n = len(g)
    raw = {}
    bound = 1
    for size in range(len(h) + 1):  # m23
        for subset in combs(h, size):
            inv = smith(difference(g) + subset, n)  # m24
            k = n - len(inv)  # m25
            if inv:
                bound = lcm(bound, inv[-1])  # m26
            for d, v in exact_orders(inv).items():
                key = (k, d)
                raw[key] = raw.get(key, 0) + (-1) ** size * v  # m27
    return {key: v for key, v in raw.items() if v}, bound


def value(data, q):
    return sum(v * q ** k for (k, d), v in data.items() if q % d == 0)  # m28


def period(data):
    return lcm(1, *(d for (k, d), v in data.items() if v))  # m29


def harmonics(data):
    result = {}
    for (k, d), v in data.items():
        for e in divs(d):
            a = (k, e)
            result[a] = result.get(a, 0) + Fraction(v, d)  # m30
    return {a: v for a, v in result.items() if v}


def average(tables):
    a = {}
    for t in tables:
        for key, v in t.items():
            a[key] = a.get(key, 0) + Fraction(v, len(tables))  # m31
    return {key: v for key, v in a.items() if v}


def cycle(m):
    return tuple(tuple(int(j == (i + 1) % m) for j in range(m)) for i in range(m))  # m32


def units():
    eq(divs(12), [1, 2, 3, 4, 6, 12])
    eq(determinant(()), 1)
    eq(determinant(((3,),)), 3)
    eq(determinant(((1, 2), (5, 7))), -3)
    eq(smith(((6, 0, 0), (0, 10, 0)), 3), (2, 30))
    eq(smith(((0, 0), (0, 0)), 2), ())
    eq(smith(((2, 0), (0, 8)), 2), (2, 8))
    eq(exact_orders((2, 8)), {1: 1, 2: 3, 4: 4, 8: 8})
    eq(exact_orders(()), {1: 1})
    s = ((0, 1), (1, 0))
    eq(eye(2), ((1, 0), (0, 1)))
    eq(mm(((1, 2), (3, 4)), s), ((2, 1), (4, 3)))
    eq(cyclic(s), [eye(2), s])
    eq(cycle(3), ((0, 1, 0), (0, 0, 1), (1, 0, 0)))
    eq(len(cyclic(cycle(3))), 3)
    eq(difference(s), ((-1, 1), (1, -1)))
    eq(dot((2, 3), (5, -2)), 4)
    eq(direct(cyclic(s), ((1, 1),), 4), ([12, 2], 7))
    eq(direct(cyclic(((-1, 0), (0, 1))), ((1, 0),), 3), ([6, 0], 3))
    t = {(0, 1): -1, (0, 2): -1, (1, 1): 1}
    eq(table(s, ((1, 1),)), (t, 2))
    eq(value(t, 6), 4)
    eq(period(t), 2)
    eq(harmonics(t), {(0, 1): Fraction(-3, 2), (0, 2): Fraction(-1, 2), (1, 1): 1})
    eq(average([t, {(0, 1): 1}]), {(0, 2): Fraction(-1, 2), (1, 1): Fraction(1, 2)})


def experiments():
    neg = ((-1, 0), (0, -1))
    ref = ((-1, 0), (0, 1))
    rot = ((0, 1), (-1, 0))
    cases = [
        ("collapse", neg, ((1, 0), (0, 1), (1, -1)), (1, 2, 1, 1)),
        ("equality", neg, ((1, 0),), (1, 2, 2, 2)),
        ("swap", cycle(2), ((1, 1),), (1, 1, 2, 2)),
        ("rotation", rot, ((2, -1), (1, 2)), (5, 2, 10, 10)),
        ("average_cancel", ref, ((1, 1), (-1, 1)), (2, 2, 2, 2)),
        ("orbit_polynomial", cycle(2), ((2, 1), (1, 2)), (3, 1, 3, 1)),
        ("lower_drop", ((-1, 0, 0), (0, -1, 0), (0, 0, 1)),
         ((0, 1, 0), (1, 1, 0), (1, 0, 2), (-1, 0, 2)), (4, 2, 4, 4)),
        ("cyclic3", cycle(3), ((1, 1, 1),), (1, 1, 3, 3)),
        ("cyclic4", cycle(4), ((1, 1, 1, 1),), (1, 1, 4, 4)),
    ]
    for label, g, h, expected in cases:
        group = cyclic(g)
        tabs = [table(v, h) for v in group]
        cs = [x[0] for x in tabs]
        b = average(cs)
        e = lcm(1, *(table(v, ())[1] for v in group))
        p = lcm(1, *(period(t) for t in cs))
        eq((period(cs[0]), e, p, period(b)), expected)
        for v, (t, bound) in zip(group, tabs):
            eq(bound % period(t), 0)
            eq(period(harmonics(t)), period(t))
            r = len(g) - len(smith(difference(v), len(g)))
            for (k, d), val in t.items():
                eq((-1) ** (r - k) * val > 0, True)
        eq(period(harmonics(b)), period(b))
        if label == "lower_drop":
            eq(tabs[1], ({(1, 2): 1, (0, 2): -2}, 4))
        if label == "average_cancel":
            eq((0, 2) not in b and (0, 2) in cs[0] and (0, 2) in cs[1], True)
        for q in range(1, 9):
            fixed, orbits = direct(group, h, q)
            eq([value(t, q) for t in cs], fixed)
            eq(value(b, q), orbits)
        print("%s: nA=%d nG=%d P=%d P_orbit=%d, direct q=1..8" % ((label,) + expected))


def mutations():
    # Replacements affect a unique tagged physical source line, never test constants.
    edits = [
        ("n % e == 0", "n % e != 0"), ("return 1", "return -1"), ("a[0][0]", "-a[0][0]"),
        ("enumerate(a[0])", "enumerate(a[0][::-1])"), ("previous = 1", "previous = 2"),
        ("len(rows)) + 1", "len(rows))"), ("g = 0", "g = 1"), ("gcd(g, abs", "max(g, abs"),
        ("g // previous", "g * previous"), ("previous = g", "previous = 1"),
        ("inv[-1]", "inv[0]"), ("gcd(e, s)", "gcd(1, s)"), ("killed - sum", "killed + sum"),
        ("i == j", "i != j"), ("x * y", "x + y"), ("mm(g, x)", "mm(g, i)"),
        ("x - int", "x + int"), ("x * y", "x + y"), ("if all(", "if not all("),
        ("dot(row, x) % q", "dot(row, x) % (q + 1)"), ("y == x", "y != x"), ("min(images)", "x"),
        ("len(h) + 1", "len(h)"), ("difference(g) + subset", "difference(g)"),
        ("n - len(inv)", "len(inv)"), ("lcm(bound, inv[-1])", "gcd(bound, inv[-1])"),
        ("(-1) ** size", "1 ** size"), ("q % d == 0", "q % d != 0"),
        ("if v))", "if not v))"), ("Fraction(v, d)", "Fraction(v, 1)"),
        ("Fraction(v, len(tables))", "Fraction(v, 1)"), ("(i + 1) % m", "(i - 1) % m"),
    ]
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    with tempfile.TemporaryDirectory() as td:
        p = Path(td).joinpath("physical.py")
        for j, (old, new) in enumerate(edits, 1):
            tag = "# m%02d" % j
            indices = [i for i, line in enumerate(lines) if line.rstrip().endswith(tag)]
            eq(len(indices), 1)
            i = indices[0]
            eq(lines[i].count(old), 1)
            m = lines.copy()
            m[i] = m[i].replace(old, new)
            p.write_bytes("".join(m).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            test = subprocess.run(cmd + [str(p), "--units"], capture_output=True, timeout=12)
            if not test.returncode or b"ValueError:" not in test.stderr or b"SyntaxError" in test.stderr:
                raise ValueError("mutant %d unexpectedly survived or invalid: %r" % (j, test.stderr[-200:]))
    print("Physical single-line mathematical mutants killed: %d/%d" % (len(edits), len(edits)))


if __name__ == "__main__":
    units()
    if sys.argv[1:] == ["--mutate"]:
        mutations()
    elif sys.argv[1:] == []:
        experiments()
    elif sys.argv[1:] != ["--units"]:
        raise ValueError("unsupported mode")
