"""Exact finite checks of the signed gauge, splitting, additivity squeeze, and exposure."""
import ast
import hashlib
import itertools
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok):
    if not ok:
        raise ArithmeticError("check")


def rowparts(row):
    a = sum(max(h, 0) for h in row)
    b = sum(max(-h, 0) for h in row)
    return a, b, a + b


def powers(rows, r):
    triples = [rowparts(row) for row in rows]
    return tuple(sum(v[j] ** r for v in triples) for j in range(3))


def inside(t, powerset, r, radius):
    a, b, mass = powerset
    if abs(t) > radius:
        return False
    if mass > radius ** r:
        return False
    if b > (radius - t) ** r:
        return False
    return a <= (radius + t) ** r


def rad(cell, j):
    return 1 - 2 * ((cell >> j) & 1)


def split(row, s):
    hi = [(1 + e) * v for e, v in zip(s, row)]
    lo = [(1 - e) * v for e, v in zip(s, row)]
    return hi, lo


def diff(row1, row2):
    return [x - y for x, y in zip(row1, row2)]


def moments(rows, b):
    linear = [sum(c * u for c, u in zip(b, row)) for row in rows]
    l1 = sum(abs(x) for x in linear)
    l2 = sum(x * x for x in linear)
    second = len(rows) * sum(c * c for c in b)
    return l1, l2, second


def fill(old, radius, r):
    return radius ** r - old


def addfresh(t, old, extra):
    a, b, mass = old
    if t >= 0:
        a += extra
    else:
        b += extra
    return a, b, mass + extra


def distpower(old, extra, r):
    return (2 ** r) * (old + extra)


def squeeze(s, t, n):
    a = s ** n
    b = t ** n
    u = s ** (n + 1)
    v = t ** (n + 1)
    mid = (a + b) ** (n + 1)
    base = (u + v) ** n
    return base, mid, 2 * base


def gauge(t, a, b):
    return max(abs(t), a + b, t + b, a - t)


def expose(t, a, b):
    mass = a - b
    score = t - F(1, 2) * mass
    gap = 1 - t
    dist = gauge(-gap, a, b)
    return score, gap + a, dist


def lift(delta, p):
    tail = 1 - (1 - delta) ** p
    focal = (2 * delta) ** p
    return focal + tail


def moving(rows, n, p):
    total = sum(abs(x) ** p for x in rows)
    coord = abs(rows[n]) ** p
    rest = sum(abs(x) ** p for j, x in enumerate(rows) if j != n)
    return total, coord, rest


def tests(full):
    # Small independent vector fixtures cover degenerate and strict endpoints.
    check(rowparts([-3, 0, 2, 4]) == (6, 3, 9))
    check(powers([[0, 3, -2], [2, -5, -1]], 2) == (13, 40, 89))
    check(inside(1, (1, 0, 1), 3, 1))
    check(inside(-1, (0, 1, 1), 3, 1))
    check(not inside(2, (0, 0, 0), 2, 1))
    check(not inside(0, (1, 1, 8), 2, 2))
    check(not inside(2, (0, 2, 2), 2, 3))
    check(not inside(-2, (2, 0, 2), 2, 3))
    check(rad(4, 2) == -1 and rad(4, 0) == 1)
    check(split([3, -2], [-1, 1]) == ([0, -4], [6, 0]))
    check(diff([2, -4], [-4, 0]) == [6, -4])
    signs = list(itertools.product((-1, 1), repeat=2))
    check(moments(signs, [3, 2]) == (12, 52, 52))
    check(fill(9, 5, 2) == 16)
    check(addfresh(1, (3, 1, 4), 6) == (9, 1, 10))
    check(addfresh(-1, (3, 1, 4), 6) == (3, 7, 10))
    check(addfresh(0, (3, 1, 4), 6) == (9, 1, 10))
    check(distpower(9, 16, 2) == 100)
    check(squeeze(2, 3, 2) == (1225, 2197, 2450))
    check(squeeze(3, 2, 2) == (1225, 2197, 2450))
    check(gauge(2, 1, 3) == 5 and gauge(-2, 3, 1) == 5 and gauge(0, 4, 3) == 7)
    check(expose(F(3, 4), F(1, 2), F(1, 8)) == (F(9, 16), F(3, 4), F(3, 4)))
    check(lift(F(1, 4), 2) == F(11, 16) and lift(F(1, 4), 1) == F(3, 4))
    check(moving([-2, 3, -4], 2, 3) == (99, 64, 35))
    if not full:
        return
    for n in range(1, 26):
        for s, t in itertools.product(range(9), repeat=2):
            lo, mid, hi = squeeze(s, t, n)
            check(lo <= mid <= hi)
    for j in range(4):
        rr = [rad(z, j) for z in range(16)]
        for a, b in itertools.product(range(5), repeat=2):
            row = [a] * 16 + [-b] * 16
            left, right = split(row, rr + rr)
            check(rowparts(left) == rowparts(right) == rowparts(row))
            check(rowparts(diff(left, right))[2] == 2 * rowparts(row)[2])
    rr = [[rad(z, j) for j in range(4)] for z in range(16)]
    for b in itertools.product(range(-2, 3), repeat=4):
        m1, m2, goal = moments(rr, b)
        check(m2 == goal and m1 ** 2 <= len(rr) * m2)
    for r in range(2, 8):
        for a, b in itertools.product(range(4), repeat=2):
            old = powers([[a, -b], [2 * a, -b]], r)
            for k in range(1, 10):
                for t in range(-k, k + 1):
                    if inside(t, old, r, k):
                        extra = fill(old[2], k, r)
                        check(inside(t, addfresh(t, old, extra), r, k))
                        check(distpower(old[2], extra, r) == (2 * k) ** r)
    for i, j, k in itertools.product(range(13), repeat=3):
        t, a, b = F(i - 6, 6), F(j, 12), F(k, 12)
        if gauge(t, a, b) <= 1:
            s, f, d = expose(t, a, b)
            check(abs(s) <= 1 and d == f and d <= 2 * (1 - s))
            check(gauge(-t, b, a) == gauge(t, a, b))
    for p in range(1, 8):
        for k in (8, 16, 32, 64):
            delta = F(1, k)
            check(lift(delta, p) <= (2 * delta) ** p + p * delta)
        rows = (1, -2, 3, 5, -4)
        for j in range(5):
            total, coord, rest = moving(rows, j, p)
            check(total == coord + rest)


# Physical edits operate only on the mathematical source prefix above the test harness.
EDITS = (
    ("max(h, 0)", "max(h, 1)"),
    ("max(-h, 0)", "max(h, 0)"),
    ("a, b, a + b", "a, b, a - b"),
    ("v[j] ** r", "v[j] * r"),
    ("abs(t) > radius", "abs(t) >= radius"),
    ("mass > radius ** r", "mass >= radius ** r"),
    ("(radius - t) ** r", "(radius + t) ** r"),
    ("a <= (radius + t)", "a < (radius + t)"),
    ("((cell >> j) & 1)", "((cell << j) & 1)"),
    ("(1 + e) * v", "(1 - e) * v"),
    ("(1 - e) * v", "(1 + e) * v"),
    ("x - y for x", "x + y for x"),
    ("c * u for c", "c + u for c"),
    ("sum(abs(x) for x in linear)", "sum(x for x in linear)"),
    ("sum(x * x for x", "sum(abs(x) for x"),
    ("len(rows) * sum(c * c", "len(rows) + sum(c * c"),
    ("radius ** r - old", "radius ** r + old"),
    ("if t >= 0:", "if t > 0:"),
    ("a += extra", "a -= extra"),
    ("b += extra", "b -= extra"),
    ("mass + extra", "mass - extra"),
    ("(2 ** r) *", "(2 * r + 1) *"),
    ("(old + extra)", "(old - extra)"),
    ("a = s ** n", "a = s * n"),
    ("b = t ** n", "b = t * n"),
    ("s ** (n + 1)", "s ** (n - 1)"),
    ("t ** (n + 1)", "t ** (n - 1)"),
    ("(a + b) ** (n + 1)", "(a + b) ** n"),
    ("(u + v) ** n", "(u * v) ** n"),
    ("mid, 2 * base", "mid, 3 * base"),
    ("a + b, t + b", "max(a, b), t + b"),
    ("t + b, a - t", "t - b, a - t"),
    ("b, a - t)", "b, a + t)"),
    ("mass = a - b", "mass = a + b"),
    ("F(1, 2) * mass", "F(2, 1) * mass"),
    ("gap = 1 - t", "gap = 1 + t"),
    ("gauge(-gap, a, b)", "gauge(gap, a, b)"),
    ("score, gap + a", "score, gap + b"),
    ("1 - (1 - delta) ** p", "1 - (1 + delta) ** p"),
    ("(2 * delta) ** p", "2 * delta ** p"),
    ("focal + tail", "focal - tail"),
    ("abs(x) ** p for x in rows", "abs(x) ** (p + 1) for x in rows"),
    ("abs(rows[n]) ** p", "abs(rows[0]) ** p"),
    ("if j != n)", "if j == n)"),
)


def mutate(src):
    pref, delim, rest = src.partition("def tests(full):")
    check(bool(delim))
    logs = hashlib.sha256()
    with tempfile.TemporaryDirectory() as folder:
        for i, (a, b) in enumerate(EDITS):
            check(pref.count(a) == 1)
            new = pref.replace(a, b) + delim + rest
            check(sum(x != y for x, y in zip(src.splitlines(), new.splitlines())) == 1)
            path = pathlib.Path(folder, "case%d.py" % i)
            path.write_bytes(new.encode("ascii"))
            logs.update(hashlib.sha256(path.read_bytes()).digest())
            for mode in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + mode + [str(path), "quick"]
                out = subprocess.run(cmd, capture_output=True)
                if (out.returncode, out.stdout, out.stderr) != (61, b"rejected\n", b""):
                    raise ValueError("survived %d" % (i + 1))
    return "rejected %d physical mathematical mutants in both modes; sha256 %s" % (len(EDITS), logs.hexdigest())


def main():
    s = pathlib.Path(__file__).read_bytes()
    src = s.decode("ascii")
    check(b"\r" not in s and s.endswith(b"\n") and not s.startswith(b"#!"))
    check(max(map(len, s.splitlines())) <= 115)
    for x in ast.walk(ast.parse(src)):
        check(not isinstance(x, (ast.Div, ast.Assert)))
        check(not (isinstance(x, ast.Constant) and isinstance(x.value, float)))
        check(not (isinstance(x, ast.Attribute) and x.attr == "write_text"))
    mode = sys.argv[1:] or ["full"]
    check(mode in (["full"], ["mutations"], ["quick"]))
    if mode == ["mutations"]:
        print(mutate(src))
    else:
        tests(mode == ["full"])
        print("exact finite signed-ball, weak-witness, additivity and exposure checks: PASS")


if __name__ == "__main__":
    try:
        main()
    except ArithmeticError:
        if sys.argv[1:] == ["quick"]:
            print("rejected")
            sys.exit(61)
        raise
