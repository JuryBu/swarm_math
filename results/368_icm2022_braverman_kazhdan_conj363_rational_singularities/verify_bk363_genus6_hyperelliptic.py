"""Exact companion calculations. Run with --mutate for physical negative controls."""

import ast
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def check(flag, label):
    if not flag:
        raise ArithmeticError(label)


def setup():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    source = Path(__file__).read_bytes()
    check(source.isascii() and b"\r" not in source and source.endswith(b"\n"), "ascii-lf")
    check(not source.startswith(b"#!") and max(map(len, source.splitlines())) <= 115, "source-format")
    tree = ast.parse(source)
    bad = (ast.Div, ast.Assert)
    check(not any(isinstance(x, bad) for x in ast.walk(tree)), "syntax")
    kind = "fl" + "oat"
    check(not any(isinstance(x, ast.Constant) and type(x.value).__name__ == kind
                  for x in ast.walk(tree)), "number")
    check(not any(isinstance(x, ast.Name) and x.id == kind for x in ast.walk(tree)), "cast")
    return source.decode("ascii")


class P:
    """Sparse integral multivariate polynomials, with sorted variable multisets."""

    def __init__(self, arg=0):
        if isinstance(arg, P):
            self.c = arg.c
        elif isinstance(arg, str):
            self.c = {(arg,): 1}
        elif isinstance(arg, dict):
            self.c = {k: v for k, v in arg.items() if v}
        else:
            self.c = {(): arg} if arg else {}

    def __eq__(self, other):
        return self.c == P(other).c

    def __add__(self, other):
        z = self.c.copy()
        for k, v in P(other).c.items():
            z[k] = z.get(k, 0) + v
        return P(z)

    __radd__ = __add__

    def __neg__(self):
        return P({k: -v for k, v in self.c.items()})

    def __sub__(self, other):
        return self + (-P(other))

    def __rsub__(self, other):
        return P(other) + (-self)

    def __mul__(self, other):
        z = {}
        for a, n in self.c.items():
            for b, m in P(other).c.items():
                k = tuple(sorted(a + b))
                z[k] = z.get(k, 0) + n * m
        return P(z)

    __rmul__ = __mul__


def variables(stem, length):
    return [P(stem + str(i)) for i in range(length)]


def plus(a, b):
    return [x + y for x, y in itertools.zip_longest(a, b, fillvalue=0)]


def prod(a, b):
    if not a or not b:
        return []
    out = [0] * (len(a) + len(b) - 1)
    for j, u in enumerate(a):
        for i, v in enumerate(b):
            out[i + j] += u * v
    return out


def divide(a, s):
    check(s and s[-1] == 1, "monic")
    k = len(s) - 1
    w = list(a) + [0] * max(0, k - len(a))
    q = [0] * (len(w) - k)
    for i in reversed(range(len(q))):
        q[i] = w[k + i]
        for j, c in enumerate(s):
            w[i + j] -= q[i] * c
    check(all(v == 0 for v in w[k:]), "division-top")
    return q, w[:k]


def rem(a, s):
    return divide(a, s)[1]


def rank_int(rows):
    m = [list(row) for row in rows]
    pivot = 0
    for j in range(len(m[0])):
        i = next((i for i in range(pivot, len(m)) if m[i][j]), None)
        if i is None:
            continue
        m[i], m[pivot] = m[pivot], m[i]
        for i in range(pivot + 1, len(m)):
            a, b = m[pivot][j], m[i][j]
            m[i] = [a * v - b * w for v, w in zip(m[i], m[pivot])]
        pivot += 1
    return pivot


def arithmetic():
    raw, stable = [], []
    for d in range(6):
        for h in range(1, 2 + d // 2):
            for k in range(1 + (d + 1) // 2):
                n, m = 6 - d + k, 5 - d + h
                for rho in range(min(m, n) + 1):
                    r = m + k - rho
                    row = (d, h, k, n, m, rho, r)
                    raw.append(row)
                    cap = 5
                    if r <= cap:
                        stable.append(row)
    check((len(raw), len(stable)) == (130, 124), "row-counts")
    counts = [[sum(z[0] == d and z[2] == k for z in stable) for k in range(4)] for d in range(6)]
    check(counts == [[6, 0, 0, 0], [6, 5, 0, 0], [10, 10, 0, 0],
                     [8, 9, 8, 0], [9, 11, 11, 0], [6, 8, 9, 8]], "stable-table")
    for d, h, k, n, m, rho, r in raw:
        t, j, degree = 5 - d, 6 - h - k, m + n - 2
        check(degree + 1 + j == 16 - 2 * d and degree >= t + rho - 1, "jet-length")
        check(j - (t - rho) == 6 - r, "stable-lift-margin")
        moments = [sum(node ** u for node in range(1, rho + 1)) for u in range(degree + 1)]
        hankel = [[moments[i + j] for j in range(n)] for i in range(m)]
        check(rank_int(hankel) == rho, "vandermonde")
    a = (5, 3, 3, 4, 3, 1, 5)
    check(a in stable and a[-1] + 1 == 6 and 11 - a[0] == 6, "maximal-representative")
    check(rank_int([[1] * a[3] for _ in range(a[4])]) == a[5], "rank-one")
    return stable


def splits(t):
    lo, hi = -((13 - t) // 2), t // 2
    return [a for a in itertools.combinations_with_replacement(range(lo, hi + 1), 4) if sum(a) == 2 * t - 13]


def sections(a):
    return sum(max(0, u + 1) for u in a)


def centers():
    large = splits(5)
    check(len(large) == 16 and min(min(u) for u in large) == -4, "split-filter")
    check([a for a in large if sections(a) >= 6] == [(-4, -3, 2, 2)], "sharp-type")
    for d in range(1, 6):
        t = 5 - d
        options = splits(t)
        check(max(map(sections, options)) == t + 1, "embedding-fiber")
        if t:
            check(all(sum(x >= 0 for x in a) <= 2 for a in options), "nonnegative-entries")
            check(all(sections(a) < t + 1 or a.count(t // 2) >= 1 + t % 2 for a in options), "top-summands")
        for j in range(5):
            for b in range(1 + min(j, t)):
                shift = 6 - d - b
                check(shift >= 1 and shift + b == t + 1, "fiber-blowup")
        if t:
            j = t // 2
            ds = 2 * j + t % 2
            check(ds * 2 + 1 == 2 * t + 1, "sharp-quot-degree")
            check(j + 1 + j + 1 + t % 2 - 1 == t + 1, "sharp-quot-sections")


def moments_rows(s, v, k, multiplier):
    n = len(s) - 1
    lam = variables("l", n)
    ans = []
    for j in range(k):
        reduced = rem([0] * j + prod(multiplier, v), s)
        ans.append(sum(x * y for x, y in zip(lam, reduced)))
    return ans


def top(g, weights):
    scores = {m: sum(weights[t] for t in m) for m in g.c}
    best = max(scores.values())
    return P({m: g.c[m] for m in g.c if scores[m] == best})


def leading():
    for k, movable in ((1, False), (2, False), (3, False), (3, True)):
        n = 4 if movable else 2 * k - 1
        s = [0] * n + [1]
        if movable:
            s[3] = P("b")
        v = variables("v", 4 if movable else 6)
        rows = moments_rows(s, v, k, [1])
        weights = {"b": 7}
        weights.update({"l" + str(i): i * i for i in range(n)})
        weights.update({"v" + str(i): -2 * i * i for i in range(len(v))})
        ini = [top(g, weights) for g in rows]
        targets = [P("l" + str(2 * i)) * v[i] for i in range(k)]
        if movable:
            targets[2] = -P("b") * P("l3") * v[2]
        check(ini == targets, "initial-products")
        total = P(1)
        for g in ini:
            total *= g
        key = next(iter(total.c))
        check(len(key) == len(set(key)) and len(total.c) == 1, "disjoint-squarefree")
    e = P("e")
    s = [e, 0, 1]
    v = variables("v", 6)
    check(rem([0, 0, 0] + v, s)[1] == -e * rem(v, s)[0], "hypersurface-slice")


def collapse(stable):
    cases = sorted({(d, h - 1, k, n) for d, h, k, n, _, _, _ in stable if k})
    grid = set()
    for d, a, k, n in cases:
        p, q = d - 2 * a, d + 1 - 2 * k
        g = min(p, q)
        u, w = p - g, q - g
        check((u, w) == (max(2 * k - 1 - 2 * a, 0), max(2 * a - 2 * k + 1, 0)), "common-factor")
        grid.add((k, a, u, w))
        f = variables("f", a) + [1]
        v = variables("v", n)
        for j in range(k):
            l = rem([0] * (j + q) + v, [0] * p + f)
            r = [0] * g + rem([0] * (j + w) + v, [0] * u + f)
            check(l == r, "monic-cancellation")
        # Independent univariate covariance check around separated as well as collided roots.
        for t in (-2, 3):
            s = [1]
            for i in range(p + a):
                s = prod(s, [-(i % 3), 1])
            v0 = [(-1) ** i * (i + 1) for i in range(n)]
            mul = [1]
            for i in range(q):
                mul = prod(mul, [1 - i % 2, 1])
            for j in range(k):
                z = [0] * j + prod(mul, v0)
                rr = rem(z, s)
                zs = [v * t ** (len(z) - 1 - i) for i, v in enumerate(z)]
                ss = [v * t ** (len(s) - 1 - i) for i, v in enumerate(s)]
                check(rem(zs, ss) == [v * t ** max(0, len(z) - 1 - i) for i, v in enumerate(rr)], "scale")
    check(len(grid) == 9, "collision-windows")


def reverse():
    for k in (2, 3):
        f = variables("f", k - 1) + [1]
        s = [0] + f
        v = variables("v", k)
        for m in range(k):
            ell = variables("e", m) + [1]
            uu, rr = divide(prod(ell, v), s)
            high = [0] * m + rr[m:]
            tmp = plus(prod(s, uu), high)
            vback, low = divide(tmp, ell)
            check(vback == v and low == [-x for x in rr[:m]], "reverse-quotient")
            _, ff = divide(f, ell)
            check(rem(prod(s, uu), ell) == rem([0] + prod(ff, uu), ell), "reverse-residual")
            # Inverse on independent coordinates, not only on the image of the forward map.
            u0, high0 = variables("u", m), variables("h", k - m)
            b0, _ = divide(plus(prod(s, u0), [0] * m + high0), ell)
            ur, rr = divide(prod(ell, b0), s)
            check(ur == u0 and rr[m:] == high0, "reverse-inverse")
            if m == 1:
                check(rem([0] + prod(ff, uu), ell) == [-ell[0] * ff[0] * uu[0]], "one-root-chart")
        gram = [[rem([0] * (i + j) + [1], s)[-1] for j in range(k)] for i in range(k)]
        check(all(gram[i][j] == int(i + j == k - 1) for i in range(k) for j in range(k - i)), "pairing")


def parity_collision():
    u = variables("u", 2) + [1]
    v = variables("v", 3)
    s = [0] + u
    p = variables("p", 4)
    w = plus(s, v)
    # Two sheets: coordinate change on all four quotient columns.
    l, r = divide(prod(s, p), w)
    check(r == [-a for a in rem(prod(v, l), s)], "two-sheet-remainder")
    pback, _ = divide(prod(w, l), s)
    check(pback == p, "two-sheet-triangular")
    # One ramified sheet: compare even/odd parts as literal polynomials in the uniformizer.
    l = variables("l", 4)
    m = [-a for a in divide(prod(v, l), s)[0]]
    de = [a for pair in itertools.zip_longest(v, u, fillvalue=0) for a in pair]
    qu = [a for pair in itertools.zip_longest(l, m, fillvalue=0) for a in pair][:-1]
    full = prod(de, qu)
    q = plus(prod(u, l), prod(v, m))
    check(full[1::2] == q and full[::2] == plus(rem(prod(v, l), s), [0] * 6), "ramified-parity")


def charts():
    a, b, c, d, l, m = [P(x) for x in "abcdlm"]
    s = c - a * b
    w = m - b * l
    h1 = s * w - a * d * l
    h2 = -d * (a * w + (s + a * b) * l)
    check(rem([0] + prod([c, a], [m, l]), [d, b, 1]) == [h2, h1], "quadratic-division")
    u, v, w, s = [P(x) for x in "uvws"]
    cases = [
        (a, v * d * a, d, v * w, w, -a * w * d * (1 + v * b + v * v * d)),
        (a, u * a, v * u, l, v * l, -l * a * u * v * (u + v + b)),
        (u * s, s, d, l, u * d * l, -l * s * d * (1 + u * b + u * u * d)),
    ]
    for a0, s0, d0, l0, w0, goal in cases:
        check(s0 * w0 == a0 * d0 * l0, "small-resolution")
        check(-d0 * (a0 * w0 + (s0 + a0 * b) * l0) == goal, "crepant-boundary")


def negative_controls(source):
    substitutions = (
        ("w = plus(s, v)", "w = plus(s, [-a for a in v])"),
        ("m = [-a for a in divide(prod(v, l), s)[0]]", "m = divide(prod(v, l), s)[0]"),
        ("cap = 5", "cap = 4"),
        ("5 - d + h\n", "4 - d + h\n"),
        ("6 - h - k,", "7 - h - k,"),
        ("1 + (d + 1) // 2", "1 + d // 2"),
        ("range(1, rho + 1)", "range(1, rho)"),
        ("sum(a) == 2 * t - 13", "sum(a) == 2 * t - 12"),
        ("-((13 - t) // 2)", "-((12 - t) // 2)"),
        ("shift = 6 - d - b", "shift = 5 - d - b"),
        ("ds = 2 * j + t % 2", "ds = 2 * j"),
        ("s[3] = P(\"b\")", "s[3] = -P(\"b\")"),
        ("weights = {\"b\": 7}", "weights = {\"b\": 4}"),
        ("-2 * i * i for", "-i * i for"),
        ("s = [e, 0, 1]", "s = [-e, 0, 1]"),
        ("g = min(p, q)", "g = max(p, q)"),
        ("j + w) + v", "j + w + 1) + v"),
        ("-(i % 3), 1", "-(i % 3), 2"),
        ("ss = [v * t ** (len(s) - 1 - i)", "ss = [v * t ** (len(s) - i)"),
        ("high = [0] * m + rr[m:]", "high = [1] * m + rr[m:]"),
        ("vback, low = divide(tmp, ell)", "vback, low = divide(plus(tmp, [1]), ell)"),
        ("rem([0] + prod(ff, uu), ell)", "rem([1] + prod(ff, uu), ell)"),
        ("variables(\"h\", k - m)", "variables(\"h\", k - m + 1)"),
        ("== [-ell[0] * ff[0]", "== [ell[0] * ff[0]"),
        ("s = c - a * b", "s = c + a * b"),
        ("w = m - b * l", "w = m + b * l"),
        ("1 + v * b + v * v * d", "1 + v * b - v * v * d"),
        ("(u + v + b)", "(u - v + b)"),
        ("1 + u * b + u * u * d", "1 + u * b - u * u * d"),
    )
    head, tail = source.split("\ndef negative_controls(", 1)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    with tempfile.TemporaryDirectory() as td:
        for i, (before, after) in enumerate(substitutions):
            check(before in head, "missing-target-" + str(i))
            path = Path(td, "variant_" + str(i) + ".py")
            path.write_bytes((head.replace(before, after, 1) + "\ndef negative_controls(" + tail).encode("ascii"))
            for opt in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + opt + [str(path)]
                r = subprocess.run(cmd, capture_output=True, env=env, timeout=20)
                check(r.returncode != 0 and b"ArithmeticError:" in r.stderr, "survived-" + str(i))


def main():
    source = setup()
    check(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    stable = arithmetic()
    centers()
    leading()
    collapse(stable)
    reverse()
    charts()
    parity_collision()
    if sys.argv[1:]:
        negative_controls(source)
    print("Arithmetic: 130 raw, 124 stable rows; h<=3, k<=3, r<=5; unique maximal splitting.")
    print("Geometry checks: nine collision windows, reverse division in degrees 2 and 3, three crepant charts.")
    print("Center arithmetic: embedded sublines in degrees 1 through 5, all permitted fiber shifts.")


if __name__ == "__main__":
    main()
