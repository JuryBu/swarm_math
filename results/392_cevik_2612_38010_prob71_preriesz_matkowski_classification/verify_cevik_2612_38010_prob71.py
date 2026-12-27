"""Exact finite witnesses for order bounds in nonlinear vector metrics."""
import ast
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import subprocess
import sys
import tempfile


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def require(ok, tag):
    if not ok:
        raise ValueError("failed: " + tag)


def coupled(x, y):
    return min(x, y), Q(y, 2)


def ball(s, x, y):
    return s >= 0 and s * s >= x * x + y * y


def alpha(k, degree):
    return 1 - Q(1, k ** degree)


def affine(x, a, b):
    return a * x + b


def cut(z, h):
    return max(0, z - h)


def weak_scale(j):
    return 2 ** (3 * j)


def band_edge(k, t):
    return cut(Q(1, 2 ** k), t * Q(1, 2 ** (3 * k)))


def scale(t):
    return 1 - Q(1, 2 ** t)


def cap(z, budget, v):
    return max(Q(z, 2), min(z, budget * v))


def weight(t):
    return Q(1, 2 ** t)


def edge(k, t):
    ell = t.bit_length() - 1
    return Q(t + 1, t * (2 ** (ell // k)))


def interval(k, n, m):
    return sum((edge(k, t) for t in range(n, m)), Q(0))


def row(k, n, m):
    return interval(k, n, m), interval(k + 1, n, m), interval(k, n + 1, m + 1)


def feasible(a, b, u, v):
    return a <= u and b <= v


def envelope(rows, u, v):
    return max([Q(0)] + [s for a, b, s in rows if feasible(a, b, u, v)])


def degree_floor(t, k):
    level = 0
    while 2 ** ((level + 1) * k) <= t:
        level += 1
    return level


def earliest(segments, z):
    picks = {}
    for start, length, d, shifted in segments:
        if all(x <= y for x, y in zip(d, z)) and length not in picks:
            picks[length] = shifted
    return tuple(max([0] + [v[i] for v in picks.values()]) for i in range(len(z)))


def scalar_tests():
    e = (Q(1), Q(1))
    for n in range(1, 17):
        e = coupled(*e)
        require(e == (Q(1, 2 ** (n - 1)), Q(1, 2 ** n)), "coupled")
    for x, y, h in product(range(6), repeat=3):
        a, b = coupled(x, y)
        c, d = coupled(x + h, y + h)
        require(a <= c and b <= d and a <= x and b <= y, "two-dimensional order")
    for s, x, y in product(range(-5, 6), repeat=3):
        expected = s >= 0 and x * x + y * y <= s ** 2
        require(ball(s, x, y) == expected, "spin")
    for v, w in product(range(8), repeat=2):
        require(ball(5 * (v + w), 3 * (v - w), 4 * (v + w)), "spin triangle")
    for k in range(1, 19):
        for degree in (1, 2):
            a = alpha(k, degree)
            require(a * k ** degree == k ** degree - 1, "diagonal")
            b = Q(1, k ** degree)
            require(affine(1, a, b) == 1, "affine")
            require(affine(k, alpha(k, 1), 1) == k, "affine")
            x = Q(0)
            for n in range(1, 9):
                x = affine(x, a, b)
                require(x == 1 - a ** n, "affine")
    for z, h, v in product(range(7), repeat=3):
        require(cut(z, h) == max(0, z - h), "threshold")
        require(cut(z + v, h) >= cut(z, h) + cut(v, h), "superadditivity")
        zt = z
        for n in range(1, 5):
            zt = cut(zt, h)
            require(zt == max(0, z - n * h) and n * min(zt, h) <= z, "weak unit")
    for j in range(1, 8):
        require(weak_scale(j) * Q(1, 2 ** j) == 4 ** j, "escape scale")
        t = 2 ** (2 * j - 1)
        require(band_edge(j, 0) == Q(1, 2 ** j), "band")
        require(band_edge(j, t) == Q(1, 2 ** (j + 1)), "band")
        require(t * band_edge(j, t) == Q(2 ** j, 4), "band lower bound")


def averaging_tests():
    for z, budget, v in product(range(5), repeat=3):
        expected = min(z, max(Q(z, 2), budget * v))
        require(cap(z, budget, v) == expected, "budget cap")
    for t in range(1, 12):
        require(weight(t) * 2 ** t == 1, "averaging weights")
        require(scale(t) == sum(weight(j) for j in range(1, t + 1)), "edge attenuation")
    # In this truncation v_j is the indicator of coordinates i >= j.
    width = 9
    s = Q(1)
    edges = []
    for t in range(1, width + 1):
        edges.append(tuple(s if i >= t else 0 for i in range(1, width + 1)))
        s *= scale(t)
        require(s >= Q(1, 4), "product floor")
    segments = []
    for n in range(width - 1):
        for m in range(n + 1, width):
            a = tuple(map(sum, zip(*edges[n:m])))
            b = tuple(map(sum, zip(*edges[n + 1:m + 1])))
            segments.append((n, m - n, a, b))
    for start, length, z, shifted in segments:
        result = earliest(segments, z)
        valid = [v for _, _, d, v in segments if all(e <= f for e, f in zip(d, z))]
        expected = tuple(max(v[i] for v in valid) for i in range(width))
        require(result == expected, "earliest envelope")
        require(all(e <= f <= g for e, f, g in zip(shifted, result, z)), "earliest envelope")
        for j in range(1, width + 1):
            q = scale(j)
            for i, v in enumerate(z):
                limit = q * v + (1 - q) * 4 * max(z) * int(i + 1 >= j)
                require(result[i] <= limit, "earliest affine bound")
    for n in range(width - 1):
        for m in range(n + 1, width):
            z = list(map(sum, zip(*edges[n:m])))
            nxt = list(map(sum, zip(*edges[n + 1:m + 1])))
            budget = 4 * max(z)
            require(budget >= m - n, "length budget")
            for i, v in enumerate(z, 1):
                partial = sum(weight(j) * cap(v, budget, int(i >= j)) for j in range(1, width + 1))
                # The remaining caps, with zero v_j, are precisely v/2.
                avg = partial + Q(v, 2 ** (width + 1))
                require(nxt[i - 1] <= avg <= v, "path averaging")
                for j in range(1, width + 1):
                    upper = (1 - Q(weight(j), 2)) * v + weight(j) * budget * int(i >= j)
                    require(avg <= upper, "one threshold recurrence")


def path_tests():
    for k in range(1, 5):
        for t in range(1, 65):
            ref = Q(t + 1, t) * Q(1, 2 ** degree_floor(t, k))
            require(edge(k, t) == ref and edge(k, t + 1) < ref, "edge")
            require(ref >= Q(1, t), "harmonic lower bound")
    for k in range(1, 4):
        for n in range(1, 8):
            for m in range(n + 1, 11):
                expected = sum(edge(k, t) for t in range(n, m))
                require(interval(k, n, m) == expected, "interval")
                a, b, s = row(k, n, m)
                require(b == sum(edge(k + 1, t) for t in range(n, m)), "two budgets")
                require(s == a - edge(k, n) + edge(k, m), "endpoint loss")
    for a, b, u, v in product(range(3), repeat=4):
        require(feasible(a, b, u, v) == (u >= a and v >= b), "admission")
    table = [(Q(2), Q(4), Q(1)), (Q(3), Q(4), Q(2))]
    require(envelope(table, 1, 9) == 0 and envelope(table, 3, 4) == 2, "envelope")
    rows = [[row(k, n, m) for n in range(1, 10) for m in range(n + 1, 11)] for k in range(1, 5)]
    for family in rows:
        for a, b, shifted in family:
            require(shifted <= envelope(family, a, b) <= a, "shift domination")
        for u, v in product(range(6), repeat=2):
            f = envelope(family, u, v)
            larger = envelope(family, u + 1, v + 1)
            require(f <= u and f <= larger, "isotonicity")
        for eps in (Q(1, 3), Q(3, 2), Q(3)):
            for budget in range(5):
                losses = [a - s for a, b, s in family if a >= eps and b <= budget]
                gamma = min(losses) if losses else Q(1)
                require(gamma > 0, "finite gap")
                for u in range(6):
                    require(envelope(family, u, budget) <= max(eps, u - gamma), "gap dynamics")
    z = [Q(100)] * 5
    for unused in range(64):
        z = [envelope(f, z[i], z[i + 1]) for i, f in enumerate(rows)] + [Q(0)]
    require(z == [0] * 5, "finite terminal truncation")
    # At dyadic times the adjacent-coordinate ratio has the stated exact exponent.
    for k in range(1, 5):
        for j in range(1, 8):
            t = 2 ** (j * k * (k + 1))
            require(edge(k, t) * 2 ** j == edge(k + 1, t), "relative speeds")


def changes():
    # Only the implementation before scalar_tests is mutated, never the oracle.
    return (
        ("length not in picks", "length in picks", "earliest envelope"),
        ("picks[length] = shifted", "picks[length] = d", "earliest envelope"),
        ("max([0] + [v[i]", "min([0] + [v[i]", "earliest envelope"),
        ("min(x, y)", "max(x, y)", "coupled"),
        ("Q(y, 2)", "Q(y, 3)", "coupled"),
        ("s >= 0 and", "s > 0 and", "spin"),
        ("s * s >=", "s * s >", "spin"),
        ("x * x + y * y", "x * x - y * y", "spin"),
        ("1 - Q(1, k ** degree)", "1 + Q(1, k ** degree)", "diagonal"),
        ("k ** degree", "k ** (degree + 1)", "diagonal"),
        ("a * x + b", "a * x - b", "affine"),
        ("max(0, z - h)", "max(0, z + h)", "threshold"),
        ("2 ** (3 * j)", "2 ** (2 * j)", "escape scale"),
        ("Q(1, 2 ** k)", "Q(1, 2 ** (k + 1))", "band"),
        ("2 ** (3 * k)", "2 ** (2 * k)", "band"),
        ("1 - Q(1, 2 ** t)", "1 - Q(1, 2 ** (t + 1))", "edge attenuation"),
        ("max(Q(z, 2),", "min(Q(z, 2),", "budget cap"),
        ("min(z, budget * v)", "max(z, budget * v)", "budget cap"),
        ("return Q(1, 2 ** t)", "return Q(1, 3 ** t)", "averaging weights"),
        ("t.bit_length() - 1", "t.bit_length()", "edge"),
        ("ell // k", "(ell + 1) // k", "edge"),
        ("Q(t + 1, t *", "Q(t, t *", "edge"),
        ("for t in range(n, m)", "for t in range(n, m + 1)", "interval"),
        ("interval(k + 1, n, m)", "interval(k, n, m)", "two budgets"),
        ("interval(k, n + 1, m + 1)", "interval(k, n, m)", "endpoint loss"),
        ("a <= u and b <= v", "a < u and b <= v", "admission"),
        ("a <= u and b <= v", "a <= u or b <= v", "admission"),
        ("return max([Q(0)]", "return min([Q(0)]", "envelope"),
    )


def mutate(source):
    stem, tests = source.split("def scalar_tests():", 1)
    total = 0
    with tempfile.TemporaryDirectory() as directory:
        for i, (old, new, tag) in enumerate(changes(), 1):
            require(stem.count(old) == 1, "physical patch anchor " + old)
            target = Path(directory).joinpath("variant_%02d.py" % i)
            target.write_bytes((stem.replace(old, new) + "def scalar_tests():" + tests).encode("ascii"))
            for flags in (["-B", "-S"], ["-B", "-S", "-O"]):
                proc = subprocess.run([sys.executable] + flags + [str(target)], capture_output=True, timeout=45)
                expected = ("ValueError: failed: " + tag).encode("ascii")
                require(proc.returncode != 0 and expected in proc.stderr.splitlines(), "mutation %d" % i)
                total += 1
    print("Physical variants: %d; isolated rejection checks: %d." % (len(changes()), total))


def main():
    raw = Path(__file__).read_bytes()
    source = raw.decode("ascii")
    require(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "source format")
    require(max(map(len, raw.splitlines())) <= 115, "source width")
    require(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(ast.parse(source))), "syntax")
    require(not any(isinstance(n, ast.Constant) and isinstance(n.value, float)
                    for n in ast.walk(ast.parse(source))), "nonintegral literal")
    scalar_tests()
    averaging_tests()
    path_tests()
    print("Exact finite checks passed: block, cone, diagonal, threshold, averaging, two-budget path.")
    if sys.argv[1:] == ["--mutate"]:
        mutate(source)
    else:
        require(not sys.argv[1:], "arguments")


if __name__ == "__main__":
    main()
