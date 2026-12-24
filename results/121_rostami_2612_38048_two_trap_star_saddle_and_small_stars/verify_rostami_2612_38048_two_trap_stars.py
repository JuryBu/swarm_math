"""Independent exact rational verification of the two-trap continuous star saddle and small-star mixed guarantees."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement as cr, product
from operator import floordiv as quo, truediv as div
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
import sys


def need(cond, tag):
    if not cond:
        raise ValueError(tag)


def data(m):
    k = quo(m, 3)
    g_val = F(k * (m - k) * (m - k - 1), m * (m - 1))
    p = div(m * g_val, 1 + m * g_val)
    v = F(m - 1, m) * p
    c = m * v - m + 2
    h = div(1 - v, v)
    return k, g_val, p, v, c, h


def center(xs, h):
    m = len(xs)
    miss = [max(F(0), 1 - div(x, h)) for x in xs]
    return sum(xs) * div(
        sum(miss[i] * miss[j] for i, j in combinations(range(m), 2)),
        F(quo(m * (m - 1), 2)),
    )


def star():
    for m in range(6, 71):
        k, g_val, p, v, c, h = data(m)
        arr = [F(j * (m - j) * (m - j - 1), m * (m - 1)) for j in range(m + 1)]
        need(g_val == max(arr) and 0 < c < 1 and 0 < h <= F(1, 2), "star support")
        need(F(m - 2, m) * p + (1 - p) * g_val == v == (1 - c) * g_val, "saddle")
        need(F(m - 2, m) + F(1, m) * c == v, "single")
        need(v * h == 1 - v and v >= F(2, 3), "radius")
        for n_unsat in range(2, m + 1):
            q = m - n_unsat
            need((n_unsat >= 4 and h <= 1 - F(2, n_unsat)) or (n_unsat < 4 and h * n_unsat <= 2 * q), "rounding")
        need(1 - h <= v and v - div(1 - v, h) == 0, "outer tangent")
    k, g_val, p, v, c, h = data(6)
    need((k, g_val, p, v, c, div(h, 6)) == (2, F(4, 5), F(24, 29), F(20, 29), F(4, 29), F(3, 40)), "six")
    need(div(v, 6) == F(10, 87) and div(F(1, 9), div(v, 6)) == F(29, 30), "ratio")
    for m in (6, 7):
        k, g_val, p, v, c, h = data(m)
        for xs in cr([F(0), div(h, 3), h, div(1 + h, 2), F(1)], m):
            need((1 - c) * center(xs, h) <= v, "partial")
        need((1 - c) * center((F(1),) * k + (F(0),) * (m - k), h) == v, "full tight")
        for t in [F(i, 70) for i in range(71)]:
            cover = max(F(0), div(t - (1 - h), h))
            need(t * (1 - (1 - v) * cover) <= v, "one arm")
    for j in range(3, 101):
        need(F(j - 2, j * j) <= F(1, 8) and j * j - 8 * (j - 2) == (j - 4) * (j - 4), "partition")
    for m in (4, 5, 6):
        armguar = F(m - 2, m)
        for j in range(3, m + 1):
            reciprocal = (j - 1) + F(1, m - j + 1)
            need(div(F(j - 2), reciprocal) <= armguar, "center part")
        need(F(m - 2, m * m) == {4: F(1, 8), 5: F(3, 25), 6: F(1, 9)}[m], "small part")


def small():
    for m, y, ref, guard in [(4, F(1, 8), F(57, 448), F(449, 3584)), (5, F(1, 10), F(121, 1000), F(961, 8000))]:
        base = F(m - 2, m * m)
        cdf = div((m - 2) * y, 2 * (1 - y))
        need(base * (1 + y) * (1 - div(2 * cdf, m - 1)) == ref > base, "conditional local")
        c_wt = F(1, 8)
        b_wt = div(c_wt * (1 + y) * (m - 2), (1 - y) * (m - 1))
        a_wt = 1 - b_wt - c_wt
        actions = []
        hub = (-1, 0)
        points = [hub] + list(product(range(m), [0, 1]))
        for i in range(m):
            for mode, prob, size in [("all", a_wt, F(1)), ("dist", b_wt, 1 - y)]:
                s = {z for z in points if z[0] == i and (mode == "all" or z[1] == 1)}
                actions.append((s, div(prob * size, m * m)))
            for j in range(m):
                if i != j:
                    s = {hub, (i, 0), (i, 1), (j, 0)}
                    actions.append((s, div(c_wt * (1 + y), m * m * (m - 1))))
        vals = [sum(w for s, w in actions if z not in s and zz not in s) for z, zz in cr(points, 2) if (z, zz) != (hub, hub)]
        need(min(vals) == guard > base and guard < ref, "mixed witness")
        need(a_wt > 0 and b_wt > 0 and c_wt > 0, "mixture")


def core():
    star()
    small()


def alterations():
    return [
        ("star", "k = quo(m, 3)", "k = 1"),
        ("star", "F(k * (m - k) * (m - k - 1)", "F(k * (m - k) * (m - k + 1)"),
        ("star", "p = div(m * g_val, 1 + m * g_val)", "p = div(m * g_val, 2 + m * g_val)"),
        ("star", "c = m * v - m + 2", "c = m * v - m + 1"),
        ("star", "h = div(1 - v, v)", "h = 1 - v"),
        ("star", "miss[i] * miss[j]", "miss[i] * miss[i]"),
        ("star", "return sum(xs) * div(", "return (1 + sum(xs)) * div("),
        ("star", "(j - 1) + F(1, m - j + 1)", "(j - 2) + F(1, m - j + 1)"),
        ("small", "cdf = div((m - 2) * y", "cdf = div((m - 1) * y"),
        ("small", "c_wt = F(1, 8)", "c_wt = F(1, 7)"),
        ("small", "a_wt = 1 - b_wt - c_wt", "a_wt = 1 - b_wt + c_wt"),
        ("small", 'mode == "all" or z[1] == 1', 'mode == "all" or z[1] == 0'),
        ("small", "(j, 0)}", "(j, 1)}"),
        ("small", "and zz not in s", "or zz not in s"),
    ]


def controls():
    src = Path(__file__).read_bytes().decode("ascii")
    body, tail = src.split(chr(10) + "def alterations():", 1)
    tests = alterations()
    with TemporaryDirectory() as tmp:
        for idx, (part, old, new) in enumerate(tests):
            need(body.count(old) == 1, "anchor " + str(idx))
            p = Path(tmp).joinpath("m" + str(idx) + ".py")
            alt = body.replace(old, new) + chr(10) + "def alterations():" + tail
            p.write_bytes(alt.encode("ascii"))
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args += ["-O"]
            res = run(args + [str(p), part], stdout=PIPE, stderr=PIPE, timeout=60)
            need(
                res.returncode != 0 and b"ValueError:" in res.stderr and b"Traceback" in res.stderr,
                "live or nonsemantic " + str(idx),
            )
    return len(tests)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    opt = sys.argv[1] if len(sys.argv) > 1 else "all"
    if opt == "all":
        core()
        killed = controls()
        print(
            "PASS: ROSTAMI_2612_38048 STAR_SADDLE_M6_70 S6=10:87 RATIO=29:30 "
            "SMALL_STARS_449:3584_961:8000 MUTATIONS=" + str(killed) + "_KILLED"
        )
    elif opt == "star":
        star()
    elif opt == "small":
        small()
    elif opt == "core":
        core()
    else:
        raise ValueError("unknown mode")


if __name__ == "__main__":
    main()
