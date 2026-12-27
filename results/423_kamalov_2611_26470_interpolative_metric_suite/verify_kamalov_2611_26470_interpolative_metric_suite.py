from __future__ import annotations

import argparse
import ast
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def check(ok, name):
    if not ok:
        raise ValueError(name)


def power_box(x, exponent, bits=144):
    n, q = exponent.numerator, exponent.denominator
    v = x ** n  # exponent
    scale = 1 << bits
    target = v.numerator * scale ** q
    den = v.denominator
    lo, hi = 0, scale
    while hi ** q * den < target:
        hi *= 2
    while lo + 1 < hi:
        mid = (lo + hi) // 2
        if mid ** q * den <= target:
            lo = mid
        else:
            hi = mid
    if hi ** q * den == target:
        lo = hi
    return F(lo, scale), F(lo + int(lo ** q * den != target), scale)


def ordered_mix(beta, r):
    return beta * r  # symmetrized exponent


def chord(r):
    return power_box(F(2), r)[0] - 2  # endpoint


def small_example(e, c, beta):
    return 1 + e + c * power_box(e, beta)[0]  # third side


def star(i):
    return F(1, i)  # plateau


def remain(i, k, n):
    return star(i) if k + n <= i else F(0)  # last survivor


def envelope(i, mu):
    return star(i) * mu ** (-i)  # weighted tail


def phi(t):
    return min(t * t, t * F(1, 2))  # comparison


def psi_step(t):
    return t * F(1, 2)  # remetrized rate example


def supdist(i, j, base):
    return base ** abs(i - j) - 1  # exponential distance


def successor(i):
    return i + 1  # shift


def five(d, t, x, y):
    u, v = t(x), t(y)
    return (d(x, y), d(x, u), d(y, v), d(x, v), d(y, u))  # directed slots


def upper_max(w, v):
    return max(a * b for a, b in zip(w, v))  # aggregation


def upper_sum(w, v):
    return sum(a * b for a, b in zip(w, v))  # aggregation


def raw_good(s):
    return s in ("", "b", "c", "h")  # unrestricted


def normal_good(s):
    return set(s) <= set("bh") or set(s) <= set("cj")  # normalized


def normalized(u, v, equal):
    return 0 if equal else max(u, v)  # ultrametric


def directed(u, v, k):
    return u + k * v  # asymmetric reversal


def forward(i, j, base):
    return base ** max(j - i, 0)  # directed gap


def compact(i, r):
    return 0 if i == 0 else r ** i  # relocated origin


def adjacent(a, b, c):
    return F(a + b, 1 - c)  # h=0


def converse(a, b, c):
    return F(a + c, 1 - b)  # j=0


def power_test():
    check(power_box(F(1, 16), F(3, 4)) == (F(1, 8), F(1, 8)), "exact radical")
    lo, hi = power_box(F(2), F(1, 3))
    check(lo ** 3 < 2 < hi ** 3 and hi - lo == F(1, 1 << 144), "irrational enclosure")
    check(chord(F(3)) == 6 and ordered_mix(F(3, 4), F(3, 2)) == F(9, 8), "defect constants")
    count = 0
    for r, beta in itertools.product((F(4, 3), F(3, 2), F(7, 4), F(2), F(5, 2), F(3)),
                                     (F(1, 2), F(3, 5), F(2, 3), F(3, 4), F(7, 8))):
        if r * beta < 1:
            continue
        endpoint = power_box(F(2), r)[1] - 2
        for i in range(1, 16):
            t = F(i, 16)
            defect = power_box(1 + t, r)[0] - 1 - power_box(t, r)[1]
            rhs = endpoint * power_box(t, ordered_mix(beta, r))[1]
            if (r, beta) == (2, F(1, 2)):
                check(2 * t == (1 + t) ** 2 - 1 - t * t, "exact quadratic equality")
            else:
                check(defect >= rhs, "powered inequality")
            count += 1
    e, beta, c = F(1, 2 ** 100), F(3, 4), F(1, 4)
    third = small_example(e, c, beta)
    check(third == 1 + e + F(1, 2 ** 77), "thin saturated triangle")
    check(power_box(third, F(4, 5))[0] > 1 + power_box(e, F(4, 5))[1], "thin excess")
    check(power_box(small_example(F(1), F(2), beta), F(2, 3))[0] > 2, "equal-leg excess")
    return count


def dynamics_test():
    check(star(17) == F(1, 17) and remain(7, 3, 4) == F(1, 7) and remain(7, 3, 5) == 0, "plateau")
    check(envelope(12, F(3, 4)) == F(4 ** 12, 12 * 3 ** 12), "weighted endpoint")
    for n in range(1, 25):
        check(max(remain(i, k, n) for i in range(1, 27) for k in range(i + 1)) == F(1, n), "profile")
    t = F(1, 8)
    check(phi(t) + phi(t) < phi(2 * t) and phi(3) == F(3, 2), "non-subadditivity")
    check(psi_step(F(9, 7)) == F(9, 14), "Banach comparison")
    for i in range(1, 16):
        v = F(i, 8)
        for step in range(7):
            check(phi(v) <= v * F(1, 2) and psi_step(v) < v, "comparison descent")
            v = phi(v)
    # Compact reciprocal orbit, 0 denotes the fixed point rather than a finite denominator.
    p = lambda i: F(1, i) if i else F(0)
    h = lambda i: F(1, 2 ** i) if i else F(0)
    t = lambda i: i + 1 if i else 0
    for i, j in itertools.product(range(17), repeat=2):
        gap = abs(p(i) - p(j))
        predicted = F(gap, 1 + gap) ** 2
        check((p(t(i)) - p(t(j))) ** 2 <= predicted, "Matkowski on squared b-distance")
        check(abs(h(t(i)) - h(t(j))) == psi_step(abs(h(i) - h(j))), "complete Banach remetrization")
    return 24


def sum_test():
    check(successor(9) == 10 and supdist(3, 5, 7) == 48, "shift labels")
    d = lambda i, j: 10 * i + j
    check(five(d, successor, 2, 5) == (25, 23, 56, 26, 53), "orientation identity")
    w = (1, 2, 3, 4, 5)
    check(upper_sum(w, w) == 55 and upper_max(w, w) == 25, "aggregation identity")
    a, b, c = F(1, 8), F(1, 4), F(1, 16)
    check(adjacent(a, b, c) == F(2, 5) and converse(a, b, c) == F(1, 4), "one-cross bounds")
    n = 0
    for base in (4, 8, 32):
        d = lambda i, j: supdist(i, j, base)
        w = (0, 0, 0, F(1, base), F(1, base))
        for i, j in itertools.product(range(10), repeat=2):
            v = five(d, successor, i, j)
            check(d(i + 1, j + 1) <= upper_max(w, v), "unbounded Chatterjea")
            for z in range(10):
                u, v0 = d(i, z), d(z, j)
                check(d(i, j) <= u + v0 + u * v0, "suprametric triangle")
            n += 1
    t = lambda x: -1 if x == 1 else 0
    w = (0, F(1, 4), F(1, 4), 0, 0)
    for i, j in itertools.product((-1, 0, 1), repeat=2):
        v = five(lambda x, y: (x - y) ** 2, t, i, j)
        check((t(i) - t(j)) ** 2 <= upper_sum(w, v), "squared Kannan")
    check(2 * abs(t(1) - t(0)) == abs(1 - t(1)), "metric endpoint")
    return n


def support_test():
    letters = "abchj"
    r, k, base = F(1, 256), 16, 16
    check(normalized(3, 7, False) == 7 and normalized(4, 4, True) == 0, "observed ultrametric")
    check(directed(3, 5, k) == 83 and compact(0, r) == 0 and compact(2, r) == r * r, "compact model")
    check(forward(1, 3, base) == 256 and forward(3, 1, base) == 1, "ordered gap")
    rg, ng, count = [], [], 0
    for mask in range(32):
        s = "".join(l for pos, l in enumerate(letters) if mask & (1 << pos))
        w = tuple(F(1, k) if l in s else 0 for l in letters)
        if raw_good(s):
            rg.append(s)
        if normal_good(s):
            ng.append(s)
        for norm in (False, True):
            if (normal_good if norm else raw_good)(s):
                continue
            is_gap = not norm and "a" not in s and "j" not in s and not ("b" in s and "c" in s)
            for i, j in itertools.product(range(7), repeat=2):
                if norm:
                    obs = lambda x, y: normalized(r ** x, r ** y, x == y)
                elif is_gap:
                    obs = lambda x, y: forward(x, y, base)
                elif "j" in s:
                    obs = lambda x, y: directed(r ** x, r ** y, k)
                else:
                    obs = lambda x, y: r ** x + r ** y
                exact = int(i != j) if is_gap else abs(compact(i, r) - compact(j, r))
                check(obs(i, j) >= exact, "dominates exact metric")
                v = five(obs, successor, i, j)
                lhs = obs(i + 1, j + 1)
                check(lhs <= upper_max(w, v) <= upper_sum(w, v), "negative support")
                count += 1
    check(set(rg) == {"", "b", "c", "h"}, "raw positive list")
    check(set(ng) == {"", "b", "c", "h", "j", "bh", "cj"}, "normalized positive list")
    return count


# Mutations are anchored to a unique production line, excluding this table.
MUTATIONS = (
    ("# exponent", "x ** n", "x ** q"),
    ("# symmetrized exponent", "beta * r", "(1 - beta) * r"),
    ("# endpoint", "- 2", "- 1"),
    ("# third side", "1 + e +", "1 +"),
    ("# plateau", "F(1, i)", "F(1, i + 1)"),
    ("# last survivor", "<= i", "< i"),
    ("# weighted tail", "(-i)", "(i)"),
    ("# comparison", "min(", "max("),
    ("# remetrized rate example", "F(1, 2)", "F(1, 3)"),
    ("# exponential distance", "- 1", "+ 1"),
    ("# shift", "i + 1", "i + 2"),
    ("# directed slots", "d(y, u)", "d(u, y)"),
    ("# directed slots", "d(x, v)", "d(v, x)"),
    ("# directed slots", "d(x, u)", "d(u, x)"),
    ("# directed slots", "d(y, v)", "d(v, y)"),
    ("# directed slots", "d(x, y)", "d(y, x)"),
    ("# aggregation", "return max(", "return min("),
    ("# aggregation", "return sum(", "return max("),
    ("# unrestricted", '"h"', '"j"'),
    ("# normalized", '"bh"', '"bj"'),
    ("# normalized", '"cj"', '"ch"'),
    ("# ultrametric", "max(", "min("),
    ("# ultrametric", "0 if equal", "1 if equal"),
    ("# asymmetric reversal", "u + k * v", "k * u + v"),
    ("# directed gap", "j - i", "i - j"),
    ("# relocated origin", "i == 0", "i == 1"),
    ("# h=0", "1 - c", "1 - b"),
    ("# j=0", "a + c", "a + b"),
)


def source_check(raw):
    check(raw.startswith(b"from __future__ import annotations\n"), "header")
    check(b"\r" not in raw and raw.endswith(b"\n"), "line endings")
    src = raw.decode("ascii")
    check(max(map(len, src.splitlines())) <= 115, "line width")
    tree = ast.parse(src, feature_version=(3, 9))
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Div, ast.Assert)), "forbidden AST")
        check(not (isinstance(node, ast.Constant) and isinstance(node.value, (float, complex))), "numeric type")
    return src


def mutate(src):
    lines = src.splitlines(keepends=True)
    with tempfile.TemporaryDirectory() as tmp:
        for pos, (anchor, old, new) in enumerate(MUTATIONS):
            hit = [i for i, line in enumerate(lines) if line.rstrip().endswith(anchor) and old in line]
            check(len(hit) == 1 and old != new, "unique source replacement")
            revision = lines[:]
            loc = hit[0]
            revision[loc] = revision[loc].replace(old, new, 1)
            path = Path(tmp).joinpath("variant_%02d.py" % pos)
            path.write_bytes("".join(revision).encode("ascii"))
            flags = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run(flags + [str(path)], capture_output=True, check=False)
            check(p.returncode == 1 and b"FAIL: " in p.stderr and not p.stdout, "mutant survived: %d" % pos)
    print("physical_rejections=%d" % len(MUTATIONS))


def main():
    arg = argparse.ArgumentParser()
    arg.add_argument("--mutate", action="store_true")
    args = arg.parse_args()
    src = source_check(Path(__file__).read_bytes())
    rows = (power_test(), dynamics_test(), sum_test(), support_test())
    print("power=%d plateau=%d supra_pairs=%d perturbed_pairs=%d" % rows)
    if args.mutate:
        mutate(src)


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        print("FAIL: " + str(err), file=sys.stderr)
        sys.exit(1)
