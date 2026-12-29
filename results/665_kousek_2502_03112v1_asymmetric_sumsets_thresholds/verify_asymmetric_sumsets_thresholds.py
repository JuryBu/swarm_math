"""Exact finite checks for paired dilates; infinite convergence is proved in the accompanying text."""

import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from math import gcd
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def demand(ok, label):
    if not ok:
        print("FAIL " + label)
        raise SystemExit(7)


def constants(l, m):
    s = l + m  # M01
    q = l * m  # M02
    first = F(l, s)  # M03
    second = 1 - F(m, s * s)  # M04
    return s, q, first, second


def speeds(l, m, q):
    left = (m * q) // l  # M05
    right = (l * q) // m  # M06
    return left, right


def prefix_bound(n, k, a):
    return max(0, k - (n - a))  # M07


def boost(density, s):
    return 1 - (1 - density) * F(1, s)  # M08


def lift(b, s, t):
    return s * b + t  # M09


def obs(x, y, l, m, t):
    return m * x + l * y + t, l * x + m * y + t  # M10


def ends(k, r):
    return r ** (2 * k), r ** (2 * k + 1)  # M11


def exposed(r, k):
    return (r - F(1, k)) * r ** (2 * k)  # M12


def image_index(n, step):
    return gcd(n, step)  # M13


def joint_bound(a, b, n):
    return max(0, a + b - n)  # M14


def orbit_test(l, m, p, t):
    s, q, first, second = constants(l, m)
    u, v = speeds(l, m, q)
    a = {x for x in range(p) if (7 * x + x * x + 2) % p != p - 1}
    tested = 0
    for w in range(p):
        early1 = l * q * w % p  # M15
        early2 = m * q * w % p  # M16
        for h in range(p):
            i = (early1 + l * u * h + t) % p  # M17
            j = (early2 + m * v * h + t) % p  # M18
            brute1, brute2 = obs(q * h, q * w, l, m, t)
            demand((i, j) == (brute1 % p, brute2 % p), "two clock coordinates")
            if h == w and i in a:
                demand(j in a and j == (q * s * h + t) % p, "aligned good endpoints")
            tested += 1
    return tested


def main():
    rows = [(2, 1, 2, 3, 8, 9), (3, 2, 3, 5, 23, 25), (5, 3, 5, 8, 61, 64),
            (4, 2, 2, 3, 17, 18), (7, 1, 7, 8, 63, 64), (9, 8, 9, 17, 281, 289)]
    endpoints = rotations = masks = prefixes = 0
    for l, m, a, b, c, d in rows:
        s, q, first, second = constants(l, m)
        demand(first == F(a, b) and second == F(c, d), "threshold pair")
        demand(q == l * m and s == l + m, "clock and sum")
        u, v = speeds(l, m, q)
        demand((l * u, m * v) == (m * q, l * q), "integer synchronization")
        demand(boost(first, s) == second, "affine thresholds")
        for t in (0, 1, 5):
            for x, y in ((1, 4), (4, 1), (1, 21)):
                base = obs(x, y, l, m, t)
                target = obs(lift(x, s, t), lift(y, s, t), l, m, 0)
                demand(tuple(s * z for z in base) == target, "absorb translate")
        r = F(l, m)
        for k in (3, 12, 31, 64, 230):
            left, end = ends(k, r)
            demand(left == (r * r) ** k and end == left * r, "block endpoints")
            demand(exposed(r, k) == end - left * F(1, k), "trimmed edge")
            total = sum((ends(z, r)[1] - ends(z, r)[0]) for z in range(1, k + 1))
            demand(total == first * (end - r), "geometric density")
            for t in (0, 5):
                fixed = 2
                correction = (l - F(m * m, l)) * fixed + (1 - F(m, l)) * t
                if left * F(1, k) * F(m, l) > correction:
                    demand(exposed(r, k) * F(m, l) + correction < left, "gap ceiling")
                    demand(left * F(m, l) + correction >= r ** (2 * k - 1), "gap floor")
                    endpoints += 1
        for p in (5, 8, 13):
            rotations += orbit_test(l, m, p, t=1)
            for h in (q + u, q + v):
                counts = [sum((h * j) % p == x for j in range(p)) for x in range(p)]
                demand(max(counts) == image_index(p, h) <= h, "Haar finite-index domination")
        ordered = F(l + m, 2 * l + m)
        demand((first > ordered) == (l * l > l * m + m * m), "golden crossing")
    for n in range(1, 11):
        for mask in range(1 << n):
            items = [bool(mask & (1 << i)) for i in range(n)]
            for k in range(1, n + 1):
                demand(sum(items[:k]) >= prefix_bound(n, k, sum(items)), "prefix hole bound")
                # The worst case puts all available marks in the suffix first.
                demand(prefix_bound(n, k, sum(items)) == sum(sorted(items)[:k]), "tight prefix")
                prefixes += 1
    for left in range(64):
        a = {i for i in range(6) if (left >> i) & 1}
        for right in range(64):
            b = {i for i in range(6) if (right >> i) & 1}
            demand(len(a & b) >= joint_bound(len(a), len(b), 6), "two bad events")
            low = set(range(6 - len(b), 6))
            demand(len(set(range(len(a))) & low) == joint_bound(len(a), len(b), 6), "sharp union")
            masks += 1
    for r in (3, 4, 5, 7):
        x, y = r * r, r * r * r
        demand((x, y) == ends(1, F(r)), "integer geometric example")
    print("pairs=%d scale_gaps=%d finite_rotation_pairs=%d" % (len(rows), endpoints, rotations))
    print("prefix_comparisons=%d boolean_intersections=%d" % (prefixes, masks))
    print("PASS arithmetic and finite models; not a certification of the infinite theorem")


EDITS = [
    ("M01", "l + m", "l - m"), ("M02", "l * m", "l * m + 1"),
    ("M03", "F(l, s)", "F(m, s)"), ("M04", "s * s", "s * s + 1"),
    ("M05", "// l", "// m"), ("M06", "// m", "// l"),
    ("M07", "k - (n - a)", "k - (n - a) + 1"), ("M08", "F(1, s)", "F(1, s + 1)"),
    ("M09", "s * b + t", "s * b - t"), ("M10", "m * x + l * y", "l * x + m * y"),
    ("M11", "2 * k + 1", "2 * k + 2"), ("M12", "F(1, k)", "F(2, k)"),
    ("M13", "gcd(n, step)", "gcd(n, step) + 1"), ("M14", "a + b - n", "a + b - n + 1"),
    ("M15", "l * q", "m * q"), ("M16", "m * q", "l * q"),
    ("M17", "l * u * h", "l * v * h"), ("M18", "m * v * h", "m * u * h"),
]


def mutate():
    source = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        for key, before, after in EDITS:
            ids = [i for i, line in enumerate(source) if line.rstrip().endswith("# " + key)]
            demand(len(ids) == 1 and before in source[ids[0]], "mutation locator " + key)
            i = ids[0]
            changed = list(source)
            changed[i] = changed[i].replace(before, after, 1)
            dest = os.path.join(tmp, key + ".py")
            with open(dest, "wb") as handle:
                handle.write("".join(changed).encode("ascii"))
            run = subprocess.run([sys.executable] + flags + [dest], capture_output=True, check=False)
            demand(run.returncode == 7 and run.stdout.startswith(b"FAIL ") and not run.stderr, "mutant " + key)
    print("fresh physical mathematical mutants killed: %d/%d" % (len(EDITS), len(EDITS)))


if __name__ == "__main__":
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif sys.argv[1:]:
        raise SystemExit(2)
    else:
        main()
