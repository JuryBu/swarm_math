"""Exact finite witnesses for Cantor-graph projections. Standard library only."""
import argparse
from fractions import Fraction as F
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def need(condition, label):
    if not condition:
        raise ValueError(label)


def ceil_rat(x):
    return -((-x.numerator) // x.denominator)


def constants(h, j, extra):
    b = 1 << h
    m = b // 2
    ell = 4 * j * h
    outer = ell + 2 * j * (h - 1)
    inner = outer + extra
    L = 1 << (inner - ell)
    R = 1 << (inner - outer)
    J = m ** (2 * j)
    depth = (inner - ell) // h
    count = min(m ** depth, R)
    return b, m, ell, outer, inner, L, R, J, depth, count


def lefthand(i, depth, m, b, unit):
    ans = 0
    for _ in range(depth):
        i, rem = divmod(i, m)
        ans += 2 * rem * unit
        unit *= b
    return ans


def index(t, J):
    return max(1, ceil_rat((t - 1) * J))


def cover(points, diameter):
    total = 0
    end = None
    for x in points:
        if end is None or x > end:
            total += 1
            end = x + diameter
    return total


def optimal_cover(points, diameter):
    # Independent prefix dynamic program; the last group has bounded diameter.
    best = [0]
    for j, x in enumerate(points, 1):
        best.append(1 + min(best[i] for i in range(j) if x - points[i] <= diameter))
    return best[-1]


def witness(h, j, extra):
    b, m, e, o, f, L, R, J, depth, n = constants(h, j, extra)
    s = F(h - 1, h)
    p = 1 + s * F(1, 2)
    q = F(o, f)
    need(b == 2 ** h and 2 * m == b, "alphabet")
    need(e == 4 * h * j and o == e * p and f - o == extra, "scale logs")
    need(L * 2 ** e == 2 ** f and R * 2 ** o == 2 ** f, "integer scale units")
    need(J * R == L and J <= m ** (3 * j), "direction budget")
    need(b ** depth <= L < b ** (depth + 1), "floor depth")
    need(n == min(R, m ** depth), "integer sample count")
    need(F(o, e) == p and f * q == o, "fixed power")
    unit = L // (b ** depth)
    xs = [lefthand(i, depth, m, b, unit) for i in range(n)]
    # Independent description of the same endpoint by MSD-first digit recursion.
    nums = [0]
    for _ in range(depth):
        nums = [b * v + 2 * a for v in nums for a in range(m)][:n]
    need(xs == [v * unit for v in nums], "Cantor endpoints")
    need(xs[0] == 0 and xs[-1] < L, "cylinder containment")
    need(all(v - u >= 1 for u, v in zip(xs, xs[1:])), "spacing")
    checks = 0
    for t in [F(1), F(2), F(7, 5), F(13, 7), 1 + F(1, 2 * J), 2 - F(1, 3 * J)]:
        a = index(t, J)
        sig = 1 + F(a, J)
        need(1 <= a <= J and 0 <= (sig - t) * L <= R, "one-sided rounding")
        vals = [sig * x + i for i, x in enumerate(xs)]
        proj = [y - t * x for x, y in zip(xs, vals)]
        need(all(y == sig * x + i for i, (x, y) in enumerate(zip(xs, vals))), "rank coding")
        need(all(z == (sig - t) * x + i for i, (x, z) in enumerate(zip(xs, proj))), "projection")
        need(proj[-1] - proj[0] <= 2 * R, "tube diameter")
        for a0, a1, v0, v1, z0, z1 in zip(xs, xs[1:], vals, vals[1:], proj, proj[1:]):
            need(0 <= v1 - v0 <= 3 * (a1 - a0) and z1 - z0 >= 1, "two separations")
        for d in [F(1, 3), F(1), F(3, 2), F(8, 3), F(5)]:
            g = cover(proj, d)
            # Verify both greedy and independent optimum on a small, exact prefix.
            cut = proj[:14]
            need(cover(cut, d) == optimal_cover(cut, d), "exact interval cover")
            need(g * (d.numerator // d.denominator + 1) >= n, "packing lower bound")
            checks += 1
    return checks


def g_value(s, p, t):
    return min(F(1), s * (1 - t * F(1, p)) * F(1, 1 - t))


def exponents():
    c = 0
    for h in range(2, 18):
        s = F(h - 1, h)
        p = 1 + s * F(1, 2)
        for den in range(2, 34):
            for num in range(1, den):
                t = F(num, den)
                g = g_value(s, p, t)
                # The untruncated gain over s is exactly s*t*(p-1)/(p*(1-t)).
                gain = s * t * (p - 1) * F(1, p * (1 - t))
                need(g == s + min(1 - s, gain) and s < g <= 1, "strict exponent gain")
                need((g == 1) == (t * (p - s) >= p * (1 - s)), "saturation threshold")
                need(2 * g <= s + s * F(1, 1 - t), "bounded incidence ceiling")
                c += 1
    return c


def run():
    cases = [(2, 1, z) for z in range(1, 11)] + [(2, 2, 7), (3, 1, 5), (4, 1, 7)]
    checks = sum(witness(*case) for case in cases)
    print("cases=%d exact_cover_checks=%d exponent_checks=%d" % (len(cases), checks, exponents()))


CHANGES = [
    ("1 << h", "2 << h"),
    ("b // 2", "b // 2 + 1"),
    ("4 * j * h", "3 * j * h"),
    ("ell + 2 * j * (h - 1)", "ell + j * (h - 1)"),
    ("outer + extra", "outer + extra + 1"),
    ("1 << (inner - ell)", "2 << (inner - ell)"),
    ("1 << (inner - outer)", "2 << (inner - outer)"),
    ("m ** (2 * j)", "m ** j"),
    ("(inner - ell) // h", "(inner - ell + h) // h"),
    ("min(m ** depth, R)", "max(m ** depth, R)"),
    ("ans += 2 * rem * unit", "ans += rem * unit"),
    ("unit *= b", "unit *= m"),
    ("max(1, ceil_rat((t - 1) * J))", "max(1, int((t - 1) * J))"),
    ("end = x + diameter", "end = x + 2 * diameter"),
    ("if end is None or x > end:", "if end is None or x >= end:"),
    ("vals = [sig * x + i for", "vals = [sig * x - i for"),
    ("y - t * x for", "y + t * x for"),
    ("s * (1 - t * F(1, p))", "s * (1 - t)"),
]


def mutate():
    src = Path(__file__).read_bytes()
    body, sep, tail = src.partition(b"\nCHANGES = [")
    need(bool(sep), "mutation region")
    flags = ["-B"] if sys.dont_write_bytecode else []
    flags += ["-S"] if sys.flags.no_site else []
    flags += ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp).joinpath("witness.py")
        for before, after in CHANGES:
            a, b = before.encode("ascii"), after.encode("ascii")
            need(body.count(a) == 1 and b"\n" not in a + b, "one source site: " + before)
            dest.write_bytes(body.replace(a, b, 1) + sep + tail)
            ans = subprocess.run([sys.executable] + flags + [os.fspath(dest)], capture_output=True, timeout=30)
            need(ans.returncode != 0 and b"ValueError:" in ans.stderr, "mutant survived: " + before)
    print("physical_math_mutants_killed=%d/%d" % (len(CHANGES), len(CHANGES)))


if __name__ == "__main__":
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    run()
    if args.mutate:
        mutate()
