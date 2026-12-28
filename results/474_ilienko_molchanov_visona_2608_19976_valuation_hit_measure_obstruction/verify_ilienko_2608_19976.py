"""Exact finite audits for nested hit events and two oscillatory valuations."""
import ast
import hashlib
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def must(ok, label):
    if not ok:
        raise Failure(label)


def left(n):
    return 1 - Q(1, 2 ** (n - 1))  #@01


def mid(n):
    return (left(n) + left(n + 1)) * Q(1, 2)  #@02


def amplitude(n):
    return Q(1, n)  #@03


def tent(t):
    if t <= 0 or t >= 1:  #@04
        return Q(0)
    n = 1
    while left(n + 1) < t:  #@05
        n += 1
    lo, hi = left(n), left(n + 1)
    dx = min(t - lo, hi - t)  #@06
    return Q(2 * dx, hi - lo) * amplitude(n)  #@07


def nodes(n):
    return [x for i in range(1, n + 1) for x in (left(i), mid(i))] + [left(n + 1)]  #@08


def diffs(z):
    return [b - a for a, b in zip(z, z[1:])]  #@09


def norm(z):
    return sum(map(abs, diffs(z)))  #@10


def coefs(n):
    c = [0] * (2 * n + 1)
    for i in range(n):
        c[2 * i] -= 1  #@11
        c[2 * i + 1] += 2  #@12
        c[2 * i + 2] -= 1  #@13
    return c


def dot(c, z):
    return sum(a * b for a, b in zip(c, z))  #@14


def harm(n):
    return sum(Q(1, k) for k in range(1, n + 1))  #@15


def line_hit(t, x):
    return int(0 <= x <= t)  #@16


def triangle_hit(t, x, y):
    return int(0 <= x <= 1 and t * x <= y <= x)  #@17


def tri(t):
    return [(0, 0), (1, t), (1, 1)]  #@18


def edge(a, b):
    dx = b[0] - a[0]  #@19
    dy = b[1] - a[1]  #@20
    if dx <= 0:
        return Q(0)
    return dx * tent(Q(dy, dx))  #@21


def angular(p):
    if not p:
        return Q(0)
    return sum(edge(a, b) for a, b in zip(p, p[1:] + p[:1]))  #@22


def linear(p, v):
    if not p:
        return Q(0)
    return max(v[0] * x + v[1] * y for x, y in p)  #@23


def endpoint(p):
    return tent(linear(p, (1, 0))) if p else Q(0)  #@24


def shift(p, dx, dy):
    return [(x + dx, y + dy) for x, y in p]  #@25


def scale(p, k):
    return [(k * x, k * y) for x, y in p]  #@26


def oriented_area2(p):
    return sum(x * v - y * u for (x, y), (u, v) in zip(p, p[1:] + p[:1]))  #@27


def slope_strip(s, x, y):
    return int(s <= x + y)  #@28


def left_hit(s, x, y):
    return int(x <= s)  #@29


def flat_hit(s, x, y):
    return int(x <= s <= x + y)  #@30


def weighted_density(n, x):
    # Hit integral of the truncated increasing and decreasing affine ramps.
    z = Q(0)
    for i in range(1, n + 1):
        lo, m, hi = left(i), mid(i), left(i + 1)
        up = max(Q(0), min(x, m) - lo)  #@31
        down = max(Q(0), min(x, hi) - m)  #@32
        z += Q(up - down, m - lo) * amplitude(i)  #@33
    return z


def hit(mask, obj):
    return int(bool(mask & obj))  #@34


def diff_or(base, add, obj):
    out = 0
    for z in range(1 << len(add)):
        acc, sign = base, 1
        for j, item in enumerate(add):
            if z & (1 << j):
                acc |= item  #@35
                sign = -sign  #@36
        out += sign * hit(acc, obj)
    return out


def check():
    one = Q(1)
    must(left(1) == 0 and left(3) == Q(3, 4), "starts")
    must(mid(1) == Q(1, 4) and mid(2) == Q(5, 8), "midpoints")
    must(amplitude(1) == 1 and amplitude(7) == Q(1, 7), "heights")
    must(all(tent(x) == 0 for x in (-3, 0, 1, 2)), "tails")
    must(tent(Q(1, 8)) == Q(1, 2) and tent(Q(9, 16)) == Q(1, 4), "slopes")
    must(nodes(1) == [0, Q(1, 4), Q(1, 2)], "initial partition")
    must(diffs([6, 3, 5]) == [-3, 2] and norm([6, 3, 5]) == 5, "variation")
    must(coefs(2) == [-1, 2, -2, 2, -1], "coefficients")
    must(dot([2, -1], [4, 1]) == 7 and harm(3) == Q(11, 6), "pairing")
    must([line_hit(1, x) for x in (-1, 0, 1, 2)] == [0, 1, 1, 0], "box faces")
    must([triangle_hit(Q(1, 2), 1, y) for y in (0, Q(1, 2), 1, 2)] == [0, 1, 1, 0], "triangle faces")
    must(tri(Q(1, 3)) == [(0, 0), (1, Q(1, 3)), (1, 1)], "triangle vertices")
    must(edge((1, 1), (3, Q(3, 2))) == 2 and edge((3, 1), (1, 0)) == 0, "normal cancellation")
    must(angular([(0, 0), (2, Q(1, 2))]) == 2, "segment normals")
    must(linear([(1, 5), (2, -4)], (1, 1)) == 6 and endpoint([(Q(1, 4), -3)]) == 1, "support")
    must(shift([(1, 3)], -4, 7) == [(-3, 10)] and scale([(1, 3)], 2) == [(2, 6)], "maps")
    must(oriented_area2(tri(Q(2, 3))) == Q(1, 3), "triangle area")
    for x in range(-3, 3):
        for length in range(4):
            for s in range(-4, 6):
                right = slope_strip(s, x, length)
                lft = left_hit(s, x, length)
                flat = flat_hit(s, x, length)
                must(right == int(s <= x + length), "right halfspace")
                must(lft == int(x <= s), "left halfspace")
                must(flat == int(s in range(x, x + length + 1)), "hyperplane")
                must(right - 1 == flat - lft, "anchored right halfspace")
    must(hit(6, 3) == 1 and hit(4, 3) == 0, "finite hits")
    must(diff_or(0, [1, 2], 3) == -1 and diff_or(1, [2], 1) == 0, "alternation")
    counts = [0] * 6
    for n in range(1, 33):
        lo, m, hi = left(n), mid(n), left(n + 1)
        for j in range(9):
            x = lo + (hi - lo) * Q(j, 8)
            expected = Q(min(j, 8 - j), 4 * n)
            must(tent(x) == expected, "affine interpolation")
            must(0 <= expected <= Q(1, n), "tail modulus")
            must(weighted_density(n, x) == expected, "finite Stieltjes ramp")
            counts[0] += 1
        must(weighted_density(n, hi + 1) == 0, "no truncated tail")
        p = nodes(n)
        vals = [tent(u) for u in p]
        tvals = [angular(tri(u)) for u in p]
        want = 2 * harm(n)
        must(tvals == vals and dot(coefs(n), vals) == want and norm(tvals) == want, "dual sharp value")
        for j in range(len(p) + 1):
            z = [int(i >= j) for i in range(len(p))]
            for w in (z, list(reversed(z))):
                must(abs(dot(coefs(n), w)) <= 1, "universal switches")
                counts[1] += 1
    # All hit patterns for all subsets of a nine-point grid, not just singleton tests.
    p = nodes(4)
    for mask in range(1 << len(p)):
        sel = [v for j, v in enumerate(p) if mask & (1 << j)]
        box, tr = [], []
        for t in p:
            box.append(int(any(line_hit(t, x) for x in sel)))
            tr.append(int(any(triangle_hit(t, 1, x) for x in sel)))
        must(sorted(box) == box and sorted(tr, reverse=True) == tr, "nested grid")
        must(max(abs(dot(coefs(4), cached)) for cached in (box, tr)) <= 1, "finite arbitrary set")
        counts[2] += 1
    for k in range(11):
        n = 2 ** k
        must(2 * harm(n) >= 2 + k, "dyadic lower bound")
        if k:
            must(2 * (harm(n) - harm(n // 2)) >= 1, "dyadic block")
    # Admissible nonnested triangle dissections. Include their common segment.
    for t in nodes(5):
        big = tri(t)
        for s in (Q(1, 4), Q(1, 2), Q(3, 4)):
            m = (1, t + s * (1 - t))
            b, c = big[1:]
            a = big[0]
            sub1, sub2, cut = [a, b, m], [a, m, c], [a, m]
            must(oriented_area2(big) == oriented_area2(sub1) + oriented_area2(sub2), "split area")
            must(min(oriented_area2(sub1), oriented_area2(sub2)) > 0, "oriented split")
            must(angular(big) + angular(cut) == angular(sub1) + angular(sub2), "angular axiom")
            for dx, dy in ((-2, 3), (1, -5)):
                must(angular(shift(big, dx, dy)) == angular(big), "translation")
            must(angular(scale(big, 3)) == 3 * angular(big), "homogeneity")
            for u in itertools.product(range(-2, 3), repeat=2):
                h1, h2 = linear(sub1, u), linear(sub2, u)
                hu, hi = linear(big, u), linear(cut, u)
                must(hu == max(h1, h2) and hi == min(h1, h2), "all support directions")
                must(tent(hu) + tent(hi) == tent(h1) + tent(h2), "support axiom")
                counts[3] += 1
    must(angular([]) == angular([(2, 1)]) == endpoint([]) == 0, "empty and points")
    # Full inclusion-exclusion on the compact finite-set extension, all orders 1 to 4.
    for rank in range(1, 5):
        for add in itertools.product((0, 1, 2, 3), repeat=rank):
            for base, obj in itertools.product(range(4), repeat=2):
                exact = -int(not hit(base, obj) and all(hit(j, obj) for j in add))
                must(diff_or(base, add, obj) == exact, "higher alternating signs")
                counts[4] += 1
    # Authors' bounded alternating endpoint, compared to the continuous tents.
    for k in range(1, 100):
        x = Q(k, k + 1)
        value = int(any(Q(2 * n - 1, 2 * n) <= x < Q(2 * n, 2 * n + 1) for n in range(1, 51)))
        must(value == k % 2, "predecessor index")
        counts[5] += 1
    return counts


# Each replacement touches a mathematical expression in a temporary physical source copy.
EDITS = (
    ("n - 1", "n"), ("left(n + 1)", "left(n + 2)"), ("Q(1, n)", "Q(1, n + 1)"),
    ("t >= 1", "t >= Q(1, 2)"), ("< t", "< t - Q(1, 8)"), ("min", "max"),
    ("2 * dx", "dx"), ("mid(i)", "left(i + 1)"), ("b - a", "a - b"),
    ("sum(map(abs, diffs(z)))", "abs(sum(diffs(z)))"), ("-= 1", "+= 1"), ("+= 2", "+= 1"),
    ("-= 1", "-= 2"), ("a * b", "a + b"), ("Q(1, k)", "Q(1, k + 1)"),
    ("x <= t", "x < t"), ("t * x <= y", "t * x < y"), ("(1, t)", "(t, 1)"),
    ("b[0] - a[0]", "a[0] - b[0]"), ("b[1] - a[1]", "a[1] - b[1]"), ("dx * tent", "tent"),
    ("p[1:] + p[:1]", "p[:-1] + p[:1]"), ("max", "min"), ("(1, 0)", "(0, 1)"),
    ("x + dx", "x - dx"), ("k * y", "k + y"), ("x * v - y * u", "x * v + y * u"),
    ("s <= x + y", "s < x + y"), ("x <= s", "x < s"), ("s <= x + y", "s < x + y"),
    ("min(x, m)", "min(x, hi)"), ("min(x, hi)", "min(x, m)"), ("up - down", "up + down"),
    ("mask & obj", "mask | obj"), ("acc |= item", "acc &= item"), ("-sign", "sign"),
)


def mutations(path):
    src = path.read_bytes().decode("ascii")
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    log = hashlib.sha256()
    with tempfile.TemporaryDirectory() as td:
        for i, (old, new) in enumerate(EDITS, 1):
            lines = src.splitlines()
            suffix = "  #@" + ("%02d" % i)
            ids = [j for j, line in enumerate(lines) if line.endswith(suffix)]
            must(len(ids) == 1, "marker")
            j = ids[0]
            must(lines[j].count(old) == 1, "edit anchor %d" % i)
            lines[j] = lines[j].replace(old, new, 1)
            bad = Path(td, "mutation_%02d.py" % i)
            bad.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            p = subprocess.run([sys.executable] + flags + [os.fspath(bad)], capture_output=True, timeout=30)
            must(p.returncode == 3 and p.stdout.startswith(b"FAIL:") and not p.stderr, "survivor %d" % i)
            must(p.stdout.strip() != b"FAIL: width", "width-only kill")
            log.update(("%02d " % i).encode("ascii") + p.stdout)
    return len(EDITS), log.hexdigest()


def main():
    path = Path(__file__)
    raw = path.read_bytes()
    must(raw.endswith(b"\n") and b"\r" not in raw, "LF")
    src = raw.decode("ascii")
    must(max(map(len, src.splitlines())) <= 115, "width")
    must(not any(isinstance(x, (ast.Div, ast.Assert)) for x in ast.walk(ast.parse(src))), "syntax")
    args = sys.argv[1:]
    must(args in ([], ["--mutations"]), "options")
    print("PASS interp=%d switches=%d subsets=%d support=%d alternations=%d predecessor=%d" % tuple(check()))
    print("PASS exact partition endpoint/triangle=2*H_N; dyadic blocks k=0..10")
    if args:
        print("PASS independent physical single-site mutants killed: %d; reasons-sha256=%s" % mutations(path))


if __name__ == "__main__":
    try:
        main()
    except Failure as exc:
        print("FAIL:", exc)
        sys.exit(3)
