"""Exact blind-referee checks. Invoke --mutations once per optimization mode."""
import ast
import hashlib
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def need(test, label):
    if not test:
        raise Failure(label)


# START MODEL
def grid(n):
    return 1 - Q(1, 2 ** (n - 1))


def tent(x):
    if x <= 0 or x >= 1:
        return Q(0)
    n = 1
    while x > grid(n + 1):
        n += 1
    left, right = grid(n), grid(n + 1)
    return Q(2 * min(x - left, right - x), n * (right - left))


def knots(n):
    seq = [grid(1)]
    for j in range(1, n + 1):
        l, r = grid(j), grid(j + 1)
        seq.extend([Q(l + r, 2), r])
    return seq


def tv(seq):
    return sum(abs(b - a) for a, b in zip(seq, seq[1:]))


def jump(seq):
    return [b - a for a, b in zip(seq, seq[1:])]


def signed_test(dif):
    return sum(val * (-1) ** i for i, val in enumerate(dif))


def overlap(a, b):
    if a is None or b is None:
        return None
    l, r = max(a[0], b[0]), min(a[1], b[1])
    return (l, r) if l <= r else None


def join(a, b):
    if a is None:
        return b
    if b is None:
        return a
    return (min(a[0], b[0]), max(a[1], b[1]))


def endpoint(a):
    return tent(a[1]) if a is not None else 0


def hits_mask(mask, body):
    return int(bool(mask & body))


def lin_min(p, a, b):
    return min(a * x + b * y for x, y in p)


def half_hit(p, a, b, c):
    return int(lin_min(p, a, b) <= c)


def triangle(t):
    return [(0, 0), (1, t), (1, 1)]


def directed(p):
    return [(b[0] - a[0], b[1] - a[1]) for a, b in zip(p, p[1:] + p[:1])]


def edge_val(dx, dy):
    if dx <= 0:
        return Q(0)
    return dx * tent(Q(dy, dx))


def radical_edge(dx, dy):
    # For squared length r, normalized normal components are cx*sqrt(r), cy*sqrt(r).
    r = dx * dx + dy * dy
    if not r:
        return Q(0)
    cx, cy = Q(dy, r), Q(-dx, r)
    need(r * (cx * cx + cy * cy) == 1, "unit-form")
    if cy >= 0:
        return Q(0)
    coeff = -cy * tent(Q(-cx, cy))
    return r * coeff


def unit_weight(x, y):
    if y >= 0:
        return Q(0)
    return -y * tent(Q(-x, y))


def area_sum(p):
    return sum(edge_val(dx, dy) for dx, dy in directed(p))


def twice_area(p):
    return sum(x * v - y * u for (x, y), (u, v) in zip(p, p[1:] + p[:1]))


def trace_h(a, b):
    # Positive thresholds: right halfspaces. Negative: minus left halfspaces plus hyperplanes.
    return max(0, b) - max(0, -a) + min(0, b) - min(0, a)


def box_weight(dx, dy, w, h):
    # Normal is (dy,-dx) before normalization; homogeneous support of [0,w] x [0,h].
    return max(0, w * dy) + max(0, -h * dx)


def smooth_axes(dx, dy, beta):
    # q=1+beta*cos(2 theta) evaluated on normals of axis-aligned edges.
    return abs(dx) * (1 - beta) + abs(dy) * (1 + beta)


def atom_interval(s, rect):
    return int(rect[0] <= s <= rect[1])


def signed_mass(vals, weights):
    return sum(item * wt for item, wt in zip(vals, weights))


# END MODEL


def run():
    counts = {}
    tests = 0
    for n in range(1, 22):
        l = 1 - Q(1, 1 << (n - 1))
        delta = Q(1, 1 << n)
        need(grid(n) == l, "grid")
        for k in range(9):
            x = l + Q(k, 8) * delta
            need(tent(x) == Q(min(k, 8 - k), 4 * n), "shape")
            tests += 1
    need([tent(x) for x in (-12, 0, 1, 12)] == [0] * 4, "support")
    counts["tent_samples"] = tests
    prev = None
    for k in range(8):
        n = 2 ** k
        ts = knots(n)
        need(len(ts) == 2 * n + 1 and ts[0] == 0 and ts[-1] == 1 - Q(1, 2 ** n), "partition")
        need(all(x < y for x, y in zip(ts, ts[1:])), "increasing")
        h2 = sum(Q(2, j) for j in range(1, n + 1))
        ps = [triangle(t) for t in ts]
        need(all(twice_area(p) == 1 - t > 0 for p, t in zip(ps, ts)), "area")
        need(all(0 <= x <= 1 and t*x <= y <= x for t, p in zip(ts, ps[1:]) for x, y in p), "nested")
        need(all(sum(radical_edge(x, y) for x, y in directed(p)) == area_sum(p) for p in ps), "irrational")
        expected = [Q(1, (i + 1) // 2) if i % 2 else 0 for i in range(2 * n + 1)]
        for vv in ([endpoint((0, t)) for t in ts], [area_sum(p) for p in ps]):
            need(vv == expected, "values")
            need(tv(vv) == signed_test(jump(vv)) == h2, "harmonic")
            need(h2 >= 2 + k and (prev is None or h2 - prev >= 1), "dyadic")
        prev = h2
    counts["dyadic_Nmax"] = n

    # Every subset (also disconnected or empty) of a 7-point closed set against two arbitrary flags.
    flags = [[0] + [(1 << k) - 1 for k in range(1, 8)]]
    flags += [[sum(1 << j for j in (4, 2, 6, 0, 5, 1, 3)[:k]) for k in range(8)]]
    tests = 0
    for flag in flags:
        for seq in (flag, flag[::-1]):
            rows = []
            for mask in range(128):
                row = [hits_mask(mask, body) for body in seq]
                oracle = [int(any(bool(mask & (1 << j)) and bool(body & (1 << j)) for j in range(7)))
                          for body in seq]
                need(row == oracle and tv(row) <= 1, "set-hit")
                nz = [i for i, v in enumerate(jump(row)) if v]
                need(len(nz) <= 1 and abs(signed_test(jump(row))) <= 1, "disjoint")
                rows.append(row)
                tests += 1
            weights = [Q((j % 11) - 6, 9) for j in range(128)]
            val = [signed_mass(column, weights) for column in zip(*rows)]
            need(val == [sum(w for w, row in zip(weights, rows) if row[j]) for j in range(len(seq))], "mass")
            need(tv(val) <= sum(abs(w) for w, row in zip(weights, rows) if any(row)), "local-TV")
    counts["arbitrary_closed_flag_pairs"] = tests
    ps = [triangle(t) for t in knots(4)] + [[(0, 0), (1, 1)], [(1, 1)]]
    tests = 0
    for a, b in itertools.product(range(-2, 3), repeat=2):
        if not (a or b):
            continue
        for c in map(lambda s: Q(s, 4), range(-12, 13)):
            flags = [half_hit(p, a, b, c) for p in ps]
            need(flags == [int(any(a * x + b * y <= c for x, y in p)) for p in ps], "closed-plane")
            need(all(v <= 0 for v in jump(flags)) and tv(flags) <= 1, "unbounded")
            tests += 1
    counts["unbounded_halfspaces"] = tests

    vals = [Q(i, 8) for i in range(-2, 10)]
    ints = [None] + [(a, b) for a in vals for b in vals if a <= b]
    tests = 0
    for a, b in itertools.product(ints, repeat=2):
        inter, whole = overlap(a, b), join(a, b)
        aset = {x for x in vals if a and a[0] <= x <= a[1]}
        bset = {x for x in vals if b and b[0] <= x <= b[1]}
        common = sorted(aset & bset)
        need(inter == ((common[0], common[-1]) if common else None), "intersection")
        if a and b and not common:
            continue
        target = sorted(aset | bset)
        need(whole == ((target[0], target[-1]) if target else None), "union")
        need(endpoint(a) + endpoint(b) == endpoint(inter) + endpoint(whole), "endpoint-add")
        def segment(i):
            return [] if i is None else [(i[0], Q(i[0], 4)), (i[1], Q(i[1], 4))]
        need(area_sum(segment(a)) + area_sum(segment(b)) ==
             area_sum(segment(inter)) + area_sum(segment(whole)), "segment-add")
        tests += 1
    counts["admissible_interval_pairs"] = tests

    # Triangles cut nontrivially at x=s; both pieces meet in a segment.
    tests = 0
    for t in knots(4):
        for s in (Q(1, 5), Q(2, 3)):
            low, high = (s, s * t), (s, s)
            orig = triangle(t)
            left, right = [(0, 0), low, high], [low, (1, t), (1, 1), high]
            seam = [low, high]
            for form in (area_sum, lambda p: tent(max(x + 2 * y for x, y in p) - 2)):
                need(form(left) + form(right) == form(seam) + form(orig), "split")
            shift = [(3 + 2*x, -4 + 2*y) for x, y in orig]
            need(area_sum(shift) == 2 * area_sum(orig), "scale-translate")
            tests += 1
    counts["triangle_splits"] = tests
    tests = 0
    for i, j in itertools.product(range(-25, 26), repeat=2):
        l = math.isqrt(i * i + j * j)
        if not l or l * l != i * i + j * j:
            continue
        q = unit_weight(Q(j, l), Q(-i, l))
        need(l * q == edge_val(i, j) and 0 <= q <= 1, "normal")
        seg = [(0, 0), (i, j)]
        qm = unit_weight(Q(-j, l), Q(i, l))
        need(area_sum(seg) == l * (q + qm), "two-normal")
        tests += 1
    need(area_sum([(17, -3)]) == 0 and area_sum([]) == 0, "point")
    counts["pythagorean_edges"] = tests

    # Positive controls: halfspaces/hyperplanes for h, mixed area with a box, smooth circle weights.
    for a in range(-5, 6):
        for b in range(a, 7):
            need(trace_h(a, b) == b, "support-trace")
            for s in range(-6, 8):
                need(atom_interval(s, (a, b)) == int(s in range(a, b + 1)), "hyperplane-hits")
    for p in [[(0, 0), (3, 1), (2, 4)], [(1, 2), (2, 2)], [(2, 3)], triangle(Q(3, 5))]:
        for w, h in itertools.product(range(1, 4), repeat=2):
            actual = sum(box_weight(dx, dy, w, h) for dx, dy in directed(p))
            xs, ys = zip(*p)
            need(actual == h * (max(xs) - min(xs)) + w * (max(ys) - min(ys)), "mixed-control")
    for w, h, beta in itertools.product(range(4), range(4), (Q(-1, 3), Q(0), Q(1, 4))):
        p = [(2, -3), (2 + w, -3), (2 + w, h - 3), (2, h - 3)]
        lhs = sum(smooth_axes(dx, dy, beta) for dx, dy in directed(p))
        # Integral of h*(1-3 beta cos(2 theta)); Fourier moments of |cos|,|sin| are +/-4:3.
        rhs = 2 * (w + h) - 2 * beta * (w - h)
        need(lhs == rhs, "C2-control")
    # Diffuse + signed on a compact parameter interval: integrate s-density piecewise exactly.
    ts = knots(8)
    dvs = jump([tent(t) for t in ts])
    for idx, (a, b) in enumerate(zip(ts, ts[1:])):
        x = Q(a + b, 2)
        mass = sum(dvs[:idx]) + Q(dvs[idx], 2)
        need(mass == tent(x), "Stieltjes")
    # Direct evaluation of the old indicator intervals, with a certified tail for y_k.
    old = []
    for k in range(0, 65):
        y = Q(k, k + 1)
        old.append(sum(1 for j in range(1, k + 2) if Q(2*j - 1, 2*j) <= y < Q(2*j, 2*j + 1)))
        need(Q(2*k + 3, 2*k + 4) > y, "old-tail")
        need((k == 0 or old[-1] != old[-2]) and old[-1] == k % 2, "old-parity")
        need((k + 1) == (1 - y).denominator, "old-growth")
    need(tv(old) == 64, "old-chain")
    counts["old_step_jumps"] = 64
    counts["smooth_rectangles"] = 48
    return counts


MUTANTS = [
    ("1 - Q(1, 2 ** (n - 1))", "2 - Q(1, 2 ** (n - 1))"),
    ("n * (right - left)", "(n + 1) * (right - left)"),
    ("2 * min(x - left, right - x)", "min(x - left, right - x)"),
    ("2 * min(x - left, right - x)", "2 * max(x - left, right - x)"),
    ("Q(l + r, 2), r", "Q(l + r, 3), r"),
    ("[grid(1)]", "[grid(2)]"),
    ("sum(abs(b - a)", "sum((b - a)"),
    ("[b - a for a, b", "[a - b for a, b"),
    ("val * (-1) ** i", "val * 1 ** i"),
    ("max(a[0], b[0]), min(a[1], b[1])", "min(a[0], b[0]), min(a[1], b[1])"),
    ("max(a[0], b[0]), min(a[1], b[1])", "max(a[0], b[0]), max(a[1], b[1])"),
    ("if l <= r else", "if l < r else"),
    ("min(a[0], b[0]), max(a[1], b[1])", "max(a[0], b[0]), max(a[1], b[1])"),
    ("min(a[0], b[0]), max(a[1], b[1])", "min(a[0], b[0]), min(a[1], b[1])"),
    ("tent(a[1]) if", "tent(a[0]) if"),
    ("int(bool(mask & body))", "int(bool(mask | body))"),
    ("min(a * x + b * y", "max(a * x + b * y"),
    ("min(a * x + b * y", "min(a * y + b * x"),
    ("lin_min(p, a, b) <= c", "lin_min(p, a, b) < c"),
    ("(1, t), (1, 1)", "(t, 1), (1, 1)"),
    ("b[1] - a[1]", "a[1] - b[1]"),
    ("b[0] - a[0]", "a[0] - b[0]"),
    ("dx * tent(Q(dy, dx))", "tent(Q(dy, dx))"),
    ("dx * tent(Q(dy, dx))", "dx * tent(Q(-dy, dx))"),
    ("return -y * tent", "return y * tent"),
    ("Q(-x, y)", "Q(x, y)"),
    ("x * v - y * u", "x * v + y * u"),
    ("max(0, b) - max(0, -a)", "max(0, b) + max(0, -a)"),
    ("+ min(0, b) - min(0, a)", "+ min(0, b) + min(0, a)"),
    ("max(0, w * dy) + max(0, -h * dx)", "max(0, w * dy) + 2 * max(0, -h * dx)"),
    ("abs(dx) * (1 - beta)", "abs(dx) * (1 + beta)"),
    ("abs(dy) * (1 + beta)", "abs(dy) * (1 - beta)"),
    ("rect[0] <= s <= rect[1]", "rect[0] < s <= rect[1]"),
    ("sum(item * wt for", "sum(item * abs(wt) for"),
    ("if x <= 0 or x >= 1:\n        return Q(0)", "if x <= 0 or x >= 1:\n        return Q(1)"),
    ("if dx <= 0:\n        return Q(0)", "if dx <= 0:\n        return Q(1)"),
]


def gates(source):
    raw = source.encode("ascii")
    need(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "LF")
    need(max(map(len, raw.splitlines())) <= 115, "width")
    for node in ast.walk(ast.parse(source)):
        need(not isinstance(node, (ast.Div, ast.Assert)), "ast")
        need(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "float-literal")
        need(not isinstance(node, ast.Attribute) or node.attr != "write_text", "writing")


def mutations():
    src = Path(__file__).read_bytes().decode("ascii")
    gates(src)
    a, b, c = src.partition("# END MODEL\n")
    need(bool(b), "boundary")
    receipts = []
    mode = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as tmp:
        for i, (before, after) in enumerate(MUTANTS, 1):
            need(a.count(before) == 1 and before != after, "mutation-selector-" + str(i))
            changed = a.replace(before, after, 1) + b + c
            fp = Path(tmp).joinpath("mutant_%02d.py" % i)
            fp.write_bytes(changed.encode("ascii"))
            compile(changed, str(fp), "exec")
            proc = subprocess.run([sys.executable] + mode + [str(fp)], capture_output=True, timeout=20)
            need(proc.returncode == 1 and not proc.stderr and proc.stdout.startswith(b"FAIL "),
                 "mutant-survived-or-crashed-" + str(i) + ": " + proc.stdout.decode("ascii")[:100])
            msg = proc.stdout.decode("ascii").strip()
            sid = hashlib.sha256(fp.read_bytes()).hexdigest()
            receipts.append("%02d %s %s" % (i, sid, msg))
    print("\n".join(receipts))
    print("MUTANTS killed=%d stderr_bytes=0 digest=%s" %
          (len(receipts), hashlib.sha256("\n".join(receipts).encode("ascii")).hexdigest()))


def main():
    try:
        gates(Path(__file__).read_bytes().decode("ascii"))
        info = run()
        print("PASS " + " ".join(k + "=" + str(v) for k, v in sorted(info.items())))
        if sys.argv[1:] == ["--mutations"]:
            mutations()
        elif sys.argv[1:]:
            raise Failure("arguments")
        return 0
    except Failure as err:
        print("FAIL " + str(err))
        return 1


if __name__ == "__main__":
    sys.exit(main())
