"""Finite arithmetic checks accompanying the curve-fragment proof; no continuum claim is inferred."""
import ast
import hashlib
from itertools import combinations, product
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(ok, tag):
    if not ok:
        raise ValueError(tag)


def edge(x, y):
    return sum(abs(a - b) for a, b in zip(x, y))


def pathlen(vertices):
    return sum(edge(u, v) for u, v in zip(vertices, vertices[1:]))


def gapnum(a, b, n, k):
    return (n - k) * a + k * b


def shift_member(t, h, w, s):
    return (t - s) % h < w


def lower_removed(r, h, w):
    return max(0, r - 2 * h) * w


def survive_lower(mass, spent):
    return mass - sum(spent)


def avg_num(mass, w):
    return mass * w


def thin_upper(r, den, num):
    return r * (4 * den - 3 * num)


def chord_lower(r, den, num):
    return r * (4 * den - num)


def lower(x, anchors, vals):
    return max(v - edge(x, a) for a, v in zip(anchors, vals))


def upper(x, anchors, vals):
    return min(v + edge(x, a) for a, v in zip(anchors, vals))


def clamp(lower_end, upper_end, q):
    return max(lower_end, min(q, upper_end))


def box_gap(a, b, c, d):
    return max(0, a - d, c - b)


def strict(gap, dist):
    return gap < dist


def bary(values, weights):
    return sum(v * w for v, w in zip(values, weights))


def primitive(bits):
    out = [0]
    for bit in bits:
        out.append(out[-1] + bit)
    return out


def inc(primitive_vals, a, b):
    return primitive_vals[b] - primitive_vals[a]


def linearize(path, coeff):
    return tuple(sum(k * (b[j] - a[j]) for k, a, b in zip(coeff, path, path[1:])) for j in (0, 1))


def lpair(f, v):
    return sum(a * b for a, b in zip(f, v))


def slack(dist, value):
    return dist - value


def classify(mass, short_mass, norm):
    return mass == norm and short_mass == 0


def tests():
    count = [0]

    def check(ok, tag):
        count[0] += 1
        need(ok, tag)

    route = [(0, 0), (0, 5), (3, 5), (3, 1), (-2, 1)]
    lengths = [0, 5, 8, 12, 17]
    for i, j in combinations(range(len(route)), 2):
        a, b = route[i], route[j]
        distance = abs(a[0] - b[0]) + abs(a[1] - b[1])
        check(edge(a, b) == distance, "two coordinate chord")
        check(pathlen(route[i:j + 1]) == lengths[j] - lengths[i], "additive length")
        check(distance <= lengths[j] - lengths[i], "length dominates chord")
    for a, b, n in product(range(-2, 3), range(-2, 3), range(1, 8)):
        line = [gapnum(a, b, n, k) for k in range(n + 1)]
        check(line[0] == a * n and line[-1] == b * n, "affine endpoints")
        check(all(y - x == b - a for x, y in zip(line, line[1:])), "constant gap speed")

    mass_set = (0, 2, 3, 11, 15, 28, 32)
    for h in (2, 3, 5, 7):
        for w in range(1, h):
            totals = []
            for s in range(h):
                residues = {(s + i) % h for i in range(w)}
                for t in range(-h, h + 2):
                    check(shift_member(t, h, w, s) == (t % h in residues), "translated strip")
                totals.append(sum(t % h in residues for t in mass_set))
                for a, r in product(range(h), (2 * h, 7 * h + 1, 8 * h, 10 * h + 3)):
                    removed = sum(t % h in residues for t in range(a, a + r))
                    check(lower_removed(r, h, w) == w * max(0, r - h - h), "two boundary cells")
                    check(h * removed >= lower_removed(r, h, w), "periodic lower bound")
                    if r >= 8 * h:
                        check(4 * h * removed >= 3 * w * r, "three-quarter loss")
            n = len(mass_set)
            check(sum(totals) == avg_num(n, w), "phase double count")
            check(min(totals) * h <= avg_num(n, w), "good phase")
    bags = ({1, 2}, {2, 5}, {7})
    keep = set(range(12)).difference(*bags)
    check(survive_lower(12, list(map(len, bags))) == 7 and len(keep) >= 7, "union loss bound")
    for den, r in product((8, 16, 32, 64, 128), (1, 3, 25, 71)):
        up = thin_upper(r, den, 1)
        low = chord_lower(r, den, 1)
        check(4 * den * r - up == 3 * r, "strip deficit")
        check(4 * den * r - low == r, "speed deficit")
        check(up < low, "chord margin")

    pts = [(x, y) for x, y in product((0, 2, 4, 6), (0, 3))]
    anchors = (pts[0], pts[-2], pts[3])
    vals = (-1, 3, 0)
    intervals = {}
    weights = (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21)
    support = tuple(range(-10, 11))
    sums = {}
    for x in pts:
        lo, hi = lower(x, anchors, vals), upper(x, anchors, vals)
        valid = [q for q in range(-20, 21) if all(abs(q - k) <= edge(x, v) for v, k in zip(anchors, vals))]
        check((lo, hi) == (min(valid), max(valid)), "admissible extension interval")
        intervals[x] = (lo, hi)
        vals_x = []
        for q in support:
            v = clamp(lo, hi, q)
            check(v in valid and abs(v - q) == min(abs(k - q) for k in valid), "clamp projection")
            vals_x.append(v)
        sums[x] = bary(vals_x, weights)
        independent = sum(sum([v] * w) for v, w in zip(vals_x, weights))
        check(sums[x] == independent, "convex averaging numerator")
    for x, y in combinations(pts, 2):
        lo, hi = intervals[x]
        ll, hh = intervals[y]
        g = min(abs(a - b) for a in range(lo, hi + 1) for b in range(ll, hh + 1))
        check(box_gap(lo, hi, ll, hh) == g, "inter-interval distance")
        check(strict(g, edge(x, y)), "strict extension possible")
        check(abs(sums[x] - sums[y]) < sum(weights) * edge(x, y), "strict weighted extension")
    for a, b in product(range(4), repeat=2):
        check(strict(a, b) == (a in range(b)), "strict threshold boundary")
    for a, b in combinations(range(-3, 4), 2):
        for c, d in combinations(range(-3, 4), 2):
            oracle = min(abs(x - y) for x in range(a, b + 1) for y in range(c, d + 1))
            check(box_gap(a, b, c, d) == oracle, "separated and overlapping boxes")

    for bits in product((0, 1), repeat=5):
        v = primitive(bits)
        check(v == [sum(bits[:j]) for j in range(6)], "indicator primitive")
        for a, b in combinations(range(6), 2):
            check(inc(v, a, b) == sum(bits[a:b]), "integral over a chord")
        check(sum(b * inc(v, j, j + 1) for j, b in enumerate(bits)) == sum(bits), "calibration")
    for coeff in product((-1, 0, 1), repeat=4):
        v = linearize(route, coeff)
        ref = (3 * coeff[1] - 5 * coeff[3], 5 * coeff[0] - 4 * coeff[2])
        check(v == ref, "step operator")
        check(edge(v, (0, 0)) <= sum(abs(k) * d for k, d in zip(coeff, (5, 3, 4, 5))), "contraction")
        for f in ((1, 1), (0, -1), (1, -1)):
            check(lpair(f, v) == f[0] * ref[0] + f[1] * ref[1], "scalar derivative pairing")
    for d in range(1, 7):
        for v in range(-d, d + 1):
            check(slack(d, v) == len(range(v, d)), "oriented deficit")
    for w0, w1, w2 in product(range(3), repeat=3):
        mass = w0 + w1 + w2
        gap = w1 + 2 * w2
        norm = mass - gap
        check(classify(mass, w1 + w2, norm) == (gap == 0), "positive saturation model")
    for m, q, n in product(range(3), repeat=3):
        check(classify(m, q, n) == ((m, q) == (n, 0)), "two independent optimality conditions")
    return count[0]


# Mutation catalogue: one physical line in the mathematical core is changed per independent copy.
MUTANTS = (
    ("return sum(abs(a - b)", "return max(abs(a - b)"),
    ("in zip(vertices, vertices[1:])", "in zip(vertices, vertices[2:])"),
    ("return (n - k) * a + k * b", "return (n + k) * a + k * b"),
    ("return (t - s) % h < w", "return (t + s) % h < w"),
    ("return (t - s) % h < w", "return (t - s) % h <= w"),
    ("max(0, r - 2 * h) * w", "max(0, r - h) * w"),
    ("return mass - sum(spent)", "return mass - max(spent)"),
    ("return mass * w", "return mass + w"),
    ("4 * den - 3 * num", "4 * den - 2 * num"),
    ("4 * den - num", "4 * den + num"),
    ("return max(v - edge(x, a)", "return min(v - edge(x, a)"),
    ("return min(v + edge(x, a)", "return max(v + edge(x, a)"),
    ("min(q, upper_end)", "max(q, upper_end)"),
    ("max(lower_end, min(q", "min(lower_end, min(q"),
    ("max(0, a - d, c - b)", "max(0, c - b)"),
    ("max(0, a - d, c - b)", "max(0, a - d)"),
    ("return gap < dist", "return gap <= dist"),
    ("v * w for v, w", "v + w for v, w"),
    ("out[-1] + bit", "out[-1] - bit"),
    ("primitive_vals[b] - primitive_vals[a]", "primitive_vals[a] - primitive_vals[b]"),
    ("k * (b[j] - a[j])", "k * (a[j] - b[j])"),
    ("a * b for a, b in zip(f, v)", "a + b for a, b in zip(f, v)"),
    ("return dist - value", "return dist - abs(value)"),
    ("mass == norm and short_mass == 0", "mass == norm or short_mass == 0"),
)


def mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    head, split, tail = src.partition("# Mutation catalogue:")
    need(bool(split), "missing catalogue")
    with tempfile.TemporaryDirectory() as tmp:
        file = Path(tmp, "changed.py")
        for old, new in MUTANTS:
            need(head.count(old) == 1, "nonunique target: " + old)
            altered = head.replace(old, new) + split + tail
            need(sum(a != b for a, b in zip(src.splitlines(), altered.splitlines())) == 1, "physical change")
            ast.parse(altered)
            file.write_bytes(altered.encode("ascii"))
            p = subprocess.run([sys.executable, "-B", "-S", str(file), "--probe"], capture_output=True)
            need(p.returncode == 1 and p.stdout.startswith(b"math-check:") and not p.stderr, "survivor: " + old)
    print("physical mutations rejected:", len(MUTANTS))


def main():
    arg = sys.argv[1:]
    if arg == ["--mutate"]:
        mutate()
        return
    if arg not in ([], ["--probe"]):
        raise ValueError("unrecognized arguments")
    n = tests()
    if arg == []:
        print("finite exact checks:", n)
        print("coverage: arc, gap, phase, strict extension, contraction, calibration, optimality")
        print("continuum argument: analytic, not inferred from the finite checks")


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        print("math-check:", exc)
        sys.exit(1)

