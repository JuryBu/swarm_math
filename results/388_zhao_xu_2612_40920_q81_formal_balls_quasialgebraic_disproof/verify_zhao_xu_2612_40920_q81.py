"""Exact finite restrictions and analytic constants for the integer-product counterexample.

Finite word inputs stand for infinite integer sequences with all later coordinates zero.
The finite tests are regression evidence, not an enumeration of the full space.
Run with --mutate to execute physical source variants in two optimization modes.
"""
import ast
import itertools
from fractions import Fraction
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class CheckFailure(Exception):
    pass


def check(condition, label):
    if not condition:
        raise CheckFailure(label)


def digit2(u, v):
    gap = abs(u - v)
    if gap == 0:
        return 0
    if gap == 1:
        return 2
    return 3


def weight_tick(length, j):
    return 1 << (length - 1 - j)


def distance_tick(a, b):
    # One tick is 1/(8*2**(length-1)); both tuples must have the same positive length.
    z = [weight_tick(len(a), i) * digit2(x, y) for i, (x, y) in enumerate(zip(a, b))]
    return 3 * max(z) + sum(z)


def radius_tick(length, n):
    return 8 * weight_tick(length, n)


def first(a, b):
    return next((i for i in range(len(a)) if a[i] != b[i]), None)


def prefix(a, b, n):
    return a[:n + 1] == b[:n + 1]


def moved(a, n, step):
    return a[:n] + (a[n] + step,) + a[n + 1:]


def right(a, n):
    return moved(a, n, 1)


def left(a, n):
    return moved(a, n, -1)


def extremal(family):
    return max(right(a, n) for a, n in family)


def in_open(d, r):
    return d < r


def in_closed(d, r):
    return d <= r


def on_sphere(d, r):
    return d == r


def exact_model(a, b):
    # Independent rational evaluation: no scaled-distance routines used.
    ds = []
    for i in range(len(a)):
        k = abs(a[i] - b[i])
        ds.append(Fraction((0, 2, 3)[min(k, 2)], 2 << i))
    return Fraction(3, 4) * max(ds) + Fraction(1, 4) * sum(ds)


def word_suite():
    count = 0
    for length in range(1, 5):
        a = (0,) * length
        tick = Fraction(1, 8 << (length - 1))
        for b in itertools.product(range(-2, 3), repeat=length):
            d = distance_tick(a, b)
            check(tick * d == exact_model(a, b), "rational distance")
            m = first(a, b)
            nz = [j for j, x in enumerate(b) if x]
            gold = min(nz) if nz else None
            check(m == gold, "first differing coordinate")
            if m is not None:
                w = radius_tick(length, m)
                check(w <= d and 8 * d <= 15 * w, "two-sided band")
                check((d == w) == (len(nz) == 1 and abs(b[m]) == 1), "lower band equality")
            for n in range(length):
                r = radius_tick(length, n)
                check(r * tick == Fraction(1, 1 << n), "radius ticks")
                gold_open = all(b[j] == 0 for j in range(n + 1))
                check(prefix(a, b, n) == gold_open, "cylinder coordinates")
                check(in_open(d, r) == gold_open, "open cylinder")
                gold_sphere = nz == [n] and abs(b[n]) == 1
                check(on_sphere(d, r) == gold_sphere, "sphere equality")
                check(in_closed(d, r) == (gold_open or gold_sphere), "closed cylinder plus tips")
                check((b == right(a, n)) == (nz == [n] and b[n] == 1), "right tip coordinates")
                check((b == left(a, n)) == (nz == [n] and b[n] == -1), "left tip coordinates")
                if gold_open:
                    check(b < right(a, n), "strict lexicographic upper bound")
                count += 1
    return count


def metric_suite():
    # Translation invariance makes relative-word enumeration in word_suite meaningful.
    grid = tuple(itertools.product((-1, 0, 1), repeat=2))
    cache = {(x, y): distance_tick(x, y) for x, y in itertools.product(grid, repeat=2)}
    for x, y in itertools.product(grid, repeat=2):
        v = (7, -11)
        xx = tuple(a + b for a, b in zip(x, v))
        yy = tuple(a + b for a, b in zip(y, v))
        check(cache[x, y] == distance_tick(xx, yy), "translation")
        check(cache[x, y] == cache[y, x], "symmetry")
        check((cache[x, y] == 0) == (x == y), "separation")
    for x, y, z in itertools.product(grid, repeat=3):
        check(cache[x, z] <= cache[x, y] + cache[y, z], "triangle")
    return len(grid) ** 3


def constants_suite():
    # The first-difference bound is attained for an infinite tail of maximal digit distances.
    h = Fraction(3, 2)
    band = Fraction(3, 4) * h + Fraction(1, 4) * 2 * h
    check(band == Fraction(15, 8), "infinite upper constant")
    check(band * Fraction(1, 2) == Fraction(15, 16) < 1, "strict adjacent band separation")
    for length in (1, 2, 4, 9, 23):
        a, b = (0,) * length, (2,) * length
        value = Fraction(distance_tick(a, b), 8 << (length - 1))
        remainder = Fraction(3, 4 << length)
        check(value + remainder == band, "sharp finite truncation with geometric tail")
    # Repeated positive steps disprove the strong triangle inequality, not the ordinary one.
    x, y, z = (0, 0), (0, 1), (0, 2)
    check(distance_tick(x, z) > max(distance_tick(x, y), distance_tick(y, z)), "not ultrametric")
    # Zero-radius sphere is singleton {a} and open ball is empty.
    a0 = (0, 0)
    for b0 in itertools.product((-1, 0, 1), repeat=2):
        d0 = distance_tick(a0, b0)
        check(not in_open(d0, 0), "zero open ball empty")
        check(on_sphere(d0, 0) == (b0 == a0), "zero sphere singleton")
        check(in_closed(d0, 0) == (b0 == a0), "zero closed ball singleton")
    # Near-equal witness: unit step at m=0 plus remote step at m=1 gives 19/16 * w_0 > w_0.
    check(exact_model((0, 0), (1, 2)) == Fraction(19, 16), "near-equal remote tail")
    check(not on_sphere(distance_tick((0, 0), (1, 2)), radius_tick(2, 0)), "remote tail off sphere")


def family_suite():
    balls = tuple((v, n) for v in itertools.product((0, 1), repeat=2) for n in range(2))
    count = 0
    for k in range(1, len(balls) + 1):
        for fam in itertools.combinations(balls, k):
            p = extremal(fam)
            radii = [radius_tick(len(a), n) for a, n in fam]
            ds = [distance_tick(a, p) for a, n in fam]
            check(any(on_sphere(d, r) for d, r in zip(ds, radii)), "endpoint is attained")
            check(not any(in_open(d, r) for d, r in zip(ds, radii)), "finite-union escape")
            count += 1
    # Explicit tied mixed-depth family: ((0, 0), 0) and ((1, -1), 1) share right tip (1, 0).
    tied = (((0, 0), 0), ((1, -1), 1), ((0, 1), 1))
    p_tied = extremal(tied)
    check(p_tied == (1, 0), "tied mixed-depth right tip")
    for a, n in tied:
        check(not in_open(distance_tick(a, p_tied), radius_tick(2, n)), "tied escape")
    check(any(on_sphere(distance_tick(a, p_tied), radius_tick(2, n)) for a, n in tied), "tied attained")
    return count + 1


def run_checks():
    counts = (word_suite(), metric_suite(), family_suite())
    constants_suite()
    print("PASS: relative-word/level cases=%d; triangle triples=%d; nonempty families=%d" % counts)
    print("PASS: exact upper band=15/8; next band=15/16; finite sphere and endpoint regressions")


# Each entry changes a model routine, never the tests. Labels are accepted first-failure diagnostics.
VARIANTS = (
    ("false identity", "if gap == 0:", "if gap == 3:", "rational distance"),
    ("wide adjacency", "if gap == 1:", "if gap <= 2:", "rational distance"),
    ("short adjacency", "return 2", "return 1", "rational distance"),
    ("large far distance", "return 3\n", "return 4\n", "rational distance"),
    ("reversed weights", "length - 1 - j", "j", "two-sided band"),
    ("sup to inf", "max(z) + sum(z)", "min(z) + sum(z)", "rational distance"),
    ("smaller sup coefficient", "3 * max(z)", "2 * max(z)", "rational distance"),
    ("truncate sum", "+ sum(z)", "+ sum(z[:-1])", "rational distance"),
    ("sup alone", "3 * max(z) + sum(z)", "4 * max(z)", "rational distance"),
    ("shift radius", "8 * weight_tick", "7 * weight_tick", "radius ticks"),
    ("last disagreement", "for i in range(len(a)) if", "for i in reversed(range(len(a))) if",
     "first differing coordinate"),
    ("short prefix", "a[:n + 1] == b[:n + 1]", "a[:n] == b[:n]", "cylinder coordinates"),
    ("wrong moved coordinate", "(a[n] + step,)", "(a[n] - step,)", "right tip coordinates|left tip coordinates"),
    ("long right step", "return moved(a, n, 1)", "return moved(a, n, 2)", "right tip coordinates"),
    ("collapse left tip", "return moved(a, n, -1)", "return moved(a, n, 0)", "left tip coordinates"),
    ("minimize endpoint", "return max(right(a, n)", "return min(right(a, n)", "finite-union escape"),
    ("include open boundary", "return d < r\n", "return d <= r\n", "open cylinder"),
    ("exclude closed boundary", "return d <= r\n", "return d < r\n", "closed cylinder plus tips"),
    ("upper instead of level", "return d == r\n", "return d >= r\n", "sphere equality"),
    ("reverse lex tuple compare", "return max(right(a, n) for a, n in family)",
     "return max((right(a, n)[::-1], right(a, n)) for a, n in family)[1]", "finite-union escape"),
    ("ignore first digit in tick", "weight_tick(len(a), i) * digit2(x, y)",
     "weight_tick(len(a), i) * (0 if i == 0 else digit2(x, y))", "rational distance"),
)


def source_rules(data):
    check(b"\r" not in data and data.endswith(b"\n"), "LF source")
    check(data.isascii() and not data.startswith(b"#!"), "ASCII without shebang")
    check(max(map(len, data.splitlines())) <= 115, "source line length")
    tree = ast.parse(data.decode("ascii"))
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Div, ast.Assert)), "no true division or assert")
        check(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "no floats")


def invoke(path, opt):
    flags = ["-B", "-S"] + (["-O"] if opt else [])
    proc = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True, timeout=30)
    return proc.returncode, proc.stdout, proc.stderr


def mutate():
    src = Path(__file__).read_bytes()
    source_rules(src)
    main, marker, harness = src.partition(b"# Each entry changes a model routine")
    check(bool(marker), "model boundary")
    path = Path(__file__).resolve()
    baseline = invoke(path, False)
    check(baseline == invoke(path, True) and baseline[0] == 0 and not baseline[2], "baseline mode comparison")
    signatures = set()
    with tempfile.TemporaryDirectory() as folder:
        for i, (name, old, new, labels) in enumerate(VARIANTS, 1):
            a, b = old.encode("ascii"), new.encode("ascii")
            check(main.count(a) == 1, "nonunique mutation site: " + name)
            changed = main.replace(a, b, 1) + marker + harness
            check(changed != src and changed not in signatures, "distinct physical variant")
            signatures.add(changed)
            target = Path(folder, "variant_%02d.py" % i)
            target.write_bytes(changed)
            check(target.read_bytes() == changed, "mutant readback")
            normal = invoke(target, False)
            check(normal == invoke(target, True), "mutant mode comparison: " + name)
            allowed = [("FAIL: " + s + "\n").encode("ascii") for s in labels.split("|")]
            check(normal[0] == 1 and not normal[2] and normal[1] in allowed, "unexpected mutant: " + name)
            print("KILLED %02d %s: %s" % (i, name, normal[1].decode("ascii").strip()))
    print("PASS: %d physical source variants killed in both modes; diagnostics byte-identical" % len(signatures))


def main():
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif not sys.argv[1:]:
        run_checks()
    else:
        raise CheckFailure("usage: verify script [--mutate]")


if __name__ == "__main__":
    try:
        main()
    except CheckFailure as exc:
        print("FAIL: " + str(exc))
        sys.exit(1)
