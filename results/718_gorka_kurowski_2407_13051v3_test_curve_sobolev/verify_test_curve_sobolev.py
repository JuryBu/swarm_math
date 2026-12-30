import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

POINT = (0, 2, 5, 9)
VALUE = (1, -2, 4, 0)
GRAD = (3, 1, 3, 1)
MASS = (1, 2, 3, 4)
DIST = ((0, 2, 5, 9), (2, 0, 3, 7), (5, 3, 0, 4), (9, 7, 4, 0))


def check(test, name):
    if not test:
        print("CHECK FAILED: " + name)
        raise SystemExit(17)


def dist(i, j):
    return abs(POINT[i] - POINT[j])  # <distance>


def forward(i, j, g):
    return dist(i, j) * g[j]  # <forward>


def jump(i, j, g):
    cost = forward(i, j, g) + forward(j, i, g)  # <reverse>
    return F(cost, 2)  # <symmetry>


def path_cost(path, g):
    return sum(jump(i, j, g) for i, j in zip(path, path[1:]))  # <path>


def mass_cost(a, b, s, t, p):
    return a * s ** p + b * t ** p  # <energy>


def linear_min(a, b, d):
    return F(2 * min(a, b), d)  # <linear>


def square_min(a, b, d):
    return F(4 * a * b, d * d * (a + b))  # <quadratic>


def square_arg(a, b, d):
    s = F(2 * b, d * (a + b))  # <arg-left>
    t = F(2 * a, d * (a + b))  # <arg-right>
    return s, t


def square_remainder(a, b, s, t):
    return F((a * s - b * t) ** 2, a + b)  # <remainder>


def layer(i, level):
    return 2 * i <= level  # <layer>


def cone(j, i, level):
    return j + level * int(i != j)  # <cone>


def clip(x, level):
    return max(-level, min(level, x))  # <clip>


def extension(i, k):
    level = 2 * k  # <threshold>
    good = [j for j in range(1, k + 1) if layer(j, level)]
    return clip(min(cone(j, i, level) for j in good), level)


def residue(i, k):
    return i - extension(i, k)  # <residue>


def localized(i, k):
    return 8 * i if i > k else 0  # <tail-charge>


def dyadic(i):
    return F(1, 2 ** i)  # <mass>


def first_moment(k):
    return (2 * k + 4) * dyadic(k)  # <first-moment>


def second_moment(k):
    return 4 * (k * k + 4 * k + 6) * dyadic(k)  # <second-moment>


def geometric_stage(n):
    return 1 - dyadic(n)  # <stage>


def alternating_gap(n):
    return F(1, n) - F(1, n + 1)  # <gap>


def forced_height(n):
    return n * (n + 1)  # <height>


def cheaper_atom(n):
    return F(1, (n + 1) ** 2)  # <cheaper-atom>


def cutoff(r, radius):
    return max(0, min(1, F(r - radius, radius)))  # <cutoff>


def compact_window(n):
    return sum(dyadic(i) for i in range(1, n + 1))  # <probability>


def dirac_average(costs, weights):
    return sum(w * z for w, z in zip(weights, costs))  # <test-measure>


def run():
    check((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize) ==
          (int(os.environ["REPLAY_B"]), int(os.environ["REPLAY_S"]), int(os.environ["REPLAY_O"]))
          if "REPLAY_B" in os.environ else True, "child flags")
    for i, j in itertools.product(range(4), repeat=2):
        d, a, b = DIST[i][j], MASS[i], MASS[j]
        check(dist(i, j) == d, "line metric")
        check(forward(i, j, GRAD) == d * GRAD[j], "oriented Stieltjes atom")
        edge = F(d * (GRAD[i] + GRAD[j]), 2)
        check(jump(i, j, GRAD) == edge, "symmetrized atom")
        check(abs(VALUE[i] - VALUE[j]) <= edge, "global pair test")
        if i == j:
            continue
        req = F(2, d)
        cheap = (req, 0) if a <= b else (0, req)
        check(mass_cost(a, b, *cheap, 1) == linear_min(a, b, d), "linear extremizer")
        s, t = square_arg(a, b, d)
        check(s + t == req and a * s == b * t, "quadratic optimizer")
        check(square_min(a, b, d) == a * s * s + b * t * t, "positive modulus")
        for scale, mid in itertools.product(range(1, 4), range(12)):
            x = req * scale * F(mid, 11)
            y = req * scale - x
            e = mass_cost(a, b, x, y, 2)
            bound = square_min(a, b, d) * scale ** 2
            check(e == bound + square_remainder(a, b, x, y), "exact quadratic certificate")
            check(mass_cost(a, b, x, y, 1) >= linear_min(a, b, d), "linear bound")

    paths = 0
    for path in itertools.product(range(4), repeat=4):
        ds = [DIST[i][j] for i, j in zip(path, path[1:])]
        if not any(ds):
            continue
        occ = [F(0) for _ in range(4)]
        for d, i, j in zip(ds, path, path[1:]):
            occ[i] += F(d, 2)
            occ[j] += F(d, 2)
        reference = sum(z * y for z, y in zip(occ, GRAD))
        total = path_cost(path, GRAD)
        check(reference == total == path_cost(path[::-1], GRAD), "two orientations")
        delta = abs(VALUE[path[0]] - VALUE[path[-1]])
        check(delta <= total and sum(occ) == sum(ds), "occupation mass and jump chain")
        for k in (1, 2, 5):
            error = [(1 - geometric_stage(k)) * v for v in VALUE]
            check(abs(error[path[0]] - error[path[-1]]) <= dyadic(k) * total, "Cauchy error gradient")
            check(error == [F(v, 2 ** k) for v in VALUE], "actual Cauchy error")
        check(dirac_average((total, 0), (1, 0)) == total, "Dirac agrees with curve")
        check(dirac_average((total, delta), (2, 3)) == 2 * reference + 3 * delta, "test-measure integral")
        paths += 1
    check(paths == 252, "nonconstant curves")

    for k in range(1, 13):
        for i in range(1, 26):
            check(layer(i, 2 * k) == (i <= k), "closed threshold layer")
            val = extension(i, k)
            ref = i if i <= k else 2 * k
            check(cone(2, i, 2 * k) == 2 + (0 if i == 2 else 2 * k), "McShane cone")
            check(val == ref and residue(i, k) == i - ref, "clipped extension and residual")
            check(localized(i, k) == (0 if i <= k else 8 * i), "localized pair charge")
            check(abs(i - ref) <= (0 if i <= k else 4 * i), "amplitude error tail")
            for j in (1, k, k + 1, 25):
                for level in (k, k + 2):
                    u = extension(i, level) - val
                    v = extension(j, level) - extension(j, k)
                    lhs = abs(u - v)
                    cap = 2 * (k + level)
                    rhs = min(cap, localized(i, k)) + min(cap, localized(j, k))
                    check(lhs <= rhs * int(i != j), "difference with capped tail charge")
        check(clip(-3 * k, 2 * k) == -2 * k and clip(3 * k, 2 * k) == 2 * k, "two-sided cap")
        check(cutoff(k, k) == 0 and cutoff(2 * k, k) == 1, "bounded support")
        check(cutoff(3 * k, 2 * k) == F(1, 2), "cutoff transition")
        check(dyadic(k) * 2 ** k == 1, "base mass")
        for p, moment in ((1, first_moment), (2, second_moment)):
            partial = sum(F((2 * i) ** p, 2 ** i) for i in range(k + 1, k + 10))
            check(moment(k) == partial + moment(k + 9), "exact geometric tail")
        check(compact_window(k) + F(1, 2 ** k) == 1, "unit probability compact-support example")
        check(geometric_stage(k + 1) - geometric_stage(k) == F(1, 2 ** (k + 1)), "geometric step")
    for n in range(1, 65, 2):
        gap, height, cheap = alternating_gap(n), forced_height(n), cheaper_atom(n)
        check(gap == F(1, n * n + n), "distance between alternating atoms")
        check(gap * height == 1, "necessary gradient height")
        check(cheap == min(F(1, n * n), F(1, (n + 1) * (n + 1))), "cheaper endpoint")
        for p in (1, 2, 3):
            check(cheap * height ** p >= F(n, n + 1), "disjoint divergence bound")
    print("PASS: 12 ordered jumps; linear and quadratic modulus; 252 nonconstant four-value paths.")
    print("PASS: core error gradients, Dirac tests, clipped extensions, exact tails, 32 disjoint pairs.")


CHANGES = (
    ("distance", " - ", " + "),
    ("forward", "g[j]", "g[i]"),
    ("reverse", "forward(j, i, g)", "forward(i, j, g)"),
    ("symmetry", "cost, 2", "cost, 3"),
    ("path", "path[1:]", "path[2:]"),
    ("energy", "t ** p", "t ** (p + 1)"),
    ("linear", "min(", "max("),
    ("quadratic", "4 * a", "3 * a"),
    ("arg-left", "2 * b", "2 * a"),
    ("arg-right", "2 * a", "2 * b"),
    ("remainder", "a * s - b", "a * s + b"),
    ("layer", "<=", "<"),
    ("cone", "i != j", "i == j"),
    ("clip", "max(-level", "max(0"),
    ("threshold", "2 * k", "3 * k"),
    ("residue", "i - extension", "i + extension"),
    ("tail-charge", "8 * i", "7 * i"),
    ("mass", "2 ** i", "3 ** i"),
    ("first-moment", "k + 4", "k + 3"),
    ("second-moment", "k + 6", "k + 5"),
    ("stage", "1 - dyadic", "1 + dyadic"),
    ("gap", "n + 1", "n + 2"),
    ("height", "n + 1", "n + 2"),
    ("cheaper-atom", "n + 1", "n + 2"),
    ("cutoff", "r - radius", "r + radius"),
    ("probability", "n + 1", "n"),
    ("test-measure", "w * z", "w + z"),
)


def mutate():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    b, s, o = sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize
    flags = (["-B"] if b else []) + (["-S"] if s else []) + ["-O"] * o
    env = dict(os.environ, REPLAY_B=str(b), REPLAY_S=str(s), REPLAY_O=str(o))
    with tempfile.TemporaryDirectory(prefix="curve-norm-mutations-") as root:
        for label, before, after in CHANGES:
            target = [i for i, line in enumerate(lines) if line.rstrip().endswith("# <" + label + ">")]
            check(len(target) == 1, "unique mutation line")
            n = target[0]
            check(lines[n].count(before) == 1, "unique source fragment")
            copy = lines[:]
            copy[n] = lines[n].replace(before, after)
            check(sum(x != y for x, y in zip(copy, lines)) == 1, "one physical change")
            file = Path(root, label + ".py")
            file.write_bytes("".join(copy).encode("ascii"))
            p = subprocess.run([sys.executable] + flags + [str(file)], capture_output=True, env=env)
            check(p.returncode == 17 and not p.stderr, "mutant must fail a mathematical check: " + label)
            check(b"CHECK FAILED:" in p.stdout and b"child flags" not in p.stdout, "not a flag or syntax kill")
    print("PASS: %d/%d physical one-line mathematical mutations rejected." % (len(CHANGES), len(CHANGES)))


if __name__ == "__main__":
    check(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    run()
    if len(sys.argv) == 2:
        mutate()
