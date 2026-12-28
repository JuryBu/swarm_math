"""Exact finite certificates for a single-block penalty and its diffuse limit."""
import argparse
import ast
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def one(z):
    return abs(z[0]) + abs(z[1])


def raw(z):
    return max(abs(z[0]), abs(z[1]))


def bill(z):
    return one(z) - raw(z)


def split(y):
    return (y[:2], y[2:])


def norm(y):
    a, b = split(y)
    base = raw(a) + raw(b)
    extra = max(bill(a), bill(b))
    return base + extra


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def polar():
    cube = list(itertools.product((-1, 1), repeat=2))
    axes = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    pq = [c + q for c in cube for q in axes]
    qp = [q + c for c in cube for q in axes]
    return sorted(set(pq + qp))


def oracle():
    vs = polar()
    check(len(vs) == 32, "polar size")
    points = tuple(itertools.product(range(-2, 3), repeat=4))
    for v in vs:
        witness = tuple(t * 2 if i // 2 == (0 if sum(map(abs, v[:2])) == 2 else 1) else t
                        for i, t in enumerate(v))
        exact = [g for g in vs if dot(g, witness) == norm(witness)]
        check(exact == [v], "exposed polar vertex")
    for y in points:
        a, b = split(y)
        support = max(dot(v, y) for v in vs)
        check(support == norm(y), "dual linear program")
        for j in range(4):
            face = [v for v in vs if v[j] == 1]
            optimum = max(abs(dot(v, y)) for v in face)
            home, far = (a, b) if j < 2 else (b, a)
            check(optimum >= one(home) + raw(far), "column face")
        check(one(a) + one(b) <= 2 * norm(y), "input coefficients")
        check(norm(y) <= 2 * (raw(a) + raw(b)), "output comparison")
    return len(points) * 4


def four(a, b):
    return a ** 4 + b ** 4


def mass(a, b):
    return a ** 3 + b ** 3


def cap_poly(j):
    first = sum(math.comb(3, k) * math.comb(4 * k, j) for k in range(4))
    second = sum(math.comb(4, k) * math.comb(3 * k, j) for k in range(5))
    return 2 * first - second


def weight(t):
    return t * (1 - t) ** 3


def square(t):
    return (4 * t - 1) ** 2


def residue(t):
    return 16 * (1 - t) ** 2 + 8 * (1 - t) + 3


def gap(t):
    return 27 - 256 * weight(t)


def rotate(a, b):
    return -b, a


def euclid(a, b):
    return a * a + b * b


def cut(v, n):
    return (F(v[0], n), F(v[1], n))


def full(x):
    return sum(map(raw, x)) + max(map(bill, x), default=0)


def algebra():
    coeff = [cap_poly(j) for j in range(13)]
    check(coeff == [0, 0, 24, 120, 327, 588, 750, 696, 465, 216, 66, 12, 1], "Holder coefficients")
    for a, b in itertools.product(range(1, 9), repeat=2):
        p, q = max(a, b), min(a, b)
        cert = sum(c * (p - q) ** j * q ** (12 - j) for j, c in enumerate(coeff))
        check(cert == 2 * four(a, b) ** 3 - mass(a, b) ** 4, "homogenized distortion")
    for i in range(33):
        t = F(i, 32)
        check(gap(t) == square(t) * residue(t) and residue(t) >= 3, "quartic maximum")
    check(weight(F(1, 4)) == F(27, 256) < F(1, 4), "strict complex gap")
    for a, b in itertools.product(range(-5, 6), repeat=2):
        c, d = rotate(a, b)
        check(a * c + b * d == 0 and euclid(c, d) == euclid(a, b), "skew state")
        check(2 * euclid(a, b) - one((a, b)) ** 2 == (abs(a) - abs(b)) ** 2, "real distortion")
    for m in (1, 2, 5, 17, 64):
        for v in ((3, 2), (-5, 4), (1, 0)):
            w = cut(v, m)
            ds = [w] * m
            check(sum(map(raw, ds)) == raw(v) and m * bill(w) == bill(v), "diffuse mass")
            check(full(ds) == raw(v) + F(bill(v), m), "vanishing penalty")
            lead = [(7, 2), (-2, 5)]
            check(full(lead + ds) == full(lead) + raw(v) + max(0, bill(w) - 2), "finite splitting")
    for j in range(2, 20):
        s = F(1, 4 * j)
        lower, upper = 1 - 2 * s, 1 + 2 * s
        check(lower > 0 and (1 + 2) * s < 1 and upper > lower, "range distance")
        check(F(upper, lower) == F(2 * j + 1, 2 * j - 1), "isomorphism distortion")


def phase_product(z, w):
    return (z[0] * w[0] - z[1] * w[1], z[0] * w[1] + z[1] * w[0])


def scale(c, z):
    return (c * z[0], c * z[1])


def exact_fibers():
    phases = [(F(3, 5), F(4, 5)), (F(-4, 5), F(3, 5)), (F(0), F(-1))]
    for a, b, u, w in itertools.product(range(1, 5), range(1, 5), phases, phases):
        # x=(a^3 u,b^3 w); the unnormalized dual vector is (a conj(u),b conj(w)).
        x1, x2 = scale(a ** 3, u), scale(b ** 3, w)
        g1, g2 = scale(a, (u[0], -u[1])), scale(b, (w[0], -w[1]))
        k = four(a, b)
        f1, f2 = phase_product(g1, x1), phase_product(g2, x2)
        check((f1[0] + f2[0], f1[1] + f2[1]) == (k, 0), "complex norming ray")
        ev = phase_product(g1, x2)
        val4 = (ev[0] ** 2 + ev[1] ** 2) ** 2
        check(F(val4, k ** 4) == weight(F(a ** 4, k)), "complex nilpotent state")
        # Independently check raw l2 dual support and the special l1-block phases.
        r1, r2 = scale(a, u), scale(b, w)
        s1, s2 = phase_product(g1, r1), phase_product(g2, r2)
        check((s1[0] + s2[0], s1[1] + s2[1]) == (euclid(a, b), 0), "Euclidean supporting ray")
        z = phase_product(u, (w[0], -w[1]))
        t = phase_product(z, x2)
        check((x1[0] + t[0], x1[1] + t[1]) == scale(mass(a, b), u), "anchored cube phase")


def mutation_specs():
    return [
        ("abs(z[0]) + abs(z[1])", "abs(z[0]) + 2 * abs(z[1])"),
        ("max(abs(z[0]), abs(z[1]))", "min(abs(z[0]), abs(z[1]))"),
        ("one(z) - raw(z)", "one(z) + raw(z)"),
        ("(y[:2], y[2:])", "(y[1:3], y[2:])"),
        ("raw(a) + raw(b)", "raw(a) - raw(b)", "base = "),
        ("max(bill(a), bill(b))", "min(bill(a), bill(b))"),
        ("return base + extra", "return base - extra"),
        ("sum(a * b for a, b in zip(x, y))", "sum(a + b for a, b in zip(x, y))"),
        ("((-1, 1), repeat=2)", "((0, 1), repeat=2)"),
        ("(0, -1)]", "(0, 1)]"),
        ("[c + q for c in cube for q in axes]", "[q + c for c in cube for q in axes]"),
        ("[q + c for c in cube for q in axes]", "[c + q for c in cube for q in axes]"),
        ("set(pq + qp)", "set(qp + qp)"),
        ("v[j] == 1", "v[j] == 0"),
        ("(a, b) if j < 2 else (b, a)", "(a, b) if j < 1 else (b, a)"),
        ("return a ** 4 + b ** 4", "return a ** 4 + b ** 3"),
        ("return a ** 3 + b ** 3", "return a ** 3 - b ** 3"),
        ("math.comb(3, k) * math.comb(4 * k, j)", "math.comb(3, k) * math.comb(3 * k, j)"),
        ("math.comb(4, k) * math.comb(3 * k, j)", "math.comb(4, k) * math.comb(4 * k, j)"),
        ("return 2 * first - second", "return 2 * first + second"),
        ("return t * (1 - t) ** 3", "return t * (1 - t) ** 2"),
        ("return (4 * t - 1) ** 2", "return (3 * t - 1) ** 2"),
        ("return 16 * (1 - t) ** 2", "return 15 * (1 - t) ** 2"),
        ("+ 8 * (1 - t) + 3", "+ 7 * (1 - t) + 3"),
        ("return 27 - 256 * weight(t)", "return 27 - 255 * weight(t)"),
        ("return -b, a", "return b, a"),
        ("return a * a + b * b", "return a * a + 2 * b * b"),
        ("F(v[0], n), F(v[1], n)", "F(v[0], n), F(v[1], n + 1)"),
        ("sum(map(raw, x)) + max", "sum(map(raw, x)) - max"),
        ("ds = [w] * m", "ds = [w] * (m + 1)"),
        ("z[0] * w[0] - z[1] * w[1]", "z[0] * w[0] + z[1] * w[1]"),
        ("c * z[1])", "c + z[1])"),
        ("scale(b, (w[0], -w[1]))", "scale(b, (w[0], w[1]))"),
        ("ev = phase_product(g1, x2)", "ev = phase_product(g2, x2)"),
        ("1 - 2 * s, 1 + 2 * s", "1 - s, 1 + 2 * s"),
    ]


def mutations():
    original = Path(__file__).read_bytes()
    s = original.decode("ascii")
    head, tail = s.split("def mutation_specs():", 1)
    specs = mutation_specs()
    with tempfile.TemporaryDirectory() as folder:
        for idx, item in enumerate(specs):
            old, new = item[:2]
            if len(item) == 3:
                old, new = item[2] + old, item[2] + new
            check(head.count(old) == 1, "nonunique site " + str(idx + 1))
            variant = head.replace(old, new) + "def mutation_specs():" + tail
            check(sum(a != b for a, b in zip(s.splitlines(), variant.splitlines())) == 1, "one line")
            file = Path(folder, "variant_" + str(idx) + ".py")
            file.write_bytes(variant.encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            r = subprocess.run([sys.executable] + flags + [str(file)], capture_output=True)
            check(r.returncode != 0 and b"ValueError:" in r.stderr, "undetected mutation " + str(idx + 1))
    print("Physical single-line certificate mutations rejected:", len(specs))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutations", action="store_true")
    opts = parser.parse_args()
    rawfile = Path(__file__).read_bytes()
    src = rawfile.decode("ascii")
    check(b"\r" not in rawfile and all(len(s) <= 115 for s in src.splitlines()), "source format")
    banned = (ast.Assert, ast.Div)
    check(not any(isinstance(n, banned) for n in ast.walk(ast.parse(src))), "integer operations")
    print("Exact dual-face tests:", oracle(), "(32 exposed vertices)")
    algebra()
    exact_fibers()
    print("Exact fourth powers: complex upper 27/256 < lower 64/256.")
    print("Real rotation, homogeneous coefficient identity, diffuse splitting and gap bounds passed.")
    if opts.mutations:
        mutations()


if __name__ == "__main__":
    main()
