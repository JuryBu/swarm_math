"""Exact finite witnesses for torus semistable replacement and schematic weights."""
import ast
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class WitnessError(Exception):
    pass


def check(name, ok):
    if not ok:
        raise WitnessError(name)


def active(w, v, t):
    heights = [b + a * t for a, b in zip(w, v)]
    level = min(heights)
    return level, tuple(i for i, h in enumerate(heights) if h == level)


def balanced(w):
    return bool(w) and min(w) <= 0 <= max(w)


def opt(w, v):
    if not balanced(w):
        return None
    ts = {F(0)}
    for i, j in combinations(range(len(w)), 2):
        if w[i] != w[j]:
            ts.add(F(v[j] - v[i], w[i] - w[j]))
    for t in sorted(ts, key=lambda x: (abs(x), x)):
        level, ids = active(w, v, t)
        if balanced([w[i] for i in ids]):
            return t, level, ids
    raise WitnessError("missing-optimum")


def dual(w, v):
    bounds = [F(b) for a, b in zip(w, v) if a == 0]
    for i, wi in enumerate(w):
        for j, wj in enumerate(w):
            if wi < 0 < wj:
                bounds.append(F(wj * v[i] - wi * v[j], wj - wi))
    return min(bounds) if bounds else None


def ramify(t, w, v):
    d = t.denominator
    n = t.numerator
    raw = [d * b + n * a for a, b in zip(w, v)]
    m = min(raw)
    return tuple(x - m for x in raw)


def invariants(p, n):
    return tuple(j for j in range(2 * n + 1) if p * (j - n) == 0)


def jet(p, exponent):
    e = exponent % p
    return tuple(comb(e, i) % p if i <= e else 0 for i in range(p))


def multiply(p, a, b):
    return tuple(sum(a[i] * b[h - i] for i in range(h + 1)) % p for h in range(p))


def weight_zero(terms):
    return tuple(value for weight, value in terms if weight == 0)


def plane(weights, values, n, d):
    raw = [d * v + n[0] * a + n[1] * b for (a, b), v in zip(weights, values)]
    return tuple(i for i, y in enumerate(raw) if y == min(raw))


def shear_jets(a, b, c):
    # Coefficients of s and s^2 in f(X,Y+sX)-f and f(X+sY,Y)-f over F_2.
    return ((b % 2, c % 2), (b % 2, a % 2))


def bezout_recon(m1, m2):
    # Reconstruct weight-0 invariant exponents and Bezout generator for p|d torus actions.
    a, b = abs(m1), abs(m2)
    x0, x1, y0, y1 = 1, 0, 0, 1
    while b:
        q = a // b
        a, b = b, a - q * b
        x0, x1 = x1, x0 - q * x1
        y0, y1 = y1, y0 - q * y1
    c1 = x0 if m1 >= 0 else -x0
    c2 = y0 if m2 >= 0 else -y0
    return a, c1, c2, m1 // a, m2 // a


def suite():
    check("active-slope", active((-2, 1, 0), (4, 1, 5), F(1)) == (2, (0, 1)))
    check("active-min", active((0, 0, 0), (3, 1, 1), F(0)) == (1, (1, 2)))
    check("active-ties", active((0,), (1,), F(0)) == (1, (0,)))
    check("weak-hull", balanced((0,)) and balanced((0, 1)) and not balanced((-3, -1)))
    check("excludes-positive", opt((1, 4), (14, -8)) is None)
    check("fractional-wall", opt((-2, 3), (5, 1)) == (F(4, 5), F(17, 5), (0, 1)))
    check("dual-zero", dual((-3, 0, 2), (0, -2, 4)) == -2)
    check("dual-secant", dual((-2, 3), (5, 1)) == F(17, 5))
    check("dual-direction", dual((2, 3), (0, 1)) is None)
    check("ramified-heights", ramify(F(4, 5), (-2, 3, 1), (5, 1, 7)) == (0, 0, 22))
    check("translation", ramify(F(-2, 3), (1, 0, -1), (-1, 0, -2)) == (0, 5, 1))
    check("invariant-monomial", invariants(3, 4) == (4,) and invariants(2, 0) == (0,))
    check("negative-character", jet(5, -1) == (1, 4, 1, 4, 1))
    check("nilpotent-coefficient", jet(5, 2) == (1, 2, 1, 0, 0))
    check("nilpotent-product", multiply(3, (1, 2, 1), (1, 1, 0)) == (1, 0, 0))
    check("invariant-lift", weight_zero(((-1, 7), (0, 3), (2, 5), (0, 4))) == (3, 4))
    w = ((-1, 0), (0, -1), (1, 1), (4, 0))
    check("two-axis", plane(w, (3, 2, 0, 6), (4, 1), 3) == (0, 1, 2))
    # Compare an upper-envelope dual certificate with the optimizing lower envelope.
    check("formal-upper", shear_jets(0, 1, 0)[0] == (1, 0))
    check("formal-lower", shear_jets(1, 1, 0)[1] == (1, 1))
    check("formal-orders", shear_jets(1, 0, 0)[0] == (0, 0))
    formal = [q for q in product((0, 1), repeat=3) if shear_jets(*q) == ((0, 0), (0, 0))]
    check("no-invariant-lift", formal == [(0, 0, 0)])
    check("rational-point-trap", all((x + y) % 2 == 0 for x, y in shear_jets(1, 1, 1)))
    # Referee char-2 forced ramification witness: w=(-2,2), v=(0,1) -> t=-1/4, c*=1/2, ramified (0,0).
    check("char2-forced-ramify", opt((-2, 2), (0, 1)) == (F(-1, 4), F(1, 2), (0, 1)))
    check("char2-ramify-zero", ramify(F(-1, 4), (-2, 2), (0, 1)) == (0, 0))
    # Characteristic-divisible weight field factorization (p|d): t.(x,y)=(t^p x, t^(2p) y) and (-2p, 3p).
    for p in (2, 3, 5, 7):
        d1, c1, c2, q1, q2 = bezout_recon(p, 2 * p)
        check("bezout-gcd", d1 == p and c1 * p + c2 * (2 * p) == d1)
        check("bezout-inv", q1 == 1 and q2 == 2 and d1 * q1 == p and d1 * q2 == 2 * p)
        d2, u1, u2, r1, r2 = bezout_recon(-2 * p, 3 * p)
        check("bezout-neg", d2 == p and u1 * (-2 * p) + u2 * (3 * p) == d2 and r1 == -2 and r2 == 3)
    trials = 0
    for w in product((-2, -1, 0, 1, 3), repeat=3):
        for v in product((-2, 0, 3), repeat=3):
            ans = opt(w, v)
            b = dual(w, v)
            check("duality-feasibility", (ans is None) == (b is None))
            if ans is not None:
                t, level, ids = ans
                heights = ramify(t, w, v)
                check("duality-value", level == b)
                check("duality-face", tuple(i for i, h in enumerate(heights) if h == 0) == ids)
            trials += 1
    products = 0
    for p in (2, 3, 5, 7):
        for i, j in product(range(-p, p + 1), repeat=2):
            check("group-law", multiply(p, jet(p, i), jet(p, j)) == jet(p, i + j))
            check("schematic-triviality", (jet(p, i) == (1,) + (0,) * (p - 1)) == (i % p == 0))
            products += 1
    return trials, products


# Mutation rules below target only the production section above "def suite".
MUTATIONS = (
    ("b + a * t", "b - a * t", "active-slope"),
    ("level = min(heights)", "level = max(heights)", "active-slope"),
    ("if h == level", "if h != level", "active-slope"),
    ("min(w) <= 0", "min(w) < 0", "weak-hull"),
    ("if not balanced(w):", "if balanced(w):", "missing-optimum"),
    ("v[j] - v[i]", "v[i] - v[j]", "missing-optimum"),
    ("if a == 0]", "if a > 0]", "dual-zero"),
    ("wj * v[i] - wi * v[j]", "wj * v[i] + wi * v[j]", "dual-zero"),
    ("if wi < 0 < wj:", "if wi < wj:", "dual-direction"),
    ("d = t.denominator", "d = t.numerator", "ramified-heights"),
    ("n = t.numerator", "n = t.denominator", "ramified-heights"),
    ("x - m for x in raw", "x + m for x in raw", "ramified-heights"),
    ("p * (j - n) == 0", "(j - n) % p == 0", "invariant-monomial"),
    ("e = exponent % p", "e = abs(exponent) % p", "negative-character"),
    ("comb(e, i) % p", "1 % p", "negative-character"),
    ("in range(h + 1)", "in range(h)", "nilpotent-product"),
    ("if weight == 0", "if weight != 0", "invariant-lift"),
    ("(b % 2, c % 2)", "(c % 2, b % 2)", "formal-upper"),
    ("(b % 2, a % 2)", "(b % 2, c % 2)", "formal-lower"),
    ("n[1] * b", "n[0] * b", "two-axis"),
    ("x0, x1 = x1, x0 - q * x1", "x0, x1 = x1, x0 + q * x1", "bezout-neg"),
    ("c1 = x0 if m1 >= 0 else -x0", "c1 = -x0 if m1 >= 0 else x0", "bezout-gcd"),
)


def mutate(source):
    prefix, cut, tail = source.partition("def suite():")
    check("source-boundary", bool(cut))
    flags = ["-B", "-S"]
    if sys.flags.optimize:
        flags.append("-O")
    with tempfile.TemporaryDirectory() as directory:
        for i, (old, new, expected) in enumerate(MUTATIONS):
            check("source-site", prefix.count(old) == 1)
            changed = prefix.replace(old, new, 1) + cut + tail
            path = Path(directory).joinpath("mutation_%02d.py" % i)
            path.write_bytes(changed.encode("ascii"))
            proc = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True, check=False)
            target = ("REJECT " + expected + "\n").encode("ascii")
            if (proc.returncode, proc.stdout, proc.stderr) != (1, b"", target):
                raise WitnessError("mutant-%02d: %r" % (i + 1, proc.stderr))
    return len(MUTATIONS)


def run():
    raw = Path(__file__).read_bytes()
    source = raw.decode("ascii")
    tree = ast.parse(source)
    check("source-shape", b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"))
    check("source-width", max(map(len, source.splitlines())) <= 115)
    check("source-operators", not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)))
    check("source-constants", not any(isinstance(n, ast.Constant) and isinstance(n.value, float)
                                      for n in ast.walk(tree)))
    check("arguments", sys.argv[1:] in ([], ["--mutate"]))
    n, m = suite()
    extras = ""
    if sys.argv[1:]:
        extras = "; physical mutants rejected=%d" % mutate(source)
    print("PASS: torus duality=%d; truncated-character products=%d%s" % (n, m, extras))


if __name__ == "__main__":
    try:
        run()
    except WitnessError as exc:
        print("REJECT " + str(exc), file=sys.stderr)
        sys.exit(1)
