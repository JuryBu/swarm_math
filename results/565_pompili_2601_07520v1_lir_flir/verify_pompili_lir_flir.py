"""Exact chart-coordinate checks for the parabolic Laurent atlas."""
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def check(condition, name):
    if not condition:
        raise ArithmeticError(name)


# A triple (h,a,b) denotes c^h*x^a*y^b, or c^h*u^a*v^b in a chart.
def u(i):
    return (i * i, -2 * i, 1)


def v(i):
    return (i * i - i, 1 - 2 * i, 1)


def weight(m, i):
    h, a, b = m
    return h + i * a + i * i * b


def det(m, n):
    return m[1] * n[2] - m[2] * n[1]


def to_chart(m, i):
    h, a, b = m
    q = a + 2 * i * b
    p = b - q
    return (weight(m, i), p, q)


def from_chart(m, i):
    e, p, q = m
    h = e + i * i * p + (i * i - i) * q
    a = -2 * i * p + (1 - 2 * i) * q
    b = p + q
    return (h, a, b)


def square_order(i, j):
    return (j - i) ** 2


def edge_order(i, j):
    return (j - i) * (j - i + 1)


def witness(i):
    h, a, b = u(i)
    return (h - 1, a, b)


def belongs(m, i):
    return to_chart(m, i)[0] >= 0


def centered(m, i):
    return to_chart(m, i)[0] > 0


def mul_poly(f, g):
    res = {}
    for (h, a, b), c in f.items():
        for (t, x, y), d in g.items():
            exp = (h + t, a + x, b + y)
            res[exp] = res.get(exp, 0) + c * d
    return {m: z for m, z in res.items() if z != 0}


def order_poly(f, i):
    return min(weight(m, i) for m, c in f.items() if c)


def pull_poly(f, i):
    return {to_chart(m, i): c for m, c in f.items()}


def closed_poly(f, i):
    # Residue in k[u^+-1,v^+-1] at t=0, for an integral Laurent polynomial.
    pts = pull_poly(f, i)
    check(all(e >= 0 for e, p, q in pts), "not chart-integral")
    return {(p, q): c for (e, p, q), c in pts.items() if e == 0 and c}


def coeff_order(z, prime):
    check(z != 0, "zero coefficient")
    n = 0
    while z % prime == 0:
        z = z // prime
        n += 1
    return n


def mixed_order(f, i, prime):
    return min(coeff_order(z, prime) + a * i + b * i * i for (a, b), z in f.items() if z)


def axpy(m, n, p, q):
    return tuple(p * a + q * b for a, b in zip(m, n))


def shifted(poly):
    # Translate a polynomial from t to s=t+1, using Horner and s-1.
    out = {}
    for a in reversed(poly):
        res = {j + 1: z for j, z in out.items()}
        for j, z in out.items():
            res[j] = res.get(j, 0) - z
        res[0] = res.get(0, 0) + a
        out = {j: z for j, z in res.items() if z}
    return out


def exercise():
    count = 0
    x, y, c = (0, 1, 0), (0, 0, 1), (1, 0, 0)
    for i in range(50):
        check(det(u(i), v(i)) == -1, "basis determinant")
        check(to_chart(u(i), i) == (0, 1, 0), "u unit")
        check(to_chart(v(i), i) == (0, 0, 1), "v unit")
        check(to_chart(c, i) == c and centered(c, i), "base prime")
        check(belongs(x, i) and belongs(y, i), "ambient polynomial subring")
        for j in range(50):
            s, e = weight(u(i), j), weight(v(i), j)
            check(s == square_order(i, j) and e == edge_order(i, j), "parabola transition")
            check(s >= 0 and e >= 0, "all coordinates regular")
            check(centered(u(i), j) == (i != j), "separated primes")
            check((e == 0) == (j == i or j + 1 == i), "edge zero locus")
            check(belongs(witness(i), j) == (i != j), "single omitted chart")
            check(from_chart(to_chart(witness(i), j), j) == witness(i), "witness inverse")
            count += 1
    for i in (0, 1, 4, 11):
        for m in itertools.product(range(-3, 4), repeat=3):
            check(to_chart(from_chart(m, i), i) == m, "chart inverse")
            check(from_chart(to_chart(m, i), i) == m, "ambient inverse")
            e, p, q = m
            z = axpy(u(i), v(i), p, q)
            check(from_chart(m, i) == (e + z[0], z[1], z[2]), "independent exponent map")
        f = {u(i): 2, v(i): -3, c: 5}
        g = {u(i): 1, v(i): 2, c: -1}
        h = mul_poly(f, g)
        check(order_poly(h, i) == order_poly(f, i) + order_poly(g, i), "Gauss equality")
        check(pull_poly(h, i) == mul_poly(pull_poly(f, i), pull_poly(g, i)), "transport product")
        r = closed_poly(h, i)
        check(r == {(2, 0): 2, (1, 1): 1, (0, 2): -6}, "residue product")
    check(mul_poly({x: 1, y: 1}, {x: 1, y: -1}) == {(0, 2, 0): 1, (0, 0, 2): -1}, "cancel")
    check(order_poly({x: 2, y: 3, c: -1}, 5) == 1, "minimum exponent")
    for prime in (2, 3, 5):
        for i in range(8):
            f = {(1, 0): prime ** 3, (0, 1): prime, (-1, 2): prime ** 2}
            check(mixed_order(f, i, prime) == min(3 + i, 1 + i ** 2, 2 - i + 2 * i ** 2), "mixed")
    # The adjacent minima test isolates a negative exponent from any single chart.
    for i in range(1, 20):
        w = witness(i)
        check([weight(w, j) for j in (i - 1, i, i + 1)] == [0, -1, 0], "sharp omission")
    check(shifted([2, 3, 5]) == {2: 5, 1: -7, 0: 4}, "field-chart translation")
    check(shifted([0, 1]) == {1: 1, 0: -1}, "coprime boundary")
    print("OK: 2500 ordered charts, two-sided lattice inversion, height-one and omission witnesses.")
    print("OK: sparse product/residue, integer coefficients at 3 primes, coefficient-chart translation.")
    check(count == 2500, "pair count")


# Each pair below changes an actual coefficient, exponent, support test or valuation operation.
CHANGES = (
    ("i * i, -2 * i, 1", "i * i + 1, -2 * i, 1"),
    ("i * i, -2 * i, 1", "i * i, 2 * i, 1"),
    ("i * i, -2 * i, 1", "i * i, -2 * i, -1"),
    ("i * i - i, 1 - 2 * i, 1", "i * i + i, 1 - 2 * i, 1"),
    ("i * i - i, 1 - 2 * i, 1", "i * i - i, -1 - 2 * i, 1"),
    ("i * i - i, 1 - 2 * i, 1", "i * i - i, 1 - 2 * i, 0"),
    ("h + i * a + i * i * b", "h - i * a + i * i * b"),
    ("h + i * a + i * i * b", "h + i * a + i * b"),
    ("m[2] * n[1]", "m[1] * n[2]"),
    ("q = a + 2 * i * b", "q = a - 2 * i * b"),
    ("p = b - q", "p = q - b"),
    ("(weight(m, i), p, q)", "(weight(m, i), q, p)"),
    ("h = e + i * i * p", "h = e - i * i * p"),
    ("a = -2 * i * p", "a = 2 * i * p"),
    ("b = p + q", "b = p - q"),
    ("(j - i) ** 2", "(j + i) ** 2"),
    ("(j - i) * (j - i + 1)", "(j - i) * (j - i - 1)"),
    ("(h - 1, a, b)", "(h - 2, a, b)"),
    ("to_chart(m, i)[0] >= 0", "to_chart(m, i)[0] > 0"),
    ("to_chart(m, i)[0] > 0", "to_chart(m, i)[0] >= 0"),
    ("(h + t, a + x, b + y)", "(h + t, a - x, b + y)"),
    ("res.get(exp, 0) + c * d", "res.get(exp, 0) - c * d"),
    ("if z != 0", "if z == 0"),
    ("return min(weight(m, i)", "return max(weight(m, i)"),
    ("e == 0 and c", "e > 0 and c"),
    ("z = z // prime", "z = (z // prime) | 1"),
    ("n += 1", "n += 2"),
    ("coeff_order(z, prime) + a * i", "coeff_order(z, prime) - a * i"),
    ("p * a + q * b", "p * a - q * b"),
    ("res.get(j, 0) - z", "res.get(j, 0) + z"),
    ("res.get(0, 0) + a", "res.get(0, 0) - a"),
)


def mutate():
    source = Path(__file__).read_bytes().decode("ascii")
    body, sep, tail = source.partition("\nCHANGES = (")
    check(bool(sep), "source delimiter")
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    modes = (int(sys.flags.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
    env = dict(os.environ, MODE=",".join(str(v) for v in modes))
    with tempfile.TemporaryDirectory() as tmp:
        for n, (old, new) in enumerate(CHANGES, 1):
            lines = body.splitlines(True)
            idx = [j for j, line in enumerate(lines) if old in line]
            check(len(idx) == 1, "ambiguous target " + str(n))
            j = idx[0]
            lines[j] = lines[j].replace(old, new, 1)
            path = Path(tmp, "mutant_%02d.py" % n)
            path.write_bytes(("".join(lines) + sep + tail).encode("ascii"))

            run = subprocess.run([sys.executable] + flags + [str(path), "--child"], env=env,
                                 stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=15)
            check(run.returncode == 7 and run.stdout.startswith(b"MATH-FAIL:") and not run.stderr,
                  "surviving or invalid mutant %d: %r %r" % (n, run.stdout, run.stderr))
    print("OK: %d distinct single-line mathematical mutants killed in fresh child processes." % len(CHANGES))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--child"]:
        modes = (int(sys.flags.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
        if os.environ.get("MODE") != ",".join(str(v) for v in modes):
            raise RuntimeError("mismatched child flags")
        try:
            exercise()
        except (ArithmeticError, ValueError) as exc:
            print("MATH-FAIL:", exc)
            return 7
        return 0
    check(sys.argv[1:] in ([], ["--mutate"]), "usage: [--mutate]")
    exercise()
    if sys.argv[1:]:
        mutate()
    return 0


if __name__ == "__main__":
    sys.exit(main())
