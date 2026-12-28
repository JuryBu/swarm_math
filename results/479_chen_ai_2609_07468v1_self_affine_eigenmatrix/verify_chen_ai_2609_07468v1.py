"""Exact checks for diagonal self-affine Fourier layers. No numerical Fourier samples."""
import ast
import itertools
from fractions import Fraction
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def need(condition, name):
    if not condition:
        raise Failure(name)


def rows(p):
    h = (p - 1) // 2
    return [(j, 0) for j in range(h + 1)] + [(j, 1) for j in range(h)]


def line(p):
    return (1, (p + 1) // 2)


def reduce_prime(coeff):
    # Monic Phi_p = 1 + X + ... + X^(p-1) after reducing X^p=1.
    return tuple(t - coeff[-1] for t in coeff[:-1])


def mask(p, d, uv):
    count = [0] * p
    for x, y in d:
        count[(x * uv[0] + y * uv[1]) % p] += 1
    return reduce_prime(count)


def laurent(length, k):
    return sum(1 for i in range(length) for j in range(length) if i - j == k)


def ordp(a, p):
    if not a:
        return None
    k = 0
    while a % p == 0:
        a //= p
        k += 1
    return k


def layer(p, q, a, x):
    # Q entries q_i, not l_i. The first coordinate determines the only candidate m.
    if not all(x):
        return 0
    vx = ordp(x[0], p) + 1
    base = ordp(q[0], p)
    if vx % base:
        return 0
    m = vx // base
    mods = [v ** m for v in q]
    if any((p * b) % u for b, u in zip(x, mods)):
        return 0
    digits = tuple(((p * b) // u) % p for b, u in zip(x, mods))
    for j in range(1, p):
        if digits == tuple((j * v) % p for v in a):
            return m
    return 0


def layer_direct(p, q, a, x, depth):
    found = []
    for m in range(1, depth + 1):
        for j in range(1, p):
            if all((p * b - u ** m * j * v) % (p * abs(u) ** m) == 0 for u, v, b in zip(q, a, x)):
                found.append(m)
    need(len(found) <= 1, "disjoint")
    return next(iter(found), 0)


def point(p, q, a, j, m, z):
    return tuple((u ** m // p) * (j * v + p * w) for u, v, w in zip(q, a, z))


def shear(x, c):
    return (x[0], x[1] + c * x[0])


def diff(x, y):
    return tuple(a - b for a, b in zip(x, y))


def canonical(p, q, a, depth, centered=True):
    digits = []
    for j in range(p):
        s = [(j * v) % p for v in a]
        if centered:
            s = [v - p if v > p // 2 else v for v in s]
        digits.append(tuple((u // p) * v for u, v in zip(q, s)))
    f = {tuple(0 for _ in q)}
    for k in range(depth):
        f = {tuple(v + u ** k * b for v, u, b in zip(x, q, d)) for x in f for d in digits}
    return f


def scalar_projection(q, p, digits):
    return (q // p) * sum(t * q ** k for k, t in enumerate(digits))


def packet_trace_lb(q, j, f):
    # Simplex: |d.eta| <= ||eta||_infty. N=1 algebraic test, conservatively bounded below.
    rho = min(map(abs, q))
    acc = Fraction(0)
    for pt in f:
        norm = max(Fraction(abs(x), abs(u) ** j) for x, u in zip(pt, q))
        first = max(0, 1 - 8 * norm * Fraction(1, rho))
        # Use the general n=2 error bound from the manuscript.
        err = 16 * norm * Fraction(1, rho * (rho - 1))
        acc += max(0, first ** 2 - 2 * err)
    return acc


def box_demo():
    p, a, q = 3, (1, 2), (90000, 30000)
    f = canonical(p, q, a, 2)
    bounds = [max(max(map(abs, x)) for x in canonical(p, q, a, m)) for m in (1, 2)]
    need(bounds == [30000, 2700030000], "packet radius")
    for i, b in enumerate(bounds, 1):
        cut = {x for x in f if max(map(abs, x)) <= b}
        need(len(cut) == p ** i, "packet cap")
        for h in (cut, {shear(x, 1) for x in cut}):
            for x, y in itertools.combinations(sorted(h), 2):
                need(1 <= layer(p, q, a, diff(x, y)) <= i, "packet edges")
            for j in range(1, i + 1):
                need(packet_trace_lb(q, j, h) > p ** j - Fraction(1, 2 ** i), "packet trace")


def check():
    for p in (3, 5, 7, 11, 13, 17, 19):
        need(ordp(-p, p) == 1 and ordp(p ** 2, p) == 2 and ordp(1, p) == 0, "valuation")
        a = line(p)
        h = p // 2
        d = rows(p)
        need(len(set(d)) == p and d[0] == (0, 0), "digits")
        need(a == (1, h + 1), "line")
        for k in range(-p, p + 1):
            need(laurent(h + 1, k) - laurent(h, k) == int(abs(k) <= h), "Laurent identity")
        zeros = {xy for xy in itertools.product(range(p), repeat=2) if not any(mask(p, d, xy))}
        need(zeros == {(j, (h + 1) * j % p) for j in range(1, p)}, "Phi_p torsion zeros")
        need(reduce_prime([0] * (p - 1) + [1]) == (-1,) * (p - 1), "ring sign")
        need(mask(p, d, (0, 0)) == (p,) + (0,) * (p - 2), "mass")
        for q in ((2 * p, p * p), (p * p, p), (-2 * p, p * p), (p, -2 * p)):
            for m, j, z in itertools.product(range(1, 5), range(1, p), ((0, 0), (-2, 1), (1, -2))):
                x = point(p, q, a, j, m, z)
                need(layer(p, q, a, x) == m == layer_direct(p, q, a, x, 5), "input level")
                for offset in ((1, 0), (0, 1), (0, p ** 2)):
                    y = tuple(v + b for v, b in zip(x, offset))
                    need(layer(p, q, a, y) == layer_direct(p, q, a, y, 6), "near miss")
                if abs(q[0]) == 2 * p and q[1] == p * p:
                    need(layer(p, q, a, shear(x, p)) == 0, "bad shear all levels")
                    if m >= 2:
                        need(ordp(shear(x, p)[1], p) == m, "shallower output")
                if q == (p * p, p):
                    for c in (-2, -1, 1, 2):
                        need(layer(p, q, a, shear(x, c)) == m, "automorphism")
        need(shear(a, 1)[1] % p != a[1], "necessity fails")
        for u, v in ((1, 3), (2, 1), (2, 2)):
            q = (p ** u, p ** v)
            for e, m in itertools.product(range(4), range(1, 6)):
                x = point(p, q, a, 1, m, (-1, 1))
                good = layer(p, q, a, shear(x, p ** e)) == m
                need(good == (e + (u - v) * m >= 1), "sharp threshold")
    p, a = 3, (1, 2)
    f = canonical(p, (6, 9), a, 3, False)
    need(len(f) == 27 and (2, 6) in f, "positive canonical")
    need(shear((2, 6), 3) == (2, 12), "displayed image")
    need(layer(3, (6, 9), a, (2, 12)) == 0, "displayed failure")
    for x, y in itertools.combinations(sorted(f), 2):
        dx = diff(x, y)
        need(0 < layer(p, (6, 9), a, dx) < 4, "finite basis")
        need(layer(p, (6, 9), a, shear(dx, 3)) == 0, "no common edge")
    g = canonical(p, (9, 3), a, 3)
    need(len(g) == 27 and (3, -1) in g, "centered canonical")
    for x, y in itertools.combinations(sorted(g), 2):
        dx = diff(x, y)
        need(layer(p, (9, 3), a, shear(dx, 1)) == layer(p, (9, 3), a, dx) > 0, "finite repair")
    for beta in (-9, -6, -3, 3, 6, 9):
        for ds in itertools.product((-1, 0, 1), repeat=5):
            t = scalar_projection(beta, p, ds)
            w = (beta - 1) * t + beta // p
            need(layer(p, (beta, beta), a, (w, -w)) > 0, "missing vector")
            need(t % (beta // p) == 0, "line lattice")
    need(layer(p, (6, 6), a, (0, 0)) == 0, "no zero difference")
    need(layer(p, (6, 6), a, (2, 0)) == 0, "no zero coordinate")
    need(layer(p, (6, 6), a, (1, 1)) == 0, "nondivisible integer")
    need(layer(p, (9, 3), a, (1, 1)) == 0, "incompatible valuation")
    # Singular: transformed input is contained in 2Z*(1,-1), orthogonal to the odd missing character.
    need(all(2 * t % 2 == 0 and (2 * t - 1) % 2 for t in range(-15, 16)), "parity coset")
    # Auxiliary varying lines for Q=(3,6); check both signs of the shear.
    for m in range(1, 9):
        modulus = 2 ** m
        orbit = {sign * pow(3, h, modulus) % modulus for sign in (-1, 1) for h in range(modulus)}
        need(orbit == set(range(1, modulus, 2)), "odd residue orbit")
        need(orbit | {(r + 1) % modulus for r in orbit} == set(range(modulus)), "two shifts")
        for u, v in itertools.product(range(-6, 7), repeat=2):
            if u % 3 and (v - 2 * 2 ** m * u) % 3 == 0:
                t = (6 ** m // 3 * u, 6 ** m // 3 * v)
                need(all(layer(p, (3, 6), a, shear(t, c)) == m for c in (-3, 0, 3)), "joint skeleton")
    box_demo()
    # Concrete two-scale packet: conditional trace on m=1 for Q=300 I, p=3.
    # Each of 3 terms has eta with infinity norm <= 1/3. With D the simplex:
    # |mu_hat(eta)-1| <= 8/(3*(300-1)). Thus 3*(1-error)^2 > 3-1/2.
    den = 3 * (300 - 1)
    need(6 * (den - 8) ** 2 > 5 * den ** 2, "strict cylinder packet")
    return "PASS primes=3,5,7,11,13,17,19 layer_depth=5 finite_bases=27,27"


# Each alternative changes the mathematical implementation above, on disk. No harness mutation.
MUT = [
    ("(p - 1) // 2", "(p - 3) // 2"),
    ("in range(h + 1)]", "in range(h)]"),
    ("(j, 1) for j", "(j, 2) for j"),
    ("return (1, (p + 1) // 2)", "return (1, (p - 1) // 2)"),
    ("t - coeff[-1]", "t + coeff[-1]"),
    ("in coeff[:-1]", "in coeff[1:]"),
    ("x * uv[0] + y", "x * uv[0] - y"),
    ("* uv[1]) % p", "* uv[0]) % p"),
    ("uv[1]) % p] += 1", "uv[1]) % p] += 2"),
    ("if i - j == k", "if i + j == k"),
    ("range(length) if i", "range(length - 1) if i"),
    ("while a % p == 0:", "while a % (p * p) == 0:"),
    ("a //= p", "a //= (p * p)"),
    ("k += 1", "k += 2"),
    ("return k\n", "return k + 1\n"),
    ("if not all(x):", "if all(x):"),
    ("vx = ordp(x[0], p) + 1", "vx = ordp(x[0], p)"),
    ("base = ordp(q[0], p)", "base = ordp(q[1], p)"),
    ("if vx % base:", "if not vx % base:"),
    ("m = vx // base", "m = vx // base + 1"),
    ("v ** m for v in q", "abs(v) ** m for v in q"),
    ("if any((p * b) % u", "if any(b % u"),
    ("((p * b) // u) % p", "((p * b) // abs(u)) % p"),
    ("if digits == tuple", "if digits != tuple"),
    ("return m\n", "return m + 1\n"),
    ("for j in range(1, p):\n        if digits", "for j in range(1, p - 1):\n        if digits"),
    ("range(1, depth + 1):", "range(2, depth + 1):"),
    ("p * b - u ** m * j", "p * b + abs(u) ** m * j"),
    ("(p * abs(u) ** m)", "(p * abs(u) ** (m + 1))"),
    ("found.append(m)", "found.append(m + 1)"),
    ("(u ** m // p)", "(u ** m // p + 1)"),
    ("(j * v + p * w)", "(j * v + w)"),
    ("x[1] + c * x[0]", "x[1] - c * x[0]"),
    ("a - b for a, b", "a + b for a, b"),
    ("s = [(j * v) % p", "s = [(j + v) % p"),
    ("v - p if v > p // 2", "v + p if v > p // 2"),
    ("(u // p) * v for", "(u // p) + v for"),
    ("v + u ** k * b", "v + u ** (k + 1) * b"),
    ("return (q // p) * sum", "return (q // p + 1) * sum"),
]


def mutations():
    path = Path(__file__)
    src = path.read_text(encoding="ascii")
    logic, harness = src.split("# Each alternative", 1)
    killed = []
    with tempfile.TemporaryDirectory() as tmp:
        child = Path(tmp).joinpath("changed.py")
        for i, (old, new) in enumerate(MUT, 1):
            need(logic.count(old) == 1, "anchor %d" % i)
            alternate = logic.replace(old, new) + "# Each alternative" + harness
            ast.parse(alternate)
            child.write_bytes(alternate.encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            ret = subprocess.run([sys.executable] + flags + [str(child)], capture_output=True, timeout=30)
            need(ret.returncode != 0 and ret.stdout.startswith(b"FAIL "), "mutant survived %d" % i)
            need(not ret.stderr, "mutant runtime error %d" % i)
            killed.append("%02d:%s" % (i, ret.stdout.decode("ascii").strip()[5:]))
    return "MUTATIONS %d/%d\n%s" % (len(killed), len(MUT), "\n".join(killed))


def main():
    try:
        if sys.argv[1:] == ["--mutations"]:
            print(mutations())
        elif not sys.argv[1:]:
            print(check())
        else:
            raise Failure("arguments")
    except Failure as exc:
        print("FAIL " + str(exc))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
