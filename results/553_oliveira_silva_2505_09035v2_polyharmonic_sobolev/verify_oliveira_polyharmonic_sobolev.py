"""Exact algebraic checks. No finite test proves the endpoint regularity argument."""
from fractions import Fraction as Q
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def chk(ok, label):
    if not ok:
        raise Mismatch(label)


def num(a, b):
    return Q(a) * Q(1, b)


def clean(p):
    return {i: v for i, v in p.items() if v}


def add(p, q, c=1, shift=0):
    r = dict(p)
    for i, v in q.items():
        r[i + shift] = r.get(i + shift, 0) + c * v
    return clean(r)


def term(p, c, s=0):
    return add({}, p, c, s)


def deriv(p):
    return {i - 1: i * v for i, v in p.items() if i}


def linear(p, ell):
    return add(term(p, ell), p, 1, 1)  # M01


def numerator_prime(p, c, ell):
    return add(linear(deriv(p), ell), p, -c)  # M02


def bubble_step(p, c, d, ell):
    q = numerator_prime(p, c, ell)
    h = numerator_prime(q, c + 1, ell)  # M03
    return add(term(h, -4, 1), linear(q, ell), -2 * d)  # M04


def physical(d, m):
    return prod(d + 2 * j for j in range(-m, m))  # M05


def spectral(a, m, k):
    return prod(a + k + j for j in range(2 * m))  # M06


def ef_indicial(z, a, d, m):
    w = z - a  # M07
    h = 1
    for j in range(m):
        h *= -w * (w + d - 2)  # M08
        w -= 2  # M09
    return h


def ef_cylinder(z, a, m):
    return prod((a + 2 * j) ** 2 - z ** 2 for j in range(m))  # M10


def ultra(k, lam):
    prev, curr = {}, {0: Q(1)}
    for j in range(k):
        b = num(2 * (j + lam), j + 1)  # M11
        c = num(j + 2 * lam - 1, j + 1)  # M12
        prev, curr = curr, add(term(curr, b, 1), prev, -c)  # M13
    return curr


def angular(p, d):
    h = deriv(deriv(p))
    return add(add(term(h, -1), h, 1, 2), deriv(p), d, 1)  # M14


def cylinder_factor(p, b):
    result = add(term(p, b * (b + 1)), deriv(p), 2 * (b + 1), 1)  # M15
    h = deriv(deriv(p))
    return add(add(result, h, -1), h, 1, 2)  # M16


def beta_next(d):
    x = num(d, 2)
    return num(x * x, d * (d + 1))  # M17


def mass_ratio(d):
    moment2 = num(1, d + 1)  # M18
    return num(1 - moment2, 4)  # M19


def one(d, m):
    a = num(d, 2) - m  # M20
    p = num(d + 2 * m, d - 2 * m)  # M21
    ellams = [spectral(a, m, k) for k in range(8)]
    phys = physical(d, m)
    for z in (Q(-7, 5), Q(2, 7), Q(9, 4), Q(11, 3)):
        chk(ef_indicial(z, a, d, m) == ef_cylinder(z, a, m), "roots")
    for eps in (1, 2, 3):
        ell = eps ** 2  # M22
        h, c = {0: Q(1)}, a
        for j in range(m):
            h = bubble_step(h, c, d, ell)
            c += 2  # M23
        chk(c == a * p, "exponent")
        chk(h == {0: phys * eps ** (2 * m)}, "bubble")  # M24
    lam = num(d - 1, 2)  # M25
    for k, eig in enumerate(ellams):
        h = ultra(k, lam)
        chk(angular(h, d) == term(h, k * (k + d - 1)), "gegenbauer")  # M26
        q = dict(h)
        for j in range(m):
            q = cylinder_factor(q, a + 2 * j)  # M27
        chk(q == term(h, eig), "spectrum")
        chk(h.get(k, 0) > 0, "degree")
    chk(ellams[1] == p * ellams[0], "dilation")  # M28
    gap = ellams[2] - p * ellams[0]  # M29
    chk(gap == num(2 * m * ellams[1], a + 1) and gap > 0, "gap")  # M30
    chk(all(v > u for u, v in zip(ellams, ellams[1:])), "ordering")
    chk(phys == 2 ** (2 * m) * ellams[0], "normalization")  # M31
    chk(beta_next(d) == mass_ratio(d), "beta")
    chk(num(physical(d, m + 1), phys) == (d - 2 * m - 2) * (d + 2 * m), "order")  # M32
    chk(num(physical(d + 2, m), phys) == p, "shift")  # M33
    chk(num(1, p - 1) == num(a, 2 * m), "amplitude")  # M34
    chk(1 - num(2, p + 1) == num(2 * m, d), "masspower")  # M35


def checks():
    for m in (3, 4, 5, 6):
        for extra in (Q(1, 3), Q(1), Q(7, 2), Q(13, 4)):
            one(2 * m + extra, m)


# Replace one mathematical expression on the tagged source line, never a test harness condition.
VARIANTS = (
    ("ell), p, 1", "ell), p, 2"),
    ("-c)", "c)"),
    ("c + 1", "c + 2"),
    ("-4, 1", "-3, 1"),
    ("d + 2 * j", "d + j"),
    ("a + k + j", "a + k + 2 * j"),
    ("z - a", "z + a"),
    ("w + d - 2", "w + d - 1"),
    ("w -= 2", "w -= 1"),
    ("- z ** 2", "+ z ** 2"),
    ("j + lam", "j + lam + 1"),
    ("2 * lam - 1", "2 * lam + 1"),
    ("prev, -c", "prev, c"),
    ("deriv(p), d, 1", "deriv(p), d + 1, 1"),
    ("2 * (b + 1)", "2 * b"),
    ("result, h, -1", "result, h, 1"),
    ("x * x", "x * (x + 1)"),
    ("1, d + 1", "1, d + 2"),
    ("1 - moment2, 4", "1 - moment2, 2"),
    ("num(d, 2) - m", "num(d, 2) + m"),
    ("d + 2 * m", "d + m"),
    ("eps ** 2", "eps ** 3"),
    ("c += 2", "c += 1"),
    ("eps ** (2 * m)", "eps ** m"),
    ("d - 1", "d + 1"),
    ("k + d - 1", "k + d + 1"),
    ("a + 2 * j", "a + j"),
    ("p * ellams[0]", "(p + 1) * ellams[0]"),
    ("ellams[2] - p", "ellams[2] + p"),
    ("a + 1)", "a + 2)"),
    ("2 ** (2 * m)", "2 ** m"),
    ("2 * m - 2", "2 * m - 1"),
    ("physical(d + 2, m)", "physical(d + 1, m)"),
    ("num(a, 2 * m)", "num(a, m)"),
    ("num(2 * m, d)", "num(m, d)"),
)


def mode():
    return (int(sys.flags.dont_write_bytecode), int(sys.flags.no_site), sys.flags.optimize)


def child_run():
    if tuple(map(int, sys.argv[2:])) != mode():
        raise RuntimeError("child flags differ")
    try:
        checks()
    except Mismatch as err:
        print("reject:" + str(err))
        return 7
    print("clean")
    return 0


def mutations():
    original = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    flags = (["-B"] if mode()[0] else []) + (["-S"] if mode()[1] else []) + ["-O"] * mode()[2]
    families = set(("roots exponent bubble gegenbauer spectrum degree dilation gap ordering "
                    "normalization beta order shift amplitude masspower").split())
    with TemporaryDirectory() as td:
        dst = Path(td).joinpath("physical.py")
        for n, pair in enumerate(VARIANTS, 1):
            lines = original[:]
            tag = "# M%02d" % n
            pos, = [i for i, v in enumerate(lines) if v.rstrip().endswith(tag)]
            old, new = pair
            if lines[pos].count(old) != 1 or old == new:
                raise RuntimeError("invalid physical edit " + tag)
            lines[pos] = lines[pos].replace(old, new)
            dst.write_bytes("".join(lines).encode("ascii"))
            cp = subprocess.run([sys.executable] + flags + [str(dst), "child"] + list(map(str, mode())),
                                capture_output=True, timeout=60, check=False)
            allowed = {("reject:" + f + "\n").encode("ascii") for f in families}
            if cp.returncode != 7 or cp.stdout not in allowed or cp.stderr:
                raise RuntimeError("undetected or nonmathematical edit " + tag + ": " + repr(cp.stdout))
    return len(VARIANTS)


if __name__ == "__main__":
    if sys.argv[1:2] == ["child"]:
        sys.exit(child_run())
    checks()
    print("Exact checks: 16 dimension/order pairs; 48 scaled bubbles; 128 angular modes; 64 indicial tests.")
    print("Beta ratios, amplitude, dilation, second gap and sharp-constant factors: OK.")
    print("Physical single-line mathematical mutants rejected:", mutations())
