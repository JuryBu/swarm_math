"""Independent exact verifier for Berczes et al. 2612.04719v1 Thm 2 enumeration-free 2-adic repair."""
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def z_mul(x, y):
    a, b = x
    c, d = y
    return (a * c + b * d, a * d + b * c + b * d)


def z_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def z_pow(base, exp):
    if exp < 0:
        inv = (-1, 1) if base == (0, 1) else (0, -1)
        return z_pow(inv, -exp)
    res = (1, 0)
    b = base
    e = exp
    while e:
        if e & 1:
            res = z_mul(res, b)
        b = z_mul(b, b)
        e >>= 1
    return res


def fib(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def verify_core():
    slopes = []
    for b in range(2, 13):
        for a in range(1, b):
            if math.gcd(a, b) == 1 and 2 * a >= b and 20 * a <= 17 * b:
                slopes.append((a, b))
    ck(len(slopes) == 17, "17 coprime coarse-cone slopes")
    outside = [s for s in slopes if s[1] > 7]
    want_out = [(5, 8), (5, 9), (7, 9), (7, 10), (6, 11), (7, 11), (8, 11), (9, 11), (7, 12)]
    ck(outside == want_out, "Exact 9 slopes outside b<=7")

    alpha = (0, 1)
    beta = (1, -1)
    c0_checks = 0
    for a, b in slopes:
        for t in range(1, 7):
            eta = -1 if (t % 2) else 1
            x = z_pow(alpha, t)
            lhs = (0, 0)
            for j in range(b):
                term = z_pow(x, 2 * j)
                sc = pow(eta, b - 1 - j) * 2
                lhs = z_add(lhs, (sc * term[0], sc * term[1]))
            for j in range(a):
                term = z_pow(x, b - a + 2 * j)
                sc = pow(eta, a - 1 - j)
                lhs = z_add(lhs, (sc * term[0], sc * term[1]))
            rhs_val = 2 * fib(b * t) + fib(a * t)
            rhs_x = z_pow(x, b - 1)
            ft = fib(t)
            ck((lhs[0] * ft, lhs[1] * ft) == (rhs_val * rhs_x[0], rhs_val * rhs_x[1]), "C=0 Laurent identity")
            c0_checks += 1
    ck(c0_checks == 102, "102 exact C=0 Z[alpha] checks")

    cneq_checks = 0
    for a, b in ((1, 2), (2, 3), (3, 5), (5, 8)):
        for m0, n0 in ((1, 2), (-1, 1), (2, 1)):
            for t in range(2, 8):
                m = m0 + a * t
                n = n0 + b * t
                if m < 1 or n < 1:
                    continue
                x = z_pow(alpha, t)
                u = z_pow(alpha, m0 - n0)
                v_s = -1 if ((a * t) % 2) else 1
                v = z_mul(z_pow(beta, m0), z_pow(alpha, -n0))
                v = (v_s * v[0], v_s * v[1])
                w_s = -1 if ((b * t) % 2) else 1
                w = z_mul(z_pow(beta, n0), z_pow(alpha, -n0))
                w = (w_s * w[0], w_s * w[1])
                t1 = z_pow(x, 2 * b)
                t2 = z_mul(u, z_pow(x, b + a))
                t3 = z_mul(v, z_pow(x, b - a))
                poly2 = (
                    2 * t1[0] + t2[0] - t3[0] - 2 * w[0],
                    2 * t1[1] + t2[1] - t3[1] - 2 * w[1],
                )
                rhs_s = 2 * fib(n) + fib(m)
                rhs_f = z_mul((-1, 2), z_mul(z_pow(x, b), z_pow(alpha, -n0)))
                ck(poly2 == (rhs_s * rhs_f[0], rhs_s * rhs_f[1]), "C!=0 Binet identity")
                cneq_checks += 1
    ck(cneq_checks == 72, "72 exact C!=0 shifted Binet checks")
    return len(slopes), c0_checks, cneq_checks


def mutations():
    return [
        ("20 * a <= 17 * b", "20 * a <= 16 * b"),
        ("pow(eta, b - 1 - j)", "pow(eta, b - j)"),
        ("2 * fib(b * t) + fib(a * t)", "2 * fib(b * t) - fib(a * t)"),
        ("z_pow(x, b + a)", "z_pow(x, b + a + 1)"),
        ("2 * t1[0] + t2[0] - t3[0] - 2 * w[0]", "2 * t1[0] + t2[0] + t3[0] - 2 * w[0]"),
        ("a * d + b * c + b * d", "a * d + b * c - b * d"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--probe" in sys.argv:
        try:
            verify_core()
        except Bad:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = verify_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    front, tail = src.split("def mutations():", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(os.path.join(tmp, "mut.py"))
        for old, new in mutations():
            ck(front.count(old) == 1, "Mutation site " + old)
            path.write_bytes((front.replace(old, new) + "def mutations():" + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if not __debug__ else []) + [str(path), "--probe"]
            r = subprocess.run(args, capture_output=True, timeout=60)
            ck((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""), "Mutant " + old)
            killed += 1
    print("Fibonacci-Heron 2-adic Siegel cert:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
