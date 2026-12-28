from fractions import Fraction as F
from itertools import permutations
from math import comb, prod
from pathlib import Path
import ast
import hashlib
import os
import subprocess
import sys
import tempfile


class Rejected(Exception):
    pass


def ck(ok, name):
    if not ok:
        raise Rejected(name)


def add(p, h):
    size = max(len(p), len(h))
    return [(p[j] if j < len(p) else 0) + (h[j] if j < len(h) else 0) for j in range(size)]


def mul(p, h):
    out = [F(0)] * (len(p) + len(h) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(h):
            out[i + j] += x * y  # M01
    return out


def scale(p, c):
    return [c * x for x in p]  # M02


def val(p, x):
    return sum(v * x ** j for j, v in enumerate(p))  # M03


def poch(z, q, m):
    return prod(1 - z * q ** i for i in range(m))  # M04


def aw(m, pars):
    a, b, c, d, q = pars
    triple = [a * b, a * c, a * d]  # M05
    pref = a ** (-m) * prod(poch(z, q, m) for z in triple)  # M06
    phi, p = [F(1)], [F(0)]
    for j in range(m + 1):
        top = poch(q ** (-m), q, j) * poch(a * b * c * d * q ** (m - 1), q, j)  # M07
        bot = poch(q, q, j) * prod(poch(z, q, j) for z in triple)  # M08
        p = add(p, scale(phi, F(pref * top * q ** j, bot)))  # M09
        z = a * q ** j  # M10
        phi = mul(phi, [1 + z * z, -2 * z])  # M11
    return p


def hermite(m, a, q):
    old, cur = [F(0)], [F(1)]
    for j in range(m):
        nxt = add(mul(cur, [-a * q ** j, 2]), scale(old, q ** j - 1))  # M12
        old, cur = cur, nxt
    return cur


def moments(polys):
    mu = [F(1)]
    for p in polys[1:]:
        ck(len(p) == len(mu) + 1 and p[-1] != 0, "triangular degree")
        h = sum(v * w for v, w in zip(p, mu))  # M13
        mu.append(F(-h, p[-1]))  # M14
    return mu


def lin(p, mu):
    ck(len(p) <= len(mu), "moment order")
    return sum(x * t for x, t in zip(p, mu))  # M15


def bern(n, k):
    p = [F(comb(n, k), 2 ** n)]  # M16
    for j in range(n):
        s = 1 if j < k else -1  # M17
        p = mul(p, [1, s])
    return p


def ordinates(p, n):
    # Transform x=2t-1, then use the factorial moments of Bin(n,t).
    ft = [F(0)] * len(p)
    for i, v in enumerate(p):
        for j in range(i + 1):
            ft[j] += v * comb(i, j) * (-1) ** (i - j) * 2 ** j  # M18
    return [sum(t * F(comb(k, j), comb(n, j)) for j, t in enumerate(ft)) for k in range(n + 1)]  # M19


def rec(c, n):
    out = [F(0)]
    for k, y in enumerate(c):
        out = add(out, scale(bern(n, k), y))  # M20
    return out


def pad(p, m):
    return p + [0] * (m - len(p))


def deriv(p):
    return [j * p[j] for j in range(1, len(p))]  # M21


def obstruction(p, mu):
    return lin(mul([1, 0, -1], deriv(p)), mu)  # M22


def weighted(w, x, y):
    return sum(h * s * t for h, s, t in zip(w, x, y))  # M23


def determinant(mat):
    size = len(mat)
    out = F(0)
    for perm in permutations(range(size)):
        inv = sum(perm[i] > perm[j] for i in range(size) for j in range(i + 1, size))
        out += (-1) ** inv * prod(mat[i][s] for i, s in enumerate(perm))  # M24
    return out


def hankel(mu, d):
    return determinant([[mu[i + j] for i in range(d)] for j in range(d)])  # M25


def primary():
    q = F(1, 2)
    a = F(1, 2)
    ps = (a, F(0), F(0), F(0), q)
    alt = (a, F(1, 3), F(1, 5), F(1, 7), q)
    P = [aw(j, ps) for j in range(11)]
    A = [aw(j, alt) for j in range(8)]
    ck(P == [hermite(j, a, q) for j in range(11)], "4phi3 versus three-term recurrence")
    ck(P[1] == [F(-1, 2), 2], "p1")
    ck(P[2] == [F(-3, 8), F(-3, 2), 4], "p2")
    ck(A[1] == [F(-23, 21), F(209, 105)], "interior p1")
    ck(A[2] == [F(12713, 35280), F(-66621, 19600), F(351541, 88200)], "interior p2")
    mu = moments(P)
    ck(mu[:4] == [1, F(1, 4), F(3, 16), F(3, 32)], "moments")
    ck(hankel(mu, 2) == F(1, 8), "first continuous Hankel")
    ck(hankel(mu, 3) == F(3, 1024), "second continuous Hankel")
    for pol, obs in [(P, F(1, 32)), (A, F(98369, 1024100))]:
        ms = moments(pol)
        p1, p2 = pol[1:3]
        ck(obstruction(p2, ms) == obs, "nonzero defect")
        ck(lin(mul(p1, p2), ms) == 0, "original orthogonality")
        for n in range(2, len(pol)):
            nodes = [F(2 * k - n, n) for k in range(n + 1)]  # M26
            w = [lin(bern(n, k), ms) for k in range(n + 1)]  # M27
            ck(sum(w) == 1 and min(w) > 0, "forced positive weights")
            cs = [ordinates(f, n) for f in pol[:n + 1]]
            unit = [F(1)] * (n + 1)
            ck(cs[0] == unit, "constant gauge")
            ck(cs[1] == [val(p1, x) for x in nodes], "affine node rigidity")
            for j, c in enumerate(cs):
                ck(rec(c, n) == pad(pol[j], n + 1), "reconstruction")
                ck(weighted(w, unit, c) == int(j == 0), "constant column orthogonality")
            e = weighted(w, cs[1], cs[2])  # M28
            ck(n * e == p1[1] * obs != 0, "mixed moment")
            # Apply the multiplication identity over the entire degree-n space.
            for f, c in zip(pol, cs):
                left = rec([x * y for x, y in zip(nodes, c)], n)  # M29
                h = scale(mul([1, 0, -1], deriv(f)), F(1, n)) if len(f) > 1 else [0]  # M30
                right = add([0] + f, h)
                ck(pad(left, n + 2) == pad(right, n + 2), "Stein polynomial identity")
    c1, c2 = ordinates(P[1], 2), ordinates(P[2], 2)
    ck(c1 == [F(-5, 2), F(-1, 2), F(3, 2)], "degree two linear ordinates")
    ck(c2 == [F(41, 8), F(-35, 8), F(17, 8)], "degree two quadratic ordinates")
    ww = [F(j, 64) for j in (11, 26, 27)]  # M31
    ck(ww == [lin(bern(2, k), mu) for k in range(3)], "three masses")
    mat = [c1, c2, [x * y for x, y in zip(c1, c2)]]
    ck(determinant(mat) == 1, "degree two incompatibility determinant")
    dm = [sum(h * s ** j for h, s in zip(ww, [-1, 0, 1])) for j in range(5)]  # M32
    ck(hankel(dm, 2) == F(17, 32), "node Hankel two")
    ck(hankel(dm, 3) == 4 * prod(ww), "node Vandermonde determinant")
    b0, b1, g1 = F(1, 4), F(-1, 16), F(17, 32)
    Q2 = add(mul([-b0, 1], [-b1, 1]), [-g1])  # M33
    ck([8 * val(Q2, x) for x in (-1, 0, 1)] == c2, "free Favard extension")
    for n in (2, 3, 5, 7, 9):
        x = F(n - 1, n + 1)
        for y in (F(1, 7), F(2, 5), F(4, 7)):
            Z = [hermite(j, y, x) for j in range(4)]
            rhs = F(y * (1 - x) * (1 - x - y * y), 2)  # M34
            ck(obstruction(Z[2], moments(Z)) == rhs, "big q-Hermite identity")
    print("PASS: finite-node obstruction, generic all n>=2; exact rational checks.")


# Each entry changes one tagged executable source line in a separate physical file.
# Only an explicit mathematical check failure in both interpreter modes counts as a kill.
SPECS = [
    (1, "+=", "-="), (2, "c * x", "c + x"), (3, "x ** j", "x ** (j + 1)"),
    (4, "1 - z", "1 + z"), (5, "a * b,", "a + b,"), (6, "(-m)", "(m)"),
    (7, "a * b * c * d", "a + b * c * d"), (8, "poch(q, q, j)", "poch(-q, q, j)"),
    (9, "top * q ** j", "top * q ** (j + 1)"), (10, "q ** j", "q ** (j + 1)"),
    (11, "-2 * z", "-3 * z"), (12, "q ** j - 1", "1 - q ** j"),
    (13, "v * w", "-v * w"), (14, "F(-h,", "F(h,"), (15, "x * t", "x + t"),
    (16, "2 ** n", "3 ** n"), (17, "j < k", "j >= k"), (18, "2 ** j", "3 ** j"),
    (19, "comb(k, j)", "comb(k + 1, j)"), (20, "bern(n, k)", "bern(n, n - k)"),
    (21, "j * p[j]", "(j + 1) * p[j]"), (22, "[1, 0, -1]", "[1, 0, 1]"),
    (23, "h * s * t", "h * s + t"), (24, "(-1) ** inv", "(1) ** inv"),
    (25, "mu[i + j]", "mu[abs(i - j)]"), (26, "2 * k - n", "n - 2 * k"),
    (27, "bern(n, k)", "bern(n, n - k)"), (28, "cs[1], cs[2]", "cs[2], cs[2]"),
    (29, "x * y", "x + y"), (30, "F(1, n)", "F(-1, n)"),
    (31, "(11, 26, 27)", "(27, 26, 11)"), (32, "[-1, 0, 1]", "[-1, 0, 2]"),
    (33, "[-g1]", "[g1]"), (34, "1 - x - y * y", "1 + x - y * y"),
    (1, "x * y", "x + y"), (6, "a ** (-m)", "a ** (-m - 1)"),
    (7, "(m - 1)", "(m + 1)"), (9, "top * q ** j", "top"),
    (11, "1 + z * z", "1 - z * z"), (12, "-a * q ** j", "a * q ** j"),
    (16, "comb(n, k)", "1"), (18, "(-1) ** (i - j)", "1"),
    (19, "comb(n, j)", "comb(n + 1, j)"), (22, "[1, 0, -1]", "[0, 1, -1]"),
    (26, "k - n, n", "k - n, n + 1"), (30, "[1, 0, -1]", "[1, 1, -1]"),
]


def mutations(source):
    lines = source.decode("ascii").splitlines()
    receipts = []
    with tempfile.TemporaryDirectory() as td:
        for i, (tag, old, new) in enumerate(SPECS):
            where = [j for j, line in enumerate(lines) if line.endswith("  # M%02d" % tag)]
            ck(len(where) == 1, "tag uniqueness")
            k = where[0]
            ck(lines[k].count(old) == 1 and old != new, "edit preimage")
            altered = lines.copy()
            altered[k] = altered[k].replace(old, new)
            ck(sum(s != t for s, t in zip(lines, altered)) == 1, "one line changed")
            code = ("\n".join(altered) + "\n").encode("ascii")
            path = Path(td, "mut%02d.py" % i)
            path.write_bytes(code)
            ck(path.read_bytes() == code, "physical write")
            logs = []
            for opt in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + opt + [str(path)]
                s = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
                ck(s.returncode == 2 and s.stderr == b"" and s.stdout.startswith(b"REJECT "), "mutant %d" % i)
                logs.append(s.stdout)
            ck(logs[0] == logs[1], "optimization consistency")
            receipts.append(hashlib.sha256(code).hexdigest() + ":" + logs[0].decode("ascii").strip())
    ck(len(set(receipts)) == len(SPECS) >= 40, "distinct mutations")
    digest = hashlib.sha256("\n".join(receipts).encode("ascii")).hexdigest()
    print("PASS: %d physical single-line mutations; ledger %s" % (len(receipts), digest))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    src = Path(__file__).read_bytes()
    ck(src.isascii() and b"\r" not in src and src.endswith(b"\n") and not src.startswith(b"#!"), "format")
    ck(max(map(len, src.splitlines())) <= 115, "width")
    for node in ast.walk(ast.parse(src)):
        ck(not isinstance(node, (ast.Div, ast.Assert)), "arithmetic syntax")
        ck(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float literal")
    if sys.argv[1:] == ["--mutations"]:
        mutations(src)
    else:
        ck(len(sys.argv) == 1, "command")
        primary()


if __name__ == "__main__":
    try:
        main()
    except Rejected as exc:
        print("REJECT " + str(exc))
        sys.exit(2)
