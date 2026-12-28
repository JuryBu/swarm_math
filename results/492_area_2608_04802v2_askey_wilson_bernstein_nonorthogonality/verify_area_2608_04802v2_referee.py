"""Independent exact referee replay. Python 3.9+, standard library only."""
import ast
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


class Failure(Exception):
    pass


def check(a, b, label):
    if a != b:
        raise Failure(label)


def trim(p):
    p = list(p)
    while len(p) > 1 and not p[-1]:
        p.pop()
    return tuple(p)


def plus(a, b):
    return trim(x + y for x, y in itertools.zip_longest(a, b, fillvalue=0))


def times(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return trim(out)


def scale(p, d):
    return trim(t * d for t in p)


def power(p, n):
    acc = (1,)
    for _ in range(n):
        acc = times(acc, p)
    return acc


def value(p, x):
    v = 0
    for c in reversed(p):
        v = v * x + c
    return v


def diff(p):
    return trim([i * p[i] for i in range(1, len(p))] or [0])


def poch(v, q, n):
    return math.prod(1 - v * q ** j for j in range(n))


def spectrum(deg, par):
    # Interpolate at rational z in the Laurent variable of Area's (9).
    a, b, c, d, q = par
    out, van = (0,), (1,)
    for i in range(deg + 1):
        z = F(i + 2)
        x = F(z + F(1, z), 2)
        upper = (q ** (-deg), a * b * c * d * q ** (deg - 1), a * z, F(a, z))
        lower = (a * b, a * c, a * d, q)
        v = F(0)
        for j in range(deg + 1):
            num = math.prod(poch(w, q, j) for w in upper) * q ** j
            den = math.prod(poch(w, q, j) for w in lower)
            v += F(num, den)
        v *= a ** (-deg) * math.prod(poch(w, q, deg) for w in lower[:3])
        out = plus(out, scale(van, F(v - value(out, x), value(van, x))))
        van = times(van, (-x, 1))
    return out


def jacobi(r, par):
    # Independent monic three-term coefficients for multiplication by x.
    a, b, c, d, q = par
    t = a * b * c * d

    def up(j):
        h = q ** j
        top = (1 - a * b * h) * (1 - a * c * h) * (1 - a * d * h) * (1 - F(t * h, q))
        bot = a * (1 - F(t * h * h, q)) * (1 - t * h * h)
        return F(top, bot)

    def down(j):
        h = q ** j
        g = F(h, q)
        top = a * (1 - h) * (1 - b * c * g) * (1 - b * d * g) * (1 - c * d * g)
        return F(top, (1 - t * g * g) * (1 - t * g * h))

    diag = F(a + F(1, a) - up(r) - down(r), 2)
    sub = F(up(r - 1) * down(r), 4) if r else F(0)
    return diag, sub


def moments(par, n):
    # Enumerate the three possible steps in the monic basis, keeping only
    # their aggregated coefficients. The constant-basis coordinate is L.
    pairs = [jacobi(k, par) for k in range(n)]
    out, vec = [F(1)], [F(1)]
    for i in range(n):
        nxt = [F(0)] * (i + 2)
        for j, v in enumerate(vec):
            b, g = pairs[j]
            nxt[j + 1] += v
            nxt[j] += b * v
            if j:
                nxt[j - 1] += g * v
        out.append(nxt[0])
        vec = nxt
    return out


def integrate(p, mu):
    if len(p) > len(mu):
        raise Failure("moment outside declared domain")
    return sum(c * mu[i] for i, c in enumerate(p))


def triangular(ps):
    mus = [F(1)]
    for j in range(1, len(ps)):
        p = ps[j]
        mus.append(F(-integrate(p[:-1], mus), p[-1]))
    return mus


def basis(n, u, v):
    row = []
    for k in range(n + 1):
        p = times(power((-u, 1), k), power((v, -1), n - k))
        row.append(scale(p, F(math.comb(n, k), (v - u) ** n)))
    return row


def controls(p, n, u, v):
    # Convert x-monomials to t-monomials, then elevate from j to n.
    tpol = (0,)
    for d in reversed(p):
        tpol = plus(times(tpol, (u, v - u)), (d,))
    return [sum(tpol[j] * F(math.comb(k, j), math.comb(n, j))
                for j in range(min(k + 1, len(tpol)))) for k in range(n + 1)]


def reconstruct(row, cs):
    accum = (0,)
    for b, c in zip(row, cs):
        accum = plus(accum, scale(b, c))
    return accum


def grid(n, u, v):
    return [u + F(k, n) * (v - u) for k in range(n + 1)]


def transport(p, n, u, v):
    quad = (-u * v, u + v, -1)
    return plus(times((0, 1), p), scale(times(quad, diff(p)), F(1, n)))


def verify_basis():
    total = 0
    for u, v in ((F(-1), F(1)), (F(2, 3), F(5, 2))):
        for n in range(2, 13):
            row, nodes = basis(n, u, v), grid(n, u, v)
            for k, b in enumerate(row):
                check(transport(b, n, u, v), scale(b, nodes[k]), "Bernstein basis derivative")
            for j in range(n + 1):
                p = (0,) * j + (1,)
                cs = controls(p, n, u, v)
                check(reconstruct(row, cs), p, "Bernstein inverse")
                weighted = [c * s for c, s in zip(cs, nodes)]
                check(reconstruct(row, weighted), transport(p, n, u, v), "transport operator")
                total += 1
    check(total, 176, "basis coverage")
    return total


def det3(a, b, c):
    return sum(a[j] * (b[(j + 1) % 3] * c[(j + 2) % 3] - b[(j + 2) % 3] * c[(j + 1) % 3])
               for j in range(3))


BASE = (F(1, 2), F(0), F(0), F(0), F(1, 2))
POS = (F(1, 2), F(1, 3), F(1, 5), F(1, 7), F(1, 2))


def verify_point(par, u, v, nonzero=True):
    ps = [spectrum(i, par) for i in range(4)]
    p0, p1, p2, p3 = ps
    check(p0, (1,), "normalization")
    mu = moments(par, 12)
    tau = triangular(ps)
    check(tau, mu[:4], "two independent moment engines")
    check(integrate(times((0, 1), p2), tau), 0, "original orthogonality")
    a, b, c, d, q = par
    for r in range(3):
        bi, gi = jacobi(r, par)
        rhs = times((-bi, 1), scale(ps[r], F(1, ps[r][-1])))
        if r:
            rhs = plus(rhs, scale(ps[r - 1], F(-gi, ps[r - 1][-1])))
        check(rhs, scale(ps[r + 1], F(1, ps[r + 1][-1])), "independent recurrence")
        lc = 2 ** (r + 1) * poch(a * b * c * d * q ** r, q, r + 1)
        check(ps[r + 1][-1], lc, "q-series leading coefficient")
    quad = (-u * v, u + v, -1)
    D = integrate(times(quad, diff(p2)), tau)
    check(D != 0, nonzero, "obstruction vanishing classification")
    if not (b or c or d):
        check(p1, (-a, 2), "big q-Hermite one")
        check(p2, (a * a * q - 1 + q, -2 * a * (1 + q), 4), "big q-Hermite two")
        for j in (1, 2):
            r = plus(times((-a * q ** j, 2), ps[j]), scale(ps[j - 1], q ** j - 1))
            check(ps[j + 1], r, "big q-Hermite three-term")
        theory = F(a * (1 - q) * (1 - q - a ** 2), 2)
        theory += (u + v) * (1 - q) * (a ** 2 + 2) - (1 + u * v) * 2 * a * (1 - q)
        check(D, theory, "explicit all-interval cubic")
    if par == POS:
        check(p1, (F(-23, 21), F(209, 105)), "interior p1")
        check(p2, (F(12713, 35280), F(-66621, 19600), F(351541, 88200)), "interior p2")
        if u == -1 and v == 1:
            check(D, F(98369, 1024100), "interior D")
            check(p1[1] * D, F(98369, 514500), "interior lambda D")
    for n in range(2, 13):
        row = basis(n, u, v)
        c1, c2 = (controls(p, n, u, v) for p in ps[1:3])
        w = [integrate(be, mu) for be in row]
        prod = [x * y for x, y in zip(c1, c2)]
        for col in (c1, c2):
            check(sum(i * j for i, j in zip(w, col)), 0, "column means")
        check(sum(w), 1, "mass")
        cross = sum(i * j for i, j in zip(prod, w))
        check(cross, F(p1[1] * D, n), "prescribed-node cross")
        if n == 2:
            bp = F(-p1[0], p1[1])
            low = plus(transport(p2, 2, u, v), scale(p2, -bp))
            check(len(low) <= 3, True, "cubic cancellation")
            check(reconstruct(row, prod), scale(low, p1[1]), "cross reconstruction")
            check(integrate(low, tau[:3]) * p1[1], cross, "two-moment truncation")
            if par == BASE and (u, v) == (-1, 1):
                check(c1, [F(k, 2) for k in (-5, -1, 3)], "standard c1")
                check(c2, [F(k, 8) for k in (41, -35, 17)], "standard c2")
                check(w, [F(k, 64) for k in (11, 26, 27)], "standard forced masses")
                check(cross, F(1, 32), "standard cross")
                check(det3(c1, c2, prod), 1, "rank witness")
    return D, p3, tau


def suite(verbose):
    records = []
    z = (F(0),) * 3
    pts = [
        (BASE, -1, 1, True),
        (POS, -1, 1, True),
        ((F(1, 3),) + z + (F(1, 2),), F(2, 3), F(5, 2), True),
        ((F(-2, 5),) + z + (F(1, 2),), -2, 3, True),
        ((F(3, 4),) + z + (F(2, 3),), -1, 1, True),
        (POS, F(-7, 4), F(1, 9), True),
        ((F(1, 3), F(-1, 3), F(1, 4), F(-1, 4), F(3, 5)), -1, 1, False),
    ]
    for pt, u, v, flag in pts:
        D, p3, tau = verify_point(pt, F(u), F(v), flag)
        records.append("q=%s a=%s interval=[%s,%s] D=%s" % (pt[-1], pt[0], u, v, D))
        if pt == BASE:
            records.append("base p3=%s moments=%s" % (",".join(map(str, p3)), ",".join(map(str, tau))))
    count = verify_basis()
    if verbose:
        print("R26: exact rational spectral/Bernstein replay")
        print("\n".join(records))
        print("transport basis pairs=%d across n=2..12; all three-term and node checks PASS" % count)


# The targets below are line addresses in the mathematical kernel above.
MUTATIONS = (
    (31, "x + y", "x - y"),
    (38, "+=", "-="),
    (43, "t * d", "t + d"),
    (48, "range(n)", "range(n + 1)"),
    (56, "+ c", "- c"),
    (61, "i * p[i]", "(i + 1) * p[i]"),
    (65, "q ** j", "q ** (j + 1)"),
    (74, "z +", "z -"),
    (75, "q ** (-deg)", "q ** (1 - deg)"),
    (75, "q ** (deg - 1)", "q ** deg"),
    (75, "a * z", "a + z"),
    (75, "F(a, z)", "F(a, z + 1)"),
    (76, "a * b", "a + b"),
    (76, "a * c", "a + c"),
    (76, "a * d", "a + d"),
    (79, "* q ** j", "* q ** (j + 1)"),
    (82, "(-deg)", "(1 - deg)"),
    (82, "lower[:3]", "lower[:2]"),
    (83, "v - value", "v + value"),
    (91, "a * b", "F(a * b, 2)"),
    (95, "b * h", "b * h * q"),
    (95, "c * h", "c * h * q"),
    (95, "d * h", "d * h * q"),
    (95, "F(t * h, q)", "t * h"),
    (96, "t * h * h)", "t * h * h * q)"),
    (102, "1 - h", "1 + h"),
    (102, "b * c * g", "b * c * h"),
    (102, "b * d * g", "b * d * h"),
    (102, "c * d * g", "c * d * h"),
    (103, "g * g", "g * h"),
    (103, "g * h", "h * h"),
    (105, "- down(r)", "+ down(r)"),
    (106, "up(r - 1)", "up(r + 1)"),
    (106, "down(r), 4", "down(r), 2"),
    (119, "+= v", "-= v"),
    (120, "+= b", "-= b"),
    (122, "+= g", "-= g"),
    (123, "nxt[0]", "nxt[-1]"),
    (131, "c * mu[i]", "c * mu[-1 - i]"),
    (138, "-integrate", "integrate"),
    (145, "(-u, 1)", "(u, 1)"),
    (145, "(v, -1)", "(v, 1)"),
    (146, "math.comb(n, k)", "math.comb(n + 1, k)"),
    (154, "(u, v - u)", "(u, u - v)"),
    (155, "math.comb(k, j)", "math.comb(k + 1, j)"),
    (162, "scale(b, c)", "scale(b, -c)"),
    (167, "F(k, n)", "F(k + 1, n)"),
    (171, "-u * v", "u * v"),
    (172, "F(1, n)", "F(2, n)"),
    (194, " - b[", " + b["),
)


def source_constraints(raw):
    check(raw.endswith(b"\n"), True, "missing LF")
    check(b"\r" in raw, False, "CR")
    src = raw.decode("ascii")
    check(max(map(len, src.splitlines())) <= 115, True, "width")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, (ast.Div, ast.Assert)):
            raise Failure("forbidden syntax")
        if isinstance(node, ast.Constant) and isinstance(node.value, float):
            raise Failure("floating literal")
    return src


def mutations():
    lines = source_constraints(Path(__file__).read_bytes()).splitlines(keepends=True)
    check(len(set(MUTATIONS)), len(MUTATIONS), "repeated mutation")
    check(len(MUTATIONS) >= 40, True, "not enough negatives")
    traces = []
    with tempfile.TemporaryDirectory() as tmp:
        for k, (n, before, after) in enumerate(MUTATIONS):
            base = lines[n - 1]
            check(base.count(before), 1, "mutation anchor %d" % k)
            clone = lines[:]
            clone[n - 1] = base.replace(before, after)
            check(sum(a != b for a, b in zip(lines, clone)), 1, "not one physical line")
            path = Path(os.path.join(tmp, "mut_%02d.py" % k))
            data = "".join(clone).encode("ascii")
            source_constraints(data)
            path.write_bytes(data)
            check(path.read_bytes(), data, "disk readback")
            flags = ["-B", "-S"]
            if sys.flags.optimize:
                flags.append("-O")
            result = subprocess.run([sys.executable] + flags + [str(path), "--case"], capture_output=True)
            if result.returncode != 7 or not result.stdout.startswith(b"REJECT:") or result.stderr:
                raise Failure("escaped or unclassified mutant %d: %r %r" % (k, result.stdout, result.stderr))
            traces.append(str(k).encode("ascii") + b":" + result.stdout)
    print("physical one-line mutants killed=%d; transcript sha256=%s" %
          (len(traces), hashlib.sha256(b"".join(traces)).hexdigest()))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    child = sys.argv[1:] == ["--case"]
    if not child and sys.argv[1:]:
        raise Failure("unknown option")
    suite(not child)
    if not child:
        mutations()
        print("PASS")


if __name__ == "__main__":
    try:
        main()
    except Failure as exc:
        print("REJECT:", exc)
        sys.exit(7)
