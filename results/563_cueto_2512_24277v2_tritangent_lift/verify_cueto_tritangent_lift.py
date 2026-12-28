"""Exact certificates for rational tritangent planes. Run normally, or pass --mutate."""
import ast
import itertools
import os
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

P = tuple(itertools.product(range(4), repeat=2))
B = ((0, 0), (0, 1), (1, 0), (1, 1))
H = (4, 98, 322, 728, 83, 255, 574, 1055, 332, 566, 963, 1535, 720, 1052, 1533, 2160)
C = tuple(1 if x % 2 == y % 2 == 0 else -1 for x, y in P)
# Plane heights after fixing the constant coefficient. Each record is
# (plane binomial indices, first index of its matching F binomial, twice w_x,w_y, content in s).
ROWS = (
    ((481, 486, 1051), ((0, 1, 6, -716, -962, 62), (0, 2, 9, -972, -729, 65), (1, 3, 10, -1140, -1137, 7))),
    ((172, 326, 561), ((0, 1, 4, -406, -344, 92), (1, 2, 9, -777, -469, 1), (1, 3, 6, -778, -878, 84))),
    ((172, 326, 742), ((0, 1, 4, -406, -344, 92), (1, 2, 9, -874, -566, 98), (1, 3, 10, -1140, -1053, 91))),
    ((319, 473, 889), ((0, 1, 5, -563, -638, 59), (1, 2, 9, -959, -651, 13), (1, 3, 10, -1140, -1053, 91))),
    ((172, 164, 736), ((0, 1, 4, -321, -344, 7), (1, 2, 6, -700, -716, 78), (2, 3, 10, -1134, -1144, 6))),
    ((172, 190, 424), ((0, 1, 4, -347, -344, 33), (1, 3, 2, -504, -725, 87), (2, 3, 8, -699, -468, 77))),
    ((311, 157, 729), ((0, 2, 1, -314, -396, 52), (1, 2, 3, -579, -887, 75), (2, 3, 10, -1050, -1144, 90))),
    ((465, 311, 883), ((0, 2, 5, -622, -553, 85), (1, 2, 3, -638, -946, 16), (2, 3, 10, -1050, -1144, 90))),
    ((302, 157, 554), ((0, 2, 1, -314, -396, 52), (1, 3, 2, -504, -803, 9), (2, 3, 9, -875, -794, 97))),
)


def check(ok, label):
    if not ok:
        raise ValueError(label)


def sub(p, q):
    return (p[0] - q[0], p[1] - q[1])


def det2(p, q):
    return p[0] * q[1] - p[1] * q[0]


def dot(p, q):
    return p[0] * q[0] + p[1] * q[1]


def hull():
    faces = set()
    for i, j, k in itertools.combinations(range(16), 3):
        a, b = sub(P[j], P[i]), sub(P[k], P[i])
        d = det2(a, b)
        if not d:
            continue
        gaps = []
        for n, p in enumerate(P):
            v = sub(p, P[i])
            gap = d * (H[n] - H[i]) - det2(v, b) * (H[j] - H[i]) - det2(a, v) * (H[k] - H[i])
            gaps.append(gap * d)
        if min(gaps) >= 0:
            check(gaps.count(0) == 3 and abs(d) == 1, "strict unimodular facet")
            faces.add((i, j, k))
    edges = Counter(e for f in faces for e in itertools.combinations(f, 2))
    check(len(faces) == 18 and Counter(edges.values()) == {1: 12, 2: 21}, "full square")
    check(21 - len(faces) + 1 == 4, "graph genus")


def term(k, t, u, z, a, slot):
    powers = [0] * 9
    if a > 0:
        powers[a - 1] = 1
    powers[3 + slot] = u
    powers[6 + slot] = z
    return (k, t, tuple(powers))


def setup(row, coeff):
    vs, contacts = row
    height = (0,) + vs
    initials = {0: F(1)}
    us, systems, pairs = [], [], []
    for slot, (i, j, k, wx, wy, shift) in enumerate(contacts):
        d = sub(B[j], B[i])
        e = (-d[1], d[0])
        n = (1, 0) if d[0] == 1 else (0, 1)
        check(dot(d, n) == 1 and abs(det2(n, e)) == 1, "unimodular chart")
        q = P.index((P[k][0] + d[0], P[k][1] + d[1]))
        u0 = F(-coeff[k], coeff[q])
        us.append(u0)
        pairs.append((i, j, u0))
        arrays = []
        for pts, weights, co, base, isplane in ((P, H, coeff, k, False), (B, height, (1,) * 4, i, True)):
            block = []
            for a, point in enumerate(pts):
                v = sub(point, pts[base])
                t = 2 * (weights[a] - weights[base]) + dot(v, (wx, wy))
                block.append((co[a], t, dot(n, v), dot(e, v), a if isplane else -1))
            check(min(x[1] for x in block) == 0 and sum(x[1] == 0 for x in block) == 2, "binomial face")
            arrays.append(block)
        fb, lb = arrays
        wr = []
        for c, t, r, z, _ in fb:
            for b, s, v, y, a in lb:
                factor = c * b * (r * y - v * z)
                if factor:
                    wr.append(term(factor, t + s - shift, r + v - 1, z + y, a, slot))
        check(min(x[1] for x in wr) == 0, "Wronskian content")
        systems.extend(([term(*x, slot) for x in fb], [term(*x, slot) for x in lb], wr))
    for _ in range(3):
        for i, j, u in pairs:
            if i in initials:
                initials[j] = -initials[i] * F(1, u)
            if j in initials:
                initials[i] = -initials[j] * u
    v = [initials[i] for i in range(1, 4)] + us + [F(1)] * 3
    return systems, v


def value(k, powers, v):
    for power, x in zip(powers, v):
        if power:
            k *= x ** power
    return k


def initial(systems):
    return [[x for x in block if x[1] == 0] for block in systems]


def linear(blocks, v):
    mat = []
    for block in blocks:
        vals = [(value(k, pw, v), pw) for k, _, pw in block]
        check(sum(k for k, pw in vals) == 0, "residue solution")
        mat.append([sum(k * pw[i] for k, pw in vals) * F(1, v[i]) for i in range(9)])
    return mat


def solve(mat, rhs):
    a = [line[:] + [F(b)] for line, b in zip(mat, rhs)]
    d = F(1)
    for j in range(len(a)):
        i = next(i for i in range(j, len(a)) if a[i][j])
        if i != j:
            a[j], a[i] = a[i], a[j]
            d = -d
        pivot = a[j][j]
        d *= pivot
        a[j] = [x * F(1, pivot) for x in a[j]]
        for i in range(len(a)):
            if i != j and a[i][j]:
                a[i] = [x - a[i][j] * y for x, y in zip(a[i], a[j])]
    return d, [line[-1] for line in a]


def quadratics(blocks, v):
    result = []
    for i, block in enumerate(blocks[2::3]):
        by = Counter()
        for k, _, pw in block:
            by[pw[6 + i]] += value(k, pw, v)
        check(set(k for k, x in by.items() if x) == {-1, 1}, "two Laurent terms")
        a, c = by[1], by[-1]
        disc = -4 * a * c
        sylv = [[a, 0, c], [2 * a, 0, 0], [0, 2 * a, 0]]
        res = det2((sylv[1][0], sylv[1][1]), (sylv[2][0], sylv[2][1])) * sylv[0][2]
        check(res == -a * disc and res != 0, "separable quadratic resultant")
        result.append(-c * F(1, a))
    return result


def jet(systems, v, jac):
    coeffs = []
    for b in systems:
        s = Counter()
        for k, deg, pw in b:
            s[deg] += value(k, pw, v)
        coeffs.append(s)
    r = min(deg for s in coeffs for deg, x in s.items() if deg > 0 and x)
    rhs = [-s[r] for s in coeffs]
    _, tail = solve(jac, rhs)
    check(any(tail) and all(sum(x * y for x, y in zip(line, tail)) == b for line, b in zip(jac, rhs)), "jet")
    for p in (5, 7):
        check(all(x.denominator % p != 0 for x in tail), "integral correction")
        for line, b in zip(jac, rhs):
            check(residue(sum(x * y for x, y in zip(line, tail)) - b, p) == 0, "modular correction")
    return r, tail


def residue(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p


def square(x, p):
    if p:
        return residue(x, p) in {i * i % p for i in range(p)}
    from math import isqrt
    return x >= 0 and all(isqrt(a) ** 2 == a for a in (x.numerator, x.denominator))


def actual():
    dets, degrees, jets = set(), [], []
    check(len(set(v for v, _ in ROWS)) == 9, "nine distinct tropical planes")
    for row in ROWS:
        contacts = row[1]
        check(len({(c[3], c[4]) for c in contacts}) == 3, "three different valuations")
        systems, v = setup(row, C)
        top = initial(systems)
        check(quadratics(top, v) == [1, 1, 1], "split discriminants")
        for signs in itertools.product((-1, 1), repeat=3):
            point = v[:6] + list(map(F, signs))
            j = linear(top, point)
            d, _ = solve(j, [0] * 9)
            dets.add(abs(d))
            if signs == (1, 1, 1):
                r, tail = jet(systems, point, j)
                degrees.append(r)
                jets.append(tail)
    check(dets == {8}, "Jacobian unit in every odd residue characteristic")
    check(degrees == [7, 1, 91, 13, 6, 33, 52, 16, 9], "independent first orders")
    check(jets[0] == [0, 0, -2, 0, 0, -1, 0, 0, -1], "first Newton coefficient")
    return degrees, jets


def pairing_cases():
    pc = [bin(x).count("1") % 2 for x in range(16)]
    odd = [(a, b) for a in range(16) for b in range(16) if pc[a & b]]
    check(len(odd) == 120 and len(ROWS) * 8 == 72, "odd witness counts")
    for x, y in itertools.product(range(16), repeat=2):
        if x or y:
            cnt = sum(pc[x & y] ^ pc[a & x] ^ pc[b & y] for a, b in odd)
            check(cnt == 64 and len(odd) - cnt == 56, "hyperplane bounds")
    check(72 > max(64, 56), "faithful action threshold")
    tr = list(itertools.combinations_with_replacement(range(4), 2))
    hist = Counter()
    for s in range(1024):
        matrix = [0] * 4
        for n, (i, j) in enumerate(tr):
            if s & (1 << n):
                matrix[i] |= 1 << j
                matrix[j] |= 1 << i
        diag = sum(matrix[i] & (1 << i) for i in range(4))
        fixed = 0
        for a in range(1, 16):
            sa = sum(pc[r & a] << i for i, r in enumerate(matrix))
            shift = sa ^ diag
            count = sum(1 for aa, b in odd if aa == a and (b ^ shift) == b)
            check(pc[shift & a] == 0 and count == (0 if shift else 8), "translations")
            fixed += count
        hist[fixed] += 1
    check(hist == {0: 28, 8: 420, 16: 420, 24: 35, 32: 105, 64: 15, 120: 1}, "all symmetric shears")
    return sorted(hist.items())


def twisted():
    c = list(C)
    c[7] *= 2
    results = {}
    expected = [(2, 1, F(1, 2)), (1, 1, F(1, 2)), (1, 1, 1), (1, 1, 1), (1, 1, 1),
                (1, 1, 1), (1, F(1, 2), F(1, 2)), (1, F(1, 2), F(1, 2)), (1, 1, 1)]
    for idx, row in enumerate(ROWS):
        systems, pt = setup(row, c)
        zero = initial(systems)
        dst = quadratics(zero, pt)
        check(tuple(dst) == expected[idx], "twisted exact square classes")
        first = [block for i, block in enumerate(zero) if i % 3 != 2]
        lower = [line[:6] for line in linear(first, pt)]
        det, _ = solve(lower, [0] * 6)
        for i, b in enumerate(zero[2::3]):
            ap = sum(value(k, pw, pt) for k, _, pw in b if pw[6 + i] == 1)
            det *= 2 * ap
        check(det and all(residue(det, p) for p in (5, 7)), "twisted separability")
    for p in (0, 5, 7):
        counts = []
        for row in ROWS:
            sys0, pt = setup(row, c)
            ds = quadratics(initial(sys0), pt)
            counts.append(8 if all(square(v, p) for v in ds) else 0)
        results[p] = counts
    e = [0, 0, 8, 8, 8, 8, 0, 0, 8]
    check(results == {0: e, 5: e, 7: [8] * 9}, "twisted charts")
    return results


def core():
    check(value(3, (-2, 1), (F(2), F(5))) == F(15, 4), "Laurent evaluation")
    test = [[(1, 0, (1,) + (0,) * 8), (-2, 0, (0,) * 9)]]
    check(linear(test, [F(2)] * 9)[0][0] == 1, "unit derivative")
    hull()
    d, jets = actual()
    print("nine first nonconstant Hensel correction orders:", d)
    print("first correction of first plane:", ",".join(str(x) for x in jets[0]))
    print("fixed odd planes among 1024 abstract shears:", pairing_cases())
    print("twisted nine charts by residue field:", twisted())
    print("18 unimodular cells; genus 4; 72 certified witnesses; all 120 planes rational over Q,F5,F7 Puiseux")
    print("twist: Q,F5 have 64 fixed + 28 conjugate pairs; F7 has 120 fixed")


# A finite, declared family of non-equivalent mathematical perturbations, not all conceivable edits.
MUT = (
    ("83, 255, 574", "83, 258, 574"),
    ("(481, 486, 1051)", "(480, 486, 1051)"),
    ("-716, -962, 62", "-716, -962, 61"),
    ("-504, -725, 87", "-503, -725, 87"),
    ("x % 2 == y % 2 == 0", "x % 2 == y % 2 == 1"),
    ("p[0] * q[1] - p[1] * q[0]", "p[0] * q[1] + p[1] * q[0]"),
    ("p[0] * q[0] + p[1] * q[1]", "p[0] * q[0] - p[1] * q[1]"),
    ("gap * d", "gap"),
    ("min(gaps) >= 0", "max(gaps) <= 0"),
    ("abs(d) == 1", "abs(d) == 2"),
    ("21 - len(faces) + 1", "21 - len(faces) - 1"),
    ("e = (-d[1], d[0])", "e = (d[1], d[0])"),
    ("F(-coeff[k], coeff[q])", "F(coeff[k], coeff[q])"),
    ("2 * (weights[a] - weights[base])", "3 * (weights[a] - weights[base])"),
    ("c * b * (r * y - v * z)", "c * b * (r * y + v * z)"),
    ("r + v - 1, z + y", "r + v - 1, z - y"),
    ("t + s - shift", "t + s + shift"),
    ("-initials[i] * F(1, u)", "initials[i] * F(1, u)"),
    ("x[1] == 0] for block", "x[1] == 1] for block"),
    ("k *= x ** power", "k *= x ** abs(power)"),
    ("* F(1, v[i]) for i", "* v[i] for i"),
    ("disc = -4 * a * c", "disc = -2 * a * c"),
    ("result.append(-c * F(1, a))", "result.append(c * F(1, a))"),
    ("[-s[r] for s in coeffs]", "[s[r] for s in coeffs]"),
    ("c[7] *= 2", "c[6] *= 2"),
    ("for a in range(1, 16)", "for a in range(2, 16)"),
    ("pc[r & a] << i", "pc[r ^ a] << i"),
    ("sa ^ diag", "sa | diag"),
    ("if pc[a & b]", "if not pc[a & b]"),
    ("1 << j\n", "1 << i\n"),
)


def hygiene(src, name):
    check(src.isascii() and "\r" not in src and max(map(len, src.splitlines())) <= 115, "source hygiene")
    tree = ast.parse(src, name)
    kinds = (ast.Assert, ast.Div)
    check(not any(isinstance(n, kinds) for n in ast.walk(tree)), "forbidden operation")


def mutation(src):
    cut = src.index("MUT = (")
    a, b = src[:cut], src[cut:]
    args = [sys.executable, "-B", "-S"] + ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as directory:
        p = Path(directory).joinpath("mutant.py")
        for i, (old, new) in enumerate(MUT):
            check(a.count(old) == 1, "mutation target " + str(i + 1))
            blob = a.replace(old, new, 1) + b
            p.write_bytes(blob.encode("ascii"))
            env = dict(os.environ, REQUIRE_MODE=str(sys.flags.optimize))
            proc = subprocess.run(args + [str(p), "--child"], capture_output=True, env=env)
            check(proc.returncode != 0 and b"ValueError" in proc.stderr, "survived mutation " + str(i + 1))
    print("physical non-equivalent single-line mutants killed:", len(MUT))


if __name__ == "__main__":
    if "--child" in sys.argv:
        check(sys.flags.no_site and sys.dont_write_bytecode, "mode propagation")
        check(str(sys.flags.optimize) == os.environ["REQUIRE_MODE"], "optimize propagation")
    source = Path(__file__).read_bytes().decode("ascii")
    if "--child" not in sys.argv:
        hygiene(source, __file__)
    core()
    if "--mutate" in sys.argv:
        mutation(source)
