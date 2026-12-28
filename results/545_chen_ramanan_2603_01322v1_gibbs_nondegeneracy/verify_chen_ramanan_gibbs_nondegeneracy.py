"""Exact certificate for a three-state conditional limit. Run with Python 3.9+."""
import ast
from fractions import Fraction as F
from math import gcd
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def eq(a, b, label):
    if a != b:
        raise Mismatch(label)


def quotient(a, b):
    return F(a) * F(F(b).denominator, F(b).numerator)


def sign(terms):
    # Decide sign of a rational linear combination of logs of positive rationals.
    scale = 1
    for coeff, base in terms:
        if base <= 0:
            raise ValueError("nonpositive logarithm argument")
        d = F(coeff).denominator
        scale = scale * d // gcd(scale, d)
    value = F(1)
    for coeff, base in terms:
        value *= F(base) ** int(scale * coeff)
    return (value > 1) - (value < 1)


def ent(masses):
    return [(-x, x) for x in masses if x]


def times(k, terms):
    return [(k * coeff, base) for coeff, base in terms]


def normalize(weights):
    return [quotient(x, sum(weights)) for x in weights]


def outer(u, v):
    return [x * y for x in u for y in v]


def kl(u, v):
    return [(x, quotient(x, y)) for x, y in zip(u, v) if x]


def rows(mat, size):
    return [sum(mat[i * size:(i + 1) * size]) for i in range(size)]


def rate(mat, nu, k):
    p = rows(mat, len(nu))
    return kl(p, nu) + times(F(k, 2), kl(mat, outer(p, p)))


def diff(a, b):
    return a + times(-1, b)


def coeffs():
    # The entries have the order AA, AB, BA, BB.
    k = 3  # M01
    aa = 0  # M02
    cross = -100  # M03
    bb = 10  # M04
    twins = 2  # M05
    base = normalize([twins, 1])  # M06
    aa_ref = base[0] ** 2  # M07
    ab_ref = base[0] * base[1]  # M08
    bb_ref = base[1] ** 2  # M09
    ref = k * (aa_ref * aa + 2 * ab_ref * cross + bb_ref * bb)  # M10
    w = quotient(bb - aa, bb + aa - 2 * cross)  # M11
    a = 1 + w  # M12
    cap = quotient(1, a)  # M13
    aa_c = -a  # M14
    ab_c = w  # M15
    bb_c = 1 - w  # M16
    half = F(k, 2)  # M17
    ent_c = k - 1 - half * a  # M18
    shape = normalize([w, w, 1 - w])  # M19
    weight = half * a  # M20
    threshold = [(1, F(twins))] + times(-weight, ent(shape))  # M21
    odds_num = 2 ** 7 * 20 ** 10  # M22
    odds_den = 22 ** 11  # M23
    offset = quotient(1, base[0])  # M24
    result = (k, aa, cross, bb, twins, base, ref, w, a, cap)
    result += (aa_c, ab_c, bb_c, half, ent_c, shape, weight, threshold, odds_num, odds_den, offset)
    return result + (aa_ref, ab_ref, bb_ref)


def law(s):
    v = coeffs()
    return [1 + v[10] * s, v[11] * s, v[11] * s, v[12] * s]


def refine(coarse):
    fiber = [0, 0, 1]  # M25
    size = [2, 1]  # M26
    return [quotient(coarse[2 * i + j], size[i] * size[j]) for i in fiber for j in fiber]


def coarsegrain(fine):
    x = [0, 0, 1]
    return [sum(v for l, v in enumerate(fine) if 2 * x[l // 3] + x[l % 3] == z) for z in range(4)]


def mixed(t, b, g, k):
    marginal = t + b  # M27
    edges = 2 * t + b + g  # M28
    return (k - 1) * marginal - F(k, 2) * edges  # M29


def clone(fine, d):
    # Split old zero into 0 or 2 with independent choices at the two ends.
    old = [0, 1, 0]  # M30
    q = [1 - d, 1, d]  # M31
    return [fine[2 * old[i] + old[j]] * q[i] * q[j] for i in range(3) for j in range(3)]


def literature():
    k = 5  # M32
    mu = normalize([2, 1])
    hs = [4, -5, -5, 7]  # M33
    typical = k * sum(x * y for x, y in zip(hs, outer(mu, mu)))  # M34
    slope = quotient(hs[-1] - hs[0], hs[-1] + hs[0] - 2 * hs[1])  # M35
    aff = [quotient(x - 1, 6) for x in hs]  # M36
    return typical, slope, k * hs[0], aff


def tests():
    v = coeffs()
    eq(v[21:24], (F(4, 9), F(2, 9), F(1, 9)), "reference cells")
    eq(v[:6], (3, 0, -100, 10, 2, [F(2, 3), F(1, 3)]), "model")
    eq(v[6:10], (-130, F(1, 21), F(22, 21), F(21, 22)), "typical and feasible segment")
    eq(v[10:15], (-F(22, 21), F(1, 21), F(20, 21), F(3, 2), F(3, 7)), "slopes")
    eq(v[15:17], ([F(1, 22), F(1, 22), F(10, 11)], F(11, 7)), "entropy split")
    ratio = F(1310720000000000, 584318301411328)
    eq((v[18], v[19]), (1310720000000000, 584318301411328), "integer witnesses")
    eq(sign(diff(times(7, v[17]), [(1, ratio)])), 0, "log linear coefficient")
    eq(sign(v[17]), 1, "strict gap")
    eq(v[20], F(3, 2), "boundary cost")
    eq(literature(), (F(5, 3), F(1, 7), 20, [F(1, 2), -1, -1, 1]), "binary pullback")
    active = [F(1, 4), F(1, 4), 0, F(1, 4), F(1, 4), 0, 0, 0, 0]
    eq(refine(law(0)), active, "unique lift")
    nu = [F(1, 3)] * 3
    for k in (2, 3, 5, 9):
        for t, b, g in [(F(1, 20), F(1, 5), F(1, 3)), (F(1, 7), 0, 0), (0, F(1, 4), 0)]:
            eq(mixed(t, b, g, k), -t + (F(k, 2) - 1) * b - F(k, 2) * g, "boundary coefficient")
    for j in range(12):
        s = F(21 * j, 22 * 11)
        m = law(s)
        eq(sum(m), 1, "mass")
        eq(rows(m, 2), [1 - s, s], "root law")
        eq(sum(x * y for x, y in zip(m, (0, -100, -100, 10))), 0, "energy")
        fine = refine(m)
        eq(coarsegrain(fine), m, "push lift")
        small = rate(m, v[5], 3)
        eq(sign(diff(rate(fine, nu, 3), small)), 0, "KL disintegration")
        E = ent([s, 1 - s])
        big = ent([v[8] * s, 1 - v[8] * s])
        eq(sign(diff(ent(m), big + times(v[8] * s, ent(v[15])))), 0, "joint entropy split")
        eq(sign(diff(times(v[8], E), big)) >= 0, True, "entropy concavity")
        gap = diff(small, [(1, F(3, 2))])
        lb = times(v[14], E) + times(s, v[17])
        eq(sign(diff(gap, lb)) >= 0, True, "uniform lower bound")
        eq(sign(gap), int(j > 0), "grid and boundary")
    base = normalize([5, 2, 2, 3])
    p = rows(base, 2)
    for d in (F(1, 5), F(2, 7), F(1, 2)):
        f = clone(base, d)
        q = rows(f, 3)
        eq(q, [p[0] * (1 - d), p[1], p[0] * d], "clone labels")
        inc = times(p[0], ent([1 - d, d]))
        eq(sign(diff(ent(q), ent(p) + inc)), 0, "vertex clone entropy")
        eq(sign(diff(ent(f), ent(base) + times(2, inc))), 0, "independent edge clones")
        eq(sign(diff(kl(f, outer(q, q)), kl(base, outer(p, p)))), 0, "invariant mutual information")
    badfine = normalize([5, 1, 2, 1, 2, 3, 2, 3, 7])
    eq(sign(diff(rate(badfine, nu, 3), rate(coarsegrain(badfine), v[5], 3))), 1, "strict contraction")
    eq(sign(diff(rate(active, nu, 3), [(1, F(3, 2))])), 0, "rate of missing color")


MUTATIONS = [
    "k = 4", "aa = 1", "cross = -10", "bb = 20", "twins = 3",
    "base = normalize([1, twins])", "aa_ref = base[1] ** 2", "ab_ref = base[0] ** 2",
    "bb_ref = base[0] ** 2", "ref = k * (aa_ref * aa + ab_ref * cross + bb_ref * bb)",
    "w = quotient(bb - aa, bb + aa - cross)", "a = 1 - w", "cap = a",
    "aa_c = a", "ab_c = 2 * w", "bb_c = 1 + w", "half = F(k, 3)", "ent_c = k - half * a",
    "shape = normalize([w, 1 - w, w])", "weight = half", "threshold = [(1, F(twins))] + times(weight, ent(shape))",
    "odds_num = 2 ** 7 * 20 ** 9", "odds_den = 22 ** 10", "offset = base[0]",
    "fiber = [0, 1, 1]", "size = [1, 2]", "marginal = 2 * t + b", "edges = t + b + g",
    "return (k - 1) * marginal + F(k, 2) * edges", "old = [0, 1, 1]", "q = [d, 1, 1 - d]",
    "k = 3", "hs = [4, -5, -5, 8]", "typical = sum(x * y for x, y in zip(hs, outer(mu, mu)))",
    "slope = quotient(hs[-1] - hs[0], hs[-1] + hs[0] - hs[1])", "aff = [quotient(x + 1, 6) for x in hs]",
]


def main():
    if sys.argv[1:] == ["case"]:
        try:
            tests()
        except Mismatch as exc:
            print("MATH-FAIL:", exc)
            return 29
        return 0
    tests()
    data = Path(__file__).read_bytes()
    src = data.decode("ascii")
    lines = src.splitlines()
    eq(data.endswith(b"\n") and b"\r" not in data, True, "line endings")
    eq(max(map(len, lines)) <= 115 and not src.startswith("#!"), True, "text profile")
    for node in ast.walk(ast.parse(src)):
        eq(type(node).__name__ in ("A" + "ssert", "D" + "iv"), False, "syntax profile")
        if isinstance(node, ast.Constant):
            eq(type(node.value).__name__ == "flo" + "at", False, "literal profile")
        if isinstance(node, ast.Attribute):
            eq(node.attr == "bit_" + "count", False, "syntax profile")
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as td:
        for i, new in enumerate(MUTATIONS, 1):
            marker = "  # M%02d" % i
            matches = [k for k, line in enumerate(lines) if line.endswith(marker)]
            eq(len(matches), 1, "unique physical target")
            k = matches[0]
            old = lines[k]
            mutant = list(lines)
            mutant[k] = old[:len(old) - len(old.lstrip())] + new
            eq(sum(x != y for x, y in zip(lines, mutant)), 1, "single line")
            path = Path(td).joinpath("mutation_%02d.py" % i)
            path.write_bytes(("\n".join(mutant) + "\n").encode("ascii"))
            res = subprocess.run([sys.executable] + flags + [str(path), "case"], capture_output=True, check=False)
            observed = (res.returncode, res.stdout.startswith(b"MATH-FAIL:"), res.stderr)
            eq(observed, (29, True, b""), "mutant %d" % i)
    print("k=3 q=3 c=0 reference=-130 slope=1/21 root_coefficient=3/7")
    print("22^11=584318301411328 < 2^7*20^10=1310720000000000")
    print("unique boundary lift: AA entries 1/4; collapse rate log(3/2)")
    print("exact entropy, refinement, clone, and opening-direction checks: pass")
    print("single-line physical mathematical mutants rejected: %d/%d" % (len(MUTATIONS), len(MUTATIONS)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
