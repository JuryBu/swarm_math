"""Independent exact finite models; no packages or external data. Atom weights are signed integrals."""
import ast
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from subprocess import PIPE, run
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Broken(Exception):
    pass


def need(ok, tag):
    if not ok:
        raise Broken(tag)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def join(y, z):
    return tuple(add(a, b) for a, b in zip(y, z))


def scale(s, y):
    return tuple(tuple(s * x for x in f) for f in y)


def masses(v):
    return (sum(map(abs, v)), sum(max(x, 0) for x in v), sum(max(-x, 0) for x in v))


def power(y, r, slot=0):
    return sum(masses(v)[slot] ** r for v in y)


def ball(t, y, R, r):
    if abs(t) > R:
        return False
    return (power(y, r) <= R ** r and power(y, r, 2) <= (R - t) ** r
            and power(y, r, 1) <= (R + t) ** r)


def normtests():
    # Work with exact rational sublevel predicates, avoiding rounded square or cube roots.
    vals = [((a, b), (c, -a)) for a, b, c in product((-1, 0, 1), repeat=3)]
    hist = Counter()
    for r in (1, 2, 3):
        samples = []
        for t, v in product(range(-2, 3), vals):
            feasible = None
            for R in range(0, 7):
                yes = ball(t, v, R, r)
                need(yes == ball(-t, scale(-1, v), R, r), "global sign")
                need(yes == ball(F(-3, 2) * t, scale(F(-3, 2), v), F(3, 2) * R, r), "homogeneity")
                need(not yes or (abs(t) <= R and power(v, r) <= R ** r), "product lower estimate")
                if abs(t) <= R and power(v, r) <= R ** r:
                    need(ball(t, v, 2 * R, r), "product upper estimate")
                if yes:
                    need(ball(t, (v[0],), R, r), "truncate")
                    if feasible is None:
                        feasible = R
                if R == 0:
                    need(yes == (t == 0 and all(x == 0 for a in v for x in a)), "separation")
                hist["sublevels"] += 1
            need(feasible is not None, "finite norm")
            samples.append((t, v, feasible))
        # All rational-budget pairs from these grids: ||a+b|| <= B(a)+B(b).
        for t, y, T in samples[::2]:
            for s, z, S in samples[1::2]:
                need(ball(t + s, join(y, z), T + S, r), "triangle budget")
                hist["triangles"] += 1
        for y, z in product(vals, repeat=2):
            need(all(max(-a-b, 0) <= max(-a, 0) + max(-b, 0)
                     for v, w in zip(y, z) for a, b in zip(v, w)), "negative lattice inequality")
        # Remove either cross term or the pure norm: concrete false-positive points.
        need(not ball(1, ((0, -1),), 1, r), "negative face")
        need(not ball(-1, ((1, 0),), 1, r), "positive face")
        need(not ball(0, ((1, -1),), 1, r), "total face")
        need(not ball(2, ((0,),), 1, r), "scalar exterior")
    # Exact one-coordinate N_r is independent of r, not just a grid of integral upper budgets.
    def exact(t, f):
        norm, pos, neg = masses(f)
        return max(abs(t), norm, t + neg, -t + pos)

    for (s, t), (f, g) in product(product((-1, 0, 2), repeat=2), product((v[0] for v in vals[::3]), repeat=2)):
        lhs = exact(s + t, add(f, g))
        rhs = exact(s, f) + exact(t, g)
        need(lhs <= rhs and ball(s + t, (add(f, g),), lhs, 3), "exact triangle")
        need(not ball(s + t, (add(f, g),), lhs - F(1, 7), 3), "sharp triangle gauge")
        hist["exact_triangles"] += 1
    return sorted(hist.items())


def pattern(j, i, cell):
    return 1 if (cell ^ (3 * i)) & (1 << j) else -1


def refine(m, f):
    # Each unequal-weight interval is subdivided into 2^m equal pieces in its own measure.
    # Different permutations on old intervals ensure we test mixing, not just a shared sign table.
    T = 1 << m
    return [(F(x, T), tuple(pattern(j, i, c) for j in range(m))) for i, x in enumerate(f) for c in range(T)]


def basistests():
    m = 3
    rows = [(3, -5, 0, 1), (0, 0), (4, 2), (-3, 0, -1)]
    ntable = ncoeff = 0
    for f in rows:
        atoms = refine(m, f)
        polys = list(product((-1, 1), repeat=m))
        for branch in (1, -1, 0):
            dist = Counter()
            for x, bits in atoms:
                weight = abs(x) if branch == 0 else max(branch * x, 0)
                dist[bits] += weight
            total = sum(dist.values())
            for bits in polys:
                need(dist[bits] * (1 << m) == total, "joint fairness")
                ntable += 1
            for j, k in product(range(m), repeat=2):
                need(sum(w * v[j] * v[k] for v, w in dist.items()) == total * (j == k), "gram")
            for coeff in product((-2, 0, 3), repeat=m):
                first = second = 0
                for bits, w in dist.items():
                    lin = sum(b * v for b, v in zip(coeff, bits))
                    first += w * abs(lin)
                    second += w * lin ** 2
                need(second == total * sum(b * b for b in coeff), "second moment")
                need(first * first <= total * second, "Cauchy-Schwarz")
                ncoeff += 1
        for j, pm in product(range(m), (1, -1)):
            cut = tuple((1 + pm * bits[j]) * x for x, bits in atoms)
            need(masses(cut) == masses(f), "remaining old mass")
    return ntable, ncoeff


def ends(t, y, d, j):
    eps = 1 if t >= 0 else -1
    ans = []
    for pm in (1, -1):
        old = tuple(tuple((1 + pm * bits[j]) * w for w, bits in refine(3, v)) for v in y)
        h = (1, 0) if pm == 1 else (0, 1)
        fresh = tuple(eps * d * x for x in h)
        ans.append(old + ((0, 0),) * j + (fresh,) + ((0, 0),) * (2 - j))
    return ans


def endtests():
    configs = [(F(0), F(0), F(1)), (F(1), F(0), F(0)), (F(3, 5), F(0), F(4, 5)),
               (F(1, 3), F(2, 3), F(2, 3)), (F(2, 3), F(2, 3), F(1, 3))]
    count = 0
    for (a, b, d), t, s, k in product(configs, (F(-1), F(-1, 3), F(0), F(1, 3), F(1)), (-1, 1), (0, 1, 2)):
        y = ((s * F(a, 3), -s * F(2 * a, 3)), (-s * b, 0))
        if not ball(t, y, 1, 2):
            continue
        left, right = ends(t, y, d, k)
        expected = power(y, 2)
        need(expected + d * d == 1, "rational unit sphere")
        for v in (left, right):
            need(ball(t, v, 1, 2), "endpoint ball")
            need(power(v, 2) == 1, "endpoint sphere")
            need(all(masses(o) == masses(n) for o, n in zip(y, v)), "old atom masses")
        diff = join(left, scale(-1, right))
        need(power(diff, 2) == 4 and ball(0, diff, 2, 2), "diameter exactly two")
        count += 1
    for pm, c in product((0, 1), product((-2, 1), repeat=3)):
        y, d = ((F(3, 5), 0),), F(4, 5)
        parts = [ends(F(0), y, d, j)[pm][1:] for j in range(3)]
        fresh = join(join(scale(c[0], parts[0]), scale(c[1], parts[1])), scale(c[2], parts[2]))
        need(power(fresh, 2) == d * d * sum(v * v for v in c), "distinct fresh coordinates")
    return count


def root(x, k):
    # Return tight dyadic enclosures certified by exact integer powers.
    den = 1 << 44
    if x == 0:
        return F(0), F(0)
    a, b = 0, den
    while b ** k * x.denominator < x.numerator * den ** k:
        b *= 2
    while a + 1 < b:
        c = (a + b) // 2
        if c ** k * x.denominator < x.numerator * den ** k:
            a = c
        else:
            b = c
    if b ** k * x.denominator == x.numerator * den ** k:
        a = b
    return F(a, den), F(b, den)


def energy(v, n):
    pairs = [root(F(x) ** (n + 1), n) for x in v]
    return tuple(map(sum, zip(*pairs)))


def invpow(V, n):
    return root(V[0] ** n, n + 1)[0], root(V[1] ** n, n + 1)[1]


def squeeze():
    count = 0
    for n in (1, 2, 3, 4, 7, 15, 31):
        factor = root(F(1, 2), n + 1)
        for a, b in product((1, 2, 3), (4, 6)):
            u, v = (a, 1, 0), (1, b, 2)
            U, V, W = [energy(z, n) for z in (u, v, add(u, v))]
            normu, normv, normw = [invpow(X, n) for X in (U, V, W)]
            middle = invpow(add(U, V), n)
            # Strictly separated interval endpoints constitute exact comparison certificates.
            need(factor[1] * (normu[1] + normv[1]) <= middle[0], "Jensen factor")
            need(middle[1] <= normw[0], "coordinate lower")
            need(normw[1] <= normu[0] + normv[0], "Minkowski")
            count += 1
        # Disjoint positive unit vectors: ratio is exactly 2^(-1/(n+1)); equal-norm left equality.
        need(factor[0] ** (n + 1) <= F(1, 2) <= factor[1] ** (n + 1), "sharp coefficient")
        need(factor[0] >= F(n, n + 1), "approach to one")
    # Endpoint slab test at r=(n+1)/n with irrational d represented algebraically:
    # choose coordinate masses as nth powers, so old energy and d^r are exact fractions.
    for n, t, pm in product((1, 2, 3, 6), (F(-1, 2), F(0), F(1, 2)), (-1, 1)):
        a, b = F(1, 3) ** n, F(1, 4) ** n
        old = ((a, 0), (-b, 0))
        pieces = tuple(tuple((1 + pm * sg[0]) * w for w, sg in refine(3, f)) for f in old)
        E = energy(tuple(masses(f)[0] for f in pieces), n)
        # Bracket may straddle a non-dyadic rational; use the sharp symbolic value, not either end.
        exact_old = F(1, 3) ** (n + 1) + F(1, 4) ** (n + 1)
        de = 1 - exact_old
        need(E[0] <= exact_old <= E[1] and de > 0, "symbolic complement")
        pos = F(1, 3) ** (n + 1) + (de if t >= 0 else 0)
        neg = F(1, 4) ** (n + 1) + (de if t < 0 else 0)
        need(pos ** n <= (1 + t) ** (n + 1) and neg ** n <= (1 - t) ** (n + 1), "fractional faces")
        # Scale the difference by 1/2; disjoint halves give fresh normalized mass d.
        delta_half = tuple(tuple(sg[0] * w for w, sg in refine(3, f)) for f in old)
        need(tuple(masses(f)[0] for f in delta_half) == (a, b) and exact_old + de == 1, "fractional gap")
    return count


def als(t, y):
    z, a, b = masses(y)
    return max(abs(t), z, t + b, -t + a)


def expose(t, y):
    a, b = masses(y)[1:]
    return t - F(a - b, 2)


def altests():
    cnt = 0
    vals = tuple(F(i, 4) for i in range(-4, 5))
    for v, w in product(product(vals[4:], repeat=2), repeat=2):
        need(masses(add(v, w))[0] == masses(v)[0] + masses(w)[0], "positive additivity")
        diff = add(v, tuple(-x for x in w))
        need(masses(v)[0] - masses(w)[0] == sum(diff), "M extension")
    for t, x, y in product(vals, repeat=3):
        v = (x, y)
        if als(t, v) > 1:
            continue
        d, A = 1 - t, masses(v)[1]
        dist, L = als(t - 1, v), expose(t, v)
        need(dist == d + A, "distance identity")
        need(abs(L) <= 1 and 2 * (1 - L) >= dist, "exposing inequality")
        need((L == 1) == (t == 1 and x == y == 0), "unique maximizer")
        cnt += 1
    # This exposes a false proof: the same signed norm difference before the AL limit is not additive.
    u, w = ((3,), (0,)), ((0,), (4,))
    need(power(join(u, w), 2, 1) == 25 and (3 + 4) ** 2 != 25, "prelimit is not AL")
    need(als(1, (-1,)) != als(1, (1,)), "not the componentwise lattice norm on the product")
    return cnt


def project(v, i):
    return tuple(a if j == i else 0 for j, a in enumerate(v))


def ptests():
    count = 0
    for p in (1, 2, 3, 5, 9):
        for n in range(3):
            for t, A, B, R, delta in product(range(-4, 5), range(4), range(4), range(4), (F(1, 4), F(3, 4))):
                t, A, B, R = [F(i, 4) for i in (t, A, B, R)]
                y = (A, -B)
                alpha, L = als(t, y), expose(t, y)
                v = [F(0)] * 3
                v[n], v[(n + 1) % 3], v[(n + 2) % 3] = alpha, R, F(R, 3)
                keep = project(v, n)
                resid = add(v, tuple(-x for x in keep))
                total = sum(x ** p for x in v)
                rest = sum(x ** p for x in resid)
                need(keep[n] == alpha and total == alpha ** p + rest, "moving projection")
                if total <= 1 and L > 1 - delta:
                    need(als(t - 1, y) < 2 * delta and rest < 1 - (1 - delta) ** p, "slice radius")
                    if p == 1:
                        need(als(t - 1, y) + rest < 3 * delta, "one endpoint")
                    count += 1
        for numerator, denominator in ((3, 2), (5, 3), (9, 8)):
            # Also test nonintegral outer powers. Monotone, outward dyadic enclosures only.
            L, a, b = F(7, 8), F(7, 8), F(1, 32)
            lo, hi = root(a ** numerator, denominator)
            bt = root(b ** numerator, denominator)
            rt = root((1 - F(1, 4)) ** numerator, denominator)
            need(L > F(3, 4) and hi + bt[1] < 1 and bt[1] < 1 - rt[1], "fractional outer slice")
    return count


GROUPS = dict(norm=normtests, signs=basistests, ends=endtests, power=squeeze, al=altests, outer=ptests)


def single(name):
    try:
        return GROUPS[name]()
    except Broken as err:
        print("FAIL", name, str(err), sep=":")
        sys.exit(7)


# MUTATION TABLE
def physical(src):
    cases = [
        ("norm", "power(y, r, 2) <= (R - t)", "power(y, r, 2) <= (R + t)"),
        ("norm", "power(y, r, 1) <= (R + t)", "power(y, r, 1) <= (R - t)"),
        ("norm", "power(y, r) <= R ** r and", "True and"),
        ("signs", "(1 << j) else -1", "(1 << 0) else -1"),
        ("signs", "1 + pm * bits[j]) * x", "1 + pm) * x"),
        ("signs", "total * (j == k)", "total * (j != k)"),
        ("ends", "1 if t >= 0 else -1", "1 if t >= 0 else 1"),
        ("ends", "1 if t >= 0 else -1", "-1 if t >= 0 else -1"),
        ("ends", "(1, 0) if pm == 1 else (0, 1)", "(1, 0) if pm == 1 else (1, 0)"),
        ("ends", "eps * d * x", "eps * d * d * x"),
        ("ends", "((0, 0),) * j + (fresh,)", "((0, 0),) * 0 + (fresh,)"),
        ("ends", "(1 + pm * bits[j]) * w", "(1 + bits[j]) * w"),
        ("power", "factor = root(F(1, 2), n + 1)", "factor = root(F(1), n + 1)"),
        ("power", "middle = invpow(add(U, V), n)", "middle = invpow(add(U, U), n)"),
        ("al", "t - F(a - b, 2)", "t + F(a - b, 2)"),
        ("al", "t - F(a - b, 2)", "t"),
        ("al", "2 * (1 - L) >= dist", "(1 - L) >= dist"),
        ("outer", "a if j == i else 0", "a if j == 0 else 0"),
        ("outer", "resid = add(v, tuple(-x for x in keep))", "resid = tuple(v)"),
        ("outer", "rest < 1 - (1 - delta) ** p", "rest < delta ** p"),
    ]
    body, tail = src.split("# MUTATION TABLE", 1)
    with tempfile.TemporaryDirectory() as box:
        path = Path(box).joinpath("changed.py")
        for group, old, new in cases:
            need(body.count(old) == 1, "mutation anchor " + old)
            path.write_bytes((body.replace(old, new) + "# MUTATION TABLE" + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(path), group]
            ret = run(args, stdout=PIPE, stderr=PIPE, check=False)
            need(ret.returncode == 7 and ret.stdout.startswith(("FAIL:" + group + ":").encode())
                 and not ret.stderr,
                 "survivor or wrong failure: " + group + " " + old + " " + repr(ret.stdout + ret.stderr))
    return len(cases)


def main():
    if len(sys.argv) == 2:
        print(single(sys.argv[1]))
        return
    raw = Path(__file__).read_bytes()
    txt = raw.decode("ascii")
    need(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "text format")
    need(max(map(len, txt.splitlines())) <= 115, "line length")
    tree = ast.parse(txt)
    need(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "syntax gate")
    need(not any(isinstance(n, ast.Constant) and type(n.value).__name__ == "float" for n in ast.walk(tree)),
         "literal gate")
    for name in GROUPS:
        print(name, single(name))
    print("physical_mutations", physical(txt))
    print("PASS exact finite models; infinite-dimensional claims require proof.")


if __name__ == "__main__":
    main()
