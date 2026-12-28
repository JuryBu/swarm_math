"""Independent exact certificates for a real quartic and for punctured torus covers."""
import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def check(truth, tag):
    if not truth:
        raise Mismatch(tag)


# Sparse bivariate integer algebra. The same algebra handles univariate coefficient rings.
def const(n):
    return {(0, 0): n} if n else {}


def mon(i, j):
    return {(i, j): 1}


def plus(*pp):
    z = {}
    for p in pp:
        for k, c in p.items():
            z[k] = z.get(k, 0) + c
    return {k: c for k, c in z.items() if c}


def times(p, q):
    z = {}
    for (a, b), c in p.items():
        for (i, j), v in q.items():
            k = a + i, b + j
            z[k] = z.get(k, 0) + c * v
    return {k: c for k, c in z.items() if c}


def scale(k, p):
    return times(const(k), p)


def deriv(p, j):
    return {(a - (j == 0), b - (j == 1)): v * (a, b)[j] for (a, b), v in p.items() if (a, b)[j]}


def at(p, x, y):
    return sum(c * x**i * y**j for (i, j), c in p.items())


def parity(seq):
    return (-1)**sum(a > b for a, b in itertools.combinations(seq, 2))


def det(mat):
    total = {}
    for perm in itertools.permutations(range(len(mat))):
        v = const(parity(perm))
        for i, col in enumerate(perm):
            v = times(v, mat[i][col])
            if not v:
                break
        total = plus(total, v)
    return total


def coeffs(p, j):
    out = [{} for _ in range(1 + max(k[j] for k in p))]
    for (a, b), c in p.items():
        d = (a, b)[j]
        out[d][(a if j else 0, 0 if j else b)] = c
    return out[::-1]


def resultant(p, q, j):
    a, b = coeffs(p, j), coeffs(q, j)
    m, n = len(a) - 1, len(b) - 1
    check((m, n) == (2, 3), "sylvester degrees")
    rows = []
    for vector, count in ((a, n), (b, m)):
        for shift in range(count):
            rows.append([{}] * shift + vector + [{}] * (count - shift - 1))
    return det(rows)


def quartic():
    m = ((64, 38, -320), (38, 144, -360), (-320, -360, 576))
    minors = []
    for size in (1, 2, 3):
        for s in itertools.combinations(range(3), size):
            minors.append(at(det([[const(m[i][j]) for j in s] for i in s]), 0, 0))
    check(minors == [64, 144, 576, 7772, -65536, -46656, -9808128], "principal minors")
    u, v, one = mon(1, 0), mon(0, 1), const(1)
    xyz = (u, v, one)
    f = plus(*(scale(m[i][j], times(xyz[i], xyz[j])) for i in range(3) for j in range(3)))
    check(coeffs(f, 1)[0] == const(144), "vertical coefficient")
    au = {(0, 0): 64, (1, 0): 76, (2, 0): 144}
    bu = {(0, 0): 640, (1, 0): 720}
    radial = plus(times(bu, bu), scale(-2304, au))
    check(radial == scale(256, {(0, 0): 1024, (1, 0): 2916, (2, 0): 729}), "radial discriminant")
    check(all(a > 0 for a in au.values()) and all(b > 0 for b in bu.values()), "radial positivity")
    check(all(c > 0 for c in radial.values()), "radial simplicity")
    check(all(at(f, 0, y) == 0 for y in (1, 4)), "vertical roots")
    check(all(at(f, x, 0) == 0 for x in (1, 9)), "horizontal roots")
    fu, fv = deriv(f, 0), deriv(f, 1)
    h = plus(scale(4, u), v, const(-4))
    # For A=xy and Q=H, tangent numerator is det(dF,Q dA-A dQ).
    left = times(times(u, fu), plus(h, scale(-2, v)))
    right = times(times(v, fv), plus(h, scale(-8, u)))
    raw = plus(scale(2, left), scale(-2, right))
    check(all(not c % 16 for c in raw.values()), "integral normalization")
    crit = {k: c // 16 for k, c in raw.items()}
    ru = times(times(u, plus(u, const(-1))), {(2, 0): 223, (1, 0): 270, (0, 0): 729})
    rv = times(times(v, plus(v, const(-4))), {(0, 2): 223, (0, 1): -320, (0, 0): 1024})
    check(resultant(f, crit, 1) == scale(684785664, ru), "eliminate V")
    check(resultant(f, crit, 0) == scale(304349184, rv), "eliminate U")
    check(320**2 - 4 * 223 * 1024 < 0, "no real quadratic roots")
    check((at(f, 0, 0), at(f, 1, 4)) == (576, -272), "extraneous candidates")
    base = ((1, 0), (-1, 0), (0, 2), (0, -2))
    other = ((3, 0), (-3, 0), (0, 1), (0, -1))
    for x, y in base + other:
        a, b = x*x, y*y
        check(at(f, a, b) == 0 and x*y == 0, "axis incidence")
        check((at(h, a, b) == 0) == ((x, y) in base), "base divisor")
        if (x, y) not in base:
            continue
        if x:
            du = Fraction(-at(fv, a, b), at(fu, a, b))
            check(du == Fraction(-161, 128), "dU per dV")
            check((4*du + 1)*Fraction(1, x) == Fraction(-129, 32*x), "cancelled horizontal jet")
        else:
            dv = Fraction(-at(fu, a, b), at(fv, a, b))
            check(dv == Fraction(7, 9), "dV per dU")
            check((4 + dv)*Fraction(1, y) == Fraction(43, 9*y), "cancelled vertical jet")
    c = [f[2, 0], f[1, 1], f[0, 2]]
    check(c == [64, 76, 144] and min(c) > 0, "infinity definite on squared coordinates")
    points = [[const(k) for k in (x, y, 1)] for x, y in base[:3]]
    check(at(det(points), 0, 0) != 0, "not collinear")
    check(2*4 - len(base) == len(other) == 4, "residual degree")
    return len(minors)


# Permutations are maps. The cycles below manipulate target labels, not just cycle types.
def cyc(seq):
    return dict(zip(seq, seq[1:] + seq[:1]))


def mult(a, b):
    return {i: a.get(b.get(i, i), b.get(i, i)) for i in a.keys() | b.keys()}


def inv(a):
    return {v: k for k, v in a.items()}


def orbit(a, first):
    out = []
    x = first
    while x not in out:
        out.append(x)
        x = a[x]
    check(x == first, "not a closed orbit")
    return out


def factor(target):
    # Peel two final letters of a long target cycle; restore by symmetric insertions.
    for i, t in enumerate(target):
        if len(t) > 2:
            tail = t[-2:]
            keep = t[:-2]
            a, b = factor(target[:i] + [keep] + target[i+1:])
            anchor = keep[-1]
            q, p = tail[::-1]
            a = mult(a, cyc([b[anchor], q, p]))
            b = mult(b, cyc([anchor, q, p]))
            return a, b
    singles = [s for s in target if len(s) == 1]
    pairs = [s for s in target if len(s) == 2]
    blocks = [cyc(s) for s in singles]
    check(len(pairs) % 2 == 0, "even defect")
    for x, y in zip(pairs[::2], pairs[1::2]):
        blocks.append(cyc([x[0], y[0], x[1], y[1]]))
    a = b = blocks[0]
    for h in blocks[1:]:
        swap = cyc([min(a), min(h)])
        a = mult(mult(a, h), swap)
        b = mult(swap, mult(b, h))
    return a, b


def parts(n, minimum=1):
    if not n:
        yield ()
    for k in range(minimum, n+1):
        for rest in parts(n-k, k):
            yield (k,) + rest


def hyper(g):
    return (2*g-2,) if g % 2 == 0 else (g-1, g-1)


def cover(n, part, labels):
    chunks, sigma = [], {}
    off = 0
    for size in part:
        t = labels[off:off+size]
        chunks.append(t)
        sigma.update(cyc(t))
        off += size
    a, b = factor(chunks)
    check(mult(a, b) == sigma, "factorization")
    ai = inv(a)
    src, dest = orbit(ai, labels[0]), orbit(b, labels[0])
    check(len(src) == len(dest) == n, "full cycles")
    conj = dict(zip(src, dest))
    boundary = mult(mult(mult(a, conj), ai), inv(conj))
    check(boundary == sigma, "boundary word")
    seen, degrees = set(), []
    for x in labels:
        if x not in seen:
            ring = orbit(boundary, x)
            seen.update(ring)
            degrees.append(2 * len(ring))
    check(sorted(degrees) == [2*k for k in part], "seam degrees")
    r = len(part)
    chi_half = -n
    h_twice = 2 - r - chi_half
    check(h_twice >= 0 and h_twice % 2 == 0, "half genus")
    g = h_twice + r - 1
    check(g == n + 1 and 2*g-2 == sum(degrees), "double genus")
    check(r <= g-1 and not (g+1-r) % 2, "canonical bounds")


def families():
    count = 0
    for n in range(1, 17):
        for part in parts(n):
            if (n-len(part)) % 2:
                continue
            cover(n, part, list(range(n)))
            cover(n, part, list(range(n-1, -1, -1)))
            count += 1
    check(hyper(4) == (6,) and hyper(5) == (4, 4), "hyperelliptic rigidity")
    check((2, 6) != hyper(5) and (1, 3) in set(parts(4)), "nonhyperelliptic witness")
    return count


def main():
    a, b = quartic(), families()
    print("PASS: %d minors; two symbolic resultants; four jets; %d even types, two labelings each." % (a, b))


# Mutation recipes. Edit only the executable prefix; each mutant is written to a distinct physical file.
MUTATIONS = (
    ("64, 38, -320", "63, 38, -320"),
    ("38, 144, -360", "38, 145, -360"),
    ("-320, -360, 576", "-320, -360, 575"),
    ("7772, -65536", "7773, -65536"),
    ("-46656, -9808128", "-46655, -9808128"),
    ("(1, 0): 76", "(1, 0): 75"),
    ("(1, 0): 720", "(1, 0): 719"),
    ("scale(-2304, au)", "scale(-2303, au)"),
    ("(1, 0): 2916", "(1, 0): 2915"),
    ("for y in (1, 4)", "for y in (1, 5)"),
    ("for x in (1, 9)", "for x in (1, 8)"),
    ("scale(4, u), v", "scale(3, u), v"),
    ("scale(-2, v)", "scale(-3, v)"),
    ("scale(-8, u)", "scale(-7, u)"),
    ("scale(-2, right)", "scale(2, right)"),
    ("c // 16", "c // 8"),
    ("(2, 0): 223", "(2, 0): 224"),
    ("(0, 1): -320", "(0, 1): -319"),
    ("scale(684785664, ru)", "scale(684785665, ru)"),
    ("scale(304349184, rv)", "scale(304349183, rv)"),
    ("576, -272", "576, -273"),
    ("Fraction(-161, 128)", "Fraction(-160, 128)"),
    ("Fraction(-129, 32*x)", "Fraction(-129, 31*x)"),
    ("Fraction(7, 9)", "Fraction(8, 9)"),
    ("Fraction(43, 9*y)", "Fraction(42, 9*y)"),
    ("q, p = tail[::-1]", "q, p = tail"),
    ("[x[0], y[0], x[1], y[1]]", "[x[0], x[1], y[0], y[1]]"),
    ("a = mult(mult(a, h), swap)", "a = mult(a, h)"),
    ("dict(zip(src, dest))", "dict(zip(dest, src))"),
    ("mult(mult(a, conj), ai)", "mult(mult(conj, a), ai)"),
    ("degrees.append(2 * len(ring))", "degrees.append(len(ring))"),
    ("chi_half = -n", "chi_half = 1-n"),
    ("g = h_twice + r - 1", "g = h_twice + r + 1"),
    ("(g-1, g-1)", "(g-2, g)"),
)


def mutation_run():
    from pathlib import Path
    raw = Path(__file__).read_bytes()
    pre, sep, post = raw.partition(b"# Mutation recipes.")
    check(bool(sep), "mutation delimiter")
    with tempfile.TemporaryDirectory() as d:
        for i, (old, new) in enumerate(MUTATIONS):
            old, new = old.encode("ascii"), new.encode("ascii")
            check(pre.count(old) == 1 and b"\n" not in old + new, "mutation uniqueness %d" % (i+1))
            p = Path(d).joinpath("altered_%02d.py" % (i+1))
            p.write_bytes(pre.replace(old, new, 1) + sep + post)
            for opts in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + opts + [os.fspath(p)]
                run = subprocess.run(cmd, capture_output=True, timeout=45)
                check(run.returncode == 1 and not run.stderr and run.stdout.startswith(b"FAIL: "),
                      "physical mutation %d" % (i+1))
    print("PASS: %d physical single-line mutants rejected with status 1 and empty stderr in both modes." %
          len(MUTATIONS))


if __name__ == "__main__":
    try:
        main()
        if sys.argv[1:] == ["--mutations"]:
            mutation_run()
        else:
            check(not sys.argv[1:], "unknown arguments")
    except Mismatch as err:
        print("FAIL: %s" % err)
        sys.exit(1)
