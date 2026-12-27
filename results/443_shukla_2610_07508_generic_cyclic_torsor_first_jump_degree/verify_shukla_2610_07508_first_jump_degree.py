"""Exact finite checks for a cyclic-cover and linear-series argument; see the manuscript."""
import argparse
import ast
import itertools
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def check(ok, tag):
    if not ok:
        raise ValueError(tag)


def scalar(n):
    return (n, 0, 0, 0, 0, 0)


O = scalar(0)
I = scalar(1)


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(n, a):
    return tuple(n * x for x in a)


def mul(a, b):
    # Convolution modulo z^7-1, followed by elimination of z^6 using Phi_7.
    w = [0] * 7
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            w[(i + j) % 7] += x * y
    return tuple(w[i] - w[6] for i in range(6))


def power(a, n):
    b = I
    for _ in range(n):
        b = mul(b, a)
    return b


def zz(j):
    r = j % 7
    if r == 6:
        return (-1,) * 6
    return tuple(int(i == r) for i in range(6))


def isum(items):
    s = O
    for term in items:
        s = plus(s, term)
    return s


def gal(a, v=2):
    return isum(scale(c, zz(v * i)) for i, c in enumerate(a))


def pprod(f, g):
    h = [O] * (len(f) + len(g) - 1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            h[i + j] = plus(h[i + j], mul(x, y))
    return tuple(h)


def ppow(f, n):
    q = (I,)
    for _ in range(n):
        q = pprod(q, f)
    return q


def orbit(a):
    return tuple(sorted({(a * h) % 7 for h in (1, 2, 4)}))


def cyclotomic():
    check(zz(7) == I and isum(zz(i) for i in range(7)) == O, "Phi7")
    for i in range(7):
        for j in range(7):
            check(mul(zz(i), zz(j)) == zz(i + j), "multiply characters")
        check(power(zz(1), i) == zz(i), "power")
        check(gal(zz(i)) == zz(2 * i), "sigma coefficient")
    h = orbit(1)
    t = orbit(-1)
    check(h == (1, 2, 4) and t == (3, 5, 6), "residue orbits")
    a = isum(zz(i) for i in h)
    b = isum(zz(i) for i in t)
    check(plus(a, b) == scalar(-1) and mul(a, b) == scalar(2), "Gauss periods")
    delta = plus(I, scale(2, a))
    check(mul(delta, delta) == scalar(-7), "quadratic subfield")
    c = plus(zz(1), zz(-1))
    poly = plus(plus(power(c, 3), power(c, 2)), plus(scale(-2, c), scalar(-1)))
    check(poly == O and len({gal(c, u) for u in h}) == 3, "trace degree")
    f = (I,)
    for u in h:
        f = pprod(f, (scale(-1, zz(u)), I))
    check(f == (scalar(-1), b, scale(-1, a), I), "cubic orbit factor")
    g = tuple(gal(v, -1) for v in f)
    check(pprod(f, g) == (I,) * 7, "Phi7 factorization")
    return c


W = (1, 4, 2)
ROOTS = (1, 2, 4)


def cover_polynomial():
    f = (I,)
    for root, w in zip(ROOTS, W):
        f = pprod(f, ppow((scale(-1, zz(root)), I), w))
    return f


def normal(v):
    # z^a y^j times the three branch factors to integer exponents.
    a, j, b, c, d = v
    q, r = divmod(j, 7)
    return (a % 7, r, b + q * W[0], c + q * W[1], d + q * W[2])


def sigma(v):
    a, j, b, c, d = normal(v)
    return normal((a + j, j, b, c, d))


def hmap(v):
    a, j, b, c, d = normal(v)
    return normal((2 * a, 2 * j, d, b - j, c))


def cover():
    f = cover_polynomial()
    ell = tuple((scale(-1, zz(r)), I) for r in ROOTS)
    check(len(f) == 8 and f[-1] == I, "cover degree and infinity")
    for i in range(3):
        # Test exact multiplicity via repeated synthetic division.
        cur = f
        for j in range(W[i] + 1):
            q = [O] * (len(cur) - 1)
            carry = cur[-1]
            for pos in range(len(q) - 1, -1, -1):
                q[pos] = carry
                carry = plus(cur[pos], mul(zz(ROOTS[i]), carry))
            check((carry == O) == (j < W[i]), "branch multiplicity")
            cur = q
    hf = tuple(gal(v) for v in f)
    check(pprod(hf, ppow(ell[1], 7)) == ppow(f, 2), "semilinear cover equation")
    y = (0, 1, 0, 0, 0)
    z = (1, 0, 0, 0, 0)
    check(hmap(y) == (0, 2, 0, -1, 0) and sigma(y) == (1, 1, 0, 0, 0), "lifts")
    check(hmap(z) == (2, 0, 0, 0, 0), "constant field action")
    check(normal((0, -1, 0, 0, 0)) == (0, 6, -1, -4, -2), "inverse y")
    for v in (y, z, (0, 0, 1, 0, 0), (3, -5, 7, 2, -4), (1, 11, -4, 0, 6)):
        check(hmap(hmap(hmap(v))) == normal(v), "order three")
        check(hmap(sigma(v)) == sigma(hmap(v)), "descent commutes with deck")
        u = v
        for _ in range(7):
            u = sigma(u)
        check(normal(u) == normal(v), "deck order")


def eigendim(j, weights):
    r = sum((j * w) % 7 for w in weights)
    check(r % 7 == 0, "residue balance")
    return r // 7 - 1


def genus(p, r, b):
    a = p * (2 * b - 2) + r * (p - 1)
    check(a % 2 == 0, "tame parity")
    return 1 + a // 2


def canonical():
    check(sum(W) == 7 and len(set(W)) == 3, "triangle branch weights")
    mult = tuple(eigendim(j, W) for j in range(1, 7))
    check(mult == (0, 0, 1, 0, 1, 1), "CW multiplicities indexed by -j")
    check(sum(mult) == genus(7, 3, 0) == 3, "RH equals CW")
    for b in (0, 1, 2, 4):
        check(genus(7, 3, b) == 7 * b + 3, "positive quotient not arithmetically excluded")
    eig = []
    for j in range(1, 7):
        # Form prod_i (t-a_i)^floor(j w_i/7) dt / y^j.
        t = tuple((j * w) // 7 for w in W)
        vals = tuple(7 * a + 6 - j * w for w, a in zip(W, t))
        vinf = j - 2 - sum(t)
        check(min(vals) >= 0 and max(vals) <= 5, "branch regularity")
        check(vinf == mult[j - 1] - 1, "infinity and dimension")
        if vinf >= 0:
            check(sum(vals) + 7 * vinf == 4, "canonical divisor degree")
            eig.append((-j) % 7)
    check(sorted(eig) == [1, 2, 4], "canonical characters")
    cot = tuple(pow(w, -1, 7) for w in W)
    check(cot == (1, 2, 4) and orbit(1) == tuple(sorted(cot)), "rotation weights")


def shift(c):
    return c[-1:] + c[:-1]


def compositions(n, k):
    if k == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for rest in compositions(n - i, k - 1):
            yield (i,) + rest


def fourier_coeff(exp):
    t = math.factorial(7)
    for a in exp:
        t //= math.factorial(a)
    return scale(t, zz(-sum(i * a for i, a in enumerate(exp))))


def generic():
    # Regular-representation coordinates. Track the entire expansion, not sampled evaluations.
    u = tuple(zz(-i) for i in range(7))
    check(shift(u) == tuple(mul(zz(1), c) for c in u), "Fourier Hilbert-90 eigenform")
    terms = {}
    for exp in compositions(7, 7):
        terms[exp] = fourier_coeff(exp)
    check(len(terms) == 1716, "seventh power monomials")
    check(all(terms[shift(e)] == v for e, v in terms.items()), "generic Kummer parameter invariant")
    check(terms[(6, 1, 0, 0, 0, 0, 0)] == scale(7, zz(-1)), "independent mixed coefficient")
    check(terms[(1,) * 7] == scalar(5040), "fully mixed coefficient")
    check(terms[(7, 0, 0, 0, 0, 0, 0)] == I, "parameter nonconstant")
    xv = (0, -1, 3, 2, 0, 4, -2)
    lhs = power(isum(scale(x, a) for x, a in zip(xv, u)), 7)
    rhs = isum(scale(math.prod(x ** j for x, j in zip(xv, e)), a) for e, a in terms.items())
    check(lhs == rhs, "independent exact specialization of all Fourier terms")
    return len(terms)


def lift(p, n):
    # A^p=a I, det(A)^p=a^n.  bp+cn=1 implies a=(a^b det(A)^c)^p.
    c = pow(n, -1, p)
    b = (1 - c * n) // p
    return b, c


def geom_bound(e, r):
    # Positive genus: e >= r, [B:k]*r >= m. Genus zero: r divides 2.
    return (e >= r, 2 % r == 0)


def matrix_examples():
    def prod(a, b):
        cols = tuple(zip(*b))
        return tuple(tuple(isum(mul(x, y) for x, y in zip(row, col)) for col in cols) for row in a)

    def mpow(a, n):
        d = len(a)
        z = tuple(tuple(I if i == j else O for j in range(d)) for i in range(d))
        for _ in range(n):
            z = prod(z, a)
        return z

    a = isum(zz(i) for i in (1, 2, 4))
    b = isum(zz(i) for i in (3, 5, 6))
    cm = ((O, O, I), (I, O, scale(-1, b)), (O, I, a))
    ident = mpow(cm, 0)
    scaled = tuple(tuple(scale(3, x) for x in row) for row in cm)
    seventh = tuple(tuple(scale(2187, x) for x in row) for row in ident)
    check(mpow(cm, 7) == ident and cm != ident, "cubic companion order seven")
    check(mpow(scaled, 7) == seventh, "scalar projective lift seventh power")
    # det(3*cm)=27. Test the rational scalar without negative powers or division.
    u, v = lift(7, 3)
    check(u == -2 and v == 5 and 27 ** v == 3 * 2187 ** (-u), "explicit scalar normalization")
    trace = plus(zz(1), zz(6))
    plane = ((O, scalar(-1)), (I, trace))
    check(mpow(plane, 7) == mpow(plane, 0), "trace-field upper representation")
    for j in range(1, 7):
        m = mpow(plane, j)
        check(m[0][1] != O or m[1][0] != O or m[0][0] != m[1][1], "nontrivial projective action")


def linear_checks():
    count = 0
    for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43):
        for n in range(1, p):
            b, c = lift(p, n)
            check(b * p + c * n == 1, "determinant Bezout identity")
        # Subgroups directly by powers of elements, avoiding assumptions about a chosen generator.
        hs = {frozenset(pow(a, j, p) for j in range(p - 1)) for a in range(1, p)}
        for h in hs:
            m = len(h)
            for u in range(1, p):
                orb = {(u * v) % p for v in h}
                check(len(orb) == m, "free nonzero characters")
            traces = {tuple(sorted((x, (-x) % p))) for x in h}
            target = m // 2 if (-1) % p in h else m
            check(len(traces) == target, "cyclotomic trace degree")
            for a in hs:
                if not a.issubset(h):
                    continue
                r = len(a)
                # [B:k] is a positive multiple of this index; taking its minimum is worst.
                s = m // r
                for e in range(1, p):
                    pos, zero = geom_bound(e, r)
                    check(pos == (r <= e), "positive genus section threshold")
                    check(zero == (r in (1, 2)), "conic character constraint")
                    if pos or zero:
                        check(s * e >= target, "constant tower lower bound")
                count += 1
    for vals in itertools.combinations(range(7), 2):
        # A rational projective two-dimensional spectrum would have a Galois-stable ratio up to swap.
        a, b = vals
        check((2 * (a - b)) % 7 not in ((a - b) % 7, (b - a) % 7), "quadratic impossible")
    check(not any((i + 2) % 7 == i for i in range(7)), "seven-cycle has no short invariant orbit")
    return count


def run():
    cyclotomic()
    cover()
    canonical()
    tt = generic()
    matrix_examples()
    cc = linear_checks()
    print("Phi7 exact; two cubic factors; period discriminant -7; trace degree 3.")
    print("Triangle descent order 3; deck order 7; commuting lifts; genus 3; H0 weights 1,2,4.")
    print("Generic Kummer polynomial: %d monomials; finite constant-subgroup checks: %d." % (tt, cc))
    print("Finite identities only. The universal linear-series obstruction is proved in the manuscript.")


MUTATIONS = (
    ("conv", "w[(i + j) % 7]", "w[(i - j) % 7]"),
    ("reduce", "w[i] - w[6]", "w[i] + w[6]"),
    ("power", "range(n):\n        b = mul", "range(n + 1):\n        b = mul"),
    ("z6", "return (-1,) * 6", "return (1,) * 6"),
    ("galois", "zz(v * i)", "zz(v + i)"),
    ("orbit", "for h in (1, 2, 4)", "for h in (1, 3, 4)"),
    ("convolution", "mul(x, y))", "plus(x, y))"),
    ("period", "scale(2, a))", "scale(3, a))"),
    ("trace", "plus(zz(1), zz(-1))", "plus(zz(1), zz(-2))"),
    ("branch", "W = (1, 4, 2)", "W = (1, 2, 4)"),
    ("points", "ROOTS = (1, 2, 4)", "ROOTS = (1, 4, 2)"),
    ("equation", "I), w))", "I), w + 1))"),
    ("reduce-y", "b + q * W[0]", "b - q * W[0]"),
    ("deck", "a + j, j, b", "a - j, j, b"),
    ("semilinear", "2 * a, 2 * j", "a, 2 * j"),
    ("cocycle", "d, b - j, c", "d, b + j, c"),
    ("CW", "r // 7 - 1", "r // 7 + 1"),
    ("RH", "r * (p - 1)", "r * (p + 1)"),
    ("quotient", "2 * b - 2", "b - 2"),
    ("valuations", "7 * a + 6 - j * w", "7 * a + 5 - j * w"),
    ("infinity", "j - 2 - sum(t)", "j - 1 - sum(t)"),
    ("canonical", "eig.append((-j) % 7)", "eig.append(j % 7)"),
    ("cotangent", "pow(w, -1, 7)", "pow(w, 1, 7)"),
    ("coordinate", "c[-1:] + c[:-1]", "c[1:] + c[:1]"),
    ("Fourier", "tuple(zz(-i) for i", "tuple(zz(i) for i"),
    ("mixed", "zz(-sum(i * a", "zz(sum(i * a"),
    ("factorial", "t = math.factorial(7)", "t = math.factorial(6)"),
    ("lifting", "(1 - c * n) // p", "(1 + c * n) // p"),
    ("conic", "2 % r == 0", "3 % r == 0"),
    ("sections", "return (e >= r,", "return (e > r,"),
    ("tower", "s = m // r", "s = 1"),
    ("companion", "(I, O, scale(-1, b))", "(I, O, b)"),
    ("trace-matrix", "(O, scalar(-1))", "(O, scalar(1))"),
    ("projective-scalar", "tuple(scale(3, x) for x in row)", "tuple(scale(2, x) for x in row)"),
)


def mutate():
    src = Path(__file__).read_text(encoding="ascii")
    head, sep, tail = src.partition("\nMUTATIONS = (")
    check(bool(sep), "mutation boundary")
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    survives = []
    bad = []
    with tempfile.TemporaryDirectory(prefix="cyclic-linear-series-") as folder:
        for tag, a, b in MUTATIONS:
            check(head.count(a) == 1, "mutation anchor " + tag)
            sub = head.replace(a, b, 1) + sep + tail
            ast.parse(sub)
            path = Path(folder, tag + ".py")
            path.write_bytes(sub.encode("ascii"))
            p = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True, timeout=25)
            if p.returncode == 0:
                survives.append(tag)
            elif p.returncode != 3 or not p.stderr.startswith(b"FAIL: "):
                bad.append(tag)
    check(not (survives or bad), "survivors=%s invalid=%s" % (survives, bad))
    n = len(MUTATIONS)
    print("Physical semantic mutants=%d, killed=%d, survivors=0, invalid=0." % (n, n))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", errors="strict", newline="\n")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mutate", action="store_true")
    args = ap.parse_args()
    try:
        run()
        if args.mutate:
            mutate()
    except ValueError as err:
        print("FAIL: " + str(err), file=sys.stderr)
        return 3
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
