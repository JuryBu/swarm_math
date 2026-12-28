"""Independent exact rational-function checks. Run with CPython 3.9, -B -S, optionally -O."""
import ast
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def check(ok, message):
    if not ok:
        raise Failure(message)


def poly(seq):
    a = list(map(Q, seq))
    while a and not a[-1]:
        a.pop()
    return tuple(a)


def plus(a, b):
    return poly(x + y for x, y in itertools.zip_longest(a, b, fillvalue=0))  # m01


def times(a, b):
    v = [Q(0)] * (len(a) + len(b))
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            v[i + j] += x * y  # m02
    return poly(v)


def evaluate(a, t):
    s = Q(0)
    for x in reversed(a):
        s = t * s + x  # m03
    return s


def factor(i):
    return poly((i, 1))  # m04


def synthetic(a, n):
    # Horner quotient and remainder at the root -n.
    v = []
    carry = Q(0)
    for c in reversed(a):
        v.append(carry)
        carry = c - n * carry  # m05
    return poly(reversed(v)), carry


def make(p=(), residues=()):
    a = {}
    for i, c in residues:
        a[i] = a.get(i, Q(0)) + c  # m06
    return poly(p), tuple(sorted((i, Q(c)) for i, c in a.items() if c))


def add(f, g):
    return make(plus(f[0], g[0]), f[1] + g[1])


def scale(f, c):
    return make((c * x for x in f[0]), ((i, c * x) for i, x in f[1]))


def pole(i):
    return make((), ((i, 1),))


def combine(f):
    # Common-denominator representation independent of cancellation in dilate and lift.
    a, b = f[0], poly((1,))
    for i, c in f[1]:
        a = plus(times(a, factor(i)), times((c,), b))  # m07
        b = times(b, factor(i))
    return a, b


def dilate(f, n):
    c = sum((h for i, h in f[1]), Q(0))  # m08
    r = ((i, (n - i) * h) for i, h in f[1])  # m09
    return make(plus(times(f[0], factor(n)), (c,)), r)


def lift(f, n):
    # Solve (T+n)g=f. A nonzero residue at -n requires a double pole.
    if any(i == n for i, c in f[1]):  # m10
        return None
    q, rem = synthetic(f[0], n)
    r = [(i, c * Q(1, n - i)) for i, c in f[1]]  # m11
    new = rem - sum((c for i, c in r), Q(0))  # m12
    return make(q, r + [(n, new)])


def valuation(p, n):
    if not p:
        raise ValueError("zero polynomial")
    k = 0
    while len(p) > 1 and evaluate(p, -n) == 0:
        p, rem = synthetic(p, n)
        check(rem == 0, "valuation remainder")
        k += 1  # m13
    return k


def order(pair, n):
    return valuation(pair[0], n) - valuation(pair[1], n)  # m14


def lin_div(f, z, n):
    q, r = divmod(z, n)
    return scale(f, Q(1, n)), q, r  # m15


def divisible(z, n):
    return z % n == 0  # m16


def image(f, z, n):
    return dilate(f, n), z  # m17


def interval(p, lo, hi):
    low = high = Q(0)
    for c in reversed(p):
        products = (low * lo, low * hi, high * lo, high * hi)
        low = min(products) + c  # m18
        high = max(products) + c  # m19
    return low, high


def ebounds():
    # e lies in [S_k, S_k+1/(k*k!)] strictly for k>=2, by a geometric tail bound.
    s, term = Q(2), Q(1)
    for k in itertools.count(2):
        term *= Q(1, k)
        s += term
        yield s, s + term * Q(1, k)  # m20


def sign(x):
    return (x > 0) - (x < 0)  # m21


def at_e(f):
    a, b = combine(f)
    # b is monic with only negative roots on this representation.
    if not a:
        return 0
    for lo, hi in ebounds():
        l, h = interval(a, lo, hi)
        if l > 0:
            return 1
        if h < 0:
            return -1
    raise Failure("unreachable")


def lex(f, z):
    return at_e(f) or sign(z)  # m22


def floor_order(indices, n):
    return -int(n in indices)  # m23


def unit_site(scalar, n):
    return order(scalar, n) == 0  # m24


def rational_value(f, t):
    a, b = combine(f)
    den = evaluate(b, t)
    return evaluate(a, t) * Q(den.denominator, den.numerator)  # m25


def checks():
    one, zero = make((1,)), make()
    check(plus((1, 2), (3,)) == (4, 2), "polynomial sum")
    check(times((2, 3), (1, 1)) == (2, 5, 3), "convolution")
    check(evaluate((3, 2), 5) == 13, "Horner")
    check(factor(4) == (4, 1), "monic factor")
    check(synthetic((3, 4, 2), 3) == ((-2, 2), 9), "division remainder")
    check(make((), ((2, 5), (2, -3))) == ((), ((2, 2),)), "merge residues")
    check(combine(pole(3)) == ((1,), (3, 1)), "common denominator")
    check(dilate(pole(5), 5) == one, "cancel fresh pole")
    check(dilate(pole(5), 3) == make((1,), ((5, -2),)), "off-site residue")
    check(lift(pole(2), 2) is None, "reject double pole")
    check(lift(pole(2), 3) == make((), ((2, 1), (3, -1))), "resolvent difference")
    check(lift(make((4, 1)), 3) == make((1,), ((3, 1),)), "constant residue")
    check(valuation((4, 4, 1), 2) == 2, "double zero")
    check(order(((1,), (2, 1)), 2) == -1, "simple pole order")
    check(lin_div(one, -5, 3) == (make((Q(1, 3),)), -2, 1), "signed Euclidean division")
    check(divisible(-6, 3) and not divisible(-5, 3), "residue predicate")
    check(image(one, -7, 3) == (make((3, 1)), -7), "image keeps integer")
    check(interval((-1, 2, -1), Q(2), Q(3)) == (-4, -1), "signed interval")
    check(next(ebounds()) == (Q(5, 2), Q(11, 4)), "tail enclosure")
    check(sign(-7) == -1 and sign(0) == 0 and sign(7) == 1, "integer sign")
    check(lex(one, -7) == 1 and lex(zero, -7) == -1, "lexicographic precedence")
    check(floor_order({1, 3}, 1) == -1 and floor_order({1, 3}, 4) == 0, "height bounds")
    sc = ((2, 1), (3, 1))
    check(unit_site(sc, 4) and not unit_site(sc, 3), "unit support")
    check(rational_value(pole(1), Q(3, 2)) == Q(2, 5), "specialization")
    # Near cancellation requires actual refinement; no machine-real operations.
    check(at_e(make((-271828, 100000))) == 1 and at_e(make((-271829, 100000))) == -1, "narrow cuts")
    family = [make(p, ((2, c), (5, d))) for p in [(), (3,), (-1, 0, 2)]
              for c, d in itertools.product([Q(-2, 3), Q(0), Q(3, 2)], repeat=2)]
    tests = 0
    for f in family:
        for n in (2, 3, 5, 7):
            a, b = combine(f)
            g = dilate(f, n)
            h, k = combine(g)
            check(times(h, b) == times(times(a, factor(n)), k), "cross-product identity")
            check(lift(g, n) == f, "image left inverse")
            inv = lift(f, n)
            check((inv is None) == (n in dict(f[1])), "kernel characterization")
            if inv is not None:
                check(dilate(inv, n) == f, "image right inverse")
            check(lift(one, n) == pole(n), "scale in image")
            check(lift(pole(n), n) is None, "strict image")
            for z in (-9, -1, 0, 1, 11):
                v, q, r = lin_div(f, z, n)
                check(scale(v, n) == f and q * n + r == z and 0 <= r < n, "reconstruction")
                check(divisible(z, n) == (r == 0), "divisibility equivalence")
                gi, zi = image(f, z, n)
                check(lex(gi, zi) == lex(f, z), "sign reflection")
                for m in range(2, 6):
                    check(divisible(z, m) == divisible(zi, m), "congruence reflection")
            tests += 1
    for f, g in itertools.product(family[::3], family[1::3]):
        n = 3
        check(dilate(add(f, g), n) == add(dilate(f, n), dilate(g, n)), "homomorphism")
        d = add(f, scale(g, -1))
        for z in (-2, 0, 2):
            check(lex(d, z) == lex(dilate(d, n), z), "binary lex order")
    check(image(zero, 1, 3) == (zero, 1) and image(zero, 0, 3) == (zero, 0), "language constants")
    # Min profile of a basis, both before and after a rational rescaling with a double zero.
    den = times(factor(4), factor(6))
    num = times(factor(2), factor(2))
    scalar = num, den
    inds = {1, 2, 5, 8}
    basis = [one, make((0, 1))] + [pole(n) for n in sorted(inds)]
    for n in range(1, 12):
        pr = [combine(f) for f in basis]
        before = min(order(x, n) for x in pr)
        after = min(order((times(a, num), times(b, den)), n) for a, b in pr)
        check(before == floor_order(inds, n) and after == before + order(scalar, n), "valuation transport")
        check(unit_site(scalar, n) == (n not in {2, 4, 6}), "finite exception support")
    # Example of a finite allowed discrepancy, and an infinite discrepancy with explicit tail witness.
    i = {2, 5, 8}
    j = {3, 5, 8}
    for n in range(1, 15):
        check(floor_order(i, n) + order(sc, n) == floor_order(j, n), "finite symmetric difference")
    for k in range(1, 40):
        n = 2 * (k + 8)
        min_even = -int(n % 2 == 0)
        min_odd = -int(n % 2 == 1)
        check(unit_site(scalar, n) and min_even + order(scalar, n) != min_odd, "even-odd tail witness")
    # Strict rational cuts omit the equality case at the anchor and work for arbitrary integer fibres.
    for v in (Q(-2, 3), Q(0), Q(5, 2)):
        for m, n in itertools.product(range(-4, 6), range(1, 5)):
            d = n * v - m
            for z in (-100, -1, 0, 7, 100):
                check(lex(make((d,)), n * z) == (sign(d) or sign(z)), "rational cut boundary")
                if d:
                    check(lex(make((d,)), n * z) == sign(d), "strict cut ignores fibre")
    for z, w in itertools.permutations(range(-6, 7), 2):
        n = abs(z - w) + 1
        check(z % n != w % n, "separating congruence")
    # Unbounded powers ACTUALLY give preimages of every monomial at the selected pole.
    for k in range(1, 9):
        d = poly((1,))
        for unused in range(k):
            d = times(d, factor(3))
        pre_den = times(d, factor(3))
        check(order(((1,), pre_den), 3) == -k - 1, "unbounded pole order")
        check(times(factor(3), d) == pre_den, "higher pole maps back")
    # At a positive rational the evaluation map has a kernel; the image is Q and the multiplier is a unit.
    t = Q(3, 2)
    check(make((-3, 2)) != zero and rational_value(make((-3, 2)), t) == 0, "lost injectivity")
    for f in family:
        value = rational_value(f, t)
        pre = make((value * Q(2, 9),))
        check(rational_value(dilate(pre, 3), t) == value, "rational scale onto")
    return tests


def mutations():
    return [
        ("x + y", "x - y"), ("+= x * y", "-= x * y"), ("t * s + x", "t * s - x"),
        ("(i, 1)", "(i, 2)"), ("c - n * carry", "c + n * carry"), ("Q(0)) + c", "Q(0)) - c"),
        ("times((c,), b)", "times((-c,), b)"), ("h for i, h", "-h for i, h"), ("n - i", "i - n"),
        ("i == n", "i <= n"), ("Q(1, n - i)", "Q(-1, n - i)"), ("rem - sum", "rem + sum"),
        ("k += 1", "k += 2"), (" - valuation", " + valuation"), ("Q(1, n)", "Q(n, 1)"),
        ("== 0", "!= 0"), ("n), z", "n), -z"), ("min(products)", "max(products)"),
        ("max(products)", "min(products)"), ("Q(1, k)", "Q(2, k)"), (" - (x < 0)", " + (x < 0)"),
        ("at_e(f) or sign(z)", "sign(z) or at_e(f)"), ("-int(", "int("), ("== 0", "!= 0"),
        ("den.denominator, den.numerator", "den.numerator, den.denominator"),
    ]


def selftest():
    path = Path(sys.argv[0]).resolve()
    raw = path.read_bytes()
    src = raw.decode("ascii")
    lines = src.splitlines(keepends=True)
    check(raw.endswith(b"\n") and b"\r" not in raw, "line endings")
    check(all(len(s.rstrip("\n")) <= 115 for s in lines), "line width")
    check(not any(type(node).__name__ in ("Div", "Assert") for node in ast.walk(ast.parse(src))), "syntax")
    trials = checks()
    args = [sys.executable, "-B", "-S"]
    expected = b"OK exact checks\n"
    for flags in ([], ["-O"]):
        cp = subprocess.run(args + flags + [str(path), "--check"], capture_output=True, timeout=30)
        check((cp.returncode, cp.stdout, cp.stderr) == (0, expected, b""), "baseline in child")
    edits = mutations()
    seen = set()
    with tempfile.TemporaryDirectory() as d:
        for j, (old, new) in enumerate(edits, 1):
            marker = "# m%02d" % j
            indices = [k for k, line in enumerate(lines) if line.rstrip().endswith(marker)]
            check(len(indices) == 1, "mutation target")
            k = indices[0]
            check(k not in seen and lines[k].count(old) == 1, "unique physical edit " + marker)
            seen.add(k)
            changed = lines.copy()
            changed[k] = lines[k].replace(old, new)
            data = "".join(changed).encode("ascii")
            altered = Path(d).joinpath("case%02d.py" % j)
            altered.write_bytes(data)
            check(altered.read_bytes() == data and changed[k] != lines[k], "on-disk mutation")
            for flags in ([], ["-O"]):
                cp = subprocess.run(args + flags + [str(altered), "--check"], capture_output=True, timeout=30)
                check(cp.returncode == 1 and cp.stderr == b"" and cp.stdout.startswith(b"REFUSED: "),
                      "not a mathematical rejection: %s %r %r" % (marker, cp.stdout, cp.stderr))
    print("OK: %d exact dilation fixtures; order, Euclidean residues, valuations, negative controls" % trials)
    print("OK: %d independent one-line mutants rejected in both modes; child baselines identical" % len(edits))


def main():
    if sys.argv[1:] == ["--check"]:
        checks()
        print("OK exact checks")
    elif not sys.argv[1:]:
        selftest()
    else:
        raise Failure("unexpected arguments")


if __name__ == "__main__":
    try:
        main()
    except Failure as error:
        print("REFUSED: " + str(error))
        sys.exit(1)
