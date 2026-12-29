"""Independent integer polynomial certificates. No external packages or data."""
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F


class Failure(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise Failure(label)


class Poly(dict):
    """Sorted strings are monomials; an empty string is the constant monomial."""
    def __init__(self, obj=0):
        if isinstance(obj, (int, F)):
            obj = {"": obj}
        if isinstance(obj, str):
            obj = {obj: 1}
        super().__init__((k, v) for k, v in obj.items() if v)

    def __add__(self, other):
        a = dict(self)
        for k, v in Poly(other).items():
            a[k] = a.get(k, 0) + v
        return Poly(a)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __rsub__(self, other):
        return Poly(other) + (-self)

    def __mul__(self, other):
        b = Poly(other)
        a = {}
        for u, c in self.items():
            for v, d in b.items():
                key = "".join(sorted(u + v))
                a[key] = a.get(key, 0) + c * d
        return Poly(a)

    __rmul__ = __mul__

    def __pow__(self, n):
        a = Poly(1)
        for _ in range(n):
            a *= self
        return a


def rem(f, symbol, degree, repl):
    # Monic rewriting; each replacement has strictly smaller symbol-degree.
    out = Poly(f)
    while any(m.count(symbol) >= degree for m in out):
        low = {}
        high = {}
        for m, c in out.items():
            if m.count(symbol) < degree:
                low[m] = c
            else:
                high[m.replace(symbol, "", degree)] = c
        out = Poly(low) + Poly(high) * repl
    return out


def cut(f, a, b, u, v, parity=False):
    return Poly({m: c % 2 if parity else c for m, c in f.items() if m.count(a) < u and m.count(b) < v})


def variables(s):
    return tuple(map(Poly, s))


def branches():
    x, z, r, k = variables("xzrk")

    def cub(f):
        return rem(rem(f, "r", 2, 3), "z", 2, -z - 1)

    def octa(f):
        return rem(f, "k", 4, -1)

    c = [3 * z ** j for j in range(3)]
    prod = (x + c[0]) * (x + c[1]) * (x + c[2])
    ck(cub(prod) == x ** 3 + 27, "cubic-factors")
    ck(cub(c[1] + c[2] - 2 * c[0]) == Poly(-9), "cubic-sum")
    for i in range(3):
        for j in range(i + 1, 3):
            normalized = (c[j] - c[i]) * r * F(1, 9)
            ck(cub(normalized * r ** 3 - c[j] + c[i]) == Poly(), "cubic-normalization")
            # Squared normalized difference is a signed cube root of unity.
            ck(cub(normalized ** 6) == Poly(-1), "cubic-valuation")
    dsum = cub((c[1] + c[2] - 2 * c[0]) * r * F(1, 9))
    ck(dsum == -r, "normalized-sum")
    iunit = k ** 2
    w = [2 * k * iunit ** j for j in range(4)]
    prod = Poly(1)
    for a in w:
        prod = octa(prod * (x + a))
    ck(prod == x ** 4 + 16, "quartic-factors")
    for i in range(4):
        for j in range(i + 1, 4):
            near = (j - i) % 2 == 0
            d = octa(w[j] - w[i])
            if near:
                ck(octa(d + 4 * k * iunit ** i) == Poly(), "quartic-opposite")
            # Fourth power is 2^(4v) times a unit, certified by its eighth power.
            exp = 8 if near else 6
            ck(octa(d ** 32) == Poly(2 ** (8 * exp)), "quartic-valuations")


def cubic_equations():
    t, b, c, r = variables("tbcr")
    u = b + c

    def nf(f):
        return rem(f, "r", 2, 3)

    di = lambda a: a ** 3 + r * t * a ** 2 + t ** 2 * a
    ck(nf((t + r * b) ** 3 - t ** 3 - r ** 3 * di(b)) == Poly(), "branch-equation")
    v = -1 - t * (b ** 2 + c ** 2) + r * b * c * u
    # Difference is the sum of the defining relations, because d1+d2=-rho.
    ck(not nf(u ** 3 + t ** 2 * u - r * v - di(b) - di(c) - r), "summed-relation")
    z = t * (t + r * b) * (t + r * c)
    ck(cut(z, "t", "r", 3, 2) == r * t ** 2 * u, "first-colon-input")
    ck(cut(v, "t", "r", 1, 1) == Poly(-1), "unit-residue")


def cubic_recursion():
    t, h, e, f, b, a, c, d = variables("thefbacd")
    p = e * h ** 3 + f * t ** 2 * h
    proj = lambda g: cut(g, "t", "h", 3, 6)
    tp2 = t * p ** 2
    expanded = e ** 2 * t * h ** 6 + 2 * e * f * t ** 3 * h ** 4 + f ** 2 * t ** 5 * h ** 2
    ck(tp2 == expanded and not proj(tp2), "squared-error")
    # Normalize root-of-unity factors once. beta is arbitrary, like the other error coefficients.
    b2 = h + p ** 2 * d - b
    first = t + p * b + p ** 2 * a
    second = t + p * b2 + p ** 2 * c
    surviving = proj(t * first * second)
    ck(surviving == e * t ** 2 * h ** 4, "unit-leading-monomial")
    ck(not proj(surviving ** 2), "double-digit")
    key = next(iter(surviving))
    i, j = key.count("t"), key.count("h")
    # Exhaust every monomial INSIDE the rectangle and compare the colon's staircase.
    for a in range(3):
        for b in range(6):
            outside = a + i >= 3 or b + j >= 6
            ck(outside == (a >= 1 or b >= 2), "next-rectangle")
    s = F(0)
    for n in range(1, 51):
        step = F(1, 3 ** n)
        prev, s = s, s + step
        upper = (1 + prev + 2 * step) * F(1, 3)
        lower = (1 + s) * F(1, 3)
        ck(F(1, 2) - lower == F(1, 2 * 3 ** (n + 1)), "lower-bracket")
        ck(upper - F(1, 2) == F(1, 2 * 3 ** (n + 1)), "upper-bracket")


def order(n, p):
    v = 0
    while n and n % p == 0:
        n //= p
        v += 1
    return v


def binomial_test():
    total = 0
    for p in (2, 3, 5):
        for e in range(1, 6):
            q = p ** e
            b = 1
            for i in range(1, q):
                b = b * (q + 1 - i) // i
                k = e - order(i, p)
                ck(order(b, p) == k, "binomial-orders")
                ck(i * p ** k >= q, "index-bound")
                ck(k * (p - 1) * q >= p * (q - i), "root-exponent")
                total += 1
    ck(total == 4315, "grid-size")
    return total


def quartic_products():
    t, l, a, b, c = variables("tlabc")
    branch = t * (t + l ** 4 * b) * (t + l ** 3 * a) * (t + l ** 3 * a + l ** 4 * c)
    rows = []
    f = Poly(1)
    for m in range(1, 13):
        f *= branch
        # Independent direct selection check, tracking minimal lambda weight before taking parity.
        for j in range(3 * m + 1):
            coeff = f.get("".join(sorted("t" * (4 * m - j) + "l" * (3 * j) + "a" * j)), 0)
            ck(coeff == math.comb(2 * m, j), "minimum-cost")
        for word in f:
            j = 4 * m - word.count("t")
            ck(word.count("l") == 3 * j + word.count("b") + word.count("c"), "extra-cost")
        for q in (4, 8, 16, 32):
            if not q <= 4 * m or 8 * m > 3 * q:
                continue
            # 2=lambda^(2Q) vanishes in both quotients, so coefficient parity is exact.
            raw = cut(f, "t", "l", q, 2 * q, True)
            edge = 8 * m == 3 * q
            ck(bool(raw) != edge, "full-rectangle")
            j = q // 2
            h, k = 4 * m - j, 3 * j
            # At equality h=Q; the isolating ideal is then NOT a quotient of the original.
            if not edge:
                small = cut(f, "t", "l", h + 1, k + 1, True)
                ck(small == t ** h * l ** k * a ** j, "isolating-rectangle")
                ck(0 <= h < q and k < 2 * q and math.comb(2 * m, j) % 2 == 1, "lucas-bit")
            else:
                # Also expand in the second rectangle at equality, without claiming containment of ideals.
                small = cut(f, "t", "l", h + 1, k + 1, True)
                ck(small == t ** h * l ** k * a ** j, "endpoint-rectangle")
            if (q, m) == (8, 3):
                key = "".join(sorted("t" * 7 + "l" * 15 + "a" * 5))
                ck(f.get(key) == 6 and not raw, "boundary-six")
            rows.append((q, m, len(raw), len(small)))
    ck(len(rows) == 11, "quartic-grid")
    return sorted(rows)


def comparison():
    y, x = variables("yx")
    for p, d in ((3, 3), (2, 4)):
        ck(not Poly({m: c % p for m, c in ((x + y) ** d - x ** d - y ** d).items()}), "frobenius")
        for e in range(1, 12):
            q = p ** e
            last = (q - 1) // d
            ck(d * last < q <= d * (last + 1), "frobenius-cutoff")
            ck(F(0) < F(1, d) - F(last, q) <= F(1, q), "frobenius-limit")
    a, b, u = variables("abu")
    col0 = a + b * u
    col1 = rem(col0 * u, "u", 2, 2)
    ck(col1 == 2 * b + a * u, "quadratic-basis")
    projected = cut(col0, "u", "x", 1, 1)
    diag1 = Poly({m.replace("u", "", 1): c for m, c in col1.items() if "u" in m})
    ck(projected == a and projected + diag1 == 2 * a, "trace-projection")


def verify():
    branches()
    cubic_equations()
    cubic_recursion()
    count = binomial_test()
    rows = quartic_products()
    comparison()
    return count, rows


# Mutation catalogue. Only code above this marker is patched.
CHANGES = [
    ("c = [3 * z ** j", "c = [2 * z ** j", "cubic-factors"),
    ("- 2 * c[0]) == Poly(-9)", "- c[0]) == Poly(-9)", "cubic-sum"),
    ("normalized = (c[j] - c[i]) * r * F(1, 9)", "normalized = (c[j] - c[i]) * r * F(1, 3)",
     "cubic-normalization"),
    ("normalized ** 6", "normalized ** 2", "cubic-valuation"),
    ("dsum == -r", "dsum == r", "normalized-sum"),
    ("iunit = k ** 2", "iunit = k ** 4", "quartic-factors"),
    ("d + 4 * k * iunit ** i", "d - 4 * k * iunit ** i", "quartic-opposite"),
    ("exp = 8 if near else 6", "exp = 8 if near else 5", "quartic-valuations"),
    ("a ** 3 + r * t * a ** 2", "a ** 3 - r * t * a ** 2", "branch-equation"),
    ("+ r * b * c * u", "- r * b * c * u", "summed-relation"),
    ("z = t * (t + r * b)", "z = (t + r * b)", "first-colon-input"),
    ("e * h ** 3 + f * t ** 2 * h", "e * h ** 2 + f * t ** 2 * h", "squared-error"),
    ("2 * e * f * t ** 3", "3 * e * f * t ** 3", "squared-error"),
    ("b2 = h + p ** 2 * d - b", "b2 = h + p ** 2 * d + b", "unit-leading-monomial"),
    ("second = t + p * b2", "second = t - p * b2", "unit-leading-monomial"),
    ("proj(t * first * second)", "proj(first * second)", "unit-leading-monomial"),
    ("not proj(surviving ** 2)", "not proj(surviving ** 1)", "double-digit"),
    ("a + i >= 3 or b + j >= 6", "a + i > 3 or b + j >= 6", "next-rectangle"),
    ("prev, s = s, s + step", "prev, s = s, s + 2 * step", "lower-bracket"),
    ("(1 + prev + 2 * step)", "(1 + prev + step)", "upper-bracket"),
    ("k = e - order(i, p)", "k = e + order(i, p)", "binomial-orders"),
    ("i * p ** k >= q", "i * p ** k > q", "index-bound"),
    ("p * (q - i)", "p * (q + 1 - i)", "root-exponent"),
    ("* (t + l ** 3 * a) *", "* (t + l ** 4 * a) *", "minimum-cost"),
    ("+ l ** 4 * c)", "+ l ** 5 * c)", "extra-cost"),
    ('cut(f, "t", "l", q, 2 * q, True)', 'cut(f, "t", "l", q, 2 * q, False)', "full-rectangle"),
    ("h, k = 4 * m - j, 3 * j", "h, k = 4 * m - j, 3 * j + 1", "isolating-rectangle"),
    ("ck(f.get(key) == 6", "ck(f.get(key) == 5", "boundary-six"),
    ("last = (q - 1) // d", "last = q // d", "frobenius-cutoff"),
    ('rem(col0 * u, "u", 2, 2)', 'rem(col0 * u, "u", 2, 3)', "quadratic-basis"),
    ("projected + diag1 == 2 * a", "projected + diag1 == a", "trace-projection"),
]


def flags():
    return (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)


def mutate():
    with open(__file__, "r", encoding="ascii", newline="") as stream:
        source = stream.read()
    before, sep, after = source.partition("# Mutation catalogue.")
    ck(bool(sep), "catalogue")
    b, s, o = flags()
    inherited = (["-B"] if b else []) + (["-S"] if s else []) + (["-" + "O" * o] if o else [])
    with tempfile.TemporaryDirectory(prefix="rectangle-check-") as tmp:
        for ix, (old, new, reason) in enumerate(CHANGES):
            ck(before.count(old) == 1 and "\n" not in old + new, "unique-mutation-" + str(ix))
            script = os.path.join(tmp, "variant_%02d.py" % ix)
            with open(script, "w", encoding="ascii", newline="\n") as out:
                out.write(before.replace(old, new) + sep + after)
            run = subprocess.run([sys.executable] + inherited + [script, "--child", "%d,%d,%d" % flags()],
                                 capture_output=True, timeout=120, check=False)
            expected = ("MATH_FAIL:" + reason + "\n").encode("ascii")
            ck(run.returncode == 23 and run.stdout == expected and not run.stderr,
               "mutant-%02d:%s:%r" % (ix, reason, (run.returncode, run.stdout, run.stderr)))
    print("single-line math mutants=%d killed=%d survivors=0" % (len(CHANGES), len(CHANGES)))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", errors="strict", newline="\n")
    args = sys.argv[1:]
    if args[:1] == ["--child"]:
        if args[1:] != ["%d,%d,%d" % flags()]:
            return 47
    elif args not in ([], ["--mutate"]):
        return 48
    try:
        if args == ["--mutate"]:
            mutate()
        else:
            n, rows = verify()
            print("algebra/recursion/Frobenius/trace: PASS; binomial inequalities=%d" % n)
            print("Q,m,full support,isolating support:", rows)
    except Failure as err:
        print("MATH_FAIL:" + str(err))
        return 23
    return 0


if __name__ == "__main__":
    sys.exit(main())
