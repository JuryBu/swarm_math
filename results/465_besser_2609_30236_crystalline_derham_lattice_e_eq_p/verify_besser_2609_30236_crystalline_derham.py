"""Exact arithmetic checks for one-form transport. No computer proof of cohomological comparison."""
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def vp(n, p):
    n = abs(n)
    if not n:
        raise ValueError("valuation of zero")
    r = 0
    while n % p == 0:
        r += 1
        n //= p
    return r


def loss(p, e):
    a, power, worst = 1, p, 0
    while True:
        worst = max(worst, e * a - power)
        if power * (p - 1) >= e:
            return worst
        power *= p
        a += 1


def expval(n, p, e):
    return n - e * vp(n, p)


def legendre(n, p):
    out = 0
    while n >= p:
        n //= p
        out += n
    return out


def residue(x, p, n):
    mod = p ** n
    a = Q(x)
    return a.numerator * pow(a.denominator, -1, mod) % mod


class Ring:
    """Exact rational polynomials modulo U^e-p; pi-adic reduction performed only on final results."""

    def __init__(self, p, e):
        self.p, self.e = p, e
        self.one = self.scalar(1)
        self.zero = self.scalar(0)
        self.pi = (0, 1) + (0,) * (e - 2)

    def scalar(self, a):
        return (a,) + (0,) * (self.e - 1)

    def plus(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def scale(self, c, a):
        return tuple(c * x for x in a)

    def sub(self, a, b):
        return self.plus(a, self.scale(-1, b))

    def prod(self, a, b):
        ret = [0] * self.e
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                q, r = divmod(i + j, self.e)
                ret[r] += x * y * self.p ** q
        return tuple(ret)

    def power(self, x, n):
        ans = self.one
        while n:
            if n & 1:
                ans = self.prod(ans, x)
            x = self.prod(x, x)
            n //= 2
        return ans

    def val(self, x):
        terms = [self.e * (vp(Q(a).numerator, self.p) - vp(Q(a).denominator, self.p)) + j
                 for j, a in enumerate(x) if a]
        return min(terms) if terms else None

    def trunc(self, x, k):
        # Coefficient j is modulo p^ceil((k-j)/e); integral elements only.
        return tuple(residue(a, self.p, max(0, (k - j + self.e - 1) // self.e))
                     for j, a in enumerate(x))

    def value(self, coeff, x):
        val = self.zero
        for c in reversed(coeff):
            val = self.plus(self.prod(val, x), self.scalar(c))
        return val

    def segment(self, w, a, b):
        # Taylor coefficients from the binomial theorem, not a primitive evaluation.
        delta = self.sub(b, a)
        val = self.zero
        for j, c in enumerate(w):
            for k in range(j + 1):
                head = self.power(a, j - k)
                step = self.power(delta, k + 1)
                factor = Q(c * comb(j, k), k + 1)
                val = self.plus(val, self.scale(factor, self.prod(head, step)))
        return val

    def edge(self, w_j, b_ij, start, finish):
        return self.plus(self.value(b_ij, start), self.segment(w_j, start, finish))


def discr(a, b):
    return -16 * (4 * a ** 3 + 27 * b ** 2)


def frob_count(p, a, b):
    return 1 + sum((y * y - x ** 3 - a * x - b) % p == 0 for x in range(p) for y in range(p))


def hasse5(a):
    # In (x^3+a*x+b)^2 only 2*x^3*a*x contributes to x^4.
    return 2 * a % 5


# END MATHEMATICAL KERNEL
def check(v, label):
    if not v:
        raise ArithmeticError("CHECK:" + label)


def run():
    for p in (2, 3, 5, 7, 11, 13):
        for n in range(1, 91):
            v = sum(1 for r in range(1, 8) if n % (p ** r) == 0)
            check(v == vp(n, p) == vp(-n, p), "integer valuation")
            check(legendre(n, p) == vp(factorial(n), p), "factorial valuation")
            for e in (p - 1, p, p + 1, 3 * p):
                check(expval(n, p, e) == n - e * v, "primitive valuation")
        for e in range(1, 75):
            check(loss(p, e) == max([0] + [e * a - p ** a for a in range(1, 22)]), "loss")
        check(expval(p, p, p) == 0 and expval(p, p, p + 1) == -1, "critical term")
        check(p ** 2 - p * legendre(p ** 2, p) == -p, "PD wall")
    for p in (2, 3, 5, 7):
        for e in (p, p + 1):
            r = Ring(p, e)
            check(r.power(r.pi, e) == r.scalar(p), "Eisenstein")
            check(r.power(r.pi, e + 1) == r.scale(p, r.pi), "Eisenstein shift")
            check(r.val(r.plus(r.scalar(p), r.pi)) == 1, "mixed valuation")
            for n in range(1, 20):
                term = r.scale(Q(1, n), r.power(r.pi, n))
                check(r.val(term) == expval(n, p, e), "ramified valuation")
            for k in range(1, e + 4):
                samples = [((j + 1) * p + 1) for j in range(e)]
                check(r.trunc(samples, k) == tuple(samples[j] % (p ** sum(i < k for i in range(j, k, e)))
                                                    for j in range(e)), "anisotropic truncation")
                u = Q(1, p + 1)
                check((residue(u, p, k) * (p + 1)) % (p ** k) == 1, "unit inversion")
            a = r.plus(r.scalar(2), r.pi)
            b = r.plus(a, r.scale(2, r.pi))
            c = r.sub(a, r.pi)
            y = r.plus(c, r.scale(4, r.pi))
            w = [2, -1, 5, 0, 1, 2]
            prim = [0] + [Q(w[j], j + 1) for j in range(len(w))]
            for u, v in ((a, b), (b, c), (a, c), (c, a), (a, a)):
                ans = r.segment(w, u, v)
                check(ans == r.sub(r.value(prim, v), r.value(prim, u)), "Taylor versus endpoints")
                check(ans == r.scale(-1, r.segment(w, v, u)), "reversal")
                check(e != p or r.val(ans) is None or r.val(ans) >= 0, "critical integrality")
            check(r.plus(r.segment(w, a, b), r.segment(w, b, c)) == r.segment(w, a, c), "triangle")
            # w_i = w + dg_i; g_i, g_j, g_k have distinct constant and nonconstant terms.
            g = [(1, 1, 2), (-2, 4, 1), (7, -1, -2)]
            weights = [[w[0] + z[1], w[1] + 2 * z[2]] + w[2:] for z in g]
            def bij(i, j):
                return [b0 - a0 for a0, b0 in zip(g[i], g[j])]
            e01 = r.edge(weights[1], bij(0, 1), a, b)
            e12 = r.edge(weights[2], bij(1, 2), b, c)
            e02 = r.edge(weights[2], bij(0, 2), a, c)
            check(r.plus(e01, e12) == e02, "Cech triple")
            aux = [r.segment(z, pt, y) for z, pt in zip(weights, (a, b, c))]
            check(r.sub(aux[1], aux[0]) == r.sub(r.value(bij(0, 1), y), e01), "product tube")
            check(r.sub(aux[2], aux[1]) == r.sub(r.value(bij(1, 2), y), e12), "second overlap")
    check(discr(0, 1) == -432 and discr(1, 0) == -64 and discr(1, 1) == -496, "units")
    check(frob_count(5, 0, 1) == 6 and frob_count(5, 1, 0) == 4, "elliptic count")
    check(discr(2, 3) == -4400, "mixed discriminant")
    for a in range(5):
        s = [2, a, 0, 1]
        check(hasse5(a) == sum(s[i] * s[j] for i in range(4) for j in range(4) if i+j == 4) % 5, "Hasse")
    print("PASS: integer loss, PD wall, ramified arithmetic, Cech transport, tube identity, elliptic controls")


MUT = [
    ("r += 1", "r += 2"),
    ("n //= p\n    return r", "n //= p\n    return r + 1"),
    ("e * a - power", "e * a + power"),
    ("power * (p - 1) >= e", "power * (p + 1) >= e"),
    ("power *= p", "power *= p + 1"),
    ("return n - e * vp(n, p)", "return n + e * vp(n, p)"),
    ("out += n", "out += n + 1"),
    ("while n >= p:", "while n > p:"),
    ("mod = p ** n", "mod = p ** (n + 1)"),
    ("a.numerator * pow(a.denominator, -1, mod)", "a.numerator * a.denominator"),
    ("tuple(x + y for", "tuple(x - y for"),
    ("tuple(c * x for", "tuple(c + x for"),
    ("self.scale(-1, b)", "self.scale(1, b)"),
    ("divmod(i + j, self.e)", "divmod(i + j + 1, self.e)"),
    ("self.p ** q", "self.p ** (q + 1)"),
    ("if n & 1:", "if not n & 1:"),
    ("ans = self.one", "ans = self.zero"),
    ("vp(Q(a).denominator, self.p)) + j", "vp(Q(a).denominator, self.p)) - j"),
    ("return min(terms)", "return max(terms)"),
    ("k - j + self.e - 1", "k + j + self.e - 1"),
    ("for c in reversed(coeff):", "for c in coeff:"),
    ("self.sub(b, a)\n        val", "self.sub(a, b)\n        val"),
    ("head = self.power(a, j - k)", "head = self.power(b, j - k)"),
    ("step = self.power(delta, k + 1)", "step = self.power(delta, k)"),
    ("comb(j, k), k + 1", "comb(j, k), k + 2"),
    ("comb(j, k), k + 1", "comb(j + 1, k), k + 1"),
    ("self.value(b_ij, start)", "self.value(b_ij, finish)"),
    ("self.segment(w_j, start, finish)", "self.segment(w_j, finish, start)"),
    ("4 * a ** 3 + 27 * b ** 2", "4 * a ** 2 + 27 * b ** 3"),
    ("return 1 + sum((y * y", "return 0 + sum((y * y"),
    ("return 2 * a % 5", "return a % 5"),
]


def mutations():
    text = Path(__file__).read_text(encoding="ascii")
    ker, rest = text.split("# END MATHEMATICAL KERNEL", 1)
    with TemporaryDirectory() as d:
        name = Path(d, "altered.py")
        flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
        for i, (old, new) in enumerate(MUT, 1):
            if ker.count(old) != 1:
                raise ValueError("nonunique mutation " + str(i))
            changed = ker.replace(old, new) + "# END MATHEMATICAL KERNEL" + rest
            name.write_bytes(changed.encode("ascii"))
            p = subprocess.run([sys.executable] + flags + [str(name)], capture_output=True, timeout=40)
            if p.returncode == 0 or b"ArithmeticError: CHECK:" not in p.stderr:
                raise RuntimeError("mutation not rejected by semantic oracle: " + str(i))
    print("PASS: physical mathematical source mutations killed: %d/%d" % (len(MUT), len(MUT)))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] not in ([], ["--mutations"]):
        raise SystemExit("usage: verify [--mutations]")
    run()
    if sys.argv[1:]:
        mutations()
