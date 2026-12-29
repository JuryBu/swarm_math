"""Exact finite certificates accompanying Two plus-pure thresholds on arithmetic surfaces."""
import ast
import itertools
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from fractions import Fraction as F


def check(x, name):
    if not x:
        raise ArithmeticError(name)


# Sparse polynomials in numbered indeterminates over Z.
N = 10
ZERO = (0,) * N
ONE = {ZERO: 1}


def num(n):
    return {ZERO: n} if n else {}


def var(i):
    return {tuple(int(i == j) for j in range(N)): 1}


def add(*terms):
    ans = {}
    for term in terms:
        for k, v in term.items():
            ans[k] = ans.get(k, 0) + v
    return {k: v for k, v in ans.items() if v}


def mul(*terms):
    base = ONE
    for term in terms:
        result = {}
        for i, a in base.items():
            for j, b in term.items():
                k = tuple(x + y for x, y in zip(i, j))
                result[k] = result.get(k, 0) + a * b
        base = {k: v for k, v in result.items() if v}
    return base


def pw(a, n):
    return mul(*(a for _ in range(n)))


def neg(a):
    return mul(num(-1), a)


def rect(f, a, b):
    return {k: v for k, v in f.items() if k[0] < a and k[1] < b}


def eval_rel(f, index, n, tail):
    """Reduce by X^n = tail, where tail has degree < n in X."""
    ans = {}
    for k, c in f.items():
        if k[index] < n:
            ans = add(ans, {k: c})
        else:
            j = list(k)
            j[index] -= n
            ans = add(ans, eval_rel(mul({tuple(j): c}, tail), index, n, tail))
    return ans


def val(n, p):
    if not n:
        raise ArithmeticError("valuation of zero")
    e = 0
    while n % p == 0:
        e += 1
        n //= p
    return e


def arithmetic():
    x, u, a, b, c = map(var, range(5))
    zeta = u
    cubrel = add(neg(u), num(-1))
    cub = mul(*(add(x, mul(num(3), pw(zeta, j))) for j in range(3)))
    check(eval_rel(cub, 1, 2, cubrel) == add(pw(x, 3), num(27)), "cubic factors")
    c1 = mul(num(3), add(zeta, num(-1)))
    c2 = mul(num(3), add(pw(zeta, 2), num(-1)))
    check(eval_rel(add(c1, c2), 1, 2, cubrel) == num(-9), "cubic branch sum")
    check(eval_rel(pw(c1, 2), 1, 2, cubrel) == mul(num(-27), u), "cubic branch norm")
    xi = u
    quart = mul(*(add(x, mul(num(2), pw(xi, 2 * j + 1))) for j in range(4)))
    check(eval_rel(quart, 1, 4, num(-1)) == add(pw(x, 4), num(16)), "quartic factors")
    ii = pw(xi, 2)
    check(eval_rel(pw(add(ii, num(-1)), 2), 1, 4, num(-1)) == mul(num(-2), ii), "adjacent branches")
    w = [mul(num(2), pw(xi, 2 * j + 1)) for j in range(4)]
    for j in (0, 1):
        diff = eval_rel(add(w[j + 2], neg(w[j])), 1, 4, num(-1))
        check(diff == mul(num(-4), pw(xi, 2 * j + 1)), "opposite branches")
    # Characteristic p trace is not used: ordinary mixed-characteristic trace on basis 1,s.
    columns = [(a, b), (mul(num(2), b), a)]
    trace = add(columns[0][0], columns[1][1])
    check(trace == mul(num(2), a) and columns[0][0] == a, "field trace versus coefficient")
    for p in (2, 3):
        for e in range(1, 7):
            q = p ** e
            for i in range(1, q):
                k = e - val(i, p)
                check(val(math.comb(q, i), p) == k, "binomial valuation")
                check(p ** k * i >= q, "digit valuation floor")
                check(k * (p - 1) * q >= p * (q - i), "monic lift integrality")
        for e in range(1, 7):
            q = p ** e
            for n in (-5, -2, 0, 3, 7):
                check(((n + 1) ** q - n ** q - 1) % p == 0, "root sum congruence")
    # Monomial colon: the shifted outside set is a smaller parameter rectangle's outside.
    for aa in range(1, 8):
        for bb in range(1, 8):
            for i in range(aa):
                for j in range(bb):
                    for s, t in itertools.product(range(aa + 1), range(bb + 1)):
                        left = s + i >= aa or t + j >= bb
                        right = s >= aa - i or t >= bb - j
                        check(left == right, "rectangle colon")


def cubic():
    t, rho, a, b, d, h, e, v, c, k = map(var, range(N))
    u = add(a, b)
    poly = lambda s: add(pw(s, 3), mul(rho, t, pw(s, 2)), mul(pw(t, 2), s))
    eq1 = add(poly(a), neg(d))
    eq2 = add(poly(b), rho, d)
    unit = add(num(-1), neg(mul(t, add(pw(a, 2), pw(b, 2)))), mul(rho, a, b, u))
    lhs = add(pw(u, 3), mul(pw(t, 2), u), neg(mul(rho, unit)))
    check(not eval_rel(add(lhs, neg(eq1), neg(eq2)), 1, 2, num(3)), "unit relation")
    z = mul(t, add(t, mul(rho, a)), add(t, mul(rho, b)))
    check(rect(z, 3, 2) == mul(pw(t, 2), rho, u), "first cubic colon")
    # Arbitrary coefficients in formal expansions after taking L-th roots.
    t, h, e, v, a, c, k, d = map(var, range(8))
    p = add(mul(e, pw(h, 3)), mul(v, pw(t, 2), h))
    check(not rect(mul(t, pw(p, 2)), 3, 6), "prefactor kills root errors")
    # Avoid unnecessarily expanding terms already in the rectangle.
    def rm(*args):
        out = ONE
        for term in args:
            out = rect(mul(out, term), 3, 6)
        return out
    b = add(h, neg(a), rm(p, p, d))
    y1 = add(t, rm(p, a), rm(p, p, c))
    y2 = add(t, rm(p, b), rm(p, p, k))
    term = rm(t, y1, y2)
    check(term == mul(e, pw(t, 2), pw(h, 4)), "cubic root digit")
    check(not rm(term, term), "doubled ternary digit")
    for n in range(1, 33):
        q = 3 ** n
        s = sum(F(1, 3 ** i) for i in range(1, n + 1))
        check(s == F(q - 1, 2 * q), "finite ternary sum")
        lo = (1 + s) * F(1, 3)
        hi = (1 + s + F(1, q)) * F(1, 3)
        check(lo == F(3 * q - 1, 6 * q) and hi == F(3 * q + 1, 6 * q), "cubic squeeze")


def quartic():
    t, lam, a, b, c = map(var, range(5))
    low = mul(pw(lam, 3), a)
    opp = mul(pw(lam, 4), b)
    extra = mul(pw(lam, 4), c)
    poly = mul(t, add(t, opp), add(t, low), add(t, low, extra))
    # Rectangular truncation, with carry of each even integer via 2=lambda^(2Q).
    def box(f, h, k, q):
        out = {}
        for idx, n in f.items():
            ex = list(idx)
            ex[1] += 2 * q * val(n, 2)
            if ex[0] < h and ex[1] < k:
                out[tuple(ex)] = n
        return out
    check(not box(pw(poly, 3), 8, 16, 8), "quartic endpoint")
    surviving_before_carry = rect(pw(poly, 3), 8, 16)
    check(surviving_before_carry == mul(num(6), pw(t, 7), pw(lam, 15), pw(a, 5)), "border cancellation")
    # Minimum-weight slice for every correction degree, before specializing the ceiling.
    for m in range(1, 6):
        expanded = pw(poly, m)
        for j in range(4 * m + 1):
            h = 4 * m - j
            k = 3 * j
            coefficient = math.comb(2 * m, j) if j <= 2 * m else 0
            slice_ = {i: v for i, v in expanded.items() if i[0] == h and i[1] <= k}
            check(slice_ == mul(num(coefficient), pw(t, h), pw(lam, k), pw(a, j)), "minimum-cost slice")
    for e in range(2, 12):
        q = 2 ** e
        for m in range((q + 3) // 4, (3 * q + 7) // 8):
            j = q // 2
            h = 4 * m - j
            k = 3 * j
            check(0 <= h < q and 0 <= k < 2 * q, "surviving rectangle")
            check(math.comb(2 * m, j) % 2 == 1, "dyadic leading coefficient")
            check((2 * m) & j != 0 and 2 * m < 2 * j, "binary leading digit")
        if e >= 3:
            m = (3 * q) // 8 - 1
            check(F(m, q) + F(1, q) == F(3, 8), "quartic squeeze")


def equal_characteristic():
    for p, d, ppt in [(3, 3, F(1, 2)), (2, 4, F(3, 8))]:
        fp = F(1, d)
        lc = min(F(1), F(2, d))
        check(fp < ppt < lc, "dichotomy comparison")
        for i in range(1, d):
            check(math.comb(d, i) % p == 0, "linear factor in residue characteristic")
        for e in range(1, 18):
            q = p ** e
            n = (q - 1) // d
            check(d * n < q <= d * (n + 1), "frobenius threshold")
            check(F(n, q) < fp <= F(n + 1, q), "frobenius limit")


# Replacements apply only to the program before this table, never to test fixtures.
MUT = [
    ('pw(xi, 2 * j + 1))) for j in range(4)', 'pw(xi, 2 * j))) for j in range(4)'),
    ('num(-1), neg(mul(t, add(pw(a, 2)', 'num(1), neg(mul(t, add(pw(a, 2)'),
    ('mul(rho, a, b, u))', 'mul(num(2), rho, a, b, u))'),
    ('add(poly(b), rho, d)', 'add(poly(b), neg(rho), d)'),
    ('add(pw(u, 3), mul(pw(t, 2), u)', 'add(pw(u, 3), mul(t, u)'),
    ('mul(rho, t, pw(s, 2))', 'mul(num(2), rho, t, pw(s, 2))'),
    ('0][0], columns[1][1]', '0][0], columns[1][0]'),
    ('k = e - val(i, p)', 'k = e + val(i, p)'),
    ('p ** k * i >= q', 'p ** k * i > q'),
    ('(p - 1) * q >= p', '(p - 1) * q > p'),
    ('s >= aa - i or t >= bb - j', 's > aa - i or t >= bb - j'),
    ('eval_rel(cub, 1, 2, cubrel)', 'eval_rel(cub, 1, 3, cubrel)'),
    ('mul(v, pw(t, 2), h)', 'mul(v, t, h)'),
    ('mul(e, pw(h, 3))', 'mul(e, pw(h, 2))'),
    ('b = add(h, neg(a), rm(p, p, d))', 'b = add(h, a, rm(p, p, d))'),
    ('y1 = add(t, rm(p, a), rm(p, p, c))', 'y1 = add(t, rm(p, a), rm(p, c))'),
    ('term = rm(t, y1, y2)', 'term = rm(y1, y2)'),
    ('F(1, 3 ** i) for i', 'F(2, 3 ** i) for i'),
    ('1 + s + F(1, q)', '1 + s + F(2, q)'),
    ('low = mul(pw(lam, 3), a)', 'low = mul(pw(lam, 2), a)'),
    ('opp = mul(pw(lam, 4), b)', 'opp = mul(pw(lam, 3), b)'),
    ('extra = mul(pw(lam, 4), c)', 'extra = mul(pw(lam, 3), c)'),
    ('add(t, low, extra))', 'add(t, extra))'),
    ('ex[1] += 2 * q * val(n, 2)', 'ex[1] += 0 * q * val(n, 2)'),
    ('coefficient = math.comb(2 * m, j)', 'coefficient = math.comb(2 * m + 1, j)'),
    ('j = q // 2', 'j = q // 2 + 1'),
    ('check(0 <= h < q and 0 <= k < 2 * q', 'check(0 <= h < q and 0 <= k < q'),
    ('n = (q - 1) // d', 'n = q // d'),
    ('lc = min(F(1), F(2, d))', 'lc = min(F(1), F(1, d))'),
]


def main_tests():
    arithmetic()
    cubic()
    quartic()
    equal_characteristic()


def mutation_suite():
    path = Path(__file__)
    raw = path.read_bytes().decode("ascii")
    core, tail = raw.split("# Replacements apply only", 1)
    flags = ["-B", "-S"]
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    with tempfile.TemporaryDirectory() as td:
        child = Path(td, "physical.py")
        env = dict(os.environ)
        env["TARGET_FLAGS"] = repr((sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
        for old, new in MUT:
            check(core.count(old) == 1, "mutation site: " + old)
            data = core.replace(old, new) + "# Replacements apply only" + tail
            original_lines = raw.splitlines()
            changed_lines = data.splitlines()
            check(len(original_lines) == len(changed_lines), "line count")
            check(sum(a != b for a, b in zip(original_lines, changed_lines)) == 1, "single physical line")
            child.write_bytes(data.encode("ascii"))
            out = subprocess.run([sys.executable, *flags, str(child), "--child"], env=env, capture_output=True)
            check(out.returncode == 7 and out.stdout.startswith(b"KILLED ") and not out.stderr, "survivor: " + old)
    print("Physical single-line mathematical mutants: %d killed, 0 survivors." % len(MUT))


def run():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    if args == ["--child"]:
        flags = (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if repr(flags) != os.environ.get("TARGET_FLAGS"):
            sys.exit(8)
        try:
            main_tests()
        except ArithmeticError as err:
            print("KILLED " + str(err))
            sys.exit(7)
    elif args == ["--mutate"]:
        main_tests()
        mutation_suite()
    elif not args:
        main_tests()
        print("Cubic 1/2; quartic 3/8; both numeric endpoint dichotomies fail.")
        print("Exact branch, monic, rectangle, carry, Frobenius and trace checks passed.")
    else:
        sys.exit(2)


if __name__ == "__main__":
    run()
