"""Independent exact checks for the Bishop dichotomy referee report. Run as a file."""
import ast
import itertools
import math
import sys
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Mismatch(label)


@lru_cache(None)
def choose(s, n):
    if n < 0:
        return F(0)
    if n == 0:
        return F(1)
    return choose(s, n - 1) * F(s - n + 1, n)


def exp_series(s, depth):
    return [choose(s, n) for n in range(depth + 1)]


def mul(a, b, depth):
    c = [0] * (depth + 1)
    for i, v in enumerate(a):
        for j, w in enumerate(b[:depth + 1 - i]):
            c[i + j] += v * w
    return c


def power(a, m, depth):
    c = [1]
    for _ in range(m):
        c = mul(c, a, depth)
    return c


def params(k):
    m = k // 2
    return m, k - 2 * m, F(k, m)


def lift(k):
    m, b, p = params(k)
    q = p - 2
    check(2 * m + b == k and b == k % 2, "vertical degree")
    check(q == (F(1, m) if k % 2 else 0), "angular exponent")
    # Independent formal series in u and e, separately; multiplying gives the bivariate identity.
    d = 16
    aa = power(exp_series(p, d), m, d)
    bb = power(exp_series(F(1, m), d), m, d)
    check(aa == [math.comb(k, n) if n <= k else 0 for n in range(d + 1)], "angular lift")
    check(bb == [1, 1] + [0] * (d - 1), "perturbation lift")
    check(2 * b + 4 * m == 2 * k, "base ramification")


def wirtinger(k):
    _, _, p = params(k)
    q = p - 2
    for n in range(1, 35):
        # Monomial t^n Z^(2-n) B^n, B a formal conjugate.
        c = choose(p, n)
        first = n * c
        mixed = (2 - n) * first
        closed1 = p * choose(p - 1, n - 1)
        closed2 = p * (choose(q, n - 1) - q * choose(q, n - 2))
        check(first == closed1, "Wirtinger B")
        check(mixed == closed2, "Wirtinger ZB")
        # Differentiate x^(4-2n) y^(2n) independently, including its conjugate exponent.
        ex, ey = 4 - 2 * n, 2 * n
        check(ey * c == 2 * closed1, "square B factor")
        check(ex * ey * c == 4 * closed2, "square ZB factor")
        check(ex + ey == 4 and ex + ey - 1 == 3, "pulled degree")
    # Tangent determinant = Gy - i*Gx, hence ratio -2i to the Wirtinger derivative.
    # Represent complex numbers by pairs to avoid machine rounding.
    for a, b, c, d in ((2, 5, -3, 7), (1, 0, 0, 1), (2, -3, 4, -6)):
        twice_bar = (a - d, b + c)
        det = (c + b, d - a)
        check((twice_bar[1], -twice_bar[0]) == det, "determinant sign")
    # At t*u order zero in the nonvanishing unit, n=1 gives x^2*y up to a positive scalar.
    leading_n = 1
    a, b = 4 - 2 * leading_n, 2 * leading_n - 1
    check((a + b, a - b) == (3, 1), "winding of leading monomial")


def partitions(n, minimum=1):
    if not n:
        yield ()
    for h in range(minimum, n + 1):
        for rest in partitions(n - h, h):
            yield (h,) + rest


def orders(k):
    for ell in range(k + 1):
        # Orders carry a Boolean flag: True requires at least one little-o factor.
        for j in range(ell + 1):
            r = (k - j, True)
            inv = (-k - (ell - j), False)
            check((r[0] + inv[0], r[1] or inv[1]) == (-ell, True), "quotient order")
        for idx in partitions(ell):
            if idx:
                check(sum(-s for s in idx) == -ell and len(idx) >= 1, "composition order")
    # For every real partial (xx,xy,yx,yy) of the composite, enumerate product
    # terms by allocation of directional derivatives. P(x)=x*x has derivatives only to order 2.
    for ell in range(3):
        for axes in itertools.product((0, 1), repeat=ell):
            for mask in itertools.product((False, True), repeat=ell):
                assigned = tuple(d for d, flag in zip(axes, mask) if flag)
                h = len(assigned)
                g_order = 4 - (ell - h)
                for part in partitions(h):
                    if any(s > 2 for s in part):
                        continue
                    e_order = -2 * len(part) + sum(2 - s for s in part)
                    check(e_order == -h and g_order + e_order == 4 - ell, "real product Hessian")
        check(4 - ell > 0 and (ell == 0 or 4 - (ell - 1) > 1), "extension of jet")
    # d+1 finite slopes determine each homogeneous polynomial after dehomogenizing.
    # Finite differences give the triangular change from powers to Newton basis.
    for d in range(k + 1):
        col = [x ** d for x in range(d + 1)]
        for _ in range(d):
            col = [y - x for x, y in zip(col, col[1:])]
        check(col == [math.factorial(d)], "ray unisolvence")


def geometry(k):
    for t in (F(1001, 1000), F(3, 2), F(6)):
        for a, b in ((1, 0), (0, 1), (-3, 5), (5, -12)):
            image_sq = ((1 + t) * a) ** 2 + ((1 - t) * b) ** 2
            gap = image_sq - (t - 1) ** 2 * (a * a + b * b)
            check(gap == 4 * t * a * a, "conorm gap")
        delta = (t - 1) * F(99, 100)
        check(t - 1 - delta > 0 and (1 + t) * (1 - t) < 0, "strict orientation margin")
        check((k * k) * (1 - t * t) < 0, "power derivative orientation")


def sign_certificate(q):
    # H_q(-v)=(1-v)^q(1+qv). Its constant term is 1, linear term 0, and all
    # later coefficients are nonpositive. Their total absolute mass is <=1:
    # the Nth partial sum at v=1 equals P_N+q*P_(N-1), P_N=prod(1-q/j).
    # Therefore on the WHOLE disk |u|<=t<1, Re H_q(u)>=1-t^2.
    check(0 <= q <= 1, "sign hypothesis")
    mass, po = F(0), F(1)
    for n in range(1, 43):
        coeff = (-1) ** n * (choose(q, n) - q * choose(q, n - 1))
        pn = po * F(n - q, n)
        mass -= coeff
        check(coeff == 0 if n == 1 else coeff <= 0, "sign of coefficient")
        check(1 - mass == pn + q * po, "residual mass")
        check(0 <= mass <= 1 and pn >= 0, "positive residual")
        po = pn
    for t in (F(1, 10000), F(1, 3), F(9, 10), F(999999, 1000000)):
        tail_bound = 1 - t ** 2
        # Omitting the unsampled tail would be unsound. Charge the ENTIRE remaining mass.
        partial_cost = sum(abs(choose(q, n) - q * choose(q, n - 1)) * t ** n for n in range(2, 43))
        all_cost = partial_cost + (1 - mass) * t ** 43
        check(1 - all_cost >= tail_bound > 0, "strict certified lower bound")
        if q == 1:
            check(1 - all_cost == tail_bound, "sharp endpoint")
        if q == 0:
            check(mass == 0 and choose(q, 4) == 0, "constant endpoint")


def sign(k):
    sign_certificate(params(k)[2] - 2)


def trace_route(k, qv, w, steps):
    # Trace multiplication by Q(v)^n on Q[v] modulo v^k-w. Independent basis-vector dynamics.
    columns = [[int(i == j) for i in range(k)] for j in range(k)]
    data = []
    for n in range(steps + 1):
        data.append(sum(col[j] for j, col in enumerate(columns)))
        nxt = []
        for col in columns:
            out = [0] * k
            for i, c in enumerate(col):
                for h, a in enumerate(qv):
                    d, r = divmod(h + i, k)
                    out[r] += c * a * w ** d
            nxt.append(out)
        columns = nxt
    return data


def powersums(k):
    for z, w in ((2, 0), (-3, 1), (2, -2)):
        qv = [1 + z, 2 - z, -1] + [0] * (k - 2) + [2]
        steps = 5
        oracle = trace_route(k, qv, w, steps)
        full = [1]
        for n in range(steps + 1):
            descended = k * sum(full[i] * w ** (i // k) for i in range(0, len(full), k))
            check(descended == oracle[n], "cyclic trace descent")
            if w == 0:
                check(descended == k * qv[0] ** n, "branch multiplicity")
            full = mul(full, qv, len(full) + len(qv) - 2)
    # One repeated exterior value, another opposite value, and zero; contrast odd cancellations
    # with genuine cancellation of a pole. Clear denominators at each distinct nonzero pole.
    values = [2, 2, -2] + [0] * (k - 3)
    support = sorted(set(values) - {0})
    for val in support:
        factor = math.prod(1 - F(other, val) for other in support if other != val)
        num = sum(factor for current in values if current == val)
        check(num == values.count(val) * factor and num != 0, "pole survives")
    for n in (2, 4, 6):
        check(sum(v ** n for v in values) == 3 * 2 ** n, "even moments")


SUITES = (lift, wirtinger, orders, geometry, sign, powersums)

# MUTATION SPECIFICATION
# Changes are made to actual implementation text, not to a precomputed expected result.
# Every mutant must reach a named mathematical check; syntax errors or crashes do not count.
MUTANTS = (
    ("lift", "k - 2 * m, F(k, m)", "k - m, F(k, m)", "vertical degree", 5),
    ("lift", "F(k, m)", "F(k + 1, m)", "angular exponent", 7),
    ("lift", "exp_series(p, d)", "exp_series(p - 1, d)", "angular lift", 9),
    ("lift", "exp_series(F(1, m), d)", "exp_series(F(2, m), d)", "perturbation lift", 5),
    ("lift", "2 * b + 4 * m", "b + 4 * m", "base ramification", 3),
    ("wirtinger", "first = n * c", "first = (n - 1) * c", "Wirtinger B", 11),
    ("wirtinger", "(2 - n) * first", "(3 - n) * first", "Wirtinger ZB", 3),
    ("wirtinger", "- q * choose(q, n - 2)", "+ q * choose(q, n - 2)", "Wirtinger ZB", 5),
    ("wirtinger", "c == 2 * closed1", "c == closed1", "square B factor", 4),
    ("wirtinger", "c == 4 * closed2", "c == 2 * closed2", "square ZB factor", 14),
    ("wirtinger", "det = (c + b, d - a)", "det = (c - b, d + a)", "determinant sign", 8),
    ("wirtinger", "a - b) == (3", "b - a) == (3", "winding of leading monomial", 10),
    ("orders", "(k - j, True)", "(k - j, False)", "quotient order", 4),
    ("orders", "-k - (ell - j)", "-k + (ell - j)", "quotient order", 7),
    ("orders", "sum(-s for s in idx)", "sum(1 - s for s in idx)", "composition order", 5),
    ("orders", "sum(2 - s for s in part)", "sum(1 - s for s in part)", "real product Hessian", 5),
    ("orders", "g_order = 4 -", "g_order = 3 -", "real product Hessian", 9),
    ("orders", "4 - (ell - 1) > 1", "2 - (ell - 1) > 1", "extension of jet", 4),
    ("orders", "y - x for x, y in zip", "x - y for x, y in zip", "ray unisolvence", 9),
    ("geometry", "((1 - t) * b) ** 2", "((1 + t) * b) ** 2", "conorm gap", 8),
    ("geometry", "F(99, 100)", "F(100, 100)", "strict orientation margin", 10),
    ("geometry", "(k * k) * (1 - t * t)", "(k * k) * (t * t - 1)", "power derivative orientation", 11),
    ("sign", "(-1) ** n * (choose", "(-1) ** (n + 1) * (choose", "sign of coefficient", 9),
    ("sign", "pn = po * F(n - q, n)", "pn = po * F(n + q, n)", "residual mass", 5),
    ("sign", "mass -= coeff", "mass += coeff", "residual mass", 7),
    ("sign", "+ (1 - mass) * t ** 43", "+ t ** 43", "strict certified lower bound", 3),
    ("sign", "tail_bound = 1 - t ** 2", "tail_bound = 1 - t ** 3", "strict certified lower bound", 3),
    ("powersums", "descended = k * sum", "descended = 1 * sum", "cyclic trace descent", 5),
    ("powersums", "range(0, len(full), k)", "range(0, len(full), 1)", "cyclic trace descent", 7),
    ("powersums", "w ** (i // k)", "w ** i", "cyclic trace descent", 5),
    ("powersums", "k * qv[0] ** n", "qv[0] ** n", "branch multiplicity", 12),
    ("powersums", "if current == val)", "if current == val and current < 0)", "pole survives", 5),
    ("powersums", "[2, 2, -2]", "[2, -2, 0]", "even moments", 3),
)


def mutation_trials(src):
    first, _ = src.split("# MUTATION SPECIFICATION\n", 1)
    for fn, before, after, reason, k in MUTANTS:
        check(first.count(before) == 1, "mutation anchor: " + before)
        scope = {"__name__": "isolated_variant"}
        exec(compile(first.replace(before, after), "<variant>", "exec"), scope)
        try:
            scope[fn](k)
        except scope["Mismatch"] as caught:
            check(str(caught) == reason, "wrong failure: " + str(caught))
        else:
            raise Mismatch("undetected: " + before)
    return len(MUTANTS)


def main():
    raw = Path(__file__).read_bytes()
    src = raw.decode("ascii")
    check(b"\r" not in raw and raw.endswith(b"\n"), "line terminator")
    check(not raw.startswith(b"#!") and max(map(len, raw.splitlines())) <= 115, "source shape")
    forbidden = {"Div", "Assert"}
    for node in ast.walk(ast.parse(src)):
        check(type(node).__name__ not in forbidden, "source instruction")
        if isinstance(node, ast.Constant) and isinstance(node.value, (int, str, bytes, bool, type(None))):
            continue
        if isinstance(node, ast.Constant):
            raise Mismatch("unexpected constant")
    for k in range(3, 15):
        for fn in SUITES:
            fn(k)
    for j in range(20):
        sign_certificate(F(j, 19))
    print("PASS k=3..14; lift=degree16; derivative terms=34; all real Hessian components")
    print("PASS all-angle certificate Re H >= 1-t^2; 42 coefficients plus proven tail; q-grid=20")
    print("PASS cyclic trace vs monomial filter; branch multiplicities; nonremovable pole")
    print("PASS implementation mutants rejected at designated checks:", mutation_trials(src))


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "--case":
        suite = {fn.__name__: fn for fn in SUITES}[sys.argv[2]]
        suite(int(sys.argv[3]))
    elif len(sys.argv) == 1:
        main()
    else:
        raise SystemExit("usage: python verify_gkm_2607_17016v1_referee.py [--case suite k]")
