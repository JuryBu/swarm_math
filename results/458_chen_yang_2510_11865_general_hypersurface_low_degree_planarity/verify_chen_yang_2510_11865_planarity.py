"""Exact arithmetic audit; run with -B -S, and separately with -B -S -O."""
import ast
import itertools
import math
import platform
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))


class CheckFailure(Exception):
    pass


def check(ok, message):
    if not ok:
        raise CheckFailure(message)


# BEGIN FORMULAS
def threshold(n):
    return (3 * n + 5) // 2


def high(n):
    return 2 * n - 1


def glp(x, r):
    return x + 1 - r


def vanish(x, r):
    return x - r


def genus(x, r):
    k = r - 1
    q, e = divmod(x - 1, k)
    return k * q * (q - 1) // 2 + q * e


def cap(s):
    return (s + 1) ** 2 // 4


def hilbert(d, x, p):
    return d * x + 1 - p


def grass(n, r):
    return (r + 1) * (n + 1 - r)


def plane(x, g):
    return 3 * x + g - 1


def lifts(x, r):
    return (r - 2) * (x + 1)


def direct(n, d, x, r, p, g):
    return hilbert(d, x, p) - grass(n, r) - plane(x, g) - lifts(x, r)


def B(n, d, r):
    return r * (d - n - 2) - n + 3


def gap(n, d, x, r, p):
    return (d - r - 1) * x + r * r - r + 3 - (r + 1) * n - 2 * p


def shifted(n, d, r, s, p):
    return B(n, d, r) + s * (d - r - 1) - 2 * p


def lower(b, t, s):
    return 2 * b + 2 * s * (t - 1) - (s + 1) ** 2


def end(t):
    return t + 2


def left(b):
    return 2 * b - 1


def right(b, t):
    return 2 * b + t * t - 4 * t - 13


def split(b, t):
    return 2 * b - 13 + t * (t - 4)


def chord(b, t, s):
    top = end(t)
    return (top - s) * left(b) + s * right(b, t) + top * s * (top - s)


def factor(d, a):
    return a * (d - a)


def minfactor(d):
    return 2 * (d - 2)


def planes(n):
    return 3 * (n - 1)


def poly2(k):
    return (k + 1) * (k + 2) // 2


def base_surplus(n, d, r):
    k = 2 * d - 3 * n - 4
    return (r - 2) * n + 6 + r * k


def t_surplus(n, d, r):
    return 2 * (n + 1 - r) + (2 * d - 3 * n - 4) + n + 2


def factor_surplus(d, a):
    return (a - 2) * (d - a - 2)


def after_commuting(n, d):
    return 2 * d - 3 * n - 1


def branched(n, r):
    return n >= 8 or r >= 4


def l2(u):
    return u * u + u


def lodd(u):
    return (u + 1) * (u + 1)
# END FORMULAS


def sum_genus(x, r):
    return sum(max(0, x - 1 - j * (r - 1)) for j in range(1, x))


def polynomial_certificates():
    # In the identities here each variable has degree at most three.
    # Agreement on a tensor grid with four distinct values per axis implies identity over Q.
    grid = (0, 1, 2, 3)
    for n, d, r, s in itertools.product(grid, repeat=4):
        x = r + s
        b = B(n, d, r)
        t = d - r
        top = end(t)
        for p in grid:
            check(direct(n, d, x, r, p, p) == gap(n, d, x, r, p), "incidence expansion")
            check(shifted(n, d, r, s, p) == gap(n, d, x, r, p), "span shift")
        check(lower(b, t, 0) == left(b), "left endpoint")
        check(lower(b, t, top) == right(b, t), "right endpoint")
        check(split(b, t) == right(b, t), "right positive decomposition")
        hf = lambda z: 4 * b + 4 * z * (t - 1) - 3 * (z + 1) ** 2
        check(hf(t) == 4 * b + (t - 5) ** 2 - 28 and hf(0) == 4 * b - 3, "Hurwitz endpoints")
        check(t * hf(s) == (t - s) * hf(0) + s * hf(t) + 3 * t * s * (t - s), "Hurwitz chord")
        check(chord(b, t, s) == top * lower(b, t, s), "concave interpolation")
        check(2 * b == base_surplus(n, d, r), "base nonnegative expansion")
        check(2 * t == t_surplus(n, d, r), "span nonnegative expansion")
        check(factor(d, s) - minfactor(d) == factor_surplus(d, s), "factor strip")
        check(minfactor(d) - planes(n) == after_commuting(n, d), "plane margin")
        check(hilbert(d + 1, x, s) - hilbert(d, x, s) == x, "Hilbert difference")
    # The parity polynomials have degree two. The triangular-sum identities are universal.
    for u in grid:
        check(l2(u) == u * (u + 1), "even sum")
        check(lodd(u) == (u + 1) ** 2, "odd sum")
        check((2 * u + 1) ** 2 == 4 * l2(u) + 1, "even square numerator")
        check((2 * u + 2) ** 2 == 4 * lodd(u), "odd square numerator")
    # For all q,e,k: AP sum = k*binom(q,2)+q*e, proved by the q-step identity at fixed e.
    for q, e, k in itertools.product(grid, repeat=3):
        twice = lambda j: k * j * (j - 1) + 2 * j * e
        check(twice(q + 1) - twice(q) == 2 * (k * q + e), "AP induction")
    # Floor endpoint in each sign branch. Positive coefficients propagate beyond each corner.
    check((4 - 2) * 6 + 6 >= 14 and (3 - 2) * 8 + 6 >= 14, "large B corners")
    check((3 - 2) * 6 + 6 == 12 and threshold(6) - 3 >= 8, "small B corner")
    check(split(7, 4) == 1 and split(6, 8) == 31, "endpoint corners")
    check(all(branched(n, r) == (not (n <= 7 and r <= 3))
              for n, r in itertools.product((6, 7, 8), (3, 4))), "branch partition")
    check(end(4) == 6, "degree extension")


def sample(n, d, x, r):
    p = genus(x, r)
    g0 = sum_genus(x, r)
    check(p == g0, "integer Castelnuovo")
    s = x - r
    t = d - r
    b = B(n, d, r)
    check(s >= 0 and s <= end(t), "span domain")
    check(cap(s) == sum(range(s, 0, -2)) and 0 <= p <= cap(s), "step-two staircase")
    check(glp(x, r) == x + 1 - r and vanish(x, r) == glp(x, r) - 1, "GLP endpoints")
    check(d >= glp(x, r) and d >= vanish(x, r), "GLP within range")
    check(plane(x, 0) == 3 * (x + 1) - 4, "rational plane family")
    check(grass(n, r) == (n + 2) * (r + 1) - (r + 1) ** 2, "Grassmann charts")
    check(lifts(x, r) == (x + 1) * ((r + 1) - 3), "fixed-coordinate lifts")
    check(hilbert(0, x, p) == 1 - p, "Hilbert constant")
    check(poly2(d) == math.comb(d + 2, 2) and poly2(d) > planes(n), "no planes")
    for a in (2, d // 2, d - 2):
        v = poly2(d) - 1 - (poly2(a) - 1) - (poly2(d - a) - 1)
        check(v == factor(d, a) and v >= minfactor(d) > planes(n), "plane components")
    check(2 * gap(n, d, x, r, p) >= lower(b, t, s) > 0, "strict lower bound")
    if x <= d:
        hcost = 2 * p + 2 * x - 2 + (r - 1) * (x + 1)
        hgap = hilbert(d, x, p) - grass(n, r) - hcost
        check(hgap == gap(n, d, x, r, p) - p and hgap > 0, "Hurwitz original window")
    return gap(n, d, x, r, p)


def arithmetic():
    polynomial_certificates()
    m = None
    count = 0
    for n in range(3, 21):
        check(threshold(n) == (3 * n + 4 + 1) // 2, "threshold parity")
        check(high(n) == 2 * n - 1, "upper endpoint")
        check((threshold(n) <= high(n)) == (n >= 6), "active dimension")
        for d in range(threshold(n), high(n) + 1):
            for r in range(3, n + 2):
                for x in range(r, d + 3):
                    current = sample(n, d, x, r)
                    m = current if m is None else min(m, current)
                    count += 1
    check(m == 6, "boundary minimum on box")
    return count, m


# Each unique substitution is applied only inside the formula section above.
MUTATIONS = (
    ('3 * n + 5', '3 * n + 4'), ('2 * n - 1', '2 * n + 1'),
    ('return x + 1 - r', 'return x + 2 - r'), ('return x - r', 'return x - r + 1'),
    ('k = r - 1', 'k = r'), ('divmod(x - 1, k)', 'divmod(x, k)'),
    ('+ q * e', '+ e'), ('(s + 1) ** 2 // 4', 's ** 2 // 4'),
    ('d * x + 1 - p', 'd * x - p'), ('(r + 1) * (n + 1 - r)', '(r + 1) * (n - r)'),
    ('3 * x + g - 1', '3 * x + g'), ('(r - 2) * (x + 1)', '(r - 1) * (x + 1)'),
    ('- plane(x, g)', '+ plane(x, g)'), ('r * (d - n - 2)', 'r * (d - n - 1)'),
    ('+ r * r - r + 3', '+ r * r - r + 2'), ('s * (d - r - 1)', 's * (d - r)'),
    ('2 * s * (t - 1)', '2 * s * (t + 1)'), ('return t + 2', 'return t + 1'),
    ('return 2 * b - 1\n', 'return 2 * b + 1\n'), ('- 4 * t - 13', '- 4 * t - 12'),
    ('+ t * (t - 4)', '+ t * (t - 3)'), ('+ top * s * (top - s)', '- top * s * (top - s)'),
    ('a * (d - a)', 'a * (d + a)'), ('return 2 * (d - 2)', 'return 2 * (d - 1)'),
    ('3 * (n - 1)', '3 * n'), ('(k + 1) * (k + 2)', '(k + 1) * k'),
    ('+ 6 + r * k', '+ 5 + r * k'), ('+ n + 2', '+ n + 3'),
    ('(d - a - 2)', '(d - a - 1)'), ('return 2 * d - 3 * n - 1', 'return 2 * d - 3 * n'),
    ('n >= 8 or r >= 4', 'n >= 8 and r >= 4'), ('u * u + u', 'u * u - u'),
    ('(u + 1) * (u + 1)', 'u * (u + 1)'),
)


def check_source(path):
    raw = path.read_bytes()
    check(raw.isascii() and b'\r' not in raw and raw.endswith(b'\n'), "source encoding")
    check(not raw.startswith(b'#!') and max(map(len, raw.splitlines())) <= 115, "source shape")
    tree = ast.parse(raw)
    check(not any(isinstance(node, (ast.Div, ast.Assert)) for node in ast.walk(tree)), "source AST")
    allowed = lambda v: type(v) in (int, str, bytes, bool, type(None))
    check(not any(isinstance(node, ast.Constant) and not allowed(node.value) for node in ast.walk(tree)),
          "no floating constants")
    return raw.decode('ascii')


def mutation_run(path):
    source = check_source(path)
    begin = source.index('# BEGIN FORMULAS') + len('# BEGIN FORMULAS')
    finish = source.index('# END FORMULAS')
    section = source[begin:finish]
    flags = ['-B', '-S'] + (['-O'] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as directory:
        for i, (old, new) in enumerate(MUTATIONS):
            check(section.count(old) == 1, 'unique site ' + str(i))
            mutant = Path(directory).joinpath('variant_%02d.py' % i)
            edited = section.replace(old, new, 1)
            mutant.write_bytes((source[:begin] + edited + source[finish:]).encode('ascii'))
            args = [sys.executable] + flags + [str(mutant), '--inner']
            answer = subprocess.run(args, capture_output=True, check=False, timeout=20)
            check(answer.returncode == 71 and answer.stderr.startswith(b'CHECK_FAILED: '),
                  'mutant survived or crashed: ' + str(i))
    return len(MUTATIONS)


def main():
    count, minimum = arithmetic()
    if sys.argv[1:] == ['--inner']:
        return
    killed = mutation_run(Path(__file__))
    print('PASS Python=%s symbolic=PASS tuples=%d minimum=%d mutants=%d/%d' %
          (platform.python_version(), count, minimum, killed, len(MUTATIONS)))


if __name__ == '__main__':
    try:
        main()
    except CheckFailure as exc:
        print('CHECK_FAILED: ' + str(exc), file=sys.stderr)
        sys.exit(71)
