"""Finite local models; numbers below are not a proof of the universal claims."""
import itertools
import math
import os
from fractions import Fraction
from pathlib import Path
import subprocess
import sys
import tempfile


class Disagreement(Exception):
    pass


def check(truth, label):
    if not truth:
        raise Disagreement(label)


def norm(n, p):
    return n % p if p else n


def cone(x, y, z):
    return x * y - z * z


def xyz(i, a, b):
    v = [a, b]
    v.insert(i, 1)
    return tuple(v)


def mono(deg):
    for i in range(deg + 1):
        for j in range(deg - i + 1):
            yield i, j, deg - i - j


def chart_term(i, alpha, den):
    wdeg = sum(alpha) - den
    return (wdeg,) + tuple(alpha[j] for j in range(3) if i != j)


def dual_mul(x, y):
    return x[0] * y[0], x[1] * y[0] + y[1] * x[0]


def dual_pow(x, n):
    v = (1, 0)
    for _ in range(n):
        v = dual_mul(v, x)
    return v


def monomial(v, alpha):
    ans = (1, 0)
    for x, e in zip(v, alpha):
        ans = dual_mul(ans, dual_pow(x, e))
    return ans


def gradient(i, a, b):
    x, y, z = xyz(i, a, b)
    allgrad = [y, x, -2 * z]
    return tuple(u for j, u in enumerate(allgrad) if j != i)


def chart_models():
    pts = jets = identities = 0
    for p in (2, 3, 5, 7):
        for i, a, b in itertools.product(range(3), range(p), range(p)):
            x, y, z = xyz(i, a, b)
            if norm(cone(x, y, z), p):
                continue
            pts += 1
            grad = gradient(i, a, b)
            check(any(c % p for c in grad), "smooth projective conic")
            for deg in (4, 5):
                for alpha in mono(deg):
                    check(sum(alpha) == deg, "homogeneous perturbation")
                    beta = chart_term(i, alpha, 2)
                    check(beta[0] >= 2, "second exceptional power")
                    for w in (1, 2, 3):
                        l = w ** 2 * monomial(((w, 0), (a, 0), (b, 0)), beta)[0]
                        r = monomial(tuple((w * u, 0) for u in (x, y, z)), alpha)[0]
                        check(l == r, "denominator identity over integers")
                        identities += 1
                    for j in range(3):
                        inputs = tuple((u, int(j == k)) for k, u in enumerate((0, a, b)))
                        noise = monomial(inputs, beta)
                        check(noise == (0, 0), "exceptional first jet")
                        v = list(inputs[1:])
                        v.insert(i, (1, 0))
                        xy = dual_mul(v[0], v[1])
                        zz = dual_mul(v[2], v[2])
                        val, slope = xy[0] - zz[0], xy[1] - zz[1]
                        predicted = (0,) + grad
                        check((val % p, slope % p) == (0, predicted[j] % p), "base jet oracle")
                        jets += 1
    return pts, jets, identities


def det(a, b, c, d):
    return a * d - b * c


def minors(r, s):
    return (det(r[1], r[2], s[1], s[2]), det(r[2], r[0], s[2], s[0]), det(r[0], r[1], s[0], s[1]))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def incidence():
    lines = planes = bad = 0
    for p in (0, 2, 3, 5):
        seq = range(p) if p else (Fraction(-1, 3), Fraction(0), Fraction(2, 5))
        for a, b in itertools.product(seq, repeat=2):
            if not (a or b):
                continue
            witness = (-b, a)
            check(any(witness) and norm(dot((a, b), witness), p) == 0, "incidence kernel")
            # A cusp cylinder with free s,t. At this point at least one is invertible.
            # du,dv coefficients of v^2-u^3 vanish on u=v=0.
            check(any(norm(c, p) for c in witness), "nonclosed direction")
            lines += 1
        rows = tuple(itertools.product(seq, repeat=3))
        for r, s in itertools.product(rows, repeat=2):
            t = tuple(norm(v, p) for v in minors(r, s))
            if not any(t):
                continue
            check(not norm(dot(r, t), p) and not norm(dot(s, t), p), "two incidence cuts")
            planes += 1
        # A special coefficient choice can make an incidence equation vanish modulo P.
        # Restrict h=u to P=(u,v) on the (s,t)-plane: codimension is zero, unlike generic h.
        fieldsample = tuple(seq)
        zero_cut = [(i, j) for i in fieldsample for j in fieldsample if dot((0, 0), (i, j)) == 0]
        hypercut = [(i, j) for i in fieldsample for j in fieldsample if i == 0]
        check(len(zero_cut) > len(hypercut) > 0, "bad scalar specialization")
        bad += 1
    check(minors((1, 0, 0), (0, 1, 0)) == (0, 0, 1), "orientation")
    return lines, planes, bad



def poly_add(x, y, p):
    result = dict(x)
    for m, v in y.items():
        result[m] = norm(v + result.get(m, 0), p)
    return {k: v for k, v in result.items() if v}


def poly_times(x, y, p):
    table = {}
    for ka, a in x.items():
        for kb, b in y.items():
            key = tuple(sorted(ka + kb))
            table[key] = norm(table.get(key, 0) + a * b, p)
    return {k: v for k, v in table.items() if v}


def symbolic_incidence():
    # C_l: v^2=(u-l*s)^3, P_l=(u-l*s,v). Mod P_l, F=(l*A+C)*s+D*t.
    # The same polynomial coefficients A,B,C,D are used for every l; never choose a slope first.
    # A second example uses two blocks of 3 independent indeterminates over k.
    paths = 0
    for p in (0, 2, 3, 5):
        scalars = (Fraction(-3, 7), 0, Fraction(5, 6)) if not p else range(p)
        for ell in scalars:
            one = {(): 1}
            a, c, d = ({(i,): 1} for i in (0, 2, 3))
            def mul(x, y):
                return poly_times(x, y, p)
            def add(x, y):
                return poly_add(x, y, p)
            def neg(x):
                return {m: -v for m, v in x.items()}
            ls = mul({(): ell}, d)
            t = neg(add(mul({(): ell}, a), c))
            f = add(add(mul(a, ls), mul(c, d)), mul(d, t))
            check(not f and d and t and mul(one, d) == d, "generic prime of moving cusp")
            paths += 1
        row = [{(i,): 1} for i in range(3)]
        row2 = [{(i,): 1} for i in range(3, 6)]
        direction = []
        for i in range(3):
            j, k = (i + 1) % 3, (i + 2) % 3
            c = add(mul(row[j], row2[k]), neg(mul(row[k], row2[j])))
            direction.append(c)
        check(all(len(entry) == 2 for entry in direction), "nonzero generic minors")
        for line in (row, row2):
            f = {}
            for a, b in zip(line, direction):
                f = add(f, mul(a, b))
            check(not f, "universal two-block section")
    return paths


def times(a, b, p, n, e):
    # Z/(p^e)[pi]/(pi^n+p), in the unique basis 1,...,pi^(n-1).
    mod = p ** e
    ans = [0] * n
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            q, r = divmod(i + j, n)
            ans[r] += x * y * ((-p) ** q)
    return tuple(v % mod for v in ans)


def mixed():
    npts = chart_units = 0
    for p, n, e in itertools.product((2, 3, 5), (3, 4, 5), (2, 3)):
        mod = p ** e
        unit = (1,) + (0,) * (n - 1)
        uniform = (0, 1) + (0,) * (n - 2)
        def scalar(c):
            return (c % mod,) + (0,) * (n - 1)
        def mul(a, b):
            return times(a, b, p, n, e)
        powers = [unit]
        for _ in range(n):
            powers.append(mul(powers[-1], uniform))
        check(powers[-1] == scalar(-p) and scalar(p) != scalar(0), "ramified mixed characteristic")
        P = tuple(-w % mod for w in powers[-2])
        check(mul(P, uniform) == scalar(p), "x-chart p=xP")
        check(all((q + v) % mod == 0 for q, v in zip(P, powers[n - 1])), "perturbed parameter")
        for u in range(mod):
            z = mul(uniform, scalar(u))
            y = mul(z, scalar(u))
            check(mul(uniform, y) == mul(z, z), "singular ambient relation")
            # x-chart tangent rows for g1=Y-Z^2, g2=P+x^(n-1) have independent Y,P pivots.
            row1 = (1, (-2 * u) % p, 0)
            row2 = (0, 0, 1)
            check(any(v % p for v in minors(row1, row2)), "two independent parameters")
            # p-chart for central a=p is empty over E: g'=1+p^(n-1)X^n is a unit.
            q = 1 + p ** (n - 1) * u ** n
            check(math.gcd(q, mod) == 1, "disjoint exceptional chart")
            npts += 1
            chart_units += 1
    return npts, chart_units


def conv(a, b, bound):
    return [sum(a[j] * b[i - j] for j in range(i + 1)) for i in range(bound + 1)]


def nonexcellent():
    # NNQ Example 3.5: k=Q, (y+exp(x)-1)^2; evaluate y at three scalars, truncate in x.
    # Factorization is exact to the chosen cutoff, not a test of excellence of a finite ring.
    count = 0
    for n, y in itertools.product(range(1, 9), (0, 1, -3)):
        bound = 2 * n + 4
        ser = [Fraction(y)] + [Fraction(1, math.factorial(i)) for i in range(1, bound + 1)]
        trunc = ser[:n + 1] + [0] * (bound - n)
        full = conv(ser, ser, bound)
        square = conv(trunc, trunc, bound)
        delta = [v - w for v, w in zip(full, square)]
        check(all(t == 0 for t in delta[:n + 1]), "small in x-adic order")
        check(delta[n + 1] == Fraction(2 * y, math.factorial(n + 1)), "first omitted coefficient")
        for z in (-2, 3):
            left, right = trunc[:], [-q for q in trunc]
            left[0] += z
            right[0] += z
            product = conv(left, right, bound)
            expected = [-a + h for a, h in zip(full, delta)]
            expected[0] += z * z
            check(product == expected, "nonexcellent factorization truncation")
            count += 1
    return count


def extra():
    # Need N large: z^2-xy perturbed by -z^2 gives -xy; repeated/embedded structures
    # are tested separately with the two-jet at the exceptional origin of y^2+z^2-x^3.
    for p in (5, 7, 11):
        # In Fp[x,y,z], a surface f=y^2+z^2-x^3 has only the origin singular.
        # Removing -x^3 destroys this: two partials stay zero along the whole x-axis.
        for x in range(p):
            d = ((-3 * x * x) % p, 0, 0)
            check((x == 0) == (not any(d)), "central surface on its x-axis")
            check((x == 0) == ((-x ** 3) % p == 0), "equation on central x-axis")
            g = (0, -1)  # w-direction of u^2+v^2-w at zero
            shallow = dual_pow((0, 1), 1)
            deep = dual_pow((0, 1), 2)
            check((g[1] + shallow[1]) % p == 0, "shallow perturbation destroys pivot")
            check((g[1] + deep[1]) % p != 0, "deep perturbation retains pivot")
            check(cone(x, 0, 0) == 0, "model line")
    for p in (2, 3, 5):
        # U-adic order of a rational pth power is a multiple of p; U is not one.
        for numerator_ord, denominator_ord in itertools.product(range(7), repeat=2):
            vp = p * (numerator_ord - denominator_ord)
            check(vp != 1, "inseparable z^p-U has no rational root")
        check(p % p == 0 and 1 % p != 0, "relative derivative versus arithmetic regularity")
    # Hilbert series of k[x,y,z]/(xy-z^2) using xy as leading monomial.
    # Monomials avoiding xy in degree j: 2j+1. In (cone)[[s]]/(s+h(x,y,z))
    # s=-h is eliminable; high degree terms do not affect the two model jet tests.
    return tuple(sum(min(a, b) == 0 for a, b, c in mono(j)) for j in range(9))


def run():
    v = chart_models(), incidence(), mixed(), nonexcellent(), extra(), symbolic_incidence()
    check(v[4] == tuple(2 * j + 1 for j in range(9)), "normal cone Hilbert function")
    return v


# Each substitution changes exactly one physical line in the implementation above.
# Expectations are external algebraic identities or analytic counts, never mutant IDs.
MUT = [
    ('x * y - z * z', 'x * y + z * z'),
    ('v.insert(i, 1)', 'v.insert(i, 0)'),
    ('deg - i - j', 'deg - i + j'),
    ('sum(alpha) - den', 'sum(alpha) + den'),
    ('x[1] * y[0] + y[1] * x[0]', 'x[1] * y[0] - y[1] * x[0]'),
    ('for _ in range(n):\n        v = dual_mul', 'for _ in range(n + 1):\n        v = dual_mul'),
    ('[y, x, -2 * z]', '[x, y, -2 * z]'),
    ('a * d - b * c', 'a * d + b * c'),
    ('det(r[2], r[0], s[2], s[0])', 'det(r[0], r[2], s[2], s[0])'),
    ('witness = (-b, a)', 'witness = (b, a)'),
    ('divmod(i + j, n)', '(int(i + j > n), (i + j) % n)'),
    ('((-p) ** q)', '((p) ** q)'),
    ('v % mod for v in ans', 'v % p for v in ans'),
    ('uniform = (0, 1)', 'uniform = (1, 1)'),
    ('-w % mod for w in powers[-2]', 'w % mod for w in powers[-2]'),
    ('y = mul(z, scalar(u))', 'y = mul(uniform, scalar(u))'),
    ('row2 = (0, 0, 1)', 'row2 = (1, 0, 0)'),
    ('q = 1 + p ** (n - 1)', 'q = p + p ** (n - 1)'),
    ('a[j] * b[i - j]', 'a[j] * b[j]'),
    ('Fraction(1, math.factorial(i))', 'Fraction(i, math.factorial(i))'),
    ('trunc = ser[:n + 1] + [0] * (bound - n)', 'trunc = ser[:n] + [0] * (bound - n + 1)'),
    ('v - w for v, w in zip(full, square)', 'v + w for v, w in zip(full, square)'),
    ('right = trunc[:], [-q for q in trunc]', 'right = trunc[:], [q for q in trunc]'),
    ('vp = p * (numerator_ord - denominator_ord)', 'vp = numerator_ord - denominator_ord'),
    ('sum(min(a, b) == 0', 'sum(min(a, b, c) == 0'),
    ('key = tuple(sorted(ka + kb))', 'key = ka + kb'),
    ('ls = mul({(): ell}, d)', 'ls = mul({(): ell}, a)'),
    ('j, k = (i + 1) % 3, (i + 2) % 3', 'j, k = (i + 2) % 3, (i + 2) % 3'),
    ('shallow = dual_pow((0, 1), 1)', 'shallow = dual_pow((0, 1), 2)'),
]


def flags():
    f = sys.flags
    return f.dont_write_bytecode, f.no_site, f.optimize


def mutate():
    src = Path(__file__).read_bytes().decode('ascii')
    code, marker, rest = src.partition('MUT = [')
    inherited = []
    b, s, lev = flags()
    if b:
        inherited.append('-B')
    if s:
        inherited.append('-S')
    if lev:
        inherited.append('-' + 'O' * lev)
    env = dict(os.environ, AUDIT_CHILD_FLAGS='%d,%d,%d' % (b, s, lev))
    with tempfile.TemporaryDirectory(prefix='nguyen-physical-') as folder:
        path = Path(folder).joinpath('trial.py')
        def execute(data):
            path.write_bytes(data.encode('ascii'))
            return subprocess.run([sys.executable] + inherited + [str(path), '--child'], env=env,
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
        base = execute(src)
        check((base.returncode, base.stdout, base.stderr) == (0, b'valid\n', b''), 'baseline child')
        for i, (a, z) in enumerate(MUT):
            check(code.count(a) == 1, 'ambiguous line ' + str(i + 1))
            v = code.replace(a, z)
            check(len(v.splitlines()) == len(code.splitlines()), 'line count')
            check(sum(q != t for q, t in zip(v.splitlines(), code.splitlines())) == 1, 'single changed line')
            res = execute(v + marker + rest)
            check(res.returncode == 19 and res.stdout.startswith(b'math mismatch: ') and not res.stderr,
                  'uncaught mutation ' + str(i + 1) + ' ' + repr((res.returncode, res.stdout, res.stderr)))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    if sys.argv[1:] == ['--child']:
        check(os.environ.get('AUDIT_CHILD_FLAGS') == '%d,%d,%d' % flags(), 'child runtime flags')
        try:
            run()
        except Disagreement as e:
            print('math mismatch:', e)
            return 19
        print('valid')
        return 0
    if sys.argv[1:] not in ([], ['--mutate']):
        return 2
    print('chart(pts,jets,identities); incidence(lines,planes,special); mixed(pts,units); factors; HF; slopes')
    print(run())
    if sys.argv[1:]:
        mutate()
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
