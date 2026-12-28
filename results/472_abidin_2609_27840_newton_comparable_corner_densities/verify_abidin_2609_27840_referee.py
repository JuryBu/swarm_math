"""Independent rational certificates for corner recognition. No input files or packages."""
import ast
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
import subprocess
import sys
import tempfile


class Invalid(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Invalid(label)


def rounded(x, n):
    d = n * n  #@01
    return 1 + Q((x - 1) * d // 1, d)  #@02


def gamma(n):
    return (1 + Q(1, n * n)) ** (2 * n)  #@03


def mon(u, v, i, j):
    return u ** i * v ** j  #@04


def round_audit():
    count = 0
    for n in (1, 2, 3, 5):
        step = Q(1, n * n)
        pairs = [(1 + step * Q(63, 64), 1 + step * Q(127, 128)),
                 (2 - step * Q(1, 9), 2 + step), (Q(3), Q(1))]
        need(gamma(n) == Q(n * n + 1, n * n) ** (2 * n), 'grid')
        for x, y in pairs:
            u, v = rounded(x, n), rounded(y, n)
            need(u <= x < u + step and v <= y < v + step, 'grid')
            need((n * n * u).denominator == (n * n * v).denominator == 1, 'grid')
            for i, j in product(range(n + 1), repeat=2):
                a, b = mon(u, v, i, j), mon(x, y, i, j)
                need(b == x ** i * y ** j and a <= b <= gamma(n) * a, 'grid')
                count += 1
        for i, j in product(range(n + 1), repeat=2):
            masses = (Q(1, 3), Q(7, 5), Q(11, 4))
            pre = sum(m * x ** i * y ** j for (x, y), m in zip(pairs, masses))
            post = sum(m * mon(rounded(x, n), rounded(y, n), i, j) for (x, y), m in zip(pairs, masses))
            pushed = gamma(n) * post  #@05
            need(pre <= pushed <= gamma(n) * pre, 'grid')
    return count


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def certify(points, idx, d, weights, low, high, goal):
    cols = [[mon(x, y, i, j) for i, j in idx] for x, y in points]
    primal = [dot(col, weights) for col in zip(*cols)]  #@06
    need(all(w >= 0 for w in weights + high + low), 'lp')
    need(all(t <= z <= goal * t for t, z in zip(d, primal)), 'lp')
    gap = [v - u for u, v in zip(low, high)]  #@07
    need(all(dot(gap, col) >= 0 for col in cols), 'lp')
    need(dot(high, d) == 1 and dot(low, d) == goal, 'lp')
    return goal


def lp_audit():
    pts = list(product((1, 2), repeat=2))
    idx = list(product((0, 1), repeat=2))
    lo = [0, 0, 0, Q(1, 2)]  #@08
    hi = [0, 1, 0, 0]  #@09
    a = certify(pts, idx, [1, 1, 1, 4], [0, 0, 0, 1], lo, hi, 2)
    m = Q(9, 8)
    pts = list(product((Q(4 + k, 4) for k in range(5)), (1,)))
    # Here all y exponents are copies at v=1; a dual using only j=0 extends to every grid v.
    weights = [Q(171, 322), Q(153, 322), 0, 0, 0]  #@10
    lo = [0, Q(144, 161), 0]  #@11
    hi = [Q(80, 161), 0, Q(64, 161)]  #@12
    b = certify(pts, [(0, 0), (1, 0), (2, 0)], [1, m, m * m], weights, lo, hi, Q(162, 161))
    # Nonnegative grid dual polynomial is negative at the off-grid atom; continuous optimum exactly 1.
    need((m - 1) * (m - Q(5, 4)) == Q(-1, 64), 'lp')
    need(all(mon(m, 1, i, j) == m ** i for i, j in product(range(3), repeat=2)), 'lp')
    # For n=1 bi-affinity permits replacement by a convex combination of four corner evaluations.
    x, y = Q(13, 8), Q(4, 3)
    w = [(2 - x) * (2 - y), (2 - x) * (y - 1), (x - 1) * (2 - y), (x - 1) * (y - 1)]
    need(all(dot(w, [u ** i * v ** j for u, v in product((1, 2), repeat=2)]) == x ** i * y ** j
             for i, j in idx), 'lp')
    return str(a) + ',' + str(b)


def candidates(terms):
    out = set()
    for a, b, k in terms:
        for c, d, ell in terms:
            if k != ell:
                s, t = Q(a - c, k - ell), Q(b - d, k - ell)  #@13
                if min(s, t) >= 0:  #@14
                    out.add((s, t))
    return out


def atom_audit():
    terms = {(1, 2, 3): 1, (1, 2, 2): 1, (0, 0, 1): -1, (0, 0, 0): -1}
    # Include equal degrees and a mixed-sign candidate in a separate combinatorial control.
    need(candidates([(2, 0, 1), (0, 1, 0), (2, 2, 1)]) == {(2, 1)}, 'atom')
    need((Q(1, 2), 1) in candidates(terms), 'atom')
    h = 2
    orders = {u: u[2] * h - 2 * u[0] - u[1] for u in terms}  #@15
    W = max(orders.values())  #@16
    face = [u for u in terms if orders[u] == W]
    k0 = min(u[2] for u in face)  #@17
    need(sorted(t[2] for t in face) == [1, 3] and k0 == 1, 'atom')
    gaps = []
    for n in (4, 8, 16, 32, 64):
        x, y = Q(1, 2 ** (2 * n)), Q(1, 2 ** n)
        top = Q(2 ** (2 * n))
        for w in (Q(1), Q(1, n)):
            T = top * w
            poly = sum(c * x ** a * y ** b * T ** k for (a, b, k), c in terms.items())
            den = top * w ** k0  #@18
            residual = Q(poly, den)
            principal = w * w - 1  #@19
            rem = Q(w - w ** (-1), top)  #@20
            need(residual == principal + rem, 'atom')
            if w == 1:
                need(residual == 0, 'atom')
            else:
                need(-2 < residual < 0 and rem < 0, 'atom')
                gaps.append(abs(rem))
    need(all(a > b for a, b in zip(gaps, gaps[1:])), 'atom')
    return (k0, len(gaps))


def valley(x, y):
    num = (y - 2 * x) ** 2 + x ** 4  #@21
    return Q(num, x ** 2 * y ** 2)  #@22


def finite(x, y):
    return x ** (-2) + y ** (-2)  #@23


def ray_audit():
    for n in (3, 6, 12):
        x = Q(1, 2 ** n)
        need(Q(valley(x, 2 * x), finite(x, 2 * x)) == Q(x * x, 5), 'ray')
        for p, r, lead in [(1, 3, 4), (3, 1, 1), (2, 2, 1)]:
            X, Y = x ** p, x ** r
            h = 2 * max(p, r)  #@24
            scaled = valley(X, Y) * x ** h
            if p == r:
                need(scaled == 1 + X * X, 'ray')
            else:
                need(abs(scaled - lead) <= 6 * x ** abs(p - r), 'ray')
    # Support midpoint cannot exceed mean of endpoint values.
    def inv_order(p, r):
        return min(p, r)  #@25
    need(2 * inv_order(2, 2) > inv_order(1, 3) + inv_order(3, 1), 'ray')
    return 9


def tangent(x, z):
    return 1 + Q(z ** 2, x)  #@26


def tangential_audit():
    for n in (3, 8, 21, 40):
        z = Q(1, 2 ** n)
        x = z ** 4  #@27
        need(tangent(x, 0) == 1 and tangent(x, z) - 1 == 4 ** n, 'slice')
        good = Q(2 + z, 2 - z)  #@28
        need(1 < good < 2 and (2 - z) * good == 2 + z, 'slice')
    return 4


def tail_audit():
    # Finite exact tail arrays extended constantly forever, giving an atom at depth zero.
    # Test a steep profile, a zero endpoint mass, and plateau-only and mixed examples.
    count = 0
    for seq in ([64, 32, 16, 8, 8, 4, 3, 2], [9] * 8, [32, 16, 8, 4, 2, 1, 1, 0]):
        ds = [a - b for a, b in zip(seq, seq[1:])]  #@29
        terminal = seq[-1]  #@30
        total = sum(ds) + terminal
        need(total == seq[0] and min(ds) >= 0, 'tail')
        for j in range(len(seq)):
            need(sum(ds[j:]) + terminal == seq[j], 'tail')
        # Only the positive-terminal profiles satisfy a fixed shell constant forever on these examples.
        if terminal == 0:
            continue
        K = 2
        need(all(seq[j] <= K * seq[j + 1] for j in range(7)), 'tail')
        for j, factor in product(range(1, 6), [Q(1), Q(3, 2), Q(7, 4)]):
            s = (2 ** j) * factor
            lower = upper = Q(terminal)
            for k, mass in enumerate(ds):
                t = Q(s, 2 ** k)  #@31
                # Bernoulli/exponential inequalities (1-t/N)^N <= exp(-t) <= (1+t/N)^(-N).
                N = 128
                lo = (1 - Q(t, N)) ** N  #@32
                hi = (1 + Q(t, N)) ** (-N)  #@33
                need(0 < lo <= hi <= 1 and (not k == j or t == factor), 'tail')
                lower += mass * lo
                upper += mass * hi
            ub = 1 + sum(Q(K ** i, 2 ** (2 ** i)) for i in range(1, j + 1))
            need(Q(seq[j], 9) <= lower <= upper <= seq[j] * ub, 'tail')
            count += 1
    for i in range(2, 7):
        a = Q(3 ** i, 2 ** (2 ** i))
        b = Q(3 ** (i + 1), 2 ** (2 ** (i + 1)))
        need(b * 2 ** (2 ** i) == 3 * a and 2 * b < a, 'tail')
    return count


def geometry_audit():
    for x, y in product([Q(1, 3), Q(2, 7), Q(1, 19)], repeat=2):
        imag = 2 * x * y  #@34
        norm = (x * x + y * y) ** 2  #@35
        need(Q(4 * (x * x + y * y), imag * imag) == finite(x, y), 'geom')
        kernel = Q(imag, norm)  #@36
        need(kernel * (x ** 4 + 2 * x * x * y * y + y ** 4) == 2 * x * y, 'geom')
        if x == y:
            need(2 * x * x * kernel == 1, 'geom')
    return 9


def math_run():
    return ('round=%s lp=%s atom=%s rays=%s slice=%s tail=%s geom=%s'
            % (round_audit(), lp_audit(), atom_audit(), ray_audit(),
               tangential_audit(), tail_audit(), geometry_audit()))


# Each replacement changes only executable mathematics, not a test assertion or a frozen checksum.
MUT = [
    ('n * n', 'n', 'grid'), ('// 1', '// 2', 'grid'), ('2 * n', 'n', 'grid'),
    ('v ** j', 'v ** i', 'grid'), ('gamma(n) * post', 'post', 'grid'),
    ('dot(col, weights)', 'dot(col, weights) + 1', 'lp'), ('v - u', 'u - v', 'lp'),
    ('Q(1, 2)', 'Q(1, 3)', 'lp'), ('0, 1, 0, 0', '1, 0, 0, 0', 'lp'),
    ('171, 322', '170, 322', 'lp'), ('144, 161', '145, 161', 'lp'), ('80, 161', '79, 161', 'lp'),
    ('a - c', 'c - a', 'atom'), ('min(s, t)', 'max(s, t)', 'atom'),
    ('- 2 * u[0]', '+ 2 * u[0]', 'atom'), ('max(', 'min(', 'atom'), ('min(', 'max(', 'atom'),
    ('top * w', 'top + w', 'atom'), ('w * w', 'w + w', 'atom'), ('w ** (-1)', 'w', 'atom'),
    ('y - 2 * x', 'y - x', 'ray'), ('y ** 2', 'y', 'ray'), ('x ** (-2)', 'x ** (-1)', 'ray'),
    ('max(', 'min(', 'ray'), ('min(', 'max(', 'ray'), ('z ** 2', 'z ** 3', 'slice'),
    ('z ** 4', 'z ** 5', 'slice'), ('2 - z', '2 + z', 'slice'),
    ('a - b', 'b - a', 'tail'), ('seq[-1]', 'seq[0]', 'tail'), ('2 ** k', '2 ** (k + 1)', 'tail'),
    ('1 - Q', '1 + Q', 'tail'), ('(-N)', '(N)', 'tail'), ('2 * x * y', 'x * y', 'geom'),
    ('** 2', '** 3', 'geom'), ('Q(imag, norm)', 'Q(norm, imag)', 'geom')
]


def lint(raw):
    need(raw.endswith(b'\n') and b'\r' not in raw and not raw.startswith(b'#!'), 'format')
    need(max(map(len, raw.splitlines())) <= 115, 'width')
    tree = ast.parse(raw.decode('ascii'))
    need(not any(isinstance(x, (ast.Div, ast.Assert)) or
                 (isinstance(x, ast.Constant) and isinstance(x.value, float)) for x in ast.walk(tree)), 'ast')


def physical(raw, line):
    lines = raw.decode('ascii').splitlines(True)
    with tempfile.TemporaryDirectory() as td:
        p = Path(td).joinpath('physical.py')
        def both(data):
            p.write_bytes(data)
            runs = []
            for flags in ([], ['-O']):
                v = subprocess.run([sys.executable, '-B', '-S'] + flags + [str(p), '--child'],
                                   stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
                need(not v.stderr, 'child-stderr')
                runs.append((v.returncode, v.stdout, sha256(v.stdout).hexdigest()))
            need(runs[0] == runs[1], 'child-mode')
            return runs[0][:2]
        need(both(raw) == (0, (line + '\n').encode('ascii')), 'baseline')
        hashes = set()
        for n, (a, b, expected) in enumerate(MUT, 1):
            tag = '  #@%02d\n' % n
            ix, = (i for i, s in enumerate(lines) if s.endswith(tag))
            need(lines[ix].count(a) == 1, 'edit-site')
            mutant = lines.copy()
            mutant[ix] = lines[ix].replace(a, b, 1)
            data = ''.join(mutant).encode('ascii')
            hashes.add(sha256(data).digest())
            parsed = both(data)
            if parsed != (9, ('FAIL ' + expected + '\n').encode('ascii')):
                raise Invalid('survivor-or-wrong-gate-' + str(n) + ':' + repr(parsed))
        need(len(hashes) == len(MUT) >= 30, 'mutants')


def main():
    for out in (sys.stdout, sys.stderr):
        out.reconfigure(encoding='utf-8', errors='strict', newline='\n')
    args = sys.argv[1:]
    need(args in ([], ['--mutations'], ['--child']), 'arguments')
    raw = Path(__file__).read_bytes()
    if args != ['--child']:
        lint(raw)
    line = math_run()
    if args == ['--mutations']:
        physical(raw, line)
    print(line)


if __name__ == '__main__':
    try:
        main()
    except Invalid as err:
        print('FAIL ' + str(err))
        sys.exit(9)
