import ast
import collections
import io
import math
from fractions import Fraction as Q
from pathlib import Path
import subprocess
import sys
import tempfile
import tokenize


class Mismatch(Exception):
    pass


def need(label, value):
    if not value:
        raise Mismatch(label)


def radial(s, d, m):
    return math.prod((s - 2*j) * (s + d - 2 - 2*j) for j in range(m))


def factors(x, a, m):
    return math.prod((a + 2*j)**2 - x*x for j in range(m))


def energy_symbol(x, a, d, m):
    k = m // 2
    mode = radial(x - a, d, k)
    if m % 2:
        mode *= x - a - 2*k
    return mode


def indicial(d, m):
    nonnegative = [2*j for j in range(m)]
    negative = [2 + 2*j - d for j in range(m)]
    return nonnegative, negative


def check_symbols(d, m, a):
    # Both sides are polynomials of degree at most 2m; 2m+1 nodes suffice.
    for i in range(2*m + 1):
        x = Q(3*i + 1, 7)
        lhs = (-1)**m * radial(x - a, d, m)
        need('factor', lhs == factors(x, a, m))
        need('energy', lhs == energy_symbol(x, a, d, m) * energy_symbol(-x, a, d, m))
    pos, neg = indicial(d, m)
    need('roots', len(set(pos + neg)) == 2*m and min(pos) == 0 and max(neg) < 0)
    need('roots', all(radial(s, d, m) == 0 for s in pos + neg))
    need('roots', min(neg) == 2 - d and max(pos) == 2*m - 2)


def bubble_step(terms, a, d, eps):
    # z=eps^2+r^2. Current term is eps^a * coefficient * z^(-a-j).
    out = collections.defaultdict(int)
    for j, c in terms.items():
        s = a + j
        out[j+1] += c * 2*s*(d - 2*s - 2)
        out[j+2] += c * 4*s*(s+1)*eps**2
    return {j: c for j, c in out.items() if c}


def check_bubble(d, m, a, p):
    product = math.prod(d + 2*j for j in range(-m, m))
    need('bubble', product > 0 and a*p == a + 2*m)
    for eps in (Q(1), Q(3, 5), Q(7, 3)):
        terms = {0: Q(1)}
        for _ in range(m):
            terms = bubble_step(terms, a, d, eps)
        need('bubble', terms == {2*m: product * eps**(2*m)})
    # No fractional power evaluation: scalar P^h has unit PDE coefficient iff h+1=hp.
    h = Q(a, 2*m)
    need('bubble', h + 1 == h*p)


def check_inverse(d, m):
    for n in range(0, 18, 2):
        coeff = Q(1, (n + d)*(n + 2))
        second = (n+2)*(n+1)*coeff
        flux = (n+2)*coeff
        average = Q(1, n + d)
        need('inverse', flux == average)
        need('inverse', second == 1 - (d-1)*average)
        need('inverse', radial(n+2, d, 1)*coeff == 1)
        if n == 0:
            need('inverse', second == Q(1, d))
        c = Q(1)
        for j in range(m):
            s = n + 2*j
            c *= Q(1, (s+d)*(s+2))
        need('inverse', c*radial(n+2*m, d, m) == 1)


def gegen(k, d):
    # Monic Gegenbauer from the ordinary degree-k Sturm-Liouville equation.
    g = [Q(0)] * (k+1)
    g[k] = Q(1)
    for i in range(k-2, -1, -2):
        num = (i+2)*(i+1)*g[i+2]
        den = i*(i+d-1) - k*(k+d-1)
        g[i] = Q(num, den)
    return g


def t_step(g, b):
    out = [Q(0)] * len(g)
    for i, c in enumerate(g):
        out[i] += (i*(i-1) + 2*(b+1)*i + b*(b+1))*c
        if i >= 2:
            out[i-2] -= i*(i-1)*c
    return out


def check_spectrum(d, m, a, p):
    values = []
    for k in range(8):
        g = gegen(k, d)
        v = list(g)
        for j in range(m):
            v = t_step(v, a+2*j)
        lam = math.prod(k+a+j for j in range(2*m))
        need('spectrum', v == [lam*c for c in g])
        values.append(lam)
    need('spectrum', values[1] == p*values[0])
    gap = Q(2*m*values[1], a+1)
    need('spectrum', values[2] - p*values[0] == gap and gap > 0)
    need('spectrum', all(s > t for s, t in zip(values[1:], values)))


def check_tail(d, m):
    rate = d - 2*m
    ends = []
    c = Q(1)
    for j in range(m+1):
        # For the j-th derivative multiply successive leading power factors.
        need('tail', c == (-1)**j * math.prod(rate+i for i in range(j)))
        bound = 2*(rate+j)-1
        for beta in (bound-1, bound, bound+1, d-1):
            exponent = beta - 2*(rate+j)
            need('tail', (exponent < -1) == (beta < bound))
            need('tail', (exponent == -1) == (beta == bound))
        ends.append(d-1 < bound)
        c *= -rate-j
    need('tail', all(ends) == (d > 4*m))
    need('tail', (d-1 - 2*rate == -1) == (d == 4*m))


def audit():
    count = 0
    for m in range(1, 7):
        for delta in (Q(1, 13), Q(3, 2), Q(2), 2*m-Q(1, 2), 2*m, 2*m+Q(1, 2), 200*m+Q(1, 3)):
            d = 2*m+delta
            a = Q(d, 2)-m
            p = Q(d+2*m, d-2*m)
            eta = Q(a+Q(a, p), 2)
            need('rates', 0 < a and Q(a, p) < eta < a < p*eta)
            need('rates', a*(p+1) == d)
            check_symbols(d, m, a)
            check_bubble(d, m, a, p)
            check_inverse(d, m)
            check_spectrum(d, m, a, p)
            check_tail(d, m)
            count += 1
    return count


# Each tuple edits exactly one physical source line above this delimiter.
EDITS = (
    ('factor', '(s - 2*j)', '(s + 2*j)'),
    ('factor', '(s + d - 2 - 2*j)', '(s + d - 1 - 2*j)'),
    ('factor', '(a + 2*j)**2', '(a + 3*j)**2'),
    ('factor', '- x*x for j', '+ x*x for j'),
    ('factor', '(-1)**m * radial', '(-1)**(m+1) * radial'),
    ('energy', 'mode = radial(x - a,', 'mode = radial(x + a,'),
    ('energy', 'mode *= x - a - 2*k', 'mode *= x - a - 3*k'),
    ('energy', 'if m % 2:', 'if m % 2 == 0:'),
    ('roots', 'nonnegative = [2*j ', 'nonnegative = [3*j '),
    ('roots', 'negative = [2 + 2*j - d', 'negative = [2 + 2*j + d'),
    ('roots', 'negative = [2 + 2*j - d', 'negative = [1 + 2*j - d'),
    ('roots', 'negative = [2 + 2*j - d', 'negative = [2 - 2*j - d'),
    ('bubble', 's = a + j', 's = a - j'),
    ('bubble', 'c * 2*s*(d - 2*s - 2)', 'c * 2*s*(d - 2*s - 1)'),
    ('bubble', 'out[j+1] +=', 'out[j+3] +='),
    ('bubble', 'out[j+2] +=', 'out[j+3] +='),
    ('bubble', 'c * 4*s*(s+1)', 'c * 4*s*(s-1)'),
    ('bubble', '*(s+1)*eps**2', '*(s+1)*eps'),
    ('bubble', 'product = math.prod(d + 2*j', 'product = math.prod(d - 2*j'),
    ('bubble', 'h = Q(a, 2*m)', 'h = Q(2*m, a)'),
    ('inverse', 'coeff = Q(1, (n + d)*(n + 2))', 'coeff = Q(1, (n + d)*(n + 3))'),
    ('inverse', 'second = (n+2)*(n+1)', 'second = (n+2)*(n+2)'),
    ('inverse', 'flux = (n+2)*coeff', 'flux = (n+1)*coeff'),
    ('inverse', 'average = Q(1, n + d)', 'average = Q(1, n + d + 1)'),
    ('inverse', '1 - (d-1)*average', '1 + (d-1)*average'),
    ('inverse', 'c *= Q(1, (s+d)*(s+2))', 'c *= Q(1, (s+d)*(s+3))'),
    ('spectrum', 'num = (i+2)*(i+1)', 'num = (i+2)*(i+2)'),
    ('spectrum', 'den = i*(i+d-1)', 'den = i*(i+d+1)'),
    ('spectrum', '2*(b+1)*i + b*(b+1)', '2*(b+2)*i + b*(b+1)'),
    ('spectrum', 'out[i-2] -=', 'out[i-2] +='),
    ('spectrum', 'v = t_step(v, a+2*j)', 'v = t_step(v, a+j)'),
    ('spectrum', 'lam = math.prod(k+a+j', 'lam = math.prod(k+a-j'),
    ('spectrum', 'gap = Q(2*m*values[1], a+1)', 'gap = Q(2*m*values[1], a+2)'),
    ('tail', 'rate = d - 2*m', 'rate = d - m'),
    ('tail', 'c *= -rate-j', 'c *= -rate+j'),
    ('tail', 'bound = 2*(rate+j)-1', 'bound = 2*(rate+j)+1'),
    ('tail', 'ends.append(d-1 < bound)', 'ends.append(d-1 <= bound)'),
    ('tail', 'all(ends) == (d > 4*m)', 'all(ends) == (d >= 4*m)'),
    ('rates', 'p = Q(d+2*m, d-2*m)', 'p = Q(d+m, d-2*m)'),
    ('rates', 'eta = Q(a+Q(a, p), 2)', 'eta = Q(a, p)'),
)


def static(data):
    data.decode('ascii')
    need('layout', data.endswith(b'\n') and b'\r' not in data and not data.startswith(b'#!'))
    need('width', max(map(len, data.splitlines())) <= 115)
    for node in ast.walk(ast.parse(data)):
        need('syntax', not isinstance(node, (ast.Div, ast.Assert)))
        if isinstance(node, ast.Constant):
            need('literal', type(node.value) not in (float, complex))
    for tok in tokenize.tokenize(io.BytesIO(data).readline):
        if tok.type == tokenize.NUMBER:
            need('numbers', tok.string.isdigit())


def flags():
    opts = []
    if sys.flags.dont_write_bytecode:
        opts.append('-B')
    if sys.flags.no_site:
        opts.append('-S')
    opts += ['-O'] * sys.flags.optimize
    return opts


def verify_mutants():
    src = Path(__file__).read_bytes()
    static(src)
    head, sep, tail = src.decode('ascii').partition('# Each tuple edits')
    need('delimiter', len(sep) > 0)
    with tempfile.TemporaryDirectory() as folder:
        for idx, (label, old, new) in enumerate(EDITS):
            need('unique ' + old, head.count(old) == 1)
            edit = head.replace(old, new) + sep + tail
            path = Path(folder, 'case_%02d.py' % idx)
            path.write_bytes(edit.encode('ascii'))
            need('physical', sum(a != b for a, b in zip(src.splitlines(), path.read_bytes().splitlines())) == 1)
            args = [sys.executable] + flags() + [str(path), 'case', ','.join(flags())]
            proc = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
            expected = ('MISMATCH ' + label + '\n').encode('ascii')
            need('mutant %d %s' % (idx+1, old), (proc.returncode, proc.stdout, proc.stderr) == (9, expected, b''))
    return len(EDITS)


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    if sys.argv[1:2] == ['case']:
        need('runtime', ','.join(flags()) == sys.argv[2])
        audit()
        return 0
    count = audit()
    killed = verify_mutants()
    print('PASS real dimensions: %d parameter pairs; m=1..6; modes=0..7' % count)
    print('PASS log symbol, energies, Euler, scaled bubble, regular inverse, shifted spectrum, tails')
    print('PASS %d single-line disk mutants rejected by their designated mathematical gates' % killed)
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except Mismatch as error:
        print('MISMATCH ' + str(error))
        sys.exit(9)
