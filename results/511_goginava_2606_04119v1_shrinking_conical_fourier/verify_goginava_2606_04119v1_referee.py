"""Exact algebraic regression checks for thin rectangular Fourier windows."""
import hashlib
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


class Failed(Exception):
    pass


def need(x):
    if not x:
        raise Failed()


def width(n, t):
    return (n * t.numerator) // t.denominator


def omega(i, j, lam):
    return j <= i * (1 + lam(i)) and i <= j * (1 + lam(j))


def overlap(n, w, r):
    return n < r <= n + w


def regions():
    peaks = {4 ** k: F(1) for k in range(1, 4)}
    lam = lambda n: peaks.get(n, F(1, 2 * n))
    for i, j in itertools.product(range(1, 25), repeat=2):
        m, n = sorted((i, j))
        oracle = n - m <= math.floor(m * lam(m))
        need(omega(i, j, lam) == oracle)
    for t in (F(1, 2), F(2, 7), F(1), F(5, 3)):
        for n in range(1, 21):
            w = width(n, t)
            need(w <= n * t < w + 1)
    for h, w in itertools.product(range(1, 6), range(1, 8)):
        n = 2 * (h + w)
        amp = F(2 * w, n)
        seq = lambda i: amp + (3 if i < n - 1 else 0)
        lo = n - w
        need(lo >= h and (n - 2) * seq(n - 2) > (n - 1) * seq(n - 1))
        for i, j in itertools.product(range(lo, n + 1), repeat=2):
            need(omega(i, j, seq) and width(min(i, j), seq(min(i, j))) >= w)
    cases = [[(1, 0), (2, 4), (5, 1), (6, 3)], [(a, a) for a in peaks]]
    k = 2
    giant = []
    for t in (F(1, 13), F(7, 3), F(1 << 48), F(1 << 241)):
        w = width(k, t)
        giant.append((k, w))
        k = 1 + max(2 * k, k + w)
    for bands, d in zip(cases + [giant], (2, 1, 1)):
        critical = {j + u for k, w in bands for j in (k, k + w) for u in (-1, 0, 1)}
        counts = []
        for r in critical:
            got = sum(overlap(k, w, r) for k, w in bands)
            need(got == sum(k + 1 <= r and r - k <= w for k, w in bands))
            counts.append(got)
        need(max(counts) == d)


def kernel(q, a):
    return F(max(0, q - abs(a)), q)


def flat(q, a):
    return 2 * kernel(q, a) - kernel(q // 2, a)


def root_sum(q, terms):
    # Z[X] modulo Phi_q = X^(q/2)+1 for the tested powers of two.
    half = q // 2
    out = [0] * half
    for power, coeff in terms:
        e = power % q
        pos = e % half
        out[pos] += coeff if e < half else -coeff
    return tuple(out)


def fourier():
    for q in (4, 8, 16):
        zero = (0,) * (q // 2)
        one = (1,) + zero[1:]
        for size in range(1, q + 1):
            for a in range(-q, q + 1):
                ct = sum(i - j == a for i, j in itertools.product(range(size), repeat=2))
                need(kernel(size, a) == F(ct, size))
                avg = root_sum(q, ((-a * r, F(ct, size * q)) for r in range(q)))
                need(avg == (one if a == 0 else zero))
        for a in range(-q - 1, q + 2):
            edge = min(1, max(0, F(2 * (q - abs(a)), q)))
            need(flat(q, a) == edge)
        for a in range(-1, q + 1):
            for b in range(-1, q + 1):
                direct = ((r * s - r * a - s * b, 1) for r, s in itertools.product(range(q), repeat=2))
                dft = root_sum(q, direct)
                folded = root_sum(q, [(-a * b, q)])
                need(dft == folded)
                norm = F(1, q * q)
                lhs = tuple(v * norm * flat(q, a) * flat(q, b) for v in dft)
                rhs = root_sum(q, [(-a * b, F(1, q) * flat(q, a) * flat(q, b))])
                need(lhs == rhs)


def rect(x, y, i, j):
    return int(abs(x) <= i and abs(y) <= j)


def diff(x, y, a, b, c, d):
    return rect(x, y, b, d) - rect(x, y, a, d) - rect(x, y, b, c) + rect(x, y, a, c)


def carrier(h, q, j):
    return h + q + 3 * j * q


def reflection(e, s):
    return s * e


def bands():
    q = 8
    hs = (1, 1 + 8 * q + 1, 3 + 16 * q)
    fig = []
    for h, j in itertools.product(hs, range(3)):
        m = carrier(h, q, j)
        need(m == h + (1, 4, 7)[j] * q)
        for a, b in itertools.product(range(1 - q, q), repeat=2):
            for s in (-1, 1):
                x, y = s * (m + a), s * (m + b)
                need(h < abs(x) < h + 8 * q and h < abs(y) < h + 8 * q)
                fig.append((x, y, h, j, a, b, s))
    for h, j in itertools.product(hs, range(3)):
        m = carrier(h, q, j)
        a, b = 2, 4
        low = m - 1
        highx = m + a - 1
        highy = m + b - 1
        terms = []
        want = []
        for x, y, v, k, i, l, s in fig:
            mask = diff(x, y, low, highx, low, highy)
            selected = (v, k) == (h, j) and 0 <= i < a and 0 <= l < b
            need(mask == int(selected))
            if mask:
                # At (1/8, 3/8), use translation (2/8, 1/8) and eta = (1,1,i).
                e = (0, 0, 2)[k] - i * l - 2 * i - l
                terms.append((reflection(e, s) + x + 3 * y, 1))
        for i, l in itertools.product(range(a), range(b)):
            e = (0, 0, 2)[j] + 4 * m - i + 2 * l - i * l
            want.extend(((e, 1), (-e, 1)))
        need(root_sum(q, terms) == root_sum(q, want))


def turn(c, s):
    return -2 * c * s, s * s - c * c


def phases():
    # The two cleared determinant identities have degrees <= 6 in this
    # rational parametrization, so 9 distinct values certify polynomial identity.
    for t in range(-4, 5):
        d = 1 + t * t
        c, s = 1 - t * t, 2 * t
        x, y = turn(c, s)
        need(c * c + s * s == d * d)
        need(x * x + y * y == d ** 4)
        need(c * y + s * x == -c * d * d)
        for u, v in itertools.product(range(-4, 5), repeat=2):
            vals = [u * d * d, (c * u - s * v) * d, x * u + y * v]
            need(8 * max(map(abs, vals)) ** 2 >= (u * u + v * v) * d ** 4)


def covers():
    shifts = {(F(i, 4), F(j, 8)) for i in range(4) for j in range(8)}
    need(len(shifts) == 32)
    for x, y in itertools.product((F(i, 8) for i in range(8)), (F(j, 16) for j in range(16))):
        owners = 0
        for u, v in shifts:
            a, b = (x - u) % 1, (y - v) % 1
            owners += (F(1, 4) <= a < F(1, 2) and F(1, 8) <= b < F(1, 4))
        need(owners == 1)
    need((F(1, 2) - F(1, 4)) * (F(1, 4) - F(1, 8)) == F(1, 32))


def math_checks():
    regions()
    fourier()
    bands()
    phases()
    covers()


# Edit recipes apply only to executable source above this delimiter.
def edits():
    return [
        ('(n * t.numerator)', '(n + t.numerator)'),
        ('// t.denominator', '// (1 + t.denominator)'),
        ('j <= i *', 'j < i *'),
        ('i <= j *', 'i < j *'),
        ('return n < r', 'return n <= r'),
        ('r <= n + w', 'r < n + w'),
        ('n - w\n', 'n - w - n\n'),
        ('k + w)\n', 'k - w)\n'),
        ('return F(max(0, q - abs(a)), q)', 'return F(max(0, q + abs(a)), q)'),
        ('return F(max(0, q - abs(a)), q)', 'return F(max(0, q - abs(a)), q + 1)'),
        ('return 2 * kernel', 'return 3 * kernel'),
        ('- kernel(q // 2, a)', '+ kernel(q // 2, a)'),
        ('half = q // 2', 'half = q'),
        ('pos = e % half', 'pos = (e + 1) % half'),
        ('e < half else -coeff', 'e < half else coeff'),
        ('r * s - r * a', 'r * s + r * a'),
        ('r * a - s * b', 'r * a + s * b'),
        ('norm = F(1, q * q)', 'norm = F(1, q)'),
        ('[(-a * b, q)]', '[(a * b, q)]'),
        ('abs(x) <= i and', 'abs(x) < i and'),
        ('abs(y) <= j)', 'abs(y) < j)'),
        ('- rect(x, y, a, d)', '+ rect(x, y, a, d)'),
        ('- rect(x, y, b, c)', '+ rect(x, y, b, c)'),
        ('+ rect(x, y, a, c)', '- rect(x, y, a, c)'),
        ('3 * j * q', '2 * j * q'),
        ('low = m - 1', 'low = m'),
        ('highx = m + a - 1', 'highx = m + a'),
        ('highy = m + b - 1', 'highy = m + b'),
        ('return s * e', 'return e'),
        ('2 * i - l\n', '2 * i + l\n'),
        ('return -2 * c * s', 'return 2 * c * s'),
        ('s * s - c * c\n', 'c * c - s * s\n'),
        ('F(j, 8)) for i', 'F(j, 4)) for i'),
        ('F(1, 8) <= b <', 'F(1, 8) < b <'),
    ]


def flags():
    return (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)


def campaign():
    text = Path(__file__).read_bytes().decode('ascii')
    head, tail = text.split('# Edit recipes apply only', 1)
    seen = set()
    f = flags()
    opts = (['-B'] if f[0] else []) + (['-S'] if f[1] else []) + ['-O'] * f[2]
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(edits()):
            need(head.count(old) == 1)
            altered = head.replace(old, new)
            need(sum(x != y for x, y in zip(head.splitlines(), altered.splitlines())) == 1)
            data = (altered + '# Edit recipes apply only' + tail).encode('ascii')
            seen.add(hashlib.sha256(data).digest())
            path = Path(tmp).joinpath('variant_%02d.py' % i)
            path.write_bytes(data)
            cmd = [sys.executable] + opts + [str(path), '--worker', ','.join(map(str, f))]
            job = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=90)
            if (job.returncode, job.stdout, job.stderr) != (1, b'failed mathematical check\n', b''):
                print('unexpected variant result:', i, job.returncode)
                raise Failed()
    need(len(seen) == len(edits()))
    return len(seen)


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    worker = sys.argv[1:2] == ['--worker']
    if worker and sys.argv[2:] != [','.join(map(str, flags()))]:
        return 2
    try:
        math_checks()
        if not worker:
            count = campaign()
            print('PASS regions, slabs, lattice, chirp, signed masks, phases, tiling')
            print('Physical single-line mathematical variants rejected:', count)
    except Failed:
        print('failed mathematical check')
        return 1
    return 0


if __name__ == '__main__':
    sys.exit(main())
