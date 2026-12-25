from math import isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys


def check(flag, tag):
    if not flag:
        print('MATH_FAIL:' + tag)
        raise SystemExit(73)


def cf():
    for r in range(2, 101):
        k = r * (r + 2)
        # 1 over W = (r*r + 2*r + r*sqrt(r*r+4*r)) over 2.
        sq = r * r * (r * r + 4 * r)
        base = r * r + 2 * r
        check(pow(2 * (k - 1) - base, 2) < sq < pow(2 * k - base, 2), 'T2')
        # Fixed point F_b and rational interval lower endpoint p over q.
        p, q = 1, r + 1
        check(r * p * (p + q) < q * q, 'T2')
        check(r * 1 * (1 + r) > r * r, 'T2')
        # Explicit rational endpoints for the even two-sum gap.
        j = 4 if r < 4 else 3
        l1 = (q * (2 * p + (2 + j) * q), (2 * q + p) * (j * q + p))
        l2 = (r, r + 2)
        u1 = (r, r + 1)
        u2 = (r * (2 + (1 + j) * r), (2 * r + 1) * ((j - 1) * r + 1))
        for x, y in (l1, l2):
            for z, w in (u1, u2):
                check(x * w < z * y, 'T2')
        for b in (1, 2, 13):
            h = r * b + 1
            check(b * r + 1 == h and b * (r * (b + 1) + 1) + 1 == (b + 1) * h, 'T2')
        # An explicit search for a certified finite alphabet using only integer square roots.
        scale = 1 << 72
        def lower(n):
            return divmod(isqrt((r * r * n * n + 4 * r * n) * scale * scale) - r * n * scale, 2 * r)[0]
        top_a = lower(1) + 1
        n = 2
        while True:
            width = lower(n) - top_a
            if k * width > scale and (k - 1) * width * (n - 1) > n * (scale - width):
                break
            n *= 2
            check(n <= 1 << 26, 'T2')
        for dig in (1, n):
            y = lower(dig)
            check(r * y * (dig * scale + y) <= dig * scale * scale, 'T2')
            check(r * (y + 1) * (dig * scale + y + 1) > dig * scale * scale, 'T2')
    # Finite alphabet binary cuts: compare right-bridge factors by clearing denominators.
    for n in range(3, 16):
        for b in range(1, n):
            w, q = 1, 7
            right = ((n - b - 1) * q + w) * b
            check(right >= (w * (n - 1) if b == n - 1 else w * n), 'T2')


MUTATIONS = (
    ('k = r * (r + 2)', 'k = r * (r + 1)'),
    ('sq = r * r * (r * r + 4 * r)', 'sq = r * r * (r * r + 5 * r)'),
    ('base = r * r + 2 * r', 'base = r * r + 3 * r'),
    ('p, q = 1, r + 1', 'p, q = 1, r'),
    ('l2 = (r, r + 2)', 'l2 = (r + 2, r + 2)'),
    ('u1 = (r, r + 1)', 'u1 = (r, r + 2)'),
    ('h = r * b + 1', 'h = r * b + 2'),
    ('((n - b - 1) * q + w)', '((n - b - 2) * q + w)'),
)

def worker(path, mode, args):
    return run([sys.executable, '-B', '-S'] + mode + [str(path)] + args, capture_output=True, timeout=140)


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    args = sys.argv[1:]
    if args == ['clean']:
        cf()
        print('SKARKA_TUREK_39172_OK')
        return
    if args == ['mut']:
        cf()
        return
    if args:
        raise SystemExit(2)
    source = Path(__file__).resolve()
    raw = source.read_bytes()
    check(not any(c > 127 or c in (13, 47, 92) for c in raw), 'FORMAT')
    check(max(map(len, raw.splitlines())) <= 115 and bytes((42, 42)) not in raw, 'FORMAT')
    code = raw.decode('ascii')
    core, sep, tail = code.partition('MUTATIONS = (')
    check(bool(sep), 'FORMAT')
    modes = ([], ['-O'])
    clean = [worker(source, mode, ['clean']) for mode in modes]
    for got in clean:
        check(got.returncode == 0 and not got.stderr, 'BASE')
    check(clean[0].stdout == clean[1].stdout, 'BYTES')
    with TemporaryDirectory() as td:
        path = Path(td).joinpath('change.py')
        for pos, (old, new) in enumerate(MUTATIONS):
            check(core.count(old) == 1 and old != new, 'LOCUS' + str(pos))
            path.write_bytes((core.replace(old, new, 1) + sep + tail).encode('ascii'))
            for mode in modes:
                got = worker(path, mode, ['mut'])
                expect = ('MATH_FAIL:T2' + chr(10)).encode('ascii')
                check((got.returncode, got.stdout, got.stderr) == (73, expect, b''), 'KILL' + str(pos))
    sys.stdout.write(clean[0].stdout.decode('ascii'))
    print('PHYSICAL', len(MUTATIONS), 'EACH_MODE', 'STDOUT_IDENTICAL')


if __name__ == '__main__':
    main()
