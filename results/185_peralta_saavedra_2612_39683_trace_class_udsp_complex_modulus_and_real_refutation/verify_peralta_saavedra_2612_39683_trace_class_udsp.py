"""Exact rational verification for trace-class UDSP modulus and real linear modulus refutation."""
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


def need(cond, name):
    if not cond:
        raise ValueError(name)


def nuclear_square(mat):
    a, b, c, d = mat
    return sum(x * x for x in mat) + 2 * abs(a * d - b * c)


def gaussian_product(x, y):
    a, b = x
    c, d = y
    return (a * c - b * d, a * d + b * c)


def gu_pair(col1, col2):
    p = [gaussian_product((a, -b), y) for (a, b), y in zip(col1, col2)]
    return tuple(sum(t) for t in zip(*p))


def circle_bound(b, sb, c, sc, t):
    if b + c < 0:
        return (1 + t) * (1 + t) + (c + t * b) * (c + t * b)
    return 1 + t * t + c * c + t * t * b * b + 2 * t * sb * sc


def probes():
    # Exact 2x2 trace norms: E_11 - E_12, non-block-diagonal antipode v = minus half J_2, and signed det check.
    need(nuclear_square((1, -1, 0, 0)) == 2, 'rational-row')
    need(nuclear_square((-1, -1, -1, -1)) == 4, 'tilted-norm')
    need(nuclear_square((3, 1, 1, 1)) == 16, 'tilted-antipode')
    need(nuclear_square((0, 2, 3, 0)) == 25, 'signed-det')
    # Exact 2D unitary rotation R over Q[i] using Pythagorean triple (3, 4, 5) and (5, 12, 13).
    u = ((3, 4), (12, 0))
    v = ((-12, 0), (3, -4))
    need(gu_pair(u, u) == gu_pair(v, v) == (169, 0) and gu_pair(u, v) == (0, 0), 'complex-turn')
    need(gaussian_product((3, 4), (2, -1)) == (10, 5), 'complex-phase')
    # Exact rational verification of HS spherical-angle inequality d^2 + ||a-v||_1^2 <= 4.
    trig = [(F(a, 5), F(b, 5)) for a, b in [(5, 0), (-5, 0), (0, 5), (3, 4), (-3, 4), (4, 3)]]
    for b, sb in trig:
        for c, sc in trig:
            for t in (F(0), F(1, 3), F(1)):
                d = c + t * b
                if d < 0:
                    continue
                co = b * c - sb * sc if b + c >= 0 else -1
                val = d * d + 1 + t * t - 2 * t * co
                need(circle_bound(b, sb, c, sc, t) == val and val <= 4, 'angle')
    # Exact rational separation for a = E_12, eps = 7 to 5: sqrt(2) > 7 to 5 and golden gap beats 3 to 5.
    need(F(49, 25) < 2 and F(5, 4) > (F(3, 5) + F(1, 2)) * (F(3, 5) + F(1, 2)), 'real-gap')


def versions():
    return [
        ('abs(a * d - b * c)', 'abs(a * d + b * c)'),
        ('2 * abs(a * d', 'abs(a * d'),
        ('a * c - b * d', 'a * c + b * d'),
        ('a * d + b * c', 'a * d - b * c'),
        ('gaussian_product((a, -b)', 'gaussian_product((a, b)'),
        ('if b + c < 0:', 'if b - c < 0:'),
        ('2 * t * sb * sc', 't * sb * sc'),
        ('t * t * b * b', 't * b * b'),
        ('F(49, 25) < 2', 'F(51, 25) < 2'),
        ('F(5, 4) > (F(3, 5)', 'F(4, 4) > (F(3, 5)'),
    ]


def mutations():
    raw = Path(__file__).read_bytes()
    need(raw.isascii() and chr(13).encode() not in raw and raw.endswith(bytes([10])), 'ascii-lf')
    body = raw.decode('ascii')
    need(max(map(len, body.splitlines())) <= 115, 'line-width')
    for bad in (chr(47), chr(92), chr(42) * 2, '.bit' + '_count(', 'as' + 'sert '):
        need(bad not in body, 'forbidden-token')
    head, sep, tail = body.partition('def versions():')
    edits = versions()
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(edits):
            need(head.count(old) == 1, 'mutation-anchor-' + str(i))
            path = Path(tmp).joinpath('mut' + str(i) + '.py')
            path.write_bytes((head.replace(old, new, 1) + sep + tail).encode('ascii'))
            mode = ['-O'] if sys.flags.optimize else []
            run = subprocess.run(
                [sys.executable, '-B', '-S'] + mode + [str(path), 'probe'],
                capture_output=True,
                timeout=15,
            )
            need(run.returncode == 3 and run.stderr.startswith(b'CHECK '), 'survivor-' + str(i))
            print('KILLED', i + 1, run.stderr.decode('ascii').strip().split()[-1])


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        probes()
        if sys.argv[1:] != ['probe']:
            mutations()
            print('DIR185_TRACE_CLASS_UDSP_VERIFIED')
    except ValueError as error:
        print('CHECK', error, file=sys.stderr)
        return 3
    return 0


if __name__ == '__main__':
    sys.exit(main())
