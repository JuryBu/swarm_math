import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


class MathFault(Exception):
    pass


def ck(test, label):
    if not test:
        raise MathFault(label)


def bound(k, d):
    m = math.isqrt(d)
    p = (4 * k + 2).bit_length()  # M01
    b = m + 1  # M02
    f = b * (p + b + 1)  # M03
    h = (8 * k + 1) * (16 * (d + 1) + 400 * k * f)  # M04
    return p, f, 28 * h + 8  # M05


def has_projection(a, prime):
    return any(
        len({(u * x + v * y) % prime for x, y in a}) == len(a)  # M06
        for u, v in [(0, 1)] + [(1, v) for v in range(prime)]
    )


def verify_costs(slow):
    ck(bound(1, 16) == (3, 45, 4604552), 'budget-anchor')
    ck(bound(0, 9)[1] == 28 and 16 * 28 > 45 * 9 and 9 * 28 == 28 * 9, 'zero-slope-exception')
    for k in range(1, 50 if slow else 9):
        p = (4 * k + 2).bit_length()
        for m in range(p + 1, p + 15):
            den = m * m  # M07
            env = (m + 1) * (2 * m + 1)  # M08
            for d in (den, den + 2 * m):
                f = bound(k, d)[1]
                ck(16 * f <= 45 * d and f <= env, 'universal-budget')
            ck(45 * den - 16 * env == (m - 4) * (13 * m + 4), 'algebraic-slack')
    for q in (2, 3, 5, 7, 11, 17, 31):
        a = [(0, y) for y in range(q)] + [(1, 0)]  # M09
        ck(len(set(a)) == q + 1 and not has_projection(a, q), 'l-frame')
        ck(has_projection(a[:-1], q), 'vertical-injection')
    a = [(0, 0), (1, 0), (0, 1), (2, 2)]  # M10
    ck(not has_projection(a, 5), 'small-blocker')
    ck(len({x % 17 for x in range(1, 19)}) == 17, 'sample-collision')


MUTATIONS = [
    ('4 * k + 2', '2 * k + 1'),
    ('m + 1', 'm + 2'),
    ('p + b + 1', 'p + b'),
    ('400 * k * f', '401 * k * f'),
    ('28 * h + 8', '28 * h + 7'),
    ('u * x + v * y', 'u * x'),
    ('m * m', 'm * m + 1'),
    ('2 * m + 1', '2 * m + 2'),
    ('[(1, 0)]', '[(0, q - 1)]'),
    ('(2, 2)', '(2, 1)'),
]


def run_mutations():
    source = Path(__file__).read_bytes().decode('ascii')
    with tempfile.TemporaryDirectory(prefix='dir131_') as tmp:
        for i, (old, new) in enumerate(MUTATIONS, 1):
            mark = '# M%02d' % i
            lines = source.splitlines()
            ids = [j for j, line in enumerate(lines) if line.endswith(mark)]
            if len(ids) != 1 or lines[ids[0]].count(old) != 1:
                raise ValueError(('mutation-target', i))
            lines[ids[0]] = lines[ids[0]].replace(old, new)
            fn = Path(tmp).joinpath('mut%02d.py' % i)
            fn.write_bytes((chr(10).join(lines) + chr(10)).encode('ascii'))
            flags = ['-B', '-S'] + (['-O'] if sys.flags.optimize else [])
            env = dict(os.environ, PYTHONUTF8='0')
            cp = subprocess.run(
                [sys.executable] + flags + [str(fn), '--probe'],
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            if cp.returncode != 73 or not cp.stdout.startswith(b'MATH_FAIL:') or cp.stderr:
                raise ValueError(('mutation-escape', i, cp.returncode, cp.stdout, cp.stderr))
    print('Physical arithmetic mutants rejected:', len(MUTATIONS))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    if sys.argv[1:2] == ['--probe']:
        verify_costs(False)
        return
    verify_costs(True)
    print('ERIC_LI_2612_38451_OK: k>=1 sharp 45_over_16; k=0 D=9 exception 28_over_9; Fp^2 boundaries OK')
    run_mutations()


if __name__ == '__main__':
    try:
        main()
    except MathFault as err:
        print('MATH_FAIL:' + str(err))
        sys.exit(73)
