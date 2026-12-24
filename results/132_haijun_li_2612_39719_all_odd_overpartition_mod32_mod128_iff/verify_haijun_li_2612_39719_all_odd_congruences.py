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


def mul(a, b, mod):
    n = len(a)
    c = [0] * n
    for i, v in enumerate(a):
        if v:
            for j in range(n - i):
                c[i + j] += v * b[j]  # M01
    return [v % mod for v in c]


def direct(lim):
    v = [1] + [0] * lim
    for j in range(1, lim + 1):
        for n in range(lim, j - 1, -1):
            v[n] += 3 * v[n - j]  # M02
        for n in range(j, lim + 1):
            v[n] = (v[n] - v[n - j]) % 128  # M03
    return v


def sums(n):
    ds = [d for d in range(1, n + 1) if n % d == 0]
    c = sum(1 if d % 8 in (1, 7) else -1 for d in ds)  # M04
    d1 = sum(d % 4 == 1 for d in ds)  # M05
    sq = int(math.isqrt(n) * math.isqrt(n) == n)  # M06
    return c, d1, sq


def predicted(k, n):
    chi, d1, sq = sums(n)
    if k % 4 == 1:
        return (8 * chi - 12 * sq) % 32  # M07
    m = divmod(k - 4, 8)[0]
    return (64 * (d1 + m * sq)) % 128  # M08


def verify_congruences(slow):
    limit = 105 if slow else 17
    hi = 4 * limit
    f = direct(hi)
    ck(f[:5] == [1, 2, 0, 8, 126], 'product-base')
    cur = [1] + [0] * hi
    a = [0] * (hi + 1)
    for j in range(1, math.isqrt(hi) + 1):
        a[j * j] = 1 if j % 2 == 0 else -1  # M09
    ck(a[1] == -1 and a[4] == 1, 'square-sign')
    for k in range(1, 30 if slow else 14):
        cur = mul(cur, f, 128)
        if k == 4:
            ck(all(x % 8 == 0 for x in cur[1:]), 'division-by-eight')
            w = [0] + [divmod(x, 8)[0] for x in cur[1:]]  # M10
            ag = mul(a, w, 2)
            a2 = mul(a, a, 2)
            ck(all((w[n] - a[n] - a2[n]) % 2 == 0 for n in range(hi + 1)), 'modtwo-kernel')
            ck(all(ag[4 * n] == ag[n] for n in range(1, limit + 1, 2)), 'ag-kernel')
        if k % 4 == 1 or k % 8 == 4:
            mod = 32 if k % 4 == 1 else 128
            for n in range(1, limit + 1, 2):
                gap = (cur[4 * n] - cur[n]) % mod  # M11
                ck(gap == predicted(k, n), 'delta-closed-form')
                chi, d1, sq = sums(n)
                m = divmod(k - 4, 8)[0]
                vanishes = chi % 4 == 0 if k % 4 == 1 else (d1 + m * sq) % 2 == 0  # M12
                ck((gap == 0) == vanishes, 'iff')


MUTATIONS = [
    ('v * b[j]', 'v + b[j]'),
    ('3 * v[n - j]', '2 * v[n - j]'),
    ('v[n] - v[n - j]', 'v[n] + v[n - j]'),
    ('(1, 7)', '(1, 3)'),
    ('d % 4 == 1', 'd % 4 == 3'),
    ('== n', '!= n'),
    ('12 * sq', '8 * sq'),
    ('d1 + m * sq', 'd1'),
    ('j % 2 == 0', 'j % 2 == 1'),
    ('divmod(x, 8)', 'divmod(x, 4)'),
    ('cur[4 * n] - cur[n]', 'cur[n] - cur[4 * n]'),
    ('chi % 4 == 0', 'chi % 2 == 0'),
]


def run_mutations():
    source = Path(__file__).read_bytes().decode('ascii')
    with tempfile.TemporaryDirectory(prefix='dir132_') as tmp:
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
        verify_congruences(False)
        return
    verify_congruences(True)
    print('HAIJUN_LI_2612_39719_OK: all odd N<=105, k<=29 exact mod-32_and_128 iff & square flip OK')
    run_mutations()


if __name__ == '__main__':
    try:
        main()
    except MathFault as err:
        print('MATH_FAIL:' + str(err))
        sys.exit(73)
