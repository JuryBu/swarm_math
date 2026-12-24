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


def dp(w):
    out = [0]
    for j in range(1, len(w) + 1):
        out.append(1 + min(out[i] for i in range(j) if w[i:j] == w[i:j][::-1]))  # M01
    return out


def profile(w):
    return max(dp(w)), max(max(dp(w[i:])) for i in range(len(w)))  # M02


def extremal(top):
    size = 2 << top
    d, p, f = (bytearray(size) for _ in range(3))
    counts = []
    for h in range(1, top + 1):
        row = [0, 0]
        mask = (1 << (h - 1)) - 1
        for v in range(1 << h, 2 << h):
            w = bin(v)[3:]
            d[v] = 1 + min(d[v >> s] for s in range(1, h + 1) if w[-s:] == w[-s:][::-1])  # M03
            p[v] = max(p[v >> 1], d[v])  # M04
            f[v] = max(d[v], f[v >> 1], f[(mask + 1) | (v & mask)])  # M05
            for n in (2, 3):
                if p[v] == n and f[v] == 2 * n - 1:  # M06
                    row[n - 2] += 1
        counts.append(tuple(row))
    return counts


def verify_words(slow):
    ck(dp('0010011') == [0, 1, 1, 2, 2, 1, 2, 2], 'word-dp')
    ck(profile('01101011001011') == (3, 5), 'word-min3')
    ck(profile('1001101001011001011001011') == (4, 7), 'word-n4')
    expected = [(0, 0)] * 6 + [
        (8, 0), (22, 0), (32, 0), (56, 0), (90, 0), (112, 0), (150, 0), (204, 2)
    ]
    h = 14 if slow else 8
    ck(extremal(h) == expected[:h], 'word-exhaustion')
    t = '010110' * 26  # M07
    u = '011000101' + t[9:]  # M08
    ck(u[:4] == u[:4][::-1] and u[:4] == '0110', 'central-palindrome')
    ck(all(t[i:i + j] != t[i:i + j][::-1] for i in range(6) for j in (5, 6)), 'period-max')
    seeds = ((8, 9), (7, 8), (6, 7), (7, 8), (7, 8), (6, 7), (6, 7), (5, 6), (5, 6))
    for i in range(9):
        d = dp(u[i:36])
        a, b = seeds[i]
        ck(d[24 - i:28 - i] == [a, b, b, b], 'family-seeds')
        ck(all(d[j + 6 - i] == d[j - i] + 2 for j in range(24, 28)), 'family-induction')
    for n in range(5, 13):
        cut = 3 * n - 2  # M09
        end = 6 * n - 5  # M10
        a = u[:cut][::-1]
        b = u[cut:end]
        x, k = a[:-4], a[-4:]  # M11
        ck(k == '0110' and max(dp(a)) <= n and max(dp(x)[:-1]) < n, 'embed-left')
        ck(max(dp(b)) < n and dp(a[::-1] + b)[-1] == 2 * n - 1, 'embed-right')
        w = x + k + x[::-1] + b  # M12
        ck(len(w) == 9 * n - 11 and w[len(x):] == u[:end], 'embed-length')


MUTATIONS = [
    ('1 + min', '2 + min'),
    ('max(dp(w)),', 'min(dp(w)),'),
    ('d[v >> s]', 'd[v >> 1]'),
    ('max(p[v >> 1], d[v])', 'd[v]'),
    ('f[(mask + 1) | (v & mask)]', '0'),
    ('2 * n - 1', '2 * n'),
    ('010110', '010111'),
    ('011000101', '011000100'),
    ('3 * n - 2', '3 * n - 1'),
    ('6 * n - 5', '6 * n - 6'),
    ('a[:-4], a[-4:]', 'a[:-3], a[-3:]'),
    ('x[::-1] + b', 'x + b'),
]


def run_mutations():
    source = Path(__file__).read_bytes().decode('ascii')
    with tempfile.TemporaryDirectory(prefix='dir130_') as tmp:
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
        verify_words(False)
        return
    verify_words(True)
    print('KHAZIEV_2612_34732_OK: 32766 words; L2=7, L3=14; all n>=5 bound 9n-11 via 0110')
    run_mutations()


if __name__ == '__main__':
    try:
        main()
    except MathFault as err:
        print('MATH_FAIL:' + str(err))
        sys.exit(73)
