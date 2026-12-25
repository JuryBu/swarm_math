import itertools
import pathlib
import subprocess
import sys
import tempfile


class BadMath(Exception):
    pass


def test(name, good):
    if not good:
        raise BadMath(name)


def near(z):
    rows = []
    for a, b, c, d, f in itertools.product(range(4), range(3), range(3), range(2), range(2)):
        value = 221 - 13 * z + 11 * a + 18 * b + 17 * c + 42 * d + 255 * f  # H1
        e, rem = divmod(value, 15)  # H2
        if rem or e > 14:
            continue
        rows.append((e, a, b, c, d, f))
    return rows


def groups():
    test('H1', near(2) == [(13, 0, 0, 0, 0, 0)] and near(4) == [(12, 1, 0, 0, 0, 0)])
    for r in (255, 127):
        fixed = sum((r * x - x) % 256 == 0 for x in range(256))  # H3
        test('H3', fixed == 2)
        pairs = divmod(256 - fixed, 2)[0]  # H4
        test('H4', pairs == 127)
        nonlinear = divmod(512 - 4, 4)[0]  # H5
        test('H5', nonlinear == 127)
        e = pairs + 2 * 7 - nonlinear  # H6
        test('H6', e == 14)
    for z, a1, a2 in [(2, 31, 0), (4, 28, 1)]:
        size = z + 2 * a1 + 4 * a2 + 2 * 32 + 6 * 64  # H7
        test('H7', size == 512)
        small = z + a1 + a2  # H8
        test('H8', small == 33 and z + 2 * a1 + 4 * a2 == 64)
    ct = [v for v in itertools.combinations_with_replacement((1, 2, 4, 8, 16, 32), 7)
          if sum(v) == 8 * 33 - 64]  # H9
    test('H9', ct == [(8, 32, 32, 32, 32, 32, 32)])
    rows = [(8, 32, 176, 19, 240), (16, 6, 16, 3, 28), (32, 2, 2, 1, 6),
            (64, 2, 0, 1, 4), (128, 2, 0, 1, 4)]
    for z, a, b, c, s in rows:
        ok = all(s * i >= a * (1 << i) + b for i in range(1, 8) if (2 << i) * z <= 512)
        ok = ok and all(s * j <= c * (1 << (2 * j)) + b for j in range(1, 5) if (1 << (2 * j)) * z <= 512)
        lb = 512 * (a - c) + 4 * (b + c) - z * (a + b)  # H10
        test('H10', ok and lb > 14 * s)
    test('H11', 2 * (416 - 13 * 4 - 49 * 5) + 195 == 433)  # H11


def mutants():
    return [
        ('H1', '221 - 13', '222 - 13', 'H1'), ('H2', 'value, 15', 'value, 16', 'H1'),
        ('H3', 'r * x - x', 'r * x - 2 * x', 'H3'), ('H4', 'fixed, 2', 'fixed, 3', 'H4'),
        ('H5', '512 - 4', '512 - 8', 'H5'), ('H6', '2 * 7', '2 * 6', 'H6'),
        ('H7', '6 * 64', '5 * 64', 'H7'), ('H8', 'z + a1', 'z - a1', 'H8'),
        ('H9', '8 * 33', '8 * 32', 'H9'), ('H10', 'a - c', 'c - a', 'H10'),
        ('H11', '49 * 5', '48 * 5', 'H11'),
    ]

def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == 'run':
        try:
            groups()
        except BadMath as err:
            print('MATH:' + str(err))
            return 37
        print('BASE:HAROUNI_39587')
        return 0
    source = pathlib.Path(__file__)
    raw = source.read_bytes()
    if any(b > 127 or b in (13, 47, 92) for b in raw) or max(map(len, raw.splitlines())) > 115:
        raise RuntimeError('bad source')
    data = raw.decode('ascii').splitlines(True)
    options = [['-B', '-S'], ['-B', '-S', '-O']]
    def child(p, flags):
        return subprocess.run([sys.executable] + flags + [str(p), 'run'], capture_output=True)
    for flags in options:
        out = child(source, flags)
        if (out.returncode, out.stdout, out.stderr) != (0, b'BASE:HAROUNI_39587' + bytes([10]), b''):
            raise RuntimeError(('baseline', out.returncode, out.stdout, out.stderr))
    with tempfile.TemporaryDirectory() as tmp:
        for label, old, new, want in mutants():
            i, = [i for i, row in enumerate(data) if row.rstrip().endswith('  # ' + label)]
            if data[i].count(old) != 1:
                raise RuntimeError(label)
            copy = data[:]
            copy[i] = data[i].replace(old, new)
            p = pathlib.Path(tmp).joinpath(label + '.py')
            p.write_bytes(''.join(copy).encode('ascii'))
            for flags in options:
                out = child(p, flags)
                expect = ('MATH:' + want + chr(10)).encode('ascii')
                if (out.returncode, out.stdout, out.stderr) != (37, expect, b''):
                    raise RuntimeError((label, flags, out.returncode, out.stdout, out.stderr))
    print('PASS: Harouni 39587 order-512 Harada equality and 2^15 gap')
    print('PHYSICAL:' + str(len(mutants())) + ' mutants; both modes; exact exit and bytes')
    return 0


if __name__ == '__main__':
    sys.exit(main())
