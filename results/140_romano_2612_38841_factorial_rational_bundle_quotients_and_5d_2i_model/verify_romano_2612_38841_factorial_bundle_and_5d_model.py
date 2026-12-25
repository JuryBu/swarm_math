import itertools
import math
import pathlib
import subprocess
import sys
import tempfile


class BadMath(Exception):
    pass


def test(name, good):
    if not good:
        raise BadMath(name)


def age(r, weights):
    return [sum((k * w) % r for w in weights) for k in range(1, r)]  # G1


def residues(r, k, w):
    return [(k * x) % r for x in w]  # G2


def geometry():
    test('G1', age(4, (1, 1, 1, 3, 2)) == [8, 8, 12])
    test('G2', residues(4, 2, (1, 1, 1, 3, 2)) == [2, 2, 2, 2, 0])
    cases = []
    for r in range(2, 15):
        for v in itertools.combinations_with_replacement(range(r), 3):
            for f in range(1, r):
                w = list(v) + [f]
                if math.gcd(r, *w) != 1:
                    continue
                if (sum(v) + f) % r or (sum(v) - f) % r:  # G3
                    continue
                if all(x > r for x in age(r, w)) and all(x > r for x in age(r, list(v) + [-f])):
                    cases.append((r, v, f))  # G4
    test('G4', cases == [(2, (1, 1, 1), 1)])
    flat = (1, 2, 2, 2)  # G5
    test('G5', residues(4, 2, flat) == [2, 0, 0, 0] and age(2, (1, 1, 1, 1, 0)) == [4])
    nonflat = (0, 1, 1, 1)
    moved = sum(x != 0 for x in residues(2, 1, nonflat))  # G6
    test('G6', moved == 3 and age(2, nonflat + (1,)) == [4])
    det = sum((1, 1, 1, 3)) % 4  # G7
    test('G7', det == 2)
    for char_rows, dim, flat_expected in [([1, 0, 0, 0], 1, True), ([1, 2, 2, 2], 2, False)]:
        mirrors = set()
        for g in range(1, 1 << dim):
            moving = [i for i, wt in enumerate(char_rows) if parity(wt & g)]
            if len(moving) == 1:
                mirrors.add(moving[0])
        determinant = jacobian = 0
        for i, wt in enumerate(char_rows):
            determinant ^= wt
            if i in mirrors:
                jacobian ^= wt  # G8
        test('G8', (jacobian == determinant) == flat_expected and len(mirrors) == 1)


def parity(x):
    return bin(x).count('1') & 1


def mutants():
    return [
        ('G1', 'k * w', 'k + w', 'G1'), ('G2', 'k * x', 'k + x', 'G2'),
        ('G4', '(r, v, f)', '(r + 1, v, f)', 'G4'),
        ('G5', '1, 2, 2, 2', '1, 1, 2, 2', 'G5'),
        ('G6', 'x != 0', 'x == 0', 'G6'), ('G7', '% 4', '% 3', 'G7'),
        ('G8', '^= wt', '^= 0', 'G8'),
    ]

def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == 'run':
        try:
            geometry()
        except BadMath as err:
            print('MATH:' + str(err))
            return 37
        print('BASE:ROMANO_38841')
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
        if (out.returncode, out.stdout, out.stderr) != (0, b'BASE:ROMANO_38841' + bytes([10]), b''):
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
    print('PASS: Romano 38841 geometry ages, 4D uniqueness, Jacobian mirrors')
    print('PHYSICAL:' + str(len(mutants())) + ' mutants; both modes; exact exit and bytes')
    return 0


if __name__ == '__main__':
    sys.exit(main())
