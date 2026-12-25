import itertools
import math
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def need(truth, tag):
    if not truth:
        print("FAIL " + tag)
        raise SystemExit(41)


def faces(n, ring):
    layers = [[] for _ in range(n + 1)]
    closed = []
    for v in range(n):
        adj = {v}
        for w in (v - 1, v + 1):
            if ring or 0 <= w < n:
                adj.add(w % n)
        closed.append(sum(1 << w for w in adj))
    for f in range(1 << n):
        if all(f & block != block for block in closed):
            layers[bin(f).count("1")].append(f)
    return [x for x in layers if x]


def incidence(lo, hi):
    return [[int(a & b == a) for a in lo] for b in hi]


def rank(rows, p):
    piv = {}
    for row in rows:
        row = list(row)
        for i in sorted(piv):
            if row[i]:
                a, b = piv[i][i], row[i]
                row = [a * x - b * y for x, y in zip(row, piv[i])]
                if p:
                    row = [x % p for x in row]
                else:
                    d = math.gcd(*row)
                    if d:
                        row = [divmod(x, d)[0] for x in row]
        j = next((j for j, x in enumerate(row) if x), None)
        if j is not None:
            piv[j] = row
    return len(piv)


def pivots(n, ring):
    out = []
    for r in range(n):
        if not ring and r % 2:
            continue
        seq = [(i + r + 1) % n for i in range(n - 1)] if ring else [i for i in range(n) if i != r]
        pairs = list(zip(seq[::2], seq[1::2]))
        vals = {}
        for bits in itertools.product(range(2), repeat=len(pairs)):
            f = sum(1 << a[b] for a, b in zip(pairs, bits))
            vals[f] = pow(-1, sum(bits))
        out.append(vals)
    return out


def cycle_pivot(r, n):
    offs = [2] + list(range(3, n - 1, 2))
    return sum(1 << ((r + k) % n) for k in offs)


DATA = (
    (4, 0, [1, 4, 4], [1, 3], [1, 3]),
    (6, 0, [1, 6, 13, 10, 1], [1, 6, 9, 1], [1, 5, 8, 1]),
    (7, 0, [1, 7, 19, 22, 8], [1, 7, 18, 8], [1, 6, 13, 8]),
    (6, 1, [1, 6, 15, 14, 3], [1, 6, 12, 3], [1, 5, 10, 3]),
    (8, 1, [1, 8, 28, 48, 38, 8], [1, 8, 28, 36, 8], [1, 7, 21, 27, 8]),
    (9, 1, [1, 9, 36, 75, 81, 36, 3], [1, 9, 36, 72, 36, 3], [1, 8, 28, 47, 33, 3]),
)


def test(group):
    if group == "faces":
        for n, r, h, q, b in DATA:
            need(list(map(len, faces(n, r))) == h, group)
    elif group == "rank":
        for n, r, h, q, b in DATA:
            l = faces(n, r)
            for p, expect in ((0, q), (2, b)):
                need([rank(incidence(x, y), p) for x, y in zip(l, l[1:])] == expect, group)
    elif group == "pivots":
        for n, r in ((7, False), (5, True), (7, True), (9, True), (11, True)):
            s = pivots(n, r)
            l = faces(n, r)
            k = n >> 1
            ps = [cycle_pivot(i, n) for i in range(n)] if r else [44, 49, 69, 21]
            need(len(s) == len(ps), group)
            for j, v in enumerate(s):
                need(set(v) <= set(l[k]) and len(v) == 1 << k, group)
                need(all((f in v) == (i == j) for i, f in enumerate(ps)), group)
                need(all(sum(sign for f, sign in v.items() if a & f == a) == 0 for a in l[k - 1]), group)
    else:
        raise ValueError(group)


MUTANTS = [
    ("faces", "adj = {v}", "adj = set()"),
    ("faces", "ring or 0 <= w < n", "0 <= w < n"),
    ("faces", "f & block != block", "f & block == block"),
    ("rank", "int(a & b == a)", "int(a & b == b)"),
    ("rank", "a * x - b * y", "a * x + b * y"),
    ("rank", "x % p for x", "x % (p + 1) for x"),
    ("pivots", "if not ring and r % 2:", "if not ring and not r % 2:"),
    ("pivots", "i + r + 1", "i + r + 2"),
    ("pivots", "pow(-1, sum(bits))", "pow(1, sum(bits))"),
    ("pivots", "offs = [2]", "offs = [1]"),
]

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) > 1:
        test(sys.argv[1])
        return
    source = Path(__file__).read_bytes()
    need(all(x < 128 for x in source) and 13 not in source, "ascii-lf")
    need(all(len(line) <= 115 for line in source.splitlines()), "width")
    need(not any(bytes([x]) in source for x in (47, 92)), "slash")
    need(bytes([42, 42]) not in source, "power")
    for group in sorted({m[0] for m in MUTANTS} | set()):
        test(group)
    header, sep, tail = source.decode("ascii").partition("MUTANTS =")
    with TemporaryDirectory() as tmp:
        for idx, (group, old, new) in enumerate(MUTANTS, 1):
            need(header.count(old) == 1, "mutation-anchor-" + str(idx))
            file = Path(tmp).joinpath("mutant_" + str(idx) + ".py")
            file.write_bytes((header.replace(old, new) + sep + tail).encode("ascii"))
            runs = []
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(file), group]
                out = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
                runs.append((out.returncode, out.stdout, out.stderr))
            want = (41, ("FAIL " + group + chr(10)).encode("ascii"), b"")
            need(runs == [want, want], "mutation-result-" + str(idx))
            print("KILL", idx, group, 41)
    print("ASHRAF_NIAB_37463_VERIFIED", len(MUTANTS))


if __name__ == "__main__":
    main()
