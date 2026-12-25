"""Independent exact verifier for ICM 2026 Minzer s3.1 16-atom and 41-atom pure 2-torsion models."""
import os
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from itertools import combinations, product


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def snf(matrix):
    a = [r[:] for r in matrix]
    h, w = len(a), len(a[0])
    out = []
    for k in range(min(h, w)):
        nz = [(abs(a[i][j]), i, j) for i in range(k, h) for j in range(k, w) if a[i][j]]
        if not nz:
            break
        _, ii, jj = min(nz)
        a[k], a[ii] = a[ii], a[k]
        for row in a:
            row[k], row[jj] = row[jj], row[k]
        while True:
            if a[k][k] < 0:
                a[k] = [-x for x in a[k]]
            p = a[k][k]
            ii = next((i for i in range(k + 1, h) if a[i][k]), None)
            if ii is not None:
                q, rem = divmod(a[ii][k], p)
                a[ii] = [x - q * y for x, y in zip(a[ii], a[k])]
                if rem:
                    a[k], a[ii] = a[ii], a[k]
                continue
            jj = next((j for j in range(k + 1, w) if a[k][j]), None)
            if jj is not None:
                q, rem = divmod(a[k][jj], p)
                for row in a:
                    row[jj] -= q * row[k]
                    if rem:
                        row[k], row[jj] = row[jj], row[k]
                continue
            ii = next((i for i in range(k + 1, h) if any(x % p for x in a[i][k + 1:])), None)
            if ii is None:
                break
            a[k] = [x + y for x, y in zip(a[k], a[ii])]
        out.append(a[k][k])
    return out


def verify_core():
    pairs = [((0, 1),) * 3, ((1, 2),) * 3, ((0, 2),) * 3, ((0, 1), (1, 2), (2, 0))]
    fib = []
    for coord in pairs:
        fib.append({
            tuple(v[e] for v, e in zip(coord, bits))
            for bits in product(range(2), repeat=3) if sum(bits) % 2 == 0
        })
    atoms = [p + (w,) for w, f in enumerate(fib) for p in sorted(f)]
    sq = Counter(tuple(zip(s, t)) for f in fib for s, t in product(f, repeat=2))
    ck(len(atoms) == 16 and len(sq) == 61 and Counter(sq.values()) == {1: 58, 2: 3}, "16-atom 61-support")
    ck(all(sum(x != y for x, y in r) % 2 == 0 for r in sq), "Parity 2-torsion witness")
    ck([len(fib[i] & fib[j]) for i, j in combinations(range(4), 2)] == [0, 1, 1, 0, 1, 0], "Fiber intersections")

    def pres(at, raw=False):
        dims = [sorted(set(c)) for c in zip(*at)]
        ck(tuple(x[0] for x in dims) in at, "Base atom")
        names = [(i, x) for i, d in enumerate(dims) for x in (d if raw else d[1:])]
        return [[int(p[i] == x) for i, x in names] for p in at]

    ck(snf(pres(atoms)) == [1] * 9, "Input normalized SNF")
    ck(snf(pres(sorted(sq))) == [1] * 23 + [2], "Square normalized SNF")
    ck(snf(pres(atoms, True)) == [1] * 10, "Raw input SNF")
    ck(snf(pres(sorted(sq), True)) == [1] * 24 + [2], "Raw square SNF")
    cl = [{tuple(r) for t in f for r in product(*[(0, 3) if x == 0 else (x,) for x in t])} for f in fib]
    ca = [t + (w,) for w, f in enumerate(cl) for t in sorted(f)]
    cs = {tuple(zip(t, u)) for f in cl for t, u in product(f, repeat=2)}
    ck(len(ca) == 41 and len(cs) == 420 and all(len(set(c)) == 16 for c in zip(*cs)), "41-atom common alphabet")
    ck(snf(pres(ca)) == [1] * 12 and snf(pres(sorted(cs))) == [1] * 44 + [2], "Clone SNF")
    ck(snf([[4, 0], [0, 6]]) == [2, 12], "SNF divisibility check")
    for i, j in combinations(range(4), 2):
        e = {(p[i], p[j]) for p in atoms}
        if j < 3:
            ck(len(e) == 9, "Full bipartite marginal")
        vis = {(0, 0)}
        for _ in range(7):
            for x, y in e:
                if (0, x) in vis or (1, y) in vis:
                    vis.update([(0, x), (1, y)])
        ck(len(vis) == 6 + (j == 3), "Bipartite connected")
    return len(atoms), len(sq), len(ca), len(cs)


def mutations():
    return [
        ("(2, 0))]", "(0, 2))]"),
        ("sum(bits) % 2 == 0", "sum(bits) % 2 == 1"),
        ("tuple(zip(s, t))", "tuple(zip(s, s))"),
        ("d if raw else d[1:]", "d if raw else d"),
        ("out.append(a[k][k])", "out.append(1)"),
        ("(0, 3) if x == 0", "(0,) if x == 0"),
        ("snf([[4, 0], [0, 6]]) == [2, 12]", "snf([[4, 0], [0, 6]]) == [4, 6]"),
        ("len(vis) == 6 + (j == 3)", "len(vis) == 5 + (j == 3)"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--probe" in sys.argv:
        try:
            verify_core()
        except Bad:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    a1, s1, a2, s2 = verify_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    front, tail = src.split("def mutations():", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(os.path.join(tmp, "mut.py"))
        for old, new in mutations():
            ck(front.count(old) == 1, "Mutation site " + old)
            path.write_bytes((front.replace(old, new) + "def mutations():" + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if not __debug__ else []) + [str(path), "--probe"]
            r = subprocess.run(args, capture_output=True, timeout=60)
            ck((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""), "Mutant " + old)
            killed += 1
    print("Minzer s3.1 pure 2-torsion:", a1, s1, a2, s2, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
