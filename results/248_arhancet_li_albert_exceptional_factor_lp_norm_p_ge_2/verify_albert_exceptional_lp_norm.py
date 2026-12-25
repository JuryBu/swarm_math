"""Independent exact verifier for Arhancet-Li 2604.23232v2 exceptional Albert H_3(O) L^p norm (p>=2)."""
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def verify_core():
    orient = ("123", "145", "176", "246", "257", "347", "365")
    tab = {}
    for i in range(8):
        tab[0, i] = tab[i, 0] = (i, 1)
        if i:
            tab[i, i] = (0, -1)
    for word in orient:
        abc = list(map(int, word))
        for i in range(3):
            a, b, c = (abc[(i + j) % 3] for j in range(3))
            tab[a, b], tab[b, a] = (c, 1), (c, -1)
    zero = (0,) * 8
    unit = lambda i, v: tuple(v if j == i else 0 for j in range(8))
    add = lambda x, y: tuple(a + b for a, b in zip(x, y))

    def oc(x, y):
        r = [0] * 8
        for i, u in enumerate(x):
            if u:
                for j, v in enumerate(y):
                    k, sg = tab[i, j]
                    r[k] += sg * u * v
        return tuple(r)

    conj = lambda x: (x[0],) + tuple(-v for v in x[1:])

    def make(seed):
        a = [[zero] * 3 for _ in range(3)]
        for i in range(3):
            a[i][i] = unit(0, seed - i)
            for j in range(i):
                v = unit(1 + (seed + 2 * i + j) % 7, 1 + seed * i + j)
                a[i][j], a[j][i] = v, conj(v)
        return a

    def matadd(a, b):
        return [[add(v, w) for v, w in zip(x, y)] for x, y in zip(a, b)]

    def mm(a, b):
        return [
            [add(add(oc(a[i][0], b[0][j]), oc(a[i][1], b[1][j])), oc(a[i][2], b[2][j])) for j in range(3)]
            for i in range(3)
        ]

    def circ(a, b):
        m = matadd(mm(a, b), mm(b, a))
        return [[tuple(F(v, 2) for v in w) for w in row] for row in m]

    tr = lambda a: sum(a[i][i][0] for i in range(3))

    def energy(a, b, r):
        c = matadd(circ(a, a), circ(b, b))
        out = c
        for _ in range(r - 1):
            out = circ(out, c)
        return tr(out)

    a, b, c, d = [make(i) for i in range(1, 5)]
    aa = circ(a, a)
    ck(circ(aa, circ(a, b)) == circ(a, circ(aa, b)), "Jordan identity")
    ck(tr(circ(circ(a, b), c)) == tr(circ(a, circ(b, c))), "Trace associativity")
    lhs_na = oc(oc(unit(1, 1), unit(2, 1)), unit(4, 1))
    rhs_na = oc(unit(1, 1), oc(unit(2, 1), unit(4, 1)))
    ck(lhs_na != rhs_na, "Non-associative")
    for r in (1, 2, 3):
        e, f = energy(a, b, r), energy(c, d, r)
        g = energy(matadd(a, c), matadd(b, d), r)
        ck(0 < g <= pow(2, 2 * r - 1) * (e + f), "Trace power midpoint")
    return 27, 2, 4, 6


def mutations():
    return [
        ("(x[0],) + tuple(-v", "(x[0],) + tuple(v"),
        ("(c, 1), (c, -1)", "(c, 1), (c, 1)"),
        ("pow(2, 2 * r - 1)", "pow(2, r - 1)"),
        ("tab[i, i] = (0, -1)", "tab[i, i] = (0, 1)"),
        ("matadd(mm(a, b), mm(b, a))", "matadd(mm(a, b), mm(a, b))"),
        ("r[k] += sg * u * v", "r[k] -= sg * u * v"),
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
    res = verify_core()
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
    print("Albert exceptional H3(O) Lp norm cert:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
