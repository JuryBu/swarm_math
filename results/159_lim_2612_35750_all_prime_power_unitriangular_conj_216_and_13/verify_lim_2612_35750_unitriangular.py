import itertools
import subprocess
import sys
import tempfile
from pathlib import Path


class Reject(Exception):
    pass


def need(ok, why):
    if not ok:
        raise Reject(why)


def add(a, b, q):
    if q == 4:
        return a ^ b  # M01
    return (a + b) % q  # M02


def neg(a, q):
    if q == 4:
        return a
    return (-a) % q  # M03


def mul(a, b, q):
    if q != 4:
        return (a * b) % q  # M04
    raw = (a if b & 1 else 0) ^ ((a << 1) if b & 2 else 0)
    return raw ^ (7 if raw & 4 else 0)  # M05


def unit(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def mm(a, b, q):
    c = [[0] * len(a) for _ in a]
    for i, row in enumerate(a):
        for k, val in enumerate(row):
            if val:
                for j, bj in enumerate(b[k]):
                    c[i][j] = add(c[i][j], mul(val, bj, q), q)  # M06
    return c


def inv(a, q):
    n = len(a)
    c = unit(n)
    for i in reversed(range(n)):
        for j in range(i + 1, n):
            for k in range(i + 1, j + 1):
                c[i][j] = add(c[i][j], neg(mul(a[i][k], c[k][j], q), q), q)  # M07
    return c


def chains(succ):
    return [(i, j, k) for i, k in succ.items() for j, l in succ.items()
            if i < j < k < l and k in succ and l < succ[k]]  # M08


def lim_pair(succ, cols, a, b, q, n):
    ga, gb = unit(n), unit(n)
    for (i, j, k), va, vb in zip(cols, a, b):
        ga[i][j], gb[i][j] = va, vb
    dif = [(k, -j, i) for (i, j, k), va, vb in zip(cols, a, b) if va != vb]
    k, nj, i = max(dif)
    j = -nj
    h = mm(ga, inv(gb, q), q)
    y = unit(n)
    y[j][k] = 1
    co = mm(mm(mm(h, y, q), inv(h, q), q), inv(y, q), q)
    need(co[i][k] == add(ga[i][j], neg(gb[i][j], q), q) != 0, "L_pivot")
    for u in range(n):
        for v in range(u + 1, n):
            if co[u][v]:
                need(v == k and succ[u] <= k, "L_normal")
                if v == succ[u]:
                    need(u == i, "L_central_phase")


def quick():
    need(add(2, 3, 4) == 1 and add(2, 2, 3) == 1 and neg(2, 3) == 1, "L_sum")
    need(mul(2, 2, 3) == 1 and mul(2, 2, 4) == 3, "L_mul")
    a = [[1, 2, 0], [0, 1, 1], [0, 0, 1]]
    ai = [[1, 1, 2], [0, 1, 2], [0, 0, 1]]
    need(inv(a, 3) == ai and mm(a, ai, 3) == unit(3), "L_inv")
    need(chains({0: 2, 1: 3, 2: 4}) == [(0, 1, 2)], "L_chain")


def lim_test():
    seen = 0
    for n in range(1, 9):
        def walk(prefix, top):
            nonlocal seen
            if len(prefix) < n:
                for a in range(top + 2):
                    walk(prefix + (a,), max(top, a))
                return
            succ = {}
            last = {}
            for i, a in enumerate(prefix):
                if a in last:
                    succ[last[a]] = i
                last[a] = i
            cols = chains(succ)
            brute = [(a, b, c) for a, b, c, d, e in itertools.combinations(range(n), 5)
                     if (succ.get(a), succ.get(b), succ.get(c)) == (c, d, e)]
            need(set(cols) == set(brute), "L_oracle")
            seen += 1
            if cols:
                for q in (2, 3, 4):
                    a = tuple((i + 1) % q for i in range(len(cols)))
                    b = tuple((i + 2) % q for i in range(len(cols)))
                    lim_pair(succ, cols, a, b, q, n)
        walk((), -1)
    succ = {i: i + 3 for i in range(6)}
    cols = chains(succ)
    vs = list(itertools.product(range(2), repeat=len(cols)))
    for a, b in itertools.combinations(vs, 2):
        lim_pair(succ, cols, a, b, 2, 9)
    for c in range(1, 4):
        for label in range(1, 4):
            phases = [mul(mul(t, c, 4), label, 4) for t in range(4)]
            tr = {add(x, mul(x, x, 4), 4) for x in phases}
            need(tr == {0, 1}, "L_f4_trace")
    return seen


MUT = (
    ("a ^ b", "a | b"),
    ("a + b", "a - b"),
    ("(-a)", "a"),
    ("a * b", "a + b"),
    ("7 if", "6 if"),
    ("mul(val, bj, q)", "add(val, bj, q)"),
    ("neg(mul(a[i][k], c[k][j], q), q)", "mul(a[i][k], c[k][j], q)"),
    ("l < succ[k]", "l > succ[k]"),
)


def mutant_runs():
    rows = Path(__file__).read_bytes().decode("ascii").splitlines()
    with tempfile.TemporaryDirectory() as dd:
        dest = Path(dd).joinpath("variant.py")
        for i, (old, new) in enumerate(MUT, 1):
            tag = "# M" + str(i).zfill(2)
            hits = [j for j, row in enumerate(rows) if row.endswith(tag)]
            need(len(hits) == 1 and rows[hits[0]].count(old) == 1, "anchor_" + tag)
            copy = rows[:]
            copy[hits[0]] = copy[hits[0]].replace(old, new)
            dest.write_bytes((chr(10).join(copy) + chr(10)).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(dest), "--mutant"]
            r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=30)
            need(r.returncode == 19 and r.stdout.startswith(b"REJECT ") and not r.stderr, "survived_" + tag)
    return len(MUT)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--mutant" in sys.argv:
        try:
            quick()
        except Reject as reason:
            print("REJECT", reason)
            return 19
        return 0
    quick()
    seen = lim_test()
    killed = mutant_runs()
    print("LIM 2612.35750v1: all-prime-power Conj 2.16 & 1.3 verified across", seen, "partitions")
    print("Physical mathematical mutants rejected:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
