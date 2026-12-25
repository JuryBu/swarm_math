from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from operator import truediv
from pathlib import Path
import subprocess
import sys
import tempfile


def ck(ok, label):
    if not ok:
        raise ValueError("REJECT " + label)


def sign(i):
    return -1 if i % 2 else 1


def choose(n, k):
    return comb(n, k) if n >= k >= 0 else 0


def rank(mat, p=0):
    if not mat:
        return 0
    rows = [[F(a) if not p else a % p for a in row] for row in mat]
    m = 0
    for j in range(len(rows[0])):
        i = next((i for i in range(m, len(rows)) if rows[i][j]), None)
        if i is None:
            continue
        rows[i], rows[m] = rows[m], rows[i]
        pivot = rows[m][j]
        for i in range(m + 1, len(rows)):
            if not rows[i][j]:
                continue
            r = truediv(rows[i][j], pivot) if not p else rows[i][j] * pow(pivot, -1, p)
            rows[i] = [(a - r * b) % p if p else a - r * b for a, b in zip(rows[i], rows[m])]
        m += 1
    return m


def graph(v, edges, mu):
    groups = {}
    for bits in product((0, 1), repeat=len(edges)):
        used = [0] * v
        for b, (i, j) in zip(bits, edges):
            used[i] += b
            used[j] += b
        free = [x - y for x, y in zip(mu, used)]
        if all(x in (0, 1) for x in free):
            verts = tuple(i for i, x in enumerate(free) if x)
            sel = tuple(v + i for i, b in enumerate(bits) if b)
            word = verts + sel
            groups.setdefault(len(word), []).append(word)
    mats = {}
    for r, words in groups.items():
        dst = groups.get(r - 1, [])
        m = [[0] * len(words) for _ in dst]
        for j, w in enumerate(words):
            for e, (a, b) in enumerate(edges):
                t = v + e
                if a not in w or b not in w or t in w:
                    continue
                i1, i2 = w.index(a), w.index(b)
                keep = tuple(x for x in w if x not in (a, b))
                parity = i1 + i2 + 1 + sum(x < t for x in keep)
                row = dst.index(tuple(sorted(keep + (t,))))
                m[row][j] = sign(parity)
        mats[r] = m
    return mats


def incidence(v, r):
    lo = list(combinations(range(v), r - 1))
    hi = list(combinations(range(v), r))
    return [[int(set(a) <= set(b)) for a in lo] for b in hi]


def multiplicity(n, i):
    return choose(n, i) - choose(n, i - 1)


def smith(mat):
    a = [list(r) for r in mat]
    ans = []
    while a and a[0]:
        nz = [(abs(v), i, j) for i, row in enumerate(a) for j, v in enumerate(row) if v]
        if not nz:
            break
        _, i, j = min(nz)
        a[0], a[i] = a[i], a[0]
        for row in a:
            row[0], row[j] = row[j], row[0]
        restart = False
        for i in range(1, len(a)):
            q, rem = divmod(a[i][0], a[0][0])
            a[i] = [x - q * y for x, y in zip(a[i], a[0])]
            restart |= bool(rem)
        for j in range(1, len(a[0])):
            q, rem = divmod(a[0][j], a[0][0])
            for row in a:
                row[j] -= q * row[0]
            restart |= bool(rem)
        if restart:
            continue
        i = next((i for i, row in enumerate(a) if any(x % a[0][0] for x in row)), None)
        if i is not None:
            a[0] = [x + y for x, y in zip(a[0], a[i])]
            continue
        ans.append(abs(a[0][0]))
        a = [row[1:] for row in a[1:]]
    return ans


def run_probe():
    path = graph(4, [(0, 1), (2, 3)], (1, 1, 1, 1))
    d, e = path[3], path[4]
    ck(sum(x * row[0] for x, row in zip(d[0], e)) == 0 and sum(map(abs, d[0])) == 2, "d_square")
    for k in range(1, 5):
        n = 2 * k - 1
        m = incidence(n, k)
        ce = graph(n + 1, [(0, i) for i in range(1, n + 1)], (k,) + (1,) * n).get(n + 1, [])
        for p in (0, 2, 3, 5):
            predicted = sum(multiplicity(n, j) for j in range(k) if not p or (k - j) % p)
            ck(rank(m, p) == rank(ce, p) == predicted, "gottlieb_wilson")
    for u, v, p, expected in ((3, 2, 2, 2), (4, 2, 2, 3), (4, 3, 2, 3), (4, 3, 3, 4)):
        ck(rank(incidence(u, v), p) == expected, "spider_arms")
    star = [(0, i) for i in range(1, 6)]
    chord = star + [(1, 2)]
    ms = graph(6, chord, (3, 1, 1, 1, 1, 1))
    ck(all(rank(m) == rank(m, 3) for m in ms.values()), "g6_chord_kills_3")
    sincere = graph(7, star + [(0, 6), (1, 6)], (4, 1, 1, 1, 1, 1, 1))
    elementary = smith(sincere.get(7, []))
    ck(sorted(elementary) == [1] * 13 + [2] * 4 + [6], "u7_smith_3_torsion")


def run_allchord():
    e = [(0, i) for i in range(1, 6)] + [(1, 2)]
    sizes = (7, 4, 4, 3, 3, 3)
    live = 0
    for mu in product(*(range(s) for s in sizes)):
        ms = graph(6, e, mu)
        live += bool(ms)
        ck(all(rank(a, 3) == rank(a) for a in ms.values()), "g6_all_1458")
    ck(live == 1458, "g6_count_1458")

# MUTATIONS
MUT = [
    ("int(set(a) <= set(b))", "int(set(a) == set(b))"),
    ("choose(n, i) - choose(n, i - 1)", "choose(n, i) + choose(n, i - 1)"),
    ("sign(parity)", "1"),
    ("sum(x < t for x in keep)", "sum(x < t for x in keep if x < v)"),
    ("ans.append(abs(a[0][0]))", "ans.append(1)"),
    ("for j in range(len(rows[0])):", "for j in range(len(rows[0]) - 1):"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    run_probe()
    if "--probe" in sys.argv:
        return
    run_allchord()
    body, trailer = Path(__file__).read_text(encoding="ascii").split("# MUTATIONS", 1)
    with tempfile.TemporaryDirectory() as folder:
        for i, (old, new) in enumerate(MUT):
            ck(body.count(old) == 1, "unique_" + str(i))
            payload = body.replace(old, new) + "# MUTATIONS" + trailer
            path = Path(folder, "m" + str(i) + ".py")
            path.write_bytes(payload.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(path), "--probe"]
            r = subprocess.run(cmd, capture_output=True, timeout=20)
            ck(r.returncode != 0 and b"ValueError: REJECT " in r.stderr, "escape_" + str(i))
    print("HANLON-MOON-PARK 2612.37901v1: Gottlieb-Wilson star basis, 3/4-arm split, G6 (1458 weights) & U7 Smith verified")
    print("Physical mathematical mutants rejected:", len(MUT))


if __name__ == "__main__":
    main()
