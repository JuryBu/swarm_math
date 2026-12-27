import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from collections import Counter
from math import gcd

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(flag, name):
    if not flag:
        print("MATH reject: " + name)
        raise SystemExit(7)


def rank(rows, cols):
    mat = [list(r) for r in rows]
    h = 0
    for j in range(cols):
        piv = next((k for k in range(h, len(mat)) if mat[k][j]), None)
        if piv is None:
            continue
        mat[h], mat[piv] = mat[piv], mat[h]
        p = mat[h][j]
        for k in range(h + 1, len(mat)):
            b = mat[k][j]
            if b:
                mat[k] = [p * v - b * w for v, w in zip(mat[k], mat[h])]
                g = 0
                for v in mat[k]:
                    g = gcd(g, v)
                if g > 1:
                    mat[k] = [v // g for v in mat[k]]
        h += 1
    return h


def family(n, m):
    width = 2 * m
    arrows = list(range(width * n))
    src = [a // width for a in arrows]
    typ = [a % width for a in arrows]
    sign = [1 if t < m else -1 for t in typ]
    dst = [(i + s) % n for i, s in zip(src, sign)]
    dual = [j * width + (t + m) % width for j, t in zip(dst, typ)]
    ck(sum(sign) == 0 and len(arrows) == 2 * m * n, "arrow count")
    for a in arrows:
        i, h = divmod(a, 2 * m)
        delta = (1, -1)[h >= m]
        ck(src[a] == i and typ[a] == h and sign[a] == delta, "label")
        ck(dst[a] == (i + delta) % n, "endpoint")
        b = dual[a]
        ck(dual[b] == a and sign[b] == -sign[a], "opposite")
        ck(src[b] == dst[a] and dst[b] == src[a] and typ[b] % m == h % m, "opposite label")
    rel = [[] for _ in range(n)]
    for i in range(n):
        for h in range(m):
            x = ((i - 1) % n) * width + h
            y = i * width + h + m
            v = ((i + 1) % n) * width + h + m
            u = i * width + h
            rel[i].extend([(1, x, y), (-1, v, u)])
        ck(set(rel[i]) == {(sign[a], a, dual[a]) for a in arrows if dst[a] == i}, "mesh polynomial")
    for i, terms in enumerate(rel):
        # Derivative of each actual relation, as formal one-arrow tensors on the two sides.
        diff = Counter()
        for eps, a, b in terms:
            diff[a, b, 0] += eps
            diff[b, a, 1] += eps
        # Under duality, [a]^* goes to -sign(a)[a*].
        back = Counter()
        for a in arrows:
            c = -sign[a]
            if src[a] == i:
                back[dual[a], a, 0] += c
            if dst[a] == i:
                back[dual[a], a, 1] -= c
        ck(dict(diff) == dict(back), "adjoint of incidence")
    for b in arrows:
        # Transpose d2 on [b]^*, recorded as (dual vertex, other arrow, side).
        ddual = Counter()
        for i, terms in enumerate(rel):
            for e, a, v in terms:
                if a == b:
                    ddual[i, v, 0] += e
                if v == b:
                    ddual[i, a, 1] += e
        s = sign[b]
        rg = {(dst[b], dual[b], 0): s, (src[b], dual[b], 1): -s}
        ck(dict(ddual) == rg, "adjoint of mesh derivative")
    leading = {(a, b) for terms in rel for e, a, b in terms if typ[a] == 0}
    ck(len(leading) == n and all(typ[b] == m for a, b in leading), "leading terms")
    ck(not ({a for a, b in leading} & {b for a, b in leading}), "overlaps")
    # Compare normal-path counts endpoint by endpoint against the matrix recurrence.
    old = [[int(i == j) for j in range(n)] for i in range(n)]
    pre = [[0] * n for _ in range(n)]
    paths = [(i, i, -1) for i in range(n)]
    for ell in range(1, 5):
        paths = [(j, dst[a], a) for j, k, b in paths for a in arrows if src[a] == k and (a, b) not in leading]
        counts = [[0] * n for _ in range(n)]
        for j, i, b in paths:
            counts[i][j] += 1
        pred = [[m * (old[(i + 1) % n][j] + old[(i - 1) % n][j]) - pre[i][j]
                 for j in range(n)] for i in range(n)]
        ck(counts == pred, "endpoint Hilbert recurrence")
        pre, old = old, pred
    first = [int(t == 0) for t in typ]
    for side in range(2):
        rows = [[0] * len(arrows) for _ in range(n)]
        for i, terms in enumerate(rel):
            for e, a, b in terms:
                col, par = (a, b) if side == 0 else (b, a)
                rows[i][col] += e * first[par]
        for i in range(n):
            b = ((i + 1) % n) * width + m if side == 0 else i * width + m
            val = -1 if side == 0 else 1
            ck(rows[i] == [val * int(a == b) for a in arrows], "rank and pivot sign")
        ck(rank(rows, len(arrows)) == n, "fiber row rank")
        gauge = [[int(a == i * width) for a in arrows] for i in range(n)]
        dim = len(arrows) - rank(rows + gauge, len(arrows))
        ck(dim == (2 * m - 2) * n, "chart dimension")
        # Build extended rows from actual commuting squares T_dst a = a T_src.
        ext = [r + [0] * n for r in rows]
        for a in arrows:
            r = [0] * (len(arrows) + n)
            i = dst[a] if side == 0 else src[a]
            r[len(arrows) + i] = first[a] * (1 if side == 0 else -1)
            ext.append(r)
            if first[a]:
                expect = ((src[a] + 1) % n) if side == 0 else src[a]
                ck(r[len(arrows) + expect] == (1, -1)[side], "centrality sign and endpoint")
        cx = ext + [r + [0] * n for r in gauge]
        ck(len(arrows) + n - rank(cx, len(arrows) + n) == dim, "central extension chart")
    # Independent small-field count of strong extensions of the sparse transition for m=2.
    if m == 2:
        # Directly enumerate the residual projective blocks over F_2 (scaling group trivial).
        good = 0
        for choice in itertools.product(range(1, 8), repeat=n):
            qv = [0] * len(arrows)
            for i in range(n):
                inc = [a for a in arrows if dst[a] == i and typ[a] != m]
                for j, a in enumerate(inc):
                    qv[a] = (choice[i] >> j) & 1
            if not all(any(qv[a] for a in arrows if src[a] == i) for i in range(n)):
                continue
            good += 1
            ck(all(sum(e * qv[a] * first[b] for e, a, b in terms) % 2 == 0 for terms in rel), "binary mesh")
        # Full products for n=1,2; n=3 checked by inclusion-exclusion of missing sources.
        # Missing j kills its two positive coordinates and its single remaining negative coordinate.
        ie = 0
        for mask in range(1 << n):
            ways = 1
            for i in range(n):
                d = 3 - 2 * ((mask >> ((i - 1) % n)) & 1) - ((mask >> ((i + 1) % n)) & 1)
                ways *= (1 << d) - 1
            ie += (-1) ** bin(mask).count("1") * ways
        ck(ie == good, "strong versus weak count")
        return good
    return 0


def run():
    counts = []
    for n in range(1, 4):
        counts.append(family(n, 2))
        family(n, 3)
    ck(counts == [7, 49, 280], "strong binary fibers")
    print("6 quivers; both sides; 12 dimension-specific examples; CY adjoints and normal forms OK")
    print("right strong binary fibers (m=2): " + ",".join(str(x) for x in counts))


MUTS = (
    ("width = 2 * m",
     "width = m"),
    ("a // width for a in arrows",
     "(a // width + 1) % n for a in arrows"),
    ("a % width for a in arrows",
     "(a + 1) % width for a in arrows"),
    ("1 if t < m else -1",
     "1 if t <= m else -1"),
    ("(i + s) % n for i, s",
     "(i - s) % n for i, s"),
    ("(t + m) % width for j, t",
     "(t + m + 1) % width for j, t"),
    ("x = ((i - 1) % n)",
     "x = ((i + 1) % n)"),
    ("y = i * width + h + m",
     "y = i * width + h"),
    ("v = ((i + 1) % n)",
     "v = ((i - 1) % n)"),
    ("u = i * width + h",
     "u = i * width + (h + 1) % m"),
    ("[(1, x, y), (-1, v, u)]",
     "[(-1, x, y), (-1, v, u)]"),
    ("[(1, x, y), (-1, v, u)]",
     "[(1, y, x), (-1, v, u)]"),
    ("[(1, x, y), (-1, v, u)]",
     "[(1, x, y), (1, v, u)]"),
    ("diff[a, b, 0] += eps",
     "diff[a, b, 0] -= eps"),
    ("diff[b, a, 1] += eps",
     "diff[a, b, 1] += eps"),
    ("c = -sign[a]",
     "c = sign[a]"),
    ("back[dual[a], a, 1] -= c",
     "back[dual[a], a, 1] += c"),
    ("if a == b:",
     "if a != b:"),
    ("ddual[i, a, 1] += e",
     "ddual[i, a, 1] -= e"),
    ("(src[b], dual[b], 1): -s",
     "(src[b], dual[b], 1): s"),
    ("if typ[a] == 0}",
     "if typ[a] == m}"),
    ("and (a, b) not in leading",
     "and (a, b) in leading"),
    ("- pre[i][j]",
     "+ pre[i][j]"),
    ("(old[(i + 1) % n][j] + old[(i - 1) % n][j])",
     "(old[(i + 1) % n][j] + old[i][j])"),
    ("int(t == 0) for t in typ",
     "int(t == 1) for t in typ"),
    ("e * first[par]",
     "e * first[col]"),
    ("(a, b) if side == 0 else (b, a)",
     "(a, b) if side == 0 else (a, b)"),
    ("a == i * width) for a in arrows",
     "a == i * width + m) for a in arrows"),
    ("(2 * m - 2) * n",
     "(2 * m - 1) * n"),
    ("i = dst[a] if side == 0 else src[a]",
     "i = src[a] if side == 0 else dst[a]"),
    ("first[a] * (1 if side == 0 else -1)",
     "first[a] * (1 if side == 0 else 1)"),
    ("ways *= (1 << d) - 1",
     "ways *= (1 << d)"),
    ("3 - 2 * ((mask",
     "3 - 1 * ((mask"),
    ("(-1) ** bin(mask).count",
     "1 ** bin(mask).count"),
)

def mutations():
    source = Path(__file__).read_bytes().decode("ascii")
    body, sep, after = source.partition("\nMUTS = ")
    for i, (old, new) in enumerate(MUTS):
        if body.count(old) != 1:
            print("mutation target not unique:", i + 1)
            raise SystemExit(3)
        changed = body.replace(old, new) + sep + after
        with tempfile.TemporaryDirectory() as here:
            dest = Path(here).joinpath("altered.py")
            dest.write_bytes(changed.encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            ret = subprocess.run([sys.executable] + flags + [str(dest)], cwd=here, capture_output=True)
        if ret.returncode != 7 or ret.stderr or not ret.stdout.startswith(b"MATH reject: "):
            print("mutation survived or failed nonmathematically:", i + 1, ret.returncode)
            raise SystemExit(4)
    print("isolated mathematical rejections: %d/%d" % (len(MUTS), len(MUTS)))


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--mutations"]):
        raise SystemExit(2)
    run()
    if sys.argv[1:]:
        mutations()
