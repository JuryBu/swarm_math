"""Finite certificates for a shared-core determinantal arrangement; field 0 means Q."""
import ast
import hashlib
import itertools
import math
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
FIELDS = (0, 2, 3, 5)


class Invalid(Exception):
    pass


def need(ok, reason):
    if not ok:
        raise Invalid(reason)


def val(x, p):
    return x % p if p else x


def zeros(n, m):
    return [[0] * m for _ in range(n)]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def det(mat):
    # Fraction-free Bareiss over Z; reduce the resulting value only after division.
    n = len(mat)
    if n == 0:
        return 1
    a = [row[:] for row in mat]
    prev = sign = 1
    for t in range(n - 1):
        u = next((i for i in range(t, n) if a[i][t]), None)
        if u is None:
            return 0
        if u != t:
            a[t], a[u] = a[u], a[t]
            sign = -sign
        piv = a[t][t]
        for i in range(t + 1, n):
            for j in range(t + 1, n):
                z = piv * a[i][j] - a[i][t] * a[t][j]
                need(z % prev == 0, "exact division")
                a[i][j] = z // prev
        prev = piv
    return sign * a[-1][-1]


def rank(mat, p):
    # Row clearing by nonzero multiples, with integer content control in characteristic zero.
    a = [[val(v, p) for v in row] for row in mat]
    t = 0
    for j in range(len(a[0])):
        u = next((i for i in range(t, len(a)) if a[i][j]), None)
        if u is None:
            continue
        a[t], a[u] = a[u], a[t]
        for i in range(t + 1, len(a)):
            f, c = a[t][j], a[i][j]
            if c:
                row = [val(f * v - c * w, p) for v, w in zip(a[i], a[t])]
                g = 1 if p else max(1, math.gcd(*row))
                a[i] = [v // g for v in row]
        t += 1
    return t


def sub(mat, rr, cc):
    return [[mat[i][j] for j in cc] for i in rr]


def pattern(k, q, s):
    n = k + q * s
    cells = set()
    expected = set()
    for g in range(s):
        lab = tuple(range(k)) + tuple(range(k + q * g, k + q * (g + 1)))
        expected.add((lab, lab))
        cells.update(itertools.product(lab, lab))
    # Enumerate *all* row sets; complete each to columns from its common neighbors.
    neigh = [sum(1 << j for j in range(n) if (i, j) in cells) for i in range(n)]
    m = k + q
    found = set()
    visited = 0
    for rows in itertools.combinations(range(n), m):
        common = (1 << n) - 1
        for i in rows:
            common &= neigh[i]
        if bin(common).count("1") >= m:
            cand = [j for j in range(n) if (common >> j) & 1]
            found.update((rows, cols) for cols in itertools.combinations(cand, m))
        visited += 1
    need(visited == math.comb(n, m) and found == expected, "supported rectangles")
    need(len(cells) == k * k + s * (2 * k * q + q * q), "support cardinality")
    return cells, sorted(found), visited


def structural_rank(mask):
    # Any larger minor lacks a permutation term. Augmenting paths attain the term-rank bound.
    matched = {}
    def put(i, seen):
        for j, available in enumerate(mask[i]):
            if available and j not in seen:
                seen.add(j)
                if j not in matched or put(matched[j], seen):
                    matched[j] = i
                    return True
        return False
    return sum(put(i, set()) for i in range(len(mask)))


def border(k, q, d):
    n = k + q
    base = zeros(n, n)
    for i in range(k - d):
        base[i][i] = 1
    # Zero private variables give the singular value; a partial permutation is a sharp example.
    top = [row[:] for row in base]
    for j in range(min(d, q)):
        a, b = k - d + j, k + j
        top[a][b] = 1
        top[b][a] = 1
    for j in range(min(d, q), q):
        top[k + j][k + j] = 1
    free = [[i >= k or j >= k or base[i][j] != 0 for j in range(n)] for i in range(n)]
    upper = structural_rank(free)
    want = n - max(0, d - q)
    need(upper == want, "structural bound")
    need(det(base) == 0, "zero border")
    expected_det = (-1) ** d if d <= q else 0
    need(det(top) == expected_det, "permutation sign")
    for p in FIELDS:
        need(rank(base, p) == k - d and rank(top, p) == upper, "border ranks")
        need(val(det(top), p) == val(expected_det, p), "border field")


def profile(k, q, s):
    # Combine the core pivot chart and independent private hypersurface fibers.
    return [d * d + (s if d <= q else 0) for d in range(k + 1)]


def strata():
    size = 0
    for k in range(1, 6):
        for q in range(1, 4):
            for d in range(k + 1):
                border(k, q, d)
                size += 1
            for s in (1, 3, 4, 5, 9, 10, 16, 17):
                h = min(s, (q + 1) ** 2) if k > q else s
                need(min(profile(k, q, s)) == h, "height threshold")
    return size


def factors(k, dense):
    # (k+20) x (k+1) left factor and TRANSPOSED right factor. Core A=I.
    n = k + 20
    left, right = zeros(n, k + 1), zeros(n, k + 1)
    for j in range(k):
        left[j][j] = right[j][j] = 1
    for i in range(20):
        g, odd = divmod(i, 2)
        if g < 9 and odd:
            left[k + i][g // 3] = 1
            right[k + i][g % 3] = 1
        e = int(dense or not odd)
        left[k + i][k] = e
        right[k + i][k] = e
    return left, right


def product(left, right):
    return [[sum(v * w for v, w in zip(a, b)) for b in right] for a in left]


def jacobian(k, blocks, x):
    last = k + 19
    missing = list(itertools.product(range(3), repeat=2)) + [(last, last)]
    jac = []
    for rr, cc in blocks:
        small = sub(x, rr, cc)
        need(det(small) == 0, "vanishing petal")
        row = []
        for i, j in missing:
            entry = 0
            if i in rr and j in cc:
                u, v = rr.index(i), cc.index(j)
                cc2 = [z for z in range(len(cc)) if z != v]
                rr2 = [z for z in range(len(rr)) if z != u]
                entry = (-1) ** (u + v) * det(sub(small, rr2, cc2))
                small[u][v] += 1
                need(det(small) == entry, "multiaffine derivative")
                small[u][v] -= 1
            row.append(entry)
        jac.append(row)
    need(jac == eye(10) and det(jac) == 1, "integer jacobian")
    for p in FIELDS:
        need(rank(jac, p) == 10 and val(det(jac), p) == 1, "field jacobian")
    return jac


def completion(k, blocks):
    lft, rgt = factors(k, False)
    x = product(lft, rgt)
    need(sub(x, range(k), range(k)) == eye(k), "core point")
    for g, (rr, cc) in enumerate(blocks):
        for u, i in enumerate(rr[k:]):
            for v, j in enumerate(cc[k:]):
                res = x[i][j] - sum(x[i][z] * x[z][j] for z in range(k))
                need(res == int(u == v == 0), "test chart residual")
        for z in range(k):
            need(x[rr[-1]][z] == int(g < 9 and z == g // 3), "test C")
            need(x[z][cc[-1]] == int(g < 9 and z == g % 3), "test B")
    for p in FIELDS:
        need(rank(x, p) == k + 1, "full completion rank")
    return jacobian(k, blocks, x)


def weights(k, cells):
    n = k + 20
    lft, rgt = factors(k, True)
    orig = product(lft, rgt)
    for p in FIELDS:
        changed = set()
        for g in range(10):
            for i, a in enumerate(lft):
                li = int(k + 2 * g <= i < k + 2 * g + 2)
                for j, b in enumerate(rgt):
                    rj = -int(k + 2 * g <= j < k + 2 * g + 2)
                    # Laurent coefficients of the scaled matrix product, not values at t in F_p.
                    exp = li + rj
                    coeff = a[-1] * b[-1]
                    const = sum(v * w for v, w in zip(a[:-1], b[:-1]))
                    laur = {0: const}
                    laur[exp] = laur.get(exp, 0) + coeff
                    need(val(sum(laur.values()) - orig[i][j], p) == 0, "specialize t to one")
                    moving = any(e != 0 and val(c, p) for e, c in laur.items())
                    if moving:
                        changed.add((i, j))
                    off = (i, j) not in cells
                    one_end = (i >= k and (i - k) // 2 == g) or (j >= k and (j - k) // 2 == g)
                    need(bool(moving) == (off and one_end), "Laurent transport")
        allcells = set(itertools.product(range(n), repeat=2))
        need(changed == allcells - cells and len(changed) == 360, "outside flat")
    return len(changed)


def masks(k, cells, blocks):
    holes = list(itertools.product(range(3), repeat=2))
    omega = cells.difference(holes)
    rectangles = [set(itertools.product(rr, cc)) for rr, cc in blocks]
    hist = [0] * 10
    for word in range(1 << len(holes)):
        restored = {h for j, h in enumerate(holes) if (word >> j) & 1}
        u = omega | restored
        num = sum(box <= u for box in rectangles)
        costs = len(u - omega)
        need(num == (10 if costs == 9 else 0), "mask supported generators")
        height = min(profile(k, 2, num)) if num else 0
        need(height <= costs, "all witness masks")
        hist[costs] += 1
    need(hist == [math.comb(9, i) for i in range(10)], "mask histogram")
    return sum(hist)


def run():
    b = strata()
    for k in (2, 3):
        for s in (1, 4, 5):
            pattern(k, 1, s)
    print("strata=%d; fields=Q,F2,F3,F5; q=1 support controls=6" % b)
    for k in (3, 4):
        cells, blocks, cnt = pattern(k, 2, 10)
        j = completion(k, blocks)
        off = weights(k, cells)
        nm = masks(k, cells, blocks)
        print("r=%d rows=%d petals=%d dim=%d observed=%d jac_det=%d rank=%d T=%d outside=%d masks=%d" %
              (k + 1, cnt, len(blocks), len(cells) - 10, len(cells) - 9, det(j),
               k + 1, len(cells), off, nm))


# Mutation catalogue: physical single-line changes to computations, not to tests.
CHANGES = [
    ("sign = -sign", "sign = sign"),
    ("return sign * a[-1][-1]", "return sign * (1 + a[-1][-1])"),
    ("f * v - c * w", "f * v + c * w"),
    ("t += 1", "t += 0"),
    ("common &= neigh[i]", "common &= neigh[0]"),
    ('if bin(common).count("1") >= m:', 'if bin(common).count("1") > m:'),
    ("if (common >> j) & 1", "if (common >> j) & 2"),
    ("cells.update(itertools.product(lab, lab))", "cells.update(itertools.product(lab[:-1], lab))"),
    ("base[i][i] = 1", "base[i][i] = 0"),
    ("top[a][b] = 1", "top[a][b] = 2"),
    ("top[b][a] = 1", "top[b][a] = -1"),
    ("top[k + j][k + j] = 1", "top[k + j][k + j] = 0"),
    ("if available and j not in seen:", "if available and j not in seen and j != 0:"),
    ("i >= k or j >= k or base[i][j] != 0", "i >= k and j >= k or base[i][j] != 0"),
    ("d * d + (s if d <= q else 0)", "d * d + (s if d < q else 0)"),
    ("left[k + i][g // 3] = 1", "left[k + i][g % 3] = 1"),
    ("right[k + i][g % 3] = 1", "right[k + i][g // 3] = 1"),
    ("int(dense or not odd)", "int(not odd)"),
    ("if g < 9 and odd:", "if g <= 9 and odd and g // 3 < k:"),
    ("right[k + i][k] = e", "right[k + i][k] = 0"),
    ("right[j][j] = 1", "right[j][j] = 2"),
    ("last = k + 19", "last = k + 18"),
    ("rr.index(i), cc.index(j)", "rr.index(i), cc.index(i) if i in cc else cc.index(j)"),
    ("entry = (-1) ** (u + v)", "entry = (-1) ** (1 + u + v)"),
    ("small[u][v] += 1", "small[u][v] += 2"),
    ("exp = li + rj", "exp = li - rj"),
    ("coeff = a[-1] * b[-1]", "coeff = a[-1] + b[-1]"),
    ("restored = {h for j, h in enumerate(holes) if (word >> j) & 1}",
     "restored = {h for j, h in enumerate(holes) if (word >> j) & 2}"),
    ("num = sum(box <= u for box in rectangles)", "num = sum(not box.isdisjoint(u) for box in rectangles)"),
    ("return [d * d + (s if", "return [d + (s if"),
]


def call(path, mode):
    opts = ["-B", "-S"] + (["-O"] if mode else [])
    args = [sys.executable] + opts + [str(path), "--child", str(mode)]
    proc = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=45)
    need(not proc.stderr, "nonempty child stderr")
    return proc.returncode, proc.stdout


def mutate():
    source = Path(__file__).read_bytes()
    s = source.decode("ascii")
    prefix, suffix = s.split("# Mutation catalogue:", 1)
    need(len(s.splitlines()) > 300 and max(map(len, s.splitlines())) <= 115, "line gate")
    need(b"\r" not in source and source.endswith(b"\n") and not source.startswith(b"#!"), "file gate")
    tree = ast.parse(s)
    need(not any(type(n).__name__ in ("Div", "As" + "sert") for n in ast.walk(tree)), "syntax gate")
    constants = (n.value for n in ast.walk(tree) if isinstance(n, ast.Constant))
    need(all(type(v).__name__ != "fl" + "oat" for v in constants), "literals")
    unique = set()
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp).joinpath("physical.py")
        target.write_bytes(source)
        clean = [call(target, i) for i in (0, 1)]
        need(clean[0] == clean[1] and clean[0][0] == 0, "clean modes")
        for idx, (old, new) in enumerate(CHANGES, 1):
            need(prefix.count(old) == 1 and "\n" not in old + new and old != new, "invalid target %d" % idx)
            alt = prefix.replace(old, new, 1) + "# Mutation catalogue:" + suffix
            need(sum(a != b for a, b in zip(s.splitlines(), alt.splitlines())) == 1, "not single line")
            blob = alt.encode("ascii")
            key = hashlib.sha256(blob).digest()
            need(key not in unique, "duplicate")
            unique.add(key)
            target.write_bytes(blob)
            modes = [call(target, i) for i in (0, 1)]
            code, out = modes[0]
            need(modes[0] == modes[1] and code == 3 and b"FAIL math:" in out, "mutant %d survived" % idx)
            msg = out.split(b"FAIL math:")[-1].decode("ascii").strip()
            print("mutation %02d rejected in both modes: %s" % (idx, msg))
    print("physical mutants=%d; child comparison=byte-identical; stderr=empty" % len(unique))


def main():
    if sys.argv[1:2] == ["--child"]:
        m = int(sys.argv[2])
        if (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize) != (1, 1, m):
            raise SystemExit(97)
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        else:
            run()
    except Invalid as e:
        print("FAIL math: %s" % e)
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
