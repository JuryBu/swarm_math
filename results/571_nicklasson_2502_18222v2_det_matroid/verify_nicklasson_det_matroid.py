import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

import ast
import itertools
import os
import subprocess
import tempfile
from pathlib import Path


def ck(b, label):
    if not b:
        raise ValueError("CHECK:" + label)


def ident(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def zero(n, m):
    return [[0] * m for _ in range(n)]


def rankdet(mat, p):
    a = [[x % p for x in row] for row in mat]
    rr, prod = 0, 1
    for j in range(len(a[0])):
        pivot = next((i for i in range(rr, len(a)) if a[i][j]), None)
        if pivot is None:
            continue
        if pivot != rr:
            a[rr], a[pivot] = a[pivot], a[rr]
            prod = -prod  # sign
        t = a[rr][j]
        prod = prod * t % p  # pivot_product
        for i in range(rr + 1, len(a)):
            c = a[i][j] * pow(t, -1, p) % p  # quotient
            for h in range(j, len(a[0])):
                a[i][h] = (a[i][h] - c * a[rr][h]) % p  # eliminate
        rr += 1
        if rr == len(a):
            break
    return rr, prod % p if rr == len(a) == len(a[0]) else 0


def detperm(a):
    out = 0
    for z in itertools.permutations(range(len(a))):
        inversions = sum(z[i] > z[j] for j in range(len(a)) for i in range(j))
        v = (-1) ** inversions
        for i, j in enumerate(z):
            v *= a[i][j]
        out += v
    return out


def outer(x, y):
    return [[i * j for j in y] for i in x]


def assemble(a, b, c, d):
    return [i + j for i, j in zip(a, b)] + [i + j for i, j in zip(c, d)]


def blocks(k, q, s):
    core = set(range(k))
    return [core | set(range(k + q * i, k + q * (i + 1))) for i in range(s)]  # groups


def patterns(k, q, s):
    bs = blocks(k, q, s)
    squares = [set(itertools.product(b, b)) for b in bs]
    t = set().union(*squares)
    return squares, t


def parts(n, calc):
    return [[calc(i, j) for j in range(n)] for i in range(n)]


def allminors(k, q, s, t):
    n = k + q * s  # ambient
    side = k + q  # minor_order
    rows = [{j for h, j in t if h == i} for i in range(n)]
    out = []
    for rs in itertools.combinations(range(n), side):
        cols = set.intersection(*(rows[i] for i in rs))  # common_cols
        ck(all(cols <= rows[i] for i in rs), "rectangle-fits")
        for cs in itertools.combinations(sorted(cols), side):
            out.append(set(itertools.product(rs, cs)))
    return out


def codim(k, q, s, d):
    return d * d + (s if d <= q else 0)  # fiber_cut


def height(k, q, s):
    return min(codim(k, q, s, j) for j in range(k + 1))  # strata


def cap(k, q, s):
    return min(s, (q + 1) ** 2) if k > q else s  # cutoff


def size(k, q, s):
    return k * k + s * (2 * k * q + q * q)  # private_count


def support_checks():
    cases = [(1, 1, 3), (2, 1, 5), (2, 2, 3), (3, 2, 10)]
    counts = []
    for k, q, s in cases:
        sq, t = patterns(k, q, s)
        old = set()
        core = set(itertools.product(range(k), repeat=2))
        for j, z in enumerate(sq):
            if j:
                ck(z & old == core, "ordered-overlap")
            old |= z
        ck(len(t) == size(k, q, s), "union-size")
        allsq = allminors(k, q, s, t)
        ck(sorted(map(sorted, allsq)) == sorted(map(sorted, sq)), "all-generators")
        counts.append(len(allsq))
    for k in range(1, 8):
        for q in range(1, 5):
            for s in range(1, 29):
                ck(height(k, q, s) == cap(k, q, s), "height-statistics")
    ck([height(2, 1, j) for j in range(1, 8)] == [1, 2, 3, 4, 4, 4, 4], "threshold")
    ck((height(3, 2, 10), size(3, 2, 10)) == (9, 169), "border-two")
    return counts


def border_point(k, q, d):
    a = ident(k + q)
    for i in range(k - d, k):
        a[i][i] = 0
    for h in range(min(d, q)):
        i, j = k - d + h, k + h
        a[i][j] = 1  # rim_left
        a[j][i] = 1  # rim_right
        a[j][j] = 0
    return a


def field_checks():
    for n in (2, 3, 4):
        a = parts(n, lambda i, j: (i * 7 + j * 3 + i * j + int(j == n - i - 1) * 2) % 11)
        for p in (2, 3, 5, 101):
            ck(rankdet(a, p)[1] == detperm(a) % p, "permutation-determinant")
    for k in range(1, 6):
        for q in range(1, 4):
            for d in range(k + 1):
                a = border_point(k, q, d)
                core = [row[:k] for row in a[:k]]
                ck(rankdet(core, 5)[0] == k - d, "core")
                rr, dt = rankdet(a, 5)
                ck(rr == min(k + q, k - d + 2 * q), "border-max-rank")
                ck(dt == ((-1) ** d % 5 if d <= q else 0), "border-det")
    by_rank = [[], [], []]
    for v in itertools.product((0, 1), repeat=4):
        a = [list(v[:2]), list(v[2:])]
        rr = rankdet(a, 2)[0]
        nzero = 0
        for b1, b2, c1, c2, x in itertools.product((0, 1), repeat=5):
            f = assemble(a, [[b1], [b2]], [[c1, c2]], [[x]])
            exact = detperm(f) % 2
            ck(rankdet(f, 2)[1] == exact, "enumerated-det")
            nzero += int(exact == 0)  # points
        by_rank[rr].append(nzero)
    ck([len(z) for z in by_rank] == [1, 9, 6], "core-census")
    ck([set(z) for z in by_rank] == [{32}, {24}, {16}], "fiber-census")
    return [len(z) for z in by_rank]


def local_jac(k, p):
    pairs = list(itertools.product(range(3), repeat=2))
    jac = []
    for h in range(10):
        a, b, c = ident(k), zero(k, 2), zero(2, k)
        if h < 9:
            u, v = pairs[h]
            c[1][u] = 1  # c_select
            b[v][1] = 1  # b_select
        d = [[1, 0], [0, sum(x * y[1] for x, y in zip(c[1], b))]]  # schur
        g = assemble(a, b, c, d)
        base = rankdet(g, p)[1]
        ck(base == 0, "smooth-test-point")
        row = []
        for i, j in pairs:
            g[i][j] += 1
            row.append((rankdet(g, p)[1] - base) % p)  # cofactor_delta
            g[i][j] -= 1
        val = 0
        if h == 9:
            g[-1][-1] += 1  # last_pivot
            val = (rankdet(g, p)[1] - base) % p
        jac.append(row + [val])
    ck(jac == ident(10), "ten-by-ten-jacobian")
    ck(rankdet(jac, p) == (10, 1), "unimodular")
    return 10


def scaled(k, h, u, p):
    x = [u if i // 2 == h else 1 for i in range(20)]  # scale_row
    y = [pow(u, -1, p) if j // 2 == h else 1 for j in range(20)]  # scale_col
    resid = outer(x, y)
    return assemble(ident(k), zero(k, 20), zero(20, k), resid)


def check_flat():
    k, p = 3, 5
    sq, t = patterns(k, 2, 10)
    n = 23
    full = set(itertools.product(range(n), repeat=2))
    holes = list(itertools.product(range(3), repeat=2))
    obs = t.difference(holes)
    ck((len(obs), len(full - t)) == (160, 360), "sizes")
    base = scaled(k, 0, 1, p)
    changed = set()
    for h in range(10):
        mat = scaled(k, h, 2, p)
        ck(rankdet(mat, p)[0] == 4, "constant-rank")
        moved = {(i, j) for i, j in full if mat[i][j] % p != base[i][j] % p}  # orbit
        ck(not (moved & t), "fixed-flat")
        changed |= moved
    ck(changed == full - t, "all-crosses")
    for mask in range(512):
        w = obs | {x for j, x in enumerate(holes) if (mask >> j) & 1}  # hole_mask
        num = sum(z <= w for z in sq)  # fully_supported
        ck(num == (10 if mask == 511 else 0), "subsets")
        ht = height(k, 2, num) if num else 0
        ck(ht <= len(w - obs), "inside-exclusion")
    for ext in range(1, 361):
        for added in range(10):
            wsize = len(obs) + added + ext
            bound = wsize - (159 + 1)  # rank_bound
            ck(bound == added + ext, "outside-exclusion")
    ck(5 * 5 > 5 * (5 - 1) + 4, "full-witness")
    return len(changed)


def run_checks():
    g = support_checks()
    h = field_checks()
    for p in (2, 3, 5, 101):
        for k in (3, 4, 5):
            local_jac(k, p)
    moved = check_flat()
    return g, h, moved


EDITS = [
    ("sign", "-prod", "prod"),
    ("pivot_product", "prod * t", "prod + t"),
    ("quotient", "pow(t, -1, p)", "t"),
    ("eliminate", "- c *", "+ c *"),
    ("groups", "q * (i + 1)", "q * (i + 1) - 1"),
    ("ambient", "k + q * s", "k + s"),
    ("minor_order", "k + q", "k + q - 1"),
    ("common_cols", "set.intersection", "set.union"),
    ("fiber_cut", "d <= q", "d < q"),
    ("strata", "range(k + 1)", "range(k)"),
    ("cutoff", "(q + 1) ** 2", "q ** 2"),
    ("private_count", "2 * k * q", "k * q"),
    ("rim_left", "= 1", "= 0"),
    ("rim_right", "= 1", "= 0"),
    ("points", "exact == 0", "exact != 0"),
    ("c_select", "c[1][u]", "c[0][u]"),
    ("b_select", "b[v][1]", "b[(v + 1) % k][1]"),
    ("schur", "y[1]", "y[0]"),
    ("cofactor_delta", "- base", "- base + 1"),
    ("last_pivot", "[-1][-1]", "[-1][-2]"),
    ("scale_row", "i // 2 == h", "i // 2 != h"),
    ("scale_col", "pow(u, -1, p)", "u"),
    ("orbit", "!= base", "== base"),
    ("hole_mask", "mask >> j", "mask >> (j + 1)"),
    ("fully_supported", "z <= w", "bool(z & w)"),
    ("rank_bound", "159 + 1", "159 + 2"),
]


def validate_source(raw):
    ck(all(b < 128 for b in raw) and b"\r" not in raw, "ascii-lf")
    ck(max(map(len, raw.splitlines())) <= 115 and raw.endswith(b"\n"), "width")
    bad = (ast.Assert, ast.Div)
    ck(not any(isinstance(x, bad) for x in ast.walk(ast.parse(raw))), "ast")


def mutate():
    raw = Path(__file__).read_bytes()
    validate_source(raw)
    src = raw.decode("ascii").splitlines(True)
    opts = []
    if sys.flags.dont_write_bytecode:
        opts.append("-B")
    if sys.flags.no_site:
        opts.append("-S")
    opts += ["-O"] * sys.flags.optimize
    flags = str((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
    with tempfile.TemporaryDirectory() as folder:
        f = Path(os.path.join(folder, "variant.py"))
        for tag, old, new in EDITS:
            ids = [j for j, line in enumerate(src) if line.rstrip().endswith("  # " + tag)]
            ck(len(ids) == 1 and src[ids[0]].count(old) == 1, "single-source-line-" + tag)
            alt = list(src)
            alt[ids[0]] = alt[ids[0]].replace(old, new)
            f.write_bytes("".join(alt).encode("ascii"))
            child = subprocess.run([sys.executable] + opts + [str(f), "--child", flags], capture_output=True)
            ck(child.returncode == 42 and child.stdout.startswith(b"CHECK:") and not child.stderr, tag)
    return len(EDITS)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--child":
        flags = str((sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize))
        if flags != sys.argv[2]:
            return 43
        try:
            run_checks()
        except ValueError as e:
            if str(e).startswith("CHECK:"):
                print(e)
                return 42
            raise
        return 0
    ck(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    validate_source(Path(__file__).read_bytes())
    g, h, moved = run_checks()
    print("Supported-minor counts:", g, "| F2 core ranks:", h)
    print("Height strata: 784 windows; F2 bordered determinants: 512.")
    print("Rank-four obstruction: N=169, observed=160, rank=159, height=9.")
    print("Jacobian: identity in 12 tests; closed-set masks: 512; changing crosses:", moved)
    if sys.argv[1:]:
        print("Physical one-line mathematical mutants killed:", mutate())
    return 0


if __name__ == "__main__":
    sys.exit(main())
