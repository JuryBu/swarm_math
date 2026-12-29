"""Exact consequent-space certificates (standalone CPython 3.9+, standard library)."""

import ast
import hashlib
import itertools
import math
import re
import subprocess
import sys
import tarfile
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

ROOT = Path(__file__).resolve().parent
ARCH = "067617c5d201fe221514d6db330a9bec357cb34dc92ed55b9e10e562f58df6e2"
PDF = "c6bca729d206dae5e84b4c593c2f379ddffb1f7196754ffb2db2c5565dc481e4"
PAIRS = ((0, 0), (0, 1), (1, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3))
WIT = (1, -2, 1, 4, -2, -4, 2, 4, -4, 1)


def check(ok, tag):
    if not ok:
        raise ValueError("certificate: " + tag)


def digest(data):
    return hashlib.sha256(data).hexdigest()


FIG_SHA = "c661dfac0832c4ddbd86aa00c67e0c88e917db6a9b95b524ffdc118f68702a58"
TABLE4_ROWS = (
    ('1', '-2', '1', '2', '-2', '-2', '2', '1', '-2', '1'),
    ('1', '-2', '1', '-2', '-2', '2', '2', '1', '2', '1'),
    ('1', '-2', '1', '0', '-2', '0', '2', '0', '0', '1'),
    ('0', '1', '0', '0', '-1', '0', '0', '0', '0', '0'),
    ('0', '1', '0', '0', '1', '0', '-1', '0', '0', '0'),
    ('0', '0', '1', '0', '0', '0', '1', '0', '0', '1'),
    ('0', '0', '0', '0', '0', '1', '1', '1', '1', '0'),
    ('0', '0', '0', '0', '0', '1', '-1', '-1', '1', '0'),
    ('0', '0', '0', '0', '0', '0', '0', '0', '0', '1'),
    ('1', 'a_2', '0', '0', '-1', '0', '-a_2', '0', '0', '0'),
    ('1', '-1', '0', '0', 'a_5', '0', '-a_5', '0', '0', '0'),
    ('1', '0', '-1', '0', '0', '0', '0', 'a_8', '0', '-1'),
    ('1', '0', '0', 'a_4', '0', '0', '0', '0', '0', '0'),
    ('0', '1', 'a_3', '0', '0', '0', '0', '0', '0', '0'),
    ('0', '1', '-1', 'a_4', '0', '-a_4', '0', '0', '0', '0'),
    ('0', '1', '-1', '0', 'a_5', '0', '-a_5', '0', '0', '0'),
    ('0', '1', '0', 'a_4', '0', '-a_4', '0', '0', '0', '0'),
    ('0', '1', '0', 'a_4', '0', '0', '0', '0', '0', '0'),
    ('0', '1', '0', 'a_4', '0', '0', '-1', '0', '-a_4', '0'),
    ('0', '1', '0', '0', '0', '0', 'a_7', '0', '0', '0'),
    ('0', '1', '0', '0', 'a_5', '0', '-1', '0', '0', '-a_5'),
    ('0', '0', '1', '0', '0', '0', 'a_7', '0', '0', '0'),
    ('0', '0', '1', '0', '0', '0', 'a_7', '0', '0', '-a_7-1'),
    ('0', '0', '0', '1', 'a_5', '-1', '-a_5', '0', '0', '0'),
    ('0', '0', '0', '1', 'a_5', '0', '0', '0', '0', '0'),
    ('0', '0', '0', '1', 'a_5', '0', '0', '0', '-1', '0'),
    ('0', '0', '0', '1', 'a_5', '0', '0', '0', '-1', '-a_5'),
    ('0', '0', '0', '1', '0', 'a_6', '0', '0', '0', '0'),
    ('0', '0', '0', '1', '0', '-1', '0', 'a_8', '-1', '0'),
    ('0', '0', '0', '1', '0', '0', '0', '0', 'a_9', '0'),
    ('0', '0', '0', '1', '0', '0', 'a_7', '0', '0', '0'),
    ('0', '0', '0', '0', '1', '0', 'a_7', '0', '0', '0'),
    ('0', '0', '0', '0', '1', '0', '0', '0', '0', 'a_10'),
    ('0', '0', '0', '0', '0', '1', '0', 'a_8', '0', '0'),
    ('0', '0', '0', '0', '0', '0', '1', '0', '0', 'a_10'),
    ('0', '0', '0', '0', '0', '0', '0', '0', '1', 'a_10'),
    ('1', 'a_2', 'a_3', '0', '0', '0', '0', '0', '0', '0'),
    ('1', 'a_2', '-a_2-1', 'a_4', '0', '-a_4', '0', '0', '0', '0'),
    ('1', '0', '0', 'a_4', 'a_5', '0', '0', '0', '-a_4', '-a_5-1'),
    ('1', '0', '0', '0', 'a_5', '0', '0', '0', '0', 'a_10'),
    ('0', '0', '1', '0', '0', 'a_6', '0', 'a_8', '0', '0'),
    ('0', '0', '0', '0', '0', '0', '0', '1', 'a_9', 'a_10'),
)


def source(root):
    pack = root.joinpath("sources", "2512.04190v1.tar.gz")
    pdf = root.joinpath("sources", "2512.04190v1.pdf")
    if pack.exists() and pdf.exists():
        check(digest(pack.read_bytes()) == ARCH and digest(pdf.read_bytes()) == PDF, "originals")
        with tarfile.open(pack) as tar:
            return tar.extractfile("latex-AILOATS-15-long-version.tex").read().decode("utf-8")
    return None


def shape(s):
    mid = 5 + s
    outer = (0,) + tuple(range(1, s)) + (mid,) + tuple(range(s + 3, 6))
    inner = (mid, s, s + 1, s + 2)
    return outer, inner


def layout(mult):
    basis = ((0,), (1,), (2,), (3,)) if mult == 1 else PAIRS
    rows = []
    for s in (1, 2, 3):
        for side in shape(s):
            for edge in (*range(6), 5 + s):
                rows.append(tuple(tuple(sorted((edge,) + tuple(side[i] for i in q))) for q in basis))
    cols = sorted(set(itertools.chain.from_iterable(rows)))
    return rows, cols


def word(key):
    wrap = lambda w, n: "L(" * n + w + ")" * n
    leaves = [wrap("*", key.count(i)) for i in range(1, 6)]
    for s in (1, 2, 3):
        n = key.count(5 + s)
        if n:
            i = s - 1
            leaves[i:i + 3] = [wrap("".join(leaves[i:i + 3]), n)]
            break
    return wrap("".join(leaves), key.count(0))


def cross_figure(tex, rows):
    got = sorted(tuple(map(word, r)) for r in rows)
    got_sha = digest("\n".join("|".join(r) for r in got).encode("ascii"))
    check(got_sha == FIG_SHA, "figure all entries")
    if tex is not None:
        lines = tex.splitlines()
        t = "\n".join(lines[669:714]).replace("{*}", "*")
        cols = {int(i): w for i, w in re.findall(r"(\d+)\s*&\\quad\s+([*L()]+)", t)}
        fig = []
        for line in lines[740:782]:
            cells = re.findall(r"(?:^|[ !])([.abcd])(?=\s|$)", line)
            check(len(cells) == 42, "figure width")
            fig.append(tuple(cols[cells.index(x) + 1] for x in "abcd"))
        check(sorted(fig) == got, "figure tex entries")


def table(tex):
    rows = list(TABLE4_ROWS)
    if tex is not None:
        sec = tex.split(r"\multicolumn{10}{l|}{\text{Isolated points}}", 1)[1].split(r"\end{array}", 1)[0]
        parsed = []
        for line in sec.splitlines():
            if re.match(r"^\s*[01]\s*&", line):
                bits = line.strip().split("&")[:10]
                parsed.append(tuple(c.strip().replace("{", "").replace("}", "") for c in bits))
        check(parsed == rows, "table tex sync")
    dense = [tuple(map(int, r)) for r in rows if "0" not in r]
    check(len(rows) == 42 and len(dense) == 2, "table supports")
    check(all(r[0] == 1 and r[7] == 1 for r in dense), "dense table coordinates")
    check(all(WIT) and WIT[0] == 1 and WIT[7] != 1, "projective exclusion")


def matrix(rows, cols, coeff):
    out = []
    for row in rows:
        v = [0] * len(cols)
        for k, a in zip(row, coeff):
            v[cols.index(k)] += a
        out.append(v)
    return out


def rank(rows, prime=0):
    a = [r[:] for r in rows]
    if prime:
        a = [[x % prime for x in r] for r in a]
    h = 0
    for j in range(len(a[0])):
        idx = next((i for i in range(h, len(a)) if a[i][j]), None)
        if idx is None:
            continue
        a[h], a[idx] = a[idx], a[h]
        p = a[h][j]
        for i in range(h + 1, len(a)):
            q = a[i][j]
            if not q:
                continue
            row = [p * x - q * y for x, y in zip(a[i], a[h])]
            if prime:
                row = [x % prime for x in row]
            else:
                g = max(1, math.gcd(*row))
                row = [x // g for x in row]
            a[i] = row
        h += 1
        if h == len(a):
            break
    return h


def linear(side, co):
    return [sum(a for j, a in zip(side, co) if j == i) for i in range(9)]


def small(a, b, c, d, prime):
    co = (a, b, c, d)
    pure = []
    fibers = 0
    for s in (1, 2, 3):
        outer, inner = (linear(side, co) for side in shape(s))
        k = s + 5
        if a or co[s]:
            fibers += 7
            pure.append([a * u - co[s] * v for u, v in zip(outer[:6], inner[:6])])
        else:
            fibers += rank([outer[:6], inner[:6]], prime)
            pure.extend([outer[:6], inner[:6]])
    r = rank(pure, prime)
    return fibers + 21 - math.comb(7 - r, 2)


def classified(a, b, c, d):
    if not a:
        return not (b and c and d)
    return (not c and not b) or (not c and not d) or (a + b == a + d == 0)


def finite_check(rows, cols):
    count = 0
    for p in (2, 3, 5):
        for leading in range(4):
            for tail in itertools.product(range(p), repeat=3 - leading):
                v = (0,) * leading + (1,) + tail
                a, b, c, d = v
                bound = small(*v, p)
                is_drop = not (b and c and d) if not a else (not c and not b * d) or (b == d == p - 1)
                check(rank(matrix(rows, cols, v), p) == bound, "finite fiber")
                check((bound < 36) == is_drop, "finite locus")
                count += 1
    return count


def poly(terms):
    out = {}
    for key, v in terms:
        out[key] = out.get(key, 0) + v
    return {k: v for k, v in out.items() if v}


def add(x, y, scale=1):
    return poly(list(x.items()) + [(k, scale * v) for k, v in y.items()])


def mul(x, y):
    return poly((tuple(sorted(a + b)), c * d) for a, c in x.items() for b, d in y.items())


def vdiff(a, b):
    return [add(x, y, -1) for x, y in zip(a, b)]


def symbolic():
    z = {}
    u = {(): 1}
    b, c, d = [{(i,): 1} for i in range(3)]
    coef = (u, b, c, d)
    fs = []
    for s in (1, 2, 3):
        o, i = shape(s)
        A = dict(zip(o, coef))
        B = dict(zip(i, coef))
        fs.append([add(A.get(k, z), mul(coef[s], B.get(k, z)), -1) for k in range(6)])
    neg = lambda x: add(z, x, -1)
    e = add(mul(c, c), mul(b, d), -1)
    x = neg(mul(b, add(b, u)))
    y = mul(c, add(d, u))
    w = neg(mul(c, add(b, u)))
    t = mul(d, add(d, u))
    P = [z, x, z, e, y, z]
    Q = [z, z, w, neg(e), z, t]
    check(vdiff(fs[0], fs[1]) == P and vdiff(fs[1], fs[2]) == Q, "residuals")
    minors = [add(mul(P[i], Q[j]), mul(P[j], Q[i]), -1) for i, j in itertools.combinations(range(6), 2)]
    check(sum(bool(k) for k in minors) == 8, "symbolic minors")
    # Nonzero flags of b,c,d,b+1,d+1,c*c-b*d. All field-realizable flags survive the filters.
    for B, C, D, H, K, E in itertools.product((False, True), repeat=6):
        if (not B and not H) or (not D and not K):
            continue
        if (C != (B and D)) and not E:
            continue
        if not C and not (B and D) and E:
            continue
        # Two rows overlap only at the e coordinate; other columns contain one monomial each.
        first = B and H or C and K
        second = C and H or D and K
        independent = first and second or E and (first or second)
        target = (not C and (not B or not D)) or (not H and not K)
        check((not independent) == target, "all-field support logic")


def square(t):
    q = (1, -1, t, -1)
    return tuple(q[i] * q[j] * (1 if i == j else 2) for i, j in PAIRS)


def cube_relation(t):
    q = (1, -1, t, -1)
    rows = []
    for s in (1, 2, 3):
        o, i = (linear(side, q) for side in shape(s))
        sign = {1: 1, 2: 0, 3: -1}[s]
        for k, l in ((1, 3), (3, 1)):
            rows += [sign * (k * o[h] + l * i[h]) for h in (*range(6), s + 5)]
    return rows


def universal_cube(rows):
    z = {}
    p = {(): 1}
    n = {(): -1}
    t = {(0,): 1}
    q = (p, n, t, n)
    sq = [mul(q[i], q[j]) for i, j in PAIRS]
    sq = [a if i == j else add(a, a) for (i, j), a in zip(PAIRS, sq)]
    weights = []
    for s in (1, 2, 3):
        o, i = (dict(zip(side, q)) for side in shape(s))
        for k, l in ((1, 3), (3, 1)):
            for h in (*range(6), s + 5):
                part = add(mul({(): k}, o.get(h, z)), mul({(): l}, i.get(h, z)))
                weights.append(mul({(): {1: 1, 2: 0, 3: -1}[s]}, part))
    out = {}
    for w, row in zip(weights, rows):
        for col, a in zip(row, sq):
            out[col] = add(out.get(col, {}), mul(w, a))
    check(len(out) == 140 and not any(out.values()) and weights[0] == p, "universal cubic")


def minor_witness(m, cols, expect):
    k = len(cols)
    a = [[row[j] for j in cols] for row in m[:k]]
    prev = 1
    sign = 1
    for j in range(k - 1):
        t = next((i for i in range(j, k) if a[i][j]), None)
        check(t is not None, "minor pivot")
        if t != j:
            a[j], a[t] = a[t], a[j]
            sign = -sign
        pivot = a[j][j]
        for i in range(j + 1, k):
            for h in range(j + 1, k):
                a[i][h], r = divmod(pivot * a[i][h] - a[i][j] * a[j][h], prev)
                check(not r, "exact division")
        prev = pivot
    check(sign * a[-1][-1] == expect, "signed minor")


def explicit_minors(rows, cols):
    tail = (42, 43, 44, 45, 46, 47, 50, 57, 75, 76, 77, 78, 80, 82, 100, 101, 102, 105)
    c41 = tuple(range(16)) + (17, 18, 19, 20, 22, 24, 25) + tail
    c42 = tuple(range(23)) + (24,) + tail
    minor_witness(matrix(rows, cols, WIT), c41, -9437184)
    minor_witness(matrix(rows, cols, tuple(range(1, 11))), c42, 3427648537559040)



def verify(root):
    tex = source(root)
    rows, cols = layout(1)
    check((len(rows), len(cols), len(set(rows))) == (42, 42, 42), "one dimensions")
    cross_figure(tex, rows)
    symbolic()
    for v in ((1, 2, 3, 5), (0, 3, 4, 5), (1, -1, 3, -1), (1, 0, 0, 5),
              (1, 7, 0, 0), (0, 1, 0, 5), (0, 1, 6, 0), (0, 0, 1, 6), (0, 0, 0, 1)):
        r = rank(matrix(rows, cols, v))
        check(r == small(*v, 0) and (r < 36) == classified(*v), "rational chart")
    count = finite_check(rows, cols)
    rows, cols = layout(2)
    check((len(rows), len(cols), len(set(rows))) == (42, 140, 42), "two dimensions")
    check(rank(matrix(rows, cols, tuple(range(1, 11)))) == 42, "generic witness")
    explicit_minors(rows, cols)
    universal_cube(rows)
    table(tex)
    check(square(2) == WIT, "square")
    ranks = []
    for t in (-3, -2, -1, 0, 1, 2, 3, 5):
        mat = matrix(rows, cols, square(t))
        rel = cube_relation(t)
        check(any(rel) and all(sum(x * y for x, y in zip(rel, col)) == 0 for col in zip(*mat)), "cube")
        ranks.append(rank(mat))
    check(ranks == [41, 41, 40, 41, 40, 41, 41, 41], "cubic family ranks")
    print("ONE exact symbolic chart: 8 nonzero minors; infinity: three coordinate lines")
    print("FIGURE 2 all 1764 entries; finite projective fibers:", count)
    print("TWO rank 42 generic witness; square at t=2 has rank 41; excluded from 42 rows")
    print("UNIVERSAL cubic: 140 zero coefficient polynomials over Z[t]")
    print("SQUARE sample ranks:", *ranks)


def mutate(root):
    # Transform individual source lines in separate files, not in-memory flags.
    here = Path(__file__).resolve()
    original = here.read_bytes().decode("ascii")
    cases = [
        ("(0, 0), (0, 1)", "(0, 2), (0, 1)"),
        ("(0, 3), (1, 2)", "(0, 3), (1, 1)"),
        ("(2, 3), (3, 3)", "(2, 3), (1, 3)"),
        ("mid = 5 + s", "mid = 4 + s"),
        ("inner = (mid, s,", "inner = (mid, 0,"),
        ("s + 1, s + 2)", "s + 2, s + 1)"),
        ("(edge,) + tuple", "(0,) + tuple"),
        ("key.count(5 + s)", "key.count(4 + s)"),
        ("i = s - 1", "i = s"),
        ("v[cols.index(k)] += a", "v[cols.index(k)] += (a if a != 4 else 5)"),
        ("p * x - q * y", "p * x + q * y"),
        ("fibers += 7", "fibers += 6"),
        ("a * u - co[s] * v", "a * u + co[s] * v"),
        ("pure.extend([outer[:6], inner[:6]])", "pure.extend([inner[:6], inner[:6]])"),
        ("fibers + 21", "fibers + 20"),
        ("not (b and c and d)", "not (b and d)"),
        ("a + b == a + d == 0", "a - b == a + d == 0"),
        ("mul(c, c), mul(b, d), -1", "mul(c, c), mul(b, d), 1"),
        ("x = neg(mul(b,", "x = neg(mul(c,"),
        ("y = mul(c, add(d, u))", "y = mul(d, add(d, u))"),
        ("w = neg(mul(c,", "w = neg(mul(b,"),
        ("t = mul(d, add(d, u))", "t = mul(d, add(b, u))"),
        ("second = C and H or D and K", "second = C and H and D and K"),
        ("first and second or E", "first and second and E"),
        ("q[i] * q[j]", "q[i] * q[i]"),
        ("3: -1}[s]", "3: 1}[s]"),
        ("((1, 3), (3, 1))", "((1, 2), (3, 1))"),
        ("k * o[h] + l * i[h]", "k * o[h] - l * i[h]"),
    ]
    body, tail = original.split("\ndef mutate(root):", 1)
    with tempfile.TemporaryDirectory() as tmp:
        for j, (old, new) in enumerate(cases):
            check(old in body and old != new, "mutation design")
            changed = body.replace(old, new, 1) + "\ndef mutate(root):" + tail
            check(sum(x != y for x, y in zip(original.splitlines(), changed.splitlines())) == 1, "one line")
            ast.parse(changed)
            mut = Path(tmp).joinpath("case_%02d.py" % (j + 1))
            mut.write_bytes(changed.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run(cmd + [str(mut), "--child", str(root)], capture_output=True)
            check(p.returncode != 0 and b"certificate:" in p.stderr, "survived or unrelated " + str(j + 1))
    print("physical single-line mathematical mutants killed: %d/%d" % (len(cases), len(cases)))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        verify(Path(sys.argv[2]))
    else:
        verify(ROOT)
        if sys.argv[1:] == ["--mutate"]:
            mutate(ROOT)
