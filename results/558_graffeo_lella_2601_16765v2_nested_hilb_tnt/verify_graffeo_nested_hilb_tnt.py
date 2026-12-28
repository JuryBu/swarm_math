import ast
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

REJECT = 43


def check(ok):
    if not ok:
        raise ValueError("mathematical check")


def add(row, j, v):
    value = row.get(j, 0) + v
    if value:
        row[j] = value
    elif j in row:
        del row[j]


def scaled_sub(left, a, right, b):
    out = {j: a * v for j, v in left.items() if a * v}
    for j, v in right.items():
        add(out, j, -b * v)
    g = math.gcd(*out.values()) if out else 1
    if g > 1:
        out = {j: v // g for j, v in out.items()}
    return out


def insert(row, table, stop=None):
    while row:
        p = min(row)
        if stop is not None and p >= stop:
            break
        old = table.get(p)
        if old is None:
            table[p] = row
            return None
        a = old[p]
        b = row[p]
        g = math.gcd(a, b)
        row = scaled_sub(row, a // g, old, b // g)
    return row


def rank(rows):
    piv = {}
    for r in rows:
        insert(r, piv)
    return len(piv)


def integer_row(row):
    den = math.lcm(*(getattr(v, "denominator", 1) for v in row.values()))
    return {j: int(v * den) for j, v in row.items() if v}


def gens(k, lam):
    seq = [{(i, j): 1} for i in range(k) for j in range(i + 1, k)]
    for i in range(2, k):
        seq.append({(0, 0): lam[1] - lam[i], (1, 1): lam[i] - lam[0], (i, i): lam[0] - lam[1]})
    for q in seq:
        check(not sum(v for (i, j), v in q.items() if i == j))
        check(not sum(v * lam[i] for (i, j), v in q.items() if i == j))
    check(len(seq) == math.comb(k + 1, 2) - 2)
    return seq


def syzygies(k, gen):
    cubes = list(itertools.combinations_with_replacement(range(k), 3))
    pos = {q: i for i, q in enumerate(cubes)}
    num = len(cubes)
    piv = {}
    rel = []
    products = []
    for a, q in enumerate(gen):
        for h in range(k):
            row = {pos[tuple(sorted((i, j, h)))]: v for (i, j), v in q.items()}
            products.append(row.copy())
            row[num + k * a + h] = 1
            residual = insert(row, piv, num)
            if residual is not None:
                rel.append({j - num: v for j, v in residual.items()})
    check(len(piv) == math.comb(k + 2, 3))
    check(len(rel) == k * len(gen) - num)
    for r in rel:
        recon = {}
        for idx, v in r.items():
            for j, w in products[idx].items():
                add(recon, j, v * w)
        check(not recon)
    check(rank(rel) == len(rel))
    return rel


def projected(g, t, s):
    out = {}
    for (i, j), v in g.items():
        for a in range(s):
            for b in range(s):
                key = tuple(sorted((a, b)))
                add(out, key, v * t[i] ** a * t[j] ** b)
    return out


def primal(k, s, lam, t, gen, rel, extra):
    m = len(gen)
    lower = []
    rows = []
    for r in rel:
        rows.append(r.copy())
        rows.append({j: v * lam[j % k] for j, v in r.items()})
        for h in range(k):
            lower.append({j // k: v for j, v in r.items() if j % k == h})
    check(rank(lower) == m)
    check(rank(rows) == k * m - 3 * k)
    translations = []
    for h in range(k):
        vec = {}
        for a, q in enumerate(gen):
            for (i, j), v in q.items():
                if i == h:
                    add(vec, k * a + j, v)
                if j == h:
                    add(vec, k * a + i, v)
        check(all(sum(v * vec.get(c, 0) for c, v in row.items()) == 0 for row in rows))
        translations.append(vec)
    check(rank(translations) == k)
    sym = list(itertools.combinations_with_replacement(range(s), 2))
    width = len(sym)
    lower_a = []
    for i, j, l in itertools.product(range(s), repeat=3):
        for h in range(s):
            row = {}
            if h == i:
                add(row, sym.index(tuple(sorted((j, l)))), 1)
            if h == j:
                add(row, sym.index(tuple(sorted((i, l)))), -1)
            lower_a.append(row)
    for a, g in enumerate(gen):
        vals = projected(g, t, s)
        lower_a.append({c: vals.get(pair, 0) for c, pair in enumerate(sym) if vals.get(pair, 0)})
        for b in range(s):
            row = {k * a + i: t[i] ** b for i in range(k)}
            for c, pair in enumerate(sym):
                add(row, k * m + b * width + c, -vals.get(pair, 0))
            rows.append(row)
    check(rank(lower_a) == width)
    col = k * m + s * width
    intrinsic = col - rank(rows) + k - s
    graph = rows + [{col + j: 1, col + extra + j: -1} for j in range(extra)]
    ambient = col + 2 * extra - rank(graph) + k - s
    check(ambient == intrinsic + extra)
    return ambient


def dual(k, s, t, lam):
    d = k - s
    pp = [math.prod(v - w for w in t if w != v) for v in t]
    zz = [[Q(v ** a, p) for v, p in zip(t, pp)] for a in range(d)]
    uu = [[v ** a for v in t] for a in range(s)]
    check(all(sum(x * y for x, y in zip(u, z)) == 0 for u in uu for z in zz))
    check(rank([{i: v for i, v in enumerate(u)} for u in uu]) == s)
    check(rank([integer_row(dict(enumerate(z))) for z in zz]) == d)
    col = 2 * k + d + 2 * s
    rows = []
    for a, u in enumerate(uu):
        for z in zz:
            for i in range(k):
                row = {}
                add(row, k + i, u[i] * z[i])
                for j in range(k):
                    if i != j:
                        inv = Q(1, lam[i] - lam[j])
                        add(row, j, inv * (u[i] * z[j] + u[j] * z[i]))
                        add(row, i, -inv * u[j] * z[j])
                for h in range(d):
                    add(row, 2 * k + h, -u[i] * z[h])
                add(row, 2 * k + d + 2 * a, -z[i])
                add(row, 2 * k + d + 2 * a + 1, -lam[i] * z[i])
                rows.append(integer_row(row))
    if 2 <= s <= k - 2:
        residues(t, lam, pp)
    return col - rank(rows) + k


def residues(t, lam, pp):
    for i, v in enumerate(t):
        u = [w - v for w in t]
        z = [Q(w - v, p) for w, p in zip(t, pp)]
        check(u[i] == z[i] == 0)
        val = sum(Q(u[j], lam[j] - lam[i]) * z[j] for j in range(len(t)) if j != i)
        target = Q(2 * v, math.prod(-v - w for w in t))
        check(val == target != 0)
    check(rank([{a: v ** a for a in range(4)} for v in t]) == 4)


def case(n, k, s):
    t = list(range(1, k + 1))
    lam = [v * v for v in t]
    gen = gens(k, lam)
    rel = syzygies(k, gen)
    a = primal(k, s, lam, t, gen, rel, n - k)
    b = dual(k, s, t, lam)
    check(a == b + n - k)
    if 2 <= s <= k - 2:
        check(a == n)
    else:
        check(a > n)
    return (n, k, s, len(gen), len(rel), a, 0)


def examples(short):
    if short:
        cases = [(4, 4, 2), (4, 4, 1), (4, 4, 3)]
    else:
        cases = [(k, k, s) for k in range(4, 9) for s in range(2, k - 1)]
        cases.extend([(4, 4, 0), (4, 4, 1), (4, 4, 3), (4, 4, 4), (8, 4, 2)])
    return [case(*c) for c in cases]


MUTATIONS = [
    ('for j in range(i + 1, k)', 'for j in range(i + 2, k)'),
    ('lam[1] - lam[i]', 'lam[1] + lam[i]'),
    ('lam[i] - lam[0]', 'lam[i] + lam[0]'),
    ('lam[0] - lam[1]', 'lam[0] + lam[1]'),
    ('math.comb(k + 1, 2) - 2', 'math.comb(k + 1, 2) - 1'),
    ('sorted((i, j, h))', 'sorted((i, j, i))'),
    ('row[num + k * a + h] = 1', 'row[num + k * a + h] = 2 + h'),
    ('math.comb(k + 2, 3)', 'math.comb(k + 1, 3)'),
    ('k * len(gen) - num', 'k * len(gen) + num'),
    ('add(recon, j, v * w)', 'add(recon, j, v + w)'),
    ('rank(rel) == len(rel)', 'rank(rel) == len(rel) - 1'),
    ('v * t[i] ** a * t[j] ** b', 'v * t[i] ** b * t[j] ** b'),
    ('tuple(sorted((a, b)))', 'tuple(sorted((a, a)))'),
    ('v * lam[j % k]', 'v * lam[(j + 1) % k]'),
    ('rank(lower) == m', 'rank(lower) == m - 1'),
    ('k * m - 3 * k', 'k * m - 2 * k'),
    ('k * a + i: t[i] ** b', 'k * a + i: t[i] ** (b + 1)'),
    ('-vals.get(pair, 0)', '-vals.get((0, 0), 0)'),
    ('k * m + s * width', 'k * m + s + width'),
    ('col - rank(rows) + k - s', 'col - rank(rows) + s'),
    ('v - w for w in t if w != v', 'v + w for w in t if w != v'),
    ('Q(v ** a, p)', 'Q(v ** (a + 1), p)'),
    ('2 * k + d + 2 * s', '2 * k + d + s'),
    ('k + i, u[i] * z[i]', 'k + i, u[i] + z[i]'),
    ('Q(1, lam[i] - lam[j])', 'Q(1, lam[i] + lam[j])'),
    ('u[i] * z[j] + u[j] * z[i]', 'u[i] * z[j] - u[j] * z[i]'),
    ('-inv * u[j] * z[j]', 'inv * u[j] * z[j]'),
    ('-u[i] * z[h]', '-u[h] * z[i]'),
    ('2 * a, -z[i]', '2 * a, -z[0]'),
    ('-lam[i] * z[i]', '-lam[0] * z[i]'),
    ('w - v for w in t]', 'w + v for w in t]'),
    ('Q(w - v, p)', 'Q(w + v, p)'),
    ('Q(u[j], lam[j] - lam[i])', 'Q(u[j], lam[i] - lam[j])'),
    ('2 * v, math.prod', '3 * v, math.prod'),
    ('rank([{a: v ** a for a in range(4)}', 'rank([{a: v ** a for a in range(3)}'),
    ('v * v for v in t', 'v * v + v * v for v in t'),
    ('rank(lower_a) == width', 'rank(lower_a) == width + 1'),
]


def mutations(source):
    body, sep, tail = source.partition("MUTATIONS =")
    check(bool(sep))
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp).joinpath("single_line.py")
        for old, new in MUTATIONS:
            check(body.count(old) == 1 and old != new)
            path.write_bytes((body.replace(old, new) + sep + tail).encode("ascii"))
            got = subprocess.run([sys.executable] + flags + [str(path), "--child"], capture_output=True)
            check(got.returncode == REJECT and not got.stderr and not got.stdout)
    return len(MUTATIONS)


def main():
    child = sys.argv[1:] == ["--child"]
    try:
        rows = examples(child)
        if not child:
            path = pathlib.Path(__file__)
            raw = path.read_bytes()
            source = raw.decode("ascii")
            check(b"\r" not in raw and raw.endswith(b"\n"))
            check(max(map(len, source.splitlines())) <= 115)
            check(not any(isinstance(node, (ast.Div, ast.Assert)) for node in ast.walk(ast.parse(source))))
            count = mutations(source)
            check(count >= 30)
            print("n k s quadrics linear_syzygies dim(-1) dim(<=-2)")
            for row in rows:
                print(*row)
            print("physical single-line mutants rejected:", count)
    except ValueError:
        return REJECT
    return 0


if __name__ == "__main__":
    sys.exit(main())
