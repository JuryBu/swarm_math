"""Blind arithmetic audit. Run with Python 3.9 or later; no external inputs."""
import ast
from functools import lru_cache
from itertools import combinations, permutations, product
from pathlib import Path
import random
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
cache = lru_cache(maxsize=65536)
E = (0, 1, 0)
MATH = 47


class Refusal(Exception):
    pass


def check(condition, law, witness=None):
    if not condition:
        raise Refusal((law, witness))


def period(x, j):
    return x[j % 2] + 2 * (j // 2)  # @01


def tran(x):
    return x[1] == x[0] + 1  # @02


def valid(x):
    a, b, s = x
    if b == a + 1:
        return s in (-1, 1) or (a == 0 and s == 0)  # @31
    return b in (a, a + 2) and s == 0  # @30


def T(n, sign):
    return (n, n + 1, sign)  # @29


def points(n):
    result = [E]
    for i in range(-n, n + 1):
        result += [T(i, -1), T(i, 1), (i, i, 0), (i - 1, i + 1, 0)]
    return result


@cache
def le(x, y):
    if x[:2] == y[:2]:
        return x[2] <= y[2]  # @03
    return x[0] <= y[0] and x[1] <= y[1]  # @04


@cache
def meet(x, y):
    if le(x, y):
        return x  # @05
    if le(y, x):
        return y  # @33
    return (min(x[0], y[0]), min(x[1], y[1]), 1)  # @06


@cache
def join(x, y):
    if le(y, x):
        return x  # @07
    if le(x, y):
        return y  # @34
    return (max(x[0], y[0]), max(x[1], y[1]), -1)  # @08


def star(s, t):
    if not s:
        return t  # @09
    if not t:
        return s  # @10
    return min(s, t)  # @11


@cache
def mul(x, y):
    a = period(x, y[0])  # @12
    b = period(x, y[1])  # @13
    s = star(x[2], y[2]) if tran(x) and tran(y) else 0  # @14
    return a, b, s  # @32


def upper(x, j):
    return max(k + 2 * ((j - x[k]) // 2) for k in (0, 1))  # @15


def lower(x, j):
    return min(k - 2 * ((x[k] - j) // 2) for k in (0, 1))  # @16


@cache
def r(x):
    return upper(x, 0), upper(x, 1), -x[2]  # @17


@cache
def l(x):
    return lower(x, 0), lower(x, 1), -x[2]  # @18


@cache
def d(x):
    return -x[0], 2 - x[1], -x[2]  # @19


@cache
def ld(x, z):
    return r(mul(l(z), x))  # @20


@cache
def rd(z, y):
    return l(mul(y, r(z)))  # @21


def dual(x, y):
    return r(mul(l(y), l(x)))  # @22


def forward(x, y):
    return r(mul(l(x), l(y)))  # @23


def sug(x, y):
    if abs(x) == abs(y):
        return min(x, y)  # @24
    return x if abs(x) > abs(y) else y  # @25


def arrow(x, y):
    return max(-x, y) if x <= y else min(-x, y)  # @26


def unary(x):
    check(valid(x) and le(x, x), "valid/reflexive", x)
    check(le(x, E) or le(E, x), "conic", x)
    check(mul(E, x) == mul(x, E) == x, "unit", x)
    check(all(valid(f(x)) and (f(x) == E) == (x == E) for f in (l, r, d)), "unary/irr", x)
    check(r(l(x)) == l(r(x)) == d(d(x)) == x, "In/self", x)
    check(d(r(x)) == l(d(x)), "Di", x)
    check(ld(x, E) == r(x) and rd(E, x) == l(x), "odd", x)
    for j in (-3, -2, 0, 1, 4):
        v = period(r(x), j)
        w = period(l(x), j)
        check(period(x, v) <= j < period(x, v + 1), "right adjoint boundary", (x, j))
        check(period(x, w - 1) < j <= period(x, w), "left adjoint boundary", (x, j))
        check(period(d(x), j) == -period(x, -j), "reflection", (x, j))


def pair(x, y):
    p, h, j = mul(x, y), meet(x, y), join(x, y)
    cuts = (le(p, E), le(y, r(x)), le(x, l(y)))
    check(cuts[0] == cuts[1] == cuts[2], "cut", (x, y))
    check(all(valid(n) for n in (p, h, j, ld(x, y), rd(x, y))), "closure", (x, y))
    check(tran(p) == (tran(x) and tran(y)), "ideal", (x, y))
    check(not (le(x, y) and le(y, x)) or x == y, "antisymmetry", (x, y))
    check(le(h, x) and le(h, y) and le(x, j) and le(y, j), "bounds", (x, y))
    check(all(le(x, y) == le(f(y), f(x)) for f in (l, r, d)), "anti", (x, y))
    check(d(h) == join(d(x), d(y)) and d(j) == meet(d(x), d(y)), "Dm", (x, y))
    check(dual(d(x), d(y)) == d(p), "reversed Dp", (x, y))
    check(dual(x, y) == l(mul(r(y), r(x))), "second dual term", (x, y))
    if not le(x, y) and not le(y, x):
        check(r(r(x)) == y and r(r(y)) == x, "incomparability", (x, y))
    if x != E and y != E:
        check(E not in (p, j, h, ld(x, y), rd(x, y)), "binary total irreducibility", (x, y))


def triple(x, y, z):
    p, h, j = mul(x, y), meet(x, y), join(x, y)
    check(mul(p, z) == mul(x, mul(y, z)), "associativity", (x, y, z))
    check(le(p, z) == le(y, ld(x, z)) == le(x, rd(z, y)), "double residuation", (x, y, z))
    check(le(z, h) == (le(z, x) and le(z, y)), "greatest lower bound", (x, y, z))
    check(le(j, z) == (le(x, z) and le(y, z)), "least upper bound", (x, y, z))
    check(meet(j, z) == join(meet(x, z), meet(y, z)), "meet distributes", (x, y, z))
    check(join(h, z) == meet(join(x, z), join(y, z)), "join distributes", (x, y, z))
    if le(x, y):
        check(le(mul(x, z), mul(y, z)) and le(mul(z, x), mul(z, y)), "bimono", (x, y, z))
        if le(y, z):
            check(le(x, z), "transitive", (x, y, z))


def check_maps(n):
    A = points(n)
    for x in A:
        unary(x)
    for x, y in product(A, repeat=2):
        pair(x, y)
    for x, y, z in product(A, repeat=3):
        triple(x, y, z)
    p, q = (1, 1, 0), (0, 2, 0)
    check(not le(p, q) and not le(q, p), "witness pair")
    check(meet(p, q) == T(0, 1) and join(p, q) == T(1, -1), "split diamond")
    for x in A:
        check(sum(not le(x, y) and not le(y, x) for y in A) <= 1, "width")
    z = T(1, 1)
    check(d(mul(z, p)) != forward(d(z), d(p)), "reject forward Dp", (z, p))
    check(r(p) != l(p), "noncyclic")
    return len(A) ** 3


def chain_suite(n):
    a = list(range(-n, n + 1))
    for x, y in product(a, repeat=2):
        cut = [z for z in a if sug(x, z) <= y]
        check(cut and max(cut) == arrow(x, y), "linear residual", (x, y))
        check(-sug(x, y) == -sug(y, x), "chain standard and forward agree", (x, y))
        check(sug(x, 0) == x and arrow(x, 0) == -x, "chain odd", x)
    for x, y, z in product(a, repeat=3):
        check(sug(sug(x, y), z) == sug(x, sug(y, z)), "finite assoc", (x, y, z))
        check((sug(x, y) <= z) == (y <= arrow(x, z)) == (x <= arrow(y, z)), "finite adj", (x, y, z))
    while len(a) > 1:
        lo, hi = a[0], a[-1]
        for x in a:
            check(sug(lo, x) == sug(x, lo) == lo, "peel zero", x)
            if x != lo:
                check(sug(hi, x) == sug(x, hi) == hi, "peel top", x)
        b = a[1:-1]
        for x, y in product(b, repeat=2):
            check(all(v in b for v in (sug(x, y), arrow(x, y), -x, min(x, y), max(x, y))), "interior")
        a = b
    check(a == [0], "last singleton")


def diamond(x, y):
    table = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 0, 2), (0, 3, 2, 3))  # @27
    return table[x][y]


def dn(x):
    return (3, 1, 2, 0)[x]  # @28


def test_four():
    a = range(4)
    order = lambda x, y: (x & y) == x
    check(not order(1, 2) and not order(2, 1), "four nonconic")
    for x in a:
        check(dn(dn(x)) == x and diamond(1, x) == diamond(x, 1) == x, "four unary/monoid", x)
    for x, y in product(a, repeat=2):
        check(dn(x & y) == (dn(x) | dn(y)), "four Dm")
        check(dn(diamond(x, y)) == dn(diamond(dn(dn(y)), dn(dn(x)))), "four Dp")
        v = dn(diamond(dn(y), x))
        w = dn(diamond(y, dn(x)))
        if x != 1 and y != 1:
            check(1 not in (diamond(x, y), v, w, x & y, x | y, dn(x)), "four irr")
        for z in a:
            check(diamond(diamond(x, y), z) == diamond(x, diamond(y, z)), "four assoc")
            check(order(z, v) == order(diamond(x, z), y), "four left residual")
            check(order(z, w) == order(diamond(z, y), x), "four right residual")
            check((x & (y | z)) == ((x & y) | (x & z)), "four distributive")


def largest(group, order):
    return next((x for x in group if all(order[y][x] for y in group)), None)


def small_posets(n):
    # Every finite poset has a linear extension; keep ALL relations within that extension.
    a = range(n)
    edges = list(combinations(a, 2))
    for bits in range(1 << len(edges)):
        o = [[x == y for y in a] for x in a]
        for i, (x, y) in enumerate(edges):
            o[x][y] = bool(bits & (1 << i))
        if any(o[x][y] and o[y][z] and not o[x][z] for x in a for y in a for z in a):
            continue
        lower_table = [[largest([z for z in a if o[z][x] and o[z][y]], o) for y in a] for x in a]
        dual_o = list(zip(*o))
        upper_table = [[largest([z for z in a if o[x][z] and o[y][z]], dual_o) for y in a] for x in a]
        if any(None in row for row in lower_table + upper_table):
            continue
        yield o, upper_table


def decoded(o, op, e, perm):
    # Compare recovered residuals from the WHOLE order to the theorem, not to its own term definitions.
    n = len(o)
    a = range(n)
    for x, y in product(a, repeat=2):
        v = largest([z for z in a if o[op[x][z]][y]], o)
        w = largest([z for z in a if o[op[z][x]][y]], o)
        check(v is not None and w is not None, "finite residual existence")
        check(v == w == e + arrow(x - e, y - e), "recovered residual", (x, y))
        check(op[x][y] == e + sug(x - e, y - e), "classified table", (x, y))
        check(perm[x] == n - 1 - x, "classified negation", x)
    for i in range(e):
        b, t = i, n - 1 - i
        interior = range(b + 1, t)
        for x in range(b, t + 1):
            check(op[b][x] == op[x][b] == b, "actual zero", (b, x))
            if x != b:
                check(op[t][x] == op[x][t] == t, "actual top", (t, x))
        for x, y in product(interior, repeat=2):
            check(op[x][y] in interior and perm[x] in interior, "actual subtable")
    check(n == 2 * e + 1, "odd order")


def all_tables(n):
    # Unit and zero rows, join preservation, and the residual cut are necessary, NOT peeling hypotheses.
    a = range(n)
    seen = 0
    order_count = 0
    candidate_count = 0
    for o, joins in small_posets(n):
        order_count += 1
        for e in a:
            if not all(o[x][e] or o[e][x] for x in a):
                continue
            for perm in permutations(a):
                if perm[e] != e or any(o[x][y] != o[perm[y]][perm[x]] for x, y in product(a, repeat=2)):
                    continue
                choices = []
                for x in a:
                    if x == e:
                        choices.append([tuple(a)])
                        continue
                    if x == 0:
                        choices.append([(0,) * n])
                        continue
                    admissible = []
                    for row in product(a, repeat=n):
                        if row[0] or row[e] != x:
                            continue
                        if any(o[row[y]][e] != o[y][perm[x]] for y in a):
                            continue
                        if any(row[joins[y][z]] != joins[row[y]][row[z]] for y, z in product(a, repeat=2)):
                            continue
                        admissible.append(row)
                    choices.append(admissible)
                for op in product(*choices):
                    candidate_count += 1
                    if any(op[joins[x][y]][z] != joins[op[x][z]][op[y][z]] for x, y, z in product(a, repeat=3)):
                        continue
                    if any(op[op[x][y]][z] != op[x][op[y][z]] for x, y, z in product(a, repeat=3)):
                        continue
                    # No top/commutativity/idempotency filter. Test the left and right negation cuts.
                    inv = tuple(perm.index(x) for x in a)
                    if any(o[op[x][y]][e] != o[y][perm[x]] or o[op[x][y]][e] != o[x][inv[y]]
                           for x, y in product(a, repeat=2)):
                        continue
                    seen += 1
                    check(all(o[x][y] == (x <= y) for x, y in product(a, repeat=2)), "discovered chain")
                    decoded(o, op, e, perm)
                    for ds in permutations(a):
                        if not all(ds[ds[x]] == x and ds[perm[x]] == inv[ds[x]] for x in a):
                            continue
                        if not all(o[x][y] == o[ds[y]][ds[x]] for x, y in product(a, repeat=2)):
                            continue
                        f = tuple(inv[ds[x]] for x in a)
                        fw = all(ds[op[x][y]] == perm[op[f[x]][f[y]]] for x, y in product(a, repeat=2))
                        hom = all(f[op[x][y]] == op[f[x]][f[y]] for x, y in product(a, repeat=2))
                        check(fw == hom, "forward iff hom")
                        if fw:
                            check(f[e] == e and all(f[perm[x]] == perm[f[x]] for x in a), "F preserves cut")
                            check(perm == inv, "forward cyclic")
    check(seen == n % 2, "number of complete tables", (n, seen))
    return order_count, candidate_count, seen


def ambient():
    g = random.Random(8101417)
    def draw():
        n = g.randint(-(10 ** 20), 10 ** 20)
        return g.choice((T(n, -1), T(n, 1), (n, n, 0), (n - 1, n + 1, 0), E))
    for i in range(2500):
        x, y = draw(), draw()
        if i % 3 == 0 and tran(x):
            y = T(-x[0], g.choice((-1, 1)))
        z = g.choice((draw(), mul(x, y), meet(x, y), join(x, y)))
        unary(x)
        pair(x, y)
        triple(x, y, z)


def integrity(path):
    raw = path.read_bytes()
    lines = raw.splitlines()
    if not raw.isascii() or b"\r" in raw or not raw.endswith(b"\n") or raw.startswith(b"#!"):
        raise RuntimeError("source bytes")
    if max(map(len, lines)) > 115:
        raise RuntimeError("source width " + str(max(map(len, lines))))
    tree = ast.parse(raw)
    for item in ast.walk(tree):
        bad_num = isinstance(item, ast.Constant) and isinstance(item.value, float)
        if isinstance(item, (ast.Div, ast.Assert)) or bad_num:
            raise RuntimeError("source syntax")


# Each alternative replaces actual arithmetic or an order/model definition, never a check or return code.
# Replacements at an identical site carry different mathematical semantics.
CHANGES = [
    (1, "return x[j % 2] + j"),
    (2, "return x[1] == x[0]"),
    (3, "return x[2] >= y[2]"),
    (4, "return x[0] <= y[0] or x[1] <= y[1]"),
    (5, "return y"),
    (6, "return (min(x[0], y[0]), min(x[1], y[1]), -1)"),
    (7, "return y"),
    (8, "return (max(x[0], y[0]), max(x[1], y[1]), 1)"),
    (9, "return s"),
    (10, "return t"),
    (11, "return max(s, t)"),
    (12, "a = period(y, x[0])"),
    (13, "b = period(y, x[1])"),
    (14, "s = star(x[2], y[2])"),
    (15, "return min(k + 2 * ((j - x[k]) // 2) for k in (0, 1))"),
    (16, "return max(k - 2 * ((x[k] - j) // 2) for k in (0, 1))"),
    (17, "return upper(x, 0), upper(x, 1), x[2]"),
    (18, "return upper(x, 0), upper(x, 1), -x[2]"),
    (19, "return -x[0], 2 - x[1], x[2]"),
    (20, "return r(mul(x, l(z)))"),
    (21, "return l(mul(r(z), y))"),
    (22, "return r(mul(l(x), l(y)))"),
    (23, "return r(mul(l(y), l(x)))"),
    (24, "return max(x, y)"),
    (25, "return x if abs(x) < abs(y) else y"),
    (26, "return max(-x, y) if x < y else min(-x, y)"),
    (27, "table = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 2, 2), (0, 3, 2, 3))"),
    (28, "return (3, 2, 1, 0)[x]"),
    (29, "return (n, n + 1, -sign)"),
    (30, "return b == a and s == 0"),
    (31, "return s in (-1, 1)"),
    (32, "return a, b, -s"),
    (33, "return x"),
    (34, "return x"),
    (15, "return max(k + 2 * ((j - 1 - x[k]) // 2) for k in (0, 1))"),
    (16, "return min(k - 2 * ((x[k] - 1 - j) // 2) for k in (0, 1))"),
    (20, "return l(mul(l(z), x))"),
    (21, "return r(mul(y, r(z)))"),
]


def mutations(path):
    lines = path.read_text(encoding="ascii").splitlines()
    with tempfile.TemporaryDirectory(prefix="blind-cuts-") as tmp:
        for i, (site, repl) in enumerate(CHANGES):
            suffix = "# @%02d" % site
            matches = [j for j, x in enumerate(lines) if x.endswith(suffix)]
            if len(matches) != 1:
                raise RuntimeError("missing physical target " + suffix)
            target = matches[0]
            old = lines[target]
            new = old[:len(old) - len(old.lstrip())] + repl
            child = list(lines)
            child[target] = new
            if sum(a != b for a, b in zip(child, lines)) != 1:
                raise RuntimeError("not one physical line")
            name = Path(tmp).joinpath("m%02d.py" % i)
            name.write_bytes(("\n".join(child) + "\n").encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run([sys.executable] + flags + [str(name), "probe"], capture_output=True, timeout=45)
            if p.returncode != MATH or p.stderr or not p.stdout.startswith(b"MATHEMATICAL REJECTION: "):
                raise RuntimeError("survivor/error %d @%s %r" % (i + 1, site, (p.returncode, p.stderr, p.stdout)))
    return len(CHANGES)


def main():
    path = Path(__file__)
    probe = sys.argv[1:] == ["probe"]
    if not probe:
        integrity(path)
    test_four()
    chain_suite(3)
    check_maps(1)
    if probe:
        return
    counts = [all_tables(n) for n in range(1, 6)]
    chain_suite(12)
    triples = check_maps(6)
    ambient()
    print("split cube triples:", triples, "large signed triples: 2500")
    print("naturally labelled lattices, candidate tables, models by size 1..5:", counts)
    print("finite odd chain suite through S25; four-element nonconic example: full tables")
    print("opposite Dp rejected on T(1,+),P(1); forward finite implications passed")
    print("physical mathematical refusals:", mutations(path))


if __name__ == "__main__":
    try:
        main()
    except Refusal as err:
        print("MATHEMATICAL REJECTION:", err)
        sys.exit(MATH)
