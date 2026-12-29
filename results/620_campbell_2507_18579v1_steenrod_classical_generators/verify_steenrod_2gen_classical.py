"""Offline exact arithmetic for orthogonal and unitary Steenrod generators."""
import argparse
import itertools
import math
import os
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
prod = itertools.product
perms = itertools.permutations
P3 = tuple(perms(range(3)))
ZERO = (0, 0, 0)
ONE = {ZERO: 1}
F = 3


def check(good, where):
    if not good:
        raise ValueError(where)


def add(a, b):
    if F == 4:
        return a ^ b
    return (a + b) % F


def mul(a, b):
    if F == 4:
        if not a or not b:
            return 0
        return (1, 2, 3)[(a + b - 2) % 3]
    return (a * b) % F


def neg(a):
    return a if F == 4 else (-a) % F


def inv(a):
    return next(b for b in range(1, F) if mul(a, b) == 1)


def put(p, k, v):
    v = add(p.get(k, 0), v)
    if v:
        p[k] = v
    else:
        p.pop(k, None)


def accum(a, c, b):
    for k, v in b.items():
        put(a, k, mul(c, v))


def times(a, b):
    out = {}
    for e, u in a.items():
        for f, v in b.items():
            k = tuple(i + j for i, j in zip(e, f))
            put(out, k, mul(u, v))
    return out


def power(a, b):
    out = ONE
    for _ in range(b):
        out = times(out, a)
    return out


def lin(a):
    return {tuple(int(i == j) for i in range(3)): v for j, v in enumerate(a) if v}


def mons(d):
    for i in range(d + 1):
        for j in range(d - i + 1):
            yield (i, j, d - i - j)


def op(a, h):
    out = {}
    p = 2 if F == 4 else F
    for e, v in a.items():
        for s in mons(h):
            if all(i <= j for i, j in zip(s, e)):
                c = math.prod(math.comb(j, i) for i, j in zip(s, e)) % p
                k = tuple(j + (F - 1) * i for i, j in zip(s, e))
                put(out, k, mul(c, v))
    return out


def pivots(cols):
    table = {}
    relations = []
    for i, v in enumerate(cols):
        a, w = dict(v), {i: 1}
        while a:
            k = min(a)
            if k not in table:
                c = inv(a[k])
                table[k] = ({j: mul(c, u) for j, u in a.items()}, {j: mul(c, u) for j, u in w.items()})
                break
            c = neg(a[k])
            b, z = table[k]
            accum(a, c, b)
            accum(w, c, z)
            check(k not in a, "pivot cancellation")
        else:
            relations.append(w)
    return len(table), relations


def parity(p):
    return sum(p[i] > p[j] for j in range(3) for i in range(j)) % 2


def signed_group(kind):
    out = []
    for p in P3:
        for s in prod((1, -1), repeat=3):
            epsilon = math.prod(s)
            if kind == "SO" and epsilon != (-1) ** parity(p):
                continue
            if kind == "Om" and (epsilon != 1 or parity(p)):
                continue
            out.append((p, s))
    return out


def signed_basis(g, d):
    seen, out = set(), []
    for e in mons(d):
        if e in seen:
            continue
        orb, ok = {}, True
        for p, s in g:
            f = tuple(e[j] for j in p)
            v = math.prod(s[j] ** e[j] for j in range(3)) % 3
            if f in orb and orb[f] != v:
                ok = False
            orb[f] = v
        seen.update(orb)
        if ok:
            out.append(orb)
    return out


def profile(basis, cap):
    dims, seeds = [], []
    for d in range(1, cap + 1):
        products = [times(a, b) for i in range(1, d // 2 + 1) for a in basis[i] for b in basis[d - i]]
        ops = [op(a, h) for h in range(1, d // (F - 1) + 1) for a in basis[d - h * (F - 1)]]
        cols = products + ops
        r = pivots(cols)[0]
        check(pivots(cols + basis[d])[0] == len(basis[d]), "subspace containment")
        dims.append(len(basis[d]))
        seeds.extend([d] * (len(basis[d]) - r))
    return dims, seeds


def orth():
    global F
    F = 3
    axes = [v for v in prod(range(3), repeat=3) if sum(x * x for x in v) % 3 == 1]
    check(len(axes) == 6 and all(sum(bool(x) for x in v) == 1 for v in axes), "axes")
    expected = {"O": (48, [2, 6]), "SO": (24, [2, 6, 9]), "Om": (12, [2, 3, 6])}
    for k, (size, want) in expected.items():
        group = signed_group(k)
        check(len(group) == size, k + " order")
        bs = [signed_basis(group, d) for d in range(13)]
        dims, seeds = profile(bs, 12)
        check(seeds == want, k + " indecomposables " + str(seeds))
        print(k, "F3 order", size, "dimensions 1..12", dims, "seed degrees", seeds)


def dot(a, b):
    c = 0
    for x, y in zip(a, b):
        c = add(c, mul(x, y))
    return c


def herm(a, b):
    return dot(a, tuple(mul(z, z) for z in b))


def mm(a, b):
    return tuple(tuple(dot(row, col) for col in zip(*b)) for row in a)


def det(a):
    v = 0
    for p in P3:
        c = mul(mul(a[0][p[0]], a[1][p[1]]), a[2][p[2]])
        v = add(v, neg(c) if parity(p) else c)
    return v


def ident():
    return tuple(tuple(int(i == j) for j in range(3)) for i in range(3))


def closure(gens):
    i = ident()
    seen, todo = {i}, [i]
    while todo:
        a = todo.pop()
        for g in gens:
            b = mm(a, g)
            if b not in seen:
                seen.add(b)
                todo.append(b)
    return seen


def umat():
    vs = [v for v in prod(range(4), repeat=3) if herm(v, v) == 1]
    rows = [(a, b, c) for a in vs for b in vs if not herm(a, b)
            for c in vs if not herm(a, c) and not herm(b, c)]
    check(len(vs) == 36 and len(rows) == 648, "unit frames")
    four = ((1, 1, 1), (1, 2, 3), (1, 3, 2))
    sw = ((0, 1, 0), (1, 0, 0), (0, 0, 1))
    cycle = ((0, 1, 0), (0, 0, 1), (1, 0, 0))
    su = ((2, 0, 0), (0, 3, 0), (0, 0, 1))
    ext = ((2, 0, 0), (0, 1, 0), (0, 0, 1))
    other = mm(ext, mm(four, mm(ext, ext)))
    sgens = [sw, cycle, su, four, other]
    special = {a for a in rows if det(a) == 1}
    check(len(special) == 216 and closure(sgens) == special, "SU basis of group")
    check(closure(sgens + [ext]) == set(rows), "U basis of group")
    return (four, other), vs, sgens, ext


@lru_cache(None)
def image_monomial(matrix, e):
    if sum(e) == 0:
        return ONE
    j = next(i for i, a in enumerate(e) if a)
    ee = tuple(x - int(i == j) for i, x in enumerate(e))
    return times(lin(matrix[j]), image_monomial(matrix, ee))


def move(a, m):
    out = {}
    for e, u in a.items():
        accum(out, u, image_monomial(m, e))
    return out


def ubasis(four, d, special):
    cand, cols = [], []
    for e in mons(d):
        if list(e) != sorted(e):
            continue
        if e[0] % 3 != e[1] % 3 or e[1] % 3 != e[2] % 3:
            continue
        if not special and e[0] % 3:
            continue
        a = {f: 1 for f in perms(e)}
        col = {}
        for index, g in enumerate(four):
            w = move(a, g)
            accum(w, 1, a)
            col.update({(index, k): c for k, c in w.items()})
        cand.append(a)
        cols.append(col)
    out = []
    for r in pivots(cols)[1]:
        a = {}
        for i, u in r.items():
            accum(a, u, cand[i])
        out.append(a)
    return out


def unit():
    global F
    F = 4
    four, vs, sg, ext = umat()
    lines = [v for v in vs if next(x for x in v if x) == 1]
    check(len(lines) == 12, "anisotropic lines")
    delta = ONE
    for v in lines:
        delta = times(delta, lin(tuple(mul(x, x) for x in v)))
    check(all(move(delta, g) == delta for g in sg), "determinant restriction")
    w = {}
    accum(w, 2, delta)
    check(move(delta, ext) == w, "relative character")
    h = {tuple(3 * int(i == j) for j in range(3)): 1 for i in range(3)}
    j = {tuple(9 * int(i == k) for k in range(3)): 1 for i in range(3)}
    check(op(h, 2) == j, "Hermitian Cartan")
    orbit = [ONE] + [{} for _ in range(24)]
    for v in vs:
        a = lin(tuple(mul(x, x) for x in v))
        for i in range(24, 0, -1):
            accum(orbit[i], 1, times(orbit[i - 1], a))
    high = orbit[24]
    check(all(move(high, g) == high for g in sg + [ext]), "orbit coefficient invariant")
    null_value = 0
    for (i, j, k), v in high.items():
        if not k:
            null_value = add(null_value, v)
    check(null_value == 1, "null line value")
    for special, name, want in ((False, "U", [3, 24]), (True, "SU", [3, 12, 24])):
        bs = [ubasis(four, d, special) for d in range(25)]
        dims, seeds = profile(bs, 24)
        check(seeds == want, name + " indecomposables " + str(seeds))
        print(name, "F4 dimensions 1..24", dims, "seed degrees", seeds)


def counts(q):
    global F
    F = q
    v0 = range(q)
    if q != 4:
        f = lambda t: t % q
        nonsq = next(i for i in range(1, q) if i not in {f(j * j) for j in v0}) if q != 2 else 1
        if q == 2:
            form = lambda a, b, c, d: f(a * b + c * c + c * d + d * d)
        else:
            form = lambda a, b, c, d: f(a * b + c * c - nonsq * d * d)
    else:
        form = lambda a, b, c, d: add(mul(a, b), add(mul(c, c), add(mul(c, d), mul(2, mul(d, d)))))
    quad = list(prod(v0, repeat=4))
    iso = [v for v in quad if any(v) and form(*v) == 0]
    norm = [v for v in quad if form(*v) == 1]
    check(len(iso) == (q - 1) * (q * q + 1), "elliptic quadric")
    ns = [sum(v[1] == a for v in norm) for a in v0]
    check(ns[1:] == [q * q] * (q - 1), "orbit fibers")
    degree = q * q * (q - 1)
    grouporder = 2 * q * q * (q * q + 1) * (q * q - 1)
    check(2 * (q + 1) * (q * q + 1) * degree == grouporder, "degree product")
    print("O4- field", q, "norm-one fiber sizes", ns, "degrees", [2, q + 1, q * q + 1, degree])


def field_checks():
    global F
    for F in (3, 4):
        for a, b, c in prod(range(F), repeat=3):
            check(add(a, 0) == a and add(a, neg(a)) == 0 and add(a, b) == add(b, a), "additive law")
            check(mul(a, 1) == a and mul(a, 0) == 0 and mul(a, b) == mul(b, a), "multiplicative law")
            check(mul(a, add(b, c)) == add(mul(a, b), mul(a, c)), "distributive law")
            if a:
                check(mul(inv(a), a) == 1, "inverse law")
        check(mm(ident(), ident()) == ident(), "matrix units")


def binquad(v, minus):
    x, y, z, w = [(v >> i) & 1 for i in range(4)]
    return (x * y + z * w + int(minus) * (z + w)) % 2


def bapply(m, v):
    s = 0
    for i in range(4):
        if (v >> i) & 1:
            s ^= m[i]
    return s


def bgroup(minus):
    bs = (1, 2, 4, 8)
    choices = [[x for x in range(1, 16) if binquad(x, minus) == binquad(v, minus)] for v in bs]
    group = {m for m in prod(*choices)
             if all(binquad(bapply(m, v), minus) == binquad(v, minus) for v in range(16))}
    check(len(group) == (120 if minus else 72), "binary full group")
    gens, seen = [], {bs}
    for m in sorted(group):
        if m in seen:
            continue
        gens.append(m)
        todo, seen = [bs], {bs}
        while todo:
            x = todo.pop()
            for y in gens:
                z = tuple(bapply(x, v) for v in y)
                if z not in seen:
                    seen.add(z)
                    todo.append(z)
    check(seen == group, "binary generating set")
    return gens


def bmons(n, d):
    if n == 1:
        yield (d,)
        return
    for i in range(d + 1):
        for j in bmons(n - 1, d - i):
            yield (i,) + j


def bmul(a, b):
    c = set()
    for x in a:
        for y in b:
            c.symmetric_difference_update([tuple(i + j for i, j in zip(x, y))])
    return c


@lru_cache(None)
def bmove(m, e):
    if not sum(e):
        return {(0, 0, 0, 0)}
    i = next(i for i in range(4) if e[i])
    rows = {tuple(int(k == j) for k in range(4)) for j in range(4) if (m[j] >> i) & 1}
    return bmul(rows, bmove(m, tuple(a - int(k == i) for k, a in enumerate(e))))


def bste(a, h):
    out = set()
    for e in a:
        for s in bmons(4, h):
            if all((v & t) == t for v, t in zip(e, s)):
                out.symmetric_difference_update([tuple(v + t for v, t in zip(e, s))])
    return out


def binary():
    global F
    F = 2
    for minus in (False, True):
        gens = bgroup(minus)
        bases, seeds, dims = [[{(0, 0, 0, 0)}]], [], []
        for d in range(1, 7):
            words = list(bmons(4, d))
            cols = [{(i, u): 1 for i, m in enumerate(gens) for u in bmove(m, e) ^ {e}} for e in words]
            bs = [{words[i] for i in rel} for rel in pivots(cols)[1]]
            bases.append(bs)
            dims.append(len(bs))
            sub = [bmul(a, b) for j in range(1, d // 2 + 1) for a in bases[j] for b in bases[d - j]]
            sub += [bste(a, h) for h in range(1, d + 1) for a in bases[d - h]]
            r = pivots([dict.fromkeys(v, 1) for v in sub])[0]
            check(pivots([dict.fromkeys(v, 1) for v in bs + sub])[0] == len(bs), "binary containment")
            seeds.extend([d] * (len(bs) - r))
        check(seeds == [2, 4], "binary Steenrod rank")
        print("O4", "minus" if minus else "plus", "F2 dimensions 1..6", dims, "seed degrees", seeds)


def main():
    field_checks()
    orth()
    unit()
    binary()
    for q in (2, 3, 4, 5, 7):
        counts(q)
    print("PASS")


MUTATIONS = (
    ("return a ^ b", "return a | b"),
    ("(a + b) % F", "(a - b) % F"),
    ("(a + b - 2) % 3", "(a + b - 1) % 3"),
    ("(a * b) % F", "(a + b) % F"),
    ("else (-a) % F", "else a % F"),
    ("mul(a, b) == 1", "mul(a, b) == 0"),
    ("add(p.get(k, 0), v)", "add(p.get(k, 1), v)"),
    ("mul(c, v))", "add(c, v))"),
    ("i + j for i, j in zip(e, f)", "max(i, j) for i, j in zip(e, f)"),
    ("put(out, k, mul(u, v))", "put(out, k, add(u, v))"),
    ("for j in range(d - i + 1)", "for j in range(d - i)"),
    ("p = 2 if F == 4 else F", "p = F"),
    ("math.comb(j, i)", "math.comb(j, i) + 1"),
    ("j + (F - 1) * i", "j + F * i"),
    ("c = inv(a[k])", "c = 1"),
    ("return len(table), relations", "return len(table) + 1, relations"),
    ("sum(p[i] > p[j]", "sum(p[i] < p[j]"),
    ("epsilon = math.prod(s)", "epsilon = 1"),
    ("epsilon != 1 or parity(p)", "epsilon != 1 and parity(p)"),
    ("tuple(e[j] for j in p)", "tuple(e[j] for j in range(3))"),
    ("s[j] ** e[j]", "s[j] ** (2 * e[j])"),
    ("if ok:", "if not ok:"),
    ("d // 2 + 1", "d // 2"),
    ("cols = products + ops", "cols = products"),
    ("== 1]", "== 2]"),
    ("c = add(c, mul(x, y))", "c = add(c, add(x, y))"),
    ("tuple(mul(z, z) for z in b)", "tuple(z for z in b)"),
    ("if not herm(a, c) and not herm(b, c)", "if not herm(a, c) or not herm(b, c)"),
    ("special = {a for a in rows if det(a) == 1}", "special = {a for a in rows if det(a) == 2}"),
    ("ee = tuple(x - int(i == j) for i, x in enumerate(e))", "ee = ZERO"),
    ("if not special and e[0] % 3:", "if e[0] % 3:"),
    ("accum(w, 1, a)", "accum(w, 2, a)"),
    ("for v in lines:", "for v in lines[1:]:"),
    ("range(24, 0, -1)", "range(23, 0, -1)"),
    ("c * c - nonsq * d * d", "c * c - d * d"),
    ("c * c + c * d + d * d", "c * c + d * d"),
    ("mul(2, mul(d, d))", "mul(1, mul(d, d))"),
    ("degree = q * q * (q - 1)", "degree = q * q * (q + 1)"),
    ("int(minus) * (z + w)", "0 * (z + w)"),
    ("c.symmetric_difference_update([tuple(i + j", "c.update([tuple(i + j"),
    ("if all((v & t) == t", "if all(v == t"),
    ("for u in bmove(m, e) ^ {e}", "for u in bmove(m, e) | {e}"),
    ("sub += [bste(a, h)", "sub += [{} for _ in ()] + [bste({}, h)"),
)


def mutate():
    source = Path(__file__).read_bytes().decode("ascii")
    head, tail = source.split("\nMUTATIONS = ", 1)
    modes = [[], ["-O"]]
    with tempfile.TemporaryDirectory() as work:
        for n, (before, after) in enumerate(MUTATIONS):
            lines = head.splitlines(True)
            hits = [i for i, line in enumerate(lines) if before in line]
            check(bool(hits), "target " + str(n))
            i = hits[0]
            lines[i] = lines[i].replace(before, after, 1)
            path = os.path.join(work, "mutant_%02d.py" % n)
            Path(path).write_bytes(("".join(lines) + "\nMUTATIONS = " + tail).encode("ascii"))
            for mode in modes:
                r = subprocess.run([sys.executable, "-B", "-S"] + mode + [path], capture_output=True, timeout=60)
                check(r.returncode != 0, "survivor " + str(n))
                check(b"SyntaxError" not in r.stderr, "invalid syntax " + str(n))
    print("physical mathematical mutants killed in ordinary and optimized modes:", len(MUTATIONS))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    if args.mutate:
        mutate()
    else:
        main()
