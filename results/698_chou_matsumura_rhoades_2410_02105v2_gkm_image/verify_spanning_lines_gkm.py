"""Exact checks of root-wall interpolation. Python 3.9+, no external packages."""
import itertools as it
import math
import os
import subprocess
import sys
import tempfile
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Rejected(label)


def sparse(v):
    return {i: x for i, x in v.items() if x}


def primitive(v):
    v = sparse(v)
    if not v:
        return v
    g = math.gcd(*v.values())
    if v[max(v)] < 0:
        g = -g
    return {i: x // g for i, x in v.items()} if g != 1 else v


def clear(v, p, basis):
    row = basis[p]
    c, d = v[p], row[p]
    if d != 1:
        g = math.gcd(c, d)
        c, d = c // g, d // g
    if d != 1:
        v = {i: x * d for i, x in v.items()}
    for i, x in row.items():
        u = v.get(i, 0) - c * x
        if u:
            v[i] = u
        else:
            v.pop(i, None)
    return v


def insert(v, basis):
    v = sparse(v)
    while v:
        p = max(v)
        if p not in basis:
            basis[p] = primitive(v)
            return True
        v = clear(v, p, basis)
    return False


@lru_cache(None)
def expvec(k, deg):
    if k == 0:
        return ((),) if deg == 0 else ()
    return tuple((i,) + q for i in range(deg + 1) for q in expvec(k - 1, deg - i))


def words(n, k, d):
    return [w for w in it.product(range(k), repeat=n) if len(set(w)) == d]


def stairs(n, d):
    answer = set()
    for positions in it.combinations(range(n), d):
        s = [d - 1] * n
        for j, i in enumerate(positions):
            s[i] = j
        answer.update(it.product(*(range(v + 1) for v in s)))
    return sorted(answer)


def columns(n, k, d):
    for e in stairs(n, d):
        for r in range(k - d + 1):
            for heights in it.combinations_with_replacement(range(1, d + 1), r):
                yield e, heights


def eval_int(w, e, heights, nodes):
    v = math.prod(nodes[j] ** a for j, a in zip(w, e))
    for h in heights:
        v *= sum(math.prod(nodes[i] for i in s) for s in it.combinations(sorted(set(w)), h))
    return v


def blocks(ws, a, b):
    out = defaultdict(list)
    for i, w in enumerate(ws):
        key = tuple(-1 if c in (a, b) else c for c in w)
        letters = [c for c in w if c in (a, b)]
        mask = sum(1 << p for p, c in enumerate(letters) if c == a)
        out[key].append((i, mask))
    return tuple((key.count(-1), rows) for key, rows in out.items() if len(rows) > 1)


def relations(s, rows, j):
    # Dependencies among rows of the point-by-Boolean-monomial matrix.
    mons = [u for u in range(1 << s) if bin(u).count("1") <= j]
    k = len(rows)
    basis = {}
    answer = []
    for i, (_, mask) in enumerate(rows):
        v = {k + r: 1 for r, u in enumerate(mons) if (mask & u) == u}
        v[i] = 1
        while v and max(v) >= k and max(v) in basis:
            v = clear(v, max(v), basis)
        need(bool(v), "lost relation witness")
        p = max(v)
        if p >= k:
            basis[p] = primitive(v)
        else:
            answer.append(primitive(v))
    return answer


@lru_cache(None)
def jet_table(dim, m, a, b, j):
    # z_last=0; put z_a=z_b+h and extract the coefficient of h^j.
    out = defaultdict(list)
    for u, alpha in enumerate(expvec(dim, m)):
        i = alpha[a]
        if i < j or (b == dim and i != j):
            continue
        beta = list(alpha)
        if b < dim:
            beta[b] += i - j
        del beta[a]
        out[tuple(beta)].append((u, math.comb(i, j)))
    return tuple(out.values())


def wall_rows(ws, k, m):
    dim = k - 1
    width = len(expvec(dim, m))
    for j in range(m + 1):
        for a, b in it.combinations(range(k), 2):
            for s, pts in blocks(ws, a, b):
                if not s or (len(pts) == 2 and j > 0) or j >= s:
                    continue
                for rel in relations(s, pts, j):
                    terms = [(pts[i][0] * width, c) for i, c in rel.items()]
                    for jet in jet_table(dim, m, a, b, j):
                        yield j, {base + u: c * z for base, c in terms for u, z in jet}


def polynomial(w, e, heights, dim):
    alpha = [0] * (dim + 1)
    for i, c in enumerate(w):
        alpha[c] += e[i]
    if alpha[dim]:
        return {}
    v = {tuple(alpha[:dim]): 1}
    for h in heights:
        out = defaultdict(int)
        for s in it.combinations(sorted(set(w) - {dim}), h):
            for beta, val in v.items():
                x = list(beta)
                for b in s:
                    x[b] += 1
                out[tuple(x)] += val
        v = dict(out)
    return v


def calculate(n, k, d, top):
    ws = words(n, k, d)
    cols = list(columns(n, k, d))
    need(len(ws) == len(cols), "basis count")
    nodes = tuple(range(1, k)) + (0,)
    spec = {}
    for w in ws:
        insert(dict(enumerate(eval_int(w, e, h, nodes) for e, h in cols)), spec)
    need(len(spec) == len(ws), "integer specialization rank")
    full, single = [], []
    for m in range(top + 1):
        alphas = expvec(k - 1, m)
        idx = {v: u for u, v in enumerate(alphas)}
        width = len(alphas)
        ambient = width * len(ws)
        space = {}
        base = []
        count = 0
        for e, h in cols:
            deg = sum(e) + sum(h)
            if deg <= m:
                count += len(expvec(k - 1, m - deg))
            if deg == m:
                v = {}
                for i, w in enumerate(ws):
                    for mon, c in polynomial(w, e, h, k - 1).items():
                        v[i * width + idx[mon]] = c
                base.append(v)
        first = 0
        for j, row in wall_rows(ws, k, m):
            for vec in base:
                need(not sum(v * vec.get(i, 0) for i, v in row.items()), "image violates wall")
            new = insert(row, space)
            if new and j == 0:
                first += 1
        nullity = ambient - len(space)
        need(nullity == count, "exact rank sandwich")
        single.append(ambient - first + (single[-1] if single else 0))
        full.append(count + (full[-1] if full else 0))
    return tuple(full), tuple(single)


def local_checks():
    need(expvec(3, 2) == ((0, 0, 2), (0, 1, 1), (0, 2, 0), (1, 0, 1), (1, 1, 0), (2, 0, 0)), "exponents")
    need(primitive({0: 12, 1: -8, 2: 0}) == {0: -3, 1: 2}, "primitive orientation")
    need(clear({0: -1, 1: 3}, 1, {1: {0: 1, 1: 2}}) == {0: -5}, "nonunit pivot")
    need(len(words(4, 4, 3)) == 144, "word colors")
    need(len(stairs(3, 2)) == 6 and (1, 1, 0) not in stairs(3, 2), "staircases")
    need(len(list(columns(3, 4, 2))) == 36, "rectangle")
    need(eval_int((1, 0, 0), (2, 1, 0), (1, 2), (2, 3)) == 540, "evaluation")
    ws = words(3, 3, 2)
    entries = blocks(ws, 0, 1)
    need(sorted(len(p) for _, p in entries) == [2] * 6 + [6], "collision blocks")
    s, pts = next((s, p) for s, p in entries if len(p) == 6)
    need([mask for _, mask in pts] == [3, 5, 1, 6, 2, 4], "bit incidence")
    need([len(relations(s, pts, j)) for j in range(3)] == [5, 2, 0], "punctured cube ranks")
    for j in range(2):
        for rel in relations(s, pts, j):
            for u in [0] + ([1, 2, 4] if j else []):
                need(sum(c for i, c in rel.items() if pts[i][1] & u == u) == 0, "moment")
    need(jet_table(2, 3, 0, 1, 1) == ([(1, 1), (2, 2), (3, 3)],), "binomial jet")
    need(jet_table(2, 3, 0, 2, 2) == ([(2, 1)],), "zero-axis jet")
    need(polynomial((0, 1, 2), (2, 0, 0), (2,), 2) == {(3, 1): 1}, "symmetric polynomial")
    need(polynomial((0, 1, 2), (0, 0, 1), (), 2) == {}, "zero node")
    f, g = calculate(3, 2, 2, 2)
    need(f == (1, 5, 11) and g == (1, 7, 13), "binary model")


def main():
    local_checks()
    for n, k, d in [(2, 3, 2), (3, 3, 2), (3, 4, 2), (4, 4, 2), (4, 4, 3), (3, 4, 3), (3, 2, 2)]:
        f, g = calculate(n, k, d, 4)
        print("%d,%d,%d  image=jets %s  first %s" % (n, k, d, f, g))


# Mutation recipes are separated from the executable targets above.
MUTANTS = [
    ('if v[max(v)] < 0:', 'if v[max(v)] > 0:'),
    ('c, d = c // g, d // g', 'c, d = d // g, c // g'),
    ('range(deg + 1)', 'range(deg)'),
    ('if len(set(w)) == d]', 'if len(set(w)) <= d]'),
    ('s[i] = j', 's[i] = d - 1 - j'),
    ('range(k - d + 1):', 'range(k - d):'),
    ('range(1, d + 1), r):', 'range(1, d), r):'),
    ('nodes[j] ** a for j, a', 'nodes[j] ** (a + 1) for j, a'),
    ('it.combinations(sorted(set(w)), h)', 'it.combinations(sorted(w), h)'),
    ('-1 if c in (a, b) else c', '-1 if c == a else c'),
    ('if c == a)', 'if c == b)'),
    ('if len(rows) > 1)', 'if len(rows) > 2)'),
    ('if bin(u).count("1") <= j]', 'if bin(u).count("1") < j]'),
    ('if (mask & u) == u}', 'if (mask & u) == mask}'),
    ('if i < j or (b == dim and i != j):', 'if i <= j or (b == dim and i != j):'),
    ('beta[b] += i - j', 'beta[b] += 0'),
    ('math.comb(i, j)))', 'math.comb(i, 0)))'),
    ('if not s or (len(pts) == 2 and j > 0) or j >= s:',
     'if not s or (len(pts) == 2 and j > 0) or j > 0:'),
    ('alpha[c] += e[i]', 'alpha[c] += e[i] + 1'),
    ('if alpha[dim]:', 'if not alpha[dim]:'),
    ('sorted(set(w) - {dim}), h):', 'sorted(set(w) - {dim}), max(0, h - 1)):'),
    ('deg = sum(e) + sum(h)', 'deg = sum(e) + 2 * sum(h)'),
    ('count += len(expvec(k - 1, m - deg))', 'count += len(expvec(k, m - deg))'),
    ('if new and j == 0:', 'if new and j == 1:'),
    ('full.append(count + (full[-1] if full else 0))', 'full.append(count)'),
    ('single.append(ambient - first + (single[-1] if single else 0))', 'single.append(ambient - first)'),
]


def small():
    local_checks()
    f, g = calculate(3, 3, 2, 2)
    need(f == (1, 7, 24) and g == (1, 7, 28), "three-color dimensions")


def flags():
    return sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize


def signature():
    return ",".join(map(str, map(int, flags())))


def mutations():
    src = Path(__file__).read_bytes()
    split = b"# Mutation recipes"
    core, tail = src.split(split, 1)
    args = [sys.executable] + (["-B"] if flags()[0] else []) + (["-S"] if flags()[1] else [])
    if flags()[2]:
        args.append("-" + "O" * flags()[2])
    with tempfile.TemporaryDirectory(prefix="cmr-jet-mut-") as temp:
        dest = Path(temp).joinpath("physical.py")
        cmd = args + [str(dest), "--child", signature()]
        dest.write_bytes(src)
        base = subprocess.run(cmd, capture_output=True, timeout=30, check=False)
        need((base.returncode, base.stdout, base.stderr) == (0, b"PASS\n", b""), "baseline child")
        for number, (a, b) in enumerate(MUTANTS, 1):
            old, new = a.encode("ascii"), b.encode("ascii")
            need(core.count(old) == 1, "nonunique target %d" % number)
            edit = core.replace(old, new) + split + tail
            diff = sum(i != j for i, j in zip(src.splitlines(), edit.splitlines()))
            need(diff == 1 and edit.count(b"\n") == src.count(b"\n"), "not a single-line mutation")
            dest.write_bytes(edit)
            result = subprocess.run(cmd, capture_output=True, timeout=30, check=False)
            need(result.returncode == 37 and result.stdout.startswith(b"REJECT: "), "survivor %d" % number)
            need(not result.stderr, "nonmathematical failure %d" % number)
    print("physical single-line mutations rejected: %d/%d" % (len(MUTANTS), len(MUTANTS)))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        if sys.argv[2:] != [signature()]:
            sys.exit(49)
        try:
            small()
        except Rejected as error:
            print("REJECT: %s" % error)
            sys.exit(37)
        print("PASS")
    elif sys.argv[1:] == ["--mutate"]:
        mutations()
    elif not sys.argv[1:]:
        main()
    else:
        sys.exit(2)
