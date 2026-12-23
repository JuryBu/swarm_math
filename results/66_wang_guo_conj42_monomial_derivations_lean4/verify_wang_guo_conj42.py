"""Independent exact sparse-polynomial checks. Python 3.9+, standard library."""
import ast
import itertools
import os
from pathlib import Path
import sys


class CheckError(Exception):
    pass


def need(ok, code):
    if not ok:
        raise CheckError(code)


def put(p, e, c, mod):
    v = (p.get(e, 0) + c) % mod
    if v:
        p[e] = v
    elif e in p:
        del p[e]


def add(p, q, mod):
    out = dict(p)
    for e, c in q.items():
        put(out, e, c, mod)
    return out


def neg(p, mod):
    return {e: (-c) % mod for e, c in p.items()}


def mul(p, q, mod):
    out = {}
    for e, a in p.items():
        for f, b in q.items():
            put(out, tuple(i + j for i, j in zip(e, f)), a * b, mod)
    return out


def scale(p, c, mod):
    return {e: (v * c) % mod for e, v in p.items() if (v * c) % mod}


def one(n):
    return {(0,) * n: 1}


def var(n, i, k):
    return {tuple(k if j == i else 0 for j in range(n)): 1}


def substitute(p, i, j, t, mod):
    out = {}
    for e, a in p.items():
        f = list(e)
        f[j] += e[i]
        f[i] = 0
        put(out, tuple(f), a * pow(t, e[i], mod), mod)
    return out


def sub(p, q, mod):
    return add(p, neg(q, mod), mod)


def product(xs, n, mod):
    p = one(n)
    for q in xs:
        p = mul(p, q, mod)
    return p


def diff(n, i, j, r, mod):
    return sub(var(n, i, r), var(n, j, r), mod)


def family(n):
    return {(1, 2)} | {(i, 3) for i in range(n) if i != 3}


def visible(r, mod):
    return [i for i in range(mod) if pow(i, r, mod) == 1]


def local(n, edges, u, w, r, mod):
    union = sorted({j for i, j in edges if i in {u, w}} |
                   {i for i, j in edges if j in {u, w}} - {u, w})
    union = [k for k in union if k not in (u, w)]
    v = [{} for _ in range(n)]
    v[u] = mul(var(n, w, r - 1),
               product([diff(n, u, k, r, mod) for k in union], n, mod), mod)
    v[w] = mul(var(n, u, r - 1),
               product([diff(n, w, k, r, mod) for k in union], n, mod), mod)
    return v, union


def tangency(v, i, j, t, mod):
    return substitute(sub(v[i], scale(v[j], t, mod), mod), i, j, t, mod) == {}


def node(n, edges, i, r, mod):
    neighbors = [b if a == i else a for a, b in edges if i in (a, b)]
    return product([diff(n, i, b, r, mod) for b in neighbors], n, mod)


def compensated(v, edges, r, mod):
    n = len(v)
    q = list(v)
    for i in range(n):
        if i in (1, 2, 3):
            continue
        c = sub(add(var(n, 1, r - 1), var(n, 2, r - 1), mod),
                var(n, i, r - 1), mod)
        q[i] = add(q[i], mul(c, node(n, edges, i, r, mod), mod), mod)
    return q


def det(cols, n, mod):
    p = {}
    for perm in itertools.permutations(range(n)):
        inv = sum(1 for i in range(n) for j in range(i + 1, n) if perm[i] > perm[j])
        term = product([cols[perm[i]][i] for i in range(n)], n, mod)
        p = add(p, neg(term, mod) if inv % 2 else term, mod)
    return p


def cramer_case(n, r, mod):
    x = [var(n, i, 1) for i in range(n)]
    h = [product([var(n, j, r - 1) for j in range(n) if i != j], n, mod) for i in range(n)]
    cols = [h, x]
    if n == 3:
        cols.append([var(n, i, r + 1) for i in range(n)])
    D = det(cols, n, mod)
    vd = product([diff(n, j, i, r, mod) for i, j in itertools.combinations(range(n), 2)], n, mod)
    need(D == vd and bool(D), "VANDERMONDE")
    coeff = [add(var(n, (j + 1) % n, j + 2), scale(one(n), j + 1, mod), mod) for j in range(n)]
    f = [{} for _ in range(n)]
    for j in range(n):
        for i in range(n):
            f[i] = add(f[i], mul(cols[j][i], coeff[j], mod), mod)
    for j in range(n):
        q = list(cols)
        q[j] = f
        need(det(q, n, mod) == mul(D, coeff[j], mod), "CRAMER_NUM")
    return n


def binomial_case(r, mod):
    roots = visible(r, mod)
    n = 2
    p = product([sub(var(n, 0, 1), scale(var(n, 1, 1), t, mod), mod) for t in roots], n, mod)
    if len(roots) == r and all(len({(b - a) * k % mod for k in range(mod)}) == mod
                               for a, b in itertools.combinations(roots, 2)):
        need(p == diff(n, 0, 1, r, mod), "FULL_SPLIT")
        return 1
    return 0


def case_family(n, r, mod):
    edges = family(n)
    v, union = local(n, edges, 1, 2, r, mod)
    roots = visible(r, mod)
    need(union == [3], "HUB")
    expected = mul(var(n, 2, r - 1), diff(n, 1, 3, r, mod), mod)
    need(v[1] == expected and v[2] == mul(var(n, 1, r - 1), diff(n, 2, 3, r, mod), mod), "WITNESS")
    need(all(sum(e) == 2 * r - 1 for p in v for e in p), "DEGREE")
    for i, j in edges:
        for t in roots:
            need(tangency(v, i, j, t, mod) and tangency(v, j, i, t, mod), "EDGE")
    bound = substitute(v[1], 1, 2, 0, mod)
    want = mul(var(n, 2, r - 1), var(n, 3, r), mod)
    need(bound == neg(want, mod) and len(bound) == 1, "BOUNDARY")
    e = next(iter(bound))
    need(e[0] == 0 and e[2] < r and bound[e] != 0, "IDEAL")
    h = product([var(n, j, r - 1) for j in range(n) if j != 1], n, mod)
    nv = substitute(node(n, edges, 1, r, mod), 1, 2, 0, mod)
    need(all(k[0] >= r - 1 for k in h) and all(k[2] >= r for k in nv), "GEN_BOUNDARY")
    f = compensated(v, edges, r, mod)
    for i, j in itertools.combinations(range(n), 2):
        need(tangency(f, i, j, 1, mod), "COLLAPSE")
    return len(roots) * len(edges)


def all_graphs4():
    n, r, mod = 4, 2, 5
    pairs = list(itertools.combinations(range(n), 2))
    count = 0
    remotes = 0
    for mask in range(1 << len(pairs)):
        edges = [edge for k, edge in enumerate(pairs) if (mask >> k) & 1]
        for u, w in edges:
            v, around = local(n, edges, u, w, r, mod)
            for i, j in edges:
                for t in visible(r, mod):
                    need(tangency(v, i, j, t, mod) and tangency(v, j, i, t, mod), "ANY_GRAPH")
            for z in range(n):
                if z not in [u, w] + around:
                    proj = substitute(v[u], u, w, 0, mod)
                    need(len(proj) == 1 and all(e[z] == 0 and e[w] == r - 1 for e in proj), "REMOTE")
                    remotes += 1
            count += 1
    need((count, remotes) == (192, 96), "GRAPH_COUNTS")
    return (count, remotes)


def bare_controls():
    need(put_control() == {(0,): 1}, "PUT")
    p = {(1, 0): 2}
    q = {(0, 1): 1}
    need(add(p, p, 3) == {(1, 0): 1} and p == {(1, 0): 2}, "ADD")
    need(neg(p, 5) == {(1, 0): 3}, "NEG")
    need(mul(p, q, 5) == {(1, 1): 2}, "MUL")
    need(scale(p, 2, 5) == {(1, 0): 4}, "SCALE")
    need(sub(p, p, 5) == {}, "SUB")
    need(var(3, 1, 2) == {(0, 2, 0): 1}, "VAR")
    need(one(3) == {(0, 0, 0): 1}, "ONE")
    need(substitute({(2, 3): 2}, 0, 1, 2, 5) == {(0, 5): 3}, "SUBST")
    need(product([p, q], 2, 5) == {(1, 1): 2}, "PROD")
    need(diff(2, 0, 1, 2, 5) == {(2, 0): 1, (0, 2): 4}, "DIFF")
    need(visible(2, 8) == [1, 3, 5, 7], "ROOTS")
    need(family(4) == {(0, 3), (1, 2), (1, 3), (2, 3)}, "FAMILY")
    need(not tangency([one(2), {}], 0, 1, 1, 5), "FALSE_TANGENCY")
    need(not any(3 * c == 1 for c in range(-16, 17)), "INT_SANITY")


def put_control():
    q = {}
    put(q, (0,), 6, 5)
    put(q, (1,), 4, 5)
    put(q, (1,), 1, 5)
    return q


def audit(text):
    tree = ast.parse(text, feature_version=(3, 9))
    for nd in ast.walk(tree):
        need(not isinstance(nd, (ast.Div, ast.Assert)), "AST_FORBIDDEN")
        need(not (isinstance(nd, ast.Constant) and isinstance(nd.value, float)), "AST_FLOAT")


def run():
    bare_controls()
    nf = 0
    edge = 0
    vd = 0
    split = 0
    for n in (4, 5, 7):
        for r in (2, 3, 4, 5):
            for mod in (2, 3, 5, 7, 8, 9, 13):
                edge += case_family(n, r, mod)
                nf += 1
    for n in (2, 3):
        for r in range(2, 6):
            for mod in (2, 5, 7, 8):
                vd += cramer_case(n, r, mod)
    for r in range(2, 7):
        for mod in (2, 3, 5, 7, 8, 9, 13, 17, 19):
            split += binomial_case(r, mod)
    g, remote = all_graphs4()
    need(nf == 84 and edge > 400 and vd == 80 and split >= 5, "COUNTS")
    print("EXACT_FINITE family=%d oriented_base=%d cramer_columns=%d full_splits=%d graph_edges=%d remote=%d" %
          (nf, edge, vd, split, g, remote))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    try:
        audit(Path(__file__).read_text(encoding="utf-8"))
        run()
    except CheckError as e:
        print("CHECK_ERROR:" + str(e))
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
