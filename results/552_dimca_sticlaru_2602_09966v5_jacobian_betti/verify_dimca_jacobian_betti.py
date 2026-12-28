"""Exact arithmetic companion: graded nullspaces, generator births, and physical mutants."""

import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from functools import lru_cache


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def eq(a, b, name):
    if a != b:
        raise Mismatch(name + ": " + str(a) + " != " + str(b))


def plus(a, b):
    return tuple(x + y for x, y in zip(a, b))


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b))


def unit(i):
    return tuple(int(i == j) for j in range(4))


@lru_cache(None)
def mons(t):
    return tuple((a, b, c, t - a - b - c) for a in range(t + 1)
                 for b in range(t - a + 1) for c in range(t - a - b + 1))


def size(t):
    return math.comb(t + 3, 3) if t >= 0 else 0


def grad(f):
    return [{minus(m, unit(i)): c * m[i] for m, c in f.items() if m[i]} for i in range(4)]


def red(v):
    g = 0
    for a in v.values():
        g = math.gcd(g, a)
    if g > 1:
        return {i: a // g for i, a in v.items()}
    return v


def cancel(v, w, p):
    a, b = v[p], w[p]
    g = math.gcd(a, b)
    h, k = b // g, a // g
    out = {i: h * c for i, c in v.items()}
    for i, c in w.items():
        out[i] = out.get(i, 0) - k * c
        if not out[i]:
            del out[i]
    return red(out)


def reduce_col(v, rows):
    while v:
        p = min(v)
        if p not in rows:
            break
        v = cancel(v, rows[p], p)
    return v


def rank(vectors):
    rows = {}
    for v in vectors:
        v = reduce_col(v, rows)
        if v:
            rows[min(v)] = v
    return len(rows)


def ker(gs, t, d):
    src = mons(t)
    target = mons(t + d - 1)
    ix = {m: j for j, m in enumerate(target)}
    off = len(target)
    rows, basis = {}, []
    for i, g in enumerate(gs):
        for j, m in enumerate(src):
            v = {ix[plus(a, m)]: c for a, c in g.items()}
            v[off + i * len(src) + j] = 1
            v = reduce_col(v, rows)
            p = min(v)
            if p < off:
                rows[p] = v
            else:
                basis.append({k - off: c for k, c in v.items()})
    eq(len(rows) + len(basis), 4 * size(t), "rank-nullity")
    return basis


def shifts(previous, t):
    if not previous:
        return
    small, large = mons(t - 1), mons(t)
    ix = {m: j for j, m in enumerate(large)}
    for v in previous:
        for i in range(4):
            out = {}
            for j, c in v.items():
                h, k = divmod(j, len(small))
                out[h * len(large) + ix[plus(small[k], unit(i))]] = c
            yield out


def dense_scan(f, d, last):
    prev = []
    output = []
    gs = grad(f)
    for t in range(last + 1):
        now = ker(gs, t, d)
        oldrank = rank(shifts(prev, t))
        output.append((len(now), len(now) - oldrank))
        prev = now
    return tuple(output)


def lcmv(a, b):
    return tuple(max(i, j) for i, j in zip(a, b))


def divs(a, b):
    return all(i <= j for i, j in zip(a, b))


def components(vertices, edges):
    parts = [{v} for v in vertices]
    for i, j in edges:
        a = next(p for p in parts if i in p)
        b = next(p for p in parts if j in p)
        if a is not b:
            a.update(b)
            parts.remove(b)
    return len(parts)


def pair_degrees(gs, d):
    nonzero = [next(iter(g)) for g in gs if g]
    eq(len(set(nonzero)), len(nonzero), "no equal monomials")
    pairs = list(itertools.combinations(range(len(nonzero)), 2))
    ls = {ij: lcmv(nonzero[ij[0]], nonzero[ij[1]]) for ij in pairs}
    deg = [0] * (4 - len(nonzero))
    for u in sorted(set(ls.values())):
        vs = [i for i, g in enumerate(nonzero) if divs(g, u)]
        es = [ij for ij, v in ls.items() if divs(v, u) and v != u]
        multiplicity = components(vs, es) - 1
        deg += [sum(u) - (d - 1)] * multiplicity
    return sorted(deg)


def ie_dimension(gs, t, d):
    ms = [next(iter(g)) for g in gs if g]
    img = 0
    for h in range(1, len(ms) + 1):
        for sub in itertools.combinations(ms, h):
            lcm = tuple(map(max, zip(*sub)))
            img += (-1) ** (h + 1) * size(t + d - 1 - sum(lcm))
    return 4 * size(t) - img


def fibre(gs, t):
    nulls = sum(not g for g in gs)
    dim = nulls * size(t)
    births = nulls if t == 0 else 0
    grouped = defaultdict(list)
    for i, g in enumerate(gs):
        if not g:
            continue
        a = next(iter(g))
        for m in mons(t):
            grouped[plus(a, m)].append(m)
    for vs in grouped.values():
        if len(vs) < 2:
            continue
        edges = [(i, j) for i, j in itertools.combinations(range(len(vs)), 2)
                 if any(a and b for a, b in zip(vs[i], vs[j]))]
        dim += len(vs) - 1
        births += components(range(len(vs)), edges) - 1
    return dim, births


def comps(d, n):
    if n == 1:
        yield (d,)
    else:
        for a in range(1, d - n + 2):
            for tail in comps(d - a, n - 1):
                yield (a,) + tail


def build(deg, shape, powers):
    f = {}
    offset = 0
    for j, pp in enumerate(powers):
        exp = (0,) * offset + pp + (0,) * (4 - offset - len(pp))
        eq(sum(exp), deg, "homogeneous block")
        f[exp] = (-1) ** j * (j + 1)
        offset += len(pp)
    eq(offset, sum(shape), "active support")
    return f


def formula(shape, d):
    used = sum(shape)
    cross = sum(a * b for a, b in itertools.combinations(shape, 2))
    return [0] * (4 - used) + [1] * (used - len(shape)) + [d - 1] * cross


def monomial_case(d, shape, pp, intensive):
    f = build(d, shape, pp)
    gs = grad(f)
    eq(all(len(g) <= 1 for g in gs), True, "monomial gradient")
    ms = [next(iter(g)) for g in gs if g]
    eq(tuple(map(min, zip(*ms))), (0, 0, 0, 0), "primitive gradient")
    ds = pair_degrees(gs, d)
    eq(ds, formula(shape, d), "all minimal shifts")
    eq(len(ds) == 3, len(shape) == 2 and sum(shape) == 2, "free classification")
    expected = Counter(ds)
    obs = []
    for t in range(d + 1):
        dim, birth = fibre(gs, t)
        eq(dim, ie_dimension(gs, t, d), "Hilbert coefficient")
        eq(birth, expected[t], "fibre quotient")
        obs.append((dim, birth))
    if intensive:
        eq(tuple(obs), dense_scan(f, d, d), "independent column kernel")
    return ds


def node(d):
    return {(d, 0, 0, 0): 1, (0, d, 0, 0): 1, (1, 1, d - 2, 0): 1}


def node_dim(t, d):
    D = d - 1
    # Image third coordinate: (A,B,H), with (A,B):H=(x,y).
    high = 2 * D - 2
    line = t - high + 1 if t >= high else 0
    return size(t) + 3 * size(t - D) - size(t - 2 * D) + line


def node_case(d):
    D = d - 1
    target = [0, D, D, D, 2 * D - 2]
    f = node(d)
    gs = grad(f)
    eq(gs[0][(D, 0, 0, 0)], d, "pure x derivative")
    eq(gs[1][(0, D, 0, 0)], d, "pure y derivative")
    eq(gs[2], {(1, 1, d - 3, 0): d - 2}, "mixed derivative")
    eq(gs[3], {}, "vertex direction")
    # Every irreducible common divisor must divide the monomial third derivative.
    for k in range(4):
        eq(min(a[k] for g in gs for a in g), 0, "no variable common factor")
    last = 2 * D - 1
    obs = dense_scan(f, d, last)
    count = Counter(target)
    for t, (dim, birth) in enumerate(obs):
        eq(dim, node_dim(t, d), "node Hilbert")
        eq(birth, count[t], "node births")
    return obs


def squarefree_control():
    f = {(1, 1, 1, 1): 1}
    g = grad(f)
    eq(tuple(map(min, zip(*(next(iter(p)) for p in g)))), (0, 0, 0, 0), "free gradient")
    eq(pair_degrees(g, 4), [1, 1, 1], "four independent planes")
    eq(dense_scan(f, 4, 4), tuple((3 * size(t - 1), 3 if t == 1 else 0) for t in range(5)), "free Hilbert")
    repeated = grad({(2, 1, 1, 0): 1})
    eq(tuple(map(min, zip(*(next(iter(p)) for p in repeated if p)))), (1, 0, 0, 0), "nonreduced control")


def additional(d):
    D = d - 1
    f = {plus(tuple(D * e for e in unit(i)), unit(3)): 1 for i in range(3)}
    g = grad(f)
    # A repeated irreducible component would divide w*x^(D-1) and w*y^(D-1),
    # hence w, whereas the w derivative is independent of w.
    eq(next(iter(g[0])), (D - 1, 0, 0, 1), "product derivative x")
    eq(next(iter(g[1])), (0, D - 1, 0, 1), "product derivative y")
    eq(all(a[3] == 0 for a in g[3]), True, "product squarefree")
    obs = dense_scan(f, d, d + 1)
    ds = [1] + [D - 1] * 3
    for t, (n, b) in enumerate(obs):
        eq(b, ds.count(t), "product births")
        eq(n, size(t - 1) + 3 * size(t - (D - 1)) - size(t - 2 * (D - 1)), "product dimensions")
    return ds


def sextic():
    f = {(5, 0, 1, 0): 1, (0, 6, 0, 0): 1, (4, 1, 0, 1): 1, (1, 5, 0, 0): 1}
    gs = grad(f)
    eq(gs[2], {(5, 0, 0, 0): 1}, "sextic pure partial")
    eq(min(a[0] for a in gs[1]), 0, "sextic squarefree")
    obs = dense_scan(f, 6, 7)
    ds = (1, 2, 3, 3)
    for t, (n, b) in enumerate(obs):
        eq(n, sum(size(t - a) for a in ds) - size(t - 4), "sextic resolution through degree 7")
        eq(b, ds.count(t), "sextic births through degree 7")
    return obs


def change_probes():
    eq(plus((1, 4), (3, 2)), (4, 6), "monomial product")
    eq(minus((3, 2), (1, 1)), (2, 1), "monomial quotient")
    eq(divs((0, 2), (2, 2)), True, "divisibility with equality")
    eq(red({0: -6, 1: 3}), {0: -2, 1: 1}, "primitive vector")
    eq(cancel({0: 2, 2: 1}, {0: 4, 1: 2}, 0), {1: -1, 2: 1}, "integer cancellation")
    eq(rank([{0: 1, 1: -2}, {0: 2, 1: -4}]), 1, "rank over rationals")
    eq(len(mons(3)), 20, "Macaulay columns")
    eq(set(map(sum, mons(3))), {3}, "homogeneous monomial basis")
    eq(set(comps(5, 2)), {(1, 4), (2, 3), (3, 2), (4, 1)}, "positive compositions")
    eq(build(4, (1, 1), ((4,), (4,))), {(4, 0, 0, 0): 1, (0, 4, 0, 0): -2}, "block construction")
    eq(fibre(grad({(4, 0, 0, 0): 1, (0, 4, 0, 0): 1}), 0), (2, 2), "vertex constants")


def quick():
    change_probes()
    eq(unit(0), (1, 0, 0, 0), "coordinate increment")
    eq(lcmv((2, 1, 0, 0), (3, 0, 1, 0)), (3, 1, 1, 0), "pair lcm")
    squarefree_control()
    for shape, pp in [((1, 1), ((4,), (4,))), ((1, 2), ((4,), (1, 3))),
                      ((2, 2), ((2, 2), (1, 3))), ((1, 1, 1, 1), ((4,),) * 4)]:
        monomial_case(4, shape, pp, True)
    node_case(4)


def mutants():
    src = pathlib.Path(__file__).read_bytes()
    src.decode("ascii")
    eq(src.count(b"\r"), 0, "LF")
    eq(max(map(len, src.splitlines())) <= 115, True, "line width")
    count = 0
    with tempfile.TemporaryDirectory() as folder:
        for anchor, old, new in CHANGES:
            lines = src.decode("ascii").splitlines(True)
            ids = [i for i, line in enumerate(lines) if line.lstrip().startswith(anchor) and old in line]
            eq(len(ids), 1, "one mutation site " + anchor)
            i = ids[0]
            lines[i] = lines[i].replace(old, new, 1)
            dest = pathlib.Path(folder).joinpath("mutant_%02d.py" % count)
            dest.write_bytes("".join(lines).encode("ascii"))
            eq(sum(a != b for a, b in zip(src.splitlines(), dest.read_bytes().splitlines())), 1, "physical diff")
            args = [sys.executable, "-B", "-S"]
            if not __debug__:
                args.append("-O")
            result = subprocess.run(args + [str(dest), "witness"], capture_output=True, timeout=35)
            eq(result.returncode, 3, "mutant exit " + anchor)
            eq(result.stdout.startswith(b"REJECT "), True, "mathematical rejection")
            eq(result.stderr, b"", "mutant stderr")
            count += 1
    return count


CHANGES = [
    ("return tuple(x + y", "x + y", "x - y"),
    ("return tuple(x - y", "x - y", "x + y"),
    ("return tuple((a, b, c", "t - a - b - c", "t - a - b + c"),
    ("for b in range(t - a + 1)", "t - a + 1", "t - a"),
    ("return {i: a // g", "a // g", "a"),
    ("h, k = b // g", "a // g", "-a // g"),
    ("return len(rows)", "len(rows)", "len(rows) + 1"),
    ("return all(i <= j", "i <= j", "i < j"),
    ("nulls = sum(not g", "not g", "bool(g)"),
    ("for a in range(1, d - n + 2)", "d - n + 2", "d - n + 1"),
    ("f[exp] = (-1)", "(j + 1)", "(j + 2)"),
    ("offset += len(pp)", "len(pp)", "len(pp) + 1"),
    ("return math.comb", "t + 3", "t + 4"),
    ("return tuple(int", "i == j", "i != j"),
    ("return [{minus", "c * m[i]", "c"),
    ("eq(len(rows) +", "4 * size(t)", "3 * size(t)"),
    ("output.append((len(now)", "len(now) - oldrank", "len(now) + oldrank"),
    ("return tuple(max", "max(i, j)", "min(i, j)"),
    ("return len(parts)", "len(parts)", "len(parts) + 1"),
    ("deg = [0]", "4 - len", "5 - len"),
    ("multiplicity = components", "- 1", "+ 1"),
    ("deg += [sum", "(d - 1)", "(d - 2)"),
    ("img += (-1)", "(h + 1)", "h"),
    ("return 4 * size(t) - img", "- img", "+ img"),
    ("dim = nulls", "size(t)", "size(t + 1)"),
    ("births = nulls if", "t == 0", "t == 1"),
    ("dim += len(vs)", "- 1", "+ 1"),
    ("births += components", "- 1", "+ 1"),
    ("cross = sum", "a * b", "a + b"),
    ("return [0] * (4 - used)", "used - len(shape)", "used + len(shape)"),
    ("eq(ds, formula", "formula(shape, d)", "formula(shape, d + 1)"),
    ("eq(len(ds) == 3", "== 3", "== 4"),
    ("eq(dim, ie_dimension", "ie_dimension(gs, t, d)", "ie_dimension(gs, t + 1, d)"),
    ("eq(birth, expected", "expected[t]", "expected[t + 1]"),
    ("return {(d, 0, 0, 0)", "(1, 1, d - 2, 0)", "(1, 2, d - 3, 0)"),
    ("high = 2 * D", "- 2", "- 1"),
    ("line = t - high", "+ 1", "+ 2"),
    ("return size(t) + 3", "3 * size", "2 * size"),
    ("target = [0, D", "2 * D - 2", "2 * D - 1"),
    ("eq(gs[0][(D", "], d,", "], d - 1,"),
    ("eq(gs[1][(0", "], d,", "], d + 1,"),
    ("eq(gs[2], {(1", ": d - 2", ": d - 3"),
    ("eq(gs[3], {}", "gs[3]", "gs[1]"),
    ("eq(min(a[k]", ", 0,", ", 1,"),
    ("eq(pair_degrees(g, 4)", "[1, 1, 1]", "[1, 1, 2]"),
    ("eq(dense_scan(f, 4, 4)", "3 * size(t - 1)", "2 * size(t - 1)"),
    ("repeated = grad", "(2, 1, 1, 0)", "(1, 1, 1, 1)"),
]


def main():
    if sys.argv[1:] == ["witness"]:
        quick()
        return
    quick()
    for d in (4, 5, 6):
        total, free = 0, 0
        inventory = Counter()
        for active in range(2, 5):
            for r in range(2, active + 1):
                for shape in comps(active, r):
                    for pp in itertools.product(*(comps(d, s) for s in shape)):
                        ds = monomial_case(d, shape, pp, False)
                        inventory[tuple(ds)] += 1
                        total += 1
                        free += int(len(ds) == 3)
        obs = node_case(d)
        print("degree", d, "block forms", total, "free", free, "nonfree", total - free)
        for ds, n in sorted(inventory.items()):
            print("  exponents", ds, "count", n)
        print("  nodal cone: (kernel dimension, new generator count) from degree 0:", obs)
        print("  transverse Fermat plane product:", tuple(additional(d)))
    print("sextic from the source (dimensions, births), degrees 0..7:", sextic())
    print("physical one-line mathematical mutants rejected:", mutants())


if __name__ == "__main__":
    try:
        main()
    except Mismatch as e:
        print("REJECT " + str(e))
        sys.exit(3)
