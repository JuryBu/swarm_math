"""Exact bivariate coefficient checks for ray strips, exterior forms, reflections and monic columns."""
import ast
import itertools
import json
import math
from pathlib import Path
import sys


class CheckError(Exception):
    pass


# BEGIN PRODUCTION
def linear(p, q, c):
    keys = set(p).union(q)
    raw = {i: (p.get(i, 0) + c * q.get(i, 0)) % 5 for i in keys}
    return {i: v for i, v in raw.items() if v != 0}


def times(p, q):
    out = {}
    for (i, j), c in p.items():
        for (k, l), b in q.items():
            key = (i + k, j + l)
            out[key] = (out.get(key, 0) + c * b) % 5
    return {key: val for key, val in out.items() if val}


def power(p, n):
    v = {(0, 0): 1}
    for _ in range(n):
        v = times(v, p)
    return v


def compose(p, f, g):
    s = {}
    for (i, j), c in p.items():
        term = times(power(f, i), power(g, j))
        s = linear(s, term, c)
    return s


def derivative(p, axis):
    result = {}
    for (i, j), c in p.items():
        n = (i, j)[axis]
        if (c * n) % 5:
            result[(i - int(axis == 0), j - int(axis == 1))] = c * n % 5
    return result


def minor(f, g):
    direct = times(derivative(f, 0), derivative(g, 1))
    cross = times(derivative(f, 1), derivative(g, 0))
    return linear(direct, cross, -1)


def ray(p, u):
    projected = {}
    for (i, j), c in p.items():
        k = u * (6 * i + 10 * j)
        projected[k] = (projected.get(k, 0) + c) % 5
    return {i: c for i, c in projected.items() if c}


def reflected(y, z, gz):
    h2 = linear({}, linear(y, z, 1), -1)
    h3 = linear({}, gz, -1)
    return linear(z, y, 2), h2, h3


def normbasis(a, n):
    x = {(1, 0): 1}
    norm = linear({(5, 0): 1}, times(x, power(a, 4)), -1)
    k, j = divmod(n, 5)
    return times(power(norm, k), {(j, 0): 1})


def resolve(p, a):
    remain = dict(p)
    cols = {}
    for n in reversed(range(1 + max((i for i, j in p), default=-1))):
        c = {(0, j): b for (i, j), b in remain.items() if i == n}
        for (_, j), b in c.items():
            cols[(n % 5, n // 5, j)] = b
        remain = linear(remain, times(c, normbasis(a, n)), -1)
    return cols, remain


def adjoint(low, lead, v):
    d = len(low)
    w = [0] * d
    inv = pow(lead, 3, 5)
    for j, value in enumerate(v):
        tail = sum(c * w[j + i] for i, c in enumerate(low))
        w.append((inv * (value - tail)) % 5)
    return w
# END PRODUCTION


def check(ok, message):
    if not ok:
        raise CheckError(message)


def oracle(terms):
    out = {}
    for x, t, c in terms:
        out[x, t] = out.get((x, t), 0) + c
    return {i: v % 5 for i, v in out.items() if v % 5}


def product_ref(a, b):
    return oracle((i + k, j + l, c * d) for (i, j), c in a.items() for (k, l), d in b.items())


def sum_ref(*parts):
    return oracle((i, j, s * c) for s, p in parts for (i, j), c in p.items())


def pow_ref(a, n):
    if not n:
        return {(0, 0): 1}
    half = pow_ref(a, n // 2)
    square = product_ref(half, half)
    return product_ref(square, a) if n % 2 else square


def shift_ref(p, a):
    items = []
    for (i, j), c in p.items():
        for h in range(i + 1):
            for (_, t), d in pow_ref(a, i - h).items():
                items.append((h, t + j, c * d * math.comb(i, h)))
    return oracle(items)


def basis_ref(a, n):
    q, r = divmod(n, 5)
    parts = []
    for h in range(q + 1):
        for (_, j), c in pow_ref(a, 4 * h).items():
            parts.append((r + 5 * q - 4 * h, j, c * math.comb(q, h) * ((-1) ** h)))
    return oracle(parts)


def key_weight(p):
    return max((i + 2 * j for (i, j) in p), default=-1)


def exercise(ns):
    x, t, one = {(1, 0): 1}, {(0, 1): 1}, {(0, 0): 1}
    f = {(0, 0): 1, (1, 0): 3, (0, 2): 2}
    g = {(1, 0): 2, (1, 2): 1}
    for l, r in ((f, g), (g, f), ({}, f)):
        check(ns["linear"](l, r, -2) == sum_ref((1, l), (-2, r)), "field addition and scaling")
        check(ns["times"](l, r) == product_ref(l, r), "convolution")
        for i in range(5):
            check(ns["power"](l, i) == pow_ref(l, i), "power")
        check(ns["compose"]({(2, 1): 4, (0, 0): 3}, l, r) == sum_ref((4, product_ref(pow_ref(l, 2), r)), (3, one)), "formal substitution")
    check(ns["derivative"](f, 0) == {(0, 0): 3} and ns["derivative"](f, 1) == {(0, 1): 4}, "formal derivative")
    count_ray = 0
    for u, a, b in itertools.product(range(1, 5), range(1, 7), range(1, 6)):
        points = list(itertools.product(range(a), range(b)))
        pol = {p: 1 + (p[0] + 3 * p[1]) % 4 for p in points}
        got = ns["ray"](pol, u)
        mapped = ns["compose"](pol, {(6 * u, 0): 1}, {(10 * u, 0): 1})
        check(got == {i: c for (i, j), c in mapped.items()}, "ray coefficient pushforward")
        if a <= 5 or b <= 3:
            check(len(got) == len(points), "subcollision strips")
        count_ray += 1
    check(not ns["ray"]({(5, 0): 1, (0, 3): 4}, 3), "sharp collision")
    count_diff = 0
    for m in (2, 3, 5, 6):
        f = {(m, 0): 1, (0, 1): 1}
        g = x
        for b in (1, 2, 4):
            for n in (1, 2, 5):
                residual = {(1, 1): 1, (0, m + 1): 4, (1, 0): b, (0, m): -b % 5}
                p = ns["compose"](residual, f, g)
                px = ns["compose"](ns["derivative"](residual, 0), f, g)
                w = ns["minor"](f, g)
                check(p == {(1, 1): 1, (0, 1): b}, "collinear mixed cancellation")
                check(w == {(0, 0): 4} and ns["minor"](p, g) == product_ref(px, w), "wedge chain")
                check(key_weight(ns["power"](p, n)) >= n * (key_weight(px) + key_weight(w) + 3 - key_weight(g)), "root exterior bound")
                count_diff += 1
    count_ref = 0
    for k, h in itertools.product(range(1, 5), range(1, 6)):
        fy = sum_ref((1, x), (k, t))
        fz = sum_ref((1, x), (k + 1, t))
        gy = sum_ref((1, fy), (1, fz))
        gz = sum_ref((1, fz), (1, pow_ref(gy, h)))
        jz, hy, hz = ns["reflected"](fy, fz, gz)
        check(jz == sum_ref((2, gy), (-1, fz)) and hy == sum_ref((1, fy), (-1, jz)), "reflected axes")
        check(sum_ref((1, hz), (-1, jz)) == sum_ref((-1, pow_ref(gy, h)), (2, hy)), "new endpoint correction")
        count_ref += 1
    count_col = 0
    for a in (t, {(0, 1): 4, (0, 3): 1}, {(0, 2): 1, (0, 0): 3}):
        for n in range(26):
            check(ns["normbasis"](a, n) == basis_ref(a, n), "binomial basis coefficients")
            for j in (0, 2):
                terms = {}
                for u, v, coefficient in ((n, j, 3), ((n + 7) % 26, 1, 1), (5, 4, 2)):
                    key = u % 5, u // 5, v
                    terms[key] = (terms.get(key, 0) + coefficient) % 5
                terms = {u: b for u, b in terms.items() if b}
                out = {}
                for (r, k, tdeg), b in terms.items():
                    out = sum_ref((1, out), (b, product_ref(basis_ref(a, 5 * k + r), {(0, tdeg): 1})))
                got, rem = ns["resolve"](out, a)
                check(not rem and got == terms, "five-column monic recovery")
                fixed = shift_ref(out, a) == out
                check(fixed == all(r == 0 for r, k, td in got), "fixed subring")
                check(shift_ref(shift_ref(out, a), sum_ref((-1, a))) == out, "noninvariant translated word")
                count_col += 1
    count_adj = 0
    for d in range(5):
        for low in itertools.product(range(3), repeat=d):
            for c in range(1, 5):
                v = [(i * i + 2 * i + d + 1) % 5 for i in range(11)]
                w = ns["adjoint"](low, c, v)
                coeff = tuple(low) + (c,)
                check(len(w) == d + len(v), "adjoint shape")
                check([sum(z * w[i + j] for j, z in enumerate(coeff)) % 5 for i in range(len(v))] == v, "adjoint inverse")
                count_adj += 1
    return (count_ray, count_diff, count_ref, count_col, count_adj)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    full = Path(__file__).read_bytes().decode("utf-8")
    source = full.split("# BEGIN " + "PRODUCTION\n")[1].split("# END " + "PRODUCTION\n")[0]
    mutations = {
        "linear": [("set(p).union(q)", "set(p).intersection(q)"), ("c * q.get(i, 0)", "q.get(i, 0)")],
        "times": [("key = (i + k, j + l)", "key = (i + l, j + k)"), ("+ c * b) % 5", "+ c + b) % 5")],
        "power": [("range(n):", "range(n + 1):"), ("v = {(0, 0): 1}", "v = {(0, 0): 2}")],
        "compose": [("power(f, i), power(g, j)", "power(f, j), power(g, i)"), ("linear(s, term, c)", "linear(s, term, 1)")],
        "derivative": [("n = (i, j)[axis]", "n = (j, i)[axis]"), ("j - int(axis == 1)", "j + int(axis == 1)")],
        "minor": [("linear(direct, cross, -1)", "linear(direct, cross, 1)"), ("derivative(g, 0))", "derivative(g, 1))")],
        "ray": [("6 * i + 10 * j", "10 * i + 6 * j"), ("projected.get(k, 0) + c", "projected.get(k, 0) + 1")],
        "reflected": [("linear(z, y, 2)", "linear(z, y, 3)"), ("linear({}, gz, -1)", "linear({}, gz, 1)")],
        "normbasis": [("times(x, power(a, 4)), -1", "times(x, power(a, 3)), -1"), ("divmod(n, 5)", "divmod(n, 4)")],
        "resolve": [("cols[(n % 5, n // 5, j)]", "cols[(n // 5, n % 5, j)]"), ("times(c, normbasis(a, n)), -1", "times(c, normbasis(a, n)), 1")],
        "adjoint": [("pow(lead, 3, 5)", "pow(lead, 2, 5)"), ("value - tail", "value + tail")],
    }
    functions = {fn.name: fn for fn in ast.parse(source).body if isinstance(fn, ast.FunctionDef)}
    check(set(mutations) == set(functions), "every production function")
    counts = exercise(globals())
    killed = 0
    for name, rows in mutations.items():
        fn = ast.get_source_segment(source, functions[name])
        check(len(rows) >= 2, "mutation count")
        for before, after in rows:
            check(fn.count(before) == source.count(before) == 1, "unique anchor " + name + ": " + before)
            ns = {"CheckError": CheckError}
            exec(compile(source.replace(before, after), "<semantic mutant>", "exec"), ns)
            try:
                exercise(ns)
            except CheckError:
                killed += 1
            else:
                raise CheckError("survivor " + name + ": " + before)
    print(json.dumps({"cases": counts, "functions": len(functions), "mutants": killed}, sort_keys=True))


if __name__ == "__main__":
    main()
