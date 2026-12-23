import ast
import itertools
import json
import sys
from pathlib import Path


class CheckError(RuntimeError):
    pass


ZERO = (0, 0, 0)
UNITS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
XYZ = tuple({i: 1} for i in UNITS)


def axpy(a, b, k):
    out = a.copy()
    for i, t in b.items():
        out[i] = (out.get(i, 0) + k * t) % 5
    return {i: v for i, v in out.items() if v != 0}


def multiply(a, b):
    out = {}
    for i, s in a.items():
        for j, t in b.items():
            z = tuple(i[n] + j[n] for n in range(3))
            out[z] = (out.get(z, 0) + s * t) % 5
    return {e: v for e, v in out.items() if v}


def power(a, n):
    out = {ZERO: 1}
    for _ in range(n):
        out = multiply(out, a)
    return out


def substitute(a, frames):
    out = {}
    for i, v in a.items():
        term = {ZERO: v}
        for j in range(3):
            term = multiply(term, power(frames[j], i[j]))
        out = axpy(out, term, 1)
    return out


def degree(a, w):
    return max((sum(i[j] * w[j] for j in range(3)) for i in a), default=0)


def window(w, d):
    return [e for e in itertools.product(*(range((d - 1) // u + 1) for u in w))
            if sum(u * v for u, v in zip(w, e)) < d]


def solve(columns, rhs):
    rows = sorted(set(rhs).union(*(set(c) for c in columns)))
    mat = [[c.get(r, 0) for c in columns] + [rhs.get(r, 0)] for r in rows]
    pivots = []
    for i in range(len(columns)):
        p = len(pivots)
        j = next((j for j in range(p, len(mat)) if mat[j][i]), None)
        if j is None:
            continue
        mat[j], mat[p] = mat[p], mat[j]
        inv = pow(mat[p][i], 3, 5)
        mat[p] = [(v * inv) % 5 for v in mat[p]]
        for r in range(len(mat)):
            if r != p:
                k = mat[r][i]
                mat[r] = [(v - k * z) % 5 for v, z in zip(mat[r], mat[p])]
        pivots.append(i)
    if any(not any(r[:-1]) and r[-1] for r in mat):
        return None
    out = [0] * len(columns)
    for p, i in enumerate(pivots):
        out[i] = mat[p][-1]
    return out


def correct(f, back, w, a):
    d = degree(f[a], w)
    if d == 0:
        return None
    basis = window(w, d)
    pull = [substitute({e: 1}, back) for e in basis]
    cols = [{i: v for i, v in h.items() if i[a] != 0} for h in pull]
    coeff = solve(cols, XYZ[a])
    if coeff is None:
        return None
    h = {i: v for i, v in zip(basis, coeff) if v}
    inv = substitute(h, back)
    q = {i: v for i, v in inv.items() if i[a] == 0}
    return h, q


def switches(w):
    return [tuple(v - int(i == j) for j, v in enumerate(w)) for i in range(3) if w[i] > 1]


def require(ok, name):
    if not ok:
        raise CheckError(name)


def test(g, full):
    add, mul, pw, sub, dg, win, sl, cor, sw = (g[k] for k in PRODUCTION)
    x, y, z = XYZ
    one = {ZERO: 1}
    require(add({ZERO: 2}, {ZERO: 4, UNITS[0]: 3}, 2) == {UNITS[0]: 1}, "finite coefficients")
    require(mul({UNITS[1]: 2}, {UNITS[2]: 4}) == {(0, 1, 1): 3}, "convolution")
    require(pw({UNITS[2]: 2}, 3) == {(0, 0, 3): 3} and pw({}, 0) == one, "powers")
    require(sub({(1, 2, 0): 3}, (z, x, y)) == {(2, 0, 1): 3}, "substitution")
    require(dg({(1, 0, 2): 4, (0, 2, 0): 1}, (1, 2, 4)) == 9 and dg({}, (1, 2, 3)) == 0, "weighted degree")
    require(set(win((1, 2, 3), 3)) == {ZERO, UNITS[0], UNITS[1], (2, 0, 0)}, "positive simplex")
    require(sl([{0: 2, 1: 1}, {0: 3, 1: 4}], {0: 4, 1: 2}) == [2, 0], "dependent rows")
    require(sl([{0: 2, 1: 1}], {0: 2, 1: 2}) is None, "inconsistency")
    require(sl([{0: 2, 1: 1}, {0: 2, 1: 3}], {0: 1, 1: 3}) == [3, 0], "pivot scaling")
    require(sw((1, 3, 2)) == [(1, 2, 2), (1, 3, 1)] and not sw((1, 1, 1)), "adjacency")
    w = (1, 1, 1)
    require(cor(XYZ, XYZ, w, 1) is None, "identity obstruction")
    # Two nonzero source rows at k=0: +(1+x)^5+y and -1. Tails survive the cancelled trace.
    frob = add(add(pw(add(one, x, 1), 5), y, 1), one, -1)
    require(frob == {(5, 0, 0): 1, UNITS[1]: 1}, "cancelled primary")
    f = (x, frob, z)
    back = (x, {UNITS[1]: 1, (5, 0, 0): 4}, z)
    got = cor(f, back, w, 1)
    require(got == (y, {(5, 0, 0): 4}), "recovered whole correction")
    require(add(f[1], sub(got[1], f), 1) == got[0], "forward check")
    if not full:
        return 0, 0, 0
    systems = 0
    for aa, bb, cc, dd in itertools.product(range(5), repeat=4):
        cols = [{0: aa, 1: cc}, {0: bb, 1: dd}]
        for rr, ss in itertools.product(range(5), repeat=2):
            rhs = {0: rr, 1: ss}
            oracle = {(i, j) for i, j in itertools.product(range(5), repeat=2)
                      if (aa * i + bb * j) % 5 == rr and (cc * i + dd * j) % 5 == ss}
            sol = sl(cols, rhs)
            require((sol is None and not oracle) or (sol is not None and tuple(sol) in oracle), "all two-column systems")
            systems += 1
    cases = 0
    for a in range(3):
        for n, t in itertools.product((2, 3, 5), range(1, 5)):
            i, j = [u for u in range(3) if u != a]
            twist = add(pw(XYZ[i], n), pw(XYZ[j], 2), t)
            f, b = list(XYZ), list(XYZ)
            f[a], b[a] = add(f[a], twist, 1), add(b[a], twist, -1)
            for weight in (w, (1, 2, 1), (2, 1, 2)):
                pair = cor(f, b, weight, a)
                if dg(f[a], weight) == weight[a]:
                    require(pair is None, "minimal coordinate degree")
                    cases += 1
                    continue
                require(pair is not None, "strict shear exists")
                h, q = pair
                require(dg(h, weight) < dg(f[a], weight) and add(f[a], sub(q, f), 1) == h, "actual correction")
                require(all(sub(f[k], b) == XYZ[k] and sub(b[k], f) == XYZ[k] for k in range(3)), "two inverses")
                cases += 1
    delta = add(mul(x, z), pw(y, 2), 1)
    f = (add(add(x, mul(y, delta), -2), mul(z, pw(delta, 2)), -1), add(y, mul(z, delta), 1), z)
    b = (add(add(x, mul(y, delta), 2), mul(z, pw(delta, 2)), -1), add(y, mul(z, delta), -1), z)
    require(all(sub(f[k], b) == XYZ[k] and sub(b[k], f) == XYZ[k] for k in range(3)), "Nagata inversion")
    require(all(cor(f, b, w, a) is None for a in range(3)), "unit weight horizontal obstruction")
    return systems, cases, 3


PRODUCTION = ("axpy", "multiply", "power", "substitute", "degree", "window", "solve", "correct", "switches")
MUTATIONS = (
    (("+ k * t", "- k * t"), ("if v != 0", "if v == 0")),
    (("i[n] + j[n]", "i[n] + j[(n + 1) % 3]"), ("+ s * t", "+ s + t")),
    (("out = {ZERO: 1}", "out = {ZERO: 2}"), ("in range(n):", "in range(n + 1):")),
    (("term = {ZERO: v}", "term = {ZERO: 1}"), ("power(frames[j], i[j])", "power(frames[j], i[(j + 1) % 3])")),
    (("i[j] * w[j]", "i[j] + w[j]"), ("default=0", "default=1")),
    (("(d - 1) // u + 1", "(d - 1) // u"), ("in zip(w, e)) < d", "in zip(w, e)) <= d")),
    (("pow(mat[p][i], 3, 5)", "pow(mat[p][i], 2, 5)"), ("v - k * z", "v + k * z")),
    (("if i[a] != 0", "if i[a] == 0"), ("if i[a] == 0}", "if i[a] != 0}")),
    (("v - int(i == j)", "v + int(i == j)"), ("if w[i] > 1", "if w[i] > 0")),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    source = Path(__file__).read_text(encoding="utf-8", errors="replace")
    tree = ast.parse(source)
    functions = [n for n in tree.body if isinstance(n, ast.FunctionDef)]
    require([n.name for n in functions if n.name not in ("test", "require", "main")] == list(PRODUCTION), "production AST domain")
    systems, cases, blocked = test(globals(), True)
    count = 0
    core = source[:source.index("def require(")]
    for name, changes in zip(PRODUCTION, MUTATIONS):
        n = next(n for n in functions if n.name == name)
        body = ast.get_source_segment(source, n)
        for index, (old, new) in enumerate(changes):
            require(body.count(old) == 1 and core.count(body) == 1 and core.count(old) == 1, "unique anchored logic")
            env = dict(globals())
            exec(compile(core.replace(old, new), name + str(index), "exec"), env)
            try:
                test(env, False)
            except CheckError:
                count += 1
            else:
                raise CheckError("surviving production mutation: " + name + str(index))
    print(json.dumps(dict(functions=len(PRODUCTION), mutants=count, matrices=systems, reachable=cases, blocked_axes=blocked), sort_keys=True))


if __name__ == "__main__":
    main()
