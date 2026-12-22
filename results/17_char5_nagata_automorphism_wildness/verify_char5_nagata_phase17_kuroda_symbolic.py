import ast
import itertools
import json
from math import comb
import sys
from pathlib import Path


class CheckError(RuntimeError):
    pass


# BEGIN CORE
def collect(rows):
    out = {}
    for index, value in rows:
        out[index] = (out.get(index, 0) + value) % 5
    return {i: v for i, v in out.items() if v}


def times(p, r):
    return collect((tuple(x + y for x, y in zip(i, j)), a * b) for i, a in p.items() for j, b in r.items())


def raised(p, n):
    value = {(0, 0, 0): 1}
    for _ in range(n):
        value = times(value, p)
    return value


def head(p, w):
    return max(((i * w[0] + j * w[1], i, j) for (i, j, _), a in p.items() if a % 5), default=None)


def chart(p, d, form):
    return {(d - 2 * i - 3 * j - 6 * form, i + j + form, t): c for (i, j, t), c in p.items()}


def translated(p, n):
    rows = []
    for (i, j, k), value in p.items():
        local = raised({(0, 1, 0): 1, (0, 0, 1): 1}, i + j)
        rows.extend(((n - 2 * i - 3 * j, u, k + h), value * v) for (_, u, h), v in local.items())
    return collect(rows)


def trace(p, q):
    return {(i // q, j // q, t): c for (i, j, t), c in p.items() if (i + 1) % q == 0 and (j + 1) % q == 0}


def twist(p, q):
    return {(i, j, q * t): pow(c, q, 5) for (i, j, t), c in p.items()}


def slope(x, y):
    return (-y * pow(x, 3, 5)) % 5


def linear(x, y, b):
    return collect(list(y.items()) + [(idx, b * val) for idx, val in x.items()])


def chain(coords, operations, w):
    state = list(coords)
    ranks = [sum(head(p, w)[0] for p in state)]
    for dst, src, scale in operations:
        state[dst] = linear(state[src], state[dst], scale)
        ranks.append(sum(head(p, w)[0] for p in state))
    return state, ranks
# END CORE


def need(ok, text):
    if not ok:
        raise CheckError(text)


def exercise(ns):
    group, mul, power, lead = [ns[k] for k in ('collect', 'times', 'raised', 'head')]
    charted, tr, fr, ratio, ln, path = [ns[k] for k in ('chart', 'trace', 'twist', 'slope', 'linear', 'chain')]
    k, l = (1, 0, 1), (0, 1, 0)
    a = {k: 2, l: 3}
    need(group([(k, 2), (k, 3), (l, 3), (l, 4)]) == {l: 2}, 'coefficient cancellation')
    need(mul(a, a) == {(2, 0, 2): 4, (1, 1, 1): 2, (0, 2, 0): 4}, 'convolution')
    need(power(a, 0) == {(0, 0, 0): 1} and power(a, 5) == {(5, 0, 5): 2, (0, 5, 0): 3}, 'powers')
    w = (2, 3)
    p = {(3, 0, 0): 4, (0, 2, 0): 3, (1, 0, 0): 2}
    need(lead(p, w) == (6, 3, 0) and lead({}, w) is None, 'tie and empty')
    need(lead(mul(p, a), w) == (9, 3, 1), 'product of heads')
    need(lead(ln({(3, 0, 0): 1}, p, 1), w) == (6, 0, 2), 'same weight second monomial')
    need(lead(ln(p, p, 4), w) is None, 'complete cancellation')
    need(lead({l: 2, (2, 0, 0): 1}, (1, 4)) == (4, 0, 1), 'weight versus lex')
    area = 0
    for n in range(18):
        source = {(i, j, 0): 1 + (i + j) % 4 for i in range(n + 1) for j in range(n + 1) if 2 * i + 3 * j <= n}
        dest = charted(source, n, 0)
        shape = {(u, v, 0) for u in range(n + 1) for v in range(n + 1) if 2 * v <= n - u <= 3 * v}
        need(set(dest) == shape, 'exact image not rectangle')
        need(all(dest[u, v, 0] == source[u - n + 3 * v, n - u - 2 * v, 0] for u, v, _ in shape), 'inverse matrix')
        area += len(shape)
    for n in (6, 12, 17):
        source = {(i, j, (i + j) % 3): 1 + (2 * i + j) % 4 for i in range(n + 1) for j in range(n + 1) if 2 * i + 3 * j <= n}
        target = {}
        for (u, v, deg_t), a0 in charted(source, n, 0).items():
            for r in range(v + 1):
                key = u, r, deg_t + v - r
                target[key] = (target.get(key, 0) + a0 * comb(v, r)) % 5
        need(ns['translated'](source, n) == {k: x for k, x in target.items() if x}, 'translated cusp at formal t')
    cusp = {(0, 2, 0): 1, (3, 0, 0): 4}
    need(ns['translated'](cusp, 6) == group([((0, r, j - r), a * comb(j, r)) for j, a in [(2, 1), (3, 4)] for r in range(j + 1)]), 'binomial boundary')
    for q in (1, 5, 25, 125):
        raw = {(q * i + r, q * j + s, r + s): 1 + (i + j) % 4 for i, j in itertools.product(range(-2, 3), repeat=2) for r, s in {(q - 1, q - 1), (0, q - 1), (q - 1, 0)}}
        d = 23
        left = tr(charted(raw, q * d, 1), q)
        right = charted(tr(raw, q), d, 1)
        target = {(d - 2 * i - 3 * j - 6, i + j + 1, 2 * (q - 1)): 1 + (i + j) % 4 for i, j in itertools.product(range(-2, 3), repeat=2)}
        need(left == right == target, 'cleared Laurent top form')
        need(fr(a, q) == {(1, 0, q): 2, l: 3}, 'relative coefficient Frobenius')
    for q in (5, 25):
        f = {(0, 0, 1): 1, (1, 0, 0): 2}
        g = {(0, 0, 1): 3, (0, 1, 0): 1}
        v = {(q - 1, q - 1, 0): 2, (q, 2 * q - 1, 2): 1}
        need(tr(mul(v, power(f, q)), q) == mul(tr(v, q), fr(f, q)), 'root-free module law')
        need(tr(mul(mul(v, g), power(mul(f, g), q - 1)), q) == mul(tr(mul(v, power(f, q - 1)), q), fr(g, q)), 'change rational denominator')
    checks = 0
    for u, v in itertools.product(range(1, 5), repeat=2):
        e = (3, 1, 0)
        x = {e: u, k: 3}
        y = {e: v, l: 2}
        b = ratio(u, v)
        need((v + b * u) % 5 == 0, 'solve equal face')
        z = ln(x, y, b)
        need(z == {k: 3 * b % 5, l: 2}, 'actual corrected coordinate')
        result, ranks = path([x, y], [(1, 0, b)], w)
        need(result == [x, z] and ranks == [18, 12] and ranks[1] < ranks[0], 'actual first edge')
        checks += 1
    # Chain whose second step acts on the updated coordinate system.
    x, y, z = {(3, 0, 0): 1, k: 1}, {(3, 0, 0): 3, (2, 0, 0): 1}, {(2, 0, 0): 1, l: 1}
    result, ranks = path([x, y, z], [(1, 0, 2), (1, 2, 4)], w)
    need(ranks == [16, 14, 13] and result[1] == {k: 2, l: 4}, 'two-step descent')
    return {'regions': 18, 'lattice_points': area, 'formal_t': True, 'leading_ratios': checks, 'path': ranks, 'q': [1, 5, 25, 125]}


MUTATIONS = {
    'collect': [('0) + value', '0) - value'), ('out.items() if v', 'out.items() if not v')],
    'times': [('x + y for x, y', 'x - y for x, y'), ('a * b) for i, a', 'a + b) for i, a')],
    'raised': [('in range(n):', 'in range(n + 1):'), ('0, 0, 0): 1', '0, 0, 0): 2')],
    'head': [('j * w[1]', 'j * w[0]'), ('w[1], i, j)', 'w[1], j, i)')],
    'chart': [('d - 2 * i - 3 * j', 'd - 3 * i - 2 * j'), ('- 6 * form', '- 5 * form')],
    'translated': [('1}, i + j)', '1}, i + 2 * j)'), ('u, k + h), value', 'u, k - h), value')],
    'trace': [('(i + 1) % q', '(i + 2) % q'), ('i // q, j // q', 'i // q, j % q')],
    'twist': [('i, j, q * t', 'i, j, t'), ('pow(c, q, 5)', 'pow(c, 2 * q, 5)')],
    'slope': [('-y * pow', 'y * pow'), ('pow(x, 3, 5)', 'pow(x, 2, 5)')],
    'linear': [('idx, b * val', 'idx, b + val'), ('list(y.items())', 'list(x.items())')],
    'chain': [('state[src], state[dst]', 'state[dst], state[src]'), ('ranks.append(sum(', 'ranks.append(1 + sum(')],
}


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw = Path(__file__).read_bytes().decode("utf-8")
    core = raw.split("# BEGIN " + "CORE\n")[1].split("# END " + "CORE\n")[0]
    nodes = ast.parse(core, feature_version=(3, 9)).body
    need(all(isinstance(n, ast.FunctionDef) for n in nodes), "unexpected kernel member")
    need({n.name for n in nodes} == set(MUTATIONS), "kernel functions")
    ns = {}
    exec(compile(core, "<kernel>", "exec"), ns)
    result = exercise(ns)
    killed = 0
    for n in nodes:
        body = ast.get_source_segment(core, n)
        rules = MUTATIONS[n.name]
        need(len(set(rules)) >= 2, "mutation floor")
        for old, new in rules:
            need(core.count(old) == 1 and body.count(old) == 1, "ambiguous mutation: " + old)
            variant = {}
            exec(compile(core.replace(old, new), "<variant>", "exec"), variant)
            try:
                exercise(variant)
            except CheckError:
                killed += 1
            else:
                raise CheckError("survivor: " + old)
    result.update(functions=len(nodes), mutants=killed)
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
