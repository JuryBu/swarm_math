"""Independent finite sparse-polynomial checks over F5[t]."""
import ast
import itertools
import json
import sys
from pathlib import Path


class CheckError(RuntimeError):
    pass


def need(condition, label):
    if not condition:
        raise CheckError(label)


# BEGIN CORE
def collect(pairs):
    out = {}
    for key, value in pairs:
        out[key] = (out.get(key, 0) + value) % 5
    return {i: c for i, c in out.items() if c}


def product(f, g):
    return collect((tuple(a + b for a, b in zip(i, j)), u * v) for i, u in f.items() for j, v in g.items())


def power(f, n):
    out = {(0, 0, 0, 0): 1}
    for _ in range(n):
        out = product(out, f)
    return out


def face(f, w, d):
    return {i: c for i, c in f.items() if i[0] * w[0] + i[1] * w[1] + i[2] * w[2] == d}


def proportional(x, y):
    if not x:
        return [] if y else list(range(5))
    k = min(x)
    b = -y.get(k, 0) * pow(x[k], 3, 5) % 5
    return [b] if all((y.get(j, 0) + b * x.get(j, 0)) % 5 == 0 for j in set(x) | set(y)) else []


def blocks(f):
    out = {}
    for (x, y, z, t), c in f.items():
        out.setdefault((x % 5, y % 5), {})[x // 5, y // 5, z, t] = c
    return out


def chart_trace(f, q, d):
    out = {}
    for (x, y, z, t), c in f.items():
        u, v = q * d - 2 * x - 3 * y - 6, x + y + 1
        if (u + 1) % q == 0 and (v + 1) % q == 0:
            out[u // q, v // q, z, t] = c
    return out


def word(frame, moves, w):
    state = list(frame)
    ranks = []
    for step in range(len(moves) + 1):
        ranks.append(sum(max((sum(a * b for a, b in zip(i, w)) for i in f), default=0) for f in state))
        if step != len(moves):
            dst, src, n, b = moves[step]
            extra = power(state[src], n)
            state[dst] = collect(list(state[dst].items()) + [(i, b * c) for i, c in extra.items()])
    return ranks, state
# END CORE


def exercise(ns):
    group, mul, pw = (ns[k] for k in ('collect', 'product', 'power'))
    layer, fit, project, trace, run = (ns[k] for k in ('face', 'proportional', 'blocks', 'chart_trace', 'word'))
    X, Y, Z, T = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    zero = (0, 0, 0, 0)
    a = group([(X, 2), (Y, 3), (X, 4), (Z, 5)])
    need(a == {X: 1, Y: 3}, 'collection')
    need(mul(a, {T: 2}) == {(1, 0, 0, 1): 2, (0, 1, 0, 1): 1}, 'convolution')
    need(pw(a, 0) == {zero: 1} and pw(a, 2) == {(2, 0, 0, 0): 1, (1, 1, 0, 0): 1, (0, 2, 0, 0): 4}, 'powers')
    cases = 0
    ids = [(2, 0, 0, 0), (0, 2, 0, 0)]
    for x1, x2, y1, y2 in itertools.product(range(5), repeat=4):
        x = dict(zip(ids, (x1, x2)))
        y = dict(zip(ids, (y1, y2)))
        x[X], y[Y] = 2, 3
        expected = [b for b in range(5) if (y1 + b * x1) % 5 == (y2 + b * x2) % 5 == 0]
        xx, yy = [layer({i: v for i, v in f.items() if v}, (1, 1, 1), 2) for f in (x, y)]
        need(fit(xx, yy) == expected, 'all vector pairs, including zero')
        cases += 1
    need(layer({X: 3, Y: 1, Z: 2, (0, 0, 0, 9): 1}, (1, 3, 4), 4) == {Z: 2}, 'row not lex or t-degree')
    need(layer({X: 3, Y: 1, Z: 2}, (1, 3, 4), 3) == {Y: 1}, 'middle weight')
    f = {X: 2, (0, 1, 0, 1): 3, Z: 4}
    five = pw(f, 5)
    target = {(5, 0, 0, 0): 2, (0, 5, 0, 5): 3, (0, 0, 5, 0): 4}
    need(five == target, 'formal fifth-power coefficients')
    all_blocks = {(5 + i, 10 + j, i + j, i): 1 + (i + j) % 4 for i in range(5) for j in range(5)}
    need(project(all_blocks) == {(i, j): {(1, 2, i + j, i): 1 + (i + j) % 4} for i in range(5) for j in range(5)}, '25 separate residues')
    need(project(five) == {(0, 0): {(1, 0, 0, 0): 2, (0, 1, 0, 5): 3, (0, 0, 5, 0): 4}}, 'zero residue')
    fbad = {(5, 0, 0, 0): 2, (0, 5, 0, 1): 3}
    need(not fit(layer(five, (1, 1, 1), 5), fbad), 'formal t is not t^5')
    tf = {(5, 0, 0, 1): 2, (0, 5, 0, 1): 2}
    need(mul({T: 2}, pw({X: 1, Y: 1}, 5)) == tf, 'a nonfifth scalar alone is not an obstruction')
    traced = 0
    for q in (1, 5, 25):
        for m in (2, 3, 4, 6, 7):
            n, r = divmod(q - 1, m)
            edge = pw({(m, 0, 0, 1): 2, (m + 1, 0, 0, 0): 1}, n)
            raw = {(i + r, q - 1, z, t): v for (i, _, z, t), v in edge.items()}
            raw[q - 1, q, 0, 9] = 4
            expected = {}
            for (i, j, z, t), v in raw.items():
                if i % q == j % q == q - 1:
                    s, h = i // q, j // q
                    expected[13 - 2 * s - 3 * h - 6, s + h + 1, z, t] = v
            result = trace(raw, q, 13)
            need(result == expected and result.get((7, 1, 0, n)) == pow(2, n, 5), 'cleared chart boundary')
            traced += 1
    # Generate a tame frame by reversing two actual alternating elementary shears.
    x = group([(X, 1), ((0, 0, 2, 0), 1)])
    y = group([(Y, 1)] + list(pw(x, 2).items()))
    ranks, end = run([x, y, {Z: 1}], [(1, 0, 2, 4), (0, 2, 2, 4)], (1, 1, 1))
    need(ranks == [7, 4, 3] and end == [{X: 1}, {Y: 1}, {Z: 1}], 'actual terminating word')
    blocked, _ = run([x, y, {Z: 1}], [(1, 0, 2, 4), (0, 1, 2, 4)], (1, 1, 1))
    need(blocked == [7, 4, 4], 'second remainder')
    return dict(face_pairs=cases, blocks=25, traced=traced, descending=ranks, blocked=blocked)


MUTANTS = {
    'collect': [('0) + value', '0) - value'), ('out.items() if c', 'out.items() if not c')],
    'product': [('a + b for a', 'a - b for a'), ('u * v) for i', 'u + v) for i')],
    'power': [('0, 0): 1', '0, 0): 2'), ('range(n):', 'range(n + 1):')],
    'face': [('i[1] * w[1]', 'i[1] * w[0]'), ('i[2] * w[2] == d', 'i[2] * w[0] == d')],
    'proportional': [('-y.get(k, 0)', 'y.get(k, 0)'), ('pow(x[k], 3, 5)', 'pow(x[k], 2, 5)')],
    'blocks': [('(x % 5, y % 5)', '(y % 5, x % 5)'), ('x // 5, y // 5', 'x // 5, y % 5')],
    'chart_trace': [('- 3 * y - 6', '- 3 * y - 5'), ('(v + 1) % q', '(v - 1) % q')],
    'word': [('power(state[src], n)', 'power(state[dst], n)'), ('(i, b * c)', '(i, b + c)')],
}


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    source = Path(__file__).read_bytes().decode("ascii")
    core = source.split("# BEGIN " + "CORE\n")[1].split("# END " + "CORE\n")[0]
    nodes = ast.parse(core, feature_version=(3, 9)).body
    need(all(isinstance(n, ast.FunctionDef) for n in nodes) and {n.name for n in nodes} == set(MUTANTS), "AST coverage")
    ns = {}
    exec(compile(core, "<kernel>", "exec"), ns)
    result = exercise(ns)
    killed = 0
    for n in nodes:
        rules = MUTANTS[n.name]
        body = ast.get_source_segment(core, n)
        need(len({old for old, new in rules}) >= 2, "anchors")
        for old, new in rules:
            need(core.count(old) == 1 and body.count(old) == 1, "site: " + old)
            tmp = {}
            exec(compile(core.replace(old, new), "<variant>", "exec"), tmp)
            try:
                exercise(tmp)
            except CheckError:
                killed += 1
            else:
                raise CheckError("survivor: " + old)
    result.update(functions=len(nodes), mutants=killed)
    print(json.dumps(result, sort_keys=True))


if __name__ == "__main__":
    main()
