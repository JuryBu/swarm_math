import ast
import json
import sys
from itertools import product
from pathlib import Path


class CheckError(RuntimeError):
    pass


def reduce_rows(rows):
    mat = [list(row) for row in rows]
    ops = []
    for j in range(3):
        guard = (1 - pow(mat[j][j], 4, 5)) % 5
        for k in range(j + 1, 3):
            coeff = guard
            guard = guard * (1 - pow(mat[k][j], 4, 5)) % 5
            mat[j] = [(x + coeff * y) % 5 for x, y in zip(mat[j], mat[k])]
            ops.append((j, 1, k, coeff))
        if mat[j][j] == 0:
            return None, []
        inv = pow(mat[j][j], 3, 5)
        mat[j] = [(inv * x) % 5 for x in mat[j]]
        ops.append((j, inv, None, 0))
        for k in range(3):
            if k != j:
                factor = (-mat[k][j]) % 5
                mat[k] = [(x + factor * y) % 5 for x, y in zip(mat[k], mat[j])]
                ops.append((k, 1, j, factor))
    return mat, ops


def head_term(axis, i, j):
    heads = [(2, 0, 3), (1, 0, 2), (0, 0, 1)]
    p, q = [heads[t] for t in range(3) if t != axis]
    return tuple(i * x + j * y for x, y in zip(p, q))


def dense_form(a, b, row):
    answer = 0
    for k, c in enumerate(row):
        answer += c * pow(a, len(row) - 1 - k, 5) * pow(b, k, 5)
    return answer % 5


def quotient(lam, row):
    partial = 0
    out = []
    for c in reversed(row):
        partial = (c + lam * partial) % 5
        out.append(partial)
    return list(reversed(out[:-1])), partial


PRODUCTION = ('reduce_rows', 'head_term', 'dense_form', 'quotient')
MUTATIONS = {
    'reduce_rows': [('pow(mat[j][j], 3, 5)', 'pow(mat[j][j], 4, 5)'), ('(-mat[k][j]) % 5', '(mat[k][j]) % 5')],
    'head_term': [('t != axis', 't != (axis + 1) % 3'), ('i * x + j * y', 'j * x + i * y')],
    'dense_form': [('pow(b, k, 5)', 'pow(b, k + 1, 5)'), ('return answer % 5', 'return (answer + 1) % 5')],
    'quotient': [('c + lam * partial', 'c - lam * partial'), ('out[:-1]', 'out[1:]')],
}


def check(space):
    red, head, form, quo = [space[name] for name in PRODUCTION]
    identity = [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    count = 0
    for vals in product((0, 1, 2), repeat=9):
        a, b, c, d, e, f, g, h, i = vals
        det = (a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)) % 5
        rows = [list(vals[j:j + 3]) for j in (0, 3, 6)]
        mat, ops = red(rows)
        if (mat is None) != (det == 0) or (det and mat != identity):
            raise CheckError('row reduction')
        if det:
            count += 1
            for j, scale, k, factor in reversed(ops):
                src = [0, 0, 0] if k is None else mat[k]
                mat[j] = [(u - factor * v) * pow(scale, 3, 5) % 5 for u, v in zip(mat[j], src)]
            if mat != rows:
                raise CheckError('inverse word')
    for t in range(3):
        seen = set()
        for i, j in product(range(13), repeat=2):
            v = head(t, i, j)
            exp = ((i, 0, 2 * i + j), (2 * i, 0, 3 * i + j), (2 * i + j, 0, 3 * i + 2 * j))[t]
            if v != exp or v in seen:
                raise CheckError('side exponents')
            seen.add(v)
            goal = ((2, 0, 3), (1, 0, 2), (0, 0, 1))[t]
            if sum(v) <= sum(goal) and (sum(v), v) >= (sum(goal), goal):
                raise CheckError('equal degree intrusion')
    for data in product(range(5), repeat=3):
        for a, b, lam in product(range(5), repeat=3):
            q, rem = quo(lam, data)
            exact = (data[0] * a * a + data[1] * a * b + data[2] * b * b) % 5
            if form(a, b, data) != exact or exact != (rem * a * a + (b - lam * a) * form(a, b, q)) % 5:
                raise CheckError('homogeneous division')
    return count


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    source = Path(__file__).read_text(encoding='utf-8')
    tree = ast.parse(source)
    functions = {n.name: n for n in tree.body if isinstance(n, ast.FunctionDef)}
    total = check(globals())
    killed = 0
    for name in PRODUCTION:
        body = ast.get_source_segment(source, functions[name])
        for anchor, replacement in MUTATIONS[name]:
            if body.count(anchor) != 1:
                raise CheckError('nonunique anchor')
            env = dict(globals())
            exec(compile(body.replace(anchor, replacement), '<mutation>', 'exec'), env)
            try:
                check(env)
            except CheckError:
                killed += 1
            else:
                raise CheckError('survived')
    print(json.dumps(dict(functions=len(PRODUCTION), mutants=killed, matrices=19683,
                          invertible=total, side_pairs=507, divisions=15625), sort_keys=True))


if __name__ == '__main__':
    main()
