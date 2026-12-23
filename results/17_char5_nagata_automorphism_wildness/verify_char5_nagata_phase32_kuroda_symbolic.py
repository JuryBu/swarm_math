"""Independent exact finite checks. Finite evaluations are not a universal exclusion proof."""
import ast
import json
import sys
import tempfile
from itertools import product
from pathlib import Path


class CheckError(RuntimeError):
    pass


def blocked(word):
    a, b, c, d, e = word
    mid = word[1:4]
    old = 'z' not in mid or (a != 'z' and a not in mid) or (e != 'z' and e not in mid) or not set('xy') <= set(word[:4])
    return old or word.count('z') <= 1 or (not set('xy') <= set(word[:3]) and 'z' not in word[3:])


def execute(word, x, y, z):
    rows = [x, y]
    for i, u, terms in word:
        p = sum(c * pow(rows[1-i], a, 5) * pow(z, b, 5) for a, b, c in terms)
        rows[i] = (u * rows[i] + p) % 5
    return tuple(rows)


def freeze(word):
    return tuple((i, u, tuple(t for t in terms if t[1] == 0)) for i, u, terms in word)


def reverse(word):
    out = []
    for i, u, terms in reversed(word):
        k = pow(u, 3, 5)
        out.append((i, k, tuple((a, b, -k*c % 5) for a, b, c in terms)))
    return tuple(out)


def multiply(p, q):
    out = [0] * (len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            out[i+j] = (out[i+j]+a*b) % 5
    return tuple(out)


def compose(p, q, mul):
    out = (p[-1],)
    for c in reversed(p[:-1]):
        out = mul(out, q)
        out = ((out[0]+c) % 5,) + out[1:]
    return out


MUTATIONS = {
    'blocked': [("word.count('z') <= 1", "word.count('z') <= 0"), ("'z' not in word[3:]", "'z' in word[3:]")],
    'execute': [('rows[1-i]', 'rows[i]'), ('u * rows[i] + p', 'u * rows[i] - p')],
    'freeze': [('t[1] == 0', 't[1] != 0'), ('(i, u, tuple', '(1-i, u, tuple')],
    'reverse': [('reversed(word)', 'word'), ('-k*c % 5', 'k*c % 5')],
    'multiply': [('out[i+j]+a*b', 'out[i+j]-a*b'), ('out[i+j] =', 'out[j] =')],
    'compose': [('reversed(p[:-1])', 'p[:-1]'), ('out[0]+c', 'out[0]-c')],
}


def checks(env):
    mark, run, zero, undo, mul, sub = (env[k] for k in MUTATIONS)
    open_words = set('xyzxz xzxyz xzyxz yxzyz yzxyz yzyxz zxyzx zxyzy zyxzx zyxzy zxzyz zyzxz'.split())
    stats = [[0, 0] for _ in range(4)]
    for v in product('xyz', repeat=5):
        w = ''.join(v)
        if any(a == b for a, b in zip(w, w[1:])):
            continue
        if bool(mark(w)) == (w in open_words):
            raise CheckError('axis frontier')
        stats[w.count('z')][not mark(w)] += 1
    if stats != [[2, 0], [16, 0], [16, 10], [2, 2]]:
        raise CheckError('z classes')
    frames = 0
    for n in (0, 1, 2, 5, 17, 34):
        w = tuple((j % 2, 1+j % 4, ((j % 4+1, 0, 1+j % 3), (0, 1+j % 3, 2), (2, 1, j+1))) for j in range(n))
        for x, y, z in product(range(5), repeat=3):
            rows = [x, y]
            for j in range(n):
                i = j % 2
                b = rows[1-i]
                rows[i] = ((1+j % 4)*rows[i]+(1+j % 3)*b**(j % 4+1)+2*z**(1+j % 3)+(j+1)*b*b*z) % 5
            if run(w, x, y, z) != tuple(rows) or run(undo(w), *rows, z) != (x, y):
                raise CheckError('horizontal action and inversion')
            u, v = run(zero(w), x, y, z)
            if (u, v) != run(w, x, y, 0) or run(zero(undo(w)), u, v, z) != (x, y):
                raise CheckError('forward and inverse fiber')
            xx = (u + 2*v**3) % 5
            if run(undo(w), (xx-2*v**3) % 5, v, 0) != (x, y):
                raise CheckError('fiber preimage')
            frames += 1
    polys = [(a,) for a in range(1, 5)] + [p for n in (2, 3) for p in product(range(5), repeat=n) if p[-1]]
    pair_count = 0
    for p, q in product(polys, repeat=2):
        pq = tuple(sum(a*b for i, a in enumerate(p) for j, b in enumerate(q) if i+j == k) % 5 for k in range(len(p)+len(q)-1))
        if mul(p, q) != pq:
            raise CheckError('coefficient convolution')
        got = sub(p, q, mul)
        want = [0] * ((len(p)-1)*(len(q)-1)+1)
        for i, a in enumerate(p):
            for idx in product(range(len(q)), repeat=i):
                b = a
                for k in idx:
                    b *= q[k]
                want[sum(idx)] += b
        if got != tuple(c % 5 for c in want):
            raise CheckError('formal composition')
        if got == (0, 1) and (len(p) != 2 or len(q) != 2 or p[1]*q[1] % 5 != 1):
            raise CheckError('univariate unit slope')
        pair_count += 1
    return {'frontier': stats, 'fiber_frames': frames, 'formal_pairs': pair_count}


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    if sys.version_info[:2] < (3, 9):
        raise CheckError('Python 3.9+ required')
    src = Path(__file__).read_text(encoding='ascii')
    nodes = {n.name: n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef)}
    if set(nodes) != set(MUTATIONS) | {'main', 'checks'}:
        raise CheckError('production inventory')
    result = checks(globals())
    kills = 0
    with tempfile.TemporaryDirectory() as tmp:
        probe = Path(tmp, 'probe.py')
        for name, edits in MUTATIONS.items():
            body = ast.get_source_segment(src, nodes[name])
            for a, b in edits:
                if body.count(a) != 1:
                    raise CheckError('mutation anchor')
                probe.write_bytes(body.replace(a, b).encode('ascii'))
                env = dict(globals())
                exec(compile(probe.read_bytes(), str(probe), 'exec'), env)
                try:
                    checks(env)
                except CheckError:
                    kills += 1
                else:
                    raise CheckError('escaped control: ' + name)
    result.update(production=len(MUTATIONS), killed=kills)
    print(json.dumps(result, sort_keys=True))


if __name__ == '__main__':
    main()
