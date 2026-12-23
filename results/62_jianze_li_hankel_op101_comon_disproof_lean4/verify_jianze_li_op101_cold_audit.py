"""Independent, all-integer audit.  Run with Python 3.9 -B -S, also with -O."""
import ast
import inspect
import sys
from collections import deque
from itertools import combinations, product
from math import gcd, prod
from pathlib import Path


class CheckError(Exception):
    pass


# Production kernels. The remainder of this file is test instrumentation.
def rank_int(rows):
    a = [list(r) for r in rows]
    lead = 0
    for j in range(len(a[0])):
        hit = next((i for i in range(lead, len(a)) if a[i][j]), None)
        if hit is None:
            continue
        a[lead], a[hit] = a[hit], a[lead]
        for i in range(lead + 1, len(a)):
            b = a[i][j]
            if b:
                v = [a[lead][j] * u - b * w for u, w in zip(a[i], a[lead])]
                common = gcd(*v) or 1
                a[i] = [x // common for x in v]
        lead += 1
    return lead


def dual_weights(nodes, degree):
    # Transposed Newton interpolation. Solve against N_j, not monomials.
    # A Vandermonde determinant clears all denominators (integer adjugate).
    den = prod(v - u for u, v in combinations(nodes, 2))
    poly = [1]
    dual = []
    for x in nodes:
        dual.append(poly[degree] if degree < len(poly) else 0)
        poly = [y - x * z for y, z in zip([0] + poly, poly + [0])]
    w = [0] * len(nodes)
    for j in reversed(range(len(nodes))):
        rem = den * dual[j]
        for h in range(j + 1, len(nodes)):
            rem -= w[h] * prod(nodes[h] - x for x in nodes[:j])
        diag = prod(nodes[j] - x for x in nodes[:j])
        w[j], extra = divmod(rem, diag)
        if extra:
            raise CheckError("nonintegral scaled Newton solve")
    return den, w


def cp_value(idx, vectors, tails):
    return sum(prod(v[a] for a in idx[:5]) * w[idx[5]]
               for v, w in zip(vectors, tails))


def signed_value(idx, vectors, weights):
    return sum(s * prod(v[a] for a in idx)
               for s, v in zip(weights, vectors))


def flatten(block, split):
    a = list(product(range(4), repeat=split))
    b = list(product(range(4), repeat=6 - split))
    return [[block[i + j] for j in b] for i in a]


def contract(block, coeff):
    pairs = list(product(range(4), repeat=2))
    triples = list(product(range(4), repeat=3))
    return [[sum(c * block[(i,) + row + col] for i, c in enumerate(coeff))
             for col in triples] for row in pairs]


def apolar_window(d):
    return [[int(i + j == 9) for j in range(d + 1)] for i in range(19 - d)]


def defect(v):
    a, b, c, d = v
    return (a*c - b*b, a*d - b*c, b*d - c*c)


def steps(idx):
    # Directed balancing, together with bidirectional adjacent permutations.
    # Reversals of transfers included for BFS from any one vertex.
    out = set()
    for i in range(5):
        v = list(idx)
        v[i], v[i + 1] = v[i + 1], v[i]
        out.add(tuple(v))
    for left, right in (((0, 2), (1, 1)), ((0, 3), (1, 2)),
                        ((1, 3), (2, 2))):
        for old, new in ((left, right), (right, left)):
            if idx[:2] == old:
                out.add(new + idx[2:])
    return out


def budget(p, r, t, u, w):
    # Return budget and necessary feasibility constraints from the proof.
    cost = p + 3*r + 8*t + 13*u + 18*w
    feasible = True
    if w == 0 and u == 0:
        feasible = p + r + 7*t >= 18
    if w == 0 and u == 1 and t == 0:
        feasible = p + r >= 7
    return cost, feasible


def boundary_witness():
    # Coefficients in z=t^2; multiply P(z) by B*z+A.
    p = [1]
    for j in range(1, 8):
        p = [a - j*j*b for a, b in zip([0] + p, p + [0])]
    b, a = -p[4], p[3]
    g = gcd(a, b)
    a, b = a // g, b // g
    return (a, b, [b*x + a*y for x, y in zip([0] + p, p + [0])])


def audit():
    V = list(product(range(4), repeat=6))
    H = {i: int(sum(i) == 9) for i in V}
    check(len(H) == 4096 and sum(H.values()) == 580, "central block")
    cp = tuple(range(16))
    sym = tuple(i for i in range(-9, 10) if i != 0)
    uc = [(1, i, i*i, i*i*i) for i in cp]
    us = [(1, i, i*i, i*i*i) for i in sym]
    cw = [dual_weights(cp, d) for d in (9, 8, 7, 6)]
    den = cw[0][0]
    check(all(d == den for d, v in cw), "common denominator")
    tails = list(zip(*(v for d, v in cw)))
    check(len(tails) == 16 and all(any(w) for w in tails), "all CP terms present")
    swden, sw = dual_weights(sym, 9)
    check(len(sw) == 18 and all(sw) and min(sw) < 0 < max(sw), "signed nodes")
    for d in range(19):
        check(sum(s*t**d for t, s in zip(sym, sw)) == swden*int(d == 9), "signed moments")
    for idx in V:
        check(cp_value(idx, uc, tails) == den*H[idx], "CP entry")
        check(signed_value(idx, us, sw) == swden*H[idx], "signed entry")
    check([rank_int(flatten(H, d)) for d in (1, 2, 3)] == [4, 7, 10], "raw flattenings")
    for ell in product((-1, 0, 1), repeat=4):
        if any(ell):
            check(rank_int(contract(H, ell)) == 7, "raw contraction rank")
    for d in range(1, 19):
        a = apolar_window(d)
        forbidden = set(range(max(0, d-9), min(9, d)+1))
        pivots = {j for j in range(d+1) if any(row[j] for row in a)}
        check(pivots == forbidden and rank_int(a) == len(forbidden), "apolar kernel")
    a, b, tight = boundary_witness()
    fixture('boundary_witness', boundary_witness)
    check(gcd(a, b) == 1 and tight[0] and tight[8], "degree and endpoints")
    for w in us + [(0, 0, 0, 1)]:
        check(not any(defect(w)), "finite and infinite node")
    off = [(1, 0, 1, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 1, 0, 1)]
    check(rank_int(off) == rank_int([[x*m for x in v for m in defect(v)] for v in off]) == 4, "defect independence")
    remain = set(V)
    layers = []
    for seed in V:
        if seed not in remain:
            continue
        q = deque([seed])
        remain.remove(seed)
        size = 0
        while q:
            i = q.popleft()
            size += 1
            for j in steps(i):
                check(sum(j) == sum(seed) and j in H, "invalid graph edge")
                if j in remain:
                    q.append(j)
                    remain.remove(j)
        layers.append((sum(seed), size))
    expected = [(d, sum(sum(i) == d for i in V)) for d in range(19)]
    check(sorted(layers) == expected, "fixed-sum graph components")
    check(rank_int([[x**j for j in range(7)] for x in range(7)]) == 7, "binary signed spanning set")
    tested = 0
    feasible = []
    for p, r, t, u, w in product(range(19), range(7), range(3), range(2), range(2)):
        cost, possible = budget(p, r, t, u, w)
        if cost <= 18:
            tested += 1
            if possible:
                feasible.append((cost, p, r, t, u, w))
    check(sorted(feasible) == [(18, 0, 0, 0, 0, 1), (18, 18, 0, 0, 0, 0)], "entire cheap-profile simplex")
    for n in range(2, 7):
        for dims in product(range(1, 5), repeat=n):
            excess = 5*sum(dims)-4-sum(5*e-2 for e in dims)
            check(excess == 2*(n-2), "mixed allocation identity")
    return a, b, tested


# QA code: reference fixtures, negative controls, mutation driver and CLI.
def check(test, label):
    if not test:
        raise CheckError(label)


def fixture(name, f):
    if name == 'rank_int':
        for a, n in (([[0, 0]], 0), ([[0, 3], [0, 9]], 1),
                     ([[0, 1, 2], [2, 1, 0], [2, 2, 2]], 2)):
            check(f(a) == n, name)
    elif name == 'dual_weights':
        for k in (0, 1, 2):
            den, w = f((-3, 1, 4), k)
            check(den == 84, name)
            check([sum(c*x**j for c, x in zip(w, (-3, 1, 4)))
                   for j in range(3)] == [den*int(i == k) for i in range(3)], name)
    elif name == 'cp_value':
        check(f((0, 1, 1, 0, 1, 0), [(2, 3)], [(5, 7)]) == 540, name)
    elif name == 'signed_value':
        check(f((1, 0, 0, 1, 0, 1), [(2, 3), (1, 2)], [3, -2]) == 632, name)
    elif name == 'flatten':
        b = {v: sum(x * (i+1) for i, x in enumerate(v)) for v in product(range(4), repeat=6)}
        z = f(b, 2)
        check(len(z) == 16 and len(z[0]) == 256 and z[1][0] == 2 and z[0][1] == 6, name)
    elif name == 'contract':
        b = {v: sum(x * (i+1) for i, x in enumerate(v)) for v in product(range(4), repeat=6)}
        z = f(b, (0, 0, 0, 2))
        check(len(z) == 16 and len(z[0]) == 64 and z[1][0] == 12 and z[0][1] == 18, name)
    elif name == 'apolar_window':
        z = f(1)
        check(len(z) == 18 and len(z[0]) == 2 and z[9] == [1, 0] and z[8] == [0, 1], name)
    elif name == 'defect':
        check(f((1, 2, 5, 9)) == (1, -1, -7), name)
    elif name == 'steps':
        i = (0, 3, 1, 3, 2, 0)
        check((1, 2, 1, 3, 2, 0) in f(i) and (0, 3, 1, 3, 0, 2) in f(i), name)
    elif name == 'budget':
        check(f(6, 0, 0, 1, 0) == (19, False), name)
        check(f(0, 1, 0, 0, 1) == (21, True), name)
        check(f(11, 0, 1, 0, 0) == (19, True), name)
    elif name == 'boundary_witness':
        a, b, h = f()
        check(a > 0 and b > 0 and len(h) == 9 and h[4] == 0, name)
        check(all(sum(c*(x*x)**j for j, c in enumerate(h)) == 0 for x in range(1, 8)), name)
    elif name == 'audit':
        check(f() == (17311, 1340, 109), name)
    else:
        raise CheckError("missing fixture " + name)


# Only changed executable source in the named production function is compiled.
# Each anchor must occur exactly once in the production region and belong to
# the specified function. A crash other than CheckError fails the whole run.
MUT = {
    'audit': (
        ('for se' 'ed in V:', 'for seed in V[1:]:'),
        ('cost <' '= 18:', 'cost < 18:'),
    ),
    'rank_int': (
        ('retur' 'n lead', 'return ' 'lead + 1'),
        ('* u -' ' b * w', '* u +' ' b * w'),
    ),
    'dual_weights': (
        ('rem -' '= w[h]', 'rem +' '= w[h]'),
        ('[y - ' 'x * z', '[y + ' 'x * z'),
    ),
    'cp_value': (
        ('in id' 'x[:5]', 'in id' 'x[:4]'),
        ('w[id' 'x[5]]', 'w[id' 'x[4]]'),
    ),
    'signed_value': (
        ('sum(s ' '* prod', 'sum(abs(' 's) * prod'),
        ('in i' 'dx)\n', 'in idx' '[1:])\n'),
    ),
    'flatten': (
        ('for j in b]' ' for i in a', 'for j in b[1:' ']] for i in a'),
        ('block[' 'i + j]', 'block[' 'j + i]'),
    ),
    'contract': (
        ('c * blo' 'ck[(i,)', 'abs(c + 1) ' '* block[(i,)'),
        ('(i,) + r' 'ow + col', '(i,) + c' 'ol + row'),
    ),
    'apolar_window': (
        ('i + j' ' == 9', 'i + j' ' == 8'),
        ('in range' '(19 - d)', 'in range' '(18 - d)'),
    ),
    'defect': (
        ('a*c ' '- b*b', 'a*c ' '+ b*b'),
        ('b*d ' '- c*c', 'b*d ' '+ c*c'),
    ),
    'steps': (
        ('for i in ' 'range(5):', 'for i in ' 'range(4):'),
        ('((0, 3),' ' (1, 2))', '((0, 3),' ' (2, 1))'),
    ),
    'budget': (
        ('13*u ' '+ 18*w', '12*u ' '+ 18*w'),
        ('p + r' ' >= 7', 'p + r' ' >= 6'),
    ),
    'boundary_witness': (
        ('for j in r' 'ange(1, 8):', 'for j in r' 'ange(1, 7):'),
        ('-p[4]' ', p[3]', '-p[4]' ', p[2]'),
    ),
}


def mutation_test():
    block = inspect.getsource(sys.modules[__name__])
    start = block.index('def rank_int(')
    stop = block.index('# QA code:')
    kernels = block[start:stop]
    defined = {n.name for n in ast.parse(kernels).body if isinstance(n, ast.FunctionDef)}
    check(defined == set(MUT), "production inventory")
    nkill = 0
    for name, edits in MUT.items():
        src = inspect.getsource(globals()[name])
        fixture(name, globals()[name])
        check(len(set(edits)) >= 2, "distinct edits")
        for anchor, repl in edits:
            check(block.count(anchor) == 1 and src.count(anchor) == 1 and anchor != repl, "anchor " + name)
            env = dict(globals())
            exec(compile(src.replace(anchor, repl), '<mutant>', 'exec'), env)
            try:
                fixture(name, env[name])
            except CheckError:
                nkill += 1
            else:
                raise CheckError("surviving mutant " + name + ": " + anchor)
    return len(defined), nkill


def static_checks():
    raw = Path(__file__).read_bytes()
    check(b'\r' not in raw and raw.endswith(b'\n'), "source LF")
    tree = ast.parse(raw)
    for n in ast.walk(tree):
        check(not isinstance(n, (ast.Assert, ast.Div)), "forbidden statement or division")
        if isinstance(n, ast.Constant):
            check(type(n.value).__name__ not in ('float', 'complex'), "forbidden numeric literal")
        if isinstance(n, ast.Name):
            check(n.id not in ('float', 'complex', 'pow'), "forbidden numeric call")
        if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Pow):
            check(isinstance(n.right, ast.Name) and n.right.id in ('j', 'd'), "unvalidated exponent")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    static_checks()
    a, b, tested = audit()
    n, k = mutation_test()
    print("ordered_components=4096 support=580 cp16=4096 signed18=4096 signed_moments=19")
    print("raw_flatten=4,7,10 nonzero_contractions=80 ranks=7 apolar_degrees=1..18 layers=19")
    print("tight16_mu=%d:%d binary_dimension=7 cheap_profiles=%d min_cost=18" % (a, b, tested))
    print("production=%d mutants_CheckError=%d PASS" % (n, k))


if __name__ == '__main__':
    main()
