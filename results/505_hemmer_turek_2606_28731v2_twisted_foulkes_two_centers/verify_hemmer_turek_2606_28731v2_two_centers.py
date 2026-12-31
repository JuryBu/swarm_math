import ast
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict, deque
from functools import lru_cache
from pathlib import Path


def need(test, reason):
    if not test:
        raise ValueError("FAIL: " + reason)


def parts(n, top=None):
    if not n:
        yield ()
        return
    for a in range(min(n, n if top is None else top), 0, -1):
        for tail in parts(n - a, a):
            yield (a,) + tail


def key(lam, p):
    tau = [0] * p
    odd = [0] * p
    for i, a in enumerate(lam, 1):
        for j in range(1, a + 1):
            tau[(j - i) % p] += 1
        if a % 2:
            odd[(a - i) % p] += 1
    return tuple(tau), tuple(odd)


def cellset(lam):
    return {(i, j) for i, a in enumerate(lam) for j in range(a)}


@lru_cache(None)
def mn(lam, cyc):
    if not cyc:
        return int(not lam)
    n = sum(lam)
    h = cyc[0]
    total = 0
    cells = cellset(lam)
    for mu in parts(n - h):
        sub = cellset(mu)
        if not sub <= cells:
            continue
        band = cells - sub
        if any({(i + 1, j), (i, j + 1), (i + 1, j + 1)} <= band for i, j in band):
            continue
        hits = {min(band)}
        todo = list(hits)
        while todo:
            i, j = todo.pop()
            for t in [(i + 1, j), (i - 1, j), (i, j + 1), (i, j - 1)]:
                if t in band and t not in hits:
                    hits.add(t)
                    todo.append(t)
        if hits == band:
            height = len({i for i, j in band})
            total += (-1) ** (height - 1) * mn(mu, cyc[1:])
    return total


def pairings(v):
    if not v:
        yield ()
        return
    for i, a in enumerate(v[1:], 1):
        for t in pairings(v[1:i] + v[i + 1:]):
            yield ((v[0], a),) + t


def points(m, k):
    n = 2 * m + k
    domain = tuple(range(n))
    return [(a, tuple(t for t in domain if t not in u))
            for u in itertools.combinations(domain, 2 * m) for a in pairings(u)]


def action(g, x):
    pairs, rest = x
    y = tuple(sorted(tuple(sorted((g[a], g[b]))) for a, b in pairs))
    s = [g[i] for i in rest]
    parity = sum(b < a for i, a in enumerate(s) for b in s[i + 1:])
    return (y, tuple(sorted(s))), (-1) ** parity


def stab(m, k):
    n = 2 * m + k
    generators = [([(2 * i, 2 * i + 1)], 1) for i in range(m)]
    generators += [([(2 * i, 2 * i + 2), (2 * i + 1, 2 * i + 3)], 1) for i in range(m - 1)]
    generators += [([(i, i + 1)], -1) for i in range(2 * m, n - 1)]
    for swaps, s in generators:
        g = list(range(n))
        for a, b in swaps:
            g[a], g[b] = g[b], g[a]
        yield tuple(g), s


def diagram(x, y):
    red, s = x
    blue, t = y
    n = 2 * len(red) + len(s)
    adj = [[] for i in range(n)]
    for i, j in red + blue:
        adj[i].append(j)
        adj[j].append(i)
    seen = set()
    cycles, paths = [], []
    for i in range(n):
        if i in seen:
            continue
        comp = {i}
        q = [i]
        while q:
            for j in adj[q.pop()]:
                if j not in comp:
                    comp.add(j)
                    q.append(j)
        seen.update(comp)
        a, b = len(set(s) & comp), len(set(t) & comp)
        if a != b:
            return None
        nc = len(comp) // 2
        if a and nc:
            paths.append(nc)
        if not a and nc > 1:
            cycles.append(nc)
    return tuple(sorted(cycles)), tuple(sorted(paths))


def degree_order(shape):
    c, h = shape
    return sum(c) - len(c) + sum(h), len(c) + len(h), len(h)


def cycle_class(n, lengths, bound):
    def rec(rest, chosen, r):
        if r == len(lengths):
            g = list(range(n))
            for cyc in chosen:
                for j, a in enumerate(cyc):
                    g[a] = cyc[(j + 1) % len(cyc)]
            yield tuple(g)
            return
        for supp in itertools.combinations(rest, lengths[r]):
            if r and lengths[r] == lengths[r - 1] and supp[0] <= chosen[-1][0]:
                continue
            nxt = tuple(i for i in rest if i not in supp)
            for perm in itertools.permutations(supp[1:]):
                yield from rec(nxt, chosen + [(supp[0],) + perm], r + 1)
    yield from rec(tuple(range(bound)), [], 0)


def triangular(m, k, xs, reps, ids, coeff):
    n = 2 * m + k
    shapes = [diagram(xs[0], xs[i]) for i in reps]
    need(len(set(shapes)) == len(shapes) and None not in shapes, "classification")
    for i, x in enumerate(xs):
        s = diagram(xs[0], x)
        need((s is None) == (ids[i] < 0), "sign compatibility")
        if s is not None:
            need(s == shapes[ids[i]], "orbit completeness")
    labels = []
    for i, (c, h) in enumerate(shapes):
        source = Counter()
        for g in cycle_class(n, c, 2 * m):
            x, sign = action(g, xs[0])
            source[x] += sign
        result = Counter()
        for g in cycle_class(n, tuple(j + 1 for j in h), n):
            for x, a in source.items():
                y, b = action(g, x)
                result[y] += a * b
        for j, x in enumerate(xs):
            a = result[x]
            if ids[j] < 0:
                need(a == 0, "incompatible orbital")
            elif a:
                sh = shapes[ids[j]]
                need(a == coeff[j] * result[xs[reps[ids[j]]]], "signed equivariance")
                need(sh == (c, h) or degree_order(sh) < degree_order((c, h)), "off triangle")
        need(abs(result[xs[reps[i]]]) == 2 ** len(c), "diagonal power of two")
        labels.append([result[xs[r]] for r in reps])
    return shapes, labels


def algebra(m, k):
    xs = points(m, k)
    xs_index = {x: i for i, x in enumerate(xs)}
    layers = []
    for g, sign in stab(m, k):
        row = []
        for x in xs:
            y, s = action(g, x)
            row.append((xs_index[y], sign * s))
        layers.append(row)
    ids = [-1] * len(xs)
    coeff = [0] * len(xs)
    reps = []
    for seed in range(len(xs)):
        if coeff[seed]:
            continue
        coeff[seed] = 1
        q = deque([seed])
        members = [seed]
        good = True
        while q:
            i = q.popleft()
            for row in layers:
                j, s = row[i]
                b = coeff[i] * s
                if coeff[j] and coeff[j] != b:
                    good = False
                if not coeff[j]:
                    coeff[j] = b
                    q.append(j)
                    members.append(j)
        if good:
            for j in members:
                ids[j] = len(reps)
            reps.append(seed)
    shapes, labels = triangular(m, k, xs, reps, ids, coeff)
    d = len(reps)
    cube = [[[0] * d for _ in reps] for _ in reps]
    for a, rep in enumerate(reps):
        edges, rest = xs[rep]
        g = tuple(t for edge in edges for t in edge) + rest
        for j, x in enumerate(xs):
            if ids[j] < 0:
                continue
            y, s = action(g, x)
            i = xs_index[y]
            if ids[i] >= 0:
                cube[ids[j]][ids[i]][a] += s * coeff[j] * coeff[i]
    need(reps[0] == 0, "identity")
    for i in range(d):
        for j in range(d):
            need(cube[i][j] == cube[j][i], "commute")
            need(cube[0][i][j] == int(i == j), "unit")
    return cube, len(xs), shapes, labels


def rank(vecs, p):
    piv = {}
    for v in vecs:
        v = [a % p for a in v]
        for i in sorted(piv):
            b = v[i]
            if b:
                v = [(a - b * c) % p for a, c in zip(v, piv[i])]
        if any(v):
            i = next(i for i, a in enumerate(v) if a)
            inv = pow(v[i], -1, p)
            piv[i] = [(a * inv) % p for a in v]
    return len(piv)


def frob(cube, p):
    d = len(cube)
    basis = [[int(i == j) for j in range(d)] for i in range(d)]
    cols = []
    for i in range(d):
        v = basis[i]
        for _ in range(1, p):
            v = [sum(c * cube[i][j][t] for j, c in enumerate(v)) % p for t in range(d)]
        cols.append(v)
    vec = basis
    for _ in range(d + 1):
        nxt = [[sum(b * cols[j][t] for j, b in enumerate(v)) % p for t in range(d)] for v in vec]
        if vec == nxt:
            return rank(nxt, p)
        vec = nxt
    raise ValueError("FAIL: not split")


def rowbasis(rows, p):
    rows = [[a % p for a in v] for v in rows]
    if not rows:
        return []
    i = 0
    for j in range(len(rows[0])):
        t = next((t for t in range(i, len(rows)) if rows[t][j]), None)
        if t is None:
            continue
        rows[i], rows[t] = rows[t], rows[i]
        u = pow(rows[i][j], -1, p)
        rows[i] = [(a * u) % p for a in rows[i]]
        for t in range(len(rows)):
            if t != i and rows[t][j]:
                a = rows[t][j]
                rows[t] = [(x - a * y) % p for x, y in zip(rows[t], rows[i])]
        i += 1
    return rows[:i]


def char_scalar(lam, lengths):
    n = sum(lam)
    z = tuple(sorted(lengths + (1,) * (n - sum(lengths)), reverse=True))
    den = math.prod((i ** a) * math.factorial(a) for i, a in Counter(z).items())
    num = (math.factorial(n) // den) * mn(lam, z)
    value, rem = divmod(num, mn(lam, (1,) * n))
    need(not rem, "integral character")
    return value


def local_data(cube, classcols, labels, fibers, p):
    d = len(cube)
    ids = list(fibers)
    unit = [int(i == 0) for i in range(d)]
    def mult(u, v):
        w = [0] * d
        for i, a in enumerate(u):
            for j, b in enumerate(v):
                if a * b:
                    for t, c in enumerate(cube[i][j]):
                        w[t] += a * b * c
        return [a % p for a in w]
    def spec(lam):
        even = tuple(a - a % 2 for a in lam if a >= 2)
        return [(char_scalar(even, c) * char_scalar(lam, tuple(j + 1 for j in h))) % p for c, h in classcols]
    eig = [spec(fibers[i][0]) for i in ids]
    for i, lab in enumerate(ids):
        need(all(spec(lam) == eig[i] for lam in fibers[lab]), "block characters")
    need(len(set(map(tuple, eig))) == len(eig), "distinct characters")
    out = {}
    orthogonal = []
    for i, lab in enumerate(ids):
        e = unit[:]
        for j in range(len(ids)):
            if i != j:
                a = next(t for t in range(d) if eig[i][t] != eig[j][t])
                v = list(labels[a])
                v[0] -= eig[j][a]
                inv = pow((eig[i][a] - eig[j][a]) % p, -1, p)
                e = mult(e, [(b * inv) % p for b in v])
        # Remove the nilpotent around both residues, preserving 0 and 1 in characteristic p.
        seed = e[:]
        power = 1
        while power < d:
            v = unit[:]
            for _ in range(p):
                v = mult(v, seed)
            seed = v
            power *= p
        e = seed
        need(e == mult(e, e) and any(e), "idempotent lift")
        need(not any(any(mult(z, e)) for z in orthogonal), "orthogonality")
        orthogonal.append(e)
        diffs = []
        for a, v in enumerate(labels):
            w = list(v)
            w[0] -= eig[i][a]
            diffs.append(mult(e, w))
        rad = rowbasis(diffs, p)
        need(len(rad) + 1 == len(fibers[lab]), "local radical")
        dims = [len(fibers[lab]), len(rad)]
        power = rad
        while power:
            power = rowbasis([mult(x, y) for x in power for y in rad], p)
            need(len(power) < dims[-1], "radical nilpotence")
            dims.append(len(power))
        out[lab] = (tuple(e), tuple(map(tuple, rad)), tuple(dims))
    need([sum(v[j] for v in orthogonal) % p for j in range(d)] == unit, "sum of idempotents")
    return out


def collect(m, k, p, cube, degree, shapes, bounds):
    n = 2 * m + k
    fibers = defaultdict(list)
    for lam in parts(n):
        t, o = key(lam, p)
        if sum(o) == k:
            fibers[t, o].append(lam)
    aux = local_data(cube, shapes, bounds, fibers, p)
    local = frob(cube, p)
    need(local == len(fibers), "new split or arithmetic error")
    need(len(cube) == sum(map(len, fibers.values())), "ordinary degree")
    allchars = [0] * len(tuple(parts(n)))
    rows = []
    for (t, o), labels in sorted(fibers.items()):
        vals = {z: sum(mn(lam, z) for lam in labels) for z in parts(n)}
        for i, z in enumerate(parts(n)):
            allchars[i] += vals[z]
        h = vals[(1,) * n]
        regular = [(z, a) for z, a in vals.items() if all(i % p for i in z)]
        ptraces = tuple(vals[(p,) * j + (1,) * (n - p * j)] for j in range(1, n // p + 1))
        need(all(a >= 0 for a in ptraces), "Brauer trace")
        rows.append((t, o, tuple(labels), h, len(labels), ptraces, tuple(regular), aux[t, o]))
    need(sum(r[3] for r in rows) == degree, "total dimension")
    return rows


def cases():
    return [(m, k) for m in range(4) for k in range(6) if m or k]


def main(verbose=False):
    encoded = []
    case_rows = []
    for m, k in cases():
        primes = [p for p in [3, 5] if (p == 3 and k <= 4) or (p == 5 and (k <= 4 or m <= 1))]
        if not primes:
            continue
        cube, degree, shapes, bounds = algebra(m, k)
        need(degree == math.factorial(2 * m + k) // (2 ** m * math.factorial(m) * math.factorial(k)), "index")
        for p in primes:
            rows = collect(m, k, p, cube, degree, shapes, bounds)
            encoded.append(repr((m, k, p, rows)).encode("ascii"))
            case_rows.append((m, k, p, degree, len(cube), len(rows)))
            if verbose:
                print(m, k, p, degree, len(cube), len(rows))
                for t, o, labs, h, e, ptr, brauer, enddata in rows:
                    print(t, o, labs, h, e, ptr, brauer, enddata)
    result = b"\n".join(encoded)
    digest = hashlib.sha256(result).hexdigest()
    print("Cases", len(case_rows), "fibers", sum(i[-1] for i in case_rows), "sha256", digest)
    return digest


EXPECTED = "43a8d41f5ef72a9b58a3bb47c8341b371d7ebfbc6aba171e91591f11e12fad12"
MUTATIONS = (
    ("tau[(j - i) % p] += 1", "tau[(j + i) % p] += 1"),
    ("odd[(a - i) % p] += 1", "odd[(a + i) % p] += 1"),
    ("if a % 2:", "if not a % 2:"),
    ("(-1) ** (height - 1)", "(-1) ** height"),
    ("if hits == band:", "if len(hits) <= len(band):"),
    ("if any({(i + 1", "if False and any({(i + 1"),
    ("b < a for i, a", "b > a for i, a"),
    ("sign * s))", "s))"),
    ("if coeff[j] and coeff[j] != b:", "if False and coeff[j] and coeff[j] != b:"),
    ("sign * s))", "sign))"),
    ("if a != b:", "if a == b:"),
    ("if not a and nc > 1:", "if not a and nc > 2:"),
    ("if a and nc:", "if a and nc > 1:"),
    ("yield from rec(tuple(range(bound)), [], 0)", "yield from rec(tuple(range(max(0, bound - 1))), [], 0)"),
    ("result[y] += a * b", "result[y] += a"),
    ("tuple(j + 1 for j in h), n):", "tuple(j + 2 for j in h), n):"),
    ("2 ** len(c), \"diagonal power of two\"", "3 ** len(c), \"diagonal power of two\""),
    ("s * coeff[j] * coeff[i]", "coeff[j] * coeff[i]"),
    ("(a - b * c) % p", "(a + b * c) % p"),
    ("for _ in range(1, p):", "for _ in range(1, p + 1):"),
    ("a - a % 2 for a in lam", "a for a in lam"),
    ("v[0] -= eig[j][a]", "v[0] += eig[j][a]"),
    ("w[0] -= eig[i][a]", "w[0] += eig[i][a]"),
    ("tuple(j + 1 for j in h)))", "tuple(j + 2 for j in h)))"),
    ("if all(i % p for i in z)", "if any(i % p for i in z)"),
    ("len(rad) + 1 == len(fibers[lab])", "len(rad) == len(fibers[lab])"),
)


def mutation_tests():
    here = Path(__file__).resolve()
    source = here.read_bytes()
    need(source.isascii() and b"\r" not in source, "source encoding")
    need(max(map(len, source.splitlines())) <= 115, "width")
    tree = ast.parse(source)
    need(not any(isinstance(t, (ast.Div, ast.Assert)) for t in ast.walk(tree)), "syntax")
    cover, sep, tail = source.partition(b"EXPECTED = ")
    need(bool(sep), "physical boundary")
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as tmp:
        for i, (a, b) in enumerate(MUTATIONS, 1):
            old, new = a.encode(), b.encode()
            need(cover.count(old) == 1, "mutation anchor " + str(i))
            mutant = Path(tmp).joinpath("mutant_%02d.py" % i)
            mutant.write_bytes(cover.replace(old, new) + sep + tail)
            res = subprocess.run([sys.executable, *flags, str(mutant)], capture_output=True, timeout=60)
            need(res.returncode != 0, "survivor " + str(i))
            need(b"ValueError: FAIL:" in res.stderr, "non-named failure " + str(i))
            for raw in (b"SyntaxError", b"NameError", b"IndexError", b"TypeError", b"KeyError"):
                need(raw not in res.stderr, "raw crash " + str(i))
    print("Rejected physical one-line mutants (named FAIL, 0 raw):", len(MUTATIONS))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    need(main("--verbose" in sys.argv) == EXPECTED, "canonical fiber ledger")
    if "--mutations" in sys.argv:
        mutation_tests()
