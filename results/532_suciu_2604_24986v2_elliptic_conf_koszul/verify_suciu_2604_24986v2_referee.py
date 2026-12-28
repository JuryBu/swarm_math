"""Independent exact finite checks. Run without arguments, or with --mutations."""
import ast
import itertools as it
import math
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def same(x, y, label):
    if x != y:
        raise Mismatch(label)


def add(x, y, a=1):
    z = dict(x)
    for j, b in y.items():
        z[j] = z.get(j, 0) + a * b
    return {j: b for j, b in z.items() if b}


def clean(x, p):
    if p:
        return {j: a % p for j, a in x.items() if a % p}
    return {j: a for j, a in x.items() if a}


class Space:
    """Sparse echelon basis; fraction-free in characteristic zero."""

    def __init__(self, p):
        self.p = p
        self.rows = {}

    def reduce(self, x):
        p = self.p
        x = clean(x, p)
        while x:
            j = min(x)
            y = self.rows.get(j)
            if y is None:
                break
            b, a = y[j], x[j]
            x = {k: b * v for k, v in x.items()}
            x = clean(add(x, y, -a), p)
            if not p and x:
                g = math.gcd(*x.values())
                x = {k: v // g for k, v in x.items()}
        return x

    def insert(self, x):
        v = self.reduce(x)
        if v:
            self.rows[min(v)] = v

    def has(self, x):
        return not self.reduce(x)


def rank(vectors, p):
    s = Space(p)
    for v in vectors:
        s.insert(v)
    return len(s.rows)


@lru_cache(None)
def words(m, d):
    if d < 0:
        return ()
    return tuple(it.combinations_with_replacement(range(m), d))


def plus(w, i):
    return tuple(sorted(w + (i,)))  # fault: sorted(w + (i,)) => sorted(w + (0,))


def det2(x, y):
    out = {}
    for i, a in x.items():
        for j, b in y.items():
            if i != j:
                c = a * b if i < j else -a * b  # fault: else -a * b => else a * b
                out = add(out, {tuple(sorted((i, j))): c})
    return out


def diagonal(n):
    out = {}
    for i, j in it.combinations(range(n), 2):
        x = {2*i: 1, 2*j: -1}  # fault: 2*j: -1 => 2*j: 1
        y = {2*i+1: 1, 2*j+1: -1}  # fault: 2*j+1: -1 => 2*j+1: 1
        out[i, j] = det2(x, y)
    return out


def centered(n):
    # Change the GEOMETRIC diagonal basis, not the variables.
    diag = diagonal(n)
    t = n-1
    c = []
    for i, j in words(t, 2):
        if i == j:
            c.append(diag[i, t])  # fault: diag[i, t] => {}
        else:
            h = add(diag[i, t], diag[j, t])  # fault: diag[j, t]) => diag[j, t], -1)
            c.append(add(h, diag[i, j], -1))  # fault: diag[i, j], -1 => diag[i, j], 1
    return c


def restr(n, v):
    i = v // 2
    if i == n-1:
        return {j: -1 for j in range(n-1)}  # fault: j: -1 => j: 1
    return {i: 1}  # fault: i: 1 => i: 2


def product_cols(x, y):
    z = {}
    for i, a in x.items():
        for j, b in y.items():
            z = add(z, {tuple(sorted((i, j))): a*b})
    return z


def test_cup(n, p):
    m = 2*n
    d = diagonal(n)
    c = centered(n)
    same(rank(d.values(), p), math.comb(n, 2), "independent diagonals")
    same(rank([*d.values(), *c], p), len(c), "same relation subspace")
    same(rank(c, p), len(c), "primitive polarized basis")
    for i, j in it.combinations(range(m), 2):
        sg = (j % 2) - (i % 2)  # fault: (j % 2) - (i % 2) => (i % 2) - (j % 2)
        prod = product_cols(restr(n, i), restr(n, j))
        expected = [sg*prod.get(w, 0) for w in words(n-1, 2)]
        observed = [v.get((i, j), 0) for v in c]
        same(clean(dict(enumerate(expected)), p), clean(dict(enumerate(observed)), p), "natural projection")
    for i, j in it.combinations(range(n), 2):
        same(d[i, j].get((2*i, 2*j+1), 0), -1, "oriented mixed term")


def koszul(m, cup, d, p):
    # Row coordinates of degree-d generators in uncentered original variables.
    space = Space(p)
    for tri in it.combinations(range(m), 3):  # fault: range(m) => range(m-1)
        col = {}
        for pos, v in enumerate(tri):
            sign = (-1)**pos  # fault: (-1)**pos => 1
            rem = tri[:pos] + tri[pos+1:]
            for h, c in enumerate(cup):
                a = c.get(rem, 0)
                if a:
                    col[v, h] = sign * a
        for w in words(m, d-1):
            space.insert({(plus(w, v), h): a for (v, h), a in col.items()})
    return space


def test_multiplication(n, d, p, s):
    # Compare actual relation subspace with the full kernel of the canonical monomial map.
    r = n-1
    images = {}
    for w in words(2*n, d):
        xs = sum(v % 2 == 0 for v in w)
        for h, seed in enumerate(words(r, 2)):
            z = {seed: 1}
            for v in w:
                t = {}
                for j, a in restr(n, v).items():
                    for word, b in z.items():
                        t = add(t, {plus(word, j): a*b})
                z = t
            images[w, h] = {(xs, word): a for word, a in z.items()}
    image_rank = rank(images.values(), p)
    same(image_rank+len(s.rows), len(images), "independent map rank")
    same(image_rank, (d+1)*len(words(r, d+2)), "all target monomials reached")
    for relation in s.rows.values():
        ans = {}
        for key, coefficient in relation.items():
            ans = add(ans, images[key], coefficient)
        same(clean(ans, p), {}, "actual relations vanish under multiplication")


def presentation(n, d, p):
    m = 2*n
    cup = centered(n)
    s = koszul(m, cup, d, p)
    test_multiplication(n, d, p, s)
    ng = len(cup)  # fault: len(cup) => len(cup)+1
    actual = len(words(m, d))*ng - len(s.rows)  # fault: - len(s.rows) => + len(s.rows)
    hf = (d+1)*math.comb(n+d, n-2)  # fault: n+d, n-2 => n+d-1, n-2
    same(actual, hf, "Hilbert value from original presentation")
    for w in words(m, d-1):
        for row in (0, 1):
            for g in range(ng):
                z = {(plus(w, v), g): 1 for v in range(row, m, 2)}
                same(s.has(z), True, "center action")
    if d == 2:
        # THE ENTIRE degree-two annihilator: all coefficients act on all degree-zero generators.
        # Kernel rank from the direct sum of the relation subspaces and the action vectors.
        ambient = Space(p)
        for h in range(ng):
            for v in s.rows.values():
                ambient.insert({(h, key): a for key, a in v.items()})
        old = len(ambient.rows)  # fault: len(ambient.rows) => 0
        for w in words(m, 2):
            ambient.insert({(h, (w, h)): 1 for h in range(ng)})
        ann = len(words(m, 2)) - (len(ambient.rows)-old)
        ideals = []
        for v in range(m):
            for row in (0, 1):
                ideals.append({plus((v,), j): 1 for j in range(row, m, 2)})
        for i, j in it.combinations(range(n), 2):
            u = (2*i, 2*j+1)
            v = tuple(sorted((2*j, 2*i+1)))
            minor = {u: 1, v: -1}  # fault: v: -1 => v: 1
            ideals.append(minor)
            for h in range(ng):
                same(s.has({(w, h): a for w, a in minor.items()}), True, "minor annihilator")
        same(ann, rank(ideals, p), "full quadratic annihilator")


def balanced(r, d):
    return {(a, w) for a in range(d+1) for w in words(r, d)}


def mul(u, v):
    a, x = u
    b, y = v
    return a+b, tuple(sorted(x+y))  # fault: a+b => a-b


def powers(r):
    generators = {(1, (j,)) for j in range(r)}  # fault: (1, (j,)) => (0, (j,))
    outside = {(0, (j,)) for j in range(r)}  # fault: (0, (j,)) => (1, (j,))
    factors = {(0, ())}
    for h in range(1, 5):
        factors = {mul(u, v) for u in factors for v in generators}
        for d in range(h, 7):
            ordinary = {mul(u, v) for u in factors for v in balanced(r, d-h)}
            symbolic = {u for u in balanced(r, d) if u[0] >= h}  # fault: >= h => > h
            same(ordinary, symbolic, "ordinary vs valuation cutoff")
            for z in outside:
                ahead = {mul(u, v) for u in factors for v in balanced(r, d+1-h)}
                colon = {u for u in balanced(r, d) if mul(u, z) in ahead}
                same(colon, ordinary, "colon by complementary row")
            if h == 2:
                image = {(a+2, w) for a in range(d-1) for w in words(r, d)}  # fault: a+2 => a+1
                same(image, ordinary, "shifted second ruling")


def betti(n, j, p):
    # Actual Koszul homology in total internal degree j; append the two killed variables as zeros.
    m = 2*n
    r = n-1
    ranks = [0]
    dims = []
    for i in range(min(j, m)+1):
        a = j-i
        seeds = [(x, w) for x in range(a+1) for w in words(r, a+2)]
        ext = tuple(it.combinations(range(m), i))
        dims.append(len(ext)*len(seeds))  # fault: len(ext)*len(seeds) => len(ext)+len(seeds)
        if not i:
            continue
        s = Space(p)
        for wedge in ext:
            for x, w in seeds:
                col = {}
                for k, v in enumerate(wedge):
                    if v >= 2*r:
                        continue
                    row = x + int(v % 2 == 0)  # fault: int(v % 2 == 0) => 0
                    label = plus(w, v // 2)  # fault: v // 2 => 0
                    target = wedge[:k] + wedge[k+1:]
                    col[target, row, label] = (-1)**k  # fault: (-1)**k => 1
                s.insert(col)
        ranks.append(len(s.rows))
    ranks.append(0)
    choose = lambda a, b: math.comb(a, b) if 0 <= b <= a else 0
    for i, dim in enumerate(dims):
        b = dim-ranks[i]-ranks[i+1]  # fault: -ranks[i+1] => +ranks[i+1]
        want = choose(2*n, i+2)-choose(n, i+2)-n*choose(n, i+1) if i == j else 0
        same(b, want, "Koszul homology over original polynomial ring")


def alternating_entries(x, y):
    return {(i, j): x[i]*y[j]-x[j]*y[i] for i, j in it.combinations(range(4), 2)}


def ce_boundaries(c, p):
    # Construct the central bracket table, dualize it back to the degree-one CE differentials.
    m = 4+len(c)
    table = {}
    for i, j in it.combinations(range(m), 2):
        table[i, j] = {4+t: b[i, j] for t, b in enumerate(c) if b.get((i, j))}
    images = [{key: v[g] for key, v in table.items() if g in v} for g in range(m)]
    same(rank(images, p), len(c), "rank of CE boundary map")
    same(images[:4], [{}, {}, {}, {}], "closed base")
    same(all(i < 4 and j < 4 for b in images for i, j in b), True, "central bracket and Jacobi")
    same(all(v >= 4 for b in table.values() for v in b), True, "two-step derived algebra")
    return images[4:]  # fault: images[4:] => images[5:]


def nonlinear(p):
    # Basis (a1,b1,a2,b2); span tests for x wedge y lying in the actual boundaries of the CE algebra.
    c = [{(0, 1): 1}, {(2, 3): 1}, {(0, 3): 1, (1, 2): -1}]
    c = ce_boundaries(c, p)
    def is_resonant(x):
        columns = []
        for i in range(4):
            y = [int(i == j) for j in range(4)]
            columns.append(alternating_entries(x, y))
        h = 4 - (rank(c+columns, p)-rank(c, p))  # fault: 4 - (rank => 3 - (rank
        return h > 1  # fault: h > 1 => h > 2
    base = range(p) if p else (-1, 0, 1)
    for x in it.product(base, repeat=4):
        det = x[0]*x[3]-x[1]*x[2]  # fault: -x[1]*x[2] => +x[1]*x[2]
        same(is_resonant(x), (det % p == 0 if p else det == 0), "quadric support")
    e, f = (1, 0, 0, 0), (0, 0, 0, 1)
    same((is_resonant(e), is_resonant(f), is_resonant(tuple(map(sum, zip(e, f))))), (True, True, False), "span")


def nonreduced(p):
    # Independent signed wedge evaluation, followed by a module-membership check.
    c = [{(0, 1): 1}, {(0, 3): 1, (1, 2): -1}]
    c = ce_boundaries(c, p)
    s = koszul(4, c, 1, p)
    for w in range(4):
        for g in range(2):
            if w == 2 and g == 0:
                same(s.has({((2,), 0): 1, ((0,), 1): -1}), True, "first mixed relation")
            if w == 3 and g == 0:
                same(s.has({((3,), 0): 1, ((1,), 1): -1}), True, "second mixed relation")
    same(s.has({((2,), 0): 1}), False, "nonzero nilpotent action")
    same(s.has({((2,), 1): 1}), True, "torsion direction")
    q = koszul(4, c, 2, p)
    for w in words(2, 2):
        ww = tuple(i+2 for i in w)  # fault: i+2 for i => i+1 for i
        for h in range(2):
            same(q.has({(ww, h): 1}), True, "square-zero transverse ideal")
    for d in range(4):
        k = koszul(4, c, d, p)
        same(2*len(words(4, d))-len(k.rows), 2*(d+1), "free rank two over support plane")


def field_checks(p, quick):
    for n in ((3,) if quick else (2, 3, 4, 5)):
        test_cup(n, p)
    for n in ((3,) if quick else (2, 3, 4)):
        for d in (range(3) if quick or n == 4 else range(4)):
            presentation(n, d, p)
    for n in ((3,) if quick else (2, 3, 4)):
        end = 3 if quick else 2*n-2
        for j in range(end+1):
            betti(n, j, p)
    nonlinear(p)
    nonreduced(p)


def suite(quick=False):
    for p in ((0, 2) if quick else (0, 2, 3, 5)):
        field_checks(p, quick)
    for r in ((2,) if quick else (1, 2, 3)):
        powers(r)
    print("PASS exact cup, Koszul cokernels, quadratic annihilator, row powers, Tor, CE")


def mutants():
    src = Path(__file__).read_bytes()
    lines = src.decode("ascii").splitlines(keepends=True)
    same(all(len(line.rstrip("\n")) <= 115 for line in lines), True, "line length")
    same(b"\r" in src or src.startswith(b"#!"), False, "source format")
    tree = ast.parse(src)
    bad = (ast.Assert, ast.Div)
    same(any(isinstance(n, bad) for n in ast.walk(tree)), False, "forbidden syntax")
    same(any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), False, "float")
    hits = []
    for k, line in enumerate(lines):
        if "  # fault: " not in line or " => " not in line or "not in line" in line:
            continue
        code, spec = line.rstrip("\n").split("  # " + "fault: ", 1)
        old, new = spec.split(" => ")
        same(code.count(old), 1, "unambiguous substitution")
        specsrc = lines[:]
        specsrc[k] = code.replace(old, new) + "\n"
        hits.append((k+1, "".join(specsrc).encode("ascii")))
    same(len(hits) >= 30, True, "mutation coverage")
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp, "probe.py")
        for lineno, trial in hits:
            path.write_bytes(trial)
            results = []
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S", *flags, str(path), "--quick"]
                run = subprocess.run(cmd, capture_output=True)
                results.append((run.returncode, run.stdout, run.stderr))
            same(results[0], results[1], "optimization-invariant mutant outcome")
            rc, out, err = results[0]
            same((rc, out.startswith(b"MISMATCH "), err), (1, True, b""), "killed source line %s" % lineno)
    print("PASS physical mathematical mutants:", len(hits), "in both interpreter modes")


def main():
    try:
        if sys.argv[1:] == ["--mutations"]:
            mutants()
        elif sys.argv[1:] == ["--quick"]:
            suite(True)
        elif not sys.argv[1:]:
            suite()
        else:
            raise Mismatch("arguments")
    except Mismatch as e:
        print("MISMATCH", e)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
