"""Exact independent finite tests for random algebras over small fields."""
import ast
import itertools as it
import math
import operator
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from fractions import Fraction
from functools import reduce
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def eq(a, b, label):
    if a != b:
        raise Mismatch(label)


def xor(items):
    return reduce(operator.xor, items, 0)  # M01


def pop(a):
    return bin(a).count("1")  # M02


def par(a):
    return pop(a) % 2  # M03


def basis_bits(rows):
    piv = {}
    for a in rows:
        while a:
            i = a.bit_length() - 1
            if i not in piv:
                piv[i] = a
                break
            a ^= piv[i]
    return piv


def null(rows, n):
    piv = basis_bits(rows)
    out = []
    for j in range(n):
        if j not in piv:
            x = 1 << j
            for i in sorted(piv):
                x |= par(piv[i] & x) << i  # M04
            out.append(x)
    return out


def span(bs):
    ls = [0]
    for b in bs:
        ls += [v ^ b for v in ls]  # M05
    return ls


def mul4(a, b):
    v = (a if b & 1 else 0) ^ (a << 1 if b & 2 else 0)
    return v ^ (7 if v & 4 else 0)  # M06


class Field:
    def __init__(self, q):
        self.q = q
        l = range(q)
        self.a = [[((i ^ j) if q == 4 else (i + j) % q) for j in l] for i in l]
        self.m = [[(mul4(i, j) if q == 4 else i * j % q) for j in l] for i in l]
        self.n = [next(j for j in l if self.a[i][j] == 0) for i in l]
        self.inv = [0] + [next(j for j in l if self.m[i][j] == 1) for i in range(1, q)]

    def dot(self, v, w):
        t = 0
        for x, y in zip(v, w):
            t = self.a[t][self.m[x][y]]  # M07
        return t

    def points(self, d):
        return [v for v in it.product(range(self.q), repeat=d) if next((x for x in v if x), 0) == 1]  # M08

    def rank(self, rows):
        base = {}
        for v in rows:
            for i, b in sorted(base.items()):
                if v[i]:
                    c = self.n[v[i]]
                    v = tuple(self.a[h][self.m[c][s]] for h, s in zip(v, b))
            i = next((i for i, h in enumerate(v) if h), None)
            if i is not None:
                inv = self.inv[v[i]]
                base[i] = tuple(self.m[inv][h] for h in v)
        return len(base)  # M09

    def lift(self, v):
        return tuple(self.m[x][y] for i, x in enumerate(v) for y in v[i:])  # M10


def cubic_check(f):
    q, a, m, n = f.q, f.a, f.m, f.n
    pts = f.points(2)
    mon = [f.lift(v) for v in pts]
    cube = [(m[x][u], m[y][u], m[x][w], m[y][w]) for (x, y), (u, _, w) in zip(pts, mon)]
    roots = {c: sum(f.dot(c, z) == 0 for z in cube) for c in it.product(range(q), repeat=4)}
    free = sum(i == 0 for i in roots.values())
    eq(free, (q - 1) * (q**3 - q) // 3, "irreducible binary cubics")
    fibers = Counter()
    hist = Counter()
    quadrics = list(it.product(range(q), repeat=3))
    ev = {h: [f.dot(h, z) for z in mon] for h in quadrics}
    for p, s in it.product(quadrics, repeat=2):
        coeff = (s[0], a[s[1]][n[p[0]]], a[s[2]][n[p[1]]], n[p[2]])  # M11
        cnt = sum(m[x][v] == m[y][u] for (x, y), u, v in zip(pts, ev[p], ev[s]))
        eq(cnt, roots[coeff], "all square pairs versus binary cubic")
        fibers[coeff] += 1
        hist[cnt] += 1
    eq((len(fibers), set(fibers.values())), (q**4, {q**2}), "cubic uniform")
    eq(hist[0] * q**2, free * q**4, "labelled binary count")
    return free * q**4


def rank_cover(f):
    # Partition every subset according to its lexicographic greedy ordinary basis.
    pts = f.points(3)
    vs = [f.lift(v) for v in pts]
    n = len(pts)
    cover = certs = 0
    for d in range(4):
        for b in it.combinations(range(n), d):
            base = [pts[j] for j in b]
            if f.rank(base) < d:
                continue
            vb = [vs[j] for j in b]
            eq(f.rank(vb), d, "lifted basis")
            extra = 0
            for j in range(n):
                if j in b:
                    continue
                prefix = [pts[i] for i in b if i < j]
                if len(prefix) == 3 or f.rank(prefix + [pts[j]]) == len(prefix):
                    eq(f.rank(vb + [vs[j]]), d + 1, "extra point increases lifted rank")
                    extra += 1
            certs += extra
            cover += 1 << extra  # M12
    eq(cover, 1 << n, "every projective subset")
    return cover, certs


def square_fibers(f, d):
    q = f.q
    seen = Counter()
    for m in it.product(range(q), repeat=d*d):
        vals = tuple(m[i*d+i] if i == j else f.a[m[i*d+j]][m[j*d+i]] for i in range(d) for j in range(i, d))
        seen[vals] += 1
    eq((len(seen), set(seen.values())), (q**(d*(d+1)//2), {q**(d*(d-1)//2)}), "scalar square fibers")
    return len(seen), next(iter(seen.values()))


def coeff(i, j, k):
    return 1 << (3 * (3 * i + j) + k)  # M13


def linear_word(u, v, h):
    return xor(coeff(i, j, k) for i, j, k in it.product(range(3), repeat=3)
               if (u >> i) & (v >> j) & (h >> k) & 1)


def closure():
    lines, planes = [], []
    for p in range(1, 8):
        orth = [i for i in range(1, 8) if not par(i & p)]
        h, t = orth[:2]
        lines.append([linear_word(p, p, h), linear_word(p, p, t)])
        planes.append([linear_word(u, v, p) for u, v in it.product((h, t), repeat=2)])
    return lines, planes


def g_rows(g):
    rows = []
    for i, j, k in it.product(range(3), repeat=3):
        lhs = xor(coeff(i, j, s) for s in range(3) if (g[s] >> k) & 1)
        rows.append(lhs ^ linear_word(g[i], g[j], 1 << k))  # M14
    return rows


def automorphisms():
    count = Counter()
    fixed = Counter()
    num = 0
    for g in it.permutations(range(1, 8), 3):
        if len(basis_bits(g)) != 3:
            continue
        num += 1
        if g != (1, 2, 4):
            ker = null(g_rows(g), 27)
            fixed[len(ker)] += 1
            count.update(span(ker))
    eq(num, 168, "invertible bases")
    eq(sum(i * (1 << d) for d, i in fixed.items()), sum(count.values()), "stabilizer double count")
    return count, fixed


def intersections(eqs, wanted):
    # Intersection sums for the binomial moments of one family of closure events.
    return sum(1 << (27 - len(basis_bits(it.chain.from_iterable(ss)))) for ss in it.combinations(eqs, wanted))


def factorials(eqs):
    return [Fraction(intersections(eqs, k)*math.factorial(k), 1 << 27) for k in range(len(eqs)+1)]


def no_events(eqs):
    return sum((-1)**k * intersections(eqs, k) for k in range(len(eqs)+1))  # M15


def lowbit_vectors(n):
    length = 1 << n
    allbits = (1 << length) - 1
    coeffs = []
    chunk = 1
    for i in range(n):
        coeffs.append((allbits // ((1 << chunk) + 1)) << chunk)  # M16
        chunk *= 2
    return allbits, coeffs


def slab_count(lines, planes, nontriv, n=17, width=27):
    # Bit i of a slab is precisely the table with low n bits equal to i.
    allbits, coeffs = lowbit_vectors(n)
    mask = (1 << n) - 1
    def compile_eq(a):
        low = xor(b for j, b in enumerate(coeffs) if (a >> j) & 1)
        return a >> n, (allbits ^ low, low)
    def avoid(compiled, high):
        bad = 0
        for event in compiled:
            good = allbits
            for h, vals in event:
                good &= vals[par(h & high)]
            bad |= good  # M17
        return allbits ^ bad  # M18
    lc = [[compile_eq(a) for a in e] for e in lines]
    pc = [[compile_eq(a) for a in e] for e in planes]
    byhigh = defaultdict(list)
    for tab, c in nontriv.items():
        byhigh[tab >> n].append((tab & mask, c))
    noline = noplane = clean = 0
    freeaut = Counter()
    for high in range(1 << (width-n)):
        x, y = avoid(lc, high), avoid(pc, high)
        z = x & y  # M19
        noline += pop(x)
        noplane += pop(y)
        clean += pop(z)
        data = z.to_bytes((1 << n) // 8, "little")
        for lo, c in byhigh.get(high, ()):
            if (data[lo >> 3] >> (lo & 7)) & 1:
                freeaut[c+1] += 1
    freeaut[1] = clean - sum(freeaut.values())
    return noline, noplane, clean, freeaut


def odds_binary(q):
    return Fraction((q-1)*(q**3-q), 3*q**4)  # M20


def independent(q, m, k):
    return math.prod((q**m - q**j) // (q-1) for j in range(k))  # M21


def span_count(q, m, d):
    return independent(q, m, d) // independent(q, d, d)  # M22


def eig_budget(q, m):
    return Fraction(1+q**(2*m+1), q**(m*m)) + Fraction(q, q**(m**3))  # M23


def higher_expect(q, m, d):
    return Fraction(span_count(q, m, d), q**(d*d*(m-d)))  # M24


def ordered_moment(q, m, k):
    return Fraction(independent(q, m, k), q**(k*(m-1)))  # M25


def lambda_m(q, m):
    return Fraction(q**m-1, (q-1)*q**(m-1))  # M26


def factorial_k(a, k):
    return math.prod(range(a-k+1, a+1))  # M27


def gl(q, m):
    return math.prod(q**m-q**j for j in range(m))  # M28


def class_count(h, order):
    top = sum(i*v for i, v in h.items())
    eq(top % order, 0, "orbits integral")
    return top // order  # M29


def joint(f, coords):
    # Exact for scalar relations sum_j a_j ev(v_j)=0. Construct full linear equations instead.
    d = len(coords[0])
    n = d*(d+1)//2
    zeros = []
    for v in coords:
        p = next(i for i, s in enumerate(v) if s)
        w = f.lift(v)
        for j in range(d):
            if j != p:
                row = [0]*(d*n)
                for k, a in enumerate(w):
                    row[j*n+k] = f.m[v[p]][a]
                    row[p*n+k] = f.n[f.m[v[j]][a]]
                zeros.append(tuple(row))
    return Fraction(1, f.q**f.rank(zeros))  # M30


def smoke():
    eq(xor([1, 2, 3]), 0, "xor")
    eq(pop(13), 3, "population")
    eq(par(7), 1, "parity")
    eq(null([3, 6], 3), [7], "nullspace")
    eq(span([1, 4]), [0, 1, 4, 5], "binary span")
    eq(mul4(2, 2), 3, "extension modulus")
    f = Field(3)
    eq(f.dot((2, 1), (2, 2)), 0, "scalar product")
    eq(len(f.points(2)), 4, "projective normalization")
    eq(f.rank([(1, 2), (2, 1)]), 1, "finite-field rank")
    eq(f.lift((2, 1)), (1, 2, 1), "Veronese")
    eq(cubic_check(Field(2)), 32, "binary cubic")
    eq(rank_cover(Field(2))[0], 128, "Fano coverage")
    eq(coeff(1, 0, 2), 2048, "structure index")
    eq(sum(g_rows((1, 2, 4))), 0, "identity intertwines")
    eq(no_events([[1], [2]]), 1 << 25, "inclusion exclusion")
    eq(lowbit_vectors(2), (15, [10, 12]), "truth masks")
    eq(slab_count([[1], [2]], [[4]], {}, n=3, width=8)[:3], (64, 128, 32), "event masks")
    eq(odds_binary(3), Fraction(16, 81), "cubic probability")
    eq(independent(2, 3, 3), 168, "ordered independent points")
    eq(span_count(3, 3, 2), 13, "Gaussian count")
    eq(eig_budget(2, 4), Fraction(513, 65536) + Fraction(2, 2**64), "rigidity budget")
    eq(higher_expect(2, 3, 2), Fraction(7, 16), "closed planes")
    eq(ordered_moment(2, 3, 2), Fraction(21, 8), "independent pair moment")
    eq(lambda_m(3, 2), Fraction(4, 3), "mean")
    eq(factorial_k(7, 3), 210, "falling factorial")
    eq(gl(3, 2), 48, "change of basis")
    eq(class_count({1: 6, 3: 2}, 6), 2, "weighted orbits")
    eq(joint(f, f.points(2)), Fraction(1, 81), "dependent four points")


def square_histogram():
    # Enumerate all 2^18 vector-valued squares directly, independently of parity constraints on full tables.
    points = range(1, 8)
    mons = [(i, j) for i in range(3) for j in range(i, 3)]
    masks = [sum((((v >> i) & (v >> j)) & 1) << (v-1) for v in points) for i, j in mons]
    coords = [sum(((v >> i) & 1) << (v-1) for v in points) for i in range(3)]
    values = span(masks)
    eq(len(set(values)), 64, "distinct scalar quadratic evaluations")
    hist = [0]*8
    for a, b, c in it.product(values, repeat=3):
        zeros = 127 ^ (a | b | c)
        equals_point = 127 ^ ((a ^ coords[0]) | (b ^ coords[1]) | (c ^ coords[2]))
        hist[pop(zeros | equals_point)] += 1
    return [h << 9 for h in hist]


def census():
    ls, ps = closure()
    eq([len(basis_bits(s)) for s in ls + ps], [2]*7 + [4]*7, "closure ranks")
    nh, fixed = automorphisms()
    aut = Counter(c+1 for c in nh.values())
    aut[1] = (1 << 27) - len(nh)
    noline, noplane, clean, freeaut = slab_count(ls, ps, nh)
    eq((noline, noplane, clean), tuple(no_events(s) for s in (ls, ps, ls+ps)), "all tables versus rank sieve")
    fac = factorials(ls)
    ev = [int(f*(1 << 27)) // math.factorial(i) for i, f in enumerate(fac)]
    hist = [sum((-1)**(k-i)*math.comb(k, i)*ev[k] for k in range(i, 8)) for i in range(8)]
    eq(hist, square_histogram(), "direct square histogram")
    eq(sum(hist), 1 << 27, "line histogram")
    eq(hist[0], noline, "line-free fiber")
    eq(fac[:3], [1, lambda_m(2, 3), ordered_moment(2, 3, 2)], "first moments")
    return noline, noplane, clean, sorted(aut.items()), sorted(freeaut.items()), hist, fac, sorted(fixed.items())


# Each marker identifies a single executed formula; replacements never touch tests.
EDITS = [
    ("items, 0", "items, 1"), ('count("1")', 'count("0")'), ("% 2", "% 3"), ("par(piv[i] & x)", "0"),
    ("v ^ b", "v & b"), ("v ^ (7 if", "v ^ (6 if"), ("self.a[t]", "self.a[0]"),
    ("== 1]", "!= 0]"), ("len(base)", "len(base) + 1"), ("self.m[x][y]", "self.a[x][y]"),
    ("a[s[1]][n[p[0]]]", "a[s[0]][n[p[0]]]"), ("1 << extra", "1 << (extra + 1)"),
    ("3 * (3 * i", "3 * (2 * i"), ("lhs ^", "lhs |"), ("(-1)**k", "1**k"),
    (")) << chunk)", ")) << 0)"), ("bad |= good", "bad &= good"), ("allbits ^ bad", "bad"), ("x & y", "x | y"),
    ("3*q**4", "3*q**3"), ("q**j) //", "1) //"), ("// independent(q, d, d)", "// 1"),
    ("2*m+1", "2*m"), ("d*d*(m-d)", "d*(m-d)"), ("k*(m-1)", "k*m"),
    ("(q-1)*q**(m-1)", "(q-1)*q**m"), ("a-k+1", "a-k"), ("q**m-q**j", "q**m-1"),
    ("top // order", "top"), ("f.q**f.rank(zeros)", "f.q**(f.rank(zeros)+1)"),
]


def source_gate(data):
    s = data.decode("ascii")
    eq(("\r" in s, s.endswith("\n"), max(map(len, s.splitlines())) <= 115), (False, True, True), "source format")
    for node in ast.walk(ast.parse(s)):
        eq(isinstance(node, (ast.Assert, ast.Div)), False, "forbidden syntax")
        if isinstance(node, ast.Constant):
            eq(isinstance(node.value, float), False, "decimal literal")
        if isinstance(node, ast.Attribute):
            eq(node.attr == "bit" + "_count", False, "population API")
    return s


def mutations(src):
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    with tempfile.TemporaryDirectory() as dr:
        p = Path(dr, "candidate.py")
        for index, (old, new) in enumerate(EDITS, 1):
            marker = "  # M%02d" % index
            lines = src.splitlines(True)
            where = [j for j, line in enumerate(lines) if line.rstrip().endswith(marker)]
            eq(len(where), 1, "marker unique")
            j = where[0]
            eq(lines[j].count(old), 1, "formula location %s" % index)
            lines[j] = lines[j].replace(old, new)
            p.write_bytes("".join(lines).encode("ascii"))
            args = [sys.executable] + flags + [str(p), "--probe", str(sys.flags.optimize)]
            r = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=20)
            eq((r.returncode, r.stdout, r.stderr), (7, b"MATH MISMATCH\n", b""), "mutant %s" % index)
    return len(EDITS)


def main():
    eq((sys.flags.no_site, sys.dont_write_bytecode), (1, True), "use -B -S")
    if sys.argv[1:2] == ["--probe"]:
        eq(sys.flags.optimize, int(sys.argv[2]), "optimization inherited")
        try:
            smoke()
        except Mismatch:
            print("MATH MISMATCH")
            return 7
        return 0
    s = source_gate(Path(__file__).read_bytes())
    smoke()
    for q, target in zip((2, 3, 4, 5), (32, 1296, 15360, 100000)):
        f = Field(q)
        labelled = cubic_check(f)
        eq(labelled, target, "binary irreducible count")
        covered, certs = rank_cover(f)
        print("q=%d: binary free tables=%d; PG(2,q) subsets=%d, witnesses=%d" % (q, labelled, covered, certs))
    for q, d in ((2, 2), (2, 3), (4, 2)):
        vals, fibers = square_fibers(Field(q), d)
        print("scalar squares q=%d m=%d: %d outputs, %d preimages each" % (q, d, vals, fibers))
    ls, ps, clean, hist, subhist, linehist, facts, fd = census()
    eq((ls, ps, clean), (17915904, 85250368, 15593472), "binary ternary census")
    eq(subhist, [(1, 15593424), (7, 48)], "clean stabilizers")
    eq((class_count(dict(hist), 168), class_count(dict(subhist), 168)), (801168, 92820), "orbit census")
    eq(fd, [(3, 48), (7, 42), (9, 56), (14, 21)], "nonidentity fixed dimensions")
    print("m=3 q=2 full labelled=134217728, line-free=%d, plane-free=%d, both=%d" % (ls, ps, clean))
    print("line-count histogram:", linehist)
    print("falling-factorial moments:", ", ".join(map(str, facts)))
    print("stabilizer histograms, all and free:", hist, subhist)
    print("fixed dimensions, nonidentity matrices:", fd)
    print("isomorphism classes, all and free:", class_count(dict(hist), 168), class_count(dict(subhist), 168))
    print("physical single-line math mutants killed:", mutations(s))
    return 0


if __name__ == "__main__":
    sys.exit(main())
