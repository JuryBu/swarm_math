"""Independent, offline exact checks for the suspension manuscript. Run normally or with --mutate."""
import ast
import hashlib
import itertools
import math
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def ck(test, tag):
    if not test:
        raise SystemExit("CHECK: " + tag)


def plus(u, v):
    return u[0] + v[0], u[1] + v[1]


def scale(n, u):
    return n * u[0], n * u[1]


def times(u, v, sq):
    a, b = u
    c, d = v
    return a * c + sq * b * d, a * d + b * c  # @P01


def signum(x):
    return (x > 0) - (x < 0)


def signs(u, q):
    a, b = u
    if not b or a * b >= 0:
        return signum(a or b)
    return signum(a) * signum(a * a - q * b * b)  # @P02


ZERO = (0, 0)
ONE = (1, 0)


def scalar(u, v):
    out = ZERO
    for (a, b), z in zip(u, v):
        out = plus(out, times((a, -b), z, -1))  # @P03
    return out


def gauss():
    i = (0, 1)
    b = [i, ONE]
    f = [(0, -1), ONE]  # @P04
    ck(scalar(b, f) == ZERO and scalar(f, f) == (2, 0), "kernel/column orientation")
    ck(scalar(b, b) == (2, 0), "Schur equality gap 2")
    # L=b b*, so an old-vertex ground state has b*f=0. Complete the shifted cone square.
    for v in itertools.product([ZERO, ONE, i, (1, 2)], repeat=2):
        bv = scalar(b, v)
        for apex in [ONE, i]:
            direct = scalar([bv], [bv])[0] + 2 * scalar([bv], [apex])[0] + 1  # @P05
            ref = plus(bv, apex)
            ck(direct == scalar([ref], [ref])[0], "singular Schur square")


def leafpoly(m, z):
    return (m + z - 2) * (z * z + (2 * m - 3) * z - 2)  # @P06


def leafdet(m, z):
    v = z
    w = m - 1 + z  # @P07
    c = 2 * m - 4 + z  # @P08
    return v * w * c - c - (m - 1) * v  # @P09


def branch_r(d, r):
    return r >= 2 and 2 * (r - 1) ** 2 >= d * r  # @P10


def branch_f(d, r):
    return 2 <= r <= d - 1 and (r - 1) * (r - 2) >= d  # @P11


def blocktest():
    for m in range(3, 36):
        for z in range(-4, 8):
            ck(leafpoly(m, z) == leafdet(m, z), "leaf determinant")
        if m >= 4:
            ck(2 * (2 * m - 3) * 5 + 4 >= 50 and 4 * (m - 1) <= 3 * (2 * m - 4), "leaf mass")
    # Discriminants distinguish base, cone, and exceptional H(4,2).
    ck(5 * 5 + 8 == 33 and 4 * 4 + 8 == 24 and 3 * 3 + 8 == 17, "small radicals")
    ck(17 * 64 < 33 ** 2 and 271 ** 2 < 2 * 192 ** 2, "paw rational separator")
    ck(branch_r(4, 4) and not branch_r(2, 2) and not branch_r(5, 4), "R boundary")
    ck(branch_f(6, 4) and not branch_f(7, 4) and not branch_f(4, 4), "F boundary")
    # To avoid ambiguous square-root cancellation compute twice x = -a+sqrt(a^2+4d).
    for d in range(2, 34):
        for r in range(1, 17):
            m = d + r
            a = m - 1  # @P12
            q = a * a + 4 * d  # @P13
            x = (-a, 1)
            ck(times(x, plus((2 * a, 0), x), q) == (4 * d, 0), "compression root")
            ck(signs(x, q) > 0 and signs(plus((2, 0), scale(-1, x)), q) > 0, "concentration")
            t = m + d - 1  # @P14
            # compressed (unnormalized constant-on-B) ground row, multiplied by 4d
            ck(times(plus((2 * (t - d), 0), x), x, q) == (4 * d, 0), "constant block row")
            h = plus((2 * (r - 1), 0), x)  # twice h; also twice C diagonal
            g = plus((2 * (2 * r - 2), 0), x)  # @P15
            dr = plus(times(h, g, q), (-4 * d * r, 0))  # @P16
            ds = plus(times(h, plus(h, (-2, 0)), q), (-4 * d, 0))  # @P17
            if d == r == 2:
                ck(signs(dr, q) == 0, "exceptional determinant")
            if branch_r(d, r):
                ck(signs(dr, q) > 0 and signs(plus(h, (-2, 0)), q) >= 0, "rank-one PSD")
            if branch_f(d, r):
                ck(signs(ds, q) > 0, "Fourier Schur")
            if branch_r(d, r) or branch_f(d, r):
                ck(signs(plus(times(h, h, q), (-4 * d, 0)), q) >= 0, "single-column minor")
            if r >= 4 and (r - 1) * (r - 2) >= d + 1:
                ck(all(branch_r(e, r) or branch_f(e, r) for e in (d, d + 1)), "threshold")
            # Cross-multiply the two-root identity in the formal basis (1,U,V,UV).
            # U=2x+a, V=2y+m. Multiply [a-m -U+V] by [2m-a-m+U+V].
            c, e = a - m, m - a
            newrad = m * m + 4 * (d + 1)  # @P18
            target = (4 + 2 * a, -2, 0, 0)
            ck((c * e - q + newrad, c - e, c + e, 0) == target, "deficit")


def graphcodes():
    counts = []
    for n in range(2, 5):
        edges = list(itertools.combinations(range(n), 2))
        perm = list(itertools.permutations(range(n)))
        types = set()
        for mask in range(1 << len(edges)):
            pairs = [edges[j] for j in range(len(edges)) if (mask >> j) & 1]  # @P19
            if len(set(itertools.chain.from_iterable(pairs))) != n:
                continue
            canon = min(tuple(sorted(tuple(sorted((p[a], p[b]))) for a, b in pairs)) for p in perm)
            types.add(canon)
        counts.append(sorted((len(g), tuple(sorted(sum(i in e for e in g) for i in range(n)))) for g in types))
    ck(counts[0] == [(1, (1, 1))] and counts[1] == [(2, (1, 1, 2)), (3, (2, 2, 2))], "n=2,3")
    four = [(2, (1, 1, 1, 1)), (3, (1, 1, 1, 3)), (3, (1, 1, 2, 2)), (4, (1, 2, 2, 3))]
    four.extend([(4, (2, 2, 2, 2)), (5, (2, 2, 3, 3)), (6, (3, 3, 3, 3))])
    ck(counts[2] == four, "n=4 classification")


def chirps():
    for d in range(1, 30):
        parity = d % 2  # @P20
        phase = lambda j: (j * (j + parity)) % (2 * d)  # @P21
        for j in range(d):
            ck(phase(j) == phase(j + d), "chirp periodicity")
        for h in range(1, d):
            # A full arithmetic coset of a nontrivial finite subgroup sums to zero.
            vals = Counter((phase(j + h) - phase(j)) % (2 * d) for j in range(d))  # @P22
            mult = math.gcd(h, d)
            stride = 2 * mult  # @P23
            c = phase(h) % stride
            ck(vals == {i: mult for i in range(c, 2 * d, stride)}, "autocorrelation")
        for h in range(d):
            ck(sum((j * h) % d == 0 for j in range(d)) == math.gcd(h, d), "Fourier orthogonality")
        # Gauge with positive Fourier block: L-dI exchanges top/bottom components with positive sign.
        ck(d - 1 >= 0, "cone chirp scalar")
    # Incidence gram I+J on a triangle; test all small real vectors, then terminal Rayleigh witness.
    for a, b, c in itertools.product(range(-2, 3), repeat=3):
        edges = (a + b) ** 2 + (b + c) ** 2 + (a + c) ** 2  # @P24
        ck(edges == a*a + b*b + c*c + (a+b+c)**2, "triangle form")


def reduce_poly(a, modulus):
    a = list(a)
    while len(a) >= len(modulus):
        t = a[-1]
        offset = len(a)-len(modulus)
        for j, v in enumerate(modulus):
            a[offset+j] -= t*v
        a.pop()
    return a + [0] * (len(modulus)-1-len(a))


def cycs():
    """Roots of unity as integer polynomials modulo the cyclotomic polynomial."""
    mods = {}
    for n in range(1, 29):
        p = [-1] + [0] * (n-1) + [1]
        for t in range(1, n):
            if n % t:
                continue
            f = mods[t]
            q = [0] * (len(p)-len(f)+1)
            for z in reversed(range(len(q))):
                q[z] = p[z+len(f)-1]
                for j, v in enumerate(f):
                    p[z+j] -= q[z]*v
            ck(not any(p), "cyclotomic exact division")
            p = q
        mods[n] = p
    for d in range(1, 15):
        n = 2*d
        def co(exps):
            row = [0] * n
            for a, coeff in exps:
                row[a % n] += coeff
            return reduce_poly(row, mods[n])
        phase = [(i*i + i*(d%2)) % n for i in range(d)]
        # r distinct nonconstant columns yield dI; the repeated column has Gram dJ.
        for a in range(d):
            for b in range(d):
                e = [(2*(a-b)*j, 1) for j in range(d)]  # @P32
                ck(co(e) == co([(0, d*int(a==b))]), "Gram Fourier columns")
        top = [[(phase[j] + 2*k*j) % n for j in range(d)] for k in range(d)]  # @P33
        for k in range(d):
            ck(co([(a-b,1) for a in top[k] for b in top[k]]) == co([(0,d)]), "flat upper half")
        for j in range(d):
            a = [(x-2*k*j, 1) for k in range(d) for x in top[k]]  # @P34
            ck(co(a) == co([(phase[j],d)]), "positive upper-eigenvector branch")


def connectivity():
    for m in range(2, 9):
        for d in range(1, m):
            def hedges(size, degree):
                # Vertex 0 is partial. Old clique numbered 1,...,size.
                return set(itertools.combinations(range(1, size+1), 2)) | {(0,j) for j in range(1,degree+1)}
            edges = hedges(m, d)
            # Insert the apex in the label gap immediately after the old d adjacent vertices.
            rel = lambda v: v if v <= d else v+1
            relabeled = {(rel(a), rel(b)) for a,b in edges}
            apex = d+1
            relabeled.update(tuple(sorted((rel(a),apex))) for a in range(m+1))
            ck(relabeled == hedges(m+1,d+1), "cone relabeling")
            cut = m
            for mask in range(1 << (m+1)):
                kept = [j for j in range(m+1) if mask & (1 << j)]
                if len(kept) < 2:
                    continue
                seen = {kept[0]}
                while True:
                    nxt = seen | {a for a in kept for b in seen if tuple(sorted((a,b))) in edges}
                    if seen == nxt:
                        break
                    seen = nxt
                if len(seen) != len(kept):
                    cut = min(cut, m+1-len(kept))
            ck(cut == d, "vertex connectivity")


def seq(k, q):
    # Compute every continuant, even after the first failure of positive definiteness.
    u = (1, 2 * k - 2)  # @P25
    out = [ONE, u]
    for j in range(2, k + 2):
        v = plus(u, (k * q if j == k + 1 else 0, 0))  # @P26
        n = k * k * (q + int(j == 2))  # @P27
        out.append(plus(times(v, out[-1], q), scale(-n, out[-2])))  # @P28
    return out


def match_sum(k, q, j):
    # Independent Leibniz evaluation: only disjoint adjacent transpositions can contribute.
    total = ZERO
    for mask in range(1 << max(0, j-1)):
        if (mask << 1) & mask:
            continue
        term = ONE
        for i in range(j):
            if mask & (1 << i):
                square = k**2 * (q + int(i == 0))  # @P29
                term = scale(-square, term)
            elif i == 0 or not mask & (1 << (i-1)):
                a = 1 + (k*q if i == k else 0)  # @P30
                term = times(term, (a, 2*(k-1)), q)
        total = plus(total, term)
    return total


def radial():
    for q in range(1, 71):
        ck(signs(seq(1, q)[-1], q) == 0, "k=1")
        # determinant of 2(TI-A), equals -2q-2sqrt(q)-3.
        ck(seq(2, q)[-1] == (-2*q-3, -2), "k=2")
        for k in range(3, 26):
            numerator = 2*(k+1)**2 - 10*k  # @P31
            ck(8 * numerator >= (k+1)**2, "bracket minimum")
            if k >= 8 or q >= 64:
                ck(q*numerator**2 >= (k+1)**4, "infinite tail")
    expected = [{3:63}, {4:63}, {4:1,5:62}, {4:1,5:62}, {5:18,6:45}]
    digest = hashlib.sha256()
    for k in range(3, 8):
        hist = Counter()
        for q in range(1, 64):
            nums = seq(k, q)
            ck(nums == [match_sum(k, q, j) for j in range(k+2)], "all orders via matchings")
            bad = [j for j, p in enumerate(nums) if signs(p, q) <= 0]
            ck(bool(bad), "Sylvester obstruction")
            hist[bad[0]] += 1
            digest.update(("%d %d %s\n" % (k, q, nums)).encode("ascii"))
        ck(hist == expected[k-3], "first bad minor")
    return digest.hexdigest()


def audit():
    ck(sys.version_info >= (3, 9), "interpreter")
    gauss()
    blocktest()
    graphcodes()
    chirps()
    cycs()
    connectivity()
    return radial()


# Each edit affects one executable mathematical line; an internal check must reject it, not a crash.
EDITS = [
    ("P01", "+ sq *", "- sq *"), ("P02", "- q *", "+ q *"), ("P03", "(a, -b)", "(a, b)"),
    ("P04", "(0, -1)", "(0, 1)"), ("P05", "+ 2 *", "- 2 *"), ("P06", "3) * z", "2) * z"),
    ("P07", "- 1 +", "+ 1 +"), ("P08", "- 4 +", "- 3 +"), ("P09", "- c -", "+ c -"),
    ("P10", "2 * (r - 1)", "3 * (r - 1)"), ("P11", "<= d - 1", "<= d"),
    ("P12", "m - 1", "m - 2"), ("P13", "+ 4 * d", "+ 3 * d"), ("P14", "d - 1", "d + 1"),
    ("P15", "r - 2", "r - 1"), ("P16", "-4 * d", "-3 * d"), ("P17", "(-2, 0)", "(-20, 0)"),
    ("P18", "d + 1", "d + 2"), ("P19", ") & 1", ") & 2"), ("P20", "d % 2", "1 - d % 2"),
    ("P21", "j + parity", "2*j + parity"), ("P22", "- phase(j)", "+ phase(j)"),
    ("P23", "2 * mult", "1 * mult"), ("P24", "(a + b)", "(a - b)"), ("P25", "2 * k - 2", "2 * k - 1"),
    ("P26", "k + 1", "k"), ("P27", "j == 2", "j == 3"), ("P28", "scale(-n", "scale(n"),
    ("P32", "(a-b)", "(a+b)"), ("P33", "+ 2*k*j", "- 2*k*j"), ("P34", "x-2*k*j", "x+2*k*j"),
    ("P29", "i == 0", "i == 1"), ("P30", "i == k", "i != k"), ("P31", "10*k", "11*k"),
]


def source():
    data = Path(__file__).read_bytes()
    ck(not data.startswith(b"#!") and b"\r" not in data and data.endswith(b"\n"), "source format")
    s = data.decode("ascii")
    ck(max(map(len, s.splitlines())) <= 115, "line width")
    tree = ast.parse(s)
    ck(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "syntax")
    ck(not any(isinstance(n, ast.Constant) and isinstance(n.value, (float, complex)) for n in ast.walk(tree)),
       "literals")
    return s


def mutations():
    original = source()
    audit()
    with tempfile.TemporaryDirectory() as folder:
        for tag, old, new in EDITS:
            lines = original.splitlines(True)
            where = [j for j,s in enumerate(lines) if s.rstrip().endswith("# @" + tag)]
            ck(len(where) == 1, "mutation location " + tag)
            j = where[0]
            ck(lines[j].count(old) == 1 and old != new, "mutation edit " + tag)
            lines[j] = lines[j].replace(old, new)
            p = Path(folder).joinpath(tag + ".py")
            p.write_bytes("".join(lines).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            run = subprocess.run(args + [str(p)], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            ck(run.returncode == 1 and run.stderr.startswith(b"CHECK: ") and not run.stdout, "survivor " + tag)
    print("KILLED %d/%d physical one-line mathematical mutants" % (len(EDITS), len(EDITS)))


if __name__ == "__main__":
    if sys.argv[1:] == ["--mutate"]:
        mutations()
    else:
        ck(not sys.argv[1:], "arguments")
        print("PASS sections 1-5; 315 exact full minor sequences; sha256=" + audit())
