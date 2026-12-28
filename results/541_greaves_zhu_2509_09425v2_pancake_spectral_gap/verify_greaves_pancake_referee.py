"""Independent finite witnesses. The default entry also executes physical one-line mutants."""
import ast
import os
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import factorial
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class MathFailure(Exception):
    pass


def ck(ok, what):
    if not ok:
        raise MathFailure(what)


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def mm(a, b):
    cols = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in a]


def mul(a, b):
    h = [0] * (len(a) + len(b) - 1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            h[i+j] += v*w
    return h


def newton(tr):
    p = [1]
    for d in range(1, len(tr)+1):
        t = -sum(p[d-i] * tr[i-1] for i in range(1, d+1))
        p.append(Q(t, d))
    return p


def cp(a):
    n = len(a)
    b, tr = eye(n), []
    for j in range(n):
        b = mm(a, b)
        tr.append(sum(b[i][i] for i in range(n)))
    return newton(tr)


def ps(a, strict=False):
    """Exact symmetric Schur pivots, accepting a zero pivot only with a zero column."""
    a = [list(map(Q, row)) for row in a]
    for j in range(len(a)):
        v = a[j][j]
        if v < 0 or (strict and not v):
            return False
        if not v:
            if any(a[i][j] for i in range(j+1, len(a))):
                return False
            continue
        for i in range(j+1, len(a)):
            z = Q(a[i][j], v)
            if z:
                for k in range(j+1, len(a)):
                    a[i][k] -= z*a[j][k]
    return True


def shift(a, t):
    return [[x-t*(i == j) for j, x in enumerate(row)] for i, row in enumerate(a)]


def decks(n, m):
    for p in permutations(range(n)):
        for s in product(range(m), repeat=n):
            yield tuple(zip(p, s))


def move(v, k, h, m):
    return tuple((z, (c+h) % m) for z, c in reversed(v[:k])) + v[k:]  # @01


def costab(m):
    # Twice the cosine in four rational cyclotomic cases.
    tab = {2: (2, -2), 3: (2, -1, -1), 4: (2, 0, -2, 0), 6: (2, 1, -1, -2, -1, 1)}
    return tab[m]


def spectra(verbose=False):
    polys = {}
    for n, m in [(2, 2), (2, 3), (2, 4), (2, 6), (3, 2), (3, 3)]:
        states = list(decks(n, m))
        idx = {s: j for j, s in enumerate(states)}
        dim = len(states)
        rows = [[idx[move(s, k, h, m)] for k in range(1, n+1) for h in (-1, 1)] for s in states]
        deg = n if m == 2 else 2*n  # @02
        ck(all(len(set(rr)) == deg for rr in rows), "distinct generators")
        # 2L. By Cayley transitivity all diagonal entries of each power agree.
        vec, tr = [1] + [0]*(dim-1), []
        for j in range(dim):
            vec = [2*n*v-sum(vec[i] for i in rr) for v, rr in zip(vec, rows)]  # @03
            tr.append(dim*vec[0])
        direct = newton(tr)
        pp = list(permutations(range(n)))
        poly = [1]
        for r in product(range(m), repeat=n):
            block = [[2*n*x for x in row] for row in eye(len(pp))]
            for i, p in enumerate(pp):
                for k in range(1, n+1):
                    j = pp.index(p[:k][::-1] + p[k:])
                    t = sum(r[l] for l in p[:k]) % m  # @04
                    block[i][j] -= costab(m)[t]  # @05
            poly = mul(poly, cp(block))
        ck(poly == direct and direct[-1] == 0 and direct[-2] != 0, "full vs all Fourier characteristic roots")
        polys[n, m] = direct
        if (n, m) == (2, 2):
            expected = [1]
            for f in [[1, 0], [1, -8], [1, -4], [1, -4], [1, -8, 8], [1, -8, 8]]:
                expected = mul(expected, f)
            ck(expected == direct, "eight-cycle scale")
        if (n, m) == (2, 6):
            # q=2: Gu's adjacency gap is exactly 1; certify no root between 0 and 1.
            for r in product(range(m), repeat=2):
                x, y = r
                t = costab(m)[(x+y) % m]
                b = [[4-costab(m)[x], -t], [-t, 4-costab(m)[y]]]
                if x or y:
                    ck(ps(shift(b, 1)), "Gu lower bound")
            ck(sum(direct) == 0, "Gu attainment")
        if verbose:
            print("full/Fourier charpoly of 2L: n=%d m=%d degree=%d linear=%d" % (n, m, dim, direct[-2]))

    # Divisibility including multiplicities for the reduction 6 -> 3.
    work = list(polys[2, 6])
    base = polys[2, 3]
    for i in range(len(work)-len(base)+1):
        t = work[i]
        for j, b in enumerate(base):
            work[i+j] -= t*b
    ck(not any(work), "cover characteristic inclusion")
    for n in (2, 3, 4):
        pp = list(permutations(range(n)))
        a = [[n*v for v in r] for r in eye(len(pp))]
        for i, p in enumerate(pp):
            for k in range(1, n+1):
                a[i][pp.index(p[:k][::-1]+p[k:])] -= 1
        d = len(pp)
        basis = [[int(i == j)-int(i == d-1) for j in range(d-1)] for i in range(d)]
        gap = 2 if n == 2 else 1
        rest = mm(list(zip(*basis)), mm(shift(a, gap), basis))
        ck(ps(rest) and not ps(rest, strict=True), "ordinary Cesi full gap")


def descriptor(v, i, m):
    if i == len(v)-1:
        return ("B",) + v[-1]  # @06
    (x, u), (y, w) = v[i:i+2]
    (a, s), (b, t) = sorted(((x, u), (y, w)))
    diff = (t-s) % m  # @07
    bit = ((x == b) + s) % 2  # @08
    return ("I", a, b, diff, bit)


def shrink(v, key):
    if key[0] == "B":
        return v[:-1]
    return tuple(t for t in v if t[0] != key[2])  # @09


def expand(w, key, m):
    if key[0] == "B":
        return w + (key[1:],)
    _, a, b, diff, bit = key
    seq = []
    for x, s in w:
        if x != a:
            seq.append((x, s))
            continue
        unit = ((a, s), (b, (s+diff) % m))
        seq.extend(unit[::-1] if (s+bit) % 2 else unit)
    return tuple(seq)


def bonds(verbose=False):
    for n, m in [(2, 2), (2, 4), (2, 6), (3, 2), (3, 4), (3, 6), (4, 2)]:
        fibres = defaultdict(set)
        jumps = 0
        for v in decks(n, m):
            count = Counter()
            for i in range(n):
                key = descriptor(v, i, m)
                w = shrink(v, key)
                ck(len(w) == n-1 and expand(w, key, m) == v, "bond expansion")
                ck(w not in fibres[key], "bond injection")
                fibres[key].add(w)
                cuts = []
                for k in range(1, n+1):
                    if k == i+1:
                        continue
                    z = k-int(k > i+1)  # @10
                    cuts.append(z)
                    for h in (-1, 1):
                        q = move(v, k, h, m)
                        ck(key in [descriptor(q, j, m) for j in range(n)], "bond move invariance")
                        ck(shrink(q, key) == move(w, z, h, m), "retained edge commutation")
                        count[k, h] += 1
                        jumps += 1
                ck(cuts == list(range(1, n)), "smaller lengths")
            ck(len(count) == 2*n and set(count.values()) == {n-1}, "outgoing multiplicity")
        size = factorial(n-1)*m**(n-1)  # @11
        ck(all(len(w) == size for w in fibres.values()), "full smaller alphabets")
        ck(size*len(fibres) == n*factorial(n)*m**n, "norm multiplicity")
        if verbose:
            print("bond n=%d m=%d fibres=%d retained-directed=%d" % (n, m, len(fibres), jumps))


def pos(i, k):
    return k+1-i if i <= k else i  # @12


def ty(z, p, q):
    n = len(z)-1
    l = min(p, q)
    d = abs(p-q)
    e = 1 if p > q else -1
    return -z[n+1-l]+e*z[d]  # @13


def signed(verbose=False):
    for n in range(2, 9):
        for p, q in permutations(range(1, n+1), 2):
            l, d = min(p, q), abs(p-q)
            e = 1 if p > q else -1
            lf, lg = n*(d == 1), n*(l == 1)
            for k in range(1, n+1):
                a, b = pos(p, k), pos(q, k)
                sg = (-1)**(int(p <= k)+int(q <= k))  # @14
                lf -= sg*(abs(a-b) == 1)
                lg -= sg*(min(a, b) == 1)
            ck(lf == int(d == 1)+int(l == 1) and lg == n*(l == 1), "two-charge F,G")
            for col in range(1, n+1):
                z = [int(i == col) for i in range(n+1)]
                jz = [0]+[(n-j)*z[j]-sum(z[n+1-j:]) for j in range(1, n+1)]  # @15
                lhs = sum((-1)**(p <= k)*ty(z, pos(p, k), pos(q, k)) for k in range(1, n+1))
                first = (l-1)*ty(z, p, q)
                mid = sum(-e*z[n+1-u]+z[l+d-u] for u in range(1, d+1))  # @16
                end = sum(z[n+1-w]+e*z[d] for w in range(1, n+2-l-d))  # @17
                ck(lhs == first+mid+end == ty(jz, p, q), "signed three sums and intertwining")
                if col == 1:
                    ck(ty(z, p, q) == e*(d == 1), "projected signed adjacency")
    for n in (2, 3, 4):
        # Actual colour sums on EVERY indicator, Fourier subset and permutation.
        rows = defaultdict(Counter)
        pp = list(permutations(range(n)))
        subsets = [r for j in range(1, n+1) for r in combinations(range(n), j)]
        for v in decks(n, 2):
            p = tuple(x for x, s in v)
            colors = dict(v)
            for i in range(n):
                key = descriptor(v, i, 2)
                for r in subsets:
                    rows[key, r][p] += (-1)**sum(colors[x] for x in r)
        for (key, r), terms in rows.items():
            got = [terms[p] for p in pp]
            if key[0] == "B" and r == (key[1],):
                row = [int(p[-1] == r[0]) for p in pp]
            elif key[0] == "I" and set(r) <= set(key[1:3]):
                row = []
                for p in pp:
                    u, v = p.index(key[1]), p.index(key[2])
                    if len(r) == 1 and r[0] == key[2]:
                        u, v = v, u
                    sign = 1 if len(r) == 2 or u > v else -1
                    row.append(sign*(abs(v-u) == 1))
            else:
                row = [0]*len(pp)
            if any(row):
                j = next(i for i, v in enumerate(row) if v)
                ck(got[j] != 0 and all(x*row[j] == got[j]*y for x, y in zip(got, row)), "projection span")
            else:
                ck(not any(got), "free-color cancellation")
    if verbose:
        print("parity: ordered columns n=2..8; explicit all bond Fourier projections n=2..4")


def hank(n):
    return [[int(i+j >= n-1) for j in range(n)] for i in range(n)]  # @18


def natural(verbose=False):
    for n in range(2, 9):
        h = hank(n)
        wh = [[Q(t, i+1) for t in row] for i, row in enumerate(h)]  # @19
        target = [1]
        for k in range(n):
            lam = Q((-1)**k, k+1)  # @20
            target = mul(target, [1, -lam])
            values = [sum(b*(j+1)**k for j, b in enumerate(row)) for row in wh]
            for _ in range(k):
                values = [b-a for a, b in zip(values, values[1:])]
            ck(set(values) == {factorial(k)*lam}, "polynomial filtration diagonal")
        ck(cp(wh) == target, "exact Hankel spectrum")
        # Contains a unit star; check actual star decomposition and gap on differences e_i-e_n.
        h0 = [[(i+1)*(i == j)-h[i][j] for j in range(n)] for i in range(n)]
        t = [[int(i == j)-int(i == n-1) for j in range(n-1)] for i in range(n)]
        ck(ps(mm(list(zip(*t)), mm(shift(h0, 1), t))), "unsigned star gap")
    for c in [Q(-1), Q(-1, 2), Q(0), Q(1, 2), Q(3, 4), Q(7, 8)]:
        delta = min(Q(1, 2), 1-max(0, c))
        k = int(Q(2, delta))+1
        n = 2*k+3
        h = hank(n)
        a = [[(i+1)*(i == j)-c*h[i][j] for j in range(n)] for i in range(n)]  # @21
        ck(ps([[x-delta*(i+1)*(i == j) for j, x in enumerate(row)] for i, row in enumerate(a)]), "delta W")
        b = shift(a, 1)
        hi = [row[k:] for row in b[k:]]
        low = [row[:k] for row in b[:k]]
        cut = [row[k:] for row in b[:k]]
        ck(all(not any(row[:-k]) for row in cut), "rectangular support")
        sq = sum(Q(t*t, k+j+1) for row in cut for j, t in enumerate(row))
        ck(sq <= Q(k*k, n+1-k), "weighted Hilbert-Schmidt")
        hi_min = [[x-Q(delta*(i+k+1), 2)*(i == j) for j, x in enumerate(row)] for i, row in enumerate(hi)]
        ck(ps(hi_min), "high block margin")
        # Eliminate high indices first, performing the actual Schur complement on low variables.
        order = list(range(k, n)) + list(range(k))
        work = [[b[i][j] for j in order] for i in order]
        for j in range(n-k):
            w = work[j][j]
            ck(w > 0, "positive Schur pivot")
            for i in range(j+1, n):
                ratio = Q(work[i][j], w)
                for t in range(j+1, n):
                    work[i][t] -= ratio*work[j][t]
        schur = [row[n-k:] for row in work[n-k:]]
        loss = Q(2*k*k, delta*(n+1-k))
        correction = [[low[i][j]-schur[i][j] for j in range(k)] for i in range(k)]
        ck(ps(correction) and ps([[-v for v in row] for row in shift(correction, loss)]), "Schur loss")
        ck(ps(shift(a, 1-loss)) and a[0][0] == 1, "Lemma 1 enclosure")
    if verbose:
        print("W^-1H exact n=2..8; six rational Schur tests, c=-1 through 7/8")


def incidence(n):
    pts = [(a, b) for a, b in combinations(range(1, n+1), 2)]
    d = [b-a for a, b in pts]  # @22
    cross = [[0]*len(pts) for v in pts]
    both = [[0]*len(pts) for v in pts]
    for i, (a, b) in enumerate(pts):
        for k in range(a, n+1):
            z = tuple(sorted((pos(a, k), pos(b, k))))
            table = cross if k < b else both  # @23
            table[i][pts.index(z)] += 1
        # These are explicit directed multiplicities, not just neighbour sets.
        count = n+1-b  # @24
        t = Counter({(j, j+d[i]): 1 for j in range(1, count+1)})
        ck(t == Counter({v: both[i][j] for j, v in enumerate(pts) if both[i][j]}), "containing star")
        c = Counter({(u, b): 1 for u in range(1, d[i]+1)})  # @25
        ck(c == Counter({v: cross[i][j] for j, v in enumerate(pts) if cross[i][j]}), "cross destinations")
        ck(set(y-x for x, y in c) == set(range(a, a+d[i])), "new distances")
    ck(cross == list(map(list, zip(*cross))) and both == list(map(list, zip(*both))), "incidence symmetry")
    return pts, d, cross, both


def pair(verbose=False):
    for n in range(2, 10):
        pts, d, cross, both = incidence(n)
        for k in range(1, n):
            rows = [r for i, r in enumerate(cross) if d[i] <= k]
            ck(max(map(sum, rows)) <= k and max(map(sum, zip(*rows))) <= k, "truncated row/column bounds")
    for n, c in [(2, Q(1, 2)), (4, Q(0)), (5, Q(1, 2)), (7, Q(3, 4)), (6, Q(9, 10))]:
        pts, d, cross, both = incidence(n)
        dim = len(pts)
        diag = [sum(r)+d[i] for i, r in enumerate(both)]  # @26
        a = [[diag[i]*(i == j)-both[i][j]-c*cross[i][j] for j in range(dim)] for i in range(dim)]  # @27
        vpot = [t*(1-c) for t in d]  # @28
        ck(ps([[x-vpot[i]*(i == j) for j, x in enumerate(row)] for i, row in enumerate(a)]), "eq3 Loewner")
        ck([sum(row) for row in a] == vpot, "sharp row potential")
        for i, (_, b) in enumerate(pts):
            # Homogenized (4): 4A+2I-h e_i e_i' >= 0. Covers all vectors, not just samples.
            mat = [[4*x+2*(s == t) for t, x in enumerate(row)] for s, row in enumerate(a)]
            mat[i][i] -= n+1-b
            ck(ps(mat), "eq4 unit-form PSD")
        for k in range(1, n):
            idx = [int(t <= k) for t in d]
            # E-Udiag+2cS_U = noncross energy + cc-outside residual + nonnegative U-U transfers.
            # The outside residual is a diagonally dominant symmetric M-matrix.
            rem = [[(1-idx[i])*(1-idx[j])*(d[i]*(i == j)-c*cross[i][j]) for j in range(dim)]
                   for i in range(dim)]
            nc = [[sum(both[i])*(i == j)-both[i][j] for j in range(dim)] for i in range(dim)]
            ck(ps(rem) and ps(nc), "discarded energies")
            for i, j in product(range(dim), repeat=2):
                lhs = a[i][j]-idx[i]*d[i]*(i == j)+c*(idx[i]+idx[j])*cross[i][j]
                ck(lhs == rem[i][j]+nc[i][j]+c*idx[i]*idx[j]*cross[i][j], "last lower bound")
        lo, hi = Q(0), Q(n+1)
        for _ in range(12):
            mid = Q(lo+hi, 2)  # @29
            if ps(shift(a, mid), strict=True):
                lo = mid
            else:
                hi = mid
        ck(ps(shift(a, lo), strict=True) and not ps(shift(a, hi), strict=True), "least root bracket")
        ck(hi-lo == Q(n+1, 4096), "bracket width")
        if verbose:
            print("pair n=%d c=%s min in (%s,%s]" % (n, c, lo, hi))


def cover(verbose=False):
    for m, n in [(3, 2), (3, 3), (5, 2)]:
        img = lambda v: tuple((x, s % m) for x, s in v)
        counts = Counter()
        for w in decks(n, 2*m):
            v = img(w)
            counts[v] += 1
            for k, h in product(range(1, n+1), (-1, 1)):
                ck(img(move(w, k, h, 2*m)) == move(v, k, h, m), "coloured cover intertwining")
        ck(len(counts) == factorial(n)*m**n and set(counts.values()) == {2**n}, "cover degree")
    for m in range(4, 22, 2):
        active = set(range(m))-{0, m//2}  # @30
        for x in active:
            for y in range(m):
                group1 = y not in active or (x+y) % m in active  # @31
                if group1:
                    ck({x, (x+y) % m} <= active, "single-mark active subset sums")
                else:
                    ck(y in active and (x+y) % m in {0, m//2}, "inactive pair sum")
    # Direct marked-fibre incidence and absolute multipliers, including charge sums 0 and m//2.
    for m in (4, 6):
        n = 4
        pp = list(permutations(range(n)))
        twice = costab(m)
        active = set(range(m))-{0, m//2}
        rho = max(abs(twice[i]) for i in active)
        for x, y in product(sorted(active), range(m)):
            single = (x+y) % m in active
            for k in range(1, n+1):
                sent = defaultdict(set)
                groups = defaultdict(set)
                for p in pp:
                    f = lambda q: (q.index(0),) if single else tuple(sorted((q.index(0), q.index(1))))
                    v, w = f(p), f(p[:k][::-1]+p[k:])
                    sent[v].add(w)
                    groups[v].add(p[:k][::-1]+p[k:])
                    touched = sum(t < k for t in v)
                    cap = rho if touched == 1 else 2
                    z = x*(0 in p[:k])+y*(1 in p[:k])
                    ck(abs(twice[z % m]) <= cap, "absolute transfer ceiling")
                for v, targets in sent.items():
                    ck(len(targets) == 1, "fibre has unique target")
                    dest = next(iter(targets))
                    ck(groups[v] == {p for p in pp if f(p) == dest}, "transport bijects entire fibres")
    if verbose:
        print("intertwining cover spectra by constant-fibre lift: (6,3),(10,5); even residue cases m=4..20")


SUITES = dict(S=spectra, B=bonds, T=signed, H=natural, P=pair, C=cover)
# Each pair replaces an actual mathematical expression at a single uniquely tagged executable line.
MUT = [
    ("S", "01", "c+h", "c"), ("S", "02", "n if", "2*n if"),
    ("S", "03", "2*n*v", "n*v"), ("S", "04", "p[:k]", "p[:k-1]"),
    ("S", "05", "-=", "+="), ("B", "06", "v[-1]", "v[0]"),
    ("B", "07", "(t-s)", "(t+s)"), ("B", "08", "+ s", "+ 0"),
    ("B", "09", "key[2]", "key[1]"), ("B", "10", "int(k > i+1)", "0"),
    ("B", "11", "**(n-1)", "**n"), ("T", "12", "i <= k", "i < k"),
    ("T", "13", "+e*z[d]", "-e*z[d]"), ("T", "14", "+int(q <= k)", "+0"),
    ("T", "15", "-sum", "+sum"), ("T", "16", "-e*z", "e*z"),
    ("T", "17", "+e*z", "-e*z"), ("H", "18", ">= n-1", "> n-1"),
    ("H", "19", "i+1", "i+2"), ("H", "20", "k+1", "k+2"),
    ("H", "21", "i+1", "i"), ("P", "22", "b-a", "b-a+1"),
    ("P", "23", "k < b", "k <= b"), ("P", "24", "n+1-b", "n-b"),
    ("P", "25", "d[i]+1", "d[i]"), ("P", "26", "+d[i]", "+2*d[i]"),
    ("P", "27", "-c*cross", "+c*cross"), ("P", "28", "1-c", "1+c"),
    ("P", "29", "lo+hi", "2*lo+hi"), ("C", "30", "m//2", "1"),
    ("C", "31", "(x+y) % m", "(x-y) % m"),
]


def mutations():
    path = Path(__file__)
    data = path.read_bytes()
    src = data.decode("ascii")
    ck(b"\r" not in data and data.endswith(b"\n") and not src.startswith("#!"), "source format")
    ck(max(map(len, src.splitlines())) <= 115, "line width")
    tree = ast.parse(src)
    ck(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "exact AST")
    constants = [n.value for n in ast.walk(tree) if isinstance(n, ast.Constant)]
    ck(all(isinstance(v, (int, str, bytes, type(None))) for v in constants), "exact constants")
    flags = ["-B", "-S"] + ["-O"]*sys.flags.optimize
    with tempfile.TemporaryDirectory() as tmp:
        for suite, tag, old, new in MUT:
            ls = src.splitlines()
            matches = [i for i, line in enumerate(ls) if line.endswith("# @"+tag)]
            ck(len(matches) == 1, "mutation location")
            i = matches[0]
            ck(ls[i].count(old) == 1, "mutation expression")
            ls[i] = ls[i].replace(old, new)
            out = Path(os.path.join(tmp, "mutant_"+tag+".py"))
            out.write_bytes(("\n".join(ls)+"\n").encode("ascii"))
            p = subprocess.run([sys.executable]+flags+[str(out), suite, str(sys.flags.optimize)],
                               stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            ck(p.returncode == 73 and p.stdout.startswith(b"MATH-KILL:") and not p.stderr, "survivor/error "+tag)
            print("physical "+tag+" "+p.stdout.decode("ascii").strip())
    print("physical mutations killed: %d/%d" % (len(MUT), len(MUT)))


def main():
    if len(sys.argv) == 3:
        ck(sys.flags.dont_write_bytecode and sys.flags.no_site and sys.flags.optimize == int(sys.argv[2]),
           "child interpreter flags")
        try:
            SUITES[sys.argv[1]]()
        except MathFailure as e:
            print("MATH-KILL:"+str(e))
            return 73
        return 0
    for f in SUITES.values():
        f(True)
    mutations()
    print("PASS (finite checks, not an asymptotic proof)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
