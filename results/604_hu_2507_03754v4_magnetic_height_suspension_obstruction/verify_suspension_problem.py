"""Exact certificates for magnetic height and suspension; no external dependencies."""
import itertools
import os
import subprocess
import sys
import tempfile
from collections import Counter
from math import gcd
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Wrong(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Wrong(label)


def qsign(a, b, q):
    if b == 0:
        return (a > 0) - (a < 0)
    if b < 0:
        return -qsign(-a, -b, q)
    if a >= 0:
        return 1
    return (b*b*q > a*a) - (b*b*q < a*a)


def prod(u, v, q):
    a, b = u
    c, e = v
    return a*c + q*b*e, a*e + b*c


def tri_minor(k, q):
    old = (1, 0)
    now = (1, 2*k-2)
    for j in range(2, k+2):
        a = 1 + (k*q if j == k+1 else 0)
        b = 2*k-2
        c = k*k*(q + int(j == 2))
        left, right = prod(now, (a, b), q)
        val = (left-c*old[0], right-c*old[1])
        if qsign(val[0], val[1], q) <= 0:
            return j
        old, now = now, val
    return 0


def leaf_det(m, z):
    t = 2*m-3
    return z*((m-1+z)*(t-1+z)-(m-1))-(t-1+z)


def leaf_factor(m, z):
    return (m+z-2)*(z*z+(2*m-3)*z-2)


def core_det(m, d, z):
    return z*(m-1+z)-d


def predicates(d, r):
    first = r >= 2 and (r-1)*(2*r-2) >= d*r
    fourier = 2 <= r <= d-1 and (r-1)*(r-2) >= d
    return first, fourier


def real_residual(d, r, t, s):
    # x=t/s. Return s-squared times the two Schur numerator margins.
    h = (r-1)*s+t
    rank_one = h*((2*r-2)*s+t)-d*r*s*s
    fourier = h*(h-s)-d*s*s
    return rank_one, fourier


def root_bracket(a, b, den):
    # The root of z(z+a)=b lies in [lo/den,(lo+1)/den).
    lo, hi = 0, (b+1)*den
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid*(mid+a*den) <= b*den*den:
            lo = mid
        else:
            hi = mid
    return lo


def lane(m, d):
    # Coefficients (a,b) on base and cone.
    a = 2*m-3 if d == 1 else m-1
    b = 2 if d == 1 else d
    return (a, b), (m, d+1)


def leading_pd(mat):
    # Symmetric rational-free Schur pivots, positive scalings only.
    a = [row[:] for row in mat]
    while a:
        p = a[0][0]
        if p <= 0:
            return False
        b = [[p*a[i][j]-a[i][0]*a[0][j] for j in range(1, len(a))] for i in range(1, len(a))]
        h = 0
        for row in b:
            for ent in row:
                h = gcd(h, ent)
        if h > 1:
            b = [[v//h for v in row] for row in b]
        a = b
    return True


def phase_checks(d):
    # Autocorrelation phases mod 2d reduce to a complete nontrivial character sum.
    z = [j*j+(d % 2)*j for j in range(2*d)]
    for h in range(1, d):
        step = 2*h
        counts = Counter((z[j+h]-z[j]-z[h]) % (2*d) for j in range(d))
        g = gcd(step, 2*d)
        expected = {s: g//2 for s in range(0, 2*d, g)}
        check(counts == expected and len(counts) > 1, "Fourier chirp character")
    check(all((z[j+d]-z[j]) % (2*d) == 0 for j in range(d)), "chirp periodicity")


def algebra():
    for a in range(-15, 16):
        for b in range(-8, 9):
            for q in (1, 4, 9):
                w = a+b*{1: 1, 4: 2, 9: 3}[q]
                check(qsign(a, b, q) == (w > 0)-(w < 0), "ordered quadratic ring")
    check(prod((2, 3), (-5, 7), 11) == (221, -1), "quadratic multiplication")
    expect = [{3: 63}, {3: 63}, {4: 63}, {4: 1, 5: 62}, {4: 1, 5: 62}, {5: 18, 6: 45}]
    rows = [dict(Counter(tri_minor(k, q) for q in range(1, 64))) for k in range(2, 8)]
    check(rows == expect, "odd girth leading minors")
    for m in range(3, 34):
        for z in range(-4, 9):
            check(leaf_det(m, z) == leaf_factor(m, z), "leaf factorization")
            for d in range(2, m):
                check(core_det(m, d, z) == z*(m+d-1-(d-z))-d, "compression")
    s = 1000000
    for d in range(1, 71):
        for r in range(1, 40):
            m = r+d
            (a, b), (c, e) = lane(m, d)
            x, y = root_bracket(a, b, s), root_bracket(c, e, s)
            for v, p, f in [(x, a, b), (y, c, e)]:
                check(v*(v+p*s) <= f*s*s < (v+1)*(v+1+p*s), "root isolation")
            if d == 1 and m >= 3:
                check(a == 2*m-3 and b == 2, "leaf coefficients")
                check((y > x) == (m > 3), "sharp leaf cutoff")
            if d >= 2:
                check((a, b, c, e) == (m-1, d, m, d+1), "cone coefficients")
                check(y > x and x < s, "positive gap")
                check((y-x-1)*(m*s+x+y) <= (s-x)*s <= (y-x+1)*(m*s+x+y+2), "gap identity")
                pc, pf = predicates(d, r)
                check(pc == (r >= 2 and 2*(r*r-2*r+1)-d*r >= 0), "rank-one test")
                check(pf == (r >= 2 and r < d and r*r-3*r+2-d >= 0), "Fourier test")
                m1, m2 = real_residual(d, r, x, s)
                check(m1 == (r*s-s+x)*(2*r*s-2*s+x)-d*r*s*s, "second block")
                check(m2 == (r*s-s+x)*(r*s-2*s+x)-d*s*s, "Fourier residual")
                check((not pc or m1 > 0) and (not pf or m2 > 0), "attainment test")
                if r >= 4 and (r-1)*(r-2) >= d+1:
                    check(any((pc, pf)) and any(predicates(d+1, r)), "common threshold")
    check(leaf_factor(4, 0) == -4 and core_det(5, 2, 0) == -2, "five vertices")
    check(271**2 < 2*192**2 and 17*8**2 < 33**2, "paw girth counterexample")
    for d in range(1, 51):
        phase_checks(d)
    check(leading_pd([[4, 2], [2, 5]]) and not leading_pd([[1, 2], [2, 4]]), "exact pivots")


def edge_list(n):
    return list(itertools.combinations(range(n), 2))


def adjacency(n, edges, mask):
    a = [set() for _ in range(n)]
    for k, (i, j) in enumerate(edges):
        if (mask >> k) & 1:
            a[i].add(j)
            a[j].add(i)
    return a


def bfs(a):
    seen = {0}
    q = [0]
    tree = []
    for i in q:
        for j in sorted(a[i]-seen):
            seen.add(j)
            q.append(j)
            tree.append(tuple(sorted((i, j))))
    return q, tree


def local_upper(a, i):
    # Cone compression on v and its normalized neighbor sum including the apex.
    ns = a[i]
    k = len(ns)+1
    degsum = len(a) + sum(len(a[j])+1 for j in ns)
    edge2 = 2*len(ns) + sum(len(ns & a[j]) for j in ns)
    return k, degsum+edge2


def cap(a, i, t, den):
    # Certify U <= 1+t/den (U=smaller compression eigenvalue).
    k, tr = local_upper(a, i)
    v = t+den
    if v >= k*den or k*v >= tr*den:
        return True
    return (k*den-v)*(tr*den-k*v) <= k*k*den*den


def signed_lower(a, tree, t, den):
    n = len(a)
    extra = [(i, j) for i in range(n) for j in sorted(a[i]) if i < j and (i, j) not in tree]
    g = [[0]*n for _ in range(n)]
    for i in range(n):
        g[i][i] = len(a[i])*den-t
    for i, j in tree:
        g[i][j] = g[j][i] = den
    for bits in range(1 << len(extra)):
        for k, (i, j) in enumerate(extra):
            g[i][j] = g[j][i] = den if (bits >> k) & 1 else -den
        if leading_pd(g):
            return True
    return False


def psd(mat):
    a = [row[:] for row in mat]
    while a:
        p = a[0][0]
        if p < 0:
            return False
        if p == 0:
            if any(a[0]):
                return False
            a = [row[1:] for row in a[1:]]
            continue
        b = [[a[i][j]*p-a[i][0]*a[0][j] for j in range(1, len(a))] for i in range(1, len(a))]
        h = 0
        for row in b:
            for v in row:
                h = gcd(h, v)
        a = [[v//max(1, h) for v in row] for row in b]
    return True


def equality_by_edge(a):
    # Upper bound in the base by an adjacent-pair principal minor;
    # lower bound in the cone by a real signing at the resulting integer level.
    n = len(a)
    edges = [(i, j) for i in range(n) for j in sorted(a[i]) if i < j]
    for u in range(1, min(map(len, a))+1):
        if any(len(ns) < u for ns in a):
            return False
        if not any((len(a[i])-u)*(len(a[j])-u) <= 1 for i, j in edges):
            continue
        h = [[0]*(n+1) for _ in range(n+1)]
        for i in range(n):
            h[i][i] = len(a[i])-u
            h[i][n] = h[n][i] = 1
        if min(h[i][i] for i in range(n)) == 0:
            continue
        h[n][n] = n-u-1
        for bits in range(1 << len(edges)):
            for k, (i, j) in enumerate(edges):
                h[i][j] = h[j][i] = 1 if (bits >> k) & 1 else -1
            if psd(h):
                return True
    return False


def scan(n):
    edges = edge_list(n)
    index = {e: j for j, e in enumerate(edges)}
    maps = [[1 << index[tuple(sorted((p[i], p[j])))] for i, j in edges]
            for p in itertools.permutations(range(n))]
    seen = set()
    counts = Counter()
    strict = []
    for mask in range(1 << len(edges)):
        if mask in seen:
            continue
        inds = [i for i in range(len(edges)) if (mask >> i) & 1]
        seen.update(sum(m[j] for j in inds) for m in maps)
        a = adjacency(n, edges, mask)
        path, tree = bfs(a)
        if len(path) < n:
            continue
        counts["all"] += 1
        deg = sorted(map(len, a))
        if len(inds) == n-1 or min(deg) == n-1 or min(deg) == max(deg) == 2 or n <= 4:
            counts["equal"] += 1
            continue
        if n == 6 and deg == [3]*6:
            # K3,3 identification: every neighbour is adjacent to all vertices of the other part.
            side = set(range(n))-a[0]
            if all(a[j] == a[0] for j in side):
                counts["equal"] += 1
                continue
        if equality_by_edge(a):
            counts["equal"] += 1
            continue
        den = 8192
        lo, hi = -den, min(deg)*den
        while hi-lo > 1:
            mid = (hi+lo)//2
            if any(cap(a, i, mid, den) for i in range(n)):
                hi = mid
            else:
                lo = mid
        if any(cap(a, i, hi, den) for i in range(n)) and signed_lower(a, tree, hi, den):
            counts["strict"] += 1
            strict.append(mask)
        else:
            counts["unclassified"] += 1
    return counts, strict


def main_checks():
    algebra()
    print("Algebra: clique compression, two realizations, leaf quotient, limit and gap identities pass.")
    print("Chirps: 50 orders. Odd-girth minors: 378 integer parameter pairs pass.")
    table = []
    for n in range(2, 7):
        v, strict = scan(n)
        table.append((v["all"], v["equal"], len(strict), v["unclassified"]))
        print("n=%d all=%d equality=%d strict=%d unclassified=%d strict_masks=%s" %
              (n, v["all"], v["equal"], len(strict), v["unclassified"], str(strict)))
    check([x[0] for x in table] == [1, 2, 6, 21, 112], "orbit enumeration")
    check(all(x[0] == sum(x[1:]) for x in table), "partition")
    check(table[3][2] > 0 and table[4][2] > 0, "nontrivial counterexamples")


# A rule replaces exactly one actual source line. Partial strings are used so the catalogue
# does not itself contain the full executable line. Each change is mathematical, not a parse error.
RULES = [
    ("if b == 0:", "b == 0", "b == 1"),
    ("if b < 0:", "b < 0", "b < -1"),
    ("if a >= 0:", "a >= 0", "a >= -1"),
    ("return (b*b*q >", "b*b*q >", "b*b*q >="),
    ("return a*c + q*b*e", "q*b*e", "b*e"),
    ("return a*c + q*b*e", "b*c", "b+c"),
    ("old = (1, 0)", "(1, 0)", "(0, 1)"),
    ("now = (1, 2*k-2)", "2*k-2", "2*k-1"),
    ("a = 1 + (k*q", "j == k+1", "j == k"),
    ("b = 2*k-2", "2*k-2", "2*k-1"),
    ("c = k*k*(q", "j == 2", "j == 3"),
    ("val = (left-c", "right-c", "right+c"),
    ("t = 2*m-3", "2*m-3", "2*m-4"),
    ("return z*((m-1+z)", "(m-1+z)", "(m+z)"),
    ("return (m+z-2)*", "z*z+", "z*z-"),
    ("return z*(m-1+z)-d", "-d", "+d"),
    ("first = r >=", "2*r-2", "2*r-1"),
    ("fourier = 2 <=", "(r-2)", "(r-1)"),
    ("h = (r-1)*s+t", "r-1", "r-2"),
    ("rank_one = h*", "d*r*s*s", "d*s*s"),
    ("fourier = h*", "h-s", "h+s"),
    ("if mid*(mid+a*den)", "a*den", "a+den"),
    ("a = 2*m-3 if d", "2*m-3", "2*m-4"),
    ("b = 2 if d", "2 if", "1 if"),
    ("return (a, b), (m, d+1)", "d+1", "d+2"),
    ("if p <= 0:", "p <= 0", "p < 0"),
    ("b = [[p*a[i][j]", "-a[i][0]", "+a[i][0]"),
    ("z = [j*j+", "(d % 2)*j", "(1-d % 2)*j"),
    ("step = 2*h", "2*h", "h"),
    ("g = gcd(step,", "2*d)", "d)"),
    ("expected = {s: g//2", "g//2", "g"),
    ("edge2 = 2*len(ns)", "2*len(ns)", "4*len(ns)"),
]


def write_bytes(path, b):
    with open(path, "wb") as f:
        f.write(b)


def mutate():
    check(sys.flags.dont_write_bytecode and sys.flags.no_site, "invoke with -B -S")
    text = Path(__file__).read_bytes().decode("ascii")
    real, marker, tail = text.partition("# A rule replaces")
    check(bool(marker), "catalogue boundary")
    flags = ["-B", "-S"] + ["-O"]*sys.flags.optimize
    base = subprocess.run([sys.executable]+flags+[__file__, "--child", str(sys.flags.optimize)],
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
    check(base.returncode == 0 and not base.stdout and not base.stderr, "unmutated child control")
    with tempfile.TemporaryDirectory() as tmp:
        for i, (start, old, new) in enumerate(RULES):
            lines = real.splitlines(True)
            indices = [j for j, line in enumerate(lines) if line.strip().startswith(start)]
            check(len(indices) == 1, "target ambiguity "+str(i+1))
            j = indices[0]
            check(lines[j].count(old) == 1, "mutation ambiguity "+str(i+1))
            lines[j] = lines[j].replace(old, new)
            data = ("".join(lines)+marker+tail).encode("ascii")
            path = os.path.join(tmp, "mutant_%02d.py" % (i+1))
            write_bytes(path, data)
            args = [sys.executable]+flags+[path, "--child", str(sys.flags.optimize)]
            child = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            check(child.returncode == 3 and child.stdout.startswith(b"KILLED:") and not child.stderr,
                  "mutant survived or nonmathematical failure: "+str(i+1)+" "+repr(child.stdout[-160:]))
    print("Physical mathematical line mutants killed: %d/%d; child flags validated." % (len(RULES), len(RULES)))


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        flags_ok = (sys.flags.optimize == int(sys.argv[2]) and sys.flags.dont_write_bytecode and sys.flags.no_site)
        if not flags_ok:
            sys.exit(5)
        try:
            algebra()
            example = [{1}, {0, 2, 3}, {1, 3}, {1, 2}]
            check(local_upper(example, 1) == (4, 20), "neighbor compression")
        except Wrong as reason:
            print("KILLED:"+str(reason))
            sys.exit(3)
    elif sys.argv[1:] == ["--mutate"]:
        mutate()
    else:
        main_checks()
