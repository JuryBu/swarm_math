"""Exact arithmetic companion. Use --table for all requested small-parameter root brackets."""
import ast
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
SCALE = 10 ** 6


def check(ok, tag):
    if not ok:
        raise ValueError("CHECK:" + tag)


# Begin mathematical kernels.
def two(q):
    return q * (q - 1) // 2


def theta(k, m):
    return k * m - 2


def split(k, m, x, z):
    n = k * m
    a = n - m - 2
    b = m + 1
    return x*x - a*x*z - b*(a+1)*z*z


def core(k, m, x, z):
    n = k * m
    return x**3 - (n-3)*x*x*z - (n+k-4)*x*z*z + (k-2)*(n-k)*z**3


def parts(k, m, j):
    return (k-1)*j-1, j, k*(m-j)+1


def envelope(k, m, j, x):
    s, i, b = parts(k, m, j)
    c = x-b+1
    return (x-s+1)*x*c - s*i*c - s*b*x


def residual(k, q):
    return k*(q-1)+1, two(q+1), (q-1)*(2*k-2-q)


def local(k, d):
    r = k-2
    return (r+1)**2*(d-r)-d*d, (d-r-1)*(r*(r+1)-d)


def strict_gap(n, cap, p, z):
    # z*z times f(1)-f(p/z), where f(u)=(n+cap-u)*u.
    return (z-p)*((n+cap-1)*z-p)


def deficit_bound(n, cap):
    return n-1-cap


def ceiling_parts(k, sizes):
    return sum((a+k-1)//k for a in sizes)


def root_floor(poly, k, m):
    # Both polynomials change from nonpositive to positive once on this interval.
    n = k*m
    if poly is core:
        lo = (n-2)*SCALE
    else:
        lo = (n-m-2)*SCALE
    hi = (n-1)*SCALE
    check(poly(k, m, lo, SCALE) <= 0 < poly(k, m, hi, SCALE), "starting bracket")
    while hi-lo > 1:
        mid = (hi+lo)//2
        if poly(k, m, mid, SCALE) <= 0:
            lo = mid
        else:
            hi = mid
    return lo
# End mathematical kernels.


def det(q, x, z=1):
    # An independent Leibniz expansion; quotient entries may be non-symmetric.
    total = 0
    r = len(q)
    for perm in itertools.permutations(range(r)):
        inversions = sum(perm[i] > perm[j] for i in range(r) for j in range(i+1, r))
        prod = (-1)**inversions
        for i, j in enumerate(perm):
            prod *= (x if i == j else 0) - z*q[i][j]
        total += prod
    return total


def anchors():
    check([two(i) for i in range(1, 8)] == [0, 1, 3, 6, 10, 15, 21], "binomial")
    for k, m in ((3, 3), (3, 4), (4, 4), (5, 6), (10, 18)):
        n = k*m
        check(theta(k, m) == n-2, "theta")
        hj = ((0, k-2, 0), (1, k-3, n-k+1), (0, k-2, n-k))
        independent = m+1
        clique = n-independent
        sj = ((clique-1, independent), (clique, 0))
        for x, z in ((-2, 3), (1, 4), (n-2, 1), (n-1, 1)):
            check(split(k, m, x, z) == det(sj, x, z), "split characteristic")
            check(core(k, m, x, z) == det(hj, x, z), "core characteristic")
        for j in (1, 2, m):
            # From j outside singletons and one remaining clique of size 1 mod k.
            b = 1 + (m-j)*k
            s = n-j-b
            check(parts(k, m, j) == (s, j, b), "joined sizes")
            ej = ((s-1, j, b), (s, 0, 0), (s, 0, b-1))
            for x in (1, 3, n-2):
                check(envelope(k, m, j, x) == det(ej, x), "barrier determinant")
    for k in range(3, 13):
        for q in range(1, 2*k-1):
            v, b, gap = residual(k, q)
            check(v == k*q-1-(k-2), "local uncovered deletion")
            check(b == math.comb(q+1, 2) and gap == 2*(v-b), "residual gap")
        for d in range(k-1, 2*k+2):
            a, b = local(k, d)
            check(a == b == (k-1)**2*(d-k+2)-d**2, "local factorization")
    for n, cap, p, z in ((9, 3, 0, 3), (16, 4, 1, 2), (25, 17, 4, 5)):
        gap = (n+cap-1)*z*z-((n+cap)*z-p)*p
        check(strict_gap(n, cap, p, z) == gap > 0, "mass monotonicity")
        check(deficit_bound(n, cap)+cap+1 == n, "minimum degree")
    check(ceiling_parts(3, (1, 4, 6, 7)) == 8, "component slots")
    for f in (split, core):
        v = root_floor(f, 3, 3)
        check(f(3, 3, v, SCALE) <= 0 < f(3, 3, v+1, SCALE), "tight bracket")
    print("anchors: independent determinants, thresholds, deficit, slots, root brackets OK")


def grid():
    pcount = ecount = dcount = 0
    for k in range(3, 51):
        for m in range(k, 2*k-1):
            pcount += 1
            n = k*m
            x = theta(k, m)
            check(split(k, m, x, 1) == m*(m-k)+1 > 0, "split spectral separator")
            check(core(k, m, x, 1) == -(k-2)**2 < 0, "core spectral separator")
            cap = m
            check(deficit_bound(n, cap) < 2*two(m), "residual edge budget")
            # Every threshold barrier and the upper envelope for EVERY maximal component join.
            for j in range(1, m+1):
                ecount += 1
                val = envelope(k, m, j, x)
                check(val < 0 if j == 1 else val > 0, "maximal join screen")
                s, i, b = parts(k, m, j)
                check(s+i+b == n and i+(b+k-1)//k == m+1, "one-slot short")
            for d in range(k-1, 2*(k-2)):
                dcount += 1
                a, b = local(k, d)
                check(a == b >= 0 and d*d < x*(d-k+2), "quadratic local bound")
            for q in range(1, m):
                u, v, gap = residual(k, q)
                check(gap == 2*(u-v) >= 0, "edge induction")
                check(v-q == two(q), "edge descent")
    check(pcount == 1224, "domain endpoints")
    print("grid: %d parameter pairs; %d barrier envelopes; %d small-degree checks" % (pcount, ecount, dcount))



def nine_vertices():
    # Fixed nine-vertex cross-check: at most 280 distinct triangle partitions, no search over arbitrary orders.
    nodes = tuple(range(9))
    pairs = tuple(itertools.combinations(nodes, 2))
    edges = {pair: 1 << i for i, pair in enumerate(pairs)}

    def clique_mask(vs):
        return sum(edges[e] for e in itertools.combinations(sorted(vs), 2))

    partitions = set()
    for a in itertools.combinations(nodes, 3):
        rest = tuple(v for v in nodes if v not in a)
        for b in itertools.combinations(rest, 3):
            c = tuple(v for v in rest if v not in b)
            partitions.add(clique_mask(a) | clique_mask(b) | clique_mask(c))
    check(len(partitions) == 280, "nine vertex partitions")
    core_code = sum(edges[i, j] for i, j in pairs if j < 8 or i == 0)
    split_code = sum(edges[i, j] for i, j in pairs if i < 5)
    for code, count in ((core_code, 29), (split_code, 30)):
        check(bin(code).count("1") == count and not any(code & t == t for t in partitions), "n9 barriers")
    for bits in range(256):
        # Each new vertex is joined to all, or to none, of the preceding vertices.
        cc = tuple(v for v in nodes[1:] if bits & (1 << (v-1)))
        ii = tuple(v for v in nodes if v not in cc)
        code = sum(edges[i, j] for i, j in pairs if j in cc)
        degrees = sorted(sum(c > v for c in cc) for v in ii)
        slots = len(ii) <= 3 and all(d >= 2*j for j, d in enumerate(degrees, 1))
        check(slots == any(code & t == t for t in partitions), "threshold certificate")
    print("nine vertices: 256 threshold sequences x 280 distinct triangle-factor masks checked")

def table():
    print("k m : floor(1e6*rho(split)) floor(1e6*rho(core)); add 1 for the upper endpoint")
    for k in (3, 4, 5, 6, 7, 8, 10):
        for m in range(k, 2*k-1):
            print(k, m, ":", root_floor(split, k, m), root_floor(core, k, m))


MUTATIONS = (
    ("q * (q - 1)", "q * (q + 1)"),
    ("k * m - 2", "k * m - 1"),
    ("a = n - m - 2", "a = n - m - 1"),
    ("b = m + 1", "b = m"),
    ("x*x - a*x*z", "x*x + a*x*z"),
    ("b*(a+1)*z*z", "b*a*z*z"),
    ("(n-3)*x*x*z", "(n-2)*x*x*z"),
    ("(n+k-4)*x*z*z", "(n-k-4)*x*z*z"),
    ("(k-2)*(n-k)*z**3", "(k-1)*(n-k)*z**3"),
    ("x**3 - (n-3)", "x**2 - (n-3)"),
    ("(k-1)*j-1, j", "(k-1)*j, j"),
    ("j, k*(m-j)+1", "j, k*(m-j)-1"),
    ("c = x-b+1", "c = x-b"),
    ("(x-s+1)*x*c", "(x-s)*x*c"),
    ("s*i*c - s*b*x", "s*i*c + s*b*x"),
    ("s*i*c - s*b*x", "s*i*x - s*b*x"),
    ("k*(q-1)+1", "k*q+1"),
    ("two(q+1),", "two(q),"),
    ("(q-1)*(2*k-2-q)", "(q-1)*(2*k-1-q)"),
    ("r = k-2", "r = k-1"),
    ("(d-r)-d*d", "(d-r)+d*d"),
    ("(d-r-1)*(r*(r+1)-d)", "(d-r)*(r*(r+1)-d)"),
    ("(r*(r+1)-d)", "(r*r-d)"),
    ("(z-p)*((n+cap-1)", "(z+p)*((n+cap-1)"),
    ("(n+cap-1)*z-p", "(n+cap)*z-p"),
    ("return n-1-cap", "return n-cap"),
    ("(a+k-1)//k", "a//k"),
    ("return lo", "return hi"),
)


def mutation_test():
    here = pathlib.Path(__file__)
    raw = here.read_bytes()
    check(raw.endswith(b"\n") and b"\r" not in raw and raw.isascii(), "ASCII and LF")
    source = raw.decode("ascii")
    check(max(map(len, source.splitlines())) <= 115, "line width")
    tree = ast.parse(source)
    banned = (ast.Div, ast.Assert)
    check(not any(isinstance(node, banned) for node in ast.walk(tree)), "syntax constraints")
    check(not any(isinstance(node, ast.Constant) and type(node.value) is float for node in ast.walk(tree)),
          "float literal")
    begin = source.index("# Begin mathematical kernels.")
    end = source.index("# End mathematical kernels.")
    pre, block, post = source[:begin], source[begin:end], source[end:]
    with tempfile.TemporaryDirectory() as folder:
        for i, (old, new) in enumerate(MUTATIONS, 1):
            check(block.count(old) == 1 and old != new, "mutation address %d" % i)
            path = pathlib.Path(folder).joinpath("mutant_%02d.py" % i)
            path.write_bytes((pre+block.replace(old, new, 1)+post).encode("ascii"))
            command = [sys.executable, "-B", "-S"]
            if not __debug__:
                command.append("-O")
            run = subprocess.run(command+[str(path), "--anchors"], capture_output=True, timeout=20)
            check(run.returncode == 1 and b"CHECK:" in run.stderr and b"SyntaxError" not in run.stderr,
                  "mutant survived or failed unintentionally: %d" % i)
    print("physical mutants killed by mathematical checks: %d/%d" % (len(MUTATIONS), len(MUTATIONS)))


def main():
    if sys.argv[1:] == ["--anchors"]:
        anchors()
        return
    check(sys.argv[1:] in ([], ["--table"]), "arguments")
    anchors()
    grid()
    nine_vertices()
    mutation_test()
    if sys.argv[1:]:
        table()
    print("PASS (finite checks supplement the mathematical proof)")


if __name__ == "__main__":
    main()
