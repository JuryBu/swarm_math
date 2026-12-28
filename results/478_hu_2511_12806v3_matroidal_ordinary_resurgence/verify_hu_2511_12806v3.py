"""Finite-chain checks on matroid basis-cover ideals; optional all-class survey is separate."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product, combinations
from math import lcm
import hashlib
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(cond, why):
    if not cond:
        raise ValueError(why)


def pc(mask):
    return bin(mask).count("1")


def bits(mask):
    return [i for i in range(mask.bit_length()) if mask & (1 << i)]


def uniform(n, c):
    return [a for a in range(1 << n) if pc(a) == c]


def graph(edges):
    def independent(m):
        parent = list(range(1 + max(max(e) for e in edges)))

        def root(i):
            while parent[i] != i:
                i = parent[i]
            return i

        for j in bits(m):
            u, v = map(root, edges[j])
            if u == v:
                return False
            parent[u] = v
        return True
    ind = [s for s in range(1 << len(edges)) if independent(s)]
    r = max(map(pc, ind))
    return [s for s in ind if pc(s) == r]


def direct(b1, n1, b2):
    return [s | (t << n1) for s in b1 for t in b2]


def dual(n, bases):
    return [((1 << n) - 1) ^ s for s in bases]


def trunc(bases):
    return sorted({s ^ (1 << i) for s in bases for i in bits(s)})


def fano(relax):
    u = uniform(7, 3)
    bad = [s for s in u if xor_labels(s) == 0]
    return [s for s in u if s not in bad or (relax and s == bad[0])]


def xor_labels(s):
    x = 0
    for i in bits(s):
        x ^= i + 1
    return x


def facets(n, b):
    E = (1 << n) - 1
    c = pc(b[0])
    check(all(pc(s) == c for s in b), "equicardinal")
    # Independent rank oracle using intersection sizes with bases.
    rk = [max(pc(s & t) for t in b) for s in range(E + 1)]
    deficit = [c - rk[E ^ s] for s in range(E + 1)]
    cofl = [s for s in range(1, E + 1) if deficit[s] and
            all(deficit[s ^ (1 << i)] < deficit[s] for i in bits(s))]
    coc = [s for s in cofl if deficit[s] == 1]
    literal = [s for s in range(1, E + 1) if all(s & t for t in b)]
    minimal = [s for s in literal if not any(t != s and (t & s) == t for t in literal)]
    check(coc == minimal, "minimal hitting sets")
    return deficit, cofl, coc


def lp(n, cols):
    # Unit-capacity packing: pivot tableau, integer minor arithmetic, Bland's rule.
    h = len(cols)
    width = h + n
    rows = [[(s >> i) & 1 for s in cols] + [int(i == j) for j in range(n)] + [1] for i in range(n)]
    rows.append([-1] * h + [0] * (n + 1))
    basis = list(range(h, width))
    den = 1
    seen = set()
    while True:
        signature = tuple(basis)
        check(signature not in seen, "repeated simplex basis")
        seen.add(signature)
        j = next((k for k in range(width) if rows[n][k] < 0), None)
        if j is None:
            break
        cand = [i for i in range(n) if rows[i][j] > 0]
        p = min(cand, key=lambda i: (Q(rows[i][-1], rows[i][j]), basis[i]))
        pivot = rows[p][j]
        for i in range(n + 1):
            if i != p:
                rr = [u * pivot - rows[i][j] * v for u, v in zip(rows[i], rows[p])]
                check(all(t % den == 0 for t in rr), "exact division")
                rows[i] = [t // den for t in rr]
        basis[p] = j
        den = pivot
    val = Q(rows[n][-1], den)
    x = [Q(0)] * h
    y = [Q(t, den) for t in rows[n][h:width]]
    for i, j in enumerate(basis):
        if j < h:
            x[j] = Q(rows[i][-1], den)
    check(all(t >= 0 for t in x + y), "nonnegative certificate")
    check(all(sum(x[j] for j, s in enumerate(cols) if s & (1 << i)) <= 1 for i in range(n)), "primal")
    check(all(sum(y[i] for i in bits(s)) >= 1 for s in cols), "dual")
    check(sum(x) == sum(y) == val, "objective")
    return val, lcm(1, *(t.denominator for t in x))


def oracle(n, coc):
    supports = [bits(s) for s in coc]

    @lru_cache(None)
    def pack(a):
        best = 0
        for it in supports:
            if all(a[i] for i in it):
                b = list(a)
                for i in it:
                    b[i] -= 1
                best = max(best, 1 + pack(tuple(b)))
        return best
    return pack


def sym(bases, a):
    return min(sum(a[i] for i in bits(b)) for b in bases)


def summ(a, s, k):
    return tuple(v + k * ((s >> i) & 1) for i, v in enumerate(a))


def solve(n, b, full=True):
    deficit, cofl, coc = facets(n, b)
    z = (0,) * n
    pack = oracle(n, coc)
    d = {}
    wald = min(Q(pc(s), deficit[s]) for s in cofl)
    base_packing, _ = lp(n, b)
    check(base_packing == wald, "Waldschmidt LP")
    lam = Q(0)
    for s in cofl:
        p, den = lp(n, [h for h in coc if h & s == h])
        d[s] = den
        lam = max(lam, Q(deficit[s], 1) * Q(1, p))
        check(sym(b, summ(z, s, 1)) == deficit[s], "rank orientation")
    # Direct product-of-two-generators membership versus the exact IP.
    pair = [(s | t, s & t) for j, s in enumerate(coc) for t in coc[j:]]
    for seed in range(12):
        a = tuple(((i + 1) * (seed + 3) + i * i + seed // 3) % 3 for i in range(n))
        one = sum(1 << i for i in range(n) if a[i] >= 1)
        two = sum(1 << i for i in range(n) if a[i] >= 2)
        literal = any((s & one) == s and (t & two) == t for s, t in pair)
        check((pack(a) >= 2) == literal, "ordinary-power membership")
        check(sym(b, a) == deficit[one] + deficit[two], "greedy basis layers")
    best = [lam, 0]

    def visit(m, a, s_ord):
        best[1] += 1
        best[0] = max(best[0], Q(s_ord, pack(a) + 1))
        for s in cofl:
            if s != m and (s & m) == s:
                for k in range(1, d[s]):
                    visit(s, summ(a, s, k), s_ord + k * deficit[s])

    if full:
        visit((1 << (n + 1)) - 1, z, 0)
    return len(b), len(coc), wald, lam, best[0], best[1]


def models():
    tri = uniform(3, 2)
    edges = list(combinations(range(4), 2))
    k4 = graph(edges)
    return [
        ("uniform", 4, uniform(4, 2)), ("triangle", 3, tri),
        ("K4", 6, k4), ("K4-e", 5, graph(edges[:-1])),
        ("Fano", 7, fano(False)), ("nonFano", 7, fano(True)),
        ("K23", 6, graph([(i, j) for i in range(2) for j in (2, 3, 4)])),
        ("dualFano", 7, dual(7, fano(False))),
        ("truncateK4", 6, trunc(k4)), ("loops", 5, tri),
        ("coloop+triangle", 4, direct(tri, 3, [1])),
        ("threeTriangles", 9, direct(direct(tri, 3, tri), 6, tri)),
        ("Vamos", 8, [s for s in uniform(8, 4) if s not in (15, 51, 195, 60, 204)]),
        ("free", 3, [7]), ("parallel", 4, [1, 2, 4, 8]),
    ]


def containment_checks(n, b):
    # Test EVERY generator of J^(m) against J^2, two independent finite criteria.
    d, cofl, coc = facets(n, b)
    pairs = [(s | t, s & t) for j, s in enumerate(coc) for t in coc[j:]]
    E = (1 << n) - 1
    failures = set()
    powers = range(2, 7)
    for one in range(E + 1):
        prs = [v for u, v in pairs if (u & one) == u]
        two = one
        while True:
            if not any((v & two) == v for v in prs):
                for m in powers:
                    if d[one] + (m - 1) * d[two] >= m:
                        failures.add(m)
            if two == 0:
                break
            two = (two - 1) & one

    @lru_cache(None)
    def movable(outer, deficit_left, one, two):
        if deficit_left <= 0:
            return any((u & one) == u and (v & two) == v for u, v in pairs)
        for s in cofl:
            if (s & outer) == s:
                if not movable(s, deficit_left - d[s], one | s, two | (one & s)):
                    return False
        return True

    flag_fail = {m for m in powers if not movable(E, m, 0, 0)}
    check(flag_fail == failures, "whole-ideal containment")
    return "".join("N" if m in failures else "Y" for m in powers)


def core():
    rows = []
    for name, n, b in models():
        ans = solve(n, b)
        rows.append(name + " " + " ".join(map(str, ans)))
    a = (1,) * 9
    tri = uniform(3, 2)
    T = direct(direct(tri, 3, tri), 6, tri)
    check(sym(T, a) == 6, "witness symbolic order")
    check(oracle(9, facets(9, T)[2])(a) == 3, "witness ordinary order")
    for n in range(1, 10):
        for c in range(1, n + 1):
            _, _, w, asym, _, _ = solve(n, uniform(n, c), False)
            check(w == Q(n, c) and asym == Q(c * (n - c + 1), n), "uniform family")
    return "\n".join(rows)


EXPECTED = """uniform 6 4 2 3/2 3/2 3
triangle 3 3 3/2 4/3 4/3 2
K4 16 7 2 3/2 3/2 14
K4-e 8 6 5/3 3/2 3/2 10
Fano 28 7 7/3 12/7 9/5 32
nonFano 29 9 7/3 9/5 9/5 66
K23 12 11 3/2 3/2 3/2 23
dualFano 28 14 7/4 12/7 12/7 213
truncateK4 15 6 3 5/3 5/3 5
loops 3 3 3/2 4/3 4/3 2
coloop+triangle 3 4 1 4/3 4/3 4
threeTriangles 27 9 3/2 4/3 3/2 1754
Vamos 65 41 2 2 2 255
free 1 3 1 1 1 1
parallel 4 1 4 1 1 1"""


def smoke():
    check(pc(7) == 3 and bits(13) == [0, 2, 3], "bits")
    check(uniform(4, 2) == [3, 5, 6, 9, 10, 12], "uniform masks")
    check(direct([1, 2], 2, [1, 2]) == [5, 9, 6, 10], "sum")
    check(dual(3, [1, 2]) == [6, 5] and trunc([7]) == [3, 5, 6], "dual or truncation")
    check(len(fano(False)) == 28 and len(fano(True)) == 29, "relaxation")
    check(graph([(0, 1), (1, 2), (2, 0)]) == [3, 5, 6], "graphic")
    check(lp(3, [3, 5, 6]) == (Q(3, 2), 2), "fractional packing")
    check(lp(4, [3, 6, 12]) == (Q(2), 1), "path LP")
    check(sym([1, 2], (3, 4)) == 3, "symbolic minimum")
    check(summ((4, 2, 1), 5, 2) == (6, 2, 3), "nested addition")
    d, f, h = facets(3, [3, 5, 6])
    check(d == [0, 0, 0, 1, 0, 1, 1, 2] and f == [3, 5, 6, 7] and h == [3, 5, 6], "coflats")
    pk = oracle(3, h)
    check(pk((3, 3, 3)) == 4 and pk((1, 8, 0)) == 1, "integer pack")
    check(solve(3, [3, 5, 6]) == (3, 3, Q(3, 2), Q(4, 3), Q(4, 3), 2), "residue branch")
    check(solve(7, fano(False)) == (28, 7, Q(7, 3), Q(12, 7), Q(9, 5), 32), "strict Fano")
    check(solve(4, direct([3, 5, 6], 3, [1]))[2:5] == (Q(1), Q(4, 3), Q(4, 3)), "coloop")


# mutation driver (changes only the implementation above this divider)
def mutations():
    changes = [
        ('count("1")', 'count("0")'), ('if mask & (1 << i)', 'if not mask & (1 << i)'),
        ('pc(a) == c', 'pc(a) > c'), ('if u == v:', 'if u != v:'),
        ('parent[u] = v', 'parent[u] = u'), ('r = max(map(pc, ind))', 'r = min(map(pc, ind))'),
        ('s | (t << n1)', 's | t'), (' - 1) ^ s', ' - 1) & s'),
        ('s ^ (1 << i) for s in bases', 's | (1 << i) for s in bases'),
        ('relax and s == bad[0]', 'relax and s != bad[0]'), ('x ^= i + 1', 'x += i + 1'),
        ('max(pc(s & t) for t in b)', 'min(pc(s & t) for t in b)'),
        ('c - rk[E ^ s]', 'c - rk[s]'), ('< deficit[s] for i', '<= deficit[s] for i'),
        ('if deficit[s] == 1', 'if deficit[s] == 2'), ('all(s & t for t in b)', 'any(s & t for t in b)'),
        ('rows.append([-1] * h', 'rows.append([0] * h'),
        (' + [1] for i in range(n)]', ' + [2] for i in range(n)]'),
        ('u * pivot - rows[i][j] * v', 'u * pivot + rows[i][j] * v'),
        ('basis[p] = j', 'basis[p] = h'), ('den = pivot', 'den = 1'), ('rows[n][-1], den', 'rows[n][-1] + 1, den'),
        ('Q(rows[i][-1], den)', 'Q(0)'), ('rows[n][h:width]', 'rows[n][:n]'),
        ('return val, lcm(1,', 'return val, 1 + lcm(1,'), ('best = 0\n        for it', 'best = 1\n        for it'),
        ('if all(a[i] for i in it)', 'if all(a[i] > 1 for i in it)'), ('b[i] -= 1', 'b[i] = 0'),
        ('1 + pack(tuple(b))', '2 + pack(tuple(b))'), ('return min(sum(a[i]', 'return max(sum(a[i]'),
        ('v + k * ((s >> i)', 'v + k * ((s << i)'), ('wald = min(Q(pc(s)', 'wald = max(Q(pc(s)'),
        ('lam = max(lam,', 'lam = min(lam,'), ('Q(s_ord, pack(a) + 1)', 'Q(s_ord, pack(a) + 2)'),
        ('range(1, d[s])', 'range(1, d[s] - 1)'), ('s_ord + k * deficit[s]', 's_ord + deficit[s]'),
        ('(s & m) == s:', '(s & m) != s:'), ('if h & s == h]', 'if h & s == s]'),
    ]
    with open(__file__, encoding="ascii") as f:
        source = f.read()
    head, tail = source.split("# mutation driver", 1)
    smoke()
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    killed = []
    with tempfile.TemporaryDirectory() as temp:
        for i, (old, new) in enumerate(changes):
            check(head.count(old) == 1, "mutation site " + str(i))
            path = os.path.join(temp, "m%02d.py" % i)
            with open(path, "w", encoding="ascii", newline="\n") as out:
                out.write(head.replace(old, new) + "# mutation driver" + tail)
            proc = subprocess.run([sys.executable] + flags + [path, "--smoke"], capture_output=True, timeout=15)
            check(proc.returncode == 41 and proc.stdout == b"REJECT\n" and not proc.stderr, "survivor " + str(i))
            killed.append(str(i + 1))
    return "mutations killed: " + ",".join(killed)


def main():
    mode = sys.argv[1:]
    if mode == ["--smoke"]:
        try:
            smoke()
        except Exception:
            print("REJECT")
            return 41
        print("ACCEPT")
        return 0
    if mode == ["--mutations"]:
        print(mutations())
        return 0
    check(not mode, "usage: no arguments or --mutations")
    smoke()
    result = core()
    check(result == EXPECTED, "independent reference table")
    print("name bases cocircuits Waldschmidt asymptotic ordinary residues")
    print(result)
    print("Containment J^(m) in J^2, m=2..6:")
    for name, n, bases in models():
        print(name + " " + containment_checks(n, bases))
    print("45 positive-rank uniforms; exact LP primal/dual and integral products")
    return 0


if __name__ == "__main__":
    sys.exit(main())
