import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache


def need(ok, message):
    if not ok:
        raise ValueError(message)


def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return tuple(a)


def pmul(a, b):
    out = [0] * (len(a) + len(b))
    for i, n in enumerate(a):
        for j, m in enumerate(b):
            out[i + j] += n * m
    return trim(out)


def rect(x, y, a, b):
    return {(u, v) for u in range(x, x + a) for v in range(y, y + b)}


def full(P, a, b):
    x, y = a
    u, v = b
    return all((i, j) in P for i in range(min(x, u), max(x, u) + 1)
               for j in range(min(y, v), max(y, v) + 1))


def geometry(P):
    cells = sorted(P)
    vs = sorted({(i + a, j + b) for i, j in cells for a in (0, 1) for b in (0, 1)})
    rectangles = [(x, y, u + 1, v + 1) for x, y in cells for u, v in cells
                  if x <= u and y <= v and full(P, (x, y), (u, v))]
    return cells, vs, rectangles


def rooks(P):
    cells, vs, boxes = geometry(P)
    pos = {z: 1 << i for i, z in enumerate(cells)}
    conflict = {p: 0 for p in pos.values()}
    switches = []
    for x, y, u, v in boxes:
        p = pos[x, y]
        q = pos[u - 1, v - 1]
        if p == q:
            continue
        if x == u - 1 or y == v - 1:
            conflict[p] |= q
            conflict[q] |= p
        else:
            s = pos[x, v - 1] | pos[u - 1, y]
            switches.append((p | q, s))
    conf = {0}
    for p in pos.values():
        nxt = {a | p for a in conf if not (a & conflict[p])}
        conf.update(nxt)
    out = Counter()
    while conf:
        s = conf.pop()
        out[bin(s).count("1")] += 1
        stack = [s]
        while stack:
            a = stack.pop()
            for p, q in switches:
                if a & p == p or a & q == q:
                    b = a ^ p ^ q
                    if b in conf:
                        conf.remove(b)
                        stack.append(b)
    return tuple(out[i] for i in range(max(out) + 1))


def primes(n):
    L = []
    p = 2
    while len(L) < n:
        if all(p % q for q in L):
            L.append(p)
        p += 1
    return L


def algebra(P, test_cm=True, dump=False):
    cells, vs, rectangles = geometry(P)
    pp = primes(len(vs))
    z = dict(zip(vs, pp))

    @lru_cache(None)
    def word(m):
        out = []
        for i, p in enumerate(pp):
            while m % p == 0:
                out.append(i)
                m //= p
        need(m == 1, "factor")
        return tuple(out)

    def orient(a, b):
        return (a, b) if word(a) < word(b) else (b, a)

    basis = []
    for x, y, u, v in rectangles:
        basis.append(orient(z[x, y] * z[u, v], z[x, v] * z[u, y]))

    def nf(a):
        while True:
            for p, q in basis:
                if a % p == 0:
                    a = a // p * q
                    break
            else:
                return a

    i = 0
    while i < len(basis):
        p, q = basis[i]
        for g, h in basis[:i]:
            d = math.gcd(g, p)
            if d != 1:
                a, b = nf(q * (g // d)), nf(h * (p // d))
                if a != b:
                    basis.append(orient(a, b))
        i += 1
    for i, (p, q) in enumerate(basis):
        for g, h in basis[:i]:
            d = math.gcd(g, p)
            need(nf(q * (g // d)) == nf(h * (p // d)), "S pair")

    if dump:
        return tuple(sorted(P)), tuple(vs), tuple(pp), tuple(basis)

    def minimal(A):
        out = []
        for a in sorted(set(A)):
            if all(a % b for b in out):
                out.append(a)
        return tuple(out)

    @lru_cache(None)
    def hil(A):
        if not A:
            return (1,)
        if A == (1,):
            return ()
        counts = Counter(j for a in A for j in set(word(a)))
        i = min(counts, key=lambda j: (-counts[j], j))
        p = pp[i]
        left = hil(minimal(a for a in A if a % p))
        right = hil(minimal((a if a % p else a // p) for a in A))
        buf = [0] * (max(len(left), len(right)) + 1)
        for j, k in enumerate(left):
            buf[j] += k
            buf[j + 1] -= k
        for j, k in enumerate(right):
            buf[j + 1] += k
        return trim(buf)

    def cm(A):
        # Polarize monomials and enumerate facets of the resulting simplicial complex.
        cuts = []
        vertices = 0
        mp = {}
        for a in A:
            edge = 0
            for j, e in Counter(word(a)).items():
                for k in range(e):
                    i = mp.setdefault((j, k), len(mp))
                    edge |= 1 << i
            vertices |= edge
            cuts.append(edge)
        facets = {vertices}
        for edge in cuts:
            keep = {f for f in facets if f & edge != edge}
            new = set()
            for f in facets - keep:
                bits = edge
                while bits:
                    b = bits & -bits
                    new.add(f ^ b)
                    bits ^= b
            ranked = sorted(keep | new, key=lambda f: -bin(f).count("1"))
            maximal = []
            for f in ranked:
                if not any(f & h == f for h in maximal):
                    maximal.append(f)
            facets = set(maximal)

        @lru_cache(None)
        def vd(fs):
            if len(fs) == 1:
                return True
            if len({bin(f).count("1") for f in fs}) != 1:
                return False
            vs = Counter()
            for f in fs:
                while f:
                    b = f & -f
                    vs[b] += 1
                    f ^= b
            for v in sorted(vs, key=lambda b: (abs(2 * vs[b] - len(fs)), b)):
                off = frozenset(f for f in fs if not f & v)
                on = frozenset(f ^ v for f in fs if f & v)
                if off and all(any(r & d == r for d in off) for r in on) and vd(on) and vd(off):
                    return True
            return False

        return vd(frozenset(facets))

    ears = ("MRR-two-ears", "two-ears-minus-center", "two-ears-plus-tab")
    if P in [Q for key, Q in cases() if key in ears]:
        v = z[1, 1] * z[1, 2] * z[6, 2] * z[6, 1]
        lhs = z[0, 1] * z[1, 3] * z[7, 2] * z[6, 0]
        rhs = z[0, 2] * z[6, 3] * z[7, 1] * z[1, 0]
        need(nf(lhs) != nf(rhs) and nf(lhs*v) == nf(rhs*v), "zig-zag witness")
    A = minimal(p for p, q in basis)
    certified = cm(A) if test_cm else None
    K = hil(A)
    d = len(vs)
    while sum(K) == 0:
        need(len(K) >= 2, "empty Hilbert quotient")
        K = trim(itertools.accumulate(K))
        d -= 1
    digest = hashlib.sha256(repr(basis).encode("ascii")).hexdigest()
    return len(P), len(vs), len(rectangles), len(basis), d, K, certified, digest


def diamonds(n, a=1, b=1):
    blocks = [(2*i, 1) for i in range(n + 1)] + [(2*i+1, j) for i in range(n) for j in (0, 2)]
    return set().union(*(rect(a*x, b*y, a, b) for x, y in blocks))


def grid(n):
    return rect(0, 0, 2*n + 1, 3) - {(2*i+1, 1) for i in range(n)}


def cases():
    yield "empty", set()
    yield "two-separated", {(0, 0), (2, 0)}
    yield "corner-pair", {(0, 0), (1, 1)}
    yield "two-squares", rect(0, 0, 2, 2) | rect(2, 2, 2, 2)
    yield "three-four", rect(0, 0, 3, 4)
    for n in (1, 2, 3, 4):
        yield "diamond-" + str(n), diamonds(n)
    for n in (1, 2, 3):
        yield "holed-grid-" + str(n), grid(n)
    yield "thick-double-diamond", diamonds(2, 2, 1)
    yield "tabbed-perforated", (grid(2) | {(1, 3), (2, 3), (4, 3)}) - {(0, 0)}
    yield "MRR-two-ears", rect(1, 0, 5, 1) | rect(1, 2, 5, 1) | {(x, 1) for x in (0, 1, 3, 5, 6)}
    yield "two-ears-minus-center", rect(1, 0, 5, 1) | rect(1, 2, 5, 1) | {(x, 1) for x in (0, 1, 5, 6)}
    ears = rect(1, 0, 5, 1) | rect(1, 2, 5, 1) | {(x, 1) for x in (0, 1, 3, 5, 6)}
    yield "two-ears-plus-tab", ears | {(3, 3)}
    rows = [(1, 2), (1, 4), (0, 4), (1, 6), (2, 5), (2, 3)]
    yield "original-figure-3A", {(x, y) for y, (l, r) in enumerate(rows) for x in range(l, r + 1)}


REF = {
    "two-ears-plus-tab": (1, 16, 86, 196, 194, 68),
    "original-figure-3A": (1, 23, 139, 302, 257, 81, 7),
    "empty": (1,),
    "two-separated": (1, 2, 1),
    "corner-pair": (1, 2, 1),
    "two-squares": (1, 8, 18, 8, 1),
    "three-four": (1, 12, 18, 4),
    "holed-grid-1": (1, 8, 16, 8, 1),
    "holed-grid-2": (1, 13, 49, 61, 28, 4),
    "holed-grid-3": (1, 18, 99, 196, 171, 66, 9),
    "tabbed-perforated": (1, 15, 73, 144, 122, 41, 4),
    "MRR-two-ears": (1, 15, 74, 150, 126, 34),
    "two-ears-minus-center": (1, 14, 63, 108, 62),
}


def target(n):
    if n.startswith("diamond-"):
        k = 3 * int(n[-1]) + 1
        return tuple(math.comb(k, j) for j in range(k + 1))
    if n == "thick-double-diamond":
        a = (1,)
        for i in range(7):
            a = pmul(a, (1, 2))
        return a
    return REF[n]


def checkcase(n, p):
    slow = {"diamond-3", "diamond-4", "thick-double-diamond"}
    k, v, g, l, d, h, c, digest = algebra(p, test_cm=n not in slow)
    r = rooks(p)
    need(h == r == target(n), "polynomial " + n)
    need(d == v - k and c is not False, "dimension or CM " + n)
    # Large corner networks use the regular-sequence theorem for CM, not the finite CM test.
    return n, k, v, g, l, d, h, ("VD" if c else "corner theorem"), len(h)-1, digest


def smoke():
    need(pmul((1, 2), (1, 3)) == (1, 5, 6), "convolution")
    for n, p in cases():
        if n in ("empty", "corner-pair", "three-four", "diamond-1", "two-squares"):
            z = checkcase(n, p)
            print(z)
    print(witness())


def hunt():
    import random
    rng = random.Random(1905)
    checks = []
    while len(checks) < 128:
        P = {(i, j) for i in range(5) for j in range(4) if rng.randrange(10) < 7}
        if len(P) < 11:
            continue
        k, v, g, l, d, h, c, digest = algebra(P, test_cm=False)
        r = rooks(P)
        need(h == r and d == v - k, "new witness " + repr(sorted(P)))
        checks.append((tuple(sorted(P)), d, h, digest))
    need(len(set(x[0] for x in checks)) == 128, "duplicate")
    print("128 distinct seeded boards; h and dimension checked; ranks", min(len(x[0]) for x in checks),
          max(len(x[0]) for x in checks), hashlib.sha256(repr(checks).encode("ascii")).hexdigest())



def witness_board():
    return {(x, y) for x in range(4) for y in range(4)
            if (x, y) not in {(0, 0), (0, 3), (3, 0), (3, 3), (1, 1), (2, 2)}}


def bitlen(s):
    return bin(s).count("1")


def homological_bounds(G, order):
    def minimal(edges):
        out = []
        for e in sorted(set(edges), key=lambda a: (bitlen(a), a)):
            if all(f & e != f for f in out):
                out.append(e)
        return tuple(sorted(out))

    @lru_cache(None)
    def ub(edges):
        if not edges:
            return 0
        single = sum(e for e in edges if not e & (e-1))
        if single:
            extra = bitlen(single) if order == "pd" else 0
            return extra + ub(tuple(e for e in edges if not e & single))
        active = 0
        for e in edges:
            active |= e
        if sum(bitlen(e) for e in edges) == bitlen(active):
            return len(edges) if order == "pd" else sum(bitlen(e)-1 for e in edges)
        score = []
        while active:
            p = active & -active
            active ^= p
            score.append((sum(bool(e & p) for e in edges), p))
        best = 100
        for k, p in sorted(score, reverse=True)[:4]:
            lo = ub(tuple(e for e in edges if not e & p))
            if lo >= best:
                continue
            hi = ub(minimal(e & ~p for e in edges))
            best = min(best, max(lo+1, hi) if order == "pd" else max(lo, hi+1))
        return best

    return ub(G)


def witness():
    P = witness_board()
    C, V, boxes = geometry(P)
    need(len(C) == 10 and len(V) == 21 and len(boxes) == 18, "board datum")
    inner = {(a, b) for a in range(1, 4) for b in range(1, 4)}
    need(all(((x, y) in inner or (u, w) in inner) and ((x, w) in inner or (u, y) in inner)
             for x, y, u, w in boxes), "coordinate quotient")
    d0 = algebra(P, False)
    h = (1, 9, 27, 25, -16, -33, -11, -1)
    r = (1, 10, 37, 62, 46, 12, 1)
    need(d0[2:6] == (18, 37, 12, h) and rooks(P) == r, "witness values")
    need(pmul((1, 5, 6, 1), (1, 5, 6, 1)) == r, "independent rook count")
    Q = {(3-x, y) for x, y in P}
    need(algebra(Q, False)[4:6] == (12, h), "reflected order")
    a, V, pp, B = algebra(P, dump=True)
    G = []
    for p in sorted(set(a for a, b in B)):
        if all(p % q for q in G):
            G.append(p)
    need(all(a % (q*q) for a in G for q in pp), "squarefree leading basis")
    E = tuple(sorted(sum(1 << i for i, q in enumerate(pp) if a % q == 0) for a in G))
    rd, pd = homological_bounds(E, "reg"), homological_bounds(E, "pd")
    need(rd <= 6 and pd <= 11, "homological upper bounds")
    raw = h
    for j in range(9):
        raw = pmul(raw, (1, -1))
    need(len(raw) == 17 and raw[-1] == 1, "positive even Betti parity in degree 16")
    return ("boundary witness", d0[:6], "rook", r, "reg-upper", rd, "pd-upper", pd, "exact-reg", 6)


# Physical substitutions. Each run writes the altered program and executes it in a fresh process.
MUTATIONS = [
    ("raw[-1] == 1", "raw[-1] == -1"),
    ("rd <= 6 and pd <= 11", "rd <= 5 and pd <= 11"),
    ("18, 37, 12, h", "18, 37, 11, h"),
    ("or (u, w) in inner", "and (u, w) in inner"),
    ("range(1, 4) for b", "range(2, 4) for b"),
    ("9, 27, 25, -16", "10, 27, 25, -16"),
    ("out[i + j] += n * m", "out[i + j] -= n * m"),
    ("return trim(out)", "return tuple(out)"),
    ("for u in range(x, x + a)", "for u in range(x, x + a - 1)"),
    ("max(x, u) + 1)", "max(x, u))"),
    ("max(y, v) + 1))", "max(y, v)))"),
    ("u + 1, v + 1) for x", "u + 1, v + 2) for x"),
    ("if x <= u and y <= v", "if x < u and y <= v"),
    ("if x <= u and y <= v", "if x <= u and y < v"),
    ("for b in (0, 1)})", "for b in (0,)})"),
    ("if x == u - 1 or y == v - 1:", "if x == u - 1 and y == v - 1:"),
    ("conflict[q] |= p", "conflict[q] |= q"),
    ("s = pos[x, v - 1] | pos[u - 1, y]", "s = p | q"),
    ("conf = {0}", "conf = {1}"),
    ("conf.update(nxt)", "conf.intersection_update(nxt)"),
    ('count("1")] += 1', 'count("1")] += 2'),
    ("b = a ^ p ^ q", "b = a | p | q"),
    ("return tuple(out[i] for i in range(max(out) + 1))", "return tuple(out[i] for i in range(max(out)))"),
    ("z[x, y] * z[u, v], z[x, v] * z[u, y]", "z[x, y] * z[u, v], z[x, v] * z[x, v]"),
    ("if d != 1:", "if d == 1:"),
    ("basis.append(orient(a, b))", "basis.extend([])"),
    ("if all(a % b for b in out):", "if not all(a % b for b in out):"),
    ("if not A:", "if A:"),
    ("if A == (1,):", "if A == (2,):"),
    ("left = hil(minimal(a for a in A if a % p))", "left = (1,)"),
    ("buf[j + 1] -= k", "buf[j + 1] += k"),
    ("buf[j + 1] += k", "buf[j] += k"),
    ("K = trim(itertools.accumulate(K))", "K = trim(K[1:])"),
    ("d -= 1", "d -= 2"),
    ("certified = cm(A) if test_cm else None", "certified = False if test_cm else None"),
    ("if len(fs) == 1:", "if len(fs) == 0:"),
    ("off and all(any(r & d == r", "off and all(any(r & d != r"),
]


def mutate():
    with open(__file__, encoding="ascii") as f:
        source = f.read()
    split = source.index("# Physical substitutions.")
    pro = source[:split]
    args = [sys.executable, "-B", "-S"]
    if sys.flags.optimize:
        args.append("-O")
    ref = subprocess.run(args + [__file__, "--smoke"], capture_output=True, check=True)
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        path = os.path.join(td, "candidate.py")
        for a, b in MUTATIONS:
            need(pro.count(a) == 1, "substitution anchor: " + a)
            mod = pro.replace(a, b) + source[split:]
            compile(mod, "candidate.py", "exec")
            with open(path, "w", encoding="ascii", newline="\n") as f:
                f.write(mod)
            result = subprocess.run(args + [path, "--smoke"], capture_output=True, timeout=15)
            need(result.returncode != 0 or result.stdout != ref.stdout, "survived: " + a)
            killed += 1
    print("separate source mutants rejected:", killed)


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    need(sys.version_info >= (3, 9), "requires Python 3.9")
    args = sys.argv[1:]
    if args == ["--mutate"]:
        mutate()
    elif args == ["--smoke"]:
        smoke()
    elif args == ["--witness"]:
        print(witness())
    elif args == ["--witness-basis"]:
        print(algebra(witness_board(), dump=True))
    elif args == ["--basis"]:
        print("board\tcells\tvertices\tcorresponding primes\tordered pairs: leading monomial, tail")
        for n, p in cases():
            print(n, *(repr(z) for z in algebra(p, dump=True)), sep="\t")
    elif args == ["--hunt"]:
        hunt()
    elif not args:
        print(witness())
        for n, p in cases():
            print(checkcase(n, p))
    else:
        raise ValueError("unknown mode")


if __name__ == "__main__":
    main()
