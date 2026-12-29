"""Exact oracle: sorted multiplicity simplex faces, then unsorted facet ranks."""
import itertools as it
import math
import os
import random
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as F

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def need(condition, message):
    if not condition:
        raise Failure(message)


def dot(row, point):
    return sum(a * b for a, b in zip(row, point) if a and b)


def canonical(v):
    return tuple(v[:2]) + tuple(sorted(v[2:], reverse=True))


def primitive(v):
    scale = math.lcm(*(F(x).denominator for x in v))
    nums = tuple(int(x * scale) for x in v)
    g = math.gcd(*nums)
    return tuple(x // g for x in nums)


def families(n):
    N = n + 2
    def pack(a, b, special):
        need(len(special) <= N, "padding overflow")
        tail = [a + b] * (N - len(special))  # m00
        return canonical((a, b, *special, *tail))
    for z in range(3, N + 1):  # m01
        yield pack(1, 0, [0] * z)
    for z in range(2, N + 1):  # m02
        yield pack(0, 1, [0] * z)
    for k in range(2, n + 1):  # m03
        for e in (0, 1):
            yield pack(k, 0, [e] + [k - 1] * (k + 1))  # m04
    for k in range(2, n + 2):  # m05
        yield pack(0, k, [k - 1] * (k + 1))  # m06
    for k in range(1, n + 1):
        for e in (0, 1):
            yield pack(k, 1, [e] + [k] * (k + 1))  # m07
        yield pack(1, k, [k] * (k + 2))  # m08


def rows(n):
    N = n + 2
    def row(a, b, v, subset):
        return (a, b) + tuple(v if i in subset else 0 for i in range(N))
    H = [row(1, 0, 0, ()), row(0, 1, 0, ())]
    for i in range(N):
        H.append(row(0, 0, 1, (i,)))
        H.append(row(1, 1, -1, (i,)))  # m09
    prefix = [(N, n, n + 1), (N - 1, n, n + 1)]  # m10
    prefix += [(n, n - 1, n), (n + 1, n, n)]  # m11
    for s, a, b in prefix:
        H.extend(row(a, b, -1, I) for I in it.combinations(range(N), s))
    return H


def echelon(rows_in):
    basis = {}
    for row in rows_in:
        v = list(row)
        for i in range(len(v)):
            if v[i] == 0:
                continue
            if i not in basis:
                basis[i] = v
                break
            u = basis[i]
            c, d = u[i], v[i]
            v = [c * a - d * b for a, b in zip(v, u)]
            g = math.gcd(*v)
            if g > 1:
                v = [a // g for a in v]
    return basis


def direction(basis, dim):
    free = next(i for i in range(dim) if i not in basis)
    d = [F(0)] * dim
    d[free] = F(1)
    for i in sorted(basis, reverse=True):
        v = basis[i]
        d[i] = F(-dot(v, d), v[i])
    return tuple(d)


def slacks(H, P):
    return [dot(h, P) for h in H]


def active(H, P):
    cuts = slacks(H, P)
    need(min(cuts) >= 0, "outside H")
    norm = (1, 1) + (0,) * (len(P) - 2)
    return echelon([norm] + [h for h, s in zip(H, cuts) if s == 0])


def unique(M):
    # Square augmented system, no floating point arithmetic.
    d = len(M)
    pivots = echelon(M)
    if len(pivots) != d or d in pivots:
        return None
    sol = [F(0)] * d + [F(-1)]
    for i in reversed(range(d)):
        h = pivots[i]
        sol[i] = F(-dot(h, sol), h[i])
    return sol[:-1]


def chamber(n):
    # The ordered cube is the simplex with prefix-of-ones vertices j=0,...,N.
    # A prefix sum of length h evaluates to min(j,h) on vertex j.
    N = n + 2
    # h, constant at a=0, coefficient of a; include even the redundant inequality.
    cuts = [(N, n + 1, -1), (n + 1, n + 1, -1), (n, n, -1), (n + 1, n, 0)]
    found = set()
    for endpoint in (0, 1, None):
        moving = int(endpoint is None)
        fixed = 0 if moving else endpoint
        for q in range(1, min(N + 1, 5 - moving) + 1):
            for J in it.combinations(range(N + 1), q):
                mass = [1] * q + [0] * moving + [1]
                E = []
                for h, c, slope in cuts:
                    E.append([min(h, j) for j in J] + [-slope] * moving + [c + slope * fixed])
                for B in it.combinations(E, q - 1 + moving):
                    sol = unique([mass, *B])
                    if sol is None or min(sol[:q]) <= 0:
                        continue
                    a = sol[-1] if moving else F(fixed)
                    if moving and not 0 < a < 1:
                        continue
                    if any(dot(e[:-1], sol) > e[-1] for e in E):
                        continue
                    m = [sum(w for j, w in zip(J, sol) if j > i) for i in range(N)]
                    found.add(primitive((a, 1 - a, *m)))
    return found


def count_labeled(n):
    N = n + 2
    choose = lambda k: math.comb(N, k)
    c = sum(choose(i) for i in range(n)) + sum(choose(i) for i in range(n + 1))  # m12
    for k in range(2, n + 1):
        c += choose(k + 2) * ((k + 2) + (1 if k == 2 else k + 2))  # m13
    for k in range(2, n + 2):
        c += choose(k + 1)  # m14
    for k in range(1, n + 1):
        c += choose(k + 2) * ((k + 2) * (1 if k == 1 else 2) + 1)  # m15
    return c


def orbit(v):
    size = math.factorial(len(v) - 2)
    for number in Counter(v[2:]).values():
        size //= math.factorial(number)
    return size


def hole(H, rays):
    target = (1, 1, 1, 1, 1, 1)
    need(min(slacks(H, target)) >= 0, "hole infeasible")
    g = set()
    for v in rays:
        if v[0] <= 1 and v[1] <= 1:
            g.update(v[:2] + w for w in it.permutations(v[2:]))
    # Bound length by total bidegree; exhaust unordered multisets including repeats.
    hits = 0
    tried = 0
    for length in range(1, sum(target[:2]) + 1):
        for seq in it.combinations_with_replacement(sorted(g), length):
            tried += 1
            hits += tuple(map(sum, zip(*seq))) == target
    need(hits == 0, "hole decomposable")
    left = (1, 1, 0, 1, 1, 2)
    right = (1, 1, 2, 1, 1, 0)
    need(left in g and right in g and all(x + y == 2*z for x, y, z in zip(left, right, target)), "midpoint")
    return tried


def decompose(H, P, rays, parent_rank=0):
    basis = active(H, P)
    rank = len(basis)
    need(rank > parent_rank, "non-increasing rank")
    if rank == len(P):
        need(canonical(primitive(P)) in rays, "unlisted leaf")
        return {P: F(1)}, 1
    d = direction(basis, len(P))
    need(any(d) and d[0] + d[1] == 0, "invalid null direction")
    bounds = []
    for sign in (1, -1):
        limits = [F(-dot(h, P), sign * dot(h, d)) for h in H if sign * dot(h, d) < 0]
        need(limits and min(limits) > 0, "missing strict bound")
        bounds.append(min(limits))
    plus, minus = bounds
    D = Counter()
    nodes = 1
    for step, opposite in ((plus, minus), (-minus, plus)):
        Q = tuple(x + step * y for x, y in zip(P, d))
        blend = F(opposite, plus + minus)
        leaves, calls = decompose(H, Q, rays, rank)
        nodes += calls
        for v, w in leaves.items():
            D[v] += blend * w
    need(min(D.values()) > 0 and sum(D.values()) == 1, "weights")
    need(all(sum(v[i] * w for v, w in D.items()) == x for i, x in enumerate(P)), "reconstruction")
    return D, nodes


def audit():
    rng = random.Random(161803)
    for n in range(1, 13):
        H = rows(n)
        allr = list(families(n))
        R = set(allr)
        need(len(R) == 8 * n - 2, "orbit count")  # m16
        need(len(allr) == len(R) + 1, "mixed overlap")  # m17
        need(all(math.gcd(*v) == 1 for v in R), "primitive")  # m18
        need(all(len(active(H, v)) == len(v) for v in R), "not extreme")
        labels = sum(orbit(v) for v in R)
        need(labels == count_labeled(n), "labeled count")
        if n <= 5:
            V = chamber(n)
            actual = {v for v in V if len(active(H, v)) == len(v)}
            need(actual == R, "chamber oracle")
            print("dimension", n, "chamber", len(V), "orbits", len(actual), "labeled", labels)
        else:
            print("dimension", n, "orbits", len(R), "labeled", labels)
        if n == 2:
            print("integral multisets tried", hole(H, R))
        if n <= 3:
            visits = 0
            for _ in range(4):
                points = []
                for _ in range(5):
                    a, b, *m = rng.choice(sorted(R))
                    rng.shuffle(m)
                    points.append(tuple(F(x, a + b) for x in (a, b, *m)))
                wt = [rng.randrange(1, 10) for _ in points]
                P = tuple(F(dot(wt, ss), sum(wt)) for ss in zip(*points))
                _, nodes = decompose(H, P, R)
                visits += nodes
            print("rational chord inputs", 4, "nodes", visits)
    print("PASS")


def mutants():
    # Change marked source lines, never predicates via an input mutation switch.
    edits = [
        ("a + b", "a"), ("range(3,", "range(4,"), ("range(2,", "range(3,"),
        ("n + 1", "n"), ("k - 1", "k"), ("n + 2", "n + 1"),
        ("k + 1", "k"), ("[e]", "[0]"), ("k + 2", "k + 1"),
        ("1, 1, -1", "0, 1, -1"), ("(N, n, n + 1)", "(N, n, n)"),
        ("(n, n - 1, n)", "(n, n - 1, n - 1)"),
        ("range(n)", "range(1, n)"), ("k == 2", "k == 3"), ("choose(k + 1)", "choose(k)"),
        ("k == 1", "k == 2"), ("8 * n", "7 * n"), ("len(R) + 1", "len(R)"), ("== 1", "== 2"),
    ]
    more = [
        ("q - 1 + moving", "q + moving"), ("if j > i", "if j < i"),
        ("F(opposite, plus + minus)", "F(opposite + 1, plus + minus)"),
        ("Q = tuple(x + step * y", "Q = tuple(x + 2 * step * y"),
        ("hits == 0", "hits == 1"),
    ]
    with open(__file__, encoding="ascii") as fh:
        src = fh.read().splitlines()
    commands = []
    for i, (old, new) in enumerate(edits):
        tag = "# m%02d" % i
        ids = [k for k, s in enumerate(src) if s.endswith(tag)]
        need(len(ids) == 1 and src[ids[0]].count(old) == 1, "mutation location")
        commands.append((ids[0], old, new))
    for old, new in more:
        ids = [k for k, s in enumerate(src) if old in s and k < src.index("def mutants():")]
        need(len(ids) == 1, "extra mutation location")
        commands.append((ids[0], old, new))
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    with tempfile.TemporaryDirectory() as tmp:
        for i, (k, old, new) in enumerate(commands):
            lines = src[:]
            lines[k] = lines[k].replace(old, new)
            need(sum(a != b for a, b in zip(src, lines)) == 1, "not single line")
            filename = os.path.join(tmp, "change_%02d.py" % i)
            with open(filename, "wb") as fh:
                fh.write(("\n".join(lines) + "\n").encode("ascii"))
            p = subprocess.run([sys.executable, *flags, filename], capture_output=True)
            need(p.returncode == 41 and b"CHECK FAILED: " in p.stdout and not p.stderr, "survivor %d" % i)
    print("physical mathematical mutations rejected:", len(commands), "survivors: 0")


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutants()
        else:
            need(not sys.argv[1:], "unexpected argument")
            audit()
    except Failure as error:
        print("CHECK FAILED:", error)
        sys.exit(41)
