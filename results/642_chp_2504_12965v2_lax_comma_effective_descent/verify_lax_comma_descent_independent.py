"""Clean-room finite and symbolic checks; no network or third-party modules."""
import itertools as it
import subprocess
import sys
import tempfile
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ValueError("CHECK: " + label)


def table(n, pairs):
    return tuple(tuple(i == j or (i, j) in pairs for j in range(n)) for i in range(n))


def chain(n):
    return table(n, {(i, j) for i in range(n) for j in range(i + 1, n)})


def preorders(n):
    off = [(i, j) for i in range(n) for j in range(n) if i != j]
    for bits in it.product((0, 1), repeat=len(off)):
        e = table(n, {d for d, flag in zip(off, bits) if flag})
        if all(not (e[i][j] and e[j][k]) or e[i][k] for i, j, k in it.product(range(n), repeat=3)):
            yield e


def paths(e, length):
    return {s for s in it.product(range(len(e)), repeat=length)
            if all(e[i][j] for i, j in zip(s, s[1:]))}  # m01


def lifts(A, B, f, n):
    image = {tuple(f[i] for i in s) for s in paths(A, n)}
    return paths(B, n) == image  # m02


def mono(A, X, t):
    return all(not A[i][j] or X[t[i]][t[j]] for i, j in it.product(range(len(A)), repeat=2))  # m03


def cuts(X, u):
    return tuple(w for w in range(len(X)) if X[w][u])  # m04


def glb(X, a, b):
    low = set(cuts(X, a)).intersection(cuts(X, b))  # m05
    return tuple(z for z in sorted(low) if all(X[v][z] for v in low))  # m06


def meets(X):
    return tuple(tuple(glb(X, i, j)[0] for j in range(len(X))) for i in range(len(X)))


def fiber(f, b):
    return tuple(i for i, v in enumerate(f) if v == b)  # m07


def eligible(X, md, A, ids, al):
    choices = [cuts(X, al[a]) for a in ids]
    result = set()
    for t in it.product(*choices):
        if not all(not A[i][j] or X[x][y] for i, x in zip(ids, t) for j, y in zip(ids, t)):  # m08
            continue
        if all(md[al[j]][x] == md[al[i]][y] for i, x in zip(ids, t) for j, y in zip(ids, t)):  # m09
            result.add(t)
    return result


def rho(md, al, ids, w):
    return tuple(md[al[i]][w] for i in ids)  # m10


def lefun(X, h, j):
    return all(X[x][y] for x, y in zip(h, j))  # m11


def components(A, B, f, X, md, al, be):
    ff = onto = True
    for b in range(len(B)):
        ids = fiber(f, b)
        valid = eligible(X, md, A, ids, al)
        R = {w: rho(md, al, ids, w) for w in cuts(X, be[b])}
        ff &= all(not lefun(X, R[u], R[v]) or X[u][v] for u in R for v in R)  # m12
        onto &= set(R.values()) == valid  # m13
    return ff, onto


def detection(A, B, f, X, md, al, be):
    W = [(b, w) for b in range(len(B)) for w in cuts(X, be[b])]
    L = [(a, u) for a in range(len(A)) for u in cuts(X, be[f[a]])]
    for (i, u), (j, w) in it.product(W, repeat=2):
        if not B[i][j] or X[u][w]:  # m14
            continue
        bad = False
        for a, v in L:
            if (f[a], v) != (i, u):  # m15
                continue
            for d in fiber(f, j):
                if A[a][d] and not X[md[al[a]][v]][md[al[d]][w]]:  # m16
                    bad = True
        if not bad:
            return False
    return True


def tested(A, B, f, X, al, be):
    md = meets(X)
    ff, onto = components(A, B, f, X, md, al, be)
    return lifts(A, B, f, 3), ff and onto, detection(A, B, f, X, md, al, be)


def probe(A, B, f, X, md, al, be):
    C = chain(2)
    for g in it.product(range(len(B)), repeat=2):
        if not mono(C, B, g):
            continue
        for h in it.product(*(cuts(X, be[b]) for b in g)):
            if mono(C, X, h):
                continue
            P = [(a, t) for a in range(len(A)) for t in range(2) if f[a] == g[t]]
            E = tuple(tuple(A[a][d] and C[t][s] for d, s in P) for a, t in P)  # m17
            if mono(E, X, tuple(md[al[a]][h[t]] for a, t in P)):  # m18
                return False
    return True


def point_joins(X, points):
    up = [w for w in range(len(X)) if all(X[x][w] for x in points)]  # m19
    return next(w for w in up if all(X[w][k] for k in up))


def ordered_oracle(A, B, f, X, md, al, be):
    if not lifts(A, B, f, 3):
        return False
    for b, d in paths(B, 2):
        starts = {a for a, z in paths(A, 2) if f[a] == b and f[z] == d}  # m20
        for w in cuts(X, be[b]):
            if point_joins(X, [md[al[a]][w] for a in starts]) != w:
                return False
    for b in range(len(B)):
        I = fiber(f, b)
        for t in it.product(*(cuts(X, al[a]) for a in I)):
            good = all(md[x][al[j]] == md[y][al[i]] for i, x in zip(I, t) for j, y in zip(I, t))
            if good and rho(md, al, I, point_joins(X, t)) != t:
                return False
    return True


def opens(E):
    return {s for s in range(1 << len(E))
            if all(not ((s >> j) & 1 and E[i][j]) or (s >> i) & 1 for i, j in paths(E, 2))}  # m21


def spec(n, op):
    return tuple(tuple(all(not ((s >> j) & 1) or (s >> i) & 1 for s in op) for j in range(n))
                 for i in range(n))  # open-neighborhood definition


def sub(u, v):
    return (u & v) == u  # m22


def square(U, Y):
    return sum(1 << h for h in range(Y + 1) if sub(h, U))  # m23


def upper_tests():
    Y = 7
    bases = [square(s, Y) for s in range(8)]
    specx = spec(8, bases)
    check(specx == tuple(tuple(sub(u, v) for v in range(8)) for u in range(8)), "Vietoris sign")
    check(bases[0] == 1 and bases[7] == 255, "extreme boxes")
    rectangles = 0
    for x, y, v in it.product(range(8), repeat=3):
        if not sub(x & y, v):
            continue
        found = False
        for u, w in it.product(range(8), repeat=2):
            if not (sub(x, u) and sub(y, w)):
                continue
            if all(sub(i & j, v) for i in range(8) for j in range(8) if sub(i, u) and sub(j, w)):
                found = True
                break
        check(found, "open product rectangle")
        rectangles += 1
    check(rectangles == 343, "finite intersections count")
    C = chain(2)
    P = tuple(tuple(y == z and C[a][b] for z, b in it.product(range(3), range(2)))
              for y, a in it.product(range(3), range(2)))
    pc = opens(P)
    truths = 0
    for T in range(64):
        closed = (63 ^ T) in pc  # m24
        section = tuple(sum(1 << y for y in range(3) if T & (1 << (2 * y + c))) for c in range(2))
        gamma_cont = mono(C, specx, section)
        check(closed == gamma_cont, "closed graph over finite Y")
        delta = tuple((1 << y) if T & (1 << (2 * y + c)) else 0 for y, c in it.product(range(3), range(2)))
        check(mono(P, specx, delta) == closed, "incidence map")
        for V in range(8):
            proj = sum(1 << c for c in range(2) if section[c] & (7 ^ V))  # m25
            inv = sum(1 << c for c in range(2) if sub(section[c], V))
            check((3 ^ proj) == inv, "projection equals complement")
            if closed:
                check((3 ^ proj) in opens(C), "closed projection")
        truths += int(closed)
    check(truths == 27, "number closed")
    return rectangles, truths


def limit_closure(tail, star):
    return bool(star or tail != 0)  # m26


def block_closed(tail, star):
    return bool(star) == limit_closure(tail, star)  # m27


def seq_tests():
    for t in range(8):
        for z in range(2):
            # After any finite prefix, the occupied isolated indices repeat a 3-bit period.
            needed = any(t & (1 << k) for k in range(3))
            check(limit_closure(t, z) == (bool(z) or needed), "infinite tails")
            check(block_closed(t, z) == (bool(z) or not needed), "limit-point obstruction")
    check(not block_closed(7, 0) and block_closed(7, 1), "all isolated points")
    check(block_closed(0, 0) and block_closed(0, 1), "finite prefixes")
    # For any cutoff N, 3*(N+1)+k > N and has residue k. A nonzero tail hits every cofinite nbhd.
    for n in range(31):
        for k in range(3):
            index = 3 * (n + 1) + k  # m28
            check(index > n and index % 3 == k, "tail witness")


def preorder_tests():
    P = table(3, {(0, 1), (1, 0), (0, 2), (1, 2)})
    B = chain(2)
    q = (0, 0, 1)
    check(opens(P) == {0, 3, 7} and spec(3, opens(P)) == P, "non-T0 topology")
    for i in range(2):
        sec = (i, 2)
        check(mono(B, P, sec) and mono(P, B, q), "continuous quotient section")
        for a in range(3):
            lift = sec[q[a]]  # m29
            check(P[lift][a] and P[a][lift], "label equivalence")
    ranks = (0, 1, 1, 2, 2, 3)
    D = table(6, {(i, j) for i in range(6) for j in range(6) if ranks[i] < ranks[j]})
    check(glb(D, 3, 4) == () and set(cuts(D, 3)) & set(cuts(D, 4)) == {0, 1, 2}, "no point pullback")
    check(glb(D, 1, 2) == (0,) and glb(D, 3, 5) == (3,), "nearby pullbacks")
    # -1 is the adjoined bottom, n >= 0 has opposite of the usual integer order.
    def rev(i, j):
        return i == -1 or (j >= 0 and j <= i)  # m30
    for i in range(24):
        check(rev(-1, i) and not rev(i, -1), "bottom")
        check(not rev(i, i + 1), "no integer generic for all integers")
        for j in range(24):
            check(rev(max(i, j), i) and rev(max(i, j), j), "down-directed integers")


def fixed():
    check(glb(chain(2), 0, 1) == (0,), "lower cones intersect, not union")
    D = table(3, set())
    unit = chain(1)
    three = chain(3)
    S = chain(2)
    M = table(5, {(0, i) for i in range(5)} | {(i, 4) for i in range(5)})
    A = table(6, {(0, 1), (2, 3), (4, 5)})
    f = (0, 1, 1, 2, 0, 2)
    case1 = tested(A, three, f, unit, (0,) * 6, (0,) * 3)
    check(case1 == (False, True, True) and lifts(A, three, f, 2), "missing triple")
    Adj = table(4, {(0, 1), (2, 3)})
    check(not lifts(Adj, three, f[:4], 2), "adjacent quotient not descent")
    final = {s for s in range(8) if sum(1 << i for i, y in enumerate(f[:4]) if (s >> y) & 1) in opens(Adj)}
    check(final == opens(three), "quotient open families")
    case2 = tested(D, unit, (0, 0, 0), M, (1, 2, 3), (4,))
    check(case2 == (True, False, True), "diamond independence")
    md = meets(M)
    cand = eligible(M, md, D, range(3), (1, 2, 3))
    check(len(cand) == 8 and (1, 2, 0) in cand, "atom matching")
    check(len({rho(md, (1, 2, 3), range(3), w) for w in range(5)}) == 5, "atom image")
    check(components(D, unit, (0, 0, 0), M, md, (1, 2, 3), (4,)) == (True, False), "descent not ED")
    A3 = table(4, {(0, 1)})
    a3, f3 = (0, 0, 1, 1), (0, 1, 0, 1)
    case3 = tested(A3, S, f3, S, a3, (1, 1))
    check(case3 == (True, True, False) and not probe(A3, S, f3, S, meets(S), a3, (1, 1)), "missing stratum")
    check(not mono(S, S, (1, 0)) and mono(S, S, (0, 1)), "monotone direction")
    check(eligible(S, meets(S), S, (0, 1), (0, 1)) == {(0, 0), (0, 1)}, "diagonal upper bounds")
    check(tested((), (), (), S, (), ()) == (True, True, True), "empty identity")
    check(tested((), unit, (), S, (), (1,)) == (False, False, False), "empty to nonempty")
    check(paths(S, 3) == {(0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1)}, "triples")
    check(point_joins(M, (1, 2)) == 4 and point_joins(M, ()) == 0, "lattice joins")
    # Explicit joint-lift fiber square and the principal non-T1 probe.
    g = (1, 0, 1)
    h = (1, 0, 0)
    left = {(a, w, c) for a in range(4) for w in range(2) for c in range(3) if (f3[a], w) == (g[c], h[c])}
    right = {(a, h[c], c) for a in range(4) for c in range(3) if f3[a] == g[c]}
    check(left == right and len(right) == 6, "set pullback")
    # Tags 0,1 and fresh star 2; principal at 1; exactly the opens with star also containing 1.
    tagspace = spec(3, {m for m in range(8) if not (m & 4) or m & 2})
    check(tagspace == table(3, {(1, 2)}), "principal probe")
    return case1, case2, case3


def grid():
    S = chain(2)
    md = meets(S)
    total = wins = 0
    for n in range(4):
        for A in preorders(n):
            for m in range(3):
                for B in preorders(m):
                    for f in it.product(range(m), repeat=n):
                        if not mono(A, B, f):
                            continue
                        for al in it.product(range(2), repeat=n):
                            if not mono(A, S, al):
                                continue
                            for be in it.product(range(2), repeat=m):
                                if not mono(B, S, be) or any(al[i] > be[f[i]] for i in range(n)):
                                    continue
                                ff, onto = components(A, B, f, S, md, al, be)
                                d = detection(A, B, f, S, md, al, be)
                                check(d == probe(A, B, f, S, md, al, be), "joint vs two-point test")
                                T = lifts(A, B, f, 3) and ff and onto and d
                                A1 = [i for i in range(n) if al[i] == 1]
                                B1 = [j for j in range(m) if be[j] == 1]
                                ep = {(f[i], f[j]) for i in A1 for j in A1 if A[i][j]}
                                need = {(i, j) for i in B1 for j in B1 if B[i][j]}
                                check(T == (lifts(A, B, f, 3) and ep == need), "closed-stratum oracle")
                                check(T == ordered_oracle(A, B, f, S, md, al, be), "ordered-family oracle")
                                total += 1
                                wins += int(T)
    return total, wins


def battery():
    cases = fixed()
    preorder_tests()
    seq_tests()
    geometry = upper_tests()
    counters = grid()
    print("three independent tests:", cases)
    print("finite Vietoris rectangles, closed graphs:", geometry)
    print("all labelled Sierpinski arrows (|A|<=3, |B|<=2), effective:", counters)
    print("symbolic tails, non-T0 quotient, nonsober chain and missing infimum: checked")


EDITS = [
    ("01", "e[i][j]", "e[j][i]"),
    ("02", "n) == image", "n).issuperset(image)"),
    ("03", "or X[t[i]][t[j]]", "or X[t[j]][t[i]]"),
    ("04", "X[w][u]", "X[u][w]"),
    ("05", ".intersection(", ".union("),
    ("06", "X[v][z]", "X[z][v]"),
    ("07", "v == b", "v != b"),
    ("08", "X[x][y]", "X[y][x]"),
    ("09", "md[al[j]][x]", "md[al[i]][x]"),
    ("10", "md[al[i]][w]", "w"),
    ("11", "all(X[x][y]", "any(X[x][y]"),
    ("12", "or X[u][v]", "or X[v][u]"),
    ("13", "== valid", "<= valid"),
    ("14", "or X[u][w]", "or X[w][u]"),
    ("15", "!= (i, u)", "!= (j, u)"),
    ("16", "A[a][d] and", "A[d][a] and"),
    ("17", "and C[t][s]", "and C[s][t]"),
    ("18", "md[al[a]][h[t]]", "h[t]"),
    ("19", "X[x][w]", "X[w][x]"),
    ("20", "f[z] == d", "f[a] == d"),
    ("21", "or (s >> i)", "or (s >> j)"),
    ("22", "(u & v) == u", "(u & v) == v"),
    ("23", "sub(h, U)", "sub(U, h)"),
    ("24", "(63 ^ T)", "T"),
    ("25", "(7 ^ V)", "V"),
    ("26", "star or tail", "star and tail"),
    ("27", "== limit_closure", "!= limit_closure"),
    ("28", "3 * (n + 1)", "2 * (n + 1)"),
    ("29", "sec[q[a]]", "sec[1 - q[a]]"),
    ("30", "j <= i", "i <= j"),
]


def mutate():
    src = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    killed = []
    undetected = []
    with tempfile.TemporaryDirectory() as d:
        path = Path(d, "subject.py")
        for key, old, new in EDITS:
            mark = "# m" + key
            matches = [i for i, s in enumerate(src) if s.rstrip().endswith(mark)]
            check(len(matches) == 1 and src[matches[0]].count(old) == 1, "mutation location " + key)
            i = matches[0]
            copy = src[:]
            copy[i] = src[i].replace(old, new, 1)
            check(sum(a != b for a, b in zip(copy, src)) == 1, "single-line change")
            path.write_bytes("".join(copy).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(path)]
            run = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            if run.returncode and b"CHECK: " in run.stderr:
                killed.append(key)
            else:
                undetected.append((key, run.returncode, run.stderr[-180:]))
    check(not undetected, "not killed by a mathematical check: " + repr(undetected))
    print("physical single-source-line mathematical mutants killed:", ",".join(killed))
    print("survivors: 0")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif not sys.argv[1:]:
        battery()
    else:
        raise SystemExit("usage: optional --mutate")
