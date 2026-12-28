"""Independent inverse-brace audit. Default: finite checks and physical mutation campaign."""
import ast
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def need(test, label):
    if not test:
        raise Failure(label)


def table(items, fun):
    return tuple(tuple(items.index(fun(a, b)) for b in items) for a in items)


def op(T, *xs):
    result = xs[0]
    for x in xs[1:]:
        result = T[result][x]
    return result


def inv(T):
    X = range(len(T))
    for a, b, c in itertools.product(X, repeat=3):
        need(T[T[a][b]][c] == T[a][T[b][c]], "associativity")
    out = []
    for a in X:
        candidates = [b for b in X if op(T, a, b, a) == a and op(T, b, a, b) == b]
        need(len(candidates) == 1, "inverse uniqueness")
        out.append(candidates[0])
    return out


def inverse2(kind):
    maps = [a for a in itertools.product((-1, 0, 1), repeat=2) if a[0] == -1 or a[0] != a[1]]
    if kind == "B":
        maps = [a for a in maps if -1 in a]
    elif kind == "B1":
        maps = [a for a in maps if -1 in a or a == (0, 1)]
    def comp(a, b):
        return tuple(-1 if v == -1 else a[v] for v in b)
    return table(maps, comp)


def extend(T, top):
    n = len(T)
    def calc(x, y):
        if x == n or y == n:
            return min(x, y) if top else n
        return T[x][y]
    return table(list(range(n + 1)), calc)


def pro(T, U):
    X = list(itertools.product(range(len(T)), range(len(U))))
    return table(X, lambda a, b: (T[a[0]][b[0]], U[a[1]][b[1]]))


def allrows(T, k):
    # Backtrack only a(xy)=(ax) k (ay). No derived support/Clifford restrictions.
    n = len(T)
    X = range(n)
    sand = tuple(tuple(T[T[x][k]][y] for y in X) for x in X)
    answer = set()
    def visit(r):
        while True:
            before = r.count(-1)
            for i in X:
                if r[i] < 0:
                    continue
                for j in X:
                    if r[j] < 0:
                        continue
                    t, v = T[i][j], sand[r[i]][r[j]]
                    if r[t] == -1:
                        r[t] = v
                    elif r[t] != v:
                        return
            if r.count(-1) == before:
                break
        if -1 not in r:
            answer.add(tuple(r))
            return
        i = r.index(-1)
        for x in X:
            s = r[:]
            s[i] = x
            visit(s)
    visit([-1] * n)
    return answer


def compatible(a, f, b, g, D):
    # Two assigned rows must agree if their labels coincide. Associativity fixes product rows.
    if a == b and f != g:
        return False
    if f[a] == a and g[b] == b and f[b] != g[a]:
        return False
    e, h = f[b], g[a]
    fg = tuple(f[x] for x in g)
    gf = tuple(g[x] for x in f)
    if fg not in D[e] or gf not in D[h]:
        return False
    assignments = ((a, f), (b, g), (e, fg), (h, gf))
    return all(i != j or m == n for i, m in assignments for j, n in assignments)


def raw_audit(A, D, neg):
    X = range(len(A))
    def t(*args):
        return op(A, *args)
    def r(a):
        return t(a, neg[a])
    def d(a):
        return t(neg[a], a)
    def eq(x, y, label):
        need(x == y, label)
    for a in X:
        k = neg[a]
        for f in D[a]:
            for x in X:
                P, Q = f[x], f[neg[x]]
                w = t(k, Q, k)
                eq(t(P, w, P), P, "rawInner")
                eq(t(w, P, w), w, "rawOuter")
                eq(w, neg[P], "rawInverse")
                eq(t(a, neg[Q], a), P, "rawReverse")
                eq(t(r(a), P), P, "rawLeft")  # MUT: t(d(a), P)
                eq(t(P, d(a)), P, "rawRight")  # MUT: t(P, r(a))
                eq(t(r(P), r(a)), r(P), "rawRange")  # MUT: t(r(P), d(a))
                eq(t(d(P), d(a)), d(P), "rawDomain")  # MUT: t(d(P), r(a))
                for y in X:
                    eq(t(k, f[t(x, y)]), t(k, P, k, f[y]), "rawEndo")


def reduce_rows(T):
    I = inv(T)
    X = range(len(T))
    D = [allrows(T, I[a]) for a in X]
    raw_audit(T, D, I)
    raw = tuple(map(len, D))
    bad = tuple(a for a in X if T[a][I[a]] != T[I[a]][a])
    history = []
    while all(D):
        N = []
        lost = [0, 0]
        for a in X:
            keep = set()
            for f in sorted(D[a]):
                if not all(any(compatible(a, f, b, g, D) for g in D[b]) for b in X):
                    if a == 1:
                        lost[0] += 1
                    continue
                # An inverse b must exist: (ab)a=a, (ba)b=b, evaluated by associativity.
                if not any(f[g[a]] == a and g[f[b]] == b and compatible(a, f, b, g, D)
                           for b in X for g in D[b]):
                    if a == 1:
                        lost[1] += 1
                    continue
                keep.add(f)
            N.append(keep)
        hist = tuple(map(len, N))
        history.append((hist, tuple(lost)))
        if N == D:
            break
        D = N
    return raw, history, D, bad


def examples():
    b, b1, i = (inverse2(k) for k in ("B", "B1", "I"))
    return (("B2", b), ("B2^1", b1), ("I2", i), ("B2+bottom", extend(b, False)),
            ("B2^1+bottom", extend(b1, False)), ("I2+bottom", extend(i, False)),
            ("I2+top", extend(i, True)))


def fixtures():
    c2 = ((0, 1), (1, 0))
    mx = ((0, 1), (1, 1))
    p = list(itertools.permutations(range(3)))
    s3 = table(p, lambda a, b: tuple(a[i] for i in b))
    opp = tuple(zip(*s3))
    v = table(list(range(3)), lambda a, b: a if a == b else 0)
    # Wang, Example 3.15, second circle table: 0 and two groups C2 with cross product 0;
    # multiplicative rows are 2x2 matrix units, labels 0,E00,E11,E01,E10.
    a5 = ((0, 0, 0, 0, 0), (0, 1, 0, 3, 0), (0, 0, 2, 0, 4), (0, 3, 0, 1, 0), (0, 0, 4, 0, 2))
    m5 = ((0, 0, 0, 0, 0), (0, 1, 0, 3, 0), (0, 0, 2, 0, 4), (0, 0, 3, 0, 1), (0, 4, 0, 2, 0))
    return (("strict-C2", c2, mx), ("S3-opposite", s3, opp), ("nonunital-V", v, v),
            ("Brandt-circle", a5, m5), ("strict-S3xC2", pro(s3, c2), pro(opp, mx)),
            ("strict-VxC2", pro(v, c2), pro(v, mx)), ("strict-BrandtxC2", pro(a5, c2), pro(m5, mx)))


def audit(A, C):
    I, J = inv(A), inv(C)
    X = range(len(A))
    H = [x for x in X if A[x][x] == x]
    E = [x for x in X if C[x][x] == x]
    def t(*args):
        return op(A, *args)
    def L(a, x):
        return C[a][x]
    def lam(a, x):
        return A[I[a]][L(a, x)]
    def r(a):
        return A[a][I[a]]
    def d(a):
        return A[I[a]][a]
    def eq(x, y, label):
        need(x == y, label)
    ideals = [frozenset(C[a]) | {a} for a in X]
    for a, x in itertools.product(X, repeat=2):
        P, Q, k = L(a, x), L(a, I[x]), I[a]
        w = t(k, Q, k)
        eq(I[t(a, x)], t(I[x], k), "reverse")  # MUT: t(k, I[x])
        eq(I[k], a, "invol")  # MUT: k
        eq(t(a, k, a), a, "inner")  # MUT: t(k, a, k)
        eq(t(k, a, k), k, "outer")  # MUT: t(a, k, a)
        eq(t(P, k, Q, k, P), P, "expandP")  # MUT: t(P, Q, k, P)
        eq(t(Q, k, P, k, Q), Q, "expandQ")  # MUT: t(Q, P, k, Q)
        eq(t(P, w, P), P, "inverse1")  # MUT: t(w, P, w)
        eq(t(w, P, w), w, "inverse2")  # MUT: t(P, w, P)
        eq(w, I[P], "unique")  # MUT: t(k, Q)
        eq(t(a, I[Q], a), P, "reverseSandwich")  # MUT: t(a, Q, a)
        eq(t(r(a), P), P, "absorbR")  # MUT: t(a, P)
        eq(t(P, d(a)), P, "absorbD")  # MUT: t(P, a)
        eq(t(r(a), r(P)), r(P), "rangeLE")  # MUT: r(a)
        eq(t(d(P), d(a)), d(P), "domainLE")  # MUT: d(a)
        eq(t(a, lam(a, x)), P, "recover")  # MUT: t(lam(a, x), a)
        eq(lam(a, I[x]), I[lam(a, x)], "endoInv")  # MUT: lam(a, x)
        for y in X:
            eq(L(a, t(x, y)), t(P, k, L(a, y)), "leftDist")  # MUT: t(P, L(a, y), k)
            eq(lam(a, t(x, y)), t(lam(a, x), lam(a, y)), "endo")  # MUT: t(lam(a, y), lam(a, x))
        if ideals[a] == ideals[x]:
            eq(r(x), r(a), "greenR")
            eq(d(x), d(a), "greenD")
    for h in H:
        u = J[h]
        v = L(u, h)
        z = L(h, u)
        eq(I[h], h, "idStar")
        eq(L(h, v), h, "circRegular")
        eq(L(h, L(u, t(h, h))), h, "idemStart")
        eq(L(h, t(v, I[u], v)), h, "innerExpansion")
        eq(t(h, I[h], L(h, I[u]), I[h], h), h, "outerExpansion")
        eq(t(h, L(h, I[u]), h), I[z], "idemInverse")
        eq(z, h, "idemTransfer")
        eq(L(h, h), h, "subset")
    for e in E:
        p, q = r(e), d(e)
        eq(lam(e, e), q, "lambdaee")  # MUT: L(e, e)
        eq(lam(e, p), q, "lambdaRange")  # MUT: L(e, p)
        eq(lam(e, q), q, "lambdaDomain")  # MUT: L(e, q)
        eq(lam(e, p), t(lam(e, e), I[lam(e, e)]), "rangeFactor")  # MUT: e
        eq(lam(e, q), t(I[lam(e, e)], lam(e, e)), "domainFactor")  # MUT: e
        eq(t(e, q), e, "recoverE")  # MUT: q
        eq(L(e, p), e, "circRange")  # MUT: p
        eq(L(e, q), e, "circDomain")  # MUT: q
        eq(L(p, p), p, "rangeIdem")  # MUT: L(p, e)
        eq(L(q, q), q, "domainIdem")  # MUT: L(q, e)
        eq(L(p, e), L(e, p), "commRange")  # MUT: p
        eq(L(q, e), L(e, q), "commDomain")  # MUT: q
        eq(t(q, d(p)), q, "qLEp")  # MUT: e
        eq(t(r(q), p), p, "pLEq")  # MUT: e
        eq(p, q, "equalE")  # MUT: e
    for a in X:
        e = L(a, J[a])
        eq(L(e, e), e, "rangeCircleIdempotent")  # MUT: a
        eq(L(e, a), a, "circRecover")  # MUT: e
        eq(t(r(e), r(a)), r(e), "rangeOut")  # MUT: a
        eq(t(d(e), d(a)), d(e), "domainOut")  # MUT: a
        eq(t(r(a), r(e)), r(a), "rangeBack")  # MUT: e
        eq(t(d(a), d(e)), d(a), "domainBack")  # MUT: e
        eq(r(a), r(e), "rangeTransfer")  # MUT: a
        eq(d(a), d(e), "domainTransfer")  # MUT: a
        eq(r(a), d(a), "allSupports")  # MUT: I[a]
        for h in H:
            eq(r(t(a, h)), t(a, h, I[a]), "rangeProduct")  # MUT: t(a, h, a)
            eq(d(t(a, h)), t(h, d(a), h), "domainProduct")  # MUT: t(h, a, h)
            eq(t(a, h, I[a]), t(h, d(a)), "conjugate")  # MUT: t(a, h)
            eq(t(a, h, I[a], a), t(h, d(a), a), "rightMultiply")  # MUT: t(h, d(a))
            eq(t(a, h, d(a)), t(a, h), "reduceLeft")  # MUT: t(h, d(a))
            eq(t(h, d(a), a), t(h, a), "reduceRight")  # MUT: t(h, r(a))
            eq(t(a, h), t(h, a), "centrality")  # MUT: t(I[a], h)
    return len(H), len(E)


def positives(silent):
    for name, A, C in fixtures():
        h, e = audit(A, C)
        need((h < e) == name.startswith("strict"), "strict witness")
        if not silent:
            print("model", name, "n", len(A), "idempotents", h, e)


def tiny_control():
    # Raw truth-table enumeration independent of row filtering; on 2 points only 16 binary laws.
    count = 0
    tables = []
    for bits in itertools.product(range(2), repeat=4):
        T = (bits[:2], bits[2:])
        try:
            inv(T)
            tables.append(T)
        except Failure:
            pass
    for A in tables:
        i = inv(A)
        raw, hist, D, bad = reduce_rows(A)
        for C in tables:
            ok = all(C[a][A[x][y]] == op(A, C[a][x], i[a], C[a][y])
                     for a, x, y in itertools.product(range(2), repeat=3))
            if ok:
                need(all(C[a] in D[a] for a in range(2)), "row pruning lost positive")
                audit(A, C)
                count += 1
        for a in range(2):
            direct = {f for f in itertools.product(range(2), repeat=2) if
                      all(f[A[x][y]] == op(A, f[x], i[a], f[y]) for x, y in itertools.product(range(2), repeat=2))}
            need(direct == allrows(A, i[a]), "generator exhaustiveness")
    print("two-point", len(tables), "inverse laws;", count, "labeled braces")


def finite():
    positives(False)
    tiny_control()
    for name, T in examples():
        raw, history, rows, bad = reduce_rows(T)
        need(bad and all(not rows[a] for a in bad), "non-Clifford row obstruction")
        print(name, "raw", raw, "rounds", history, "unequal-support rows", bad)


def mutated_sources(s):
    for i, line in enumerate(s.splitlines(True)):
        if "  # MUT: " not in line or not line.lstrip().startswith("eq("):
            continue
        old, new = line.split("  # MUT: ")
        call = ast.parse(old.strip()).body[0].value
        x = call.args[0]
        lhs = ast.get_source_segment(old.strip(), x)
        label = call.args[2].value
        front = old.index("eq(") + 3
        line2 = old[:front] + new.strip() + old[front + len(lhs):] + "\n"
        L = s.splitlines(True)
        L[i] = line2
        yield label, "".join(L)


def campaign():
    path = Path(__file__)
    base = path.read_bytes()
    s = base.decode("ascii")
    need(b"\r" not in base and base.endswith(b"\n"), "LF")
    need(max(map(len, base.splitlines())) <= 115, "width")
    syntax = ast.parse(s)
    for n in ast.walk(syntax):
        if isinstance(n, ast.Constant):
            need(type(n.value) in (str, bytes, int, bool, type(None)), "scalar type")
    seen = set()
    with tempfile.TemporaryDirectory() as tmp:
        for label, mutant in mutated_sources(s):
            need(label not in seen, "repeat")
            seen.add(label)
            p = Path(tmp, label + ".py")
            p.write_bytes(mutant.encode("ascii"))
            for flags in ([], ["-O"]):
                ans = subprocess.run([sys.executable, "-B", "-S"] + flags + [str(p), "probe"],
                                     stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
                expected = ("FAIL " + label + "\n").encode("ascii")
                need((ans.returncode, ans.stdout, ans.stderr) == (1, expected, b""), "mutant " + label)
    need(len(seen) >= 45, "coverage")
    print("unique one-line mutants", len(seen), "killed in each child mode; stderr 0")


def main():
    if sys.argv[1:] == ["probe"]:
        positives(True)
        T = inverse2("B")
        I = inv(T)
        raw_audit(T, [allrows(T, k) for k in I], I)
        print("OK")
    elif not sys.argv[1:]:
        finite()
        campaign()
        print("PASS")
    else:
        raise Failure("usage")


if __name__ == "__main__":
    try:
        main()
    except Failure as ex:
        print("FAIL", ex)
        sys.exit(1)
