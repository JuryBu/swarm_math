# -*- coding: utf-8 -*-
"""Exact finite regressions, not a machine proof of the general statements."""
import ast
import hashlib
import itertools
import math
import sys
from fractions import Fraction
from pathlib import Path


class Bad(Exception):
    pass


def ck(ok, tag):
    if not ok:
        raise Bad(tag)


def setup(p, n):
    global P, N
    P, N = p, n


def mon(e, c=1):
    return {tuple(e): c % P} if c % P else {}


def one(c=1):
    return mon((0,) * N, c)


def x(i):
    return mon([int(k == i) for k in range(N)])


def plus(*fs):
    h = {}
    for f in fs:
        for e, c in f.items():
            h[e] = (h.get(e, 0) + c) % P
    return {e: c for e, c in h.items() if c}


def times(f, g):
    h = {}
    for e, c in f.items():
        for v, a in g.items():
            t = tuple(i + j for i, j in zip(e, v))
            h[t] = (h.get(t, 0) + c * a) % P
    return {e: c for e, c in h.items() if c}


def power(f, k):
    ans = one()
    while k:
        if k % 2:
            ans = times(ans, f)
        f = times(f, f)
        k //= 2
    return ans


def neg(f):
    return times(one(-1), f)


def hasse(f, i, k):
    h = {}
    for e, c in f.items():
        if e[i] >= k:
            v = list(e)
            v[i] -= k
            h.update(mon(v, c * math.comb(e[i], k)))
    return h


def minors(f, g, n):
    a = [hasse(f, i, 1) for i in range(n)]
    b = [hasse(g, i, 1) for i in range(n)]
    return {(i, j): plus(times(a[i], b[j]), neg(times(a[j], b[i]))) for i, j in itertools.combinations(range(n), 2)}


def deg(f, n):
    return max(sum(e[:n]) for e in f)


def top(f, n):
    d = deg(f, n)
    return {e: c for e, c in f.items() if sum(e[:n]) == d}


def profile(forms, n):
    rows = [(deg(z, n) + 2, ij) for ij, z in forms.items() if z]
    best = max(d for d, ij in rows)
    return best, min(ij for d, ij in rows if d == best)


def bound(a, b, d, m, level, wedge):
    return (level - (a + b) * m) * d + m * wedge


def sharp(n, p, b, m):
    setup(p, n + 1)
    tau, u, v = x(n), x(n - 2), x(n - 1)
    h = one()
    for i in range(n - 2):
        h = times(h, x(i))
    a, d = b - 1, n - 2
    f = plus(times(tau, power(h, a)), u)
    g = plus(power(h, b), v)
    cusp = plus(power(f, b), neg(times(power(tau, b), power(g, a))))
    D, ij = profile(minors(f, g, n), n)
    if b % p:
        lead = times(times(one(b), power(tau, b - 1)), times(power(h, a * (b - 1)), u))
        D0, pair = b * d + 1, (0, n - 2)
    else:
        lead = times(neg(times(one(a), power(tau, b))), times(power(h, b * (a - 1)), v))
        D0, pair = a * d + 1, (0, n - 1)
    ck((D, ij) == (D0, pair), "max minor")
    ck(top(cusp, n) == lead, "coefficient over Fp(tau)")
    cm = power(cusp, m)
    ck(deg(cm, n) == bound(a, b, d, m, a * b * m, D), "sharp m")
    key = set()
    for i, j, k in itertools.product(range(4), range(a), range(3)):
        initial = times(times(power(top(f, n), i), power(top(g, n), j)), power(lead, k))
        support = tuple(e[:n] for e in initial)
        ck(len(support) == 1 and support not in key, "coordinate normal form")
        key.add(support)
    # A mixed virtual level: P=X^2 C^m.
    ck(deg(times(power(f, 2), cm), n) == bound(a, b, d, m, a * b * m + 2 * a, D), "level offset")


def basis_check():
    out = []
    for n, p, b in itertools.product((3, 4, 5), (2, 3, 5, 7), (3, 4, 5)):
        for m in (1, p):
            sharp(n, p, b, m)
            out.append((n, p, b, m))
    return len(out)


def trace(f, q):
    return {tuple((v + 1) // q - 1 for v in e): c for e, c in f.items() if all((v + 1) % q == 0 for v in e)}


def cartier_check():
    count = 0
    for n, p in itertools.product((4, 5), (2, 3, 5)):
        setup(p, n)
        s, u = x(0), x(1)
        m = p
        q = p * p
        k, j = divmod(q - 1, m)
        Q = plus(times(power(u, m), plus(one(-1), u)), s)
        E = times(power(u, j), power(Q, k))
        shift = mon([q - 1 if i != 1 else 0 for i in range(n)])
        z = times(E, shift)
        tr = trace(z, q)
        ck(tr.get((0,) * n) == pow(-1, k, p), "trace unit")
        ck(trace(trace(z, p), p) == tr, "iterate trace")
        ck(q * (deg(tr, n) + n) <= deg(z, n) + n, "contract")
        # Poison each omitted complement with a wrong residue.
        for i in range(2, n):
            ck(not trace(times(z, x(i)), q), "complement screen")
        count += 1
    return count


def wall(g, h, n):
    return not any(minors(g, h, n).values())


def wall_check():
    count = 0
    for p in (2, 3, 5):
        setup(p, 4)
        a, b, c = x(0), x(1), x(2)
        f, g = power(a, p * p), power(b, 2 * p)
        ck(wall(f, g, 4), "pure top")
        ck(wall(power(a, p), plus(a, power(a, p * p)), 4), "one generator")
        ck(wall(one(), b, 4), "constant")
        ck(not wall(plus(f, a), plus(g, b), 4), "perturbed full pair")
        ck(wall(plus(f, a, b), plus(g, a, b), 4), "dependent nonzero derivatives")
        ck(not wall(a, c, 4), "off-diagonal chart")
        count += 1
    return count


def char3_counterexample(e):
    a, y, z = x(0), x(1), x(2)
    A = plus(power(a, 6 * e), power(a, 3 * e), y)
    B = plus(power(a, 4 * e), z)
    U = plus(power(A, 2), neg(power(B, 3)))
    F = plus(a, U)
    C = plus(power(F, 2), neg(power(A, 3)))
    return A, B, U, F, C


def char3_counterexample_check():
    setup(3, 3)
    for e in (2, 3, 4, 6):
        A, B, U, F, C = char3_counterexample(e)
        ck(plus(F, neg(U)) == x(0), "char3_counterexample elementary")
        ck(top(F, 3) == mon((9 * e, 0, 0), 2), "char3_counterexample H")
        ck(top(C, 3) == mon((15 * e, 1, 0), 2), "first independent key")
        ck(profile(minors(F, A, 3), 3)[0] == 2, "interval wedge")
        ck(deg(B, 3) >= 3 * e + 2 and deg(B, 3) < deg(F, 3), "interval")
        ck(deg(C, 3) > deg(F, 3), "no low witness")
        starts = set()
        for i, j, k in itertools.product(range(5), range(2), range(4)):
            t = times(power(top(A, 3), i), times(power(top(F, 3), j), power(top(C, 3), k)))
            exp = next(iter(t))
            ck(exp not in starts, "char3_counterexample normal form")
            starts.add(exp)
    phi = plus(power(x(0), 2), neg(power(x(1), 3)))
    ck([hasse(phi, 1, j) for j in (1, 2, 3)] == [{}, {}, one(2)], "third Hasse")
    ck(hasse(power(x(1), 4), 1, 3) == x(1), "order-three coefficient")
    return len(starts)


def ps_filter(ds, order):
    u, v, w = [ds[i] for i in order]
    h = v * Fraction(1, 2)
    if u > 3 * h or not h < w <= 3 * h:
        return False
    if u < 3 * h and (2 * w != 3 * h or 2 * u <= 5 * h):
        return False
    return True


def raw_filter(ds, order):
    u, v, w = [ds[i] for i in order]
    return 2 * u <= 3 * v and v < 2 * w <= 3 * v and (2 * u == 3 * v or 4 * w == 3 * v)


def ps_check():
    ident, swap = (0, 1, 2), (0, 2, 1)
    os = list(itertools.permutations(range(3)))
    for i in range(13, 36):
        t = Fraction(i, 12)
        ds = (Fraction(3), Fraction(2), t)
        got = {o for o in os if raw_filter(ds, o)}
        ref = {ident}
        if t in (2, Fraction(8, 3)):
            ref.add(swap)
        if t == Fraction(9, 4):
            ref.add((1, 0, 2))
        ck(got == ref, "candidate permutations")
        got = {o for o in os if ps_filter(ds, o)}
        ck(got == ({ident, swap} if t == 2 else {ident}), "raised-first rejection")
    return 23 * len(os)


def cofactors(Z, X, W, R, a):
    L = plus(Z, neg(times(one(a), power(W, 2))))
    return [profile(minors(f, g, N), N)[0] for f, g in ((Z, X), (X, W), (Z, W), (L, X))]


def cofactor_check():
    setup(3, 3)
    for d in (4, 5, 7):
        T = plus(x(0), power(x(2), d))
        Z = plus(power(T, 3), T)
        X = plus(power(T, 2), x(1))
        phi = plus(power(Z, 2), neg(power(X, 3)), power(X, 2))
        R = x(2)
        W = plus(phi, R)
        D, g1, g2, g3 = cofactors(Z, X, W, R, 1)
        ck(deg(W, N) == 2 * d + 1, "quadratic witness")
        ck((D, g1, g2) == (d + 1, 3 * d + D, 2 * d + D), "cofactor order")
        ck(g3 == deg(W, N) + g1, "quadratic correction")
        ck(profile(minors(plus(Z, X), W, N), N)[0] == g1, "linear correction")
    # Formal outer derivative of the double root has exactly one cusp factor.
    X, Y = x(0), x(1)
    C = plus(power(Y, 2), neg(power(X, 3)))
    ck(hasse(power(C, 2), 1, 1) == times(Y, C), "double cusp derivative")
    return 3


def flow(F, t, r):
    a, b, h, w = F
    z = a
    for j in range(1, r + 1):
        z = plus(z, neg(times(one(math.comb(r, j)), times(power(b, r - j), times(power(h, j - 1), power(t, j))))))
    return z, plus(b, times(h, t)), h, w


def shift(F, c, r):
    a, b, h, w = F
    delta = plus(times(h, a), power(b, r))
    return a, b, h, plus(w, times(c, delta))


def lift_check():
    for p, r in ((2, 2), (3, 2), (3, 3), (5, 2)):
        setup(p, 4)
        I = tuple(x(i) for i in range(4))
        c = plus(I[2], one())
        a = flow(I, neg(I[3]), r)
        b = shift(a, c, r)
        v = flow(b, b[3], r)
        out = shift(v, neg(c), r)
        t = times(c, plus(times(I[2], I[0]), power(I[1], r)))
        want = flow(I, t, r)
        ck(out == want and out[3] == I[3], "stable lift")
        ck(flow(want, neg(t), r) == I, "flow inverse")
        ck(want[1] == plus(I[1], times(I[2], t)), "sign")
    return 4



def lexwt(e):
    return (sum(e),) + e[:-1]


def lex_form(forms):
    best = None
    which = None
    for ij, f in sorted(forms.items()):
        for e in f:
            v = list(e)
            for i in ij:
                v[i] += 1
            d = lexwt(tuple(v))
            if best is None or d > best:
                best, which = d, ij
    return best, which


def lex_check():
    for p, ij, val in [(3, (0, 1), (6, 3, 2, 0)), (5, (0, 2), (6, 4, 0, 1))]:
        setup(p, 4)
        a, b, c, e = [x(i) for i in range(4)]
        f, g = plus(power(a, 2), times(c, e)), plus(power(a, 3), times(power(b, 2), e))
        z = plus(power(f, 3), neg(power(g, 2)))
        w, pair = lex_form(minors(f, g, 4))
        ck(pair == ij and tuple(i + j for i, j in zip(w, lexwt((1, 0, 0, 0)))) == val, "lex wedge")
        ck(max(map(lexwt, z)) == val, "lex cusp")
    return 2


def finite_semigroup(t, v, w):
    for i, j in itertools.product(range(sum(t) + 1), repeat=2):
        if tuple(i * a + j * b for a, b in zip(v, w)) == t:
            return True
    return False


def nag_check():
    setup(3, 4)
    I = tuple(x(i) for i in range(4))
    d = plus(times(I[0], I[2]), power(I[1], 2))
    A, B, C, _ = flow(I, d, 2)
    tops = tuple(max(z, key=lexwt)[:3] for z in (A, B, C))
    ck(tops == ((2, 0, 3), (1, 0, 2), (0, 0, 1)), "Nagata lead")
    for a, b, c in itertools.permutations(tops):
        ck(not finite_semigroup(a, b, c), "no initial inclusion")
        ck(b[0] * c[2] != b[2] * c[0], "pair independent")
    for b, c in itertools.permutations(tops, 2):
        ck(finite_semigroup(tuple(i + 2 * j for i, j in zip(b, c)), b, c), "semigroup positive")
    ck(minors(A, B, 3)[(0, 1)] == one(), "Nagata unit determinant")
    return 6



def levels():
    return {(m, n) for m in range(1, 5) for n in range(6 * m, 5 * m + 5)
            if any(2 * i + 3 * j == n - 6 * m for i in range(8) for j in range(8))}


def residual_check():
    ck(levels() == {(1, 6), (1, 8), (1, 9), (2, 12), (2, 14), (3, 18), (4, 24)}, "remaining degrees")
    setup(3, 2)
    A, B = x(0), x(1)
    C = plus(power(A, 2), neg(power(B, 3)))
    for l, m in itertools.product(range(3), repeat=2):
        f = plus(C, times(one(l), times(A, B)), times(one(m), power(B, 2)), A)
        dx, dy = hasse(f, 0, 1), hasse(f, 1, 1)
        wt = lambda e: 3 * e[0] + 2 * e[1]
        ck(max(map(wt, dx)) == 3, "simple side")
        d = max(map(wt, dy), default=-1)
        ck((d == 3) == bool(l) and (l or d <= 2), "mixed term gate")
    return 9


MUT = (
    ("basis_check", "level - (a + b) * m", "level - (a + b - 1) * m"),
    ("basis_check", "if b % p:", "if a % p:"),
    ("basis_check", "range(n - 2):", "range(n - 3):"),
    ("basis_check", "times(tau, power(h, a))", "times(power(tau, 2), power(h, a))"),
    ("cartier_check", "all((v + 1) % q == 0 for v in e)", "all((v + 1) % q == 0 for v in e[:2])"),
    ("cartier_check", "(v + 1) // q - 1", "(v + 1) // q"),
    ("wall_check", "not any(minors(g, h, n).values())", "not bool(minors(g, h, n)[(0, 1)])"),
    ("wall_check", "neg(times(a[j], b[i]))", "times(a[j], b[i])"),
    ("wall_check", "range(n), 2)", "range(1, n), 2)"),
    ("char3_counterexample_check", "power(a, 3 * e), y", "power(a, 3 * e), z"),
    ("char3_counterexample_check", "F = plus(a, U)", "F = plus(y, U)"),
    ("char3_counterexample_check", "c * math.comb(e[i], k)", "c * math.comb(e[i], k) * math.factorial(k)"),
    ("char3_counterexample_check", "v[i] -= k", "v[i] -= 1"),
    ("ps_check", "2 * u <= 5 * h", "2 * u <= h"),
    ("ps_check", "2 * w != 3 * h", "2 * w == 3 * h"),
    ("ps_check", "4 * w == 3 * v", "4 * w == 2 * v"),
    ("cofactor_check", "power(T, 3), T", "power(T, 3), power(T, 2)"),
    ("cofactor_check", "power(X, 2))", "neg(power(X, 2)))"),
    ("cofactor_check", "times(one(a), power(W, 2))", "times(one(a), W)"),
    ("residual_check", "5 * m + 5", "5 * m + 4"),
    ("residual_check", "3 * e[0] + 2 * e[1]", "2 * e[0] + 3 * e[1]"),
    ("lex_check", "(sum(e),) + e[:-1]", "(sum(e),) + e[1:]"),
    ("lex_check", "v[i] += 1", "v[i] += 2"),
    ("nag_check", "i * a + j * b", "i * a - j * b"),
    ("nag_check", "range(sum(t) + 1), repeat=2", "range(1), repeat=2"),
    ("lift_check", "flow(b, b[3], r)", "flow(b, I[3], r)"),
    ("lift_check", "power(h, j - 1)", "power(h, j)"),
    ("lift_check", "shift(v, neg(c), r)", "shift(v, c, r)"),
)


def mutation_checks(src):
    body = src.split("\nMUT = (")[0]
    totals = {}
    for name, old, new in MUT:
        ck(body.count(old) == 1, "edit anchor: " + old)
        g = {"__name__": "mutant"}
        exec(compile(body.replace(old, new), "<mutant>", "exec"), g)
        try:
            g[name]()
        except g["Bad"]:
            totals[name] = totals.get(name, 0) + 1
        else:
            raise Bad("undetected: " + name + " " + old)
    return totals


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    data = Path(__file__).read_bytes()
    src = data.decode("utf-8")
    ck(not src.startswith("\ufeff") and b"\r" not in data, "encoding")
    ck(max(map(len, data.splitlines())) <= 240, "byte width")
    for h in ast.walk(ast.parse(src)):
        ck(not isinstance(h, (ast.Assert, ast.Div)) and type(h).__name__ != "Match", "syntax")
        ck(not isinstance(h, ast.Constant) or not isinstance(h.value, float), "float")
        ck(not isinstance(h, ast.Attribute) or h.attr != "bit_count", "method")
        ck(not isinstance(h, ast.Call) or not isinstance(h.func, ast.Name) or h.func.id != "float", "float call")
        ck(not isinstance(h, ast.BinOp) or not isinstance(h.op, ast.Pow) or not isinstance(h.right, ast.UnaryOp), "neg pow")
    for f in (basis_check, cartier_check, wall_check, char3_counterexample_check, ps_check, cofactor_check, lift_check, lex_check, nag_check, residual_check):
        print(f.__name__, f())
    for name, count in sorted(mutation_checks(src).items()):
        print("mutants killed", name, count)
    print("OK: finite exact tests; no global wildness claim.")


if __name__ == "__main__":
    main()
