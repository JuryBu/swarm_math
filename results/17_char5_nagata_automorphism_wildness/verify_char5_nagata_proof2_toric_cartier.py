# Independent sparse F5 tests for the Frobenius-trace proof; CPython 3.9+.
import ast
import math
import sys
from pathlib import Path


class Fault(Exception):
    pass


def eq(got, expected, name):
    if got != expected:
        raise Fault("%s: %r != %r" % (name, got, expected))


def mono(i=0, j=0, k=0, c=1):
    return {(i, j, k): c % 5} if c % 5 else {}


ONE = mono()
X, Y, Z = mono(1), mono(0, 1), mono(0, 0, 1)


def add(*args):
    res = {}
    for pol in args:
        for e, c in pol.items():
            res[e] = (res.get(e, 0) + c) % 5
    return {e: c for e, c in res.items() if c}


def times(a, b):
    out = {}
    for (i, j, k), c in a.items():
        for (l, m, n), d in b.items():
            e = (i+l, j+m, k+n)
            out[e] = (out.get(e, 0) + c*d) % 5
    return {e: c for e, c in out.items() if c}


def scale(a, c):
    return times(a, mono(c=c))


def powp(a, n):
    if n < 0:
        raise ValueError("negative exponent")
    res = ONE
    while n:
        for _ in range(n % 5):
            res = times(res, a)
        n //= 5
        a = {(5*i, 5*j, 5*k): c for (i, j, k), c in a.items()}
    return res


def diff(a, j):
    out = {}
    for e, c in a.items():
        if e[j] % 5:
            u = list(e)
            u[j] -= 1
            out[tuple(u)] = c*e[j] % 5
    return out


def sub(a, b):
    return add(a, scale(b, -1))


def plug(a, s, t, z):
    out = {}
    for (i, j, k), c in a.items():
        tr = times(powp(s, i), times(powp(t, j), powp(z, k)))
        out = add(out, scale(tr, c))
    return out


def scalar(e, w):
    return sum(i*j for i, j in zip(e, w))


def deg(a, w):
    return max(scalar(e, w) for e in a)


def jac2(f, g, i, j):
    return sub(times(diff(f, i), diff(g, j)), times(diff(f, j), diff(g, i)))


def wedge(f, g, w):
    vals = []
    for i, j in ((1, 2), (2, 0), (0, 1)):
        a = jac2(f, g, i, j)
        if a:
            vals.append((deg(a, w) + w[i] + w[j], 3-i-j))
    return max(vals)


def cart(a, q):
    return {(i//q, j//q, k//q): c for (i, j, k), c in a.items()
            if i % q == q-1 and j % q == q-1 and k % q == q-1}


def boundary(P, c):
    # Q=s^N P((u+c)/s^2,(u+c)/s^3).  Q does not involve z.
    N = max(2*i+3*j for i, j, k in P)
    Q = {}
    for (i, j, k), a in P.items():
        term = times(mono(N-2*i-3*j), powp(add(Y, mono(c=c)), i+j))
        Q = add(Q, scale(term, a))
    rest = {j: a for (i, j, k), a in Q.items() if i == 0}
    eq(bool(rest), True, "boundary restriction nonzero")
    return N, Q, min(rest), rest


def coeff_trace(Q, m, q):
    n, r = divmod(q-1, m)
    v = times(mono(q-1, r, q-1), powp(Q, n))
    return cart(v, q), n, r


def disproof_bound(N, delta, D, m):
    return (N-5*m)*delta + m*D


def size_path(m, vQ, vu, B, q):
    n, r = divmod(q-1, m)
    return (q-1)*B-r*vu-n*vQ


def primary():
    eq(powp(add(ONE, Z), 5), add(ONE, mono(0, 0, 5)), "Frobenius third axis")
    f, g = add(powp(X, 2), Y), add(powp(X, 3), Z)
    eq(jac2(f, g, 0, 2), scale(X, 2), "wedge sign")
    eq(wedge(f, g, (1, 1, 1)), (4, 2), "complement selection")
    eq(diff(add(powp(X, 5), times(X, Y)), 0), Y, "wild differential")
    # Boundary unit and cusp powers. lambda=3, c=lambda^-1=2 in F5.
    C = sub(powp(Y, 2), scale(powp(X, 3), 3))
    for m in (1, 2, 3, 5, 6, 10, 15, 25):
        P = add(times(X, powp(C, m)), Y, ONE)
        N, Q, order, rest = boundary(P, 2)
        eq((N, order), (6*m+2, m), "cusp contact")
        eq(rest[m], 2 * pow(3, m, 5) % 5, "toric norm unit")
        for q in (5, 25, 125):
            if q <= m:
                continue
            H, n, r = coeff_trace(Q, m, q)
            eq((m*n+r, 0 <= r < m), (q-1, True), "trace remainder")
            eq(H.get((0, 0, 0)), pow(rest[m], n, 5), "chart trace unit")
    # Rational denominators: C(a / b) = C(a*b^(q-1))/b.
    # A regular representative and the same form times b/b give identical answers.
    a = add(mono(4, 4, 4, 3), mono(9, 4, 4, 2), mono(3, 4, 4))
    b = add(X, Y, ONE)
    measured = cart(times(times(a, b), powp(b, 4)), 5)
    eq(measured, times(cart(a, 5), b), "division by rational unit")
    eq(cart(a, 5), add(mono(c=3), scale(X, 2)), "last Frobenius digits")
    # Nonlinear pullback, separable but not required to be birational.
    s, u = add(X, powp(Y, 2)), add(times(X, Y), powp(X, 5), Y)
    J = jac2(s, u, 0, 1)
    eq(J, sub(add(X, ONE), scale(powp(Y, 2), 2)), "separable determinant")
    for i, j, k in ((4, 4, 4), (9, 4, 4), (3, 4, 4), (4, 3, 4), (4, 4, 3)):
        a = mono(i, j, k, 2)
        left = cart(times(plug(a, s, u, Z), J), 5)
        right = times(plug(cart(a, 5), s, u, Z), J)
        eq(left, right, "natural top trace")
    # End-to-end rational pullback for f=x^2+y,g=x^3+z, q=5, P=C.
    C0 = sub(powp(Y, 2), powp(X, 3))
    _, Q0, m0, _ = boundary(C0, 1)
    eq(coeff_trace(Q0, m0, 5)[0], add(ONE, Y), "rational target trace")
    U = sub(powp(g, 2), powp(f, 3))
    Jxy = jac2(f, g, 0, 1)
    num = times(times(powp(f, 31), powp(g, 3)), times(powp(U, 4), times(powp(Z, 4), Jxy)))
    eq(cart(num, 5), times(times(g, powp(f, 6)), Jxy), "cleared source trace")
    # F25 = F5[a]/(a^2-2); inverse Frobenius = Frobenius (period 2).
    def f25(u, v):
        a, b = u
        c, d = v
        return ((a*c+2*b*d) % 5, (a*d+b*c) % 5)
    for a in range(5):
        for b in range(5):
            root = (a, -b % 5)
            acc = (1, 0)
            for _ in range(5):
                acc = f25(acc, root)
            eq(acc, (a, b), "perfect extension q-root")
    # Additivity modulo exact differentials, over integers before reduction.
    h = add(*[mono(j, 5-j, 0, math.comb(5, j)//5) for j in range(1, 5)])
    eq(diff(h, 0), sub(powp(add(X, Y), 4), powp(X, 4)), "inverse Cartier dx")
    eq(diff(h, 1), sub(powp(add(X, Y), 4), powp(Y, 4)), "inverse Cartier dy")
    for q in (5, 25):
        for w in ((1, 2, 3), (11, 9, 7)):
            good = mono(q*2-1, q-1, q-1)
            bad = add(good, mono(q*3, q, 0))
            for a in (good, bad):
                lhs = q*(deg(cart(a, q), w)+sum(w))
                rhs = deg(a, w)+sum(w)
                eq(lhs <= rhs, True, "degree contraction with form shifts")
            eq(q*(deg(cart(good, q), w)+sum(w)), deg(good, w)+sum(w), "sharp log shift")
    # Verify chart inverse and Jacobian via Laurent exponent arithmetic.
    sm, tm = (1, -1), (3, -2)
    inverse = [tuple(tm[j]-i*sm[j] for j in (0, 1)) for i in (2, 3)]
    eq(inverse, [(1, 0), (0, 1)], "inverse monomials")
    eq(sm[0]*tm[1]-sm[1]*tm[0], 1, "unimodular chart")
    eq(tuple(sm[j]+tm[j]-1 for j in (0, 1)), (3, -4), "chart differential factor")
    eq(size_path(5, 90, 6, 18, 125), 48, "floor remainder loss")
    eq(size_path(5, 91, 6, 18, 625)<0, True, "amplify forbidden strict excess")
    return "unit/trace/pullback/rounding"


def stress():
    # Recompute all examples from expanded polynomials, not degree tables.
    w = (1, 1, 1)
    C = sub(powp(Y, 2), powp(X, 3))
    for v in (1, 2, 3, 4, 6):
        f = add(mono(10*v), Y)
        g = add(mono(15*v), mono(9*v), Z)
        U = sub(powp(g, 2), powp(f, 3))
        V = sub(powp(U, 5), scale(powp(f, 12), 2))
        D, chosen = wedge(f, g, w)
        eq(D, 9*v+1, "wild D")
        eq(chosen, 2, "wild complementary coordinate")
        eq(deg(U, w), 24*v, "wild first degree")
        eq(deg(V, w), 110*v+1, "wild equality")
        eq({e: c for e, c in V.items() if sum(e) == 110*v+1},
           mono(110*v, 1, 0, -24), "wild leading coefficient")
        eq(deg(V, w), 4*deg(U, w)+5*v+D, "old sharp step only")
        P = sub(powp(C, 5), scale(powp(X, 12), 2))
        N, _, m, _ = boundary(P, 1)
        eq((N, m), (30, 5), "wild fifth contact")
        eq(disproof_bound(N, 5*v, D, m), 70*v+5, "new bound distinct from old sharp step")
        eq(deg(V, w)>=disproof_bound(N, 5*v, D, m), True, "wild bound")
    f = add(mono(50), Y)
    g = add(mono(75), mono(70), mono(69), Z)
    U = sub(powp(g, 2), powp(f, 3))
    V = sub(powp(U, 5), scale(times(powp(f, 13), g), 2))
    R = sub(powp(V, 5), scale(times(powp(f, 69), U), 4))
    vals = [deg(a, w) for a in (f, g, U, V, R)]
    eq(vals, [50, 75, 145, 719, 3594], "two wild jumps")
    cum, hs = vals[0], []
    for d in vals[1:4]:
        new = math.gcd(cum, d)
        hs.append(cum//new)
        cum = new
    eq(hs, [2, 5, 5], "true ramification indices")
    VP = sub(powp(C, 5), scale(times(powp(X, 13), Y), 2))
    RP = sub(powp(VP, 5), scale(times(powp(X, 69), C), 4))
    D, _ = wedge(f, g, w)
    eq(D, 70, "two wild jumps D")
    for p, a, m in ((C, U, 1), (VP, V, 5), (RP, R, 25)):
        N, Q, m0, rest = boundary(p, 1)
        eq((N, m0), (6*m, m), "repeated wild contact")
        H, n, r = coeff_trace(Q, m, 125)
        eq(H.get((0, 0, 0)), pow(rest[m], n, 5), "repeated wild trace unit")
        vQ, vu, B = N*25 - deg(a, w), 150-deg(U, w), 125-D
        eq(size_path(m, vQ, vu, B, 125)>=0, True, "actual finite trace bound")
    f, g = add(mono(10), Y), add(mono(15), mono(10), Z)
    U = sub(powp(g, 2), powp(f, 3))
    A = sub(U, scale(times(f, g), 2))
    eq([deg(a, w) for a in (f, g, U, A)], [10, 15, 25, 21], "index-one correction")
    eq(boundary(sub(C, scale(times(X, Y), 2)), 1)[2], 1, "unit contact after h=1")
    # Same value semigroup and same abstract smooth algebra, different D.
    for j in (1, 2):
        f, g = mono(2), add(mono(3), powp(Y, j))
        U = sub(powp(g, 2), powp(f, 3))
        eq((wedge(f, g, w)[0], deg(U, w)), (j+2, j+3), "conductor-only barrier")
    # Different rationally independent weights; all tied total degrees need not tie in lex.
    f, g = add(X, powp(Z, 2)), add(Y, powp(Z, 3))
    U = sub(powp(g, 2), powp(f, 3))
    # lex W=(total, exponent x, exponent y), scalarized with large base; exact comparison.
    lex = lambda e: (sum(e), e[0], e[1])
    base = 32
    sw = (base**2+base, base**2+1, base**2)
    for a in (f, g, U, powp(U, 5), add(X, Y)):
        eq(max(a, key=lex), max(a, key=lambda e: scalar(e, sw)), "lex to integer weights")
    d = base**2
    eq(deg(U, sw)>=disproof_bound(6, d, wedge(f, g, sw)[0], 1), True, "lex example")
    eq(disproof_bound(9, 3, 4, 1), 16, "nonminimal virtual degree")
    return "tight wild / (2,5,5) / h=1 / lex"


# Mutate the actual source prefix, excluding this manifest and the runner.
# A mutation counts only if it reaches a named mathematical oracle (not a crash).
EDITS = (
    ("i % q == q-1", "i % q == 0", "p"),
    ("j % q == q-1", "j % q == 0", "p"),
    ("k % q == q-1", "k % q == 0", "p"),
    ("(i//q, j//q, k//q)", "(i//q+1, j//q, k//q)", "p"),
    ("(N-2*i-3*j)", "(N-2*i-3*j+1)", "p"),
    ("add(Y, mono(c=c)), i+j", "add(Y, mono(c=c)), i+2*j", "p"),
    ("add(Y, mono(c=c)), i+j", "add(Y, mono(c=1)), i+j", "p"),
    ("return N, Q, min(rest)", "return N, Q, max(rest)", "p"),
    ("v = times(mono(q-1, r, q-1)", "v = times(mono(q-1, r+1, q-1)", "p"),
    ("v = times(mono(q-1, r, q-1)", "v = times(mono(q-2, r, q-1)", "p"),
    ("3-i-j))", "i))", "p"),
    ("deg(a, w) + w[i] + w[j]", "deg(a, w) + w[i]", "p"),
    ("return max(vals)", "return min(vals)", "p"),
    ("sub(times(diff(f, i), diff(g, j)), times(diff(f, j), diff(g, i)))",
     "add(times(diff(f, i), diff(g, j)), times(diff(f, j), diff(g, i)))", "p"),
    ("out[tuple(u)] = c*e[j] % 5", "out[tuple(u)] = c", "p"),
    ("+ c*d) % 5", "+ c+d) % 5", "p"),
    ("n //= 5", "n //= 6", "p"),
    ("5*k): c for (i, j, k), c in a.items()", "4*k): c for (i, j, k), c in a.items()", "p"),
    ("(N-5*m)*delta", "(N-6*m)*delta", "s"),
    ("(q-1)*B-r*vu-n*vQ", "(q-1)*B+r*vu-n*vQ", "p"),
    ("(q-1)*B-r*vu-n*vQ", "(q-1)*B-r*vu-(n+1)*vQ", "p"),
    ("mono(9*v), Z", "mono(8*v), Z", "s"),
    ("scale(powp(f, 12), 2)", "scale(powp(f, 12), 3)", "s"),
    ("mono(70), mono(69), Z", "mono(70), mono(68), Z", "s"),
    ("scale(times(powp(f, 13), g), 2)", "scale(times(powp(f, 13), g), 3)", "s"),
    ("scale(times(powp(f, 69), U), 4)", "scale(times(powp(f, 68), U), 4)", "s"),
    ("A = sub(U, scale(times(f, g), 2))", "A = sub(U, scale(times(f, g), 3))", "s"),
    ("cum//new)", "new//cum)", "s"),
    ("sm, tm = (1, -1), (3, -2)", "sm, tm = (1, -1), (2, -3)", "p"),
    ("math.comb(5, j)//5", "math.comb(5, j)%5", "p"),
    ("(a, -b % 5)", "(a, b % 5)", "p"),
    ("powp(f, 31), powp(g, 3)", "powp(f, 30), powp(g, 3)", "p"),
    ("base**2+base, base**2+1", "base**2+1, base**2+base", "s"),
)


def hygiene(data):
    eq((data.startswith(b"\xef\xbb\xbf"), b"\r" in data, data.endswith(b"\n")), (False, False, True), "encoding")
    eq(max(map(len, data.splitlines())) <= 240, True, "line width")
    tree = ast.parse(data.decode("utf-8"), feature_version=9)
    for a in ast.walk(tree):
        eq(type(a).__name__ in ("Assert", "Match"), False, "unsupported syntax")
        if isinstance(a, ast.Constant):
            eq(isinstance(a.value, float), False, "float literal")
        if isinstance(a, ast.Attribute):
            eq(a.attr in ("bit_count", "pairwise", "write_text"), False, "late API")
        if isinstance(a, ast.BinOp):
            eq(isinstance(a.op, ast.Pow) and isinstance(a.right, ast.UnaryOp), False, "negative power")
        if isinstance(a, ast.Call):
            eq(isinstance(a.func, ast.Name) and a.func.id == "float", False, "float call")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    data = Path(__file__).read_bytes()
    hygiene(data)
    print("F5 baseline:", primary())
    print("Edge cases:", stress())
    text = data.decode("utf-8").split("# Mutate the actual source prefix")[0]
    killed = []
    for idx, (old, new, mode) in enumerate(EDITS, 1):
        eq(text.count(old), 1, "unique mutation target %d" % idx)
        env = {}
        exec(compile(text.replace(old, new), "<mutant>", "exec"), env)
        try:
            env["primary" if mode == "p" else "stress"]()
        except env["Fault"] as err:
            killed.append(str(err).split(":")[0])
        else:
            raise Fault("surviving mutant %d" % idx)
    print("Source mutations rejected: %d/%d; oracles:" % (len(killed), len(EDITS)))
    for i, label in enumerate(killed, 1):
        print("%02d %s" % (i, label))
    print("PASS char5_nagata_proof2")


if __name__ == "__main__":
    main()
