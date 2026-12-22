"""Exact GGV finite-window checks. No external files are needed."""
import ast
import sys
from fractions import Fraction as F
from math import comb, gcd, lcm, isqrt
from pathlib import Path


def demand(value, tag):
    if not value:
        raise ValueError(tag)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def series(N):
    h = [F(0), F(3)]
    for k in range(2, N + 1):
        h.append(F(k - 1, 2 * k - 1) * dot(h[1:k], h[k-1:0:-1]))
    g, E = [F(1)], [F(0)]
    for k in range(1, N + 1):
        g.append(2 * dot(h[1:k+1], g[::-1]))
        E.append(2 * h[k] + dot(h[1:k+1], E[::-1]))
    b = [F(1)]
    for k in range(1, N + 1):
        b.append(2 * sum(j * h[j] * g[k-j] for j in range(1, k+1)))
    a = g[:]
    a[0] += 1
    C = [F(1)] + [v / 2 for v in E[1:]]
    K = [F(1, 2)] + [F(3, 2) * dot(C[:k], C[k-1::-1]) for k in range(1, N+1)]
    return h, a, b, E, K


def tm(sym, p):
    return [dot(sym[:len(p)-i], p[i:]) for i in range(len(p))]


def mul(p, r):
    v = [0] * (len(p) + len(r) - 1)
    for i, c in enumerate(p):
        for j, d in enumerate(r):
            v[i+j] += c*d
    return v


def solve_tri(Q, sign, K, rhs):
    v = [F(0)] * len(rhs)
    for i in reversed(range(len(v))):
        off = dot(K[1:len(v)-i], v[i+1:])
        v[i] = (rhs[i] + off) / (Q + sign*i - K[0])
    return v


def low(Q, E, K, R):
    te = tm(E, R)
    rhs = [F(-3, 2) * (r - t / 2) for r, t in zip(R, te)]
    return solve_tri(Q, -1, K, rhs)


def pencil(Q, E, K, p, R):
    f = solve_tri(Q + 1, 1, K, [Q * x for x in p])
    V = low(Q, E, K, R)
    return dot(E[1:], mul(f, R)) + F(4, 3) * dot(K[1:], mul(f, V))


def mon(n, i):
    return [F(int(i == j)) for j in range(n)]


def solve(m, r):
    n = len(r)
    a = [row[:] + [t] for row, t in zip(m, r)]
    for i in range(n):
        k = next(j for j in range(i, n) if a[j][i])
        a[k], a[i] = a[i], a[k]
        pivot = a[i][i]
        a[i] = [v / pivot for v in a[i]]
        for j in range(n):
            if j != i:
                scale = a[j][i]
                a[j] = [v - scale*w for v, w in zip(a[j], a[i])]
    return [row[-1] for row in a]


def raw_rows(q, n, a, b):
    return [[(q+j)*a[k-j]-b[k-j] if j <= k else F(0) for j in range(2*n+1)] for k in range(n, 2*n+1)]


def raw_poly(q, n, a, b):
    m = raw_rows(q, n, a, b)
    v = solve([[m[i][j] for i in range(n)] for j in range(n)], [-m[n][j] for j in range(n)]) + [F(1)]
    coeff = [sum(v[i] * m[i][n+j] for i in range(n+1)) for j in range(n+1)]
    return [c / coeff[-1] for c in coeff]


def cofactor(rows, n):
    mat, sgn, prev = [r[:] for r in rows], 1, 1
    for j in range(n):
        k = next((k for k in range(j, n + 1) if mat[k][j]), None)
        if k is None:
            return [0] * (n + 1)
        if k != j:
            mat[j], mat[k] = mat[k], mat[j]
            sgn = -sgn
        pivot = mat[j][j]
        for k in range(j+1, n+1):
            z = mat[k][j]
            for i in range(j+1, 2*n+1):
                t, rem = divmod(mat[k][i]*pivot - z*mat[j][i], prev)
                demand(rem == 0, "Bareiss division")
                mat[k][i] = t
        prev = pivot
    orient = -1 if n*(n-1)//2 % 2 else 1
    return [sgn*orient*c for c in mat[-1][n:]]


def cone_diffs(n, Q, a, b):
    seeds = [raw_rows(q, n, a, b) for q in (0, 1)]
    scales = [lcm(*(c.denominator for z in seeds for c in z[i])) for i in range(n+1)]
    blocks = []
    for q in range(Q, Q+n+2):
        rows = raw_rows(q, n, a, b)
        blocks.append(cofactor([[int(v*scales[i]) for v in row] for i, row in enumerate(rows)], n))
    ds = []
    while blocks:
        ds.append(blocks[0])
        blocks = [[y-x for x, y in zip(b1, b2)] for b1, b2 in zip(blocks, blocks[1:])]
    return ds


def shift(p, x):
    return [sum(c * comb(i, j) * x**(i-j) for i, c in enumerate(p) if i >= j) for j in range(len(p))]


def bern_bound(p, left, step):
    d, n = shift(p, left), len(p)-1
    return max(abs(sum(d[j] * step**j * F(comb(s, j), comb(n, j)) for j in range(s+1))) for s in range(n+1))


def cone_ratio(p, A, B):
    tp = shift(p, A)
    demand(min(tp) > 0, "bad high cone")
    H = sum(c * B**j for j, c in enumerate(p))
    L = max(bern_bound(p, j*A/4, A/4) for j in range(4))
    return -(-L // H)


def tilt(kmax, bits):
    D = 1 << bits
    lo, hi = [0, 3*D//5], [0, (3*D+4)//5]
    for k in range(2, kmax+2):
        den = (2*k-1)*D
        m = (k-1)//2
        p = 2*dot(lo[1:m+1], lo[k-1:k-m-1:-1])
        v = 2*dot(hi[1:m+1], hi[k-1:k-m-1:-1])
        if k % 2 == 0:
            p += lo[k//2]**2
            v += hi[k//2]**2
        lo.append((k-1)*p//den)
        hi.append(((k-1)*v + den-1)//den)
    return F(5*lo[-1], hi[-2])


def modmom(N, mod):
    demand(mod >= 3 and all(mod % t for t in range(2, isqrt(mod)+1)) and 2*N-1 < mod, "bad prime")
    h = [0, 3]
    for k in range(2, N+1):
        m = (k-1)//2
        v = 2*dot(h[1:m+1], h[k-1:k-m-1:-1])
        if k % 2 == 0:
            v += h[k//2]**2
        h.append((k-1)*v*pow(2*k-1, mod-2, mod) % mod)
    return h


def prefix(n, Q, mod, h, ds):
    # Shift forward differences at Q back to 2n+1 by integral generalized binomials.
    buf = [[v % mod for v in p] for p in ds]
    steps = Q - (2*n+1)
    factors = [((-1)**k)*comb(steps+k-1, k) for k in range(n+2)]
    cur = [[sum(factors[k]*buf[k+j][i] for k in range(n+2-j)) % mod for i in range(n+1)] for j in range(n+2)]
    vals = []
    for q in range(2*n+1, Q):
        value = dot(cur[0], h[q+n:q+2*n+1]) % mod
        vals.append(value)
        for j in range(n+1):
            cur[j] = [(x+y) % mod for x, y in zip(cur[j], cur[j+1])]
    demand(cur[0] == buf[0], "forward recurrence")
    return vals


def verify_forms(n, q):
    h, a, b, E, K = series(2*n+2)
    demand(all(dot(a[:k+1], K[k::-1]) == b[k] for k in range(2*n+1)), "symbol")
    raw = raw_poly(q, n, a, b)
    Q = q+n-1
    for j in range(n):
        demand(pencil(Q, E, K, raw, mon(n, j)) == 0, "full pencil")
    # Lower block checked in t against the original linearized equation, without division by Phi.
    R = list(map(F, range(1, n+1)))
    T, U = R[::-1], low(Q, E, K, R)[::-1]
    for k in range(n):
        raw_low = sum(((q+j)*a[k-j]-b[k-j])*U[j] for j in range(k+1))
        demand(raw_low + 3*T[k] == 0, "low block")
    # Compare old ungauged gA determinant and tail monic vector, after clearing each row.
    rows = raw_rows(q, n, a, b)
    mat = []
    for row in rows:
        scale = lcm(*(v.denominator for v in row))
        mat.append([int(v*scale) for v in row])
    cf = cofactor(mat, n)
    demand(cf[-1] != 0 and [F(z, cf[-1]) for z in cf] == raw, "cofactor")
    return True


def small_cases():
    verify_forms(3, 27)
    h, a, b, E, K = series(30)
    demand(h[1:5] == [3, 3, F(36, 5), F(783, 35)], "moments")
    p = [3, -4, 1]
    demand(shift(p, F(7)) == [24, 10, 1], "translation")
    demand(bern_bound([0, 4, -4], F(0), F(1)) == 2, "Bernstein")
    ratio = tilt(10, 48)
    demand(0 <= h[11]/h[10] - ratio < F(1, 100000), "tilt")
    z = modmom(25, 1009)
    demand(all(z[k] == h[k].numerator * pow(h[k].denominator, 1007, 1009) % 1009 for k in range(1, 26)), "mod moments")
    n, Q = 3, 20
    ds = cone_diffs(n, Q, a, b)
    got = prefix(n, Q, 1009, z + modmom(30, 1009)[26:], ds)
    for ix, val in enumerate(got):
        q = 2*n+1+ix
        direct = cone_diffs(n, q, a, b)[0]
        demand(val == dot(direct, z[q+n:q+2*n+1]) % 1009 if q+2*n <= 25 else True, "prefix direct")
    return True


def mutations(src):
    specs = (
        ("series", "k - 1, 2 * k - 1", "k + 1, 2 * k - 1"),
        ("series", "2 * h[k] +", "3 * h[k] +"),
        ("series", "C[k-1::-1]", "C[k::-1]"),
        ("tm", "p[i:]", "p[:len(p)-i]"),
        ("solve_tri", "Q + sign*i - K[0]", "Q - sign*i - K[0]"),
        ("low", "r - t / 2", "r + t / 2"),
        ("pencil", "F(4, 3) * dot", "F(3, 4) * dot"),
        ("raw_rows", "(q+j)*a", "(q+k)*a"),
        ("cofactor", " - z*mat[j][i]", " + z*mat[j][i]"),
        ("shift", "comb(i, j)", "comb(i, i)"),
        ("bern_bound", "comb(n, j)", "comb(n, n)"),
        ("tilt", "5*lo[-1]", "5*lo[-2]"),
        ("modmom", "h[k//2]**2", "2*h[k//2]**2"),
        ("prefix", "h[q+n:q+2*n+1]", "h[q+n-1:q+2*n]"),
    )
    tree = ast.parse(src)
    lines = src.splitlines(True)
    count = 0
    for name, a, b in specs:
        node = next(z for z in tree.body if getattr(z, "name", None) == name)
        old = "".join(lines[node.lineno-1:node.end_lineno])
        demand(old.count(a) == 1, "mutation anchor")
        new = old.replace(a, b)
        ns = dict(globals())
        # Recompile whole module so indirect function calls see the mutated function.
        edited = "".join(lines[:node.lineno-1]) + new + "".join(lines[node.end_lineno:])
        ns["__name__"] = "source_mutant"
        exec(compile(edited, "<source mutant>", "exec"), ns)
        try:
            ns["small_cases"]()
        except (ValueError, ZeroDivisionError, StopIteration):
            count += 1
        else:
            raise ValueError("undetected mutant: " + name)
    return count


def independent(n, q0, q1, h, mod):
    g = [1]
    for k in range(1, 2*n+1):
        g.append(2*dot(h[1:k+1], g[::-1]) % mod)
    flat = []
    for k in range(n, 2*n+1):
        a, b = [], []
        for j in range(k+1):
            v = [g[k-m]*h[m-j] for m in range(j, k+1)]
            a.append((2*g[k-j]-2*sum(v)) % mod)
            b.append(((2*j-1)*g[k-j]-2*sum((m+j-1)*z for m, z in enumerate(v))) % mod)
        flat.append((a, b))
    for q in range(q0, q1):
        mat = []
        for a, b in flat:
            row = [(q*t+u) % mod for t, u in zip(a, b)]
            mat.append(row[:n] + [dot(row[n:], h[q+n:q+len(row)]) % mod])
        val = 1
        for j in range(n+1):
            z = next((v for v in range(j, n+1) if mat[v][j]), None)
            if z is None:
                val = 0
                break
            if z != j:
                val = -val
                mat[z], mat[j] = mat[j], mat[z]
            r = mat[j]
            val = val*r[j] % mod
            inv = pow(r[j], mod-2, mod)
            for k in range(j+1, n+1):
                rr = mat[k]
                fac = rr[j]*inv % mod
                for i in range(j+1, n+1):
                    rr[i] = (rr[i] - fac*r[i]) % mod
        yield val % mod


def concrete():
    Q, mod, B, k0 = 16000, 1000003, F(512, 100), 3072
    lower = tilt(k0, 200)
    demand((lower-B)*200 > F(27, 5)-B, "tilted tail mass")
    hmod = modmom(Q+30, mod)
    print("Tilt: floor(10^6 * certified lower mean)={}".format(1000000*lower//1))
    for n, A in ((13, F(5112, 1000)), (15, F(5115, 1000))):
        _, a, b, _, _ = series(2*n+1)
        ds = cone_diffs(n, Q, a, b)
        limits = []
        for p in ds:
            div = gcd(*p)
            demand(div > 0, "zero Newton polynomial")
            limits.append(cone_ratio([v//div for v in p], A, B))
        ratio, exp = B/A, Q+n-k0
        demand(ratio.numerator**exp > 200*max(limits)*ratio.denominator**exp, "tail power")
        vals = prefix(n, Q, mod, hmod, ds)
        f = (-1)**(n*(n-1)//2)
        seeds = [raw_rows(q, n, a, b) for q in (0, 1)]
        for i in range(n+1):
            f = f*lcm(*(c.denominator for z in seeds for c in z[i])) % mod
        demand(f != 0, "row scales")
        for x, y in zip(vals, independent(n, 2*n+1, Q, hmod, mod)):
            demand(x != 0 and x == y*f % mod, "independent prefix")
        print("W={} q={}..{}: {} paired, min={}, zero={}; q>={}: {} cones C={}".format(
            n-1, 2*n+1, Q-1, len(vals), min(vals), vals.count(0), Q, len(ds), max(limits)))


def hygiene(raw):
    demand(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and raw.endswith(b"\n"), "encoding")
    demand(max(map(len, raw.splitlines())) <= 240, "line width")
    src = raw.decode("utf-8")
    tree = ast.parse(src, feature_version=(3, 9))
    for z in ast.walk(tree):
        demand(not isinstance(z, ast.Assert) and type(z).__name__ != "Match", "syntax")
        demand(not isinstance(z, ast.Constant) or type(z.value).__name__ != "float", "literal")
        demand(not isinstance(z, ast.Attribute) or z.attr not in ("bit_count", "pairwise"), "API")
        demand(not isinstance(z, ast.Name) or z.id != "float", "conversion")
        if isinstance(z, ast.BinOp) and isinstance(z.op, ast.Pow):
            demand(not isinstance(z.right, ast.UnaryOp) or not isinstance(z.right.op, ast.USub), "negative power")
    return src


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src = hygiene(Path(__file__).read_bytes())
    small_cases()
    count = 0
    for n in range(2, 12):
        for q in (2*n+1, 2*n*n, (1 << 78)*n**3*(1+(2*n-1).bit_length())**2):
            verify_forms(n, q)
            count += 1
    print("Exact Laurent pencil vs old cofactors: {} configurations".format(count))
    print("Source mutants killed: {}/14".format(mutations(src)))
    concrete()
    print("ALL_PASS")


if __name__ == "__main__":
    main()
