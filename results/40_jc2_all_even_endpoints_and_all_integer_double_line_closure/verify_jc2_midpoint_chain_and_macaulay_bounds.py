import ast
import hashlib
import json
import sys
from fractions import Fraction as F
from math import comb
from pathlib import Path


# === BEGIN PRODUCTION CORE ===
def two(x):
    if not x:
        return None
    a = abs(x.numerator)
    b = x.denominator
    return (a & -a).bit_length() - (b & -b).bit_length()


def pairval(a, b):
    va, vb = two(a), two(b)
    terms = ([] if va is None else [F(va)]) + ([] if vb is None else [F(2 * vb + 1, 2)])
    return min(terms) if terms else None


def equation(n, p, y):
    d = len(p) - 1
    row = (p[n] - 3 * y[n]) if n <= d else 0
    row -= 3 * int(n == 1)
    for i in range(max(0, n - d), min(n, d) + 1):
        j = n - i
        row += (1 - n) * p[i] * p[j] - 6 * p[i] * y[j] + 3 * y[i] * y[j]
    return row


def coeff(i, j):
    if i == j:
        return F(6 * (i + 1), 2 * i - 1)
    return F(6 * (4 * i * j + i + j - 2), (2 * i - 1) * (2 * j - 1))


def endpoint(d, j):
    den = (2 * d - 1) * (2 * j - 1)
    return F(6 * (-3 * (d - j) + 2 * (j + 1) * (2 * d - 1)), den), F(6 * (d - j), den)


def error_coeff(i, j):
    return F(6 * (j - i), 2 * i - 1)


def chain(q):
    d, j, value, rows = 2 * q, q, F(0), []
    while j % 4 == 0:
        k = (d + j) // 2
        lead = pairval(*endpoint(d, j)) + value
        nxt = (lead - two(coeff(k, k))) * F(1, 2)
        rows.append((j, k, lead, nxt))
        j, value = k, nxt
    final = pairval(*endpoint(d, j)) + value
    return rows, (j, (d + j) // 2, final)


def cert_bound(q, d):
    n = 2 * d - q + 2
    cutoff = n * (2 * d - 1) + 1
    rows = comb(n + cutoff - 1, cutoff)
    height_bits = rows * (100 * d * d * rows).bit_length()
    return n, cutoff, rows, height_bits


def special(q, b, p):
    c = 3 * (1 - b)
    x, y = [(-3 * pow(2 * q - 1, p - 2, p)) % p], [1]
    for h in range(1, q):
        lo = ((2 * (q + h - 1) * c + 6 * b) * x[-1] + 6 * (c - b) * y[-1]) % p
        cross = sum((1 - 2 * q - h) * x[j] * x[h - j] - 6 * x[j] * y[h - j] + 3 * y[j] * y[h - j] for j in range(1, h))
        hi = -(2 * q - 1) * cross * pow(6, p - 2, p) % p
        aa, bb = 2 * q + 2 * h - 1, 2 * q + 2
        det = (aa * bb - 3 * h) % p
        if not det:
            return None
        inv = pow(det, p - 2, p)
        x.append((bb * lo - 3 * hi) * inv % p)
        y.append((aa * hi - h * lo) * inv % p)
    return x, y


def obstruction(q, x, y, p):
    m = len(x) - 1
    for k in range(2 * m, m, -1):
        total = sum((1 - 2 * q - k) * x[i] * x[k - i] - 6 * x[i] * y[k - i] + 3 * y[i] * y[k - i] for i in range(k - m, m + 1))
        if total % p:
            return k, total % p
    return None


def multwall(q, b, c, root, signed_s, zq, p):
    # Three Hasse jets of z Q0 t^q + 3 signed_s (1 + 2(b-c)t).
    slope = 6 * (b - c) * signed_s
    return ((zq * pow(root, q, p) + 3 * signed_s + slope * root) % p,
            (q * zq * pow(root, q - 1, p) + slope) % p,
            (q * (q - 1) // 2 * zq * pow(root, q - 2, p)) % p)


def row_floor(q, n, values, omit):
    d, e = 2 * q, two(q)
    s0 = F(2 * e - 1, 4)
    terms = []
    for i in range(n-d, n//2+1):
        j = n-i
        yi, yj = values.get(i), values.get(j)
        ei = min(F(1, 2) + i*s0, 1 + s0 + int(i % 2 == 0)) if i >= q else F(1, 2) + i*s0
        ej = min(F(1, 2) + j*s0, 1 + s0 + int(j % 2 == 0)) if j >= q else F(1, 2) + j*s0
        if yi is not None and yj is not None and (i, j) not in omit:
            w = pairval(*endpoint(d, i)) if j == d else two(coeff(i, j))
            terms.append((w + yi[0] + yj[0], yi[1] or yj[1]))
        if j == d:
            r = F(2 * ((1-n)*(-3) - 3*(2*d-1)), 2*d-1)
            u = F(2 * (1-n), 2*d-1)
            terms.append((pairval(r, u) + ei, True))
        elif i == j:
            terms.append((two(1-n) + 2*ei, True))
        else:
            terms.append((two(2*(1-n)) + ei + ej, True))
            if yi is not None:
                terms.append((two(error_coeff(i, j)) + yi[0] + ej, True))
            if yj is not None:
                terms.append((two(error_coeff(j, i)) + yj[0] + ei, True))
    return min(terms)


def projective_row(q, n, u, v, b, z):
    pp = [-1] + [a**i for i, a in enumerate(u, 1)]
    tt = [0, b*z] + [0]*(q-2) + [a**i for i, a in enumerate(v, q)]
    return equation(n, pp, tt) + 3*(1-z)*int(n == 1)


def norm_resid(q, X, dX, S, lam, theta_t, c, b, amp, delta):
    m, w = q-1, lam*X + S
    derivative = dX - m*X
    crt = 2*X*derivative - 6*lam*X*S - 3*(S*S-delta)
    low = 2*(1-c*theta_t)*dX + (2*(q+1)-2*(q+3)*c*theta_t)*X
    low += 3*(1+2*(b-c)*theta_t)*w + 3*delta*amp*theta_t**q
    return crt, low


# === END PRODUCTION CORE ===
class CheckError(RuntimeError):
    pass


def require(ok):
    if not ok:
        raise CheckError("semantic check failed")


def test_math(g):
    two0, pv, eq, cf, ep, ec = [g[s] for s in ('two', 'pairval', 'equation', 'coeff', 'endpoint', 'error_coeff')]
    require(two0(0) is None and two0(F(-12, 5)) == 2 and two0(F(21, 32)) == -5)
    require(pv(0, 0) is None and pv(2, 1) == F(1, 2) and pv(F(1, 8), F(1, 4)) == -3)
    require(eq(1, [-1, 3], [0, 0]) == 0 and eq(2, [-1, 3], [0, 0]) == -9 and eq(1, [-1, 0], [0, 1]) == 0)
    for d in (8, 12, 20):
        for i in range(d // 2, d):
            j = min(i + 1, d - 1)
            for k in {i, j}:
                P, Y = [0] * (d + 1), [0] * (d + 1)
                for l in {i, k}:
                    P[l], Y[l] = F(-3, 2 * l - 1), 1
                base = eq(i + k, P, Y)
                require(base == cf(i, k))
                P[k] += 1
                diff = eq(i + k, P, Y) - base
                require(diff == (1 - 2 * i if i == k else ec(i, k)))
                require(ec(i, i) == 0)
            P, Y = [0] * (d + 1), [0] * (d + 1)
            Y[i], Y[d] = 1, 1
            P[i] = F(-3, 2 * i - 1)
            c0, c1 = ep(d, i)
            for root in (0, 7, -8):
                P[d] = F(-3 + root, 2 * d - 1)
                require(eq(d + i, P, Y) == c0 + root * c1)


def test_cascade(g):
    for q in (6, 10, 12, 14, 20, 24, 48, 80, 96, 384, 1536):
        rows, final = g['chain'](q)
        e = (q & -q).bit_length() - 1
        require(len(rows) == e - 1)
        for k, (j, mid, lead, value) in enumerate(rows):
            require(j == 2*q - (q >> k) and mid == 2*q - (q >> (k+1)))
            require(lead == 3 - F(1, 1 << k) and value == 1 - F(1, 2 << k))
        j, mid, val = final
        require(j % 4 == 2 and mid % 2 and mid == 2*q - (q >> e))
        require(val == F(7, 2) - F(1, 1 << (e-1)))
        require(val < (F(5, 2) if not rows else F(7, 2)) or (not rows and val == F(5, 2)))
    for q, d in ((3, 5), (4, 7), (6, 12), (10, 20)):
        n, cutoff, rows, hb = g['cert_bound'](q, d)
        require(n == 1 + d + len(range(q, d+1)) and cutoff - 1 == n*(2*d-1))
        require(rows == comb(n+cutoff-1, n-1) and hb >= rows * (d*d*100*rows).bit_length())


def test_special(g):
    p, b = 13, 2
    for q in (3, 16, 29, 42):
        x, y = g['special'](q, b, p)
        m, c = q - 1, 3 * (1 - b)
        # Evaluate the original, not the triangular recurrence, at two amplitudes.
        E = []
        for z in (1, 2):
            P, Y = [-1, c] + [0]*(q-2) + [z*l for l in x], [0, b] + [0]*(q-2) + [z*l for l in y]
            E.append([g['equation'](k, P, Y) % p for k in range(4*q-1)])
        require(all(E[z][k] == 0 for z in range(2) for k in range(2*q)))
        require(all(E[z][k] == 0 for z in range(2) for k in range(2*q+1, 3*q)))
        r = next(((k-2*q, E[0][k]) for k in range(4*q-2, 3*q-1, -1) if E[0][k]), None)
        require(r == g['obstruction'](q, x, y, p))
    require(g['special'](4, b, p) is None or g['special'](5, b, p) is None)
    for q in (3, 5, 9, 27):
        for a, s, zq in ((2, 4, 7), (5, 1, 3), (9, 11, 6)):
            c = 3 * (1 - b)
            poly = [0] * (q+1)
            poly[0], poly[1], poly[q] = 3*s, 6*(b-c)*s, zq
            jets = tuple(sum(comb(i, j)*v*pow(a, i-j, p) for i, v in enumerate(poly) if i >= j) % p for j in range(3))
            require(jets == g['multwall'](q, b, c, a, s, zq, p))


def test_rows(g):
    for q in (6, 10, 12, 18, 20, 24, 28, 36, 40, 48):
        d, e = 2*q, (q & -q).bit_length()-1
        s0 = F(2*e-1, 4)
        values = {i: ((s0+F(1,2),True) if i%2 else (0,True)) for i in range(q, d+1)}
        values[q] = values[d] = (0,False)
        if e >= 2:
            for i in range(q+2, d, 2):
                require(g['row_floor'](q, 2*i, values, {(i,i)}) >= (2,False))
            for i in range(q+2, d, 2):
                values[i] = (F(1,2),False)
        rows, last = g['chain'](q)
        for j, k, v, nxt in rows:
            require(g['row_floor'](q, d+j, values, {(j,d),(k,k)}) > (v,False))
            values[k] = nxt,False
        j, k, v = last
        require(g['row_floor'](q, d+j, values, {(j,d)}) > (v,False))
    require(g['row_floor'](6, 18, {6:(0,False),12:(0,False)}, {(6,12)}) == (F(5,2),True))
    require(g['row_floor'](12, 36, {12:(0,False),24:(0,False)}, {(12,24)}) == (F(17,4),True))
    for q,d in ((3,5),(3,6),(6,11),(6,12)):
        u, v = list(range(1,d+1)), list(range(-1, d-q))
        for n in range(1, 2*d+1):
            for z,b in ((0,2),(1,3),(4,5)):
                a = g['projective_row'](q,n,u,v,b,z)
                pp = [-1] + [k**k for k in u]
                tt = [0,b*z]+[0]*(q-2)+[k**i for i,k in enumerate(v,q)]
                require(a == g['equation'](n,pp,tt) + (3-3*z)*int(n==1))
                require(3**n*a == g['projective_row'](q,n,[3*k for k in u],[3*k for k in v],b,3*z))
    for q,s in ((3,2),(27,6),(75,10)):
        for t in (1,2,-3):
            for lam in (s,-s):
                X,dX,S = t**3+2, 3*t**3, t*t-1
                c,b,amp,delta = 7,5,9,F(2*(q+1),2*q-1)
                w = lam*X+S
                crt,lo = g['norm_resid'](q,X,dX,S,lam,t,c,b,amp,delta)
                original = 3*(w*w-delta)-2*X*((q+1)*X+dX)
                require(crt == -original)
                y = w+X
                lin = (2*q-1)*X+2*dX+3*y-t*((2*q*c+6*b)*X+2*c*dX+6*(c-b)*y)
                require(lo == lin + 3*delta*amp*t**q)
    # Over F_17 the candidate q=3 has delta=5 nonsquare. Norm t^2-5 splits over F_17(s).
    # The CRT representative S=t gives S^2-delta=x, but the differential test fails.
    for t in range(17):
        X, dX, S = t*t-5, 2*t*t, t
        crt, lo = g['norm_resid'](3,X,dX,S,2,t,7,5,9,5)
        require((crt - (2*X*(2*t*t-2*X)-12*X*t-3*X)) % 17 == 0)
        if t == 1:
            require(crt % 17 != 0)
    # Sanity on the conic discriminant after b^2=3/4: both splitting signs.
    for p in (13, 23, 37):
        for b in range(p):
            if (4*b*b-3) % p == 0:
                c = 3*(1-b)
                for t in range(p):
                    require((9*(1+2*(b-c)*t)**2+48*c*t*(1-c*t)-9*(1+4*t)) % p == 0)


MUT = [
    ('math', ')rotaremun.x(sba', '2*)rotaremun.x(sba'),
    ('math', ')(htgnel_tib.)b- & b(', '1+)(htgnel_tib.)b- & b('),
    ('math', ')2 ,1 + bv * 2(F', ')2 ,3 + bv * 2(F'),
    ('math', 'enoN esle smret fi )smret(nim', 'enoN esle smret fi )smret(xam'),
    ('math', ')1 == n(tni * 3 =- wor', ')1 == n(tni * 2 =- wor'),
    ('math', ']j[y * ]i[y * 3 + ]j[y * ]i[p * 6 -', ']j[y * ]i[y * 3 + ]j[y * ]i[p * 5 -'),
    ('math', '1 - i * 2 ,)1 + i( * 6', '1 - i * 2 ,)2 + i( * 6'),
    ('math', '2 - j + i + j * i * 4', '2 + j + i + j * i * 4'),
    ('math', ')1 + j( * 2 + )j - d( * 3-', ')1 + j( * 2 + )j + d( * 3-'),
    ('math', ')ned ,)j - d( * 6(F', ')ned ,)j + d( * 6(F'),
    ('math', '1 - i * 2 ,)i - j( * 6', '1 - i * 2 ,)i + j( * 6'),
    ('math', ',)i - j( * 6(F', ',)i - j( * 21(F'),
    ('cascade', '0 == 4 % j elihw', '0 == 8 % j elihw'),
    ('cascade', ')))k ,k(ffeoc(owt - dael( = txn', ')))k ,k(ffeoc(owt + dael( = txn'),
    ('cascade', '1 + )1 - d * 2( * n = ffotuc', '1 + )2 - d * 2( * n = ffotuc'),
    ('cascade', 'swor * d * d * 001', 'swor * d * 9'),
    ('special', ']1-[y * )b - c( * 6', ']1-[y * )b - c( * 5'),
    ('special', 'ih * 3 - ol * bb', 'ih * 3 + ol * bb'),
    ('special', ')1- ,m ,m * 2(egnar', ')1- ,m ,1-m * 2(egnar'),
    ('special', 'p % latot ,k nruter', 'p % )1+latot( ,k nruter'),
    ('special', ')c - b( * 6 = epols', ')c - b( * 5 = epols'),
    ('special', 'qz * 2 // )1 - q( * q', 'qz * 2 // )1 + q( * q'),
    ('rows', '))eurT ,ie*2 + )n-1(owt((dneppa.smret', '))eslaF ,ie*2 + )n-1(owt((dneppa.smret'),
    ('rows', '))eurT ,ie + )u ,r(lavriap((dneppa.smret', '))eurT ,ie - )u ,r(lavriap((dneppa.smret'),
    ('rows', ')2-q(*]0[ + ]z*b ,0[', ')2-q(*]0[ + ]z+b ,0['),
    ('rows', ')1 == n(tni*)z-1(*3', ')1 == n(tni*)z-1(*2'),
    ('rows', 'S*X*mal*6 - evitavired*X*2', 'S*X*mal*5 - evitavired*X*2'),
    ('rows', 'w*)t_ateht*)c-b(*2+1(*3', 'w*)t_ateht*)c+b(*2+1(*3'),
]


def audit(src):
    data = src.encode("utf-8")
    require(b"\r" not in data and not data.startswith(b"\xef\xbb\xbf") and data.endswith(b"\n") and max(map(len, data.splitlines())) <= 240)
    tree = ast.parse(src, feature_version=(3, 9))
    for node in ast.walk(tree):
        require(not isinstance(node, (ast.Assert, ast.Div)) and type(node).__name__ != "Match")
        require(not isinstance(node, ast.Constant) or type(node.value) is not float)
        require(not isinstance(node, ast.Attribute) or node.attr != "bit_count")
        require(not isinstance(node, ast.BinOp) or not isinstance(node.op, ast.Pow) or not isinstance(node.right, ast.UnaryOp))
    core = src.split("# === BEGIN PRODUCTION " + "CORE ===\n")[1].split("# === END PRODUCTION " + "CORE ===\n")[0]
    funcs = {node.name: (node.lineno,node.end_lineno) for node in ast.walk(ast.parse(core)) if isinstance(node, ast.FunctionDef)}
    extras = {node.name for node in ast.walk(tree) if isinstance(node, ast.FunctionDef)} - set(funcs)
    require(extras == {"test_math","test_cascade","test_special","test_rows","audit","main","require"})
    tests = {"math":test_math,"cascade":test_cascade,"special":test_special,"rows":test_rows}
    hits = dict.fromkeys(funcs, 0)
    for f in tests.values():
        f(globals())
    require(len(set(MUT)) == len(MUT))
    for section, rev, target in MUT:
        old, new = rev[::-1], target[::-1]
        require(old != new and core.count(old) == 1 and src.count(old) == 1)
        line = core[:core.index(old)].count("\n") + 1
        owner = [k for k,(a,b) in funcs.items() if a <= line <= b]
        require(len(owner) == 1)
        env = globals().copy()
        exec(compile(core.replace(old, new), "<mutation>", "exec"), env)
        try:
            tests[section](env)
        except CheckError:
            hits[owner[0]] += 1
        else:
            raise CheckError("surviving mutant: "+old)
    require(min(hits.values()) >= 2)
    return len(funcs), len(MUT)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    stats = audit(Path(__file__).read_bytes().decode("utf-8"))
    serial = []
    for q in range(6, 8193, 2):
        if q & (q-1):
            rows, last = chain(q)
            serial.append((q, str(last[2]), len(rows)))
    content = json.dumps(serial, separators=(",", ":")).encode("ascii")
    print(json.dumps({"chain_regressions":len(serial),"chain_sha256":hashlib.sha256(content).hexdigest(),
                      "functions_mutants":stats,"status":"verified"},separators=(",", ":"),sort_keys=True))


if __name__ == "__main__":
    main()
