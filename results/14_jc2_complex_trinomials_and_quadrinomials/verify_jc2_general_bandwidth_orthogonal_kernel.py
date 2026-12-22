"""Exact certificate for the first forcing window of fixed width. Python 3.9+."""
import ast
import math
import sys
from fractions import Fraction as F
from pathlib import Path


def need(ok, why):
    if not ok:
        raise ValueError(why)


def moments(m):
    h = [F(0), F(3)]
    for k in range(2, m + 1):
        h.append(F(k - 1, 2*k - 1)*sum(h[j]*h[k-j] for j in range(1, k)))
    return h


def series(h):
    g = [F(1)]
    for i in range(1, len(h)):
        g.append(2*sum(h[j]*g[i-j] for j in range(1, i+1)))
    return g


def rows(n):
    h = moments(2*n)
    g = series(h)
    linear, const, scale = [], [], []
    for k in range(n, 2*n+1):
        a, b = [], []
        for j in range(2*n+1):
            if j > k:
                a.append(F(0))
                b.append(F(0))
            else:
                a.append(g[k-j] + int(k == j))
                b.append((2*j-1)*g[k-j] - 2*sum(g[k-i]*(i-1)*h[i-j] for i in range(j, k+1)))
        d = math.lcm(*(v.denominator for v in a+b))
        linear.append([int(v*d) for v in a])
        const.append([int(v*d) for v in b])
        scale.append(d)
    return linear, const, scale


def det(table):
    a = [list(r) for r in table]
    prev, s = 1, 1
    for k in range(len(a)-1):
        p = next((i for i in range(k, len(a)) if a[i][k]), None)
        if p is None:
            return 0
        if k != p:
            a[p], a[k] = a[k], a[p]
            s = -s
        v = a[k][k]
        for i in range(k+1, len(a)):
            for j in range(k+1, len(a)):
                a[i][j] = (v*a[i][j]-a[i][k]*a[k][j])//prev
        prev = v
    return s*a[-1][-1]


def kernel(a):
    n = len(a)-1
    c = [r[:n] for r in a]
    lam = [(-1)**i*det(c[:i]+c[i+1:]) for i in range(n+1)]
    s = (-1)**(n*(n+1)//2)
    need(all(sum(v*r[j] for v, r in zip(lam, c)) == 0 for j in range(n)), 'cofactor kernel')
    return [s*sum(v*r[n+j] for v, r in zip(lam, a)) for j in range(n+1)]


def at(a, b, q):
    return [[q*u+v for u, v in zip(s, t)] for s, t in zip(a, b)]


def diffs(tab):
    out = []
    while tab:
        out.append(tab[0])
        tab = [[y-x for x, y in zip(r, s)] for r, s in zip(tab, tab[1:])]
    return out


def newton(a, b, q):
    return diffs([kernel(at(a, b, q+i)) for i in range(len(a)+1)])


def translate(p, x):
    n = len(p)-1
    return [sum(p[k]*math.comb(k, j)*x**(k-j) for k in range(j, n+1)) for j in range(n+1)]


def bern(p, lo, hi):
    e = translate(p, lo)
    n = len(p)-1
    return [sum(e[j]*(hi-lo)**j*F(math.comb(i, j), math.comb(n, j)) for j in range(i+1)) for i in range(n+1)]


def boxes(tab, A, B, splits):
    bounds = []
    for v in tab:
        d = math.gcd(*v)
        p = [z//d for z in v]
        need(min(translate(p, A)) > 0, 'positive high band')
        H = translate(p, B)[0]
        bound = max(abs(z) for i in range(splits) for z in bern(p, A*i/splits, A*(i+1)/splits))
        bounds.append(math.ceil(bound/H))
    return bounds


def enclosed(m):
    D = 1 << 180
    lo, hi = [0, 3*D//5], [0, (3*D+4)//5]
    for n in range(2, m+1):
        den = (2*n-1)*D
        a = (n-1)*sum(lo[j]*lo[n-j] for j in range(1, n))
        b = (n-1)*sum(hi[j]*hi[n-j] for j in range(1, n))
        lo.append(a//den)
        hi.append((b+den-1)//den)
    return lo, hi


def mass(lo, hi, k=1024):
    need(50000*lo[k+1] > 51166*hi[k], 'moment mean')
    need((F(51166, 10000)-F(5115, 1000))/(F(27, 5)-F(5115, 1000)) > F(1, 180), 'mass comparison')


def gain(B, A, e, C):
    need(e >= 0 and B**e > 180*C*A**e, 'mass gain')


def window(n, q):
    need(2*n < q, 'window touches a quadratic term')


def modmom(m, p):
    need(p > 2*m and all(p % k for k in range(2, math.isqrt(p)+1)), 'good prime')
    h = [0, 3]
    for k in range(2, m+1):
        mid = k//2
        s = 2*sum(h[i]*h[k-i] for i in range(1, mid+1))
        if k % 2 == 0:
            s -= h[mid]*h[mid]
        h.append(s*(k-1)*pow(2*k-1, -1, p) % p)
    return h


def moddet(a, p):
    a = [r[:] for r in a]
    d = 1
    for j in range(len(a)):
        k = next((k for k in range(j, len(a)) if a[k][j] % p), None)
        if k is None:
            return 0
        if j != k:
            a[j], a[k] = a[k], a[j]
            d = -d
        piv = a[j][j] % p
        d = d*piv % p
        inv = pow(piv, -1, p)
        for k in range(j+1, len(a)):
            z = a[k][j]*inv % p
            for l in range(j+1, len(a)):
                a[k][l] = (a[k][l]-z*a[j][l]) % p
    return d


def rawmod(n, p, h):
    g = [1]
    for i in range(1, 2*n+1):
        g.append(2*sum(h[j]*g[i-j] for j in range(1, i+1)) % p)
    coef = []
    for k in range(n, 2*n+1):
        row = []
        for j in range(k+1):
            a = 2*g[k-j]-2*sum(h[i-j]*g[k-i] for i in range(j, k+1))
            b = (2*j-1)*g[k-j]-2*sum((i-1)*h[i-j]*g[k-i] for i in range(j, k+1))
            row.append((a % p, b % p))
        coef.append(row)
    return coef


def direct_j(n, q, p, h, coeff):
    d = []
    for row in coeff:
        r = [(u*q+v) % p for u, v in row]
        col = sum(v*h[q+j] for j, v in enumerate(r) if j >= n)
        d.append(r[:n]+[col % p])
    return (-1)**(n+n*(n+1)//2)*moddet(d, p) % p


def prefix(tab, n, Q, p, h, coeff=None, scale=1):
    t = [[v % p for v in row] for row in tab]
    first, tiny = 2*n+1, p
    count = 0
    for q in range(Q):
        if q >= first:
            jval = sum(x*h[q+n+i] for i, x in enumerate(t[0])) % p
            need(jval, 'prefix zero residue at '+str(q))
            if coeff is not None:
                need(jval == scale*direct_j(n, q, p, h, coeff) % p, 'independent augmented determinant')
            tiny = min(tiny, jval)
            count += 1
        for j in range(len(t)-1):
            t[j] = [(a+b) % p for a, b in zip(t[j], t[j+1])]
    return count, tiny


def reference(h, weight):
    v = [F(0)]
    for i in range(1, len(h)):
        v.append(2*h[i]+weight*sum(v[j]*h[i-j] for j in range(1, i)))
    return v


def orthogonal(p, seq, n):
    need(p[-1] > 0 and all(sum(v*seq[1+i+j] for i, v in enumerate(p)) == 0 for j in range(n)), 'orthogonality')


def universal_bound(n, differences):
    power = [[F(0)]*(n+1) for _ in differences]
    coeff = [F(1)]
    for i, row in enumerate(differences):
        for m, z in enumerate(coeff):
            for j, val in enumerate(row):
                power[m][j] += z*val
        nxt = [F(0)]*(len(coeff)+1)
        for k, z in enumerate(coeff):
            nxt[k] -= z*i/(i+1)
            nxt[k+1] += z/(i+1)
        coeff = nxt
    U = sum(abs(z)*6**j for row in power for j, z in enumerate(row))
    K = power[-1][-1]
    need(K > 0, 'nondegenerate degree')
    delta = F(1, 4096*(2+512*(2*n+1)**2))
    H = K*(delta/2)**n/2
    mass_min = (delta/4)**2/30
    return 1+max(2*n, math.floor(U/H), math.floor(72*U/(delta*H*mass_min)))


def structural(n, a, b, scale):
    h = moments(2*n)
    g = series(h)
    sx = reference(h, 2)
    tx = reference(h, 1)
    need(g[1:] == sx[1:], 'resolvent moments')
    lead = kernel(a)
    orthogonal(lead, tx, n)
    sigma_h = [[sx[1+i+j] for j in range(n)] for i in range(n)]
    D = math.prod(scale)
    def fixed_det(table):
        c = math.lcm(*(v.denominator for row in table for v in row))
        return F(det([[int(c*v) for v in row] for row in table]), c**len(table))
    need(lead[-1] == 2*D*fixed_det(sigma_h), 'positive determinant normalization')
    Q = 2*n+3
    for q in (0, Q, Q+1):
        table = at(a, b, q)
        for i, row in enumerate(table):
            k = n+i
            for j in range(k+1):
                v = (2*(q+j)-1)*g[k-j]-2*sum((q+l-1)*h[l-j]*g[k-l] for l in range(j, k+1))
                need(row[j] == scale[i]*v, 'operator order')
    v = newton(a, b, 0)
    need(v[-1] == [w*math.factorial(n+1) for w in lead], 'highest q layer')
    sub = [0]*(n+1)
    for j in range(n+1):
        c = list(a)
        c[j] = b[j]
        sub = [x+y for x, y in zip(sub, kernel(c))]
    fac = math.factorial(n)
    off = math.comb(n+1, 2)*fac
    need(v[-2] == [fac*x+off*y for x, y in zip(sub, lead)], 'next q layer')
    return v


def actual_response(n, q, a, b, scale):
    window(n, q)
    h = moments(2*n)
    for col in range(n):
        U = []
        for k in range(2*n+1):
            z = int(k == col)-2*(h[k-col] if k >= col else 0)
            rhs = 2*(q+k-1)*sum(h[k-j]*U[j] for j in range(k))-3*z
            U.append(F(rhs, 2*(q+k)-1))
        for k, row in enumerate(at(a, b, q)):
            need(sum(x*y for x, y in zip(row, U)) == 0, 'forced column')


def reject(func, *args):
    try:
        func(*args)
    except ValueError:
        return
    raise RuntimeError('mutation survived: '+func.__name__)


def hygiene(src):
    need(b'\r' not in src and src.endswith(b'\n') and not src.startswith(bytes((239, 187, 191))), 'UTF-8 and LF')
    need(max(map(len, src.splitlines())) <= 240, 'width')
    tree = ast.parse(src.decode('utf-8'), feature_version=(3, 9))
    for o in ast.walk(tree):
        need(not isinstance(o, ast.Assert) and type(o).__name__ != 'Match', 'syntax')
        need(not (isinstance(o, ast.Attribute) and o.attr == 'bit_count'), 'attribute')
        need(not (isinstance(o, ast.Constant) and isinstance(o.value, (float, complex))), 'non-rational literal')
        need(not (isinstance(o, ast.BinOp) and isinstance(o.op, ast.Pow) and isinstance(o.right, ast.UnaryOp) and isinstance(o.right.op, ast.USub)), 'negative power')


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    hygiene(Path(__file__).read_bytes())
    lo, hi = enclosed(1025)
    mass(lo, hi)
    k = 1024
    print('mean floor(10^6 * 5 * lo[1025]/hi[1024]) =', 5000000*lo[k+1]//hi[k])
    mod = 1000003
    h = modmom(4800+22, mod)
    small = moments(22)
    need(all(h[i] == int(v.numerator)*pow(v.denominator, -1, mod) % mod for i, v in enumerate(small)), 'modular recurrence')
    bound_bits = []
    for n in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11):
        a, b, unit = rows(n)
        v = structural(n, a, b, unit)
        bound_bits.append(universal_bound(n, v).bit_length())
        if n not in (9, 11):
            continue
        Q, A, C = (3072, F(5091, 1000), 85) if n == 9 else (4800, F(5101, 1000), 174)
        window(n, 2*n+1)
        actual_response(n, 2*n+1, a, b, unit)
        u = newton(a, b, Q)
        maxima = boxes(u, A, F(5115, 1000), 2)
        need(max(maxima) == C, 'Bernstein ceilings')
        gain(5115, int(A*1000), Q+n-k, C)
        count, tiny = prefix(v, n, Q, mod, h, rawmod(n, mod, h), math.prod(unit) % mod)
        need(count == Q-2*n-1, 'prefix coverage')
        print('W=%d Q=%d exponent=%d Bernstein=%s' % (n-1, Q, Q+n-k, maxima))
        print('  modular prefix %d..%d: %d nonzero; least residue %d (mod %d)' % (2*n+1, Q-1, count, tiny, mod))
    print('general Q bit lengths W=1..10:', bound_bits)
    n, q = 3, 9
    a, b, unit = rows(n)
    wrong = [r[:] for r in b]
    wrong[0][0] += 1
    reject(actual_response, n, q, a, wrong, unit)
    reject(window, n, 2*n)
    lead = kernel(a)
    lead[0] += 1
    reject(orthogonal, lead, reference(moments(2*n), 1), n)
    reject(orthogonal, kernel(a), reference(moments(2*n), 2), n)
    reject(boxes, newton(a, b, 100), F(0), F(5115, 1000), 2)
    reject(gain, 5115, 5101, 3000, 174)
    badlo = lo[:]
    badlo[-1] = hi[-2]
    reject(mass, badlo, hi)
    reject(prefix, newton(a, b, 0), n, 8, mod, [0]*32)
    bad = rawmod(n, mod, h)
    bad[0][0] = (bad[0][0][0], bad[0][0][1]+1)
    reject(prefix, newton(a, b, 0), n, 8, mod, h, bad, math.prod(unit) % mod)
    reject(modmom, 10, 91)
    reject(hygiene, b'x=2**-1\n')
    reject(hygiene, b'x=0.5\n')
    reject(hygiene, b'assert 1\n')
    print('10 width structural checks; 13 negative controls rejected; PASS')


if __name__ == '__main__':
    main()
