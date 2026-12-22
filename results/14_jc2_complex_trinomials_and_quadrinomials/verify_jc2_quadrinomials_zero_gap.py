"""Exact arithmetic replay for the fixed-width GGV slice. No optional modules."""
import ast
import hashlib
import math
import sys
from fractions import Fraction as Q
from functools import reduce
from pathlib import Path


class Refused(ValueError):
    pass


def need(ok, message):
    if not ok:
        raise Refused(message)


def hsmall(kmax):
    h = [Q(0), Q(3)]
    for k in range(2, kmax + 1):
        h.append(Q(k - 1, 2 * k - 1) * sum(h[j] * h[k - j] for j in range(1, k)))
    return h


def mom_bounds(nmax, bits=180):
    d = 1 << bits
    lo = [0, 3 * d // 5]
    hi = [0, (3 * d + 4) // 5]
    for n in range(2, nmax + 1):
        den = (2 * n - 1) * d
        u = sum(lo[j] * lo[n-j] for j in range(1, n))
        v = sum(hi[j] * hi[n-j] for j in range(1, n))
        lo.append((n-1) * u // den)
        hi.append(((n-1) * v + den - 1) // den)
    return lo, hi


def det(mat):
    n = len(mat)
    a = [row[:] for row in mat]
    sign, den = 1, 1
    for j in range(n-1):
        pos = next((i for i in range(j, n) if a[i][j]), None)
        if pos is None:
            return 0
        if pos != j:
            a[j], a[pos] = a[pos], a[j]
            sign = -sign
        p = a[j][j]
        for i in range(j+1, n):
            for k in range(j+1, n):
                a[i][k], rem = divmod(a[i][k] * p - a[i][j] * a[j][k], den)
                need(rem == 0, 'Bareiss inexact')
        den = p
    return sign * a[-1][-1]


def gram():
    h = hsmall(14)
    g = [Q(1)]
    for k in range(1, 15):
        g.append(2 * sum(h[j] * g[k-j] for j in range(1, k+1)))
    table = []
    scales = []
    for k in range(7, 15):
        row = []
        for j in range(15):
            if j > k:
                row.append((0, 0))
                continue
            c = (2*j-1)*g[k-j] - sum(2*(i-1)*g[k-i]*h[i-j] for i in range(j, k+1))
            e = 2*g[k-j] - sum(2*g[k-i]*h[i-j] for i in range(j, k+1))
            row.append((c, e))
        den = reduce(lambda x, y: x * y // math.gcd(x, y), [m.denominator for t in row for m in t], 1)
        scales.append(den)
        table.append([(int(c*den), int(e*den)) for c, e in row])
    return table, scales


def evaluated(table, q):
    return [[c+e*q for c, e in row] for row in table]


def response_test(table, q, t):
    h = hsmall(14)
    v = []
    for k in range(15):
        n = q+k
        b = 2*(n-1)*sum(h[k-j]*v[j] for j in range(k))
        b += 6*sum(h[k-j]*t[j] for j in range(min(k, 6)+1))
        b -= 3*t[k] if k < 7 else 0
        v.append(Q(b, 2*n-1))
    for row in evaluated(table, q):
        need(sum(a*b for a, b in zip(row, v)) == 0, 'unfiltered response does not cancel')


def direct_ode(q, t, u):
    short_window(q)
    hi = q+14
    h = hsmall(hi)
    f = h[:]
    f[0] = -1
    actual = f[:]
    for k, c in enumerate(u):
        actual[q+k] += c
    tv = [0]*q + list(t)
    def coeff(a, b, n):
        return sum(a[i]*b[n-i] for i in range(max(0, n+1-len(b)), min(len(a), n+1)))
    for k in range(15):
        n = q+k
        obs = (1-n)*coeff(actual, actual, n)+actual[n]-6*coeff(tv, actual, n)+3*coeff(tv, tv, n)-3*(t[k] if k < 7 else 0)
        ref = (2*n-1)*u[k]+2*(1-n)*sum(h[k-j]*u[j] for j in range(k))
        ref += 3*(t[k] if k < 7 else 0)-6*sum(h[k-j]*t[j] for j in range(min(k, 6)+1))
        need(obs == ref, 'direct ODE first variation')


def poly_at(table, q):
    b = evaluated(table, q)
    cof = []
    for i in range(8):
        d = det([r[:7] for j, r in enumerate(b) if i != j])
        cof.append(d if i % 2 == 0 else -d)
    for j in range(7):
        need(sum(c*b[i][j] for i, c in enumerate(cof)) == 0, 'cofactor kernel')
    return [sum(c*b[i][j] for i, c in enumerate(cof)) for j in range(7, 15)]


def newton(table, origin):
    vals = [poly_at(table, q) for q in range(origin, origin+9)]
    out = []
    while vals:
        out.append(vals[0])
        vals = [[b-a for a, b in zip(v, w)] for v, w in zip(vals, vals[1:])]
    return out


def at_newton(arr, t):
    return [sum(math.comb(t, k)*v for k, v in enumerate(col) if k <= t) for col in zip(*arr)]


def primitive(p):
    d = reduce(math.gcd, p)
    need(d > 0, 'zero Newton coefficient')
    return [a//d for a in p]


def shift(p, x):
    return [sum(c*math.comb(j, k)*x**(j-k) for j, c in enumerate(p) if j >= k) for k in range(len(p))]


def bernstein(p, a, b):
    v = shift(p, a)
    n = len(v) - 1
    return [sum(Q(math.comb(i, j), math.comb(n, j))*v[j]*(b-a)**j for j in range(i+1)) for i in range(n+1)]


def regions(arr, a, b, cap):
    records = []
    for raw in arr:
        p = primitive(raw)
        need(all(z > 0 for z in shift(p, a)), 'endpoint cone')
        high = shift(p, b)[0]
        mid = a*Q(1, 2)
        norm = max(abs(t) for u, v in [(0, mid), (mid, a)] for t in bernstein(p, u, v))
        need(high > 0 and norm < cap*high, 'low-box cap')
        records.append((norm.numerator*high.denominator + norm.denominator*high.numerator - 1)//(norm.denominator*high.numerator))
    return records


def mass(lo, hi, r, b, mass_floor):
    k = 512
    need(5*lo[k+1] > r*hi[k], 'certified moment ratio')
    need(r-b >= mass_floor*(Q(27, 5)-b) and mass_floor > 0, 'mass transfer')


def dominance(q, a0, b0, cap, mass_floor):
    e = q + 7 - 512
    need(e >= 0 and 0 < a0 < b0, 'tilt exponent or cut')
    need(mass_floor.numerator*b0**e > cap*mass_floor.denominator*a0**e, 'dominance')


def scalar_box(p, q, lo, hi):
    w = [c*5**j for j, c in enumerate(p)]
    u = sum(c*(lo if c >= 0 else hi)[q+7+j] for j, c in enumerate(w))
    v = sum(c*(hi if c >= 0 else lo)[q+7+j] for j, c in enumerate(w))
    need(u <= v and (u > 0 or v < 0), 'moment box contains zero')
    return 1 if u > 0 else -1


def short_window(q):
    need(q > 14, 'quadratic forcing reaches row 14')


def finite(table, lo, hi):
    arr = newton(table, 0)
    signs = []
    for q in range(15, 2048, 2):
        short_window(q)
        p = at_newton(arr, q)
        if q in (15, 95, 2047):
            need(p == poly_at(table, q), 'off-grid Newton interpolation')
        signs.append(scalar_box(p, q, lo, hi))
    return signs


def isprime(n):
    return n >= 2 and all(n % k for k in range(2, math.isqrt(n)+1))


def conv(a, b, j, p):
    return sum(a[i]*b[j-i] for i in range(max(0, j-len(b)+1), min(j+1, len(a)))) % p


def inv(n, p):
    need(n % p != 0, 'nonunit denominator')
    return pow(n, p-2, p)


def small_inputs(m, w, p, a, b, h, linear=1):
    d = 2*m+1
    lim = 11 if m >= 7 else d-1
    f = [1, linear, a, b]
    s = [conv(f, f, j, p) for j in range(7)]
    v = [0]
    z = w*w % p
    for j in range(1, lim+1):
        den = (6 + 6*w - 2*j*z) % p
        v.append(((j*z*conv(s, s, j, p) + (-3+(3+j)*z)*conv(v, v, j, p))*inv(den, p) - conv(s, v, j, p)) % p)
    if m >= 7:
        return [(h[2*m-j]**2*v[j]*v[j+2]-h[2*m-j-1]*h[2*m-j+1]*v[j+1]**2) % p for j in (7, 8, 9)]
    alp = w*inv(1+w, p) % p
    ss = [0]+[s[d-k] if d-k <= 6 else 0 for k in range(1, d+1)]
    pp = [0]+[alp*(ss[k]+v[d-k]) % p for k in range(1, d+1)]
    u = [(1-k)*conv(pp, pp, k, p)-6*conv(ss, pp, k, p)+3*conv(ss, ss, k, p) for k in range(d+1)]
    y = [(2*k-1)*pp[k]+3*ss[k] for k in range(d+1)]
    return [(u[d]*y[d-i]-u[d-i]*y[d]) % p for i in (1, 2, 3)]


def trim(v):
    while v and v[-1] == 0:
        v.pop()
    return v


def interpolate(vals, p):
    tab = list(vals)
    factors = [1]
    out = [0]*len(vals)
    j = 0
    while tab:
        for k, g in enumerate(factors):
            out[k] = (out[k]+g*tab[0]) % p
        factors = [((factors[k-1] if k else 0) - j*(factors[k] if k < len(factors) else 0))*inv(j+1, p) % p for k in range(len(factors)+1)]
        tab = [(v-u) % p for u, v in zip(tab, tab[1:])]
        j += 1
    return trim(out)


def value(v, x, p):
    y = 0
    for a in reversed(v):
        y = (y*x+a) % p
    return y


def detmod(mat, p):
    n = len(mat)
    a = [r[:] for r in mat]
    val = 1
    for j in range(n):
        t = next((i for i in range(j, n) if a[i][j] % p), None)
        if t is None:
            return 0
        if j != t:
            a[j], a[t] = a[t], a[j]
            val = -val
        pv = a[j][j] % p
        val = val*pv % p
        iv = inv(pv, p)
        for i in range(j+1, n):
            mul = a[i][j]*iv % p
            for k in range(j+1, n):
                a[i][k] = (a[i][k]-mul*a[j][k]) % p
    return val % p


def syl(f, g, u, v, p):
    need(len(f) <= u+1 and len(g) <= v+1, 'resultant degree overflow')
    f = [0]*(u+1-len(f))+list(reversed(f))
    g = [0]*(v+1-len(g))+list(reversed(g))
    mat = [[0]*i+f+[0]*(v-i-1) for i in range(v)]
    mat += [[0]*i+g+[0]*(u-i-1) for i in range(u)]
    return detmod(mat, p)


def bottom_mod(nmax, p):
    h = [0, 3]
    for n in range(2, nmax+1):
        h.append((n-1)*conv(h, h, n, p)*inv(2*n-1, p) % p)
    return h


def degrees(m):
    d = 2*m+1
    aw = [d+1, d+2, d+3] if m < 7 else [16, 18, 20]
    u = [j//3 for j in aw]
    n = [(u[i]*aw[0]+u[0]*aw[i]-3*u[0]*u[i])//2 for i in (1, 2)]
    return u, n


def branch(m, p, w):
    need(p > 4*m+3 and isprime(p), 'bad witness prime')
    need(w % p != 0 and (4*(m+1)*w*w-3) % p == 0, 'bad split root')
    h = bottom_mod(2*m, p)
    u, n = degrees(m)
    rr = [[], []]
    for a in range(max(n)+2):
        grid = [small_inputs(m, w, p, a, b, h) for b in range(max(u)+2)]
        polys = []
        for i in range(3):
            f = interpolate([r[i] for r in grid[:u[i]+1]], p)
            need(value(f, max(u)+1, p) == grid[-1][i], 'shape interpolation')
            polys.append(f)
        for i in (1, 2):
            rr[i-1].append(syl(polys[0], polys[i], u[0], u[i], p))
    r = [interpolate(rr[k][:n[k]+1], p) for k in (0, 1)]
    for k in (0, 1):
        need(len(r[k]) == n[k]+1 and value(r[k], max(n)+1, p) == rr[k][-1], 'outer interpolation')
    z = syl(r[0], r[1], n[0], n[1], p)
    need(z != 0, 'vanishing witness')
    return z


def zero_linear(m, p, w, shrink=0):
    aw = [2*m+1+i for i in (1, 2, 3)] if m < 7 else [16, 18, 20]
    deg = [max(j for j in range(u//3+1) if (j-u) % 2 == 0) for u in aw]
    deg[0] -= shrink
    h = bottom_mod(2*m, p)
    grid = [small_inputs(m, w, p, 1, k, h, 0) for k in range(max(deg)+2)]
    fx = [interpolate([row[i] for row in grid[:u+1]], p) for i, u in enumerate(deg)]
    for i, f in enumerate(fx):
        need(value(f, len(grid)-1, p) == grid[-1][i], 'zero-linear chart interpolation')
    z = syl(fx[0], fx[1], deg[0], deg[1], p)
    need(z != 0, 'zero-linear chart resultant')
    return z


def pair(m, p, roots):
    need(len(roots) == 2 and (roots[0]+roots[1]) % p == 0 and (roots[0]-roots[1]) % p != 0, 'two different coordinates required')
    return tuple(branch(m, p, w) for w in roots)


def small_cases():
    rows = []
    for m in range(4, 10):
        for p in (100003, 100019, 100043, 100067, 100103, 100151, 100163, 100183):
            if not isprime(p):
                continue
            w = next((k for k in range(1, (p+1)//2) if (4*(m+1)*k*k-3) % p == 0), None)
            if w is not None:
                rows.append((m, p, w)+pair(m, p, (w, p-w)))
                break
        need(len(rows) == m-3, 'no witness in prime list')
    return rows


def hygiene():
    raw = Path(__file__).read_bytes()
    need(b'\r' not in raw and not raw.startswith(bytes([239, 187, 191])) and raw.endswith(b'\n'), 'source bytes')
    need(max(map(len, raw.splitlines())) <= 240, 'source width')
    tree = ast.parse(raw.decode('utf-8'), feature_version=9)
    for n in ast.walk(tree):
        need(not isinstance(n, (ast.Assert, ast.Div)), 'unexpected syntax')
        need(not isinstance(n, ast.Constant) or not isinstance(n.value, (float, complex)), 'nonintegral constant')
        need(not isinstance(n, ast.Call) or not isinstance(n.func, ast.Name) or n.func.id not in ('float', 'complex'), 'conversion')
        need(not isinstance(n, ast.Attribute) or n.attr != 'bit_count', '3.10 method')
        need(not isinstance(n, ast.BinOp) or not isinstance(n.op, ast.Pow) or not isinstance(n.right, ast.UnaryOp), 'negative power')


def rejection(name, action, tag):
    try:
        action()
    except Refused as e:
        need(str(e) == tag, 'wrong rejection: '+name)
        return name
    raise Refused('negative control accepted: '+name)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    hygiene()
    table, scales = gram()
    direct_ode(15, [3, -1, 4, 1, -5, 9, 2], [(-2)**j for j in range(15)])
    direct_ode(23, [2, 7, -1, 8, -2, 8, 1], [j*j+1 for j in range(15)])
    for q in (15, 101, 2048):
        for j in range(7):
            response_test(table, q, [int(k == j) for k in range(7)])
    arr = newton(table, 2048)
    a, b, r = Q(5071, 1000), Q(51, 10), Q(5109, 1000)
    rec = regions(arr, a, b, 64)
    lo, hi = mom_bounds(2061)
    for j, z in enumerate(hsmall(20)[1:], 1):
        need(lo[j]*z.denominator*5**j <= (1 << 180)*z.numerator <= hi[j]*z.denominator*5**j, 'dyadic direct crosscheck')
    mass(lo, hi, r, b, Q(3, 100))
    dominance(2048, 5071, 5100, 64, Q(3, 100))
    signs = finite(table, lo, hi)
    rows = small_cases()
    boundary = [(zero_linear(m, p, w), zero_linear(m, p, p-w)) for m, p, w, _, _ in rows]
    prim = [primitive(p) for p in arr]
    canon = ''.join(' '.join(map(str, v))+'\n' for v in prim).encode('ascii')
    bad = [row[:] for row in table]
    c, e = bad[0][0]
    bad[0][0] = (c+1, e)
    controls = [
        ('forcing-kernel', lambda: response_test(bad, 15, [1, 0, 0, 0, 0, 0, 0]), 'unfiltered response does not cancel'),
        ('overlap', lambda: short_window(14), 'quadratic forcing reaches row 14'),
        ('left-cut', lambda: regions(arr, Q(5), b, 64), 'endpoint cone'),
        ('cap', lambda: regions(arr, a, b, 1), 'low-box cap'),
        ('sign', lambda: regions([[-v for v in arr[0]]]+arr[1:], a, b, 64), 'endpoint cone'),
        ('moment-ratio', lambda: mass(lo, hi, Q(511, 100), b, Q(3, 100)), 'certified moment ratio'),
        ('mass', lambda: mass(lo, hi, r, b, Q(1, 20)), 'mass transfer'),
        ('tilt', lambda: dominance(700, 5071, 5100, 64, Q(3, 100)), 'dominance'),
        ('box', lambda: scalar_box(poly_at(table, 15), 15, [0]*32, [10**100]*32), 'moment box contains zero'),
        ('split', lambda: pair(4, rows[0][1], (rows[0][2], rows[0][2])), 'two different coordinates required'),
        ('wrong-root', lambda: branch(4, rows[0][1], rows[0][2]+1), 'bad split root'),
        ('composite', lambda: branch(4, 105, 1), 'bad witness prime'),
        ('boundary-degree', lambda: zero_linear(4, rows[0][1], rows[0][2], 1), 'zero-linear chart interpolation'),
        ('zero-denominator', lambda: inv(2*rows[0][1], rows[0][1]), 'nonunit denominator'),
    ]
    passed = [rejection(*z) for z in controls]
    print('jc2_quadrinomials_zero_gap | first-forcing window | ZERO_GAP_CLOSED')
    print('Newton: 9 x 8 | primitive coefficient SHA-256:', hashlib.sha256(canon).hexdigest())
    print('Bernstein ceil ratios:', *rec)
    print('Tail: q >= 2048; m >= 1027; tilted mass >= 3/100; cap 64')
    print('Independent finite m=10..1026:', len(signs), 'negative', signs.count(-1), 'positive', signs.count(1))
    print('Small rows (m,p,w,Rplus,Rminus):', rows)
    print('Zero-linear chart Rplus,Rminus:', boundary)
    print('Negative controls:', len(passed), ','.join(passed))


if __name__ == '__main__':
    main()
