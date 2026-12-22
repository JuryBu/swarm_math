"""Exact checks for the enlarged GGV first forcing window, Python 3.9+."""
import ast
import sys
from fractions import Fraction as Rat
from math import comb as choose
from pathlib import Path as FilePath


def demand(condition, label):
    if not condition:
        raise ValueError(label)


def multiply(a, b, length):
    return [sum(a[i]*b[j-i] for i in range(max(0, j-len(b)+1), min(j+1, len(a))))
            for j in range(length)]


def divseries(a, b, length):
    r = []
    for j in range(length):
        z = a[j] if j < len(a) else 0
        r.append(Rat(z-sum(r[j-i]*b[i] for i in range(1, min(j+1, len(b)))), b[0]))
    return r


def base_series(length):
    h = [Rat(0), Rat(3)]
    for j in range(2, length):
        h.append(Rat(j-1, 2*j-1)*sum(h[i]*h[j-i] for i in range(1, j)))
    return h


def symbols(h):
    n = len(h)
    g = divseries([1], [1]+[-2*v for v in h[1:]], n)
    phi = [1+g[0]]+g[1:]
    hp = [i*v for i, v in enumerate(h)]
    zz = multiply(g, hp, n)
    psi = [1]+[2*z for z in zz[1:]]
    k = divseries(psi, phi, n)
    eta = divseries([2*z for z in h], [1]+[-v for v in h[1:]], n)
    return phi, psi, k, eta


def toe(s, p):
    return [sum(s[j-i]*p[j] for j in range(i, len(p))) for i in range(len(p))]


def flip_ode(p, n, q):
    return [((2*(q+i)-1)*v) for i, v in enumerate(p[:n])]


def full_check(n, m, q):
    # Arbitrary R, arbitrary formal tail moments, no alleged solution needed.
    length = n+m+2
    h = base_series(length)
    phi, psi, k, eta = symbols(h)
    one = [Rat(1)]+[Rat(0)]*(length-1)
    beta = [one[i]-eta[i]/2 for i in range(length)]
    demand(multiply(phi, beta, length) == [2*x for x in one], "unit")
    gh = divseries([1], [1]+[-2*v for v in h[1:]], length)
    hp = [i*v for i, v in enumerate(h)]
    demand(multiply([2*x for x in gh], hp, length)[1:] == psi[1:], "psi")
    sq = multiply([one[i]+eta[i]/2 for i in range(length)],
                  [one[i]+eta[i]/2 for i in range(length)], length)
    demand(k == [Rat(1, 2)]+[Rat(3, 2)*v for v in sq[:-1]], "K")
    N = q+n-1
    R = [Rat((-2)**i+i+1) for i in range(n)]
    br = toe(beta, R)
    V = [Rat(0)]*n
    for i in reversed(range(n)):
        z = sum(k[j-i]*V[j] for j in range(i+1, n))
        V[i] = (z-Rat(3, 2)*br[i])/(N-i-k[0])
    U = list(reversed(V))+[Rat((j+2)**3-5*j) for j in range(m+1)]
    R0 = list(reversed(R))+[0]*(m+1)
    l = n+m+1
    left = multiply(phi, [(q+i)*u for i, u in enumerate(U)], l)
    ps = multiply(psi, U, l)
    original = [left[i]-ps[i]+3*R0[i] for i in range(l)]
    poly = multiply(h, U, l)
    uu = flip_ode(U, l, q)
    raw = [uu[i]+2*(1-q-i)*poly[i] for i in range(l)]
    tr = multiply([1]+[-2*z for z in h[1:]], R0, l)
    raw = [raw[i]+3*tr[i] for i in range(l)]
    demand(multiply(gh, raw, l) == original, "unreduced ODE")
    divided = divseries(original, phi, l)
    ku = multiply(k, U, l)
    br0 = multiply(beta, R0, l)
    direct = [(q+i)*u-ku[i]+Rat(3, 2)*br0[i] for i, u in enumerate(U)]
    demand(direct == divided and not any(divided[:n]), "positive elimination")
    p = [Rat((-1)**i*(i+3)) for i in range(m+1)]
    f = [Rat(0)]*(m+1)
    for i in reversed(range(m+1)):
        z = sum(k[j-i]*f[j] for j in range(i+1, m+1))
        f[i] = (N*p[i]+z)/(N+1+i-k[0])
    # Negative coefficient identity with tail U[n+i] = -nu_i (not necessarily positive).
    nu = [-v for v in U[n:]]
    rhs = N*sum(a*b for a, b in zip(nu, p))
    rhs += Rat(3, 4)*sum(x*y*eta[i+j+1] for i, x in enumerate(f) for j, y in enumerate(R))
    rhs += sum(x*y*k[i+j+1] for i, x in enumerate(f) for j, y in enumerate(V))
    demand(rhs == -sum(f[i]*divided[n+i] for i in range(m+1)), "extended negative rows")
    demand(length-2 == n+m and n+m <= q-1, "legal row indices")


def T_polys(end):
    values = [[1], [-1, 2]]
    for j in range(2, end+1):
        last = values[-1]
        cur = [-2*x for x in last]+[0]
        for i, x in enumerate(last):
            cur[i+1] += 4*x
        for i, x in enumerate(values[-2]):
            cur[i] -= x
        values.append(cur)
    return values


def third(kind, j):
    # x is y/S; ordinary T_i are evaluated at 2x-1.
    return [sum((1 if i == 0 else 2)*(-1)**(j-i)*kind[i][l]
                for i in range(l, j+1)) for l in range(j+1)]


def cheb_check(m):
    t = T_polys(m)
    us = [third(t, j) for j in range(m+1)]
    for j in range(1, m+1):
        deriv = [v*i for i, v in enumerate(us[j]) if i]
        entries = [4*sum((-1)**(j-r)*r for r in range(i+1, j+1)) for i in range(j)]
        demand(all(abs(e) <= 4*j for e in entries), "derivative entry")
        demand(deriv == [sum(entries[i]*us[i][l] for i in range(l, j)) for l in range(j)],
               "derivative identity")
    f = [Rat(1, m+1)]+[Rat(2*(m+1-i), (m+1)**2) for i in range(1, m+1)]
    demand(sum(f) == 1 and f[0] == Rat(1, m+1), "Fejer")
    # Integral with normalized arc-sine law of F^2 exactly; <= integral of F.
    demand(f[0]*f[0]+sum(a*a/2 for a in f[1:]) <= f[0], "Fejer mass")


def mbcheck(l, d):
    # Q[gamma]/((2d-1)gamma^2+6gamma-3).
    def prod(a, b):
        v = a[1]*b[1]
        return (a[0]*b[0]+Rat(3*v, 2*d-1),
                a[0]*b[1]+a[1]*b[0]-Rat(6*v, 2*d-1))
    gamma = (0, 1)
    gg = prod(gamma, gamma)
    demand(((1-2*d)*gg[0]+3, (1-2*d)*gg[1]-6) == (0, 0), "top-degree")
    final = (3, 2*d-1)
    demand(prod(final, final) == (6*(d+1), 0), "terminal")
    for j in range(l+1, d):
        t = d+j-1
        demand(t*t+6*t+3*(1-2*d) == t*t+6*j-3 > 0, "gap resonance")
    # Direct E(P,T) coefficient after descending upper gap.
    aa = [-1]+[(-2)**j for j in range(1, l+1)]+[0]*(d-l)
    bb = [0]+[(3**j if j % 3 else 0) for j in range(1, l+1)]+[0]*(d-l)
    def conv(x, y):
        return sum(x[i]*y[d-i] for i in range(d+1))
    c = (1-d)*conv(aa, aa)-6*conv(aa, bb)+3*conv(bb, bb)
    demand((c-6*aa[0]+6*bb[0]-3, 2*(1-d)*aa[0]+1-6*bb[0]) == final, "gap coefficient")


def scalecheck(n):
    m = (2**76)*n
    k = m+2
    q = (2**216)*n*n
    N = q+n-1
    demand(N >= 2**62*k*k and q >= n+m+1, "q scale")
    demand((2**15)**2*n*16 <= (Rat(1, 2**21)**2)*m, "dual gap")
    demand(Rat(2**59*k*k, N) <= Rat(1, 8), "budget")
    demand(2**23+Rat(4, 3)*(2**15)*2*(2**41) < 2**59, "budget sum")
    demand(3*24*(6*4096)**4 <= (2**32)**2*(2**16), "tilt outer")
    demand(Rat(3, 4)*Rat(1, 20)*Rat(2, 3) >= Rat(1, 64), "tilt lower")
    demand(4*(6**3) < 32**2 and 32+1 <= 64, "tilt upper integer sqrt check")
    demand(16*(2**19+384)+16+120 < 2**25, "BV budget")
    demand(2**36+2**13 < 2**37 and 3*2**37 < 2**39, "smaller cubic transfer")
    demand(2**23+Rat(4, 3)*2**15*2*2**39 < 2**56, "smaller cubic error")
    demand(2**56*(2*n)**2*2**17*n <= 2**75*n**3, "smaller cubic pin")
    demand(Rat(1024, 24)-Rat(1, 2) >= 42, "tilt exponential gap")
    demand(1440*2**48*2**4 < 2**84 and 2**4 < 2**42, "tilt mass induction")


def smoke_gen():
    for n, m, q in [(2, 5, 8), (4, 12, 17), (5, 13, 21), (3, 16, 31)]:
        full_check(n, m, q)
    for m in (2, 5, 17):
        cheb_check(m)
    for l, d in [(1, 3), (2, 5), (4, 13), (7, 25), (0, 3)]:
        mbcheck(l, d)
    for n in (2, 3, 17, 4096, 2**512):
        scalecheck(n)


# Independent exact complete-window benchmark component.
from fractions import Fraction as WBF
from functools import reduce as wb_reduce
from math import comb as wb_choose, gcd as wb_gcd, isqrt as wb_isqrt


def wb_require(condition, message):
    if not condition:
        raise ValueError(message)


def wb_lcm(a, b):
    return a // wb_gcd(a, b) * b


def wb_exact_matrix(n):
    h = [WBF(0), WBF(3)]
    for k in range(2, 2*n+1):
        h.append(WBF(k-1, 2*k-1)*sum(h[j]*h[k-j] for j in range(1,k)))
    g = [WBF(1)]
    for k in range(1, 2*n+1):
        g.append(2*sum(h[j]*g[k-j] for j in range(1,k+1)))
    c = [sum(g[e-j]*j*h[j] for j in range(1,e+1)) for e in range(2*n+1)]
    out, scales = [], []
    for k in range(n, 2*n+1):
        row = []
        for j in range(2*n+1):
            if j > k:
                row.append((WBF(0), WBF(0)))
                continue
            delta = int(k == j)
            a = g[k-j] + delta
            b = j*a - delta - 2*c[k-j]
            row.append((a,b))
        den = wb_reduce(wb_lcm, (v.denominator for z in row for v in z), 1)
        scales.append(den)
        out.append([(int(a*den), int(b*den)) for a,b in row])
    return out, scales


def wb_bareiss(arr,q,n):
    mat = [[a*q+b for a,b in row] for row in arr]
    sign = -1 if (n*(n-1)//2)%2 else 1
    prev = 1
    for i in range(n):
        k = next((k for k in range(i,n+1) if mat[k][i]),None)
        wb_require(k is not None, "zero Bareiss pivot column")
        if k != i:
            mat[k], mat[i] = mat[i], mat[k]
            sign = -sign
        p = mat[i][i]
        for j in range(i+1,n+1):
            s = mat[j][i]
            for m in range(i+1,2*n+1):
                z, rem = divmod(mat[j][m]*p-s*mat[i][m],prev)
                wb_require(not rem, "nonintegral Bareiss update")
                mat[j][m] = z
            mat[j][i] = 0
        prev = p
    return [sign*z for z in mat[n][n:]]


def wb_newton(seq, modulus=None):
    out = []
    while seq:
        out.append(seq[0])
        seq = [[b-a if modulus is None else (b-a)%modulus for a,b in zip(x,y)] for x,y in zip(seq,seq[1:])]
    return out


def wb_shift(poly,A):
    n = len(poly)-1
    return [sum(poly[j]*wb_choose(j,i)*A**(j-i) for j in range(i,n+1)) for i in range(n+1)]


def wb_bernstein_ceiling(poly,A,B):
    n = len(poly)-1
    v = sum(p*B**j for j,p in enumerate(poly))
    wb_require(v > 0, "nonpositive P(B)")
    low = WBF(0)
    dx = A/4
    for k in range(4):
        a = [p*dx**j for j,p in enumerate(wb_shift(poly,k*dx))]
        for s in range(n+1):
            z = sum(a[j]*WBF(wb_choose(s,j),wb_choose(n,j)) for j in range(s+1))
            low = max(low,abs(z))
    r = low/v
    return (r.numerator+r.denominator-1)//r.denominator


def wb_mass_floor(k, bits):
    payload = 1 << bits
    lo, hi = [0,3*payload//5], [0,(3*payload+4)//5]
    for i in range(2,k+2):
        denom = (2*i-1)*payload
        L = 2*sum(lo[j]*lo[i-j] for j in range(1,(i+1)//2))
        U = 2*sum(hi[j]*hi[i-j] for j in range(1,(i+1)//2))
        if not i%2:
            L += lo[i//2]*lo[i//2]
            U += hi[i//2]*hi[i//2]
        lo.append((i-1)*L//denom)
        hi.append(((i-1)*U+denom-1)//denom)
    return 5000000*lo[k+1]//hi[k]


def wb_online_h(top,p):
    """Index CDQ; zero-carry limb product performs exact integer convolution."""
    h = [0]*(top+1)
    h[1] = 3
    c = [0]*(top+1)
    limb = 8
    wb_require(top*(p-1)*(p-1) < 1 << (8*limb), "limb cannot hold convolution")
    invden = [0]*(2*top)
    invden[1] = 1
    for j in range(2,len(invden)):
        invden[j] = -(p//j)*invden[p%j]%p

    def push(a,b,start,m,r,factor):
        if not a or not b:
            return
        end = min(r,start+len(a)+len(b)-1)
        if max(m,start) >= end:
            return
        ai = int.from_bytes(b"".join(v.to_bytes(limb,"little") for v in a),"little")
        bi = int.from_bytes(b"".join(v.to_bytes(limb,"little") for v in b),"little")
        z = (ai*bi).to_bytes(limb*(len(a)+len(b)-1),"little")
        for k in range(max(m,start),end):
            o = limb*(k-start)
            c[k] = (c[k]+factor*int.from_bytes(z[o:o+limb],"little"))%p

    def visit(l,r):
        if r-l == 1:
            if l > 1:
                h[l] = ((l-1)*c[l]*invden[2*l-1])%p
            return
        m = (l+r)//2
        visit(l,m)
        block = h[l:m]
        push(block,h[1:min(l,r-l)],l+1,m,r,2)
        if 2*l < r:
            push(block,block,2*l,m,r,1)
        visit(m,r)

    visit(1,top+1)
    return h


def wb_multipliers(n,h,p):
    g = [1]
    for k in range(1,2*n+1):
        g.append(2*sum(h[j]*g[k-j] for j in range(1,k+1))%p)
    return g


def wb_mod_minor(q,n,h,g,p):
    mat = []
    for k in range(n,2*n+1):
        row = []
        for j in range(2*n+1):
            if j > k:
                row.append(0)
                continue
            a = (2*(q+j)-1)*g[k-j]
            u = sum((q+v-1)*g[k-v]*h[v-j] for v in range(j+1,k+1))
            row.append((a-2*u)%p)
        mat.append(row)
    det = -1 if (n*(n-1)//2)%2 else 1
    for i in range(n):
        k = next((k for k in range(i,n+1) if mat[k][i]),None)
        if k is None:
            return [0]*(n+1)
        if k != i:
            mat[k],mat[i] = mat[i],mat[k]
            det = -det
        aa = mat[i]
        v = aa[i]
        iv = pow(v,p-2,p)
        det = det*v%p
        for k in range(i+1,n+1):
            zz = mat[k]
            factor = zz[i]*iv%p
            for j in range(i+1,2*n+1):
                zz[j] = (zz[j]-factor*aa[j])%p
            zz[i] = 0
    return [det*x%p for x in mat[n][n:]]


def wb_translate_rows(rows,z,p):
    cnt = len(rows)
    cs = [1]
    for i in range(1,cnt):
        cs.append(cs[-1]*(z-i+1)//i)
    return [[sum(rows[j][k]*cs[j-i] for j in range(i,cnt))%p for k in range(len(rows[0]))] for i in range(cnt)]


def wb_prefix(n,Q,rows,scales,p):
    wb_require(all(p%j for j in range(2,wb_isqrt(p)+1)) and p > 2*(Q+2*n)+1, "prime/denominator guard")
    h = wb_online_h(Q+2*n,p)
    g = wb_multipliers(n,h,p)
    cur = wb_translate_rows(rows,2*n+1-Q,p)
    ref = wb_newton([wb_mod_minor(q,n,h,g,p) for q in range(n+2)],p)
    den = 1
    for scale in scales:
        den = den*scale%p
    wb_require(den != 0, "row scale vanishes")
    # Degree <= n+1: agreement at n+2 distinct consecutive seeds fixes whole polynomials.
    # Independent unsimplified modular assembly checks all columns before packing.
    origin = 2*n+1
    for j in range(n+2):
        w = [v*den%p for v in wb_mod_minor(origin+j,n,h,g,p)]
        s = [sum(wb_choose(j,i)*cur[i][k] for i in range(j+1))%p for k in range(n+1)]
        wb_require(s == w, "independent seed matrix")
    # Verify a second Newton seedset with the independent nodes at 0..n+1.
    zero = wb_translate_rows(cur,-origin,p)
    wb_require(zero == [[x*den%p for x in v] for v in ref], "origin translation")
    bits = 24
    lane = 1 << bits
    hi = lane//2
    wb_require(2*p < hi, "packed headroom")
    ones = sum(lane**i for i in range(n+1))
    guard, flags = (hi-p)*ones, hi*ones
    def pack(r):
        return sum(x << (bits*j) for j,x in enumerate(r))
    tab = [pack(r) for r in cur]
    first = (p,0,0)
    for q in range(origin,Q):
        val = tab[0]
        u = sum(((val >> (bits*i)) & (lane-1))*h[q+n+i] for i in range(n+1))%p
        wb_require(u != 0, "zero complete-window prefix at q=%s" % q)
        first = (min(first[0],u),(297*first[1]+u)%p,first[2]+1)
        for i in range(len(tab)-1):
            z = tab[i]+tab[i+1]
            carry = ((z+guard) & flags) >> (bits-1)
            tab[i] = z-carry*p
            wb_require(not ((tab[i]+guard) & flags), "canonical packed lanes")
    return first


def wb_window(W,Q,a_num, expected_c, primes=(1000003,1000033)):
    n = W+1
    A, B = WBF(a_num,10000),WBF(3201,625)
    arr, scales = wb_exact_matrix(n)
    rows = wb_newton([wb_bareiss(arr,q,n) for q in range(Q,Q+n+2)])
    vals = []
    for r in rows:
        gc = wb_reduce(wb_gcd,r,0)
        wb_require(gc > 0, "zero Newton cone polynomial")
        z = [v//gc for v in r]
        wb_require(all(u>0 for u in wb_shift(z,A)), "not in positive shifted cone")
        vals.append(wb_bernstein_ceiling(z,A,B))
    C = max(vals)
    wb_require(C == expected_c, "unexpected C")
    power = (B/A)
    e = Q+n-4096
    wb_require(power.numerator**e > 500*C*power.denominator**e, "insufficient tilt ratio")
    return (W,Q,a_num,C,[wb_prefix(n,Q,rows,scales,p) for p in primes])


def wb_controls():
    h = wb_online_h(25,101)
    direct = [0,3]
    for k in range(2,26):
        direct.append((k-1)*sum(direct[j]*direct[k-j] for j in range(1,k))*pow(2*k-1,99,101)%101)
    wb_require(h == direct, "CDQ versus quadratic recurrence")
    arr, sc = wb_exact_matrix(2)
    minor = wb_bareiss(arr,13,2)
    g = wb_multipliers(2,h,101)
    ref = wb_mod_minor(13,2,h,g,101)
    d = wb_reduce(lambda a,b:a*b%101,sc,1)
    wb_require([x%101 for x in minor] == [d*x%101 for x in ref], "independent minor")
    wb_require(wb_mass_floor(7,12) == 3906250, "short mass bracket")
    wb_require(wb_shift([2,-3,4],WBF(2)) == [12,13,4], "Taylor shift")
    wb_require(wb_bernstein_ceiling([0,-3,2],WBF(1),WBF(2)) == 1, "Bernstein fixture")
    return True


def wb_all_windows():
    density = wb_mass_floor(4096,200)
    wb_require(density == 5122319, "mass ratio bracket")
    wb_require(WBF(density,10**6) > WBF(3201,625)+(WBF(27,5)-WBF(3201,625))/500, "mass gain")
    r = (density,wb_window(20,22000,51175,294),wb_window(22,28000,51186,424))
    wb_require(r[1][-1] == [(24,661216,21957),(16,723416,21957)], "twenty checksum")
    wb_require(r[2][-1] == [(26,187599,27953),(19,920566,27953)], "twentytwo checksum")
    return r


def new_budgets():
    n = 2
    m = (2**17)*n
    demand((m+2)**2 < 2*m*m and (2**97)*n*n == 2**63*m*m, "rectangle budget")
    demand(256**2*9**2 < 2**17*7**2, "norm conflict")
    demand(Rat(8,9)*1024 < 31**2 and 31+1 == 32, "localized U evaluation")
    demand(2**15*24*(12*16384)**4 < (2**62)**2, "outer tilted tail")
    demand(3**3 < 8**2 and 2**15*2**5 < 2**21, "halved tilt")
    demand(Rat(256,12) > 20 and (Rat(5,2)**20) > 2**20, "strip mass")
    demand(Rat(31,32)*Rat(25,36) > Rat(2,3), "strip Fejer")
    demand(32**2*6 < 81**2 and 6*(6*4096)**2 < 2048**3, "Fejer localization")
    demand(Rat(4,9*28) > Rat(1,64), "dual lower")


def coefficient_E(p,t,k):
    def c(x,j):
        return x[j] if 0 <= j < len(x) else 0
    def prod(x,y):
        return sum(c(x,i)*c(y,k-i) for i in range(k+1))
    return (1-k)*prod(p,p)+c(p,k)-3*int(k == 1)-6*prod(t,p)+3*prod(t,t)-3*c(t,k)


def new_gaps():
    # Bottom base with c^2=3/4: p1=3(1-c), h2=3-4c^2.
    for b in (-2,0,1,2):
        p = [-1,3*(1-b),3-4*b*b]
        demand(not any(coefficient_E(p,[0,b],i) for i in range(3)), "bottom recurrence")
    # Explicit collision at q=l+s: t^(2q) cross = [2(1-2q)c_l v_s-6b_l v_s-6c_l u_s+6b_l u_s].
    p,t = [-1,2,1,1],[0,3,1,2]
    base_p,base_t = p[:2],t[:2]
    high_p,high_t = [0,0,1,1],[0,0,1,2]
    d = coefficient_E(p,t,4)-coefficient_E(base_p,base_t,4)-coefficient_E(high_p,high_t,4)
    demand(d == -18, "exact overlap coefficient")
    # Quadratic-algebra gap fill: if u2 were zero in the binomial upper block,
    # v=u1 satisfies the two equations in the report. Test d=5 exactly at gamma=1/3.
    # For d=5 the other branch is -1, since (2d-1)g^2+6g-3=0.
    r = Rat(1,3)
    u1 = (6*r-6)/(2*(2-2*5)*r-6)
    u2 = (-(3-2*5)*u1*u1+6*u1-3)/(2*(3-2*5)*r-6)
    demand(u1 == Rat(6,17) and u2 == Rat(9,17**2*32), "top gap fill")
    # Counterexample to universal base positivity as soon as a low block is present.
    p = [-1,-3,-13,0,Rat(507,7),Rat(-676,7)]
    demand(not any(coefficient_E(p,[0,2],i) for i in range(6)), "parity obstruction")


def ptrim(a):
    while a and not a[-1]:
        a.pop()
    return a


def psum(a,b,p):
    return ptrim([((a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0))%p for i in range(max(len(a),len(b)))])


def psc(a,v,p):
    return ptrim([x*v%p for x in a])


def pmul(a,b,p):
    z = [0]*(len(a)+len(b))
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            z[i+j] += x*y
    return ptrim([x%p for x in z])


def pdiv(a,b,p):
    q = [0]*max(0,len(a)-len(b)+1)
    a = list(a)
    inv = pow(b[-1],p-2,p)
    while len(a)>=len(b):
        k = len(a)-len(b)
        v = a[-1]*inv%p
        q[k]=v
        for j,x in enumerate(b):
            a[j+k]=(a[j+k]-v*x)%p
        ptrim(a)
    return ptrim(q),a


def shape_rows(p):
    h = [[],[3,p-3],[3,0,p-4]]
    for i in range(3,6):
        v = [0]
        for j in range(1,i):
            v = psum(v,psc(pmul(h[j],h[i-j],p),i-1,p),p)
        v = psum(v,pmul([0,6],h[-1],p),p)
        h.append(psc(v,pow(2*i-1,p-2,p),p))
    v = []
    for i in range(2,6):
        a,r = pdiv(h[i],h[2],p)
        demand(not r, "primitive bottom factors")
        v.append(a)
    return v


def upper_coeff(d,g,p):
    upper = [g]
    for j in range(1,d-1):
        k = 1-2*d+j
        den = (2*k*g-6)%p
        if not den:
            return []
        z = sum(upper[i]*upper[j-i] for i in range(1,j))
        rhs = -k*z+6*upper[-1]-3*(2 if j==1 else 1 if j==2 else 0)
        upper.append(rhs*pow(den,p-2,p)%p)
    return upper


def branch_ok(d,g,p,v):
    upper = upper_coeff(d,g,p)
    if not upper:
        return False
    rows = []
    for i in (2,3):
        f = psc(pmul(v[i-2],v[i],p),upper[d-i-1]**2,p)
        e = psc(pmul(v[i-1],v[i-1],p),-upper[d-i]*upper[d-i-2],p)
        rows.append(psum(f,e,p))
    a,b = rows
    # Degree upper bounds 2 and 4. No projective common root at infinity.
    if len(a)!=3 and len(b)!=5:
        return False
    while b:
        a,b=b,pdiv(a,b,p)[1]
    return len(a)==1


def binomial_family(top):
    # p = 3 mod 4; both embeddings at one prime must have good reduction.
    primes = [p for p in range(10007,10800,4) if all(p%j for j in range(2,wb_isqrt(p)+1))]
    data = [(p,shape_rows(p)) for p in primes]
    hist = []
    for d in range(7,top+1):
        for p,v in data:
            delta = 6*(d+1)%p
            root = pow(delta,(p+1)//4,p)
            if root*root%p!=delta or root==0:
                continue
            gs = [((-3+e*root)*pow(2*d-1,p-2,p))%p for e in (-1,1)]
            demand(len(set(gs))==2 and all(((2*d-1)*g*g+6*g-3)%p==0 for g in gs), "split roots")
            if all(branch_ok(d,g,p,v) for g in gs):
                hist.append(p)
                break
        else:
            raise ValueError("no binomial certificate at d=%s"%d)
    return len(hist),len(set(hist)),max(hist)


def new_fixtures():
    p=10007
    for g in (pow(3,p-2,p),p-1):
        up=upper_coeff(5,g,p)
        full=[0]*(6-len(up))+list(reversed(up))
        target=[0,0,0,0,1,1]
        demand(all(coefficient_E(full,target,k)%p==0 for k in range(7,11)), "upper residuals")
    h=shape_rows(p)
    demand([sum(v*2**i for i,v in enumerate(r))%p for r in h] ==
           [Rat(x,-13).numerator*pow(Rat(x,-13).denominator,p-2,p)%p for x in (-13,0,Rat(507,7),Rat(-676,7))],
           "bottom projective rows")
    n,Q,mod=2,13,1009
    arr,sc=wb_exact_matrix(n)
    rows=wb_newton([wb_bareiss(arr,j,n) for j in range(Q,Q+n+2)])
    got=wb_prefix(n,Q,rows,sc,mod)
    hm=wb_online_h(Q+2*n,mod)
    raw=[sum(v*hm[j+n+i] for i,v in enumerate(wb_bareiss(arr,j,n)))%mod for j in range(2*n+1,Q)]
    rolling=0
    for v in raw:
        rolling=(297*rolling+v)%mod
    demand(got==(min(raw),rolling,len(raw)), "packed prefix")
    # Rational non-root fictitious exponents never count as a congruence proof.
    for k in (2,3,7):
        p=10007
        # pick d via an exact leading coefficient instead of accepting a nonsquare.
        d=23
        high=[int(j%k==d%k and j>=d-2*k) for j in range(d+1)]
        hi=[0]*(d+1)
        hi[d]=9*pow(45,p-2,p)%p
        demand(((1-2*d)*hi[d]**2-6*hi[d]+3)%p==0, "congruence seed")
        for j in range(d-1,1,-1):
            pivot=(2*(1-d-j)*hi[d]-6)%p
            demand(bool(pivot), "congruence pivot")
            hi[j]=-coefficient_E(hi,high,d+j)*pow(pivot,p-2,p)%p
            demand(not hi[j] or (j-d)%k==0, "congruence descent")
        demand(any(hi[j] for j in range(2,d)), "nonempty descent")


# MUTATION-SUITE
def mutation_audit(source):
    head, tag, tail = source.partition("# MUTATION-SUITE\n")
    edits = [
        ("Rat(j-1, 2*j-1)", "Rat(j, 2*j-1)"),
        ("[-2*v for v in h[1:]], n)", "[-3*v for v in h[1:]], n)"),
        ("hp = [i*v for i, v", "hp = [(i+1)*v for i, v"),
        ("k = divseries(psi, phi, n)", "k = divseries(phi, psi, n)"),
        ("eta = divseries([2*z for z", "eta = divseries([3*z for z"),
        ("s[j-i]*p[j] for j", "s[j-i]*p[i] for j"),
        ("2*(q+i)-1)*v", "2*(q+i)+1)*v"),
        ("N = q+n-1", "N = q+n"),
        ("N-i-k[0]", "N+i-k[0]"),
        ("Rat(3, 2)*br[i]", "Rat(2, 3)*br[i]"),
        ("N+1+i-k[0]", "N+i-k[0]"),
        ("eta[i+j+1]", "eta[i+j]"),
        ("k[i+j+1]", "k[i+j]"),
        ("4*sum((-1)**(j-r)", "3*sum((-1)**(j-r)"),
        ("2*(m+1-i), (m+1)**2", "2*(m-i), (m+1)**2"),
        ("final = (3, 2*d-1)", "final = (3, 2*d+1)"),
        ("Rat(6*v, 2*d-1)", "Rat(5*v, 2*d-1)"),
        ("m = (2**76)*n", "m = (2**72)*n"),
        ("q = (2**216)*n*n", "q = (2**210)*n*n"),
        ("6*4096)**4", "600*4096)**4"),
        ("h[1] = 3", "h[1] = 4"),
        ("a*q+b for a,b in row", "a*q-b for a,b in row"),
        ("j*a - delta - 2*c", "j*a + delta - 2*c"),
        ("wb_choose(j,i)*A**(j-i)", "wb_choose(j,i)*A**(j+i)"),
        ("lo[k+1]//hi[k]", "lo[k]//hi[k]"),
    ]
    edits.extend([
        ("2*k*g-6)%p", "2*k*g+6)%p"),
        ("z-carry*p", "z+carry*p"),
        ("hi[j]=-coefficient_E", "hi[j]=1-coefficient_E"),
        ("v = psum(v,pmul([0,6]", "v = psum(v,pmul([0,5]"),
        ("-6*prod(t,p)+3*prod(t,t)", "-5*prod(t,p)+3*prod(t,t)"),
        ("-(3-2*5)*u1*u1", "(3-2*5)*u1*u1"),
        ("3-4*b*b]", "3+4*b*b]"),
        ("m = (2**17)*n", "m = (2**18)*n"),
        ("Rat(31,32)*Rat(25,36)", "Rat(30,32)*Rat(25,36)"),
    ])
    caught = 0
    for old, new in edits:
        demand(old in head, "missing mutant: "+old)
        altered = head.replace(old, new, 1)+tag+tail
        ns = {"__name__": "_mutated", "__file__": __file__}
        exec(compile(altered, "<source-mutant>", "exec"), ns)
        try:
            ns["smoke_gen"]()
            ns["wb_controls"]()
            ns["new_gaps"]()
            ns["new_budgets"]()
            ns["new_fixtures"]()
        except ValueError as error:
            demand(str(error) in {"unit", "psi", "K", "unreduced ODE", "positive elimination",
                                  "extended negative rows", "derivative identity", "Fejer",
                                  "terminal", "top-degree", "dual gap", "q scale", "tilt outer",
                                  "CDQ versus quadratic recurrence", "independent minor", "short mass bracket",
                                  "Bernstein fixture", "Taylor shift", "bottom recurrence", "top gap fill",
                                  "rectangle budget", "strip Fejer", "exact overlap coefficient",
                                  "canonical packed lanes", "packed prefix", "upper residuals", "congruence descent",
                                  "bottom projective rows", "zero complete-window prefix at q=6"},
                   "unexpected mutant detector: "+str(error))
            caught += 1
        else:
            raise ValueError("undetected source mutant: "+old)
    return caught


def hygiene(source, raw):
    demand(raw.endswith(b"\n") and b"\r" not in raw and not raw.startswith(b"\xef\xbb\xbf"), "UTF8/LF")
    demand(max(map(len, raw.splitlines())) <= 240, "width")
    tree = ast.parse(source, feature_version=(3, 9))
    for nd in ast.walk(tree):
        demand(type(nd).__name__ not in {"Match", "Assert"}, "AST")
        if isinstance(nd, ast.Attribute):
            demand(nd.attr not in {"bit_count", "pairwise"}, "versioned API")
        if isinstance(nd, ast.Constant):
            demand(not isinstance(nd.value, float), "float literal")
        if isinstance(nd, ast.BinOp) and isinstance(nd.op, ast.Pow):
            demand(not isinstance(nd.right, ast.UnaryOp), "negative literal power")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw = FilePath(__file__).read_bytes()
    source = raw.decode("utf-8")
    hygiene(source, raw)
    smoke_gen()
    new_budgets()
    new_gaps()
    new_fixtures()
    print("GGV: inherited enlarged rectangle; localized dual bound q >= 2^97 n^2.")
    print("SCALES: m=2^17 n; low <= 32 sqrt(n), high >= sqrt(m)/8; ratio^2 <= 1/2.")
    print("GAPS: nonresonance, sharp overlap, binomial filling and linear bottom parity.")
    print("ADJACENT: d=7..128 (degrees, primes used, max prime) %s" % (binomial_family(128),))
    count = mutation_audit(source)
    print("NC: %d source mutations rejected by mathematical positive checks." % count)
    wb_controls()
    print("FINITE: %s" % (wb_all_windows(),))


if __name__ == "__main__":
    main()
