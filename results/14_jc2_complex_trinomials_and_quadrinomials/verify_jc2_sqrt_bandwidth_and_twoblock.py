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
    fact, rs, den = 1, [], 1
    for scale in scales:
        den = den*scale%p
    wb_require(den != 0, "row scale vanishes")
    for j,r in enumerate(ref):
        if j:
            fact = fact*j%p
        seed = pow(fact,p-2,p)*den%p
        rs.append([x*seed%p for x in r])
    first = (p,0,0)
    for q in range(2*n+1,Q):
        r = cur[0]
        s = rs[-1][:]
        for j in range(len(rs)-2,-1,-1):
            y = rs[j]
            s = [(a+(q-j)*b)%p for a,b in zip(y,s)]
        wb_require(r == s, "independent modular prefix kernel mismatch")
        u = sum(a*h[q+n+i] for i,a in enumerate(r))%p
        wb_require(u != 0, "zero complete-window prefix at q=%s" % q)
        first = (min(first[0],u),(297*first[1]+u)%p,first[2]+1)
        for i in range(len(cur)-1):
            cur[i] = [(a+b)%p for a,b in zip(cur[i],cur[i+1])]
    return first


def wb_window(W,Q,a_num, expected_c, primes=(1000003,1000033)):
    n = W+1
    A, B = WBF(a_num,1000),WBF(128,25)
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
    e = Q+n-3072
    wb_require(power.numerator**e > 200*C*power.denominator**e, "insufficient tilt ratio")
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
    density = wb_mass_floor(3072,200)
    wb_require(density == 5121694, "mass ratio bracket")
    wb_require(WBF(density,10**6) > WBF(128,25)+(WBF(27,5)-WBF(128,25))/200, "mass gain")
    return (density,wb_window(16,16000,5115,185),wb_window(18,20000,5116,300))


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
    caught = 0
    for old, new in edits:
        demand(old in head, "missing mutant: "+old)
        altered = head.replace(old, new, 1)+tag+tail
        ns = {"__name__": "_mutated", "__file__": __file__}
        exec(compile(altered, "<source-mutant>", "exec"), ns)
        try:
            ns["smoke_gen"]()
            ns["wb_controls"]()
        except ValueError as error:
            demand(str(error) in {"unit", "psi", "K", "unreduced ODE", "positive elimination",
                                  "extended negative rows", "derivative identity", "Fejer",
                                  "terminal", "top-degree", "dual gap", "q scale", "tilt outer",
                                  "CDQ versus quadratic recurrence", "independent minor", "short mass bracket",
                                  "Bernstein fixture", "Taylor shift"},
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
    print("GGV: four exact enlarged Laurent windows; degree, D, K, eta and Fejer probes passed.")
    print("SCALES: q >= 2^216 n^2; m = 2^76 n; dual ratio <= 1/4; companion q >= 2^75 n^3.")
    print("GAPS: descending coefficients, resonance and terminal discriminant passed.")
    count = mutation_audit(source)
    print("NC: %d source mutations rejected by mathematical positive checks." % count)
    wb_controls()
    print("FINITE: %s" % (wb_all_windows(),))


if __name__ == "__main__":
    main()
