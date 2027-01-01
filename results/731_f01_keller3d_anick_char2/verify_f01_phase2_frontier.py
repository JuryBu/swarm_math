"""F01 frontier, exact polynomial identities plus independent finite controls."""
import hashlib
import math
import sys
import subprocess
import tempfile
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(ok, reason):
    if not ok:
        print("REJECT: " + reason)
        raise SystemExit(1)


def plus(*ps):
    out = Counter()
    for p in ps:
        out.update(p)
    return {m: a for m, a in out.items() if a}


def times(p, q):
    out = Counter()
    for m, a in p.items():
        for n, b in q.items():
            out[tuple(i + j for i, j in zip(m, n))] += a * b
    return {m: a for m, a in out.items() if a}


def sc(c, p):
    return {m: c * a for m, a in p.items() if c * a}


def dif(p, i):
    return {tuple(v - int(j == i) for j, v in enumerate(m)): a * m[i]
            for m, a in p.items() if m[i]}


def unit(n):
    return {(0,) * n: 1}


def var(n, i):
    return {tuple(int(j == i) for j in range(n)): 1}


def ppow(p, k, n):
    a = unit(n)
    for _ in range(k):
        a = times(a, p)
    return a


def mod2(p):
    return {m: 1 for m, a in p.items() if a % 2}


def det(mat, n):
    acc = {}
    for seq in permutations(range(len(mat))):
        val = unit(n)
        for i, j in enumerate(seq):
            val = times(val, mat[i][j])
        inv = sum(v > w for i, v in enumerate(seq) for w in seq[i+1:])
        acc = plus(acc, sc((-1) ** inv, val))
    return acc


def flux(F):
    # Components indexed by the missing differential.
    out = []
    for i in range(4):
        cols = [j for j in range(4) if j != i]
        mat = [[dif(f, j) for j in cols] for f in F[1:]]
        form = times(F[0], det(mat, 4))
        if i == 0:
            form = plus(form, var(4, 0))
        out.append({tuple(v // 2 for v in m): 1 for m in mod2(form)
                    if all(v % 2 == int(j != i) for j, v in enumerate(m))})
    return out


def flux_test():
    args = [var(4, j) for j in range(4)]
    x, y, z, t = args
    delta = plus(times(x, z), times(y, t))
    F = [plus(x, times(delta, t)), plus(y, times(delta, z)), z, t]
    ck(flux(F) == [t, z, {}, {}], "Anick Cartier coefficients")
    for i in range(4):
        for m in product(range(5), repeat=3):
            if sum(m) > 4:
                continue
            exponent = m[:i] + (0,) + m[i:]
            F = args[:]
            F[i] = plus(F[i], {exponent: 1})
            want = [{} for _ in range(4)]
            if all(e % 2 for e in m):
                want[i] = unit(4)
            ck(flux(F) == want, "elementary Cartier coefficients")
    F = [plus(x, times(times(ppow(y, 3, 4), z), t)), y, z, t]
    ck(flux(F) == [y, {}, {}, {}], "nonconstant principal coefficient")


def directional(p):
    x, y = var(2, 0), var(2, 1)
    term = plus(unit(2), sc(2, times(x, y)))
    return plus(times(term, dif(p, 1)), sc(-1, times(times(x, x), dif(p, 0))))


def beta(d, s):
    top = max(d // 2 + 1, (d+s) // 2 if s <= d else 0)
    den = [s * math.comb(j+s, j) for j in range(top+1)]
    L = math.lcm(*den)
    weights = [((-1)**j) * (L // b) for j, b in enumerate(den)]
    for j, b in enumerate(den):
        expanded = sum(Fraction((-1)**(j+k) * math.comb(s-1, k), j+k+1)
                       for k in range(s))
        ck(expanded == Fraction((-1)**j, b), "Beta moments")
    def row(p):
        ks = [j for i, j in p if i-j == s+1]
        ck(not ks or max(ks) <= top, "Beta support")
        return sum(a*weights[j] for (i, j), a in p.items() if i-j == s+1)
    x, y = var(2, 0), var(2, 1)
    lead = times(ppow(x, s, 2), plus(x, times(times(x, x), y)))
    coeff_c = sc(-1, ppow(x, s, 2))
    for i in range(d+1):
        for j in range(d+1-i):
            p = {(i, j): 1}
            dp = directional(p)
            if i+j < d:
                for q, e in ((lead, 0), (coeff_c, -L * int(i == j == 0))):
                    val = plus(times(q, dp), sc(-1, times(p, directional(q))))
                    ck(row(val) == e, "Beta P basis")
            ck(row(sc(-2, times(ppow(x, 2*s, 2), dp))) == 0, "Beta Q basis")
    return L, weights


def keller():
    x, y, z = (var(3, i) for i in range(3))
    u = plus(unit(3), times(x, y))
    h = plus(sc(4, unit(3)), sc(3, times(x, y)))
    F = (plus(times(ppow(u, 3, 3), z), times(times(times(y, y), u), h)),
         plus(y, sc(3, times(times(x, times(u, u)), z)),
              sc(3, times(times(x, times(y, y)), h))),
         plus(sc(2, x), sc(-3, times(times(x, x), y)), sc(-1, times(ppow(x, 3, 3), z))))
    ck([max(map(sum, p)) for p in F] == [7, 6, 4], "Keller degrees")
    ck(not any(dif(dif(p, 2), 2) for p in F), "directional second derivative")
    ck(det([[dif(p, i) for i in range(3)] for p in F], 3) == sc(-2, unit(3)),
       "Keller determinant")
    for a in [(0, 0, Fraction(-1, 4)), (1, Fraction(-3, 2), Fraction(13, 2)),
              (-1, Fraction(3, 2), Fraction(13, 2))]:
        ck([sum(c*math.prod(b**k for b, k in zip(a, m)) for m, c in p.items())
            for p in F] == [Fraction(-1, 4), 0, 0], "Keller common fiber")


def table(q, mod):
    def mul(a, b):
        c = 0
        while b:
            if b & 1:
                c ^= a
            a <<= 1
            if a & q:
                a ^= mod
            b >>= 1
        return c
    return [[mul(a,b) for b in range(q)] for a in range(q)]


def ring_tests(q, mod):
    M = table(q, mod)
    def power(a, n):
        r = 1
        for _ in range(n):
            r = M[r][a]
        return r
    codes = []
    rows = [[0,0] for _ in range(q)]
    for z, t in product(range(q), repeat=2):
        v = M[z][t]
        a, b, c = 1^v, M[t][t], M[z][z]
        e = 1 ^ power(a, 84)
        u = a ^ M[e][c]
        h = power(u, 83)
        ck(M[u][h] == 1, "mimic pivot")
        word = [('U', M[b ^ M[e][a]][h]), ('U',1), ('L',1), ('U',1),
                ('U',u),('L',h),('U',u),('L',M[c][h]),('U',e)]
        for x,y in product(range(q), repeat=2):
            d = M[x][z] ^ M[y][t]
            X, Y = x ^ M[d][t], y ^ M[d][z]
            D = M[X][z] ^ M[Y][t]
            ck(D == d and X ^ M[D][t] == x and Y ^ M[D][z] == y, "ring involution")
            xx,yy = x,y
            for typ,k in word:
                if typ == 'U':
                    xx ^= M[k][yy]
                else:
                    yy ^= M[k][xx]
            ck((xx,yy) == (X,Y), "nine factor mimic")
            rows[d][int((X,Y) != (x,y))] += 1
    return [(fixed, moved//2) for fixed,moved in rows]


def cube():
    # Controls z,t select each of three nonzero base vectors.
    for x,y,z,t in product(range(2), repeat=4):
        X,Y = x,y
        Y ^= X*z*(1^t)
        X ^= Y*(1^z)*t
        # Conjugate a Toffoli-3 by CNOT: on z=t=1 swap the points x != y.
        Y ^= X
        X ^= Y*z*t
        Y ^= X
        d = x*z ^ y*t
        ck((X,Y) == (x^(d*t),y^(d*z)), "five gates on cube")


def modfour(sign):
    pts = set(product(range(4), repeat=4))
    cycles = Counter()
    while pts:
        p = min(pts)
        v = p
        n = 0
        while v in pts:
            pts.remove(v)
            x,y,z,t = v
            d = (x*z+sign*y*t) % 4
            v = ((x+d*t)%4,(y+d*z)%4,z,t)
            n += 1
        ck(v == p, "mod four permutation")
        cycles[n] += 1
    return dict(cycles)


def histogram(q, mod):
    M = table(q, mod)
    controls = list(product(range(q), repeat=3))
    width = len(controls)
    mask = (1 << width)-1
    polys = []
    for mon in product(range(4), repeat=3):
        if sum(mon) > 3:
            continue
        plane = 0
        for i, point in enumerate(controls):
            val = 1
            for a,k in zip(point, mon):
                for _ in range(k):
                    val = M[val][a]
            for j in range(q.bit_length()-1):
                plane |= ((val >> j) & 1) << (i + width*j)
        polys.append(plane)
    ck(len(polys) == 20, "number of cubic coefficients")
    # Compress linear dependencies between evaluation tables.
    piv = {}
    for v in polys:
        while v and v.bit_length() in piv:
            v ^= piv[v.bit_length()]
        if v:
            piv[v.bit_length()] = v
    basis = list(piv.values())
    multiplicity = 1 << (20-len(basis))
    def bitcount(x):
        return bin(x).count("1")
    hist = Counter({0:multiplicity})
    v = 0
    for i in range(1, 1 << len(basis)):
        v ^= basis[(i & -i).bit_length()-1]
        b = v | (v >> width)
        if q == 8:
            b |= v >> (2*width)
        hist[bitcount(b & mask)] += multiplicity
    return sorted(hist.items())


def digest(s):
    return hashlib.sha256(s.encode("ascii")).hexdigest()


RINGS = [(2,2), (4,7), (8,11), (4,4), (8,8)]


def verify():
    flux_test()
    cube()
    keller()
    rows = [[beta(d,s) for s in range(1,5)] for d in range(5,9)]
    for d,s,ref in [(5,1,(12,[12,-6,4,-3])),(6,1,(60,[60,-30,20,-15,12])),
                    (6,2,(60,[30,-10,5,-3,2]))]:
        ck(rows[d-5][s-1] == ref, "base moment normalization")
    beta(2,7)
    msg = ["weights "+str(rows)]
    for idx,(q,mod) in enumerate(RINGS):
        result = ring_tests(q,mod)
        ck(result == RING_ORACLE[idx], "finite ring fiber census")
        msg.append("ring "+str((q,mod,result)))
    res = [modfour(-1),modfour(1)]
    ck(res == FOUR_ORACLE, "mod four lift census")
    msg.append("lifts "+str(res))
    for idx,(q,mod) in enumerate(RINGS):
        h = histogram(q,mod)
        ck(sum(c for _,c in h) == 2**20 and digest(str(h)) == HIST_ORACLE[idx],
           "all-shear spectrum")
        msg.append("support_hist "+str((q,mod,h)))
    return "\n".join(msg)

HIST_ORACLE = [
    '727da127ad91697890a31e892745785a4bf8f80eea3618204d5630a2fe2ed4c1',
    'b0f0160573b5bdb6486d42841cf33f92ad906a430ed2d4f1143e8b7736482524',
    '7ae8fd386307beeab215f0c57cb89a083ba931ecb21239ca07542068c97ea4a6',
    '8213b7479f858db96e76176ff410ddbc4860e5a8adefd1ca9e495cb201c03131',
    'c47b92e6b86e3754ba36ea8efcef46d43023f98a7638d30c1b16b1cf7857c6de',
]

RING_ORACLE = [[(10,0),(0,3)], [(76,0)]+[(0,30)]*3,
               [(568,0)]+[(0,252)]*7,
               [(88,0),(0,24),(24,24),(0,24)],
               [(736,0),(0,192),(0,288),(0,192),(288,192),(0,192),(0,288),(0,192)]]
FOUR_ORACLE = [{1:112,2:24,4:24},{1:112,2:40,4:16}]


def extra():
    # Normal-bundle tangent tests over the dual numbers at all rational fixed points.
    M = table(4,4)
    for p in product(range(2),repeat=4):
        x,y,z,t = p
        if (x*z ^ y*t):
            continue
        for v in product(range(2),repeat=4):
            X,Y,Z,T = [b+2*h for b,h in zip(p,v)]
            d = M[X][Z] ^ M[Y][T]
            e = v[0]*z ^ v[1]*t ^ x*v[2] ^ y*v[3]
            ck([(X ^ M[d][T])>>1,(Y ^ M[d][Z])>>1] ==
               [v[0] ^ t*e,v[1] ^ z*e], "normal linearization")
    # Wronskian branch: symbolic identity in independent W,W',K,K' jets.
    W,D,K,E = (var(4,i) for i in range(4))
    # A=-K/W; numerator of A' is K*D-E*W.
    left = plus(sc(-2,times(times(D,K),W)), sc(-1,times(W,plus(times(K,D),sc(-1,times(E,W))))))
    right = times(W,plus(times(W,E),sc(-3,times(K,D))))
    ck(left == right, "quadratic leading Wronskian")
    for m in range(1,8):
        for n in range(m+1,8):
            P = plus({(m,):1},unit(1))
            Q = plus({(n,):1},{(1,):1},unit(1))
            dp,dq = dif(P,0),dif(Q,0)
            W = plus(times(P,dq),sc(-1,times(Q,dp)))
            K = plus(times(dif(dp,0),dq),sc(-1,times(dp,dif(dq,0))))
            top = plus(times(W,dif(K,0)),sc(-3,times(K,dif(W,0))))
            ck(bool(W) and bool(K) and max(W)==(m+n-1,) and max(K)==(m+n-3,) and bool(top),
               "Wronskian degree and nonvanishing")
    # Local models: x = t^i leading, s_y = t^j leading. Four distinct compactifications.
    orders = [(-1,0),(-1,-1),(-1,-2),(-2,-3)]
    ck([i-1-j for i,j in orders]==[-2,-1,0,0], "residue order models")
    # A primitive for the beta row: compare bivariate extraction before integration.
    for s in range(1,6):
        for j in range(8):
            B = {(j,):1}; U=plus(unit(1),var(1,0))
            for shift in (0,1):
                n=s+shift
                raw = plus(times(U,dif(B,0)), sc(n,B))
                lhs = times(ppow(U,n-1,1),raw)
                rhs = dif(times(ppow(U,n,1),B),0)
                ck(lhs==rhs,"integrating factor derivative")
    # M1424 boundary witness: F_2cub has m=2 mixed-cubic shears yet I_B=(z,t) and EVEN parity.
    def comp4(f_map, g_map):
        out = []
        for poly in f_map:
            acc = {}
            for m, c in poly.items():
                term = unit(4)
                for var_i, exp in enumerate(m):
                    if exp:
                        term = times(term, ppow(g_map[var_i], exp, 4))
                acc = plus(acc, sc(c, term))
            out.append(mod2(acc))
        return out

    x4, y4, z4, t4 = (var(4, i) for i in range(4))
    yzt = times(times(y4, z4), t4)
    e_yzt = [plus(x4, yzt), y4, z4, t4]
    e_yxz = [x4, plus(y4, times(x4, z4)), z4, t4]
    e_zxt = [x4, y4, plus(z4, times(x4, t4)), t4]
    f_2cub = comp4(e_yzt, comp4(e_zxt, comp4(e_yxz, e_yzt)))
    fl2 = flux(f_2cub)
    want_fl2_0 = plus(times(y4, times(ppow(z4, 2, 4), ppow(t4, 3, 4))),
                      times(x4, times(z4, ppow(t4, 2, 4))),
                      times(ppow(z4, 2, 4), t4),
                      times(y4, ppow(t4, 2, 4)))
    want_fl2_1 = plus(times(y4, times(z4, ppow(t4, 2, 4))),
                      times(x4, t4), z4)
    ck(fl2[0] == want_fl2_0 and all(m[2] > 0 or m[3] > 0 for m in fl2[0]),
       "F_2cub omega1 exact and in (z,t)")
    ck(fl2[1] == want_fl2_1, "F_2cub omega2 exact")
    ck(fl2[2] == t4 and not fl2[3], "F_2cub omega3 equals t")
    ck(mod2(plus(fl2[1], times(t4, plus(x4, times(y4, times(z4, t4)))))) == z4,
       "F_2cub omega2 mod t equals z")
    perm_2cub = []
    for xv, yv, zv, tv in product(range(2), repeat=4):
        xx, yy, zz, tt = xv, yv, zv, tv
        xx ^= yy * zz * tt
        yy ^= xx * zz
        zz ^= xx * tt
        xx ^= yy * zz * tt
        perm_2cub.append((xx << 3) | (yy << 2) | (zz << 1) | tt)
    inv_2cub = sum(perm_2cub[i] > perm_2cub[j] for i in range(16) for j in range(i + 1, 16))
    ck(len(set(perm_2cub)) == 16 and inv_2cub % 2 == 0, "F_2cub even parity")

    # M1425 localized H_2 numerator across all 21 pairs 1 <= d1 < d2 <= 7 plus gcd(dp,dq)=s.
    for d1 in range(1, 8):
        for d2 in range(d1 + 1, 8):
            P = plus({(d1,): 1}, unit(1))
            Q = {(d2,): 1} if (d1, d2) == (2, 3) else plus({(d2,): 1}, {(1,): 1}, unit(1))
            dp, dq = dif(P, 0), dif(Q, 0)
            d2p, d2q = dif(dp, 0), dif(dq, 0)
            W = plus(times(P, dq), sc(-1, times(Q, dp)))
            tn = plus(times(dp, d2q), sc(-1, times(dq, d2p)))
            dtn = dif(tn, 0)
            h2_num = plus(sc(3, times(P, times(tn, tn))),
                          sc(-1, times(W, plus(times(dtn, dp), sc(-3, times(tn, d2p))))))
            ck(bool(h2_num), "localized H2 nonvanishing")
            if (d1, d2) == (2, 3):
                want_23 = plus({(6,): 120}, {(4,): 144})
                ck(h2_num == want_23, "localized H2 gcd stress")


EXPECTED_MUTANT_COUNT = 31

MUT = [
 ("flux", "v // 2 for v in m", "v for v in m", "F_2cub omega1 exact and in (z,t)"),
 ("flux", "int(j != i) for j, v", "int(j == i) for j, v", "F_2cub omega2 exact"),
 ("flux", "F[1:]", "F[:3]", "F_2cub omega1 exact and in (z,t)"),
 ("flux_test", "times(delta, t)), plus(y", "times(delta, z)), plus(y", "Anick Cartier coefficients"),
 ("cube", "X ^= Y*z*t", "X ^= Y*z", "five gates on cube"),
 ("cube", "Y ^= X*z*(1^t)", "Y ^= X*z*t", "five gates on cube"),
 ("keller", "sc(2, x), sc(-3", "sc(3, x), sc(-3", "Keller determinant"),
 ("keller", "ppow(u, 3, 3), z", "ppow(u, 2, 3), z", "Keller degrees"),
 ("keller", "Fraction(13, 2)),\n              (-1", "Fraction(11, 2)),\n              (-1",
  "Keller common fiber"),
 ("beta", "s * math.comb(j+s, j)", "s * math.comb(j+s+1, j)", "Beta moments"),
 ("beta", "((-1)**j) * (L // b)", "(L // b)", "Beta P basis"),
 ("beta", "if i-j == s+1)", "if i-j == s)", "Beta P basis"),
 ("directional", "sc(-1, times(times(x, x), dif(p, 0)))", "sc(1, times(times(x, x), dif(p, 0)))",
  "Beta P basis"),
 ("beta", "times(ppow(x, 2*s, 2), dp)", "times(ppow(x, 2*s+1, 2), dp)", "Beta Q basis"),
 ("beta", "times(p, directional(q))", "times(q, directional(p))", "Beta P basis"),
 ("table", "a ^= mod", "a ^= q", "finite ring fiber census"),
 ("ring_tests", "1 ^ power(a, 84)", "power(a, 84)", "mimic pivot"),
 ("ring_tests", "h = power(u, 83)", "h = power(u, 82)", "mimic pivot"),
 ("ring_tests", "('L',M[c][h])", "('L',M[b][h])", "nine factor mimic"),
 ("ring_tests", "b ^ M[e][a]", "c ^ M[e][a]", "nine factor mimic"),
 ("modfour", "x*z+sign*y*t", "x*z-sign*y*t", "mod four lift census"),
 ("extra", "x*v[2] ^ y*v[3]", "x*v[3] ^ y*v[2]", "normal linearization"),
 ("extra", "sc(-2,times(times(D,K),W))", "sc(-1,times(times(D,K),W))",
  "quadratic leading Wronskian"),
 ("extra", "times(dif(dp,0),dq)", "times(dif(dq,0),dp)", "Wronskian degree and nonvanishing"),
 ("extra", "i-1-j for i,j", "i-2-j for i,j", "residue order models"),
 ("extra", "ppow(U,n-1,1),raw", "ppow(U,n,1),raw", "integrating factor derivative"),
 ("histogram", "(val >> j) & 1", "(val >> 0) & 1", "all-shear spectrum"),
 ("histogram", "b |= v >> (2*width)", "b |= v >> width", "all-shear spectrum"),
 ("extra", "h2_num = plus(sc(3, times(P, times(tn, tn))),",
  "h2_num = plus(sc(2, times(P, times(tn, tn))),", "localized H2 gcd stress"),
 ("extra", "f_2cub = comp4(e_yzt, comp4(e_zxt, comp4(e_yxz, e_yzt)))",
  "f_2cub = comp4(e_yzt, comp4(e_yxz, comp4(e_yxz, e_yzt)))", "F_2cub omega1 exact and in (z,t)"),
 ("extra", "fl2 = flux(f_2cub)",
  "fl2 = [unit(4)] + flux(f_2cub)[1:]", "F_2cub omega1 exact and in (z,t)"),
]


def controls():
    import ast
    path = Path(__file__)
    raw = path.read_bytes()
    ck(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "source LF")
    src = raw.decode('ascii')
    ck(not any(isinstance(n,(ast.Assert,ast.Div)) or
               (isinstance(n,ast.Constant) and type(n.value).__name__ == 'float')
               for n in ast.walk(ast.parse(src))), "source syntax")
    before, after = src.split("\nEXPECTED_MUTANT_COUNT = ",1)
    ck(len(MUT) == EXPECTED_MUTANT_COUNT, "mutation count")
    cmd = [sys.executable,"-B","-S"]+["-O"]*sys.flags.optimize
    runner = ("import runpy,sys; "
              "sys.exit(79) if (sys.flags.optimize,sys.flags.no_site,sys.dont_write_bytecode)"
              " != ("+str(sys.flags.optimize)+",1,True) else None; "
              "m=runpy.run_path(sys.argv[1]); m['extra'](); m['verify']()")
    def ast_fp(s):
        raw_d = ast.dump(ast.parse(s), include_attributes=False).encode('utf-8')
        return hashlib.sha256(raw_d).hexdigest()
    def top_defs(s):
        out = {}
        for idx, nd in enumerate(ast.parse(s).body):
            is_def = isinstance(nd, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef))
            key = nd.name if is_def else '__s%d__' % idx
            out[key] = ast.dump(nd, include_attributes=False)
        return out
    base_defs = top_defs(before)
    seen_old = set()
    seen_ast = {ast_fp(src)}
    ids = set()
    log = []
    with tempfile.TemporaryDirectory() as directory:
        for i, (target_fn, a, b, want_reason) in enumerate(MUT):
            ck(a != b and a not in seen_old and before.count(a) == 1,
               'mutation locator ' + str(i))
            seen_old.add(a)
            mut_before = before.replace(a, b)
            mut_defs = top_defs(mut_before)
            changed = [k for k in base_defs if base_defs[k] != mut_defs.get(k)]
            ck(changed == [target_fn], 'mutation target ' + str(i))
            mut_txt = mut_before + '\nEXPECTED_MUTANT_COUNT = ' + after
            mast = ast_fp(mut_txt)
            ck(mast not in seen_ast, 'mutation unique ast ' + str(i))
            seen_ast.add(mast)
            mutated = mut_txt.encode('ascii')
            h = hashlib.sha256(mutated).hexdigest()
            f = Path(directory, 'case' + str(i) + '.py')
            f.write_bytes(mutated)
            ck(f.read_bytes() == mutated and h not in ids and mutated != raw, 'physical bytes')
            ids.add(h)
            r=subprocess.run(cmd+["-c",runner,str(f)],capture_output=True,timeout=120)
            want_bytes = ("REJECT: " + want_reason + "\n").encode("ascii")
            ck(r.returncode==1 and not r.stderr and r.stdout == want_bytes,
               "physical mutant "+str(i))
            log.append(h+" "+r.stdout.decode("ascii").strip())
    ck(len(ids) == EXPECTED_MUTANT_COUNT and len(seen_ast) == EXPECTED_MUTANT_COUNT + 1,
       "mutation final totals")
    return log


if __name__ == "__main__":
    ck(len(sys.argv)==1,"unexpected arguments")
    extra()
    print(verify())
    receipts=controls()
    print("\n".join(receipts))
    print("Physical semantic rejections:",len(receipts))
