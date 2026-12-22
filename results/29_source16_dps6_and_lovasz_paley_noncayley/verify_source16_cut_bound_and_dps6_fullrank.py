import ast
import itertools
import sys
from pathlib import Path

N = 4


def rr(rows, width, p):
    a = [[x % p for x in row] for row in rows]
    h = 0
    piv = []
    for j in range(width):
        k = next((i for i in range(h, len(a)) if a[i][j]), None)
        if k is None:
            continue
        a[h], a[k] = a[k], a[h]
        inv = pow(a[h][j], p - 2, p)
        a[h] = [v * inv % p for v in a[h]]
        for i in range(len(a)):
            if i != h and a[i][j]:
                d = a[i][j]
                a[i] = [(u - d * v) % p for u, v in zip(a[i], a[h])]
        piv.append(j)
        h += 1
        if h == len(a):
            break
    return a[:h], piv


def null(rows, width, p):
    a, piv = rr(rows, width, p)
    ans = []
    for j in range(width):
        if j in piv:
            continue
        v = [0] * width
        v[j] = 1
        for u, row in zip(piv, a):
            v[u] = -row[j] % p
        ans.append(v)
    return ans


def prod(b, c, n):
    return [sum(b[i*n+h] * c[h*n+j] for h in range(n)) for i in range(n) for j in range(n)]


def derived(E, F, n, p):
    # Minimal inner channel, also rank of stacked-by-concatenated product.
    m = [[u % p for c in F for u in prod(b, c, n)[i*n:i*n+n]] for b in E for i in range(n)]
    d = len(rr(m, n*len(F), p)[1])
    stack = [b[i*n:i*n+n] for b in E for i in range(n)]
    cat = [[c[i*n+j] for c in F for j in range(n)] for i in range(n)]
    w = len(rr(cat, n*len(F), p)[1])
    K = null(stack, n, p)
    # Independent intersection: span(im F) + common kernel(E).
    cols = list(zip(*cat))
    dimsum = len(rr(cols + K, n, p)[1])
    via = dimsum - len(K)
    return d, w, via


def budget(n, e, f, s, t, mass):
    left = (e - s + n - 1) // n
    right = (f - t + n - 1) // n
    return mass + left + right


def cut(terms, L, R, S, n, p):
    # Ordered disjoint partition; factors pair with test matrices entrywise.
    E = null([terms[j][1] for j in L], n*n, p)
    F = null([terms[j][2] for j in R], n*n, p)
    ev = lambda a, b: sum(u*v for u, v in zip(a, b)) % p
    evb = [[ev(terms[j][1], b) for b in E] for j in S]
    evc = [[ev(terms[j][2], c) for c in F] for j in S]
    s = len(rr(evb, len(E), p)[1])
    t = len(rr(evc, len(F), p)[1])
    if min(s, t) != len(S):
        return (len(E), len(F), s, t, None)
    mass = sum(len(rr([terms[j][0][i*n:i*n+n] for i in range(n)], n, p)[1]) for j in S)
    return len(E), len(F), s, t, budget(n, len(E), len(F), s, t, mass)


def atoms(n, ranks, v, le, lf):
    # Block-diagonal realization of a local k-survivor multiplication restriction.
    sig = sum(ranks)
    w = sig + v
    E, F = [], []
    start = 0
    for z in ranks:
        b, c = [0]*(n*n), [0]*(n*n)
        for h in range(z):
            b[h*n+start+h] = 1
            c[(start+h)*n+h] = 1
        E.append(b)
        F.append(c)
        start += z
    unit = lambda a: [int(i == a) for i in range(n*n)]
    lc = [unit(i*n+j) for i in range(n) for j in range(w, n)]
    rc = [unit(i*n+j) for i in range(sig, w) for j in range(n)]
    return E + lc[:le], F + rc[:lf]


def profiles(n):
    for k in range(n+1):
        for rs in itertools.product(range(1, n+1), repeat=k):
            if sum(rs) > n:
                continue
            k0 = n - sum(rs)
            for a in range(n*k0+1):
                for b in range(n*k0+1):
                    if budget(n, k+a, k+b, k, k, sum(rs)) <= n:
                        yield rs, a, b


def verify_restriction(E, F, ranks, n, p):
    if len(rr(E, n*n, p)[1]) != len(E) or len(rr(F, n*n, p)[1]) != len(F):
        return False
    for i, e in enumerate(E):
        for j, f in enumerate(F):
            ab = prod(e, f, n)
            # All survivors give specified nonzero products, every other product vanishes.
            z = ranks[i] if i == j and i < len(ranks) else 0
            if any((ab[u*n+v] - int(u == v and u < z)) % p for u in range(n) for v in range(n)):
                return False
    return True


def seed49():
    # Signed one-based row-major locations; third vector is output, not trace coordinates.
    sig = [((1,4),(1,4),(1,4)),((3,4),(1,),(3,-4)),((1,),(2,-4),(2,4)),
           ((4,),(3,-1),(1,3)),((1,2),(4,),(-1,2)),((3,-1),(1,2),(4,)),((2,-4),(3,4),(1,))]
    terms = []
    for hi, lo in itertools.product(sig,repeat=2):
        abc = []
        for h in range(3):
            z = [0]*16
            for x,y in itertools.product(hi[h],lo[h]):
                i,j = divmod(abs(x)-1,2)
                k,l = divmod(abs(y)-1,2)
                r,c = 2*i+k,2*j+l
                at = 4*c+r if h == 2 else 4*r+c
                z[at] = 1 if x*y > 0 else -1
            abc.append(z)
        terms.append(abc)
    return terms


def zones(n):
    result = set()
    for i in range(n):
        for mask in range(1,1<<n):
            result.add(tuple(i*n+j for j in range(n) if mask & (1<<j)))
            result.add(tuple(j*n+i for j in range(n) if mask & (1<<j)))
    return sorted(result)


def atlas(terms,n,p,U,V):
    def tab(groups,h):
        out = []
        for u in groups:
            z = [[term[h][j] for j in u] for term in terms]
            mask = sum(1<<i for i,row in enumerate(z) if any(x%p for x in row))
            out.append((u,z,mask))
        return out
    left,right = tab(U,1),tab(V,2)
    rankA = [len(rr([t[0][i:i+n] for i in range(0,n*n,n)],n,p)[1]) for t in terms]
    empty = isolated = tight = rejected = 0
    for u, a, m in left:
        for v, b, q in right:
            joint = m & q
            if not joint:
                empty += 1
            k = bin(joint).count("1")
            if k > min(len(u),len(v)):
                continue
            S = [i for i in range(len(terms)) if joint & (1<<i)]
            if min(len(rr([a[i] for i in S],len(u),p)[1]),len(rr([b[i] for i in S],len(v),p)[1])) < k:
                continue
            isolated += int(bool(k))
            mass = sum(rankA[i] for i in S)
            d = len({j%n for j in u} & {i//n for i in v})
            z = budget(n,len(u),len(v),k,k,mass)
            rejected += int(mass != d or z > n)
            tight += int(bool(k) and z == n)
    return empty,isolated,tight,rejected


# Numeric tables: DeepMind AlphaTensor (4,4,4 mod 2), PLinOpt rational L/R/P.
AT = """
0004,0100,0013 0064,0890,1002 0054,0405,0102 0044,0d95,0002 0001,0001,0105 0101,039b,0004
0501,0302,0014 0367,0090,1000 3002,0045,0108 6002,0320,0018 2002,0375,0008 3057,0005,0100
6507,0300,0010 1000,3046,0c08 9008,3002,0cd8 8008,7402,0ca8 0301,0098,1004 9a08,3000,84d0
0a08,3020,c0d4 0808,b820,c064 0020,58c0,a002 00a8,5040,ab02 c008,5400,0ba8 c058,0400,0320
4828,5820,8020 0400,9a02,0064 0088,d048,a602 0098,9008,7602 6a08,0020,8090 c0a8,5000,8b20
0008,1000,7bdf 0c08,9800,7064 1110,000e,0400 30a8,0040,8900 8880,e000,8420 0c68,0800,3020
4440,0e00,0020 2220,00e0,8000 0002,0010,1009 0c98,9000,7420 4000,5620,00a8 0010,940c,0602
0398,0008,5400 1288,3048,8400 0200,30a8,c004 8418,9402,0420 9508,0002,0450
"""
DPS = """
AIIIAIIIIAAAAIII EEEEEEEEIEEEIEEE EECGEEGCEEEEEECG
AEEEIEEEIEEEAEEE EIEIEAEAEEEEEEEE BHEEEEEEEEEEBHEE
EEBEEEHEEEHEEEHE EIEEEEEEEIEEEEEE EEEEEIEIEAEAEEEE
EEAAEEAAEEIAEEIA EEEEEEEEEIIEIEAE EEEEBBEEGGGGGGCC
IIIAAAAIIIIAIIIA AEIIAEIIEEEEEEEE EEEEEEEEEEEEEEGG
IIAIAAIAAAIAIIAI EEEEEIEIEEEEEIEI EGECECEGEGECEEEE
EEEBEEEHEEEHEEEH EEEEEIEEEEEEEAEE EEEEIEAEEEEEAEIE
IIIAAAAIIIIAAAAI IEEAEEEEIEEAEEEE EEEEEEEEEEEEEGEG
EEAAEEIIAIEEAIEE IIAAAAIIAIIIAIII FDFFDFDDDFFFFDFF
HEEEHEEEHEEEBEEE EIIIEEEEEAAAEEEE IEIEEEEEEEEEIEIE
AAAIIIIAIIIAAAAI EEEEEIEIEEEEEAEA EEEEEEEEEEEECEGE
EIEIAEIEEIEIAEIE AAAIIAAAIIIAIAAA GEGECECEFFFFFDFD
EEHEEEBEEEHEEEHE IEAAEEEEAEIIEEEE EEEEAEAEIEIEEEEE
EEIEEEIEEEAEEEAE EEEEEEEEIEAEAEIE EEEEHHEEBBEEEEEE
HEHEHEBEBEBEHEBE EIEEEEEEAEEEEEEE BHHHHHBHBBHBBHHH
IIAIAAIAIIAIAAIA IEEAEEEEAEEIEEEE GEGECECEGEGEEEEE
IIEEIIEEAIEEAIEE EAAEIEAEEEEEEEEE EEHHEEEECCGGGGGG
AIIIAIIIIAAAIAAA EEEEIEAEEEEEIEAE EGECECEGEEEEEGEC
EIEIAEIEEAEAIEAE IAAAIIAIAIIIIIAI ECEGEGECDDFFFDDF
AIAAAIAAIAIIIAII EEEEAEIEEEEEIEAE EEEEEEEEGECEEEEE
EEIEEEAEEEAEEEIE EEEEEEEEEIEIEIEI EEEEEEBHEEHBEEEE
IEIEEAEIIEIEEAEI IIIAAIIIIIIAIAAA EEEEEEEEFDFDDDDD
EEEHEEEBEEEHEEEH EEEEAEIIEEEEAEII EEEEEIEAEEEEEAEI
IAIIAIAAIAIIIAII IEAAAEIIEEEEEEEE EEEEEEEECGEEEEEE
IIEEAAEEEEIAEEIA IIAAIIAAAIIIIAAA DFDDFDFFDFDDDFFF
IAIIIAIIIAIIAIAA EEEEEEEEEIIIEIII EEEEEEEEEEGCEEEE
EIEEEIEEEIEEEIEE EIIEEIIEEEEEEEEE EEHHEEEEEEHHEEEE
EEIIEEIIIAEEAIEE IAAAAIIIIIIIIIII FFFDDDDFFFDFFFFD
IAAAAIIIAIIIAIII EAEEEIEEEEEEEEEE GCEECGEEEEEEGCEE
EEEIEEEIEEEIEEEI EEEEEEEEEAAEEIIE EEEEHHEEEEEEBBEE
EIEEEAEEEIEEEAEE IEEAAEEIEEEEEEEE BHEEEEEEBHEEEEEE
IEIEEAEIAEAEEIEA IAAAIIAIIAAAAAIA EEEEEEEEDFFDDDFF
IIAIAAIAAAIAAAIA EIEEEIEEEEEEEEEE EEGGEECCEEGGEEEE
EEAAEEIIEEIAEEAI EEEEEEEEAEEIEIEI EEEEEEBHGCGCCGGC
IIEEIIEEEEIAEEAI AIIIAIIIAAAAIIII DDDFFFFDDDDFFFDF
IAIIIAIIIAIIIAII EIIEEEEEEIIEEEEE EEEEEEEEEGEGEEEE
EHEEEHEEEHEEEBEE EEEEEIIIEEEEEIII EIEAEEEEEIEAEEEE
EHEHEHEBEHEHEBEH EEEEAEIIEEEEEIII HBHHBBBHHBHHHHHB
EHEEEHEEEBEEEHEE EEEEAEEEEEEEIEEE AEIEEEEEAEIEEEEE
AAEEIIEEIAEEAIEE IEEAEIEIEEEEEEEE BHEEEEEECGGCCGCG
AIIIAIIIAIIIAIII EIIEEEEEEAAEEEEE GEGECECEEEEEGEGE
EEEIEEEAEEEIEEEA EEEEEEEEIEEAIEEA EEEEEEHBEEEEEEBH
HEEEHEEEBEEEHEEE IEEEEEEEIEEEEEEE EIEIEEEEEEEEEIEI
HEHEHEBEHEHEBEHE IEAAEEEEEIIIEEEE HBHHHHHBBBBHHBHH
IIAIIIAIAAIAIIAI EEEEEEEEAEEEIEEE GGEECCEEGGEEEEEE
IIIAIIIAIIIAAAAI EEEEEEEEEIIIEAAA EEEEEEEEEEEEGGEE
AEEEAEEEIEEEIEEE IEAEIEAEEEEEEEEE EEHHEEEEEEEEEEHH
EBEBEBEHEHEHEBEH EEEEEIEEEEEEIEEE BHHHBBHBBHHHHHBH
"""

def standard(which,p):
    if which == "at47":
        if p != 2:
            raise ValueError("AT47 only in characteristic two")
        return [[[(int(v,16)>>i)&1 for i in range(16)] for v in word.split(",")] for word in AT.split()]
    coeff = (-8,-4,-2,-1,0,1,2,4,8)
    if p == 0:
        return [[[coeff[ord(c)-65] for c in word] for word in row.split()] for row in DPS.strip().splitlines()]
    if p not in (3,5):
        raise ValueError("DPS denominators require odd characteristic")
    inv = pow(8,p-2,p)
    return [[[coeff[ord(c)-65]*inv % p for c in word] for word in row.split()] for row in DPS.strip().splitlines()]


def plusword(a,b,p,units):
    z = a+b
    hi = (z+(16-p)*units) & (16*units)
    return z-(hi>>4)*p


def ray(x,p,units):
    if x == 0:
        return 0
    j = ((x & -x).bit_length()-1)//5*5
    inv = pow((x>>j)&31,p-2,p)
    if inv == 1:
        return x
    xx = plusword(x,x,p,units)
    if inv == 2:
        return xx
    if inv == 3:
        return plusword(xx,x,p,units)
    return plusword(xx,xx,p,units)


def circuits(cols,p):
    n = len(cols)
    width = len(cols[0])
    units = sum(1<<(5*i) for i in range(width))
    scaled = [[sum((v*t%p)<<(5*i) for i,v in enumerate(col)) for t in range(p)] for col in cols]
    table = {}
    hits = set()
    def absorb(x,m):
        key = ray(x,p,units)
        if key == 0:
            hits.add(m)
        seen = table.get(key)
        if seen is None:
            table[key] = m
        elif isinstance(seen,int):
            if (seen & m) == 0:
                hits.add(seen|m)
            if seen != m:
                table[key] = [seen,m]
        else:
            for t in seen:
                if not (t & m):
                    hits.add(t | m)
            if m not in seen:
                seen.append(m)
    for i in range(n):
        absorb(scaled[i][1],1<<i)
        for j in range(i+1,n):
            m = (1<<i)|(1<<j)
            for y in scaled[j][1:]:
                v = plusword(scaled[i][1],y,p,units)
                absorb(v,m)
                for k in range(j+1,n):
                    for z in scaled[k][1:]:
                        absorb(plusword(v,z,p,units),m|(1<<k))
    minimal = set()
    for m in sorted(hits,key=lambda m:(bin(m).count("1"),m)):
        t = (m-1)&m
        while t and t not in minimal:
            t = (t-1)&m
        if not t:
            minimal.add(m)
    return sorted(minimal)


def simultaneous(cs,limit):
    pool = {0}
    for family in cs:
        pool = {x|y for x in pool for y in family if bin(x|y).count("1") <= limit}
    return sorted(pool)


def koszul(terms,S,p):
    # Restrict only; no assertion of generic sufficiency.
    k = len(S)
    t = [terms[i] for i in S]
    for h in range(3):
        piv = [rr([v[(h+m)%3] for v in t],16,p)[1] for m in range(3)]
        a,b,c = piv
        for x,y,z in itertools.combinations(a,3):
            mats = [[[sum(v[h][s]*v[(h+1)%3][i]*v[(h+2)%3][j] for v in t)%p for j in c] for i in b] for s in (x,y,z)]
            A,B,C = mats
            zero = [0]*len(c)
            minus = lambda v: [-u for u in v]
            block = [zero+C[i]+minus(B[i]) for i in range(len(b))]
            block += [minus(C[i])+zero+A[i] for i in range(len(b))]
            block += [B[i]+minus(A[i])+zero for i in range(len(b))]
            r = len(rr(block,3*len(c),p)[1])
            if r > 2*(k-1):
                return h,(x,y,z),r
    return None

def local6(terms,p):
    krs = []
    for h in range(3):
        v = [[a*b%p for a in t[(h+1)%3] for b in t[(h+2)%3]] for t in terms]
        krs.append(len(rr(v,256,p)[1]))
    cs = [circuits([t[h] for t in terms],p) for h in range(3)]
    hard = simultaneous(cs,6)
    hist = [[sum(bin(w).count("1")==j for w in c) for j in range(3,7)] for c in cs]
    repaired = []
    for w in hard:
        S = [j for j in range(len(terms)) if w & (1<<j)]
        cert = koszul(terms,S,p)
        repaired.append((len(S),0 if cert is None else cert[2]))
    return krs,hist,hard,repaired

# END PRODUCTION
class CheckError(ValueError):
    pass


def eq(x, y):
    if x != y:
        raise CheckError((x, y))


def vec(n, i):
    return [int(k == i) for k in range(n)]


def probes(g):
    rr, null, prod = g["rr"], g["null"], g["prod"]
    eq(g["zones"](2),[(0,), (0,1), (0,2), (1,), (1,3), (2,), (2,3), (3,)])
    seed = g["seed49"]()
    eq(len(seed),49)
    totals = {}
    for term in seed:
        a,b,c = [[(i,x) for i,x in enumerate(f) if x] for f in term]
        for (i,u),(j,v),(k,w) in itertools.product(a,b,c):
            totals[i,j,k] = totals.get((i,j,k),0) + u*v*w
    eq({idx:v for idx,v in totals.items() if v}, {(4*i+j,4*j+k,4*k+i):1 for i,j,k in itertools.product(range(4),repeat=3)})
    T = g["standard"]("dps48",3)
    eq((len(T),len(T[0]),len(T[0][0])),(48,3,16))
    eq(T[0][0][:4],[2,1,1,1])
    eq(g["standard"]("at47",2)[0][0],vec(16,2))
    for p in (3,5):
        units = 1+(1<<5)
        for u,v in itertools.product(range(p),repeat=2):
            f = u+(v<<5)
            for x,y in itertools.product(range(p),repeat=2):
                eq(g["plusword"](f,x+(y<<5),p,units),(u+x)%p+(((v+y)%p)<<5))
            if f:
                inv = pow(u or v,p-2,p)
                eq(g["ray"](f,p,units),(u*inv%p)+((v*inv%p)<<5))
        cols = [[1,0,0],[0,1,0],[0,0,1],[1,1,1],[1,2,0],[2,1,2],[1,2,1]]
        legit = set()
        for k in range(1,7):
            for S in itertools.combinations(range(len(cols)),k):
                m = sum(1<<i for i in S)
                if all(m&t != t for t in legit) and len(rr([cols[i] for i in S],3,p)[1]) < k:
                    legit.add(m)
        eq(set(g["circuits"](cols,p)),legit)
        eq(g["circuits"]([[1,0],[1,0]],p),[3])
        eq(g["circuits"]([vec(5,i) for i in range(5)]+[[1]*5],p),[63])
        pp = g["standard"]("dps48",p)
        patch = [v for i,v in enumerate(pp) if (2166622216>>i)&1]
        rk,hh,hard,kos = g["local6"](patch,p)
        eq(rk,[6,6,6])
        pair = [(vec(16,j),vec(16,0),vec(16,j)) for j in range(2)]
        eq(g["local6"](pair,p)[0],[2,2,2])
        eq((hard,kos),([63],[(6,12)]))
        eq(g["simultaneous"]([[1,4],[2],[8,1]],2),[3])
        # One elementary 3x3x3 diagonal tensor; a third independent term raises Koszul rank to six.
        diag = [(vec(16,i),)*3 for i in range(3)]
        eq(g["koszul"](diag,[0,1,2],p),(0,(0,1,2),6))
    # Actual x*y multiplication of two 2x2 matrices, in trace coordinates.
    small = [(vec(4,2*i+j),vec(4,2*j+k),vec(4,2*k+i)) for i,j,k in itertools.product(range(2),repeat=3)]
    zz = g["zones"](2)
    for x,y in [(0,0),(1,1),(0,2),(0,3),(2,3)]:
        eq(g["atlas"](small,2,3,[(x,)],[(y,)]),(0,1,0,0) if x%2==y//2 else (1,0,0,0))
    eq(g["atlas"](small,2,3,[(0,2)],[(0,1)]),(0,0,0,0))
    eq(g["atlas"](small,2,3,[(0,1)],[(0,2)]),(0,2//2,1,0))
    for p in (2, 3, 5):
        rows = [[0, 2, 3, 1], [1, 2, 0, 3], [0, 1, 1, 1]]
        a, pv = rr(rows, 4, p)
        eq(len(pv), 3)
        if p != 2:
            eq(rr([[2,0]], 2,p), ([[1,0]], [0]))
        eq([[v[i] for i in pv] for v in a], [vec(3, i) for i in range(3)])
        ker = null(rows, 4, p)
        eq(len(ker), 1)
        eq(any(ker[0]), True)
        eq(all(sum(x*y for x, y in zip(u, v)) % p == 0 for u in rows for v in ker), True)
        eq(rr([], 2, p), ([], []))
        eq(null([[0, 0]], 2, p), [[1, 0], [0, 1]])
        for i, j in itertools.product(range(4), repeat=2):
            eq(prod(vec(4, i), vec(4, j), 2), vec(4, (i//2)*2+j%2) if i%2 == j//2 else [0]*4)
        for n, rs, v, le, lf in [(4,(2,1),1,0,4), (4, (1, 2), 1, 0, 4), (4, (1, 1), 1, 4, 4), (3, (), 1, 3, 3), (2, (2,), 0, 0, 0)]:
            E, F = g["atoms"](n, rs, v, le, lf)
            eq((len(E), len(F)), (len(rs)+le, len(rs)+lf))
            eq(g["verify_restriction"](E, F, rs, n, p), True)
            d, w, via = g["derived"](E, F, n, p)
            eq((d, via), (sum(rs), sum(rs)))
            eq(w, sum(rs) + v)
            if rs:
                eq(g["verify_restriction"](E, F, (0,)*len(rs), n, p), False)
            eq(g["verify_restriction"](E+[[0]*(n*n)], F, rs, n, p), False)
        # Non-symmetric hand calculation: swapped block orientations change the answer.
        a = [0, 1, 0, 0]
        b = [0, 0, 1, 0]
        eq(g["derived"]([a], [a, b], 2, p), (1, 2, 1))
        ts = [(vec(4,0), vec(4,0), vec(4,0)), ([1,0,0,1], vec(4,1), vec(4,1)),
              (vec(4,2), vec(4,2), vec(4,2)), (vec(4,3), vec(4,2), vec(4,3))]
        eq(g["cut"](ts, [2,3], [], [0,1], 2, p), (3,4,2,2,5))
        eq(g["cut"](ts, [0,2], [3], [1], 2, p), (2,3,1,1,4))
        eq(g["cut"](ts, [2], [0], [1,3], 2, p), (3,3,1,2,None))
        eq(g["cut"](ts, [1], [3], [0,2], 2, p), (3,3,2,2,4))
        eq(g["cut"](ts, [1], [0,2], [3], 2, p), (3,2,1,1,3))
    for n in (2, 3, 4):
        got = set(g["profiles"](n))
        expect = set()
        for k in range(n+1):
            for rs in itertools.product(range(1, n+1), repeat=k):
                for v in range(n-sum(rs)+1):
                    for x in range(n*(n-sum(rs)-v)+1):
                        for y in range(n*v+1):
                            expect.add((rs, x, y))
        eq(got, expect)
    for e, f, s, t, m in [(8,4,0,1,2),(9,6,0,2,1),(4,5,2,1,4),(0,0,0,0,0)]:
        ceil4 = lambda x: len(range(0, x, 4))
        eq(g["budget"](4,e,f,s,t,m), m+ceil4(e-s)+ceil4(f-t))


def full(g):
    # Representative passing the old one-block screens in all slots but failing the new cut.
    n = 4
    e = [vec(16,i) for i in range(16)]
    def diag(z):
        return [int(i == j and i < z) for i in range(4) for j in range(4)]
    terms = [(diag(3), e[0], e[0]), (diag(2), e[1], e[1])]
    for j in range(45):
        # Fill the complementary slots with a full basis and invertible matrices.
        a = e[j] if j < 16 else diag(4)
        small = e[2+j%14] if j < 36 else [int(i == k and i > 0) for i in range(4) for k in range(4)]
        large = e[j%16] if j < 16 else diag(4)
        terms.append((a,small,large) if j < 22 else (a,large,small))
    samples = []
    for p in (2,3,5):
        counts = []
        for h in range(3):
            cols = [x[h] for x in terms]
            eq(len(g["rr"](cols,16,p)[1]), 16)
            counts.append(sum(len(g["rr"]([u[i:i+4] for i in range(0,16,4)],4,p)[1]) for u in cols)-64)
        out = g["cut"](terms,range(2,24),range(24,47),[0,1],4,p)
        eq(min(counts) >= 4, True)
        eq(out[2:], (2,2,5))
        samples.append((p, counts, out))
    totals = []
    for n in (2, 3, 4):
        rows = list(g["profiles"](n))
        for rs, x, y in rows:
            k = len(rs)
            E, F = g["atoms"](n,rs,(y+n-1)//n,x,y)
            eq((len(E),len(F)),(k+x,k+y))
            for p in (2,3,5):
                eq(g["verify_restriction"](E,F,rs,n,p), True)
                d, w, via = g["derived"](E,F,n,p)
                eq((d,via),(sum(rs),sum(rs)))
        totals.append(len(rows))
    # Independently active dimension penalties: mass 3 passes the bare <=4 test.
    terms = [(diag(2),e[0],e[0]), (diag(1),e[1],e[1])]
    for j in range(45):
        ix = j if j < 22 else j-22
        small = e[6+ix] if ix < 10 else [int(i == k and i >= 2) for i in range(4) for k in range(4)]
        large = e[ix] if ix < 6 else diag(4)
        a = e[j] if j < 16 else diag(4)
        terms.append((a,small,large) if j < 22 else (a,large,small))
    for p in (2,3,5):
        counts = []
        for h in range(3):
            cols = [x[h] for x in terms]
            eq(len(g["rr"](cols,16,p)[1]), 16)
            counts.append(sum(len(g["rr"]([u[i:i+4] for i in range(0,16,4)],4,p)[1]) for u in cols)-64)
        eq(min(counts) >= 4, True)
        out = g["cut"](terms,range(2,24),range(24,47),[0,1],4,p)
        eq(out,(6,6,2,2,5))
        samples.append((p,counts,out))
    grid = g["zones"](4)
    eq(len(grid),104)
    stats = []
    seed = g["seed49"]()
    for p in (2,3,5):
        v = g["atlas"](seed,4,p,grid,grid)
        eq(v[-1],0)
        stats.append(v)
    AT = g["standard"]("at47",2)
    fieldstats = [g["atlas"](AT,4,2,grid,grid)]
    dps_result = []
    for p in (0,2,3,5):
        T = AT if p == 2 else g["standard"]("dps48",p)
        # Verify all 4096 original entries independently of a split or local test.
        accum = [0]*4096
        for t in T:
            a,b,c = [[(i,x) for i,x in enumerate(f) if x] for f in t]
            for (i,x),(j,y),(k,z) in itertools.product(a,b,c):
                accum[i*256+j*16+k] += x*y*z
        target = {(4*i+j)*256+(4*j+k)*16+4*k+i for i,j,k in itertools.product(range(4),repeat=3)}
        if not p:
            eq(all(v==512*int(i in target) for i,v in enumerate(accum)),True)
            continue
        eq(all(v%p==int(i in target) for i,v in enumerate(accum)),True)
        if p == 2:
            continue
        fieldstats.append(g["atlas"](T,4,p,grid,grid))
        ranks,hist,hard,certs = g["local6"](T,p)
        eq(ranks,[48]*3)
        eq(len(hard),32)
        eq(certs,[(6,12)]*32)
        dps_result.append((p,hist,len(hard)))
    eq(all(x[3] == 0 for x in fieldstats),True)
    return totals, samples, stats, fieldstats, dps_result

MUTATIONS = [
    ("if a[i][j]), None)", "if a[i][j] == 1), None)"),
    ("p - 2, p)", "0, p)"),
    ("u - d * v", "u + d * v"),
    ("piv.append(j)", "piv.append(h)"),
    ("if i != h and a[i][j]:", "if i > h and a[i][j]:"),
    ("return a[:h], piv", "return a[:h], sorted(set(piv) | {0})"),
    ("if j in piv:", "if j not in piv:"),
    ("v[j] = 1", "v[j] = 0"),
    ("-row[j] % p", "row[j] % p"),
    ("b[i*n+h] * c[h*n+j]", "b[h*n+i] * c[h*n+j]"),
    ("range(n)) for i in range(n) for j in range(n)]", "range(n-1)) for i in range(n) for j in range(n)]"),
    ("prod(b, c, n)[i*n:i*n+n]", "prod(c, b, n)[i*n:i*n+n]"),
    ("b[i*n:i*n+n] for b in E", "b[i::n] for b in E"),
    ("c[i*n+j] for c in F", "c[j*n+i] for c in F"),
    ("dimsum - len(K)", "dimsum"),
    ("return d, w, via", "return w, d, via"),
    ("(e - s + n - 1)", "(e - s + n)"),
    ("(f - t + n - 1)", "(f - s + n - 1)"),
    ("return mass + left + right", "return max(mass, left + right)"),
    ("terms[j][1] for j in L", "terms[j][2] for j in L"),
    ("terms[j][2] for j in R", "terms[j][1] for j in R"),
    ("ev(terms[j][1], b)", "ev(terms[j][2], b)"),
    ("ev(terms[j][2], c)", "ev(terms[j][1], c)"),
    ("if min(s, t) != len(S):", "if max(s, t) != len(S):"),
    ("sum(len(rr([terms[j][0]", "sum(len(rr([terms[j][1]"),
    ("mass = sum(len(rr([terms", "mass = 1 + sum(len(rr([terms"),
    ("w = sig + v", "w = sig"),
    ("start += z", "start += 1"),
    ("b[h*n+start+h] = 1", "b[(start+h)*n+h] = 1"),
    ("c[(start+h)*n+h] = 1", "c[h*n+start+h] = 1"),
    ("range(sig, w) for j", "range(0, v) for j"),
    ("E + lc[:le], F + rc[:lf]", "E + lc[:lf], F + rc[:le]"),
    ("for k in range(n+1):", "for k in range(n):"),
    ("k0 = n - sum(rs)", "k0 = n - max(rs, default=0) - 1"),
    ("for a in range(n*k0+1):", "for a in range(n*k0):"),
    ("if budget(n, k+a, k+b, k, k, sum(rs)) <= n:", "if budget(n, k+a, k+b, k, k, sum(rs)) < n:"),
    ("i == j and i < len(ranks)", "i <= j and i < len(ranks)"),
    ("int(u == v and u < z)", "int(u == v and u <= z)"),
    ("or len(rr(F, n*n, p)[1]) != len(F)", "and len(rr(F, n*n, p)[1]) != len(F)"),
    ("at = 4*c+r if h == 2 else 4*r+c", "at = 4*r+c"),
    ("if x*y > 0 else -1", "if x*y >= -16 else -1"),
    ("r,c = 2*i+k,2*j+l", "r,c = 2*i+l,2*j+k"),
    ("for mask in range(1,1<<n):", "for mask in range(1,(1<<n)-1):"),
    ("tuple(j*n+i for j", "tuple(i*n+j for j"),
    ("left,right = tab(U,1),tab(V,2)", "left,right = tab(U,2),tab(V,1)"),
    ("joint = m & q", "joint = m | q"),
    ("{j%n for j in u} & {i//n for i in v}", "{j//n for j in u} & {i//n for i in v}"),
    ("int(bool(k) and z == n)", "int(bool(k) and z < n)"),
    ("(int(v,16)>>i)&1", "(int(v,16)>>(15-i))&1"),
    ("coeff[ord(c)-65]*inv % p", "coeff[ord(c)-65] % p"),
    ("(16-p)*units", "(15-p)*units"),
    ("z-(hi>>4)*p", "z-(hi>>4)"),
    ("(x & -x).bit_length()", "x.bit_length()"),
    ("if inv == 2:\n        return xx", "if inv == 2:\n        return x"),
    ("if inv == 3:\n        return plusword(xx,x,p,units)", "if inv == 3:\n        return xx"),
    ("for k in range(j+1,n):", "for k in range(j+1,n-1):"),
    ("if (seen & m) == 0:", "if (seen & m) != 0:"),
    ("if not (t & m):", "if t == m:"),
    ("if not t:\n            minimal.add(m)", "if t:\n            minimal.add(m)"),
    ("if bin(x|y).count(\"1\") <= limit", "if bin(x|y).count(\"1\") < limit"),
    ("for family in cs:", "for family in cs[:1]:"),
    ("zero+C[i]+minus(B[i])", "zero+zero+minus(B[i])"),
    ("minus(C[i])+zero+A[i]", "minus(C[i])+zero+zero"),
    ("B[i]+minus(A[i])+zero", "B[i]+zero+zero"),
    ("a*b%p for a in t[(h+1)%3] for b in t[(h+2)%3]", "a*b%p for a in t[(h+1)%3] for b in t[(h+1)%3]"),
    ("hard = simultaneous(cs,6)", "hard = simultaneous(cs,5)"),
    ("0 if cert is None else cert[2]", "0 if cert is None else cert[0]"),
]

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw = Path(__file__).read_bytes()
    src = raw.decode("utf-8").split("# END PRODUCTION")[0]
    if b"\r" in raw or max(map(len,raw.splitlines())) > 240 or raw.startswith(b"\xef\xbb\xbf"):
        raise CheckError("source hygiene")
    for node in ast.walk(ast.parse(raw)):
        if isinstance(node, ast.Assert) or isinstance(node, ast.Constant) and type(node.value) is float:
            raise CheckError("optimized or floating path")
    probes(globals())
    totals, samples, stats, fieldstats, dps = full(globals())
    for i, (old, new) in enumerate(MUTATIONS):
        if src.count(old) != 1:
            raise CheckError(("nonunique",i,old,src.count(old)))
        alt = {}
        exec(compile(src.replace(old,new), "<mutant>", "exec"), alt)
        try:
            probes(alt)
        except CheckError:
            continue
        raise CheckError(("survived", i, old))
    print("Exact local dimension profiles n=2,3,4:",totals,"fields=2,3,5")
    for item in samples:
        print("47-term negative support (p, three excesses, isolated cut):", item)
    print("Exact Strassen-square coordinate rectangles (empty, nonempty isolated, tight, violations):", stats)
    print("Coordinate cuts on AT47/F2 and DPS48/F3,F5:",fieldstats)
    print("DPS circuits of size 3..6 and rank-12 Koszul patches:",dps)
    print("Unique live production mutations killed:",len(MUTATIONS))
    print("No new 47-term decomposition certified.")


if __name__ == "__main__":
    main()

