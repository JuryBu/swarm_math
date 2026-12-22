import ast
import json
import math
import sys
from pathlib import Path


class CheckError(RuntimeError):
    pass


def need(x):
    if not x:
        raise CheckError("semantic check")


# CORE
def jet(q, d, p, g):
    # Monomial keys pack exponents; omitted z recovers exact weight.
    need(p > 2*d and all(p % i for i in range(2, math.isqrt(p)+1)))
    need(((2*d-1)*g*g+6*g-3) % p == 0)
    den = (2-2*d)*g-3
    need(den % p != 0)
    lam = 3*(g-1)*pow(den % p, p-2, p) % p
    T, P, F = [{} for _ in range(d+1)], [{} for _ in range(d+1)], {}
    for n in range(1, 2*d-1):
        row = {0: 3} if n == 1 else {}
        for i in range(max(1, n-d), min(d, n-1)+1):
            j = n-i
            for a, b, c in ((P[i], P[j], n-1), (T[i], P[j], 6), (T[i], T[j], -3)):
                for u, x in a.items():
                    for v, y in b.items():
                        row[u+v] = row.get(u+v, 0) + c*x*y
        if n > d:
            F[n] = {k: x % p for k, x in row.items() if x % p}
            continue
        if n in (d-1, d):
            f = lam if n == d-1 else g
            den = (2*n-1)*f+3
            need(den % p != 0)
            T[n] = {k: x*pow(den % p, p-2, p) % p for k, x in row.items() if x % p}
            P[n] = {k: f*x % p for k, x in T[n].items() if f*x % p}
        else:
            if n >= q:
                u = 1 << (8*(n-q))
                T[n] = {u: 1}
                row[u] = row.get(u, 0)-3
            P[n] = {k: x*pow(2*n-1, p-2, p) % p for k, x in row.items() if x % p}
    return T, P, F


def monomials(q, d, W):
    bands = [[] for _ in range(W+1)]
    bands[0] = [0]
    for n in range(q, d-1):
        u = 1 << (8*(n-q))
        for w in range(n, W+1):
            bands[w].extend(m+u for m in bands[w-n])
    return bands


def reduce_slots(x, mask, rep, p):
    # Each 64-bit lane is <2^32; reciprocal quotient may miss by one.
    t = ((x*(4294967296//p)) >> 32) & mask
    a = x-t*p
    b = (a+rep*(4294967296-p)) >> 32
    return a-p*(b & rep)


def echelon(rows, cols, p):
    # Row operations in parallel 64-bit coefficient lanes, streaming.
    piv = {}
    rep = ((1 << (64*cols))-1)//((1 << 64)-1)
    mask = rep*4294967295
    for a in rows:
        while a:
            j = (a.bit_length()-1)//64
            c = (a >> (64*j)) % p
            a &= (1 << (64*j))-1
            if not c:
                continue
            if j not in piv:
                v = reduce_slots(a, mask, rep, p)
                piv[j] = reduce_slots(v*pow(c, p-2, p), mask, rep, p)
                break
            a += (p-c)*piv[j]
    return piv


def relations(F, w, bands, coords, mask, rep, p):
    for n, eq in F.items():
        if n > w:
            continue
        need(len(eq)*p*p < 4294967296)
        for m in bands[w-n]:
            a = sum(coords[m+t]*c for t, c in eq.items())
            yield reduce_slots(a, mask, rep, p)


def rank_slice(q, d, p, g, W):
    need(W < 256*q)
    F = jet(q, d, p, g)[2]
    bands = monomials(q, d, W)
    coords, old, total, k = {}, 0, 0, 0
    for w in range(W+1):
        new = bands[w]
        total += len(new)
        cols = old+len(new)
        # Old original columns are expressed in a common quotient basis.
        need((cols+1)*p*p+p < (1 << 32))
        need(cols*p*p < (1 << 32))
        unit = {m: 1 << (64*(old+j)) for j, m in enumerate(new)}
        coords.update(unit)
        rep = ((1 << (64*cols))-1)//((1 << 64)-1)
        mask = rep*4294967295
        piv = echelon(relations(F, w, bands, coords, mask, rep, p), cols, p)
        k = cols-len(piv)
        if not k:
            return [w, total, cols, len(piv), old, 0]
        if not piv:
            old = cols
            continue
        free, img = 0, []
        rr = ((1 << (64*k))-1)//((1 << 64)-1)
        mm = rr*4294967295
        for j in range(cols):
            if j not in piv:
                img.append(1 << (64*free))
                free += 1
            else:
                raw = piv[j].to_bytes(8*j, "little")
                x = sum((p-raw[h])*img[h//8] for h in range(0,len(raw),8) if raw[h])
                if p > 255:
                    x = sum((p-int.from_bytes(raw[h:h+2],"little"))*img[h//8] for h in range(0,len(raw),8) if raw[h:h+2] != b"\x00\x00")
                img.append(reduce_slots(x, mm, rr, p))
        cache = {}
        if any(j < old for j in piv):
            for m, a in coords.items():
                if m in unit:
                    continue
                if a not in cache:
                    raw = a.to_bytes(8*old,"little")
                    x = sum(raw[h]*img[h//8] for h in range(0,len(raw),8) if raw[h])
                    if p > 255:
                        x = sum(int.from_bytes(raw[h:h+2],"little")*img[h//8] for h in range(0,len(raw),8) if raw[h:h+2] != b"\x00\x00")
                    cache[a] = reduce_slots(x, mm, rr, p)
                coords[m] = cache[a]
        for j, m in enumerate(new):
            coords[m] = img[old+j]
        old = k
    return [W, total, cols, len(piv), cols-len(new), k]

def rawjet(t, N, mod):
    # Direct odd-denominator solution of the prescribed slice at z=1.
    need(mod >= 4 and mod & (mod-1) == 0)
    p = [-1]+[0]*N
    for n in range(1, N+1):
        rhs = 3*(n == 1)-3*t[n]
        for i in range(1, n):
            j = n-i
            rhs += (n-1)*p[i]*p[j]+6*t[i]*p[j]-3*t[i]*t[j]
        den = 2*n-1
        p[n] = rhs*pow(den, mod//2-1, mod) % mod
    return p


def response(t, C, n):
    # Evaluate C+T-2Z in the independent-source identity modulo four.
    z = 0
    for i in range(n+1):
        j = n-i
        z += t[i]*((j+1)*C[j]+(j == 0))+(C[i]+t[i])*(j+1)*t[j]
    return (C[n]+t[n]-2*z) % 4


def cubic(a, b, c):
    return 36-18*a+6*b-3*c-48*a*a-18*a*b+24*a**3


def odd_limit(q):
    e = 0
    n = q+1
    while not n % 2:
        e += 1
        n >>= 1
    return max(4, min(6, 2+e))


def half_form(q, s, a):
    # F2[alpha]/(alpha^2+alpha+1): a stored in a two-bit coefficient.
    e = q+(q % 2)
    a2 = (0, 1, 3, 2)[a]
    R = {}
    for i, c in ((s, int(s != 0)), (e, a), (2*e, a2)):
        R[i] = R.get(i, 0) ^ c
    return {i:c for i,c in R.items() if c}
def second_response(j):
    A, H = [], []
    C = [0,3,3]
    for k in range(3):
        n = j+k
        rhs = -3 if k == 0 else 6*C[k]+2*(n-1)*sum(C[i]*A[k-i] for i in range(1,k+1))
        A.append((rhs*pow(2*n-1,3,8)) % 8)
        n = 2*j+k
        coef = 2*sum(C[i]*H[k-i] for i in range(1,k+1))+sum(A[i]*A[k-i] for i in range(k+1))
        row = (n-1)*coef+6*A[k]-3*(k == 0)
        H.append((row*pow(2*n-1,3,8)) % 8)
    return H


def debottom_rhs(S, B, n):
    mixed = sum(S[i]*B[n-i] for i in range(n+1))
    square = sum(B[i]*(n-i+1)*B[n-i] for i in range(n+1))
    return 2*((n+2)*mixed+square+B[n])


# END CORE

def test_points():
    q, d, p, g = 2, 6, 257, 39
    T, P, F = jet(q, d, p, g)
    def val(poly, x):
        return sum(c*math.prod(pow(t,(u >> (8*j)) & 255,p) for j,t in enumerate(x)) for u,c in poly.items()) % p
    for x in ((1,2,3),(3,11,73),(249,0,71),(0,0,0)):
        t = [val(f,x) for f in T]
        y = [-1]+[val(f,x) for f in P[1:]]
        for n in range(1,2*d+1):
            rhs = sum((1-n)*y[i]*y[n-i]-6*t[i]*y[n-i]+3*t[i]*t[n-i] for i in range(max(0,n-d),min(d,n)+1))
            rhs += (y[n]-3*t[n] if n <= d else 0)-3*(n == 1)
            need((rhs+(val(F[n],x) if n in F else 0)) % p == 0)
    for W in (8,17,25):
        bands = monomials(q,d,W)
        keys = [m for b in bands for m in b]
        want = {i+(j<<8)+(k<<16) for i in range(W//2+1) for j in range(W//3+1) for k in range(W//4+1) if 2*i+3*j+4*k <= W}
        need(set(keys) == want and len(keys) == len(want))
        rows = []
        index = {m:i for i,m in enumerate(keys)}
        for n,poly in F.items():
            for band in bands[:max(0,W-n+1)]:
                for m in band:
                    row = [0]*len(keys)
                    for u,c in poly.items():
                        row[index[m+u]] = c
                    rows.append(row)
        rr0 = ((1 << (64*len(keys)))-1)//((1 << 64)-1)
        coord = {m:1 << (64*j) for j,m in enumerate(keys)}
        got_rows = []
        for w in range(W+1):
            got_rows.extend(relations(F,w,bands,coord,rr0*4294967295,rr0,p))
        encoded = [sum(v << (64*j) for j,v in enumerate(row)) for row in rows]
        need(sorted(got_rows) == sorted(encoded))
        base = {}
        for row in rows:
            for j in range(len(row)):
                if row[j] % p == 0:
                    continue
                if j not in base:
                    inv = pow(row[j],p-2,p)
                    base[j] = [v*inv % p for v in row]
                    break
                h = row[j]
                row = [(v-h*b) % p for v,b in zip(row,base[j])]
        rr = rank_slice(q,d,p,g,W)
        need(rr[0] == W and rr[1] == len(want) and rr[-1] == len(keys)-len(base))
    for p in (101,127,257):
        rr = 1+(1<<64)+(1<<128)+(1<<192)
        vals = [0,p,999*p+1,4294967294]
        raw = sum(x << (64*i) for i,x in enumerate(vals))
        need(reduce_slots(raw,rr*4294967295,rr,p) == sum((x%p) << (64*i) for i,x in enumerate(vals)))


def test_jets():
    N = 22
    C = rawjet([0]*(N+1), N, 256)
    for a,b,c in ((2,4,6),(1,0,0),(0,0,2),(0,7,8),(7,6,-3)):
        t = [0,a,b,c]+[i*(i+1)//2+3 for i in range(4,N+1)]
        z = rawjet(t,N,256)
        need((5*z[3]-cubic(a,b,c)) % 256 == 0)
        for n in range(1,N+1):
            need(z[n] % 4 == response(t,C,n))
            coeff = sum((1-n)*z[i]*z[n-i]-6*t[i]*z[n-i]+3*t[i]*t[n-i] for i in range(n+1))
            need((coeff+z[n]-3*t[n]-3*(n == 1)) % 256 == 0)
    for q in (4,5,8,9):
        N = 2*q+2
        B = [0]+[2*(2*i+1) if i < q else 0 for i in range(1,N+1)]
        Y = [0 if i < q else 7*i-17 for i in range(N+1)]
        T = [a+b for a,b in zip(B,Y)]
        P = rawjet(T,N,256)
        S = [v-b for v,b in zip(P,B)]
        for n in range(1,N+1):
            raw = sum((1-n)*S[i]*S[n-i]-6*Y[i]*S[n-i]+3*Y[i]*Y[n-i] for i in range(n+1))+S[n]-3*Y[n]-3*(n == 1)
            need((raw-debottom_rhs(S,B,n)) % 256 == 0)
        rows = []
        for bt in ([0]*(N+1),B):
            def take(pairs):
                t = bt.copy()
                for j,c in pairs:
                    t[j] += c
                return rawjet(t,N,256)
            C0 = take([])
            pos = take([(q,1)])
            neg = take([(q,-1)])
            adj = take([(q+1,1)])
            both = take([(q,1),(q+1,1)])
            rows.append((C0,[(x-y)//2 for x,y in zip(pos,neg)],[(x+y-2*c)//2 for x,y,c in zip(pos,neg,C0)],[w-x-y+c for w,x,y,c in zip(both,pos,adj,C0)]))
        z,v = rows
        for n in range(1,N+1):
            need((v[0][n]-B[n]-z[0][n]) % 4 == 0)
            need((v[1][n]-z[1][n]) % (4 if n%2 else 8) == 0)
            need((v[2][n]-z[2][n]) % 8 == (v[3][n]-z[3][n]) % 8 == 0)
    for j in range(4,12):
        h = second_response(j)
        N = 2*j+2
        t = [0]*(N+1)
        zero = rawjet(t,N,256)
        t[j] = 1
        plus = rawjet(t,N,256)
        t[j] = -1
        minus = rawjet(t,N,256)
        for k in range(3):
            n = 2*j+k
            need((plus[n]+minus[n]-2*zero[n]-2*h[k]) % 16 == 0)
        need(h[2] == 0)
    for e in range(1,9):
        for odd in (1,3,5):
            q = (odd << e)-1
            if q >= 3:
                need(odd_limit(q) == (4 if e <= 2 else 5 if e == 3 else 6))


def test_half():
    for q in range(3,9):
        d = 2*q+2
        s = 1 << (d.bit_length()-1)
        for pos in (False, True):
            low = 0 if pos else s
            expected = set()
            for a in (0,1):
                z = half_form(q,low,a)
                expected.add(sum(1 << j for j,v in z.items() if v))
            actual = set()
            for w in range(1 << (d-q+1)):
                R = w << q
                K = 0
                for j in range(0,d+1,2):
                    if (R >> j) & 1:
                        K ^= R << j
                H = K & ((1 << (d+1))-1)
                H2 = sum(1 << (2*j) for j in range(d+1) if (H >> j) & 1)
                if (H ^ H2 ^ K) == (0 if pos else 1 << (2*s)):
                    actual.add(R)
            if pos:
                # Pure odd faces satisfy K=0 too; the deep continuation has a high even term.
                actual = {R for R in actual if any((R >> j) & 1 for j in range(0,d+1,2))}
                expected.discard(0)
            need(expected == actual)
        z = half_form(q,0,2)
        e = q+(q % 2)
        need(z.get(e) == 2 and z.get(2*e) == 3)

MUT = {
    "debottom_rhs": [["(n+2)*mixed","(n+1)*mixed"],["mixed+square+B[n]","mixed+square-B[n]"]],
    "second_response": [["row = (n-1)*coef+6*A[k]","row = (n-1)*coef+4*A[k]"],["A.append((rhs*pow(2*n-1,3,8)) % 8)","A.append(rhs % 8)"]],
    "jet": [["(T[i], T[j], -3)","(T[i], T[j], -2)"],["row = {0: 3}","row = {0: 4}"]],
    "monomials": [["for n in range(q, d-1):","for n in range(q, d-2):"],["bands[0] = [0]","bands[0] = []"]],
    "reduce_slots": [["a = x-t*p","a = x-t*(p-1)"],["return a-p*(b & rep)","return a"]],
    "echelon": [["a += (p-c)*piv[j]","a += c*piv[j]"],["for a in rows:","for a in list(rows)[1:]:"]],
    "relations": [["for m in bands[w-n]:","for m in bands[w-n][1:]:"],["coords[m+t]*c","coords[m+t]*(c+1)"]],
    "rank_slice": [["total += len(new)","total += len(new)+1"],["coords[m] = img[old+j]","coords[m] = 0"]],
    "rawjet": [["rhs = 3*(n == 1)-3*t[n]","rhs = 3*(n == 1)-t[n]"],["rhs += (n-1)*p[i]*p[j]","rhs += n*p[i]*p[j]"]],
    "response": [["(C[i]+t[i])*(j+1)*t[j]","C[i]*(j+1)*t[j]"],["return (C[n]+t[n]-2*z) % 4","return (C[n]+t[n]) % 4"]],
    "cubic": [["-18*a*b+24*a**3","-16*a*b+24*a**3"],["-3*c-48*a*a","+3*c-48*a*a"]],
    "odd_limit": [["max(4, min(6, 2+e))","max(4, min(5, 2+e))"],["    n = q+1","    n = q-1"]],
    "half_form": [["e = q+(q % 2)","e = q-(q % 2)"],["a2 = (0, 1, 3, 2)[a]","a2 = a"]],
}

def test_mutations(src):
    core = src.split("# CORE\n",1)[1].split("# END CORE\n",1)[0]
    code = ast.parse(core)
    fs = {a.name:a for a in ast.walk(code) if isinstance(a,ast.FunctionDef)}
    need(set(fs) == set(MUT))
    results = 0
    for name, pairs in MUT.items():
        piece = ast.get_source_segment(core,fs[name])
        for a,b in pairs:
            need(core.count(a) == 1 and piece.count(a) == 1)
            env = dict(globals())
            exec(compile(core.replace(a,b),"<mutant>","exec"),env)
            t = ("test_jets" if name in ("rawjet","response","cubic","odd_limit","second_response","debottom_rhs") else "test_half" if name == "half_form" else "test_points")
            exec(compile(ast.get_source_segment(src,next(x for x in ast.parse(src).body if getattr(x,"name","") == t)),"<tests>","exec"),env)
            try:
                env[t]()
            except CheckError:
                results += 1
            else:
                raise CheckError("survivor "+name+": "+a)
    return results


TABLE = [
    [2,257,[39,124],25,185,17,1],
    [3,101,[48,93],25,158,22,5],
    [4,251,[5,140],31,249,28,3],
    [5,109,[46,58],37,377,43,6],
    [6,107,[88,102],44,603,60,3],
    [7,113,[94,99],51,921,85,5],
    [8,257,[167,222],58,1359,128,14],
    [9,113,[82,83],66,2109,176,9],
    [10,127,[14,104],74,3164,249,11],
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src = Path(__file__).read_bytes()
    need(src.isascii() and b"\r" not in src and max(map(len,src.splitlines())) <= 240)
    src = src.decode("ascii")
    for a in ast.walk(ast.parse(src)):
        need(not isinstance(a,(ast.Assert,ast.Div)) and getattr(a,"attr","") != "bit_count")
        need(not (isinstance(a,ast.Constant) and isinstance(a.value,float)))
        if isinstance(a,ast.BinOp) and isinstance(a.op,ast.Pow):
            need(not isinstance(a.right,ast.UnaryOp))
    test_points()
    test_jets()
    test_half()
    killed = test_mutations(src)
    records = []
    for q,p,gs,W,full,cols,old in TABLE:
        for g in gs:
            got = rank_slice(q,2*q+2,p,g,W)
            need(got == [W,full,cols,cols,old,0])
            records.append([q,p,g,W,full])
    if sys.argv[1:] == ["--deep"]:
        for g in (17,39):
            got = rank_slice(19,39,127,g,154)
            need(got == [154,65347,3378,3378,3,0])
            records.append([19,127,g,got[0],got[1]])
    elif sys.argv[1:] == ["--q21"]:
        got = rank_slice(21,43,97,18,184)
        need(got[-1] == 0)
        records.append([21,97,18]+got)
    else:
        need(not sys.argv[1:])
    print(json.dumps({"mutations":killed,"rank":records,"status":"verified"},separators=(",",":")))


if __name__ == "__main__":
    main()
