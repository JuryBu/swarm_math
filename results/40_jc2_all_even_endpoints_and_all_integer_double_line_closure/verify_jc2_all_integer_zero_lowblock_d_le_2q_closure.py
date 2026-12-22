import ast
import hashlib
import json
import sys
from fractions import Fraction as F
from math import comb
from pathlib import Path


# === BEGIN PRODUCTION CORE ===
def val(x):
    if not x:
        return None
    a, b = abs(x.numerator), x.denominator
    return (a & -a).bit_length() - (b & -b).bit_length()


def row(n, P, T):
    d = len(T)-1
    s = (P[n]-3*T[n] if n <= d else 0) - 3*int(n == 1)
    for i in range(max(0,n-d), min(d,n)+1):
        j = n-i
        s += (1-n)*P[i]*P[j] - 6*P[i]*T[j] + 3*T[i]*T[j]
    return s


def responses(q, nmax, bits):
    mod = 1 << bits
    # Each P_n is a triple of coefficients in z modulo z^3, T=z*t^q.
    t = [(mod-1,0,0)]
    for n in range(1,nmax+1):
        v = [3*int(n == 1), -3*int(n == q), -3*int(n == 2*q)]
        for i in range(1,n):
            j = n-i
            for k in range(3):
                v[k] += (n-1)*sum(t[i][l]*t[j][k-l] for l in range(k+1))
        if n > q:
            for k in (1,2):
                v[k] += 6*t[n-q][k-1]
        unit = pow(2*n-1, (1 << (bits-1))-1, mod)
        t.append(tuple(a*unit % mod for a in v))
    return t


def edge_switch(values):
    # (index, valuation) for nonzero coefficients. All nonpositive breakpoints.
    pts = {F(0)}
    for i, a in values:
        for j, b in values:
            if i < j and b >= a:
                pts.add(F(a-b,j-i))
    ans = []
    for x in sorted(pts):
        low = min(a+i*x for i,a in values)
        support = tuple(i for i,a in values if a+i*x == low)
        if len(support) > 1:
            ans.append((x,support))
    return ans


def residue(q, d, a, k, p):
    # Shallow compatibility w^2+w+t in F_2^p, p is a binary polynomial modulus.
    s = 1 << ((d-1).bit_length()-1)
    terms = {}
    aa, kk = 0, 0
    for x, which in ((a,0),(k,1)):
        v = sum(((x >> j) & 1) << (2*j) for j in range(x.bit_length()))
        while v.bit_length() >= p.bit_length():
            v ^= p << (v.bit_length()-p.bit_length())
        if which:
            kk = v
        else:
            aa = v
    if d == 2*q:
        indices = ((2*s,1),(2*d,kk),(d,k))
    else:
        # R (not its square) at d=2q+1, q even.
        indices = ((s,1),(2*q,aa),(q,a))
    for j,x in indices:
        terms[j] = terms.get(j,0) ^ x
    return {j:x for j,x in terms.items() if x}


def coeff(i,j):
    if i == j:
        return F(6*(i+1),2*i-1)
    return F(6*(4*i*j+i+j-2),(2*i-1)*(2*j-1))


def endpoint(d,j):
    den = (2*j-1)*(2*d-1)
    return F(6*(-3*(d-j)+2*(j+1)*(2*d-1)),den), F(6*(d-j),den)


def chain(q):
    d, j, v, rows = 2*q, q, F(0), []
    while j % 4 == 0:
        k = (d+j)//2
        a,b = endpoint(d,j)
        low = min(F(val(a)), F(1+2*val(b),2)) + v
        v = (low-val(coeff(k,k)))*F(1,2)
        rows.append((k,v))
        j = k
    a,b = endpoint(d,j)
    final = min(F(val(a)), F(1+2*val(b),2))+v
    return rows, final


def terminal(prev):
    # sigma>0; tag True means a strict lower bound, never a fixed epsilon.
    eodd = min((1+prev,True),(F(2),False))
    center = (2*eodd[0],eodd[1])
    error = (F(7,2),True)
    return min(center,error), (F(5,2)+prev,False)


def weighted(q,d):
    weights = [1]+list(range(1,d+1))+list(range(q,d+1))
    n = len(weights)
    full = n*(2*d-1)+1
    cut = full - sum(k-1 for k in weights)
    dp = [1]+[0]*cut
    for w in weights:
        for j in range(w,cut+1):
            dp[j] += dp[j-w]
    return cut,dp[-1],comb(n+full-1,full)



def odd_shallow_floor(q, d):
    s = 1 << ((d-1).bit_length()-1)
    n = 2*s+2
    # P_i=a_i y_i+e_i. Extra e_(2q) only for supercritical.
    if not (q < s < 2*q):
        return None
    entries = []
    for i in range(n-d, n//2+1):
        j = n-i
        for_index = []
        for h in (i,j):
            if h < q:
                for_index.append((F(1,2), h & (h-1) != 0))
            elif h == 2*q and d > 2*q and not q%2:
                for_index.append((F(1,2),True))
            elif h == s:
                for_index.append((F(1,2),False))
            else:
                for_index.append((F(1),False))
        ei,ej = for_index
        if j == d:
            entries.append((F(5,2),False))  # original top even/odd valuation lower bound, y_d positive
            entries.append((F(3,2)+ei[0],True))
        elif i == j:
            entries.append((F(val(coeff(i,i))),True))  # y_(s+1)>0, omit its forced e^2
        else:
            entries.append((F(1)+ei[0]+ej[0],ei[1] or ej[1]))
            if i >= q:
                entries.append((F(val(coeff(i,j))),False))
                entries.append((F(val(F(6*(j-i),2*i-1)))+ej[0],ej[1]))
            entries.append((F(val(F(6*(i-j),2*j-1)))+ei[0],ei[1]))
    return min(entries)

# === END PRODUCTION CORE ===
class CheckError(RuntimeError):
    pass


def require(x):
    if not x:
        raise CheckError("semantic check")


def test_rows(g):
    v,eq,resp = (g[k] for k in ("val","row","responses"))
    require(v(0) is None and v(F(-12,5)) == 2 and v(F(7,32)) == -5)
    # For q=2, d=5 the next row also contains a cubic, with v2=3.
    a = F(-3,3)
    h = F(-6*3,3*7)
    j3 = (2*5*a+6)*h*F(1,11)
    require(v(j3)==3)
    for q in (4,6,8,10,12,16,32,64):
        nmax = 2*q+2
        P = resp(q,nmax,5)
        require(P[nmax][0] % 4 == (2 if q & (q-1) == 0 else 0))
        require(P[nmax][2] % 8 == 0)
        # At modulus 32 no contribution from z^3 below 3q.
        for z in (0,1,3):
            T = [0]*(nmax+1)
            T[q] = z
            pp = [(a+b*z+c*z*z) % 32 for a,b,c in P]
            for n in range(1,nmax+1):
                require(eq(n,pp,T) % 32 == 0)
        i = q
        for j in (q,q+1,q+2):
            n = i+j
            P0,T0 = [0]*(2*q+1),[0]*(2*q+1)
            for a in {i,j}:
                T0[a],P0[a] = 1,F(-3,2*a-1)
            require(eq(n,P0,T0) == g["coeff"](i,j))
        d = 2*q
        for i in range(q,d):
            a,b = g["endpoint"](d,i)
            for root in (0,7):
                pp,tt = [0]*(d+1),[0]*(d+1)
                pp[i], pp[d] = F(-3,2*i-1), F(-3+root,2*d-1)
                tt[i] = tt[d] = 1
                require(eq(d+i,pp,tt) == a+b*root)


def test_geometry(g):
    require(g["edge_switch"]([(4,1),(5,0),(7,2),(8,2)]) == [(F(-2,3),(5,8))])
    require(g["edge_switch"]([(3,0),(4,0),(5,1)]) == [(-1,(4,5)),(0,(3,4))])
    # Exhaust in F4, polynomial u^2+u+1. Separate the shallow three kappa types.
    sq = [0,1,3,2]
    for q in (4,6,7,8,9,16,32):
        d = 2*q
        s = max(2**i for i in range(d.bit_length()) if 2**i < d)
        for k in range(4):
            got = g['residue'](q,d,0,k,7)
            for i in range(2*d+1):
                w2 = int(i == 2*s) ^ (sq[k] if i == 2*d else 0) ^ (k if i == d else 0)
                require(got.get(i,0) == w2)
            if q % 2 and k:
                require(got.get(2*q) == k)
        if not q % 2:
            for a in range(4):
                got = g["residue"](q,d+1,a,0,7)
                expected = [int(i == (1 << (d.bit_length()-1))) ^ (sq[a] if i == d else 0) ^ (a if i == q else 0) for i in range(d+1)]
                require([got.get(i,0) for i in range(d+1)] == expected)
    for q in (8,16,32,64,256,1024,8192):
        rs,limit = g['chain'](q)
        e = q.bit_length()-1
        require(len(rs)==e-1 and all((j,v)==(2*q-(q>>k),1-F(1,1<<k)) for k,(j,v) in enumerate(rs,1)))
        prev = rs[-1][1]
        floor, target = g['terminal'](prev)
        require(limit == target[0] and floor > target)
        require(floor == min((2+2*prev,True),(F(7,2),True),(4,False)))


    for q in range(3,112):
        for d in (2*q,2*q+1):
            if d == 2*q and not q%2:
                continue
            w = g["odd_shallow_floor"](q,d)
            if q & (q-1):
                require(w is not None and w>(2,False))
            else:
                require(w is None)
    require(g["odd_shallow_floor"](3,6)==(2,True))


def test_size(g):
    for q,d in ((3,3),(3,6),(4,8),(8,16),(32,64)):
        cut, small, full = g["weighted"](q,d)
        w = [1]+list(range(1,d+1))+list(range(q,d+1))
        require(cut == len(w)*2*d-sum(w)+1 and 0<small<full)
        # Euler logarithmic derivative of product (1-x^w)^-1, independent recurrence.
        if d<=8:
            c = [1]
            ksum = [0]+[sum(a for a in w if j%a==0) for j in range(1,cut+1)]
            for n in range(1,cut+1):
                c.append(sum(c[n-j]*ksum[j] for j in range(1,n+1))//n)
            require(small==c[cut])
        L = len(w)*(2*d-1)+1
        require(full==comb(L+len(w)-1,len(w)-1))


MUT = [
    ["geometry","))eurT,]0[ie+)2,3(F((dneppa.seirtne","))eslaF,]0[ie+)2,3(F((dneppa.seirtne"],
    ["geometry","))eurT,)))i,i(ffeoc(lav(F((dneppa.seirtne","))eurT,)0(F((dneppa.seirtne"],
    ["rows",")rotaremun.x(sba","2*)rotaremun.x(sba"],
    ["rows",")(htgnel_tib.)b- & b(","1+)(htgnel_tib.)b- & b("],
    ["rows",")1 == n(tni*3 -",")1 == n(tni*2 -"],
    ["rows","]j[T*]i[P*6 -","]j[T*]i[P*5 -"],
    ["rows",")q == n(tni*3-",")q == n(tni*2-"],
    ["rows","]1-k[]q-n[t*6","]1-k[]q-n[t*4"],
    ["geometry",":a => b dna j < i fi",":a =< b dna j < i fi"],
    ["geometry","))i-j,b-a(F(dda.stp","))1+i-j,b-a(F(dda.stp"],
    ["geometry","))(htgnel_tib.p-)(htgnel_tib.v( << p","))(htgnel_tib.p-)(htgnel_tib.v( << )1 ^ p("],
    ["geometry","))k,d(,)kk,d*2(,)1,s*2((","))k,d(,)k,d*2(,)1,s*2(("],
    ["rows",")1-i*2,)1+i(*6(F",")1-i*2,)2+i(*6(F"],
    ["rows","2-j+i+j*i*4","2+j+i+j*i*4"],
    ["rows",")1-d*2(*)1+j(*2+)j-d(*3-",")1-d*2(*)1+j(*2+)j+d(*3-"],
    ["rows",")ned,)j-d(*6(F",")ned,)j+d(*6(F"],
    ["geometry",":0 == 4 % j elihw",":0 == 8 % j elihw"],
    ["geometry",")))k,k(ffeoc(lav-wol(",")))k,k(ffeoc(lav+wol("],
    ["geometry",")eurT,verp+1(",")eslaF,verp+1("],
    ["geometry",")eurT,)2,7(F( = rorre",")eslaF,)2,7(F( = rorre"],
    ["size",")sthgiew ni k rof 1-k(mus - lluf",")sthgiew ni k rof k(mus - lluf"],
    ["size","]w-j[pd =+ ]j[pd","1+]w-j[pd =+ ]j[pd"],
]

def audit(text):
    raw = text.encode("utf-8")
    require(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and raw.endswith(b"\n") and max(map(len,raw.splitlines()))<=240)
    tree = ast.parse(text,feature_version=(3,9))
    for n in ast.walk(tree):
        require(not isinstance(n,(ast.Assert,ast.Div)) and type(n).__name__!="Match")
        require(not isinstance(n,ast.Constant) or not isinstance(n.value,float))
        require(not isinstance(n,ast.Attribute) or n.attr!="bit_count")
        require(not isinstance(n,ast.BinOp) or not isinstance(n.op,ast.Pow) or not isinstance(n.right,ast.UnaryOp))
    start, end = "# === BEGIN PRODUCTION "+"CORE ===\n", "# === END PRODUCTION "+"CORE ===\n"
    core = text.split(start)[1].split(end)[0]
    funcs = {n.name:(n.lineno,n.end_lineno) for n in ast.walk(ast.parse(core)) if isinstance(n,ast.FunctionDef)}
    extra = {n.name for n in ast.walk(tree) if isinstance(n,ast.FunctionDef)}-set(funcs)
    require(extra=={"test_rows","test_geometry","test_size","audit","require","main"})
    runs = {"rows":test_rows,"geometry":test_geometry,"size":test_size}
    for f in runs.values():
        f(globals())
    hits = dict.fromkeys(funcs,0)
    for group,rev,body in MUT:
        old,new = rev[::-1],body[::-1]
        require(old!=new and text.count(old)==1 and core.count(old)==1)
        rownum = core[:core.index(old)].count("\n")+1
        owner = [name for name,(a,b) in funcs.items() if a<=rownum<=b]
        require(len(owner)==1)
        env = globals().copy()
        exec(compile(core.replace(old,new),"<mutation>","exec"),env)
        try:
            runs[group](env)
        except CheckError:
            hits[owner[0]] += 1
        else:
            raise CheckError("survived: "+old)
    require(len(set(x[1] for x in MUT))==len(MUT) and min(hits.values())>=2)
    return len(funcs),len(MUT)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    counts = audit(Path(__file__).read_bytes().decode("utf-8"))
    rows = [weighted(q,2*q) for q in (3,4,8,16,32)]
    print(json.dumps({"audit":counts,"table":hashlib.sha256(str(rows).encode("ascii")).hexdigest(),"status":"verified"},sort_keys=True,separators=(",",":")))


if __name__ == "__main__":
    main()
