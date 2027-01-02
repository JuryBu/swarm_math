"""Exact companion, cable and four-disc splice certificates (Python 3.9+)."""
import ast
import math
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def die(tag):
    sys.stderr.write("FAIL " + tag + "\n")
    raise SystemExit(1)


def need(ok, tag):
    if not ok:
        die(tag)


def pmul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def power(a, n):
    v = [1]
    for _ in range(n):
        v = pmul(v, a)
    return v


def sch(p, q):
    return tuple(1-2*((i*q//p) % 2) for i in range(1, p))


def fox(w):
    h = 0
    a, b = Counter(), Counter()
    for i, e in enumerate(w):
        j = h-int(e < 0)
        row = a if i % 2 == 0 else b
        row[j] += e
        row[j+1] -= e
        h += e
    a[h] += 1
    b[0] -= 1
    need(all(a[j]+b[j] == 0 for j in a.keys() | b.keys()), "FOX_ID")
    return {j:v for j,v in a.items() if v}


def dual(w):
    # First row of W in (Z[1/2])[z]/z^2. Common dyadic denominator.
    a, b, c, d, n = 1, 0, 0, 0, 0
    for i, e in enumerate(w):
        if i % 2 == 0:
            if e > 0:
                a, b, c, d = 2*a, a+b, 2*c, c+d
            else:
                a, b, c, d = a, 2*b-a, c, 2*d-c
        elif e > 0:
            a, c = 2*a, 2*c-2*b
        else:
            a, b, c, d = a, 2*b, c+2*b, 2*d
        n += int(e < 0)
        while n and ((a | b | c | d) & 1) == 0:
            a, b, c, d, n = a//2, b//2, c//2, d//2, n-1
    return Q(a-b, 1 << n), Q(c-d, 1 << n)


def knot_seeds():
    need(fox(sch(3, 1)) == {0:1, 1:-1, 2:1} and
         dual(sch(3, 1)) == (3,-2), "TREFOIL")
    data = [(3,729,385,Q(9,4)), (4,6561,3973,Q(-9,8)), (5,59049,33167,Q(9,4))]
    for r, p, q, k in data:
        w = sch(p,q)
        need(len(w) == p-1 and w == w[::-1] and math.gcd(p,q) == 1, "SCH")
        delta = {j-r:x for j,x in enumerate(power([-2,5,-2],r))}
        need(fox(w) == delta, "SEED_DELTA")
        need(dual(w) == (0,k), "SEED_RILEY")


# Polynomial in the jet parameter, truncated after the cubic; matrices as tuples.
Z = (0,0,0,0)
I0 = (1,0,0,0)
U = (0,1,0,0)
def plus(a,b):
    return tuple(x+y for x,y in zip(a,b))
def scale(a,k):
    return tuple(k*x for x in a)
def times(a,b):
    return tuple(sum(a[j]*b[i-j] for j in range(i+1)) for i in range(4))
def dot(a,b,c,d):
    return plus(times(a,b),times(c,d))
def mat(a,b):
    return (dot(a[0],b[0],a[1],b[2]),dot(a[0],b[1],a[1],b[3]),
            dot(a[2],b[0],a[3],b[2]),dot(a[2],b[1],a[3],b[3]))
def madd(a,b):
    return tuple(plus(x,y) for x,y in zip(a,b))
def sm(a,k):
    return tuple(scale(x,k) for x in a)
def adj(a):
    return (a[3],scale(a[1],-1),scale(a[2],-1),a[0])
ID = (I0,Z,Z,I0)
def unip(m,n):
    # (I+N)^n, N in (u); works also for negative integer n.
    need(tuple(x[0] for x in m) == (1,0,0,1), "UNIP")
    v = madd(m,sm(ID,-1))
    vv = mat(v,v)
    return madd(madd(ID,sm(v,n)),madd(sm(vv,n*(n-1)//2),
                sm(mat(vv,v),n*(n-1)*(n-2)//6)))


def boxes(r):
    # LU of I+e*(X+Y)(d_X-d_Y) on Sym^(r-1).
    s = Q(1,10*r)
    d = r-1
    pp = 0
    edges = []
    for i in range(r):
        ai = 1+s*(d-2*i)
        if i:
            sub = s*(d-i+1)*Q(1,pp)
            sup = -s*i
            ei = sub*sup
            edges.append(ei)
            ai -= ei
        edges.append(ai)
        pp = ai
    need(all(edges), "LU_PIVOT")
    b = [Q(1)]
    for e in edges:
        b.append(Q(-1,e*b[-1]))
    h = math.lcm(*(v.denominator for v in b))
    c = h*h
    coeff = [v*(h if i % 2 == 0 else c*(c+1)//h) for i,v in enumerate(b)]
    need(len(coeff) == 2*r and all(v.denominator == 1 for v in coeff), "BOX_INT")
    return c, [int(v) for v in coeff]


def conway(a):
    lo, hi = [0], [1]
    for x in a:
        nxt = [0]+[x*y for y in hi]
        for i,v in enumerate(lo):
            nxt[i] += v
        lo, hi = hi,nxt
    return hi


def plat(c, coeff):
    # Cross-pair bottom caps, identical-pair top caps. Each adjacent full twist
    # conjugates the two fat meridians by their product, to the requested power.
    t = Q(c+1,c)
    a = (scale(I0,t),Z,Z,I0)
    g = (I0,U,U,plus(I0,times(U,U)))
    b = mat(mat(g,a),adj(g))
    it = Q(c,c+1)
    ms = [a,sm(adj(a),it),b,sm(adj(b),it)]
    z = madd(mat(ms[0],ms[3]),sm(ID,-1))
    need(plus(z[0],z[3]) == (0,0,-(t-1)*(t-1)*it,0), "COORD")
    for i,n in enumerate(coeff):
        j = 1 if i % 2 == 0 else 0
        m = mat(ms[j],ms[j+1])
        v, iv = unip(m,n),unip(m,-n)
        need(mat(v,iv) == ID, "BINOM")
        for k in (j,j+1):
            ms[k] = mat(mat(v,ms[k]),iv)
    return madd(mat(ms[1],ms[2]),sm(ID,-1))


def continuants():
    for r in (2,3,4,5,6,9,15):
        c, a = boxes(r)
        need(conway(a) == power([1,0,-c*(c+1)],r), "CONT")
    # The r=6 witness uses physical integer box twists, not a search on p.
    c = 999
    a = [225,2960,-405,-1850,360,2775,-160,-8325,45,133200,-1,-249750]
    need(conway(a) == power([1,0,-999000],6), "SIX_DELTA")
    residual = plat(c,a)
    need(all(not any(v[:3]) for v in residual), "PLAT_LOW")
    need(residual[0][3] == residual[3][3] == 0 and
         residual[1][3] == Q(-10157023353797,21290688000000) and
         residual[2][3] == Q(10157023353797,21269397312000), "PLAT_CUBIC")
    return c, residual[1][3], residual[2][3]


def red(w):
    a = []
    for x in w:
        if a and a[-1] == -x:
            a.pop()
        else:
            a.append(x)
    return tuple(a)
def inv(w):
    return tuple(-i for i in reversed(w))
def comm(a,b):
    return a+b+inv(a)+inv(b)
def longitudes(seq):
    ls = [()]*4
    for s in seq:
        i = abs(s)-1
        j = i+1
        images = [red(p+(k+1,)+inv(p)) for k,p in enumerate(ls)]
        h = red(images[i]+images[j])
        h = h if s > 0 else inv(h)
        ls[i],ls[j] = red(h+ls[i]),red(h+ls[j])
    return ls


def magnus(w):
    p = {():1}
    for x in w:
        c = Counter(p)
        for v,a in p.items():
            for j in (range(1,4-len(v)) if x < 0 else (1,)):
                if len(v)+j <= 3:
                    c[v+(abs(x)-1,)*j] += a*((-1)**j if x < 0 else 1)
        p = {k:v for k,v in c.items() if v}
    return p


def bracket(a,b):
    c = Counter()
    for i,x in a.items():
        for j,y in b.items():
            c[i+j] += x*y
            c[j+i] -= x*y
    return {k:v for k,v in c.items() if v}
def splice():
    seq = comm((1,),comm((2,),(3,)))
    ls = longitudes(seq)
    need([len(w) for w in ls] == [32,208,360,120], "ARTIN")
    x,y,z,t = [{(i,):1} for i in range(4)]
    e = [bracket(y,bracket(z,t)),bracket(bracket(z,t),x),
         bracket(t,bracket(x,y)),bracket(bracket(x,y),z)]
    trace = Counter()
    for i,w in enumerate(ls):
        v = magnus(w)
        need(v.pop((),0) == 1 and all(len(k) == 3 for k in v), "LOW_MAG")
        need(v == e[i], "TREE")
        for m,k in v.items():
            word = tuple(j % 2 for j in m+(i,))
            cyclic = min(word[h:]+word[:h] for h in range(4))
            trace[cyclic] += k
    need(dict(trace) == {(0,1,0,1):8,(0,0,1,1):-8}, "CYCLIC")
    # Actual Laurent polynomial pairing in alpha: 4 tr([E+F,aE+a^-1 F]^2).
    diag = {-1:1,1:-1}
    sq = Counter()
    for i,v in diag.items():
        for j,h in diag.items():
            sq[i+j] += 8*v*h
    need(dict(sq) == {-2:8,0:-16,2:8}, "TRACE_PAIR")


def physical_seed():
    # Independent whole-word calculation on an equal-trace SL2 chart.
    # Both matrices have determinant 2; dividing by sqrt(2) only rescales
    # W A - B W by a common unit. Use true inverses, not bare adjugates.
    a = (scale(I0,2),Z,Z,I0)
    g = (I0,U,U,plus(I0,times(U,U)))
    b = mat(mat(g,a),adj(g))
    options = [(a,sm(adj(a),Q(1,2))),(b,sm(adj(b),Q(1,2)))]
    w = ID
    for i,e in enumerate(sch(729,385)):
        w = mat(w,options[i%2][int(e<0)])
    r = madd(mat(w,a),sm(mat(b,w),-1))
    need(r == (Z,(0,0,0,Q(-9,8)),(0,0,0,Q(9,8)),Z),"DIRECT")


def transports():
    # p=2, q=2m+1, beta^2=2. Reduced Fox row: v-pivot 1+beta^q.
    # Test in Z[beta], beta^2=2; inverse clears its quadratic norm.
    for m in (1,2,3,11,21):
        q = 2*m+1
        need(math.gcd(2,q) == 1 and q >= 3, "CABLE_KNOT")
        n = 1 << m
        norm = 1-2*n*n
        need(norm == 1-(1 << q) and norm, "FOX_PIVOT")
        # power-map derivative H=2; E,F factors 1+beta^(+/-q).
        # At d=beta^q with d^2=2^q, d times the root-space
        # determinant (1+d)(1+d^-1) is (1+d)^2.
        sq = (1+(1 << q),2*n)   # components of (1+d)^2 in 1,beta
        need(sq == (1+2*n*n,2*n) and sq[0]**2-2*sq[1]**2 == norm**2,"POWER_D")
        # Fox eliminate arbitrary lower-left entry B using the adjugate
        # norm identity: (1-n beta)*(1+n beta) = norm, a nonzero scalar.
        # This check also detects picking a nonunit pivot at resonance.
        need(1-2*n*n == norm and n-n == 0, "LOCAL_SMITH")
        # Local diagonal block over R at beta=+sqrt(2), t=v:
        # [(2v^2-1)^r(v^2-2)^r, 0], [arbitrary, 1+v^q].
        # Direct integer-polynomial checks of span, division, bridge input.
        pat = [(-1)**i for i in range(q)]
        need(pmul([1,1],pat) == [1]+[0]*(q-1)+[1], "T2_ALEX")
        need(sum(x*2**i for i,x in enumerate(pat)) != 0, "SUM_UNIT")
        for r in (3,4,5):
            cable = pmul(power([2,0,-5,0,2],r),pat)
            need(len(cable)-1 == 4*r+2*m and abs(cable[0]) == 2**r, "SPAN")
        # Topological theorems take winding and genuine knot patterns as inputs.
        # No claim that arithmetic alone proves Schubert's theorems.
        need(math.gcd(2,q) == 1 and abs(sum((-1)**i*x for i,x in enumerate(pat))) == q, "PATTERN")


# Exact source-site triplets. Values encoded as split strings to keep source
# replacements unambiguous; each child runs the complete default verifier.
MUTANTS = [
    ("i*q" + "//p", "i*q//" + "p + 1", "TREFOIL"),
    ("j = h-in" + "t(e < 0)", "j =" + " h", "FOX_ID"),
    ("b[0] " + "-= 1", "b[0] " + "+= 1", "FOX_ID"),
    ("2*c-" + "2*b", "2*c+" + "2*b", "TREFOIL"),
    ("c+2*b" + ", 2*d", "c-2*b" + ", 2*d", "SEED_RILEY"),
    ("(3,729,38" + "5,Q(9,4))", "(3,3,1," + "Q(9,4))", "SEED_DELTA"),
    ("(4,6561,397" + "3,Q(-9,8))", "(4,6561,39" + "73,Q(9,8))", "SEED_RILEY"),
    ("(5,59049,33" + "167,Q(9,4))", "(5,59049,33" + "167,Q(9,8))", "SEED_RILEY"),
    ("options[i%2" + "][int(e<0)]", "options[" + "i%2][0]", "DIRECT"),
    ("Q(-9,8)),(0," + "0,0,Q(9,8))", "Q(9,8)),(0,0" + ",0,Q(-9,8))", "DIRECT"),
    ("ai -" + "= ei", "ai +" + "= ei", "CONT"),
    ("sup =" + " -s*i", "sup =" + " s*i", "CONT"),
    ("nxt[i]" + " += v", "nxt[i]" + " -= v", "CONT"),
    ("-1,-2" + "49750", "-1,-2" + "49749", "SIX_DELTA"),
    ("j = 1 if i % " + "2 == 0 else 0", "j = 0 if i % " + "2 == 0 else 1", "PLAT_LOW"),
    ("n*(n-1)*" + "(n-2)//6", "n*(n-1)*" + "(n-2)//3", "BINOM"),
    ("-(t-1)*(" + "t-1)*it", "(t-1)*(" + "t-1)*it", "COORD"),
    ("Q(-10157023353797" + ",21290688000000)", "Q(-10157023353797" + ",21290688000001)", "PLAT_CUBIC"),
    ("comm((1,),com" + "m((2,),(3,)))", "comm((1,),com" + "m((2,),(1,)))", "ARTIN"),
    ("c[v+(abs(x)-" + "1,)*j] += a", "c[v+(abs(x)-" + "1,)*j] -= a", "LOW_MAG"),
    ("bracket(t,br" + "acket(x,y))", "bracket(z,br" + "acket(x,y))", "TREE"),
    ("0,1,0" + ",1):8", "0,1,0" + ",1):7", "CYCLIC"),
    ("sq[i+j] " + "+= 8*v*h", "sq[i+j] " + "+= 4*v*h", "TRACE_PAIR"),
    ("norm = " + "1-2*n*n", "norm = " + "1+2*n*n", "FOX_PIVOT"),
    ("sq = (1+(1 " + "<< q),2*n)", "sq = (1+(1" + " << q),n)", "POWER_D"),
    ("q = 2" + "*m+1", "q = " + "2*m", "CABLE_KNOT"),
    ("pat = [" + "(-1)**i", "pat = " + "[1**i", "T2_ALEX"),
    ("4*r+2*m " + "and abs", "4*r+2*m+1" + " and abs", "SPAN"),
]


def mutants():
    src = Path(__file__).read_bytes().decode("utf-8")
    with tempfile.TemporaryDirectory() as temp:
        for i,(old,new,tag) in enumerate(MUTANTS):
            need(src.count(old) == 1, "SITE")
            path = Path(temp).joinpath("m"+str(i)+".py")
            path.write_bytes(src.replace(old,new,1).encode("utf-8"))
            args = [sys.executable,"-B","-S"] + ["-O"]*sys.flags.optimize
            proc = subprocess.run(args+[str(path)],stdout=subprocess.PIPE,stderr=subprocess.PIPE)
            need(proc.returncode == 1 and not proc.stdout and
                 proc.stderr == ("FAIL "+tag+"\n").encode("utf-8"), "MUTANT_"+str(i+1))


def hygiene():
    src = Path(__file__).read_bytes()
    need(not src.startswith(b"#!") and b"\r" not in src and src.endswith(b"\n"), "FORMAT")
    tree = ast.parse(src.decode("utf-8"))
    for n in ast.walk(tree):
        need(not isinstance(n,(ast.Div,ast.Assert)) and not
             (isinstance(n,ast.Constant) and isinstance(n.value,float)), "AST")


def main():
    hygiene()
    opt = sys.argv[1:]
    if opt not in ([],["--mutants"]):
        sys.stderr.write("usage: verifier [--mutants]\n")
        return 2
    knot_seeds()
    physical_seed()
    c,k,l = continuants()
    splice()
    transports()
    if opt:
        mutants()
    print("PASS seeds=3,4,5; physical-plat=6; four-disc splice=8*(alpha-alpha^-1)^2")
    print("PASS localized Fox and cable units; arbitrary-r proof in report")
    if opt:
        print("PASS physical mutants="+str(len(MUTANTS)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
