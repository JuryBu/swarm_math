"""Integer audit for the binomial quotient, rising products and two smooth points."""
import argparse
import ast
import hashlib
import json
import math
from pathlib import Path
from fractions import Fraction
import sys


class CheckError(Exception):
    pass


EX=((7,3),(13,4),(14,4),(23,5),(44,8),(46,10),(47,10),(47,11),(62,6),(74,10),(94,10),(95,10),(241,16),(284,28))


def need(ok,label):
    if not ok:
        raise CheckError(label)


# MATH
def primes(n):
    xs=[]
    for q in range(2,n+1):
        if all(q%p for p in xs if p*p<=q):
            xs.append(q)
    return xs


def legendre(n,p):
    v=0
    while n:
        n//=p
        v+=n
    return v


def small_divs(k,j):
    d=k*math.comb(k-1,j)
    vals=[1]
    for p in primes(k):
        q=1
        base=tuple(vals)
        while (d%(q*p)==0 and q*p<=k and j//q%p>=k//q%p):
            q*=p
            vals.extend(u*q for u in base)
    return sorted(vals)


def local(k,r,m):
    return tuple(j for j in range(k) if math.gcd(r-j,m)>=k)


def lifted(k,r,m,p,lo,cheap):
    g=[math.gcd(m,r-j) for j in cheap]
    d=set(range(k//lo%p,p))
    for j,v in zip(cheap,g):
        if (r-j)%lo==0 and v*p>=k:
            d.discard(j//lo%p)
    inv=pow(m//lo,-1,p)
    return sorted(r+m*((x-r//lo)*inv%p) for x in d)


def section(k):
    hits=[]
    pp=primes(k)
    for j in range(1,k-1):
        for z in small_divs(k,j):
            if z<2*k or z%k:
                continue
            n=z+j
            if any(legendre(n,p)!=legendre(k,p)+legendre(n-k,p) for p in pp):
                continue
            if all(legendre(n,p)==legendre(k,p)+legendre(n-k,p) for p in primes(max(k,n//k))):
                hits.append((n,k))
    return sorted(hits)


def poly(x,h):
    return math.prod((h-1)*x-(h*h-4*h+2+j) for j in range(1,h+1))


def rems(x,m):
    r=(24-8*m)*x+20*m
    a=(1296*m-2664)*x+324*m*m-3276*m+360
    b=(9216*m*m-277056*m+429120)*x-133632*m*m+705312*m-95040
    c=(-6000000*m*m+80400000*m-99604800)*x-1000000*m**3+57100000*m*m-205202400*m+27907200
    return r,a,b,c


def resultant(x,m,l,s):
    z=1224*x+324*m*m-36*m+360+162*l
    u=296064*x+208512*m+83520+(6912*m-21168)*l+1024*s
    w=-44823375*l+180000*m*s+548507016*m+2000*s+445045032*x+69946452
    return z,u,w


def rail(t,d,b):
    t3=math.prod(2*t+d*(j-2*b) for j in range(3))
    t4=math.prod(6*t+d*(j-3*b) for j in range(4))
    c=162*t+81*d*(2*b-1)
    e=360*d*d*t*(2*t+d*(1-2*b))
    return t3,t4,c,e


def early_cert(d,t,b):
    v=rail(t,d,b)[0]
    if v:
        return 3,v
    if 2*t==d and b==1:
        return 5,23040
    return 0,0


def range_end(k,d):
    T=math.isqrt(k)//(100*d)
    q=(k+2)//d
    return T,(k+1)*(T+1)*q-2


def root(n,c):
    return math.isqrt((n-1)//c)+1 if n>0 else 0


def window_pair(k,n,c):
    a=root(n,c)
    t=root(c*a*a-n,c)
    X=c*(a-t)*(a+t)
    Y=c*(a-t-1)*(a+t+1)
    if 1<=c<=k and 1<=a-t-1 and a+t+1<=k and n-k<Y<X<=n:
        return c,a,t,X,Y
    return None


def fixed_pair(k,n):
    h=63*k//64
    return window_pair(k,n,(n+h*h-1)//(h*h))


def fourier_powers(scale,e,n,j,hn,hd,N):
    # Exponents multiplied by scale; k^eta = k^(n/scale).
    e1=-n+max(0,4-j)*e
    e2=-(scale//4)+n-(-max(0,(5+j)*hd+hn)*e//(2*hd))
    e3=-(scale//4)-((n-max(0,9-j)*e)//2)
    tail=-(N-1)*n-(-max(0,2*N*hd-(N-1)*hn)*e//hd)
    return e1,e2,e3,tail


def floorroot(n,d):
    a=0
    b=1<<((n.bit_length()+d-1)//d)
    while b-a>1:
        c=(a+b)//2
        if c**d<=n:
            a=c
        else:
            b=c
    return a  # greatest power root


def trunc_count(k,top):
    flags=bytearray([1])*(top+1)
    sieve=bytearray([1])*(top+1)
    for p in range(2,top+1):
        if sieve[p]:
            if p*p<=top:
                sieve[p*p::p]=bytes((top-p*p)//p+1)
            if p>k:
                flags[p::p]=bytes(top//p)
    count=sum(flags[k+1:2*k+1])
    low=count
    for t in range(2*k+1,top+1):
        count+=flags[t]-flags[t-k]
        low=min(low,count)
    return top-2*k+1,low
# END MATH


def checks():
    need(primes(43)==[2,3,5,7,11,13,17,19,23,29,31,37,41,43],"small primes")
    for p in (2,3,5,7):
        for n in range(20):
            t=math.factorial(n)
            e=0
            while t%p==0:
                t//=p
                e+=1
            need(legendre(n,p)==e,"factorial valuations")
    for k in range(2,13):
        for j in range(k):
            D=k*math.comb(k-1,j)
            vs=[]
            for z in range(1,D+1):
                if D%z:
                    continue
                good=True
                for p in primes(k):
                    q=1
                    while z%(q*p)==0:
                        q*=p
                        if q>k or j%q<k%q:
                            good=False
                if good:
                    vs.append(z)
            need(vs==small_divs(k,j),"bounded smooth numerator")
        need(section(k)==sorted(t for t in EX if t[1]==k),"complete section")
    for k in range(5,11):
        for m in (k,k*(k+1)):
            for r in range(m):
                js=local(k,r,m)
                ref=tuple(j for j in range(k) if any(m%d==0 and (r-j)%d==0 for d in range(k,m+1)))
                need(ref==js,"local smooth anchors")
    for k,m,p,lo in ((7,56,2,8),(8,72,3,9),(11,132,5,1),(13,182,2,2),(6,42,3,3),(5,30,2,2),(23,552,5,1)):
        cheap=[j for j in range(k) if j%4!=1]
        for r in range(0,m,max(1,m//31)):
            got=lifted(k,r,m,p,lo,cheap)
            ref=[a for a in range(r,m*p,m) if a//lo%p>=k//lo%p and
                 all((r-j)%lo or (a-j)%(lo*p) or math.gcd(r-j,m)*p<k for j in cheap)]
            need(got==ref,"cover lift digit")
    for k in (220,289,311):
        for x in range(1,25):
            n=k*(k+x+4)+x+2
            for h in range(2,7):
                raw=math.prod(-(n+j) for j in range(1,h+1))
                need((poly(x,h)-raw)%(k+h)==0,"upstream rising")
    for m in range(1,23):
        for f in range(2,15):
            x=m*f
            k=x*(x+1)//m-2
            vals=rems(x,m)
            for h,v in enumerate(vals,3):
                need((poly(x,h)-v)%(k+h)==0,"remainders")
            for l,s in ((-37,1),(0,1),(51,27)):
                R,A,B,C=vals
                S,U,W=resultant(x,m,l,s)
                need(S==A+162*R+162*l,"fourth layer")
                b0=3*(B+(1152*m-31176)*(R+2*l))+1024*(S+s)
                c0=729*C+(74450000*81-750000*729*m)*(R+3*l)+(250000*9*m-94475000)*(S+2*s)
                need(U==b0 and 6912*c0==25*6912*W-729*1750000*U,"sixth resultant")
    for d in range(1,12):
        for t in range(1,2*d+4):
            for b in (0,1):
                k=d*65536-2
                z=t*65536+b
                n=(k+1)*z-1
                a,v,c,e=rail(t,d,b)
                need(a==math.prod(t*2+d*(j-2*b) for j in (0,1,2)),"cubic factors")
                for h,val in ((3,a),(4,v)):
                    need((math.prod(d*(n+j) for j in range(1,h+1))-val)%(k+h)==0,"family substitution")
                need(v-c*a==e,"family division")
                if t<d:
                    order,cert=early_cert(d,t,b)
                    need(order==(5 if 2*t==d and b else 3),"low rail switch")
                    coef=2 if order==5 else d
                    need(cert!=0 and (math.prod(coef*(n+j) for j in range(1,order+1))-cert)%(k+order)==0,"low rail cancellation")
            tmax,hi=range_end(k,d)
            need((100*d*tmax)**2<=k<(100*d*(tmax+1))**2 and hi==(k+1)*(tmax+1)*65536-2,"endpoint")
    need(range_end(9999,1)==(0,10000*10001-2),"family strict threshold")
    for n in range(58):
        for c in range(1,9):
            z=root(n,c)
            need((z==0 or c*(z-1)**2<n) and n<=c*z*z,"ceiling root")
    for k in range(3,16):
        for n in range(2*k,5*k+12):
            for c in range(1,k+2,2):
                a=next(v for v in range(n+1) if c*v*v>=n)
                t=next(v for v in range(a+1) if c*(a*a-v*v)<=n)
                x=c*(a*a-t*t)
                y=c*(a*a-(t+1)**2)
                true=c<=k and a-t-1>0 and a+t+1<=k and y>n-k and y<x<=n
                need(window_pair(k,n,c)==((c,a,t,x,y) if true else None),"two smooth integers")
            h=k-k//64-(1 if k%64 else 0)
            goal=1+(n-1)//(h*h)
            need(fixed_pair(k,n)==window_pair(k,n,goal),"short multiplier")
    need(trunc_count(2,4)==(1,1),"inclusive smoothness threshold")
    for k in (3,5,9,11):
        top=7*k*k
        pp=[p for p in primes(top) if p>k]
        q=[z for z in range(1,top+1) if all(z%p for p in pp)]
        want=min(sum(n-k<x<=n for x in q) for n in range(2*k,top+1))
        need(trunc_count(k,top)==(top-2*k+1,want),"rolling reference")
    need(fixed_pair(33,962) is None,"changed multiplier failure control")
    for k in (32,64,128,256):
        h=63*k//64
        for n in (h*h+1,k*k-2,4*h*h+1):
            need(fixed_pair(k,n)==window_pair(k,n,1+(n-1)//(h*h)),"finite practical threshold")
    for num in (0,1,7,12,20):
        for d in (2,3,7,50):
            for x in (max(0,num**d-1),num**d,num**d+1):
                v=floorroot(x,d)
                need(v**d<=x<(v+1)**d,"integer root bracketing")
    for scale,eps,eta,J,H,D,N in ((6000,240,30,4,8,3,4),(126000,5670,63,4,128,63,64),
                                  (2400,27,7,6,11,3,8),(6000,1,3,2,5,2,2),(1200,87,9,3,7,5,8)):
        half=Fraction(1,2)
        j=J*eps
        h=Fraction(H*eps,D)
        def sup(z):
            return max(0,z)
        x1=-eta+sup(4*eps-j)
        x2=-Fraction(scale,4)+eta+sup(4*eps+half*(j+h-3*eps))
        x3=-Fraction(scale,4)-half*eta+sup(4*eps+half*(eps-j))
        tail=-(N-1)*eta+sup(2*N*eps-(N-1)*h)
        need(fourier_powers(scale,eps,eta,J,H,D,N)==tuple(math.ceil(z) for z in (x1,x2,x3,tail)),"power transport")


def checks_large():
    k=1<<20
    n=math.isqrt(k**5)//6
    for v in (2*k,k*k,n,n-1):
        need(fixed_pair(k,v) is not None,"short boundary witness")
    T=1<<48
    k=T**100
    c=T**54
    n=c*(k//2)**2
    w=window_pair(k,n,c)
    need(w is not None and w[-2:]==(n,n-c) and n**50<=k**127 and n**100>k**251,"astronomical exact witness")
    T=1<<500
    k=T**200
    c=T**109
    n=c*(k//2)**2
    w=window_pair(k,n,c)
    need(w is not None and w[-2:]==(n,n-c) and n**200<=k**509 and n**50>k**127,"64 fold boundary witness")
    k=31
    need(trunc_count(k,6500)[1]<2,"small k is not the theorem")

# Hex literals keep the production fragments unique in the full source.
CHANGES=(
    ("72616e676528322c6e2b3129",
     "72616e676528332c6e2b3129"),
    ("702a703c3d71",
     "702a703c71"),
    ("6e2f2f3d700a2020202020202020762b3d6e",
     "6e2f2f3d702b310a2020202020202020762b3d6e"),
    ("762b3d6e0a2020202072657475726e2076",
     "762b3d322a6e0a2020202072657475726e2076"),
    ("643d6b2a6d6174682e636f6d62286b2d312c6a29",
     "643d6d6174682e636f6d62286b2d312c6a29"),
    ("616e6420712a703c3d6b20616e64206a2f2f7125703e3d6b2f2f712570",
     "616e6420712a703c6b20616e64206a2f2f7125703e3d6b2f2f712570"),
    ("6966206d6174682e67636428722d6a2c6d293e3d6b",
     "6966206d6174682e67636428722b6a2c6d293e3d6b"),
    ("72657475726e207475706c65286a20666f72206a20696e2072616e6765286b29",
     "72657475726e207475706c65286a20666f72206a20696e2072616e676528312c6b29"),
    ("643d7365742872616e6765286b2f2f6c6f25702c702929",
     "643d7365742872616e676528302c702929"),
    ("782d722f2f6c6f",
     "782b722f2f6c6f"),
    ("762a703e3d6b3a",
     "762a703e3d322a6b3a"),
    ("6966207a3c322a6b206f72207a256b3a",
     "6966207a3c332a6b206f72207a256b3a"),
    ("6e3d7a2b6a",
     "6e3d7a2b6a2b31"),
    ("682a682d342a682b322b6a",
     "682a682d342a682b312b6a"),
    ("28682d31292a782d",
     "28682b31292a782d"),
    ("723d2832342d382a6d292a782b32302a6d",
     "723d2832342d392a6d292a782b32302a6d"),
    ("613d28313239362a6d2d3236363429",
     "613d28313239362a6d2d3236363329"),
    ("623d28393231362a6d2a6d2d3237373035362a6d2b34323931323029",
     "623d28393231352a6d2a6d2d3237373035362a6d2b34323931323029"),
    ("35373130303030302a6d2a6d",
     "35373130303030312a6d2a6d"),
    ("7a3d313232342a782b3332342a6d2a6d",
     "7a3d313232332a782b3332342a6d2a6d"),
    ("753d3239363036342a78",
     "753d3239363036352a78"),
    ("773d2d34343832333337352a6c",
     "773d2d34343832333337362a6c"),
    ("322a742b642a286a2d322a622920666f72206a20696e2072616e6765283329",
     "322a742b642a286a2d622920666f72206a20696e2072616e6765283329"),
    ("362a742b642a286a2d332a622920666f72206a20696e2072616e6765283429",
     "362a742b642a286a2d322a622920666f72206a20696e2072616e6765283429"),
    ("633d3136322a742b38312a64",
     "633d3136312a742b38312a64"),
    ("653d3336302a642a642a74",
     "653d3336312a642a642a74"),
    ("696620322a743d3d6420616e6420623d3d313a",
     "696620743d3d6420616e6420623d3d313a"),
    ("72657475726e20352c3233303430",
     "72657475726e20352c373230"),
    ("543d6d6174682e6973717274286b292f2f283130302a6429",
     "543d6d6174682e6973717274286b292f2f2839392a6429"),
    ("542c286b2b31292a28542b31292a712d32",
     "542c286b2b31292a28542b32292a712d32"),
    ("72657475726e206d6174682e697371727428286e2d31292f2f63292b31",
     "72657475726e206d6174682e6973717274286e2f2f63292b31"),
    ("6966206e3e3020656c73652030",
     "6966206e3e3220656c73652030"),
    ("743d726f6f7428632a612a612d6e2c6329",
     "743d726f6f7428632a612a612d6e2b632c6329"),
    ("583d632a28612d74292a28612b7429",
     "583d632a28612d74292a28612b742b3129"),
    ("683d36332a6b2f2f36340a2020202072657475726e2077696e646f775f70616972",
     "683d36322a6b2f2f36340a2020202072657475726e2077696e646f775f70616972"),
    ("286e2b682a682d31292f2f28682a6829",
     "312b6e2f2f28682a6829"),
    ("65313d2d6e2b6d617828302c342d6a292a65",
     "65313d2d6e2b6d617828302c332d6a292a65"),
    ("28352b6a292a68642b686e",
     "28342b6a292a68642b686e"),
    ("392d6a292a65",
     "382d6a292a65"),
    ("7461696c3d2d284e2d31292a6e",
     "7461696c3d2d4e2a6e"),
    ("696620632a2a643c3d6e3a",
     "696620632a2a643c3d6e2b323a"),
    ("72657475726e206120202320677265617465737420706f77657220726f6f74",
     "72657475726e20612b3120202320677265617465737420706f77657220726f6f74"),
    ("696620703e6b3a0a20202020202020202020202020202020666c616773",
     "696620703e3d6b3a0a20202020202020202020202020202020666c616773"),
    ("636f756e742b3d666c6167735b745d2d666c6167735b742d6b5d",
     "636f756e742b3d666c6167735b745d2d666c6167735b742d6b2d315d"),
)


def mutations(src):
    code=src.split("# MATH\n",1)[1].split("# END MATH\n",1)[0]
    tree=ast.parse(src)
    functions={n.name:(n.lineno,n.end_lineno) for n in tree.body if isinstance(n,ast.FunctionDef)}
    math_names={n.name for n in ast.parse(code).body if isinstance(n,ast.FunctionDef)}
    framing={"need","checks","checks_large","mutations","audit","main"}
    need(set(functions)==math_names|framing,"unclassified production function")
    covered={k:0 for k in math_names}
    for ah,bh in CHANGES:
        a=bytes.fromhex(ah).decode("ascii")
        b=bytes.fromhex(bh).decode("ascii")
        need(src.count(a)==1 and code.count(a)==1 and a!=b,"unique production anchor "+a)
        line=src[:src.index(a)].count("\n")+1
        owners=[k for k in math_names if functions[k][0]<=line<=functions[k][1]]
        need(len(owners)==1,"mutant scope")
        env={"__name__":"mutation","__file__":__file__}
        exec(compile(src.replace(a,b),__file__,"exec"),env)
        env["CheckError"]=CheckError
        try:
            env["checks"]()
        except CheckError:
            covered[owners[0]]+=1
            continue
        raise CheckError("surviving mutant "+a)
    need(min(covered.values())>=2,"incomplete production mutations")
    return len(covered),sum(covered.values())


def audit(data):
    need(not data.startswith(b"\xef\xbb\xbf") and b"\r" not in data and data.endswith(b"\n"),"byte hygiene")
    need(max(map(len,data.splitlines()))<=240,"long source line")
    tree=ast.parse(data.decode("utf-8"))
    for a in ast.walk(tree):
        need(not isinstance(a,(ast.Div,ast.Assert)) and type(a).__name__!="Match","nonportable syntax")
        need(not isinstance(a,ast.Constant) or not isinstance(a.value,float),"inexact constant")
        need(not isinstance(a,ast.Attribute) or a.attr not in ("bit_count","pairwise"),"library compatibility")
        if isinstance(a,ast.BinOp) and isinstance(a.op,ast.Pow):
            need(not isinstance(a.right,ast.UnaryOp) or not isinstance(a.right.op,ast.USub),"negative power")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--receipt")
    ap.add_argument("--windows",nargs=2,type=int)
    a=ap.parse_args()
    data=Path(__file__).read_bytes()
    audit(data)
    if a.receipt:
        with open(a.receipt,"r",encoding="utf-8",errors="replace") as f:
            rows=[json.loads(x) for x in f if x.startswith("[")]
        need(rows and list(range(rows[0][0],rows[-1][0]+1))==[r[0] for r in rows],"coverage")
        for k,slots,work,hits in rows:
            need(slots==max(0,k-2) and work>=0 and list(map(tuple,hits))==sorted(t for t in EX if t[1]==k),"unexpected receipt")
        blob=b"".join((json.dumps(r,separators=(",",":"))+"\n").encode("ascii") for r in rows)
        print(json.dumps([rows[0][0],rows[-1][0],sum(r[2] for r in rows),len(blob),hashlib.sha256(blob).hexdigest()],separators=(",",":")))
        return
    if a.windows:
        lo,hi=a.windows
        need(2<=lo<=hi<=500,"window diagnostic budget")
        wins=[trunc_count(k,floorroot(k**509,200)) for k in range(lo,hi+1)]
        print(json.dumps([lo,hi,sum(c for c,m in wins),min(m for c,m in wins)],separators=(",",":")))
        return
    checks()
    checks_large()
    n,m=mutations(data.decode("utf-8"))
    print(json.dumps({"complete_small_sections":12,"known_examples_total":len(EX),"math_kernels":n,"mutants":m,
                      "fourier_A":fourier_powers(6000,240,30,4,8,3,4),"fourier_B":fourier_powers(126000,5670,63,4,128,63,64),
                      "short_denominator":6,"smooth_bands":[[127,50,4800],[509,200,100000]]},sort_keys=True,separators=(",",":")))


if __name__=="__main__":
    main()
