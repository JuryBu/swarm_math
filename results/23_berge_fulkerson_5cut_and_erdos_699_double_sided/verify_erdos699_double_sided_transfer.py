"""Exact replay of finite certificates, not a search proof of infinite bounds."""
import ast
import math
import sys
from functools import lru_cache
from fractions import Fraction
from itertools import product
from pathlib import Path

CERT = {
    8: (
        (0, 0, 4041923034699648000000),
        (0, 2, 418576826670729350400),
        (0, 4, -72013398953722390656),
        (0, 6, -20220783407852266688),
        (0, 8, 1472594608771768776),
        (0, 10, 158518842650284344),
        (0, 12, -5309877617378612),
        (0, 14, 180453478005276),
        (0, 16, 1629071948145),
        (0, 18, 995884168),
        (0, 20, 290379222),
        (1, 0, -5998925849103163872000),
        (1, 2, -567707190008776801920),
        (1, 4, 142193693873628478368),
        (1, 6, 17817274089263073008),
        (1, 8, -2599587516966968334),
        (1, 10, -50077698279352044),
        (1, 12, 1269958320699314),
        (1, 14, -96444888973656),
        (1, 16, -145647292098),
        (1, 18, -4841461888),
        (2, 0, 3720037788245888424000),
        (2, 2, 301323505165201357200),
        (2, 4, -97582179583072316160),
        (2, 6, -2741674840530169320),
        (2, 8, 1094048497159202295),
        (2, 10, 824198067905940),
        (2, 12, 211598517515490),
        (2, 14, 11258345070180),
        (3, 0, -1250102666663509050000),
        (3, 2, -76918664665463080320),
        (3, 4, 29428873763726891160),
        (3, 6, -832908689103891960),
        (3, 8, -173983043077542720),
        (3, 10, 592266036005280),
        (3, 12, -49387363412940),
        (4, 0, 245823245409446869500),
        (4, 2, 9437248377615233700),
        (4, 4, -4042001608315139700),
        (4, 6, 255941294661964800),
        (4, 8, 9380621818655325),
        (5, 0, -28261272588389379000),
        (5, 2, -446664674674493100),
        (5, 4, 207177133790576250),
        (5, 6, -17858314980563400),
        (6, 0, 1755579230549778375),
        (7, 0, -45307239159924000),
    ),
    14: (
        (0, 2, 12174658560),
        (0, 4, 5561407488),
        (0, 6, 510205696),
        (0, 8, 15027584),
        (0, 10, 168168),
        (0, 12, 728),
        (0, 14, 1),
        (1, 0, -6227020800),
        (1, 2, -23085369216),
        (1, 4, -6024194176),
        (1, 6, -360087728),
        (1, 8, -6894888),
        (1, 10, -46046),
        (1, 12, -91),
        (2, 0, 7628100480),
        (2, 2, 13957751808),
        (2, 4, 2289246960),
        (2, 6, 87531444),
        (2, 8, 990990),
        (2, 10, 3003),
        (3, 0, -3511347840),
        (3, 2, -3838915080),
        (3, 4, -394774380),
        (3, 6, -8828820),
        (3, 8, -45045),
        (4, 0, 794593800),
        (4, 2, 530990460),
        (4, 4, 31531500),
        (4, 6, 315315),
        (5, 0, -94594500),
        (5, 2, -35945910),
        (5, 4, -945945),
        (6, 0, 5675670),
        (6, 2, 945945),
        (7, 0, -135135),
    ),
    20: (
        (0, 2, 173824885928042496000),
        (0, 4, 111142038892899041280),
        (0, 6, 14508772479614730240),
        (0, 8, 586382571141283840),
        (0, 10, 7065591068152320),
        (0, 12, -31141154553600),
        (0, 14, -1158192728000),
        (0, 16, -8145181440),
        (0, 18, -24271170),
        (0, 20, -31955),
        (0, 22, -15),
        (1, 0, -76636413257564160000),
        (1, 2, -392350535102744064000),
        (1, 4, -153625638294199830528),
        (1, 6, -14110587059659453440),
        (1, 8, -397876920116594688),
        (1, 10, -2394082452041280),
        (1, 12, 40207279144032),
        (1, 14, 569965722480),
        (1, 16, 2531171412),
        (1, 18, 4542615),
        (1, 20, 2772),
        (2, 0, 107549474398958592000),
        (2, 2, 300492926024759677440),
        (2, 4, 81509015905708849920),
        (2, 6, 5370644023107587840),
        (2, 8, 100852208004387840),
        (2, 10, 26135543113680),
        (2, 12, -12593780038840),
        (2, 14, -96122435640),
        (2, 16, -249207420),
        (2, 18, -204820),
        (3, 0, -60710999957825817600),
        (3, 2, -114564042761121676800),
        (3, 4, -22436511589732141440),
        (3, 6, -1049249186526340800),
        (3, 8, -11632697299903680),
        (3, 10, 77929055404200),
        (3, 12, 1631992241880),
        (3, 14, 6737553900),
        (3, 16, 7834365),
        (4, 0, 18416244563196480000),
        (4, 2, 25121136063445884000),
        (4, 4, 3576103602952280400),
        (4, 6, 113857173137307600),
        (4, 8, 504448673929200),
        (4, 10, -11628861344100),
        (4, 12, -94717472850),
        (4, 14, -167879250),
        (5, 0, -3342642924813192000),
        (5, 2, -3371474459127574800),
        (5, 4, -342499229190518400),
        (5, 6, -6755942721528000),
        (5, 8, 12771581823000),
        (5, 10, 660985375050),
        (5, 12, 2036934900),
        (6, 0, 378081842025888000),
        (6, 2, 281476575390170160),
        (6, 4, 19431760087139400),
        (6, 6, 186895295266680),
        (6, 8, -1814908995900),
        (6, 10, -13443770340),
        (7, 0, -26543649034702800),
        (7, 2, -14254640950750200),
        (7, 4, -601339847308200),
        (7, 6, -604969665300),
        (7, 8, 43212118950),
        (8, 0, 1088945397540000),
        (8, 2, 400590746706150),
        (8, 4, 7814191510125),
        (8, 6, -50414138775),
        (9, 0, -21173938285500),
        (9, 2, -4789343183625),
        (11, 0, 4583103525),
    ),
}

# BEGIN KERNEL
@lru_cache(None)
def primes(i):
    return tuple(p for p in range(2, i+1) if all(p % k for k in range(2, math.isqrt(p)+1)))


def vp(x, p):
    e = 0
    while x % p == 0:
        e += 1
        x //= p
    return e


def slots(n, i):
    return {p: max(range(i), key=lambda s: vp(n-s, p)) for p in primes(i-1)}


def prefix(T, s):
    return sum(v <= s and (v-s) % 2 == 0 for v in T)


def cap(i):
    return (i-1)//3 + (i-2)//3


def nodes(i):
    return [(s, u) for s in range(3, i) for u in range(-s, s+1, 2)]


def jet(poly, s, u, x, y):
    return sum(c*math.comb(a, x)*math.comb(b, y)*s**(a-x)*u**(b-y)
               for a, b, c in poly if a >= x and b >= y)


def norms(poly, d):
    q = 2**30
    lead = sum(c for a, b, c in poly if (a, b) == (d, 0))
    wt = max(3*a+b for a, b, c in poly)
    loss = sum(Fraction(abs(c), q**(b or 3)) for a, b, c in poly if (a, b) != (d, 0))
    return abs(lead), wt, loss, q


def coeffs(n, h, k):
    f, g = 1, h
    if k == 0:
        return f
    for r in range(1, k):
        f, g = g, h*g-r*(n-r+1)*f
    return g


def rough(n, i):
    q = math.comb(n, i)
    for p in primes(i+1):
        q //= p**vp(q, p)
    return q


def debit(n, i, p, s):
    return vp(n-s, p)-vp(i, p)-vp(math.comb(i-1, s), p)


def pairdata(n, i):
    sp = slots(n, i)
    x, y = n-sp[2], n-sp[3]
    a, b = 2**vp(x, 2), 3**vp(y, 3)
    return x, y, a, b, (x//a)*(y//b)


def pairshare(x, y):
    f = x*y
    return 2**vp(f, 2)*3**vp(f, 3)


def power_exp(i, v, w):
    # eta=v/w > 0, for i=4,6,8. Return numerator/denominator (unreduced).
    return 2*i*w, i*w+2*v


def close_offsets(p, w, width):
    return {d for d in range(-width, width+1) if d % 8 in w and d % p}


def top(n, j):
    return 2*n >= j*j


def witness(n, i, j):
    g = math.gcd(math.comb(n, i), math.comb(n, j))
    for p in primes(i-1):
        g //= p**vp(g, p)
    return g > 1


def row_class(i):
    k = len(primes(i-1))
    return (3*(i-k) >= 2*i-1, i-k > cap(i), 9*k <= 4*i)


def upper_factors(n, i):
    sp=slots(n,i)
    nums=[n-s for s in sp.values()]
    powers=[p**vp(n-sp[p],p) for p in sp]
    A=math.prod(nums)
    V=math.prod(powers)
    return A//V, V, math.prod(p**vp(i,p) for p in sp)


def wheel(r):
    return sum(math.gcd(k,30)==1 for k in range(1,r+1))


def residue4(p, m, t):
    return {r for r in range(4) if pow(p,r,m)==t % m}


def evenform(n, d):
    return (-1)**d*math.prod(2*z-1 for z in range(1,d+1))*math.prod(n-2*z+2 for z in range(1,d+1))


def weighted(k):
    f,g={(0,0):1},{(0,1):1}
    if k==0:
        return f
    for r in range(1,k):
        z={(a,b+1):c for (a,b),c in g.items()}
        for (a,b),c in f.items():
            z[a+1,b]=z.get((a+1,b),0)-r*c
            z[a,b]=z.get((a,b),0)+r*(r-1)*c
        f,g=g,{ab:c for ab,c in z.items() if c}
    return g


def adjacent_transfer(n, i, h, R):
    return all(coeffs(n,h,k) % (R*math.factorial(k))==0 for k in (i,i+1))


def logfree(n, i, L, K):
    # Pointwise integer test for a possibly missing common p>i+1.
    return (n-i+1)**i > n**K * L**(i+1)


def cofactors(P, budget):
    if not P:
        yield ()
        return
    for k in range(1,budget+1):
        if k % P[0]:
            for t in cofactors(P[1:],budget//k):
                yield (k,)+t


def bands(t,w):
    return [(0,)+d for d in product(range(-w,w+1),repeat=t-1) if max((0,)+d)-min((0,)+d)<=w]


def residues(p,m):
    out=set()
    x=1
    while x not in out:
        out.add(x)
        x=x*p % m
    return out


def modscreen(P,w,budget):
    ms=(128,27,25,49)[:len(P)]
    ds=bands(len(P),w)
    cycles=[residues(p,math.prod(ms)//ms[r]) for r,p in enumerate(P)]
    cache={}
    out=[]
    for ks in cofactors(P,budget):
        for r in range(len(P)):
            if (r,ks[r]) not in cache:
                cache[r,ks[r]]={tuple(ks[r]*v % m for q,m in enumerate(ms) if q!=r) for v in cycles[r]}
        for d in ds:
            if all(tuple((d[r]-d[q])%m for q,m in enumerate(ms) if q!=r) in cache[r,ks[r]] for r in range(len(P))):
                out.append((ks,d))
    return out


@lru_cache(100000)
def rempart(n,i):
    q=math.comb(n,i)
    for p in primes(i-1):
        q//=p**vp(q,p)
    return q


def numerator_test(q,t):
    return t % q == 0


def bounded_quarter():
    examined=0
    survivors=[]
    for j in range(2,257):
        n0=max(2*j,(j*j+3)//4)
        for i in range(3,j):
            m=i-len(primes(i-1))
            I=1 if i in primes(i) else i
            v=j**i
            if n0**m*I>=v:
                continue
            upper=min(j*j,4099) if i in (4,6,8) else j*j
            t=math.comb(j,i)
            for n in range(n0,upper+1):
                if I*n**m>=v:
                    break
                examined+=1
                q=rempart(n,i)
                if numerator_test(q,t):
                    survivors.append((n,i,j,math.gcd(math.comb(n,j),q)))
    return examined,survivors


# END KERNEL
def ck(ok, tag):
    if not ok:
        raise ValueError(tag)


def test(name, v):
    if name == 'prefix':
        for T in ([0, 2, 5, 7], [1, 3, 6], [2, 4]):
            for s in range(9):
                ck(v['prefix'](T,s) == len(set(T).intersection(range(s,-1,-2))), name)
        for i in range(4,120):
            ck(v['cap'](i) == sum((s+1-1)//3 for s in (i-1,i-2)), name)
            k=sum(math.factorial(p-1)%p == p-1 for p in range(2,i))
            expected=(3*(i-k)>=2*i-1,i-k>(i-1)//3+(i-2)//3,9*k<=4*i)
            ck(v['row_class'](i)==expected, name)
    elif name == 'jets':
        for i, t, d, count in ((8,2,7,30),(14,1,7,99),(20,1,11,204)):
            P=v['CERT'][i]
            ns=v['nodes'](i)
            ck(set(ns)=={(a+b,a-b) for a in range(i) for b in range(i) if 3<=a+b<i} and len(ns)==count, name)
            C,W,U,q=v['norms'](P,d)
            ck(C==abs(P[-1][-1]) and W==max(3*a+b for a,b,c in P), name)
            ck(U==sum(Fraction(abs(c),1<<(30*b if b else 90)) for a,b,c in P[:-1]) and q==1<<30, name)
            ck(W<=3*d and U<C, name)
            m=i-len(v['primes'](i-1))
            ck((q*i)**(3*(m*t-d))>2**(m*t)*math.factorial(i-1)**t*(C+U),name)
            for s,u in ns:
                for x in range(t):
                    for y in range(t-x):
                        ck(v['jet'](P,s,u,x,y)==0, name)
        ck(v['jet'](((4,3,2),),2,-1,1,2)==-192, name)
    elif name == 'raw':
        for n in range(20,54):
            for i in (3,4,6,8):
                sp=v['slots'](n,i)
                for p in v['primes'](i-1):
                    s=sp[p]
                    z=max(p**v['vp'](n-x,p) for x in range(i))
                    ck((n-s)%z==0, name)
                    other=math.factorial(s)*math.factorial(i-1-s)
                    d=v['debit'](n,i,p,s)
                    ck(z*(p**v['vp'](other,p))==(p**d)*p**v['vp'](math.factorial(i),p),name)
                    ck(math.comb(n,i)%(p**(d+1))!=0,name)
                q=v['rough'](n,i)
                r=math.comb(n,i)
                for p in range(2,i+2):
                    while r%p==0:
                        r//=p
                ck(q==r,name)
    elif name == 'budget':
        for n in range(18,121):
            for i in (4,6,8,9):
                K,V,I=v['upper_factors'](n,i)
                sp=slots(n,i)
                N=math.prod(n-s for s in sp.values())
                ck(K*V==N and V==math.prod(p**vp(n-sp[p],p) for p in sp) and I==i,name)
        for r in range(30):
            ck(v['wheel'](r)==sum(p<=r for p in (1,7,11,13,17,19,23,29)),name)
        ck(v['residue4'](3,16,-5)=={3} and v['residue4'](3,5,3)=={1},name)
    elif name == 'quarter':
        for t,w in ((2,2),(3,2),(4,3)):
            b=v['bands'](t,w)
            ref={tuple(z-zs[0] for z in zs) for zs in product(range(w+1), repeat=t)}
            ck(set(b)==ref and len(b)==len(ref),name)
        P=(2,3,5)
        cs=set(v['cofactors'](P,8))
        ck(cs=={(a,b,c) for a,b,c in product(range(1,9),repeat=3) if a%2 and b%3 and c%5 and a*b*c<=8},name)
        for p,m in ((2,21),(3,40),(5,54)):
            ck(v['residues'](p,m)=={pow(p,j,m) for j in range(m+1)},name)
        res=v['modscreen']((2,3),3,3)
        ck(set(res)=={((1,k),(0,k)) for k in (1,2)}|{((3,1),(0,3))},name)
        for n in range(14,30):
            for i in (3,4,6,8):
                q=v['rempart'](n,i)
                ck(q==math.prod(p**vp(math.comb(n,i),p) for p in primes(n) if p>=i),name)
        ck(v['numerator_test'](3,6) and not v['numerator_test'](4,6),name)
    elif name == 'square':
        for d in range(1,15):
            P=v['weighted'](2*d)
            ck(max(2*a+b for a,b in P)<=2*d,name)
            ck(P[d,0]==(-1)**d*math.prod(range(1,2*d,2)),name)
            for n in (41,62,75):
                ck(v['evenform'](n,d)==coeffs(n,0,2*d),name)
                for h in (3,6):
                    ck(sum(c*n**a*h**b for (a,b),c in P.items())==coeffs(n,h,2*d),name)
    elif name == 'growth':
        for n in range(12,40):
            for i in (3,4):
                for L in range(1,22):
                    for K in (0,1,2):
                        want=(n-i+1)**i>n**K*L**(i+1)
                        ck(v['logfree'](n,i,L,K)==want,name)
                for h in range(n%2,n,2):
                    a=coeffs(n,h,i)//math.factorial(i)
                    b=coeffs(n,h,i+1)//math.factorial(i+1)
                    for R in (2,3,5,7):
                        ck(v['adjacent_transfer'](n,i,h,R)==(math.gcd(a,b)%R==0),name)
    elif name == 'linear':
        for n in range(1,22):
            for j in range(n//2+1):
                ff=[]
                for k in range(min(n,10)+1):
                    a=sum((-1)**u*math.comb(j,u)*math.comb(n-j,k-u) for u in range(k+1) if u<=j and k-u<=n-j)
                    F=v['coeffs'](n,n-2*j,k)
                    ck(F==a*math.factorial(k),name)
                    ff.append(F)
                ck(all(a or b for a,b in zip(ff,ff[1:])),name)
    elif name == 'pair':
        for n in range(19,133):
            for i in (4,6,8):
                x,y,a,b,K=v['pairdata'](n,i)
                ck(a==max((n-s)&(-(n-s)) for s in range(i)),name)
                B=max(3**v['vp'](n-s,3) for s in range(i))
                ck(b==B and x%a==0 and y%b==0 and x*y==K*a*b,name)
                share=v['pairshare'](x,y)
                r=x*y
                while r%2==0:
                    r//=2
                while r%3==0:
                    r//=3
                ck(share*r==x*y and share%(a*b)==0,name)
                ck(x!=y or K>=x,name)
        for i in (4,6,8):
            for a,b in ((1,2),(2,3),(5,9)):
                v1,v2=v['power_exp'](i,a,b)
                ck(v1*(i*b+2*a)==v2*2*i*b and v1<2*v2,name)
    elif name == 'top':
        ck(v["close_offsets"](3,{1},1)=={1},name)
        ck(v['close_offsets'](7,{1,7},7)=={-1,1},name)
        ck(v['close_offsets'](3,{1,3},5)=={-5,1},name)
        ck(v['close_offsets'](5,{1,5},5)=={-3,1},name)
        for j in range(3,20):
            for n in range(2*j,j*j+1):
                ck(v['top'](n,j)==(n>=(j*j+1)//2),name)
        for n,i,j in ((10,3,5),(28,5,14),(5,4,2),(9,4,0)):
            good=any(math.comb(n,i)%p==math.comb(n,j)%p==0 for p in primes(n) if p>=i)
            ck(v['witness'](n,i,j)==good,name)
    else:
        raise ValueError(name)

MUT = [
 ('prefix','(v-s) % 2 == 0','(v-s) % 2 == 1'),
 ('prefix','v <= s','v < s'),
 ('prefix','(i-2)//3','(i+1)//3'),
 ('prefix','2*i-1, i-k','2*i+1, i-k'),
 ('prefix','9*k <= 4*i','9*k < 4*i'),
 ('jets','range(3, i)','range(4, i)'),
 ('jets','s+1, 2)','s, 2)'),
 ('jets','math.comb(b, y)','1'),
 ('jets','s**(a-x)','s**a'),
 ('jets','3*a+b for','2*a+b for'),
 ('jets','Fraction(abs(c), q**(b or 3))','Fraction(c, q**(b or 3))'),
 ('jets','(0, 0, 4041923034699648000000)','(0, 0, 4041923034699648000001)'),
 ('jets','(0, 2, 12174658560)','(0, 2, 12174658562)'),
 ('jets','(0, 2, 173824885928042496000)','(0, 2, 173824885928042496002)'),
 ('raw','key=lambda s: vp(n-s, p)','key=lambda s: -vp(n-s, p)'),
 ('raw','-vp(i, p)-vp','-0-vp'),
 ('raw','-vp(math.comb(i-1, s), p)','-0'),
 ('raw','primes(i+1):','primes(i):'),
 ('linear','h*g-r*(n-r+1)*f','h*g+r*(n-r+1)*f'),
 ('linear','(n-r+1)*f','(n-r)*f'),
 ('linear','if k == 0:\n        return f','if k == 0:\n        return 0'),
 ('linear','range(1, k):','range(1, k-1):'),
 ('pair','(x//a)*(y//b)','(x//a)+(y//b)'),
 ('pair','3**vp(y, 3)','3**vp(x, 3)'),
 ('pair','f = x*y','f = x+y'),
 ('pair','3**vp(f, 3)','3**vp(f, 2)'),
 ('pair','2*i*w, i*w+2*v','2*i*w, i*w+v'),
 ('pair','2*i*w, i*w+2*v','i*w, i*w+2*v'),
 ('budget','A//V, V','A//V, A'),
 ('budget','p**vp(i,p) for p in sp','p for p in sp'),
 ('budget','math.gcd(k,30)==1','math.gcd(k,6)==1'),
 ('budget','range(1,r+1)','range(1,r)'),
 ('budget','pow(p,r,m)==t % m','pow(p,r,m)==-t % m'),
 ('budget','r in range(4) if pow','r in range(3) if pow'),
 ('quarter','range(-w,w+1)','range(-w+1,w+1)'),
 ('quarter','-min((0,)+d)<=w','-min((0,)+d)<w'),
 ('quarter','budget//k','budget'),
 ('quarter','if k % P[0]:','if k % P[-1]:'),
 ('quarter','x=x*p % m','x=(x+p) % m'),
 ('quarter','(d[r]-d[q])%m','(d[q]-d[r])%m'),
 ('quarter','ks[r]*v % m','v % m'),
 ('quarter','return t % q == 0','return t >= q'),
 ('quarter','for p in primes(i-1):\n        q//=','for p in primes(i):\n        q//='),
 ('square','n-2*z+2','n-2*z+1'),
 ('square','(-1)**d*math.prod(2*z-1','math.prod(2*z-1'),
 ('square','z.get((a+1,b),0)-r*c','z.get((a+1,b),0)+r*c'),
 ('square','r*(r-1)*c','r*(r+1)*c'),
 ('growth','% (R*math.factorial(k))','% R'),
 ('growth','k in (i,i+1)','k in (i,)'),
 ('growth','(n-i+1)**i >','(n-i)**i >'),
 ('growth','L**(i+1)','L**i'),
 ('top','width+1) if d','width) if d'),
 ('top','and d % p','and d % 2'),
 ('top','2*n >= j*j','2*n > j*j'),
 ('top','return g > 1','return g >= 1'),
]


def hygiene(path):
    b=path.read_bytes()
    ck(b'\r' not in b and not b.startswith(b'\xef\xbb\xbf') and max(map(len,b.splitlines()))<=240,'bytes')
    s=b.decode('utf-8')
    for x in ast.walk(ast.parse(s)):
        ck(not isinstance(x,ast.Assert),'assertion')
        ck(not isinstance(x,ast.Constant) or not isinstance(x.value,float),'literal')
        ck(not isinstance(x,ast.Attribute) or x.attr!='bit_count','API')
        ck(type(x).__name__!='Match','match')
        ck(not isinstance(x,ast.Div),'division')
        ck(not (isinstance(x,ast.BinOp) and isinstance(x.op,ast.Pow) and isinstance(x.right,ast.UnaryOp) and isinstance(x.right.op,ast.USub)),'negative pow')
    return s


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src=hygiene(Path(__file__)).split('# END KERNEL')[0]
    for k in ('prefix','jets','raw','linear','pair','top','budget','growth','square','quarter'):
        test(k,globals())
    killed={}
    for name,old,new in MUT:
        ck(src.count(old)==1,old)
        changed=src.replace(old,new)
        v={}
        exec(compile(changed,'<mutated>', 'exec'),v)
        try:
            test(name,v)
        except ValueError as err:
            ck(str(err)==name,'wrong rejection')
            killed[name]=killed.get(name,0)+1
        else:
            raise ValueError('accepted mutation '+old)
    triples=0
    for j in range(2,32):
        for n in range(max(2*j,(j*j+1)//2),j*j+1):
            for i in range(1,j):
                ck(witness(n,i,j),'finite top')
                triples+=1
    removed=[i for i in range(4,121) if not any(row_class(i)[:2])]
    ck(removed==[8,14,20],'exception groups')
    # On a defined near-miss filter, compare Lucas-based rough transfer with direct gcd.
    transfers=0
    for n in range(18,95):
        for i in range(3,min(9,n//2)):
            Q=rough(n,i)
            for j in range(i+1,n//2+1):
                # p>i+1 common factors are removed wholesale; the residual must transfer.
                R=Q
                for p in primes(n):
                    if math.comb(n,j)%p==0:
                        R//=p**vp(R,p)
                if R>1:
                    h=n-2*j
                    ck(adjacent_transfer(n,i,h,R),'adjacent transfer')
                    transfers+=1
    rs=[modscreen(P,i-1,(4**(i//2)-1)//i) for i,P in ((4,(2,3)),(6,(2,3,5)),(8,(2,3,5,7)))]
    ck(tuple(map(len,rs))==(3,1,0) and rs[1]==[((1,1,6),(0,-5,-2))],'modular survivors')
    total,last=bounded_quarter()
    ck(total==481855 and len(last)==1 and last[0][-1]>1,'upper quarter patch')
    print('Quarter-top modular counts:',tuple(map(len,rs)),'size candidates:',total,'direct gcd:',last)
    print('Taylor i=8/14/20: 90/99/204 coefficients vanish; prefix gaps:',removed)
    print('Direct upper-patch triples:',triples,'nontrivial normalized two-column transfers:',transfers)
    print('Source mutations rejected:',sum(killed.values()),sorted(killed.items()))


if __name__=='__main__':
    main()
