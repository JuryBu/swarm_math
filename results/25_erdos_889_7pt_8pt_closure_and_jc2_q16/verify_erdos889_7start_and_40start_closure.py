from math import gcd, isqrt
from collections import Counter,defaultdict
from functools import lru_cache
S7_T=7920
def s7_ptest(p):return all(p%d for d in range(2,isqrt(p)+1))
S7_P=[p for p in range(2,27001) if s7_ptest(p)]
@lru_cache(None)
def s7_fixed(S7_T):return tuple(p for p in S7_P if p>3 and pow(2,S7_T,p)==pow(3,S7_T,p)==1)
def s7_sat(d,ps):
    if not d:return False
    d=abs(d)
    for p in ps:
        while d%p==0:d//=p
    return d==1
def s7_find_base(S7_T, short):
    old = ((1, 5), (2, 4), (6931, 5), (6932, 4), (23101, 5))
    M=223092870
    p=S7_P[:9]
    a=[pow(2,i,M) for i in range(S7_T+1)]
    b=[pow(3,i,M) for i in range(S7_T+1)]
    index=defaultdict(list)
    for n,x in old:index[n+x].append((n,x))
    templates={i:[] for i in index}
    for i in range(1,61):
        for j in range(1,61):
            m=a[i]*b[j]%30030
            if m in templates:templates[m].append((i,j))
    out=[]
    old_bad=defaultdict(Counter)
    for m0,v in templates.items():
        for n,x in index[m0]:
            maxD=short-1-x
            dlist=range(-x,maxD+23)
            good=set()
            for m in range(m0,M,30030):
                for d in dlist:
                    w=sum((m+d)%p1==0 and p1>max(0,d-maxD) for p1 in p)
                    if w>=3 or (w==2 and s7_sat(d,p)):break
                else:good.add(m)
            for i,j in v:
                for k in range(i,S7_T+1,60):
                    for l in range(j,S7_T+1,60):
                        old_bad[n]['before']+=1
                        if a[k]*b[l]%M in good:
                            old_bad[n]['after']+=1;out.append((n,x,k,l))
    return out,old_bad
def s7_val2(x):
    while x%2==0:x//=2
    return x
@lru_cache(None)
def s7_ls(n,ps):return sum(1<<j for j,p in enumerate(ps) if pow(n%p,(p-1)//2,p)==p-1)
def s7_impossible(vals,qs,allowed):
    mask=sum(1<<j for j,p in enumerate(qs) if vals.get(p,0))
    target=sum(1<<j for j,p in enumerate(qs) if pow(vals.get(p,0),(p-1)//2,p)==p-1)
    piv={}
    for p in allowed:
        v=s7_ls(p,qs)&mask
        while v:
            j=v.bit_length()
            if j not in piv:piv[j]=v;break
            v^=piv[j]
    while target:
        j=target.bit_length()
        if j not in piv:return True
        target^=piv[j]
    return False
def s7_ordinary(a,b,x,short,S7_T):
    qs=s7_fixed(S7_T)
    res={p:pow(2,a,p)*pow(3,b,p)%p for p in (2,3)+qs}
    k0=short-1-x
    cols=defaultdict(list)
    for p,r in res.items():
        for d in range((-r+x)%p-x,min(350,p+k0),p):cols[d].append(p)
    if any(len(z)>=3 for z in cols.values()):return "ordinary"
    for d,z in cols.items():
        if len(z)!=2:continue
        allow=z+[p for p in S7_P if p<=d-k0 and (p not in res or (res[p]+d)%p==0)]
        if s7_impossible({p:(res[p]+d)%p for p in qs},qs,allow):return "char"
    return None
def s7_cyclo(a,b,x,short,S7_T):
    if (a-1)%6 or (b-1)%6:return None
    k=6-(short-1-x)
    # For >=3 distinct order witnesses, the first (order 4) may now be ineligible.
    s=s7_val2(gcd(gcd(a-1,b-1),S7_T))
    if sum(s % d == 0 and 4*d+1 > k for d in range(1, s+1, 2)) >= 3:
        return "zsig"
    qs=s7_fixed(S7_T//3)
    R={p:pow(2,(a-1)//3,p)*pow(3,(b-1)//3,p)%p for p in qs}
    # This uses an unconditionally >4 second factor, and missing p=5 for first when k>=5.
    second={p:(y*y-y+1)%p for p,y in R.items()}
    first={p:(y+1)%p for p,y in R.items()}
    if k>=5: # second already always contributes; first can be declared only via support over primes <=k.
        first_yes=[p for p,z in first.items() if p>k and z==0]
        if len(first_yes)>=2:return "cyclo"
        # if 1 known and no additional, first only supported by 2,5,p; second always disjoint and eligible (order12).
        if first_yes and s7_impossible(first,qs,[2,3,5]+first_yes):return "cyclo2"
        # if second has 2 and first is not <=k smooth, or second has 3 known.
        y=[p for p,z in second.items() if p>k and z==0]
        if len(y)>=3:return "cyclo"
        if len(y)>=2 and (first_yes or s7_impossible(first,qs,[2,3,5])):return "cyclo2"
    elif k<=4:
        for f in (first,second):
            y=[p for p,z in f.items() if z==0]
            if len(y)>=2:return "cyclo"
            if y and s7_impossible(f,qs,[2]+y):return "cyclo2"
    return None

def s7_ff(w):return (w*w-2*w+2,w*w+2*w+2,w**4-2*w**3+2*w*w-4*w+4,w**4+2*w**3+2*w*w+4*w+4)
@lru_cache(None)
def s7_poss(p,e):
    gs=(pow(2,e,p),pow(3,e,p))
    b=[1];seen={1}
    for x in b:
        for y in gs:
            z=x*y%p
            if z not in seen:seen.add(z);b.append(z)
    return tuple({i*h%p for i in range(p) if s7_ff(i)[k]%p==0 for h in b} for k in range(4))
def s7_aur(a,b,x,short,S7_T):
    # m=h u^12; evaluate large-offset 64h; check root possibility for all small p.
    aa=1+(a-1)%12;bb=1+(b-1)%12
    h=2**aa*3**bb
    if h!=6:return None
    e=S7_T//12
    k=64*h-(short-1-x)
    ps=[p for p in S7_P if 5<=p<=k]
    qs=s7_fixed(e)
    now={p:pow(2,(a-aa)//12,p)*pow(3,(b-bb)//12,p)%p for p in set(ps+list(qs))}
    good=0
    for i in range(4):
        vals={p:s7_ff(now[p])[i]%p for p in qs}
        if any(p>k and z==0 for p,z in vals.items()):good+=1;continue
        cand=[2,3]+[p for p in ps if now[p] in s7_poss(p,e)[i]]
        if s7_impossible(vals,qs,cand):good+=1
    if good>=3:return "aur"
    return None

def s7_spec(a,b,x,w,S7_T):
    j1,j2=(a-1)%12+1,(b-1)%12+1
    if j1!=j2:return None
    if j1==7:
        # m≡6936 mod 30030 implies m+6≡2 mod 5. Three factors odd, 1 mod 3, all >1.
        if (pow(2,a,5)*pow(3,b,5)+6)%5 and 6-(w-1-x)<=5:
            return 'triple6'
    if j1==9:
        e=S7_T//12; qs=s7_fixed(e)
        for A, B, power, shift in ((108, 18, 2, 8),):
            k=shift-(w-1-x)
            def trip(z):
                v = A*z**4+1
                return (v-B*z**power, v, v+B*z**power)
            def may(p,j):
                wp=pow(2,(a-9)//12,p)*pow(3,(b-9)//12,p)%p
                gs=pow(2,e,p),pow(3,e,p); vals=[wp]; seen={wp}
                for v in vals:
                    if trip(v)[j]%p==0:return True
                    for g in gs:
                        z=v*g%p
                        if z not in seen:seen.add(z);vals.append(z)
                return False
            target={p:trip(pow(2,(a-9)//12,p)*pow(3,(b-9)//12,p)%p) for p in qs}
            successes=[]
            for j in range(3):
                vals={p:z[j]%p for p,z in target.items()}
                if any(p>k and v==0 for p,v in vals.items()):
                    successes.append(True);continue
                allowed=[2,3]+[p for p in S7_P if 5<=p<=k and may(p,j)]
                successes.append(s7_impossible(vals,qs,allowed) or (shift==8 and not (set(allowed)-{2,3})))
            if all(successes):return 'triple8'
    return None

def s7_replay(period=7920, factors=(1, 2, 3)):
    width = 7
    remaining, base = s7_find_base(period, width)
    keys = sorted(base)
    phases = [tuple(base[k]['after'] for k in keys)]
    steps = []
    for factor in factors:
        new_period = period*factor
        classes = defaultdict(Counter)
        left = []
        for n, x, a, b in remaining:
            for i in range(factor):
                for j in range(factor):
                    na, nb = a+i*period, b+j*period
                    reason = (s7_ordinary(na,nb,x,width,new_period) or s7_cyclo(na,nb,x,width,new_period)
                              or s7_aur(na,nb,x,width,new_period) or s7_spec(na,nb,x,width,new_period))
                    classes[n][reason] += 1
                    if not reason:
                        left.append((n,x,na,nb))
        phases.append(tuple(classes[n][None] for n in keys))
        counts=Counter()
        for c in classes.values():
            counts.update(c)
        steps.append(dict(counts))
        remaining=left
        period=new_period
    return tuple(keys), tuple(phases), tuple(steps)
from math import prod
from itertools import product
import ast
import hashlib
import sys
from pathlib import Path

C40=6313843404
MOD40=223092870
BASE40=(1,9699691,24272431,38798761,58198141,93933841,103633531,152131981)

def subgroup(gens,mod):
    visited={1}
    queue=[1]
    for t in queue:
        for g in gens:
            new=t*g%mod
            if new not in visited:
                visited.add(new)
                queue.append(new)
    return visited

def phase40(period,roots=BASE40):
    mod=MOD40//30
    gens=[pow(p,period,mod) for p in (2,3,5)]
    group=subgroup(gens,mod)
    labels=defaultdict(list)
    for n in roots:
        for y in group:
            labels[(n+29)*y%mod].append(n)
    ans={n:[] for n in roots}
    for abc in product(range(period),repeat=3):
        m=prod(pow(p,v,mod) for p,v in zip((2,3,5),abc))%mod
        for n in labels[m]:
            ans[n].append(abc)
    return tuple(tuple(ans[n]) for n in roots)

def scale40(exps):
    h=prod(p**a for p,a in zip((2,3,5),exps))
    s=2 if exps[0]>=6 else 1
    shift=64*h//s**12
    return h,s,shift,max(0,shift-10)

def factors40(w):
    t=w*w
    return ((w-1)**2+1,(w+1)**2+1,t*t-2*w*t+2*t-4*w+4,t*t+2*w*t+2*t+4*w+4)

def sqsplit(t):
    return (t-2,t+2)

def powers40(p,bound):
    a=1
    while a<=bound:
        yield a
        a*=p

def witness40(v,k,r):
    count=0
    for p in S7_P:
        if v%p==0:
            count+=int(p>k)
            while v%p==0:
                v//=p
        if count>=r or (count==r-1 and v>1 and p>=k):
            return True
        if v<=1:
            break
    return False

def patch40(limit,roots=BASE40):
    counts=Counter()
    mx=-1
    cap=limit+29
    for a in powers40(2,cap//30):
        for b in powers40(3,cap//(30*a)):
            head=30*a*b
            for c in powers40(5,cap//head):
                n=head*c-29
                if n<1052 or n%MOD40 not in roots:
                    continue
                counts[n%MOD40]+=1
                for j in range(40):
                    if witness40(n+j,0,4):
                        mx=max(mx,j)
                        break
                else:
                    raise ValueError(('finite40',n))
    return tuple(counts[r] for r in roots),mx

def exact_low(start,width,r):
    for b in range(start,start+width):
        k=0
        while (k+1)**r<=b+k:
            v=b+k
            votes=0
            for p in S7_P:
                if p*p>v:
                    votes+=int(v>1 and v>k)
                    break
                if v%p==0:
                    votes+=int(p>k)
                    while v%p==0:v//=p
            if votes>=r:return False
            k+=1
    return True

def patch_width(width,start,cap):
    seen=0
    largest=-1
    for a in powers40(2,(cap+5)//6):
        for b in powers40(3,(cap+5)//(6*a)):
            m=6*a*b
            for n in range(max(start,m-5),min(cap,m)+1):
                seen+=1
                for j in range(width+5):
                    k=max(0,j-width+1)
                    if witness40(n+j,k,3):
                        largest=max(largest,k)
                        break
                else:raise ValueError(('finite_width',width,n))
    return seen,largest

def initial(width):
    ps=(2,3,5,7,11,13)
    eligible=set()
    for a in range(1,61):
        for b in range(1,61):
            eligible.add(pow(2,a,30030)*pow(3,b,30030)%30030)
    winners=[]
    raw=0
    for n in range(30030):
        c=(-n)%6
        for j in range(width+12):
            k=max(0,j-width+1)
            votes=sum((n+j)%p==0 and p>k for p in ps)
            if votes>=3 or (votes==2 and s7_sat(j-c,ps)):
                break
        else:
            raw+=1
            if (n+c)%30030 in eligible:
                winners.append(n)
    return raw,tuple(winners)

def small_degrees(degree):
    small=[]
    for a in powers40(2,isqrt(C40)):
        for b in powers40(3,isqrt(C40)//a):
            for c in powers40(5,isqrt(C40)//(a*b)):
                x=a*b*c
                if (30*pow(x,degree,MOD40)-29)%MOD40 in BASE40:
                    small.append(x)
    return sorted(small)

def order_lift(g):
    if g<=0 or g%2:
        return ()
    q=1
    while not g%2:
        q*=2
        g//=2
    return tuple(2*q*e for e in range(1,g+1) if not g%e and 2*q*e>=20)

def bridge_params(y,r):
    power=3**r
    core=4**(y*(power-1))
    return power,core,core+y

def bridge_orders(r):
    return tuple(2*3**i for i in range(1,r+1))

def majorant(k):
    return (60*k)**(k+10)

def replay40(period,limit):
    rows=phase40(period)
    forms=tuple(tuple(scale40(z)[3] for z in blocks) for blocks in rows)
    result=patch40(limit)
    return forms,result

def powerseed(degree,exps):
    return (30*prod(pow(p,degree*a,MOD40) for p,a in zip((2,3,5),exps))-29)%MOD40

def nprime(y,p,s,limit):
    palette=[q for q in S7_P if q<=y]
    exponent=prod(q-1 for q in palette)*3**s
    return tuple(pow(p,exponent,q) for q in palette),tuple(q for q in S7_P if q<=limit and pow(p,exponent,q)==q-1)

def tcheck(w):
    negative=36*w**4-36*w**3+18*w*w-6*w+1
    mid=36*w**4+1
    positive=36*w**4+36*w**3+18*w*w+6*w+1
    q=108*w**4+1
    return 6*negative*mid*positive,8*(q-18*w*w)*q*(q+18*w*w)

# END COMPUTATIONAL CORE
S7_MUTATIONS=(
    ('p>3 and pow(2,S7_T,p)', 'p>23 and pow(2,S7_T,p)', 's7_fixed(660)'),
    ('while d%p==0:d//=p', 'if d%p==0:d//=p', 's7_sat(18,(2,3))'),
    ('if w>=3 or (w==2 and s7_sat(d,p))', 'if w>=4 or (w==2 and s7_sat(d,p))', 'len(s7_find_base(60,7)[0])'),
    ('while x%2==0:x//=2', 'while x%4==0:x//=2', 's7_val2(20)'),
    ('==p-1)\ndef s7_impossible', '==1)\ndef s7_impossible', 's7_ls(2,(5,7,13))'),
    ('v=s7_ls(p,qs)&mask', 'v=s7_ls(p+2,qs)&mask', 's7_impossible({5:2},(5,),[2])'),
    ('if any(len(z)>=3 for z in cols.values())', 'if any(len(z)>=4 for z in cols.values())', 's7_ordinary(1,361,5,7,7920)'),
    ('if len(z)!=2:continue', 'if len(z)!=3:continue', 's7_ordinary(1,2701,5,7,7920)'),
    ('4*d+1 > k for d in range', '4*d+1 > k+10000 for d in range', 's7_cyclo(1,1,5,7,7920)'),
    ('if (a-1)%6 or (b-1)%6', 'if (a-1)%18 or (b-1)%18', 's7_cyclo(13,577,5,7,7920)'),
    ('w*w-2*w+2,w*w+2*w+2', 'w*w-2*w+1,w*w+2*w+2', 's7_ff(2)'),
    ('gs=(pow(2,e,p),pow(3,e,p))', 'gs=(pow(2,e,p),1)', 'tuple(s7_poss(p,e) for p in (5,7,11,13,17,19,23,29,31) for e in (1,2,3,4,6,12))'),
    ('if good>=3:return "aur"', 'if good>=4:return "aur"', 's7_aur(1,361,5,7,7920)'),
    ('6-(w-1-x)<=5', '6-(w-1-x)<5', 's7_spec(7,1699,5,7,7920)'),
    ("if all(successes):return", "if sum(successes) >= 4:return", "s7_spec(9,645,5,7,7920)"),
)
EXTRA=(
    ('prod(q-1 for q in palette)*3**s','prod(q-1 for q in palette)*2**s','nprime(5,7,3,27000)'),
    ('pow(p,exponent,q)==q-1','pow(p,exponent,q)==1','nprime(5,7,3,27000)'),
    ('for i in range(factor):','for i in range(1,factor):','s7_replay(60,(1,))'),
    ('if not reason:\n','if reason:\n','s7_replay(60,(1,2))'),
    ('new=t*g%mod','new=(t+g)%mod','subgroup((4,),15)'),
    ('for g in gens:', 'for g in gens[:1]:','subgroup((2,3),7)'),
    ('labels[(n+29)*y%mod]', 'labels[(n+28)*y%mod]','phase40(12)'),
    ('product(range(period),repeat=3)', 'product(range(1,period),repeat=3)','phase40(12)'),
    ('2 if exps[0]>=6', '2 if exps[0]>=8','scale40((7,7,7))'),
    ('max(0,shift-10)','max(0,shift-11)','scale40((1,1,1))'),
    ('t*t-2*w*t+2*t-4*w+4','t*t-2*w*t+2*t-3*w+4','factors40(5)'),
    ('(w-1)**2+1,(w+1)**2+1','(w-1)**2+2,(w+1)**2+1','factors40(7)'),
    ('(t-2,t+2)','(t-1,t+2)','sqsplit(30)'),
    ('while a<=bound:', 'while a<bound:','tuple(powers40(5,125))'),
    ('if count>=r or','if count>=r-1 or','witness40(2*3*7,3,2)'),
    ('count+=int(p>k)', 'count+=int(p>=k)','witness40(2*3*7,3,2)'),
    ('counts[n%MOD40]+=1', 'counts[n%MOD40]+=2','patch40(10**90)'),
    ('mx=max(mx,j)','mx=max(mx,j+1)','patch40(10**90)'),
    ('for b in range(start,start+width):','for b in range(start,start+width-1):','exact_low(211,9,3)'),
    ('votes+=int(v>1 and v>k)','votes+=int(v>1 and v>k+500)','tuple(exact_low(n,1,3) for n in range(20,90))'),
    ('max(start,m-5)', 'max(start,m-4)','patch_width(7,213,10000)'),
    ('largest=max(largest,k)','largest=max(largest,k+1)','patch_width(6,214,10000)'),
    ('c=(-n)%6','c=(-n)%5','initial(7)'),
    ('votes==2 and s7_sat(j-c,ps)','votes==2 and s7_sat(j+c,ps)','initial(6)'),
    ('30*pow(x,degree,MOD40)-29','30*pow(x,degree,MOD40)-28','small_degrees(30)'),
    ('small.append(x)','small.append(x*x)','small_degrees(70) + small_degrees(30) + small_degrees(6)'),
    ('2*q*e>=20','2*q*e>20','order_lift(70)'),
    ('while not g%2:', 'while not g%4:','order_lift(70)'),
    ('4**(y*(power-1))','4**(y*(power-2))','bridge_params(3,3)'),
    ('core+y','core-y','bridge_params(4,4)'),
    ('2*3**i for i in range(1,r+1)','2*3**i for i in range(r)','bridge_orders(4)'),
    ('(60*k)**(k+10)','(60*k)**(k+9)','majorant(7)'),
    ('scale40(z)[3] for z in blocks','scale40(z)[2] for z in blocks','replay40(12,10**90)'),
    ('result=patch40(limit)','result=patch40(limit//10**16)','replay40(12,10**90)'),
    ('degree*a,MOD40','degree+a,MOD40','powerseed(70,(22,2,10))'),
    ('36*w**4+36*w**3+18*w*w+6*w+1','36*w**4+36*w**3+18*w*w+5*w+1','tcheck(2)'),
    ('8*(q-18*w*w)*q*(q+18*w*w)','8*(q-18*w*w)*q*(q+17*w*w)','tcheck(3)'),
)

def need(x,why):
    if not x:raise ValueError(why)

def mutations(src):
    hits=0
    for j,(old,new,expr) in enumerate(S7_MUTATIONS+EXTRA):
        need(src.count(old) == 1,('anchor',j,old))
        ns={'__name__':'e889_7st_mutant'}
        exec(compile(src.replace(old,new,1),'e889_7st_mutant','exec'),ns)
        prev=eval(expr,globals())
        after=eval(expr,ns)
        need(prev!=after,('mutant survived',j,expr))
        hits+=1
    return hits

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw=Path(__file__).read_bytes()
    src=raw.decode('utf-8')
    need(not raw.startswith(b'\xef\xbb\xbf') and b'\r' not in raw and max(map(len,raw.splitlines()))<=240,'source encoding')
    tree=ast.parse(src,feature_version=9)
    for node in ast.walk(tree):
        need(not isinstance(node,ast.Assert) and type(node).__name__!='Match','syntax')
        need(not (isinstance(node,ast.Attribute) and node.attr=='bit_count'),'API')
        need(not (isinstance(node,ast.Constant) and isinstance(node.value,float)),'float')
        need(not (isinstance(node,ast.BinOp) and isinstance(node.op,ast.Pow) and isinstance(node.right,ast.UnaryOp)),'negative power')
    for w,count,fit,maximum in ((6,46,2499,3),(7,9,2500,2)):
        rawcount,rows=initial(w)
        need(rawcount==count and len(rows)==(22 if w==6 else 5),'initial')
        need(patch_width(w,220-w,52*C40)==(fit,maximum) and exact_low(219-w,w,3),'small widths')
    keys,phases,steps=s7_replay()
    need(keys==initial(7)[1] and phases==((13200,13200,7260,7260,13860),(70,6,0,0,0),(8,0,0,0,0),(0,0,0,0,0)),'7 phases')
    print('width7:',phases,'finite=2500,last_bad=212,k<=383')
    print('width7 certificates:',tuple(sorted(x.items(),key=lambda t:str(t[0])) for x in steps))
    print('width6:',initial(6),'finite=2499,last_finite_bad=213')
    forms,patch=replay40(12,10**120)
    u=(1910,341718740);v=(125971199990,42187499990)
    need(forms==(u,u,(99999990,72890),u,u,v,v,v) and patch==((6,6,4,8,3,5,2,6),7),'40 tables')
    need(exact_low(1051,40,4),'40 endpoint')
    for w in range(1,18):
        need(prod(factors40(w))==w**12+64,'quartic identity')
        need(tcheck(w)==(6**7*w**12+6,6**9*w**12+8),'three-factor identities')
        need(prod(sqsplit(w))==w*w-4,'square split')
    need(small_degrees(30)==[1,324,4096] and small_degrees(70)==[1],'small powers')
    for w in (324,4096):
        need(not s7_sat(w*w+1,tuple(p for p in S7_P if p<=20)),'small fourth-order factor')
    seeds=((0,0,0),(27,9,9),(6,6,6),(12,24,0),(22,8,4),(22,2,10),(7,17,1))
    need(tuple(powerseed(70,z) for z in seeds)==tuple(n for n in BASE40 if n!=24272431),'70 classes')
    need(order_lift(70)==(20,28,140) and order_lift(30)==(20,60),'primitive levels')
    need(bridge_orders(3)==(6,18,54) and bridge_params(3,2)==(9,4**24,4**24+3),'bridge')
    print('width40 phase bounds:',forms,'finite:',patch,'full class=24272431')
    print('70th-power subfamilies:',tuple(powerseed(70,z) for z in seeds),'k=20; exact H12 group:',len(subgroup(tuple(pow(p,12,MOD40//30) for p in (2,3,5)),MOD40//30)))
    prime_sample=nprime(5,7,3,27000)
    need(prime_sample==((1,1,1),(2,17,433,2161,19009)),'fixed N power example')
    print('prime-power N example: 7^216+1 primes <=27000:',prime_sample[1])
    print('mutations killed:',mutations(src.split('# END COMPUTATIONAL CORE',1)[0]))

if __name__=='__main__':
    main()
