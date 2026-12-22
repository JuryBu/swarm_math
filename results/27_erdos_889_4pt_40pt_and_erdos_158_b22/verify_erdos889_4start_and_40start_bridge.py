import sys
from array import array
from math import gcd, isqrt
from pathlib import Path


def primes_through(limit):
    ok = bytearray([1]) * (limit + 1)
    ok[:2] = bytes(2)
    for i in range(2, isqrt(limit) + 1):
        if ok[i]:
            count = (limit - i*i) // i + 1
            ok[i*i::i] = bytes(count)
    return [p for p in range(2, limit + 1) if ok[p]]


def cap4(n):
    lo, hi = 0, 1
    while (hi+1)**3 <= n+3+hi:
        hi *= 2
    while hi-lo > 1:
        mid = (lo+hi)//2
        if (mid+1)**3 <= n+3+mid:
            lo = mid
        else:
            hi = mid
    return lo


def patch4(n):
    end = n + 3 + cap4(n)
    a, b, c = (array("I", [0])*(end+1) for k in range(3))
    for p in primes_through(end):
        for x in range(p, end+1, p):
            a[x], b[x], c[x] = p, a[x], b[x]
    reach = end+1
    lows = []
    for x in range(end, 0, -1):
        if c[x]:
            reach = min(reach, x-c[x]-2)
        if x <= n and reach > x:
            lows.append(x)
    return tuple(reversed(lows))


def masks4(p):
    return tuple(sum(1 << j for j in range((-v)%p, p+3, p)) for v in range(p))


def free4(palette):
    mod = 1
    states = {0: 0}
    for p in palette:
        row = masks4(p)
        fresh = {}
        for r, mask in states.items():
            for x in range(r, mod*p, mod):
                new = row[x%p]
                if not (new & mask):
                    fresh[x] = new | mask
        states = fresh
        mod *= p
    return states


def stages4(palette):
    mod = 30
    u, v = 1, 0
    out = []
    for i,p in enumerate(palette[3:], 3):
        f = p-i-3
        u, v = f*u, u+f*v
        mod *= p
        out.append((p, mod, u, v))
    return tuple(out)


def columns4(n, palette):
    seen, twice, thrice = 0, 0, 0
    for p in palette:
        new = masks4(p)[n%p]
        thrice |= twice & new
        twice |= seen & new
        seen |= new
    return seen, twice, thrice


def class4(palette):
    # For the small independent exact census cache the periodic per-prime rows.
    rows = [masks4(p) for p in palette]
    mod = 1
    for p in palette:
        mod *= p
    counts = [0, 0, 0, 0]
    for r in range(mod):
        one = two = three = 0
        for p,row in zip(palette,rows):
            m = row[r%p]
            three |= two & m
            two |= one & m
            one |= m
        cat = 3 if three else min(2, bin(two).count("1"))
        counts[cat] += 1
    return tuple(counts)


def anchors4(palette):
    # Only expand previously collision-free residues. Every failed lift is terminal.
    mod = 1
    free = {0:0}
    out = []
    for i,p in enumerate(palette):
        row = masks4(p)
        fresh = {}
        worst = 0
        fails = 0
        for r,old in free.items():
            for x in range(r,mod*p,mod):
                occupied = row[x%p]
                overlap = old & occupied
                if overlap == 0:
                    fresh[x] = old | occupied
                    continue
                costs = []
                for j in range(p+3):
                    if (overlap >> j) & 1:
                        rad = 1
                        for q in palette[:i+1]:
                            if (x+j)%q == 0:
                                rad *= q
                        costs.append(rad)
                worst = max(worst,min(costs))
                fails += 1
        mod *= p
        free = fresh
        out.append((p,len(free),fails,worst))
    return tuple(out)


def height4(y, radical=None):
    pal = primes_through(y)
    m = 1
    for p in pal:
        m *= p
    hmax = (m if radical is None else radical)**5
    kmax = 27*hmax + y-1
    t = kmax
    e = 1+5*(t+3)+5*t.bit_length()+t*kmax.bit_length().bit_length()
    j = e+(16*(e+8)).bit_length()
    return m,hmax,kmax,e,j


def triple4(z):
    return z*z+3, z*z-3*z+3, z*z+3*z+3


def bridge40(r, a, b, c):
    e = gcd(gcd(a-1, b-1), c-1)
    if not e or e%2 or (r+59)%13 == 0 or (r+59)%17 == 0:
        return ()
    odd = e
    while odd%2 == 0:
        odd //= 2
    two = 2*e//odd
    if two < 8 and c == 1:
        return ()
    ds = set()
    for d in range(1, isqrt(odd)+1):
        if odd%d == 0:
            ds.update((d, odd//d))
    return tuple(two*d for d in sorted(ds))


# A(1,1,1): exact subgroup-aware support and rational height bounds.
from itertools import product as forty_product
from math import isqrt as forty_isqrt

FORTY_K=1910
FORTY_M=223092870
FORTY_L=FORTY_M//30
FORTY_R=(1,9699691,38798761,58198141)
FORTY_BASE=(2,3,5)


def forty_image(v,mod,scale=1,cycle=0):
    z=1
    for a,b in zip(FORTY_BASE,v):
        e=b*scale
        if cycle:
            e=e%cycle
        z=z*pow(a,e,mod)%mod
    return z


def forty_kernel(s):
    gn=tuple(pow(a,12*s,FORTY_L) for a in FORTY_BASE)
    queue=[1]
    rep={1:(0,0,0)}
    rel=set()
    for x in queue:
        for j,g in enumerate(gn):
            y=x*g%FORTY_L
            v=tuple(rep[x][i]+int(i==j) for i in range(3))
            if y not in rep:
                rep[y]=v
                queue.append(y)
            else:
                r=tuple(a-b for a,b in zip(v,rep[y]))
                if any(r):
                    rel.add(r)
    return rep,sorted(rel)


def forty_candidates(s,rep,full_order):
    states=[]
    for r in FORTY_R:
        tar=((r+29)//30)%FORTY_L
        for v0 in forty_product(range(s),repeat=3):
            im=forty_image(v0,FORTY_L,12)
            target=tar*pow(im,full_order-1,FORTY_L)%FORTY_L
            if target in rep:
                v=tuple(x+s*y for x,y in zip(v0,rep[target]))
                states.append((r,v0,v,[[2,3,5] for i in range(4)]))
    return states


def forty_poly(i,w):
    if i==0:
        return (w-1)**2+1
    if i==1:
        return (w+1)**2+1
    if i==2:
        return (w*w-w)**2+(w-2)**2
    return (w*w+w)**2+(w+2)**2


def forty_primes():
    return [p for p in range(7,FORTY_K+1) if p%4==1 and all(p%d for d in range(2,forty_isqrt(p)+1))]


def forty_coset_roots(p,s,rel):
    gs={forty_image(v,p,s,p-1) for v in rel}-{1}
    h={1}
    queue=[1]
    for u in queue:
        for a in sorted(gs):
            t=u*a%p
            if t not in h:
                h.add(t)
                queue.append(t)
    allow=[set() for i in range(4)]
    for i in range(4):
        for z in range(1,p):
            if forty_poly(i,z)%p==0:
                allow[i].update(z*t%p for t in h)
    return allow


def forty_height(support):
    t=len(support)
    num=7*30**(t+3)*t**4*(forty_isqrt(t)+1)
    den=5
    for p in support:
        num*=max(10,7*p.bit_length())
        den*=10
    e=max(0,num.bit_length()-den.bit_length())
    while num>=den<<e:
        e+=1
    j=e+(16*(e+8)).bit_length()
    return t,e,j


def forty_census(s):
    full,rels=forty_kernel(1)
    rep,rel=forty_kernel(s)
    states=forty_candidates(s,rep,len(full))
    for p in forty_primes():
        allow=forty_coset_roots(p,s,rel)
        for r,v0,v,ss in states:
            x=forty_image(v,p,1,p-1)
            for i in range(4):
                if x in allow[i]:
                    ss[i].append(p)
    scores=[(max(forty_height(h)[2] for h in ss),r,v0,tuple(forty_height(h) for h in ss)) for r,v0,v,ss in states]
    lo=min(x[0] for x in scores)
    hi=max(scores)
    return len(full),len(rels),len(rep),len(rel),len(states),lo,hi


def forty_small_probe():
    rep,rel=forty_kernel(1)
    r0=forty_candidates(1,rep,len(rep))
    roots=forty_coset_roots(13,1,rel)
    return (len(rep),len(rel),tuple((r,v) for r,v0,v,ss in r0),
            tuple(tuple(sorted(a)) for a in roots),forty_height([2,3,5,13]))


from bisect import bisect_right as forty_bisect


def bridge_powers(a,limit):
    r=[1]
    while r[-1]<=limit//a:
        r.append(r[-1]*a)
    return r


def bridge_root(n,k):
    lo=0
    hi=1<<((n.bit_length()+k-1)//k)
    while lo+1<hi:
        mid=(lo+hi)//2
        if mid**k<=n:
            lo=mid
        else:
            hi=mid
    return lo


def bridge_order(g):
    tab={}
    x=1
    while x not in tab:
        tab[x]=len(tab)
        x=x*g%FORTY_L
    return tab


def bridge_votes(mm,ps):
    votes=[[] for i in range(40)]
    for p in ps:
        for j in range((29-mm)%p,40,p):
            votes[j].append(p)
    return votes


def bridge_remainder(m,j,vv):
    if len(vv)!=3 or j==29:
        return False
    z=m+j-29
    for p in vv:
        while z%p==0:
            z//=p
    return z>1


def bridge_expand(m,ps):
    votes=[[] for i in range(40)]
    for p in ps:
        for j in range((29-m)%p,40,p):
            v=votes[j]
            v.append(p)
            if len(v)>=4 or bridge_remainder(m,j,v):
                return True
    return False


def forty_bridge(hlo,hhi):
    ps=[p for p in range(2,98) if all(p%d for d in range(2,forty_isqrt(p)+1))]
    lo=0 if hlo==0 else bridge_root((10**hlo+29)//30,12)
    hi=bridge_root((10**hhi+29)//30,12)
    b2,b3,b5=[bridge_powers(a,hi) for a in FORTY_BASE]
    g=[pow(a,12,FORTY_L) for a in FORTY_BASE]
    tab=bridge_order(g[2])
    order=len(tab)
    bb=1
    for p in ps:
        bb*=p
    a2,a3,a5=[[pow(a,12*i,bb) for i in range(len(b))] for a,b in zip(FORTY_BASE,(b2,b3,b5))]
    inv2=[pow(g[0],(660-i%660)%660,FORTY_L) for i in range(len(b2))]
    inv3=[pow(g[1],(660-i%660)%660,FORTY_L) for i in range(len(b3))]
    cnt=[0]*4
    direct=[0]*4
    remainder=[0]*4
    bad=[]
    for u,x in enumerate(b2):
        for v,y in enumerate(b3):
            base=x*y
            if base>hi:
                break
            low=0 if hlo==0 else forty_bisect(b5,lo//base)
            high=forty_bisect(b5,hi//base)
            if low>=high:
                continue
            inv=inv2[u]*inv3[v]%FORTY_L
            for k,r in enumerate(FORTY_R):
                tar=((r+29)//30)*inv%FORTY_L
                if tar not in tab:
                    continue
                off=tab[tar]
                for t in range(low+(off-low)%order,high,order):
                    w=base*b5[t]
                    if w==1:
                        continue
                    cnt[k]+=1
                    mm=30*a2[u]*a3[v]*a5[t]%bb
                    votes=bridge_votes(mm,ps)
                    if any(len(vv)>=4 for vv in votes):
                        direct[k]+=1
                        continue
                    m=30*w**12
                    if any(bridge_remainder(m,j,vv) for j,vv in enumerate(votes)):
                        remainder[k]+=1
                    else:
                        bad.append((r,u,v,t))
    extra=[p for p in range(101,10001) if all(p%d for d in range(2,forty_isqrt(p)+1))]
    still=[]
    for r,u,v,t in bad:
        m=30*(2**u*3**v*5**t)**12
        if not bridge_expand(m,ps+extra):
            still.append((r,u,v,t))
    return order,tuple(cnt),tuple(direct),tuple(remainder),len(bad),tuple(still)


# END PRODUCTION


def forty_mut_signature():
    return (forty_small_probe(),
            forty_image((-1,0,0),13,1,12),
            tuple(forty_poly(i,3) for i in range(4)),
            tuple(forty_primes()),forty_height([2,3,5]+forty_primes()[:25]))


def bridge_mut_signature():
    return (tuple(bridge_powers(2,32)),bridge_root(81,4),
            tuple(tuple(v) for v in bridge_votes(30,[2,3,5,7])),
            bridge_remainder(30,29,[2,3,5]),
            bridge_remainder(60,29,[2,3,5]),
            bridge_remainder(60,28,[2,3,5]),
            bridge_remainder(2*2*3*3*5+29,0,[2,3,5]),
            bridge_remainder(2*3*5+29,0,[2,3,5]))

def probe4():
    pp = primes_through(19)
    state = free4(pp[:6])
    return (tuple(pp),tuple(primes_through(23)),tuple(cap4(n) for n in range(1,650)),
            tuple(patch4(n) for n in (25,26,27,28,29,30,31,40,180,511)),
            tuple(masks4(7)),tuple(sorted(state.items())),stages4(pp),
            tuple(columns4(n,pp) for n in range(100)),class4(pp[:4]),
            height4(13),height4(13,1430),anchors4(pp[:6]), tuple(triple4(z) for z in range(10)),
            tuple(bridge40(1,1+i,1+i,c) for i in (4,6,8,12,20,36,60,108,180) for c in (1,i+1)),
            bridge40(93933841,11,3,11))


def signature(tag):
    if tag=="4":
        return probe4()
    if tag=="40":
        return forty_mut_signature()
    if tag=="b":
        return bridge_mut_signature()
    if tag=="B":
        return forty_bridge(0,120)
    return forty_census(1)


# '@' interrupts each literal: old anchors occur in production only.
EDITS = [
    ('4','if o@k[p]]','if ok[p] @and p!=3]'),
    ('4','range(2, @limit + 1)','range(2@, limit)'),
    ('4','while (hi+1)*@*3 <= n+3+hi:','while (hi+1)@**3 < n+3+hi:'),
    ('4','if (mid+1)**@3 <= n+3+mid:','if (mid+1)**@3 < n+3+mid:'),
    ('4','end = n + @3 + cap4(n)','end@ = n'),
    ('4','a[x], b[x], c[x]@ = p, a[x], b[x]','a[x], b[x], c[@x] = p, p, b[x]'),
    ('4','reach = min(re@ach, x-c[x]-2)','reach = min(re@ach, x-c[x]-1)'),
    ('4','if x <= n an@d reach > x:','if x <= n an@d reach >= x:'),
    ('4','tuple(reve@rsed(lows))','tuple@(lows)'),
    ('4','range((-v)@%p, p+3, p)','range((-v)@%p, p+2, p)'),
    ('4','new = r@ow[x%p]','new = row@[(x+1)%p]'),
    ('4','if not (ne@w & mask):','if not (new @& mask & ~1):'),
    ('4','fresh[x] =@ new | mask','fresh[x] = new@ ^ (mask >> 1)'),
    ('4','f = @p-i-3','f = @p-i-2'),
    ('4','u, v = f@*u, u+f*v','u, v = f@*u, v+f*u'),
    ('4','out.append((p@, mod, u, v))','out.append((p@, mod, v, u))'),
    ('4','thrice |= @twice & new','thrice |= @seen & new'),
    ('4','twice |= @seen & new','twice |= @seen | new'),
    ('4','three |=@ two & m','three |=@ one & m'),
    ('4','cat = 3 if three else mi@n(2, bin(two).count("1"))','cat = 3 if three else mi@n(1, bin(two).count("1"))'),
    ('4','hmax = (m if radical i@s None else radical)**5','hmax = (m if radical i@s None else radical)**4'),
    ('4','kmax = 27*@hmax + y-1','kmax = 27*@hmax + y-2'),
    ('4','e = 1+5*(t+3)+5*t.bit_length()+@t*kmax.bit_length().bit_length()','e = 1+5*(t+3)+4*t.bit_length()+@t*kmax.bit_length().bit_length()'),
    ('4','overlap = ol@d & occupied','overlap = old @& occupied & ~1'),
    ('4','if (x+j)@%q == 0:','if (x+j)@%q != 0:'),
    ('4','worst = max(wo@rst,min(costs))','worst = min(wo@rst,min(costs))'),
    ('4','out.append((p,len(@free),fails,worst))','out.append((p,len(f@ree),fails+1,worst))'),
    ('4','j = e+(16*(e+8@)).bit_length()','j = e+(8*(e+8)@).bit_length()'),
    ('4','return z*z+3, z*z@-3*z+3, z*z+3*z+3','return z*z+3, z*z@-2*z+3, z*z+3*z+3'),
    ('4','e = gcd(gcd(a@-1, b-1), c-1)','e = gcd(gcd(a@-1, b-1), c+1)'),
    ('4','two = 2@*e//odd','two = @e//odd'),
    ('4','if two < 8 @and c == 1:','if two < 16@ and c == 1:'),
    ('4','ds.update((@d, odd//d))','ds.update@((d, odd))'),
    ('40','pow(a,12*@s,FORTY_L)','pow(a,6*s@,FORTY_L)'),
    ('40','e=e%@cycle','e=e%(c@ycle-1)'),
    ('40','rep[x][i]@+int(i==j)','rep[x][i]+@2*int(i==j)'),
    ('40','r=tuple(a-b for a,@b in zip(v,rep[y]))','r=tuple(a+b for a,@b in zip(v,rep[y]))'),
    ('40','tar=((r+29)/@/30)%FORTY_L','tar=((r+59)/@/30)%FORTY_L'),
    ('40','(w-1)@**2+1','(w-1)@**2+2'),
    ('40','(w*w-w)**@2+(w-2)**2','(w*w-w)**@2+(w-1)**2'),
    ('40','if p%4==@1 and all','if p%4==@3 and all'),
    ('40','range(7,F@ORTY_K+1)','range(17,@FORTY_K+1)'),
    ('40','allow[i].update(@z*t%p for t in h)','allow[i@].add(z)'),
    ('40','num*=max(10,7*@p.bit_length())','num*=max(10,6*@p.bit_length())'),
    ('40','j=e+(16*(e+8)@).bit_length()','j=e+(8*(e+8))@.bit_length()'),
    ('b','while r[-1]@<=limit//a:','while r[-1@]<limit//a:'),
    ('b','if mid@**k<=n:','if mid@**k<n:'),
    ('b','range((29-@mm)%p,40,p)','range((28-@mm)%p,40,p)'),
    ('b','if len(vv)!@=3 or j==29:','if len(vv)!@=3 or j==28:'),
    ('b','z=m+@j-29','z=m+@j-28'),
    ('b','while @z%p==0:','if z%@p==0:'),
    ('b','retur@n z>1','retur@n z>=1'),
    ('C','if x in @allow[i]:','if x in all@ow[(i+2)%4]:'),
    ('C','states=forty_candida@tes(s,rep,len(full))','states=forty_candidate@s(s,rep,len(full))[:1]'),
    ('B','cnt[@k]+=1','cnt[@k]+=2'),
    ('B','if w@==1:','if w<=@10**8:'),
    ('B','for t in range(low+(off@-low)%order,high,order):','for t in range(low+(off-@low)%order+1,high,order):'),
]

def require(ok,why):
    if not ok:
        raise RuntimeError(why)


def mutation_suite():
    src=Path(__file__).read_bytes().decode("utf-8")
    core=src.split("# END PRODUCTION")[0]
    keys={tag for tag,a,b in EDITS}
    gold={tag:signature(tag) for tag in keys}
    total=0
    for tag,left,right in EDITS:
        a,b=left.replace("@",""),right.replace("@","")
        require(src.count(a)==1 and core.count(a)==1,"nonunique production anchor "+repr(a))
        ns={"__name__":"variant"}
        exec(compile(src.replace(a,b),"<mutation>","exec"),ns)
        require(ns["signature"](tag)!=gold[tag],"surviving mutation "+repr(a))
        total+=1
    return total


def main():
    sys.stdout.reconfigure(encoding="utf-8",newline="\n")
    sys.stderr.reconfigure(encoding="utf-8",newline="\n")
    pp=primes_through(97)
    small=class4(primes_through(13))
    print("4pt census mod 30030 (0,1,2+,direct):",small)
    rows=stages4(pp)
    free=free4(primes_through(23))
    require(len(free)==47856 and 1 in free,"bad explicit CRT count")
    for p,m,u,v in rows:
        if p in (13,23,47,97):
            print("4pt p/M/U/V",p,m,u,v)
        if p==23:
            require(u==sum(not (x&1) for x in free.values()) and v==sum(bool(x&1) for x in free.values()),"CRT types")
    lows=patch4(2000000)
    require(len(lows)==113 and lows[-1]==13951 and sum(lows)==79484,"finite patch")
    print("4pt [1,2000000] all lows:",",".join(map(str,lows)))
    anchors=anchors4(primes_through(23))
    require(tuple(x[-1] for x in anchors)==(0,6,30,42,154,1430,3094,33915,48070),"first collision radicals")
    print("4pt first collision (p,free,fails,worst):",anchors)
    m,h,k,e,j=height4(23,48070)
    print("4pt y=23 explicit M,H,K,E,J:",m,h,k,e,j)
    require(all(a*b*c==x**6+27 for x in range(9) for a,b,c in [triple4(x)]),"sextic identity")
    rr=FORTY_R+(93933841,103633531,152131981)
    require(all((r+59)%13==8 and (r+59)%17==9 for r in rr),"small exceptions")
    print("40pt A111 E=60,108 orders:", bridge40(1,61,61,61),bridge40(1,109,109,109))
    for s,expected in [(1,(660,15,660,15,4,989,989)),(24,(660,15,55,8,4608,303,456))]:
        q=forty_census(s)
        require(q[:6]+(q[6][0],)==expected,"40pt support")
        print("40pt s=%d:"%s,q)
    value=forty_bridge(1200,2400)
    require(value==(660,(17747,17754,17752,17746),(6546,6627,6938,7186),(11182,11103,10806,10542),69,()),"bridge")
    print("40pt exact (10^1200,10^2400]:",value)
    print("production mutations killed:",mutation_suite())
    print("PASS e889_4st")


if __name__=="__main__":
    main()
