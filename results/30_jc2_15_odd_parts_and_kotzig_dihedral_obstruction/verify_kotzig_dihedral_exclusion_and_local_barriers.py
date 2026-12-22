"""stage offline integer certificate checker. No solver or trainer imports."""
import argparse
import base64
import collections
import hashlib
import inspect
import itertools
import json
import math
import sys
import zlib

PACK = (
    'c-n=S)waVx2u17e?(XiluJHfAbdxkq29kDO^0*f;yKq)p?M}DX9}Gw1$#gbfELZEzcK5eG98c%V^>%+eUk<0s?eY5jfnX>ciN@lIWGbD>=JJ'
    'JNsa&bn>WwA>G#m9=wNfq>3;A3&lTKkG9*ai8p<ux8^LpGa=j-{n->#SQ>3G=x?Y5isYPp!trjzk#IOzAfop#HS>~^5tq9jZuDaq;hO>(8xF'
    'Q`C~gi1|>q?Gi7<jKBy@Gi|Hq1K&1(wh51^5s7~_%!(;p*|;rq>ssl6eyaNfjO=>35|*CBxB%=6e^3AfjD@Tgu>ftB;n}<Qlv_I1p0){1`-P'
    't5|KbB#p=9A;4&cdDamwFNQtI(TEMkJ=2M#K<Vv;erUhIpWIko7PMNO#+<^;<%%{94L9TB%EtLdZP-H$8&8I62d5<Ouxa!D!Dt`uE8fW=WMj'
    '!!K9hpzn_n0cvA{U*Ifd6Qa`BYb%tIexiPeuYR6f&Qh^;%=emz0$RTqv}xsdcZ*mz0$RTqvYIb++o4FDWYtxKJos(EEGy_>!`cfD47@+YJsM'
    '9$!*c5^$mLGx5>Mtc))yD+#zz_@2|`B3i|ll$8WrC{(+fF{}8JvXX!ch4<Uy!B;U?!Ab%y6s}$_<ZH@$`#1@hP#dT6MZTu&t|%n|(O~D+c*x'
    'h3{XG^*AUxjQtMibrsc)CvB!MyVqu;0u`I`Ek5k4f)2Xzh#G9X`5ztYB=1X_F7Fp&ZIn);nvR1zpf-J?tf<ZDWnfSL`cKjZCstJ)~nij{mRT'
    'S(`UnK(uh;aD)@4|xM_pVI>_hb&DsQ_8p5VI+*FL=t#hztdDZqw(53Mna_~fdoF!uQb)o>AdcMkx=W-AVI+QJx%osMrHjGBcVPgodlu4w=^{'
    '@36%{ejD*I-H4;QZ_E&veAw7;~jD*75DI|#5-r{ME^*CKH5)unikg&O+^M++w^A#f@^$AjzySHrFOl!GeB&0q;hFz<5$9C@P9U~$233BAdY<'
    'u<@=&;>05>lU_AS{Ew!M6-_`a3cbQlFq?{Dcpq?-}TFI5QGbpP-^IgVW?!2D+WDjD*xDsA+5EGW(r@9+x{KA@vCw%7VHrWEtpndomJIpP<!v'
    'tUA&R<a{_738_!;+6<s4%|Py#i;<96;M^%+7)Uda*Xdy-6yDCg*LX0JW+1=1g9!<ZiF=Pa4<^zK6nt-UfrR>;{Aa@jm`O8G_;VKw5^CKAuYw'
    'D(kY=E$d0})CDm8`g#06MMGf-T-RT>E|(I-+DU?a^yNqY4ZQrzKrA$0+E(hQWQSI?Prsb8cnz+RexvgGQeJ#QXT7vLz(KzZR-WqltWQWxMX%'
    '|J!t!sG*HWk_9st26_Z^}A3EiB}Y<3vicapsKdb%Mo(>!bn|!r!)iAl^tA-(FBx=B6R^A(*Kj1)q3I|uFH!G'
)


def need(ok, why):
    if not ok:
        raise ValueError(why)


def cp():
    b = zlib.decompress(base64.b85decode(PACK))
    return [list(b[i:i+70]) for i in range(0,len(b),70)]


def valid(a):
    n = len(a)+1
    if any(len(r) != n for r in a):
        return False
    if any(type(y) is not int or not 0 <= y < n or x == y or r[y] != x for r in a for x,y in enumerate(r)):
        return False
    return all(len({r[x] for r in a}) == n-1 for x in range(n))


def parts(a,b):
    left = set(range(len(a)))
    out = []
    while left:
        todo = [min(left)]
        left.remove(todo[0])
        seen = []
        while todo:
            x = todo.pop()
            seen.append(x)
            for y in (a[x], b[x]):
                if y in left:
                    left.remove(y)
                    todo.append(y)
        out.append(tuple(sorted(seen)))
    return tuple(out)


def single(a,b):
    x = b[a[0]]
    k = 2
    while x:
        x = b[a[x]]
        k += 2
    return k == len(a)


def orb_pairs(p):
    rest = set(itertools.combinations(range(len(p)),2))
    spans = []
    while rest:
        i,j = min(rest)
        q = (i,j)
        orbit = []
        while q in rest:
            rest.remove(q)
            orbit.append(q)
            q = tuple(sorted((p[q[0]], p[q[1]])))
        spans.append(((i,j),len(orbit)))
    return spans


def wheels(a):
    n = len(a)+1
    v = n-2
    g = [(x+2)%v if x<v else x for x in range(n)]
    gi = [g.index(x) for x in range(n)]
    colors = [a.index([g[r[gi[x]]] for x in range(n)]) for r in a]
    return g,colors


def spectrum(a):
    hist = collections.Counter()
    deg = [0]*len(a)
    for i,j in itertools.combinations(range(len(a)),2):
        sizes = tuple(sorted(len(c) for c in parts(a[i],a[j])))
        hist[sizes] += 1
        if len(sizes)>1:
            deg[i] += 1
            deg[j] += 1
    return hist, sorted(deg)


def trades(a, reps):
    allv, singles = collections.Counter(),collections.Counter()
    for (i,j),w in reps:
        l,r = a[i],a[j]
        cc = parts(l,r)
        if len(cc) == 1:
            continue
        other = [b for t,b in enumerate(a) if t not in (i,j)]
        base = sum(single(p,h) for p in (l,r) for h in other)
        for mask in range(1,1<<(len(cc)-1)):
            x,y = l[:],r[:]
            for k,c in enumerate(cc[1:]):
                if mask & (1<<k):
                    for t in c:
                        x[t],y[t] = y[t],x[t]
            change = sum(single(p,h) for p in (x,y) for h in other)-base
            allv[change] += w
            ct = bin(mask).count("1")
            if min(ct,len(cc)-ct)==1:
                singles[change] += w
    return allv,singles


def stars(a,u,v):
    inv = {r[v]:i for i,r in enumerate(a)}
    fixed = inv[u]
    pi = [inv[r[u]] if r[u]!=v else fixed for r in a]
    left = set(range(len(a)))-{fixed}
    out = []
    while left:
        x = min(left)
        group = []
        while x in left:
            left.remove(x)
            group.append(x)
            x = pi[x]
        out.append(group)
    return out


def starweight(a,u,v,cs):
    alt = [r[:] for r in a]
    for r in alt:
        x,y = r[u],r[v]
        if x!=v:
            r[u],r[v],r[x],r[y] = y,x,v,u
    mat = [[0]*len(cs) for g in cs]
    for i,g in enumerate(cs):
        for j in range(i):
            z = sum(single(alt[c],a[d])-single(a[c],a[d]) for c in g for d in cs[j])
            mat[i][j] = mat[j][i] = z
    return mat


def cutopt(W):
    k = len(W)
    need(k>=2,"trivial quotient")
    order = sorted(range(k),key=lambda i:-sum(abs(x) for x in W[i]))
    w = [[W[i][j] for j in order] for i in order]
    best = max(sum(t) for t in w)
    tail = [sum(max(0,w[i][j]) for i in range(l,k) for j in range(l,i)) for l in range(k+1)]
    def walk(bits,tot):
        nonlocal best
        l = len(bits)
        if l==k:
            if any(bits):
                best = max(best,tot)
            return
        costs = [[sum(w[i][j] for j in range(l) if bits[j]!=c) for c in (0,1)] for i in range(l,k)]
        if tot+tail[l]+sum(max(t) for t in costs)<=best:
            return
        for c in (0,1):
            walk(bits+[c],tot+costs[0][c])
    walk([0],0)
    return best


def staropt(a,vs):
    metrics = collections.Counter()
    total = 0
    for (u,v),t in vs:
        cs = stars(a,u,v)
        if len(cs)<2:
            continue
        W = starweight(a,u,v,cs)
        total += t*((1<<(len(cs)-1))-1)
        metrics[cutopt(W)] += t
    return total,metrics


def profile(n,p):
    f = n%p
    if f>2:
        return []
    if f:
        return [(f,f-1)]
    m = n//p
    mx = m-1 if m>2 else n-1
    return [(0,r) for r in range(p-1,mx+1,p)]


def ref_bounds(n,p,profiles):
    # f=0, odd n/2, >2 full vertex p-orbits; both counts are upper bounds.
    out = []
    for f,r in profiles:
        if f!=0:
            continue
        free = n//(2*p)
        x = min(r,free) if free%2 else r
        out.append(x+(n-1-r)//p)
    return out


def flipsys(a):
    n = len(a)+1
    v = n-2
    d = v//2
    def lab(x,y):
        return min(tuple(sorted(((x+2*t)%v,(y+2*t)%v))) for t in range(d))
    edges = {}
    for c in (0,1):
        for x,y in enumerate(a[1+c*d]):
            if x<y<v:
                key = lab(x,y)
                need(key not in edges,"repeated base edge orbit")
                mask = (1<<(c*d+x%d))^(1<<(c*d+y%d))
                edges[key] = (lab((x+d)%v,y),mask)
    eq = []
    for l,(r,mask) in edges.items():
        need(edges[r][0]==l,"bad label partner")
        if l<r:
            eq.append(mask^edges[r][1])
    pv = {}
    for q in eq:
        while q:
            i = q.bit_length()-1
            if i not in pv:
                pv[i]=q
                break
            q ^= pv[i]
    basis = []
    for j in range(v):
        if j in pv:
            continue
        s = 1<<j
        for i,e in sorted(pv.items()):
            if bin(s&e).count("1")%2:
                s |= 1<<i
        basis.append(s)
    return eq,basis


def flipped(a,mask):
    n = len(a)+1
    v = n-2
    d = v//2
    out = [a[0][:]]
    for c in (0,1):
        r = a[1+c*d]
        P = [(x+d)%v if x<v and (mask>>(c*d+x%d))&1 else x for x in range(n)]
        s = [P[r[P[x]]] for x in range(n)]
        for k in range(d):
            b = [-1]*n
            for x,y in enumerate(s):
                i = (x+2*k)%v if x<v else x
                j = (y+2*k)%v if y<v else y
                b[i] = j
            out.append(b)
    return out


def witness(a, word):
    edges=[(x,y) for i in (0,1,2) for x,y in enumerate(a[i]) if x<y]
    if len(word)!=len(edges) or any(t not in "012" for t in word):
        return []
    b=[r[:] for r in a]
    for (x,y),c in zip(edges,word):
        b[int(c)][x]=y
        b[int(c)][y]=x
    return b


WIT="022121122222222000011112222222200021112000000000002112110000000000001120001221111111112220122111111112222"


def roundrobin(n):
    q=n-1
    a=[]
    for i in range(q):
        r=[(2*i-x)%q for x in range(q)]+[i]
        r[i]=q
        a.append(r)
    return a


def force(fn, old, new, probe):
    src = inspect.getsource(fn)
    need(src.count(old)==1, fn.__name__+" mutation site")
    env = dict(globals())
    exec(compile(src.replace(old,new),"<altered-"+fn.__name__+">","exec"),env)
    need(probe(fn)!=probe(env[fn.__name__]),fn.__name__+" survived: "+old+" -> "+new)


def muttests(a):
    c=roundrobin(10)
    bad=c[:]
    bad[2]=bad[1]
    dup=[[1,0,2,3],[2,1,0,3],[3,1,2,0]]
    q=roundrobin(4)
    q1=[[0,1,2,3],[1,0,3,2],[2,3,0,1]]
    q2=[[1,2,3,0],[2,3,0,1],[3,0,1,2]]
    cc=lambda fun: [(fun(l,r)) for l in c for r in c[:2]]
    vs=orb_pairs(list(range(len(c[0]))))
    fac=orb_pairs(list(range(len(c))))
    vv=lambda f:tuple(f(k) for k in (c,bad,dup,q,q1,q2))
    g,y=wheels(a)
    px=lambda f: [f(n,p) for n,p in [(66,3),(66,11),(70,5),(70,7),(70,17),(66,13)]]
    rx=lambda f:[f(n,p,profile(n,p)) for n,p in [(66,3),(70,5),(70,7)]]
    st=lambda f:[f(c,i,j) for (i,j),t in vs]
    weights=lambda f:[f(c,i,j,stars(c,i,j)) for (i,j),t in vs]
    tests=[[[0,-4,3,-4],[-4,0,-1,3],[3,-1,0,-2],[-4,3,-2,0]],[[0,-5],[-5,0]]]
    for k in range(32):
        h=[[0]*6 for x in range(6)]
        for i in range(6):
            for j in range(i):
                h[i][j]=h[j][i]=(3*k+k*i+7*j+11*i*j+5)%15-7
        tests.append(h)
    def brute(w):
        k=len(w)
        return max(sum(w[i][j] for i in range(k) for j in range(i) if ((s>>i)^(s>>j))&1) for s in range(1,1<<(k-1)))
    need(all(cutopt(h)==brute(h) for h in tests),"signed cut vs brute force")
    cx=lambda f:tuple(f(h) for h in tests)
    e,b=flipsys(a)
    bx=lambda f:[f(a,mask) for mask in (b[0],b[1],b[-1])]
    sx=lambda f:f(a)
    cases=[
        (valid," or x == y"," or False",vv),(valid,"or r[y] != x","or False",vv),
        (valid,"== n-1 for",">= n-2 for",vv),
        (parts,"(a[x], b[x])","(a[x], a[x])",cc),(parts,"tuple(sorted(seen))","tuple(sorted(seen)[1:])",cc),
        (single,"k = 2","k = 0",cc),(single,"return k == len(a)","return k <= len(a)",cc),
        (orb_pairs,"len(orbit)","1",lambda f:f(y)),(orb_pairs,"p[q[1]]","q[1]",lambda f:f(y)),
        (wheels,"(x+2)%v","(x+4)%v",sx),(wheels,"(x+2)%v","(x-2)%v",sx),
        (spectrum,"hist[sizes] += 1","hist[sizes] += 2",lambda f:f(c)),(spectrum,"len(sizes)>1","len(sizes)>2",lambda f:f(c)),
        (trades,"cc[1:]","cc[2:]",lambda f:f(a,[((1,43),1),((1,56),1)])),
        (trades,"allv[change] += w","allv[change] += 1",lambda f:f(c,[(t,7) for t,_ in fac])),
        (trades,"min(ct,len(cc)-ct)==1","ct == 0",lambda f:f(c,fac)),
        (stars,"-{fixed}","-set()",st),(stars,"group.append(x)","group.append(pi[x])",st),
        (starweight,"z = sum","z = -sum",weights),(starweight,"single(a[c],a[d])","False",weights),
        (cutopt,"max(sum(t) for t in w)","0",cx),(cutopt,"max(0,w[i][j])","min(0,w[i][j])",cx),
        (cutopt,"for c in (0,1):","for c in (0,):",cx),
        (staropt,"total += t*","total += 2*t*",lambda f:f(c,vs)),(staropt,"metrics[cutopt(W)] += t","metrics[cutopt(W)] -= t",lambda f:f(c,vs)),
        (profile,"return [(f,f-1)]","return [(f,f)]",px),(profile,"range(p-1,mx+1,p)","range(0,mx+1,p)",px),
        (ref_bounds,"min(r,free)","max(r,free)",rx),(ref_bounds,"x+(n-1-r)//p","x+(n-1-r)",rx),
        (witness,"b[int(c)][x]=y","b[0][x]=y",lambda f:f(a,WIT)),(witness,"for i in (0,1,2)","for i in (2,1,0)",lambda f:f(a,WIT)),
        (flipsys,"mask^edges[r][1]","mask",sx),(flipsys,"if bin(s&e).count(\"1\")%2:","if False:",sx),
        (flipped,"(mask>>(c*d+x%d))","(mask>>(x%d))",bx),(flipped,"(x+2*k)%v","(x+4*k)%v",bx),
    ]
    for k,(fn,l,r,p) in enumerate(cases):
        force(fn,l,r,p)
    return len(cases)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--matrix")
    p.add_argument("--require-perfect",action="store_true")
    cfg=p.parse_args()
    a=cp()
    need(valid(a),"checkpoint integrity")
    raw=hashlib.sha256(bytes(x for r in a for x in r)).hexdigest()
    need(raw=="f7af08f3ac562a5956879159c8889290d4e767eb31f4a91d06421c7beeaffec2","checkpoint hash")
    hist,degrees=spectrum(a)
    exp={(70,):1802,(18,18,34):204,(26,44):68,(34,36):68,(4,)*8+(38,):68,(16,54):34,(8,)*7+(14,):34,(20,50):34,(12,12,46):34}
    need(hist==exp and degrees==[0]+[16]*68,"cycle partitions")
    vg,fg=wheels(a)
    rp,rv=orb_pairs(fg),orb_pairs(vg)
    need(len(rp)==70 and len(rv)==73,"orbits")
    h,s=trades(a,rp)
    need((sum(h.values()),min(h),max(h),h[-19])==(22576,-71,-19,34),"all two-color masks")
    need((sum(s.values()),min(s),max(s),s[-30])==(1802,-67,-30,34),"one-component switches")
    count,st=staropt(a,rv)
    need((count,max(st),st[-37])==(73018908453,-37,51),"star cut barrier")
    prime=lambda n:[p for p in range(3,n+1,2) if all(p%j for j in range(2,math.isqrt(p)+1))]
    pr={n:[p for p in prime(n) if profile(n,p)] for n in (66,70)}
    need(pr=={66:[3,5,13],70:[3,5,7,17,23]},"prime screen")
    rb=[max(ref_bounds(n,p,profile(n,p))) for n,p in [(66,3),(70,5),(70,7)]]
    need(rb==[29,19,14],"opposite-reflection bound")
    b3=witness(a,WIT)
    need(valid(b3) and all(single(a[i],a[j]) for i,j in itertools.combinations(range(3),2)),"three-color lock")
    need(all(b3[i][0]==a[i][0] for i in range(3)) and b3!=a,"new coloring is not label permutation")
    need(spectrum(b3)[0][(70,)]==1705,"three-color jump score")
    eq,b=flipsys(a)
    need(len(b)==35 and len(eq)==33 and all(not bin(e&t).count("1")%2 for t in b for e in eq),"flip kernel")
    need(all(valid(flipped(a,t)) for t in b),"flip basis edge-cover")
    need(muttotal:=muttests(a),"mutations absent")
    print("K70 1802/2346 | components 544 | C34 orbit counts 70/73")
    print("Kempe alternatives 22576 best -19 | single 1802 best -30")
    print("star alternatives 73018908453 best -37 | flip dimension 35")
    print("odd primes 66:3,5,13 70:3,5,7,17,23 | reflection bounds 29,19,14")
    print("three-color non-Kempe witness 1705/2346")
    print("source mutants killed "+str(muttotal)+" | all checks passed")
    if cfg.matrix or cfg.require_perfect:
        if cfg.matrix:
            with open(cfg.matrix,encoding="utf-8",errors="replace") as f:
                a=json.load(f)["matrix"]
        need(len(a)+1 in (66,70) and valid(a),"candidate not a target-order one-factorization")
        hist,unused=spectrum(a)
        n=len(a)+1
        v=hist[(n,)]
        goal=len(a)*(len(a)-1)//2
        print("external score "+str(v)+"/"+str(goal))
        if cfg.require_perfect and v!=goal:
            return 2
    return 0


if __name__=="__main__":
    sys.exit(main())
