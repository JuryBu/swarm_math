import hashlib
import functools
import itertools
import math
import operator
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F

D = (1 << 40) * 125 * 27 * 343
M = tuple(itertools.product(range(2), repeat=3))
BITS = tuple(itertools.product(range(2), repeat=4))


def quo(a, b):
    return operator.floordiv(a, b)


def exact(a, b):
    return operator.truediv(F(a), F(b))


def reject(label):
    print("REJECT " + label)
    raise SystemExit(17)


def require(pred, label):
    if not pred:
        reject(label)


def lower(n):
    return F(n*n-3*n+3, n*n)


def sq(a):
    return a*a


def palette(n):
    return [(a, b, c) for a, b, c in itertools.product(range(n), repeat=3)
            if a != b and b != c and c != (a+1) % n]


def rect(n, a, b):
    return min(quo((n-1)*D*D, n), a*b-quo(sq(max(0, a+b-D)), n))


def halves(box, axis):
    a, b = box[axis]
    mid = quo(a+b, 2)
    require(a < mid < b and mid*2 == a+b, "DYADIC")
    return tuple(box[:axis]+(part,)+box[axis+1:] for part in ((a, mid), (mid, b)))


def smoothok(n, u, h, box):
    (xl,xh),(yl,yh),(sl,sh),(tl,th) = box
    k = 3*u-quo((n-1)*D,n)
    r = quo((n-1)*D,n)
    glob = quo(sq(2*h+math.isqrt(k*D)),D)-2*D
    def bound(xlo, xhi, ys):
        term = quo(4*h*h, D-xlo)-2*D
        return max(glob,term+max(ys,quo(k*D,xhi)))
    gx = bound(xl,xh,yl+sl)
    gy = bound(yl,yh,xl+tl)
    if min(gx,gy) < 0:
        return False
    if xh > r and yl < r and bound(max(xl,r),xh,yl+sl)*gy < 4*h*h:
        return False
    if yh > r and xl < r and bound(max(yl,r),yh,xl+tl)*gx < 4*h*h:
        return False
    return True



def intscore(n, target, box):
    u = int(target*D)
    h = quo((n-2)*D, 2*n)
    eta = quo(3*D, 25)
    half = quo(D, 2)
    tau = half+eta
    a0 = quo(h, n*n)
    (xl, xh), (yl, yh), (sl, sh), (tl, th) = box
    caps = (rect(n, xh, sh), xh*yh, rect(n, yh, th))
    if sum(caps) <= 3*u*D:
        return 0
    if n >= 5:
        Uppers = [xh,yh,sh,th]
        narrowed = []
        for axis,(a,b) in enumerate(box):
            top = b
            for step in range(5):
                v = quo(a+b,2)
                xx,yy,ss,tt = (v if i == axis else val for i,val in enumerate(Uppers))
                cap = rect(n,xx,ss)+xx*yy+rect(n,yy,tt)
                if cap <= 3*u*D:
                    a = v
                else:
                    b = v
            narrowed.append((a,top))
        box = tuple(narrowed)
        (xl,xh),(yl,yh),(sl,sh),(tl,th) = box
    smooth = smoothok(n,u,h,box)
    def den(x, y, s, t):
        return (D-x, D-y, 2*D-y-s, 2*D-x-t)
    def tangent_rows(region):
        pts = tuple(tuple(ab[i] for ab, i in zip(region, bits)) for bits in BITS)
        dlo = den(*(q for p,q in region))
        dhi = den(*(p for p,q in region))
        centers = tuple(max(1, quo(a+b, 2), quo(3*b, 4)) for a,b in zip(dlo,dhi))
        weights = (a0, a0, 4*a0, 4*a0)
        corners = []
        for x, y, s, t in pts:
            zz = den(x, y, s, t)
            lin = (u-D-6*n*a0)*D
            for w, c, z in zip(weights, centers, zz):
                lin += quo(w*D*D*(2*c-z), c*c)
            corners.append((lin,x,y,s,t))
        return corners
    cache = {}
    score = 0
    for l,m,z in M:
        if not (l or m or z) and smooth:
            continue
        if (l and sl >= D-tau) or (z and tl >= D-tau):
            continue
        if m and ((l and z) or (l and xl >= tau) or (z and yl >= tau)):
            continue
        su = min(sh,D-tau) if l else sh
        tu = min(th,D-tau) if z else th
        cc = caps[1]
        if m:
            cc = max(min(tau,xh)*yh,min(tau,yh)*xh)
            if xl >= tau and yl >= tau:
                cc = sq(tau)
        ca,cd = rect(n,xh,su),rect(n,yh,tu)
        if ca+cc+cd <= 3*u*D:
            continue
        alow = quo(max(0,3*u*D-cc-cd),su) if su else 0
        dlow = quo(max(0,3*u*D-cc-ca),tu) if tu else 0
        if (l and alow >= xh) or (z and dlow >= yh):
            continue
        q = min(max(0,3*u*D-ca-cd),sq(tau))
        gm = q-2*tau*math.isqrt(q)
        region = (box[0],box[1],(sl,su),(tl,tu))
        if l and m:
            region = ((xl,min(xh,tau)),)+region[1:]
        if z and m:
            region = (region[0],(yl,min(yh,tau)))+region[2:]
        if n >= 5:
            bounds = []
            high = [b for a,b in region]
            for i,(low,end) in enumerate(region):
                ub = end
                for _ in range(6):
                    v0 = quo(low+ub,2)
                    xx,yy,ss,tt = (v0 if i == j else q0 for j,q0 in enumerate(high))
                    test = rect(n,xx,ss)+min(cc,xx*yy)+rect(n,yy,tt)
                    if test <= 3*u*D:
                        low = v0
                    else:
                        ub = v0
                bounds.append((low,end))
            region = tuple(bounds)
        if region not in cache:
            cache[region] = tangent_rows(region)
        for lin,x,y,s,t in cache[region]:
            lv = (alow if l else x)*(s-half+eta)-s*half
            mv = gm if m else x*y-tau*(x+y)
            rv = (dlow if z else y)*(t-half+eta)-t*half
            score = max(score,lv+mv+rv-lin)
    return score


def search(n, u):
    require(u >= lower(n), "CONSTRUCTION")
    require((u*D).denominator == 1, "SCALE")
    @functools.lru_cache(None)
    def gap(B):
        return intscore(n,u,B)
    @functools.lru_cache(None)
    def visit(box, budget):
        if not gap(box):
            return (1,())
        widths = [b-a for a,b in box]
        require(min(widths) > quo(D,1 << 36),"DEPTH_LIMIT")
        options = []
        for j,width in enumerate(widths):
            if width*8 < max(widths):
                continue
            l,r = halves(box,j)
            ls,rs = gap(l),gap(r)
            key = ((ls > 0)+(rs > 0),ls+rs,max(ls,rs),-width,j)
            options.append((key,j,l,r))
        opts = sorted(options) if budget else [min(options)]
        best = None
        for _,j,left,right in opts:
            kl,tl = visit(left,max(0,budget-1))
            if best is not None and kl+1 >= best[0]:
                continue
            kr,tr = visit(right,max(0,budget-1))
            if best is None or kl+kr < best[0]:
                best = (kl+kr,(j,tl,tr))
        return best
    budget = 5 if n > 5 else 1
    result = visit(((0,D),)*4,budget)[1]
    gap.cache_clear()
    visit.cache_clear()
    return result

def arc_ceiling(n, v, w):
    overlap = max(0,v+w-1)
    return min(1-F(1,n),v*w-exact(overlap*overlap,n))


def local_psd(n, U, box):
    r = 1-F(1,n)
    h = r-F(1,2)
    K = 3*U-r
    kroot = F(math.isqrt(quo(K.numerator*(1000000000000)*(1000000000000),K.denominator)),1000000000000)
    cg = exact((2*h+kroot)*(2*h+kroot)-2,4*h)
    def pbound(A,B,other):
        return max(cg,exact(h,1-A)-exact(2-max(other,exact(K,B)),4*h))
    (X,Y,S,T) = box
    X0,Y0 = X[0],Y[0]
    p = pbound(X0,X[1],Y0+S[0])
    q = pbound(Y0,Y[1],X0+T[0])
    if p < 0 or q < 0:
        return False
    if X[1] > r and Y0 < r:
        if pbound(max(r,X0),X[1],Y0+S[0])*q < F(1,4):
            return False
    if Y[1] > r and X0 < r:
        if pbound(max(r,Y0),Y[1],X0+T[0])*p < F(1,4):
            return False
    return True


def replay_leaf(n,U,B):
    X,Y,S,T = B
    upper = [v[1] for v in B]
    Xh,Yh,Sh,Th = upper
    cut = 3*U
    if arc_ceiling(n,Xh,Sh)+Xh*Yh+arc_ceiling(n,Yh,Th) <= cut:
        return True
    if n >= 5:
        def possible(values):
            x,y,s,t = values
            return arc_ceiling(n,x,s)+x*y+arc_ceiling(n,y,t) > cut
        narrow = []
        for j,(lo,hi) in enumerate(B):
            end = hi
            for _ in range(5):
                med = exact(lo+hi,2)
                test = list(upper)
                test[j] = med
                if possible(test):
                    hi = med
                else:
                    lo = med
            narrow.append((lo,end))
        B = tuple(narrow)
        X,Y,S,T = B
    half = F(1,2)
    eta = F(3,25)
    tau = half+eta
    h = half-F(1,n)
    alpha = exact(h,n*n)
    def lines(domain):
        corners = list(itertools.product(*domain))
        def divisors(vertex):
            x,y,s,t = vertex
            return (1-x,1-y,2-y-s,2-x-t)
        rows = [divisors(pt) for pt in corners]
        ds = []
        for zs in zip(*rows):
            ds.append(max(exact(min(zs)+max(zs),2),exact(3*max(zs),4)))
        # Each tangent is evaluated also at artificial corners of zero denominator.
        def one(z,d):
            return exact(2*d-z,d*d)
        budget = []
        for row in rows:
            reciprocal = sum(v*one(z,d) for v,z,d in zip((1,1,4,4),row,ds))
            budget.append(U-1+alpha*(reciprocal-6*n))
        return list(zip(corners,budget))
    table = {}
    for key in range(8):
        left = bool(key & 1)
        mid = bool(key & 2)
        right = bool(key & 4)
        if key == 0 and local_psd(n,U,B):
            continue
        if left and S[0] >= 1-tau:
            continue
        if right and T[0] >= 1-tau:
            continue
        if mid and ((left and right) or (left and X[0] >= tau) or (right and Y[0] >= tau)):
            continue
        srange = min(1-tau,Sh) if left else Sh
        trange = min(1-tau,Th) if right else Th
        pcap = arc_ceiling(n,Xh,srange)
        rcap = arc_ceiling(n,Yh,trange)
        pair = Xh*Yh
        if mid:
            if min(X[0],Y[0]) >= tau:
                pair = tau*tau
            else:
                pair = max(Xh*min(Yh,tau),Yh*min(Xh,tau))
        if pcap+pair+rcap <= cut:
            continue
        a = exact(max(0,cut-pair-rcap),srange) if srange else F(0)
        d = exact(max(0,cut-pair-pcap),trange) if trange else F(0)
        if (left and a >= Xh) or (right and d >= Yh):
            continue
        v = min(tau*tau,max(0,cut-pcap-rcap))
        domain = (X,Y,(S[0],srange),(T[0],trange))
        if mid and left:
            domain = ((X[0],min(Xh,tau)),)+domain[1:]
        if mid and right:
            domain = (domain[0],(Y[0],min(Yh,tau)))+domain[2:]
        if n >= 5:
            ceilings = tuple(hi for lo,hi in domain)
            clipped = []
            for axis,(lo,hi) in enumerate(domain):
                finish = hi
                for _ in range(6):
                    med = exact(lo+hi,2)
                    vtx = list(ceilings)
                    vtx[axis] = med
                    x,y,s,t = vtx
                    if arc_ceiling(n,x,s)+min(pair,x*y)+arc_ceiling(n,y,t) <= cut:
                        lo = med
                    else:
                        hi = med
                clipped.append((lo,finish))
            domain = tuple(clipped)
        if domain not in table:
            table[domain] = lines(domain)
        for (x,y,s,t),rhs in table[domain]:
            av = a if left else x
            dv = d if right else y
            rhs -= av*(s+eta-half)+dv*(t+eta-half)-half*(s+t)
            if mid:
                gap = v-rhs
                if gap > 0 and gap*gap > 4*tau*tau*v:
                    return False
            elif x*y-tau*(x+y) > rhs:
                return False
    return True


def replay(n,U,tree):
    total = F(0)
    leaves = depth = 0
    walk = bytearray()
    def node(B,t,level):
        nonlocal total,leaves,depth
        if t == ():
            require(replay_leaf(n,U,B),"UNCOVERED_MASK")
            volume = F(1)
            for a,b in B:
                volume *= b-a
            total += volume
            leaves += 1
            depth = max(depth,level)
            walk.append(46)
        else:
            require(type(t) == tuple and len(t) == 3,"TREE_SHAPE")
            j,t0,t1 = t
            require(type(j) == int and 0 <= j < 4,"AXIS")
            walk.append(48+j)
            a,b = B[j]
            m = exact(a+b,2)
            node(B[:j]+((a,m),)+B[j+1:],t0,level+1)
            node(B[:j]+((m,b),)+B[j+1:],t1,level+1)
    node(((F(0),F(1)),)*4,tree,0)
    require(total == 1,"VOLUME")
    return leaves,depth,total,hashlib.sha256(walk).hexdigest()


def cases():
    return (
        ('I_CAP_L', 'alow = quo(max(0,3*u*D-cc-cd),su)',
         'alow = quo(max(0,3*u*D-cc+cd),su)', 5, '471337434103227142717064037', False),
        ('I_CAP_R', 'dlow = quo(max(0,3*u*D-cc-ca),tu)',
         'dlow = quo(max(0,3*u*D-cc+ca),tu)', 5, '5311350325416', False),
        ('I_CORNER', 'repeat=4))',
         'repeat=4))[::2]', 5, '531073742037471533704134', False),
        ('I_EIGHT', 'for l,m,z in M:',
         'for l,m,z in M[1:]:', 5, '5311253072665', False),
        ('I_KKT', '3*u*D:~        return 0',
         '4*u*D:~        return 0', 5, '5311350325416', False),
        ('I_L2', '2*D-y-s, 2*D-x-t',
         '2*D-x-s, 2*D-y-t', 5, '471337434103227142717064037', False),
        ('I_MEAN', 'u-D-6*n*a0',
         'u-D-5*n*a0', 5, '5311350325416', False),
        ('I_PRUNE_CAP', 'test <= 3*u*D:',
         'test <= 4*u*D:', 5, '5311350325416', False),
        ('I_PSD', 'and smooth:',
         'and True:', 5, '5311253072665', False),
        ('I_RECT', 'a*b-quo(sq(max(0, a+b-D)), n)',
         'a*b+quo(sq(max(0, a+b-D)), n)', 5, '531125207561653710565255376', True),
        ('I_ROOT', 'gm = q-2*tau*math.isqrt(q)',
         'gm = q+2*tau*math.isqrt(q)', 5, '531125207561653710565255376', True),
        ('I_ROOT_BOUND', 'sq(tau))~        gm',
         '0)~        gm', 5, '531125207561653710565255376', True),
        ('I_SIDE_L', 's-half+eta',
         's-half-eta', 5, '5311350325416', False),
        ('I_SIDE_R', 't-half+eta',
         't-half-eta', 5, '471337434103227142717064037', False),
        ('I_STRICT', '(l and sl >= D-tau)',
         '(l and sl <= D-tau)', 5, '471337434103227142717064037', False),
        ('I_SUM', 'lv+mv+rv-lin',
         'lv+mv-rv-lin', 5, '471337434103227142717064037', False),
        ('I_TAN', '2*c-z',
         '2*c+z', 5, '5311350325416', False),
        ('I_W', '(a0, a0, 4*a0, 4*a0)',
         '(a0, a0, 3*a0, 3*a0)', 5, '531125207561653710565255376', True),
        ('R_ANCHOR', 'key == 0 and local_psd(n,U,B)',
         'key == 0', 5, '5311253072665', False),
        ('R_COUPLE', '(1-x,1-y,2-y-s,2-x-t)',
         '(1-x,1-y,2-x-s,2-y-t)', 5, '471337434103227142717064037', False),
        ('R_CROP', 'min(1-tau,Sh) if left else Sh',
         'min(1-tau,Sh)', 5, '5311350325416', False),
        ('R_FLOW', '4*tau*tau*v',
         '2*tau*tau*v', 5, '531125207561653710565255376', True),
        ('R_GAIN', 'exact(h,n*n)',
         'exact(h,n)', 5, '471337434103227142717064037', False),
        ('R_GAP', 'gap*gap > 4*tau*tau*v',
         'gap*gap < 4*tau*tau*v', 5, '531125207561653710565255376', True),
        ('R_KKT', 'cut = 3*U',
         'cut = 4*U', 5, '5311350325416', False),
        ('R_LINEAR', 'x*y-tau*(x+y) > rhs',
         'x*y-tau*(x-y) > rhs', 5, '4713374341103220407627406', True),
        ('R_MASK', 'range(8):',
         'range(1,8):', 5, '5311253072665', False),
        ('R_MEAN', 'reciprocal-6*n',
         'reciprocal-5*n', 5, '5311350325416', False),
        ('R_OR', 'left and S[0] >= 1-tau',
         'left and S[0] <= 1-tau', 5, '471337434103227142717064037', False),
        ('R_PRUNE_CAP', 'min(pair,x*y)+arc_ceiling(n,y,t) <= cut:',
         'min(pair,x*y)+arc_ceiling(n,y,t) <= cut+1:', 5, '5311350325416', False),
        ('R_RECT', 'v*w-exact(overlap*overlap,n)',
         'v*w+exact(overlap*overlap,n)', 5, '531125207561653710565255376', True),
        ('R_SIDE_L', '(s+eta-half)',
         '(s-eta-half)', 5, '5311350325416', False),
        ('R_SIDE_R', '(t+eta-half)',
         '(t-eta-half)', 5, '471337434103227142717064037', False),
        ('R_TAN', 'exact(2*d-z,d*d)',
         'exact(2*d+z,d*d)', 5, '5311350325416', False),
        ('R_TRANSFER', 'tau = half+eta~    h = half',
         'tau = half-eta~    h = half', 5, '531125207561653710565255376', True),
        ('R_WEIGHT', '(1,1,4,4),row,ds',
         '(1,1,3,3),row,ds', 5, '531125207561653710565255376', True),
    )

def semantic_probe(idx):
    name,old,new,n,path,truth = cases()[idx]
    B = ((0,D),)*4
    for code in path:
        axis,side = divmod(int(code),2)
        B = halves(B,axis)[side]
    fractions = tuple((F(a,D),F(b,D)) for a,b in B)
    U = lower(n)
    require((intscore(n,U,B) == 0) == truth,"BOX_"+name)
    require(replay_leaf(n,U,fractions) == truth,"BOX_"+name)


def witness_suite():
    for n in (5,6,7):
        A = palette(n)
        require(F(len(A),n*n*n) == lower(n),"MOD_COUNT")
        for left,right in itertools.product(range(n),repeat=2):
            if (left+1) % n == right:
                require(not any((left,m,right) in A for m in range(n)),"CROSS_COLLISION")
            require((left,left,right) not in A and (right,left,left) not in A,"LOOPS")
        require(any(a == c for a,b,c in A),"OUTER_ALLOWED")
    p = [F(1,11),F(3,11),F(7,11)]
    trip = [(0,1,0),(2,0,1),(0,2,1),(0,1,2),(1,2,0)]
    w = sum(p[x]*p[y]*p[z] for x,y,z in trip)
    grad = [[sum(p[e[(j+1)%3]]*p[e[(j+2)%3]] for e in trip if e[j] == v)
             for j in range(3)] for v in range(3)]
    require(sum(q*sum(row) for q,row in zip(p,grad)) == 3*w,"EULER")
    pr = {(i,j):{(e[i],e[j]) for e in trip} for i,j in itertools.permutations(range(3),2)}
    adj = {(i,j,v):sum(p[b] for a,b in rel if a == v)
           for (i,j),rel in pr.items() for v in range(3)}
    for i,j in itertools.combinations(range(3),2):
        require(sum(p[v]*(adj[i,j,v]-adj[j,i,v]) for v in range(3)) == 0,"FLOW")
    zs = F(0)
    for v in range(3):
        for i in range(3):
            a,b = adj[i,(i+1)%3,v],adj[i,(i+2)%3,v]
            zs += p[v]*(a*b-exact(a+b,2))
    require(w <= 1+zs,"BONFERRONI")
    digraph_checks()
    for idx in range(len(cases())):
        semantic_probe(idx)


def digraph_checks():
    vertices = tuple(range(3))
    weights = (1,2,4)
    orderings = list(itertools.permutations(vertices))
    edges = list(itertools.permutations(vertices,2))
    rows = list(itertools.product(range(2),repeat=len(edges)))
    for bits in rows:
        rel = {e for e,v in zip(edges,bits) if v}
        if any(all((a,b) in rel for a,b in itertools.combinations(seq,2)) for seq in orderings):
            continue
        d = {}
        for v in vertices:
            out = {j for j in vertices if (v,j) in rel}
            inc = {j for j in vertices if (j,v) in rel}
            d[v] = max((out,inc),key=lambda s:sum(weights[i] for i in s))
        lhs = sum(F(weights[v],7-sum(weights[i] for i in d[v])) for v in vertices)
        exp = F(0)
        for seq in orderings:
            take = []
            prob = F(1)
            mass = 7
            for j,v in enumerate(seq):
                prob *= F(weights[v],mass)
                mass -= weights[v]
                if set(seq[:j]).issubset(d[v]):
                    take.append(v)
            require(len(take) <= 2,"CLOCK_CLIQUE")
            exp += prob*len(take)
        require(exp == lhs and lhs <= 2,"CLOCK_EXPECTATION")
        sets = [set(i for i in vertices if code & (1 << i)) for code in range(8)]
        for S,T in itertools.product(sets,repeat=2):
            v,w = (F(sum(weights[i] for i in group),7) for group in (S,T))
            observed = sum(F(weights[i]*weights[j],49) for i,j in rel if i in S and j in T)
            require(observed <= arc_ceiling(2,v,w),"INDUCED_RECT")


def children(exe,path,argv,flags):
    return subprocess.run([exe,"-I","-B","-S"]+flags+[str(path)]+argv,
                          stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=90)


def mutations():
    path = pathlib.Path(__file__)
    original = path.read_bytes()
    require(all(b < 128 for b in original),"ASCII")
    require(chr(13).encode() not in original and original.endswith(bytes([10])),"LF")
    require(max(map(len,original.splitlines())) <= 115,"WIDTH")
    require(all(bytes([b]) not in original for b in (47,92)) and b"*"*2 not in original,"LEX")
    payload = original.decode("ascii")
    prefix,marker,tail = payload.partition("def cases():")
    evidence = bytearray()
    with tempfile.TemporaryDirectory() as workspace:
        for idx,(name,old,new,n,parts,expected) in enumerate(cases()):
            old,new = (s.replace("~",chr(10)) for s in (old,new))
            require(prefix.count(old) == 1 and old != new,"SOURCE_"+name)
            source = prefix.replace(old,new)+marker+tail
            mutant = pathlib.Path(workspace).joinpath(name+".py")
            mutant.write_bytes(source.encode("ascii"))
            for flags in ([],["-O"]):
                cp = children(sys.executable,mutant,["probe",str(idx)],flags)
                wanted = ("REJECT BOX_"+name+chr(10)).encode("ascii")
                require(cp.returncode == 17 and cp.stdout == wanted and not cp.stderr,"ESCAPE_"+name)
                evidence.extend(cp.stdout)
    return hashlib.sha256(evidence).hexdigest()


def theoretical_floor():
    n = 5
    return exact(len(palette(n)),n*n*n)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) > 1:
        if sys.argv[1] == "probe":
            semantic_probe(int(sys.argv[2]))
            return
        if sys.argv[1] == "below":
            target = F(519,1000)
            require(target >= theoretical_floor(),"CONSTRUCTION")
            return
        if sys.argv[1] == "fakeleaf":
            replay(5,F(13,25),())
            return
        reject("ARGUMENT")
    witness_suite()
    print("STRUCTURE MODULAR EULER FLOW CLOCK RECTANGLE BONFERRONI OK")
    tests = [(7,lower(7)),(6,lower(6)),(5,F(3,5)),(5,F(14,25)),(5,F(53,100)),(5,lower(5))]
    for n,U in tests:
        tree = search(n,U)
        leaves,depth,measure,sha = replay(n,U,tree)
        print("K",n+1,"U",U,"LEAVES",leaves,"DEPTH",depth,"VOLUME",measure,"UNRESOLVED",0,"TREE",sha)
    for arg,label in (("below","CONSTRUCTION"),("fakeleaf","UNCOVERED_MASK")):
        for flags in ([],["-O"]):
            cp = children(sys.executable,pathlib.Path(__file__),[arg],flags)
            require(cp.returncode == 17 and cp.stdout == ("REJECT "+label+chr(10)).encode(),"CONTROL_"+arg)
            require(not cp.stderr,"CONTROL_STDERR_"+arg)
        print("CONTROL",arg,label,"BOTH OK")
    print("MUTANTS",len(cases()),"EXECUTIONS",2*len(cases()),"SHA256",mutations())


if __name__ == "__main__":
    main()

